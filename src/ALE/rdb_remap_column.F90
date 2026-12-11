!! Conservative vertical remapping for ALE coordinates
module rdb_remap_column
   !! Pure per-column conservative vertical remap, shared by both backends.
   !! Reconstruction methods:
   !!   PCM    — piecewise constant (donor cell)
   !!   PLM    — piecewise linear, minmod limiter
   !!   PPM    — piecewise parabolic (Colella & Woodward 1984)
   !!   PPM_H4 — PPM with non-uniform 4th-order edge values (White & Adcroft 2008)
   !!   PQM    — piecewise quartic (White & Adcroft 2008)
   !!
   !! All routines are pure so they run inside `do concurrent` (one GPU thread
   !! per column, sequential O(nz) vertical sweep). Conservation:
   !! sum(q_new*dz_new) = sum(q_old*dz_old) to machine precision when
   !! sum(dz_old) = sum(dz_new).
   !!
   !! **Two entry points per method, one arithmetic.**  The CORE `*_l`
   !! routines take a lane stride `ld` and read every column array as
   !! `x(1, k)` on an `x(ld, n)` dummy, with their scratch passed in, so a
   !! kernel hands them one lane of a warp-blocked workspace
   !! (`ld = WS_LANES`, see `rdb_constants :: WS_LANES`) and nothing is
   !! sized at compile time; `remap_column_l` dispatches them on a
   !! `REMAP_NSLOT`-slot workspace.  The 1-D routines (`remap_column`,
   !! `remap_column_ppm`, ...) keep their plain-column interface for callers
   !! that hold one: each declares only its own method's scratch as an
   !! `NZ_STACK_MAX` stack array and calls its core with `ld = 1`.  The cores
   !! themselves are the shared include `rdb_remap_column_core.inc`: a GPU
   !! kernel module includes its own copy so they inline into its kernels
   !! (`rdb_ocean_remap`); called across modules they stay a device call with
   !! a runtime stride.
   !!
   !! **Boundary-cell closure.** Every reconstruction above PCM needs a
   !! stencil the outermost cells do not have. By default (and matching
   !! MOM6 `BOUNDARY_EXTRAPOLATION = False`) `k=1` and `k=nz` collapse to
   !! PCM, so the remap is FIRST-ORDER in the two cells adjacent to the
   !! boundary no matter which method is selected — PLM, PPM, PPM_H4 and
   !! PQM all share that closure and all remap a linear-in-z profile with
   !! the same O(h) error there. The optional `bnd_extrap` argument
   !! selects `boundary_half_jump` instead: the linear-exact one-sided
   !! edge pair, which makes the whole column exact for a profile linear
   !! in z. It is the remap-side twin of
   !! `rdb_ocean_pgf_reconstruct :: boundary_edges_linear`. Default
   !! `.false.` everywhere ⇒ bit-identical.
   !!
   !! **Non-uniform-grid weights.** PLM's slope and PPM's edge estimate are
   !! both written for a UNIFORM source column — the minmod half-difference
   !! `0.5·minmod(Δq_l, Δq_r)` and the `(7/12, -1/12)` four-cell average are
   !! the equal-thickness specialisations of Colella & Woodward (1984)
   !! eqs (1.6)-(1.8).  On a STRETCHED source column they are only
   !! first-order-consistent, so a profile linear in `z` is NOT reproduced —
   !! the same defect the boundary closure above fixes at `k=1`/`k=nz`, but
   !! in the interior and driven by the thickness RATIO rather than by the
   !! missing stencil.  The optional `nonunif` argument selects the proper
   !! thickness-weighted forms (MOM6 `PLM_slope_cw` / CW84 (1.6)-(1.8)),
   !! which reduce to the shipped formulae exactly on a uniform column.
   !! PPM_H4 and PQM already carry thickness-weighted stencils and are
   !! unaffected except through their small-`nz` fallbacks.  Default
   !! `.false.` everywhere ⇒ bit-identical.
#ifdef LFORTRAN_PASSING
   use rdb_constants, only: wp, H_DIV_EPS, H_VANISHED, REMAP_PCM, REMAP_PLM, REMAP_PPM, &
                            REMAP_PPM_H4, REMAP_PQM
#else
   use rdb_constants, only: NZ_STACK_MAX, wp, H_DIV_EPS, H_VANISHED, REMAP_PCM, REMAP_PLM, &
                            REMAP_PPM, REMAP_PPM_H4, REMAP_PQM
#endif
   implicit none
   private

#ifdef LFORTRAN_PASSING
   integer, parameter :: NZ_STACK_MAX = 64
      !! LFortran 0.64 workaround: module-local copy of the rdb_constants value
      !! (an imported parameter used as an explicit-shape dummy bound inside a
      !! PURE call becomes an impure getter under LFortran). Keep in sync (=64).
#endif

   public :: remap_column
   public :: remap_column_l
   public :: remap_close_column
   public :: remap_close_column_l
   integer, parameter, public :: REMAP_NSLOT = 17
      !! Workspace slots `remap_column_l` needs (PQM's; every other method
      !! uses a prefix of them), each `nz + 1` long.
   integer, parameter, public :: REMAP_CLOSE_NSLOT = 2
      !! Workspace slots `remap_close_column_l` needs, each `nz + 1` long.
   integer, parameter :: PCM_NSLOT = 2
      !! Slots of the plain-column PCM wrapper: z_old, z_new.
   integer, parameter :: PLM_NSLOT = 3
      !! Slots of the plain-column PLM wrapper: z_old, z_new, slope.
   integer, parameter :: PPM_NSLOT = 6
      !! Slots of the plain-column PPM wrapper: z_old, z_new, q_L, q_R, q6, dq_cw.
   integer, parameter :: PPM_H4_NSLOT = 5
      !! Slots of the plain-column PPM-H4 wrapper: z_old, z_new, q_L, q_R, q6.
   real(wp), parameter, public :: REMAP_CLOSE_RTOL = 1.0e-9_wp
      !! Largest relative column-total mismatch `remap_close_column` will
      !! absorb.  Round-off residuals are ~1e-16; anything this large is a
      !! real defect in the target builder and is left for the precondition
      !! scan to report rather than papered over.
   public :: remap_column_preconditions_ok
   public :: remap_column_pcm
   public :: remap_column_plm
   public :: remap_column_ppm
   public :: remap_column_ppm_h4
   public :: remap_column_pqm
   public :: remap_column_pcm_l, remap_column_plm_l, remap_column_ppm_l, remap_column_ppm_h4_l
      !! The per-method lane-strided cores, for a kernel that remaps with one known method
      !! (e.g. `rdb_ocean_min_thickness`) and keeps only that method's scratch slots.

#include "rdb_remap_column_consts.inc"

contains

   pure function remap_column_preconditions_ok(nz, dz_old, dz_new, rel_tol) result(ok)
      !$acc routine seq
      !! Precondition test for one remap column, as a `pure` predicate so the
      !! caller decides what to do about a violation (audit findings V5, V6).
      !!
      !! The overlap sweep every method shares assumes BOTH of
      !!
      !!   * `dz_old(k) >= 0` and `dz_new(k) >= 0` — a negative source
      !!     thickness makes the cumulative interface stack `z_old`
      !!     NON-MONOTONE, and the sweep then integrates the reversed
      !!     interval twice, CREATING mass with no NaN and no bounds hit;
      !!   * `sum(dz_old) == sum(dz_new)` — the sweep integrates the
      !!     reconstruction only over the overlap of the two stacks, so a
      !!     SHORT target silently deletes the non-overlapping tail and a
      !!     LONG target integrates it as `q = 0`, diluting the outermost
      !!     target cell.
      !!
      !! The ALE drivers (`rdb_ocean_remap`) guarantee the total equality by
      !! running `remap_close_column` on every source/target column pair before
      !! the kernels, so a column that reaches them differs by zero ulp.
      !!
      !! Neither is checked inside the kernels: they are caller obligations,
      !! and a kernel-side check would cost a branch per column in the hot
      !! loop for a condition that must never hold.  This predicate exists so
      !! a cadence-bounded caller can assert them and fail loud.
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
         !! Source-column thicknesses.
      real(wp), intent(in) :: dz_new(nz)
         !! Target-column thicknesses.
      real(wp), intent(in) :: rel_tol
         !! Relative tolerance on the column-total match, applied against
         !! the larger of the two totals (so a land column of zero total
         !! passes trivially).
      logical :: ok
         !! `.true.` when both preconditions hold.

      real(wp) :: s_old, s_new
      integer :: k

      ok = .true.
      s_old = 0.0_wp
      s_new = 0.0_wp
      do k = 1, nz
         if (dz_old(k) < 0.0_wp) ok = .false.
         if (dz_new(k) < 0.0_wp) ok = .false.
         s_old = s_old + dz_old(k)
         s_new = s_new + dz_new(k)
      end do
      if (abs(s_new - s_old) > rel_tol*max(abs(s_old), abs(s_new))) ok = .false.
   end function remap_column_preconditions_ok

   pure subroutine remap_close_column(nz, dz_old, dz_new, k_hint)
      !$acc routine seq
      !! 1-D entry point of `remap_close_column_l` (`ld = 1`, scratch on the stack): for callers
      !! that hold a plain column.  A kernel with a warp-blocked workspace calls the
      !! core directly; the arithmetic is the core's, so both give the same bits.
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
      real(wp), intent(inout) :: dz_new(nz)
      integer, intent(in) :: k_hint
      real(wp) :: wsl(1, NZ_STACK_MAX + 1, REMAP_CLOSE_NSLOT)
      call remap_close_column_l(1, nz, dz_old(1), dz_new(1), k_hint, wsl(1, 1, 1), wsl(1, 1, 2))
   end subroutine remap_close_column

   pure subroutine remap_column(method, nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif)
      !$acc routine seq
      !! Dispatch to the requested remapping method.
      integer, intent(in) :: method
         !! REMAP_PCM, REMAP_PLM, REMAP_PPM, REMAP_PPM_H4, or REMAP_PQM
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
      real(wp), intent(in) :: dz_new(nz)
      real(wp), intent(in) :: q_old(nz)
      real(wp), intent(out) :: q_new(nz)
      logical, intent(in), optional :: bnd_extrap
         !! Boundary extrapolation (MOM6 `BOUNDARY_EXTRAPOLATION`).
         !! Absent or `.false.` (the default) ⇒ the boundary cells `k=1`
         !! and `k=nz` reconstruct as PCM, which is first-order there.
         !! `.true.` ⇒ `boundary_half_jump`, the linear-exact one-sided
         !! closure.  Ignored by PCM (no reconstruction to close).
      logical, intent(in), optional :: nonunif
         !! Non-uniform-grid reconstruction weights
         !! (`[vcoord] remap_nonuniform_weights`).  Absent or `.false.`
         !! (the default) ⇒ PLM's slope and PPM's edge estimate use their
         !! equal-thickness specialisations, which are linear-exact only on
         !! a uniform SOURCE column.  `.true.` ⇒ the Colella & Woodward
         !! (1984) (1.6)-(1.8) thickness-weighted forms, linear-exact on any
         !! source column.  Inert for PCM; reaches PPM_H4/PQM only through
         !! their small-`nz` fallbacks, their own stencils already being
         !! thickness-weighted.

      logical :: be, nu
      be = .false.
      if (present(bnd_extrap)) be = bnd_extrap
      nu = .false.
      if (present(nonunif)) nu = nonunif

      select case (method)
      case (REMAP_PCM)
         call remap_column_pcm(nz, dz_old, dz_new, q_old, q_new)
      case (REMAP_PLM)
         call remap_column_plm(nz, dz_old, dz_new, q_old, q_new, be, nu)
      case (REMAP_PPM)
         call remap_column_ppm(nz, dz_old, dz_new, q_old, q_new, be, nu)
      case (REMAP_PPM_H4)
         call remap_column_ppm_h4(nz, dz_old, dz_new, q_old, q_new, be, nu)
      case (REMAP_PQM)
         call remap_column_pqm(nz, dz_old, dz_new, q_old, q_new, be, nu)
      case default
         call remap_column_plm(nz, dz_old, dz_new, q_old, q_new, be, nu)
      end select
   end subroutine remap_column

   pure subroutine remap_column_pcm(nz, dz_old, dz_new, q_old, q_new)
      !$acc routine seq
      !! 1-D entry point of `remap_column_pcm_l` (`ld = 1`, scratch on the stack): for callers
      !! that hold a plain column.  A kernel with a warp-blocked workspace calls the
      !! core directly; the arithmetic is the core's, so both give the same bits.
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
      real(wp), intent(in) :: dz_new(nz)
      real(wp), intent(in) :: q_old(nz)
      real(wp), intent(out) :: q_new(nz)
      real(wp) :: wsl(1, NZ_STACK_MAX + 1, PCM_NSLOT)
      call remap_column_pcm_l(1, nz, dz_old(1), dz_new(1), q_old(1), q_new(1), wsl(1, 1, 1), &
                              wsl(1, 1, 2))
   end subroutine remap_column_pcm

   pure subroutine remap_column_plm(nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif)
      !$acc routine seq
      !! 1-D entry point of `remap_column_plm_l` (`ld = 1`, scratch on the stack): for callers
      !! that hold a plain column.  A kernel with a warp-blocked workspace calls the
      !! core directly; the arithmetic is the core's, so both give the same bits.
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
      real(wp), intent(in) :: dz_new(nz)
      real(wp), intent(in) :: q_old(nz)
      real(wp), intent(out) :: q_new(nz)
      logical, intent(in), optional :: bnd_extrap
      logical, intent(in), optional :: nonunif
      real(wp) :: wsl(1, NZ_STACK_MAX + 1, PLM_NSLOT)
      call remap_column_plm_l(1, nz, dz_old(1), dz_new(1), q_old(1), q_new(1), bnd_extrap, &
                              nonunif, wsl(1, 1, 1), wsl(1, 1, 2), wsl(1, 1, 3))
   end subroutine remap_column_plm

   pure subroutine remap_column_ppm(nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif)
      !$acc routine seq
      !! 1-D entry point of `remap_column_ppm_l` (`ld = 1`, scratch on the stack): for callers
      !! that hold a plain column.  A kernel with a warp-blocked workspace calls the
      !! core directly; the arithmetic is the core's, so both give the same bits.
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
      real(wp), intent(in) :: dz_new(nz)
      real(wp), intent(in) :: q_old(nz)
      real(wp), intent(out) :: q_new(nz)
      logical, intent(in), optional :: bnd_extrap
      logical, intent(in), optional :: nonunif
      real(wp) :: wsl(1, NZ_STACK_MAX + 1, PPM_NSLOT)
      call remap_column_ppm_l(1, nz, dz_old(1), dz_new(1), q_old(1), q_new(1), bnd_extrap, &
                              nonunif, wsl(1, 1, 1), wsl(1, 1, 2), wsl(1, 1, 3), wsl(1, 1, 4), &
                              wsl(1, 1, 5), wsl(1, 1, 6))
   end subroutine remap_column_ppm

   pure subroutine remap_column_ppm_h4(nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif)
      !$acc routine seq
      !! 1-D entry point of `remap_column_ppm_h4_l` (`ld = 1`, scratch on the stack): for callers
      !! that hold a plain column.  A kernel with a warp-blocked workspace calls the
      !! core directly; the arithmetic is the core's, so both give the same bits.
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
      real(wp), intent(in) :: dz_new(nz)
      real(wp), intent(in) :: q_old(nz)
      real(wp), intent(out) :: q_new(nz)
      logical, intent(in), optional :: bnd_extrap
      logical, intent(in), optional :: nonunif
      real(wp) :: wsl(1, NZ_STACK_MAX + 1, PPM_H4_NSLOT)
      call remap_column_ppm_h4_l(1, nz, dz_old(1), dz_new(1), q_old(1), q_new(1), bnd_extrap, &
                                 nonunif, wsl(1, 1, 1), wsl(1, 1, 2), wsl(1, 1, 3), &
                                 wsl(1, 1, 4), wsl(1, 1, 5))
   end subroutine remap_column_ppm_h4

   pure subroutine remap_column_pqm(nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif)
      !$acc routine seq
      !! 1-D entry point of `remap_column_pqm_l` (`ld = 1`, scratch on the stack): for callers
      !! that hold a plain column.  A kernel with a warp-blocked workspace calls the
      !! core directly; the arithmetic is the core's, so both give the same bits.
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
      real(wp), intent(in) :: dz_new(nz)
      real(wp), intent(in) :: q_old(nz)
      real(wp), intent(out) :: q_new(nz)
      logical, intent(in), optional :: bnd_extrap
      logical, intent(in), optional :: nonunif
      real(wp) :: wsl(1, NZ_STACK_MAX + 1, REMAP_NSLOT)
      call remap_column_pqm_l(1, nz, dz_old(1), dz_new(1), q_old(1), q_new(1), bnd_extrap, &
                              nonunif, wsl(1, 1, 1), wsl(1, 1, 2), wsl(1, 1, 3), wsl(1, 1, 4), &
                              wsl(1, 1, 5), wsl(1, 1, 6), wsl(1, 1, 7), wsl(1, 1, 8), &
                              wsl(1, 1, 9), wsl(1, 1, 10), wsl(1, 1, 11), wsl(1, 1, 12), &
                              wsl(1, 1, 13), wsl(1, 1, 14), wsl(1, 1, 15), wsl(1, 1, 16), &
                              wsl(1, 1, 17))
   end subroutine remap_column_pqm

#include "rdb_remap_column_core.inc"

end module rdb_remap_column
