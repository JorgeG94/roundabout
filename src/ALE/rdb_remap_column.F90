!! Conservative vertical remapping for ALE coordinates
module rdb_remap_column
   !! Pure per-column conservative vertical remap, shared by both backends.
   !! Reconstructions: PCM (donor cell), PLM (minmod), PPM (Colella & Woodward 1984),
   !! PPM_H4 (non-uniform 4th-order edges) and PQM (piecewise quartic), the last two
   !! from White & Adcroft (2008).
   !!
   !! Pure, so they run inside `do concurrent` (one thread per column, O(nz) sweep).
   !! Conserves sum(q_new*dz_new) = sum(q_old*dz_old) when sum(dz_old) = sum(dz_new).
   !!
   !! **Two entry points per method, one arithmetic.** The `*_l` cores take a lane stride
   !! `ld` and read each column array as `x(1, k)` on an `x(ld, n)` dummy, so a kernel passes
   !! one lane of a warp-blocked workspace (`ld = WS_LANES`). The 1-D routines
   !! (`remap_column`, `remap_column_ppm`, ...) are for host callers only and call their core
   !! with `ld = 1`. The cores are in `rdb_remap_column_core.inc`, which GPU kernel modules
   !! include so they inline (`rdb_ocean_remap`).
   !!
   !! **Boundary-cell closure.** By default `k=1` and `k=nz` collapse to PCM, so the remap is
   !! first order in the two boundary-adjacent cells. `bnd_extrap` selects the linear-exact
   !! one-sided edge pair (`boundary_half_jump`), exact for a profile linear in z. Default
   !! `.false.`.
   !!
   !! **Non-uniform-grid weights.** PLM's slope and PPM's edge estimate assume a uniform
   !! source column, so a linear-in-z profile is not reproduced on a stretched one. `nonunif`
   !! selects the thickness-weighted forms (CW84 eqs (1.6)-(1.8)). PPM_H4 and PQM are already
   !! thickness-weighted. Default `.false.`.
   use rdb_constants, only: wp, H_DIV_EPS, H_VANISHED, REMAP_PCM, REMAP_PLM, REMAP_PPM, &
                            REMAP_PPM_H4, REMAP_PQM
   implicit none
   private

   public :: remap_column
   public :: remap_column_l
   public :: remap_close_column
   public :: remap_close_column_l
   integer, parameter, public :: REMAP_NSLOT = 17
      !! Workspace slots `remap_column_l` needs (PQM's; every other method
      !! uses a prefix of them), each `nz + 1` long.
   integer, parameter :: REMAP_CLOSE_NSLOT = 2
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
      !$omp declare target
      !! Precondition test for one remap column, as a `pure` predicate; the caller decides
      !! what a violation means. Both must hold:
      !!   * `dz_old(k) >= 0` and `dz_new(k) >= 0`: a negative thickness makes `z_old`
      !!     non-monotone and the sweep creates mass, with no NaN.
      !!   * `sum(dz_old) == sum(dz_new)`: a short target drops its tail, a long one dilutes
      !!     the outermost cell.
      !!
      !! The kernels do not check either (a branch per column in the hot loop). A
      !! cadence-bounded caller asserts them with this predicate; `rdb_ocean_remap` makes the
      !! totals equal with `remap_close_column` first.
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
      !! 1-D entry point of `remap_close_column_l` (`ld = 1`, scratch sized by `nz`): for HOST callers
      !! that hold a plain column.  A kernel with a warp-blocked workspace calls the
      !! core directly; the arithmetic is the core's, so both give the same bits.
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
      real(wp), intent(inout) :: dz_new(nz)
      integer, intent(in) :: k_hint
      real(wp) :: wsl(1, nz + 1, REMAP_CLOSE_NSLOT)
      call remap_close_column_l(1, nz, dz_old(1), dz_new(1), k_hint, wsl(1, 1, 1), wsl(1, 1, 2))
   end subroutine remap_close_column

   pure subroutine remap_column(method, nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif)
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
      !! 1-D entry point of `remap_column_pcm_l` (`ld = 1`, scratch sized by `nz`): for HOST callers
      !! that hold a plain column.  A kernel with a warp-blocked workspace calls the
      !! core directly; the arithmetic is the core's, so both give the same bits.
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
      real(wp), intent(in) :: dz_new(nz)
      real(wp), intent(in) :: q_old(nz)
      real(wp), intent(out) :: q_new(nz)
      real(wp) :: wsl(1, nz + 1, PCM_NSLOT)
      call remap_column_pcm_l(1, nz, dz_old(1), dz_new(1), q_old(1), q_new(1), wsl(1, 1, 1), &
                              wsl(1, 1, 2))
   end subroutine remap_column_pcm

   pure subroutine remap_column_plm(nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif)
      !! 1-D entry point of `remap_column_plm_l` (`ld = 1`, scratch sized by `nz`): for HOST callers
      !! that hold a plain column.  A kernel with a warp-blocked workspace calls the
      !! core directly; the arithmetic is the core's, so both give the same bits.
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
      real(wp), intent(in) :: dz_new(nz)
      real(wp), intent(in) :: q_old(nz)
      real(wp), intent(out) :: q_new(nz)
      logical, intent(in), optional :: bnd_extrap
      logical, intent(in), optional :: nonunif
      real(wp) :: wsl(1, nz + 1, PLM_NSLOT)
      call remap_column_plm_l(1, nz, dz_old(1), dz_new(1), q_old(1), q_new(1), bnd_extrap, &
                              nonunif, wsl(1, 1, 1), wsl(1, 1, 2), wsl(1, 1, 3))
   end subroutine remap_column_plm

   pure subroutine remap_column_ppm(nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif)
      !! 1-D entry point of `remap_column_ppm_l` (`ld = 1`, scratch sized by `nz`): for HOST callers
      !! that hold a plain column.  A kernel with a warp-blocked workspace calls the
      !! core directly; the arithmetic is the core's, so both give the same bits.
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
      real(wp), intent(in) :: dz_new(nz)
      real(wp), intent(in) :: q_old(nz)
      real(wp), intent(out) :: q_new(nz)
      logical, intent(in), optional :: bnd_extrap
      logical, intent(in), optional :: nonunif
      real(wp) :: wsl(1, nz + 1, PPM_NSLOT)
      call remap_column_ppm_l(1, nz, dz_old(1), dz_new(1), q_old(1), q_new(1), bnd_extrap, &
                              nonunif, wsl(1, 1, 1), wsl(1, 1, 2), wsl(1, 1, 3), wsl(1, 1, 4), &
                              wsl(1, 1, 5), wsl(1, 1, 6))
   end subroutine remap_column_ppm

   pure subroutine remap_column_ppm_h4(nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif)
      !! 1-D entry point of `remap_column_ppm_h4_l` (`ld = 1`, scratch sized by `nz`): for HOST callers
      !! that hold a plain column.  A kernel with a warp-blocked workspace calls the
      !! core directly; the arithmetic is the core's, so both give the same bits.
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
      real(wp), intent(in) :: dz_new(nz)
      real(wp), intent(in) :: q_old(nz)
      real(wp), intent(out) :: q_new(nz)
      logical, intent(in), optional :: bnd_extrap
      logical, intent(in), optional :: nonunif
      real(wp) :: wsl(1, nz + 1, PPM_H4_NSLOT)
      call remap_column_ppm_h4_l(1, nz, dz_old(1), dz_new(1), q_old(1), q_new(1), bnd_extrap, &
                                 nonunif, wsl(1, 1, 1), wsl(1, 1, 2), wsl(1, 1, 3), &
                                 wsl(1, 1, 4), wsl(1, 1, 5))
   end subroutine remap_column_ppm_h4

   pure subroutine remap_column_pqm(nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif)
      !! 1-D entry point of `remap_column_pqm_l` (`ld = 1`, scratch sized by `nz`): for HOST callers
      !! that hold a plain column.  A kernel with a warp-blocked workspace calls the
      !! core directly; the arithmetic is the core's, so both give the same bits.
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(nz)
      real(wp), intent(in) :: dz_new(nz)
      real(wp), intent(in) :: q_old(nz)
      real(wp), intent(out) :: q_new(nz)
      logical, intent(in), optional :: bnd_extrap
      logical, intent(in), optional :: nonunif
      real(wp) :: wsl(1, nz + 1, REMAP_NSLOT)
      call remap_column_pqm_l(1, nz, dz_old(1), dz_new(1), q_old(1), q_new(1), bnd_extrap, &
                              nonunif, wsl(1, 1, 1), wsl(1, 1, 2), wsl(1, 1, 3), wsl(1, 1, 4), &
                              wsl(1, 1, 5), wsl(1, 1, 6), wsl(1, 1, 7), wsl(1, 1, 8), &
                              wsl(1, 1, 9), wsl(1, 1, 10), wsl(1, 1, 11), wsl(1, 1, 12), &
                              wsl(1, 1, 13), wsl(1, 1, 14), wsl(1, 1, 15), wsl(1, 1, 16), &
                              wsl(1, 1, 17))
   end subroutine remap_column_pqm

#include "rdb_remap_column_core.inc"

end module rdb_remap_column
