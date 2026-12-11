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
   !! `NZ_STACK_MAX` stack array and calls its core with `ld = 1`.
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

   real(wp), parameter :: H_NEGLECT = 1.0e-30_wp
      !! Tiny thickness floor for the PPM_H4 edge singularity guard; only fires
      !! on degenerate (vanishing-layer) columns. White & Adcroft 2008.
   real(wp), parameter :: H_MIN_FRAC = 1.0e-5_wp
      !! Relative thickness floor in the PPM_H4 edge stencil when a consecutive
      !! thickness pair sums to ~0.
   real(wp), parameter :: H_RATIO_FLOOR = 1.0e-12_wp
      !! Relative thickness-ratio floor in the PQM implicit-h4 edge-value
      !! stencil (White & Adcroft 2008, roundoff-safe).
   real(wp), parameter :: PQM_MIN_FRAC = 1.0e-6_wp
      !! Boundary-closure guard for the PQM 4th-order one-sided end fit
      !! (White & Adcroft 2008).

contains

   pure subroutine boundary_half_jump(h_self, h_nbr, dq_up, d)
      !$acc routine seq
      !! Linear-exact half-jump across a BOUNDARY cell (k=1 or k=nz),
      !! where a centred stencil has no second neighbour.
      !!
      !! `dq_up` is the cell-mean increment toward the SURFACE across the
      !! two cell centres (`q(2)-q(1)` at the bed, `q(nz)-q(nz-1)` at the
      !! surface).  The centres are `(h_self + h_nbr)/2` apart, so the
      !! per-metre slope is `dq_up/((h_self+h_nbr)/2)` and the half-jump
      !! across this cell is
      !!
      !!     d = dq_up * h_self / (h_self + h_nbr)
      !!
      !! giving edges `q ± d` that reproduce a profile linear in z EXACTLY,
      !! for any thickness pair.  The default closure — a PCM flatten —
      !! does not: it leaves a first-order reconstruction error in the two
      !! cells adjacent to the boundary.  Same device (and same clamp) as
      !! `rdb_ocean_pgf_reconstruct :: boundary_edges_linear`, which fixed
      !! the mirror-image defect in the FV pressure-gradient quadrature.
      !!
      !! Clamp `|d| <= |dq_up|`: since `h_self/(h_self+h_nbr) < 1` it never
      !! bites on a real thickness pair — it is armour against a degenerate
      !! `h_nbr <= 0`.
      real(wp), intent(in) :: h_self
         !! Thickness of the boundary cell itself.
      real(wp), intent(in) :: h_nbr
         !! Thickness of its single interior neighbour.
      real(wp), intent(in) :: dq_up
         !! Cell-mean increment toward the surface (neighbour -> self at
         !! the surface cell, self -> neighbour at the bed cell).
      real(wp), intent(out) :: d
         !! Half-jump across the boundary cell; edges are `q ± d`.

      d = dq_up*h_self/max(h_self + h_nbr, H_NEGLECT)
      d = sign(min(abs(d), abs(dq_up)), d)
   end subroutine boundary_half_jump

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

   pure subroutine remap_close_column_l(ld, nz, dz_old, dz_new, k_hint, z_old, z_new)
      !$acc routine seq
      !! Close one target column onto its source total, BIT FOR BIT.
      !!
      !! The overlap sweep (see `remap_column_preconditions_ok`) builds the
      !! cumulative stacks `z(k) = z(k-1) + dz(k)` from the bed up and
      !! integrates only the overlap of the two, so a target whose total
      !! differs from the source by round-off (a target builder reaches the
      !! sum by another arithmetic route than the continuity update) either
      !! deletes the source's non-overlapping top sliver (short target; its
      !! content `delta*q_top` is lost) or dilutes the top cell (long
      !! target).  Per call that is ~1 ulp of the column content, but it has
      !! one sign, so it accumulates as a steady drift (cf. the integral
      !! conservation argument of White & Adcroft 2008).
      !!
      !! The residual is put into one layer: the highest layer at or below
      !! `k_hint` that is live (`> H_VANISHED`), so a collapsed or filler top
      !! layer never absorbs it.  That layer is SOLVED for, not nudged:
      !! `t = sum(dz_old) - (the other layers)`, summed in the sweep's order
      !! (`k = 1..nz`, running sum from zero), which is exact in floating
      !! point when the layer is the topmost nonzero one, so the sweep's
      !! `z_new(nz)` equals its `z_old(nz)` with no hidden real-arithmetic
      !! error left (a `t + residual` update can sum to the right float while
      !! `t` is a rounding off, a one-sided per-column leak).  A running-sum
      !! check, walking `t` by its own spacing, covers filler layers above
      !! it.  A column already closed is untouched (bit-identical), as is one
      !! whose mismatch exceeds `REMAP_CLOSE_RTOL` (a real defect the
      !! precondition scan reports) or whose absorbing layer would go negative.
      integer, intent(in) :: ld
         !! Lane stride: 1 for a plain column, `WS_LANES` for one lane of a
         !! warp-blocked workspace (`rdb_constants :: WS_LANES`).
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(ld, nz)
         !! Source-column thicknesses (never modified).
      real(wp), intent(inout) :: dz_new(ld, nz)
         !! Target-column thicknesses; one layer absorbs the residual.
      integer, intent(in) :: k_hint
         !! Search for the absorbing layer starts here and goes down;
         !! `k_hint >= nz` or `<= 0` starts at the surface layer `nz`.
      real(wp), intent(inout) :: z_old(ld, 0:nz)
      real(wp), intent(inout) :: z_new(ld, 0:nz)
      real(wp) :: s_old, res, t
      integer :: k, kc, it

      ! Every sum here is the sweep's own ARRAY recurrence `z(k) = z(k-1) +
      ! dz(k)`, never a scalar `s = s + dz(k)` reduction: an optimising CPU
      ! compiler may vectorise a scalar reduction and reassociate it
      ! (nvfortran `-fast` does), which sums in a different order from the
      ! sweep and leaves the column a rounding off.  A recurrence through an
      ! array carries a true dependence and keeps the order.
      z_old(1, 0) = 0.0_wp
      z_new(1, 0) = 0.0_wp
      do k = 1, nz
         z_old(1, k) = z_old(1, k - 1) + dz_old(1, k)
         z_new(1, k) = z_new(1, k - 1) + dz_new(1, k)
      end do
      s_old = z_old(1, nz)
      res = s_old - z_new(1, nz)
      if (res == 0.0_wp) return
      if (.not. (abs(res) <= REMAP_CLOSE_RTOL*abs(s_old))) return

      kc = nz
      if (k_hint > 0 .and. k_hint < nz) kc = k_hint
      do while (kc >= 1)
         if (dz_new(1, kc) > H_VANISHED) exit
         kc = kc - 1
      end do
      if (kc < 1) return

      ! Exact solve first: with every other layer fixed, `t = s_old - rest`
      ! where `rest` is the sweep-order stack below the layer (`z_new(kc-1)`)
      ! with `t` still to come.  When the absorbing layer is the topmost
      ! nonzero one (the usual case) `s_old - z_new(kc-1)` is exact, so the
      ! stack lands on `s_old` with NO real-arithmetic mismatch left.  (A
      ! first-order `t + res` update can leave `t` a rounding off the exact
      ! value while still summing to `s_old` in floating point: that hidden
      ! error is one-sided per column and accumulates as a heat drift.)
      t = s_old - z_new(1, kc - 1)
      do k = kc + 1, nz
         t = t - dz_new(1, k)
      end do
      do it = 1, 40
         if (t < 0.0_wp) return
         ! Re-stack with `t` in place of layer `kc`, in the sweep's order.
         do k = kc, nz
            if (k == kc) then
               z_new(1, k) = z_new(1, k - 1) + t
            else
               z_new(1, k) = z_new(1, k - 1) + dz_new(1, k)
            end if
         end do
         res = s_old - z_new(1, nz)
         if (res == 0.0_wp) exit
         ! A layer above `kc` (a filler) can leave the exact solve a rounding
         ! off: walk `t` by its own spacing until the stack matches.
         t = t + sign(spacing(t), res)
      end do
      dz_new(1, kc) = t
   end subroutine remap_close_column_l

   pure subroutine plm_slope_nonuniform(h_l, h_c, h_r, q_l, q_c, q_r, slope)
      !$acc routine seq
      !! Thickness-weighted PLM slope — Colella & Woodward (1984) eq (1.7)
      !! with the (1.8) bound, the form MOM6 ships as `PLM_slope_cw`.
      !!
      !! Returns the HALF-jump across the cell (the module's `slope`
      !! convention: `q_hat(xi) = q + slope*(2*xi - 1)`), i.e. half CW84's
      !! `delta a_j`.  For a profile linear in `z` the unlimited estimate is
      !! exactly `a*h_c` at ANY thickness triple, and the bound
      !! `2*min(q_c - q_min, q_max - q_c)` is then `a*min(h_l+h_c, h_c+h_r)`
      !! which never bites — so the reconstruction is linear-exact.
      !!
      !! **This is NOT the shipped formula's equal-thickness limit**, and the
      !! difference is deliberate: on a uniform column (1.7) collapses to the
      !! CENTRED difference `0.5*(dq_l + dq_r)` under the (1.8) bound, where
      !! the shipped kernel uses the strictly more diffusive
      !! `0.5*minmod(dq_l, dq_r)`.  So switching the knob on changes the PLM
      !! answer even on an unstretched column — it swaps minmod for the CW84
      !! limiter, which is what MOM6 ships as `PLM_slope_cw` and the only
      !! h-weighted PLM slope that is second-order rather than first-order at
      !! a smooth extremum.  (PPM's path, by contrast, reduces exactly; see
      !! `ppm_jump_nonuniform`.)  Both remain monotone: the (1.8) bound keeps
      !! the reconstructed edges inside the three cell means.
      !!
      !! `H_DIV_EPS` (not `H_NEGLECT`) armours the denominators: every one of
      !! them is a SUM of thicknesses, already non-negative by the caller's
      !! precondition, so this is the pure 1/0 role and nothing else.
      real(wp), intent(in) :: h_l
         !! Thickness of the cell below (toward the bed).
      real(wp), intent(in) :: h_c
         !! Thickness of the cell being reconstructed.
      real(wp), intent(in) :: h_r
         !! Thickness of the cell above (toward the surface).
      real(wp), intent(in) :: q_l
         !! Cell mean below.
      real(wp), intent(in) :: q_c
         !! Cell mean here.
      real(wp), intent(in) :: q_r
         !! Cell mean above.
      real(wp), intent(out) :: slope
         !! Limited half-jump across the cell.

      real(wp) :: sig_l, sig_r, sig_c, q_min, q_max

      sig_l = q_c - q_l
      sig_r = q_r - q_c
      sig_c = (h_c/(h_l + h_c + h_r + H_DIV_EPS))* &
              ((2.0_wp*h_l + h_c)/(h_c + h_r + H_DIV_EPS)*sig_r &
               + (h_c + 2.0_wp*h_r)/(h_l + h_c + H_DIV_EPS)*sig_l)
      if (sig_l*sig_r > 0.0_wp) then
         q_min = min(q_l, q_c, q_r)
         q_max = max(q_l, q_c, q_r)
         slope = 0.5_wp*sign(min(abs(sig_c), &
                                 2.0_wp*min(q_c - q_min, q_max - q_c)), sig_c)
      else
         slope = 0.0_wp
      end if
   end subroutine plm_slope_nonuniform

   pure subroutine ppm_edge_two_cell(h_l, h_r, q_l, q_r, edge)
      !$acc routine seq
      !! Thickness-weighted two-cell interface value — the non-uniform
      !! generalisation of `0.5*(q_l + q_r)`.
      !!
      !! For a profile linear in `z` the cell means sit at the cell CENTRES,
      !! which are `(h_l + h_r)/2` apart, and the shared interface is `h_l/2`
      !! above the left centre; the weights `h_r/(h_l+h_r)`, `h_l/(h_l+h_r)`
      !! are exactly that interpolation.  Used where CW84 (1.6) has no
      !! stencil — the `1|2` and `(nz-1)|nz` edges.
      real(wp), intent(in) :: h_l
         !! Thickness of the cell below the interface.
      real(wp), intent(in) :: h_r
         !! Thickness of the cell above the interface.
      real(wp), intent(in) :: q_l
         !! Cell mean below.
      real(wp), intent(in) :: q_r
         !! Cell mean above.
      real(wp), intent(out) :: edge
         !! Interface value.

      edge = (q_l*h_r + q_r*h_l)/(h_l + h_r + H_DIV_EPS)
   end subroutine ppm_edge_two_cell

   pure subroutine ppm_jump_nonuniform(h_l, h_c, h_r, q_l, q_c, q_r, dq)
      !$acc routine seq
      !! Colella & Woodward (1984) eq (1.7) — the thickness-weighted
      !! second-order jump `delta a` across the cell, which eq (1.6)
      !! consumes.  Returned UNLIMITED, deliberately.
      !!
      !! CW84 feeds (1.6) the (1.8)-limited `delta_m a`, and MOM6's explicit
      !! H4 edge estimate does not limit either.  Here the unlimited estimate
      !! is the right choice for two reasons: the Colella-Woodward limiter
      !! this module already runs over the assembled edges (step 2 of
      !! `remap_column_ppm`) does that job downstream, and leaving (1.7)
      !! unlimited is what makes the whole non-uniform path reduce EXACTLY to
      !! the shipped `(7/12, -1/12)` estimate on an equal-thickness column,
      !! for ANY profile rather than only for a monotone one.  That is the
      !! property that bounds how far a shipped answer can move when the knob
      !! is switched on: only by the non-uniformity it was introduced to fix.
      real(wp), intent(in) :: h_l
         !! Thickness of the cell below.
      real(wp), intent(in) :: h_c
         !! Thickness of this cell.
      real(wp), intent(in) :: h_r
         !! Thickness of the cell above.
      real(wp), intent(in) :: q_l
         !! Cell mean below.
      real(wp), intent(in) :: q_c
         !! Cell mean here.
      real(wp), intent(in) :: q_r
         !! Cell mean above.
      real(wp), intent(out) :: dq
         !! Full jump across the cell.

      dq = (h_c/(h_l + h_c + h_r + H_DIV_EPS))* &
           ((2.0_wp*h_l + h_c)/(h_c + h_r + H_DIV_EPS)*(q_r - q_c) &
            + (h_c + 2.0_wp*h_r)/(h_l + h_c + H_DIV_EPS)*(q_c - q_l))
   end subroutine ppm_jump_nonuniform

   pure subroutine ppm_edge_nonuniform(h0, h1, h2, h3, q1, q2, dq1, dq2, edge)
      !$acc routine seq
      !! Colella & Woodward (1984) eq (1.6): the fourth-order interface value
      !! between cells 1 and 2 on a NON-UNIFORM stencil `h0,h1,h2,h3`.
      !!
      !! On equal thicknesses the whole correction term collapses and this
      !! becomes `(7/12)(q1 + q2) - (1/12)(q0 + q3)`, the shipped estimate.
      !! On a stretched column the correction is what makes it consistent:
      !! substituting a profile linear in `z` (so `dq1 = a*h1`, `dq2 = a*h2`)
      !! the three correction terms cancel IDENTICALLY, leaving
      !! `q1 + (h1/(h1+h2))*(q2-q1)`, which is the exact interface value.
      real(wp), intent(in) :: h0
         !! Thickness two cells below the interface.
      real(wp), intent(in) :: h1
         !! Thickness of the cell just below the interface.
      real(wp), intent(in) :: h2
         !! Thickness of the cell just above the interface.
      real(wp), intent(in) :: h3
         !! Thickness two cells above the interface.
      real(wp), intent(in) :: q1
         !! Cell mean just below the interface.
      real(wp), intent(in) :: q2
         !! Cell mean just above the interface.
      real(wp), intent(in) :: dq1
         !! Limited CW84 (1.7) jump of the cell below.
      real(wp), intent(in) :: dq2
         !! Limited CW84 (1.7) jump of the cell above.
      real(wp), intent(out) :: edge
         !! Interface value.

      real(wp) :: dq21, wa, wb, i_h12

      dq21 = q2 - q1
      i_h12 = 1.0_wp/(h1 + h2 + H_DIV_EPS)
      wa = (h0 + h1)/(2.0_wp*h1 + h2 + H_DIV_EPS)
      wb = (h2 + h3)/(h1 + 2.0_wp*h2 + H_DIV_EPS)
      edge = q1 + h1*i_h12*dq21 &
             + (2.0_wp*h1*h2*i_h12*(wa - wb)*dq21 - h1*wa*dq2 + h2*wb*dq1) &
             /(h0 + h1 + h2 + h3 + H_DIV_EPS)
   end subroutine ppm_edge_nonuniform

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

   pure subroutine remap_column_l(method, ld, nz, nzw, dz_old, dz_new, q_old, q_new, &
                                  bnd_extrap, nonunif, wsl)
      !$acc routine seq
      !! `remap_column` on lane-strided columns: the dispatcher a kernel with a
      !! warp-blocked workspace calls.  `wsl` is that lane's `REMAP_NSLOT`
      !! scratch slots (actual argument `ws(lane, 1, s0, blk)`), each `nzw >=
      !! nz + 1` long; the methods' scratch is a prefix of them.  Same cores,
      !! hence the same bits, as the 1-D `remap_column`.
      integer, intent(in) :: method
         !! REMAP_PCM, REMAP_PLM, REMAP_PPM, REMAP_PPM_H4, or REMAP_PQM
      integer, intent(in) :: ld
         !! Lane stride (`WS_LANES`, or 1 for a plain column).
      integer, intent(in) :: nz
      integer, intent(in) :: nzw
         !! Slot length of `wsl`, `>= nz + 1`.
      real(wp), intent(in) :: dz_old(ld, nz)
      real(wp), intent(in) :: dz_new(ld, nz)
      real(wp), intent(in) :: q_old(ld, nz)
      real(wp), intent(out) :: q_new(ld, nz)
      logical, intent(in) :: bnd_extrap
         !! As `remap_column`'s `bnd_extrap`, required here.
      logical, intent(in) :: nonunif
         !! As `remap_column`'s `nonunif`, required here.
      real(wp), intent(inout) :: wsl(ld, nzw, REMAP_NSLOT)

      select case (method)
      case (REMAP_PCM)
         call remap_column_pcm_l(ld, nz, dz_old, dz_new, q_old, q_new, wsl(1, 1, 1), wsl(1, 1, 2))
      case (REMAP_PPM)
         call remap_column_ppm_l(ld, nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif, &
                                 wsl(1, 1, 1), wsl(1, 1, 2), wsl(1, 1, 3), wsl(1, 1, 4), &
                                 wsl(1, 1, 5), wsl(1, 1, 6))
      case (REMAP_PPM_H4)
         call remap_column_ppm_h4_l(ld, nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif, &
                                    wsl(1, 1, 1), wsl(1, 1, 2), wsl(1, 1, 3), wsl(1, 1, 4), &
                                    wsl(1, 1, 5))
      case (REMAP_PQM)
         call remap_column_pqm_l(ld, nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif, &
                                 wsl(1, 1, 1), wsl(1, 1, 2), wsl(1, 1, 3), wsl(1, 1, 4), &
                                 wsl(1, 1, 5), wsl(1, 1, 6), wsl(1, 1, 7), wsl(1, 1, 8), &
                                 wsl(1, 1, 9), wsl(1, 1, 10), wsl(1, 1, 11), wsl(1, 1, 12), &
                                 wsl(1, 1, 13), wsl(1, 1, 14), wsl(1, 1, 15), wsl(1, 1, 16), &
                                 wsl(1, 1, 17))
      case default
         ! REMAP_PLM and anything unrecognised, as `remap_column`.
         call remap_column_plm_l(ld, nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif, &
                                 wsl(1, 1, 1), wsl(1, 1, 2), wsl(1, 1, 3))
      end select
   end subroutine remap_column_l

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

   pure subroutine remap_column_pcm_l(ld, nz, dz_old, dz_new, q_old, q_new, z_old, z_new)
      !$acc routine seq
      !! Piecewise-constant (donor cell) remap. Diffusive, guaranteed monotone.
      integer, intent(in) :: ld
         !! Lane stride: 1 for a plain column, `WS_LANES` for one lane of a
         !! warp-blocked workspace (`rdb_constants :: WS_LANES`).
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(ld, nz)
         !! Old layer thicknesses (must sum to same total as dz_new)
      real(wp), intent(in) :: dz_new(ld, nz)
         !! New layer thicknesses
      real(wp), intent(in) :: q_old(ld, nz)
         !! Old cell-average scalar values
      real(wp), intent(out) :: q_new(ld, nz)
         !! New cell-average scalar values (conservative)

      real(wp), intent(inout) :: z_old(ld, 0:nz)
      real(wp), intent(inout) :: z_new(ld, 0:nz)
      real(wp) :: z_lo, z_hi, overlap, integral
      integer :: k, ko, ko_start

      ! Build interface positions (cumulative sum from bottom)
      z_old(1, 0) = 0.0_wp
      z_new(1, 0) = 0.0_wp
      do k = 1, nz
         z_old(1, k) = z_old(1, k - 1) + dz_old(1, k)
         z_new(1, k) = z_new(1, k - 1) + dz_new(1, k)
      end do

      ! Sweep: for each new layer, integrate PCM from old layers
      ko_start = 1
      do k = 1, nz
         if (dz_new(1, k) <= 0.0_wp) then
            q_new(1, k) = 0.0_wp
            cycle
         end if

         integral = 0.0_wp
         do ko = ko_start, nz
            z_lo = max(z_new(1, k - 1), z_old(1, ko - 1))
            z_hi = min(z_new(1, k), z_old(1, ko))
            overlap = z_hi - z_lo

            if (overlap <= 0.0_wp) then
               if (z_old(1, ko) > z_new(1, k)) exit
               cycle
            end if

            integral = integral + q_old(1, ko)*overlap

            ! Advance scan: if old layer fully consumed, next new layer
            ! can start from the next old layer
            if (z_old(1, ko) <= z_new(1, k)) ko_start = ko
         end do

         q_new(1, k) = integral/dz_new(1, k)
      end do
   end subroutine remap_column_pcm_l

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

   pure subroutine remap_column_plm_l(ld, nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif, &
                                      z_old, z_new, slope)
      !$acc routine seq
      !! Piecewise-linear (minmod-limited) remap. Monotone (no new extrema).
      !! Per old layer k: q_hat(xi) = q(k) + slope(k)*(2*xi - 1), xi in [0,1],
      !! slope(k) = 0.5*minmod(q(k+1)-q(k), q(k)-q(k-1)).
      !! `bnd_extrap` (absent/.false. = default) closes the boundary cells
      !! with `boundary_half_jump` instead of the PCM flatten — see
      !! `remap_column`.  `nonunif` (absent/.false. = default) replaces the
      !! minmod half-difference — which assumes EQUAL source thicknesses —
      !! with the thickness-weighted CW84 (1.7)/(1.8) slope; see
      !! `plm_slope_nonuniform`.
      integer, intent(in) :: ld
         !! Lane stride: 1 for a plain column, `WS_LANES` for one lane of a
         !! warp-blocked workspace (`rdb_constants :: WS_LANES`).
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(ld, nz)
         !! Old layer thicknesses
      real(wp), intent(in) :: dz_new(ld, nz)
         !! New layer thicknesses
      real(wp), intent(in) :: q_old(ld, nz)
         !! Old cell-average scalar values
      real(wp), intent(out) :: q_new(ld, nz)
         !! New cell-average scalar values (conservative)
      logical, intent(in), optional :: bnd_extrap
         !! Linear-exact boundary-cell closure (MOM6 BOUNDARY_EXTRAPOLATION).
      logical, intent(in), optional :: nonunif
         !! Non-uniform-grid slope weights (CW84 1.7/1.8).

      real(wp), intent(inout) :: z_old(ld, 0:nz)
      real(wp), intent(inout) :: z_new(ld, 0:nz)
      real(wp), intent(inout) :: slope(ld, nz)
      real(wp) :: z_lo, z_hi, overlap, integral
      real(wp) :: xi_lo, xi_hi, dq_l, dq_r
      logical :: nu
      integer :: k, ko, ko_start

      nu = .false.
      if (present(nonunif)) nu = nonunif

      ! Single-layer case: identity remap
      if (nz == 1) then
         q_new(1, 1) = q_old(1, 1)
         return
      end if

      ! Build interface positions
      z_old(1, 0) = 0.0_wp
      z_new(1, 0) = 0.0_wp
      do k = 1, nz
         z_old(1, k) = z_old(1, k - 1) + dz_old(1, k)
         z_new(1, k) = z_new(1, k - 1) + dz_new(1, k)
      end do

      ! Compute minmod-limited slopes
      ! slope(k) = half the limited difference across the layer
      slope(1, 1) = 0.0_wp
      if (nu) then
         do k = 2, nz - 1
            call plm_slope_nonuniform(dz_old(1, k - 1), dz_old(1, k), dz_old(1, k + 1), &
                                      q_old(1, k - 1), q_old(1, k), q_old(1, k + 1), slope(1, k))
         end do
      else
         do k = 2, nz - 1
            dq_l = q_old(1, k) - q_old(1, k - 1)
            dq_r = q_old(1, k + 1) - q_old(1, k)
            if (dq_l*dq_r > 0.0_wp) then
               slope(1, k) = 0.5_wp*sign(min(abs(dq_l), abs(dq_r)), dq_l)
            else
               slope(1, k) = 0.0_wp
            end if
         end do
      end if
      slope(1, nz) = 0.0_wp
      ! Boundary cells: PCM flatten by default; the linear-exact one-sided
      ! half-jump when boundary extrapolation is requested.
      if (present(bnd_extrap)) then
         if (bnd_extrap) then
            call boundary_half_jump(dz_old(1, 1), dz_old(1, 2), q_old(1, 2) - q_old(1, 1), &
                                    slope(1, 1))
            call boundary_half_jump(dz_old(1, nz), dz_old(1, nz - 1), &
                                    q_old(1, nz) - q_old(1, nz - 1), slope(1, nz))
         end if
      end if

      ! Sweep: for each new layer, integrate PLM from old layers
      ko_start = 1
      do k = 1, nz
         if (dz_new(1, k) <= 0.0_wp) then
            q_new(1, k) = 0.0_wp
            cycle
         end if

         integral = 0.0_wp
         do ko = ko_start, nz
            z_lo = max(z_new(1, k - 1), z_old(1, ko - 1))
            z_hi = min(z_new(1, k), z_old(1, ko))
            overlap = z_hi - z_lo

            if (overlap <= 0.0_wp) then
               if (z_old(1, ko) > z_new(1, k)) exit
               cycle
            end if

            if (dz_old(1, ko) > 0.0_wp) then
               ! Normalised coordinates within old layer ko
               xi_lo = (z_lo - z_old(1, ko - 1))/dz_old(1, ko)
               xi_hi = (z_hi - z_old(1, ko - 1))/dz_old(1, ko)

               ! Integral of q_hat(xi) = q + slope*(2*xi - 1) over [xi_lo, xi_hi]
               ! = (xi_hi - xi_lo) * (q + slope*(xi_hi + xi_lo - 1))
               ! scaled to physical space: * dz_old(ko)
               integral = integral + overlap* &
                          (q_old(1, ko) + slope(1, ko)*(xi_lo + xi_hi - 1.0_wp))
            else
               integral = integral + q_old(1, ko)*overlap
            end if

            if (z_old(1, ko) <= z_new(1, k)) ko_start = ko
         end do

         q_new(1, k) = integral/dz_new(1, k)
      end do
   end subroutine remap_column_plm_l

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

   pure subroutine remap_column_ppm_l(ld, nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif, &
                                      z_old, z_new, q_L, q_R, q6, dq_cw)
      !$acc routine seq
      !! Piecewise-parabolic (Colella & Woodward 1984) remap.
      !! Per old layer k, xi in [0,1]:
      !!   q_hat(xi) = q_L + xi*(q_R - q_L + q6*(1 - xi)), q6 = 6*q_bar - 3*(q_L+q_R)
      !! Edge values: 4th-order interp + CW monotonicity limiting; boundary
      !! layers fall back to PLM-quality edges, or — under `bnd_extrap` —
      !! to the linear-exact one-sided pair (`boundary_half_jump`), which
      !! zeroes `q6` there so the boundary cell carries a straight line.
      !! `nonunif` swaps the `(7/12, -1/12)` edge estimate — an EQUAL-
      !! thickness specialisation — for CW84 (1.6) on the true stencil
      !! thicknesses, and the `1|2` / `(nz-1)|nz` edges for the
      !! thickness-weighted two-cell value; see `ppm_edge_nonuniform`.
      integer, intent(in) :: ld
         !! Lane stride: 1 for a plain column, `WS_LANES` for one lane of a
         !! warp-blocked workspace (`rdb_constants :: WS_LANES`).
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(ld, nz)
         !! Old layer thicknesses
      real(wp), intent(in) :: dz_new(ld, nz)
         !! New layer thicknesses
      real(wp), intent(in) :: q_old(ld, nz)
         !! Old cell-average scalar values
      real(wp), intent(out) :: q_new(ld, nz)
         !! New cell-average scalar values (conservative)
      logical, intent(in), optional :: bnd_extrap
         !! Linear-exact boundary-cell closure (MOM6 BOUNDARY_EXTRAPOLATION).
      logical, intent(in), optional :: nonunif
         !! Non-uniform-grid edge weights (CW84 1.6-1.8).

      real(wp), intent(inout) :: z_old(ld, 0:nz)
      real(wp), intent(inout) :: z_new(ld, 0:nz)
      real(wp), intent(inout) :: q_L(ld, nz)
      real(wp), intent(inout) :: q_R(ld, nz)
      real(wp), intent(inout) :: q6(ld, nz)
      real(wp), intent(inout) :: dq_cw(ld, nz)
      real(wp) :: z_lo, z_hi, overlap, integral
      real(wp) :: xi_lo, xi_hi
      real(wp) :: edge, dq, dq_l, dq_r, q_min, q_max
      real(wp) :: d_bnd
      logical :: be, nu
      integer :: k, ko, ko_start

      be = .false.
      if (present(bnd_extrap)) be = bnd_extrap
      nu = .false.
      if (present(nonunif)) nu = nonunif

      ! Trivial cases
      if (nz == 1) then
         q_new(1, 1) = q_old(1, 1)
         return
      end if
      if (nz == 2) then
         ! With only 2 layers, PPM reduces to PLM
         call remap_column_plm_l(ld, nz, dz_old, dz_new, q_old, q_new, be, nu, z_old, z_new, q_L)
         return
      end if

      ! Build interface positions
      z_old(1, 0) = 0.0_wp
      z_new(1, 0) = 0.0_wp
      do k = 1, nz
         z_old(1, k) = z_old(1, k - 1) + dz_old(1, k)
         z_new(1, k) = z_new(1, k - 1) + dz_new(1, k)
      end do

      ! ---- Step 1: Compute unlimited edge values via 4th-order interp ----
      ! Interior edges (between layers k and k+1) use the 4-cell stencil.
      ! Store in q_R(k) = right edge of layer k = left edge of layer k+1.

      ! Boundary: PCM (layer 1 left, layer nz right)
      q_L(1, 1) = q_old(1, 1)
      q_R(1, nz) = q_old(1, nz)

      if (nu) then
         ! ---- Non-uniform weights: CW84 (1.6) on the true thicknesses ----
         ! Limited per-cell jumps (1.7)+(1.8) feed the (1.6) correction; they
         ! exist only where a centred triple does, k = 2 .. nz-1.
         do k = 2, nz - 1
            call ppm_jump_nonuniform(dz_old(1, k - 1), dz_old(1, k), dz_old(1, k + 1), &
                                     q_old(1, k - 1), q_old(1, k), q_old(1, k + 1), dq_cw(1, k))
         end do
         ! The two edges CW84 (1.6) has no stencil for: thickness-weighted
         ! two-cell interpolation, which is linear-exact (the non-uniform
         ! generalisation of the 0.5 average the uniform path uses there).
         call ppm_edge_two_cell(dz_old(1, 1), dz_old(1, 2), q_old(1, 1), q_old(1, 2), edge)
         q_R(1, 1) = edge
         q_L(1, 2) = edge
         call ppm_edge_two_cell(dz_old(1, nz - 1), dz_old(1, nz), q_old(1, nz - 1), &
                                q_old(1, nz), edge)
         q_R(1, nz - 1) = edge
         q_L(1, nz) = edge
         ! Interior edges with the full four-cell stencil.
         do k = 2, nz - 2
            call ppm_edge_nonuniform(dz_old(1, k - 1), dz_old(1, k), dz_old(1, k + 1), dz_old(1, k + 2), &
                                     q_old(1, k), q_old(1, k + 1), dq_cw(1, k), dq_cw(1, k + 1), edge)
            q_R(1, k) = edge
            q_L(1, k + 1) = edge
         end do
      else
         ! Layer 1 right edge = layer 2 left edge: use 3-cell stencil (one-sided)
         q_R(1, 1) = 0.5_wp*(q_old(1, 1) + q_old(1, 2))
         ! Layer nz left edge = layer nz-1 right edge: use 3-cell stencil
         q_L(1, nz) = 0.5_wp*(q_old(1, nz - 1) + q_old(1, nz))

         ! Interior edges: 4th-order Colella-Woodward interpolation
         ! For uniform layers this gives (7/12)(q_k + q_{k+1}) - (1/12)(q_{k-1} + q_{k+2})
         ! For non-uniform layers, use the simpler weighted average
         do k = 2, nz - 1
            edge = 0.5_wp*(q_old(1, k) + q_old(1, k + 1))
            if (k >= 2 .and. k + 1 <= nz) then
               ! Add 4th-order correction when stencil is available
               dq_l = q_old(1, k) - q_old(1, k - 1)
               dq_r = q_old(1, k + 1) - q_old(1, k)
               if (k - 1 >= 1 .and. k + 2 <= nz) then
                  edge = (7.0_wp/12.0_wp)*(q_old(1, k) + q_old(1, k + 1)) &
                         - (1.0_wp/12.0_wp)*(q_old(1, k - 1) + q_old(1, k + 2))
               end if
            end if
            q_R(1, k) = edge
            q_L(1, k + 1) = edge
         end do

         ! Layer 2 left edge (if nz >= 3, was set above; otherwise use average)
         if (nz >= 3) then
            q_L(1, 2) = q_R(1, 1)
         end if
      end if

      ! ---- Step 2: Colella-Woodward monotonicity limiting ----
      do k = 1, nz
         q_min = q_old(1, k)
         q_max = q_old(1, k)
         if (k > 1) then
            q_min = min(q_min, q_old(1, k - 1))
            q_max = max(q_max, q_old(1, k - 1))
         end if
         if (k < nz) then
            q_min = min(q_min, q_old(1, k + 1))
            q_max = max(q_max, q_old(1, k + 1))
         end if

         ! Clip edges to local bounds
         q_L(1, k) = max(q_min, min(q_max, q_L(1, k)))
         q_R(1, k) = max(q_min, min(q_max, q_R(1, k)))

         ! CW monotonicity: if the cell is a local extremum, flatten
         dq = q_R(1, k) - q_L(1, k)
         dq_l = q_old(1, k) - q_L(1, k)
         dq_r = q_R(1, k) - q_old(1, k)
         if (dq_l*dq_r <= 0.0_wp) then
            ! Local extremum: flatten to PCM
            q_L(1, k) = q_old(1, k)
            q_R(1, k) = q_old(1, k)
         else
            ! Check if parabola overshoots
            ! q6 = 6*q_bar - 3*(q_L + q_R)
            ! The parabola has an extremum inside [0,1] if q6*(q_R - q_L) < 0
            ! and the extremum value exceeds the local bounds.
            q6(1, k) = 6.0_wp*q_old(1, k) - 3.0_wp*(q_L(1, k) + q_R(1, k))
            if (abs(q6(1, k)) > abs(dq)) then
               if (q6(1, k)*dq > 0.0_wp) then
                  ! Overshoot near left edge: adjust q_L
                  q_L(1, k) = 3.0_wp*q_old(1, k) - 2.0_wp*q_R(1, k)
               else
                  ! Overshoot near right edge: adjust q_R
                  q_R(1, k) = 3.0_wp*q_old(1, k) - 2.0_wp*q_L(1, k)
               end if
            end if
         end if

         ! Recompute q6 after limiting
         q6(1, k) = 6.0_wp*q_old(1, k) - 3.0_wp*(q_L(1, k) + q_R(1, k))
      end do

      ! ---- Step 2b: boundary-cell closure (opt-in) ----
      ! The CW limiter above bounds every edge by the cell means it can
      ! see, and at k=1 / k=nz that is a ONE-SIDED bound, so the default
      ! closure collapses those two cells to PCM.  With extrapolation on,
      ! the symmetric one-sided pair replaces it and
      ! q6 = 6q - 3(q_L + q_R) = 0, so the boundary cell carries the exact
      ! straight line whenever q(z) is linear.  Deliberately written AFTER
      ! the limiter: the one-sided clip is precisely what has to be
      ! bypassed here.
      if (be) then
         call boundary_half_jump(dz_old(1, 1), dz_old(1, 2), q_old(1, 2) - q_old(1, 1), d_bnd)
         q_L(1, 1) = q_old(1, 1) - d_bnd
         q_R(1, 1) = q_old(1, 1) + d_bnd
         q6(1, 1) = 0.0_wp
         call boundary_half_jump(dz_old(1, nz), dz_old(1, nz - 1), &
                                 q_old(1, nz) - q_old(1, nz - 1), d_bnd)
         q_L(1, nz) = q_old(1, nz) - d_bnd
         q_R(1, nz) = q_old(1, nz) + d_bnd
         q6(1, nz) = 0.0_wp
      end if

      ! ---- Step 3: Integrate parabolic reconstruction over new layers ----
      ko_start = 1
      do k = 1, nz
         if (dz_new(1, k) <= 0.0_wp) then
            q_new(1, k) = 0.0_wp
            cycle
         end if

         integral = 0.0_wp
         do ko = ko_start, nz
            z_lo = max(z_new(1, k - 1), z_old(1, ko - 1))
            z_hi = min(z_new(1, k), z_old(1, ko))
            overlap = z_hi - z_lo

            if (overlap <= 0.0_wp) then
               if (z_old(1, ko) > z_new(1, k)) exit
               cycle
            end if

            if (dz_old(1, ko) > 0.0_wp) then
               xi_lo = (z_lo - z_old(1, ko - 1))/dz_old(1, ko)
               xi_hi = (z_hi - z_old(1, ko - 1))/dz_old(1, ko)

               ! Parabolic integral
               integral = integral + dz_old(1, ko)*( &
                          (xi_hi - xi_lo)*q_L(1, ko) &
                          + 0.5_wp*(xi_hi*xi_hi - xi_lo*xi_lo)*(q_R(1, ko) - q_L(1, ko) + q6(1, ko)) &
                          - (xi_hi*xi_hi*xi_hi - xi_lo*xi_lo*xi_lo)*q6(1, ko)/3.0_wp)
            else
               integral = integral + q_old(1, ko)*overlap
            end if

            if (z_old(1, ko) <= z_new(1, k)) ko_start = ko
         end do

         q_new(1, k) = integral/dz_new(1, k)
      end do
   end subroutine remap_column_ppm_l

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

   pure subroutine remap_column_ppm_h4_l(ld, nz, dz_old, dz_new, q_old, q_new, bnd_extrap, &
                                         nonunif, z_old, z_new, q_L, q_R, q6)
      !$acc routine seq
      !! PPM with non-uniform 4th-order (H4) edge values (White & Adcroft 2008).
      !! As `remap_column_ppm` but the interior edge estimate is the
      !! thickness-weighted exactly-4th-order stencil (reduces to PPM's
      !! (7/12,-1/12) on uniform layers), cutting spurious diapycnal mixing per
      !! remap (Ilicak et al. 2012). Limiter/reconstruction/integration are
      !! identical to PPM. H4 edge algebra is inlined (helper extraction costs
      !! 4-6% on this hot kernel). Boundary edges: outermost = PCM,
      !! second-from-boundary = non-uniform 3-cell (H3) quadratic; CW limiter
      !! clamps all edges to local monotone bounds.
      integer, intent(in) :: ld
         !! Lane stride: 1 for a plain column, `WS_LANES` for one lane of a
         !! warp-blocked workspace (`rdb_constants :: WS_LANES`).
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(ld, nz)
         !! Old layer thicknesses
      real(wp), intent(in) :: dz_new(ld, nz)
         !! New layer thicknesses
      real(wp), intent(in) :: q_old(ld, nz)
         !! Old cell-average scalar values
      real(wp), intent(out) :: q_new(ld, nz)
         !! New cell-average scalar values (conservative)

      real(wp), intent(inout) :: z_old(ld, 0:nz)
      real(wp), intent(inout) :: z_new(ld, 0:nz)
      real(wp), intent(inout) :: q_L(ld, nz)
      real(wp), intent(inout) :: q_R(ld, nz)
      real(wp), intent(inout) :: q6(ld, nz)
      real(wp) :: z_lo, z_hi, overlap, integral
      real(wp) :: xi_lo, xi_hi
      logical, intent(in), optional :: bnd_extrap
         !! Linear-exact boundary-cell closure (MOM6 BOUNDARY_EXTRAPOLATION).
      logical, intent(in), optional :: nonunif
         !! Non-uniform-grid weights.  The H4/H3 stencils below are ALREADY
         !! thickness-weighted, so this only reaches the `nz == 2` PLM
         !! fallback; passed through for consistency.

      real(wp) :: dq, dq_l, dq_r, q_min, q_max
      real(wp) :: d_bnd
      logical :: be, nu
      real(wp) :: h0, h1, h2, h3, hf, h_sum
      real(wp) :: h01, h12, h23, h012, h123, h0123
      real(wp) :: f1, f2, f3, et1, et2, et3
      real(wp) :: m11, m12, m13, m21, m22, m23, m31, m32, m33, det
      real(wp) :: z1, z2, z3, ca, cb, cc, edge_val
      integer :: k, ko, ko_start

      be = .false.
      if (present(bnd_extrap)) be = bnd_extrap
      nu = .false.
      if (present(nonunif)) nu = nonunif

      ! Trivial cases (identical to PPM)
      if (nz == 1) then
         q_new(1, 1) = q_old(1, 1)
         return
      end if
      if (nz == 2) then
         ! With only 2 layers, PPM reduces to PLM
         call remap_column_plm_l(ld, nz, dz_old, dz_new, q_old, q_new, be, nu, z_old, z_new, q_L)
         return
      end if

      ! Build interface positions
      z_old(1, 0) = 0.0_wp
      z_new(1, 0) = 0.0_wp
      do k = 1, nz
         z_old(1, k) = z_old(1, k - 1) + dz_old(1, k)
         z_new(1, k) = z_new(1, k - 1) + dz_new(1, k)
      end do

      ! ---- Step 1 (PPM_H4): non-uniform 4th-order edge values ----
      ! Store edges in q_R(k) = right edge of layer k = q_L(k+1).

      ! Outermost edges: PCM (layer 1 left, layer nz right)
      q_L(1, 1) = q_old(1, 1)
      q_R(1, nz) = q_old(1, nz)

      ! Second-from-boundary edges: non-uniform 3-cell H3 quadratic.
      ! Bed side: edge between layer 1 and 2 — fit a quadratic through layers
      ! 1,2,3 (cell-average constraints) and evaluate at the 1|2 interface.
      ! z-coordinate with the left of layer 1 at 0:
      h1 = dz_old(1, 1)
      h2 = dz_old(1, 2)
      h3 = dz_old(1, 3)
      ! H3 boundary singularity guard (mirror of the interior floor)
      if (h1 <= 0.0_wp .or. h2 <= 0.0_wp .or. h3 <= 0.0_wp) then
         hf = H_MIN_FRAC*max(H_NEGLECT, dz_old(1, 1) + dz_old(1, 2) + dz_old(1, 3))
         h1 = max(h1, hf)
         h2 = max(h2, hf)
         h3 = max(h3, hf)
      end if
      z1 = h1
      z2 = h1 + h2
      z3 = h1 + h2 + h3
      ! Cell moments [int z^2 / h, int z / h, 1] over each layer:
      m11 = (z1*z1*z1)/(3.0_wp*h1)
      m12 = (z1*z1)/(2.0_wp*h1)
      m13 = 1.0_wp
      m21 = (z2*z2*z2 - z1*z1*z1)/(3.0_wp*h2)
      m22 = (z2*z2 - z1*z1)/(2.0_wp*h2)
      m23 = 1.0_wp
      m31 = (z3*z3*z3 - z2*z2*z2)/(3.0_wp*h3)
      m32 = (z3*z3 - z2*z2)/(2.0_wp*h3)
      m33 = 1.0_wp
      det = m11*(m22*m33 - m23*m32) - m12*(m21*m33 - m23*m31) + m13*(m21*m32 - m22*m31)
      ! Cramer's rule for the quadratic coefficients ca*z^2 + cb*z + cc:
      ca = (q_old(1, 1)*(m22*m33 - m23*m32) - m12*(q_old(1, 2)*m33 - m23*q_old(1, 3)) &
            + m13*(q_old(1, 2)*m32 - m22*q_old(1, 3)))/det
      cb = (m11*(q_old(1, 2)*m33 - m23*q_old(1, 3)) - q_old(1, 1)*(m21*m33 - m23*m31) &
            + m13*(m21*q_old(1, 3) - q_old(1, 2)*m31))/det
      cc = (m11*(m22*q_old(1, 3) - q_old(1, 2)*m32) - m12*(m21*q_old(1, 3) - q_old(1, 2)*m31) &
            + q_old(1, 1)*(m21*m32 - m22*m31))/det
      edge_val = ca*z1*z1 + cb*z1 + cc   ! evaluate at 1|2 interface
      q_R(1, 1) = edge_val
      q_L(1, 2) = edge_val

      ! Surface side: edge between layers nz-1 and nz — quadratic through
      ! layers nz-2, nz-1, nz, evaluated at the (nz-1)|nz interface.
      h1 = dz_old(1, nz - 2)
      h2 = dz_old(1, nz - 1)
      h3 = dz_old(1, nz)
      ! H3 boundary singularity guard (mirror of the interior floor)
      if (h1 <= 0.0_wp .or. h2 <= 0.0_wp .or. h3 <= 0.0_wp) then
         hf = H_MIN_FRAC*max(H_NEGLECT, dz_old(1, nz - 2) + dz_old(1, nz - 1) + dz_old(1, nz))
         h1 = max(h1, hf)
         h2 = max(h2, hf)
         h3 = max(h3, hf)
      end if
      z1 = h1
      z2 = h1 + h2
      z3 = h1 + h2 + h3
      m11 = (z1*z1*z1)/(3.0_wp*h1)
      m12 = (z1*z1)/(2.0_wp*h1)
      m13 = 1.0_wp
      m21 = (z2*z2*z2 - z1*z1*z1)/(3.0_wp*h2)
      m22 = (z2*z2 - z1*z1)/(2.0_wp*h2)
      m23 = 1.0_wp
      m31 = (z3*z3*z3 - z2*z2*z2)/(3.0_wp*h3)
      m32 = (z3*z3 - z2*z2)/(2.0_wp*h3)
      m33 = 1.0_wp
      det = m11*(m22*m33 - m23*m32) - m12*(m21*m33 - m23*m31) + m13*(m21*m32 - m22*m31)
      ca = (q_old(1, nz - 2)*(m22*m33 - m23*m32) - m12*(q_old(1, nz - 1)*m33 - m23*q_old(1, nz)) &
            + m13*(q_old(1, nz - 1)*m32 - m22*q_old(1, nz)))/det
      cb = (m11*(q_old(1, nz - 1)*m33 - m23*q_old(1, nz)) - q_old(1, nz - 2)*(m21*m33 - m23*m31) &
            + m13*(m21*q_old(1, nz) - q_old(1, nz - 1)*m31))/det
      cc = (m11*(m22*q_old(1, nz) - q_old(1, nz - 1)*m32) - m12*(m21*q_old(1, nz) - q_old(1, nz - 1)*m31) &
            + q_old(1, nz - 2)*(m21*m32 - m22*m31))/det
      edge_val = ca*z2*z2 + cb*z2 + cc   ! evaluate at (nz-1)|nz interface
      q_R(1, nz - 1) = edge_val
      q_L(1, nz) = edge_val

      ! Interior edges: full non-uniform H4 stencil (4 cells k-1..k+2).
      ! q_R(k) is the edge between layer k and k+1; stencil thicknesses
      ! h0=dz(k-1), h1=dz(k), h2=dz(k+1), h3=dz(k+2).
      do k = 2, nz - 2
         h0 = dz_old(1, k - 1)
         h1 = dz_old(1, k)
         h2 = dz_old(1, k + 1)
         h3 = dz_old(1, k + 2)

         ! Conditional singularity guard: only floor when a consecutive
         ! thickness pair sums to ~0 (vanishing layers under ZSTAR_FULL).
         h_sum = h0 + h1 + h2 + h3
         if (h0 + h1 <= 0.0_wp .or. h1 + h2 <= 0.0_wp .or. h2 + h3 <= 0.0_wp) then
            hf = H_MIN_FRAC*max(H_NEGLECT, h_sum)
            h0 = max(h0, hf)
            h1 = max(h1, hf)
            h2 = max(h2, hf)
            h3 = max(h3, hf)
         end if

         h01 = h0 + h1
         h12 = h1 + h2
         h23 = h2 + h3
         h012 = h0 + h1 + h2
         h123 = h1 + h2 + h3
         h0123 = h0 + h1 + h2 + h3

         f1 = h01*h23/h12
         f2 = h2*q_old(1, k) + h1*q_old(1, k + 1)
         f3 = 1.0_wp/h012 + 1.0_wp/h123
         et1 = f1*f2*f3
         et2 = (h2*h23/(h012*h01))*((h0 + 2.0_wp*h1)*q_old(1, k) - h1*q_old(1, k - 1))
         et3 = (h1*h01/(h123*h23))*((2.0_wp*h2 + h3)*q_old(1, k + 1) - h2*q_old(1, k + 2))

         q_R(1, k) = (et1 + et2 + et3)/h0123
         q_L(1, k + 1) = q_R(1, k)
      end do

      ! ---- Step 2: Colella-Woodward monotonicity limiting (verbatim) ----
      do k = 1, nz
         q_min = q_old(1, k)
         q_max = q_old(1, k)
         if (k > 1) then
            q_min = min(q_min, q_old(1, k - 1))
            q_max = max(q_max, q_old(1, k - 1))
         end if
         if (k < nz) then
            q_min = min(q_min, q_old(1, k + 1))
            q_max = max(q_max, q_old(1, k + 1))
         end if

         ! Clip edges to local bounds
         q_L(1, k) = max(q_min, min(q_max, q_L(1, k)))
         q_R(1, k) = max(q_min, min(q_max, q_R(1, k)))

         ! CW monotonicity: if the cell is a local extremum, flatten
         dq = q_R(1, k) - q_L(1, k)
         dq_l = q_old(1, k) - q_L(1, k)
         dq_r = q_R(1, k) - q_old(1, k)
         if (dq_l*dq_r <= 0.0_wp) then
            ! Local extremum: flatten to PCM
            q_L(1, k) = q_old(1, k)
            q_R(1, k) = q_old(1, k)
         else
            ! Check if parabola overshoots
            q6(1, k) = 6.0_wp*q_old(1, k) - 3.0_wp*(q_L(1, k) + q_R(1, k))
            if (abs(q6(1, k)) > abs(dq)) then
               if (q6(1, k)*dq > 0.0_wp) then
                  ! Overshoot near left edge: adjust q_L
                  q_L(1, k) = 3.0_wp*q_old(1, k) - 2.0_wp*q_R(1, k)
               else
                  ! Overshoot near right edge: adjust q_R
                  q_R(1, k) = 3.0_wp*q_old(1, k) - 2.0_wp*q_L(1, k)
               end if
            end if
         end if

         ! Recompute q6 after limiting
         q6(1, k) = 6.0_wp*q_old(1, k) - 3.0_wp*(q_L(1, k) + q_R(1, k))
      end do

      ! ---- Step 2b: boundary-cell closure (opt-in; see remap_column_ppm) ----
      if (be) then
         call boundary_half_jump(dz_old(1, 1), dz_old(1, 2), q_old(1, 2) - q_old(1, 1), d_bnd)
         q_L(1, 1) = q_old(1, 1) - d_bnd
         q_R(1, 1) = q_old(1, 1) + d_bnd
         q6(1, 1) = 0.0_wp
         call boundary_half_jump(dz_old(1, nz), dz_old(1, nz - 1), &
                                 q_old(1, nz) - q_old(1, nz - 1), d_bnd)
         q_L(1, nz) = q_old(1, nz) - d_bnd
         q_R(1, nz) = q_old(1, nz) + d_bnd
         q6(1, nz) = 0.0_wp
      end if

      ! ---- Step 3: Integrate parabolic reconstruction over new layers (verbatim) ----
      ko_start = 1
      do k = 1, nz
         if (dz_new(1, k) <= 0.0_wp) then
            q_new(1, k) = 0.0_wp
            cycle
         end if

         integral = 0.0_wp
         do ko = ko_start, nz
            z_lo = max(z_new(1, k - 1), z_old(1, ko - 1))
            z_hi = min(z_new(1, k), z_old(1, ko))
            overlap = z_hi - z_lo

            if (overlap <= 0.0_wp) then
               if (z_old(1, ko) > z_new(1, k)) exit
               cycle
            end if

            if (dz_old(1, ko) > 0.0_wp) then
               xi_lo = (z_lo - z_old(1, ko - 1))/dz_old(1, ko)
               xi_hi = (z_hi - z_old(1, ko - 1))/dz_old(1, ko)

               ! Parabolic integral
               integral = integral + dz_old(1, ko)*( &
                          (xi_hi - xi_lo)*q_L(1, ko) &
                          + 0.5_wp*(xi_hi*xi_hi - xi_lo*xi_lo)*(q_R(1, ko) - q_L(1, ko) + q6(1, ko)) &
                          - (xi_hi*xi_hi*xi_hi - xi_lo*xi_lo*xi_lo)*q6(1, ko)/3.0_wp)
            else
               integral = integral + q_old(1, ko)*overlap
            end if

            if (z_old(1, ko) <= z_new(1, k)) ko_start = ko
         end do

         q_new(1, k) = integral/dz_new(1, k)
      end do
   end subroutine remap_column_ppm_h4_l

   pure subroutine pqm_solve_diag_dominant(ld, n, al, ac, au, r, x, c1)
      !$acc routine seq
      !! Diagonally-dominant tridiagonal solve; central diagonal supplied as the
      !! OFFSET `ac` from `al + au` (full pivot = ac + al + au). Never divides by
      !! zero for positive-definite ac, al, au (White & Adcroft 2008).
      integer, intent(in) :: ld
         !! Lane stride: 1 for a plain column, `WS_LANES` for one lane of a
         !! warp-blocked workspace (`rdb_constants :: WS_LANES`).
      integer, intent(in) :: n
         !! Number of unknowns (= number of edges = nz+1)
      real(wp), intent(in) :: al(ld, n)
         !! Lower diagonal (al(1) unused)
      real(wp), intent(in) :: ac(ld, n)
         !! Central-diagonal OFFSET from al+au (full diagonal = ac+al+au)
      real(wp), intent(in) :: au(ld, n)
         !! Upper diagonal (au(n) unused)
      real(wp), intent(in) :: r(ld, n)
         !! Right-hand side
      real(wp), intent(out) :: x(ld, n)
         !! Solution vector

      real(wp), intent(inout) :: c1(ld, n)
      real(wp) :: d1, i_pivot, denom_t1
      integer :: k

      i_pivot = 1.0_wp/(ac(1, 1) + au(1, 1))
      d1 = ac(1, 1)*i_pivot
      c1(1, 1) = au(1, 1)*i_pivot
      x(1, 1) = r(1, 1)*i_pivot
      do k = 2, n - 1
         denom_t1 = ac(1, k) + d1*al(1, k)
         i_pivot = 1.0_wp/(denom_t1 + au(1, k))
         d1 = denom_t1*i_pivot
         c1(1, k) = au(1, k)*i_pivot
         x(1, k) = (r(1, k) - al(1, k)*x(1, k - 1))*i_pivot
      end do
      i_pivot = 1.0_wp/(ac(1, n) + d1*al(1, n))
      x(1, n) = (r(1, n) - al(1, n)*x(1, n - 1))*i_pivot
      do k = n - 1, 1, -1
         x(1, k) = x(1, k) - c1(1, k)*x(1, k + 1)
      end do
   end subroutine pqm_solve_diag_dominant

   pure subroutine pqm_end_value_h4(dz, u, csys)
      !$acc routine seq
      !! One-sided 4th-order polynomial fit of the cell averages `u` to the
      !! four boundary layers `dz` (thicknesses, must be positive), returning
      !! the four coefficients `csys` of the fit (White & Adcroft 2008,
      !! appendix; roundoff-safe closed form).  `csys(1)` is the edge VALUE at
      !! the boundary interface and `csys(2)` is the edge SLOPE there.
      real(wp), intent(in) :: dz(4)
         !! Thicknesses of the 4 boundary layers, starting at the edge
      real(wp), intent(in) :: u(4)
         !! Cell averages of the 4 boundary layers, starting at the edge
      real(wp), intent(out) :: csys(4)
         !! Coefficients of the 4th-order fit polynomial in z

      real(wp) :: wt(3, 4)
      real(wp) :: h1, h2, h3, h4
      real(wp) :: h12, h23, h34, h123, h234, h1234
      real(wp) :: i_h12, i_h23, i_h34, i_h123, i_h234, i_h1234
      real(wp) :: i_denom, i_denb3
      real(wp) :: du1, du2, du3

      h1 = dz(1)
      h2 = dz(2)
      h3 = dz(3)
      h4 = dz(4)
      ! Bound the thickness ratios so property differences at the level of
      ! roundoff are not amplified to order one.
      if ((h2 + h3) < PQM_MIN_FRAC*h1) h3 = PQM_MIN_FRAC*h1 - h2
      if ((h3 + h4) < PQM_MIN_FRAC*h1) h4 = PQM_MIN_FRAC*h1 - h3

      h12 = h1 + h2
      h23 = h2 + h3
      h34 = h3 + h4
      h123 = h12 + h3
      h234 = h2 + h34
      h1234 = h12 + h34
      ! Three reciprocals from a single division each, for efficiency.
      i_denb3 = 1.0_wp/(h123*h12*h23)
      i_h12 = (h123*h23)*i_denb3
      i_h23 = (h12*h123)*i_denb3
      i_h123 = (h12*h23)*i_denb3
      i_denom = 1.0_wp/(h1234*(h234*h34))
      i_h34 = (h1234*h234)*i_denom
      i_h234 = (h1234*h34)*i_denom
      i_h1234 = (h234*h34)*i_denom

      wt(1, 1) = -h1*(i_h1234 + i_h123 + i_h12)
      wt(2, 1) = h1*h12*(i_h234*i_h1234 + i_h23*(i_h234 + i_h123))
      wt(3, 1) = -h1*h12*h123*i_denom

      wt(1, 2) = 2.0_wp*(i_h12*(1.0_wp + (h1 + h12)*(i_h1234 + i_h123)) + h1*i_h1234*i_h123)
      wt(2, 2) = -2.0_wp*((h1*h12*i_h1234)*(i_h23*(i_h234 + i_h123)) + &
                          (h1 + h12)*(i_h1234*i_h234 + i_h23*(i_h234 + i_h123)))
      wt(3, 2) = 2.0_wp*((h1 + h12)*h123 + h1*h12)*i_denom

      wt(1, 3) = -3.0_wp*i_h12*i_h123*(1.0_wp + i_h1234*((h1 + h12) + h123))
      wt(2, 3) = 3.0_wp*i_h23*(i_h123 + i_h1234*((h1 + h12) + h123)*(i_h123 + i_h234))
      wt(3, 3) = -3.0_wp*((h1 + h12) + h123)*i_denom

      wt(1, 4) = 4.0_wp*i_h1234*i_h123*i_h12
      wt(2, 4) = -4.0_wp*i_h1234*(i_h23*(i_h123 + i_h234))
      wt(3, 4) = 4.0_wp*i_denom

      du1 = u(2) - u(1)
      du2 = u(3) - u(2)
      du3 = u(4) - u(3)
      csys(1) = ((u(1) + (wt(1, 1)*du1)) + (wt(2, 1)*du2)) + (wt(3, 1)*du3)
      csys(2) = ((wt(1, 2)*du1) + (wt(2, 2)*du2)) + (wt(3, 2)*du3)
      csys(3) = ((wt(1, 3)*du1) + (wt(2, 3)*du2)) + (wt(3, 3)*du3)
      csys(4) = ((wt(1, 4)*du1) + (wt(2, 4)*du2)) + (wt(3, 4)*du3)
   end subroutine pqm_end_value_h4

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

   pure subroutine remap_column_pqm_l(ld, nz, dz_old, dz_new, q_old, q_new, bnd_extrap, nonunif, &
                                      z_old, z_new, ev_l, ev_r, es_l, es_r, pa, pb, pc, pd, pe, &
                                      tri_l, tri_c, tri_u, tri_b, tri_x, c1)
      !$acc routine seq
      !! Piecewise-quartic (PQM_IH4IH3) conservative remap (White & Adcroft 2008).
      !! Implicit-h4 edge VALUES + implicit-h3 edge SLOPES (each a
      !! diagonally-dominant tridiagonal solve with one-sided 4-cell boundary
      !! closure), per-cell quartic, W&A monotonicity limiter, conservative
      !! quartic overlap integral. Cuts diapycnal mixing per remap vs PPM/PPM_H4
      !! (Ilicak et al. 2012).
      !! Per cell k, xi in [0,1]: q_hat(xi) = a + b*xi + c*xi^2 + d*xi^3 + e*xi^4.
      !! Boundary cells reconstruct as PCM. nz < 5 falls back to REMAP_PPM
      !! (W&A boundary closure needs >= 4 cells).
      integer, intent(in) :: ld
         !! Lane stride: 1 for a plain column, `WS_LANES` for one lane of a
         !! warp-blocked workspace (`rdb_constants :: WS_LANES`).
      integer, intent(in) :: nz
      real(wp), intent(in) :: dz_old(ld, nz)
         !! Old layer thicknesses (must sum to same total as dz_new)
      real(wp), intent(in) :: dz_new(ld, nz)
         !! New layer thicknesses
      real(wp), intent(in) :: q_old(ld, nz)
         !! Old cell-average scalar values
      real(wp), intent(out) :: q_new(ld, nz)
         !! New cell-average scalar values (conservative)

      logical, intent(in), optional :: bnd_extrap
         !! Linear-exact boundary-cell closure (MOM6 BOUNDARY_EXTRAPOLATION).
      logical, intent(in), optional :: nonunif
         !! Non-uniform-grid weights.  The implicit-h4/h3 stencils below are
         !! ALREADY thickness-weighted, so this only reaches the `nz < 5`
         !! PPM fallback; passed through for consistency.

      logical :: be, nu
      real(wp) :: d_bnd
      real(wp), intent(inout) :: z_old(ld, 0:nz)
      real(wp), intent(inout) :: z_new(ld, 0:nz)
      ! Edge values / slopes, two per cell: index 1 = left, 2 = right.
      real(wp), intent(inout) :: ev_l(ld, nz)
      real(wp), intent(inout) :: ev_r(ld, nz)
      real(wp), intent(inout) :: es_l(ld, nz)
      real(wp), intent(inout) :: es_r(ld, nz)
      ! Per-cell quartic coefficients a..e.
      real(wp), intent(inout) :: pa(ld, nz)
      real(wp), intent(inout) :: pb(ld, nz)
      real(wp), intent(inout) :: pc(ld, nz)
      real(wp), intent(inout) :: pd(ld, nz)
      real(wp), intent(inout) :: pe(ld, nz)
      ! Tridiagonal workspace (N+1 edges).
      real(wp), intent(inout) :: tri_l(ld, nz + 1)
      real(wp), intent(inout) :: tri_c(ld, nz + 1)
      real(wp), intent(inout) :: tri_u(ld, nz + 1)
      real(wp), intent(inout) :: tri_b(ld, nz + 1)
      real(wp), intent(inout) :: tri_x(ld, nz + 1)
      real(wp), intent(inout) :: c1(ld, nz + 1)
         !! Scratch of `pqm_solve_diag_dominant`.
      real(wp) :: dz4(4), u4(4), csys(4)
      real(wp) :: h0, h1, i_h2, alpha, beta, abmix, aco, bco
      real(wp) :: i_h, h0h1, h0_2, h1_2, h0_3, h1_3, i_d
      real(wp) :: z_lo, z_hi, overlap, integral, xi_lo, xi_hi
      real(wp) :: h_c, u0_l, u0_r, u1_l, u1_r, u_l, u_c, u_r, h_l, h_r
      real(wp) :: sigma_l, sigma_c, sigma_r, slope, slope_x_h
      real(wp) :: u0_avg
      real(wp) :: a, b, cco, dco, eco, alpha1, alpha2, alpha3
      real(wp) :: rho, sqrt_rho, x1, x2, grad1, grad2
      integer :: k, ko, ko_start, np1, inflexion_l, inflexion_r

      be = .false.
      if (present(bnd_extrap)) be = bnd_extrap
      nu = .false.
      if (present(nonunif)) nu = nonunif

      ! Trivial / degenerate cases — fall back to lower-order safe paths.
      if (nz == 1) then
         q_new(1, 1) = q_old(1, 1)
         return
      end if
      if (nz < 5) then
         call remap_column_ppm_l(ld, nz, dz_old, dz_new, q_old, q_new, be, nu, z_old, z_new, &
                                 ev_l, ev_r, es_l, es_r)
         return
      end if

      np1 = nz + 1

      ! Interface positions.
      z_old(1, 0) = 0.0_wp
      z_new(1, 0) = 0.0_wp
      do k = 1, nz
         z_old(1, k) = z_old(1, k - 1) + dz_old(1, k)
         z_new(1, k) = z_new(1, k - 1) + dz_new(1, k)
      end do

      ! ---- Step 1: implicit-h4 edge VALUES (tridiagonal, N+1 edges) ----
      ! Interior edges i+1 (between cells i and i+1) — roundoff-safe stencil
      ! al*x(i)+x(i+1)+be*x(i+2) with diagonal OFFSET tri_c = 2*abmix.
      do k = 1, nz - 1
         h0 = max(dz_old(1, k), H_NEGLECT)
         h1 = max(dz_old(1, k + 1), H_NEGLECT)
         if (abs(h0) < H_RATIO_FLOOR*abs(h1)) h0 = H_RATIO_FLOOR*h1
         if (abs(h1) < H_RATIO_FLOOR*abs(h0)) h1 = H_RATIO_FLOOR*h0
         i_h2 = 1.0_wp/((h0 + h1)**2)
         alpha = (h1*h1)*i_h2
         beta = (h0*h0)*i_h2
         abmix = (h0*h1)*i_h2
         aco = 2.0_wp*alpha*(alpha + 2.0_wp*beta + 3.0_wp*abmix)
         bco = 2.0_wp*beta*(beta + 2.0_wp*alpha + 3.0_wp*abmix)
         tri_l(1, k + 1) = alpha
         tri_c(1, k + 1) = 2.0_wp*abmix
         tri_u(1, k + 1) = beta
         tri_b(1, k + 1) = aco*q_old(1, k) + bco*q_old(1, k + 1)
      end do
      ! Top boundary (edge 1): exact 4-cell one-sided fit, value = csys(1).
      do k = 1, 4
         dz4(k) = max(H_NEGLECT, dz_old(1, k))
         u4(k) = q_old(1, k)
      end do
      call pqm_end_value_h4(dz4, u4, csys)
      tri_b(1, 1) = csys(1)
      tri_c(1, 1) = 1.0_wp
      tri_u(1, 1) = 0.0_wp
      ! Bottom boundary (edge N+1): layers REVERSED, value = csys(1).
      do k = 1, 4
         dz4(k) = max(H_NEGLECT, dz_old(1, nz + 1 - k))
         u4(k) = q_old(1, nz + 1 - k)
      end do
      call pqm_end_value_h4(dz4, u4, csys)
      tri_b(1, np1) = csys(1)
      tri_c(1, np1) = 1.0_wp
      tri_l(1, np1) = 0.0_wp

      call pqm_solve_diag_dominant(ld, np1, tri_l, tri_c, tri_u, tri_b, tri_x, c1)

      ! Scatter the N+1 edge values into per-cell (left,right) pairs.
      ev_l(1, 1) = tri_x(1, 1)
      do k = 2, nz
         ev_l(1, k) = tri_x(1, k)
         ev_r(1, k - 1) = tri_x(1, k)
      end do
      ev_r(1, nz) = tri_x(1, np1)

      ! ---- Step 2: implicit-h3 edge SLOPES (tridiagonal, N+1 edges) ----
      ! Nondimensionalised stencil; diagonal OFFSET tri_c (NOT 1.0 — the
      ! diagonal-dominant solver adds tri_l+tri_u to form the pivot).
      do k = 1, nz - 1
         h0 = max(dz_old(1, k), H_NEGLECT)
         h1 = max(dz_old(1, k + 1), H_NEGLECT)
         i_h = 1.0_wp/(h0 + h1)
         h0 = h0*i_h
         h1 = h1*i_h
         h0h1 = h0*h1
         h0_2 = h0*h0
         h1_2 = h1*h1
         h0_3 = h0_2*h0
         h1_3 = h1_2*h1
         i_d = 1.0_wp/(4.0_wp*h0h1*(h0 + h1) + h1_3 + h0_3)
         tri_l(1, k + 1) = (h1*((h0_2 + h0h1) - h1_2))*i_d
         tri_c(1, k + 1) = 2.0_wp*((h0_2 + h1_2)*(h0 + h1))*i_d
         tri_u(1, k + 1) = (h0*((h1_2 + h0h1) - h0_2))*i_d
         tri_b(1, k + 1) = 12.0_wp*(h0h1*i_d)*((q_old(1, k + 1) - q_old(1, k))*i_h)
      end do
      ! Top boundary slope = csys(2) of the 4-cell fit.
      do k = 1, 4
         dz4(k) = max(H_NEGLECT, dz_old(1, k))
         u4(k) = q_old(1, k)
      end do
      call pqm_end_value_h4(dz4, u4, csys)
      tri_b(1, 1) = csys(2)
      tri_c(1, 1) = 1.0_wp
      tri_u(1, 1) = 0.0_wp
      ! Bottom boundary slope = -csys(2) (layers reversed → sign flip).
      do k = 1, 4
         dz4(k) = max(H_NEGLECT, dz_old(1, nz + 1 - k))
         u4(k) = q_old(1, nz + 1 - k)
      end do
      call pqm_end_value_h4(dz4, u4, csys)
      tri_b(1, np1) = -csys(2)
      tri_c(1, np1) = 1.0_wp
      tri_l(1, np1) = 0.0_wp

      call pqm_solve_diag_dominant(ld, np1, tri_l, tri_c, tri_u, tri_b, tri_x, c1)

      es_l(1, 1) = tri_x(1, 1)
      do k = 2, nz
         es_l(1, k) = tri_x(1, k)
         es_r(1, k - 1) = tri_x(1, k)
      end do
      es_r(1, nz) = tri_x(1, np1)

      ! ---- Step 3: PQM limiter (White & Adcroft 2008) ----
      ! 3a. bound_edge_values: van-Leer edge limiting + neighbour-mean clamp.
      do k = 1, nz
         u_l = q_old(1, max(1, k - 1))
         u_c = q_old(1, k)
         u_r = q_old(1, min(k + 1, nz))
         h_l = dz_old(1, max(1, k - 1))
         h_c = dz_old(1, k)
         h_r = dz_old(1, min(k + 1, nz))
         slope_x_h = 0.0_wp
         if (((h_l + h_r) + 2.0_wp*h_c) > 0.0_wp) then
            sigma_l = (u_c - u_l)
            sigma_c = (u_r - u_l)*(h_c/((h_l + h_r) + 2.0_wp*h_c))
            sigma_r = (u_r - u_c)
            if ((sigma_l*sigma_r) > 0.0_wp) then
               slope_x_h = sign(min(abs(sigma_l), abs(sigma_c), abs(sigma_r)), sigma_c)
            end if
         end if
         if ((u_l - ev_l(1, k))*(ev_l(1, k) - u_c) < 0.0_wp) then
            ev_l(1, k) = u_c - sign(min(abs(slope_x_h), abs(ev_l(1, k) - u_c)), slope_x_h)
         end if
         if ((u_r - ev_r(1, k))*(ev_r(1, k) - u_c) < 0.0_wp) then
            ev_r(1, k) = u_c + sign(min(abs(slope_x_h), abs(ev_r(1, k) - u_c)), slope_x_h)
         end if
         ev_l(1, k) = max(min(ev_l(1, k), max(u_l, u_c)), min(u_l, u_c))
         ev_r(1, k) = max(min(ev_r(1, k), max(u_r, u_c)), min(u_r, u_c))
      end do

      ! 3b. check_discontinuous_edge_values: average non-monotonic collocated
      ! edges.  Sweep low→high; ev_km1_r holds the (possibly updated) right
      ! edge of cell k so the pair update stays consistent.
      do k = 1, nz - 1
         if ((ev_l(1, k + 1) - ev_r(1, k))*(q_old(1, k + 1) - q_old(1, k)) < 0.0_wp) then
            u0_avg = 0.5_wp*(ev_r(1, k) + ev_l(1, k + 1))
            u0_avg = max(min(u0_avg, max(q_old(1, k), q_old(1, k + 1))), &
                         min(q_old(1, k), q_old(1, k + 1)))
            ev_r(1, k) = u0_avg
            ev_l(1, k + 1) = u0_avg
         end if
      end do

      ! 3c. interior cells: PLM-slope consistency, extremum flatten, quartic
      ! curvature / inflexion test, collapse + post-collapse resets.
      do k = 2, nz - 1
         inflexion_l = 0
         inflexion_r = 0
         u0_l = ev_l(1, k)
         u0_r = ev_r(1, k)
         u1_l = es_l(1, k)
         u1_r = es_r(1, k)
         h_l = dz_old(1, k - 1)
         h_c = dz_old(1, k)
         h_r = dz_old(1, k + 1)
         u_l = q_old(1, k - 1)
         u_c = q_old(1, k)
         u_r = q_old(1, k + 1)

         sigma_l = 2.0_wp*(u_c - u_l)/(h_c + H_NEGLECT)
         sigma_c = 2.0_wp*(u_r - u_l)/(h_l + 2.0_wp*h_c + h_r + H_NEGLECT)
         sigma_r = 2.0_wp*(u_r - u_c)/(h_c + H_NEGLECT)
         if ((sigma_l*sigma_r) > 0.0_wp) then
            slope = sign(min(abs(sigma_l), abs(sigma_c), abs(sigma_r)), sigma_c)
         else
            slope = 0.0_wp
         end if

         if (u1_l*slope <= 0.0_wp) u1_l = slope
         if (u1_r*slope <= 0.0_wp) u1_r = slope

         if ((u0_r - u_c)*(u_c - u0_l) <= 0.0_wp) then
            u0_l = u_c
            u0_r = u_c
            u1_l = 0.0_wp
            u1_r = 0.0_wp
            inflexion_l = -1
            inflexion_r = -1
         end if

         if ((inflexion_l == 0) .and. (inflexion_r == 0)) then
            a = u0_l
            b = h_c*u1_l
            cco = 30.0_wp*u_c - 12.0_wp*u0_r - 18.0_wp*u0_l + 1.5_wp*h_c*(u1_r - 3.0_wp*u1_l)
            dco = -60.0_wp*u_c + h_c*(6.0_wp*u1_l - 4.0_wp*u1_r) + 28.0_wp*u0_r + 32.0_wp*u0_l
            eco = 30.0_wp*u_c + 2.5_wp*h_c*(u1_r - u1_l) - 15.0_wp*(u0_l + u0_r)

            alpha1 = 6.0_wp*eco
            alpha2 = 3.0_wp*dco
            alpha3 = cco
            rho = alpha2*alpha2 - 4.0_wp*alpha1*alpha3

            if ((alpha1 /= 0.0_wp) .and. (rho >= 0.0_wp)) then
               sqrt_rho = sqrt(rho)
               x1 = 0.5_wp*(-alpha2 - sqrt_rho)/alpha1
               x2 = 0.5_wp*(-alpha2 + sqrt_rho)/alpha1
               if ((x1 >= 0.0_wp) .and. (x1 <= 1.0_wp) .and. &
                   (x2 >= 0.0_wp) .and. (x2 <= 1.0_wp)) then
                  grad1 = 4.0_wp*eco*(x1**3) + 3.0_wp*dco*(x1**2) + 2.0_wp*cco*x1 + b
                  grad2 = 4.0_wp*eco*(x2**3) + 3.0_wp*dco*(x2**2) + 2.0_wp*cco*x2 + b
                  if ((grad1*slope < 0.0_wp) .or. (grad2*slope < 0.0_wp)) then
                     if (abs(sigma_l) < abs(sigma_r)) then
                        inflexion_l = 1
                     else
                        inflexion_r = 1
                     end if
                  end if
               else if ((x1 >= 0.0_wp) .and. (x1 <= 1.0_wp)) then
                  grad1 = 4.0_wp*eco*(x1**3) + 3.0_wp*dco*(x1**2) + 2.0_wp*cco*x1 + b
                  if (grad1*slope < 0.0_wp) then
                     if (abs(sigma_l) < abs(sigma_r)) then
                        inflexion_l = 1
                     else
                        inflexion_r = 1
                     end if
                  end if
               else if ((x2 >= 0.0_wp) .and. (x2 <= 1.0_wp)) then
                  grad2 = 4.0_wp*eco*(x2**3) + 3.0_wp*dco*(x2**2) + 2.0_wp*cco*x2 + b
                  if (grad2*slope < 0.0_wp) then
                     if (abs(sigma_l) < abs(sigma_r)) then
                        inflexion_l = 1
                     else
                        inflexion_r = 1
                     end if
                  end if
               end if
            end if

            if ((alpha1 == 0.0_wp) .and. (alpha2 /= 0.0_wp)) then
               x1 = -alpha3/alpha2
               if ((x1 >= 0.0_wp) .and. (x1 <= 1.0_wp)) then
                  grad1 = 4.0_wp*eco*(x1**3) + 3.0_wp*dco*(x1**2) + 2.0_wp*cco*x1 + b
                  if (grad1*slope < 0.0_wp) then
                     if (abs(sigma_l) < abs(sigma_r)) then
                        inflexion_l = 1
                     else
                        inflexion_r = 1
                     end if
                  end if
               end if
            end if
         end if

         if (inflexion_l == 1) then
            ! Collapse both inflexion points onto the LEFT edge.
            u1_l = (10.0_wp*u_c - 2.0_wp*u0_r - 8.0_wp*u0_l)/(3.0_wp*h_c + H_NEGLECT)
            u1_r = (-10.0_wp*u_c + 6.0_wp*u0_r + 4.0_wp*u0_l)/(h_c + H_NEGLECT)
            if (u1_l*slope < 0.0_wp) then
               u1_l = 0.0_wp
               u0_r = 5.0_wp*u_c - 4.0_wp*u0_l
               u1_r = 20.0_wp*(u_c - u0_l)/(h_c + H_NEGLECT)
            else if (u1_r*slope < 0.0_wp) then
               u1_r = 0.0_wp
               u0_l = (5.0_wp*u_c - 3.0_wp*u0_r)/2.0_wp
               u1_l = 10.0_wp*(-u_c + u0_r)/(3.0_wp*h_c + H_NEGLECT)
            end if
         else if (inflexion_r == 1) then
            ! Collapse both inflexion points onto the RIGHT edge.
            u1_r = (-10.0_wp*u_c + 8.0_wp*u0_r + 2.0_wp*u0_l)/(3.0_wp*h_c + H_NEGLECT)
            u1_l = (10.0_wp*u_c - 4.0_wp*u0_r - 6.0_wp*u0_l)/(h_c + H_NEGLECT)
            if (u1_l*slope < 0.0_wp) then
               u1_l = 0.0_wp
               u0_r = (5.0_wp*u_c - 3.0_wp*u0_l)/2.0_wp
               u1_r = 10.0_wp*(u_c - u0_l)/(3.0_wp*h_c + H_NEGLECT)
            else if (u1_r*slope < 0.0_wp) then
               u1_r = 0.0_wp
               u0_l = 5.0_wp*u_c - 4.0_wp*u0_r
               u1_l = 20.0_wp*(-u_c + u0_r)/(h_c + H_NEGLECT)
            end if
         end if

         ev_l(1, k) = u0_l
         ev_r(1, k) = u0_r
         es_l(1, k) = u1_l
         es_r(1, k) = u1_r
      end do

      ! Boundary cells: PCM (constant reconstruction).
      ev_l(1, 1) = q_old(1, 1)
      ev_r(1, 1) = q_old(1, 1)
      es_l(1, 1) = 0.0_wp
      es_r(1, 1) = 0.0_wp
      ev_l(1, nz) = q_old(1, nz)
      ev_r(1, nz) = q_old(1, nz)
      es_l(1, nz) = 0.0_wp
      es_r(1, nz) = 0.0_wp
      ! Opt-in boundary closure: the symmetric one-sided edge pair plus the
      ! matching constant edge slope 2d/h.  Substituting those into Step 4
      ! gives pc = pd = pe = 0 identically, so the boundary cell carries
      ! the exact straight line (see `remap_column_ppm`).
      if (be) then
         call boundary_half_jump(dz_old(1, 1), dz_old(1, 2), q_old(1, 2) - q_old(1, 1), d_bnd)
         ev_l(1, 1) = q_old(1, 1) - d_bnd
         ev_r(1, 1) = q_old(1, 1) + d_bnd
         es_l(1, 1) = 2.0_wp*d_bnd/max(dz_old(1, 1), H_NEGLECT)
         es_r(1, 1) = es_l(1, 1)
         call boundary_half_jump(dz_old(1, nz), dz_old(1, nz - 1), &
                                 q_old(1, nz) - q_old(1, nz - 1), d_bnd)
         ev_l(1, nz) = q_old(1, nz) - d_bnd
         ev_r(1, nz) = q_old(1, nz) + d_bnd
         es_l(1, nz) = 2.0_wp*d_bnd/max(dz_old(1, nz), H_NEGLECT)
         es_r(1, nz) = es_l(1, nz)
      end if

      ! ---- Step 4: per-cell quartic coefficients (xi in [0,1]) ----
      do k = 1, nz
         h_c = dz_old(1, k)
         u0_l = ev_l(1, k)
         u0_r = ev_r(1, k)
         u1_l = es_l(1, k)
         u1_r = es_r(1, k)
         u_c = q_old(1, k)
         pa(1, k) = u0_l
         pb(1, k) = h_c*u1_l
         pc(1, k) = 30.0_wp*u_c - 12.0_wp*u0_r - 18.0_wp*u0_l + 1.5_wp*h_c*(u1_r - 3.0_wp*u1_l)
         pd(1, k) = -60.0_wp*u_c + h_c*(6.0_wp*u1_l - 4.0_wp*u1_r) + 28.0_wp*u0_r + 32.0_wp*u0_l
         pe(1, k) = 30.0_wp*u_c + 2.5_wp*h_c*(u1_r - u1_l) - 15.0_wp*(u0_l + u0_r)
      end do

      ! ---- Step 5: conservative quartic overlap integration ----
      ! For old cell ko, the mean of the quartic over [xi_lo,xi_hi] is the
      ! analytic average_value_ppoly form:
      !   a + b*<xi> + c*<xi^2> + d*<xi^3> + e*<xi^4>
      ! with the symmetric power-mean expressions over the sub-interval.
      ! Multiplying the mean by the overlap thickness gives the contribution.
      ko_start = 1
      do k = 1, nz
         if (dz_new(1, k) <= 0.0_wp) then
            q_new(1, k) = 0.0_wp
            cycle
         end if
         integral = 0.0_wp
         do ko = ko_start, nz
            z_lo = max(z_new(1, k - 1), z_old(1, ko - 1))
            z_hi = min(z_new(1, k), z_old(1, ko))
            overlap = z_hi - z_lo
            if (overlap <= 0.0_wp) then
               if (z_old(1, ko) > z_new(1, k)) exit
               cycle
            end if
            if (dz_old(1, ko) > 0.0_wp) then
               xi_lo = (z_lo - z_old(1, ko - 1))/dz_old(1, ko)
               xi_hi = (z_hi - z_old(1, ko - 1))/dz_old(1, ko)
               integral = integral + overlap*( &
                          pa(1, ko) &
                          + pb(1, ko)*0.5_wp*(xi_lo + xi_hi) &
                          + pc(1, ko)*(1.0_wp/3.0_wp)*(xi_lo*xi_lo + xi_hi*xi_hi + xi_lo*xi_hi) &
                          + pd(1, ko)*0.25_wp*((xi_lo*xi_lo + xi_hi*xi_hi)*(xi_lo + xi_hi)) &
                          + pe(1, ko)*0.2_wp*((xi_hi**3 + xi_lo**3)*(xi_lo + xi_hi) &
                                              + xi_lo*xi_lo*xi_hi*xi_hi))
            else
               integral = integral + q_old(1, ko)*overlap
            end if
            if (z_old(1, ko) <= z_new(1, k)) ko_start = ko
         end do
         q_new(1, k) = integral/dz_new(1, k)
      end do
   end subroutine remap_column_pqm_l

end module rdb_remap_column
