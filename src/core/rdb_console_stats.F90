!! Regime-agnostic MOM6-style console statistics formatter.
module rdb_console_stats
   !! The shared print layout for the periodic conservation + stability
   !! console line, used by the ocean driver.  The driver computes the
   !! totals (area-weighted device reductions over the ocean state), then
   !! hands them here as a `console_snapshot_t`; this module owns the reference-snapshot latching, the
   !! relative-drift arithmetic, the exact line format, and the NaN / CFL
   !! panic guards.
   !!
   !! Layout (mirrors MOM6's "MOM Day N:" status line):
   !!
   !!   [stats] Day D  step N  En E  MaxCFL C  Mass M  [Salt S  Temp T]
   !!       Mass : <total>  Error <drift-from-t0>
   !!       Salt : <total>  Error <drift>     (thermodynamics on)
   !!       Heat : <total>  Error <drift>     (thermodynamics on)
   !!       Age  : <mean>  days               (ideal-age tracer on)
   !!       En   : <total KE>  Growth <ratio vs t0 KE>x
   !!
   !! Initial values are captured on the first call (`is_initialised`);
   !! every later call reports drift relative to them.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
   use rdb_constants, only: wp
   use rdb_efp, only: efp_t, efp_real_diff
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   implicit none
   private

   public :: console_stats_t
   public :: conservation_budget_t
   public :: console_snapshot_t
   public :: console_stats_report

   real(wp), parameter :: CFL_PANIC_THRESHOLD = 0.9_wp
      !! MaxCFL above this triggers an early-stop panic. Just below the
      !! stability limit (1.0) so we abort before NaN on doomed runs.

   type :: console_stats_t
      !! Holds initial-snapshot values for relative-drift reporting.
      !! `is_initialised` flips on the first `report` call.
      logical :: is_initialised = .false.
      real(wp) :: mass0 = 0.0_wp
      real(wp) :: salt0 = 0.0_wp
      real(wp) :: heat0 = 0.0_wp
      real(wp) :: ke0 = 0.0_wp
      ! Cumulative budget terms at the reference (latched with the totals on
      ! the first report), so the residual is measured over the SAME window
      ! as the drift — the accumulators run from t=0 but the reference report
      ! may fire after a warmup step.
      real(wp) :: mass_out0 = 0.0_wp, salt_out0 = 0.0_wp, heat_out0 = 0.0_wp
      real(wp) :: mass_src0 = 0.0_wp, salt_src0 = 0.0_wp, heat_src0 = 0.0_wp
      type(efp_t) :: mass0_efp, salt0_efp, heat0_efp
         !! Extended-fixed-point (EFP) reference snapshots, latched
         !! alongside `mass0`/`salt0`/`heat0` on the first report when the
         !! caller supplies `mass_efp`/`salt_efp`/`heat_efp` (the ocean
         !! `reproducing_sums = .true.` path).  Their sole purpose is
         !! `efp_real_diff(current_efp, mass0_efp)` -- a difference formed
         !! in FIXED POINT, not `current - mass0` in double.  This is the
         !! The reason: latching the reference as a `real(wp)` alone (as
         !! `mass0` does) already quantises it to ~1 ulp of a ~1e21 total
         !! (~1.3e5 kg) before any subtraction happens, so an exact SUM
         !! feeding an unchanged double-difference would not move the
         !! drift floor at all.
      logical :: exact_sums = .false.
         !! `.true.` once `mass_efp`/`salt_efp`/`heat_efp` have been
         !! latched (the ocean EFP path is active); gates whether
         !! `emit_drift_line`'s caller may rely on `mass0_efp` etc. being
         !! meaningful.  Stays `.false.` when the caller passes no EFP totals.
      logical :: report_thermodynamics = .true.
         !! `.false.` suppresses the Salt / Temp columns + detail blocks
         !! (a 2D-barotropic / adiabatic run has no meaningful S/T, so it
         !! doesn't print misleading lines).
   end type console_stats_t

   type :: conservation_budget_t
      !! Cumulative (time-integrated, since t=0) budget terms that CLOSE the
      !! domain integral of each extensive quantity, so the reported `Error`
      !! is a true numerical-leak residual even with open boundaries + surface
      !! forcing.  For quantity Q the residual is
      !!
      !!   leak_Q = (Q_total − Q0) + out_Q − src_Q
      !!
      !! (change in the domain integral, plus what left through the open
      !! boundaries, minus what the surface added), which should stay
      !! ~round-off for a conservative scheme.  Same units as the matching
      !! total.  A quantity whose `*_active` flag is `.false.` falls back to
      !! raw drift `(Q_total − Q0)/Q0` — byte-identical to the pre-budget
      !! behaviour (used for the not-yet-instrumented quantities/paths).
      real(wp) :: mass_out = 0.0_wp
      real(wp) :: salt_out = 0.0_wp
      real(wp) :: heat_out = 0.0_wp
         !! Net OUTFLUX through open boundaries (positive = left the domain).
      real(wp) :: mass_src = 0.0_wp
      real(wp) :: salt_src = 0.0_wp
      real(wp) :: heat_src = 0.0_wp
         !! Net SURFACE source (positive = added to the domain: precip,
         !! surface heat/salt flux).
      logical :: mass_active = .false.
      logical :: salt_active = .false.
      logical :: heat_active = .false.
         !! Per-quantity: `.true.` ⇒ that quantity's `Error` is the closed
         !! budget residual + shows `out`/`src`; `.false.` ⇒ plain drift.
         !! Per-quantity so a phased rollout (mass first) doesn't print
         !! misleading `out 0` for a quantity whose flux isn't tracked yet.
   end type conservation_budget_t

   type :: console_snapshot_t
      !! Globally reduced, derived console quantities for one report: everything the formatter
      !! prints, with no reference to the model state that produced it.
      real(wp) :: t = 0.0_wp
         !! Simulation time (s).
      integer :: step = 0
      real(wp) :: total_mass = 0.0_wp, total_ke = 0.0_wp
      real(wp) :: total_salt = 0.0_wp, total_heat = 0.0_wp
      real(wp) :: mean_S = 0.0_wp, mean_T = 0.0_wp, mean_age = 0.0_wp, max_cfl = 0.0_wp
      logical :: has_salt = .false., has_temp = .false., has_age = .false.
      type(conservation_budget_t) :: budget
         !! Closed-budget terms (see `conservation_budget_t`).
      logical :: exact = .false.
         !! `.true.` when `mass_efp`/`salt_efp`/`heat_efp` are meaningful (EFP path).
      type(efp_t) :: mass_efp, salt_efp, heat_efp
         !! Fixed-point re-decompositions of `total_mass`/`total_salt`/`total_heat`.
      logical :: ice_on = .false.
      real(wp) :: mean_ci = 0.0_wp, mean_hi = 0.0_wp
         !! Ocean-area-mean ice concentration / thickness (m).
      real(wp) :: ice_totals(3) = 0.0_wp
         !! `[wet area, ice-covered area, ice volume]` (m2, m2, m3).
   end type console_snapshot_t

contains

   subroutine console_stats_report(this, snap, is_root)
      !! Emit one MOM6-style console block from a pre-computed snapshot.  The caller has
      !! already area-weighted + reduced each scalar over its own state; this routine only
      !! latches the t=0 reference (first call), formats the lines, and runs the panic guards.
      !! With `snap%budget` active for a quantity, its `Error` column becomes the
      !! boundary-flux + surface-source-corrected residual (see `conservation_budget_t`) and
      !! the outflux / source are shown.  The sea-ice line is printed last, after the guards.
      type(console_stats_t), intent(inout) :: this
      type(console_snapshot_t), intent(in) :: snap
      logical, intent(in) :: is_root
         !! Multi-rank print gate: `.false.` on non-root ranks suppresses all logger output
         !! while the collective panic `error stop` still fires on every rank (so a multi-rank
         !! abort stays consistent).  The snapshot must already be globally reduced.

      real(wp) :: day, en_per_mass
      real(wp) :: m_out, s_out, h_out, m_src, s_src, h_src
      logical :: mass_on, salt_on, heat_on
      logical :: root
      character(len=256) :: line
      character(len=32) :: cfl_tok

      day = snap%t/86400.0_wp
      root = is_root

      mass_on = snap%budget%mass_active
      salt_on = snap%budget%salt_active
      heat_on = snap%budget%heat_active
      m_out = snap%budget%mass_out
      s_out = snap%budget%salt_out
      h_out = snap%budget%heat_out
      m_src = snap%budget%mass_src
      s_src = snap%budget%salt_src
      h_src = snap%budget%heat_src

      ! MOM6-comparable "En" — kinetic energy per unit mass (m²/s²).
      if (snap%total_mass > 0.0_wp) then
         en_per_mass = snap%total_ke/snap%total_mass
      else
         en_per_mass = 0.0_wp
      end if

      if (.not. this%is_initialised) then
         this%mass0 = snap%total_mass
         this%salt0 = snap%total_salt
         this%heat0 = snap%total_heat
         this%ke0 = snap%total_ke
         this%mass_out0 = m_out
         this%salt_out0 = s_out
         this%heat_out0 = h_out
         this%mass_src0 = m_src
         this%salt_src0 = s_src
         this%heat_src0 = h_src
         ! Latch the EFP reference alongside the double one, iff the
         ! caller supplied it (the ocean `reproducing_sums = .true.` path).
         ! `exact_sums` then gates whether the drift lines below use
         ! `efp_real_diff` (fixed-point difference) instead of the double
         ! subtraction `(total - ref)`.
         this%exact_sums = snap%exact
         if (snap%exact) then
            this%mass0_efp = snap%mass_efp
            this%salt0_efp = snap%salt_efp
            this%heat0_efp = snap%heat_efp
         end if
         this%is_initialised = .true.
      end if

      ! Measure the budget terms over the same window as the drift: subtract
      ! the reference latched with the totals above.
      m_out = m_out - this%mass_out0
      s_out = s_out - this%salt_out0
      h_out = h_out - this%heat_out0
      m_src = m_src - this%mass_src0
      s_src = s_src - this%salt_src0
      h_src = h_src - this%heat_src0

      ! Compact single-line summary (mirrors MOM6's "MOM Day N:" line).  The
      ! CFL column is a self-contained token (label + value, own leading
      ! spacing).
      write (cfl_tok, "('  MaxCFL ',F8.5)") snap%max_cfl
      if (this%report_thermodynamics) then
         write (line, &
                "('[stats] Day ',F8.3,'  step ',I8,&
                 &'  En ',ES10.3,A,&
                 &'  Mass ',ES12.5,'  Salt ',F8.3,'  Temp ',F8.3)") &
            day, snap%step, en_per_mass, trim(cfl_tok), snap%total_mass, snap%mean_S, snap%mean_T
      else
         write (line, &
                "('[stats] Day ',F8.3,'  step ',I8,&
                 &'  En ',ES10.3,A,&
                 &'  Mass ',ES12.5)") &
            day, snap%step, en_per_mass, trim(cfl_tok), snap%total_mass
      end if
      if (root) call logger%info(trim(line))

      ! Conservation detail block — the `Error` is the relative residual vs
      ! the IC snapshot: raw drift `(Q − Q0)/Q0` normally, or the closed
      ! budget `((Q − Q0) + out − src)/Q0` when a budget is active (so open
      ! boundaries + surface forcing don't masquerade as a leak).  Should
      ! stay ~1e-15; growth beyond means real non-conservation.
      if (root) then
         if (this%exact_sums .and. snap%exact) then
            call emit_drift_line("Mass", snap%total_mass, this%mass0, m_out, m_src, mass_on, &
                                 residual_exact=real(efp_real_diff(snap%mass_efp, this%mass0_efp), wp))
         else
            call emit_drift_line("Mass", snap%total_mass, this%mass0, m_out, m_src, mass_on)
         end if
      end if
      if (this%report_thermodynamics) then
         if (snap%has_salt) then
            if (root) then
               if (this%exact_sums .and. snap%exact) then
                  call emit_drift_line("Salt", snap%total_salt, this%salt0, s_out, s_src, salt_on, &
                                       residual_exact=real(efp_real_diff(snap%salt_efp, this%salt0_efp), wp))
               else
                  call emit_drift_line("Salt", snap%total_salt, this%salt0, s_out, s_src, salt_on)
               end if
            end if
         end if
         if (snap%has_temp) then
            if (root) then
               if (this%exact_sums .and. snap%exact) then
                  call emit_drift_line("Heat", snap%total_heat, this%heat0, h_out, h_src, heat_on, &
                                       residual_exact=real(efp_real_diff(snap%heat_efp, this%heat0_efp), wp))
               else
                  call emit_drift_line("Heat", snap%total_heat, this%heat0, h_out, h_src, heat_on)
               end if
            end if
         end if
      end if

      ! Ideal-age line — volume-mean age in days (passive tracer).
      if (snap%has_age) then
         write (line, "('    Age  : ',F12.4,'  days (volume-mean ideal age)')") &
            snap%mean_age/86400.0_wp
         if (root) call logger%info(trim(line))
      end if

      ! Energy block — absolute Joules + growth ratio vs initial KE.
      ! NOT a conservation invariant (wind in, visc/drag out); "Growth"
      ! tracks spin-up. ke0 = 0 for at-rest starts ⇒ ratio falls back to "—".
      if (this%ke0 > tiny(0.0_wp)) then
         write (line, "('    En   : ',ES16.9,'  Growth ',ES10.3,'x')") &
            snap%total_ke, snap%total_ke/this%ke0
      else
         write (line, "('    En   : ',ES16.9,'  Growth         —')") snap%total_ke
      end if
      if (root) call logger%info(trim(line))

      ! Early-stop guards — printed after the line above so the last good
      ! (or first-bad) numbers are visible before the abort.
      ! Budget-scalar NaN guard: a poisoned cumulative accumulator (e.g. from
      ! a NaN in the kernel that fills mass_out / salt_src / etc.) would print
      ! a silently-wrong Error line and then recurse into the panic on the next
      ! report.  Test the active budget scalars now so a poisoned accumulator
      ! triggers the panic immediately — and the pre-abort line above shows
      ! which term is NaN.
      if (any_nan(snap%total_mass, snap%total_ke, snap%total_salt, snap%total_heat, snap%max_cfl) .or. &
          (mass_on .and. (ieee_is_nan(m_out) .or. ieee_is_nan(m_src))) .or. &
          (salt_on .and. (ieee_is_nan(s_out) .or. ieee_is_nan(s_src))) .or. &
          (heat_on .and. (ieee_is_nan(h_out) .or. ieee_is_nan(h_src)))) then
         if (root) then
            call logger%error("============================================")
            call logger%error("[panic] NaN detected in console stats — aborting")
            call logger%error("        last good t = "//to_string(snap%t)// &
                              " s (day "//to_string(day)//")")
            call logger%error("        step "//to_string(snap%step))
            call logger%error("============================================")
         end if
         error stop "console stats: NaN detected"
      end if
      if (snap%max_cfl > CFL_PANIC_THRESHOLD) then
         if (root) then
            call logger%error("============================================")
            call logger%error("[panic] MaxCFL "//to_string(snap%max_cfl)// &
                              " exceeded threshold "//to_string(CFL_PANIC_THRESHOLD))
            call logger%error("        Model on the cliff — aborting before NaN.")
            call logger%error("        day "//to_string(day)//"  step "//to_string(snap%step))
            call logger%error("============================================")
         end if
         error stop "console stats: CFL > panic threshold"
      end if

      ! Sea-ice line: ocean-area-weighted mean conc/thickness; absent ice (ice off) prints nothing.
      if (snap%ice_on .and. root) then
         write (line, "('    Ice  : conc ',F7.4,'  thick ',F9.4,' m  (ocean-area mean)')") &
            snap%mean_ci, snap%mean_hi
         call logger%info(trim(line))
      end if
   end subroutine console_stats_report

   pure function any_nan(a, b, c, d, e) result(res)
      !! `ieee_is_nan` OR-reduced across the five stats scalars.
      real(wp), intent(in) :: a, b, c, d, e
      logical :: res
      res = ieee_is_nan(a) .or. ieee_is_nan(b) .or. ieee_is_nan(c) &
            .or. ieee_is_nan(d) .or. ieee_is_nan(e)
   end function any_nan

   subroutine emit_drift_line(label, total, ref, q_out, q_src, budget_on, residual_exact)
      !! One `<Label> : <total>  Error <residual>` conservation line.  With
      !! `budget_on` the residual closes the budget — `(total − ref) + out −
      !! src` — and the cumulative outflux / surface source are appended;
      !! without it the residual is raw drift `total − ref` and the line is
      !! byte-identical to the pre-budget format.  `label` is a 4-char tag
      !! (Mass / Salt / Heat) so the colons align.
      !!
      !! Robustness note: when `budget_on = .false.` the `out`/`src` arguments
      !! are zeroed locally before the residual is formed, so a caller that
      !! passes non-zero accumulators for an inactive quantity cannot silently
      !! corrupt the raw-drift line with the budget correction.
      !!
      !! `residual_exact`: when present, the caller has already formed
      !! `(total − ref)` in FIXED POINT (`efp_real_diff`) rather than double
      !! subtraction — used in place of `(total - ref)` here.  The
      !! `budget_on` out/src correction, the format strings, and
      !! `relative_drift`'s guard are otherwise UNCHANGED.
      !! Absent ⇒ plain double subtraction.
      character(len=*), intent(in) :: label
      real(wp), intent(in) :: total, ref, q_out, q_src
      logical, intent(in) :: budget_on
      real(wp), intent(in), optional :: residual_exact
      character(len=256) :: line
      real(wp) :: residual, out_eff, src_eff

      ! Zero the budget terms when the budget is inactive so the raw-drift
      ! residual is exact even if the caller passes non-zero accumulators.
      if (budget_on) then
         out_eff = q_out
         src_eff = q_src
      else
         out_eff = 0.0_wp
         src_eff = 0.0_wp
      end if
      if (present(residual_exact)) then
         residual = residual_exact + out_eff - src_eff
      else
         residual = (total - ref) + out_eff - src_eff
      end if
      if (budget_on) then
         write (line, "('    ',A,' : ',ES16.9,'  Error ',ES10.3,&
                       &'  out ',ES10.3,'  src ',ES10.3)") &
            label, total, relative_drift(residual, ref), out_eff, src_eff
      else
         write (line, "('    ',A,' : ',ES16.9,'  Error ',ES10.3)") &
            label, total, relative_drift(residual, ref)
      end if
      call logger%info(trim(line))
   end subroutine emit_drift_line

   pure function relative_drift(change, init) result(rel)
      !! `change / init` with a zero guard for a never-set baseline.
      real(wp), intent(in) :: change, init
      real(wp) :: rel
      real(wp), parameter :: TINY_INIT = 1.0e-30_wp
      if (abs(init) > TINY_INIT) then
         rel = change/init
      else
         rel = 0.0_wp
      end if
   end function relative_drift

end module rdb_console_stats
