!! REAL ICE-SHELF MELTWATER MASS: the column grows, and every gram of it
!! is accounted for.
module test_ocean_cavity_freshwater
   !! ### What this suite gates
   !!
   !! `[ocean.cavity_melt] freshwater = "mass"` adds the meltwater instead of
   !! emulating it: `dh = m*dt/rho_0` on the top layer, `d(hS) = dh*s_ice`,
   !! `d(hT) = dh*T_b`, with the virtual salt flux removed from the tracer so the
   !! dilution is not counted twice (derivation: `rdb_ocean_cavity_flux`).
   !!
   !! Three traps, each with its own gate:
   !!
   !! 1. **Double counting.** Volume plus virtual salt flux dilutes twice as hard.
   !!    `top_salinity_follows_the_exact_dilution_law` pins `S(t) = S0*h0/(h0 +
   !!    m t/rho_0)`, not a tendency.
   !! 2. **"Agrees with the old form".** A double count also agrees to leading
   !!    order, so the equivalence gates assert the exact difference,
   !!    `(S0 - s_ice)*eps^2/(1 + eps)` (salinity) and `-eps*(A + T0 - T_b)/(1 + eps)`
   !!    (temperature), `eps = m dt/(rho_0 h0)`, and that it is nonzero.
   !! 3. **Untracked source.** The residual must sit at round-off every step, and
   !!    the domain-total change must be a tracked source (`mass_src`). The 3-D
   !!    gates check all residuals at `1e-12` and that mass grew.
   !!
   !! ### `mem:separate` discipline
   !!
   !! Direct-kernel cases map local arrays with `!$acc enter data copyin(...)` and
   !! read results back with `!$acc update self(...)` on component arrays only.
   !! Engine cases read through the production reducers. Inert on the host build.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_constants, only: wp, RHO_WATER, H_VANISHED
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_ice, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_ocean_console_stats, only: compute_total_h, compute_total_tracer, compute_total_content
   use rdb_ocean_budgets, only: ocean_budget_src, ocean_budget_out, ocean_budget_stage_weight, &
                                ocean_salt_src_sum, ocean_heat_src_sum
   use rdb_ocean_dyn, only: SPLIT_SCHEME_PRED_CORR
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_ocean_cavity_flux, only: cavity_mass_apply_impl, cavity_mass_salt_mirror_impl, &
                                    cavity_mass_melt_volume_efp, cavity_open_area_efp, cavity_comp_apply_impl, &
                                    cavity_comp_withdrawal, cavity_mass_thin_is_fatal, &
                                    H_CAVITY_FLOOR
   use rdb_grid, only: hgrid_t
   use rdb_grid_reduce, only: grid_allreduce_efp_list, grid_is_tiled
   use rdb_efp, only: efp_t, efp_from_real, efp_plus, efp_to_real
   use, intrinsic :: iso_fortran_env, only: real64
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
   use rdb_ocean_remap, only: ocean_remap_tracer_column
   use rdb_constants, only: REMAP_PPM
   use rdb_ocean_cavity_melt, only: parse_cavity_freshwater, parse_cavity_volume_comp, &
                                    CAVITY_FW_VIRTUAL, CAVITY_FW_MASS, CAVITY_FW_INVALID, &
                                    CAVITY_VC_NONE, CAVITY_VC_UNIFORM_OPEN, CAVITY_VC_INVALID
   implicit none
   private

   public :: collect_ocean_cavity_freshwater_tests

   logical, save :: comm_inited = .false.
      !! One-shot guard for `ensure_comm` (test-drive runs every case of a
      !! suite in ONE process, so the comm env must come up exactly once).

   ! ---- The single-column analytic setup --------------------------------
   real(wp), parameter :: RHO0 = 1027.51_wp
      !! ISOMIP+ `rho_ref` (Asay-Davis et al. 2016 Table 4) — deliberately
      !! NOT equal to `RHO_WATER`, so any place that confuses the
      !! Boussinesq reference with the console's mass scale shows up.
   real(wp), parameter :: CP = 3992.0_wp
      !! `SEAWATER_CP`; only the virtual heat stamp needs it.
   real(wp), parameter :: H0 = 20.0_wp
      !! Top-layer thickness (m).
   real(wp), parameter :: S0 = 34.5_wp
      !! Far-field / top-layer salinity (g/kg).
   real(wp), parameter :: T0 = -1.0_wp
      !! Top-layer temperature (degC).
   real(wp), parameter :: TB = -2.05_wp
      !! Interface temperature (degC), on the ISOMIP+ liquidus at depth.
   real(wp), parameter :: MELT = 1.0e-3_wp
      !! Melt mass flux (kg/m^2/s) — ~30 m/yr of ice, the ISOMIP+ Ocean0
      !! band.
   real(wp), parameter :: QOC = 340.0_wp
      !! Turbulent ocean -> interface heat flux (W/m^2), roughly `m*L`.
   real(wp), parameter :: DTC = 300.0_wp
      !! Column-test timestep (s).
   integer, parameter :: NSTEP_COL = 40
      !! Steps the column cases integrate for.

   ! ---- The 3-D engine setup --------------------------------------------
   integer, parameter :: N_STEPS = 20
      !! Steps of the FULL split solver every budget gate runs.
   real(wp), parameter :: DT = 300.0_wp
   real(wp), parameter :: BUDGET_TOL = 1.0e-12_wp
      !! The gate: a RELATIVE residual, so one number serves mass, salt
      !! and heat.  Not tuned — a closed budget in double precision
      !! drifts at `n_steps * eps * cancellation`, which for this domain
      !! is 1e-15..1e-13.  Raising it would mean something stopped being
      !! tracked.
   real(wp), parameter :: MELT_BED = 800.0_wp
      !! Flat bed (m) under the test cavity.
   real(wp), parameter :: DXC = 2000.0_wp
      !! Cell size (m).
   integer, parameter :: NXC = 40
      !! Cells in x.  Wide enough that the linear draft can taper to ZERO
      !! inside the domain and leave real OPEN OCEAN east of it — which
      !! the compensation gate needs (a fully ice-covered domain has
      !! nowhere to put the volume, and `cavity_comp_withdrawal` then
      !! correctly does nothing).
   integer, parameter :: NYC = 12
      !! Cells in y.

contains

   subroutine collect_ocean_cavity_freshwater_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("freshwater_and_compensation_parse", test_parse), &
                  new_unittest("mass_source_grows_the_column_by_m_dt_over_rho0", &
                               test_column_grows), &
                  new_unittest("top_salinity_follows_the_exact_dilution_law", &
                               test_dilution_law), &
                  new_unittest("top_temperature_follows_the_enthalpy_mixing_law", &
                               test_enthalpy_law), &
                  new_unittest("virtual_and_mass_differ_at_second_order_in_salinity", &
                               test_salt_second_order), &
                  new_unittest("virtual_and_mass_differ_by_the_derived_amount_in_heat", &
                               test_heat_first_order), &
                  new_unittest("freezing_removes_mass_and_concentrates_salt", &
                               test_freezing), &
                  new_unittest("freezing_through_h_vanished_is_clamped_counted_and_fatal", &
                               test_freezing_clamp), &
                  new_unittest("clamped_layer_survives_the_next_ale_remap", &
                               test_clamp_survives_remap), &
                  new_unittest("clamped_column_ledger_closes_on_the_applied_dh", &
                               test_clamp_ledger), &
                  new_unittest("clamp_never_deposits_into_an_already_thin_column", &
                               test_clamp_never_deposits), &
                  new_unittest("compensation_clamp_clears_the_vanish_marker_too", &
                               test_comp_clamp_floor), &
                  new_unittest("passive_tracer_is_diluted_by_the_added_volume", &
                               test_passive_dilution), &
                  new_unittest("pseudo_salt_mirror_matches_salinity_exactly", &
                               test_pseudo_salt_mirror), &
                  new_unittest("pseudo_salt_mirror_matches_salinity_when_clamp_fires_with_ice_salinity", &
                               test_pseudo_salt_mirror_clamped), &
                  new_unittest("compensation_withdrawal_is_volume_over_open_area", &
                               test_comp_withdrawal), &
                  new_unittest("melt_volume_efp_matches_host_efp_and_poisons_on_nan", &
                               test_melt_volume_efp), &
                  new_unittest("thin_tally_counts_owned_columns_only", test_thin_owned_only), &
                  new_unittest("grid_efp_reduce_is_identity_on_an_untiled_grid", &
                               test_grid_efp_identity), &
                  new_unittest("compensation_leaves_open_ocean_concentrations_alone", &
                               test_comp_concentrations), &
                  new_unittest("mass_budget_closes_from_step_zero_with_a_live_source", &
                               test_budget_mass), &
                  new_unittest("compensation_holds_the_domain_mass_constant", &
                               test_budget_compensated), &
                  new_unittest("mass_budget_closes_under_ct_sa_tracers", test_budget_mass_ctsa), &
                  new_unittest("mass_budget_closes_refreezing_under_ct_sa_tracers", &
                               test_budget_refreeze_ctsa), &
                  new_unittest("virtual_default_is_bit_identical_to_the_explicit_knob", &
                               test_default_bit_identical), &
                  new_unittest("b0_salt_forcing_is_the_same_under_virtual_and_mass", &
                               test_b0_equivalence), &
                  new_unittest("mass_form_refusals_are_by_name", test_refusals) &
                  ]
   end subroutine collect_ocean_cavity_freshwater_tests

   ! ======================================================================
   ! Parsing
   ! ======================================================================

   subroutine test_parse(error)
      !! The two new enums, including the "reserved vs typo" distinction
      !! every other melt selector keeps.
      type(error_type), allocatable, intent(out) :: error
      call check(error, parse_cavity_freshwater("virtual") == CAVITY_FW_VIRTUAL, &
                 "virtual parses")
      if (allocated(error)) return
      call check(error, parse_cavity_freshwater("mass") == CAVITY_FW_MASS, "mass parses")
      if (allocated(error)) return
      call check(error, parse_cavity_freshwater("nope") == CAVITY_FW_INVALID, &
                 "a typo is INVALID, not a silent default")
      if (allocated(error)) return
      call check(error, parse_cavity_volume_comp("none") == CAVITY_VC_NONE, "none parses")
      if (allocated(error)) return
      call check(error, parse_cavity_volume_comp("uniform_open_ocean") == &
                 CAVITY_VC_UNIFORM_OPEN, "uniform_open_ocean parses")
      if (allocated(error)) return
      call check(error, parse_cavity_volume_comp("uniform") == CAVITY_VC_INVALID, &
                 "a near-miss is INVALID")
   end subroutine test_parse

   ! ======================================================================
   ! Single-column driving
   ! ======================================================================

   subroutine column_step(h, sc, tc, psc, sb, hb, melt_val, do_mass, n_thin)
      !! ONE outer step of the top layer of one column, exactly as the
      !! production stage runs it: the surface-flux stamp
      !! (`apply_surface_src_2d_impl`'s arithmetic, spelt out because the
      !! whole point is that the undo is its exact negation), then — when
      !! `do_mass` — the real-mass kernel.
      !!
      !! The `(1,1,1)` arrays are mapped, pushed, called and pulled every
      !! step: the cost is irrelevant at this size and it keeps the
      !! `mem:separate` contract honest for a kernel the GPU build will
      !! run over a whole domain.
      real(wp), intent(inout) :: h, sc, tc, psc, sb, hb
         !! Top-layer thickness, the S / T / pseudo-salt CONCENTRATIONS,
         !! and the salt / heat surface budget contributors (CONTENT:
         !! `h*c` units).
      real(wp), intent(in) :: melt_val
         !! Melt mass flux (kg/m^2/s).
      logical, intent(in) :: do_mass
         !! `.true.` ⇒ the real-mass form; `.false.` ⇒ virtual only.
      integer, intent(out) :: n_thin
         !! Clamped-withdrawal count this step.

      real(wp) :: a_h(1, 1), a_melt(1, 1), a_sfar(1, 1), a_tb(1, 1)
      real(wp) :: a_hl(1, 1, 1), a_s(1, 1, 1), a_t(1, 1, 1), a_ps(1, 1, 1)
      real(wp) :: a_sb(1, 1, 1), a_hb(1, 1, 1)
      integer :: a_ktop(1, 1)
      real(wp) :: salt_cav, stamp_s, stamp_t, s_pre

      ! --- the virtual stamp, on the host, exactly as the assembler +
      ! apply pair would leave it on a fully covered column (open-water
      ! factor 0 annihilates every atmospheric band, so Q_salt IS
      ! salt_cavity and Q_heat IS -q_ocean).
      ! The stamps are CONTENT (what the budget contributors record);
      ! a content deposit over a live layer of thickness `h` moves the
      ! stored concentration by `stamp/h`.
      s_pre = sc
      salt_cav = -melt_val*(sc - 0.0_wp)
      stamp_s = (DTC/RHO0)*salt_cav
      stamp_t = (DTC/(RHO0*CP))*(-QOC)
      sc = sc + stamp_s/h
      sb = sb + stamp_s
      tc = tc + stamp_t/h
      hb = hb + stamp_t
      psc = psc + stamp_s/h
      n_thin = 0
      if (.not. do_mass) return

      a_h(1, 1) = 1.0_wp
      a_melt(1, 1) = melt_val
      a_sfar(1, 1) = s_pre
      a_tb(1, 1) = TB
      a_hl(1, 1, 1) = h
      a_s(1, 1, 1) = sc
      a_t(1, 1, 1) = tc
      a_ps(1, 1, 1) = psc
      a_sb(1, 1, 1) = sb
      a_hb(1, 1, 1) = hb
      a_ktop(1, 1) = 1

      !$omp target enter data map(to: a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, &
      !$omp&                  a_ps, a_sb, a_hb, a_ktop)
      !$omp target update to(a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, &
      !$omp&              a_ps, a_sb, a_hb, a_ktop)
      ! The mirror runs FIRST: it forms its own h_before -> h_after pair from the
      ! pre-source thickness, which the apply overwrites.
      call cavity_mass_salt_mirror_impl(1, 1, 1, DTC/RHO0, DTC/RHO0, 0.0_wp, &
                                        a_h, a_melt, a_sfar, a_hl, a_ps, a_ktop)
      call cavity_mass_apply_impl(1, 1, 1, DTC/RHO0, DTC/RHO0, 0.0_wp, &
                                  a_h, a_melt, a_sfar, a_tb, &
                                  a_hl, a_s, a_t, a_sb, a_hb, a_ktop, n_thin)
      !$omp target update from(a_hl, a_s, a_t, a_ps, a_sb, a_hb)
      !$omp target exit data map(delete: a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, &
      !$omp&                 a_ps, a_sb, a_hb, a_ktop)

      h = a_hl(1, 1, 1)
      sc = a_s(1, 1, 1)
      tc = a_t(1, 1, 1)
      psc = a_ps(1, 1, 1)
      sb = a_sb(1, 1, 1)
      hb = a_hb(1, 1, 1)
   end subroutine column_step

   ! ======================================================================
   ! The analytic column gates
   ! ======================================================================

   subroutine test_column_grows(error)
      !! Constant `m` for `N` steps ⇒ the column is thicker by exactly
      !! `N*m*dt/rho_0`.  "Exactly" to the accumulation bound: `N` adds,
      !! each rounding at `eps*h`.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h, sc, tc, psc, sb, hb, dh, tol
      integer :: n, n_thin

      call seed(h, sc, tc, psc, sb, hb)
      dh = MELT*(DTC/RHO0)
      do n = 1, NSTEP_COL
         call column_step(h, sc, tc, psc, sb, hb, MELT, .true., n_thin)
      end do
      tol = 4.0_wp*real(NSTEP_COL, wp)*epsilon(1.0_wp)*(H0 + NSTEP_COL*dh)
      call check(error, abs(h - (H0 + real(NSTEP_COL, wp)*dh)) <= tol, &
                 "thickness grew by exactly N*m*dt/rho_0")
      if (allocated(error)) return
      call check(error, dh > 0.0_wp .and. h > H0, "and it actually grew")
   end subroutine test_column_grows

   subroutine test_dilution_law(error)
      !! `s_ice = 0`, no mixing ⇒ the salinity follows the CLOSED FORM
      !! `S(t) = S0*h0/(h0 + m t/rho_0)`.  A double count (volume AND
      !! virtual flux) halves the numerator's survival and misses this by
      !! ~`eps` of the signal, which the bound below cannot absorb.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h, sc, tc, psc, sb, hb, dh, s_exact, tol
      integer :: n, n_thin

      call seed(h, sc, tc, psc, sb, hb)
      dh = MELT*(DTC/RHO0)
      do n = 1, NSTEP_COL
         call column_step(h, sc, tc, psc, sb, hb, MELT, .true., n_thin)
      end do
      s_exact = S0*H0/(H0 + real(NSTEP_COL, wp)*dh)
      ! The undo is the exact negation of the stamp, so `sc` only carries
      ! `N` roundings of `(sc + X) - X`, each at `eps*|sc|`.
      tol = 8.0_wp*real(NSTEP_COL, wp)*epsilon(1.0_wp)*S0
      call check(error, abs(sc - s_exact) <= tol, "S follows the exact dilution law")
      if (allocated(error)) return
      call check(error, s_exact < S0 - 1.0e-4_wp, &
                 "and the dilution is a real, resolvable freshening")
   end subroutine test_dilution_law

   subroutine test_enthalpy_law(error)
      !! With the turbulent flux ALSO on, the closed form is the mixing
      !! law `T(t) = (h0 T0 + A h0 + (m t/rho_0) T_b)/(h0 + m t/rho_0)`
      !! per step, accumulated — asserted here as the equivalent
      !! statement that `h*T` grew by exactly `N*(A*h0_stamp + dh*T_b)`,
      !! where the stamp is the same every step because `Q_heat` is.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h, sc, tc, psc, sb, hb, dh, stamp_t, ht_exact, tol
      integer :: n, n_thin

      call seed(h, sc, tc, psc, sb, hb)
      dh = MELT*(DTC/RHO0)
      stamp_t = (DTC/(RHO0*CP))*(-QOC)
      do n = 1, NSTEP_COL
         call column_step(h, sc, tc, psc, sb, hb, MELT, .true., n_thin)
      end do
      ht_exact = H0*T0 + real(NSTEP_COL, wp)*(stamp_t + dh*TB)
      tol = 8.0_wp*real(NSTEP_COL, wp)*epsilon(1.0_wp)*abs(H0*T0)
      call check(error, abs(h*tc - ht_exact) <= tol, &
                 "h*T grew by the turbulent stamp plus the meltwater enthalpy dh*T_b")
      if (allocated(error)) return
      ! The meltwater arrives COLDER than the column, so the enthalpy
      ! term cools it on top of the turbulent loss — both signs negative.
      call check(error, dh*TB < 0.0_wp .and. h*tc < H0*T0, &
                 "and the added water cools the column")
   end subroutine test_enthalpy_law

   subroutine test_salt_second_order(error)
      !! ONE step from the same state under both forms.  The difference
      !! is EXACTLY `(S0 - s_ice)*eps^2/(1 + eps)` — second order — and
      !! it is NOT zero.  Asserting only "they agree" would also pass on
      !! a double count, which agrees to leading order too.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: hm, scm, tcm, pscm, sbm, hbm
      real(wp) :: hv, scv, tcv, pscv, sbv, hbv
      real(wp) :: eps, ds_m, ds_v, diff, predicted
      integer :: n_thin

      call seed(hm, scm, tcm, pscm, sbm, hbm)
      call seed(hv, scv, tcv, pscv, sbv, hbv)
      call column_step(hm, scm, tcm, pscm, sbm, hbm, MELT, .true., n_thin)
      call column_step(hv, scv, tcv, pscv, sbv, hbv, MELT, .false., n_thin)

      eps = MELT*(DTC/RHO0)/H0
      ds_m = scm - S0
      ds_v = scv - S0
      diff = ds_m - ds_v
      predicted = (S0 - 0.0_wp)*eps*eps/(1.0_wp + eps)
      call check(error, abs(diff - predicted) <= 1.0e-9_wp*abs(predicted) + &
                 8.0_wp*epsilon(1.0_wp)*S0, &
                 "the salinity difference is exactly (S0-s_ice)*eps^2/(1+eps)")
      if (allocated(error)) return
      call check(error, abs(diff) > 0.5_wp*predicted .and. predicted > 0.0_wp, &
                 "and it is NOT zero — the two forms are not the same answer")
      if (allocated(error)) return
      call check(error, abs(diff) < 1.0e-3_wp*abs(ds_v), &
                 "but it is a small correction to the first-order term")
   end subroutine test_salt_second_order

   subroutine test_heat_first_order(error)
      !! The temperature twin: `dT_mass - dT_virtual = -eps*(A + T0 -
      !! T_b)/(1 + eps)` with `A = -q_ocean*dt/(rho_0 cp h0)`.  Unlike
      !! the salt case this is FIRST order in `eps` — the virtual form
      !! deliberately drops the `-m*c_w*(T_w - T_b)` dilution term — and
      !! the gate asserts the size, not that it vanishes.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: hm, scm, tcm, pscm, sbm, hbm
      real(wp) :: hv, scv, tcv, pscv, sbv, hbv
      real(wp) :: eps, a_term, dt_m, dt_v, diff, predicted
      integer :: n_thin

      call seed(hm, scm, tcm, pscm, sbm, hbm)
      call seed(hv, scv, tcv, pscv, sbv, hbv)
      call column_step(hm, scm, tcm, pscm, sbm, hbm, MELT, .true., n_thin)
      call column_step(hv, scv, tcv, pscv, sbv, hbv, MELT, .false., n_thin)

      eps = MELT*(DTC/RHO0)/H0
      a_term = -QOC*DTC/(RHO0*CP*H0)
      dt_m = tcm - T0
      dt_v = tcv - T0
      diff = dt_m - dt_v
      predicted = -eps*(a_term + T0 - TB)/(1.0_wp + eps)
      call check(error, abs(diff - predicted) <= 1.0e-9_wp*abs(predicted) + &
                 8.0_wp*epsilon(1.0_wp)*abs(T0), &
                 "the temperature difference is exactly -eps*(A + T0 - T_b)/(1+eps)")
      if (allocated(error)) return
      call check(error, abs(diff) > 0.0_wp, "and it is not zero")
   end subroutine test_heat_first_order

   subroutine test_freezing(error)
      !! `m < 0` withdraws mass and CONCENTRATES the salt — the same
      !! closed form with a negative `dh`, so `S > S0`.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h, sc, tc, psc, sb, hb, dh, s_exact
      integer :: n, n_thin

      call seed(h, sc, tc, psc, sb, hb)
      dh = (-MELT)*(DTC/RHO0)
      do n = 1, NSTEP_COL
         call column_step(h, sc, tc, psc, sb, hb, -MELT, .true., n_thin)
         call check(error, n_thin == 0, "no clamping at this thickness")
         if (allocated(error)) return
      end do
      s_exact = S0*H0/(H0 + real(NSTEP_COL, wp)*dh)
      call check(error, h < H0 .and. s_exact > S0, "freezing thins and concentrates")
      if (allocated(error)) return
      call check(error, abs(sc - s_exact) <= &
                 8.0_wp*real(NSTEP_COL, wp)*epsilon(1.0_wp)*S0, &
                 "and it follows the same closed form with dh < 0")
   end subroutine test_freezing

   subroutine test_freezing_clamp(error)
      !! A freezing column whose top layer is thinner than `|m|dt/rho_0`
      !! must NOT be driven onto or through the vanish marker.  The
      !! withdrawal is clamped to what is there ABOVE `H_CAVITY_FLOOR`,
      !! the column is COUNTED, and the count is FATAL
      !! (`cavity_mass_thin_is_fatal`) because a clamped withdrawal no
      !! longer matches the tracked mass source.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: a_h(1, 1), a_melt(1, 1), a_sfar(1, 1), a_tb(1, 1)
      real(wp) :: a_hl(1, 1, 1), a_s(1, 1, 1), a_t(1, 1, 1)
      real(wp) :: a_sb(1, 1, 1), a_hb(1, 1, 1)
      real(wp) :: h_small, big_melt
      integer :: a_ktop(1, 1)
      integer :: n_thin

      ! A 1 mm top layer against a freezing flux that would take a metre.
      h_small = 1.0e-3_wp
      big_melt = -1.0_wp*RHO0/DTC
      a_h(1, 1) = 1.0_wp
      a_melt(1, 1) = big_melt
      a_sfar(1, 1) = S0
      a_tb(1, 1) = TB
      a_hl(1, 1, 1) = h_small
      a_s(1, 1, 1) = S0
      a_t(1, 1, 1) = T0
      a_sb(1, 1, 1) = 0.0_wp
      a_hb(1, 1, 1) = 0.0_wp
      a_ktop(1, 1) = 1

      !$omp target enter data map(to: a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_sb, a_hb, a_ktop)
      !$omp target update to(a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_sb, a_hb, a_ktop)
      call cavity_mass_apply_impl(1, 1, 1, DTC/RHO0, DTC/RHO0, 0.0_wp, &
                                  a_h, a_melt, a_sfar, a_tb, &
                                  a_hl, a_s, a_t, a_sb, a_hb, a_ktop, n_thin)
      !$omp target update from(a_hl)
      !$omp target exit data map(delete: a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_sb, a_hb, a_ktop)

      call check(error, n_thin == 1, "the starved column is counted")
      if (allocated(error)) return
      call check(error, a_hl(1, 1, 1) > H_VANISHED, &
                 "and clamped STRICTLY ABOVE the vanish marker, never onto or "// &
                 "through it — every gate in the tree tests the marker with a "// &
                 "strict `>`, so a layer left ON it reads as vanished")
      if (allocated(error)) return
      call check(error, a_hl(1, 1, 1) == H_CAVITY_FLOOR, &
                 "pinned EXACTLY at H_CAVITY_FLOOR, never a ulp below")
      if (allocated(error)) return
      call check(error, cavity_mass_thin_is_fatal(1), "any clamped column is fatal")
      if (allocated(error)) return
      call check(error,.not. cavity_mass_thin_is_fatal(0), "zero is not")
   end subroutine test_freezing_clamp

   subroutine test_clamp_survives_remap(error)
      !! The clamp's purpose, asserted end to end (audit V10). The clamp fires,
      !! then the run aborts, but only after the state is written and the ALE
      !! remap runs on the same thermo step. `H_VANISHED` is the D4 skip/merge
      !! marker and every gate tests it with a strict `>`: a layer left exactly on
      !! the marker is empty, and its concentration is carried along stale, so the
      !! heat and salt the clamp protects are dropped from the ledger.
      !!
      !! Run the clamped apply, pass `(h, c)` to the production column remap with
      !! `h_new = h_old`, and require the layer to be live and `c` back exactly
      !! (content `h*c` intact). One ulp decides liveness, hence the explicit check.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: a_h(1, 1), a_melt(1, 1), a_sfar(1, 1), a_tb(1, 1)
      real(wp) :: a_hl(1, 1, 1), a_s(1, 1, 1), a_t(1, 1, 1)
      real(wp) :: a_sb(1, 1, 1), a_hb(1, 1, 1)
      real(wp) :: h_col(1), s_col(1), t_col(1)
      real(wp) :: h_small, big_melt
      integer :: a_ktop(1, 1)
      integer :: n_thin

      h_small = 1.0e-3_wp
      big_melt = -1.0_wp*RHO0/DTC
      a_h(1, 1) = 1.0_wp
      a_melt(1, 1) = big_melt
      a_sfar(1, 1) = S0
      a_tb(1, 1) = TB
      a_hl(1, 1, 1) = h_small
      a_s(1, 1, 1) = S0
      a_t(1, 1, 1) = T0
      a_sb(1, 1, 1) = 0.0_wp
      a_hb(1, 1, 1) = 0.0_wp
      a_ktop(1, 1) = 1

      !$omp target enter data map(to: a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_sb, a_hb, a_ktop)
      !$omp target update to(a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_sb, a_hb, a_ktop)
      call cavity_mass_apply_impl(1, 1, 1, DTC/RHO0, DTC/RHO0, 0.0_wp, &
                                  a_h, a_melt, a_sfar, a_tb, &
                                  a_hl, a_s, a_t, a_sb, a_hb, a_ktop, n_thin)
      !$omp target update from(a_hl, a_s, a_t)
      !$omp target exit data map(delete: a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_sb, a_hb, a_ktop)

      call check(error, n_thin == 1, "the fixture must actually clamp")
      if (allocated(error)) return

      h_col(1) = a_hl(1, 1, 1)
      s_col(1) = a_s(1, 1, 1)
      t_col(1) = a_t(1, 1, 1)
      call check(error, h_col(1) > H_VANISHED .and. abs(h_col(1)*s_col(1)) > 0.0_wp, &
                 "the clamped layer must be LIVE and still carry salt content to lose")
      if (allocated(error)) return

      call ocean_remap_tracer_column(1, h_col, h_col, s_col, REMAP_PPM)
      call ocean_remap_tracer_column(1, h_col, h_col, t_col, REMAP_PPM)

      call check(error, s_col(1) == a_s(1, 1, 1), &
                 "an IDENTITY remap of the clamped layer must return its salt "// &
                 "concentration (hence content) unchanged")
      if (allocated(error)) return
      call check(error, t_col(1) == a_t(1, 1, 1), &
                 "and its heat concentration (hence content) unchanged")
   end subroutine test_clamp_survives_remap

   subroutine test_clamp_ledger(error)
      !! When the clamp fires, the three per-cell increments must still be
      !! consistent with ONE applied `dh` — the budget principle in its
      !! local form: mass, salt and heat all reference the same
      !! withdrawal, so the residual against the APPLIED source is
      !! round-off.  (It is the mismatch against the UNCLAMPED, tracked
      !! source that makes the step fatal; that is the caller's decision,
      !! and the state it aborts on still has to be self-consistent.)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: a_h(1, 1), a_melt(1, 1), a_sfar(1, 1), a_tb(1, 1)
      real(wp) :: a_hl(1, 1, 1), a_s(1, 1, 1), a_t(1, 1, 1)
      real(wp) :: a_sb(1, 1, 1), a_hb(1, 1, 1)
      real(wp) :: h_small, big_melt, dh_applied, virt, undo
      real(wp) :: d_hs, d_ht, scale_s, scale_t
      integer :: a_ktop(1, 1)
      integer :: n_thin

      h_small = 1.0e-3_wp
      big_melt = -1.0_wp*RHO0/DTC
      a_h(1, 1) = 1.0_wp
      a_melt(1, 1) = big_melt
      a_sfar(1, 1) = S0
      a_tb(1, 1) = TB
      a_hl(1, 1, 1) = h_small
      a_s(1, 1, 1) = S0
      a_t(1, 1, 1) = T0
      a_sb(1, 1, 1) = 0.0_wp
      a_hb(1, 1, 1) = 0.0_wp
      a_ktop(1, 1) = 1

      !$omp target enter data map(to: a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_sb, a_hb, a_ktop)
      !$omp target update to(a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_sb, a_hb, a_ktop)
      call cavity_mass_apply_impl(1, 1, 1, DTC/RHO0, DTC/RHO0, 0.0_wp, &
                                  a_h, a_melt, a_sfar, a_tb, &
                                  a_hl, a_s, a_t, a_sb, a_hb, a_ktop, n_thin)
      !$omp target update from(a_hl, a_s, a_t, a_sb, a_hb)
      !$omp target exit data map(delete: a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_sb, a_hb, a_ktop)

      dh_applied = a_hl(1, 1, 1) - h_small
      ! CONTENT changes (h*c), the quantity the budget contributors record.
      d_hs = a_hl(1, 1, 1)*a_s(1, 1, 1) - h_small*S0
      d_ht = a_hl(1, 1, 1)*a_t(1, 1, 1) - h_small*T0
      ! The kernel's salt increment is `-(dt/rho0)*virt + dh*s_ice`, and
      ! `s_ice = 0` here, so the salt leg is purely the exact negation of
      ! the virtual stamp.  The heat increment is `dh*T_b`, and it is the
      ! one that has to follow the CLAMPED dh rather than the requested
      ! one — the property this case exists to pin.
      virt = -big_melt*(S0 - 0.0_wp)
      undo = -(DTC/RHO0)*virt
      scale_s = max(abs(undo), abs(h_small*S0))
      scale_t = max(abs(dh_applied*TB), abs(h_small*T0))

      call check(error, n_thin == 1, "the fixture must actually clamp")
      if (allocated(error)) return
      call check(error, dh_applied < 0.0_wp, "and the applied dh must be a WITHDRAWAL")
      if (allocated(error)) return
      call check(error, a_hl(1, 1, 1) == H_CAVITY_FLOOR, "landing exactly on the floor")
      if (allocated(error)) return
      call check(error, abs(d_ht - dh_applied*TB) <= 1.0e-13_wp*scale_t, &
                 "the heat increment must be dh_APPLIED*T_b — the clamped "// &
                 "withdrawal, not the requested one")
      if (allocated(error)) return
      call check(error, abs(d_hs - undo) <= 1.0e-13_wp*scale_s, &
                 "the salt increment must be the exact negation of the virtual stamp")
      if (allocated(error)) return
      ! Not bit-for-bit any more: the state is a concentration, so the
      ! content it implies is `h_new*((c*h_old + src)/h_new)`, which
      ! differs from `src` by a few ulps of `h*c`.
      call check(error, abs(a_sb(1, 1, 1) - d_hs) <= 1.0e-13_wp*scale_s, &
                 "and the salt BUDGET contributor must equal it to round-off")
      if (allocated(error)) return
      call check(error, abs(a_hb(1, 1, 1) - d_ht) <= 1.0e-13_wp*scale_t, &
                 "same for heat — the ledger names every gram it moved")
   end subroutine test_clamp_ledger

   subroutine test_clamp_never_deposits(error)
      !! A column ALREADY at or below the floor when the withdrawal
      !! arrives must have the withdrawal REFUSED, not turned into a
      !! deposit.  Pinning `h` UP to the floor there would invent mass the
      !! tracked source never named — a worse failure than the one the
      !! floor prevents, and exactly what a bare `hn = floor` clamp does.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: a_h(1, 1), a_melt(1, 1), a_sfar(1, 1), a_tb(1, 1)
      real(wp) :: a_hl(1, 1, 1), a_s(1, 1, 1), a_t(1, 1, 1)
      real(wp) :: a_sb(1, 1, 1), a_hb(1, 1, 1)
      real(wp) :: h_tiny
      integer :: a_ktop(1, 1)
      integer :: n_thin

      h_tiny = 0.5_wp*H_VANISHED
      a_h(1, 1) = 1.0_wp
      a_melt(1, 1) = -1.0_wp*RHO0/DTC
      a_sfar(1, 1) = S0
      a_tb(1, 1) = TB
      a_hl(1, 1, 1) = h_tiny
      a_s(1, 1, 1) = S0
      a_t(1, 1, 1) = T0
      a_sb(1, 1, 1) = 0.0_wp
      a_hb(1, 1, 1) = 0.0_wp
      a_ktop(1, 1) = 1

      !$omp target enter data map(to: a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_sb, a_hb, a_ktop)
      !$omp target update to(a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_sb, a_hb, a_ktop)
      call cavity_mass_apply_impl(1, 1, 1, DTC/RHO0, DTC/RHO0, 0.0_wp, &
                                  a_h, a_melt, a_sfar, a_tb, &
                                  a_hl, a_s, a_t, a_sb, a_hb, a_ktop, n_thin)
      !$omp target update from(a_hl, a_hb)
      !$omp target exit data map(delete: a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_sb, a_hb, a_ktop)

      call check(error, n_thin == 1, "the refusal is still counted (and so still fatal)")
      if (allocated(error)) return
      call check(error, a_hl(1, 1, 1) == h_tiny, &
                 "an already-thin column must be left exactly where it was — the "// &
                 "withdrawal refused, never converted into a deposit")
      if (allocated(error)) return
      call check(error, a_hb(1, 1, 1) == 0.0_wp, &
                 "and a refused withdrawal moves no heat (dh = 0 exactly)")
   end subroutine test_clamp_never_deposits

   subroutine test_comp_clamp_floor(error)
      !! The compensation sink carries the same clamp, so it needs the
      !! same floor: its victim is an OPEN-OCEAN column, which is not
      !! under the ice at all but is remapped by the same ALE pass.
      !! Two columns — one deep enough to pay in full, one that cannot.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: wet(2, 1), cov(2, 1), scal(2, 1)
      real(wp) :: hl(2, 1, 1), sc(2, 1, 1), tc(2, 1, 1)
      real(wp) :: sb(2, 1, 1), hb(2, 1, 1)
      real(wp) :: dw, h_deep, h_thin
      integer :: n_thin

      h_deep = 10.0_wp
      h_thin = 1.0e-3_wp
      dw = 0.5_wp
      wet = 1.0_wp
      cov = 0.0_wp
      scal = 1.0_wp
      hl(1, 1, 1) = h_deep
      hl(2, 1, 1) = h_thin
      sc(1, 1, 1) = S0
      sc(2, 1, 1) = S0
      tc(1, 1, 1) = T0
      tc(2, 1, 1) = T0
      sb = 0.0_wp
      hb = 0.0_wp

      !$omp target enter data map(to: wet, cov, scal, hl, sc, tc, sb, hb)
      !$omp target update to(wet, cov, scal, hl, sc, tc, sb, hb)
      call cavity_comp_apply_impl(2, 1, 1, dw, wet, cov, hl, sc, tc, sb, hb, &
                                  scal, n_thin)
      !$omp target update from(hl, sc, scal)
      !$omp target exit data map(delete: wet, cov, scal, hl, sc, tc, sb, hb)

      call check(error, n_thin == 1, "only the starved column is counted")
      if (allocated(error)) return
      call check(error, abs(hl(1, 1, 1) - (h_deep - dw)) < 1.0e-12_wp, &
                 "the deep column pays in full")
      if (allocated(error)) return
      call check(error, hl(2, 1, 1) > H_VANISHED, &
                 "the starved column is left STRICTLY above the vanish marker")
      if (allocated(error)) return
      call check(error, hl(2, 1, 1) == H_CAVITY_FLOOR, "exactly on H_CAVITY_FLOOR")
      if (allocated(error)) return
      ! And the concentration is untouched, which is the sink's contract.
      call check(error, abs(sc(2, 1, 1) - S0) < 1.0e-10_wp, &
                 "a clamped sink still carries the column's own S out")
   end subroutine test_comp_clamp_floor

   subroutine test_passive_dilution(error)
      !! A passive tracer with ZERO content in the meltwater: the layer
      !! thickens, the tracer CONTENT `h*c` must not change, so the stored
      !! concentration must fall by exactly the dilution factor
      !! `c = c0*H0/(H0 + N*dh)`.  (With the old content storage this was
      !! free -- `h` grew and `hTr` did not.  With concentration storage
      !! the production driver `ocean_cavity_mass_step` has to do it: a
      !! `c` left untouched while `h` grows CREATES tracer.)  Asserted
      !! through the PRODUCTION driver on a small covered plane, as the
      !! content `sum(h*c)` of the passive tracer (conserved, meltwater
      !! carries none) and as the closed-form concentration.
      use rdb_grid, only: hgrid_t
      use rdb_multilayer_state, only: multilayer_state_t
      use rdb_ocean_metrics, only: ocean_metrics_t
      use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
      use rdb_ocean_cavity_flux, only: ocean_cavity_flux_t, ocean_cavity_mass_step
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NXP = 4, NYP = 3, NGH = 2, NZP = 2
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(ocean_cavity_flux_t) :: cav
      real(wp) :: dh, c_exact, content0, content1, c_got
      integer :: idx_c, n, nx, ny

      call ensure_comm()
      call grid%init(NXP, NYP, NGH, 1000.0_wp, 1000.0_wp)
      nx = grid%nx_total
      ny = grid%ny_total
      metrics%use_cavity = .true.
      call make_cartesian_metrics(metrics, grid)
      metrics%cover_frac = 1.0_wp
      !$omp target update to(metrics%cover_frac)

      ms%nz_ml = NZP
      call ms%init(grid)
      call ms%register_passive_tracer(grid, "dye", "1", "passive dye", idx_c)
      call check(error, idx_c > 0, "passive tracer registers")
      if (allocated(error)) return
      ms%h_layer = H0
      ms%tracers(ms%idx_temperature)%c = T0
      ms%tracers(ms%idx_salinity)%c = S0
      ms%tracers(idx_c)%c = 1.0_wp
      ms%wet_mask = 1.0_wp
      ms%k_top = NZP
      ms%k_top_u = NZP
      ms%k_top_v = NZP

      cav%enable = .true.
      call cav%init(grid)
      cav%freshwater = CAVITY_FW_MASS
      cav%volume_comp = CAVITY_VC_NONE
      cav%rho0 = RHO0
      cav%s_ice = 0.0_wp
      cav%active = 1.0_wp
      cav%melt = MELT
      cav%s_far = S0
      cav%t_b = TB

      !$omp target enter data map(to: ms, cav)
      call ms%enter_data()
      call cav%enter_data()
      content0 = sum(ms%h_layer(:, :, NZP)*ms%tracers(idx_c)%c(:, :, NZP))
      do n = 1, NSTEP_COL
         call ocean_cavity_mass_step(grid, metrics, cav, ms, DTC, 1.0_wp)
      end do
      !$omp target update from(ms%h_layer, ms%tracers(idx_c)%c)
      call cav%exit_data()
      call ms%exit_data()
      !$omp target exit data map(delete: ms, cav)

      dh = MELT*(DTC/RHO0)
      c_exact = H0/(H0 + real(NSTEP_COL, wp)*dh)
      content1 = sum(ms%h_layer(:, :, NZP)*ms%tracers(idx_c)%c(:, :, NZP))
      c_got = ms%tracers(idx_c)%c(NGH + 2, NGH + 2, NZP)
      call check(error, ms%h_layer(NGH + 2, NGH + 2, NZP) > H0, "the column really thickened")
      if (allocated(error)) return
      call check(error, abs(content1 - content0) <= 1.0e-12_wp*content0, &
                 "meltwater carries no passive tracer: the layer's passive content h*c "// &
                 "must be unchanged")
      if (allocated(error)) return
      call check(error, abs(c_got - c_exact) <= 8.0_wp*real(NSTEP_COL, wp)*epsilon(1.0_wp), &
                 "and the passive concentration is diluted by exactly the added volume")
      call destroy_cartesian_metrics(metrics)
      call cav%destroy()
      call ms%destroy()
   end subroutine test_passive_dilution

   subroutine test_pseudo_salt_mirror(error)
      !! Pseudo-salt is "given S's surface salt flux".  Under the mass
      !! form that flux is `dh*s_ice` and the virtual increment must be
      !! taken back from it too — otherwise its deviation from `S` would
      !! measure the BOOKKEEPING rather than the transport path, which is
      !! the one thing it exists to isolate.  Seeded to `S`, it must stay
      !! bit-for-bit equal to it.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h, sc, tc, psc, sb, hb
      integer :: n, n_thin

      call seed(h, sc, tc, psc, sb, hb)
      do n = 1, NSTEP_COL
         call column_step(h, sc, tc, psc, sb, hb, MELT, .true., n_thin)
      end do
      call check(error, psc == sc, &
                 "pseudo-salt tracks salinity bit-for-bit under the mass form")
   end subroutine test_pseudo_salt_mirror

   subroutine test_pseudo_salt_mirror_clamped(error)
      !! The mirror must deposit the APPLIED (clamped) `dh*s_ice`, not the
      !! requested `melt*dt/rho_0*s_ice`.  A freezing flux far larger than
      !! the 1 mm top layer fires the `H_CAVITY_FLOOR` clamp while
      !! `s_ice /= 0`; pseudo-salt seeded to `S` (Shao et al., 2016) must
      !! then stay bit-for-bit equal to it, since both receive the same
      !! flux.  Before the fix the mirror used the unclamped withdrawal.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: a_h(1, 1), a_melt(1, 1), a_sfar(1, 1), a_tb(1, 1)
      real(wp) :: a_hl(1, 1, 1), a_s(1, 1, 1), a_t(1, 1, 1), a_ps(1, 1, 1)
      real(wp) :: a_sb(1, 1, 1), a_hb(1, 1, 1)
      real(wp), parameter :: S_ICE = 5.0_wp
      integer :: a_ktop(1, 1)
      integer :: n_thin

      a_h(1, 1) = 1.0_wp
      a_melt(1, 1) = -1.0_wp*RHO0/DTC
      a_sfar(1, 1) = S0
      a_tb(1, 1) = TB
      a_hl(1, 1, 1) = 1.0e-3_wp
      a_s(1, 1, 1) = S0
      a_ps(1, 1, 1) = S0
      a_t(1, 1, 1) = T0
      a_sb(1, 1, 1) = 0.0_wp
      a_hb(1, 1, 1) = 0.0_wp
      a_ktop(1, 1) = 1

      !$omp target enter data map(to: a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_ps, a_sb, a_hb, a_ktop)
      !$omp target update to(a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_ps, a_sb, a_hb, a_ktop)
      call cavity_mass_salt_mirror_impl(1, 1, 1, DTC/RHO0, DTC/RHO0, S_ICE, &
                                        a_h, a_melt, a_sfar, a_hl, a_ps, a_ktop)
      call cavity_mass_apply_impl(1, 1, 1, DTC/RHO0, DTC/RHO0, S_ICE, &
                                  a_h, a_melt, a_sfar, a_tb, &
                                  a_hl, a_s, a_t, a_sb, a_hb, a_ktop, n_thin)
      !$omp target update from(a_hl, a_s, a_ps)
      !$omp target exit data map(delete: a_h, a_melt, a_sfar, a_tb, a_hl, a_s, a_t, a_ps, a_sb, a_hb, a_ktop)

      call check(error, n_thin == 1, "the clamp fired")
      if (allocated(error)) return
      call check(error, a_s(1, 1, 1) /= S0, "salinity moved (non-trivial case)")
      if (allocated(error)) return
      call check(error, a_ps(1, 1, 1) == a_s(1, 1, 1), &
                 "pseudo-salt equals salinity bit-for-bit when the clamp fires and s_ice /= 0")
   end subroutine test_pseudo_salt_mirror_clamped

   subroutine test_melt_volume_efp(error)
      !! The device EFP melt-volume reduction against the host EFP sum over
      !! the same OWNED cells (ghosts hold large values that must NOT be
      !! counted; a mixed-sign, widely varying, partly inactive field), and
      !! the non-finite contract: a NaN in an ACTIVE owned cell makes the
      !! result NaN (never a plausible finite number), while the same NaN
      !! in an inactive cell or a ghost is not summed.  GPU rules: every
      !! array the kernel touches is mapped, and the host fill is pushed
      !! with `update device` (component-free plain arrays).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 17, NY = 13, NG = 3
      real(wp) :: a_act(NX, NY), a_melt(NX, NY), a_area(NX, NY), a_wet(NX, NY), a_cov(NX, NY)
      type(efp_t) :: dev, ref, tmp
      real(wp) :: dto, plain
      integer :: i, j

      dto = 900.0_wp/RHO0
      do j = 1, NY
         do i = 1, NX
            a_area(i, j) = 4.0e6_wp*(1.0_wp + 0.3_wp*sin(0.7_wp*real(i, wp) + 0.3_wp*real(j, wp)))
            a_melt(i, j) = 3.0e-4_wp*sin(1.3_wp*real(i, wp))*cos(0.9_wp*real(j, wp)) + &
                           1.0e-7_wp*real(i*j, wp)
            a_act(i, j) = merge(1.0_wp, 0.0_wp, mod(i + 2*j, 5) /= 0)
            a_wet(i, j) = merge(1.0_wp, 0.0_wp, mod(i*j, 7) /= 3)
            a_cov(i, j) = merge(1.0_wp, 0.0_wp, i < 9)
            if (i <= NG .or. i > NX - NG .or. j <= NG .or. j > NY - NG) a_melt(i, j) = 1.0e3_wp
         end do
      end do

      ref%v = 0
      ref%poison = 0
      plain = 0.0_wp
      do j = NG + 1, NY - NG
         do i = NG + 1, NX - NG
            if (a_act(i, j) > 0.5_wp) then
               tmp = efp_from_real(real(a_melt(i, j)*dto*a_area(i, j), real64))
               ref = efp_plus(ref, tmp)
               plain = plain + a_melt(i, j)*dto*a_area(i, j)
            end if
         end do
      end do

      !$omp target enter data map(to: a_act, a_melt, a_area)
      dev = cavity_mass_melt_volume_efp(NX, NY, NG, dto, a_act, a_melt, a_area)
      call check(error, all(dev%v == ref%v) .and. dev%poison == 0, &
                 "device EFP melt volume must equal the host EFP sum bit-for-bit")
      if (allocated(error)) then
         !$omp target exit data map(delete: a_act, a_melt, a_area)
         return
      end if
      call check(error, abs(real(efp_to_real(dev), wp) - plain) <= 1.0e-12_wp*abs(plain), &
                 "and agree with the plain sum to round-off")
      if (allocated(error)) then
         !$omp target exit data map(delete: a_act, a_melt, a_area)
         return
      end if

      ! A NaN in an INACTIVE owned cell and in a ghost is not summed.
      a_melt(NG + 1, NG + 1) = ieee_value(1.0_wp, ieee_quiet_nan)
      a_act(NG + 1, NG + 1) = 0.0_wp
      a_melt(1, 1) = ieee_value(1.0_wp, ieee_quiet_nan)
      !$omp target update to(a_act, a_melt)
      dev = cavity_mass_melt_volume_efp(NX, NY, NG, dto, a_act, a_melt, a_area)
      ! (the inactive cell was active in the reference; recompute it)
      ref%v = 0
      ref%poison = 0
      do j = NG + 1, NY - NG
         do i = NG + 1, NX - NG
            if (a_act(i, j) > 0.5_wp) then
               ref = efp_plus(ref, efp_from_real(real(a_melt(i, j)*dto*a_area(i, j), real64)))
            end if
         end do
      end do
      call check(error, all(dev%v == ref%v) .and. dev%poison == 0 .and. &
                 ieee_is_finite(real(efp_to_real(dev), wp)), &
                 "a NaN in an inactive cell or a ghost must not be summed")
      if (allocated(error)) then
         !$omp target exit data map(delete: a_act, a_melt, a_area)
         return
      end if

      ! A NaN in an ACTIVE owned cell poisons the result.
      a_melt(NG + 2, NG + 2) = ieee_value(1.0_wp, ieee_quiet_nan)
      a_act(NG + 2, NG + 2) = 1.0_wp
      !$omp target update to(a_act, a_melt)
      dev = cavity_mass_melt_volume_efp(NX, NY, NG, dto, a_act, a_melt, a_area)
      !$omp target exit data map(delete: a_act, a_melt, a_area)
      call check(error, dev%poison > 0 .and. .not. ieee_is_finite(real(efp_to_real(dev), wp)), &
                 "a NaN melt in an active owned cell must surface as NaN, not a finite number")
      if (allocated(error)) return

      ! The configure-time open area is the same owned-cell EFP, wet and uncovered only.
      a_melt = 0.0_wp
      ref%v = 0
      ref%poison = 0
      do j = NG + 1, NY - NG
         do i = NG + 1, NX - NG
            if (a_wet(i, j) > 0.5_wp .and. a_cov(i, j) < 0.5_wp) &
               ref = efp_plus(ref, efp_from_real(real(a_area(i, j), real64)))
         end do
      end do
      dev = cavity_open_area_efp(NX, NY, NG, a_wet, a_cov, a_area)
      call check(error, all(dev%v == ref%v) .and. dev%poison == 0 .and. &
                 real(efp_to_real(dev), wp) > 0.0_wp, "open area EFP over owned wet uncovered cells")
   end subroutine test_melt_volume_efp

   subroutine test_thin_owned_only(error)
      !! The thin-withdrawal tally of BOTH sinks counts OWNED columns only
      !! (the abort verdict is summed over ranks, so a ghost image of a
      !! neighbour's thin column must not be counted twice): a starved
      !! column in the ghost ring is skipped when `nghost` is given and
      !! counted when it is not.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: N = 5, NG = 1
      real(wp) :: a_h(N, N, 1), a_melt(N, N), a_sfar(N, N), a_tb(N, N), a_act(N, N)
      real(wp) :: a_s(N, N, 1), a_t(N, N, 1), a_sb(N, N, 1), a_hb(N, N, 1)
      real(wp) :: a_wet(N, N), a_cov(N, N), a_sc(N, N)
      integer :: a_ktop(N, N), n_own, n_all, n_c_own, n_c_all

      a_h = 10.0_wp
      a_s = 340.0_wp
      a_t = -10.0_wp
      a_sb = 0.0_wp
      a_hb = 0.0_wp
      a_sfar = S0
      a_tb = TB
      a_ktop = 1
      a_act = 1.0_wp
      a_melt = 0.0_wp
      a_melt(1, 1) = -1.0e5_wp
      a_melt(3, 3) = -1.0e5_wp
      a_wet = 1.0_wp
      a_cov = 0.0_wp
      !$omp target enter data map(to: a_h, a_melt, a_sfar, a_tb, a_act, a_s, a_t, a_sb, a_hb, a_ktop)
      call cavity_mass_apply_impl(N, N, 1, DTC/RHO0, DTC/RHO0, 0.0_wp, a_act, a_melt, a_sfar, a_tb, &
                                  a_h, a_s, a_t, a_sb, a_hb, a_ktop, n_own, NG)
      ! Reset the thickness on host AND device (the first call overwrote the
      ! device copy) so both calls see the same starved columns.
      a_h = 10.0_wp
      !$omp target update to(a_h)
      call cavity_mass_apply_impl(N, N, 1, DTC/RHO0, DTC/RHO0, 0.0_wp, a_act, a_melt, a_sfar, a_tb, &
                                  a_h, a_s, a_t, a_sb, a_hb, a_ktop, n_all)
      !$omp target exit data map(delete: a_h, a_melt, a_sfar, a_tb, a_act, a_s, a_t, a_sb, a_hb, a_ktop)
      call check(error, n_own == 1 .and. n_all == 2, "mass source: ghost column skipped with nghost")
      if (allocated(error)) return

      ! The compensation sink: dw deeper than the layer clamps every open column.
      a_h = 10.0_wp
      a_sc = 1.0_wp
      a_s = 340.0_wp
      a_t = -10.0_wp
      a_sb = 0.0_wp
      a_hb = 0.0_wp
      a_wet = 1.0_wp
      !$omp target enter data map(to: a_h, a_s, a_t, a_sb, a_hb, a_wet, a_cov, a_sc)
      call cavity_comp_apply_impl(N, N, 1, 20.0_wp, a_wet, a_cov, a_h, a_s, a_t, a_sb, a_hb, a_sc, &
                                  n_c_own, NG)
      a_h = 10.0_wp
      !$omp target update to(a_h)
      call cavity_comp_apply_impl(N, N, 1, 20.0_wp, a_wet, a_cov, a_h, a_s, a_t, a_sb, a_hb, a_sc, &
                                  n_c_all)
      !$omp target exit data map(delete: a_h, a_s, a_t, a_sb, a_hb, a_wet, a_cov, a_sc)
      call check(error, n_c_own == (N - 2*NG)**2 .and. n_c_all == N*N, &
                 "compensation sink: ghost columns skipped with nghost")
   end subroutine test_thin_owned_only

   subroutine test_grid_efp_identity(error)
      !! `grid_allreduce_efp_list` returns its input unchanged on an untiled
      !! grid (the replicated serial reference must not sum N copies).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: g
      type(efp_t) :: loc(2), glob(2)
      loc(1) = efp_from_real(1.2345678901234e7_real64)
      loc(2) = efp_from_real(-3.0e-3_real64)
      call grid_allreduce_efp_list(g, loc, glob, 2)
      call check(error,.not. grid_is_tiled(g) .and. all(glob(1)%v == loc(1)%v) .and. &
                 all(glob(2)%v == loc(2)%v) .and. glob(1)%poison == 0, &
                 "untiled grid: identity")
   end subroutine test_grid_efp_identity

   subroutine test_comp_withdrawal(error)
      !! The uniform sink's arithmetic, and its no-open-ocean fallback —
      !! a fully ice-covered domain has nowhere to put the volume, and
      !! the honest answer is to leave it in (and let the mass budget
      !! report the growth) rather than divide by zero.
      type(error_type), allocatable, intent(out) :: error
      call check(error, abs(cavity_comp_withdrawal(1000.0_wp, 250.0_wp) - 4.0_wp) <= &
                 1.0e-14_wp, "dw = volume/open area")
      if (allocated(error)) return
      call check(error, cavity_comp_withdrawal(1000.0_wp, 0.0_wp) == 0.0_wp, &
                 "no open ocean ⇒ no withdrawal, no division by zero")
   end subroutine test_comp_withdrawal

   subroutine test_comp_concentrations(error)
      !! The sink removes VOLUME carrying each cell's own `T` and `S`, so
      !! no concentration anywhere changes — including every passive
      !! tracer, which is why `comp_scale` is published rather than the
      !! thickness change.  A covered cell is left completely alone.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 4, NY = 3
      real(wp) :: wet(NX, NY), cover(NX, NY), scale(NX, NY)
      real(wp) :: hl(NX, NY, 1), sc(NX, NY, 1), tc(NX, NY, 1), cc(NX, NY, 1)
      real(wp) :: sb(NX, NY, 1), hb(NX, NY, 1)
      real(wp) :: dw, s_before, t_before, c_before
      integer :: i, j, n_thin

      wet = 1.0_wp
      cover = 0.0_wp
      cover(1, :) = 1.0_wp          ! one covered column: untouched
      wet(NX, :) = 0.0_wp           ! one land column: untouched
      do j = 1, NY
         do i = 1, NX
            hl(i, j, 1) = 50.0_wp + real(i, wp)
            sc(i, j, 1) = S0
            tc(i, j, 1) = T0
            cc(i, j, 1) = 7.0_wp
         end do
      end do
      sb = 0.0_wp
      hb = 0.0_wp
      dw = 0.25_wp
      s_before = sc(2, 2, 1)
      t_before = tc(2, 2, 1)
      c_before = cc(2, 2, 1)

      !$omp target enter data map(to: wet, cover, scale, hl, sc, tc, cc, sb, hb)
      !$omp target update to(wet, cover, hl, sc, tc, cc, sb, hb)
      call cavity_comp_apply_impl(NX, NY, 1, dw, wet, cover, hl, sc, tc, sb, hb, &
                                  scale, n_thin)
      !$omp target update from(hl, sc, tc, cc, sb, hb, scale)
      !$omp target exit data map(delete: wet, cover, scale, hl, sc, tc, cc, sb, hb)

      call check(error, n_thin == 0, "no clamping on a 50 m top layer")
      if (allocated(error)) return
      call check(error, abs(hl(2, 2, 1) - (52.0_wp - dw)) <= 1.0e-12_wp, &
                 "an open-ocean column loses exactly dw")
      if (allocated(error)) return
      call check(error, abs(sc(2, 2, 1) - s_before) <= 1.0e-12_wp*S0, &
                 "its salinity is unchanged")
      if (allocated(error)) return
      call check(error, abs(tc(2, 2, 1) - t_before) <= 1.0e-12_wp*abs(T0), &
                 "its temperature is unchanged")
      if (allocated(error)) return
      call check(error, abs(cc(2, 2, 1) - c_before) <= 1.0e-12_wp*c_before, &
                 "and so is every passive tracer's concentration")
      if (allocated(error)) return
      call check(error, abs(sb(2, 2, 1) + dw*S0) <= 1.0e-9_wp, &
                 "the salt the parcel carried out is TRACKED, not lost")
      if (allocated(error)) return
      call check(error, hl(1, 2, 1) == 51.0_wp .and. scale(1, 2) == 1.0_wp, &
                 "an ICE-COVERED column is left alone, scale exactly 1")
      if (allocated(error)) return
      call check(error, hl(NX, 2, 1) == 50.0_wp + real(NX, wp) .and. &
                 scale(NX, 2) == 1.0_wp, "and so is a LAND column")
   end subroutine test_comp_concentrations

   pure subroutine seed(h, sc, tc, psc, sb, hb)
      !! The single-column initial state, in one place so the paired
      !! virtual/mass gates cannot start from different numbers.
      !! `sc`, `tc`, `psc` are CONCENTRATIONS.
      real(wp), intent(out) :: h, sc, tc, psc, sb, hb
      h = H0
      sc = S0
      tc = T0
      psc = S0
      sb = 0.0_wp
      hb = 0.0_wp
   end subroutine seed

   ! ======================================================================
   ! Inputs for the 3-D gates
   ! ======================================================================

   function melt_nml(freshwater, compensation, extra, ctsa, t_uniform) result(nml)
      !! A partly grounded sloping cavity over a `MELT_BED` basin — the
      !! same geometry `test_ocean_cavity_grounded_budget` uses for its
      !! melt gate, because it is the one that carries BOTH grounded
      !! columns and covered wet ones, and the melt source only exists on
      !! the latter.  No wind, no restoring, walls all round: the only
      !! things that may move a total are the ones the budget names.
      character(len=*), intent(in) :: freshwater
         !! `[ocean.cavity_melt] freshwater`; empty ⇒ the key is
         !! omitted entirely (the default path).
      character(len=*), intent(in) :: compensation
         !! `volume_compensation`; empty ⇒ omitted.
      character(len=*), intent(in) :: extra
         !! Extra input groups appended verbatim (the refusal cases).
      logical, intent(in), optional :: ctsa
         !! `.true.` => OM3's EOS block: `roquet_rho`, `cons_abs`, `teos_poly`. Potential density
         !! in the PGF: the constant-density ice load does not balance a compressible column, and
         !! that shock has nothing to do with the melt budget.
      real(wp), intent(in), optional :: t_uniform
         !! One temperature (degC, model convention) for the whole column in place of the default
         !! 1 to 3 degC profile.
      character(len=:), allocatable :: nml
      character(len=32) :: bed_s, dx_s, nx_s, ny_s, tb_s, ts_s
      character(len=:), allocatable :: melt_keys, eos_keys, pgf_keys

      pgf_keys = ""
      eos_keys = 'eos = "linear"'//new_line("a")// &
                 'tfreeze_set = "isomip"'//new_line("a")
      if (present(ctsa)) then
         if (ctsa) then
            eos_keys = 'eos = "roquet_rho"'//new_line("a")// &
                       'ts_convention = "cons_abs"'//new_line("a")// &
                       'tfreeze_form = "teos_poly"'//new_line("a")
            pgf_keys = "insitu_density = false"//new_line("a")
         end if
      end if

      tb_s = "1.0"
      ts_s = "3.0"
      if (present(t_uniform)) then
         write (tb_s, '(F12.2)') t_uniform
         ts_s = tb_s
      end if
      write (bed_s, '(F12.2)') MELT_BED
      write (dx_s, '(F12.2)') DXC
      write (nx_s, '(I0)') NXC
      write (ny_s, '(I0)') NYC

      melt_keys = ""
      if (len_trim(freshwater) > 0) then
         melt_keys = melt_keys//'freshwater = "'//trim(freshwater)//'"'//new_line("a")
      end if
      if (len_trim(compensation) > 0) then
         melt_keys = melt_keys//'volume_compensation = "'//trim(compensation)//'"'//new_line("a")
      end if

      nml = "[sim]"//new_line("a")// &
            'sim_type = "ocean"'//new_line("a")// &
            "[grid]"//new_line("a")// &
            "nx = "//trim(adjustl(nx_s))//new_line("a")// &
            "ny = "//trim(adjustl(ny_s))//new_line("a")// &
            "nghost = 2"//new_line("a")// &
            "dx = "//trim(adjustl(dx_s))//new_line("a")// &
            "dy = "//trim(adjustl(dx_s))//new_line("a")// &
            "[nonhydrostatic]"//new_line("a")// &
            "nz_layers = 4"//new_line("a")// &
            "[time]"//new_line("a")// &
            "t_end = 1.0e9"//new_line("a")// &
            "dt_fixed = 300.0"//new_line("a")// &
            "[physics]"//new_line("a")// &
            "coriolis_f = -1.409e-4"//new_line("a")// &
            "wind_stress_x = 0.0"//new_line("a")// &
            "wind_stress_y = 0.0"//new_line("a")// &
            "[ocean.topo]"//new_line("a")// &
            'topo_config = "flat"'//new_line("a")// &
            "max_depth = "//trim(adjustl(bed_s))//new_line("a")// &
            'wind_config = "constant"'//new_line("a")// &
            "taux_magnitude = 0.0"//new_line("a")// &
            "[tracer]"//new_line("a")// &
            "initial_salinity = 34.5"//new_line("a")// &
            "T_init_bottom = "//trim(adjustl(tb_s))//new_line("a")// &
            "T_init_surface = "//trim(adjustl(ts_s))//new_line("a")// &
            "[ocean.pgf]"//new_line("a")// &
            'form = "fv_mom6"'//new_line("a")// &
            "p_top_in_bc = true"//new_line("a")// &
            pgf_keys// &
            "[ocean.eos]"//new_line("a")// &
            eos_keys// &
            "[vcoord]"//new_line("a")// &
            'vcoord_type = "sigma"'//new_line("a")// &
            "[ocean.bc]"//new_line("a")// &
            'west = "wall"'//new_line("a")// &
            'east = "wall"'//new_line("a")// &
            'south = "wall"'//new_line("a")// &
            'north = "wall"'//new_line("a")// &
            ! `auto_n_inner`, not a pinned count: the open ocean east of
            ! the calving taper carries the FULL 800 m bed, so the
            ! gravity-wave CFL there is ~13 substeps and a hand-pinned 12
            ! silently runs the barotropic loop unstable.
            "[ocean.bt]"//new_line("a")// &
            'split_scheme = "pred_corr"'//new_line("a")// &
            "auto_n_inner = true"//new_line("a")// &
            ! A draft of 750 m at the west wall thinning at 1e-2 m/m:
            ! the western five columns GROUND (their water column falls
            ! below `h_min_cavity`) and become land, the middle of the
            ! domain is covered ocean where the melt kernel delivers, and
            ! the formula clips at zero near x = 75 km so the last
            ! columns are genuinely OPEN ocean.  20 m of ice base per
            ! 2 km cell, the same order as the neighbouring
            ! grounded-budget gate's slope -- a steeper lid is a
            ! barotropic shock, not a cavity.
            "[ocean.cavity_dyn]"//new_line("a")// &
            "enable = true"//new_line("a")// &
            'draft_config = "linear"'//new_line("a")// &
            "draft_depth = 750.0"//new_line("a")// &
            "draft_slope = -1.0e-2"//new_line("a")// &
            "draft_x0 = 0.0"//new_line("a")// &
            "h_min_cavity = 150.0"//new_line("a")// &
            "[ocean.forcing]"//new_line("a")// &
            "enable_components = true"//new_line("a")// &
            "[ocean.cavity_melt]"//new_line("a")// &
            "enable = true"//new_line("a")// &
            'exchange_law = "const_gamma"'//new_line("a")// &
            "gamma_t = 2.2e-2"//new_line("a")// &
            "gamma_s = -1.0"//new_line("a")// &
            "cdrag_top = 2.5e-3"//new_line("a")// &
            'ice_conduction = "insulating"'//new_line("a")// &
            "s_ice = 0.0"//new_line("a")// &
            "far_field_depth = 10.0"//new_line("a")// &
            melt_keys//new_line("a")// &
            "[ocean.tdrag]"//new_line("a")// &
            "enable = true"//new_line("a")// &
            'form = "quadratic"'//new_line("a")// &
            "cd = 2.5e-3"//new_line("a")// &
            "[ocean.hvisc]"//new_line("a")// &
            "nu_h = 100.0"//new_line("a")// &
            "[ocean.diag]"//new_line("a")// &
            "enabled = false"//new_line("a")// &
            "[output]"//new_line("a")// &
            "output_to_file = false"//new_line("a")// &
            extra//new_line("a")
   end function melt_nml

   ! ======================================================================
   ! Engine driving + budget bookkeeping (the console's own terms)
   ! ======================================================================

   subroutine ensure_comm()
      !! Bring the MPI comm env up once per process.  Every engine case
      !! below reaches the communicator — `engine_setup` builds the decomp
      !! and the budget reducers in `totals` are collectives — so on an
      !! `RDB_ENABLE_MPI=ON` build the first of them hits `MPI_Comm_f2c`
      !! before `MPI_INIT` and OpenMPI aborts the process (CI: SEGFAULT).
      !! No-op-equivalent on the single-rank backend.  Finalised by the
      !! shared per-test main, so there is no teardown here.  Same pattern
      !! as `test_ocean_console_stats_efp` / `test_driver_ocean`.
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine ensure_comm

   subroutine start_engine(nml, engine, cfg, ok)
      character(len=*), intent(in) :: nml
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      logical, intent(out) :: ok
      integer :: ierr
      ok = .false.
      call ensure_comm()
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= 0) return
      call validate_config(cfg, ierr)
      if (ierr /= 0) return
      call engine_setup(engine, cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(engine, cfg)
      ok = .true.
   end subroutine start_engine

   subroutine advance(engine, cfg, t, ierr)
      !! One outer step in `driver_run_ocean`'s MANDATED ORDER.  The melt
      !! package writes its owned components inside `engine_step_finalize`,
      !! so a gate that skipped it would never see a source at all.
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(in) :: cfg
      real(wp), intent(in) :: t
      integer, intent(out) :: ierr
      call engine_step(engine, DT, t, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_step_finalize(engine, DT, t, ierr=ierr)
   end subroutine advance

   subroutine totals(engine, total_mass, total_salt, total_heat, &
                     src_salt, src_heat, out_salt, out_heat, mass_out, mass_src)
      !! Exactly what `ocean_console_stats_report` forms, through the
      !! PRODUCTION reducers and the production `ocean_budget_*` helpers.
      type(ocean_engine_t), intent(inout) :: engine
      real(wp), intent(out) :: total_mass, total_salt, total_heat
      real(wp), intent(out) :: src_salt, src_heat, out_salt, out_heat
      real(wp), intent(out) :: mass_out, mass_src
      real(wp) :: total_h, bud_w

      associate (ms => engine%state%multilayer, mt => engine%state%metrics, &
                 ng => engine%grid%nghost)
         bud_w = ocean_budget_stage_weight(engine%state%dyn%split_scheme == &
                                           SPLIT_SCHEME_PRED_CORR)
         total_h = compute_total_h(ms%h_layer, mt%areaT, ng)
         total_mass = total_h*RHO_WATER
         total_salt = compute_total_tracer(ms%tracers(ms%idx_salinity)%c, ms%h_layer, &
                                           mt%areaT, ng)*RHO_WATER
         total_heat = compute_total_tracer(ms%tracers(ms%idx_temperature)%c, ms%h_layer, &
                                           mt%areaT, ng)*RHO_WATER
         src_salt = ocean_budget_src( &
                    ocean_salt_src_sum( &
                    compute_total_content(ms%salt_budget_surface, mt%areaT, ng), &
                    compute_total_content(ms%salt_budget_sponge, mt%areaT, ng)), &
                    stage_weight=bud_w)
         out_salt = ocean_budget_out( &
                    compute_total_content(ms%salt_budget_horiz_adv, mt%areaT, ng), &
                    compute_total_content(ms%salt_budget_hdiff, mt%areaT, ng), &
                    stage_weight=bud_w)
         src_heat = ocean_budget_src( &
                    ocean_heat_src_sum( &
                    compute_total_content(ms%heat_budget_surface, mt%areaT, ng), &
                    compute_total_content(ms%heat_budget_geothermal, mt%areaT, ng), &
                    compute_total_content(ms%heat_budget_sponge, mt%areaT, ng)), &
                    stage_weight=bud_w)
         out_heat = ocean_budget_out( &
                    compute_total_content(ms%heat_budget_horiz_adv, mt%areaT, ng), &
                    compute_total_content(ms%heat_budget_hdiff, mt%areaT, ng), &
                    stage_weight=bud_w)
         mass_out = ms%mass_out
         mass_src = ms%mass_src
      end associate
   end subroutine totals

   pure function residual(total, ref, out_term, src_term) result(rel)
      !! `rdb_console_stats::emit_drift_line`'s residual, relative — what
      !! the `Error` column prints.
      real(wp), intent(in) :: total, ref, out_term, src_term
      real(wp) :: rel
      if (abs(ref) > 1.0e-30_wp) then
         rel = ((total - ref) + out_term - src_term)/ref
      else
         rel = 0.0_wp
      end if
   end function residual

   ! ======================================================================
   ! The 3-D gates
   ! ======================================================================

   subroutine budget_run(error, nml, label, expect_growth, refreezes)
      !! Step the cavity for `N_STEPS` and assert the three RELATIVE
      !! residuals at EVERY step, step 0 included — and that the mass
      !! total moved the way the configuration says it should.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: nml
      character(len=*), intent(in) :: label
      logical, intent(in) :: expect_growth
         !! `.true.` ⇒ uncompensated: the domain must GAIN mass, and by
         !! exactly the integrated melt volume.  `.false.` ⇒ compensated:
         !! the domain mass must stay put to round-off.
      logical, intent(in), optional :: refreezes
         !! `.true.` ⇒ the ice base takes water up at every step, so with `expect_growth` the
         !! domain must LOSE exactly the integrated volume.

      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      logical :: ok
      integer :: n, ierr
      real(wp) :: t, m0, s0_, h0_
      real(wp) :: mt_, st_, ht_, src_s, src_h, out_s, out_h, m_out, m_src
      real(wp) :: r_m, r_s, r_h, worst_m, worst_s, worst_h, vol_acc, sgn

      sgn = 1.0_wp
      if (present(refreezes)) then
         if (refreezes) sgn = -1.0_wp
      end if

      call start_engine(nml, engine, cfg, ok)
      call check(error, ok, label//": engine starts")
      if (allocated(error)) return

      gate: block
         call totals(engine, m0, s0_, h0_, src_s, src_h, out_s, out_h, m_out, m_src)
         call check(error, ieee_is_finite(m0) .and. abs(m0) > 0.0_wp, &
                    label//": step-0 mass total is finite and non-zero")
         if (allocated(error)) exit gate
         call check(error, m_src == 0.0_wp, label//": no source before any step")
         if (allocated(error)) exit gate

         worst_m = 0.0_wp
         worst_s = 0.0_wp
         worst_h = 0.0_wp
         vol_acc = 0.0_wp
         t = 0.0_wp
         do n = 1, N_STEPS
            call advance(engine, cfg, t, ierr)
            call check(error, ierr == OCEAN_STATUS_OK, label//": step succeeds")
            if (allocated(error)) exit gate
            t = t + DT
            ! The melt volume the slot reports for THIS thermo step.
            ! Accumulated here so the gate can compare the tracked source
            ! against `sum(m*area*dt)/rho_0` independently of the
            ! accumulator that produced it.
            vol_acc = vol_acc + engine%state%cavity_flux%melt_volume_step
            ! The mass step uses the melt solved at the end of the step before, so step 1 has none.
            call check(error, merge(engine%state%cavity_flux%melt_volume_step == 0.0_wp, &
                                    sgn*engine%state%cavity_flux%melt_volume_step > 0.0_wp, n == 1), &
                       label//": the ice base melts (or refreezes) at every step after the first")
            if (allocated(error)) exit gate

            call totals(engine, mt_, st_, ht_, src_s, src_h, out_s, out_h, m_out, m_src)
            r_m = residual(mt_, m0, m_out, m_src)
            r_s = residual(st_, s0_, out_s, src_s)
            r_h = residual(ht_, h0_, out_h, src_h)
            worst_m = max(worst_m, abs(r_m))
            worst_s = max(worst_s, abs(r_s))
            worst_h = max(worst_h, abs(r_h))
            call check(error, abs(r_m) <= BUDGET_TOL, label//": mass residual")
            if (allocated(error)) exit gate
            call check(error, abs(r_s) <= BUDGET_TOL, label//": salt residual")
            if (allocated(error)) exit gate
            call check(error, abs(r_h) <= BUDGET_TOL, label//": heat residual")
            if (allocated(error)) exit gate
         end do

         call check(error, sgn*vol_acc > 0.0_wp, &
                    label//": the cavity actually melted (a closed budget with a "// &
                    "zero source proves nothing)")
         if (allocated(error)) exit gate

         if (expect_growth) then
            ! The tracked source IS the integrated melt volume scaled to
            ! the console's own mass measure.
            call check(error, abs(m_src - RHO_WATER*vol_acc) <= &
                       1.0e-12_wp*abs(m_src), &
                       label//": mass_src = RHO_WATER * sum(m*area*dt)/rho_0")
            if (allocated(error)) exit gate
            call check(error, sgn*(mt_ - m0) > 0.0_wp, &
                       label//": the domain GAINED mass (LOST it when refreezing)")
            if (allocated(error)) exit gate
            ! `mt_ - m0` is a difference of two ~1e13 kg totals, so its
            ! own cancellation floor is `eps*m0` — the bound is therefore
            ! relative to `m0`, the same denominator the console's Error
            ! column uses.  The source itself is many decades above that
            ! floor (asserted next), so this is not a vacuous bound.
            call check(error, abs((mt_ - m0) - m_src) <= BUDGET_TOL*abs(m0), &
                       label//": and changed by exactly the tracked source")
            if (allocated(error)) exit gate
            call check(error, sgn*m_src > 1.0e-9_wp*abs(m0), &
                       label//": the change is resolvable, not a round-off artefact")
         else
            call check(error, abs(m_src) <= 1.0e-9_wp*abs(m0), &
                       label//": source and sink cancel in the accumulator")
            if (allocated(error)) exit gate
            call check(error, abs(mt_ - m0) <= 1.0e-12_wp*abs(m0), &
                       label//": the domain mass is constant to round-off")
         end if
      end block gate

      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine budget_run

   subroutine test_budget_mass(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_run(error, melt_nml("mass", "", ""), "mass", .true.)
   end subroutine test_budget_mass

   subroutine test_budget_mass_ctsa(error)
      !! The mass gate with CT/SA tracers, from the TOML: proves the convention latch reaches the
      !! slot before its allocation and that the engine drives the converted solve on the device.
      type(error_type), allocatable, intent(out) :: error
      call budget_run(error, melt_nml("mass", "", "", ctsa=.true.), "mass, CT/SA", .true.)
   end subroutine test_budget_mass_ctsa

   subroutine test_budget_refreeze_ctsa(error)
      !! The same gate with CT = -2.4 degC everywhere: below the ISOMIP+ freezing point under
      !! every floating column (drafts shallower than 650 m), so the ice base only refreezes.
      type(error_type), allocatable, intent(out) :: error
      call budget_run(error, melt_nml("mass", "", "", ctsa=.true., t_uniform=-2.4_wp), &
                      "mass, CT/SA, refreezing", .true., refreezes=.true.)
   end subroutine test_budget_refreeze_ctsa

   subroutine test_budget_compensated(error)
      type(error_type), allocatable, intent(out) :: error
      call budget_run(error, melt_nml("mass", "uniform_open_ocean", ""), &
                      "mass+compensation", .false.)
   end subroutine test_budget_compensated

   subroutine test_default_bit_identical(error)
      !! The knob default must change NOTHING: an omitted `freshwater`
      !! and an explicit `freshwater='virtual'` must produce the same
      !! state, bit for bit, after five steps of the full solver.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t) :: e_a, e_b
      type(config_t) :: c_a, c_b
      logical :: ok_a, ok_b
      integer :: n, ierr
      real(wp) :: t
      real(wp), allocatable :: h_a(:, :, :), h_b(:, :, :)
      real(wp), allocatable :: s_a(:, :, :), s_b(:, :, :)

      call start_engine(melt_nml("", "", ""), e_a, c_a, ok_a)
      call start_engine(melt_nml("virtual", "", ""), e_b, c_b, ok_b)
      call check(error, ok_a .and. ok_b, "both engines start")
      if (allocated(error)) return

      gate: block
         t = 0.0_wp
         do n = 1, 5
            call advance(e_a, c_a, t, ierr)
            call check(error, ierr == OCEAN_STATUS_OK, "default run steps")
            if (allocated(error)) exit gate
            call advance(e_b, c_b, t, ierr)
            call check(error, ierr == OCEAN_STATUS_OK, "explicit-virtual run steps")
            if (allocated(error)) exit gate
            t = t + DT
         end do
         call pull_h_s(e_a, h_a, s_a)
         call pull_h_s(e_b, h_b, s_b)
         call check(error, all(h_a == h_b), "h_layer is bit-identical")
         if (allocated(error)) exit gate
         call check(error, all(s_a == s_b), "h*S is bit-identical")
         if (allocated(error)) exit gate
         call check(error, e_a%state%multilayer%mass_src == 0.0_wp, &
                    "and the virtual form tracks no mass source")
      end block gate

      call engine_exit_data(e_a)
      call engine_teardown(e_a)
      call engine_exit_data(e_b)
      call engine_teardown(e_b)
   end subroutine test_default_bit_identical

   subroutine test_b0_equivalence(error)
      !! `Q_salt` (in `B_0` as `beta*Q_salt/rho_0`), read by KPP and EPBL, must
      !! match under both forms. The virtual flux is still assembled under
      !! `"mass"` and removed from the tracer instead, for this reason.
      !!
      !! After ONE outer step the two runs have identical state wherever the mass
      !! kernel acts (melt is zero during step 1), so `Q_salt` must be bit-identical.
      !! It is also asserted nonzero, so the gate cannot pass when neither run
      !! assembled anything.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t) :: e_v, e_m
      type(config_t) :: c_v, c_m
      logical :: ok_v, ok_m
      integer :: ierr
      real(wp), allocatable :: qs_v(:, :), qs_m(:, :), sc_v(:, :), sc_m(:, :)

      call start_engine(melt_nml("virtual", "", ""), e_v, c_v, ok_v)
      call start_engine(melt_nml("mass", "", ""), e_m, c_m, ok_m)
      call check(error, ok_v .and. ok_m, "both engines start")
      if (allocated(error)) return

      gate: block
         call advance(e_v, c_v, 0.0_wp, ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "virtual run steps")
         if (allocated(error)) exit gate
         call advance(e_m, c_m, 0.0_wp, ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "mass run steps")
         if (allocated(error)) exit gate

         call pull_q_salt(e_v, qs_v, sc_v)
         call pull_q_salt(e_m, qs_m, sc_m)
         call check(error, maxval(abs(sc_v)) > 0.0_wp, &
                    "the virtual run assembled a non-zero salt_cavity")
         if (allocated(error)) exit gate
         call check(error, all(sc_v == sc_m), &
                    "salt_cavity — the meltwater buoyancy signal — is identical")
         if (allocated(error)) exit gate
         call check(error, all(qs_v == qs_m), &
                    "so the Q_salt KPP/EPBL build B_0 from is identical")
      end block gate

      call engine_exit_data(e_v)
      call engine_teardown(e_v)
      call engine_exit_data(e_m)
      call engine_teardown(e_m)
   end subroutine test_b0_equivalence

   subroutine pull_h_s(engine, h, hs)
      !! Host copies of `h_layer` and `h*S`.  COMPONENT arrays only, and
      !! the registry indirection is resolved through `associate` before
      !! the `update self` names it.
      type(ocean_engine_t), intent(inout) :: engine
      real(wp), allocatable, intent(out) :: h(:, :, :), hs(:, :, :)
      associate (ms => engine%state%multilayer)
         associate (hl => ms%h_layer, hsal => ms%tracers(ms%idx_salinity)%c)
            !$omp target update from(hl, hsal)
            allocate (h, source=hl)
            allocate (hs, source=hsal)
         end associate
      end associate
   end subroutine pull_h_s

   subroutine pull_q_salt(engine, q_salt, salt_cavity)
      !! Host copies of the assembled `Q_salt` and the cavity's own
      !! component.  COMPONENT arrays only.
      type(ocean_engine_t), intent(inout) :: engine
      real(wp), allocatable, intent(out) :: q_salt(:, :), salt_cavity(:, :)
      associate (sf => engine%state%surface_flux)
         associate (qs => sf%Q_salt, sc => sf%salt_cavity)
            !$omp target update from(qs, sc)
            allocate (q_salt, source=qs)
            allocate (salt_cavity, source=sc)
         end associate
      end associate
   end subroutine pull_q_salt

   ! ======================================================================
   ! Refusals
   ! ======================================================================

   subroutine test_refusals(error)
      !! Every envelope hole is refused BY NAME at configure, and each
      !! case is asserted to PARSE first — otherwise the test would pass
      !! on a malformed input rather than on the rule it names.
      type(error_type), allocatable, intent(out) :: error
      call expect_refused(error, melt_nml("mass", "", &
                                          "[ocean.wetdry]"//new_line("a")// &
                                          "enable = true"//new_line("a")), &
                          "mass x wet/dry")
      if (allocated(error)) return
      call expect_refused(error, melt_nml("mass", "", &
                                          "[ocean.vmix]"//new_line("a")// &
                                          "dt_tracer_advect_ratio = 2"//new_line("a")), "mass x windowed tracer advect")
      if (allocated(error)) return
      call expect_refused(error, melt_nml("virtual", "uniform_open_ocean", ""), &
                          "compensation without the mass form")
      if (allocated(error)) return
      call expect_accepted(error, melt_nml("mass", "uniform_open_ocean", ""), &
                           "mass + compensation")
   end subroutine test_refusals

   subroutine expect_refused(error, nml, label)
      type(error_type), allocatable, intent(inout) :: error
      character(len=*), intent(in) :: nml, label
      type(config_t) :: cfg
      integer :: ierr
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (allocated(error)) return
      call check(error, ierr == 0, label//": the input PARSES")
      if (allocated(error)) return
      call validate_config(cfg, ierr)
      call check(error, ierr /= 0, label//": and validate_config refuses it")
   end subroutine expect_refused

   subroutine expect_accepted(error, nml, label)
      type(error_type), allocatable, intent(inout) :: error
      character(len=*), intent(in) :: nml, label
      type(config_t) :: cfg
      integer :: ierr
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (allocated(error)) return
      call check(error, ierr == 0, label//": parses")
      if (allocated(error)) return
      call validate_config(cfg, ierr)
      call check(error, ierr == 0, label//": and is accepted")
   end subroutine expect_accepted

end module test_ocean_cavity_freshwater
