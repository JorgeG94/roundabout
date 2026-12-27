!! Split-explicit RK2 dynamics state + driver step.
module rdb_ocean_dyn
   !! Driver-level state + step routines for the outer (baroclinic) +
   !! inner (barotropic) split-explicit RK2 integrator of the ocean
   !! dynamical core.  Carries the substep ratio `n_inner`, the fast-mode
   !! time-averaging accumulators, and energy/CFL diagnostic slots.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: output_unit, int64, real64
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use rdb_barotropic_coupling, only: derive_bt_from_layers, &
                                      compute_h_face_upstream, &
                                      sum_slow_tendencies_into_F_slow, &
                                      add_top_drag_into_F_slow, &
                                      subtract_fast_cor_ref, &
                                      set_cor_ref_velocity, &
                                      face_depth_mean_u, face_depth_mean_v, &
                                      face_depth_mean_rem_u, face_depth_mean_rem_v, &
                                      apply_bt_correction, &
                                      snapshot_eta_PF, compute_pbce, &
                                      set_fast_forcing_eta_pf, pgf_free_surface_gravity, &
                                      compute_gtot_faces, compute_e_anom, &
                                      compute_bt_rem, reset_bt_rem, &
                                      compute_bt_rem_from_visc_rem, &
                                      compute_bt_rem_wave_drag, mask_bt_rem, &
                                      set_local_BT_cont_types
   use rdb_barotropic_state, only: barotropic_state_t
   use rdb_barotropic_substep, only: barotropic_substep_nonlinear_interior, barotropic_rigid_ice_set_mass
   use rdb_barotropic_workstate, only: barotropic_workstate_t, &
                                       barotropic_workstate_enter_data_impl, &
                                       barotropic_workstate_exit_data_impl
   use rdb_constants, only: wp, RHO_WATER, H_VANISHED, H_DIV_EPS, GRAVITY
   use rdb_continuity, only: continuity_t, &
                             continuity_compute_fluxes_barotropic, &
                             continuity_apply_fluxes_barotropic, &
                             continuity_tracer_step_split, &
                             continuity_gm_apply, &
                             continuity_tracer_drain, &
                             TR_MODE_ADVECT, TR_MODE_ACCUMULATE, TR_MODE_NONE, TR_MODE_PROVISIONAL
   use rdb_coriolis_adv, only: coriolis_adv_t, &
                               coriolis_adv_compute_tendencies_barotropic, &
                               coriolis_adv_apply_tendencies_barotropic, &
                               coriolis_adv_compute_tendencies, &
                               coriolis_adv_apply_tendencies
   use rdb_efp, only: efp_carry, EFP_DIGITS, efp_decompose_impl
   use rdb_eos, only: eos_t
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_bbl_mixing, only: bbl_mixing_set_tke, bbl_mixing_compute, &
                                   bbl_mixing_merge_into_kt
   use rdb_ocean_bottom_drag, only: ocean_bottom_drag_t, &
                                    ocean_bottom_drag_compute_tendencies, &
                                    ocean_bottom_drag_apply_tendencies, &
                                    ocean_channel_drag_compute_tendencies, &
                                    ocean_channel_drag_apply_tendencies
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, OBC_WALL, OBC_SPONGE, &
                                       ocean_bc_outer_face_tag
   use rdb_ocean_bt_budget_probe, only: print_bt_budget
   use rdb_ocean_bt_wide, only: bt_wide_t, bt_wide_substep
   use rdb_ocean_cavity_flux, only: ocean_cavity_flux_t, ocean_cavity_mass_step
   use rdb_ocean_chksum, only: chksum_probe_t, chksum_state, chksum_bt, chksum_hotface, &
                               rdb_debug_chksum, LOC_H, LOC_U, LOC_V
   use rdb_ocean_eos_compute, only: ocean_eos_compute
   use rdb_ocean_epbl, only: ocean_epbl_t, epbl_compute, epbl_merge_into_kv_kt, &
                             epbl_merge_max_shear, EPBL_COMBINE_MAX_SHEAR
   use rdb_ocean_fold_apply, only: ocean_fold_wrap_state, ocean_fold_wrap_centre_3d_state, &
                                   ocean_fold_wrap_time_means, ocean_fold_wrap_visc_rem
   use rdb_ocean_geothermal, only: ocean_geothermal_t, &
                                   ocean_geothermal_apply_tracers
   use rdb_ocean_ghost_poison, only: ocean_poison_ghost_bands
   use rdb_ocean_gm, only: ocean_gm_t, gm_compute_transports, gm_work_source
   use rdb_ocean_halo, only: ocean_halo_is_decomposed_x, ocean_halo_is_decomposed_y, &
                             ocean_halo_bt_group_2d, ocean_halo_packed_wide, ocean_halo_centre, &
                             ocean_halo_face_x, ocean_halo_face_y
   use rdb_ocean_halo_state, only: ocean_halo_exchange_ml_state
   use rdb_ocean_halo_tracers, only: ocean_halo_exchange_centre_tracers
   use rdb_ocean_hdiff_tracer, only: ocean_hdiff_tracer_t, &
                                     tracer_hdiff
   use rdb_ocean_horizontal_viscosity, only: ocean_horizontal_viscosity_t, &
                                             ocean_horizontal_viscosity_compute_tendencies, &
                                             ocean_horizontal_viscosity_apply_tendencies, &
                                             ocean_horizontal_viscosity_compute_ke_diss
   use rdb_ocean_ideal_age, only: ocean_ideal_age_apply, ocean_ideal_age_reset_surface, &
                                  ocean_ideal_age_young_val
   use rdb_ocean_isopycnal_slopes, only: ocean_slopes_t, ocean_slopes_compute
   use rdb_ocean_kappa_shear, only: ocean_kappa_shear_t, kappa_shear_compute, &
                                    kappa_shear_merge_into_kv_kt
   use rdb_ocean_ke_probe, only: ke_probe_t, ke_probe_sample, ke_probe_coradv_split
   use rdb_ocean_lateral_mix, only: ocean_lateral_mix_t, ocean_lateral_mix_compute
   use rdb_ocean_meke, only: ocean_meke_t, meke_step, meke_backscatter_apply
   use rdb_ocean_metrics, only: ocean_metrics_t, &
                                metrics_fill_cartesian, metrics_fill_spherical, &
                                metrics_finalize, metrics_fill_coriolis, &
                                GRID_CONFIG_CARTESIAN, GRID_CONFIG_SPHERICAL, &
                                CORIOLIS_SCHEME_BETA_PLANE
   use rdb_ocean_min_thickness, only: ocean_apply_conservative_min_thickness
   use rdb_ocean_mle, only: ocean_mle_t, mle_compute_transports
   use rdb_ocean_obc_baroclinic, only: ocean_obc_apply_baroclinic, &
                                       ocean_obc_fill_ghosts, &
                                       ocean_obc_refill_ghost_ssh, &
                                       ocean_obc_update_reservoirs, &
                                       ocean_obc_any_open_edge
   use rdb_ocean_p_surf, only: ocean_p_surf_t, p_surf_update_seam
   use rdb_ocean_periodic, only: ocean_periodic_wrap_state, &
                                 ocean_periodic_wrap_centre_2d, &
                                 ocean_periodic_wrap_centre_3d, &
                                 ocean_periodic_wrap_face_x_3d, &
                                 ocean_periodic_wrap_face_y_3d
   use rdb_ocean_porous, only: porous_update_face_areas, &
                               closed_faces_update_bt_widths
   use rdb_ocean_pressure_force, only: ocean_pressure_force_t, &
                                       ocean_pressure_force_compute, &
                                       ocean_pressure_force_apply
   use rdb_ocean_redi, only: ocean_redi_t, redi_calc_coeffs, redi_apply_flux
   use rdb_ocean_remap, only: ocean_apply_ale_remap_step, ocean_remap_face_tendencies, &
                              ocean_remap_scan_preconditions, &
                              OCEAN_REMAP_PRECOND_RTOL
   use rdb_ocean_sponge, only: ocean_sponge_apply, ocean_sponge_apply_tracers, &
                               ocean_sponge_apply_maps, ocean_sponge_t
   use rdb_ocean_sss_restore, only: ocean_sss_restore_apply
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t, &
                                     ocean_surface_flux_apply_tracers, &
                                     ocean_surface_flux_apply_sw_penetration, &
                                     ocean_surface_restore_apply_tracers
   use rdb_ocean_surface_flux_diag, only: surface_flux_diag_restore_probe
   use rdb_ocean_surface_fw_mass, only: ocean_surface_fw_mass_step, fw_mass_rederive_bt_eta
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t, &
                                       ocean_surface_stress_compute_tendencies, &
                                       ocean_surface_stress_apply_tendencies
   use rdb_ocean_tidal_mixing, only: ocean_tidal_mixing_t, tidal_mixing_compute, &
                                     tidal_mixing_merge_into_kt
   use rdb_ocean_tides, only: ocean_tides_t, tides_update_eta_eq, &
                              tides_update_eta_sal
   use rdb_ocean_top_drag, only: ocean_top_drag_t, &
                                 ocean_top_drag_compute_tendencies, &
                                 ocean_top_drag_apply_tendencies
   use rdb_ocean_varmix, only: ocean_varmix_t, varmix_compute
   use rdb_ocean_vcoord, only: ocean_vcoord_t, VCOORD_EULERIAN_Z, VCOORD_LAGRANGIAN
   use rdb_ocean_vdiff, only: ocean_vdiff_t, &
                              vdiff_apply_momentum, &
                              vdiff_apply_tracers, &
                              vdiff_set_viscous_bbl
   use rdb_ocean_vertical_advection, only: ocean_vertical_advection_t, &
                                           compute_w_from_continuity, &
                                           tracer_advect_vertical
   use rdb_ocean_vmix, only: ocean_vmix_t, vmix_compute_pp81, &
                             vmix_seed_interior_none, &
                             vmix_apply_kpp_overlay, vmix_add_kv_ml_invz2, &
                             vmix_apply_nonlocal_tendencies, vmix_assemble, &
                             vmix_apply_convection, vmix_split_kd_heat_salt, &
                             VMIX_INTERIOR_PP81, VMIX_INTERIOR_NONE
   use rdb_ocean_wave_speed, only: ocean_wave_speed_t, wavespeed_compute
   use rdb_profiler, only: profiler_start, profiler_stop
   use rdb_split_stage_table, only: split_stage_t, split_step_table_t, split_step_table, split_n_inner, &
                                    SPLIT_SCHEME_SSP_RK2, SPLIT_SCHEME_PRED_CORR, SPLIT_SCHEME_RK3, &
                                    SPLIT_SCHEME_AB3, ab3_weights
   use rdb_wombatlite, only: ocean_wombatlite_source, ocean_wombatlite_sink
   use rdb_wombatlite_types, only: ocean_wombatlite_t
   implicit none
   private

   public :: ocean_dyn_t
   public :: ocean_dyn_step_barotropic
   public :: ocean_dyn_step
   public :: ocean_dyn_step_split
   public :: ocean_porous_refresh
   public :: apply_velocity_truncation
   public :: ocean_dt_tracer_advect_ratios_ok
   public :: ocean_dyn_flush_tracer_window
   public :: isopycnal_vanish_tol
   public :: ocean_dyn_enable_bt_wide
   public :: ocean_dyn_alloc_scheme_arrays
   public :: accel_visc_rem_snapshot
   public :: accel_visc_rem_reweight

#ifdef RDB_ENABLE_TESTING
   public :: reset_vanished_layer_velocities
   public :: mask_layer_velocities
   public :: vmix_apply_in_stage
      !! PR-1: exposed test-only so `test_ocean_visc_rem` can pin the
      !! `dt_remnant` call-point dispatch directly (the pred_corr
      !! predictor's split remnant-only refresh vs. the historical fused
      !! path) without duplicating `run_stage_split`'s full state setup.
      !! No production module outside `rdb_ocean_dyn` calls it.
#endif

   ! ---- Baroclinic-stability diagnostic (debug-gated, default OFF) ----
   ! Probes in `run_stage_split` print max|c_S - bcdiag_S_ref|
   ! after each kernel call.  All probes early-return when disabled, so
   ! production paths are unaffected; tests set `bcdiag_enabled = .true.`.
   ! allow(C202)
   logical, public, save :: bcdiag_enabled = .false.
   ! allow(C202)
   real(wp), public, save :: bcdiag_S_ref = 35.0_wp
   ! allow(C202)
   integer, public, save :: bcdiag_step_limit = 2
      !! Probe only the first `bcdiag_step_limit` outer steps (keeps trace bounded).

   ! Outer time-scheme selector values, re-exported from the stage table.
   public :: SPLIT_SCHEME_SSP_RK2
   public :: SPLIT_SCHEME_PRED_CORR
   public :: SPLIT_SCHEME_RK3
   public :: SPLIT_SCHEME_AB3

   type :: ocean_dyn_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.  Prefer this to
         !! `allocated(...)` — tracks GPU device attachment too.
      integer :: split_scheme = SPLIT_SCHEME_PRED_CORR
         !! Outer time-scheme selector (see `rdb_split_stage_table`).  Must match
         !! the `[ocean.bt] split_scheme` default in `rdb_config.F90`: production
         !! takes it from the config in `ocean_setup` (`rdb_ocean_setup.F90`),
         !! but a bare `ocean_dyn_t` (unit tests) inherits this initialiser.
         !! The two have diverged before; change them in the same commit.
      real(wp) :: pc_be = 0.6_wp
         !! pred_corr predictor fraction (MOM6 `BE`, 0.6 in the control
         !! run): the predictor advances the provisional velocity to
         !! `dt_pred = pc_be·dt` (SPEC §2 P8); only the corrector takes
         !! the full step.  Unused under ssp_rk2.
      integer :: n_inner = 0
         !! Number of barotropic substeps per outer baroclinic step
         !! (0 = "auto, derived from CFL").
      integer :: outer_step_count = 0
         !! Outer (baroclinic) step counter.
      real(wp) :: dt_inner = 0.0_wp
         !! Inner barotropic substep length (s).
      real(wp) :: dt_outer = 0.0_wp
         !! Outer baroclinic timestep length (s).

      ! ---- Barotropic working state ----
      ! 2D barotropic-substep fields, time-mean accumulators, nonlinear
      ! scratch, and slow-tendency accumulators.  The substep kernels
      ! (`rdb_barotropic_substep`) + coupling kernels
      ! (`rdb_barotropic_coupling`) operate on `dyn%bt_work` directly.
      type(barotropic_workstate_t) :: bt_work

      ! ---- Diagnostic accumulators ----
      real(wp) :: ke_outer = 0.0_wp
         !! Total kinetic energy after the last outer step (diagnostic).
      real(wp) :: cfl_outer = 0.0_wp
         !! Realised outer CFL (diagnostic).
      real(wp) :: cfl_inner_max = 0.0_wp
         !! Max realised inner CFL within the last outer step.

      ! ---- Velocity-truncation clamp (MOM6 MAXVEL) ----
      real(wp) :: maxvel = 0.0_wp
         !! When > 0, face velocities are clipped to `[-maxvel, +maxvel]`
         !! after each outer step (safety net, not a fix).  0 = off.
      real(wp) :: cfl_trunc = 0.0_wp
         !! Advective-CFL truncation threshold (nondim).  When > 0, any
         !! face whose `|u|·dt/dx` exceeds it is clipped to
         !! `0.9·cfl_trunc·dx/dt` (sign preserved), then the `maxvel`
         !! cap is applied.  0 = off (bit-identical).
      integer :: ntrunc_step = 0
         !! Face components CFL-truncated in the most recent outer step
         !! (host-scalar reduction; reset each `apply_velocity_truncation`).
      integer :: ntrunc_total = 0
         !! Cumulative CFL-truncation count over the run (driver logs it).
      integer :: n_nanzero_step = 0
         !! Non-finite (NaN/Inf) face velocities zeroed by the truncation's
         !! NaN-catch in the most recent outer step.  MUST be 0 on a
         !! healthy run; any non-zero is a producer 0/0 upstream (loud —
         !! NaNs used to launder to ±maxvel silently, pdc 8c2fd674).
      integer(int64) :: n_nanzero_total = 0_int64
         !! Cumulative NaN-catch count over the run.
      integer :: bt_nonfin_step = 0
         !! Faces whose BT-correction Δ was non-finite this stage (fold
         !! write skipped; pdc 2d5338f9).  0 on a healthy run.

      ! ---- DT_THERM ratio (MOM6) ----
      integer :: dt_therm_ratio = 1
         !! Tracer/thermo step runs every `dt_therm_ratio` outer steps
         !! with effective dt = ratio · dt.  1 (default) = every step
         !! (bit-identical).  Applies only when `enable_thermodynamics`.
      integer :: n_deferred_thermo = 0
         !! Diagnostic: number of `apply_deferred_thermo` calls so far (not
         !! restarted).
      real(wp) :: deferred_thermo_clock = -1.0_wp
         !! Diagnostic: the tracer-window clock `t_dyn_rel_adv` (s) at the
         !! last deferred-thermo call.  0 = the window had just been drained.
      logical :: diabatic_first = .true.
         !! `[ocean.vmix] diabatic_first`.  `.false.` moves the thermo
         !! kernels and the ALE remap to the END of the thermo interval
         !! (see `is_thermo_step`); no effect at `dt_therm_ratio <= 1`.
      integer :: dt_tracer_advect_ratio = 1
         !! MOM6 DT_TRACER_ADVECT analogue.  Horizontal tracer advection
         !! fires every `dt_tracer_advect_ratio` outer steps over the
         !! accumulated face transports (`continuity_t%uhtr/vhtr`).
         !! 1 (default) ⇒ every-step path verbatim (bit-identical).
         !! Configure requires `dt_therm_ratio` to be an integer multiple
         !! so the ALE remap never fires mid-accumulation-window.

      ! ---- Debug probe ----
      logical :: debug_bt_budget = .false.
         !! When `.true.`, calls the BT-budget probe once per RK2 stage
         !! after the slow tendencies.  Heavy (D->H transfers + prints).
         !! Default `.false.`; driven by `ocean_debug_bt_budget` input.
      type(ke_probe_t) :: ke_probe
         !! Per-segment layer-KE attribution meter (`[ocean.debug]
         !! ke_attr`).  Default off ⇒ bit-identical; when on,
         !! serialises the async velocity-apply chain (device waits +
         !! one reduction per segment) — debug only.
      type(chksum_probe_t) :: chksum_probe
         !! MOM6-style per-phase field checksums + HOTFACE argmax rows
         !! (`[ocean.debug] chksum` + step window).  Default off ⇒
         !! bit-identical; when on, waits the device + reduces at each
         !! phase seam — the first-diverging-operator attribution probe.
      ! Barotropic part of the start-of-step state (surface height and
      ! depth-mean velocities), from which every `rk3` stage restarts its
      ! barotropic loop.  Allocated only for a `from_start` scheme
      ! (`ocean_dyn_alloc_scheme_arrays`).
      real(wp), allocatable :: bt_eta_start(:, :)
      real(wp), allocatable :: bt_ubt_start(:, :)
      real(wp), allocatable :: bt_vbt_start(:, :)
      ! Older time levels of `ab3`: Coriolis + advection tendency (m/s2) and
      ! barotropic Coriolis reference velocity (m/s), one step back (`1`) and
      ! two (`2`).  Prognostic: in the restart file, and remapped with the
      ! layers.  Allocated only for a scheme that extrapolates.
      real(wp), allocatable :: ab_cor_u1(:, :, :), ab_cor_u2(:, :, :)
      real(wp), allocatable :: ab_cor_v1(:, :, :), ab_cor_v2(:, :, :)
      real(wp), allocatable :: ab_ref_u1(:, :), ab_ref_u2(:, :)
      real(wp), allocatable :: ab_ref_v1(:, :), ab_ref_v2(:, :)
      real(wp) :: ab_n_old = 0.0_wp
         !! Older levels stored so far: 0, 1 or 2 (real for the restart
         !! file).  A checkpoint of another scheme has none, so `ab3` then
         !! starts with an Euler step again.
      logical :: accel_visc_rem = .false.
         !! MOM6 `MOM_dynamics_split_RK2` parity: attenuate the slow explicit
         !! accelerations by the per-layer viscous remnant, `u_new = u_entry +
         !! visc_rem*(u_applied - u_entry)`, after the CorAdv/PGF/hvisc/drag
         !! applies and before the BT correction.  Split path only (v1).
         !! `[ocean.vdiff] accel_visc_rem` is RETIRED (no MOM6 equivalent):
         !! fail-loud at configure.  Default off is bit-identical.
      real(wp), allocatable :: avr_u0(:, :, :)
      real(wp), allocatable :: avr_v0(:, :, :)
         !! accel_visc_rem stage-entry velocity snapshots.  Eagerly
         !! allocated at setup (`configure_ocean_bt`) and device-mapped in
         !! `ocean_dyn_enter_data_impl` — but ONLY when the `accel_visc_rem`
         !! knob is on (unallocated / zero-footprint on the default-off
         !! path); released in destroy/exit_data.

      ! ---- Ghost-band poison (debug) ----
      logical :: poison_ghosts = .false.
         !! When `.true.`, sentinel-NaN the exchange-covered ghost bands at
         !! each outer-step start (before any exchange or kernel).  Any kernel
         !! consuming an unexchanged ghost produces a loud NaN at that step.
         !! Default `.false.` = bit-identical (untaken branch per step).
         !! Driven by `[ocean.mpi] poison_ghosts` via `rdb_ocean_setup`.
         !! Requires the `bc` optional argument (edge topology); no-op when
         !! `bc` is absent.

      ! ---- Thermodynamic switch ----
      logical :: enable_thermodynamics = .true.
         !! Mirrors MOM6 `ENABLE_THERMODYNAMICS`.  When `.false.` the step
         !! skips EOS, tracer hdiff, tracer vertical advection/diffusion,
         !! KPP non-local transport, and surface tracer flux.  Tracers
         !! still advect horizontally but with `alpha_T = beta_S = 0` can't
         !! influence dynamics ⇒ adiabatic.  Wire via
         !! `[ocean.thermo] enable_thermodynamics`.

      ! ---- Phase-2/3 Lagrangian grounding-stability knobs ----
      real(wp) :: angstrom_h = 0.0_wp
         !! Phase-2/3 copy of `cfg%ocean%isopycnal%angstrom_h` (m).
         !! Used to compute `isopycnal_vanish_tol` for the reset and CFL
         !! gates; 0 ⇒ off ⇒ bit-identical.
      logical :: reset_vanished_u = .false.
         !! Phase 2: when `.true.` AND vcoord is VCOORD_LAGRANGIAN, call
         !! `reset_vanished_layer_velocities` after each
         !! `mask_layer_velocities` (per-stage + RK2-averaged site) to
         !! zero face velocities where BOTH adjacent cell-thicknesses are
         !! at or below `isopycnal_vanish_tol(angstrom_h)`.
      logical :: cfl_ignore_vanished = .false.
         !! Phase 3: when `.true.` AND vcoord is VCOORD_LAGRANGIAN, pass
         !! `vanish_tol` to `compute_max_cfl` and `apply_velocity_truncation`
         !! so vanished-layer face spikes are excluded from MaxCFL /
         !! panic and are zeroed (not CFL-clipped) by truncation.
      logical :: check_h_positive = .false.
         !! DEBUG copy of `cfg%ocean%isopycnal%check_h_positive`.  When
         !! `.true.`, `check_h_positive_or_die` runs after each `h_layer`-
         !! writing stage and aborts on the first negative thickness, naming
         !! the stage.  `.false.` ⇒ never called ⇒ bit-identical.
      ! ---- Wide-halo BT march-in (Phase 3c) ----
      integer :: bt_halo = 0
         !! Wide-halo march-in width (0 = per-substep v1, bit-identical).
         !! Set by `ocean_dyn_enable_bt_wide` after `init` and `enter_data`.
      type(bt_wide_t), allocatable :: bt_wide
         !! Wide shadow state; allocated only when `bt_halo > 0`.

      ! ---- Ideal-age tracer (PR-7) ----
      real(wp) :: ideal_age_young_val = 0.0_wp
         !! Surface-band age value (s), set by `configure_ocean_tracers`
         !! from `[ocean.tracers] ideal_age_young_val`.  0 (default) =
         !! today's hard-coded zero reset ⇒ bit-identical.
      real(wp) :: ideal_age_sfc_growth_rate = 0.0_wp
         !! Exponential growth rate of the surface value (1/s), set by
         !! `configure_ocean_tracers` from
         !! `[ocean.tracers] ideal_age_sfc_growth_rate`.  0 (default)
         !! ⇒ young_val constant ⇒ no `exp()` ⇒ bit-identical.
   contains
      procedure, non_overridable :: init => ocean_dyn_init
      procedure, non_overridable :: destroy => ocean_dyn_destroy
      procedure, non_overridable :: enter_data => ocean_dyn_enter_data
      procedure, non_overridable :: exit_data => ocean_dyn_exit_data
      procedure, non_overridable :: is_thermo_step => ocean_dyn_is_thermo_step
      procedure, non_overridable :: therm_dt => ocean_dyn_therm_dt
      procedure, non_overridable :: is_tracer_advect_step => ocean_dyn_is_tracer_advect_step
      procedure, non_overridable :: is_remap_step => ocean_dyn_is_remap_step
      procedure, non_overridable :: is_gm_refresh_step => ocean_dyn_is_gm_refresh_step
      procedure, non_overridable :: thermo_deferred => ocean_dyn_thermo_deferred
      procedure, non_overridable :: bytes => ocean_dyn_bytes
   end type ocean_dyn_t

contains

   subroutine ocean_porous_refresh(grid, metrics, ms)
      !! Recompute the porous-barrier layer-averaged open-area fractions from
      !! the current layer thicknesses.  No-op (placeholder arrays untouched)
      !! when `[ocean.porous] enable` is off.
      !!
      !! Once per outer step, before the RK2 stages, so the fractions are held
      !! fixed across both stages (as in MOM6 `porous_widths_layer`).
      !!
      !! Device-side: every array is already mapped; no allocation.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(inout) :: metrics
      type(multilayer_state_t), intent(in) :: ms

      if (metrics%use_porous) then
         call porous_update_face_areas(grid%nx_total, grid%ny_total, ms%nz_ml, &
                                       metrics%porous_eta_interp, &
                                       metrics%porous_mask_depth, &
                                       metrics%por_bed, ms%h_layer, &
                                       metrics%por_dmin_u, metrics%por_dmax_u, &
                                       metrics%por_davg_u, &
                                       metrics%por_dmin_v, metrics%por_dmax_v, &
                                       metrics%por_davg_v, &
                                       metrics%dy_cu, metrics%dx_cv, &
                                       metrics%por_face_area_u, &
                                       metrics%por_face_area_v, &
                                       metrics%dy_cu_bt, metrics%dx_cv_bt)
      end if

      ! z-level closed faces: refresh the BAROTROPIC widths from the LIVE
      ! `h` at the same (per-outer-step) cadence.  AFTER the porous write,
      ! which it SUPERSEDES rather than multiplies — the combined
      ! thickness-weighted fraction it computes already contains the
      ! porous one.  See `closed_faces_update_bt_widths`.
      if (metrics%use_closed_faces) then
         ! Two branches, one per porous state: with porous OFF the
         ! `por_face_area_*` arrays are the `(1,1,1)` placeholder and must
         ! NOT reach the callee's explicit-shape dummy (see its `use_por`
         ! docstring -- the GPU build aborts, the CPU builds do not).  The
         ! mask itself is the inert stand-in: right shape, already mapped,
         ! `intent(in)` at both dummies so the double association is legal.
         if (metrics%use_porous) then
            call closed_faces_update_bt_widths(grid%nx_total, grid%ny_total, ms%nz_ml, &
                                               .true., &
                                               metrics%dy_cu, metrics%dx_cv, &
                                               ms%h_layer, &
                                               metrics%por_face_area_u, &
                                               metrics%por_face_area_v, &
                                               metrics%open_u, metrics%open_v, &
                                               metrics%dy_cu_bt, metrics%dx_cv_bt)
         else
            call closed_faces_update_bt_widths(grid%nx_total, grid%ny_total, ms%nz_ml, &
                                               .false., &
                                               metrics%dy_cu, metrics%dx_cv, &
                                               ms%h_layer, &
                                               metrics%open_u, metrics%open_v, &
                                               metrics%open_u, metrics%open_v, &
                                               metrics%dy_cu_bt, metrics%dx_cv_bt)
         end if
      end if
   end subroutine ocean_porous_refresh

   subroutine ocean_dyn_init(this, grid, nz_ml)
      !! Initialise the barotropic working-state slot.  Pass `nz_ml`
      !! to also allocate the split-driver slow-tendency
      !! accumulators (`F_slow_u/v`, `F_bt_u/v`, `ubt_at_n/vbt_at_n`).
      !! Barotropic-substep unit tests can skip the optional argument since
      !! they don't exercise the split-driver coupling.
      class(ocean_dyn_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      if (present(nz_ml)) then
         call this%bt_work%init(grid, nz_ml=nz_ml)
      else
         call this%bt_work%init(grid)
      end if
      ! The cadence counter restarts with the run: a reused state object (a second engine on the same
      ! storage) must not inherit the parity of the last run's step count (a warm restart sets it after).
      this%outer_step_count = 0
      this%is_init = .true.
   end subroutine ocean_dyn_init

   pure function ocean_dyn_is_thermo_step(this) result(yes)
      !! True if the thermodynamic / tracer kernels fire on this outer step.
      !! `dt_therm_ratio <= 1` (default): every step.  `ratio >= 2`: every Nth
      !! step, aligned to `outer_step_count = 0` (`diabatic_first`, default),
      !! or with `diabatic_first = .false.` on the last step of each interval
      !! (steps `N, 2N, ...`).  The engine's ice/flux block reads the same
      !! counter post-increment, so fluxes for the interval-end step are
      !! prepared after step `N-1`.
      class(ocean_dyn_t), intent(in) :: this
      logical :: yes
      if (this%dt_therm_ratio <= 1) then
         yes = .true.
      else if (this%diabatic_first) then
         yes = (mod(this%outer_step_count, this%dt_therm_ratio) == 0)
      else
         yes = (mod(this%outer_step_count + 1, this%dt_therm_ratio) == 0)
      end if
   end function ocean_dyn_is_thermo_step

   pure function ocean_dyn_thermo_deferred(this) result(yes)
      !! `.true.` when the tracer-changing thermo applies (surface fluxes,
      !! shortwave, restoring, geothermal, ideal-age source, vertical tracer
      !! diffusion) leave the stage chain and run once per thermo interval in
      !! `apply_deferred_thermo`, AFTER the tracer-window drain and BEFORE
      !! the ALE remap: `diabatic_first = .false.` at `dt_therm_ratio > 1`.
      class(ocean_dyn_t), intent(in) :: this
      logical :: yes
      yes = (this%dt_therm_ratio > 1) .and. .not. this%diabatic_first
   end function ocean_dyn_thermo_deferred

   pure function ocean_dyn_is_gm_refresh_step(this) result(yes)
      !! `.true.` on the step where the thickness-diffusion coefficient
      !! chain (wave speed, isopycnal slopes, VarMix, MEKE) refreshes.  It
      !! equals `is_thermo_step()` except with `diabatic_first = .false.`
      !! and `dt_therm_ratio > 1`, where it keeps LEADING the interval
      !! (steps `1, N+1, ...`): thickness diffusion before the dynamics
      !! (OM3 `THICKNESSDIFFUSE_FIRST = True`).
      class(ocean_dyn_t), intent(in) :: this
      logical :: yes
      if (this%dt_therm_ratio <= 1 .or. this%diabatic_first) then
         yes = this%is_thermo_step()
      else
         yes = (mod(this%outer_step_count, this%dt_therm_ratio) == 0)
      end if
   end function ocean_dyn_is_gm_refresh_step

   pure function ocean_dyn_therm_dt(this, dt) result(dt_th)
      !! Effective `dt` for the thermo / tracer kernels.  When
      !! `dt_therm_ratio = 1` returns `dt` exactly; otherwise returns
      !! `ratio · dt`, since the kernels only fire every Nth step and
      !! must advance by that aggregate interval.
      class(ocean_dyn_t), intent(in) :: this
      real(wp), intent(in) :: dt
      real(wp) :: dt_th
      if (this%dt_therm_ratio <= 1) then
         dt_th = dt
      else
         dt_th = real(this%dt_therm_ratio, wp)*dt
      end if
   end function ocean_dyn_therm_dt

   pure function ocean_dyn_is_tracer_advect_step(this) result(yes)
      !! True when the windowed tracer-advect drain closes a window on this outer
      !! step.  Evaluated before the step's counter increment, so the drain fires
      !! on steps `ratio, 2*ratio, ...` and every window is `ratio` steps long.
      !! `ratio <= 1` never fires (the every-step bypass owns that case).
      !!
      !! Thermo steps (`count mod N == 0`) lead their interval; the drain and
      !! `is_remap_step` close it.  `mod(dt_therm_ratio, dt_tracer_advect_ratio)
      !! == 0` (config) makes every remap step a drain step.
      class(ocean_dyn_t), intent(in) :: this
      logical :: yes
      if (this%dt_tracer_advect_ratio <= 1) then
         yes = .false.
      else
         yes = (mod(this%outer_step_count + 1, this%dt_tracer_advect_ratio) == 0)
      end if
   end function ocean_dyn_is_tracer_advect_step

   pure function ocean_dyn_is_remap_step(this) result(yes)
      !! `.true.` when the end-of-step ALE remap fires.  (The ideal-age surface
      !! reset stays on `is_thermo_step`.)  Without windowed tracer advection
      !! this is `is_thermo_step()` exactly (bit-identical).  With
      !! `dt_tracer_advect_ratio > 1` it fires at the END of the thermo
      !! interval, on steps `N, 2N, ...`, right after the drain that closes
      !! the last window, so the remap never sees a half-spent window.
      class(ocean_dyn_t), intent(in) :: this
      logical :: yes
      if (this%dt_tracer_advect_ratio <= 1 .or. this%dt_therm_ratio <= 1 &
          .or. .not. this%diabatic_first) then
         ! (`diabatic_first = .false.`: thermo and remap close the interval
         ! together, so the remap IS the thermo step at every tracer ratio.)
         yes = this%is_thermo_step()
      else
         yes = (mod(this%outer_step_count + 1, this%dt_therm_ratio) == 0)
      end if
   end function ocean_dyn_is_remap_step

   pure function ocean_dt_tracer_advect_ratios_ok(dt_therm_ratio, &
                                                  dt_tracer_advect_ratio) result(ok)
      !! Configure-time validity of the (`dt_therm_ratio`,
      !! `dt_tracer_advect_ratio`) pair.  Both must be >= 1 and
      !! `dt_therm_ratio` must be an integer multiple of
      !! `dt_tracer_advect_ratio` so the ALE remap (which fires at the
      !! DT_THERM cadence) never lands inside an open tracer-flux
      !! accumulation window.  The setup layer (`configure_ocean_vmix`)
      !! calls this and `error stop`s with a descriptive message on
      !! `.false.`; exposed as a pure predicate so the validation logic
      !! is unit-testable without constructing a full ocean state.
      integer, intent(in) :: dt_therm_ratio
      integer, intent(in) :: dt_tracer_advect_ratio
      logical :: ok
      ok = .true.
      if (dt_tracer_advect_ratio < 1) ok = .false.
      if (dt_therm_ratio < 1) ok = .false.
      if (ok) then
         if (mod(dt_therm_ratio, dt_tracer_advect_ratio) /= 0) ok = .false.
      end if
   end function ocean_dt_tracer_advect_ratios_ok

   pure function drain_post_weight(dyn) result(w)
      !! Budget pre-multiplier for the windowed drain's post-average writes:
      !! the reciprocal of the console stage weight (2.0 ssp_rk2, 1.0
      !! pred_corr), so `ocean_budget_*` recovers the drain 1:1.
      class(ocean_dyn_t), intent(in) :: dyn
      real(wp) :: w
      type(split_step_table_t) :: table

      table = split_step_table(dyn%split_scheme, dyn%pc_be)
      w = 1.0_wp/table%budget_weight
   end function drain_post_weight

   subroutine ocean_dyn_flush_tracer_window(grid, metrics, dyn, ct, ms, bc)
      !! Mandatory end-of-segment flush of the windowed tracer-advect accumulators
      !! (spec §(c), MOM6's `n == n_max`).  Drains any OPEN window so no
      !! Lagrangian-advanced `h_layer` is paired with FROZEN `c` at an output
      !! write, a restart checkpoint or a segment end that is not a multiple of
      !! `dt_tracer_advect_ratio`.
      !!
      !! No-op at `dt_tracer_advect_ratio <= 1`.  Idempotent: a redundant flush
      !! over an empty window drains zero transport.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_dyn_t), intent(in) :: dyn
      type(continuity_t), intent(inout) :: ct
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_bc_state_t), intent(in), optional :: bc

      if (dyn%dt_tracer_advect_ratio <= 1) return
      if (ct%t_dyn_rel_adv <= 0.0_wp) return

      if (present(bc)) then
         call continuity_tracer_drain(grid, metrics, ct, ms, dyn%dt_tracer_advect_ratio, bc=bc, &
                                      post_weight=drain_post_weight(dyn))
      else
         call continuity_tracer_drain(grid, metrics, ct, ms, dyn%dt_tracer_advect_ratio, &
                                      post_weight=drain_post_weight(dyn))
      end if
   end subroutine ocean_dyn_flush_tracer_window

   pure function isopycnal_vanish_tol(angstrom_h, pd_floor) result(tol)
      !! Shared vanish tolerance for Phase-2/3 kernels: a layer is vanished when
      !! its thickness is at or below `max(angstrom_h, H_VANISHED)`.  A `pure`
      !! helper so Phase 2 (`reset_vanished_layer_velocities`) and Phase 3
      !! (`apply_velocity_truncation`, `compute_max_cfl`) cannot drift apart.
      !!
      !! `pd_floor` (PD continuity active, `angstrom_h > H_VANISHED`): PD holds
      !! floored layers at `h = angstrom_h`, which the plain tolerance would call
      !! LIVE, leaving phantom maxvel velocities the CFL clip cannot reach.  The
      !! tolerance is lifted to `angstrom_h + H_VANISHED`.  Absent or `.false.`
      !! is unchanged.
      real(wp), intent(in) :: angstrom_h
         !! Phase-1 floor (m); 0.0 when Phase 1 is off.
      logical, intent(in), optional :: pd_floor
         !! When .true. AND `angstrom_h > H_VANISHED`: lift the tolerance
         !! to `angstrom_h + H_VANISHED` (above the PD floor).
      real(wp) :: tol
      logical :: pd
      pd = .false.
      if (present(pd_floor)) pd = pd_floor
      if (pd .and. angstrom_h > H_VANISHED) then
         tol = angstrom_h + H_VANISHED
      else
         tol = max(angstrom_h, H_VANISHED)
      end if
   end function isopycnal_vanish_tol

   subroutine ocean_dyn_destroy(this)
      class(ocean_dyn_t), intent(inout) :: this
      this%is_init = .false.
      this%outer_step_count = 0
      call this%bt_work%destroy()
      if (allocated(this%bt_wide)) then
         call this%bt_wide%destroy()
         deallocate (this%bt_wide)
      end if
      if (allocated(this%avr_u0)) deallocate (this%avr_u0)
      if (allocated(this%avr_v0)) deallocate (this%avr_v0)
      if (allocated(this%bt_eta_start)) deallocate (this%bt_eta_start, this%bt_ubt_start, this%bt_vbt_start)
      if (allocated(this%ab_cor_u1)) then
         deallocate (this%ab_cor_u1, this%ab_cor_u2, this%ab_cor_v1, this%ab_cor_v2)
         deallocate (this%ab_ref_u1, this%ab_ref_u2, this%ab_ref_v1, this%ab_ref_v2)
      end if
      this%ab_n_old = 0.0_wp
   end subroutine ocean_dyn_destroy

   subroutine ocean_dyn_enter_data(this)
      class(ocean_dyn_t), intent(inout) :: this
      select type (this)
      type is (ocean_dyn_t)
         call ocean_dyn_enter_data_impl(this)
      end select
   end subroutine ocean_dyn_enter_data

   subroutine ocean_dyn_enter_data_impl(this)
      type(ocean_dyn_t), intent(inout) :: this
      call barotropic_workstate_enter_data_impl(this%bt_work)
      ! accel_visc_rem stage-entry snapshots: eagerly allocated at setup
      ! (host source=0) only when the knob is on, so `copyin` (not `create`)
      ! and gate on allocation — symmetric with the setup allocation and the
      ! exit_data delete.
      if (allocated(this%avr_u0)) then
         !$acc enter data copyin(this%avr_u0, this%avr_v0)
      end if
      if (allocated(this%bt_eta_start)) then
         !$acc enter data copyin(this%bt_eta_start, this%bt_ubt_start, this%bt_vbt_start)
      end if
      if (allocated(this%ab_cor_u1)) then
         !$acc enter data copyin(this%ab_cor_u1, this%ab_cor_u2, this%ab_cor_v1, this%ab_cor_v2)
         !$acc enter data copyin(this%ab_ref_u1, this%ab_ref_u2, this%ab_ref_v1, this%ab_ref_v2)
      end if
      ! bt_wide is attached by ocean_dyn_enable_bt_wide (AFTER enter_data
      ! for the rest of dyn); no attach here — see ocean_dyn_enable_bt_wide.
   end subroutine ocean_dyn_enter_data_impl

   subroutine ocean_dyn_exit_data(this)
      class(ocean_dyn_t), intent(inout) :: this
      select type (this)
      type is (ocean_dyn_t)
         call ocean_dyn_exit_data_impl(this)
      end select
   end subroutine ocean_dyn_exit_data

   subroutine ocean_dyn_exit_data_impl(this)
      type(ocean_dyn_t), intent(inout) :: this
      if (allocated(this%bt_wide)) call this%bt_wide%exit_data()
      ! avr_* are eagerly allocated + mapped at setup (only when the
      ! accel_visc_rem knob is on), so guard the delete on allocation —
      ! symmetric with the enter_data copyin.
      if (allocated(this%avr_u0)) then
         !$acc exit data delete(this%avr_u0, this%avr_v0)
      end if
      if (allocated(this%bt_eta_start)) then
         !$acc exit data delete(this%bt_eta_start, this%bt_ubt_start, this%bt_vbt_start)
      end if
      if (allocated(this%ab_cor_u1)) then
         !$acc exit data delete(this%ab_cor_u1, this%ab_cor_u2, this%ab_cor_v1, this%ab_cor_v2)
         !$acc exit data delete(this%ab_ref_u1, this%ab_ref_u2, this%ab_ref_v1, this%ab_ref_v2)
      end if
      call barotropic_workstate_exit_data_impl(this%bt_work)
   end subroutine ocean_dyn_exit_data_impl

   subroutine ocean_dyn_alloc_scheme_arrays(dyn, grid, nz, map_now)
      !! Allocate the arrays only the selected `split_scheme` needs (none for
      !! `pred_corr` and `ssp_rk2`).  Setup calls it before `enter_data`,
      !! which maps them; the step calls it with `map_now` for a caller that
      !! assigned `split_scheme` later.  Does nothing once they exist.
      type(ocean_dyn_t), intent(inout) :: dyn
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: nz
      logical, intent(in) :: map_now
      type(split_step_table_t) :: table
      integer :: nx, ny

      table = split_step_table(dyn%split_scheme, dyn%pc_be)
      nx = grid%nx_total
      ny = grid%ny_total
      if (table%from_start .and. .not. allocated(dyn%bt_eta_start)) then
         allocate (dyn%bt_eta_start(nx, ny), source=0.0_wp)
         allocate (dyn%bt_ubt_start(nx + 1, ny), source=0.0_wp)
         allocate (dyn%bt_vbt_start(nx, ny + 1), source=0.0_wp)
         if (map_now) then
            !$acc enter data copyin(dyn%bt_eta_start, dyn%bt_ubt_start, dyn%bt_vbt_start)
         end if
      end if
      if (any(table%stage%extrapolate) .and. .not. allocated(dyn%ab_cor_u1)) then
         allocate (dyn%ab_cor_u1(nx + 1, ny, nz), dyn%ab_cor_u2(nx + 1, ny, nz), source=0.0_wp)
         allocate (dyn%ab_cor_v1(nx, ny + 1, nz), dyn%ab_cor_v2(nx, ny + 1, nz), source=0.0_wp)
         allocate (dyn%ab_ref_u1(nx + 1, ny), dyn%ab_ref_u2(nx + 1, ny), source=0.0_wp)
         allocate (dyn%ab_ref_v1(nx, ny + 1), dyn%ab_ref_v2(nx, ny + 1), source=0.0_wp)
         if (map_now) then
            !$acc enter data copyin(dyn%ab_cor_u1, dyn%ab_cor_u2, dyn%ab_cor_v1, dyn%ab_cor_v2)
            !$acc enter data copyin(dyn%ab_ref_u1, dyn%ab_ref_u2, dyn%ab_ref_v1, dyn%ab_ref_v2)
         end if
      end if
   end subroutine ocean_dyn_alloc_scheme_arrays

   subroutine ocean_dyn_enable_bt_wide(dyn, grid, metrics, f_corner, refresh_widths, &
                                       ring_poison, eta_forcing_on)
      !! Allocate, initialise, and GPU-attach the wide-halo shadow state from
      !! `dyn%bt_halo` (set by the caller).  `metrics` and `f_corner` (host) are
      !! copied in by offset plus one host-side wide exchange in `bt_wide%init`,
      !! before `bt_wide%enter_data` moves them to the device.
      !!
      !! Preconditions: `dyn%init` and `dyn%enter_data` called; `dyn%bt_halo > 0`;
      !! halo module initialised for `ng_wide`; `metrics` and `f_corner` final on
      !! the host.  Odd `bt_halo` is rounded DOWN to even (warning).
      !! `ng_wide = nghost + bt_halo` must be <= min(nx_phys, ny_phys) (fail-loud).
      type(ocean_dyn_t), intent(inout) :: dyn
         !! Dynamics state; `bt_halo` must be set before calling.
      type(hgrid_t), intent(in) :: grid
         !! Normal-width grid for this subdomain.
      type(ocean_metrics_t), intent(in) :: metrics
         !! The model's metrics (host copy, final).
      real(wp), intent(in) :: f_corner(:, :)
         !! The model's Coriolis at corners (host copy, final).
      logical, intent(in), optional :: refresh_widths
         !! Porous barriers or closed faces on: the BT widths are refreshed
         !! once per solve.
      integer, intent(in), optional :: ring_poison
         !! Test hook (`RDB_BT_RING_POISON`): garbage in the wide outer ring.
      logical, intent(in), optional :: eta_forcing_on
         !! A tide / psurf `eta_forcing` will be passed: allocate its wide copy.

      integer :: bh, ng_w

      bh = dyn%bt_halo
      if (bh <= 0) return

      ! Round odd bt_halo down to even.
      if (mod(bh, 2) /= 0) then
         call logger%warning("ocean_dyn_enable_bt_wide: bt_halo="//to_string(bh)// &
                             " is odd; rounding down to "//to_string(bh - 1))
         bh = bh - 1
         dyn%bt_halo = bh
      end if

      ng_w = grid%nghost + bh
      if (ng_w > min(grid%nx_phys, grid%ny_phys)) then
         error stop "ocean_dyn_enable_bt_wide: bt_halo too large — ng_wide exceeds "// &
            "min(nx_phys,ny_phys); reduce bt_halo or increase the domain"
      end if

      allocate (dyn%bt_wide)
      dyn%bt_wide%bt_halo = bh
      call dyn%bt_wide%init(grid, metrics, f_corner, refresh_widths=refresh_widths, &
                            ring_poison=ring_poison, eta_forcing_on=eta_forcing_on)
      call dyn%bt_wide%enter_data()
   end subroutine ocean_dyn_enable_bt_wide

   pure subroutine ocean_dyn_step_barotropic(grid, metrics, dyn, cor, ct, bs, dt)
      !! Public only for the unit-test suite (no production module imports it).
      !! Unsplit SSP-RK2 (Heun) outer step on the barotropic C-grid state:
      !! continuity-PPM (h-update) and Sadourny Coriolis-advection (u, v) in one
      !! second-order step.  Shu-Osher form:
      !!   u^(1)   = u^n + dt * L(u^n)
      !!   u^(n+1) = 1/2 * u^n + 1/2 * (u^(1) + dt * L(u^(1)))
      !!
      !! Each stage is a forward-Euler step; the average is taken against the
      !! `_0` buffers saved on `bs`.  Local error is O(dt^3) per step.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_dyn_t), intent(inout) :: dyn
      type(coriolis_adv_t), intent(inout) :: cor
      type(continuity_t), intent(inout) :: ct
      type(barotropic_state_t), intent(inout) :: bs
      real(wp), intent(in) :: dt

      integer :: nx, ny, nx_face, ny_uface, nx_vface, ny_face

      nx = grid%nx_total
      ny = grid%ny_total
      nx_face = size(bs%u_face_x, 1)
      ny_uface = size(bs%u_face_x, 2)
      nx_vface = size(bs%v_face_y, 1)
      ny_face = size(bs%v_face_y, 2)

      ! ---- 1. Save u^n into h0 / u_face_x0 / v_face_y0 ----
      call dsb_save_impl(nx, ny, nx_face, ny_uface, nx_vface, ny_face, bs%h, bs%u_face_x, &
                         bs%v_face_y, bs%h0, bs%u_face_x0, bs%v_face_y0)

      ! ---- 2. Stage 1: tendencies at u^n, FE step -> u^(1) ----
      call continuity_compute_fluxes_barotropic(grid, metrics, ct, bs)
      call coriolis_adv_compute_tendencies_barotropic(grid, metrics, cor, bs)
      call continuity_apply_fluxes_barotropic(bs, dt)
      call coriolis_adv_apply_tendencies_barotropic(cor, bs, dt)

      ! ---- 3. Stage 2: tendencies at u^(1), FE step -> u^(1) + dt*L(u^(1)) ----
      call continuity_compute_fluxes_barotropic(grid, metrics, ct, bs)
      call coriolis_adv_compute_tendencies_barotropic(grid, metrics, cor, bs)
      call continuity_apply_fluxes_barotropic(bs, dt)
      call coriolis_adv_apply_tendencies_barotropic(cor, bs, dt)

      ! ---- 4. RK2 average: u^(n+1) = 1/2 * (u^n + (u^(1) + dt*L(u^(1)))) ----
      call dsb_average_impl(nx, ny, nx_face, ny_uface, nx_vface, ny_face, bs%h0, bs%u_face_x0, &
                            bs%v_face_y0, bs%h, bs%u_face_x, bs%v_face_y)

      dyn%outer_step_count = dyn%outer_step_count + 1
   end subroutine ocean_dyn_step_barotropic

   pure subroutine dsb_save_impl(nx, ny, nx_face, ny_uface, nx_vface, ny_face, h, u_face_x, &
                                 v_face_y, h0, u_face_x0, v_face_y0)
      !! Step 1 of `ocean_dyn_step_barotropic`: save u^n into the `_0` buffers.
      !! Flat explicit-shape impl: indexing `bs%` components in the loops makes
      !! ifx re-map the parent object on every launch.
      integer, intent(in) :: nx, ny, nx_face, ny_uface, nx_vface, ny_face
      real(wp), intent(in) :: h(nx, ny), u_face_x(nx_face, ny_uface), v_face_y(nx_vface, ny_face)
      real(wp), intent(inout) :: h0(nx, ny), u_face_x0(nx_face, ny_uface)
      real(wp), intent(inout) :: v_face_y0(nx_vface, ny_face)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         h0(i, j) = h(i, j)
      end do
      do concurrent(j=1:ny_uface, i=1:nx_face)
         u_face_x0(i, j) = u_face_x(i, j)
      end do
      do concurrent(j=1:ny_face, i=1:nx_vface)
         v_face_y0(i, j) = v_face_y(i, j)
      end do
   end subroutine dsb_save_impl

   pure subroutine dsb_average_impl(nx, ny, nx_face, ny_uface, nx_vface, ny_face, h0, u_face_x0, &
                                    v_face_y0, h, u_face_x, v_face_y)
      !! Step 4 of `ocean_dyn_step_barotropic`: the RK2 average against the `_0` buffers.
      !! Flat explicit-shape impl (see `dsb_save_impl`).
      integer, intent(in) :: nx, ny, nx_face, ny_uface, nx_vface, ny_face
      real(wp), intent(in) :: h0(nx, ny), u_face_x0(nx_face, ny_uface)
      real(wp), intent(in) :: v_face_y0(nx_vface, ny_face)
      real(wp), intent(inout) :: h(nx, ny), u_face_x(nx_face, ny_uface), v_face_y(nx_vface, ny_face)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         h(i, j) = 0.5_wp*(h0(i, j) + h(i, j))
      end do
      do concurrent(j=1:ny_uface, i=1:nx_face)
         u_face_x(i, j) = 0.5_wp*(u_face_x0(i, j) + u_face_x(i, j))
      end do
      do concurrent(j=1:ny_face, i=1:nx_vface)
         v_face_y(i, j) = 0.5_wp*(v_face_y0(i, j) + v_face_y(i, j))
      end do
   end subroutine dsb_average_impl

   subroutine ocean_dyn_step(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, va, hd, vd, vmix, ms, dt, sf, geo, lateral_mix, epbl, kshear, slopes, vmix_tidal, bc, t, td, &
                             cav, &
                             ice_lam_u, ice_uref_u, ice_lam_v, ice_uref_v)
      !! One SSP-RK2 outer step of the full per-layer dynamical core: EOS,
      !! continuity-PPM, Sadourny Coriolis-advection, Montgomery PGF, Laplacian
      !! hvisc, bottom drag, surface stress, horizontal and vertical (Eulerian-z)
      !! tracer advection, then the applies.  The two stages save the prognostic
      !! state into the `*_0` buffers and average with it at the end.
      !!
      !! Coriolis is `f_corner(:, :)` on the `coriolis_adv_t` slot (C-grid
      !! corners); beta-plane via `cor%set_beta_plane`.  Callers pass the slots,
      !! not `ocean_state_t`, to avoid a circular module dependency.
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in), optional :: ice_lam_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: ice_uref_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: ice_lam_v(grid%nx_total, grid%ny_total + 1)
      real(wp), intent(in), optional :: ice_uref_v(grid%nx_total, grid%ny_total + 1)
         !! Implicit ice-ocean drag (`ocean_sea_ice_t%dync%lam_u` ...): rate `lambda` [m/s] and
         !! the reference ocean velocity on the faces, all four or none, forwarded verbatim to
         !! `vdiff_apply_momentum`'s surface-row fold.  Absent (or an unallocated actual) =>
         !! bit-identical.  EXPLICIT SHAPE on every frame, for the reason written out on
         !! `vdiff_apply_momentum`.
      type(ocean_metrics_t), intent(in) :: metrics
         !! Curvilinear horizontal metrics — forwarded to the PGF (and,
         !! in slice 2, the other geometry-aware kernels).
      type(ocean_dyn_t), intent(inout) :: dyn
      type(eos_t), intent(in) :: eos
      type(coriolis_adv_t), intent(inout) :: cor
      type(continuity_t), intent(inout) :: ct
      type(ocean_pressure_force_t), intent(inout) :: pgf
      type(ocean_horizontal_viscosity_t), intent(inout) :: hv
      type(ocean_bottom_drag_t), intent(inout) :: bd
      type(ocean_top_drag_t), intent(inout), optional :: td
         !! Ice-shelf TOP-drag slot (`[ocean.tdrag]`).  OPTIONAL so the
         !! many direct `ocean_dyn_step*` / `run_stage*` call sites in the
         !! test suite need no churn; the production driver always passes
         !! it.  Absent, or present and disabled, => no kernel launch and
         !! a bit-identical step.
      type(ocean_cavity_flux_t), intent(inout), optional :: cav
         !! Ice-shelf basal-melt slot (`[ocean.cavity_melt]`).  OPTIONAL like
         !! `td`: absent, disabled or `freshwater="virtual"` => no kernel launch.
         !! Threaded here, not applied in `engine_step_finalize`, so the real
         !! freshwater volume is spent in the SAME stage, at the same weight and
         !! `melt` value as the salt and heat surface-flux halves (see
         !! `ocean_cavity_mass_step`).
      type(ocean_surface_stress_t), intent(inout) :: ss
      type(ocean_vertical_advection_t), intent(inout) :: va
      type(ocean_hdiff_tracer_t), intent(inout) :: hd
      type(ocean_vdiff_t), intent(inout) :: vd
      type(ocean_vmix_t), intent(inout) :: vmix
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      type(ocean_surface_flux_t), intent(in), optional :: sf
      type(ocean_geothermal_t), intent(in), optional :: geo
         !! Geothermal bottom-heat-flux slot.  Absent or `enable=.false.`
         !! preserves the historical no-geothermal path bit-identically.
      type(ocean_lateral_mix_t), intent(inout), optional :: lateral_mix
      type(ocean_epbl_t), intent(inout), optional :: epbl
         !! Energetics-based PBL slot.  Absent or `enable=.false.`
         !! preserves the historical PP81/KPP path bit-identically.
      type(ocean_kappa_shear_t), intent(inout), optional :: kshear
         !! Kappa-shear interior closure slot.  Absent or
         !! `enable=.false.` preserves the historical path bit-identically.
      type(ocean_slopes_t), intent(inout), optional :: slopes
         !! Isopycnal-slope diagnostic slot.  Absent or `enable=.false.`
         !! preserves the historical path bit-identically (diagnostic
         !! only — never feeds back into prognostics).
      type(ocean_tidal_mixing_t), intent(inout), optional :: vmix_tidal
         !! Tidal-mixing interior closure slot.  Absent or
         !! `enable=.false.` preserves the historical path bit-identically.
      type(ocean_bc_state_t), intent(in), optional :: bc
         !! Boundary state — forwarded ONLY to the windowed tracer-advect
         !! drain so its single-rank periodic-x / north-fold seam wraps
         !! fire for periodic unsplit runs at `dt_tracer_advect_ratio > 1`.
         !! Absent ⇒ wall seams (the historical unsplit default); ratio = 1
         !! never drains so this is inert there (bit-identical).
      real(wp), intent(in), optional :: t
         !! Model time (s) since run start, used to evaluate the ideal-age
         !! vintage-mode surface value (PR-7).  Mirrors the split driver's
         !! `t` dummy (`ocean_dyn_step_split`).  Absent ⇒ `t = 0`.

      integer :: it
      real(wp) :: t_now

      ! ---- Save u^n into the *_0 buffers ----
      call save_state(ms)
      if (allocated(ms%tracers)) then
         do it = 1, size(ms%tracers)
            call copy_field_3d(ms%tracers(it)%c, ms%tracers(it)%c0, &
                               size(ms%tracers(it)%c, 1), &
                               size(ms%tracers(it)%c, 2), &
                               size(ms%tracers(it)%c, 3))
         end do
      end if

      ! MOM6 `set_viscous_BBL`: the per-face bottom boundary layer the
      ! vdiff glue reads, once per outer step from the start-of-step
      ! state.  No-op unless the per-face BBL glue is configured.
      call vdiff_set_viscous_bbl(grid, vd, ms, eos, cor%f_corner)
      ! Law-of-the-wall BBL mixing: cell u*, BBL KE loss and |f| from the
      ! per-face BBL just refreshed.  No-op unless enabled.
      call bbl_mixing_set_tke(grid, vd%bbl_mix, ms, vd%kv_bbl_u, vd%kv_bbl_v, &
                              vd%bbl_thick_u, vd%bbl_thick_v, cor%f_corner, &
                              metrics%areaT, metrics%areaCu, metrics%areaCv)

      ! ---- Stage 1: tendencies at u^n, FE step -> u^(1) ----
      call run_stage(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, va, hd, &
                     vd, vmix, ms, dt, 1, sf=sf, geo=geo, lateral_mix=lateral_mix, &
                     epbl=epbl, kshear=kshear, slopes=slopes, vmix_tidal=vmix_tidal, td=td, &
                     cav=cav, &
                     ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)

      ! ---- Stage 2: tendencies at u^(1), FE step -> u^(1) + dt*L(u^(1)) ----
      call run_stage(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, va, hd, &
                     vd, vmix, ms, dt, 2, sf=sf, geo=geo, lateral_mix=lateral_mix, &
                     epbl=epbl, kshear=kshear, slopes=slopes, vmix_tidal=vmix_tidal, td=td, &
                     cav=cav, &
                     ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)

      ! ---- RK2 average: u^(n+1) = 0.5 * (u^n + stage2 result) ----
      ! Tracers are averaged BEFORE `h_layer`: the tracer average is
      ! ordered ahead of the thickness average so the mass-weighted form
      ! (`h0·c0 + h1·c1` over `h0 + h1`) can read the un-averaged
      ! `h_layer0`/`h_layer` pair.
      if (allocated(ms%tracers)) then
         do it = 1, size(ms%tracers)
            call rk2_average_conc_3d(ms%h_layer0, ms%tracers(it)%c0, ms%h_layer, &
                                     ms%tracers(it)%c, &
                                     size(ms%tracers(it)%c, 1), &
                                     size(ms%tracers(it)%c, 2), &
                                     size(ms%tracers(it)%c, 3))
         end do
      end if
      call rk2_average(ms)
      if (dyn%check_h_positive) then
         call check_h_positive_or_die(grid, ms, "after rk2_average", 3, &
                                      dyn%outer_step_count + 1, check_layers=.true.)
      end if
      ! Land-face velocity reset on the averaged state (C4 / R4b.2).
      call mask_layer_velocities(grid, metrics, ms, bt_work=dyn%bt_work)

      ! Velocity housekeeping (E7): advective-CFL truncation then the
      ! absolute maxvel cap.  Both no-op when their knob <= 0.
      call apply_velocity_truncation(ms, metrics, dt, dyn%cfl_trunc, dyn%maxvel, dyn%ntrunc_step)
      dyn%ntrunc_total = dyn%ntrunc_total + dyn%ntrunc_step

      ! Phase 2 (6b) windowed tracer-advect drain (unsplit reference path).
      ! No-op at ratio = 1 (never accumulated).  No vcoord here (the unsplit
      ! path does not remap), so the drain fires on the window-full predicate
      ! only.  `bc` IS forwarded (when present) so periodic-x / north-fold
      ! seam wraps fire for periodic unsplit runs — matching the split path.
      if (dyn%dt_tracer_advect_ratio > 1) then
         ct%t_dyn_rel_adv = ct%t_dyn_rel_adv + dt
         if (dyn%is_tracer_advect_step()) then
            if (present(bc)) then
               call continuity_tracer_drain(grid, metrics, ct, ms, dyn%dt_tracer_advect_ratio, bc=bc, &
                                            post_weight=drain_post_weight(dyn))
            else
               call continuity_tracer_drain(grid, metrics, ct, ms, dyn%dt_tracer_advect_ratio, &
                                            post_weight=drain_post_weight(dyn))
            end if
         end if
      end if

      ! Ideal-age surface reset (PR-7): once per outer step, after
      ! rk2_average and the windowed-drain block above (last operator to
      ! touch k=nz — there is no ALE remap on the unsplit path, so
      ! post-average + post-drain is already last).  See the ordering
      ! comment in `ocean_dyn_step_split` for the full rationale.
      if (dyn%is_thermo_step()) then
         t_now = 0.0_wp
         if (present(t)) t_now = t
         call ocean_ideal_age_reset_surface(grid, ms, &
                                            ocean_ideal_age_young_val(dyn%ideal_age_young_val, &
                                                                      dyn%ideal_age_sfc_growth_rate, t_now))
      end if

      dyn%outer_step_count = dyn%outer_step_count + 1
   end subroutine ocean_dyn_step

   subroutine run_stage(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, va, hd, vd, vmix, ms, dt, stage, sf, geo, lateral_mix, epbl, kshear, slopes, vmix_tidal, td, cav, &
                        ice_lam_u, ice_uref_u, ice_lam_v, ice_uref_v)
      !! One FE stage of the multilayer step, in order:
      !!   1. EOS: rho_layer <- linear(T, S).
      !!   2. Velocity tendencies (Coriolis, PGF, hvisc, drag, surface stress)
      !!      from h_old, u, v into their own buffers; h is not touched yet.
      !!   3. continuity_tracer_step_split: Lie-split zonal then meridional flux
      !!      and apply, updating h and c together (CWC: uniform T stays uniform).
      !!   4. tracer_hdiff.  5. compute_w_from_continuity.
      !!   6. tracer_advect_vertical (Eulerian-z only).
      !!   7. Velocity-tendency applies.  8. Surface tracer fluxes.
      !!   9. Vertical mixing closure and vdiff.
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in), optional :: ice_lam_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: ice_uref_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: ice_lam_v(grid%nx_total, grid%ny_total + 1)
      real(wp), intent(in), optional :: ice_uref_v(grid%nx_total, grid%ny_total + 1)
         !! Implicit ice-ocean drag (`ocean_sea_ice_t%dync%lam_u` ...): rate `lambda` [m/s] and
         !! the reference ocean velocity on the faces, all four or none, forwarded verbatim to
         !! `vdiff_apply_momentum`'s surface-row fold.  Absent (or an unallocated actual) =>
         !! bit-identical.  EXPLICIT SHAPE on every frame, for the reason written out on
         !! `vdiff_apply_momentum`.
      type(ocean_metrics_t), intent(in) :: metrics
         !! Curvilinear horizontal metrics — forwarded to the PGF.
      type(ocean_dyn_t), intent(in) :: dyn
      type(eos_t), intent(in) :: eos
      type(coriolis_adv_t), intent(inout) :: cor
      type(continuity_t), intent(inout) :: ct
      type(ocean_pressure_force_t), intent(inout) :: pgf
      type(ocean_horizontal_viscosity_t), intent(inout) :: hv
      type(ocean_bottom_drag_t), intent(inout) :: bd
      type(ocean_top_drag_t), intent(inout), optional :: td
         !! Ice-shelf TOP-drag slot (`[ocean.tdrag]`).  OPTIONAL so the
         !! many direct `ocean_dyn_step*` / `run_stage*` call sites in the
         !! test suite need no churn; the production driver always passes
         !! it.  Absent, or present and disabled, => no kernel launch and
         !! a bit-identical step.
      type(ocean_cavity_flux_t), intent(inout), optional :: cav
         !! Ice-shelf basal-melt slot (`[ocean.cavity_melt]`).  OPTIONAL like
         !! `td`: absent, disabled or `freshwater="virtual"` => no kernel launch.
         !! Threaded here, not applied in `engine_step_finalize`, so the real
         !! freshwater volume is spent in the SAME stage, at the same weight and
         !! `melt` value as the salt and heat surface-flux halves (see
         !! `ocean_cavity_mass_step`).
      type(ocean_surface_stress_t), intent(inout) :: ss
      type(ocean_vertical_advection_t), intent(inout) :: va
      type(ocean_hdiff_tracer_t), intent(inout) :: hd
      type(ocean_vdiff_t), intent(inout) :: vd
      type(ocean_vmix_t), intent(inout) :: vmix
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      integer, intent(in) :: stage
         !! RK2 stage (1 or 2); see vmix_apply_in_stage.
      type(ocean_surface_flux_t), intent(in), optional :: sf
      type(ocean_geothermal_t), intent(in), optional :: geo
         !! Geothermal bottom-heat-flux slot.  See `ocean_dyn_step`.
      type(ocean_lateral_mix_t), intent(inout), optional :: lateral_mix
      type(ocean_epbl_t), intent(inout), optional :: epbl
      type(ocean_kappa_shear_t), intent(inout), optional :: kshear
      type(ocean_slopes_t), intent(inout), optional :: slopes
      type(ocean_tidal_mixing_t), intent(inout), optional :: vmix_tidal

      logical :: therm_active
      logical :: fold_top
         !! `.true.` when the ice-shelf top drag is folded into the vdiff
         !! `k = nz` diagonal — see the gate note at the `vmix_apply_in_stage`
         !! call below for why the test is `implicit_fold`, not `present(td)`.
      logical :: publish_shelf
         !! `.true.` when the ice-shelf top-drag slot is live and its
         !! `stress_top` is therefore full-sized and freshly written.
      integer :: nx_ss, ny_ss
         !! Extents for the `stress_shelf` publish.
      real(wp) :: therm_dt

      therm_active = dyn%enable_thermodynamics .and. dyn%is_thermo_step()
      therm_dt = dyn%therm_dt(dt)

      ! EOS is DYNAMICS, not thermodynamics: rho_layer feeds the baroclinic PGF
      ! every step.  Gating it on `is_thermo_step()` zero-order-holds the restoring
      ! force for tau = (dt_therm_ratio-1)*dt, a delayed-restoring instability
      ! (unstable for any tau > 0, maximal at the grid scale).
      !
      ! So recompute rho EVERY dynamics step when thermodynamics is on.  The
      ! expensive thermo (mixing, ALE remap, tracer advection/hdiff, surface
      ! fluxes) stays on the slow `therm_active` cadence.  Bit-identical at
      ! dt_therm_ratio = 1.
      call ocean_eos_compute(eos, ms, active=dyn%enable_thermodynamics)
      call coriolis_adv_compute_tendencies(grid, metrics, cor, ms)
      call ocean_pressure_force_compute(grid, metrics, pgf, ms, eos=eos)
      call ocean_lateral_mix_compute(grid, metrics, lateral_mix, ms)
      call ocean_horizontal_viscosity_compute_tendencies(grid, metrics, hv, ms, &
                                                         lateral_mix=lateral_mix, dt=dt)
      ! KE dissipation rate for the MEKE frictional source — captured here
      ! (du_visc fresh, u_face still pre-viscous) before the apply below.
      ! No-op unless MEKE's frictional source is enabled.
      call ocean_horizontal_viscosity_compute_ke_diss(hv, ms)
      call ocean_bottom_drag_compute_tendencies(grid, bd, ms, dt)
      call ocean_channel_drag_compute_tendencies(grid, metrics, bd, ms)
      ! Ice-shelf top drag (`[ocean.tdrag]`).  Sits with the other slow
      ! velocity-tendency computes; the kernel returns immediately when the
      ! slot is disabled, so an ordinary run pays one host branch.
      if (present(td)) call ocean_top_drag_compute_tendencies(td, ms, dt)
      ! Phase 4b: publish the ice-shelf base stress that both boundary-layer
      ! schemes take `u_*` from (under a shelf the wind is masked out of `tau`, so
      ! the BL is driven by the ice-ocean stress, `u_*^2 = |tau_top|/rho_0`).
      !
      ! A flat impl call. It is safe only because this routine holds no inline
      ! `do concurrent`: a host-gated call handing it a state array pessimises every
      ! inline kernel in the caller on nvfortran, in-module helper or not (GOTCHAS).
      ! Gated on `td%enable`, not `present(td)`: a disabled slot holds a placeholder.
      ! Placed before `vmix_apply_in_stage` so KPP/EPBL read this stage's stress.
      publish_shelf = .false.
      if (present(td)) publish_shelf = td%enable
      if (publish_shelf) then
         nx_ss = size(ss%stress_shelf, 1)
         ny_ss = size(ss%stress_shelf, 2)
         call dyn_copy_2d_impl(nx_ss, ny_ss, td%stress_top, ss%stress_shelf)
      end if
      call ocean_surface_stress_compute_tendencies(grid, ss, ms)

      ! Horizontal step + tracer chain.  Continuity-tracer is unconditional (h
      ! advection lives here regardless of thermodynamics); tracer-only kernels
      ! self-gate on `therm_active`.
      !
      ! Phase 2 (6b) cadence (`dt_tracer_advect_ratio`):
      !   ratio == 1 (default): the every-step fused continuity+tracer kernel, bit-identical.
      !   ratio  > 1: TR_MODE_ACCUMULATE advances h and accumulates 0.5*mass_flux*dt
      !     into ct%uhtr/vhtr per RK2 stage (c frozen); `ocean_dyn_step` drains them.
      if (dyn%dt_tracer_advect_ratio <= 1) then
         call continuity_tracer_step_split(grid, metrics, ct, ms, dt)
      else
         call continuity_tracer_step_split(grid, metrics, ct, ms, dt, &
                                           tracer_mode=TR_MODE_ACCUMULATE)
      end if
      call tracer_hdiff(grid, metrics, hd, ms, therm_dt, active=therm_active)
      ! Mass budget: flux_h_layer now holds the total horizontal divergence
      ! (the same field compute_w_from_continuity reads).  Accumulate the
      ! boundary mass outflux for this RK2 stage (weight 0.5, since rk2_average
      ! halves each stage's contribution); vertical advection + ALE remap only
      ! redistribute within a column, so they don't affect the column-mass
      ! budget.  Closes the ocean mass Error to round-off with open BCs.
      call ocean_accumulate_mass_out(ms, ms%flux_h_layer, metrics%areaT, &
                                     grid%nghost, dt, 0.5_wp)
      call compute_w_from_continuity(grid, va, ms)
      call tracer_advect_vertical(grid, va, ms, therm_dt, active=therm_active)

      ! Velocity-side applies (no thermodynamics gate).  Async-chained on
      ! OpenACC queue 1 (additive accumulations onto u_face/v_face, FIFO-
      ! ordered).  The interleaved tracer applies below run on the default
      ! queue but touch disjoint arrays (c), so there is no cross-queue
      ! race.  ONE `!$acc wait(1)` before vmix — the first device consumer
      ! that reads the applied u_face/v_face (shear).
      call coriolis_adv_apply_tendencies(cor, ms, dt, no_wait=.true.)
      call ocean_pressure_force_apply(pgf, ms, dt, no_wait=.true.)
      call ocean_horizontal_viscosity_apply_tendencies(hv, ms, dt, no_wait=.true.)
      ! Double-count guard: when the bottom drag / wind stress are folded
      ! into the implicit vdiff tridiagonal (`[ocean.vdiff] implicit_*`),
      ! their explicit pre-solve applies are SKIPPED here so the forcing is
      ! not applied twice.  Channel (side-wall) drag is a distinct lateral
      ! term and always applies.  Defaults (both off) ⇒ both applies run ⇒
      ! bit-identical to the prior path.  The MOM6 BBL glue (`bbl_glue`)
      ! is the same kind of fold: its piston IS the bed drag, so the
      ! explicit (or `[ocean.bdrag] implicit` split-apply) one is skipped.
      if (.not. (vd%implicit_drag .or. vd%bbl_glue)) then
         call ocean_bottom_drag_apply_tendencies(bd, ms, dt, no_wait=.true.)
      end if
      call ocean_channel_drag_apply_tendencies(bd, ms, dt, no_wait=.true.)
      ! Top drag: same double-count guard as the bed.  `implicit_fold`
      ! (`[ocean.vdiff] implicit_top_drag`) folds the rate into the
      ! vdiff `k = nz` diagonal instead, so the explicit apply is skipped
      ! there.
      if (present(td)) then
         if (.not. td%implicit_fold) then
            call ocean_top_drag_apply_tendencies(td, ms, dt, no_wait=.true.)
         end if
      end if
      if (.not. vd%implicit_stress) then
         call ocean_surface_stress_apply_tendencies(ss, ms, dt, no_wait=.true.)
      end if

      ! Surface tracer fluxes, geothermal bottom flux, ideal-age, vmix.
      call ocean_surface_flux_apply_tracers(grid, sf, ms, therm_dt, active=therm_active)
      ! Ice-shelf real freshwater MASS ([ocean.cavity_melt]
      ! freshwater='mass').  Immediately after the surface-flux apply,
      ! because it REPLACES that apply's virtual cavity salt increment
      ! with the real advective one and adds the meltwater volume + its
      ! enthalpy in the same stage, at the same weight, from the same
      ! `melt`.  Absent / disabled / 'virtual' => immediate return.
      ! Weight 0.5 per SSP-RK2 stage, matching ocean_accumulate_mass_out.
      if (present(cav)) then
         call ocean_cavity_mass_step(grid, metrics, cav, ms, therm_dt, 0.5_wp, &
                                     active=therm_active)
      end if
      ! Surface fresh-water MASS is NOT stepped here: `freshwater='mass'` is refused at
      ! configure on the unsplit solver (no ALE remap, no bt_eta re-derive), so this
      ! stage never runs it; the split stages and the deferred block do.
      call apply_sw_and_restore(grid, metrics, sf, ms, therm_dt, therm_active)
      call ocean_geothermal_apply_tracers(grid, geo, ms, therm_dt, active=therm_active)
      ! Ideal-age interior aging only (PR-7): thermo-cadence gated, mirrors
      ! its tracer-kernel neighbours above.  The surface Dirichlet reset is
      ! NOT here — it runs once per outer step, after rk2_average, in
      ! `ocean_dyn_step` (a per-stage reset is halved by the RK2 average).
      call ocean_ideal_age_apply(grid, ms, therm_dt, active=dyn%is_thermo_step())

      ! Isopycnal-slope diagnostics — purely diagnostic, refreshed at
      ! thermo cadence (same gate as the lateral closures it feeds).
      ! No-op when absent / disabled (bit-identical).
      if (present(slopes) .and. therm_active) then
         if (slopes%enable) then
            call ocean_slopes_compute(metrics, eos, slopes, ms, therm_dt)
         end if
      end if

      !$acc wait(1)
      ! No `bt_work` here: the unsplit path has no BT correction, so visc_rem has no
      ! consumer.  Top-drag fold arrays are passed as ARRAYS, not the slot, because an
      ! absent optional derived-type dummy cannot be dereferenced.
      !
      ! Gated on `implicit_fold`, NOT `present(td)`: a disabled slot carries placeholder
      ! arrays that the explicit-shape dummy in `diffuse_velocity_columns_impl` maps
      ! unconditionally, and the GPU build aborts ("partially present").  The fold
      ! requires `[ocean.tdrag] enable`, so when on the arrays are full size.
      fold_top = .false.
      if (present(td)) fold_top = td%implicit_fold
      if (fold_top) then
         call vmix_apply_in_stage(grid, dyn, vmix, vd, ss, bd, ms, dt, stage, sf, epbl=epbl, kshear=kshear, &
                                  vmix_tidal=vmix_tidal, metrics=metrics, &
                                  lambda_top_u=td%lambda_top_u, lambda_top_v=td%lambda_top_v, &
                                  cover_u=td%cover_u, cover_v=td%cover_v, &
                                  ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
      else
         call vmix_apply_in_stage(grid, dyn, vmix, vd, ss, bd, ms, dt, stage, sf, epbl=epbl, kshear=kshear, &
                                  vmix_tidal=vmix_tidal, metrics=metrics, &
                                  ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
      end if
   end subroutine run_stage

   subroutine apply_sw_and_restore(grid, metrics, sf, ms, therm_dt, therm_active, wl)
      !! The two cell-centred surface kernels that bypass the assembler's `Q_heat` /
      !! `Q_salt`, with their ice-shelf-cover dispatch: shortwave penetration and
      !! restoring each need their own cover factor.  Everything else is already
      !! masked inside `ocean_surface_flux_assemble`.
      !!
      !! Own routine, not inline in `run_stage_split`: a state array (`metrics%cover_frac`)
      !! passed from a `do concurrent` host to an external subroutine triggers the
      !! nvfortran pessimisation (CLAUDE.md).  Cavity off gives the original two calls.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_surface_flux_t), intent(in), optional :: sf
         !! Forwarded; absent ⇒ both kernels no-op (their own contract).
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: therm_dt
      logical, intent(in) :: therm_active
      type(ocean_wombatlite_t), intent(inout), optional :: wl
         !! WOMBAT-lite slot: with `virtual_flux` the restoring apply exports the salt flux it deposits into
         !! `wl%vf_restore` (the virtual `no3` / `dic` / `alk` fluxes of the source call that follows in the same
         !! thermo step, on both thermo paths). Absent or off => the original call.
      logical :: export_flux

      export_flux = .false.
      ! `vf_restore` is also allocated with `runoff_loads` alone (an input of the flux kernel), but only
      ! `virtual_flux` reads it: export only then.
      if (present(wl)) export_flux = wl%virtual_flux .and. allocated(wl%vf_restore)

      if (therm_active) call restore_probe(ms, -1.0_wp)
      if (metrics%use_cavity) then
         call ocean_surface_flux_apply_sw_penetration(grid, sf, ms, therm_dt, &
                                                      active=therm_active, &
                                                      cover_frac=metrics%cover_frac)
         call ocean_surface_restore_apply_tracers(grid, sf, ms, therm_dt, &
                                                  active=therm_active, &
                                                  cover_frac=metrics%cover_frac)
      else
         call ocean_surface_flux_apply_sw_penetration(grid, sf, ms, therm_dt, &
                                                      active=therm_active)
         call ocean_surface_restore_apply_tracers(grid, sf, ms, therm_dt, &
                                                  active=therm_active)
      end if
      ! File-based SSS restoring (salt-flux form): host gate, default off.
      ! Kept out of the `do concurrent` hosts - this wrapper has none.
      if (present(sf)) then
         if (sf%has_restore_S_file) then
            if (export_flux) then
               call ocean_sss_restore_apply(grid, metrics, sf, ms, therm_dt, active=therm_active, &
                                            f_export=wl%vf_restore)
            else
               call ocean_sss_restore_apply(grid, metrics, sf, ms, therm_dt, active=therm_active)
            end if
         end if
      end if
      if (therm_active) call restore_probe(ms, 1.0_wp)
   end subroutine apply_sw_and_restore

   subroutine restore_probe(ms, sgn)
      !! Books the restoring part of the surface budgets for its diagnostics: -1 before
      !! `apply_sw_and_restore`'s kernels, +1 after them. The shortwave between the two calls only
      !! moves heat within the column, so its column sum is zero to round-off. No-op unless requested.
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: sgn

      if (allocated(ms%heat_budget_restore)) then
         call surface_flux_diag_restore_probe(size(ms%heat_budget_restore, 1), size(ms%heat_budget_restore, 2), &
                                              ms%nz_ml, ms%heat_budget_surface, sgn, ms%heat_budget_restore)
      end if
      if (allocated(ms%salt_budget_restore)) then
         call surface_flux_diag_restore_probe(size(ms%salt_budget_restore, 1), size(ms%salt_budget_restore, 2), &
                                              ms%nz_ml, ms%salt_budget_surface, sgn, ms%salt_budget_restore)
      end if
   end subroutine restore_probe

   subroutine vmix_build_coefficients(grid, dyn, vmix, vd, ss, ms, dt, refresh_slow, sf, epbl, kshear, vmix_tidal, metrics)
      !! Assemble the vertical-mixing coefficients `vmix%kv/kt/ks`: interior seed
      !! (PP81 / none) -> KPP overlay or EPBL merge -> kappa-shear, tidal and
      !! law-of-the-wall BBL merges -> KV_ML_INVZ2 -> convective adjustment ->
      !! heat/salt split -> `vmix_assemble` (see `vmix_apply_in_stage`).  Shared
      !! verbatim by the in-stage and interval-end (`apply_deferred_thermo`) paths.
      !!
      !! `refresh_slow` fires the slow column solves (`epbl_compute`, `kappa_shear_compute`,
      !! `tidal_mixing_compute`, `bbl_mixing_compute`) that refresh `kd_int`; merges run
      !! every call.  Requires `vmix%use_closure`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_dyn_t), intent(in) :: dyn
      type(ocean_vmix_t), intent(inout) :: vmix
      type(ocean_vdiff_t), intent(inout) :: vd
      type(ocean_surface_stress_t), intent(in) :: ss
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      logical, intent(in) :: refresh_slow
      type(ocean_surface_flux_t), intent(in), optional :: sf
      type(ocean_epbl_t), intent(inout), optional :: epbl
      type(ocean_kappa_shear_t), intent(inout), optional :: kshear
      type(ocean_tidal_mixing_t), intent(inout), optional :: vmix_tidal
      type(ocean_metrics_t), intent(in), optional :: metrics

      logical :: epbl_active, kshear_active, tidal_active, shear_first

      epbl_active = .false.
      if (present(epbl)) epbl_active = epbl%enable
      kshear_active = .false.
      if (present(kshear)) kshear_active = kshear%enable
      tidal_active = .false.
      if (present(vmix_tidal)) tidal_active = vmix_tidal%enable
      ! combine="max_shear": kappa-shear must be merged BEFORE the ePBL
      ! merge so the ePBL step can subtract it (the "add"/"max" order is
      ! unchanged).  Without kappa-shear the mode is plain "add".
      shear_first = .false.
      if (epbl_active .and. kshear_active) shear_first = (epbl%combine_mode == EPBL_COMBINE_MAX_SHEAR)

      call profiler_start("ocean_vmix_compute")
      if (vmix%interior_closure == VMIX_INTERIOR_PP81) then
         call vmix_compute_pp81(grid, vmix, ms)
      else if (vmix%interior_closure == VMIX_INTERIOR_NONE) then
         ! No shear-driven interior closure (OM3: no PP81): seed the
         ! interior kv/kt with the background; the other contributors
         ! add on top, vmix_assemble keeps floors and ceilings.
         if (present(metrics)) then
            call vmix_seed_interior_none(grid, vmix, ms, geolat=metrics%geolatT)
         else
            call vmix_seed_interior_none(grid, vmix, ms)
         end if
      else
         ! PR-6 fail-loud: VMIX_INTERIOR_LARGE94 / VMIX_INTERIOR_CVMIX are
         ! reserved-but-unwired (no kernel).  Selecting one would leave
         ! kv/kt with NO interior mixing.  The `interior_closure`
         ! input parser never returns them, so this
         ! is defence-in-depth for the next code/config consumer.
         call logger%error("vmix_apply_in_stage: the selected interior closure "// &
                           "has no kernel (only VMIX_INTERIOR_PP81/NONE are implemented; "// &
                           "VMIX_INTERIOR_LARGE94/CVMIX are reserved-but-unwired) — "// &
                           "running it would leave kv/kt with no interior mixing")
         error stop "vmix_apply_in_stage: unimplemented vmix interior closure"
      end if
      if (vmix%use_kpp .and. .not. epbl_active) then
         if (.not. present(sf)) then
            call logger%error("vmix_apply_in_stage: KPP requires the surface-flux slot (sf)")
            error stop "vmix_apply_in_stage: use_kpp requires the surface-flux slot (sf)"
         end if
         call vmix_apply_kpp_overlay(grid, vmix, ms, ss, sf)
      end if
      if (epbl_active) then
         if (.not. present(sf)) then
            call logger%error("vmix_apply_in_stage: EPBL requires the surface-flux slot (sf)")
            error stop "vmix_apply_in_stage: EPBL requires the surface-flux slot (sf)"
         end if
         if (refresh_slow) then
            call epbl_compute(grid, epbl, ms, ss, dyn%therm_dt(dt), sf)
         end if
         if (shear_first) then
            call kshear_stage_merge(grid, dyn, vmix, ms, kshear, dt, refresh_slow, metrics)
            call epbl_merge_max_shear(epbl, size(vmix%kt, 1), size(vmix%kt, 2), &
                                      size(vmix%kt, 3), vmix%kv, vmix%kt, &
                                      kshear%kd_int, merge(0.0_wp, kshear%prandtl_turb, kshear%at_vertex))
         else
            call epbl_merge_into_kv_kt(epbl, size(vmix%kt, 1), size(vmix%kt, 2), &
                                       size(vmix%kt, 3), vmix%kv, vmix%kt)
         end if
      end if
      if (kshear_active .and. .not. shear_first) then
         if (refresh_slow) then
            if (kshear%at_vertex) then
               ! Vertex form needs the halo-valid wet masks for the
               ! corner gather; fail-loud inside if metrics is absent.
               if (.not. present(metrics)) then
                  call logger%error("vmix_apply_in_stage: kappa-shear at_vertex "// &
                                    "requires the metrics slot (wet masks)")
                  error stop "vmix_apply_in_stage: at_vertex needs metrics"
               end if
               call kappa_shear_compute(grid, kshear, ms, dyn%therm_dt(dt), &
                                        wet_t=metrics%wet_T, wet_u=metrics%wet_u, &
                                        wet_v=metrics%wet_v)
            else
               call kappa_shear_compute(grid, kshear, ms, dyn%therm_dt(dt))
            end if
         end if
         call kappa_shear_merge_into_kv_kt(kshear, size(vmix%kt, 1), size(vmix%kt, 2), &
                                           size(vmix%kt, 3), vmix%kv, vmix%kt)
      end if
      if (tidal_active) then
         if (refresh_slow) then
            call tidal_mixing_compute(grid, vmix_tidal, ms, dyn%therm_dt(dt))
         end if
         call tidal_mixing_merge_into_kt(vmix_tidal, size(vmix%kt, 1), size(vmix%kt, 2), &
                                         size(vmix%kt, 3), vmix%kv, vmix%kt)
      end if
      if (vd%bbl_mix%enable) then
         ! Law-of-the-wall BBL diffusivity: tracer kt only, additive.
         if (refresh_slow) then
            call bbl_mixing_compute(grid, vd%bbl_mix, ms)
         end if
         call bbl_mixing_merge_into_kt(vd%bbl_mix, size(vmix%kt, 1), size(vmix%kt, 2), &
                                       size(vmix%kt, 3), vmix%kt)
      end if
      call vmix_add_kv_ml_invz2(grid, vmix, ms)
      if (vmix%conv_enable) then
         ! Brunt-Vaisala-triggered convective adjustment.  A CONTRIBUTOR
         ! (max() floor), so it must run BEFORE vmix_assemble -- see the
         ! rdb_ocean_vmix module docstring for the D1-D4 divergences from
         ! MOM6's MOM_CVMix_conv.  Masks against the live BL depth of
         ! whichever surface scheme is active this stage.
         if (epbl_active) then
            call vmix_apply_convection(grid, vmix, ms, epbl%mld)
         else
            call vmix_apply_convection(grid, vmix, ms, vmix%bl_depth)
         end if
      end if
      ! `vmix_split_kd_heat_salt` is NOT a contributor -- it must be
      ! the LAST statement before `vmix_assemble`, always.  Any future
      ! PR adding a kv/kt contributor (e.g. convective adjustment)
      ! inserts ABOVE this line, never below it -- ks is derived from
      ! whatever kt holds at this point, so a contributor placed after
      ! the split silently never reaches ks.
      call vmix_split_kd_heat_salt(grid, vmix, ms)
      ! Single downstream assembly gate: background floors, kv_max/kd_max
      ! ceilings, optional 1-2-1 smoothing, optional negative/NaN guard.
      ! Defaults reproduce the pre-assembly chain bit-for-bit.  Gates kv,
      ! kt, AND ks.  `geolat` rides on the optional metrics slot (the C7
      ! Henyey latitude factor's only spatial input) — forwarded when the
      ! caller threaded metrics through, omitted otherwise.  Omitting it
      ! is safe: vmix_assemble fails loud if `bkgnd_henyey` is on and
      ! geolat is absent, so a caller that forgot cannot silently lose
      ! the latitude factor.
      if (present(metrics)) then
         call vmix_assemble(grid, vmix, ms, geolat=metrics%geolatT)
      else
         call vmix_assemble(grid, vmix, ms)
      end if
      call profiler_stop("ocean_vmix_compute")
   end subroutine vmix_build_coefficients

   subroutine vmix_apply_in_stage(grid, dyn, vmix, vd, ss, bd, ms, dt, stage, sf, epbl, kshear, vmix_tidal, bt_work, &
                                  lambda_top_u, lambda_top_v, cover_u, cover_v, &
                                  apply_tracers, metrics, dt_remnant, bc, &
                                  ice_lam_u, ice_uref_u, ice_lam_v, ice_uref_v, refresh_slow, dt_refresh)
      !! Per-stage vmix closure, KPP overlay, KV_ML_INVZ2, assembly gate and vdiff
      !! dispatch, in one call (`vmix_apply_in_stage`).
      !!
      !! Closure chain (upstream contributors into kv/kt): PP81 interior -> KPP overlay
      !! XOR EPBL merge -> kappa-shear, tidal merges -> KV_ML_INVZ2 -> convective
      !! adjustment -> **vmix_split_kd_heat_salt** (must stay last; derives ks) ->
      !! **vmix_assemble** (the single gate: floors, ceilings, smoothing) -> vdiff.
      !! With `vmix%use_closure` false, vdiff uses its scalar `K_v_*` defaults.  Tracer
      !! vdiff and KPP non-local run only with thermodynamics on and `is_thermo_step()`.
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in), optional :: ice_lam_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: ice_uref_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: ice_lam_v(grid%nx_total, grid%ny_total + 1)
      real(wp), intent(in), optional :: ice_uref_v(grid%nx_total, grid%ny_total + 1)
         !! Implicit ice-ocean drag (`ocean_sea_ice_t%dync%lam_u` ...): rate `lambda` [m/s] and
         !! the reference ocean velocity on the faces, all four or none, forwarded verbatim to
         !! `vdiff_apply_momentum`'s surface-row fold.  Absent (or an unallocated actual) =>
         !! bit-identical.  EXPLICIT SHAPE on every frame, for the reason written out on
         !! `vdiff_apply_momentum`.
      type(ocean_dyn_t), intent(in) :: dyn
      type(ocean_vmix_t), intent(inout) :: vmix
      type(ocean_vdiff_t), intent(inout) :: vd
      type(ocean_surface_stress_t), intent(in) :: ss
      type(ocean_bottom_drag_t), intent(in) :: bd
         !! Bottom-drag slot — supplies the bed-layer Rayleigh-rate field
         !! `lambda_bot_u/v` for the implicit-drag vdiff fold.
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      integer, intent(in) :: stage
         !! RK2 stage (1 or 2): the EPBL/kappa-shear COLUMN SOLVES fire
         !! only at stage 1 of a thermo step (their kd is
         !! stage-invariant by design — recomputing at stage 2 doubled
         !! the closure cost for no accuracy: 19.6%% of GPU time was
         !! kappa-shear at 2x cadence).  The merges still run EVERY
         !! stage (PP81 rewrites kv/kt per stage).
      type(ocean_surface_flux_t), intent(in), optional :: sf
      type(ocean_epbl_t), intent(inout), optional :: epbl
         !! EPBL slot.  When present and enabled, replaces the KPP
         !! overlay (configure enforces the mutual exclusion):
         !! `epbl_compute` refreshes `kd_int` at thermo cadence and
         !! the merge into `vmix%kv` / `vmix%kt` runs every stage
         !! (PP81 rewrites those arrays each stage).
      type(ocean_kappa_shear_t), intent(inout), optional :: kshear
         !! Kappa-shear interior closure slot.  When present and enabled,
         !! `kappa_shear_compute` refreshes `kd_int` at thermo cadence and
         !! the additive merge into `vmix%kv` / `vmix%kt` runs every stage.
         !! Coexists with KPP / EPBL (no mutual exclusion).
      type(ocean_tidal_mixing_t), intent(inout), optional :: vmix_tidal
         !! St-Laurent/Simmons tidal-mixing interior closure slot.  When
         !! present and enabled, `tidal_mixing_compute` refreshes `kd_int`
         !! at thermo cadence and the additive merge into `vmix%kv` /
         !! `vmix%kt` runs every stage.  Coexists with KPP / EPBL /
         !! kappa-shear (no mutual exclusion).
      type(barotropic_workstate_t), intent(inout), optional :: bt_work
         !! The BT-corrector workstate — supplies `visc_rem_u/v` as the
         !! vdiff kernel's OUTPUT.  Present only from `run_stage_split`
         !! (the unsplit path has no BT correction to consume it).  When
         !! present AND `bt_work%bt_visc_rem_producer`, the viscous
         !! remnant γ is (re)computed here, at step 9 of the CURRENT
         !! stage — the next stage's forcing/renorm/bt_rem_from consumers
         !! read it, a one-stage (Δt/2) lag (see the step-9 call site
         !! below).  Absent, or no consumer on, ⇒ no remnant work ⇒
         !! bit-identical.

      real(wp), intent(in), optional :: lambda_top_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: lambda_top_v(grid%nx_total, grid%ny_total + 1)
         !! Ice-shelf top-drag Rayleigh rate (1/s) at u/v faces: the
         !! `ocean_top_drag_t` slot's `lambda_top_u/v`, forwarded to the `k = nz`
         !! fold in `vdiff_apply_momentum`.  Passed as ARRAYS (an absent optional
         !! array may be forwarded; an absent derived type cannot be dereferenced).
         !! Absent, or `vd%implicit_top_drag` off => bit-identical.
         !! EXPLICIT SHAPE, not `(:, :)`: every frame forwarding the optional must
         !! keep the attribute, or gfortran reinstates a speculative pack.
      real(wp), intent(in), optional :: cover_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: cover_v(grid%nx_total, grid%ny_total + 1)
         !! Face ice-cover masks (the OR of the two abutting cells).
         !! Present together with `lambda_top_*`; used to mask the wind
         !! RHS off on covered faces.  Explicit-shape for the same reason.
      logical, intent(in), optional :: apply_tracers
         !! `.false.` = momentum-only: skip the tracer vdiff + KPP
         !! non-local applies regardless of the thermo gate.  The pred_corr
         !! PREDICTOR passes this — MOM6's predictor applies
         !! `vertvisc(up, dt_pred)` to the provisional velocity (so the
         !! spurious grounded-layer accelerations are absorbed BEFORE
         !! continuity forms `u_av`) but never touches tracers.
         !! Default `.true.` = historical.
      type(ocean_metrics_t), intent(in), optional :: metrics
         !! Metrics slot — supplies the halo-valid wet masks
         !! (`wet_T`/`wet_u`/`wet_v`) the kappa-shear VERTEX form's
         !! corner gather needs, and `metrics%geolatT` — the C7 Henyey
         !! latitude factor's only spatial input, forwarded to
         !! `vmix_assemble` (unread when `bkgnd_henyey` is off).
         !! Optional so the split_rk2/legacy call shapes stay valid; both
         !! consumers fail loud when their knob is on and the slot is
         !! absent — `kappa_shear_compute` for `at_vertex`, and
         !! `vmix_assemble` for `bkgnd_henyey`.
      real(wp), intent(in), optional :: dt_remnant
         !! When present and different from the velocity-apply `dt`, build
         !! the viscous remnant in a separate remnant-only call at this
         !! timestep. The predictor uses `dt_vel = pc_be·dt`, while MOM6
         !! builds `vertvisc_remnant` at the outer-step `dt`. When absent,
         !! the remnant is built from the velocity solve's matrix.
         !! See `bt_forcing_visc_rem`'s docstring in
         !! `rdb_barotropic_workstate` for the full call-point mapping.
      type(ocean_bc_state_t), intent(in), optional :: bc
         !! Open-boundary / periodic / tripolar-fold state — forwarded
         !! ONLY so the visc_rem halo refresh (`visc_rem_halo_refresh`)
         !! can re-wrap `bt_work%visc_rem_u/v`'s ghosts after production.
         !! Unread when `do_remnant` is false.

      logical, intent(in), optional :: refresh_slow
         !! Run the once-per-step slow column solves in this call.  Absent =>
         !! `stage == 1`.
      real(wp), intent(in), optional :: dt_refresh
         !! Interval those solves see.  Absent => `dt`.

      logical :: kshear_active, do_remnant, do_refresh
      logical :: do_tracers, vertex_kv, split_remnant, request_remnant
      real(wp) :: dt_slow

      do_refresh = stage == 1
      if (present(refresh_slow)) do_refresh = refresh_slow
      dt_slow = dt
      if (present(dt_refresh)) dt_slow = dt_refresh

      do_tracers = .true.
      if (present(apply_tracers)) do_tracers = apply_tracers
      kshear_active = .false.
      if (present(kshear)) kshear_active = kshear%enable
      ! Vertex kappa-shear routes its viscosity corner->face: the
      ! momentum vdiff gets `kd_corner` as `kv_corner_source` (scaled by
      ! prandtl_turb) and the cell-centred kv merge is suppressed inside
      ! `kappa_shear_merge_into_kv_kt` (MOM6 zeroes the tracer-point
      ! Kv_shear when VERTEX_SHEAR is on — no double-count).
      vertex_kv = .false.
      if (present(kshear)) vertex_kv = kshear_active .and. kshear%at_vertex
      ! Produce fresh viscous remnants whenever any configured consumer
      ! needs them; setup resolves this into `bt_visc_rem_producer`.
      do_remnant = .false.
      if (present(bt_work)) do_remnant = bt_work%bt_visc_rem_producer
      ! The predictor's velocity solve uses pc_be*dt, but the remnant
      ! uses the outer-step dt. Since its matrix depends on timestep and
      ! friction coefficients, not velocity, produce it separately after
      ! the remnant-free velocity solve when those timesteps differ.
      split_remnant = .false.
      if (do_remnant .and. present(dt_remnant)) split_remnant = (dt_remnant /= dt)
      request_remnant = do_remnant .and. .not. split_remnant

      if (vmix%use_closure) then
         ! diabatic_first = .false.: the coefficients are assembled once per
         ! interval, at its end (`apply_deferred_thermo`), and carried; every
         ! dynamics stage after the very first step reuses them.
         if (.not. (dyn%thermo_deferred() .and. dyn%outer_step_count > 0)) then
            call vmix_build_coefficients(grid, dyn, vmix, vd, ss, ms, dt_slow, &
                                         dyn%enable_thermodynamics .and. dyn%is_thermo_step() &
                                         .and. do_refresh .and. .not. dyn%thermo_deferred(), &
                                         sf, epbl, kshear, vmix_tidal, metrics)
         end if
         call profiler_start("ocean_vdiff_apply")
         if (vertex_kv) then
            ! Corner Kv seam: same calls + the corner viscosity source.
            if (request_remnant) then
               call vdiff_apply_momentum(grid, vd, ms, dt, kv_source=vmix%kv, &
                                         tau_u=ss%tau_x, tau_v=ss%tau_y, &
                                         lambda_bot_u=bd%lambda_bot_u, &
                                         lambda_bot_v=bd%lambda_bot_v, rho0=ss%rho0, &
                                         lambda_top_u=lambda_top_u, lambda_top_v=lambda_top_v, &
                                         cover_u=cover_u, cover_v=cover_v, &
                                         visc_rem_u=bt_work%visc_rem_u, visc_rem_v=bt_work%visc_rem_v, &
                                         kv_corner_source=kshear%kd_corner, &
                                         kv_corner_prandtl=kshear%prandtl_turb, &
                                         ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
            else
               call vdiff_apply_momentum(grid, vd, ms, dt, kv_source=vmix%kv, &
                                         tau_u=ss%tau_x, tau_v=ss%tau_y, &
                                         lambda_bot_u=bd%lambda_bot_u, &
                                         lambda_bot_v=bd%lambda_bot_v, rho0=ss%rho0, &
                                         lambda_top_u=lambda_top_u, lambda_top_v=lambda_top_v, &
                                         cover_u=cover_u, cover_v=cover_v, &
                                         kv_corner_source=kshear%kd_corner, &
                                         kv_corner_prandtl=kshear%prandtl_turb, &
                                         ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
            end if
         else if (request_remnant) then
            call vdiff_apply_momentum(grid, vd, ms, dt, kv_source=vmix%kv, &
                                      tau_u=ss%tau_x, tau_v=ss%tau_y, &
                                      lambda_bot_u=bd%lambda_bot_u, &
                                      lambda_bot_v=bd%lambda_bot_v, rho0=ss%rho0, &
                                      lambda_top_u=lambda_top_u, lambda_top_v=lambda_top_v, &
                                      cover_u=cover_u, cover_v=cover_v, &
                                      visc_rem_u=bt_work%visc_rem_u, visc_rem_v=bt_work%visc_rem_v, &
                                      ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
         else
            call vdiff_apply_momentum(grid, vd, ms, dt, kv_source=vmix%kv, &
                                      tau_u=ss%tau_x, tau_v=ss%tau_y, &
                                      lambda_bot_u=bd%lambda_bot_u, &
                                      lambda_bot_v=bd%lambda_bot_v, rho0=ss%rho0, &
                                      lambda_top_u=lambda_top_u, lambda_top_v=lambda_top_v, &
                                      cover_u=cover_u, cover_v=cover_v, &
                                      ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
         end if
         if (do_tracers .and. dyn%enable_thermodynamics .and. dyn%is_thermo_step()) then
            call vdiff_apply_tracers(grid, vd, ms, dyn%therm_dt(dt), &
                                     kt_source=vmix%kt, ks_source=vmix%ks)
            if (vmix%use_kpp) then
               call vmix_apply_nonlocal_tendencies(grid, vmix, ms, dyn%therm_dt(dt))
            end if
         end if
         call profiler_stop("ocean_vdiff_apply")
      else
         call profiler_start("ocean_vdiff_apply")
         if (request_remnant) then
            call vdiff_apply_momentum(grid, vd, ms, dt, &
                                      tau_u=ss%tau_x, tau_v=ss%tau_y, &
                                      lambda_bot_u=bd%lambda_bot_u, &
                                      lambda_bot_v=bd%lambda_bot_v, rho0=ss%rho0, &
                                      lambda_top_u=lambda_top_u, lambda_top_v=lambda_top_v, &
                                      cover_u=cover_u, cover_v=cover_v, &
                                      visc_rem_u=bt_work%visc_rem_u, visc_rem_v=bt_work%visc_rem_v, &
                                      ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
         else
            call vdiff_apply_momentum(grid, vd, ms, dt, &
                                      tau_u=ss%tau_x, tau_v=ss%tau_y, &
                                      lambda_bot_u=bd%lambda_bot_u, &
                                      lambda_bot_v=bd%lambda_bot_v, rho0=ss%rho0, &
                                      lambda_top_u=lambda_top_u, lambda_top_v=lambda_top_v, &
                                      cover_u=cover_u, cover_v=cover_v, &
                                      ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
         end if
         if (do_tracers .and. dyn%enable_thermodynamics .and. dyn%is_thermo_step()) then
            call vdiff_apply_tracers(grid, vd, ms, dyn%therm_dt(dt))
         end if
         call profiler_stop("ocean_vdiff_apply")
      end if
      ! The separate remnant solve refreshes its own halos. Refresh the
      ! fused result here so periodic and fold ghosts also match the
      ! newly produced viscous remnant.
      if (split_remnant) then
         call visc_rem_precompute(grid, bt_work, vmix, vd, ss, bd, ms, dt_remnant, kshear=kshear, &
                                  lambda_top_u=lambda_top_u, lambda_top_v=lambda_top_v, &
                                  cover_u=cover_u, cover_v=cover_v, bc=bc, &
                                  ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
      else if (request_remnant) then
         call visc_rem_halo_refresh(grid, bt_work, bc)
      end if
   end subroutine vmix_apply_in_stage

   subroutine kshear_stage_merge(grid, dyn, vmix, ms, kshear, dt, refresh_slow, metrics)
      !! Kappa-shear refresh (thermo cadence, stage 1) + additive merge into
      !! `vmix%kv/kt`; the `combine="max_shear"` ordering needs it ahead of
      !! the ePBL merge.  Same operations as the in-line kappa-shear block of
      !! `vmix_apply_in_stage`, which stays where it is for "add"/"max".
      type(hgrid_t), intent(in) :: grid
      type(ocean_dyn_t), intent(in) :: dyn
      type(ocean_vmix_t), intent(inout) :: vmix
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_kappa_shear_t), intent(inout) :: kshear
      real(wp), intent(in) :: dt
      logical, intent(in) :: refresh_slow
      type(ocean_metrics_t), intent(in), optional :: metrics

      if (refresh_slow) then
         if (kshear%at_vertex) then
            if (.not. present(metrics)) then
               call logger%error("kshear_stage_merge: kappa-shear at_vertex "// &
                                 "requires the metrics slot (wet masks)")
               error stop "kshear_stage_merge: at_vertex needs metrics"
            end if
            call kappa_shear_compute(grid, kshear, ms, dyn%therm_dt(dt), &
                                     wet_t=metrics%wet_T, wet_u=metrics%wet_u, &
                                     wet_v=metrics%wet_v)
         else
            call kappa_shear_compute(grid, kshear, ms, dyn%therm_dt(dt))
         end if
      end if
      call kappa_shear_merge_into_kv_kt(kshear, size(vmix%kt, 1), size(vmix%kt, 2), &
                                        size(vmix%kt, 3), vmix%kv, vmix%kt)
   end subroutine kshear_stage_merge

   subroutine visc_rem_precompute(grid, bt_work, vmix, vd, ss, bd, ms, dt, kshear, &
                                  lambda_top_u, lambda_top_v, cover_u, cover_v, bc, &
                                  ice_lam_u, ice_uref_u, ice_lam_v, ice_uref_v)
      !! Refresh `bt_work%visc_rem_u/v` from the CURRENT stage state before the
      !! barotropic forcing assembly (PGF_BUG.md §9; MOM6 order: `vertvisc_coef`
      !! runs before `btstep`).  The stage-end producer alone leaves visc_rem at
      !! its init value (1) for the whole first stage, degenerating the rem-weighted
      !! `F_bt` to the plain mean.  Remnant-only vdiff call: builds the matrix the
      !! stage-end solve builds (kv one stage stale, benign) and does NOT touch
      !! velocities.  Includes the vertex kappa-shear Kv source, so the BT corrector
      !! uses the same friction operator as the one applied.
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in), optional :: ice_lam_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: ice_uref_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: ice_lam_v(grid%nx_total, grid%ny_total + 1)
      real(wp), intent(in), optional :: ice_uref_v(grid%nx_total, grid%ny_total + 1)
         !! Implicit ice-ocean drag (`ocean_sea_ice_t%dync%lam_u` ...): rate `lambda` [m/s] and
         !! the reference ocean velocity on the faces, all four or none, forwarded verbatim to
         !! `vdiff_apply_momentum`'s surface-row fold.  Absent (or an unallocated actual) =>
         !! bit-identical.  EXPLICIT SHAPE on every frame, for the reason written out on
         !! `vdiff_apply_momentum`.
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(ocean_vmix_t), intent(in) :: vmix
      type(ocean_vdiff_t), intent(inout) :: vd
      type(ocean_surface_stress_t), intent(in) :: ss
      type(ocean_bottom_drag_t), intent(in) :: bd
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      type(ocean_kappa_shear_t), intent(in), optional :: kshear
         !! Kappa-shear slot; only read when enabled + vertex mode
         !! (supplies the corner Kv source).
      real(wp), intent(in), optional :: lambda_top_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: lambda_top_v(grid%nx_total, grid%ny_total + 1)
         !! Ice-shelf top-drag Rayleigh rate — forwarded so the REMNANT
         !! is built from the same operator the stage-end momentum solve
         !! will build.  A remnant built without a sink the solve has
         !! would weight the barotropic corrector with a friction
         !! operator that is not the one applied.  EXPLICIT SHAPE for the
         !! reason spelled out on `vmix_apply_in_stage`'s twin dummies.
      real(wp), intent(in), optional :: cover_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: cover_v(grid%nx_total, grid%ny_total + 1)
         !! Face ice-cover masks, same reason.
      type(ocean_bc_state_t), intent(in), optional :: bc
         !! Forwarded ONLY for the post-production halo/periodic/fold
         !! refresh of `visc_rem_u/v`, matching the seam refresh after
         !! each MOM6 `vertvisc_remnant` call.

      logical :: vertex_kv

      vertex_kv = .false.
      if (present(kshear)) vertex_kv = kshear%enable .and. kshear%at_vertex

      if (vmix%use_closure) then
         if (vertex_kv) then
            call vdiff_apply_momentum(grid, vd, ms, dt, kv_source=vmix%kv, &
                                      tau_u=ss%tau_x, tau_v=ss%tau_y, &
                                      lambda_bot_u=bd%lambda_bot_u, &
                                      lambda_bot_v=bd%lambda_bot_v, rho0=ss%rho0, &
                                      lambda_top_u=lambda_top_u, lambda_top_v=lambda_top_v, &
                                      cover_u=cover_u, cover_v=cover_v, &
                                      visc_rem_u=bt_work%visc_rem_u, &
                                      visc_rem_v=bt_work%visc_rem_v, &
                                      remnant_only=.true., &
                                      kv_corner_source=kshear%kd_corner, &
                                      kv_corner_prandtl=kshear%prandtl_turb, &
                                      ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
         else
            call vdiff_apply_momentum(grid, vd, ms, dt, kv_source=vmix%kv, &
                                      tau_u=ss%tau_x, tau_v=ss%tau_y, &
                                      lambda_bot_u=bd%lambda_bot_u, &
                                      lambda_bot_v=bd%lambda_bot_v, rho0=ss%rho0, &
                                      lambda_top_u=lambda_top_u, lambda_top_v=lambda_top_v, &
                                      cover_u=cover_u, cover_v=cover_v, &
                                      visc_rem_u=bt_work%visc_rem_u, &
                                      visc_rem_v=bt_work%visc_rem_v, &
                                      remnant_only=.true., &
                                      ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
         end if
      else
         call vdiff_apply_momentum(grid, vd, ms, dt, &
                                   tau_u=ss%tau_x, tau_v=ss%tau_y, &
                                   lambda_bot_u=bd%lambda_bot_u, &
                                   lambda_bot_v=bd%lambda_bot_v, rho0=ss%rho0, &
                                   lambda_top_u=lambda_top_u, lambda_top_v=lambda_top_v, &
                                   cover_u=cover_u, cover_v=cover_v, &
                                   visc_rem_u=bt_work%visc_rem_u, &
                                   visc_rem_v=bt_work%visc_rem_v, &
                                   remnant_only=.true., &
                                   ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
      end if
      ! Match MOM6: refresh visc_rem halos after every production, even
      ! when no optional consumer is enabled. The field starts at 1.0.
      call visc_rem_halo_refresh(grid, bt_work, bc)
   end subroutine visc_rem_precompute

   subroutine visc_rem_halo_refresh(grid, bt_work, bc)
      !! Exchange `bt_work%visc_rem_u/v` face halos right after production (MOM6
      !! `pass_visc_rem`, after each of the three `vertvisc_remnant` calls).
      !! Order: MPI halo, periodic wrap, tripolar fold, as for every seam fill.
      !! `visc_rem` is a POSITIVE SCALAR, not a vector flux, so the fold copies
      !! across the seam (`ocean_fold_wrap_visc_rem`), NOT `ocean_fold_wrap_stress`'s
      !! negate-on-fold contract.  `bc` absent (unit-test call) => wrap and fold
      !! skipped; the halo exchange is unconditional.
      type(hgrid_t), intent(in) :: grid
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(ocean_bc_state_t), intent(in), optional :: bc

      integer :: nz

      nz = size(bt_work%visc_rem_u, 3)

      ! GATED on an actually-decomposed axis (mirrors the `u_av_layer`/
      ! `v_av_layer` seam fill in `run_stage_split`): the halo specifics
      ! take EXPLICIT-SHAPE dummies sized from the comm module's own
      ! `oh_nx_total`/`oh_ny_total`, which a direct unit-test call that
      ! never runs `ocean_halo_init` leaves at 0 — a mis-shaped device
      ! dummy, not a benign no-op, on the GPU build.
      if (ocean_halo_is_decomposed_x() .or. ocean_halo_is_decomposed_y()) then
         call ocean_halo_face_x(bt_work%visc_rem_u, nz)
         call ocean_halo_face_y(bt_work%visc_rem_v, nz)
      end if
      if (.not. present(bc)) return
      if (bc%periodic_x .or. bc%periodic_y) then
         call ocean_periodic_wrap_face_x_3d( &
            bt_work%visc_rem_u, size(bt_work%visc_rem_u, 1), size(bt_work%visc_rem_u, 2), &
            nz, grid%nx_phys, grid%ny_phys, grid%nghost, &
            bc%periodic_x .and. .not. ocean_halo_is_decomposed_x(), &
            bc%periodic_y .and. .not. ocean_halo_is_decomposed_y())
         call ocean_periodic_wrap_face_y_3d( &
            bt_work%visc_rem_v, size(bt_work%visc_rem_v, 1), size(bt_work%visc_rem_v, 2), &
            nz, grid%nx_phys, grid%ny_phys, grid%nghost, &
            bc%periodic_x .and. .not. ocean_halo_is_decomposed_x(), &
            bc%periodic_y .and. .not. ocean_halo_is_decomposed_y())
      end if
      ! Tripolar north-fold seam — periodic-FIRST-fold-SECOND, as above.
      if (bc%north_fold) call ocean_fold_wrap_visc_rem(grid, bc, bt_work%visc_rem_u, bt_work%visc_rem_v)
   end subroutine visc_rem_halo_refresh

   subroutine accel_visc_rem_snapshot(n1, n2, n3, vel, snap)
      !! accel_visc_rem stage-entry snapshot: `snap = vel`, device-side.
      !! Public only for the unit-test suite.  Under `mem:separate` this
      !! `do concurrent` runs on the device-resident arrays in production
      !! (both are mapped on the ocean state); unit tests must map their
      !! own arrays explicitly (`!$acc enter data copyin` / `update self`).
      integer, intent(in) :: n1, n2, n3
      real(wp), intent(in) :: vel(n1, n2, n3)
      real(wp), intent(out) :: snap(n1, n2, n3)
      integer :: i, j, k

      do concurrent(k=1:n3, j=1:n2, i=1:n1)
         snap(i, j, k) = vel(i, j, k)
      end do
   end subroutine accel_visc_rem_snapshot

   subroutine accel_visc_rem_reweight(n1, n2, n3, snap, rem, vel)
      !! accel_visc_rem post-apply reweight: `vel = snap + rem*(vel - snap)`, so
      !! the explicit tendency summed since the snapshot is attenuated by the
      !! per-layer viscous remnant (MOM6 `u = u_init + dt*visc_rem*(CAu+PFu+diffu)`).
      !! Faces with `rem == 1` are SKIPPED, not rewritten: `snap + 1*(vel-snap)` is
      !! not an FP identity, and the skip keeps rem == 1 bitwise inert.  Public only
      !! for the unit-test suite, which must map its own arrays (`mem:separate`).
      integer, intent(in) :: n1, n2, n3
      real(wp), intent(in) :: snap(n1, n2, n3)
      real(wp), intent(in) :: rem(n1, n2, n3)
      real(wp), intent(inout) :: vel(n1, n2, n3)
      integer :: i, j, k

      do concurrent(k=1:n3, j=1:n2, i=1:n1)
         if (rem(i, j, k) /= 1.0_wp) then
            vel(i, j, k) = snap(i, j, k) &
                           + rem(i, j, k)*(vel(i, j, k) - snap(i, j, k))
         end if
      end do
   end subroutine accel_visc_rem_reweight

   pure subroutine apply_maxvel_clamp(ms, maxvel)
      !! Truncate face velocities to `|u| <= maxvel` (MOM6 MAXVEL analogue).
      !! Called once at the end of each outer step, after the RK2 average.  No-op
      !! when `maxvel <= 0`.  Per-component clip with sign preserved, as MOM6's
      !! `if (abs(u) > maxvel) u = sign(maxvel, u)`.
      !!
      !! Not conservative: clipping loses momentum.  Acceptable as a safety net;
      !! when active, conservation is already broken by whatever produced the runaway.
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: maxvel
      integer :: nx_face, ny_uface, nx_vface, ny_face, nz

      if (maxvel <= 0.0_wp) return

      nx_face = size(ms%u_face_x_layer, 1)
      ny_uface = size(ms%u_face_x_layer, 2)
      nx_vface = size(ms%v_face_y_layer, 1)
      ny_face = size(ms%v_face_y_layer, 2)
      nz = ms%nz_ml

      call mvc_clamp_impl(nx_face, ny_uface, nx_vface, ny_face, nz, maxvel, ms%u_face_x_layer, &
                          ms%v_face_y_layer)
   end subroutine apply_maxvel_clamp

   pure subroutine mvc_clamp_impl(nx_face, ny_uface, nx_vface, ny_face, nz, maxvel, u_face_x_layer, &
                                  v_face_y_layer)
      !! Clip loops of `apply_maxvel_clamp`.  Flat explicit-shape impl: indexing
      !! `ms%` components in the loops makes ifx re-map the parent object on every launch.
      integer, intent(in) :: nx_face, ny_uface, nx_vface, ny_face, nz
      real(wp), intent(in) :: maxvel
      real(wp), intent(inout) :: u_face_x_layer(nx_face, ny_uface, nz)
      real(wp), intent(inout) :: v_face_y_layer(nx_vface, ny_face, nz)
      integer :: i, j, k

      ! NaN-safe (pdc 8c2fd674 + 8675b0d4): the ieee_is_finite guard both
      ! (a) leaves a non-finite value untouched (NEVER laundering NaN →
      ! ±maxvel) and (b) blocks nvfortran -fast from lowering the
      ! `if(u>hi)…else if(u<lo)` pair to a NaN-blind min/max clamp on GPU.
      ! Non-finite velocities are zeroed upstream by the truncation's
      ! NaN-catch; this is the second line of defence.
      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_face)
         if (ieee_is_finite(u_face_x_layer(i, j, k))) then
            if (u_face_x_layer(i, j, k) > maxvel) then
               u_face_x_layer(i, j, k) = maxvel
            else if (u_face_x_layer(i, j, k) < -maxvel) then
               u_face_x_layer(i, j, k) = -maxvel
            end if
         end if
      end do
      do concurrent(k=1:nz, j=1:ny_face, i=1:nx_vface)
         if (ieee_is_finite(v_face_y_layer(i, j, k))) then
            if (v_face_y_layer(i, j, k) > maxvel) then
               v_face_y_layer(i, j, k) = maxvel
            else if (v_face_y_layer(i, j, k) < -maxvel) then
               v_face_y_layer(i, j, k) = -maxvel
            end if
         end if
      end do
   end subroutine mvc_clamp_impl

   subroutine apply_velocity_truncation(ms, metrics, dt, cfl_trunc, maxvel, ntrunc_step, &
                                        vanish_tol, n_nanzero, clip_cell_metric, &
                                        nan_i, nan_j, nan_k, nan_is_u, nan_dx, nan_visc_cfl, nu_h)
      !! Post-RK2 velocity housekeeping: advective-CFL truncation (E7), then the
      !! absolute `maxvel` cap.  Once per outer step, after the RK2 average and
      !! before the ALE remap.  Idempotent, in order:
      !!   0. Vanished-layer zero (`vanish_tol > 0`): a u-face with BOTH adjacent
      !!      thicknesses <= `vanish_tol` is zeroed, not counted as a clip.
      !!   1. CFL clip (`cfl_trunc > 0`): `|u|*dt*idx > cfl_trunc` resets to
      !!      `sign(0.9*cfl_trunc/(dt*idx), u)` (relaxed, so it does not re-trip).
      !!   2. maxvel cap (`maxvel > 0`): coarser physical backstop.
      !! The CFL count is a read-only reduction in a separate pass from the masked
      !! write (fused, the write is dropped on cc70; a bare `sum()` returns 0 on GPU).
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_metrics_t), intent(in) :: metrics
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: cfl_trunc
      real(wp), intent(in) :: maxvel
      integer, intent(out) :: ntrunc_step
      real(wp), intent(in), optional :: vanish_tol
         !! When present (> 0): zero both-sided-vanished faces before the
         !! CFL clip.  Absent / 0 ⇒ skip ⇒ bit-identical.

      integer :: nx_uface, ny_uface, nx_vface, ny_vface, nz
      integer :: nx_centre, ny_centre
      integer, intent(out), optional :: n_nanzero
         !! Count of non-finite (NaN/Inf) face velocities zeroed by the
         !! step -1 NaN-catch this call.  A non-finite velocity is a
         !! producer bug (a 0/0 upstream); it MUST be caught here so it
         !! can never launder to ±maxvel (nvfortran lowers the
         !! `if(u>hi)…else if(u<lo)` pair to a NaN-skipping min/max clamp
         !! on GPU ⇒ NaN → -maxvel).  Loud counter — 0 on a healthy run.
      logical, intent(in), optional :: clip_cell_metric
         !! When present AND .true.: the CFL clip bounds each face on the
         !! CELL metric `max(idxT(i-1,j), idxT(i,j))` (v: `idyT`) — the SAME
         !! metric the console panic / `compute_max_cfl` uses — instead of
         !! the face metric `idxCu`/`idyCv` (pdc 6991988f).  Guarantees the
         !! panic-visible CFL is bounded even where the face metric is
         !! anomalous at a grounding face (`|u|·dt·idxCu ≤ cfl_trunc` while
         !! `|u|·dt·idxT > cfl_trunc` — the θ-edge escape; measured at
         !! 1024²/dt=800 as MaxCFL 0.689 sailing past a 0.5 ceiling).
         !! Bit-identical on grids where `idxCu == idxT`.  Absent /
         !! .false. ⇒ face metric ⇒ bit-identical.
      integer, intent(out), optional :: nan_i, nan_j, nan_k
         !! Grid location (local, including ghosts) of the FIRST non-finite
         !! face this call caught, in (k,j,i)-ascending scan order —
         !! actionable in place of the old bare count ("producer 0/0
         !! upstream — investigate"; FINDINGS.md's global-tripolar-aquaplanet
         !! debugging session had nothing better to go on).  0 when
         !! `n_nanzero` is absent/0 (nothing to report) or when none of
         !! these outputs were requested (the search is skipped entirely —
         !! see `nan_dx`/`nan_visc_cfl`).
      logical, intent(out), optional :: nan_is_u
         !! `.true.` if the first non-finite face was a u-face
         !! (`u_face_x_layer`), `.false.` if a v-face. Only meaningful
         !! when `nan_i`/`nan_j`/`nan_k` were actually found (`n_nan > 0`
         !! AND the location search ran).
      real(wp), intent(out), optional :: nan_dx
         !! Local cell size (m) at `(nan_i, nan_j)` — `1/max(idxT(i-1,j),
         !! idxT(i,j))` (v-face: idyT analogue), the SAME cell metric
         !! `clip_cell_metric` uses. Cheap (one extra metrics read at the
         !! single located cell, not a scan) — always computed alongside
         !! the location when a location was found.
      real(wp), intent(out), optional :: nan_visc_cfl
         !! Local viscous CFL `nu_h*dt/nan_dx^2` at the located cell —
         !! only computed when `nu_h` is supplied (the caller's
         !! `ocean_horizontal_viscosity_t%nu_h`); 0 otherwise. Mirrors
         !! `rdb_ocean_stability_audit`'s configure-time check, evaluated
         !! HERE at the exact runtime location the NaN was caught, so a
         !! user reading the message can immediately see whether an
         !! under-resolved viscous CFL is the likely producer.
      real(wp), intent(in), optional :: nu_h
         !! Constant horizontal viscosity (m^2/s), for `nan_visc_cfl`
         !! only. Absent ⇒ `nan_visc_cfl` (if requested) is 0.
      integer :: n_u, n_v, n_nan
      logical :: do_clip_cell
      real(wp) :: vt
      logical :: do_vanish_zero
      logical :: want_nan_loc
      integer(int64) :: lin_u_min, lin_v_min, lin
      integer(int64) :: nxu64, nyu64, nxv64, nyv64

      do_clip_cell = .false.
      if (present(clip_cell_metric)) do_clip_cell = clip_cell_metric
      ntrunc_step = 0
      do_vanish_zero = .false.
      vt = 0.0_wp
      if (present(vanish_tol)) then
         if (vanish_tol > 0.0_wp) then
            do_vanish_zero = .true.
            vt = vanish_tol
         end if
      end if

      ! Step -1: NaN/Inf CATCH (loud, unconditional).  A non-finite face velocity
      ! is NaN-false to the CFL clip and LAUNDERS to +-maxvel in `apply_maxvel_clamp`
      ! (nvfortran lowers that clamp to a NaN-skipping min/max on GPU), then
      ! transports mass at maxvel.  Zero it here, BEFORE clip + maxvel, and count it
      ! explicitly (max-reductions are NaN-blind).  Split count/zero, as for the clip.
      ! Finite fields give 0 non-finite: bit-identical.
      nz = ms%nz_ml
      n_nan = 0
      nx_uface = size(ms%u_face_x_layer, 1)
      ny_uface = size(ms%u_face_x_layer, 2)
      nx_vface = size(ms%v_face_y_layer, 1)
      ny_vface = size(ms%v_face_y_layer, 2)
      call avt_nan_count_impl(nx_uface, ny_uface, nx_vface, ny_vface, nz, ms%u_face_x_layer, &
                              ms%v_face_y_layer, n_nan)
      ! Locate the FIRST non-finite face (min-reduction over an encoded
      ! linear index, k-major) — ONLY when n_nan>0 (something is already
      ! broken) AND the caller actually asked for a location (any of
      ! nan_i/nan_j/nan_k/nan_is_u/nan_dx/nan_visc_cfl present). This is
      ! the per-step-path cost gate: a healthy run (n_nan==0, the
      ! overwhelming common case) never runs this block at all, and a
      ! caller not asking for a location (the legacy call sites) pays
      ! nothing either. MUST run BEFORE the zero-out below — the zeroed
      ! array has nothing left to locate.
      want_nan_loc = present(nan_i) .or. present(nan_j) .or. present(nan_k) .or. &
                     present(nan_is_u) .or. present(nan_dx) .or. present(nan_visc_cfl)
      if (present(nan_i)) nan_i = 0
      if (present(nan_j)) nan_j = 0
      if (present(nan_k)) nan_k = 0
      if (present(nan_is_u)) nan_is_u = .true.
      if (present(nan_dx)) nan_dx = 0.0_wp
      if (present(nan_visc_cfl)) nan_visc_cfl = 0.0_wp
      if (n_nan > 0 .and. want_nan_loc) then
         nxu64 = int(nx_uface, int64)
         nyu64 = int(ny_uface, int64)
         nxv64 = int(nx_vface, int64)
         nyv64 = int(ny_vface, int64)
         call avt_nan_locate_impl(nx_uface, ny_uface, nx_vface, ny_vface, nz, nxu64, nyu64, nxv64, &
                                  nyv64, ms%u_face_x_layer, ms%v_face_y_layer, lin_u_min, lin_v_min)

         block
            integer :: fi, fj, fk
            logical :: found_u
            real(wp) :: idx_local, dx_local
            integer(int64) :: lin_dec, lin_rem

            ! n_nan>0 guarantees at least one of lin_u_min/lin_v_min is a
            ! real (non-huge) encoded index; a tie prefers u.
            found_u = lin_u_min <= lin_v_min
            if (found_u) then
               lin_dec = lin_u_min
               fi = int(mod(lin_dec, nxu64), kind(fi)) + 1
               lin_rem = lin_dec/nxu64
               fj = int(mod(lin_rem, nyu64), kind(fj)) + 1
               fk = int(lin_rem/nyu64, kind(fk)) + 1
            else
               lin_dec = lin_v_min
               fi = int(mod(lin_dec, nxv64), kind(fi)) + 1
               lin_rem = lin_dec/nxv64
               fj = int(mod(lin_rem, nyv64), kind(fj)) + 1
               fk = int(lin_rem/nyv64, kind(fk)) + 1
            end if

            if (present(nan_i)) nan_i = fi
            if (present(nan_j)) nan_j = fj
            if (present(nan_k)) nan_k = fk
            if (present(nan_is_u)) nan_is_u = found_u

            if (present(nan_dx) .or. present(nan_visc_cfl)) then
               ! Host scalar read of metrics%idxT/idyT: SAFE under
               ! mem:separate despite metrics being device-resident —
               ! these are static, `copyin`-once metric arrays (never
               ! re-written after configure_ocean_metrics), so the host
               ! and device copies stay identical for the life of the
               ! run; no `!$acc update self` needed (contrast with a
               ! per-step state array, which would be stale here).
               nx_centre = size(ms%h_layer, 1)
               ny_centre = size(ms%h_layer, 2)
               if (found_u) then
                  idx_local = max(metrics%idxT(max(fi - 1, 1), fj), &
                                  metrics%idxT(min(fi, nx_centre), fj))
               else
                  idx_local = max(metrics%idyT(fi, max(fj - 1, 1)), &
                                  metrics%idyT(fi, min(fj, ny_centre)))
               end if
               dx_local = 0.0_wp
               if (idx_local > 0.0_wp) dx_local = 1.0_wp/idx_local
               if (present(nan_dx)) nan_dx = dx_local
               if (present(nan_visc_cfl)) then
                  if (present(nu_h) .and. dx_local > 0.0_wp) then
                     nan_visc_cfl = nu_h*dt/dx_local**2
                  end if
               end if
            end if
         end block
      end if

      if (n_nan > 0) then
         call avt_nan_zero_impl(nx_uface, ny_uface, nx_vface, ny_vface, nz, ms%u_face_x_layer, &
                                ms%v_face_y_layer)
      end if
      if (present(n_nanzero)) n_nanzero = n_nan

      ! Step 0: zero both-sided-vanished faces (Phase 3, BEFORE CFL clip).
      ! A face zeroed here does NOT increment ntrunc_step (it is not a CFL
      ! clip — it is a diagnostic-clean zero of a face with no real mass).
      ! Data-parallel masked write (no reduction) ⇒ do concurrent with the
      ! both-sided-vanished test folded into the loop mask; mirrors
      ! reset_vanished_layer_velocities.  ms arrays are device-resident.
      if (do_vanish_zero) then
         nx_uface = size(ms%u_face_x_layer, 1)
         ny_uface = size(ms%u_face_x_layer, 2)
         nx_vface = size(ms%v_face_y_layer, 1)
         ny_vface = size(ms%v_face_y_layer, 2)
         nx_centre = size(ms%h_layer, 1)
         ny_centre = size(ms%h_layer, 2)
         nz = ms%nz_ml
         ! u-faces: i straddles centres i-1 and i; safe range i=2..nx_uface-1;
         ! v-faces: j straddles centres j-1 and j; safe range j=2..ny_vface-1.
         ! The same loops as `reset_vanished_layer_velocities`, with tolerance `vt`.
         call rvl_zero_impl(nx_centre, ny_centre, nx_uface, ny_uface, nx_vface, ny_vface, nz, vt, &
                            ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer)
      end if

      if (cfl_trunc > 0.0_wp) then
         nx_uface = size(ms%u_face_x_layer, 1)
         ny_uface = size(ms%u_face_x_layer, 2)
         nx_vface = size(ms%v_face_y_layer, 1)
         ny_vface = size(ms%v_face_y_layer, 2)
         nz = ms%nz_ml
         nx_centre = size(ms%h_layer, 1)
         ny_centre = size(ms%h_layer, 2)
         call avt_cfl_clip_impl(nx_centre, ny_centre, nx_uface, ny_uface, nx_vface, ny_vface, nz, &
                                do_clip_cell, dt, cfl_trunc, metrics%idxT, metrics%idyT, &
                                metrics%idxCu, metrics%idyCv, ms%u_face_x_layer, &
                                ms%v_face_y_layer, n_u, n_v)

         ntrunc_step = n_u + n_v
      end if

      ! Absolute physical backstop (MOM6 MAXVEL); no-op when maxvel <= 0.
      call apply_maxvel_clamp(ms, maxvel)
   end subroutine apply_velocity_truncation

   pure subroutine avt_nan_count_impl(nx_uface, ny_uface, nx_vface, ny_vface, nz, u_face_x_layer, &
                                      v_face_y_layer, n_nan)
      !! Step -1 count of `apply_velocity_truncation`: non-finite face velocities.
      !! Flat explicit-shape impl: indexing `ms%`/`metrics%` components in the loops
      !! makes ifx re-map the parent object on every launch.
      integer, intent(in) :: nx_uface, ny_uface, nx_vface, ny_vface, nz
      real(wp), intent(in) :: u_face_x_layer(nx_uface, ny_uface, nz)
      real(wp), intent(in) :: v_face_y_layer(nx_vface, ny_vface, nz)
      integer, intent(out) :: n_nan
      integer :: i, j, k

      n_nan = 0
      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_uface) reduce(+:n_nan)
         if (.not. ieee_is_finite(u_face_x_layer(i, j, k))) n_nan = n_nan + 1
      end do
      do concurrent(k=1:nz, j=1:ny_vface, i=1:nx_vface) reduce(+:n_nan)
         if (.not. ieee_is_finite(v_face_y_layer(i, j, k))) n_nan = n_nan + 1
      end do
   end subroutine avt_nan_count_impl

   pure subroutine avt_nan_locate_impl(nx_uface, ny_uface, nx_vface, ny_vface, nz, nxu64, nyu64, &
                                       nxv64, nyv64, u_face_x_layer, v_face_y_layer, lin_u_min, &
                                       lin_v_min)
      !! Step -1 locate of `apply_velocity_truncation`: min encoded linear index of
      !! the first non-finite u- and v-face.  Flat explicit-shape impl.
      integer, intent(in) :: nx_uface, ny_uface, nx_vface, ny_vface, nz
      integer(int64), intent(in) :: nxu64, nyu64, nxv64, nyv64
      real(wp), intent(in) :: u_face_x_layer(nx_uface, ny_uface, nz)
      real(wp), intent(in) :: v_face_y_layer(nx_vface, ny_vface, nz)
      integer(int64), intent(out) :: lin_u_min, lin_v_min
      integer :: i, j, k

      lin_u_min = huge(1_int64)
      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_uface) reduce(min:lin_u_min)
         if (.not. ieee_is_finite(u_face_x_layer(i, j, k))) then
            lin_u_min = min(lin_u_min, &
                            (int(k - 1, int64)*nyu64 + int(j - 1, int64))*nxu64 + int(i - 1, int64))
         end if
      end do
      lin_v_min = huge(1_int64)
      do concurrent(k=1:nz, j=1:ny_vface, i=1:nx_vface) reduce(min:lin_v_min)
         if (.not. ieee_is_finite(v_face_y_layer(i, j, k))) then
            lin_v_min = min(lin_v_min, &
                            (int(k - 1, int64)*nyv64 + int(j - 1, int64))*nxv64 + int(i - 1, int64))
         end if
      end do
   end subroutine avt_nan_locate_impl

   pure subroutine avt_nan_zero_impl(nx_uface, ny_uface, nx_vface, ny_vface, nz, u_face_x_layer, &
                                     v_face_y_layer)
      !! Step -1 zero of `apply_velocity_truncation`: non-finite faces -> 0.
      !! Flat explicit-shape impl.
      integer, intent(in) :: nx_uface, ny_uface, nx_vface, ny_vface, nz
      real(wp), intent(inout) :: u_face_x_layer(nx_uface, ny_uface, nz)
      real(wp), intent(inout) :: v_face_y_layer(nx_vface, ny_vface, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_uface)
         if (.not. ieee_is_finite(u_face_x_layer(i, j, k))) u_face_x_layer(i, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, j=1:ny_vface, i=1:nx_vface)
         if (.not. ieee_is_finite(v_face_y_layer(i, j, k))) v_face_y_layer(i, j, k) = 0.0_wp
      end do
   end subroutine avt_nan_zero_impl

   pure subroutine avt_cfl_clip_impl(nx_centre, ny_centre, nx_uface, ny_uface, nx_vface, ny_vface, &
                                     nz, do_clip_cell, dt, cfl_trunc, idxT, idyT, idxCu, idyCv, &
                                     u_face_x_layer, v_face_y_layer, n_u, n_v)
      !! Step 1 CFL count + clip of `apply_velocity_truncation`.  Flat explicit-shape
      !! impl: indexing derived-type components in the loop makes ifx re-map the parent
      !! per launch.
      integer, intent(in) :: nx_centre, ny_centre, nx_uface, ny_uface, nx_vface, ny_vface, nz
      logical, intent(in) :: do_clip_cell
      real(wp), intent(in) :: dt, cfl_trunc
      real(wp), intent(in) :: idxT(nx_centre, ny_centre), idyT(nx_centre, ny_centre)
      real(wp), intent(in) :: idxCu(nx_uface, ny_uface), idyCv(nx_vface, ny_vface)
      real(wp), intent(inout) :: u_face_x_layer(nx_uface, ny_uface, nz)
      real(wp), intent(inout) :: v_face_y_layer(nx_vface, ny_vface, nz)
      integer, intent(out) :: n_u, n_v
      real(wp), parameter :: CFL_TRUNC_RELAX = 0.9_wp
         !! MOM6 relaxation factor: clip to 90% of the threshold so the
         !! clipped face stays sub-threshold and does not re-trip.
      integer :: i, j, k
      real(wp) :: idx_use, idy_use

      n_u = 0
      n_v = 0

      ! u-faces (Cu): clip in TWO passes: a read-only COUNT reduction, then a
      ! masked-write `do concurrent` CLIP.  A conditional write fused into an
      ! `!$acc parallel loop reduction` silently fails to land on cc70.  Both
      ! passes read the ORIGINAL u.  Clip metric: face idxCu, or the CELL metric
      ! max(idxT(i-1), idxT(i)) under clip_cell_metric (identical on idxCu == idxT).
      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_uface) local(idx_use) reduce(+:n_u)
         if (do_clip_cell) then
            idx_use = max(idxT(max(i - 1, 1), j), &
                          idxT(min(i, nx_centre), j))
         else
            idx_use = idxCu(i, j)
         end if
         if (abs(u_face_x_layer(i, j, k))*dt*idx_use > cfl_trunc) then
            n_u = n_u + 1
         end if
      end do
      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_uface) local(idx_use)
         if (do_clip_cell) then
            idx_use = max(idxT(max(i - 1, 1), j), &
                          idxT(min(i, nx_centre), j))
         else
            idx_use = idxCu(i, j)
         end if
         if (abs(u_face_x_layer(i, j, k))*dt*idx_use > cfl_trunc) then
            u_face_x_layer(i, j, k) = sign( &
                                      CFL_TRUNC_RELAX*cfl_trunc/(dt*idx_use), &
                                      u_face_x_layer(i, j, k))
         end if
      end do

      ! v-faces (Cv): same two-pass split as the u-faces above.
      do concurrent(k=1:nz, j=1:ny_vface, i=1:nx_vface) local(idy_use) reduce(+:n_v)
         if (do_clip_cell) then
            idy_use = max(idyT(i, max(j - 1, 1)), &
                          idyT(i, min(j, ny_centre)))
         else
            idy_use = idyCv(i, j)
         end if
         if (abs(v_face_y_layer(i, j, k))*dt*idy_use > cfl_trunc) then
            n_v = n_v + 1
         end if
      end do
      do concurrent(k=1:nz, j=1:ny_vface, i=1:nx_vface) local(idy_use)
         if (do_clip_cell) then
            idy_use = max(idyT(i, max(j - 1, 1)), &
                          idyT(i, min(j, ny_centre)))
         else
            idy_use = idyCv(i, j)
         end if
         if (abs(v_face_y_layer(i, j, k))*dt*idy_use > cfl_trunc) then
            v_face_y_layer(i, j, k) = sign( &
                                      CFL_TRUNC_RELAX*cfl_trunc/(dt*idy_use), &
                                      v_face_y_layer(i, j, k))
         end if
      end do
   end subroutine avt_cfl_clip_impl

   pure subroutine save_state(ms)
      !! Copy h_layer, u_face_x_layer, v_face_y_layer into the *_0
      !! save buffers on the multilayer state.  Per-tracer c is
      !! saved by the caller via copy_field_3d (the registry has to
      !! be walked on the host).
      type(multilayer_state_t), intent(inout) :: ms
      integer :: nx, ny, nz, nx_face, ny_uface, nx_vface, ny_face

      nx = size(ms%h_layer, 1)
      ny = size(ms%h_layer, 2)
      nz = ms%nz_ml
      nx_face = size(ms%u_face_x_layer, 1)
      ny_uface = size(ms%u_face_x_layer, 2)
      nx_vface = size(ms%v_face_y_layer, 1)
      ny_face = size(ms%v_face_y_layer, 2)

      call svs_save_impl(nx, ny, nz, nx_face, ny_uface, nx_vface, ny_face, ms%h_layer, &
                         ms%u_face_x_layer, ms%v_face_y_layer, ms%h_layer0, ms%u_face_x_layer0, &
                         ms%v_face_y_layer0)
   end subroutine save_state

   pure subroutine svs_save_impl(nx, ny, nz, nx_face, ny_uface, nx_vface, ny_face, h_layer, &
                                 u_face_x_layer, v_face_y_layer, h_layer0, u_face_x_layer0, &
                                 v_face_y_layer0)
      !! Copy loops of `save_state`.  Flat explicit-shape impl: indexing `ms%`
      !! components in the loops makes ifx re-map the parent object on every launch.
      integer, intent(in) :: nx, ny, nz, nx_face, ny_uface, nx_vface, ny_face
      real(wp), intent(in) :: h_layer(nx, ny, nz), u_face_x_layer(nx_face, ny_uface, nz)
      real(wp), intent(in) :: v_face_y_layer(nx_vface, ny_face, nz)
      real(wp), intent(inout) :: h_layer0(nx, ny, nz), u_face_x_layer0(nx_face, ny_uface, nz)
      real(wp), intent(inout) :: v_face_y_layer0(nx_vface, ny_face, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         h_layer0(i, j, k) = h_layer(i, j, k)
      end do
      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_face)
         u_face_x_layer0(i, j, k) = u_face_x_layer(i, j, k)
      end do
      do concurrent(k=1:nz, j=1:ny_face, i=1:nx_vface)
         v_face_y_layer0(i, j, k) = v_face_y_layer(i, j, k)
      end do
   end subroutine svs_save_impl

   pure subroutine restore_state(ms)
      !! Copy the *_0 save buffers back into h_layer / u_face_x_layer /
      !! v_face_y_layer — the pred_corr between-stage reset (SPEC §2): the
      !! predictor's provisional up/vp/hp are DISCARDED (only u_av/v_av/
      !! h_av survive it), and the corrector advances from u^n / h^n.
      !! Tracers are untouched by the predictor (TR_MODE_NONE + no
      !! thermodynamics), so no tracer restore is needed.
      type(multilayer_state_t), intent(inout) :: ms
      integer :: nx, ny, nz, nx_face, ny_uface, nx_vface, ny_face

      nx = size(ms%h_layer, 1)
      ny = size(ms%h_layer, 2)
      nz = ms%nz_ml
      nx_face = size(ms%u_face_x_layer, 1)
      ny_uface = size(ms%u_face_x_layer, 2)
      nx_vface = size(ms%v_face_y_layer, 1)
      ny_face = size(ms%v_face_y_layer, 2)

      call rst_restore_impl(nx, ny, nz, nx_face, ny_uface, nx_vface, ny_face, ms%h_layer0, &
                            ms%u_face_x_layer0, ms%v_face_y_layer0, ms%h_layer, ms%u_face_x_layer, &
                            ms%v_face_y_layer)
   end subroutine restore_state

   pure subroutine rst_restore_impl(nx, ny, nz, nx_face, ny_uface, nx_vface, ny_face, h_layer0, &
                                    u_face_x_layer0, v_face_y_layer0, h_layer, u_face_x_layer, &
                                    v_face_y_layer)
      !! Copy loops of `restore_state`.  Flat explicit-shape impl (see `svs_save_impl`).
      integer, intent(in) :: nx, ny, nz, nx_face, ny_uface, nx_vface, ny_face
      real(wp), intent(in) :: h_layer0(nx, ny, nz), u_face_x_layer0(nx_face, ny_uface, nz)
      real(wp), intent(in) :: v_face_y_layer0(nx_vface, ny_face, nz)
      real(wp), intent(inout) :: h_layer(nx, ny, nz), u_face_x_layer(nx_face, ny_uface, nz)
      real(wp), intent(inout) :: v_face_y_layer(nx_vface, ny_face, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         h_layer(i, j, k) = h_layer0(i, j, k)
      end do
      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_face)
         u_face_x_layer(i, j, k) = u_face_x_layer0(i, j, k)
      end do
      do concurrent(k=1:nz, j=1:ny_face, i=1:nx_vface)
         v_face_y_layer(i, j, k) = v_face_y_layer0(i, j, k)
      end do
   end subroutine rst_restore_impl

   subroutine ocean_accumulate_mass_out(ms, flux_h_layer, areaT, nghost, dt, weight)
      !! Accumulate the net mass (kg) that left the domain this RK stage into
      !! `ms%mass_out`.  `flux_h_layer` is the total horizontal divergence
      !! (`h_layer -= dt·flux_h_layer`), so `-Σ_interior(−flux_h_layer)·areaT`
      !! is the boundary outflux (interior faces telescope — divergence
      !! theorem), and it is the SAME field the thickness update consumes, so
      !! with the RK2 stage weight this closes the mass budget to round-off.
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: flux_h_layer(:, :, :)
      real(wp), intent(in) :: areaT(:, :)
      integer, intent(in) :: nghost
      real(wp), intent(in) :: dt, weight
      integer :: i, j, k, nz, nx, ny, i_lo, i_hi, j_lo, j_hi
      real(wp) :: acc
      integer(int64) :: e1, e2, e3, e4, e5, e6, epoison, d1, d2, d3, d4, d5, d6, dpoison
      integer(int64) :: slab_e(EFP_DIGITS)
      real(real64) :: val, scale, colsum

      nx = min(size(flux_h_layer, 1), size(areaT, 1))
      ny = min(size(flux_h_layer, 2), size(areaT, 2))
      nz = size(flux_h_layer, 3)
      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      acc = 0.0_wp
      ! acc-kept: assumed-shape dummy flux_h_layer/areaT (dc-assumed-shape)
      !$acc parallel loop collapse(3) reduction(+:acc) present(flux_h_layer, areaT)
      do k = 1, nz
         do j = j_lo, j_hi
            do i = i_lo, i_hi
               acc = acc + flux_h_layer(i, j, k)*areaT(i, j)
            end do
         end do
      end do
      ! h_layer -= dt·flux_h_layer ⇒ mass change = −dt·ρ·Σ; outflux (positive
      ! = leaving) is its negative.
      ms%mass_out = ms%mass_out + weight*dt*RHO_WATER*acc
      ms%mass_out_tracked = .true.
      if (ms%mass_out_efp_on) then
         ! Order-invariant twin.  Each COLUMN's contribution is formed in a
         ! fixed k order (the same on every decomposition), decomposed into
         ! fixed-point bins, and the bins added exactly -- one 2-D reduction
         ! per call, so the running sum depends on neither the decomposition
         ! nor the reduction order.
         scale = real(weight*dt*RHO_WATER, real64)
         e1 = 0_int64
         e2 = 0_int64
         e3 = 0_int64
         e4 = 0_int64
         e5 = 0_int64
         e6 = 0_int64
         epoison = 0_int64
         ! acc-kept: EFP reproducing-sum path, left exactly as-is + assumed-shape dummy
         !$acc parallel loop collapse(2) reduction(+:e1,e2,e3,e4,e5,e6,epoison) &
         !$acc&  private(val, colsum, d1, d2, d3, d4, d5, d6, dpoison) present(flux_h_layer, areaT)
         do j = j_lo, j_hi
            do i = i_lo, i_hi
               colsum = 0.0_real64
               !$acc loop seq
               do k = 1, nz
                  colsum = colsum + real(flux_h_layer(i, j, k), real64)
               end do
               val = scale*colsum*real(areaT(i, j), real64)
               call efp_decompose_impl(val, d1, d2, d3, d4, d5, d6, dpoison)
               e1 = e1 + d1
               e2 = e2 + d2
               e3 = e3 + d3
               e4 = e4 + d4
               e5 = e5 + d5
               e6 = e6 + d6
               epoison = epoison + dpoison
            end do
         end do
         slab_e = [e1, e2, e3, e4, e5, e6]
         call efp_carry(slab_e)
         ms%mass_out_efp = ms%mass_out_efp + slab_e
         ms%mass_out_efp_poison = ms%mass_out_efp_poison + epoison
         call efp_carry(ms%mass_out_efp)
      end if
   end subroutine ocean_accumulate_mass_out

   pure subroutine rk2_average(ms)
      !! State <- 0.5 * (state_0 + state) for h_layer, u_face_x_layer,
      !! v_face_y_layer.  Tracer averages are done by the caller.
      type(multilayer_state_t), intent(inout) :: ms
      integer :: nx, ny, nz, nx_face, ny_uface, nx_vface, ny_face

      nx = size(ms%h_layer, 1)
      ny = size(ms%h_layer, 2)
      nz = ms%nz_ml
      nx_face = size(ms%u_face_x_layer, 1)
      ny_uface = size(ms%u_face_x_layer, 2)
      nx_vface = size(ms%v_face_y_layer, 1)
      ny_face = size(ms%v_face_y_layer, 2)

      call rka_average_impl(nx, ny, nz, nx_face, ny_uface, nx_vface, ny_face, ms%h_layer0, &
                            ms%u_face_x_layer0, ms%v_face_y_layer0, ms%h_layer, ms%u_face_x_layer, &
                            ms%v_face_y_layer)
   end subroutine rk2_average

   pure subroutine rka_average_impl(nx, ny, nz, nx_face, ny_uface, nx_vface, ny_face, h_layer0, &
                                    u_face_x_layer0, v_face_y_layer0, h_layer, u_face_x_layer, &
                                    v_face_y_layer)
      !! Averaging loops of `rk2_average`.  Flat explicit-shape impl (see `svs_save_impl`).
      integer, intent(in) :: nx, ny, nz, nx_face, ny_uface, nx_vface, ny_face
      real(wp), intent(in) :: h_layer0(nx, ny, nz), u_face_x_layer0(nx_face, ny_uface, nz)
      real(wp), intent(in) :: v_face_y_layer0(nx_vface, ny_face, nz)
      real(wp), intent(inout) :: h_layer(nx, ny, nz), u_face_x_layer(nx_face, ny_uface, nz)
      real(wp), intent(inout) :: v_face_y_layer(nx_vface, ny_face, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         h_layer(i, j, k) = 0.5_wp*(h_layer0(i, j, k) + h_layer(i, j, k))
      end do
      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_face)
         u_face_x_layer(i, j, k) = 0.5_wp*(u_face_x_layer0(i, j, k) + &
                                           u_face_x_layer(i, j, k))
      end do
      do concurrent(k=1:nz, j=1:ny_face, i=1:nx_vface)
         v_face_y_layer(i, j, k) = 0.5_wp*(v_face_y_layer0(i, j, k) + &
                                           v_face_y_layer(i, j, k))
      end do
   end subroutine rka_average_impl

   pure subroutine mask_layer_velocities(grid, metrics, ms, bt_work)
      !! Zero the per-layer face velocities at land faces (spec §14 C4, MOM6
      !! `up = mask2dCu*(u+dt*accel)`).  Once per RK2 stage, after `apply_bt_correction`
      !! and inside the RK2 average, so no land-face velocity is re-ingested (a slow
      !! conservation leak).  All-wet is a literal no-op.
      !!
      !! With `bt_work` and wet/dry on, the DYNAMIC bed-blocking mask (`wd_open_u/v`)
      !! composes multiplicatively, so rewetting starts from rest.  With
      !! `[vcoord] zfixed_closed_faces`, the z-level mask `metrics%open_u/v` composes
      !! too and runs after `apply_bt_correction`, so a barotropic increment cannot
      !! survive at a closed face.  Knobs off give the original loops.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(multilayer_state_t), intent(inout) :: ms
      type(barotropic_workstate_t), intent(in), optional :: bt_work
      integer :: nz, nx_face, ny_uface, nx_vface, ny_face
      logical :: wd_on

      nz = ms%nz_ml
      nx_face = size(ms%u_face_x_layer, 1)
      ny_uface = size(ms%u_face_x_layer, 2)
      nx_vface = size(ms%v_face_y_layer, 1)
      ny_face = size(ms%v_face_y_layer, 2)
      wd_on = .false.
      if (present(bt_work)) wd_on = bt_work%wetdry_enable

      if (wd_on) then
         call mlv_wetdry_impl(nx_face, ny_uface, nx_vface, ny_face, nz, metrics%wet_u, &
                              metrics%wet_v, bt_work%wd_open_u, bt_work%wd_open_v, &
                              ms%u_face_x_layer, ms%v_face_y_layer)
      else
         call mlv_wet_impl(nx_face, ny_uface, nx_vface, ny_face, nz, metrics%wet_u, &
                           metrics%wet_v, ms%u_face_x_layer, ms%v_face_y_layer)
      end if

      ! z-level closed faces: a SEPARATE host-gated pass, not folded into
      ! the branches above, so neither the all-wet nor the wet/dry loop
      ! changes textually when the knob is off.
      if (metrics%use_closed_faces) then
         call mlv_closed_impl(nx_face, ny_uface, nx_vface, ny_face, nz, metrics%open_u, &
                              metrics%open_v, ms%u_face_x_layer, ms%v_face_y_layer)
      end if
   end subroutine mask_layer_velocities

   pure subroutine mlv_wetdry_impl(nx_face, ny_uface, nx_vface, ny_face, nz, wet_u, wet_v, &
                                   wd_open_u, wd_open_v, u_face_x_layer, v_face_y_layer)
      !! Wet/dry branch of `mask_layer_velocities`.  Flat explicit-shape impl: indexing
      !! `ms%`/`metrics%`/`bt_work%` components makes ifx re-map the parent per launch.
      integer, intent(in) :: nx_face, ny_uface, nx_vface, ny_face, nz
      real(wp), intent(in) :: wet_u(nx_face, ny_uface), wet_v(nx_vface, ny_face)
      real(wp), intent(in) :: wd_open_u(nx_face, ny_uface), wd_open_v(nx_vface, ny_face)
      real(wp), intent(inout) :: u_face_x_layer(nx_face, ny_uface, nz)
      real(wp), intent(inout) :: v_face_y_layer(nx_vface, ny_face, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_face)
         u_face_x_layer(i, j, k) = wet_u(i, j)* &
                                   wd_open_u(i, j)* &
                                   u_face_x_layer(i, j, k)
      end do
      do concurrent(k=1:nz, j=1:ny_face, i=1:nx_vface)
         v_face_y_layer(i, j, k) = wet_v(i, j)* &
                                   wd_open_v(i, j)* &
                                   v_face_y_layer(i, j, k)
      end do
   end subroutine mlv_wetdry_impl

   pure subroutine mlv_wet_impl(nx_face, ny_uface, nx_vface, ny_face, nz, wet_u, wet_v, &
                                u_face, v_face)
      !! Static land mask `u *= wet_u`, `v *= wet_v` for `mask_layer_velocities`
      !! (layer velocities) and `mask_time_mean_velocities` (`u_av`/`v_av`).
      !! Flat explicit-shape impl (see `mlv_wetdry_impl`).
      integer, intent(in) :: nx_face, ny_uface, nx_vface, ny_face, nz
      real(wp), intent(in) :: wet_u(nx_face, ny_uface), wet_v(nx_vface, ny_face)
      real(wp), intent(inout) :: u_face(nx_face, ny_uface, nz), v_face(nx_vface, ny_face, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_face)
         u_face(i, j, k) = wet_u(i, j)*u_face(i, j, k)
      end do
      do concurrent(k=1:nz, j=1:ny_face, i=1:nx_vface)
         v_face(i, j, k) = wet_v(i, j)*v_face(i, j, k)
      end do
   end subroutine mlv_wet_impl

   pure subroutine mlv_closed_impl(nx_face, ny_uface, nx_vface, ny_face, nz, open_u, open_v, &
                                   u_face, v_face)
      !! z-level closed-face mask `u *= open_u`, `v *= open_v` for `mask_layer_velocities`
      !! and `mask_time_mean_velocities`.  Call only under `use_closed_faces`
      !! (otherwise `open_u/v` are `(1,1,1)` placeholders).  Flat explicit-shape impl.
      integer, intent(in) :: nx_face, ny_uface, nx_vface, ny_face, nz
      real(wp), intent(in) :: open_u(nx_face, ny_uface, nz), open_v(nx_vface, ny_face, nz)
      real(wp), intent(inout) :: u_face(nx_face, ny_uface, nz), v_face(nx_vface, ny_face, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_face)
         u_face(i, j, k) = open_u(i, j, k)* &
                           u_face(i, j, k)
      end do
      do concurrent(k=1:nz, j=1:ny_face, i=1:nx_vface)
         v_face(i, j, k) = open_v(i, j, k)* &
                           v_face(i, j, k)
      end do
   end subroutine mlv_closed_impl

   pure subroutine mask_time_mean_velocities(metrics, ms, bt_work)
      !! Apply the land contract of `mask_layer_velocities` — static
      !! `wet_u`/`wet_v`, times the z-level `open_u`/`open_v` when
      !! `zfixed_closed_faces` is on — to the `pred_corr` time-mean
      !! velocities `u_av`/`v_av`.  Called on the step-0 seed: the
      !! renormaliser's `u_cor`, their only other writer, never writes a
      !! masked face, so what the seed leaves there is what every later
      !! step reads.  With `bt_work` and wet/dry on, the moving `wd_open_u/v`
      !! composes too, so that run calls this after every continuity solve.
      type(ocean_metrics_t), intent(in) :: metrics
      type(multilayer_state_t), intent(inout) :: ms
      type(barotropic_workstate_t), intent(in), optional :: bt_work
      integer :: nz, nx_face, ny_uface, nx_vface, ny_face
      logical :: wd_on

      wd_on = .false.
      if (present(bt_work)) wd_on = bt_work%wetdry_enable
      nz = ms%nz_ml
      nx_face = size(ms%u_av_layer, 1)
      ny_uface = size(ms%u_av_layer, 2)
      nx_vface = size(ms%v_av_layer, 1)
      ny_face = size(ms%v_av_layer, 2)
      if (wd_on) then
         call mlv_wetdry_impl(nx_face, ny_uface, nx_vface, ny_face, nz, metrics%wet_u, &
                              metrics%wet_v, bt_work%wd_open_u, bt_work%wd_open_v, &
                              ms%u_av_layer, ms%v_av_layer)
      else
         call mlv_wet_impl(nx_face, ny_uface, nx_vface, ny_face, nz, metrics%wet_u, metrics%wet_v, &
                           ms%u_av_layer, ms%v_av_layer)
      end if
      if (metrics%use_closed_faces) then
         call mlv_closed_impl(nx_face, ny_uface, nx_vface, ny_face, nz, metrics%open_u, &
                              metrics%open_v, ms%u_av_layer, ms%v_av_layer)
      end if
   end subroutine mask_time_mean_velocities

   pure subroutine reset_vanished_layer_velocities(ms, vanish_tol)
      !! Zero the per-layer face velocity where BOTH adjacent centre-cell thicknesses
      !! are <= `vanish_tol` (`isopycnal_vanish_tol(angstrom_h)`).  A face with one
      !! massive side is LEFT UNTOUCHED: that flux may be re-wetting a thin layer at
      !! a grounding front, and zeroing it would create a spurious vorticity dipole.
      !! Idempotent with the Phase-3 CFL truncation.  Plain `do concurrent`, pure,
      !! explicit dims before arrays (mirrors `mask_layer_velocities`).
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: vanish_tol
      integer :: nz, nx_face, ny_uface, nx_vface, ny_face
      integer :: nx_centre, ny_centre

      nz = ms%nz_ml
      nx_centre = size(ms%h_layer, 1)
      ny_centre = size(ms%h_layer, 2)
      nx_face = size(ms%u_face_x_layer, 1)
      ny_uface = size(ms%u_face_x_layer, 2)
      nx_vface = size(ms%v_face_y_layer, 1)
      ny_face = size(ms%v_face_y_layer, 2)

      call rvl_zero_impl(nx_centre, ny_centre, nx_face, ny_uface, nx_vface, ny_face, nz, vanish_tol, &
                         ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer)
   end subroutine reset_vanished_layer_velocities

   pure subroutine rvl_zero_impl(nx_centre, ny_centre, nx_face, ny_uface, nx_vface, ny_face, nz, &
                                 vanish_tol, h_layer, u_face_x_layer, v_face_y_layer)
      !! Both-sided-vanished face zero of `reset_vanished_layer_velocities`.  Flat
      !! explicit-shape impl: indexing `ms%` components in the loops makes ifx
      !! re-map the parent object on every launch.
      integer, intent(in) :: nx_centre, ny_centre, nx_face, ny_uface, nx_vface, ny_face, nz
      real(wp), intent(in) :: vanish_tol
      real(wp), intent(in) :: h_layer(nx_centre, ny_centre, nz)
      real(wp), intent(inout) :: u_face_x_layer(nx_face, ny_uface, nz)
      real(wp), intent(inout) :: v_face_y_layer(nx_vface, ny_face, nz)
      integer :: i, j, k

      ! u-face at (i,j,k) straddles centres (i-1,j,k) and (i,j,k).
      ! Skip outermost columns (i=1 and i=nx_face) which are ghost/wall
      ! faces — their adjacent interior index would be out of range.
      ! Safe inner range: i=2..nx_face-1 (both i-1 and i are in 1..nx_centre).
      ! Both-sided-vanished test as an inner `if`, not a DC mask — masked
      ! headers fail tools/dc_audit.py --strict.
      do concurrent(k=1:nz, j=1:ny_uface, i=2:nx_face - 1)
         if (max(h_layer(i - 1, j, k), h_layer(i, j, k)) <= vanish_tol) then
            u_face_x_layer(i, j, k) = 0.0_wp
         end if
      end do

      ! v-face at (i,j,k) straddles centres (i,j-1,k) and (i,j,k).
      ! Safe inner range: j=2..ny_face-1.
      do concurrent(k=1:nz, j=2:ny_face - 1, i=1:nx_vface)
         if (max(h_layer(i, j - 1, k), h_layer(i, j, k)) <= vanish_tol) then
            v_face_y_layer(i, j, k) = 0.0_wp
         end if
      end do
   end subroutine rvl_zero_impl

   pure subroutine copy_field_3d(src, dst, nx, ny, nz)
      !! src -> dst flat copy on the device.  Bare-array shim avoids
      !! the deep struct deref inside do-concurrent (tracer c lives
      !! in an array-of-derived-types registry).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in)  :: src(nx, ny, nz)
      real(wp), intent(out) :: dst(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         dst(i, j, k) = src(i, j, k)
      end do
   end subroutine copy_field_3d

   pure subroutine dyn_copy_2d_impl(nx, ny, src, dst)
      !! src -> dst flat 2-D copy for `run_stage`, `run_stage_split` and
      !! `ocean_dyn_step_split` (shelf stress, `p_top`, barotropic snapshots):
      !! explicit-shape, so ifx does not re-map the parent object per launch.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: src(nx, ny)
      real(wp), intent(inout) :: dst(nx, ny)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         dst(i, j) = src(i, j)
      end do
   end subroutine dyn_copy_2d_impl

   pure subroutine dss_p_top_ice_impl(nx, ny, p_ice_ref, p_surf, p_top)
      !! Cavity branch of the `ocean_dyn_step_split` `p_top` refresh: ice load plus
      !! surface pressure.  Flat explicit-shape impl; call only under `use_cavity`
      !! (otherwise `p_ice_ref` is a `(1,1)` placeholder).
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: p_ice_ref(nx, ny), p_surf(nx, ny)
      real(wp), intent(inout) :: p_top(nx, ny)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         p_top(i, j) = p_ice_ref(i, j) + p_surf(i, j)
      end do
   end subroutine dss_p_top_ice_impl

   pure subroutine rk2_average_conc_3d(h_saved, c_saved, h_cur, c_cur, nx, ny, nz)
      !! SSP-RK2 average of a tracer CONCENTRATION, mass-weighted:
      !! `c <- (h0·c0 + h1·c1)/(h0 + h1)`, with `(h0, c0)` the step-entry
      !! save and `(h1, c1)` the stage-2 result.  It must run BEFORE
      !! `rk2_average` averages `h_layer` (it reads the un-averaged pair).
      !! This is the ratio of the averaged content to the averaged thickness,
      !! and a convex combination of `c0` and `c1`, so a uniform field stays
      !! uniform.  A column pair with no water
      !! (`h0 + h1 <= H_DIV_EPS`) keeps `c1`.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_saved(nx, ny, nz), c_saved(nx, ny, nz)
      real(wp), intent(in) :: h_cur(nx, ny, nz)
      real(wp), intent(inout) :: c_cur(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: hs, p0, p1
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(hs, p0, p1)
         hs = h_saved(i, j, k) + h_cur(i, j, k)
         if (hs > H_DIV_EPS) then
            p0 = h_saved(i, j, k)*c_saved(i, j, k)
            p1 = h_cur(i, j, k)*c_cur(i, j, k)
            c_cur(i, j, k) = (p0 + p1)/hs
         end if
      end do
   end subroutine rk2_average_conc_3d

   pure subroutine rk2_average_field_3d(saved, current, nx, ny, nz)
      !! current <- 0.5 * (saved + current) on the device.  Same
      !! bare-array shim rationale as copy_field_3d.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in)    :: saved(nx, ny, nz)
      real(wp), intent(inout) :: current(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         current(i, j, k) = 0.5_wp*(saved(i, j, k) + current(i, j, k))
      end do
   end subroutine rk2_average_field_3d

   subroutine ocean_dyn_step_split(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
                                   va, hd, vd, vmix, ms, dt, n_inner, sf, geo, vcoord, bc, sp, t, &
                                   lateral_mix, epbl, kshear, mle, slopes, gm, varmix, wavespeed, &
                                   redi, meke, vmix_tidal, tides, psurf, td, cav, &
                                   ice_lam_u, ice_uref_u, ice_lam_v, ice_uref_v, wl)
      !! Split-explicit SSP-RK2 outer step on the multilayer state (parallel to the
      !! unsplit `ocean_dyn_step`, which still ships for tests and reference).  Per
      !! stage: slow tendencies are depth-averaged into F_bt, momentum and continuity
      !! are applied, then the barotropic substeps run with F_bt as constant forcing
      !! and the barotropic mode is replaced by the substep-resolved one (stable
      !! under FBE for `dt_inner*c*k < 2`).  Two stages, then the average.
      !! ALE `h_layer` redistribution and nonlinear bt corrections are not yet in scope.
      !!
      !! `dyn%bt_work%bt_H_ref` must be set BEFORE the first split step (from the
      !! time-mean total H of the initial state).
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in), optional :: ice_lam_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: ice_uref_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: ice_lam_v(grid%nx_total, grid%ny_total + 1)
      real(wp), intent(in), optional :: ice_uref_v(grid%nx_total, grid%ny_total + 1)
         !! Implicit ice-ocean drag (`ocean_sea_ice_t%dync%lam_u` ...): rate `lambda` [m/s] and
         !! the reference ocean velocity on the faces, all four or none, forwarded verbatim to
         !! `vdiff_apply_momentum`'s surface-row fold.  Absent (or an unallocated actual) =>
         !! bit-identical.  EXPLICIT SHAPE on every frame, for the reason written out on
         !! `vdiff_apply_momentum`.
      type(ocean_wombatlite_t), intent(inout), optional :: wl
         !! WOMBAT-lite slot: its light + ecosystem source step runs once per thermo interval
         !! (`sources`), from `apply_deferred_thermo` when the thermo applies are deferred, else from
         !! the corrector stage next to the ideal-age source. Absent / `sources` off: nothing.
      type(ocean_metrics_t), intent(in) :: metrics
         !! Curvilinear horizontal metrics — forwarded to the PGF (and,
         !! in slice 2, the other geometry-aware kernels).
      type(ocean_dyn_t), intent(inout) :: dyn
      type(eos_t), intent(in) :: eos
      type(coriolis_adv_t), intent(inout) :: cor
      type(continuity_t), intent(inout) :: ct
      type(ocean_pressure_force_t), intent(inout) :: pgf
      type(ocean_horizontal_viscosity_t), intent(inout) :: hv
      type(ocean_bottom_drag_t), intent(inout) :: bd
      type(ocean_top_drag_t), intent(inout), optional :: td
         !! Ice-shelf TOP-drag slot (`[ocean.tdrag]`).  OPTIONAL so the
         !! many direct `ocean_dyn_step*` / `run_stage*` call sites in the
         !! test suite need no churn; the production driver always passes
         !! it.  Absent, or present and disabled, => no kernel launch and
         !! a bit-identical step.
      type(ocean_cavity_flux_t), intent(inout), optional :: cav
         !! Ice-shelf basal-melt slot (`[ocean.cavity_melt]`).  OPTIONAL like
         !! `td`: absent, disabled or `freshwater="virtual"` => no kernel launch.
         !! Threaded here, not applied in `engine_step_finalize`, so the real
         !! freshwater volume is spent in the SAME stage, at the same weight and
         !! `melt` value as the salt and heat surface-flux halves (see
         !! `ocean_cavity_mass_step`).
      type(ocean_surface_stress_t), intent(inout) :: ss
      type(ocean_vertical_advection_t), intent(inout) :: va
      type(ocean_hdiff_tracer_t), intent(inout) :: hd
      type(ocean_vdiff_t), intent(inout) :: vd
      type(ocean_vmix_t), intent(inout) :: vmix
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      integer, intent(in) :: n_inner
      type(ocean_surface_flux_t), intent(in), optional :: sf
      type(ocean_geothermal_t), intent(in), optional :: geo
         !! Geothermal bottom-heat-flux slot.  Absent or `enable=.false.`
         !! preserves the historical no-geothermal path bit-identically.
      type(ocean_vcoord_t), intent(inout), optional :: vcoord
         !! Vertical-coordinate state.  When present and
         !! `vcoord%coord_type /= VCOORD_EULERIAN_Z`, the orchestrator
         !! runs the ALE remap step after the RK2 average (Lagrangian-
         !! then-remap pattern, MOM6-style).  Absent or EULERIAN_Z
         !! preserves the pre-existing Eulerian-z behaviour bit-
         !! identically.
      type(ocean_bc_state_t), intent(inout), optional :: bc
         !! Open-boundary config.  Absent or all-OBC_WALL preserves
         !! the closed-wall behaviour bit-identically (the barotropic substep's
         !! tag dispatch falls through to hard-zero).  When any edge
         !! is non-WALL, the corresponding BC variant fires inside
         !! the barotropic substep's per-substep wall closure.
      type(ocean_sponge_t), intent(in), optional :: sp
         !! Map-driven sponge slot (PR-23).  Absent or `enable=.false.`
         !! (default) preserves the legacy `bc`-band sponge path bit-
         !! identically; `enable=.true.` supersedes it (exactly one of the
         !! two runs — see `run_stage_split`'s dispatch).
      real(wp), intent(in), optional :: t
         !! Wall-clock time at the start of this outer step (s),
         !! used to evaluate the OBC_TIDAL constituent table.
      type(ocean_lateral_mix_t), intent(inout), optional :: lateral_mix
         !! Flow-aware lateral-viscosity closure (Leith / Smagorinsky).
         !! Absent or `closure = LMIX_NONE` falls through to the
         !! scalar `nu_h` in `hv`, bit-identically.
      type(ocean_epbl_t), intent(inout), optional :: epbl
         !! Energetics-based PBL slot.  Absent or `enable=.false.`
         !! preserves the historical PP81/KPP path bit-identically.
      type(ocean_kappa_shear_t), intent(inout), optional :: kshear
         !! Kappa-shear interior closure slot.  Absent or
         !! `enable=.false.` preserves the historical path bit-identically.
      type(ocean_tidal_mixing_t), intent(inout), optional :: vmix_tidal
         !! Tidal-mixing interior closure slot.  Absent or
         !! `enable=.false.` preserves the historical path bit-identically.
      type(ocean_mle_t), intent(inout), optional :: mle
         !! Fox-Kemper MLE slot (B5).  Absent or `enable=.false.`
         !! preserves bit-identity.  Transports are computed once per
         !! outer step at THERMO cadence (from the prior step's
         !! `epbl%mld`) and folded into the continuity mass fluxes in
         !! both RK2 stages.
      type(ocean_slopes_t), intent(inout), optional :: slopes
         !! Isopycnal-slope diagnostics slot.  Refreshed at THERMO cadence
         !! (the split driver otherwise never calls `ocean_slopes_compute`)
         !! so the GM slot has a fresh slope to consume.  Absent or
         !! disabled ⇒ no-op.
      type(ocean_gm_t), intent(inout), optional :: gm
         !! Gent-McWilliams thickness-diffusion slot (capability [2]).
         !! Absent or `enable=.false.` preserves bit-identity.  Its slopes /
         !! VarMix / MEKE inputs refresh at THERMO cadence at the top of the
         !! step; the bolus transport itself is computed from the
         !! post-dynamics thickness and applied as its own sequential
         !! operator EVERY outer step after the stage loop (`run_gm_step`,
         !! MOM6 `thickness_diffuse` after `step_MOM_dyn_split_RK2`).
      type(ocean_varmix_t), intent(inout), optional :: varmix
         !! VarMix slot (capability [4]): spatially-varying GM/Redi
         !! coefficients.  When present + `enable=.true.` (and wavespeed
         !! present) `varmix_compute` fills the pre-CFL base `khth_u/v` at
         !! THERMO cadence BEFORE GM, and GM consumes them as its external
         !! base.  Absent or disabled ⇒ GM uses its scalar `khth` ⇒
         !! bit-identity.
      type(ocean_wave_speed_t), intent(inout), optional :: wavespeed
         !! Wave-speed slot supplying `cg1` to the VarMix resolution
         !! function.  Only read when `varmix` is active.
      type(ocean_redi_t), intent(inout), optional :: redi
         !! Redi continuous neutral-diffusion slot (capability [3]).  Absent
         !! or `enable=.false.` preserves bit-identity.  Phase-A neutral-
         !! surface coefficients are computed ONCE per outer step at THERMO
         !! cadence here (tracer-independent geometry); Phase B applies the
         !! rotated flux per tracer inside `run_stage_split` after the
         !! along-coordinate `tracer_hdiff`.
      type(ocean_meke_t), intent(inout), optional :: meke
         !! MEKE prognostic eddy-energy slot (capability [5]).  Stepped once
         !! per outer step at THERMO cadence right after `varmix_compute`:
         !! it reads `gm%gm_src` from the PREVIOUS outer step's GM operator
         !! (one-step lag; `gm_src` is restart-registered) and feeds the
         !! geom-mean of its derived `kh` into `varmix%khth_u/v` (+ khtr),
         !! which this step's GM operator CFL-clamps after the dynamics.
         !! Absent or `enable=.false.` ⇒ no-op (bit-identical).
      type(ocean_tides_t), intent(inout), optional :: tides
         !! Equilibrium body-force tide slot (C1) + scalar SAL (C2).  When
         !! present and `enable`, `eta_eq` is refreshed ONCE per outer step
         !! (held static across the inner substep loop); scalar SAL then
         !! folds `beta_sal*eta` (lagged barotropic SSH) into the combined
         !! `eta_forcing = eta_eq + eta_sal` forwarded to the barotropic
         !! PGF.  Absent / disabled / `use_sal=.false.` ⇒ bit-identical.
      type(ocean_p_surf_t), intent(inout), optional :: psurf
         !! Atmospheric surface-pressure loading / inverse barometer slot
         !! (PR-17).  When present and `enable`, the assembled surface
         !! pressure `sf%p_surf` (read only; Pa) is converted to
         !! `eta_ib = -p_surf/(rho0 g_bt)` ONCE per outer step and folded
         !! into `eta_seam = eta_ib [+ tide eta_forcing]`, which then feeds
         !! the barotropic PGF in place of the tide-only seam.  Requires the
         !! PR-12 component set (`sf%p_surf`) — guarded at configure.
         !! Absent / disabled ⇒ bit-identical.

      integer :: it, stage
      type(split_step_table_t) :: table
      integer :: n_loop
         !! `n_inner` rounded up to what the scheme's stages divide.
      integer :: nx_ptop, ny_ptop
         !! Extents for the E3 `ms%p_top` refresh below.
      logical :: tide_on, psurf_on, p_top_live
      real(wp) :: t_now
         !! Model time (s) for `ocean_ideal_age_young_val`; `t` fallback (PR-7).
      integer :: nan_i, nan_j, nan_k
      logical :: nan_is_u
      real(wp) :: nan_dx, nan_visc_cfl
         !! Location + local diagnostics for the FIRST non-finite face the
         !! velocity-truncation NaN-catch finds this outer step (see the
         !! "[nan-catch] outer step" report below) — always requested from
         !! `apply_velocity_truncation` (cheap: only actually searched
         !! inside that call when `n_nan>0`).

      ! ---- Ghost-band poison (debug knob) ----
      ! Sentinel-NaN every exchange-covered ghost band BEFORE any exchange
      ! or kernel.  Any kernel that reads a ghost that was not overwritten by
      ! the subsequent exchange will encounter a NaN, failing the run loudly at
      ! the offending step.  Default off (dyn%poison_ghosts = .false.) = the
      ! branch is never taken and the run is bit-identical to the unpoisoned path.
      ! Requires bc (edge topology); bc absent means no topology to gate on.
      if (dyn%poison_ghosts .and. present(bc)) then
         call ocean_poison_ghost_bands( &
            grid, ms, dyn%bt_work, ss, &
            (.not. bc%has_west) .or. bc%periodic_x, &
            (.not. bc%has_east) .or. bc%periodic_x, &
            (.not. bc%has_south) .or. bc%periodic_y, &
            (.not. bc%has_north) .or. bc%periodic_y)
      end if

      tide_on = .false.
      if (present(tides)) then
         if (tides%enable) tide_on = .true.
      end if
      ! Refresh the equilibrium-tide elevation ONCE per outer step, before
      ! the RK2 stages (tidal periods are O(hr) >> inner dt).
      if (tide_on) then
         if (present(t)) then
            call tides_update_eta_eq(tides, t)
         else
            call tides_update_eta_eq(tides, 0.0_wp)
         end if
         ! Scalar SAL (C2): fold `beta_sal*eta` into the combined seam field.
         ! Uses the LAGGED barotropic surface elevation `bt_work%bt_eta`
         ! (the SSH the barotropic substep re-derives each stage; here it
         ! still holds the previous outer step's value — standard
         ! one-step-lagged scalar SAL).  `use_sal=.false.` ⇒
         ! `eta_forcing == eta_eq`, bit-identical to C1.
         call tides_update_eta_sal(tides, dyn%bt_work%bt_eta)
      end if

      ! Atmospheric surface-pressure loading / inverse barometer (PR-17).  Refresh the
      ! combined seam field ONCE per outer step, held static across the inner substeps
      ! (as for the tide): `eta_ib = -p_surf/(rho0 g_bt)` folded into `eta_seam`.  `g_bt`
      ! is the barotropic substep gravity.  `sf%p_surf` is read only here.  The seam is
      ! differenced in the ghost band, so a halo exchange follows.  `validate_config`
      ! requires `sf` when psurf is enabled, so the read is device-present.
      psurf_on = .false.
      if (present(psurf) .and. present(sf)) then
         if (psurf%enable) psurf_on = .true.
      end if
      if (psurf_on) then
         if (tide_on) then
            call p_surf_update_seam(psurf, sf%p_surf, dyn%bt_work%g_bt, &
                                    eta_tide=tides%eta_forcing)
         else
            call p_surf_update_seam(psurf, sf%p_surf, dyn%bt_work%g_bt)
         end if
         call ocean_halo_centre(psurf%eta_seam, device_resident=.true.)
         ! Rigid sea ice: the load mass of this outer step, which the barotropic solves read.
         if (dyn%bt_work%rigid_ice) call barotropic_rigid_ice_set_mass(grid%nx_total, grid%ny_total, sf%p_surf, GRAVITY)
      end if

      ! E3: `sf%p_surf` also feeds the EOS top-of-column pressure `ms%p_top` when
      ! `[ocean.psurf] in_eos` is set (and `[ocean.pgf] p_top_in_bc`).  It does NOT
      ! touch the potential density `ms%rho_layer`.  Refreshed once per outer step.
      ! `ms%p_top = metrics%p_ice_ref + sf%p_surf`: the static ice load plus the
      ! atmospheric load; dropping `p_ice_ref` would unload the column on step 1.
      ! A cavity without the psurf seam needs no refresh.  A flat impl call: safe
      ! only while this routine holds no inline `do concurrent` (see `run_stage`).
      p_top_live = .false.
      if (psurf_on) then
         if (psurf%in_eos .or. pgf%p_top_in_bc) p_top_live = .true.
      end if
      if (p_top_live) then
         nx_ptop = size(ms%p_top, 1)
         ny_ptop = size(ms%p_top, 2)
         ! Two inline loops rather than one with a branch on `use_cavity`:
         ! without a cavity `p_ice_ref` is a `(1,1)` PLACEHOLDER, so the
         ! cavity spelling may not even be written in a form the compiler
         ! could speculate an index out of.
         if (metrics%use_cavity) then
            call dss_p_top_ice_impl(nx_ptop, ny_ptop, metrics%p_ice_ref, sf%p_surf, ms%p_top)
         else
            call dyn_copy_2d_impl(nx_ptop, ny_ptop, sf%p_surf, ms%p_top)
         end if
      end if

      call probe_dS(grid, ms, "outer step entry", 0, dyn%outer_step_count + 1)

      ! Fox-Kemper MLE restratification (B5): compute the ML-confined
      ! overturning transports on EVERY outer step with the dynamics dt and
      ! the latest EPBL MLD (Fox-Kemper et al. 2011; Bodner et al. 2023),
      ! independent of `dt_therm_ratio`; `run_stage_split` folds the same
      ! uhml/vhml into the mass fluxes in both stages, so the windowed
      ! tracer accumulation sees the transport every step.  No-op when
      ! absent / disabled.
      if (present(mle) .and. present(epbl)) then
         if (dyn%enable_thermodynamics) then
            call profiler_start("ocean_foxkemper")
            ! dt_limit = thermo window: the windowed tracer drain sums the
            ! per-step transport over it, so the per-layer availability cap
            ! must bound transport*window (hprev positivity in thin
            ! surface layers).  dt_filter = the call interval (dynamics dt)
            ! for the MLD running-mean filter.  Both equal dt at ratio 1.
            if (present(bc)) then
               call mle_compute_transports(grid, metrics, mle, ms, epbl, ss=ss, &
                                           dt_limit=dyn%therm_dt(dt), bc=bc, dt_filter=dt)
            else
               call mle_compute_transports(grid, metrics, mle, ms, epbl, ss=ss, &
                                           dt_limit=dyn%therm_dt(dt), dt_filter=dt)
            end if
            call profiler_stop("ocean_foxkemper")
         end if
      end if

      ! Wave speed (B1): refresh the first-baroclinic gravity-wave speed `cg1` and the
      ! Rossby radius `rd`/`rd_over_dx` once per outer step at thermo cadence (also gated
      ! by `mod(outer_step_count, n_wavespeed) == 0`).  At the top of the step, so `cg1`
      ! is fresh for all three consumers; `rho_layer` lags one step (as GM/MEKE do).
      ! At step 0 this gives `cg1 = 0` for uniform-rho0 IC, so `Res_fn = 1` for one step.
      ! No-op when absent or disabled.  `wavespeed_compute` is `pure`, so the profiler
      ! wrapper lives here.
      if (present(wavespeed)) then
         if (wavespeed%is_init .and. wavespeed%enable) then
            if (dyn%enable_thermodynamics .and. dyn%is_gm_refresh_step() .and. &
                mod(dyn%outer_step_count, wavespeed%n_wavespeed) == 0) then
               call profiler_start("ocean_wavespeed")
               call wavespeed_compute(grid, metrics, wavespeed, ms)
               call profiler_stop("ocean_wavespeed")
            end if
         end if
      end if

      ! Resolution-scaled momentum viscosity (Gap 1): the lateral-mix
      ! kernels read the VarMix resolution function `res_fn_u/v`.  When GM
      ! is active it owns the VarMix refresh (below), so this standalone
      ! pass runs ONLY when GM is absent / disabled but `resoln_scaled_visc`
      ! still needs a fresh `res_fn` — fired once per outer step at THERMO
      ! cadence (`res_fn` is slowly varying; it stays device-resident
      ! between thermo steps).  No-op when VarMix is disabled or the knob
      ! is off ⇒ bit-identical.  `res_fn` depends only on the static grid
      ! terms + cg1 (not on the slopes GM refreshes), so a no-GM run still
      ! yields the correct resolution function.
      if (present(varmix) .and. present(wavespeed) .and. &
          present(lateral_mix) .and. present(slopes)) then
         if (varmix%enable .and. lateral_mix%resoln_scaled_visc) then
            if (dyn%enable_thermodynamics .and. dyn%is_gm_refresh_step()) then
               if (.not. gm_refreshes_varmix(gm, slopes, dyn)) then
                  ! `slopes` is guaranteed present here; `varmix_compute`
                  ! self-gates on `slopes%is_init` (the configure invariant
                  ! ensures VarMix-enabled ⇒ slopes allocated) and uses the
                  ! slope only for the (here-zero) Eady SN term — the
                  ! resolution function it fills needs only cg1.
                  call varmix_compute(grid, varmix, slopes, &
                                      wavespeed, ms)
               end if
            end if
         end if
      end if

      ! Gent-McWilliams thickness diffusion (capability [2]) — INPUTS: refresh
      ! the isopycnal slopes, the VarMix base KhTh and MEKE once per outer
      ! step at THERMO cadence (a slow buoyancy-driven process).  The bolus
      ! transport itself is NOT computed here: it is computed from the
      ! thickness the dynamics LEAVES and applied as its own operator after
      ! the stage loop (`run_gm_step`, below) — MOM6's `thickness_diffuse`
      ! after `step_MOM_dyn_split_RK2`.  The split driver does not otherwise
      ! call `ocean_slopes_compute`, so GM owns the slope refresh.  No-op
      ! when absent / disabled.
      if (present(gm)) then
         if (dyn%enable_thermodynamics .and. dyn%is_gm_refresh_step()) then
            if (gm%enable .and. present(slopes)) then
               call profiler_start("ocean_gm")
               call ocean_slopes_compute(metrics, eos, slopes, ms, dyn%therm_dt(dt))
               ! VarMix (capability [4]): fill the spatially-varying pre-CFL
               ! base KhTh face field from the fresh slopes + cg1; the GM
               ! operator consumes it as its external base.  When VarMix is
               ! absent / disabled GM falls back to its scalar khth.
               if (present(varmix) .and. present(wavespeed)) then
                  if (varmix%enable) then
                     call varmix_compute(grid, varmix, slopes, &
                                         wavespeed, ms)
                  end if
               end if
               ! MEKE (capability [5]): step the prognostic eddy-energy field
               ! AFTER VarMix so it reads the previous step's gm_src
               ! (one-step lag) and adds the geom-mean kh into varmix%khth
               ! before the GM operator's CFL clamp.  VarMix off ⇒ MEKE
               ! still evolves E (feedback inert).  No-op when absent /
               ! disabled.
               call run_meke_step(grid, metrics, gm, varmix, wavespeed, hv, &
                                  ms, dyn%therm_dt(dt), meke)
               call profiler_stop("ocean_gm")
            end if
         end if
      end if

      ! Redi neutral diffusion (capability [3]): build the tracer-
      ! INDEPENDENT neutral-surface coefficients ONCE per outer step at
      ! THERMO cadence (a slow geometry — recomputing per stage/tracer is
      ! wasteful).  `run_stage_split` then applies the rotated flux to each
      ! tracer (Phase B) after `tracer_hdiff`.  No-op when absent / disabled.
      if (present(redi)) then
         if (dyn%enable_thermodynamics .and. dyn%is_thermo_step() .and. .not. dyn%thermo_deferred()) then
            if (redi%enable) then
               call profiler_start("ocean_redi")
               call redi_calc_coeffs(grid, metrics, eos, redi, ms)
               call profiler_stop("ocean_redi")
            end if
         end if
      end if

      ! Built from the two selector fields on every step, never cached: a
      ! caller may assign them directly at any time after `init`.
      table = split_step_table(dyn%split_scheme, dyn%pc_be)
      n_loop = split_n_inner(table, n_inner)
      call ocean_dyn_alloc_scheme_arrays(dyn, grid, ms%nz_ml, map_now=.true.)
      if (table%from_start) then
         ! The stages update from the thickness and velocity saved below,
         ! ghosts included, so those must be valid before the copy is taken.
         call fill_start_ghosts(grid, bc, ms)
      end if

      ! SPEC S1 seed (pred_corr): before the first step the time-mean family must hold
      ! the initial state, or the first predictor reads zero-thickness `h_av`.  The seed
      ! must obey the land contract (`mask_time_mean_velocities`): nothing rewrites `u_av`
      ! at a masked face later, and a non-zero value there poisons the fast-loop Coriolis
      ! reference (`set_cor_ref_velocity`) under `sadourny_energy` / `sadourny_hk`.  A
      ! masked IC makes this idempotent (byte-identical for configured runs).
      if (table%seed_time_means .and. dyn%outer_step_count == 0) then
         call copy_field_3d(ms%u_face_x_layer, ms%u_av_layer, &
                            size(ms%u_face_x_layer, 1), size(ms%u_face_x_layer, 2), &
                            size(ms%u_face_x_layer, 3))
         call copy_field_3d(ms%v_face_y_layer, ms%v_av_layer, &
                            size(ms%v_face_y_layer, 1), size(ms%v_face_y_layer, 2), &
                            size(ms%v_face_y_layer, 3))
         call mask_time_mean_velocities(metrics, ms)
         call copy_field_3d(ms%h_layer, ms%h_av_layer, &
                            size(ms%h_layer, 1), size(ms%h_layer, 2), &
                            size(ms%h_layer, 3))
      end if

      call save_state(ms)
      if (allocated(ms%tracers)) then
         do it = 1, size(ms%tracers)
            call copy_field_3d(ms%tracers(it)%c, ms%tracers(it)%c0, &
                               size(ms%tracers(it)%c, 1), &
                               size(ms%tracers(it)%c, 2), &
                               size(ms%tracers(it)%c, 3))
         end do
      end if

      ! Forward all optionals straight through to `run_stage_split` (Fortran 2008+
      ! propagates `present()` across optional dummies), giving a single stage loop.
      !
      ! MOM6 `set_viscous_BBL` (once per step, before the predictor): the per-face BBL
      ! (`kv_bbl`, `bbl_thick`) read by the vdiff glue and the visc_rem producer, from
      ! the start-of-step state.  No-op unless the per-face BBL glue is configured.
      call vdiff_set_viscous_bbl(grid, vd, ms, eos, cor%f_corner)
      ! Law-of-the-wall BBL mixing: cell u*, BBL KE loss and |f| from the
      ! per-face BBL just refreshed.  No-op unless enabled.
      call bbl_mixing_set_tke(grid, vd%bbl_mix, ms, vd%kv_bbl_u, vd%kv_bbl_v, &
                              vd%bbl_thick_u, vd%bbl_thick_v, cor%f_corner, &
                              metrics%areaT, metrics%areaCu, metrics%areaCv)
      do stage = 1, table%n_stages
         call wd_stage_mask_restart(grid, dyn, table, stage)
         if (psurf_on .and. pgf%p_top_in_bc) then
            ! The load reaches the slow PGF too (`ms%p_top` in the FV_MOM6
            ! top BC), so its depth mean is already in `F_bt`: hand the
            ! stage `eta_ib` so the MOM6-split forcing counts it once
            ! (`set_fast_forcing_eta_pf`).
            call run_stage_split(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
                                 va, hd, vd, vmix, ms, dt, n_loop/table%stage(stage)%n_inner_div, table%stage(stage), &
                                 sf=sf, geo=geo, stage=stage, vcoord=vcoord, bc=bc, sp=sp, t=t, &
                                 lateral_mix=lateral_mix, epbl=epbl, kshear=kshear, mle=mle, &
                                 redi=redi, varmix=varmix, vmix_tidal=vmix_tidal, meke=meke, &
                                 eta_forcing=psurf%eta_seam, td=td, cav=cav, &
                                 eta_pf_seam=psurf%eta_ib, &
                                 ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v, wl=wl)
         else if (psurf_on) then
            ! `eta_seam` already includes the tide when it is on (folded in
            ! p_surf_update_seam above), so this single branch subsumes the
            ! tide-on case; the two branches below are the pre-PR-17 code.
            call run_stage_split(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
                                 va, hd, vd, vmix, ms, dt, n_loop/table%stage(stage)%n_inner_div, table%stage(stage), &
                                 sf=sf, geo=geo, stage=stage, vcoord=vcoord, bc=bc, sp=sp, t=t, &
                                 lateral_mix=lateral_mix, epbl=epbl, kshear=kshear, mle=mle, &
                                 redi=redi, varmix=varmix, vmix_tidal=vmix_tidal, meke=meke, &
                                 eta_forcing=psurf%eta_seam, td=td, cav=cav, &
                                 ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v, wl=wl)
         else if (tide_on) then
            call run_stage_split(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
                                 va, hd, vd, vmix, ms, dt, n_loop/table%stage(stage)%n_inner_div, table%stage(stage), &
                                 sf=sf, geo=geo, stage=stage, vcoord=vcoord, bc=bc, sp=sp, t=t, &
                                 lateral_mix=lateral_mix, epbl=epbl, kshear=kshear, mle=mle, &
                                 redi=redi, varmix=varmix, vmix_tidal=vmix_tidal, meke=meke, &
                                 eta_forcing=tides%eta_forcing, td=td, cav=cav, &
                                 ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v, wl=wl)
         else
            call run_stage_split(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
                                 va, hd, vd, vmix, ms, dt, n_loop/table%stage(stage)%n_inner_div, table%stage(stage), &
                                 sf=sf, geo=geo, stage=stage, vcoord=vcoord, bc=bc, sp=sp, t=t, &
                                 lateral_mix=lateral_mix, epbl=epbl, kshear=kshear, mle=mle, &
                                 redi=redi, varmix=varmix, vmix_tidal=vmix_tidal, meke=meke, td=td, &
                                 cav=cav, &
                                 ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v, wl=wl)
         end if
         ! pred_corr between-stage reset (SPEC §2): the predictor's
         ! provisional up/vp/hp are discarded — only u_av/v_av/h_av carry
         ! forward — and the corrector advances from u^n / h^n.  The
         ! stage-2 entry then re-derives the barotropic state from the
         ! restored layers (derive_bt_from_layers), so the corrector's
         ! btstep also starts from the step-entry state, as MOM6's does.
         call end_split_stage(table%stage(stage), dyn, ms)
      end do

      ! pred_corr takes no average: the corrector's single full-dt update IS
      ! the step (SPEC §1 fact 1, §5 trap 4 — averaging FB stages
      ! annihilates the internal wave, |R| = 0.089 at θ = 1.35).
      if (table%average_with_start) then
         ! Tracers first, then h (see the unsplit twin above).
         if (allocated(ms%tracers)) then
            do it = 1, size(ms%tracers)
               call rk2_average_conc_3d(ms%h_layer0, ms%tracers(it)%c0, ms%h_layer, &
                                        ms%tracers(it)%c, &
                                        size(ms%tracers(it)%c, 1), &
                                        size(ms%tracers(it)%c, 2), &
                                        size(ms%tracers(it)%c, 3))
            end do
         end if
         call rk2_average(ms)
         if (dyn%check_h_positive) then
            call check_h_positive_or_die(grid, ms, "after rk2_average", 3, &
                                         dyn%outer_step_count + 1, check_layers=.true.)
         end if
         ! Land-face velocity reset on the averaged state (C4 / R4b.2).
         call mask_layer_velocities(grid, metrics, ms, bt_work=dyn%bt_work)
         ! Phase-2 vanished-layer velocity reset on the RK2-averaged state.
         ! Only for VCOORD_LAGRANGIAN; no-op otherwise (bit-identical).
         if (dyn%reset_vanished_u .and. present(vcoord)) then
            if (vcoord%coord_type == VCOORD_LAGRANGIAN) then
               call reset_vanished_layer_velocities(ms, &
                                                    isopycnal_vanish_tol(dyn%angstrom_h, pd_floor=ct%positive_definite))
            end if
         end if
      end if
      call probe_dS(grid, ms, "after rk2_average", 3, dyn%outer_step_count + 1)

      ! ---- Gent-McWilliams thickness diffusion: its OWN sequential operator
      ! on the CURRENT thickness, after the dynamics (MOM6 `thickness_diffuse`),
      ! every outer step.  See `run_gm_step`.
      call run_gm_step(grid, metrics, dyn, eos, ct, va, ms, dt, gm, slopes, varmix, &
                       wavespeed, vcoord, bc)

      ! Phase 2 (6b): advance the windowed-advect clock once per OUTER step
      ! (not per RK2 stage) when accumulating.  Reset to 0 by the drain.
      if (dyn%dt_tracer_advect_ratio > 1) ct%t_dyn_rel_adv = ct%t_dyn_rel_adv + dt

      ! Velocity housekeeping (E7): advective-CFL truncation then the
      ! absolute maxvel cap.  Applied after the RK2 average but before
      ! the ALE remap — so the remap sees a bounded velocity field.
      ! Both no-op when their knob <= 0.
      ! Phase-3: pass vanish_tol when cfl_ignore_vanished + VCOORD_LAGRANGIAN.
      if (dyn%cfl_ignore_vanished .and. present(vcoord)) then
         if (vcoord%coord_type == VCOORD_LAGRANGIAN) then
            call apply_velocity_truncation(ms, metrics, dt, dyn%cfl_trunc, dyn%maxvel, &
                                           dyn%ntrunc_step, &
                                           vanish_tol=isopycnal_vanish_tol(dyn%angstrom_h, &
                                                                           pd_floor=ct%positive_definite), &
                                           n_nanzero=dyn%n_nanzero_step, &
                                           clip_cell_metric=.true., &
                                           nan_i=nan_i, nan_j=nan_j, nan_k=nan_k, nan_is_u=nan_is_u, &
                                           nan_dx=nan_dx, nan_visc_cfl=nan_visc_cfl, nu_h=hv%nu_h)
         else
            call apply_velocity_truncation(ms, metrics, dt, dyn%cfl_trunc, dyn%maxvel, &
                                           dyn%ntrunc_step, n_nanzero=dyn%n_nanzero_step, &
                                           clip_cell_metric=.true., &
                                           nan_i=nan_i, nan_j=nan_j, nan_k=nan_k, nan_is_u=nan_is_u, &
                                           nan_dx=nan_dx, nan_visc_cfl=nan_visc_cfl, nu_h=hv%nu_h)
         end if
      else
         call apply_velocity_truncation(ms, metrics, dt, dyn%cfl_trunc, dyn%maxvel, &
                                        dyn%ntrunc_step, n_nanzero=dyn%n_nanzero_step, &
                                        clip_cell_metric=.true., &
                                        nan_i=nan_i, nan_j=nan_j, nan_k=nan_k, nan_is_u=nan_is_u, &
                                        nan_dx=nan_dx, nan_visc_cfl=nan_visc_cfl, nu_h=hv%nu_h)
      end if
      dyn%ntrunc_total = dyn%ntrunc_total + dyn%ntrunc_step
      ! Loud NaN-catch accounting: any non-zero is a producer 0/0 upstream.
      ! Actionable (FINDINGS.md, the global-tripolar-aquaplanet debugging
      ! session that had nothing but this bare count to go on): name the
      ! first non-finite face's location, its local cell size, and — since
      ! `hv%nu_h` was cheap to thread through — the local viscous CFL a
      ! plain scalar-nu_h Laplacian would see there, so an under-resolved
      ! viscous CFL (the actual root cause that day) is visible immediately
      ! instead of requiring a separate bisection.
      if (dyn%n_nanzero_step > 0) then
         dyn%n_nanzero_total = dyn%n_nanzero_total + int(dyn%n_nanzero_step, int64)
         write (output_unit, '("[nan-catch] outer step ", i0, ": zeroed ", i0, &
            &" non-finite face velocities; first at ", a, "-face (i=", i0, ", j=", i0, &
            &", k=", i0, "), local dx=", es10.3, " m, local nu_h*dt/dx^2=", es10.3, &
            &" (nu_h=", es10.3, " m2/s)")') &
            dyn%outer_step_count + 1, dyn%n_nanzero_step, merge("u", "v", nan_is_u), &
            nan_i, nan_j, nan_k, nan_dx, nan_visc_cfl, hv%nu_h
         flush (output_unit)
      end if
      ! Outer-step seam (stage 0): the RK2-averaged, truncation-bounded
      ! state the ALE remap + next step will consume.
      call chksum_state(grid, ms, dyn%chksum_probe, "post_trunc", 0, dyn%outer_step_count + 1)

      ! Phase 2 (6b) windowed tracer-advect DRAIN.  Only active when
      ! `dt_tracer_advect_ratio > 1` (hard no-op otherwise).  Runs after the RK2 average
      ! and before the ALE remap (advect-then-reset, then remap).
      !
      ! Fires when the window fills (`is_tracer_advect_step`), or as a mandatory FLUSH
      ! before any ALE remap if the window is non-empty, so no remapped state is emitted
      ! with undrained transport.  The integer-multiple config constraint makes the window
      ! close coincide with the thermo step; the flush is the safety net.
      ! TODO(flush): wire the same drain into the output/restart cadence (end of segment).
      if (dyn%dt_tracer_advect_ratio > 1) then
         if (dyn%is_tracer_advect_step() .or. &
             (present(vcoord) .and. dyn%is_remap_step() .and. ct%t_dyn_rel_adv > 0.0_wp)) then
            call profiler_start("ocean_tracer_drain")
            if (present(bc)) then
               call continuity_tracer_drain(grid, metrics, ct, ms, dyn%dt_tracer_advect_ratio, bc=bc, &
                                            post_weight=drain_post_weight(dyn))
            else
               call continuity_tracer_drain(grid, metrics, ct, ms, dyn%dt_tracer_advect_ratio, &
                                            post_weight=drain_post_weight(dyn))
            end if
            call profiler_stop("ocean_tracer_drain")
            call probe_dS(grid, ms, "after tracer drain", 3, dyn%outer_step_count + 1)
         end if
      end if

      ! diabatic_first = .false. (ACCESS-OM3 ordering): the thermodynamic
      ! tracer applies of the interval run HERE, on the tracers the window
      ! drain just advected, and before the ALE remap.  (Mixing coefficients
      ! and the GM / Redi / MLE terms are computed in the stage chain.)
      if (dyn%thermo_deferred() .and. dyn%enable_thermodynamics .and. dyn%is_thermo_step()) then
         ! Lateral tracer diffusion first (OM3: right after tracer advection,
         ! full tracer dt): the drain wraps c's ghosts on a single rank
         ! only, so refresh them before the stencil reads.
         call profiler_start("ocean_deferred_tracer")
         call refresh_tracer_ghosts(grid, ms, bc)
         call apply_deferred_tracer_step(grid, metrics, dyn, eos, hd, ms, dt, redi, varmix, bc)
         call profiler_stop("ocean_deferred_tracer")
         call probe_dS(grid, ms, "after deferred hdiff/redi", 3, dyn%outer_step_count + 1)
         call profiler_start("ocean_deferred_thermo")
         dyn%n_deferred_thermo = dyn%n_deferred_thermo + 1
         dyn%deferred_thermo_clock = ct%t_dyn_rel_adv
         call apply_deferred_thermo(grid, metrics, dyn, vd, vmix, ss, ms, dt, sf, geo, epbl, kshear, vmix_tidal, wl)
         call refresh_tracer_ghosts(grid, ms, bc)
         call profiler_stop("ocean_deferred_thermo")
         call probe_dS(grid, ms, "after deferred thermo", 3, dyn%outer_step_count + 1)
      end if

      ! Lagrangian-then-remap: dynamics has advanced on the existing grid; now relayer
      ! onto `vcoord%target_h`.  No-op for VCOORD_EULERIAN_Z, so bit-safe at the default.
      !
      ! Gated on the THERMO cadence (`is_thermo_step()`): with `dt_therm_ratio = 1` every
      ! step is a thermo step (bit-identical).  With `dt_therm_ratio > 1` layers run
      ! Lagrangian (h_layer is prognostic) and relayer once per thermo interval (MOM6
      ! DT_THERM; Adcroft & Hallberg 2006).  Restart checkpoints carry `outer_step_count`,
      ! so a mid-interval resume re-aligns the cadence.
      if (present(vcoord) .and. dyn%is_remap_step()) then
         ! Real fresh-water mass moved the column sum: the remap builds its target from
         ! `h_ref = sum(h) - bt_eta`, so give it the free surface that matches the layers
         ! (after the stage average, which would otherwise leave it dh/2 off).
         if (present(sf)) then
            if (sf%fw_mass) then
               call fw_mass_rederive_bt_eta(grid%nx_total, grid%ny_total, ms%nz_ml, ms%h_layer, &
                                            dyn%bt_work%bt_H_ref, dyn%bt_work%bt_eta)
            end if
         end if
         call profiler_start("ocean_ale_remap")
         ! The grid time-filter relaxes once per thermo interval, so it
         ! must see the aggregate thermo dt (= dt at dt_therm_ratio=1, the
         ! bit-identity default).
         call ocean_apply_ale_remap_step(grid, vcoord, ms, dyn%bt_work%bt_eta, dyn%bt_work%bt_H_ref, &
                                         method=vcoord%remap_method, eos=eos, dt=dyn%therm_dt(dt))
         call remap_ab3_history(grid, vcoord, ms%nz_ml, dyn)
         call check_remap_preconditions_or_die(grid, vcoord, ms%nz_ml, &
                                               dyn%outer_step_count + 1)
         call profiler_stop("ocean_ale_remap")
         call probe_dS(grid, ms, "after ALE remap", 3, dyn%outer_step_count + 1)
         ! z-level closed faces: the ALE remap is the LAST velocity writer, and a
         ! COLUMN operator that ignores horizontal masks.  Its `min(h_L,h_R)` face
         ! column gives a closed layer a zero target, but neighbouring layers still
         ! shift and a PPM stencil can leave a non-zero value in a zero-thickness cell.
         ! Re-assert the wall so a closed face carries zero normal velocity at the END
         ! of the step.  Gated inside `mask_layer_velocities` (no-op with knob off).
         if (metrics%use_closed_faces) then
            call mask_layer_velocities(grid, metrics, ms, bt_work=dyn%bt_work)
         end if
      end if

      ! Ideal-age surface reset (PR-7): the Dirichlet `age = young_val` on k=nz must be
      ! the LAST operator to touch the top layer this outer step.  Per RK2 stage it would
      ! be halved by `rk2_average_field_3d`; before the ALE remap it would be overwritten
      ! by the remap's redistribution.  So: after rk2_average, continuity_tracer_drain and
      ! the ALE remap, before the ghost-SSH refill.  Thermo-cadence gated (self-gates on
      ! `ms%idx_age <= 0`).  The reset stays on the THERMO step, not the remap step: with
      ! `dt_tracer_advect_ratio > 1` a remap-step reset would leave the surface un-reset
      ! for the whole interval.
      if (dyn%is_thermo_step()) then
         t_now = 0.0_wp
         if (present(t)) t_now = t
         call ocean_ideal_age_reset_surface(grid, ms, &
                                            ocean_ideal_age_young_val(dyn%ideal_age_young_val, &
                                                                      dyn%ideal_age_sfc_growth_rate, t_now))
      end if

      ! Re-establish the zero-gradient free surface in the open-edge GHOST
      ! columns before the diagnostic manager reads the state.  The slow
      ! continuity drifts the ghost h_layer (array-edge fluxes) and the
      ! conservative remap preserves that drift, so `SSH = Σh_layer − b`
      ! blows up in the halo (worst at open corners) while the physical
      ! interior is healthy.  Physics-neutral: next step's stage-1
      ! `ocean_obc_fill_ghosts` re-fills these ghosts before any kernel
      ! reads them.  No-op for WALL/PERIODIC edges (bit-identical).
      if (present(bc)) call ocean_obc_refill_ghost_ssh(grid, bc, ms, dyn%bt_work%bt_H_ref)

      dyn%outer_step_count = dyn%outer_step_count + 1
   end subroutine ocean_dyn_step_split

   subroutine apply_deferred_tracer_step(grid, metrics, dyn, eos, hd, ms, dt, redi, varmix, bc)
      !! Lateral tracer diffusion of one thermo interval under
      !! `diabatic_first = .false.`: along-coordinate `tracer_hdiff`, then
      !! Redi neutral diffusion (coefficients built here, from the
      !! post-advection T/S/h), both with the FULL tracer dt, on the tracers
      !! the window drain has just advected.  Caller refreshes tracer ghosts.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_dyn_t), intent(in) :: dyn
      type(eos_t), intent(in) :: eos
      type(ocean_hdiff_tracer_t), intent(inout) :: hd
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      type(ocean_redi_t), intent(inout), optional :: redi
      type(ocean_varmix_t), intent(inout), optional :: varmix
      type(ocean_bc_state_t), intent(inout), optional :: bc
      real(wp) :: therm_dt

      therm_dt = dyn%therm_dt(dt)
      call profiler_start("ocean_tracer_hdiff")
      call tracer_hdiff(grid, metrics, hd, ms, therm_dt, active=.true., bc=bc)
      call profiler_stop("ocean_tracer_hdiff")
      if (present(redi)) then
         if (redi%enable) then
            call profiler_start("ocean_redi")
            call redi_calc_coeffs(grid, metrics, eos, redi, ms)
            if (present(varmix)) then
               if (varmix%enable) then
                  call redi_apply_flux(grid, metrics, redi, ms, therm_dt, &
                                       khtr_u_ext=varmix%khtr_u, khtr_v_ext=varmix%khtr_v, bc=bc)
               else
                  call redi_apply_flux(grid, metrics, redi, ms, therm_dt, bc=bc)
               end if
            else
               call redi_apply_flux(grid, metrics, redi, ms, therm_dt, bc=bc)
            end if
            call profiler_stop("ocean_redi")
         end if
      end if
   end subroutine apply_deferred_tracer_step

   subroutine apply_deferred_thermo(grid, metrics, dyn, vd, vmix, ss, ms, dt, sf, geo, epbl, kshear, vmix_tidal, wl)
      !! The tracer-changing thermo applies of one thermo interval, run once
      !! after the window drain (see `ocean_dyn_thermo_deferred`): surface
      !! heat/salt fluxes, shortwave + restoring, geothermal, ideal-age
      !! source, then the backward-Euler vertical tracer diffusion (+ KPP
      !! non-local tendencies).  The mixing coefficients are assembled FIRST
      !! (`vmix_build_coefficients`, slow solves refreshed) from the
      !! post-advection state and carried into the next interval's dynamics.
      !! Same order as the in-stage path otherwise (fluxes, then mixing).
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_dyn_t), intent(in) :: dyn
      type(ocean_vdiff_t), intent(inout) :: vd
      type(ocean_vmix_t), intent(inout) :: vmix
      type(ocean_surface_stress_t), intent(in) :: ss
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      type(ocean_surface_flux_t), intent(in), optional :: sf
      type(ocean_geothermal_t), intent(in), optional :: geo
      type(ocean_epbl_t), intent(inout), optional :: epbl
      type(ocean_kappa_shear_t), intent(inout), optional :: kshear
      type(ocean_tidal_mixing_t), intent(inout), optional :: vmix_tidal
      type(ocean_wombatlite_t), intent(inout), optional :: wl
         !! WOMBAT-lite slot (source step once per interval, after the ideal-age source).
      real(wp) :: therm_dt

      therm_dt = dyn%therm_dt(dt)
      ! Mixing coefficients FIRST, from the post-advection (drained,
      ! diffused) state: the slow column solves refresh here, and the kv
      ! assembled is what the next interval's dynamics carry (the stage
      ! chain no longer rebuilds it).  The EPBL sees the surface fluxes
      ! assembled after step N-1: ONE snapshot of the fluxes, held over the whole
      ! interval (at dt_therm_ratio > 1 it is not an interval mean; Reichl &
      ! Hallberg 2018 use the coupling-interval mean).
      call profiler_start("ocean_thermo_coeffs")
      if (vmix%use_closure) then
         call vmix_build_coefficients(grid, dyn, vmix, vd, ss, ms, dt, dyn%enable_thermodynamics, &
                                      sf, epbl, kshear, vmix_tidal, metrics)
      end if
      call profiler_stop("ocean_thermo_coeffs")
      call profiler_start("ocean_thermo_sources")
      if (dyn%bt_work%wetdry_enable) then
         call ocean_surface_flux_apply_tracers(grid, sf, ms, therm_dt, active=.true., &
                                               wet_dyn=dyn%bt_work%wd_wet_dyn, &
                                               heat_full_depth=dyn%bt_work%wd_heat_full_depth)
      else
         call ocean_surface_flux_apply_tracers(grid, sf, ms, therm_dt, active=.true.)
      end if
      ! Surface fresh-water MASS: once per interval, weight 1 (pred_corr only), after the
      ! deposit; `bt_eta` is re-derived before the remap in `ocean_dyn_step_split`.
      if (present(sf)) then
         call ocean_surface_fw_mass_step(grid, sf, ms, metrics%areaT, therm_dt, 1.0_wp, &
                                         active=.true.)
      end if
      call apply_sw_and_restore(grid, metrics, sf, ms, therm_dt, .true., wl=wl)
      call ocean_geothermal_apply_tracers(grid, geo, ms, therm_dt, active=.true.)
      call ocean_ideal_age_apply(grid, ms, therm_dt, active=.true.)
      ! WOMBAT-lite light + ecosystem source: ONCE per interval, with the interval's dt, on the state
      ! the surface fluxes just deposited into (the pools see this interval's T, S and thicknesses).
      if (present(wl)) then
         call ocean_wombatlite_source(grid, ms, wl, therm_dt, sf=sf, epbl=epbl, vmix=vmix)
      end if
      call profiler_stop("ocean_thermo_sources")
      call profiler_start("ocean_thermo_vdiff")
      if (vmix%use_closure) then
         call vdiff_apply_tracers(grid, vd, ms, therm_dt, kt_source=vmix%kt, ks_source=vmix%ks)
         if (vmix%use_kpp) then
            call vmix_apply_nonlocal_tendencies(grid, vmix, ms, therm_dt)
         end if
      else
         call vdiff_apply_tracers(grid, vd, ms, therm_dt)
      end if
      ! WOMBAT-lite: the coupled sinking solve of the particles `vdiff_apply_tracers` skipped.
      if (present(wl)) call ocean_wombatlite_sink(grid, ms, wl, therm_dt, vd, vmix)
      call profiler_stop("ocean_thermo_vdiff")
   end subroutine apply_deferred_thermo

   subroutine run_continuity_chain(grid, metrics, dyn, ct, hd, va, redi, varmix, ms, &
                                   dt, therm_dt, therm_active, is_lagrangian, &
                                   h_min_floor, mass_out_weight, row, &
                                   stage_id, step_id, bc, mle)
      !! The slow horizontal continuity + tracer chain (ghost fills, constrained
      !! continuity+tracer split, reservoirs, halo/wrap, tracer hdiff, Redi, vertical
      !! advection), extracted from `run_stage_split`.  pred_corr runs it AFTER the
      !! velocity update and implicit friction (forward-backward pairing, SPEC §2 C8);
      !! ssp_rk2 keeps it before the applies (bit-identical).  `row%tracers = .false.` selects
      !! the predictor's TR_MODE_NONE (SPEC §2 P9); `mass_out_weight` is the stage's budget
      !! and tracer-window weight (`split_stage_t%budget_weight`).
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_dyn_t), intent(inout) :: dyn
      type(continuity_t), intent(inout) :: ct
      type(ocean_hdiff_tracer_t), intent(inout) :: hd
      type(ocean_vertical_advection_t), intent(inout) :: va
      type(ocean_redi_t), intent(inout), optional :: redi
      type(ocean_varmix_t), intent(inout), optional :: varmix
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt, therm_dt
      logical, intent(in) :: therm_active, is_lagrangian
      real(wp), intent(in) :: h_min_floor, mass_out_weight
      type(split_stage_t), intent(in) :: row
      integer, intent(in) :: stage_id, step_id
      type(ocean_bc_state_t), intent(inout), optional :: bc
      type(ocean_mle_t), intent(inout), optional :: mle

      integer :: tr_mode
      real(wp) :: h_min_pass

      ! ---- 5. Ghost fills at open edges (before continuity PPM) ----
      ! Fill h_layer and tracer c ghosts at open-class edges (OPEN/TIDAL/CHAPMAN/NESTED)
      ! with zero-gradient (h) and upwind-aware (c) logic.  On CLAMPED edges the fill in
      ! rdb_continuity runs last and is the authority (clamps to clamped_tracer*h, matching
      ! the BT mode), so this fill's CLAMPED writes are overwritten.  No-op when bc is
      ! absent or all edges are WALL.
      if (present(bc)) then
         call ocean_obc_fill_ghosts(grid, bc, ms)
         ! The fill writes the open-edge ghost rows/columns over this tile's
         ! PHYSICAL span only; the corner cells beyond a seam (an MPI seam,
         ! OR the local wrap of a single-rank periodic axis) x an open-edge
         ! ghost row are someone else's fill, which only a refresh delivers,
         ! and the Lie-split advection's first pass reads them.  So refresh
         ! D0-unconditionally, NOT gated on ocean_halo_is_decomposed_x/y():
         ! the halo calls no-op on a single-rank non-periodic axis, re-wrap
         ! a single-rank periodic one and exchange when decomposed.
         ! Collective when decomposed (the gate is the GLOBAL tags).
         if (ocean_obc_any_open_edge(bc)) then
            call ocean_halo_centre(ms%h_layer, ms%nz_ml)
            call refresh_tracer_ghosts(grid, ms, bc=bc)
         end if
      end if

      ! ---- 5b. Slow horizontal continuity + tracer, constrained ----
      ! Pass `bt_uhbt, bt_vhbt` so the per-layer mass fluxes are
      ! renormalised to vertically sum to the barotropic-substep's transport.
      ! After apply_zonal + apply_meridional, `sum_k(h_layer)` equals
      ! `H_ref + bt_eta_end` to machine precision — no h rescale
      ! needed afterwards.  Tracer rides the same renormalised
      ! fluxes ⇒ a uniform `c` stays exact.
      call profiler_start("ocean_continuity")
      ! `mle_fold_active` is .true. on every step (FK transports recomputed every step).
      !
      ! Phase 2 (6b) cadence: ratio == 1 => TR_MODE_ADVECT (fused, bit-identical); ratio > 1
      ! => TR_MODE_ACCUMULATE (advance h, accumulate 1/2 flux*dt into ct%uhtr/vhtr per RK2
      ! stage, c frozen).  The drain runs once per window in `ocean_dyn_step_split`.
      ! Window weight = the stage's budget weight: ssp_rk2 averages two stages (0.5 each);
      ! pred_corr accumulates only in its corrector (1.0), the predictor being TR_MODE_NONE.
      if (.not. row%tracers) then
         ! pred_corr PREDICTOR (SPEC §2 P9): continuity advances h (into the
         ! provisional hp, discarded after the stage) and produces u_av via
         ! u_cor, but must not touch tracers or the advect window.
         tr_mode = TR_MODE_NONE
         if (carries_density(dyn, row)) tr_mode = TR_MODE_PROVISIONAL
      else if (dyn%dt_tracer_advect_ratio <= 1) then
         tr_mode = TR_MODE_ADVECT
      else
         tr_mode = TR_MODE_ACCUMULATE
      end if
      ! Conservative min-thickness mode: pass h_min=0 so continuity performs
      ! the RAW (non-injecting) h-update; the sub-floor layers are then repaired
      ! conservatively by ocean_apply_conservative_min_thickness below.  The
      ! legacy injecting floor stays the default (h_min=h_min_floor).
      h_min_pass = h_min_floor
      if (ct%conservative_floor) h_min_pass = 0.0_wp
      ! MOM6 time-mean fields (SPEC §2 C7/C9): stash h_in in h_av, average with
      ! h_out after continuity.  NOTE: under the present two-stage scheme this
      ! yields a PER-STAGE mean, not the per-step mean MOM6 forms; it becomes
      ! exact when S4 restructures the outer loop.  Nothing reads it until S3.
      call copy_field_3d(ms%h_layer, ms%h_av_layer, &
                         size(ms%h_layer, 1), size(ms%h_layer, 2), size(ms%h_layer, 3))
      ! SPEC S2b (`[ocean.bt] renorm_visc_rem`): forward `visc_rem_u/v`
      ! so the transport-matching inversion runs in the γ-weighted MOM6
      ! form (`u_cor = u + du·γ_k`, Jacobian `dy·h_marg·γ_k`) — a
      ! heavily-frictioned layer receives a smaller share of `du`.  Off ⇒
      ! the historical uniform-`du` renormaliser, bit-identical.
      if (dyn%bt_work%bt_renorm_visc_rem) then
         if (present(bc)) then
            call continuity_tracer_step_split(grid, metrics, ct, ms, dt, &
                                              uhbt=dyn%bt_work%bt_uhbt, &
                                              vhbt=dyn%bt_work%bt_vhbt, bc=bc, mle=mle, &
                                              mle_fold_active=.true., &
                                              tracer_mode=tr_mode, &
                                              h_min=h_min_pass, &
                                              visc_rem_u=dyn%bt_work%visc_rem_u, &
                                              visc_rem_v=dyn%bt_work%visc_rem_v, &
                                              u_cor=ms%u_av_layer, v_cor=ms%v_av_layer, &
                                              tr_accum_weight=mass_out_weight, &
                                              from_start=row%from_start)
         else
            call continuity_tracer_step_split(grid, metrics, ct, ms, dt, &
                                              uhbt=dyn%bt_work%bt_uhbt, &
                                              vhbt=dyn%bt_work%bt_vhbt, mle=mle, &
                                              mle_fold_active=.true., &
                                              tracer_mode=tr_mode, &
                                              h_min=h_min_pass, &
                                              visc_rem_u=dyn%bt_work%visc_rem_u, &
                                              visc_rem_v=dyn%bt_work%visc_rem_v, &
                                              u_cor=ms%u_av_layer, v_cor=ms%v_av_layer, &
                                              tr_accum_weight=mass_out_weight, &
                                              from_start=row%from_start)
         end if
      else if (present(bc)) then
         call continuity_tracer_step_split(grid, metrics, ct, ms, dt, &
                                           uhbt=dyn%bt_work%bt_uhbt, &
                                           vhbt=dyn%bt_work%bt_vhbt, bc=bc, mle=mle, &
                                           mle_fold_active=.true., &
                                           tracer_mode=tr_mode, &
                                           h_min=h_min_pass, &
                                           u_cor=ms%u_av_layer, v_cor=ms%v_av_layer, &
                                           tr_accum_weight=mass_out_weight, &
                                           from_start=row%from_start)
      else
         call continuity_tracer_step_split(grid, metrics, ct, ms, dt, &
                                           uhbt=dyn%bt_work%bt_uhbt, &
                                           vhbt=dyn%bt_work%bt_vhbt, mle=mle, &
                                           mle_fold_active=.true., &
                                           tracer_mode=tr_mode, &
                                           h_min=h_min_pass, &
                                           u_cor=ms%u_av_layer, v_cor=ms%v_av_layer, &
                                           tr_accum_weight=mass_out_weight, &
                                           from_start=row%from_start)
      end if
      ! MOM6 C9: h_av = 0.5*(h_in + h_out).
      call rk2_average_field_3d(ms%h_layer, ms%h_av_layer, &
                                size(ms%h_layer, 1), size(ms%h_layer, 2), size(ms%h_layer, 3))
      ! Conservative minimum-thickness borrow (isopycnal grounding stability), only when
      ! the knob is on and a positive floor is set (VCOORD_LAGRANGIAN, by the setup guard).
      ! The `check_h_positive` guard below is not applied under `conservative_floor`
      ! (h_min = 0: h is RAW and may be transiently negative, repaired by the borrow).
      ! With an injecting floor the clamp holds, so a negative there is a real defect.
      if (dyn%check_h_positive) then
         call check_h_positive_or_die(grid, ms, "after continuity_tracer_step_split", &
                                      0, dyn%outer_step_count + 1, &
                                      check_layers=.not. ct%conservative_floor)
      end if
      if (ct%conservative_floor .and. h_min_floor > 0.0_wp) then
         call profiler_start("ocean_min_thickness")
         call ocean_apply_conservative_min_thickness(grid, ms, ct%mt_h_new%data, &
                                                     ct%mt_grounded%data, h_min_floor)
         call profiler_stop("ocean_min_thickness")
         if (dyn%check_h_positive) then
            call check_h_positive_or_die(grid, ms, "after conservative_min_thickness", &
                                         0, dyn%outer_step_count + 1, check_layers=.true.)
         end if
      end if
      ! Mass budget: flux_h_layer now holds the total horizontal divergence;
      ! accumulate the boundary outflux for this RK2 stage (weight 0.5).
      call ocean_accumulate_mass_out(ms, ms%flux_h_layer, metrics%areaT, &
                                     grid%nghost, dt, mass_out_weight)
      call profiler_stop("ocean_continuity")
      call probe_dS(grid, ms, "after continuity_tracer_split", stage_id, step_id)

      ! Reservoir update (§1, v2): evolve tres toward T_int / T_data using
      ! the stage's wall-face mass_flux_*_layer values.  Called while those
      ! arrays still hold this stage's fluxes (before any overwrite).
      ! No-op when res_lscale_out == 0 and res_lscale_in == 0 (default).
      if (present(bc) .and. row%relax_tracers) call ocean_obc_update_reservoirs(grid, bc, ms, dt)

      ! Post-continuity periodic wrap (design §1.5): re-wrap h_layer and
      ! tracers after the Lie-split continuity step and before hdiff, so
      ! the horizontal diffusion kernel reads correct ghost-zone values.
      ! No-op when neither periodic axis is set.
      ! O2: unconditional multi-rank ghost exchange (D0 — no-op on 1 rank).
      call ocean_halo_exchange_ml_state(ms)
      if (present(bc)) call ocean_periodic_wrap_state(grid, bc, ms, &
                                                      skip_x=ocean_halo_is_decomposed_x(), skip_y=ocean_halo_is_decomposed_y())
      ! Tripolar north-fold after the post-continuity periodic wrap, so
      ! hdiff reads fold-consistent ghost values at the seam.
      if (present(bc)) call ocean_fold_wrap_state(grid, bc, ms)

      call profiler_start("ocean_tracer_hdiff")
      ! diabatic_first = .false. (N > 1): hdiff + Redi run once per interval in
      ! `apply_deferred_tracer_step`, after the window drain, with the full
      ! tracer dt -- here they would act on the held (pre-drain) c.
      call tracer_hdiff(grid, metrics, hd, ms, therm_dt, &
                        active=therm_active .and. .not. dyn%thermo_deferred(), bc=bc)
      call profiler_stop("ocean_tracer_hdiff")
      call probe_dS(grid, ms, "after tracer_hdiff", stage_id, step_id)

      ! Redi neutral diffusion (capability [3]) — Phase B.  AUGMENTS the
      ! along-coordinate `tracer_hdiff` above with the rotated (along-
      ! isopycnal) flux, using the Phase-A coefficients built once this
      ! outer step.  THERMO cadence (self-gated inside on `therm_active`
      ! via the same `is_thermo_step` window the coeffs were built under).
      ! No-op when absent / disabled / khtr<=0.
      if (present(redi) .and. therm_active .and. .not. dyn%thermo_deferred()) then
         call profiler_start("ocean_redi")
         ! VarMix seam: feed Redi the spatially-varying KhTr when VarMix is
         ! enabled; otherwise Redi falls back to its scalar khtr.
         if (present(varmix)) then
            if (varmix%enable) then
               call redi_apply_flux(grid, metrics, redi, ms, therm_dt, &
                                    khtr_u_ext=varmix%khtr_u, khtr_v_ext=varmix%khtr_v, bc=bc)
            else
               call redi_apply_flux(grid, metrics, redi, ms, therm_dt, bc=bc)
            end if
         else
            call redi_apply_flux(grid, metrics, redi, ms, therm_dt, bc=bc)
         end if
         call profiler_stop("ocean_redi")
      end if
      ! ---- Vertical advection (Eulerian-z only) ----
      ! In Eulerian-z the vertical w-divergence cancels the horizontal flux divergence per
      ! layer, pinning `h_layer` to reference.  In Lagrangian mode it is skipped: h_layer
      ! evolves under horizontal continuity alone, and the end-of-step ALE remap relayers
      ! it onto `vcoord%target_h`.  Skipping avoids the surface F(nz+1) = 0 vs w(nz+1) != 0
      ! CWC inconsistency that seeds salt-baroclinic instability under realistic beta_S.
      if (.not. is_lagrangian) then
         call profiler_start("ocean_vertical_advect")
         call compute_w_from_continuity(grid, va, ms)
         call probe_dS(grid, ms, "after compute_w_from_cont", stage_id, step_id)
         call tracer_advect_vertical(grid, va, ms, therm_dt, active=therm_active)
         call probe_dS(grid, ms, "after tracer_advect_vertical", stage_id, step_id)
         call profiler_stop("ocean_vertical_advect")
         ! The two column-local kernels above ran AFTER the post-continuity exchange and
         ! advanced ghost columns of h_layer and the tracers with the tile's OWN
         ! `flux_h_layer` (never exchanged), so a ghost column ends the step different
         ! from its owner.  Refresh h and the tracers from their owners (exchange,
         ! periodic wrap, tripolar fold).  Unconditional on decomposition.  Cannot move
         ! before the post-continuity refresh: tracer_hdiff / Redi sit between and would
         ! act on post-vertical-advection tracers.
         call ocean_halo_exchange_ml_state(ms)
         if (present(bc)) then
            call ocean_periodic_wrap_state(grid, bc, ms, skip_x=ocean_halo_is_decomposed_x(), &
                                           skip_y=ocean_halo_is_decomposed_y())
            call ocean_fold_wrap_state(grid, bc, ms)
         end if
      end if
   end subroutine run_continuity_chain

   subroutine run_gm_step(grid, metrics, dyn, eos, ct, va, ms, dt, gm, slopes, varmix, &
                          wavespeed, vcoord, bc)
      !! Gent-McWilliams thickness diffusion as its OWN sequential operator, run once
      !! per outer step AFTER the dynamics (MOM6 calls `thickness_diffuse` after the
      !! dynamics step).  (1) `gm_compute_transports` fills `uhD`/`vhD` and `gm_src` from
      !! the thickness the dynamics left; (2) `continuity_gm_apply` moves `h_layer` and
      !! the tracers by them, so the per-face cap `A*(h - H_VANISHED)/(4*dt)` bounds what
      !! is there; (3) `eulerian_z` only: the bolus divergence is cancelled vertically;
      !! (4) h and tracer ghosts are refreshed.
      !!
      !! Every outer step with the outer `dt`.  No-op when GM is absent or disabled, the
      !! slopes slot is absent, or thermodynamics is off.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_dyn_t), intent(inout) :: dyn
      type(eos_t), intent(in) :: eos
      type(continuity_t), intent(inout) :: ct
      type(ocean_vertical_advection_t), intent(inout) :: va
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      type(ocean_gm_t), intent(inout), optional :: gm
      type(ocean_slopes_t), intent(inout), optional :: slopes
      type(ocean_varmix_t), intent(inout), optional :: varmix
      type(ocean_wave_speed_t), intent(inout), optional :: wavespeed
      type(ocean_vcoord_t), intent(in), optional :: vcoord
      type(ocean_bc_state_t), intent(inout), optional :: bc

      integer :: tr_mode
      logical :: use_ext, is_eulerian
      real(wp) :: budget_w

      if (.not. present(gm)) return
      if (.not. present(slopes)) return
      if (.not. gm%enable) return
      if (.not. dyn%enable_thermodynamics) return

      call profiler_start("ocean_gm")
      use_ext = .false.
      if (present(varmix) .and. present(wavespeed)) use_ext = varmix%enable
      if (gm%use_ebt_struct .and. .not. present(wavespeed)) then
         error stop "run_gm_step: use_ebt_struct needs the wave-speed slot"
      end if
      if (gm%use_fgnv .and. .not. present(wavespeed)) then
         error stop "run_gm_step: use_fgnv needs the wave-speed slot"
      end if
      if (gm%use_ebt_struct .and. gm%use_fgnv) then
         if (use_ext) then
            call gm_compute_transports(grid, metrics, gm, slopes, ms, dt, &
                                       khth_ext_u=varmix%khth_u, khth_ext_v=varmix%khth_v, &
                                       ebt_struct=wavespeed%ebt_struct, &
                                       cg1=wavespeed%cg1)
         else
            call gm_compute_transports(grid, metrics, gm, slopes, ms, dt, &
                                       ebt_struct=wavespeed%ebt_struct, &
                                       cg1=wavespeed%cg1)
         end if
      else if (gm%use_ebt_struct .and. .not. gm%use_fgnv) then
         if (use_ext) then
            call gm_compute_transports(grid, metrics, gm, slopes, ms, dt, &
                                       khth_ext_u=varmix%khth_u, khth_ext_v=varmix%khth_v, &
                                       ebt_struct=wavespeed%ebt_struct)
         else
            call gm_compute_transports(grid, metrics, gm, slopes, ms, dt, &
                                       ebt_struct=wavespeed%ebt_struct)
         end if
      else if (.not. gm%use_ebt_struct .and. gm%use_fgnv) then
         if (use_ext) then
            call gm_compute_transports(grid, metrics, gm, slopes, ms, dt, &
                                       khth_ext_u=varmix%khth_u, khth_ext_v=varmix%khth_v, &
                                       cg1=wavespeed%cg1)
         else
            call gm_compute_transports(grid, metrics, gm, slopes, ms, dt, &
                                       cg1=wavespeed%cg1)
         end if
      else if (.not. gm%use_ebt_struct .and. .not. gm%use_fgnv) then
         if (use_ext) then
            call gm_compute_transports(grid, metrics, gm, slopes, ms, dt, &
                                       khth_ext_u=varmix%khth_u, khth_ext_v=varmix%khth_v)
         else
            call gm_compute_transports(grid, metrics, gm, slopes, ms, dt)
         end if
      end if
      ! MEKE's GM source from the work of the FINAL transports (before they
      ! move `h`): `gm_src_form = "work"`.  Inert otherwise.
      ! The outermost ghost ring sees only its inward faces, so its work is
      ! short; MEKE never exchanges its own field, and that short source
      ! would grow in the ghost MEKE and reach owned faces through the
      ! geometric-mean `khth` feed.  Refresh the ghosts from their owners.
      if (gm%src_work) then
         call gm_work_source(grid, metrics, eos, gm, slopes, ms)
         call ocean_halo_centre(gm%gm_src, device_resident=.true.)
      end if

      tr_mode = TR_MODE_ADVECT
      if (dyn%dt_tracer_advect_ratio > 1) tr_mode = TR_MODE_ACCUMULATE
      ! Post-average budget weight: the console multiplies the heat/salt
      ! accumulators by the scheme's budget weight (0.5 ssp_rk2, 1
      ! pred_corr); this operator runs once, after the average.
      budget_w = drain_post_weight(dyn)
      is_eulerian = .false.
      if (present(vcoord)) is_eulerian = vcoord%coord_type == VCOORD_EULERIAN_Z
      if (present(bc)) then
         call continuity_gm_apply(grid, metrics, ct, ms, gm, dt, budget_w, tr_mode, bc=bc, &
                                  set_flux_h=is_eulerian)
      else
         call continuity_gm_apply(grid, metrics, ct, ms, gm, dt, budget_w, tr_mode, &
                                  set_flux_h=is_eulerian)
      end if
      if (is_eulerian) then
         ! Pin the Eulerian layers: the vertical w-divergence cancels the
         ! bolus divergence `continuity_gm_apply` left in `flux_h_layer`,
         ! carrying the tracers with it.  Column-local, so it runs BEFORE
         ! the ghost refresh below: a ghost column's `flux_h_layer` is the
         ! tile's own (the outermost ghost face carries no bolus), not its
         ! owner's, so a ghost advanced here and NOT refreshed afterwards
         ! made the step depend on where the seam fell (eulerian_z cells of
         ! the compatibility matrix's DECOMP leg).
         call compute_w_from_continuity(grid, va, ms)
         call tracer_advect_vertical(grid, va, ms, dt)
      end if
      ! Windowed tracers (ACCUMULATE) held c through the GM pass: only h/u/v moved.
      call ocean_halo_exchange_ml_state(ms, tracers=(tr_mode /= TR_MODE_ACCUMULATE .or. is_eulerian))
      if (present(bc)) then
         call ocean_periodic_wrap_state(grid, bc, ms, skip_x=ocean_halo_is_decomposed_x(), &
                                        skip_y=ocean_halo_is_decomposed_y())
         call ocean_fold_wrap_state(grid, bc, ms)
      end if
      if (dyn%check_h_positive) then
         call check_h_positive_or_die(grid, ms, "after the GM operator", 3, &
                                      dyn%outer_step_count + 1, check_layers=.true.)
      end if
      call profiler_stop("ocean_gm")
      call probe_dS(grid, ms, "after GM", 3, dyn%outer_step_count + 1)
   end subroutine run_gm_step

   subroutine run_meke_step(grid, metrics, gm, varmix, wavespeed, hv, ms, dt, meke)
      !! Thin dispatcher: call `meke_step` only when the MEKE slot is present
      !! AND enabled, forwarding the (also-optional) VarMix + wavespeed slots
      !! so the feedback seam + length scales engage when those are on.
      !! `meke_step` itself no-ops on `enable=.false.`; this guard avoids the
      !! call (and the present-propagation noise) when the slot is absent.
      !! `hv%ke_diss` (the lateral-viscosity KE dissipation rate) is forwarded
      !! for the frictional source; it is 0 unless `hv%compute_ke_diss` is set
      !! (and `meke%frcoeff<0` ignores it) ⇒ inert by default.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_gm_t), intent(in) :: gm
      type(ocean_varmix_t), intent(inout), optional :: varmix
      type(ocean_wave_speed_t), intent(in), optional :: wavespeed
      type(ocean_horizontal_viscosity_t), intent(in) :: hv
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: dt
      type(ocean_meke_t), intent(inout), optional :: meke

      if (.not. present(meke)) return
      if (.not. meke%enable) return
      call meke_step(grid, metrics, meke, gm, varmix, wavespeed, ms, dt, &
                     ke_diss_ext=hv%ke_diss)
   end subroutine run_meke_step

   pure function gm_refreshes_varmix(gm, slopes, dyn) result(refreshes)
      !! `.true.` when the GM block below this step already calls
      !! `varmix_compute` (GM present + enabled + slopes present, at a
      !! thermo step) — so the standalone Gap-1 resolution-function refresh
      !! must NOT run it again (avoids a double compute and preserves the
      !! GM+VarMix slope ordering bit-for-bit).
      type(ocean_gm_t), intent(in), optional :: gm
      type(ocean_slopes_t), intent(in), optional :: slopes
      type(ocean_dyn_t), intent(in) :: dyn
      logical :: refreshes
      refreshes = .false.
      if (.not. present(gm)) return
      if (.not. present(slopes)) return
      if (.not. gm%enable) return
      refreshes = dyn%enable_thermodynamics .and. dyn%is_gm_refresh_step()
   end function gm_refreshes_varmix

   pure function lateral_mix_uses_resoln(lateral_mix, varmix) result(uses)
      !! `.true.` when the lateral-mix compute call should be handed the
      !! VarMix resolution-function face fields (Gap 1): the lateral-mix
      !! slot is present + initialised with `resoln_scaled_visc`, AND VarMix
      !! is present + enabled (so `res_fn_u/v` carry a valid, up-to-date
      !! resolution function).  Either absent / off ⇒ unscaled coefficients
      !! (bit-identical).
      type(ocean_lateral_mix_t), intent(in), optional :: lateral_mix
      type(ocean_varmix_t), intent(in), optional :: varmix
      logical :: uses
      uses = .false.
      if (.not. present(lateral_mix)) return
      if (.not. present(varmix)) return
      if (.not. lateral_mix%is_init) return
      uses = lateral_mix%resoln_scaled_visc .and. varmix%enable
   end function lateral_mix_uses_resoln

   subroutine check_h_positive_or_die(grid, ms, label, stage, outer_step, check_layers)
      !! `[ocean.isopycnal] check_h_positive` guard: abort on the FIRST negative layer
      !! thickness, naming the producing stage, the offending `(i,j,k)` and the column's
      !! thickness profile.  Unreachable under `conservative_floor` (`h_min = 0` clamps,
      !! and the borrow only redistributes within a column), so a trip is a real defect.
      !! Cheap: one device-side min-reduction on the healthy path.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      character(len=*), intent(in) :: label
         !! Pipeline stage that last wrote `h_layer` (e.g. "after continuity").
      integer, intent(in) :: stage, outer_step
      logical, intent(in) :: check_layers
         !! `.true.` => also abort on a negative single LAYER.  Pass `.false.`
         !! between the raw continuity update and the conservative borrow,
         !! where a transiently negative layer is legal; the column-total
         !! check runs unconditionally either way.
      integer :: i, j, k, ig, i0, i1, j0, j1, ib, jb, kb
      real(wp) :: h_min, col_sum, col_min, worst, acc

      ig = grid%nghost
      i0 = ig + 1
      i1 = grid%nx_total - ig
      j0 = ig + 1
      j1 = grid%ny_total - ig

      ! Column TOTAL is the invariant that always holds.  A negative single
      ! LAYER is legal between the raw continuity update and the conservative
      ! borrow (see the call-site comment), but no column may ever reach a
      ! non-positive total — and if one does, `min_thickness_target_column`'s
      ! degenerate branch (`total <= nz*h_floor`) spreads that negative total
      ! uniformly over every layer, poisoning the whole column silently.
      ! Catching the total here names the stage that evacuated the column.
      call chp_min_impl(size(ms%h_layer, 1), size(ms%h_layer, 2), ms%nz_ml, i0, i1, j0, j1, &
                        check_layers, ms%h_layer, col_min, h_min)
      if (h_min >= 0.0_wp .and. col_min > 0.0_wp) return

      ! Abort path.  Pull the COMPONENT array, never the aggregate `ms` — an
      ! aggregate D->H copy overwrites the host allocatable descriptors with
      ! DEVICE addresses and the next host read segfaults.
      !$acc update self(ms%h_layer)

      ! Locate the worst column: if a column total went non-positive that is
      ! the primary failure, so report the most-negative TOTAL.  Otherwise
      ! report the column holding the most-negative single layer.
      ib = i0
      jb = j0
      worst = huge(1.0_wp)
      if (col_min <= 0.0_wp) then
         do j = j0, j1
            do i = i0, i1
               acc = 0.0_wp
               do k = 1, ms%nz_ml
                  acc = acc + ms%h_layer(i, j, k)
               end do
               if (acc < worst) then
                  worst = acc
                  ib = i
                  jb = j
               end if
            end do
         end do
      else
         do k = 1, ms%nz_ml
            do j = j0, j1
               do i = i0, i1
                  if (ms%h_layer(i, j, k) < worst) then
                     worst = ms%h_layer(i, j, k)
                     ib = i
                     jb = j
                  end if
               end do
            end do
         end do
      end if
      ! Thinnest layer within the reported column.
      kb = 1
      do k = 1, ms%nz_ml
         if (ms%h_layer(ib, jb, k) < ms%h_layer(ib, jb, kb)) kb = k
      end do

      write (output_unit, "(a)") repeat("=", 68)
      if (col_min <= 0.0_wp) then
         write (output_unit, '("[h-guard] NON-POSITIVE COLUMN TOTAL (column evacuated)")')
      else
         write (output_unit, '("[h-guard] NEGATIVE LAYER THICKNESS")')
      end if
      write (output_unit, '("[h-guard]   stage      : ", a)') trim(label)
      write (output_unit, '("[h-guard]   outer step : ", i0, "   rk2 stage : ", i0)') &
         outer_step, stage
      write (output_unit, '("[h-guard]   at (i,j,k) : ", i0, ", ", i0, ", ", i0, &
                          &"   (physical i0/j0 = ", i0, "/", i0, ")")') &
         ib, jb, kb, i0, j0
      write (output_unit, '("[h-guard]   thinnest k : ", i0, "   h = ", es13.5)') &
         kb, ms%h_layer(ib, jb, kb)
      write (output_unit, '("[h-guard]   min layer h over interior  : ", es13.5)') h_min
      write (output_unit, '("[h-guard]   min column total over interior : ", es13.5)') col_min
      col_sum = 0.0_wp
      do k = 1, ms%nz_ml
         col_sum = col_sum + ms%h_layer(ib, jb, k)
      end do
      write (output_unit, '("[h-guard]   column sum : ", es13.5)') col_sum
      write (output_unit, '("[h-guard]   column profile (k, h):")')
      do k = 1, ms%nz_ml
         write (output_unit, '("[h-guard]     ", i4, "  ", es14.6)') k, ms%h_layer(ib, jb, k)
      end do
      write (output_unit, "(a)") repeat("=", 68)
      flush (output_unit)
      error stop "h-guard: negative layer thickness (see [h-guard] block above)"
   end subroutine check_h_positive_or_die

   pure subroutine chp_min_impl(nx, ny, nz, i0, i1, j0, j1, check_layers, h_layer, col_min, h_min)
      !! Healthy-path reductions of `check_h_positive_or_die`: min column total and,
      !! with `check_layers`, min single layer.  Flat explicit-shape impl: indexing
      !! `ms%` components in the loops makes ifx re-map the parent object per launch.
      integer, intent(in) :: nx, ny, nz, i0, i1, j0, j1
      logical, intent(in) :: check_layers
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(out) :: col_min, h_min
      integer :: i, j, k
      real(wp) :: col_sum

      col_min = huge(1.0_wp)
      do concurrent(j=j0:j1, i=i0:i1) local(k, col_sum) reduce(min:col_min)
         col_sum = 0.0_wp
         do k = 1, nz
            col_sum = col_sum + h_layer(i, j, k)
         end do
         col_min = min(col_min, col_sum)
      end do

      h_min = huge(1.0_wp)
      if (check_layers) then
         do concurrent(k=1:nz, j=j0:j1, i=i0:i1) reduce(min:h_min)
            h_min = min(h_min, h_layer(i, j, k))
         end do
      end if
   end subroutine chp_min_impl

   subroutine check_remap_preconditions_or_die(grid, vcoord, nz, outer_step)
      !! `[vcoord] remap_check_preconditions` guard (audit V5, V6).  The per-column
      !! overlap sweep needs two caller-guaranteed preconditions: non-negative thicknesses
      !! (a negative source `h` makes the interface stack non-monotone and creates tracer
      !! mass silently) and equal column totals (a short target deletes the tail, a long
      !! one integrates it as q = 0).  A trip localises a producer defect, so it aborts
      !! rather than clamping.  Runs after `ocean_apply_ale_remap_step` so the judged pair
      !! `(remap_h_old, target_h)` is intact.  Default off; one reduction per THERMO step.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vcoord_t), intent(in) :: vcoord
      integer, intent(in) :: nz
         !! Number of layers (`ms%nz_ml`).
      integer, intent(in) :: outer_step
         !! Outer-step index, for the abort message.

      integer :: n_bad
      real(wp) :: worst_rel, worst_neg
      character(len=320) :: msg

      if (.not. vcoord%remap_check_preconditions) return
      if (.not. vcoord%is_init) return

      call ocean_remap_scan_preconditions(grid%nx_total, grid%ny_total, nz, &
                                          vcoord%remap_h_old, vcoord%target_h, &
                                          OCEAN_REMAP_PRECOND_RTOL, &
                                          n_bad, worst_rel, worst_neg)
      if (n_bad <= 0) return

      write (msg, '("ALE remap preconditions violated at outer step ", i0, ": ", i0, &
             &" column(s); worst relative column-total mismatch ", es12.5, &
             &" (tolerance ", es12.5, "); most negative thickness ", es12.5)') &
         outer_step, n_bad, worst_rel, OCEAN_REMAP_PRECOND_RTOL, worst_neg
      call logger%error(trim(msg))
      call logger%error("The overlap sweep assumes non-negative thicknesses and "// &
                        "equal column totals; outside them it silently creates or "// &
                        "deletes tracer mass.  Fix the producer (the vcoord target "// &
                        "builder, or continuity), not the remap.")
      error stop "ALE remap precondition violated (remap_check_preconditions)"
   end subroutine check_remap_preconditions_or_die

   subroutine probe_dS(grid, ms, label, stage, outer_step)
      !! Debug-gated diagnostic.  Pulls `h_layer` + `c_S` from device
      !! and prints `max|c_S - bcdiag_S_ref|` over interior
      !! columns.  Early-returns when `bcdiag_enabled = .false.` or
      !! after `bcdiag_step_limit` outer steps have completed.
      !!
      !! Used to localise where the first 9e-5 dS jump enters during
      !! one outer step of `geostrophic_adjust` under realistic β_S.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      character(len=*), intent(in) :: label
      integer, intent(in) :: stage, outer_step

      integer :: i, j, k, iS, ig, i0, i1, j0, j1
      real(wp) :: max_dS, dS

      if (.not. bcdiag_enabled) return
      if (outer_step > bcdiag_step_limit) return
      if (ms%idx_salinity <= 0) return
      if (.not. allocated(ms%tracers)) return

      iS = ms%idx_salinity
      !$acc update self(ms%h_layer, ms%tracers(iS)%c)

      ig = grid%nghost
      i0 = ig + 1
      i1 = grid%nx_total - ig
      j0 = ig + 1
      j1 = grid%ny_total - ig

      max_dS = 0.0_wp
      do k = 1, ms%nz_ml
         do j = j0, j1
            do i = i0, i1
               if (ms%h_layer(i, j, k) > 0.0_wp) then
                  dS = abs(ms%tracers(iS)%c(i, j, k) - bcdiag_S_ref)
                  if (dS > max_dS) max_dS = dS
               end if
            end do
         end do
      end do

      write (output_unit, '("[bcdiag] step=", i0, " stage=", i0, " ", a40, " max|dS|=", es12.4)') &
         outer_step, stage, label, max_dS
      flush (output_unit)
   end subroutine probe_dS

   subroutine probe_h_vs_eta_residual(grid, ms, bt_work, stage, outer_step)
      !! Debug probe: print max|sum_k(h_layer) - (H_ref + bt_eta_end)|
      !! over interior cells.  In Eulerian-z this is forced to zero
      !! by `apply_bt_correction`'s h-rescale.  In Lagrangian mode
      !! the rescale is skipped, so this residual is what the slow
      !! continuity actually drifts to (expected to be FP).  Watching
      !! how it grows over time across many outer steps is what
      !! pins down whether the long-run momentum NaN is FP
      !! accumulation in `sum_k(h_layer) - H - bt_eta_end`.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(barotropic_workstate_t), intent(in) :: bt_work
      integer, intent(in) :: stage, outer_step

      integer :: i, j, k, i0, i1, j0, j1, ig
      real(wp) :: max_res, sum_h, target_h, res

      if (.not. bcdiag_enabled) return
      if (outer_step > bcdiag_step_limit) return

      !$acc update self(ms%h_layer, bt_work%bt_eta_end, bt_work%bt_H_ref)

      ig = grid%nghost
      i0 = ig + 1
      i1 = grid%nx_total - ig
      j0 = ig + 1
      j1 = grid%ny_total - ig

      max_res = 0.0_wp
      do j = j0, j1
         do i = i0, i1
            sum_h = 0.0_wp
            do k = 1, ms%nz_ml
               sum_h = sum_h + ms%h_layer(i, j, k)
            end do
            target_h = bt_work%bt_H_ref(i, j) + bt_work%bt_eta_end(i, j)
            res = abs(sum_h - target_h)
            if (res > max_res) max_res = res
         end do
      end do

      write (output_unit, &
             '("[bcdiag] step=", i0, " stage=", i0, " ", a40, " max|h_sum - (H+eta_end)|=", es12.4)') &
         outer_step, stage, "h_vs_eta_residual", max_res
      flush (output_unit)
   end subroutine probe_h_vs_eta_residual

   ! allow(S901)
   subroutine run_stage_split(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
                              va, hd, vd, vmix, ms, dt, n_inner, row, sf, geo, stage, vcoord, bc, sp, t, &
                              lateral_mix, epbl, kshear, mle, redi, varmix, vmix_tidal, meke, &
                              eta_forcing, td, cav, eta_pf_seam, &
                              ice_lam_u, ice_uref_u, ice_lam_v, ice_uref_v, wl)
      !! One FE stage of the split-explicit step.  See the
      !! `ocean_dyn_step_split` header for the design.
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in), optional :: ice_lam_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: ice_uref_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: ice_lam_v(grid%nx_total, grid%ny_total + 1)
      real(wp), intent(in), optional :: ice_uref_v(grid%nx_total, grid%ny_total + 1)
         !! Implicit ice-ocean drag (`ocean_sea_ice_t%dync%lam_u` ...): rate `lambda` [m/s] and
         !! the reference ocean velocity on the faces, all four or none, forwarded verbatim to
         !! `vdiff_apply_momentum`'s surface-row fold.  Absent (or an unallocated actual) =>
         !! bit-identical.  EXPLICIT SHAPE on every frame, for the reason written out on
         !! `vdiff_apply_momentum`.
      type(ocean_wombatlite_t), intent(inout), optional :: wl
         !! WOMBAT-lite slot: its light + ecosystem source step runs once per thermo interval
         !! (`sources`), from `apply_deferred_thermo` when the thermo applies are deferred, else from
         !! the corrector stage next to the ideal-age source. Absent / `sources` off: nothing.
      type(ocean_metrics_t), intent(in) :: metrics
         !! Curvilinear horizontal metrics — forwarded to the PGF (and,
         !! in slice 2, the other geometry-aware kernels).
      type(ocean_dyn_t), intent(inout) :: dyn
      type(eos_t), intent(in) :: eos
      type(coriolis_adv_t), intent(inout) :: cor
      type(continuity_t), intent(inout) :: ct
      type(ocean_pressure_force_t), intent(inout) :: pgf
      type(ocean_horizontal_viscosity_t), intent(inout) :: hv
      type(ocean_bottom_drag_t), intent(inout) :: bd
      type(ocean_top_drag_t), intent(inout), optional :: td
         !! Ice-shelf TOP-drag slot (`[ocean.tdrag]`).  OPTIONAL so the
         !! many direct `ocean_dyn_step*` / `run_stage*` call sites in the
         !! test suite need no churn; the production driver always passes
         !! it.  Absent, or present and disabled, => no kernel launch and
         !! a bit-identical step.
      type(ocean_cavity_flux_t), intent(inout), optional :: cav
         !! Ice-shelf basal-melt slot (`[ocean.cavity_melt]`).  OPTIONAL like
         !! `td`: absent, disabled or `freshwater="virtual"` => no kernel launch.
         !! Threaded here, not applied in `engine_step_finalize`, so the real
         !! freshwater volume is spent in the SAME stage, at the same weight and
         !! `melt` value as the salt and heat surface-flux halves (see
         !! `ocean_cavity_mass_step`).
      type(ocean_surface_stress_t), intent(inout) :: ss
      type(ocean_vertical_advection_t), intent(inout) :: va
      type(ocean_hdiff_tracer_t), intent(inout) :: hd
      type(ocean_vdiff_t), intent(inout) :: vd
      type(ocean_vmix_t), intent(inout) :: vmix
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      integer, intent(in) :: n_inner
      type(split_stage_t), intent(in) :: row
         !! This stage's settings (`rdb_split_stage_table`).
      type(ocean_surface_flux_t), intent(in), optional :: sf
      type(ocean_geothermal_t), intent(in), optional :: geo
         !! Geothermal bottom-heat-flux slot.  See `ocean_dyn_step_split`.
      integer, intent(in), optional :: stage
         !! Outer stage index, for the debug probes only: what the stage
         !! does comes from `row`.
      type(ocean_vcoord_t), intent(in), optional :: vcoord
         !! Vertical-coordinate state.  When present and
         !! `coord_type /= VCOORD_EULERIAN_Z` the stage runs in
         !! Lagrangian mode: vertical advection is skipped (no
         !! `compute_w_from_continuity` / `tracer_advect_vertical`)
         !! and `apply_bt_correction`'s h-rescale is skipped.  The
         !! MOM6-constrained slow continuity makes `sum_k(h_layer)`
         !! self-consistent with the barotropic-substep η; the ALE remap at
         !! the end of the outer step relayers (h, c) onto
         !! `vcoord%target_h` conservatively.  Absent or EULERIAN_Z
         !! ⇒ the historical Eulerian-z code path.
      type(ocean_bc_state_t), intent(inout), optional :: bc
         !! Open-boundary config forwarded straight to the barotropic substep.
         !! Absent / all-OBC_WALL keeps the closed-wall path.
      type(ocean_sponge_t), intent(in), optional :: sp
         !! Map-driven sponge slot (PR-23).  See `ocean_dyn_step_split`.
      real(wp), intent(in), optional :: t
         !! Wall-clock time for OBC_TIDAL constituent evaluation.
      type(ocean_lateral_mix_t), intent(inout), optional :: lateral_mix
         !! Flow-aware lateral closure.  See the matching arg on
         !! `ocean_dyn_step_split`.
      type(ocean_epbl_t), intent(inout), optional :: epbl
         !! EPBL slot.  See the matching arg on `ocean_dyn_step_split`.
      type(ocean_kappa_shear_t), intent(inout), optional :: kshear
         !! Kappa-shear slot.  See `ocean_dyn_step_split`.
      type(ocean_tidal_mixing_t), intent(inout), optional :: vmix_tidal
         !! Tidal-mixing slot.  See `ocean_dyn_step_split`.
      type(ocean_mle_t), intent(inout), optional :: mle
         !! Fox-Kemper MLE slot (B5).  Forwarded to
         !! `continuity_tracer_step_split` to fold the precomputed
         !! `uhml`/`vhml` into the mass fluxes.  See `ocean_dyn_step_split`.
      type(ocean_redi_t), intent(inout), optional :: redi
         !! Redi neutral-diffusion slot (capability [3]).  The Phase-A
         !! coefficients are precomputed in `ocean_dyn_step_split`; here
         !! Phase B (`redi_apply_flux`) adds the rotated tracer flux after
         !! the along-coordinate `tracer_hdiff`, at THERMO cadence.
      type(ocean_varmix_t), intent(inout), optional :: varmix
         !! VarMix coefficient slot (capability [4]).  When enabled, its
         !! per-face `khtr_u`/`khtr_v` feed the Redi flux (the Visbeck KhTr
         !! seam); absent / disabled ⇒ Redi uses its scalar `khtr`.
      type(ocean_meke_t), intent(in), optional :: meke
         !! MEKE slot (capability [5]).  Read-only here: when
         !! `meke%backscatter` is on, its `ku` field is injected into the
         !! resolved per-face harmonic viscosity right after
         !! `ocean_lateral_mix_compute` (the energy-return seam, Gap 2).
         !! Absent / `backscatter` off ⇒ bit-identical.
      real(wp), intent(in), optional :: eta_forcing(grid%nx_total, grid%ny_total)
      real(wp), intent(in), optional :: eta_pf_seam(grid%nx_total, grid%ny_total)
         !! The part of the `eta_forcing` seam that ALSO reaches the slow PGF
         !! (`eta_ib` when `[ocean.pgf] p_top_in_bc` puts `p_surf` in the
         !! FV_MOM6 top BC).  Absent ⇒ the slow PGF carries no seam load.
         !! Read only under `[ocean.bt] bc_pgf_forcing`.
         !! Equilibrium-tide elevation (C1), held static across the inner
         !! substep loop.  Forwarded to `barotropic_substep_nonlinear`'s
         !! PGF; absent ⇒ bit-identical.

      integer :: nx_face, ny_uface, nx_vface, ny_face
      integer :: stage_id, step_id
      integer :: bc_w_drv, bc_e_drv, bc_s_drv, bc_n_drv
         !! Per-edge BC tags used for the slow-path transport wall-zeroing.
         !! Default OBC_WALL; overridden from bc%<edge>%bc_type when bc is present.
      logical :: has_w_drv, has_e_drv, has_s_drv, has_n_drv
         !! Physical-edge flags for the transport wall-zeroing.  .true. = physical
         !! domain edge (WALL zero applies); .false. = MPI seam (halo owns it, O0).
      logical :: is_lagrangian, therm_active, flux_active
      logical :: ke_per_x, ke_per_y
         !! GLOBAL periodic-axis tags for the KE probe (rank-uniform).
      logical :: sponge_maps_on
      logical :: sponge_seam
         !! .true. when the map-driven sponge (PR-23) supersedes the legacy
         !! band path. A local logical because Fortran does not guarantee
         !! `.and.` short-circuits past `present()`.
      logical :: fold_top
         !! `.true.` when the ice-shelf top drag is folded into the vdiff
         !! `k = nz` diagonal.  Tested instead of `present(td)` because a
         !! DISABLED top-drag slot carries placeholder-sized arrays, and
         !! the explicit-shape dummy they would reach in
         !! `diffuse_velocity_columns_impl` is device-mapped
         !! unconditionally — see the note in `run_stage`.
      logical :: publish_shelf
         !! `.true.` when the ice-shelf top-drag slot is live and its
         !! `stress_top` is therefore full-sized and freshly written.
      integer :: nx_ss, ny_ss
      integer :: nx_ts, ny_ts
         !! Extents for the `stress_shelf` publish and the tilt shift.
      real(wp) :: dt_inner, therm_dt
      real(wp) :: h_min_floor
      real(wp) :: dt_stage, dt_vel, dt_mix
      real(wp) :: w_ab(3)

      fold_top = .false.
      if (present(td)) fold_top = td%implicit_fold
      stage_id = 0
      if (present(stage)) stage_id = stage
      ! Probes label the OUTER step we're INSIDE — i.e. the one
      ! `outer_step_count` increments to at the end of this call.
      step_id = dyn%outer_step_count + 1
      is_lagrangian = .false.
      if (present(vcoord)) is_lagrangian = vcoord%coord_type /= VCOORD_EULERIAN_Z
      ! Phase-1 Lagrangian h-floor: only non-zero for VCOORD_LAGRANGIAN
      ! specifically (NOT the broad is_lagrangian = /= EULERIAN_Z — R3).
      h_min_floor = 0.0_wp
      if (present(vcoord)) then
         if (vcoord%coord_type == VCOORD_LAGRANGIAN) h_min_floor = ct%angstrom_h
      end if
      ! A stage without tracers (the pred_corr predictor) runs no tracer
      ! physics of any kind (MOM6's predictor never touches thermodynamics —
      ! SPEC §2; the corrector owns the full tracer chain at the thermo cadence).
      therm_active = dyn%enable_thermodynamics .and. dyn%is_thermo_step() &
                     .and. row%tracers
      therm_dt = dyn%therm_dt(dt)
      ! Deferred thermo (diabatic_first = .false.): the tracer-changing thermo
      ! applies below are skipped here and run in `apply_deferred_thermo`.
      flux_active = therm_active .and. .not. dyn%thermo_deferred()
      ! Stage intervals.  `dt` itself is kept where the fraction is 1: a
      ! rearranged product could move the last bit.
      dt_stage = dt
      if (row%dt_frac /= 1.0_wp) dt_stage = row%dt_frac*dt
      dt_vel = dt
      if (row%dt_vel_frac /= 1.0_wp) dt_vel = row%dt_vel_frac*dt
      dt_mix = dt_vel
      if (row%refresh_vmix_full_dt) dt_mix = dt

      call probe_dS(grid, ms, "entry", stage_id, step_id)

      ! ---- 0. Stage-entry periodic wrap ----
      ! For periodic axes: fill ghost cells of h_layer, u/v layer faces,
      ! and all tracers before derive_bt_from_layers, so every slow
      ! tendency kernel (EOS, Coriolis-adv, PGF, hvisc, bdrag, surface
      ! stress) sees physically-correct values at the seam.  No-op when
      ! neither periodic flag is set.
      ! O2: unconditional multi-rank ghost exchange (D0 — no-op on 1 rank).
      call ocean_halo_exchange_ml_state(ms)
      if (present(bc)) call ocean_periodic_wrap_state(grid, bc, ms, &
                                                      skip_x=ocean_halo_is_decomposed_x(), skip_y=ocean_halo_is_decomposed_y())
      ! Tripolar north-fold seam — periodic-FIRST-fold-SECOND (Appendix A):
      ! folds h/u/v/tracers AFTER the periodic wrap so it reads the already
      ! cyclically-wrapped corner columns.  No-op when bc%north_fold is off.
      if (present(bc)) call ocean_fold_wrap_state(grid, bc, ms)

      ! ---- 0b. pred_corr: the SAME seam fill for the step time-means ----
      ! Under `pred_corr` the Coriolis-advection and horizontal-viscosity tendencies are
      ! evaluated on `u_av`/`v_av`/`h_av`, which the continuity solve writes at the
      ! INTERIOR only, so their ghost band must be filled too.  Without it
      ! `periodic_shifted_domain_identity` (tests/test_ocean_periodic.F90) fails
      ! bit-for-bit shift symmetry.  ssp_rk2 never reads these.
      if (row%reads_time_means) then
         if (allocated(ms%u_av_layer)) then
            ! Multi-rank seam first, exactly as step 0 does for the
            ! prognostics.  GATED on an actually-decomposed axis: the halo
            ! specifics take EXPLICIT-SHAPE dummies sized from the module's
            ! `oh_nx_total`/`oh_ny_total`, which a unit test that never calls
            ! `ocean_halo_init` leaves at 0 -- a mis-shaped device dummy, and
            ! on the GPU build that reads as garbage rather than as an error.
            if (ocean_halo_is_decomposed_x() .or. ocean_halo_is_decomposed_y()) then
               call ocean_halo_face_x(ms%u_av_layer, size(ms%u_av_layer, 3))
               call ocean_halo_face_y(ms%v_av_layer, size(ms%v_av_layer, 3))
               call ocean_halo_centre(ms%h_av_layer, size(ms%h_av_layer, 3))
            end if
            if (present(bc)) then
               if (bc%periodic_x .or. bc%periodic_y) then
                  call ocean_periodic_wrap_face_x_3d( &
                     ms%u_av_layer, size(ms%u_av_layer, 1), size(ms%u_av_layer, 2), &
                     size(ms%u_av_layer, 3), grid%nx_phys, grid%ny_phys, grid%nghost, &
                     bc%periodic_x .and. .not. ocean_halo_is_decomposed_x(), &
                     bc%periodic_y .and. .not. ocean_halo_is_decomposed_y())
                  call ocean_periodic_wrap_face_y_3d( &
                     ms%v_av_layer, size(ms%v_av_layer, 1), size(ms%v_av_layer, 2), &
                     size(ms%v_av_layer, 3), grid%nx_phys, grid%ny_phys, grid%nghost, &
                     bc%periodic_x .and. .not. ocean_halo_is_decomposed_x(), &
                     bc%periodic_y .and. .not. ocean_halo_is_decomposed_y())
                  call ocean_periodic_wrap_centre_3d( &
                     ms%h_av_layer, size(ms%h_av_layer, 1), size(ms%h_av_layer, 2), &
                     size(ms%h_av_layer, 3), grid%nx_phys, grid%ny_phys, grid%nghost, &
                     bc%periodic_x .and. .not. ocean_halo_is_decomposed_x(), &
                     bc%periodic_y .and. .not. ocean_halo_is_decomposed_y())
               end if
               ! Tripolar north fold of the time-means, periodic-FIRST (the
               ! wrap above): the Coriolis/hvisc stencils that read
               ! u_av/v_av/h_av at the seam need the mirrored north ghosts and
               ! the antisymmetric fold-line v_av exactly as step 0 gives the
               ! prognostics.  Without it the pred_corr seam tendencies read
               ! the interior-only continuity output (stale ghost rows).
               ! px > 1: one owner-routed exchange group (u_av, v_av, h_av).
               if (bc%north_fold) call ocean_fold_wrap_time_means(grid, bc, ms)
            end if
         end if
      end if

      ke_per_x = .false.
      ke_per_y = .false.
      if (present(bc)) then
         ke_per_x = bc%periodic_x
         ke_per_y = bc%periodic_y
      end if
      ! KE attribution: stage-entry baseline (debug_ke_attr; no-op when off).
      call ke_probe_sample(grid, ms, dyn%ke_probe, "entry", stage_id, step_id, &
                           ke_per_x, ke_per_y)
      call chksum_state(grid, ms, dyn%chksum_probe, "entry", stage_id, step_id)
      ! Surface-forcing inputs of the slow momentum tendency (CHKSUM rows; inert unless the probe is on).
      if (allocated(ss%tau_x)) call rdb_debug_chksum(grid, ss%tau_x, "entry", "tau_x", stage_id, step_id, &
                                                     dyn%chksum_probe, LOC_U)
      if (allocated(ss%tau_y)) call rdb_debug_chksum(grid, ss%tau_y, "entry", "tau_y", stage_id, step_id, &
                                                     dyn%chksum_probe, LOC_V)
      if (allocated(ss%stress_mag)) call rdb_debug_chksum(grid, ss%stress_mag, "entry", "stress_mag", stage_id, &
                                                          step_id, dyn%chksum_probe, LOC_H)
      if (present(ice_lam_u)) call rdb_debug_chksum(grid, ice_lam_u, "entry", "ice_lam_u", stage_id, step_id, &
                                                    dyn%chksum_probe, LOC_U)
      if (present(ice_lam_v)) call rdb_debug_chksum(grid, ice_lam_v, "entry", "ice_lam_v", stage_id, step_id, &
                                                    dyn%chksum_probe, LOC_V)
      if (present(ice_uref_u)) call rdb_debug_chksum(grid, ice_uref_u, "entry", "ice_uref_u", stage_id, step_id, &
                                                     dyn%chksum_probe, LOC_U)
      if (present(ice_uref_v)) call rdb_debug_chksum(grid, ice_uref_v, "entry", "ice_uref_v", stage_id, step_id, &
                                                     dyn%chksum_probe, LOC_V)
      if (present(eta_forcing)) call rdb_debug_chksum(grid, eta_forcing, "entry", "eta_forcing", stage_id, &
                                                      step_id, dyn%chksum_probe, LOC_H)
      if (present(eta_pf_seam)) call rdb_debug_chksum(grid, eta_pf_seam, "entry", "eta_pf_seam", stage_id, &
                                                      step_id, dyn%chksum_probe, LOC_H)

      ! ---- 1. Snapshot u_bt^n, v_bt^n at start of stage ----
      call derive_bt_from_layers(grid, dyn%bt_work, ms, metrics)
      ! Build the per-face upstream-PPM column-sum thickness on the
      ! same snapshot.  No-op when `use_upstream_h_face = .false.`;
      ! otherwise feeds the BT substep + corrector with the same
      ! face-thickness convention slow continuity uses, eliminating
      ! the centred-vs-upstream mismatch at slopes.
      call compute_h_face_upstream(grid, dyn%bt_work, ms, metrics)
      ! Build the per-face BT_cont_type flux closure from the same ML
      ! snapshot.  No-op when `use_bt_cont_type = .false.`; otherwise
      ! BTCL_u/v feed the BT substep's flux paths instead of the
      ! naive `uh = u·h_face`.
      call set_local_BT_cont_types(grid, metrics, dyn%bt_work, ms, dt_stage)
      nx_face = size(dyn%bt_work%bt_ubt, 1)
      ny_uface = size(dyn%bt_work%bt_ubt, 2)
      nx_vface = size(dyn%bt_work%bt_vbt, 1)
      ny_face = size(dyn%bt_work%bt_vbt, 2)
      call dyn_copy_2d_impl(nx_face, ny_uface, dyn%bt_work%bt_ubt, dyn%bt_work%ubt_at_n)
      call dyn_copy_2d_impl(nx_vface, ny_face, dyn%bt_work%bt_vbt, dyn%bt_work%vbt_at_n)

      if (row%at_start) then
         call dyn_copy_2d_impl(grid%nx_total, grid%ny_total, dyn%bt_work%bt_eta, dyn%bt_eta_start)
         call dyn_copy_2d_impl(nx_face, ny_uface, dyn%bt_work%bt_ubt, dyn%bt_ubt_start)
         call dyn_copy_2d_impl(nx_vface, ny_face, dyn%bt_work%bt_vbt, dyn%bt_vbt_start)
      end if

      ! Snapshot η before the slow PGF runs — used by the bc-PGF
      ! correction below to form `e_anom = (η_avg − eta_PF)`.
      ! No-op when bt_correction_bc_pgf is off; safe to always run.
      if (dyn%bt_work%bt_correction_bc_pgf) then
         call snapshot_eta_PF(dyn%bt_work)
      end if

      ! ---- 2. Compute all slow tendencies ----
      ! All read h^n / u^n / v^n into per-kernel scratch buffers.
      ! No writes to h_layer, c, u_face, or v_face yet.
      call profiler_start("ocean_eos")
      ! See the note at the other ocean_eos_compute call site: the EOS is a
      ! dynamics term and must NOT be held across the thermo window. Note the
      ! predictor exclusion (`row%tracers`) also drops away here — the
      ! predictor's PGF needs a current rho just as much as the corrector's.
      call ocean_eos_compute(eos, ms, active=dyn%enable_thermodynamics)
      call profiler_stop("ocean_eos")
      call probe_dS(grid, ms, "after eos", stage_id, step_id)
      call profiler_start("ocean_coriolis_adv")
      ! SPEC S3 (`split_scheme = "pred_corr"`): the Coriolis-advection tendency reads
      ! the `u_av`/`h_av` step time-means, never the prognostic (MOM6 `CorAdCalc(u_av, ...)`).
      ! Default: prognostic, bit-identical.
      !
      ! Mass-consistent CorAdCalc (`[ocean.coriolis] use_state_fluxes`): in the pred_corr
      ! CORRECTOR, `ms%mass_flux_*_layer` still hold the predictor chain's renormalised
      ! transports from the same solve that produced `u_av`.  Consuming them (not the
      ! kernel's own `u*h_face` recompute) closes the evaluate-at-u_av / transport-mismatch
      ! energy leak.  Predictor stages keep the recompute.
      if (row%reads_time_means) then
         call coriolis_adv_compute_tendencies(grid, metrics, cor, ms, &
                                              u_src=ms%u_av_layer, &
                                              v_src=ms%v_av_layer, &
                                              h_src=ms%h_av_layer, &
                                              use_state_fluxes=(cor%state_fluxes &
                                                                .and. row%allow_state_fluxes))
      else
         call coriolis_adv_compute_tendencies(grid, metrics, cor, ms)
      end if
      ! `ab3`: extrapolate it.  The pressure gradient below is NOT
      ! extrapolated (that would halve the internal-wave limit).
      if (row%extrapolate) then
         w_ab = ab3_weights(dyn%ab_n_old)
         call extrapolate_impl(grid%nx_total + 1, grid%ny_total, ms%nz_ml, w_ab(1), w_ab(2), w_ab(3), &
                               cor%pv_flux_x%data, dyn%ab_cor_u1, dyn%ab_cor_u2)
         call extrapolate_impl(grid%nx_total, grid%ny_total + 1, ms%nz_ml, w_ab(1), w_ab(2), w_ab(3), &
                               cor%pv_flux_y%data, dyn%ab_cor_v1, dyn%ab_cor_v2)
      end if
      call profiler_stop("ocean_coriolis_adv")
      call profiler_start("ocean_pgf")
      call ocean_pressure_force_compute(grid, metrics, pgf, ms, eos=eos)
      call profiler_stop("ocean_pgf")
      ! bc-PGF correction: compute per-layer `pbce` + face-centred
      ! `gtot_*` now (PGF has populated `pgf%e_face`).  Used later
      ! by `apply_bt_correction` with `use_bc_pgf=.true.`.  Gated;
      ! no-op when bt_correction_bc_pgf is off.
      if (dyn%bt_work%bt_correction_bc_pgf) then
         call compute_pbce(grid, dyn%bt_work, pgf, ms)
         call compute_gtot_faces(grid, dyn%bt_work, ms, metrics)
      end if
      call profiler_start("ocean_hvisc")
      ! pred_corr predictor: SKIP the viscous recompute — MOM6's predictor
      ! uses the PREVIOUS step's diffu (SPEC §2 P3, "diffu(u[n-1])"), and
      ! the du_visc/dv_visc buffers persist from the last corrector's C1.
      if (row%compute_hvisc) then
         ! Flow-aware lateral closure first (Leith / Smagorinsky) so the
         ! hvisc kernel reads the freshly-computed per-face viscosity.
         ! Both calls self-gate on `lateral_mix` absence / `LMIX_NONE`.
         ! Gap 1: when `resoln_scaled_visc` is on AND VarMix is active, forward
         ! the resolution-function face fields so the dynamic coefficients are
         ! scaled by `Res_fn` before the clamps.  Absent / off ⇒ the plain call
         ! ⇒ bit-identical.
         if (lateral_mix_uses_resoln(lateral_mix, varmix)) then
            call ocean_lateral_mix_compute(grid, metrics, lateral_mix, ms, &
                                           res_fn_u=varmix%res_fn_u, &
                                           res_fn_v=varmix%res_fn_v)
         else
            call ocean_lateral_mix_compute(grid, metrics, lateral_mix, ms)
         end if
         ! MEKE backscatter (capability [5], Gap 2): subtract the eddy-energy
         ! harmonic backscatter `ku` (CFL-floored) from the freshly-computed
         ! per-face resolved viscosity, so the hvisc Laplacian returns energy to
         ! the resolved flow.  Reads the prior thermo step's `ku` (one-step lag).
         ! With `meke%ku_visc_coeff` it ADDS MOM6's eddy viscosity instead.  No-op unless one
         ! of the two is on; needs the face fields (LMIX active).
         if (present(meke) .and. present(lateral_mix)) then
            if (lateral_mix%is_init) then
               call meke_backscatter_apply(grid, metrics, meke, dt, &
                                           lateral_mix%ah_face_x, lateral_mix%ah_face_y)
            end if
         end if
         ! SPEC S3: under pred_corr the viscous tendency also reads the
         ! time-means (MOM6 `horizontal_viscosity(u_av, v_av, h_av, ...)`).
         ! The lateral-mix COEFFICIENT
         ! computation above still reads the prognostic (documented
         ! deviation: the closure coefficient is one flow-state stale,
         ! second-order in dt; full parity is a follow-on).
         if (row%reads_time_means) then
            call ocean_horizontal_viscosity_compute_tendencies(grid, metrics, hv, ms, &
                                                               lateral_mix=lateral_mix, dt=dt, &
                                                               u_src=ms%u_av_layer, &
                                                               v_src=ms%v_av_layer, &
                                                               h_src=ms%h_av_layer)
         else
            call ocean_horizontal_viscosity_compute_tendencies(grid, metrics, hv, ms, &
                                                               lateral_mix=lateral_mix, dt=dt)
         end if
         ! KE dissipation rate for the MEKE frictional source (no-op unless on).
         call ocean_horizontal_viscosity_compute_ke_diss(hv, ms)
      end if
      call profiler_stop("ocean_hvisc")
      call profiler_start("ocean_bdrag")
      call ocean_bottom_drag_compute_tendencies(grid, bd, ms, dt)
      call ocean_channel_drag_compute_tendencies(grid, metrics, bd, ms)
      ! Ice-shelf top drag (`[ocean.tdrag]`) — see `run_stage`.
      if (present(td)) call ocean_top_drag_compute_tendencies(td, ms, dt)
      ! Phase 4b: publish the ice-shelf base stress that both boundary-layer schemes
      ! take `u_*` from (under a shelf the wind is masked out of `tau`, so the BL is
      ! driven by the ice-ocean stress, `u_*^2 = |tau_top|/rho_0`).
      !
      ! A flat impl call (safe only with no inline kernel here; see `run_stage`), gated on `td%enable`
      ! not `present(td)`.  Placed before `vmix_apply_in_stage` so KPP/EPBL read this
      ! stage's stress.
      publish_shelf = .false.
      if (present(td)) publish_shelf = td%enable
      if (publish_shelf) then
         nx_ss = size(ss%stress_shelf, 1)
         ny_ss = size(ss%stress_shelf, 2)
         call dyn_copy_2d_impl(nx_ss, ny_ss, td%stress_top, ss%stress_shelf)
      end if
      call profiler_stop("ocean_bdrag")
      call profiler_start("ocean_surfstress")
      call ocean_surface_stress_compute_tendencies(grid, ss, ms)
      call profiler_stop("ocean_surfstress")
      call probe_dS(grid, ms, "after slow computes", stage_id, step_id)

      ! Per-edge OBC tags + physical-edge flags — consumed by
      ! subtract_fast_cor_ref (below) and the post-substep transport
      ! wall-zeroing.  Defaults: WALL tags, .true. flags ⇒ single-rank
      ! closed-basin behaviour.
      bc_w_drv = OBC_WALL
      bc_e_drv = OBC_WALL
      bc_s_drv = OBC_WALL
      bc_n_drv = OBC_WALL
      has_w_drv = .true.
      has_e_drv = .true.
      has_s_drv = .true.
      has_n_drv = .true.
      if (present(bc)) then
         bc_w_drv = ocean_bc_outer_face_tag(bc%west%bc_type)
         bc_e_drv = ocean_bc_outer_face_tag(bc%east%bc_type)
         bc_s_drv = ocean_bc_outer_face_tag(bc%south%bc_type)
         bc_n_drv = ocean_bc_outer_face_tag(bc%north%bc_type)
         has_w_drv = bc%has_west
         has_e_drv = bc%has_east
         has_s_drv = bc%has_south
         has_n_drv = bc%has_north
      end if

      ! ---- 3. Sum slow tendencies into F_slow_u/v + depth-mean to F_bt ----
      ! Builds the constant-per-substep forcing for the barotropic substep.
      ! Uses h^n (which is still untouched) for the depth weighting.
      call profiler_start("ocean_F_slow_assembly")
      ! BT-budget probe: per-region per-term BT power decomposition.
      ! Pull device buffers down to host first (the probe is host-side
      ! Fortran loops + writes to stdout).  Gated on the input knob
      ! so production runs pay nothing.
      if (dyn%debug_bt_budget) then
         !$acc update self(ms%h_layer)
         !$acc update self(ms%u_face_x_layer, ms%v_face_y_layer)
         !$acc update self(dyn%bt_work%bt_eta, dyn%bt_work%bt_ubt, dyn%bt_work%bt_vbt)
         !$acc update self(pgf%dpdx_face%data, pgf%dpdy_face%data)
         !$acc update self(cor%pv_flux_x%data, cor%pv_flux_y%data)
         !$acc update self(hv%du_visc%data, hv%dv_visc%data)
         !$acc update self(bd%du_drag%data, bd%dv_drag%data)
         !$acc update self(ss%du_stress%data, ss%dv_stress%data)
         call print_bt_budget(grid, ms, dyn%bt_work, pgf, cor, hv, bd, ss, &
                              real(step_id, wp), "step", "S"//achar(48 + stage_id), &
                              header=(step_id == 1 .and. stage_id == 1))
      end if
      ! Pre-substep visc_rem refresh (MOM6 order parity): the rem-weighted
      ! forcing below, the γ-weighted continuity renormaliser, and the Δu
      ! corrector all read visc_rem_u/v; without this refresh they lag one
      ! stage — fatally at step 1 stage 1, where the init value (≡ 1)
      ! makes F_bt the plain mean of the ballistic spurious tendencies
      ! (PGF_BUG.md §9).  MOM6 computes vertvisc_coef + remnant in the
      ! predictor BEFORE btstep/continuity (SPEC §2 P5).
      if (dyn%bt_work%bt_forcing_visc_rem .or. dyn%bt_work%bt_renorm_visc_rem &
          .or. dyn%bt_work%bt_rem_from_visc_rem .or. row%needs_visc_rem) then
         if (fold_top) then
            call visc_rem_precompute(grid, dyn%bt_work, vmix, vd, ss, bd, ms, dt_stage, kshear=kshear, &
                                     lambda_top_u=td%lambda_top_u, lambda_top_v=td%lambda_top_v, &
                                     cover_u=td%cover_u, cover_v=td%cover_v, bc=bc, &
                                     ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
         else
            call visc_rem_precompute(grid, dyn%bt_work, vmix, vd, ss, bd, ms, dt_stage, kshear=kshear, bc=bc, &
                                     ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
         end if
      end if
      call sum_slow_tendencies_into_F_slow(dyn%bt_work, pgf, cor, hv, bd, ss, ms)
      ! The top drag MUST reach the barotropic mode the same way the
      ! bottom drag does — through the depth mean of `F_slow`, which the
      ! substep integrates and `apply_bt_correction` then subtracts back
      ! out.  See `add_top_drag_into_F_slow`'s docstring for why a
      ! tendency left out of this sum is both invisible to the fast loop
      ! and mis-corrected on the layers.
      if (present(td)) call add_top_drag_into_F_slow(dyn%bt_work, td, ms)
      ! CHKSUM rows (inert unless the probe is on): the viscous-BBL fields, kv and the ice drag that
      ! visc_rem reads, the summed slow tendencies, and the remnant weights -- the inputs of F_bt.
      if (allocated(vd%kv_bbl_v)) call rdb_debug_chksum(grid, vd%kv_bbl_v, "pre_fbt", "kv_bbl_v", stage_id, step_id, &
                                                        dyn%chksum_probe, LOC_V)
      if (allocated(vd%bbl_thick_v)) call rdb_debug_chksum(grid, vd%bbl_thick_v, "pre_fbt", "bbl_thick_v", stage_id, step_id, &
                                                           dyn%chksum_probe, LOC_V)
      if (allocated(bd%lambda_bot_v)) call rdb_debug_chksum(grid, bd%lambda_bot_v, "pre_fbt", "lam_bot_v", stage_id, step_id, &
                                                            dyn%chksum_probe, LOC_V)
      if (allocated(vmix%kv)) call rdb_debug_chksum(grid, vmix%kv, "pre_fbt", "vmix_kv", stage_id, step_id, &
                                                    dyn%chksum_probe, LOC_H)
      if (allocated(vd%kv_bbl_u)) call rdb_debug_chksum(grid, vd%kv_bbl_u, "pre_fbt", "kv_bbl_u", stage_id, step_id, &
                                                        dyn%chksum_probe, LOC_U)
      if (present(ice_lam_v)) call rdb_debug_chksum(grid, ice_lam_v, "pre_fbt", "ice_lam_v", stage_id, step_id, &
                                                    dyn%chksum_probe, LOC_V)
      if (present(ice_uref_v)) call rdb_debug_chksum(grid, ice_uref_v, "pre_fbt", "ice_uref_v", stage_id, step_id, &
                                                     dyn%chksum_probe, LOC_V)
  if (allocated(dyn%bt_work%F_slow_v)) call rdb_debug_chksum(grid, dyn%bt_work%F_slow_v, "pre_fbt", "F_slow_v", stage_id, step_id, &
                                                                 dyn%chksum_probe, LOC_V)
      if (allocated(dyn%bt_work%visc_rem_v)) call rdb_debug_chksum(grid, dyn%bt_work%visc_rem_v, "pre_fbt", "visc_rem_v", stage_id, step_id, &
                                                                   dyn%chksum_probe, LOC_V)
      if (allocated(pgf%dpdy_face%data)) call rdb_debug_chksum(grid, pgf%dpdy_face%data, "pre_fbt", "pgf_dpdy", stage_id, step_id, &
                                                               dyn%chksum_probe, LOC_V)
      if (allocated(cor%pv_flux_y%data)) call rdb_debug_chksum(grid, cor%pv_flux_y%data, "pre_fbt", "cor_pv_y", stage_id, step_id, &
                                                               dyn%chksum_probe, LOC_V)
      if (allocated(hv%dv_visc%data)) call rdb_debug_chksum(grid, hv%dv_visc%data, "pre_fbt", "hv_dv_visc", stage_id, step_id, &
                                                            dyn%chksum_probe, LOC_V)
      if (allocated(bd%dv_drag%data)) call rdb_debug_chksum(grid, bd%dv_drag%data, "pre_fbt", "bd_dv_drag", stage_id, step_id, &
                                                            dyn%chksum_probe, LOC_V)
    if (allocated(ss%dv_stress%data)) call rdb_debug_chksum(grid, ss%dv_stress%data, "pre_fbt", "ss_dv_stress", stage_id, step_id, &
                                                              dyn%chksum_probe, LOC_V)
  if (allocated(dyn%bt_work%F_slow_u)) call rdb_debug_chksum(grid, dyn%bt_work%F_slow_u, "pre_fbt", "F_slow_u", stage_id, step_id, &
                                                                 dyn%chksum_probe, LOC_U)
      if (allocated(dyn%bt_work%visc_rem_u)) call rdb_debug_chksum(grid, dyn%bt_work%visc_rem_u, "pre_fbt", "visc_rem_u", stage_id, step_id, &
                                                                   dyn%chksum_probe, LOC_U)
      ! MOM6 wt_u parity (`[ocean.bt] forcing_visc_rem`): weight the
      ! forcing depth-mean by h·visc_rem so layers the implicit friction
      ! will immediately damp (grounded stacks under the vdiff BBL glue)
      ! do not force the fast loop (PGF_BUG.md §9).  The PGF-projection
      ! subtraction below MUST use the
      ! same weights — a plain-h-weighted subtraction would re-inject the
      ! very depth-mean the weighting removed, with the opposite sign.
      ! visc_rem lags one stage (the stage-end vdiff producer), same as
      ! the corrector's documented convention; it initializes to 1 so the
      ! first stage degenerates to the plain h-mean.
      if (dyn%bt_work%bt_forcing_visc_rem) then
         call face_depth_mean_rem_u(grid, dyn%bt_work%F_slow_u, ms%h_layer, &
                                    dyn%bt_work%visc_rem_u, dyn%bt_work%F_bt_u, ms%nz_ml, metrics, &
                                    n_inner, dyn%bt_work%bt_H_ref, dyn%bt_work%frhat_scheme)
         call face_depth_mean_rem_v(grid, dyn%bt_work%F_slow_v, ms%h_layer, &
                                    dyn%bt_work%visc_rem_v, dyn%bt_work%F_bt_v, ms%nz_ml, metrics, &
                                    n_inner, dyn%bt_work%bt_H_ref, dyn%bt_work%frhat_scheme)
      else
         call face_depth_mean_u(grid, dyn%bt_work%F_slow_u, ms%h_layer, dyn%bt_work%F_bt_u, ms%nz_ml, metrics, &
                                dyn%bt_work%bt_H_ref, dyn%bt_work%frhat_scheme)
         call face_depth_mean_v(grid, dyn%bt_work%F_slow_v, ms%h_layer, dyn%bt_work%F_bt_v, ms%nz_ml, metrics, &
                                dyn%bt_work%bt_H_ref, dyn%bt_work%frhat_scheme)
      end if
      ! Remove from the forcing the part of the slow PGF that the barotropic substep
      ! re-represents with its own live `-G*d(eta)/dx`, or the bt mode integrates it
      ! twice and sqrt(gH) inflates to sqrt(2gH).
      !
      ! `bc_pgf_forcing` (default, MOM6 `BT_force` + `eta_PF`): that part is the
      ! free-surface term `-g_pf*grad(eta_PF)` (`g_pf = 0` for surface-relative forms),
      ! so the depth-mean BAROCLINIC PGF stays in the forcing.  Legacy (`.false.`)
      ! subtracts the WHOLE depth-mean PGF, which also drops its baroclinic part.
      if (dyn%bt_work%bt_bc_pgf_forcing) then
         if (present(eta_pf_seam)) then
            call set_fast_forcing_eta_pf(grid, metrics, dyn%bt_work, grid%nx_total, grid%ny_total, &
                                         pgf_free_surface_gravity(pgf), eta_pf_seam, .true.)
         else
            call set_fast_forcing_eta_pf(grid, metrics, dyn%bt_work, grid%nx_total, grid%ny_total, &
                                         pgf_free_surface_gravity(pgf), dyn%bt_work%bt_eta, .false.)
         end if
      else if (dyn%bt_work%bt_forcing_visc_rem) then
         call face_depth_mean_rem_u(grid, pgf%dpdx_face%data, ms%h_layer, &
                                    dyn%bt_work%visc_rem_u, dyn%bt_work%F_bt_u_fast, ms%nz_ml, metrics, &
                                    n_inner, dyn%bt_work%bt_H_ref, dyn%bt_work%frhat_scheme)
         call face_depth_mean_rem_v(grid, pgf%dpdy_face%data, ms%h_layer, &
                                    dyn%bt_work%visc_rem_v, dyn%bt_work%F_bt_v_fast, ms%nz_ml, metrics, &
                                    n_inner, dyn%bt_work%bt_H_ref, dyn%bt_work%frhat_scheme)
      else
         call face_depth_mean_u(grid, pgf%dpdx_face%data, ms%h_layer, dyn%bt_work%F_bt_u_fast, ms%nz_ml, metrics, &
                                dyn%bt_work%bt_H_ref, dyn%bt_work%frhat_scheme)
         call face_depth_mean_v(grid, pgf%dpdy_face%data, ms%h_layer, dyn%bt_work%F_bt_v_fast, ms%nz_ml, metrics, &
                                dyn%bt_work%bt_H_ref, dyn%bt_work%frhat_scheme)
      end if
      if (.not. dyn%bt_work%bt_bc_pgf_forcing) then
         call rss_f_bt_fast_impl(nx_face, ny_uface, nx_vface, ny_face, dyn%bt_work%F_bt_u, &
                                 dyn%bt_work%F_bt_v, dyn%bt_work%F_bt_u_fast, dyn%bt_work%F_bt_v_fast)
      end if
      ! Subtract the fast-loop Coriolis + advection of the reference velocity (MOM6
      ! `Cor_ref_u/v`); without it the barotropic Coriolis is integrated twice.  Wet/dry
      ! included: the slow terms and the reference read the same velocities, so they cancel
      ! at a blocked face too, and the `wd_open_u/v` gate acts on the updated velocity.
      ! Reference: the stage-entry `bt_ubt/bt_vbt` under `ssp_rk2`, the depth mean of
      ! `u_av/v_av` (what step 2 evaluated `cor%pv_flux_*` on) when the stage reads the time means; a
      ! mismatch forces every substep and pumps the gravest Poincare seiche.
      call set_cor_ref_velocity(grid, dyn%bt_work, ms, row%reads_time_means, metrics, n_inner)
      ! `ab3`: the layer tendency was extrapolated, so its reference is too,
      ! with the same weights.
      if (row%extrapolate) then
         call extrapolate_impl(nx_face, ny_uface, 1, w_ab(1), w_ab(2), w_ab(3), &
                               dyn%bt_work%cor_ref_u, dyn%ab_ref_u1, dyn%ab_ref_u2)
         call extrapolate_impl(nx_vface, ny_face, 1, w_ab(1), w_ab(2), w_ab(3), &
                               dyn%bt_work%cor_ref_v, dyn%ab_ref_v1, dyn%ab_ref_v2)
      end if
      call subtract_fast_cor_ref(grid, metrics, dyn%bt_work, cor%f_corner, &
                                 bc_w_drv, bc_e_drv, bc_s_drv, bc_n_drv, &
                                 has_w_drv, has_e_drv, has_s_drv, has_n_drv)
      call profiler_stop("ocean_F_slow_assembly")

      ! ---- 4. Run barotropic substep ----
      ! Outputs bt_eta_end, bt_ubt_end, bt_vbt_end (Hallberg end-step
      ! anchors for the Δu correction), bt_eta / bt_ubt / bt_vbt
      ! (time-mean for diagnostics), and — new — bt_uhbt / bt_vhbt
      ! (time-mean depth-integrated transport).  The slow continuity
      ! below renormalises its per-layer mass fluxes to vertically
      ! sum to those, so the layer h evolution is consistent with
      ! the barotropic-substep η evolution by construction (MOM6 split-RK2).
      ! `rk3`: the references subtracted above belong to the stage state, but
      ! the loop restarts from the start of the step.
      if (row%from_start .and. .not. row%at_start) then
         call dyn_copy_2d_impl(grid%nx_total, grid%ny_total, dyn%bt_eta_start, dyn%bt_work%bt_eta)
         call dyn_copy_2d_impl(nx_face, ny_uface, dyn%bt_ubt_start, dyn%bt_work%ubt_at_n)
         call dyn_copy_2d_impl(nx_vface, ny_face, dyn%bt_vbt_start, dyn%bt_work%vbt_at_n)
      end if
      call dyn_copy_2d_impl(nx_face, ny_uface, dyn%bt_work%ubt_at_n, dyn%bt_work%bt_ubt)
      call dyn_copy_2d_impl(nx_vface, ny_face, dyn%bt_work%vbt_at_n, dyn%bt_work%bt_vbt)
      ! bt_eta is fresh from derive_bt_from_layers — leave it.

      dt_inner = dt_stage/real(n_inner, wp)
      ! MOM6 bt_rem_u: populate the per-face multiplicative damping
      ! factor read by the substep loop.  When the knob is off, leave
      ! `bt_rem_u/v` at their init value of 1 ⇒ multiplication is a
      ! no-op (bit-identical to pre-knob path).
      !
      ! Select exactly one base resetter per stage; `substep_drag` and
      ! `bt_rem_from_visc_rem` are mutually exclusive to prevent counting
      ! bed drag twice. Wave drag, when enabled, multiplies into that
      ! reset value below (see `reset_bt_rem`).
      if (dyn%bt_work%bt_rem_from_visc_rem) then
         call profiler_start("ocean_bt_rem")
         call compute_bt_rem_from_visc_rem(grid, dyn%bt_work, ms, metrics, n_inner)
         call profiler_stop("ocean_bt_rem")
      else if (dyn%bt_work%bt_substep_drag) then
         call compute_bt_rem(grid, dyn%bt_work, ms, metrics, bd%r_linear, bd%hbbl, dt_inner)
      else if (dyn%bt_work%lwd_enable) then
         ! `bt_rem_u/v` is reset ONLY by `compute_bt_rem`/
         ! `compute_bt_rem_from_visc_rem` above; when both are off but
         ! wave drag is on, nothing else resets it, and
         ! `compute_bt_rem_wave_drag` below MULTIPLIES into it —
         ! without this reset bt_rem would compound geometrically across
         ! outer steps (bt_rem = R^n after n stages), silently annihilating
         ! the barotropic mode. See `reset_bt_rem`.
         call reset_bt_rem(grid, dyn%bt_work)
      end if
      if (dyn%bt_work%lwd_enable) then
         ! Barotropic linear wave drag (Egbert & Ray 2001; Jayne & St
         ! Laurent 2001): MULTIPLIES the static piston-velocity map into
         ! `bt_rem_u/v`, composing with `substep_drag` exactly as MOM6
         ! composes `lin_drag_u` with the viscous remnant.
         ! Must run AFTER the base fill
         ! above and BEFORE `mask_bt_rem` (land masking must be last).
         call compute_bt_rem_wave_drag(grid, dyn%bt_work, ms, metrics, dt_inner)
      end if
      ! Fold the static land face masks into bt_rem (C4 / R4a): zeroes the
      ! BT-substep velocity update across land faces.  No-op for all-wet.
      call mask_bt_rem(grid, metrics, dyn%bt_work)
      call profiler_start("ocean_barotropic_solver")
      ! `eta_forcing` is itself optional here: passing an absent optional
      ! as the actual for the substep's optional dummy propagates absence
      ! (F2018 15.5.2.13) ⇒ bit-identical when the C1 tide is off.
      if (dyn%bt_halo > 0) then
         ! ---- Wide-halo march-in path (Phase 3c) ----
         ! Wide eta_forcing (tide / pressure loading): copied in and
         ! exchanged once per solve; absent => no forcing, as bt_halo = 0.
         if (present(eta_forcing)) call dyn%bt_wide%set_eta_forcing(grid, eta_forcing)
         call dyn%bt_wide%copy_in(grid, &
                                  dyn%bt_work%bt_eta, dyn%bt_work%bt_H_ref, &
                                  dyn%bt_work%bt_ubt, dyn%bt_work%bt_vbt, &
                                  dyn%bt_work%bt_ubt_prev, dyn%bt_work%bt_vbt_prev, &
                                  dyn%bt_work%bt_rem_u, dyn%bt_work%bt_rem_v, &
                                  dyn%bt_work%F_bt_u_fast, dyn%bt_work%F_bt_v_fast, &
                                  metrics%dy_cu_bt, metrics%dx_cv_bt)
         call dyn%bt_wide%entry_exchange()
         call bt_wide_substep(dyn%bt_wide, dyn%bt_work, n_inner, dt_inner, bc, t=t, &
                              tide=present(eta_forcing))
         ! Copy wide outputs back to normal-width bt_work fields.
         ! The copy_out DC loops are synchronous (no acc async); drain async(1)
         ! first so copy_out reads the completed time-mean arrays.
         !$acc wait(1)
         call dyn%bt_wide%copy_out(grid, &
                                   dyn%bt_work%bt_eta, dyn%bt_work%bt_ubt, dyn%bt_work%bt_vbt, &
                                   dyn%bt_work%bt_uhbt, dyn%bt_work%bt_vhbt, &
                                   dyn%bt_work%bt_eta_end, dyn%bt_work%bt_ubt_end, &
                                   dyn%bt_work%bt_vbt_end)
         ! Exit seam freshen: fresh normal-width seam ghosts of the time
         ! mean, as the bt_halo = 0 path leaves them on exit.
         call profiler_start("ocean_comms_bt")
         ! ONE packed round for everything the wide march leaves with inexact
         ! normal-width ghosts (the in-loop cadence reaches `nghost_wide - 2`
         ! substeps): the time means, the end-of-loop snapshots and the
         ! transports -- the same set the bt_halo = 0 path leaves exact.
         call ocean_halo_packed_wide(grid%nghost, &
                                     dyn%bt_work%bt_eta, dyn%bt_work%bt_ubt, &
                                     dyn%bt_work%bt_vbt, eb=dyn%bt_work%bt_eta_end, &
                                     xa=dyn%bt_work%bt_ubt_end, xb=dyn%bt_work%bt_uhbt, &
                                     ya=dyn%bt_work%bt_vbt_end, yb=dyn%bt_work%bt_vhbt)
         call profiler_stop("ocean_comms_bt")
      else
         call barotropic_substep_nonlinear_interior(grid, metrics, dyn%bt_work, &
                                                    cor%f_corner, n_inner, dt_inner, &
                                                    bc=bc, t=t, eta_forcing=eta_forcing)
      end if
      call profiler_stop("ocean_barotropic_solver")
      ! The ice tilt's time-mean surface height (`[ocean.ice_dyn] tilt_ssh = "bt_mean"`): `bt_eta` is
      ! the time mean of the fast loop here, `bt_eta_end` its end-of-loop value (the snapshot `sum h - b`
      ! rebuilt later).  A flat impl call gated on the allocation: safe only while this routine holds no
      ! inline `do concurrent`, which any call handing it a state array would pessimise.  Every
      ! stage writes it, the LAST stage's value is the one the ice reads: the mean of the step's final
      ! barotropic solve (exact for `pred_corr`, whose corrector spans the full step).
      if (allocated(dyn%bt_work%bt_tilt_shift)) then
         nx_ts = size(dyn%bt_work%bt_tilt_shift, 1)
         ny_ts = size(dyn%bt_work%bt_tilt_shift, 2)
         call rss_tilt_shift_impl(nx_ts, ny_ts, dyn%bt_work%bt_eta, dyn%bt_work%bt_eta_end, &
                                  dyn%bt_work%bt_tilt_shift)
      end if
      ! Dynamic wet/dry: owned-cell bit-identity does NOT come from this refresh.  With
      ! nghost >= 3 the fast loop keeps owned cells and the innermost ghost layer exact by
      ! induction, provided the mask enters exact.  The outer ghosts are NOT images of
      ! their owners after the loop, yet later full-array kernels read them, so refresh
      ! them once per stage (not per substep).  Device-resident; collective, gated only on
      ! the rank-uniform wet/dry switch.
      if (dyn%bt_work%wetdry_enable) then
         call profiler_start("ocean_comms_bt")
         call ocean_halo_bt_group_2d(dyn%bt_work%wd_wet_dyn, dyn%bt_work%wd_open_u, &
                                     dyn%bt_work%wd_open_v)
         call ocean_halo_face_x(dyn%bt_work%bt_uhbt)
         call ocean_halo_face_y(dyn%bt_work%bt_vhbt)
         call profiler_stop("ocean_comms_bt")
      end if
      call probe_dS(grid, ms, "after barotropic substep", stage_id, step_id)
      ! BT in/out chksums at the substep exit: when the fold's loud count
      ! fires, these rows name which fold INPUT (ubt_end/ubt_at_n/F_bt)
      ! went non-finite — the producer the nan-catch cannot see.
      call chksum_bt(grid, dyn%bt_work, dyn%chksum_probe, "post_bt", stage_id, step_id)

      ! Physical-wall reconciliation for the transport constraint.  The barotropic substep
      ! closes `bt_ubt` at array-edge faces (i=1, i=nx+1), several cells from where the
      ! slow continuity closes (the physical walls).  Raw barotropic transport into
      ! continuity would ask for mass flux through the wall, which the wall-zero step then
      ! erases, leaving `sum_k(h_layer)` vs `H_ref + bt_eta_end` slightly off.  So zero
      ! the wall faces of `bt_uhbt / bt_vhbt`.
      !
      ! Non-WALL (OBC) edges keep their physical transport (Flather, Chapman, clamped):
      ! the slow continuity honours the same `bc` tag.  Seam faces carry real transport.
      call rss_wall_zero_impl(nx_face, ny_uface, nx_vface, ny_face, grid%nghost, grid%nx_phys, &
                              grid%ny_phys, bc_w_drv, bc_e_drv, bc_s_drv, bc_n_drv, has_w_drv, &
                              has_e_drv, has_s_drv, has_n_drv, dyn%bt_work%bt_uhbt, dyn%bt_work%bt_vhbt)

      ! Continuity + tracer chain.  ssp_rk2: here (historical position,
      ! bit-identical).  pred_corr: deferred to AFTER the velocity update +
      ! implicit friction — the forward-backward pairing (SPEC §2 C8).
      if (.not. row%continuity_last) then
         ! T and S advance from the start of the step in every stage.
         if (.not. row%at_start .and. carries_density(dyn, row)) call restore_density_tracers(ms)
         call run_continuity_chain(grid, metrics, dyn, ct, hd, va, redi, varmix, ms, &
                                   dt_stage, therm_dt, therm_active, is_lagrangian, &
                                   h_min_floor, row%budget_weight, row, &
                                   stage_id, step_id, bc=bc, mle=mle)
      end if

      ! `rk3`: the fluxes above used the stage velocity; the update starts
      ! from the start-of-step one.
      if (row%from_start .and. .not. row%at_start) then
         call copy_field_3d(ms%u_face_x_layer0, ms%u_face_x_layer, nx_face, ny_uface, ms%nz_ml)
         call copy_field_3d(ms%v_face_y_layer0, ms%v_face_y_layer, nx_vface, ny_face, ms%nz_ml)
      end if

      ! ---- 6. Velocity-tendency applies ----
      ! Async-chained on OpenACC queue 1: the five applies are additive forward-Euler
      ! accumulations with no intervening default-queue or host-reading op, so FIFO order
      ! is preserved.  ONE `!$acc wait(1)` before `apply_bt_correction` (the first device
      ! consumer of the new u_face/v_face) completes the chain, removing the per-launch
      ! host sync gap.
      ! Legacy test path: snapshot the pre-apply velocity so the post-apply reweight can
      ! attenuate the explicit tendency sum by the per-layer viscous remnant.
      if (dyn%accel_visc_rem) then
         !$acc wait
         call accel_visc_rem_snapshot(grid%nx_total + 1, grid%ny_total, ms%nz_ml, &
                                      ms%u_face_x_layer, dyn%avr_u0)
         call accel_visc_rem_snapshot(grid%nx_total, grid%ny_total + 1, ms%nz_ml, &
                                      ms%v_face_y_layer, dyn%avr_v0)
      end if
      call profiler_start("ocean_velocity_apply")
      ! `dt_vel` = dt (historical / corrector) or BE·dt (pred_corr
      ! predictor, SPEC §2 P8).
      ! chksum seams ([ocean.debug] chksum, inert when off): each sample
      ! waits the device, so the async queue-1 chain is serialised ONLY inside
      ! the chksum window — the per-tendency attribution that named the
      ! 30 m/s injector.  FIFO order is unaffected (same queue).
      call coriolis_adv_apply_tendencies(cor, ms, dt_vel, no_wait=.true.)
      call chksum_state(grid, ms, dyn%chksum_probe, "post_coradv", stage_id, step_id)
      call chksum_hotface(grid, ms, dyn%bt_work%visc_rem_u, dyn%bt_work%visc_rem_v, &
                          dyn%chksum_probe, "post_coradv", stage_id, step_id)
      call ocean_pressure_force_apply(pgf, ms, dt_vel, no_wait=.true.)
      call chksum_state(grid, ms, dyn%chksum_probe, "post_pgf", stage_id, step_id)
      call chksum_hotface(grid, ms, dyn%bt_work%visc_rem_u, dyn%bt_work%visc_rem_v, &
                          dyn%chksum_probe, "post_pgf", stage_id, step_id)
      call ocean_horizontal_viscosity_apply_tendencies(hv, ms, dt_vel, no_wait=.true.)
      call chksum_state(grid, ms, dyn%chksum_probe, "post_hvisc", stage_id, step_id)
      ! Avoid double application when drag or stress is folded into the
      ! implicit vdiff solve. The tendency buffers still contribute to
      ! barotropic forcing; the implicit solve acts on velocity after the
      ! barotropic correction. The viscous-remnant chain separately
      ! controls remnant weighting in barotropic forcing.
      if (.not. (vd%implicit_drag .or. vd%bbl_glue)) then
         call ocean_bottom_drag_apply_tendencies(bd, ms, dt_vel, no_wait=.true.)
      end if
      call ocean_channel_drag_apply_tendencies(bd, ms, dt_vel, no_wait=.true.)
      ! Top drag: same double-count guard as the bed (see `run_stage`).
      if (present(td)) then
         if (.not. td%implicit_fold) then
            call ocean_top_drag_apply_tendencies(td, ms, dt_vel, no_wait=.true.)
         end if
      end if
      if (.not. vd%implicit_stress) then
         call ocean_surface_stress_apply_tendencies(ss, ms, dt_vel, no_wait=.true.)
      end if
      call chksum_state(grid, ms, dyn%chksum_probe, "post_drag", stage_id, step_id)
      call profiler_stop("ocean_velocity_apply")
      call probe_dS(grid, ms, "after velocity applies", stage_id, step_id)

      ! ---- 7. bt correction ----
      ! Eulerian-z: du correction plus h-rescale (brings FP drift in `sum_k(h_layer)` back
      ! to `H_ref + bt_eta_end`).  Lagrangian: only the du correction; the slow continuity's
      ! `h_layer` is authoritative and any residual is absorbed by the end-of-step ALE remap.
      ! bc-PGF correction: `e_anom` is formed from the post-substep eta and the pre-PGF
      ! snapshot and consumed by `apply_bt_correction` via `use_bc_pgf`.  Gated on
      ! `bt_correction_bc_pgf`.
      if (dyn%bt_work%bt_correction_bc_pgf) then
         call compute_e_anom(dyn%bt_work)
      end if
      ! Close the async velocity-apply chain (queue 1) before the first
      ! device consumer reads the applied u_face/v_face.  apply_bt_correction
      ! reads u_face_x_layer / v_face_y_layer on the default queue, so the
      ! whole coriolis→pgf→hvisc→bdrag→surfstress chain must have landed.
      !$acc wait(1)
      ! accel_visc_rem reweight: `u = u_entry + visc_rem·(u − u_entry)` —
      ! friction-dominated near-massless layers cannot keep a
      ! full-strength explicit dt·F kick (MOM6 MOM_dynamics_split_RK2:
      ! `u = u_init + dt·visc_rem_u·(CAu + PFu + diffu)`; the 2026-07-28
      ! forensics injector-#2 fix).  visc_rem is the LAGGED stage
      ! producer (vdiff_apply_momentum) — ≡ 1 before the first vdiff ⇒
      ! no-op, matching MOM6's semantics.
      if (dyn%accel_visc_rem) then
         call accel_visc_rem_reweight(grid%nx_total + 1, grid%ny_total, ms%nz_ml, &
                                      dyn%avr_u0, dyn%bt_work%visc_rem_u, ms%u_face_x_layer)
         call accel_visc_rem_reweight(grid%nx_total, grid%ny_total + 1, ms%nz_ml, &
                                      dyn%avr_v0, dyn%bt_work%visc_rem_v, ms%v_face_y_layer)
      end if
      call profiler_start("ocean_bt_correction")
      call apply_bt_correction(dyn%bt_work, ms, dt_stage, &
                               skip_h_rescale=is_lagrangian, &
                               rescale_tracers=row%tracers, &
                               grid=grid, &
                               use_bc_pgf=dyn%bt_work%bt_correction_bc_pgf, &
                               use_visc_rem=dyn%bt_work%bt_correction_visc_rem, &
                               metrics=metrics, &
                               scale=row%bt_corr_scale, &
                               n_nonfin=dyn%bt_nonfin_step, &
                               n_inner=n_inner)
      if (dyn%bt_nonfin_step > 0) then
         write (output_unit, '("[nan-catch] stage ", i0, " step ", i0, ": ", i0, &
            &" non-finite BT-correction faces (fold skipped — BT loop blown up?)")') &
            stage_id, step_id, dyn%bt_nonfin_step
         flush (output_unit)
      end if
      ! Invariant: ghost face velocities are images of the neighbour's
      ! owned faces before the vertical mixing reads them.  The
      ! visc_rem-weighted fold (and the accel_visc_rem reweight) writes
      ! ghosts with a per-layer weight that is not halo-valid, so refresh
      ! them here.  Configure-time knob, so rank-uniform; a no-op on a
      ! non-periodic single rank.
      if (dyn%bt_work%bt_correction_visc_rem) then
         call ocean_halo_face_x(ms%u_face_x_layer, ms%nz_ml)
         call ocean_halo_face_y(ms%v_face_y_layer, ms%nz_ml)
      end if
      call chksum_state(grid, ms, dyn%chksum_probe, "post_bt_fold", stage_id, step_id)
      ! Land-face velocity reset (C4 / R4b.2): zero re-ingested land-face
      ! layer velocity after the BT correction.  No-op for all-wet.
      call mask_layer_velocities(grid, metrics, ms, bt_work=dyn%bt_work)
      ! Phase-2 vanished-layer velocity reset (R5): runs AFTER apply_bt_correction
      ! so it sees the recombined per-layer velocity.  Only for VCOORD_LAGRANGIAN.
      if (dyn%reset_vanished_u .and. present(vcoord)) then
         if (vcoord%coord_type == VCOORD_LAGRANGIAN) then
            call reset_vanished_layer_velocities(ms, &
                                                 isopycnal_vanish_tol(dyn%angstrom_h, pd_floor=ct%positive_definite))
         end if
      end if
      call profiler_stop("ocean_bt_correction")
      call probe_dS(grid, ms, "after apply_bt_correction", stage_id, step_id)
      call probe_h_vs_eta_residual(grid, ms, dyn%bt_work, stage_id, step_id)

      ! Baroclinic OBC: set per-layer normal velocity at open faces to
      ! Flather mean + zero-gradient baroclinic anomaly (OPEN/TIDAL/
      ! CHAPMAN/NESTED) or uniform clamped_u/v (CLAMPED).  Runs AFTER
      ! apply_bt_correction so it sees the recombined per-layer velocity.
      ! No-op when bc is absent or no edge is open-ish.
      if (present(bc)) then
         call ocean_obc_apply_baroclinic(grid, bc, dyn%bt_work, ms, dt_stage)
         ! The open-edge face values were just rewritten on this tile's
         ! physical rows only; the same faces in a seam ghost (an MPI seam,
         ! OR the local wrap of a single-rank periodic axis) still hold the
         ! pre-OBC velocity, and the boundary-layer scheme below (KPP u*,
         ! shear) reads them before the stage-end exchange.  Refresh
         ! D0-unconditionally, as above.  Collective when decomposed (the
         ! gate is the GLOBAL tags).
         if (ocean_obc_any_open_edge(bc)) then
            call ocean_halo_face_x(ms%u_face_x_layer, ms%nz_ml)
            call ocean_halo_face_y(ms%v_face_y_layer, ms%nz_ml)
         end if
      end if

      ! Sponge.  Map-driven path ([ocean.sponge] enable, PR-23)
      ! supersedes the legacy per-edge band; exactly one of the two runs.
      ! Both run AFTER bt-correction so they see the recombined per-layer
      ! velocity. `sponge_maps_on` is a local logical because Fortran does
      ! not guarantee `.and.` short-circuits past `present()`.
      sponge_maps_on = .false.
      if (present(sp)) sponge_maps_on = sp%enable
      if (sponge_maps_on) then
         call ocean_sponge_apply_maps(grid, sp, ms, dt_stage, tracers=row%relax_tracers)
      else if (present(bc)) then
         call ocean_sponge_apply(grid, bc, ms, dt_stage)
         if (row%relax_tracers) call ocean_sponge_apply_tracers(grid, bc, ms, dt_stage)
      end if
      ! Both sponges relax this tile's PHYSICAL cells only; the copies of
      ! those cells in a seam ghost (an MPI seam, OR the local wrap of a
      ! single-rank periodic axis) keep the un-relaxed value, and the
      ! boundary-layer scheme and the corrector's advection read them
      ! before the stage-end exchange.  Refresh D0-unconditionally, NOT
      ! gated on ocean_halo_is_decomposed_x/y(): on a single-rank periodic
      ! run that gate skipped the re-wrap and the stale seam ghost threw
      ! the console `out` term off by orders of magnitude (see
      ! ocean_halo_exchange_ml_state for the no-op / re-wrap / exchange
      ! contract).  Collective when decomposed (the gate is rank-uniform).
      sponge_seam = sponge_maps_on
      if (present(bc)) then
         sponge_seam = sponge_seam .or. &
                       any([bc%west%bc_type, bc%east%bc_type, bc%south%bc_type, &
                            bc%north%bc_type] == OBC_SPONGE)
      end if
      if (sponge_seam) then
         call ocean_halo_face_x(ms%u_face_x_layer, ms%nz_ml)
         call ocean_halo_face_y(ms%v_face_y_layer, ms%nz_ml)
         call refresh_tracer_ghosts(grid, ms, bc=bc)
      end if

      ! ---- 8. Surface tracer fluxes (heat / salt) ----
      ! Same ordering as the unsplit driver: after horizontal +
      ! vertical tracer transport, before vmix/vdiff.  Both `sf`
      ! and `active` are optional — kernel no-ops when either is
      ! absent / false.
      ! Wet/dry: the dynamic cell mask gates the flux (a dry column's
      ! mm-scale sliver must not be heated, plan §4.4).  sw_pen /
      ! restore / geothermal are configure-time excluded with wetdry
      ! (their additive/piston structure mis-composes with a masked
      ! main deposit); knob off ⇒ the original call, byte-identical.
      if (dyn%bt_work%wetdry_enable) then
         call ocean_surface_flux_apply_tracers(grid, sf, ms, therm_dt, &
                                               active=flux_active, &
                                               wet_dyn=dyn%bt_work%wd_wet_dyn, &
                                               heat_full_depth=dyn%bt_work%wd_heat_full_depth)
      else
         call ocean_surface_flux_apply_tracers(grid, sf, ms, therm_dt, active=flux_active)
      end if
      ! Ice-shelf real freshwater MASS -- see the identical block in
      ! `run_stage`.  `row%budget_weight` is the SAME per-stage weight the
      ! continuity chain's `ocean_accumulate_mass_out` uses (0.5 per
      ! SSP-RK2 stage; 0 / 1 for the pred_corr predictor / corrector), so
      ! the tracked mass source and the tracked boundary outflux are
      ! weighted alike and the console residual closes.
      if (present(cav)) then
         call ocean_cavity_mass_step(grid, metrics, cav, ms, therm_dt, row%budget_weight, &
                                     active=therm_active)
      end if
      ! Surface fresh-water MASS (`freshwater='mass'`), same weight as the cavity's.  Gated
      ! on `flux_active`, not `therm_active`: with `diabatic_first = .false.` the deposit
      ! (and so this) runs once per interval in `apply_deferred_thermo`; the pred_corr
      ! predictor never runs it (`therm_active` is false there).
      if (present(sf)) then
         call ocean_surface_fw_mass_step(grid, sf, ms, metrics%areaT, therm_dt, row%budget_weight, &
                                         active=flux_active)
      end if
      call apply_sw_and_restore(grid, metrics, sf, ms, therm_dt, flux_active, wl=wl)
      call ocean_geothermal_apply_tracers(grid, geo, ms, therm_dt, active=flux_active)
      call probe_dS(grid, ms, "after surface flux", stage_id, step_id)
      ! Ideal-age tracer: interior aging only (1 s/s), thermo-cadence gated (PR-7).  The
      ! surface Dirichlet reset runs once per outer step in `ocean_dyn_step_split`.
      !
      ! `row%tracers` makes the source rate SCHEME-INDEPENDENT.  Under ssp_rk2 it fires
      ! on both identical stages and `rk2_average` turns the two into one.  Under pred_corr
      ! there is no average, so a predictor application would survive and age the ocean at
      ! 2x; skipping the predictor leaves one application per outer step.
      call ocean_ideal_age_apply(grid, ms, therm_dt, &
                                 active=dyn%is_thermo_step() .and. row%tracers &
                                 .and. .not. dyn%thermo_deferred())
      ! WOMBAT-lite light + ecosystem source, same gating as the ideal age (one application per
      ! interval: corrector only, and not when the interval-end block applies it) plus the thermo
      ! switch of the surface-flux apply (`flux_active`).
      if (present(wl)) then
         if (flux_active) call ocean_wombatlite_source(grid, ms, wl, therm_dt, sf=sf, epbl=epbl, vmix=vmix)
      end if

      ! ---- 9. Vertical mixing (implicit, stable under any dt) ----
      ! `bt_work=dyn%bt_work` is the visc_rem PRODUCER call (when `bt_visc_rem_producer` is
      ! on): it refills `bt_work%visc_rem_u/v` from THIS stage's momentum solve.  Consumers
      ! read the previous stage's gamma before the next refresh (one-stage lag, accepted for
      ! v1); at stage 1 of step 1 gamma is at its `source=1.0` init, so the first correction
      ! is h-only (benign).
      ! pred_corr predictor: implicit friction is applied to the provisional velocity
      ! (`vertvisc(up, dt_pred)`, MOM6), so grounded-layer ballistics are absorbed BEFORE the
      ! predictor continuity forms u_av.  Momentum only; dt_vel = BE*dt matches MOM6's dt_pred.
      ! `dt_remnant`: its viscous remnant is still built at the full `dt`, as in MOM6.
      if (fold_top) then
         call vmix_apply_in_stage(grid, dyn, vmix, vd, ss, bd, ms, dt_vel, stage, sf, epbl=epbl, &
                                  kshear=kshear, vmix_tidal=vmix_tidal, bt_work=dyn%bt_work, &
                                  metrics=metrics, &
                                  apply_tracers=(row%tracers .and. .not. dyn%thermo_deferred()), &
                                  lambda_top_u=td%lambda_top_u, lambda_top_v=td%lambda_top_v, &
                                  cover_u=td%cover_u, cover_v=td%cover_v, &
                                  dt_remnant=dt_stage, bc=bc, refresh_slow=row%refresh_vmix, dt_refresh=dt_mix, &
                                  ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
      else
         call vmix_apply_in_stage(grid, dyn, vmix, vd, ss, bd, ms, dt_vel, stage, sf, epbl=epbl, &
                                  kshear=kshear, vmix_tidal=vmix_tidal, bt_work=dyn%bt_work, &
                                  metrics=metrics, &
                                  apply_tracers=(row%tracers .and. .not. dyn%thermo_deferred()), &
                                  dt_remnant=dt_stage, bc=bc, refresh_slow=row%refresh_vmix, dt_refresh=dt_mix, &
                                  ice_lam_u=ice_lam_u, ice_uref_u=ice_uref_u, ice_lam_v=ice_lam_v, ice_uref_v=ice_uref_v)
      end if
      ! WOMBAT-lite: the coupled sinking solve of the particles `vdiff_apply_tracers` skipped, in the
      ! stage that applied the source (same gate: one application per interval).
      if (present(wl)) then
         if (flux_active) call ocean_wombatlite_sink(grid, ms, wl, therm_dt, vd, vmix)
      end if
      ! KE attribution: implicit vertical friction (+ folded drag/stress
      ! when implicit_*) — the stage-close segment (debug_ke_attr).
      call ke_probe_sample(grid, ms, dyn%ke_probe, "vdiff_vmix", stage_id, step_id, &
                           ke_per_x, ke_per_y)
      call chksum_state(grid, ms, dyn%chksum_probe, "stage_close", stage_id, step_id)
      call probe_dS(grid, ms, "after vdiff/vmix (stage end)", stage_id, step_id)

      ! pred_corr: the continuity + tracer chain runs HERE — after the
      ! single prognostic update (corrector) / provisional up (predictor)
      ! and after the implicit friction — so the thickness advances with
      ! the UPDATED velocities via uhbt + u_cor.  This is the
      ! forward-backward gravity-wave pairing that lifts the
      ! internal-wave dt ceiling (SPEC §1 fact 5, §2 C8).
      if (row%continuity_last) then
         ! The surface fluxes and the vertical mixing above updated every tracer column,
         ! ghosts included, but a ghost column's diffusivity comes from the TILE's data and
         ! differs from the neighbour's interior value wherever the boundary layer or
         ! smoothing stencil reaches past the ghost band.  The corrector's tracer advection
         ! then reads ghosts that are not images of the neighbour, so the answer depended on
         ! where a seam fell.  ssp_rk2 never sees this.  Refresh the tracer ghosts first.
         call refresh_tracer_ghosts(grid, ms, bc)
         call run_continuity_chain(grid, metrics, dyn, ct, hd, va, redi, varmix, ms, &
                                   dt_stage, therm_dt, therm_active, is_lagrangian, &
                                   h_min_floor, row%budget_weight, row, &
                                   stage_id, step_id, bc=bc, mle=mle)
         ! The renormaliser skips a face whose upwind column is empty, which would keep that
         ! face's old `u_av`; a blocked face carries no mean velocity.
         if (dyn%bt_work%wetdry_enable) then
            call mask_time_mean_velocities(metrics, ms, bt_work=dyn%bt_work)
         end if
      end if

      ! ---- 10. Stage-end seam reconciliation (tripolar only) ----
      ! The velocity applies + bt-correction + sponge updated v/u/h/tracers
      ! AFTER the post-continuity fold; the duplicated-DOF v/corner row must
      ! be re-projected and the north ghosts re-folded so the stage output
      ! is fully seam-consistent (the v on-row antisymmetric projection is
      ! "applied after each update of v" — Appendix A).  Periodic-first-
      ! fold-second: re-wrap periodic ghosts, then fold.  No-op when not
      ! folding (and when no periodic axis is set the periodic wrap no-ops too).
      ! O2: unconditional multi-rank ghost exchange (D0 — no-op on 1 rank).
      call ocean_halo_exchange_ml_state(ms)
      if (present(bc)) then
         if (bc%north_fold) then
            call ocean_periodic_wrap_state(grid, bc, ms, &
                                           skip_x=ocean_halo_is_decomposed_x(), skip_y=ocean_halo_is_decomposed_y())
            call ocean_fold_wrap_state(grid, bc, ms)
         end if
      end if
   end subroutine run_stage_split

   pure subroutine extrapolate_impl(n1, n2, n3, w0, w1, w2, f, f_old1, f_old2)
      !! `f = w0*f + w1*f_old1 + w2*f_old2`, then shift the two older levels.
      !! Point by point, ghosts included.
      integer, intent(in) :: n1, n2, n3
      real(wp), intent(in) :: w0, w1, w2
      real(wp), intent(inout) :: f(n1, n2, n3), f_old1(n1, n2, n3), f_old2(n1, n2, n3)
      real(wp) :: f_now
      integer :: i, j, k

      do concurrent(k=1:n3, j=1:n2, i=1:n1) local(f_now)
         f_now = f(i, j, k)
         f(i, j, k) = w0*f_now + w1*f_old1(i, j, k) + w2*f_old2(i, j, k)
         f_old2(i, j, k) = f_old1(i, j, k)
         f_old1(i, j, k) = f_now
      end do
   end subroutine extrapolate_impl

   pure subroutine rss_f_bt_fast_impl(nx_face, ny_uface, nx_vface, ny_face, F_bt_u, F_bt_v, &
                                      F_bt_u_fast, F_bt_v_fast)
      !! `run_stage_split` slow-forcing assembly: `F_bt_*_fast = F_bt_* - F_bt_*_fast`.
      !! Flat explicit-shape impl: indexing `dyn%bt_work%` components in the loops
      !! makes ifx re-map the parent object on every launch.
      integer, intent(in) :: nx_face, ny_uface, nx_vface, ny_face
      real(wp), intent(in) :: F_bt_u(nx_face, ny_uface), F_bt_v(nx_vface, ny_face)
      real(wp), intent(inout) :: F_bt_u_fast(nx_face, ny_uface), F_bt_v_fast(nx_vface, ny_face)
      integer :: i, j

      do concurrent(j=1:ny_uface, i=1:nx_face)
         F_bt_u_fast(i, j) = F_bt_u(i, j) - F_bt_u_fast(i, j)
      end do
      do concurrent(j=1:ny_face, i=1:nx_vface)
         F_bt_v_fast(i, j) = F_bt_v(i, j) - F_bt_v_fast(i, j)
      end do
   end subroutine rss_f_bt_fast_impl

   pure subroutine rss_tilt_shift_impl(nx_ts, ny_ts, bt_eta, bt_eta_end, bt_tilt_shift)
      !! `run_stage_split` ice-tilt shift `bt_tilt_shift = bt_eta - bt_eta_end`.
      !! Flat explicit-shape impl (see `rss_f_bt_fast_impl`).
      integer, intent(in) :: nx_ts, ny_ts
      real(wp), intent(in) :: bt_eta(nx_ts, ny_ts), bt_eta_end(nx_ts, ny_ts)
      real(wp), intent(inout) :: bt_tilt_shift(nx_ts, ny_ts)
      integer :: i_ts, j_ts

      do concurrent(j_ts=1:ny_ts, i_ts=1:nx_ts)
         bt_tilt_shift(i_ts, j_ts) = bt_eta(i_ts, j_ts) - bt_eta_end(i_ts, j_ts)
      end do
   end subroutine rss_tilt_shift_impl

   pure subroutine rss_wall_zero_impl(nx_face, ny_uface, nx_vface, ny_face, nghost, nx_phys, ny_phys, &
                                      bc_w_drv, bc_e_drv, bc_s_drv, bc_n_drv, has_w_drv, has_e_drv, &
                                      has_s_drv, has_n_drv, bt_uhbt, bt_vhbt)
      !! `run_stage_split` physical-wall reconciliation: zero the wall faces of
      !! `bt_uhbt`/`bt_vhbt`.  Flat explicit-shape impl (see `rss_f_bt_fast_impl`).
      integer, intent(in) :: nx_face, ny_uface, nx_vface, ny_face, nghost, nx_phys, ny_phys
      integer, intent(in) :: bc_w_drv, bc_e_drv, bc_s_drv, bc_n_drv
      logical, intent(in) :: has_w_drv, has_e_drv, has_s_drv, has_n_drv
      real(wp), intent(inout) :: bt_uhbt(nx_face, ny_uface), bt_vhbt(nx_vface, ny_face)
      integer :: i, j

      do concurrent(j=1:ny_uface)
         if (bc_w_drv == OBC_WALL .and. has_w_drv) bt_uhbt(nghost + 1, j) = 0.0_wp
         if (bc_e_drv == OBC_WALL .and. has_e_drv) bt_uhbt(nghost + nx_phys + 1, j) = 0.0_wp
      end do
      do concurrent(i=1:nx_vface)
         if (bc_s_drv == OBC_WALL .and. has_s_drv) bt_vhbt(i, nghost + 1) = 0.0_wp
         if (bc_n_drv == OBC_WALL .and. has_n_drv) bt_vhbt(i, nghost + ny_phys + 1) = 0.0_wp
      end do
   end subroutine rss_wall_zero_impl

   pure function carries_density(dyn, row) result(ok)
      !! Whether T and S advance provisionally between the stages of this
      !! step.  Not in a tracer window (`dt_tracer_advect_ratio > 1`), where
      !! they are held for several steps anyway.
      type(ocean_dyn_t), intent(in) :: dyn
      type(split_stage_t), intent(in) :: row
      logical :: ok
      ok = row%carry_density .and. dyn%enable_thermodynamics .and. dyn%dt_tracer_advect_ratio <= 1
   end function carries_density

   subroutine restore_density_tracers(ms)
      !! Put the start-of-step temperature and salinity back.
      type(multilayer_state_t), intent(inout) :: ms
      integer :: n, it
      integer :: idx(2)

      if (.not. allocated(ms%tracers)) return
      idx = [ms%idx_temperature, ms%idx_salinity]
      do n = 1, 2
         it = idx(n)
         if (it <= 0) cycle
         call copy_field_3d(ms%tracers(it)%c0, ms%tracers(it)%c, size(ms%tracers(it)%c, 1), &
                            size(ms%tracers(it)%c, 2), size(ms%tracers(it)%c, 3))
      end do
   end subroutine restore_density_tracers

   subroutine fill_start_ghosts(grid, bc, ms)
      !! Give `h, u, v` and the tracers valid ghosts before `save_state`:
      !! the seam fill a stage does at its entry, then the open-edge fill
      !! `run_continuity_chain` does ahead of its fluxes.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(inout), optional :: bc
      type(multilayer_state_t), intent(inout) :: ms

      call ocean_halo_exchange_ml_state(ms)
      if (.not. present(bc)) return
      call ocean_periodic_wrap_state(grid, bc, ms, &
                                     skip_x=ocean_halo_is_decomposed_x(), skip_y=ocean_halo_is_decomposed_y())
      call ocean_fold_wrap_state(grid, bc, ms)
      call ocean_obc_fill_ghosts(grid, bc, ms)
      if (ocean_obc_any_open_edge(bc)) then
         call ocean_halo_centre(ms%h_layer, ms%nz_ml)
         call refresh_tracer_ghosts(grid, ms, bc=bc)
      end if
   end subroutine fill_start_ghosts

   subroutine wd_stage_mask_restart(grid, dyn, table, stage)
      !! Wet/dry hysteresis across the outer stages: a stage whose result is
      !! discarded (`restore_start`, the `pred_corr` predictor) and the stage
      !! after it both start from the step-n wet mask.  The first saves the
      !! running mask `wd_wet_dyn` into `wd_wet_n`, the second restores it.
      !! A no-op without dynamic wetting and drying.
      type(hgrid_t), intent(in) :: grid
      type(ocean_dyn_t), intent(inout) :: dyn
      type(split_step_table_t), intent(in) :: table
      integer, intent(in) :: stage
         !! 1-based index of the stage about to run.

      if (.not. allocated(dyn%bt_work%wd_wet_n)) return
      if (table%stage(stage)%restore_start) then
         call dyn_copy_2d_impl(grid%nx_total, grid%ny_total, dyn%bt_work%wd_wet_dyn, dyn%bt_work%wd_wet_n)
      else if (stage > 1) then
         if (table%stage(stage - 1)%restore_start) then
            call dyn_copy_2d_impl(grid%nx_total, grid%ny_total, dyn%bt_work%wd_wet_n, dyn%bt_work%wd_wet_dyn)
         end if
      end if
   end subroutine wd_stage_mask_restart

   subroutine end_split_stage(row, dyn, ms)
      !! Close one outer stage: discard its result when the stage table says
      !! so (`restore_start`), and count one more stored `ab3` time level
      !! (at most two) after a stage that extrapolates.
      type(split_stage_t), intent(in) :: row
      type(ocean_dyn_t), intent(inout) :: dyn
      type(multilayer_state_t), intent(inout) :: ms

      if (row%restore_start) call restore_state(ms)
      if (row%extrapolate) dyn%ab_n_old = min(dyn%ab_n_old + 1.0_wp, 2.0_wp)
   end subroutine end_split_stage

   subroutine remap_ab3_history(grid, vcoord, nz, dyn)
      !! Move the stored `ab3` Coriolis and advection tendencies onto the
      !! layers the ALE remap just produced.  A no-op unless `ab3` allocated them.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vcoord_t), intent(inout) :: vcoord
      integer, intent(in) :: nz
         !! Number of layers.
      type(ocean_dyn_t), intent(inout) :: dyn

      if (.not. allocated(dyn%ab_cor_u1)) return
      call ocean_remap_face_tendencies(grid, vcoord, nz, vcoord%remap_method, dyn%ab_cor_u1, dyn%ab_cor_v1)
      call ocean_remap_face_tendencies(grid, vcoord, nz, vcoord%remap_method, dyn%ab_cor_u2, dyn%ab_cor_v2)
   end subroutine remap_ab3_history

   subroutine refresh_tracer_ghosts(grid, ms, bc)
      !! Re-fill every tracer's ghost band from its owners: the halo
      !! exchange (MPI seams, and the local periodic wrap on an undecomposed
      !! periodic axis — the halo primitive does both), then the tripolar
      !! north fold on the rank that owns it.  Thickness and velocity are
      !! left alone.  Collective (every rank calls it).
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_bc_state_t), intent(in), optional :: bc
      integer :: it

      if (.not. allocated(ms%tracers)) return
      call profiler_start("ocean_comms_ml")
      ! every tracer in one batched exchange (bitwise the per-tracer loop)
      call ocean_halo_exchange_centre_tracers(ms, ms%nz_ml, include_h=.false.)
      call profiler_stop("ocean_comms_ml")
      if (present(bc)) then
         if (bc%north_fold) call ocean_fold_wrap_centre_3d_state(grid, bc, ms)
      end if
   end subroutine refresh_tracer_ghosts

   pure function ocean_dyn_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the split-RK2 driver (BT work state
      !! + wide-halo shadow state) slot (0 when unallocated).
      class(ocean_dyn_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = this%bt_work%bytes()
      ! accel_visc_rem stage-entry snapshots (allocated at setup when the
      ! knob is on; 0 on the default-off path where they stay unallocated).
      nbytes = nbytes + arr_bytes(this%avr_u0) + arr_bytes(this%avr_v0)
      nbytes = nbytes + arr_bytes(this%bt_eta_start) + arr_bytes(this%bt_ubt_start) &
               + arr_bytes(this%bt_vbt_start)
      nbytes = nbytes + arr_bytes(this%ab_cor_u1) + arr_bytes(this%ab_cor_u2) &
               + arr_bytes(this%ab_cor_v1) + arr_bytes(this%ab_cor_v2) &
               + arr_bytes(this%ab_ref_u1) + arr_bytes(this%ab_ref_u2) &
               + arr_bytes(this%ab_ref_v1) + arr_bytes(this%ab_ref_v2)
      ! Wide-halo BT march-in shadow state (`[ocean.bt] bt_halo > 0`).
      ! Allocated + device-mapped by `ocean_dyn_enable_bt_wide`, which the
      ! driver runs AFTER `ocean_state_enter_data`; the driver therefore
      ! latches `mem_set_counted_budget` after that call so this term is in
      ! the snapshot.  Unallocated at bt_halo = 0 ⇒ 0.
      if (allocated(this%bt_wide)) nbytes = nbytes + this%bt_wide%bytes()
   end function ocean_dyn_bytes

end module rdb_ocean_dyn
