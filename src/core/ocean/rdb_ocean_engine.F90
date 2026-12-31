!! Shared setup, step, and teardown for the ocean dynamical core.
module rdb_ocean_engine
   !! Used by the command-line driver, C API, and benchmark. `engine_setup`
   !! owns the ordered configuration sequence; preserve its stage order.
   !!
   !! `ocean_engine_t` owns the ocean state and setup products needed
   !! across calls. `engine_step`, `engine_step_ice`, and
   !! `engine_step_finalize` separate the outer-step work so ice physics
   !! runs before surface-flux assembly.
   !!
   !! NetCDF support is optional. NetCDF-only paths are guarded and fail
   !! explicitly if requested in a build without NetCDF.
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_barotropic_dtbt, only: bt_dtbt_dt_max, bt_dtbt_n_inner
   use rdb_barotropic_substep, only: chapman_setup_corner, chapman_workspace_cleanup, barotropic_rigid_ice_cleanup
   use rdb_calendar, only: parse_date
   use rdb_column_pool, only: column_pool_cleanup
   use rdb_config, only: config_t, ocean_ice_config_t, bt_dtbt_is_set, resolve_bt_halo, bt_halo_auto_exclusion, &
                         BT_HALO_AUTO_SENTINEL, BT_N_INNER_UNSET, bt_split_derived, diag_monthly_ok
   use rdb_constants, only: wp
   use rdb_decomp, only: decomp_t, decomp_init_from_config, decomp_log_summary, &
                         decomp_auto_factor
   use rdb_decomp_split, only: decomp_split_min_width, decomp_x_widths_check, XW_OK
   use rdb_eos, only: parse_ts_convention, TS_CONS_ABS
   use rdb_field_pool, only: field_pool_cleanup
   use rdb_grid, only: hgrid_t
   use rdb_grid_reduce, only: grid_allreduce_sum_i8
   use rdb_halo, only: halo_allreduce_sum_i8, halo_allreduce_min
   use rdb_ocean_boundary_data, only: ocean_boundary_data_constant_t
   use rdb_ocean_boundary_types, only: ocean_bc_state_set_edges, ocean_bc_state_set_topology, &
                                       ocean_bc_type_from_string, OBC_PERIODIC, OBC_WALL, &
                                       OBC_TRIPOLAR_FOLD, OBC_CHAPMAN, OBC_OPEN, OBC_TIDAL, &
                                       OBC_CLAMPED, OBC_SPONGE
   use rdb_ocean_budgets, only: ocean_budget_stage_weight
   use rdb_ocean_cavity_flux, only: ocean_cavity_flux_step
   use rdb_ocean_density_salinity, only: density_salinity_cleanup
   use rdb_ocean_diag, only: DIAG_VGRID_LAYER, DIAG_VGRID_Z_FIXED, &
                             DIAG_VGRID_SIGMA, DIAG_VGRID_ZSTAR, DIAG_VGRID_DENSITY, &
                             DIAG_DT_MONTHLY
   use rdb_ocean_diag_derived, only: apply_diag_selection
   use rdb_ocean_diag_fills, only: set_diag_remap_method, parse_diag_remap_scheme, &
                                   set_diag_mask_vanished, diag_remap_workspace_cleanup, &
                                   diag_col_workspace_reserve, diag_density_share_begin, &
                                   diag_density_share_end
   use rdb_ocean_dyn, only: SPLIT_SCHEME_PRED_CORR, ocean_dyn_step, ocean_dyn_step_split, ocean_porous_refresh, &
                            ocean_dyn_enable_bt_wide, isopycnal_vanish_tol
   use rdb_ocean_fold_apply, only: ocean_fold_wrap_state, ocean_fold_wrap_eta_2d, ocean_fold_wrap_centre_flat
   use rdb_ocean_fold_exchange, only: ocean_fold_exchange_init, ocean_fold_exchange_reserve, &
                                      ocean_fold_exchange_destroy, ocean_fold_north_corner, &
                                      FOLD_CTX_WIDE
   use rdb_ocean_geothermal, only: ocean_geothermal_t
   use rdb_ocean_halo, only: ocean_halo_init, ocean_halo_destroy, ocean_halo_reserve, &
                             ocean_halo_centre, &
                             ocean_halo_bt_group_2d, ocean_halo_face_x, &
                             ocean_halo_bt_group_2d_wide, ocean_halo_is_decomposed, &
                             ocean_halo_is_decomposed_x, ocean_halo_is_decomposed_y
   use rdb_ocean_halo_state, only: ocean_halo_exchange_ml_state, ocean_halo_exchange_ice_state, &
                                   ocean_halo_exchange_ice_fluxes, &
                                   ocean_seam_refresh_surface_flux, ocean_seam_refresh_sw_net, &
                                   ocean_halo_exchange_centre_field
   use rdb_ocean_metrics, only: metrics_assemble_from_supergrid_arrays, metrics_finalize, &
                                metrics_fold_periodic_ghosts
   use rdb_ocean_p_surf, only: p_surf_balance_ic_impl, p_surf_open_edges
   use rdb_ocean_periodic, only: ocean_periodic_wrap_state, ocean_periodic_wrap_centre_2d
   use rdb_ocean_setup, only: configure_ocean_metrics, configure_ocean_land_mask, &
                              configure_ocean_forcing, &
                              configure_ocean_drag, &
                              configure_ocean_hdiff, &
                              configure_ocean_vmix, configure_ocean_tracers, configure_ocean_lateral, &
                              configure_ocean_reference_density, &
                              configure_ocean_pgf, configure_ocean_bt, &
                              configure_ocean_bt_split, configure_ocean_bc, &
                              configure_ocean_z_fixed_profile, &
                              configure_ocean_tides, configure_ocean_p_surf, &
                              configure_ocean_wave_drag, configure_ocean_porous, &
                              configure_ocean_closed_faces, &
                              configure_ocean_k_top, configure_ocean_k_bot, &
                              configure_ocean_cavity, &
                              configure_ocean_cavity_melt, &
                              configure_ocean_top_drag, &
                              configure_ocean_wetdry, &
                              configure_ocean_sponge
   use rdb_ocean_sponge, only: ocean_sponge_snapshot_reference, ocean_sponge_refresh_target
   use rdb_ocean_stability_audit, only: ocean_stability_audit
   use rdb_ocean_state, only: ocean_state_t, ocean_state_enter_data, ocean_state_exit_data, &
                              ocean_state_seed_from_cfg, ocean_state_restart_read, &
                              ocean_state_seed_temp_perturbation
   use rdb_ocean_surface_flux, only: ocean_surface_flux_assemble, ocean_surface_flux_set_ice_ground, &
                                     ocean_surface_flux_ice_load_floating, &
                                     ocean_surface_flux_refresh_sw_net, &
                                     ocean_surface_flux_accumulate, &
                                     ocean_surface_flux_apply_interval_mean, &
                                     ocean_surface_flux_clear_accum, &
                                     ocean_surface_flux_fw_virtual_step, parse_surface_freshwater, &
                                     SURF_FW_MASS, SURF_FW_INVALID, SURF_FW_VIRTUAL, &
                                     parse_runoff_under_shelf, ROF_SHELF_INVALID, &
                                     ocean_surface_flux_apply_ice_load, ocean_surface_flux_assemble_p_surf
   use rdb_ocean_surface_flux_diag, only: surface_flux_diag_applied, surface_flux_diag_components, &
                                          surface_flux_diag_water_request, surface_flux_diag_water_hold
   use rdb_ocean_surface_stress, only: ocean_surface_stress_set_shelf_from_ustar
   use rdb_ocean_vcoord, only: parse_ocean_vcoord_type, VCOORD_LAGRANGIAN
   use rdb_state, only: register_default_tracers
   use rdb_vcoord, only: parse_remap_method
#ifndef RDB_NO_NETCDF
   use rdb_atm_state, only: atm_state_configure, atm_state_update
   use rdb_ice_fast_input, only: ice_fast_input_configure, ice_fast_input_apply
   use rdb_ice_obc_input, only: ice_obc_input_configure, ice_obc_input_apply
   use rdb_comm_env, only: comm_env_compute_comm, comm_env_compute_rank
   use rdb_io_netcdf, only: output_filename, output_rank_filename, ensure_directory_exists
   use rdb_io_server, only: io_client_active
   use rdb_ocean_bulk_forcing, only: bulk_forcing_configure, bulk_forcing_apply, bulk_forcing_wants_cice_wind, &
                                     bulk_forcing_wants_sis2_wind
   use rdb_ocean_data_forcing, only: ocean_data_forcing_configure, ocean_data_forcing_apply, &
                                     ocean_data_forcing_register_sss
   use rdb_ocean_data_input, only: ocean_data_input_update_all
   use rdb_ocean_diag_netcdf, only: open_stream, open_run_stream, close_stream, &
                                    diag_file_has_frames
   use rdb_ocean_obc_input, only: ocean_obc_input_configure, ocean_obc_input_apply
   use rdb_ocean_sw_chl, only: sw_chl_configure, sw_chl_apply
   use rdb_wombatlite, only: ocean_wombatlite_gas_inputs
   use rdb_wombatlite_co2_file, only: wombatlite_co2_configure
   use rdb_wombatlite_dust, only: wombatlite_dust_configure, wombatlite_dust_apply
#endif
   use rdb_ice_atm_forcing, only: ice_atm_forcing_restoring
   use rdb_ice_cice_hooks, only: ice_cice_bind, ice_cice_step, ice_cice_ic_apply, ice_cice_post_enter, &
                                 ice_cice_unbind
   use rdb_ice_dyn_c, only: ice_dyn_c_step, ice_dyn_c_metrics_build
   use rdb_ice_evp, only: ice_evp_params_t, ice_evp_params_from_config, ice_evp_step
   use rdb_ice_frazil, only: ice_frazil_accumulate, ice_frazil_accumulate_column
   use rdb_ice_frazil_suspended, only: ice_frazil_suspended_step
   use rdb_ice_frazil_uptake, only: ice_frazil_uptake
   use rdb_ice_init, only: ice_ic_params_t, ice_ic_params_from_config, ice_init_apply, &
                           ICE_IC_CONC_ZERO
   use rdb_ice_melt_potential, only: ice_melt_potential
   use rdb_ice_ocean_coupler, only: ice_ocean_stress_resume_apply, ice_ocean_stress_cleanup, &
                                    ice_ocean_brine_flux, ice_ocean_heat_flux, &
                                    ice_ocean_sw_flux, ice_ocean_stress_flux, ice_ocean_stress_flux_c
   use rdb_ice_sw_wiring, only: ice_sw_wiring_cleanup
   use rdb_ice_transport_seam_comm, only: ice_transport_seam_bind
   use rdb_wombatlite, only: ocean_wombatlite_step_inputs
#ifndef RDB_NO_NETCDF
   use rdb_ice_atm_forcing, only: ice_atm_forcing_from_atm
#endif
   use pic_logger, only: logger => global_logger
   use pic_mpi_lib, only: bcast
   use pic_strings, only: to_string
   use rdb_error_ring, only: fail
   use rdb_ice_basal_flux, only: ice_compute_basal_flux
   use rdb_ice_cgrid_metrics, only: ice_open_mask_fill
   use rdb_ice_itd, only: ice_adjust_categories
   use rdb_ice_snow, only: ice_snowfall_ocean_share
   use rdb_ice_state, only: ice_aggregates_fill, ice_select_mask, ice_cells_under_shelf
   use rdb_ice_thermo_driver, only: ice_thermo_driver_step
   use rdb_ice_transport, only: ice_transport_step
   use rdb_ocean_ic_inject, only: staged_tracer_t, ocean_ic_apply_staged
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP, OCEAN_STATUS_ERR_BAD_SHAPE, &
                               OCEAN_STATUS_ERR_IO
   use rdb_profiler, only: profiler_start, profiler_stop
   implicit none
   private

   public :: ocean_engine_t
   public :: WETDRY_OPEN_EDGE_MIN_FACTOR
   public :: engine_setup
   public :: engine_enter_data
   public :: engine_step
   public :: engine_step_ice
   public :: engine_step_finalize
   public :: engine_exit_data
   public :: engine_teardown
   public :: diag_vgrid_from_name

   real(wp), parameter :: WETDRY_OPEN_EDGE_MIN_FACTOR = 10.0_wp
      !! Minimum resting depth of a wet column on an OPEN / TIDAL edge under
      !! dynamic wet/dry, as a multiple of `[ocean.wetdry] dry_depth`
      !! (`check_wetdry_open_edge_depth`).  The Flather velocity scales with
      !! `sqrt(g/max(D, 1e-6))`, so a near-dry edge column runs away on any rank
      !! count; empirical: 0.35 m blew up, 0.6 m was stable (0.25 m tide,
      !! `dry_depth = 0.05`), and the factor 10 (0.5 m) lies between.

   type :: ocean_engine_t
      !! One ocean simulation's setup products, minus the caller-owned
      !! time-loop bookkeeping (t_current/n_steps/status-restart
      !! cadence/console_stats stay with the caller — see the module
      !! docstring).
      type(ocean_state_t) :: state
      type(hgrid_t) :: grid
      type(ocean_geothermal_t) :: geo
      type(ocean_boundary_data_constant_t) :: bc_source
         !! Boundary data source, refreshed once per outer step via
         !! `engine_step` -> `bc_source%update(t, state%bc)`.
      type(decomp_t) :: decomp
      type(ice_evp_params_t) :: evp_params
         !! Sea-ice EVP physical + numerical parameters, built once from
         !! `[ocean.ice]` at setup.
      type(ice_ic_params_t) :: ic_par
         !! Sea-ice initial-condition parameters, built once from
         !! `[ocean.ice_ic]` at setup.
      real(wp) :: cfl_vtol = 0.0_wp
         !! Console-stats MaxCFL vanish tolerance; 0 when off. Consumed
         !! by the caller's own `ocean_console_stats_report`, not by
         !! the engine itself.
      integer :: n_inner = 0
         !! Resolved barotropic fast-loop substep count
         !! (`cfg%ocean%bt%n_inner`, possibly auto-derived by
         !! `configure_ocean_bt_split`). `engine_step` dispatches to
         !! the split-RK2 path when `n_inner >= 1`, else the legacy
         !! unsplit `ocean_dyn_step` — mirrors `driver_run_ocean`'s own
         !! dispatch exactly; `engine_setup` does not itself require
         !! `n_inner >= 1` (a caller wanting that guarantee, such as
         !! the C ABI, checks it after `engine_setup` returns).
      logical :: dtbt_dynamic = .false.
         !! `[ocean.bt] dtbt` set with `dtbt_reset_period >= 0`: `n_inner`
         !! is re-derived from the live thicknesses inside `engine_step`.
      real(wp) :: dtbt = 0.0_wp
         !! Latched `[ocean.bt] dtbt` (only meaningful when `dtbt_dynamic`).
      real(wp) :: dtbt_reset_period = -1.0_wp
         !! Latched `[ocean.bt] dtbt_reset_period`.
      real(wp) :: dtbt_bebt = 0.0_wp
         !! Latched `[ocean.bt] bebt` for the `dt_max` formula.
      real(wp) :: dtbt_next_t = -huge(1.0_wp)
         !! Simulation time at/after which `n_inner` is re-derived next
         !! (period > 0); unused for period 0.
      logical :: diag_enabled = .false.
         !! Latched `cfg%ocean%diag%enabled` at setup, so `engine_step`
         !! can gate its `state%diag%step` call without needing `cfg`.
      logical :: device_mapped = .false.
         !! True between `engine_enter_data` and `engine_exit_data`.
      logical :: ice_load_balance_ic = .false.
         !! `[ocean.psurf] ice_load_balance_ic` as latched at setup (cold start only).
      real(wp) :: ice_load_min_column = 0.0_wp
         !! `[ocean.psurf] ice_load_min_column` as latched at setup (grounded-ice cap; 0 = off).
      logical :: warm_restart = .false.
         !! Latched by `engine_setup`: the prognostic state came from a
         !! checkpoint, ghosts included, so no setup pass may re-derive its
         !! halo (see the init-time wrap in `engine_setup`).
      logical :: is_setup = .false.
         !! True once `engine_setup` has completed (host-side only;
         !! device mapping is a separate step).

      ! ---- P2.5: pre-create geometry injection staging ----
      ! Populated (by the C ABI's rdb_ocean_stage_* calls, or directly by
      ! a Fortran caller) BEFORE engine_setup runs, and consumed inside it —
      ! geometry must land before ocean_state_enter_data, exactly like
      ! passive-tracer registration (registry_locked closes at enter_data).
      ! Unset (not `allocated`/`.false.`) ⇒ engine_setup falls through to
      ! its ordinary input-driven path, byte-identical to before P2.5.
      real(wp), allocatable :: staged_bathymetry(:, :)
         !! Interior-sized (nx_phys, ny_phys) bathymetry, RAW in the
         !! caller's own sign convention (`staged_bathymetry_convention`).
         !! Consumed by `ocean_state_seed_from_cfg`'s `injected_b` argument,
         !! which overrides `cfg%ocean%topo%topo_config` entirely.
      integer :: staged_bathymetry_convention = 0
         !! `BATHY_CONVENTION_*` (`rdb_ocean_bathymetry_inject`). Only
         !! meaningful when `staged_bathymetry` is allocated — no default
         !! (D6.2: sign is the single most dangerous argument here).
      real(wp), allocatable :: staged_metrics_x(:, :), staged_metrics_y(:, :)
      real(wp), allocatable :: staged_metrics_dx(:, :), staged_metrics_dy(:, :)
      real(wp), allocatable :: staged_metrics_area(:, :)
         !! In-memory MOM6-style supergrid arrays
         !! (`metrics_assemble_from_supergrid_arrays`'s `sg_x/sg_y/sg_dx/
         !! sg_dy/sg_area`). When `staged_metrics_x` is allocated,
         !! `engine_setup` assembles metrics directly from these instead of
         !! dispatching on `cfg%ocean%grid%grid_config`.
      real(wp), allocatable :: staged_h(:, :, :)
         !! Staged layer thickness `(nx_phys, ny_phys, nz)`, k = 1 the bed.
         !! Applied by `engine_setup` (via `ocean_ic_apply_staged`) right
         !! after the built-in IC seed and before the sponge snapshot.
      real(wp), allocatable :: staged_u(:, :, :)
         !! Staged x-face velocity `(nx_phys+1, ny_phys, nz)`.
      real(wp), allocatable :: staged_v(:, :, :)
         !! Staged y-face velocity `(nx_phys, ny_phys+1, nz)`.
      type(staged_tracer_t), allocatable :: staged_tracers(:)
         !! Staged tracer concentrations by registry name (resolved at
         !! `engine_setup`, after the registry exists).
      integer :: staged_balance_mode = 0
         !! `BALANCE_*` requested by `rdb_ocean_stage_balance` (0 = none).
         !! Run by the API finalize AFTER `engine_enter_data`, because the
         !! balance drives device kernels.
      integer :: staged_balance_ref_level = 0
         !! `RDB_REF_LEVEL_*` paired with `staged_balance_mode`.
      logical :: has_staged_topology = .false.
         !! True after a topology injection call; `staged_periodic_x/y`
         !! are only meaningful when this is true.
      logical :: staged_periodic_x = .false.
      logical :: staged_periodic_y = .false.
         !! Oceananigans-style "the grid owns periodicity": applied via
         !! `ocean_bc_state_set_topology` right after `configure_ocean_bc`,
         !! overriding whatever the input edge tags derived.
   end type ocean_engine_t

contains

   pure function ice_halo_levels(ice) result(nlev)
      !! The widest level count one sea-ice halo / fold message batches: `ncat*nk_ice` and `ncat + 1` under
      !! `scheme = "sis2"`; under `"cice"` the category state ring batches `ncat*nilyr` and `ncat*nslyr` levels.
      type(ocean_ice_config_t), intent(in) :: ice
      integer :: nlev

      nlev = max(ice%ncat*ice%nk_ice, ice%ncat + 1)
      if (trim(ice%scheme) == "cice") nlev = max(nlev, ice%ncat*ice%nilyr, ice%ncat*ice%nslyr)
   end function ice_halo_levels

   ! ================================================================
   ! Setup — driver_run_ocean's exact 21-stage sequence
   ! ================================================================

   ! allow(S901)
   subroutine engine_setup(engine, cfg, ierr, compute_rank, compute_size, mpi_rank, &
                           restart_file, t_restart, step_restart, validate_only)
      !! Host-side setup: decomposition -> grid -> god state -> IC seed
      !! -> restart (optional) -> the 21 `configure_ocean_*`-family
      !! stages -> ghost wraps -> halo init -> land mask -> wave
      !! drag/porous -> sea-ice IC. Does NOT map the state onto the
      !! device — call `engine_enter_data` next. Preserves
      !! `driver_run_ocean`'s exact stage order; see the per-stage
      !! comments below (carried over from the driver almost verbatim).
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      integer, intent(out), optional :: ierr
         !! Non-zero (`rdb_ocean_status` code) on a bad config/setup/IC
         !! failure when present; absent behaves as today — the
         !! offending `configure_ocean_*` stage (or this routine's own
         !! pre-flight checks) `error stop`s.
      integer, intent(in), optional :: compute_rank
         !! This rank's 0-based compute-rank index. Default 0
         !! (single-rank: the API/bench callers).
      integer, intent(in), optional :: compute_size
         !! Total compute-rank count. Default 1.
      integer, intent(in), optional :: mpi_rank
         !! Rank used for the restart filename convention
         !! (`output_rank_filename`). Default = `compute_rank` (the
         !! ocean path has no separate I/O-server rank).
      character(len=*), intent(in), optional :: restart_file
         !! Warm-restart source (file, or a run-directory — see
         !! `driver_run_ocean`'s `.nc`-suffix convention). Absent/blank
         !! => cold start (matches the API/bench callers today).
      real(wp), intent(out), optional :: t_restart
         !! Restored simulation time (0 on a cold start).
      integer, intent(out), optional :: step_restart
         !! Restored outer-step count (0 on a cold start).
      logical, intent(in), optional :: validate_only
         !! `rdb --validate-only`: run every configure stage (and so every
         !! configure-time refusal) but create no output — the diag
         !! selection is still parsed and checked, the per-rank NetCDF
         !! stream is not opened and its directory is not created.
         !! Default `.false.`.

      integer :: rank, csize, mrank, n_grp_levels
      integer :: xw_min
         !! Narrowest tile column (`decomp_split_min_width`): nx/px, or the smallest `[mpi] x_widths`.
      logical :: no_output
      character(len=:), allocatable :: restart_filename
      real(wp) :: t_restart_local
      integer :: step_restart_local
      logical :: did_restart
      integer :: n_ice_shelf
         !! Shelf-covered cells holding sea ice after a restart read (owned cells of this rank).
      integer(int64) :: n_ice_glob
         !! The same count over all ranks.
      logical :: bt_excluded
      character(len=:), allocatable :: bt_excl_reason
      integer :: bt_halo_req, bt_halo_res
      logical :: dist_fold
      integer :: ierr_dync

      rank = 0
      if (present(compute_rank)) rank = compute_rank
      csize = 1
      if (present(compute_size)) csize = compute_size
      mrank = rank
      if (present(mpi_rank)) mrank = mpi_rank
      no_output = .false.
      if (present(validate_only)) no_output = validate_only

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      t_restart_local = 0.0_wp
      step_restart_local = 0

      ! Without a barotropic step the run used to fall through to the unsplit
      ! stepper, whose sea level never moves.  Only an explicit 0 selects it now.
      if (cfg%ocean%bt%n_inner == BT_N_INNER_UNSET .and. .not. bt_split_derived(cfg%ocean%bt)) then
         call fail("[ocean.bt] sets no barotropic step. Add this line under [ocean.bt]: "// &
                   "auto_n_inner = true  (or set n_inner >= 1, or dtbt).", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if

      ! ---- pre-flight (was comm_env_abort in the driver; a library
      ! cannot abort its host process, so these are now fail()-based) ----
      if (cfg%dt_fixed <= 0.0_wp) then
         call fail("sim_type='ocean' requires dt_fixed > 0 (no adaptive CFL helper yet).", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      ! Process grid left unset (the `[mpi]` default px = py = 1) on more
      ! than one rank: choose it here, BEFORE the px*py check below (which
      ! used to reject it, leaving `decomp_init_from_config`'s own
      ! auto-factor unreachable on the ocean path).  A folded grid is split
      ! north-south by default (px = 1: the fold stays local, no fold
      ! exchange; plan `tripolar_fold_px_gt_1` decision 9 — an east-west
      ! split is supported but explicit, `[mpi] px > 1`, until its cost
      ! is measured at scale); any other grid gets the perimeter-minimising
      ! factorisation.
      if (csize > 1 .and. cfg%px == 1 .and. cfg%py == 1) then
         if (ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_TRIPOLAR_FOLD) then
            cfg%px = 1
            cfg%py = csize
         else
            call decomp_auto_factor(csize, cfg%nx, cfg%ny, cfg%px, cfg%py)
         end if
         if (rank == 0) call logger%info("Process grid auto: px x py = "// &
                                         to_string(cfg%px)//" x "//to_string(cfg%py)// &
                                         " ([mpi] px/py unset)")
      end if
      if (cfg%px*cfg%py /= csize) then
         call fail("Process grid px*py = "//to_string(cfg%px*cfg%py)// &
                   " does not match number of compute ranks = "//to_string(csize)// &
                   " (ocean path)"//repeat("; [output] use_io_server sets one rank of each node aside", &
                                           merge(1, 0, cfg%use_io_server)), ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      ! `[mpi] x_widths` against the FINAL px (validate_config saw the namelist px; an
      ! auto-factored px can differ).  Status, not the decomposition's `error stop`.
      if (decomp_x_widths_check(cfg%nx, cfg%px, cfg%x_widths) /= XW_OK) then
         call fail("[mpi] x_widths does not describe px = "//to_string(cfg%px)// &
                   " tile columns summing to nx = "//to_string(cfg%nx)// &
                   " (set px and py explicitly with x_widths).", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      xw_min = decomp_split_min_width(cfg%nx, cfg%px, cfg%x_widths)
      call engine_check_decomposed(engine, cfg, csize, xw_min, ierr)
      if (setup_failed(ierr)) return

      call decomp_init_from_config(engine%decomp, cfg, csize, rank)
      if (rank == 0 .and. csize > 1) call decomp_log_summary(engine%decomp, csize)

      ! Resolve the BT wide-halo march-in sentinel now that compute_size and
      ! the feature flags are both known (see rdb_config::resolve_bt_halo).
      bt_halo_req = cfg%ocean%bt%bt_halo
      call bt_halo_auto_exclusion(cfg, bt_excluded, bt_excl_reason)
      ! AUTO is resolved after `configure_ocean_bt_split` (below): the width
      ! depends on `n_inner`, which `auto_n_inner` derives there.  Nothing reads
      ! `bt_halo` in between.  An explicit value is final here.
      bt_halo_res = max(bt_halo_req, 0)
      cfg%ocean%bt%bt_halo = bt_halo_res
      ! `dtbt_reset_period >= 0` re-derives `n_inner` mid-run.  Across ranks that
      ! is exact (the domain minimum of dt_max is reduced with an order-independent
      ! min), but the new count does not resize the wide-halo BT clone, so the
      ! wide-halo march-in (`bt_halo > 0`) stays refused.  The init-only form
      ! (`dtbt_reset_period < 0`) is allowed everywhere.
      if (bt_dtbt_is_set(cfg%ocean%bt) .and. cfg%ocean%bt%dtbt_reset_period >= 0.0_wp .and. &
          bt_halo_res > 0) then
         call fail("[ocean.bt] dtbt_reset_period >= 0 is not supported with the "// &
                   "wide-halo barotropic march-in (bt_halo = "//to_string(bt_halo_res)// &
                   "): n_inner changes mid-run and does not resize the wide-halo BT "// &
                   "clone.  Use dtbt_reset_period < 0 (init-only), or bt_halo = 0.", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      ! An EXPLICIT width must fit inside the smallest tile too (the wide
      ! clone's ghost ring is filled from the tile's own interior); refuse it
      ! here with a status instead of the enable step's `error stop`.
      if (bt_halo_res > 0 .and. &
          cfg%nghost + bt_halo_res - mod(bt_halo_res, 2) > min(xw_min, cfg%ny/cfg%py)) then
         call fail("[ocean.bt] bt_halo = "//to_string(bt_halo_res)//" does not fit: "// &
                   "nghost + bt_halo = "//to_string(cfg%nghost + bt_halo_res - mod(bt_halo_res, 2))// &
                   " exceeds the smallest tile ("//to_string(min(xw_min, cfg%ny/cfg%py))// &
                   " cells).  Reduce bt_halo (or leave it on auto) or use fewer ranks.", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      ! Across the tripolar fold the wide band folds W + nghost rows of the
      ! north tile (Murray 1996 bipolar cap): the fold reads that many rows
      ! below the fold line, so the north tile must be taller than the band,
      ! and under an east-west split (`px > 1`, owner-routed fold) every tile
      ! must be wider than it.  The smallest tile is xw_min (nx/px on the even
      ! split, else the smallest `[mpi] x_widths` entry) by ny/py (the
      ! remainder goes to the first rows), so the check is rank-invariant.
      if (bt_halo_res > 0 .and. &
          ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_TRIPOLAR_FOLD) then
         if (cfg%nghost + bt_halo_res - mod(bt_halo_res, 2) + 1 > cfg%ny/cfg%py .or. &
             (cfg%px > 1 .and. &
              cfg%nghost + bt_halo_res - mod(bt_halo_res, 2) + 1 > xw_min)) then
            call fail("[ocean.bt] bt_halo = "//to_string(bt_halo_res)//" across the tripolar "// &
                      "north fold needs tiles of at least nghost + bt_halo + 1 = "// &
                      to_string(cfg%nghost + bt_halo_res - mod(bt_halo_res, 2) + 1)// &
                      " rows (and, with px > 1, columns); the smallest tile is "// &
                      to_string(xw_min)//" x "//to_string(cfg%ny/cfg%py)// &
                      merge(" (columns from [mpi] x_widths)", "                              ", &
                            any(cfg%x_widths > 0.0_wp))// &
                      ".  Reduce bt_halo or use fewer ranks.", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
      end if
      if (rank == 0 .and. bt_halo_res > 0 .and. csize > 1) then
         call logger%info("BT march-in ON (bt_halo = "//to_string(bt_halo_res)// &
                          "): verified bitwise equal to the one-rank bt_halo = 0 run on the "// &
                          "configurations tested (docs/CAPABILITIES_AND_LIMITATIONS.md, "// &
                          "bth*/bthx* cases); other accepted combinations are untested.")
      end if

      call engine%grid%init(engine%decomp%nx_local, engine%decomp%ny_local, &
                            cfg%nghost, cfg%dx, cfg%dy)
      engine%grid%i_offset_global = engine%decomp%i_start - 1
      engine%grid%j_offset_global = engine%decomp%j_start - 1
      engine%grid%nx_global = engine%decomp%nx_global
      engine%grid%ny_global = engine%decomp%ny_global
      call engine%state%init_from_config(cfg, engine%grid)
      engine%state%multilayer%mass_out_efp_on = cfg%ocean%diag%reproducing_sums

      ! Wire vcoord parameters BEFORE the seed runs — the seed calls
      ! `vcoord%build_zref_full(b)` at its tail, which reads
      ! `zstar_h_surf_target` etc.
      if (engine%state%use_multilayer) then
         engine%state%vcoord%coord_type = parse_ocean_vcoord_type(cfg%vcoord_type)
         engine%state%vcoord%remap_method = parse_remap_method(cfg%remap_method)
         engine%state%vcoord%zstar_h_surf_target = cfg%zstar_h_surf_target
         engine%state%vcoord%zstar_h_min = cfg%zstar_h_min
         ! `z_fixed` nominal layering (uniform or a stretched profile): the
         ! cavity z_fixed seed below lays `h_layer` from the target builder.
         call configure_ocean_z_fixed_profile(cfg, engine%state)
      end if

      ! Analytical IC from cfg scalars — or, when P2.5 geometry injection
      ! staged a bathymetry array (rdb_ocean_stage_bathymetry), that
      ! array overrides cfg%ocean%topo%topo_config entirely.
      !
      ! The seed makes the static geometry seam-consistent (periodic wrap +
      ! north fold) the moment it exists, so it needs the grid topology NOW
      ! — before `configure_ocean_bc` below derives it.  A staged topology
      ! overrides the tags axis-by-axis exactly as
      ! `ocean_bc_state_set_topology` will (an axis it marks periodic is
      ! periodic; one it does not keeps the input's edges).
      if (engine%has_staged_topology) then
         block
            logical :: per_x, per_y
            per_x = engine%staged_periodic_x .or. &
                    (ocean_bc_type_from_string(cfg%ocean%bc%west) == OBC_PERIODIC .and. &
                     ocean_bc_type_from_string(cfg%ocean%bc%east) == OBC_PERIODIC)
            per_y = engine%staged_periodic_y .or. &
                    (ocean_bc_type_from_string(cfg%ocean%bc%south) == OBC_PERIODIC .and. &
                     ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_PERIODIC)
            if (allocated(engine%staged_bathymetry)) then
               call ocean_state_seed_from_cfg(engine%state, engine%grid, cfg, ierr=ierr, &
                                              injected_b=engine%staged_bathymetry, &
                                              injected_b_convention=engine%staged_bathymetry_convention, &
                                              periodic_x=per_x, periodic_y=per_y)
            else
               call ocean_state_seed_from_cfg(engine%state, engine%grid, cfg, ierr=ierr, &
                                              periodic_x=per_x, periodic_y=per_y)
            end if
         end block
      else if (allocated(engine%staged_bathymetry)) then
         call ocean_state_seed_from_cfg(engine%state, engine%grid, cfg, ierr=ierr, &
                                        injected_b=engine%staged_bathymetry, &
                                        injected_b_convention=engine%staged_bathymetry_convention)
      else
         call ocean_state_seed_from_cfg(engine%state, engine%grid, cfg, ierr=ierr)
      end if
      if (setup_failed(ierr)) return

      ! Staged initial STATE (rdb_ocean_stage_h/u/v/tracer): lands after the
      ! built-in seed and BEFORE the sponge snapshot, so the snapshot, the
      ! land-face mask, the init-time seam exchange and enter_data all see the
      ! user's fields.  No-op (bit-identical) when nothing is staged.
      call engine_apply_staged_ic(engine, cfg, csize, ierr)
      if (setup_failed(ierr)) return

      ! Cold-start temperature perturbation (`perturb_temp_amp`, ensemble builder): after the
      ! built-in seed AND the staged state, so a staged T is perturbed rather than overwriting the
      ! perturbation; before the sponge snapshot and enter_data. No-op when the amplitude is 0.
      call ocean_state_seed_temp_perturbation(engine%state, engine%grid, cfg)

      ! PR-23 sponge: snapshot the reference state (target_source="ic")
      ! from the JUST-SEEDED initial condition, BEFORE any warm-restart
      ! read below (load-bearing ordering).
      call ocean_sponge_snapshot_reference(engine%state%sponge, engine%grid, engine%state%multilayer)

      ! Overlay tracer metadata + scalar IC values from cfg.
      call register_default_tracers( &
         engine%state%multilayer%tracers(engine%state%multilayer%idx_salinity), &
         engine%state%multilayer%tracers(engine%state%multilayer%idx_temperature), &
         cfg)

      ! Dynamic wetting/drying: MUST precede the restart read (persistent
      ! hysteresis mask must be allocated + registered before the restart
      ! registry walk). Default off => no-op, byte-identical.
      call configure_ocean_wetdry(cfg, engine%state, engine%grid, rank)
      call check_wetdry_open_edge_depth(cfg, engine, ierr)
      if (setup_failed(ierr)) return

      ! The surface-flux component set is allocated BEFORE the restart read:
      ! the registry walk only sees the components (`sf_heat_cavity`/
      ! `sf_salt_cavity`) and the carried assembly (`sf_Q_heat`/`sf_Q_salt`)
      ! once they exist -- allocated after the read they were written but
      ! never restored.
      ! `validate_config` refuses these too; engine_setup is reached without it (library and
      ! test callers), and a reserved value must never run as `none`.
      select case (parse_surface_freshwater(cfg%ocean%forcing%freshwater))
      case (SURF_FW_INVALID)
         call fail("[ocean.forcing] freshwater = '"//trim(adjustl(cfg%ocean%forcing%freshwater))// &
                   "' is not implemented (shipped: none, virtual, mass)", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      case (SURF_FW_VIRTUAL, SURF_FW_MASS)
         if (.not. cfg%ocean%forcing%enable_components) then
            call fail("[ocean.forcing] freshwater = '"//trim(adjustl(cfg%ocean%forcing%freshwater))// &
                      "' requires enable_components = true", &
                      ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
      case default
         continue
      end select
      if (parse_runoff_under_shelf(cfg%ocean%forcing%runoff_under_shelf) == ROF_SHELF_INVALID) then
         call fail("[ocean.forcing] runoff_under_shelf = '"// &
                   trim(adjustl(cfg%ocean%forcing%runoff_under_shelf))// &
                   "' is not implemented (shipped: conserve, mom6)", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      call engine%state%surface_flux%set_runoff_under_shelf( &
         parse_runoff_under_shelf(cfg%ocean%forcing%runoff_under_shelf))
      call engine%state%surface_flux%set_components(engine%grid, &
                                                    cfg%ocean%forcing%enable_components)
      ! `dt_therm_ratio > 1`: the thermodynamic step spends its surface flux over N*dt, so the
      ! per-step atmospheric components are averaged over the interval (allocated here, before the
      ! restart read, so the registry walk sees the accumulator).  Inert at ratio 1.
      call engine%state%surface_flux%set_interval_mean( &
         engine%grid, cfg%ocean%thermo%enable_thermodynamics .and. cfg%ocean%vmix%dt_therm_ratio > 1)
      ! Ice mass loading: allocates the carried `p_ice_load` BEFORE the restart read, so the
      ! registry walk sees it (inert, nothing allocated, unless `[ocean.psurf] ice_load`).
      call engine%state%surface_flux%set_ice_load(cfg%ocean%psurf%ice_load)
      call engine%state%surface_flux%set_atm_load(cfg%ocean%psurf%atm_load)
      engine%ice_load_balance_ic = cfg%ocean%psurf%ice_load_balance_ic
      engine%ice_load_min_column = cfg%ocean%psurf%ice_load_min_column
      ! `freshwater = "mass"` latched HERE as well (idempotent, re-latched after the constant
      ! seed below): the restart registry reads `fw_mass` to register the carried `fw_net` /
      ! `Q_salt_tracer` snapshot, and the registry is built before the seed runs.
      call engine%state%surface_flux%set_freshwater( &
         parse_surface_freshwater(cfg%ocean%forcing%freshwater), &
         cfg%ocean%forcing%fw_evap_cfl_limit)
      ! The restart registry makes the ice-ocean stress tags REQUIRED under the prescribed atmosphere
      ! under this scheme: latch the flag before the read (`bulk_forcing_configure` sets it again).
#ifndef RDB_NO_NETCDF
      engine%state%bulk_forcing%cice_wind = bulk_forcing_wants_cice_wind(cfg)
      engine%state%bulk_forcing%sis2_wind = bulk_forcing_wants_sis2_wind(cfg)
#endif

      ! Restart fix (compat row c069): the kappa-shear VERTEX corner carrier `kshear%kd_corner`
      ! must be allocated before the restart read, since `ocean_state_restart_read` registers only
      ! allocated fields. `init_vertex` would seed it cold, so a warm-restarted vertex run would
      ! perturb `bt_visc_rem_u/v`. `init_vertex` is idempotent, so the later call is a harmless
      ! duplicate. Inert unless `at_vertex` is on.
      if (cfg%ocean%kshear%enable .and. cfg%ocean%kshear%at_vertex) then
         call engine%state%kshear%init_vertex(engine%grid, engine%state%multilayer%nz_ml)
      end if
      ! Same for the law-of-the-wall BBL diffusivity `vdiff%bbl_mix%kd_int`: it refreshes once per
      ! thermo interval and is merged into `kt` every stage, so it is carried state. Its configure
      ! (`configure_ocean_bbl_mixing`) runs after this read, so unless the slot is allocated here
      ! the read skips `kd_int` and a warm restart starts with a zero BBL diffusivity. Configure
      ! keeps a slot that is already allocated.
      if (cfg%ocean%bbl_mixing%enable .and. engine%state%use_multilayer) then
         call engine%state%vdiff%bbl_mix%init(size(engine%state%multilayer%h_layer, 1), &
                                              size(engine%state%multilayer%h_layer, 2), &
                                              size(engine%state%multilayer%h_layer, 3))
      end if

      ! Warm restart (optional — absent/blank restart_file => cold start,
      ! matching the API/bench callers today). NetCDF-only: filename
      ! resolution needs `output_rank_filename`.
      did_restart = .false.
      if (present(restart_file)) then
         if (len_trim(restart_file) > 0) then
            did_restart = .true.
            engine%warm_restart = .true.
#ifndef RDB_NO_NETCDF
            call resolve_restart_file(trim(restart_file), mrank, restart_filename, ierr)
            if (setup_failed(ierr)) return
            call ocean_state_restart_read(engine%state, engine%grid, engine%decomp, &
                                          trim(restart_filename), t_restart_local, &
                                          step_restart_local, ierr=ierr)
            if (setup_failed(ierr)) return
            if (rank == 0) then
               call logger%info("Ocean warm restart from "//trim(restart_filename)// &
                                " at t = "//to_string(t_restart_local)//" s (step "// &
                                to_string(step_restart_local)//")")
            end if
#else
            call fail("engine_setup: restart_file was given but this build has no "// &
                      "NetCDF support (RDB_ENABLE_NETCDF=OFF)", ierr, OCEAN_STATUS_ERR_SETUP)
            return
#endif
         end if
      end if
      if (present(t_restart)) t_restart = t_restart_local
      if (present(step_restart)) step_restart = step_restart_local

      ! Diag-manager: optional z-levels, default variable set, per-rank
      ! NetCDF stream. NetCDF-only (moved from driver_run_ocean's private
      ! helper of the same name).
      ! Under validate_only the stream is never opened, so teardown must
      ! not try to close it.
      engine%diag_enabled = cfg%ocean%diag%enabled .and. .not. no_output
      ! The atm provider is configured later (it needs the metrics), but the
      ! diag registry gates the `atm_*` diagnostics on `atm%enable`: pre-set it
      ! from the input so they register (`atm_state_configure` re-derives it).
#ifndef RDB_NO_NETCDF
      engine%state%atm%enable = cfg%ocean%atm_forcing%enable
#endif
      if (did_restart) then
         call engine_configure_diag(cfg, engine%state, mrank, engine%decomp, ierr=ierr, &
                                    open_stream_file=.not. no_output, resume_step=step_restart_local)
      else
         call engine_configure_diag(cfg, engine%state, mrank, engine%decomp, ierr=ierr, &
                                    open_stream_file=.not. no_output)
      end if
      if (setup_failed(ierr)) return

      ! Surface heat/salt/p_surf/sw-penetration/restore seeding — 2D
      ! fields device-mapped by ocean_state_enter_data; re-seeded on
      ! resume (configure-time static, not in the restart registry) --
      ! except the ASSEMBLED Q_heat/Q_salt under the component set, which
      ! are carried state (`ocean_state_build_restart_registry`): when the
      ! checkpoint holds an assembly, the seed below must not replace it.
      call engine_seed_surface_flux(engine, cfg, rank, did_restart)

      ! Geothermal bottom heat flux (held on the engine, not a state slot;
      ! the split-driver's `geo` arg is optional).
      call engine%geo%init(engine%grid)
      engine%geo%enable = cfg%ocean%geothermal%enable
      engine%geo%q_geo_const = cfg%ocean%geothermal%q_geo
      ! P2.5 geometry injection: in-memory supergrid arrays
      ! (rdb_ocean_stage_metrics) bypass the cfg%ocean%grid%grid_config
      ! dispatch entirely — metrics_assemble_from_supergrid_arrays is the
      ! same battle-tested index-sum path metrics_fill_from_supergrid /
      ! the tripolar generator use, just fed in-memory arrays instead of a
      ! mosaic file.
      if (allocated(engine%staged_metrics_x)) then
         if (size(engine%staged_metrics_x, 1) /= 2*engine%grid%nx_phys + 1 .or. &
             size(engine%staged_metrics_x, 2) /= 2*engine%grid%ny_phys + 1) then
            call fail("engine_setup: staged metrics x/y shape mismatch — expected "// &
                      "(2*nx_phys+1, 2*ny_phys+1) = ("//to_string(2*engine%grid%nx_phys + 1)// &
                      ","//to_string(2*engine%grid%ny_phys + 1)//")", ierr, OCEAN_STATUS_ERR_BAD_SHAPE)
            return
         end if
         ! Same ghost-metric topology as the NetCDF mosaic reader: seam
         ! faces across a periodic seam, then the periodic / fold ghost
         ! images (`metrics_fold_periodic_ghosts`).  Periodicity is the
         ! staged topology's or the tags', as for the seed above; the fold
         ! is the north tag's.  No grid rotation is staged (`angle_dx` = 0).
         ! Injected supergrid arrays describe the WHOLE grid (the shape
         ! check above is against the tile), so they are single-rank.
         if (csize > 1) then
            call fail("engine_setup: injected (staged) supergrid metrics are "// &
                      "single-rank — they describe the whole grid, not a tile.", &
                      ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
         block
            logical :: per_x, fold
            per_x = (ocean_bc_type_from_string(cfg%ocean%bc%west) == OBC_PERIODIC .and. &
                     ocean_bc_type_from_string(cfg%ocean%bc%east) == OBC_PERIODIC)
            if (engine%has_staged_topology) per_x = per_x .or. engine%staged_periodic_x
            fold = ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_TRIPOLAR_FOLD
            call metrics_assemble_from_supergrid_arrays(engine%state%metrics, engine%grid, &
                                                        engine%staged_metrics_x, engine%staged_metrics_y, &
                                                        engine%staged_metrics_dx, engine%staged_metrics_dy, &
                                                        engine%staged_metrics_area, periodic_x=per_x)
            if (per_x .or. fold) then
               call metrics_fold_periodic_ghosts(engine%state%metrics, engine%grid, &
                                                 periodic_x=per_x, north_fold=fold)
            end if
         end block
         call metrics_finalize(engine%state%metrics)
         if (present(ierr)) ierr = OCEAN_STATUS_OK
      else
         call configure_ocean_metrics(cfg, engine%state, engine%grid, ierr=ierr)
         if (setup_failed(ierr)) return
      end if

      ! Equilibrium body-force tide (C1): needs the filled geolatT/geolonT
      ! from configure_ocean_metrics.
      call configure_ocean_tides(cfg, engine%state, engine%grid, rank, ierr=ierr)
      if (setup_failed(ierr)) return

      ! Atmospheric surface-pressure loading / inverse barometer (PR-17).
      call configure_ocean_p_surf(cfg, engine%state, engine%grid, rank)

      call configure_ocean_forcing(cfg, engine%state, engine%grid, rank, decomp=engine%decomp)

      ! File-backed surface forcing (PR-15): must run after set_components
      ! (heat/salt destination) and after configure_ocean_forcing (whose
      ! formula wind it overrides), before enter_data (registration
      ! allocates the reader's bracket buffers). NetCDF-only.
#ifndef RDB_NO_NETCDF
      call ocean_data_forcing_configure(cfg%ocean%dataovr, engine%state%data_input, engine%grid, &
                                        engine%state%surface_stress, engine%state%surface_flux, &
                                        engine%state%bc, engine%state%data_forcing, ierr=ierr)
      if (setup_failed(ierr)) return
      call ocean_data_forcing_register_sss(cfg%ocean%restore, engine%state%data_input, &
                                           engine%grid, engine%state%surface_flux, &
                                           engine%state%data_forcing, ierr=ierr)
      if (setup_failed(ierr)) return

      ! Chlorophyll-dependent N-band shortwave (Manizza et al. 2005):
      ! registers the chl climatology + seeds the band state on
      ! `surface_flux`.  After `set_sw_penetration`, before enter_data.
      ! No-op unless `[ocean.thermo] sw_scheme = "manizza05"`.
      call sw_chl_configure(cfg%ocean%thermo, engine%state%data_input, engine%grid, &
                            engine%state%surface_flux, engine%state%sw_chl, ierr=ierr)
      if (setup_failed(ierr)) return

      ! JRA55-do-style prescribed atmospheric state (OM3 C2c-2a): registers
      ! the nine-field reader + builds the regrid weights, before
      ! enter_data (registration allocates the reader's bracket buffers;
      ! weight-building allocates this slot's own arrays). No-op when
      ! `[ocean.atm_forcing] enable = false` (the default). NetCDF-only.
      call atm_state_configure(cfg, engine%state%data_input, engine%grid, engine%state%metrics, &
                               engine%state%atm, ierr=ierr)
      if (setup_failed(ierr)) return

      ! Ocean consumer of the atm provider above (OM3 C2c-3a): persistent
      ! stress scratch + open-water fraction. No-op when
      ! `[ocean.bulk_flux] enable = false` (the default).
      call bulk_forcing_configure(cfg, engine%grid, engine%state%surface_flux, &
                                  engine%state%bulk_forcing)
      ! WOMBAT-lite atmospheric CO2 series (host read + run-span check); no-op without `co2_file`.
      call wombatlite_co2_configure(cfg, engine%state%wombatlite, ierr=ierr)
      if (setup_failed(ierr)) return
      ! WOMBAT-lite dust iron: registers the dust-flux file in the reader (before enter_data); no-op without `dust_file`.
      call wombatlite_dust_configure(cfg, engine%state%data_input, engine%grid, engine%state%wombatlite, ierr=ierr)
      if (setup_failed(ierr)) return
      ! Landfast ice: the iceberg field or the observed map (before enter_data); no-op unless `[ocean.ice_fast] enable`.
      call ice_fast_input_configure(cfg, engine%state%data_input, engine%grid, engine%state%icec%fast, ierr=ierr)
      if (setup_failed(ierr)) return
      ! Sea ice beyond the open edges (before enter_data); no-op without an edge of mode "file" in `[ocean.ice_obc]`.
      call ice_obc_input_configure(cfg, engine%state%data_input, engine%grid, engine%state%icec%obc, ierr=ierr)
      if (setup_failed(ierr)) return
#else
      if (engine%state%icec%obc%any_file) then
         call fail("engine_setup: [ocean.ice_obc] an edge reads a file but this build has no NetCDF support "// &
                   "(RDB_ENABLE_NETCDF=OFF)", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      if (cfg%ocean%ice_fast%enable) then
         call fail("engine_setup: [ocean.ice_fast] enable = true reads a file but this build has no NetCDF "// &
                   "support (RDB_ENABLE_NETCDF=OFF)", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      if (len_trim(cfg%ocean%wombatlite%co2_file) > 0) then
         call fail("engine_setup: [ocean.wombatlite] co2_file is set but this build has no NetCDF support "// &
                   "(RDB_ENABLE_NETCDF=OFF)", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      if (len_trim(cfg%ocean%wombatlite%dust_file) > 0) then
         call fail("engine_setup: [ocean.wombatlite] dust_file is set but this build has no NetCDF support "// &
                   "(RDB_ENABLE_NETCDF=OFF)", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      if (cfg%ocean%dataovr%enable) then
         call fail("engine_setup: [ocean.dataovr] enable = true but this build has no "// &
                   "NetCDF support (RDB_ENABLE_NETCDF=OFF)", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
#endif

      call configure_ocean_drag(cfg, engine%state, rank, ierr=ierr)
      if (setup_failed(ierr)) return
      call configure_ocean_hdiff(cfg, engine%state, rank)
      call configure_ocean_vmix(cfg, engine%state, rank, ierr=ierr)
      if (setup_failed(ierr)) return
      call configure_ocean_tracers(cfg, engine%state)
      call configure_ocean_lateral(cfg, engine%state, engine%grid, rank, ierr=ierr)
      if (setup_failed(ierr)) return

      ! Sea-ice PR 5: EVP params + the atmospheric-stress snapshot ice
      ! feels (D7). MANDATED ORDER: the tau_a snapshot must read the
      ! pristine wind BEFORE the resume apply overwrites
      ! surface_stress%tau_x/y with the restart-carried blend.
      if (engine%state%ice%enable .and. (engine%state%ice%dynamics .or. engine%state%ice%cice%is_init)) then
         engine%evp_params = ice_evp_params_from_config(cfg%ocean%ice%p0, cfg%ocean%ice%c0, &
                                                        cfg%ocean%ice%ec, cfg%ocean%ice%cdw, &
                                                        cfg%ocean%ice%rho_ocean, &
                                                        cfg%ocean%ice%del_sh_min_scale, &
                                                        cfg%ocean%ice%tdamp, cfg%ocean%ice%evp_sub_steps, &
                                                        cfg%ocean%ice%a_face_stress, &
                                                        cfg%ocean%ice%cfl_trunc, &
                                                        cfg%ocean%ice%cfl_trunc_dyn_its, &
                                                        cfg%ocean%ice%project_ci)
         engine%state%ice%tau_a_x = engine%state%surface_stress%tau_x
         engine%state%ice%tau_a_y = engine%state%surface_stress%tau_y
         call ice_ocean_stress_resume_apply(engine%state%surface_stress, engine%state%ice)
      end if

      call configure_ocean_pgf(cfg, engine%state, rank, ierr=ierr)
      if (setup_failed(ierr)) return

      ! The single configured ρ₀ (`[ocean.ic] rho_0` -> `eos%rho0`) out to
      ! the slots that keep their own copy: surface heat/salt flux, wind
      ! stress, KPP-vmix and the engine-held geothermal slot.  Runs after
      ! every slot-specific configure (nothing downstream re-derives a
      ! reference density) and well before `ocean_state_enter_data`, which is
      ! what makes the on-device `vmix%rho0` reads correct without an
      ! explicit `!$acc update device` — see the routine's docstring.
      call configure_ocean_reference_density(engine%state, geo=engine%geo)

      call configure_ocean_bt(cfg, engine%state, engine%grid, rank)

      call configure_ocean_bt_split(cfg, engine%state, engine%grid, rank)   ! may auto-set n_inner
      if (bt_halo_req == BT_HALO_AUTO_SENTINEL) then
         ! AUTO: now that `n_inner` is final.  Rank-uniform (every input is).
         bt_halo_res = resolve_bt_halo(bt_halo_req, csize, bt_excluded, cfg%nghost, &
                                       min(xw_min, cfg%ny/cfg%py), cfg%ocean%bt%n_inner, &
                                       ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_TRIPOLAR_FOLD)
         cfg%ocean%bt%bt_halo = bt_halo_res
         if (rank == 0) then
            if (csize <= 1) then
               call logger%verbose("BT march-in: bt_halo auto -> 0 (one rank)")
            else if (bt_excluded) then
               call logger%verbose("BT march-in: bt_halo auto -> 0 ("//trim(bt_excl_reason)// &
                                   ": no bitwise-proven wide-halo case)")
            else if (bt_halo_res == 0) then
               call logger%verbose("BT march-in: bt_halo auto -> 0 (n_inner = "// &
                                   to_string(cfg%ocean%bt%n_inner)//" or the "// &
                                   to_string(min(xw_min, cfg%ny/cfg%py))// &
                                   "-cell tile is too small for a wide halo)")
            else
               call logger%verbose("BT march-in: bt_halo auto -> "//to_string(bt_halo_res))
            end if
         end if
      end if
      ! BC config: edge tags + tidal constituents + tracer inflow values.
      call configure_ocean_bc(cfg, engine%state, rank, ierr=ierr)
      if (setup_failed(ierr)) return
      ! Physical-domain-edge flags: at px*py=1 all four are .true.
      call ocean_bc_state_set_edges(engine%state%bc, engine%decomp%has_west, &
                                    engine%decomp%has_east, engine%decomp%has_south, &
                                    engine%decomp%has_north)
      ! P2.5 geometry injection: Oceananigans-style "the grid owns
      ! periodicity" (rdb_ocean_stage_topology) — overrides whatever
      ! configure_ocean_bc just derived from the input edge tags. Must
      ! run BEFORE the periodic ghost wrap / ocean_halo_init /
      ! configure_ocean_land_mask below, all of which read periodic_x/y.
      if (engine%has_staged_topology) then
         call ocean_bc_state_set_topology(engine%state%bc, engine%staged_periodic_x, &
                                          engine%staged_periodic_y, ierr=ierr)
         if (setup_failed(ierr)) return
      end if
#ifndef RDB_NO_NETCDF
      ! The larger model's ocean at the open edges: needs the edges, before enter_data; no-op without a file.
      call ocean_obc_input_configure(cfg, engine%state%data_input, engine%grid, engine%state%multilayer, &
                                     engine%state%bc, engine%state%obc, t_restart_local, ierr=ierr)
      if (setup_failed(ierr)) return
#else
      if (len_trim(cfg%ocean%obc_data%west_file) + len_trim(cfg%ocean%obc_data%east_file) + &
          len_trim(cfg%ocean%obc_data%south_file) + len_trim(cfg%ocean%obc_data%north_file) > 0) then
         call fail("engine_setup: [ocean.obc_data] an edge reads a file but this build has no NetCDF support "// &
                   "(RDB_ENABLE_NETCDF=OFF)", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
#endif
      ! PR-23 sponge: build the per-cell idamp maps from the just-configured
      ! edge tags. Must run AFTER configure_ocean_bc, BEFORE enter_data.
      call configure_ocean_sponge(cfg, engine%state, engine%grid, rank)
      ! Seed the boundary data source from the same config so the per-step
      ! update is idempotent with configure_ocean_bc.
      engine%bc_source%u_west = cfg%ocean%bc%west_clamped_u
      engine%bc_source%u_east = cfg%ocean%bc%east_clamped_u
      engine%bc_source%v_south = cfg%ocean%bc%south_clamped_v
      engine%bc_source%v_north = cfg%ocean%bc%north_clamped_v
      engine%bc_source%eta_west = cfg%ocean%bc%west_clamped_eta
      engine%bc_source%eta_east = cfg%ocean%bc%east_clamped_eta
      engine%bc_source%eta_south = cfg%ocean%bc%south_clamped_eta
      engine%bc_source%eta_north = cfg%ocean%bc%north_clamped_eta

      ! Init-time periodic ghost wrap: after topo+IC are seeded and BC
      ! tags are configured, wrap bathymetry + multilayer state ghost
      ! cells so all kernels see correct periodic seam values on the
      ! first step. Run on the HOST here (before enter_data).
      !
      ! Distributed fold (`px > 1`, this rank folds the north edge): the
      ! folds below need the routing plan, which `ocean_fold_exchange_init`
      ! builds further down, so on that path they are SKIPPED here and run
      ! after the host halo pass instead (same fields, same cold-start-only
      ! rule for the prognostics).  `px = 1` is untouched.
      dist_fold = engine%state%bc%north_fold .and. engine%decomp%px > 1
      call engine_wrap_ghosts(engine, cfg, did_restart, dist_fold)

      ! Initialise the ocean halo module. Must run BEFORE any ocean_halo_*
      ! call, with the BC periodicity flags already set.
      call ocean_halo_init(engine%decomp, engine%grid%nghost, &
                           engine%state%bc%periodic_x, engine%state%bc%periodic_y, ierr=ierr)
      if (setup_failed(ierr)) return
      ! The sea-ice category exchanges batch `ncat*nk_ice` (and
      ! `ncat+1`) levels per message: reserve for the widest so the
      ! buffers never regrow mid-run (a device reallocation breaks UCX IPC
      ! handle reuse).
      ! `scheme = "cice"` batches `ncat*nilyr` / `ncat*nslyr` levels (`ice_halo_category_state`), not `nk_ice`.
      ! The batched centre exchange (`ocean_halo_exchange_centre_tracers`: h + every tracer, one
      ! message per neighbour) packs `nz*(ntracers+1)` levels: reserve that too.
      n_grp_levels = cfg%nz_layers
      if (allocated(engine%state%multilayer%tracers)) then
         n_grp_levels = cfg%nz_layers*(size(engine%state%multilayer%tracers) + 1)
      end if
      call ocean_halo_reserve(max(n_grp_levels, &
                                  merge(max(cfg%nz_layers, ice_halo_levels(cfg%ocean%ice)), cfg%nz_layers, &
                                        cfg%ocean%ice%enable)), &
                              merge(engine%grid%nghost + cfg%ocean%bt%bt_halo, 0, &
                                    cfg%ocean%bt%bt_halo > 0), ierr=ierr)
      if (setup_failed(ierr)) return
      ! Distributed tripolar fold (px > 1): routing plan + buffers, built
      ! from the same decomposition.  Inactive (no plan, no buffers) unless
      ! this rank folds the north edge of an east-west split, so a no-op on
      ! every px = 1 run.  Reserve the largest group: the `ml_state` one
      ! (h, u, v and every tracer, at most ng+1 rows each) or, with sea ice,
      ! the widest ice group (one category field of `ncat*nk_ice` /
      ! `ncat+1` levels, `ng` rows; the EVP stress group is `3*ng+1`).
      call ocean_fold_exchange_init(engine%decomp, engine%grid%nghost, &
                                    engine%state%bc%north_fold, ierr=ierr, &
                                    nghost_wide=engine%grid%nghost + cfg%ocean%bt%bt_halo - &
                                    mod(cfg%ocean%bt%bt_halo, 2))
      if (setup_failed(ierr)) return
      block
         integer :: ntr, nslab
         ntr = 0
         if (allocated(engine%state%multilayer%tracers)) ntr = size(engine%state%multilayer%tracers)
         nslab = (engine%grid%nghost + 1)*cfg%nz_layers*(3 + ntr)
         if (cfg%ocean%ice%enable) then
            nslab = max(nslab, &
                        engine%grid%nghost*ice_halo_levels(cfg%ocean%ice), &
                        3*engine%grid%nghost + 1)
         end if
         call ocean_fold_exchange_reserve(nslab)
         ! The wide-halo march-in folds eta + ubt (T and u, `ngw` rows each)
         ! and then vbt (`ngw + 1` rows) on the wide plan, one group each.
         if (cfg%ocean%bt%bt_halo > 0) then
            call ocean_fold_exchange_reserve(2*(engine%grid%nghost + cfg%ocean%bt%bt_halo + 1), &
                                             FOLD_CTX_WIDE)
         end if
      end block

      ! Host-side seam ghost fill (D0 init-halo, O2): single-rank
      ! non-periodic ⇒ no-op, periodic ⇒ local wrap.
      call ocean_halo_centre(engine%state%barotropic%b, device_resident=.false.)
      if (engine%state%metrics%use_cavity) then
         call ocean_halo_centre(engine%state%metrics%z_draft, device_resident=.false.)
         call ocean_halo_centre(engine%state%metrics%cover_frac, device_resident=.false.)
      end if
      ! Prognostic halo: cold start only, for the reason given at the wrap
      ! above -- a checkpoint already carries the writer's halo columns.
      if (.not. did_restart) then
         call ocean_halo_exchange_ml_state(engine%state%multilayer, device_resident=.false.)
      end if
      if (cfg%ocean%bt%n_inner >= 1) then
         call ocean_halo_centre(engine%state%dyn%bt_work%bt_H_ref, device_resident=.false.)
      end if
      ! Tidal-mixing fields read from a file: the reader extends its edge cells into the ghosts, also
      ! across a periodic edge and the fold, and `c_e` was folded with the depth before its own wrap.
      ! The first owned face averages the ghost `kv` these feed.
      if (engine%state%vmix_tidal%enable .and. engine%state%vmix_tidal%use_fields) then
         call ocean_halo_exchange_centre_field(engine%state%vmix_tidal%tideamp, engine%grid, &
                                               engine%state%bc, device_resident=.false.)
         call ocean_halo_exchange_centre_field(engine%state%vmix_tidal%h2, engine%grid, &
                                               engine%state%bc, device_resident=.false.)
         call ocean_halo_exchange_centre_field(engine%state%vmix_tidal%c_e, engine%grid, &
                                               engine%state%bc, device_resident=.false.)
      end if
      ! Chapman phase-speed scale: global south-west corner `bt_H_ref` and
      ! `idx_cu`, latched once (static data; collective, all ranks call it).
      if (cfg%ocean%bt%n_inner >= 1) then
         call chapman_setup_corner(engine%grid, engine%state%dyn%bt_work%bt_H_ref, &
                                   engine%state%metrics%idxCu, engine%state%bc)
      end if
      ! Dynamic wet/dry cold start: `wd_wet_dyn` is seeded before the bathymetry halo fill, so its
      ! seam ghosts must be re-exchanged to hold an image of the owner's values. The formula setters
      ! and windowed reader already seed them, so no shipped case changes; this repairs a ghost the
      ! reader extrapolates (a global periodic edge). An ordering guarantee; no case proves it. Host
      ! data (`device_resident=.false.`), collective on the rank-uniform switch. A warm restart
      ! already carries the checkpointed ghosts.
      if (cfg%ocean%wetdry%enable .and. .not. did_restart) then
         call ocean_halo_centre(engine%state%dyn%bt_work%wd_wet_dyn, device_resident=.false.)
      end if

      ! px > 1 tripolar: refresh the static Coriolis corner array's x ghosts from their owners
      ! before the fold. `gfortran -O3` vectorises the analytic generator, so remainder lanes differ
      ! by an ulp depending on the tile width; the corner array is face-type in x, so the face-x
      ! exchange is the right primitive. Collective over every rank, host mode.
      if (engine%decomp%px > 1 .and. &
          ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_TRIPOLAR_FOLD) then
         block
            real(wp), allocatable :: f_rows(:, :)
            f_rows = engine%state%coriolis_adv%f_corner(:, 1:engine%grid%ny_total)
            call ocean_halo_face_x(f_rows, device_resident=.false.)
            engine%state%coriolis_adv%f_corner(:, 1:engine%grid%ny_total) = f_rows
         end block
      end if

      ! The deferred init-time folds of the distributed (`px > 1`) path —
      ! exchange → periodic wrap → fold, as at every step-time seam site;
      ! host mode, before the device map.  Collective over the north rank
      ! row (every rank of it has `dist_fold` set).  The fold is
      ! owner-routed, so it reads only owned points and writes every column
      ! of the north ghost rows: its place after the halo cannot change a
      ! bit.  Prognostics on a cold start only (a checkpoint carries the
      ! writer's ghosts, see the wrap above); static geometry either way.
      if (dist_fold) then
         call ocean_fold_wrap_eta_2d(engine%grid, engine%state%bc, engine%state%barotropic%b, &
                                     device_resident=.false.)
         if (.not. did_restart) then
            call ocean_fold_wrap_state(engine%grid, engine%state%bc, engine%state%multilayer, &
                                       device_resident=.false.)
         end if
         if (engine%state%metrics%use_cavity) then
            call ocean_fold_wrap_eta_2d(engine%grid, engine%state%bc, &
                                        engine%state%metrics%z_draft, device_resident=.false.)
            call ocean_fold_wrap_eta_2d(engine%grid, engine%state%bc, &
                                        engine%state%metrics%cover_frac, device_resident=.false.)
         end if
         if (cfg%ocean%bt%n_inner >= 1) then
            call ocean_fold_wrap_eta_2d(engine%grid, engine%state%bc, &
                                        engine%state%dyn%bt_work%bt_H_ref, device_resident=.false.)
         end if
         ! The static corner Coriolis array (plan site S3): on px = 1
         ! `fill_f_corner_seam_ghosts` (configure_ocean_forcing) folds it —
         ! including the fold-line row projection, which is what makes the
         ! two copies of a fold-line vertex carry the same f bitwise even for
         ! planetary f.  It returns early on px > 1 (its x ghosts come from
         ! the generator's global geography), so the fold — a scalar COPY,
         ! planetary or beta-plane alike — is done here, now that the plan
         ! exists.  Nothing reads f_corner's north ghosts or fold row before
         ! this point (the BT CFL and the stability audit do not use it).
         call ocean_fold_north_corner(engine%state%coriolis_adv%f_corner, &
                                      engine%grid%nx_total + 1, engine%grid%ny_total + 1, &
                                      engine%grid%nx_phys, engine%grid%ny_phys, &
                                      engine%grid%nghost, .false., device_resident=.false.)
      end if

      ! The PGF keeps its OWN copy of the bathymetry (FV-MOM6 and gprime
      ! place the bottom interface from it at every face).  Take it HERE,
      ! from the wrapped + halo-exchanged `b`, not in `configure_ocean_pgf`:
      ! a copy taken before this point froze whatever the seam ghosts held
      ! then — constant-extrapolated edge columns for a file/staged
      ! bathymetry, which on a periodic edge is the B2 seam jet.  Before
      ! `enter_data` (the device copy is taken from the host values).
      call engine%state%pressure_force%set_bathymetry(engine%state%barotropic%b)
      ! The isopycnal-slopes slot keeps its own copy too: it is the bed
      ! datum of the geopotential interface heights whose across-face
      ! difference is the interface-tilt term, and a seam face reads the
      ! GHOST column — so it is taken from the same wrapped + halo-
      ! exchanged `b`, for the same reason.  No-op when the slot is off.
      call engine%state%slopes%set_bathymetry(engine%state%barotropic%b)
      ! Same for the ZSTAR_FULL per-column reference table the seed built
      ! from `b`: rebuilt from the halo-exchanged field so a DECOMPOSED
      ! axis's seam ghost columns are right too (a pure function of `b` —
      ! identical wherever the seed already saw the right ghosts).
      call engine%state%vcoord%build_zref_full(engine%state%barotropic%b)

      ! Static land masking: derive the C-grid face/corner masks from the
      ! seeded wet_mask + zero the 6 face metrics at land faces.
      call configure_ocean_land_mask(cfg, engine%state, engine%grid, rank, &
                                     warm_restart=did_restart)

      ! SIS2 ice beside an ice-shelf cavity: its static mask, from the final `wet_T` and the draft's
      ! cover.  Before the ice IC and `enter_data`; allocated only for that pair.
      if (allocated(engine%state%ice%ice_mask)) then
         call ice_open_mask_fill(engine%state%metrics, engine%state%ice%ice_mask)
      end if

      ! D9.2: the C-grid metric set of the CICE EVP slot needs the FINAL
      ! metrics (land mask applied) and the edge flags, and must exist before
      ! `enter_data` maps it.  No-op unless `dyn_scheme = "cice_c"`.
      if (engine%state%ice%dync%is_init) then
         call ice_dyn_c_metrics_build(engine%grid, engine%state%metrics, engine%state%bc, &
                                      engine%state%ice, engine%state%ice_cgrid, ierr_dync)
         if (ierr_dync /= 0) then
            call fail("[ocean.ice_dyn] dyn_scheme = 'cice_c': the C-grid ice metrics could not "// &
                      "be built (nghost >= 3 is required)", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
      end if
#ifndef RDB_NO_NETCDF
      if (engine%state%bulk_forcing%cice_wind .and. .not. (engine%state%ice%dync%is_init .and. &
                                                           engine%state%icec%is_init)) then
         call fail("[ocean.ice] scheme = 'cice' with the prescribed atmosphere needs the C-grid ice "// &
                   "dynamics and the CICE run slots (the unweighted wind stress is blended there)", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
#endif
      ! CICE-port run slots: the wet mask (the C-grid metrics' pinned T mask) and the grid
      ! rotation, host values the device map then copies.
      if (engine%state%icec%is_init) then
         call engine%state%icec%finalize(engine%state%ice_cgrid%hm, engine%state%metrics%angle_dx, &
                                         engine%state%ice_cgrid%tarea)
         ! Bind the transport's decomposition seam NOW (collective, identical on every rank): it reserves the
         ! fold-pairing group `(ng+1)*nbatch*(1+ntrace)`, the largest group of the CICE-port step, so no fold buffer
         ! grows mid-run (the engine's reserve above cannot know the category batch).  The hook finds it bound.
         call ice_transport_seam_bind(engine%state%icec%tws%seam, engine%grid, engine%state%bc, &
                                      engine%state%icec%tws%fw%nbatch, engine%state%icec%tws%ntrace)
      end if

      ! Configure-time stability audit (viscous CFL, kappa_h diffusive number, Munk-layer
      ! resolution, ah_max-clamps-nu_h). MUST run after configure_ocean_metrics and
      ! configure_ocean_land_mask (it needs the real per-cell metrics) and before enter_data. The
      ! terrain-following check uses `bt_H_ref`, the column the vertical coordinate divides, not the
      ! bathymetry: under an ice shelf that is `b - z_draft`. It exists only once the barotropic
      ! datum is built.
      if (cfg%ocean%bt%n_inner >= 1) then
         call ocean_stability_audit(cfg, engine%state%metrics, engine%grid, rank, &
                                    ierr=ierr, &
                                    column=engine%state%dyn%bt_work%bt_H_ref)
      else
         call ocean_stability_audit(cfg, engine%state%metrics, engine%grid, rank, ierr=ierr)
      end if
      if (setup_failed(ierr)) return

      ! Barotropic linear wave drag: host-side r_H map + h->face average.
      ! AFTER bathymetry + land masking, BEFORE enter_data.
      call configure_ocean_wave_drag(cfg, engine%state, engine%grid, rank, ierr=ierr)
      if (setup_failed(ierr)) return

      ! Porous barriers: grow + fill the static along-face subgrid
      ! statistics. Same ordering constraints as wave drag.
      call configure_ocean_porous(cfg, engine%state, engine%grid, rank, ierr=ierr)
      if (setup_failed(ierr)) return

      ! Ice-shelf cavity: build the static isostatic load from the draft
      ! the IC seed already laid down, and assert the counted-once datum
      ! invariant. AFTER configure_ocean_pgf (it needs the PGF reference
      ! density) and configure_ocean_bt_split (it checks that latch),
      ! BEFORE enter_data.
      call configure_ocean_cavity(cfg, engine%state, engine%grid, rank, ierr=ierr)
      if (setup_failed(ierr)) return

      ! Ice-shelf basal melt (P2b): copy the thermodynamic knobs onto the
      ! melt slot, resolve the gamma_s sentinel, build the per-column
      ! Coriolis array the hj99 law needs, and SEED ms%p_top from the
      ! isostatic load configure_ocean_cavity just built.  Immediately
      ! after it (that is where p_ice_ref comes from), BEFORE enter_data.
      call configure_ocean_cavity_melt(cfg, engine%state, engine%grid, rank, ierr=ierr)
      if (setup_failed(ierr)) return

      ! Warm restart with basal melt: the carried `sf_heat_cavity`/
      ! `sf_salt_cavity` (and the assembled Q) were restored above, but
      ! `set_surface_flux_const` cleared the host `has_heat`/`has_salt`
      ! latches and the melt filler only re-latches them in
      ! `engine_step_finalize`, AFTER the first resumed step -- whose
      ! tracer apply would otherwise drop the melt flux once.  Same
      ! resume latch as the sea-ice path above.  Cold start untouched.
      ! Gated on thermodynamics as well: the straight run's filler returns
      ! before latching when they are off, so nothing is latched there.
      if (did_restart .and. engine%state%cavity_flux%enable .and. &
          cfg%ocean%thermo%enable_thermodynamics) then
         engine%state%surface_flux%has_heat = .true.
         engine%state%surface_flux%has_salt = .true.
      end if

      ! Ice-shelf TOP drag (Phase 4a): coefficients + the static FACE
      ! cover masks projected from `metrics%cover_frac`.  AFTER the
      ! cover_frac halo exchange and after configure_ocean_cavity_melt
      ! (it owns the one-C_d rule against the melt slot's cdrag_top),
      ! BEFORE enter_data (the face masks are host-filled and reach the
      ! device on the slot's `copyin` map).
      call configure_ocean_top_drag(cfg, engine%state, engine%grid, rank)

      ! Partial-step z-level face closure ([vcoord]
      ! zfixed_closed_faces).  LAST of the static-geometry builders and
      ! still BEFORE enter_data: it needs `vcoord%z_top` (configure_ocean
      ! _cavity), `bt_work%bt_H_ref` (configure_ocean_bt_split), the
      ! land-masked `dy_cu`/`dx_cv` (configure_ocean_land_mask) and the
      ! periodic-wrap + halo pass above — the mask is built from the
      ! z_fixed target at eta = 0, and its ghost-band correctness IS the
      ! seam correctness of those two inputs.  Knob off => literal no-op.
      call configure_ocean_closed_faces(cfg, engine%state, engine%grid, rank, ierr=ierr)
      if (setup_failed(ierr)) return

      ! The shared FIRST-LIVE-LAYER index `ms%k_top` (+ its two face
      ! twins) — what every top-side consumer reads instead of spelling
      ! `nz`, so that a `z_fixed` column whose top layers are inert
      ! fillers inside the ice draft is forced on the ice-adjacent LIVE
      ! layer and not on the filler.  Same inputs and same ordering
      ! constraints as the closed-face mask above (it is built from the
      ! same `z_fixed` target at eta = 0), still before enter_data.
      ! Literal no-op on every coordinate but `z_fixed` under a cavity:
      ! the arrays already hold the `nz` fallback.
      call configure_ocean_k_top(cfg, engine%state, engine%grid, rank)

      ! Its bed-side mirror `ms%k_bot` (+ face twins, `max` rule): the
      ! first LIVE layer counting UP from the bed, read by every bed-side
      ! consumer (bottom drag, the vdiff bed row, geothermal, tidal-mixing
      ! bed anchor, MEKE bed speed, bed-reaching shortwave) instead of
      ! `k = 1`.  Same inputs and ordering as `k_top`, but NOT gated on a
      ! cavity: every z_fixed column shallower than the nominal stack has
      ! bed fillers.  Literal no-op off z_fixed (arrays hold the `1`
      ! fallback).
      call configure_ocean_k_bot(engine%state, engine%grid, rank)

      ! Sea-ice PR 24: analytic IC path. Host-side, run once, AFTER
      ! wet_mask/geolatT/wet_T are valid, BEFORE enter_data. Skips on a
      ! warm restart (the restart read already replaced the IC).
      call engine_seed_ice_ic(engine, cfg, rank, did_restart, ierr)
      if (setup_failed(ierr)) return

      ! A checkpoint written without this shelf can hold sea ice where the shelf now is.
      if (did_restart .and. engine%state%ice%enable .and. engine%state%metrics%use_cavity) then
         ! Owned cells only on each rank: reduce, so that every rank refuses together.
         n_ice_shelf = ice_cells_under_shelf(engine%state%ice, engine%state%metrics%cover_frac, &
                                             engine%grid%nghost)
         call grid_allreduce_sum_i8(engine%grid, int(n_ice_shelf, int64), n_ice_glob)
         if (n_ice_glob > 0) then
            call fail("the restart file has sea ice, snow or banked frazil under the ice shelf in "// &
                      to_string(int(n_ice_glob))//" cells: it was written without [ocean.cavity_dyn] or "// &
                      "with another draft.  Sea ice cannot exist there; restart from a matching file "// &
                      "or start cold.", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
      end if

      ! Resolve + store n_inner (does NOT fail loud here — see the
      ! n_inner docstring on ocean_engine_t; a caller wanting the C
      ! ABI's stricter "n_inner must be >= 1" contract checks it itself).
      engine%n_inner = cfg%ocean%bt%n_inner
      engine%dtbt_dynamic = bt_dtbt_is_set(cfg%ocean%bt) .and. &
                            cfg%ocean%bt%dtbt_reset_period >= 0.0_wp .and. &
                            cfg%ocean%bt%n_inner >= 1
      engine%dtbt = cfg%ocean%bt%dtbt
      engine%dtbt_reset_period = cfg%ocean%bt%dtbt_reset_period
      engine%dtbt_bebt = cfg%ocean%bt%bebt
      engine%dtbt_next_t = -huge(1.0_wp)

      ! Phase-3 vanish_tol for console MaxCFL gating.
      engine%cfl_vtol = 0.0_wp
      if (engine%state%dyn%cfl_ignore_vanished) then
         if (engine%state%vcoord%coord_type == VCOORD_LAGRANGIAN) then
            engine%cfl_vtol = isopycnal_vanish_tol(engine%state%dyn%angstrom_h)
         end if
      end if

      engine%is_setup = .true.
   end subroutine engine_setup

   subroutine engine_check_decomposed(engine, cfg, csize, xw_min, ierr)
      !! Refuse what has no decomposition case, on more than one compute rank.
      type(ocean_engine_t), intent(in) :: engine
      type(config_t), intent(in) :: cfg
      integer, intent(in) :: csize
      integer, intent(in) :: xw_min
         !! Narrowest tile column.
      integer, intent(out), optional :: ierr
      integer :: ie
      character(len=32) :: edge_name

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (csize > 1) then
         ! Tripolar north fold, px > 1: the fold point mirrors to another rank of the north row,
         ! routed through `rdb_ocean_fold_exchange`. Refuse tiles narrower than nghost+1 columns:
         ! the halo's seam stencils assume each tile is wider than its ghost band. The narrowest tile
         ! is `decomp_split_min_width`, so the check is rank-invariant and every rank fails together.
         if (ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_TRIPOLAR_FOLD .and. &
             cfg%px > 1 .and. xw_min < cfg%nghost + 1) then
            call fail("Tripolar north fold with px = "//to_string(cfg%px)// &
                      ": the narrowest tile is "//to_string(xw_min)//" columns"// &
                      merge(" (from [mpi] x_widths)", "                      ", any(cfg%x_widths > 0.0_wp))// &
                      ", narrower than nghost+1 = "// &
                      to_string(cfg%nghost + 1)//"; reduce px.", &
                      ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
         ! The fold reads the nghost rows just below the fold line from the
         ! north tile itself, so that tile must be at least nghost+1 rows
         ! tall (the v fold row plus the nghost rows it mirrors).  The
         ! smallest tile is ny/py (the remainder goes to the first rows), so
         ! the check is rank-invariant and every rank fails together.
         if (ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_TRIPOLAR_FOLD .and. &
             cfg%py > 1 .and. cfg%ny/cfg%py < cfg%nghost + 1) then
            call fail("Tripolar north fold with py = "//to_string(cfg%py)// &
                      ": tiles of ny/py = "//to_string(cfg%ny/cfg%py)// &
                      " rows are too short for the fold's mirror (need >= nghost+1 = "// &
                      to_string(cfg%nghost + 1)//"); reduce py.", &
                      ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
         ! Windowed tracer-advection drain (ratio > 1) is decomposition-safe via the C-grid halo of
         ! each off-tile drain field and a global pass count, including under the tripolar fold.
         ! Single-rank features are keyed on the ACTUAL rank count (`validate_config` sees only
         ! `px*py > 1`), so every rank fails together. Dynamic wet/dry is decomposition-safe on
         ! walls, periodic edges (nghost >= 3) and legacy-Flather open and tidal edges. Still refused
         ! on a decomposed domain: the tripolar fold (wd_* masks and limiter fluxes are never folded)
         ! and every other edge type, plus Orlanski, full Flather, asymmetric nudging and tracer
         ! reservoirs.
         if (cfg%ocean%wetdry%enable .and. &
             ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_TRIPOLAR_FOLD) then
            call fail("[ocean.wetdry] enable = true with north = 'tripolar_fold' is "// &
                      "unproven on more than one rank ("//to_string(csize)//" ranks "// &
                      "requested): the wet/dry masks and limiter fluxes are not folded.  "// &
                      "Run on 1 rank.", &
                      ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
         if (cfg%ocean%wetdry%enable) then
            ! Proven on > 1 rank: WALL, PERIODIC, and the legacy-Flather OPEN and
            ! TIDAL edges (the limiter at an open face reads the outside corner
            ! ghosts of eta/ubt/vbt, which the two-pass exchange keeps as images;
            ! `wetdry_tidal_flat` / `wetdry_open_flat` in the decomposition gate).
            do ie = 1, 4
               select case (ie)
               case (1)
                  edge_name = cfg%ocean%bc%west
               case (2)
                  edge_name = cfg%ocean%bc%east
               case (3)
                  edge_name = cfg%ocean%bc%south
               case default
                  edge_name = cfg%ocean%bc%north
               end select
               if (wetdry_edge_is_unproven(edge_name)) then
                  call fail("[ocean.wetdry] enable = true with the [ocean.bc] edge '"// &
                            trim(edge_name)//"' is unproven on more than one rank ("// &
                            to_string(csize)//" ranks requested): only wall, periodic, open "// &
                            "(Flather) and tidal edges are decomposition-checked under dynamic "// &
                            "wet/dry (clamped, chapman, sponge, nested, inflow, discharge are not).  "// &
                            "Run on 1 rank.", ierr, OCEAN_STATUS_ERR_SETUP)
                  return
               end if
            end do
            if (wetdry_has_open_edge(cfg)) then
               if (trim(cfg%ocean%bc%radiation_scheme) /= "anomaly" .or. &
                   trim(cfg%ocean%bc%flather_form) /= "legacy" .or. &
                   cfg%ocean%bc%nudge_tau_in > 0.0_wp .or. cfg%ocean%bc%nudge_tau_out > 0.0_wp .or. &
                   cfg%ocean%bc%res_lscale_in > 0.0_wp .or. cfg%ocean%bc%res_lscale_out > 0.0_wp) then
                  call fail("[ocean.wetdry] enable = true with an open / tidal edge is "// &
                            "decomposition-checked only for the default boundary closure "// &
                            "([ocean.bc] radiation_scheme = 'anomaly', flather_form = 'legacy', "// &
                            "nudge_tau_in = nudge_tau_out = res_lscale_in = res_lscale_out = 0): "// &
                            "Orlanski radiation, full Flather, asymmetric nudging and tracer "// &
                            "reservoirs are unproven on more than one rank ("// &
                            to_string(csize)//" ranks requested).  Run on 1 rank.", &
                            ierr, OCEAN_STATUS_ERR_SETUP)
                  return
               end if
            end if
         end if
         ! Ice-shelf cavity (dyn + melt, virtual or real-mass freshwater + top drag) runs decomposed,
         ! bitwise (`cavity_*` cases of `test_ocean_decomp_bitid_mpi`): analytic and file drafts,
         ! bulk forcing, and every edge type `cavity_edge_is_unproven` accepts.  The edge types with
         ! no case are refused, keyed on the rank count and on rank-uniform config, so every rank
         ! fails together.
         if (cfg%ocean%cavity_dyn%enable) then
            if (cfg%ocean%dataovr%enable) then
               call fail("[ocean.cavity_dyn] enable with [ocean.dataovr] enable "// &
                         "is unproven on a decomposed domain ("//to_string(csize)// &
                         " ranks requested): the pair has no multi-rank bit-identity "// &
                         "case.  Run on 1 rank.", &
                         ierr, OCEAN_STATUS_ERR_SETUP)
               return
            end if
            if (cavity_edge_is_unproven(cfg%ocean%bc%west) .or. &
                cavity_edge_is_unproven(cfg%ocean%bc%east) .or. &
                cavity_edge_is_unproven(cfg%ocean%bc%south) .or. &
                cavity_edge_is_unproven(cfg%ocean%bc%north)) then
               call fail("[ocean.cavity_dyn] enable with a nested / inflow / discharge "// &
                         "[ocean.bc] edge is unproven on a decomposed domain ("// &
                         to_string(csize)//" ranks requested): no decomposition case "// &
                         "covers it.  Run on 1 rank.", &
                         ierr, OCEAN_STATUS_ERR_SETUP)
               return
            end if
         end if
         ! Sea ice runs on the ocean's decomposition: category state, EVP velocity, CAS state and
         ! surface stress are halo-exchanged (`engine_step_ice`) and folded across a tripolar seam
         ! through the same px-aware dispatcher as the ocean prognostics. The CICE C-grid EVP
         ! (`dyn_scheme = 'cice_c'`) exchanges its face pair every subcycle (`ice_halo_faces`).
         ! The CICE-port ice (`scheme = "cice"`) is decomposed on walls, periodic edges and the fold.
         ! In-memory geometry injection (staged bathymetry or supergrid) takes WHOLE-grid arrays.
         if (allocated(engine%staged_bathymetry) .or. allocated(engine%staged_metrics_x)) then
            call fail("in-memory geometry injection (staged bathymetry / supergrid "// &
                      "arrays) is single-rank ("//to_string(csize)//" ranks requested): "// &
                      "the arrays describe the whole grid.  Use the file readers "// &
                      "(topo_config='file', grid_config='supergrid') or 1 rank.", &
                      ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
      end if
   end subroutine engine_check_decomposed

   subroutine engine_seed_surface_flux(engine, cfg, rank, did_restart)
      !! Seed the surface heat, salt, load, shortwave and restoring fields on the host.
      !! A resumed flux assembly is kept.
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(in) :: cfg
      integer, intent(in) :: rank
      logical, intent(in) :: did_restart
      integer :: sss_net_mode
      logical :: sss_conv_sp
      logical :: resume_q
      real(wp), allocatable :: q_heat_resume(:, :), q_salt_resume(:, :), q_salt_tr_resume(:, :)

      if (rank == 0 .and. cfg%ocean%forcing%enable_components) then
         call logger%info("Forcing components: ON")
      end if
      resume_q = did_restart .and. engine%state%surface_flux%use_components .and. &
                 engine%state%surface_flux%q_assembled > 0.5_wp
      if (resume_q) then
         q_heat_resume = engine%state%surface_flux%Q_heat
         q_salt_resume = engine%state%surface_flux%Q_salt
         if (engine%state%surface_flux%fw_mass) q_salt_tr_resume = engine%state%surface_flux%Q_salt_tracer
      end if
      call engine%state%surface_flux%set_surface_flux_const( &
         cfg%ocean%thermo%q_heat, cfg%ocean%thermo%q_salt)
      if (resume_q) then
         engine%state%surface_flux%Q_heat = q_heat_resume
         engine%state%surface_flux%Q_salt = q_salt_resume
         if (engine%state%surface_flux%fw_mass) engine%state%surface_flux%Q_salt_tracer = q_salt_tr_resume
      end if
      ! After the const seed (which resets has_salt): latch the virtual
      ! fresh-water form.  `none` is a no-op, so every existing run is unchanged.
      call engine%state%surface_flux%set_freshwater( &
         parse_surface_freshwater(cfg%ocean%forcing%freshwater), &
         cfg%ocean%forcing%fw_evap_cfl_limit)
      call engine%state%surface_flux%set_p_surf_const( &
         cfg%ocean%psurf%p_surf_const)
      ! E3 top-of-column in-situ EOS pressure: seed `ms%p_top` from `sf%p_surf` on the host, before
      ! `enter_data`, so the first PGF already sees the load. The outer-step driver refreshes it
      ! each step. `[ocean.pgf] p_top_in_bc` is seeded from the same source, so the unsplit driver
      ! (which has no per-step refresh) gets the configured value. With `in_eos = .false.`, `p_top`
      ! stays zero.
      if ((cfg%ocean%psurf%in_eos .or. cfg%ocean%pgf%p_top_in_bc) .and. &
          allocated(engine%state%surface_flux%p_surf)) then
         engine%state%multilayer%p_top = engine%state%surface_flux%p_surf
      end if
      call engine%state%surface_flux%set_sw_penetration( &
         cfg%ocean%thermo%sw_pen_frac, cfg%ocean%thermo%sw_band_ratio, &
         cfg%ocean%thermo%sw_zeta1, cfg%ocean%thermo%sw_zeta2, &
         sw_source=cfg%ocean%thermo%sw_source, &
         bed_minthick=cfg%ocean%thermo%sw_bed_absorb_minthick)
      call engine%state%surface_flux%set_restore( &
         cfg%ocean%restore%enable_restore_temp, &
         cfg%ocean%restore%enable_restore_salt, &
         cfg%ocean%restore%piston_t, cfg%ocean%restore%piston_s, &
         cfg%ocean%restore%restore_sst, cfg%ocean%restore%restore_sss)
      if (len_trim(cfg%ocean%restore%sss_file) > 0 .and. &
          cfg%ocean%restore%enable_restore_salt) then
         ! File-based SSS restoring: replaces the scalar content-injection
         ! gate (`has_restore_S` -> .false.).  The target is registered with
         ! the reader below, after `ocean_data_forcing_configure`.
         if (cfg%ocean%restore%sss_adjust_net_zero) then
            sss_net_mode = merge(2, 1, cfg%ocean%restore%sss_adjust_by_scaling)
         else
            sss_net_mode = 0
         end if
         sss_conv_sp = (trim(cfg%ocean%restore%sss_convention) == "practical" .and. &
                        parse_ts_convention(cfg%ocean%eos%ts_convention) == TS_CONS_ABS)
         call engine%state%surface_flux%set_restore_file( &
            engine%grid, cfg%ocean%restore%piston_s, cfg%ocean%restore%max_delta_sss, &
            sss_net_mode, sss_conv_sp)
         if (rank == 0) then
            call logger%info("Restore SSS file: piston = "// &
                             to_string(cfg%ocean%restore%piston_s)//" m/day, max_delta = "// &
                             to_string(cfg%ocean%restore%max_delta_sss)//" g/kg, net mode = "// &
                             to_string(sss_net_mode)//", SP->SA = "// &
                             merge("yes", "no ", sss_conv_sp))
         end if
      end if
      if (rank == 0 .and. engine%state%surface_flux%has_restore_T) then
         call logger%info("Restore SST:      piston = "// &
                          to_string(cfg%ocean%restore%piston_t)//" m/day, target = "// &
                          to_string(cfg%ocean%restore%restore_sst)//" degC")
      end if
      if (rank == 0 .and. engine%state%surface_flux%has_restore_S) then
         call logger%info("Restore SSS:      piston = "// &
                          to_string(cfg%ocean%restore%piston_s)//" m/day, target = "// &
                          to_string(cfg%ocean%restore%restore_sss)//" PSU")
      end if
      if (rank == 0 .and. &
          (cfg%ocean%thermo%q_heat /= 0.0_wp .or. cfg%ocean%thermo%q_salt /= 0.0_wp)) then
         call logger%info("Surface flux:     Q_heat = "// &
                          to_string(cfg%ocean%thermo%q_heat)//" W/m2, Q_salt = "// &
                          to_string(cfg%ocean%thermo%q_salt)//" g/m2/s")
      end if

      ! Sea-ice: resume-fold the restart-carried brine/heat/shortwave
      ! contributions back into the just-reseeded Q_salt/Q_heat (cold
      ! start: exact +0.0).  Not when a carried assembly was resumed above:
      ! it already holds them (summed in the assembler's order).
      if (engine%state%ice%enable) then
         if (.not. resume_q) then
            engine%state%surface_flux%Q_salt = engine%state%surface_flux%Q_salt &
                                               + engine%state%ice%salt_flux_diag
            engine%state%surface_flux%Q_heat = engine%state%surface_flux%Q_heat &
                                               + engine%state%ice%heat_flux_diag &
                                               + engine%state%ice%sw_thru_diag
         end if
         engine%state%surface_flux%has_salt = .true.
         engine%state%surface_flux%has_heat = .true.
         if (engine%state%surface_flux%use_components) then
            engine%state%surface_flux%has_q_sw = .true.
         end if
      end if
   end subroutine engine_seed_surface_flux

   subroutine engine_wrap_ghosts(engine, cfg, did_restart, dist_fold)
      !! Wrap or fold the host ghosts of the static geometry and, on a cold start, of the prognostics.
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(in) :: cfg
      logical, intent(in) :: did_restart
      logical, intent(in) :: dist_fold
         !! The fold needs the routing plan, so it runs later.

      if (engine%state%bc%periodic_x .or. engine%state%bc%periodic_y .or. &
          engine%state%bc%north_fold) then
         call ocean_periodic_wrap_centre_2d( &
            engine%state%barotropic%b, &
            engine%grid%nx_total, engine%grid%ny_total, &
            engine%grid%nx_phys, engine%grid%ny_phys, engine%grid%nghost, &
            engine%state%bc%periodic_x, engine%state%bc%periodic_y)
         ! The PROGNOSTIC state is wrapped on a cold start only: a
         ! checkpoint holds FULL local arrays, ghosts included, exactly as
         ! the run that wrote it carried them into its next step (see the
         ! ghost-cell policy in `ocean_state_build_restart_registry`).
         ! Those ghosts are not a pure function of the owned interior at a
         ! step boundary -- the duplicated seam faces of `u` hold each
         ! tile's own update -- so re-deriving them here resumed a
         ! DIFFERENT state from the one the writer stepped on (1/4-degree
         ! Southern Ocean, 4x1 periodic, 2026-10-01).  Static geometry
         ! (`b`, the draft, `bt_H_ref`) is wrapped either way.
         if (.not. did_restart) then
            call ocean_periodic_wrap_state(engine%grid, engine%state%bc, engine%state%multilayer)
         end if
         if (.not. dist_fold) then
            call ocean_fold_wrap_eta_2d(engine%grid, engine%state%bc, engine%state%barotropic%b)
         end if
         if (.not. did_restart .and. .not. dist_fold) then
            call ocean_fold_wrap_state(engine%grid, engine%state%bc, engine%state%multilayer)
         end if
         ! The ice draft is bathymetry-class static geometry, so it takes
         ! the bathymetry's ghost treatment VERBATIM: the analytic setter
         ! already filled the ghosts, and the wrap/fold then overwrites
         ! them with the seam-correct values on a periodic or folded edge.
         ! `bt_H_ref = b - z_draft` was latched from the UNWRAPPED pair,
         ! which is exactly why all three are re-wrapped here (and why
         ! they must be re-wrapped TOGETHER — a draft whose seam disagreed
         ! with the datum's would count the ice load twice at that face).
         if (engine%state%metrics%use_cavity) then
            call ocean_periodic_wrap_centre_2d( &
               engine%state%metrics%z_draft, &
               engine%grid%nx_total, engine%grid%ny_total, &
               engine%grid%nx_phys, engine%grid%ny_phys, engine%grid%nghost, &
               engine%state%bc%periodic_x, engine%state%bc%periodic_y)
            if (.not. dist_fold) call ocean_fold_wrap_eta_2d(engine%grid, engine%state%bc, &
                                                             engine%state%metrics%z_draft)
            call ocean_periodic_wrap_centre_2d( &
               engine%state%metrics%cover_frac, &
               engine%grid%nx_total, engine%grid%ny_total, &
               engine%grid%nx_phys, engine%grid%ny_phys, engine%grid%nghost, &
               engine%state%bc%periodic_x, engine%state%bc%periodic_y)
            if (.not. dist_fold) call ocean_fold_wrap_eta_2d(engine%grid, engine%state%bc, &
                                                             engine%state%metrics%cover_frac)
         end if
         ! bt_H_ref was snapshotted from the UNWRAPPED b inside
         ! configure_ocean_bt_split (above) — re-wrap it too.
         if (cfg%ocean%bt%n_inner >= 1) then
            call ocean_periodic_wrap_centre_2d( &
               engine%state%dyn%bt_work%bt_H_ref, &
               engine%grid%nx_total, engine%grid%ny_total, &
               engine%grid%nx_phys, engine%grid%ny_phys, engine%grid%nghost, &
               engine%state%bc%periodic_x, engine%state%bc%periodic_y)
            if (.not. dist_fold) call ocean_fold_wrap_eta_2d(engine%grid, engine%state%bc, &
                                                             engine%state%dyn%bt_work%bt_H_ref)
         end if
      end if
   end subroutine engine_wrap_ghosts

   subroutine engine_seed_ice_ic(engine, cfg, rank, did_restart, ierr)
      !! Seed the analytic sea-ice state on the host. A warm restart keeps its own.
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(in) :: cfg
      integer, intent(in) :: rank
      logical, intent(in) :: did_restart
      integer, intent(out), optional :: ierr
      integer :: ierr_dync

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (engine%state%ice%enable .and. engine%state%ice%cice%is_init) then
         ! CICE-port ice: seed the category state (a warm restart already resumed it, in the
         ! restart read: v2 / converted SIS2 / cold-empty).
         if (.not. did_restart .or. engine%state%icec%resume_cold) then
            engine%ic_par = ice_ic_params_from_config(cfg%ocean%ice_ic%conc_config, &
                                                      cfg%ocean%ice_ic%conc, &
                                                      cfg%ocean%ice_ic%h_ice, cfg%ocean%ice_ic%h_snow, &
                                                      cfg%ocean%ice_ic%t_ice, cfg%ocean%ice_ic%s_ice, &
                                                      cfg%ocean%ice_ic%arctic_edge, &
                                                      cfg%ocean%ice_ic%antarctic_edge)
            call ice_cice_ic_apply(engine%state, engine%ic_par, engine%state%ice_cgrid%hm, &
                                   engine%state%metrics%geolatT, ierr_dync)
            if (ierr_dync /= 0) then
               call fail("[ocean.ice_ic]: the CICE-port ice IC could not be seeded (code "// &
                         to_string(ierr_dync)//")", ierr, OCEAN_STATUS_ERR_SETUP)
               return
            end if
            if (rank == 0 .and. engine%ic_par%conc_config /= ICE_IC_CONC_ZERO) then
               call logger%info("Sea-ice IC (CICE-port): conc_config='"// &
                                trim(cfg%ocean%ice_ic%conc_config)// &
                                "', h_ice = "//to_string(cfg%ocean%ice_ic%h_ice)// &
                                " m, conc = "//to_string(cfg%ocean%ice_ic%conc))
            end if
         end if
      else if (engine%state%ice%enable) then
         if (.not. did_restart) then
            engine%ic_par = ice_ic_params_from_config(cfg%ocean%ice_ic%conc_config, &
                                                      cfg%ocean%ice_ic%conc, &
                                                      cfg%ocean%ice_ic%h_ice, cfg%ocean%ice_ic%h_snow, &
                                                      cfg%ocean%ice_ic%t_ice, cfg%ocean%ice_ic%s_ice, &
                                                      cfg%ocean%ice_ic%arctic_edge, &
                                                      cfg%ocean%ice_ic%antarctic_edge)
            call ice_init_apply(engine%grid, engine%state%multilayer, engine%state%metrics, &
                                engine%state%ice, engine%ic_par)
            ! X1 at cold start (host, before `enter_data`): the analytic
            ! IC is a pointwise formula, but its ghost band is only as
            ! right as the inputs' ghosts — make the category state the
            ! owner's by construction.  Never on a warm restart: the
            ! checkpoint carries the writer's ghosts (8e1931f20).
            call ocean_halo_exchange_ice_state(engine%state%ice, engine%grid, engine%state%bc, &
                                               device_resident=.false.)
            if (rank == 0 .and. engine%ic_par%conc_config /= ICE_IC_CONC_ZERO) then
               call logger%info("Sea-ice IC:       conc_config='"// &
                                trim(cfg%ocean%ice_ic%conc_config)// &
                                "', h_ice = "//to_string(cfg%ocean%ice_ic%h_ice)// &
                                " m, conc = "//to_string(cfg%ocean%ice_ic%conc))
            end if
         end if
      end if
   end subroutine engine_seed_ice_ic

   subroutine engine_apply_staged_ic(engine, cfg, csize, ierr)
      !! Apply `engine%staged_h/u/v/tracers` (if any) to the just-seeded
      !! state, then release the staging buffers.  Resolves the periodicity
      !! the same way the seed does (staged topology OR both edge tags
      !! periodic) for the ghost fill.  Refuses a decomposed run: staged
      !! arrays are the whole interior of a single rank.
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(in) :: cfg
      integer, intent(in) :: csize
      integer, intent(out), optional :: ierr

      logical :: per_x, per_y, any_staged

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      any_staged = allocated(engine%staged_h) .or. allocated(engine%staged_u) .or. &
                   allocated(engine%staged_v)
      if (allocated(engine%staged_tracers)) any_staged = any_staged .or. size(engine%staged_tracers) > 0
      if (.not. any_staged) return

      if (csize > 1) then
         call fail("staged initial state (stage_h/u/v/tracer) is single-rank only: the "// &
                   "staged arrays are the whole interior, not a per-rank tile", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if

      per_x = (ocean_bc_type_from_string(cfg%ocean%bc%west) == OBC_PERIODIC .and. &
               ocean_bc_type_from_string(cfg%ocean%bc%east) == OBC_PERIODIC)
      per_y = (ocean_bc_type_from_string(cfg%ocean%bc%south) == OBC_PERIODIC .and. &
               ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_PERIODIC)
      if (engine%has_staged_topology) then
         per_x = per_x .or. engine%staged_periodic_x
         per_y = per_y .or. engine%staged_periodic_y
      end if

      call ocean_ic_apply_staged(engine%state, engine%grid, &
                                 staged_h=engine%staged_h, staged_u=engine%staged_u, &
                                 staged_v=engine%staged_v, staged_tracers=engine%staged_tracers, &
                                 per_x=per_x, per_y=per_y, &
                                 thermo_active=cfg%ocean%thermo%enable_thermodynamics, &
                                 ierr=ierr)

      if (allocated(engine%staged_h)) deallocate (engine%staged_h)
      if (allocated(engine%staged_u)) deallocate (engine%staged_u)
      if (allocated(engine%staged_v)) deallocate (engine%staged_v)
      if (allocated(engine%staged_tracers)) deallocate (engine%staged_tracers)
   end subroutine engine_apply_staged_ic

   subroutine check_wetdry_open_edge_depth(cfg, engine, ierr)
      !! Configure-time refusal (any rank count): with dynamic wet/dry on, a wet column on an OPEN
      !! (Flather) or TIDAL edge whose resting depth is below
      !! `WETDRY_OPEN_EDGE_MIN_FACTOR * [ocean.wetdry] dry_depth` is refused. The Flather radiation
      !! velocity scales with `sqrt(g/max(D, 1e-6))`, so a near-dry edge column turns a small
      !! elevation mismatch into a runaway velocity. Static-land columns (`b < -land_margin`) are
      !! walls and are not checked. Each rank checks the edges it holds and the verdict is a global
      !! minimum, so every rank refuses together.
      type(config_t), intent(in) :: cfg
      type(ocean_engine_t), intent(in) :: engine
      integer, intent(out), optional :: ierr
      integer :: ie, ng, nxp, nyp, i, j, t
      real(wp) :: dmin_loc, dmin_glob, thr
      character(len=8) :: nm
      character(len=32) :: edge_name
      logical :: has_edge

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. cfg%ocean%wetdry%enable) return
      thr = WETDRY_OPEN_EDGE_MIN_FACTOR*cfg%ocean%wetdry%dry_depth
      ng = engine%grid%nghost
      nxp = engine%grid%nx_phys
      nyp = engine%grid%ny_phys
      do ie = 1, 4
         select case (ie)
         case (1)
            edge_name = cfg%ocean%bc%west
            nm = "west"
            has_edge = engine%decomp%has_west
         case (2)
            edge_name = cfg%ocean%bc%east
            nm = "east"
            has_edge = engine%decomp%has_east
         case (3)
            edge_name = cfg%ocean%bc%south
            nm = "south"
            has_edge = engine%decomp%has_south
         case default
            edge_name = cfg%ocean%bc%north
            nm = "north"
            has_edge = engine%decomp%has_north
         end select
         t = ocean_bc_type_from_string(edge_name)
         if (t /= OBC_OPEN .and. t /= OBC_TIDAL) cycle   ! rank-uniform (config only)
         dmin_loc = huge(1.0_wp)
         if (has_edge) then
            select case (ie)
            case (1)
               do j = ng + 1, ng + nyp
                  call take_wet_depth(engine%state%barotropic%b(ng + 1, j))
               end do
            case (2)
               do j = ng + 1, ng + nyp
                  call take_wet_depth(engine%state%barotropic%b(ng + nxp, j))
               end do
            case (3)
               do i = ng + 1, ng + nxp
                  call take_wet_depth(engine%state%barotropic%b(i, ng + 1))
               end do
            case default
               do i = ng + 1, ng + nxp
                  call take_wet_depth(engine%state%barotropic%b(i, ng + nyp))
               end do
            end select
         end if
         call halo_allreduce_min(dmin_loc, dmin_glob)
         if (dmin_glob < thr) then
            call fail("[ocean.wetdry] enable = true with the "//trim(nm)//" edge '"// &
                      trim(edge_name)//"': a wet boundary column has a resting depth of "// &
                      to_string(dmin_glob)//" m, below the minimum "//to_string(thr)// &
                      " m ("//to_string(WETDRY_OPEN_EDGE_MIN_FACTOR)//" x dry_depth) for an "// &
                      "open / tidal edge: the Flather velocity scales with sqrt(g/D) and "// &
                      "runs away on a near-dry edge column.  Deepen the bathymetry at the "// &
                      "edge or move the edge.", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
      end do
   contains
      subroutine take_wet_depth(b)
         real(wp), intent(in) :: b
         if (b >= -cfg%ocean%wetdry%land_margin) dmin_loc = min(dmin_loc, b)
      end subroutine take_wet_depth
   end subroutine check_wetdry_open_edge_depth

   pure function wetdry_edge_is_unproven(edge_name) result(unproven)
      !! `.true.` iff the edge string parses to anything but WALL, PERIODIC, OPEN
      !! or TIDAL (clamped, chapman, sponge, nested, inflow, discharge, an
      !! unparsable name, ...): the edge types the multi-rank wet/dry gate has no
      !! decomposition case for.  (The tripolar fold has its own, earlier refusal.)
      character(len=*), intent(in) :: edge_name
      logical :: unproven
      integer :: t
      t = ocean_bc_type_from_string(edge_name)
      unproven = (t /= OBC_WALL .and. t /= OBC_PERIODIC .and. t /= OBC_OPEN .and. t /= OBC_TIDAL)
   end function wetdry_edge_is_unproven

   pure function cavity_edge_is_unproven(edge_name) result(unproven)
      !! `.true.` iff the edge string parses to a type the multi-rank ice-shelf cavity has no
      !! decomposition case for (nested, inflow, discharge, an unparsable name).
      character(len=*), intent(in) :: edge_name
      logical :: unproven
      select case (ocean_bc_type_from_string(edge_name))
      case (OBC_WALL, OBC_PERIODIC, OBC_TRIPOLAR_FOLD, OBC_OPEN, OBC_TIDAL, OBC_CLAMPED, &
            OBC_CHAPMAN, OBC_SPONGE)
         unproven = .false.
      case default
         unproven = .true.
      end select
   end function cavity_edge_is_unproven

   pure function wetdry_has_open_edge(cfg) result(has_open)
      !! `.true.` iff any edge is OPEN (Flather) or TIDAL.
      type(config_t), intent(in) :: cfg
      logical :: has_open
      integer :: t(4)
      t = [ocean_bc_type_from_string(cfg%ocean%bc%west), ocean_bc_type_from_string(cfg%ocean%bc%east), &
           ocean_bc_type_from_string(cfg%ocean%bc%south), ocean_bc_type_from_string(cfg%ocean%bc%north)]
      has_open = any(t == OBC_OPEN .or. t == OBC_TIDAL)
   end function wetdry_has_open_edge

   pure function setup_failed(ierr) result(bad)
      !! `.true.` iff `ierr` is present and non-OK — the "shall I
      !! return early" test used after every ierr-threaded call in
      !! `engine_setup`. When `ierr` is absent the callee already
      !! `error stop`ped on failure, so this is always `.false.` here.
      integer, intent(in), optional :: ierr
      logical :: bad
      bad = .false.
      if (present(ierr)) bad = (ierr /= OCEAN_STATUS_OK)
   end function setup_failed

   subroutine engine_configure_diag(cfg, state, mpi_rank, decomp, ierr, open_stream_file, resume_step)
      !! Register diagnostics and optionally open the NetCDF stream. No-op when diagnostics are disabled. With
      !! `open_stream_file = .false.`, validate selections without
      !! creating output. Setup errors are returned through optional `ierr`.
      !!
      !! A cold start writes `<filename>_rank_NNNNNN.nc`, replacing a file of that name. A warm restart
      !! writes `<filename>_from_step<SSSSSSSS>_rank_NNNNNN.nc`: the step comes from the checkpoint, so
      !! all ranks agree without communication. If that file already holds frames (a second resume
      !! from the same checkpoint) setup is refused with `OCEAN_STATUS_ERR_IO` and the file is kept.
      !! With an I/O server there is one file for the run, named without `_rank_NNNNNN`.
      type(config_t), intent(in) :: cfg
      type(ocean_state_t), intent(inout) :: state
      integer, intent(in) :: mpi_rank
      type(decomp_t), intent(in) :: decomp
      integer, intent(out), optional :: ierr
      logical, intent(in), optional :: open_stream_file
         !! Default `.true.`.
      integer, intent(in), optional :: resume_step
         !! Outer step of the checkpoint this run resumes from. Absent on a cold start.

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. cfg%ocean%diag%enabled) return

#ifdef RDB_NO_NETCDF
      call fail("engine_configure_diag: [ocean.diag] enabled = true but this build "// &
                "has no NetCDF support (RDB_ENABLE_NETCDF=OFF)", ierr, OCEAN_STATUS_ERR_SETUP)
#else
      block
         character(len=512) :: diag_filename
         character(len=32) :: segment_tag
         logical :: multi_rank_diag, one_file, has_frames
         real(wp) :: dt_default

         call set_diag_remap_method(parse_diag_remap_scheme(cfg%ocean%diag%diag_remap_scheme))
         call set_diag_mask_vanished(cfg%ocean%diag%mask_vanished_layers)

         ! Date of model time 0. `validate_config` refuses these too; library callers can skip it.
         if (len_trim(cfg%start_date) > 0) then
            call parse_date(cfg%start_date, state%diag%start_date, state%diag%has_start_date)
         end if
         if (.not. diag_monthly_ok(cfg)) then
            call fail("[ocean.diag] monthly output (default_cadence or ':monthly' in diags) needs a "// &
                      "valid [time] start_date", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
         dt_default = cfg%ocean%diag%dt_out
         if (trim(cfg%ocean%diag%default_cadence) == "monthly") dt_default = DIAG_DT_MONTHLY

         if (cfg%ocean%diag%n_z_levels > 0) then
            call state%diag%set_output_z_levels( &
               cfg%ocean%diag%z_levels(1:cfg%ocean%diag%n_z_levels), ierr=ierr)
            if (setup_failed(ierr)) return
         end if
         if (cfg%ocean%diag%n_sigma_levels > 0) then
            call state%diag%set_output_sigma_levels( &
               cfg%ocean%diag%sigma_levels(1:cfg%ocean%diag%n_sigma_levels), ierr=ierr)
         else
            call state%diag%set_output_sigma_levels( &
               uniform_diag_levels(state%multilayer%nz_ml), ierr=ierr)
         end if
         if (setup_failed(ierr)) return
         if (cfg%ocean%diag%n_zstar_levels > 0) then
            call state%diag%set_output_zstar_levels( &
               cfg%ocean%diag%zstar_levels(1:cfg%ocean%diag%n_zstar_levels), ierr=ierr)
         else
            call state%diag%set_output_zstar_levels( &
               uniform_diag_levels(state%multilayer%nz_ml), ierr=ierr)
         end if
         if (setup_failed(ierr)) return
         if (cfg%ocean%diag%n_rho_levels > 0) then
            call state%diag%set_output_density_levels( &
               cfg%ocean%diag%rho_levels(1:cfg%ocean%diag%n_rho_levels), ierr=ierr)
            if (setup_failed(ierr)) return
         end if
         ! Size the per-column diagnostic remaps' region of the shared column pool now, from
         ! the widest output grid, so the first diagnostic fire does not grow it mid-run.
         if (allocated(state%multilayer%h_layer)) then
            call diag_col_workspace_reserve(size(state%multilayer%h_layer, 1)* &
                                            size(state%multilayer%h_layer, 2), &
                                            max(size(state%multilayer%h_layer, 3), &
                                                state%diag%nz_out, state%diag%n_rho_out, &
                                                state%diag%n_sigma_out, &
                                                state%diag%n_zstar_out))
         end if
         ! The surface flux diagnostics are gated on settings that are configured after this
         ! call: latch them from the input (`set_restore` re-derives its two flags later).
         state%surface_flux%diag_thermo = cfg%ocean%thermo%enable_thermodynamics
         state%surface_flux%diag_therm_ratio = max(1, cfg%ocean%vmix%dt_therm_ratio)
         call surface_flux_diag_water_request(state%surface_flux)
         state%surface_flux%has_restore_T = cfg%ocean%restore%enable_restore_temp .and. &
                                            abs(cfg%ocean%restore%piston_t) > 0.0_wp
         state%surface_flux%has_restore_S = cfg%ocean%restore%enable_restore_salt .and. &
                                            abs(cfg%ocean%restore%piston_s) > 0.0_wp
         state%surface_flux%diag_sw_chl = trim(cfg%ocean%thermo%sw_scheme) == "manizza05"
         state%surface_flux%diag_sw = state%surface_flux%diag_sw_chl .or. &
                                      abs(cfg%ocean%thermo%sw_pen_frac) > 0.0_wp
         state%hdiff_tracer%diag_on = cfg%ocean%hdiff%kappa_h > 0.0_wp
         state%hvisc%diag_biharm = cfg%ocean%hvisc%biharm_stress .or. cfg%ocean%hvisc%smag_ah .or. &
                                   cfg%ocean%hvisc%nu_4 > 0.0_wp .or. &
                                   trim(cfg%ocean%hvisc%lateral_closure) == "leith_biharm"
         state%surface_flux%diag_sw_from_qsw = trim(cfg%ocean%thermo%sw_source) == "q_sw"
         state%vdiff%diag_bbl = cfg%ocean%vdiff%bbl_glue .and. &
                                (cfg%ocean%bdrag%cd > 0.0_wp .or. &
                                 (trim(cfg%ocean%bdrag%form) == "linear" .and. cfg%ocean%bdrag%r > 0.0_wp))
         call apply_diag_selection(state, trim(cfg%ocean%diag%diags), &
                                   dt_out=dt_default, &
                                   default_coord=diag_vgrid_from_name(cfg%ocean%diag%vgrid), &
                                   ierr=ierr)
         if (setup_failed(ierr)) return

         segment_tag = ""
         if (present(resume_step)) write (segment_tag, "(A,I0.8)") "_from_step", resume_step
         one_file = io_client_active()
         if (one_file) then
            diag_filename = output_filename(trim(cfg%output_dir), trim(cfg%ocean%diag%filename)//trim(segment_tag))
         else
            diag_filename = output_rank_filename(trim(cfg%output_dir), &
                                                 trim(cfg%ocean%diag%filename)//trim(segment_tag), mpi_rank)
         end if
         if (present(resume_step)) then
            if (one_file) then
               has_frames = run_file_has_frames(trim(diag_filename))
            else
               has_frames = diag_file_has_frames(trim(diag_filename))
            end if
            if (has_frames) then
               call fail("[ocean.diag] "//trim(diag_filename)//" already holds output: an earlier run "// &
                         "resumed from this checkpoint. Refusing to overwrite its output. Move or delete that "// &
                         "segment's files, or change [ocean.diag] filename or [output] output_dir.", &
                         ierr, OCEAN_STATUS_ERR_IO)
               return
            end if
         end if

         if (present(open_stream_file)) then
            if (.not. open_stream_file) return
         end if
         if (present(resume_step) .and. mpi_rank == 0) then
            call logger%info("Diagnostics of this resumed run go to "//trim(diag_filename)// &
                             "; averaging windows start empty at the checkpoint")
         end if

         ! P7 F1: a fresh checkout's default `output_dir = "./output"`
         ! (rdb_config_register_core.F90 :: register_output) does not exist until something creates
         ! it, and `nc_create_file` used to `error stop` the whole host
         ! process on the resulting ENOENT — the single most likely
         ! real-world `create()` failure for a first-time caller.
         ! Best-effort `mkdir`; a still-missing directory (e.g. a missing
         ! GRANDPARENT, or an unwritable parent) surfaces as the ordinary
         ! `open_stream` ierr/error-stop below, naming the exact path via
         ! the underlying `nf90_create` failure message.
         call ensure_directory_exists(trim(cfg%output_dir))

         multi_rank_diag = decomp%px*decomp%py > 1
         if (one_file) then
            call open_run_stream(state%diag, trim(diag_filename), decomp, cfg%nghost, &
                                 merge(cfg%compress_level, 0, cfg%compress_output), &
                                 trim(cfg%ocean%diag%output_precision))
         else if (multi_rank_diag) then
            if (cfg%compress_output) then
               call open_stream(state%diag, trim(diag_filename), &
                                deflate_level=cfg%compress_level, &
                                px=decomp%px, py=decomp%py, &
                                i_start=decomp%i_start, j_start=decomp%j_start, &
                                nx_global=decomp%nx_global, ny_global=decomp%ny_global, &
                                nx_local=decomp%nx_local, ny_local=decomp%ny_local, &
                                nghost=cfg%nghost, &
                                output_precision=trim(cfg%ocean%diag%output_precision), &
                                ierr=ierr)
            else
               call open_stream(state%diag, trim(diag_filename), &
                                px=decomp%px, py=decomp%py, &
                                i_start=decomp%i_start, j_start=decomp%j_start, &
                                nx_global=decomp%nx_global, ny_global=decomp%ny_global, &
                                nx_local=decomp%nx_local, ny_local=decomp%ny_local, &
                                nghost=cfg%nghost, &
                                output_precision=trim(cfg%ocean%diag%output_precision), &
                                ierr=ierr)
            end if
         else
            if (cfg%compress_output) then
               call open_stream(state%diag, trim(diag_filename), &
                                deflate_level=cfg%compress_level, &
                                output_precision=trim(cfg%ocean%diag%output_precision), &
                                ierr=ierr)
            else
               call open_stream(state%diag, trim(diag_filename), &
                                output_precision=trim(cfg%ocean%diag%output_precision), &
                                ierr=ierr)
            end if
         end if
         if (setup_failed(ierr)) return
      end block
#endif
   end subroutine engine_configure_diag

#ifndef RDB_NO_NETCDF
   function run_file_has_frames(filename) result(has_frames)
      !! `diag_file_has_frames` for the one file of the run. Compute rank 0 looks and tells the others:
      !! a rank that looked later could find the file the I/O server is already creating.
      character(len=*), intent(in) :: filename
      logical :: has_frames
      integer :: flag

      flag = 0
      if (comm_env_compute_rank() == 0) flag = merge(1, 0, diag_file_has_frames(filename))
      call bcast(comm_env_compute_comm(), flag, 1, 0)
      has_frames = flag == 1
   end function run_file_has_frames

   subroutine resolve_restart_file(restart_file, mpi_rank, filename, ierr)
      !! The file a warm restart reads. `restart_file` names it when it ends in `.nc`; otherwise it is
      !! a directory, holding either the per-rank files or `restart.nc`, the one file of a run with an
      !! I/O server. A directory with both is refused: which one is newer is not ours to guess.
      character(len=*), intent(in) :: restart_file
      integer, intent(in) :: mpi_rank
      character(len=:), allocatable, intent(out) :: filename
      integer, intent(inout), optional :: ierr
      logical :: has_run_file, has_rank_files

      filename = restart_file
      if (len(restart_file) >= 3) then
         if (restart_file(len(restart_file) - 2:) == ".nc") return
      end if
      inquire (file=trim(output_filename(restart_file, "restart")), exist=has_run_file)
      ! Rank 0's, so that every rank decides the same whatever the decomposition is now.
      inquire (file=trim(output_rank_filename(restart_file, "restart", 0)), exist=has_rank_files)
      if (has_run_file .and. has_rank_files) then
         call fail("[output] restart_file = '"//restart_file//"' holds both restart.nc (one file for the "// &
                   "run) and restart_rank_*.nc (one per rank). Give the path of restart.nc itself, or "// &
                   "move it away to resume from the per-rank files.", ierr, OCEAN_STATUS_ERR_IO)
         return
      end if
      if (has_run_file) then
         filename = output_filename(restart_file, "restart")
      else
         filename = output_rank_filename(restart_file, "restart", mpi_rank)
      end if
   end subroutine resolve_restart_file
#endif

   pure function diag_vgrid_from_name(name) result(vgrid)
      !! Map `[ocean.diag] vgrid` to a `DIAG_VGRID_*` tag; unknown values
      !! fall back to LAYER after schema validation.
      character(len=*), intent(in) :: name
      integer :: vgrid
      select case (trim(name))
      case ("z_fixed")
         vgrid = DIAG_VGRID_Z_FIXED
      case ("sigma")
         vgrid = DIAG_VGRID_SIGMA
      case ("zstar")
         vgrid = DIAG_VGRID_ZSTAR
      case ("density")
         vgrid = DIAG_VGRID_DENSITY
      case default
         vgrid = DIAG_VGRID_LAYER
      end select
   end function diag_vgrid_from_name

   pure function uniform_diag_levels(nz) result(levels)
      !! Return `nz` uniform cumulative fractions for an automatic
      !! sigma / z* output grid.
      integer, intent(in) :: nz
      real(wp) :: levels(max(nz, 1))
      integer :: m, n
      n = max(nz, 1)
      do m = 1, n
         levels(m) = real(m, wp)/real(n, wp)
      end do
   end function uniform_diag_levels

   ! ================================================================
   ! Device placement
   ! ================================================================

   subroutine env_int_or_zero(name, val)
      !! Integer from an environment variable; 0 when unset or unparsable.
      character(len=*), intent(in) :: name
      integer, intent(out) :: val
      character(len=16) :: buf
      character(len=64) :: msg
      integer :: ios

      val = 0
      buf = ""
      call get_environment_variable(name, buf)
      if (len_trim(buf) == 0) return
      read (buf, *, iostat=ios, iomsg=msg) val
      if (ios /= 0) val = 0
   end subroutine env_int_or_zero

   subroutine engine_enter_data(engine, cfg)
      !! Map the ocean state onto the device, then (when `bt_halo > 0`)
      !! allocate + attach the wide-halo BT march-in workspace, then
      !! warm up the device-path halo exchanges (UCX cuda_ipc handle
      !! open, outside any timed region — see `driver_run_ocean`'s
      !! "Content-safety argument" comment, carried over unchanged).
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(in) :: cfg
      integer :: ring_poison_env

      ring_poison_env = 0
      call ocean_state_enter_data(engine%state)
      ! CICE-port ice: the aggregates are not restart state; rebuild them on the device.
      call ice_cice_post_enter(engine%state, engine%grid)
      call engine_ice_load_start(engine)
      engine%state%dyn%bt_halo = cfg%ocean%bt%bt_halo
      engine%state%dyn%bt_work%inhalo_stride = 0
      engine%state%dyn%bt_work%inhalo_poison = 0
      if (cfg%ocean%bt%inhalo_march) then
         ! One substep invalidates one more outer ghost layer, so nghost-1
         ! substeps leave the owned cells exact (see the fast loop).
         engine%state%dyn%bt_work%inhalo_stride = cfg%ocean%bt%inhalo_stride
         if (cfg%ocean%bt%inhalo_stride <= 0) then
            engine%state%dyn%bt_work%inhalo_stride = max(1, engine%grid%nghost - 1)
         end if
         ! Test hook (ghost poison, see `inhalo_poison`); host, once.
         call logger%info("bt inhalo_march ON: stride="// &
                          to_string(engine%state%dyn%bt_work%inhalo_stride)// &
                          " nghost="//to_string(engine%grid%nghost)// &
                          " n_inner="//to_string(cfg%ocean%bt%n_inner))
         call env_int_or_zero("RDB_BT_INHALO_POISON", engine%state%dyn%bt_work%inhalo_poison)
      end if
      if (cfg%ocean%bt%bt_halo > 0) then
         ! Same hook for the wide-halo march-in (see `inhalo_poison`).
         call env_int_or_zero("RDB_BT_INHALO_POISON", engine%state%dyn%bt_work%inhalo_poison)
      end if
      if (cfg%ocean%bt%bt_halo > 0) then
         ! The wide static fields (metrics, f_corner) are taken from their
         ! owners' HOST arrays, final by now (every setup-time host editor --
         ! land mask, closed faces, porous seed, file metrics -- ran before the
         ! map), then copied to the device by the wide enter_data.
         call env_int_or_zero("RDB_BT_RING_POISON", ring_poison_env)
         call ocean_dyn_enable_bt_wide(engine%state%dyn, engine%grid, &
                                       engine%state%metrics, &
                                       engine%state%coriolis_adv%f_corner, &
                                       refresh_widths=engine%state%metrics%use_porous .or. &
                                       engine%state%metrics%use_closed_faces, &
                                       ring_poison=ring_poison_env, &
                                       eta_forcing_on=cfg%ocean%tides%enable .or. &
                                       cfg%ocean%psurf%enable)
      end if

      ! The prognostic exchange is a WARM-UP (it opens the device-path
      ! handles outside any timed region), but it is not content-neutral:
      ! at a step boundary the duplicated seam faces of `u` hold each
      ! tile's own update and the exchange overwrites them.  On a cold
      ! start that is harmless (the seed is seam-consistent); on a warm
      ! restart it rewrote the checkpointed state before the first step.
      ! Skip it there -- the first step's own exchange opens the handles.
      if (.not. engine%warm_restart) then
         call ocean_halo_exchange_ml_state(engine%state%multilayer)
      else
         ! A checkpoint written before the seam-flux refresh existed carries
         ! stale ghost bands in `Q_heat`/`Q_salt`, which KPP/EPBL would read on
         ! the first step after the resume, before the first thermo-step
         ! assembly repairs them.  Device-resident (the periodic wrap kernels
         ! are device kernels on the GPU build), so after the map; a no-op
         ! unless the component set is on.
         call ocean_seam_refresh_surface_flux(engine%state%surface_flux, engine%grid, &
                                              engine%state%bc)
      end if
      if (cfg%ocean%bt%n_inner >= 1) then
         call ocean_halo_bt_group_2d(engine%state%dyn%bt_work%bt_eta, &
                                     engine%state%dyn%bt_work%bt_ubt, &
                                     engine%state%dyn%bt_work%bt_vbt)
         call ocean_halo_face_x(engine%state%dyn%bt_work%bt_ubt)
         if (cfg%ocean%bt%bt_halo > 0) then
            call ocean_halo_bt_group_2d_wide( &
               engine%state%dyn%bt_wide%w_eta, &
               engine%state%dyn%bt_wide%w_ubt, &
               engine%state%dyn%bt_wide%w_vbt, &
               engine%state%dyn%bt_wide%ng_wide)
         end if
      end if

      engine%device_mapped = .true.
   end subroutine engine_enter_data

   ! ================================================================
   ! One outer step
   ! ================================================================

   subroutine engine_refresh_n_inner(engine, dt, t)
      !! Re-derive the barotropic substep count from the LIVE layer thicknesses (`[ocean.bt] dtbt`,
      !! `dtbt_reset_period >= 0`): the domain minimum of `rdb_barotropic_dtbt`'s `dt_max` over wet
      !! cells, reduced across ranks. Period 0 recomputes every call; period `P > 0` on multiples of
      !! `P` and on the first call.
      !!
      !! **Multi-rank.** Each cell's limit reads neighbour `h_layer`, so ghosts enter at every seam.
      !! The defensive refresh below re-exchanges them with the stage-entry sequence, rewriting
      !! identical values. Collective when decomposed. The `min` is exact, hence rank-count
      !! independent.
      type(ocean_engine_t), intent(inout) :: engine
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: t
      integer :: ng, n_new
      real(wp) :: dt_loc, dt_glob

      if (engine%dtbt_reset_period > 0.0_wp) then
         if (t < engine%dtbt_next_t) return
         engine%dtbt_next_t = (floor(t/engine%dtbt_reset_period) + 1.0_wp)* &
                              engine%dtbt_reset_period
      end if
      ng = engine%grid%nghost
      call ocean_halo_exchange_ml_state(engine%state%multilayer)
      call ocean_periodic_wrap_state(engine%grid, engine%state%bc, engine%state%multilayer, &
                                     skip_x=ocean_halo_is_decomposed_x(), &
                                     skip_y=ocean_halo_is_decomposed_y())
      call ocean_fold_wrap_state(engine%grid, engine%state%bc, engine%state%multilayer)
      call bt_dtbt_dt_max(engine%grid%nx_total, engine%grid%ny_total, &
                          size(engine%state%multilayer%h_layer, 3), &
                          ng + 1, ng + engine%grid%nx_phys, ng + 1, ng + engine%grid%ny_phys, &
                          engine%state%multilayer%h_layer, engine%state%metrics%wet_T, &
                          engine%state%metrics%dy_cu_bt, engine%state%metrics%dx_cv_bt, &
                          engine%state%metrics%idxCu, engine%state%metrics%idyCv, &
                          engine%state%metrics%iareaT, engine%state%coriolis_adv%f_corner, &
                          engine%state%dyn%bt_work%g_bt, engine%dtbt_bebt, .true., dt_loc)
      call halo_allreduce_min(dt_loc, dt_glob)
      n_new = bt_dtbt_n_inner(dt, engine%dtbt, dt_glob)
      if (n_new /= engine%n_inner) then
         call logger%info("dtbt: dt_max = "//to_string(dt_glob)//" s at t = "// &
                          to_string(t)//" -> n_inner "//to_string(engine%n_inner)// &
                          " -> "//to_string(n_new))
         engine%n_inner = n_new
      end if
   end subroutine engine_refresh_n_inner

   subroutine engine_step(engine, dt, t, ierr)
      !! Advance one outer step at fixed `dt` and model time `t`.
      !! Updates file forcing, boundary data, and porous areas before
      !! the dyn-core advance. Call `engine_step_ice` next, then
      !! `engine_step_finalize`, which assembles surface fluxes and
      !! advances diagnostics. The caller advances its own clock.
      type(ocean_engine_t), intent(inout) :: engine
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: t
      integer, intent(out), optional :: ierr
         !! `OCEAN_STATUS_ERR_SETUP` for file runoff on land, returned before the ocean is stepped;
         !! absent: `error stop`.

      logical :: delivered

      if (present(ierr)) ierr = OCEAN_STATUS_OK

#ifndef RDB_NO_NETCDF
      call ocean_data_input_update_all(engine%state%data_input, t)
      ! The larger model's ocean at the open edges, on the layers of this step; no-op without a file.
      if (engine%state%obc%any_file) then
         call ocean_obc_input_apply(engine%state%obc, engine%state%data_input, engine%grid, &
                                    engine%state%multilayer, engine%state%barotropic%b, &
                                    engine%state%multilayer%wet_mask, engine%state%bc, t)
      end if
      ! Sea ice beyond the open edges at this time, before anything reads the ice; no-op without an edge file.
      if (engine%state%icec%obc%any_file) then
         call ice_obc_input_apply(engine%state%icec%obc, engine%state%data_input, engine%grid, engine%state%bc, &
                                  engine%state%ice_cgrid%hm, engine%state%ice, t)
      end if
      call ocean_data_forcing_apply(engine%state%data_forcing, engine%state%data_input, &
                                    engine%grid, engine%state%surface_stress, &
                                    engine%state%surface_flux, engine%state%bc, t, &
                                    wet_mask=engine%state%multilayer%wet_mask, &
                                    cover_frac=engine%state%metrics%cover_frac, ierr=ierr)
      if (present(ierr)) then
         if (ierr /= OCEAN_STATUS_OK) return
      end if
      ! JRA55-do-style prescribed atmospheric state (OM3 C2c-2a): a no-op
      ! when `[ocean.atm_forcing] enable = false` (the default).
      ! Order vs `ocean_data_forcing_apply` above does not matter -- both
      ! read the SAME reader brackets `ocean_data_input_update_all` just
      ! refreshed, and neither writes a slot the other reads.
      ! The shortwave is the mean over THIS dynamic step (`[t, t + dt)`); at dt_therm_ratio = N the
      ! N per-step values are averaged by the interval accumulator below, which is the mean over
      ! the thermo interval the flux is applied to.
      call atm_state_update(engine%state%atm, engine%state%data_input, &
                            engine%state%metrics, t, dt)
      ! Chlorophyll -> per-band opacities (no-op unless sw_scheme="manizza05").
      call sw_chl_apply(engine%state%sw_chl, engine%state%data_input, engine%grid, &
                        engine%state%multilayer%wet_mask, engine%state%surface_flux, &
                        engine%state%bc, t)

      ! Ocean bulk-flux consumer (OM3 C2c-3a): no-op unless
      ! `[ocean.bulk_flux] enable = true` (which `validate_config`
      ! requires to travel together with `[ocean.atm_forcing] enable`).
      call bulk_forcing_apply(engine%grid, engine%state%metrics, engine%state%bc, &
                              engine%state%atm, engine%state%multilayer, engine%state%ice, &
                              engine%state%bulk_forcing, engine%state%surface_stress, &
                              engine%state%surface_flux, cgrid=engine%state%ice_cgrid)
      ! WOMBAT-lite gas exchange inputs (wind, open water, pressure) of this step, folded into the running
      ! means of the thermo interval; no-op unless `[ocean.wombatlite] gas_exchange`.
      call ocean_wombatlite_gas_inputs(engine%grid, engine%state%metrics, engine%state%atm, &
                                       engine%state%multilayer, engine%state%bulk_forcing, &
                                       engine%state%wombatlite, dt)
      ! WOMBAT-lite dust iron of this step (reader blend, wet cells, open water), folded into the thermo interval's
      ! mean; no-op unless `[ocean.wombatlite] dust_file`.
      call wombatlite_dust_apply(engine%state%wombatlite, engine%state%data_input, engine%grid, &
                                 engine%state%multilayer%wet_mask, engine%state%bulk_forcing%open_water, t, dt)
      ! Observed landfast ice of this step (reader blend, mask); no-op unless `[ocean.ice_fast] map_file`.
      call ice_fast_input_apply(engine%state%icec%fast, engine%state%data_input, engine%grid, engine%state%bc, &
                                engine%state%ice_cgrid, t)
#endif

      ! Interval-mean treatment (`dt_therm_ratio > 1`): add this step's atmospheric components into
      ! the sums the assembling `engine_step_finalize` turns into means.  No-op otherwise.
      call ocean_surface_flux_accumulate(engine%state%surface_flux)
      ! WOMBAT-lite: step end time (the CO2 series) and the runoff window mean of the thermo interval (the runoff loads);
      ! no-op unless `[ocean.wombatlite] runoff_loads` (the time stamp is harmless).
      call ocean_wombatlite_step_inputs(engine%grid, engine%state%surface_flux, engine%state%wombatlite, t, dt)

      ! `sw_source="q_sw"` consumers (penetration, KPP, EPBL) read the TOTAL
      ! shortwave: this step's open-water `q_sw` plus the ice-transmitted
      ! `sw_ice` (carried from the last thermo window).  No-op otherwise, and
      ! under the interval mean (`accum_on`) `sw_net` is formed at the assembling
      ! finalize from the mean `q_sw` -- the shortwave inside `Q_heat` -- so the
      ! per-step form (and its seam exchange) is skipped.
      if (engine%state%surface_flux%sw_net_stale) then
         ! Resumed at ratio > 1 from a checkpoint without `sw_net`: form it once from this step's
         ! `q_sw + sw_ice` (the checkpoint's `q_sw` is not restart state), then the assembly owns it.
         call ocean_surface_flux_refresh_sw_net(engine%state%surface_flux, at_assembly=.true., &
                                                cover_frac=engine%state%metrics%cover_frac)
         call ocean_seam_refresh_sw_net(engine%state%surface_flux, engine%grid, engine%state%bc)
         engine%state%surface_flux%sw_net_stale = .false.
      end if
      if (.not. engine%state%surface_flux%accum_on) then
         call ocean_surface_flux_refresh_sw_net(engine%state%surface_flux, &
                                                cover_frac=engine%state%metrics%cover_frac)
         ! `q_sw` is a physical-span-only write, `sw_net` was just formed over
         ! the full array, and the boundary-layer schemes read it in the ghost
         ! columns: exchange its seam ghosts (no-op unless `use_components` and `sw_from_qsw`).
         call ocean_seam_refresh_sw_net(engine%state%surface_flux, engine%grid, &
                                        engine%state%bc)
      end if

      call engine%bc_source%update(t, engine%state%bc)

      call ocean_porous_refresh(engine%grid, engine%state%metrics, engine%state%multilayer)

      ! PR-23b: rebuild the ANALYTIC sponge target on the live layer
      ! geometry, once per outer step, beside the porous refresh and
      ! before the dyn step -- so the whole step relaxes toward the
      ! geopotential profile that was asked for rather than toward the
      ! t = 0 layer positions.  No-op unless `[ocean.sponge]
      ! target_source = "linear_z"`, so every other configuration is
      ! bit-identical.
      call ocean_sponge_refresh_target(engine%grid, engine%state%sponge, &
                                       engine%state%multilayer)

      if (engine%dtbt_dynamic) call engine_refresh_n_inner(engine, dt, t)

      ! The assembled surface pressure is rebuilt from its parts once per outer step, before
      ! the seam reads it (`p_surf = (seed | p_surf_atm) + p_ice_load`, full overwrite).  The
      ! bulk forcing wrote `p_surf_atm` on owned cells only, so under `atm_load` its seam ghosts
      ! (periodic wrap, MPI, the tripolar fold: a scalar) are made valid first.  No-op unless
      ! `[ocean.psurf] ice_load` or `atm_load`.
      if (engine%state%surface_flux%atm_load) then
         call ocean_halo_exchange_centre_field(engine%state%surface_flux%p_surf_atm, engine%grid, &
                                               engine%state%bc)
      end if
      call ocean_surface_flux_assemble_p_surf(engine%state%surface_flux)
      ! `[ocean.psurf] obc_inverse_barometer`: land and the ghosts beyond the open edges, on the assembled field.
      if (engine%state%bc%inverse_barometer) then
         call p_surf_open_edges(engine%grid, engine%state%bc, engine%state%metrics%wet_T, engine%state%p_surf%rho0, &
                                engine%state%dyn%bt_work%g_bt, engine%state%surface_flux%p_surf)
      end if

      ! Does THIS step deliver the thermo-cadence fresh-water mass?  Latched BEFORE the dynamics
      ! advance the cadence counter (the delivery is gated on the pre-increment counter in
      ! `ocean_dyn_step_split`); reading it afterwards would name the previous step.
      delivered = engine%state%dyn%enable_thermodynamics .and. engine%state%dyn%is_thermo_step()

      if (engine%n_inner >= 1) then
         call ocean_dyn_step_split(engine%grid, engine%state%metrics, engine%state%dyn, &
                                   engine%state%eos, &
                                   engine%state%coriolis_adv, engine%state%continuity, &
                                   engine%state%pressure_force, engine%state%hvisc, &
                                   engine%state%bdrag, engine%state%surface_stress, &
                                   engine%state%vert_advect, engine%state%hdiff_tracer, &
                                   engine%state%vdiff, engine%state%vmix, &
                                   engine%state%multilayer, dt, engine%n_inner, &
                                   sf=engine%state%surface_flux, &
                                   geo=engine%geo, &
                                   vcoord=engine%state%vcoord, t=t, &
                                   bc=engine%state%bc, sp=engine%state%sponge, &
                                   lateral_mix=engine%state%lateral_mix, &
                                   epbl=engine%state%epbl, kshear=engine%state%kshear, &
                                   mle=engine%state%mle, slopes=engine%state%slopes, &
                                   gm=engine%state%gm, varmix=engine%state%varmix, &
                                   wavespeed=engine%state%wavespeed, &
                                   redi=engine%state%redi, meke=engine%state%meke, &
                                   vmix_tidal=engine%state%vmix_tidal, &
                                   tides=engine%state%tides, &
                                   psurf=engine%state%p_surf, &
                                   td=engine%state%tdrag, &
                                   cav=engine%state%cavity_flux, &
                                   ice_lam_u=engine%state%ice%dync%lam_u, ice_uref_u=engine%state%ice%dync%uref_u, &
                                   ice_lam_v=engine%state%ice%dync%lam_v, ice_uref_v=engine%state%ice%dync%uref_v, &
                                   wl=engine%state%wombatlite)
      else
         call profiler_start("ocean_dyn_step")
         call ocean_dyn_step(engine%grid, engine%state%metrics, engine%state%dyn, engine%state%eos, &
                             engine%state%coriolis_adv, engine%state%continuity, &
                             engine%state%pressure_force, engine%state%hvisc, &
                             engine%state%bdrag, engine%state%surface_stress, &
                             engine%state%vert_advect, engine%state%hdiff_tracer, &
                             engine%state%vdiff, engine%state%vmix, &
                             engine%state%multilayer, dt, sf=engine%state%surface_flux, &
                             geo=engine%geo, &
                             lateral_mix=engine%state%lateral_mix, &
                             epbl=engine%state%epbl, kshear=engine%state%kshear, &
                             slopes=engine%state%slopes, &
                             vmix_tidal=engine%state%vmix_tidal, &
                             bc=engine%state%bc, t=t, td=engine%state%tdrag, &
                             cav=engine%state%cavity_flux, &
                             ice_lam_u=engine%state%ice%dync%lam_u, ice_uref_u=engine%state%ice%dync%uref_u, &
                             ice_lam_v=engine%state%ice%dync%lam_v, ice_uref_v=engine%state%ice%dync%uref_v)
         call profiler_stop("ocean_dyn_step")
      end if
      ! The step delivered the fresh-water mass the ice handed over (`ocean_surface_fw_mass_step`):
      ! the ice's weight follows it now, from the ice state that water came from (see
      ! `engine_ice_load_refresh`).
      if (engine%state%surface_flux%ice_load .and. delivered) call engine_ice_load_refresh(engine)
   end subroutine engine_step

   subroutine engine_ice_load_refresh(engine)
      !! `[ocean.psurf] ice_load`: rebuild the carried ice load
      !! `p_ice_load = g_bt*(rho_i*vice + rho_s*vsno)` (cell means; Campin et al. (2008); Adcroft et
      !! al. (2019)), exchange its seam ghosts, and reassemble `p_surf`.
      !!
      !! Called at the END of `engine_step` for a step that DELIVERED fresh-water mass, and BEFORE
      !! that step's ice step, so the load matches the water it came from. Ice drift is not held
      !! here: the transport adds its own load change on the step it happens, and holding drift
      !! made weak ice sloshing grow into an instability.
      type(ocean_engine_t), intent(inout) :: engine
      if (.not. engine%state%ice%cice%is_init) return
      associate (ice => engine%state%ice)
         call ocean_surface_flux_apply_ice_load(engine%state%surface_flux, ice%vice, ice%vsno, &
                                                ice%cice%p%c%rhoi, ice%cice%p%c%rhos, &
                                                engine%state%dyn%bt_work%g_bt, engine%grid%nghost, &
                                                engine%grid%nx_phys, engine%grid%ny_phys)
      end associate
      call ocean_halo_exchange_centre_field(engine%state%surface_flux%p_ice_load, engine%grid, &
                                            engine%state%bc)
      call ocean_surface_flux_assemble_p_surf(engine%state%surface_flux)
   end subroutine engine_ice_load_refresh

   subroutine engine_ice_load_start(engine)
      !! Configure / warm-restart seed of the ice load, after `ice_cice_post_enter`. A restart
      !! carrying `sf_p_ice_load` (`p_ice_valid`) resumes it unchanged and only reassembles
      !! `p_surf`. A cold start builds it from the initial ice and, with `[ocean.psurf]
      !! ice_load_balance_ic`
      !! (default), thins every layer so the ocean starts in balance with the ice. NEVER on a warm
      !! restart (`engine%warm_restart`): its layers are already balanced, or are the user's.
      type(ocean_engine_t), intent(inout) :: engine
      integer :: nx, ny, nz
      real(wp), allocatable :: p_float(:, :)
      if (.not. engine%state%surface_flux%ice_load) return
      ! Grounded ice (`[ocean.psurf] ice_load_min_column`): the static cap on the floated load, from the
      ! barotropic reference depth, before the first assembly of `p_surf`.
      if (engine%ice_load_min_column > 0.0_wp) then
         call ocean_surface_flux_set_ice_ground(engine%state%surface_flux, engine%state%dyn%bt_work%bt_H_ref, &
                                                engine%state%eos%rho0, engine%state%dyn%bt_work%g_bt, &
                                                engine%ice_load_min_column)
      end if
      if (engine%state%surface_flux%p_ice_valid < 0.5_wp) call engine_ice_load_refresh(engine)
      if (engine%ice_load_balance_ic .and. .not. engine%warm_restart) then
         nx = engine%grid%nx_total
         ny = engine%grid%ny_total
         nz = size(engine%state%multilayer%h_layer, 3)
         ! the water lowered is the FLOATED load (a grounded excess sits on the bed)
         allocate (p_float(nx, ny))
         !$acc enter data create(p_float)
         call ocean_surface_flux_ice_load_floating(engine%state%surface_flux, p_float)
         call p_surf_balance_ic_impl(nx, ny, nz, 1.0_wp/(engine%state%eos%rho0*engine%state%dyn%bt_work%g_bt), &
                                     p_float, engine%state%multilayer%wet_mask, &
                                     engine%state%multilayer%h_layer)
         !$acc exit data delete(p_float)
         deallocate (p_float)
      end if
      call ocean_surface_flux_assemble_p_surf(engine%state%surface_flux)
   end subroutine engine_ice_load_start

   subroutine engine_step_ice(engine, cfg, dt, t, ierr)
      !! Run sea-ice physics when enabled. The CICE-port step runs each
      !! outer step; SIS2 dynamics and stress coupling run per step when
      !! enabled, with transport and thermodynamics at thermo cadence.
      !! Call after `engine_step` and before `engine_step_finalize`, which
      !! assembles the flux components written here. `cfg` supplies
      !! runtime ice options.
      type(ocean_engine_t), intent(inout), target :: engine
      type(config_t), intent(in) :: cfg
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: t
         !! Unused; present for signature symmetry.
      integer, intent(out), optional :: ierr
         !! Present for signature symmetry; no failure path in this
         !! routine sets it today — `ice_transport_step`'s
         !! conservation/positivity check still `error stop`s,
         !! matching the pre-existing driver behaviour verbatim.

      logical :: ice_ok
      integer :: ice_n_trunc
      integer(int64) :: n_trunc_loc, n_trunc_glob
      real(wp), pointer, contiguous :: open_t(:, :)
         !! Where SIS2 ice may exist (`ice_select_mask`).

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. engine%state%ice%enable) return

      ! Scheme select.  The CICE-port ice steps EVERY outer step (the ice step is the outer
      ! step) and owns its own frazil spend, melt potential, dynamics, transport and hand-off:
      ! the SIS2 branch below (thermo-cadence provider call, frazil uptake, SIS2 EVP and
      ! transport) never runs with it.  Only the ocean-side frazil bank fill is shared, on the
      ! ice's own mask: no frazil is banked under an ice shelf.
      if (engine%state%ice%cice%is_init) then
         call profiler_start("ice_frazil")
         if (engine%state%ice_frazil%enable) then
            call ice_frazil_suspended_step(engine%state%ice_frazil, engine%state%multilayer, &
                                           engine%state%eos, dt, engine%state%ice%frazil_heat, &
                                           engine%state%ice%heat_budget_frazil)
         else if (cfg%ocean%ice%frazil_column) then
            call ice_frazil_accumulate_column(engine%grid, engine%state%eos, &
                                              engine%state%multilayer, &
                                              engine%state%ice%frazil_heat, &
                                              engine%state%ice%heat_budget_frazil, &
                                              cfg%ocean%ice%pressure_dependent_frazil, &
                                              cfg%ocean%ice%reclaim_frazil, &
                                              ice_mask=engine%state%ice_cgrid%hm)
         else
            call ice_frazil_accumulate(engine%grid, engine%state%eos, &
                                       engine%state%multilayer, &
                                       engine%state%ice%frazil_heat, &
                                       engine%state%ice%heat_budget_frazil, &
                                       ice_mask=engine%state%ice_cgrid%hm)
         end if
         call profiler_stop("ice_frazil")
         call profiler_start("ice_cice")
         call ice_cice_bind(engine%state, engine%grid)
         call ice_cice_step(dt, engine%state%dyn%is_thermo_step(), engine%state%dyn%outer_step_count)
         call profiler_stop("ice_cice")
         call engine_refresh_temperature_ghosts(engine)
         return
      end if

      ! Sea-ice PR 1/3b/3c: ocean-side frazil accumulation, then (at thermo
      ! cadence) the atmospheric-forcing seam + basal flux + column
      ! thermodynamics + frazil-bank spend, mediated back to the ocean via
      ! the salt/heat couplers.  ice_frazil_accumulate runs on the FINAL
      ! (post-RK2-average, post-ALE-remap) tracer state of the outer step —
      ! clamping inside the RK2 stages would not bound the averaged result —
      ! so T(k=nz) >= T_f(S) holds at every step boundary the ice model
      ! observes.  Beside an ice-shelf cavity the mask leaves covered cells to the shelf melt solve.
      call ice_select_mask(engine%state%ice, engine%state%multilayer%wet_mask, open_t)
      call profiler_start("ice_frazil")
      if (cfg%ocean%ice%frazil_column) then
         call ice_frazil_accumulate_column(engine%grid, engine%state%eos, &
                                           engine%state%multilayer, &
                                           engine%state%ice%frazil_heat, &
                                           engine%state%ice%heat_budget_frazil, &
                                           cfg%ocean%ice%pressure_dependent_frazil, &
                                           cfg%ocean%ice%reclaim_frazil, ice_mask=open_t)
      else
         call ice_frazil_accumulate(engine%grid, engine%state%eos, &
                                    engine%state%multilayer, &
                                    engine%state%ice%frazil_heat, &
                                    engine%state%ice%heat_budget_frazil, ice_mask=open_t)
      end if
      call profiler_stop("ice_frazil")

      ! Sea-ice C-grid EVP dynamics, every outer step (not thermo-cadence gated: EVP is the ice's
      ! own fast/slow split). `ice_evp_step` writes `ice%u_ice/v_ice`, and `ice_ocean_stress_flux`
      ! feeds the drag into the ocean surface stress, so the next momentum step feels it (one step
      ! lag; under bulk forcing `bulk_forcing_apply` first redoes the blend with the new wind).
      ! With `[ocean.ice_dyn] dyn_scheme = "cice_c"` the CICE C-grid EVP replaces the SIS2 call and
      ! its stress blend; the default "sis2_c" takes the branch below, untouched.
      if (engine%state%ice%dynamics .and. engine%state%ice%dync%enable) then
         call profiler_start("ice_evp_c")
         call ice_dyn_c_step(engine%grid, engine%state%metrics, &
                             engine%state%coriolis_adv%f_corner, engine%state%barotropic%b, &
                             engine%state%ice_cgrid, engine%state%ice, engine%state%multilayer, &
                             engine%state%bc, dt, eta_shift=engine%state%dyn%bt_work%bt_tilt_shift)
         call ice_ocean_stress_flux_c(engine%state%metrics, engine%state%surface_stress, engine%state%ice, &
                                      engine%grid, engine%state%bc)
         call profiler_stop("ice_evp_c")
      end if
      if (engine%state%ice%dynamics .and. .not. engine%state%ice%dync%enable) then
         call profiler_start("ice_evp")
         ! PR 36: the CFL bound must use the dt TRANSPORT will actually
         ! consume, not this call's outer `dt` -- EVP runs every outer
         ! step, transport at thermo cadence (`engine%state%dyn%therm_dt(dt)`,
         ! the same bound function the transport call below already uses).
         call ice_evp_step(engine%grid, engine%state%metrics, &
                           engine%state%coriolis_adv%f_corner, &
                           engine%state%ice, engine%state%multilayer, dt, &
                           engine%evp_params, engine%state%bc, &
                           dt_transport=engine%state%dyn%therm_dt(dt), &
                           n_trunc=ice_n_trunc)
         ! The truncation count is per tile; the warning reports the whole
         ! domain.  Exact integer sum, and only when the clip is on (the
         ! count is identically 0 otherwise), so the default costs no
         ! collective.  Gated on the RUN's decomposition, not the job's
         ! rank count (a serial reference inside a multi-rank job).
         if (engine%evp_params%cfl_trunc > 0.0_wp .and. ocean_halo_is_decomposed()) then
            n_trunc_loc = int(ice_n_trunc, int64)
            call halo_allreduce_sum_i8(n_trunc_loc, n_trunc_glob)
            ice_n_trunc = int(n_trunc_glob)
         end if
         if (ice_n_trunc > 0 .and. engine%decomp%rx == 0 .and. engine%decomp%ry == 0) then
            call logger%warning("ice_evp_step: ice velocity CFL-truncated at "// &
                                to_string(ice_n_trunc)//" faces "// &
                                "([ocean.ice] cfl_trunc); the ice dynamics is "// &
                                "unstable or the transport step is too long")
         end if
         ! X5 rides inside: the blended tau pair is seam-refreshed
         ! (exchange -> wrap -> fold) before `stress_mag` and the restart
         ! mirror are taken from it.
         call ice_ocean_stress_flux(engine%state%metrics, engine%state%surface_stress, &
                                    engine%state%ice, engine%grid, engine%state%bc)
         call profiler_stop("ice_evp")
      end if

      ! Sea-ice column driver, at thermo cadence. Post-step, `outer_step_count` has already
      ! incremented, so the rates written here are integrated by one apply in the NEXT window
      ! (one-step lag). Gated on `enable_thermodynamics` too, so the bank is not spent with thermo
      ! off.
      !
      ! MANDATED ORDER: forcing -> basal -> frazil -> column driver -> snowfall -> brine -> heat ->
      ! shortwave -> adjust categories. Frazil precedes the column, which ADDS its net-melt term to
      ! the `salt_flux_diag` that frazil overwrites. Snowfall follows the column (which zeroes
      ! `heat_flux_diag`) and precedes the couplers. The shortwave follows the heat coupler, which
      ! overwrites `Q_heat`. `ice_adjust_categories` runs last and writes no diags.
      if (engine%state%dyn%enable_thermodynamics .and. &
          engine%state%dyn%is_thermo_step()) then
         ! Sea-ice PR 4b: category ice/snow transport + compress_ice,
         ! BEFORE the thermo forcing chain (SIS2 slow sequence:
         ! dynamics+transport, then slow thermo).  Cadence = the thermo step
         ! (the ice slow step); gated on `[ocean.ice] transport` (default
         ! off => byte-identical).
         if (cfg%ocean%ice%transport) then
            call profiler_start("ice_transport")
            call ice_transport_step(engine%grid, engine%state%metrics, &
                                    engine%state%multilayer, &
                                    engine%state%ice, engine%state%dyn%therm_dt(dt), &
                                    cfg%ocean%ice%adv_substeps, cfg%ocean%ice%roll_factor, &
                                    ice_ok, bc=engine%state%bc)
            call profiler_stop("ice_transport")
            if (.not. ice_ok) then
               call logger%error("ice_transport_step: conservation/positivity "// &
                                 "violation (negative mass, orphan snow, or a "// &
                                 "compress-time consistency failure)")
               error stop "ice_transport_step: conservation/positivity violation"
            end if
         end if
         call profiler_start("ice_thermo")
         ! OM3 C2c-3b: once the atmospheric-state provider is live
         ! (`[ocean.atm_forcing] enable`), the ice seam comes from the
         ! prescribed atm fields through the LY09 over-ice bulk
         ! linearisation instead of the scalar restoring knobs -- a
         ! no-op swap bit-identically when atm forcing is off (the
         ! default), since `engine%state%atm%enable` is then `.false.`
         ! and this branch is never taken.
#ifndef RDB_NO_NETCDF
         if (engine%state%atm%enable) then
            call ice_atm_forcing_from_atm(engine%state%ice, engine%state%atm, &
                                          cfg%ocean%bulk_flux)
         else
            call ice_atm_forcing_restoring(engine%state%ice, &
                                           cfg%ocean%ice%air_temp, &
                                           cfg%ocean%ice%restore_lambda, &
                                           cfg%ocean%ice%sw_down, &
                                           cfg%ocean%ice%snowfall)
         end if
#else
         ! No atm-state provider without NetCDF: the restoring filler.
         call ice_atm_forcing_restoring(engine%state%ice, &
                                        cfg%ocean%ice%air_temp, &
                                        cfg%ocean%ice%restore_lambda, &
                                        cfg%ocean%ice%sw_down, &
                                        cfg%ocean%ice%snowfall)
#endif
         call ice_compute_basal_flux(engine%grid, engine%state%eos, &
                                     engine%state%multilayer, engine%state%ice, &
                                     engine%state%dyn%therm_dt(dt))
         ! Melt-potential provider (`frzmlt`, O.1): at thermo cadence, with
         ! the thermo-window step, BEFORE the frazil uptake zeroes the bank
         ! (the bank accumulated over exactly this window, so `bank/dt` is a
         ! rate over the window it was filled in).  Writes only
         ! `ice%melt_potential` / `ice%frzmlt`, debits nothing.  OFF
         ! (hfreeze = -1) => never called.  h_bl: EPBL `mld`, else KPP
         ! `bl_depth`, else none (PP81 only: the fixed hfreeze).
         if (cfg%ocean%ice%hfreeze > 0.0_wp) then
            if (engine%state%epbl%enable .and. allocated(engine%state%epbl%mld)) then
               call ice_melt_potential(engine%grid, engine%state%eos, engine%state%multilayer, &
                                       engine%state%ice%frazil_heat, cfg%ocean%ice%hfreeze, &
                                       engine%state%dyn%therm_dt(dt), &
                                       engine%state%ice%melt_potential, engine%state%ice%frzmlt, &
                                       h_bl=engine%state%epbl%mld, ice_mask=open_t)
            else if (engine%state%vmix%use_kpp .and. allocated(engine%state%vmix%bl_depth)) then
               call ice_melt_potential(engine%grid, engine%state%eos, engine%state%multilayer, &
                                       engine%state%ice%frazil_heat, cfg%ocean%ice%hfreeze, &
                                       engine%state%dyn%therm_dt(dt), &
                                       engine%state%ice%melt_potential, engine%state%ice%frzmlt, &
                                       h_bl=engine%state%vmix%bl_depth, ice_mask=open_t)
            else
               call ice_melt_potential(engine%grid, engine%state%eos, engine%state%multilayer, &
                                       engine%state%ice%frazil_heat, cfg%ocean%ice%hfreeze, &
                                       engine%state%dyn%therm_dt(dt), &
                                       engine%state%ice%melt_potential, engine%state%ice%frzmlt, &
                                       ice_mask=open_t)
            end if
         end if
         call ice_frazil_uptake(engine%grid, engine%state%eos, engine%state%multilayer, &
                                engine%state%ice, engine%state%dyn%therm_dt(dt))
         call ice_thermo_driver_step(engine%grid, engine%state%eos, &
                                     engine%state%multilayer, engine%state%ice, &
                                     engine%state%dyn%therm_dt(dt))
         if (engine%state%ice%has_snowfall) then
            call ice_snowfall_ocean_share(engine%grid, engine%state%ice, &
                                          engine%state%dyn%therm_dt(dt))
         end if
         ! Every contributor above wrote the per-cell flux diags on
         ! PHYSICAL cells; the couplers below copy the FULL array into the
         ! ocean's surface fluxes, whose seam ghosts the ocean reads.
         call ocean_halo_exchange_ice_fluxes(engine%state%ice, engine%grid, engine%state%bc)
         call ice_ocean_brine_flux(engine%state%surface_flux, engine%state%ice)
         call ice_ocean_heat_flux(engine%state%surface_flux, engine%state%ice)
         call ice_ocean_sw_flux(engine%state%surface_flux, engine%state%ice)
         call ice_adjust_categories(engine%grid, engine%state%multilayer, engine%state%ice)
         call profiler_stop("ice_thermo")
         ! X1: the transport compress, the column thermodynamics and the
         ! ITD restore above all write PHYSICAL cells only, and the
         ! category state changes nowhere else — so this one exchange per
         ! thermo window is what keeps the ghosts the next EVP gather and
         ! stress blend read equal to the neighbour's (or, on one rank, to
         ! the periodic partner's) owned cells.
         call ocean_halo_exchange_ice_state(engine%state%ice, engine%grid, engine%state%bc)
         ! D1.6: rebuild the scheme-neutral aggregates (aice/vice/vsno/aice0)
         ! the diag fills, console statistics and bulk forcing read -- the
         ! category state changes only inside this block, and the exchange
         ! above has just made the ghosts the owners', so one device kernel
         ! per thermo window keeps every consumer exact.
         call ice_aggregates_fill(engine%state%ice)
      end if
      call engine_refresh_temperature_ghosts(engine)
   end subroutine engine_step_ice

   subroutine engine_refresh_temperature_ghosts(engine)
      !! Re-fill the temperature's ghost cells after the sea-ice step.
      !!
      !! The frazil kernels warm supercooled water back to the freezing point on PHYSICAL cells
      !! only. The next tracer halo exchange is the stage-entry one, which is after
      !! `vdiff_set_viscous_bbl` has read T and S from both cells of every face. Without this
      !! refresh a seam through frazil-active rows hands that face a stale ghost, so the run depends
      !! on where the seams fall. Exchange, then the north fold. Collective; `ice%enable` is
      !! rank-uniform.
      type(ocean_engine_t), intent(inout) :: engine
      call refresh_tracer_ghosts(engine, engine%state%multilayer%idx_temperature)
      ! The suspended-frazil kernel writes its crystal tracer on physical cells only, too.
      if (engine%state%ice_frazil%enable) call refresh_tracer_ghosts(engine, engine%state%ice_frazil%idx)
   end subroutine engine_refresh_temperature_ghosts

   subroutine refresh_tracer_ghosts(engine, it)
      !! Halo exchange, then the north fold, of tracer `it`. Collective.
      type(ocean_engine_t), intent(inout) :: engine
      integer, intent(in) :: it

      if (it <= 0) return
      call profiler_start("ocean_comms_ml")
      call ocean_halo_centre(engine%state%multilayer%tracers(it)%c, engine%state%multilayer%nz_ml)
      call profiler_stop("ocean_comms_ml")
      if (engine%state%bc%north_fold) then
         call ocean_fold_wrap_centre_flat(engine%grid, engine%state%bc, engine%state%multilayer%tracers(it)%c, &
                                          engine%grid%nx_total, engine%grid%ny_total, &
                                          engine%state%multilayer%nz_ml)
      end if
   end subroutine refresh_tracer_ghosts

   subroutine engine_step_finalize(engine, dt, t, ierr)
      !! Second half of one outer step: derive `Q_heat`/`Q_salt` from
      !! the surface-flux component set (no-op unless
      !! `[ocean.forcing] enable_components`) and, when diagnostics
      !! are configured, run one `ocean_diag_t%step`. Call immediately
      !! after `engine_step` and, when sea ice is enabled,
      !! `engine_step_ice` too — see `engine_step`'s docstring for why
      !! this is a separate call.
      type(ocean_engine_t), intent(inout) :: engine
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: t
         !! Simulation time at the START of the step this finalizes
         !! (the same `t` passed to the matching `engine_step` call) —
         !! `t + dt` is what reaches the diag manager, matching
         !! `driver_run_ocean`'s post-advance `t_current`.
      integer, intent(out), optional :: ierr
      logical :: assembling

      if (present(ierr)) ierr = OCEAN_STATUS_OK

      ! Ice-shelf basal melt (P2b): solve the three-equation interface on
      ! every covered column and fill the OWNED heat_cavity/salt_cavity
      ! components.  MUST precede the assembler, which folds them into
      ! Q_heat/Q_salt.  Same thermo cadence, and a no-op (immediate
      ! return) when [ocean.cavity_melt] enable=false.  With sea
      ! ice it runs after `engine_step_ice`: the ice fills its own
      ! components in open water, the melt fills these under the shelf,
      ! and neither reads the other's.
      call ocean_cavity_flux_step(engine%grid, engine%state%cavity_flux, &
                                  engine%state%metrics, engine%state%multilayer, &
                                  engine%state%eos, engine%state%surface_flux, &
                                  active=engine%state%dyn%enable_thermodynamics &
                                  .and. engine%state%dyn%is_thermo_step(), &
                                  ierr=ierr)
      if (present(ierr)) then
         if (ierr /= OCEAN_STATUS_OK) return
      end if

      ! Melt-only fallback for the boundary-layer `u_*`. With `[ocean.tdrag]` on, the RK2 stage
      ! drivers publish `ss%stress_shelf` from the top drag, and this branch stays out. Otherwise it
      ! re-derives `|tau_top| = rho_0*u_*^2` from the melt slot's `u_*`, which uses the SAME `C_d`
      ! (`[ocean.cavity_melt] cdrag_top` must equal `[ocean.tdrag] cd`). HONEST LIMIT: `cav%ustar`
      ! is refreshed at thermo cadence, so this path lags one outer step. `cav%ustar` is 0 when
      ! uncovered.
      !
      ! A CALL, not an inline `do concurrent`: a loop naming `engine%state%...` would make nvfortran
      ! map the unmapped `engine` and abort. Host-dereference the arrays and pass them to a flat
      ! kernel.
      if (engine%state%cavity_flux%enable .and. .not. engine%state%tdrag%enable) then
         call ocean_surface_stress_set_shelf_from_ustar( &
            engine%state%surface_stress%stress_shelf, &
            engine%state%cavity_flux%ustar, &
            engine%state%surface_stress%rho0, &
            size(engine%state%surface_stress%stress_shelf, 1), &
            size(engine%state%surface_stress%stress_shelf, 2))
      end if

      ! Interval mean (`dt_therm_ratio > 1`): the surface flux assembled here is spent over N*dt,
      ! so it is built from the time mean of the per-step atmospheric components of the interval
      ! (the samples of the `engine_step` calls since the last assembly), not from the last step's
      ! sample; `sw_net` follows from the mean `q_sw`, so it is the shortwave inside `Q_heat`.  Wind
      ! stress stays per-step.  `accum_on` is false at ratio 1: none of this runs.
      assembling = engine%state%dyn%enable_thermodynamics .and. engine%state%dyn%is_thermo_step()
      if (engine%state%surface_flux%accum_on .and. assembling) then
         call ocean_surface_flux_apply_interval_mean(engine%state%surface_flux)
         call ocean_surface_flux_refresh_sw_net(engine%state%surface_flux, at_assembly=.true., &
                                                cover_frac=engine%state%metrics%cover_frac)
         call ocean_seam_refresh_sw_net(engine%state%surface_flux, engine%grid, engine%state%bc)
      end if

      ! Virtual fresh-water salt flux: its ONE writer, right before the
      ! assembler sums it (same thermo cadence).  Owned cells only: nothing
      ! reads the ghosts of `Q_salt`, so no seam exchange (`salt_ice`'s own
      ! exchange in the ice adapters is likewise not needed by any reader; left as is).
      if (engine%state%surface_flux%fw_virtual .or. engine%state%surface_flux%fw_mass) then
         call ocean_surface_flux_fw_virtual_step(engine%grid, engine%state%surface_flux, &
                                                 engine%state%multilayer, &
                                                 active=engine%state%dyn%enable_thermodynamics &
                                                 .and. engine%state%dyn%is_thermo_step(), &
                                                 cover_frac=engine%state%metrics%cover_frac)
      end if

      ! Ice-shelf cover: the assembler is where the atmospheric bands and
      ! the cavity's own heat_cavity/salt_cavity are still separable, so
      ! it is where `1 - cover_frac` is applied — and applying it there
      ! (rather than at apply time) is also what makes the `Q_heat` /
      ! `Q_salt` that KPP and EPBL read for `B_0` the MASKED values.
      ! Runoff is let through to the water under the shelf (`runoff_under_shelf`).
      ! Cavity off ⇒ the original call, byte-identical.
      if (engine%state%metrics%use_cavity) then
         call ocean_surface_flux_assemble(engine%grid, engine%state%surface_flux, &
                                          engine%state%multilayer, &
                                          active=engine%state%dyn%enable_thermodynamics &
                                          .and. engine%state%dyn%is_thermo_step(), &
                                          cover_frac=engine%state%metrics%cover_frac)
      else
         call ocean_surface_flux_assemble(engine%grid, engine%state%surface_flux, &
                                          engine%state%multilayer, &
                                          active=engine%state%dyn%enable_thermodynamics &
                                          .and. engine%state%dyn%is_thermo_step())
      end if

      ! The assembler summed components, some of which a filler wrote on
      ! physical cells only (bulk forcing, data override, the cavity bands): exchange the
      ! ASSEMBLED `Q_heat`/`Q_salt` seam ghosts the boundary-layer schemes
      ! read.  Same thermo cadence; no-op unless `use_components`.
      if (engine%state%dyn%enable_thermodynamics .and. engine%state%dyn%is_thermo_step()) then
         call ocean_seam_refresh_surface_flux(engine%state%surface_flux, engine%grid, &
                                              engine%state%bc)
      end if
      ! The interval's samples are spent: start the next interval empty.
      if (engine%state%surface_flux%accum_on .and. assembling) then
         call ocean_surface_flux_clear_accum(engine%state%surface_flux)
      end if

      if (engine%diag_enabled) then
         ! Surface flux diagnostics: the deposits of this step and the components just assembled.
         ! No-op unless one is requested.  `heat_budget_frazil` is unallocated without sea ice.
         call surface_flux_diag_applied(engine%state%surface_flux, engine%state%multilayer, dt, &
                                        ocean_budget_stage_weight( &
                                        engine%state%dyn%split_scheme == SPLIT_SCHEME_PRED_CORR), &
                                        heat_budget_frazil=engine%state%ice%heat_budget_frazil)
         call surface_flux_diag_components(engine%state%surface_flux, engine%state%multilayer, &
                                           assembling, engine%state%metrics%cover_frac)
         call surface_flux_diag_water_hold(engine%state%surface_flux, assembling)
         ! The state is final for this step, so the density outputs share one set of class depths.
         call profiler_start("ocean_diag_step")
         engine%state%surface_flux%diag_dt_therm = dt*real(engine%state%surface_flux%diag_therm_ratio, wp)
         call diag_density_share_begin()
         call engine%state%diag%step(engine%state, dt, t + dt)
         call diag_density_share_end()
         call profiler_stop("ocean_diag_step")
      end if
   end subroutine engine_step_finalize

   ! ================================================================
   ! Teardown
   ! ================================================================

   subroutine engine_exit_data(engine)
      !! Unwind device residency. Idempotent-adjacent: caller checks
      !! `device_mapped` (mirrors `rdb_handle`'s `ocean_handle_t`).
      type(ocean_engine_t), intent(inout) :: engine

      call ocean_state_exit_data(engine%state)
      call ice_ocean_stress_cleanup()
      ! The shortwave wiring's zero snow-absorption workspace (module-level, device-mapped lazily by the
      ! first CICE-port step): released with the other ice workspaces.
      call ice_sw_wiring_cleanup()
      call ice_cice_unbind()
      call diag_remap_workspace_cleanup()
      ! The shared per-column kernel workspace (`rdb_column_pool`: remap, density targets,
      ! kappa-shear, Redi, GM, wave speed, tidal/BBL mixing, min-thickness, diagnostic remaps).
      call column_pool_cleanup()
      ! The shared whole-field call scratch (`rdb_field_pool`; owners listed in its module header).
      call field_pool_cleanup()
      call density_salinity_cleanup()
      engine%device_mapped = .false.
   end subroutine engine_exit_data

   subroutine engine_teardown(engine)
      !! Close the diag NetCDF stream (if one was opened), release the
      !! process-global ocean-halo and fold-exchange module state, then release host-side
      !! allocations. Call after `engine_exit_data`.
      type(ocean_engine_t), intent(inout) :: engine

#ifndef RDB_NO_NETCDF
      if (engine%diag_enabled) call close_stream(engine%state%diag)
#endif
      call chapman_workspace_cleanup()
      call barotropic_rigid_ice_cleanup()
      call ocean_halo_destroy()
      call ocean_fold_exchange_destroy()
      call engine%geo%destroy()
      call engine%state%destroy()
      if (allocated(engine%staged_h)) deallocate (engine%staged_h)
      if (allocated(engine%staged_u)) deallocate (engine%staged_u)
      if (allocated(engine%staged_v)) deallocate (engine%staged_v)
      if (allocated(engine%staged_tracers)) deallocate (engine%staged_tracers)
      engine%is_setup = .false.
      engine%warm_restart = .false.
   end subroutine engine_teardown

end module rdb_ocean_engine
