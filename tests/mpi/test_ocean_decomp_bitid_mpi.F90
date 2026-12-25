!! Bitwise decomposition test through the production ocean engine.
!! Each launch (1, 2 or 4 ranks) runs a serial reference and each px x py
!! factorisation, comparing owned restart-registry fields and BT eta bitwise;
!! staggered seam faces are checked on both ranks. Selected cases also compare
!! ghost fields, budgets, or checkpoint/resume state, and exercise fault
!! injection and negative controls. Cavity cases check non-vacuous reference
!! signals and face ghosts. Case definitions below are authoritative.
!!
!! Coverage includes closed and open boundaries, spherical and tripolar grids,
!! wet/dry, ice-shelf cavities, windowed file readers, tracer reconstruction,
!! closures, and Winton and CICE sea ice. Tripolar x splits exercise the
!! distributed fold; CICE fold cases use remap transport (upwind is refused).
!! The wet/dry open-edge cases exercise fronts and ghosts, but do not demonstrate
!! positive-definite limiting at an open face.
!!
!! `bth_*` / `bthx_*` compare wide-halo march-in at W=2,4,8 with the serial
!! W=0 reference; eligible cases assert repeated halo exchanges and skip
!! undersized tiles. Tripolar variants cover local and distributed folds.
!!
!! Developer filters: `RDB_BITID_CASES` selects case-label substrings (comma
!! separated); `RDB_BITID_STEPS` and `RDB_BITID_BTH_STEPS` set step counts;
!! `RDB_BITID_BTH_NOCHAIN=1` disables the visc_rem chain. For experimental
!! in-halo march-in, `RDB_BITID_INHALO=1/2/3` enables it on decomposed/both/
!! serial legs respectively; `RDB_BITID_INHALO_STRIDE`, `RDB_BITID_NINNER`,
!! `RDB_BITID_COUNTS` and `RDB_BT_INHALO_POISON` control diagnostics.
#ifdef RDB_ENABLE_MPI
program test_ocean_decomp_bitid_mpi
   use, intrinsic :: iso_fortran_env, only: int32, int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
   use rdb_constants, only: wp, H_VANISHED
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config, BT_HALO_AUTO_SENTINEL
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   use rdb_error_ring, only: error_ring_clear, error_ring_count, error_ring_get
   use rdb_ocean_halo_counters, only: oh_counters_reset, oh_counters_format, oh_counters_get, &
                                      oh_counters_packed
   use rdb_barotropic_substep, only: bt_wide_cycle_len
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_ice, engine_step_finalize, &
                               engine_exit_data, &
                               engine_teardown
   use rdb_ocean_state, only: ocean_state_build_restart_registry, ocean_state_restart_write
   use rdb_ocean_restart, only: restart_registry_t
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles, comm_env_finalize, &
                           comm_env_rank, comm_env_size, comm_env_compute_comm, &
                           comm_env_push_compute_comm, comm_env_pop_compute_comm, &
                           comm_env_compute_rank, comm_env_compute_size
   use pic_mpi_lib, only: comm_t, allreduce, MPI_SUM, MPI_MAX, MPI_MIN
   use rdb_console_stats, only: console_stats_t, conservation_budget_t, console_snapshot_t
   use rdb_ocean_console_stats, only: ocean_console_stats_report
   use rdb_ocean_budgets, only: ocean_budget_stage_weight
   use rdb_ocean_dyn, only: SPLIT_SCHEME_PRED_CORR
   use rdb_ocean_balance_velocity, only: BALANCE_GEOSTROPHIC, ocean_balance_velocity
   use rdb_ocean_reinit, only: ocean_balance_apply
   use rdb_ocean_fold_exchange, only: ocean_fold_exchange_grow_count, ocean_fold_exchange_calls, &
                                      ocean_fold_exchange_calls_reset, ocean_fold_ctx_is_distributed, &
                                      FOLD_CTX_WIDE
   use rdb_wombatlite, only: ocean_wombatlite_source, ocean_wombatlite_sink, ocean_wombatlite_carbonate_verdict
   use rdb_wombatlite_types, only: WL_NTRACER, WL_DIC
   use rdb_ice_cice_hooks, only: ice_cice_bind, ice_cice_step_result, ice_mr_test_skip, &
                                 ICE_SKIP_STRESS_HALO, ICE_SKIP_STATE_HALO, &
                                 ICE_SKIP_FOLD_SIGN, ICE_SKIP_FOLD_PAIR, ICE_SKIP_FOLD_FLUX, ICE_SKIP_IMPL_HALO, &
                                 ICE_SKIP_FAST_HALO
   use rdb_ice_step_cice, only: ice_step_result_t, ICE_STEP_OK, ICE_STEP_FATAL, ICE_STEP_STAGE_FAILED, &
                                ICE_STAGE_OCEAN_IMPORT
   use rdb_ice_transport_seam_comm, only: ice_err_combine_collective, ice_transport_seam_bind_reductions
   use rdb_ice_transport_seam, only: transport_seam_t
   use rdb_ice_ledger_terms, only: ice_lt_ix_state, ice_lt_test_local, ICE_LT_THERM1, ICE_LT_RIDGING
   use rdb_ice_errors, only: ice_err_summary_t, ice_err_reduce, ice_err_set_combine, ice_err_combine_iface, &
                             ICE_ERR_FATAL_MASK, ICE_ERR_NONFINITE, ICE_ERR_TSN_RANGE, ICE_ERR_ITD_SHIFT_RANGE
#ifndef RDB_NO_NETCDF
   use rdb_io_netcdf, only: nc_create_file, nc_close, nc_def_dim, nc_def_var_2d, &
                            nc_def_var_3d, nc_def_var_4d, nc_enddef, nc_put_var_2d, rdb_def_var_1d, &
                            rdb_put_var_1d, output_rank_filename, ensure_directory_exists, &
                            nc_put_att
   use netcdf, only: nf90_put_var
#endif
   implicit none

   integer, parameter :: BTH_NX = 48, BTH_NY = 32, BTH_NINNER = 40
      !! Wide-halo (`bth_*`) cases: global grid and the fixed `n_inner`.
   integer, parameter :: NX_G = 26
   integer, parameter :: NY_G = 18
   integer, parameter :: N_STEPS = 48
   integer, parameter :: SHELF_NX = 15, SHELF_NY = 12
      !! Shelf of the `icecav_*` box cases [cells]: the fronts lie inside a tile on every split.
   integer, parameter :: SHELF_NX_SEAM = 13, SHELF_NY_SEAM = 9
      !! Shelf of the `icecav_*_seam` cases [cells]: the fronts lie ON the 2-rank seams (columns 13 | 14, rows 9 | 10).
   real(wp), parameter :: ICECAV_DX = 20000.0_wp
      !! Cell size of the `icecav_*` box cases [m] (`dx = dy` in `icecav_nml`).
   real(wp), parameter :: COVER_HALF = 0.5_wp
      !! `cover_frac` above this is under the shelf (the ice and ocean cover threshold).
   character(len=*), parameter :: DTBT_FRAC = "-0.84678989"
      !! `dtbt` of the `dtbt_reset*` cases (fraction of the largest stable substep).
   integer, parameter :: WL_GHOST_STEPS = 9
      !! Steps before the direct source + sinking call of the poisoned-ghost leg: odd, so the window of every deferred
      !! ratio (2 and 8) holds at least one folded step (the source refuses an empty window).
   real(wp), parameter :: WL_GHOST_BIG = -1.0e30_wp
      !! The finite poison of the WOMBAT-lite ghost leg (no clamp or `max`/`min` mistakes it for a clean value).
   integer, parameter :: N_CKPT = 25
      !! Checkpoint step of the write/resume leg: odd, so with
      !! `dt_therm_ratio = 2` it lands mid thermo window.
   character(len=*), parameter :: RST_DIR = "bitid_resume_rst"
   real(wp), parameter :: DT = 900.0_wp
   integer, parameter :: MAXF = 160
   character(len=*), parameter :: SG_FILE = "bitid_supergrid.nc"
   character(len=*), parameter :: SGB_FILE = "bitid_supergrid_bth.nc"
      !! Non-periodic lon-lat supergrid on the `bthx_super_*` grid (written by rank 0).
   character(len=*), parameter :: COAST_FILE = "bitid_coast_bathy.nc"
      !! The `bthx_coast_*` bathymetry (land touching the open east edge), rank 0.
   character(len=*), parameter :: BATHY_FILE = "bitid_bathy.nc"
   character(len=*), parameter :: WD_BATHY_FILE = "bitid_wd_bathy.nc"
   character(len=*), parameter :: WDT_BATHY_FILE = "bitid_wdt_bathy.nc"
      !! The `wetdry_tidal_flat` beach (east tidal edge), written by rank 0.
   character(len=*), parameter :: WDO_BATHY_FILE = "bitid_wdo_bathy.nc"
      !! The `wetdry_open_flat` beach (south tidal + east Flather edges), written by rank 0.
      !! The `wetdry_file` case's emergent-shoal bathymetry (written by rank 0).
   character(len=*), parameter :: DRAFT_FILE = "bitid_draft.nc"
   character(len=*), parameter :: DRAFT_FOLD_FILE = "bitid_draft_fold.nc"
      !! Ice drafts of the `cavity_file*` / `cavity_bulk` and the `cavity_*_fold` cases (rank 0).
   character(len=*), parameter :: DRAFT_ICECAV_FOLD_FILE = "bitid_draft_icecav_fold.nc"
      !! A shelf over columns 1..10 of the last three rows only: the columns that mirror them across the fold are open.
   character(len=*), parameter :: ZINIT_FILE = "bitid_zinit.nc"
   character(len=*), parameter :: SSS_FILE = "bitid_sss.nc"
   character(len=*), parameter :: TIDE_FILE = "bitid_tide.nc"
   character(len=*), parameter :: CHL_FILE = "bitid_chl.nc"
   character(len=*), parameter :: ATM_WARM = "bitid_atm_warm.nc"
   character(len=*), parameter :: ATM_COLD = "bitid_atm_cold.nc"
   character(len=*), parameter :: ATM_CRSE = "bitid_atm_coarse.nc"
   character(len=*), parameter :: FW_THIN_CFL = "1.0e-6"
      !! `fw_evap_cfl_limit` of `fw_mass_thin` (ten sigma layers over 300-3000 m): the top layer gives at most
      !! 1e-6 of its thickness (3e-5 m over the 300 m rim), so every evaporating column of the rim passes the rest
      !! down, while the whole stack (>= 3e-4 m) still covers the largest withdrawal (~1.3e-4 m): no column runs dry.
   character(len=*), parameter :: RUNOFF_BASIN = "bitid_runoff_isle.nc"
   character(len=*), parameter :: DUST_FILE = "bitid_dust.nc"
      !! The dust-iron climatology of the `wl_dust` case: 12 monthly records on the basin grid, strongly non-uniform.
   character(len=*), parameter :: DUST_FOLD = "bitid_dust_fold.nc"
      !! The same climatology on the 30 x 24 tripolar cap of `wl_full_fold` / `wl_ice_fw`.
   character(len=*), parameter :: SLAB_REF_FILE = "bitid_slab_ref.nc", SLAB_REF_FOLD = "bitid_slab_ref_fold.nc"
      !! Reference surface fluxes of the `*_slab*_ref` cases: two records over the run, non-uniform.
   character(len=*), parameter :: FAST_FILE = "bitid_fast.nc", FAST_FOLD = "bitid_fast_fold.nc"
   character(len=*), parameter :: SEA_W_FILE = "bitid_sea_w.nc", SEA_E_FILE = "bitid_sea_e.nc", &
                                  SEA_N_FILE = "bitid_sea_n.nc"
      !! The larger model's ocean at the open edges of the `obc_data*` cases.
   character(len=*), parameter :: EDGE_W_FILE = "bitid_edge_w.nc", EDGE_N_FILE = "bitid_edge_n.nc", &
                                  EDGE_FOLD_FILE = "bitid_edge_fold.nc"
      !! Ice beyond the open edges of the `cice_ice_obc_file*` and `cice_ice_fold_obc_file` cases.
      !! Icebergs and a landfast map of the `cice_ice_fast*` cases (basin) and `cice_ice_fold_fast*` (tripolar cap).
   character(len=*), parameter :: TIDE_FOLD = "bitid_tide_fold.nc"
      !! The tidal speed and roughness variance on the tripolar cap (`tidal_files_fold`).
   character(len=*), parameter :: SSS_FOLD = "bitid_sss_fold.nc"
      !! The two-record SSS restoring target on the tripolar cap (`wl_full_fold` / `wl_ice_fw`).
   character(len=*), parameter :: RUNOFF_BASIN_T = "bitid_runoff_isle_t.nc"
      !! The same point sources with record 2 = 3 x record 1 over the whole run (linear in time): the `wl_loads` cases,
      !! whose runoff window mean differs from the closing step's sample.
   character(len=*), parameter :: RUNOFF_FOLD = "bitid_runoff_fold.nc"
   character(len=*), parameter :: RUNOFF_FOLD_W = "bitid_runoff_wrap.nc"
   character(len=*), parameter :: ATM_WARM_LIST = "bitid_atm_warm_files.txt"
   character(len=*), parameter :: ATM_CRSE_LIST = "bitid_atm_coarse_files.txt"
   character(len=*), parameter :: ATM_COLD_LIST = "bitid_atm_cold_files.txt"
   character(len=*), parameter :: ATM_CRSE_COLD = "bitid_atm_coarse_cold.nc"
   character(len=*), parameter :: ATM_CRSE_COLD_LIST = "bitid_atm_coarse_cold_files.txt"
   character(len=*), parameter :: ATM_COLD_T = "bitid_atm_cold_t.nc"
   character(len=*), parameter :: ATM_COLD_T_LIST = "bitid_atm_cold_t_files.txt"
   character(len=*), parameter :: ATM_CRSE_COLD_T = "bitid_atm_coarse_cold_t.nc"
   character(len=*), parameter :: ATM_CRSE_COLD_T_LIST = "bitid_atm_coarse_cold_t_files.txt"
   character(len=*), parameter :: ATM_COLD_B = "bitid_atm_cold_b.nc"
   character(len=*), parameter :: ATM_COLD_B_LIST = "bitid_atm_cold_b_files.txt"
   character(len=*), parameter :: ATM_CRSE_COLD_B = "bitid_atm_coarse_cold_b.nc"
   character(len=*), parameter :: ATM_CRSE_COLD_B_LIST = "bitid_atm_coarse_cold_b_files.txt"
      !! The `_T` files with the records every 4800 s (not 3 h): with the 900 s step, the step
      !! `[t, t + dt)` itself straddles a record edge (4800 is not a multiple of 900), so the
      !! per-step shortwave -- consumed by the ocean at `dt_therm_ratio = 1` and by the ice --
      !! reads the neighbouring record.
      !! Twins of the cold atmospheres whose `rsds` also varies from record to record (and in
      !! longitude): the `cice_ice_bulk_cz*` cases read a different shortwave record in every
      !! 3-hour bucket, so a rank holding the wrong record or the wrong neighbour cannot pass.

   type :: field_t
      !! One compared field: a host copy of the whole local array (2-D
      !! fields are stored with a unit third extent) + its tag.
      character(len=64) :: tag = ""
      real(wp), allocatable :: a(:, :, :)
   end type field_t

   type :: snap_t
      integer :: n = 0
      type(field_t) :: f(MAXF)
      integer :: io = 0, jo = 0, nxl = 0, nyl = 0, ng = 0
      integer :: bt_halo = 0
         !! `[ocean.bt] bt_halo` as `engine_setup` resolved it (AUTO included).
      integer :: ngrow = 0
         !! Mid-run regrows of the fold-exchange buffers (must stay 0).
      integer :: drain_iter = 0
         !! Largest windowed-drain pass count used (0 when the drain never ran).
      integer :: flips(10) = 0
         !! Wet/dry runs: owned-cell flips of `wd_wet_dyn`, sampled once per outer
         !! step, in the seam bands of the shoal -- (wet->dry, dry->wet) x
         !! (i-line band, j-line band, corner box), then (open-edge band, open-edge
         !! band crossed by the orthogonal seam band).  Entries 7-10 are only
         !! counted (and required non-zero) on the open-edge cases.  Zero elsewhere.
      real(wp) :: mvol_max = 0.0_wp, mvol_min = 0.0_wp, dw_max = 0.0_wp, dw_min = 0.0_wp
         !! `freshwater='mass'`: range over the run of the global melt volume
         !! (m^3/step) and of the compensating withdrawal `dw` (m).
      integer :: mvol_nvar = 0, dw_nvar = 0
         !! Number of steps on which each changed (non-vacuity: varying, non-zero).
      integer(int64) :: fw_pd_total = 0_int64
         !! `freshwater='mass'` cases: running count of owned columns that passed an evaporative
         !! withdrawal down the column (the pass-down non-vacuity).
      real(wp) :: fw_net_absmax = 0.0_wp
         !! Largest |`fw_net`| over the owned cells of the last step (host-read, non-vacuity).
      real(wp) :: fw_h_total0 = 0.0_wp, fw_h_total1 = 0.0_wp
         !! Owned-cell sum of the layer thickness at the start and at the end of the run (mass moved).
      integer :: ncav(6) = 0
         !! Cavity non-vacuity counts over the OWNED cells: covered wet, open wet,
         !! grounded, melting, top-drag stress > 0, k_top < nz.
      real(wp) :: tau_cov = 0.0_wp, tau_open = 0.0_wp
         !! Cavity: largest |wind stress| over the owned west/south faces that touch a covered cell
         !! (must be 0) and over the other ones (must not be, under `cavity_bulk*`).
      integer(int64) :: cnt_bt_group = 0_int64, cnt_bt_u = 0_int64, cnt_pk = 0_int64, cnt_c2d = 0_int64, &
                        cnt_fx2 = 0_int64, cnt_fy2 = 0_int64
         !! Halo counters of the run (`bt_group` calls, mid-substep u exchanges,
         !! packed, centre-2D and face-2D exchanges).
      integer(int64) :: cnt_fold_wide = 0_int64
         !! Owner-routed fold groups exchanged on the wide plan (this rank).
      logical :: fold_wide_active = .false.
         !! This rank folds through the wide owner-routed plan (north rank row, `px > 1`).
      real(wp) :: ridge_act = 0.0_wp
         !! Sum over the run of the ridging area-rate magnitude (`dardg1dt`) on the owned cells (CICE-port cases).
      logical :: led_on = .false.
         !! The named-term ice ledger was on in this run (`led` holds its report).
      real(wp), allocatable :: led(:)
         !! The ledger's report at the end of the run: the last closed step's table (state changes, flux terms, sources,
         !! the clip record, the residuals and scales), the cumulative accumulators and the global state totals.  GLOBAL
         !! values: bitwise the same on every rank, every layout and the serial run.
      real(wp) :: ice_tot(3) = 0.0_wp
         !! The console's global ice sums (wet area, ice-covered area, ice volume): EFP-reduced, so they
         !! must be bit-identical between the serial run and every decomposition.
      type(conservation_budget_t) :: bud
         !! Closed-budget mass/salt/heat out+src totals at the final step —
         !! EFP-reduced (`reproducing_sums`, default on), so these must be
         !! bit-identical between the serial reference and every
         !! decomposition on a periodic configuration (see `compare_budget`).
   end type snap_t

   integer :: rank, nprocs, n_fail, total_fail, ic
   character(len=40) :: base
   logical :: wd_edge_e = .false., wd_edge_s = .false.
      !! The wet/dry case under way has an open east / south edge (open-edge flip bands).
   integer :: n_steps_cur = N_STEPS
   integer :: n_ckpt_cur = N_CKPT
      !! Checkpoint step of the resume leg (`N_CKPT`; the windowed deferred case needs a window-aligned one:
      !! the restart writer flushes the tracer window, which a mid-window straight run does not do).
   character(len=16) :: balance_ref = ""
      !! Non-empty: `run_one` calls `ocean_balance_apply` with this `ref_level`
      !! after `engine_enter_data` (the `balance_*` cases).
      !! Steps `run_one` takes; 0 for the `*_t0` labels (compare the seeded IC itself).
   character(len=256) :: case_filter = ""
   integer :: inhalo_mode = 0, inhalo_stride_env = 0, ninner_env = 0
   logical :: bth_ref_leg = .false.
      !! .true. while `case_nml` builds the 1-rank `bt_halo = 0` REFERENCE of a
      !! `bth*` case: every other run of the case (decomposed, and the 1x1 run
      !! of a one-rank launch) carries `bt_halo = W`, so at np = 1 the case
      !! compares `bt_halo = W` against `bt_halo = 0` (the 1-rank identity)
      !! instead of running the same namelist twice.
   integer :: bth_nochain_env = 0, bth_steps_env = 0, bth_poison_env = 0, &
              bth_ring_env = 0
   logical :: psurf_pattern = .false.
      !! Set per case (`bthx_psurfv_*`): `run_one` writes a spatially varying surface
      !! pressure into the engine after setup (no file-free namelist path makes one).
   integer :: case_force = -1
      !! Per-case pinned width: a CASES entry `<label>+w<W>` runs `<label>` with `bt_halo = W` on
      !! every decomposed leg (the 1-rank reference stays AUTO = 0).
   integer :: bt_halo_force = -1
      !! `RDB_BITID_BT_HALO=<w>` (w >= 0): every DECOMPOSED run of a case that leaves
      !! `bt_halo` unset gets `bt_halo = w` instead of AUTO (the 1-rank reference stays
      !! AUTO = 0).  `=0` keeps the per-substep decomposed march covered for the whole
      !! case list now that AUTO runs most cases wide.
      !! `RDB_BITID_BTH_NOCHAIN=1`: the `bth_*` cases run with `visc_rem_chain = .false.`.
   integer :: n_forced_runs = 0, n_forced_ok = 0
      !! Forced-width tally (decomposed runs checked / of those, with steps, that proved the width).
   integer :: n_auto_runs = 0, n_auto_wide = 0, n_auto_cases = 0, n_auto_wide_cases = 0
      !! AUTO tally (decomposed runs of cases that leave `bt_halo` unset):
      !! runs / runs that resolved to a wide halo, then the same per case.
   logical :: where_report = .false.
      !! Set per case (the `bth_*` family): `compare` also prints the `[where]` lines.
   integer :: cur_n_inner = 0
      !! `n_inner` of the case under way (for the `[where]` lines).
   logical :: print_counts = .false.
      !! `RDB_BITID_INHALO` (0 off, 1 decomposed runs only, 2 both, 3 reference only),
      !! `RDB_BITID_INHALO_STRIDE`, `RDB_BITID_NINNER`: in-halo march axes.
      !! `RDB_BITID_CASES`: run only the cases whose name contains this substring.
   type(comm_t) :: comm
   character(len=16), parameter :: SCHEMES(2) = [character(len=16) :: "pred_corr", "ssp_rk2"]
   character(len=*), parameter :: BULK_CDYN = "bulk_flux_ice_cdyn"
   character(len=24), parameter :: CASES(297) = [character(len=24) :: &
                                                 "island_basin", "weno7_pv", "periodic_channel_zstar", &
                                                 "visc_rem_zstar", "periodic_sponge", "open_obc", "obc_clamped_xy", &
                                                 "obc_flather_ns", "spherical", "obc_radiation_sponge", &
                                                 "obc_sponge_east", "closures", "closures_lb", "closures_win", "file_readers", &
                                                 "file_readers_zstar_full", "file_readers_zstar", "sea_ice", &
                                                 "sea_ice_transport", "tripolar", "visc_rem_chain", "sea_ice_fold", &
                                                 "sea_ice_fold_nodyn", "sss_restore", "gm_ebt_struct", "gm_fgnv", &
                                                 "meke_gm_work", "meke_ku_visc", "hvisc_om3_floors", "vmix_no_interior", &
                                                 "redi_cfl_fold", "tidal_files", "tidal_polzin", "bbl_lotw", &
                                                 "tracer_ppm_h3", "body_tide_nodal", "hvisc_kh_points", &
                                                 "diabatic_end", "hvisc_thin_layer", "hvisc_biharm_stress", &
                                                 "balanced_vortex_t0", "balanced_vortex", "balance_rest_t0", &
                                                 "balance_keep_t0", "balance_rest", "drain_ratio", "drain_ratio_h3", &
                                                 "drain_ratio_weno5", "drain_ratio_weno7", "drain_ratio_weno9", &
                                                 "drain_ratio_fold", "drain_ratio_fold_h3", "eulz", "eulz_periodic", &
                                                 "eulz_tripolar", "eulz_epbl_mle", "bulk_flux", "bulk_flux_ice", &
                                                 "bulk_flux_fold", "bulk_flux_sw", "bulk_flux_fw", &
                                                 "bulk_flux_ice_fw", "bulk_flux_bl", "bulk_flux_bl_epbl", &
                                                 "bulk_flux_bl_sw", "bulk_flux_bl_fold", "bulk_flux_bl_ratio2", &
                                                 "manizza", "dtbt_reset", "dtbt_reset_period", "sea_ice_cdyn", &
                                                 "sea_ice_cdyn_rev", "sea_ice_cdyn_island", "sea_ice_cdyn_fold", &
                                             "sea_ice_cdyn_edge", "cice_ice", "cice_ice_expl", "cice_ice_wall", "cice_ice_island", &
                                                 "cice_ice_bulk", "cice_ice_bulk_sw", "cice_ice_sph", "cice_ice_lat", &
                                              "cice_ice_upwind", "cice_ice_pp", "cice_ice_r1", "cice_ice_epbl", "cice_ice_frazil", &
                                                 "cice_ice_led", "cice_ice_island_led", "cice_ice_r1_led", &
                                                 "cice_ice_fold", "cice_ice_fold_edge", "cice_ice_bulk_fold", &
                                                 "cice_ice_fold_led", "cice_ice_frzsus", "cice_ice_fold_frz", &
                                                 "cavity_zfixed", "cavity_sigma", &
                                                 "cavity_sigma_ratio2", "cavity_gall", "cavity_melt_only", &
                                                 "cavity_periodic", "cavity_combo", "wetdry_shoal", &
                                                 "wetdry_periodic", "wetdry_file", "chapman_obc", "obc_epbl", &
                                                 "wetdry_tidal_flat", "wetdry_open_flat", "bth_seamount_w2", &
                                                 "bth_seamount_w4", "bth_seamount_w8", "bth_seamount_w2_b0", &
                                                 "bth_seamount_w4_b0", "bth_seamount_w8_b0", "bth_channel_w2", &
                                                 "bth_channel_w4", "bth_channel_w8", "bth_channel_w2_b0", &
                                                 "bth_channel_w4_b0", "bth_channel_w8_b0", "bth_spherical_w2", &
                                                 "bth_spherical_w4", "bth_spherical_w8", "bth_spherical_w2_b0", &
                                                 "bth_spherical_w4_b0", "bth_spherical_w8_b0", "bthx_flather_w4", &
                                                 "bthx_flather_w8", "bthx_flather_w4_b0", "bthx_flather_w8_b0", &
                                                 "bthx_island_w4", "bthx_island_w8", "bthx_island_w4_b0", &
                                                 "bthx_island_w8_b0", "bthx_coast_w4", "bthx_coast_w8", &
                                                 "bthx_coast_w4_b0", "bthx_ffull_w4", "bthx_ffull_w8", &
                                                 "bthx_tidal_w4", "bthx_tidal_w8", "bthx_tides_w4", "bthx_tides_w8", &
                                                 "bthx_psurf_w4", "bthx_psurfv_w4", "bthx_psurfv_w8", &
                                                 "bthx_nochain_w4", "bthx_nochain_w8", "bthx_chain_w4", &
                                                 "bthx_chain_w8", "bthx_subdrag_w4", "bthx_subdrag_w8", &
                                                 "bthx_drgwave_w4", "bthx_drgwave_w8", "bthx_sal_w4", "bthx_sal_w8", &
                                                 "bthx_dtbtinit_w4", "bthx_dtbtinit_w8", "bthx_nomaskwall_w4", &
                                                 "bthx_nozeta_w4", "bthx_super_w4", "bthx_super_w8", &
                                                 "bthx_porous_w4", "bthx_porous_w8", "bthx_zfixed_w4", &
                                                 "bthx_zfixed_w8", "cavity_mass", "cavity_mass_comp", &
                                                 "cavity_mass_ctsa", &
                                                 "perx_open_south", "perx_clamped_south", "pery_open_west", &
                                                 "perxy_fplane", "bthx_perxo_w4", "bthx_perxo_w8", "bthx_perxc_w4", &
                                                 "bthx_perxc_w8", "bthx_peryo_w4", "bthx_perxy_w4", "bth_trip_w2", &
                                                 "bth_trip_w4", "bth_trip_w8", "bth_trip_w4_b0", "bth_trip_w8_b0", &
                                                 "bthx_tripsea_w4", "bthx_tripsea_w8", "bthx_tripsea_w4_b0", &
                                                 "bthx_trip_tides_w4", "bthx_trip_porous_w4", "bthx_trip_zfixed_w4", &
                                                 "wave_drag_rough", "wave_drag_rough_periodic", "bulk_flux_fw_mass", &
                                                 "bulk_flux_fw_mass_fold", "fw_mass_deferred", &
                                                 "fw_mass_deferred_nowin", "fw_mass_thin", "runoff_mass", &
                                                 "runoff_mass_fold", "runoff_river", "runoff_river_fold", &
                                                 "cice_ice_fw_mass", "cice_ice_fw_mass_fold", "cice_ice_fw_mass_led", &
                                                 "cice_ice_fwm_rigid", "cice_ice_fwm_rigid_fold", &
                                                 "cice_ice_fw_mass_bfold", "cice_ice_bulk_cz", &
                                                 "cice_ice_bulk_cz_fold", "cice_ice_bulk_cz_s", &
                                                 "cice_ice_bulk_cz_s_fold", "cice_ice_fast", &
                                                 "cice_ice_fast_map", "cice_ice_fast_force", &
                                                 "cice_ice_fold_fast", "cice_ice_fold_fastmap", &
                                                 "cice_ice_fold_fastforce", &
                                                 "cice_ice_obc", "cice_ice_obc_led", "cice_ice_obc_fast", &
                                                 "cice_ice_fw_mass_obc", "cice_ice_fold_obc_led", &
                                                 "cice_ice_obc_file_led", "cice_ice_fold_obc_file", &
                                                 "obc_data", "obc_data_orlanski", "obc_data_periodic", &
                                                 "sea_ice+w2", "sea_ice+w4", &
                                                 "sea_ice_transport+w2", "sea_ice_transport+w4", &
                                                 "sea_ice_transport+w8", "sea_ice_fold+w2", "sea_ice_fold+w4", &
                                                 "sea_ice_fold_nodyn+w2", "sea_ice_fold_nodyn+w4", &
                                                 "bulk_flux_ice+w4", "uneven_x", "perturb_temp_tripolar", &
                                                 "cavity_file", "cavity_file_zfixed", "cavity_sigma_fold", &
                                                 "cavity_zfixed_fold", "cavity_melt_only_fold", &
                                                 "cavity_mass_fold", "cavity_mass_comp_fold", "cavity_bulk", &
                                                 "cavity_bulk_fold", "cavity_obc_open", "cavity_obc_orlanski", &
                                                 "cavity_obc_clamped", "cavity_obc_chapman", &
                                                 "cavity_obc_sponge", "cavity_obc_zfixed", &
                                                 "wl_transport", "wl_transport_fold", "passive_fw", "passive_fw_fold", &
                                                 "wl_sources", "wl_sources_fold", "wl_sources_epbl", &
                                                 "wl_sources_instage", &
                                                 "wl_sink", "wl_sink_instage", &
                                                 "wl_gasex", "wl_gasex_instage", "wl_gasex_ice", &
                                                 "wl_loads", "wl_loads_instage", &
                                                 "wl_dust", &
                                                 "wl_full", "wl_full_fold", "wl_ice", &
                                                 "wl_ice_fw", &
                                                 "cavity_sigma_exact_face", &
                                                 "bulk_flux_ice_cdyn", "bulk_flux_ice_cdyn_fold", "bulk_flux_ice_fold", &
                                                 "icecav_cice", "icecav_cice_seam", &
                                                 "icecav_sis2", "icecav_sis2_seam", "icecav_cice_per", "icecav_sis2_per", &
                                                 "icecav_cice_fold", "icecav_sis2_fold", &
                                                 "tidal_files_periodic", "tidal_files_fold", &
                                                 "bulk_flux_slab", "bulk_flux_slab_fold", "cice_ice_bulk_slab", &
                                                 "bulk_flux_slab_ref", "bulk_flux_slab_fold_ref", "cice_ice_bulk_slab_ref"]

   call comm_env_init()
   call comm_env_setup_roles(.false.)
   rank = comm_env_rank()
   nprocs = comm_env_size()
   comm = comm_env_compute_comm()
   n_fail = 0
#ifndef RDB_NO_NETCDF
   if (rank == 0) call write_input_files()
   call comm%barrier()
#endif

   ! Dev filter: RDB_BITID_CASES=<substring> runs only matching case labels.
   call get_environment_variable("RDB_BITID_CASES", case_filter)
   call env_int("RDB_BITID_INHALO", inhalo_mode)
   call env_int("RDB_BITID_INHALO_STRIDE", inhalo_stride_env)
   call env_int("RDB_BITID_NINNER", ninner_env)
   call env_int("RDB_BITID_BTH_NOCHAIN", bth_nochain_env)
   call env_int("RDB_BITID_BTH_STEPS", bth_steps_env)
   call env_int("RDB_BITID_BT_HALO", bt_halo_force)
   call env_int("RDB_BT_INHALO_POISON", bth_poison_env)
   call env_int("RDB_BT_RING_POISON", bth_ring_env)
   block
      integer :: pc
      pc = 0
      call env_int("RDB_BITID_COUNTS", pc)
      print_counts = pc /= 0
   end block
   do ic = 1, size(CASES)
      if (len_trim(case_filter) > 0) then
         if (.not. case_selected(trim(CASES(ic)), trim(case_filter))) cycle
      end if
      ! `<label>+w<W>`: the same case with a pinned width (see `case_force`).
      block
         integer :: pw
         character(len=1) :: wch
         pw = index(CASES(ic), "+w")
         case_force = -1
         base = trim(CASES(ic))
         if (pw > 0) then
            wch = CASES(ic) (pw + 2:pw + 2)
            read (wch, '(i1)') case_force
            base = CASES(ic) (1:pw - 1)
         end if
      end block
#ifdef RDB_NO_NETCDF
      if (base == "file_readers" .or. &
          base == "file_readers_zstar_full" .or. &
          base == "sss_restore" .or. &
          base == "wetdry_file" .or. &
          base == "manizza" .or. &
          base == "wetdry_tidal_flat" .or. &
          base == "wetdry_open_flat" .or. &
          index(base, "wl_loads") == 1 .or. base == "wl_dust" .or. index(base, "passive_fw") == 1 .or. &
          index(base, "wl_full") == 1 .or. index(base, "wl_ice") == 1 .or. &
          index(base, "tidal_files") == 1 .or. &
          base == "tidal_polzin" .or. &
          index(base, "bulk_flux") == 1 .or. index(base, "cice_ice_bulk") == 1 .or. &
          index(base, "cice_ice_fast") == 1 .or. index(base, "cice_ice_fold_fast") == 1 .or. &
          base == "cice_ice_obc_fast" .or. index(base, "cice_ice_obc_file") == 1 .or. &
          base == "cice_ice_fold_obc_file" .or. index(base, "obc_data") == 1 .or. &
          index(base, "cavity_file") == 1 .or. index(base, "cavity_bulk") == 1 .or. &
          (index(base, "cavity_") == 1 .and. index(base, "_fold") > 0) .or. &
          (index(base, "icecav_") == 1 .and. index(base, "_fold") > 0) .or. &
          base == "file_readers_zstar") cycle
#endif
      ! eulerian_z refuses pred_corr (validate_config): ssp_rk2 only.
      if (base(1:4) /= "eulz") &
         call run_case(base, trim(SCHEMES(1)))
      ! diabatic_first = .false. is refused under ssp_rk2 (validate_config).
      ! (drain_ratio_h3 pins it too.)
      if (base == "diabatic_end" .or. base == "drain_ratio_h3" .or. &
          base == "bulk_flux_bl_ratio2" .or. base == "fw_mass_deferred" .or. &
          base == "fw_mass_deferred_nowin" .or. &
          base == "cice_ice_fw_mass_bfold" .or. &
          base == "cice_ice_bulk_cz" .or. base == "cice_ice_bulk_cz_fold" .or. &
          base == "drain_ratio_fold_h3" .or. base == "wl_transport" .or. &
          base == "wl_transport_fold" .or. base == "wl_sources" .or. &
          base == "wl_sources_fold" .or. base == "wl_sources_epbl" .or. &
          base == "wl_sources_instage" .or. base == "wl_sink" .or. base == "wl_sink_instage" .or. &
          base == "wl_gasex" .or. base == "wl_gasex_instage" .or. base == "wl_gasex_ice" .or. &
          base == "wl_loads" .or. base == "wl_loads_instage" .or. base == "wl_dust" .or. &
          index(base, "wl_full") == 1 .or. index(base, "wl_ice") == 1) cycle
      call run_case(base, trim(SCHEMES(2)))
   end do

   ! A filter that selects nothing would run zero cases and report PASSED, and an expected-failure
   ! leg (WILL_FAIL-style) would then read the miss as its expected failure.  Every comma-list item
   ! must select a case or a case-independent fence that runs on THIS rank count; a miss prints the
   ! item and fails, and the legs that expect a mismatch reject this message (CMake
   ! FAIL_REGULAR_EXPRESSION "matches no case").
   if (len_trim(case_filter) > 0) then
      block
         integer :: p0, p1, jc
         logical :: hit
         p0 = 1
         do while (p0 <= len_trim(case_filter))
            p1 = index(case_filter(p0:len_trim(case_filter)), ",")
            if (p1 == 0) then
               p1 = len_trim(case_filter) + 1
            else
               p1 = p0 + p1 - 1
            end if
            if (p1 > p0) then
               hit = .false.
               do jc = 1, size(CASES)
                  if (index(trim(CASES(jc)), case_filter(p0:p1 - 1)) > 0) hit = .true.
               end do
               ! fences: `cice_faults` by exact name, the other cice fences by any "cice" item (all need >= 2 ranks);
               ! the grounded-cavity refusal probe by exact name (any rank count)
               if (nprocs >= 2 .and. (case_filter(p0:p1 - 1) == "cice_faults" .or. index(case_filter(p0:p1 - 1), "cice") > 0)) &
                  hit = .true.
               if (case_filter(p0:p1 - 1) == "cavity_grounded_refused") hit = .true.
               if (.not. hit) then
                  if (rank == 0) write (*, '(a,i0,a)') "FAIL: RDB_BITID_CASES item '"//case_filter(p0:p1 - 1)// &
                     "' matches no case and no fence on ", nprocs, " rank(s)"
                  n_fail = n_fail + 1
               end if
            end if
            p0 = p1 + 1
         end do
      end block
   end if

   case_force = -1   ! the case-independent fences below run at AUTO (a `+w<W>` case must not leak its width)
   if (nprocs >= 2 .and. (len_trim(case_filter) == 0 .or. has_item(trim(case_filter), "cice_faults") .or. &
                          index(trim(case_filter), "cice") > 0)) call check_cice_faults()
#ifndef RDB_NO_NETCDF
   ! (the cases read the prescribed-atmosphere, runoff, SSS and dust files)
   if (nprocs >= 2 .and. (len_trim(case_filter) == 0 .or. index(trim(case_filter), "wl_") > 0)) then
      call check_wl_ghost_free()
      call check_wl_carbonate_fault()
   end if
#endif
   if (nprocs >= 2 .and. (len_trim(case_filter) == 0 .or. index(trim(case_filter), "cice") > 0)) call check_cice_fences()
   if (nprocs >= 2 .and. (len_trim(case_filter) == 0 .or. index(trim(case_filter), "cice") > 0)) call check_cice_ledger_poison()
#ifndef RDB_NO_NETCDF
   if (nprocs >= 2 .and. (len_trim(case_filter) == 0 .or. index(trim(case_filter), "icecav") > 0)) then
      call check_icecav_restart_refusal("icecav_cice")
      call check_icecav_restart_refusal("icecav_sis2")
   end if
#endif
   ! The WILL_FAIL poison legs (cycle-break `RDB_BT_INHALO_POISON >= 2000`,
   ! north-ring liveness `RDB_BT_RING_POISON /= 0` on `bth_trip_w4`) must fail
   ! through their own case's mismatch, not through an unrelated fence check:
   ! skip the case-independent fences there.  The plain legs still run them.
   if (nprocs >= 2 .and. bth_poison_env < 2000 .and. bth_ring_env == 0) then
      call check_single_rank_fences()
      call check_balance_fold_refusal()
   end if
   if (len_trim(case_filter) == 0 .or. has_item(trim(case_filter), "cavity_grounded_refused")) &
      call check_cavity_grounded_refusal()

   if (nprocs > 1 .and. n_auto_runs > 0 .and. rank == 0) then
      write (*, '(a,i0,a,i0,a,i0,a,i0,a)') "AUTO bt_halo: ", n_auto_wide, " of ", n_auto_runs, &
         " decomposed runs resolved to a wide halo (", n_auto_wide_cases, " of ", n_auto_cases, " cases)"
   end if
   if (nprocs > 1 .and. bt_halo_force >= 0 .and. rank == 0) &
      write (*, '(a,i0,a,i0,a,i0)') "forced bt_halo = ", bt_halo_force, ": ", n_forced_ok, " of ", n_forced_runs
   if (nprocs > 1 .and. bt_halo_force >= 0 .and. len_trim(case_filter) == 0 .and. n_forced_ok < 100) then
      if (rank == 0) write (*, '(a,i0)') "FAIL: the forced-width gate is vacuous, runs = ", n_forced_ok
      n_fail = n_fail + 1
   end if
   if (nprocs > 1 .and. bt_halo_force < 0 .and. len_trim(case_filter) == 0 .and. n_auto_wide_cases < 10) then
      if (rank == 0) write (*, '(a,i0)') "FAIL: the AUTO gate is vacuous, wide-halo cases = ", n_auto_wide_cases
      n_fail = n_fail + 1
   end if
   call comm%barrier()
   total_fail = n_fail
   call allreduce(comm, total_fail, MPI_SUM)
   if (rank == 0) then
      if (total_fail > 0) then
         write (*, '(a,i0,a,i0,a)') "test_ocean_decomp_bitid_mpi: ", total_fail, &
            " check(s) FAILED (nprocs=", nprocs, ")"
      else
         write (*, '(a,i0,a)') "test_ocean_decomp_bitid_mpi: all checks PASSED (nprocs=", &
            nprocs, ")"
      end if
   end if
   call comm_env_finalize()
   if (total_fail > 0) error stop 1

contains

   pure function str_merge(tsource, fsource, mask) result(r)
      !! Character `merge` as a function call: ifx 2026.1 hits an internal
      !! compiler error (#5623) on a character `merge` inside a `//`
      !! expression in a file with offload constructs.
      character(len=*), intent(in) :: tsource, fsource
      logical, intent(in) :: mask
      character(len=:), allocatable :: r
      if (mask) then
         r = tsource
      else
         r = fsource
      end if
   end function str_merge

   pure function case_selected(label, filter) result(sel)
      !! True iff `label` contains any comma-separated item of `filter`.
      character(len=*), intent(in) :: label, filter
      logical :: sel
      integer :: p0, p1

      sel = .false.
      p0 = 1
      do while (p0 <= len(filter))
         p1 = index(filter(p0:), ",")
         if (p1 == 0) then
            p1 = len(filter) + 1
         else
            p1 = p0 + p1 - 1
         end if
         if (p1 > p0) then
            if (index(label, filter(p0:p1 - 1)) > 0) sel = .true.
         end if
         p0 = p1 + 1
      end do
   end function case_selected

   pure function has_item(filter, name) result(has)
      !! True iff `name` is exactly one of the comma-separated items of `filter`.
      character(len=*), intent(in) :: filter, name
      logical :: has
      integer :: p0, p1

      has = .false.
      p0 = 1
      do while (p0 <= len(filter))
         p1 = index(filter(p0:), ",")
         if (p1 == 0) then
            p1 = len(filter) + 1
         else
            p1 = p0 + p1 - 1
         end if
         if (filter(p0:p1 - 1) == name) has = .true.
         p0 = p1 + 1
      end do
   end function has_item

   subroutine env_int(name, val)
      character(len=*), intent(in) :: name
      integer, intent(inout) :: val
      character(len=32) :: buf
      character(len=64) :: msg
      integer :: ios, v
      buf = ""
      call get_environment_variable(name, buf)
      if (len_trim(buf) == 0) return
      read (buf, *, iostat=ios, iomsg=msg) v
      if (ios == 0) val = v
   end subroutine env_int

   pure logical function is_bth_case(label)
      !! The wide-halo (`bt_halo`) axis: `bth_<geometry>_w<W>[_b0]`, plus the
      !! `bthx_*` cases (Flather open edge, land in the wide band).
      character(len=*), intent(in) :: label
      is_bth_case = index(label, "bth_") == 1 .or. index(label, "bthx_") == 1
   end function is_bth_case

   pure integer function bth_width(label)
      !! `W` of a `bth_*` label (the digit after `_w`).
      character(len=*), intent(in) :: label
      integer :: p
      p = index(label, "_w")
      bth_width = 0
      if (p > 0) read (label(p + 2:p + 2), '(i1)') bth_width
   end function bth_width

   pure integer function bth_width_eff(label)
      !! The width the engine actually marches: `bt_halo` rounded DOWN to an
      !! even number (`bt_halo - mod(bt_halo, 2)`).  Tile-fit and cadence rules
      !! use this, not the label's `W`.
      character(len=*), intent(in) :: label
      bth_width_eff = bth_width(label) - mod(bth_width(label), 2)
   end function bth_width_eff

   pure integer function bth_fold_extra(label)
      !! The tripolar `bth*` cases need tiles of at least nghost + W + 1 cells
      !! (the fold reads W + nghost rows below the fold line / mirror columns).
      character(len=*), intent(in) :: label
      bth_fold_extra = 0
      if (is_bth_case(label) .and. index(label, "_trip") > 0) bth_fold_extra = 1
   end function bth_fold_extra

   pure logical function bth_b0(label)
      character(len=*), intent(in) :: label
      bth_b0 = len(label) > 3
      if (bth_b0) bth_b0 = label(len(label) - 2:) == "_b0"
   end function bth_b0

   pure integer function case_nx(label)
      !! Global x extent of the cases that take a pinned width (tile-fit skip only).
      character(len=*), intent(in) :: label
      case_nx = merge(30, NX_G, index(label, "fold") > 0 .or. index(label, "tripolar") > 0)
   end function case_nx

   pure integer function case_ny(label)
      character(len=*), intent(in) :: label
      case_ny = merge(24, NY_G, index(label, "fold") > 0 .or. index(label, "tripolar") > 0)
   end function case_ny

   pure integer function forced_width()
      !! The width the decomposed legs of the case under way are pinned to, or -1 for AUTO.
      forced_width = merge(case_force, bt_halo_force, case_force >= 0)
   end function forced_width

   pure function splice_first(str, key, new) result(r)
      !! `str` with the first occurrence of `key` replaced by `new` (unchanged if absent).
      character(len=*), intent(in) :: str, key, new
      character(len=:), allocatable :: r
      integer :: k
      k = index(str, key)
      if (k == 0) then
         r = str
      else
         r = str(1:k - 1)//new//str(k + len(key):)
      end if
   end function splice_first

   pure function itoa(i) result(r)
      integer, intent(in) :: i
      character(len=:), allocatable :: r
      character(len=16) :: b
      write (b, '(i0)') i
      r = trim(b)
   end function itoa

   recursive function case_nml(label, scheme, px, py) result(nml)
      !! The input of one case on a px x py process grid.
      character(len=*), intent(in) :: label, scheme
      integer, intent(in) :: px, py
      character(len=:), allocatable :: nml, ks_extra
      character(len=*), parameter :: NL = new_line("a")
      character(len=16) :: spx, spy, snx, sny, sng, snz
      character(len=:), allocatable :: common, bt_extra, bt_head, ice_dyn, hv_extra, drain_extra, sph_bc
      character(len=16) :: rad_earth_s, wind_s, wind_y_s
      character(len=40) :: vortex_balance
      character(len=8) :: sponge_w, sponge_e
      character(len=64) :: wl
      character(len=40) :: sal_s
      character(len=40) :: f_runoff, f_sss, f_dust
      logical :: no_chain

      if (label == "bulk_flux_slab_ref" .or. label == "bulk_flux_slab_fold_ref" .or. label == "cice_ice_bulk_slab_ref") then
         ! The slab driven by the fluxes minus a reference read per rank from a model-grid file.
         nml = case_nml(label(1:len_trim(label) - 4), scheme, px, py)//'flux_reference = "file"'//NL
         if (index(label, "_fold") > 0) then
            nml = nml//'shf_ref_file = "'//SLAB_REF_FOLD//'"'//NL//'evap_ref_file = "'//SLAB_REF_FOLD//'"'//NL
         else
            nml = nml//'shf_ref_file = "'//SLAB_REF_FILE//'"'//NL//'evap_ref_file = "'//SLAB_REF_FILE//'"'//NL
         end if
         return
      end if
      if (label == "bulk_flux_slab" .or. label == "bulk_flux_slab_fold" .or. label == "cice_ice_bulk_slab") then
         ! The slab atmosphere, carried by the wind: its sub-step count, the exchange of its two fields and of the
         ! wind, and the vector fold.  `bulk_flux_slab`: the lon-lat periodic-x basin; `_fold`: the tripolar cap;
         ! `cice_ice_bulk_slab`: the periodic channel with the CICE-port ice.
         if (label == "bulk_flux_slab") nml = case_nml("bulk_flux_bl", scheme, px, py)
         if (label == "bulk_flux_slab_fold") nml = case_nml("bulk_flux_bl_fold", scheme, px, py)
         if (label == "cice_ice_bulk_slab") nml = case_nml("cice_ice_bulk", scheme, px, py)
         nml = nml//"[ocean.atm_slab]"//NL//"enable = true"//NL//"height = 200.0"//NL
         return
      end if
      if (label == "wl_full" .or. label == "wl_full_fold" .or. label == "wl_ice" .or. label == "wl_ice_fw") then
         ! WOMBAT-lite combined, on the deferred OM3 interval order (pred_corr, `diabatic_first = false`): the
         ! light + ecosystem sources (q_sw shortwave, KPP depth), sinking with the sediment pools and burial, air-sea
         ! CO2 / O2 exchange on the prescribed wind and pressure, the virtual no3 / dic / alk fluxes tied to the file
         ! SSS restoring, calendar-mode dust iron, and 11 requested diagnostics. `wl_full`: the lon-lat periodic-x
         ! basin, real fresh-water mass, ramped runoff loads; `wl_full_fold`: the tripolar cap (`px > 1` too; static
         ! runoff, fold-grid SSS and dust files); `wl_ice`: CICE-port ice on the cold basin, no fresh-water mass;
         ! `wl_ice_fw`: the production shape (`cice_ice_fw_mass_bfold`: ice with dynamics, fresh-water mass,
         ! `ice_load`/`atm_load`, tripolar cap, ratio 8), the ice melt diluting the tracers under the loads. Not in
         ! these (nor in any `wl_*` case): `co2_file`, `dust_under_ice = "open_water"`, `carbonate_ts = "convert"`.
         if (label == "wl_full") nml = case_nml("bulk_flux_bl", scheme, px, py)
         if (label == "wl_full_fold") nml = case_nml("bulk_flux_bl_fold", scheme, px, py)
         if (label == "wl_ice") nml = case_nml("cice_ice_bulk_cz", scheme, px, py)
         if (label == "wl_ice_fw") nml = case_nml("cice_ice_fw_mass_bfold", scheme, px, py)
         nml = splice_first(nml, "enable_thermodynamics = true"//NL, "enable_thermodynamics = true"//NL// &
                            "sw_pen_frac = 0.6"//NL//'sw_source = "q_sw"'//NL)
         nml = splice_first(nml, "[ocean.diag]"//NL//"enabled = false"//NL, "[ocean.diag]"//NL//"enabled = false"//NL// &
                            'diags = "npp3d:mean zsp3d phygrow pco2:mean dic_stf o2_stf htotal det_vmove caco3_vmove '// &
                            'det_sediment zeuphot"'//NL)
         ! (the file names differ in length: pick them with `if`, never a `merge` of unequal lengths)
         f_runoff = RUNOFF_BASIN_T
         f_sss = SSS_FILE
         f_dust = DUST_FILE
         if (label == "wl_full_fold" .or. label == "wl_ice_fw") then
            f_runoff = RUNOFF_FOLD
            f_sss = SSS_FOLD
            f_dust = DUST_FOLD
         end if
         if (label /= "wl_ice") then
            ! (`wl_ice_fw` takes its fresh-water mass and its deferred ratio-8 order from the base)
            if (label /= "wl_ice_fw") then
               nml = splice_first(nml, "enable_components = true"//NL, "enable_components = true"//NL// &
                                  'freshwater = "mass"'//NL)
               nml = nml//"[ocean.vmix]"//NL//"dt_therm_ratio = 2"//NL//"diabatic_first = false"//NL
            end if
            nml = nml// &
                  "[ocean.dataovr]"//NL// &
                  "enable = true"//NL// &
                  'time_mode = "'//merge("linear", "static", label == "wl_full")//'"'//NL// &
                  'lrunoff_file = "'//trim(f_runoff)//'"'//NL// &
                  'lrunoff_var = "lrunoff"'//NL// &
                  'frunoff_file = "'//trim(f_runoff)//'"'//NL// &
                  'frunoff_var = "frunoff"'//NL
         end if
         nml = nml// &
               "[ocean.restore]"//NL// &
               "enable_restore_salt = true"//NL// &
               "piston_s = 0.5"//NL// &
               'sss_file = "'//trim(f_sss)//'"'//NL// &
               'sss_var = "salt"'//NL// &
               "sss_as_sflux = true"//NL// &
               "sss_adjust_net_zero = true"//NL// &
               "[ocean.wombatlite]"//NL// &
               "enable = true"//NL// &
               "sources = true"//NL// &
               "sinking = true"//NL// &
               "gas_exchange = true"//NL// &
               "virtual_flux = true"//NL// &
               'ic_source = "uniform"'//NL// &
               "ic_uniform_no3 = 4.0e-6"//NL// &
               "ic_uniform_phy = 3.0e-7"//NL// &
               "ic_uniform_phyfe = 3.0e-12"//NL// &
               "ic_uniform_o2 = 2.0e-4"//NL// &
               "ic_uniform_zoo = 2.0e-7"//NL// &
               "ic_uniform_zoofe = 2.0e-12"//NL// &
               "ic_uniform_det = 2.0e-7"//NL// &
               "ic_uniform_detfe = 2.0e-12"//NL// &
               "ic_uniform_caco3 = 1.0e-8"//NL// &
               "ic_uniform_dic = 2.0e-3"//NL// &
               "ic_uniform_alk = 2.3e-3"//NL// &
               "ic_uniform_fe = 5.0e-10"//NL// &
               "ic_uniform_pchl = 3.0e-9"//NL// &
               "ic_uniform_det_sediment = 0.5"//NL// &
               "ic_uniform_detfe_sediment = 1.0e-5"//NL// &
               "ic_uniform_caco3_sediment = 0.3"//NL// &
               "xco2 = 8.0e-4"//NL// &
               'dust_file = "'//trim(f_dust)//'"'//NL// &
               "dust_factor = 2.0"//NL
         if (label /= "wl_ice") nml = nml//"runoff_loads = true"//NL
         return
      end if

      if (label == "wl_sources" .or. label == "wl_sources_fold" .or. label == "wl_sources_epbl" .or. &
          label == "wl_sources_instage" .or. label == "wl_sink" .or. label == "wl_sink_instage" .or. &
          label == "wl_gasex" .or. label == "wl_gasex_instage" .or. label == "wl_gasex_ice") then
         ! The WOMBAT-lite light + ecosystem SOURCE step (13 tracers, uniform realistic start), once per
         ! thermo interval on the deferred (OM3 interval) path, over the bulk-forcing boundary-layer basin
         ! (KPP; `_epbl`: EPBL, the OM3 scheme) with the q_sw shortwave component feeding the light, and
         ! the same across the tripolar fold. The light and carbonate columns read the ghost columns of
         ! `sw_net`, the boundary-layer depth, T, S and the pools, so a stale seam or fold ghost shows
         ! up as a mismatch of an owned cell in the next interval. pred_corr only. `_instage`: the
         ! default diabatic order at `dt_therm_ratio = 1`, so the source runs from the pred_corr
         ! corrector stage (the in-stage call site) instead of the deferred block.
         nml = case_nml(merge("bulk_flux_bl_fold", "bulk_flux_bl_epbl", label == "wl_sources_fold"), scheme, px, py)
         if (label == "wl_sources" .or. label == "wl_sources_instage" .or. label == "wl_sink" .or. &
             label == "wl_sink_instage" .or. label == "wl_gasex" .or. label == "wl_gasex_instage") &
            nml = case_nml("bulk_flux_bl", scheme, px, py)
         ! `wl_gasex_ice`: the cold sea-ice channel (SIS2-derived ice, prescribed atmosphere) so the open-water fraction
         ! that weights the piston velocity is below 1 and differs from cell to cell
         if (label == "wl_gasex_ice") nml = case_nml("bulk_flux_ice", scheme, px, py)
         nml = splice_first(nml, "enable_thermodynamics = true"//NL, "enable_thermodynamics = true"//NL// &
                            "sw_pen_frac = 0.6"//NL//'sw_source = "q_sw"'//NL)
         if (label == "wl_sources_epbl") then
            ! the EPBL base already opens [ocean.vmix] (use_kpp = false): its keys go there
            nml = splice_first(nml, "use_kpp = false"//NL, "use_kpp = false"//NL//"dt_therm_ratio = 2"//NL// &
                               "diabatic_first = false"//NL)
         else if (label == "wl_gasex_ice") then
            ! the ice base already opens [ocean.vmix] at ratio 2
            call replace_once(nml, "dt_therm_ratio = 2"//NL, "dt_therm_ratio = 2"//NL//"diabatic_first = false"//NL)
         else if (label /= "wl_sources_instage" .and. label /= "wl_sink_instage" .and. &
                  label /= "wl_gasex_instage") then
            nml = nml//"[ocean.vmix]"//NL//"dt_therm_ratio = 2"//NL//"diabatic_first = false"//NL
         end if
         nml = nml// &
               "[ocean.wombatlite]"//NL// &
               "enable = true"//NL// &
               "sources = true"//NL// &
               'ic_source = "uniform"'//NL// &
               "ic_uniform_no3 = 4.0e-6"//NL// &
               "ic_uniform_phy = 3.0e-7"//NL// &
               "ic_uniform_phyfe = 3.0e-12"//NL// &
               "ic_uniform_o2 = 2.0e-4"//NL// &
               "ic_uniform_zoo = 2.0e-7"//NL// &
               "ic_uniform_zoofe = 2.0e-12"//NL// &
               "ic_uniform_det = 2.0e-7"//NL// &
               "ic_uniform_detfe = 2.0e-12"//NL// &
               "ic_uniform_caco3 = 1.0e-8"//NL// &
               "ic_uniform_dic = 2.0e-3"//NL// &
               "ic_uniform_alk = 2.3e-3"//NL// &
               "ic_uniform_fe = 5.0e-10"//NL// &
               "ic_uniform_pchl = 3.0e-9"//NL
         ! `wl_sink`: the sinking particles (coupled into the vertical diffusion) over the same basin,
         ! with sediment pools and burial. Every restart-registry field is compared, the pools and the
         ! burial ledgers included.
         if (label == "wl_sink" .or. label == "wl_sink_instage") then
            nml = nml// &
                  "sinking = true"//NL// &
                  "ic_uniform_det_sediment = 0.5"//NL// &
                  "ic_uniform_detfe_sediment = 1.0e-5"//NL// &
                  "ic_uniform_caco3_sediment = 0.3"//NL
         end if
         ! `wl_gasex`: the air-sea CO2 / O2 exchange on the prescribed-atmosphere wind and sea-level pressure of the
         ! bulk forcing (open-water fraction 1: no ice). The flux is evaluated on owned cells only and deposited into
         ! the first live layer, so dic / o2 of an owned cell must not depend on the tile; the wind and pressure are
         ! folded every step into the running means of the thermo window (restart state; the checkpoint leg of `wl_gasex`
         ! writes it mid-window at ratio 2). An air CO2 of 800 ppm makes it a real uptake.
         if (label == "wl_gasex" .or. label == "wl_gasex_instage" .or. label == "wl_gasex_ice") then
            nml = nml// &
                  "gas_exchange = true"//NL// &
                  "xco2 = 8.0e-4"//NL
         end if
         return
      end if

      if (label == "wl_loads" .or. label == "wl_loads_instage") then
         ! The WOMBAT-lite external loads over the island basin with real fresh-water mass: liquid runoff carrying
         ! no3 / det / dic / alk from the point sources of `runoff_mass` (both sides of every x and y seam) and the
         ! virtual no3 / dic / alk fluxes tied to the file SSS restoring, whose net-zero adjustment is a collective
         ! (`wl_loads`: area-mean shift, deferred order at ratio 2, so the runoff is an interval mean and the
         ! checkpoint leg writes it mid-window; `wl_loads_instage`: the scaling adjustment, in-stage at ratio 1).
         ! The exported restoring flux and the runoff mean are read on owned cells only and deposited into the
         ! first live layer, so every tracer of an owned cell must not depend on the tile. pred_corr only.
         nml = case_nml("runoff_mass", scheme, px, py)
         nml = splice_first(nml, "enable_thermodynamics = true"//NL, "enable_thermodynamics = true"//NL// &
                            'sw_source = "q_sw"'//NL)
         nml = splice_first(nml, 'time_mode = "static"'//NL, 'time_mode = "linear"'//NL)
         nml = splice_first(nml, 'lrunoff_file = "'//RUNOFF_BASIN//'"', 'lrunoff_file = "'//RUNOFF_BASIN_T//'"')
         if (label == "wl_loads") nml = nml//"[ocean.vmix]"//NL//"dt_therm_ratio = 2"//NL//"diabatic_first = false"//NL
         nml = nml// &
               "[ocean.restore]"//NL// &
               "enable_restore_salt = true"//NL// &
               "piston_s = 0.5"//NL// &
               'sss_file = "'//SSS_FILE//'"'//NL// &
               'sss_var = "salt"'//NL// &
               "sss_as_sflux = true"//NL// &
               "sss_adjust_net_zero = true"//NL
         if (label == "wl_loads_instage") nml = nml//"sss_adjust_by_scaling = true"//NL
         nml = nml// &
               "[ocean.wombatlite]"//NL// &
               "enable = true"//NL// &
               "sources = true"//NL// &
               'ic_source = "uniform"'//NL// &
               "ic_uniform_no3 = 4.0e-6"//NL// &
               "ic_uniform_phy = 3.0e-7"//NL// &
               "ic_uniform_phyfe = 3.0e-12"//NL// &
               "ic_uniform_o2 = 2.0e-4"//NL// &
               "ic_uniform_zoo = 2.0e-7"//NL// &
               "ic_uniform_zoofe = 2.0e-12"//NL// &
               "ic_uniform_det = 2.0e-7"//NL// &
               "ic_uniform_detfe = 2.0e-12"//NL// &
               "ic_uniform_caco3 = 1.0e-8"//NL// &
               "ic_uniform_dic = 2.0e-3"//NL// &
               "ic_uniform_alk = 2.3e-3"//NL// &
               "ic_uniform_fe = 5.0e-10"//NL// &
               "ic_uniform_pchl = 3.0e-9"//NL// &
               "runoff_loads = true"//NL// &
               "virtual_flux = true"//NL
         return
      end if

      if (label == "wl_dust") then
         ! WOMBAT-lite dust iron over the island basin: a 12-record monthly climatology (`bitid_dust.nc`, strongly
         ! non-uniform, so a tile that read the wrong window cannot match) read in calendar-year mode from the
         ! model date 2000-02-14 (a leap year, between the January and February records, so the flux varies in
         ! time), deposited into `fe` of the first live layer as the interval mean of the deferred order at ratio 2
         ! (the checkpoint leg writes the window mean mid-window). The reader's per-rank windows and the owned-cell
         ! deposit must give every tracer of an owned cell independent of the tile. pred_corr only.
         nml = case_nml("island_basin", scheme, px, py)
         nml = splice_first(nml, "[time]"//NL, "[time]"//NL//'start_date = "2000-02-14"'//NL)
         nml = nml// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               'sw_source = "q_sw"'//NL// &
               "[ocean.forcing]"//NL// &
               "enable_components = true"//NL// &
               "[ocean.vmix]"//NL// &
               "dt_therm_ratio = 2"//NL// &
               "diabatic_first = false"//NL// &
               "[ocean.wombatlite]"//NL// &
               "enable = true"//NL// &
               "sources = true"//NL// &
               'ic_source = "uniform"'//NL// &
               "ic_uniform_no3 = 4.0e-6"//NL// &
               "ic_uniform_phy = 3.0e-7"//NL// &
               "ic_uniform_phyfe = 3.0e-12"//NL// &
               "ic_uniform_o2 = 2.0e-4"//NL// &
               "ic_uniform_zoo = 2.0e-7"//NL// &
               "ic_uniform_zoofe = 2.0e-12"//NL// &
               "ic_uniform_det = 2.0e-7"//NL// &
               "ic_uniform_detfe = 2.0e-12"//NL// &
               "ic_uniform_caco3 = 1.0e-8"//NL// &
               "ic_uniform_dic = 2.0e-3"//NL// &
               "ic_uniform_alk = 2.3e-3"//NL// &
               "ic_uniform_fe = 5.0e-10"//NL// &
               "ic_uniform_pchl = 3.0e-9"//NL// &
               'dust_file = "'//DUST_FILE//'"'//NL// &
               "dust_factor = 2.0"//NL
         return
      end if

      if (label == "wl_transport" .or. label == "wl_transport_fold") then
         ! The 13 WOMBAT-lite tracers (no sources), seeded as copies of the structured temperature,
         ! through the windowed ppm_h3 drain (ratio 4, OM3 interval order) on the re-entrant
         ! seamount channel, and the same across the tripolar fold. Every restart-registry tracer is
         ! compared, so a batched drain / halo / fold path that mishandles the 14th..15th slot
         ! shows up as a mismatch. pred_corr only (the interval order is refused under ssp_rk2).
         nml = case_nml(merge("drain_ratio_fold_h3", "drain_ratio_h3     ", label == "wl_transport_fold"), &
                        scheme, px, py)// &
               "[ocean.wombatlite]"//NL// &
               "enable = true"//NL// &
               'ic_source = "temperature"'//NL
         return
      end if

      if (label == "passive_fw" .or. label == "passive_fw_fold") then
         ! Two tracers named in the input, uniform at the start: the non-uniform rain and evaporation of the
         ! mass P-E cases dilute and concentrate them, and the flow then carries the pattern over the seams.
         nml = case_nml(merge("bulk_flux_fw_mass_fold", "bulk_flux_fw_mass     ", label == "passive_fw_fold"), &
                        scheme, px, py)// &
               "[ocean.tracers]"//NL// &
               'passive = "sf6:pmol l-1:0.3, dye:1:1.0"'//NL
         return
      end if

      if (label == "uneven_x") then
         ! `island_basin` on an UNEVEN x split (`[mpi] x_widths`, NX_G = 26 columns): the owner of
         ! every column, the seams and the halo widths all follow the explicit table, and the
         ! result must still be the one-rank run bitwise.  px = 2: [10, 16] (even would be 13/13);
         ! px = 4: [4, 8, 6, 8] (even 7/7/6/6; the narrowest, 4, is nghost + 1); other px: even.
         nml = case_nml("island_basin", scheme, px, py)
         if (px == 2) nml = splice_first(nml, "py = "//itoa(py)//NL, "py = "//itoa(py)//NL//"x_widths = [10, 16]"//NL)
         if (px == 4) nml = splice_first(nml, "py = "//itoa(py)//NL, "py = "//itoa(py)//NL//"x_widths = [4, 8, 6, 8]"//NL)
         return
      end if
      if (index(label, "sea_ice_cdyn") == 1) then
         nml = cdyn_nml(label, scheme, px, py)
         return
      end if
      if (index(label, BULK_CDYN) == 1) then
         ! `bulk_flux_ice`(`_fold`) with the C-grid EVP of the CICE port on the SIS2 state: the ocean stress is
         ! rebuilt every step from the current wind and the last ice step's face stress (a restart field).
         nml = case_nml("bulk_flux_ice"//label(len(BULK_CDYN) + 1:), scheme, px, py)// &
               "[ocean.ice_ridge]"//NL// &
               "kstrength = 0"//NL// &
               "[ocean.ice_dyn]"//NL// &
               'dyn_scheme = "cice_c"'//NL// &
               "ndte = 10"//NL
         return
      end if
      if (index(label, "cice_ice") == 1) then
         nml = cice_ice_nml(label, scheme, px, py)
         return
      end if
      if (index(label, "icecav_") == 1) then
         nml = icecav_nml(label, scheme, px, py)
         return
      end if
      if (label == "runoff_river" .or. label == "runoff_river_fold") then
         ! EPBL river mixing (`[ocean.epbl] rivermix_depth`) over the same file-driven runoff:
         ! the river energy is read in the GHOST columns (the momentum vdiff face loop averages the
         ! EPBL `kv` from both neighbouring centres), so `surface_flux%runoff` must be seam-exchanged.
         ! `runoff_river` reuses the basin points (both sides of every x / y seam); the fold twin adds
         ! points on the periodic west/east wrap, (2,12) and (29,10) (within `nghost` of the wrap) (see `write_runoff_files`).
         nml = case_nml(str_merge("island_basin", "tripolar    ", label == "runoff_river"), scheme, px, py)// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "[ocean.forcing]"//NL// &
               "enable_components = true"//NL// &
               'freshwater = "mass"'//NL// &
               "[ocean.epbl]"//NL// &
               "enable = true"//NL// &
               "rivermix_depth = 40.0"//NL// &
               "[ocean.dataovr]"//NL// &
               "enable = true"//NL// &
               'time_mode = "static"'//NL// &
               'lrunoff_file = "'//str_merge(RUNOFF_BASIN, RUNOFF_FOLD_W, label == "runoff_river")//'"'//NL// &
               'lrunoff_var = "lrunoff"'//NL// &
               'frunoff_file = "'//str_merge(RUNOFF_BASIN, RUNOFF_FOLD_W, label == "runoff_river")//'"'//NL// &
               'frunoff_var = "frunoff"'//NL
         return
      end if
      if (label == "tidal_files_fold") then
         ! The tide fields read from a file on the tripolar cap: their ghosts at the periodic wrap and
         ! beyond the fold are images of owned columns.
         nml = case_nml("tripolar", scheme, px, py)// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               tidal_files_nml(TIDE_FOLD)
         return
      end if
      if (label == "runoff_mass" .or. label == "runoff_mass_fold") then
         ! File-driven RUNOFF (`[ocean.dataovr] lrunoff / frunoff`, static record) spent as real
         ! volume (`freshwater = 'mass'`) on the island basin / the tripolar cap.  The point sources
         ! (see `write_runoff_files`) sit on both sides of the x and y rank seams, and on the fold row
         ! across the tripolar fold (columns that mirror each other, one liquid, one frozen), so the
         ! reader's per-rank windows, `q_fus_rof`, the seam-exchanged `fw_net` snapshot, the layer
         ! growth and the console mass source all cross a seam.
         nml = case_nml(str_merge("island_basin", "tripolar    ", label == "runoff_mass"), scheme, px, py)// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "[ocean.forcing]"//NL// &
               "enable_components = true"//NL// &
               'freshwater = "mass"'//NL// &
               "[ocean.dataovr]"//NL// &
               "enable = true"//NL// &
               'time_mode = "static"'//NL// &
               'lrunoff_file = "'//str_merge(RUNOFF_BASIN, RUNOFF_FOLD, label == "runoff_mass")//'"'//NL// &
               'lrunoff_var = "lrunoff"'//NL// &
               'frunoff_file = "'//str_merge(RUNOFF_BASIN, RUNOFF_FOLD, label == "runoff_mass")//'"'//NL// &
               'frunoff_var = "frunoff"'//NL
         return
      end if

      ! The visc_rem chain rides on the common [ocean.bt] group (one
      ! group per input).  D1 follow-up (2026-10): the weighted
      ! BT-correction fold (`correction_visc_rem`) is RETIRED -- MOM6
      ! never weights it, and it is what NaNs the 1-degree Southern Ocean
      ! z* open-step case under bbl_glue -- so both cases below now
      ! exercise `visc_rem_chain` (producer + bt_rem_from_av_rem + wt_u
      ! forcing + renorm_visc_rem, UNIFORM BT-correction fold) instead.
      vortex_balance = 'vortex_balance = "geostrophic"'//NL
      if (index(label, "balance_") == 1) vortex_balance = 'vortex_balance = "none"'//NL
      ice_dyn = "dynamics = true"//NL//"evp_sub_steps = 30"//NL//"cfl_trunc = 0.01"//NL// &
                "project_ci = true"//NL
      if (label == "sea_ice_fold_nodyn") ice_dyn = "dynamics = false"//NL
      bt_extra = ""
      no_chain = .false.
      sal_s = ""
      if (index(label, "bthx_sal") == 1) sal_s = "use_sal = true"//NL//"beta_sal = 0.1"//NL
      bt_head = "auto_n_inner = true"//NL
      ! Per-step (period 0) / hourly (period 3600 s) re-derivation of n_inner from
      ! the live thicknesses; the fraction sits at an n_inner threshold (see case).
      if (index(label, "wave_drag_rough") == 1) &
         bt_head = bt_head//"wave_drag = true"//NL//'wave_drag_form = "roughness_proxy"'//NL// &
                   "wave_drag_scale = 1.0e4"//NL
      if (label == "dtbt_reset") bt_head = "dtbt = "//DTBT_FRAC//NL//"dtbt_reset_period = 0.0"//NL
      if (label == "dtbt_reset_period") bt_head = "dtbt = "//DTBT_FRAC//NL//"dtbt_reset_period = 3600.0"//NL
      if (label == "visc_rem_zstar") bt_extra = "visc_rem_chain = true"//NL
      if (is_bth_case(label)) then
         ! Wide-halo axis: fixed n_inner (>= 4 in-loop exchange cycles at every W),
         ! bt_halo on the DECOMPOSED runs only, bebt 0 on the `_b0` twins.
         bt_head = "auto_n_inner = false"//NL//"n_inner = "//itoa(BTH_NINNER)//NL
         if (.not. bth_ref_leg) bt_extra = bt_extra//"bt_halo = "//itoa(bth_width(label))//NL
         if (bth_b0(label)) bt_extra = bt_extra//"bebt = 0.0"//NL
         ! `visc_rem_chain = false` may be asked for by several routes below; TOML
         ! refuses a key set twice, so it is written once, after them.
         no_chain = bth_nochain_env /= 0
         ! Feature cases (`bthx_<feature>_w<W>`): one bt-fast-loop feature each, on
         ! the closed seamount unless its branch below says otherwise.
         if (index(label, "bthx_nochain") == 1) no_chain = .true.
         if (index(label, "bthx_subdrag") == 1) then
            no_chain = .true.
            bt_extra = bt_extra//"substep_drag = true"//NL
         end if
         if (index(label, "bthx_drgwave") == 1) &
            bt_extra = bt_extra//"wave_drag = true"//NL//'wave_drag_form = "roughness_proxy"'//NL// &
                       "wave_drag_scale = 1.0e4"//NL
         if (index(label, "bthx_nozeta") == 1) bt_extra = bt_extra//"substep_zeta_ke = false"//NL
         if (no_chain) bt_extra = bt_extra//"visc_rem_chain = false"//NL
         ! init-only dtbt (a fraction of the gravity-wave limit): n_inner is derived
         ! once at configure (about 45 on this grid), never re-derived.
         if (index(label, "bthx_dtbtinit") == 1) &
            bt_head = "dtbt = -0.2"//NL//"dtbt_reset_period = -1.0"//NL
      end if
      ! The periodic-edge cases need more than two substeps per solve: the
      ! corner they pin reaches the owned cells from the third substep on.
      if (label == "perx_open_south" .or. label == "perx_clamped_south" .or. &
          label == "pery_open_west" .or. label == "perxy_fplane") &
         bt_head = "auto_n_inner = false"//NL//"n_inner = 20"//NL
      if (label == "visc_rem_chain") then
         bt_extra = "visc_rem_chain = true"//NL//'frhat_scheme = "hybrid"'//NL
      end if
      ! Forced width on the decomposed legs of every case that leaves bt_halo to AUTO.
      if (forced_width() >= 0 .and. .not. is_bth_case(label) .and. .not. bth_ref_leg) &
         bt_extra = bt_extra//"bt_halo = "//itoa(forced_width())//NL
      hv_extra = ""
      ! dx = 250 m puts the fixed nu_h = 200 far past the viscous CFL: clamp it.
      if (index(label, "drain") == 1) hv_extra = "bound_kh = true"//NL
      drain_extra = ""
      if (index(label, "drain_ratio_weno") == 1) then
         drain_extra = 'tracer_recon = "'//label(len_trim(label) - 4:len_trim(label))//'"'//NL
      end if
      rad_earth_s = "6.378e6"
      wind_s = "0.05"
      wind_y_s = "0.0"
      if (index(label, "drain_ratio_fold") == 1) then
         rad_earth_s = "2.0e4"
         wind_s = "0.3"
         wind_y_s = "0.3"   ! meridional stress drives flow INTO the fold row
      end if
      if (label == "drain_ratio_h3" .or. label == "drain_ratio_fold_h3") then
         drain_extra = 'tracer_advection_scheme = "ppm_h3"'//NL//"diabatic_first = false"//NL
      end if
      if (label == "hvisc_om3_floors") then
         hv_extra = "kh_sin_lat = 2000.0"//NL//"kh_pwr_of_sine = 4.0"//NL//"ah_vel_scale = 0.01"//NL// &
                    "bound_coriolis_biharm = true"//NL//"bound_coriolis_vel = 6.0"//NL
      end if
      if (label == "hvisc_kh_points") then
         ! Stress-tensor path with the static Laplacian floors built AT the T
         ! centres and Bu corners (local latitude, local harmonic length).
         hv_extra = "stress_tensor = true"//NL//"kh_bg_at_points = true"//NL// &
                    "kh_vel_scale = 0.01"//NL//"kh_sin_lat = 2000.0"//NL//"kh_pwr_of_sine = 4.0"//NL
      end if
      if (label == "hvisc_thin_layer") then
         hv_extra = "stress_tensor = true"//NL//"bound_thin_layer = true"//NL// &
                    "kh_bg_at_points = true"//NL//"kh_vel_scale = 0.01"//NL// &
                    "kh_sin_lat = 2000.0"//NL//"kh_pwr_of_sine = 4.0"//NL
      end if
      if (label == "hvisc_biharm_stress") then
         hv_extra = "stress_tensor = true"//NL//"biharm_stress = true"//NL//"nu_4 = 1.0e9"//NL
      end if
      ! biharm_stress chains four stencil levels: validate_config needs nghost >= 4.
      sng = "3"
      if (label == "hvisc_biharm_stress") sng = "4"
      ! WENO drain rungs need nghost >= 3 / 4 / 5 (weno5 / 7 / 9).
      if (label == "drain_ratio_weno7") sng = "4"
      if (label == "drain_ratio_weno9") sng = "5"
      write (spx, '(i0)') px
      write (spy, '(i0)') py
      write (snx, '(i0)') NX_G
      write (sny, '(i0)') NY_G
      snz = "4"
      if (label == "manizza") snz = "8"
      if (is_bth_case(label)) then
         snx = itoa(BTH_NX)
         sny = itoa(BTH_NY)
      end if
      ! weno9 needs nghost = 5: widen the grid so the np = 4 layouts (1x4 ->
      ! ny/4 rows, 4x1 -> nx/4 columns) stay at least nghost wide.
      if (label == "drain_ratio_weno9") then
         snx = "32"
         sny = "24"
      end if
      ! Odd extents put the trench centre in the middle of a cell, so the CFL-controlling
      ! (deepest) cell is unique and sits beside the 2-way seam on both axes.
      ! `bulk_flux_sw` needs the same: every x split of an odd extent puts the
      ! rank seam at a column that is not a multiple of the AVX2 vector width, so
      ! a cell sits in a different vector lane (or in the scalar tail) on a
      ! different rank count, which is what a vector-math-library call sees.
      if (index(label, "dtbt_reset") == 1 .or. label == "bulk_flux_sw") then
         snx = "27"
         sny = "19"
      end if
      common = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[mpi]"//NL// &
               "px = "//trim(spx)//NL// &
               "py = "//trim(spy)//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 900.0"//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = "//trim(snz)//NL// &
               "[tracer]"//NL// &
               "initial_temperature = 12.0"//NL// &
               "initial_salinity = 35.0"//NL// &
               "T_init_surface = 20.0"//NL// &
               "T_init_bottom = 4.0"//NL// &
               "[ocean.bt]"//NL// &
               bt_head// &
               'split_scheme = "'//scheme//'"'//NL// &
               bt_extra// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               'lateral_closure = "smagorinsky"'//NL// &
               "smag_ah = true"//NL// &
               hv_extra// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL

      if (index(label, "cavity_") == 1) then
         nml = cavity_nml(label, scheme, spx, spy)//"[output]"//NL// &
               "output_to_file = false"//NL
         return
      end if

      select case (label)
      case ("island_basin")
         ! Closed Cartesian basin, interior land block (static land mask),
         ! beta plane, eastward wind onto the island.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "island"'//NL// &
               "max_depth = 1000.0"//NL// &
               "slope_scale = 0.15"//NL// &
               'wind_config = "2gyre"'//NL// &
               "taux_magnitude = 0.1"//NL// &
               "coriolis_beta = 2.0e-11"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("sss_restore")
         ! The island basin with FILE sea-surface-salinity restoring: the
         ! per-rank windowed read of a two-record (t = 0 and 86400 s) target,
         ! its halo exchange, the piston salt flux, and the net-zero
         ! (global-mean shift) adjustment through the EFP allreduce.  The
         ! target varies in both directions so a wrong window cannot match.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "island"'//NL// &
               "max_depth = 1000.0"//NL// &
               "slope_scale = 0.15"//NL// &
               'wind_config = "2gyre"'//NL// &
               "taux_magnitude = 0.1"//NL// &
               "coriolis_beta = 2.0e-11"//NL// &
               "[ocean.restore]"//NL// &
               "enable_restore_salt = true"//NL// &
               "piston_s = 0.5"//NL// &
               'sss_file = "'//SSS_FILE//'"'//NL// &
               'sss_var = "salt"'//NL// &
               "sss_as_sflux = true"//NL// &
               "sss_adjust_net_zero = true"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("manizza")
         ! The island basin with the Manizza (2005) chlorophyll shortwave: the
         ! per-rank windowed read of a two-record spatially non-uniform,
         ! non-symmetric chlorophyll climatology, its seam-ghost exchange, and
         ! the per-band opacities feeding the deposition kernel and the KPP
         ! B_0 coupling.  A wrong window or a stale ghost changes the heating.
         ! Shallow (100 m) and 8 layers deep so the blue AND red bands cross
         ! several interfaces: the opacities, not just the surface layer, drive
         ! the heating.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "island"'//NL// &
               "max_depth = 100.0"//NL// &
               "slope_scale = 0.15"//NL// &
               'wind_config = "2gyre"'//NL// &
               "taux_magnitude = 0.1"//NL// &
               "coriolis_beta = 2.0e-11"//NL// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "q_heat = 400.0"//NL// &
               "sw_pen_frac = 1.0"//NL// &
               'sw_scheme = "manizza05"'//NL// &
               'sw_chl_file = "'//CHL_FILE//'"'//NL// &
               'sw_chl_var = "CHL"'//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("visc_rem_chain")
         ! The island basin with the visc_rem chain live end to end: MOM6
         ! BOTTOMDRAGLAW glue (hvel_mom6 + bbl_glue) feeding the producer,
         ! the wt_u BT-forcing weight, the continuity renormaliser and
         ! bt_rem = av_rem**(1/n_inner) substep damping (all via
         ! `visc_rem_chain`, bt_extra above) -- the BT-correction fold
         ! itself stays UNIFORM (D1 follow-up).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "island"'//NL// &
               "max_depth = 1000.0"//NL// &
               "slope_scale = 0.15"//NL// &
               'wind_config = "2gyre"'//NL// &
               "taux_magnitude = 0.1"//NL// &
               "coriolis_beta = 2.0e-11"//NL// &
               "[ocean.vdiff]"//NL// &
               "hvel_mom6 = true"//NL// &
               "bbl_glue = true"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("balanced_vortex", "balanced_vortex_t0", "balance_rest", "balance_rest_t0", &
            "balance_keep_t0")
         ! Isolated balanced cold-core vortex (ic_config = 'balanced_vortex') on a
         ! closed beta-plane, centred on the 2x1/1x2 seams and the 2x2 four-way
         ! corner (x0 = 13 dx, y0 = 9 dx), R = 3 dx so the core also straddles the
         ! 4x1 (x = 7, 14, 20 dx) and 1x4 (y = 5, 10, 14 dx) seams.  Strong beta
         ! so f(y) differs rank to rank.  The `_t0` twin takes zero steps: the
         ! seeded IC (h, T, face velocities incl. ghosts) alone must match.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "flat"'//NL// &
               "max_depth = 1000.0"//NL// &
               "coriolis_beta = 1.0e-10"//NL// &
               "coriolis_y_ref = 180000.0"//NL// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "[ocean.eos]"//NL// &
               'eos = "linear"'//NL// &
               "[ocean.ic]"//NL// &
               'ic_config = "balanced_vortex"'//NL// &
               "alpha_T = 0.17"//NL// &
               "rho_0 = 1035.0"//NL// &
               "vortex_x0 = 260000.0"//NL// &
               "vortex_y0 = 180000.0"//NL// &
               "vortex_radius = 60000.0"//NL// &
               "vortex_hv = 300.0"//NL// &
               "vortex_dT = -2.0"//NL// &
               "vortex_T_surf = 20.0"//NL// &
               "vortex_dT_dz = 1.5e-2"//NL// &
               trim(vortex_balance)// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("weno7_pv")
         ! The island basin on the Sadourny enstrophy path with the weno7 PV
         ! face interpolation, at its gate's halo (stencil radius 4 + 1 =
         ! nghost 5).  At nghost = 4 (radius) the stencil's edge corners are
         ! built from the outermost ghost ring of u/v and the decomposed run
         ! drifts at the last bit (compat-matrix row `decomp_weno_pv`).  Its
         ! own ny = 24, so every 1xN tile (1x4: 6 rows) is wider than the
         ! 5-deep ghost band it sends.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = 24"//NL// &
               "nghost = 5"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "island"'//NL// &
               "max_depth = 1000.0"//NL// &
               "slope_scale = 0.15"//NL// &
               'wind_config = "2gyre"'//NL// &
               "taux_magnitude = 0.1"//NL// &
               "coriolis_beta = 2.0e-11"//NL// &
               "[ocean.coriolis]"//NL// &
               'form = "sadourny"'//NL// &
               'pv_adv_scheme = "weno7"'//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("eulz", "eulz_periodic")
         ! Plain eulerian_z (per-step vertical advection pins h to the
         ! reference; no EPBL, no MLE): the vertical advection runs after the
         ! post-continuity exchange, so a ghost column must be refreshed from
         ! its owner afterwards.  "eulz" = closed seamount basin
         ! (walls: seam ghosts only); "eulz_periodic" = the periodic channel
         ! of periodic_channel_zstar (wrap ghosts, also on one rank).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = -1.0e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "eulerian_z"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL
         if (label == "eulz_periodic") then
            nml = nml//"[ocean.bc]"//NL// &
                  'west = "periodic"'//NL// &
                  'east = "periodic"'//NL// &
                  'south = "wall"'//NL// &
                  'north = "wall"'//NL
         else
            nml = nml//"[ocean.bc]"//NL// &
                  'west = "wall"'//NL// &
                  'east = "wall"'//NL// &
                  'south = "wall"'//NL// &
                  'north = "wall"'//NL
         end if
      case ("wave_drag_rough", "wave_drag_rough_periodic")
         ! Barotropic linear wave drag, form = 'roughness_proxy', over a
         ! seamount: the h-point r_H proxy is a 2-delta bathymetry stencil,
         ! zero on a GLOBAL ghost ring but the owner's value across a rank
         ! seam (a seam ghost the stencil skipped fed the face average a 0).
         ! "_periodic" = re-entrant in x (the periodic edge ghost stays 0,
         ! as on one rank).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = -1.0e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL
         if (label == "wave_drag_rough_periodic") then
            nml = nml//"[ocean.bc]"//NL// &
                  'west = "periodic"'//NL// &
                  'east = "periodic"'//NL// &
                  'south = "wall"'//NL// &
                  'north = "wall"'//NL
         else
            nml = nml//"[ocean.bc]"//NL// &
                  'west = "wall"'//NL// &
                  'east = "wall"'//NL// &
                  'south = "wall"'//NL// &
                  'north = "wall"'//NL
         end if
      case ("bth_seamount_w2", "bth_seamount_w4", "bth_seamount_w8", &
            "bth_seamount_w2_b0", "bth_seamount_w4_b0", "bth_seamount_w8_b0", &
            "bth_channel_w2", "bth_channel_w4", "bth_channel_w8", &
            "bth_channel_w2_b0", "bth_channel_w4_b0", "bth_channel_w8_b0", &
            "bthx_nochain_w4", "bthx_nochain_w8", "bthx_chain_w4", "bthx_chain_w8", "bthx_subdrag_w4", "bthx_subdrag_w8", &
            "bthx_drgwave_w4", "bthx_drgwave_w8", "bthx_dtbtinit_w4", "bthx_dtbtinit_w8", &
            "bthx_nomaskwall_w4", "bthx_nozeta_w4")
         ! Wide-halo march-in geometries: a seamount over variable bathymetry,
         ! closed on four walls (`seamount`) or re-entrant west/east (`channel`).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL
         if (index(label, "bth_channel") == 1) then
            nml = nml//"[ocean.bc]"//NL// &
                  'west = "periodic"'//NL// &
                  'east = "periodic"'//NL// &
                  'south = "wall"'//NL// &
                  'north = "wall"'//NL
         else if (index(label, "bthx_nomaskwall") == 1) then
            nml = nml//"[ocean.bc]"//NL// &
                  'west = "wall"'//NL// &
                  'east = "wall"'//NL// &
                  'south = "wall"'//NL// &
                  'north = "wall"'//NL// &
                  "mask_wall_velocity = false"//NL
         else
            nml = nml//"[ocean.bc]"//NL// &
                  'west = "wall"'//NL// &
                  'east = "wall"'//NL// &
                  'south = "wall"'//NL// &
                  'north = "wall"'//NL
         end if
         if (index(label, "bthx_subdrag") == 1) &
            nml = nml//"[ocean.bdrag]"//NL//'form = "linear"'//NL//"r = 2.0e-3"//NL//"hbbl = 10.0"//NL//"bg_vel = 0.1"//NL
         ! A LIVE bottom drag, so the viscous-remnant chain (hvel_mom6 + bbl_glue are on by
         ! default) produces a non-trivial `av_rem` / `bt_rem` / `wt_u`: `bthx_chain` with
         ! the chain on, `bthx_nochain` with it off (the plain `bth_*` cases leave the drag
         ! at zero, which switches the glue off and the chain with it).
         if (index(label, "bthx_chain") == 1 .or. index(label, "bthx_nochain") == 1 .or. &
             index(label, "bthx_drgwave") == 1) &
            nml = nml//"[ocean.bdrag]"//NL//'form = "quadratic"'//NL//"cd = 3.0e-3"//NL//"hbbl = 10.0"//NL
      case ("bth_spherical_w2", "bth_spherical_w4", "bth_spherical_w8", &
            "bth_spherical_w2_b0", "bth_spherical_w4_b0", "bth_spherical_w8_b0")
         ! Wide-halo march-in on a lon-lat sector (seamount, Wright EOS).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 0.2"//NL// &
               "dy = 0.2"//NL// &
               "[ocean.grid]"//NL// &
               'grid_config = "spherical"'//NL// &
               "lon_west = 0.0"//NL// &
               "lat_south = 20.0"//NL// &
               "rad_earth = 6.371e6"//NL// &
               'coriolis_scheme = "planetary"'//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.eos]"//NL// &
               'eos = "wright"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               'wind_config = "2gyre"'//NL// &
               "taux_magnitude = 0.1"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("bth_trip_w2", "bth_trip_w4", "bth_trip_w8", "bth_trip_w4_b0", "bth_trip_w8_b0", &
            "bthx_tripsea_w4", "bthx_tripsea_w8", "bthx_tripsea_w4_b0")
         ! Wide-halo march-in across the TRIPOLAR north fold (Murray 1996 bipolar
         ! cap above 74N, closed by the fold, periodic x).  `bth_trip`: the
         ! double-drake land walls reach the fold line at asymmetric columns
         ! (1 and nx/4 mirror to nx and 3nx/4+1), a meridional + zonal stress
         ! drives flow INTO the fold row.  `bthx_tripsea`: a seamount over
         ! variable bathymetry sits in the cap, so the fold-line depths and
         ! the wide band's static fields differ column by column.  Real-size
         ! planet (the fixed `n_inner` must hold the gravity-wave CFL).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 7.5"//NL// &
               "dy = 0.75"//NL// &
               "[ocean.grid]"//NL// &
               'grid_config = "tripolar"'//NL// &
               "lon_west = 0.0"//NL// &
               "lat_south = 59.0"//NL// &
               "phi_join = 74.0"//NL// &
               "lon_pole = 0.0"//NL// &
               "rad_earth = 6.371e6"//NL// &
               'coriolis_scheme = "planetary"'//NL// &
               "[physics]"//NL// &
               "wind_stress_x = 0.3"//NL// &
               "wind_stress_y = 0.3"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL
         if (index(label, "bthx_tripsea") == 1) then
            nml = nml//"[ocean.topo]"//NL// &
                  'topo_config = "seamount"'//NL// &
                  "max_depth = 2000.0"//NL// &
                  "edge_depth = 1500.0"//NL// &
                  "slope_scale = 600000.0"//NL
         else
            nml = nml//"[ocean.topo]"//NL// &
                  'topo_config = "double_drake"'//NL// &
                  "max_depth = 1000.0"//NL// &
                  "slope_scale = 0.2"//NL
         end if
         nml = nml//"[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "tripolar_fold"'//NL
      case ("bthx_trip_tides_w4", "bthx_trip_porous_w4", "bthx_trip_zfixed_w4")
         ! The fold composed with the per-solve wide traffic: an equilibrium body
         ! tide (`eta_forcing` copied in and exchanged once per solve, with the
         ! fold folding the band every substep), porous barriers and z-level
         ! closed faces (the two BT widths re-copied and re-exchanged once per
         ! solve).  Same tripolar cap as `bthx_tripsea` (seamount in the cap).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 7.5"//NL// &
               "dy = 0.75"//NL// &
               "[ocean.grid]"//NL// &
               'grid_config = "tripolar"'//NL// &
               "lon_west = 0.0"//NL// &
               "lat_south = 59.0"//NL// &
               "phi_join = 74.0"//NL// &
               "lon_pole = 0.0"//NL// &
               "rad_earth = 6.371e6"//NL// &
               'coriolis_scheme = "planetary"'//NL// &
               "[physics]"//NL// &
               "wind_stress_x = 0.3"//NL// &
               "wind_stress_y = 0.3"//NL
         if (index(label, "_zfixed_") > 0) then
            nml = nml//"[vcoord]"//NL// &
                  'vcoord_type = "z_fixed"'//NL// &
                  "zfixed_closed_faces = true"//NL// &
                  "[ocean.vmix]"//NL// &
                  "use_kpp = false"//NL// &
                  "[ocean.topo]"//NL// &
                  'topo_config = "seamount"'//NL// &
                  "max_depth = 2000.0"//NL// &
                  "edge_depth = 300.0"//NL// &
                  "slope_scale = 600000.0"//NL
         else if (index(label, "_porous_") > 0) then
            nml = nml//"[vcoord]"//NL// &
                  'vcoord_type = "zstar"'//NL// &
                  "[ocean.porous]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.topo]"//NL// &
                  'topo_config = "seamount"'//NL// &
                  "max_depth = 2000.0"//NL// &
                  "edge_depth = 1500.0"//NL// &
                  "slope_scale = 600000.0"//NL
         else
            nml = nml//"[vcoord]"//NL// &
                  'vcoord_type = "sigma"'//NL// &
                  "[ocean.tides]"//NL// &
                  "enable = true"//NL// &
                  'constituents = "M2,S2,K1,O1"'//NL// &
                  'ref_date = "2020-03-15"'//NL// &
                  "add_nodal = true"//NL// &
                  "[ocean.topo]"//NL// &
                  'topo_config = "seamount"'//NL// &
                  "max_depth = 2000.0"//NL// &
                  "edge_depth = 1500.0"//NL// &
                  "slope_scale = 600000.0"//NL
         end if
         nml = nml//"[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "tripolar_fold"'//NL
      case ("bthx_flather_w4", "bthx_flather_w8", "bthx_flather_w4_b0", "bthx_flather_w8_b0")
         ! Wide march-in with a Flather open east edge over the
         ! seamount.  (A tidal west edge was measured O(1) wrong -- the wide fast
         ! loop carries no model time -- and is now refused at configure; the
         ! stage that lifts it re-adds a `bthx_tidal_*` pair here.)
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "open"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("bthx_island_w4", "bthx_island_w8", "bthx_island_w4_b0", "bthx_island_w8_b0")
         ! Interior land block (static land mask) in the wide band.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "island"'//NL// &
               "max_depth = 1000.0"//NL// &
               "slope_scale = 0.15"//NL// &
               'wind_config = "2gyre"'//NL// &
               "taux_magnitude = 0.1"//NL// &
               "coriolis_beta = 2.0e-11"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("bthx_coast_w4", "bthx_coast_w8", "bthx_coast_w4_b0")
         ! LAND TOUCHING A FLATHER EDGE: file bathymetry whose land peninsulas
         ! meet the open east edge.  The model's metrics are zeroed at the land
         ! faces (and its wall-ghost rows are masked); the wide clone's must be
         ! the same numbers, or the open-edge overwrite carries flux through the
         ! unmasked widths (measured: u 1.3e-4 at the land faces, every field,
         ! also at 1x1).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "file"'//NL// &
               "max_depth = 3000.0"//NL// &
               "[output]"//NL// &
               'bathymetry_file = "'//COAST_FILE//'"'//NL// &
               "output_to_file = false"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "open"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("bthx_ffull_w4", "bthx_ffull_w8")
         ! Full-Flather open edge (cfl = dt*Cg*idx_cu at the edge face, which in
         ! the corner ghost row reads the model's wall-ghost metric).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "open"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               'flather_form = "full"'//NL// &
               "east_ext_u = 0.02"//NL
      case ("bthx_tidal_w4", "bthx_tidal_w8")
         ! Tidal west edge (eta target at the model time) + Flather east edge.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.05"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "tidal"'//NL// &
               'east = "open"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               "west_n_tidal = 2"//NL// &
               "west_tidal_amp = [0.5, 0.2]"//NL// &
               "west_tidal_phase = [0.0, 1.0]"//NL// &
               "west_tidal_omega = [1.4051890e-4, 1.4544410e-4]"//NL
      case ("bthx_tides_w4", "bthx_tides_w8", "bthx_sal_w4", "bthx_sal_w8")
         ! Equilibrium body tide (the `eta_forcing` seam) on a lon-lat sector,
         ! with a tidal west edge: the wide solve copies in and exchanges
         ! `eta_forcing` once per solve and receives the model time.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 0.2"//NL// &
               "dy = 0.2"//NL// &
               "[ocean.grid]"//NL// &
               'grid_config = "spherical"'//NL// &
               "lon_west = 0.0"//NL// &
               "lat_south = 20.0"//NL// &
               "rad_earth = 6.371e6"//NL// &
               'coriolis_scheme = "planetary"'//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.eos]"//NL// &
               'eos = "wright"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               'wind_config = "2gyre"'//NL// &
               "taux_magnitude = 0.1"//NL// &
               "[ocean.bc]"//NL// &
               'west = "tidal"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               "west_n_tidal = 4"//NL// &
               "west_tidal_amp = [0.4, 0.2, 0.1, 0.08]"//NL// &
               "west_tidal_phase = [0.3, 1.1, 2.0, 4.0]"//NL// &
               "west_tidal_omega = [1.4051890e-4, 1.4544410e-4, 0.7292117e-4, 0.6759774e-4]"//NL// &
               "obc_tidal_nodal = true"//NL// &
               "[ocean.tides]"//NL// &
               "enable = true"//NL// &
               'constituents = "M2,S2,K1,O1"'//NL// &
               'ref_date = "2020-03-15"'//NL// &
               "add_nodal = true"//NL// &
               trim(sal_s)
      case ("bthx_psurf_w4", "bthx_psurfv_w4", "bthx_psurfv_w8")
         ! Surface-pressure loading rides the same `eta_forcing` seam.  The load
         ! here is UNIFORM (no file-free non-uniform path exists), and the kernel
         ! reads only differences of eta_forcing, so this case CANNOT fail on the
         ! wide eta_forcing VALUES: it only runs the path.  `bthx_tides_*` (a
         ! body tide varying in space and time) is the case that tests them.
         ! `bthx_psurfv_*` is the same namelist with a spatially varying load
         ! written into `sf%p_surf` / `p_surf_atm` after setup (`apply_psurf_pattern`).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               "[ocean.forcing]"//NL// &
               "enable_components = true"//NL// &
               "[ocean.psurf]"//NL// &
               "enable = true"//NL// &
               "p_surf_const = 500.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "open"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("bthx_super_w4", "bthx_super_w8")
         ! MOM6 supergrid (non-periodic lon-lat patch): metrics from the file,
         ! windowed per rank -- the wide clone takes them from the owners.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "[ocean.grid]"//NL// &
               'grid_config = "supergrid"'//NL// &
               'supergrid_file = "'//SGB_FILE//'"'//NL// &
               'coriolis_scheme = "planetary"'//NL// &
               "rad_earth = 6.371e6"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.eos]"//NL// &
               'eos = "wright"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               'wind_config = "2gyre"'//NL// &
               "taux_magnitude = 0.1"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("bthx_porous_w4", "bthx_porous_w8")
         ! Porous barriers (the narrowed BT widths change once per outer step):
         ! re-entrant z* channel over a seamount, as `periodic_channel_zstar`.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = -1.0e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "zstar"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               "[ocean.porous]"//NL// &
               "enable = true"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("bthx_zfixed_w4", "bthx_zfixed_w8")
         ! z-level closed partial-step faces over a stepped seamount bed.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "z_fixed"'//NL// &
               "zfixed_closed_faces = true"//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 300.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               "[ocean.vmix]"//NL// &
               "use_kpp = false"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("periodic_channel_zstar")
         ! Re-entrant channel over a seamount, z* (ALE remap every step).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = -1.0e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "zstar"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               "[ocean.porous]"//NL// &
               "enable = true"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("visc_rem_zstar")
         ! Closed, cooled Cartesian spoon basin, MOM6 z* (the 300 m rim
         ! carries bed fillers), with the visc_rem chain (producer +
         ! forcing/renorm/bt_rem_from -- D1 follow-up: no longer the
         ! weighted BT-correction fold, which is retired).  visc_rem
         ! needs the implicit drag fold, which refuses an HBBL-distributed
         ! drag: bed-only drag.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "zstar"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "spoon"'//NL// &
               "max_depth = 3000.0"//NL// &
               "edge_depth = 300.0"//NL// &
               "slope_scale = 300000.0"//NL// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "q_heat = -60.0"//NL// &
               "[ocean.vdiff]"//NL// &
               "implicit_drag = true"//NL// &
               "[ocean.bdrag]"//NL// &
               'form = "quadratic"'//NL// &
               "cd = 3.0e-3"//NL// &
               "hbbl = 0.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("perx_open_south", "perx_clamped_south", "pery_open_west", "perxy_fplane", &
            "bthx_perxo_w4", "bthx_perxo_w8", "bthx_perxc_w4", "bthx_perxc_w8", &
            "bthx_peryo_w4", "bthx_perxy_w4")
         ! A periodic axis meeting a non-wall edge on the other axis (f-plane
         ! Cartesian seamount, 6 h of fast loop at n_inner = 20).  Decomposed
         ! along the periodic axis these used to differ from one rank: the
         ! open/clamped edge's eta ghost fill skipped the periodic x-ghost
         ! columns, leaving the corner at the wrap of Pass-1 ghost-row garbage
         ! (one rank) vs the exchange's (decomposed).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL
         select case (label)
         case ("perx_open_south", "bthx_perxo_w4", "bthx_perxo_w8")
            nml = nml//"[ocean.bc]"//NL// &
                  'west = "periodic"'//NL// &
                  'east = "periodic"'//NL// &
                  'south = "open"'//NL// &
                  'north = "wall"'//NL
         case ("perx_clamped_south", "bthx_perxc_w4", "bthx_perxc_w8")
            nml = nml//"[ocean.bc]"//NL// &
                  'west = "periodic"'//NL// &
                  'east = "periodic"'//NL// &
                  'south = "clamped"'//NL// &
                  "south_clamped_v = 0.01"//NL// &
                  'north = "wall"'//NL
         case ("pery_open_west", "bthx_peryo_w4")
            nml = nml//"[ocean.bc]"//NL// &
                  'west = "open"'//NL// &
                  'east = "wall"'//NL// &
                  'south = "periodic"'//NL// &
                  'north = "periodic"'//NL
         case default
            nml = nml//"[ocean.bc]"//NL// &
                  'west = "periodic"'//NL// &
                  'east = "periodic"'//NL// &
                  'south = "periodic"'//NL// &
                  'north = "periodic"'//NL
         end select
      case ("periodic_sponge")
         ! Re-entrant channel, periodic west/east, with a relaxing sponge
         ! band on the closed north edge -- the shape of the real Southern
         ! Ocean 1-degree configuration the periodic-seam / sponge-seam-ghost
         ! bug (this test's `bud` capture) was found on: a periodic axis
         ! carrying a physical-span-only relaxation on the orthogonal one.
         ! Legacy per-edge band sponge (not map-driven): simplest input
         ! that reaches `ocean_sponge_apply`/`ocean_sponge_apply_tracers`
         ! and the seam-ghost refresh gated on `sponge_seam` in
         ! `rdb_ocean_dyn.F90`.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.2"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "sponge"'//NL// &
               "sponge_width = 3"//NL// &
               "sponge_strength = 1.0e-2"//NL// &
               "sponge_relax_tracers = true"//NL
      case ("drain_ratio", "drain_ratio_h3", "drain_ratio_weno5", "drain_ratio_weno7", &
            "drain_ratio_weno9")
         ! Windowed tracer-advection drain (`dt_tracer_advect_ratio = 4`, 12
         ! windows in N_STEPS) on a re-entrant seamount channel (periodic
         ! x: the drain reads tile and wrap ghosts), a small dx so the
         ! accumulated window Courant number exceeds 0.5 and the sub-cycle
         ! runs more than one pass.  `drain_ratio_h3` swaps in the
         ! `ppm_h3` drain reconstruction and the OM3 interval order
         ! (`diabatic_first = .false.`, pred_corr only).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = "//trim(sng)//NL// &
               "dx = 250.0"//NL// &
               "dy = 250.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 1.0"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 1000.0"//NL// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "q_heat = -100.0"//NL// &
               "[ocean.vmix]"//NL// &
               "dt_therm_ratio = 4"//NL// &
               "dt_tracer_advect_ratio = 4"//NL// &
               trim(drain_extra)// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("wetdry_shoal")
         ! Emergent shoal under dynamic wet/dry (`[ocean.wetdry]`): a seamount
         ! whose summit sits exactly at rest level (4 central cells seed dry,
         ! on all three seam crossings of the 2x1 / 1x2 / 2x2 splits), driven
         ! by a constant wind so the front sloshes through a ~3-cell radius and
         ! the wet/dry hysteresis flips both ways on both sides of each seam.
         ! Same text as tests/test_ocean_wetdry_engine.F90 (which asserts the
         ! flips on one rank).  `ppm_limit_pos` is the
         ! positivity limiter the wet/dry continuity needs.  There is no bottom
         ! drag, so a stronger wind drives the thin surface layer past the console's
         ! CFL panic threshold within the 96 steps.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 4000.0"//NL// &
               "dy = 4000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.015"//NL// &
               "wind_stress_y = 0.015"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2.0"//NL// &
               "edge_depth = 0.0"//NL// &
               "slope_scale = 28000.0"//NL// &
               'wind_config = "constant"'//NL// &
               "[ocean.continuity]"//NL// &
               "ppm_limit_pos = true"//NL// &
               "[ocean.wetdry]"//NL// &
               "enable = true"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("wetdry_periodic")
         ! The shoal with periodic west/east: px = 1 wraps locally every
         ! substep, px > 1 turns the wrap into a seam.  Meridional wind only:
         ! a zonal wind on a periodic channel has no wall to stop it and the
         ! reference itself runs away (CFL panic) by step 96.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 4000.0"//NL// &
               "dy = 4000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.0"//NL// &
               "wind_stress_y = 0.02"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2.0"//NL// &
               "edge_depth = 0.0"//NL// &
               "slope_scale = 28000.0"//NL// &
               'wind_config = "constant"'//NL// &
               "[ocean.continuity]"//NL// &
               "ppm_limit_pos = true"//NL// &
               "[ocean.wetdry]"//NL// &
               "enable = true"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("wetdry_file")
         ! An emergent shoal whose bathymetry is READ from a file (the windowed
         ! per-rank reader): a plateau at 0.07 m, inside the hysteresis band
         ! [dry_depth, rewet_depth) = [0.05, 0.10), straddles the seams, so the
         ! seed of every seam ghost matters.  (Measured: the reader already fills
         ! seam ghosts from the file, so `engine_setup`'s cold-start exchange of
         ! `wd_wet_dyn` is not what this case exercises.)
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 4000.0"//NL// &
               "dy = 4000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.02"//NL// &
               "wind_stress_y = 0.02"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "file"'//NL// &
               "max_depth = 0.4"//NL// &
               'wind_config = "constant"'//NL// &
               "[output]"//NL// &
               'bathymetry_file = "'//WD_BATHY_FILE//'"'//NL// &
               "output_to_file = false"//NL// &
               "[ocean.continuity]"//NL// &
               "ppm_limit_pos = true"//NL// &
               "[ocean.wetdry]"//NL// &
               "enable = true"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("dtbt_reset", "dtbt_reset_period")
         ! Re-entrant channel with a Gaussian TRENCH (peak_depth > max_depth) at the
         ! domain centre, which on the odd 27 x 19 grid is the middle of cell (14, 10):
         ! the unique deepest, hence CFL-controlling, cell.  It is the first/last
         ! column and row of a 2x1 / 1x2 tile, so its limit reads h across the seam.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.2"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 3000.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("wetdry_tidal_flat")
         ! Tidal flat: a beach (file bathymetry, 0.02 m at the west wall deepening
         ! to 1.0 m by i = 8, east edge column floored at 0.6 m) plus two shoals on the line j = 9.5 (one
         ! beside the east edge, one on the i-seam), under an M2-like TIDAL east
         ! edge: the shoreline and the shoals wet and dry with the tide, the
         ! open edge is split by py > 1 and the front reaches the corner where
         ! the j seam meets it.  Sigma.  Surface heat with the thin-column ramp
         ! (`heat_full_depth`), which reads the total depth of every column.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 4000.0"//NL// &
               "dy = 4000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.0"//NL// &
               "wind_stress_y = 0.0"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "file"'//NL// &
               "max_depth = 2.0"//NL// &
               'wind_config = "constant"'//NL// &
               "[output]"//NL// &
               'bathymetry_file = "'//WDT_BATHY_FILE//'"'//NL// &
               "output_to_file = false"//NL// &
               "[ocean.continuity]"//NL// &
               "ppm_limit_pos = true"//NL// &
               "[ocean.wetdry]"//NL// &
               "enable = true"//NL// &
               "heat_full_depth = 0.5"//NL// &
               "[ocean.thermo]"//NL// &
               "q_heat = 200.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "tidal"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               "east_n_tidal = 1"//NL// &
               "east_tidal_amp = [0.25]"//NL// &
               "east_tidal_phase = [0.0]"//NL// &
               "east_tidal_omega = [1.4051890e-4]"//NL
      case ("wetdry_open_flat")
         ! The beach turned north-south (shallow north, 1.0 m at the south edge)
         ! under a TIDAL south edge and a Flather OPEN east edge (an open x open
         ! corner); shoals near the south edge at the i seam, beside the east edge
         ! and on the i seam (edge columns floored at 0.6 m).
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 4000.0"//NL// &
               "dy = 4000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.0"//NL// &
               "wind_stress_y = 0.0"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "file"'//NL// &
               "max_depth = 2.0"//NL// &
               'wind_config = "constant"'//NL// &
               "[output]"//NL// &
               'bathymetry_file = "'//WDO_BATHY_FILE//'"'//NL// &
               "output_to_file = false"//NL// &
               "[ocean.continuity]"//NL// &
               "ppm_limit_pos = true"//NL// &
               "[ocean.wetdry]"//NL// &
               "enable = true"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "open"'//NL// &
               'south = "tidal"'//NL// &
               'north = "wall"'//NL// &
               "south_n_tidal = 1"//NL// &
               "south_tidal_amp = [0.25]"//NL// &
               "south_tidal_phase = [0.0]"//NL// &
               "south_tidal_omega = [1.4051890e-4]"//NL
      case ("tracer_ppm_h3")
         ! Re-entrant channel (periodic west/east) over a seamount, sigma, with
         ! the ppm_h3 horizontal tracer advection (Huynh edges + limiter, a
         ! 4-point stencil: radius 2 < nghost 3).  Periodic x makes the
         ! per-step path read tracer ghosts across the seam on every tile
         ! boundary and across the wrap.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.2"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1500.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               "[ocean.vmix]"//NL// &
               'tracer_advection_scheme = "ppm_h3"'//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("open_obc")
         ! Tidal west edge (eta target) + Flather open east edge.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 10000.0"//NL// &
               "dy = 10000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.05"//NL// &
               "wind_stress_y = 0.02"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "zstar_sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 200.0"//NL// &
               "slope_scale = 40000.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "tidal"'//NL// &
               'east = "open"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               "west_n_tidal = 1"//NL// &
               "west_tidal_amp = [0.5]"//NL// &
               "west_tidal_phase = [0.0]"//NL// &
               "west_tidal_omega = [1.4051890e-4]"//NL
      case ("obc_data", "obc_data_orlanski", "obc_data_periodic")
         ! The ocean of a larger model, uneven along the edges and in time, over a seamount whose foot meets
         ! them: tidal west, open east and north; with radiating layers; north alone on a periodic channel.
         nml = common// &
               "[ocean.data]"//NL//"max_fields = 20"//NL// &
               "[grid]"//NL//"nx = "//trim(snx)//NL//"ny = "//trim(sny)//NL//"nghost = 3"//NL// &
               "dx = 10000.0"//NL//"dy = 10000.0"//NL// &
               "[physics]"//NL//"coriolis_f = 1.0e-4"//NL//"wind_stress_x = 0.05"//NL// &
               "[vcoord]"//NL//'vcoord_type = "zstar_sigma"'//NL// &
               "[ocean.topo]"//NL//'topo_config = "seamount"'//NL//"max_depth = 2000.0"//NL// &
               "edge_depth = 200.0"//NL//"slope_scale = 40000.0"//NL// &
               "[ocean.obc_data]"//NL//"ssh_offset = 0.1"//NL//'north_file = "'//SEA_N_FILE//'"'//NL
         if (label /= "obc_data_periodic") &
            nml = nml//'west_file = "'//SEA_W_FILE//'"'//NL//'east_file = "'//SEA_E_FILE//'"'//NL
         nml = nml//"[ocean.bc]"//NL//'south = "wall"'//NL//'north = "open"'//NL
         if (label == "obc_data_periodic") then
            nml = nml//'west = "periodic"'//NL//'east = "periodic"'//NL
         else
            nml = nml//'west = "tidal"'//NL//'east = "open"'//NL// &
                  "west_n_tidal = 1"//NL//"west_tidal_amp = [0.5]"//NL//"west_tidal_phase = [0.0]"//NL// &
                  "west_tidal_omega = [1.4051890e-4]"//NL
         end if
         if (label == "obc_data_orlanski") &
            nml = nml//'radiation_scheme = "orlanski"'//NL//'flather_form = "full"'//NL// &
                  "nudge_tau_in = 7200.0"//NL//"nudge_tau_out = 864000.0"//NL
      case ("obc_clamped_xy")
         ! Clamped constant inflow on one x edge and one y edge, walls on the
         ! others: every edge is a fusable mode (wall zero or clamp), so the
         ! stand-alone BC sweeps are skipped and the clamped values come out of
         ! the Pass 2b / 2c selects.  bebt = 0.1 (default), bt_halo 0.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 10000.0"//NL// &
               "dy = 10000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.05"//NL// &
               "wind_stress_y = 0.02"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 200.0"//NL// &
               "slope_scale = 40000.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "clamped"'//NL// &
               "west_clamped_u = 0.01"//NL// &
               'east = "wall"'//NL// &
               'south = "clamped"'//NL// &
               "south_clamped_v = 0.01"//NL// &
               'north = "wall"'//NL
      case ("obc_flather_ns")
         ! Flather south + tidal north edge, walls west / east: the u wall BC is
         ! fused (mode < 3 on both x edges) while v keeps its stand-alone sweep.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 10000.0"//NL// &
               "dy = 10000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.05"//NL// &
               "wind_stress_y = 0.02"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 200.0"//NL// &
               "slope_scale = 40000.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "open"'//NL// &
               'north = "tidal"'//NL// &
               "north_n_tidal = 1"//NL// &
               "north_tidal_amp = [0.5]"//NL// &
               "north_tidal_phase = [0.0]"//NL// &
               "north_tidal_omega = [1.4051890e-4]"//NL
      case ("obc_epbl")
         ! Flather east edge, sigma, EPBL, cooled surface. Ghost columns of the open edge
         ! feed the owned boundary face through horizontal viscosity, so with FMA
         ! contraction a ghost's rounding depended on its position in the tile (nvfortran
         ! CPU, 4x1, AVX2). It needs this stratification, forcing and 24 x 16 tile (nghost
         ! 4, 10 layers) to trigger. CI's AVX2 pins reproduce it; an AVX-512 build may not.
         ! Caught by the compat matrix DECOMP leg.
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[mpi]"//NL// &
               "px = "//trim(spx)//NL// &
               "py = "//trim(spy)//NL// &
               "[time]"//NL// &
               "t_end = 21600.0"//NL// &
               "dt_fixed = 900.0"//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = 10"//NL// &
               "[tracer]"//NL// &
               "initial_temperature = 9.0"//NL// &
               "initial_salinity = 34.8"//NL// &
               "T_init_surface = 16.0"//NL// &
               "T_init_bottom = 3.0"//NL// &
               "S_init_surface = 34.6"//NL// &
               "S_init_bottom = 35.0"//NL// &
               "[ocean.bt]"//NL// &
               "auto_n_inner = true"//NL// &
               'split_scheme = "'//scheme//'"'//NL// &
               bt_extra// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               "nu_4 = 1.0e11"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[ocean.eos]"//NL// &
               'eos = "linear"'//NL// &
               "[ocean.ic]"//NL// &
               "T_ref = 10.0"//NL// &
               "S_ref = 35.0"//NL// &
               "alpha_T = 0.2"//NL// &
               "beta_S = 0.77"//NL// &
               "rho_0 = 1027.0"//NL// &
               "[ocean.bdrag]"//NL// &
               'form = "quadratic"'//NL// &
               "cd = 0.003"//NL// &
               "bg_vel = 0.05"//NL// &
               "hbbl = 0.0"//NL// &
               "[ocean.vdiff]"//NL// &
               "implicit_drag = true"//NL// &
               "[grid]"//NL// &
               "nx = 24"//NL// &
               "ny = 16"//NL// &
               "nghost = 4"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "wind_stress_y = 0.0"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "spoon"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 300.0"//NL// &
               "slope_scale = 150000.0"//NL// &
               'wind_config = "constant"'//NL// &
               "coriolis_beta = 2.0e-11"//NL// &
               "coriolis_y_ref = 160000.0"//NL// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "q_heat = -60.0"//NL// &
               "[ocean.vmix]"//NL// &
               "use_kpp = false"//NL// &
               "[ocean.epbl]"//NL// &
               "enable = true"//NL// &
               "mld_use_prev_guess = true"//NL// &
               'mstar_scheme = "om4"'//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "open"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("chapman_obc")
         ! Chapman radiation on the east AND north edges (both split by the
         ! decomposition: py > 1 splits the east line, px > 1 the north one)
         ! over a seamount, driven by a tidal west edge and an asymmetric
         ! wind so the wave reaches both Chapman edges inside the run.  The
         ! edge-mean eta target and the SW-corner phase-speed scale are
         ! global quantities; a per-rank partial mean breaks the compare.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 10000.0"//NL// &
               "dy = 10000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.05"//NL// &
               "wind_stress_y = 0.02"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 500.0"//NL// &
               "slope_scale = 40000.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "tidal"'//NL// &
               'east = "chapman"'//NL// &
               'south = "wall"'//NL// &
               'north = "chapman"'//NL// &
               "west_n_tidal = 1"//NL// &
               "west_tidal_amp = [0.5]"//NL// &
               "west_tidal_phase = [0.0]"//NL// &
               "west_tidal_omega = [1.4051890e-4]"//NL
      case ("tripolar", "redi_cfl_fold", "drain_ratio_fold", "drain_ratio_fold_h3", "eulz_tripolar", &
            "perturb_temp_tripolar")
         ! Analytic tripolar cap (59N-83N, phi_join 74N) closed by the north
         ! fold, periodic in x, under a constant wind, with the double-Drake
         ! land walls reaching the fold line at asymmetric columns (1 and
         ! nx/4 mirror to nx and 3nx/4+1).  Its own x extent, nx = 30 at
         ! 12 deg (360/26 is inexact): every split of the launched rank
         ! count runs, so 2x1 and 4x1 (8/8/7/7 — uneven) and 2x2 fold
         ! through the distributed fold exchange, 1xN through the local
         ! kernels.  `compare` is size-agnostic.
         nml = common// &
               "[grid]"//NL// &
               "nx = 30"//NL// &
               "ny = 24"//NL// &
               "nghost = 3"//NL// &
               "dx = 12.0"//NL// &
               "dy = 1.0"//NL// &
               "[ocean.grid]"//NL// &
               'grid_config = "tripolar"'//NL// &
               "lon_west = 0.0"//NL// &
               "lat_south = 59.0"//NL// &
               "phi_join = 74.0"//NL// &
               "lon_pole = 0.0"//NL// &
               "rad_earth = "//trim(rad_earth_s)//NL// &
               'coriolis_scheme = "planetary"'//NL// &
               "[physics]"//NL// &
               "wind_stress_x = "//trim(wind_s)//NL// &
               "wind_stress_y = "//trim(wind_y_s)//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "'//trim(str_merge("eulerian_z", "sigma     ", label == "eulz_tripolar"))//'"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "double_drake"'//NL// &
               "max_depth = 1000.0"//NL// &
               "slope_scale = 0.2"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "tripolar_fold"'//NL
         if (label == "drain_ratio_fold" .or. label == "drain_ratio_fold_h3") then
            ! Windowed tracer drain (ratio 4) across the tripolar fold.  A
            ! 1/100-size planet (rad_earth) brings the accumulated window
            ! Courant number above 0.5 so the sub-cycle runs >1 pass, and
            ! the cap rows (fold seam) carry the flow; thermodynamics on.
            nml = nml// &
                  "[ocean.thermo]"//NL// &
                  "enable_thermodynamics = true"//NL// &
                  "q_heat = -100.0"//NL// &
                  "[ocean.vmix]"//NL// &
                  "dt_therm_ratio = 4"//NL// &
                  "dt_tracer_advect_ratio = 4"//NL
         end if
         if (label == "perturb_temp_tripolar") then
            ! Cold-start temperature perturbation (`perturb_temp_amp`) on the tripolar cap: land
            ! (the double-Drake walls), the periodic x seam and the north fold. The field is a hash
            ! of the global indices, applied on every rank's tile including its ghost ring before
            ! the init-time exchange, so the decomposed T must be bitwise the serial one.
            nml = nml// &
                  "[ocean.ic]"//NL// &
                  "perturb_temp_amp = 0.05"//NL// &
                  "perturb_seed = 11"//NL
         end if
         if (label == "redi_cfl_fold") then
            ! Redi at a diffusivity far above the explicit-diffusion limit
            ! with `check_diffusive_cfl`: the cell CFL (a cross-rank max) sets
            ! n_itt > 1 passes, each followed by a tracer-halo refresh that
            ! must cross the fold and the periodic seam.
            nml = nml// &
                  "[ocean.eos]"//NL// &
                  'eos = "wright"'//NL// &
                  "[ocean.slopes]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.redi]"//NL// &
                  "enable = true"//NL// &
                  "khtr = 2.0e6"//NL// &
                  "check_diffusive_cfl = true"//NL
         end if
      case ("spherical", "closures", "closures_lb", "closures_win", "gm_ebt_struct", "gm_fgnv", "meke_gm_work", "meke_ku_visc", &
            "hvisc_om3_floors", "vmix_no_interior", "tidal_files", "tidal_files_periodic", "tidal_polzin", &
            "bbl_lotw", "hvisc_kh_points", "diabatic_end", "hvisc_thin_layer", &
            "hvisc_biharm_stress", "eulz_epbl_mle", "body_tide_nodal")
         ! Lon-lat sector, spoon basin, Wright EOS.  "closures" adds the
         ! lateral and vertical parameterisation set on top (EPBL instead of
         ! KPP, Fox-Kemper MLE, GM + MEKE, Redi, kappa-shear, tidal mixing,
         ! convective adjustment, geothermal heating, tracer hdiff).  The
         ! OM3-parity labels (the `select case` after the block below) each
         ! add ONE feature to this basin.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = "//trim(sng)//NL// &
               "dx = 1.0"//NL// &
               "dy = 1.0"//NL// &
               "[ocean.grid]"//NL// &
               'grid_config = "spherical"'//NL// &
               "lon_west = 0.0"//NL// &
               "lat_south = 20.0"//NL// &
               "rad_earth = 6.371e6"//NL// &
               'coriolis_scheme = "planetary"'//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "'//trim(str_merge("zstar     ", str_merge("eulerian_z", "sigma     ", label == "eulz_epbl_mle"), &
                                                 label == "diabatic_end"))//'"'//NL// &
               "[ocean.eos]"//NL// &
               'eos = "wright"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "spoon"'//NL// &
               "max_depth = 3000.0"//NL// &
               "edge_depth = 300.0"//NL// &
               "slope_scale = 300000.0"//NL// &
               'wind_config = "2gyre"'//NL// &
               "taux_magnitude = 0.1"//NL
         ! `body_tide_nodal`: the equilibrium body tide (four constituents, with the
         ! nodal correction, per-cell `tides_build_struct` sin/cos on the lon-lat
         ! tile) plus a tidal west edge on the same four constituents with
         ! `obc_tidal_nodal` (host phase reduction + `safe_cos`).  Every other
         ! label keeps four walls.
         if (label == "body_tide_nodal") then
            sph_bc = "[ocean.bc]"//NL// &
                     'west = "tidal"'//NL// &
                     'east = "wall"'//NL// &
                     'south = "wall"'//NL// &
                     'north = "wall"'//NL// &
                     "west_n_tidal = 4"//NL// &
                     "west_tidal_amp = [0.4, 0.2, 0.1, 0.08]"//NL// &
                     "west_tidal_phase = [0.3, 1.1, 2.0, 4.0]"//NL// &
                     "west_tidal_omega = [1.4051890e-4, 1.4544410e-4, 0.7292117e-4, 0.6759774e-4]"//NL// &
                     "obc_tidal_nodal = true"//NL// &
                     "[ocean.tides]"//NL// &
                     "enable = true"//NL// &
                     'constituents = "M2,S2,K1,O1"'//NL// &
                     'ref_date = "2020-03-15"'//NL// &
                     "add_nodal = true"//NL
         else if (label == "tidal_files_periodic") then
            sph_bc = "[ocean.bc]"//NL// &
                     'west = "periodic"'//NL// &
                     'east = "periodic"'//NL// &
                     'south = "wall"'//NL// &
                     'north = "wall"'//NL
         else
            sph_bc = "[ocean.bc]"//NL// &
                     'west = "wall"'//NL// &
                     'east = "wall"'//NL// &
                     'south = "wall"'//NL// &
                     'north = "wall"'//NL
         end if
         nml = nml//sph_bc
         if (label == "closures" .or. label == "closures_win") then
            ! closures: diag_counters, the kappa-shear run counters and their end-of-run collectives
            ! (`counters_report`, from engine_exit_data) on every rank count; diagnostic only, so
            ! the fields stay bitwise the serial run.
            ! closures_win: the same set with the kappa-shear active-window Picard sweeps and two
            ! step-search refinement trials (column-local, so decomposition-exact like the rest).
            ks_extra = "diag_counters = true"//NL
            if (label == "closures_win") ks_extra = "active_window = true"//NL//"dt_refine_trials = 2"//NL
            nml = nml// &
                  "[ocean.vmix]"//NL// &
                  "use_kpp = false"//NL// &
                  "[ocean.epbl]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.foxkemper]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.slopes]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.gm]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.meke]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.redi]"//NL// &
                  "enable = true"//NL// &
                  "khtr = 100.0"//NL// &
                  "[ocean.kappa_shear]"//NL// &
                  "enable = true"//NL//ks_extra// &
                  "[ocean.tidal_mixing]"//NL// &
                  "enable = true"//NL// &
                  "e_uniform = 1.0e-3"//NL// &
                  "[ocean.conv]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.geothermal]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.hdiff]"//NL// &
                  "kappa_h = 100.0"//NL
         end if
         ! closures_lb: the closures set with the kappa-shear cross-rank load balancing,
         ! longest-first column order and a multi-tracer Redi batch switched on.
         if (label == "closures_lb") then
            nml = nml// &
                  "[ocean.vmix]"//NL// &
                  "use_kpp = false"//NL// &
                  "[ocean.epbl]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.foxkemper]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.slopes]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.gm]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.meke]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.redi]"//NL// &
                  "enable = true"//NL// &
                  "khtr = 100.0"//NL// &
                  "tracer_batch = 2"//NL// &
                  "[ocean.kappa_shear]"//NL// &
                  "enable = true"//NL// &
                  "load_balance = true"//NL// &
                  "longest_first = true"//NL// &
                  "[ocean.tidal_mixing]"//NL// &
                  "enable = true"//NL// &
                  "e_uniform = 1.0e-3"//NL// &
                  "[ocean.conv]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.geothermal]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.hdiff]"//NL// &
                  "kappa_h = 100.0"//NL
         end if
         select case (label)
         case ("eulz_epbl_mle")
            ! eulerian_z (legacy per-stage vertical advection + h rescale)
            ! with EPBL and Fox-Kemper MLE: the pair that once drifted at
            ! round-off under ssp_rk2.
            nml = nml// &
                  "[ocean.vmix]"//NL// &
                  "use_kpp = false"//NL// &
                  "[ocean.epbl]"//NL// &
                  "enable = true"//NL// &
                  'mstar_scheme = "om4"'//NL// &
                  "mld_use_prev_guess = true"//NL// &
                  "[ocean.foxkemper]"//NL// &
                  "enable = true"//NL// &
                  "use_mom_mixrate = true"//NL// &
                  "mld_decay_time = 86400.0"//NL
         case ("gm_ebt_struct")
            ! GM with the EBT vertical structure of KhTh (the structure is the
            ! wave-speed slot's `ebt_struct`, a per-cell field read at both
            ! cells of every face).
            nml = nml// &
                  "[ocean.slopes]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.wavespeed]"//NL// &
                  "enable = true"//NL// &
                  "use_ebt = true"//NL// &
                  "[ocean.gm]"//NL// &
                  "enable = true"//NL// &
                  "khth = 500.0"//NL// &
                  "use_ebt_struct = true"//NL
         case ("gm_fgnv")
            ! GM with the FGNV streamfunction (a tridiagonal BVP per face
            ! column on the cg1 of the two bounding cells).
            nml = nml// &
                  "[ocean.slopes]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.wavespeed]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.gm]"//NL// &
                  "enable = true"//NL// &
                  "khth = 500.0"//NL// &
                  "use_fgnv = true"//NL// &
                  "fgnv_filter_scale = 0.1"//NL
         case ("meke_gm_work")
            ! MEKE sourced from the work of the final bolus transports, fed
            ! back into the VarMix KhTh (`khth_fac`) so the source reaches
            ! the state: with the feedback off the MEKE field alone changes.
            nml = nml// &
                  "[ocean.slopes]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.wavespeed]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.varmix]"//NL// &
                  "enable = true"//NL// &
                  "khth = 500.0"//NL// &
                  "[ocean.gm]"//NL// &
                  "enable = true"//NL// &
                  "khth = 500.0"//NL// &
                  'gm_src_form = "work"'//NL// &
                  "[ocean.meke]"//NL// &
                  "enable = true"//NL// &
                  "gmcoeff = 0.15"//NL// &
                  "damping = 1.0e-6"//NL// &
                  "khth_fac = 1.0"//NL// &
                  "alpha_grid = 1.0"//NL
         case ("meke_ku_visc")
            ! MOM6-sign MEKE eddy viscosity (OM3 MEKE_VISCOSITY_COEFF_KU = 1.0) added to the
            ! Smagorinsky per-face harmonic viscosity: the face average reads `ku` one cell
            ! across every tile seam, so a stale ghost `ku` breaks bit-identity.
            nml = nml// &
                  "[ocean.slopes]"//NL// &
                  "enable = true"//NL// &
                  "[ocean.gm]"//NL// &
                  "enable = true"//NL// &
                  "khth = 500.0"//NL// &
                  "[ocean.meke]"//NL// &
                  "enable = true"//NL// &
                  "gmcoeff = 0.15"//NL// &
                  "damping = 1.0e-6"//NL// &
                  "alpha_grid = 1.0"//NL// &
                  "ku_visc_coeff = 1.0"//NL
         case ("vmix_no_interior")
            ! No interior (shear / PP81) closure: KPP boundary layer only.
            nml = nml// &
                  "[ocean.vmix]"//NL// &
                  'interior_closure = "none"'//NL
         case ("tidal_files", "tidal_files_periodic", "tidal_polzin")
            ! Tidal mixing with `tideamp` and `h2` read from a whole-grid
            ! file (each rank reads its own band); `tidal_polzin` adds the
            ! Polzin stretched-height vertical profile. `_periodic` is
            ! re-entrant in x: the ghost `kv` at the wrap must come from the
            ! columns across it, not from the reader's extended edge.
            nml = nml//tidal_files_nml(TIDE_FILE)
            if (label == "tidal_polzin") nml = nml//'profile = "polzin"'//NL
         case ("bbl_lotw")
            ! Law-of-the-wall BBL tracer mixing: needs the per-face viscous
            ! BBL (bbl_glue + a bottom drag with hbbl > 0) under it.
            nml = nml// &
                  "[ocean.vdiff]"//NL// &
                  "hvel_mom6 = true"//NL// &
                  "bbl_glue = true"//NL// &
                  "[ocean.bdrag]"//NL// &
                  'form = "quadratic"'//NL// &
                  "cd = 3.0e-3"//NL// &
                  "hbbl = 10.0"//NL// &
                  "bg_vel = 0.1"//NL// &
                  "[ocean.bbl_mixing]"//NL// &
                  "enable = true"//NL
         case ("diabatic_end")
            ! OM3 ordering of the thermo interval: surface heat flux +
            ! KPP vertical tracer diffusion applied at the interval end,
            ! then the ALE remap (pred_corr only; the loop skips ssp_rk2).
            nml = nml// &
                  "[ocean.thermo]"//NL// &
                  "enable_thermodynamics = true"//NL// &
                  "q_heat = -100.0"//NL// &
                  "[ocean.vmix]"//NL// &
                  "dt_therm_ratio = 2"//NL// &
                  "diabatic_first = false"//NL
         end select
      case ("obc_radiation_sponge", "obc_sponge_east")
         ! Orlanski-radiating open south edge with tracer reservoirs, a
         ! clamped (inflow) north edge, and a relaxing sponge band west.
         sponge_w = "sponge"
         sponge_e = "wall"
         if (label == "obc_sponge_east") then
            sponge_w = "wall"
            sponge_e = "sponge"
         end if
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 10000.0"//NL// &
               "dy = 10000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 500.0"//NL// &
               "slope_scale = 40000.0"//NL// &
               'wind_config = "2gyre"'//NL// &
               "taux_magnitude = 0.05"//NL// &
               "[ocean.bc]"//NL// &
               'west = "'//trim(sponge_w)//'"'//NL// &
               'east = "'//trim(sponge_e)//'"'//NL// &
               'south = "open"'//NL// &
               'north = "clamped"'//NL// &
               "north_clamped_v = -0.01"//NL// &
               "sponge_width = 3"//NL// &
               "sponge_strength = 1.0e-4"//NL// &
               "sponge_relax_tracers = true"//NL// &
               'radiation_scheme = "orlanski"'//NL// &
               "res_lscale_out = 20000.0"//NL// &
               "res_lscale_in = 20000.0"//NL
      case ("file_readers", "file_readers_zstar_full", "file_readers_zstar")
         ! The three per-rank windowed readers (supergrid, bathymetry, z-level T/S IC) on
         ! files the test writes, with the global 1-degree physics: z_fixed closed
         ! partial-step faces, fv_mom6 PGF, Redi on the closed-face path, and Fox-Kemper
         ! MLE (EPBL supplies the MLD and replaces KPP). z_fixed levels are tanh-stretched
         ! so the mixed layer spans several layers; with uniform layers MLE moves nothing.
         nml = common// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "[ocean.grid]"//NL// &
               'grid_config = "supergrid"'//NL// &
               'supergrid_file = "'//SG_FILE//'"'//NL// &
               'coriolis_scheme = "planetary"'//NL// &
               "rad_earth = 6.371e6"//NL// &
               "[physics]"//NL// &
               "wind_stress_x = 0.08"//NL// &
               "wind_stress_y = 0.0"//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "file"'//NL// &
               "max_depth = 3000.0"//NL// &
               "[output]"//NL// &
               'bathymetry_file = "'//BATHY_FILE//'"'//NL// &
               "output_to_file = false"//NL// &
               "[ocean.zinit]"//NL// &
               "enable = true"//NL// &
               'source = "file"'//NL// &
               'file = "'//ZINIT_FILE//'"'//NL// &
               "[ocean.pgf]"//NL// &
               'form = "fv_mom6"'//NL// &
               "[ocean.coriolis]"//NL// &
               'form = "sadourny_energy"'//NL// &
               "[ocean.eos]"//NL// &
               'eos = "wright"'//NL// &
               "[ocean.bdrag]"//NL// &
               'form = "quadratic"'//NL// &
               "cd = 3.0e-3"//NL// &
               "hbbl = 10.0"//NL// &
               "bg_vel = 0.1"//NL// &
               "[ocean.redi]"//NL// &
               "enable = true"//NL// &
               "khtr = 600.0"//NL// &
               "[ocean.vmix]"//NL// &
               "use_kpp = false"//NL// &
               "[ocean.epbl]"//NL// &
               "enable = true"//NL// &
               "[ocean.foxkemper]"//NL// &
               "enable = true"//NL// &
               "ce = 0.08"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("sea_ice", "sea_ice_transport")
         ! Sea ice on the ocean's decomposition (thermo, EVP dynamics, ice-to-ocean stress
         ! blend; category transport off for `sea_ice`, on for `sea_ice_transport`). Cold,
         ! cooled re-entrant channel over a seamount under oblique wind, partial cover.
         ! `dt_therm_ratio = 2` runs EVP every step and thermo every other step.
         ! `cfl_trunc = 0.01` is deliberately tight so the CFL clip fires on live values.
         ! The periodic edge puts ice across a wrap seam on every factorisation. The column
         ! sits a few hundredths of a degree above the liquidus; otherwise the basal flux
         ! melts every cell at the first thermo window and EVP and transport have nothing
         ! to move.
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[mpi]"//NL// &
               "px = "//trim(spx)//NL// &
               "py = "//trim(spy)//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 900.0"//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = 4"//NL// &
               "[tracer]"//NL// &
               "initial_temperature = -1.83"//NL// &
               "initial_salinity = 34.0"//NL// &
               "T_init_surface = -1.82"//NL// &
               "T_init_bottom = -1.835"//NL// &
               "[ocean.bt]"//NL// &
               "auto_n_inner = true"//NL// &
               'split_scheme = "'//scheme//'"'//NL// &
               bt_extra// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               'lateral_closure = "smagorinsky"'//NL// &
               "smag_ah = true"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[grid]"//NL// &
               "nx = "//trim(snx)//NL// &
               "ny = "//trim(sny)//NL// &
               "nghost = 3"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.4e-4"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "wind_stress_y = 0.04"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 1000.0"//NL// &
               "edge_depth = 800.0"//NL// &
               "slope_scale = 60000.0"//NL// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "q_heat = -100.0"//NL// &
               "[ocean.vmix]"//NL// &
               "dt_therm_ratio = 2"//NL// &
               "[ocean.ice]"//NL// &
               "enable = true"//NL// &
               "ncat = 5"//NL// &
               "nk_ice = 2"//NL// &
               "air_temp = -20.0"//NL// &
               "restore_lambda = 20.0"//NL// &
               "sw_down = 0.0"//NL// &
               "dynamics = true"//NL// &
               "evp_sub_steps = 30"//NL// &
               "cfl_trunc = 0.01"//NL// &
               "project_ci = true"//NL// &
               "transport = "//str_merge("true ", "false", label == "sea_ice_transport")//NL// &
               "adv_substeps = 2"//NL// &
               "[ocean.ice_ic]"//NL// &
               'conc_config = "uniform"'//NL// &
               "h_ice = 1.0"//NL// &
               "conc = 0.7"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL
      case ("sea_ice_fold", "sea_ice_fold_nodyn")
         ! Sea ice on the tripolar cap (A7, #143): the `tripolar` grid / land /
         ! fold + the `sea_ice_transport` ice block (cold column just above
         ! the liquidus, partial uniform cover, CFL clip live, `project_ci`,
         ! 2 advective substeps), under an oblique wind so the ice drifts
         ! into the fold row.  `_nodyn` switches the EVP off.
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[mpi]"//NL// &
               "px = "//trim(spx)//NL// &
               "py = "//trim(spy)//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 900.0"//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = 4"//NL// &
               "[tracer]"//NL// &
               "initial_temperature = -1.83"//NL// &
               "initial_salinity = 34.0"//NL// &
               "T_init_surface = -1.82"//NL// &
               "T_init_bottom = -1.835"//NL// &
               "[ocean.bt]"//NL// &
               "auto_n_inner = true"//NL// &
               'split_scheme = "'//scheme//'"'//NL// &
               bt_extra// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               'lateral_closure = "smagorinsky"'//NL// &
               "smag_ah = true"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[grid]"//NL// &
               "nx = 30"//NL// &
               "ny = 24"//NL// &
               "nghost = 3"//NL// &
               "dx = 12.0"//NL// &
               "dy = 1.0"//NL// &
               "[ocean.grid]"//NL// &
               'grid_config = "tripolar"'//NL// &
               "lon_west = 0.0"//NL// &
               "lat_south = 59.0"//NL// &
               "phi_join = 74.0"//NL// &
               "lon_pole = 0.0"//NL// &
               "rad_earth = 6.378e6"//NL// &
               'coriolis_scheme = "planetary"'//NL// &
               "[physics]"//NL// &
               "wind_stress_x = 0.1"//NL// &
               "wind_stress_y = 0.04"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "double_drake"'//NL// &
               "max_depth = 1000.0"//NL// &
               "slope_scale = 0.2"//NL// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "q_heat = -100.0"//NL// &
               "[ocean.vmix]"//NL// &
               "dt_therm_ratio = 2"//NL// &
               "[ocean.ice]"//NL// &
               "enable = true"//NL// &
               "ncat = 5"//NL// &
               "nk_ice = 2"//NL// &
               "air_temp = -20.0"//NL// &
               "restore_lambda = 20.0"//NL// &
               "sw_down = 0.0"//NL// &
               ice_dyn// &
               "transport = true"//NL// &
               "adv_substeps = 2"//NL// &
               "[ocean.ice_ic]"//NL// &
               'conc_config = "uniform"'//NL// &
               "h_ice = 1.0"//NL// &
               "conc = 0.7"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "tripolar_fold"'//NL
      case ("bulk_flux", "bulk_flux_ice", "bulk_flux_fold", "bulk_flux_sw", "bulk_flux_fw", &
            "bulk_flux_ice_fw", "bulk_flux_bl", "bulk_flux_bl_epbl", "bulk_flux_bl_sw", "bulk_flux_bl_fold", &
            "bulk_flux_bl_ratio2", "bulk_flux_ice_fold", "bulk_flux_fw_mass", "bulk_flux_fw_mass_fold", &
            "fw_mass_deferred", "fw_mass_deferred_nowin", "fw_mass_thin")
         ! Atmosphere-driven bulk forcing (`[ocean.atm_forcing]`, `[ocean.bulk_flux]`): nine
         ! non-uniform prescribed fields, regridded per rank into stress, heat and freshwater
         ! fluxes, averaged to faces across rank seams. Variants: `_ice` (open-water fraction
         ! scales fluxes), `_fold` (stress across the tripolar fold), `_sw` (two-band
         ! shortwave, so the diurnal and penetration terms feed heat), `_fw*` (virtual or
         ! mass P-E freshwater, incl. the deferred OM3 order and thin-cell pass-down), `_bl*`
         ! (boundary layer deeper than the top interface in a periodic-x basin, so KPP or
         ! EPBL read ghost-column fluxes and `kv`).
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[mpi]"//NL// &
               "px = "//trim(spx)//NL// &
               "py = "//trim(spy)//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 900.0"//NL// &
               'start_date = "2000-06-21"'//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = "//str_merge("10", "4 ", &
                                         index(label, "bulk_flux_bl") == 1 .or. label == "fw_mass_thin")//NL// &
               "[ocean.bt]"//NL// &
               "auto_n_inner = true"//NL// &
               'split_scheme = "'//scheme//'"'//NL// &
               bt_extra// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               'lateral_closure = "smagorinsky"'//NL// &
               "smag_ah = true"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[ocean.eos]"//NL// &
               'eos = "wright"'//NL
         if (label == "bulk_flux_sw" .or. label == "bulk_flux_bl_sw") then
            nml = nml//"[ocean.thermo]"//NL// &
                  "enable_thermodynamics = true"//NL// &
                  "sw_pen_frac = 0.6"//NL// &
                  'sw_source = "q_sw"'//NL
         else
            nml = nml//"[ocean.thermo]"//NL// &
                  "enable_thermodynamics = true"//NL
         end if
         nml = nml// &
               "[ocean.forcing]"//NL// &
               "enable_components = true"//NL// &
               trim(str_merge('freshwater = "virtual"'//NL, repeat(" ", 23), &
                              label == "bulk_flux_fw" .or. label == "bulk_flux_ice_fw"))// &
               fw_mass_keys(label)// &
               "[ocean.bulk_flux]"//NL// &
               "enable = true"//NL// &
               "n_iter = 5"//NL// &
               "z_wind = 10.0"//NL// &
               "z_ta = 10.0"//NL
         if (label == "bulk_flux_bl_epbl") then
            nml = nml//"[ocean.vmix]"//NL// &
                  "use_kpp = false"//NL// &
                  "[ocean.epbl]"//NL// &
                  "enable = true"//NL
         end if
         if (label == "bulk_flux_ice" .or. label == "bulk_flux_ice_fw" .or. label == "bulk_flux_ice_fold") then
            wl = ATM_COLD_LIST
            if (label == "bulk_flux_ice_fold") wl = ATM_CRSE_COLD_LIST
            nml = nml// &
                  "[tracer]"//NL// &
                  "initial_temperature = -1.83"//NL// &
                  "initial_salinity = 34.0"//NL// &
                  "T_init_surface = -1.82"//NL// &
                  "T_init_bottom = -1.835"//NL// &
                  "[ocean.atm_forcing]"//NL// &
                  "enable = true"//NL// &
                  'time_mode = "interannual"'//NL// &
                  'filelist_tas = "'//trim(wl)//'"'//NL// &
                  'filelist_huss = "'//trim(wl)//'"'//NL// &
                  'filelist_uas = "'//trim(wl)//'"'//NL// &
                  'filelist_vas = "'//trim(wl)//'"'//NL// &
                  'filelist_psl = "'//trim(wl)//'"'//NL// &
                  'filelist_rlds = "'//trim(wl)//'"'//NL// &
                  'filelist_rsds = "'//trim(wl)//'"'//NL// &
                  'filelist_prra = "'//trim(wl)//'"'//NL// &
                  'filelist_prsn = "'//trim(wl)//'"'//NL// &
                  "[ocean.vmix]"//NL// &
                  "dt_therm_ratio = 2"//NL// &
                  "[ocean.ice]"//NL// &
                  "enable = true"//NL// &
                  "ncat = 5"//NL// &
                  "nk_ice = 2"//NL// &
                  "restore_lambda = 20.0"//NL// &
                  "dynamics = true"//NL// &
                  "evp_sub_steps = 30"//NL// &
                  "cfl_trunc = 0.01"//NL// &
                  "project_ci = true"//NL// &
                  "transport = true"//NL// &
                  "adv_substeps = 2"//NL// &
                  "[ocean.ice_ic]"//NL// &
                  'conc_config = "uniform"'//NL// &
                  "h_ice = 1.0"//NL// &
                  "conc = 0.7"//NL
         else
            wl = ATM_WARM_LIST
            if (label == "bulk_flux_fold" .or. label == "bulk_flux_fw_mass_fold") wl = ATM_CRSE_LIST
            if (index(label, "bulk_flux_bl") == 1) wl = ATM_COLD_LIST
            if (label == "bulk_flux_bl_fold") wl = ATM_CRSE_COLD_LIST
            nml = nml// &
                  "[tracer]"//NL// &
                  "initial_temperature = 12.0"//NL// &
                  "initial_salinity = 35.0"//NL// &
                  "T_init_surface = 20.0"//NL// &
                  "T_init_bottom = 4.0"//NL// &
                  "[ocean.atm_forcing]"//NL// &
                  "enable = true"//NL// &
                  'time_mode = "interannual"'//NL// &
                  'filelist_tas = "'//trim(wl)//'"'//NL// &
                  'filelist_huss = "'//trim(wl)//'"'//NL// &
                  'filelist_uas = "'//trim(wl)//'"'//NL// &
                  'filelist_vas = "'//trim(wl)//'"'//NL// &
                  'filelist_psl = "'//trim(wl)//'"'//NL// &
                  'filelist_rlds = "'//trim(wl)//'"'//NL// &
                  'filelist_rsds = "'//trim(wl)//'"'//NL// &
                  'filelist_prra = "'//trim(wl)//'"'//NL// &
                  'filelist_prsn = "'//trim(wl)//'"'//NL
         end if
         if (label == "bulk_flux_bl_ratio2") then
            nml = nml//"[ocean.vmix]"//NL// &
                  "dt_therm_ratio = 2"//NL// &
                  "diabatic_first = false"//NL
         end if
         if (label == "fw_mass_deferred") then
            nml = nml//"[ocean.vmix]"//NL// &
                  "dt_therm_ratio = 2"//NL// &
                  "diabatic_first = false"//NL// &
                  "dt_tracer_advect_ratio = 2"//NL
         end if
         if (label == "fw_mass_deferred_nowin") then
            nml = nml//"[ocean.vmix]"//NL// &
                  "dt_therm_ratio = 2"//NL// &
                  "diabatic_first = false"//NL
         end if
         if (label == "bulk_flux_fold" .or. label == "bulk_flux_bl_fold" .or. &
             label == "bulk_flux_ice_fold" .or. label == "bulk_flux_fw_mass_fold") then
            ! Coarse (30 x 10 degree) atmosphere source.  The default
            ! conservative flux regrid (`fluxes_regrid` is not set) overflows
            ! its per-target-cell candidate cap (`REGRID_NMAX_CAP`) on the
            ! tripolar cap with a fine (5-degree) source, even on one rank:
            ! a serial limitation independent of the decomposition.  The
            ! 10-degree latitude spacing keeps a source centre (85N) poleward
            ! of `phi_join`, so the bilinear state regrid has a meridional
            ! gradient over the whole cap, not only in longitude.
            nml = nml// &
                  "[grid]"//NL// &
                  "nx = 30"//NL// &
                  "ny = 24"//NL// &
                  "nghost = 3"//NL// &
                  "dx = 12.0"//NL// &
                  "dy = 1.0"//NL// &
                  "[ocean.grid]"//NL// &
                  'grid_config = "tripolar"'//NL// &
                  "lon_west = 0.0"//NL// &
                  "lat_south = 59.0"//NL// &
                  "phi_join = 74.0"//NL// &
                  "lon_pole = 0.0"//NL// &
                  "rad_earth = 6.378e6"//NL// &
                  'coriolis_scheme = "planetary"'//NL// &
                  "[vcoord]"//NL// &
                  'vcoord_type = "sigma"'//NL// &
                  "[ocean.topo]"//NL// &
                  'topo_config = "double_drake"'//NL// &
                  "max_depth = "//trim(str_merge("100.0 ", "1000.0", label == "bulk_flux_bl_fold"))//NL// &
                  "slope_scale = 0.2"//NL// &
                  "[ocean.bc]"//NL// &
                  'west = "periodic"'//NL// &
                  'east = "periodic"'//NL// &
                  'south = "wall"'//NL// &
                  'north = "tripolar_fold"'//NL
         else
            nml = nml// &
                  "[grid]"//NL// &
                  "nx = "//trim(snx)//NL// &
                  "ny = "//trim(sny)//NL// &
                  "nghost = 3"//NL// &
                  "dx = 1.0"//NL// &
                  "dy = 1.0"//NL// &
                  "[ocean.grid]"//NL// &
                  'grid_config = "spherical"'//NL// &
                  "lon_west = 0.0"//NL// &
                  "lat_south = 20.0"//NL// &
                  "rad_earth = 6.371e6"//NL// &
                  'coriolis_scheme = "planetary"'//NL// &
                  "[vcoord]"//NL// &
                  'vcoord_type = "sigma"'//NL// &
                  "[ocean.topo]"//NL// &
                  'topo_config = "spoon"'//NL// &
                  "max_depth = 3000.0"//NL// &
                  "edge_depth = 300.0"//NL// &
                  "slope_scale = 300000.0"//NL
            if (index(label, "bulk_flux_bl") == 1) then
               ! 100 m / ten layers; the spoon's rim stays deeper than 60 m.
               nml = nml(:index(nml, "[ocean.topo]") - 1)// &
                     "[ocean.topo]"//NL// &
                     'topo_config = "spoon"'//NL// &
                     "max_depth = 100.0"//NL// &
                     "edge_depth = 60.0"//NL// &
                     "slope_scale = 300000.0"//NL
            end if
            if (label == "bulk_flux_ice" .or. label == "bulk_flux_ice_fw" .or. index(label, "bulk_flux_bl") == 1) then
               nml = nml//"[ocean.bc]"//NL// &
                     'west = "periodic"'//NL// &
                     'east = "periodic"'//NL// &
                     'south = "wall"'//NL// &
                     'north = "wall"'//NL
            else
               nml = nml//"[ocean.bc]"//NL// &
                     'west = "wall"'//NL// &
                     'east = "wall"'//NL// &
                     'south = "wall"'//NL// &
                     'north = "wall"'//NL
            end if
         end if
      case default
         error stop "test_ocean_decomp_bitid_mpi: unknown case"
      end select
      ! The closed partial-step faces on both geometric coordinates.  The
      ! `zstar_full` twin's 1500 m fine zone (nz/3 = 1 layer) leaves every
      ! column shallower than that — the northern shelf and the ridge crest
      ! — as one partial cell over three fillers, so its mask (built per
      ! rank from the exchanged bathymetry) and its on-target seed both
      ! straddle the rank seams.
      if (label == "file_readers") then
         nml = nml//"[vcoord]"//NL// &
               'vcoord_type = "z_fixed"'//NL// &
               "zfixed_closed_faces = true"//NL// &
               'z_fixed_profile = "tanh"'//NL// &
               "z_fixed_dz_top = 100.0"//NL
      else if (label == "file_readers_zstar_full") then
         nml = nml//"[vcoord]"//NL// &
               'vcoord_type = "zstar_full"'//NL// &
               "zstar_h_surf_target = 1500.0"//NL// &
               "zfixed_closed_faces = true"//NL
      else if (label == "file_readers_zstar") then
         ! MOM6 z*: the z_fixed staircase (the same fillers, the same mask)
         ! with every live layer dilated by the column's (H + eta)/H each
         ! regrid, and the IC seeded on the eta = 0 target.
         nml = nml//"[vcoord]"//NL// &
               'vcoord_type = "zstar"'//NL// &
               "zfixed_closed_faces = true"//NL
      end if
      if (label /= "file_readers" .and. label /= "file_readers_zstar_full" .and. &
          label /= "file_readers_zstar" .and. label /= "wetdry_file" .and. &
          label /= "wetdry_tidal_flat" .and. label /= "wetdry_open_flat" .and. &
          index(label, "bthx_coast") /= 1) then
         nml = nml//"[output]"//NL// &
               "output_to_file = false"//NL
      end if
   end function case_nml

   pure function tidal_files_nml(path) result(nml)
      !! `[ocean.tidal_mixing]` with `tideamp` and `h2` read from the file `path`.
      character(len=*), intent(in) :: path
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")

      nml = "[ocean.tidal_mixing]"//NL// &
            "enable = true"//NL// &
            "e_compute = true"//NL// &
            'tideamp_source = "file"'//NL// &
            'tideamp_file = "'//path//'"'//NL// &
            'h2_source = "file"'//NL// &
            'h2_file = "'//path//'"'//NL// &
            "kd_max = 0.1"//NL// &
            'energy_limiter = "reinject"'//NL// &
            'bed_share = "lump"'//NL
   end function tidal_files_nml

   function icecav_nml(label, scheme, px, py) result(nml)
      !! Sea ice beside an ice-shelf cavity: a closed 26 x 18 box (400 m, 20 km cells) with a flat 100 m
      !! draft over its south-west corner and ice (concentration 0.9) everywhere else, a wind pressing it
      !! onto the shelf's x-face and y-face fronts and the convex corner.  `icecav_cice*`: the CICE-port ice;
      !! `icecav_sis2*`: the SIS2-derived ice.  The shelf is 15 x 12 cells (front inside a tile on every
      !! split, the seams of 2 x 1, 1 x 2 and 4-rank layouts cross it); `*_seam`: 13 x 9 cells, the front
      !! lies ON the 2-rank seams (columns 13 | 14, rows 9 | 10).
      character(len=*), intent(in) :: label, scheme
      integer, intent(in) :: px, py
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=:), allocatable :: ice, x1, y1, bt_force, wind, temp, xedge
      character(len=16) :: sx1, sy1, sdx
      logical :: seam, cice

      bt_force = ""
      if (forced_width() >= 0) bt_force = "bt_halo = "//itoa(forced_width())//NL
      seam = index(label, "_seam") > 0
      cice = index(label, "icecav_cice") == 1
      temp = str_merge("-1.5", "-1.8", cice)
      xedge = str_merge("periodic", "wall", index(label, "_per") > 0)
      if (index(label, "_fold") > 0) then
         ! the tripolar cap (periodic west/east, the north fold; 30 x 24) with the file draft of the
         ! `cavity_*_fold` cases (a shelf over the last eight rows below the fold line, a grounded block)
         if (cice) then
            nml = cice_ice_nml("cice_ice_fold", scheme, px, py)
         else
            nml = case_nml("sea_ice_fold", scheme, px, py)//"[ocean.forcing]"//NL//"enable_components = true"//NL
         end if
         nml = nml//"[ocean.pgf]"//NL//'form = "fv_mom6"'//NL//"p_top_in_bc = true"//NL// &
               "[ocean.eos]"//NL//'eos = "linear"'//NL//'tfreeze_set = "isomip"'//NL// &
               "[ocean.cavity_dyn]"//NL//"enable = true"//NL//'draft_config = "file"'//NL// &
               'draft_file = "'//DRAFT_ICECAV_FOLD_FILE//'"'//NL//'draft_var = "iceDraft"'//NL// &
               'draft_sign = "elevation"'//NL//"h_min_cavity = 100.0"//NL// &
               "[ocean.tdrag]"//NL//"enable = true"//NL//'form = "quadratic"'//NL//"cd = 2.5e-3"//NL// &
               "[ocean.cavity_melt]"//NL//"enable = true"//NL//'exchange_law = "const_gamma"'//NL// &
               "gamma_t = 2.2e-2"//NL//"gamma_s = -1.0"//NL//"cdrag_top = 2.5e-3"//NL// &
               "s_ice = 0.0"//NL//"far_field_depth = 10.0"//NL
         return
      end if
      write (sx1, '(f12.1)') real(merge(SHELF_NX_SEAM, SHELF_NX, seam), wp)*ICECAV_DX
      write (sy1, '(f12.1)') real(merge(SHELF_NY_SEAM, SHELF_NY, seam), wp)*ICECAV_DX
      write (sdx, '(f12.1)') ICECAV_DX
      sdx = adjustl(sdx)
      x1 = trim(adjustl(sx1))
      y1 = trim(adjustl(sy1))
      if (cice) then
         ice = "[ocean.ice]"//NL//"enable = true"//NL//'scheme = "cice"'//NL// &
               "ncat = 5"//NL//"nilyr = 4"//NL//"hfreeze = 10.0"//NL// &
               "dynamics = true"//NL//"transport = true"//NL// &
               "[ocean.ice_thermo]"//NL//"update_ocn_f = true"//NL// &
               "[ocean.ice_dyn]"//NL//'advection = "remap"'//NL//"ndte = 40"//NL// &
               "[ocean.ice_atm]"//NL//"uni_tas = 255.0"//NL//"uni_rlds = 180.0"//NL// &
               "uni_uas = -14.0"//NL//"uni_vas = -10.0"//NL
         wind = "wind_stress_x = -0.1"//NL//"wind_stress_y = -0.06"//NL
      else
         ice = "[ocean.ice]"//NL//"enable = true"//NL//'scheme = "sis2"'//NL// &
               "ncat = 5"//NL//"nk_ice = 2"//NL//"hfreeze = 10.0"//NL// &
               "transport = true"//NL//"adv_substeps = 2"//NL// &
               "air_temp = -20.0"//NL//"restore_lambda = 15.0"//NL// &
               "dynamics = true"//NL//"evp_sub_steps = 120"//NL
         wind = "wind_stress_x = -0.2"//NL//"wind_stress_y = -0.12"//NL
      end if
      ice = ice//"[ocean.ice_ic]"//NL//'conc_config = "uniform"'//NL// &
            "h_ice = 1.0"//NL//"conc = 0.9"//NL//"h_snow = 0.1"//NL//"t_ice = -8.0"//NL
      nml = "[sim]"//NL//'sim_type = "ocean"'//NL// &
            "[mpi]"//NL//"px = "//itoa(px)//NL//"py = "//itoa(py)//NL// &
            "[time]"//NL//"t_end = 86400.0"//NL//"dt_fixed = 600.0"//NL// &
            "[nonhydrostatic]"//NL//"nz_layers = 4"//NL// &
            "[tracer]"//NL//"initial_temperature = "//temp//NL//"initial_salinity = 34.0"//NL// &
            "T_init_surface = "//temp//NL//"T_init_bottom = "//temp//NL// &
            "[ocean.bt]"//NL//"auto_n_inner = true"//NL// &
            'split_scheme = "'//scheme//'"'//NL//bt_force// &
            "[ocean.hvisc]"//NL//"nu_h = 200.0"//NL// &
            "[ocean.diag]"//NL//"enabled = false"//NL// &
            "[grid]"//NL//"nx = "//itoa(NX_G)//NL//"ny = "//itoa(NY_G)//NL//"nghost = 3"//NL// &
            "dx = "//trim(sdx)//NL//"dy = "//trim(sdx)//NL// &
            "[physics]"//NL//"coriolis_f = -1.4e-4"//NL//wind// &
            "[vcoord]"//NL//'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL//'topo_config = "flat"'//NL//"max_depth = 400.0"//NL// &
            "[ocean.thermo]"//NL//"enable_thermodynamics = true"//NL// &
            "[ocean.forcing]"//NL//"enable_components = true"//NL// &
            "[ocean.vmix]"//NL//"dt_therm_ratio = 2"//NL// &
            "[ocean.pgf]"//NL//'form = "fv_mom6"'//NL//"p_top_in_bc = true"//NL// &
            "[ocean.eos]"//NL//'eos = "linear"'//NL//'tfreeze_set = "isomip"'//NL// &
            "[ocean.bc]"//NL//'west = "'//xedge//'"'//NL//'east = "'//xedge//'"'//NL// &
            'south = "wall"'//NL//'north = "wall"'//NL// &
            "[output]"//NL//"output_to_file = false"//NL//ice// &
            "[ocean.cavity_dyn]"//NL//"enable = true"//NL//'draft_config = "flat"'//NL// &
            "draft_depth = 100.0"//NL// &
            "draft_x1 = "//x1//NL//"draft_y1 = "//y1//NL//"h_min_cavity = 50.0"//NL// &
            "[ocean.tdrag]"//NL//"enable = true"//NL//'form = "quadratic"'//NL//"cd = 2.5e-3"//NL// &
            "[ocean.cavity_melt]"//NL//"enable = true"//NL//'exchange_law = "const_gamma"'//NL// &
            "gamma_t = 2.2e-2"//NL//"gamma_s = -1.0"//NL//"cdrag_top = 2.5e-3"//NL// &
            "s_ice = 0.0"//NL//"far_field_depth = 10.0"//NL
   end function icecav_nml

   function cice_ice_nml(label, scheme, px, py) result(nml)
      !! The CICE-port sea ice (`[ocean.ice] scheme = 'cice'`) on the ocean's decomposition (stage A,
      !! no fold): the full step (import, atmosphere, thermodynamics + ITD, dynamics with the category
      !! strength, remap transport, ridging, hand-off) on a cold column just above the liquidus under an
      !! oblique wind.  `cice_ice`: the re-entrant channel over a seamount (the ice crosses the wrap seam
      !! and every rank seam); `_obc`: open edges the ice crosses on all four sides; `_wall`: a closed
      !! flat basin; `_island`: a closed basin with an interior land block (land crossing the seams); `_bulk`: the channel under the prescribed atmosphere of
      !! `[ocean.atm_forcing]` (the atmosphere-prepare path with regridded, non-uniform fields).
      character(len=*), intent(in) :: label, scheme
      integer, intent(in) :: px, py
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=16) :: spx, spy, snx, sny
      character(len=:), allocatable :: bc, topo, atm, lbl
      logical :: led
      integer :: a_v, b_v
      character(len=:), allocatable :: bt_force

      ! Forced width (RDB_BITID_BT_HALO / `+w<W>`) on the decomposed legs, as `case_nml` does.
      bt_force = ""
      if (forced_width() >= 0) bt_force = "bt_halo = "//itoa(forced_width())//NL
      ! `<case>_led`: the case with the named-term ledger on
      led = .false.
      lbl = trim(label)
      if (len_trim(label) > 4) then
         if (label(len_trim(label) - 3:len_trim(label)) == "_led") then
            led = .true.
            lbl = label(1:len_trim(label) - 4)
         end if
      end if
      write (spx, '(i0)') px
      write (spy, '(i0)') py
      write (snx, '(i0)') NX_G
      write (sny, '(i0)') NY_G
      bc = "[ocean.bc]"//NL// &
           'west = "periodic"'//NL// &
           'east = "periodic"'//NL// &
           'south = "wall"'//NL// &
           'north = "wall"'//NL
      topo = "[ocean.topo]"//NL// &
             'topo_config = "seamount"'//NL// &
             "max_depth = 1000.0"//NL// &
             "edge_depth = 800.0"//NL// &
             "slope_scale = 60000.0"//NL
      atm = "[ocean.ice_atm]"//NL// &
            "uni_tas = 255.0"//NL// &
            "uni_rlds = 180.0"//NL// &
            "uni_uas = 8.0"//NL// &
            "uni_vas = 2.0"//NL
      if (lbl == "cice_ice_pp") then
         ! periodic in BOTH directions: the corner ghosts and both wraps, on every split
         bc = "[ocean.bc]"//NL// &
              'west = "periodic"'//NL// &
              'east = "periodic"'//NL// &
              'south = "periodic"'//NL// &
              'north = "periodic"'//NL
         topo = "[ocean.topo]"//NL// &
                'topo_config = "island"'//NL// &
                "max_depth = 1000.0"//NL// &
                "slope_scale = 0.15"//NL
      end if
      if (index(lbl, "cice_ice_obc") == 1 .or. lbl == "cice_ice_fw_mass_obc") then
         ! moving ice across open edges on all four sides, prescribed on two of them: the rank that owns an edge fills
         ! the ghosts beyond it, corners and the rows past a seam included
         bc = "[ocean.bc]"//NL// &
              'west = "open"'//NL// &
              'east = "open"'//NL// &
              'south = "open"'//NL// &
              'north = "open"'//NL// &
              "[ocean.ice_obc]"//NL// &
              'west = "prescribed"'//NL// &
              "west_conc = 0.9"//NL// &
              "west_h_ice = 1.5"//NL// &
              "west_h_snow = 0.2"//NL// &
              'east = "zero_gradient"'//NL// &
              'south = "zero_gradient"'//NL// &
              'north = "prescribed"'//NL// &
              "north_conc = 0.3"//NL// &
              "north_h_ice = 0.5"//NL
         if (index(lbl, "cice_ice_obc_file") == 1) then
            ! the same two edges from files that vary along the edge and in time, before and after the checkpoint
            call replace_once(bc, 'west = "prescribed"', 'west = "file"'//NL//'west_file = "'//EDGE_W_FILE//'"')
            call replace_once(bc, 'north = "prescribed"', 'north = "file"'//NL//'north_file = "'//EDGE_N_FILE//'"')
         end if
      end if
      if (lbl == "cice_ice_frazil" .or. lbl == "cice_ice_frzsus") then
         ! Supercooled, shallow, weakly stratified water (below): frazil fires in every column, next to
         ! every seam, and the viscous-BBL build (`bbl_thick` from the BBL density jump, read from both
         ! cells of a face) reaches the frazil-warmed surface layer.  Frazil writes T on PHYSICAL cells
         ! only; the engine re-fills T's ghosts after the ice step (`engine_refresh_temperature_ghosts`).
         ! Without it a y-seam face read a stale ghost and the split left the serial run at step 2 (found
         ! on the global 1-degree OM3 case at 1 x 16).
         topo = "[ocean.topo]"//NL// &
                'topo_config = "flat"'//NL// &
                "max_depth = 40.0"//NL
      end if
      if (lbl == "cice_ice_wall") then
         bc = "[ocean.bc]"//NL// &
              'west = "wall"'//NL// &
              'east = "wall"'//NL// &
              'south = "wall"'//NL// &
              'north = "wall"'//NL
         topo = "[ocean.topo]"//NL// &
                'topo_config = "flat"'//NL// &
                "max_depth = 1000.0"//NL
      end if
      if (lbl == "cice_ice_island") then
         bc = "[ocean.bc]"//NL// &
              'west = "wall"'//NL// &
              'east = "wall"'//NL// &
              'south = "wall"'//NL// &
              'north = "wall"'//NL
         topo = "[ocean.topo]"//NL// &
                'topo_config = "island"'//NL// &
                "max_depth = 1000.0"//NL// &
                "slope_scale = 0.15"//NL
      end if
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[mpi]"//NL// &
            "px = "//trim(spx)//NL// &
            "py = "//trim(spy)//NL// &
            "[time]"//NL// &
            "t_end = 86400.0"//NL// &
            "dt_fixed = 900.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 4"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = -1.83"//NL// &
            "initial_salinity = 34.0"//NL// &
            "T_init_surface = -1.82"//NL// &
            "T_init_bottom = -1.835"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            'split_scheme = "'//scheme//'"'//NL// &
            bt_force// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[grid]"//NL// &
            "nx = "//trim(snx)//NL// &
            "ny = "//trim(sny)//NL// &
            "nghost = 3"//NL// &
            "dx = 20000.0"//NL// &
            "dy = 20000.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = 1.4e-4"//NL// &
            "wind_stress_x = 0.1"//NL// &
            "wind_stress_y = 0.04"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "sigma"'//NL// &
            topo// &
            "[ocean.thermo]"//NL// &
            "enable_thermodynamics = true"//NL// &
            "[ocean.forcing]"//NL// &
            "enable_components = true"//NL// &
            "[ocean.vmix]"//NL// &
            "dt_therm_ratio = 2"//NL// &
            "[ocean.ice]"//NL// &
            "enable = true"//NL// &
            'scheme = "cice"'//NL// &
            "ncat = 5"//NL// &
            "nilyr = 4"//NL// &
            "hfreeze = 10.0"//NL// &
            "dynamics = true"//NL// &
            "transport = true"//NL// &
            "[ocean.ice_thermo]"//NL// &
            "update_ocn_f = true"//NL// &
            "[ocean.ice_dyn]"//NL// &
            'advection = "remap"'//NL// &
            "ndte = 10"//NL// &
            "[ocean.ice_ic]"//NL// &
            'conc_config = "uniform"'//NL// &
            "h_ice = 1.0"//NL// &
            "conc = 0.7"//NL// &
            "h_snow = 0.1"//NL// &
            "t_ice = -8.0"//NL// &
            atm// &
            bc// &
            "[output]"//NL// &
            "output_to_file = false"//NL
      if (lbl == "cice_ice_expl") then
         ! the pre-fix explicit ice-ocean coupling (implicit drag and time-mean tilt both off): the OFF side of the
         ! two defaults, bit-identical across decompositions like every other path
         call replace_once(nml, 'advection = "remap"'//NL, 'advection = "remap"'//NL//"implicit_ocean_drag = false"//NL// &
                           'tilt_ssh = "snapshot"'//NL)
      end if
      if (lbl == "cice_ice_r1") call replace_once(nml, "dt_therm_ratio = 2", "dt_therm_ratio = 1")
      if (lbl == "cice_ice_frzsus" .or. lbl == "cice_ice_fold_frz") then
         ! suspended frazil: the crystals are a tracer with physical-cell kernels of its own
         nml = nml//"[ocean.ice_frazil]"//NL//"enable = true"//NL//"radius = 2.0e-4"//NL
         ! the cap is 1000 m deep: only the surface freezing point leaves its bed supercooled
         if (lbl == "cice_ice_fold_frz") nml = nml//"pressure_dependent = false"//NL
      end if
      if (lbl == "cice_ice_frazil" .or. lbl == "cice_ice_frzsus" .or. lbl == "cice_ice_fold_frz") then
         ! below the freezing point (about -1.86 degC at S = 34) everywhere, colder at the bed (stable)
         call replace_once(nml, "initial_temperature = -1.83", "initial_temperature = -1.90")
         call replace_once(nml, "T_init_surface = -1.82", "T_init_surface = -1.90")
         call replace_once(nml, "T_init_bottom = -1.835", "T_init_bottom = -1.905")
         ! a weak halocline (0.1 psu, fresher on top): the KW99 stratification limit then crosses its
         ! threshold in the TOP layer, the one frazil warms, so `bbl_thick` depends on it
         call replace_once(nml, "initial_salinity = 34.0"//NL, "initial_salinity = 34.0"//NL// &
                           "S_init_surface = 33.95"//NL//"S_init_bottom = 34.05"//NL)
         ! The per-face viscous BBL (`bbl_per_face`) needs a positive HBBL: the OM3 bottom drag.  And the
         ! Wright EOS: under the default linear one the BBL density jump never limits the thickness here
         ! (`bbl_thick` saturates at the full-column value), so the stale ghost was invisible.
         nml = nml//"[ocean.bdrag]"//NL//'form = "quadratic"'//NL//"cd = 3.0e-3"//NL// &
               "hbbl = 10.0"//NL//"bg_vel = 0.1"//NL//"[ocean.eos]"//NL//'eos = "wright"'//NL
         if (lbl == "cice_ice_fold_frz") then
            ! 1000 m of water: 0.04 K would freeze 0.5 m of ice and close every lead
            call replace_once(nml, "initial_temperature = -1.90", "initial_temperature = -1.867")
            call replace_once(nml, "T_init_surface = -1.90", "T_init_surface = -1.866")
            call replace_once(nml, "T_init_bottom = -1.905", "T_init_bottom = -1.868")
         end if
      end if
      if (lbl == "cice_ice_epbl") then
         ! EPBL instead of KPP (its boundary-layer reads the same surface-flux ghosts)
         call replace_once(nml, "[ocean.vmix]"//new_line("a")// &
                           "dt_therm_ratio = 2"//new_line("a"), &
                           "[ocean.vmix]"//NL// &
                           "dt_therm_ratio = 2"//NL// &
                           "use_kpp = false"//NL// &
                           "[ocean.epbl]"//NL// &
                           "enable = true"//NL)
      end if
      if (lbl == "cice_ice_upwind") call replace_once(nml, 'advection = "remap"', 'advection = "upwind"')
      if (lbl == "cice_ice_sph" .or. lbl == "cice_ice_lat") then
         ! the channel on a lon-lat grid: latitude-dependent metrics (areas, spacings) under the uniform atmosphere
         call replace_once(nml, "[grid]"//new_line("a")// &
                           "nx = "//trim(snx)//new_line("a")// &
                           "ny = "//trim(sny)//new_line("a")// &
                           "nghost = 3"//new_line("a")// &
                           "dx = 20000.0"//new_line("a")// &
                           "dy = 20000.0"//new_line("a"), &
                           "[grid]"//NL// &
                           "nx = "//trim(snx)//NL// &
                           "ny = "//trim(sny)//NL// &
                           "nghost = 3"//NL// &
                           "dx = 1.0"//NL// &
                           "dy = 1.0"//NL// &
                           "[ocean.grid]"//NL// &
                           'grid_config = "spherical"'//NL// &
                           "lon_west = 0.0"//NL// &
                           "lat_south = 50.0"//NL// &
                           "rad_earth = 6.371e6"//NL// &
                           'coriolis_scheme = "planetary"'//NL)
         call replace_once(nml, "[physics]"//new_line("a")// &
                           "coriolis_f = 1.4e-4"//new_line("a")// &
                           "wind_stress_x = 0.1"//new_line("a")// &
                           "wind_stress_y = 0.04"//new_line("a"), &
                           "[physics]"//new_line("a")// &
                           "wind_stress_x = 0.1"//new_line("a")// &
                           "wind_stress_y = 0.04"//new_line("a"))
         call replace_once(nml, "[ocean.topo]"//new_line("a")// &
                           'topo_config = "seamount"'//new_line("a")// &
                           "max_depth = 1000.0"//new_line("a")// &
                           "edge_depth = 800.0"//new_line("a")// &
                           "slope_scale = 60000.0"//new_line("a"), "[ocean.topo]"//new_line("a")// &
                           'topo_config = "spoon"'//new_line("a")// &
                           "max_depth = 3000.0"//new_line("a")// &
                           "edge_depth = 300.0"//new_line("a")// &
                           "slope_scale = 300000.0"//new_line("a"))
      end if
      if (lbl == "cice_ice_lat") then
         ! the `latitudes` seed: ice only poleward of 59 N, so the southern tile of a 1x2 / 1x4 split holds none
         ! (an empty tile must stay empty and still take part in every exchange)
         call replace_once(nml, 'conc_config = "uniform"'//NL//"h_ice = 1.0"//NL//"conc = 0.7"//NL, &
                           'conc_config = "latitudes"'//NL//"h_ice = 1.0"//NL//"conc = 0.7"//NL// &
                           "arctic_edge = 59.0"//NL)
      end if
      if (lbl == "cice_ice_fw_mass" .or. lbl == "cice_ice_fw_mass_fold" .or. lbl == "cice_ice_fwm_rigid" .or. &
          lbl == "cice_ice_fw_mass_obc" .or. &
          lbl == "cice_ice_fwm_rigid_fold") then
         ! Real fresh-water mass with the sea ice's weight on the surface pressure (`freshwater = 'mass'`,
         ! `[ocean.psurf] ice_load`): the ice's water leaves and enters the layers as volume (`seaice_melt` ->
         ! `fw_net` -> the mass step, ratio 2: the in-stage thermo path) and its weight rides the `eta_forcing`
         ! seam.  The channel over the seamount (the ice crosses every rank seam) / the tripolar cap (below).
         call replace_once(nml, "[ocean.forcing]"//new_line("a")// &
                           "enable_components = true"//new_line("a"), &
                           "[ocean.forcing]"//NL// &
                           "enable_components = true"//NL// &
                           'freshwater = "mass"'//NL// &
                           "[ocean.psurf]"//NL// &
                           "enable = true"//NL// &
                           "ice_load = true"//NL)
      end if
      if (lbl == "cice_ice_fw_mass_obc") then
         ! the open edges read the ice's weight: the barotropic radiation acts on `eta - eta_ib`
         call replace_once(nml, "ice_load = true"//NL, "ice_load = true"//NL//"obc_inverse_barometer = true"//NL)
      end if
      if (lbl == "cice_ice_fwm_rigid" .or. lbl == "cice_ice_fwm_rigid_fold") then
         ! Rigid sea ice (`rigid_ice`: the dynamic surface pressure of the barotropic substeps reads eta and its
         ! substep-start copy in the first ghost ring, and its coefficient the load mass two rings out) and
         ! grounded ice (`ice_load_min_column`).  On the channel the cap binds over the seamount (columns
         ! shallower than 999.5 m float no ice at all), so both of its branches cross the seams.
         call replace_once(nml, "ice_load = true"//NL, "ice_load = true"//NL// &
                           "rigid_ice = true"//NL// &
                           "rigid_ice_mass = 100.0"//NL// &
                           "ice_load_min_column = "//merge("999.5", "  2.0", lbl == "cice_ice_fwm_rigid")//NL)
      end if
      if (index(lbl, "cice_ice_fold") == 1 .or. lbl == "cice_ice_fw_mass_fold" .or. lbl == "cice_ice_fwm_rigid_fold") then
         ! the tripolar cap of `sea_ice_fold` (59N-83N, phi_join 74N, double-Drake land reaching the fold line, closed by
         ! the north fold; 30 x 24, so 2x1 is 15|15 and 4x1 is 8/8/7/7) under the CICE-port ice: stage B
         call replace_once(nml, "[grid]"//new_line("a")// &
                           "nx = "//trim(snx)//new_line("a")// &
                           "ny = "//trim(sny)//new_line("a")// &
                           "nghost = 3"//new_line("a")// &
                           "dx = 20000.0"//new_line("a")// &
                           "dy = 20000.0"//new_line("a"), &
                           "[grid]"//NL// &
                           "nx = 30"//NL// &
                           "ny = 24"//NL// &
                           "nghost = 3"//NL// &
                           "dx = 12.0"//NL// &
                           "dy = 1.0"//NL// &
                           "[ocean.grid]"//NL// &
                           'grid_config = "tripolar"'//NL// &
                           "lon_west = 0.0"//NL// &
                           "lat_south = 59.0"//NL// &
                           "phi_join = 74.0"//NL// &
                           "lon_pole = 0.0"//NL// &
                           "rad_earth = 6.378e6"//NL// &
                           'coriolis_scheme = "planetary"'//NL)
         call replace_once(nml, "[physics]"//new_line("a")// &
                           "coriolis_f = 1.4e-4"//new_line("a")// &
                           "wind_stress_x = 0.1"//new_line("a")// &
                           "wind_stress_y = 0.04"//new_line("a"), &
                           "[physics]"//new_line("a")// &
                           "wind_stress_x = 0.1"//new_line("a")// &
                           "wind_stress_y = 0.04"//new_line("a"))
         call replace_once(nml, "[ocean.topo]"//new_line("a")// &
                           'topo_config = "seamount"'//new_line("a")// &
                           "max_depth = 1000.0"//new_line("a")// &
                           "edge_depth = 800.0"//new_line("a")// &
                           "slope_scale = 60000.0"//new_line("a"), "[ocean.topo]"//new_line("a")// &
                           'topo_config = "double_drake"'//new_line("a")// &
                           "max_depth = 1000.0"//new_line("a")// &
                           "slope_scale = 0.2"//new_line("a"))
         call replace_once(nml, 'south = "wall"'//NL//'north = "wall"'//NL, &
                           'south = "wall"'//NL//'north = "tripolar_fold"'//NL)
         call replace_once(nml, "[ocean.thermo]"//new_line("a")// &
                           "enable_thermodynamics = true"//new_line("a"), &
                           "[ocean.thermo]"//new_line("a")// &
                           "enable_thermodynamics = true"//new_line("a")// &
                           "q_heat = -100.0"//new_line("a"))
      end if
      if (index(lbl, "cice_ice_fold_obc") == 1) then
         ! the cap open to the south: land in the edge row, latitude-dependent metrics beyond it, a periodic axis
         ! across it, the fold on the other side
         call replace_once(nml, 'south = "wall"'//NL, 'south = "open"'//NL)
         nml = nml//"[ocean.ice_obc]"//NL//'south = "prescribed"'//NL//"south_conc = 0.5"//NL// &
               "south_h_ice = 0.8"//NL
         if (index(lbl, "_file") > 0) then
            ! a file line on a periodic axis: the ghosts past its ends wrap
            call replace_once(nml, 'south = "prescribed"', 'south = "file"'//NL//'south_file = "'//EDGE_FOLD_FILE//'"')
         end if
      end if
      if (index(lbl, "_fast") > 0) then
         ! landfast ice with the indicator on: grounded icebergs in patches across and along the rank seams, on the wrap
         ! column and on the fold row (`_fast`), the same patches in a map that changes every few hours, before and
         ! after the checkpoint (`_fast_map`, `_fold_fastmap`), and the holding force (`_fast_force`,
         ! `_fold_fastforce`)
         nml = nml//"[ocean.ice_fast]"//NL//"enable = true"//NL//"indicator = true"//NL
         if (index(lbl, "map") > 0) then
            nml = nml//'map_file = "'//str_merge(FAST_FOLD, FAST_FILE, index(lbl, "fold") > 0)//'"'//NL
         else
            nml = nml//'berg_file = "'//str_merge(FAST_FOLD, FAST_FILE, index(lbl, "fold") > 0)//'"'//NL
         end if
         if (index(lbl, "force") > 0) nml = nml//'berg_method = "force"'//NL
      end if
      if (lbl == "cice_ice_fold_edge") then
         ! ice only poleward of 66 N on a column at the liquidus without cooling: the southern rows carry no ice, so
         ! on a 1x4 split a tile is ice free (an empty tile must stay empty and still take part in every exchange,
         ! the fold's included) and the cold start seeds the cap through the fold
         call replace_once(nml, 'conc_config = "uniform"'//NL//"h_ice = 1.0"//NL//"conc = 0.7"//NL, &
                           'conc_config = "latitudes"'//NL//"h_ice = 1.0"//NL//"conc = 0.7"//NL// &
                           "arctic_edge = 66.0"//NL)
         call replace_once(nml, "q_heat = -100.0", "q_heat = 0.0")
      end if
      if (lbl == "cice_ice_bulk_fold") then
         ! the prescribed (regridded, non-uniform) cold atmosphere through the bulk forcing on the tripolar cap,
         ! with the CICE-port ice: the bulk-forcing / atmosphere-prepare path across the fold
         nml = case_nml("bulk_flux_ice_fold", scheme, px, py)
         call swap_to_cice(nml)
      end if
      if (lbl == "cice_ice_fw_mass_bfold") then
         ! The production shape: real fresh-water mass + the ice's weight + the atmosphere's pressure
         ! (`atm_load`, a NON-uniform `psl` regridded per rank) through the bulk forcing on the tripolar cap
         ! (periodic east-west, the north fold), the DEFERRED order at `dt_therm_ratio = 8` (pred_corr), the
         ! CICE-port ice with dynamics and transport.  Multi-rank bulk forcing is the path of the `bulk_flux_*`
         ! cases (the prescribed atmosphere files), no data-override reader needed.  The straight run is 48
         ! steps and the resume leg checkpoints at step 25: MID-interval (25 = 3*8 + 1), with the carried ice
         ! load and the in-flight fresh-water snapshot in the checkpoint.
         nml = case_nml("bulk_flux_ice_fold", scheme, px, py)
         call swap_to_cice(nml)
         call replace_once(nml, "[ocean.forcing]"//NL//"enable_components = true"//NL, &
                           "[ocean.forcing]"//NL//"enable_components = true"//NL//'freshwater = "mass"'//NL)
         ! the vmix group the bulk input carries (a group may appear once): ratio 8, deferred
         a_v = index(nml, "[ocean.vmix]")
         b_v = toml_table_end(nml, a_v)
         nml = nml(1:a_v - 1)//"[ocean.vmix]"//new_line("a")// &
               "dt_therm_ratio = 8"//new_line("a")// &
               "diabatic_first = false"//new_line("a")// &
               nml(b_v + 1:)
         nml = nml//"[ocean.psurf]"//NL// &
               "enable = true"//NL// &
               "ice_load = true"//NL// &
               "atm_load = true"//NL
         ! 'coszen' needs the 3-hourly rsds interval to divide the 8 x 900 s thermo interval; 'linear' does not
         call replace_once(nml, "[ocean.atm_forcing]"//NL//"enable = true"//NL//'time_mode = "interannual"'//NL, &
                           "[ocean.atm_forcing]"//NL//"enable = true"//NL//'sw_interp = "linear"'//NL// &
                           'time_mode = "interannual"'//NL)
      end if
      if (lbl == "cice_ice_bulk_cz" .or. lbl == "cice_ice_bulk_cz_fold") then
         ! The prescribed atmosphere with `sw_interp = 'coszen'` (the default) at a 7200 s thermo window
         ! (dt 900, ratio 8, the OM3 interval order `diabatic_first = .false.`) against 3-hourly `rsds`
         ! records.  The ocean's surface flux is the mean of the eight per-step fluxes of the interval
         ! (the coszen window handed to the atmosphere is the 900 s step, which divides the 10800 s
         ! record interval, so no step straddles an edge here); the per-step `rsds_step` that the
         ! CICE-port ice reads, the interval accumulator and its mid-interval restart are live.  The
         ! straddling kernels are exercised by the `_s` cases (ratio 1, steps that straddle).  The files' `rsds` differs from record to record and in
         ! longitude.  `_fold`: the tripolar cap (north fold, `px > 1` too).  The resume leg checkpoints at
         ! step 25 (mid-interval: 25 = 3*8 + 1).
         if (lbl == "cice_ice_bulk_cz") then
            nml = case_nml("bulk_flux_ice", scheme, px, py)
            call replace_all(nml, ATM_COLD_LIST, ATM_COLD_T_LIST)
         else
            nml = case_nml("bulk_flux_ice_fold", scheme, px, py)
            call replace_all(nml, ATM_CRSE_COLD_LIST, ATM_CRSE_COLD_T_LIST)
         end if
         call swap_to_cice(nml)
         call replace_once(nml, "[ocean.vmix]"//new_line("a")// &
                           "dt_therm_ratio = 2"//new_line("a"), &
                           "[ocean.vmix]"//new_line("a")// &
                           "dt_therm_ratio = 8"//new_line("a")// &
                           "diabatic_first = false"//new_line("a"))
      end if
      if (lbl == "cice_ice_bulk_cz_s" .or. lbl == "cice_ice_bulk_cz_s_fold") then
         ! The step ITSELF straddles a record edge: records every 4800 s (`sw_offset_s = 2400`), dt 900,
         ! `dt_therm_ratio = 1`, so the shortwave window is the step and 4800 is not a multiple of 900:
         ! most record edges fall inside a step.  Every consumer (the ocean's bulk `q_sw`, the CICE-port
         ! ice's `sw_down`) then reads a two-record mixture, so the neighbour-record views, their
         ! per-rank regrids and the straddle kernel move the compared fields (the ratio-8 `cice_ice_bulk_cz` cases
         ! no longer straddle: the ocean averages per-step shortwave, see there).
         if (lbl == "cice_ice_bulk_cz_s") then
            nml = case_nml("bulk_flux_ice", scheme, px, py)
            call replace_all(nml, ATM_COLD_LIST, ATM_COLD_B_LIST)
         else
            nml = case_nml("bulk_flux_ice_fold", scheme, px, py)
            call replace_all(nml, ATM_CRSE_COLD_LIST, ATM_CRSE_COLD_B_LIST)
         end if
         call swap_to_cice(nml)
         call replace_once(nml, "[ocean.vmix]"//new_line("a")// &
                           "dt_therm_ratio = 2"//new_line("a"), "[ocean.vmix]"//new_line("a")// &
                           "dt_therm_ratio = 1"//new_line("a"))
         call replace_once(nml, "[ocean.atm_forcing]"//NL//"enable = true"//NL, &
                           "[ocean.atm_forcing]"//NL//"enable = true"//NL//"sw_offset_s = 2400.0"//NL)
      end if
      if (lbl == "cice_ice_bulk" .or. lbl == "cice_ice_bulk_sw") then
         ! the lon-lat re-entrant channel of `bulk_flux_ice` (non-uniform prescribed atmosphere, regridded per
         ! rank) with the CICE-port ice in place of the SIS2 one
         nml = case_nml("bulk_flux_ice", scheme, px, py)
         call swap_to_cice(nml)
         if (label == "cice_ice_bulk_sw") then
            ! penetrating shortwave from the bulk `q_sw`: the through-ice shortwave also feeds `sw_net`, which the
            ! boundary layer reads in the ghost columns
            call replace_once(nml, "[ocean.thermo]"//new_line("a")// &
                              "enable_thermodynamics = true"//new_line("a"), &
                              "[ocean.thermo]"//new_line("a")// &
                              "enable_thermodynamics = true"//new_line("a")// &
                              "sw_pen_frac = 0.6"//new_line("a")// &
                              'sw_source = "q_sw"'//new_line("a"))
         end if
      end if
      if (led) call replace_once(nml, "dynamics = true"//NL//"transport = true"//NL, &
                                 "dynamics = true"//NL//"transport = true"//NL//"ledger = true"//NL)
      ! the land-block ledger case carries snow thinner than `hs_min` (and cold), so the thin-snow reset term is non-zero
      if (led .and. lbl == "cice_ice_island") call replace_once(nml, "h_snow = 0.1", "h_snow = 0.00005")
   end function cice_ice_nml

   function cdyn_nml(label, scheme, px, py) result(nml)
      !! The C-grid EVP cases (D9.4): a sea-ice case with `[ocean.ice_dyn] dyn_scheme = 'cice_c'`
      !! on top of the SIS2 thermodynamics + transport.  `sea_ice_cdyn`: the periodic channel over a
      !! seamount (the ice crosses the wrap seam and every rank seam); `_rev`: revised EVP with the
      !! averaged-strength corner viscosity; `_island`: a closed basin with an interior land block;
      !! `_fold`: the tripolar cap (distributed fold on every x split).
      character(len=*), intent(in) :: label, scheme
      integer, intent(in) :: px, py
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=:), allocatable :: dyn
      integer :: a, b

      dyn = "[ocean.ice_ridge]"//NL// &
            "kstrength = 0"//NL// &
            "[ocean.ice_dyn]"//NL// &
            'dyn_scheme = "cice_c"'//NL// &
            "ndte = 10"//NL
      if (label == "sea_ice_cdyn_rev") then
         dyn = "[ocean.ice_ridge]"//NL// &
               "kstrength = 0"//NL// &
               "[ocean.ice_dyn]"//NL// &
               'dyn_scheme = "cice_c"'//NL// &
               "ndte = 10"//NL// &
               "revised_evp = true"//NL// &
               'visc_method = "avg_strength"'//NL
      end if
      if (label == "sea_ice_cdyn_fold") then
         nml = case_nml("sea_ice_fold", scheme, px, py)//dyn
         return
      end if
      if (label == "sea_ice_cdyn_edge") then
         ! The fold cap with ice only poleward of 66 N on a column at the liquidus without cooling (q_heat = 0): the
         ! southern rows carry no ice at all, so on a 1x4 split one rank's tile is ice free
         ! (an empty tile must stay empty and still take part in every exchange).
         nml = case_nml("sea_ice_fold", scheme, px, py)//dyn
         call replace_once(nml, 'conc_config = "uniform"'//NL//"h_ice = 1.0"//NL//"conc = 0.7"//NL, &
                           'conc_config = "latitudes"'//NL//"h_ice = 1.0"//NL//"conc = 0.7"//NL// &
                           "arctic_edge = 66.0"//NL)
         call replace_once(nml, "q_heat = -100.0", "q_heat = 0.0")
         return
      end if
      nml = case_nml("sea_ice_transport", scheme, px, py)//dyn
      if (label == "sea_ice_cdyn_island") then
         a = index(nml, "[ocean.topo]")
         b = toml_table_end(nml, a)
         nml = nml(1:a - 1)//"[ocean.topo]"//new_line("a")// &
               'topo_config = "island"'//new_line("a")// &
               "max_depth = 1000.0"//new_line("a")// &
               "slope_scale = 0.15"//new_line("a")// &
               nml(b + 1:)
         a = index(nml, "[ocean.bc]")
         b = toml_table_end(nml, a)
         nml = nml(1:a - 1)//"[ocean.bc]"//new_line("a")// &
               'west = "wall"'//new_line("a")// &
               'east = "wall"'//new_line("a")// &
               'south = "wall"'//new_line("a")// &
               'north = "wall"'//new_line("a")// &
               nml(b + 1:)
      end if
   end function cdyn_nml

   pure function toml_table_end(text, a) result(b)
      !! Index of the last character of the TOML table whose `[header]` starts at `a`: the NL that
      !! precedes the next header (or the end of the text), so `text(1:a-1)//new//text(b+1:)` replaces
      !! the whole table.
      character(len=*), intent(in) :: text
      integer, intent(in) :: a
      integer :: b, k
      k = index(text(a:), new_line("a")//"[")
      if (k == 0) then
         b = len(text)
      else
         b = a + k - 1
      end if
   end function toml_table_end

   subroutine replace_once(str, old, new)
      !! Replace the first occurrence of `old` in `str` (stop when absent: a test-input typo).
      character(len=:), allocatable, intent(inout) :: str
      character(len=*), intent(in) :: old, new
      integer :: a

      a = index(str, old)
      if (a == 0) error stop "replace_once: pattern not found in the case input: "//old
      str = str(1:a - 1)//new//str(a + len(old):)
   end subroutine replace_once

   subroutine replace_all(str, old, new)
      !! Replace every occurrence of `old` in `str` (stop when absent).
      character(len=:), allocatable, intent(inout) :: str
      character(len=*), intent(in) :: old, new
      integer :: a, from
      from = 1
      if (index(str, old) == 0) error stop "replace_all: pattern not found in the case input: "//old
      do
         a = index(str(from:), old)
         if (a == 0) exit
         a = a + from - 1
         str = str(1:a - 1)//new//str(a + len(old):)
         from = a + len(new)
      end do
   end subroutine replace_all

   function cavity_nml(label, scheme, spx, spy, gfrac) result(nml)
      !! Ice-shelf cavity cases: `cavity_case_nml` of `test_ocean_cavity_engine` (geometry on the
      !! 2x2 seams). `zfixed` / `sigma` pick the coordinate; `sigma_ratio2` (`dt_therm_ratio = 2`),
      !! `melt_only` (no top drag), `periodic`, `combo` (EPBL, `hj99`, `implicit_top_drag`, tracer
      !! ratio 2), `sigma_exact_face` (`linear_eos_exact_face`), `gall` (`gfrac` sets
      !! `grounded_max_frac`), `mass*` (real freshwater mass; `mass_ctsa` with CT/SA tracers).
      !!
      !! `file*`: NetCDF draft with a grounded block on the 2x2 corner. `*_fold`: tripolar cap, the
      !! melting shelf straddling the fold line. `bulk*`: atmosphere through the bulk formulae.
      !! `obc_*`: open / tidal / clamped / Chapman / sponge edges, some cut by the shelf.
      character(len=*), intent(in) :: label, scheme, spx, spy
      real(wp), intent(in), optional :: gfrac
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=:), allocatable :: vc, nzl, cav, vm, topo, draft, tdrag, edges, atm
      character(len=:), allocatable :: eos_keys, pgf_keys
      character(len=24) :: sfrac
      character(len=8) :: xedge
      character(len=48) :: vdf, xlaw
      character(len=96) :: fw
      character(len=:), allocatable :: pst

      vm = ""
      vdf = ""
      xlaw = "const_gamma"
      xedge = "wall"
      if (label == "cavity_periodic") xedge = "periodic"
      tdrag = "[ocean.tdrag]"//NL// &
              "enable = true"//NL// &
              'form = "quadratic"'//NL// &
              "cd = 2.5e-3"//NL
      if (index(label, "cavity_melt_only") == 1) tdrag = ""
      fw = ""
      pst = ""
      if (index(label, "cavity_mass") == 1) then
         ! Real freshwater mass (a Boussinesq volume on the top layer); the
         ! pseudo-salt tracer runs the mass step's pseudo-salt mirror.  The
         ! wall-edge cases are in the checkpoint/resume leg.
         fw = 'freshwater = "mass"'//NL//'volume_compensation = "'// &
              trim(str_merge("uniform_open_ocean", "none              ", index(label, "cavity_mass_comp") == 1))//'"'//NL
         pst = "[ocean.tracers]"//NL// &
               "enable_pseudo_salt = true"//NL
      end if
      eos_keys = 'eos = "linear"'//NL// &
                 'tfreeze_set = "isomip"'//NL
      pgf_keys = ""
      if (label == "cavity_mass_ctsa") then
         ! Potential density in the PGF: the constant-density ice load does not balance a
         ! compressible column.
         eos_keys = 'eos = "roquet_rho"'//NL// &
                    'ts_convention = "cons_abs"'//NL// &
                    'tfreeze_form = "teos_poly"'//NL
         pgf_keys = "insitu_density = false"//NL
      end if
      if (index(label, "zfixed") > 0) then
         nzl = "8"
         vc = "[vcoord]"//NL// &
              'vcoord_type = "z_fixed"'//NL// &
              "zfixed_closed_faces = true"//NL
         cav = "h_min_cavity = 250.0"//NL
         vm = "[ocean.vmix]"//NL// &
              "use_kpp = false"//NL// &
              "pp81_nu0 = 0.0"//NL// &
              "pp81_nu_bg = 1.0e-3"//NL// &
              "pp81_kappa_bg = 5.0e-5"//NL
      else
         nzl = "4"
         vc = "[vcoord]"//NL// &
              'vcoord_type = "sigma"'//NL
         cav = "h_min_cavity = 100.0"//NL
         if (label == "cavity_sigma_ratio2") vm = "[ocean.vmix]"//NL// &
                                                  "dt_therm_ratio = 2"//NL
         if (label == "cavity_combo") then
            vm = "[ocean.vmix]"//NL// &
                 "use_kpp = false"//NL// &
                 "dt_therm_ratio = 2"//NL// &
                 "dt_tracer_advect_ratio = 2"//NL// &
                 "[ocean.epbl]"//NL// &
                 "enable = true"//NL
            vdf = "[ocean.vdiff]"//NL// &
                  "implicit_top_drag = true"//NL
            xlaw = "hj99"
         end if
      end if
      topo = "[ocean.topo]"//NL// &
             'topo_config = "seamount"'//NL// &
             "max_depth = 1000.0"//NL// &
             "edge_depth = 400.0"//NL// &
             "slope_scale = 80000.0"//NL// &
             'wind_config = "constant"'//NL// &
             "taux_magnitude = 0.05"//NL
      draft = "draft_depth = 500.0"//NL//"draft_slope = -4.0e-4"//NL//"draft_x0 = 0.0"//NL// &
              "draft_x1 = 380000.0"//NL//"draft_y1 = 260000.0"//NL
      if (index(label, "cavity_gall") == 1) then
         topo = "[ocean.topo]"//NL// &
                'topo_config = "flat"'//NL// &
                "max_depth = 1000.0"//NL// &
                'wind_config = "constant"'//NL// &
                "taux_magnitude = 0.05"//NL
         draft = "draft_depth = 1400.0"//NL//"draft_slope = -2.2e-3"//NL//"draft_x0 = 0.0"//NL
         sfrac = "0.6"
         if (present(gfrac)) write (sfrac, '(f6.3)') gfrac
         cav = "h_min_cavity = 100.0"//NL//"grounded_max_frac = "//trim(adjustl(sfrac))//NL
      end if
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[mpi]"//NL// &
            "px = "//trim(spx)//NL// &
            "py = "//trim(spy)//NL// &
            "[time]"//NL// &
            "t_end = 86400.0"//NL// &
            "dt_fixed = 900.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = "//nzl//NL// &
            "[tracer]"//NL// &
            "initial_salinity = 34.5"//NL// &
            "T_init_surface = 3.0"//NL// &
            "T_init_bottom = 1.0"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            'split_scheme = "'//scheme//'"'//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[grid]"//NL// &
            "nx = 26"//NL// &
            "ny = 18"//NL// &
            "nghost = 3"//NL// &
            "dx = 20000.0"//NL// &
            "dy = 20000.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = -1.409e-4"//NL// &
            vc// &
            vm// &
            topo// &
            "[ocean.cavity_dyn]"//NL// &
            "enable = true"//NL// &
            'draft_config = "linear"'//NL// &
            draft// &
            cav// &
            "[ocean.forcing]"//NL// &
            "enable_components = true"//NL// &
            "[ocean.cavity_melt]"//NL// &
            "enable = true"//NL// &
            'exchange_law = "'//trim(xlaw)//'"'//NL// &
            "gamma_t = 2.2e-2"//NL// &
            "gamma_s = -1.0"//NL// &
            "cdrag_top = 2.5e-3"//NL// &
            'ice_conduction = "insulating"'//NL// &
            "s_ice = 0.0"//NL// &
            "far_field_depth = 10.0"//NL// &
            trim(fw)// &
            pst// &
            tdrag// &
            vdf// &
            "[ocean.pgf]"//NL// &
            'form = "fv_mom6"'//NL// &
            "p_top_in_bc = true"//NL// &
            str_merge("linear_eos_exact_face = true"//NL, "", label == "cavity_sigma_exact_face")// &
            pgf_keys// &
            "[ocean.eos]"//NL// &
            eos_keys// &
            "[ocean.bc]"//NL// &
            'west = "'//trim(xedge)//'"'//NL// &
            'east = "'//trim(xedge)//'"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL
      if (index(label, "cavity_file") == 1 .or. index(label, "cavity_bulk") == 1 .or. &
          index(label, "_fold") > 0) then
         call replace_once(nml, 'draft_config = "linear"'//NL//draft, 'draft_config = "file"'//NL// &
                           'draft_file = "'//str_merge(DRAFT_FOLD_FILE, DRAFT_FILE, index(label, "_fold") > 0)// &
                           '"'//NL//'draft_var = "iceDraft"'//NL//'draft_sign = "elevation"'//NL)
      end if
      if (index(label, "_fold") > 0) then
         call replace_once(nml, "nx = 26"//NL//"ny = 18", "nx = 30"//NL//"ny = 24")
         call replace_once(nml, "dx = 20000.0"//NL//"dy = 20000.0"//NL, "dx = 12.0"//NL//"dy = 1.0"//NL// &
                           "[ocean.grid]"//NL// &
                           'grid_config = "tripolar"'//NL// &
                           "lon_west = 0.0"//NL// &
                           "lat_south = 59.0"//NL// &
                           "phi_join = 74.0"//NL// &
                           "lon_pole = 0.0"//NL// &
                           "rad_earth = 6.371e6"//NL// &
                           'coriolis_scheme = "planetary"'//NL)
         call replace_once(nml, "coriolis_f = -1.409e-4"//NL, "")
         call replace_once(nml, 'topo_config = "seamount"'//NL//"max_depth = 1000.0"//NL// &
                           "edge_depth = 400.0"//NL//"slope_scale = 80000.0", &
                           'topo_config = "double_drake"'//NL//"max_depth = 1000.0"//NL//"slope_scale = 0.2")
         call replace_once(nml, 'west = "wall"'//NL//'east = "wall"'//NL//'south = "wall"'//NL//'north = "wall"', &
                           'west = "periodic"'//NL//'east = "periodic"'//NL//'south = "wall"'//NL// &
                           'north = "tripolar_fold"')
      end if
      if (index(label, "cavity_bulk") == 1) then
         atm = str_merge(ATM_CRSE_COLD_LIST, ATM_COLD_LIST, index(label, "_fold") > 0)
         call replace_once(nml, "dt_fixed = 900.0"//NL, "dt_fixed = 900.0"//NL//'start_date = "2000-06-21"'//NL)
         call replace_once(nml, 'wind_config = "constant"'//NL//"taux_magnitude = 0.05"//NL, "")
         if (index(label, "_fold") == 0) then
            call replace_once(nml, "dx = 20000.0"//NL//"dy = 20000.0"//NL, "dx = 1.0"//NL//"dy = 1.0"//NL// &
                              "[ocean.grid]"//NL// &
                              'grid_config = "spherical"'//NL// &
                              "lon_west = 0.0"//NL// &
                              "lat_south = -78.0"//NL// &
                              "rad_earth = 6.371e6"//NL// &
                              'coriolis_scheme = "planetary"'//NL)
            call replace_once(nml, "coriolis_f = -1.409e-4"//NL, "")
            call replace_once(nml, "slope_scale = 80000.0", "slope_scale = 400000.0")
         end if
         nml = nml//"[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "sw_pen_frac = 0.6"//NL// &
               'sw_source = "q_sw"'//NL// &
               "[ocean.bulk_flux]"//NL// &
               "enable = true"//NL// &
               "n_iter = 5"//NL// &
               "z_wind = 10.0"//NL// &
               "z_ta = 10.0"//NL// &
               "[ocean.atm_forcing]"//NL// &
               "enable = true"//NL// &
               'time_mode = "interannual"'//NL// &
               'filelist_tas = "'//atm//'"'//NL// &
               'filelist_huss = "'//atm//'"'//NL// &
               'filelist_uas = "'//atm//'"'//NL// &
               'filelist_vas = "'//atm//'"'//NL// &
               'filelist_psl = "'//atm//'"'//NL// &
               'filelist_rlds = "'//atm//'"'//NL// &
               'filelist_rsds = "'//atm//'"'//NL// &
               'filelist_prra = "'//atm//'"'//NL// &
               'filelist_prsn = "'//atm//'"'//NL
      end if
      if (index(label, "cavity_obc_") == 1) then
         select case (label)
         case ("cavity_obc_open", "cavity_obc_zfixed")
            edges = 'west = "wall"'//NL//'east = "tidal"'//NL//'south = "open"'//NL//'north = "wall"'//NL// &
                    "east_n_tidal = 1"//NL//"east_tidal_amp = [0.5]"//NL//"east_tidal_phase = [0.0]"//NL// &
                    "east_tidal_omega = [1.4051890e-4]"//NL
         case ("cavity_obc_orlanski")
            edges = 'west = "wall"'//NL//'east = "open"'//NL//'south = "open"'//NL//'north = "wall"'//NL// &
                    'radiation_scheme = "orlanski"'//NL//'flather_form = "full"'//NL// &
                    "res_lscale_out = 20000.0"//NL//"res_lscale_in = 20000.0"//NL
         case ("cavity_obc_clamped")
            edges = 'west = "wall"'//NL//'east = "clamped"'//NL//"east_clamped_u = -0.01"//NL// &
                    'south = "clamped"'//NL//"south_clamped_v = 0.01"//NL//'north = "wall"'//NL
         case ("cavity_obc_chapman")
            edges = 'west = "tidal"'//NL//'east = "chapman"'//NL//'south = "wall"'//NL//'north = "chapman"'//NL// &
                    "west_n_tidal = 1"//NL//"west_tidal_amp = [0.5]"//NL//"west_tidal_phase = [0.0]"//NL// &
                    "west_tidal_omega = [1.4051890e-4]"//NL
         case default
            edges = 'west = "sponge"'//NL//'east = "sponge"'//NL//'south = "open"'//NL//'north = "clamped"'//NL// &
                    "north_clamped_v = -0.01"//NL//"sponge_width = 3"//NL//"sponge_strength = 1.0e-4"//NL// &
                    "sponge_relax_tracers = true"//NL
         end select
         call replace_once(nml, 'west = "wall"'//NL//'east = "wall"'//NL//'south = "wall"'//NL//'north = "wall"'//NL, &
                           edges)
      end if
   end function cavity_nml

   subroutine run_one(nml, csize, crank, snap, ok)
      !! Configure, step N_STEPS, snapshot every registry field to host (`run_one_impl`).
      !!
      !! The serial reference (`csize == 1`) runs on EVERY rank at once, so every collective
      !! inside it (the SSS net-zero sums, the kappa-shear load balance, the console report, any
      !! in-step global sum) would reduce over the real job communicator and combine `nprocs`
      !! replicas of the whole domain.
      !! A per-rank self-communicator (`comm_env_push_compute_comm`, `rdb_comm_env.F90`) is
      !! therefore pushed around the WHOLE serial run (setup, steps, report, teardown), not
      !! just the report. Decomposed runs (`csize == nprocs`) need no override.
      character(len=*), intent(in) :: nml
      integer, intent(in) :: csize, crank
      type(snap_t), intent(out) :: snap
      logical, intent(out) :: ok
      type(comm_t) :: real_comm, self_comm, iso_comm

      if (csize == 1) then
         real_comm = comm_env_compute_comm()
         self_comm = real_comm%split_by(real_comm%rank())
         call comm_env_push_compute_comm(self_comm)
         ! The reference must be isolated in full: communicator, rank and size.
         iso_comm = comm_env_compute_comm()
         if (iso_comm%size() /= 1 .or. comm_env_compute_size() /= 1 .or. comm_env_compute_rank() /= 0) &
            error stop "run_one: the serial reference is not isolated on a self-communicator"
         call run_one_impl(nml, csize, crank, snap, ok)
         call comm_env_pop_compute_comm()
         call self_comm%finalize()
      else if (csize == nprocs) then
         call run_one_impl(nml, csize, crank, snap, ok)
      else
         error stop "run_one: csize must be 1 (serial reference) or nprocs (decomposed run)"
      end if
   end subroutine run_one

   subroutine start_landfast_day(engine)
      !! Start the run late in a day of the landfast indicator, so that its day closes (step 30) in a run of half a day.
      type(ocean_engine_t), intent(inout) :: engine
      if (engine%state%icec%fast_ind%is_init) engine%state%icec%fast_ind%t_day = 86400.0_wp - 30.0_wp*DT
   end subroutine start_landfast_day

   subroutine run_one_impl(nml, csize, crank, snap, ok)
      !! The body of `run_one`, run under the communicator `run_one` selects.
      character(len=*), intent(in) :: nml
      integer, intent(in) :: csize, crank
      type(snap_t), intent(out) :: snap
      logical, intent(out) :: ok
      type(console_snapshot_t) :: csnap
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(console_stats_t) :: cstats
      integer :: ierr, n
      real(wp) :: t
      real(wp), allocatable :: wd_prev(:, :)

      ok = .false.
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      ! Dev axes (env): the in-halo BT march on the DECOMPOSED runs only
      ! (RDB_BITID_INHALO=1: N ranks with the march == 1 rank without), or on
      ! both (=2), or on the serial REFERENCE only (=3: with np = 1 that is
      ! 1 rank on == 1 rank off); a stride override and a fixed
      ! n_inner applied to both legs.
      if (inhalo_mode == 1 .and. csize > 1 .or. inhalo_mode == 2 .or. &
          inhalo_mode == 3 .and. csize == 1) then
         cfg%ocean%bt%inhalo_march = .true.
         cfg%ocean%bt%inhalo_stride = inhalo_stride_env
      end if
      if (ninner_env > 0) then
         cfg%ocean%bt%auto_n_inner = .false.
         cfg%ocean%bt%n_inner = ninner_env
      end if
      call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_setup(engine, cfg, ierr, compute_rank=crank, compute_size=csize)
      if (ierr /= OCEAN_STATUS_OK) return

      if (psurf_pattern) call apply_psurf_pattern(engine)
      call engine_enter_data(engine, cfg)
      call start_landfast_day(engine)
      if (len_trim(balance_ref) > 0) then
         call poison_velocity_ghosts(engine, crank)
         call ocean_balance_apply(engine%state, engine%grid, cfg, BALANCE_GEOSTROPHIC, &
                                  trim(balance_ref), .true., .false., ierr)
         if (ierr /= OCEAN_STATUS_OK) then
            write (*, '(a,i0,a,i0)') "FAIL balance: ocean_balance_apply ierr=", ierr, " rank ", rank
            return
         end if
      end if
      call oh_counters_reset()
      call ocean_fold_exchange_calls_reset()
      if (engine%state%surface_flux%fw_mass) then
         snap%fw_h_total0 = sum(engine%state%multilayer%h_layer( &
                                engine%grid%nghost + 1:engine%grid%nghost + engine%grid%nx_phys, &
                                engine%grid%nghost + 1:engine%grid%nghost + engine%grid%ny_phys, :))
      end if
      t = 0.0_wp
      ierr = OCEAN_STATUS_OK
      do n = 1, n_steps_cur
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         if (engine%state%cavity_flux%enable .and. index(nml, 'freshwater = "mass"') > 0) then
            call track_mass_range(snap, engine%state%cavity_flux%melt_volume_step, &
                                  engine%state%cavity_flux%comp_withdrawal_step, n)
         end if
         ! Driver order: the sea-ice block (a no-op unless `[ocean.ice]
         ! enable`) between the dyn-core advance and the finalize.
         call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         if (engine%state%icec%is_init) then
            !$acc update self(engine%state%icec%flux%dardg1dt)
            snap%ridge_act = snap%ridge_act + sum(abs(engine%state%icec%flux%dardg1dt( &
                                                      engine%grid%nghost + 1:engine%grid%nghost + engine%grid%nx_phys, &
                                                      engine%grid%nghost + 1:engine%grid%nghost + engine%grid%ny_phys)))
         end if
         call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         if (allocated(engine%state%dyn%bt_work%wd_wet_dyn)) &
            call count_wd_flips(engine, wd_prev, snap%flips)
         t = t + DT
      end do
      block
         integer(int64) :: c_ml, c_c3, c_fx3, c_fy3
         call oh_counters_get(snap%cnt_bt_group, snap%cnt_bt_u, c_ml, snap%cnt_c2d, c_c3, &
                              snap%cnt_fx2, c_fx3, snap%cnt_fy2, c_fy3)
         snap%cnt_pk = oh_counters_packed()
         snap%cnt_fold_wide = ocean_fold_exchange_calls(FOLD_CTX_WIDE)
         snap%fold_wide_active = ocean_fold_ctx_is_distributed(FOLD_CTX_WIDE)
      end block
      cur_n_inner = cfg%ocean%bt%n_inner
      snap%bt_halo = cfg%ocean%bt%bt_halo
      if (engine%state%surface_flux%fw_mass .and. ierr == OCEAN_STATUS_OK) then
         !$acc update self(engine%state%multilayer%h_layer, engine%state%surface_flux%fw_net)
         snap%fw_pd_total = engine%state%multilayer%fw_n_passdown_total
         snap%fw_h_total1 = sum(engine%state%multilayer%h_layer( &
                                engine%grid%nghost + 1:engine%grid%nghost + engine%grid%nx_phys, &
                                engine%grid%nghost + 1:engine%grid%nghost + engine%grid%ny_phys, :))
         snap%fw_net_absmax = maxval(abs(engine%state%surface_flux%fw_net( &
                                         engine%grid%nghost + 1:engine%grid%nghost + engine%grid%nx_phys, &
                                         engine%grid%nghost + 1:engine%grid%nghost + engine%grid%ny_phys)))
      end if
      if (print_counts .and. csize > 1 .and. crank == 0) then
         write (*, '(a,i0,a,i0,a,i0,a,l1,a,a)') "COUNTS n_inner=", cfg%ocean%bt%n_inner, &
            " steps=", n_steps_cur, " stride=", engine%state%dyn%bt_work%inhalo_stride, &
            " bebt>0=", engine%state%dyn%bt_work%bebt > 0.0_wp, " ", &
            trim(oh_counters_format())
      end if
      if (ierr == OCEAN_STATUS_OK) then
         ! Closed-budget mass/salt/heat at the final step, EFP-reduced so it is
         ! order-invariant across rank counts (the serial reference reduces over the
         ! self-communicator `run_one` pushed).
         call ocean_console_stats_report(cstats, engine%grid, engine%state%metrics, &
                                         engine%state%multilayer, t, DT, max(n_steps_cur, 1), &
                                         compute_rank=crank, reproducing_sums=.true., &
                                         budget_stage_weight=ocean_budget_stage_weight( &
                                         engine%state%dyn%split_scheme == SPLIT_SCHEME_PRED_CORR), &
                                         ice_aice=engine%state%ice%aice, ice_vice=engine%state%ice%vice, &
                                         snapshot=csnap)
         snap%bud = csnap%budget
         snap%ice_tot = csnap%ice_totals
         call take_snapshot(engine, snap)
         call take_ledger(engine, snap)
         snap%drain_iter = engine%state%continuity%drain_iter_max
         ok = .true.
      end if
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine run_one_impl

   subroutine poison_velocity_ghosts(engine, crank)
      !! Host u/v/hu/hv := rank-dependent garbage in the WHOLE array (the
      !! balance must overwrite every owned face and refresh the seam ghosts),
      !! pushed to the device so host and device agree.
      type(ocean_engine_t), intent(inout) :: engine
      integer, intent(in) :: crank
      real(wp) :: g
      g = 7.0e3_wp*real(crank + 1, wp)
      engine%state%multilayer%u_face_x_layer = g
      engine%state%multilayer%v_face_y_layer = -g
      engine%state%multilayer%hu_face_x_layer = 2.0_wp*g
      engine%state%multilayer%hv_face_y_layer = -2.0_wp*g
      associate (uf => engine%state%multilayer%u_face_x_layer, &
                 vf => engine%state%multilayer%v_face_y_layer, &
                 huf => engine%state%multilayer%hu_face_x_layer, &
                 hvf => engine%state%multilayer%hv_face_y_layer)
         !$acc update device(uf, vf, huf, hvf)
      end associate
   end subroutine poison_velocity_ghosts
   subroutine set_wd_edges(label)
      !! Which open edges the wet/dry case carries (for the open-edge flip bands).
      character(len=*), intent(in) :: label
      wd_edge_e = label == "wetdry_tidal_flat" .or. label == "wetdry_open_flat"
      wd_edge_s = label == "wetdry_open_flat"
   end subroutine set_wd_edges

   subroutine count_wd_flips(engine, prev, flips)
      !! Accumulate the wet<->dry flips of this rank's OWNED cells of
      !! `wd_wet_dyn` since the previous call, in the shoal's three seam bands
      !! (global physical indices, `NX_G` x `NY_G`): the i-line band
      !! `nx/2-1 .. nx/2+2`, the j-line band `ny/2-1 .. ny/2+2`, and their
      !! 4 x 4 corner box.  Sampled once per outer step, so a lower bound.
      type(ocean_engine_t), intent(inout), target :: engine
      real(wp), allocatable, intent(inout) :: prev(:, :)
      integer, intent(inout) :: flips(10)
      integer :: i, j, ig, jg, ng, nxo, nyo
      logical :: in_i, in_j, was, now, in_e, in_ec

      !$acc update self(engine%state%dyn%bt_work%wd_wet_dyn)
      ng = engine%grid%nghost
      nxo = engine%grid%nx_phys
      nyo = engine%grid%ny_phys
      if (.not. allocated(prev)) then
         prev = engine%state%dyn%bt_work%wd_wet_dyn
         return
      end if
      do j = ng + 1, ng + nyo
         do i = ng + 1, ng + nxo
            ig = i - ng + engine%grid%i_offset_global
            jg = j - ng + engine%grid%j_offset_global
            in_i = ig >= NX_G/2 - 1 .and. ig <= NX_G/2 + 2
            in_j = jg >= NY_G/2 - 1 .and. jg <= NY_G/2 + 2
            was = prev(i, j) > 0.5_wp
            now = engine%state%dyn%bt_work%wd_wet_dyn(i, j) > 0.5_wp
            if (was .eqv. now) cycle
            if (in_i) flips(merge(1, 2, was)) = flips(merge(1, 2, was)) + 1
            if (in_j) flips(merge(3, 4, was)) = flips(merge(3, 4, was)) + 1
            if (in_i .and. in_j) flips(merge(5, 6, was)) = flips(merge(5, 6, was)) + 1
            ! Open-edge band: the 3 cells inside the tidal / open edge(s) of the
            ! case (east: columns NX_G-2..NX_G; south: rows 1..3), and its
            ! crossing with the orthogonal seam band.
            in_e = (wd_edge_e .and. ig >= NX_G - 2) .or. (wd_edge_s .and. jg <= 3)
            in_ec = (wd_edge_e .and. ig >= NX_G - 2 .and. in_j) .or. &
                    (wd_edge_s .and. jg <= 3 .and. in_i)
            if (in_e) flips(merge(7, 8, was)) = flips(merge(7, 8, was)) + 1
            if (in_ec) flips(merge(9, 10, was)) = flips(merge(9, 10, was)) + 1
         end do
      end do
      prev = engine%state%dyn%bt_work%wd_wet_dyn
   end subroutine count_wd_flips

   subroutine push_field(s, tag, a)
      !! Append one 2-D field (stored with a unit third extent).
      type(snap_t), intent(inout) :: s
      character(len=*), intent(in) :: tag
      real(wp), intent(in) :: a(:, :)
      s%n = s%n + 1
      if (s%n > MAXF) error stop "test_ocean_decomp_bitid_mpi: raise MAXF"
      s%f(s%n)%tag = tag
      allocate (s%f(s%n)%a(size(a, 1), size(a, 2), 1))
      s%f(s%n)%a(:, :, 1) = a
   end subroutine push_field

   subroutine add_cavity_fields(engine, s)
      !! The ice-shelf cavity's own outputs and static face twins, which the
      !! restart registry does not carry: the slot arrays (melt rate, friction
      !! velocity, interface temperature, under-ice stress, drag stress),
      !! compared on owned cells like every other field, and the four face
      !! twins `cover_u/v`, `k_top_u/v` and the cover-masked wind stress pair (tag `img:`), additionally compared over
      !! the SEAM GHOSTS by `check_ghost_images`.  Also fills the non-vacuity
      !! counts.  Component arrays only are pulled from the device.
      type(ocean_engine_t), intent(inout), target :: engine
      type(snap_t), intent(inout) :: s
      integer :: i, j, ng, nz

      !$acc update self(engine%state%cavity_flux%melt, engine%state%cavity_flux%ustar, engine%state%cavity_flux%t_b)
      !$acc update self(engine%state%surface_stress%stress_shelf, engine%state%tdrag%stress_top)
      !$acc update self(engine%state%tdrag%cover_u, engine%state%tdrag%cover_v)
      !$acc update self(engine%state%multilayer%wet_mask)
      call push_field(s, "cav:melt", engine%state%cavity_flux%melt)
      call push_field(s, "cav:ustar", engine%state%cavity_flux%ustar)
      call push_field(s, "cav:t_b", engine%state%cavity_flux%t_b)
      call push_field(s, "cav:stress_shelf", engine%state%surface_stress%stress_shelf)
      call push_field(s, "cav:stress_top", engine%state%tdrag%stress_top)
      call push_field(s, "img:cover_u", engine%state%tdrag%cover_u)
      call push_field(s, "img:cover_v", engine%state%tdrag%cover_v)
      call push_field(s, "img:cover_frac", engine%state%metrics%cover_frac)
      call push_field(s, "img:k_top_u", real(engine%state%multilayer%k_top_u, wp))
      call push_field(s, "img:k_top_v", real(engine%state%multilayer%k_top_v, wp))

      !$acc update self(engine%state%surface_stress%tau_x, engine%state%surface_stress%tau_y)
      !$acc update self(engine%state%surface_stress%stress_mag)
      call push_field(s, "img:tau_x", engine%state%surface_stress%tau_x)
      call push_field(s, "img:tau_y", engine%state%surface_stress%tau_y)
      call push_field(s, "cav:stress_mag", engine%state%surface_stress%stress_mag)

      ng = engine%grid%nghost
      nz = engine%state%multilayer%nz_ml
      s%tau_cov = 0.0_wp
      s%tau_open = 0.0_wp
      do j = ng + 1, ng + engine%grid%ny_phys
         do i = ng + 1, ng + engine%grid%nx_phys
            associate (cov => engine%state%metrics%cover_frac, tx => engine%state%surface_stress%tau_x, &
                       ty => engine%state%surface_stress%tau_y)
               if (max(cov(i - 1, j), cov(i, j)) > 0.0_wp) then
                  s%tau_cov = max(s%tau_cov, abs(tx(i, j)))
               else
                  s%tau_open = max(s%tau_open, abs(tx(i, j)))
               end if
               if (max(cov(i, j - 1), cov(i, j)) > 0.0_wp) then
                  s%tau_cov = max(s%tau_cov, abs(ty(i, j)))
               else
                  s%tau_open = max(s%tau_open, abs(ty(i, j)))
               end if
            end associate
         end do
      end do
      s%ncav = 0
      do j = ng + 1, ng + engine%grid%ny_phys
         do i = ng + 1, ng + engine%grid%nx_phys
            associate (wet => engine%state%multilayer%wet_mask(i, j) > 0.5_wp, &
                       cov => engine%state%metrics%cover_frac(i, j) > 0.0_wp)
               if (wet .and. cov) s%ncav(1) = s%ncav(1) + 1
               if (wet .and. .not. cov) s%ncav(2) = s%ncav(2) + 1
               if (.not. wet .and. engine%state%metrics%z_draft(i, j) > 0.0_wp) &
                  s%ncav(3) = s%ncav(3) + 1
               if (wet .and. cov .and. engine%state%cavity_flux%melt(i, j) /= 0.0_wp) &
                  s%ncav(4) = s%ncav(4) + 1
               if (wet .and. cov .and. engine%state%tdrag%stress_top(i, j) > 0.0_wp) &
                  s%ncav(5) = s%ncav(5) + 1
               if (engine%state%multilayer%k_top(i, j) < nz) s%ncav(6) = s%ncav(6) + 1
            end associate
         end do
      end do
   end subroutine add_cavity_fields

   subroutine add_wl_outputs(engine, s)
      !! The WOMBAT-lite outputs the restart registry does not carry, so the requested diagnostics are compared
      !! (owned cells, bitwise) and not only shown not to perturb the state: every slice of the process-rate slab
      !! `dg` (allocated only when a rate is requested), the light / carbonate / sinking work fields behind
      !! `htotal`, `zeuphot`, `det_vmove` / `caco3_vmove`, and the 2-D outputs of the last source call
      !! (`pco2_s`, `csurf_s`, `stf_dic`, `stf_o2`, `kw_co2`, `kw_o2`, `ld_no3`, `ld_det`, `ld_dic`, `ld_alk`,
      !! `ld_fe`), each when allocated. Component arrays only are pulled from the device.
      type(ocean_engine_t), intent(inout), target :: engine
      type(snap_t), intent(inout) :: s
      integer :: islot
      character(len=8) :: num

      if (allocated(engine%state%wombatlite%dg)) then
         !$acc update self(engine%state%wombatlite%dg)
         do islot = 1, size(engine%state%wombatlite%dg, 4)
            write (num, '(i0)') islot
            s%n = s%n + 1
            if (s%n > MAXF) error stop "test_ocean_decomp_bitid_mpi: raise MAXF"
            s%f(s%n)%tag = "wl:dg"//trim(num)
            s%f(s%n)%a = engine%state%wombatlite%dg(:, :, :, islot)
         end do
      end if
      if (allocated(engine%state%wombatlite%htotal)) then
         !$acc update self(engine%state%wombatlite%htotal)
         s%n = s%n + 1
         if (s%n > MAXF) error stop "test_ocean_decomp_bitid_mpi: raise MAXF"
         s%f(s%n)%tag = "wl:htotal"
         s%f(s%n)%a = engine%state%wombatlite%htotal
      end if
      if (allocated(engine%state%wombatlite%wsink)) then
         !$acc update self(engine%state%wombatlite%wsink)
         s%n = s%n + 1
         if (s%n > MAXF) error stop "test_ocean_decomp_bitid_mpi: raise MAXF"
         s%f(s%n)%tag = "wl:wsink"
         s%f(s%n)%a = engine%state%wombatlite%wsink
      end if
      call push_wl_2d(s, "wl:zeuphot", engine%state%wombatlite%zeuphot)
      call push_wl_2d(s, "wl:pco2_s", engine%state%wombatlite%pco2_s)
      call push_wl_2d(s, "wl:csurf_s", engine%state%wombatlite%csurf_s)
      call push_wl_2d(s, "wl:stf_dic", engine%state%wombatlite%stf_dic)
      call push_wl_2d(s, "wl:stf_o2", engine%state%wombatlite%stf_o2)
      call push_wl_2d(s, "wl:kw_co2", engine%state%wombatlite%kw_co2)
      call push_wl_2d(s, "wl:kw_o2", engine%state%wombatlite%kw_o2)
      call push_wl_2d(s, "wl:ld_no3", engine%state%wombatlite%ld_no3)
      call push_wl_2d(s, "wl:ld_det", engine%state%wombatlite%ld_det)
      call push_wl_2d(s, "wl:ld_dic", engine%state%wombatlite%ld_dic)
      call push_wl_2d(s, "wl:ld_alk", engine%state%wombatlite%ld_alk)
      call push_wl_2d(s, "wl:ld_fe", engine%state%wombatlite%ld_fe)
   end subroutine add_wl_outputs

   subroutine push_wl_2d(s, tag, a)
      !! `push_field` of a WOMBAT-lite 2-D output when it is allocated (host copy refreshed from the device first).
      type(snap_t), intent(inout) :: s
      character(len=*), intent(in) :: tag
      real(wp), allocatable, intent(inout) :: a(:, :)
      if (.not. allocated(a)) return
      !$acc update self(a)
      call push_field(s, tag, a)
   end subroutine push_wl_2d

   subroutine add_cice_images(engine, s)
      !! The ghost-inclusive state the ocean step reads from the CICE-port ice (the wind-stress pair the ice
      !! blends, the aggregates, the window fluxes), tagged `img:` so `check_ghost_images` compares the
      !! SEAM GHOSTS against the serial array: a ghost that a full-array consumer reads stale shows here.
      type(ocean_engine_t), intent(inout), target :: engine
      type(snap_t), intent(inout) :: s

      !$acc update self(engine%state%surface_stress%tau_x, engine%state%surface_stress%tau_y)
      !$acc update self(engine%state%surface_stress%stress_mag)
      !$acc update self(engine%state%ice%aice0, engine%state%ice%aice)
      !$acc update self(engine%state%ice%tau_a_x, engine%state%ice%tau_a_y)
      !$acc update self(engine%state%surface_flux%heat_ice, engine%state%surface_flux%salt_ice)
      !$acc update self(engine%state%surface_flux%sw_ice)
      call push_field(s, "img:ss_tau_x", engine%state%surface_stress%tau_x)
      call push_field(s, "img:ss_tau_y", engine%state%surface_stress%tau_y)
      call push_field(s, "img:ss_mag", engine%state%surface_stress%stress_mag)
      call push_field(s, "img:aice0", engine%state%ice%aice0)
      call push_field(s, "img:aice", engine%state%ice%aice)
      call push_field(s, "img:heat_ice", engine%state%surface_flux%heat_ice)
      call push_field(s, "img:salt_ice", engine%state%surface_flux%salt_ice)
      call push_field(s, "img:sw_ice", engine%state%surface_flux%sw_ice)
      call push_field(s, "img:tau_a_x", engine%state%ice%tau_a_x)
      call push_field(s, "img:tau_a_y", engine%state%ice%tau_a_y)
      if (engine%state%icec%fast%is_init) then
         ! landfast ice: the flag's ghosts stop the seam faces; the force on the solid earth is a diagnostic
         !$acc update self(engine%state%icec%fast%fast_T, engine%state%icec%fast%groundE, engine%state%icec%fast%groundN)
         call push_field(s, "img:fast_T", engine%state%icec%fast%fast_T)
         call push_field(s, "fast_groundE", engine%state%icec%fast%groundE)
         call push_field(s, "fast_groundN", engine%state%icec%fast%groundN)
      end if
      if (engine%state%ice_frazil%idx > 0) then
         associate (c => engine%state%multilayer%tracers(engine%state%ice_frazil%idx)%c)
            !$acc update self(c)
            call push_field(s, "img:frazil_bed", c(:, :, 1))
            call push_field(s, "img:frazil_top", c(:, :, size(c, 3)))
         end associate
      end if
      if (engine%state%surface_flux%fw_mass) then
         ! real mass: the ice's water and weight arrive in the seam ghosts the mass step and the seam read
         !$acc update self(engine%state%surface_flux%seaice_melt, engine%state%surface_flux%fw_net)
         call push_field(s, "img:seaice_melt", engine%state%surface_flux%seaice_melt)
         call push_field(s, "img:fw_net", engine%state%surface_flux%fw_net)
      end if
      if (engine%state%surface_flux%ice_load) then
         !$acc update self(engine%state%surface_flux%p_ice_load, engine%state%surface_flux%p_surf)
         call push_field(s, "img:p_ice_load", engine%state%surface_flux%p_ice_load)
         call push_field(s, "img:p_surf", engine%state%surface_flux%p_surf)
      end if
      if (engine%state%surface_flux%atm_load) then
         ! the atmosphere's pressure (written on owned cells by the bulk forcing) must reach the seam ghosts
         !$acc update self(engine%state%surface_flux%p_surf_atm)
         call push_field(s, "img:p_surf_atm", engine%state%surface_flux%p_surf_atm)
      end if
   end subroutine add_cice_images

   subroutine check_cice_nonvacuous(ref, label, tag)
      !! Non-vacuity of the CICE-port cases, on the SERIAL reference: the ice cover must be non-uniform (the
      !! dynamics and the transport moved it), the volume must have left its initial uniform value (the
      !! thermodynamics ran), the console ice totals must be non-zero, and the `_island` case must have land on
      !! the rank seam lines of the 2-rank layouts (columns 13 | 14 and rows 9 | 10), else a stale ghost could hide.
      type(snap_t), intent(in) :: ref
      character(len=*), intent(in) :: label, tag
      integer :: e, i, j, k, ng, nxl, nyl, nland_x, nland_y
      real(wp) :: a, amin, amax, vmin, vmax, v
      logical :: have

      have = .false.
      amin = huge(1.0_wp)
      amax = -huge(1.0_wp)
      vmin = huge(1.0_wp)
      vmax = -huge(1.0_wp)
      nland_x = 0
      nland_y = 0
      ng = ref%ng
      nxl = ref%nxl
      nyl = ref%nyl
      do e = 1, ref%n
         if (trim(ref%f(e)%tag) /= "ice_aicen") cycle
         have = .true.
         do j = 1, nyl
            do i = 1, nxl
               a = 0.0_wp
               v = 0.0_wp
               do k = 1, size(ref%f(e)%a, 3)
                  a = a + ref%f(e)%a(ng + i, ng + j, k)
               end do
               if (a > 0.0_wp) then
                  amin = min(amin, a)
                  amax = max(amax, a)
               else if (i == 13 .or. i == 14) then
                  nland_x = nland_x + 1
               end if
               if (a <= 0.0_wp .and. (j == 9 .or. j == 10)) nland_y = nland_y + 1
            end do
         end do
      end do
      do e = 1, ref%n
         if (trim(ref%f(e)%tag) /= "ice_vicen") cycle
         do j = 1, nyl
            do i = 1, nxl
               v = sum(ref%f(e)%a(ng + i, ng + j, :))
               if (v > 0.0_wp) then
                  vmin = min(vmin, v)
                  vmax = max(vmax, v)
               end if
            end do
         end do
      end do
      if (.not. have .or. .not. (amax - amin > 1.0e-3_wp) .or. .not. (vmax - vmin > 1.0e-3_wp) .or. &
          .not. (ref%ice_tot(2) > 0.0_wp) .or. .not. (ref%ice_tot(3) > 0.0_wp)) then
         write (*, '(3a,4es10.2,2es12.4,a,i0)') "FAIL ", tag, ": ice state is uniform or empty (a, v range; totals): ", &
            amin, amax, vmin, vmax, ref%ice_tot(2:3), " rank ", rank
         n_fail = n_fail + 1
      end if
      if (label == "cice_ice_frzsus" .or. label == "cice_ice_fold_frz") then
         amax = 0.0_wp
         do e = 1, ref%n
            if (trim(ref%f(e)%tag) == "ice_frazil_conc") amax = maxval(ref%f(e)%a(:, :, 1))
         end do
         if (.not. (amax > 1.0e-9_wp)) then
            write (*, '(3a,es12.4,a,i0)') "FAIL ", tag, ": no crystals in suspension at the bed: ", amax, " rank ", rank
            n_fail = n_fail + 1
         end if
      end if
      if (label == "cice_ice_bulk_sw") then
         amax = 0.0_wp
         do e = 1, ref%n
            if (trim(ref%f(e)%tag) == "sf_sw_ice") amax = maxval(abs(ref%f(e)%a))
         end do
         if (.not. (amax > 0.0_wp)) then
            write (*, '(3a,i0)') "FAIL ", tag, ": no through-ice shortwave reaches the ocean (sf_sw_ice is zero), rank ", rank
            n_fail = n_fail + 1
         end if
      end if
      if (index(label, "cice_ice_fw_mass") == 1 .or. index(label, "cice_ice_fwm_rigid") == 1) then
         ! the water and the weight must have moved: a case whose load or fw_net stays zero proves nothing
         amax = 0.0_wp
         vmax = 0.0_wp
         do e = 1, ref%n
            if (trim(ref%f(e)%tag) == "sf_p_ice_load") amax = maxval(abs(ref%f(e)%a))
            if (trim(ref%f(e)%tag) == "sf_fw_net") vmax = maxval(abs(ref%f(e)%a))
         end do
         if (.not. (amax > 0.0_wp .and. vmax > 0.0_wp)) then
            write (*, '(3a,2es12.4,a,i0)') "FAIL ", tag, ": the ice load or fw_net is zero all run: ", amax, vmax, " rank ", rank
            n_fail = n_fail + 1
         end if
      end if
      if (index(label, "_fast") > 0) then
         ! the flag must sit under the run (and on the fold row), the earth must have taken a force in both directions, and
         ! the day of the indicator must have closed on the stopped cells
         amin = 0.0_wp
         amax = 0.0_wp
         vmin = 0.0_wp
         vmax = 0.0_wp
         do e = 1, ref%n
            if (trim(ref%f(e)%tag) == "img:fast_T") &
               amax = maxval(ref%f(e)%a(ng + 1:ng + nxl, ng + merge(nyl, 1, index(label, "fold") > 0):ng + nyl, 1))
            if (trim(ref%f(e)%tag) == "ice_fast_hist") amin = maxval(ref%f(e)%a)
            if (trim(ref%f(e)%tag) == "fast_groundE") vmin = maxval(abs(ref%f(e)%a))
            if (trim(ref%f(e)%tag) == "fast_groundN") vmax = maxval(abs(ref%f(e)%a))
         end do
         if (.not. (vmin > 0.0_wp .and. vmax > 0.0_wp) .or. (amax > 0.5_wp .eqv. index(label, "force") > 0)) then
            write (*, '(3a,3es10.2,a,i0)') "FAIL ", tag, ": landfast ice did not act (flag, force E, N): ", &
               amax, vmin, vmax, " rank ", rank
            n_fail = n_fail + 1
         end if
         if ((label == "cice_ice_fast" .or. label == "cice_ice_fold_fast") .and. .not. amin >= 1.0_wp) then
            write (*, '(3a,i0)') "FAIL ", tag, ": no landfast day was closed, rank ", rank
            n_fail = n_fail + 1
         end if
      end if
      if (ref%led_on) call check_ledger_nonvacuous(ref, tag, label == "cice_ice_island_led")
      if (label == "cice_ice" .and. .not. (ref%ridge_act > 0.0_wp)) then
         write (*, '(3a,i0)') "FAIL ", tag, ": ridging never acted (dardg1dt is zero all run), rank ", rank
         n_fail = n_fail + 1
      end if
      if (label == "cice_ice_island" .and. (nland_x == 0 .or. nland_y == 0)) then
         write (*, '(3a,2(1x,i0),a,i0)') "FAIL ", tag, ": no land on the rank seam lines (x, y cells):", nland_x, nland_y, &
            " rank ", rank
         n_fail = n_fail + 1
      end if
   end subroutine check_cice_nonvacuous

   subroutine cice_negative_controls(ref, label, scheme)
      !! Each exchange the multi-rank CICE-port step added must be NEEDED: a decomposed run with it skipped
      !! (`ice_mr_test_skip`) has to differ from the serial reference.  `cice_ice` skips the wind-stress exchange
      !! and the category-state halo (the flux-ghost refresh is the general one of `engine_step_finalize`, gated by `bulk_flux_bl*`
      !! and by `cice_ice_bulk`, which fails without it).
      type(snap_t), intent(in) :: ref
      character(len=*), intent(in) :: label, scheme
      integer :: skips(5), nskip, is, nbad, nfin, bit
      integer :: tot(2)
      type(snap_t) :: dec
      logical :: ok
      character(len=96) :: tag

      ! the seam refresh of the implicit ice-ocean drag faces (lambda, u_ref) is needed too
      skips = [ICE_SKIP_STRESS_HALO, ICE_SKIP_STATE_HALO, ICE_SKIP_IMPL_HALO, 0, 0]
      nskip = 3
      if (label == "cice_ice_fold") then
         ! the fold: the stress pair's sign, its fold exchange, the fold-row flux pairing of the transport, the state halo,
         ! the implicit-drag faces' refresh
         skips = [ICE_SKIP_FOLD_SIGN, ICE_SKIP_FOLD_PAIR, ICE_SKIP_FOLD_FLUX, ICE_SKIP_STATE_HALO, ICE_SKIP_IMPL_HALO]
         nskip = 5
      end if
      if (label == "cice_ice_fast") then
         ! the ghosts of the landfast flag, read by the seam faces and corners
         skips(1) = ICE_SKIP_FAST_HALO
         nskip = 1
      end if
      do is = 1, nskip + 1
         ! the last control of `cice_ice` repeats the stress skip under a y-only split (1 x nprocs)
         bit = skips(min(is, nskip))
         if (is > nskip) bit = merge(ICE_SKIP_FOLD_SIGN, ICE_SKIP_STRESS_HALO, label == "cice_ice_fold")
         if (label == "cice_ice_fast") bit = ICE_SKIP_FAST_HALO
         ice_mr_test_skip = bit
         if (is > nskip) then
            call run_one(case_nml(label, scheme, 1, nprocs), nprocs, rank, dec, ok)
         else
            call run_one(case_nml(label, scheme, nprocs, 1), nprocs, rank, dec, ok)
         end if
         ice_mr_test_skip = 0
         nbad = 0
         nfin = 0
         if (ok) call compare(dec, ref, nbad, nfin, "negctrl", quiet=.true.)
         tot = [nbad, merge(0, 1, ok)]
         call allreduce(comm, tot, op=MPI_SUM)
         write (tag, '(4a,i0,a)') label, "/", scheme, " negative control, skip bit ", bit, &
            str_merge(" (y-only split)", "               ", is > nskip)
         if (tot(1) + tot(2) == 0) then
            if (rank == 0) write (*, '(2a)') "FAIL ", trim(tag)//": the run with the exchange skipped is IDENTICAL (not detected)"
            n_fail = n_fail + 1
         else if (rank == 0) then
            write (*, '(3a,i0,a,i0,a)') "case ", trim(tag), ": DETECTED (", tot(1), " mismatching values, ", tot(2), &
               " failed runs)"
         end if
      end do
   end subroutine cice_negative_controls

   pure function is_led_label(label) result(yes)
      !! A `cice_ice*_led` case (the ledger on).
      character(len=*), intent(in) :: label
      logical :: yes
      integer :: n

      n = len_trim(label)
      yes = .false.
      if (index(label, "cice_ice") == 1 .and. n > 4) yes = label(n - 3:n) == "_led"
   end function is_led_label

   subroutine check_ledger_nonvacuous(ref, tag, thin_snow)
      !! The serial reference's ledger report must be live: finite, steps counted, a non-zero cumulative scale in each
      !! line, and the state totals of ice (positive mass, negative enthalpy).  Layout of `take_ledger`: the three global
      !! totals, the step counter, the cumulative zap terms, snow reset, clip record, worst and scales close it.
      type(snap_t), intent(in) :: ref
      character(len=*), intent(in) :: tag
      logical, intent(in) :: thin_snow
         !! The case carries thin cold snow: the cumulative thin-snow reset must be non-zero.
      integer :: n, q, e
      real(wp) :: r

      n = size(ref%led)
      ! the serial run's cumulative residuals close in every stage and line (water and salt everywhere, heat everywhere but
      ! `therm1`, whose solver tolerance and thin-snow reset are not round-off): in particular the `transport` stage, whose fold-row
      ! face fluxes are shared by two cells, is neither double counted nor dropped
      do q = 1, 3
         do e = 1, 8
            if (q == 3 .and. e == 1) cycle
            r = abs(ref%led(n - 47 + (q - 1) + 3*(e - 1)))/max(ref%led(n - 23 + q - 1), tiny(1.0_wp))
            if (.not. (r < 1.0e-9_wp)) then
               write (*, '(3a,2i2,es10.2,a,i0)') "FAIL ", tag, ": the ledger does not close (line, stage, |res|/scale):", q, e, r, &
                  ", rank ", rank
               n_fail = n_fail + 1
            end if
         end do
      end do
      if (thin_snow) then
         if (.not. (ref%led(n - 7) > 0.0_wp)) then
            write (*, '(3a,i0)') "FAIL ", tag, ": the thin-snow reset is zero in the serial reference (vacuous), rank ", rank
            n_fail = n_fail + 1
         end if
      end if
      if (.not. all(ieee_is_finite(ref%led)) .or. .not. (ref%led(n - 3) > 0.0_wp) .or. &
          .not. all(ref%led(n - 23:n - 21) > 0.0_wp) .or. .not. (ref%led(n - 2) > 0.0_wp) .or. .not. (ref%led(n) < 0.0_wp)) then
 write (*, '(3a,i0)') "FAIL ", tag, ": the ledger report is dead (non-finite, no steps, a zero scale, or empty totals), rank ", rank
         n_fail = n_fail + 1
      end if
   end subroutine check_ledger_nonvacuous

   function tiles_differ(a, b, report) result(nbad)
      !! Bitwise, every element of every field of two snapshots of the SAME decomposition (tile against tile, ghosts
      !! included), and the console ice totals.  (`compare` is tile against the serial run's whole domain.)
      type(snap_t), intent(in) :: a, b
      character(len=*), intent(in) :: report
      integer :: nbad
      integer :: e, nb

      nbad = 0
      if (a%n /= b%n) then
         write (*, '(a,i0,2a)') "  rank ", rank, " field count differs: ", report
         nbad = 1
         return
      end if
      if (any(transfer(a%ice_tot, [0_int64]) /= transfer(b%ice_tot, [0_int64]))) nbad = nbad + 1
      do e = 1, a%n
         if (a%f(e)%tag /= b%f(e)%tag .or. any(shape(a%f(e)%a) /= shape(b%f(e)%a))) then
            nbad = nbad + 1
            cycle
         end if
         nb = count(transfer(a%f(e)%a, 0_int64, size(a%f(e)%a)) /= transfer(b%f(e)%a, 0_int64, size(b%f(e)%a)))
         if (nb > 0) write (*, '(a,i0,5a,i0)') "  rank ", rank, " ", report, " ", trim(a%f(e)%tag), ": mismatches=", nb
         nbad = nbad + nb
      end do
   end function tiles_differ

   subroutine check_ledger_observer(nml, on, tag, nbad)
      !! The same decomposed run with the ledger OFF must equal the ledger-on run in every registry field (the whole
      !! tile, ghosts included: the two runs share the decomposition, so the arrays are compared element by element), the
      !! console ice totals included: the ledger only reads.
      character(len=*), intent(in) :: nml, tag
      type(snap_t), intent(in) :: on
      integer, intent(out) :: nbad
      type(snap_t) :: off
      character(len=:), allocatable :: nml_off
      integer :: nb, tot(2)
      logical :: ok

      nml_off = nml
      call replace_once(nml_off, "ledger = true"//new_line("a"), "")
      call run_one(nml_off, nprocs, rank, off, ok)
      nb = 0
      nb = 0
      if (ok) nb = tiles_differ(on, off, trim(tag)//" ledger on vs off")
      tot = [nb, merge(0, 1, ok)]
      call allreduce(comm, tot, op=MPI_SUM)
      nbad = tot(1) + tot(2)
      if (rank == 0 .and. nbad == 0) write (*, '(3a)') "case ", trim(tag), ": ledger on == ledger off in every field (observer)"
      if (rank == 0 .and. nbad > 0) write (*, '(3a,i0)') "FAIL ", trim(tag), ": ledger on differs from off: ", nbad
      if (nbad > 0) nbad = 1
   end subroutine check_ledger_observer

   subroutine cice_ledger_negative_control(ref, label, scheme)
      !! A ledger term left RANK-LOCAL (`ice_lt_test_local`: the step's reduction discards the cross-rank sum of the mass
      !! total after `therm1`) must make the decomposed ledger report differ from the serial one: the comparison can
      !! tell a missing reduction.
      type(snap_t), intent(in) :: ref
      character(len=*), intent(in) :: label, scheme
      type(snap_t) :: dec
      integer :: nbad, nfin, tot(2)
      logical :: ok

      ice_lt_test_local = ice_lt_ix_state(1, ICE_LT_THERM1)
      call run_one(case_nml(label, scheme, nprocs, 1), nprocs, rank, dec, ok)
      ice_lt_test_local = 0
      nbad = 0
      nfin = 0
      if (ok) call compare(dec, ref, nbad, nfin, "ledger negctrl", quiet=.true.)
      tot = [nbad, merge(0, 1, ok)]
      call allreduce(comm, tot, op=MPI_SUM)
      if (tot(1) + tot(2) == 0) then
         if (rank == 0) write (*, '(2a)') "FAIL ", trim(label)//": a ledger term left rank-local is IDENTICAL to the serial report (not detected)"
         n_fail = n_fail + 1
      else if (rank == 0) then
         write (*, '(3a,i0,a)') "case ", trim(label), " ledger negative control (term left rank-local): DETECTED (", tot(1), " mismatching values)"
      end if
   end subroutine cice_ledger_negative_control

   subroutine check_cice_ledger_poison()
      !! A NaN summand on ONE rank must make EVERY rank's ledger read NaN (the EFP poison counter rides the same
      !! collective), and nothing may hang: the step's totals are summed once, the verdict is the global one.  Control: the
      !! same sequence on the clean state is finite on every rank.
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(transport_seam_t) :: sm
      real(wp) :: t
      integer :: ierr, n, ng, pass, st(2), smin(2), smax(2)
      logical :: fin

      call read_config_from_toml_string(case_nml("cice_ice_led", "pred_corr", nprocs, 1), cfg, ierr=ierr)
      call validate_config(cfg, ierr)
      call engine_setup(engine, cfg, ierr, compute_rank=rank, compute_size=nprocs)
      if (ierr /= OCEAN_STATUS_OK) then
         write (*, '(a,i0)') "FAIL cice ledger poison: setup failed on rank ", rank
         n_fail = n_fail + 1
         return
      end if
      call engine_enter_data(engine, cfg)
      t = 0.0_wp
      do n = 1, 3
         call engine_step(engine, DT, t, ierr=ierr)
         call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
         call engine_step_finalize(engine, DT, t, ierr=ierr)
         t = t + DT
      end do
      ng = engine%grid%nghost
      call ice_transport_seam_bind_reductions(sm, engine%grid, engine%state%bc)
      do pass = 1, 2
         associate (L => engine%state%icec%ledger, c => engine%state%ice%cice, w => engine%state%icec%work)
            if (pass == 2 .and. rank == nprocs - 1) then
               !$acc update self(c%vicen)   ! the host copy is stale after the device steps: pull, poke, push
               c%vicen(ng + 2, ng + 2, 1) = ieee_value(1.0_wp, ieee_quiet_nan)
               !$acc update device(c%vicen)
            end if
            call L%begin(c, DT, w%fsnow, w%frain, w%flw, .false.)
            call L%probe(ICE_LT_RIDGING, c, engine%state%icec%flux)
            call L%end_step(sm)
            fin = L%finite .and. ieee_is_finite(L%cum_scale(1)) .and. ieee_is_finite(L%tab%dstate(1, ICE_LT_RIDGING))
            st = [merge(1, 0, fin), merge(1, 0, L%valid)]
         end associate
         smin = st
         smax = st
         call allreduce(comm, smin, op=MPI_MIN)
         call allreduce(comm, smax, op=MPI_MAX)
         if (any(smin /= smax)) then
            write (*, '(a,i0,a,2(1x,i0),a,i0)') "FAIL cice ledger poison pass ", pass, ": the ranks disagree:", st, " rank ", rank
            n_fail = n_fail + 1
         else if (pass == 1 .and. .not. (st(1) == 1 .and. st(2) == 1)) then
            write (*, '(a,i0)') "FAIL cice ledger poison control: the clean state is not finite on every rank, rank ", rank
            n_fail = n_fail + 1
         else if (pass == 2 .and. st(1) /= 0) then
            write (*, '(a,i0)') "FAIL cice ledger poison: a NaN on one rank was not seen by every rank, rank ", rank
            n_fail = n_fail + 1
         else if (rank == 0) then
            if (pass == 1) write (*, '(a)') "case cice ledger poison control: finite on every rank (ok)"
            if (pass == 2) write (*, '(a)') "case cice ledger poison: a NaN summand on one rank reads NaN on EVERY rank (ok)"
         end if
      end do
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine check_cice_ledger_poison

   subroutine check_wl_ghost_free()
      !! Poisoned ghosts: no WOMBAT-lite kernel reads a ghost cell. Engines of the same case run the same few
      !! steps; on the poisoned ones every ghost cell of everything the source and the sinking read (the thicknesses, all
      !! tracers, the shortwave, the boundary-layer depth, the tracer diffusivity, the gas-exchange / load / dust
      !! window means and the sediment pools) is set to NaN, then both take the source step and the sinking solve
      !! (called directly: inside a step the halo exchange refreshes the ghosts first, which would hide a read).
      !! Every restart-registry field of the poisoned engine must equal the clean one on the owned cells, bitwise,
      !! and a NaN planted on an OWNED cell of a copy must be flagged (the control: the comparison sees NaN). Two
      !! poison values, because a NaN is laundered by a NaN-blind `max`/`min` or `if/else` clamp under the CPU `-fast`
      !! builds (a ghost read feeding one could pass unseen): the NaN, and a huge finite value (`WL_GHOST_BIG`), which
      !! no clamp or select can mistake for a clean one.
      character(len=16), parameter :: LABELS(4) = [character(len=16) :: "wl_full", "wl_full_fold", "wl_ice", &
                                                                                                                     "wl_ice_fw"]
      character(len=8), parameter :: POISON_NAME(2) = [character(len=8) :: "NaN", "huge"]
      integer :: il, px, nbad, nb_c, pm
      type(snap_t), allocatable :: clean, poisoned
      logical :: ok_a, ok_b
      integer :: ok_all(1)

      allocate (clean, poisoned)
      do il = 1, size(LABELS)
         do px = nprocs, 1, -1
            if (mod(nprocs, px) /= 0) cycle
            call wl_ghost_engine(case_nml(trim(LABELS(il)), "pred_corr", px, nprocs/px), 0, clean, ok_a)
            do pm = 1, 2
               call wl_ghost_engine(case_nml(trim(LABELS(il)), "pred_corr", px, nprocs/px), pm, poisoned, ok_b)
               ok_all = merge(1, 0, ok_a .and. ok_b)
               call allreduce(comm, ok_all, op=MPI_MIN)
               if (ok_all(1) == 0) then
                  if (rank == 0) write (*, '(3a,i0,a,i0)') "FAIL wl ghost-free ", trim(LABELS(il)), " ", px, "x", nprocs/px
                  n_fail = n_fail + 1
                  cycle
               end if
               call compare_owned_local(poisoned, clean, nbad, "wl ghost-free "//trim(LABELS(il)), .false.)
               ! the control: a NaN on an owned cell of the first field must not compare equal
               nb_c = 0
               call plant_owned_nan(poisoned)
               call compare_owned_local(poisoned, clean, nb_c, "wl ghost-free control", .true.)
               nbad = nbad + merge(0, 1, nb_c > 0)
               nb_c = nbad
               call allreduce(comm, nb_c, op=MPI_SUM)
               if (nb_c > 0) n_fail = n_fail + 1
               if (rank == 0) then
                  if (nb_c == 0) then
                     write (*, '(a,i0,a,i0,a)') "case wl ghost-free "//trim(LABELS(il))//" ", px, "x", nprocs/px, &
                        ": "//trim(POISON_NAME(pm))//" ghosts, source + sinking owned cells IDENTICAL "// &
                        "(control sees NaN) (ok)"
                  else
                     write (*, '(a,i0,a,i0,a,i0)') "FAIL wl ghost-free "//trim(LABELS(il))//" ", px, "x", nprocs/px, &
                        ": mismatches=", nb_c
                  end if
               end if
            end do
         end do
      end do
   end subroutine check_wl_ghost_free

   subroutine compare_owned_local(a, b, nbad, report, quiet)
      !! Bitwise comparison of two snapshots taken on THIS rank with the same decomposition (`compare` indexes its
      !! reference as the one-rank GLOBAL run): every registry field over the owned window, one edge face included
      !! (ghosts dropped on both sides, a NaN compares by its bits).
      type(snap_t), intent(in) :: a, b
      integer, intent(out) :: nbad
      character(len=*), intent(in) :: report
      logical, intent(in) :: quiet
      integer :: e, i, j, k, nb, ng
      logical :: first

      nbad = 0
      if (a%n /= b%n .or. a%ng /= b%ng) then
         nbad = 1
         return
      end if
      ng = a%ng
      do e = 1, a%n
         nb = 0
         first = .true.
         do k = 1, size(a%f(e)%a, 3)
            do j = ng + 1, size(a%f(e)%a, 2) - ng
               do i = ng + 1, size(a%f(e)%a, 1) - ng
                  if (transfer(a%f(e)%a(i, j, k), 0_int64) /= transfer(b%f(e)%a(i, j, k), 0_int64)) then
                     nb = nb + 1
                     if (first .and. .not. quiet) then
                        write (*, '(a,i0,5a,3(1x,i0),2es24.16)') "  rank ", rank, " ", report, " ", trim(a%f(e)%tag), &
                           ": first mismatch at (i,j,k)", i, j, k, a%f(e)%a(i, j, k), b%f(e)%a(i, j, k)
                        first = .false.
                     end if
                  end if
               end do
            end do
         end do
         nbad = nbad + nb
      end do
   end subroutine compare_owned_local

   subroutine plant_owned_nan(snap)
      !! A NaN on the first owned cell of the first field (the comparison control).
      type(snap_t), intent(inout) :: snap
      if (snap%n > 0) snap%f(1)%a(snap%ng + 1, snap%ng + 1, 1) = ieee_value(1.0_wp, ieee_quiet_nan)
   end subroutine plant_owned_nan

   subroutine wl_ghost_engine(nml, pmode, snap, ok)
      !! `WL_GHOST_STEPS` steps of the case, then (optionally poisoned ghosts and) the direct source + sinking call,
      !! then the registry snapshot. `pmode`: 0 clean, 1 NaN ghosts, 2 huge finite ghosts (`WL_GHOST_BIG`).
      character(len=*), intent(in) :: nml
      integer, intent(in) :: pmode
      type(snap_t), intent(out) :: snap
      logical, intent(out) :: ok
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t, tdt
      integer :: ierr, n, k, ng, nxp, nyp
      real(wp) :: pv

      ok = .false.
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_setup(engine, cfg, ierr, compute_rank=rank, compute_size=nprocs)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(engine, cfg)
      t = 0.0_wp
      do n = 1, WL_GHOST_STEPS
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         t = t + DT
      end do
      if (ierr == OCEAN_STATUS_OK) then
         ng = engine%grid%nghost
         nxp = engine%grid%nx_phys
         nyp = engine%grid%ny_phys
         pv = ieee_value(1.0_wp, ieee_quiet_nan)
         if (pmode == 2) pv = WL_GHOST_BIG
         if (pmode > 0) then
            call poison_ghosts_3d(engine%state%multilayer%h_layer, ng, nxp, nyp, pv)
            do k = 1, size(engine%state%multilayer%tracers)
               call poison_ghosts_3d(engine%state%multilayer%tracers(k)%c, ng, nxp, nyp, pv)
            end do
            call poison_ghosts_2d(engine%state%surface_flux%sw_net, ng, nxp, nyp, pv)
            if (allocated(engine%state%epbl%mld)) call poison_ghosts_2d(engine%state%epbl%mld, ng, nxp, nyp, pv)
            if (allocated(engine%state%vmix%bl_depth)) call poison_ghosts_2d(engine%state%vmix%bl_depth, ng, nxp, nyp, pv)
            if (allocated(engine%state%vmix%ks)) call poison_ghosts_3d(engine%state%vmix%ks, ng, nxp, nyp, pv)
            associate (wl => engine%state%wombatlite)
               if (allocated(wl%gx_u10sq)) call poison_ghosts_2d(wl%gx_u10sq, ng, nxp, nyp, pv)
               if (allocated(wl%gx_openw)) call poison_ghosts_2d(wl%gx_openw, ng, nxp, nyp, pv)
               if (allocated(wl%gx_patm)) call poison_ghosts_2d(wl%gx_patm, ng, nxp, nyp, pv)
               if (allocated(wl%gx_acc_wo)) call poison_ghosts_2d(wl%gx_acc_wo, ng, nxp, nyp, pv)
               if (allocated(wl%gx_acc_wop)) call poison_ghosts_2d(wl%gx_acc_wop, ng, nxp, nyp, pv)
               if (allocated(wl%ld_acc_lr)) call poison_ghosts_2d(wl%ld_acc_lr, ng, nxp, nyp, pv)
               if (allocated(wl%vf_restore)) call poison_ghosts_2d(wl%vf_restore, ng, nxp, nyp, pv)
               if (allocated(wl%dust_acc)) call poison_ghosts_2d(wl%dust_acc, ng, nxp, nyp, pv)
               if (allocated(wl%det_sediment)) call poison_ghosts_2d(wl%det_sediment, ng, nxp, nyp, pv)
               if (allocated(wl%detfe_sediment)) call poison_ghosts_2d(wl%detfe_sediment, ng, nxp, nyp, pv)
               if (allocated(wl%caco3_sediment)) call poison_ghosts_2d(wl%caco3_sediment, ng, nxp, nyp, pv)
            end associate
         end if
         tdt = engine%state%dyn%therm_dt(DT)
         call ocean_wombatlite_source(engine%grid, engine%state%multilayer, engine%state%wombatlite, tdt, &
                                      sf=engine%state%surface_flux, epbl=engine%state%epbl, vmix=engine%state%vmix)
         call ocean_wombatlite_sink(engine%grid, engine%state%multilayer, engine%state%wombatlite, tdt, &
                                    engine%state%vdiff, engine%state%vmix)
         call take_snapshot(engine, snap)
         ok = .true.
      end if
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine wl_ghost_engine

   subroutine poison_ghosts_2d(a, ng, nxp, nyp, val)
      !! `val` into every cell of `a` outside the owned window (host copy refreshed from the device first, pushed after).
      real(wp), intent(inout) :: a(:, :)
      integer, intent(in) :: ng, nxp, nyp
      real(wp), intent(in) :: val
      real(wp), allocatable :: keep(:, :)
      !$acc update self(a)
      keep = a(ng + 1:ng + nxp, ng + 1:ng + nyp)
      a = val
      a(ng + 1:ng + nxp, ng + 1:ng + nyp) = keep
      !$acc update device(a)
   end subroutine poison_ghosts_2d

   subroutine poison_ghosts_3d(a, ng, nxp, nyp, val)
      !! As `poison_ghosts_2d`, every layer.
      real(wp), intent(inout) :: a(:, :, :)
      integer, intent(in) :: ng, nxp, nyp
      real(wp), intent(in) :: val
      real(wp), allocatable :: keep(:, :, :)
      !$acc update self(a)
      keep = a(ng + 1:ng + nxp, ng + 1:ng + nyp, :)
      a = val
      a(ng + 1:ng + nxp, ng + 1:ng + nyp, :) = keep
      !$acc update device(a)
   end subroutine poison_ghosts_3d

   subroutine check_wl_carbonate_fault()
      !! One-rank fault injection of the carbonate-failure stop. `ocean_wombatlite_source` ends the run with an
      !! `error stop` when the verdict is positive, which a test cannot survive, so the RANK-UNIFORM VERDICT itself
      !! (`ocean_wombatlite_carbonate_verdict`, the solve + owned-cell failure count + max reduction the source
      !! branches on) is checked instead: after three steps of `wl_full`, (1) the clean state
      !! gives 0 on every rank; (2) a NaN dissolved inorganic carbon in ONE owned cell of the LAST rank gives a
      !! positive verdict on EVERY rank (and the same number), so every rank takes the stop branch together and none
      !! is left waiting in a halo exchange.
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t, v_clean, v_bad, vmm(2)
      integer :: ierr, n, ng, kdic

      call read_config_from_toml_string(case_nml("wl_full", "pred_corr", nprocs, 1), cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      if (ierr == OCEAN_STATUS_OK) call engine_setup(engine, cfg, ierr, compute_rank=rank, compute_size=nprocs)
      if (ierr /= OCEAN_STATUS_OK) then
         write (*, '(a,i0)') "FAIL wl carbonate fault injection: setup failed on rank ", rank
         n_fail = n_fail + 1
         return
      end if
      call engine_enter_data(engine, cfg)
      t = 0.0_wp
      do n = 1, 3
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         t = t + DT
      end do
      if (ierr /= OCEAN_STATUS_OK) then
         write (*, '(a,i0)') "FAIL wl carbonate fault injection: a step failed on rank ", rank
         n_fail = n_fail + 1
         call engine_exit_data(engine)
         call engine_teardown(engine)
         return
      end if
      call ocean_wombatlite_carbonate_verdict(engine%grid, engine%state%multilayer, engine%state%wombatlite, v_clean)
      ng = engine%grid%nghost
      kdic = engine%state%wombatlite%idx(WL_DIC)
      if (rank == nprocs - 1) then
         ! the cell must be wet, else the count would skip it and the failure would read as a verdict bug
         call update_self_h(engine%state%multilayer%h_layer)
         if (engine%state%multilayer%h_layer(ng + 2, ng + 2, 2) <= H_VANISHED) then
            write (*, '(a)') "FAIL wl carbonate fault injection: the poisoned cell is not wet (test setup)"
            n_fail = n_fail + 1
         end if
         call poison_one_cell(engine%state%multilayer%tracers(kdic)%c, ng + 2, ng + 2, 2)
      end if
      call ocean_wombatlite_carbonate_verdict(engine%grid, engine%state%multilayer, engine%state%wombatlite, v_bad)
      vmm = [v_bad, -v_bad]
      call allreduce(comm, vmm, op=MPI_MAX)
      if (v_clean /= 0.0_wp) then
         write (*, '(a,es10.2,a,i0)') "FAIL wl carbonate fault injection: the clean state reads a failure ", v_clean, &
            " on rank ", rank
         n_fail = n_fail + 1
      else if (vmm(1) /= -vmm(2) .or. .not. (v_bad > 0.0_wp)) then
         write (*, '(a,2es10.2,a,i0)') "FAIL wl carbonate fault injection: the verdict differs or is zero ", v_bad, vmm(1), &
            " rank ", rank
         n_fail = n_fail + 1
      else if (rank == 0) then
         write (*, '(a,f4.1)') "case wl carbonate fault injection: a NaN dic in one cell of the last rank gives the "// &
            "same positive verdict on EVERY rank (clean state: 0), count = ", v_bad
      end if
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine check_wl_carbonate_fault

   subroutine update_self_h(h)
      !! Host copy of the layer thicknesses refreshed from the device.
      real(wp), intent(inout) :: h(:, :, :)
      !$acc update self(h)
   end subroutine update_self_h

   subroutine poison_one_cell(a, i, j, k)
      !! NaN into one cell of `a` (host copy refreshed from the device first, pushed after).
      real(wp), intent(inout) :: a(:, :, :)
      integer, intent(in) :: i, j, k
      !$acc update self(a)
      a(i, j, k) = ieee_value(1.0_wp, ieee_quiet_nan)
      !$acc update device(a)
   end subroutine poison_one_cell

   subroutine check_icecav_restart_refusal(label)
      !! A checkpoint with banked frazil under the shelf, held by ONE rank only (rank 0, its first owned cell,
      !! which the shelf covers), resumed on every rank: the refusal counts the cells over ALL ranks, so every
      !! rank must refuse with the same verdict (a rank that returned alone would leave the others in a
      !! collective).  No rank returns early: the cold start and the write are agreed on by one reduction
      !! before the collective resume leg.
      character(len=*), intent(in) :: label
      character(len=*), parameter :: NAME = "the restart file has sea ice, snow or banked frazil under the ice shelf"
      real(wp), parameter :: FRAZIL_BANKED = 1.0e4_wp
         !! Heat banked in the doctored cell [J m-2]: any non-zero value is refused.
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      character(len=512) :: fname
      character(len=96) :: tag
      integer :: ierr, ierr2, step0, m, ng, v(2), vmin(2), vmax(2), okv(1)
      real(wp) :: t

      tag = trim(label)//" restart with ice under the shelf"
      if (rank == 0) call ensure_directory_exists(RST_DIR)
      call comm%barrier()
      fname = output_rank_filename(RST_DIR, "restart", rank)
      t = 0.0_wp
      call read_config_from_toml_string(case_nml(label, "pred_corr", nprocs, 1), cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      if (ierr == OCEAN_STATUS_OK) then
         call engine_setup(engine, cfg, ierr, compute_rank=rank, compute_size=nprocs)
         if (ierr == OCEAN_STATUS_OK) then
            ng = engine%grid%nghost
            ! The planted cell must lie under the shelf, or the refusal leg tests nothing.
            if (rank == 0 .and. engine%state%metrics%cover_frac(ng + 1, ng + 1) <= COVER_HALF) then
               write (*, '(3a)') "FAIL ", trim(tag), ": the planted cell (1,1) is not under the shelf (vacuous)"
               ierr = OCEAN_STATUS_ERR_SETUP
            end if
            if (rank == 0) engine%state%ice%frazil_heat(ng + 1, ng + 1) = FRAZIL_BANKED
            call engine_enter_data(engine, cfg)
            call ocean_state_restart_write(engine%state, engine%grid, engine%decomp, trim(fname), t, 0, ierr=ierr)
            call engine_exit_data(engine)
         end if
         call engine_teardown(engine)
      end if
      okv = merge(1, 0, ierr == OCEAN_STATUS_OK)
      call allreduce(comm, okv, op=MPI_MIN)
      if (okv(1) == 0) then
         if (rank == 0) write (*, '(3a)') "FAIL ", trim(tag), ": the cold start or the checkpoint write failed on some rank"
         if (ierr /= OCEAN_STATUS_OK) write (*, '(3a,i0)') "FAIL ", trim(tag), ": it failed on rank ", rank
         call delete_file(trim(fname))
         n_fail = n_fail + 1
         return
      end if
      call comm%barrier()
      call read_config_from_toml_string(case_nml(label, "pred_corr", nprocs, 1), cfg, ierr=ierr2)
      if (ierr2 == OCEAN_STATUS_OK) call validate_config(cfg, ierr2)
      call error_ring_clear()
      if (ierr2 == OCEAN_STATUS_OK) then
         call engine_setup(engine, cfg, ierr2, compute_rank=rank, compute_size=nprocs, &
                           restart_file=RST_DIR, t_restart=t, step_restart=step0)
         call engine_teardown(engine)
      end if
      v = [merge(1, 0, ierr2 /= OCEAN_STATUS_OK), 0]
      do m = 0, error_ring_count() - 1
         if (index(error_ring_get(m), NAME) > 0) v(2) = 1
      end do
      call delete_file(trim(fname))
      vmin = v
      vmax = v
      call allreduce(comm, vmin, op=MPI_MIN)
      call allreduce(comm, vmax, op=MPI_MAX)
      if (any(vmin /= 1) .or. any(vmax /= 1)) then
         write (*, '(3a,2(1x,i0),a,i0)') "FAIL ", trim(tag), ": not every rank refused it by name (refused, named):", v, &
            " rank ", rank
         n_fail = n_fail + 1
      else if (rank == 0) then
         write (*, '(3a)') "case ", trim(tag), ": every rank refused it, by name, with the same verdict (ok)"
      end if
   end subroutine check_icecav_restart_refusal

   subroutine check_cice_faults()
      !! Fault injection on a decomposed CICE-port run: ONE rank gets a bad state and EVERY rank must come out of
      !! the step with the same verdict (no hang: a rank that stopped alone would leave the others in a halo
      !! exchange).  (1) a NaN category area on the first rank: every rank reports the fatal error word, the same
      !! mask and the same global first offender; (2) the ocean import refusing on the LAST rank only (a hook
      !! status): every rank reports that stage failed.  (3) the reduction of the error words itself: bound to
      !! the collective, every rank holds the one global summary; unbound (rank-local, the negative control) the
      !! ranks disagree.
      integer :: kind

      do kind = 1, 2
         call cice_fault_case(kind)
      end do
      call cice_err_reduce_case()
   end subroutine check_cice_faults

   subroutine cice_fault_case(kind)
      integer, intent(in) :: kind
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(ice_step_result_t) :: res
      real(wp) :: t
      integer :: ierr, n, ng, stat(5), smin(5), smax(5), nx_save, expect(1)
      character(len=48) :: what

      if (kind == 1) then
         what = "NaN category area on the last rank"
      else
         what = "ocean import refuses on the last rank"
      end if
      call read_config_from_toml_string(case_nml("cice_ice", "pred_corr", nprocs, 1), cfg, ierr=ierr)
      call validate_config(cfg, ierr)
      call engine_setup(engine, cfg, ierr, compute_rank=rank, compute_size=nprocs)
      if (ierr /= OCEAN_STATUS_OK) then
         write (*, '(a,i0)') "FAIL cice fault injection: setup failed on rank ", rank
         n_fail = n_fail + 1
         return
      end if
      call engine_enter_data(engine, cfg)
      t = 0.0_wp
      do n = 1, 3
         call engine_step(engine, DT, t, ierr=ierr)
         call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
         call engine_step_finalize(engine, DT, t, ierr=ierr)
         t = t + DT
      end do
      ng = engine%grid%nghost
      nx_save = engine%state%icec%oin%nx
      expect = [0]
      if (kind == 1 .and. rank == nprocs - 1) then
         ! the LAST rank (a non-zero global offset), so the global first-offender index must be decoded right
         expect = [(2 - 1)*NX_G + 2 + engine%grid%i_offset_global]
         !$acc update self(engine%state%ice%cice%aicen)   ! the host copy is stale after the device steps
         engine%state%ice%cice%aicen(ng + 2, ng + 2, 1) = ieee_value(1.0_wp, ieee_quiet_nan)
         !$acc update device(engine%state%ice%cice%aicen)
      end if
      if (kind == 2 .and. rank == nprocs - 1) engine%state%icec%oin%nx = 0
      call ice_cice_bind(engine%state, engine%grid)
      call ice_cice_step_result(DT, .false., 3, res)
      engine%state%icec%oin%nx = nx_save
      call allreduce(comm, expect, op=MPI_MAX)
      stat = [res%status, res%stage, int(res%summary%mask), int(res%summary%first_idx), res%stage_status]
      smin = stat
      smax = stat
      call allreduce(comm, smin, op=MPI_MIN)
      call allreduce(comm, smax, op=MPI_MAX)
      if (any(smin /= smax)) then
         write (*, '(3a,5(1x,i0),a,i0)') "FAIL cice fault injection (", trim(what), "): the verdict differs between ranks:", &
            stat, " rank ", rank
         n_fail = n_fail + 1
      else if (kind == 1 .and. .not. (stat(1) == ICE_STEP_FATAL .and. iand(stat(3), int(ICE_ERR_NONFINITE)) /= 0 .and. &
                                      stat(4) == expect(1))) then
         write (*, '(3a,5(1x,i0),a,i0)') "FAIL cice fault injection (", trim(what), "): wrong verdict:", stat, " rank ", rank
         n_fail = n_fail + 1
      else if (kind == 2 .and. .not. (stat(1) == ICE_STEP_STAGE_FAILED .and. stat(2) == ICE_STAGE_OCEAN_IMPORT)) then
         write (*, '(3a,5(1x,i0),a,i0)') "FAIL cice fault injection (", trim(what), "): wrong verdict:", stat, " rank ", rank
         n_fail = n_fail + 1
      else if (rank == 0) then
         write (*, '(3a,5(1x,i0))') "case cice fault injection (", trim(what), "): every rank stopped with the same verdict:", stat
      end if
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine cice_fault_case

   subroutine cice_err_reduce_case()
      !! `ice_err_reduce` on a tiny grid whose error word is set on the first rank only: with the collective bound
      !! every rank holds the same global summary; unbound (the negative control, rank-local) the ranks differ.
      integer, parameter :: N = 4
      integer(int32) :: w(N, N)
      type(ice_err_summary_t) :: summ
      procedure(ice_err_combine_iface), pointer :: p
      integer :: stat(4), smin(4), smax(4), pass
      logical :: agree

      do pass = 1, 2
         w = 0_int32
         if (rank == nprocs - 1) w(2, 3) = ior(ICE_ERR_NONFINITE, ICE_ERR_TSN_RANGE)
         p => null()
         if (pass == 1) p => ice_err_combine_collective
         call ice_err_set_combine(p)
         call ice_err_reduce(w, N, N, 2, 3, 2, 3, 2*rank, 0, 2*nprocs, ICE_ERR_FATAL_MASK, summ)
         p => null()
         call ice_err_set_combine(p)
         stat = [int(summ%mask), int(summ%first_idx), int(summ%first_word), int(summ%count(0)) + int(summ%count(1))]
         smin = stat
         smax = stat
         call allreduce(comm, smin, op=MPI_MIN)
         call allreduce(comm, smax, op=MPI_MAX)
         agree = all(smin == smax)
         if (pass == 1 .and. .not. (agree .and. stat(1) /= 0 .and. stat(2) > 0)) then
            write (*, '(a,4(1x,i0),a,i0)') "FAIL error-word reduction: ranks disagree with the collective bound:", stat, &
               " rank ", rank
            n_fail = n_fail + 1
         else if (pass == 2 .and. agree) then
            write (*, '(a,i0)') "FAIL error-word reduction negative control: rank-local reduction NOT detected, rank ", rank
            n_fail = n_fail + 1
         else if (rank == 0) then
            if (pass == 1) then
               write (*, '(a)') "case error-word reduction: the collective gives one global summary on every rank (ok)"
            else
               write (*, '(a)') "case error-word reduction negative control: rank-local summaries differ (DETECTED)"
            end if
         end if
      end do
   end subroutine cice_err_reduce_case

   subroutine take_ledger(engine, s)
      !! The named-term ledger's report into `s%led` (a no-op with the ledger off): the last closed step's table, the
      !! cumulative accumulators and the GLOBAL state totals (one collective over the real communicator when the run is
      !! decomposed, an identity on the serial reference).  All of it is a global number: it must be the same bits on every
      !! rank, every layout and the serial run.
      type(ocean_engine_t), intent(inout), target :: engine
      type(snap_t), intent(inout) :: s
      type(transport_seam_t) :: sm
      real(wp) :: m, sa, e

      s%led_on = .false.
      if (.not. engine%state%icec%is_init) return
      if (.not. engine%state%icec%ledger%on) return
      call ice_transport_seam_bind_reductions(sm, engine%grid, engine%state%bc)
      call engine%state%icec%ledger%totals(engine%state%ice%cice, m, sa, e, sm)
      associate (L => engine%state%icec%ledger)
         s%led = [reshape(L%tab%dstate, [size(L%tab%dstate)]), reshape(L%tab%fout, [size(L%tab%fout)]), L%tab%fsw, &
                  reshape(L%tab%res, [size(L%tab%res)]), L%tab%scale, &
                  L%tab%snow, L%tab%rain, L%tab%evap, L%tab%lw_in, L%tab%snow_enth, L%tab%atm_rad, L%tab%atm_lat, &
                  L%tab%frz_lat, L%tab%n_clip, L%tab%clip_area, L%tab%drop_vice, L%tab%drop_vsno, L%tab%drop_eice, &
                  L%tab%drop_esno, L%tab%clip_w, L%tab%clip_s, L%tab%clip_h, L%tab%obc_vice, L%tab%obc_vsno, L%tab%obc_eice, &
                  L%tab%obc_esno, L%tab%snow_reset, L%tab%heat_bound, &
                  reshape(L%cum_res, [size(L%cum_res)]), L%cum_scale, L%worst, L%cum_clip, L%cum_snow_reset, &
                  L%cum_zap, L%nsteps, m, sa, e]
         s%led_on = .true.
      end associate
   end subroutine take_ledger

   function led_differs(a, b) result(nb)
      !! Number of bitwise-different entries of the two ledger reports (both runs have one, or both not).
      type(snap_t), intent(in) :: a, b
      integer :: nb

      nb = 0
      if (a%led_on .neqv. b%led_on) then
         nb = 1
         return
      end if
      if (.not. a%led_on) return
      if (size(a%led) /= size(b%led)) then
         nb = 1
         return
      end if
      nb = count(transfer(a%led, 0_int64, size(a%led)) /= transfer(b%led, 0_int64, size(b%led)))
   end function led_differs

   subroutine take_snapshot(engine, s)
      !! Host copy of every restart-registry field (device -> host first)
      !! plus the BT end-of-step eta.
      type(ocean_engine_t), intent(inout), target :: engine
      type(snap_t), intent(inout) :: s
      type(restart_registry_t) :: reg
      integer :: e

      call ocean_state_build_restart_registry(engine%state, engine%grid, reg)
      s%n = 0
      do e = 1, reg%n
         associate (en => reg%entries(e))
            if (en%rank == 0) cycle     ! rank-local host scalars (Chapman corners)
            if (en%device_mapped) then
               if (en%rank == 2) then
                  !$acc update self(en%p2)
               else
                  !$acc update self(en%p3)
               end if
            end if
            s%n = s%n + 1
            if (s%n > MAXF) error stop "test_ocean_decomp_bitid_mpi: raise MAXF"
            s%f(s%n)%tag = en%tag
            if (en%rank == 2) then
               allocate (s%f(s%n)%a(size(en%p2, 1), size(en%p2, 2), 1))
               s%f(s%n)%a(:, :, 1) = en%p2
            else
               s%f(s%n)%a = en%p3
            end if
         end associate
      end do
      !$acc update self(engine%state%dyn%bt_work%bt_eta_end)
      s%n = s%n + 1
      if (s%n > MAXF) error stop "test_ocean_decomp_bitid_mpi: raise MAXF"
      s%f(s%n)%tag = "bt_eta_end"
      allocate (s%f(s%n)%a(size(engine%state%dyn%bt_work%bt_eta_end, 1), &
                           size(engine%state%dyn%bt_work%bt_eta_end, 2), 1))
      s%f(s%n)%a(:, :, 1) = engine%state%dyn%bt_work%bt_eta_end
      ! Dynamic wet/dry: the seam-refreshed transport / gate fields are not
      ! restart state; snapshot them so `compare` (owned) and `compare_ghosts`
      ! (seam ghost images) cover them.
      if (allocated(engine%state%dyn%bt_work%wd_wet_dyn)) then
         !$acc update self(engine%state%dyn%bt_work%wd_open_u, engine%state%dyn%bt_work%wd_open_v)
         !$acc update self(engine%state%dyn%bt_work%bt_uhbt, engine%state%dyn%bt_work%bt_vhbt)
         s%n = s%n + 1
         if (s%n > MAXF) error stop "test_ocean_decomp_bitid_mpi: raise MAXF"
         s%f(s%n)%tag = "wd_open_u"
         s%f(s%n)%a = reshape(engine%state%dyn%bt_work%wd_open_u, &
                              [size(engine%state%dyn%bt_work%wd_open_u, 1), &
                               size(engine%state%dyn%bt_work%wd_open_u, 2), 1])
         s%n = s%n + 1
         if (s%n > MAXF) error stop "test_ocean_decomp_bitid_mpi: raise MAXF"
         s%f(s%n)%tag = "wd_open_v"
         s%f(s%n)%a = reshape(engine%state%dyn%bt_work%wd_open_v, &
                              [size(engine%state%dyn%bt_work%wd_open_v, 1), &
                               size(engine%state%dyn%bt_work%wd_open_v, 2), 1])
         s%n = s%n + 1
         if (s%n > MAXF) error stop "test_ocean_decomp_bitid_mpi: raise MAXF"
         s%f(s%n)%tag = "bt_uhbt"
         s%f(s%n)%a = reshape(engine%state%dyn%bt_work%bt_uhbt, &
                              [size(engine%state%dyn%bt_work%bt_uhbt, 1), &
                               size(engine%state%dyn%bt_work%bt_uhbt, 2), 1])
         s%n = s%n + 1
         if (s%n > MAXF) error stop "test_ocean_decomp_bitid_mpi: raise MAXF"
         s%f(s%n)%tag = "bt_vhbt"
         s%f(s%n)%a = reshape(engine%state%dyn%bt_work%bt_vhbt, &
                              [size(engine%state%dyn%bt_work%bt_vhbt, 1), &
                               size(engine%state%dyn%bt_work%bt_vhbt, 2), 1])
      end if
      if (engine%state%metrics%use_cavity) call add_cavity_fields(engine, s)
      if (engine%state%icec%is_init) call add_cice_images(engine, s)
      if (engine%state%wombatlite%sources) call add_wl_outputs(engine, s)
      s%io = engine%grid%i_offset_global
      s%jo = engine%grid%j_offset_global
      s%nxl = engine%grid%nx_phys
      s%nyl = engine%grid%ny_phys
      s%ng = engine%grid%nghost
      s%ngrow = ocean_fold_exchange_grow_count()
   end subroutine take_snapshot

#ifndef RDB_NO_NETCDF
   subroutine check_resume_leg(nml, straight, tag, ref, bth1, bth2)
      !! Write/resume leg: the decomposed run is checkpointed at N_CKPT to per-rank files,
      !! torn down, and resumed via `engine_setup(restart_file=...)` for the remaining
      !! steps. Every registry field and the BT end-of-step eta must equal the straight
      !! decomposed run bitwise over the full local array, ghosts included; failures
      !! count into `n_fail`. `bth1`/`bth2` may give the legs different `bt_halo`
      !! settings (-1 = AUTO). The ghosts then legitimately differ, so the owned cells
      !! are compared against the one-rank `ref`.
      character(len=*), intent(in) :: nml, tag
      type(snap_t), intent(in) :: straight
      type(snap_t), intent(in), optional :: ref
      integer, intent(in), optional :: bth1, bth2
      type(snap_t) :: res
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      character(len=512) :: fname
      integer :: ierr, step0, glob(2), nb, nfin_r
      real(wp) :: t
      logical :: ok

      ok = .false.
      nb = 0
      if (rank == 0) call ensure_directory_exists(RST_DIR)
      call comm%barrier()
      fname = output_rank_filename(RST_DIR, "restart", rank)

      ! ---- leg 1: N_CKPT steps, checkpoint ----
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (present(bth1)) cfg%ocean%bt%bt_halo = bth1
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      if (ierr == OCEAN_STATUS_OK) &
         call engine_setup(engine, cfg, ierr, compute_rank=rank, compute_size=nprocs)
      if (ierr == OCEAN_STATUS_OK) then
         call engine_enter_data(engine, cfg)
         call start_landfast_day(engine)
         t = 0.0_wp
         call advance(engine, cfg, t, n_ckpt_cur, ierr)
         if (ierr == OCEAN_STATUS_OK) &
            call ocean_state_restart_write(engine%state, engine%grid, engine%decomp, &
                                           trim(fname), t, n_ckpt_cur, ierr=ierr)
         call engine_exit_data(engine)
         call engine_teardown(engine)
      end if
      call comm%barrier()

      ! ---- leg 2: warm restart from the per-rank files, finish ----
      if (ierr == OCEAN_STATUS_OK) then
         call read_config_from_toml_string(nml, cfg, ierr=ierr)
         if (present(bth2)) cfg%ocean%bt%bt_halo = bth2
         if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
         if (ierr == OCEAN_STATUS_OK) &
            call engine_setup(engine, cfg, ierr, compute_rank=rank, compute_size=nprocs, &
                              restart_file=RST_DIR, t_restart=t, step_restart=step0)
         if (ierr == OCEAN_STATUS_OK) then
            if (step0 == n_ckpt_cur .and. engine%warm_restart) then
               call engine_enter_data(engine, cfg)
               call advance(engine, cfg, t, n_steps_cur - n_ckpt_cur, ierr)
               if (ierr == OCEAN_STATUS_OK) then
                  call take_snapshot(engine, res)
                  call take_ledger(engine, res)
                  ok = .true.
               end if
               call engine_exit_data(engine)
            end if
            call engine_teardown(engine)
         end if
      end if
      call delete_file(trim(fname))

      if (ok .and. present(ref)) then
         ! A resumed leg runs no console report, so it has no ice totals of its own:
         ! take the reference's (the fields are what this leg compares).
         res%ice_tot = ref%ice_tot
         call compare(res, ref, nb, nfin_r, tag)
         nb = nb + nfin_r
      else if (ok) then
         call compare_full(res, straight, nb, tag)
      end if
      glob = [nb, merge(0, 1, ok)]
      call allreduce(comm, glob, op=MPI_SUM)
      if (rank == 0) then
         if (sum(glob) == 0) then
            write (*, '(3a,i0,2a)') "case ", tag, " write/resume: IDENTICAL (", &
               straight%n, " fields, ", str_merge("owned cells vs the one-rank reference)", &
                                                  "ghosts included                      )", present(ref))
         else
            write (*, '(3a,i0,a,i0)') "FAIL ", tag, " write/resume: mismatches=", glob(1), &
               " leg_failures=", glob(2)
         end if
      end if
      if (sum(glob) > 0) n_fail = n_fail + 1
   end subroutine check_resume_leg

   subroutine apply_psurf_pattern(engine)
      !! A smooth, spatially varying atmospheric load (Pa) as a function of the GLOBAL
      !! cell index, ghosts included, written host-side before `engine_enter_data` (the
      !! copy-in maps it).  Amplitude 1500 Pa is about 15 cm of inverse barometer; a
      !! uniform load is inert (only its gradient is physical), this one has a
      !! gradient in both directions across every rank seam.
      type(ocean_engine_t), intent(inout) :: engine
      integer :: i, j, gi, gj, ng
      real(wp) :: x, y
      real(wp), parameter :: TWO_PI = 6.283185307179586_wp
      ng = engine%grid%nghost
      do j = 1, size(engine%state%surface_flux%p_surf, 2)
         do i = 1, size(engine%state%surface_flux%p_surf, 1)
            gi = i - ng + engine%grid%i_offset_global
            gj = j - ng + engine%grid%j_offset_global
            x = TWO_PI*real(gi, wp)/real(BTH_NX, wp)
            y = TWO_PI*real(gj, wp)/real(BTH_NY, wp)
            engine%state%surface_flux%p_surf(i, j) = 1500.0_wp*sin(x + 0.5_wp*y) + 700.0_wp*cos(2.0_wp*y)
         end do
      end do
      engine%state%surface_flux%p_surf_atm = engine%state%surface_flux%p_surf
   end subroutine apply_psurf_pattern

   subroutine advance(engine, cfg, t, nsteps, ierr)
      !! The driver's step sequence, `nsteps` times from `t`.
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      real(wp), intent(inout) :: t
      integer, intent(in) :: nsteps
      integer, intent(out) :: ierr
      integer :: n
      ierr = OCEAN_STATUS_OK
      do n = 1, nsteps
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         t = t + DT
      end do
   end subroutine advance

   subroutine compare_full(a, b, nbad, report)
      !! Bitwise, every element of every field (ghosts included) -- the
      !! two runs share a decomposition.
      type(snap_t), intent(in) :: a, b
      integer, intent(out) :: nbad
      character(len=*), intent(in) :: report
      integer :: e, nb
      nbad = 0
      if (a%n /= b%n) then
         write (*, '(a,i0,a,i0,a,i0)') "  rank ", rank, ": field count differs ", a%n, " vs ", b%n
         nbad = 1
         return
      end if
      nb = led_differs(a, b)
      if (nb > 0) write (*, '(a,i0,3a,i0,a)') "  rank ", rank, " ", report, " write/resume ledger report: ", nb, " mismatches"
      nbad = nbad + nb
      do e = 1, a%n
         if (a%f(e)%tag /= b%f(e)%tag .or. any(shape(a%f(e)%a) /= shape(b%f(e)%a))) then
            nbad = nbad + 1
            cycle
         end if
         nb = count(transfer(a%f(e)%a, 0_int64, size(a%f(e)%a)) /= &
                    transfer(b%f(e)%a, 0_int64, size(b%f(e)%a)))
         if (nb > 0) write (*, '(a,i0,5a,i0,a,es10.3)') "  rank ", rank, " ", report, &
            " write/resume ", trim(a%f(e)%tag), ": mismatches=", nb, &
            "  max|diff|=", maxval(abs(a%f(e)%a - b%f(e)%a))
         nbad = nbad + nb
      end do
   end subroutine compare_full

   subroutine delete_file(fname)
      character(len=*), intent(in) :: fname
      integer :: u, ios
      logical :: exists
      inquire (file=fname, exist=exists)
      if (.not. exists) return
      open (newunit=u, file=fname, status="old", iostat=ios)
      if (ios == 0) close (u, status="delete")
   end subroutine delete_file
#endif

   subroutine compare(dec, ref, nbad, nfin, report, quiet, skip_led)
      !! Bitwise comparison of each field's owned window.  A face array is
      !! one wider than the cell array along its stagger; its owned window
      !! then includes both edge faces of the tile.
      type(snap_t), intent(in) :: dec, ref
      integer, intent(out) :: nbad, nfin
      character(len=*), intent(in) :: report
      logical, intent(in), optional :: quiet
         !! Count only (a negative control expects mismatches and need not print them).
      logical, intent(in), optional :: skip_led
         !! Leave the ledger report out (the ledger-off twin of an observer comparison has none).
      integer :: e, i, j, k, ex, ey, nb
      character(len=160) :: first
      logical :: talk, skip

      talk = .true.
      if (present(quiet)) talk = .not. quiet
      skip = .false.
      if (present(skip_led)) skip = skip_led
      nbad = 0
      nfin = 0
      if (dec%n /= ref%n) then
         write (*, '(a,i0,a,i0,a,i0)') "  rank ", rank, ": field count differs ", dec%n, " vs ", ref%n
         nbad = 1
         return
      end if
      if (any(transfer(dec%ice_tot, [0_int64]) /= transfer(ref%ice_tot, [0_int64]))) then
         if (talk) write (*, '(a,i0,2a,3es24.16,a,3es24.16)') "  rank ", rank, " ", report//" console ice totals differ: ", &
            dec%ice_tot, " vs ", ref%ice_tot
         nbad = nbad + 1
      end if
      if (.not. skip) then
         nb = led_differs(dec, ref)
         if (nb > 0) then
            if (talk) write (*, '(a,i0,2a,i0,a)') "  rank ", rank, " ", report//" ledger report differs in ", nb, " value(s)"
            nbad = nbad + nb
         end if
      end if
      do e = 1, dec%n
         if (dec%f(e)%tag /= ref%f(e)%tag) then
            write (*, '(a,i0,4a)') "  rank ", rank, ": field order differs ", &
               trim(dec%f(e)%tag), " vs ", trim(ref%f(e)%tag)
            nbad = nbad + 1
            cycle
         end if
         if (carried_tendency(dec%f(e)%tag)) cycle
         associate (a => dec%f(e)%a, b => ref%f(e)%a)
            ex = size(a, 1) - (dec%nxl + 2*dec%ng)
            ey = size(a, 2) - (dec%nyl + 2*dec%ng)
            nb = 0
            first = ""
            do k = 1, size(a, 3)
               do j = dec%ng + 1, dec%ng + dec%nyl + ey
                  do i = dec%ng + 1, dec%ng + dec%nxl + ex
                     if (.not. ieee_is_finite(b(i + dec%io, j + dec%jo, k))) nfin = nfin + 1
                     if (transfer(a(i, j, k), 0_int64) /= &
                         transfer(b(i + dec%io, j + dec%jo, k), 0_int64)) then
                        if (nb == 0) write (first, '(a,3(i0,1x),a,es24.16,a,es24.16)') &
                           "first at local (i,j,k)=", i, j, k, ": ", a(i, j, k), " vs ", &
                           b(i + dec%io, j + dec%jo, k)
                        nb = nb + 1
                     end if
                  end do
               end do
            end do
         end associate
         if (nb > 0 .and. talk) then
            write (*, '(a,i0,5a,i0,2a)') "  rank ", rank, " ", report, " ", &
               trim(dec%f(e)%tag), ": mismatches=", nb, "  ", trim(first)
            if (where_report) call report_where(dec, ref, e, report)
         end if
         nbad = nbad + nb
      end do
   end subroutine compare

   subroutine report_where(dec, ref, e, report)
      !! `bth_*` cases: where field `e`'s mismatching owned cells sit (max abs
      !! difference; distance in cells to the nearest rank seam, to the
      !! nearest global physical edge, and the first/last substep-reach
      !! context `n_inner`).
      type(snap_t), intent(in) :: dec, ref
      integer, intent(in) :: e
      character(len=*), intent(in) :: report
      integer :: i, j, k, ex, ey, gi, gj, gnx, gny, dseam, dsmin, dsmax, nb
      real(wp) :: x, y, dmax
      logical :: wseam, eseam, sseam, nseam

      ex = size(dec%f(e)%a, 1) - (dec%nxl + 2*dec%ng)
      ey = size(dec%f(e)%a, 2) - (dec%nyl + 2*dec%ng)
      gnx = size(ref%f(e)%a, 1) - 2*dec%ng - ex
      gny = size(ref%f(e)%a, 2) - 2*dec%ng - ey
      wseam = dec%io > 0
      sseam = dec%jo > 0
      eseam = dec%io + dec%nxl < gnx
      nseam = dec%jo + dec%nyl < gny
      dsmin = huge(1); dsmax = -1; dmax = 0.0_wp; nb = 0
      do k = 1, size(dec%f(e)%a, 3)
         do j = dec%ng + 1, dec%ng + dec%nyl + ey
            do i = dec%ng + 1, dec%ng + dec%nxl + ex
               x = dec%f(e)%a(i, j, k)
               y = ref%f(e)%a(i + dec%io, j + dec%jo, k)
               if (transfer(x, 0_int64) == transfer(y, 0_int64)) cycle
               nb = nb + 1
               gi = i - dec%ng
               gj = j - dec%ng
               dseam = huge(1)
               if (wseam) dseam = min(dseam, gi - 1)
               if (eseam) dseam = min(dseam, dec%nxl + ex - gi)
               if (sseam) dseam = min(dseam, gj - 1)
               if (nseam) dseam = min(dseam, dec%nyl + ey - gj)
               dsmin = min(dsmin, dseam)
               if (dseam < huge(1)) dsmax = max(dsmax, dseam)
               if (ieee_is_finite(x - y)) dmax = max(dmax, abs(x - y))
            end do
         end do
      end do
      write (*, '(a,i0,5a,i0,a,es10.3,a,i0,a,i0,a,i0)') "  [where] rank ", rank, " ", report, " ", &
         trim(dec%f(e)%tag), " count=", nb, " maxabs=", dmax, " dseam(min,max)=", dsmin, ",", dsmax, &
         " n_inner=", cur_n_inner
   end subroutine report_where

   subroutine compare_ghosts(dec, ref, nbad, report)
      !! Seam-ghost IMAGE check (wet/dry case only): every ghost cell of the
      !! listed fields whose global index lies inside the serial array must
      !! equal the serial value at that global index, bitwise.  `compare`
      !! looks at owned cells only; this is what notices a ghost band that
      !! a full-array kernel later reads stale.
      type(snap_t), intent(in) :: dec, ref
      integer, intent(out) :: nbad
      character(len=*), intent(in) :: report
      ! The layer velocities (`ml_u_face_x_layer`, `ml_v_face_y_layer`) are
      ! deliberately NOT in this list: their ghosts are refreshed at the next
      ! stage entry, and the last writer of a step (the vertical-diffusion
      ! momentum solve) is not followed by an exchange, so at snapshot time they
      ! are not images of the serial array.  Measured with this check enabled on
      ! the non-wet/dry `island_basin` case: 42 of 912 u-ghost cells differ at
      ! np 2, exactly as in the wet/dry cases.  Owned cells are compared by
      ! `compare`.
      character(len=20), parameter :: TAGS(5) = [character(len=20) :: "wd_wet_dyn", &
                                                                                     "wd_open_u", "wd_open_v", "bt_uhbt", "bt_vhbt"]
      integer :: e, it, i, j, k, ex, ey, nb, ig, jg, nown, itag, nmatch(size(TAGS))
      logical :: owned

      nbad = 0
      ! A TAGS entry that matches no snapshot field means a rename silently
      ! shrank this check: count it as a failure.
      do itag = 1, size(TAGS)
         nmatch(itag) = count([(trim(dec%f(e)%tag) == trim(TAGS(itag)), e=1, dec%n)])
         if (nmatch(itag) == 0) then
            write (*, '(a,i0,5a)') "  rank ", rank, " ", report, " GHOST CHECK: tag '", &
               trim(TAGS(itag)), "' matches no snapshot field"
            nbad = nbad + 1
         end if
      end do
      do e = 1, dec%n
         if (dec%f(e)%tag /= ref%f(e)%tag) cycle
         if (all(trim(dec%f(e)%tag) /= TAGS)) cycle
         it = e
         associate (a => dec%f(it)%a, b => ref%f(it)%a)
            ex = size(a, 1) - (dec%nxl + 2*dec%ng)
            ey = size(a, 2) - (dec%nyl + 2*dec%ng)
            nb = 0
            nown = 0
            do k = 1, size(a, 3)
               do j = 1, size(a, 2)
                  do i = 1, size(a, 1)
                     owned = i > dec%ng .and. i <= dec%ng + dec%nxl + ex .and. &
                             j > dec%ng .and. j <= dec%ng + dec%nyl + ey
                     if (owned) cycle
                     ig = i + dec%io
                     jg = j + dec%jo
                     if (ig < 1 .or. ig > size(b, 1) .or. jg < 1 .or. jg > size(b, 2)) cycle
                     nown = nown + 1
                     if (transfer(a(i, j, k), 0_int64) /= transfer(b(ig, jg, k), 0_int64)) nb = nb + 1
                  end do
               end do
            end do
         end associate
         if (nb > 0) write (*, '(a,i0,5a,i0,a,i0)') "  rank ", rank, " ", report, " GHOST ", &
            trim(dec%f(e)%tag), ": mismatches=", nb, " of ", nown
         nbad = nbad + nb
      end do
   end subroutine compare_ghosts

   pure function fw_mass_keys(label) result(keys)
      !! The `[ocean.forcing]` keys the fresh-water MASS cases add (empty elsewhere).
      character(len=*), intent(in) :: label
      character(len=:), allocatable :: keys
      character(len=*), parameter :: NL = new_line("a")
      keys = ""
      if (is_fw_mass_label(label)) keys = 'freshwater = "mass"'//NL
      if (label == "fw_mass_thin") keys = keys//"fw_evap_cfl_limit = "//FW_THIN_CFL//NL
   end function fw_mass_keys

   pure logical function is_fw_mass_label(label)
      !! The surface fresh-water MASS cases (`freshwater = 'mass'`).
      character(len=*), intent(in) :: label
      is_fw_mass_label = label == "bulk_flux_fw_mass" .or. label == "bulk_flux_fw_mass_fold" .or. &
                         label == "passive_fw" .or. label == "passive_fw_fold" .or. &
                         label == "fw_mass_deferred" .or. label == "fw_mass_deferred_nowin" .or. &
                         label == "fw_mass_thin" .or. label == "runoff_mass" .or. label == "runoff_mass_fold" .or. &
                         label == "runoff_river" .or. label == "runoff_river_fold"
   end function is_fw_mass_label

   pure logical function is_wetdry_case(label)
      !! The dynamic wet/dry cases (`wetdry_*`).
      character(len=*), intent(in) :: label
      is_wetdry_case = index(label, "wetdry_") == 1
   end function is_wetdry_case

   pure logical function is_ice_fold_case(label)
      !! The sea-ice-on-the-tripolar-cap cases (A7), the `icecav_*_fold` ones included.
      character(len=*), intent(in) :: label
      is_ice_fold_case = label == "sea_ice_fold" .or. label == "sea_ice_fold_nodyn" .or. &
                         label == "sea_ice_cdyn_fold" .or. label == "sea_ice_cdyn_edge" .or. &
                         label == BULK_CDYN//"_fold" .or. label == "bulk_flux_ice_fold" .or. &
                         index(label, "cice_ice_fold") == 1 .or. label == "cice_ice_bulk_fold" .or. &
                         label == "cice_ice_fw_mass_fold" .or. label == "cice_ice_fw_mass_bfold" .or. &
                         label == "cice_ice_bulk_cz_fold" .or. label == "cice_ice_bulk_cz_s_fold" .or. &
                         label == "cice_ice_fwm_rigid_fold" .or. &
                         (index(label, "icecav_") == 1 .and. index(label, "_fold") > 0)
   end function is_ice_fold_case

   subroutine check_ice_seam(ref, tag)
      !! On the SERIAL reference of an ice-on-fold case: (1) ice must have
      !! reached the seam (nonzero `ice_m_ice` in the last physical row, and
      !! under EVP nonzero `ice_v_ice` in the top rows), else bit-identity of
      !! the folds would be vacuous; (2) the `ice_v_ice` fold row must be
      !! exactly antisymmetric under the 180-degree cap rotation
      !! (`v(i) + v(2*ng + nx + 1 - i) == 0`, Murray 1996 bipolar fold).
      !! Bitwise equality with the reference then carries both properties to
      !! every rank layout.  Failures count into `n_fail`.
      type(snap_t), intent(in) :: ref
      character(len=*), intent(in) :: tag
      integer :: e, i, im, jf, nbad_anti
      real(wp) :: seam_mice, seam_v
      logical :: have_v

      seam_mice = 0.0_wp
      seam_v = 0.0_wp
      nbad_anti = 0
      have_v = .false.
      jf = ref%ng + ref%nyl + 1
      do e = 1, ref%n
         if (trim(ref%f(e)%tag) == "ice_m_ice" .or. trim(ref%f(e)%tag) == "ice_vicen") then
            seam_mice = maxval(abs(ref%f(e)%a(ref%ng + 1:ref%ng + ref%nxl, &
                                              ref%ng + ref%nyl, :)))
         else if (trim(ref%f(e)%tag) == "ice_v_ice") then
            have_v = .true.
            seam_v = maxval(abs(ref%f(e)%a(ref%ng + 1:ref%ng + ref%nxl, jf - 3:jf, 1)))
            do i = ref%ng + 1, ref%ng + ref%nxl
               im = 2*ref%ng + ref%nxl + 1 - i
               if (ref%f(e)%a(i, jf, 1) + ref%f(e)%a(im, jf, 1) /= 0.0_wp) nbad_anti = nbad_anti + 1
            end do
         end if
      end do
      if (.not. (seam_mice > 0.0_wp)) then
         write (*, '(3a,i0)') "FAIL ", tag, ": no ice reaches the fold seam, rank ", rank
         n_fail = n_fail + 1
      end if
      if (have_v .and. .not. (seam_v > 0.0_wp)) then
         write (*, '(3a,i0)') "FAIL ", tag, ": v_ice is zero at the fold seam, rank ", rank
         n_fail = n_fail + 1
      end if
      if (nbad_anti > 0) then
         write (*, '(3a,i0,a,i0)') "FAIL ", tag, ": v_ice fold row not antisymmetric, cells=", &
            nbad_anti, " rank ", rank
         n_fail = n_fail + 1
      end if
   end subroutine check_ice_seam

   subroutine check_cdyn_seams(ref, label, tag)
      !! Non-vacuity of the C-grid EVP decomposition cases, on the SERIAL reference: the ice
      !! velocity must be non-zero across EVERY rank seam of the 2- and 4-rank layouts (the u
      !! faces on each x seam, the v faces on each y seam; equal split, the first ranks one
      !! cell wider), else a stale ghost could hide.  `sea_ice_cdyn_edge` additionally needs a
      !! tile with no ice at all (rows 1..6 empty, the southern tile of a 1x4 split) and ice
      !! in the northern rows.
      type(snap_t), intent(in) :: ref
      character(len=*), intent(in) :: label, tag
      integer, parameter :: NSEAM_X = 4, NSEAM_Y = 4
      integer :: seam_x(NSEAM_X), seam_y(NSEAM_Y), k, e, nbad
      real(wp) :: umax, vmax, mice_south, mice_north

      ! first-face index of the east tile: 2 ranks 13 | 14 ; 4 ranks 7|8, 14|15, 20|21 (x);
      ! 9 | 10 ; 5|6, 10|11, 14|15 (y), as the global face index of the seam face.
      seam_x = [14, 8, 15, 21]
      seam_y = [10, 6, 11, 15]
      if (label == "sea_ice_cdyn_fold" .or. label == "sea_ice_cdyn_edge" .or. label == "cice_ice_fold" .or. label == "cice_ice_fold_led" .or. &
          label == "cice_ice_fold_frz" .or. &
          label == "cice_ice_bulk_fold" .or. label == "cice_ice_fw_mass_fold" .or. label == "cice_ice_fw_mass_bfold" .or. &
          label == "cice_ice_bulk_cz_fold" .or. label == "cice_ice_bulk_cz_s_fold" .or. &
          label == BULK_CDYN//"_fold" .or. label == "cice_ice_fwm_rigid_fold" .or. index(label, "cice_ice_fold_fast") == 1 .or. &
          index(label, "cice_ice_fold_obc") == 1) then
         ! the cap grid is 30 x 24
         seam_x = [16, 9, 17, 24]
         seam_y = [13, 7, 13, 19]
      end if
      nbad = 0
      mice_south = 0.0_wp
      mice_north = 0.0_wp
      do e = 1, ref%n
         if (trim(ref%f(e)%tag) == "ice_u_ice") then
            do k = 1, NSEAM_X
               if (label == "sea_ice_cdyn_edge") cycle
               umax = maxval(abs(ref%f(e)%a(ref%ng + seam_x(k), ref%ng + 1:ref%ng + ref%nyl, 1)))
               if (.not. (umax > 0.0_wp)) nbad = nbad + 1
            end do
         else if (trim(ref%f(e)%tag) == "ice_v_ice") then
            do k = 1, NSEAM_Y
               if (label == "sea_ice_cdyn_edge" .and. k /= 4) cycle
               vmax = maxval(abs(ref%f(e)%a(ref%ng + 1:ref%ng + ref%nxl, ref%ng + seam_y(k), 1)))
               if (.not. (vmax > 0.0_wp)) nbad = nbad + 1
            end do
         else if (trim(ref%f(e)%tag) == "ice_m_ice") then
            mice_south = maxval(abs(ref%f(e)%a(ref%ng + 1:ref%ng + ref%nxl, ref%ng + 1:ref%ng + 6, :)))
            mice_north = maxval(abs(ref%f(e)%a(ref%ng + 1:ref%ng + ref%nxl, ref%ng + ref%nyl, :)))
         end if
      end do
      if (nbad > 0) then
         write (*, '(3a,i0,a,i0)') "FAIL ", tag, ": ice velocity is zero on ", nbad, " seam line(s), rank ", rank
         n_fail = n_fail + 1
      end if
      if (label == "sea_ice_cdyn_edge") then
         if (mice_south /= 0.0_wp .or. .not. (mice_north > 0.0_wp)) then
            write (*, '(3a,2es10.2,a,i0)') "FAIL ", tag, ": expected an ice-free south tile and ice in the north: ", &
               mice_south, mice_north, " rank ", rank
            n_fail = n_fail + 1
         end if
      end if
   end subroutine check_cdyn_seams

   pure logical function carried_tendency(tag)
      !! The `pred_corr` carried viscous tendency (`hvisc_du_visc`, `hvisc_dv_visc`) is
      !! restart state but is not compared. On CPU it is not bitwise decomposition-
      !! invariant: nvfortran vectorises the hvisc kernels, and a face's FMA contraction
      !! depends on whether it lands in the vector body or the remainder, so this flux
      !! difference can differ at a seam. It can reach the prognostics under z* with
      !! `visc_rem`. CPU builds therefore compile with contraction off
      !! (`-Mnofma` / `-ffp-contract=off`, `cmake/compiler_flags.cmake`), which makes
      !! every compared prognostic bitwise. Whether the seam residual vanishes with
      !! contraction off is unverified. Restarts restore these arrays verbatim.
      character(len=*), intent(in) :: tag
      ! The `bth*` cases DO compare them: a wide-halo defect (the full-Flather
      ! edge reading a wall-ghost metric) showed up only there, in an owned
      ! boundary-face row, and the contract of those cases is every registry
      ! field of the owned window.
      carried_tendency = (trim(tag) == "hvisc_du_visc" .or. trim(tag) == "hvisc_dv_visc") &
                         .and. .not. where_report
   end function carried_tendency

   subroutine run_case(label, scheme)
      character(len=*), intent(in) :: label, scheme
      type(snap_t) :: ref, dec
      logical :: ok_ref, ok_dec
      integer :: px, nbad, nfin, glob(3), nbud, nghost_bad, nb_img, nb_obs, n_layouts_run
      logical :: case_wide
      character(len=96) :: tag
      character(len=8) :: wtag
      character(len=16) :: steps_env
      type(conservation_budget_t) :: buds(8)

      wtag = ""
      if (case_force >= 0) wtag = "+w"//itoa(case_force)
      n_steps_cur = N_STEPS
      where_report = is_bth_case(label)
      if (where_report .and. bth_steps_env > 0) n_steps_cur = bth_steps_env
      psurf_pattern = index(label, "bthx_psurfv") == 1
      n_ckpt_cur = N_CKPT
      if (label == "fw_mass_deferred") n_ckpt_cur = N_CKPT - 1
      call get_environment_variable("RDB_BITID_STEPS", steps_env)
      if (len_trim(steps_env) > 0) read (steps_env, *) n_steps_cur
      balance_ref = ""
      if (index(label, "balance_rest") == 1) balance_ref = "bottom_rest"
      if (index(label, "balance_keep") == 1) balance_ref = "keep_h"
      ! The emergent shoal needs twice the gate length: at 48 steps the
      ! stale seam-ghost mask is still latched to the owner's value, by 96 the
      ! front has moved a ghost cell of `wd_wet_dyn` (and `wd_open_*`) off it.
      if (is_wetdry_case(label) .and. len_trim(steps_env) == 0) n_steps_cur = 2*N_STEPS
      call set_wd_edges(label)
      if (len(label) > 3) then
         if (label(len(label) - 2:) == "_t0") n_steps_cur = 0
      end if
      bth_ref_leg = .true.
      call run_one(case_nml(label, scheme, 1, 1), 1, 0, ref, ok_ref)
      bth_ref_leg = .false.
      if (.not. ok_ref) then
         write (*, '(5a,i0)') "FAIL ", label, "/", scheme, ": serial reference failed on rank ", rank
         n_fail = n_fail + 1
         return
      end if

      if (is_ice_fold_case(label)) call check_ice_seam(ref, trim(label)//"/"//scheme)
      if (index(label, "sea_ice_cdyn") == 1 .or. index(label, BULK_CDYN) == 1 .or. (index(label, "cice_ice") == 1 .and. label /= "cice_ice_lat" .and. label /= "cice_ice_fold_edge")) &
         call check_cdyn_seams(ref, label, trim(label)//"/"//scheme)
      if (index(label, "cice_ice") == 1) call check_cice_nonvacuous(ref, label, trim(label)//"/"//scheme)
      if (is_wetdry_case(label)) then
         ! Non-vacuity: the front must cross every seam band in BOTH directions
         ! in the serial reference (the decomposed runs are then compared to it).
         if (any(ref%flips(1:6) == 0) .or. (wd_edge_e .and. any(ref%flips(7:10) == 0))) then
            write (*, '(3a,10(1x,i0))') "FAIL ", label, ": a seam / open-edge band never flips in the reference:", ref%flips
            n_fail = n_fail + 1
         else if (rank == 0) then
            write (*, '(3a,10(1x,i0))') "case ", label, ": reference seam-band flips (i w>d d>w, j w>d d>w, corner w>d d>w, "// &
               "edge w>d d>w, edge-x-seam w>d d>w):", ref%flips
         end if
      end if
      if (index(label, "icecav_") == 1) call check_icecav_nonvacuous(ref, label, trim(label)//"/"//scheme)
      if (index(label, "cavity_") == 1 .or. index(label, "icecav_") == 1) &
         call check_cavity_counters(ref, label, trim(label)//"/"//scheme)
      if (is_fw_mass_label(label)) call check_fw_mass_nonvacuous(ref, label, trim(label)//"/"//scheme)
      if (index(label, "passive_fw") == 1) call check_passive_nonvacuous(ref, trim(label)//"/"//scheme)

      nbud = 0
      n_layouts_run = 0
      case_wide = .false.
      do px = nprocs, 1, -1
         if (mod(nprocs, px) /= 0) cycle
         write (tag, '(5a,i0,a,i0)') label, trim(wtag), "/", scheme, " ", px, "x", nprocs/px
         if (is_bth_case(label) .and. nprocs > 1) then
            ! The wide band (nghost + W) must fit the smallest tile.
            if (3 + bth_width_eff(label) + bth_fold_extra(label) > &
                min(BTH_NX/px, BTH_NY/(nprocs/px))) then
               if (rank == 0) write (*, '(3a,i0,a)') "SKIP ", trim(tag), &
                  ": bt_halo does not fit the smallest tile (nghost + W [+ 1 under the fold] = ", &
                  3 + bth_width_eff(label) + bth_fold_extra(label), ")"
               cycle
            end if
         end if
         if (forced_width() > 0 .and. .not. is_bth_case(label) .and. nprocs > 1) then
            if (3 + forced_width() - mod(forced_width(), 2) + merge(1, 0, index(label, "tripolar") > 0 .or. &
                                                                    index(label, "fold") > 0) > &
                min(case_nx(label)/px, case_ny(label)/(nprocs/px))) then
               if (rank == 0) write (*, '(3a)') "SKIP ", trim(tag), ": forced bt_halo does not fit the smallest tile"
               cycle
            end if
         end if
         n_layouts_run = n_layouts_run + 1
         call run_one(case_nml(label, scheme, px, nprocs/px), nprocs, rank, dec, ok_dec)
         if (.not. ok_dec) then
            write (*, '(3a,i0)') "FAIL ", trim(tag), ": decomposed run failed on rank ", rank
            glob = [1, 0, 1]
         else
            call compare(dec, ref, nbad, nfin, trim(tag))
            if (is_bth_case(label)) call check_bth_counters(dec, label, tag, nbad, px)
            if (.not. is_bth_case(label)) call check_auto_resolution(dec, label, tag, nbad, px, case_wide)
            if (is_wetdry_case(label)) then
               call compare_ghosts(dec, ref, nghost_bad, trim(tag))
               nbad = nbad + nghost_bad
            end if
            if (index(label, "cavity_") == 1 .or. index(label, "cice_ice") == 1 .or. index(label, "icecav_") == 1) then
               call check_ghost_images(dec, ref, nb_img, trim(tag))
               nbad = nbad + nb_img
            end if
            if (is_led_label(label)) then
               ! the ledger is an observer: the same run with it OFF is bitwise the ledger-on run in every field
               call check_ledger_observer(case_nml(label, scheme, px, nprocs/px), dec, trim(tag), nb_obs)
               nbad = nbad + nb_obs
            end if
            ! Windowed-drain cases: the sub-cycle must run >1 pass (else the
            ! pass-count reduction is never exercised) and every layout must
            ! have used the same count as the serial reference.
            ! (`cavity_combo` waives ONLY the ">1 pass" requirement: its quiescent
            ! flow needs a single pass per window.  It must still have run the
            ! drain at all (ref >= 1) with the same count on every layout; the
            ! windowed accumulation is compared bitwise.)
            if (index(case_nml(label, scheme, 1, 1), "dt_tracer_advect_ratio") > 0) then
               if (ref%drain_iter < merge(1, 2, label == "cavity_combo" .or. label == "fw_mass_deferred") .or. &
                   dec%drain_iter /= ref%drain_iter) then
                  write (*, '(3a,i0,a,i0)') "FAIL ", trim(tag), ": drain passes ref=", &
                     ref%drain_iter, " dec=", dec%drain_iter
                  nbad = nbad + 1
               else if (rank == 0) then
                  write (*, '(3a,i0,a)') "case ", trim(tag), ": drain max_iter=", ref%drain_iter, " (ok)"
               end if
            end if
            ! A7: the fold-exchange reserve must cover every ice group.
            ! The wide-band fold groups of the `bth*_trip*` cases too (the
            ! wide context's reserve is `2*(nghost + W + 1)` slabs).
            if (is_ice_fold_case(label) .or. index(label, "drain_ratio_fold") == 1 .or. &
                (index(label, "cavity_") == 1 .and. index(label, "_fold") > 0) .or. &
          label == "wl_transport_fold" .or. label == "wl_sources_fold" .or. label == "wl_full_fold" .or. label == "wl_ice_fw" .or. &
                (is_bth_case(label) .and. index(label, "_trip") > 0)) &
               nbad = nbad + dec%ngrow
            glob = [nbad, nfin, 0]
#ifndef RDB_NO_NETCDF
            ! Cavity: melt + top drag with the checkpoint mid thermo window (`cavity_sigma_ratio2`),
            ! real-mass meltwater, and one case each of the file draft, the fold and the bulk forcing.
            if ((label == "sea_ice" .or. label == "sea_ice_transport" .or. index(label, "sea_ice_cdyn") == 1 .or. &
                 label == "bulk_flux_ice" .or. label == "bulk_flux_ice_fw" .or. label == "dtbt_reset" .or. &
                 index(label, BULK_CDYN) == 1 .or. &
                 index(label, "cice_ice") == 1 .or. index(label, "icecav_") == 1 .or. &
                 label == "cavity_sigma_ratio2" .or. label == "cavity_mass" .or. &
                 label == "cavity_mass_comp" .or. label == "cavity_mass_ctsa" .or. &
                 label == "cavity_file" .or. label == "cavity_zfixed_fold" .or. &
                 label == "cavity_mass_fold" .or. label == "cavity_bulk" .or. &
                 is_wetdry_case(label) .or. is_ice_fold_case(label) .or. &
                 label == "bthx_tripsea_w4" .or. label == "wl_gasex" .or. label == "wl_loads" .or. &
                 label == "wl_loads_instage" .or. label == "wl_dust" .or. &
                 index(label, "wl_full") == 1 .or. index(label, "wl_ice") == 1 .or. &
                 ! AUTO-resolved cases: the checkpoint is written and resumed with the
                 ! wide march (both legs AUTO), plain walls / spherical / the fold.
                 (label == "island_basin" .or. label == "spherical" .or. label == "tripolar") .or. &
                 is_fw_mass_label(label)) .and. &
          (nprocs/px == 1 .or. px == nprocs/px .or. ((index(label, "cice_ice") == 1 .or. index(label, "icecav_") == 1 .or. label == "wl_ice_fw") .and. px == 1) .or. &
                 label == "wl_full_fold" .or. &
                 (is_fw_mass_label(label) .and. (label == "bulk_flux_fw_mass_fold" .or. label == "runoff_mass_fold" .or. &
                                                 label == "runoff_river_fold"))) .and. &
                (nprocs > 1 .or. label == "cavity_sigma_ratio2" .or. label == "cavity_mass" .or. &
                 label == "cavity_mass_comp" .or. label == "cavity_mass_ctsa" .or. &
                 is_fw_mass_label(label))) then
               ! 4x1 and 2x2 at np = 4 (and 2x1 at np = 2).
               call check_resume_leg(case_nml(label, scheme, px, nprocs/px), dec, &
                                     trim(tag))
               ! A restart is independent of the march-in the previous leg used:
               ! written per-substep (bt_halo = 0) and resumed AUTO (wide), and
               ! the other way round, owned cells against the one-rank reference.
               if (case_force > 0) then
                  ! Sea ice with a pinned width: a restart written per-substep resumes wide
                  ! and the other way round (the two marches leave different ghosts, which
                  ! the ice state must not depend on), owned cells against the one-rank run.
                  call check_resume_leg(case_nml(label, scheme, px, nprocs/px), dec, &
                                        trim(tag)//" [0 -> wide]", ref, bth1=0, bth2=case_force)
                  call check_resume_leg(case_nml(label, scheme, px, nprocs/px), dec, &
                                        trim(tag)//" [wide -> 0]", ref, bth1=case_force, bth2=0)
               end if
               if (label == "island_basin" .or. label == "tripolar") then
                  call check_resume_leg(case_nml(label, scheme, px, nprocs/px), dec, &
                                        trim(tag)//" [0 -> auto]", ref, bth1=0, bth2=BT_HALO_AUTO_SENTINEL)
                  call check_resume_leg(case_nml(label, scheme, px, nprocs/px), dec, &
                                        trim(tag)//" [auto -> 0]", ref, bth1=BT_HALO_AUTO_SENTINEL, bth2=0)
               end if
            end if
#endif
            if (nbud < size(buds)) then
               nbud = nbud + 1
               buds(nbud) = dec%bud
            end if
         end if
         call allreduce(comm, glob, op=MPI_SUM)
         if (rank == 0) then
            if (glob(1) == 0 .and. glob(3) == 0 .and. glob(2) == 0) then
               write (*, '(3a,i0,a)') "case ", trim(tag), ": IDENTICAL (", ref%n, " fields)"
            else
               write (*, '(3a,i0,a,i0,a,i0)') "FAIL ", trim(tag), ": mismatches=", glob(1), &
                  " nonfinite_ref=", glob(2), " run_failures=", glob(3)
            end if
         end if
         if (sum(glob) > 0) n_fail = n_fail + 1
      end do
      if (nprocs >= 2 .and. trim(scheme) == trim(SCHEMES(1)) .and. (label == "cice_ice" .or. label == "cice_ice_fold" .or. label == "cice_ice_fast")) &
         call cice_negative_controls(ref, label, scheme)
      if (nprocs >= 2 .and. trim(scheme) == trim(SCHEMES(1)) .and. label == "cice_ice_led") &
         call cice_ledger_negative_control(ref, label, scheme)
      ! The real regression gate: the single-rank reference's budget
      ! against every decomposed factorization, bit-for-bit, at whatever
      ! `nprocs` this launch is (1, 2, or 4 under ctest) -- see the
      ! subroutine's own docstring.
      ! A `bth*` case whose every layout was skipped by the tile-fit rule proved
      ! nothing: that is a failure, not a pass.
      if (.not. is_bth_case(label) .and. nprocs > 1 .and. forced_width() < 0) then
         n_auto_cases = n_auto_cases + 1
         if (case_wide) n_auto_wide_cases = n_auto_wide_cases + 1
      end if
      if (is_bth_case(label) .and. n_layouts_run == 0) then
         if (rank == 0) write (*, '(6a)') "FAIL ", label, "/", scheme, &
            ": every layout was skipped by the tile-fit rule at np = ", itoa(nprocs), &
            " (nothing was compared)"
         n_fail = n_fail + 1
      end if
      call check_periodic_sponge_serial_out(label, scheme, ref%bud, buds(1:nbud))
      ! Every collected `dec%bud` above has `csize == nprocs` (always true
      ! for the decomposed loop), so its collective was safe regardless of
      ! `nprocs`; comparing them to each other is meaningful once nprocs > 1
      ! (>= 2 distinct factorizations).
      if (nbud >= 2) call compare_budget(buds(1:nbud), label, scheme)
   end subroutine run_case

   pure logical function has_eta_forcing(label)
      !! A `bthx_*` case with a body tide or surface-pressure load (the wide
      !! `eta_forcing` is exchanged once per solve).
      character(len=*), intent(in) :: label
      has_eta_forcing = index(label, "bthx_tides") == 1 .or. index(label, "bthx_psurf") == 1 .or. &
                        index(label, "bthx_trip_tides") == 1 .or. index(label, "bthx_sal") == 1
   end function has_eta_forcing

   pure logical function refreshes_widths(label)
      !! A `bthx_*` case whose BT widths are recomputed per outer step (porous
      !! barriers, closed faces): re-copied and re-exchanged every solve.
      character(len=*), intent(in) :: label
      refreshes_widths = index(label, "bthx_porous") == 1 .or. index(label, "bthx_zfixed") == 1 .or. &
                         index(label, "bthx_trip_porous") == 1 .or. index(label, "bthx_trip_zfixed") == 1
   end function refreshes_widths

   pure logical function auto_must_stay_zero(label)
      !! Cases whose configuration `bt_halo_auto_exclusion` must keep at AUTO = 0
      !! (no passing `bth*` case proves them): the feature is on, so a wide
      !! halo here means the exclusion leaked.
      character(len=*), intent(in) :: label
      auto_must_stay_zero = index(label, "wetdry_") == 1 .or. &
                            index(label, "cavity_") == 1 .or. index(label, "dtbt_reset") == 1 .or. &
                            label == "chapman_obc" .or. index(label, "obc_data") == 1 .or. &
                            label == "obc_sponge_east" .or. label == "obc_radiation_sponge" .or. &
                            label == "periodic_sponge"
   end function auto_must_stay_zero

   pure logical function auto_must_be_wide(label)
      !! The plain wall / periodic / spherical / tripolar / island cases that
      !! MUST resolve to a wide halo wherever the tile fits (nghost + 2 [+ 1
      !! under the fold]); the AUTO gate is vacuous without them.
      character(len=*), intent(in) :: label
      auto_must_be_wide = label == "island_basin" .or. label == "spherical" .or. label == "tripolar" .or. &
          label == "periodic_channel_zstar" .or. label == "closures" .or. label == "closures_lb" .or. label == "closures_win" .or. &
                          label == "eulz_periodic"
   end function auto_must_be_wide

   subroutine check_auto_resolution(dec, label, tag, nbad, px, case_wide)
      !! A case that leaves `bt_halo` unset runs AUTO on every decomposed leg.
      !! Reports the resolved width, tallies it, and asserts (i) the packed
      !! exchange counter agrees with the resolved width (the wide march ran iff
      !! `bt_halo > 0`), (ii) an excluded configuration resolved to 0, (iii) the
      !! plain must-be-wide cases resolved wide wherever the smallest tile holds
      !! `nghost + 2` (`+ 1` under the fold).  One rank is always 0.
      type(snap_t), intent(in) :: dec
      character(len=*), intent(in) :: label, tag
      integer, intent(inout) :: nbad
      integer, intent(in) :: px
      logical, intent(inout) :: case_wide
      integer :: tile, need, bad
      logical :: fits

      if (nprocs == 1) return
      if (forced_width() >= 0) then
         ! Forced width (RDB_BITID_BT_HALO or a `+w<W>` case): not AUTO.  Assert the march that ran is
         ! the forced one, so the leg cannot pass vacuously: at width 0 the per-substep
         ! exchanges (grouped / mid-substep u) must have fired (the packed count says
         ! nothing here: the narrow path packs its exchanges too); at width > 0 the
         ! packed ones.
         bad = 0
         if (dec%bt_halo /= forced_width()) bad = bad + 1
         if (n_steps_cur > 0) then
            if (forced_width() == 0) then
               if (dec%cnt_bt_group + dec%cnt_bt_u <= 0_int64) bad = bad + 1
            else
               if (dec%cnt_pk <= 0_int64) bad = bad + 1
            end if
         end if
         n_forced_runs = n_forced_runs + 1
         if (bad > 0) then
            write (*, '(3a,i0,a,i0,a,i0,a,i0)') "FAIL ", trim(tag), ": forced bt_halo resolved to ", dec%bt_halo, &
               " pk=", dec%cnt_pk, " bt_group=", dec%cnt_bt_group, " bt_u=", dec%cnt_bt_u
            nbad = nbad + bad
         else
            if (n_steps_cur > 0) n_forced_ok = n_forced_ok + 1
            if (rank == 0) write (*, '(3a,i0,a,i0,a,i0,a,i0)') "case ", trim(tag), ": forced bt_halo = ", dec%bt_halo, &
               " (pk=", dec%cnt_pk, " bt_group=", dec%cnt_bt_group, " bt_u=", dec%cnt_bt_u
         end if
         return
      end if
      n_auto_runs = n_auto_runs + 1
      if (dec%bt_halo > 0) then
         n_auto_wide = n_auto_wide + 1
         case_wide = .true.
      end if
      bad = 0
      ! (a zero-step `_t0` case never marches: no packed exchange to count)
      ! With the packed per-substep exchange the `bt_halo = 0` path packs too,
      ! so the count only says a marching run exchanged at all.
      if (n_steps_cur > 0) then
         if (dec%bt_halo > 0 .and. dec%cnt_pk <= 0_int64) bad = bad + 1
      end if
      if (auto_must_stay_zero(label) .and. dec%bt_halo /= 0) bad = bad + 1
      tile = min(NX_G/px, NY_G/(nprocs/px))
      need = 3 + 2 + merge(1, 0, index(label, "tripolar") > 0)
      fits = tile >= need
      ! (the in-halo legs, RDB_BITID_INHALO = 1 / 2, switch inhalo_march on: an AUTO exclusion)
      if (auto_must_be_wide(label) .and. fits .and. dec%bt_halo == 0 .and. &
          inhalo_mode /= 1 .and. inhalo_mode /= 2) bad = bad + 1
      if (bad > 0) then
         write (*, '(3a,i0,a,i0,a,l1,a)') "FAIL ", trim(tag), ": AUTO bt_halo resolved to ", dec%bt_halo, &
            " pk=", dec%cnt_pk, " (wide expected: ", auto_must_be_wide(label) .and. fits, ")"
         nbad = nbad + bad
      else if (rank == 0) then
         write (*, '(3a,i0,a,i0,a)') "case ", trim(tag), ": AUTO bt_halo = ", dec%bt_halo, " (pk=", dec%cnt_pk, ")"
      end if
   end subroutine check_auto_resolution

   subroutine check_bth_counters(dec, label, tag, nbad, px)
      !! Non-vacuity AND message-count check of a `bth_*` case.  Per BT solve
      !! the wide march does exactly `2 + floor((n_inner - 1)/cadence)` packed
      !! exchanges (1 entry + the in-loop ones + 1 exit), `cadence` =
      !! `bt_wide_cycle_len(nghost + W)` (stretched by the thousands digit of
      !! `RDB_BT_INHALO_POISON` in the cadence-limit legs); two solves per outer
      !! step.  It must never use the grouped `bt_group` exchange nor the
      !! mid-substep u exchange of the `bt_halo = 0` loop, and the static
      !! `H_ref` is exchanged once (centre_2d == 1).  At least four in-loop
      !! cycles per solve (three in the cadence-limit legs, where the cadence is
      !! stretched), so a stale front would have time to reach the owned cells.
      type(snap_t), intent(in) :: dec
      character(len=*), intent(in) :: label, tag
      integer, intent(inout) :: nbad
      integer, intent(in) :: px
         !! East-west process count of this layout.
      integer :: w, cycles, cad, solves, ninn
      logical :: fold_expected
      integer(int64) :: expect, exp_c2d, exp_fx, exp_fw

      w = bth_width(label)
      cad = bt_wide_cycle_len(3 + bth_width_eff(label)) + bth_poison_env/1000
      ninn = BTH_NINNER
      if (index(label, "bthx_dtbtinit") == 1) ninn = cur_n_inner
      cycles = (ninn - 1)/cad
      solves = 2*n_steps_cur
      expect = int(solves, int64)*int(2 + cycles, int64)
      ! Centre-2D exchanges: `H_ref` once, plus the wide `eta_forcing` once per
      ! solve when a body tide / surface pressure is on.  Face-2D exchanges: the
      ! two per-solve BT widths (one x-face, one y-face) when porous barriers or
      ! closed faces refresh them; nothing else leaves the packed set.
      exp_c2d = 1_int64
      if (has_eta_forcing(label)) exp_c2d = exp_c2d + int(solves, int64)
      ! The psurf load also refreshes its own seam copy once per outer step
      ! (not wide-march traffic; the same on the `bt_halo = 0` path).
      if (index(label, "bthx_psurf") == 1) exp_c2d = exp_c2d + int(n_steps_cur, int64)
      exp_fx = 0_int64
      if (refreshes_widths(label)) exp_fx = int(solves, int64)
      ! Fold traffic (the tripolar `bth*` cases).  The owner-routed fold is NOT
      ! a halo exchange and is not in the `oh_*` counters; it has its own counter.
      ! Well-defined: on a rank that folds through the wide plan (north rank row,
      ! `px > 1`) exactly two groups per substep (eta + ubt, then vbt with the
      ! fold-line projection), `BTH_NINNER` substeps per solve, two solves per
      ! outer step, at ANY exchange cadence (the fold never rides the cadence);
      ! on every other rank none.  The Isend/Irecv count inside a group depends
      ! on the plan's peer list and is not asserted.
      exp_fw = 0_int64
      ! Independent of the code under test: the wide fold is distributed iff the
      ! fold is on and the row is split east-west, and only the rank whose tile
      ! reaches the global north edge folds.
      fold_expected = index(label, "_trip") > 0 .and. px > 1 .and. dec%jo + dec%nyl == BTH_NY
      if (dec%fold_wide_active .neqv. fold_expected) then
         write (*, '(3a,i0,a,l1,a,l1)') "FAIL ", trim(tag), ": wide fold plan on rank ", rank, &
            " active=", dec%fold_wide_active, " expected=", fold_expected
         nbad = nbad + 1
      end if
      if (dec%fold_wide_active) exp_fw = int(solves, int64)*2_int64*int(ninn, int64)
      if (dec%cnt_fold_wide /= exp_fw) then
         write (*, '(3a,i0,a,i0,a,i0)') "FAIL ", trim(tag), &
            ": wide fold groups on rank ", rank, " = ", dec%cnt_fold_wide, " expected=", exp_fw
         nbad = nbad + 1
      end if
      if (cycles < merge(3, 4, bth_poison_env >= 1000) .or. dec%cnt_bt_u /= 0_int64 .or. dec%cnt_bt_group /= 0_int64 .or. &
          dec%cnt_pk /= expect .or. dec%cnt_c2d /= exp_c2d .or. dec%cnt_fx2 /= exp_fx .or. &
          dec%cnt_fy2 /= exp_fx) then
         if (rank == 0) write (*, '(3a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') "FAIL ", trim(tag), &
            ": wide march not exercised: cycles/solve=", cycles, " pk=", dec%cnt_pk, &
            " expected=", expect, " bt_group=", dec%cnt_bt_group, " bt_u=", dec%cnt_bt_u, &
            " c2d=", dec%cnt_c2d, " expected=", exp_c2d, " fx2=", dec%cnt_fx2, " fy2=", dec%cnt_fy2, &
            " expected=", exp_fx
         nbad = nbad + 1
      else if (rank == 0) then
         write (*, '(3a,i0,a,i0,a,i0)') "case ", trim(tag), ": wide march ok, in-loop cycles/solve=", &
            cycles, " pk=", dec%cnt_pk, " bt_u=", dec%cnt_bt_u
      end if
   end subroutine check_bth_counters

   subroutine check_ghost_images(dec, ref, nbad, tag)
      !! Seam-ghost image check for the `img:` face twins: EVERY element of the
      !! tile's local array (ghost ring and the outermost face included) whose
      !! global index lies inside the serial reference must equal the reference
      !! there, bitwise.  Indices outside the reference (beyond a physical edge)
      !! have no image and are skipped.
      type(snap_t), intent(in) :: dec, ref
      integer, intent(out) :: nbad
      character(len=*), intent(in) :: tag
      integer :: e, i, j, gi, gj, nb, nchecked
      character(len=160) :: first

      nbad = 0
      nchecked = 0
      do e = 1, dec%n
         if (dec%f(e)%tag(1:4) /= "img:") cycle
         nb = 0
         first = ""
         do j = 1, size(dec%f(e)%a, 2)
            do i = 1, size(dec%f(e)%a, 1)
               gi = i + dec%io
               gj = j + dec%jo
               if (gi < 1 .or. gj < 1 .or. gi > size(ref%f(e)%a, 1) .or. &
                   gj > size(ref%f(e)%a, 2)) cycle
               nchecked = nchecked + 1
               if (transfer(dec%f(e)%a(i, j, 1), 0_int64) /= &
                   transfer(ref%f(e)%a(gi, gj, 1), 0_int64)) then
                  if (nb == 0) write (first, '(a,2(i0,1x),a,es12.4,a,es12.4)') &
                     "first at local (i,j)=", i, j, ": ", dec%f(e)%a(i, j, 1), " vs ", &
                     ref%f(e)%a(gi, gj, 1)
                  nb = nb + 1
               end if
            end do
         end do
         if (nb > 0) write (*, '(a,i0,5a,i0,2a)') "  rank ", rank, " ", tag, " ghost image ", &
            trim(dec%f(e)%tag), ": mismatches=", nb, "  ", trim(first)
         nbad = nbad + nb
      end do
      if (nchecked == 0) then
         write (*, '(3a,i0)') "FAIL ", tag, ": ghost-image check compared nothing on rank ", rank
         nbad = nbad + 1
      end if
   end subroutine check_ghost_images

   subroutine track_mass_range(snap, vol, dw, n)
      !! Record the range of the per-step melt volume and compensating
      !! withdrawal (non-vacuity of the `freshwater='mass'` cases).
      type(snap_t), intent(inout) :: snap
      real(wp), intent(in) :: vol, dw
      integer, intent(in) :: n
      if (n == 1) then
         snap%mvol_max = vol
         snap%mvol_min = vol
         snap%dw_max = dw
         snap%dw_min = dw
      else
         if (vol /= snap%mvol_max .or. vol /= snap%mvol_min) snap%mvol_nvar = snap%mvol_nvar + 1
         if (dw /= snap%dw_max .or. dw /= snap%dw_min) snap%dw_nvar = snap%dw_nvar + 1
         snap%mvol_max = max(snap%mvol_max, vol)
         snap%mvol_min = min(snap%mvol_min, vol)
         snap%dw_max = max(snap%dw_max, dw)
         snap%dw_min = min(snap%dw_min, dw)
      end if
   end subroutine track_mass_range

   subroutine check_fw_mass_nonvacuous(ref, label, tag)
      !! Non-vacuity of a `freshwater='mass'` case on the serial reference: the flux snapshot is
      !! non-zero, the column mass actually changed, the tracked source is non-zero, and (the thin
      !! case) the evaporative pass-down fired.  A case where nothing moved would pass bitwise
      !! trivially.
      type(snap_t), intent(in) :: ref
      character(len=*), intent(in) :: label, tag

      if (rank == 0) write (*, '(3a,3(1x,es12.4),1x,i0)') "case ", tag, &
         ": fw mass (|fw_net|max, h0, h1, pass-down columns) =", ref%fw_net_absmax, ref%fw_h_total0, &
         ref%fw_h_total1, ref%fw_pd_total
      if (.not. (ref%fw_net_absmax > 0.0_wp)) then
         write (*, '(3a)') "FAIL ", tag, ": fw_net is zero (vacuous mass case)"
         n_fail = n_fail + 1
      end if
      if (.not. (abs(ref%fw_h_total1 - ref%fw_h_total0) > 1.0e-9_wp*abs(ref%fw_h_total0))) then
         write (*, '(3a)') "FAIL ", tag, ": the column mass did not change (vacuous mass case)"
         n_fail = n_fail + 1
      end if
      if (.not. (ref%bud%mass_src /= 0.0_wp)) then
         write (*, '(3a)') "FAIL ", tag, ": the console mass source is zero (vacuous mass case)"
         n_fail = n_fail + 1
      end if
      if (label == "fw_mass_thin" .and. ref%fw_pd_total <= 0_int64) then
         write (*, '(3a)') "FAIL ", tag, ": the evaporative pass-down never fired (vacuous thin case)"
         n_fail = n_fail + 1
      end if
      if (label /= "fw_mass_thin" .and. rank == 0) &
         write (*, '(3a,i0)') "case ", tag, ": pass-down columns (informational) = ", ref%fw_pd_total
   end subroutine check_fw_mass_nonvacuous

   subroutine check_passive_nonvacuous(ref, tag)
      !! The last registry tracer (the dye, 1 at the start) must have left its uniform value on the serial
      !! reference: a uniform tracer would pass bitwise trivially.
      type(snap_t), intent(in) :: ref
      character(len=*), intent(in) :: tag
      real(wp) :: spread
      integer :: e, last

      last = 0
      do e = 1, ref%n
         if (index(ref%f(e)%tag, "tracer_c_") == 1) last = e
      end do
      spread = 0.0_wp
      if (last > 0) then
         associate (c => ref%f(last)%a(ref%ng + 1:ref%ng + ref%nxl, ref%ng + 1:ref%ng + ref%nyl, :))
            spread = maxval(c) - minval(c, mask=c > 0.0_wp)
         end associate
      end if
      if (rank == 0) write (*, '(3a,es12.4)') "case ", tag, ": spread of the dye =", spread
      if (.not. (spread > 1.0e-9_wp)) then
         write (*, '(3a)') "FAIL ", tag, ": the dye stayed uniform (vacuous passive-tracer case)"
         n_fail = n_fail + 1
      end if
   end subroutine check_passive_nonvacuous

   pure function snap_field_index(ref, tag) result(k)
      !! Index of the snapshot field named `tag` (0 if absent).
      type(snap_t), intent(in) :: ref
      character(len=*), intent(in) :: tag
      integer :: k, e
      k = 0
      do e = 1, ref%n
         if (trim(ref%f(e)%tag) == tag) then
            k = e
            return
         end if
      end do
   end function snap_field_index

   subroutine check_icecav_nonvacuous(ref, label, tag)
      !! Non-vacuity of the sea-ice-beside-a-cavity cases, on the serial reference.  The initial condition is a
      !! uniform 0.9 on every uncovered wet cell, so open ice at the front proves nothing: what the IC cannot
      !! produce is (1) an ice velocity in the two bands next to the shelf's x-face and y-face fronts (each 3 cells
      !! wide, along the shelf) and (2) ice piled against the front: the area (CICE) or mass (SIS2) summed over
      !! the categories VARIES across the band.  The measured values go to the log.  The fold cases have their
      !! own check (`check_icecav_fold_nonvacuous`).
      type(snap_t), intent(in) :: ref
      character(len=*), intent(in) :: label, tag
      real(wp), parameter :: UMIN = 1.0e-6_wp
         !! Smallest ice speed that counts as moving [m s-1].
      real(wp), parameter :: AREA_SPREAD_MIN = 1.0e-3_wp
         !! Smallest spread of the category-summed ice area across the front bands [1] (CICE).
      real(wp), parameter :: MASS_SPREAD_MIN = 1.0_wp
         !! Smallest spread of the category-summed ice mass across the front bands [kg m-2] (SIS2).
      integer, parameter :: BAND = 3
         !! Width of the front bands [cells].
      integer :: ku, kv, kc, ng, ish, jsh, i, j, nb, n_north, n_east
      real(wp) :: umax, c, cmin, cmax, spread_min
      logical :: cice, seam

      if (index(label, "_fold") > 0) then
         call check_icecav_fold_nonvacuous(ref, label, tag)
         return
      end if
      seam = index(label, "_seam") > 0
      cice = index(label, "icecav_cice") == 1
      ish = merge(SHELF_NX_SEAM, SHELF_NX, seam)
      jsh = merge(SHELF_NY_SEAM, SHELF_NY, seam)
      ng = ref%ng
      ku = snap_field_index(ref, "ice_u_ice")
      kv = snap_field_index(ref, "ice_v_ice")
      kc = snap_field_index(ref, str_merge("ice_aicen", "ice_m_ice", cice))
      if (kc == 0) then
         write (*, '(3a,i0)') "FAIL ", tag, ": no ice state in the snapshot, rank ", rank
         n_fail = n_fail + 1
         return
      end if
      umax = 0.0_wp
      cmin = huge(1.0_wp)
      cmax = -huge(1.0_wp)
      ! the x-front band (east of the shelf, along its rows) and the y-front band (north of it, along its columns)
      do j = 1, jsh + BAND
         do i = 1, ish + BAND
            if (i <= ish .and. j <= jsh) cycle
            if (i > ish .and. j > jsh) cycle
            c = sum(ref%f(kc)%a(ng + i, ng + j, :))
            cmin = min(cmin, c)
            cmax = max(cmax, c)
            if (ku > 0) umax = max(umax, abs(ref%f(ku)%a(ng + i, ng + j, 1)))
            if (kv > 0) umax = max(umax, abs(ref%f(kv)%a(ng + i, ng + j, 1)))
         end do
      end do
      ! where the ice is: north of the shelf, east of it
      n_north = 0
      n_east = 0
      do j = 1, ref%nyl
         do i = 1, ref%nxl
            if (.not. (sum(ref%f(kc)%a(ng + i, ng + j, :)) > 0.0_wp)) cycle
            if (i <= ish .and. j > jsh) n_north = n_north + 1
            if (i > ish) n_east = n_east + 1
         end do
      end do
      spread_min = merge(AREA_SPREAD_MIN, MASS_SPREAD_MIN, cice)
      nb = 0
      if (.not. (umax > UMIN)) nb = nb + 1
      if (.not. (cmax - cmin > spread_min)) nb = nb + 1
      if (.not. (ref%ice_tot(2) > 0.0_wp .and. ref%ice_tot(3) > 0.0_wp)) nb = nb + 1
      if (rank == 0) then
         write (*, '(3a,3(1x,es11.3),a,es11.3)') "case ", tag, ": front bands: max |ice velocity|, "// &
            str_merge("area", "mass", cice)//" min and max =", umax, cmin, cmax, "; ridging activity", ref%ridge_act
         write (*, '(3a,2(1x,i0))') "case ", tag, ": cells holding ice north of the shelf, east of it =", n_north, n_east
      end if
      if (nb > 0) then
         write (*, '(3a,3es12.4,a,i0)') "FAIL ", tag, ": the ice does not move or pile up at the fronts (max |u|, spread, "// &
            "ice total):", umax, cmax - cmin, ref%ice_tot(2), " rank ", rank
         n_fail = n_fail + 1
      end if
   end subroutine check_icecav_nonvacuous

   subroutine check_icecav_fold_nonvacuous(ref, label, tag)
      !! The fold cases of `icecav_*`: the shelf reaches the fold row over columns 1..10 only (`DRAFT_ICECAV_FOLD_FILE`),
      !! so the columns that mirror them (`ni + 1 - i`, on another rank at `px > 1`) are open water.  What reads the
      !! FOLDED cover is an open, ice-holding cell (i, nj) of the fold row whose mirror (ni + 1 - i, nj) is covered: its
      !! north ghost is the mirror's cover.  Such cells (columns 21..30) must exist, else a deleted fold of the cover
      !! could not change the answer.  The cover is the static `cover_frac`.
      type(snap_t), intent(in) :: ref
      character(len=*), intent(in) :: label, tag
      integer :: kc, kf, i, ng, nj, ni, n_mirror
      logical :: cice

      cice = index(label, "icecav_cice") == 1
      ng = ref%ng
      ni = ref%nxl
      nj = ref%nyl
      kf = snap_field_index(ref, "img:cover_frac")
      kc = snap_field_index(ref, str_merge("ice_aicen", "ice_m_ice", cice))
      if (kf == 0 .or. kc == 0) then
         write (*, '(3a,i0)') "FAIL ", tag, ": no cover or ice state in the snapshot, rank ", rank
         n_fail = n_fail + 1
         return
      end if
      n_mirror = 0
      do i = 1, ni
         if (ref%f(kf)%a(ng + i, ng + nj, 1) > COVER_HALF) cycle
         if (.not. (sum(ref%f(kc)%a(ng + i, ng + nj, :)) > 0.0_wp)) cycle
         if (ref%f(kf)%a(ng + ni + 1 - i, ng + nj, 1) > COVER_HALF) n_mirror = n_mirror + 1
      end do
      if (rank == 0) write (*, '(3a,i0)') "case ", tag, &
         ": fold row: open ice cells whose mirror across the fold is covered = ", n_mirror
      if (n_mirror == 0 .or. .not. (ref%ice_tot(2) > 0.0_wp)) then
         write (*, '(3a,i0,a,i0)') "FAIL ", tag, ": no open ice cell faces a covered mirror cell on the fold row:", n_mirror, &
            " rank ", rank
         n_fail = n_fail + 1
      end if
   end subroutine check_icecav_fold_nonvacuous

   subroutine check_cavity_counters(ref, label, tag)
      !! Non-vacuity of a cavity case on the serial reference: every count the
      !! case relies on must be non-zero (a geometry that drifts off the cavity
      !! would otherwise pass trivially).  `cavity_gall` is covered end to end,
      !! so it has no open water.
      type(snap_t), intent(in) :: ref
      character(len=*), intent(in) :: label, tag
      integer :: c
      logical :: need(6)

      need = .true.
      if (index(label, "cavity_gall") == 1) need(2) = .false.
      if (index(label, "icecav_") == 1 .and. index(label, "_fold") == 0) need(3) = .false.
      if (index(label, "zfixed") == 0) need(6) = .false.
      if (index(label, "cavity_melt_only") == 1) need(5) = .false.
      do c = 1, 6
         if (need(c) .and. ref%ncav(c) == 0) then
            write (*, '(3a,i0,a)') "FAIL ", tag, ": cavity non-vacuity count #", c, " is 0"
            n_fail = n_fail + 1
         end if
      end do
      if (ref%tau_cov /= 0.0_wp) then
         write (*, '(3a,es12.4)') "FAIL ", tag, ": wind stress reaches the ice-covered faces, max = ", ref%tau_cov
         n_fail = n_fail + 1
      end if
      if (index(label, "cavity_bulk") == 1 .and. ref%tau_open <= 0.0_wp) then
         write (*, '(3a)') "FAIL ", tag, ": no wind stress on the open faces (vacuous bulk case)"
         n_fail = n_fail + 1
      end if
      if (index(label, "cavity_mass") == 1) then
         if (rank == 0) write (*, '(3a,4(1x,es12.4),2(1x,i0))') "case ", tag, &
            ": mass step range (vol_max vol_min dw_max dw_min, #changes vol dw) =", &
            ref%mvol_max, ref%mvol_min, ref%dw_max, ref%dw_min, ref%mvol_nvar, ref%dw_nvar
         if (ref%mvol_max <= 0.0_wp .or. ref%mvol_nvar == 0) then
            write (*, '(3a)') "FAIL ", tag, ": melt volume is zero or constant (vacuous mass case)"
            n_fail = n_fail + 1
         end if
         if (index(label, "cavity_mass_comp") == 1 .and. (ref%dw_max <= 0.0_wp .or. ref%dw_nvar == 0)) then
            write (*, '(3a)') "FAIL ", tag, ": compensation dw is zero or constant (vacuous)"
            n_fail = n_fail + 1
         end if
      end if
      if (rank == 0) write (*, '(3a,6(1x,i0))') "case ", tag, ": cavity counts (covered, open, grounded, "// &
         "melting, dragged, k_top<nz) =", ref%ncav
   end subroutine check_cavity_counters

   subroutine check_cavity_grounded_refusal()
      !! A draft that grounds more of the domain than `grounded_max_frac` must
      !! be REFUSED, identically, on every rank of every layout (and on the
      !! serial reference): the verdict is taken on the GLOBAL integer count.
      !! Before it was, each tile compared its own fraction, so one rank
      !! refused while the others carried on and the job hung.  The probe has
      !! global fraction 14/26 = 0.54 against a limit of 0.4 (the accepted
      !! twin, `cavity_gall`, uses 0.6).  The run is guarded by the
      !! explicit ctest TIMEOUT on this test: a hang is a failure.
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      character(len=:), allocatable :: nml
      integer :: px, ierr, nbad, glob(1), im
      logical :: why_found
      character(len=96) :: tag

      do px = nprocs, 1, -1
         if (mod(nprocs, px) /= 0) cycle
         nbad = 0
         write (tag, '(a,i0,a,i0)') "cavity_grounded_refused ", px, "x", nprocs/px
         nml = cavity_nml("cavity_gall", "pred_corr", int_str(px), int_str(nprocs/px), 0.4_wp)// &
               "[output]"//new_line("a")// &
               "output_to_file = false"//new_line("a")
         call read_config_from_toml_string(nml, cfg, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
         if (ierr /= OCEAN_STATUS_OK) then
            write (*, '(3a,i0)') "FAIL ", trim(tag), ": validate_config refused the probe, rank ", rank
            nbad = 1
         else
            call error_ring_clear()
            call engine_setup(engine, cfg, ierr, compute_rank=rank, compute_size=nprocs)
            call engine_teardown(engine)
            if (ierr == OCEAN_STATUS_OK) then
               write (*, '(3a,i0)') "FAIL ", trim(tag), ": ACCEPTED, rank ", rank
               nbad = 1
            else
               ! Refused is not enough: it must be the grounded-fraction
               ! refusal ("the prescribed draft grounds N of M ..."), on this rank.
               why_found = .false.
               do im = 0, error_ring_count() - 1
                  if (index(error_ring_get(im), "draft grounds") > 0) why_found = .true.
               end do
               if (.not. why_found) then
                  write (*, '(3a,i0)') "FAIL ", trim(tag), &
                     ": refused, but NOT for the grounded-fraction reason, rank ", rank
                  nbad = 1
               end if
            end if
         end if
         glob(1) = nbad
         call allreduce(comm, glob, op=MPI_SUM)
         if (rank == 0 .and. glob(1) == 0) &
            write (*, '(3a)') "case ", trim(tag), ": refused on every rank (ok)"
         if (glob(1) > 0) n_fail = n_fail + 1
      end do
   end subroutine check_cavity_grounded_refusal

   function int_str(n) result(str)
      integer, intent(in) :: n
      character(len=16) :: str
      write (str, '(i0)') n
   end function int_str

   subroutine compare_budget(buds, label, scheme)
      !! Bit-identity check across every decomposed factorisation of one case/scheme
      !! (2x1 vs 1x2 for nprocs=2; 4x1, 2x2, 1x4 for nprocs=4). Every entry has
      !! `csize == nprocs`, so its console collective runs over the real communicator and
      !! no reference-vs-decomposed comparison happens here. The EFP reproducing sums make
      !! the closed totals order-invariant, so any two factorisations of one launch must
      !! match bit for bit. The single-rank reference is covered by
      !! `check_periodic_sponge_serial_out`. A mismatch here is a regression in the
      !! general halo refresh.
      type(conservation_budget_t), intent(in) :: buds(:)
      character(len=*), intent(in) :: label, scheme
      integer :: k, nbad

      nbad = 0
      do k = 2, size(buds)
         if (transfer(buds(k)%mass_out, 0_int64) /= transfer(buds(1)%mass_out, 0_int64) .or. &
             transfer(buds(k)%salt_out, 0_int64) /= transfer(buds(1)%salt_out, 0_int64) .or. &
             transfer(buds(k)%heat_out, 0_int64) /= transfer(buds(1)%heat_out, 0_int64) .or. &
             transfer(buds(k)%mass_src, 0_int64) /= transfer(buds(1)%mass_src, 0_int64) .or. &
             transfer(buds(k)%salt_src, 0_int64) /= transfer(buds(1)%salt_src, 0_int64) .or. &
             transfer(buds(k)%heat_src, 0_int64) /= transfer(buds(1)%heat_src, 0_int64)) then
            nbad = nbad + 1
         end if
      end do
      if (nbad > 0) then
         n_fail = n_fail + nbad
         if (rank == 0) write (*, '(5a,i0,a)') "FAIL budget ", trim(label), "/", trim(scheme), &
            ": ", nbad, " decomposed factorization(s) disagree on the closed mass/salt/heat budget"
      else if (rank == 0) then
         write (*, '(4a)') "case ", trim(label), "/", trim(scheme), &
            " budget: IDENTICAL across factorizations"
      end if
   end subroutine compare_budget

   subroutine check_periodic_sponge_serial_out(label, scheme, ref_bud, dec_buds)
      !! Gate for the periodic-seam / sponge bug on `periodic_sponge` (periodic west/east,
      !! relaxing sponge band on the closed north edge). The closed mass/salt/heat totals
      !! (`out`, `src` and their `*_active` flags) of the undecomposed serial reference must
      !! equal, bit for bit, those of every decomposed `px x py` factorisation of the same
      !! launch. EFP reproducing sums make this exact on any toolchain, so no threshold is
      !! used. `sponge_width` (`case_nml`) stays at 3 cells, no wider than the smallest
      !! tile: a band split across ranks is a separate defect. At nprocs == 1 there is no
      !! factorisation to compare, so only a finite, active reference budget is required.
      character(len=*), intent(in) :: label, scheme
      type(conservation_budget_t), intent(in) :: ref_bud
      type(conservation_budget_t), intent(in) :: dec_buds(:)
      integer :: k, nbad

      ! `cavity_mass*`: the console's mass `src` must be the GLOBAL source once
      ! (not once per rank), i.e. equal to the serial reference's.
      if (trim(label) /= "periodic_sponge" .and. index(label, "cavity_mass") /= 1 .and. &
          .not. is_fw_mass_label(label)) return

      if (.not. ref_bud%mass_active) then
         n_fail = n_fail + 1
         write (*, '(4a,i0)') "FAIL serial-out ", trim(label), "/", trim(scheme), &
            ": reference budget was never computed (mass_active=false) on rank ", rank
         return
      end if
      if (.not. (ieee_is_finite(ref_bud%mass_out) .and. ieee_is_finite(ref_bud%salt_out) .and. &
                 ieee_is_finite(ref_bud%heat_out) .and. ieee_is_finite(ref_bud%mass_src) .and. &
                 ieee_is_finite(ref_bud%salt_src) .and. ieee_is_finite(ref_bud%heat_src))) then
         n_fail = n_fail + 1
         write (*, '(4a,i0)') "FAIL serial-out ", trim(label), "/", trim(scheme), &
            ": reference budget has a non-finite mass/salt/heat term on rank ", rank
         return
      end if

      if (size(dec_buds) == 0) then
         if (rank == 0) write (*, '(4a)') "case ", trim(label), "/", trim(scheme), &
            " serial-out: reference budget finite (no decomposed layout to compare at nprocs=1)"
         return
      end if

      nbad = 0
      if (rank == 0 .and. (index(label, "cavity_mass") == 1 .or. is_fw_mass_label(label))) then
         write (*, '(4a,es22.14)') "  budget mass_src ", trim(label), "/", trim(scheme), ref_bud%mass_src
         do k = 1, size(dec_buds)
            write (*, '(a,i0,a,es22.14)') "     layout ", k, " mass_src ", dec_buds(k)%mass_src
         end do
      end if
      do k = 1, size(dec_buds)
         if (dec_buds(k)%mass_active .neqv. ref_bud%mass_active .or. &
             dec_buds(k)%salt_active .neqv. ref_bud%salt_active .or. &
             dec_buds(k)%heat_active .neqv. ref_bud%heat_active) then
            nbad = nbad + 1
            cycle
         end if
         if (.not. dec_buds(k)%mass_active) then
            nbad = nbad + 1
            cycle
         end if
         if (transfer(dec_buds(k)%mass_out, 0_int64) /= transfer(ref_bud%mass_out, 0_int64) .or. &
             transfer(dec_buds(k)%salt_out, 0_int64) /= transfer(ref_bud%salt_out, 0_int64) .or. &
             transfer(dec_buds(k)%heat_out, 0_int64) /= transfer(ref_bud%heat_out, 0_int64) .or. &
             transfer(dec_buds(k)%mass_src, 0_int64) /= transfer(ref_bud%mass_src, 0_int64) .or. &
             transfer(dec_buds(k)%salt_src, 0_int64) /= transfer(ref_bud%salt_src, 0_int64) .or. &
             transfer(dec_buds(k)%heat_src, 0_int64) /= transfer(ref_bud%heat_src, 0_int64)) then
            nbad = nbad + 1
            if (rank == 0) write (*, '(a,i0,a)') "  serial-out layout ", k, &
               " (mass_out mass_src salt_out salt_src heat_out heat_src; dec then ref):"
            if (rank == 0) write (*, '(6(1x,es22.14))') dec_buds(k)%mass_out, dec_buds(k)%mass_src, &
               dec_buds(k)%salt_out, dec_buds(k)%salt_src, dec_buds(k)%heat_out, dec_buds(k)%heat_src
            if (rank == 0) write (*, '(6(1x,es22.14))') ref_bud%mass_out, ref_bud%mass_src, &
               ref_bud%salt_out, ref_bud%salt_src, ref_bud%heat_out, ref_bud%heat_src
         end if
      end do

      if (nbad > 0) then
         n_fail = n_fail + nbad
         if (rank == 0) write (*, '(5a,i0,a,i0,a)') "FAIL serial-out ", trim(label), "/", trim(scheme), &
            ": ", nbad, " of ", size(dec_buds), " decomposed factorization(s) disagree "// &
            "bit-for-bit with the single-rank reference's closed mass/salt/heat budget"
      else if (rank == 0) then
         write (*, '(4a)') "case ", trim(label), "/", trim(scheme), &
            " serial-out: reference budget bit-identical to every decomposed factorization"
      end if
   end subroutine check_periodic_sponge_serial_out

   subroutine check_balance_fold_refusal()
      !! `ocean_balance_velocity` with the north fold TAG set, split north-south
      !! (1 x nprocs, so only the north rank row holds the fold): every rank
      !! must return the SAME refusal status, for the FOLD reason, and none may
      !! block in the later collective (a rank-local early return, keyed on
      !! `bc%north_fold`, would leave the south ranks in the `|f|` allreduce).
      !! The grid is SPHERICAL with periodic x and `north = 'tripolar_fold'`:
      !! `ocean_bc_validate_fold` only asks for periodic west/east, and the
      !! "tripolar grid needs the fold" rule runs one way, so the grid-kind gate
      !! passes and the fold-tag line is the one reached (on a tripolar grid
      !! the grid-kind refusal fires first and would mask it).
      use rdb_error_ring, only: error_ring_clear, error_ring_get
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      integer :: ierr, ierr_b, st(2), ibc, nfold, nf(1)
      character(len=:), allocatable :: nml
      character(len=*), parameter :: WALLS = 'north = "wall"'
      character(len=*), parameter :: FOLD = 'north = "tripolar_fold"'
      character(len=*), parameter :: PERIODIC_X = 'west = "periodic"'//new_line("a")//'east = "periodic"'
      character(len=*), parameter :: ALL_WALLS = 'west = "wall"'//new_line("a")//'east = "wall"'

      ierr_b = -1
      nfold = 0
      nml = case_nml("spherical", "pred_corr", 1, nprocs)
      ibc = index(nml, ALL_WALLS)
      if (ibc > 0) nml = nml(:ibc - 1)//PERIODIC_X//nml(ibc + len(ALL_WALLS):)
      ibc = index(nml, WALLS)
      if (ibc > 0) nml = nml(:ibc - 1)//FOLD//nml(ibc + len(WALLS):)
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      if (ierr == OCEAN_STATUS_OK) call engine_setup(engine, cfg, ierr, compute_rank=rank, &
                                                     compute_size=nprocs)
      if (ierr == OCEAN_STATUS_OK) then
         call engine_enter_data(engine, cfg)
         call error_ring_clear()
         call ocean_balance_velocity(engine%grid, cfg, engine%state, BALANCE_GEOSTROPHIC, ierr_b)
         if (index(error_ring_get(0), "tripolar north fold") > 0) nfold = 1
         call engine_exit_data(engine)
         call engine_teardown(engine)
      end if
      st = [ierr_b, -ierr_b]
      call allreduce(comm, st, op=MPI_MAX)
      ! nfold: every rank must have seen the fold message (min over ranks).
      nf = -nfold
      call allreduce(comm, nf, op=MPI_MAX)
      ibc = nf(1)
      if (ierr /= OCEAN_STATUS_OK .or. st(1) /= -st(2) .or. st(1) == OCEAN_STATUS_OK &
          .or. ibc /= -1) then
         write (*, '(a,i0,a,i0,a,i0,a,i0,a,i0)') "FAIL balance fold refusal: setup ierr=", ierr, &
            ", status max=", st(1), ", min=", -st(2), ", fold-message on all ranks (-1 = yes)=", ibc, &
            " rank ", rank
         n_fail = n_fail + 1
      else if (rank == 0) then
         write (*, '(a,i0,a)') "case balance fold refusal: every rank refused for the fold (status ", &
            st(1), ") (ok)"
      end if
   end subroutine check_balance_fold_refusal

   subroutine swap_to_cice(nml)
      !! Replace the SIS2 ice groups of a sea-ice case input by the CICE-port ones (`scheme = 'cice'`, the
      !! default remap advection, the CICE-named initial slab).
      character(len=:), allocatable, intent(inout) :: nml
      character(len=*), parameter :: NL = new_line("a")
      integer :: a, b

      a = index(nml, "[ocean.ice]")
      b = toml_table_end(nml, a)
      nml = nml(1:a - 1)//"[ocean.ice]"//NL// &
            "enable = true"//NL// &
            'scheme = "cice"'//NL// &
            "ncat = 5"//NL// &
            "nilyr = 4"//NL// &
            "hfreeze = 10.0"//NL// &
            "dynamics = true"//NL// &
            "transport = true"//NL// &
            "[ocean.ice_thermo]"//NL// &
            "update_ocn_f = true"//NL// &
            "[ocean.ice_dyn]"//NL// &
            'advection = "remap"'//NL// &
            "ndte = 10"//NL// &
            nml(b + 1:)
      a = index(nml, "[ocean.ice_ic]")
      b = toml_table_end(nml, a)
      nml = nml(1:a - 1)//"[ocean.ice_ic]"//NL// &
            'conc_config = "uniform"'//NL// &
            "h_ice = 1.0"//NL// &
            "conc = 0.7"//NL// &
            "h_snow = 0.1"//NL// &
            "t_ice = -8.0"//NL// &
            nml(b + 1:)
   end subroutine swap_to_cice

   subroutine check_cice_fences()
      !! What stages A and B do NOT cover stays refused at configure on several ranks: the upwind advection across the
      !! tripolar fold (its fold-row face flux is not paired).  The refused input is the accepted `cice_ice_fold` one
      !! with ONLY the advection swapped, so the refusal is that knob's, and the accepted twin proves the base is valid.
      !! The named-term ledger is NOT a fence: its sums are EFP values combined in one collective per step, so the same
      !! input with `ledger = .true.` is ACCEPTED on several ranks, with an explicit or an unset process grid (the
      !! `cice_ice_*_led` cases pin its numbers).
      character(len=*), parameter :: NL = new_line("a")
      character(len=:), allocatable :: base, nml
      type(config_t) :: cfg
      integer :: ierr

      base = cice_ice_nml("cice_ice", "pred_corr", nprocs, 1)
      call read_config_from_toml_string(base, cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) then
         write (*, '(a,i0)') "FAIL cice fence: the accepted base input is refused, rank ", rank
         n_fail = n_fail + 1
         return
      end if
      ! the ledger: accepted at configure on several ranks (explicit process grid)
      nml = base
      call replace_once(nml, "hfreeze = 10.0"//new_line("a")//"dynamics", &
                        "hfreeze = 10.0"//new_line("a")//"ledger = true"//new_line("a")//"dynamics")
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) then
         write (*, '(a,i0)') "FAIL cice fence: ledger = true is REFUSED on several ranks (it is supported now), rank ", rank
         n_fail = n_fail + 1
      else if (rank == 0) then
         write (*, '(a)') "case cice fence: ledger = true accepted on several ranks (ok)"
      end if
      call check_cice_ledger_unset_grid()
      ! the accepted tripolar-cap twin (`cice_ice_fold`, stage B) with ONLY the advection swapped to the upwind scheme
      nml = cice_ice_nml("cice_ice_fold", "pred_corr", nprocs, 1)
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) then
         write (*, '(a,i0)') "FAIL cice fence: the accepted tripolar twin is refused, rank ", rank
         n_fail = n_fail + 1
         return
      end if
      call replace_once(nml, 'advection = "remap"', 'advection = "upwind"')
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      if (ierr == OCEAN_STATUS_OK) then
         write (*, '(a,i0)') "FAIL cice fence: the upwind advection across the fold was ACCEPTED on several ranks, rank ", rank
         n_fail = n_fail + 1
      else if (rank == 0) then
         write (*, '(a)') "case cice fence: upwind across the fold refused on several ranks (ok)"
      end if
   end subroutine check_cice_fences

   subroutine check_cice_ledger_unset_grid()
      !! The ledger with NO `[mpi]` (px = py = 1 for `validate_config`, auto-factored by the engine on N ranks) is
      !! accepted by `engine_setup` on the actual rank count and comes up active.
      type(config_t) :: cfg
      type(ocean_engine_t) :: engine
      character(len=:), allocatable :: nml
      integer :: ierr

      nml = cice_ice_nml("cice_ice", "pred_corr", 1, 1)
      call replace_once(nml, "hfreeze = 10.0"//new_line("a")//"dynamics", &
                        "hfreeze = 10.0"//new_line("a")//"ledger = true"//new_line("a")//"dynamics")
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) then
         write (*, '(a,i0)') "FAIL cice fence: validate_config refused the unset-grid ledger input, rank ", rank
         n_fail = n_fail + 1
         return
      end if
      call error_ring_clear()
      call engine_setup(engine, cfg, ierr, compute_rank=rank, compute_size=nprocs)
      if (ierr /= OCEAN_STATUS_OK) then
         write (*, '(a,i0)') "FAIL cice fence: ledger with an unset process grid was REFUSED on several ranks, rank ", rank
         n_fail = n_fail + 1
      else if (.not. engine%state%icec%ledger%on) then
         write (*, '(a,i0)') "FAIL cice fence: the ledger is not active after setup, rank ", rank
         n_fail = n_fail + 1
         call engine_teardown(engine)
      else
         if (rank == 0) write (*, '(a)') "case cice fence: ledger with an unset process grid accepted by engine_setup (ok)"
         call engine_teardown(engine)
      end if
   end subroutine check_cice_ledger_unset_grid

   subroutine check_single_rank_fences()
      !! The single-rank features must be REFUSED at configure on more than
      !! one rank -- with the process grid left unset (px = py = 1, which
      !! the engine auto-factors and which `validate_config`'s px*py fences
      !! cannot see), so the engine-side gate is the one exercised.
      character(len=*), parameter :: NL = new_line("a")
      ! The cavity entries need an input `validate_config` ACCEPTS (FV_MOM6 PGF
      ! with `p_top_in_bc`, a sigma column, an analytic draft, virtual-freshwater
      ! melt with a matching top-drag coefficient): a bare `enable = .true.` is
      ! refused by `validate_config` before `engine_setup` runs, which made
      ! that fence vacuous.  The validate-accepts check below keeps every
      ! entry honest.  The cavity itself RUNS decomposed (the `cavity_*` cases);
      ! entry 1 is an ill-posed input, the others the edge types with no case.
      character(len=*), parameter :: CAV = &
                                     "[vcoord]"//new_line("a")// &
                                     'vcoord_type = "sigma"'//new_line("a")// &
                                     "[ocean.pgf]"//new_line("a")// &
                                     'form = "fv_mom6"'//new_line("a")// &
                                     "p_top_in_bc = true"//new_line("a")// &
                                     "[ocean.eos]"//new_line("a")// &
                                     'eos = "linear"'//new_line("a")// &
                                     'tfreeze_set = "isomip"'//new_line("a")// &
                                     "[ocean.forcing]"//new_line("a")// &
                                     "enable_components = true"//new_line("a")// &
                                     "[ocean.tdrag]"//new_line("a")// &
                                     "enable = true"//new_line("a")// &
                                     'form = "quadratic"'//new_line("a")// &
                                     "cd = 2.5e-3"//new_line("a")
      character(len=*), parameter :: CAV_DYN = &
                                     "[ocean.cavity_dyn]"//new_line("a")// &
                                     "enable = true"//new_line("a")// &
                                     'draft_config = "linear"'//new_line("a")// &
                                     "draft_depth = 300.0"//new_line("a")// &
                                     "draft_slope = 0.0"//new_line("a")// &
                                     "draft_x0 = 0.0"//new_line("a")// &
                                     "h_min_cavity = 10.0"//new_line("a")
      character(len=*), parameter :: CAV_MELT = &
                                     "[ocean.cavity_melt]"//new_line("a")// &
                                     "enable = true"//new_line("a")// &
                                     'exchange_law = "const_gamma"'//new_line("a")// &
                                     "gamma_t = 2.2e-2"//new_line("a")// &
                                     "gamma_s = -1.0"//new_line("a")// &
                                     "cdrag_top = 2.5e-3"//new_line("a")// &
                                     'ice_conduction = "insulating"'//new_line("a")// &
                                     "s_ice = 0.0"//new_line("a")// &
                                     "far_field_depth = 10.0"//new_line("a")
      character(len=2400), parameter :: KNOBS(5) = [character(len=2400) :: &
                                                    ! cavity covering every wet column + uniform_open_ocean (global open area 0)
                                                    CAV//CAV_DYN// &
                                                    CAV_MELT//'freshwater = "mass"'//new_line("a")// &
                                                    'volume_compensation = "uniform_open_ocean"'//new_line("a"), &
                                                    ! cavity + a nested edge
                                                    CAV//CAV_DYN// &
                                                    "[ocean.bc]"//new_line("a")// &
                                                    'east = "nested"'//new_line("a"), &
                                                    ! cavity + an inflow edge
                                                    CAV//CAV_DYN// &
                                                    "[ocean.bc]"//new_line("a")// &
                                                    'south = "inflow"'//new_line("a"), &
                                                    ! cavity + a discharge edge
                                                    CAV//CAV_DYN// &
                                                    "[ocean.bc]"//new_line("a")// &
                                                    'north = "discharge"'//new_line("a"), &
                                                    ! cavity + file forcing (a file every rank finds: rank 0 wrote it)
                                                    CAV//CAV_DYN// &
                                                    "[ocean.dataovr]"//new_line("a")// &
                                                    "enable = true"//new_line("a")// &
                                                    'heat_file = "'//RUNOFF_BASIN//'"'//new_line("a")// &
                                                    'heat_var = "lrunoff"'//new_line("a")]
      ! One distinctive substring of the message each entry must produce, so a
      ! fence that is deleted while a LATER, more generic refusal still fires
      ! (the validate envelope) cannot pass unnoticed.
      character(len=64), parameter :: WHY(5) = [character(len=64) :: &
                                                "global open area is 0", &
                                                "nested / inflow / discharge [ocean.bc] edge is unproven", &
                                                "nested / inflow / discharge [ocean.bc] edge is unproven", &
                                                "nested / inflow / discharge [ocean.bc] edge is unproven", &
                                                "enable with [ocean.dataovr] enable is unproven"]
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      character(len=:), allocatable :: nml
      character(len=2400) :: lab
      character(len=64) :: want
      character(len=96) :: rep
      integer :: ik, ierr, im, ie
      logical :: why_found, engine_ran, must_validate

      ! Entries 1..size(KNOBS) share one input template; the last seven are
      ! the dynamic wet/dry refusals, built from gate cases (wet/dry itself
      ! runs decomposed: the `wetdry_*` cases).
      do ik = 1, size(KNOBS) + 7
         if (ik <= size(KNOBS)) then
#ifdef RDB_NO_NETCDF
            ! its input file is written only with NetCDF
            if (index(KNOBS(ik), "ocean.dataovr") > 0) cycle
#endif
            lab = KNOBS(ik)
            want = WHY(ik)
            must_validate = index(KNOBS(ik), "cavity_dyn") > 0
            nml = "[sim]"//NL// &
                  'sim_type = "ocean"'//NL// &
                  "[grid]"//NL// &
                  "nx = 26"//NL// &
                  "ny = 18"//NL// &
                  "nghost = 3"//NL// &
                  "dx = 20000.0"//NL// &
                  "dy = 20000.0"//NL// &
                  "[time]"//NL// &
                  "t_end = 86400.0"//NL// &
                  "dt_fixed = 900.0"//NL// &
                  'start_date = "1958-01-01"'//NL// &
                  "[nonhydrostatic]"//NL// &
                  "nz_layers = 4"//NL// &
                  "[ocean.bt]"//NL// &
                  "auto_n_inner = true"//NL// &
                  'split_scheme = "ssp_rk2"'//NL// &
                  "[ocean.diag]"//NL// &
                  "enabled = false"//NL// &
                  "[output]"//NL// &
                  "output_to_file = false"//NL// &
                  trim(KNOBS(ik))
         else if (ik == size(KNOBS) + 1) then
            ! Wet/dry is decomposition-safe on a wall / periodic domain, but its
            ! masks and limiter fluxes are not folded: the very tripolar-cap case
            ! that is accepted (and bit-identical) above, plus wet/dry, must be
            ! refused on > 1 rank by the ENGINE gate (not validate_config: the
            ! positivity limiter is supplied, so the config is valid).
            lab = "[ocean.wetdry] enable = true / on the tripolar-fold case"
            want = "with north = 'tripolar_fold' is unproven"
            must_validate = .true.
            nml = case_nml("tripolar", "ssp_rk2", 1, 1)//"[ocean.continuity]"//NL// &
                  "ppm_limit_pos = true"//NL// &
                  "[ocean.wetdry]"//NL// &
                  "enable = true"//NL
         else
            ! The shoal (valid under validate_config) with an east edge or an
            ! open-edge option that has no decomposition case: every one must be
            ! refused by the ENGINE gate, naming what it refused.
            must_validate = .true.
            select case (ik - size(KNOBS) - 1)
            case (1)
               lab = "[ocean.wetdry] enable = true / with a clamped east edge"
               want = "edge 'clamped' is unproven"
               rep = 'east = "clamped"'
            case (2)
               lab = "[ocean.wetdry] enable = true / with a chapman east edge"
               want = "edge 'chapman' is unproven"
               rep = 'east = "chapman"'
            case (3)
               lab = "[ocean.wetdry] enable = true / with an open east edge and Orlanski radiation"
               want = "Orlanski radiation, full Flather"
               rep = 'east = "open"'//NL//'radiation_scheme = "orlanski"'
            case (4)
               lab = "[ocean.wetdry] enable = true / with an open east edge and full Flather"
               want = "Orlanski radiation, full Flather"
               rep = 'east = "open"'//NL//'flather_form = "full"'
            case (5)
               lab = "[ocean.wetdry] enable = true / with an open east edge and inflow nudging"
               want = "Orlanski radiation, full Flather"
               rep = 'east = "open"'//NL//"nudge_tau_in = 3600.0"
            case default
               lab = "[ocean.wetdry] enable = true / with an open east edge and tracer reservoirs"
               want = "reservoirs are unproven"
               rep = 'east = "open"'//NL//"res_lscale_out = 20000.0"
            end select
            nml = case_nml("wetdry_shoal", "ssp_rk2", 1, 1)
            ie = index(nml, 'east = "wall"')
            if (ie < 1) then
               write (*, '(3a,i0)') "FAIL fence: '", trim(lab), "' substitution found no east = 'wall', rank ", rank
               n_fail = n_fail + 1
               cycle
            end if
            nml = nml(1:ie - 1)//trim(rep)//nml(ie + len('east = "wall"'):)
         end if
         call read_config_from_toml_string(nml, cfg, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr)
         if (ierr /= OCEAN_STATUS_OK .and. must_validate) then
            write (*, '(a,i0)') "  fence entry ", ik
            write (*, '(3a,i0)') "FAIL fence: '", trim(lab), "' is refused by validate_config, "// &
               "so the engine fence is never reached (vacuous), rank ", rank
            n_fail = n_fail + 1
            cycle
         end if
         call error_ring_clear()
         engine_ran = ierr == OCEAN_STATUS_OK
         if (ierr == OCEAN_STATUS_OK) then
            call engine_setup(engine, cfg, ierr, compute_rank=rank, compute_size=nprocs)
            call engine_teardown(engine)
         end if
         why_found = .false.
         do im = 0, error_ring_count() - 1
            if (index(error_ring_get(im), trim(want)) > 0) why_found = .true.
         end do
         ! An entry `validate_config` itself refuses never reaches the engine
         ! fence: status-only, no reason to read.
         if (engine_ran .and. ierr /= OCEAN_STATUS_OK .and. .not. why_found) then
            if (error_ring_count() > 0) write (*, '(2a)') "  first ring message: ", &
               trim(error_ring_get(0))
            write (*, '(3a,i0)') "FAIL fence: '", trim(lab), &
               "' was refused, but NOT for the expected reason (no error-ring message "// &
               "contains '"//trim(want)//"'), rank ", rank
            n_fail = n_fail + 1
            cycle
         end if
         if (ierr == OCEAN_STATUS_OK) then
            write (*, '(3a,i0)') "FAIL fence: '", trim(lab), &
               "' was ACCEPTED on multi-rank, rank ", rank
            n_fail = n_fail + 1
         else if (rank == 0) then
            write (*, '(3a)') "case fence: '", trim(lab), &
               "' refused on multi-rank for the expected reason (ok)"
         end if
      end do
   end subroutine check_single_rank_fences

#ifndef RDB_NO_NETCDF
   pure real(wp) function shoal(i, j, xc, yc)
      !! Depth of a small shoal about cell-index centre (`xc`, `yc`): a 0.02 m
      !! crest (below `dry_depth`, so the crest starts dry) with a quadratic flank.
      integer, intent(in) :: i, j
      real(wp), intent(in) :: xc, yc
      shoal = 0.02_wp + 0.02_wp*((real(i, wp) - xc)**2 + (real(j, wp) - yc)**2)
   end function shoal

   subroutine write_supergrid(path, nxg, nyg, dlon, lat0, dlat)
      !! A lon-lat MOM6 supergrid (`nxg` x `nyg` cells, `dlon` / `dlat` degrees
      !! per cell, first row at `lat0`), written by rank 0.
      character(len=*), intent(in) :: path
      integer, intent(in) :: nxg, nyg
      real(wp), intent(in) :: dlon, lat0, dlat
      real(wp), parameter :: DEG = 3.14159265358979323846_wp/180.0_wp
      real(wp), parameter :: RE = 6.371e6_wp
      integer :: ncid, dnxp, dnyp, dnx, dny, v1, v2, v3, v4, v5, m, n
      real(wp), allocatable :: sx(:, :), sy(:, :), sdx(:, :), sdy(:, :), sar(:, :)
      real(wp) :: lat
      allocate (sx(2*nxg + 1, 2*nyg + 1), sy(2*nxg + 1, 2*nyg + 1))
      allocate (sdx(2*nxg, 2*nyg + 1), sdy(2*nxg + 1, 2*nyg), sar(2*nxg, 2*nyg))
      do n = 1, 2*nyg + 1
         lat = lat0 + real(n - 1, wp)*0.5_wp*dlat
         do m = 1, 2*nxg + 1
            sx(m, n) = real(m - 1, wp)*0.5_wp*dlon
            sy(m, n) = lat
         end do
         do m = 1, 2*nxg
            sdx(m, n) = RE*cos(lat*DEG)*0.5_wp*dlon*DEG
         end do
      end do
      sdy = RE*0.5_wp*dlat*DEG
      do n = 1, 2*nyg
         do m = 1, 2*nxg
            sar(m, n) = sdx(m, n)*sdy(m, n)
         end do
      end do
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "nxp", 2*nxg + 1, dnxp)
      call nc_def_dim(ncid, "nyp", 2*nyg + 1, dnyp)
      call nc_def_dim(ncid, "nx", 2*nxg, dnx)
      call nc_def_dim(ncid, "ny", 2*nyg, dny)
      call nc_def_var_2d(ncid, "x", [dnxp, dnyp], v1)
      call nc_def_var_2d(ncid, "y", [dnxp, dnyp], v2)
      call nc_def_var_2d(ncid, "dx", [dnx, dnyp], v3)
      call nc_def_var_2d(ncid, "dy", [dnxp, dny], v4)
      call nc_def_var_2d(ncid, "area", [dnx, dny], v5)
      call nc_enddef(ncid)
      call nc_put_var_2d(ncid, v1, sx)
      call nc_put_var_2d(ncid, v2, sy)
      call nc_put_var_2d(ncid, v3, sdx)
      call nc_put_var_2d(ncid, v4, sdy)
      call nc_put_var_2d(ncid, v5, sar)
      call nc_close(ncid)

   end subroutine write_supergrid

   subroutine write_input_files()
      !! Rank 0 writes the three whole-grid input files the "file_readers"
      !! case reads through the per-rank windowed readers: a periodic lon-lat
      !! MOM6 supergrid (360 deg in x, 20-56 N), a bathymetry with a land
      !! block stored C-ORDER (Fortran dims (y, x) — the reader's transpose
      !! path) and a z-level T/S initial condition (x, y, z).  Every field
      !! varies in both directions, so a tile that read the wrong window
      !! cannot match the serial run.
      integer, parameter :: NZS = 8
      real(wp), parameter :: LAT0 = 20.0_wp, DLAT = 2.0_wp
      integer :: ncid, dx_, dy_, dz_, v1, v2, v3, v4, v5, ierr
      integer :: i, j, k
      real(wp), allocatable :: byx(:, :), tt(:, :, :), ss(:, :, :)
      real(wp) :: zs(NZS), x, y

      call write_supergrid(SG_FILE, NX_G, NY_G, 360.0_wp/real(NX_G, wp), LAT0, DLAT)
      if (nprocs > 0) call write_supergrid(SGB_FILE, BTH_NX, BTH_NY, 0.2_wp, LAT0, 0.2_wp)

      ! Bathymetry, positive-down, C-order: byx(j, i).  A shelf rising to
      ! the north, a Gaussian ridge, and a small land block.
      allocate (byx(NY_G, NX_G))
      do i = 1, NX_G
         do j = 1, NY_G
            x = real(i, wp)/real(NX_G, wp)
            y = real(j, wp)/real(NY_G, wp)
            byx(j, i) = 3000.0_wp - 1800.0_wp*y**2 - &
                        900.0_wp*exp(-((x - 0.3_wp)**2 + (y - 0.5_wp)**2)/0.02_wp)
            if (i >= 17 .and. i <= 19 .and. j >= 7 .and. j <= 10) byx(j, i) = 0.0_wp
         end do
      end do
      call nc_create_file(BATHY_FILE, ncid)
      call nc_def_dim(ncid, "y", NY_G, dy_)
      call nc_def_dim(ncid, "x", NX_G, dx_)
      call nc_def_var_2d(ncid, "depth", [dy_, dx_], v1)
      call nc_enddef(ncid)
      call nc_put_var_2d(ncid, v1, byx)
      call nc_close(ncid)

      call write_draft_files()

      ! `bthx_coast_*` bathymetry on the wide-halo grid (C-order (y, x)): a
      ! seamount-like bed, and two land peninsulas that TOUCH the east (open)
      ! edge -- one straddling the 2-way x seam's neighbourhood in y, one at a
      ! corner row -- so the Flather edge faces next to land are masked.
      block
         real(wp), allocatable :: bc(:, :)
         allocate (bc(BTH_NY, BTH_NX))
         do i = 1, BTH_NX
            do j = 1, BTH_NY
               x = real(i, wp)/real(BTH_NX, wp)
               y = real(j, wp)/real(BTH_NY, wp)
               bc(j, i) = 2000.0_wp - 400.0_wp*y - &
                          900.0_wp*exp(-((x - 0.45_wp)**2 + (y - 0.5_wp)**2)/0.03_wp)
               if (i >= BTH_NX - 4 .and. j >= 12 .and. j <= 19) bc(j, i) = 0.0_wp
               if (i >= BTH_NX - 2 .and. j >= 26 .and. j <= 29) bc(j, i) = 0.0_wp
            end do
         end do
         call nc_create_file(COAST_FILE, ncid)
         call nc_def_dim(ncid, "y", BTH_NY, dy_)
         call nc_def_dim(ncid, "x", BTH_NX, dx_)
         call nc_def_var_2d(ncid, "depth", [dy_, dx_], v1)
         call nc_enddef(ncid)
         call nc_put_var_2d(ncid, v1, bc)
         call nc_close(ncid)
         deallocate (bc)
      end block

      ! `wetdry_file` bathymetry (C-order (y, x)): a 0.07 m plateau (inside the
      ! wet/dry hysteresis band [0.05, 0.10)) of radius 2.5 cells about the
      ! domain centre, rising quadratically to 0.4 m: the cells beside every
      ! seam crossing seed WET with the depth in the band.
      do i = 1, NX_G
         do j = 1, NY_G
            x = sqrt((real(i, wp) - 13.5_wp)**2 + (real(j, wp) - 9.5_wp)**2)
            byx(j, i) = min(0.4_wp, 0.07_wp + 0.1_wp*max(0.0_wp, x - 2.5_wp)**2)
         end do
      end do
      call nc_create_file(WD_BATHY_FILE, ncid)
      call nc_def_dim(ncid, "y", NY_G, dy_)
      call nc_def_dim(ncid, "x", NX_G, dx_)
      call nc_def_var_2d(ncid, "depth", [dy_, dx_], v1)
      call nc_enddef(ncid)
      call nc_put_var_2d(ncid, v1, byx)
      call nc_close(ncid)

      ! `wetdry_tidal_flat` / `wetdry_open_flat` beaches (C-order (y, x)): a plane
      ! beach from 0.02 m, deepening by 0.15 m per cell and capped at 1.0 m (deeper
      ! to the east for the tidal flat, to the south for the open flat), with
      ! shoals (0.02 m crest, quadratic flank; two on the tidal flat, three on
      ! the open flat) that dry at low tide.  The open-edge columns are floored
      ! at 0.6 m (above the configure-time minimum for an open / tidal edge).
      do i = 1, NX_G
         do j = 1, NY_G
            byx(j, i) = min(1.0_wp, 0.02_wp + 0.15_wp*real(i - 1, wp))
            byx(j, i) = min(byx(j, i), shoal(i, j, 24.5_wp, 9.5_wp))
            byx(j, i) = min(byx(j, i), shoal(i, j, 13.5_wp, 9.5_wp))
            ! The open edge column stays deep enough for the radiation closure.
            if (i == NX_G) byx(j, i) = max(byx(j, i), 0.6_wp)
         end do
      end do
      call nc_create_file(WDT_BATHY_FILE, ncid)
      call nc_def_dim(ncid, "y", NY_G, dy_)
      call nc_def_dim(ncid, "x", NX_G, dx_)
      call nc_def_var_2d(ncid, "depth", [dy_, dx_], v1)
      call nc_enddef(ncid)
      call nc_put_var_2d(ncid, v1, byx)
      call nc_close(ncid)
      do i = 1, NX_G
         do j = 1, NY_G
            byx(j, i) = min(1.0_wp, 0.02_wp + 0.15_wp*real(NY_G - j, wp))
            byx(j, i) = min(byx(j, i), shoal(i, j, 13.5_wp, 2.5_wp))
            byx(j, i) = min(byx(j, i), shoal(i, j, 24.5_wp, 9.5_wp))
            byx(j, i) = min(byx(j, i), shoal(i, j, 13.5_wp, 9.5_wp))
            if (i == NX_G .or. j == 1) byx(j, i) = max(byx(j, i), 0.6_wp)
         end do
      end do
      call nc_create_file(WDO_BATHY_FILE, ncid)
      call nc_def_dim(ncid, "y", NY_G, dy_)
      call nc_def_dim(ncid, "x", NX_G, dx_)
      call nc_def_var_2d(ncid, "depth", [dy_, dx_], v1)
      call nc_enddef(ncid)
      call nc_put_var_2d(ncid, v1, byx)
      call nc_close(ncid)

      ! z-level T/S (x, y, z), positive-down source depths.
      allocate (tt(NX_G, NY_G, NZS), ss(NX_G, NY_G, NZS))
      do k = 1, NZS
         zs(k) = real(k - 1, wp)*450.0_wp
      end do
      do k = 1, NZS
         do j = 1, NY_G
            do i = 1, NX_G
               x = real(i, wp)/real(NX_G, wp)
               y = real(j, wp)/real(NY_G, wp)
               tt(i, j, k) = 22.0_wp - 18.0_wp*y - zs(k)/250.0_wp + 1.5_wp*sin(6.2831853_wp*x)
               tt(i, j, k) = max(tt(i, j, k), -1.5_wp)
               ss(i, j, k) = 34.5_wp + 0.6_wp*y - 0.2_wp*cos(6.2831853_wp*x) + zs(k)*1.0e-4_wp
            end do
         end do
      end do
      call nc_create_file(ZINIT_FILE, ncid)
      call nc_def_dim(ncid, "x", NX_G, dx_)
      call nc_def_dim(ncid, "y", NY_G, dy_)
      call nc_def_dim(ncid, "z", NZS, dz_)
      call nc_def_var_3d(ncid, "temp", [dx_, dy_, dz_], v1)
      call nc_def_var_3d(ncid, "salt", [dx_, dy_, dz_], v2)
      call rdb_def_var_1d(ncid, "z_src", dz_, v3)
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, v1, tt)
      ierr = nf90_put_var(ncid, v2, ss)
      call rdb_put_var_1d(ncid, v3, zs)
      call nc_close(ncid)

      ! SSS restoring target (x, y, time): two records spanning the run,
      ! varying in both directions.
      call write_sss_target(SSS_FILE, NX_G, NY_G)

      call write_tide_fields(TIDE_FILE, NX_G, NY_G)
      call write_tide_fields(TIDE_FOLD, 30, 24)

      ! Chlorophyll climatology (x, y, time): two records, strongly
      ! non-uniform and non-symmetric in both directions (a low-chl corner
      ! against a bloom), so a wrong window or a stale seam ghost changes the
      ! band opacities.
      deallocate (tt)
      allocate (tt(NX_G, NY_G, 2))
      tt(:, :, 2) = 0.0_wp
      do j = 1, NY_G
         do i = 1, NX_G
            x = real(i, wp)/real(NX_G, wp)
            y = real(j, wp)/real(NY_G, wp)
            tt(i, j, 1) = 0.01_wp + 0.25_wp*x**2*(1.0_wp - 0.7_wp*y) + &
                          0.12_wp*abs(sin(9.0_wp*x + 4.0_wp*y))
            tt(i, j, 2) = 1.5_wp*tt(i, j, 1) + 0.03_wp*y
         end do
      end do
      call nc_create_file(CHL_FILE, ncid)
      call nc_def_dim(ncid, "x", NX_G, dx_)
      call nc_def_dim(ncid, "y", NY_G, dy_)
      call nc_def_dim(ncid, "time", 2, dz_)
      call nc_def_var_3d(ncid, "CHL", [dx_, dy_, dz_], v1)
      call rdb_def_var_1d(ncid, "time", dz_, v2)
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, v1, tt)
      call rdb_put_var_1d(ncid, v2, [0.0_wp, 172800.0_wp])
      call nc_close(ncid)
      call write_runoff_files()
      call write_dust_climatology(DUST_FILE, NX_G, NY_G)
      call write_dust_climatology(DUST_FOLD, 30, 24)
      call write_slab_reference(SLAB_REF_FILE, NX_G, NY_G)
      call write_slab_reference(SLAB_REF_FOLD, 30, 24)
      call write_edge_file(EDGE_W_FILE, 1, NY_G)
      call write_edge_file(EDGE_N_FILE, NX_G, 1)
      call write_edge_file(EDGE_FOLD_FILE, 30, 1)
      call write_sea_file(SEA_W_FILE, "u", 1, NY_G)
      call write_sea_file(SEA_E_FILE, "u", 1, NY_G)
      call write_sea_file(SEA_N_FILE, "v", NX_G, 1)
      call write_fast_file(FAST_FILE, NX_G, NY_G, reshape([12, 15, 8, 11, 14, 14, 3, 4, 5, 6, 10, 10, 1, 1, 14, 14], [4, 4]))
      call write_fast_file(FAST_FOLD, 30, 24, reshape([14, 17, 23, 24, 5, 6, 24, 24, 9, 11, 12, 13, 24, 26, 19, 21], [4, 4]))
      call write_sss_target(SSS_FOLD, 30, 24)
      call write_atm_file(ATM_WARM, ATM_WARM_LIST, 288.0_wp, 4.0e-3_wp, 72, 36)
      call write_atm_file(ATM_COLD, ATM_COLD_LIST, 255.0_wp, 6.0e-4_wp, 72, 36)
      ! 30 x 10 degree source for the tripolar cap (see the bulk_flux_fold case).
      call write_atm_file(ATM_CRSE, ATM_CRSE_LIST, 288.0_wp, 4.0e-3_wp, 12, 18)
      call write_atm_file(ATM_CRSE_COLD, ATM_CRSE_COLD_LIST, 255.0_wp, 6.0e-4_wp, 12, 18)
      call write_atm_file(ATM_COLD_T, ATM_COLD_T_LIST, 255.0_wp, 6.0e-4_wp, 72, 36, rsds_time=.true.)
      call write_atm_file(ATM_CRSE_COLD_T, ATM_CRSE_COLD_T_LIST, 255.0_wp, 6.0e-4_wp, 12, 18, rsds_time=.true.)
      call write_atm_file(ATM_COLD_B, ATM_COLD_B_LIST, 255.0_wp, 6.0e-4_wp, 72, 36, rsds_time=.true., bucket_s=4800.0_wp)
      call write_atm_file(ATM_CRSE_COLD_B, ATM_CRSE_COLD_B_LIST, 255.0_wp, 6.0e-4_wp, 12, 18, rsds_time=.true., &
                          bucket_s=4800.0_wp)
   end subroutine write_input_files

   subroutine write_tide_fields(path, nx, ny)
      !! Internal-tide fields (x, y) on an nx x ny model grid: a tidal speed and a roughness variance
      !! that differ from each other and vary in both directions, so a tile that read the wrong window
      !! (or a ghost column that is no image of its owner) cannot match the serial run.
      character(len=*), intent(in) :: path
      integer, intent(in) :: nx, ny
      real(wp), allocatable :: tt(:, :, :)
      real(wp) :: x, y
      integer :: ncid, dx_, dy_, v1, v2, i, j

      allocate (tt(nx, ny, 2))
      do j = 1, ny
         do i = 1, nx
            x = real(i, wp)/real(nx, wp)
            y = real(j, wp)/real(ny, wp)
            tt(i, j, 1) = 0.02_wp + 0.04_wp*x*(1.0_wp - y)
            tt(i, j, 2) = 2000.0_wp + 6000.0_wp*y*(1.0_wp - 0.5_wp*x)
         end do
      end do
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "x", nx, dx_)
      call nc_def_dim(ncid, "y", ny, dy_)
      call nc_def_var_2d(ncid, "tideamp", [dx_, dy_], v1)
      call nc_def_var_2d(ncid, "h2", [dx_, dy_], v2)
      call nc_enddef(ncid)
      call nc_put_var_2d(ncid, v1, tt(:, :, 1))
      call nc_put_var_2d(ncid, v2, tt(:, :, 2))
      call nc_close(ncid)
   end subroutine write_tide_fields

   subroutine write_sss_target(path, nx, ny)
      !! A two-record SSS restoring target (x, y, time) on an nx x ny model grid, varying in both directions.
      character(len=*), intent(in) :: path
      integer, intent(in) :: nx, ny
      real(wp), allocatable :: tt(:, :, :)
      real(wp) :: x, y
      real(wp), parameter :: TWO_PI = 6.283185307179586_wp
      integer :: ncid, dx_, dy_, dt_, v1, v2, ierr, i, j

      allocate (tt(nx, ny, 2))
      do j = 1, ny
         do i = 1, nx
            x = real(i, wp)/real(nx, wp)
            y = real(j, wp)/real(ny, wp)
            tt(i, j, 1) = 34.0_wp + 1.5_wp*y + 0.4_wp*sin(TWO_PI*x)
            tt(i, j, 2) = tt(i, j, 1) + 0.3_wp*x - 0.2_wp*y
         end do
      end do
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "x", nx, dx_)
      call nc_def_dim(ncid, "y", ny, dy_)
      call nc_def_dim(ncid, "time", 2, dt_)
      call nc_def_var_3d(ncid, "salt", [dx_, dy_, dt_], v1)
      call rdb_def_var_1d(ncid, "time", dt_, v2)
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, v1, tt)
      call rdb_put_var_1d(ncid, v2, [0.0_wp, 86400.0_wp])
      call nc_close(ncid)
   end subroutine write_sss_target

   subroutine write_edge_file(path, n1, n2)
      !! `path`: ice along an edge of `n1 x n2` cells (one of them 1) for `[ocean.ice_obc]`, uneven along the edge, with
      !! records at 0, 4 h and 9 h and a last one far off (linear between).
      character(len=*), intent(in) :: path
      integer, intent(in) :: n1, n2
      real(wp) :: f(n1, n2, 4, 4)
      integer :: ncid, dx_, dy_, dt_, v(5), ierr, i, j, m

      do m = 1, 4
         do j = 1, n2
            do i = 1, n1
               f(i, j, m, 1) = 0.1_wp*real(modulo(3*max(i, j) + 2*m, 10), wp)
               f(i, j, m, 2) = f(i, j, m, 1)*(0.4_wp + 0.1_wp*real(max(i, j), wp) + 0.2_wp*real(m, wp))
               f(i, j, m, 3) = 0.1_wp*f(i, j, m, 1)
               f(i, j, m, 4) = -3.0_wp - 0.2_wp*real(max(i, j), wp) - real(m, wp)
            end do
         end do
      end do
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "x", n1, dx_)
      call nc_def_dim(ncid, "y", n2, dy_)
      call nc_def_dim(ncid, "time", 4, dt_)
      call nc_def_var_3d(ncid, "aice", [dx_, dy_, dt_], v(1))
      call nc_def_var_3d(ncid, "hi", [dx_, dy_, dt_], v(2))
      call nc_def_var_3d(ncid, "hs", [dx_, dy_, dt_], v(3))
      call nc_def_var_3d(ncid, "Tsfc", [dx_, dy_, dt_], v(4))
      call rdb_def_var_1d(ncid, "time", dt_, v(5))
      call nc_put_att(ncid, v(5), "units", "seconds since 0001-01-01 00:00:00")
      call nc_enddef(ncid)
      do m = 1, 4
         ierr = nf90_put_var(ncid, v(m), f(:, :, :, m))
      end do
      call rdb_put_var_1d(ncid, v(5), [0.0_wp, 14400.0_wp, 32400.0_wp, 1.0e7_wp])
      call nc_close(ncid)
   end subroutine write_edge_file

   subroutine write_sea_file(path, vel, n1, n2)
      !! `path`: the ocean along an edge of `n1 x n2` cells for `[ocean.obc_data]` on 6 levels, uneven along the edge,
      !! with depth and in time (records at 0, 4 h, 9 h and far off); the velocity `vel` changes sign with depth.
      character(len=*), intent(in) :: path, vel
      integer, intent(in) :: n1, n2
      real(wp), parameter :: ZS(6) = [0.0_wp, 25.0_wp, 100.0_wp, 400.0_wp, 900.0_wp, 1600.0_wp]
      real(wp) :: f(n1, n2, 6, 4, 3), eta(n1, n2, 4), p
      integer :: ncid, dx_, dy_, dz_, dt_, v(6), ierr, i, j, k, m

      do m = 1, 4
         do j = 1, n2
            do i = 1, n1
               p = 0.1_wp*real(modulo(3*max(i, j) + 2*m, 10), wp)
               eta(i, j, m) = 0.2_wp*p - 0.1_wp
               do k = 1, 6
                  f(i, j, k, m, 1) = 19.0_wp - 0.01_wp*min(ZS(k), 1500.0_wp) + p
                  f(i, j, k, m, 2) = 34.8_wp + 0.1_wp*p + 1.0e-4_wp*ZS(k)
                  f(i, j, k, m, 3) = 0.08_wp*(p - 0.4_wp) + 0.05_wp - 2.0e-4_wp*min(ZS(k), 500.0_wp)
               end do
            end do
         end do
      end do
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "x", n1, dx_)
      call nc_def_dim(ncid, "y", n2, dy_)
      call nc_def_dim(ncid, "depth", 6, dz_)
      call nc_def_dim(ncid, "time", 4, dt_)
      call nc_def_var_4d(ncid, "temp", [dx_, dy_, dz_, dt_], v(1))
      call nc_def_var_4d(ncid, "salt", [dx_, dy_, dz_, dt_], v(2))
      call nc_def_var_4d(ncid, vel, [dx_, dy_, dz_, dt_], v(3))
      call nc_def_var_3d(ncid, "ssh", [dx_, dy_, dt_], v(4))
      call rdb_def_var_1d(ncid, "depth", dz_, v(5))
      call rdb_def_var_1d(ncid, "time", dt_, v(6))
      call nc_enddef(ncid)
      do m = 1, 3
         ierr = nf90_put_var(ncid, v(m), f(:, :, :, :, m))
      end do
      ierr = nf90_put_var(ncid, v(4), eta)
      call rdb_put_var_1d(ncid, v(5), ZS)
      call rdb_put_var_1d(ncid, v(6), [0.0_wp, 14400.0_wp, 32400.0_wp, 1.0e7_wp])
      call nc_close(ncid)
   end subroutine write_sea_file

   subroutine write_fast_file(path, nx, ny, box)
      !! `path`: landfast input on an nx x ny grid, cells `box(:, b) = [i0, i1, j0, j1]`. `berg_lambda(x, y, time)`,
      !! one static field of icebergs that block half a 20 km cell, and `fast_frac(x, y, time)`: boxes 1 and 2, then 3 and
      !! 4 at 4 h, then 1 and 2 again at 9 h (linear between, so the flags change near steps 8 and 26).
      character(len=*), intent(in) :: path
      integer, intent(in) :: nx, ny, box(:, :)
      real(wp), allocatable :: lam(:, :, :), frac(:, :, :)
      integer :: ncid, dx_, dy_, dt_, v1, v2, v3, ierr, b, m

      allocate (lam(nx, ny, 4), frac(nx, ny, 4), source=0.0_wp)
      do b = 1, size(box, 2)
         lam(box(1, b):box(2, b), box(3, b):box(4, b), :) = 2.5e-5_wp
         do m = 1, 4
            if ((b <= 2) .eqv. (m /= 2)) frac(box(1, b):box(2, b), box(3, b):box(4, b), m) = 0.9_wp
         end do
      end do
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "x", nx, dx_)
      call nc_def_dim(ncid, "y", ny, dy_)
      call nc_def_dim(ncid, "time", 4, dt_)
      call nc_def_var_3d(ncid, "berg_lambda", [dx_, dy_, dt_], v1)
      call nc_def_var_3d(ncid, "fast_frac", [dx_, dy_, dt_], v2)
      call rdb_def_var_1d(ncid, "time", dt_, v3)
      call nc_put_att(ncid, v3, "units", "seconds since 0001-01-01 00:00:00")
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, v1, lam)
      ierr = nf90_put_var(ncid, v2, frac)
      call rdb_put_var_1d(ncid, v3, [0.0_wp, 14400.0_wp, 32400.0_wp, 1.0e7_wp])
      call nc_close(ncid)
   end subroutine write_fast_file

   subroutine write_dust_climatology(path, nx, ny)
      !! `path`: `SFe(x, y, time)` on an nx x ny model grid, 12 records stamped at mid-month of a 365-day year, each record 1.5 x the previous
      !! (the flux grows with time) and strongly non-uniform in both directions.
      integer, parameter :: MD(12) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
      character(len=*), intent(in) :: path
      integer, intent(in) :: nx, ny
      real(wp), allocatable :: v(:, :, :)
      real(wp) :: t_axis(12), x, y
      integer :: ncid, dx_, dy_, dt_, v1, v2, ierr, i, j, m

      allocate (v(nx, ny, 12))
      do m = 1, 12
         t_axis(m) = (real(sum(MD(1:m - 1)), wp) + 0.5_wp*real(MD(m), wp))*86400.0_wp
         do j = 1, ny
            do i = 1, nx
               x = real(i, wp)/real(nx, wp)
               y = real(j, wp)/real(ny, wp)
               v(i, j, m) = 1.0e-8_wp*1.5_wp**m*(0.2_wp + x**2*(1.0_wp - 0.6_wp*y) + 0.4_wp*abs(sin(7.0_wp*x + 3.0_wp*y)))
            end do
         end do
      end do
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "x", nx, dx_)
      call nc_def_dim(ncid, "y", ny, dy_)
      call nc_def_dim(ncid, "time", 12, dt_)
      call nc_def_var_3d(ncid, "SFe", [dx_, dy_, dt_], v1)
      call rdb_def_var_1d(ncid, "time", dt_, v2)
      call nc_put_att(ncid, v2, "units", "seconds since 0001-01-01 00:00:00")
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, v1, v)
      call rdb_put_var_1d(ncid, v2, t_axis)
      call nc_close(ncid)
   end subroutine write_dust_climatology

   subroutine write_slab_reference(path, nx, ny)
      !! `path`: `aslab_shf` and `aslab_evap` on an nx x ny model grid, records at 0 and 1 day, the second 2.5 x the first.
      character(len=*), intent(in) :: path
      integer, intent(in) :: nx, ny
      real(wp), allocatable :: f(:, :, :)
      real(wp) :: x, y
      integer :: ncid, dx_, dy_, dt_, v1, v2, v3, e1, e2, i, j

      allocate (f(nx, ny, 2))
      do j = 1, ny
         do i = 1, nx
            x = real(i, wp)/real(nx, wp)
            y = real(j, wp)/real(ny, wp)
            f(i, j, 1) = 60.0_wp*(0.2_wp + x**2*(1.0_wp - 0.6_wp*y) + 0.4_wp*abs(sin(7.0_wp*x + 3.0_wp*y)))
         end do
      end do
      f(:, :, 2) = 2.5_wp*f(:, :, 1)
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "x", nx, dx_)
      call nc_def_dim(ncid, "y", ny, dy_)
      call nc_def_dim(ncid, "time", 2, dt_)
      call nc_def_var_3d(ncid, "aslab_shf", [dx_, dy_, dt_], v1)
      call nc_def_var_3d(ncid, "aslab_evap", [dx_, dy_, dt_], v2)
      call rdb_def_var_1d(ncid, "time", dt_, v3)
      call nc_put_att(ncid, v3, "units", "seconds since 2000-06-21 00:00:00")
      call nc_enddef(ncid)
      e1 = nf90_put_var(ncid, v1, f)
      e2 = nf90_put_var(ncid, v2, 2.0e-7_wp*f)
      if (e1 /= 0 .or. e2 /= 0) error stop "write_slab_reference: write failed"
      call rdb_put_var_1d(ncid, v3, [0.0_wp, 86400.0_wp])
      call nc_close(ncid)
   end subroutine write_slab_reference

   subroutine write_runoff_file(path, nx, ny, pts, nfrozen, ramp)
      !! One static (two identical records) model-grid runoff file with `lrunoff` and `frunoff`
      !! (`ramp`: record 2 is 3 x record 1 and the time axis spans the run, `[0, 86400]` s):
      !! `pts(:, 1:2)` are the physical cell indices of the point sources, the first `nfrozen` of
      !! them frozen (`frunoff`), the others liquid.  Rates differ per point; zero elsewhere.
      character(len=*), intent(in) :: path
      integer, intent(in) :: nx, ny, nfrozen, pts(:, :)
      logical, intent(in), optional :: ramp
      real(wp), allocatable :: lr(:, :, :), fr(:, :, :)
      real(wp) :: tend
      integer :: ncid, dx_, dy_, dt_, v1, v2, v3, ierr, k

      allocate (lr(nx, ny, 2), fr(nx, ny, 2))
      lr = 0.0_wp
      fr = 0.0_wp
      do k = 1, size(pts, 1)
         if (k <= nfrozen) then
            fr(pts(k, 1), pts(k, 2), :) = 2.0e-3_wp*(1.0_wp + 0.25_wp*real(k, wp))
         else
            lr(pts(k, 1), pts(k, 2), :) = 3.0e-3_wp*(1.0_wp + 0.5_wp*real(k, wp))
         end if
      end do
      tend = 1.0e9_wp
      if (present(ramp)) then
         if (ramp) then
            lr(:, :, 2) = 3.0_wp*lr(:, :, 1)
            tend = 86400.0_wp
         end if
      end if
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "x", nx, dx_)
      call nc_def_dim(ncid, "y", ny, dy_)
      call nc_def_dim(ncid, "time", 2, dt_)
      call nc_def_var_3d(ncid, "lrunoff", [dx_, dy_, dt_], v1)
      call nc_def_var_3d(ncid, "frunoff", [dx_, dy_, dt_], v2)
      call rdb_def_var_1d(ncid, "time", dt_, v3)
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, v1, lr)
      ierr = nf90_put_var(ncid, v2, fr)
      call rdb_put_var_1d(ncid, v3, [0.0_wp, tend])
      call nc_close(ncid)
   end subroutine write_runoff_file

   subroutine write_runoff_files()
      !! The `runoff_mass` / `runoff_mass_fold` inputs.  Basin (26 x 18, island in the middle): frozen
      !! at (14,3) (a seam cell of every x split) and (4,10); liquid at (13,3), (7,3), (8,3), (4,9) and
      !! (20,16) -- both sides of the x seams (np 2: 13|14, np 4: 7|8) and of the y seam (9|10), on
      !! wet cells only.  Fold (30 x 24, fold row j = 24, mirror of column i is 31 - i): frozen at
      !! (16,24) (the mirror partner of the liquid (15,24), and the x seam of np 2 is 15|16) and
      !! (12,23); liquid at (15,24), (17,12), (8,12) and (9,12) (np 4: 8|9 seam).
      integer, parameter :: PB(7, 2) = reshape([14, 4, 13, 7, 8, 20, 4, 3, 10, 3, 3, 3, 16, 9], [7, 2])
      integer, parameter :: PF(6, 2) = reshape([16, 12, 15, 17, 8, 9, 24, 23, 24, 12, 12, 12], [6, 2])
      ! `runoff_river_fold`: PF plus liquid points on the periodic west/east wrap, (2,12) and (29,10) (within `nghost` of the wrap).
      integer, parameter :: PFW(8, 2) = reshape([16, 12, 15, 17, 8, 9, 2, 29, 24, 23, 24, 12, 12, 12, 12, 10], [8, 2])

      call write_runoff_file(RUNOFF_BASIN, NX_G, NY_G, PB, 2)
      call write_runoff_file(RUNOFF_BASIN_T, NX_G, NY_G, PB, 2, ramp=.true.)
      call write_runoff_file(RUNOFF_FOLD, 30, 24, PF, 2)
      call write_runoff_file(RUNOFF_FOLD_W, 30, 24, PFW, 2)
   end subroutine write_runoff_files

   subroutine write_draft_files()
      !! Ice drafts as ELEVATIONS (m, <= 0), dims (x, y, t). `DRAFT_FILE`: a shelf in the south-west
      !! whose thickness and calving front vary in both directions, with a grounded block on the 2x2
      !! corner. `DRAFT_FOLD_FILE`: a shelf over the last eight rows below the fold line; the draft
      !! on that line is mirror-symmetric (smooth across it) and turns asymmetric away from it, so an
      !! unfolded or wrongly mirrored ghost shows; plus an asymmetric grounded block. `DRAFT_ICECAV_FOLD_FILE`: a
      !! shelf over columns 1..10 of the last three rows only (the mirror columns are open), with a grounded block.
      integer, parameter :: NXF = 30, NYF = 24
      real(wp), parameter :: TWO_PI = 6.283185307179586_wp
      real(wp) :: d(NX_G, NY_G), df(NXF, NYF), dfi(NXF, NYF), th, r
      integer :: i, j

      do j = 1, NY_G
         do i = 1, NX_G
            d(i, j) = max(0.0_wp, 420.0_wp - 14.0_wp*real(i, wp) - 9.0_wp*real(j, wp) - 0.6_wp*real(i*j, wp))
         end do
      end do
      d(13:14, 9:10) = 990.0_wp
      do j = 1, NYF
         r = real(NYF, wp) + 0.5_wp - real(j, wp)
         do i = 1, NXF
            th = TWO_PI*(real(i, wp) - 0.5_wp)/real(NXF, wp)
            df(i, j) = max(0.0_wp, 300.0_wp + 40.0_wp*cos(th) - 35.0_wp*r + 5.0_wp*r*sin(th))
         end do
      end do
      df(12:13, 20:21) = 990.0_wp
      dfi = 0.0_wp
      do j = NYF - 2, NYF
         do i = 1, 10
            dfi(i, j) = 300.0_wp + 8.0_wp*real(i, wp) - 20.0_wp*real(NYF - j, wp)
         end do
      end do
      dfi(4:5, NYF - 1) = 990.0_wp
      call write_draft_file(DRAFT_FILE, -d)
      call write_draft_file(DRAFT_FOLD_FILE, -df)
      call write_draft_file(DRAFT_ICECAV_FOLD_FILE, -dfi)
   end subroutine write_draft_files

   subroutine write_draft_file(path, z)
      !! One static `(x, y, time)` draft file, variable `iceDraft`.
      character(len=*), intent(in) :: path
      real(wp), intent(in) :: z(:, :)
      integer :: ncid, dx_, dy_, dt_, vt, vz
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "x", size(z, 1), dx_)
      call nc_def_dim(ncid, "y", size(z, 2), dy_)
      call nc_def_dim(ncid, "time", 1, dt_)
      call rdb_def_var_1d(ncid, "time", dt_, vt)
      call nc_def_var_3d(ncid, "iceDraft", [dx_, dy_, dt_], vz)
      call nc_enddef(ncid)
      call rdb_put_var_1d(ncid, vt, [0.0_wp])
      if (nf90_put_var(ncid, vz, reshape(z, [size(z, 1), size(z, 2), 1])) /= 0) &
         error stop "write_draft_file: write failed"
      call nc_close(ncid)
   end subroutine write_draft_file

   subroutine write_atm_file(path, listname, tas0, huss0, nlon, nlat, rsds_time, bucket_s)
      !! One global lon-lat file (5 degrees, NT three-hourly records stamped at
      !! the interval centres over 2000-06-20..22 -- `sw_interp = 'coszen'` infers
      !! the averaging interval from the `rsds` axis and needs >= 3 -- all nine CMOR
      !! names) of spatially varying, east-west and north-south ASYMMETRIC
      !! prescribed atmospheric state (affine + sinusoid in lon/lat), plus
      !! the one-line filelist the input points at.
      character(len=*), intent(in) :: path, listname
      real(wp), intent(in) :: tas0, huss0
      integer, intent(in) :: nlon, nlat
      logical, intent(in), optional :: rsds_time
      real(wp), intent(in), optional :: bucket_s
         !! Record spacing in seconds (default 10800, three-hourly); the records stay stamped at
         !! the interval centres and cover the same three days.
         !! `rsds` also varies with the record and the longitude (a different shortwave in every
         !! 3-hour bucket).
      real(wp), parameter :: PI = 3.14159265358979323846_wp
      character(len=4), parameter :: VN(9) = [character(len=4) :: "tas", "huss", "uas", &
                                                                                       "vas", "psl", "rlds", "rsds", "prra", "prsn"]
      integer :: NT
      real(wp) :: lon(nlon), lat(nlat), lonb(2, nlon), latb(2, nlat), spacing
      real(wp), allocatable :: tax(:), f(:, :, :)
      real(wp) :: sx, sy, dlo, dla
      integer :: ncid, dlon_, dlat_, dbnd, dtim, vlon, vlat, vlonb, vlatb, vtim, vf(9)
      integer :: v, i, j, k, ierr, u

      spacing = 10800.0_wp
      if (present(bucket_s)) spacing = bucket_s
      NT = nint(3.0_wp*86400.0_wp/spacing)
      allocate (tax(NT), f(nlon, nlat, NT))
      dlo = 360.0_wp/real(nlon, wp)
      dla = 180.0_wp/real(nlat, wp)
      do i = 1, nlon
         lonb(1, i) = dlo*real(i - 1, wp)
         lonb(2, i) = dlo*real(i, wp)
         lon(i) = 0.5_wp*(lonb(1, i) + lonb(2, i))
      end do
      do j = 1, nlat
         latb(1, j) = -90.0_wp + dla*real(j - 1, wp)
         latb(2, j) = -90.0_wp + dla*real(j, wp)
         lat(j) = 0.5_wp*(latb(1, j) + latb(2, j))
      end do
      do k = 1, NT
         tax(k) = (real(k, wp) - 0.5_wp)*spacing/86400.0_wp
      end do
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "lon", nlon, dlon_)
      call nc_def_dim(ncid, "lat", nlat, dlat_)
      call nc_def_dim(ncid, "bnds", 2, dbnd)
      call nc_def_dim(ncid, "time", NT, dtim)
      call rdb_def_var_1d(ncid, "lon", dlon_, vlon)
      call rdb_def_var_1d(ncid, "lat", dlat_, vlat)
      call nc_def_var_2d(ncid, "lon_bnds", [dbnd, dlon_], vlonb)
      call nc_def_var_2d(ncid, "lat_bnds", [dbnd, dlat_], vlatb)
      call rdb_def_var_1d(ncid, "time", dtim, vtim)
      call nc_put_att(ncid, vtim, "units", "days since 2000-06-20 00:00:00")
      do v = 1, 9
         call nc_def_var_3d(ncid, trim(VN(v)), [dlon_, dlat_, dtim], vf(v))
      end do
      call nc_enddef(ncid)
      call rdb_put_var_1d(ncid, vlon, lon)
      call rdb_put_var_1d(ncid, vlat, lat)
      ierr = nf90_put_var(ncid, vlonb, lonb)
      ierr = nf90_put_var(ncid, vlatb, latb)
      call rdb_put_var_1d(ncid, vtim, tax)
      do v = 1, 9
         do k = 1, NT
            do j = 1, nlat
               do i = 1, nlon
                  sx = sin(2.0_wp*PI*lon(i)/37.0_wp + 0.3_wp)
                  sy = cos(2.0_wp*PI*lat(j)/29.0_wp - 0.5_wp)
                  select case (v)
                  case (1)
                     f(i, j, k) = tas0 + 4.0_wp*sx + 0.15_wp*(lat(j) - 20.0_wp) + &
                                  0.05_wp*tax(k)
                  case (2)
                     f(i, j, k) = huss0*(1.0_wp + 0.2_wp*sy + 0.1_wp*sx)
                  case (3)
                     f(i, j, k) = 6.0_wp + 4.0_wp*sx + 0.05_wp*(lat(j) - 20.0_wp)
                  case (4)
                     f(i, j, k) = -3.0_wp + 3.0_wp*sy + 0.04_wp*lon(i) + 0.02_wp*tax(k)
                  case (5)
                     f(i, j, k) = 1.01e5_wp - 300.0_wp*sx + 5.0_wp*lat(j)
                  case (6)
                     f(i, j, k) = 330.0_wp + 15.0_wp*sy + 20.0_wp*sx
                  case (7)
                     f(i, j, k) = 180.0_wp + 40.0_wp*sx*sy + 0.5_wp*lat(j)
                     if (present(rsds_time)) then
                        if (rsds_time) f(i, j, k) = f(i, j, k) + 45.0_wp*sin(0.9_wp*real(k, wp) + lon(i)/40.0_wp)
                     end if
                  case (8)
                     f(i, j, k) = 2.0e-5_wp*(1.0_wp + 0.5_wp*sx)
                  case default
                     f(i, j, k) = 1.0e-6_wp*(1.0_wp + 0.5_wp*sy)
                  end select
               end do
            end do
         end do
         ierr = nf90_put_var(ncid, vf(v), f)
      end do
      call nc_close(ncid)
      open (newunit=u, file=listname, status='replace', action='write')
      write (u, '(a)') trim(path)
      close (u)
   end subroutine write_atm_file
#endif

end program test_ocean_decomp_bitid_mpi
#else
program test_ocean_decomp_bitid_mpi
   implicit none
   write (*, '(a)') "test_ocean_decomp_bitid_mpi: skipped (RDB_ENABLE_MPI=OFF)"
end program test_ocean_decomp_bitid_mpi
#endif
