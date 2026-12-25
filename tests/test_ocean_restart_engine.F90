!! Bit-exact warm restart through the production engine path. `test_ocean_restart` builds its states
!! by hand and never runs `engine_setup`, so it cannot see what the configure chain does to a state
!! after the restart read. Three defects lived there, each making a 1/4-degree Southern Ocean resume
!! diverge from the run that wrote the checkpoint:
!! 1. the `pred_corr` carried viscous tendency (`hvisc%du_visc`/`dv_visc`) was not checkpointed, and
!!    the scratch attach zero-filled it;
!! 2. `configure_ocean_land_mask` reseeded land columns to uniform `H_VANISHED` instead of the
!!    carried layout;
!! 3. the init-time periodic wrap and the halo exchanges re-derived checkpointed ghosts, but the
!!    duplicated seam faces of `u` are not a pure function of the owned interior at a step boundary.
!!
!! Gate: engine A steps N_WRITE, writes a checkpoint, then steps N_AFTER more. Engine B resumes from
!! it and steps N_AFTER. Every restart-registry field (full local arrays, ghosts included, and the
!! registered scalars) and the carried surface forcing (`tau_x/tau_y`, `stress_mag`,
!! `Q_heat/Q_salt`) must be bitwise identical. Each step is `engine_step`, `engine_step_ice`,
!! `engine_step_finalize`.
!!
!! Variants (see the `select case`): land under `z_fixed` with a periodic seam and lateral
!! viscosity; sea ice with thermo, ITD, EVP and penetrating shortwave. With `dt_therm_ratio = 2` and
!! odd N_WRITE the checkpoint lands mid thermo window, so the restart must carry that window's ice
!! fluxes. Also GM + MEKE + VarMix, where MEKE reads `gm_src` and the last refresh's slopes and
!! KhTh; and the vertex kappa-shear closure, whose `kd_corner` must be allocated before the restart
!! read.
module test_ocean_restart_engine
   use, intrinsic :: iso_fortran_env, only: int64
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_ice, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_ocean_state, only: ocean_state_restart_write, ocean_state_build_restart_registry, &
                              ocean_state_restart_write_drop_field
   use rdb_ocean_restart, only: restart_registry_t
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_io_netcdf, only: nc_create_file, nc_close, nc_def_dim, nc_def_var_2d, &
                            nc_def_var_3d, nc_enddef, rdb_def_var_1d, rdb_put_var_1d, nc_put_att
   use netcdf, only: nf90_put_var
   use test_cice_synth_atm, only: write_synth_atm, remove_synth_atm
   implicit none
   private

   public :: collect_ocean_restart_engine_tests

   real(wp), parameter :: DT = 600.0_wp
   character(len=*), parameter :: FN = "test_ocean_restart_engine_rt.nc"
   character(len=*), parameter :: LOADS_RUNOFF = "rsw_loads_runoff.nc"
   character(len=*), parameter :: LOADS_SSS = "rsw_loads_sss.nc"
   character(len=*), parameter :: DUST_FILE = "rsw_dust.nc"
   character(len=*), parameter :: SLAB_REF_FILE = "rsw_slab_ref.nc"
   character(len=*), parameter :: ATM_FILE = "rsw_atm.nc"
   character(len=*), parameter :: ATM_LIST = "rsw_atm.list"
   character(len=*), parameter :: ATM_SW0_FILE = "rsw_atm_sw0.nc"
   character(len=*), parameter :: ATM_SW0_LIST = "rsw_atm_sw0.list"
   character(len=*), parameter :: CAVF_TAUX = "rsw_cavf_taux.nc", CAVF_LIQ = "rsw_cavf_liq.nc", &
                                  CAVF_FRZ = "rsw_cavf_frz.nc"
   integer, parameter :: MAXF = 160
   character(len=*), parameter :: NL = new_line("a")

   logical :: comm_inited = .false.

   type :: field_t
      character(len=64) :: tag = ""
      real(wp), allocatable :: a(:, :, :)
   end type field_t

   type :: snapshot_t
      !! Host copies of every registry field (full local extent; a scalar
      !! is a 1x1x1 array) plus the carried surface forcing.
      integer :: n = 0
      type(field_t) :: f(MAXF)
   end type snapshot_t

contains

   subroutine collect_ocean_restart_engine_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("restart_engine_bit_exact_island_periodic_zfixed", &
                               test_engine_bit_exact), &
                  new_unittest("restart_engine_bit_exact_sea_ice_periodic", &
                               test_engine_bit_exact_ice), &
                  new_unittest("restart_engine_bit_exact_sea_ice_periodic_ssp_rk2", &
                               test_engine_bit_exact_ice_ssp), &
                  new_unittest("restart_engine_bit_exact_sea_ice_components", &
                               test_engine_bit_exact_ice_components), &
                  new_unittest("restart_engine_bit_exact_sea_ice_components_bulk", &
                               test_engine_bit_exact_ice_components_bulk), &
                  new_unittest("restart_engine_bit_exact_sea_ice_components_bulk_cdyn", &
                               test_engine_bit_exact_ice_bulk_cdyn), &
                  new_unittest("restart_engine_bit_exact_sea_ice_components_bulk_freshwater", &
                               test_engine_bit_exact_fw), &
                  new_unittest("engine_freshwater_none_is_knob_absent", test_engine_fw_none_is_absent), &
                  new_unittest("engine_freshwater_virtual_composition_sis2", test_engine_fw_composition), &
                  new_unittest("restart_engine_bit_exact_cice_bulk_freshwater", test_engine_bit_exact_cice_fw), &
                  new_unittest("restart_engine_bit_exact_atm_slab", test_engine_bit_exact_atm_slab), &
                  new_unittest("restart_engine_bit_exact_cice_atm_slab", test_engine_bit_exact_cice_atm_slab), &
                  new_unittest("restart_engine_bit_exact_atm_slab_reference", test_engine_bit_exact_atm_slab_ref), &
                  new_unittest("restart_engine_atm_slab_from_older_file", test_engine_atm_slab_older_file), &
                  new_unittest("restart_engine_bit_exact_fw_mass_ratio1", test_engine_bit_exact_fw_mass_r1), &
                  new_unittest("restart_engine_bit_exact_fw_mass_ssp_rk2", test_engine_bit_exact_fw_mass_ssp), &
                  new_unittest("restart_engine_bit_exact_fw_mass_ratio2", test_engine_bit_exact_fw_mass_r2), &
                  new_unittest("restart_engine_bit_exact_fw_mass_deferred", test_engine_bit_exact_fw_mass_def), &
                  new_unittest("restart_engine_bit_exact_wombatlite_sink", test_engine_bit_exact_wl_sink), &
                  new_unittest("restart_engine_bit_exact_wombatlite_sink_deferred", test_engine_bit_exact_wl_sink_def), &
                  new_unittest("restart_engine_bit_exact_wombatlite_gasex", test_engine_bit_exact_wl_gasex), &
                  new_unittest("restart_engine_bit_exact_wombatlite_gasex_deferred", test_engine_bit_exact_wl_gasex_def), &
                  new_unittest("restart_engine_bit_exact_wombatlite_loads_deferred", test_engine_bit_exact_wl_loads_def), &
                  new_unittest("restart_engine_bit_exact_wombatlite_dust_deferred", test_engine_bit_exact_wl_dust_def), &
                  new_unittest("restart_engine_bit_exact_bulk_boundary_layer", &
                               test_engine_bit_exact_bulk_bl), &
                  new_unittest("restart_engine_old_checkpoint_stale_flux_ghosts_repaired", &
                               test_engine_old_checkpoint), &
                  new_unittest("engine_ice_enabled_icefree_shortwave_matches_ice_disabled", &
                               test_engine_icefree_sw), &
                  new_unittest("restart_engine_bit_exact_gm_meke_varmix_therm2", &
                               test_engine_bit_exact_gm), &
                  new_unittest("restart_engine_bit_exact_visc_rem_chain", &
                               test_engine_bit_exact_visc_rem), &
                  new_unittest("restart_engine_bit_exact_visc_rem_kshear_vertex", &
                               test_engine_bit_exact_visc_rem_kshear_vertex), &
                  new_unittest("restart_engine_bit_exact_bkgnd_profile", &
                               test_engine_bit_exact_bkgnd_profile), &
                  new_unittest("restart_engine_bkgnd_full_reseed_on_restart", &
                               test_engine_bkgnd_full_reseed_on_restart), &
                  new_unittest("restart_engine_cold_seeds_kv_without_checkpoint", &
                               test_engine_cold_seeds_kv_without_checkpoint), &
                  new_unittest("restart_engine_cavity_old_checkpoint_loads", &
                               test_engine_cavity_old_checkpoint_loads), &
                  new_unittest("restart_engine_bit_exact_cavity_melt_drag", &
                               test_engine_bit_exact_cavity_melt_drag), &
                  new_unittest("restart_engine_bit_exact_cavity_melt_only", &
                               test_engine_bit_exact_cavity_melt_only), &
                  new_unittest("restart_engine_bit_exact_cavity_therm2_window_end", &
                               test_engine_bit_exact_cavity_therm2_end), &
                  new_unittest("restart_engine_bit_exact_cavity_therm2_mid_window", &
                               test_engine_bit_exact_cavity_therm2_mid), &
                  new_unittest("restart_engine_bit_exact_cavity_melt_only_therm2", &
                               test_engine_bit_exact_cavity_melt_only_therm2), &
                  new_unittest("restart_engine_cavity_ustar_not_vacuous", &
                               test_engine_cavity_ustar_not_vacuous), &
                  new_unittest("restart_engine_bit_exact_cavity_mass", &
                               test_engine_bit_exact_cavity_mass), &
                  new_unittest("restart_engine_bit_exact_cavity_mass_uniform_open", &
                               test_engine_bit_exact_cavity_mass_uo), &
                  new_unittest("restart_engine_bit_exact_cavity_files_window_end", &
                               test_engine_bit_exact_cavity_files_end), &
                  new_unittest("restart_engine_bit_exact_cavity_files_mid_window", &
                               test_engine_bit_exact_cavity_files_mid), &
                  new_unittest("restart_engine_bit_exact_cavity_ustar", &
                               test_engine_bit_exact_cavity_ustar), &
                  new_unittest("restart_engine_bit_exact_cavity_ssp_rk2", &
                               test_engine_bit_exact_cavity_ssp), &
                  new_unittest("restart_engine_bit_exact_cavity_tdrag_sigma", &
                               test_engine_bit_exact_cavity_tdrag_sigma) &
                  ]
   end subroutine collect_ocean_restart_engine_tests

   subroutine ensure_comm()
      !! See `test_ocean_budget_periodic_sponge_serial::ensure_comm`.
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine ensure_comm

   recursive function case_nml(label) result(nml)
      !! The input of one variant (see the module docstring).
      character(len=*), intent(in) :: label
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      if (index(label, "cavity_") == 1) then
         nml = cavity_nml(label)
         return
      end if
      if (label == "wl_sink") then
         nml = wl_sink_nml(1, .true.)
         return
      end if
      if (label == "wl_sink_def") then
         nml = wl_sink_nml(4, .false.)
         return
      end if
      if (label == "wl_gasex") then
         nml = wl_gasex_nml(1, .true.)
         return
      end if
      if (label == "wl_gasex_def") then
         nml = wl_gasex_nml(4, .false.)
         return
      end if
      if (label == "wl_loads_def") then
         nml = wl_loads_nml(4, .false.)
         return
      end if
      if (label == "wl_dust_def") then
         nml = wl_dust_nml(4, .false.)
         return
      end if
      if (label == "fw_mass_atm_slab_ref") then
         nml = case_nml("fw_mass_atm_slab")//'flux_reference = "file"'//NL//'shf_ref_file = "'//SLAB_REF_FILE//'"'//NL// &
               'evap_ref_file = "'//SLAB_REF_FILE//'"'//NL
         return
      end if
      if (label == "fw_mass_atm_slab" .or. label == "cice_atm_slab") then
         ! The slab atmosphere on a ratio-2 case: its fluxes are per step while the interval means are open.
         if (label == "cice_atm_slab") then
            nml = case_nml("cice_bulk_fw")
         else
            ! 70 N: the synthetic air is 250 to 285 K there (it is far colder at the base case's 60 N).
            nml = swap(case_nml("fw_mass_r2"), "lat_south = 60.0", "lat_south = 70.0")
         end if
         nml = nml//"[ocean.atm_slab]"//NL//"enable = true"//NL//"height = 200.0"//NL//"wind_max = 100.0"//NL
         return
      end if
      select case (label)
      case ("island_periodic_zfixed")
         ! Periodic channel with an island, `z_fixed` (tanh) layers, wind,
         ! Smagorinsky + a Laplacian floor, KPP (default), `pred_corr`
         ! (default).
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 600.0"//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = 6"//NL// &
               "[tracer]"//NL// &
               "initial_temperature = 12.0"//NL// &
               "initial_salinity = 35.0"//NL// &
               "T_init_surface = 20.0"//NL// &
               "T_init_bottom = 4.0"//NL// &
               "[ocean.bt]"//NL// &
               "auto_n_inner = true"//NL// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               'lateral_closure = "smagorinsky"'//NL// &
               "smag_ah = true"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[grid]"//NL// &
               "nx = 24"//NL// &
               "ny = 16"//NL// &
               "nghost = 3"//NL// &
               "dx = 10000.0"//NL// &
               "dy = 10000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.08"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "z_fixed"'//NL// &
               'z_fixed_profile = "tanh"'//NL// &
               "z_fixed_dz_top = 20.0"//NL// &
               "z_fixed_tanh_center = 0.5"//NL// &
               "z_fixed_tanh_width = 0.25"//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "island"'//NL// &
               "max_depth = 1000.0"//NL// &
               "slope_scale = 0.25"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               "[output]"//NL// &
               "output_to_file = false"//NL
      case ("island_periodic_zfixed_visc_rem")
         ! PR-1: the SAME island/periodic/z_fixed/pred_corr case as
         ! `island_periodic_zfixed`, but with the visc_rem chain live
         ! (`implicit_drag` + `visc_rem_chain`) so
         ! `bt_work%visc_rem_u/v` holds NON-trivial values (not just the
         ! `source=1.0` init) at the checkpoint — the restart test that
         ! closes compat row `restart_visc_rem`.  Linear bed drag with
         ! `hbbl = 0` (no HBBL band — `implicit_drag` + `hbbl > 0` stays
         ! refused at configure).
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 600.0"//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = 6"//NL// &
               "[tracer]"//NL// &
               "initial_temperature = 12.0"//NL// &
               "initial_salinity = 35.0"//NL// &
               "T_init_surface = 20.0"//NL// &
               "T_init_bottom = 4.0"//NL// &
               "[ocean.bt]"//NL// &
               "auto_n_inner = true"//NL// &
               "visc_rem_chain = true"//NL// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               'lateral_closure = "smagorinsky"'//NL// &
               "smag_ah = true"//NL// &
               "[ocean.bdrag]"//NL// &
               'form = "linear"'//NL// &
               "r = 2.0e-4"//NL// &
               "hbbl = 0.0"//NL// &
               "bg_vel = 0.1"//NL// &
               "[ocean.vdiff]"//NL// &
               "implicit_drag = true"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[grid]"//NL// &
               "nx = 24"//NL// &
               "ny = 16"//NL// &
               "nghost = 3"//NL// &
               "dx = 10000.0"//NL// &
               "dy = 10000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.08"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "z_fixed"'//NL// &
               'z_fixed_profile = "tanh"'//NL// &
               "z_fixed_dz_top = 20.0"//NL// &
               "z_fixed_tanh_center = 0.5"//NL// &
               "z_fixed_tanh_width = 0.25"//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "island"'//NL// &
               "max_depth = 1000.0"//NL// &
               "slope_scale = 0.25"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               "[output]"//NL// &
               "output_to_file = false"//NL
      case ("seamount_periodic_zstar_visc_rem_kshear_vertex")
         ! c069 regression. A wind-driven channel over a seamount gives the vertex kappa-shear
         ! corner solve real shear, so `kd_corner` is non-trivial (a flat column leaves it at 0 warm
         ! or cold, which would pass for the wrong reason). `wind_stress_x = 2.0` pushes `kd_corner`
         ! above `kappa_trunc` by step 12.
         ! `visc_rem_precompute` reads `kd_corner` as the vertex Kv source on every stage, including
         ! a warm restart's first. `configure_ocean_kappa_shear` allocates it after the restart
         ! read, so the early knob-gated `init_vertex` call in `rdb_ocean_engine` must come first,
         ! or the first stage reads 0.
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 600.0"//NL// &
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
               'split_scheme = "pred_corr"'//NL// &
               "visc_rem_chain = true"//NL// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 10.0"//NL// &
               "[ocean.bdrag]"//NL// &
               'form = "quadratic"'//NL// &
               "cd = 0.003"//NL// &
               "hbbl = 0.0"//NL// &
               "bg_vel = 0.05"//NL// &
               "[ocean.vdiff]"//NL// &
               "implicit_drag = true"//NL// &
               "[ocean.kappa_shear]"//NL// &
               "enable = true"//NL// &
               "at_vertex = true"//NL// &
               "[ocean.vmix]"//NL// &
               "use_closure = true"//NL// &
               "use_kpp = false"//NL// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "q_heat = -60.0"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[grid]"//NL// &
               "nx = 24"//NL// &
               "ny = 16"//NL// &
               "nghost = 4"//NL// &
               "dx = 20000.0"//NL// &
               "dy = 20000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 2.0"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "zstar"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 2000.0"//NL// &
               "edge_depth = 1600.0"//NL// &
               "slope_scale = 80000.0"//NL// &
               "coriolis_beta = 2.0e-11"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               "[output]"//NL// &
               "output_to_file = false"//NL
      case ("island_periodic_zfixed_bkgnd")
         ! PR-2 review: the SAME island/periodic/z_fixed/pred_corr/
         ! visc_rem-chain case as `island_periodic_zfixed_visc_rem`
         ! (closed-BC: south/north = 'wall'), PLUS `[ocean.vmix]
         ! bkgnd_profile` (Bryan-Lewis) -- `kd_bg` is set ONLY by
         ! `vmix_seed_backgrounds`, so a warm restart that wrongly skips
         ! the FULL seed (the bug this case was added to catch: the
         ! first `reseed_arrays` fix skipped kt/ks/kd_bg too, not just
         ! kv) loses the background diffusivity entirely post-resume.
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 600.0"//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = 6"//NL// &
               "[tracer]"//NL// &
               "initial_temperature = 12.0"//NL// &
               "initial_salinity = 35.0"//NL// &
               "T_init_surface = 20.0"//NL// &
               "T_init_bottom = 4.0"//NL// &
               "[ocean.bt]"//NL// &
               "auto_n_inner = true"//NL// &
               "visc_rem_chain = true"//NL// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               'lateral_closure = "smagorinsky"'//NL// &
               "smag_ah = true"//NL// &
               "[ocean.bdrag]"//NL// &
               'form = "linear"'//NL// &
               "r = 2.0e-4"//NL// &
               "hbbl = 0.0"//NL// &
               "bg_vel = 0.1"//NL// &
               "[ocean.vdiff]"//NL// &
               "implicit_drag = true"//NL// &
               "[ocean.vmix]"//NL// &
               "bkgnd_profile = true"//NL// &
               "bkgnd_kd_sfc = 2.0e-5"//NL// &
               "bkgnd_kd_deep = 3.0e-4"//NL// &
               "bkgnd_z0 = 1500.0"//NL// &
               "pp81_kappa_bg = 4.0e-5"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[grid]"//NL// &
               "nx = 24"//NL// &
               "ny = 16"//NL// &
               "nghost = 3"//NL// &
               "dx = 10000.0"//NL// &
               "dy = 10000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.08"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "z_fixed"'//NL// &
               'z_fixed_profile = "tanh"'//NL// &
               "z_fixed_dz_top = 20.0"//NL// &
               "z_fixed_tanh_center = 0.5"//NL// &
               "z_fixed_tanh_width = 0.25"//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "island"'//NL// &
               "max_depth = 1000.0"//NL// &
               "slope_scale = 0.25"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               "[output]"//NL// &
               "output_to_file = false"//NL
      case ("sea_ice_periodic", "sea_ice_periodic_ssp_rk2", "sea_ice_components")
         ! The decomposition harness's sea-ice channel (cold, cooled,
         ! oblique wind over a seamount, 0.7 conc of 1 m ice), with the
         ! category transport, snowfall and a shortwave on top.  The
         ! column sits just above the liquidus so the ice survives the
         ! basal flux (see that harness's comment), the EVP stresses are
         ! live, and `cfl_trunc` is tight enough that the final clip fires.
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 600.0"//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = 4"//NL// &
               "[tracer]"//NL// &
               "initial_temperature = -1.83"//NL// &
               "initial_salinity = 34.0"//NL// &
               "T_init_surface = -1.82"//NL// &
               "T_init_bottom = -1.835"//NL// &
               "[ocean.bt]"//NL// &
               "auto_n_inner = true"//NL// &
               'split_scheme = "'//trim(merge("ssp_rk2  ", "pred_corr", label == "sea_ice_periodic_ssp_rk2"))//'"'//NL// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               'lateral_closure = "smagorinsky"'//NL// &
               "smag_ah = true"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[grid]"//NL// &
               "nx = 24"//NL// &
               "ny = 16"//NL// &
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
               "sw_down = 40.0"//NL// &
               "snowfall = 2.0e-5"//NL// &
               "dynamics = true"//NL// &
               "evp_sub_steps = 30"//NL// &
               "cfl_trunc = 0.01"//NL// &
               "project_ci = true"//NL// &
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
               'north = "wall"'//NL// &
               "[output]"//NL// &
               "output_to_file = false"//NL
         if (label == "sea_ice_components") then
            nml = nml//"[ocean.forcing]"//NL// &
                  "enable_components = true"//NL
         end if
      case ("bulk_bl_periodic")
         ! Bulk forcing + components + KPP under a cold dry atmosphere over a
         ! re-entrant 100 m basin on ten layers: the boundary layer is deeper
         ! than the top interface, so it reads the assembled `Q_heat` in the
         ! ghost columns (the seam-flux refresh's case).
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 600.0"//NL// &
               'start_date = "2000-06-21"'//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = 10"//NL// &
               "[ocean.bt]"//NL// &
               "auto_n_inner = true"//NL// &
               'split_scheme = "pred_corr"'//NL// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               'lateral_closure = "smagorinsky"'//NL// &
               "smag_ah = true"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[ocean.eos]"//NL// &
               'eos = "wright"'//NL// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "[ocean.forcing]"//NL// &
               "enable_components = true"//NL// &
               "[ocean.bulk_flux]"//NL// &
               "enable = true"//NL// &
               "n_iter = 5"//NL// &
               "z_wind = 10.0"//NL// &
               "z_ta = 10.0"//NL// &
               "[tracer]"//NL// &
               "initial_temperature = 12.0"//NL// &
               "initial_salinity = 35.0"//NL// &
               "T_init_surface = 20.0"//NL// &
               "T_init_bottom = 19.0"//NL// &
               atm_group(ATM_LIST)// &
               "[grid]"//NL// &
               "nx = 16"//NL// &
               "ny = 8"//NL// &
               "nghost = 3"//NL// &
               "dx = 22.5"//NL// &
               "dy = 1.0"//NL// &
               "[ocean.grid]"//NL// &
               'grid_config = "spherical"'//NL// &
               "lon_west = 0.0"//NL// &
               "lat_south = 30.0"//NL// &
               "rad_earth = 6.371e6"//NL// &
               'coriolis_scheme = "planetary"'//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               "max_depth = 100.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               "[output]"//NL// &
               "output_to_file = false"//NL
      case ("sea_ice_components_bulk", "sea_ice_components_bulk_fw", "sea_ice_components_bulk_none", &
            "sea_ice_components_bulk_fw_ratio1", "sea_ice_components_bulk_cdyn")
         ! Ice + components + the atmosphere-driven bulk forcing: the path on
         ! which the ice couplers used to overwrite the bulk consumer's
         ! open-water `q_sw` (the decomposition harness's `bulk_flux_ice`,
         ! on one rank).  The transmitted shortwave, the open-water
         ! shortwave and the brine/heat components are all live, and the
         ! checkpoint lands mid thermo window.
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 600.0"//NL// &
               'start_date = "2000-06-21"'//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = 4"//NL// &
               "[ocean.bt]"//NL// &
               "auto_n_inner = true"//NL// &
               'split_scheme = "pred_corr"'//NL// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               'lateral_closure = "smagorinsky"'//NL// &
               "smag_ah = true"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[ocean.eos]"//NL// &
               'eos = "wright"'//NL// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "[ocean.forcing]"//NL// &
               "enable_components = true"//NL// &
               "[ocean.bulk_flux]"//NL// &
               "enable = true"//NL// &
               "n_iter = 5"//NL// &
               "z_wind = 10.0"//NL// &
               "z_ta = 10.0"//NL// &
               "[tracer]"//NL// &
               "initial_temperature = -1.83"//NL// &
               "initial_salinity = 34.0"//NL// &
               "T_init_surface = -1.82"//NL// &
               "T_init_bottom = -1.835"//NL// &
               atm_group(ATM_LIST)// &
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
               "conc = 0.7"//NL// &
               "[grid]"//NL// &
               "nx = 24"//NL// &
               "ny = 16"//NL// &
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
               "slope_scale = 300000.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               "[output]"//NL// &
               "output_to_file = false"//NL
         if (label == "sea_ice_components_bulk_cdyn") then
            nml = nml//"[ocean.ice_dyn]"//NL// &
                  'dyn_scheme = "cice_c"'//NL// &
                  "ndte = 40"//NL// &
                  "[ocean.ice_ridge]"//NL// &
                  "kstrength = 0"//NL
         end if
      case ("cice_bulk_fw")
         ! The CICE-port ice under the prescribed atmosphere with `freshwater = 'virtual'`, thermo every
         ! second step: the checkpoint lands mid window, where the window mean of `fresh` carries the
         ! rain-through term the hook keeps under the knob.
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 600.0"//NL// &
               'start_date = "2000-01-01"'//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = 3"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[tracer]"//NL// &
               "initial_temperature = -1.0"//NL// &
               "initial_salinity = 34.0"//NL// &
               "T_init_surface = -1.0"//NL// &
               "T_init_bottom = -1.0"//NL// &
               "[ocean.bt]"//NL// &
               "auto_n_inner = true"//NL// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               "[grid]"//NL// &
               "nx = 12"//NL// &
               "ny = 10"//NL// &
               "nghost = 3"//NL// &
               "dx = 0.25"//NL// &
               "dy = 0.25"//NL// &
               "[ocean.grid]"//NL// &
               'grid_config = "spherical"'//NL// &
               "lon_west = 20.0"//NL// &
               "lat_south = 70.0"//NL// &
               "rad_earth = 6.371e6"//NL// &
               'coriolis_scheme = "planetary"'//NL// &
               "[physics]"//NL// &
               "wind_stress_x = 0.0"//NL// &
               "wind_stress_y = 0.0"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "flat"'//NL// &
               "max_depth = 100.0"//NL// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "[ocean.forcing]"//NL// &
               "enable_components = true"//NL// &
               'freshwater = "virtual"'//NL// &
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
               'advection = "upwind"'//NL// &
               "ndte = 40"//NL// &
               "[ocean.ice_ic]"//NL// &
               'conc_config = "uniform"'//NL// &
               "h_ice = 1.0"//NL// &
               "conc = 0.6"//NL// &
               "h_snow = 0.1"//NL// &
               "t_ice = -8.0"//NL// &
               "[ocean.atm_forcing]"//NL// &
               "enable = true"//NL// &
               'sw_interp = "linear"'//NL// &
               'fluxes_regrid = "bilinear"'//NL// &
               'time_mode = "interannual"'//NL// &
               "wind_relative = false"//NL// &
               'filelist_tas = "rsw_cice_atm.txt"'//NL// &
               'filelist_huss = "rsw_cice_atm.txt"'//NL// &
               'filelist_uas = "rsw_cice_atm.txt"'//NL// &
               'filelist_vas = "rsw_cice_atm.txt"'//NL// &
               'filelist_psl = "rsw_cice_atm.txt"'//NL// &
               'filelist_rlds = "rsw_cice_atm.txt"'//NL// &
               'filelist_rsds = "rsw_cice_atm.txt"'//NL// &
               'filelist_prra = "rsw_cice_atm.txt"'//NL// &
               'filelist_prsn = "rsw_cice_atm.txt"'//NL// &
               "[ocean.bulk_flux]"//NL// &
               "enable = true"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               "[output]"//NL// &
               "output_to_file = false"//NL
      case ("fw_mass_r1", "fw_mass_ssp", "fw_mass_r2", "fw_mass_def")
         ! Real fresh-water MASS (`freshwater = 'mass'`) under the prescribed atmosphere, no ice: rain,
         ! snow and evaporation move real volume.  `_r1` = every step a thermo step (pred_corr), `_ssp` =
         ! ssp_rk2, `_r2` = `dt_therm_ratio = 2` in-stage, `_def` = the deferred order (`diabatic_first
         ! = .false.`, pred_corr).  The checkpoint of the ratio-2 cases lands mid thermo interval, where
         ! the assembled `fw_net` / `Q_salt_tracer` snapshot is pending and must come out of the registry.
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 600.0"//NL// &
               'start_date = "2000-01-01"'//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = 3"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[tracer]"//NL// &
               "initial_temperature = 4.0"//NL// &
               "initial_salinity = 34.0"//NL// &
               "T_init_surface = 5.0"//NL// &
               "T_init_bottom = 3.0"//NL// &
               "[ocean.bt]"//NL// &
               "auto_n_inner = true"//NL// &
               'split_scheme = "'//merge("ssp_rk2  ", "pred_corr", label == "fw_mass_ssp")//'"'//NL// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               "[grid]"//NL// &
               "nx = 12"//NL// &
               "ny = 10"//NL// &
               "nghost = 3"//NL// &
               "dx = 0.25"//NL// &
               "dy = 0.25"//NL// &
               "[ocean.grid]"//NL// &
               'grid_config = "spherical"'//NL// &
               "lon_west = 20.0"//NL// &
               "lat_south = 60.0"//NL// &
               "rad_earth = 6.371e6"//NL// &
               'coriolis_scheme = "planetary"'//NL// &
               "[physics]"//NL// &
               "wind_stress_x = 0.0"//NL// &
               "wind_stress_y = 0.0"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "sigma"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "flat"'//NL// &
               "max_depth = 100.0"//NL// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "[ocean.forcing]"//NL// &
               "enable_components = true"//NL// &
               'freshwater = "mass"'//NL// &
               "[ocean.atm_forcing]"//NL// &
               "enable = true"//NL// &
               'sw_interp = "linear"'//NL// &
               'fluxes_regrid = "bilinear"'//NL// &
               'time_mode = "interannual"'//NL// &
               "wind_relative = false"//NL// &
               'filelist_tas = "rsw_cice_atm.txt"'//NL// &
               'filelist_huss = "rsw_cice_atm.txt"'//NL// &
               'filelist_uas = "rsw_cice_atm.txt"'//NL// &
               'filelist_vas = "rsw_cice_atm.txt"'//NL// &
               'filelist_psl = "rsw_cice_atm.txt"'//NL// &
               'filelist_rlds = "rsw_cice_atm.txt"'//NL// &
               'filelist_rsds = "rsw_cice_atm.txt"'//NL// &
               'filelist_prra = "rsw_cice_atm.txt"'//NL// &
               'filelist_prsn = "rsw_cice_atm.txt"'//NL// &
               "[ocean.bulk_flux]"//NL// &
               "enable = true"//NL// &
               "[ocean.bc]"//NL// &
               'west = "wall"'//NL// &
               'east = "wall"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               "[output]"//NL// &
               "output_to_file = false"//NL
         if (label == "fw_mass_r2") nml = nml//"[ocean.vmix]"//NL// &
                                          "dt_therm_ratio = 2"//NL
         if (label == "fw_mass_def") nml = nml//"[ocean.vmix]"//NL// &
                                           "dt_therm_ratio = 2"//NL// &
                                           "diabatic_first = false"//NL
      case ("gm_meke_varmix_therm2")
         ! Stratified seamount on z* with GM + MEKE + VarMix (the compat
         ! matrix's `gm_meke` overlay), thermo every second step.
         nml = "[sim]"//NL// &
               'sim_type = "ocean"'//NL// &
               "[time]"//NL// &
               "t_end = 86400.0"//NL// &
               "dt_fixed = 600.0"//NL// &
               "[nonhydrostatic]"//NL// &
               "nz_layers = 6"//NL// &
               "[tracer]"//NL// &
               "initial_temperature = 12.0"//NL// &
               "initial_salinity = 35.0"//NL// &
               "T_init_surface = 20.0"//NL// &
               "T_init_bottom = 4.0"//NL// &
               "[ocean.bt]"//NL// &
               "auto_n_inner = true"//NL// &
               "[ocean.hvisc]"//NL// &
               "nu_h = 200.0"//NL// &
               "[ocean.diag]"//NL// &
               "enabled = false"//NL// &
               "[grid]"//NL// &
               "nx = 24"//NL// &
               "ny = 16"//NL// &
               "nghost = 3"//NL// &
               "dx = 10000.0"//NL// &
               "dy = 10000.0"//NL// &
               "[physics]"//NL// &
               "coriolis_f = 1.0e-4"//NL// &
               "wind_stress_x = 0.08"//NL// &
               "[vcoord]"//NL// &
               'vcoord_type = "zstar"'//NL// &
               "[ocean.topo]"//NL// &
               'topo_config = "seamount"'//NL// &
               "max_depth = 1000.0"//NL// &
               "edge_depth = 800.0"//NL// &
               "slope_scale = 40000.0"//NL// &
               "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL// &
               "[ocean.vmix]"//NL// &
               "dt_therm_ratio = 2"//NL// &
               "[ocean.slopes]"//NL// &
               "enable = true"//NL// &
               "[ocean.gm]"//NL// &
               "enable = true"//NL// &
               "khth = 500.0"//NL// &
               "[ocean.meke]"//NL// &
               "enable = true"//NL// &
               "gmcoeff = 0.15"//NL// &
               "khcoeff = 1.0"//NL// &
               "damping = 1.0e-6"//NL// &
               "[ocean.wavespeed]"//NL// &
               "enable = true"//NL// &
               "[ocean.varmix]"//NL// &
               "enable = true"//NL// &
               "use_visbeck = true"//NL// &
               "khth_slope_cff = 0.1"//NL// &
               "khtr_slope_cff = 0.1"//NL// &
               "visbeck_l_scale = 3.0e4"//NL// &
               "khth_max = 2000.0"//NL// &
               "khtr_max = 2000.0"//NL// &
               "[ocean.bc]"//NL// &
               'west = "periodic"'//NL// &
               'east = "periodic"'//NL// &
               'south = "wall"'//NL// &
               'north = "wall"'//NL// &
               "[output]"//NL// &
               "output_to_file = false"//NL
      case default
         error stop "test_ocean_restart_engine: unknown case"
      end select
      ! The fresh-water variants of the bulk case: the same input with the knob set.
      select case (label)
      case ("sea_ice_components_bulk_fw", "sea_ice_components_bulk_fw_ratio1")
         nml = swap(nml, "[ocean.forcing]"//new_line("a")// &
                    "enable_components = true"//new_line("a"), &
                    "[ocean.forcing]"//new_line("a")// &
                    "enable_components = true"//new_line("a")// &
                    'freshwater = "virtual"'//new_line("a"))
      case ("sea_ice_components_bulk_none")
         nml = swap(nml, "[ocean.forcing]"//new_line("a")// &
                    "enable_components = true"//new_line("a"), &
                    "[ocean.forcing]"//new_line("a")// &
                    "enable_components = true"//new_line("a")// &
                    'freshwater = "none"'//new_line("a"))
      end select
      if (label == "sea_ice_components_bulk_fw_ratio1") nml = swap(nml, "dt_therm_ratio = 2", "dt_therm_ratio = 1")
   end function case_nml

   function swap(s, a, b) result(r)
      !! `s` with the first `a` replaced by `b` (error stop when absent).
      character(len=*), intent(in) :: s, a, b
      character(len=:), allocatable :: r
      integer :: p
      p = index(s, a)
      if (p == 0) error stop "test_ocean_restart_engine: swap pattern absent"
      r = s(1:p - 1)//b//s(p + len(a):)
   end function swap

   function wl_gasex_nml(therm, dfirst) result(nml)
      !! The `wl_sink` basin with the air-sea gas exchange in place of the sinking: a constant 9 m s-1 wind and an air
      !! CO2 of 1200 ppm so the flux is a strong uptake. The surface `alpha` / `csurf` are re-derived at every source call;
      !! what is carried is the running mean of the thermo window (`wl_gx_acc_*`, `wl_gx_n`, `wl_gx_t`, registered
      !! optional), so a checkpoint inside an interval must resume the same window and the same run.
      integer, intent(in) :: therm
      logical, intent(in) :: dfirst
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")

      nml = swap(wl_sink_nml(therm, dfirst), "sinking = true"//NL, &
                 "gas_exchange = true"//NL//"wind_const = 9.0"//NL//"xco2 = 1.2e-3"//NL)
   end function wl_gasex_nml

   function wl_dust_nml(therm, dfirst) result(nml)
      !! The `wl_sink` basin (z*, sinking on) with the dust iron of a monthly file read in calendar-year mode from
      !! `start_date = 2000-02-14`, which lies between the January and February records, so the flux varies in time and
      !! the window mean differs from the closing step's sample. What is carried is the running mean of the dust flux over
      !! the thermo window (`wl_dust_acc`, `wl_dust_n`, `wl_dust_t`, registered optional); the blended field is rewritten by
      !! every step before it is read, and the reader is a pure function of the time.
      integer, intent(in) :: therm
      logical, intent(in) :: dfirst
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")

      nml = swap(wl_sink_nml(therm, dfirst), "sinking = true"//NL, &
                 "sinking = true"//NL//'dust_file = "'//DUST_FILE//'"'//NL//"dust_factor = 2.0"//NL)
      nml = swap(nml, "[time]"//NL, "[time]"//NL//'start_date = "2000-02-14"'//NL)
   end function wl_dust_nml

   subroutine write_dust_file_rt()
      !! `SFe` (12 monthly records stamped at mid-month of a 365-day year, each cell different, each record 1.5 x the
      !! previous so the flux grows between them) for the 24 x 16 basin of `wl_dust_nml`.
      integer, parameter :: NX = 24, NY = 16
      integer, parameter :: MD(12) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
      real(wp) :: v(NX, NY, 12), t_axis(12)
      integer :: ncid, dx_, dy_, dt_, v1, v2, i, j, m, ierr

      do m = 1, 12
         t_axis(m) = (real(sum(MD(1:m - 1)), wp) + 0.5_wp*real(MD(m), wp))*86400.0_wp
         do j = 1, NY
            do i = 1, NX
               v(i, j, m) = 1.0e-8_wp*1.5_wp**m*(1.0_wp + 0.5_wp*real(mod(3*i + 5*j, 7), wp)/7.0_wp)
            end do
         end do
      end do
      call nc_create_file(DUST_FILE, ncid)
      call nc_def_dim(ncid, "x", NX, dx_)
      call nc_def_dim(ncid, "y", NY, dy_)
      call nc_def_dim(ncid, "time", 12, dt_)
      call nc_def_var_3d(ncid, "SFe", [dx_, dy_, dt_], v1)
      call rdb_def_var_1d(ncid, "time", dt_, v2)
      call nc_put_att(ncid, v2, "units", "seconds since 0001-01-01 00:00:00")
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, v1, v)
      call rdb_put_var_1d(ncid, v2, t_axis)
      call nc_close(ncid)
   end subroutine write_dust_file_rt

   function wl_loads_nml(therm, dfirst) result(nml)
      !! The `wl_sink` basin (sigma here) with real fresh-water mass, a time-varying liquid-runoff file (record 2 is 3 x record 1 over the run, so the
      !! window mean differs from the closing step's sample) and file SSS
      !! restoring (net-zero), the runoff loads and the virtual fluxes in place of the sinking. What is carried is the
      !! running mean of the runoff over the thermo window (`wl_ld_acc_lr`, `wl_ld_n`, `wl_ld_t`, registered
      !! optional); the exported restoring flux is rewritten by every restoring apply before the source reads it.
      integer, intent(in) :: therm
      logical, intent(in) :: dfirst
      character(len=:), allocatable :: nml

      nml = swap(wl_sink_nml(therm, dfirst), "sinking = true"//NL, &
                 "runoff_loads = true"//NL//"virtual_flux = true"//NL)
      nml = swap(nml, "[ocean.thermo]"//NL, "[ocean.thermo]"//NL//"enable_thermodynamics = true"//NL)
      nml = swap(nml, "enable_components = true"//NL, "enable_components = true"//NL//'freshwater = "mass"'//NL)
      nml = swap(nml, 'vcoord_type = "zstar"', 'vcoord_type = "sigma"')
      nml = nml// &
            "[ocean.dataovr]"//NL// &
            "enable = true"//NL// &
            'time_mode = "linear"'//NL// &
            'lrunoff_file = "'//LOADS_RUNOFF//'"'//NL// &
            'lrunoff_var = "lrunoff"'//NL// &
            "[ocean.restore]"//NL// &
            "enable_restore_salt = true"//NL// &
            "piston_s = 0.5"//NL// &
            'sss_file = "'//LOADS_SSS//'"'//NL// &
            'sss_var = "salt"'//NL// &
            "sss_as_sflux = true"//NL// &
            "sss_adjust_net_zero = true"//NL
   end function wl_loads_nml

   subroutine write_loads_files()
      !! The runoff (liquid, five wet cells, record 2 = 3 x record 1 at t = 6000 s: linear in time over the 10-step run) and salinity-target files of `wl_loads_nml` for its
      !! 24 x 16 basin.
      integer, parameter :: NX = 24, NY = 16
      real(wp) :: lr(NX, NY, 2), tt(NX, NY, 2)
      integer :: ncid, dx_, dy_, dt_, v1, v2, i, j, ierr

      lr = 0.0_wp
      lr(4, 3, 1) = 4.0e-3_wp
      lr(5, 12, 1) = 2.5e-3_wp
      lr(20, 14, 1) = 6.0e-3_wp
      lr(21, 4, 1) = 3.0e-3_wp
      lr(10, 15, 1) = 1.5e-3_wp
      lr(:, :, 2) = 3.0_wp*lr(:, :, 1)
      call nc_create_file(LOADS_RUNOFF, ncid)
      call nc_def_dim(ncid, "x", NX, dx_)
      call nc_def_dim(ncid, "y", NY, dy_)
      call nc_def_dim(ncid, "time", 2, dt_)
      call nc_def_var_3d(ncid, "lrunoff", [dx_, dy_, dt_], v1)
      call rdb_def_var_1d(ncid, "time", dt_, v2)
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, v1, lr)
      call rdb_put_var_1d(ncid, v2, [0.0_wp, 6000.0_wp])
      call nc_close(ncid)
      do j = 1, NY
         do i = 1, NX
            tt(i, j, 1) = 34.0_wp + 1.5_wp*real(j, wp)/real(NY, wp) + 0.4_wp*real(mod(i, 5), wp)/5.0_wp
            tt(i, j, 2) = tt(i, j, 1) + 0.3_wp*real(i, wp)/real(NX, wp)
         end do
      end do
      call nc_create_file(LOADS_SSS, ncid)
      call nc_def_dim(ncid, "x", NX, dx_)
      call nc_def_dim(ncid, "y", NY, dy_)
      call nc_def_dim(ncid, "time", 2, dt_)
      call nc_def_var_3d(ncid, "salt", [dx_, dy_, dt_], v1)
      call rdb_def_var_1d(ncid, "time", dt_, v2)
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, v1, tt)
      call rdb_put_var_1d(ncid, v2, [0.0_wp, 86400.0_wp])
      call nc_close(ncid)
   end subroutine write_loads_files

   subroutine remove_loads_files()
      integer :: u, ios

      open (newunit=u, file=LOADS_RUNOFF, status="old", iostat=ios)
      if (ios == 0) close (u, status="delete")
      open (newunit=u, file=LOADS_SSS, status="old", iostat=ios)
      if (ios == 0) close (u, status="delete")
   end subroutine remove_loads_files

   function wl_sink_nml(therm, dfirst) result(nml)
      !! A closed island basin (z*, with beds shallower than the nominal stack), WOMBAT-lite sources and
      !! sinking on, dark, realistic uniform pools, `ic_uniform_*_sediment`, no nitrogen fixation.
      integer, intent(in) :: therm
      logical, intent(in) :: dfirst
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=16) :: ts

      write (ts, '(i0)') therm
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 86400.0"//NL// &
            "dt_fixed = 600.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 6"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = 12.0"//NL// &
            "initial_salinity = 35.0"//NL// &
            "T_init_surface = 20.0"//NL// &
            "T_init_bottom = 4.0"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.vmix]"//NL// &
            "dt_therm_ratio = "//trim(ts)//NL// &
            trim(merge("                       ", "diabatic_first = false"//NL, dfirst))// &
            "[ocean.thermo]"//NL// &
            'sw_source = "q_sw"'//NL// &
            "[ocean.forcing]"//NL// &
            "enable_components = true"//NL// &
            "[ocean.wombatlite]"//NL// &
            "enable = true"//NL// &
            "sources = true"//NL// &
            "sinking = true"//NL// &
            "do_nitrogen_fixation = false"//NL// &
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
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[grid]"//NL// &
            "nx = 24"//NL// &
            "ny = 16"//NL// &
            "nghost = 3"//NL// &
            "dx = 10000.0"//NL// &
            "dy = 10000.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = 1.0e-4"//NL// &
            "wind_stress_x = 0.08"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "zstar"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "island"'//NL// &
            "max_depth = 1000.0"//NL// &
            "slope_scale = 0.25"//NL// &
            "[ocean.bc]"//NL// &
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function wl_sink_nml

   function cavity_nml(label) result(nml)
      !! Ice-shelf cavity with basal melt (optionally top drag) over a seamount, in a closed basin,
      !! with `enable_components`: the engine-driven cavity inputs of the cavity engine tests. The
      !! label selects the variant by substring: `zfixed` is z_fixed (no KPP, 8 fixed-z layers, top
      !! drag on); otherwise sigma with the default KPP and 4 layers. `tdrag` is top drag on a sigma
      !! cavity. `ustar` is sigma with 16 thin layers and a large tidal friction velocity
      !! (`u_tide = 0.2`), so the under-ice KPP boundary layer is active. `therm2` is
      !! `dt_therm_ratio = 2`, `ssp` is `ssp_rk2` (else `pred_corr`), `mass` is
      !! `freshwater = 'mass'`, and `_uo` is `volume_compensation = 'uniform_open_ocean'`. `files` adds
      !! the wind and runoff files of `write_cavity_files`.
      character(len=*), intent(in) :: label
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=:), allocatable :: vc, nzl, cav, vm, td, bt, melt_extra, vk, frc
      logical :: zfixed, top_drag
      zfixed = index(label, "zfixed") > 0
      top_drag = zfixed .or. index(label, "tdrag") > 0
      vk = ""
      melt_extra = ""
      if (zfixed) then
         nzl = "8"
         vc = "[vcoord]"//NL// &
              'vcoord_type = "z_fixed"'//NL// &
              "zfixed_closed_faces = true"//NL
         cav = "h_min_cavity = 250.0"//NL
         vk = "use_kpp = false"//NL//"pp81_nu0 = 0.0"//NL//"pp81_nu_bg = 1.0e-3"//NL//"pp81_kappa_bg = 5.0e-5"//NL
      else
         nzl = "4"
         if (index(label, "ustar") > 0) then
            nzl = "16"
            melt_extra = "u_tide = 0.2"//NL
         end if
         vc = "[vcoord]"//NL// &
              'vcoord_type = "sigma"'//NL
         cav = "h_min_cavity = 100.0"//NL
      end if
      if (index(label, "therm2") > 0) then
         vk = vk//"dt_therm_ratio = 2"//NL
      end if
      vm = ""
      if (len(vk) > 0) vm = "[ocean.vmix]"//NL//vk
      if (index(label, "mass") > 0) melt_extra = melt_extra//'freshwater = "mass"'//NL
      if (index(label, "_uo") > 0) melt_extra = melt_extra//'volume_compensation = "uniform_open_ocean"'//NL
      bt = "[ocean.bt]"//NL// &
           "auto_n_inner = true"//NL// &
           'split_scheme = "pred_corr"'//NL
      if (index(label, "ssp") > 0) bt = "[ocean.bt]"//NL// &
                                        "auto_n_inner = true"//NL// &
                                        'split_scheme = "ssp_rk2"'//NL
      td = ""
      if (top_drag) td = "[ocean.tdrag]"//NL// &
                         "enable = true"//NL// &
                         'form = "quadratic"'//NL// &
                         "cd = 2.5e-3"//NL
      frc = ""
      if (index(label, "files") > 0) frc = 'freshwater = "virtual"'//NL//"[ocean.dataovr]"//NL// &
                                           "enable = true"//NL// &
                                           'tau_x_file = "'//CAVF_TAUX//'"'//NL//'tau_x_var = "field"'//NL// &
                                           'lrunoff_file = "'//CAVF_LIQ//'"'//NL//'lrunoff_var = "field"'//NL// &
                                           'frunoff_file = "'//CAVF_FRZ//'"'//NL//'frunoff_var = "field"'//NL
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 86400.0"//NL// &
            "dt_fixed = 600.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = "//nzl//NL// &
            "[tracer]"//NL// &
            "initial_salinity = 34.5"//NL// &
            "T_init_surface = 3.0"//NL// &
            "T_init_bottom = 1.0"//NL// &
            bt// &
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
            "[ocean.topo]"//NL// &
            'topo_config = "seamount"'//NL// &
            "max_depth = 1000.0"//NL// &
            "edge_depth = 400.0"//NL// &
            "slope_scale = 80000.0"//NL// &
            'wind_config = "constant"'//NL// &
            "taux_magnitude = 0.05"//NL// &
            "[ocean.cavity_dyn]"//NL// &
            "enable = true"//NL// &
            'draft_config = "linear"'//NL// &
            "draft_depth = 500.0"//NL// &
            "draft_slope = -4.0e-4"//NL// &
            "draft_x0 = 0.0"//NL// &
            "draft_x1 = 380000.0"//NL// &
            "draft_y1 = 260000.0"//NL// &
            cav// &
            "[ocean.forcing]"//NL// &
            "enable_components = true"//NL// &
            frc// &
            "[ocean.cavity_melt]"//NL// &
            "enable = true"//NL// &
            'exchange_law = "const_gamma"'//NL// &
            "gamma_t = 2.2e-2"//NL// &
            "gamma_s = -1.0"//NL// &
            "cdrag_top = 2.5e-3"//NL// &
            'ice_conduction = "insulating"'//NL// &
            "s_ice = 0.0"//NL// &
            "far_field_depth = 10.0"//NL// &
            melt_extra// &
            td// &
            "[ocean.pgf]"//NL// &
            'form = "fv_mom6"'//NL// &
            "p_top_in_bc = true"//NL// &
            "[ocean.eos]"//NL// &
            'eos = "linear"'//NL// &
            'tfreeze_set = "isomip"'//NL// &
            "[ocean.bc]"//NL// &
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function cavity_nml

   subroutine make_engine(engine, cfg, nml, ok, restart_file, t0, step0)
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      character(len=*), intent(in) :: nml
      logical, intent(out) :: ok
      character(len=*), intent(in), optional :: restart_file
      real(wp), intent(out), optional :: t0
      integer, intent(out), optional :: step0
      integer :: ierr

      ok = .false.
      call ensure_comm()
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      if (present(restart_file)) then
         call engine_setup(engine, cfg, ierr, restart_file=restart_file, &
                           t_restart=t0, step_restart=step0)
      else
         call engine_setup(engine, cfg, ierr)
      end if
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(engine, cfg)
      ok = .true.
   end subroutine make_engine

   subroutine advance(engine, cfg, t, nsteps, ok)
      !! The driver's step sequence (the ice block is a no-op unless
      !! `[ocean.ice] enable`).
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      real(wp), intent(inout) :: t
      integer, intent(in) :: nsteps
      logical, intent(out) :: ok
      integer :: n, ierr
      ok = .false.
      do n = 1, nsteps
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         t = t + DT
      end do
      ok = .true.
   end subroutine advance

   subroutine take_snapshot(engine, snap)
      !! Every restart-registry field, device -> host first (COMPONENT
      !! arrays only, never the aggregate derived type -- see CLAUDE.md),
      !! full local extent, plus the carried surface forcing.
      type(ocean_engine_t), intent(inout), target :: engine
      type(snapshot_t), intent(inout) :: snap
      type(restart_registry_t) :: reg
      integer :: e

      call ocean_state_build_restart_registry(engine%state, engine%grid, reg)
      snap%n = 0
      do e = 1, reg%n
         associate (en => reg%entries(e))
            if (en%device_mapped .and. en%rank == 2) then
               !$acc update self(en%p2)
            else if (en%device_mapped .and. en%rank == 3) then
               !$acc update self(en%p3)
            end if
            select case (en%rank)
            case (0)
               call push(snap, en%tag, reshape([en%p0], [1, 1, 1]))
            case (2)
               call push(snap, en%tag, reshape(en%p2, [size(en%p2, 1), size(en%p2, 2), 1]))
            case default
               call push(snap, en%tag, en%p3)
            end select
         end associate
      end do
      !$acc update self(engine%state%surface_stress%tau_x, engine%state%surface_stress%tau_y)
      !$acc update self(engine%state%surface_stress%stress_mag)
      !$acc update self(engine%state%surface_flux%Q_heat, engine%state%surface_flux%Q_salt)
      call push2(snap, "surface_stress_tau_x", engine%state%surface_stress%tau_x)
      call push2(snap, "surface_stress_tau_y", engine%state%surface_stress%tau_y)
      call push2(snap, "surface_stress_mag", engine%state%surface_stress%stress_mag)
      call push2(snap, "surface_flux_Q_heat", engine%state%surface_flux%Q_heat)
      call push2(snap, "surface_flux_Q_salt", engine%state%surface_flux%Q_salt)
   end subroutine take_snapshot

   subroutine push(snap, tag, a)
      type(snapshot_t), intent(inout) :: snap
      character(len=*), intent(in) :: tag
      real(wp), intent(in) :: a(:, :, :)
      if (snap%n >= MAXF) error stop "test_ocean_restart_engine: raise MAXF"
      snap%n = snap%n + 1
      snap%f(snap%n)%tag = tag
      snap%f(snap%n)%a = a
   end subroutine push

   subroutine push2(snap, tag, a)
      type(snapshot_t), intent(inout) :: snap
      character(len=*), intent(in) :: tag
      real(wp), intent(in) :: a(:, :)
      call push(snap, tag, reshape(a, [size(a, 1), size(a, 2), 1]))
   end subroutine push2

   subroutine compare(error, sa, sb, n_ice, when, skip_stress)
      !! Bitwise, every element of every field (ghosts included).  Reports
      !! every mismatching field (first cell each) before failing.
      type(error_type), allocatable, intent(out) :: error
      type(snapshot_t), intent(in) :: sa, sb
      character(len=*), intent(in) :: when
      integer, intent(out) :: n_ice
         !! How many `ice_*` registry fields were compared (a guard that
         !! the ice variants really reach the ice state).
      logical, intent(in), optional :: skip_stress
         !! `.true.`: leave the `surface_stress_*` snapshot rows out.  The bulk consumer without sea ice
         !! recomputes the wind stress at the top of every step and nothing carries it, nor the stress
         !! of a file, so a freshly resumed engine holds the configured one until its first step; the
         !! cases that set this assert
         !! the carried state at the resume point and the whole state after the resumed steps.
      integer :: e, i, j, k, nbad_fields, nb
      character(len=:), allocatable :: msg
      character(len=200) :: line

      n_ice = 0
      nbad_fields = 0
      msg = ""
      call check(error, sa%n == sb%n, "registry field count differs "//when)
      if (allocated(error)) return
      do e = 1, sa%n
         if (present(skip_stress)) then
            if (skip_stress .and. index(sa%f(e)%tag, "surface_stress_") == 1) cycle
         end if
         if (sa%f(e)%tag /= sb%f(e)%tag) then
            call check(error, .false., "registry field order differs: "//trim(sa%f(e)%tag)// &
                       " vs "//trim(sb%f(e)%tag))
            return
         end if
         if (index(sa%f(e)%tag, "ice_") == 1) n_ice = n_ice + 1
         if (any(shape(sa%f(e)%a) /= shape(sb%f(e)%a))) then
            nbad_fields = nbad_fields + 1
            msg = msg//" "//trim(sa%f(e)%tag)//"(shape)"
            cycle
         end if
         nb = 0
         line = ""
         do k = 1, size(sa%f(e)%a, 3)
            do j = 1, size(sa%f(e)%a, 2)
               do i = 1, size(sa%f(e)%a, 1)
                  if (transfer(sa%f(e)%a(i, j, k), 0_int64) /= &
                      transfer(sb%f(e)%a(i, j, k), 0_int64)) then
                     if (nb == 0) write (line, '(a,3(1x,i0),a,es24.16,a,es24.16)') &
                        when//": "//trim(sa%f(e)%tag)//" first at", i, j, k, ": ", &
                        sa%f(e)%a(i, j, k), " vs ", sb%f(e)%a(i, j, k)
                     nb = nb + 1
                  end if
               end do
            end do
         end do
         if (nb > 0) then
            write (*, '(a,a,i0,a)') trim(line), "  (", nb, " cells)"
            nbad_fields = nbad_fields + 1
            msg = msg//" "//trim(sa%f(e)%tag)
         end if
      end do
      call check(error, nbad_fields == 0, "fields differ "//when//":"//msg)
   end subroutine compare

   pure function itoa(n) result(str)
      integer, intent(in) :: n
      character(len=:), allocatable :: str
      character(len=16) :: buf
      write (buf, '(i0)') n
      str = trim(buf)
   end function itoa

   subroutine run_round_trip(error, label, n_write, n_after, n_ice, resume_point_only)
      !! Straight N_WRITE + N_AFTER vs N_WRITE + checkpoint + warm restart
      !! through `engine_setup` + N_AFTER, compared on every field -- twice:
      !! at the RESUME POINT (the writer's state right after the checkpoint
      !! vs the reader's right after `engine_enter_data`, i.e. exactly what
      !! the first resumed step reads -- no setup pass may have re-derived
      !! any of it), and after the N_AFTER steps.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      integer, intent(in) :: n_write, n_after
      integer, intent(out) :: n_ice
      logical, intent(in), optional :: resume_point_only
         !! `.true.` = only the AT-RESUME-POINT snapshot comparison runs
         !! (checkpoint plumbing); the post-restart N_AFTER steps are
         !! skipped, so a case whose answer is known to drift for a
         !! reason OTHER than the checkpoint/restore wiring can still
         !! assert the registry round-trip is exact without asserting
         !! something this test cannot (yet) make true.  No current case
         !! uses `.true.` -- the `restart_visc_rem` gap that used to need
         !! it is closed (see `test_engine_bit_exact_visc_rem`); kept as
         !! general test infra for a future compat gap of the same shape.
         !! Default `.false.` = the full round trip (every case today).
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg_a, cfg_b
      type(snapshot_t) :: sa, sb, sa0, sb0
      real(wp) :: t_a, t_b
      integer :: step_b, ierr
      logical :: ok, point_only

      n_ice = 0
      point_only = .false.
      if (present(resume_point_only)) point_only = resume_point_only
      ! ---- A: n_write steps, checkpoint, n_after more ----
      call make_engine(ea, cfg_a, case_nml(label), ok)
      call check(error, ok, "engine A setup failed")
      if (allocated(error)) return
      t_a = 0.0_wp
      call advance(ea, cfg_a, t_a, n_write, ok)
      call check(error, ok, "engine A failed before the checkpoint")
      if (allocated(error)) return
      call ocean_state_restart_write(ea%state, ea%grid, ea%decomp, FN, t_a, n_write, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "checkpoint write failed")
      if (allocated(error)) return
      call take_snapshot(ea, sa0)
      call advance(ea, cfg_a, t_a, n_after, ok)
      call check(error, ok, "engine A failed after the checkpoint")
      if (allocated(error)) return
      call take_snapshot(ea, sa)
      call engine_exit_data(ea)
      call engine_teardown(ea)

      ! ---- B: resume from the checkpoint, n_after steps ----
      call make_engine(eb, cfg_b, case_nml(label), ok, restart_file=FN, t0=t_b, step0=step_b)
      call check(error, ok, "engine B (warm restart) setup failed")
      if (allocated(error)) return
      call check(error, step_b == n_write, "restart step count not restored")
      if (allocated(error)) return
      call check(error, eb%warm_restart, "engine B did not take the warm-restart path")
      if (allocated(error)) return
      call take_snapshot(eb, sb0)
      call compare(error, sa0, sb0, n_ice, trim(label)//" nw="//itoa(n_write)//": at the resume point", &
                   skip_stress=(index(label, "fw_mass_") == 1 .or. index(label, "files") > 0))
      if (allocated(error) .or. point_only) then
         call engine_exit_data(eb)
         call engine_teardown(eb)
         call delete_file(FN)
         return
      end if
      call advance(eb, cfg_b, t_b, n_after, ok)
      call check(error, ok, "engine B failed after the restart")
      if (allocated(error)) return
      call take_snapshot(eb, sb)
      call engine_exit_data(eb)
      call engine_teardown(eb)
      call delete_file(FN)

      call compare(error, sa, sb, n_ice, trim(label)//" nw="//itoa(n_write)//": after the resumed steps")
   end subroutine run_round_trip

   subroutine test_engine_bit_exact(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "island_periodic_zfixed", 6, 3, n_ice)
   end subroutine test_engine_bit_exact

   subroutine test_engine_bit_exact_wl_sink(error)
      !! WOMBAT-lite with sinking: the sediment pools and the burial ledgers ride the registry, so the
      !! resumed run is the straight one bit for bit (checkpoint mid-run, every step a thermo step).
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "wl_sink", 5, 3, n_ice)
   end subroutine test_engine_bit_exact_wl_sink

   subroutine test_engine_bit_exact_wl_sink_def(error)
      !! The deferred order at `dt_therm_ratio = 4`, checkpoint mid interval.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "wl_sink_def", 6, 4, n_ice)
   end subroutine test_engine_bit_exact_wl_sink_def

   subroutine test_engine_bit_exact_wl_loads_def(error)
      !! The deferred order at `dt_therm_ratio = 4` with the runoff loads and the virtual fluxes, checkpoint two steps
      !! into an interval: the runoff window mean, its step count and length are non-zero in the checkpoint and the
      !! resumed run must finish the same interval (the restoring flux is rewritten before use, not state).
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call write_loads_files()
      call run_round_trip(error, "wl_loads_def", 6, 4, n_ice)
      call remove_loads_files()
   end subroutine test_engine_bit_exact_wl_loads_def

   subroutine test_engine_bit_exact_wl_dust_def(error)
      !! The deferred order at `dt_therm_ratio = 4` with dust iron from a monthly file (calendar-year mode), checkpoint
      !! two steps into an interval: the dust window mean, its step count and length are non-zero in the checkpoint and
      !! the resumed run must finish the same interval.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call write_dust_file_rt()
      call run_round_trip(error, "wl_dust_def", 6, 4, n_ice)
      call remove_dust_file_rt()
   end subroutine test_engine_bit_exact_wl_dust_def

   subroutine remove_dust_file_rt()
      integer :: u, ios

      open (newunit=u, file=DUST_FILE, status="old", iostat=ios)
      if (ios == 0) close (u, status="delete")
   end subroutine remove_dust_file_rt

   subroutine test_engine_bit_exact_wl_gasex(error)
      !! WOMBAT-lite with the air-sea gas exchange, every step a thermo step: the window means are re-opened at each
      !! source call, so the resumed run is the straight one bit for bit.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "wl_gasex", 5, 3, n_ice)
   end subroutine test_engine_bit_exact_wl_gasex

   subroutine test_engine_bit_exact_wl_gasex_def(error)
      !! The deferred order at `dt_therm_ratio = 4`, checkpoint two steps into an interval: the window means, their
      !! step count and length are non-zero in the checkpoint and the resumed run must finish the same interval.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "wl_gasex_def", 6, 4, n_ice)
   end subroutine test_engine_bit_exact_wl_gasex_def

   subroutine test_engine_bit_exact_visc_rem(error)
      !! `visc_rem_chain` live, so the visc_rem fields are non-trivial at checkpoint. Checkpointing
      !! `bt_work%visc_rem_u/v` alone is not sufficient: `visc_rem_precompute` builds its remnant
      !! matrix from the previous stage's `vmix%kv`, a one-stage lag by design (mirroring MOM6
      !! `vertvisc_coef`), so `vmix%kv` must be restart-registered too
      !! (`ocean_state_build_restart_registry` in `rdb_ocean_state_restart.F90`). This runs the full
      !! round trip, N_AFTER steps after the restart, not only the resume-point snapshot, and it
      !! must be bit-exact.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "island_periodic_zfixed_visc_rem", 6, 3, n_ice)
   end subroutine test_engine_bit_exact_visc_rem

   subroutine test_engine_bit_exact_visc_rem_kshear_vertex(error)
      !! c069 restart fix: the visc_rem chain + kappa-shear VERTEX form
      !! together on `zstar` -- see `case_nml`'s
      !! `seamount_periodic_zstar_visc_rem_kshear_vertex` docstring for the
      !! mechanism. Fails before the `kd_corner` early-allocation +
      !! restart-registration fix (`rdb_ocean_engine.F90`,
      !! `ocean_state_build_restart_registry` in
      !! `ocean_state/rdb_ocean_state_restart.F90`); bit-exact end to end after it.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "seamount_periodic_zstar_visc_rem_kshear_vertex", 12, 12, n_ice)
   end subroutine test_engine_bit_exact_visc_rem_kshear_vertex

   subroutine test_engine_bit_exact_bkgnd_profile(error)
      !! PR-2 review fix: `vmix_seed_backgrounds`'s FULL round trip under
      !! a `kd_bg`-dependent config.  The first `reseed_arrays` version
      !! of the warm-restart fix returned before seeding `kt`/`ks`/
      !! `kd_bg` and the `kv`/`ks` boundary zero -- `kd_bg` is set ONLY
      !! in that routine, so a Bryan-Lewis background (`[ocean.vmix]
      !! bkgnd_profile`) silently lost its depth-varying floor on every
      !! warm restart of a `visc_rem_chain`/`implicit_drag` (closed
      !! south/north wall) case.  Full round trip (not resume-point-only)
      !! on `island_periodic_zfixed_bkgnd`.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "island_periodic_zfixed_bkgnd", 6, 3, n_ice)
   end subroutine test_engine_bit_exact_bkgnd_profile

   subroutine test_engine_bkgnd_full_reseed_on_restart(error)
      !! Narrower companion to `test_engine_bit_exact_bkgnd_profile`. It asserts the array values
      !! themselves at the resume point, before any post-restart `vmix_assemble` runs. That call
      !! recomputes `kd_bg` every stage and would mask a stale seed within one step, and the bitwise
      !! round trip alone cannot tell a correct full reseed from the original bug, because
      !! `vmix_bkgnd_fill_impl` self-heals `kd_bg` on the first call. `island_periodic_zfixed_bkgnd`
      !! sets `pp81_kappa_bg = 4.0e-5`, distinct from the 1.0e-5 type default. A warm restart that
      !! skipped the config copy leaves `kt`/`ks`/`kd_bg` at that default, so reading it back here
      !! is the direct signature of the bug.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg_a, cfg_b
      real(wp) :: t_a, t_b
      integer :: step_b, ierr
      logical :: ok
      integer :: ip, jp

      checks: block
         call make_engine(ea, cfg_a, case_nml("island_periodic_zfixed_bkgnd"), ok)
         call check(error, ok, "engine A setup failed")
         if (allocated(error)) exit checks
         t_a = 0.0_wp
         call advance(ea, cfg_a, t_a, 6, ok)
         call check(error, ok, "engine A failed before the checkpoint")
         if (allocated(error)) exit checks
         call ocean_state_restart_write(ea%state, ea%grid, ea%decomp, FN, t_a, 6, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "checkpoint write failed")
         if (allocated(error)) exit checks
         call engine_exit_data(ea)
         call engine_teardown(ea)

         call make_engine(eb, cfg_b, case_nml("island_periodic_zfixed_bkgnd"), ok, &
                          restart_file=FN, t0=t_b, step0=step_b)
         call check(error, ok, "engine B (warm restart) setup failed")
         if (allocated(error)) exit checks
         call check(error, eb%state%vmix%kv_from_restart, &
                    "kv_from_restart must be .true. -- vmix_kv WAS in this checkpoint")
         if (allocated(error)) exit checks

         ip = ea%grid%nghost + 3; jp = ea%grid%nghost + 3
         call check(error, eb%state%vmix%kd_bg(ip, jp, 3) == 4.0e-5_wp, &
                    "kd_bg at the resume point was not fully reseeded to the "// &
                    "configured pp81_kappa_bg (4.0e-5) -- the original bug read "// &
                    "back the 1.0e-5 type default instead")
         if (allocated(error)) exit checks
         call check(error, eb%state%vmix%kt(ip, jp, 3) == 4.0e-5_wp, &
                    "kt at the resume point was not fully reseeded to the "// &
                    "configured pp81_kappa_bg")
         if (allocated(error)) exit checks
         call check(error, eb%state%vmix%ks(ip, jp, 3) == 4.0e-5_wp, &
                    "ks at the resume point was not fully reseeded to the "// &
                    "configured pp81_kappa_bg")
      end block checks
      call engine_exit_data(eb)
      call engine_teardown(eb)
      call delete_file(FN)
   end subroutine test_engine_bkgnd_full_reseed_on_restart

   subroutine test_engine_cold_seeds_kv_without_checkpoint(error)
      !! A restart from a checkpoint without `vmix_kv` (an older schema, before the field was
      !! registered) must cold-seed `kv` from the configured `pp81_nu_bg` background. It must not
      !! crash or leave `kv` at allocator garbage, and `kv_from_restart` must read back `.false.`,
      !! the signal `configure_ocean_lateral` uses to skip the reseed.
      !! `ocean_state_restart_write_drop_field` (test-only, `RDB_ENABLE_TESTING`) writes the
      !! checkpoint with `vmix_kv` under a mangled tag, so the read genuinely cannot find it.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg_a, cfg_b
      real(wp) :: t_a, t_b
      integer :: step_b, ierr
      logical :: ok
      real(wp) :: kv_interior, kv_bed, expect_bg
      integer :: ip, jp

      checks: block
         call make_engine(ea, cfg_a, case_nml("island_periodic_zfixed_bkgnd"), ok)
         call check(error, ok, "engine A setup failed")
         if (allocated(error)) exit checks
         t_a = 0.0_wp
         call advance(ea, cfg_a, t_a, 6, ok)
         call check(error, ok, "engine A failed before the checkpoint")
         if (allocated(error)) exit checks
         call ocean_state_restart_write_drop_field(ea%state, ea%grid, ea%decomp, FN, t_a, &
                                                   6, "vmix_kv", ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "checkpoint write (drop vmix_kv) failed")
         if (allocated(error)) exit checks
         call engine_exit_data(ea)
         call engine_teardown(ea)

         call make_engine(eb, cfg_b, case_nml("island_periodic_zfixed_bkgnd"), ok, &
                          restart_file=FN, t0=t_b, step0=step_b)
         call check(error, ok, "engine B (warm restart without vmix_kv) setup failed")
         if (allocated(error)) exit checks
         call check(error,.not. eb%state%vmix%kv_from_restart, &
                    "kv_from_restart must be .false. when vmix_kv was absent from the file")
         if (allocated(error)) exit checks

         ! kv must be the COLD-SEEDED background (pp81_nu_bg), interior
         ! AND the closed-BC boundary interfaces zeroed -- i.e. the full
         ! array reseed ran, not a half-applied one.
         ip = ea%grid%nghost + 3; jp = ea%grid%nghost + 3
         expect_bg = eb%state%vmix%pp81_nu_bg
         kv_interior = eb%state%vmix%kv(ip, jp, 3)
         kv_bed = eb%state%vmix%kv(ip, jp, 1)
         call check(error, kv_interior == expect_bg, &
                    "kv was not cold-seeded to pp81_nu_bg without the checkpoint field")
         if (allocated(error)) exit checks
         call check(error, kv_bed == 0.0_wp, &
                    "kv's closed-BC boundary interface was not zeroed on cold-seed")
         if (allocated(error)) exit checks

         ! "still runs": advance a few more steps with no error.
         call advance(eb, cfg_b, t_b, 3, ok)
         call check(error, ok, "engine B failed to advance after a cold-seeded kv resume")
      end block checks
      call engine_exit_data(eb)
      call engine_teardown(eb)
      call delete_file(FN)
   end subroutine test_engine_cold_seeds_kv_without_checkpoint

   subroutine test_engine_cavity_old_checkpoint_loads(error)
      !! Old-checkpoint path of the cavity restart fields. The six `cavity_*` / `shelf_stress`
      !! entries are optional on read, so a checkpoint written before they were registered must
      !! still load, with the "Restart file lacks optional field" warning, and the absent field
      !! keeps its zero seed. `drop_field` drops one tag per call, here `shelf_stress`, which feeds
      !! the melt-only under-ice `u_*` of the first resumed step (case `cavity_sigma_ustar`).
      !! Asserts: setup succeeds, it is a warm restart, the dropped field is at zero while a carried
      !! sibling (`cavity_ustar`) was restored, and the run steps and stays finite.
      !! Not bitwise by design (the first resumed step has no under-ice u_*). The bitwise gate is
      !! the `restart_engine_bit_exact_cavity_*` set.
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg_a, cfg_b
      type(snapshot_t) :: sb
      real(wp) :: t_a, t_b
      integer :: step_b, ierr, f
      logical :: ok, ea_live, eb_live

      ea_live = .false.
      eb_live = .false.

      checks: block
         call make_engine(ea, cfg_a, case_nml("cavity_sigma_ustar"), ok)
         ea_live = ok
         call check(error, ok, "engine A setup failed")
         if (allocated(error)) exit checks
         t_a = 0.0_wp
         call advance(ea, cfg_a, t_a, 5, ok)
         call check(error, ok, "engine A failed before the checkpoint")
         if (allocated(error)) exit checks
         !$acc update self(ea%state%surface_stress%stress_shelf)
         call check(error, maxval(abs(ea%state%surface_stress%stress_shelf)) > 0.0_wp, &
                    "vacuous: stress_shelf is zero in the written run")
         if (allocated(error)) exit checks
         call ocean_state_restart_write_drop_field(ea%state, ea%grid, ea%decomp, FN, t_a, &
                                                   5, "shelf_stress", ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "checkpoint write (drop shelf_stress) failed")
         if (allocated(error)) exit checks
         call engine_exit_data(ea)
         call engine_teardown(ea)
         ea_live = .false.

         call make_engine(eb, cfg_b, case_nml("cavity_sigma_ustar"), ok, &
                          restart_file=FN, t0=t_b, step0=step_b)
         eb_live = ok
         call check(error, ok, "engine B (old-style cavity checkpoint) setup failed")
         if (allocated(error)) exit checks
         call check(error, eb%warm_restart, "engine B did not take the warm-restart path")
         if (allocated(error)) exit checks
         call check(error, step_b == 5, "restart step count not restored")
         if (allocated(error)) exit checks
         !$acc update self(eb%state%surface_stress%stress_shelf, eb%state%cavity_flux%ustar)
         call check(error, maxval(abs(eb%state%surface_stress%stress_shelf)) == 0.0_wp, &
                    "the dropped shelf_stress did not keep its zero seed")
         if (allocated(error)) exit checks
         call check(error, maxval(abs(eb%state%cavity_flux%ustar)) > 0.0_wp, &
                    "the carried cavity_ustar was not restored")
         if (allocated(error)) exit checks
         call advance(eb, cfg_b, t_b, 4, ok)
         call check(error, ok, "engine B failed to step after the old-style resume")
         if (allocated(error)) exit checks
         call take_snapshot(eb, sb)
         do f = 1, sb%n
            call check(error, all(ieee_is_finite(sb%f(f)%a)), &
                       "non-finite "//trim(sb%f(f)%tag)//" after the old-style resume")
            if (allocated(error)) exit checks
         end do
      end block checks
      ! Tear down whatever is still mapped on EVERY path: a check that
      ! fails above `exit checks` must not leave an engine's device
      ! mappings (and the halo buffers) behind for the next case.
      if (ea_live) then
         call engine_exit_data(ea)
         call engine_teardown(ea)
      end if
      if (eb_live) then
         call engine_exit_data(eb)
         call engine_teardown(eb)
      end if
      call delete_file(FN)
   end subroutine test_engine_cavity_old_checkpoint_loads

   subroutine test_engine_bit_exact_ice(error)
      type(error_type), allocatable, intent(out) :: error
      call ice_round_trip(error, "sea_ice_periodic")
   end subroutine test_engine_bit_exact_ice

   subroutine test_engine_bit_exact_ice_ssp(error)
      type(error_type), allocatable, intent(out) :: error
      call ice_round_trip(error, "sea_ice_periodic_ssp_rk2")
   end subroutine test_engine_bit_exact_ice_ssp

   subroutine test_engine_bit_exact_ice_components(error)
      type(error_type), allocatable, intent(out) :: error
      call ice_round_trip(error, "sea_ice_components")
   end subroutine test_engine_bit_exact_ice_components

   subroutine test_engine_bit_exact_gm(error)
      !! N_WRITE = 5 (odd) with `dt_therm_ratio = 2`: the checkpoint lands
      !! mid thermo window, so the resumed step runs the GM operator on the
      !! carried slopes / KhTh, and the next thermo step's MEKE reads the
      !! carried `gm_src`.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "gm_meke_varmix_therm2", 5, 4, n_ice)
   end subroutine test_engine_bit_exact_gm

   subroutine test_engine_bit_exact_cavity_melt_drag(error)
      !! Basal melt + top drag, `dt_therm_ratio = 1`: the first resumed step
      !! must integrate the carried melt heat/salt flux.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "cavity_zfixed", 5, 4, n_ice)
   end subroutine test_engine_bit_exact_cavity_melt_drag

   subroutine test_engine_bit_exact_cavity_melt_only(error)
      !! Melt only (no top drag, KPP on): the under-ice `u_*` of the first
      !! resumed step comes from the melt slot's lagged `ustar`.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "cavity_sigma_melt_only", 5, 4, n_ice)
   end subroutine test_engine_bit_exact_cavity_melt_only

   subroutine test_engine_bit_exact_cavity_therm2_end(error)
      !! `dt_therm_ratio = 2`, checkpoint at a WINDOW BOUNDARY (even N_WRITE):
      !! the resumed step is a thermo step.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "cavity_zfixed_therm2", 4, 4, n_ice)
   end subroutine test_engine_bit_exact_cavity_therm2_end

   subroutine test_engine_bit_exact_cavity_therm2_mid(error)
      !! `dt_therm_ratio = 2`, checkpoint MID window (odd N_WRITE).
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "cavity_zfixed_therm2", 5, 4, n_ice)
   end subroutine test_engine_bit_exact_cavity_therm2_mid

   subroutine test_engine_bit_exact_cavity_melt_only_therm2(error)
      !! Melt only + KPP at `dt_therm_ratio = 2`, checkpoint at a window
      !! boundary and mid window: the non-thermo resumed step reads the
      !! lagged melt `ustar` through `stress_shelf`.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "cavity_sigma_melt_only_therm2", 4, 4, n_ice)
      if (allocated(error)) return
      call run_round_trip(error, "cavity_sigma_melt_only_therm2", 5, 4, n_ice)
   end subroutine test_engine_bit_exact_cavity_melt_only_therm2

   subroutine test_engine_bit_exact_cavity_mass(error)
      !! `freshwater = 'mass'`: the in-stage mass step of the first resumed
      !! thermo step reads the previous step's `melt`/`active`/`s_far`/`t_b`.
      !! Ratio 1, then ratio 2 at a window boundary and mid window.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "cavity_zfixed_mass", 5, 4, n_ice)
      if (allocated(error)) return
      call run_round_trip(error, "cavity_zfixed_mass_therm2", 4, 4, n_ice)
      if (allocated(error)) return
      call run_round_trip(error, "cavity_zfixed_mass_therm2", 5, 4, n_ice)
   end subroutine test_engine_bit_exact_cavity_mass

   subroutine test_engine_bit_exact_cavity_mass_uo(error)
      !! `freshwater = 'mass'` + `volume_compensation = 'uniform_open_ocean'`.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "cavity_zfixed_mass_uo_therm2", 4, 4, n_ice)
      if (allocated(error)) return
      call run_round_trip(error, "cavity_zfixed_mass_uo_therm2", 5, 4, n_ice)
   end subroutine test_engine_bit_exact_cavity_mass_uo

   subroutine write_cavity_files()
      !! Zonal wind over the whole box, liquid and frozen runoff in one cell each under the shelf and one
      !! in open water. All change with every step, so a thermo interval mean needs each of its steps.
      integer, parameter :: NXC = 26, NYC = 18
      real(wp) :: tau(NXC + 1, NYC), liq(NXC, NYC), frz(NXC, NYC)

      tau = 0.05_wp
      liq = 0.0_wp
      liq(3, 3) = 1.0e-3_wp
      liq(23, 16) = 1.0e-3_wp
      frz = 0.0_wp
      frz(4, 9) = 5.0e-4_wp
      frz(24, 6) = 5.0e-4_wp
      call write_ramp_file(CAVF_TAUX, tau)
      call write_ramp_file(CAVF_LIQ, liq)
      call write_ramp_file(CAVF_FRZ, frz)
   end subroutine write_cavity_files

   subroutine write_ramp_file(filename, f)
      !! `field(x, y, time)`: `f` at t = 0, growing linearly to `5*f` after 12000 s.
      character(len=*), intent(in) :: filename
      real(wp), intent(in) :: f(:, :)
      integer :: ncid, dim_x, dim_y, dim_t, vid_f, vid_t, ierr
      real(wp) :: buf(size(f, 1), size(f, 2), 2)

      buf(:, :, 1) = f
      buf(:, :, 2) = 5.0_wp*f
      call nc_create_file(filename, ncid)
      call nc_def_dim(ncid, "x", size(f, 1), dim_x)
      call nc_def_dim(ncid, "y", size(f, 2), dim_y)
      call nc_def_dim(ncid, "time", 2, dim_t)
      call nc_def_var_3d(ncid, "field", [dim_x, dim_y, dim_t], vid_f)
      call rdb_def_var_1d(ncid, "time", dim_t, vid_t)
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, vid_f, buf)
      if (ierr /= 0) error stop "test_ocean_restart_engine: write of a forcing file failed"
      call rdb_put_var_1d(ncid, vid_t, [0.0_wp, 12000.0_wp])
      call nc_close(ncid)
   end subroutine write_ramp_file

   subroutine cavity_files_round_trip(error, n_write)
      !! Files of `write_cavity_files`, melt and top drag at `dt_therm_ratio = 2`; a guard that the
      !! runoff under the shelf reached the assembled flux.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: n_write
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      real(wp) :: t, q_liq, q_frz
      integer :: n_ice, ng
      logical :: ok

      call write_cavity_files()
      call run_round_trip(error, "cavity_zfixed_therm2_files", n_write, 4, n_ice)
      if (.not. allocated(error)) then
         call make_engine(e, cfg, case_nml("cavity_zfixed_therm2_files"), ok)
         call check(error, ok, "engine setup failed")
         if (allocated(error)) return
         t = 0.0_wp
         call advance(e, cfg, t, 2, ok)
         !$acc update self(e%state%surface_flux%q_fus_rof, e%state%surface_flux%salt_fw)
         ng = e%grid%nghost
         q_liq = e%state%surface_flux%salt_fw(ng + 3, ng + 3)*e%state%metrics%cover_frac(ng + 3, ng + 3)
         q_frz = e%state%surface_flux%q_fus_rof(ng + 4, ng + 9)*e%state%metrics%cover_frac(ng + 4, ng + 9)
         call engine_exit_data(e)
         call engine_teardown(e)
         call check(error, ok .and. q_liq < -1.0e-2_wp .and. q_frz < -100.0_wp, &
                    "not vacuous: runoff and iceberg melt under the shelf")
      end if
      call delete_file(CAVF_TAUX)
      call delete_file(CAVF_LIQ)
      call delete_file(CAVF_FRZ)
   end subroutine cavity_files_round_trip

   subroutine test_engine_bit_exact_cavity_files_end(error)
      !! Checkpoint at the end of a thermo interval (even N_WRITE).
      type(error_type), allocatable, intent(out) :: error
      call cavity_files_round_trip(error, 4)
   end subroutine test_engine_bit_exact_cavity_files_end

   subroutine test_engine_bit_exact_cavity_files_mid(error)
      !! Checkpoint in the middle of one (odd): the sums of its first step come from the checkpoint.
      type(error_type), allocatable, intent(out) :: error
      call cavity_files_round_trip(error, 5)
   end subroutine test_engine_bit_exact_cavity_files_mid

   subroutine test_engine_bit_exact_cavity_ustar(error)
      !! Melt-only under-ice `u_*` made REAL: sigma, 16 thin layers,
      !! `u_tide = 0.2`, so the under-ice KPP boundary layer reaches below
      !! the top layer and `stress_shelf` (lagged melt `ustar`) matters.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "cavity_sigma_ustar", 5, 4, n_ice)
      if (allocated(error)) return
      call run_round_trip(error, "cavity_sigma_ustar_therm2", 4, 4, n_ice)
      if (allocated(error)) return
      call run_round_trip(error, "cavity_sigma_ustar_therm2", 5, 4, n_ice)
   end subroutine test_engine_bit_exact_cavity_ustar

   subroutine test_engine_cavity_ustar_not_vacuous(error)
      !! Non-vacuity guard of the `cavity_sigma_ustar` cases: (1) under-ice
      !! KPP is live (boundary-layer depth exceeds the top-layer thickness on
      !! a covered column) and the lagged `stress_shelf` is non-zero; (2)
      !! zeroing `stress_shelf` ONCE in an otherwise straight run (exactly
      !! what a resume without it does) changes the answer.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, ec
      type(config_t) :: cfg_a, cfg_c
      type(snapshot_t) :: sa, sc
      real(wp) :: t_a, t_c, ratio, smax
      integer :: i, j, e
      logical :: ok, differs

      call make_engine(ea, cfg_a, case_nml("cavity_sigma_ustar"), ok)
      call check(error, ok, "engine A setup failed")
      if (allocated(error)) return
      call make_engine(ec, cfg_c, case_nml("cavity_sigma_ustar"), ok)
      call check(error, ok, "engine C setup failed")
      if (allocated(error)) return
      t_a = 0.0_wp
      t_c = 0.0_wp
      call advance(ea, cfg_a, t_a, 5, ok)
      call advance(ec, cfg_c, t_c, 5, ok)
      call check(error, ok, "advance to the perturbation point failed")
      if (allocated(error)) return

      !$acc update self(ea%state%vmix%bl_depth, ea%state%multilayer%h_layer)
      !$acc update self(ea%state%surface_stress%stress_shelf)
      ratio = 0.0_wp
      smax = maxval(ea%state%surface_stress%stress_shelf)
      do j = 1, ea%grid%ny_total
         do i = 1, ea%grid%nx_total
            if (ea%state%metrics%cover_frac(i, j) > 0.5_wp .and. &
                ea%state%multilayer%h_layer(i, j, ea%state%multilayer%nz_ml) > 0.0_wp) then
               ratio = max(ratio, ea%state%vmix%bl_depth(i, j)/ &
                           ea%state%multilayer%h_layer(i, j, ea%state%multilayer%nz_ml))
            end if
         end do
      end do
      write (*, '(a,es12.4,a,es12.4)') "ustar guard: max(bl_depth/h_top) under ice = ", &
         ratio, ";  max stress_shelf = ", smax
      call check(error, ratio > 1.0_wp, "under-ice KPP boundary layer does not exceed the top layer")
      if (allocated(error)) return
      call check(error, smax > 0.0_wp, "stress_shelf is zero in the straight run")
      if (allocated(error)) return

      ec%state%surface_stress%stress_shelf = 0.0_wp
      !$acc update device(ec%state%surface_stress%stress_shelf)
      call advance(ea, cfg_a, t_a, 4, ok)
      call advance(ec, cfg_c, t_c, 4, ok)
      call check(error, ok, "advance after the perturbation failed")
      if (allocated(error)) return
      call take_snapshot(ea, sa)
      call take_snapshot(ec, sc)
      differs = .false.
      do e = 1, sa%n
         if (any(shape(sa%f(e)%a) /= shape(sc%f(e)%a))) cycle
         if (any(transfer(sa%f(e)%a, [0_int64]) /= transfer(sc%f(e)%a, [0_int64]))) then
            differs = .true.
         end if
      end do
      call check(error, differs, "zeroing stress_shelf did not change the answer: the case is vacuous")
      call engine_exit_data(ea)
      call engine_teardown(ea)
      call engine_exit_data(ec)
      call engine_teardown(ec)
   end subroutine test_engine_cavity_ustar_not_vacuous

   subroutine test_engine_bit_exact_cavity_ssp(error)
      !! `ssp_rk2` applies the surface flux in both stages.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "cavity_sigma_melt_only_ssp", 5, 4, n_ice)
      if (allocated(error)) return
      call run_round_trip(error, "cavity_sigma_ustar_therm2_ssp", 5, 4, n_ice)
      if (allocated(error)) return
      call run_round_trip(error, "cavity_zfixed_therm2_ssp", 5, 4, n_ice)
      if (allocated(error)) return
      call run_round_trip(error, "cavity_zfixed_mass_therm2_ssp", 5, 4, n_ice)
   end subroutine test_engine_bit_exact_cavity_ssp

   subroutine test_engine_bit_exact_cavity_tdrag_sigma(error)
      !! Top drag on SIGMA (KPP live), so the axes are not confounded.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call run_round_trip(error, "cavity_sigma_tdrag_ustar", 5, 4, n_ice)
      if (allocated(error)) return
      call run_round_trip(error, "cavity_sigma_tdrag_ustar_therm2", 5, 4, n_ice)
   end subroutine test_engine_bit_exact_cavity_tdrag_sigma

   function atm_group(list) result(g)
      !! `[ocean.atm_forcing]` pointing all nine fields at one filelist.
      character(len=*), intent(in) :: list
      character(len=:), allocatable :: g
      g = "[ocean.atm_forcing]"//NL// &
          "enable = true"//NL// &
          'time_mode = "interannual"'//NL// &
          'sw_interp = "linear"'//NL// &
          'filelist_tas = "'//list//'"'//NL// &
          'filelist_huss = "'//list//'"'//NL// &
          'filelist_uas = "'//list//'"'//NL// &
          'filelist_vas = "'//list//'"'//NL// &
          'filelist_psl = "'//list//'"'//NL// &
          'filelist_rlds = "'//list//'"'//NL// &
          'filelist_rsds = "'//list//'"'//NL// &
          'filelist_prra = "'//list//'"'//NL// &
          'filelist_prsn = "'//list//'"'//NL
   end function atm_group

   subroutine write_atm_file(path, listname, tas0, huss0, rsds_const)
      !! One global lon-lat file (10 degrees, two time records, all nine CMOR
      !! names) of spatially varying prescribed atmospheric state, plus the
      !! one-line filelist the input points at.  `rsds_const >= 0` makes
      !! the downwelling shortwave spatially/temporally UNIFORM at that value
      !! (the shortwave probe); negative keeps the varying field.
      character(len=*), intent(in) :: path, listname
      real(wp), intent(in) :: tas0, huss0, rsds_const
      integer, parameter :: NLON = 36, NLAT = 18
      real(wp), parameter :: PI = 3.14159265358979323846_wp
      character(len=4), parameter :: VN(9) = [character(len=4) :: "tas", "huss", "uas", &
                                                                                       "vas", "psl", "rlds", "rsds", "prra", "prsn"]
      real(wp) :: lon(NLON), lat(NLAT), lonb(2, NLON), latb(2, NLAT), tax(2), f(NLON, NLAT, 2)
      real(wp) :: sx, sy, dlo, dla
      integer :: ncid, dlon_, dlat_, dbnd, dtim, vlon, vlat, vlonb, vlatb, vtim, vf(9)
      integer :: v, i, j, k, ierr, u

      dlo = 360.0_wp/real(NLON, wp)
      dla = 180.0_wp/real(NLAT, wp)
      do i = 1, NLON
         lonb(1, i) = dlo*real(i - 1, wp)
         lonb(2, i) = dlo*real(i, wp)
         lon(i) = 0.5_wp*(lonb(1, i) + lonb(2, i))
      end do
      do j = 1, NLAT
         latb(1, j) = -90.0_wp + dla*real(j - 1, wp)
         latb(2, j) = -90.0_wp + dla*real(j, wp)
         lat(j) = 0.5_wp*(latb(1, j) + latb(2, j))
      end do
      tax = [0.0_wp, 10.0_wp]
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "lon", NLON, dlon_)
      call nc_def_dim(ncid, "lat", NLAT, dlat_)
      call nc_def_dim(ncid, "bnds", 2, dbnd)
      call nc_def_dim(ncid, "time", 2, dtim)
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
         do k = 1, 2
            do j = 1, NLAT
               do i = 1, NLON
                  sx = sin(2.0_wp*PI*lon(i)/37.0_wp + 0.3_wp)
                  sy = cos(2.0_wp*PI*lat(j)/29.0_wp - 0.5_wp)
                  select case (v)
                  case (1)
                     f(i, j, k) = tas0 + 4.0_wp*sx + 0.15_wp*(lat(j) - 20.0_wp) + 0.05_wp*tax(k)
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
                     if (rsds_const >= 0.0_wp) then
                        f(i, j, k) = rsds_const
                     else
                        f(i, j, k) = 180.0_wp + 40.0_wp*sx*sy + 0.5_wp*lat(j)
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

   subroutine test_engine_bit_exact_ice_components_bulk(error)
      !! Restart round trip of the ice + components + bulk-forcing path,
      !! checkpoint mid thermo window (N_WRITE odd, `dt_therm_ratio = 2`).
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call write_atm_file(ATM_FILE, ATM_LIST, 255.0_wp, 6.0e-4_wp, -1.0_wp)
      call ice_round_trip(error, "sea_ice_components_bulk")
      call delete_file(ATM_FILE)
      call delete_file(ATM_LIST)
      n_ice = 0
   end subroutine test_engine_bit_exact_ice_components_bulk

   subroutine test_engine_bit_exact_ice_bulk_cdyn(error)
      !! The same with the C-grid EVP of the CICE port under the SIS2-derived ice: the bulk forcing blends the
      !! face stress `strocnxE/yN` of the last ice step at the top of the next one, so the checkpoint must
      !! carry it.
      type(error_type), allocatable, intent(out) :: error
      call write_atm_file(ATM_FILE, ATM_LIST, 255.0_wp, 6.0e-4_wp, -1.0_wp)
      call ice_round_trip(error, "sea_ice_components_bulk_cdyn")
      call delete_file(ATM_FILE)
      call delete_file(ATM_LIST)
   end subroutine test_engine_bit_exact_ice_bulk_cdyn

   subroutine test_engine_bit_exact_fw(error)
      !! The virtual fresh-water flux on the ice + components + bulk path, checkpoint mid thermo window
      !! (N_WRITE odd, `dt_therm_ratio = 2`): `salt_fw` is rewritten before every assembly from state the
      !! checkpoint carries (the prescribed rain is re-read at the top of the step), so it is not restart
      !! state and the resumed run must reproduce the straight one bit for bit.
      type(error_type), allocatable, intent(out) :: error
      call write_atm_file(ATM_FILE, ATM_LIST, 255.0_wp, 6.0e-4_wp, -1.0_wp)
      call ice_round_trip(error, "sea_ice_components_bulk_fw")
      call delete_file(ATM_FILE)
      call delete_file(ATM_LIST)
   end subroutine test_engine_bit_exact_fw

   subroutine test_engine_bit_exact_cice_fw(error)
      !! `scheme = "cice"` + `freshwater = "virtual"`, checkpoint mid thermo window (N_WRITE odd, ratio 2):
      !! the resumed run reproduces the straight one bit for bit, ice window mean included.
      type(error_type), allocatable, intent(out) :: error
      integer :: n_ice
      call write_synth_atm("mixed", "rsw_cice_atm.nc", "rsw_cice_atm.txt")
      call run_round_trip(error, "cice_bulk_fw", 3, 4, n_ice)
      call remove_synth_atm("rsw_cice_atm.nc", "rsw_cice_atm.txt")
   end subroutine test_engine_bit_exact_cice_fw

   subroutine fw_mass_round_trip(error, label, n_write)
      !! Straight vs checkpoint + warm restart, `freshwater = 'mass'`, every registry field bitwise (the
      !! carried `sf_fw_net` / `sf_Q_salt_tracer` included), with a guard that the volume really moved.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      integer, intent(in) :: n_write
      integer :: n_ice

      call write_synth_atm("mixed", "rsw_cice_atm.nc", "rsw_cice_atm.txt")
      call run_round_trip(error, label, n_write, 4, n_ice)
      call remove_synth_atm("rsw_cice_atm.nc", "rsw_cice_atm.txt")
   end subroutine fw_mass_round_trip

   subroutine test_engine_bit_exact_atm_slab(error)
      !! The slab atmosphere without ice, `dt_therm_ratio = 2`, checkpoint mid interval: its temperature and
      !! humidity come out of the checkpoint and the resumed run is the straight one bit for bit.
      type(error_type), allocatable, intent(out) :: error
      call fw_mass_round_trip(error, "fw_mass_atm_slab", 3)
   end subroutine test_engine_bit_exact_atm_slab

   subroutine test_engine_bit_exact_atm_slab_ref(error)
      !! The same with reference fluxes that grow in time: they are not in the checkpoint, the reader brings them back.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 12, NY = 10
      real(wp) :: f(NX, NY, 2)
      integer :: ncid, dx_, dy_, dt_, v(3), i, j, e1, e2

      do j = 1, NY
         do i = 1, NX
            f(i, j, 1) = 20.0_wp + 7.0_wp*real(mod(3*i + 5*j, 7), wp)
         end do
      end do
      f(:, :, 2) = 40.0_wp*f(:, :, 1)
      call nc_create_file(SLAB_REF_FILE, ncid)
      call nc_def_dim(ncid, "x", NX, dx_)
      call nc_def_dim(ncid, "y", NY, dy_)
      call nc_def_dim(ncid, "time", 2, dt_)
      call nc_def_var_3d(ncid, "aslab_shf", [dx_, dy_, dt_], v(1))
      call nc_def_var_3d(ncid, "aslab_evap", [dx_, dy_, dt_], v(2))
      call rdb_def_var_1d(ncid, "time", dt_, v(3))
      call nc_put_att(ncid, v(3), "units", "seconds since 2000-01-01 00:00:00")
      call nc_enddef(ncid)
      e1 = nf90_put_var(ncid, v(1), f)
      e2 = nf90_put_var(ncid, v(2), 1.0e-7_wp*f)
      call rdb_put_var_1d(ncid, v(3), [0.0_wp, 86400.0_wp])
      call nc_close(ncid)
      call check(error, e1 == 0 .and. e2 == 0, "the reference file could not be written")
      if (.not. allocated(error)) call fw_mass_round_trip(error, "fw_mass_atm_slab_ref", 3)
      call delete_file(SLAB_REF_FILE)
   end subroutine test_engine_bit_exact_atm_slab_ref

   subroutine test_engine_bit_exact_cice_atm_slab(error)
      !! The same over the CICE-port ice.
      type(error_type), allocatable, intent(out) :: error
      call fw_mass_round_trip(error, "cice_atm_slab", 3)
   end subroutine test_engine_bit_exact_cice_atm_slab

   subroutine test_engine_atm_slab_older_file(error)
      !! A checkpoint written without the slab resumes, and the slab starts cold: after the first publish it
      !! holds the file temperature, which one step shows as `temp_ref` = the published `tas`.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg_a, cfg_b
      real(wp) :: t_a, t_b
      integer :: step_b, ierr, g
      logical :: ok

      call write_synth_atm("mixed", "rsw_cice_atm.nc", "rsw_cice_atm.txt")
      checks: block
         call make_engine(ea, cfg_a, swap(case_nml("fw_mass_r2"), "lat_south = 60.0", "lat_south = 70.0"), ok)
         call check(error, ok, "engine A (no slab) setup failed")
         if (allocated(error)) exit checks
         t_a = 0.0_wp
         call advance(ea, cfg_a, t_a, 2, ok)
         call check(error, ok, "engine A failed before the checkpoint")
         if (allocated(error)) exit checks
         call ocean_state_restart_write(ea%state, ea%grid, ea%decomp, FN, t_a, 2, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "checkpoint write failed")
         if (allocated(error)) exit checks
         call engine_exit_data(ea)
         call engine_teardown(ea)
         call make_engine(eb, cfg_b, case_nml("fw_mass_atm_slab"), ok, restart_file=FN, t0=t_b, step0=step_b)
         call check(error, ok, "a checkpoint without the slab must resume with it")
         if (allocated(error)) exit checks
         call check(error, eb%state%atm_slab%valid == 0.0_wp, "the slab must start cold from such a file")
         if (allocated(error)) exit checks
         call engine_step(eb, DT, t_b, ierr=ierr)
         !$acc update self(eb%state%atm_slab%temp_ref, eb%state%atm%tas)
         g = eb%grid%nghost
         call check(error, all(eb%state%atm_slab%temp_ref(g + 1:g + 12, g + 1:g + 10) == &
                               eb%state%atm%tas(g + 1:g + 12, g + 1:g + 10)) .and. &
                    eb%state%atm%tas(g + 1, g + 1) > 200.0_wp, &
                    "the first published temperature must be the file one")
         if (allocated(error)) exit checks
         call engine_exit_data(eb)
         call engine_teardown(eb)
      end block checks
      call delete_file(FN)
      call remove_synth_atm("rsw_cice_atm.nc", "rsw_cice_atm.txt")
   end subroutine test_engine_atm_slab_older_file

   subroutine test_engine_bit_exact_fw_mass_r1(error)
      type(error_type), allocatable, intent(out) :: error
      call fw_mass_round_trip(error, "fw_mass_r1", 3)
   end subroutine test_engine_bit_exact_fw_mass_r1

   subroutine test_engine_bit_exact_fw_mass_ssp(error)
      type(error_type), allocatable, intent(out) :: error
      call fw_mass_round_trip(error, "fw_mass_ssp", 3)
   end subroutine test_engine_bit_exact_fw_mass_ssp

   subroutine test_engine_bit_exact_fw_mass_r2(error)
      !! Ratio 2, checkpoint mid thermo window (odd).
      type(error_type), allocatable, intent(out) :: error
      call fw_mass_round_trip(error, "fw_mass_r2", 3)
   end subroutine test_engine_bit_exact_fw_mass_r2

   subroutine test_engine_bit_exact_fw_mass_def(error)
      !! The deferred order (`diabatic_first = .false.`), checkpoint mid interval (odd): the snapshot assembled
      !! after step 3 is spent at step 4, so it must come out of the checkpoint.
      type(error_type), allocatable, intent(out) :: error
      call fw_mass_round_trip(error, "fw_mass_def", 3)
   end subroutine test_engine_bit_exact_fw_mass_def

   subroutine test_engine_fw_none_is_absent(error)
      !! `freshwater = 'none'` IS the knob absent: the whole restart registry and the carried surface fluxes
      !! are bitwise the same after four steps.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg_a, cfg_b
      type(snapshot_t) :: sa, sb
      real(wp) :: t_a, t_b
      integer :: n_ice
      logical :: ok

      call write_atm_file(ATM_FILE, ATM_LIST, 255.0_wp, 6.0e-4_wp, -1.0_wp)
      call make_engine(ea, cfg_a, case_nml("sea_ice_components_bulk"), ok)
      call check(error, ok, "engine (knob absent) setup")
      if (.not. allocated(error)) then
         call make_engine(eb, cfg_b, case_nml("sea_ice_components_bulk_none"), ok)
         call check(error, ok, "engine (knob 'none') setup")
      end if
      if (.not. allocated(error)) then
         t_a = 0.0_wp
         t_b = 0.0_wp
         call advance(ea, cfg_a, t_a, 4, ok)
         call check(error, ok, "engine (knob absent) steps")
      end if
      if (.not. allocated(error)) then
         call advance(eb, cfg_b, t_b, 4, ok)
         call check(error, ok, "engine (knob 'none') steps")
      end if
      if (.not. allocated(error)) then
         call take_snapshot(ea, sa)
         call take_snapshot(eb, sb)
         call compare(error, sa, sb, n_ice, "knob absent vs 'none'")
      end if
      call engine_exit_data(ea)
      call engine_teardown(ea)
      call engine_exit_data(eb)
      call engine_teardown(eb)
      call delete_file(ATM_FILE)
      call delete_file(ATM_LIST)
   end subroutine test_engine_fw_none_is_absent

   subroutine test_engine_fw_composition(error)
      !! SIS2-derived sea ice + the prescribed atmosphere, thermo every step: after the first outer step the
      !! two runs (knob on / off) are the same state, so the assembled `Q_salt` of the knob-on run must be the
      !! knob-off one plus exactly `-S_surf (lprec + fprec + evap)` (the open-water P - E term), and the
      !! knob-off `Q_salt` is the ice's `salt_ice` alone: nothing is counted twice and the ice keeps its own.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ev, en
      type(config_t) :: cfg_v, cfg_n
      real(wp), allocatable :: qs_v(:, :), qs_n(:, :), si_v(:, :), si_n(:, :), fw_v(:, :), lp(:, :), fp(:, :), ev_(:, :)
      real(wp), allocatable :: st(:, :)
      real(wp) :: t, e_fw, e_sum, e_ice, term, n_nz
      integer :: ierr, i, j, ng
      logical :: ok

      call write_atm_file(ATM_FILE, ATM_LIST, 255.0_wp, 6.0e-4_wp, -1.0_wp)
      call make_engine(ev, cfg_v, case_nml("sea_ice_components_bulk_fw_ratio1"), ok)
      call check(error, ok, "virtual engine setup")
      if (.not. allocated(error)) then
         call make_engine(en, cfg_n, swap(case_nml("sea_ice_components_bulk"), "dt_therm_ratio = 2", "dt_therm_ratio = 1"), ok)
         call check(error, ok, "knob-off engine setup")
      end if
      if (.not. allocated(error)) then
         t = 0.0_wp
         call engine_step(ev, DT, t, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call engine_step_ice(ev, cfg_v, DT, t, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call engine_step_finalize(ev, DT, t, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "virtual engine step")
      end if
      if (.not. allocated(error)) then
         t = 0.0_wp
         call engine_step(en, DT, t, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call engine_step_ice(en, cfg_n, DT, t, ierr=ierr)
         if (ierr == OCEAN_STATUS_OK) call engine_step_finalize(en, DT, t, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "knob-off engine step")
      end if
      if (.not. allocated(error)) then
         !$acc update self(ev%state%surface_flux%Q_salt, ev%state%surface_flux%salt_ice, ev%state%surface_flux%salt_fw)
         !$acc update self(ev%state%surface_flux%lprec, ev%state%surface_flux%fprec, ev%state%surface_flux%evap)
         !$acc update self(en%state%surface_flux%Q_salt, en%state%surface_flux%salt_ice)
         associate (cS => ev%state%multilayer%tracers(ev%state%multilayer%idx_salinity)%c)
            !$acc update self(cS)
            allocate (st, source=cS(:, :, ev%state%multilayer%nz_ml))
         end associate
         qs_v = ev%state%surface_flux%Q_salt
         si_v = ev%state%surface_flux%salt_ice
         fw_v = ev%state%surface_flux%salt_fw
         lp = ev%state%surface_flux%lprec
         fp = ev%state%surface_flux%fprec
         ev_ = ev%state%surface_flux%evap
         qs_n = en%state%surface_flux%Q_salt
         si_n = en%state%surface_flux%salt_ice
         ng = ev%grid%nghost
         e_fw = 0.0_wp
         e_sum = 0.0_wp
         e_ice = 0.0_wp
         n_nz = 0.0_wp
         do j = ng + 1, ng + ev%grid%ny_phys
            do i = ng + 1, ng + ev%grid%nx_phys
               term = -st(i, j)*(lp(i, j) + fp(i, j) + ev_(i, j))
               if (abs(term) > 0.0_wp) n_nz = n_nz + 1.0_wp
               e_fw = max(e_fw, abs(fw_v(i, j) - term)/(abs(term) + 1.0e-12_wp))
               e_sum = max(e_sum, abs(qs_v(i, j) - (qs_n(i, j) + term))/(abs(qs_v(i, j)) + 1.0e-12_wp))
               e_ice = max(e_ice, abs(qs_n(i, j) - si_n(i, j))/(abs(qs_n(i, j)) + 1.0e-12_wp), &
                           abs(si_v(i, j) - si_n(i, j))/(abs(si_n(i, j)) + 1.0e-12_wp))
            end do
         end do
         write (*, '(a,4es11.3)') "  fw sis2: worst rel err salt_fw, Q_salt sum, ice term, n:", e_fw, e_sum, e_ice, n_nz
         call check(error, n_nz > 50.0_wp, "the open-water P - E term is live in the cells compared")
         if (.not. allocated(error)) call check(error, e_fw < 1.0e-13_wp, "salt_fw = -S_surf (lprec + fprec + evap)")
         if (.not. allocated(error)) call check(error, e_sum < 1.0e-9_wp, &
                                                "Q_salt(on) = Q_salt(off) + salt_fw (ocean tendency = ice term + P - E)")
         if (.not. allocated(error)) call check(error, e_ice < 1.0e-12_wp, &
                                           "the ice's own salt term is the same with the knob on and is all Q_salt has with it off")
      end if
      call engine_exit_data(ev)
      call engine_teardown(ev)
      call engine_exit_data(en)
      call engine_teardown(en)
      call delete_file(ATM_FILE)
      call delete_file(ATM_LIST)
   end subroutine test_engine_fw_composition
   subroutine test_engine_bit_exact_bulk_bl(error)
      !! Warm restart of a bulk-forced run whose boundary layer reads the
      !! seam-ghost flux (checkpoint after 4 steps, 4 more).
      type(error_type), allocatable, intent(out) :: error
      call bulk_bl_resume(error, .false.)
   end subroutine test_engine_bit_exact_bulk_bl

   subroutine test_engine_old_checkpoint(error)
      !! See `bulk_bl_resume` with `corrupt = .true.`.
      type(error_type), allocatable, intent(out) :: error
      call bulk_bl_resume(error, .true.)
   end subroutine test_engine_old_checkpoint

   subroutine adopt_stress_fields(sa, sb)
      !! Copy `surface_stress_*` from `sa` into `sb`.  The bulk consumer
      !! rewrites the stress at the top of every step before anything reads
      !! it and it is not a restart-registry field, so the resume-point
      !! snapshot of a bulk-only run differs there by construction (also
      !! with the seam-flux refresh disabled): not what this test measures.
      type(snapshot_t), intent(in) :: sa
      type(snapshot_t), intent(inout) :: sb
      integer :: e
      do e = 1, sb%n
         if (sb%f(e)%tag(1:15) == "surface_stress_") sb%f(e)%a = sa%f(e)%a
      end do
   end subroutine adopt_stress_fields

   subroutine bulk_bl_resume(error, corrupt)
      !! Warm restart of the bulk + KPP periodic case, bitwise against the
      !! straight run at the resume point and after N_AFTER more steps.
      !! `corrupt`: emulate a checkpoint written BEFORE the seam-flux
      !! refresh existed (stale ghost bands in `Q_heat`/`Q_salt`) by
      !! overwriting the ghost columns of the live arrays right before the
      !! write; the resumed engine must repair them at setup, not on its
      !! first thermo-step assembly.
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: corrupt
      type(ocean_engine_t), target :: es, ea, eb
      type(config_t) :: cfg_s, cfg_a, cfg_b
      type(snapshot_t) :: ss0, ss, sb0, sb
      real(wp) :: t_s, t_a, t_b
      integer :: step_b, ierr, ng, n_ice
      logical :: ok
      integer, parameter :: NW = 4, NA = 4

      call write_atm_file(ATM_FILE, ATM_LIST, 255.0_wp, 6.0e-4_wp, -1.0_wp)
      ! ---- straight run, snapshot at the checkpoint step and at the end ----
      call make_engine(es, cfg_s, case_nml("bulk_bl_periodic"), ok)
      call check(error, ok, "straight engine setup failed")
      if (allocated(error)) return
      t_s = 0.0_wp
      call advance(es, cfg_s, t_s, NW, ok)
      call take_snapshot(es, ss0)
      call advance(es, cfg_s, t_s, NA, ok)
      call take_snapshot(es, ss)
      call engine_exit_data(es)
      call engine_teardown(es)
      ! ---- A: NW steps, corrupt the flux ghosts, write ----
      call make_engine(ea, cfg_a, case_nml("bulk_bl_periodic"), ok)
      call check(error, ok, "engine A setup failed")
      if (allocated(error)) return
      t_a = 0.0_wp
      call advance(ea, cfg_a, t_a, NW, ok)
      if (corrupt) then
         ng = ea%grid%nghost
         !$acc update self(ea%state%surface_flux%Q_heat)
         ea%state%surface_flux%Q_heat(1:ng, :) = 0.0_wp
         ea%state%surface_flux%Q_heat(ea%grid%nx_total - ng + 1:, :) = 0.0_wp
         !$acc update device(ea%state%surface_flux%Q_heat)
      end if
      call ocean_state_restart_write(ea%state, ea%grid, ea%decomp, FN, t_a, NW, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "checkpoint write failed")
      if (allocated(error)) return
      call engine_exit_data(ea)
      call engine_teardown(ea)
      ! ---- B: resume ----
      call make_engine(eb, cfg_b, case_nml("bulk_bl_periodic"), ok, restart_file=FN, &
                       t0=t_b, step0=step_b)
      call check(error, ok .and. eb%warm_restart, "engine B did not warm-restart")
      if (allocated(error)) return
      call take_snapshot(eb, sb0)
      call adopt_stress_fields(ss0, sb0)
      call compare(error, ss0, sb0, n_ice, "bulk BL resume: at the resume point")
      if (.not. allocated(error)) then
         call advance(eb, cfg_b, t_b, NA, ok)
         call take_snapshot(eb, sb)
         call compare(error, ss, sb, n_ice, "bulk BL resume: after the resumed steps")
      end if
      call engine_exit_data(eb)
      call engine_teardown(eb)
      call delete_file(FN)
      call delete_file(ATM_FILE)
      call delete_file(ATM_LIST)
   end subroutine bulk_bl_resume

   function probe_nml(ratio, ice_on, list) result(nml)
      !! The 6x6 spherical flat-100 m, 4-layer, 15 degC warm basin: the
      !! atmosphere-driven bulk forcing + components, ice enabled with NO ice
      !! present (default `conc_config`) or disabled.
      integer, intent(in) :: ratio
      logical, intent(in) :: ice_on
      character(len=*), intent(in) :: list
      character(len=:), allocatable :: nml
      character(len=2) :: sr
      write (sr, '(i0)') ratio
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[grid]"//NL// &
            "nx = 6"//NL// &
            "ny = 6"//NL// &
            "nghost = 3"//NL// &
            "dx = 1.0"//NL// &
            "dy = 1.0"//NL// &
            "[time]"//NL// &
            "t_end = 4800.0"//NL// &
            "dt_fixed = 600.0"//NL// &
            'start_date = "2000-06-21"'//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 4"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            'split_scheme = "pred_corr"'//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[ocean.eos]"//NL// &
            'eos = "wright"'//NL// &
            "[ocean.thermo]"//NL// &
            "enable_thermodynamics = true"//NL// &
            "[ocean.forcing]"//NL// &
            "enable_components = true"//NL// &
            "[ocean.bulk_flux]"//NL// &
            "enable = true"//NL// &
            "n_iter = 5"//NL// &
            "z_wind = 10.0"//NL// &
            "z_ta = 10.0"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = 15.0"//NL// &
            "initial_salinity = 35.0"//NL// &
            atm_group(list)// &
            "[ocean.vmix]"//NL// &
            "dt_therm_ratio = "//trim(sr)//NL// &
            "[ocean.ice]"//NL// &
            "enable = "//trim(merge("true ", "false", ice_on))//NL// &
            "[ocean.grid]"//NL// &
            'grid_config = "spherical"'//NL// &
            "lon_west = 0.0"//NL// &
            "lat_south = 20.0"//NL// &
            "rad_earth = 6.371e6"//NL// &
            'coriolis_scheme = "planetary"'//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "flat"'//NL// &
            "max_depth = 100.0"//NL// &
            "[ocean.bc]"//NL// &
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function probe_nml

   subroutine run_probe(ratio, ice_on, list, nsteps, t_top, ok)
      !! Run the probe `nsteps` steps; return the surface-layer temperature.
      integer, intent(in) :: ratio, nsteps
      logical, intent(in) :: ice_on
      character(len=*), intent(in) :: list
      real(wp), allocatable, intent(out) :: t_top(:, :)
      logical, intent(out) :: ok
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      real(wp) :: t
      integer :: nz, it

      call make_engine(e, cfg, probe_nml(ratio, ice_on, list), ok)
      if (.not. ok) return
      t = 0.0_wp
      call advance(e, cfg, t, nsteps, ok)
      if (ok) then
         nz = e%state%multilayer%nz_ml
         it = e%state%multilayer%idx_temperature
         !$acc update self(e%state%multilayer%tracers(it)%c)
         t_top = e%state%multilayer%tracers(it)%c(:, :, nz)
      end if
      call engine_exit_data(e)
      call engine_teardown(e)
   end subroutine run_probe

   subroutine test_engine_icefree_sw(error)
      !! The regression for "ice enabled => the ocean receives no shortwave".
      !! Surface-layer warming caused by the shortwave (T at rsds = 400 minus
      !! T at rsds = 0) must be the SAME with ice enabled (no ice present) as
      !! with ice disabled, at `dt_therm_ratio` 1 and 3 -- and nonzero.
      !! Before the fix the ice-enabled warming was exactly 0.
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: t4_on(:, :), t0_on(:, :), t4_off(:, :), t0_off(:, :)
      real(wp) :: d_on, d_off
      integer :: ratios(2), k, ip, jp
      logical :: ok

      call write_atm_file(ATM_FILE, ATM_LIST, 288.0_wp, 6.0e-3_wp, 400.0_wp)
      call write_atm_file(ATM_SW0_FILE, ATM_SW0_LIST, 288.0_wp, 6.0e-3_wp, 0.0_wp)
      ratios = [1, 3]
      do k = 1, 2
         call run_probe(ratios(k), .true., ATM_LIST, 6, t4_on, ok)
         call check(error, ok, "probe (ice on, sw 400) failed")
         if (allocated(error)) exit
         call run_probe(ratios(k), .true., ATM_SW0_LIST, 6, t0_on, ok)
         call check(error, ok, "probe (ice on, sw 0) failed")
         if (allocated(error)) exit
         call run_probe(ratios(k), .false., ATM_LIST, 6, t4_off, ok)
         call check(error, ok, "probe (ice off, sw 400) failed")
         if (allocated(error)) exit
         call run_probe(ratios(k), .false., ATM_SW0_LIST, 6, t0_off, ok)
         call check(error, ok, "probe (ice off, sw 0) failed")
         if (allocated(error)) exit
         ip = 3 + 3
         jp = 3 + 3
         d_on = t4_on(ip, jp) - t0_on(ip, jp)
         d_off = t4_off(ip, jp) - t0_off(ip, jp)
         call check(error, d_off > 1.0e-6_wp, "precondition: shortwave warms the ice-disabled run")
         if (allocated(error)) exit
         call check(error, abs(d_on - d_off) <= 1.0e-9_wp*d_off, &
                    "ice-enabled shortwave warming equals the ice-disabled value (ratio "// &
                    itoa(ratios(k))//")")
         if (allocated(error)) exit
      end do
      call delete_file(ATM_FILE)
      call delete_file(ATM_LIST)
      call delete_file(ATM_SW0_FILE)
      call delete_file(ATM_SW0_LIST)
   end subroutine test_engine_icefree_sw

   subroutine ice_round_trip(error, label)
      !! N_WRITE = 5 (odd) with `dt_therm_ratio = 2`: the checkpoint lands
      !! mid thermo window; N_AFTER = 4 then closes two more windows.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      integer :: n_ice
      call run_round_trip(error, label, 5, 4, n_ice)
      if (allocated(error)) return
      call check(error, n_ice >= 20, "the ice registry fields were not compared")
   end subroutine ice_round_trip

   subroutine delete_file(fname)
      character(len=*), intent(in) :: fname
      integer :: u, ios
      logical :: exists
      inquire (file=fname, exist=exists)
      if (.not. exists) return
      open (newunit=u, file=fname, status="old", iostat=ios)
      if (ios == 0) close (u, status="delete")
   end subroutine delete_file

end module test_ocean_restart_engine
