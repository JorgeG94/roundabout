!! SERIAL (single-rank, no MPI) engine drives for the default-off vmix-group
!! knobs that no serial engine test reaches today.  Two all-wall cases, both
!! held to the closed-budget `mass_out` ceiling:
!!
!!   * Case A -- spherical sigma kitchen sink: the body-tide exemplar's
!!     spherical grid with every default-off vmix-group closure enabled at
!!     once (direct stress + EPBL with the Langmuir tilt, fox-kemper in the
!!     Bodner form, kappa-shear, double diffusion, and the Henyey
!!     background on the non-cartesian grid it requires) plus the scalar
!!     knobs riding along: the kv/kd caps with two smoothing passes, the
!!     vmix guard, MOM6 harmonic horizontal-velocity diffusion, the
!!     advective-CFL velocity truncation, channel drag, positive-definite
!!     continuity with the volume CFL, the Angstrom floor on sigma, ppm_h3
!!     advection with weno5 reconstruction, and the ideal-age tracer with a
!!     growing surface value.  Exercises the configure-time latches,
!!     warnings and rank-0 log lines of `rdb_ocean_setup_vmix` plus three
!!     outer steps of the real kernels.
!!   * Case B -- cartesian lagrangian conservative floor: the staircase
!!     exemplar's recipe with the conservative minimum-thickness floor on
!!     (`conservative_floor = true` + `angstrom_h > 0`), the only lagrangian
!!     combination passing the isopycnal-floor guards in `configure_ocean_drag`.
!!
!! Both are completes-and-finite smokes on the budget-sponge exemplar's run
!! idiom (`test_ocean_budget_periodic_sponge_serial.F90`): 3 outer steps,
!! then a finite reproducing-sum console snapshot within that ceiling.
module test_ocean_vmix_kitchen_sink_serial
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_console_stats, only: console_stats_t, console_snapshot_t
   use rdb_ocean_console_stats, only: ocean_console_stats_report
   use rdb_ocean_budgets, only: ocean_budget_stage_weight
   use rdb_ocean_dyn, only: SPLIT_SCHEME_PRED_CORR
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   implicit none
   private

   public :: collect_ocean_vmix_kitchen_sink_serial_tests

   integer, parameter :: NX_G = 12
   integer, parameter :: NY_G = 10
   integer, parameter :: N_STEPS = 3
   real(wp), parameter :: DT = 900.0_wp
   real(wp), parameter :: MASS_OUT_CEILING = 1.0e-2_wp
      !! Same toolchain-portable smoke ceiling as the budget-sponge exemplar
      !! (two-plus orders of magnitude above its measured noise floor).

   logical :: comm_inited = .false.

contains

   subroutine collect_ocean_vmix_kitchen_sink_serial_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("spherical_kitchen_sink_completes_finite", &
                               test_spherical_kitchen_sink), &
                  new_unittest("lagrangian_conservative_floor_completes_finite", &
                               test_lagrangian_conservative_floor) &
                  ]
   end subroutine collect_ocean_vmix_kitchen_sink_serial_tests

   subroutine ensure_comm()
      !! Same reasoning as the budget-sponge exemplar: on an
      !! `RDB_ENABLE_MPI=ON` build the first collective in `engine_setup` /
      !! `ocean_console_stats_report` hits `MPI_Comm_f2c` before `MPI_Init`
      !! without this.  No-op-equivalent on the single-rank backend.
      !! Finalised by the shared per-test main.
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine ensure_comm

   function spherical_kitchen_sink_nml() result(nml)
      !! Case A: the body-tide exemplar's spherical sigma box (dx/dy in
      !! degrees, planetary Coriolis from latitude, flat 500 m bed, all
      !! walls) minus the tide itself, with a real wind so the direct
      !! stress, EPBL and Langmuir tilt have something to chew on, and
      !! every default-off vmix-group closure + scalar knob switched on.
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=16) :: snx, sny

      write (snx, '(i0)') NX_G
      write (sny, '(i0)') NY_G
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 2700.0"//NL// &
            "dt_fixed = 900.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 4"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = 12.0"//NL// &
            "initial_salinity = 35.0"//NL// &
            "T_init_surface = 20.0"//NL// &
            "T_init_bottom = 4.0"//NL// &
            "[grid]"//NL// &
            "nx = "//trim(snx)//NL// &
            "ny = "//trim(sny)//NL// &
            "nghost = 3"//NL// &
            "dx = 0.25"//NL// &
            "dy = 0.25"//NL// &
            "[ocean.grid]"//NL// &
            'grid_config = "spherical"'//NL// &
            "lon_west = 20.0"//NL// &
            "lat_south = -30.0"//NL// &
            "rad_earth = 6.371e6"//NL// &
            'coriolis_scheme = "planetary"'//NL// &
            "[physics]"//NL// &
            "wind_stress_x = 0.05"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "flat"'//NL// &
            "max_depth = 500.0"//NL// &
            "[ocean.bc]"//NL// &
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            'split_scheme = "pred_corr"'//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.continuity]"//NL// &
            "positive_definite = true"//NL// &
            "vol_cfl = true"//NL// &
            "[ocean.isopycnal]"//NL// &
            "angstrom_h = 1.0e-3"//NL// &
            "reset_vanished_u = true"//NL// &
            "cfl_ignore_vanished = true"//NL// &
            "[ocean.bdrag]"//NL// &
            "channel_drag = true"//NL// &
            "cdrag_side = 2.0e-3"//NL// &
            "[ocean.pgf]"//NL// &
            "cfl_trunc = 2.0"//NL// &
            "[ocean.vmix]"//NL// &
            "use_closure = true"//NL// &
            "direct_stress = true"//NL// &
            "kv_max = 1.0"//NL// &
            "kd_max = 0.1"//NL// &
            "kd_smooth_iterations = 2"//NL// &
            "vmix_guard = true"//NL// &
            "bkgnd_henyey = true"//NL// &
            'tracer_advection_scheme = "ppm_h3"'//NL// &
            'tracer_recon = "weno5"'//NL// &
            "[ocean.vdiff]"//NL// &
            "hvel_mom6 = true"//NL// &
            "hvel_harmonic = true"//NL// &
            "hvel_upwind = false"//NL// &
            "[ocean.epbl]"//NL// &
            "enable = true"//NL// &
            "use_lt = true"//NL// &
            "[ocean.foxkemper]"//NL// &
            "enable = true"//NL// &
            "use_bodner = true"//NL// &
            "[ocean.ddiff]"//NL// &
            "enable = true"//NL// &
            "[ocean.kappa_shear]"//NL// &
            "enable = true"//NL// &
            "vertex_geomean_kdmin = 1.0e-9"//NL// &
            "vertex_geometric_mean = false"//NL// &
            "[ocean.tracers]"//NL// &
            "enable_ideal_age = true"//NL// &
            "ideal_age_young_val = 1.0e-3"//NL// &
            "ideal_age_sfc_growth_rate = 1.0e-8"//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function spherical_kitchen_sink_nml

   function lagrangian_floor_nml() result(nml)
      !! Case B: the staircase exemplar's cartesian lagrangian recipe
      !! (self-contained copy -- `staircase_nml` is private to its module)
      !! trimmed to the 3-step smoke horizon and flat topography (no C-API
      !! bathymetry staging), with the conservative minimum-thickness floor
      !! on.  No `[ocean.bc]` block: the default is walls on every edge, so
      !! the closed mass budget must balance.
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[grid]"//NL// &
            "nx = 24"//NL// &
            "ny = 16"//NL// &
            "dx = 20000.0"//NL// &
            "dy = 20000.0"//NL// &
            "nghost = 4"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 10"//NL// &
            "[time]"//NL// &
            "t_end = 2700.0"//NL// &
            "dt_fixed = 900.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = 1.0e-4"//NL// &
            "wind_stress_x = 0.1"//NL// &
            "wind_stress_y = 0.0"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = 9.0"//NL// &
            "initial_salinity = 34.8"//NL// &
            "T_init_surface = 16.0"//NL// &
            "T_init_bottom = 3.0"//NL// &
            "S_init_surface = 34.6"//NL// &
            "S_init_bottom = 35.0"//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "flat"'//NL// &
            "max_depth = 2000.0"//NL// &
            'wind_config = "constant"'//NL// &
            "coriolis_beta = 2.0e-11"//NL// &
            "coriolis_y_ref = 160000.0"//NL// &
            "[ocean.thermo]"//NL// &
            "enable_thermodynamics = true"//NL// &
            "q_heat = -60.0"//NL// &
            "[ocean.eos]"//NL// &
            'eos = "wright"'//NL// &
            "[ocean.pgf]"//NL// &
            'form = "fv_mom6"'//NL// &
            "[ocean.coriolis]"//NL// &
            'form = "sadourny_energy"'//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            "c_smag = 0.15"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.bdrag]"//NL// &
            'form = "quadratic"'//NL// &
            "cd = 0.003"//NL// &
            "bg_vel = 0.05"//NL// &
            "hbbl = 10.0"//NL// &
            "[ocean.vmix]"//NL// &
            "use_closure = true"//NL// &
            "use_kpp = true"//NL// &
            "[ocean.isopycnal]"//NL// &
            "conservative_floor = true"//NL// &
            "angstrom_h = 1.0e-3"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            'split_scheme = "pred_corr"'//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "lagrangian"'//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function lagrangian_floor_nml

   subroutine run_case(nml, ok, snap)
      !! Configure a real single-rank engine from a TOML case, step
      !! N_STEPS, and capture the EFP-reduced console snapshot exactly as
      !! the console does.  `ok` folds completion AND finiteness of every
      !! console total: the reproducing sums read back any NaN that leaked
      !! into a prognostic field.
      character(len=*), intent(in) :: nml
      logical, intent(out) :: ok
      type(console_snapshot_t), intent(out) :: snap
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      type(console_stats_t) :: cstats
      integer :: ierr, n
      real(wp) :: t

      ok = .false.
      snap = console_snapshot_t()
      call ensure_comm()
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_setup(engine, cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(engine, cfg)

      t = 0.0_wp
      ierr = OCEAN_STATUS_OK
      do n = 1, N_STEPS
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) exit
         t = t + DT
      end do
      if (ierr == OCEAN_STATUS_OK) then
         call ocean_console_stats_report(cstats, engine%grid, engine%state%metrics, &
                                         engine%state%multilayer, t, DT, N_STEPS, &
                                         compute_rank=0, reproducing_sums=.true., &
                                         budget_stage_weight=ocean_budget_stage_weight( &
                                         engine%state%dyn%split_scheme == SPLIT_SCHEME_PRED_CORR), &
                                         snapshot=snap)
         ok = ieee_is_finite(snap%total_mass) .and. ieee_is_finite(snap%total_ke) .and. &
              ieee_is_finite(snap%total_salt) .and. ieee_is_finite(snap%total_heat) .and. &
              ieee_is_finite(snap%budget%mass_out)
      end if
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine run_case

   subroutine assert_snapshot(error, ok, snap, label, budget_closed)
      !! Shared completes-and-finite assertions.  `budget_closed` selects
      !! the closed-budget `mass_out` ceiling: only all-wall cases are held
      !! to it -- an open/tidal boundary's raw out term is physical flux.
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: ok
      type(console_snapshot_t), intent(in) :: snap
      character(len=*), intent(in) :: label
      logical, intent(in) :: budget_closed

      call check(error, ok, &
                 label//" run failed to complete, or a console total is non-finite")
      if (allocated(error)) return
      if (budget_closed) then
         call check(error, abs(snap%budget%mass_out) <= MASS_OUT_CEILING, &
                    label//" mass_out exceeded the toolchain-portable smoke ceiling")
         if (allocated(error)) return
      end if
      call check(error, snap%total_ke >= 0.0_wp, &
                 label//" total_ke must be finite and non-negative")
   end subroutine assert_snapshot

   subroutine test_spherical_kitchen_sink(error)
      type(error_type), allocatable, intent(out) :: error
      type(console_snapshot_t) :: snap
      logical :: ok

      call run_case(spherical_kitchen_sink_nml(), ok, snap)
      call assert_snapshot(error, ok, snap, "spherical vmix kitchen sink:", .true.)
   end subroutine test_spherical_kitchen_sink

   subroutine test_lagrangian_conservative_floor(error)
      type(error_type), allocatable, intent(out) :: error
      type(console_snapshot_t) :: snap
      logical :: ok

      call run_case(lagrangian_floor_nml(), ok, snap)
      call assert_snapshot(error, ok, snap, "lagrangian conservative-floor box:", .true.)
   end subroutine test_lagrangian_conservative_floor

end module test_ocean_vmix_kitchen_sink_serial
