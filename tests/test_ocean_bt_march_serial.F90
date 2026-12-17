!! SERIAL (single-rank, no MPI) engine drives for the two default-off BT
!! Pass-1 face-thickness marches, `[ocean.bt] use_cont_type` and
!! `[ocean.bt] upstream_h_face`:
!!
!!   * `use_cont_type = true` (+ `cont_corr_bounds = true`): the
!!     flux-bounded BT_cont continuity (MOM6 USE_BT_CONT_TYPE +
!!     BT_CONT_CORR_BOUNDS).  Covers the BTCL_u/BTCL_v coefficient-pack
!!     allocation and device attachment in `configure_ocean_bt`, and the
!!     `rdb_bt_cont_type` closure running every inner step.
!!   * `upstream_h_face = true`: the upstream-PPM h_face march, its
!!     h_face_up_x/y slot allocation, and the upstream face-thickness
!!     branch of the BT chain.
!!
!! Deliberately separate cases: both knobs replace the SAME Pass-1
!! face-thickness logic (the reason `[ocean.wetdry] enable` is mutually
!! exclusive with either), and their untested composition stays out of both.
!! Both run on a plain all-wall box: `bt_halo > 0` is refused with either
!! knob (ghost bands not widened in v1), wetdry is off, no edge is Chapman.
!!
!! Both are completes-and-finite smokes on the budget-sponge exemplar's run
!! idiom (`test_ocean_budget_periodic_sponge_serial.F90`): 3 outer steps,
!! then the reproducing-sum console snapshot must be finite with a closed
!! mass budget under the same generous ceiling (all walls, so no boundary
!! flux can unbalance it).
module test_ocean_bt_march_serial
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

   public :: collect_ocean_bt_march_serial_tests

   integer, parameter :: NX_G = 12
   integer, parameter :: NY_G = 10
   integer, parameter :: N_STEPS = 3
   real(wp), parameter :: DT = 900.0_wp
   real(wp), parameter :: MASS_OUT_CEILING = 1.0e-2_wp
      !! Same toolchain-portable smoke ceiling as the budget-sponge exemplar
      !! (two-plus orders of magnitude above its measured noise floor).

   logical :: comm_inited = .false.

contains

   subroutine collect_ocean_bt_march_serial_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("bt_cont_type_walls_completes_finite", &
                               test_bt_cont_type_walls), &
                  new_unittest("bt_upstream_h_face_walls_completes_finite", &
                               test_bt_upstream_h_face_walls) &
                  ]
   end subroutine collect_ocean_bt_march_serial_tests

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

   function march_nml(bt_extra) result(nml)
      !! Shared all-wall box TOML: the budget-sponge exemplar's toy shape
      !! plus one extra `[ocean.bt]` line (the march knob under test and
      !! its companions).  Everything the two marches refuse -- bt_halo,
      !! wetdry, Chapman edges -- stays at its default-off value.
      character(len=*), intent(in) :: bt_extra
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
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            'split_scheme = "pred_corr"'//NL// &
            bt_extra//NL// &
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
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function march_nml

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

   subroutine assert_snapshot(error, ok, snap, label)
      !! Shared completes-and-finite assertions, with a per-case label so
      !! a failure names its case.  Both cases are all-wall, so the
      !! closed-budget ceiling always applies.
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: ok
      type(console_snapshot_t), intent(in) :: snap
      character(len=*), intent(in) :: label

      call check(error, ok, &
                 label//" run failed to complete, or a console total is non-finite")
      if (allocated(error)) return
      call check(error, abs(snap%budget%mass_out) <= MASS_OUT_CEILING, &
                 label//" mass_out exceeded the toolchain-portable smoke ceiling")
      if (allocated(error)) return
      call check(error, snap%total_ke >= 0.0_wp, &
                 label//" total_ke must be finite and non-negative")
   end subroutine assert_snapshot

   subroutine test_bt_cont_type_walls(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: NL = new_line("a")
      type(console_snapshot_t) :: snap
      logical :: ok

      call run_case(march_nml("use_cont_type = true"//NL// &
                              "cont_corr_bounds = true"), ok, snap)
      call assert_snapshot(error, ok, snap, "bt_cont_type wall box:")
   end subroutine test_bt_cont_type_walls

   subroutine test_bt_upstream_h_face_walls(error)
      type(error_type), allocatable, intent(out) :: error
      type(console_snapshot_t) :: snap
      logical :: ok

      call run_case(march_nml("upstream_h_face = true"), ok, snap)
      call assert_snapshot(error, ok, snap, "bt_upstream_h_face wall box:")
   end subroutine test_bt_upstream_h_face_walls

end module test_ocean_bt_march_serial
