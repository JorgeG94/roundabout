!! SERIAL (single-rank, no MPI) engine drives for three default-off dyn-core
!! paths that only a full engine run reaches:
!!
!!   * `[ocean.mpi] poison_ghosts` on a DOUBLY-PERIODIC box: every ghost band
!!     is exchange-owned, so all four flags fire each outer step and the NaN
!!     written at each step top must be erased by the local periodic wrap
!!     before any kernel reads it; a stale-ghost read shows up as a NaN in
!!     the EFP console totals. (Band masks: `test_ocean_ghost_poison.F90`.)
!!   * The `[ocean.debug]` forensic meters -- budget, ke_attr (with a
!!     [start, end] step window) and chksum (start step, interior reduction)
!!     -- whose engine wiring and step-window gates in `rdb_ocean_setup_vmix`
!!     no other serial run reaches (kernels: `test_ocean_ke_probe.F90`).
!!   * `[ocean.bt] bt_halo = 2` on an all-wall box: the wide-halo BT march
!!     the engine auto-enables when `bt_halo > 0`, in its own case because
!!     poison + wide halo together has never been exercised.
!!
!! All are completes-and-finite smokes on the budget-sponge exemplar's toy
!! shape (`test_ocean_budget_periodic_sponge_serial.F90`): 3 outer steps,
!! then the reproducing-sum console snapshot must be finite with a closed
!! mass budget under the same generous ceiling. The poison case also sets
!! `[ocean.vmix] use_kpp = false`, reaching the otherwise-unreachable
!! KPP-disabled branch of the vmix assembly; with KPP, EPBL and MLE off,
!! nothing consumes the tau ghost bands the poison re-NaNs every step but
!! the seam refresh only refills at configure and file blends.
module test_ocean_poison_btwide_serial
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

   public :: collect_ocean_poison_btwide_serial_tests

   integer, parameter :: NX_G = 12
   integer, parameter :: NY_G = 10
   integer, parameter :: N_STEPS = 3
   real(wp), parameter :: DT = 900.0_wp
   real(wp), parameter :: MASS_OUT_CEILING = 1.0e-2_wp
      !! Same toolchain-portable smoke ceiling as the budget-sponge exemplar
      !! (two-plus orders of magnitude above its measured noise floor; this
      !! file's 3-step runs are far shorter still).

   logical :: comm_inited = .false.

contains

   subroutine collect_ocean_poison_btwide_serial_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("poison_ghosts_doubly_periodic_completes_finite", &
                               test_poison_ghosts_doubly_periodic), &
                  new_unittest("bt_wide_halo_walls_completes_finite", &
                               test_bt_wide_halo_walls) &
                  ]
   end subroutine collect_ocean_poison_btwide_serial_tests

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

   function poison_nml() result(nml)
      !! Doubly-periodic box with every forensic meter on and the ghost
      !! bands poisoned: the heaviest default-off configuration the serial
      !! engine accepts.  The ke_attr window [2, 2] makes step 1 sample
      !! nothing (before the window), step 2 sample, step 3 sample nothing
      !! again (past it); chksum starts at step 2 with its end unbounded,
      !! covering the other gate combination.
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
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.vmix]"//NL// &
            "use_kpp = false"//NL// &
            "[ocean.debug]"//NL// &
            "budget = true"//NL// &
            "ke_attr = true"//NL// &
            "ke_attr_start_step = 2"//NL// &
            "ke_attr_end_step = 2"//NL// &
            "chksum = true"//NL// &
            "chksum_start_step = 2"//NL// &
            "chksum_interior = true"//NL// &
            "[ocean.mpi]"//NL// &
            "poison_ghosts = true"//NL// &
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
            'west = "periodic"'//NL// &
            'east = "periodic"'//NL// &
            'south = "periodic"'//NL// &
            'north = "periodic"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function poison_nml

   function btwide_nml() result(nml)
      !! All-wall box with the wide-halo BT march-in on: explicit
      !! `bt_halo = 2` (the -1 auto would pick 0 on one rank), every
      !! bt_halo exclusion (wetdry, use_cont_type, upstream_h_face,
      !! chapman, cavity, tripolar) left at its default-off value.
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
            "bt_halo = 2"//NL// &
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
   end function btwide_nml

   subroutine run_case(nml, ok, snap)
      !! Configure a real single-rank engine from a TOML case (no
      !! compute_rank/compute_size override -- production default), step
      !! N_STEPS, and capture the EFP-reduced console snapshot exactly as
      !! the console does.  `ok` folds completion AND finiteness of every
      !! console total: the reproducing sums launder any NaN that leaked
      !! into a prognostic field, so a NaN reads back as NaN here.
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
      !! Shared completes-and-finite assertions, with a per-case label so a
      !! failure names its case.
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

   subroutine test_poison_ghosts_doubly_periodic(error)
      type(error_type), allocatable, intent(out) :: error
      type(console_snapshot_t) :: snap
      logical :: ok

      call run_case(poison_nml(), ok, snap)
      call assert_snapshot(error, ok, snap, "poison_ghosts doubly-periodic:")
   end subroutine test_poison_ghosts_doubly_periodic

   subroutine test_bt_wide_halo_walls(error)
      type(error_type), allocatable, intent(out) :: error
      type(console_snapshot_t) :: snap
      logical :: ok

      call run_case(btwide_nml(), ok, snap)
      call assert_snapshot(error, ok, snap, "bt_halo=2 wall box:")
   end subroutine test_bt_wide_halo_walls

end module test_ocean_poison_btwide_serial
