!! Serial (single-rank, no MPI) smoke test for the periodic-seam / sponge-seam-ghost bug: a periodic
!! axis relaxed by a sponge on the orthogonal edge must complete on one rank with a finite, bounded
!! closed-budget `mass_out`. It does not fail with the fix reverted. The regression gate is the MPI
!! twin (`tests/mpi/test_ocean_decomp_bitid_mpi.F90 :: periodic_sponge`,
!! `check_periodic_sponge_serial_out`), which compares the single-rank reference with every
!! decomposed run bit for bit.
!!
!! The bug: the post-sponge seam-ghost refresh in `rdb_ocean_dyn.F90` was gated on
!! `ocean_halo_is_decomposed_x/y()`. On one rank with a periodic axis that gate is false, so the
!! periodic ghost copies of the relaxed physical cells kept their un-relaxed values, which the
!! corrector's advection then read. The refresh now runs unconditionally: the halo calls no-op where
!! nothing is needed and re-wrap a single-rank periodic axis.
!!
!! Why only a smoke test: on this 26x18, 48-step toy grid, `mass_out` is dominated by discretisation
!! noise that varies with the toolchain, so the sign and size of the fixed-versus-broken difference
!! are not stable, and no fixed threshold can both pass everywhere and reliably fail without the
!! fix. `periodic_sponge_seam_out_is_finite_and_bounded` therefore asserts only that the run
!! completes and `mass_out` stays finite and under `MASS_OUT_CEILING`. It catches a NaN or a crash,
!! not the seam bug itself. The `RDB_ENABLE_MPI=OFF` build still runs this configuration.
module test_ocean_budget_periodic_sponge_serial
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use pic_types, only: dp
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

   public :: collect_ocean_budget_periodic_sponge_serial_tests

   integer, parameter :: NX_G = 26
   integer, parameter :: NY_G = 18
   integer, parameter :: N_STEPS = 48
   real(wp), parameter :: DT = 900.0_wp
   real(wp), parameter :: MASS_OUT_CEILING = 1.0e-2_wp
      !! Generous and toolchain-portable: well above the discretisation noise of this toy grid, so
      !! it catches a NaN or a runaway, not the seam bug.

   logical :: comm_inited = .false.

contains

   subroutine collect_ocean_budget_periodic_sponge_serial_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("periodic_sponge_seam_out_is_finite_and_bounded", &
                               test_periodic_sponge_seam_out) &
                  ]
   end subroutine collect_ocean_budget_periodic_sponge_serial_tests

   subroutine ensure_comm()
      !! Same reasoning as `test_ocean_cavity_freshwater::ensure_comm`: on
      !! an `RDB_ENABLE_MPI=ON` build the first collective in `engine_setup`
      !! / `ocean_console_stats_report` hits `MPI_Comm_f2c` before
      !! `MPI_Init` without this. No-op-equivalent on the single-rank
      !! backend. Finalised by the shared per-test main.
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine ensure_comm

   function channel_nml() result(nml)
      !! Periodic west/east, sponge-relaxed north edge, closed south --
      !! same shape as the MPI companion case `periodic_sponge`
      !! (`tests/mpi/test_ocean_decomp_bitid_mpi.F90`).
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=16) :: snx, sny

      write (snx, '(i0)') NX_G
      write (sny, '(i0)') NY_G
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 86400.0"//NL// &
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
            'south = "wall"'//NL// &
            'north = "sponge"'//NL// &
            "sponge_width = 3"//NL// &
            "sponge_strength = 1.0e-4"//NL// &
            "sponge_relax_tracers = true"//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function channel_nml

   subroutine run_and_get_mass_out(mass_out, ok)
      !! Configure a real single-rank engine (no compute_rank/compute_size
      !! override -- production default), step N_STEPS, and read the
      !! EFP-reduced `mass_out` exactly as the console does.
      real(wp), intent(out) :: mass_out
      logical, intent(out) :: ok
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      type(console_stats_t) :: cstats
      type(console_snapshot_t) :: csnap
      integer :: ierr, n
      real(dp) :: t

      ok = .false.
      mass_out = 0.0_wp
      call ensure_comm()
      call read_config_from_toml_string(channel_nml(), cfg, ierr=ierr)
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
                                         snapshot=csnap)
         mass_out = csnap%budget%mass_out
         ok = ieee_is_finite(mass_out)
      end if
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine run_and_get_mass_out

   subroutine test_periodic_sponge_seam_out(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: mass_out
      logical :: ok

      call run_and_get_mass_out(mass_out, ok)
      call check(error, ok, "periodic-sponge run failed to complete, or mass_out is non-finite")
      if (allocated(error)) return

      call check(error, abs(mass_out) <= MASS_OUT_CEILING, &
                 "periodic-channel mass_out exceeded the toolchain-portable smoke ceiling -- "// &
                 "see tests/mpi/test_ocean_decomp_bitid_mpi.F90 :: periodic_sponge for the "// &
                 "tight regression")
   end subroutine test_periodic_sponge_seam_out

end module test_ocean_budget_periodic_sponge_serial
