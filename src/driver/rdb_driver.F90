!! Driver: full compute-rank lifecycle for the Roundabout solver.
module rdb_driver
   !! Runs setup, time stepping, I/O, and teardown for a compute rank.
   !! `app/main.F90` uses `driver_run(cfg)` as the ocean entry point.
   use rdb_constants, only: wp
   use rdb_config, only: config_t
   ! Setup and stepping are shared with the API and bench through rdb_ocean_engine.
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_ice, engine_step_finalize, &
                               engine_exit_data, engine_teardown, diag_vgrid_from_name
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_ocean_console, only: ocean_console_t
   use rdb_restart_schedule, only: restart_schedule_t
   use rdb_sim_clock, only: sim_clock_t
   use pic_logger, only: logger => global_logger, &
                         debug_level, verbose_level, info_level, &
                         performance_level, warning_level, error_level
   use pic_types, only: int64, dp
   use pic_timer, only: timer_type
   use rdb_comm_env, only: comm_env_rank, comm_env_abort, comm_env_compute_rank, &
                           comm_env_compute_size
   use rdb_profiler, only: profiler_init, profiler_start, profiler_stop, &
                           profiler_report, profiler_end
   use rdb_mem_report, only: mem_host_rss_bytes, mem_log_state_budget, &
                             mem_log_device_actuals, mem_set_counted_budget
   use pic_knowledge, only: get_knowledge
   implicit none
   private

   public :: driver_run
   public :: driver_validate
   public :: configure_log_level
   public :: diag_vgrid_from_name

   type :: mpi_info_t
      !! This rank's place in the communicators, read once from `rdb_comm_env`
      !! after `comm_env_setup_roles`.
      integer :: rank = -1
         !! Rank in the world communicator; names the per-rank output files.
      integer :: compute_rank = -1
         !! Rank in the compute communicator.
      integer :: compute_size = 0
         !! Number of compute ranks.
   contains
      procedure :: init => mpi_info_init
      procedure :: is_coordinator => mpi_info_is_coordinator
   end type mpi_info_t

contains

   subroutine mpi_info_init(this)
      !! Fill `this` from `rdb_comm_env`.
      class(mpi_info_t), intent(out) :: this

      this%rank = comm_env_rank()
      this%compute_rank = comm_env_compute_rank()
      this%compute_size = comm_env_compute_size()
   end subroutine mpi_info_init

   pure logical function mpi_info_is_coordinator(this) result(is_coordinator)
      !! True on compute rank 0, the rank that logs and reports.
      class(mpi_info_t), intent(in) :: this
      is_coordinator = (this%compute_rank == 0)
   end function mpi_info_is_coordinator

   subroutine driver_run(cfg)
      !! Compute-rank entry point.
      type(config_t), intent(inout) :: cfg

      call driver_run_ocean(cfg)
   end subroutine driver_run

   subroutine driver_validate(cfg, ierr)
      !! Validate setup without device mapping, stepping, or output.
      !! `validate_config` must run before this routine.
      !! `ierr` is `OCEAN_STATUS_OK` on acceptance, or the refusing stage status.
      type(config_t), intent(inout) :: cfg
      integer, intent(out) :: ierr

      type(ocean_engine_t) :: engine
      type(mpi_info_t) :: mpi_info

      call mpi_info%init()
      call engine_setup(engine, cfg, ierr, compute_rank=mpi_info%compute_rank, &
                        compute_size=mpi_info%compute_size, mpi_rank=mpi_info%rank, &
                        restart_file=cfg%restart_file, validate_only=.true.)
      ! Tear down only an accepted setup.
      if (ierr == OCEAN_STATUS_OK) call engine_teardown(engine)
   end subroutine driver_validate

   subroutine driver_run_ocean(cfg)
      !! Run the full compute-rank lifecycle for the ocean regime: set up and map the engine,
      !! step to `t_end` with restarts and console reports at their cadences, then write the
      !! last restart and tear down.
      type(config_t), intent(inout) :: cfg

      type(ocean_engine_t) :: engine
         !! Shared setup, state, and teardown context.
      type(ocean_console_t) :: console
         !! Console cadence and reports.
      type(restart_schedule_t) :: restarts
         !! Restart cadence and this rank's restart file.
      type(sim_clock_t) :: clock
         !! Loop state: time, step, and the wall timer.
      type(mpi_info_t) :: mpi_info
         !! This rank's world and compute ranks.
      real(dp) :: setup_seconds, enter_data_seconds

      call mpi_info%init()
      if (cfg%use_io_server .and. mpi_info%is_coordinator()) then
         call logger%warning("I/O server is not supported on the ocean path; "// &
                             "diag manager writes serial NetCDF per rank.")
      end if

      call setup_engine(engine, cfg, mpi_info, clock, setup_seconds, enter_data_seconds)
      call console%init(cfg, engine, mpi_info%compute_rank)
      call console%print_header(cfg, engine, setup_seconds, enter_data_seconds)
      call restarts%init(cfg, clock, mpi_info%rank)

      ! The first report captures the reference snapshot the drift columns are measured against.
      call console%report(engine, clock)

      call clock%wall%start()
      call profiler_start("time_loop")
      do while (clock%t < clock%t_end)
         call advance_one_step(engine, cfg, clock)
         if (restarts%due(clock)) call restarts%checkpoint(engine, clock)
         if (console%due(clock)) call console%report(engine, clock)
      end do
      call profiler_stop("time_loop")
      call console%print_summary(cfg, clock, mpi_info%compute_size)

      call restarts%finish(engine, clock)
      call shut_down(engine, console, clock, mpi_info)
   end subroutine driver_run_ocean

   subroutine setup_engine(engine, cfg, mpi_info, clock, setup_seconds, enter_data_seconds)
      !! Set up the decomposition, state, physics, I/O and initial conditions, map the state to
      !! the device, and start the clock at `t = 0` or at the restart time. Logs the host and
      !! device memory on the coordinator; aborts every rank on a refused setup.
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      type(mpi_info_t), intent(in) :: mpi_info
      type(sim_clock_t), intent(out) :: clock
      real(dp), intent(out) :: setup_seconds
         !! Wall time of the whole setup, device mapping included (s).
      real(dp), intent(out) :: enter_data_seconds
         !! Wall time of the device mapping alone (s).

      type(timer_type) :: setup_timer, enter_data_timer
      integer(int64) :: rss0, rss1
      real(wp) :: t_restart
      integer :: step_restart, ierr

      call setup_timer%start()

      ! Host memory before state allocation.
      rss0 = mem_host_rss_bytes()

      ! engine_setup handles warm-restart logging.
      call engine_setup(engine, cfg, ierr, compute_rank=mpi_info%compute_rank, &
                        compute_size=mpi_info%compute_size, mpi_rank=mpi_info%rank, &
                        restart_file=cfg%restart_file, t_restart=t_restart, &
                        step_restart=step_restart)
      call abort_unless_ok(ierr)

      rss1 = mem_host_rss_bytes()
      if (mpi_info%is_coordinator() .and. rss0 >= 0_int64 .and. rss1 >= 0_int64) then
         call mem_log_state_budget("ocean state", max(rss1 - rss0, 0_int64))
      end if

      ! Initialize profiling before device mapping.
      call profiler_init()

      call enter_data_timer%start()
      call profiler_start("ocean_enter_data")
      call engine_enter_data(engine, cfg)
      call profiler_stop("ocean_enter_data")
      call enter_data_timer%stop()

      ! Latch the counted state footprint for reconciliation.
      if (mpi_info%is_coordinator()) then
         call mem_set_counted_budget(engine%state%bytes())
         call mem_log_device_actuals("ocean state mapped")
      end if

      call setup_timer%stop()
      setup_seconds = setup_timer%get_elapsed_time()
      enter_data_seconds = enter_data_timer%get_elapsed_time()

      clock%t = t_restart
      clock%step = step_restart
      clock%dt = cfg%dt_fixed
      clock%t_end = cfg%t_end
   end subroutine setup_engine

   subroutine advance_one_step(engine, cfg, clock)
      !! Advance the ocean, then the sea ice, then the coupled surface forcing and diagnostics,
      !! by one outer step (shortened to land on `t_end`). Aborts every rank on a failed stage.
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      type(sim_clock_t), intent(inout) :: clock

      integer :: ierr

      clock%dt = min(cfg%dt_fixed, clock%t_end - clock%t)

      call engine_step(engine, clock%dt, clock%t, ierr=ierr)
      call abort_unless_ok(ierr)
      call engine_step_ice(engine, cfg, clock%dt, clock%t, ierr=ierr)
      call abort_unless_ok(ierr)
      ! Assemble surface forcing and advance diagnostics after the ice step.
      call engine_step_finalize(engine, clock%dt, clock%t, ierr=ierr)
      call abort_unless_ok(ierr)

      clock%t = clock%t + clock%dt
      clock%step = clock%step + 1
   end subroutine advance_one_step

   subroutine shut_down(engine, console, clock, mpi_info)
      !! Unmap the device state, print the run totals, tear down the halo and the engine,
      !! and report the profile.
      type(ocean_engine_t), intent(inout) :: engine
      type(ocean_console_t), intent(in) :: console
      type(sim_clock_t), intent(inout) :: clock
      type(mpi_info_t), intent(in) :: mpi_info

      call profiler_start("ocean_exit_data")
      call engine_exit_data(engine)
      call profiler_stop("ocean_exit_data")

      call clock%wall%stop()
      call console%print_totals(clock)

      call profiler_start("xd_ocean_halo", nvtx_only=.true.)
      call engine_teardown(engine)
      call profiler_stop("xd_ocean_halo")

      ! Report profiling after device and halo teardown.
      if (mpi_info%is_coordinator()) call profiler_report("Compute", root_region="time_loop")
      call profiler_end()

      if (mpi_info%is_coordinator()) call get_knowledge()
   end subroutine shut_down

   subroutine abort_unless_ok(ierr)
      !! Abort every rank unless an engine stage returned `OCEAN_STATUS_OK`.
      integer, intent(in) :: ierr

      if (ierr /= OCEAN_STATUS_OK) call comm_env_abort(1)
   end subroutine abort_unless_ok

   ! Private helper subroutines.

   subroutine configure_log_level(level_str)
      !! Set logger verbosity from string
      character(len=*), intent(in) :: level_str

      select case (trim(level_str))
      case ("debug")
         call logger%configure(debug_level)
      case ("verbose")
         call logger%configure(verbose_level)
      case ("info")
         call logger%configure(info_level)
      case ("performance")
         call logger%configure(performance_level)
      case ("warning")
         call logger%configure(warning_level)
      case ("error")
         call logger%configure(error_level)
      case default
         call logger%configure(info_level)
      end select
   end subroutine configure_log_level

end module rdb_driver
