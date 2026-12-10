!! Driver: full compute-rank lifecycle for the Roundabout solver.
module rdb_driver
   !! Runs setup, time stepping, I/O, and teardown for a compute rank.
   !! `app/main.F90` uses `driver_run(cfg)` as the ocean entry point.
   use rdb_constants, only: wp
   use rdb_config, only: config_t
   use rdb_ocean_state, only: ocean_state_restart_write, ocean_state_restart_read
   use rdb_ocean_dyn, only: ocean_dyn_flush_tracer_window, SPLIT_SCHEME_PRED_CORR
   ! Setup and stepping are shared with the API and bench through rdb_ocean_engine.
   use rdb_ice_cice_hooks, only: ice_cice_ledger_report
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_ice, engine_step_finalize, &
                               engine_exit_data, engine_teardown, diag_vgrid_from_name
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_console_stats, only: console_stats_t
   use rdb_ocean_console_stats, only: ocean_console_stats_report, &
                                      ocean_budget_stage_weight
   use rdb_io_netcdf, only: output_rank_filename
   use rdb_halo, only: halo_allreduce_sum
   use pic_logger, only: logger => global_logger, &
                         debug_level, verbose_level, info_level, &
                         performance_level, warning_level, error_level
   use pic_strings, only: to_string
   use pic_io, only: to_char_count
   use pic_types, only: int64
   use pic_timer, only: timer_type
   use rdb_comm_env, only: comm_env_rank, comm_env_size, comm_env_bcast_real, &
                           comm_env_abort, &
                           comm_env_io_server_rank, comm_env_compute_rank, &
                           comm_env_compute_size
   use rdb_profiler, only: profiler_init, profiler_start, profiler_stop, &
                           profiler_report, profiler_end
   use rdb_banner, only: print_banner
   use rdb_mem_report, only: mem_host_rss_bytes, mem_log_state_budget, &
                             mem_log_device_actuals, mem_log_device_growth, &
                             mem_set_counted_budget, mem_log_computed_budget, &
                             mem_log_computed_line
   use pic_knowledge, only: get_knowledge
   implicit none
   private

   public :: driver_run
   public :: driver_validate
   public :: configure_log_level
   public :: diag_vgrid_from_name

   type :: mpi_info_t
      !! demo derived type for mpi environment information
      integer :: rank
      integer :: size
      integer :: io_server_rank
      integer :: compute_rank
      integer :: compute_size
   contains
      procedure :: init => mpi_info_init
      procedure :: is_io_server => mpi_info_is_io_server
      procedure :: is_compute_rank => mpi_info_is_compute_rank
      procedure :: is_coordinator => mpi_info_is_coordinator
   end type mpi_info_t

contains

   subroutine mpi_info_init(this)
      !! Initialize the MPI environment information for this instance.
      class(mpi_info_t), intent(inout) :: this

      this%rank = comm_env_rank()
      this%size = comm_env_size()
      this%io_server_rank = comm_env_io_server_rank()
      this%compute_rank = comm_env_compute_rank()
      this%compute_size = comm_env_compute_size()
   end subroutine mpi_info_init

   logical function mpi_info_is_io_server(this) result(is_io_server)
      !! Return true if this rank is the IO server rank.
      class(mpi_info_t), intent(in) :: this
      is_io_server = (this%rank == this%io_server_rank)
   end function mpi_info_is_io_server

   logical function mpi_info_is_compute_rank(this) result(is_compute_rank)
      !! Return true if this rank is a compute rank.
      class(mpi_info_t), intent(in) :: this
      is_compute_rank = (this%rank == this%compute_rank)
   end function mpi_info_is_compute_rank

   logical function mpi_info_is_coordinator(this) result(is_coordinator)
      !! Return true if this rank is the coordinator (rank 0).
      class(mpi_info_t), intent(in) :: this
      is_coordinator = (this%rank == 0)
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

      call engine_setup(engine, cfg, ierr, compute_rank=comm_env_compute_rank(), &
                        compute_size=comm_env_compute_size(), mpi_rank=comm_env_rank(), &
                        restart_file=cfg%restart_file, validate_only=.true.)
      ! Tear down only an accepted setup.
      if (ierr == OCEAN_STATUS_OK) call engine_teardown(engine)
   end subroutine driver_validate

   subroutine report_throughput(global_cells, n_steps, elapsed, compute_size, &
                                compute_rank, total_mcells)
      !! Report horizontal throughput per GPU and in total.
      real(wp), intent(in) :: global_cells
      integer, intent(in) :: n_steps
      real(wp), intent(in) :: elapsed
      integer, intent(in) :: compute_size
      integer, intent(in) :: compute_rank
      real(wp), intent(out), optional :: total_mcells

      real(wp) :: per_gpu, total

      total = 0.0_wp
      per_gpu = 0.0_wp
      if (elapsed > 0.0_wp .and. compute_size > 0) then
         total = global_cells*real(n_steps, wp)/elapsed/1.0e6_wp
         per_gpu = total/real(compute_size, wp)
      end if
      if (present(total_mcells)) total_mcells = total
      if (compute_rank == 0) then
         call logger%info("  throughput: "//to_string(per_gpu)//" Mcells/s per GPU, "// &
                          to_string(total)//" Mcells/s total ("// &
                          to_string(compute_size)//" rank(s))")
      end if
   end subroutine report_throughput

   subroutine driver_run_ocean(cfg)
      !! Run the full compute-rank lifecycle for the ocean regime.
      type(config_t), intent(inout) :: cfg

      type(ocean_engine_t) :: engine
         !! Shared setup, state, and teardown context.
      type(timer_type) :: wall_timer, setup_timer, t_enter_data
      type(console_stats_t) :: console_stats
         !! Conserved quantities and mean values for status reports.
      type(mpi_info_t) :: mpi_info
         !! mpi env handler for rank, size, and I/O server info

      real(wp) :: t_current, dt, wall_elapsed
      real(wp) :: next_status_time
      real(wp) :: next_restart_time, t_restart
      integer :: n_steps, step_restart
      logical :: use_restart_output
      character(len=512) :: restart_filename
      integer :: mpi_rank, compute_rank, compute_size
      integer :: ntrunc_last_report
      integer(int64) :: n_limited_last_report
      integer(int64) :: rss0, rss1
      integer :: setup_ierr, step_ierr
         !! Engine status codes.

      call mpi_info_init(mpi_info)
      !mpi_rank = comm_env_rank()
      !compute_rank = comm_env_compute_rank()
      !compute_size = comm_env_compute_size()

      if (cfg%use_io_server) then
         if (compute_rank == 0) then
            call logger%warning("I/O server is not supported on the ocean path; "// &
                                "diag manager writes serial NetCDF per rank.")
         end if
      end if

      call setup_timer%start()

      ! Record host memory before state allocation.
      rss0 = mem_host_rss_bytes()

      ! Set up decomposition, state, physics, I/O, and initial conditions.
      call engine_setup(engine, cfg, setup_ierr, compute_rank=mpi_info%compute_rank, &
                        compute_size=mpi_info%compute_size, mpi_rank=mpi_info%rank, &
                        restart_file=cfg%restart_file, t_restart=t_restart, &
                        step_restart=step_restart)
      if (setup_ierr /= OCEAN_STATUS_OK) call comm_env_abort(1)
      ! engine_setup handles warm-restart logging.

      ! Measure host growth and map ocean state to the device.
      rss1 = mem_host_rss_bytes()
      if (mpi_info%is_coordinator() .and. rss0 >= 0_int64 .and. rss1 >= 0_int64) then
         call mem_log_state_budget("ocean state", max(rss1 - rss0, 0_int64))
      end if

      ! Initialize profiling before device mapping.
      call profiler_init()

      call t_enter_data%start()
      call profiler_start("ocean_enter_data")
      call engine_enter_data(engine, cfg)
      call profiler_stop("ocean_enter_data")
      call t_enter_data%stop()

      ! Latch the counted state footprint for reconciliation.
      if (mpi_info%is_coordinator()) then
         call mem_set_counted_budget(engine%state%bytes())
         call mem_log_device_actuals("ocean state mapped")
      end if

      call setup_timer%stop()

      if (mpi_info%is_coordinator()) then
         call print_banner("ocean")
         call logger%info("")
         call logger%info("  Regime:   ocean ")
         call logger%info("  Grid:     "//to_string(cfg%nx)//" x "//to_string(cfg%ny)// &
                          " ("//to_char_count(int(cfg%nx, int64)*int(cfg%ny, int64))//")")
         call logger%info("  Spacing:  dx = "//to_string(cfg%dx)//" m, dy = "// &
                          to_string(cfg%dy)//" m")
         call logger%info("  Layers:   "//to_string(cfg%nz_layers))
         call logger%info("  Duration: "//to_string(cfg%t_end)//" s")
         call logger%info("  Fixed dt: "//to_string(cfg%dt_fixed)//" s")
         if (cfg%ocean%diag%enabled) then
            call logger%info("  Diag:     "//trim(cfg%ocean%diag%filename)// &
                             " every "//to_string(cfg%ocean%diag%dt_out)//" s")
         end if
         ! Report the state memory breakdown.
         block
            integer(int64) :: b_total, b_baro, b_layers
            b_total = engine%state%bytes()
            b_baro = engine%state%barotropic%bytes()
            b_layers = 0_int64
            if (engine%state%use_multilayer) b_layers = engine%state%multilayer%bytes()
            call mem_log_computed_budget("ocean state", b_total)
            call mem_log_computed_line("barotropic (C-grid)", b_baro)
            call mem_log_computed_line("layers + tracers", b_layers)
            call mem_log_computed_line("metrics + dyn-core + closures", &
                                       max(b_total - b_baro - b_layers, 0_int64))
         end block
         call logger%info("  Setup time: "// &
                          to_string(setup_timer%get_elapsed_time())//" s")
         ! Setup and device transfer are reported separately.
         call logger%info("    enter_data  : "// &
                          to_string(t_enter_data%get_elapsed_time())//" s")
         call logger%info("")
         call logger%info("     Step         t (s)         dt (s)     Wall (s)  Remaining (s)")
         call logger%info("  -------  ------------  ------------  -----------  -------------")
      end if

      t_current = t_restart
      n_steps = step_restart
      ntrunc_last_report = 0
      n_limited_last_report = 0
      if (cfg%status_interval > 0.0_wp) then
         next_status_time = t_current + cfg%status_interval
      end if

      ! Configure restart cadence.
      use_restart_output = (cfg%restart_interval > 0.0_wp)
      if (use_restart_output) then
         next_restart_time = t_current + cfg%restart_interval
      end if

      ! Bind engine components to the names used by the time loop.
      associate (ocean_state => engine%state, grid => engine%grid, geo => engine%geo, &
                 decomp => engine%decomp, evp_params => engine%evp_params, &
                 cfl_vtol => engine%cfl_vtol)

         ! Capture the first conservation snapshot. Thermodynamics controls
         ! whether salt and heat are reported.

         console_stats%report_thermodynamics = cfg%ocean%thermo%enable_thermodynamics

         ! Report conservation and ice budgets. This collective runs on all ranks.
         if (cfl_vtol > 0.0_wp) then
            call ocean_console_stats_report(console_stats, grid, ocean_state%metrics, &
                                            ocean_state%multilayer, &
                                            t_current, cfg%dt_fixed, n_steps, &
                                            cfl_vanish_tol=cfl_vtol, &
                                            heat_budget_frazil=ocean_state%ice%heat_budget_frazil, &
                                            ice_aice=ocean_state%ice%aice, &
                                            ice_vice=ocean_state%ice%vice, &
                                            compute_rank=compute_rank, &
                                            budget_stage_weight= &
                                            ocean_budget_stage_weight( &
                                            ocean_state%dyn%split_scheme == &
                                            SPLIT_SCHEME_PRED_CORR), &
                                            reproducing_sums=cfg%ocean%diag%reproducing_sums)
         else
            call ocean_console_stats_report(console_stats, grid, ocean_state%metrics, &
                                            ocean_state%multilayer, &
                                            t_current, cfg%dt_fixed, n_steps, &
                                            heat_budget_frazil=ocean_state%ice%heat_budget_frazil, &
                                            ice_aice=ocean_state%ice%aice, &
                                            ice_vice=ocean_state%ice%vice, &
                                            compute_rank=compute_rank, &
                                            budget_stage_weight= &
                                            ocean_budget_stage_weight( &
                                            ocean_state%dyn%split_scheme == &
                                            SPLIT_SCHEME_PRED_CORR), &
                                            reproducing_sums=cfg%ocean%diag%reproducing_sums)
         end if

         if (mpi_info%is_coordinator()) call wall_timer%start()

         call profiler_start("time_loop")

         do while (t_current < cfg%t_end)
            dt = min(cfg%dt_fixed, cfg%t_end - t_current)

            ! Update forcings and advance the dynamical core.
            call engine_step(engine, dt, t_current, ierr=step_ierr)
            if (step_ierr /= OCEAN_STATUS_OK) call comm_env_abort(1)

            ! Advance sea-ice physics when enabled.
            call engine_step_ice(engine, cfg, dt, t_current, ierr=step_ierr)
            if (step_ierr /= OCEAN_STATUS_OK) call comm_env_abort(1)

            ! Assemble surface forcing and advance diagnostics after the ice step.
            call engine_step_finalize(engine, dt, t_current, ierr=step_ierr)
            if (step_ierr /= OCEAN_STATUS_OK) call comm_env_abort(1)

            t_current = t_current + dt
            n_steps = n_steps + 1

            ! Write a per-rank restart at the requested cadence.
            if (use_restart_output .and. t_current >= next_restart_time) then
               ! Drain a partial tracer window before checkpointing.
               call ocean_dyn_flush_tracer_window(grid, ocean_state%metrics, &
                                                  ocean_state%dyn, ocean_state%continuity, &
                                                  ocean_state%multilayer, bc=ocean_state%bc)
               restart_filename = output_rank_filename(trim(cfg%output_dir), "restart", mpi_rank)
               call ocean_state_restart_write(ocean_state, grid, decomp, &
                                              trim(restart_filename), t_current, n_steps)
               next_restart_time = next_restart_time + cfg%restart_interval
            end if

            if (cfg%status_interval > 0.0_wp .and. t_current >= next_status_time) then
               ! Compute status collectively; print on the root rank.
               if (cfl_vtol > 0.0_wp) then
                  call ocean_console_stats_report(console_stats, grid, ocean_state%metrics, &
                                                  ocean_state%multilayer, &
                                                  t_current, dt, n_steps, &
                                                  cfl_vanish_tol=cfl_vtol, &
                                                  heat_budget_frazil=ocean_state%ice%heat_budget_frazil, &
                                                  ice_aice=ocean_state%ice%aice, &
                                                  ice_vice=ocean_state%ice%vice, &
                                                  compute_rank=mpi_info%compute_rank, &
                                                  budget_stage_weight= &
                                                  ocean_budget_stage_weight( &
                                                  ocean_state%dyn%split_scheme == &
                                                  SPLIT_SCHEME_PRED_CORR), &
                                                  reproducing_sums=cfg%ocean%diag%reproducing_sums)
               else
                  call ocean_console_stats_report(console_stats, grid, ocean_state%metrics, &
                                                  ocean_state%multilayer, &
                                                  t_current, dt, n_steps, &
                                                  heat_budget_frazil=ocean_state%ice%heat_budget_frazil, &
                                                  ice_aice=ocean_state%ice%aice, &
                                                  ice_vice=ocean_state%ice%vice, &
                                                  compute_rank=mpi_info%compute_rank, &
                                                  budget_stage_weight= &
                                                  ocean_budget_stage_weight( &
                                                  ocean_state%dyn%split_scheme == &
                                                  SPLIT_SCHEME_PRED_CORR), &
                                                  reproducing_sums=cfg%ocean%diag%reproducing_sums)
               end if
               call ice_cice_ledger_report(ocean_state, mpi_info%compute_rank)
               ! Sum CFL truncations across ranks.
               block
                  real(wp) :: nt_l, nt_g
                  nt_l = real(ocean_state%dyn%ntrunc_total, wp)
                  call halo_allreduce_sum(nt_l, nt_g)
                  if (mpi_info%is_coordinator()) then
                     call print_status_line(n_steps, t_current, dt, &
                                            real(wall_timer%get_elapsed_time(), wp), &
                                            cfg%t_end)
                     if (nint(nt_g) > ntrunc_last_report) then
                        call logger%info("CFL truncations:  "// &
                                         to_string(nint(nt_g) - ntrunc_last_report)// &
                                         " this report ("//to_string(nint(nt_g))// &
                                         " total)")
                        ntrunc_last_report = nint(nt_g)
                     end if
                     ! Warn once if device memory grew beyond its baseline.
                     call mem_log_device_growth("ocean status", quiet=.true.)
                  end if
               end block
               ! Sum positive-definite limiter events across ranks.
               block
                  real(wp) :: nl_l, nl_g
                  nl_l = real(ocean_state%continuity%n_limited_total, wp)
                  call halo_allreduce_sum(nl_l, nl_g)
                  if (mpi_info%is_coordinator()) then
                     if (nint(nl_g, int64) > n_limited_last_report) then
                        call logger%info("positive-definite limiter:  "// &
                                         to_string(nint(nl_g, int64) - n_limited_last_report)// &
                                         " faces limited this report ("//to_string(nint(nl_g, int64))// &
                                         " total)")
                        n_limited_last_report = nint(nl_g, int64)
                     end if
                  end if
               end block
               next_status_time = next_status_time + cfg%status_interval
            else if (cfg%status_interval <= 0.0_wp .and. mod(n_steps, 100) == 0) then
               ! Print periodic status collectively.
               if (cfl_vtol > 0.0_wp) then
                  call ocean_console_stats_report(console_stats, grid, ocean_state%metrics, &
                                                  ocean_state%multilayer, &
                                                  t_current, dt, n_steps, &
                                                  cfl_vanish_tol=cfl_vtol, &
                                                  heat_budget_frazil=ocean_state%ice%heat_budget_frazil, &
                                                  ice_aice=ocean_state%ice%aice, &
                                                  ice_vice=ocean_state%ice%vice, &
                                                  compute_rank=mpi_info%compute_rank, &
                                                  budget_stage_weight= &
                                                  ocean_budget_stage_weight( &
                                                  ocean_state%dyn%split_scheme == &
                                                  SPLIT_SCHEME_PRED_CORR), &
                                                  reproducing_sums=cfg%ocean%diag%reproducing_sums)
               else
                  call ocean_console_stats_report(console_stats, grid, ocean_state%metrics, &
                                                  ocean_state%multilayer, &
                                                  t_current, dt, n_steps, &
                                                  heat_budget_frazil=ocean_state%ice%heat_budget_frazil, &
                                                  ice_aice=ocean_state%ice%aice, &
                                                  ice_vice=ocean_state%ice%vice, &
                                                  compute_rank=mpi_info%compute_rank, &
                                                  budget_stage_weight= &
                                                  ocean_budget_stage_weight( &
                                                  ocean_state%dyn%split_scheme == &
                                                  SPLIT_SCHEME_PRED_CORR), &
                                                  reproducing_sums=cfg%ocean%diag%reproducing_sums)
               end if
               call ice_cice_ledger_report(ocean_state, mpi_info%compute_rank)
               ! Sum CFL truncations across ranks.
               block
                  real(wp) :: nt_l, nt_g
                  nt_l = real(ocean_state%dyn%ntrunc_total, wp)
                  call halo_allreduce_sum(nt_l, nt_g)
                  if (mpi_info%is_coordinator()) then
                     call print_status_line(n_steps, t_current, dt, &
                                            real(wall_timer%get_elapsed_time(), wp), cfg%t_end)
                     if (nint(nt_g) > ntrunc_last_report) then
                        call logger%info("CFL truncations:  "// &
                                         to_string(nint(nt_g) - ntrunc_last_report)// &
                                         " this report ("//to_string(nint(nt_g))// &
                                         " total)")
                        ntrunc_last_report = nint(nt_g)
                     end if
                  end if
               end block
               ! Sum positive-definite limiter events across ranks.
               block
                  real(wp) :: nl_l, nl_g
                  nl_l = real(ocean_state%continuity%n_limited_total, wp)
                  call halo_allreduce_sum(nl_l, nl_g)
                  if (mpi_info%is_coordinator()) then
                     if (nint(nl_g, int64) > n_limited_last_report) then
                        call logger%info("positive-definite limiter:  "// &
                                         to_string(nint(nl_g, int64) - n_limited_last_report)// &
                                         " faces limited this report ("//to_string(nint(nl_g, int64))// &
                                         " total)")
                        n_limited_last_report = nint(nl_g, int64)
                     end if
                  end if
               end block
            end if
         end do
         call profiler_stop("time_loop")

         if (mpi_info%is_coordinator()) then
            wall_elapsed = wall_timer%get_elapsed_time()
            call logger%info("")
            call logger%info("Solver complete: "//to_string(n_steps)//" steps in "// &
                             to_string(wall_elapsed)//" s")
            call report_throughput(real(cfg%nx, wp)*real(cfg%ny, wp), n_steps, &
                                   wall_elapsed, compute_size, compute_rank)
            ! Check device memory growth from lazy workspaces.
            call mem_log_device_growth("ocean end of run")
         end if

         ! Drain the tracer window before the final checkpoint.
         call ocean_dyn_flush_tracer_window(grid, ocean_state%metrics, &
                                            ocean_state%dyn, ocean_state%continuity, &
                                            ocean_state%multilayer, bc=ocean_state%bc)

         ! Write a final restart while state is device-resident.
         if (use_restart_output) then
            restart_filename = output_rank_filename(trim(cfg%output_dir), "restart", mpi_info%rank)
            call ocean_state_restart_write(ocean_state, grid, decomp, &
                                           trim(restart_filename), t_current, n_steps)
         end if

         ! Unmap device state, then tear down I/O and engine resources.
         call profiler_start("ocean_exit_data")
         call engine_exit_data(engine)
         call profiler_stop("ocean_exit_data")

         if (mpi_info%is_coordinator()) then
            call wall_timer%stop()
            call logger%info("Total steps: "//to_string(n_steps))
            call logger%info("Total wall time: "// &
                             to_string(wall_timer%get_elapsed_time())//" s")
         end if

         call profiler_start("xd_ocean_halo", nvtx_only=.true.)
         call engine_teardown(engine)
         call profiler_stop("xd_ocean_halo")

         ! Report profiling after device and halo teardown.
         if (mpi_info%is_coordinator()) then
            call profiler_report("Compute", root_region="time_loop")
         end if
         call profiler_end()

         if (mpi_info%is_coordinator()) call get_knowledge()

      end associate
   end subroutine driver_run_ocean

   ! Private helper subroutines.

   subroutine print_status_line(step, t, dt, wall, t_end, mass, mean_S, mean_T)
      !! Print status and estimated remaining time.
      integer, intent(in) :: step
      real(wp), intent(in) :: t, dt, wall, t_end
      real(wp), intent(in), optional :: mass
      real(wp), intent(in), optional :: mean_S, mean_T

      real(wp) :: remaining
      character(len=256) :: line

      if (t > 0.0_wp) then
         remaining = wall*(t_end - t)/t
      else
         remaining = 0.0_wp
      end if

      if (present(mass) .and. present(mean_S) .and. present(mean_T)) then
         write (line, "(I9,F14.2,F14.4,ES13.3,F13.4,F13.4,F13.2,F15.2)") &
            step, t, dt, mass, mean_S, mean_T, wall, remaining
      else if (present(mass)) then
         write (line, "(I9,F14.2,F14.4,ES13.3,F13.2,F15.2)") &
            step, t, dt, mass, wall, remaining
      else
         write (line, "(I9,F14.2,F14.4,13X,F13.2,F15.2)") &
            step, t, dt, wall, remaining
      end if
      call logger%info("  "//trim(line))
   end subroutine print_status_line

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
