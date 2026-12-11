!! Console reporting object for the ocean time loop.
module rdb_ocean_console
   !! Owns the console cadence and everything printed at it: the conservation block, the ice
   !! ledger line, the status line, the CFL-truncation line and the positive-definite limiter
   !! line. The driver asks `due` after each step and calls `report`; `report` is collective.
   use rdb_constants, only: wp
   use rdb_config, only: config_t
   use rdb_console_stats, only: console_stats_t
   use rdb_ocean_console_stats, only: ocean_console_stats_report
   use rdb_ocean_budgets, only: RK2_STAGE_WEIGHT, ocean_budget_stage_weight
   use rdb_ocean_dyn, only: SPLIT_SCHEME_PRED_CORR
   use rdb_ocean_engine, only: ocean_engine_t
   use rdb_ice_cice_hooks, only: ice_cice_ledger_report
   use rdb_halo, only: halo_allreduce_sum
   use rdb_mem_report, only: mem_log_device_growth
   use rdb_sim_clock, only: sim_clock_t
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use pic_types, only: int64
   implicit none
   private

   public :: ocean_console_t

   type :: ocean_console_t
      !! Console state: the reference snapshot, the cadence and the running counters.
      type(console_stats_t) :: stats
         !! Reference state the drift columns are measured against.
      logical :: reproducing_sums = .false.
         !! Order-invariant reductions (`[ocean.diag] reproducing_sums`).
      real(wp) :: stage_weight = RK2_STAGE_WEIGHT
         !! Per-outer-step salt/heat budget weight of the split scheme.
      real(wp) :: cfl_vtol = 0.0_wp
         !! Vanished-layer tolerance for the max-CFL reduction.
      real(wp) :: status_interval = 0.0_wp
         !! Simulated seconds between reports; `<= 0` selects every 100 steps.
      real(wp) :: next_status_time = 0.0_wp
         !! Simulation time of the next report in the interval mode.
      logical :: is_root = .false.
         !! This rank prints.
      integer :: compute_rank = -1
         !! This rank's index in the compute communicator; -1 until `init`.
      logical :: baseline_done = .false.
         !! The first `report` only captures the reference snapshot.
      integer :: ntrunc_last_report = 0
         !! CFL truncations already reported.
      integer(int64) :: n_limited_last_report = 0_int64
         !! Positive-definite limiter events already reported.
   contains
      procedure :: init => ocean_console_init
      procedure :: due => ocean_console_due
      procedure :: report => ocean_console_report
   end type ocean_console_t

contains

   subroutine ocean_console_init(this, cfg, engine, compute_rank)
      !! Latch the cadence and the settings that are fixed once the engine is set up. Call after
      !! `engine_enter_data`.
      class(ocean_console_t), intent(inout) :: this
      type(config_t), intent(in) :: cfg
      type(ocean_engine_t), intent(in) :: engine
      integer, intent(in) :: compute_rank
         !! This rank's index in the compute communicator (0 prints).

      this%compute_rank = compute_rank
      this%is_root = (compute_rank == 0)
      this%reproducing_sums = cfg%ocean%diag%reproducing_sums
      this%stage_weight = ocean_budget_stage_weight( &
                          engine%state%dyn%split_scheme == SPLIT_SCHEME_PRED_CORR)
      this%cfl_vtol = engine%cfl_vtol
      this%status_interval = cfg%status_interval
      this%next_status_time = 0.0_wp
      this%baseline_done = .false.
      this%ntrunc_last_report = 0
      this%n_limited_last_report = 0_int64
      this%stats%report_thermodynamics = cfg%ocean%thermo%enable_thermodynamics
   end subroutine ocean_console_init

   pure logical function ocean_console_due(this, clock) result(due)
      !! Whether a report is due after the step the clock describes: simulation time reached
      !! `next_status_time` in the interval mode, every 100th step otherwise.
      class(ocean_console_t), intent(in) :: this
      type(sim_clock_t), intent(in) :: clock

      if (this%status_interval > 0.0_wp) then
         due = clock%t >= this%next_status_time
      else
         due = mod(clock%step, 100) == 0
      end if
   end function ocean_console_due

   subroutine ocean_console_report(this, engine, clock)
      !! Print the console block for the state the clock describes. COLLECTIVE: every compute
      !! rank calls it. The first call only captures the reference snapshot and arms the
      !! cadence; later calls also print the ledger, status, truncation and limiter lines.
      class(ocean_console_t), intent(inout) :: this
      type(ocean_engine_t), intent(in) :: engine
      type(sim_clock_t), intent(in) :: clock

      logical :: first
      real(wp) :: nt_l, nt_g, nl_l, nl_g

      first = .not. this%baseline_done

      call ocean_console_stats_report(this%stats, engine%grid, engine%state%metrics, &
                                      engine%state%multilayer, &
                                      clock%t, clock%dt, clock%step, &
                                      cfl_vanish_tol=this%cfl_vtol, &
                                      heat_budget_frazil=engine%state%ice%heat_budget_frazil, &
                                      ice_aice=engine%state%ice%aice, &
                                      ice_vice=engine%state%ice%vice, &
                                      compute_rank=this%compute_rank, &
                                      budget_stage_weight=this%stage_weight, &
                                      reproducing_sums=this%reproducing_sums)

      if (first) then
         this%baseline_done = .true.
         if (this%status_interval > 0.0_wp) then
            this%next_status_time = clock%t + this%status_interval
         end if
         return
      end if

      call ice_cice_ledger_report(engine%state, this%compute_rank)

      ! Sum CFL truncations across ranks.
      nt_l = real(engine%state%dyn%ntrunc_total, wp)
      call halo_allreduce_sum(nt_l, nt_g)
      if (this%is_root) then
         call print_status_line(clock%step, clock%t, clock%dt, &
                                real(clock%wall%get_elapsed_time(), wp), clock%t_end)
         if (nint(nt_g) > this%ntrunc_last_report) then
            call logger%info("CFL truncations:  "// &
                             to_string(nint(nt_g) - this%ntrunc_last_report)// &
                             " this report ("//to_string(nint(nt_g))// &
                             " total)")
            this%ntrunc_last_report = nint(nt_g)
         end if
         ! Warn once if device memory grew beyond its baseline (interval mode only).
         if (this%status_interval > 0.0_wp) then
            call mem_log_device_growth("ocean status", quiet=.true.)
         end if
      end if

      ! Sum positive-definite limiter events across ranks.
      nl_l = real(engine%state%continuity%n_limited_total, wp)
      call halo_allreduce_sum(nl_l, nl_g)
      if (this%is_root) then
         if (nint(nl_g, int64) > this%n_limited_last_report) then
            call logger%info("positive-definite limiter:  "// &
                             to_string(nint(nl_g, int64) - this%n_limited_last_report)// &
                             " faces limited this report ("//to_string(nint(nl_g, int64))// &
                             " total)")
            this%n_limited_last_report = nint(nl_g, int64)
         end if
      end if

      if (this%status_interval > 0.0_wp) then
         this%next_status_time = this%next_status_time + this%status_interval
      end if
   end subroutine ocean_console_report

   subroutine print_status_line(step, t, dt, wall, t_end)
      !! Print status and estimated remaining time.
      integer, intent(in) :: step
      real(wp), intent(in) :: t, dt, wall, t_end

      real(wp) :: remaining
      character(len=256) :: line

      if (t > 0.0_wp) then
         remaining = wall*(t_end - t)/t
      else
         remaining = 0.0_wp
      end if

      write (line, "(I9,F14.2,F14.4,13X,F13.2,F15.2)") &
         step, t, dt, wall, remaining
      call logger%info("  "//trim(line))
   end subroutine print_status_line

end module rdb_ocean_console
