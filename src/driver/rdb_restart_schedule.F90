!! Restart cadence of the driver loop: when a checkpoint is due, and the write.
module rdb_restart_schedule
   !! The checkpoint twin of `ocean_console_t`'s cadence: `due` is pure, `checkpoint` writes
   !! the restart, `finish` drains the tracer window and writes once at the end of the run. One
   !! file per rank, which resume on the same decomposition only, or one file for the run with an
   !! I/O server (`[output] use_io_server`), which any decomposition can read.
   !!
   !! A checkpoint waits for a closed tracer-advect window (`dt_tracer_advect_ratio > 1`): a
   !! restart that falls inside one is written at the step that closes it, MOM6's segment
   !! boundary. The window's transport and carry are not in the restart file, and draining a
   !! partial window early changes the trajectory, so writing mid-window would make the answer
   !! depend on `restart_interval`.
   use rdb_config, only: config_t
   use rdb_constants, only: wp
   use rdb_io_netcdf, only: output_filename, output_rank_filename
   use rdb_io_server, only: io_client_active
   use rdb_ocean_dyn, only: ocean_dyn_flush_tracer_window
   use rdb_ocean_engine, only: ocean_engine_t
   use rdb_ocean_state, only: ocean_state_restart_write
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_sim_clock, only: sim_clock_t
   implicit none
   private

   public :: restart_schedule_t

   type :: restart_schedule_t
      !! Whether restarts are written, the next simulation time one is due, and the file.
      logical :: enabled = .false.
         !! A restart interval was configured (`cfg%restart_interval > 0`).
      real(wp) :: interval = 0.0_wp
         !! Simulated seconds between restarts.
      real(wp) :: next_time = 0.0_wp
         !! Simulation time at which the next restart is due (s).
      character(len=:), allocatable :: filename
         !! This rank's restart file, `<output_dir>/restart_rank_NNNNNN.nc`, or the run's,
         !! `<output_dir>/restart.nc`.
   contains
      procedure :: init => restart_schedule_init
      procedure :: due => restart_schedule_due
      procedure :: checkpoint => restart_schedule_checkpoint
      procedure :: finish => restart_schedule_finish
   end type restart_schedule_t

contains

   subroutine restart_schedule_init(this, cfg, clock, rank)
      !! Arm the cadence one interval after the clock's start time (the restart time on a warm
      !! start), and name the file.
      class(restart_schedule_t), intent(out) :: this
      type(config_t), intent(in) :: cfg
      type(sim_clock_t), intent(in) :: clock
      integer, intent(in) :: rank
         !! Rank in the world communicator; names the file.

      this%enabled = (cfg%restart_interval > 0.0_wp)
      this%interval = cfg%restart_interval
      if (this%enabled) this%next_time = clock%t + this%interval
      if (io_client_active()) then
         this%filename = trim(output_filename(trim(cfg%output_dir), "restart"))
      else
         this%filename = trim(output_rank_filename(trim(cfg%output_dir), "restart", rank))
      end if
   end subroutine restart_schedule_init

   pure logical function restart_schedule_due(this, clock, engine) result(due)
      !! Whether a restart is due after the step the clock describes: its time has come and no
      !! tracer-advect window is open (`t_dyn_rel_adv` is 0 between windows and at ratio 1).
      class(restart_schedule_t), intent(in) :: this
      type(sim_clock_t), intent(in) :: clock
      type(ocean_engine_t), intent(in) :: engine

      due = this%enabled .and. clock%t >= this%next_time
      if (due) due = engine%state%continuity%t_dyn_rel_adv <= 0.0_wp
   end function restart_schedule_due

   subroutine restart_schedule_checkpoint(this, engine, clock, ierr)
      !! Write the restart and arm the next one. `due` holds it to a closed tracer
      !! window, so there is nothing to drain. Every compute rank calls it at the same step.
      class(restart_schedule_t), intent(inout) :: this
      type(ocean_engine_t), intent(inout) :: engine
      type(sim_clock_t), intent(in) :: clock
      integer, intent(out), optional :: ierr
         !! `OCEAN_STATUS_ERR_IO` when the file cannot be written; the restart then stays due.
         !! Absent: `error stop`.

      call ocean_state_restart_write(engine%state, engine%grid, engine%decomp, &
                                     this%filename, clock%t, clock%step, ierr=ierr)
      if (present(ierr)) then
         if (ierr /= OCEAN_STATUS_OK) return
      end if
      this%next_time = this%next_time + this%interval
   end subroutine restart_schedule_checkpoint

   subroutine restart_schedule_finish(this, engine, clock)
      !! End of run, while the state is still device-resident: drain the tracer window (always,
      !! so the last partial window reaches the state), then write the final restart if enabled.
      class(restart_schedule_t), intent(in) :: this
      type(ocean_engine_t), intent(inout) :: engine
      type(sim_clock_t), intent(in) :: clock

      call drain_tracer_window(engine)
      if (this%enabled) then
         call ocean_state_restart_write(engine%state, engine%grid, engine%decomp, &
                                        this%filename, clock%t, clock%step)
      end if
   end subroutine restart_schedule_finish

   subroutine drain_tracer_window(engine)
      !! Apply the tracer transport accumulated in a partial `dt_tracer_advect_ratio` window.
      type(ocean_engine_t), intent(inout) :: engine

      call ocean_dyn_flush_tracer_window(engine%grid, engine%state%metrics, &
                                         engine%state%dyn, engine%state%continuity, &
                                         engine%state%multilayer, bc=engine%state%bc)
   end subroutine drain_tracer_window

end module rdb_restart_schedule
