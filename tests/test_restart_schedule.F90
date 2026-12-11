!! Unit tests for the driver's restart cadence (`rdb_restart_schedule::restart_schedule_t`).
!!
!! Cases:
!!   * Disabled (`restart_interval <= 0`): never due, however far the clock runs.
!!   * Warm start: `init` arms the first restart one interval after the clock's start time,
!!     not after `t = 0`, and it is due at that time, not one second before.
!!   * The file is this rank's `restart_rank_NNNNNN.nc` under `output_dir`.
module test_restart_schedule
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_config, only: config_t
   use rdb_restart_schedule, only: restart_schedule_t
   use rdb_sim_clock, only: sim_clock_t
   implicit none
   private

   public :: collect_restart_schedule_tests

contains

   subroutine collect_restart_schedule_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("disabled_never_due", test_disabled_never_due), &
                  new_unittest("warm_start_arms_from_clock", test_warm_start_arms_from_clock), &
                  new_unittest("per_rank_filename", test_per_rank_filename) &
                  ]
   end subroutine collect_restart_schedule_tests

   subroutine test_disabled_never_due(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(restart_schedule_t) :: restarts
      type(sim_clock_t) :: clock

      cfg%restart_interval = 0.0_wp
      call restarts%init(cfg, clock, 0)
      clock%t = 1.0e9_wp
      call check(error,.not. restarts%due(clock), "disabled: never due")
   end subroutine test_disabled_never_due

   subroutine test_warm_start_arms_from_clock(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(restart_schedule_t) :: restarts
      type(sim_clock_t) :: clock

      cfg%restart_interval = 86400.0_wp
      clock%t = 10.0_wp*86400.0_wp
      call restarts%init(cfg, clock, 0)

      clock%t = 11.0_wp*86400.0_wp - 1.0_wp
      call check(error,.not. restarts%due(clock), "warm start: not due before t0 + interval")
      if (allocated(error)) return
      clock%t = 11.0_wp*86400.0_wp
      call check(error, restarts%due(clock), "warm start: due at t0 + interval")
   end subroutine test_warm_start_arms_from_clock

   subroutine test_per_rank_filename(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(restart_schedule_t) :: restarts
      type(sim_clock_t) :: clock
      character(len=*), parameter :: suffix = "restart_rank_000003.nc"
      integer :: n

      cfg%restart_interval = 3600.0_wp
      call restarts%init(cfg, clock, 3)
      n = len(restarts%filename)
      call check(error, n >= len(suffix), "filename shorter than the per-rank suffix")
      if (allocated(error)) return
      call check(error, restarts%filename(n - len(suffix) + 1:) == suffix, &
                 "per-rank file: got '"//restarts%filename//"'")
   end subroutine test_per_rank_filename

end module test_restart_schedule
