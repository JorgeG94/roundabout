!! Unit tests for the console cadence (`rdb_ocean_console::ocean_console_t%due`).
!!
!! Cases:
!!   * Interval mode (`status_interval > 0`): a report is due once simulation time
!!     reaches `next_status_time`, not one second before.
!!   * Step mode (`status_interval <= 0`): a report is due on every 100th step and
!!     on no other.
module test_ocean_console
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_ocean_console, only: ocean_console_t, format_startup_detail, format_startup_real
   use rdb_sim_clock, only: sim_clock_t
   implicit none
   private

   public :: collect_ocean_console_tests

contains

   subroutine collect_ocean_console_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("due_interval_mode", test_due_interval_mode), &
                  new_unittest("due_step_mode", test_due_step_mode), &
                  new_unittest("startup_detail_alignment", test_startup_detail_alignment), &
                  new_unittest("startup_number_compact", test_startup_number_compact) &
                  ]
   end subroutine collect_ocean_console_tests

   subroutine test_due_interval_mode(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_console_t) :: console
      type(sim_clock_t) :: clock

      console%status_interval = 86400.0_wp
      console%next_status_time = 2.0_wp*86400.0_wp
      clock%step = 100

      clock%t = 2.0_wp*86400.0_wp - 1.0_wp
      call check(error,.not. console%due(clock), "interval mode: not due before next_status_time")
      if (allocated(error)) return
      clock%t = 2.0_wp*86400.0_wp
      call check(error, console%due(clock), "interval mode: due at next_status_time")
      if (allocated(error)) return
      clock%t = 2.0_wp*86400.0_wp + 1200.0_wp
      call check(error, console%due(clock), "interval mode: due past next_status_time")
   end subroutine test_due_interval_mode

   subroutine test_due_step_mode(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_console_t) :: console
      type(sim_clock_t) :: clock

      console%status_interval = 0.0_wp
      clock%t = 1.0e9_wp

      clock%step = 99
      call check(error,.not. console%due(clock), "step mode: not due at step 99")
      if (allocated(error)) return
      clock%step = 100
      call check(error, console%due(clock), "step mode: due at step 100")
      if (allocated(error)) return
      clock%step = 101
      call check(error,.not. console%due(clock), "step mode: not due at step 101")
      if (allocated(error)) return
      clock%step = 300
      call check(error, console%due(clock), "step mode: due at step 300")
   end subroutine test_due_step_mode

   subroutine test_startup_detail_alignment(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: grid_line, coriolis_line

      grid_line = format_startup_detail("Grid config", "spherical lon-lat sector")
      coriolis_line = format_startup_detail("Coriolis bound", "ON")
      call check(error, index(grid_line, ":") == index(coriolis_line, ":"), &
                 "startup detail labels align at the value separator")
      if (allocated(error)) return
      call check(error, index(grid_line, "spherical lon-lat sector") > 0, &
                 "startup detail keeps its value")
   end subroutine test_startup_detail_alignment

   subroutine test_startup_number_compact(error)
      type(error_type), allocatable, intent(out) :: error

      call check(error, trim(format_startup_real(5500.0_wp)) == "5500", &
                 "startup number formatting removes redundant decimal zeroes")
   end subroutine test_startup_number_compact

end module test_ocean_console
