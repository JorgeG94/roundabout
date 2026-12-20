!! Unit tests for the wall-clock profiler
module test_profiler
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_profiler, only: profiler_init, profiler_end, &
                           profiler_start, profiler_stop, &
                           profiler_enable, profiler_disable, &
                           profiler_reset, profiler_report, &
                           profiler_get_time, profiler_get_self_time
   use rdb_test_clock, only: wall_seconds
   implicit none
   private

   public :: collect_profiler_tests

   real(wp), parameter :: SUM_TOL = 1.0e-12_wp
      !! Round-off allowance (s) on self + nested = inclusive identities.

contains

   subroutine collect_profiler_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("start_stop_accumulates", test_start_stop_accumulates), &
                  new_unittest("multiple_regions", test_multiple_regions), &
                  new_unittest("repeated_calls_accumulate", test_repeated_calls), &
                  new_unittest("disable_skips_timing", test_disable_skips_timing), &
                  new_unittest("reset_clears_times", test_reset_clears_times), &
                  new_unittest("report_runs", test_report_runs), &
                  new_unittest("get_time_unknown_region_zero", test_unknown_region), &
                  new_unittest("nvtx_only_flag", test_nvtx_only_flag), &
                  new_unittest("nested_self_time", test_nested_self_time), &
                  new_unittest("shared_child_two_parents", test_shared_child), &
                  new_unittest("nvtx_only_parent_looked_through", test_hidden_parent), &
                  new_unittest("nested_report_runs", test_nested_report), &
                  new_unittest("deep_nesting_overflow", test_deep_nesting), &
                  new_unittest("disable_drops_open_regions", test_disable_open) &
                  ]
   end subroutine collect_profiler_tests

   ! Spin until the wall clock advances by 0.1 ms, so the profiler always
   ! records a non-zero interval. `dummy` is `volatile` so NVHPC -fast -O3
   ! cannot dead-code-eliminate the spin (its result is otherwise unread).
   subroutine spin_work(out)
      real(wp), intent(out) :: out
      volatile :: out
      real(wp) :: t0, t1
      integer :: i
      real(wp) :: s
      s = 0.0_wp
      t0 = wall_seconds()
      i = 0
      do
         i = i + 1
         s = s + sqrt(real(i, wp))
         if (iand(i, 1023) == 0) then
            t1 = wall_seconds()
            if (t1 - t0 >= 1.0e-4_wp .or. i >= 10000000) exit
         end if
      end do
      out = s
   end subroutine spin_work

   subroutine test_start_stop_accumulates(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: t, dummy
      checks: block

         call profiler_init(.true.)
         call profiler_start("region_a")
         call spin_work(dummy)
         call profiler_stop("region_a")

         t = profiler_get_time("region_a")
         call check(error, t > 0.0_wp, "expected positive accumulated time")
         if (allocated(error)) exit checks

      end block checks
      continue
      call profiler_end()
   end subroutine test_start_stop_accumulates

   subroutine test_multiple_regions(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: ta, tb, dummy
      checks: block

         call profiler_init(.true.)
         call profiler_start("region_a")
         call spin_work(dummy)
         call profiler_stop("region_a")

         call profiler_start("region_b")
         call spin_work(dummy)
         call profiler_stop("region_b")

         ta = profiler_get_time("region_a")
         tb = profiler_get_time("region_b")
         call check(error, ta > 0.0_wp, "region_a should have time")
         if (allocated(error)) exit checks
         call check(error, tb > 0.0_wp, "region_b should have time")
         if (allocated(error)) exit checks

      end block checks
      continue
      call profiler_end()
   end subroutine test_multiple_regions

   subroutine test_repeated_calls(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: t1, t2, dummy
      checks: block

         call profiler_init(.true.)
         call profiler_start("region_x")
         call spin_work(dummy)
         call profiler_stop("region_x")
         t1 = profiler_get_time("region_x")

         call profiler_start("region_x")
         call spin_work(dummy)
         call profiler_stop("region_x")
         t2 = profiler_get_time("region_x")

         call check(error, t2 >= t1, "second call must accumulate (>=)")
         if (allocated(error)) exit checks

         call check(error, t2 > 0.0_wp, "total must be positive")
         if (allocated(error)) exit checks

      end block checks
      continue
      call profiler_end()
   end subroutine test_repeated_calls

   subroutine test_disable_skips_timing(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: t, dummy
      checks: block

         call profiler_init(.true.)
         call profiler_disable()

         call profiler_start("region_off")
         call spin_work(dummy)
         call profiler_stop("region_off")

         t = profiler_get_time("region_off")
         call check(error, t == 0.0_wp, "disabled profiler must not record any time")
         if (allocated(error)) exit checks

         call profiler_enable()
         call profiler_start("region_on")
         call spin_work(dummy)
         call profiler_stop("region_on")
         t = profiler_get_time("region_on")
         call check(error, t > 0.0_wp, "re-enabled profiler must record time")
         if (allocated(error)) exit checks

      end block checks
      continue
      call profiler_end()
   end subroutine test_disable_skips_timing

   subroutine test_reset_clears_times(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: t, dummy
      checks: block

         call profiler_init(.true.)
         call profiler_start("region_r")
         call spin_work(dummy)
         call profiler_stop("region_r")

         call profiler_reset()
         t = profiler_get_time("region_r")
         call check(error, t == 0.0_wp, "reset must zero accumulated time")
         if (allocated(error)) exit checks

      end block checks
      continue
      call profiler_end()
   end subroutine test_reset_clears_times

   subroutine test_report_runs(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: dummy

      call profiler_init(.true.)
      call profiler_start("rpt")
      call spin_work(dummy)
      call profiler_stop("rpt")

      ! Should run without crashing both with and without an explicit title
      call profiler_report()
      call profiler_report("test_title")
      call profiler_report("with_root", root_region="rpt")

      call check(error, .true., "report should not crash")

      call profiler_end()
   end subroutine test_report_runs

   subroutine test_unknown_region(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: t

      call profiler_init(.true.)
      t = profiler_get_time("never_started")
      call check(error, t == 0.0_wp, "unknown region must return 0")
      call profiler_end()
   end subroutine test_unknown_region

   subroutine test_nvtx_only_flag(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: t, dummy

      call profiler_init(.true.)
      call profiler_start("nvtx_region", nvtx_only=.true.)
      call spin_work(dummy)
      call profiler_stop("nvtx_region")

      t = profiler_get_time("nvtx_region")
      call check(error, t > 0.0_wp, "nvtx_only region still records timing")

      ! Report should still run (nvtx_only entries are skipped from the table
      ! but the call must not crash).
      call profiler_report("with_nvtx_only")

      call profiler_end()
   end subroutine test_nvtx_only_flag

   subroutine test_nested_self_time(error)
      !! outer { work; inner { work } }: outer's self time is its time minus inner's.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: t_outer, t_inner, s_outer, s_inner, dummy
      checks: block

         call profiler_init(.true.)
         call profiler_start("outer")
         call spin_work(dummy)
         call profiler_start("inner")
         call spin_work(dummy)
         call profiler_stop("inner")
         call profiler_stop("outer")

         t_outer = profiler_get_time("outer")
         t_inner = profiler_get_time("inner")
         s_outer = profiler_get_self_time("outer")
         s_inner = profiler_get_self_time("inner")
         call check(error, s_outer > 0.0_wp .and. s_outer < t_outer, &
                    "outer self time must be positive and below its inclusive time")
         if (allocated(error)) exit checks
         call check(error, abs(s_outer + t_inner - t_outer) <= SUM_TOL, &
                    "outer self + inner time must equal outer time")
         if (allocated(error)) exit checks
         call check(error, abs(s_inner - t_inner) <= SUM_TOL, &
                    "a leaf region's self time is its whole time")
         if (allocated(error)) exit checks

      end block checks
      continue
      call profiler_end()
   end subroutine test_nested_self_time

   subroutine test_shared_child(error)
      !! a { c } then b { c }: c's time is split between the two parents, never double-counted.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: t_a, t_b, t_c, dummy
      checks: block

         call profiler_init(.true.)
         call profiler_start("parent_a")
         call profiler_start("child_c")
         call spin_work(dummy)
         call profiler_stop("child_c")
         call profiler_stop("parent_a")
         call profiler_start("parent_b")
         call profiler_start("child_c")
         call spin_work(dummy)
         call profiler_stop("child_c")
         call profiler_stop("parent_b")

         t_a = profiler_get_time("parent_a")
         t_b = profiler_get_time("parent_b")
         t_c = profiler_get_time("child_c")
         call check(error, abs(profiler_get_self_time("parent_a") + profiler_get_self_time("parent_b") &
                               + t_c - (t_a + t_b)) <= SUM_TOL, &
                    "self times of both parents plus the shared child must equal the parents' total")
         if (allocated(error)) exit checks
         call check(error, profiler_get_self_time("parent_a") < t_a, "parent_a must lose its child's time")
         if (allocated(error)) exit checks
         call check(error, profiler_get_self_time("parent_b") < t_b, "parent_b must lose its child's time")
         if (allocated(error)) exit checks

      end block checks
      continue
      call profiler_end()
   end subroutine test_shared_child

   subroutine test_hidden_parent(error)
      !! outer { hidden(nvtx_only) { inner } }: the report prints inner under outer, so outer's
      !! self time excludes inner but keeps the hidden region's own time.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: t_outer, t_inner, dummy
      checks: block

         call profiler_init(.true.)
         call profiler_start("outer_h")
         call profiler_start("hidden_h", nvtx_only=.true.)
         call spin_work(dummy)
         call profiler_start("inner_h")
         call spin_work(dummy)
         call profiler_stop("inner_h")
         call profiler_stop("hidden_h")
         call profiler_stop("outer_h")

         t_outer = profiler_get_time("outer_h")
         t_inner = profiler_get_time("inner_h")
         call check(error, abs(profiler_get_self_time("outer_h") + t_inner - t_outer) <= SUM_TOL, &
                    "outer self time must look through the nvtx_only region")
         if (allocated(error)) exit checks
         call profiler_report("nested_with_hidden", root_region="outer_h")

      end block checks
      continue
      call profiler_end()
   end subroutine test_hidden_parent

   subroutine test_nested_report(error)
      !! A three-deep tree, an out-of-order stop and a reset: the report must not crash, and the
      !! out-of-order stop must still charge each region.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: dummy
      checks: block

         call profiler_init(.true.)
         call profiler_start("loop")
         call profiler_start("lvl1")
         call profiler_start("lvl2")
         call spin_work(dummy)
         call profiler_stop("lvl1")
         ! lvl2 must clearly outlive lvl1: otherwise a clock tick between the two starts can make
         ! lvl2's total the shorter one and lvl1's self time positive.
         call spin_work(dummy)
         call profiler_stop("lvl2")
         call profiler_stop("loop")
         call check(error, profiler_get_self_time("lvl2") > 0.0_wp, &
                    "a region stopped after its parent must still charge its own call path")
         if (allocated(error)) exit checks
         ! lvl2 outlives lvl1, so lvl1's self time floors at 0 only if lvl2 stayed nested under it.
         call check(error, profiler_get_self_time("lvl1") == 0.0_wp, &
                    "lvl2 must stay nested under lvl1 after the out-of-order stop")
         if (allocated(error)) exit checks

         ! A region outside the report root goes to the Outside section.
         call profiler_start("after_loop")
         call spin_work(dummy)
         call profiler_stop("after_loop")
         call profiler_report("nested")
         call profiler_report("nested_root", root_region="loop")
         call profiler_reset()
         call check(error, profiler_get_self_time("lvl2") == 0.0_wp, "reset must zero call-path times")
         if (allocated(error)) exit checks
         call profiler_report("after_reset")

      end block checks
      continue
      call profiler_end()
   end subroutine test_nested_report

   subroutine test_deep_nesting(error)
      !! Nest past the call-stack depth: the untracked inner regions keep their flat totals, the
      !! report still runs, and a region opened afterwards is tracked normally.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: N_DEEP = 80
      character(len=16) :: names(N_DEEP)
      real(wp) :: dummy
      integer :: k
      checks: block

         call profiler_init(.true.)
         do k = 1, N_DEEP
            write (names(k), "(A,I0)") "deep_", k
            call profiler_start(trim(names(k)))
         end do
         call spin_work(dummy)
         do k = N_DEEP, 1, -1
            call profiler_stop(trim(names(k)))
         end do
         call check(error, profiler_get_time(trim(names(N_DEEP))) > 0.0_wp, &
                    "a region past the depth limit must keep its flat total")
         if (allocated(error)) exit checks

         call profiler_start("after_deep")
         call spin_work(dummy)
         call profiler_stop("after_deep")
         call check(error, abs(profiler_get_self_time("after_deep") - profiler_get_time("after_deep")) &
                    <= SUM_TOL, "a region opened after the overflow must be tracked as a leaf")
         if (allocated(error)) exit checks
         call profiler_report("deep")

      end block checks
      continue
      call profiler_end()
   end subroutine test_deep_nesting

   subroutine test_disable_open(error)
      !! Disabling with a region open drops it, so a region timed after re-enabling is top level.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: dummy
      checks: block

         call profiler_init(.true.)
         call profiler_start("left_open")
         call profiler_disable()
         call profiler_stop("left_open")
         call profiler_enable()
         call profiler_start("later")
         call spin_work(dummy)
         call profiler_stop("later")
         call profiler_start("left_open")
         call spin_work(dummy)
         call profiler_stop("left_open")
         call check(error, abs(profiler_get_self_time("left_open") - profiler_get_time("left_open")) &
                    <= SUM_TOL, "the dropped region must not have adopted the later one")
         if (allocated(error)) exit checks

      end block checks
      continue
      call profiler_end()
   end subroutine test_disable_open

end module test_profiler
