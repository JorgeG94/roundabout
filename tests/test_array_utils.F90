!! `rdb_array_utils :: ws_balanced_nwork`, the worker count of the warp-blocked column kernels.
module test_array_utils
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: WS_LANES
   use rdb_array_utils, only: ws_balanced_nwork
   implicit none
   private

   public :: collect_array_utils_tests

contains

   subroutine collect_array_utils_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("ws_balanced_nwork_split", test_ws_balanced_nwork_split) &
                  ]
   end subroutine collect_array_utils_tests

   subroutine test_ws_balanced_nwork_split(error)
      !! For a spread of column counts and caps (whole blocks, a cap that is not, a cap under
      !! one block, fewer columns than one block): the count is a whole number of
      !! `WS_LANES` blocks, never above the cap (or one block when the cap is smaller), and the
      !! kernels' striding (`do c = w, ncol, nwork`) then gives every worker the same number of
      !! columns to within one, the largest load being the least any `cap`-bounded count allows.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NCOLS(8) = [1, 5, 31, 32, 1000, 119808, 115200, 2000003]
      integer, parameter :: CAPS(6) = [1, 100, 1024, 8192, 20480, 65536]
      integer :: ic, ip, ncol, cap, nwork, capw, lo, hi, kmin
      character(len=120) :: tag

      do ic = 1, size(NCOLS)
         do ip = 1, size(CAPS)
            ncol = NCOLS(ic)
            cap = CAPS(ip)
            nwork = ws_balanced_nwork(ncol, cap)
            write (tag, '(a,i0,a,i0,a,i0)') ' (ncol=', ncol, ', cap=', cap, ', nwork=', nwork
            tag = trim(tag)//')'
            call check(error, nwork >= 1, "nwork must be positive"//trim(tag))
            if (allocated(error)) return
            call check(error, mod(nwork, WS_LANES) == 0, &
                       "nwork must be a whole number of WS_LANES blocks"//trim(tag))
            if (allocated(error)) return
            call check(error, nwork <= max(cap, WS_LANES), "nwork must not exceed the cap"//trim(tag))
            if (allocated(error)) return
            ! Columns per worker under the striding: ceil or floor of ncol/nwork.
            hi = (ncol + nwork - 1)/nwork
            lo = ncol/nwork
            call check(error, hi - lo <= 1, &
                       "per-worker column counts must differ by at most one"//trim(tag))
            if (allocated(error)) return
            ! Balanced: the busiest worker has no more columns than the cap forces.
            capw = max(WS_LANES, (cap/WS_LANES)*WS_LANES)
            kmin = (ncol + capw - 1)/capw
            call check(error, hi == kmin, "the busiest worker carries more than the cap forces"//trim(tag))
            if (allocated(error)) return
         end do
      end do
   end subroutine test_ws_balanced_nwork_split

end module test_array_utils
