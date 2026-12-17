!! `rdb_array_utils :: ws_balanced_nwork`, the worker count of the warp-blocked column kernels.
module test_array_utils
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, WS_LANES
   use rdb_array_utils, only: ws_balanced_nwork, ws_default_nwork, fill_gpu
   implicit none
   private

   public :: collect_array_utils_tests

contains

   subroutine collect_array_utils_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("ws_balanced_nwork_split", test_ws_balanced_nwork_split), &
                  new_unittest("ws_default_nwork_caps_and_blocks", &
                               test_ws_default_nwork), &
                  new_unittest("fill_gpu_ranks_and_bounds", test_fill_gpu_bounds) &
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

   subroutine test_ws_default_nwork(error)
      !! `ws_default_nwork`: every column its own worker up to the
      !! documented cap (32 768 when warp-blocked, 1024 host-side -- the
      !! same `merge` the source uses), then capped; always a whole number
      !! of `WS_LANES` blocks, never below one worker, and never decreasing
      !! in the column count.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NCOLS(11) = [0, 1, 5, 31, 32, 33, 1000, 1024, 1025, 32768, 2000003]
      integer :: ic, ncol, nwork, prev, cap
      character(len=120) :: tag

      cap = merge(32768, 1024, WS_LANES > 1)

      prev = 0
      do ic = 1, size(NCOLS)
         ncol = NCOLS(ic)
         nwork = ws_default_nwork(ncol)
         write (tag, '(a,i0,a,i0)') ' (ncol=', ncol, ', nwork=', nwork
         tag = trim(tag)//')'
         call check(error, nwork >= 1, "nwork must be positive"//trim(tag))
         if (allocated(error)) return
         call check(error, mod(nwork, WS_LANES) == 0, &
                    "nwork must be a whole number of WS_LANES blocks"//trim(tag))
         if (allocated(error)) return
         call check(error, nwork >= min(max(ncol, 1), cap), &
                    "every column its own worker up to the cap"//trim(tag))
         if (allocated(error)) return
         call check(error, nwork <= cap, "nwork must not exceed the cap"//trim(tag))
         if (allocated(error)) return
         call check(error, nwork >= prev, "nwork must not decrease with ncol"//trim(tag))
         if (allocated(error)) return
         prev = nwork
      end do

      ! Documented pins: the cap (a whole number of blocks on every build)
      ! maps to itself, one past it stays capped, and a partial block
      ! rounds UP to the next whole one.
      call check(error, ws_default_nwork(cap) == cap, "the cap maps to itself")
      if (allocated(error)) return
      call check(error, ws_default_nwork(cap + 1) == cap, "one past the cap stays capped")
      if (allocated(error)) return
      call check(error, ws_default_nwork(WS_LANES + 1) == 2*WS_LANES, &
                 "a partial second block rounds up to a whole one")
   end subroutine test_ws_default_nwork

   subroutine test_fill_gpu_bounds(error)
      !! `fill_gpu` through all three generic ranks: allocated with a
      !! sentinel source first, so a fill that missed any element leaves the
      !! sentinel behind and fails the `all` scan. The caller's lower bounds
      !! are not 1, but the assumed-shape dummy sees every array 1-based, so
      !! this is the plain whole-extent fill, not a separate bounds case.
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: a1(:), a2(:, :), a3(:, :, :)
      real(wp), parameter :: SENT = -999.0_wp
      real(wp), parameter :: VAL = 0.25_wp

      allocate (a1(-3:7), source=SENT)
      call fill_gpu(a1, VAL)
      call check(error, all(a1 == VAL), "1d: every element of a(-3:7) filled")
      if (allocated(error)) return
      deallocate (a1)

      allocate (a2(0:4, -2:3), source=SENT)
      call fill_gpu(a2, VAL)
      call check(error, all(a2 == VAL), "2d: every element of a(0:4,-2:3) filled")
      if (allocated(error)) return
      deallocate (a2)

      allocate (a3(-1:2, 0:3, 1:2), source=SENT)
      call fill_gpu(a3, VAL)
      call check(error, all(a3 == VAL), "3d: every element of a(-1:2,0:3,1:2) filled")
      if (allocated(error)) return
      deallocate (a3)

      ! Reusable on the same array: a second fill fully overwrites the
      ! first (no state, no append semantics).
      allocate (a1(11), source=SENT)
      call fill_gpu(a1, VAL)
      call fill_gpu(a1, -VAL)
      call check(error, all(a1 == -VAL), "1d: a refill overwrites the previous fill")
   end subroutine test_fill_gpu_bounds

end module test_array_utils
