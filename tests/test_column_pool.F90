!! `rdb_column_pool`: the shared device-resident scratch of the per-column kernels.
!!
!! The pool is SCRATCH by contract — every kernel writes each slot it reads in the same launch —
!! and its debug poison (`RDB_DEBUG_POISON_COLUMN_POOL`, here `column_pool_set_poison`) is what
!! lets a run prove that: with it on, every `column_pool_ensure` fills the pool with NaN (the
!! integer pool with `-huge(0)`) before the launch, so a read-before-write turns the answer NaN
!! instead of silently reusing another kernel's data.  That proof is only worth anything if the
!! fill lands where the kernels read, i.e. in the DEVICE copy on the `mem:separate` build; the
!! poison test therefore counts the poisoned values with a device reduction.  On a host build the
!! directives are inert and the reduction reads the one and only copy — the same question.
module test_column_pool
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use, intrinsic :: iso_fortran_env, only: int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_column_pool, only: col_pool, col_ipool, column_pool_reserve, column_pool_ensure, &
                              column_pool_cleanup, column_pool_set_poison, &
                              column_pool_reserved_bytes
   implicit none
   private

   public :: collect_column_pool_tests

contains

   subroutine collect_column_pool_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("column_pool_reserve_and_grow", test_reserve_and_grow), &
                  new_unittest("column_pool_poison_on_device", test_poison_on_device), &
                  new_unittest("column_pool_unpoisoned_is_writable", test_unpoisoned_writable) &
                  ]
   end subroutine collect_column_pool_tests

   subroutine test_reserve_and_grow(error)
      !! A reservation sizes the first allocation; a larger request grows it; cleanup releases
      !! both pools and forgets the reservation.
      type(error_type), allocatable, intent(out) :: error

      call column_pool_cleanup()
      call column_pool_set_poison(.false.)
      call column_pool_reserve(1000_int64, 40_int64)
      call check(error,.not. allocated(col_pool), "reserve must not allocate")
      if (allocated(error)) return
      call check(error, column_pool_reserved_bytes() == 1000_int64*storage_size(0.0_wp)/8 &
                 + 40_int64*storage_size(0)/8, "reserved bytes must report the reservation")
      if (allocated(error)) return

      call column_pool_ensure(10_int64)
      call check(error, size(col_pool, kind=int64) == 1000_int64, &
                 "the first ensure must allocate the reserved real size")
      if (allocated(error)) return
      call check(error, size(col_ipool, kind=int64) == 40_int64, &
                 "the first ensure must allocate the reserved integer size")
      if (allocated(error)) return

      call column_pool_ensure(500_int64, 7_int64)
      call check(error, size(col_pool, kind=int64) == 1000_int64, "a smaller request must not shrink")
      if (allocated(error)) return

      call column_pool_ensure(2500_int64, 90_int64)
      call check(error, size(col_pool, kind=int64) == 2500_int64 .and. &
                 size(col_ipool, kind=int64) == 90_int64, "a larger request must grow the pool")
      if (allocated(error)) return

      call column_pool_cleanup()
      call check(error,.not. allocated(col_pool) .and. .not. allocated(col_ipool), &
                 "cleanup must release both pools")
      if (allocated(error)) return
      call check(error, column_pool_reserved_bytes() == 0_int64, "cleanup must forget the reservation")
   end subroutine test_reserve_and_grow

   subroutine test_poison_on_device(error)
      !! With the poison on, the pool the next kernel sees holds NaN / -huge everywhere — also
      !! after a device kernel has written it and also after a grow.
      type(error_type), allocatable, intent(out) :: error
      integer(int64) :: n, ni, nbad, ibad

      call column_pool_cleanup()
      call column_pool_set_poison(.true.)
      checks: block
         n = 4099_int64
         ni = 517_int64
         call column_pool_ensure(n, ni)
         nbad = count_finite(size(col_pool, kind=int64), col_pool)
         ibad = count_not_poison(size(col_ipool, kind=int64), col_ipool)
         call check(error, nbad == 0_int64 .and. ibad == 0_int64, &
                    "poison on: a fresh pool must read NaN / -huge on the device")
         if (allocated(error)) exit checks

         ! A kernel dirties it (as a launch would), the next ensure must re-poison it.
         call fill_real(size(col_pool, kind=int64), col_pool, 1.0_wp)
         call fill_int(size(col_ipool, kind=int64), col_ipool, 3)
         call column_pool_ensure(n, ni)
         nbad = count_finite(size(col_pool, kind=int64), col_pool)
         ibad = count_not_poison(size(col_ipool, kind=int64), col_ipool)
         call check(error, nbad == 0_int64 .and. ibad == 0_int64, &
                    "poison on: ensure must re-poison what the previous launch wrote")
         if (allocated(error)) exit checks

         ! A grow remaps the pool; the new device copy must be poisoned too.
         call column_pool_ensure(3*n, 2*ni)
         nbad = count_finite(size(col_pool, kind=int64), col_pool)
         ibad = count_not_poison(size(col_ipool, kind=int64), col_ipool)
         call check(error, nbad == 0_int64 .and. ibad == 0_int64, &
                    "poison on: a grown pool must read NaN / -huge on the device")
      end block checks
      call column_pool_set_poison(.false.)
      call column_pool_cleanup()
   end subroutine test_poison_on_device

   subroutine test_unpoisoned_writable(error)
      !! Poison off: what a kernel writes is what the next kernel reads (ensure does not touch
      !! the contents when nothing has to grow).
      type(error_type), allocatable, intent(out) :: error
      integer(int64) :: n, nbad

      call column_pool_cleanup()
      call column_pool_set_poison(.false.)
      n = 777_int64
      call column_pool_ensure(n)
      call fill_real(size(col_pool, kind=int64), col_pool, 2.0_wp)
      call column_pool_ensure(n)
      nbad = count_not_value(size(col_pool, kind=int64), col_pool, 2.0_wp)
      call check(error, nbad == 0_int64, "poison off: ensure must leave the contents alone")
      call column_pool_cleanup()
   end subroutine test_unpoisoned_writable

   pure subroutine fill_real(n, a, val)
      !! Device-side write (the pool is device-present after `column_pool_ensure`).
      integer(int64), intent(in) :: n
      real(wp), intent(inout) :: a(n)
      real(wp), intent(in) :: val
      integer(int64) :: i
      do concurrent(i=1:n)
         a(i) = val
      end do
   end subroutine fill_real

   pure subroutine fill_int(n, a, val)
      !! Device-side write of the integer pool.
      integer(int64), intent(in) :: n
      integer, intent(inout) :: a(n)
      integer, intent(in) :: val
      integer(int64) :: i
      do concurrent(i=1:n)
         a(i) = val
      end do
   end subroutine fill_int

   function count_finite(n, a) result(nbad)
      !! Device-side count of FINITE values (each one escaped the poison).
      integer(int64), intent(in) :: n
      real(wp), intent(in) :: a(n)
      integer(int64) :: nbad, i
      nbad = 0_int64
      !$omp target teams distribute parallel do reduction(+:nbad)
      do i = 1, n
         if (ieee_is_finite(a(i))) nbad = nbad + 1_int64
      end do
   end function count_finite

   function count_not_poison(n, a) result(nbad)
      !! Device-side count of integer slots not holding the poison `-huge(0)`.
      integer(int64), intent(in) :: n
      integer, intent(in) :: a(n)
      integer(int64) :: nbad, i
      nbad = 0_int64
      !$omp target teams distribute parallel do reduction(+:nbad)
      do i = 1, n
         if (a(i) /= -huge(0)) nbad = nbad + 1_int64
      end do
   end function count_not_poison

   function count_not_value(n, a, val) result(nbad)
      !! Device-side count of slots not equal to `val`.
      integer(int64), intent(in) :: n
      real(wp), intent(in) :: a(n)
      real(wp), intent(in) :: val
      integer(int64) :: nbad, i
      nbad = 0_int64
      !$omp target teams distribute parallel do reduction(+:nbad)
      do i = 1, n
         if (a(i) /= val) nbad = nbad + 1_int64
      end do
   end function count_not_value

end module test_column_pool
