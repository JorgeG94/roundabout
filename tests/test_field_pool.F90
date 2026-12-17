!! `rdb_field_pool`: the shared device-resident whole-field scratch, held by one owner per call.
!!
!! The pool is SCRATCH by contract: an owner writes every element it reads within one call
!! (`field_pool_acquire` .. `field_pool_release`), and nothing survives to the next holder.  Its
!! debug poison (`RDB_DEBUG_POISON_FIELD_POOL`, here `field_pool_set_poison`) is what lets a run
!! prove that: with it on, every acquire fills the pool with NaN (the integer pool with
!! `-huge(0)`), so an owner that reads what the previous holder left turns its answer NaN.  The
!! fill must land where the kernels read, i.e. in the DEVICE copy on the `mem:separate` build, so
!! the poison checks count with a device reduction.  The owners themselves run poisoned in the
!! `rdb_<owner test>_poison` ctest variants (tests/CMakeLists.txt, `RDB_COLUMN_POOL_POISON_TESTS`).
module test_field_pool
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use, intrinsic :: iso_fortran_env, only: int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_field_pool, only: fld_pool, fld_ipool, field_pool_reserve, field_pool_acquire, &
                             field_pool_release, field_pool_cleanup, field_pool_set_poison, &
                             field_pool_reserved_bytes
   implicit none
   private

   public :: collect_field_pool_tests

contains

   subroutine collect_field_pool_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("field_pool_reserve_and_grow", test_reserve_and_grow), &
                  new_unittest("field_pool_poison_on_device", test_poison_on_device), &
                  new_unittest("field_pool_unpoisoned_survives_launches", test_unpoisoned_survives), &
                  new_unittest("field_pool_pointer_remap", test_pointer_remap) &
                  ]
   end subroutine collect_field_pool_tests

   subroutine test_reserve_and_grow(error)
      !! A reservation sizes the first allocation without allocating; a larger acquire grows the
      !! pool, a smaller one does not shrink it; the pool can be re-acquired after a release;
      !! cleanup releases both arrays and forgets the reservation.
      type(error_type), allocatable, intent(out) :: error

      call field_pool_cleanup()
      call field_pool_set_poison(.false.)
      call field_pool_reserve(1000_int64, 40_int64)
      call field_pool_reserve(600_int64)
      call check(error,.not. allocated(fld_pool), "reserve must not allocate")
      if (allocated(error)) return
      call check(error, field_pool_reserved_bytes() == 1000_int64*storage_size(0.0_wp)/8 &
                 + 40_int64*storage_size(0)/8, "reserved bytes must report the largest reservation")
      if (allocated(error)) return

      call field_pool_acquire(10_int64, 0_int64, "owner_a")
      call check(error, size(fld_pool, kind=int64) == 1000_int64 .and. &
                 size(fld_ipool, kind=int64) == 40_int64, &
                 "the first acquire must allocate the reserved sizes")
      call field_pool_release("owner_a")
      if (allocated(error)) return

      call field_pool_acquire(500_int64, 7_int64, "owner_b")
      call check(error, size(fld_pool, kind=int64) == 1000_int64, "a smaller request must not shrink")
      call field_pool_release("owner_b")
      if (allocated(error)) return

      call field_pool_acquire(2500_int64, 90_int64, "owner_a")
      call check(error, size(fld_pool, kind=int64) == 2500_int64 .and. &
                 size(fld_ipool, kind=int64) == 90_int64, "a larger request must grow the pool")
      call field_pool_release("owner_a")
      if (allocated(error)) return
      call check(error, field_pool_reserved_bytes() == 2500_int64*storage_size(0.0_wp)/8 &
                 + 90_int64*storage_size(0)/8, "reserved bytes must follow a grown pool")
      if (allocated(error)) return

      call field_pool_cleanup()
      call check(error,.not. allocated(fld_pool) .and. .not. allocated(fld_ipool), &
                 "cleanup must release both pools")
      if (allocated(error)) return
      call check(error, field_pool_reserved_bytes() == 0_int64, "cleanup must forget the reservation")
   end subroutine test_reserve_and_grow

   subroutine test_poison_on_device(error)
      !! With the poison on, the pool the next holder sees reads NaN / -huge everywhere: when
      !! fresh, after the previous holder wrote it on the device, and after a grow.
      type(error_type), allocatable, intent(out) :: error
      integer(int64) :: n, ni, nbad, ibad

      call field_pool_cleanup()
      call field_pool_set_poison(.true.)
      checks: block
         n = 4099_int64
         ni = 517_int64
         call field_pool_acquire(n, ni, "first")
         nbad = count_finite(size(fld_pool, kind=int64), fld_pool)
         ibad = count_not_poison(size(fld_ipool, kind=int64), fld_ipool)
         call check(error, nbad == 0_int64 .and. ibad == 0_int64, &
                    "poison on: a fresh pool must read NaN / -huge on the device")
         ! The holder writes it (as an owner's kernels would), then hands it back.
         call fill_real(size(fld_pool, kind=int64), fld_pool, 1.0_wp)
         call fill_int(size(fld_ipool, kind=int64), fld_ipool, 3)
         call field_pool_release("first")
         if (allocated(error)) exit checks

         call field_pool_acquire(n, ni, "second")
         nbad = count_finite(size(fld_pool, kind=int64), fld_pool)
         ibad = count_not_poison(size(fld_ipool, kind=int64), fld_ipool)
         call field_pool_release("second")
         call check(error, nbad == 0_int64 .and. ibad == 0_int64, &
                    "poison on: acquire must re-poison what the previous holder wrote")
         if (allocated(error)) exit checks

         call field_pool_acquire(3*n, 2*ni, "grown")
         nbad = count_finite(size(fld_pool, kind=int64), fld_pool)
         ibad = count_not_poison(size(fld_ipool, kind=int64), fld_ipool)
         call field_pool_release("grown")
         call check(error, nbad == 0_int64 .and. ibad == 0_int64, &
                    "poison on: a grown pool must read NaN / -huge on the device")
      end block checks
      call field_pool_set_poison(.false.)
      call field_pool_cleanup()
   end subroutine test_poison_on_device

   subroutine test_unpoisoned_survives(error)
      !! Poison off: what one kernel of the holder writes, its next kernel reads (the pool is the
      !! same device memory across launches within a call), and an acquire that does not grow
      !! leaves the contents alone.
      type(error_type), allocatable, intent(out) :: error
      integer(int64) :: n, nbad

      call field_pool_cleanup()
      call field_pool_set_poison(.false.)
      n = 777_int64
      call field_pool_acquire(n, 0_int64, "writer")
      call fill_real(n, fld_pool, 2.0_wp)
      nbad = count_not_value(n, fld_pool, 2.0_wp)
      call field_pool_release("writer")
      call check(error, nbad == 0_int64, "a later launch of the same call must read what was written")
      if (allocated(error)) return
      call field_pool_acquire(n, 0_int64, "reader")
      nbad = count_not_value(n, fld_pool, 2.0_wp)
      call field_pool_release("reader")
      call check(error, nbad == 0_int64, "poison off: acquire must leave the contents alone")
      call field_pool_cleanup()
   end subroutine test_unpoisoned_survives

   subroutine test_pointer_remap(error)
      !! The pointer-component path of the protocol: a rank-3 `pointer, contiguous` remapped
      !! onto a slice of the pool addresses the same elements as `fld_pool(o:)`, so a field
      !! written through the pointer is read back at the documented offset.
      type(error_type), allocatable, intent(out) :: error
      real(wp), pointer, contiguous :: x(:, :, :)
      integer, parameter :: n1 = 5, n2 = 4, n3 = 3
      integer(int64) :: o, n, nbad

      call field_pool_cleanup()
      call field_pool_set_poison(.false.)
      n = int(n1*n2*n3, int64)
      o = 101_int64
      call field_pool_acquire(o + n - 1, 0_int64, "remap")
      x(1:n1, 1:n2, 1:n3) => fld_pool(o:o + n - 1)
      call fill_real(o - 1, fld_pool, 0.0_wp)
      call fill_3d(n1, n2, n3, x, 7.0_wp)
      nbad = count_not_value(n, fld_pool(o:o + n - 1), 7.0_wp) + &
             count_not_value(o - 1, fld_pool, 0.0_wp)
      nullify (x)
      call field_pool_release("remap")
      call check(error, nbad == 0_int64, &
                 "a pointer remapped onto fld_pool(o:) must write exactly those elements")
      call field_pool_cleanup()
   end subroutine test_pointer_remap

   pure subroutine fill_real(n, a, val)
      !! Device-side write (the pool is device-present while held).
      integer(int64), intent(in) :: n
      real(wp), intent(inout) :: a(n)
      real(wp), intent(in) :: val
      integer(int64) :: i
      do concurrent(i=1:n)
         a(i) = val
      end do
   end subroutine fill_real

   pure subroutine fill_3d(n1, n2, n3, a, val)
      !! Device-side write of a rank-3 field.
      integer, intent(in) :: n1, n2, n3
      real(wp), intent(inout) :: a(n1, n2, n3)
      real(wp), intent(in) :: val
      integer :: i, j, k
      do concurrent(k=1:n3, j=1:n2, i=1:n1)
         a(i, j, k) = val
      end do
   end subroutine fill_3d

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

end module test_field_pool
