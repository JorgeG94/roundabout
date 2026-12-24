!! One device-resident pool of whole-field scratch, held by one owner for one call.
module rdb_field_pool
   !! Most of a slot's 3-D work arrays are SCRATCH for one call of their owner: the owner writes
   !! every element it reads before it returns. Owners run one after another on one device queue,
   !! so one shared pool of the MAXIMUM request serves all: `fld_pool` (`real(wp)`) and
   !! `fld_ipool` (integer), device-mapped once.
   !!
   !! Unlike `rdb_column_pool` (one kernel launch), a region lives for one call of its owner,
   !! across as many launches as that call makes, so a field can be filled in one kernel and
   !! read in the next.
   !!
   !! Protocol:
   !!   * Setup: `field_pool_reserve(nreal, nints)` with the largest request (sizes only).
   !!   * Top of a call: `field_pool_acquire(nreal, nints, owner)`, lay fields out at offsets, and
   !!     pass `fld_pool(off)` to explicit-shape dummies.
   !!   * A pointer component remapped onto the pool must be nullified before release, and never
   !!     read inside `do concurrent` (the device copy of the slot holds a stale descriptor).
   !!   * End of call: `field_pool_release(owner)`. Nothing written may be read after it.
   !!   * One owner holds the pool at a time, and owners never nest. Acquire while held, or
   !!     release by a non-holder, stops the run.
   !!   * Only an array written and last read within one call can be pooled. A field read in a
   !!     later call stays in its slot.
   !!   * `field_pool_cleanup` releases both arrays (engine exit-data path).
   !!
   !! Debug: `RDB_DEBUG_POISON_FIELD_POOL` (non-empty, not `0`) fills the pool with NaN on every
   !! acquire, so a read of an unwritten field fails instead of reading the previous owner's data.
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_logger, only: logger => global_logger
   use rdb_constants, only: wp
   implicit none
   private

   ! allow(C202)
   real(wp), allocatable, target, save, public :: fld_pool(:)
      !! Shared real field scratch, device-mapped while allocated.
   ! allow(C202)
   integer, allocatable, target, save, public :: fld_ipool(:)
      !! Shared integer field scratch.

   integer(int64), save :: reserve_real = 0_int64
      !! Largest real request announced by `field_pool_reserve`.
   integer(int64), save :: reserve_int = 0_int64
      !! Largest integer request announced by `field_pool_reserve`.
   integer, save :: poison_mode = -1
      !! -1 = environment not read yet, 0 = off, 1 = poison on every acquire.
   character(len=64), save :: holder = ""
      !! Name of the owner holding the pool; blank when free.
   logical, save :: warned_unreserved = .false.
      !! An acquire past every reservation has been logged (once per run).

   public :: field_pool_reserve, field_pool_acquire, field_pool_release, field_pool_cleanup
   public :: field_pool_set_poison, field_pool_reserved_bytes

contains

   subroutine field_pool_reserve(nreal, nints)
      !! Announce a request (elements) so the first `field_pool_acquire` allocates it at once.
      !! Records the size only; safe before the device is bound.
      integer(int64), intent(in) :: nreal
      integer(int64), intent(in), optional :: nints
      reserve_real = max(reserve_real, nreal)
      if (present(nints)) reserve_int = max(reserve_int, nints)
   end subroutine field_pool_reserve

   subroutine field_pool_acquire(nreal, nints, owner)
      !! Hand the pool to `owner` with at least `nreal` real and `nints` integer elements (and at
      !! least every reserved size), device-mapped.  Grow-only: a pool that has to grow is
      !! unmapped, reallocated and remapped, which is safe because nobody holds it.
      integer(int64), intent(in) :: nreal
      integer(int64), intent(in) :: nints
      character(len=*), intent(in) :: owner
      integer(int64) :: need_r, need_i, i
      real(wp) :: qnan
      integer :: ipoison

      if (len_trim(holder) > 0) then
         call logger%error("field pool: "//trim(owner)//" asked for the pool while "// &
                           trim(holder)//" holds it (two owners would share the same memory)")
         error stop "rdb_field_pool: nested acquire"
      end if
      holder = owner
      if ((nreal > reserve_real .or. nints > reserve_int) .and. .not. warned_unreserved) then
         ! Not an error (the pool grows), but the owner forgot `field_pool_reserve`, so the
         ! memory report undercounts the pool.
         call logger%warning("field pool: "//trim(owner)//" asked for more than any owner "// &
                             "reserved; the memory report undercounts the pool")
         warned_unreserved = .true.
      end if

      need_r = max(nreal, reserve_real, 1_int64)
      need_i = max(nints, reserve_int, 1_int64)
      if (allocated(fld_pool)) then
         if (size(fld_pool, kind=int64) < need_r) then
            !$omp target exit data map(delete: fld_pool)
            deallocate (fld_pool)
         end if
      end if
      ! No `source=` and `create`, not `copyin`: the contents are scratch, so neither copy is
      ! worth initialising, and leaving the host pages untouched keeps them uncommitted.
      if (.not. allocated(fld_pool)) then
         allocate (fld_pool(need_r))
         !$omp target enter data map(alloc: fld_pool)
      end if
      if (allocated(fld_ipool)) then
         if (size(fld_ipool, kind=int64) < need_i) then
            !$omp target exit data map(delete: fld_ipool)
            deallocate (fld_ipool)
         end if
      end if
      if (.not. allocated(fld_ipool)) then
         allocate (fld_ipool(need_i))
         !$omp target enter data map(alloc: fld_ipool)
      end if

      if (poison_mode < 0) poison_mode = poison_from_environment()
      if (poison_mode == 1) then
         qnan = ieee_value(0.0_wp, ieee_quiet_nan)
         ipoison = -huge(0)
         do concurrent(i=1:size(fld_pool, kind=int64))
            fld_pool(i) = qnan
         end do
         do concurrent(i=1:size(fld_ipool, kind=int64))
            fld_ipool(i) = ipoison
         end do
      end if
   end subroutine field_pool_acquire

   subroutine field_pool_release(owner)
      !! Give the pool back.  `owner` must be the name `field_pool_acquire` was given.
      character(len=*), intent(in) :: owner
      if (trim(holder) /= trim(owner)) then
         call logger%error("field pool: "//trim(owner)//" released the pool but the holder is '"// &
                           trim(holder)//"'")
         error stop "rdb_field_pool: release by a non-holder"
      end if
      holder = ""
   end subroutine field_pool_release

   subroutine field_pool_cleanup()
      !! Release both pools and forget the reserved sizes (engine exit-data path).
      if (allocated(fld_pool)) then
         !$omp target exit data map(delete: fld_pool)
         deallocate (fld_pool)
      end if
      if (allocated(fld_ipool)) then
         !$omp target exit data map(delete: fld_ipool)
         deallocate (fld_ipool)
      end if
      reserve_real = 0_int64
      reserve_int = 0_int64
      holder = ""
      warned_unreserved = .false.
   end subroutine field_pool_cleanup

   pure function field_pool_reserved_bytes() result(nbytes)
      !! Bytes the pool will hold once mapped: the reserved sizes (or the live ones, if larger).
      !! The pool maps at its first acquire, so the memory report logs it on its own line.
      integer(int64) :: nbytes
      integer(int64) :: nr, ni
      nr = reserve_real
      ni = reserve_int
      if (allocated(fld_pool)) nr = max(nr, size(fld_pool, kind=int64))
      if (allocated(fld_ipool)) ni = max(ni, size(fld_ipool, kind=int64))
      nbytes = nr*(storage_size(0.0_wp)/8) + ni*(storage_size(0)/8)
   end function field_pool_reserved_bytes

   subroutine field_pool_set_poison(on)
      !! Force the debug poisoning on or off, overriding the environment (tests).
      logical, intent(in) :: on
      poison_mode = merge(1, 0, on)
   end subroutine field_pool_set_poison

   function poison_from_environment() result(mode)
      !! 1 when `RDB_DEBUG_POISON_FIELD_POOL` is set, non-empty and not `0`, else 0.  A value
      !! longer than the buffer (`status = -1`, truncated) is a set value, not an unset one.
      integer :: mode
      character(len=8) :: val
      integer :: n, stat
      mode = 0
      call get_environment_variable("RDB_DEBUG_POISON_FIELD_POOL", val, length=n, status=stat)
      if ((stat /= 0 .and. stat /= -1) .or. n == 0) return
      if (stat == 0 .and. trim(adjustl(val)) == "0") return
      mode = 1
      call logger%warning("RDB_DEBUG_POISON_FIELD_POOL: the field pool is NaN-filled on every "// &
                          "acquire (debug; slower)")
   end function poison_from_environment

end module rdb_field_pool
