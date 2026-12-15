!! One device-resident pool of whole-field scratch, held by one owner for one call.
module rdb_field_pool
   !! Most of a slot's 3-D work arrays are SCRATCH at the scale of one call of their owner: the
   !! owner writes every element it later reads before it returns, and nothing survives to its
   !! next call.  Each slot owning its own copy for the whole run makes the footprint the SUM of
   !! every owner's scratch; the step runs the owners one after another on one device queue, so
   !! the MAXIMUM is enough.  This module owns that memory: one `real(wp)` array `fld_pool` and
   !! one integer array `fld_ipool`, sized to the largest single request and device-mapped once.
   !!
   !! How it differs from `rdb_column_pool`: a column-pool region lives for ONE kernel launch
   !! (the pool may be regrown or poisoned before every launch).  A field-pool region lives for
   !! one call of its owner, across as many launches as that call makes, so the owner can fill
   !! a field in one kernel and read it in the next.  The two pools are separate allocations
   !! and an owner may use both at once.
   !!
   !! Protocol:
   !!   * At setup an owner calls `field_pool_reserve(nreal, nints)` with its largest request
   !!     (elements), so the pool is allocated once and the memory report counts all of it.  It
   !!     records a size only: nothing is allocated or mapped before the device is bound.
   !!   * At the top of a call the owner calls `field_pool_acquire(nreal, nints, owner)`, lays
   !!     its fields out at offsets of its own choosing inside `fld_pool` / `fld_ipool`, and
   !!     passes `fld_pool(off)` to the kernels' explicit-shape dummies (sequence association,
   !!     so the kernels do not change).  Kernels open `!$acc data present(...)` as usual.
   !!   * An owner whose fields are reached through its slot (a halo exchange that takes the
   !!     slot's rank-4 array, a type-bound target builder) may instead keep `pointer,
   !!     contiguous` components and remap them onto the pool for the call
   !!     (`x(1:n1, 1:n2, 1:n3) => fld_pool(o:o + n - 1)`), nullifying them before the release
   !!     (`rdb_continuity` drain, `rdb_ocean_vcoord` remap).  Such a component is only ever
   !!     handed to an explicit-shape dummy: never read through the slot inside a `do
   !!     concurrent` (the device copy of the slot holds a stale descriptor for it).
   !!   * Before it returns, the owner calls `field_pool_release(owner)`.  Nothing it wrote may
   !!     be read after that, by it or by anyone else.
   !!   * Only one owner holds the pool at a time.  `field_pool_acquire` while it is held stops
   !!     the run (it would hand two owners the same memory); so does a release by an owner
   !!     that does not hold it.  The check is a host-side flag, no device work.
   !!   * `field_pool_cleanup` releases both arrays (engine exit-data path).
   !!   * What CAN be pooled: an array written and last read inside one call of its owner.  A
   !!     field read in a later call (a tendency applied at the end of the stage, a restart field,
   !!     a diagnostic, a test that reads it after the call) stays in its slot.  Owners never
   !!     nest: no owner calls another while it holds the pool.
   !!
   !! Owners: Redi (`redi_apply_flux`), vertical diffusion (momentum, tracers, BBL), the
   !! windowed tracer drain, the ALE remap, the FV_MOM6 pressure gradient, the horizontal
   !! viscosity, tracer diffusion, vertical tracer advection, isopycnal slopes, GM, and the
   !! CICE-port ice transport (`ice_step_transport`, owner `"ice_transport"`, through the
   !! workspace's `pool_hold` / `pool_drop`).  A test that reads or writes a pooled workspace's
   !! buffers between calls holds the pool itself around that access, under its own owner name
   !! (`test_cice_closure` `clip_booked`).
   !! `fld_ipool` has no owner yet (every acquire asks for 0 integers); it is kept so an owner
   !! with integer scratch (index maps, per-cell counts) can pool it the same way.
   !!
   !! Debug: with the environment variable `RDB_DEBUG_POISON_FIELD_POOL` set to a non-empty
   !! value other than `0`, every `field_pool_acquire` fills the pool with quiet NaN (the integer
   !! pool with `-huge(0)`), so an owner that reads a field it did not write in the same call
   !! fails instead of silently reading the previous owner's data.  `tests/test_field_pool.F90`
   !! checks the fill lands on the device; the owners' tests run again poisoned as
   !! `rdb_<test>_poison` (`RDB_COLUMN_POOL_POISON_TESTS` in `tests/CMakeLists.txt`).
   use rdb_constants, only: wp
   use, intrinsic :: iso_fortran_env, only: int64
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use pic_logger, only: logger => global_logger
   implicit none
   private

   real(wp), allocatable, target, save, public :: fld_pool(:)
      !! Shared real field scratch, device-mapped while allocated.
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
            !$acc exit data delete(fld_pool)
            deallocate (fld_pool)
         end if
      end if
      ! No `source=` and `create`, not `copyin`: the contents are scratch, so neither copy is
      ! worth initialising, and leaving the host pages untouched keeps them uncommitted.
      if (.not. allocated(fld_pool)) then
         allocate (fld_pool(need_r))
         !$acc enter data create(fld_pool)
      end if
      if (allocated(fld_ipool)) then
         if (size(fld_ipool, kind=int64) < need_i) then
            !$acc exit data delete(fld_ipool)
            deallocate (fld_ipool)
         end if
      end if
      if (.not. allocated(fld_ipool)) then
         allocate (fld_ipool(need_i))
         !$acc enter data create(fld_ipool)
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
         !$acc exit data delete(fld_pool)
         deallocate (fld_pool)
      end if
      if (allocated(fld_ipool)) then
         !$acc exit data delete(fld_ipool)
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
