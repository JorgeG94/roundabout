!! One device-resident scratch pool shared by every per-column kernel workspace.
module rdb_column_pool
   !! Scratch workspaces (`rdb_constants :: WS_LANES`) shared by the column kernels (ALE remap,
   !! density targets, kappa-shear, Redi, GM, wave speed, tidal and BBL mixing, min-thickness
   !! borrow, diagnostic remaps). Kernels write every slot they read in the same call and run in
   !! order on one device queue, so one pool serves all: `col_pool` (`real(wp)`) and `col_ipool`
   !! (integer), sized to the largest request and device-mapped once.
   !!
   !! Protocol:
   !!   * An owner calls `column_pool_reserve` at setup with its largest request (elements), so
   !!     the setup memory report counts the pool. It records a size only; nothing is mapped
   !!     before the device is bound.
   !!   * Before EVERY launch: `column_pool_ensure(nreal, nints)` (a size compare unless it must
   !!     grow), then pass `col_pool` / `col_ipool` (or an element) to the explicit-shape `ws`
   !!     dummies, inside `!$acc data present(ws)`.
   !!   * `column_pool_cleanup` releases both arrays (engine exit-data path).
   !!
   !! Debug: `RDB_DEBUG_POISON_COLUMN_POOL` (non-empty, not `0`) fills the pool with NaN (integer
   !! pool `-huge(0)`) on every ensure, so a read of an unwritten slot fails loudly.
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_logger, only: logger => global_logger
   use rdb_constants, only: wp
   implicit none
   private

   ! allow(C202)
   real(wp), allocatable, target, save, public :: col_pool(:)
      !! Shared real workspace, device-mapped while allocated.
   ! allow(C202)
   integer, allocatable, target, save, public :: col_ipool(:)
      !! Shared integer workspace (index scratch of kappa-shear and Redi).

   integer(int64), save :: reserve_real = 0_int64
      !! Largest real request announced by `column_pool_reserve`.
   integer(int64), save :: reserve_int = 0_int64
      !! Largest integer request announced by `column_pool_reserve`.
   integer, save :: poison_mode = -1
      !! -1 = environment not read yet, 0 = off, 1 = poison before every launch.

   public :: column_pool_reserve, column_pool_ensure, column_pool_cleanup
   public :: column_pool_set_poison, column_pool_reserved_bytes

contains

   subroutine column_pool_reserve(nreal, nints)
      !! Announce a request (elements) so the first `column_pool_ensure` allocates it at once.
      !! Records the size only; safe before the device is bound.
      integer(int64), intent(in) :: nreal
      integer(int64), intent(in), optional :: nints
      reserve_real = max(reserve_real, nreal)
      if (present(nints)) reserve_int = max(reserve_int, nints)
   end subroutine column_pool_reserve

   subroutine column_pool_ensure(nreal, nints)
      !! Make `col_pool` at least `nreal` and `col_ipool` at least `nints` elements (and at least
      !! every reserved size), device-mapped.  Grow-only: an array that has to grow is unmapped,
      !! reallocated and remapped (its contents are scratch).  Call before every launch.
      integer(int64), intent(in) :: nreal
      integer(int64), intent(in), optional :: nints
      integer(int64) :: need_r, need_i, i
      real(wp) :: qnan
      integer :: ipoison

      need_r = max(nreal, reserve_real, 1_int64)
      need_i = max(reserve_int, 1_int64)
      if (present(nints)) need_i = max(need_i, nints)
      if (allocated(col_pool)) then
         if (size(col_pool, kind=int64) < need_r) then
            !$omp target exit data map(delete: col_pool)
            deallocate (col_pool)
         end if
      end if
      ! No `source=` and `create`, not `copyin`: the contents are scratch (written before they
      ! are read in every launch), so neither copy is worth initialising — a zero fill would
      ! first-touch up to GiBs of host pages per rank for nothing.
      if (.not. allocated(col_pool)) then
         allocate (col_pool(need_r))
         !$omp target enter data map(alloc: col_pool)
      end if
      if (allocated(col_ipool)) then
         if (size(col_ipool, kind=int64) < need_i) then
            !$omp target exit data map(delete: col_ipool)
            deallocate (col_ipool)
         end if
      end if
      if (.not. allocated(col_ipool)) then
         allocate (col_ipool(need_i))
         !$omp target enter data map(alloc: col_ipool)
      end if

      if (poison_mode < 0) poison_mode = poison_from_environment()
      if (poison_mode == 1) then
         qnan = ieee_value(0.0_wp, ieee_quiet_nan)
         ipoison = -huge(0)
         do concurrent(i=1:size(col_pool, kind=int64))
            col_pool(i) = qnan
         end do
         do concurrent(i=1:size(col_ipool, kind=int64))
            col_ipool(i) = ipoison
         end do
      end if
   end subroutine column_pool_ensure

   subroutine column_pool_cleanup()
      !! Release both pools and forget the reserved sizes (engine exit-data path).
      if (allocated(col_pool)) then
         !$omp target exit data map(delete: col_pool)
         deallocate (col_pool)
      end if
      if (allocated(col_ipool)) then
         !$omp target exit data map(delete: col_ipool)
         deallocate (col_ipool)
      end if
      reserve_real = 0_int64
      reserve_int = 0_int64
   end subroutine column_pool_cleanup

   pure function column_pool_reserved_bytes() result(nbytes)
      !! Bytes the pool will hold once mapped: the reserved sizes (or the live ones, if larger).
      !! Not part of the state's counted mapping: the pool maps at the first launch, so the
      !! memory report logs it on its own line and its growth after setup as device growth.
      integer(int64) :: nbytes
      integer(int64) :: nr, ni
      nr = reserve_real
      ni = reserve_int
      if (allocated(col_pool)) nr = max(nr, size(col_pool, kind=int64))
      if (allocated(col_ipool)) ni = max(ni, size(col_ipool, kind=int64))
      nbytes = nr*(storage_size(0.0_wp)/8) + ni*(storage_size(0)/8)
   end function column_pool_reserved_bytes

   subroutine column_pool_set_poison(on)
      !! Turn the before-launch NaN fill on or off, overriding the environment (tests).
      logical, intent(in) :: on
      poison_mode = merge(1, 0, on)
   end subroutine column_pool_set_poison

   function poison_from_environment() result(mode)
      !! 1 when `RDB_DEBUG_POISON_COLUMN_POOL` is set, non-empty and not `0`, else 0.  A value
      !! longer than the buffer (`status = -1`, truncated) is a set value, not an unset one.
      integer :: mode
      character(len=8) :: val
      integer :: n, stat
      mode = 0
      call get_environment_variable("RDB_DEBUG_POISON_COLUMN_POOL", val, length=n, status=stat)
      if ((stat /= 0 .and. stat /= -1) .or. n == 0) return
      if (stat == 0 .and. trim(adjustl(val)) == "0") return
      mode = 1
      call logger%warning("RDB_DEBUG_POISON_COLUMN_POOL: the column pool is NaN-filled before "// &
                          "every kernel launch (debug; slower)")
   end function poison_from_environment

end module rdb_column_pool
