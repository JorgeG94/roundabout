module rdb_lazy_fill
   !! Fill an array with a constant WITHOUT touching its host pages on the offload build.
   !!
   !! Under `mem:separate` every device array has a host twin.  `allocate(a, source=0)` plus
   !! `enter data copyin(a)` WRITES every host page, so the twin becomes resident host memory the
   !! host never reads (most of the ~1.7 KB/cell of host RSS the 0.25-degree case grew in setup).
   !! Linux commits an anonymous page only on its first write, so a twin allocated without
   !! `source=` and mapped with `create` costs address space only.  The pair below gives exactly
   !! the old contents on either build:
   !!
   !!   * `alloc_fill(a, v)` after `allocate(a)`: fills the HOST array on a build that does not
   !!     offload (the host copy IS the array); a no-op on the offload build.
   !!   * `device_fill(a, v)` after `!$acc enter data create(a)`: fills the DEVICE copy on the
   !!     offload build; a no-op otherwise.
   !!
   !! "Offload build" is `RDB_GPU_OFFLOAD`, NOT `_OPENACC`: the OpenMP-offload builds (NVHPC
   !! `-mp=gpu`, Flang `--offload-arch`, ifx `spir64`) lack `_OPENACC` but map `create` as
   !! `map(alloc:)`, and NVHPC `-acc=multicore` defines `_OPENACC` but shares one copy.
   !!
   !! Use it only for arrays the HOST never reads or writes between allocation and device fill,
   !! and reads afterwards only through `!$acc update self`.  Arrays set on the host at setup
   !! (initial conditions, metrics, file reads) and restart state (restored on the host before
   !! the map) keep `source=` + `copyin`: never `alloc_fill` + `copyin`, which ships an unfilled
   !! host array to the device on the offload build.  The fills take a flat
   !! explicit-shape dummy (sequence association with a whole contiguous allocatable), so one
   !! routine serves every rank.
   use rdb_constants, only: wp
   implicit none
   private

   public :: alloc_fill, device_fill

   interface alloc_fill
      module procedure alloc_fill_r1, alloc_fill_r2, alloc_fill_r3, alloc_fill_r4
      module procedure alloc_fill_i1, alloc_fill_i2, alloc_fill_i3
   end interface alloc_fill

   interface device_fill
      module procedure device_fill_r1, device_fill_r2, device_fill_r3, device_fill_r4
      module procedure device_fill_i1, device_fill_i2, device_fill_i3
   end interface device_fill

contains

   ! ---- flat kernels -----------------------------------------------------------------------------

   subroutine fill_flat_r(n, a, v)
      !! `a(1:n) = v` as a `do concurrent` (on the device when `a` is device-present).
      integer, intent(in) :: n
      real(wp), intent(inout) :: a(n)
      real(wp), intent(in) :: v
      integer :: i
      do concurrent(i=1:n)
         a(i) = v
      end do
   end subroutine fill_flat_r

   subroutine fill_flat_i(n, a, v)
      !! `a(1:n) = v` as a `do concurrent` (on the device when `a` is device-present).
      integer, intent(in) :: n
      integer, intent(inout) :: a(n)
      integer, intent(in) :: v
      integer :: i
      do concurrent(i=1:n)
         a(i) = v
      end do
   end subroutine fill_flat_i

   ! ---- alloc_fill: host fill on the build without OpenACC ---------------------------------------

   subroutine alloc_fill_r1(a, v)
      !! Host fill unless the build offloads (`RDB_GPU_OFFLOAD`); no-op on the offload build.
      real(wp), intent(inout), contiguous :: a(:)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      real(wp), intent(in) :: v
#ifndef RDB_GPU_OFFLOAD
      call fill_flat_r(size(a), a, v)
#endif
   end subroutine alloc_fill_r1

   subroutine alloc_fill_r2(a, v)
      !! Host fill unless the build offloads (`RDB_GPU_OFFLOAD`); no-op on the offload build.
      real(wp), intent(inout), contiguous :: a(:, :)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      real(wp), intent(in) :: v
#ifndef RDB_GPU_OFFLOAD
      call fill_flat_r(size(a), a, v)
#endif
   end subroutine alloc_fill_r2

   subroutine alloc_fill_r3(a, v)
      !! Host fill unless the build offloads (`RDB_GPU_OFFLOAD`); no-op on the offload build.
      real(wp), intent(inout), contiguous :: a(:, :, :)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      real(wp), intent(in) :: v
#ifndef RDB_GPU_OFFLOAD
      call fill_flat_r(size(a), a, v)
#endif
   end subroutine alloc_fill_r3

   subroutine alloc_fill_r4(a, v)
      !! Host fill unless the build offloads (`RDB_GPU_OFFLOAD`); no-op on the offload build.
      real(wp), intent(inout), contiguous :: a(:, :, :, :)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      real(wp), intent(in) :: v
#ifndef RDB_GPU_OFFLOAD
      call fill_flat_r(size(a), a, v)
#endif
   end subroutine alloc_fill_r4

   subroutine alloc_fill_i1(a, v)
      !! Host fill unless the build offloads (`RDB_GPU_OFFLOAD`); no-op on the offload build.
      integer, intent(inout), contiguous :: a(:)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      integer, intent(in) :: v
#ifndef RDB_GPU_OFFLOAD
      call fill_flat_i(size(a), a, v)
#endif
   end subroutine alloc_fill_i1

   subroutine alloc_fill_i2(a, v)
      !! Host fill unless the build offloads (`RDB_GPU_OFFLOAD`); no-op on the offload build.
      integer, intent(inout), contiguous :: a(:, :)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      integer, intent(in) :: v
#ifndef RDB_GPU_OFFLOAD
      call fill_flat_i(size(a), a, v)
#endif
   end subroutine alloc_fill_i2

   subroutine alloc_fill_i3(a, v)
      !! Host fill unless the build offloads (`RDB_GPU_OFFLOAD`); no-op on the offload build.
      integer, intent(inout), contiguous :: a(:, :, :)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      integer, intent(in) :: v
#ifndef RDB_GPU_OFFLOAD
      call fill_flat_i(size(a), a, v)
#endif
   end subroutine alloc_fill_i3

   ! ---- device_fill: device fill on the offload build --------------------------------------------

   subroutine device_fill_r1(a, v)
      !! Device fill of a `create`-mapped array on the offload build (`RDB_GPU_OFFLOAD`); no-op otherwise.
      real(wp), intent(inout), contiguous :: a(:)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      real(wp), intent(in) :: v
#ifdef RDB_GPU_OFFLOAD
      call fill_flat_r(size(a), a, v)
#endif
   end subroutine device_fill_r1

   subroutine device_fill_r2(a, v)
      !! Device fill of a `create`-mapped array on the offload build (`RDB_GPU_OFFLOAD`); no-op otherwise.
      real(wp), intent(inout), contiguous :: a(:, :)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      real(wp), intent(in) :: v
#ifdef RDB_GPU_OFFLOAD
      call fill_flat_r(size(a), a, v)
#endif
   end subroutine device_fill_r2

   subroutine device_fill_r3(a, v)
      !! Device fill of a `create`-mapped array on the offload build (`RDB_GPU_OFFLOAD`); no-op otherwise.
      real(wp), intent(inout), contiguous :: a(:, :, :)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      real(wp), intent(in) :: v
#ifdef RDB_GPU_OFFLOAD
      call fill_flat_r(size(a), a, v)
#endif
   end subroutine device_fill_r3

   subroutine device_fill_r4(a, v)
      !! Device fill of a `create`-mapped array on the offload build (`RDB_GPU_OFFLOAD`); no-op otherwise.
      real(wp), intent(inout), contiguous :: a(:, :, :, :)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      real(wp), intent(in) :: v
#ifdef RDB_GPU_OFFLOAD
      call fill_flat_r(size(a), a, v)
#endif
   end subroutine device_fill_r4

   subroutine device_fill_i1(a, v)
      !! Device fill of a `create`-mapped array on the offload build (`RDB_GPU_OFFLOAD`); no-op otherwise.
      integer, intent(inout), contiguous :: a(:)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      integer, intent(in) :: v
#ifdef RDB_GPU_OFFLOAD
      call fill_flat_i(size(a), a, v)
#endif
   end subroutine device_fill_i1

   subroutine device_fill_i2(a, v)
      !! Device fill of a `create`-mapped array on the offload build (`RDB_GPU_OFFLOAD`); no-op otherwise.
      integer, intent(inout), contiguous :: a(:, :)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      integer, intent(in) :: v
#ifdef RDB_GPU_OFFLOAD
      call fill_flat_i(size(a), a, v)
#endif
   end subroutine device_fill_i2

   subroutine device_fill_i3(a, v)
      !! Device fill of a `create`-mapped array on the offload build (`RDB_GPU_OFFLOAD`); no-op otherwise.
      integer, intent(inout), contiguous :: a(:, :, :)  ! assumed-shape-ok: host shim, forwards a whole contiguous array
      integer, intent(in) :: v
#ifdef RDB_GPU_OFFLOAD
      call fill_flat_i(size(a), a, v)
#endif
   end subroutine device_fill_i3

end module rdb_lazy_fill
