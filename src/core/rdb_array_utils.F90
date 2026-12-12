!! Parallel array fill helpers for stdpar (GPU/multicore).
module rdb_array_utils
   !! `fill_gpu(arr, val)` replaces `allocate(arr, source=val)` (serial host
   !! zero-fill) with a `do concurrent` kernel. Generic over rank 1D/2D/3D;
   !! uses `lbound`/`ubound` so any lower bound works (e.g. `z_ref(0:nz,...)`).
   !! `ws_default_nwork(ncol)` is the worker count of a warp-blocked column
   !! workspace (`rdb_constants :: WS_LANES`).
#ifdef LFORTRAN_PASSING
   use rdb_constants, only: wp
#else
   use rdb_constants, only: wp, WS_LANES
#endif
   implicit none

#ifdef LFORTRAN_PASSING
   integer, parameter :: WS_LANES = 1
      !! LFortran 0.64 workaround (an imported parameter used as an explicit-shape
      !! dummy bound inside a PURE call becomes an impure getter): `rdb_constants :: WS_LANES` on a CPU build.
#endif
   private

   public :: fill_gpu
   public :: ws_default_nwork, ws_balanced_nwork

   interface fill_gpu
      module procedure fill_gpu_1d
      module procedure fill_gpu_2d
      module procedure fill_gpu_3d
   end interface fill_gpu

contains

   pure function ws_default_nwork(ncol) result(nwork)
      !! Worker count of a warp-blocked column workspace for `ncol` columns:
      !! every column its own worker up to a cap, rounded up to whole
      !! `WS_LANES` blocks.  GPU cap 32768: the column kernels hold hundreds
      !! of registers, so a V100 keeps only ~20 000 threads resident and more
      !! workers buy no parallelism, only workspace memory.  CPU cap 1024: a
      !! few columns per core keeps the load balanced and the workspace in
      !! cache.  The workspace is `ws(WS_LANES, nz+1, nslot, nwork/WS_LANES + 1)`
      !! (one spare block, so a lane of the last block is a conforming
      !! explicit-shape actual argument).
      integer, intent(in) :: ncol
      integer :: nwork
      integer, parameter :: NWORK_CAP = merge(32768, 1024, WS_LANES > 1)

      nwork = min(max(ncol, 1), NWORK_CAP)
      nwork = ((nwork + WS_LANES - 1)/WS_LANES)*WS_LANES
   end function ws_default_nwork

   pure function ws_balanced_nwork(ncol, cap) result(nwork)
      !! Worker count that splits `ncol` columns EVENLY over at most `cap`
      !! workers: `k = ceil(ncol/cap)` columns each, `nwork = ceil(ncol/k)`,
      !! rounded up to whole `WS_LANES` blocks.  Every worker then walks `k` or
      !! `k - 1` columns, and a cap of several resident waves keeps the last wave
      !! of the launch from running mostly idle.  Measured on the face-velocity
      !! remap (V100, 254 registers, so 20 480 resident threads; 119 808 columns):
      !! `ws_default_nwork`'s 32 768 workers are 1.6 waves at 3-4 columns each
      !! and ran 23 % slower than any whole-wave count (20 480 .. 163 840).
      !! The cap is first rounded DOWN to whole blocks (at least one), so the
      !! result never exceeds `max(cap, WS_LANES)` (every cap in the tree is a
      !! whole number of blocks already).
      integer, intent(in) :: ncol
      integer, intent(in) :: cap
      integer :: nwork
      integer :: n, k, capw

      n = max(ncol, 1)
      capw = max(WS_LANES, (max(cap, 1)/WS_LANES)*WS_LANES)
      k = (n + capw - 1)/capw
      nwork = (n + k - 1)/k
      nwork = ((nwork + WS_LANES - 1)/WS_LANES)*WS_LANES
   end function ws_balanced_nwork

   pure subroutine fill_gpu_1d(arr, val)
      ! assumed-shape-ok: generic fill utility; must accept any rank-1 slice
      real(wp), intent(inout) :: arr(:)
      real(wp), intent(in)    :: val
      integer :: i, lo, hi
      lo = lbound(arr, 1)
      hi = ubound(arr, 1)
      do concurrent(i=lo:hi)
         arr(i) = val
      end do
   end subroutine fill_gpu_1d

   pure subroutine fill_gpu_2d(arr, val)
      ! assumed-shape-ok: generic fill utility; must accept any rank-2 slice
      real(wp), intent(inout) :: arr(:, :)
      real(wp), intent(in)    :: val
      integer :: i, j, lo1, hi1, lo2, hi2
      lo1 = lbound(arr, 1)
      hi1 = ubound(arr, 1)
      lo2 = lbound(arr, 2)
      hi2 = ubound(arr, 2)
      do concurrent(j=lo2:hi2, i=lo1:hi1)
         arr(i, j) = val
      end do
   end subroutine fill_gpu_2d

   pure subroutine fill_gpu_3d(arr, val)
      ! assumed-shape-ok: generic fill utility; must accept any rank-3 slice
      real(wp), intent(inout) :: arr(:, :, :)
      real(wp), intent(in)    :: val
      integer :: i, j, k, lo1, hi1, lo2, hi2, lo3, hi3
      lo1 = lbound(arr, 1)
      hi1 = ubound(arr, 1)
      lo2 = lbound(arr, 2)
      hi2 = ubound(arr, 2)
      lo3 = lbound(arr, 3)
      hi3 = ubound(arr, 3)
      do concurrent(k=lo3:hi3, j=lo2:hi2, i=lo1:hi1)
         arr(i, j, k) = val
      end do
   end subroutine fill_gpu_3d

end module rdb_array_utils
