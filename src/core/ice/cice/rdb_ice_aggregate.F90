!! Cell aggregates of the CICE-port ice state (roundabout-original).
module rdb_ice_aggregate
   !! In-place aggregate of the per-category state into the per-cell totals `aice`, `vice`,
   !! `vsno` and open water `aice0` (the state update of the ice step).
   !!
   !! GPU shape: ONE `do concurrent` over cells with the category loop INSIDE the cell, reading
   !! the SoA arrays `aicen(nx,ny,ncat)` in place. Each work item owns one cell and sums in the
   !! fixed order `n = 1..ncat`, so the result is reproducible; nothing is gathered or allocated.
   !!
   !! The range `is:ie, js:je` is the caller's: the owned cells, or the whole ghosted array (a
   !! ghost cell then gets the aggregate of its own ghost state, right once the state halo has
   !! been refreshed).
   !!
   !! Non-finite input: a cell whose `aice + vice + vsno` is not finite gets non-finite outputs
   !! (no `max`/`min` clamp may launder it: `aice0` takes `aice` itself) and `ICE_ERR_NONFINITE`
   !! ORed into `ice_err(i,j)`.
   use, intrinsic :: iso_fortran_env, only: int32
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_constants, only: wp
   use rdb_ice_errors, only: ICE_ERR_NONFINITE
   implicit none
   private

   public :: ice_aggregate_state_impl

contains

   subroutine ice_aggregate_state_impl(nx, ny, ncat, is, ie, js, je, aicen, vicen, vsnon, &
                                       aice, vice, vsno, aice0, ice_err)
      !! `aice = sum_n aicen`, `vice = sum_n vicen`, `vsno = sum_n vsnon`,
      !! `aice0 = max(1 - aice, 0)` over the cells `is:ie, js:je`.  All arrays
      !! must be device-present on an offload build.
      integer, intent(in) :: nx, ny, ncat, is, ie, js, je
      real(wp), intent(in) :: aicen(nx, ny, ncat), vicen(nx, ny, ncat), vsnon(nx, ny, ncat)
      real(wp), intent(inout) :: aice(nx, ny), vice(nx, ny), vsno(nx, ny), aice0(nx, ny)
      integer(int32), intent(inout) :: ice_err(nx, ny)

      integer :: i, j, n
      real(wp) :: a, v, s

      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(j=js:je, i=is:ie) local(n, a, v, s)
         a = 0.0_wp
         v = 0.0_wp
         s = 0.0_wp
         do n = 1, ncat
            a = a + aicen(i, j, n)
            v = v + vicen(i, j, n)
            s = s + vsnon(i, j, n)
         end do
         aice(i, j) = a
         vice(i, j) = v
         vsno(i, j) = s
         if (ieee_is_finite(a + v + s)) then
            aice0(i, j) = max(1.0_wp - a, 0.0_wp)
         else
            aice0(i, j) = a + v + s   ! non-finite stays non-finite
            ice_err(i, j) = ior(ice_err(i, j), ICE_ERR_NONFINITE)
         end if
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine ice_aggregate_state_impl

end module rdb_ice_aggregate
