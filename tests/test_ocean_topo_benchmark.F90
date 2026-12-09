!! Analytical tests for `set_bathymetry_benchmark` (`[ocean.topo]
!! topo_config = "benchmark"`).  The documented formula is re-implemented
!! independently (`ref_depth`) and compared on the whole array, plus
!! structural invariants: ghost fill, x-mirror symmetry, the depth range,
!! the land/ocean mix and the shoaling toward the edge rows.
module test_ocean_topo_benchmark
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, LAND_DEPTH_THRESHOLD
   use rdb_grid, only: hgrid_t
   use rdb_ocean_state, only: set_bathymetry_benchmark
   implicit none
   private

   public :: collect_ocean_topo_benchmark_tests

   integer, parameter :: NGHOST = 3
   integer, parameter :: NX = 24, NY = 20
   real(wp), parameter :: PI = 4.0_wp*atan(1.0_wp)
   real(wp), parameter :: MAX_DEPTH = 5500.0_wp

contains

   subroutine collect_ocean_topo_benchmark_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("benchmark_bathy_fills_ghosts", test_ghost_fill), &
                  new_unittest("benchmark_bathy_matches_formula", test_formula), &
                  new_unittest("benchmark_bathy_structure", test_structure) &
                  ]
   end subroutine collect_ocean_topo_benchmark_tests

   pure function ref_depth(x, y) result(d)
      real(wp), intent(in) :: x, y
      real(wp) :: d
      d = -2.0_wp*MAX_DEPTH*(y*(1.0_wp + 0.6_wp*cos(4.0_wp*PI*x)) &
                             + 0.75_wp*exp(-6.0_wp*y) + 0.05_wp*cos(10.0_wp*PI*x) - 0.7_wp)
      d = min(d, MAX_DEPTH)
      if (d < LAND_DEPTH_THRESHOLD) d = 0.0_wp
   end function ref_depth

   subroutine fill(grid, b)
      type(hgrid_t), intent(out) :: grid
      real(wp), allocatable, intent(out) :: b(:, :)
      call grid%init(NX, NY, NGHOST, 1.0_wp, 1.0_wp)
      allocate (b(grid%nx_total, grid%ny_total), source=-999.0_wp)
      call set_bathymetry_benchmark(b, grid, MAX_DEPTH)
   end subroutine fill

   subroutine test_ghost_fill(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      real(wp), allocatable :: b(:, :)
      call fill(grid, b)
      call check(error, all(b > -990.0_wp), "benchmark bathy: a cell kept the sentinel")
      if (allocated(error)) return
      call check(error, minval(b) >= 0.0_wp .and. maxval(b) <= MAX_DEPTH, &
                 "benchmark bathy: depth outside [0, max_depth]")
   end subroutine test_ghost_fill

   subroutine test_formula(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      real(wp), allocatable :: b(:, :)
      real(wp) :: err
      integer :: i, j
      call fill(grid, b)
      err = 0.0_wp
      do j = 1, grid%ny_total
         do i = 1, grid%nx_total
            err = max(err, abs(b(i, j) - ref_depth((real(i - NGHOST, wp) - 0.5_wp)/NX, &
                                                   (real(j - NGHOST, wp) - 0.5_wp)/NY)))
         end do
      end do
      call check(error, err < 1.0e-8_wp, "benchmark bathy: differs from the reference formula")
   end subroutine test_formula

   subroutine test_structure(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      real(wp), allocatable :: b(:, :)
      integer :: i, j
      call fill(grid, b)
      ! x -> 1-x mirror symmetry (every x-dependence is an even cosine of 2*pi*k*x).
      do j = 1, grid%ny_total
         do i = NGHOST + 1, NGHOST + NX
            call check(error, abs(b(i, j) - b(2*NGHOST + NX + 1 - i, j)) < 1.0e-8_wp, &
                       "benchmark bathy: not mirror-symmetric in x")
            if (allocated(error)) return
         end do
      end do
      ! The deepest cell is within 10 % of max_depth (never above it); the
      ! basin has both land and ocean, and shoals toward both the south and
      ! north edges relative to mid-basin.
      call check(error, maxval(b) > 0.9_wp*MAX_DEPTH .and. maxval(b) <= MAX_DEPTH, &
                 "benchmark bathy: deepest cell not near max_depth")
      if (allocated(error)) return
      call check(error, any(b(NGHOST + 1:NGHOST + NX, NGHOST + 1:NGHOST + NY) == 0.0_wp) .and. &
                 any(b(NGHOST + 1:NGHOST + NX, NGHOST + 1:NGHOST + NY) > LAND_DEPTH_THRESHOLD), &
                 "benchmark bathy: expected both land and ocean cells")
      if (allocated(error)) return
      call check(error, sum(b(NGHOST + 1:NGHOST + NX, NGHOST + NY/2)) > &
                 sum(b(NGHOST + 1:NGHOST + NX, NGHOST + 1)) .and. &
                 sum(b(NGHOST + 1:NGHOST + NX, NGHOST + NY/2)) > &
                 sum(b(NGHOST + 1:NGHOST + NX, NGHOST + NY)), &
                 "benchmark bathy: mid-basin is not deeper than the edge rows")
   end subroutine test_structure

end module test_ocean_topo_benchmark
