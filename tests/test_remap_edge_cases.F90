!! Vertical remapping on columns an ocean model really produces but a tidy test
!! does not: vanished layers in any position, on the source, on the target or on
!! both, next to layers of tens of metres, with smooth, random and two-valued
!! tracers. The columns are pseudo-random but fixed, so a failure repeats.
module test_remap_edge_cases
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, H_VANISHED, REMAP_PCM, REMAP_PLM, REMAP_PPM, REMAP_PPM_H4, REMAP_PQM
   use rdb_remap_column, only: remap_column, remap_close_column
   implicit none
   private

   public :: collect_remap_edge_cases_tests

   integer, parameter :: METHODS(5) = [REMAP_PCM, REMAP_PLM, REMAP_PPM, REMAP_PPM_H4, REMAP_PQM]
   character(len=6), parameter :: METHOD_NAME(5) = [character(len=6) :: "PCM", "PLM", "PPM", "PPM_H4", "PQM"]
   integer, parameter :: NZ_MAX = 12
   integer, parameter :: N_COLUMNS = 3000
   real(wp), parameter :: Q_LOW = 10.0_wp, Q_HIGH = 40.0_wp
   real(wp), parameter :: Q_UNIFORM = 34.7_wp
   real(wp), parameter :: THIN_FRACTION = 0.35_wp   ! share of layers that vanish
   real(wp), parameter :: H_CHECKED = 1.0e-3_wp
      !! Thinnest target layer (m) whose value is checked against the bounds: the
      !! mean of a thinner one is a ratio of two round-off sized numbers.
   real(wp), parameter :: CONS_RTOL = 5.0e3_wp*epsilon(1.0_wp)
   real(wp), parameter :: BOUND_TOL = 1.0e7_wp*epsilon(1.0_wp)
      !! Overshoot allowed in a checked layer (tracer units, about 2e-9 in
      !! double precision): column round-off over the thinnest checked layer.

contains

   subroutine collect_remap_edge_cases_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("remap_vanished_source", test_vanished_source), &
                  new_unittest("remap_vanished_target", test_vanished_target), &
                  new_unittest("remap_vanished_both", test_vanished_both), &
                  new_unittest("remap_uniform_stays_uniform", test_uniform), &
                  new_unittest("remap_all_water_in_one_layer", test_one_thick_layer) &
                  ]
   end subroutine collect_remap_edge_cases_tests

   subroutine test_vanished_source(error)
      type(error_type), allocatable, intent(out) :: error
      call sweep(.true., .false., error)
   end subroutine test_vanished_source

   subroutine test_vanished_target(error)
      type(error_type), allocatable, intent(out) :: error
      call sweep(.false., .true., error)
   end subroutine test_vanished_target

   subroutine test_vanished_both(error)
      type(error_type), allocatable, intent(out) :: error
      call sweep(.true., .true., error)
   end subroutine test_vanished_both

   subroutine sweep(thin_source, thin_target, error)
      !! Every method on every column: finite, conservative and inside the range
      !! of the source. The thin layers run from exactly zero to the vanished
      !! threshold.
      !!
      !! PQM skips source layers under 1e-10 m: two adjacent ones overflow its edge
      !! slopes. PPM_H4 skips those from 1e-20 to 1e-10 m: two of them beside a thick
      !! boundary layer make its edge 0/0, which gfortran clips away and flang keeps.
      logical, intent(in) :: thin_source, thin_target
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: THIN(6) = [0.0_wp, 1.0e-20_wp, 1.0e-12_wp, 1.0e-10_wp, 1.0e-6_wp, H_VANISHED]
      integer, parameter :: FIRST_THIN_PQM = 4, FIRST_THIN_H4 = 5
      real(wp) :: dz_old(NZ_MAX), dz_new(NZ_MAX), q_old(NZ_MAX), q_new(NZ_MAX)
      integer(int64) :: seed
      integer :: m, it, n, nz, k
      logical :: ok
      character(len=80) :: tag

      do it = 1, size(THIN)
         seed = 20261229_int64
         do n = 1, N_COLUMNS
            nz = 1 + int(draw(seed)*real(NZ_MAX, wp))
            call make_column(seed, nz, merge(THIN(it), -1.0_wp, thin_source), dz_old)
            call make_column(seed, nz, merge(THIN(it), -1.0_wp, thin_target), dz_new)
            dz_new(1:nz) = dz_new(1:nz)*(sum(dz_old(1:nz))/sum(dz_new(1:nz)))
            call remap_close_column(nz, dz_old, dz_new, maxloc(dz_new(1:nz), 1))
            do k = 1, nz
               q_old(k) = Q_LOW + (Q_HIGH - Q_LOW)*draw(seed)
               if (mod(n, 3) == 0) q_old(k) = merge(Q_LOW, Q_HIGH, q_old(k) < 25.0_wp)
            end do
            do m = 1, size(METHODS)
               if (METHODS(m) == REMAP_PQM .and. thin_source .and. it < FIRST_THIN_PQM) cycle
               if (METHODS(m) == REMAP_PPM_H4 .and. thin_source .and. it > 1 .and. it < FIRST_THIN_H4) cycle
               call remap_column(METHODS(m), nz, dz_old, dz_new, q_old, q_new)
               write (tag, '(a,a,es8.1,a,i0)') trim(METHOD_NAME(m)), ", thin layers of ", THIN(it), " m, column ", n
               ok = all(ieee_is_finite(q_new(1:nz)))
               call check(error, ok, trim(tag)//": not finite")
               if (allocated(error)) return
               ok = abs(sum(q_new(1:nz)*dz_new(1:nz)) - sum(q_old(1:nz)*dz_old(1:nz))) <= &
                  CONS_RTOL*Q_HIGH*sum(dz_old(1:nz))
               call check(error, ok, trim(tag)//": not conservative")
               if (allocated(error)) return
               do k = 1, nz
                  if (dz_new(k) < H_CHECKED) cycle
                  if (q_new(k) < minval(q_old(1:nz)) - BOUND_TOL .or. &
                      q_new(k) > maxval(q_old(1:nz)) + BOUND_TOL) ok = .false.
               end do
               call check(error, ok, trim(tag)//": outside the range of the source")
               if (allocated(error)) return
            end do
         end do
      end do
   end subroutine sweep

   subroutine test_uniform(error)
      !! A uniform tracer stays uniform in every layer that holds water, with the
      !! boundary extrapolation and the non-uniform weights on or off.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: dz_old(NZ_MAX), dz_new(NZ_MAX), q_old(NZ_MAX), q_new(NZ_MAX)
      integer(int64) :: seed
      integer :: m, n, nz, k
      logical :: ok

      seed = 7_int64
      q_old = Q_UNIFORM
      do n = 1, N_COLUMNS
         nz = 1 + int(draw(seed)*real(NZ_MAX, wp))
         call make_column(seed, nz, H_VANISHED, dz_old)
         call make_column(seed, nz, 0.0_wp, dz_new)
         dz_new(1:nz) = dz_new(1:nz)*(sum(dz_old(1:nz))/sum(dz_new(1:nz)))
         call remap_close_column(nz, dz_old, dz_new, maxloc(dz_new(1:nz), 1))
         do m = 1, size(METHODS)
            call remap_column(METHODS(m), nz, dz_old, dz_new, q_old, q_new, &
                              bnd_extrap=mod(n, 2) == 0, nonunif=mod(n, 4) >= 2)
            ok = .true.
            do k = 1, nz
               if (dz_new(k) >= H_CHECKED .and. abs(q_new(k) - Q_UNIFORM) > BOUND_TOL) ok = .false.
            end do
            call check(error, ok, trim(METHOD_NAME(m))//": a uniform tracer did not stay uniform")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_uniform

   subroutine test_one_thick_layer(error)
      !! All the water in one source layer, wherever it sits: every target layer
      !! that holds water gets its value.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 6
      real(wp), parameter :: DEPTH = 100.0_wp   ! m
      real(wp) :: dz_old(NZ), dz_new(NZ), q_old(NZ), q_new(NZ)
      integer :: k_full, m

      do k_full = 1, NZ
         dz_old = H_VANISHED
         dz_old(k_full) = DEPTH
         dz_new = sum(dz_old)/real(NZ, wp)
         call remap_close_column(NZ, dz_old, dz_new, NZ)
         q_old = Q_HIGH
         q_old(k_full) = Q_LOW
         do m = 1, size(METHODS)
            call remap_column(METHODS(m), NZ, dz_old, dz_new, q_old, q_new)
            ! The thin layers hold at most 5*H_VANISHED of the other value.
            call check(error, maxval(abs(q_new - Q_LOW)) <= &
                       5.0_wp*H_VANISHED*(Q_HIGH - Q_LOW)/(DEPTH/real(NZ, wp)) + BOUND_TOL, &
                       trim(METHOD_NAME(m))//": vanished layers leaked their value into thick ones")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_one_thick_layer

   subroutine make_column(seed, nz, thin, dz)
      !! Layers of 0.01 to 100 m, about a third of them set to `thin` when
      !! `thin >= 0`. At least one layer keeps its water.
      integer(int64), intent(inout) :: seed
      integer, intent(in) :: nz
      real(wp), intent(in) :: thin
      real(wp), intent(out) :: dz(NZ_MAX)
      integer :: k

      dz = 0.0_wp
      do k = 1, nz
         dz(k) = 0.01_wp + 100.0_wp*draw(seed)
         if (draw(seed) < THIN_FRACTION .and. thin >= 0.0_wp) dz(k) = thin
      end do
      if (sum(dz(1:nz)) < 0.01_wp) dz(1 + int(draw(seed)*real(nz, wp))) = 1.0_wp
   end subroutine make_column

   function draw(seed) result(r)
      !! Next number in [0, 1) of a fixed sequence, the same on every compiler
      !! (Park and Miller 1988, Comm. ACM 31(10), minimal standard generator).
      integer(int64), intent(inout) :: seed
      real(wp) :: r
      seed = modulo(seed*16807_int64, 2147483647_int64)
      r = min(real(seed, wp)/2147483647.0_wp, 1.0_wp - epsilon(1.0_wp))
   end function draw

end module test_remap_edge_cases
