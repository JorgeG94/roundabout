!! Unit tests for `rdb_ocean_ghost_poison` (`[ocean.mpi] poison_ghosts`).
!!
!! `ocean_poison_ghost_bands` sentinel-NaNs the exchange-covered ghost bands
!! of every prognostic field. This suite drives it directly on a one-tile
!! state (6x5 owned cells, nghost 2, 3 layers) for three flag patterns:
!! all-false (single-rank all-wall: a no-op, bands keep their finite fill),
!! west-only (exactly the west bands go NaN, per field type) and all-true
!! (doubly-periodic: every band goes NaN).
!!
!! Each field type has its own band limits, asserted index by index:
!!
!!   * centre fields (h_layer, tracer c, bt_eta): ghost bands i = 1..ng and
!!     i = ng+nxl+1..nx_total, j likewise;
!!   * x-face fields (u_face_x_layer, bt_ubt, tau_x): the two SEAM faces
!!     i = ng+1 and i = ng+nxl+1 are NEVER poisoned and east ghost faces
!!     start at ng+nxl+2; the y-bands are centre-type;
!!   * y-face fields (v_face_y_layer, bt_vbt, tau_y): the seam faces
!!     j = ng+1 and j = ng+nyl+1 are never poisoned and north ghost faces
!!     start at ng+nyl+2; the x-bands are centre-type.
!!
!! The state is device-mapped as production maps it (`enter_data`, no bare
!! derived copyin for bt_work/ss). The band fills are plain `do concurrent`,
!! so a GPU build writes the device copies, and the assertions read them
!! back through `acc update self`, the round trip the sentinel design uses.
module test_ocean_ghost_poison
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_barotropic_workstate, only: barotropic_workstate_t
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   use rdb_ocean_ghost_poison, only: ocean_poison_ghost_bands
   implicit none
   private

   public :: collect_ocean_ghost_poison_tests

   integer, parameter :: NXL = 6, NYL = 5, NGH = 2, NZ = 3
      !! Owned cells 6x5, ghost width 2, three layers: nx_total 10, ny_total 9,
      !! so the face arrays are (11, 9, .) and (10, 10, .).

   integer, parameter :: N_FIELD = 9
      !! One mismatch counter per poisoned field.

   character(len=12), parameter :: CASE_NAME(3) = [character(len=12) :: &
                                                   "all-false", "west-only", "all-true"]
      !! The three flag patterns: a single-rank all-wall run (no-op), a west
      !! MPI seam with the other three edges physical (asymmetric), and a
      !! doubly-periodic box (every band poisoned).

   character(len=15), parameter :: FIELD_NAME(N_FIELD) = [character(len=15) :: &
                                                          "h_layer", "u_face_x_layer", "v_face_y_layer", "tracers c", &
                                                          "bt_eta", "bt_ubt", "bt_vbt", "tau_x", "tau_y"]

contains

   subroutine collect_ocean_ghost_poison_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("bands", test_poison_bands) &
                  ]
   end subroutine collect_ocean_ghost_poison_tests

   ! ---------------------------------------------------------------------------
   ! Expected-poison masks, one per field type (see the module docstring).
   ! ---------------------------------------------------------------------------

   pure function centre_poisoned(i, j, pw, pe, ps, pn) result(r)
      integer, intent(in) :: i, j
      logical, intent(in) :: pw, pe, ps, pn
      logical :: r
      r = .false.
      if (pw) r = r .or. i <= NGH
      if (pe) r = r .or. i >= NGH + NXL + 1
      if (ps) r = r .or. j <= NGH
      if (pn) r = r .or. j >= NGH + NYL + 1
   end function centre_poisoned

   pure function face_x_poisoned(i, j, pw, pe, ps, pn) result(r)
      !! Seam faces i = NGH+1 and i = NGH+NXL+1 are never poisoned.
      integer, intent(in) :: i, j
      logical, intent(in) :: pw, pe, ps, pn
      logical :: r
      r = .false.
      if (pw) r = r .or. i <= NGH
      if (pe) r = r .or. i >= NGH + NXL + 2
      if (ps) r = r .or. j <= NGH
      if (pn) r = r .or. j >= NGH + NYL + 1
   end function face_x_poisoned

   pure function face_y_poisoned(i, j, pw, pe, ps, pn) result(r)
      !! Seam faces j = NGH+1 and j = NGH+NYL+1 are never poisoned.
      integer, intent(in) :: i, j
      logical, intent(in) :: pw, pe, ps, pn
      logical :: r
      r = .false.
      if (pw) r = r .or. i <= NGH
      if (pe) r = r .or. i >= NGH + NXL + 1
      if (ps) r = r .or. j <= NGH
      if (pn) r = r .or. j >= NGH + NYL + 2
   end function face_y_poisoned

   ! ---------------------------------------------------------------------------
   ! Finite refill + poison round trip.
   ! ---------------------------------------------------------------------------

   subroutine fill_all(ms, bt_work, ss)
      !! Non-zero finite values everywhere, so "not poisoned" is
      !! distinguishable from "was zero all along".
      type(multilayer_state_t), intent(inout) :: ms
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(ocean_surface_stress_t), intent(inout) :: ss
      integer :: i, j, k, it, nxt, nyt

      nxt = NXL + 2*NGH
      nyt = NYL + 2*NGH
      do k = 1, NZ
         do j = 1, nyt
            do i = 1, nxt
               ms%h_layer(i, j, k) = 10.0_wp + i + j + k
            end do
            do i = 1, nxt + 1
               ms%u_face_x_layer(i, j, k) = 1.0_wp + i + j + k
            end do
         end do
         do j = 1, nyt + 1
            do i = 1, nxt
               ms%v_face_y_layer(i, j, k) = 2.0_wp + i + j + k
            end do
         end do
         do it = 1, size(ms%tracers)
            do j = 1, nyt
               do i = 1, nxt
                  ms%tracers(it)%c(i, j, k) = 20.0_wp + it + i + j + k
               end do
            end do
         end do
      end do
      do j = 1, nyt
         do i = 1, nxt
            bt_work%bt_eta(i, j) = 40.0_wp + i + j
         end do
         do i = 1, nxt + 1
            bt_work%bt_ubt(i, j) = 41.0_wp + i + j
            ss%tau_x(i, j) = 50.0_wp + i + j
         end do
      end do
      do j = 1, nyt + 1
         do i = 1, nxt
            bt_work%bt_vbt(i, j) = 42.0_wp + i + j
            ss%tau_y(i, j) = 51.0_wp + i + j
         end do
      end do
   end subroutine fill_all

   subroutine refill_poison_sync(grid, ms, bt_work, ss, pw, pe, ps, pn)
      !! Refill the host copies, push them to the device, run the poison, and
      !! pull the poisoned copies back: on a GPU build the `do concurrent`
      !! band fills write the device copies, so without the `update self` the
      !! host-side assertions would read the pre-poison refill.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(ocean_surface_stress_t), intent(inout) :: ss
      logical, intent(in) :: pw, pe, ps, pn
      integer :: it

      call fill_all(ms, bt_work, ss)
      !$omp target update to(ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer, &
      !$omp&             bt_work%bt_eta, bt_work%bt_ubt, bt_work%bt_vbt, &
      !$omp&             ss%tau_x, ss%tau_y)
      do it = 1, size(ms%tracers)
         !$omp target update to(ms%tracers(it)%c)
      end do
      call ocean_poison_ghost_bands(grid, ms, bt_work, ss, pw, pe, ps, pn)
      !$omp target update from(ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer, &
      !$omp&             bt_work%bt_eta, bt_work%bt_ubt, bt_work%bt_vbt, &
      !$omp&             ss%tau_x, ss%tau_y)
      do it = 1, size(ms%tracers)
         !$omp target update from(ms%tracers(it)%c)
      end do
   end subroutine refill_poison_sync

   subroutine count_case_mismatches(ms, bt_work, ss, pw, pe, ps, pn, bad)
      !! Count, per field, the indices whose NaN-ness disagrees with the
      !! expected band mask.  All-zero counts = the poison hit exactly the
      !! exchange-covered bands for this flag pattern: every band it should
      !! touch is NaN, and every seam face / wall ghost / owned cell kept its
      !! finite refill value.
      type(multilayer_state_t), intent(in) :: ms
      type(barotropic_workstate_t), intent(in) :: bt_work
      type(ocean_surface_stress_t), intent(in) :: ss
      logical, intent(in) :: pw, pe, ps, pn
      integer, intent(out) :: bad(N_FIELD)
      integer :: i, j, k, it, nxt, nyt

      nxt = NXL + 2*NGH
      nyt = NYL + 2*NGH
      bad = 0

      do k = 1, NZ
         do j = 1, nyt
            do i = 1, nxt
               if (ieee_is_nan(ms%h_layer(i, j, k)) .neqv. &
                   centre_poisoned(i, j, pw, pe, ps, pn)) bad(1) = bad(1) + 1
            end do
            do i = 1, nxt + 1
               if (ieee_is_nan(ms%u_face_x_layer(i, j, k)) .neqv. &
                   face_x_poisoned(i, j, pw, pe, ps, pn)) bad(2) = bad(2) + 1
            end do
         end do
         do j = 1, nyt + 1
            do i = 1, nxt
               if (ieee_is_nan(ms%v_face_y_layer(i, j, k)) .neqv. &
                   face_y_poisoned(i, j, pw, pe, ps, pn)) bad(3) = bad(3) + 1
            end do
         end do
         do it = 1, size(ms%tracers)
            do j = 1, nyt
               do i = 1, nxt
                  if (ieee_is_nan(ms%tracers(it)%c(i, j, k)) .neqv. &
                      centre_poisoned(i, j, pw, pe, ps, pn)) bad(4) = bad(4) + 1
               end do
            end do
         end do
      end do

      do j = 1, nyt
         do i = 1, nxt
            if (ieee_is_nan(bt_work%bt_eta(i, j)) .neqv. &
                centre_poisoned(i, j, pw, pe, ps, pn)) bad(5) = bad(5) + 1
         end do
         do i = 1, nxt + 1
            if (ieee_is_nan(bt_work%bt_ubt(i, j)) .neqv. &
                face_x_poisoned(i, j, pw, pe, ps, pn)) bad(6) = bad(6) + 1
            if (ieee_is_nan(ss%tau_x(i, j)) .neqv. &
                face_x_poisoned(i, j, pw, pe, ps, pn)) bad(8) = bad(8) + 1
         end do
      end do
      do j = 1, nyt + 1
         do i = 1, nxt
            if (ieee_is_nan(bt_work%bt_vbt(i, j)) .neqv. &
                face_y_poisoned(i, j, pw, pe, ps, pn)) bad(7) = bad(7) + 1
            if (ieee_is_nan(ss%tau_y(i, j)) .neqv. &
                face_y_poisoned(i, j, pw, pe, ps, pn)) bad(9) = bad(9) + 1
         end do
      end do
   end subroutine count_case_mismatches

   subroutine test_poison_bands(error)
      !! Drive `ocean_poison_ghost_bands` through a live one-tile state for
      !! the three flag patterns, device-mapped exactly the way production
      !! maps it (`ms` via the exemplar's descriptor copyin + `enter_data`;
      !! `bt_work`/`ss` via their TBPs only -- a bare descriptor copyin is
      !! forbidden for them).  Mismatch counts are collected for every case
      !! FIRST, the state torn down, and only then asserted: a failure in an
      !! early case must not leak device mappings into later suites.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(barotropic_workstate_t) :: bt_work
      type(ocean_surface_stress_t) :: ss
      integer :: bad(N_FIELD, 3)
      integer :: f, cse

      call grid%init(NXL, NYL, NGH, 1.0_wp, 1.0_wp)
      ms%nz_ml = NZ
      call ms%init(grid)
      call bt_work%init(grid)
      call ss%init(grid)
      call fill_all(ms, bt_work, ss)
      !$omp target enter data map(to: ms)
      call ms%enter_data()
      call bt_work%enter_data()
      call ss%enter_data()

      ! all-false: single-rank all-wall run -- a no-op, every band stays
      ! finite (the band-selection rule exists precisely so wall ghosts are
      ! never poisoned).
      call refill_poison_sync(grid, ms, bt_work, ss, &
                              .false., .false., .false., .false.)
      call count_case_mismatches(ms, bt_work, ss, &
                                 .false., .false., .false., .false., bad(:, 1))

      ! west-only: a west MPI seam with east/south/north physical walls.
      call refill_poison_sync(grid, ms, bt_work, ss, &
                              .true., .false., .false., .false.)
      call count_case_mismatches(ms, bt_work, ss, &
                                 .true., .false., .false., .false., bad(:, 2))

      ! all-true: a doubly-periodic box -- every exchange-covered band.
      call refill_poison_sync(grid, ms, bt_work, ss, &
                              .true., .true., .true., .true.)
      call count_case_mismatches(ms, bt_work, ss, &
                                 .true., .true., .true., .true., bad(:, 3))

      call ss%exit_data()
      call bt_work%exit_data()
      call ms%exit_data()
      !$omp target exit data map(delete: ms)
      call ss%destroy()
      call bt_work%destroy()
      call ms%destroy()

      do cse = 1, 3
         do f = 1, N_FIELD
            call check(error, bad(f, cse), 0, &
                       trim(CASE_NAME(cse))//" / "//trim(FIELD_NAME(f))// &
                       ": poisoned-band mask mismatch count")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_poison_bands

end module test_ocean_ghost_poison
