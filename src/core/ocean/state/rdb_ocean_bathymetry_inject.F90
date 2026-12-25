!! Pre-create bathymetry ARRAY injection (in-memory geometry for the runtime API).
module rdb_ocean_bathymetry_inject
   !! Geometry hands bathymetry to the library as an interior-sized array. This module is
   !! NetCDF-FREE (unlike `rdb_bathymetry`), so a caller building a grid in memory need not
   !! have a NetCDF build. It holds sign normalisation/validation and ghost fill.
   !!
   !! **Sign is the most dangerous argument.** Roundabout's `%barotropic%b` is POSITIVE-DOWN;
   !! GEBCO/ETOPO/`GridFittedBottom` ship NEGATIVE-DOWN. Un-flipped, every cell reads as land
   !! (`b < LAND_DEPTH_THRESHOLD`): crash-free, entirely wrong. The guard:
   !!   1. `convention` is REQUIRED with no default; an unknown value is `OCEAN_STATUS_ERR_SETUP`.
   !!   2. After normalising, the WET FRACTION (`b > LAND_DEPTH_THRESHOLD`) must be non-zero,
   !!      else `OCEAN_STATUS_ERR_BATHYMETRY_SIGN`.
   !!   3. Not a "no negatives" test: `b < 0` is legal under wet/dry (`[ocean.wetdry]`).
   !!
   !! Ghost fill (`bathymetry_fill_ghosts_array`) is constant extrapolation from the nearest
   !! interior cell, as in `rdb_bathymetry::fill_bathymetry_ghosts_array`. Unfilled ghosts
   !! (`b=0`) let the EOS fall back to `rho_0` and fake a density jump that e-folds the basin
   !! in ~12 h. The copy is duplicated, not `use`d, to avoid the NetCDF-gated module.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use pic_strings, only: to_string
   use rdb_constants, only: wp, LAND_DEPTH_THRESHOLD
   use rdb_error_ring, only: fail
   use rdb_grid, only: hgrid_t
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP, &
                               OCEAN_STATUS_ERR_BATHYMETRY_SIGN
   implicit none
   private

   public :: bathymetry_normalise_sign
   public :: bathymetry_fill_ghosts_array
   public :: BATHY_CONVENTION_DEPTH_POSITIVE_DOWN
   public :: BATHY_CONVENTION_HEIGHT_POSITIVE_UP

   integer, parameter :: BATHY_CONVENTION_DEPTH_POSITIVE_DOWN = 1
      !! Caller's array already matches Roundabout's internal convention: a 4000 m-deep cell is
      !! `+4000`.  No sign flip.
   integer, parameter :: BATHY_CONVENTION_HEIGHT_POSITIVE_UP = 2
      !! Caller's array is a GEBCO/ETOPO/Oceananigans-style height: a 4000 m-deep cell is `-4000`.
      !! Flipped (negated) to positive-down.

contains

   subroutine bathymetry_normalise_sign(b, convention, ierr)
      !! In-place sign-normalise `b` (any shape; the caller decides what it passes) to
      !! Roundabout's positive-down depth convention, then validate on the NORMALISED array: zero
      !! wet cells (`b > LAND_DEPTH_THRESHOLD`) is rejected as `OCEAN_STATUS_ERR_BATHYMETRY_SIGN`,
      !! naming the median depth and the requested convention so the caller can see the OTHER
      !! convention was probably meant.  NOT a "no negatives" check: a majority-negative but
      !! non-empty wet fraction is accepted (legal under wet/dry).
      real(wp), intent(inout) :: b(:, :)
      integer, intent(in) :: convention
         !! One of `BATHY_CONVENTION_DEPTH_POSITIVE_DOWN` / `_HEIGHT_POSITIVE_UP`.  No default; any
         !! other value is `OCEAN_STATUS_ERR_SETUP`.
      integer, intent(out), optional :: ierr
         !! Non-zero (`OCEAN_STATUS_ERR_SETUP` on an unrecognised `convention`,
         !! `OCEAN_STATUS_ERR_BATHYMETRY_SIGN` on a zero-wet-cell array) when present; absent =>
         !! `error stop`.

      integer :: n_wet, n_total
      real(wp) :: wet_frac, median_b

      select case (convention)
      case (BATHY_CONVENTION_DEPTH_POSITIVE_DOWN)
         ! Already Roundabout's internal convention — no flip.
      case (BATHY_CONVENTION_HEIGHT_POSITIVE_UP)
         b = -b
      case default
         call fail("bathymetry_normalise_sign: unrecognised convention = "// &
                   to_string(convention)//" (must be BATHY_CONVENTION_DEPTH_POSITIVE_DOWN "// &
                   "= 1 or BATHY_CONVENTION_HEIGHT_POSITIVE_UP = 2 — this argument has no "// &
                   "default; see D6.2 in the Python API design notes)", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end select

      if (.not. all(ieee_is_finite(b))) then
         call fail("bathymetry_normalise_sign: "//to_string(count(.not. ieee_is_finite(b)))// &
                   " cell(s) are NaN or infinite; give land cells a depth of 0", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if

      n_total = size(b)
      n_wet = count(b > LAND_DEPTH_THRESHOLD)
      wet_frac = 0.0_wp
      if (n_total > 0) wet_frac = real(n_wet, wp)/real(n_total, wp)

      if (n_wet == 0) then
         median_b = bathymetry_median(b)
         call fail("bathymetry_normalise_sign: zero wet cells after sign "// &
                   "normalisation (convention = "//to_string(convention)// &
                   ", median depth = "//to_string(median_b)// &
                   " m) — every cell reads as land, which produces a clean, "// &
                   "crash-free, entirely wrong quiescent run. Check the convention "// &
                   "argument; the OTHER convention is probably intended.", &
                   ierr, OCEAN_STATUS_ERR_BATHYMETRY_SIGN)
         return
      end if

      if (present(ierr)) ierr = OCEAN_STATUS_OK
   end subroutine bathymetry_normalise_sign

   pure function bathymetry_median(b) result(med)
      !! Approximate median via a full sort: `b` is a setup-time array (once per `create()`), so
      !! O(n log n) is fine.  It makes the sign-error message name a representative depth rather
      !! than `minval`/`maxval` (which a single outlier cell would distort).
      real(wp), intent(in) :: b(:, :)
      real(wp) :: med
      real(wp), allocatable :: flat(:)
      integer :: n

      n = size(b)
      allocate (flat(n), source=reshape(b, [n]))
      call sort_real(flat)
      if (mod(n, 2) == 1) then
         med = flat((n + 1)/2)
      else
         med = 0.5_wp*(flat(n/2) + flat(n/2 + 1))
      end if
   end function bathymetry_median

   pure subroutine sort_real(a)
      !! Plain insertion sort.  `a` is at most a few hundred cells in any realistic setup-time call
      !! and only feeds a diagnostic median.
      real(wp), intent(inout) :: a(:)
      integer :: i, j
      real(wp) :: key

      do i = 2, size(a)
         key = a(i)
         j = i - 1
         do while (j >= 1)
            if (a(j) <= key) exit
            a(j + 1) = a(j)
            j = j - 1
         end do
         a(j + 1) = key
      end do
   end subroutine sort_real

   subroutine bathymetry_fill_ghosts_array(b, grid)
      !! Fill ghost-cell bathymetry by constant extrapolation from the nearest interior cell.
      !! Deliberate duplicate of `rdb_bathymetry::fill_bathymetry_ghosts_array` (see the module
      !! docstring).
      real(wp), intent(inout) :: b(:, :)
      type(hgrid_t), intent(in) :: grid

      integer :: ng, i, j, nx, ny

      ng = grid%nghost
      nx = grid%nx_phys
      ny = grid%ny_phys

      ! West and east ghost columns
      do j = 1, grid%ny_total
         do i = 1, ng
            b(i, j) = b(ng + 1, j)                  ! west
            b(ng + nx + i, j) = b(ng + nx, j)       ! east
         end do
      end do

      ! South and north ghost rows (corners already filled above)
      do j = 1, ng
         do i = 1, grid%nx_total
            b(i, j) = b(i, ng + 1)                  ! south
            b(i, ng + ny + j) = b(i, ng + ny)       ! north
         end do
      end do
   end subroutine bathymetry_fill_ghosts_array

end module rdb_ocean_bathymetry_inject
