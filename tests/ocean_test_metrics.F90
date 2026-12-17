!! Shared test helper: build a uniform-Cartesian `ocean_metrics_t` from a
!! grid and map it to the device.  Used by the ocean unit tests that call
!! kernels which now take the metrics slot (PGF, dyn steps).  On uniform
!! Cartesian every metric equals the legacy scalar bitwise, so this keeps
!! the analytical tests unchanged.
!!
!! `make_anisotropic_metrics` fills a PURELY-j-varying dx so that the
!! ratio bundle is non-trivial in the x-direction: dxT(i,j) grows with j,
!! dy is uniform.  Designed as a regression sentinel for the corner
!! shear-strain ratio-bundle fix (Finding 1) — the old
!! `(v_diff)*idxCu + (u_diff)*idyCv` form produces a DIFFERENT D_S when
!! dx varies with j because it ignores the per-face metric asymmetry.
module ocean_test_metrics
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ocean_metrics, only: ocean_metrics_t, metrics_fill_cartesian, &
                                metrics_fill_spherical, metrics_fill_tripolar, &
                                metrics_finalize, metrics_apply_land_mask, &
                                metrics_closed_faces_alloc, &
                                adcroft_recip
   implicit none
   private

   public :: make_cartesian_metrics
   public :: make_spherical_metrics
   public :: make_tripolar_metrics
   public :: make_anisotropic_metrics
   public :: destroy_cartesian_metrics

contains

   subroutine make_cartesian_metrics(metrics, grid, wet_mask, nz_closed, solid_walls)
      !! Init, cartesian fill, finalize, optional masks, then device-map a metrics slot. Optional
      !! edits run before the map, the only correct order under `-gpu=...,mem:separate`.
      !! `wet_mask` (T-cell wet=1 / land=0, `(nx_total, ny_total)`) is applied by
      !! `metrics_apply_land_mask` before the map; masking afterwards leaves the device with
      !! all-wet metrics, so kernels cross the coast on the GPU while host-side checks pass.
      !! `nz_closed` grows `open_u`/`open_v` to full size before the map; do not call
      !! `metrics_closed_faces_alloc` afterwards (it leaves stale device entries).
      !! `solid_walls` (default `.false.`): production solid-wall convention on all four edges.
      type(ocean_metrics_t), intent(inout) :: metrics
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in), optional :: wet_mask(:, :)
         !! T-cell wet/land mask.  Absent ⇒ the masker is not called at
         !! all and the slot keeps its unmasked fill (`init` sources
         !! `wet_*` to 1), which is what every pre-existing caller gets.
      integer, intent(in), optional :: nz_closed
      logical, intent(in), optional :: solid_walls
      logical :: walls
      real(wp), allocatable :: all_wet(:, :)
      walls = .false.
      if (present(solid_walls)) walls = solid_walls
      call metrics%init(grid)
      if (present(nz_closed)) call metrics_closed_faces_alloc(metrics, grid, nz_closed)
      call metrics_fill_cartesian(metrics, grid, grid%dx, grid%dy)
      call metrics_finalize(metrics)
      if (walls) then
         if (present(wet_mask)) then
            call metrics_apply_land_mask(metrics, wet_mask, grid, &
                                         periodic_x=.false., periodic_y=.false., &
                                         north_fold=.false., mask_wall_velocity=.true.)
         else
            allocate (all_wet(grid%nx_total, grid%ny_total), source=1.0_wp)
            call metrics_apply_land_mask(metrics, all_wet, grid, &
                                         periodic_x=.false., periodic_y=.false., &
                                         north_fold=.false., mask_wall_velocity=.true.)
            deallocate (all_wet)
         end if
      else if (present(wet_mask)) then
         call metrics_apply_land_mask(metrics, wet_mask, grid, &
                                      periodic_x=.false., periodic_y=.false., &
                                      north_fold=.false.)
      end if
      !$omp target enter data map(to: metrics)
      call metrics%enter_data()
   end subroutine make_cartesian_metrics

   subroutine make_spherical_metrics(metrics, grid, lon_west, lat_south, &
                                     dlon_deg, dlat_deg, rad_earth)
      !! Init + spherical-fill + finalize + device-map a metrics slot.
      !! Builds a genuinely non-uniform lon-lat sector (dx varies with
      !! latitude), so kernels that secretly still use `1/dx` or
      !! `dx*dy` fail conservation here while passing on Cartesian.
      type(ocean_metrics_t), intent(inout) :: metrics
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: lon_west, lat_south, dlon_deg, dlat_deg, rad_earth
      call metrics%init(grid)
      call metrics_fill_spherical(metrics, grid, lon_west, lat_south, &
                                  dlon_deg, dlat_deg, rad_earth)
      call metrics_finalize(metrics)
      !$omp target enter data map(to: metrics)
      call metrics%enter_data()
   end subroutine make_spherical_metrics

   subroutine make_tripolar_metrics(metrics, grid, lon_west, lat_south, &
                                    dlon_deg, dlat_deg, rad_earth, phi_join, lon_pole)
      !! Init + tripolar-fill (Murray bipolar cap + seam ghost fold) +
      !! finalize + device-map.  The fill routine folds the north ghosts
      !! and periodic-wraps the east/west ghosts internally.
      type(ocean_metrics_t), intent(inout) :: metrics
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: lon_west, lat_south, dlon_deg, dlat_deg
      real(wp), intent(in) :: rad_earth, phi_join, lon_pole
      call metrics%init(grid)
      call metrics_fill_tripolar(metrics, grid, lon_west, lat_south, &
                                 dlon_deg, dlat_deg, rad_earth, phi_join, lon_pole)
      call metrics_finalize(metrics)
      !$omp target enter data map(to: metrics)
      call metrics%enter_data()
   end subroutine make_tripolar_metrics

   subroutine destroy_cartesian_metrics(metrics)
      !! Device-unmap + deallocate a metrics slot.
      type(ocean_metrics_t), intent(inout) :: metrics
      call metrics%exit_data()
      !$omp target exit data map(delete: metrics)
      call metrics%destroy()
   end subroutine destroy_cartesian_metrics

   subroutine make_anisotropic_metrics(metrics, grid, dx0, dy, amp)
      !! Non-uniform metrics with dxT varying in j only: dxT(i,j) = dx0·(1 + amp·(j-1)/ny), dy
      !! uniform. The ratio bundle dy_dxBu / dx_dyBu is then non-trivial in x (it is 1 on uniform
      !! Cartesian, where the old and new D_S forms coincide), so this is the regression sentinel
      !! for the corner shear-strain ratio-bundle form.
      !! Staggers follow `metrics_fill_spherical`: Cu and T share a row, Cv and Bu share the corner
      !! row (dxCv = dxBu = dx at that row), dyCv = dyBu = dy, areas = dx·dy.
      !! Calls `metrics_finalize` itself, so callers must not. Device-mapped via enter_data.
      type(ocean_metrics_t), intent(inout) :: metrics
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: dx0
         !! Base zonal spacing (m) at j = 0 latitude.
      real(wp), intent(in) :: dy
         !! Uniform meridional spacing (m).
      real(wp), intent(in) :: amp
         !! Fractional amplitude of the j-variation: dx(j) = dx0*(1+amp*(j-1)/ny).
         !! Typical test value 0.1 gives ~10 % variation across the domain.

      integer :: i, j, nx, ny
      real(wp) :: dx_t, dx_b

      call metrics%init(grid)
      nx = grid%nx_total
      ny = grid%ny_total

      ! T-cell and Cu-face metrics (share T-row latitude)
      do j = 1, ny
         dx_t = dx0*(1.0_wp + amp*real(j - 1, wp)/real(ny, wp))
         do i = 1, nx
            metrics%dxT(i, j) = dx_t
            metrics%dyT(i, j) = dy
            metrics%areaT(i, j) = dx_t*dy
         end do
         do i = 1, nx + 1
            metrics%dxCu(i, j) = dx_t
            metrics%dyCu(i, j) = dy
            metrics%dy_cu(i, j) = dy
            metrics%areaCu(i, j) = dx_t*dy
         end do
      end do

      ! Cv-face and Bu-corner metrics (corner latitude rows)
      ! Corner row j sits between T-rows j-1 and j.  Use j-1 as the
      ! latitude index so Bu(i,1) uses dx_b = dx0 (the j=0 corner row).
      do j = 1, ny + 1
         dx_b = dx0*(1.0_wp + amp*real(j - 1, wp)/real(ny, wp))
         do i = 1, nx
            metrics%dxCv(i, j) = dx_b
            metrics%dyCv(i, j) = dy
            metrics%dx_cv(i, j) = dx_b
            metrics%areaCv(i, j) = dx_b*dy
         end do
         do i = 1, nx + 1
            metrics%dxBu(i, j) = dx_b
            metrics%dyBu(i, j) = dy
            metrics%areaBu(i, j) = dx_b*dy
         end do
      end do

      ! Geography left at zero (Cartesian, no lat/lon needed for this helper).
      metrics%geolatT = 0.0_wp
      metrics%geolonT = 0.0_wp
      metrics%geolatBu = 0.0_wp
      metrics%geolonBu = 0.0_wp

      ! Single-source inverses + ratio bundle via finalize.
      call metrics_finalize(metrics)

      !$omp target enter data map(to: metrics)
      call metrics%enter_data()
   end subroutine make_anisotropic_metrics

end module ocean_test_metrics
