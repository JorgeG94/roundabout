submodule(rdb_ocean_state) rdb_ocean_state_topo
   !! Host-only formula-bathymetry setter bodies (see `rdb_ocean_state.F90` for the public
   !! interface).
   use rdb_constants, only: PI, LAND_DEPTH_THRESHOLD
   use rdb_safe_math, only: safe_exp, safe_sin, safe_cos, safe_pow
   implicit none

contains

   module subroutine set_bathymetry_island(b, grid, max_depth, half_frac)
      !! Flat-bottom basin at `max_depth` everywhere, except a central square of LAND (`b = 0`,
      !! well below `LAND_DEPTH_THRESHOLD`), centred on the physical domain and spanning the central
      !! `2*half_frac` fraction of each axis (`half_frac=0.2` => the middle 40 % is land).
      !! `half_frac` is taken from `[ocean.topo] slope_scale`.
      !!
      !! Fills the FULL array including ghost rows (a ghost `b=0` at a wall-adjacent face sends the
      !! EOS into its rho=rho0 fallback, a spurious density jump); ghost rows inherit the flat
      !! `max_depth` (the land square is strictly interior), so every ghost is ocean.
      !!
      !! MPI: the global offsets and extents come off `grid` (`i_offset_global` / `j_offset_global`,
      !! `nx_global` / `ny_global`), so the square is centred on the WHOLE domain and each rank
      !! carves only the part inside its own tile; on one rank the fill is byte-identical.
      real(wp), intent(inout) :: b(:, :)
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: max_depth, half_frac
      integer :: i, j, i_phys, j_phys, ng, ci0, ci1, cj0, cj1, half_i, half_j
      integer :: ioff, joff, nxg, nyg
      real(wp) :: hf

      ioff = grid%i_offset_global
      joff = grid%j_offset_global
      nxg = grid%nx_global
      nyg = grid%ny_global

      ng = grid%nghost
      hf = half_frac
      if (hf <= 0.0_wp) hf = 0.2_wp     ! sensible default if knob left 0
      if (hf > 0.49_wp) hf = 0.49_wp    ! keep at least one wet ring inside

      ! Land-square physical-index bounds (centred on the GLOBAL domain), inclusive.
      half_i = nint(hf*real(nxg, wp))
      half_j = nint(hf*real(nyg, wp))
      ci0 = nxg/2 - half_i + 1
      ci1 = nxg/2 + half_i
      cj0 = nyg/2 - half_j + 1
      cj1 = nyg/2 + half_j

      ! Flat basin everywhere (incl. ghosts), then carve the interior land.  The global physical
      ! index of local cell (i,j) is (i_phys + ioff).
      b = max_depth
      do j = 1, size(b, 2)
         j_phys = j - ng
         do i = 1, size(b, 1)
            i_phys = i - ng
            if ((i_phys + ioff) >= ci0 .and. (i_phys + ioff) <= ci1 .and. &
                (j_phys + joff) >= cj0 .and. (j_phys + joff) <= cj1) then
               b(i, j) = 0.0_wp   ! LAND (< LAND_DEPTH_THRESHOLD)
            end if
         end do
      end do
   end subroutine set_bathymetry_island

   module subroutine set_bathymetry_double_drake(b, grid, max_depth, half_frac)
      !! "Double Drake" idealised supercontinent (Ferreira, Marshall & Campin 2010, *J. Climate*): a
      !! flat-bottom global ocean at `max_depth` with TWO thin meridional wall-continents 90 deg of
      !! longitude apart, each running from the north pole down to a southern-channel latitude,
      !! leaving a reentrant circumpolar channel (Drake-Passage analogue) to the south.  The
      !! static-land-mask showcase on a spherical periodic-x sector grid.
      !!
      !! Index-space geometry: physical-x is the 360 deg periodic longitude; the two walls sit at
      !! the western seam (`i_phys=1`) and a quarter of the way across (`i_phys~nx_phys/4`, 90 deg
      !! apart on a 360 deg domain).  Each wall is one cell wide and spans the NORTHERN
      !! `(1-2*half_frac)` fraction of the physical-y axis (north = pole), leaving the southern
      !! `2*half_frac` band open as the reentrant channel.  `half_frac` is taken from
      !! `[ocean.topo] slope_scale`, default 0.2 => southern 40 % of the basin is the open channel.
      !!
      !! Fills the FULL array incl. ghosts: the walls extend through the y-ghost rows so the
      !! periodic-x seam wall is land in the halo too; the southern channel + interior stay ocean.
      !!
      !! MPI: the global offsets and extents come off `grid`, so the wall meridians and the channel
      !! latitude are located on the WHOLE domain and each rank carves only the part inside its own
      !! tile; on one rank the fill is byte-identical.
      real(wp), intent(inout) :: b(:, :)
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: max_depth, half_frac
      integer :: i, j, i_phys, j_phys, ng, iw1, iw2, j_chan_top
      integer :: ioff, joff, nxg, nyg
      real(wp) :: hf

      ioff = grid%i_offset_global
      joff = grid%j_offset_global
      nxg = grid%nx_global
      nyg = grid%ny_global

      ng = grid%nghost
      hf = half_frac
      if (hf <= 0.0_wp) hf = 0.2_wp
      if (hf > 0.49_wp) hf = 0.49_wp

      ! Two one-cell-wide meridional walls, 90° apart on the GLOBAL 360° axis.
      iw1 = 1                   ! western-seam global wall at global i_phys = 1
      iw2 = max(2, nxg/4)       ! a quarter across ≡ 90° of longitude globally
      ! Channel occupies the southern `2*hf` fraction of the GLOBAL domain; walls cover the rest.
      j_chan_top = nint(2.0_wp*hf*real(nyg, wp))

      b = max_depth
      do j = 1, size(b, 2)
         j_phys = j - ng
         do i = 1, size(b, 1)
            i_phys = i - ng
            ! Wall cells: on either meridional line AND north of the reentrant channel (GLOBAL
            ! physical indices).  j-ghosts north of the channel are wall (walls reach the pole),
            ! south ghosts stay ocean (open channel).
            if (((i_phys + ioff) == iw1 .or. (i_phys + ioff) == iw2) .and. &
                (j_phys + joff) > j_chan_top) then
               b(i, j) = 0.0_wp   ! LAND (< LAND_DEPTH_THRESHOLD)
            end if
         end do
      end do
   end subroutine set_bathymetry_double_drake

   module subroutine set_bathymetry_spoon(b, grid, max_depth, edge_depth, slope_scale)
      !! Public only for the unit-test suite (no production module imports it); ignore when
      !! developing production code in other modules.
      !! Fill `b(:,:)` with the MOM6 spoon bathymetry.  In Cartesian terms (MOM6's lat/lon factors
      !! of `R_earth * pi / 180` collapsed into a direct metres scale), the local depth is
      !!
      !!     D(i,j) = D_edge
      !!            + D_0 * sin(pi * x_phys / x_len)
      !!                  * (1 - exp((y_phys - y_len) / slope_scale))
      !!
      !! with `D_0 = (max_depth - D_edge) / (1 - exp(-0.5 * y_len / slope_scale))^2`.  Zero at
      !! east/west walls, full depth at the south wall, exponentially decaying to `D_edge` at the
      !! north wall.  Physical interior only; ghost cells keep whatever `b` had on entry.
      !!
      !! MPI: the global offsets and extents come off `grid` (`i_offset_global` / `j_offset_global`,
      !! `nx_global` / `ny_global`), so `x_len` / `y_len` and the index->position map describe the
      !! WHOLE domain on every rank; on one rank the fill is byte-identical.
      real(wp), intent(inout) :: b(:, :)
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: max_depth, edge_depth, slope_scale
      real(wp) :: x_len, y_len, x_phys, y_phys, D_0, denom, D_local
      integer :: i, j, i_phys, j_phys, ng
      integer :: ioff, joff

      ioff = grid%i_offset_global
      joff = grid%j_offset_global

      ng = grid%nghost
      x_len = real(grid%nx_global, wp)*grid%dx
      y_len = real(grid%ny_global, wp)*grid%dy
      denom = 1.0_wp - safe_exp(-0.5_wp*y_len/slope_scale)
      D_0 = (max_depth - edge_depth)/(denom*denom)

      ! Fill the full array including ghost rows.  Ghost cells left at the alloc-time zero give
      ! `h_layer = 0` there, sending the EOS into its vanishing-layer fallback (`rho_layer = rho_0`):
      ! a non-physical density jump at every wall-adjacent face whenever the IC has `T_init /= T_ref`
      ! or `S_init /= S_ref`, which the BPG operator picks up as a spurious pressure gradient.
      do j = 1, size(b, 2)
         j_phys = j - ng
         ! Global physical y position: local j_phys shifted by joff.
         y_phys = (real(j_phys + joff, wp) - 0.5_wp)*grid%dy
         do i = 1, size(b, 1)
            i_phys = i - ng
            ! Global physical x position: local i_phys shifted by ioff.
            x_phys = (real(i_phys + ioff, wp) - 0.5_wp)*grid%dx
            D_local = edge_depth &
                      + D_0*safe_sin(PI*x_phys/x_len) &
                      *(1.0_wp - safe_exp((y_phys - y_len)/slope_scale))
            ! Safety: the sin term goes negative outside [0, x_len] and the exp term saturates the
            ! depth at the north wall.  Clamp to [edge_depth, max_depth].
            if (D_local < edge_depth) D_local = edge_depth
            if (D_local > max_depth) D_local = max_depth
            b(i, j) = D_local
         end do
      end do
   end subroutine set_bathymetry_spoon

   module subroutine set_bathymetry_seamount(b, grid, max_depth, peak_depth, half_width)
      !! Public only for the unit-test suite (no production module imports it); ignore when
      !! developing production code in other modules.
      !! Fill `b(:,:)` with a centred Gaussian seamount bathymetry:
      !!
      !!     D(i,j) = max_depth - (max_depth - peak_depth)
      !!                          * exp(-((x - xc)^2 + (y - yc)^2) / L^2)
      !!
      !! with `(xc, yc)` at the centre of the physical domain and `L = half_width` (gaussian
      !! e-folding distance), expressed in GRID coordinate units (metres on Cartesian, degrees on
      !! spherical/curvilinear).  The production dispatch converts the metres `slope_scale` knob via
      !! `topo_length_to_grid_units`; callers passing `half_width` directly must match the grid's
      !! units.  Reaches `peak_depth` at the bump centre, asymptotes to `max_depth` far from it.
      !!
      !! Standard test protocol: uniform T,S (no APE), zero Coriolis or f-plane only, no wind,
      !! walls all sides.  The expected steady state is **identically zero motion**; any non-zero
      !! u, v, eta is a sigma-coord numerical artefact.
      !!
      !! MPI: the global offsets and extents come off `grid`, so `(xc, yc)` sits at the centre of
      !! the WHOLE domain on every rank rather than of each tile; on one rank the fill is
      !! byte-identical to the undecomposed formula.
      real(wp), intent(inout) :: b(:, :)
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: max_depth, peak_depth, half_width
      real(wp) :: x_len, y_len, xc, yc, x_phys, y_phys, r2, depression
      integer :: i, j, i_phys, j_phys, ng, nx_total, ny_total
      integer :: ioff, joff

      ioff = grid%i_offset_global
      joff = grid%j_offset_global

      ng = grid%nghost
      x_len = real(grid%nx_global, wp)*grid%dx
      y_len = real(grid%ny_global, wp)*grid%dy
      xc = 0.5_wp*x_len
      yc = 0.5_wp*y_len
      depression = max_depth - peak_depth
      nx_total = size(b, 1)
      ny_total = size(b, 2)

      ! Fill the full array including ghost rows so the EOS, BPG and mass-flux operators see a
      ! smooth bathymetry on every face they touch.  Ghosts left at zero inject a spurious density
      ! jump at wall-adjacent faces (EOS falls back to `rho_0` where `h_layer = 0`).
      do j = 1, ny_total
         j_phys = j - ng
         ! Global physical y position: local j_phys shifted by joff.
         y_phys = (real(j_phys + joff, wp) - 0.5_wp)*grid%dy
         do i = 1, nx_total
            i_phys = i - ng
            ! Global physical x position: local i_phys shifted by ioff.
            x_phys = (real(i_phys + ioff, wp) - 0.5_wp)*grid%dx
            r2 = (x_phys - xc)**2 + (y_phys - yc)**2
            b(i, j) = max_depth - depression*safe_exp(-r2/(half_width*half_width))
         end do
      end do
   end subroutine set_bathymetry_seamount

   module subroutine set_bathymetry_isomip_plus(b, grid, max_depth, x_origin, m_per_grid)
      !! Public only for the unit-test suite (no production module imports it); ignore when
      !! developing production code in other modules.
      !!
      !! Fill `b(:,:)` with the MISMIP+ / ISOMIP+ analytic bedrock, Asay-Davis et al. (2016)
      !! Eqs. (1)-(4) + Table 1:
      !!
      !!     z_b(x,y) = max( Bx(x) + By(y), z_b,deep )      [Eq. (1)]
      !!
      !! `z_b` is an ELEVATION (positive up, sea level at 0), negative throughout the ISOMIP+ box;
      !! `b` is a DEPTH (positive down), so `b = -z_b`, floored at 0 so a bed the formula puts
      !! ABOVE sea level (`x < ~140 km`, reachable with a smaller `x_origin`) is dry land rather
      !! than a negative depth.  `b = 0` is below `LAND_DEPTH_THRESHOLD`, so `seed_wet_mask_impl`
      !! masks the column through the ordinary land path; there is no ISOMIP+ branch downstream.
      !!
      !! `max_depth` is the deep clip, i.e. `-z_b,deep`; the protocol value is `ISOMIP_ZB_DEEP`
      !! => `[ocean.topo] max_depth = 720.0`.
      !!
      !! MINIMUM WATER COLUMN.  The protocol (their Sect. 3.1.5) leaves the value to the modeller,
      !! either modifying the topography or marking the column land.  Roundabout marks it land, and
      !! that is NOT this routine's job: `[ocean.cavity_dyn] h_min_cavity` is the threshold and
      !! `seed_wet_mask_impl(water, land_cutoff=h_min_cavity)` applies it, on `water = b - z_draft`.
      !!
      !! UNITS.  Every Table-1 constant is METRES.  Grid positions are in GRID coordinate units
      !! (metres on Cartesian, DEGREES on spherical/curvilinear), so `m_per_grid` converts them to
      !! metres before the formula sees them (the inverse of the `topo_length_to_grid_units`
      !! conversion the spoon/seamount dispatch applies to `slope_scale`).  On a Cartesian grid
      !! `m_per_grid = 1` exactly.  (The protocol prescribes a Cartesian box; the conversion keeps
      !! a curvilinear caller from silently collapsing the basin flat.)
      !!
      !! Fills the FULL array INCLUDING ghost rows by evaluating the formula at the ghost index,
      !! as every formula bathymetry setter must: a ghost row at the alloc-time zero sends the EOS
      !! into its `rho_0` vanishing-layer fallback (a spurious density jump at wall-adjacent faces).
      !!
      !! MPI: positions come off the GLOBAL index offsets + extents, so each rank fills its window
      !! of ONE global bed; on one rank the fill is byte-identical to the undecomposed formula.
      real(wp), intent(inout) :: b(:, :)
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: max_depth
         !! Deep clip (m, positive down) = `-z_b,deep`.  Protocol: 720.
      real(wp), intent(in) :: x_origin
         !! Absolute MISMIP+ x (m) of the domain's west edge.  Protocol
         !! (ISOMIP+): 320e3.
      real(wp), intent(in) :: m_per_grid
         !! Metres per grid coordinate unit (1 on Cartesian).

      real(wp) :: y_len, x_m, y_m, by, zb
      integer :: i, j, ng, nxt, nyt, ioff, joff

      ng = grid%nghost
      ioff = grid%i_offset_global
      joff = grid%j_offset_global
      nxt = size(b, 1)
      nyt = size(b, 2)
      y_len = real(grid%ny_global, wp)*grid%dy*m_per_grid

      do j = 1, nyt
         y_m = (real(j - ng + joff, wp) - 0.5_wp)*grid%dy*m_per_grid
         ! `By` depends on y alone — hoisted out of the i loop.
         by = isomip_plus_by(y_m, y_len)
         do i = 1, nxt
            x_m = x_origin + (real(i - ng + ioff, wp) - 0.5_wp)*grid%dx*m_per_grid
            zb = isomip_plus_bx(x_m) + by
            if (zb < -max_depth) zb = -max_depth     ! Eq. (1) deep clip
            b(i, j) = max(-zb, 0.0_wp)               ! elevation -> depth
         end do
      end do
   end subroutine set_bathymetry_isomip_plus

   pure function nw2_cosbell(x, L) result(c)
      !! Cosine-bell kernel for the Neverworld2 basin: `0.5*(1 + cos(pi*min(|x/L|,1)))`.  Peaks at 1
      !! for x=0, decays smoothly to 0 at |x|=L.  After Marques et al. (2022, GMD) "Neverworld2".
      real(wp), intent(in) :: x, L
      real(wp) :: c
      c = 0.5_wp*(1.0_wp + safe_cos(PI*min(abs(x/L), 1.0_wp)))
   end function nw2_cosbell

   pure function nw2_spike(x, L) result(s)
      !! Sin-spike kernel for the Neverworld2 basin: `1 - sin(pi*min(|x/L|,0.5))`.  Equals 1 at x=0
      !! and drops to 0 at |x|=L/2 (the 0.5 cap stops the sine re-ascending past its first zero).
      !! After Marques et al. (2022, GMD).
      real(wp), intent(in) :: x, L
      real(wp) :: s
      s = 1.0_wp - safe_sin(PI*min(abs(x/L), 0.5_wp))
   end function nw2_spike

   module subroutine set_bathymetry_neverworld2(b, grid, max_depth, nl_continent_amp, nl_roughness_amp, min_depth)
      !! Public only for the unit-test suite (no production module imports it); ignore when
      !! developing production code in other modules.
      !!
      !! Fill `b(:,:)` with the **Neverworld2** idealized-basin bathymetry (Marques et al. 2022,
      !! GMD): a single Pangaea-style basin spanning a 60x140 deg spherical sector with a
      !! re-entrant (periodic-x) southern channel, the Drake-Passage analog.  Depth is built in
      !! **normalized coordinates**
      !!
      !!     x = (i_phys - 0.5)/nx_phys in [0,1],   y = (j_phys - 0.5)/ny_phys in [0,1]
      !!
      !! which equal MOM6's `(lon - west)/len_lon` and `(lat - south)/len_lat` on a uniform grid,
      !! so no metrics access is needed.  The fractional depth is
      !!
      !!     D_frac(x,y) = 1
      !!        - 1.1*spike(y-1, 0.12)              ! great northern wall
      !!        - 1.1*spike(y,   0.12)              ! Antarctica (south wall)
      !!        - A_c*[ continents + ridges ]        ! A_c = nl_continent_amp
      !!        - A_r*cos(14 pi x)*sin(14 pi y)      ! A_r = nl_roughness_amp
      !!        - A_r*cos(20 pi x)*cos(20 pi y)
      !!
      !! clamped `D_frac = max(D_frac, 0)`, then `D = D_frac*max_depth`.  The continent/ridge block
      !! carves two meridional barriers (S-America at the x-edges, Africa mid-basin) that wall the
      !! northern gyres, plus the Drake/Scotia ridge system that sets the channel sill; `A_c=0`
      !! gives an aquaplanet with the southern channel only.
      !!
      !! Sign convention: `b` is bottom depth positive-down (as the spoon + flat branches).  Land
      !! emerges where D_frac -> 0 (the wet/dry mask is seeded downstream from
      !! `b >= LAND_DEPTH_THRESHOLD`).
      !!
      !! GHOST ROWS (load-bearing): the loop runs over the FULL array incl. ghost rows.  Ghosts at
      !! the alloc-time zero give `h_layer = 0` there, sending the EOS into its vanishing-layer
      !! fallback (`rho_layer = rho_0`), a spurious density jump at wall-adjacent faces (the same
      !! trap the spoon/seamount setters guard).  Host only; call `enter_data` afterwards.
      !!
      !! MPI: the normalised coordinates divide by the GLOBAL extents `grid%nx_global` /
      !! `grid%ny_global`, and local indices map to global physical indices with
      !! `grid%i_offset_global` / `grid%j_offset_global`, so `x`/`y` sweep [0,1] across the WHOLE
      !! basin.  Normalised by the LOCAL extents, every rank would rebuild the entire basin inside
      !! its own tile.  On one rank the fill is byte-identical.
      real(wp), intent(inout) :: b(:, :)
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: max_depth, nl_continent_amp, nl_roughness_amp
      real(wp), intent(in) :: min_depth
         !! Floor on the resulting depth (m).  The fractional-depth formula produces b in
         !! [0, ~1.1*max_depth]; the `1.1*spike` walls and the continent terms drive b to 0 (land)
         !! at the basin edges.  Flooring every cell to `min_depth` (MOM6's MINIMUM_DEPTH approach)
         !! turns the continents into shallow shelves that steer, rather than hard-block, the flow,
         !! keeping the basin all-wet; true zero-depth land gives sub-metre surface layers that
         !! blow up.  Lower values give stronger topographic steering at the cost of thinner layers
         !! (min_depth/nz).
      real(wp) :: x, y, d_frac, nxp, nyp
      integer :: i, j, i_phys, j_phys, ng, ioff, joff

      ng = grid%nghost
      ioff = grid%i_offset_global
      joff = grid%j_offset_global
      nxp = real(grid%nx_global, wp)
      nyp = real(grid%ny_global, wp)

      do j = 1, size(b, 2)
         ! GLOBAL physical indices of this local cell.
         j_phys = j - ng + joff
         y = (real(j_phys, wp) - 0.5_wp)/nyp
         do i = 1, size(b, 1)
            i_phys = i - ng + ioff
            x = (real(i_phys, wp) - 0.5_wp)/nxp
            d_frac = 1.0_wp &
                     - 1.1_wp*nw2_spike(y - 1.0_wp, 0.12_wp) &   ! great northern wall
                     - 1.1_wp*nw2_spike(y, 0.12_wp) &            ! Antarctica (south wall)
                     - nl_continent_amp*( &
                     (1.2_wp*nw2_spike(x, 0.2_wp) + 1.2_wp*nw2_spike(x - 1.0_wp, 0.2_wp)) &
                     *nw2_spike(min(0.0_wp, y - 0.3_wp), 0.2_wp) &                          ! South America
                     + 1.2_wp*nw2_spike(x - 0.5_wp, 0.2_wp) &
                     *nw2_spike(min(0.0_wp, y - 0.55_wp), 0.2_wp) &                         ! Africa
                     + 1.2_wp*(nw2_spike(x, 0.12_wp) + nw2_spike(x - 1.0_wp, 0.12_wp)) &
                     *nw2_spike(max(0.0_wp, y - 0.06_wp), 0.12_wp) &                        ! Antarctic Peninsula
                     + 0.1_wp*(nw2_cosbell(x, 0.1_wp) + nw2_cosbell(x - 1.0_wp, 0.1_wp)) &  ! Drake Passage ridge
                     + 0.5_wp*nw2_cosbell(x - 0.16_wp, 0.05_wp)*(safe_pow(nw2_cosbell(y - 0.18_wp, 0.13_wp), 0.4_wp)) &  ! Scotia Arc E
                     + 0.4_wp*(safe_pow(nw2_cosbell(x - 0.09_wp, 0.08_wp), 0.4_wp))*nw2_cosbell(y - 0.26_wp, 0.05_wp) &  ! Scotia Arc N
                     + 0.4_wp*(safe_pow(nw2_cosbell(x - 0.08_wp, 0.08_wp), 0.4_wp))*nw2_cosbell(y - 0.1_wp, 0.05_wp)) &  ! Scotia Arc S
                     - nl_roughness_amp*safe_cos(14.0_wp*PI*x)*safe_sin(14.0_wp*PI*y) &  ! roughness
                     - nl_roughness_amp*safe_cos(20.0_wp*PI*x)*safe_cos(20.0_wp*PI*y)
            if (d_frac < 0.0_wp) d_frac = 0.0_wp
            b(i, j) = max(d_frac*max_depth, min_depth)
         end do
      end do
   end subroutine set_bathymetry_neverworld2

   module subroutine set_bathymetry_benchmark(b, grid, max_depth)
      !! Public only for the unit-test suite (no production module imports it);
      !! ignore when developing production code in other modules.
      !!
      !! Fill `b(:,:)` with the **benchmark** basin bathymetry (MOM6
      !! `TOPO_CONFIG = "benchmark"`): a shallow shelf along the southern edge,
      !! a full-width deep band (to ~max_depth) over the southern third, and
      !! north of it two meridional land ridges (the `cos(4πx)` term) that widen
      !! as the floor shoals northward; the `cos(10πx)` term ripples it zonally.
      !! In normalised coordinates
      !!
      !!     x = (i_phys - 0.5)/nx_global,   y = (j_phys - 0.5)/ny_global
      !!
      !! (equal to `(lon - lon_west)/len_lon`, `(lat - lat_south)/len_lat` at a
      !! cell centre of a uniform grid, so the depth does not depend on the
      !! grid spacing or units) the depth is
      !!
      !!     D = -2·max_depth · ( y·(1 + 0.6·cos(4πx)) + 0.75·exp(-6y)
      !!                          + 0.05·cos(10πx) - 0.7 )
      !!
      !! clipped above at `max_depth`; a cell with D below
      !! `LAND_DEPTH_THRESHOLD` is set to 0 (land), so the wet/dry mask
      !! seeded downstream from `b` is the benchmark coastline.
      !!
      !! GHOST ROWS: the loop covers the FULL array including ghosts (the
      !! formula is evaluated at the extrapolated coordinate), so no ghost is
      !! left at the alloc-time zero (the EOS-fallback footgun).
      !! MPI: global indices via `i_offset_global`/`j_offset_global`.
      !! Host only - call `enter_data` afterwards.
      real(wp), intent(inout) :: b(:, :)
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: max_depth
      real(wp) :: x, y, d
      integer :: i, j

      do j = 1, size(b, 2)
         y = (real(j - grid%nghost + grid%j_offset_global, wp) - 0.5_wp)/real(grid%ny_global, wp)
         do i = 1, size(b, 1)
            x = (real(i - grid%nghost + grid%i_offset_global, wp) - 0.5_wp)/real(grid%nx_global, wp)
            d = -2.0_wp*max_depth*(y*(1.0_wp + 0.6_wp*safe_cos(4.0_wp*PI*x)) &
                                   + 0.75_wp*safe_exp(-6.0_wp*y) &
                                   + 0.05_wp*safe_cos(10.0_wp*PI*x) - 0.7_wp)
            if (d > max_depth) d = max_depth
            if (d < LAND_DEPTH_THRESHOLD) d = 0.0_wp
            b(i, j) = d
         end do
      end do
   end subroutine set_bathymetry_benchmark

end submodule rdb_ocean_state_topo
