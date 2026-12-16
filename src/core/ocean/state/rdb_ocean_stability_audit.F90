!! Configure-time numerical-stability audit for the ocean dyn-core.
module rdb_ocean_stability_audit
   !! Checks run once at configure time, AFTER the real per-cell metric arrays exist
   !! (`ocean_metrics_t`, filled by `configure_ocean_metrics` and land-masked by
   !! `configure_ocean_land_mask`). They never use the nominal `[grid] dx`/`dy`, which are
   !! DEGREES on spherical/tripolar grids and not the smallest actual cell. Each check reports
   !! the computed number, the limit, the responsible knob(s) and a concrete fix.
   !!
   !! Severity: a violated HARD stability bound (viscous CFL, tracer diffusive number) is an
   !! ERROR, returned via `ierr` (`OCEAN_STATUS_ERR_SETUP`), never `error stop`. A
   !! marginal/quality issue (Munk-layer resolution, `ah_max` clamping `nu_h`, sigma
   !! stiffness) is a WARNING: logged, the run proceeds. The viscous-CFL check is downgraded
   !! to a WARNING when the run carries automatic runtime protection (`bound_kh`, or the
   !! `stress_tensor` operator's always-on per-cell CFL limiter), since the raw `nu_h*dt/dx^2`
   !! is then not what the kernel uses (see `docs/CLOSURE_MATRIX.md` and the
   !! `rdb_ocean_horizontal_viscosity.F90` header).
   use rdb_constants, only: wp, PI, VCOORD_SIGMA, VCOORD_ZSIGMA, &
                            VCOORD_ZSTAR_SIGMA
   use rdb_safe_math, only: safe_cos, safe_cbrt
   use rdb_config, only: config_t
   use rdb_grid, only: hgrid_t
   use rdb_vcoord, only: parse_vcoord_type
   use rdb_ocean_metrics, only: ocean_metrics_t, parse_grid_config, &
                                parse_coriolis_scheme, GRID_CONFIG_CARTESIAN, &
                                CORIOLIS_SCHEME_PLANETARY
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use rdb_error_ring, only: fail
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   implicit none
   private

   public :: ocean_stability_audit
   public :: ocean_viscous_cfl_number
   public :: ocean_viscous_cfl_max_nu_h
   public :: ocean_viscous_cfl_max_dt
   public :: ocean_diffusive_number
   public :: ocean_munk_delta_m
   public :: ocean_munk_required_nu_h
   public :: ocean_viscous_cfl_limit
   public :: ocean_diffusive_number_limit
   public :: ocean_munk_min_cells
   public :: ocean_sigma_stiffness
   public :: ocean_sigma_stiffness_worst
   public :: ocean_sigma_stiffness_limit
   public :: ocean_vcoord_is_terrain_following

#ifdef RDB_ENABLE_TESTING
   public :: ocean_munk_warning_lines
#endif

   real(wp), parameter :: VISCOUS_CFL_LIMIT = 0.125_wp
      !! Single-axis viscous-diffusion stability bound `nu_h*dt/dx_min^2`. It is the constant
      !! the runtime `bound_kh` per-face clamp uses (`rdb_ocean_horizontal_viscosity.F90`
      !! limits the harmonic viscosity to `bound_coef*0.125/(dt*(idx^2+idy^2))`, about 1/4 of
      !! the forward-Euler limit of 0.5; the same two-axis form as `DIFFUSIVE_NUMBER_LIMIT`).
      !! The audit collapses it to the single worst axis so the number matches the plain
      !! "viscous CFL" computed by hand, and trips at exactly the `nu_h` that needs
      !! `bound_kh`'s protection.
   real(wp), parameter :: DIFFUSIVE_NUMBER_LIMIT = 0.5_wp
      !! Two-axis explicit forward-Euler Laplacian stability bound
      !! Two-axis explicit forward-Euler Laplacian stability bound
      !! `kappa_h*dt_therm*(1/dx^2+1/dy^2) <= 0.5`, evaluated at the real per-cell metric
      !! minimum, not nominal `dx`/`dy`.
   real(wp), parameter :: SIGMA_STIFFNESS_LIMIT = 0.2_wp
      !! Terrain-following STIFFNESS (slope) parameter bound
      !! `rx0 = |H_a - H_b| / (H_a + H_b) <= 0.2` over every face joining two wet columns,
      !! where `H` is the COLUMN the sigma coordinate divides into `nz` layers (under an ice
      !! shelf the WATER column `b - z_draft`, not the bathymetry).
      !!
      !! The classical sigma-coordinate criterion: Beckmann & Haidvogel (1993), J. Phys.
      !! Oceanogr. 23, 1736-1753, §2c (`r = |dh|/(2 hbar)`, the same number); the "hydrostatic
      !! consistency" condition of Haney (1991), J. Phys. Oceanogr. 21, 610-619. It bounds the
      !! sigma pressure-gradient truncation, whose amplitude goes as the CUBE of the interface
      !! offset `de` between neighbouring columns (`a_peak = N^2*de^3/(6*dx*Hbar)`, derived in
      !! `validation_examples/ocean/ice_shelf_cavity/README.md`).
      !!
      !! WARNING, never an error: a violated `rx0` is not an instability on its own (with
      !! `N^2 = 0` the truncation is zero at any `rx0`); it says the spurious PGF force is NOT
      !! small, so a quiescent or long integration there measures the truncation rather than the
      !! physics. It fires on healthy shipped cases by design (the `double_gyre` "spoon" slope,
      !! `neverworld2`'s shelf), which run because their `nu_h = 10000 m^2/s` floor arrests a
      !! steady spurious force. A real failure it flags:
      !! `validation_examples/ocean/isomip_plus/ocean0_idealised_draft.toml` has `rx0 = 0.73` at
      !! the trough sidewall (23 m water column beside a 146 m one across one 2 km face).
   real(wp), parameter :: MUNK_MIN_CELLS = 2.0_wp
      !! Minimum number of grid cells the Munk sidewall boundary layer
      !! `delta_M = (nu_h/beta)^(1/3)` must span; below this the wall carries grid-scale
      !! (2-delta) noise instead of a resolved profile (see
      !! `validation_examples/ocean/acc_channel/acc_channel.toml`).
   integer, parameter :: MUNK_WARNING_LINE_COUNT = 7

contains

   pure function ocean_viscous_cfl_limit() result(lim)
      !! Accessor for `VISCOUS_CFL_LIMIT` — tests reference this instead
      !! of duplicating the literal.
      real(wp) :: lim
      lim = VISCOUS_CFL_LIMIT
   end function ocean_viscous_cfl_limit

   pure function ocean_diffusive_number_limit() result(lim)
      !! Accessor for `DIFFUSIVE_NUMBER_LIMIT`.
      real(wp) :: lim
      lim = DIFFUSIVE_NUMBER_LIMIT
   end function ocean_diffusive_number_limit

   pure function ocean_munk_min_cells() result(n)
      !! Accessor for `MUNK_MIN_CELLS`.
      real(wp) :: n
      n = MUNK_MIN_CELLS
   end function ocean_munk_min_cells

   pure function ocean_sigma_stiffness_limit() result(lim)
      !! Accessor for `SIGMA_STIFFNESS_LIMIT`.
      real(wp) :: lim
      lim = SIGMA_STIFFNESS_LIMIT
   end function ocean_sigma_stiffness_limit

   pure function ocean_sigma_stiffness(h_a, h_b) result(rx0)
      !! One face's terrain-following stiffness `|h_a-h_b|/(h_a+h_b)`, range `[0, 1)`.
      !! Both columns must be POSITIVE (a land column carries `H_VANISHED`; the caller masks it
      !! out); a non-positive sum returns `0` ("no constraint expressible", as
      !! `ocean_viscous_cfl_number` does for a degenerate `dx_min`).
      real(wp), intent(in) :: h_a
         !! Column thickness on one side of the face (m).
      real(wp), intent(in) :: h_b
         !! Column thickness on the other side (m).
      real(wp) :: rx0
      if (h_a > 0.0_wp .and. h_b > 0.0_wp) then
         rx0 = abs(h_a - h_b)/(h_a + h_b)
      else
         rx0 = 0.0_wp
      end if
   end function ocean_sigma_stiffness

   pure function ocean_vcoord_is_terrain_following(code) result(tf)
      !! Does this `VCOORD_*` code put the layer interfaces on surfaces that follow the bottom
      !! (and, under an ice shelf, the ice base)?
      !!
      !! `VCOORD_ZSTAR` is NOT in the set: it is MOM6 z* (`ocean_vcoord_zstar_target`), a fixed
      !! nominal z profile dilated by `(H + eta)/H` over bed fillers, so its interfaces are
      !! geopotential to `O(eta/H)`. `VCOORD_ZSIGMA` and `VCOORD_ZSTAR_SIGMA` blend TO sigma in
      !! shallow water, where the stiff faces are, so they are in. The fixed-z, Lagrangian and
      !! density families are not.
      integer, intent(in) :: code
         !! A `VCOORD_*` code from `parse_vcoord_type`.
      logical :: tf
      tf = (code == VCOORD_SIGMA .or. &
            code == VCOORD_ZSIGMA .or. code == VCOORD_ZSTAR_SIGMA)
   end function ocean_vcoord_is_terrain_following

   pure function ocean_viscous_cfl_number(nu_h, dt, dx_min) result(cfl)
      !! `nu_h*dt/dx_min^2` — the single-axis viscous-diffusion stability
      !! number checked against `VISCOUS_CFL_LIMIT`. `dx_min` MUST be the
      !! smallest actual cell edge in the domain (e.g.
      !! `metrics_dx_min`/`ocean_stability_min_cell`), never a nominal
      !! `[grid] dx`/`dy` (degrees on non-Cartesian grids). `dx_min<=0`
      !! (degenerate/unset grid) returns 0 (no constraint expressible).
      real(wp), intent(in) :: nu_h, dt, dx_min
      real(wp) :: cfl
      if (dx_min > 0.0_wp) then
         cfl = nu_h*dt/dx_min**2
      else
         cfl = 0.0_wp
      end if
   end function ocean_viscous_cfl_number

   pure function ocean_viscous_cfl_max_nu_h(dt, dx_min, limit) result(nu_h_max)
      !! Largest `nu_h` (m^2/s) that keeps `ocean_viscous_cfl_number` at
      !! or below `limit`, at fixed `dt`/`dx_min` — the "reduce nu_h
      !! below ..." half of the audit's suggested fix.
      real(wp), intent(in) :: dt, dx_min, limit
      real(wp) :: nu_h_max
      if (dt > 0.0_wp) then
         nu_h_max = limit*dx_min**2/dt
      else
         nu_h_max = 0.0_wp
      end if
   end function ocean_viscous_cfl_max_nu_h

   pure function ocean_viscous_cfl_max_dt(nu_h, dx_min, limit) result(dt_max)
      !! Largest `dt` (s) that keeps `ocean_viscous_cfl_number` at or
      !! below `limit`, at fixed `nu_h`/`dx_min` — the "reduce dt below
      !! ..." half of the audit's suggested fix.
      real(wp), intent(in) :: nu_h, dx_min, limit
      real(wp) :: dt_max
      if (nu_h > 0.0_wp) then
         dt_max = limit*dx_min**2/nu_h
      else
         dt_max = huge(1.0_wp)
      end if
   end function ocean_viscous_cfl_max_dt

   pure function ocean_diffusive_number(kappa_h, dt_therm, dx_min) result(dnum)
      !! Two-axis explicit forward-Euler diffusive number
      !! `kappa_h*dt_therm*(1/dx_min^2+1/dy_min^2)`, conservatively
      !! evaluated at the SAME worst-case `dx_min` on both axes (matches
      !! the "use the minimum cell" instruction; exact on an isotropic
      !! worst cell, strictly more conservative than using the true
      !! per-axis pair). `dx_min<=0` returns 0.
      real(wp), intent(in) :: kappa_h, dt_therm, dx_min
      real(wp) :: dnum
      if (dx_min > 0.0_wp) then
         dnum = kappa_h*dt_therm*(2.0_wp/dx_min**2)
      else
         dnum = 0.0_wp
      end if
   end function ocean_diffusive_number

   pure function ocean_munk_delta_m(nu_h, beta) result(delta_m)
      !! Munk boundary-layer width `delta_M = (nu_h/beta)^(1/3)`.
      !! `beta<=0` (f-plane — no meridional PV gradient, no Munk
      !! boundary layer) or `nu_h<=0` returns `huge(1.0_wp)` (no
      !! constraint — never trips the >= 2-cell criterion).
      real(wp), intent(in) :: nu_h, beta
      real(wp) :: delta_m
      if (beta > 0.0_wp .and. nu_h > 0.0_wp) then
         delta_m = safe_cbrt(nu_h/beta)
      else
         delta_m = huge(1.0_wp)
      end if
   end function ocean_munk_delta_m

   pure function ocean_munk_required_nu_h(beta, dx, n_cells) result(nu_h_req)
      !! `nu_h` (m^2/s) needed for `delta_M` to span exactly `n_cells` of
      !! width `dx` — the audit's suggested fix for a Munk-layer warning.
      real(wp), intent(in) :: beta, dx, n_cells
      real(wp) :: nu_h_req
      nu_h_req = beta*(n_cells*dx)**3
   end function ocean_munk_required_nu_h

   pure function ocean_munk_warning_lines(nu_h, beta, dx, ratio, j, nu_h_req) result(lines)
      !! Format the advisory without changing its resolution criterion.
      real(wp), intent(in) :: nu_h, beta, dx, ratio, nu_h_req
      integer, intent(in) :: j
      character(len=256) :: lines(MUNK_WARNING_LINE_COUNT)

      lines(1) = "Warning: Munk boundary layer under-resolved (run continues)"
      write (lines(2), '("  Resolution: ", f0.2, " cells; target >= ", f0.2, &
                        &" (risk of grid-scale noise)")') ratio, MUNK_MIN_CELLS
      write (lines(3), '("  Layer:      ", es10.3, " m; grid spacing = ", es10.3, " m")') &
         ocean_munk_delta_m(nu_h, beta), dx
      write (lines(4), '("  Estimate:   nu_h = ", es10.3, " m^2/s; beta = ", es10.3, &
                        &" 1/(m*s); local j = ", i0)') nu_h, beta, j
      lines(5) = "              Based on background nu_h; effective viscosity may differ."
      write (lines(6), '("  Options:    refine the grid, or increase [ocean.hvisc] nu_h to approximately ", &
                        &es12.5, " m^2/s")') nu_h_req
      lines(7) = "              and ensure ah_max is at least as large; check the viscous CFL."
   end function ocean_munk_warning_lines

   pure subroutine ocean_stability_min_cell(metrics, grid, dx_min, i_at, j_at, is_x)
      !! Smallest actual cell edge over the WET PHYSICAL domain (excludes ghosts and land),
      !! over BOTH `dxT` and `dyT`, with its (i,j) location and axis (`is_x`), for actionable
      !! messages. Host-side, configure time. Wet cells only (`metrics%wet_T > 0.5`): no
      !! viscous or diffusive operator acts on a land cell, and on the 1-degree tripolar grid
      !! the smallest cell anywhere is a 362 m land cell. No wet cell => `dx_min = huge`, which
      !! the caller treats as "no constraint expressible".
      type(ocean_metrics_t), intent(in) :: metrics
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(out) :: dx_min
      integer, intent(out) :: i_at, j_at
      logical, intent(out) :: is_x
      integer :: i, j, ng, i0, i1, j0, j1

      ng = grid%nghost
      i0 = ng + 1
      i1 = ng + grid%nx_phys
      j0 = ng + 1
      j1 = ng + grid%ny_phys
      dx_min = huge(1.0_wp)
      i_at = i0
      j_at = j0
      is_x = .true.
      do j = j0, j1
         do i = i0, i1
            if (metrics%wet_T(i, j) <= 0.5_wp) cycle
            if (metrics%dxT(i, j) < dx_min) then
               dx_min = metrics%dxT(i, j)
               i_at = i
               j_at = j
               is_x = .true.
            end if
            if (metrics%dyT(i, j) < dx_min) then
               dx_min = metrics%dyT(i, j)
               i_at = i
               j_at = j
               is_x = .false.
            end if
         end do
      end do
   end subroutine ocean_stability_min_cell

   pure subroutine ocean_munk_worst_case(cfg, metrics, grid, nu_h, ratio_min, beta_at, dx_at, j_at)
      !! Worst-case (smallest) `delta_M/dx` ratio over the physical domain, honouring a
      !! latitude-varying `beta = 2*omega*cos(lat)/R` under `coriolis_scheme='planetary'` on a
      !! non-Cartesian grid (`delta_M` is minimal at the most equatorward row) and a constant
      !! `beta` (`[ocean.topo] coriolis_beta`) elsewhere. `ratio_min` is `huge(1.0_wp)` (no
      !! constraint) when `beta<=0` everywhere (an f-plane run has no Munk layer).
      type(config_t), intent(in) :: cfg
      type(ocean_metrics_t), intent(in) :: metrics
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: nu_h
      real(wp), intent(out) :: ratio_min, beta_at, dx_at
      integer, intent(out) :: j_at

      real(wp), parameter :: DEG2RAD = PI/180.0_wp
      logical :: planetary
      integer :: i, j, ng, i0, i1, j0, j1
      real(wp) :: beta_ij, dx_ij, delta_ij, ratio_ij

      planetary = (parse_grid_config(cfg%ocean%grid%grid_config) /= GRID_CONFIG_CARTESIAN &
                   .and. parse_coriolis_scheme(cfg%ocean%grid%coriolis_scheme) == CORIOLIS_SCHEME_PLANETARY)

      ratio_min = huge(1.0_wp)
      beta_at = 0.0_wp
      dx_at = 0.0_wp
      j_at = 0

      if (nu_h <= 0.0_wp) return

      ng = grid%nghost
      i0 = ng + 1
      i1 = ng + grid%nx_phys
      j0 = ng + 1
      j1 = ng + grid%ny_phys

      if (.not. planetary) then
         ! Uniform beta (beta_plane, or the f-plane beta<=0 no-op).
         beta_ij = cfg%ocean%topo%coriolis_beta
         if (beta_ij <= 0.0_wp) return
         do j = j0, j1
            do i = i0, i1
               dx_ij = min(metrics%dxT(i, j), metrics%dyT(i, j))
               delta_ij = ocean_munk_delta_m(nu_h, beta_ij)
               ratio_ij = delta_ij/dx_ij
               if (ratio_ij < ratio_min) then
                  ratio_min = ratio_ij
                  beta_at = beta_ij
                  dx_at = dx_ij
                  j_at = j
               end if
            end do
         end do
      else
         do j = j0, j1
            do i = i0, i1
               beta_ij = 2.0_wp*cfg%ocean%grid%omega*safe_cos(metrics%geolatT(i, j)*DEG2RAD)/ &
                         cfg%ocean%grid%rad_earth
               if (beta_ij <= 0.0_wp) cycle
               dx_ij = min(metrics%dxT(i, j), metrics%dyT(i, j))
               delta_ij = ocean_munk_delta_m(nu_h, beta_ij)
               ratio_ij = delta_ij/dx_ij
               if (ratio_ij < ratio_min) then
                  ratio_min = ratio_ij
                  beta_at = beta_ij
                  dx_at = dx_ij
                  j_at = j
               end if
            end do
         end do
      end if
   end subroutine ocean_munk_worst_case

   pure subroutine ocean_sigma_stiffness_worst(nx, ny, i0, i1, j0, j1, column, wet, &
                                               rx0_max, i_at, j_at, is_x, &
                                               h_thin, h_thick, n_over, n_face)
      !! Worst (largest) `ocean_sigma_stiffness` over every face joining two WET columns inside
      !! `[i0,i1] x [j0,j1]`, with its location, its two column thicknesses, and how many faces
      !! exceed `SIGMA_STIFFNESS_LIMIT`.
      !!
      !! Only INTERIOR-to-INTERIOR faces are scanned (the loops stop one short of `i1`/`j1`), so
      !! the number does not depend on ghost contents and is the same under any decomposition.
      !! A land column is excluded by `wet`, not by a thickness test: a land T-cell holds
      !! `h_layer = H_VANISHED`, which would read as a near-vanishing neighbour at every
      !! coastline. A coastline is a WALL, not a stiff face.
      integer, intent(in) :: nx
         !! First dimension of `column`/`wet` (ghosts included).
      integer, intent(in) :: ny
         !! Second dimension.
      integer, intent(in) :: i0
         !! First physical index in x.
      integer, intent(in) :: i1
         !! Last physical index in x.
      integer, intent(in) :: j0
         !! First physical index in y.
      integer, intent(in) :: j1
         !! Last physical index in y.
      real(wp), intent(in) :: column(nx, ny)
         !! Column thickness (m) the vertical coordinate divides — the
         !! WATER column `b - z_draft` under an ice shelf.
      real(wp), intent(in) :: wet(nx, ny)
         !! Static wet (1) / land (0) T-cell mask.
      real(wp), intent(out) :: rx0_max
         !! Largest stiffness found; `0` if no wet-wet face exists.
      integer, intent(out) :: i_at
         !! `i` of the thin side of the worst face.
      integer, intent(out) :: j_at
         !! `j` of the thin side of the worst face.
      logical, intent(out) :: is_x
         !! `.true.` if the worst face is an x (east) face.
      real(wp), intent(out) :: h_thin
         !! Thinner column of the worst face (m).
      real(wp), intent(out) :: h_thick
         !! Thicker column of the worst face (m).
      integer, intent(out) :: n_over
         !! Wet-wet faces with `rx0 > SIGMA_STIFFNESS_LIMIT`.
      integer, intent(out) :: n_face
         !! Wet-wet faces scanned (the denominator for `n_over`).
      integer :: i, j
      real(wp) :: rx0, ha, hb

      rx0_max = 0.0_wp
      i_at = i0
      j_at = j0
      is_x = .true.
      h_thin = 0.0_wp
      h_thick = 0.0_wp
      n_over = 0
      n_face = 0

      do j = j0, j1
         do i = i0, i1
            if (wet(i, j) <= 0.5_wp) cycle
            ha = column(i, j)
            if (ha <= 0.0_wp) cycle
            if (i < i1) then
               if (wet(i + 1, j) > 0.5_wp) then
                  hb = column(i + 1, j)
                  if (hb > 0.0_wp) then
                     rx0 = ocean_sigma_stiffness(ha, hb)
                     n_face = n_face + 1
                     if (rx0 > SIGMA_STIFFNESS_LIMIT) n_over = n_over + 1
                     if (rx0 > rx0_max) then
                        rx0_max = rx0
                        i_at = i
                        j_at = j
                        is_x = .true.
                        h_thin = min(ha, hb)
                        h_thick = max(ha, hb)
                     end if
                  end if
               end if
            end if
            if (j < j1) then
               if (wet(i, j + 1) > 0.5_wp) then
                  hb = column(i, j + 1)
                  if (hb > 0.0_wp) then
                     rx0 = ocean_sigma_stiffness(ha, hb)
                     n_face = n_face + 1
                     if (rx0 > SIGMA_STIFFNESS_LIMIT) n_over = n_over + 1
                     if (rx0 > rx0_max) then
                        rx0_max = rx0
                        i_at = i
                        j_at = j
                        is_x = .false.
                        h_thin = min(ha, hb)
                        h_thick = max(ha, hb)
                     end if
                  end if
               end if
            end if
         end do
      end do
   end subroutine ocean_sigma_stiffness_worst

   subroutine ocean_stability_audit(cfg, metrics, grid, rank, ierr, column)
      !! Run all configure-time stability checks. Must run AFTER `configure_ocean_metrics` +
      !! `configure_ocean_land_mask` (needs the filled `ocean_metrics_t`), before
      !! `ocean_state_enter_data`. `ierr` present -> `OCEAN_STATUS_ERR_SETUP` on a hard-bound
      !! violation (never `error stop`); warnings only log. Logging is rank-0-only; the ERROR
      !! path fires on every rank.
      type(config_t), intent(in) :: cfg
      type(ocean_metrics_t), intent(in) :: metrics
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: rank
      integer, intent(out), optional :: ierr
      real(wp), intent(in), optional :: column(:, :)
         !! Reference column thickness (m) at T cells, ghosts included: `bt_work%bt_H_ref`
         !! (`b - z_draft` afloat, `0` where grounded). Present => the terrain-following
         !! stiffness check (Check 5) runs; absent => it is skipped.

      real(wp) :: dx_min, dt, dt_therm, nu_h, kappa_h, ah_max
      integer :: i_at, j_at
      logical :: is_x
      logical :: auto_protected

      if (present(ierr)) ierr = OCEAN_STATUS_OK

      dt = cfg%dt_fixed
      nu_h = cfg%ocean%hvisc%nu_h
      kappa_h = cfg%ocean%hdiff%kappa_h
      ah_max = cfg%ocean%hvisc%ah_max

      ! dt_fixed <= 0 => adaptive-CFL dt, not known at configure time.
      if (dt <= 0.0_wp) return

      call ocean_stability_min_cell(metrics, grid, dx_min, i_at, j_at, is_x)
      if (dx_min <= 0.0_wp .or. dx_min == huge(1.0_wp)) return

      ! ---- Check 1: viscous CFL (nu_h*dt/dx_min^2) ----
      auto_protected = cfg%ocean%hvisc%bound_kh .or. cfg%ocean%hvisc%stress_tensor
      if (nu_h > 0.0_wp) then
         block
            real(wp) :: cfl, nu_h_max, dt_max
            cfl = ocean_viscous_cfl_number(nu_h, dt, dx_min)
            if (cfl > VISCOUS_CFL_LIMIT) then
               nu_h_max = ocean_viscous_cfl_max_nu_h(dt, dx_min, VISCOUS_CFL_LIMIT)
               dt_max = ocean_viscous_cfl_max_dt(nu_h, dx_min, VISCOUS_CFL_LIMIT)
               if (auto_protected) then
                  if (rank == 0) then
                     call logger%warning("[ocean.hvisc] nu_h = "//to_string(nu_h)// &
                                         " with dt = "//to_string(dt)//"s gives viscous CFL "// &
                                         to_string(cfl)//" at the smallest cell (dx = "// &
                                         to_string(dx_min/1000.0_wp)//" km, near i="//to_string(i_at)// &
                                         " j="//to_string(j_at)//"); limit is "// &
                                         to_string(VISCOUS_CFL_LIMIT)//" — but bound_kh/stress_tensor "// &
                                         "is enabled, so the runtime per-cell clamp will keep the "// &
                                         "EFFECTIVE viscosity within bound. Informational only.")
                  end if
               else
                  call fail("[ocean.hvisc] nu_h = "//to_string(nu_h)// &
                            " with dt = "//to_string(dt)//"s gives viscous CFL "// &
                            to_string(cfl)//" at the smallest cell (dx = "// &
                            to_string(dx_min/1000.0_wp)//" km, near i="//to_string(i_at)// &
                            " j="//to_string(j_at)//"); limit is "//to_string(VISCOUS_CFL_LIMIT)// &
                            ". Set [ocean.hvisc] bound_kh = true for a per-cell clamp, "// &
                            "or reduce nu_h below "//to_string(nu_h_max)// &
                            ", or reduce dt below "//to_string(dt_max)//"s.", ierr, OCEAN_STATUS_ERR_SETUP)
                  return
               end if
            end if
         end block
      end if

      ! ---- Check 2: tracer diffusive number (kappa_h) ----
      ! Uses the real minimum cell, on any grid type.
      if (kappa_h > 0.0_wp) then
         block
            real(wp) :: dnum
            dt_therm = dt*real(cfg%ocean%vmix%dt_therm_ratio, wp)
            dnum = ocean_diffusive_number(kappa_h, dt_therm, dx_min)
            if (dnum > DIFFUSIVE_NUMBER_LIMIT) then
               call fail("[ocean.hdiff] kappa_h = "//to_string(kappa_h)// &
                         " violates the explicit forward-Euler diffusive stability bound "// &
                         "kappa_h*dt_therm*(1/dx_min^2+1/dy_min^2) <= "// &
                         to_string(DIFFUSIVE_NUMBER_LIMIT)//" (computed "//to_string(dnum)// &
                         " using dt_therm = "//to_string(dt_therm)//"s, dx_min = "// &
                         to_string(dx_min)//"m near i="//to_string(i_at)//" j="//to_string(j_at)// &
                         " — the ACTUAL smallest cell, not nominal dx/dy). Reduce kappa_h "// &
                         "below "//to_string(DIFFUSIVE_NUMBER_LIMIT*dx_min**2/(2.0_wp*dt_therm))// &
                         ", or reduce dt/dt_therm_ratio.", ierr, OCEAN_STATUS_ERR_SETUP)
               return
            end if
            ! diabatic_first = .false.: hdiff runs once per interval with the
            ! FULL tracer dt (no subcycling), so its explicit Laplacian sits
            ! within a factor 2 of the forward-Euler limit well before the
            ! hard bound above (Griffies 1998 sec. on the explicit limit).
            if (.not. cfg%ocean%vmix%diabatic_first .and. cfg%ocean%vmix%dt_therm_ratio > 1 &
                .and. dnum > 0.5_wp*DIFFUSIVE_NUMBER_LIMIT) then
               call logger%warning("[ocean.hdiff] kappa_h = "//to_string(kappa_h)// &
                                   " with diabatic_first=false: the interval-end hdiff takes one "// &
                                   "step of dt_therm = "//to_string(dt_therm)//"s, diffusive number "// &
                                   to_string(dnum)//" is above half the stability limit "// &
                                   to_string(DIFFUSIVE_NUMBER_LIMIT))
            end if
         end block
      end if

      ! ---- Check 3: Munk-layer resolution (WARNING) ----
      if (nu_h > 0.0_wp) then
         block
            real(wp) :: ratio_min, beta_at, dx_at, nu_h_req
            integer :: j_munk, line
            character(len=256) :: messages(MUNK_WARNING_LINE_COUNT)
            call ocean_munk_worst_case(cfg, metrics, grid, nu_h, ratio_min, beta_at, dx_at, j_munk)
            if (ratio_min < MUNK_MIN_CELLS .and. ratio_min < huge(1.0_wp)) then
               nu_h_req = ocean_munk_required_nu_h(beta_at, dx_at, MUNK_MIN_CELLS)
               if (rank == 0) then
                  messages = ocean_munk_warning_lines(nu_h, beta_at, dx_at, ratio_min, j_munk, nu_h_req)
                  do line = 1, size(messages)
                     call logger%warning(trim(messages(line)))
                  end do
               end if
            end if
         end block
      end if

      ! ---- Check 4: ah_max clamping nu_h inert (WARNING) ----
      if (nu_h > 0.0_wp .and. ah_max > 0.0_wp .and. ah_max < nu_h) then
         if (rank == 0) then
            call logger%warning("[ocean.hvisc] ah_max = "//to_string(ah_max)// &
                                " is BELOW nu_h = "//to_string(nu_h)//" — ah_max is a hard CAP on the "// &
                                "per-face viscosity, so the configured nu_h is silently clamped down to "// &
                                "ah_max and never actually applied. Set ah_max >= nu_h (e.g. ah_max = "// &
                                to_string(nu_h)//" or higher).")
         end if
      end if

      ! ---- Check 5: terrain-following stiffness rx0 (WARNING) ----
      ! Geometry only. A sigma-family coordinate divides the COLUMN into nz layers, so a column
      ! contrast across one face offsets the two K-th interfaces by Delta_e ~ rx0*(H_a+H_b) and
      ! the pressure-gradient truncation goes as Delta_e^3 (see SIGMA_STIFFNESS_LIMIT).
      if (present(column)) then
         if (ocean_vcoord_is_terrain_following( &
             parse_vcoord_type(cfg%vcoord_type, VCOORD_SIGMA))) then
            block
               real(wp) :: rx0_max, h_thin, h_thick
               integer :: i_rx, j_rx, n_over, n_face
               logical :: rx_is_x
               call ocean_sigma_stiffness_worst( &
                  size(column, 1), size(column, 2), &
                  grid%nghost + 1, grid%nghost + grid%nx_phys, &
                  grid%nghost + 1, grid%nghost + grid%ny_phys, &
                  column, metrics%wet_T, rx0_max, i_rx, j_rx, rx_is_x, &
                  h_thin, h_thick, n_over, n_face)
               if (rx0_max > SIGMA_STIFFNESS_LIMIT .and. rank == 0) then
                  call logger%warning("Terrain-following stiffness rx0 = "// &
                                      to_string(rx0_max)//" exceeds "// &
                                      to_string(SIGMA_STIFFNESS_LIMIT)//" on the '"// &
                                      trim(adjustl(cfg%vcoord_type))// &
                                      "' vertical coordinate: a "//to_string(h_thin)// &
                                      " m column sits beside a "//to_string(h_thick)// &
                                      " m one across a single "// &
                                      merge("x", "y", rx_is_x)//" face near i="// &
                                      to_string(i_rx)//" j="//to_string(j_rx)//" ("// &
                                      to_string(n_over)//" of "//to_string(n_face)// &
                                      " wet-wet faces are over the bound). The sigma "// &
                                      "pressure-gradient truncation scales as the CUBE of the "// &
                                      "interface offset between neighbouring columns, so this "// &
                                      "is a LARGE spurious force, and a quiescent or long run "// &
                                      "over this geometry will measure it rather than the "// &
                                      "physics. A FORCED, viscous run is normally fine here — a "// &
                                      "constant lateral-viscosity floor arrests a steady spurious "// &
                                      "force rather than integrating it, which is what the shipped "// &
                                      "nu_h = 10000 double-gyre and neverworld2 cases rely on. A "// &
                                      "quiescent, weakly-damped or long spin-up run is NOT: smooth "// &
                                      "the topography to rx0 <= "//to_string(SIGMA_STIFFNESS_LIMIT)// &
                                      " (under an ice shelf, raising [ocean.cavity_dyn] "// &
                                      "h_min_cavity removes the thinnest columns), or use a "// &
                                      "coordinate whose interfaces do not follow the topography. "// &
                                      "Viscosity and a smaller dt DELAY a runaway, they do not "// &
                                      "remove the error.")
               end if
            end block
         end if
      end if

      if (present(ierr)) ierr = OCEAN_STATUS_OK
   end subroutine ocean_stability_audit

end module rdb_ocean_stability_audit
