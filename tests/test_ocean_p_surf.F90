!! Atmospheric surface-pressure loading / inverse barometer (PR-17). Three properties, two tiers:
!!  (a) SEAM FOLD (unit): `p_surf_update_seam` gives `eta_ib = -p_surf/(rho0 g)` to round-off
!!      with the correct NEGATIVE sign, `eta_seam = eta_ib` (no tide) or `eta_ib + eta_tide`,
!!      at the ~1 cm/hPa magnitude. The positive-sign reference must NOT match.
!!  (b) INVERSE-BAROMETER EQUILIBRIUM (integration): on a closed uniform-density Cartesian
!!      basin, SSH initialised to `eta = eta_ib` is a discrete fixed point. The seam forcing
!!      `-g grad(eta - eta_seam)` cancels to round-off and the flow stays quiescent. The same
!!      p_surf from a FLAT SSH is strongly forced. That contrast is the negative control: the
!!      wrong sign would make the equilibrium loud.
!!  (c) GAUGE INVARIANCE (integration): a uniform p_surf is byte-identical to p_surf = 0. Only
!!      grad(p_surf) is physical.
!!
!! mem:separate: state objects and scratch are `enter_data`'d before the first kernel;
!! `sf%p_surf` is pushed via `sf%enter_data`; read-backs are `update self`. Directives are
!! inert on multicore, so verify device data motion on the GPU build. Single-rank: the halo
!! exchange of `eta_seam` is a no-op here, so a multi-rank-only missing exchange is invisible.
module test_ocean_p_surf
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use ocean_test_metrics, only: make_cartesian_metrics
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_continuity, only: continuity_t
   use rdb_coriolis_adv, only: coriolis_adv_t
   use rdb_eos, only: eos_t
   use rdb_ocean_pressure_force, only: ocean_pressure_force_t
   use rdb_ocean_horizontal_viscosity, only: ocean_horizontal_viscosity_t
   use rdb_ocean_bottom_drag, only: ocean_bottom_drag_t
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   use rdb_ocean_vertical_advection, only: ocean_vertical_advection_t
   use rdb_ocean_hdiff_tracer, only: ocean_hdiff_tracer_t
   use rdb_ocean_vdiff, only: ocean_vdiff_t
   use rdb_ocean_vmix, only: ocean_vmix_t
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t, ocean_surface_flux_set_ice_ground, &
                                     ocean_surface_flux_assemble_p_surf, ocean_surface_flux_ice_load_floating
   use rdb_ocean_dyn, only: ocean_dyn_t, ocean_dyn_step_split
   use rdb_ocean_p_surf, only: ocean_p_surf_t, p_surf_configure, p_surf_update_seam
   use rdb_barotropic_substep, only: barotropic_rigid_ice_coef_impl
   implicit none
   private

   public :: collect_ocean_p_surf_tests

   integer, parameter :: NGHOST = 2
   integer, parameter :: NX_PHYS = 20, NY_PHYS = 20, NZ = 2
   real(wp), parameter :: DX = 50000.0_wp, DY = 50000.0_wp
   real(wp), parameter :: H_TOTAL = 4000.0_wp
   real(wp), parameter :: DT = 300.0_wp
   integer, parameter :: N_INNER = 16
   integer, parameter :: N_STEPS = 20
   real(wp), parameter :: RHO0 = 1035.0_wp
   integer, parameter :: N_RESP = 3               ! steps for the ramp response
   ! Linear ramp: total 2000 Pa (20 hPa) across the physical domain width.
   real(wp), parameter :: GRAD_P = 2000.0_wp/(real(NX_PHYS, wp)*DX)

contains

   subroutine collect_ocean_p_surf_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("psurf_seam_fold", test_seam_fold), &
                  new_unittest("inverse_barometer_response", test_ib_response), &
                  new_unittest("gauge_invariance_uniform_p_surf", test_gauge_invariance), &
                  new_unittest("rigid_ice_coefficient", test_rigid_ice_coefficient), &
                  new_unittest("ice_load_grounded_cap", test_ice_load_grounded_cap)]
   end subroutine collect_ocean_p_surf_tests

   ! ---- (a) unit-level seam fold: sign + magnitude + composition ----
   subroutine test_ice_load_grounded_cap(error)
      !! Grounded ice (`[ocean.psurf] ice_load_min_column`), through the slot's own routines on an 8 x 6
      !! grid: a 50 m sea with an 11.2 m shoal (the year-4 column (279,279) of the 1-degree case) under a
      !! load of 10.25 m of water everywhere, the state the run reached when the column had 6 mm left.
      !! (1) Without the cap the inverse-barometer equilibrium column `H - p_surf/(rho0 g)` of the shoal
      !! is 0.95 m and falls to zero as the load grows (the column drains).  (2) With `h_min = 2 m` the
      !! assembled pressure is `seed + min(load, rho0 g (H - h_min))` exactly: deep cells carry the whole
      !! load, the shoal floats only `H - h_min`, so its equilibrium column never falls below `h_min`.
      !! (3) The floated load the cold start lowers the sea surface by is the same capped load.
      !! (4) The carried `p_ice_load` keeps the full weight.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NXP = 8, NYP = 6, NG = 2
      real(wp), parameter :: RHO0 = 1035.0_wp, GB = 9.81_wp, HMIN = 2.0_wp, LOAD_M = 10.25_wp, SEED = 50.0_wp
      type(hgrid_t) :: grid
      type(ocean_surface_flux_t) :: sf
      real(wp), allocatable :: href(:, :), pf(:, :), p_nocap(:, :)
      integer :: nx, ny, is_, js_
      real(wp) :: col_nocap, col_cap, expect

      call grid%init(NXP, NYP, NG, 1.0e4_wp, 1.0e4_wp)
      nx = grid%nx_total
      ny = grid%ny_total
      is_ = NG + 3
      js_ = NG + 2
      allocate (href(nx, ny), pf(nx, ny))
      href = 50.0_wp
      href(is_, js_) = 11.2_wp
      call sf%init(grid)
      call sf%set_components(grid, .true.)
      sf%p_surf = SEED
      sf%p_surf_seed = SEED
      call sf%set_ice_load(.true.)
      sf%p_ice_load = RHO0*GB*LOAD_M
      call sf%enter_data()
      ! (1) no cap
      call ocean_surface_flux_assemble_p_surf(sf)
      !$omp target update from(sf%p_surf)
      p_nocap = sf%p_surf
      col_nocap = href(is_, js_) - (p_nocap(is_, js_) - SEED)/(RHO0*GB)
      call check(error, abs(col_nocap - (11.2_wp - LOAD_M)) < 1.0e-9_wp .and. col_nocap < HMIN, &
                 "without the cap the shoal's equilibrium column is H - load (0.95 m)")
      if (allocated(error)) return
      ! (2) the cap
      call ocean_surface_flux_set_ice_ground(sf, href, RHO0, GB, HMIN)
      call ocean_surface_flux_assemble_p_surf(sf)
      !$omp target update from(sf%p_surf)
      col_cap = href(is_, js_) - (sf%p_surf(is_, js_) - SEED)/(RHO0*GB)
      expect = SEED + RHO0*GB*(11.2_wp - HMIN)
      call check(error, sf%p_surf(is_, js_) == expect, "the shoal floats rho0 g (H - h_min), exactly")
      if (allocated(error)) return
      call check(error, abs(col_cap - HMIN) < 1.0e-9_wp, "the shoal's equilibrium column is h_min")
      if (allocated(error)) return
      call check(error, sf%p_surf(is_ + 1, js_) == p_nocap(is_ + 1, js_) .and. sf%p_surf(1, 1) == p_nocap(1, 1), &
                 "a deep cell (ghosts included) carries the whole load, bitwise")
      if (allocated(error)) return
      ! (3) the floated load of the cold-start balance
      !$omp target enter data map(alloc: pf)
      call ocean_surface_flux_ice_load_floating(sf, pf)
      !$omp target update from(pf)
      !$omp target exit data map(delete: pf)
      call check(error, pf(is_, js_) == expect - SEED .and. pf(is_ + 1, js_) == RHO0*GB*LOAD_M, &
                 "the cold start lowers the sea surface by the floated load")
      if (allocated(error)) return
      ! (4) the carried weight
      !$omp target update from(sf%p_ice_load)
      call check(error, all(sf%p_ice_load == RHO0*GB*LOAD_M), "p_ice_load keeps the full weight")
      if (allocated(error)) return
      call sf%exit_data()
      call sf%destroy()
   end subroutine test_ice_load_grounded_cap

   subroutine test_rigid_ice_coefficient(error)
      !! The rigid-ice dynamic surface-pressure coefficient (`barotropic_rigid_ice_coef_impl`, MOM6
      !! `USE_RIGID_SEA_ICE` + `DYNAMIC_SURFACE_PRESSURE`) on a 7 x 6 uniform grid, against values
      !! built here from the definition: a face's rigidity `kv_rho (m - m0)^2/(m + m0)` on the lighter
      !! of its two cells above `m0`, the cell's strength `sum(rigidity)/(L^2 dtbt)`, capped at
      !! `cdyn (1 - dtbt^2 S)/(dtbt^2 D)`.  (1) Zero on the outer ring and where no face is rigid.
      !! (2) A light load (strength below the cap) gives the strength.  (3) A heavy load gives the cap.
      !! (4) The 180-degree point reflection of the inputs (the tripolar fold's map of a ghost row onto
      !! its owned mirror) reflects the result bitwise.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 7, NY = 6
      real(wp), parameter :: DXY = 3.0e4_wp, H = 150.0_wp, G = 9.81_wp, BEBT = 0.1_wp, M0 = 100.0_wp
      real(wp), parameter :: KVR = 1.0e9_wp/900.0_wp, RL = 1.0e4_wp, CDYN = 0.9_wp, DTBT = 60.0_wp, F0 = 1.4e-4_wp
      real(wp) :: mass(NX, NY), href(NX, NY), dy_cu(NX + 1, NY), dx_cv(NX, NY + 1), idx_cu(NX + 1, NY)
      real(wp) :: idy_cv(NX, NY + 1), iarea(NX, NY), fc(NX + 1, NY + 1), c(NX, NY), cr(NX, NY)
      real(wp) :: mr(NX, NY), hr(NX, NY), d, s2, cap, eff, strength
      integer :: i, j

      href = H
      dy_cu = DXY
      dx_cv = DXY
      idx_cu = 1.0_wp/DXY
      idy_cv = 1.0_wp/DXY
      iarea = 1.0_wp/(DXY*DXY)
      fc = F0
      ! the light load: 2000 kg/m2 (about 2.2 m of ice) everywhere except one ice-free column
      mass = 2000.0_wp
      mass(2, :) = 0.0_wp
      call coef(mass, href, c)
      d = 4.0_wp*H/(DXY*DXY)
      s2 = 0.5_wp*(1.0_wp + 2.0_wp*BEBT)*G*d + 4.0_wp*F0*F0
      cap = CDYN*(1.0_wp - DTBT*DTBT*s2)/(DTBT*DTBT*d)
      eff = (2000.0_wp - M0)**2/(2000.0_wp + M0)
      strength = 4.0_wp*KVR*eff/(RL*RL*DTBT)
      call check(error, strength < cap, "test premise: the light load sits below the stability cap")
      if (allocated(error)) return
      call check(error, all(c(1, :) == 0.0_wp) .and. all(c(NX, :) == 0.0_wp) .and. all(c(:, 1) == 0.0_wp) &
                 .and. all(c(:, NY) == 0.0_wp), "zero on the outer ring")
      if (allocated(error)) return
      ! cell 2 is ice-free (every face's lighter mass is 0); cell 3 has one face on the ice-free column
      call check(error, all(c(2, 2:NY - 1) == 0.0_wp), "an ice-free cell is not rigid")
      if (allocated(error)) return
      call check(error, abs(c(3, 3) - 0.75_wp*strength/G) <= 1.0e-12_wp*strength/G, &
                 "a face on the ice-free column carries no rigidity")
      if (allocated(error)) return
      call check(error, abs(c(5, 3) - strength/G) <= 1.0e-12_wp*strength/G, "light load: the strength")
      if (allocated(error)) return
      ! the heavy load: 2e6 kg/m2, the cap binds
      mass = 2.0e6_wp
      call coef(mass, href, c)
      call check(error, abs(c(4, 3) - cap/G) <= 1.0e-12_wp*cap/G, "heavy load: the stability cap")
      if (allocated(error)) return
      ! below the rigid mass: nothing
      mass = 0.5_wp*M0
      call coef(mass, href, c)
      call check(error, all(c == 0.0_wp), "a load below the rigid mass is not rigid")
      if (allocated(error)) return
      ! point reflection: an irregular load and depth, reflected, give the reflected coefficient bitwise
      do j = 1, NY
         do i = 1, NX
            mass(i, j) = 500.0_wp + 937.0_wp*mod(3*i + 7*j*j, 11)
            href(i, j) = 40.0_wp + 13.0_wp*mod(5*i*i + j, 9)
         end do
      end do
      do j = 1, NY
         do i = 1, NX
            mr(i, j) = mass(NX + 1 - i, NY + 1 - j)
            hr(i, j) = href(NX + 1 - i, NY + 1 - j)
         end do
      end do
      call coef(mass, href, c)
      call coef(mr, hr, cr)
      call check(error, any(c > 0.0_wp), "the irregular load is rigid somewhere")
      if (allocated(error)) return
      call check(error, all(cr == c(NX:1:-1, NY:1:-1)), "the point reflection of the inputs reflects the result bitwise")
   contains
      subroutine coef(m, hh, cc)
         real(wp), intent(inout) :: m(NX, NY), hh(NX, NY), cc(NX, NY)

         !$omp target enter data map(to: m, hh, dy_cu, dx_cv, idx_cu, idy_cv, iarea, fc) map(alloc: cc)
         call barotropic_rigid_ice_coef_impl(NX, NY, DTBT, G, BEBT, M0, KVR, RL, CDYN, m, hh, dy_cu, dx_cv, idx_cu, &
                                             idy_cv, iarea, fc, cc)
         !$omp target update from(cc)
         !$omp target exit data map(delete: m, hh, dy_cu, dx_cv, idx_cu, idy_cv, iarea, fc, cc)
      end subroutine coef
   end subroutine test_rigid_ice_coefficient

   subroutine test_seam_fold(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_p_surf_t) :: psurf
      integer :: nx, ny, i, j
      real(wp), allocatable :: p_surf(:, :), eta_tide(:, :)
      real(wp) :: g_bt, i_rho0_g, ref, maxdev, maxdev_wrongsign, one_hpa_ib

      call grid%init(NX_PHYS, NY_PHYS, NGHOST, DX, DY)
      nx = grid%nx_total
      ny = grid%ny_total
      g_bt = 9.81_wp
      i_rho0_g = 1.0_wp/(RHO0*g_bt)

      psurf%enable = .true.
      psurf%rho0 = RHO0
      call p_surf_configure(psurf, nx, ny)

      allocate (p_surf(nx, ny), eta_tide(nx, ny))
      do j = 1, ny
         do i = 1, nx
            ! A spatially varying, strictly positive (>=0) surface pressure.
            p_surf(i, j) = 1.0e5_wp + 50.0_wp*real(i, wp) - 30.0_wp*real(j, wp)
            eta_tide(i, j) = 0.001_wp*real(i - j, wp)
         end do
      end do

      call psurf%enter_data()
      !$omp target enter data map(to: p_surf, eta_tide)
      !$omp target update to(p_surf, eta_tide)

      ! --- no tide: eta_seam == eta_ib == -p_surf/(rho0 g) ---
      call p_surf_update_seam(psurf, p_surf, g_bt)
      !$omp target update from(psurf%eta_ib, psurf%eta_seam)
      maxdev = 0.0_wp
      maxdev_wrongsign = 0.0_wp
      do j = 1, ny
         do i = 1, nx
            ref = -p_surf(i, j)*i_rho0_g
            maxdev = max(maxdev, abs(psurf%eta_ib(i, j) - ref))
            ! NEGATIVE CONTROL: the positive-sign (roadmap) reference.
            maxdev_wrongsign = max(maxdev_wrongsign, &
                                   abs(psurf%eta_ib(i, j) - (-ref)))
            maxdev = max(maxdev, abs(psurf%eta_seam(i, j) - psurf%eta_ib(i, j)))
         end do
      end do
      call check(error, maxdev < 1.0e-14_wp, &
                 "eta_ib must equal -p_surf/(rho0*g_bt) and eta_seam==eta_ib")
      if (allocated(error)) then
         call cleanup_fold(psurf, p_surf, eta_tide)
         return
      end if
      ! Teeth: the wrong (positive) sign must be VISIBLY off (p_surf ~ 1e5 Pa
      ! => eta_ib ~ 10 m, so a sign flip is a ~20 m discrepancy).
      call check(error, maxdev_wrongsign > 1.0_wp, &
                 "NEGATIVE CONTROL: +p_surf/(rho0 g) sign must NOT match")
      if (allocated(error)) then
         call cleanup_fold(psurf, p_surf, eta_tide)
         return
      end if

      ! --- ~1 cm per hPa magnitude, explicit ---
      one_hpa_ib = 100.0_wp*i_rho0_g          ! |eta_ib| for 1 hPa = 100 Pa
      call check(error, abs(one_hpa_ib - 0.00985_wp) < 5.0e-5_wp, &
                 "inverse barometer must be ~1 cm (9.85 mm) per hPa")
      if (allocated(error)) then
         call cleanup_fold(psurf, p_surf, eta_tide)
         return
      end if

      ! --- with tide: eta_seam == eta_ib + eta_tide (exact additive) ---
      call p_surf_update_seam(psurf, p_surf, g_bt, eta_tide=eta_tide)
      !$omp target update from(psurf%eta_ib, psurf%eta_seam)
      maxdev = 0.0_wp
      do j = 1, ny
         do i = 1, nx
            ref = psurf%eta_ib(i, j) + eta_tide(i, j)
            maxdev = max(maxdev, abs(psurf%eta_seam(i, j) - ref))
         end do
      end do
      call check(error, maxdev < 1.0e-14_wp, &
                 "eta_seam must equal eta_ib + eta_tide (additive composition)")

      call cleanup_fold(psurf, p_surf, eta_tide)
   end subroutine test_seam_fold

   subroutine cleanup_fold(psurf, p_surf, eta_tide)
      type(ocean_p_surf_t), intent(inout) :: psurf
      real(wp), allocatable, intent(inout) :: p_surf(:, :), eta_tide(:, :)
      !$omp target exit data map(delete: p_surf, eta_tide)
      call psurf%exit_data()
      call psurf%destroy()
      deallocate (p_surf, eta_tide)
   end subroutine cleanup_fold

   ! ---- (b) inverse-barometer response: acceleration = -(1/rho0) grad p ----
   subroutine test_ib_response(error)
      !! From REST under a linear surface-pressure ramp `p_surf = P0 +
      !! GRAD_P*x`, the depth-uniform inverse-barometer acceleration
      !! `a = -(1/rho0) dp/dx` drives the barotropic mode.  Over N_RESP outer
      !! steps from rest (before the SSH adjusts enough to oppose it) the
      !! net velocity impulse is the analytical `u = -N_RESP*dt*GRAD_P/rho0`,
      !! independent of basin geometry (a constant gradient => a uniform
      !! response, no seiche).  Pins the SIGN (a high-pressure gradient drives
      !! flow DOWN-gradient, toward the low) and the 1/rho0 magnitude
      !! end-to-end through the real split solver.  A UNIFORM p_surf control
      !! (zero gradient) must stay at rest — the built-in negative control.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: u_ramp, u_ctrl, u_expect

      call run_ramp(error, grad_p=GRAD_P, mean_u=u_ramp)
      if (allocated(error)) return
      call run_ramp(error, grad_p=0.0_wp, mean_u=u_ctrl)
      if (allocated(error)) return

      u_expect = -real(N_RESP, wp)*DT*GRAD_P/RHO0

      ! Negative control: no pressure GRADIENT => no motion.
      call check(error, abs(u_ctrl) < 1.0e-6_wp, &
                 "uniform p_surf (zero gradient) must not drive flow")
      if (allocated(error)) return
      ! The ramp must drive flow with the CORRECT sign (down-gradient).
      call check(error, u_ramp*u_expect > 0.0_wp .and. abs(u_ramp) > 1.0e-6_wp, &
                 "surface-pressure ramp drove flow the WRONG way (sign error "// &
                 "in the inverse-barometer fold) or not at all")
      if (allocated(error)) return
      ! The 1/rho0 magnitude, end-to-end: the mean response matches the
      ! analytical impulse -N*dt*grad(p)/rho0 to 30%.  The response is
      ! slightly BELOW the free impulse (the SSH's early back-reaction
      ! opposes the forcing over N_RESP steps); the bound still rejects any
      ! gross error (a wrong sign is 100% off, a missing 1/rho0 is ~rho0 x).
      call check(error, abs(u_ramp - u_expect) < 0.30_wp*abs(u_expect), &
                 "inverse-barometer response magnitude != -dt*grad(p)/rho0")
   end subroutine test_ib_response

   ! ---- (c) uniform p_surf is byte-for-byte identical to p_surf = 0 ----
   subroutine test_gauge_invariance(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: eta_u(:, :), u_u(:, :, :), v_u(:, :, :)
      real(wp), allocatable :: eta_0(:, :), u_0(:, :, :), v_0(:, :, :)
      real(wp) :: dmax

      call run_uniform(error, p_const=5.0e4_wp, eta_out=eta_u, u_out=u_u, v_out=v_u)
      if (allocated(error)) return
      call run_uniform(error, p_const=0.0_wp, eta_out=eta_0, u_out=u_0, v_out=v_0)
      if (allocated(error)) return

      dmax = maxval(abs(eta_u - eta_0))
      dmax = max(dmax, maxval(abs(u_u - u_0)))
      dmax = max(dmax, maxval(abs(v_u - v_0)))
      call check(error, dmax == 0.0_wp, &
                 "a spatially UNIFORM p_surf must be byte-for-byte identical "// &
                 "to p_surf = 0 (gauge invariance: only grad(p_surf) is physical)")

      deallocate (eta_u, u_u, v_u, eta_0, u_0, v_0)
   end subroutine test_gauge_invariance

   ! ============================================================
   ! Linear-ramp response driver.
   ! ============================================================
   subroutine run_ramp(error, grad_p, mean_u)
      !! Cartesian basin at REST, uniform density, no Coriolis, with a
      !! linear surface-pressure ramp `p_surf = P0 + grad_p*(x - x0)`.
      !! Integrates N_RESP outer steps and returns the mean signed interior
      !! `u_face_x_layer` — the barotropic response to the depth-uniform
      !! inverse-barometer acceleration.
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: grad_p
      real(wp), intent(out) :: mean_u
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(continuity_t) :: ct
      type(coriolis_adv_t) :: cor
      type(ocean_pressure_force_t) :: pgf
      type(ocean_horizontal_viscosity_t) :: hv
      type(ocean_bottom_drag_t) :: bd
      type(ocean_surface_stress_t) :: ss
      type(ocean_vertical_advection_t) :: va
      type(ocean_hdiff_tracer_t) :: hd
      type(ocean_vdiff_t) :: vd
      type(ocean_vmix_t) :: vmix
      type(eos_t) :: eos
      type(ocean_dyn_t) :: dyn
      type(ocean_surface_flux_t) :: sf
      type(ocean_p_surf_t) :: psurf
      integer :: nx, ny, i, j, k, step, i0, ni
      real(wp) :: usum

      call grid%init(NX_PHYS, NY_PHYS, NGHOST, DX, DY)
      nx = grid%nx_total
      ny = grid%ny_total
      i0 = grid%nghost + NX_PHYS/2
      call make_cartesian_metrics(metrics, grid)

      ms%nz_ml = NZ
      call ms%init(grid)
      call ct%init(grid, nz_ml=NZ)
      cor%f_0 = 0.0_wp                     ! no Coriolis: clean 1-D response
      call cor%init(grid, nz_ml=NZ)
      call pgf%init(grid, nz_ml=NZ)
      call hv%init(grid, nz_ml=NZ)
      call bd%init(grid, nz_ml=NZ)
      call ss%init(grid, nz_ml=NZ)
      call va%init(grid, nz_ml=NZ)
      call hd%init(grid, nz_ml=NZ)
      call vd%init(grid, nz_ml=NZ)
      call vmix%init(grid, nz_ml=NZ)
      call eos%init(grid)
      call dyn%init(grid, nz_ml=NZ)
      dyn%bt_work%bt_H_ref = H_TOTAL

      ! Linear surface-pressure ramp in x (p0 arbitrary; only the constant
      ! gradient is physical).  Strictly positive => a valid load.
      call sf%init(grid)
      call sf%set_components(grid, .true.)
      do j = 1, ny
         do i = 1, nx
            sf%p_surf(i, j) = 1.0e5_wp + grad_p*real(i - i0, wp)*DX
         end do
      end do

      ! Uniform density, uniform S/T, flat SSH, at REST.
      ms%u_face_x_layer = 0.0_wp
      ms%v_face_y_layer = 0.0_wp
      do k = 1, NZ
         ms%h_layer(:, :, k) = H_TOTAL/real(NZ, wp)
         ms%tracers(ms%idx_salinity)%c(:, :, k) = eos%S_ref*(H_TOTAL/real(NZ, wp))
         ms%tracers(ms%idx_temperature)%c(:, :, k) = eos%T_ref*(H_TOTAL/real(NZ, wp))
      end do

      psurf%enable = .true.
      psurf%rho0 = eos%rho0
      call p_surf_configure(psurf, nx, ny)

      !$omp target enter data map(to: ms, ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn, sf, psurf)
      call ms%enter_data()
      call ct%enter_data()
      call cor%enter_data()
      call pgf%enter_data()
      call hv%enter_data()
      call bd%enter_data()
      call ss%enter_data()
      call va%enter_data()
      call hd%enter_data()
      call vd%enter_data()
      call vmix%enter_data()
      call dyn%enter_data()
      call sf%enter_data()          ! maps + update device p_surf*
      call psurf%enter_data()

      do step = 1, N_RESP
         call ocean_dyn_step_split(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
                                   va, hd, vd, vmix, ms, DT, N_INNER, &
                                   sf=sf, psurf=psurf)
      end do

      !$omp target update from(ms%u_face_x_layer)
      ! Mean signed u over interior u-faces (away from the walls).
      usum = 0.0_wp
      ni = 0
      do k = 1, NZ
         do j = grid%nghost + 2, grid%nghost + NY_PHYS - 1
            do i = grid%nghost + 2, grid%nghost + NX_PHYS - 1
               usum = usum + ms%u_face_x_layer(i, j, k)
               ni = ni + 1
            end do
         end do
      end do
      mean_u = usum/real(max(ni, 1), wp)

      call sf%exit_data()
      call psurf%exit_data()
      call dyn%exit_data()
      call vmix%exit_data()
      call vd%exit_data()
      call hd%exit_data()
      call va%exit_data()
      call ss%exit_data()
      call bd%exit_data()
      call hv%exit_data()
      call pgf%exit_data()
      call cor%exit_data()
      call ct%exit_data()
      call ms%exit_data()
      !$omp target exit data map(delete: ms, ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn, sf, psurf)
      call metrics%exit_data()
      !$omp target exit data map(delete: metrics)

      call check(error, mean_u == mean_u, "mean_u is NaN")

      call psurf%destroy()
      call sf%destroy()
      call dyn%destroy()
      call eos%destroy()
      call vmix%destroy()
      call vd%destroy()
      call hd%destroy()
      call va%destroy()
      call ss%destroy()
      call bd%destroy()
      call hv%destroy()
      call pgf%destroy()
      call cor%destroy()
      call ct%destroy()
      call ms%destroy()
   end subroutine run_ramp

   subroutine run_uniform(error, p_const, eta_out, u_out, v_out)
      !! Same basin but a UNIFORM p_surf = p_const and a non-trivial IC
      !! (a tilted SSH + a sinusoidal velocity), integrated N_STEPS.  Returns
      !! the final barotropic SSH + layer velocities for a byte comparison.
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: p_const
      real(wp), allocatable, intent(out) :: eta_out(:, :), u_out(:, :, :), v_out(:, :, :)
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(continuity_t) :: ct
      type(coriolis_adv_t) :: cor
      type(ocean_pressure_force_t) :: pgf
      type(ocean_horizontal_viscosity_t) :: hv
      type(ocean_bottom_drag_t) :: bd
      type(ocean_surface_stress_t) :: ss
      type(ocean_vertical_advection_t) :: va
      type(ocean_hdiff_tracer_t) :: hd
      type(ocean_vdiff_t) :: vd
      type(ocean_vmix_t) :: vmix
      type(eos_t) :: eos
      type(ocean_dyn_t) :: dyn
      type(ocean_surface_flux_t) :: sf
      type(ocean_p_surf_t) :: psurf
      integer :: nx, ny, i, j, k, step
      real(wp) :: tilt

      call grid%init(NX_PHYS, NY_PHYS, NGHOST, DX, DY)
      nx = grid%nx_total
      ny = grid%ny_total
      call make_cartesian_metrics(metrics, grid)

      ms%nz_ml = NZ
      call ms%init(grid)
      call ct%init(grid, nz_ml=NZ)
      cor%f_0 = 1.0e-4_wp
      call cor%init(grid, nz_ml=NZ)
      call pgf%init(grid, nz_ml=NZ)
      call hv%init(grid, nz_ml=NZ)
      call bd%init(grid, nz_ml=NZ)
      call ss%init(grid, nz_ml=NZ)
      call va%init(grid, nz_ml=NZ)
      call hd%init(grid, nz_ml=NZ)
      call vd%init(grid, nz_ml=NZ)
      call vmix%init(grid, nz_ml=NZ)
      call eos%init(grid)
      call dyn%init(grid, nz_ml=NZ)
      dyn%bt_work%bt_H_ref = H_TOTAL

      call sf%init(grid)
      call sf%set_components(grid, .true.)
      sf%p_surf = p_const

      ! Non-trivial IC: a gently tilted SSH + a sinusoidal u so the run is
      ! dynamically active (a trivial rest state could hide a leak).
      do k = 1, NZ
         do j = 1, ny
            do i = 1, nx
               tilt = 0.05_wp*real(i - nx/2, wp)/real(nx, wp)
               ms%h_layer(i, j, k) = (H_TOTAL + tilt)/real(NZ, wp)
               ms%tracers(ms%idx_salinity)%c(i, j, k) = &
                  eos%S_ref
               ms%tracers(ms%idx_temperature)%c(i, j, k) = &
                  eos%T_ref
               ms%u_face_x_layer(i, j, k) = &
                  0.02_wp*sin(2.0_wp*acos(-1.0_wp)*real(j, wp)/real(ny, wp))
               ms%v_face_y_layer(i, j, k) = 0.0_wp
            end do
         end do
      end do

      psurf%enable = .true.
      psurf%rho0 = eos%rho0
      call p_surf_configure(psurf, nx, ny)

      !$omp target enter data map(to: ms, ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn, sf, psurf)
      call ms%enter_data()
      call ct%enter_data()
      call cor%enter_data()
      call pgf%enter_data()
      call hv%enter_data()
      call bd%enter_data()
      call ss%enter_data()
      call va%enter_data()
      call hd%enter_data()
      call vd%enter_data()
      call vmix%enter_data()
      call dyn%enter_data()
      call sf%enter_data()
      call psurf%enter_data()

      do step = 1, N_STEPS
         call ocean_dyn_step_split(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
                                   va, hd, vd, vmix, ms, DT, N_INNER, &
                                   sf=sf, psurf=psurf)
      end do

      !$omp target update from(ms%u_face_x_layer, ms%v_face_y_layer, dyn%bt_work%bt_eta)
      ! C-grid faces are staggered (u has nx+1 in dim 1, v has ny+1 in
      ! dim 2), so take the arrays' own shapes via source-only allocation.
      allocate (eta_out, source=dyn%bt_work%bt_eta)
      allocate (u_out, source=ms%u_face_x_layer)
      allocate (v_out, source=ms%v_face_y_layer)

      call sf%exit_data()
      call psurf%exit_data()
      call dyn%exit_data()
      call vmix%exit_data()
      call vd%exit_data()
      call hd%exit_data()
      call va%exit_data()
      call ss%exit_data()
      call bd%exit_data()
      call hv%exit_data()
      call pgf%exit_data()
      call cor%exit_data()
      call ct%exit_data()
      call ms%exit_data()
      !$omp target exit data map(delete: ms, ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn, sf, psurf)
      call metrics%exit_data()
      !$omp target exit data map(delete: metrics)

      call check(error, all(eta_out == eta_out), "eta_out is NaN")

      call psurf%destroy()
      call sf%destroy()
      call dyn%destroy()
      call eos%destroy()
      call vmix%destroy()
      call vd%destroy()
      call hd%destroy()
      call va%destroy()
      call ss%destroy()
      call bd%destroy()
      call hv%destroy()
      call pgf%destroy()
      call cor%destroy()
      call ct%destroy()
      call ms%destroy()
   end subroutine run_uniform

end module test_ocean_p_surf
