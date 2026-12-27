!! `rk3` on sloping layers whose temperature varies along the layer.
!!
!! On a terrain-following stack over a staircase shelf, a depth-dependent
!! temperature varies along each layer, so a wave there gets part of its
!! restoring force from the temperature the flow carries.  If T and S stayed
!! at their start-of-step values through the three stages, that part would be
!! stepped forward Euler, which amplifies by about theta**2/4 per step, and
!! the third-order gain of the thickness would not help.  `rk3` therefore
!! carries T and S through its stages (`split_stage_t%carry_density`).
!!
!! The case: linear T(z) and S(z), which `fv_mom6` balances exactly, plus a
!! 1 cm/s velocity noise; no friction, mixing or forcing.  The kinetic energy
!! grows slowly even so: advection along the slopes disturbs the balanced
!! profile.  That growth is spatial: all three schemes reach 1.60e-3 to
!! 1.64e-3 m2/s2 at day 30 with dt = 450 s.  The test therefore compares with
!! that value at eight times the step, dt = 3600 s: `rk3` gives 1.14e-3, with
!! T and S held fixed 4.0e-3, and `ssp_rk2`, which must be refused, 1.8e-2.
!!
!! Suspended ice sets the density too (`rdb_ocean_density_salinity`).  Water of
!! uniform salinity with crystals must move exactly as water without them whose
!! salinity is the density salinity, so the stages must carry the crystals.
module test_ocean_rk3_sloping_layers
   use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double, c_null_ptr, c_f_pointer
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: output_unit
   use rdb_constants, only: wp
   use rdb_ocean_api, only: rdb_ocean_create_pending, rdb_ocean_stage_bathymetry, &
                            rdb_ocean_stage_u, rdb_ocean_stage_v, &
                            rdb_ocean_create_finalize, rdb_ocean_step, &
                            rdb_ocean_destroy, rdb_ocean_refresh_host, &
                            rdb_ocean_get_grid_info, rdb_ocean_get_h_layer_ptr, &
                            rdb_ocean_get_wet_t_ptr, &
                            rdb_ocean_get_u_face_x_layer_ptr, &
                            rdb_ocean_get_v_face_y_layer_ptr
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_grid, only: hgrid_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_density_salinity, only: density_salinity_configure, density_salinity_cleanup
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
   use rdb_ocean_vcoord, only: ocean_vcoord_t, VCOORD_LAGRANGIAN
   use rdb_ocean_dyn, only: ocean_dyn_t, ocean_dyn_step_split, SPLIT_SCHEME_RK3
   use testdrive, only: error_type, check, new_unittest, unittest_type
   implicit none
   private

   public :: collect_ocean_rk3_sloping_layers_tests

   integer, parameter :: NXP = 24, NYP = 16, NZ = 10
   integer, parameter :: N_STEPS = 720
      !! 30 days.
   real(wp), parameter :: KE_SMALL_DT = 1.6e-3_wp
      !! Mean kinetic energy (m2/s2) then, in the limit of small dt.
   real(wp), parameter :: MARGIN = 0.5_wp*KE_SMALL_DT
   integer, parameter :: ICE_ON = 1, ICE_BAKED = 2, ICE_PASSIVE = 3
      !! Crystals lighten the water; their effect put into the salinity instead;
      !! crystals that density ignores.
   integer(c_int), parameter :: BATHY_DEPTH_POSITIVE_DOWN = 1_c_int
   real(wp), parameter :: STAIRCASE(8) = [100.0_wp, 100.0_wp, 250.0_wp, 250.0_wp, &
                                          500.0_wp, 800.0_wp, 1200.0_wp, 1600.0_wp]
   real(wp), parameter :: MAX_DEPTH = 2000.0_wp

contains

   subroutine collect_ocean_rk3_sloping_layers_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("rk3_sloping_layers_stay_bounded", test_rk3), &
                  new_unittest("rk3_carries_suspended_ice", test_rk3_crystals), &
                  new_unittest("ab3_sloping_layers_stay_bounded", test_ab3) &
                  ]
   end subroutine collect_ocean_rk3_sloping_layers_tests

   pure function staircase_depth() result(b)
      !! `compat_matrix.bathymetry()`: rows south (j=1) to north; columns
      !! i = 9..16 sit one row further south (an along-shelf offset, so the
      !! steps face both x and y); a 3 x 2 island at i = 11..13, j = 10..11.
      real(c_double) :: b(NXP, NYP)
      integer :: i, j, js
      do j = 1, NYP
         do i = 1, NXP
            js = j - 1
            if (i >= 9 .and. i <= 16) js = js - 1
            if (js < 0) then
               b(i, j) = STAIRCASE(1)
            else if (js < size(STAIRCASE)) then
               b(i, j) = STAIRCASE(js + 1)
            else
               b(i, j) = MAX_DEPTH
            end if
            if (i >= 11 .and. i <= 13 .and. j >= 10 .and. j <= 11) b(i, j) = 0.0_wp
         end do
      end do
   end function staircase_depth

   function slope_nml(scheme) result(nml)
      character(len=*), intent(in) :: scheme
      character(len=:), allocatable :: nml
      character(len=1), parameter :: nl = new_line("a")
      nml = "[sim]"//nl// &
            'sim_type = "ocean"'//nl// &
            "[grid]"//nl// &
            "nx = 24"//nl// &
            "ny = 16"//nl// &
            "dx = 20000.0"//nl// &
            "dy = 20000.0"//nl// &
            "nghost = 4"//nl// &
            "[nonhydrostatic]"//nl// &
            "nz_layers = 10"//nl// &
            "[time]"//nl// &
            "t_end = 1.0e9"//nl// &
            "dt_fixed = 3600.0"//nl// &
            "[physics]"//nl// &
            "coriolis_f = 1.0e-4"//nl// &
            "wind_stress_x = 0.0"//nl// &
            "wind_stress_y = 0.0"//nl// &
            "[tracer]"//nl// &
            "initial_temperature = 9.0"//nl// &
            "initial_salinity = 34.8"//nl// &
            "[ocean.topo]"//nl// &
            'topo_config = "flat"'//nl// &
            "max_depth = 2000.0"//nl// &
            'wind_config = "constant"'//nl// &
            "coriolis_beta = 2.0e-11"//nl// &
            "coriolis_y_ref = 160000.0"//nl// &
            "[ocean.thermo]"//nl// &
            "enable_thermodynamics = true"//nl// &
            "[ocean.zinit]"//nl// &
            "enable = true"//nl// &
            'source = "linear"'//nl// &
            "lin_t_ref = 16.0"//nl// &
            "lin_dt_dz = 6.5e-3"//nl// &
            "lin_s_ref = 34.6"//nl// &
            "lin_ds_dz = -2.0e-4"//nl// &
            "[ocean.eos]"//nl// &
            'eos = "wright"'//nl// &
            "[ocean.pgf]"//nl// &
            'form = "fv_mom6"'//nl// &
            "[ocean.coriolis]"//nl// &
            'form = "sadourny_energy"'//nl// &
            "[ocean.hvisc]"//nl// &
            "nu_h = 0.0"//nl// &
            "[ocean.bdrag]"//nl// &
            "cd = 0.0"//nl// &
            "[ocean.vmix]"//nl// &
            "use_closure = false"//nl// &
            "use_kpp = false"//nl// &
            "[ocean.bt]"//nl// &
            "auto_n_inner = true"//nl// &
            'split_scheme = "'//scheme//'"'//nl// &
            "[vcoord]"//nl// &
            'vcoord_type = "sigma"'//nl// &
            "[ocean.diag]"//nl// &
            "enabled = false"//nl// &
            "[output]"//nl// &
            "output_to_file = false"//nl
   end function slope_nml

   subroutine layer_ke(handle, ke, finite)
      !! Thickness-weighted mean kinetic energy (m^2/s^2) over the wet
      !! physical cells, from face velocities averaged to cell centres.
      type(c_ptr), intent(in) :: handle
      real(wp), intent(out) :: ke
      logical, intent(out) :: finite
      type(c_ptr) :: ptr
      integer(c_int) :: status, nx_p, ny_p, nz_p, ng, nx, ny, nz, gen
      real(wp), pointer :: h(:, :, :), u(:, :, :), v(:, :, :), wet(:, :)
      real(wp) :: uc, vc, num, den
      integer :: i, j, k

      status = rdb_ocean_refresh_host(handle)
      status = rdb_ocean_get_grid_info(handle, nx_p, ny_p, nz_p, ng)
      status = rdb_ocean_get_h_layer_ptr(handle, ptr, nx, ny, nz, gen)
      call c_f_pointer(ptr, h, [nx, ny, nz])
      status = rdb_ocean_get_u_face_x_layer_ptr(handle, ptr, nx, ny, nz, gen)
      call c_f_pointer(ptr, u, [nx, ny, nz])
      status = rdb_ocean_get_v_face_y_layer_ptr(handle, ptr, nx, ny, nz, gen)
      call c_f_pointer(ptr, v, [nx, ny, nz])
      status = rdb_ocean_get_wet_t_ptr(handle, ptr, nx, ny, gen)
      call c_f_pointer(ptr, wet, [nx, ny])

      num = 0.0_wp
      den = 0.0_wp
      do k = 1, nz_p
         do j = ng + 1, ng + ny_p
            do i = ng + 1, ng + nx_p
               if (wet(i, j) <= 0.5_wp) cycle
               uc = 0.5_wp*(u(i, j, k) + u(i + 1, j, k))
               vc = 0.5_wp*(v(i, j, k) + v(i, j + 1, k))
               num = num + 0.5_wp*h(i, j, k)*(uc*uc + vc*vc)
               den = den + h(i, j, k)
            end do
         end do
      end do
      ke = num/max(den, tiny(1.0_wp))
      finite = ieee_is_finite(ke) .and. ieee_is_finite(num)
   end subroutine layer_ke

   subroutine seed_noise(u, v)
      !! A different velocity of up to 1 cm/s on every face, so that all
      !! waves the grid carries are present.
      real(c_double), intent(out) :: u(NXP + 1, NYP, NZ), v(NXP, NYP + 1, NZ)
      integer :: i, j, k
      do k = 1, NZ
         do j = 1, NYP + 1
            do i = 1, NXP + 1
               if (j <= NYP) u(i, j, k) = 0.01_c_double*sin(real(37*i + 101*j + 59*k, c_double))
               if (i <= NXP) v(i, j, k) = 0.01_c_double*sin(real(83*i + 23*j + 131*k, c_double))
            end do
         end do
      end do
   end subroutine seed_noise

   subroutine run_slope(error, scheme, ke)
      !! Kinetic energy at day 30.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: scheme
      real(wp), intent(out) :: ke
      type(c_ptr) :: handle
      integer(c_int) :: status
      character(len=:), allocatable :: nml
      real(c_double) :: bathy(NXP, NYP), u(NXP + 1, NYP, NZ), v(NXP, NYP + 1, NZ)
      logical :: finite

      ke = huge(1.0_wp)
      nml = slope_nml(scheme)
      bathy = staircase_depth()
      handle = c_null_ptr
      status = rdb_ocean_create_pending(nml, len(nml, kind=c_int), handle)
      call check(error, status == OCEAN_STATUS_OK, scheme//": create_pending")
      if (allocated(error)) return

      body: block
         status = rdb_ocean_stage_bathymetry(handle, bathy, int(NXP, c_int), int(NYP, c_int), &
                                             BATHY_DEPTH_POSITIVE_DOWN)
         call check(error, status == OCEAN_STATUS_OK, scheme//": stage_bathymetry")
         if (allocated(error)) exit body
         call seed_noise(u, v)
         status = rdb_ocean_stage_u(handle, u, int(NXP + 1, c_int), int(NYP, c_int), int(NZ, c_int))
         call check(error, status == OCEAN_STATUS_OK, scheme//": stage_u")
         if (allocated(error)) exit body
         status = rdb_ocean_stage_v(handle, v, int(NXP, c_int), int(NYP + 1, c_int), int(NZ, c_int))
         call check(error, status == OCEAN_STATUS_OK, scheme//": stage_v")
         if (allocated(error)) exit body
         status = rdb_ocean_create_finalize(handle)
         call check(error, status == OCEAN_STATUS_OK, scheme//": create_finalize")
         if (allocated(error)) exit body

         status = rdb_ocean_step(handle, int(N_STEPS, c_int))
         call check(error, status == OCEAN_STATUS_OK, scheme//": did not reach day 30")
         if (allocated(error)) exit body
         call layer_ke(handle, ke, finite)
         write (output_unit, '("  [slope] ", a, ": KE at day 30 ", es10.3)') scheme, ke
         call check(error, finite, scheme//": the state is not finite")
      end block body
      status = rdb_ocean_destroy(handle)
   end subroutine run_slope

   subroutine test_rk3(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: ke
      call run_slope(error, "rk3", ke)
      if (allocated(error)) return
      call check(error, abs(ke - KE_SMALL_DT) <= MARGIN, &
                 "rk3 at dt = 3600 s is off its small-dt energy: are T and S held fixed through the stages?")
      if (allocated(error)) return
      call run_slope(error, "ssp_rk2", ke)
      if (allocated(error)) return
      call check(error, abs(ke - KE_SMALL_DT) > MARGIN, "the bound also accepts ssp_rk2")
   end subroutine test_rk3

   subroutine run_crystals(scheme, mode, u, h)
      !! Forty steps of 20 min in a closed basin whose layers start level, with
      !! a density that varies along them.  Returns velocity and thickness.
      integer, intent(in) :: scheme, mode
      real(wp), allocatable, intent(out) :: u(:, :, :), h(:, :, :)
      real(wp), parameter :: S0 = 30.0_wp, C_MAX = 2.0e-3_wp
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
      type(ocean_vcoord_t) :: vc
      real(wp) :: g_ice
      integer :: i, j, k, idx, step
      integer, parameter :: N_LAYERS = 4

      call grid%init(12, 8, 3, 5000.0_wp, 5000.0_wp)
      ms%nz_ml = N_LAYERS
      call ms%init(grid)
      call ms%register_passive_tracer(grid, "frazil", "kg/kg", "Suspended ice", idx)
      call ct%init(grid, nz_ml=N_LAYERS)
      call cor%init(grid, nz_ml=N_LAYERS)
      call pgf%init(grid, nz_ml=N_LAYERS)
      call hv%init(grid, nz_ml=N_LAYERS)
      call bd%init(grid, nz_ml=N_LAYERS)
      call ss%init(grid, nz_ml=N_LAYERS)
      call va%init(grid, nz_ml=N_LAYERS)
      call hd%init(grid, nz_ml=N_LAYERS)
      call vd%init(grid, nz_ml=N_LAYERS)
      call vmix%init(grid, nz_ml=N_LAYERS)
      call eos%init(grid)
      call dyn%init(grid, nz_ml=N_LAYERS)
      call vc%init(grid, nz_ml=N_LAYERS)
      vc%coord_type = VCOORD_LAGRANGIAN
      eos%beta_S = 0.78_wp
      dyn%split_scheme = scheme
      vmix%use_closure = .false.
      vmix%use_kpp = .false.
      call ss%set_wind_stress_const(0.0_wp, 0.0_wp)
      call density_salinity_configure(ms, idx, eos, 917.0_wp)
      g_ice = ms%buoyant_ice_g0 + ms%buoyant_ice_g1*S0
      if (mode /= ICE_ON) ms%idx_buoyant_ice = 0

      ms%h_layer = 50.0_wp
      ms%tracers(ms%idx_temperature)%c = -1.0_wp
      ms%tracers(ms%idx_salinity)%c = S0
      do k = 1, N_LAYERS
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total
               ms%tracers(idx)%c(i, j, k) = C_MAX*(real(k, wp) + sin(0.7_wp*real(i, wp))*cos(0.5_wp*real(j, wp)))
            end do
         end do
      end do
      if (mode == ICE_BAKED) ms%tracers(ms%idx_salinity)%c = S0 - g_ice*ms%tracers(idx)%c
      dyn%bt_work%bt_H_ref = 50.0_wp*real(N_LAYERS, wp)

      call make_cartesian_metrics(metrics, grid, solid_walls=.true.)
      !$acc enter data copyin(ms, ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn)
      call ms%enter_data(); call ct%enter_data(); call cor%enter_data()
      call pgf%enter_data(); call hv%enter_data(); call bd%enter_data()
      call ss%enter_data(); call va%enter_data(); call hd%enter_data()
      call vd%enter_data(); call vmix%enter_data(); call dyn%enter_data()
      call vc%enter_data()
      do step = 1, 40
         call ocean_dyn_step_split(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
                                   va, hd, vd, vmix, ms, 1200.0_wp, 24, vcoord=vc)
      end do
      !$acc update self(ms%h_layer, ms%u_face_x_layer)
      u = ms%u_face_x_layer
      h = ms%h_layer
      call density_salinity_cleanup()
      call vc%exit_data()
      call dyn%exit_data(); call vmix%exit_data(); call vd%exit_data()
      call hd%exit_data(); call va%exit_data(); call ss%exit_data()
      call bd%exit_data(); call hv%exit_data(); call pgf%exit_data()
      call cor%exit_data(); call ct%exit_data(); call ms%exit_data()
      !$acc exit data delete(ms, ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn)
      call destroy_cartesian_metrics(metrics)
      call ms%destroy()
   end subroutine run_crystals

   subroutine check_crystals(error, scheme, name)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: scheme
      character(len=*), intent(in) :: name
      real(wp), parameter :: TOL = sqrt(epsilon(1.0_wp))
      real(wp), allocatable :: u_ice(:, :, :), h_ice(:, :, :), u_ref(:, :, :), h_ref(:, :, :), &
                               u_off(:, :, :), h_off(:, :, :)
      real(wp) :: scale, dev, dev_off

      call run_crystals(scheme, ICE_ON, u_ice, h_ice)
      call run_crystals(scheme, ICE_BAKED, u_ref, h_ref)
      call run_crystals(scheme, ICE_PASSIVE, u_off, h_off)
      scale = maxval(abs(u_ref))
      dev = maxval(abs(u_ice - u_ref))/scale
      dev_off = maxval(abs(u_off - u_ref))/scale
      write (output_unit, '("  [crystals] ", a, ": max u ", es10.3, "  relative difference ", es10.3, "  passive ", es10.3)') &
         name, scale, dev, dev_off
      call check(error, all(ieee_is_finite(u_ice)) .and. all(ieee_is_finite(h_ice)), name//": crystals: not finite")
      if (allocated(error)) return
      call check(error, dev_off > 0.1_wp, name//": the crystals do not matter in this case")
      if (allocated(error)) return
      call check(error, dev <= TOL, name//": crystals and the same density from salt move the water differently")
   end subroutine check_crystals

   subroutine test_rk3_crystals(error)
      type(error_type), allocatable, intent(out) :: error
      call check_crystals(error, SPLIT_SCHEME_RK3, "rk3")
   end subroutine test_rk3_crystals

   subroutine test_ab3(error)
      !! `ab3` steps T and S with the new velocity, like the thickness, so the
      !! density part of the restoring force stays neutral too.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: ke
      call run_slope(error, "ab3", ke)
      if (allocated(error)) return
      call check(error, abs(ke - KE_SMALL_DT) <= MARGIN, "ab3 at dt = 3600 s is off its small-dt energy")
   end subroutine test_ab3

end module test_ocean_rk3_sloping_layers
