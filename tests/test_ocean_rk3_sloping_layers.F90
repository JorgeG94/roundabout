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
   integer(c_int), parameter :: BATHY_DEPTH_POSITIVE_DOWN = 1_c_int
   real(wp), parameter :: STAIRCASE(8) = [100.0_wp, 100.0_wp, 250.0_wp, 250.0_wp, &
                                          500.0_wp, 800.0_wp, 1200.0_wp, 1600.0_wp]
   real(wp), parameter :: MAX_DEPTH = 2000.0_wp

contains

   subroutine collect_ocean_rk3_sloping_layers_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("rk3_sloping_layers_stay_bounded", test_rk3), &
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
