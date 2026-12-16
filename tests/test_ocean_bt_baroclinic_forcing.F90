!! THE BAROCLINIC FORCING OF THE BAROTROPIC MODE: a horizontal density
!! gradient at rest, with a flat free surface, accelerates the depth mean
!! at `-(g H / 2 rho_0) d(rho)/dx` — and the split solver must deliver it.
module test_ocean_bt_baroclinic_forcing
   !! ### The defect this gates
   !!
   !! A split solver that freezes `F_bt_fast = F_bt - <PGF>_h`, which removes the whole depth
   !! mean of the layer PGF. That holds only for a barotropic pressure field. A sloping density
   !! field has a depth-mean PGF of its own (the bottom-pressure gradient, whose curl over
   !! topography is JEBAR), and `apply_bt_correction` then removed it from the layers too. The
   !! baroclinic-shear and flat-bottom rest tests passed regardless.
   !!
   !! The fix follows MOM6: the full PFu stays in the barotropic forcing, and the barotropic loop
   !! sees only the anomaly about the free surface the slow PGF was built on (`[ocean.bt]
   !! bc_pgf_forcing`, default on; see `set_fast_forcing_eta_pf`).
   !!
   !! ### The case and the analytic answer
   !!
   !! Flat-bottomed (H = 1000 m) periodic re-entrant channel, walled in y, f = 0, no wind, drag or
   !! viscosity, at rest with `eta = 0`. `T = T_ref + dT*cos(2 pi x/L)` is uniform in depth, so the
   !! density anomaly is the same in every layer. The depth-mean acceleration at t = 0 is
   !!
   !!     dU/dt = -(g H / (2 rho_0)) d(rho')/dx
   !!
   !! evaluated on the model's discrete `rho_layer`. After one step `dt` the depth-mean face
   !! velocity is `a*dt`, less the free-surface feedback: a relative `(c*k*dt)^2/4`, where
   !! `c = sqrt(gH)` and `k = 2 pi/L`. The asserted tolerance is `(c*k*dt)^2 + 1e-3`. The legacy
   !! split gives a ratio of zero, which is kept as the control.
   use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double, c_null_ptr, c_f_pointer
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, GRAVITY
   use rdb_ocean_api, only: rdb_ocean_create_from_string, rdb_ocean_step, &
                            rdb_ocean_destroy, rdb_ocean_refresh_host, &
                            rdb_ocean_get_h_layer_ptr, rdb_ocean_get_u_face_x_layer_ptr, &
                            rdb_ocean_get_rho_layer_ptr, rdb_ocean_get_grid_info, &
                            rdb_ocean_set_tracer
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   implicit none
   private

   public :: collect_ocean_bt_baroclinic_forcing_tests

   integer, parameter :: NX_PHYS = 32
   real(wp), parameter :: DXY = 31250.0_wp
      !! Channel length `L = NX_PHYS*DXY = 1000 km`: one cosine wavelength.
   real(wp), parameter :: H_BED = 1000.0_wp
   real(wp), parameter :: RHO_0 = 1035.0_wp
      !! `[ocean.ic] rho_0` (its default, set explicitly below).
   real(wp), parameter :: T_REF = 10.0_wp
   real(wp), parameter :: DT_T = 2.0_wp
      !! Temperature amplitude (degC).  With `alpha_T = 0.2` kg/m^3/degC the
      !! density anomaly is +-0.4 kg/m^3 and the peak acceleration
      !! `(g H/2 rho_0)*0.4*k` is 1.2e-5 m/s^2.
   real(wp), parameter :: DT = 120.0_wp
   real(wp), parameter :: TWO_PI = 8.0_wp*atan(1.0_wp)

contains

   subroutine collect_ocean_bt_baroclinic_forcing_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("bc_pgf_accelerates_depth_mean_pred_corr_mont", test_pc_mont), &
                  new_unittest("bc_pgf_accelerates_depth_mean_ssp_rk2_mont", test_ssp_mont), &
                  new_unittest("bc_pgf_accelerates_depth_mean_pred_corr_fv_mom6", test_pc_fv_mom6), &
                  new_unittest("bc_pgf_accelerates_depth_mean_ssp_rk2_fv_mom6", test_ssp_fv_mom6), &
                  new_unittest("legacy_split_discards_depth_mean_bc_pgf", test_legacy_control) &
                  ]
   end subroutine collect_ocean_bt_baroclinic_forcing_tests

   function case_nml(scheme, pgf_form, bc_pgf_forcing) result(nml)
      character(len=*), intent(in) :: scheme, pgf_form
      logical, intent(in) :: bc_pgf_forcing
      character(len=:), allocatable :: nml
      character(len=8) :: flag

      flag = "true"
      if (.not. bc_pgf_forcing) flag = "false"
      nml = "[sim]"//new_line("a")// &
            'sim_type = "ocean"'//new_line("a")// &
            "[grid]"//new_line("a")// &
            "nx = 32"//new_line("a")// &
            "ny = 4"//new_line("a")// &
            "nghost = 3"//new_line("a")// &
            "dx = 31250.0"//new_line("a")// &
            "dy = 31250.0"//new_line("a")// &
            "[nonhydrostatic]"//new_line("a")// &
            "nz_layers = 10"//new_line("a")// &
            "[time]"//new_line("a")// &
            "t_end = 1.0e7"//new_line("a")// &
            "dt_fixed = 120.0"//new_line("a")// &
            "[ocean.topo]"//new_line("a")// &
            "max_depth = 1000.0"//new_line("a")// &
            "taux_magnitude = 0.0"//new_line("a")// &
            "[physics]"//new_line("a")// &
            "coriolis_f = 0.0"//new_line("a")// &
            "[tracer]"//new_line("a")// &
            "initial_salinity = 35.0"//new_line("a")// &
            "T_init_bottom = 10.0"//new_line("a")// &
            "T_init_surface = 10.0"//new_line("a")// &
            "[ocean.ic]"//new_line("a")// &
            "alpha_T = 0.2"//new_line("a")// &
            "T_ref = 10.0"//new_line("a")// &
            "S_ref = 35.0"//new_line("a")// &
            "rho_0 = 1035.0"//new_line("a")// &
            "[ocean.pgf]"//new_line("a")// &
            'form = "'//pgf_form//'"'//new_line("a")// &
            "[vcoord]"//new_line("a")// &
            'vcoord_type = "sigma"'//new_line("a")// &
            "[ocean.bc]"//new_line("a")// &
            'west = "periodic"'//new_line("a")// &
            'east = "periodic"'//new_line("a")// &
            "[ocean.bdrag]"//new_line("a")// &
            'form = "linear"'//new_line("a")// &
            "r = 0.0"//new_line("a")// &
            "[ocean.bt]"//new_line("a")// &
            'split_scheme = "'//scheme//'"'//new_line("a")// &
            "auto_n_inner = false"//new_line("a")// &
            "n_inner = 10"//new_line("a")// &
            "bc_pgf_forcing = "//trim(flag)//new_line("a")// &
            "[ocean.diag]"//new_line("a")// &
            "enabled = false"//new_line("a")// &
            "[output]"//new_line("a")// &
            "output_to_file = false"//new_line("a")
   end function case_nml

   subroutine run_case(scheme, pgf_form, bc_pgf_forcing, ratio_min, ratio_max, amax, ok)
      !! Create the channel, impose the depth-uniform `T(x)`, read the
      !! model's own `rho_layer` for the analytic acceleration, take ONE
      !! outer step, and return the range of `U/(a*dt)` over the faces
      !! where `|a|` is at least half its peak (away from the sine's zeros,
      !! where the ratio is 0/0).
      character(len=*), intent(in) :: scheme, pgf_form
      logical, intent(in) :: bc_pgf_forcing
      real(wp), intent(out) :: ratio_min, ratio_max, amax
      logical, intent(out) :: ok

      type(c_ptr) :: handle, ptr
      integer(c_int) :: status, nx, ny, nz, gen, nxp, nyp, nzp, ngc
      real(wp), pointer :: r3(:, :, :), h3(:, :, :), u3(:, :, :)
      real(c_double), allocatable :: tval(:, :, :)
      real(wp), allocatable :: accel(:, :)
      character(len=:), allocatable :: nml
      integer :: i, j, k, ng
      real(wp) :: num, den, hf, ubar, r

      ok = .false.
      ratio_min = huge(1.0_wp)
      ratio_max = -huge(1.0_wp)
      amax = 0.0_wp
      handle = c_null_ptr
      nml = case_nml(scheme, pgf_form, bc_pgf_forcing)
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      if (status /= OCEAN_STATUS_OK) return
      status = rdb_ocean_get_grid_info(handle, nxp, nyp, nzp, ngc)
      if (status /= OCEAN_STATUS_OK) then
         status = rdb_ocean_destroy(handle); return
      end if
      ng = int(ngc)

      allocate (tval(int(nxp), int(nyp), int(nzp)))
      do k = 1, int(nzp)
         do j = 1, int(nyp)
            do i = 1, int(nxp)
               tval(i, j, k) = T_REF + DT_T*cos(TWO_PI*(real(i, wp) - 0.5_wp)/real(nxp, wp))
            end do
         end do
      end do
      status = rdb_ocean_set_tracer(handle, "temperature", 11_c_int, tval, nxp, nyp, nzp)
      if (status /= OCEAN_STATUS_OK) then
         status = rdb_ocean_destroy(handle); return
      end if

      ! The analytic acceleration on the model's own discrete density
      ! (`rdb_ocean_set_tracer` recomputes `rho_layer` and pulls it back
      ! to the host).  Layer 1 stands for every layer: T is depth-uniform.
      status = rdb_ocean_get_rho_layer_ptr(handle, ptr, nx, ny, nz, gen)
      if (status /= OCEAN_STATUS_OK) then
         status = rdb_ocean_destroy(handle); return
      end if
      call c_f_pointer(ptr, r3, [int(nx), int(ny), int(nz)])
      allocate (accel(int(nxp) + 1, int(nyp)))
      accel = 0.0_wp
      do j = 1, int(nyp)
         do i = 2, int(nxp)
            accel(i, j) = -GRAVITY*H_BED/(2.0_wp*RHO_0)* &
                          (r3(ng + i, ng + j, 1) - r3(ng + i - 1, ng + j, 1))/DXY
         end do
      end do
      amax = maxval(abs(accel))

      status = rdb_ocean_step(handle, 1_c_int)
      if (status /= OCEAN_STATUS_OK) then
         status = rdb_ocean_destroy(handle); return
      end if
      status = rdb_ocean_refresh_host(handle)
      if (status /= OCEAN_STATUS_OK) then
         status = rdb_ocean_destroy(handle); return
      end if
      status = rdb_ocean_get_h_layer_ptr(handle, ptr, nx, ny, nz, gen)
      call c_f_pointer(ptr, h3, [int(nx), int(ny), int(nz)])
      status = rdb_ocean_get_u_face_x_layer_ptr(handle, ptr, nx, ny, nz, gen)
      call c_f_pointer(ptr, u3, [int(nx), int(ny), int(nz)])
      ok = all(ieee_is_finite(u3)) .and. all(ieee_is_finite(h3))

      ! Face `i` (physical) sits between cells `i-1` and `i`; the array
      ! face index is `ng + i`.  Interior faces only (the seam faces are
      ! periodic copies of these).
      do j = 1, int(nyp)
         do i = 2, int(nxp)
            if (abs(accel(i, j)) < 0.5_wp*amax) cycle
            num = 0.0_wp
            den = 0.0_wp
            do k = 1, int(nzp)
               hf = 0.5_wp*(h3(ng + i - 1, ng + j, k) + h3(ng + i, ng + j, k))
               num = num + hf*u3(ng + i, ng + j, k)
               den = den + hf
            end do
            ubar = num/den
            r = ubar/(accel(i, j)*DT)
            ratio_min = min(ratio_min, r)
            ratio_max = max(ratio_max, r)
         end do
      end do

      status = rdb_ocean_destroy(handle)
      ok = ok .and. (status == OCEAN_STATUS_OK)
   end subroutine run_case

   pure function ratio_tol() result(tol)
      !! `(c*k*dt)^2 + 1e-3`: the free surface the acceleration raises within the step pushes back
      !! by a relative `(c*k*dt)^2/4`. The factor 4 and the 1e-3 cover the scheme's own O(dt^2)
      !! stage weighting.
      real(wp) :: tol
      tol = (sqrt(GRAVITY*H_BED)*(TWO_PI/(real(NX_PHYS, wp)*DXY))*DT)**2 + 1.0e-3_wp
   end function ratio_tol

   subroutine check_accelerates(error, scheme, pgf_form)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: scheme, pgf_form
      real(wp) :: rmin, rmax, amax
      logical :: ok
      character(len=256) :: msg

      call run_case(scheme, pgf_form, .true., rmin, rmax, amax, ok)
      call check(error, ok, "the channel must run one step and stay finite")
      if (allocated(error)) return
      call check(error, amax > 1.0e-6_wp, "the imposed density gradient must be non-vacuous")
      if (allocated(error)) return
      write (msg, '("depth-mean U/(a*dt) in [",f10.6,",",f10.6,"], analytic 1 +- ",es9.2, &
            &" (",a,", ",a,"): the barotropic mode must feel the depth-mean baroclinic PGF")') &
         rmin, rmax, ratio_tol(), scheme, pgf_form
      call check(error, abs(rmin - 1.0_wp) <= ratio_tol() .and. abs(rmax - 1.0_wp) <= ratio_tol(), &
                 trim(msg))
   end subroutine check_accelerates

   subroutine test_pc_mont(error)
      type(error_type), allocatable, intent(out) :: error
      call check_accelerates(error, "pred_corr", "mont")
   end subroutine test_pc_mont

   subroutine test_ssp_mont(error)
      type(error_type), allocatable, intent(out) :: error
      call check_accelerates(error, "ssp_rk2", "mont")
   end subroutine test_ssp_mont

   subroutine test_pc_fv_mom6(error)
      !! FV-MOM6 closes its pressure stack with `rho_ref*g*eta`, so its
      !! layer PGF CARRIES a free-surface term (unlike Montgomery): the
      !! forcing must shed exactly that and nothing else.
      type(error_type), allocatable, intent(out) :: error
      call check_accelerates(error, "pred_corr", "fv_mom6")
   end subroutine test_pc_fv_mom6

   subroutine test_ssp_fv_mom6(error)
      type(error_type), allocatable, intent(out) :: error
      call check_accelerates(error, "ssp_rk2", "fv_mom6")
   end subroutine test_ssp_fv_mom6

   subroutine test_legacy_control(error)
      !! The defect, kept as a control: `bc_pgf_forcing = .false.` removes
      !! the whole depth-mean PGF from the barotropic forcing and the depth
      !! mean does not move (a ratio near zero, from second-order
      !! advection, where the analytic answer is 1).  This arm runs the pre-fix code
      !! path verbatim, so it is the fails-before half of the gate.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: rmin, rmax, amax
      logical :: ok

      call run_case("pred_corr", "mont", .false., rmin, rmax, amax, ok)
      call check(error, ok, "the legacy-split channel must run one step and stay finite")
      if (allocated(error)) return
      call check(error, max(abs(rmin), abs(rmax)) <= 1.0e-3_wp, &
                 "the legacy split must leave the depth mean at rest (it discards the "// &
                 "depth-mean baroclinic PGF) — if this moved, the control no longer "// &
                 "documents the defect")
   end subroutine test_legacy_control

end module test_ocean_bt_baroclinic_forcing
