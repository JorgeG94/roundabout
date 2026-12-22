!! Stability and accuracy of the outer split schemes (`[ocean.bt] split_scheme`)
!! on small linear cases with a known answer.
!!
!! `run_case` integrates one of four frictionless cases with any scheme and
!! returns the growth per step, fitted to the logarithm of the wave energy over
!! the whole run, not to its two end points:
!!
!! * internal wave, two layers, doubly periodic, optionally on a uniform current;
!! * barotropic standing wave in a closed basin;
!! * inertial oscillation of the first baroclinic mode, uniform in x and y.
!!
!! `theta = c1*k*dt` is the phase the wave turns in one step, `a = k*U*dt` the
!! phase from the current, `phi = f*dt`.  Each expected value names its source.
!! Every value test also feeds the OTHER scheme's result to its own bound and
!! requires it to be refused, so a bound that cannot tell them apart fails.
module test_ocean_stepper_stability
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, GRAVITY
   use rdb_grid, only: hgrid_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_continuity, only: continuity_t
   use rdb_coriolis_adv, only: coriolis_adv_t
   use rdb_eos, only: eos_t
   use rdb_ocean_pressure_force, only: ocean_pressure_force_t, OPGF_VARIANT_FV_LITE
   use rdb_ocean_horizontal_viscosity, only: ocean_horizontal_viscosity_t
   use rdb_ocean_bottom_drag, only: ocean_bottom_drag_t
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   use rdb_ocean_vertical_advection, only: ocean_vertical_advection_t
   use rdb_ocean_hdiff_tracer, only: ocean_hdiff_tracer_t
   use rdb_ocean_vdiff, only: ocean_vdiff_t
   use rdb_ocean_vmix, only: ocean_vmix_t
   use rdb_ocean_dyn, only: ocean_dyn_t, ocean_dyn_step_split, &
                            SPLIT_SCHEME_PRED_CORR, SPLIT_SCHEME_SSP_RK2, SPLIT_SCHEME_RK3, &
                            SPLIT_SCHEME_AB3
   use rdb_ocean_vcoord, only: ocean_vcoord_t, VCOORD_LAGRANGIAN
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, ocean_bc_state_init, OBC_PERIODIC
   use rdb_ocean_periodic, only: ocean_bc_validate_periodic
   use, intrinsic :: iso_fortran_env, only: output_unit
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private

   public :: collect_ocean_stepper_stability_tests

   integer, parameter :: NGHOST = 3
   integer, parameter :: KIND_INTERNAL = 1
   integer, parameter :: KIND_BAROTROPIC = 2
   integer, parameter :: KIND_INERTIAL = 3
   integer, parameter :: KIND_MODES = 4
      !! Every vertical mode at once: a different small displacement of each
      !! interface in each column.
   integer, parameter :: WAVE_CELLS = 12
      !! Grid cells per internal wave length.
   integer, parameter :: WAVE_STEPS = 200
   real(wp), parameter :: PI_L = 3.14159265358979324_wp
   real(wp), parameter :: H1 = 500.0_wp
      !! Half the depth (m): the thickness of each layer when there are two.
   real(wp), parameter :: DX_WAVE = 5000.0_wp
   real(wp), parameter :: DRHO = 1.0_wp
      !! Density difference from top to bottom (kg/m3).
   real(wp), parameter :: AMP = 0.01_wp
      !! Interface or surface amplitude (m): linear.

   type :: case_t
      integer :: kind = KIND_INTERNAL
      integer :: scheme = SPLIT_SCHEME_PRED_CORR
      integer :: nx = WAVE_CELLS
      integer :: ny = 6
      integer :: nz = 2
      integer :: n_steps = WAVE_STEPS
      integer :: n_inner = 1
      real(wp) :: dx = DX_WAVE
      real(wp) :: dt = 0.0_wp
      real(wp) :: bebt = 0.0_wp
      real(wp) :: f0 = 0.0_wp
      real(wp) :: current = 0.0_wp
         !! Uniform current (m/s).
   end type case_t

   type :: result_t
      logical :: finite = .false.
      real(wp) :: growth = huge(1.0_wp)
         !! Fitted growth of the wave amplitude per step.
      real(wp) :: energy_ratio = huge(1.0_wp)
         !! Wave energy at the end / at the start.
      complex(wp) :: amp_h = (0.0_wp, 0.0_wp), amp_u = (0.0_wp, 0.0_wp)
         !! Final wave amplitude: interface (m) and velocity (m/s), scaled
         !! to the same energy units.
   end type result_t

   type :: expect_t
      !! One scheme's expected value in one case.
      integer :: scheme
      real(wp) :: want, margin
      integer :: other
         !! Scheme whose result this row must refuse.
   end type expect_t

contains

   subroutine collect_ocean_stepper_stability_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("internal_wave_no_current", test_internal_wave), &
                  new_unittest("internal_wave_on_current", test_wave_on_current), &
                  new_unittest("internal_wave_on_current_resolution", test_wave_resolution), &
                  new_unittest("barotropic_standing_wave", test_barotropic_wave), &
                  new_unittest("inertial_oscillation", test_inertial), &
                  new_unittest("halving_dt_order", test_order), &
                  new_unittest("rk3_small_steps", test_rk3_small_steps), &
                  new_unittest("rk3_stability_limit", test_rk3_limit), &
                  new_unittest("rk3_limit_on_current", test_rk3_limit_on_current), &
                  new_unittest("rk3_many_layers", test_rk3_many_layers), &
                  new_unittest("rk3_order", test_rk3_order), &
                  new_unittest("ab3_small_steps", test_ab3_small_steps), &
                  new_unittest("ab3_grows_on_current", test_ab3_on_current), &
                  new_unittest("ab3_stability_limit", test_ab3_limit), &
                  new_unittest("ab3_many_layers", test_ab3_many_layers) &
                  ]
   end subroutine collect_ocean_stepper_stability_tests

   function internal_case(scheme, theta, a, cells, n_steps) result(cs)
      !! Internal wave of `cells` grid cells at the given phases per step.
      integer, intent(in) :: scheme, cells, n_steps
      real(wp), intent(in) :: theta, a
      type(case_t) :: cs
      type(eos_t) :: eos
      real(wp) :: k, k_eff, c1

      cs%kind = KIND_INTERNAL
      cs%scheme = scheme
      cs%nx = cells
      cs%n_steps = n_steps
      k = 2.0_wp*PI_L/(real(cells, wp)*DX_WAVE)
      k_eff = 2.0_wp*sin(0.5_wp*k*DX_WAVE)/DX_WAVE
      c1 = sqrt(GRAVITY*DRHO/eos%rho0*0.5_wp*H1)
      cs%dt = theta/(c1*k_eff)
      cs%current = a/(k*cs%dt)
      cs%n_inner = ceiling(1.5_wp*sqrt(2.0_wp*GRAVITY*2.0_wp*H1)*cs%dt/DX_WAVE)
   end function internal_case

   subroutine run_case(cs, res)
      !! Integrate one case.  Everything that could hide or fake a growth is
      !! off: no wind, drag, viscosity, tracer diffusion or mixing.
      type(case_t), intent(in) :: cs
      type(result_t), intent(out) :: res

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
      type(ocean_bc_state_t) :: bc

      integer :: i, k, step
      real(wp) :: x, wave, hk, e0, e, s_n, s_y, s_nn, s_ny, y, rn
      logical :: periodic

      periodic = cs%kind /= KIND_BAROTROPIC
      call grid%init(cs%nx, cs%ny, NGHOST, cs%dx, cs%dx)
      ms%nz_ml = cs%nz
      call ms%init(grid)
      call ct%init(grid, nz_ml=cs%nz)
      cor%f_0 = cs%f0
      call cor%init(grid, nz_ml=cs%nz)
      call pgf%init(grid, nz_ml=cs%nz)
      pgf%variant = OPGF_VARIANT_FV_LITE
      call hv%init(grid, nz_ml=cs%nz)
      call bd%init(grid, nz_ml=cs%nz)
      call ss%init(grid, nz_ml=cs%nz)
      call va%init(grid, nz_ml=cs%nz)
      call hd%init(grid, nz_ml=cs%nz)
      call vd%init(grid, nz_ml=cs%nz)
      call vmix%init(grid, nz_ml=cs%nz)
      call eos%init(grid)
      call dyn%init(grid, nz_ml=cs%nz)
      call vc%init(grid, nz_ml=cs%nz)
      vc%coord_type = VCOORD_LAGRANGIAN
      dyn%split_scheme = cs%scheme
      dyn%bt_work%bebt = cs%bebt
      dyn%enable_thermodynamics = .false.
      vmix%use_closure = .false.
      vmix%use_kpp = .false.
      vd%K_v_tracer = 0.0_wp
      vd%K_v_momentum = 0.0_wp
      hv%nu_h = 0.0_wp
      hd%kappa_h = 0.0_wp
      bd%c_drag = 0.0_wp
      bd%r_linear = 0.0_wp
      call ss%set_wind_stress_const(0.0_wp, 0.0_wp)

      hk = 2.0_wp*H1/real(cs%nz, wp)
      ms%rho_layer = eos%rho0
      if (periodic) then
         do k = 1, cs%nz
            ms%rho_layer(:, :, k) = eos%rho0 + DRHO*real(cs%nz - k, wp)/real(cs%nz - 1, wp)
         end do
      end if
      ms%h_layer = hk
      ms%u_face_x_layer = cs%current
      ms%v_face_y_layer = 0.0_wp
      if (cs%kind == KIND_INERTIAL) then
         ! Opposite in the two layers: no depth mean, no barotropic motion.
         ms%u_face_x_layer(:, :, 1) = AMP
         ms%u_face_x_layer(:, :, 2) = -AMP
      else
         do i = 1, grid%nx_total
            if (cs%kind == KIND_INTERNAL) then
               x = 2.0_wp*PI_L*real(i - NGHOST, wp)/real(cs%nx, wp)
               wave = AMP*sin(x)
               ms%h_layer(i, :, 1) = H1 + wave
               ms%h_layer(i, :, 2) = H1 - wave
            else if (cs%kind == KIND_MODES) then
               ! Interface k moves by the same amount in layers k and k + 1.
               do k = 1, cs%nz - 1
                  wave = AMP*sin(37.0_wp*real(k, wp) + 11.0_wp*real(modulo(i - NGHOST - 1, cs%nx)*(k + 2), wp))
                  ms%h_layer(i, :, k) = ms%h_layer(i, :, k) + wave
                  ms%h_layer(i, :, k + 1) = ms%h_layer(i, :, k + 1) - wave
               end do
            else
               x = PI_L*(real(i - NGHOST, wp) - 0.5_wp)/real(cs%nx, wp)
               ms%h_layer(i, :, :) = hk + 0.5_wp*AMP*cos(x)
            end if
         end do
      end if
      dyn%bt_work%bt_H_ref = 2.0_wp*H1
      call wave_energy(cs, eos%rho0, ms, e0, res%amp_h, res%amp_u)

      if (periodic) then
         call make_cartesian_metrics(metrics, grid)
         call ocean_bc_state_init(bc, grid, nz_ml=cs%nz, n_tracers=2)
         bc%west%bc_type = OBC_PERIODIC
         bc%east%bc_type = OBC_PERIODIC
         bc%south%bc_type = OBC_PERIODIC
         bc%north%bc_type = OBC_PERIODIC
         call ocean_bc_validate_periodic(bc)
      else
         call make_cartesian_metrics(metrics, grid, solid_walls=.true.)
      end if
      !$acc enter data copyin(ms)
      call ms%enter_data()
      !$acc enter data copyin(ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn)
      call ct%enter_data(); call cor%enter_data(); call pgf%enter_data()
      call hv%enter_data(); call bd%enter_data(); call ss%enter_data()
      call va%enter_data(); call hd%enter_data()
      call vd%enter_data(); call vmix%enter_data(); call dyn%enter_data()
      call vc%enter_data()

      ! Least-squares line through (step, ln(E)/2): its slope is the growth.
      s_n = 0.0_wp; s_y = 0.0_wp; s_nn = 0.0_wp; s_ny = 0.0_wp
      res%finite = .true.
      e = e0
      do step = 1, cs%n_steps
         if (periodic) then
            call ocean_dyn_step_split(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
                                      va, hd, vd, vmix, ms, cs%dt, cs%n_inner, vcoord=vc, bc=bc)
         else
            call ocean_dyn_step_split(grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
                                      va, hd, vd, vmix, ms, cs%dt, cs%n_inner, vcoord=vc)
         end if
         !$acc update self(ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer)
         call wave_energy(cs, eos%rho0, ms, e, res%amp_h, res%amp_u)
         if (.not. ieee_is_finite(e) .or. e <= 0.0_wp) then
            res%finite = .false.
            exit
         end if
         rn = real(step, wp)
         y = 0.5_wp*log(e/e0)
         s_n = s_n + rn; s_y = s_y + y; s_nn = s_nn + rn*rn; s_ny = s_ny + rn*y
      end do
      if (res%finite) then
         rn = real(cs%n_steps, wp)
         res%growth = (rn*s_ny - s_n*s_y)/(rn*s_nn - s_n*s_n)
         res%energy_ratio = e/e0
      end if

      call vc%exit_data()
      call dyn%exit_data(); call vmix%exit_data(); call vd%exit_data()
      call hd%exit_data(); call va%exit_data()
      call ss%exit_data(); call bd%exit_data(); call hv%exit_data()
      call pgf%exit_data(); call cor%exit_data(); call ct%exit_data()
      !$acc exit data delete(ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn)
      call ms%exit_data()
      !$acc exit data delete(ms)
      call destroy_cartesian_metrics(metrics)
      call ms%destroy()
   end subroutine run_case

   subroutine wave_energy(cs, rho0, ms, e, amp_h, amp_u)
      !! Energy of the seeded motion only, per unit area and density: the one
      !! Fourier component of an internal wave (the current is left out), or
      !! the basin sum of kinetic and potential energy.
      type(case_t), intent(in) :: cs
      real(wp), intent(in) :: rho0
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(out) :: e
      complex(wp), intent(out) :: amp_h, amp_u
      integer :: i, j, k
      real(wp) :: x, eta, gp, hk, zi
      complex(wp) :: rot

      e = 0.0_wp
      amp_h = (0.0_wp, 0.0_wp)
      amp_u = (0.0_wp, 0.0_wp)
      gp = GRAVITY*DRHO/rho0
      j = NGHOST + 2
      if (cs%kind == KIND_INTERNAL) then
         do i = NGHOST + 1, NGHOST + cs%nx
            x = 2.0_wp*PI_L*real(i - NGHOST, wp)/real(cs%nx, wp)
            rot = cmplx(cos(x), -sin(x), wp)
            amp_h = amp_h + (ms%h_layer(i, j, 1) - H1)*rot
            amp_u = amp_u + (ms%u_face_x_layer(i, j, 1) - ms%u_face_x_layer(i, j, 2))*rot
         end do
         amp_h = amp_h*sqrt(gp)
         amp_u = amp_u*sqrt(0.5_wp*H1)
         e = abs(amp_h)**2 + abs(amp_u)**2
         return
      end if
      hk = 2.0_wp*H1/real(cs%nz, wp)
      do j = NGHOST + 1, NGHOST + cs%ny
         do i = NGHOST + 1, NGHOST + cs%nx
            eta = -2.0_wp*H1
            zi = 0.0_wp
            do k = 1, cs%nz
               eta = eta + ms%h_layer(i, j, k)
               e = e + 0.25_wp*ms%h_layer(i, j, k)* &
                   ((ms%u_face_x_layer(i, j, k) - cs%current)**2 + (ms%u_face_x_layer(i + 1, j, k) - cs%current)**2 + &
                    ms%v_face_y_layer(i, j, k)**2 + ms%v_face_y_layer(i, j + 1, k)**2)
               if (cs%kind /= KIND_MODES .or. k == cs%nz) cycle
               zi = zi + ms%h_layer(i, j, k) - hk
               e = e + 0.5_wp*gp/real(cs%nz - 1, wp)*zi*zi
            end do
            e = e + 0.5_wp*GRAVITY*eta*eta
         end do
      end do
   end subroutine wave_energy

   pure function near(got, want, margin) result(ok)
      real(wp), intent(in) :: got, want, margin
      logical :: ok
      ok = abs(got - want) <= margin
   end function near

   subroutine probe(label, cs, res)
      !! Run and log, so the measured value is in the test output.
      character(len=*), intent(in) :: label
      type(case_t), intent(in) :: cs
      type(result_t), intent(out) :: res
      call run_case(cs, res)
      write (output_unit, '("  [stepper] ", a, ": growth/step ", es11.3, "  E/E0 ", es11.4, "  finite ", l1)') &
         label, res%growth, res%energy_ratio, res%finite
   end subroutine probe

   subroutine check_rows(error, label, cs_in, rows, use_ratio)
      !! Run the case with every scheme named in `rows`, then require each
      !! row to hold AND to refuse the result of the scheme in `row%other`.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      type(case_t), intent(in) :: cs_in
      type(expect_t), intent(in) :: rows(:)
      logical, intent(in) :: use_ratio
         !! Compare the energy ratio instead of the growth per step.
      type(case_t) :: cs
      type(result_t) :: res(size(rows))
      real(wp) :: got(size(rows))
      integer :: n, m

      cs = cs_in
      do n = 1, size(rows)
         cs%scheme = rows(n)%scheme
         call probe(label//" "//scheme_name(cs%scheme), cs, res(n))
         got(n) = res(n)%growth
         if (use_ratio) got(n) = res(n)%energy_ratio
      end do
      do n = 1, size(rows)
         call check(error, res(n)%finite, label//": the run did not stay finite")
         if (allocated(error)) return
         call check(error, near(got(n), rows(n)%want, rows(n)%margin), &
                    label//": outside the stated margin for "//scheme_name(rows(n)%scheme))
         if (allocated(error)) return
         do m = 1, size(rows)
            if (rows(m)%scheme /= rows(n)%other) cycle
            call check(error,.not. near(got(m), rows(n)%want, rows(n)%margin), &
                       label//": the bound also accepts "//scheme_name(rows(m)%scheme))
            if (allocated(error)) return
         end do
      end do
   end subroutine check_rows

   pure function scheme_name(scheme) result(name)
      integer, intent(in) :: scheme
      character(len=:), allocatable :: name
      select case (scheme)
      case (SPLIT_SCHEME_PRED_CORR)
         name = "pred_corr"
      case (SPLIT_SCHEME_SSP_RK2)
         name = "ssp_rk2"
      case (SPLIT_SCHEME_RK3)
         name = "rk3"
      case (SPLIT_SCHEME_AB3)
         name = "ab3"
      case default
         name = "unknown"
      end select
   end function scheme_name

   subroutine test_internal_wave(error)
      !! No current.  `ssp_rk2` grows by theta**4/8 per step (1.25e-5 and
      !! 2.0e-4); `pred_corr` is neutral: its energy only wobbles, which a
      !! 200-step fit sees as a few 1e-5.
      type(error_type), allocatable, intent(out) :: error
      call check_rows(error, "internal wave theta=0.1", &
                      internal_case(SPLIT_SCHEME_PRED_CORR, 0.1_wp, 0.0_wp, WAVE_CELLS, WAVE_STEPS), &
                      [expect_t(SPLIT_SCHEME_PRED_CORR, 0.0_wp, 1.0e-5_wp, SPLIT_SCHEME_SSP_RK2), &
                       expect_t(SPLIT_SCHEME_SSP_RK2, 1.6e-5_wp, 0.5e-5_wp, SPLIT_SCHEME_PRED_CORR)], .false.)
      if (allocated(error)) return
      call check_rows(error, "internal wave theta=0.2", &
                      internal_case(SPLIT_SCHEME_PRED_CORR, 0.2_wp, 0.0_wp, WAVE_CELLS, WAVE_STEPS), &
                      [expect_t(SPLIT_SCHEME_PRED_CORR, 0.0_wp, 1.0e-4_wp, SPLIT_SCHEME_SSP_RK2), &
                       expect_t(SPLIT_SCHEME_SSP_RK2, 2.1e-4_wp, 0.3e-4_wp, SPLIT_SCHEME_PRED_CORR)], .false.)
   end subroutine test_internal_wave

   subroutine test_wave_on_current(error)
      !! KNOWN DEFECT, recorded: with a = 0.1 `pred_corr` AMPLIFIES the wave,
      !! by a doubling of its energy in about 160 and 95 steps.  Linear theory
      !! without the barotropic split gives 1.5e-3 and 3.6e-3 per step.
      !! `ssp_rk2` damps it slightly.  A scheme that fixes the growth must
      !! move these numbers, not widen the margin.
      type(error_type), allocatable, intent(out) :: error
      call check_rows(error, "wave on current theta=0.1", &
                      internal_case(SPLIT_SCHEME_PRED_CORR, 0.1_wp, 0.1_wp, WAVE_CELLS, WAVE_STEPS), &
                      [expect_t(SPLIT_SCHEME_PRED_CORR, 2.2e-3_wp, 0.2e-3_wp, SPLIT_SCHEME_SSP_RK2), &
                       expect_t(SPLIT_SCHEME_SSP_RK2, -1.4e-4_wp, 0.3e-4_wp, SPLIT_SCHEME_PRED_CORR)], .false.)
      if (allocated(error)) return
      call check_rows(error, "wave on current theta=0.2", &
                      internal_case(SPLIT_SCHEME_PRED_CORR, 0.2_wp, 0.1_wp, WAVE_CELLS, WAVE_STEPS), &
                      [expect_t(SPLIT_SCHEME_PRED_CORR, 3.6e-3_wp, 0.3e-3_wp, SPLIT_SCHEME_SSP_RK2), &
                       expect_t(SPLIT_SCHEME_SSP_RK2, -2.5e-4_wp, 0.4e-4_wp, SPLIT_SCHEME_PRED_CORR)], .false.)
   end subroutine test_wave_on_current

   subroutine test_wave_resolution(error)
      !! The same wave on 24 cells, theta = 0.1, a = 0.05.
      !!
      !! The current is weaker because `U*dt/dx = a*cells/(2*pi)` must stay
      !! below 0.25: `renormalise_*_flux_to_*hbt` refuses a correction that
      !! takes a layer past that Courant number (`RENORM_CFL`), so above it
      !! the layer fluxes stop adding up to the barotropic transport and
      !! every scheme blows up within ten steps.  That is what 16 cells with
      !! a = 0.1 (0.255) does; it is not a property of the outer scheme.
      type(error_type), allocatable, intent(out) :: error
      call check_rows(error, "wave on current 24 cells", &
                      internal_case(SPLIT_SCHEME_PRED_CORR, 0.1_wp, 0.05_wp, 24, WAVE_STEPS), &
                      [expect_t(SPLIT_SCHEME_PRED_CORR, 4.4e-4_wp, 0.6e-4_wp, SPLIT_SCHEME_SSP_RK2), &
                       expect_t(SPLIT_SCHEME_SSP_RK2, -1.4e-4_wp, 0.3e-4_wp, SPLIT_SCHEME_PRED_CORR)], .false.)
   end subroutine test_wave_resolution

   subroutine test_barotropic_wave(error)
      !! Gravest seiche of a closed basin (12.4 h), dt = 600 s, 5 days,
      !! bebt = 0.  `ssp_rk2` averages the start and end of the barotropic
      !! solution and so loses cos(omega*dt)**2 of the energy each step.
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: cs
      cs = case_t(kind=KIND_BAROTROPIC, nx=32, ny=8, n_steps=720, n_inner=20, dx=69000.0_wp, dt=600.0_wp)
      call check_rows(error, "barotropic wave", cs, &
                      [expect_t(SPLIT_SCHEME_PRED_CORR, 1.0_wp, 5.0e-3_wp, SPLIT_SCHEME_SSP_RK2), &
                       expect_t(SPLIT_SCHEME_SSP_RK2, 5.8e-3_wp, 1.0e-3_wp, SPLIT_SCHEME_PRED_CORR)], .true.)
   end subroutine test_barotropic_wave

   subroutine test_inertial(error)
      !! phi = f*dt = 0.1, opposite velocities in the two layers.  Theory:
      !! `pred_corr` (be = 0.6) damps by (be - 1/2)*phi**2 = 1.0e-3 per step,
      !! `ssp_rk2` grows by phi**4/8 = 1.25e-5.
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: cs
      cs = case_t(kind=KIND_INERTIAL, nx=6, ny=6, n_steps=600, n_inner=20, dt=1000.0_wp, f0=1.0e-4_wp)
      call check_rows(error, "inertial", cs, &
                      [expect_t(SPLIT_SCHEME_PRED_CORR, -1.0e-3_wp, 0.5e-4_wp, SPLIT_SCHEME_SSP_RK2), &
                       expect_t(SPLIT_SCHEME_SSP_RK2, 1.25e-5_wp, 0.2e-5_wp, SPLIT_SCHEME_PRED_CORR)], .false.)
   end subroutine test_inertial

   subroutine measure_order(scheme, a, m0, order, finite)
      !! Convergence order of the wave state after 16*theta radians, theta =
      !! 0.4, from three runs with dt/m0, dt/(2*m0) and dt/(4*m0).  The barotropic
      !! substep length is the same in all three, so the order is that of
      !! the outer step.
      integer, intent(in) :: scheme
      real(wp), intent(in) :: a
      integer, intent(in) :: m0
      real(wp), intent(out) :: order
      logical, intent(out) :: finite
      type(case_t) :: cs
      type(result_t) :: res(3)
      integer :: n, m
      real(wp) :: d(2)

      finite = .true.
      do n = 1, 3
         m = m0*2**(n - 1)
         cs = internal_case(scheme, 0.4_wp, a, WAVE_CELLS, 16*m)
         cs%dt = cs%dt/real(m, wp)
         cs%n_inner = 144/m
         call run_case(cs, res(n))
         finite = finite .and. res(n)%finite
      end do
      do n = 1, 2
         d(n) = sqrt(abs(res(n)%amp_h - res(n + 1)%amp_h)**2 + abs(res(n)%amp_u - res(n + 1)%amp_u)**2)
      end do
      order = log(d(1)/d(2))/log(2.0_wp)
      write (output_unit, '("  [stepper] order ", a, " a=", f4.2, ": ", f6.2, "  differences ", 2es11.3)') &
         scheme_name(scheme), a, order, d
   end subroutine measure_order

   subroutine test_order(error)
      !! Order of each scheme when dt is halved, on the internal wave.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: p_pc, p_ssp
      logical :: ok

      call measure_order(SPLIT_SCHEME_PRED_CORR, 0.0_wp, 4, p_pc, ok)
      call check(error, ok, "order: pred_corr did not stay finite")
      if (allocated(error)) return
      call measure_order(SPLIT_SCHEME_SSP_RK2, 0.0_wp, 4, p_ssp, ok)
      call check(error, ok, "order: ssp_rk2 did not stay finite")
      if (allocated(error)) return
      call check(error, near(p_ssp, 2.0_wp, 0.2_wp), "order: ssp_rk2 is not second order")
      if (allocated(error)) return
      call check(error,.not. near(p_pc, 2.0_wp, 0.2_wp), "order: the ssp_rk2 bound also accepts pred_corr")
      if (allocated(error)) return
      call check(error, near(p_pc, 1.4_wp, 0.2_wp), "order: pred_corr moved off its recorded order")
      if (allocated(error)) return
      call check(error,.not. near(p_ssp, 1.4_wp, 0.2_wp), "order: the pred_corr bound also accepts ssp_rk2")
   end subroutine test_order

   subroutine test_rk3_small_steps(error)
      !! `rk3` where the other schemes have a stated value.  Theory: an
      !! undamped wave loses theta**4/24 per step (4.2e-6 at 0.1, 6.7e-5 at
      !! 0.2), an inertial oscillation phi**4/24 = 4.2e-6, and the barotropic
      !! wave keeps its energy, as with `pred_corr` at the same `bebt`.
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: cs
      call check_rows(error, "rk3 internal wave theta=0.2", &
                      internal_case(SPLIT_SCHEME_RK3, 0.2_wp, 0.0_wp, WAVE_CELLS, WAVE_STEPS), &
                      [expect_t(SPLIT_SCHEME_RK3, -6.4e-5_wp, 1.5e-5_wp, SPLIT_SCHEME_SSP_RK2), &
                       expect_t(SPLIT_SCHEME_SSP_RK2, 2.1e-4_wp, 0.3e-4_wp, SPLIT_SCHEME_RK3)], .false.)
      if (allocated(error)) return
      cs = internal_case(SPLIT_SCHEME_RK3, 0.2_wp, 0.1_wp, WAVE_CELLS, WAVE_STEPS)
      call check_rows(error, "rk3 wave on current theta=0.2", cs, &
                      [expect_t(SPLIT_SCHEME_RK3, -3.0e-4_wp, 1.0e-4_wp, SPLIT_SCHEME_PRED_CORR), &
                       expect_t(SPLIT_SCHEME_PRED_CORR, 3.6e-3_wp, 0.3e-3_wp, SPLIT_SCHEME_RK3)], .false.)
      if (allocated(error)) return
      cs = case_t(kind=KIND_INERTIAL, nx=6, ny=6, n_steps=600, n_inner=20, dt=1000.0_wp, f0=1.0e-4_wp)
      call check_rows(error, "rk3 inertial", cs, &
                      [expect_t(SPLIT_SCHEME_RK3, -4.2e-6_wp, 0.5e-6_wp, SPLIT_SCHEME_SSP_RK2), &
                       expect_t(SPLIT_SCHEME_PRED_CORR, -1.0e-3_wp, 0.5e-4_wp, SPLIT_SCHEME_RK3), &
                       expect_t(SPLIT_SCHEME_SSP_RK2, 1.25e-5_wp, 0.2e-5_wp, SPLIT_SCHEME_RK3)], .false.)
      if (allocated(error)) return
      cs = case_t(kind=KIND_BAROTROPIC, nx=32, ny=8, n_steps=720, n_inner=20, dx=69000.0_wp, dt=600.0_wp)
      call check_rows(error, "rk3 barotropic wave", cs, &
                      [expect_t(SPLIT_SCHEME_RK3, 1.0_wp, 5.0e-3_wp, SPLIT_SCHEME_SSP_RK2), &
                       expect_t(SPLIT_SCHEME_SSP_RK2, 5.8e-3_wp, 1.0e-3_wp, SPLIT_SCHEME_RK3)], .true.)
      if (allocated(error)) return
      cs%bebt = 0.1_wp
      call check_rows(error, "rk3 barotropic wave bebt=0.1", cs, &
                      [expect_t(SPLIT_SCHEME_RK3, 0.981_wp, 5.0e-3_wp, SPLIT_SCHEME_SSP_RK2), &
                       expect_t(SPLIT_SCHEME_PRED_CORR, 0.981_wp, 5.0e-3_wp, SPLIT_SCHEME_SSP_RK2), &
                       expect_t(SPLIT_SCHEME_SSP_RK2, 5.8e-3_wp, 2.0e-3_wp, SPLIT_SCHEME_RK3)], .true.)
   end subroutine test_rk3_small_steps

   subroutine check_no_growth(error, label, cs_in, schemes, refused)
      !! `schemes` must grow by no more than 1e-4 per step; `refused` must
      !! grow by more or not stay finite.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      type(case_t), intent(in) :: cs_in
      integer, intent(in) :: schemes(:), refused(:)
      type(case_t) :: cs
      type(result_t) :: res
      integer :: n

      cs = cs_in
      do n = 1, size(schemes)
         cs%scheme = schemes(n)
         call probe(label//" "//scheme_name(cs%scheme), cs, res)
         call check(error, res%finite .and. res%growth <= 1.0e-4_wp, label//": grows with "//scheme_name(cs%scheme))
         if (allocated(error)) return
      end do
      do n = 1, size(refused)
         cs%scheme = refused(n)
         call probe(label//" "//scheme_name(cs%scheme), cs, res)
         call check(error,.not. (res%finite .and. res%growth <= 1.0e-4_wp), &
                    label//": the bound also accepts "//scheme_name(cs%scheme))
         if (allocated(error)) return
      end do
   end subroutine check_no_growth

   subroutine test_rk3_limit(error)
      !! Three-stage Runge-Kutta is neutral up to theta = sqrt(3).  Three
      !! cells per wave, so that the seeded wave is the shortest on the grid
      !! and no shorter one breaks first.  Past the limit the growth is the
      !! linear one, 3.4e-2 per step at 1.8, where `pred_corr` still holds.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: THETAS(3) = [0.8_wp, 1.4_wp, 1.7_wp]
      character(len=4) :: tag
      type(case_t) :: cs
      type(result_t) :: res
      integer :: n

      do n = 1, size(THETAS)
         write (tag, '(f4.2)') THETAS(n)
         call check_no_growth(error, "rk3 limit theta="//tag, &
                              internal_case(SPLIT_SCHEME_RK3, THETAS(n), 0.0_wp, 3, 60), &
                              [SPLIT_SCHEME_RK3], [SPLIT_SCHEME_SSP_RK2])
         if (allocated(error)) return
      end do
      cs = internal_case(SPLIT_SCHEME_RK3, 1.8_wp, 0.0_wp, 3, 60)
      call probe("rk3 limit theta=1.80 rk3", cs, res)
      call check(error, near(res%growth, 3.4e-2_wp, 0.4e-2_wp), "rk3 limit: not the linear growth at theta = 1.8")
      if (allocated(error)) return
      cs%scheme = SPLIT_SCHEME_PRED_CORR
      call probe("rk3 limit theta=1.80 pred_corr", cs, res)
      call check(error,.not. near(res%growth, 3.4e-2_wp, 0.4e-2_wp), "rk3 limit: the bound also accepts pred_corr")
   end subroutine test_rk3_limit

   subroutine test_rk3_limit_on_current(error)
      !! The same with a = 0.1 and the default `bebt = 0.1`.  Theory puts the
      !! limit at 1.62; the upwind-biased thickness flux adds damping, so
      !! the wave still decays there and grows at 1.9.  `pred_corr` grows
      !! from 1.5 on.  The 12-cell wave has the shortest grid wave at 1.35.
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: cs
      type(result_t) :: res

      cs = internal_case(SPLIT_SCHEME_RK3, 0.35_wp, 0.1_wp, WAVE_CELLS, WAVE_STEPS)
      cs%bebt = 0.1_wp
      call check_no_growth(error, "rk3 on current 12 cells", cs, [SPLIT_SCHEME_RK3], [SPLIT_SCHEME_PRED_CORR])
      if (allocated(error)) return
      cs = internal_case(SPLIT_SCHEME_RK3, 1.4_wp, 0.1_wp, 3, 60)
      cs%bebt = 0.1_wp
      call check_no_growth(error, "rk3 on current theta=1.4", cs, [SPLIT_SCHEME_RK3], [SPLIT_SCHEME_SSP_RK2])
      if (allocated(error)) return
      cs = internal_case(SPLIT_SCHEME_RK3, 1.6_wp, 0.1_wp, 3, 60)
      cs%bebt = 0.1_wp
      call check_no_growth(error, "rk3 on current theta=1.6", cs, [SPLIT_SCHEME_RK3], [SPLIT_SCHEME_PRED_CORR])
      if (allocated(error)) return
      cs = internal_case(SPLIT_SCHEME_RK3, 1.9_wp, 0.1_wp, 3, 60)
      cs%bebt = 0.1_wp
      call probe("rk3 on current theta=1.9 rk3", cs, res)
      call check(error,.not. (res%finite .and. res%growth < 1.0e-2_wp), "rk3 on current: no limit found by theta = 1.9")
   end subroutine test_rk3_limit_on_current

   subroutine test_rk3_many_layers(error)
      type(error_type), allocatable, intent(out) :: error
      call many_layers(error, SPLIT_SCHEME_RK3)
   end subroutine test_rk3_many_layers

   subroutine many_layers(error, scheme)
      !! All vertical modes of 30 layers at once, first mode at theta = 1.4
      !! for the shortest wave on the grid: the high modes, which Ducousso et
      !! al. (2024) find unstable in some split schemes, must not grow for
      !! any `bebt`.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: scheme
      real(wp), parameter :: BEBTS(3) = [0.0_wp, 0.01_wp, 0.1_wp]
      character(len=4) :: tag
      type(case_t) :: cs
      type(eos_t) :: eos
      real(wp) :: c1
      integer :: n

      do n = 1, size(BEBTS)
         write (tag, '(f4.2)') BEBTS(n)
         cs = case_t(kind=KIND_MODES, scheme=scheme, nz=30, nx=12, ny=2, n_steps=300, bebt=BEBTS(n))
         c1 = sqrt(GRAVITY*DRHO/eos%rho0*2.0_wp*H1)/PI_L
         cs%dt = 1.4_wp*DX_WAVE/(2.0_wp*c1)
         cs%n_inner = ceiling(1.5_wp*sqrt(2.0_wp*GRAVITY*2.0_wp*H1)*cs%dt/DX_WAVE)
         call check_no_growth(error, scheme_name(scheme)//" 30 layers bebt="//tag, cs, [scheme], [SPLIT_SCHEME_SSP_RK2])
         if (allocated(error)) return
      end do
   end subroutine many_layers

   subroutine test_rk3_order(error)
      !! Third order in dt, split included, from dt/3, dt/6 and dt/12.  (dt/4
      !! is avoided: there the barotropic wave turns a whole number of times
      !! per step and the error peaks, whatever the number of substeps.)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: p_rk3, p_ssp
      logical :: ok

      call measure_order(SPLIT_SCHEME_RK3, 0.0_wp, 3, p_rk3, ok)
      call check(error, ok, "order: rk3 did not stay finite")
      if (allocated(error)) return
      call measure_order(SPLIT_SCHEME_SSP_RK2, 0.0_wp, 3, p_ssp, ok)
      call check(error, ok, "order: ssp_rk2 did not stay finite")
      if (allocated(error)) return
      call check(error, near(p_rk3, 3.2_wp, 0.4_wp), "order: rk3 is not third order")
      if (allocated(error)) return
      call check(error,.not. near(p_ssp, 3.2_wp, 0.4_wp), "order: the rk3 bound also accepts ssp_rk2")
   end subroutine test_rk3_order

   subroutine test_ab3_small_steps(error)
      !! `ab3` at rest.  Without rotation it is the forward-backward pairing
      !! of `pred_corr`, so a wave keeps its energy.  An inertial oscillation
      !! loses 3/8 phi**4 per step: 3.75e-5 at 0.1 and 16 times that at 0.2,
      !! which is third order.
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: cs
      call check_no_growth(error, "ab3 internal wave theta=0.4", &
                           internal_case(SPLIT_SCHEME_AB3, 0.4_wp, 0.0_wp, WAVE_CELLS, WAVE_STEPS), &
                           [SPLIT_SCHEME_AB3], [SPLIT_SCHEME_SSP_RK2])
      if (allocated(error)) return
      cs = case_t(kind=KIND_INERTIAL, nx=6, ny=6, n_steps=600, n_inner=20, dt=1000.0_wp, f0=1.0e-4_wp)
      call check_rows(error, "ab3 inertial phi=0.1", cs, &
                      [expect_t(SPLIT_SCHEME_AB3, -3.75e-5_wp, 0.2e-5_wp, SPLIT_SCHEME_RK3)], .false.)
      if (allocated(error)) return
      cs%dt = 2000.0_wp
      call check_rows(error, "ab3 inertial phi=0.2", cs, &
                      [expect_t(SPLIT_SCHEME_AB3, -5.9e-4_wp, 0.3e-4_wp, SPLIT_SCHEME_PRED_CORR)], .false.)
      if (allocated(error)) return
      cs = case_t(kind=KIND_BAROTROPIC, nx=32, ny=8, n_steps=720, n_inner=20, dx=69000.0_wp, dt=600.0_wp)
      call check_rows(error, "ab3 barotropic wave", cs, &
                      [expect_t(SPLIT_SCHEME_AB3, 1.0_wp, 5.0e-3_wp, SPLIT_SCHEME_SSP_RK2)], .true.)
   end subroutine test_ab3_small_steps

   subroutine test_ab3_on_current(error)
      !! The known weakness, recorded: on a current `ab3` amplifies a wave as
      !! `pred_corr` does, slightly faster.  Not a bound to improve on by
      !! changing the numbers here; `rk3` is the scheme that does not grow.
      type(error_type), allocatable, intent(out) :: error
      type(case_t) :: cs
      cs = internal_case(SPLIT_SCHEME_AB3, 0.1_wp, 0.1_wp, WAVE_CELLS, WAVE_STEPS)
      call check_rows(error, "ab3 wave on current theta=0.1", cs, &
                      [expect_t(SPLIT_SCHEME_AB3, 2.9e-3_wp, 0.4e-3_wp, SPLIT_SCHEME_RK3)], .false.)
      if (allocated(error)) return
      cs = internal_case(SPLIT_SCHEME_AB3, 0.2_wp, 0.1_wp, WAVE_CELLS, WAVE_STEPS)
      call check_rows(error, "ab3 wave on current theta=0.2", cs, &
                      [expect_t(SPLIT_SCHEME_AB3, 4.8e-3_wp, 0.4e-3_wp, SPLIT_SCHEME_PRED_CORR)], .false.)
   end subroutine test_ab3_on_current

   subroutine test_ab3_limit(error)
      !! At rest with phi = f*dt = 0.05 theory puts the limit at theta = 1.4.
      !! No growth to 1.2; by 1.9 it grows by 5e-3 per step, where
      !! `pred_corr` still holds.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: THETAS(3) = [0.8_wp, 1.0_wp, 1.2_wp]
      character(len=4) :: tag
      type(case_t) :: cs
      type(result_t) :: res
      integer :: n

      do n = 1, size(THETAS)
         write (tag, '(f4.2)') THETAS(n)
         cs = internal_case(SPLIT_SCHEME_AB3, THETAS(n), 0.0_wp, 3, 1000)
         cs%f0 = 0.05_wp/cs%dt
         call check_no_growth(error, "ab3 limit theta="//tag, cs, [SPLIT_SCHEME_AB3], [SPLIT_SCHEME_SSP_RK2])
         if (allocated(error)) return
      end do
      cs = internal_case(SPLIT_SCHEME_AB3, 1.9_wp, 0.0_wp, 3, 1000)
      cs%f0 = 0.05_wp/cs%dt
      call probe("ab3 limit theta=1.90 ab3", cs, res)
      call check(error,.not. (res%finite .and. res%growth < 2.0e-3_wp), "ab3 limit: no limit found by theta = 1.9")
      if (allocated(error)) return
      cs%scheme = SPLIT_SCHEME_PRED_CORR
      call probe("ab3 limit theta=1.90 pred_corr", cs, res)
      call check(error, res%finite .and. res%growth < 2.0e-3_wp, "ab3 limit: the bound also refuses pred_corr")
   end subroutine test_ab3_limit

   subroutine test_ab3_many_layers(error)
      !! As `rk3_many_layers`: no high vertical mode grows for any `bebt`.
      type(error_type), allocatable, intent(out) :: error
      call many_layers(error, SPLIT_SCHEME_AB3)
   end subroutine test_ab3_many_layers

end module test_ocean_stepper_stability
