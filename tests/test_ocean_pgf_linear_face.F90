!! Tests for `[ocean.pgf] linear_eos_exact_face`: the exact along-face integral of the layer
!! pressure increment in the FV_MOM6 pressure gradient under a linear EOS.
!!
!! With layer density `r` and thickness `h` both linear along a face, the along-face mean of
!! `g*r*h` is `g/6*(h_L*(2 r_L + r_R) + h_R*(2 r_R + r_L))`. The default takes the average of the
!! two columns, which is off by `g*(r_R - r_L)*(h_R - h_L)/6`.
!!
!! Reference: Adcroft, Hallberg & Harrison (2008). A finite volume discretization of the pressure
!! gradient force using analytic integration. Ocean Modelling 22(3-4), 106-113.
!!
!! Round-off bound as in `test_ocean_pgf_sigma_rest`: C * eps * g * H / dx.
module test_ocean_pgf_linear_face
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, GRAVITY
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   use rdb_eos, only: eos_t, EOS_VARIANT_LINEAR, EOS_VARIANT_WRIGHT_97
   use rdb_ocean_pgf_reconstruct, only: boole_dpa_intz_layer, boole_dpa_face_pcm
   use rdb_ocean_pressure_force, only: ocean_pressure_force_t, &
                                       ocean_pressure_force_compute, &
                                       OPGF_VARIANT_FV_MOM6
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_state, only: ocean_state_t
   use rdb_ocean_setup, only: configure_ocean_pgf
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_CONFIG_VALIDATE, &
                               OCEAN_STATUS_ERR_SETUP
   implicit none
   private

   public :: collect_ocean_pgf_linear_face_tests

   integer, parameter :: NGHOST = 2
   integer, parameter :: NXP = 12, NYP = 8
   integer, parameter :: NZ_SIGMA = 15
   real(wp), parameter :: DX = 2000.0_wp

   real(wp), parameter :: RHO0 = 1027.0_wp
   real(wp), parameter :: T_REF = -1.9_wp, S_REF = 34.2_wp
   real(wp), parameter :: ALPHA_T = 0.0383_wp     ! kg/m^3 per degC
   real(wp), parameter :: BETA_S = 0.80588_wp     ! kg/m^3 per PSU
   real(wp), parameter :: DSDZ = -1.25e-3_wp      ! PSU per m (z up)
   real(wp), parameter :: DTDZ = 4.0e-4_wp        ! degC per m
   real(wp), parameter :: DRHODZ = BETA_S*DSDZ - ALPHA_T*DTDZ

   real(wp), parameter :: B0 = 226.0_wp           ! bed depth of the first column (m)
   real(wp), parameter :: BSX = 21.0_wp, BSY = 13.0_wp   ! bed slope (m per cell)

   real(wp), parameter :: BOUND_C = 100.0_wp

contains

   subroutine collect_ocean_pgf_linear_face_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("one_face_equals_analytic_integral", test_one_face), &
                  new_unittest("tilted_layers_rest_uniform", test_rest_uniform), &
                  new_unittest("tilted_layers_rest_stretched", test_rest_stretched), &
                  new_unittest("flat_layers_unchanged", test_flat_layers), &
                  new_unittest("mass_weighted_face_matches_boole_rule", test_mass_weight), &
                  new_unittest("vanished_layers_at_bed_rest", test_fillers_bed), &
                  new_unittest("vanished_layers_at_lid_rest", test_fillers_lid), &
                  new_unittest("no_effect_with_nonlinear_eos", test_nonlinear_inert), &
                  new_unittest("validate_config_linear_eos_exact_face", test_validate_config), &
                  new_unittest("configure_linear_eos_exact_face", test_configure) &
                  ]
   end subroutine collect_ocean_pgf_linear_face_tests

   pure function rho_lin(T, S) result(r)
      !! Linear EOS density.
      real(wp), intent(in) :: T, S
      real(wp) :: r
      r = RHO0 + BETA_S*(S - S_REF) - ALPHA_T*(T - T_REF)
   end function rho_lin

   subroutine make_eos(eos)
      type(eos_t), intent(out) :: eos
      eos%variant = EOS_VARIANT_LINEAR
      eos%rho0 = RHO0
      eos%T_ref = T_REF
      eos%S_ref = S_REF
      eos%alpha_T = ALPHA_T
      eos%beta_S = BETA_S
      eos%is_init = .true.
   end subroutine make_eos

   subroutine run_pgf(grid, ms, eos, b, exact, mass_weight, insitu, pfu, pfv, p_top)
      !! One compute pass on a fresh kernel state; returns the host face accelerations.
      !! `p_top` (Pa) is the load of a lid, in the surface boundary condition.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: b(:, :)
      logical, intent(in) :: exact, mass_weight, insitu
      real(wp), allocatable, intent(out) :: pfu(:, :, :), pfv(:, :, :)
      real(wp), intent(in), optional :: p_top(:, :)
      type(ocean_pressure_force_t) :: pgf
      type(ocean_metrics_t) :: metrics
      call pgf%init(grid, nz_ml=ms%nz_ml)
      pgf%variant = OPGF_VARIANT_FV_MOM6
      pgf%rho0 = RHO0
      pgf%rho_ref = RHO0
      pgf%linear_eos_exact_face = exact
      pgf%mass_weight = mass_weight
      pgf%insitu_density = insitu
      if (present(p_top)) then
         pgf%p_top_in_bc = .true.
         ms%p_top = p_top
      end if
      call pgf%set_bathymetry(b)
      call make_cartesian_metrics(metrics, grid)
      !$omp target enter data map(to: ms, pgf)
      call ms%enter_data()
      call pgf%enter_data()
      call ocean_pressure_force_compute(grid, metrics, pgf, ms, eos=eos)
      !$omp target update from(pgf%dpdx_face%data, pgf%dpdy_face%data)
      call pgf%exit_data()
      call ms%exit_data()
      !$omp target exit data map(delete: ms, pgf)
      call destroy_cartesian_metrics(metrics)
      allocate (pfu, source=pgf%dpdx_face%data)
      allocate (pfv, source=pgf%dpdy_face%data)
      call pgf%destroy()
   end subroutine run_pgf

   subroutine set_layer(ms, i, j, k, h, T, S)
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: i, j, k
      real(wp), intent(in) :: h, T, S
      ms%h_layer(i, j, k) = h
      ms%tracers(ms%idx_temperature)%c(i, j, k) = T
      ms%tracers(ms%idx_salinity)%c(i, j, k) = S
      ms%rho_layer(i, j, k) = rho_lin(T, S)
   end subroutine set_layer

   pure function round_off(hmax) result(tol)
      real(wp), intent(in) :: hmax
      real(wp) :: tol
      tol = BOUND_C*epsilon(1.0_wp)*GRAVITY*hmax/DX
   end function round_off

   ! ------------------------------------------------------------------
   ! 1. One layer, density and thickness linear along the face
   ! ------------------------------------------------------------------

   pure function one_layer_pf(h_l, h_r, r_l, r_r) result(pf)
      !! Exact acceleration of one layer under a flat surface z = 0. With r and h linear in the
      !! face fraction s, dp/ds = -g*z*(r_R - r_L), so its integral over the layer is
      !! g*(r_R - r_L)/2 * int_0^1 h(s)^2 ds. No finite-volume face formula enters.
      real(wp), intent(in) :: h_l, h_r, r_l, r_r
      real(wp) :: pf
      real(wp) :: dh, int_h2, mass
      dh = h_r - h_l
      int_h2 = h_l**2 + h_l*dh + dh**2/3.0_wp
      mass = RHO0*DX*0.5_wp*(h_l + h_r)
      pf = -0.5_wp*GRAVITY*(r_r - r_l)*int_h2/mass
   end function one_layer_pf

   subroutine test_one_face(error)
      !! PFu and PFv equal the analytic integral with the knob and miss it without.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp), allocatable :: b(:, :), pfu(:, :, :), pfv(:, :, :), u0(:, :, :), v0(:, :, :)
      real(wp) :: tol, err_u, err_v, err_u0, err_v0, ref
      integer :: i, j
      checks: block
         call grid%init(NXP, NYP, NGHOST, DX, DX)
         ms%nz_ml = 1
         call ms%init(grid)
         call make_eos(eos)
         allocate (b(grid%nx_total, grid%ny_total))
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total
               b(i, j) = B0 + BSX*real(i, wp) + BSY*real(j, wp)
               call set_layer(ms, i, j, 1, b(i, j), &
                              T_REF + 0.3_wp*real(i, wp) - 0.2_wp*real(j, wp), &
                              S_REF + 0.05_wp*real(i, wp) + 0.07_wp*real(j, wp))
            end do
         end do
         call run_pgf(grid, ms, eos, b, .true., .false., .true., pfu, pfv)
         call run_pgf(grid, ms, eos, b, .false., .false., .true., u0, v0)
         err_u = 0.0_wp; err_v = 0.0_wp; err_u0 = huge(1.0_wp); err_v0 = huge(1.0_wp)
         do j = NGHOST + 1, NGHOST + NYP
            do i = NGHOST + 2, NGHOST + NXP
               ref = one_layer_pf(b(i - 1, j), b(i, j), ms%rho_layer(i - 1, j, 1), &
                                  ms%rho_layer(i, j, 1))
               err_u = max(err_u, abs(pfu(i, j, 1) - ref))
               err_u0 = min(err_u0, abs(u0(i, j, 1) - ref))
            end do
         end do
         do j = NGHOST + 2, NGHOST + NYP
            do i = NGHOST + 1, NGHOST + NXP
               ref = one_layer_pf(b(i, j - 1), b(i, j), ms%rho_layer(i, j - 1, 1), &
                                  ms%rho_layer(i, j, 1))
               err_v = max(err_v, abs(pfv(i, j, 1) - ref))
               err_v0 = min(err_v0, abs(v0(i, j, 1) - ref))
            end do
         end do
         tol = round_off(maxval(b))
         call check(error, err_u < tol, "one face: PFu is not the analytic integral")
         if (allocated(error)) exit checks
         call check(error, err_v < tol, "one face: PFv is not the analytic integral")
         if (allocated(error)) exit checks
         call check(error, min(err_u0, err_v0) > 1.0e3_wp*tol, &
                    "one face: the two-column average should miss the analytic integral")
      end block checks
      call ms%destroy()
   end subroutine test_one_face

   ! ------------------------------------------------------------------
   ! 2. Rest state on tilted layers
   ! ------------------------------------------------------------------

   subroutine rest_core(error, stretched)
      !! Density linear in depth, flat surface, tilted bed, layer fractions the same in every
      !! column. With the knob every interface pressure is exact along the face. What is left is
      !! the layer-mean density in the two side integrals, each short by g*drho/dz*h^3/12:
      !!   PF = g*(drho/dz)*(h_R^3 - h_L^3) / (6*rho0*dx*(h_L + h_R)).
      !! On uniform sigma that is the same in every layer, so there is no spurious shear.
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: stretched
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp), allocatable :: b(:, :), pfu(:, :, :), pfv(:, :, :), u0(:, :, :), v0(:, :, :)
      real(wp) :: frac(NZ_SIGMA), tol, dz, z_lo, z_mid
      integer :: i, j, k
      checks: block
         call grid%init(NXP, NYP, NGHOST, DX, DX)
         ms%nz_ml = NZ_SIGMA
         call ms%init(grid)
         call make_eos(eos)
         do k = 1, NZ_SIGMA
            frac(k) = 1.0_wp
            if (stretched) frac(k) = 1.0_wp/(1.0_wp + 0.25_wp*real(NZ_SIGMA - k, wp))
         end do
         frac = frac/sum(frac)
         allocate (b(grid%nx_total, grid%ny_total))
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total
               b(i, j) = B0 + BSX*real(i, wp) + BSY*real(j, wp)
               z_lo = -b(i, j)
               do k = 1, NZ_SIGMA
                  dz = frac(k)*b(i, j)
                  z_mid = z_lo + 0.5_wp*dz
                  call set_layer(ms, i, j, k, dz, T_REF + DTDZ*z_mid, S_REF + DSDZ*z_mid)
                  z_lo = z_lo + dz
               end do
            end do
         end do
         call run_pgf(grid, ms, eos, b, .true., .false., .true., pfu, pfv)
         call run_pgf(grid, ms, eos, b, .false., .false., .true., u0, v0)
         tol = round_off(maxval(b))
         call check(error, max(residual(pfu, 1), residual(pfv, 2)) < tol, &
                    "tilted rest: PF is not the layer-mean side-integral remainder")
         if (allocated(error)) exit checks
         call check(error, min(residual(u0, 1), residual(v0, 2)) > 1.0e4_wp*tol, &
                    "tilted rest: the two-column average should leave an interface error")
         if (allocated(error) .or. stretched) exit checks
         call check(error, max(shear(pfu, 1), shear(pfv, 2)) < tol, &
                    "tilted rest: the layer-to-layer error is not at round-off")
         if (allocated(error)) exit checks
         call check(error, min(shear(u0, 1), shear(v0, 2)) > 1.0e4_wp*tol, &
                    "tilted rest: the two-column average should leave a layer-to-layer error")
      end block checks
      call ms%destroy()

   contains

      pure function residual(pf, axis) result(m)
         !! Largest deviation of `pf` from the side-integral remainder over interior faces.
         real(wp), intent(in) :: pf(:, :, :)
         integer, intent(in) :: axis
         real(wp) :: m, h_l, h_r, ref
         integer :: ii, jj, kk, di, dj
         di = merge(1, 0, axis == 1)
         dj = 1 - di
         m = 0.0_wp
         do kk = 1, NZ_SIGMA
            do jj = NGHOST + 1 + dj, NGHOST + NYP
               do ii = NGHOST + 1 + di, NGHOST + NXP
                  h_l = ms%h_layer(ii - di, jj - dj, kk)
                  h_r = ms%h_layer(ii, jj, kk)
                  ref = GRAVITY*DRHODZ*(h_r**3 - h_l**3)/(6.0_wp*RHO0*DX*(h_l + h_r))
                  m = max(m, abs(pf(ii, jj, kk) - ref))
               end do
            end do
         end do
      end function residual

      pure function shear(pf, axis) result(m)
         !! Largest top-to-bottom spread of `pf` in one face column.
         real(wp), intent(in) :: pf(:, :, :)
         integer, intent(in) :: axis
         real(wp) :: m
         integer :: ii, jj, di
         di = merge(1, 0, axis == 1)
         m = 0.0_wp
         do jj = NGHOST + 2 - di, NGHOST + NYP
            do ii = NGHOST + 1 + di, NGHOST + NXP
               m = max(m, maxval(pf(ii, jj, :)) - minval(pf(ii, jj, :)))
            end do
         end do
      end function shear
   end subroutine rest_core

   subroutine test_rest_uniform(error)
      type(error_type), allocatable, intent(out) :: error
      call rest_core(error, .false.)
   end subroutine test_rest_uniform

   subroutine test_rest_stretched(error)
      type(error_type), allocatable, intent(out) :: error
      call rest_core(error, .true.)
   end subroutine test_rest_stretched

   ! ------------------------------------------------------------------
   ! 3. Flat layers
   ! ------------------------------------------------------------------

   subroutine test_flat_layers(error)
      !! Equal thicknesses on both sides: both rules give the same number. At rest no flow.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 4
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp), allocatable :: b(:, :), pfu(:, :, :), pfv(:, :, :), u0(:, :, :), v0(:, :, :)
      real(wp) :: slope, h
      integer :: i, j, k, m
      checks: block
         call grid%init(NXP, NYP, NGHOST, DX, DX)
         ms%nz_ml = NZ
         call ms%init(grid)
         call make_eos(eos)
         allocate (b(grid%nx_total, grid%ny_total), source=400.0_wp)
         do m = 1, 2
            slope = merge(0.0_wp, 0.1_wp, m == 1)   ! first at rest, then with a real gradient
            do k = 1, NZ
               h = 40.0_wp*real(k, wp)              ! 40 + 80 + 120 + 160 = 400 m
               do j = 1, grid%ny_total
                  do i = 1, grid%nx_total
                     call set_layer(ms, i, j, k, h, T_REF + slope*real(i + 2*j, wp), &
                                    S_REF - 0.1_wp*real(k, wp))
                  end do
               end do
            end do
            call run_pgf(grid, ms, eos, b, .true., .false., .true., pfu, pfv)
            call run_pgf(grid, ms, eos, b, .false., .false., .true., u0, v0)
            if (m == 1) then
               call check(error, max(maxval(abs(pfu)), maxval(abs(pfv))) < round_off(400.0_wp), &
                          "flat layers at rest: spurious pressure gradient")
            else
               call check(error, max(maxval(abs(pfu - u0)), maxval(abs(pfv - v0))) < &
                          round_off(400.0_wp), "flat layers: the knob changed the answer")
               if (allocated(error)) exit checks
               call check(error, min(maxval(abs(u0)), maxval(abs(v0))) > 1.0e-7_wp, &
                          "flat layers: the comparison state has no pressure gradient")
            end if
            if (allocated(error)) exit checks
         end do
      end block checks
      call ms%destroy()
   end subroutine test_flat_layers

   ! ------------------------------------------------------------------
   ! 4. Mass-weighted faces
   ! ------------------------------------------------------------------

   subroutine test_mass_weight(error)
      !! At a shelf break with `mass_weight`, the knob gives the mass-weighted Boole rule of
      !! `boole_dpa_face_pcm` (the rule the nonlinear EOS paths use). Two layers.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp), allocatable :: b(:, :), pfu(:, :, :), pfv(:, :, :), u0(:, :, :), v0(:, :, :)
      real(wp) :: err, err0, tol, ref(2)
      integer :: i, j, k, i_thin, j_mid
      checks: block
         call grid%init(NXP, NYP, NGHOST, DX, DX)
         ms%nz_ml = 2
         call ms%init(grid)
         call make_eos(eos)
         allocate (b(grid%nx_total, grid%ny_total))
         i_thin = grid%nx_total/2
         j_mid = grid%ny_total/2
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total
               ! A shallow cross, so both u- and v-faces have a shelf break.
               if (i == i_thin .or. j == j_mid) then
                  call set_layer(ms, i, j, 1, 50.0_wp, T_REF, S_REF + 0.1_wp)
                  call set_layer(ms, i, j, 2, 300.0_wp, T_REF, S_REF - 0.2_wp)
               else
                  call set_layer(ms, i, j, 1, 1000.0_wp, T_REF + 0.5_wp, S_REF + 2.0_wp)
                  call set_layer(ms, i, j, 2, 500.0_wp, T_REF + 1.0_wp, S_REF - 0.3_wp)
               end if
               b(i, j) = sum(ms%h_layer(i, j, :))
            end do
         end do
         call run_pgf(grid, ms, eos, b, .true., .true., .true., pfu, pfv)
         call run_pgf(grid, ms, eos, b, .false., .true., .true., u0, v0)
         err = 0.0_wp
         err0 = 0.0_wp
         do j = NGHOST + 2, NGHOST + NYP
            do i = NGHOST + 2, NGHOST + NXP
               ref = reference_pf(i - 1, j, i, j)
               do k = 1, 2
                  err = max(err, abs(pfu(i, j, k) - ref(k)))
                  err0 = max(err0, abs(u0(i, j, k) - ref(k)))
               end do
               ref = reference_pf(i, j - 1, i, j)
               do k = 1, 2
                  err = max(err, abs(pfv(i, j, k) - ref(k)))
                  err0 = max(err0, abs(v0(i, j, k) - ref(k)))
               end do
            end do
         end do
         tol = round_off(1500.0_wp)
         call check(error, err < tol, "mass weighting: not the mass-weighted Boole rule")
         if (allocated(error)) exit checks
         call check(error, err0 > 1.0e4_wp*tol, &
                    "mass weighting: the default should differ from the Boole rule here")
      end block checks
      call ms%destroy()

   contains

      function reference_pf(il, jl, ir, jr) result(pf)
         !! Host assembly of the two-layer face force from the generic quadrature rules.
         integer, intent(in) :: il, jl, ir, jr
         real(wp) :: pf(2)
         real(wp) :: h_l(2), h_r(2), e_l(3), e_r(3), p_l, p_r, p_f, dpa_l, dpa_r, iz_l, iz_r, dpa_f
         real(wp) :: t_l, t_r, s_l, s_r, hw, den
         integer :: kk
         h_l = ms%h_layer(il, jl, :)
         h_r = ms%h_layer(ir, jr, :)
         e_l = [-b(il, jl), -b(il, jl) + h_l(1), 0.0_wp]
         e_r = [-b(ir, jr), -b(ir, jr) + h_r(1), 0.0_wp]
         p_l = 0.0_wp
         p_r = 0.0_wp
         p_f = 0.0_wp
         do kk = 2, 1, -1
            t_l = ms%tracers(ms%idx_temperature)%c(il, jl, kk)
            t_r = ms%tracers(ms%idx_temperature)%c(ir, jr, kk)
            s_l = ms%tracers(ms%idx_salinity)%c(il, jl, kk)
            s_r = ms%tracers(ms%idx_salinity)%c(ir, jr, kk)
            call boole_dpa_intz_layer(eos, RHO0, RHO0, e_l(kk + 1), h_l(kk), &
                                      t_l, t_l, t_l, s_l, s_l, s_l, .false., dpa_l, iz_l)
            call boole_dpa_intz_layer(eos, RHO0, RHO0, e_r(kk + 1), h_r(kk), &
                                      t_r, t_r, t_r, s_r, s_r, s_r, .false., dpa_r, iz_r)
            hw = max(0.0_wp, e_r(1) - e_l(kk + 1), e_l(1) - e_r(kk + 1)) &
                 *((h_l(kk) - h_r(kk))/(h_l(kk) + h_r(kk)))**2
            den = hw*(h_l(kk) + h_r(kk)) + h_l(kk)*h_r(kk)
            call boole_dpa_face_pcm(eos, RHO0, RHO0, e_l(kk + 1), e_r(kk + 1), h_l(kk), h_r(kk), &
                                    t_l, t_r, s_l, s_r, dpa_l, dpa_r, &
                                    1.0_wp - hw*h_r(kk)/den, hw*h_r(kk)/den, &
                                    1.0_wp - hw*h_l(kk)/den, hw*h_l(kk)/den, dpa_f)
            pf(kk) = 2.0_wp*(p_l*h_l(kk) + iz_l - p_r*h_r(kk) - iz_r + (h_r(kk) - h_l(kk))*p_f &
                             - (e_r(kk) - e_l(kk))*dpa_f)/(RHO0*DX*(h_l(kk) + h_r(kk)))
            p_l = p_l + dpa_l
            p_r = p_r + dpa_r
            p_f = p_f + dpa_f
         end do
      end function reference_pf
   end subroutine test_mass_weight

   ! ------------------------------------------------------------------
   ! 5. Vanished layers
   ! ------------------------------------------------------------------

   subroutine filler_core(error, lid)
      !! Rest on level layers of 100 m, stepped in x and y, with fillers of density `rho0` (what
      !! `eos_linear_impl` returns). `lid = .false.`: the bed steps by one or two levels.
      !! `lid = .true.`: the ice base steps by one or two levels and the bed cells are partial.
      !! Where both layers are live, PF is the side-integral remainder of `rest_core` (zero for
      !! full cells); beside a filler it is what the default gives.
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: lid
      integer, parameter :: NZ = 5
      real(wp), parameter :: DZ = 100.0_wp, H_FILL = 1.0e-4_wp
      real(wp), parameter :: ANOM0 = 1.0_wp          ! density anomaly at z = 0 (kg/m^3)
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp), allocatable :: b(:, :), pt(:, :), pfu(:, :, :), pfv(:, :, :), u0(:, :, :), v0(:, :, :)
      real(wp) :: tol, z_top, z_bed, z_hi, z_lo, live_u, live_v, dead_u, dead_v
      integer :: i, j, k, step, imw
      checks: block
         call grid%init(NXP, NYP, NGHOST, DX, DX)
         ms%nz_ml = NZ
         call ms%init(grid)
         call make_eos(eos)
         allocate (b(grid%nx_total, grid%ny_total), pt(grid%nx_total, grid%ny_total))
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total
               step = mod(i + 2*j, 3)
               z_top = 0.0_wp
               z_bed = -DZ*real(3 + step, wp)
               if (lid) then
                  z_top = -DZ*real(step, wp)
                  z_bed = -430.0_wp - 40.0_wp*real(mod(i + j, 2), wp)
               end if
               b(i, j) = -z_bed
               do k = 1, NZ
                  z_hi = min(z_top, -DZ*real(NZ - k, wp))
                  z_lo = max(z_bed, -DZ*real(NZ + 1 - k, wp))
                  if (z_hi > z_lo) then
                     call set_layer(ms, i, j, k, z_hi - z_lo, T_REF, S_REF + &
                                    (ANOM0 + DRHODZ*0.5_wp*(z_hi + z_lo))/BETA_S)
                  else
                     call set_layer(ms, i, j, k, H_FILL, T_REF, S_REF)
                     if (z_hi <= z_bed) b(i, j) = b(i, j) + H_FILL
                  end if
               end do
               ! The lid weighs the water it displaces, down to the actual top of the column.
               pt(i, j) = GRAVITY*(RHO0*(b(i, j) - sum(ms%h_layer(i, j, :))) &
                                   - z_top*(ANOM0 + 0.5_wp*DRHODZ*z_top))
            end do
         end do
         tol = round_off(DZ*real(NZ, wp))
         do imw = 1, 2
            call run_pgf(grid, ms, eos, b, .true., imw == 2, .true., pfu, pfv, p_top=pt)
            call run_pgf(grid, ms, eos, b, .false., imw == 2, .true., u0, v0, p_top=pt)
            call face_errors(1, pfu, u0, live_u, dead_u)
            call face_errors(2, pfv, v0, live_v, dead_v)
            call check(error, live_u < tol, "fillers: PFu between live layers is not at rest")
            if (allocated(error)) exit checks
            call check(error, live_v < tol, "fillers: PFv between live layers is not at rest")
            if (allocated(error)) exit checks
            call check(error, dead_u < tol, "fillers: PFu beside a filler is not the default")
            if (allocated(error)) exit checks
            call check(error, dead_v < tol, "fillers: PFv beside a filler is not the default")
            if (allocated(error)) exit checks
         end do
      end block checks
      call ms%destroy()

   contains

      pure subroutine face_errors(axis, pf, pf0, err_live, err_dead)
         !! Largest error of `pf`: against the remainder on live faces, against `pf0` beside a
         !! filler.
         integer, intent(in) :: axis
         real(wp), intent(in) :: pf(:, :, :), pf0(:, :, :)
         real(wp), intent(out) :: err_live, err_dead
         real(wp) :: h_l, h_r, ref
         integer :: ii, jj, kk, di, dj
         di = merge(1, 0, axis == 1)
         dj = 1 - di
         err_live = 0.0_wp
         err_dead = 0.0_wp
         do kk = 1, NZ
            do jj = NGHOST + 1 + dj, NGHOST + NYP
               do ii = NGHOST + 1 + di, NGHOST + NXP
                  h_l = ms%h_layer(ii - di, jj - dj, kk)
                  h_r = ms%h_layer(ii, jj, kk)
                  if (min(h_l, h_r) > H_FILL) then
                     ref = GRAVITY*DRHODZ*(h_r**3 - h_l**3)/(6.0_wp*RHO0*DX*(h_l + h_r))
                     err_live = max(err_live, abs(pf(ii, jj, kk) - ref))
                  else
                     err_dead = max(err_dead, abs(pf(ii, jj, kk) - pf0(ii, jj, kk)))
                  end if
               end do
            end do
         end do
      end subroutine face_errors
   end subroutine filler_core

   subroutine test_fillers_bed(error)
      type(error_type), allocatable, intent(out) :: error
      call filler_core(error, .false.)
   end subroutine test_fillers_bed

   subroutine test_fillers_lid(error)
      type(error_type), allocatable, intent(out) :: error
      call filler_core(error, .true.)
   end subroutine test_fillers_lid

   ! ------------------------------------------------------------------
   ! 6. Combinations where the knob does nothing, and the setup
   ! ------------------------------------------------------------------

   subroutine test_nonlinear_inert(error)
      !! With Wright the knob changes no bit, on the in-situ path and on the legacy
      !! potential-density path (which shares the kernel of the linear EOS).
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp), allocatable :: b(:, :), pfu(:, :, :), pfv(:, :, :), u0(:, :, :), v0(:, :, :)
      integer :: i, j, k, m
      checks: block
         call grid%init(NXP, NYP, NGHOST, DX, DX)
         ms%nz_ml = 3
         call ms%init(grid)
         call make_eos(eos)
         eos%variant = EOS_VARIANT_WRIGHT_97
         allocate (b(grid%nx_total, grid%ny_total))
         do j = 1, grid%ny_total
            do i = 1, grid%nx_total
               b(i, j) = B0 + BSX*real(i, wp) + BSY*real(j, wp)
               do k = 1, 3
                  call set_layer(ms, i, j, k, b(i, j)/3.0_wp, 5.0_wp + 0.1_wp*real(i, wp) + real(k, wp), &
                                 34.0_wp + 0.05_wp*real(j, wp))
               end do
            end do
         end do
         do m = 1, 2
            call run_pgf(grid, ms, eos, b, .true., .false., m == 1, pfu, pfv)
            call run_pgf(grid, ms, eos, b, .false., .false., m == 1, u0, v0)
            call check(error, maxval(abs(pfu - u0)) + maxval(abs(pfv - v0)) == 0.0_wp, &
                       "nonlinear EOS: the knob changed the answer")
            if (allocated(error)) exit checks
            call check(error, maxval(abs(u0)) > 0.0_wp, &
                       "nonlinear EOS: the comparison state has no pressure gradient")
            if (allocated(error)) exit checks
         end do
      end block checks
      call ms%destroy()
   end subroutine test_nonlinear_inert

   subroutine test_validate_config(error)
      !! Refused with a form other than fv_mom6. A nonlinear EOS or the reconstruction is
      !! accepted (with a warning), and the default is accepted with any form.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: NL = new_line("a")
      character(len=*), parameter :: ON = "linear_eos_exact_face = true"//NL
      checks: block
         call expect('form = "fv_mom6"'//NL//ON, OCEAN_STATUS_OK, "fv_mom6 must be accepted")
         if (allocated(error)) exit checks
         call expect('form = "mont"'//NL//ON, OCEAN_STATUS_ERR_CONFIG_VALIDATE, "mont must be refused")
         if (allocated(error)) exit checks
         call expect('form = "fv_lite"'//NL//ON, OCEAN_STATUS_ERR_CONFIG_VALIDATE, &
                     "fv_lite must be refused")
         if (allocated(error)) exit checks
         call expect('form = "fv_mom6"'//NL//ON//"reconstruct_for_pressure = true"//NL, &
                     OCEAN_STATUS_OK, "reconstruct_for_pressure must be accepted")
         if (allocated(error)) exit checks
         call expect('form = "fv_mom6"'//NL//ON//"[ocean.eos]"//NL//'eos = "wright"'//NL, &
                     OCEAN_STATUS_OK, "a nonlinear EOS must be accepted")
         if (allocated(error)) exit checks
         call expect('form = "mont"'//NL, OCEAN_STATUS_OK, "the default must be accepted")
      end block checks

   contains

      subroutine expect(pgf_block, status, what)
         character(len=*), intent(in) :: pgf_block, what
         integer, intent(in) :: status
         type(config_t) :: cfg
         integer :: ierr
         call read_config_from_toml_string("[sim]"//NL//'sim_type = "ocean"'//NL// &
                                           "[grid]"//NL//"nx = 8"//NL//"ny = 8"//NL// &
                                           "dx = 2000.0"//NL//"dy = 2000.0"//NL// &
                                           "[nonhydrostatic]"//NL//"nz_layers = 3"//NL// &
                                           "[time]"//NL//"t_end = 3600.0"//NL// &
                                           "dt_fixed = 300.0"//NL// &
                                           "[ocean.bt]"//NL//"n_inner = 8"//NL// &
                                           "[ocean.pgf]"//NL//pgf_block, cfg)
         ierr = -999
         call validate_config(cfg, ierr=ierr)
         call check(error, ierr == status, "linear_eos_exact_face: "//what)
      end subroutine expect
   end subroutine test_validate_config

   subroutine test_configure(error)
      !! `configure_ocean_pgf` passes the knob to the pressure-force slot, and refuses another
      !! form for a caller that skips `validate_config`.
      type(error_type), allocatable, intent(out) :: error
      integer :: m
      checks: block
         do m = 1, 3
            call configure(m /= 2, trim(merge("fv_mom6", "fv_lite", m /= 3)))
            if (allocated(error)) exit checks
         end do
      end block checks

   contains

      subroutine configure(knob, form)
         logical, intent(in) :: knob
         character(len=*), intent(in) :: form
         type(config_t) :: cfg
         type(ocean_state_t) :: state
         type(hgrid_t) :: grid
         integer :: ierr
         cfg%sim_type = "ocean"
         cfg%nx = 8
         cfg%ny = 4
         cfg%dx = DX
         cfg%dy = DX
         cfg%nz_layers = 3
         cfg%nghost = NGHOST
         cfg%ocean%pgf%form = form
         cfg%ocean%pgf%linear_eos_exact_face = knob
         call grid%init(8, 4, NGHOST, DX, DX)
         call state%init_from_config(cfg, grid)
         ierr = OCEAN_STATUS_OK
         call configure_ocean_pgf(cfg, state, 1, ierr=ierr)
         if (form == "fv_mom6") then
            call check(error, ierr == OCEAN_STATUS_OK .and. &
                       (state%pressure_force%linear_eos_exact_face .eqv. knob), &
                       "the knob does not reach the pressure-force slot")
         else
            call check(error, ierr == OCEAN_STATUS_ERR_SETUP, "setup must refuse "//form)
         end if
         call state%destroy()
      end subroutine configure
   end subroutine test_configure

end module test_ocean_pgf_linear_face
