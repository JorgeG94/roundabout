!! Column tests of the suspended-frazil kernel (`rdb_ice_frazil_suspended`).
!!
!! Kinetics (scalar): the growth step against the exact logistic solution, its bounds, the seed, the
!! two published fits, the growth constant against the heat budget of one disc. Column kernel:
!! per-column heat closure on irregular columns with vanished layers, ghosts and land; ice mass under
!! rise alone; the steady flux; the balance of rise and mixing; the clamp
!! (`ice_frazil_accumulate_column`) as the limit of fast growth and rise; melting on the way up and at
!! a warm surface; NaN passes through; diagnostics.
!! The engine path (ice ledger, ocean heat and salt, restart) is in `test_cice_engine`.
module test_ice_frazil_suspended
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, RHO_WATER, GRAVITY, H_VANISHED
   use rdb_config, only: ocean_ice_frazil_config_t
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_eos, only: eos_t, eos_freezing_point
   use rdb_ice_frazil, only: ice_frazil_accumulate_column
   use rdb_ice_frazil_suspended, only: ice_frazil_suspended_t, ice_frazil_suspended_register, &
                                       ice_frazil_suspended_step, frazil_rise_speed, frazil_edge_factor, &
                                       frazil_growth_rate, frazil_conc_after, frazil_supercooling, &
                                       frazil_inventory, frazil_surfacing
   implicit none
   private

   public :: collect_ice_frazil_suspended_tests

   integer, parameter :: NG = 2, NXP = 6, NYP = 5, NZ = 8
   real(wp), parameter :: LF = 3.337e5_wp, RHOI = 917.0_wp, S0 = 34.5_wp, DT = 600.0_wp
   real(wp), parameter :: RND = 200.0_wp*epsilon(1.0_wp)

   type :: column_case_t
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      type(ice_frazil_suspended_t) :: fz
      real(wp), allocatable :: bank(:, :), budget(:, :, :)
   end type column_case_t

contains

   subroutine collect_ice_frazil_suspended_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("growth_exact_logistic", test_growth_exact), &
                  new_unittest("kinetics_bounds", test_kinetics_bounds), &
                  new_unittest("published_fits", test_fits), &
                  new_unittest("growth_of_one_disc", test_one_disc), &
                  new_unittest("column_heat_closure", test_heat_closure), &
                  new_unittest("rise_conserves_mass", test_rise_mass), &
                  new_unittest("steady_flux_profile", test_steady_flux), &
                  new_unittest("rise_against_mixing", test_rise_mixing), &
                  new_unittest("clamp_limit", test_clamp_limit), &
                  new_unittest("melts_on_the_way_up", test_melt_rising), &
                  new_unittest("warm_surface_melts_first", test_warm_surface), &
                  new_unittest("nan_passes_through", test_nan), &
                  new_unittest("ghosts_and_land_untouched", test_ghosts_land), &
                  new_unittest("diagnostics", test_diagnostics) &
                  ]
   end subroutine collect_ice_frazil_suspended_tests

   ! ------------------------------------------------------------------
   ! fixtures
   ! ------------------------------------------------------------------

   subroutine setup(cc, cfg)
      !! Uniform 5 m layers at the surface freezing point, no crystals.
      type(column_case_t), intent(inout) :: cc
      type(ocean_ice_frazil_config_t), intent(in) :: cfg

      call cc%grid%init(NXP, NYP, NG, 1.0_wp, 1.0_wp)
      cc%ms%nz_ml = NZ
      call cc%ms%init(cc%grid)
      cc%fz%enable = .true.
      call ice_frazil_suspended_register(cc%fz, cc%ms, cc%grid)
      call cc%fz%init(cc%grid, cfg, LF, RHOI)
      call cc%eos%init(cc%grid)
      allocate (cc%bank(cc%grid%nx_total, cc%grid%ny_total), source=0.0_wp)
      allocate (cc%budget(cc%grid%nx_total, cc%grid%ny_total, 1), source=0.0_wp)
      cc%ms%h_layer = 5.0_wp
      cc%ms%tracers(cc%ms%idx_salinity)%c = S0
      cc%ms%tracers(cc%ms%idx_temperature)%c = eos_freezing_point(cc%eos, S0, 0.0_wp)
      cc%ms%tracers(cc%fz%idx)%c = 0.0_wp
   end subroutine setup

   subroutine run(cc, nsteps, feed, kd_lid)
      !! `nsteps` kernel calls on the mapped state. `feed` adds ice [kg/m2/s] to layer 1 before each.
      !! `kd_lid` [m2/s] mixes the crystals (implicit) after each and first puts what surfaced back into the
      !! top layer, as under a lid.
      type(column_case_t), intent(inout), target :: cc
      integer, intent(in) :: nsteps
      real(wp), intent(in), optional :: feed, kd_lid
      real(wp), pointer :: c(:, :, :), t(:, :, :), h(:, :, :)
      integer :: n

      c => cc%ms%tracers(cc%fz%idx)%c
      t => cc%ms%tracers(cc%ms%idx_temperature)%c
      h => cc%ms%h_layer
      associate (ms => cc%ms, bank => cc%bank, budget => cc%budget)
         !$omp target enter data map(to: ms)
         call ms%enter_data()
         call cc%fz%enter_data()
         !$omp target enter data map(to: bank, budget)
         do n = 1, nsteps
            if (present(feed)) then
               !$omp target update from(c)
               c(:, :, 1) = c(:, :, 1) + feed*DT/(RHO_WATER*h(:, :, 1))
               !$omp target update to(c)
            end if
            call ice_frazil_suspended_step(cc%fz, ms, cc%eos, DT, bank, budget)
            if (present(kd_lid)) then
               !$omp target update from(c, cc%fz%surfacing)
               c(:, :, NZ) = c(:, :, NZ) + cc%fz%surfacing*DT/(RHO_WATER*h(:, :, NZ))
               call mix(c, h, kd_lid*DT)
               !$omp target update to(c)
            end if
         end do
         !$omp target update from(c, t, bank, budget)
         !$omp target update from(cc%fz%surfacing)
         !$omp target exit data map(delete: bank, budget)
         call cc%fz%exit_data()
         call ms%exit_data()
         !$omp target exit data map(delete: ms)
      end associate
   end subroutine run

   subroutine mix(c, h, kdt)
      !! Backward-Euler diffusion with closed ends (Thomas), uniform layers.
      real(wp), intent(inout) :: c(:, :, :)
      real(wp), intent(in) :: h(:, :, :), kdt
      real(wp) :: cp(NZ), d(NZ), r, a, b, lo, up
      integer :: i, j, k

      do j = 1, size(c, 2)
         do i = 1, size(c, 1)
            r = kdt/h(i, j, 1)**2
            do k = 1, NZ
               lo = merge(0.0_wp, r, k == 1)
               up = merge(0.0_wp, r, k == NZ)
               b = 1.0_wp + lo + up
               a = b
               if (k > 1) a = b - lo*cp(k - 1)
               cp(k) = up/a
               d(k) = c(i, j, k)
               if (k > 1) d(k) = d(k) + lo*d(k - 1)
               d(k) = d(k)/a
            end do
            c(i, j, NZ) = d(NZ)
            do k = NZ - 1, 1, -1
               c(i, j, k) = d(k) + cp(k)*c(i, j, k + 1)
            end do
         end do
      end do
   end subroutine mix

   subroutine teardown(cc)
      type(column_case_t), intent(inout) :: cc
      call cc%fz%destroy()
      call cc%eos%destroy()
      call cc%ms%destroy()
      if (allocated(cc%bank)) deallocate (cc%bank, cc%budget)
   end subroutine teardown

   pure function ice_mass(cc, i, j) result(m)
      !! Suspended ice of a column [kg/m2] over the live layers.
      type(column_case_t), intent(in) :: cc
      integer, intent(in) :: i, j
      real(wp) :: m
      m = RHO_WATER*sum(cc%ms%h_layer(i, j, :)*cc%ms%tracers(cc%fz%idx)%c(i, j, :))
   end function ice_mass

   pure function sensible(cc, i, j) result(q)
      !! Ocean heat of a column [J/m2].
      type(column_case_t), intent(in) :: cc
      integer, intent(in) :: i, j
      real(wp) :: q
      q = RHO_WATER*cc%eos%c_p*sum(cc%ms%h_layer(i, j, :)*cc%ms%tracers(cc%ms%idx_temperature)%c(i, j, :))
   end function sensible

   ! ------------------------------------------------------------------
   ! kinetics
   ! ------------------------------------------------------------------

   subroutine test_growth_exact(error)
      !! `dc/dt = Gamma c (c_eq - c)`: one step or many land on the logistic curve, growing (from the seed
      !! too), melting towards `c_eq > 0`, and melting in warm water.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: C0(4) = [1.0e-5_wp, 0.0_wp, 3.0e-3_wp, 1.0e-4_wp]
      real(wp), parameter :: CEQ(4) = [1.0e-3_wp, 1.2e-4_wp, 1.0e-3_wp, -1.0e-3_wp]
      real(wp), parameter :: SEED = 1.0e-9_wp, GAM = 10.0_wp, TEND = 600.0_wp
      real(wp) :: c, exact
      integer :: l, m, n, nst

      do m = 1, 4
         c = max(C0(m), SEED)
         exact = CEQ(m)*c/(c + (CEQ(m) - c)*exp(-GAM*CEQ(m)*TEND))
         do l = 0, 3
            nst = 10**l
            c = C0(m)
            do n = 1, nst
               c = frazil_conc_after(c, CEQ(m), GAM*TEND/real(nst, wp), SEED)
            end do
            call check(error, abs(c - exact) < 1.0e-10_wp*exact, "the step is exact for any step length")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_growth_exact

   subroutine test_kinetics_bounds(error)
      !! For steps from tiny to huge: growth stays in [c0, c_eq], melt in [max(c_eq, 0), c0].
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: SEED = 1.0e-9_wp
      real(wp), parameter :: CSTART(4) = [0.0_wp, 1.0e-12_wp, 1.0e-6_wp, 9.9e-4_wp]
      real(wp) :: a, c1, c0
      integer :: n, m

      do n = -6, 12
         a = 10.0_wp**n
         do m = 1, 4
            c0 = CSTART(m)
            c1 = frazil_conc_after(c0, 1.0e-3_wp, a, SEED)
            call check(error, c1 >= c0 .and. c1 <= 1.0e-3_wp, "growth never passes the freezing point")
            if (allocated(error)) return
         end do
         c1 = frazil_conc_after(2.0e-3_wp, 1.0e-3_wp, a, SEED)
         call check(error, c1 >= 1.0e-3_wp*(1.0_wp - RND) .and. c1 <= 2.0e-3_wp*(1.0_wp + RND), &
                    "partial melt stops at the freezing point")
         if (allocated(error)) return
         c1 = frazil_conc_after(1.0e-4_wp, -1.0_wp, a, SEED)
         call check(error, c1 >= 0.0_wp .and. c1 <= 1.0e-4_wp, "melt in warm water stays non-negative")
         if (allocated(error)) return
         c1 = frazil_conc_after(-1.0e-7_wp, -1.0_wp, a, SEED)
         call check(error, c1 >= 0.0_wp, "a negative input is filled")
         if (allocated(error)) return
      end do
      c1 = frazil_conc_after(1.0e-4_wp, -1.0_wp, 1.0e12_wp, SEED)
      call check(error, c1 < 1.0e-12_wp, "fast melt removes the crystals")
      if (allocated(error)) return
      c1 = frazil_conc_after(0.0_wp, -1.0_wp, 1.0_wp, SEED)
      call check(error, c1 <= 0.0_wp, "no crystals appear in warm water")
      if (allocated(error)) return
      c1 = frazil_conc_after(0.0_wp, 1.0e-3_wp, 1.0e-3_wp, SEED)
      call check(error, abs(c1 - SEED) < 1.0e-5_wp*SEED, "supercooled clear water starts from the seed")
   end subroutine test_kinetics_bounds

   subroutine test_fits(error)
      !! Rise speed at the two run sizes, its joint at 1.27 mm, the edge factor, the 1/R**2 growth law.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: g1, g2

      call check(error, abs(frazil_rise_speed(0.5e-3_wp) - 2.025e-3_wp) < 1.0e-12_wp, "R = 0.5 mm rises at 2.025 mm/s")
      if (allocated(error)) return
      call check(error, abs(frazil_rise_speed(0.2e-3_wp) - 4.585e-4_wp) < 1.0e-6_wp, "R = 0.2 mm rises at 0.459 mm/s")
      if (allocated(error)) return
      call check(error, abs(frazil_rise_speed(0.6349e-3_wp) - frazil_rise_speed(0.6351e-3_wp)) < 2.0e-5_wp, &
                 "the two branches meet")
      if (allocated(error)) return
      call check(error, abs(frazil_edge_factor(0.02_wp) - 1.0358_wp) < 1.0e-3_wp, "edge factor at a = 0.02")
      if (allocated(error)) return
      g1 = frazil_growth_rate(0.5e-3_wp, 0.02_wp, 1.0_wp, 1.1_wp)
      g2 = frazil_growth_rate(0.25e-3_wp, 0.02_wp, 1.0_wp, 1.1_wp)
      call check(error, abs(g2/g1 - 4.0_wp) < 1.0e-12_wp .and. abs(g1 - 1.1_wp*1.4e-7_wp/(0.02_wp*0.25e-6_wp)) < 1.0e-12_wp*g1, &
                 "Gamma = f kappa rho/rho_i / (a R**2)")
   end subroutine test_fits

   subroutine test_one_disc(error)
      !! One disc, 1 mm across and 20 um thick, 0.01 K supercooled. Rees Jones and Wells (2015), eqs. 9 and
      !! 38: it takes up `4 pi R f k dT` watts, `f(0.02) = 0.5178`. Its relative mass growth is `Gamma c_eq`.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: PI = 3.14159265358979_wp, R = 0.5e-3_wp, THICK = 2.0e-5_wp, DT_SUP = 0.01_wp
      real(wp), parameter :: CP = 3991.87_wp, K_WATER = 1.4e-7_wp*RHO_WATER*CP, F = 0.5178_wp
      real(wp) :: mass, dmdt, gam

      mass = RHOI*PI*R*R*THICK
      dmdt = 4.0_wp*PI*R*F*K_WATER*DT_SUP/LF
      gam = frazil_growth_rate(R, THICK/(2.0_wp*R), frazil_edge_factor(THICK/(2.0_wp*R)), RHO_WATER/RHOI)
      call check(error, abs(gam*CP*DT_SUP/LF/(dmdt/mass) - 1.0_wp) < 1.0e-3_wp, "Gamma c_eq = dM/dt / M")
   end subroutine test_one_disc

   ! ------------------------------------------------------------------
   ! column kernel
   ! ------------------------------------------------------------------

   subroutine irregular(cc)
      !! Columns that differ: supercooled and warm layers, crystals (some negative), vanished layers in the
      !! middle, at the bed and at the top, one 1 cm layer.
      type(column_case_t), intent(inout) :: cc
      integer :: i, j, k
      real(wp) :: r

      associate (h => cc%ms%h_layer, t => cc%ms%tracers(cc%ms%idx_temperature)%c, c => cc%ms%tracers(cc%fz%idx)%c)
         do k = 1, NZ
            do j = 1, size(h, 2)
               do i = 1, size(h, 1)
                  r = real(modulo(37*i + 101*j + 59*k, 97), wp)/97.0_wp
                  h(i, j, k) = 1.0_wp + 20.0_wp*r
                  t(i, j, k) = t(i, j, k) + 0.4_wp*(r - 0.6_wp)
                  c(i, j, k) = 1.0e-3_wp*max(modulo(7.0_wp*r, 1.0_wp) - 0.3_wp, -1.0e-3_wp)
                  if (modulo(i, 3) == 0 .and. (k == 4 .or. k == 5)) h(i, j, k) = 0.5_wp*H_VANISHED
                  if (modulo(j, 2) == 0 .and. k >= NZ - 1) h(i, j, k) = 0.5_wp*H_VANISHED
                  if (modulo(i + j, 4) == 0 .and. k == 1) h(i, j, k) = 0.5_wp*H_VANISHED
                  if (modulo(i, 4) == 1 .and. k == 6) h(i, j, k) = 0.01_wp
               end do
            end do
         end do
      end associate
   end subroutine irregular

   subroutine test_heat_closure(error)
      !! Every column, 200 steps: d(ocean heat) - Lf d(suspended ice) = bank; budget mirror = d(h T).
      type(error_type), allocatable, intent(out) :: error
      type(column_case_t) :: cc
      type(ocean_ice_frazil_config_t) :: cfg
      real(wp), allocatable :: q0(:, :), m0(:, :)
      real(wp) :: scl, worst, worst_b, dq, moved
      integer :: i, j

      call setup(cc, cfg)
      call irregular(cc)
      allocate (q0(cc%grid%nx_total, cc%grid%ny_total), m0(cc%grid%nx_total, cc%grid%ny_total))
      do j = 1, size(q0, 2)
         do i = 1, size(q0, 1)
            q0(i, j) = sensible(cc, i, j)
            m0(i, j) = ice_mass(cc, i, j)
         end do
      end do
      call run(cc, 200)
      worst = 0.0_wp
      worst_b = 0.0_wp
      moved = 0.0_wp
      do j = NG + 1, NG + NYP
         do i = NG + 1, NG + NXP
            dq = sensible(cc, i, j) - q0(i, j)
            scl = max(abs(q0(i, j)), 1.0_wp)
            worst = max(worst, abs(dq - LF*(ice_mass(cc, i, j) - m0(i, j)) - cc%bank(i, j))/scl)
            worst_b = max(worst_b, abs(dq - RHO_WATER*cc%eos%c_p*cc%budget(i, j, 1))/scl)
            moved = max(moved, cc%bank(i, j))
         end do
      end do
      call check(error, moved > 1.0e6_wp, "ice reached the bank")
      if (.not. allocated(error)) call check(error, worst < RND, "heat closes per column")
      if (.not. allocated(error)) call check(error, worst_b < RND, "the budget mirror is the ocean's heat change")
      if (.not. allocated(error)) then
         associate (c => cc%ms%tracers(cc%fz%idx)%c, h => cc%ms%h_layer)
            call check(error, all(c(NG + 1:NG + NXP, NG + 1:NG + NYP, :) >= 0.0_wp .or. &
                                  h(NG + 1:NG + NXP, NG + 1:NG + NYP, :) <= H_VANISHED), "no negative crystals are left")
         end associate
      end if
      call teardown(cc)
   end subroutine test_heat_closure

   subroutine test_rise_mass(error)
      !! No growth (`gamma = 0`): the ice that left the column is the ice in the bank, all of it in the end,
      !! over vanished layers too, and T does not move.
      type(error_type), allocatable, intent(out) :: error
      type(column_case_t) :: cc
      type(ocean_ice_frazil_config_t) :: cfg
      real(wp) :: m0, t0
      integer :: i, j

      call setup(cc, cfg)
      cc%fz%p%gamma = 0.0_wp
      cc%fz%p%pressure_dependent = .false.          ! T stays at the freezing point of `setup`
      cc%ms%tracers(cc%fz%idx)%c(:, :, 2) = 1.0e-3_wp
      cc%ms%h_layer(:, :, 4) = 0.5_wp*H_VANISHED
      cc%ms%h_layer(:, :, NZ) = 0.5_wp*H_VANISHED
      i = NG + 2
      j = NG + 2
      m0 = ice_mass(cc, i, j)
      t0 = sensible(cc, i, j)
      call run(cc, 5)
      call check(error, ice_mass(cc, i, j) > 0.01_wp*m0, "the crystals are still on their way after five steps")
      if (.not. allocated(error)) call check(error, abs(ice_mass(cc, i, j) + cc%bank(i, j)/LF - m0) < RND*m0, &
                                             "suspended plus surfaced ice is constant")
      if (.not. allocated(error)) call check(error, abs(cc%fz%surfacing(i, j)*DT*LF) <= cc%bank(i, j), &
                                             "the last step's surfacing is part of the bank")
      if (.not. allocated(error)) then
         call run(cc, 400)
         call check(error, abs(cc%bank(i, j)/LF - m0) < 1.0e-10_wp*m0, "all of it surfaces")
      end if
      if (.not. allocated(error)) call check(error, abs(sensible(cc, i, j) - t0) <= 0.0_wp, "T is untouched")
      call teardown(cc)
   end subroutine test_rise_mass

   subroutine test_steady_flux(error)
      !! Ice fed at the bed at F: the steady state carries F through a uniform c = F/(rho w), and F surfaces.
      type(error_type), allocatable, intent(out) :: error
      type(column_case_t) :: cc
      type(ocean_ice_frazil_config_t) :: cfg
      real(wp), parameter :: F = 1.0e-3_wp
      real(wp) :: cst
      integer :: i, j

      call setup(cc, cfg)
      cc%fz%p%gamma = 0.0_wp
      cc%fz%p%pressure_dependent = .false.          ! T stays at the freezing point of `setup`
      call run(cc, 2000, feed=F)
      i = NG + 1
      j = NG + 1
      cst = F/(RHO_WATER*cc%fz%p%w_rise)
      call check(error, abs(cc%fz%surfacing(i, j) - F) < 1.0e-9_wp*F, "the flux fed is the flux surfacing")
      if (.not. allocated(error)) then
         call check(error, maxval(abs(cc%ms%tracers(cc%fz%idx)%c(i, j, :) - cst)) < 1.0e-9_wp*cst, "c = F/(rho w) everywhere")
      end if
      call teardown(cc)
   end subroutine test_steady_flux

   subroutine test_rise_mixing(error)
      !! Rise against mixing under a lid: the zero-flux profile `c ~ exp(w z/K)`. The layers next to the bed
      !! carry the splitting error of the 600 s step (1% at the third layer), so the ratio is read above them.
      type(error_type), allocatable, intent(out) :: error
      type(column_case_t) :: cc
      type(ocean_ice_frazil_config_t) :: cfg
      real(wp), parameter :: KD = 0.1_wp
      real(wp) :: ratio
      integer :: k

      call setup(cc, cfg)
      cc%fz%p%gamma = 0.0_wp
      cc%fz%p%pressure_dependent = .false.          ! T stays at the freezing point of `setup`
      cc%ms%tracers(cc%fz%idx)%c = 1.0e-4_wp
      call run(cc, 1000, kd_lid=KD)
      ratio = exp(cc%fz%p%w_rise*5.0_wp/KD)
      associate (c => cc%ms%tracers(cc%fz%idx)%c(NG + 1, NG + 1, :))
         do k = 4, NZ
            call check(error, abs(c(k)/c(k - 1) - ratio) < 0.01_wp, "layer to layer c grows by exp(w h/K)")
            if (allocated(error)) exit
         end do
         if (.not. allocated(error)) call check(error, abs(sum(c) - real(NZ, wp)*1.0e-4_wp) < 1.0e-12_wp, "the lid keeps all ice")
      end associate
      call teardown(cc)
   end subroutine test_rise_mixing

   subroutine test_clamp_limit(error)
      !! Very fast growth and rise on a column supercooled throughout: T and the bank become the clamp's.
      type(error_type), allocatable, intent(out) :: error
      type(column_case_t) :: cc, cl
      type(ocean_ice_frazil_config_t) :: cfg
      integer :: i, j, k
      real(wp) :: dbank, dt_max

      call setup(cc, cfg)
      call setup(cl, cfg)
      cc%fz%p%gamma = 1.0e6_wp
      cc%fz%p%w_rise = 1.0e3_wp
      cc%fz%p%pressure_dependent = .false.
      do k = 1, NZ
         cc%ms%tracers(cc%ms%idx_temperature)%c(:, :, k) = cc%ms%tracers(cc%ms%idx_temperature)%c(:, :, k) - 0.01_wp*real(k, wp)
      end do
      cl%ms%tracers(cl%ms%idx_temperature)%c = cc%ms%tracers(cc%ms%idx_temperature)%c
      call run(cc, 40)
      associate (ms => cl%ms, bank => cl%bank, budget => cl%budget)
         !$omp target enter data map(to: ms)
         call ms%enter_data()
         !$omp target enter data map(to: bank, budget)
         call ice_frazil_accumulate_column(cl%grid, cl%eos, ms, bank, budget, .false., .false.)
         !$omp target update from(bank)
         !$omp target exit data map(delete: bank, budget)
         call ms%exit_data()
         !$omp target exit data map(delete: ms)
      end associate
      i = NG + 3
      j = NG + 3
      dbank = abs(cc%bank(i, j) - cl%bank(i, j))/cl%bank(i, j)
      dt_max = maxval(abs(cc%ms%tracers(cc%ms%idx_temperature)%c(i, j, :) - eos_freezing_point(cc%eos, S0, 0.0_wp)))
      call check(error, cl%bank(i, j) > 1.0e6_wp .and. dbank < 1.0e-5_wp, "the bank is the clamp's")
      if (.not. allocated(error)) call check(error, dt_max < 1.0e-6_wp, "T ends at the freezing point")
      call teardown(cc)
      call teardown(cl)
   end subroutine test_clamp_limit

   subroutine test_melt_rising(error)
      !! Crystals released below a warm layer: some melt there and cool it, less surfaces than was released.
      type(error_type), allocatable, intent(out) :: error
      type(column_case_t) :: cc
      type(ocean_ice_frazil_config_t) :: cfg
      real(wp) :: m0, t_warm
      integer :: i, j

      call setup(cc, cfg)
      cc%fz%p%pressure_dependent = .false.
      cc%ms%tracers(cc%fz%idx)%c(:, :, 2) = 1.0e-3_wp
      t_warm = cc%ms%tracers(cc%ms%idx_temperature)%c(1, 1, 5) + 0.02_wp
      cc%ms%tracers(cc%ms%idx_temperature)%c(:, :, 5) = t_warm
      i = NG + 1
      j = NG + 2
      m0 = ice_mass(cc, i, j)
      call run(cc, 300)
      call check(error, cc%bank(i, j)/LF < 0.8_wp*m0 .and. cc%bank(i, j)/LF > 0.1_wp*m0, "part of the ice melts below")
      if (.not. allocated(error)) then
         call check(error, cc%ms%tracers(cc%ms%idx_temperature)%c(i, j, 5) < t_warm - 1.0e-3_wp, "the warm layer cooled")
      end if
      call teardown(cc)
   end subroutine test_melt_rising

   subroutine test_warm_surface(error)
      !! Crystals in a top layer 0.5 K too warm. A trace: nothing is banked (melt of existing ice stays on),
      !! heat closes. More ice than the layer can melt: it ends at its freezing point, the rest is banked.
      !! No growth or melt in suspension (`gamma = 0`), which would hide the melt at the surface.
      type(error_type), allocatable, intent(out) :: error
      type(column_case_t) :: cc
      type(ocean_ice_frazil_config_t) :: cfg
      real(wp) :: q0, m0, t_f, t_top
      integer :: i, j

      i = NG + 1
      j = NG + 1
      call setup(cc, cfg)
      cc%fz%p%pressure_dependent = .false.
      cc%fz%p%gamma = 0.0_wp
      t_f = cc%ms%tracers(cc%ms%idx_temperature)%c(i, j, NZ)
      cc%ms%tracers(cc%ms%idx_temperature)%c(:, :, NZ) = t_f + 0.5_wp
      cc%ms%tracers(cc%fz%idx)%c(:, :, NZ) = 1.0e-6_wp
      q0 = sensible(cc, i, j)
      m0 = ice_mass(cc, i, j)
      call run(cc, 1)
      call check(error, cc%bank(i, j) <= 0.0_wp .and. cc%fz%surfacing(i, j) <= 0.0_wp, "a trace does not reach the ice")
      if (.not. allocated(error)) then
         call check(error, abs(sensible(cc, i, j) - q0 - LF*(ice_mass(cc, i, j) - m0)) < RND*abs(q0), &
                    "its latent heat is in the layer")
      end if
      if (.not. allocated(error)) then
         cc%ms%tracers(cc%ms%idx_temperature)%c(:, :, NZ) = t_f + 0.5_wp
         cc%ms%tracers(cc%fz%idx)%c(:, :, NZ) = 0.05_wp
         q0 = sensible(cc, i, j) - LF*ice_mass(cc, i, j)
         call run(cc, 1)
         t_top = cc%ms%tracers(cc%ms%idx_temperature)%c(i, j, NZ)
         call check(error, cc%bank(i, j) > 0.0_wp .and. abs(t_top - t_f) < 1.0e-10_wp, "the rest is banked at T_f")
         if (.not. allocated(error)) then
            q0 = sensible(cc, i, j) - LF*ice_mass(cc, i, j) - q0
            call check(error, abs(q0 - cc%bank(i, j)) < 1.0e-9_wp*cc%bank(i, j), "heat closes with the bank")
         end if
      end if
      call teardown(cc)
   end subroutine test_warm_surface

   subroutine test_nan(error)
      !! A NaN temperature is not laundered into a finite one, and does not reach the other columns.
      type(error_type), allocatable, intent(out) :: error
      type(column_case_t) :: cc
      type(ocean_ice_frazil_config_t) :: cfg
      integer :: i, j

      call setup(cc, cfg)
      i = NG + 2
      j = NG + 3
      cc%ms%tracers(cc%ms%idx_temperature)%c(i, j, 3) = ieee_value(0.0_wp, ieee_quiet_nan)
      cc%ms%tracers(cc%fz%idx)%c(i + 1, j, 3) = ieee_value(0.0_wp, ieee_quiet_nan)
      call run(cc, 2)
      call check(error, ieee_is_nan(cc%ms%tracers(cc%ms%idx_temperature)%c(i, j, 3)), "a NaN T stays NaN")
      if (.not. allocated(error)) call check(error, ieee_is_nan(cc%bank(i + 1, j)), "a NaN crystal fraction reaches the bank")
      if (.not. allocated(error)) call check(error,.not. ieee_is_nan(cc%bank(i + 2, j)), "the neighbour is finite")
      call teardown(cc)
   end subroutine test_nan

   subroutine test_ghosts_land(error)
      !! Halo cells and dry columns keep every bit.
      type(error_type), allocatable, intent(out) :: error
      type(column_case_t) :: cc
      type(ocean_ice_frazil_config_t) :: cfg
      real(wp), allocatable :: t0(:, :, :), c0(:, :, :)
      logical, allocatable :: keep(:, :)
      integer :: k

      call setup(cc, cfg)
      call irregular(cc)
      cc%ms%wet_mask(NG + 3, NG + 2) = 0.0_wp
      allocate (keep(cc%grid%nx_total, cc%grid%ny_total), source=.true.)
      keep(NG + 1:NG + NXP, NG + 1:NG + NYP) = .false.
      keep(NG + 3, NG + 2) = .true.
      t0 = cc%ms%tracers(cc%ms%idx_temperature)%c
      c0 = cc%ms%tracers(cc%fz%idx)%c
      call run(cc, 3)
      do k = 1, NZ
         call check(error, all(.not. keep .or. (abs(cc%ms%tracers(cc%ms%idx_temperature)%c(:, :, k) - t0(:, :, k)) <= 0.0_wp &
                                                .and. abs(cc%ms%tracers(cc%fz%idx)%c(:, :, k) - c0(:, :, k)) <= 0.0_wp)), &
                    "ghosts and land unchanged")
         if (allocated(error)) exit
      end do
      if (.not. allocated(error)) call check(error, all(.not. keep .or. cc%bank <= 0.0_wp), "nothing banked there")
      call teardown(cc)
   end subroutine test_ghosts_land

   subroutine test_diagnostics(error)
      !! Supercooling at the layer pressure, the column inventory and the surfacing flux.
      type(error_type), allocatable, intent(out) :: error
      type(column_case_t) :: cc
      type(ocean_ice_frazil_config_t) :: cfg
      real(wp), allocatable :: b3(:, :, :), b2(:, :, :), wet(:, :)
      real(wp) :: p, sc, miss
      integer :: i, j

      call setup(cc, cfg)
      miss = ieee_value(0.0_wp, ieee_quiet_nan)
      cc%ms%h_layer(:, :, 5) = 0.5_wp*H_VANISHED
      cc%ms%tracers(cc%fz%idx)%c = 2.0e-4_wp
      allocate (b3(cc%grid%nx_total, cc%grid%ny_total, NZ), b2(cc%grid%nx_total, cc%grid%ny_total, 1), source=0.0_wp)
      allocate (wet(cc%grid%nx_total, cc%grid%ny_total), source=1.0_wp)
      wet(1, 1) = 0.0_wp
      i = NG + 1
      j = NG + 1
      associate (ms => cc%ms)
         !$omp target enter data map(to: ms)
         call ms%enter_data()
         call cc%fz%enter_data()
         !$omp target enter data map(to: b3, b2, wet)
         call frazil_supercooling(cc%fz, ms, cc%eos, wet, miss, b3)
         call frazil_inventory(cc%fz, ms, wet, miss, b2)
         !$omp target update from(b3, b2)
         p = GRAVITY*cc%eos%rho0*(2.5_wp + 25.0_wp + 0.5_wp*H_VANISHED)
         sc = eos_freezing_point(cc%eos, S0, p) - eos_freezing_point(cc%eos, S0, 0.0_wp)
         call check(error, sc < 0.0_wp .and. abs(b3(i, j, 2) - sc) < 1.0e-10_wp, "supercooling at the layer pressure")
         if (.not. allocated(error)) call check(error, ieee_is_nan(b3(i, j, 5)), "a vanished layer is missing")
         if (.not. allocated(error)) call check(error, ieee_is_nan(b3(1, 1, 2)), "a land column is missing")
         if (.not. allocated(error)) call check(error, abs(b2(i, j, 1) - RHO_WATER*35.0_wp*2.0e-4_wp) < 1.0e-10_wp, "inventory")
         if (.not. allocated(error)) call check(error, ieee_is_nan(b2(1, 1, 1)), "land is missing")
         call frazil_surfacing(cc%fz, wet, miss, b2)
         !$omp target update from(b2)
         if (.not. allocated(error)) call check(error, abs(b2(i, j, 1)) <= 0.0_wp, "no surfacing before the first step")
         !$omp target exit data map(delete: b3, b2, wet)
         call cc%fz%exit_data()
         call ms%exit_data()
         !$omp target exit data map(delete: ms)
      end associate
      call teardown(cc)
   end subroutine test_diagnostics

end module test_ice_frazil_suspended
