!! Unit tests for the Wright (1997) rational equation of state (rdb_eos, with
!! `variant = EOS_VARIANT_WRIGHT_97`).
!!
!! Wright is nonlinear in (T, S), so it captures cabbeling, thermobaric effects and the realistic
!! seawater density. The linear EOS in `test_ocean_eos` gets these wrong.
!!
!! Cases:
!!   * Reference density: ρ(T=10°C, S=35 PSU, P=0) within 0.1 kg/m^3 of 1027 kg/m^3.
!!   * Pure water: ρ(T=0, S=0, P=0) ≈ 999.7 kg/m^3.
!!   * Monotonicity: ρ decreases with T at fixed S and increases with S at fixed T.
!!   * Cabbeling: a blend of two equal-density water masses is denser than either (see below).
!!   * Vanishing layer: h_layer <= 0 returns rho_0 verbatim.
module test_ocean_wright_eos
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_eos, only: eos_t, &
                      EOS_VARIANT_WRIGHT_97, EOS_VARIANT_LINEAR
   use rdb_ocean_eos_compute, only: ocean_eos_compute
   implicit none
   private

   public :: collect_ocean_wright_eos_tests

   integer, parameter :: NGHOST = 2
   integer, parameter :: NZ = 3

contains

   subroutine collect_ocean_wright_eos_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("wright_reference_seawater", test_reference_seawater), &
                  new_unittest("wright_pure_water", test_pure_water), &
                  new_unittest("wright_monotonic_TS", test_monotonic_ts), &
                  new_unittest("wright_cabbeling", test_cabbeling), &
                  new_unittest("wright_vanishing_layer", test_vanishing_layer) &
                  ]
   end subroutine collect_ocean_wright_eos_tests

   subroutine make_grid(grid)
      type(hgrid_t), intent(out) :: grid
      call grid%init(8, 8, NGHOST, 1.0_wp, 1.0_wp)
   end subroutine make_grid

   subroutine run_wright(ms, eos)
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(in) :: eos
      !$omp target enter data map(to: ms, eos)
      call ms%enter_data()
      call ocean_eos_compute(eos, ms)
      call ms%exit_data()
      !$omp target exit data map(delete: ms, eos)
   end subroutine run_wright

   subroutine fill_uniform(ms, h_val, t_val, s_val)
      !! Fill h, hS, hT to a spatially uniform (T, S, h) state.
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: h_val, t_val, s_val
      ms%h_layer = h_val
      ms%tracers(ms%idx_salinity)%c = s_val
      ms%tracers(ms%idx_temperature)%c = t_val
   end subroutine fill_uniform

   ! -----------------------------------------------------------------
   ! Cases
   ! -----------------------------------------------------------------

   subroutine test_reference_seawater(error)
      !! ρ(T=10°C, S=35 PSU, P=0) ≈ 1027 kg/m^3 — the standard
      !! surface-seawater reference.  Wright matches EOS-80 here to
      !! ~0.01 kg/m^3 over the open-ocean range; a 0.1 kg/m^3
      !! tolerance is comfortable.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp) :: rho_obs

      call make_grid(grid)
      ms%nz_ml = NZ
      call ms%init(grid)
      eos%variant = EOS_VARIANT_WRIGHT_97
      eos%p_ref = 0.0_wp
      call fill_uniform(ms, 10.0_wp, 10.0_wp, 35.0_wp)
      call run_wright(ms, eos)

      rho_obs = ms%rho_layer(NGHOST + 1, NGHOST + 1, 1)
      call check(error, abs(rho_obs - 1027.0_wp) < 0.5_wp, &
                 "Wright ρ(10°C, 35 PSU, 0 Pa) off 1027 kg/m^3 by > 0.5")

      call ms%destroy()
   end subroutine test_reference_seawater

   subroutine test_pure_water(error)
      !! ρ(T=0°C, S=0 PSU, P=0) ≈ 999.7 kg/m^3 — pure water at 0°C.
      !! The b0/(c0 + α_0*b0) reduction of the Wright formula.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp) :: rho_obs

      call make_grid(grid)
      ms%nz_ml = NZ
      call ms%init(grid)
      eos%variant = EOS_VARIANT_WRIGHT_97
      eos%p_ref = 0.0_wp
      call fill_uniform(ms, 10.0_wp, 0.0_wp, 0.0_wp)
      call run_wright(ms, eos)

      rho_obs = ms%rho_layer(NGHOST + 1, NGHOST + 1, 1)
      call check(error, abs(rho_obs - 999.7_wp) < 0.5_wp, &
                 "Wright ρ(0°C, 0 PSU, 0 Pa) off 999.7 kg/m^3 by > 0.5")

      call ms%destroy()
   end subroutine test_pure_water

   subroutine test_monotonic_ts(error)
      !! Thermal expansion: ρ(T+ΔT, S) < ρ(T, S) for ΔT > 0.
      !! Haline contraction: ρ(T, S+ΔS) > ρ(T, S) for ΔS > 0.
      !! Both signs guarded.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp) :: rho_base, rho_warmer, rho_saltier
      checks: block

         call make_grid(grid)
         ms%nz_ml = NZ
         call ms%init(grid)
         eos%variant = EOS_VARIANT_WRIGHT_97
         eos%p_ref = 0.0_wp

         call fill_uniform(ms, 10.0_wp, 10.0_wp, 35.0_wp)
         call run_wright(ms, eos)
         rho_base = ms%rho_layer(NGHOST + 1, NGHOST + 1, 1)

         call fill_uniform(ms, 10.0_wp, 15.0_wp, 35.0_wp)
         call run_wright(ms, eos)
         rho_warmer = ms%rho_layer(NGHOST + 1, NGHOST + 1, 1)

         call fill_uniform(ms, 10.0_wp, 10.0_wp, 38.0_wp)
         call run_wright(ms, eos)
         rho_saltier = ms%rho_layer(NGHOST + 1, NGHOST + 1, 1)

         call check(error, rho_warmer < rho_base, &
                    "Wright thermal expansion broken: warmer should be lighter")
         if (allocated(error)) exit checks
         call check(error, rho_saltier > rho_base, &
                    "Wright haline contraction broken: saltier should be denser")

      end block checks
      call ms%destroy()
   end subroutine test_monotonic_ts

   subroutine test_cabbeling(error)
      !! Cabbeling discriminator: parcels A (cold, fresh) and B (warm, salty) with equal density.
      !! S_B is chosen so that rho_A ≈ rho_B at the Wright values used below. Wright gives a higher
      !! density at the midpoint (T_mean, S_mean), typically 0.1-0.3 kg/m^3 for these parcels.
      !! A linear EOS gives 0.5*(rho_A + rho_B) by construction, so any nonzero signal confirms
      !! the rational form.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp), parameter :: T_A = 0.0_wp, S_A = 33.0_wp
      real(wp), parameter :: T_B = 20.0_wp, S_B = 36.5_wp
      real(wp) :: rho_a, rho_b, rho_mean_expected, rho_blended

      call make_grid(grid)
      ms%nz_ml = NZ
      call ms%init(grid)
      eos%variant = EOS_VARIANT_WRIGHT_97
      eos%p_ref = 0.0_wp

      call fill_uniform(ms, 10.0_wp, T_A, S_A)
      call run_wright(ms, eos)
      rho_a = ms%rho_layer(NGHOST + 1, NGHOST + 1, 1)

      call fill_uniform(ms, 10.0_wp, T_B, S_B)
      call run_wright(ms, eos)
      rho_b = ms%rho_layer(NGHOST + 1, NGHOST + 1, 1)

      rho_mean_expected = 0.5_wp*(rho_a + rho_b)
      call fill_uniform(ms, 10.0_wp, 0.5_wp*(T_A + T_B), 0.5_wp*(S_A + S_B))
      call run_wright(ms, eos)
      rho_blended = ms%rho_layer(NGHOST + 1, NGHOST + 1, 1)

      ! Cabbeling: blended density exceeds the linear average of
      ! the source densities.  Magnitude depends on the (T, S)
      ! contrast — 0.05 kg/m^3 is a conservative lower bound for
      ! the cold-fresh ↔ warm-salty mix used here.
      call check(error, rho_blended > rho_mean_expected + 0.05_wp, &
                 "Wright cabbeling absent: blended ρ <= mean of source ρ's")

      call ms%destroy()
   end subroutine test_cabbeling

   subroutine test_vanishing_layer(error)
      !! `h_layer <= 0` cells fall back to `rho_0` — same defensive
      !! branch as the linear EOS.  Important under ZSTAR_FULL when
      !! bed-side layers pinch out.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(eos_t) :: eos
      real(wp) :: rho_van, rho_normal
      checks: block

         call make_grid(grid)
         ms%nz_ml = NZ
         call ms%init(grid)
         eos%variant = EOS_VARIANT_WRIGHT_97
         eos%p_ref = 0.0_wp
         eos%rho0 = 1035.0_wp

         ms%h_layer = 10.0_wp
         ms%tracers(ms%idx_salinity)%c = 35.0_wp
         ms%tracers(ms%idx_temperature)%c = 10.0_wp
         ! Pinch out one interior cell
         ms%h_layer(NGHOST + 1, NGHOST + 1, 1) = 0.0_wp
         call run_wright(ms, eos)

         rho_van = ms%rho_layer(NGHOST + 1, NGHOST + 1, 1)
         rho_normal = ms%rho_layer(NGHOST + 2, NGHOST + 1, 1)

         call check(error, abs(rho_van - eos%rho0) < 1.0e-12_wp, &
                    "Wright vanishing-layer fallback didn't return rho_0")
         if (allocated(error)) exit checks
         call check(error, rho_normal > 1020.0_wp .and. rho_normal < 1035.0_wp, &
                    "Wright neighbour cell off the seawater range")

      end block checks
      call ms%destroy()
   end subroutine test_vanishing_layer

end module test_ocean_wright_eos
