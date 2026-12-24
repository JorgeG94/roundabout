!! Adapted from WOMBAT-lite (Buchanan et al., CSIRO; ACCESS-NRI GFDL-generic-tracers, CC-BY-4.0, see
!! LICENSES/CC-BY-4.0-WOMBAT-lite.txt).
!! Tests of the WOMBAT-lite air-sea CO2 / O2 exchange (`rdb_wombatlite_gasex`, its place in
!! `ocean_wombatlite_source`, the input assembly `ocean_wombatlite_gas_inputs`).
!!
!! Where the expected numbers come from:
!!   * the published law, no oracle: Garcia & Gordon (1992) O2 solubility at 10 degC / S 35 and its clipping,
!!     Wanninkhof (2014) Schmidt numbers at 20 degC (their Table 1 values 668 and 568), the Wanninkhof (1992)
!!     piston velocity (31 cm h-1 at 10 m s-1 and Sc = 660), the flux sign, full ice cover => zero flux, a
!!     closed single-layer column relaxing to saturation with the discrete closed form and the e-folding `h/kw`,
!!     content conservation of the deposit into the first live layer (a dead top layer, a land column), owned
!!     cells only; the thin-layer cap on the mixed column (`max(h_top, hbl)` within the live column) and the
!!     interval-mean inputs (bitwise at ratio 1, the constant at ratio 4, the mean flux for a varying wind);
!!   * `tests/data/wombatlite_gasex_oracle.txt`: columns of the UNMODIFIED reference OM3 WOMBAT-lite code in the
!!     harness variant `D_gas` (ecosystem and gas exchange on, a closed column otherwise; the harness has an
!!     idealised coupler stand-in computing the flux from the reference's own `alpha`, `csurf`, `sc_no`): Schmidt
!!     numbers, `alpha` and `csurf` of both gases, the piston velocity, the flux and the pools after one step.
!!     Steps 13 and 37 are the predecessors of 14 and 38: the reference's flux uses the `alpha`/`csurf` stored one
!!     step (CO2: one interval) earlier, so OUR kernel is run on that lagged state and compared with it;
!!   * the engine (NetCDF builds): the carbon content of a closed basin changes by exactly the time integral of
!!     the CO2 flux, the source runs once per interval with the gas exchange on both thermo paths, knobs reach the
!!     slot, refusals. Restart: `tests/test_ocean_restart_engine.F90`, cases `wl_gasex*`.
module test_wombatlite_gasex
   use, intrinsic :: iso_fortran_env, only: int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_logger, only: global_logger
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_wombatlite_types, only: wl_params_t, wl_params_default, ocean_wombatlite_t, WL_NTRACER, WL_NAME, WL_NO3, &
                                   WL_PHY, WL_PHYFE, WL_O2, WL_ZOO, WL_ZOOFE, WL_DET, WL_DETFE, WL_CACO3, WL_DIC, &
                                   WL_ALK, WL_FE, WL_PCHL
   use rdb_wombatlite_gasex, only: wl_gasex_flux_impl, wl_gasex_deposit_impl, wl_gasex_count_nonfinite, &
                                   wl_gasex_inputs_impl, wl_gasex_accumulate_impl, wl_gasex_effective_impl, &
                                   wl_gasex_count_capped, wl_sc_co2, wl_sc_o2, wl_o2_solubility, &
                                   wl_piston_velocity, wl_piston_cap, wl_gas_flux, WL_PA_PER_ATM_STD, &
                                   WL_PA_PER_ATM_REF, WL_XO2_SOL, WL_PISTON_A
   use rdb_wombatlite_light, only: wl_light_impl
   use rdb_wombatlite_eco, only: wl_eco_impl, wl_dfe_floor_impl, wl_nsub
   use rdb_wombatlite_carbonate, only: wl_carbonate_cell
   use rdb_wombatlite, only: SIL_SURF, ocean_wombatlite_gas_accumulate
   use rdb_multilayer_state, only: multilayer_state_t
#ifndef RDB_NO_NETCDF
   use rdb_wombatlite, only: ocean_wombatlite_gas_inputs
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_atm_state, only: atm_state_t
   use rdb_ocean_bulk_forcing, only: bulk_forcing_t
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_state, only: ocean_state_t
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, engine_step, engine_step_ice, &
                               engine_step_finalize, engine_exit_data, engine_teardown
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_error_ring, only: error_ring_clear, error_ring_count, error_ring_get
#endif
   implicit none
   private

   public :: collect_wombatlite_gasex_tests

   integer, parameter :: MAXLAY = 25
   real(wp), parameter :: RHO0 = 1035.0_wp
   character(len=*), parameter :: DATA_FILE = "wombatlite_gasex_oracle.txt"
   logical, parameter :: VERBOSE_ORACLE = .false.
   real(wp), parameter :: RTOL_LAW = 1.0e-12_wp
      !! The flux law, piston velocity and Schmidt numbers given the reference's own inputs (same arithmetic).
   real(wp), parameter :: RTOL_O2_ALPHA = 1.0e-11_wp
      !! The O2 solubility and surface concentration against the reference's `alpha` / `csurf`.
   real(wp), parameter :: RTOL_CO2_CARB = 1.0e-9_wp
      !! The CO2 `alpha` and `csurf` from our carbonate solver against the reference's (the solvers agree to ~1e-10).
   real(wp), parameter :: RTOL_STEP = 1.0e-11_wp
      !! One full step (own light/ecosystem with the reference carbonate fields, the reference's flux deposited)
      !! against the reference's pools.
   real(wp), parameter :: RTOL_LAG = 1.0e-11_wp
      !! Our flux kernel on the reference's lagged state against the reference's flux, relative to the size `kw csurf`
      !! of the two terms of the flux (measured 1e-13 for CO2, 1e-15 for O2 and the piston velocity).

   type :: gx_record_t
      !! One column at one step of the oracle (bottom-up, live layers only).
      integer :: step = 0
      integer :: ic = 0, jc = 0
         !! Column of the harness grid.
      integer :: nlive = 0
      real(wp) :: hbl = 0.0_wp, par0 = 0.0_wp, zeuphot = 0.0_wp
      real(wp) :: wind = 0.0_wp, ice = 0.0_wp, xco2 = 0.0_wp, xo2 = 0.0_wp
      real(wp) :: ref1(6) = 0.0_wp
         !! alpha_c csurf_c sc_c alpha_o csurf_o sc_o after this step.
      real(wp) :: ref0(6) = 0.0_wp
         !! The same after the previous step (what this step's flux used).
      real(wp) :: flux(4) = 0.0_wp
         !! stf_dic stf_o2 kw_dic kw_o2 of this step.
      real(wp) :: dz(MAXLAY) = 0.0_wp, temp(MAXLAY) = 0.0_wp, salt(MAXLAY) = 0.0_wp
      real(wp) :: x0(WL_NTRACER, MAXLAY) = 0.0_wp
      real(wp) :: x1(WL_NTRACER, MAXLAY) = 0.0_wp
      real(wp) :: carb(5, MAXLAY) = 0.0_wp
   end type gx_record_t

contains

   subroutine collect_wombatlite_gasex_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("gasex_o2_solubility_garcia_gordon", test_o2_solubility), &
                  new_unittest("gasex_schmidt_numbers_wanninkhof_2014", test_schmidt), &
                  new_unittest("gasex_piston_velocity_wanninkhof_1992", test_piston), &
                  new_unittest("gasex_flux_sign_ice_land_ghosts", test_flux_sign_ice), &
                  new_unittest("gasex_deposit_conserves_content", test_deposit_conservation), &
                  new_unittest("gasex_closed_column_relaxes_to_saturation", test_relaxation), &
                  new_unittest("gasex_thin_layer_cannot_overshoot_saturation", test_thin_layer), &
                  new_unittest("gasex_thin_layer_cap_uses_the_mixed_column", test_cap_mixed_column), &
                  new_unittest("gasex_interval_mean_inputs", test_interval_mean), &
                  new_unittest("gasex_nonfinite_input_is_flagged", test_nonfinite), &
                  new_unittest("gasex_inputs_kernel", test_inputs), &
                  new_unittest("gasex_vs_oracle", test_oracle), &
                  new_unittest("gasex_slot_off_is_inert", test_slot_off) &
#ifndef RDB_NO_NETCDF
                  , new_unittest("gasex_knobs_reach_the_slot", test_knob_plumbing) &
                  , new_unittest("gasex_refusals", test_refusals) &
                  , new_unittest("gasex_engine_closes_carbon_budget", test_engine) &
#endif
                  ]
   end subroutine collect_wombatlite_gasex_tests

   pure function rel_err(a, b, atol) result(e)
      !! `|a-b| / max(|b|, atol)`.
      real(wp), intent(in) :: a, b, atol
      real(wp) :: e
      e = abs(a - b)/max(abs(b), atol)
   end function rel_err

   ! ------------------------------------------------------------------
   ! The published law
   ! ------------------------------------------------------------------

   subroutine test_o2_solubility(error)
      !! Garcia & Gordon (1992) Eq. 8, combined fit, Table 1 coefficients: at 10 degC, S = 35, `C* = 6.31477`
      !! cm3 dm-3 = 0.282015 mol m-3 (x 0.20946 below `alpha`); decreasing with T and S; clipped to their range;
      !! NaN in, NaN out.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: a10, nan

      a10 = wl_o2_solubility(10.0_wp, 35.0_wp)*WL_XO2_SOL
      call check(error, abs(a10 - 0.282015_wp) <= 1.0e-6_wp, "saturation at 10 degC, S = 35 must be 0.282015 mol m-3")
      if (allocated(error)) return
      call check(error, wl_o2_solubility(20.0_wp, 35.0_wp) < wl_o2_solubility(10.0_wp, 35.0_wp), "falls with T")
      if (allocated(error)) return
      call check(error, wl_o2_solubility(10.0_wp, 38.0_wp) < wl_o2_solubility(10.0_wp, 35.0_wp), "falls with S")
      if (allocated(error)) return
      call check(error, wl_o2_solubility(-5.0_wp, 35.0_wp) == wl_o2_solubility(0.0_wp, 35.0_wp), "T clipped below at 0")
      if (allocated(error)) return
      call check(error, wl_o2_solubility(55.0_wp, 35.0_wp) == wl_o2_solubility(40.0_wp, 35.0_wp), "T clipped above at 40")
      if (allocated(error)) return
      call check(error, wl_o2_solubility(10.0_wp, 60.0_wp) == wl_o2_solubility(10.0_wp, 42.0_wp), "S clipped above at 42")
      if (allocated(error)) return
      call check(error, wl_o2_solubility(10.0_wp, -3.0_wp) == wl_o2_solubility(10.0_wp, 0.0_wp), "S clipped below at 0")
      if (allocated(error)) return
      nan = ieee_value(1.0_wp, ieee_quiet_nan)
      call check(error,.not. ieee_is_finite(wl_o2_solubility(nan, 35.0_wp)), "NaN T must give NaN, not a clipped value")
      if (allocated(error)) return
      call check(error,.not. ieee_is_finite(wl_o2_solubility(10.0_wp, nan)), "NaN S must give NaN, not a clipped value")
   end subroutine test_o2_solubility

   subroutine test_schmidt(error)
      !! Wanninkhof (2014) Table 1 (seawater): 668 (CO2) and 568 (O2) at 20 degC, the constant term at 0 degC.
      type(error_type), allocatable, intent(out) :: error

      call check(error, abs(wl_sc_co2(20.0_wp) - 668.0_wp) < 0.5_wp, "Sc(CO2, 20 degC) must be 668")
      if (allocated(error)) return
      call check(error, abs(wl_sc_o2(20.0_wp) - 568.0_wp) < 0.5_wp, "Sc(O2, 20 degC) must be 568")
      if (allocated(error)) return
      call check(error, wl_sc_co2(0.0_wp) == 2116.8_wp, "Sc(CO2, 0 degC) must be the constant term")
      if (allocated(error)) return
      call check(error, wl_sc_o2(0.0_wp) == 1920.4_wp, "Sc(O2, 0 degC) must be the constant term")
   end subroutine test_schmidt

   subroutine test_piston(error)
      !! 10 m s-1 at Sc = 660: 0.31 x 100 cm h-1 = 31 cm h-1 = 8.6111e-5 m s-1; varies as `sqrt(660/Sc)`, `u^2` and
      !! the open-water fraction; zero under full ice cover.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: k0

      k0 = wl_piston_velocity(100.0_wp, 1.0_wp, 660.0_wp)
      call check(error, rel_err(k0, 0.31_wp*100.0_wp/3.6e5_wp, 1.0e-300_wp) < 1.0e-14_wp, "kw(10 m/s, Sc 660)")
      if (allocated(error)) return
      call check(error, abs(k0 - 8.6111e-5_wp) < 1.0e-9_wp, "kw(10 m/s, Sc 660) = 31 cm/h")
      if (allocated(error)) return
      call check(error, rel_err(wl_piston_velocity(100.0_wp, 1.0_wp, 2640.0_wp), 0.5_wp*k0, 1.0e-300_wp) < 1.0e-14_wp, &
                 "Sc x 4 halves kw")
      if (allocated(error)) return
      call check(error, rel_err(wl_piston_velocity(400.0_wp, 1.0_wp, 660.0_wp), 4.0_wp*k0, 1.0e-300_wp) < 1.0e-14_wp, &
                 "kw goes as the wind squared")
      if (allocated(error)) return
      call check(error, rel_err(wl_piston_velocity(100.0_wp, 0.25_wp, 660.0_wp), 0.25_wp*k0, 1.0e-300_wp) < 1.0e-14_wp, &
                 "kw goes as the open-water fraction")
      if (allocated(error)) return
      call check(error, wl_piston_velocity(100.0_wp, 0.0_wp, 660.0_wp) == 0.0_wp, "full ice cover: kw = 0")
      if (allocated(error)) return
      call check(error, abs(WL_PISTON_A - 0.31_wp/3.6e5_wp) == 0.0_wp, "the coefficient is Wanninkhof's 0.31")
      if (allocated(error)) return
      call check(error, 101325.0_wp/WL_PA_PER_ATM_STD == 1.0_wp, "the standard atmosphere converts 101325 Pa to exactly 1 atm")
      if (allocated(error)) return
      call check(error, rel_err(1.0_wp/WL_PA_PER_ATM_REF, 9.7561e-6_wp, 1.0e-300_wp) < 1.0e-5_wp, &
                 "pa_per_atm = 102500 reproduces the reference's 9.7561e-6 factor")
   end subroutine test_piston

   ! ------------------------------------------------------------------
   ! The kernels on a small block
   ! ------------------------------------------------------------------

   subroutine fill_block(nx, ny, nz, h, zw, temp, salt, no3, dic, alk, o2, ktop)
      !! A block of `nz` 10 m layers, T = 15, S = 35, realistic nitrate and alkalinity, DIC and O2 low (undersaturated
      !! for `i <= 3`) or high (supersaturated for `i >= 4`) in every layer, `zw` the lower-interface depth from the
      !! top (bottom-up storage, layer `nz` is the surface). Column (3, 3) is land (no live layer); column (4, 3)
      !! has a dead top layer (the flux must land one layer down).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(out) :: h(nx, ny, nz), zw(nx, ny, nz), temp(nx, ny, nz), salt(nx, ny, nz)
      real(wp), intent(out) :: no3(nx, ny, nz), dic(nx, ny, nz), alk(nx, ny, nz), o2(nx, ny, nz)
      integer, intent(out) :: ktop(nx, ny)
      integer :: i, j, k

      do k = 1, nz
         do j = 1, ny
            do i = 1, nx
               h(i, j, k) = 10.0_wp
               zw(i, j, k) = 10.0_wp*real(nz - k + 1, wp)
               temp(i, j, k) = 15.0_wp
               salt(i, j, k) = 35.0_wp
               no3(i, j, k) = 5.0e-6_wp
               alk(i, j, k) = 2.3e-3_wp
               dic(i, j, k) = merge(1.7e-3_wp, 2.2e-3_wp, i <= 3)
               o2(i, j, k) = merge(1.0e-4_wp, 4.0e-4_wp, i <= 3)
            end do
         end do
      end do
      h(3, 3, :) = 0.0_wp
      h(4, 3, nz) = 0.0_wp
      zw(4, 3, nz - 1) = 10.0_wp      ! the light sweep starts at the first live layer
      ktop = nz
   end subroutine fill_block

   subroutine test_flux_sign_ice(error)
      !! Undersaturated surface water takes the gas up (flux > 0), supersaturated releases it (flux < 0), for CO2
      !! and O2; a full-ice column and a land column get exactly zero; cells outside the owned range are not written
      !! (a sentinel survives, and a NaN there is not read).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 7, NY = 6, NZ = 4
      real(wp), parameter :: DT = 3600.0_wp
      real(wp) :: h(NX, NY, NZ), zw(NX, NY, NZ), t(NX, NY, NZ), s(NX, NY, NZ), no3(NX, NY, NZ), dic(NX, NY, NZ)
      real(wp) :: alk(NX, NY, NZ), o2(NX, NY, NZ)
      real(wp) :: u10sq(NX, NY), openw(NX, NY), patm(NX, NY), sd(NX, NY), so(NX, NY), kc(NX, NY), ko(NX, NY)
      real(wp) :: hbl(NX, NY), cap(NX, NY)
      integer :: ktop(NX, NY), i, j
      logical :: ok_sign, ok_ghost

      call fill_block(NX, NY, NZ, h, zw, t, s, no3, dic, alk, o2, ktop)
      u10sq = 100.0_wp
      openw = 1.0_wp
      openw(5, 4) = 0.0_wp
      patm = 1.0_wp
      sd = -999.0_wp
      so = -999.0_wp
      kc = -999.0_wp
      ko = -999.0_wp
      hbl = 0.0_wp
      cap = 0.0_wp
      ! a NaN wind in a GHOST cell must not matter (never read)
      u10sq(1, 1) = ieee_value(1.0_wp, ieee_quiet_nan)
      !$omp target data map(to: h, zw, t, s, no3, dic, alk, o2, ktop, u10sq, openw, patm, hbl) map(tofrom: sd, so, kc, ko, cap)
      call wl_gasex_flux_impl(NX, NY, NZ, 2, 6, 2, 5, DT, RHO0, 4.0e-4_wp, 0.21_wp, .false., SIL_SURF, h, ktop, zw, t, s, &
                              no3, dic, alk, o2, u10sq, openw, patm, hbl, sd, so, kc, ko, cap)
      !$omp end target data
      ok_sign = .true.
      ok_ghost = .true.
      do j = 2, 5
         do i = 2, 6
            if (i == 3 .and. j == 3) then
               if (sd(i, j) /= 0.0_wp .or. so(i, j) /= 0.0_wp .or. kc(i, j) /= 0.0_wp) ok_sign = .false.   ! land
            else if (i == 5 .and. j == 4) then
               if (sd(i, j) /= 0.0_wp .or. so(i, j) /= 0.0_wp) ok_sign = .false.                           ! full ice
            else if (i <= 3) then
               if (.not. (sd(i, j) > 0.0_wp .and. so(i, j) > 0.0_wp)) ok_sign = .false.                    ! uptake
            else
               if (.not. (sd(i, j) < 0.0_wp .and. so(i, j) < 0.0_wp)) ok_sign = .false.                    ! release
            end if
         end do
      end do
      do j = 1, NY
         do i = 1, NX
            if (i < 2 .or. i > 6 .or. j < 2 .or. j > 5) then
               if (sd(i, j) /= -999.0_wp .or. so(i, j) /= -999.0_wp .or. kc(i, j) /= -999.0_wp) ok_ghost = .false.
            end if
         end do
      end do
      call check(error, ok_sign, "flux sign: uptake when undersaturated, release when supersaturated, zero on ice and land")
      if (allocated(error)) return
      call check(error, ok_ghost, "cells outside the owned range must not be written")
      if (allocated(error)) return
      ! The dead top layer: column (4,3) takes its state from layer NZ-1 (same values here), so the flux equals its
      ! neighbour column (4,2) bitwise.
      call check(error, sd(4, 3) == sd(4, 2) .and. so(4, 3) == so(4, 2), &
                 "a dead top layer: the flux is evaluated on the first live layer")
   end subroutine test_flux_sign_ice

   subroutine test_deposit_conservation(error)
      !! The content `Rho_0 sum_k h dc` a column gains from the deposit is exactly `F dt`: into the first live layer
      !! (the layer below a dead top layer for column (4,3)), nothing into the other layers, nothing into the land
      !! column, nothing outside the owned range.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 7, NY = 6, NZ = 4
      real(wp) :: h(NX, NY, NZ), zw(NX, NY, NZ), t(NX, NY, NZ), s(NX, NY, NZ), no3(NX, NY, NZ), dic(NX, NY, NZ)
      real(wp) :: alk(NX, NY, NZ), o2(NX, NY, NZ), dic0(NX, NY, NZ), o20(NX, NY, NZ)
      real(wp) :: u10sq(NX, NY), openw(NX, NY), patm(NX, NY), sd(NX, NY), so(NX, NY), kc(NX, NY), ko(NX, NY)
      real(wp) :: hbl(NX, NY), cap(NX, NY)
      real(wp), parameter :: DT = 3600.0_wp
      real(wp) :: dc_d, dc_o, worst, e
      integer :: ktop(NX, NY), i, j, k, nfail
      logical :: only_surface

      call fill_block(NX, NY, NZ, h, zw, t, s, no3, dic, alk, o2, ktop)
      u10sq = 100.0_wp
      openw = 1.0_wp
      patm = 1.0_wp
      sd = 0.0_wp
      so = 0.0_wp
      kc = 0.0_wp
      ko = 0.0_wp
      hbl = 0.0_wp
      cap = 0.0_wp
      dic0 = dic
      o20 = o2
      !$omp target data map(to: h, zw, t, s, no3, alk, ktop, u10sq, openw, patm, hbl) map(tofrom: dic, o2, sd, so, kc, ko, cap)
      call wl_gasex_flux_impl(NX, NY, NZ, 2, 6, 2, 5, DT, RHO0, 4.0e-4_wp, 0.21_wp, .false., SIL_SURF, h, ktop, zw, t, s, &
                              no3, dic, alk, o2, u10sq, openw, patm, hbl, sd, so, kc, ko, cap)
      call wl_gasex_count_nonfinite(NX, NY, 2, 6, 2, 5, sd, so, nfail)
      call wl_gasex_deposit_impl(NX, NY, NZ, 2, 6, 2, 5, DT, RHO0, h, ktop, sd, so, dic, o2)
      !$omp end target data
      call check(error, nfail, 0, "no non-finite flux on the clean block")
      if (allocated(error)) return
      worst = 0.0_wp
      only_surface = .true.
      do j = 1, NY
         do i = 1, NX
            dc_d = 0.0_wp
            dc_o = 0.0_wp
            do k = 1, NZ
               dc_d = dc_d + h(i, j, k)*(dic(i, j, k) - dic0(i, j, k))
               dc_o = dc_o + h(i, j, k)*(o2(i, j, k) - o20(i, j, k))
               if (k < NZ - merge(1, 0, i == 4 .and. j == 3)) then
                  if (dic(i, j, k) /= dic0(i, j, k) .or. o2(i, j, k) /= o20(i, j, k)) only_surface = .false.
               end if
            end do
            if (i >= 2 .and. i <= 6 .and. j >= 2 .and. j <= 5) then
               if (abs(sd(i, j)) > 0.0_wp) then
                  e = abs(RHO0*dc_d - sd(i, j)*DT)/abs(sd(i, j)*DT)
                  worst = max(worst, e)
                  e = abs(RHO0*dc_o - so(i, j)*DT)/abs(so(i, j)*DT)
                  worst = max(worst, e)
               else
                  call check(error, dc_d == 0.0_wp .and. dc_o == 0.0_wp, "a zero flux must leave the column untouched")
                  if (allocated(error)) return
               end if
            else
               call check(error, dc_d == 0.0_wp .and. dc_o == 0.0_wp, "nothing is deposited outside the owned range")
               if (allocated(error)) return
            end if
         end do
      end do
      call check(error, worst < 1.0e-12_wp, "content gained equals F dt (CO2 and O2)")
      if (allocated(error)) return
      call check(error, only_surface, "only the first live layer receives the flux")
   end subroutine test_deposit_conservation

   subroutine test_relaxation(error)
      !! A closed single layer (no biology, T and S fixed) relaxes toward saturation. O2 obeys
      !! `c_n = c_eq + (c_0 - c_eq)(1 - r)^n` with `r = kw dt / h` EXACTLY (explicit deposit), and that is the
      !! continuous `exp(-kw t / h)`: the deviation drops to 1/e after `t = h/kw` (here to within 2 %).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NSTEP = 90
      real(wp), parameter :: DT = 3600.0_wp, HL = 10.0_wp, U2 = 64.0_wp
      real(wp) :: h(1, 1, 1), zw(1, 1, 1), t(1, 1, 1), s(1, 1, 1), no3(1, 1, 1), dic(1, 1, 1), alk(1, 1, 1), o2(1, 1, 1)
      real(wp) :: u10sq(1, 1), openw(1, 1), patm(1, 1), sd(1, 1), so(1, 1), kc(1, 1), ko(1, 1)
      real(wp) :: hbl(1, 1), cap(1, 1)
      real(wp) :: ceq, kw, r, c0, cn, dev0, worst, tau_dev
      integer :: ktop(1, 1), n, n_tau

      h = HL
      zw = HL
      t = 15.0_wp
      s = 35.0_wp
      no3 = 5.0e-6_wp
      dic = 2.0e-3_wp
      alk = 2.3e-3_wp
      o2 = 1.0e-4_wp
      ktop = 1
      u10sq = U2
      openw = 1.0_wp
      patm = 1.0_wp
      sd = 0.0_wp
      so = 0.0_wp
      kc = 0.0_wp
      ko = 0.0_wp
      hbl = 0.0_wp
      cap = 0.0_wp
      ceq = wl_o2_solubility(15.0_wp, 35.0_wp)*0.21_wp
      kw = wl_piston_velocity(U2, 1.0_wp, wl_sc_o2(15.0_wp))
      r = kw*DT/HL
      c0 = o2(1, 1, 1)*RHO0
      dev0 = c0 - ceq
      worst = 0.0_wp
      n_tau = nint(HL/kw/DT)
      tau_dev = 0.0_wp
      !$omp target data map(to: h, zw, t, s, no3, alk, ktop, u10sq, openw, patm, hbl) map(tofrom: dic, o2, sd, so, kc, ko, cap)
      do n = 1, NSTEP
         call wl_gasex_flux_impl(1, 1, 1, 1, 1, 1, 1, DT, RHO0, 4.0e-4_wp, 0.21_wp, .false., SIL_SURF, h, ktop, zw, t, s, &
                                 no3, dic, alk, o2, u10sq, openw, patm, hbl, sd, so, kc, ko, cap)
         call wl_gasex_deposit_impl(1, 1, 1, 1, 1, 1, 1, DT, RHO0, h, ktop, sd, so, dic, o2)
         !$omp target update from(o2)
         cn = o2(1, 1, 1)*RHO0
         worst = max(worst, abs((cn - ceq) - dev0*(1.0_wp - r)**n)/abs(dev0))
         if (n == n_tau) tau_dev = (cn - ceq)/dev0
      end do
      !$omp end target data
      call check(error, worst < 1.0e-12_wp, "O2 follows the discrete closed form c_eq + (c0 - c_eq)(1 - kw dt/h)^n")
      if (allocated(error)) return
      call check(error, abs(tau_dev - exp(-1.0_wp)) < 0.02_wp, "the deviation falls to 1/e after t = h/kw")
      if (allocated(error)) return
      call check(error, abs(cn - ceq) < abs(dev0)*0.25_wp, "after 90 h the O2 has relaxed most of the way to saturation")
   end subroutine test_relaxation

   subroutine test_thin_layer(error)
      !! A surface layer thinner than `kw dt` (here 5 mm against `kw dt` = 0.19 m, `r = 38`): the explicit update would
      !! overshoot saturation by a factor `1 - r` and diverge; the piston velocity is capped at `h/dt`, so the O2 moves
      !! exactly to saturation in one step (`r = 1`) and stays there, never past it. A 10 m layer is not capped.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: DT = 3600.0_wp, U2 = 64.0_wp
      real(wp) :: h(1, 1, 1), zw(1, 1, 1), t(1, 1, 1), s(1, 1, 1), no3(1, 1, 1), dic(1, 1, 1), alk(1, 1, 1), o2(1, 1, 1)
      real(wp) :: u10sq(1, 1), openw(1, 1), patm(1, 1), sd(1, 1), so(1, 1), kc(1, 1), ko(1, 1)
      real(wp) :: hbl(1, 1), cap(1, 1)
      real(wp) :: ceq, c1, c2, worst
      integer :: ktop(1, 1), n

      h = 5.0e-3_wp
      zw = 5.0e-3_wp
      t = 15.0_wp
      s = 35.0_wp
      no3 = 5.0e-6_wp
      dic = 2.0e-3_wp
      alk = 2.3e-3_wp
      o2 = 1.0e-4_wp
      ktop = 1
      u10sq = U2
      openw = 1.0_wp
      patm = 1.0_wp
      sd = 0.0_wp
      so = 0.0_wp
      kc = 0.0_wp
      ko = 0.0_wp
      hbl = 0.0_wp
      cap = 0.0_wp
      ceq = wl_o2_solubility(15.0_wp, 35.0_wp)*0.21_wp
      worst = 0.0_wp
      !$omp target data map(to: h, zw, t, s, no3, alk, ktop, u10sq, openw, patm, hbl) map(tofrom: dic, o2, sd, so, kc, ko, cap)
      do n = 1, 4
         call wl_gasex_flux_impl(1, 1, 1, 1, 1, 1, 1, DT, RHO0, 4.0e-4_wp, 0.21_wp, .false., SIL_SURF, h, ktop, zw, t, s, &
                                 no3, dic, alk, o2, u10sq, openw, patm, hbl, sd, so, kc, ko, cap)
         call wl_gasex_deposit_impl(1, 1, 1, 1, 1, 1, 1, DT, RHO0, h, ktop, sd, so, dic, o2)
         !$omp target update from(o2)
         worst = max(worst, abs(o2(1, 1, 1)*RHO0 - ceq)/ceq)
      end do
      !$omp end target data
      call check(error, worst < 1.0e-10_wp, "a thin layer reaches saturation in one step and stays (no overshoot)")
      if (allocated(error)) return
      c1 = wl_piston_cap(8.0e-5_wp, 10.0_wp, DT)
      c2 = wl_piston_cap(8.0e-5_wp, 1.0e-3_wp, DT)
      call check(error, c1 == 8.0e-5_wp, "a layer thicker than kw dt is not capped")
      if (allocated(error)) return
      call check(error, c2 == 1.0e-3_wp/DT, "a thinner one is capped at h/dt")
      if (allocated(error)) return
      call check(error,.not. ieee_is_finite(wl_piston_cap(ieee_value(1.0_wp, ieee_quiet_nan), 10.0_wp, DT)), &
                 "the cap keeps a NaN piston velocity NaN")
   end subroutine test_thin_layer

   subroutine test_nonfinite(error)
      !! A NaN wind, ice or pressure in an owned cell, or a NaN pool at the surface, gives a non-finite flux that the
      !! counter reports (never a silent zero or a clipped value); the count is per owned cell.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 4, NY = 3, NZ = 2
      real(wp), parameter :: DT = 3600.0_wp
      real(wp) :: h(NX, NY, NZ), zw(NX, NY, NZ), t(NX, NY, NZ), s(NX, NY, NZ), no3(NX, NY, NZ), dic(NX, NY, NZ)
      real(wp) :: alk(NX, NY, NZ), o2(NX, NY, NZ)
      real(wp) :: u10sq(NX, NY), openw(NX, NY), patm(NX, NY), sd(NX, NY), so(NX, NY), kc(NX, NY), ko(NX, NY)
      real(wp) :: hbl(NX, NY), cap(NX, NY)
      integer :: ktop(NX, NY), nfail, pass
      real(wp) :: nan

      nan = ieee_value(1.0_wp, ieee_quiet_nan)
      do pass = 0, 4
         call fill_block(NX, NY, NZ, h, zw, t, s, no3, dic, alk, o2, ktop)
         h(3, 3, :) = 10.0_wp
         h(4, 3, NZ) = 10.0_wp
         u10sq = 100.0_wp
         openw = 1.0_wp
         patm = 1.0_wp
         select case (pass)
         case (1)
            u10sq(2, 2) = nan
         case (2)
            openw(2, 2) = nan
         case (3)
            patm(2, 2) = nan
         case (4)
            o2(2, 2, NZ) = nan
         end select
         sd = 0.0_wp
         so = 0.0_wp
         kc = 0.0_wp
         ko = 0.0_wp
         hbl = 0.0_wp
         cap = 0.0_wp
         !$omp target data map(to: h, zw, t, s, no3, dic, alk, o2, ktop, u10sq, openw, patm, hbl) map(tofrom: sd, so, kc, ko, cap)
         call wl_gasex_flux_impl(NX, NY, NZ, 1, NX, 1, NY, DT, RHO0, 4.0e-4_wp, 0.21_wp, .false., SIL_SURF, h, ktop, zw, t, &
                                 s, no3, dic, alk, o2, u10sq, openw, patm, hbl, sd, so, kc, ko, cap)
         call wl_gasex_count_nonfinite(NX, NY, 1, NX, 1, NY, sd, so, nfail)
         !$omp end target data
         call check(error, nfail, merge(1, 0, pass > 0), "exactly the poisoned cell is flagged")
         if (allocated(error)) return
      end do
   end subroutine test_nonfinite

   subroutine test_inputs(error)
      !! The input assembly: `u10sq` is the squared magnitude of the rotated wind, relative to the surface current
      !! with `wind_relative`; land gets 0; `patm = psl / pa_per_atm`; the open-water fraction is copied; ghosts are
      !! not written.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 8, NY = 7, NG = 2, NXP = 4, NYP = 3, NZ = 2
      real(wp), parameter :: PI = 3.14159265358979323846_wp
      real(wp), parameter :: PA_PER_ATM_TEST = WL_PA_PER_ATM_REF   ! the reference's conversion (parity)
      real(wp) :: wet(NX, NY), ang(NX, NY), uas(NX, NY), vas(NX, NY), psl(NX, NY), ow(NX, NY)
      real(wp) :: uf(NX + 1, NY, NZ), vf(NX, NY + 1, NZ), h(NX, NY, NZ)
      real(wp) :: u2(NX, NY), o(NX, NY), pa(NX, NY)
      integer :: ktop(NX, NY), pass
      real(wp) :: expect

      wet = 1.0_wp
      wet(4, 4) = 0.0_wp
      uas = 3.0_wp
      vas = 4.0_wp
      psl = 101325.0_wp
      ow = 0.7_wp
      uf = 1.0_wp
      vf = 0.0_wp
      h = 5.0_wp
      ktop = NZ
      do pass = 1, 3
         ang = merge(PI/2.0_wp, 0.0_wp, pass == 3)
         u2 = -1.0_wp
         o = -1.0_wp
         pa = -1.0_wp
         !$omp target data map(to: wet, ang, uas, vas, psl, ow, uf, vf, h, ktop) map(tofrom: u2, o, pa)
         call wl_gasex_inputs_impl(NX, NY, NG, NXP, NYP, NZ, pass >= 2, wet, ang, uas, vas, psl, ow, uf, vf, h, ktop, &
                                   PA_PER_ATM_TEST, u2, o, pa)
         !$omp end target data
         expect = merge(25.0_wp, merge(20.0_wp, 18.0_wp, pass == 2), pass == 1)
         call check(error, abs(u2(3, 3) - expect) < 1.0e-12_wp, "squared wind (plain, relative, rotated + relative)")
         if (allocated(error)) return
         call check(error, u2(4, 4) == 0.0_wp, "land has no wind")
         if (allocated(error)) return
         call check(error, abs(o(3, 3) - 0.7_wp) == 0.0_wp .and. abs(pa(3, 3) - 101325.0_wp/PA_PER_ATM_TEST) < 1.0e-15_wp, &
                    "open water copied, pressure in atm")
         if (allocated(error)) return
         call check(error, u2(1, 1) == -1.0_wp .and. u2(NX, NY) == -1.0_wp .and. pa(1, 4) == -1.0_wp, &
                    "ghost cells are not written")
         if (allocated(error)) return
      end do
      ! The default (standard atmosphere) turns a standard sea-level pressure into exactly 1 atm.
      !$omp target data map(to: wet, ang, uas, vas, psl, ow, uf, vf, h, ktop) map(tofrom: u2, o, pa)
      call wl_gasex_inputs_impl(NX, NY, NG, NXP, NYP, NZ, .false., wet, ang, uas, vas, psl, ow, uf, vf, h, ktop, &
                                WL_PA_PER_ATM_STD, u2, o, pa)
      !$omp end target data
      call check(error, pa(3, 3) == 1.0_wp, "101325 Pa is exactly 1 atm with the default pa_per_atm")
   end subroutine test_inputs

   subroutine test_cap_mixed_column(error)
      !! The cap limits the piston velocity to `h_eff/dt`, `h_eff = max(h_top, hbl)` bounded by the live column: a 5 mm
      !! top layer over 10 m of water is capped at `5 mm/dt` with no boundary layer, not at all when the boundary layer is
      !! 5 m, and at the column thickness (10.005 m) when `hbl` exceeds it and `kw dt` is larger still. The applied
      !! velocity is what `kw_*` hold and the flag counts the capped owned cells.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h(1, 1, 2), zw(1, 1, 2), t(1, 1, 2), s(1, 1, 2), no3(1, 1, 2), dic(1, 1, 2), alk(1, 1, 2), o2(1, 1, 2)
      real(wp) :: u10sq(1, 1), openw(1, 1), patm(1, 1), hbl(1, 1), sd(1, 1), so(1, 1), kc(1, 1), ko(1, 1), cap(1, 1)
      real(wp) :: dts(3), hbls(3), want(3), kw
      integer :: ktop(1, 1), pass, ncap, wantcap(3)

      h(1, 1, 1) = 10.0_wp
      h(1, 1, 2) = 5.0e-3_wp
      zw(1, 1, 1) = 10.005_wp
      zw(1, 1, 2) = 5.0e-3_wp
      t = 15.0_wp
      s = 35.0_wp
      no3 = 5.0e-6_wp
      dic = 2.0e-3_wp
      alk = 2.3e-3_wp
      o2 = 1.0e-4_wp
      ktop = 2
      u10sq = 64.0_wp
      openw = 1.0_wp
      patm = 1.0_wp
      kw = wl_piston_velocity(64.0_wp, 1.0_wp, wl_sc_o2(15.0_wp))
      dts = [3600.0_wp, 3600.0_wp, 1.0e6_wp]
      hbls = [0.0_wp, 5.0_wp, 1.0e3_wp]
      want = [5.0e-3_wp/3600.0_wp, kw, 10.005_wp/1.0e6_wp]
      wantcap = [1, 0, 1]
      do pass = 1, 3
         hbl = hbls(pass)
         sd = 0.0_wp
         so = 0.0_wp
         kc = 0.0_wp
         ko = 0.0_wp
         cap = 0.0_wp
         !$omp target data map(to: h, zw, t, s, no3, dic, alk, o2, ktop, u10sq, openw, patm, hbl) map(tofrom: sd, so, kc, ko, cap)
         call wl_gasex_flux_impl(1, 1, 2, 1, 1, 1, 1, dts(pass), RHO0, 4.0e-4_wp, 0.21_wp, .false., SIL_SURF, h, ktop, zw, &
                                 t, s, no3, dic, alk, o2, u10sq, openw, patm, hbl, sd, so, kc, ko, cap)
         call wl_gasex_count_capped(1, 1, 1, 1, 1, 1, cap, ncap)
         !$omp end target data
         call check(error, ncap, wantcap(pass), "number of capped owned cells")
         if (allocated(error)) return
         call check(error, abs(ko(1, 1) - want(pass)) <= 1.0e-14_wp*want(pass), "applied O2 piston velocity")
         if (allocated(error)) return
      end do
   end subroutine test_cap_mixed_column

   subroutine test_interval_mean(error)
      !! The interval-mean inputs. At thermo ratio 1 (one step per window, `w = 1`, zeroed means) the means are
      !! `openw u10sq` and `openw u10sq patm` bitwise. With a constant wind over four steps the means are the constant,
      !! bitwise. With a time-varying wind, ice and pressure the flux from the effective inputs equals the mean of the
      !! four instantaneous fluxes (the flux is linear in the two means at fixed `alpha`, `csurf`, `Sc`).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 2, NY = 1, N = 4
      real(wp), parameter :: DT = 3600.0_wp
      real(wp) :: h(NX, NY, 1), zw(NX, NY, 1), t(NX, NY, 1), s(NX, NY, 1), no3(NX, NY, 1), dic(NX, NY, 1)
      real(wp) :: alk(NX, NY, 1), o2(NX, NY, 1)
      real(wp) :: u2(NX, NY), ow(NX, NY), pa(NX, NY), hbl(NX, NY), cap(NX, NY)
      real(wp) :: sd(NX, NY), so(NX, NY), kc(NX, NY), ko(NX, NY), awo(NX, NY), awop(NX, NY)
      real(wp) :: eu(NX, NY), eo(NX, NY), ep(NX, NY)
      real(wp) :: fsum_c, fsum_o, fmax, tacc, w, wnd(N), ice(N), pr(N)
      integer :: ktop(NX, NY), n_

      h = 10.0_wp
      zw = 10.0_wp
      t = 15.0_wp
      s = 35.0_wp
      no3 = 5.0e-6_wp
      dic = 1.7e-3_wp
      alk = 2.3e-3_wp
      o2 = 1.0e-4_wp
      ktop = 1
      hbl = 0.0_wp
      cap = 0.0_wp
      ! ratio 1
      u2 = 49.0_wp
      u2(2, 1) = 81.0_wp
      ow = 0.8_wp
      pa = 0.9885_wp
      awo = 0.0_wp
      awop = 0.0_wp
      !$omp target data map(to: u2, ow, pa) map(tofrom: awo, awop)
      call wl_gasex_accumulate_impl(NX, NY, 1, NX, 1, NY, DT/(0.0_wp + DT), u2, ow, pa, awo, awop)
      !$omp end target data
      call check(error, all(awo == ow*u2) .and. all(awop == ow*u2*pa), "ratio 1: the means are the direct values, bitwise")
      if (allocated(error)) return
      ! ratio 4, constant
      awo = 0.0_wp
      awop = 0.0_wp
      tacc = 0.0_wp
      do n_ = 1, N
         w = DT/(tacc + DT)
         !$omp target data map(to: u2, ow, pa) map(tofrom: awo, awop)
         call wl_gasex_accumulate_impl(NX, NY, 1, NX, 1, NY, w, u2, ow, pa, awo, awop)
         !$omp end target data
         tacc = tacc + DT
      end do
      call check(error, all(awo == ow*u2) .and. all(awop == ow*u2*pa), &
                 "ratio 4, constant inputs: the mean is the constant, bitwise")
      if (allocated(error)) return
      ! ratio 4, varying
      wnd = [4.0_wp, 9.0_wp, 12.0_wp, 6.0_wp]
      ice = [0.0_wp, 0.3_wp, 0.9_wp, 0.5_wp]
      pr = [0.97_wp, 1.0_wp, 0.95_wp, 0.99_wp]
      awo = 0.0_wp
      awop = 0.0_wp
      tacc = 0.0_wp
      fsum_c = 0.0_wp
      fsum_o = 0.0_wp
      fmax = 0.0_wp
      do n_ = 1, N
         u2 = wnd(n_)*wnd(n_)
         ow = 1.0_wp - ice(n_)
         pa = pr(n_)
         w = DT/(tacc + DT)
         !$omp target data map(to: u2, ow, pa) map(tofrom: awo, awop)
         call wl_gasex_accumulate_impl(NX, NY, 1, NX, 1, NY, w, u2, ow, pa, awo, awop)
         !$omp end target data
         tacc = tacc + DT
         sd = 0.0_wp
         so = 0.0_wp
         kc = 0.0_wp
         ko = 0.0_wp
         !$omp target data map(to: h, zw, t, s, no3, dic, alk, o2, ktop, u2, ow, pa, hbl) map(tofrom: sd, so, kc, ko, cap)
         call wl_gasex_flux_impl(NX, NY, 1, 1, 1, 1, 1, DT, RHO0, 1.2e-3_wp, 0.21_wp, .false., SIL_SURF, h, ktop, zw, t, s, &
                                 no3, dic, alk, o2, u2, ow, pa, hbl, sd, so, kc, ko, cap)
         !$omp end target data
         fsum_c = fsum_c + sd(1, 1)
         fsum_o = fsum_o + so(1, 1)
         fmax = max(fmax, abs(sd(1, 1)), abs(so(1, 1)))
      end do
      !$omp target data map(to: awo, awop) map(tofrom: eu, eo, ep)
      call wl_gasex_effective_impl(NX, NY, 1, 1, 1, 1, awo, awop, eu, eo, ep)
      !$omp end target data
      sd = 0.0_wp
      so = 0.0_wp
      !$omp target data map(to: h, zw, t, s, no3, dic, alk, o2, ktop, eu, eo, ep, hbl) map(tofrom: sd, so, kc, ko, cap)
      call wl_gasex_flux_impl(NX, NY, 1, 1, 1, 1, 1, DT, RHO0, 1.2e-3_wp, 0.21_wp, .false., SIL_SURF, h, ktop, zw, t, s, &
                              no3, dic, alk, o2, eu, eo, ep, hbl, sd, so, kc, ko, cap)
      !$omp end target data
      call check(error, abs(sd(1, 1) - fsum_c/real(N, wp)) <= 1.0e-12_wp*fmax, "the CO2 flux of the mean inputs is the mean flux")
      if (allocated(error)) return
      call check(error, abs(so(1, 1) - fsum_o/real(N, wp)) <= 1.0e-12_wp*fmax, "the O2 flux of the mean inputs is the mean flux")
      if (allocated(error)) return
      ! a window with no open-water wind: patm falls back to 1, zero flux
      awo = 0.0_wp
      awop = 0.0_wp
      !$omp target data map(to: awo, awop) map(tofrom: eu, eo, ep)
      call wl_gasex_effective_impl(NX, NY, 1, 1, 1, 1, awo, awop, eu, eo, ep)
      !$omp end target data
      call check(error, eu(1, 1) == 0.0_wp .and. eo(1, 1) == 1.0_wp .and. ep(1, 1) == 1.0_wp, "empty window: no wind, patm = 1")
   end subroutine test_interval_mean

   ! ------------------------------------------------------------------
   ! Oracle
   ! ------------------------------------------------------------------

   subroutine load_oracle(recs, nrec, p, dt, ierr)
      !! Read `tests/data/wombatlite_gasex_oracle.txt` (one variant, two passes).
      type(gx_record_t), allocatable, intent(out) :: recs(:)
      integer, intent(out) :: nrec
      type(wl_params_t), intent(out) :: p
      real(wp), intent(out) :: dt
      integer, intent(out) :: ierr
      character(len=512) :: root, path, line
      character(len=24) :: nm
      integer :: n, u, ios, ir, k, nl, c1, c2, c3, st, ic, jc
      real(wp) :: rho0, dtn, v(37), hd(7), rf(16)

      call get_environment_variable("RDB_SOURCE_DIR", root, length=n)
      if (n > 0) then
         path = trim(root)//"/tests/data/"//DATA_FILE
      else
         path = "tests/data/"//DATA_FILE
      end if
      ierr = 0
      nrec = 0
      dt = 0.0_wp
      p = wl_params_default()
      open (newunit=u, file=trim(path), status="old", action="read", iostat=ios)
      if (ios /= 0) then
         ierr = 1
         allocate (recs(0))
         return
      end if
      do
         read (u, '(a)', iostat=ios) line
         if (ios /= 0) exit
         if (line(1:1) == "R") nrec = nrec + 1
      end do
      allocate (recs(nrec))
      rewind (u)
      ir = 0
      do
         read (u, '(a)', iostat=ios) line
         if (ios /= 0) exit
         if (len_trim(line) == 0 .or. line(1:1) == "#") cycle
         if (line(1:1) == "V") then
            read (line(2:), *) nm, rho0, dt, dtn, c1, c2, c3
            p%Rho_0 = rho0
            p%dt_npzd = dtn
            p%do_caco3_dynamics = c1 == 1
            p%do_colloidal_shunt = c2 == 1
            p%do_nitrogen_fixation = c3 == 1
         else if (line(1:1) == "R") then
            ir = ir + 1
            read (line(2:), *) st, ic, jc, nl, hd, rf
            recs(ir)%step = st
            recs(ir)%ic = ic
            recs(ir)%jc = jc
            recs(ir)%nlive = nl
            recs(ir)%hbl = hd(1)
            recs(ir)%par0 = hd(2)
            recs(ir)%zeuphot = hd(3)
            recs(ir)%wind = hd(4)
            recs(ir)%ice = hd(5)
            recs(ir)%xco2 = hd(6)
            recs(ir)%xo2 = hd(7)
            recs(ir)%ref1 = rf(1:6)
            recs(ir)%ref0 = rf(7:12)
            recs(ir)%flux = rf(13:16)
            do k = 1, nl
               read (u, *) v
               recs(ir)%dz(k) = v(1)
               recs(ir)%temp(k) = v(2)
               recs(ir)%salt(k) = v(3)
               recs(ir)%x0(:, k) = v(4:16)
               recs(ir)%x1(:, k) = v(17:29)
               recs(ir)%carb(:, k) = v(30:34)
            end do
         end if
      end do
      close (u)
   end subroutine load_oracle

   subroutine gas_column(r, p, dt, mode, x, own)
      !! One whole step of the column of record `r` from the reference state, in the model's order: light, the gas flux
      !! from the START-of-step surface (our carbonate, our solubility), the ecosystem with the REFERENCE carbonate
      !! fields (isolates the gas exchange from the solver difference), the iron floor, the deposit. `mode` 0: no
      !! deposit; 1: our flux; 2: the reference's flux (`stf_gas` of the record). `own` returns our
      !! `stf_dic stf_o2 kw_dic kw_o2`. `x` is `(13, nz)`, in and out.
      type(gx_record_t), intent(in) :: r
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: dt
      integer, intent(in) :: mode
      real(wp), intent(inout) :: x(WL_NTRACER, MAXLAY)
      real(wp), intent(out) :: own(4)
      integer :: nz, k, n, nsub
      real(wp), allocatable :: h(:, :, :), t(:, :, :), s(:, :, :), zw(:, :, :), rb(:, :, :), rm(:, :, :)
      real(wp), allocatable :: hp(:, :, :), co3(:, :, :), co2(:, :, :), oc(:, :, :), oa(:, :, :), c(:, :, :, :)
      real(wp) :: par0(1, 1), hbl(1, 1), zeuph(1, 1), dtsb
      real(wp) :: u10sq(1, 1), openw(1, 1), patm(1, 1), sd(1, 1), so(1, 1), kc(1, 1), ko(1, 1)
      real(wp) :: cap(1, 1)
      integer :: ktop(1, 1)

      nz = r%nlive
      allocate (h(1, 1, nz), t(1, 1, nz), s(1, 1, nz), zw(1, 1, nz), rb(1, 1, nz), rm(1, 1, nz))
      allocate (hp(1, 1, nz), co3(1, 1, nz), co2(1, 1, nz), oc(1, 1, nz), oa(1, 1, nz), c(1, 1, nz, WL_NTRACER))
      do k = 1, nz
         h(1, 1, k) = r%dz(k)
         t(1, 1, k) = r%temp(k)
         s(1, 1, k) = r%salt(k)
         do n = 1, WL_NTRACER
            c(1, 1, k, n) = x(n, k)
         end do
         hp(1, 1, k) = r%carb(1, k)
         co3(1, 1, k) = r%carb(2, k)
         co2(1, 1, k) = r%carb(3, k)
         oc(1, 1, k) = r%carb(4, k)
         oa(1, 1, k) = r%carb(5, k)
      end do
      zw = 0.0_wp
      rb = 0.0_wp
      rm = 0.0_wp
      par0(1, 1) = r%par0
      hbl(1, 1) = r%hbl
      zeuph = 0.0_wp
      u10sq(1, 1) = r%wind*r%wind
      openw(1, 1) = 1.0_wp - r%ice
      patm(1, 1) = 1.0_wp
      ktop(1, 1) = nz
      sd = 0.0_wp
      so = 0.0_wp
      kc = 0.0_wp
      ko = 0.0_wp
      cap = 0.0_wp
      nsub = wl_nsub(dt, p%dt_npzd)
      dtsb = dt/real(nsub, wp)

      !$omp target data map(to: h, t, s, par0, hbl, u10sq, openw, patm, ktop) map(tofrom: zw, rb, rm, zeuph, hp, co3, co2, oc, oa, c, &
      !$omp&            sd, so, kc, ko, cap)
      call wl_light_impl(1, 1, nz, p%Rho_0, h, c(:, :, :, WL_PCHL), c(:, :, :, WL_DET), c(:, :, :, WL_CACO3), par0, &
                         hbl, zw, rb, rm, zeuph)
      call wl_gasex_flux_impl(1, 1, nz, 1, 1, 1, 1, dt, p%Rho_0, r%xco2, r%xo2, .false., SIL_SURF, h, ktop, zw, t, s, &
                              c(:, :, :, WL_NO3), c(:, :, :, WL_DIC), c(:, :, :, WL_ALK), c(:, :, :, WL_O2), u10sq, &
                              openw, patm, hbl, sd, so, kc, ko, cap)
      call wl_eco_impl(1, 1, nz, p, dtsb, nsub, h, t, s, hbl, zw, rb, rm, hp, co3, co2, oc, oa, &
                       c(:, :, :, WL_NO3), c(:, :, :, WL_PHY), c(:, :, :, WL_PHYFE), c(:, :, :, WL_O2), &
                       c(:, :, :, WL_ZOO), c(:, :, :, WL_ZOOFE), c(:, :, :, WL_DET), c(:, :, :, WL_DETFE), &
                       c(:, :, :, WL_CACO3), c(:, :, :, WL_DIC), c(:, :, :, WL_ALK), c(:, :, :, WL_FE), &
                       c(:, :, :, WL_PCHL))
      call wl_dfe_floor_impl(1, 1, nz, p, h, c(:, :, :, WL_FE))
      !$omp end target data
      own = [sd(1, 1), so(1, 1), kc(1, 1), ko(1, 1)]
      if (mode == 2) then
         sd(1, 1) = r%flux(1)
         so(1, 1) = r%flux(2)
      end if
      if (mode > 0) then
         !$omp target data map(to: h, ktop, sd, so) map(tofrom: c)
         call wl_gasex_deposit_impl(1, 1, nz, 1, 1, 1, 1, dt, p%Rho_0, h, ktop, sd, so, c(:, :, :, WL_DIC), &
                                    c(:, :, :, WL_O2))
         !$omp end target data
      end if
      do k = 1, nz
         do n = 1, WL_NTRACER
            x(n, k) = c(1, 1, k, n)
         end do
      end do
   end subroutine gas_column

   subroutine lagged_flux(rp, r, p, dt, own)
      !! The flux the reference evaluates at the step of record `r`, from OUR kernel on ITS lagged state: the CO2
      !! `alpha`/`csurf` are those of the previous record's pre-source surface pools (one interval older), the O2 ones
      !! those of the previous record's end-of-step pools, both at the previous record's T and S, with this step's wind
      !! and ice. `own` is `stf_dic stf_o2 kw_dic kw_o2`.
      type(gx_record_t), intent(in) :: rp, r
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: dt
      real(wp), intent(out) :: own(4)
      real(wp) :: sd(2), so(2), kc(2), ko(2)
      integer :: pass

      do pass = 1, 2
         call one_layer_flux(rp, merge(rp%x0(:, rp%nlive), rp%x1(:, rp%nlive), pass == 1), r, p, dt, sd(pass), so(pass), &
                             kc(pass), ko(pass))
      end do
      own = [sd(1), so(2), kc(1), ko(2)]
   end subroutine lagged_flux

   subroutine one_layer_flux(rs, x, r, p, dt, sd, so, kc, ko)
      !! `wl_gasex_flux_impl` on the surface layer of record `rs` with pools `x`, the wind and ice of record `r`.
      type(gx_record_t), intent(in) :: rs, r
      real(wp), intent(in) :: x(WL_NTRACER)
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: dt
      real(wp), intent(out) :: sd, so, kc, ko
      real(wp) :: h(1, 1, 1), zw(1, 1, 1), t(1, 1, 1), s(1, 1, 1), no3(1, 1, 1), dic(1, 1, 1), alk(1, 1, 1), o2(1, 1, 1)
      real(wp) :: u10sq(1, 1), openw(1, 1), patm(1, 1), hbl(1, 1), sdv(1, 1), sov(1, 1), kcv(1, 1), kov(1, 1), cap(1, 1)
      integer :: ktop(1, 1), ks

      ks = rs%nlive
      h = rs%dz(ks)
      zw = rs%dz(ks)
      t = rs%temp(ks)
      s = rs%salt(ks)
      no3 = x(WL_NO3)
      dic = x(WL_DIC)
      alk = x(WL_ALK)
      o2 = x(WL_O2)
      u10sq = r%wind*r%wind
      openw = 1.0_wp - r%ice
      patm = 1.0_wp
      hbl = 0.0_wp
      ktop = 1
      sdv = 0.0_wp
      sov = 0.0_wp
      kcv = 0.0_wp
      kov = 0.0_wp
      cap = 0.0_wp
      !$omp target data map(to: h, zw, t, s, no3, dic, alk, o2, ktop, u10sq, openw, patm, hbl) map(tofrom: sdv, sov, kcv, kov, cap)
      call wl_gasex_flux_impl(1, 1, 1, 1, 1, 1, 1, dt, p%Rho_0, r%xco2, r%xo2, .false., SIL_SURF, h, ktop, zw, t, s, &
                              no3, dic, alk, o2, u10sq, openw, patm, hbl, sdv, sov, kcv, kov, cap)
      !$omp end target data
      sd = sdv(1, 1)
      so = sov(1, 1)
      kc = kcv(1, 1)
      ko = kov(1, 1)
   end subroutine one_layer_flux

   subroutine test_oracle(error)
      !! Every record of the reference run `D_gas` (8 columns of the 8 x 6 harness at steps 1, 13, 14, 37, 38): (a) the Schmidt
      !! numbers at this step's T; (b) the O2 solubility and `csurf` of the end-of-step state; (c) the CO2
      !! `alpha` and `csurf` of our carbonate solve of the pre-source state; (d) the flux law given the reference's
      !! stored `alpha`, `csurf`, `sc_no`: `kw` and `F`; (e) the whole step with the reference's flux: every pool;
      !! (f) the surface-layer gas increment (reference pools minus ours without gas) is `F dt/(Rho_0 h)`; (g) for
      !! every step after the first, OUR flux kernel (carbonate solve, solubility, Schmidt numbers, law) run on the
      !! reference's own LAGGED state (the previous record's pools, T and S, as the reference stores them) against the
      !! reference's flux, relative to `kw csurf`, the size of the two terms of the flux. Check (d) is only a
      !! self-consistency check of the law against the harness stand-in, which evaluates the same formula.
      type(error_type), allocatable, intent(out) :: error
      type(gx_record_t), allocatable :: recs(:)
      type(wl_params_t) :: p
      real(wp) :: dt, x(WL_NTRACER, MAXLAY), xg(WL_NTRACER, MAXLAY), own(4), dum(4)
      real(wp) :: e_sc, e_ao, e_co, e_ac, e_cc, e_kw, e_f, e_step, e_inc, e_lag_c, e_lag_o, e_kwl
      real(wp) :: phos, r_h, r_co2, r_hco3, r_co3, r_oc, r_oa, r_al, r_pco2, kw_c, kw_o, f_c, f_o, inc
      character(len=160) :: msg
      integer :: nrec, ierr, ir, k, n, ks, nit, ip, nlag
      logical :: good

      call load_oracle(recs, nrec, p, dt, ierr)
      call check(error, ierr == 0 .and. nrec > 0, "oracle data file not found (set RDB_SOURCE_DIR)")
      if (allocated(error)) return
      e_sc = 0.0_wp
      e_ao = 0.0_wp
      e_co = 0.0_wp
      e_ac = 0.0_wp
      e_cc = 0.0_wp
      e_kw = 0.0_wp
      e_f = 0.0_wp
      e_step = 0.0_wp
      e_inc = 0.0_wp
      e_lag_c = 0.0_wp
      e_lag_o = 0.0_wp
      e_kwl = 0.0_wp
      nlag = 0
      do ir = 1, nrec
         associate (r => recs(ir))
            ks = r%nlive
            ! (a) Schmidt numbers, (b) O2 alpha / csurf
            e_sc = max(e_sc, rel_err(wl_sc_co2(r%temp(ks)), r%ref1(3), 1.0e-300_wp), &
                       rel_err(wl_sc_o2(r%temp(ks)), r%ref1(6), 1.0e-300_wp))
            e_ao = max(e_ao, rel_err(wl_o2_solubility(r%temp(ks), r%salt(ks)), r%ref1(4), 1.0e-300_wp), &
                       rel_err(r%x1(WL_O2, ks)*p%Rho_0, r%ref1(5), 1.0e-300_wp))
            ! (c) CO2 alpha / csurf from our carbonate solve of the pre-source surface state
            phos = max(r%x0(WL_NO3, ks)/16.0_wp, 0.0_wp)
            call wl_carbonate_cell(r%temp(ks), r%salt(ks), r%x0(WL_DIC, ks), r%x0(WL_ALK, ks), phos, SIL_SURF, &
                                   r%dz(ks), r_h, r_co2, r_hco3, r_co3, r_oc, r_oa, r_al, r_pco2, nit, good)
            e_ac = max(e_ac, rel_err(r_al*p%Rho_0, r%ref1(1), 1.0e-300_wp))
            e_cc = max(e_cc, rel_err(r_co2*p%Rho_0, r%ref1(2), 1.0e-300_wp))
            ! (d) the law with the reference's stored alpha, csurf, sc (self-consistency with the harness stand-in)
            kw_c = wl_piston_velocity(r%wind*r%wind, 1.0_wp - r%ice, r%ref0(3))
            kw_o = wl_piston_velocity(r%wind*r%wind, 1.0_wp - r%ice, r%ref0(6))
            f_c = wl_gas_flux(kw_c, r%ref0(1), r%xco2, 1.0_wp, r%ref0(2))
            f_o = wl_gas_flux(kw_o, r%ref0(4), r%xo2, 1.0_wp, r%ref0(5))
            e_kw = max(e_kw, rel_err(kw_c, r%flux(3), 1.0e-300_wp), rel_err(kw_o, r%flux(4), 1.0e-300_wp))
            e_f = max(e_f, rel_err(f_c, r%flux(1), 1.0e-300_wp), rel_err(f_o, r%flux(2), 1.0e-300_wp))
            ! (e) whole step with the reference flux
            x = 0.0_wp
            x(:, 1:ks) = r%x0(:, 1:ks)
            call gas_column(r, p, dt, 2, x, own)
            do k = 1, ks
               do n = 1, WL_NTRACER
                  e_step = max(e_step, abs(x(n, k) - r%x1(n, k))/max(abs(r%x1(n, k)), 1.0e-18_wp))
               end do
            end do
            ! (f) the gas increment of the surface layer
            xg = 0.0_wp
            xg(:, 1:ks) = r%x0(:, 1:ks)
            call gas_column(r, p, dt, 0, xg, dum)
            inc = r%flux(1)*dt/(p%Rho_0*r%dz(ks))
            e_inc = max(e_inc, abs((r%x1(WL_DIC, ks) - xg(WL_DIC, ks)) - inc)/max(abs(inc), 1.0e-300_wp))
            inc = r%flux(2)*dt/(p%Rho_0*r%dz(ks))
            e_inc = max(e_inc, abs((r%x1(WL_O2, ks) - xg(WL_O2, ks)) - inc)/max(abs(inc), 1.0e-300_wp))
            ! (g) our kernel on the reference's lagged state against the reference's flux; the flux is a difference
            ! of two terms of size `kw csurf`: measure against that, not the (small) difference
            ip = 0
            do n = 1, nrec
               if (recs(n)%ic == r%ic .and. recs(n)%jc == r%jc .and. recs(n)%step == r%step - 1) ip = n
            end do
            if (ip > 0) then
               nlag = nlag + 1
               call lagged_flux(recs(ip), r, p, dt, own)
               e_lag_c = max(e_lag_c, abs(own(1) - r%flux(1))/(r%flux(3)*r%ref0(2)))
               e_lag_o = max(e_lag_o, abs(own(2) - r%flux(2))/(r%flux(4)*r%ref0(5)))
               e_kwl = max(e_kwl, abs(own(3) - r%flux(3))/r%flux(3), abs(own(4) - r%flux(4))/r%flux(4))
            end if
         end associate
      end do
      if (VERBOSE_ORACLE) then
         write (msg, '(a,i0,a,i0,a,2es10.2)') "gasex oracle: records ", nrec, " (lagged-flux records ", nlag, &
            "); Sc, O2 alpha/csurf ", e_sc, e_ao
         call global_logger%info(trim(msg))
         write (msg, '(a,2es10.2,a,2es10.2)') "  CO2 alpha, csurf ", e_ac, e_cc, "; kw, F (law) ", e_kw, e_f
         call global_logger%info(trim(msg))
         write (msg, '(a,2es10.2,a,3es10.2)') "  step, gas increment ", e_step, e_inc, "; lagged flux CO2, O2, kw ", &
            e_lag_c, e_lag_o, e_kwl
         call global_logger%info(trim(msg))
      end if
      call check(error, e_sc <= RTOL_LAW, "Schmidt numbers differ from the reference")
      if (allocated(error)) return
      call check(error, e_ao <= RTOL_O2_ALPHA, "O2 alpha or csurf differs from the reference")
      if (allocated(error)) return
      call check(error, e_ac <= RTOL_CO2_CARB .and. e_cc <= RTOL_CO2_CARB, "CO2 alpha or csurf differs from the reference")
      if (allocated(error)) return
      call check(error, e_kw <= RTOL_LAW, "piston velocity differs from the reference")
      if (allocated(error)) return
      call check(error, e_f <= RTOL_LAW, "flux law differs from the reference")
      if (allocated(error)) return
      call check(error, e_step <= RTOL_STEP, "a pool after one step with the reference flux differs from the reference")
      if (allocated(error)) return
      call check(error, e_inc <= 1.0e-4_wp, "the gas increment of the surface layer is not F dt/(Rho_0 h)")
      if (allocated(error)) return
      call check(error, nlag > 0, "the oracle has no record with a predecessor")
      if (allocated(error)) return
      call check(error, e_lag_c <= RTOL_LAG .and. e_lag_o <= RTOL_LAG .and. e_kwl <= RTOL_LAG, &
                 "our flux on the reference's lagged state differs from the reference's")
   end subroutine test_oracle

   ! ------------------------------------------------------------------
   ! Slot
   ! ------------------------------------------------------------------

   subroutine test_slot_off(error)
      !! `gas_exchange = false`: no gas fields, `bytes()` is the source step's alone, `ocean_wombatlite_gas_inputs`
      !! (NetCDF builds) and `ocean_wombatlite_gas_accumulate` return before touching anything (default-constructed
      !! atmosphere and bulk forcing). With it on: ten 2-D fields, the constant-wind defaults, `destroy` releases them.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_wombatlite_t) :: wl
      type(multilayer_state_t) :: ms
#ifndef RDB_NO_NETCDF
      type(ocean_metrics_t) :: metrics
      type(atm_state_t) :: atm
      type(bulk_forcing_t) :: bulk
#endif
      integer(int64) :: b0, b1, n2, wpb

      call grid%init(4, 3, 2, 1.0_wp, 1.0_wp)
      ms%nz_ml = 3
      call ms%init(grid)
      call wl%init()
      wl%sources = .true.
      call wl%alloc(grid, 3)
      b0 = wl%bytes()
      call check(error,.not. allocated(wl%stf_dic) .and. .not. allocated(wl%gx_u10sq), "no gas fields with gas exchange off")
      if (allocated(error)) return
#ifndef RDB_NO_NETCDF
      call ocean_wombatlite_gas_inputs(grid, metrics, atm, ms, bulk, wl, 600.0_wp)     ! no-op, not a crash
#endif
      call ocean_wombatlite_gas_accumulate(grid, wl, 600.0_wp)     ! no-op, not a crash
      call wl%destroy()
      call wl%init()
      wl%sources = .true.
      wl%gas_exchange = .true.
      wl%wind_const = 6.0_wp
      call wl%alloc(grid, 3)
      b1 = wl%bytes()
      n2 = int(grid%nx_total, int64)*int(grid%ny_total, int64)
      wpb = int(storage_size(1.0_wp)/8, int64)
      call check(error, allocated(wl%stf_dic) .and. allocated(wl%kw_o2) .and. allocated(wl%gx_patm), &
                 "gas fields exist with gas exchange on")
      if (allocated(error)) return
      call check(error, b1 - b0 == wpb*10_int64*n2, "bytes() must count the ten 2-D gas fields")
      if (allocated(error)) return
      call check(error, all(wl%gx_u10sq == 36.0_wp) .and. all(wl%gx_openw == 1.0_wp) .and. all(wl%gx_patm == 1.0_wp), &
                 "constant-wind defaults: u10^2 = wind_const^2, open water, 1 atm")
      if (allocated(error)) return
      ! The accumulate kernel runs on the device copies: map the slot, read the means back, unmap.
      call wl%enter_data()
      call ocean_wombatlite_gas_accumulate(grid, wl, 600.0_wp)
      call ocean_wombatlite_gas_accumulate(grid, wl, 600.0_wp)
      !$omp target update from(wl%gx_acc_wo, wl%gx_acc_wop)
      call wl%exit_data()
      call check(error, wl%gx_n_acc == 2.0_wp .and. wl%gx_t_acc == 1200.0_wp, "two steps folded into the window")
      if (allocated(error)) return
      call check(error, wl%gx_acc_wo(3, 3) == 36.0_wp .and. wl%gx_acc_wop(3, 3) == 36.0_wp .and. &
                 wl%gx_acc_wo(1, 1) == 0.0_wp, "the constant-wind window mean is the constant (owned cells only)")
      if (allocated(error)) return
      call wl%destroy()
      call check(error, wl%bytes() == 0_int64 .and. .not. allocated(wl%stf_dic) .and. .not. wl%gas_exchange, &
                 "destroy releases the gas fields and resets the knobs")
   end subroutine test_slot_off

#ifndef RDB_NO_NETCDF
   ! ------------------------------------------------------------------
   ! Engine
   ! ------------------------------------------------------------------

   function gas_nml(therm, dfirst, extra) result(nml)
      !! A closed island basin (z*, beds shallower than the nominal stack), WOMBAT-lite sources and the gas exchange
      !! at a constant 9 m s-1 wind, dark, uniform realistic pools with a CO2 air mole fraction (1200 ppm) well above
      !! the water's (uptake). `extra` is appended to `[ocean.wombatlite]`.
      integer, intent(in) :: therm
      logical, intent(in) :: dfirst
      character(len=*), intent(in) :: extra
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=16) :: ts

      write (ts, '(i0)') therm
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 86400.0"//NL// &
            "dt_fixed = 600.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 6"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = 12.0"//NL// &
            "initial_salinity = 35.0"//NL// &
            "T_init_surface = 20.0"//NL// &
            "T_init_bottom = 4.0"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.vmix]"//NL// &
            "dt_therm_ratio = "//trim(ts)//NL// &
            trim(merge("                       ", "diabatic_first = false"//NL, dfirst))// &
            "[ocean.thermo]"//NL// &
            'sw_source = "q_sw"'//NL// &
            "[ocean.forcing]"//NL// &
            "enable_components = true"//NL// &
            "[ocean.wombatlite]"//NL// &
            "enable = true"//NL// &
            "sources = true"//NL// &
            "gas_exchange = true"//NL// &
            "wind_const = 9.0"//NL// &
            "xco2 = 1.2e-3"//NL// &
            "do_nitrogen_fixation = false"//NL// &
            'ic_source = "uniform"'//NL// &
            "ic_uniform_no3 = 4.0e-6"//NL// &
            "ic_uniform_phy = 3.0e-7"//NL// &
            "ic_uniform_phyfe = 3.0e-12"//NL// &
            "ic_uniform_o2 = 2.0e-4"//NL// &
            "ic_uniform_zoo = 2.0e-7"//NL// &
            "ic_uniform_zoofe = 2.0e-12"//NL// &
            "ic_uniform_det = 2.0e-7"//NL// &
            "ic_uniform_detfe = 2.0e-12"//NL// &
            "ic_uniform_caco3 = 1.0e-8"//NL// &
            "ic_uniform_dic = 2.0e-3"//NL// &
            "ic_uniform_alk = 2.3e-3"//NL// &
            "ic_uniform_fe = 5.0e-10"//NL// &
            "ic_uniform_pchl = 3.0e-9"//NL// &
            extra// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[grid]"//NL// &
            "nx = 24"//NL// &
            "ny = 16"//NL// &
            "nghost = 3"//NL// &
            "dx = 10000.0"//NL// &
            "dy = 10000.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = 1.0e-4"//NL// &
            "wind_stress_x = 0.08"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "zstar"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "island"'//NL// &
            "max_depth = 1000.0"//NL// &
            "slope_scale = 0.25"//NL// &
            "[ocean.bc]"//NL// &
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function gas_nml

   subroutine carbon_total(e, c_tot, o2_tot)
      !! Water carbon `dic + phy + zoo + det + caco3` and oxygen inventories (mol) of the owned cells (`Rho_0` weighted).
      type(ocean_engine_t), intent(inout) :: e
      real(wp), intent(out) :: c_tot, o2_tot
      integer :: n, i, j, k, ng, nx, ny
      real(wp) :: hh

      associate (ms => e%state%multilayer, wl => e%state%wombatlite)
         do n = 1, size(ms%tracers)
            !$omp target update from(ms%tracers(n)%c)
         end do
         !$omp target update from(ms%h_layer)
         ng = e%grid%nghost
         nx = e%grid%nx_total - 2*ng
         ny = e%grid%ny_total - 2*ng
         c_tot = 0.0_wp
         o2_tot = 0.0_wp
         do j = ng + 1, ng + ny
            do i = ng + 1, ng + nx
               do k = 1, ms%nz_ml
                  hh = ms%h_layer(i, j, k)*RHO0*e%state%metrics%areaT(i, j)
                  c_tot = c_tot + hh*(ms%tracers(wl%idx(WL_DIC))%c(i, j, k) + ms%tracers(wl%idx(WL_PHY))%c(i, j, k) &
                                      + ms%tracers(wl%idx(WL_ZOO))%c(i, j, k) + ms%tracers(wl%idx(WL_DET))%c(i, j, k) &
                                      + ms%tracers(wl%idx(WL_CACO3))%c(i, j, k))
                  o2_tot = o2_tot + hh*ms%tracers(wl%idx(WL_O2))%c(i, j, k)
               end do
            end do
         end do
      end associate
   end subroutine carbon_total

   subroutine run_engine(nml, nsteps, c0, c1, flux_c, flux_o, ncalls, ok)
      !! Step the engine; return the carbon inventory before and after, the time integral of the CO2 flux over the
      !! owned cells (mol, summed after every source call: flux x area x `therm_dt`), the same for O2, and the source
      !! call counter.
      character(len=*), intent(in) :: nml
      integer, intent(in) :: nsteps
      real(wp), intent(out) :: c0, c1, flux_c, flux_o
      integer, intent(out) :: ncalls
      logical, intent(out) :: ok
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      real(wp) :: t, o20, o21
      integer :: ierr, n, nprev, ng, nx, ny, i, j
      logical, save :: comm_inited = .false.

      ok = .false.
      c0 = 0.0_wp
      c1 = 0.0_wp
      flux_c = 0.0_wp
      flux_o = 0.0_wp
      ncalls = -1
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_setup(e, cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(e, cfg)
      call carbon_total(e, c0, o20)
      ng = e%grid%nghost
      nx = e%grid%nx_total - 2*ng
      ny = e%grid%ny_total - 2*ng
      nprev = 0
      t = 0.0_wp
      do n = 1, nsteps
         call engine_step(e, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_ice(e, cfg, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_finalize(e, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         t = t + 600.0_wp
         if (e%state%wombatlite%n_source_calls > nprev) then
            nprev = e%state%wombatlite%n_source_calls
            associate (wl => e%state%wombatlite)
               !$omp target update from(wl%stf_dic, wl%stf_o2)
               do j = ng + 1, ng + ny
                  do i = ng + 1, ng + nx
                     flux_c = flux_c + e%state%metrics%areaT(i, j)*wl%stf_dic(i, j)*e%state%dyn%therm_dt(600.0_wp)
                     flux_o = flux_o + e%state%metrics%areaT(i, j)*wl%stf_o2(i, j)*e%state%dyn%therm_dt(600.0_wp)
                  end do
               end do
            end associate
         end if
      end do
      call carbon_total(e, c1, o21)
      ncalls = e%state%wombatlite%n_source_calls
      call engine_exit_data(e)
      call engine_teardown(e)
      ok = .true.
   end subroutine run_engine

   subroutine test_engine(error)
      !! Through the production engine (island basin, z*, pred_corr, constant 9 m s-1 wind): the water carbon inventory
      !! changes by exactly the time integral of the CO2 flux (transport, remap, diffusion and the ecosystem conserve
      !! it; the flux is the only carbon source), in-stage at ratio 1 and on the deferred path at ratio 4; the flux is
      !! an uptake (xCO2 above the water's) and non-trivial; one source call per thermo interval.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: c0, c1, fc, fo
      integer :: nc, pass
      logical :: ok

      do pass = 1, 2
         if (pass == 1) call run_engine(gas_nml(1, .true., ""), 12, c0, c1, fc, fo, nc, ok)
         if (pass == 2) call run_engine(gas_nml(4, .false., ""), 12, c0, c1, fc, fo, nc, ok)
         call check(error, ok, "engine run failed")
         if (allocated(error)) return
         call check(error, nc, merge(12, 3, pass == 1), "one source call per thermo interval")
         if (allocated(error)) return
         call check(error, fc > 0.0_wp .and. fo > 0.0_wp, "uptake of CO2 (air above water) and of O2 (undersaturated)")
         if (allocated(error)) return
         call check(error, abs((c1 - c0) - fc) <= 1.0e-6_wp*abs(fc), "carbon content changes by the integrated CO2 flux")
         if (allocated(error)) return
         call check(error, abs(fc) > 1.0e-9_wp*abs(c0), "the CO2 flux is not vacuous")
         if (allocated(error)) return
      end do
   end subroutine test_engine

   subroutine test_knob_plumbing(error)
      !! Every gas-exchange knob at a non-default value reaches the slot through the production configure path, and
      !! the 2-D fields exist; with `sources` off the gas flag does not latch (and is refused by validation).
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      character(len=*), parameter :: NL = new_line("a")
      character(len=:), allocatable :: nml
      integer :: ierr

      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[grid]"//NL// &
            "nx = 6"//NL// &
            "ny = 5"//NL// &
            "nghost = 2"//NL// &
            "dx = 1000.0"//NL// &
            "dy = 1000.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 4"//NL// &
            "[ocean.wombatlite]"//NL// &
            "enable = true"//NL// &
            "sources = true"//NL// &
            "gas_exchange = true"//NL// &
            "xco2 = 3.5e-4"//NL// &
            "xo2 = 0.2"//NL// &
            "pa_per_atm = 102500.0"//NL// &
            "wind_const = 7.5"//NL
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the gas-exchange input must parse")
      if (allocated(error)) return
      call grid%init(6, 5, 2, 1000.0_wp, 1000.0_wp)
      call state%init_from_config(cfg, grid)
      associate (wl => state%wombatlite)
         call check(error, wl%gas_exchange .and. wl%sources, "gas_exchange and sources reach the slot")
         if (allocated(error)) return
         call check(error, wl%xco2 == 3.5e-4_wp .and. wl%xo2 == 0.2_wp .and. wl%wind_const == 7.5_wp, &
                    "xco2, xo2 and wind_const reach the slot")
         if (allocated(error)) return
         call check(error, wl%pa_per_atm == 102500.0_wp, "pa_per_atm reaches the slot")
         if (allocated(error)) return
         call check(error, allocated(wl%stf_dic) .and. allocated(wl%stf_o2) .and. allocated(wl%kw_co2) .and. &
                    allocated(wl%kw_o2) .and. allocated(wl%gx_u10sq), "the gas fields are allocated")
         if (allocated(error)) return
         call check(error, all(wl%gx_u10sq == 56.25_wp), "the constant wind is seeded")
      end associate
   end subroutine test_knob_plumbing

   subroutine test_refusals(error)
      !! Every refusal of the gas exchange (`wombatlite_validate`) fires on its own trigger and names its reason in
      !! the error ring: no `sources`, no wind (no bulk forcing and no `wind_const`), `xco2` / `xo2` outside [0, 1],
      !! `pa_per_atm <= 0`, and the test-only `wind_const` with sea ice or with the bulk forcing. The plain case (a
      !! constant wind, no bulk forcing, no ice) is accepted.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: base, cfg
      integer, parameter :: NCASE = 10
      character(len=*), parameter :: REASON(NCASE) = [character(len=64) :: &
                                                      "gas_exchange = true requires sources = true", &
                                                      "gas_exchange = true needs a wind", &
                                                      "xco2 is a mole fraction", &
                                                      "xco2 is a mole fraction", &
                                                      "xo2 is a mole fraction", &
                                                      "xo2 is a mole fraction", &
                                                      "pa_per_atm (Pa per atmosphere) must be > 0", &
                                                      "pa_per_atm (Pa per atmosphere) must be > 0", &
                                                      "wind_const (test only) is refused", &
                                                      "wind_const (test only) is refused"]
      integer :: ierr, n, ic
      logical :: found

      call read_config_from_toml_string(gas_nml(1, .true., ""), base, ierr=ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "baseline config must read")
      if (allocated(error)) return
      call validate_config(base, ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "baseline config must validate")
      if (allocated(error)) return

      do ic = 1, NCASE
         cfg = base
         select case (ic)
         case (1)
            cfg%ocean%wombatlite%sources = .false.
         case (2)
            cfg%ocean%wombatlite%wind_const = -1.0_wp
         case (3)
            cfg%ocean%wombatlite%xco2 = -1.0e-6_wp
         case (4)
            cfg%ocean%wombatlite%xco2 = 1.5_wp
         case (5)
            cfg%ocean%wombatlite%xo2 = 1.2_wp
         case (6)
            cfg%ocean%wombatlite%xo2 = -0.1_wp
         case (7)
            cfg%ocean%wombatlite%pa_per_atm = 0.0_wp
         case (8)
            cfg%ocean%wombatlite%pa_per_atm = -101325.0_wp
         case (9)
            cfg%ocean%ice%enable = .true.
         case (10)
            cfg%ocean%bulk_flux%enable = .true.
         end select
         call error_ring_clear()
         call validate_config(cfg, ierr)
         call check(error, ierr /= OCEAN_STATUS_OK, "must be refused: "//trim(REASON(ic)))
         if (allocated(error)) return
         found = .false.
         do n = 0, error_ring_count() - 1
            if (index(error_ring_get(n), "[ocean.wombatlite]") > 0 .and. &
                index(error_ring_get(n), trim(REASON(ic))) > 0) then
               found = .true.
            end if
         end do
         call check(error, found, "the refusal must name its reason: "//trim(REASON(ic)))
         if (allocated(error)) return
      end do
   end subroutine test_refusals
#endif

end module test_wombatlite_gasex
