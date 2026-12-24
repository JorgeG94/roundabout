!! WOMBAT-lite air-sea gas exchange of CO2 (into `dic`) and O2 (into `o2`): column kernels.
module rdb_wombatlite_gasex
   !! Wiring (which tracers, `csurf = c Rho_0`, `alpha` from the carbonate solve, O2 solubility per atm of O2,
   !! timing) adapted from WOMBAT-lite (Buchanan et al., CSIRO; ACCESS-NRI GFDL-generic-tracers, CC-BY-4.0, see
   !! LICENSES/CC-BY-4.0-WOMBAT-lite.txt). The LAW is published science, from the papers: flux
   !! `F = kw (alpha p_air p_atm - csurf)` (OCMIP-2: Najjar & Orr 1999), positive INTO the ocean, `p_air = xCO2` or
   !! `xO2`; piston velocity `kw = (1 - ice) 0.31/3.6e5 u10^2 sqrt(660/Sc)` m s-1 (Wanninkhof 1992); Schmidt numbers
   !! of CO2 and O2 in seawater (Wanninkhof 2014, Table 1); O2 solubility (Garcia & Gordon 1992, Eq. 8, combined fit,
   !! T in 0..40 degC, S in 0..42) in mol m-3 with their molar volume 22.3916 dm3 mol-1, divided by 0.20946 so
   !! `alpha` is per atm of O2; CO2 `alpha = CO2*/pCO2` and `csurf = CO2*` of the surface layer's carbonate solve,
   !! times `Rho_0` = 1035 (constant, not the in-situ density; OM3 parity).
   !! Two phases around the ecosystem step (`ocean_wombatlite_source`): `wl_gasex_flux_impl` evaluates `alpha`,
   !! `csurf`, `Sc`, `kw` and both fluxes from the START-of-call surface state; `wl_gasex_deposit_impl` adds
   !! `F dt/Rho_0` to `dic` / `o2` of the first live layer after the source step (`rdb_conc_add_source`, explicit,
   !! before the implicit vertical solve; the reference puts it in the top row of that solve). The surface
   !! chemistry is re-derived every call; the reference reuses call `n-1`'s CO2 `alpha`/`csurf` (state one interval
   !! older) and its O2 ones (end of `n-1`). Inputs are interval means over the steps of the thermo window, as OM3
   !! couples them: within a window `alpha`, `csurf` and `Sc` are fixed, so the flux is linear in `openw u10sq` and
   !! `openw u10sq patm`, and those two 2-D quantities are accumulated every step (`wl_gasex_accumulate_impl`, the
   !! running mean of `rdb_ice_flux_avg`) and handed to the flux by `wl_gasex_effective_impl`; they are restart state.
   !! `u10sq` (m2 s-2), `openw` (`1 - ice`) and `patm` (atm) per owned cell come from `ocean_wombatlite_gas_inputs`.
   !! Deliberate parity differences, each documented where it lives: the thin-layer cap (`wl_piston_cap`), the
   !! Pa -> atm conversion (`pa_per_atm`, default the standard atmosphere), the O2 mole fraction (`WL_XO2_SOL`),
   !! the 0.31 coefficient with Wanninkhof (2014) Schmidt numbers (`WL_PISTON_A`). No live layer: zero flux.
   !! Non-finite input or failed solve: NaN flux (flagged by `wl_gasex_count_nonfinite`). Owned cells only.
   !! Transcendentals are the position-independent `rdb_sm_*` bodies of `rdb_safe_math_core.inc` / `_trig.inc`,
   !! included here as in the other WOMBAT-lite kernel modules; `sqrt` is the IEEE-exact intrinsic.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp, H_VANISHED, H_DIV_EPS
   use rdb_teos10_convert, only: pt_from_ct, sp_from_sr
   use rdb_wombatlite_carbonate, only: wl_carbonate_cell
   use rdb_wombatlite_types, only: WL_NAN
   implicit none
   private

   public :: wl_gasex_flux_impl
   public :: wl_gasex_deposit_impl
   public :: wl_gasex_surface_diag_impl
   public :: wl_gasex_count_nonfinite
   public :: wl_gasex_inputs_impl, wl_gasex_accumulate_impl, wl_gasex_effective_impl, wl_gasex_count_capped
   public :: wl_sc_co2, wl_sc_o2, wl_o2_solubility, wl_piston_velocity, wl_piston_cap, wl_gas_flux
   public :: WL_PA_PER_ATM_STD, WL_PA_PER_ATM_REF, WL_XO2_SOL, WL_PISTON_A

   real(wp), parameter :: WL_PISTON_A = 0.31_wp/3.6e5_wp
      !! Wanninkhof (1992) steady-wind coefficient, 0.31 cm h-1 (m s-1)-2 in m s-1 (m s-1)-2. Combined with the
      !! Wanninkhof (2014) Schmidt numbers below: OM3's own choice, kept for parity.
   real(wp), parameter :: WL_PA_PER_ATM_STD = 101325.0_wp
      !! The standard atmosphere (Pa per atm): the default of `[ocean.wombatlite] pa_per_atm`, so a standard
      !! sea-level pressure is exactly 1 atm.
   real(wp), parameter :: WL_PA_PER_ATM_REF = 102500.0_wp
      !! The reference's (and OM3's) conversion, 1/102500 = 9.7561e-6 atm per Pa. Against the standard atmosphere
      !! the air partial pressure is 1.15 % low (about 4.6 uatm at 400 ppm) and the O2 saturation lower by the same
      !! fraction. Set `pa_per_atm` to this for parity with the reference.
   real(wp), parameter :: WL_XO2_SOL = 0.20946_wp
      !! O2 mole fraction of dry air the Garcia & Gordon solubility refers to. The model's `xo2 = 0.21` (OM3's data
      !! table) against this 0.20946 makes the O2 saturation 0.26 % higher than for the exact fraction (parity).
   real(wp), parameter :: WL_O2_ML_TO_MOL = 1.0_wp/22.3916_wp
      !! mol per cm3 -> mol m-3 per (cm3 dm-3): 1 / (molar volume of O2, 22.3916 dm3 mol-1, Garcia & Gordon 1992).
   integer, parameter :: WL_GG_NA = 5, WL_GG_NB = 3
      !! Highest power of `Ts` in the `A` and in the `B` polynomial.
   real(wp), parameter :: WL_GG_A(0:WL_GG_NA) = [2.00907_wp, 3.22014_wp, 4.05010_wp, 4.94457_wp, -0.256847_wp, 3.88767_wp]
      !! Garcia & Gordon (1992) Table 1, `A0..A5` (cm3 dm-3, combined fit).
   real(wp), parameter :: WL_GG_B(0:WL_GG_NB) = [-6.24523e-3_wp, -7.37614e-3_wp, -1.03410e-2_wp, -8.17083e-3_wp]
      !! Garcia & Gordon (1992) Table 1, `B0..B3`.
   real(wp), parameter :: WL_GG_C0 = -4.88682e-7_wp
      !! Garcia & Gordon (1992) Table 1, `C0`.
   real(wp), parameter :: WL_GG_T_MIN = 0.0_wp, WL_GG_T_MAX = 40.0_wp
      !! Temperature range (degC) of the Garcia & Gordon fit; the solubility clips `t` to it.
   real(wp), parameter :: WL_GG_S_MIN = 0.0_wp, WL_GG_S_MAX = 42.0_wp
      !! Salinity range of the Garcia & Gordon fit; the solubility clips `s` to it.
   real(wp), parameter :: WL_T0_K = 273.15_wp
      !! 0 degC in K.
   real(wp), parameter :: WL_T25_K = 298.15_wp
      !! 25 degC in K, the numerator of the scaled temperature `Ts = ln((298.15 - t)/(273.15 + t))`.
   real(wp), parameter :: WL_SC_REF = 660.0_wp
      !! Reference Schmidt number of the Wanninkhof (1992) law (CO2 in seawater at 20 degC), dimensionless.
   real(wp), parameter :: WL_SC_FLOOR = 1.0_wp
      !! Floor of the Schmidt number in the piston velocity (dimensionless): a polynomial outside its range must
      !! not divide by a non-positive number.
   real(wp), parameter :: WL_N2P = 16.0_wp
      !! Nitrogen:phosphorus of the organic matter (mol N mol-1 P): phosphate is `no3/16`, as in the source step.

   ! Position-independent exp/log/sin/cos (`rdb_sm_*`): constants here, bodies in `contains`. NaN is the include's
   ! `SM_NAN`.
#include "rdb_safe_math_consts.inc"

contains

   pure function wl_sc_co2(t) result(sc)
      !! Schmidt number of CO2 in seawater, Wanninkhof (2014) Table 1 (`t` in degC): 668 at 20 degC.
      !$omp declare target
      real(wp), intent(in) :: t
      real(wp) :: sc
      sc = 2116.8_wp + t*(-136.25_wp + t*(4.7353_wp + t*(-0.092307_wp + t*0.0007555_wp)))
   end function wl_sc_co2

   pure function wl_sc_o2(t) result(sc)
      !! Schmidt number of O2 in seawater, Wanninkhof (2014) Table 1 (`t` in degC): 568 at 20 degC.
      !$omp declare target
      real(wp), intent(in) :: t
      real(wp) :: sc
      sc = 1920.4_wp + t*(-135.6_wp + t*(5.2122_wp + t*(-0.10939_wp + t*0.00093777_wp)))
   end function wl_sc_o2

   pure function wl_o2_solubility(t, s) result(alpha)
      !! O2 solubility (mol m-3 per atm of O2) at potential temperature `t` (degC) and salinity `s`: Garcia &
      !! Gordon (1992) Eq. 8 at `t` clipped to 0..40 and `s` to 0..42, `ln C* = A0 + sum A_i Ts^i + S (B0 + sum B_i Ts^i)
      !! + C0 S^2` with `Ts = ln((298.15 - t)/(273.15 + t))`, `C*` in cm3 dm-3, divided by the molar volume
      !! and by `WL_XO2_SOL`. NaN for a non-finite input (a `min`/`max` would turn it into a bound under `-fast`).
      !! At 10 degC, S = 35: `C* = 6.3147673` cm3 dm-3 = 0.2820150 mol m-3 (x 0.20946 below `alpha`).
      !$omp declare target
      real(wp), intent(in) :: t, s
      real(wp) :: alpha, tt, ss, ts, lnc

      if (.not. (ieee_is_finite(t) .and. ieee_is_finite(s))) then
         alpha = WL_NAN
         return
      end if
      tt = min(max(t, WL_GG_T_MIN), WL_GG_T_MAX)
      ss = min(max(s, WL_GG_S_MIN), WL_GG_S_MAX)
      ts = rdb_sm_log((WL_T25_K - tt)/(WL_T0_K + tt))
      lnc = WL_GG_A(0) + ts*(WL_GG_A(1) + ts*(WL_GG_A(2) + ts*(WL_GG_A(3) + ts*(WL_GG_A(4) + ts*WL_GG_A(5))))) &
            + ss*(WL_GG_B(0) + ts*(WL_GG_B(1) + ts*(WL_GG_B(2) + ts*WL_GG_B(3)))) + WL_GG_C0*ss*ss
      alpha = rdb_sm_exp(lnc)*WL_O2_ML_TO_MOL/WL_XO2_SOL
   end function wl_o2_solubility

   pure function wl_piston_velocity(u10sq, openw, sc) result(kw)
      !! Piston velocity (m s-1): `openw * 0.31/3.6e5 * u10sq * sqrt(660/Sc)`. `Sc` is floored at 1 (a polynomial
      !! outside its range must not divide by a non-positive number); non-finite `sc` or `u10sq` gives NaN.
      !$omp declare target
      real(wp), intent(in) :: u10sq, openw, sc
      real(wp) :: kw, scf

      if (.not. (ieee_is_finite(sc) .and. ieee_is_finite(u10sq) .and. ieee_is_finite(openw))) then
         kw = WL_NAN
         return
      end if
      scf = max(sc, WL_SC_FLOOR)
      kw = openw*WL_PISTON_A*u10sq*sqrt(WL_SC_REF/scf)
   end function wl_piston_velocity

   pure function wl_piston_cap(kw, h, dt) result(kc)
      !! The piston velocity an explicit step can use: `min(kw, h/dt)`, with `h` the thickness the deposit is mixed
      !! over (`h_eff` of `wl_gasex_flux_impl`), so that one step moves that water at most to saturation
      !! (`r = kw dt/h <= 1`; the explicit update `c + r (c_eq - c)` overshoots and diverges for `r > 2`).
      !! The reference makes no such cap (its layers are metres thick); it is the identity wherever `r <= 1`.
      !! NaN stays NaN. A parity difference: the deposit goes into the first live layer and the implicit solve
      !! then mixes it over the boundary layer, so `h` is `max(h_top, hbl)` within the live column; without the cap
      !! the explicit deposit diverged in the vanishing coastal layers of the island test basin. It does not
      !! guarantee a layer below saturation: the ecosystem changes `o2`/`dic` between flux and deposit, and a top
      !! layer thinner than `h` takes `h/h_top` of the deviation.
      !$omp declare target
      real(wp), intent(in) :: kw, h, dt
      real(wp) :: kc, kcap

      if (.not. (ieee_is_finite(kw) .and. ieee_is_finite(h) .and. ieee_is_finite(dt))) then
         kc = WL_NAN
         return
      end if
      kcap = h/dt
      kc = kw
      if (kw > kcap) kc = kcap
   end function wl_piston_cap

   pure function wl_gas_flux(kw, alpha, p_air, patm, csurf) result(f)
      !! OCMIP-2 flux `kw (alpha p_air patm - csurf)` (mol m-2 s-1, positive into the ocean); `p_air` the mole fraction
      !! and `patm` the sea-level pressure in atm.
      !$omp declare target
      real(wp), intent(in) :: kw, alpha, p_air, patm, csurf
      real(wp) :: f
      f = kw*(alpha*p_air*patm - csurf)
   end function wl_gas_flux

   subroutine wl_gasex_flux_impl(nx, ny, nz, is, ie, js, je, dt, rho0, xco2, xo2, convert, sil, h, k_top, zw, temp, salt, &
                                 no3, dic, alk, o2, u10sq, openw, patm, hbl, stf_dic, stf_o2, kw_co2, kw_o2, capped)
      !! The CO2 and O2 fluxes of the OWNED cells `is:ie, js:je` from the current (pre-source) surface state of the first
      !! live layer from the top `k_top` (`rdb_vl_first_live`): carbonate solve at the layer's lower-interface depth
      !! `zw` (phosphate `no3/16` floored at 0, silicate `sil`, as the source step), the Schmidt numbers and the
      !! O2 solubility at the same (optionally converted) T/S, then `kw` and `F`. `stf_*` mol m-2 s-1 into the
      !! ocean. The piston velocity is limited to `h_eff/dt` (`wl_piston_cap`), `h_eff = max(h_top, hbl)` bounded by
      !! the live column thickness, the water the implicit vertical solve mixes the deposit into (`hbl` the
      !! boundary-layer depth, m; a non-finite one counts as 0); `kw_*` are the APPLIED velocities (after the cap, what
      !! `stf_*` used) and `capped` is 1 where either was limited, else 0. The cap is the identity unless
      !! `kw dt > h_eff`. A column without live water gets 0; a failed solve or non-finite input gives NaN.
      integer, intent(in) :: nx, ny, nz, is, ie, js, je
      real(wp), intent(in) :: dt, rho0, xco2, xo2, sil
      logical, intent(in) :: convert
      real(wp), intent(in) :: h(nx, ny, nz), zw(nx, ny, nz), temp(nx, ny, nz), salt(nx, ny, nz)
      real(wp), intent(in) :: no3(nx, ny, nz), dic(nx, ny, nz), alk(nx, ny, nz), o2(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(in) :: u10sq(nx, ny), openw(nx, ny), patm(nx, ny), hbl(nx, ny)
      real(wp), intent(inout) :: stf_dic(nx, ny), stf_o2(nx, ny), kw_co2(nx, ny), kw_o2(nx, ny), capped(nx, ny)
      integer :: i, j, k, kt
      real(wp) :: tt, ss, r_co2, r_al, r_pco2
      real(wp) :: kc, ko, kca, koa, f_c, f_o, hcol, h_eff
      logical :: good

      do concurrent(j=js:je, i=is:ie) local(k, kt, tt, ss, r_co2, r_al, r_pco2, kc, ko, kca, koa, f_c, f_o, hcol, &
                                            h_eff, good)
         kt = rdb_vl_first_live(nx, ny, nz, h, i, j, k_top(i, j))
         if (rdb_vl_is_live(h(i, j, kt))) then
            call wl_gasex_surface_solve(convert, sil, temp(i, j, kt), salt(i, j, kt), no3(i, j, kt), dic(i, j, kt), &
                                        alk(i, j, kt), zw(i, j, kt), tt, ss, r_co2, r_al, r_pco2, good)
            ! The water the deposit is mixed into: the boundary layer, within the live column.
            hcol = 0.0_wp
            do k = 1, nz
               if (rdb_vl_is_live(h(i, j, k))) hcol = hcol + h(i, j, k)
            end do
            h_eff = h(i, j, kt)
            if (ieee_is_finite(hbl(i, j))) then
               if (hbl(i, j) > h_eff) h_eff = hbl(i, j)
            end if
            if (h_eff > hcol) h_eff = hcol
            kc = wl_piston_velocity(u10sq(i, j), openw(i, j), wl_sc_co2(tt))
            ko = wl_piston_velocity(u10sq(i, j), openw(i, j), wl_sc_o2(tt))
            kca = wl_piston_cap(kc, h_eff, dt)
            koa = wl_piston_cap(ko, h_eff, dt)
            f_c = wl_gas_flux(kca, r_al*rho0, xco2, patm(i, j), r_co2*rho0)
            f_o = wl_gas_flux(koa, wl_o2_solubility(tt, ss), xo2, patm(i, j), o2(i, j, kt)*rho0)
            if (.not. good) f_c = WL_NAN
            stf_dic(i, j) = f_c
            stf_o2(i, j) = f_o
            kw_co2(i, j) = kca
            kw_o2(i, j) = koa
            capped(i, j) = merge(1.0_wp, 0.0_wp, kca < kc .or. koa < ko)
         else
            stf_dic(i, j) = 0.0_wp
            stf_o2(i, j) = 0.0_wp
            kw_co2(i, j) = 0.0_wp
            kw_o2(i, j) = 0.0_wp
            capped(i, j) = 0.0_wp
         end if
      end do
   end subroutine wl_gasex_flux_impl

   pure subroutine wl_gasex_surface_solve(convert, sil, temp, salt, no3, dic, alk, zw, tt, ss, r_co2, r_al, r_pco2, &
                                          good)
      !! The surface carbonate solve of one column, the ONE text both `wl_gasex_flux_impl` and
      !! `wl_gasex_surface_diag_impl` call, so the diagnostics are the numbers the flux law used: the layer's T/S
      !! (converted CT -> theta, SA -> SP when `convert`) returned as `tt`, `ss`; phosphate `no3/WL_N2P` floored
      !! at 0 (a non-finite one stays NaN, never clamped); silicate `sil`; pressure from the lower-interface depth
      !! `zw` (m). Returns CO2* (`r_co2`, mol kg-1), its solubility (`r_al`, mol kg-1 atm-1), the aqueous pCO2
      !! (`r_pco2`, uatm) and whether the solve succeeded (`good`).
      !$omp declare target
      logical, intent(in) :: convert
      real(wp), intent(in) :: sil, temp, salt, no3, dic, alk, zw
      real(wp), intent(out) :: tt, ss, r_co2, r_al, r_pco2
      logical, intent(out) :: good
      integer :: nit
      real(wp) :: phos, r_h, r_hco3, r_co3, r_oc, r_oa

      tt = temp
      ss = salt
      if (convert) then
         tt = pt_from_ct(ss, tt)
         ss = sp_from_sr(ss)
      end if
      phos = no3/WL_N2P
      if (.not. ieee_is_finite(phos)) then
         phos = WL_NAN
      else if (phos < 0.0_wp) then
         phos = 0.0_wp
      end if
      call wl_carbonate_cell(tt, ss, dic, alk, phos, sil, zw, r_h, r_co2, r_hco3, r_co3, r_oc, r_oa, r_al, r_pco2, &
                             nit, good)
   end subroutine wl_gasex_surface_solve

   subroutine wl_gasex_surface_diag_impl(nx, ny, nz, is, ie, js, je, convert, sil, h, k_top, zw, temp, salt, &
                                         no3, dic, alk, pco2, csurf)
      !! The `pco2` and `dic_csurf` diagnostics of the OWNED cells: the surface carbonate solve of
      !! `wl_gasex_flux_impl` (the same layer and the same `wl_gasex_surface_solve` call, so the same numbers) with
      !! its aqueous pCO2 (uatm) and the unscaled CO2* of the flux law, `csurf` (mol kg-1: the framework's
      !! `dic_csurf`). A column without live water gets 0; a failed solve or non-finite input gives NaN.
      integer, intent(in) :: nx, ny, nz, is, ie, js, je
      real(wp), intent(in) :: sil
      logical, intent(in) :: convert
      real(wp), intent(in) :: h(nx, ny, nz), zw(nx, ny, nz), temp(nx, ny, nz), salt(nx, ny, nz)
      real(wp), intent(in) :: no3(nx, ny, nz), dic(nx, ny, nz), alk(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(inout) :: pco2(nx, ny), csurf(nx, ny)
      integer :: i, j, kt
      real(wp) :: tt, ss, r_co2, r_al, r_pco2
      logical :: good

      do concurrent(j=js:je, i=is:ie) local(kt, tt, ss, r_co2, r_al, r_pco2, good)
         kt = rdb_vl_first_live(nx, ny, nz, h, i, j, k_top(i, j))
         if (rdb_vl_is_live(h(i, j, kt))) then
            call wl_gasex_surface_solve(convert, sil, temp(i, j, kt), salt(i, j, kt), no3(i, j, kt), dic(i, j, kt), &
                                        alk(i, j, kt), zw(i, j, kt), tt, ss, r_co2, r_al, r_pco2, good)
            if (good) then
               pco2(i, j) = r_pco2
               csurf(i, j) = r_co2
            else
               pco2(i, j) = WL_NAN
               csurf(i, j) = WL_NAN
            end if
         else
            pco2(i, j) = 0.0_wp
            csurf(i, j) = 0.0_wp
         end if
      end do
   end subroutine wl_gasex_surface_diag_impl

   subroutine wl_gasex_deposit_impl(nx, ny, nz, is, ie, js, je, dt, rho0, h, k_top, stf_dic, stf_o2, dic, o2)
      !! Add the fluxes to `dic` and `o2` of the first live layer from the top of every owned column,
      !! `c + F dt / (Rho_0 h)` (`rdb_conc_add_source`: a layer at or below `H_VANISHED` refuses, so nothing is
      !! deposited into a column without live water). Explicit, before the implicit vertical diffusion.
      integer, intent(in) :: nx, ny, nz, is, ie, js, je
      real(wp), intent(in) :: dt, rho0
      real(wp), intent(in) :: h(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(in) :: stf_dic(nx, ny), stf_o2(nx, ny)
      real(wp), intent(inout) :: dic(nx, ny, nz), o2(nx, ny, nz)
      integer :: i, j, kt

      do concurrent(j=js:je, i=is:ie) local(kt)
         kt = rdb_vl_first_live(nx, ny, nz, h, i, j, k_top(i, j))
         dic(i, j, kt) = rdb_conc_add_source(dic(i, j, kt), h(i, j, kt), stf_dic(i, j)*dt/rho0)
         o2(i, j, kt) = rdb_conc_add_source(o2(i, j, kt), h(i, j, kt), stf_o2(i, j)*dt/rho0)
      end do
   end subroutine wl_gasex_deposit_impl

   subroutine wl_gasex_count_nonfinite(nx, ny, is, ie, js, je, stf_dic, stf_o2, nfail)
      !! Number of owned cells whose CO2 or O2 flux is not finite (a failed solve or a bad wind, ice or pressure
      !! input). One accumulator; the caller reduces it over the ranks so every rank takes the same verdict.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: stf_dic(nx, ny), stf_o2(nx, ny)
      integer, intent(out) :: nfail
      integer :: i, j

      nfail = 0
      !$omp target teams distribute parallel do collapse(2) reduction(+:nfail)
      do j = js, je
         do i = is, ie
            if (.not. (ieee_is_finite(stf_dic(i, j)) .and. ieee_is_finite(stf_o2(i, j)))) nfail = nfail + 1
         end do
      end do
   end subroutine wl_gasex_count_nonfinite

   subroutine wl_gasex_count_capped(nx, ny, is, ie, js, je, capped, ncap)
      !! Number of owned cells whose piston velocity the thin-layer cap limited (`capped = 1`). One accumulator.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: capped(nx, ny)
      integer, intent(out) :: ncap
      integer :: i, j

      ncap = 0
      !$omp target teams distribute parallel do collapse(2) reduction(+:ncap)
      do j = js, je
         do i = is, ie
            if (capped(i, j) > 0.5_wp) ncap = ncap + 1
         end do
      end do
   end subroutine wl_gasex_count_capped

   subroutine wl_gasex_accumulate_impl(nx, ny, is, ie, js, je, w, u10sq, openw, patm, a_wo, a_wop)
      !! Fold one step's inputs into the window means of the owned cells, one launch: `a <- a + (x - a) w` for
      !! `x = openw u10sq` and `x = openw u10sq patm`, `w = dt/(t_acc + dt)` (the caller advances `t_acc`). At
      !! `w = 1` into zeroed means the result is `x` itself, bitwise (thermo ratio 1). Non-finite inputs propagate.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: w
      real(wp), intent(in) :: u10sq(nx, ny), openw(nx, ny), patm(nx, ny)
      real(wp), intent(inout) :: a_wo(nx, ny), a_wop(nx, ny)
      integer :: i, j
      real(wp) :: wo

      do concurrent(j=js:je, i=is:ie) local(wo)
         wo = openw(i, j)*u10sq(i, j)
         a_wo(i, j) = a_wo(i, j) + (wo - a_wo(i, j))*w
         a_wop(i, j) = a_wop(i, j) + (wo*patm(i, j) - a_wop(i, j))*w
      end do
   end subroutine wl_gasex_accumulate_impl

   subroutine wl_gasex_effective_impl(nx, ny, is, ie, js, je, a_wo, a_wop, u10sq, openw, patm)
      !! The inputs `wl_gasex_flux_impl` reads for a window of means: `u10sq = <openw u10sq>`, `openw = 1` and
      !! `patm = <openw u10sq patm>/<openw u10sq>` (1 where the window had no open-water wind; NaN where the
      !! pressure mean is not finite), so the flux `kw (alpha x patm - csurf)` is the window mean of the
      !! instantaneous fluxes at fixed `alpha`, `csurf`, `Sc`. Owned cells.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: a_wo(nx, ny), a_wop(nx, ny)
      real(wp), intent(inout) :: u10sq(nx, ny), openw(nx, ny), patm(nx, ny)
      integer :: i, j

      do concurrent(j=js:je, i=is:ie)
         u10sq(i, j) = a_wo(i, j)
         openw(i, j) = 1.0_wp
         if (.not. ieee_is_finite(a_wop(i, j))) then
            patm(i, j) = WL_NAN
         else if (a_wo(i, j) > 0.0_wp) then
            patm(i, j) = a_wop(i, j)/a_wo(i, j)
         else
            patm(i, j) = 1.0_wp
         end if
      end do
   end subroutine wl_gasex_effective_impl

   subroutine wl_gasex_inputs_impl(nx, ny, ng, nxp, nyp, nz, wind_relative, wet_t, angle_dx, uas, vas, psl, &
                                   open_water, u_face, v_face, h, k_top, pa_per_atm, u10sq, openw, patm)
      !! The three per-cell inputs of the flux from the prescribed atmosphere, over the PHYSICAL interior only (ghost
      !! forcing is 0). `u10sq` is the squared magnitude of the 10 m wind rotated to the model axes by `angle_dx`,
      !! taken relative to the surface current of the first live layer when `wind_relative` (the same relative wind the
      !! bulk formulae use for the turbulent fluxes), 0 on land; `openw` is the bulk forcing's open-water fraction
      !! (`1 - ice`); `patm = psl / pa_per_atm`. Not a seam-exchanged field: read on owned cells only.
      integer, intent(in) :: nx, ny, ng, nxp, nyp, nz
      logical, intent(in) :: wind_relative
      real(wp), intent(in) :: wet_t(nx, ny), angle_dx(nx, ny), uas(nx, ny), vas(nx, ny), psl(nx, ny)
      real(wp), intent(in) :: open_water(nx, ny)
      real(wp), intent(in) :: u_face(nx + 1, ny, nz), v_face(nx, ny + 1, nz), h(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(in) :: pa_per_atm
         !! Pa per atmosphere (> 0), `[ocean.wombatlite] pa_per_atm`.
      real(wp), intent(inout) :: u10sq(nx, ny), openw(nx, ny), patm(nx, ny)
      integer :: i, j, ii, jj, kt
      real(wp) :: ca, sa, ug, vg, uc, vc

      do concurrent(j=1:nyp, i=1:nxp) local(ii, jj, kt, ca, sa, ug, vg, uc, vc)
         ii = ng + i
         jj = ng + j
         kt = rdb_vl_first_live(nx, ny, nz, h, ii, jj, k_top(ii, jj))
         if (wet_t(ii, jj) > 0.5_wp) then
            ca = rdb_sm_cos(angle_dx(ii, jj))
            sa = rdb_sm_sin(angle_dx(ii, jj))
            ug = ca*uas(ii, jj) + sa*vas(ii, jj)
            vg = -sa*uas(ii, jj) + ca*vas(ii, jj)
            uc = 0.0_wp
            vc = 0.0_wp
            if (wind_relative) then
               uc = 0.5_wp*(u_face(ii, jj, kt) + u_face(ii + 1, jj, kt))
               vc = 0.5_wp*(v_face(ii, jj, kt) + v_face(ii, jj + 1, kt))
            end if
            u10sq(ii, jj) = (ug - uc)*(ug - uc) + (vg - vc)*(vg - vc)
            openw(ii, jj) = open_water(ii, jj)
            patm(ii, jj) = psl(ii, jj)/pa_per_atm
         else
            u10sq(ii, jj) = 0.0_wp
            openw(ii, jj) = 0.0_wp
            patm(ii, jj) = 1.0_wp
         end if
      end do
   end subroutine wl_gasex_inputs_impl

#include "rdb_vanished_layer.inc"
#include "rdb_tracer_conc.inc"
#include "rdb_safe_math_core.inc"
#include "rdb_safe_math_trig.inc"

end module rdb_wombatlite_gasex
