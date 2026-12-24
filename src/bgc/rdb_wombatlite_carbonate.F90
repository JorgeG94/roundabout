!! Seawater carbonate chemistry for WOMBATlite: a device-callable per-cell solver ported from mocsy.
module rdb_wombatlite_carbonate
   ! SPDX-License-Identifier: MIT
   !
   ! Ported from mocsy (Orr & Epitalon 2015, Geosci. Model Dev. 8, 485-499;
   ! https://github.com/jamesorr/mocsy, MIT licence): `vars`, `constants`, `varsolver`,
   ! `p80` and `sw_ptmp`/`sw_adtg`. The pH solver and alkalinity residual are NOT ported: they
   ! are an independent implementation from the literature (see below). Translated to roundabout's scalar
   ! device-callable form and reduced to the one option set ACCESS-OM3 runs; see NOTICE.
   !
   ! Copyright (c) 2014 jamesorr
   !
   ! Permission is hereby granted, free of charge, to any person obtaining a copy of this
   ! software and associated documentation files (the "Software"), to deal in the Software
   ! without restriction, including without limitation the rights to use, copy, modify, merge,
   ! publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons
   ! to whom the Software is furnished to do so, subject to the following conditions:
   !
   ! The above copyright notice and this permission notice shall be included in all copies or
   ! substantial portions of the Software.
   !
   ! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
   ! INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR
   ! PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE
   ! FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
   ! OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
   ! DEALINGS IN THE SOFTWARE.
   !
   !! `wl_carbonate_cell` takes potential temperature, salinity, DIC, alkalinity, phosphate,
   !! silicate and depth and returns [H+] (total scale), CO2*, HCO3-, CO3--, calcite and aragonite
   !! saturation, pCO2 and `alpha = CO2*/(pCO2 1e-6)`. It is `mocsy_vars::vars` for ONE point with
   !! the options ACCESS-OM3 (`FMS_ocmip2_co2calc`) selects: mol/kg; temperature potential;
   !! pressure from depth at latitude 30 degrees (Saunders 1981); total boron of Lee et al. (2010);
   !! K1, K2 of Millero (2010), seawater-scale set converted to total as mocsy `m10` does; KF of
   !! Dickson & Riley (1979) per Dickson & Goyet (1994); in-situ pressure gas option; 1 atm. Other
   !! mocsy options, the Revelle factor, derivatives, density and I/O are not ported. OM3's input
   !! guards come first (S >= 84 alk, T >= -2 degC, 1e-10 floors, 4 mol/kg ceilings, S <= 200); a
   !! NaN input is a failure, not laundered by `max`/`min` (a floor under `-fast`).
   !! pH: `wl_solve_h`, an independent implementation (not ported from SolveSAPHE or mocsy) of the
   !! safeguarded Newton-in-a-bracket solver class of Munhoven (2013, Geosci. Model Dev. 6,
   !! 1367-1388) for the alkalinity of Dickson (1981) and Dickson et al. (2007). Non-convergence or
   !! a non-finite value gives NaN outputs and `ok = .false.`, never the bracket midpoint. The
   !! residual's `[HSO4-]` uses the total-scale [H+] (`WL_HSO4_TOTAL_H`, OM3's mocsy), the
   !! speciation (mocsy `varsolver`) the free-scale one, so CO2* + HCO3- + CO3-- matches DIC only
   !! to ~3e-7 relative, as in the reference. Device contract: `pure`, scalar arguments (no bundle
   !! type in device code), no allocation or module state, `exp`/`log` from the module-local
   !! `rdb_safe_math_core.inc`. The model calls `wl_carbonate_eco_impl` (the source step's field
   !! solve) and `wl_carbonate_cell` (the gas-exchange surface and sediment pore-water solves);
   !! `wl_carbonate_field_impl` and `wl_carbonate_count_failed` drive the unit test. Unlike mocsy:
   !! failure is NaN (mocsy: 1e20); `10**x` is `exp(x ln 10)`; mocsy's default-REAL literals in
   !! double code (`MQ_*`) keep their single-precision values, so against the 265-cell OM3
   !! reference the port agrees to 4.7e-13 (htotal), 1e-14 (alpha) and 1.5e-10 (CO3, omega, pCO2,
   !! CO2*) on the nvfortran and gfortran CPU builds; with the double values it would be ~1e-7.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int32, int64
   use rdb_constants, only: wp, H_VANISHED
   use rdb_teos10_convert, only: pt_from_ct, sp_from_sr
   implicit none
   private

   public :: wl_carbonate_cell
   public :: wl_carbonate_constants
   public :: wl_alk_residual
   public :: wl_solve_h
   public :: wl_carbonate_field_impl
   public :: wl_carbonate_count_failed
   public :: wl_carbonate_eco_impl
   public :: wl_carbonate_count_nonfinite
   public :: WL_MAX_ITER

   logical, parameter :: WL_HSO4_TOTAL_H = .true.
      !! `[HSO4-]` of the alkalinity residual from the total-scale [H+] (OM3 / mocsy convention,
      !! needed to match the reference data) rather than from the free-scale one (exact Dickson).
   integer, parameter :: WL_MAX_ITER = 50
      !! Iteration bound of the pH solver (Munhoven 2013 uses 50; the measured maximum is far lower).
   real(wp), parameter :: WL_EPSLN = 1.0e-10_wp
      !! Floor on S, alk, DIC, silicate, phosphate (OM3 `mocsy_nml%epsln`).
   real(wp), parameter :: WL_T_MIN = -2.0_wp
      !! Temperature floor, degC (OM3 `minimum_temperature`).
   real(wp), parameter :: WL_S_MAX = 200.0_wp
      !! Salinity ceiling (OM3 `maximum_salinity`).
   real(wp), parameter :: WL_C_MAX = 4.0_wp
      !! Ceiling on alk, DIC, silicate, phosphate, mol/kg (OM3 `max_species_value`, pure NaCl at 200).
   real(wp), parameter :: WL_S_PER_ALK = 84.0_wp
      !! Salinity floor `S >= 84 alk` (molar mass of NaHCO3, g/mol; OM3 `sal_floor_based_on_alk`).
   real(wp), parameter :: WL_LAT_DEG = 30.0_wp
      !! Latitude used for depth -> pressure (OM3 wrapper), degrees.
   real(wp), parameter :: WL_PATM = 1.0_wp
      !! Atmospheric pressure, atm (OM3 wrapper).
   real(wp), parameter :: WL_R_BAR = 83.14472_wp
      !! Gas constant, cm3 bar/(mol K) (CODATA 2006, as mocsy): pressure corrections of the constants.
   real(wp), parameter :: WL_R_ATM = 82.05736_wp
      !! Gas constant, cm3 atm/(mol K) (CODATA 2006, as mocsy): K0 pressure term and fugacity.
   real(wp), parameter :: WL_VBAR_CO2 = 32.3_wp
      !! Partial molal volume of CO2 in seawater, cm3/mol (Weiss 1974, Appendix para. 3).
   real(wp), parameter :: WL_ITS90_OFFSET = 0.0002_wp
      !! `t90 = WL_ITS90_SLOPE t68 + WL_ITS90_OFFSET`, degC (Dickson et al. 2007, ch. 5).
   real(wp), parameter :: WL_ITS90_SLOPE = 0.99975_wp
      !! Slope of the IPTS-68 -> ITS-90 conversion (double value; see `MQ_ITS90_SLOPE`).
   real(wp), parameter :: WL_T0_K = 273.15_wp
      !! 0 degC in K.
   ! mocsy writes a few constants as default-REAL literals inside double-precision code, so the
   ! value used is the single-precision rounding of the printed one (relative error up to 3e-8).
   ! They are kept at mocsy's value so this port matches OM3 to the accuracy the module header
   ! states; each is within the uncertainty of the quantity it multiplies, and none changes any
   ! result by more than ~1e-7.
   real(wp), parameter :: MQ_SIN_LAT = 0.5000000126183913_wp
      !! `sin(30 deg)` as mocsy evaluates it, with pi = 3.141592654 held in single precision.
   real(wp), parameter :: MQ_P80_A = 5.919999908655882e-3_wp
      !! `5.92e-3` of the pressure formula as single precision.
   real(wp), parameter :: MQ_P80_B = 5.249999929219484e-3_wp
      !! `5.25e-3` as single precision.
   real(wp), parameter :: MQ_P80_C = 8.8400001914124e-6_wp
      !! `8.84e-6` as single precision.
   real(wp), parameter :: MQ_P80_D = 4.4200000957062e-6_wp
      !! `4.42e-6` as single precision.
   real(wp), parameter :: MQ_ITS90_SLOPE = 0.999750018119812_wp
      !! `0.99975` as single precision: mocsy `vars` uses it for the temperature of the fugacity
      !! coefficient (the one used for the constants has the double value).
   real(wp), parameter :: MQ_KS_C771 = 771.5399780273438_wp
      !! `771.54` of the Dickson (1990) KS fit as single precision.
   real(wp), parameter :: WL_LN10 = 2.302585092994045684018_wp
   real(wp), parameter :: WL_LOG10E = 1.0_wp/WL_LN10

   ! Pressure-correction coefficients of the equilibrium constants (Millero 1995, Table 9 /
   ! mocsy `constants`): delta v = a0 + a1 t + a2 t^2, delta kappa = b0 + b1 t, in cm3/mol and
   ! cm3/mol/bar. Index: 1 K1, 2 K2, 3 Kb, 4 Kw, 5 Ks, 6 Kf, 7 Kspc, 8 Kspa, 9 K1p, 10 K2p,
   ! 11 K3p, 12 Ksi.
   integer, parameter :: N_PC = 12
      !! Number of pressure-corrected constants.
   real(wp), parameter :: PC_A0(N_PC) = [-25.5_wp, -15.82_wp, -29.48_wp, -20.02_wp, &
                                         -18.03_wp, -9.78_wp, -48.76_wp, -45.96_wp, &
                                         -14.51_wp, -23.12_wp, -26.57_wp, -29.48_wp]
   real(wp), parameter :: PC_A1(N_PC) = [0.1271_wp, -0.0219_wp, 0.1622_wp, 0.1119_wp, &
                                         0.0466_wp, -0.0090_wp, 0.5304_wp, 0.5304_wp, &
                                         0.1211_wp, 0.1758_wp, 0.2020_wp, 0.1622_wp]
   real(wp), parameter :: PC_A2(N_PC) = [0.0_wp, 0.0_wp, -2.608e-3_wp, -1.409e-3_wp, &
                                         0.316e-3_wp, -0.942e-3_wp, 0.0_wp, 0.0_wp, &
                                         -0.321e-3_wp, -2.647e-3_wp, -3.042e-3_wp, -2.6080e-3_wp]
   real(wp), parameter :: PC_B0(N_PC) = [-3.08e-3_wp, 1.13e-3_wp, -2.84e-3_wp, -5.13e-3_wp, &
                                         -4.53e-3_wp, -3.91e-3_wp, -11.76e-3_wp, -11.76e-3_wp, &
                                         -2.67e-3_wp, -5.15e-3_wp, -4.08e-3_wp, -2.84e-3_wp]
   real(wp), parameter :: PC_B1(N_PC) = [0.0877e-3_wp, -0.1475e-3_wp, 0.0_wp, 0.0794e-3_wp, &
                                         0.09e-3_wp, 0.054e-3_wp, 0.3692e-3_wp, 0.3692e-3_wp, &
                                         0.0427e-3_wp, 0.09e-3_wp, 0.0714e-3_wp, 0.0_wp]

   ! Position-independent exp/log (`rdb_sm_*`): constants here, bodies in `contains`. NaN is the
   ! include's `SM_NAN`.
#include "rdb_safe_math_consts.inc"

contains

#include "rdb_safe_math_core.inc"

   pure function wl_pressure_corr(ipc, t, prb, tk) result(lnk)
      !! `ln(K(P)/K(0))` for constant `ipc` (Millero 1995; mocsy `constants`): temperature `t`
      !! in degC, hydrostatic pressure `prb` in bar, `tk` in K, gas constant `WL_R_BAR`.
      !$omp declare target
      integer, intent(in) :: ipc
      real(wp), intent(in) :: t, prb, tk
      real(wp) :: lnk
      real(wp) :: dv, dk

      dv = PC_A0(ipc) + PC_A1(ipc)*t + PC_A2(ipc)*t*t
      dk = PC_B0(ipc) + PC_B1(ipc)*t
      lnk = (-dv + 0.5_wp*dk*prb)*prb/(WL_R_BAR*tk)
   end function wl_pressure_corr

   pure function wl_sw_adtg(s, t, p) result(g)
      !! Adiabatic temperature gradient, degC/dbar (Bryden 1973, as in UNESCO 1983 / mocsy
      !! `sw_adtg`); `s` psu, `t` degC (IPTS-68), `p` dbar.
      !$omp declare target
      real(wp), intent(in) :: s, t, p
      real(wp) :: g
      real(wp), parameter :: SREF = 35.0_wp

      g = 3.5803e-5_wp + (8.5258e-6_wp + (-6.836e-8_wp + 6.6228e-10_wp*t)*t)*t &
          + (1.8932e-6_wp - 4.2393e-8_wp*t)*(s - SREF) &
          + ((1.8741e-8_wp + (-6.7795e-10_wp + (8.733e-12_wp - 5.4481e-14_wp*t)*t)*t) &
             + (-1.1351e-10_wp + 2.7759e-12_wp*t)*(s - SREF))*p &
          + (-4.6206e-13_wp + (1.8676e-14_wp - 2.1687e-16_wp*t)*t)*p*p
   end function wl_sw_adtg

   pure function wl_sw_ptmp(s, t, p, pr) result(th)
      !! Temperature of a parcel moved adiabatically from pressure `p` to `pr` (dbar), 4th
      !! order Runge-Kutta (Fofonoff & Millard 1983; mocsy `sw_ptmp`).
      !$omp declare target
      real(wp), intent(in) :: s, t, p, pr
      real(wp) :: th
      real(wp) :: del_p, del_th, q, r2

      r2 = sqrt(2.0_wp)
      del_p = pr - p
      del_th = del_p*wl_sw_adtg(s, t, p)
      th = t + 0.5_wp*del_th
      q = del_th

      del_th = del_p*wl_sw_adtg(s, th, p + 0.5_wp*del_p)
      th = th + (1.0_wp - 1.0_wp/r2)*(del_th - q)
      q = (2.0_wp - r2)*del_th + (-2.0_wp + 3.0_wp/r2)*q

      del_th = del_p*wl_sw_adtg(s, th, p + 0.5_wp*del_p)
      th = th + (1.0_wp + 1.0_wp/r2)*(del_th - q)
      q = (2.0_wp + r2)*del_th + (-2.0_wp - 3.0_wp/r2)*q

      del_th = del_p*wl_sw_adtg(s, th, p + del_p)
      th = th + (del_th - 2.0_wp*q)/6.0_wp
   end function wl_sw_ptmp

   pure subroutine wl_alk_residual(ta, h, tc, bt, pt, sit, st, ft, k1, k2, kb, kw, ks, kf, &
                                   k1p, k2p, k3p, ksi, f, dfdh)
      !! Residual `f = TA_model(h) - ta` and `dfdh = df/dh` at total-scale [H+] `h` (mol/kg).
      !! `TA_model` is the total alkalinity of Dickson (1981, Mar. Chem. 10, 309-316; Dickson et
      !! al. 2007, PICES Spec. Publ. 3, ch. 2): `[HCO3-] + 2[CO3--] + [B(OH)4-] + [OH-] + [HPO4--]
      !! + 2[PO4---] + [SiO(OH)3-] - [H+]free - [HSO4-] - [HF] - [H3PO4]`, `[H+]free = h/(1 +
      !! st/ks)`, each species from its total and the constants of `wl_carbonate_constants`.
      !! Every term is rational in `h` (phosphate: one fraction over `h^3 + k1p h^2 + k1p k2p h
      !! + k1p k2p k3p`), so the derivative is analytic and negative. `[HSO4-]` is `st h/(h + ks)`
      !! with `WL_HSO4_TOTAL_H` (OM3/mocsy convention, the reference data's), else the exact
      !! `st hf/(hf + ks)`, `hf = [H+]free` (moves [H+] ~4e-7 relative).
      !$omp declare target
      real(wp), intent(in) :: ta, h, tc, bt, pt, sit, st, ft
      real(wp), intent(in) :: k1, k2, kb, kw, ks, kf, k1p, k2p, k3p, ksi
      real(wp), intent(out) :: f, dfdh
      real(wp) :: k12, dc, nc, hf_free, c_free, hs, np, dp, dnp, ddp, k12p
      real(wp) :: bh, sh, fh, hso4, dhso4

      k12 = k1*k2
      c_free = 1.0_wp/(1.0_wp + st/ks)
      hf_free = c_free*h
      ! carbonate: tc (k1 h + 2 k1 k2)/(h^2 + k1 h + k1 k2)
      dc = h*h + k1*h + k12
      nc = k1*h + 2.0_wp*k12
      ! phosphate: pt (k1p k2p h + 2 k1p k2p k3p - h^3)/D
      k12p = k1p*k2p
      dp = h*h*h + k1p*h*h + k12p*h + k12p*k3p
      np = k12p*h + 2.0_wp*k12p*k3p - h*h*h
      dnp = k12p - 3.0_wp*h*h
      ddp = 3.0_wp*h*h + 2.0_wp*k1p*h + k12p
      bh = 1.0_wp/(kb + h)
      sh = 1.0_wp/(ksi + h)
      fh = 1.0_wp/(kf + h)
      if (WL_HSO4_TOTAL_H) then
         hs = 1.0_wp/(h + ks)
         hso4 = st*h*hs
         dhso4 = st*ks*hs*hs
      else
         hs = 1.0_wp/(hf_free + ks)
         hso4 = st*hf_free*hs
         dhso4 = st*ks*c_free*hs*hs
      end if

      f = tc*nc/dc + bt*kb*bh + kw/h + pt*np/dp + sit*ksi*sh &
          - hf_free - hso4 - ft*h*fh - ta
      dfdh = tc*(k1*dc - nc*(2.0_wp*h + k1))/(dc*dc) &
             - bt*kb*bh*bh - kw/(h*h) &
             + pt*(dnp*dp - np*ddp)/(dp*dp) &
             - sit*ksi*sh*sh - c_free - dhso4 - ft*kf*fh*fh
   end subroutine wl_alk_residual

   pure subroutine wl_solve_h(ta, tc, bt, pt, sit, st, ft, k1, k2, kb, kw, ks, kf, k1p, k2p, &
                              k3p, ksi, h, niter, ok)
      !! Solve `TA_model(h) = ta` (`wl_alk_residual`) for the total-scale [H+] `h` > 0, in the
      !! manner of Munhoven (2013, Geosci. Model Dev. 6, 1367-1388): Newton in `ln h` inside a
      !! sign-maintained bracket (`TA_model` falls with `h`), geometric bisection when the step
      !! leaves it, is non-finite, or the last Newton step did not halve `|f|`. Bracket from bounds
      !! on the non-water terms, which lie in `[-(st+ft+pt), 2tc+bt+2pt+sit]`: the positive root
      !! of `c h^2 + q h - kw = 0`, `c = 1/(1+st/ks)`, with `q = ta - (2tc+bt+2pt+sit)` bounds `h`
      !! above, with `q = ta+st+ft+pt` below. First guess: carbonate-alkalinity quadratic. Stops at
      !! a relative step < `WL_RTOL_H` (or round-off bracket) within `WL_MAX_ITER`; `niter` counts
      !! residual evaluations. Failure gives `h` = NaN, `ok = .false.`, never a bracket value.
      !$omp declare target
      real(wp), intent(in) :: ta, tc, bt, pt, sit, st, ft
      real(wp), intent(in) :: k1, k2, kb, kw, ks, kf, k1p, k2p, k3p, ksi
      real(wp), intent(out) :: h
      integer, intent(out) :: niter
      logical, intent(out) :: ok
      real(wp), parameter :: WL_RTOL_H = 1.0e-12_wp
         !! Relative Newton step below which the iteration has converged.
      real(wp), parameter :: WL_BRACKET_PAD = 1.0e-6_wp
         !! Relative widening of the analytic bracket against round-off in its construction.
      real(wp), parameter :: WL_H_FIRST_GUESS = 1.0e-8_wp
         !! [H+] (mol/kg, pH 8) at which the first guess evaluates the borate alkalinity.
      real(wp), parameter :: WL_MAX_LN_STEP = 50.0_wp
         !! Largest Newton step in ln[H+] taken; a larger one falls back to bisection.
      real(wp) :: c, q, cmax, hlo, hhi, hn, x, f, df, fprev, dx, ca, bcarb, qa, qb, qc, disc
      logical :: newton_prev, conv

      h = SM_NAN
      niter = 0
      ok = .false.
      if (.not. (ieee_is_finite(ta) .and. ieee_is_finite(tc) .and. ieee_is_finite(bt) &
                 .and. ieee_is_finite(pt) .and. ieee_is_finite(sit) .and. ieee_is_finite(st) &
                 .and. ieee_is_finite(ft))) return
      if (.not. (ieee_is_finite(k1) .and. ieee_is_finite(k2) .and. ieee_is_finite(kb) &
                 .and. ieee_is_finite(kw) .and. ieee_is_finite(ks) .and. ieee_is_finite(kf) &
                 .and. ieee_is_finite(k1p) .and. ieee_is_finite(k2p) &
                 .and. ieee_is_finite(k3p) .and. ieee_is_finite(ksi))) return
      if (.not. (tc >= 0.0_wp .and. bt >= 0.0_wp .and. pt >= 0.0_wp .and. sit >= 0.0_wp &
                 .and. st >= 0.0_wp .and. ft >= 0.0_wp)) return
      if (.not. (k1 > 0.0_wp .and. k2 > 0.0_wp .and. kb > 0.0_wp .and. kw > 0.0_wp &
                 .and. ks > 0.0_wp .and. kf > 0.0_wp .and. k1p > 0.0_wp .and. k2p > 0.0_wp &
                 .and. k3p > 0.0_wp .and. ksi > 0.0_wp)) return

      ! Bracket from the bounds on the non-water terms.
      c = 1.0_wp/(1.0_wp + st/ks)
      cmax = 2.0_wp*tc + bt + 2.0_wp*pt + sit
      q = ta + st + ft + pt                       ! lower bound of h
      if (.not. (q > 0.0_wp)) return
      hlo = 2.0_wp*kw/(q + sqrt(q*q + 4.0_wp*c*kw))
      q = ta - cmax                               ! upper bound of h
      if (q > 0.0_wp) then
         hhi = 2.0_wp*kw/(q + sqrt(q*q + 4.0_wp*c*kw))
      else
         hhi = (-q + sqrt(q*q + 4.0_wp*c*kw))/(2.0_wp*c)
      end if
      hlo = hlo*(1.0_wp - WL_BRACKET_PAD)
      hhi = hhi*(1.0_wp + WL_BRACKET_PAD)
      if (.not. (ieee_is_finite(hlo) .and. ieee_is_finite(hhi))) return
      if (.not. (hlo > 0.0_wp .and. hhi > hlo)) return

      ! First guess: carbonate alkalinity left after borate, as a quadratic in h.
      bcarb = bt*kb/(kb + WL_H_FIRST_GUESS)
      ca = ta - bcarb
      hn = sqrt(hlo*hhi)
      if (ca > 0.0_wp .and. ca < 2.0_wp*tc) then
         qa = ca
         qb = (ca - tc)*k1
         qc = (ca - 2.0_wp*tc)*k1*k2
         disc = qb*qb - 4.0_wp*qa*qc
         if (disc > 0.0_wp) then
            x = (-qb + sqrt(disc))/(2.0_wp*qa)
            if (ieee_is_finite(x)) then
               if (x > hlo .and. x < hhi) hn = x
            end if
         end if
      end if
      h = hn
      fprev = 0.0_wp
      newton_prev = .false.
      conv = .false.

      do niter = 1, WL_MAX_ITER
         call wl_alk_residual(ta, h, tc, bt, pt, sit, st, ft, k1, k2, kb, kw, ks, kf, &
                              k1p, k2p, k3p, ksi, f, df)
         if (.not. (ieee_is_finite(f) .and. ieee_is_finite(df))) then
            h = SM_NAN
            return
         end if
         if (f == 0.0_wp) then
            conv = .true.
            exit
         end if
         if (f > 0.0_wp) then
            hlo = h                               ! TA_model too high: h too small
         else
            hhi = h
         end if
         if (hhi - hlo <= 4.0_wp*epsilon(1.0_wp)*hhi) then
            conv = .true.
            exit
         end if
         ! Newton in ln h unless the previous Newton step failed to halve |f|.
         hn = SM_NAN
         if (df < 0.0_wp .and. .not. (newton_prev .and. abs(f) > 0.5_wp*abs(fprev))) then
            dx = -f/(h*df)
            if (ieee_is_finite(dx)) then
               if (abs(dx) < WL_MAX_LN_STEP) hn = h*rdb_sm_exp(dx)
            end if
         end if
         if (ieee_is_finite(hn)) then
            if (hn > hlo .and. hn < hhi) then
               newton_prev = .true.
               fprev = f
               if (abs(hn - h) <= WL_RTOL_H*h) then
                  h = hn
                  conv = .true.
                  exit
               end if
               h = hn
               cycle
            end if
         end if
         newton_prev = .false.
         h = sqrt(hlo*hhi)
      end do
      if (niter > WL_MAX_ITER) niter = WL_MAX_ITER
      if (conv .and. ieee_is_finite(h) .and. h > 0.0_wp) then
         ok = .true.
      else
         h = SM_NAN
         ok = .false.
      end if
   end subroutine wl_solve_h

   pure subroutine wl_carbonate_constants(t, s, depth, tis, tk, tkf, ptot, k0, k1, k2, kb, kw, ks, kf, &
                                          kspc, kspa, k1p, k2p, k3p, ksi, st, ft, bt, ok)
      !! Equilibrium constants and total sulfate, fluoride and boron of the OM3 option set at
      !! potential temperature `t` (degC), salinity `s` (psu, already guarded) and `depth` (m),
      !! all at in-situ T and P and on the TOTAL scale except `ks` (free): `k0` (mol/kg/atm, Weiss
      !! 1974 pressure term), `k1`, `k2`, `kb`, `kw`, `ks`, `kf`, `kspc`, `kspa`, `k1p`, `k2p`,
      !! `k3p`, `ksi`, and `st`, `ft`, `bt` (mol/kg). K1, K2 (Millero 2010), Kw, K1p-K3p, Ksi (Millero
      !! 1995) are seawater-scale fits, pressure-corrected and then converted with the in-situ
      !! `sws2total`, as mocsy does. Also returns in-situ `tis` (degC), `tk` (K), `tkf` (K, mocsy's
      !! fugacity temperature) and total pressure `ptot` (atm). `ok` is false for a depth the
      !! pressure formula cannot take (> ~1e5 m).
      !$omp declare target
      real(wp), intent(in) :: t, s, depth
      real(wp), intent(out) :: tis, tk, tkf, ptot, k0, k1, k2, kb, kw, ks, kf, kspc, kspa
      real(wp), intent(out) :: k1p, k2p, k3p, ksi, st, ft, bt
      logical, intent(out) :: ok
      real(wp) :: c1, d, sinlat, p, arg
      real(wp) :: tpot68, tis68, invtk, dlogtk, tk100, prb
      real(wp) :: s2, sqrts, s15, scl, is, is2, sqrtis
      real(wp) :: nk0
      real(wp) :: pk1o, ma1, mb1, mc1, pk1, pk2o, ma2, mb2, mc2, pk2
      real(wp) :: ks_0p, kf_0p, total2free, total2free_0p, free2sws, total2sws, sws2total
      real(wp) :: free2sws_0p, total2sws_0p

      ok = .false.
      tis = SM_NAN
      tk = SM_NAN
      tkf = SM_NAN
      ptot = SM_NAN
      k0 = SM_NAN
      k1 = SM_NAN
      k2 = SM_NAN
      kb = SM_NAN
      kw = SM_NAN
      ks = SM_NAN
      kf = SM_NAN
      kspc = SM_NAN
      kspa = SM_NAN
      k1p = SM_NAN
      k2p = SM_NAN
      k3p = SM_NAN
      ksi = SM_NAN
      st = SM_NAN
      ft = SM_NAN
      bt = SM_NAN
      ! Pressure from depth: Saunders (1981) / UNESCO (1983) (mocsy `p80`), dbar.
      sinlat = MQ_SIN_LAT       ! sin(30 deg), no `sin` call
      d = sinlat
      c1 = MQ_P80_A + d**2*MQ_P80_B
      arg = (1.0_wp - c1)**2 - MQ_P80_C*depth
      if (.not. (arg > 0.0_wp)) return
      p = ((1.0_wp - c1) - sqrt(arg))/MQ_P80_D
      prb = p/10.0_wp           ! bar

      ! Potential -> in-situ temperature (ITS-90 <-> IPTS-68 as Dickson et al. 2007, ch. 5).
      tpot68 = (t - WL_ITS90_OFFSET)/WL_ITS90_SLOPE
      tis68 = wl_sw_ptmp(s, tpot68, 0.0_wp, p)
      tis = WL_ITS90_SLOPE*tis68 + WL_ITS90_OFFSET

      tk = WL_T0_K + tis
      tkf = WL_T0_K + (MQ_ITS90_SLOPE*tis68 + WL_ITS90_OFFSET)
      invtk = 1.0_wp/tk
      dlogtk = rdb_sm_log(tk)
      tk100 = tk/100.0_wp
      s2 = s*s
      sqrts = sqrt(s)
      s15 = s*sqrts
      scl = s/1.80655_wp
      is = 19.924_wp*s/(1000.0_wp - 1.005_wp*s)        ! ionic strength (Dickson 2007 ch. 5)
      is2 = is*is
      sqrtis = sqrt(is)

      ! Total sulfate, fluoride (Dickson et al. 2007) and boron (Lee et al. 2010), mol/kg.
      st = 0.14_wp*scl/96.062_wp
      ft = 0.000067_wp*scl/18.9984_wp
      bt = 0.0002414_wp*scl/10.811_wp

      ! Total pressure for the in-situ gas option, atm.
      ptot = WL_PATM + prb/1.01325_wp

      ! K0, Weiss (1974) Eq. 12 with the salinity terms of Weiss 1974 Table I, in-situ T,
      ! and the Weiss (1974, Eq. 5) pressure correction with `WL_VBAR_CO2` and `WL_R_ATM`.
      nk0 = 9345.17_wp/tk - 60.2409_wp + 23.3585_wp*rdb_sm_log(tk100) &
            + s*(0.023517_wp - 0.00023656_wp*tk + 0.0047036e-4_wp*tk*tk)
      k0 = rdb_sm_exp(nk0)*rdb_sm_exp(((1.0_wp - ptot)*WL_VBAR_CO2)/(WL_R_ATM*tk))

      ! K1, K2: Millero (2010, Mar. Freshw. Res. 61, 139-142), SEAWATER-scale coefficients at 0
      ! dbar (mocsy `m10`); converted to total scale after the pressure correction (`sws2total`).
      pk1o = 6320.813_wp*invtk + 19.568224_wp*dlogtk - 126.34048_wp
      ma1 = 13.4038_wp*sqrts + 0.03206_wp*s - 5.242e-5_wp*s2
      mb1 = -530.659_wp*sqrts - 5.8210_wp*s
      mc1 = -2.0664_wp*sqrts
      pk1 = pk1o + ma1 + mb1*invtk + mc1*dlogtk
      k1 = rdb_sm_exp(-pk1*WL_LN10)
      pk2o = 5143.692_wp*invtk + 14.613358_wp*dlogtk - 90.18333_wp
      ma2 = 21.3728_wp*sqrts + 0.1218_wp*s - 3.688e-4_wp*s2
      mb2 = -788.289_wp*sqrts - 19.189_wp*s
      mc2 = -3.374_wp*sqrts
      pk2 = pk2o + ma2 + mb2*invtk + mc2*dlogtk
      k2 = rdb_sm_exp(-pk2*WL_LN10)

      ! Kb: Dickson (1990), total scale.
      kb = rdb_sm_exp((-8966.90_wp - 2890.53_wp*sqrts - 77.942_wp*s + 1.728_wp*s15 - 0.0996_wp*s2)*invtk &
                      + (148.0248_wp + 137.1942_wp*sqrts + 1.62142_wp*s) &
                      + (-24.4344_wp - 25.085_wp*sqrts - 0.2474_wp*s)*dlogtk + 0.053105_wp*sqrts*tk)

      ! Phosphoric acid K1p, K2p, K3p (Yao & Millero 1995), silicic acid Ksi (Yao & Millero
      ! 1995), water Kw (Millero 1995): SWS scale.
      k1p = rdb_sm_exp(-4576.752_wp*invtk + 115.540_wp - 18.453_wp*dlogtk &
                       + (-106.736_wp*invtk + 0.69171_wp)*sqrts + (-0.65643_wp*invtk - 0.01844_wp)*s)
      k2p = rdb_sm_exp(-8814.715_wp*invtk + 172.1033_wp - 27.927_wp*dlogtk &
                       + (-160.340_wp*invtk + 1.3566_wp)*sqrts + (0.37335_wp*invtk - 0.05778_wp)*s)
      k3p = rdb_sm_exp(-3070.75_wp*invtk - 18.126_wp &
                       + (17.27039_wp*invtk + 2.81197_wp)*sqrts + (-44.99486_wp*invtk - 0.09984_wp)*s)
      ksi = rdb_sm_exp(-8904.2_wp*invtk + 117.400_wp - 19.334_wp*dlogtk &
                       + (-458.79_wp*invtk + 3.5913_wp)*sqrtis + (188.74_wp*invtk - 1.5998_wp)*is &
                       + (-12.1652_wp*invtk + 0.07871_wp)*is2 + rdb_sm_log(1.0_wp - 0.001005_wp*s))
      kw = rdb_sm_exp(-13847.26_wp*invtk + 148.9802_wp - 23.6521_wp*dlogtk &
                      + (118.67_wp*invtk - 5.977_wp + 1.0495_wp*dlogtk)*sqrts - 0.01615_wp*s)

      ! Ks: Dickson (1990), free scale, 0 dbar.
      ks_0p = rdb_sm_exp(-4276.1_wp*invtk + 141.328_wp - 23.093_wp*dlogtk &
                         + (-13856.0_wp*invtk + 324.57_wp - 47.986_wp*dlogtk)*sqrtis &
                         + (35474.0_wp*invtk - MQ_KS_C771 + 114.723_wp*dlogtk)*is &
                         - 2698.0_wp*invtk*is*sqrtis + 1776.0_wp*invtk*is2 &
                         + rdb_sm_log(1.0_wp - 0.001005_wp*s))
      ! Kf: Dickson & Riley (1979) as in Dickson & Goyet (1994), total scale -> free scale.
      kf_0p = rdb_sm_exp(1590.2_wp*invtk - 12.641_wp + 1.525_wp*sqrtis &
                         + rdb_sm_log(1.0_wp - 0.001005_wp*s) + rdb_sm_log(1.0_wp + st/ks_0p))

      ! Solubility products of calcite and aragonite (Mucci 1983), mol^2/kg^2.
      kspc = rdb_sm_exp(WL_LN10*(-171.9065_wp - 0.077993_wp*tk + 2839.319_wp/tk &
                                 + 71.595_wp*dlogtk*WL_LOG10E &
                                 + (-0.77712_wp + 0.0028426_wp*tk + 178.34_wp/tk)*sqrts &
                                 - 0.07711_wp*s + 0.0041249_wp*s15))
      kspa = rdb_sm_exp(WL_LN10*(-171.945_wp - 0.077993_wp*tk + 2903.293_wp/tk &
                                 + 71.595_wp*dlogtk*WL_LOG10E &
                                 + (-0.068393_wp + 0.0017276_wp*tk + 88.135_wp/tk)*sqrts &
                                 - 0.10018_wp*s + 0.0059415_wp*s15))

      ! Pressure correction (Millero 1995) and scale conversions (Dickson et al. 2007 ch. 5).
      ks = ks_0p*rdb_sm_exp(wl_pressure_corr(5, tis, prb, tk))
      total2free = 1.0_wp/(1.0_wp + st/ks)
      total2free_0p = 1.0_wp/(1.0_wp + st/ks_0p)
      kf_0p = kf_0p*total2free_0p
      kf = kf_0p*rdb_sm_exp(wl_pressure_corr(6, tis, prb, tk))
      kf = kf/total2free
      free2sws = 1.0_wp + st/ks + ft/(kf*total2free)
      total2sws = total2free*free2sws
      sws2total = 1.0_wp/total2sws
      free2sws_0p = 1.0_wp + st/ks_0p + ft/kf_0p
      total2sws_0p = total2free_0p*free2sws_0p
      kb = kb*total2sws_0p

      k1 = k1*rdb_sm_exp(wl_pressure_corr(1, tis, prb, tk))
      k2 = k2*rdb_sm_exp(wl_pressure_corr(2, tis, prb, tk))
      kb = kb*rdb_sm_exp(wl_pressure_corr(3, tis, prb, tk))
      kw = kw*rdb_sm_exp(wl_pressure_corr(4, tis, prb, tk))
      kspc = kspc*rdb_sm_exp(wl_pressure_corr(7, tis, prb, tk))
      kspa = kspa*rdb_sm_exp(wl_pressure_corr(8, tis, prb, tk))
      k1p = k1p*rdb_sm_exp(wl_pressure_corr(9, tis, prb, tk))
      k2p = k2p*rdb_sm_exp(wl_pressure_corr(10, tis, prb, tk))
      k3p = k3p*rdb_sm_exp(wl_pressure_corr(11, tis, prb, tk))
      ksi = ksi*rdb_sm_exp(wl_pressure_corr(12, tis, prb, tk))

      k1 = k1*sws2total
      k2 = k2*sws2total
      k1p = k1p*sws2total
      k2p = k2p*sws2total
      k3p = k3p*sws2total
      kb = kb*sws2total
      ksi = ksi*sws2total
      kw = kw*sws2total
      ok = .true.
   end subroutine wl_carbonate_constants

   pure subroutine wl_carbonate_cell(t_in, s_in, dic_in, alk_in, phos_in, sil_in, depth_in, &
                                     htotal, co2star, hco3, co3, omega_c, omega_a, alpha, &
                                     pco2, niter, ok)
      !! Carbonate system of one water parcel (see the module header for the option set).
      !! Inputs: potential temperature `t_in` (degC), salinity `s_in` (psu), DIC `dic_in`,
      !! total alkalinity `alk_in`, phosphate `phos_in` and silicate `sil_in` (all mol/kg) and
      !! `depth_in` (m, positive down). Outputs: `htotal` [H+] on the total scale (mol/kg; pH
      !! = -log10 htotal), `co2star` CO2* + H2CO3, `hco3`, `co3` (mol/kg), `omega_c`,
      !! `omega_a` calcite / aragonite saturation, `pco2` (uatm, in-situ pressure) and `alpha`
      !! = `co2star/(pco2 1e-6)`. `niter` is the pH iteration count; `ok` is `.false.` and
      !! every output NaN when an input is non-finite, the solver does not converge in
      !! `WL_MAX_ITER` iterations or an output is non-finite.
      !$omp declare target
      real(wp), intent(in) :: t_in, s_in, dic_in, alk_in, phos_in, sil_in, depth_in
      real(wp), intent(out) :: htotal, co2star, hco3, co3, omega_c, omega_a, alpha, pco2
      integer, intent(out) :: niter
      logical, intent(out) :: ok
      real(wp) :: t, s, tc, ta, pt, sit, depth, tis, tk, tkf
      real(wp) :: st, ft, bt, ptot, k0, k1, k2, kb, kw, ks, kf, kspc, kspa, k1p, k2p, k3p, ksi
      real(wp) :: h, hso4, hf, hsi, hpo4, ab, aw, ac, cu, cb, cc, ca
      real(wp) :: fco2, bvir, del, xco2, xc2, fugcoeff, tk0
      logical :: sok

      htotal = SM_NAN
      co2star = SM_NAN
      hco3 = SM_NAN
      co3 = SM_NAN
      omega_c = SM_NAN
      omega_a = SM_NAN
      alpha = SM_NAN
      pco2 = SM_NAN
      niter = 0
      ok = .false.

      ! A NaN must not reach max/min (under -fast they return the bound).
      if (.not. (ieee_is_finite(t_in) .and. ieee_is_finite(s_in) .and. ieee_is_finite(dic_in) &
                 .and. ieee_is_finite(alk_in) .and. ieee_is_finite(phos_in) &
                 .and. ieee_is_finite(sil_in) .and. ieee_is_finite(depth_in))) return

      ! Guards of the OM3 wrapper (FMS_ocmip2_co2calc), in its order.
      s = max(s_in, WL_S_PER_ALK*alk_in)
      t = max(t_in, WL_T_MIN)
      s = max(s, WL_EPSLN)
      ta = max(alk_in, WL_EPSLN)
      tc = max(dic_in, WL_EPSLN)
      sit = max(sil_in, WL_EPSLN)
      pt = max(phos_in, WL_EPSLN)
      ta = min(ta, WL_C_MAX)
      tc = min(tc, WL_C_MAX)
      sit = min(sit, WL_C_MAX)
      pt = min(pt, WL_C_MAX)
      s = min(s, WL_S_MAX)
      depth = max(depth_in, 0.0_wp)
      if (.not. (ieee_is_finite(s) .and. ieee_is_finite(ta))) return

      call wl_carbonate_constants(t, s, depth, tis, tk, tkf, ptot, k0, k1, k2, kb, kw, ks, kf, kspc, &
                                  kspa, k1p, k2p, k3p, ksi, st, ft, bt, sok)
      if (.not. sok) return

      call wl_solve_h(ta, tc, bt, pt, sit, st, ft, k1, k2, kb, kw, ks, kf, k1p, k2p, k3p, ksi, &
                      h, niter, sok)
      if (.not. sok) return

      ! Speciation (mocsy `varsolver`): carbonate alkalinity from the solved [H+].
      hso4 = st/(1.0_wp + ks/(h/(1.0_wp + st/ks)))
      hf = 1.0_wp/(1.0_wp + kf/h)
      hsi = 1.0_wp/(1.0_wp + h/ksi)
      hpo4 = (k1p*k2p*(h + 2.0_wp*k3p) - h**3)/(h**3 + k1p*h**2 + k1p*k2p*h + k1p*k2p*k3p)
      ab = bt/(1.0_wp + h/kb)
      aw = kw/h - h/(1.0_wp + st/ks)
      ac = ta + hso4 - sit*hsi - ab - aw + ft*hf - pt*hpo4
      cu = (2.0_wp*tc - ac)/(2.0_wp + k1/h)
      cb = k1*cu/h
      cc = k2*cb/h

      ! fCO2 -> pCO2: fugacity coefficient of Weiss (1974) Eq. 6 (virial coefficients B and
      ! delta), at total pressure and in-situ temperature (`Pinsitu` option).
      fco2 = cu*1.0e6_wp/k0
      tk0 = tkf
      bvir = -1636.75_wp + 12.0408_wp*tk0 - 0.0327957_wp*(tk0*tk0) + 0.0000316528_wp*(tk0*tk0*tk0)
      del = 57.7_wp - 0.118_wp*tk0
      xco2 = fco2*1.0e-6_wp
      xco2 = xco2*rdb_sm_exp(((1.0_wp - ptot)*WL_VBAR_CO2)/(WL_R_ATM*tk0))
      xc2 = (1.0_wp - xco2)**2
      fugcoeff = rdb_sm_exp(ptot*(bvir + 2.0_wp*xc2*del)/(WL_R_ATM*tk0))
      pco2 = fco2/fugcoeff

      ! Saturation states: [Ca2+] = 0.02128/40.078 S/1.80655 (Riley & Tongudai 1967), mol/kg.
      ca = (0.02128_wp/40.078_wp)*s/1.80655_wp
      omega_a = (ca*cc)/kspa
      omega_c = (ca*cc)/kspc

      htotal = h
      co2star = cu
      hco3 = cb
      co3 = cc
      alpha = cu/(pco2*1.0e-6_wp)

      if (ieee_is_finite(htotal) .and. ieee_is_finite(co2star) .and. ieee_is_finite(hco3) &
          .and. ieee_is_finite(co3) .and. ieee_is_finite(omega_c) .and. ieee_is_finite(omega_a) &
          .and. ieee_is_finite(pco2) .and. ieee_is_finite(alpha)) then
         ok = .true.
      else
         htotal = SM_NAN
         co2star = SM_NAN
         hco3 = SM_NAN
         co3 = SM_NAN
         omega_c = SM_NAN
         omega_a = SM_NAN
         alpha = SM_NAN
         pco2 = SM_NAN
      end if
   end subroutine wl_carbonate_cell

   subroutine wl_carbonate_field_impl(nx, ny, nz, ia, ib, ja, jb, h_layer, temp, salt, dic, alk, &
                                      phos, sil, depth, htotal, co2star, hco3, co3, omega_c, &
                                      omega_a, alpha, pco2, status)
      !! Carbonate solve for every live cell of `(ia:ib, ja:jb, 1:nz)`. A cell is live when
      !! `h_layer > H_VANISHED`; every other cell keeps its eight output values untouched. `status`
      !! is written everywhere in the window: 0 solved, 1 failed (the outputs of a failed cell
      !! are NaN), -1 skipped. Flat explicit-shape arrays only, device-resident by the caller.
      integer, intent(in) :: nx, ny, nz, ia, ib, ja, jb
      real(wp), intent(in) :: h_layer(nx, ny, nz)
         !! Layer thickness (m): the live-cell mask.
      real(wp), intent(in) :: temp(nx, ny, nz), salt(nx, ny, nz)
         !! Potential temperature (degC) and salinity (psu).
      real(wp), intent(in) :: dic(nx, ny, nz), alk(nx, ny, nz), phos(nx, ny, nz)
         !! DIC, total alkalinity, phosphate (mol/kg).
      real(wp), intent(in) :: sil
         !! Silicate (mol/kg), a constant in OM3.
      real(wp), intent(in) :: depth(nx, ny, nz)
         !! Depth (m, positive down) the pressure is derived from.
      real(wp), intent(inout) :: htotal(nx, ny, nz), co2star(nx, ny, nz), hco3(nx, ny, nz)
      real(wp), intent(inout) :: co3(nx, ny, nz), omega_c(nx, ny, nz), omega_a(nx, ny, nz)
      real(wp), intent(inout) :: alpha(nx, ny, nz), pco2(nx, ny, nz)
      integer(int32), intent(inout) :: status(nx, ny, nz)
      integer :: i, j, k, nit
      real(wp) :: r_h, r_co2, r_hco3, r_co3, r_oc, r_oa, r_al, r_pco2
      logical :: good

      do concurrent(k=1:nz, j=ja:jb, i=ia:ib) local(r_h, r_co2, r_hco3, r_co3, r_oc, r_oa, &
                                                    r_al, r_pco2, nit, good)
         if (rdb_vl_is_live(h_layer(i, j, k))) then
            call wl_carbonate_cell(temp(i, j, k), salt(i, j, k), dic(i, j, k), alk(i, j, k), &
                                   phos(i, j, k), sil, depth(i, j, k), r_h, r_co2, r_hco3, &
                                   r_co3, r_oc, r_oa, r_al, r_pco2, nit, good)
            htotal(i, j, k) = r_h
            co2star(i, j, k) = r_co2
            hco3(i, j, k) = r_hco3
            co3(i, j, k) = r_co3
            omega_c(i, j, k) = r_oc
            omega_a(i, j, k) = r_oa
            alpha(i, j, k) = r_al
            pco2(i, j, k) = r_pco2
            if (good) then
               status(i, j, k) = 0_int32
            else
               status(i, j, k) = 1_int32
            end if
         else
            status(i, j, k) = -1_int32
         end if
      end do
   end subroutine wl_carbonate_field_impl

   subroutine wl_carbonate_count_failed(nx, ny, nz, ia, ib, ja, jb, status, nfail)
      !! Number of cells of the window whose `status` is 1 (failed solve). Kept to one
      !! accumulator (docs/codebase/GOTCHAS.md, "Keep `!$acc parallel loop reduction` kernels
      !! small": wide reduction kernels silently corrupt on the OpenACC build).
      integer, intent(in) :: nx, ny, nz, ia, ib, ja, jb
      integer(int32), intent(in) :: status(nx, ny, nz)
      integer, intent(out) :: nfail
      integer :: i, j, k

      nfail = 0
      !$omp target teams distribute parallel do collapse(3) reduction(+:nfail)
      do k = 1, nz
         do j = ja, jb
            do i = ia, ib
               if (status(i, j, k) == 1_int32) nfail = nfail + 1
            end do
         end do
      end do
   end subroutine wl_carbonate_count_failed

   subroutine wl_carbonate_eco_impl(nx, ny, nz, h_layer, temp, salt, no3, dic, alk, sil, zw, convert, &
                                    htotal, co2star, co3, omega_c, omega_a)
      !! The carbonate field of the WOMBAT-lite source step: for every live cell of
      !! `(1:nx, 1:ny, 1:nz)` solve at the lower-interface depth `zw` with phosphate `no3/16` (floored
      !! at 0) and the constant silicate `sil`, and write `htotal`, `co2star`, `co3`, `omega_c`,
      !! `omega_a` (the five fields the ecosystem reads; HCO3 follows from DIC, CO3 and CO2*). Dead
      !! cells keep their values. A failed solve writes NaN (counted by
      !! `wl_carbonate_count_nonfinite`). With `convert` the model's T/S are TEOS-10 CT/SA
      !! (`[ocean.eos] ts_convention = "cons_abs"`) and are turned into potential temperature and
      !! practical salinity per cell first; otherwise they go in as they are (OM3 parity: the
      !! reference treats the model's T/S as potential/practical whatever they are).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz), temp(nx, ny, nz), salt(nx, ny, nz)
      real(wp), intent(in) :: no3(nx, ny, nz), dic(nx, ny, nz), alk(nx, ny, nz), zw(nx, ny, nz)
      real(wp), intent(in) :: sil
      logical, intent(in) :: convert
      real(wp), intent(inout) :: htotal(nx, ny, nz), co2star(nx, ny, nz), co3(nx, ny, nz)
      real(wp), intent(inout) :: omega_c(nx, ny, nz), omega_a(nx, ny, nz)
      integer :: i, j, k, nit
      real(wp) :: r_h, r_co2, r_hco3, r_co3, r_oc, r_oa, r_al, r_pco2, tt, ss, phos
      logical :: good

      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(r_h, r_co2, r_hco3, r_co3, r_oc, r_oa, r_al, r_pco2, &
                                                  tt, ss, phos, nit, good)
         if (rdb_vl_is_live(h_layer(i, j, k))) then
            tt = temp(i, j, k)
            ss = salt(i, j, k)
            if (convert) then
               tt = pt_from_ct(ss, tt)
               ss = sp_from_sr(ss)
            end if
            phos = no3(i, j, k)/16.0_wp
            ! Floor at 0, but a non-finite value must stay non-finite: an `if`/`else` clamp would turn
            ! a NaN into 0 under `-fast`. The solve then fails and the caller stops.
            if (.not. ieee_is_finite(phos)) then
               phos = SM_NAN
            else if (phos < 0.0_wp) then
               phos = 0.0_wp
            end if
            call wl_carbonate_cell(tt, ss, dic(i, j, k), alk(i, j, k), phos, sil, zw(i, j, k), r_h, r_co2, &
                                   r_hco3, r_co3, r_oc, r_oa, r_al, r_pco2, nit, good)
            htotal(i, j, k) = r_h
            co2star(i, j, k) = r_co2
            co3(i, j, k) = r_co3
            omega_c(i, j, k) = r_oc
            omega_a(i, j, k) = r_oa
         end if
      end do
   end subroutine wl_carbonate_eco_impl

   subroutine wl_carbonate_count_nonfinite(nx, ny, nz, is, ie, js, je, h_layer, htotal, nfail)
      !! Number of live cells of the OWNED range `is:ie, js:je` whose `htotal` is not finite (a
      !! failed `wl_carbonate_eco_impl` solve). Ghost cells are not counted: a neighbour's cell is
      !! that rank's to report, and the caller reduces over ranks. One accumulator, as
      !! `wl_carbonate_count_failed`.
      integer, intent(in) :: nx, ny, nz, is, ie, js, je
      real(wp), intent(in) :: h_layer(nx, ny, nz), htotal(nx, ny, nz)
      integer, intent(out) :: nfail
      integer :: i, j, k

      nfail = 0
      !$omp target teams distribute parallel do collapse(3) reduction(+:nfail)
      do k = 1, nz
         do j = js, je
            do i = is, ie
               if (rdb_vl_is_live(h_layer(i, j, k))) then
                  if (.not. ieee_is_finite(htotal(i, j, k))) nfail = nfail + 1
               end if
            end do
         end do
      end do
   end subroutine wl_carbonate_count_nonfinite

#include "rdb_vanished_layer.inc"

end module rdb_wombatlite_carbonate
