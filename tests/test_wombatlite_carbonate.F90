!! Tests of the WOMBATlite carbonate-chemistry solver (`rdb_wombatlite_carbonate`), a port of
!! mocsy (Orr & Epitalon 2015).
!!
!! Where the expected numbers come from:
!!   * `tests/data/wombatlite_carbonate_reference.txt`: values produced by the UNMODIFIED
!!     reference OM3 runs (GFDL generic tracers `FMS_ocmip2_co2calc` -> mocsy `vars`, options
!!     m10 / l10 / dg / Pinsitu / Tpot); see that file's header. Compared at `WL_ORACLE_RTOL`.
!!   * Lee et al. (2010): total boron 432.6 umol/kg at S = 35. Dickson et al. (2007), Guide
!!     Chap. 5: total sulfate 0.02824 and fluoride 6.83e-5 mol/kg at S = 35.
!!   * Check values of the constants at S = 35, 25 degC (Guide ch. 5, Weiss 1974, Dickson 1990,
!!     Millero 1995, Mucci 1983) and Millero's (2010) total-scale K1/K2 fit: `test_check_values`.
!!   * mocsy documentation Table 2 (Orr & Epitalon 2015), surface row: pH 8.0546, pCO2 382.8
!!     uatm, CO3 104.2 umol/kg, omega_c 2.49 at T = 2, S = 35, alk = 2295, DIC = 2154 umol/kg.
!!     The table uses K1/K2 of Lueker et al. (2000), the solver here Millero (2010), so it is a
!!     plausibility band (`WL_TABLE_PH_BAND`, `WL_TABLE_PCO2_RBAND`), not an equality.
!!   * The rest are identities (speciation sums to DIC, the alkalinity equation is satisfied at
!!     the solved [H+]) and monotonicity of the physics.
module test_wombatlite_carbonate
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite, ieee_is_nan
   use, intrinsic :: iso_fortran_env, only: int32
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_logger, only: global_logger
   use rdb_constants, only: wp, H_VANISHED
   use rdb_wombatlite_carbonate, only: wl_carbonate_cell, wl_carbonate_constants, wl_alk_residual, &
                                       wl_carbonate_field_impl, wl_carbonate_count_failed, WL_MAX_ITER
   implicit none
   private

   public :: collect_wombatlite_carbonate_tests

   real(wp), parameter :: SIL_OM3 = 35.0e-3_wp/1035.0_wp
      !! Constant silicate OM3 passes (`sio2_surf`), mol/kg.
   real(wp), parameter :: WL_ORACLE_RTOL(7) = [1.0e-11_wp, 1.5e-9_wp, 1.5e-9_wp, 1.5e-9_wp, 1.5e-9_wp, 1.0e-12_wp, 1.5e-9_wp]
      !! Relative tolerance per output (htotal, co3, omega_c, omega_a, pco2, alpha, co2star) against
      !! the reference dataset. Measured on the nvfortran and gfortran 15 CPU builds:
      !! 4.7e-13, 1.5e-10, 1.5e-10, 1.5e-10, 1.5e-10, 1.0e-14, 1.5e-10; each set ~10x above that
      !! (alpha ~100x) for the FMA-contracting GPU host code. The 1.5e-10 outputs scale with the
      !! condition of the worst reference cell (floored alkalinity/DIC), where the tiny [H+]
      !! difference of the reference's own loose convergence is amplified ~300-fold.
   real(wp), parameter :: WL_TABLE_PH_BAND = 0.02_wp
   real(wp), parameter :: WL_TABLE_PCO2_RBAND = 0.04_wp
   real(wp), parameter :: WL_SPECIATION_RTOL = 1.0e-5_wp
      !! Speciation sums to DIC only to the mismatch between mocsy's sulfate term in the alkalinity
      !! equation and the one in its speciation (measured 3e-7 here; the reference has the same).
   real(wp), parameter :: WL_ALK_RESID_RTOL = 1.0e-9_wp
      !! Alkalinity-equation residual allowed at the solved [H+], relative to the alkalinity.
   real(wp), parameter :: M95_SWS_MINUS_TOTAL = 0.015_wp
      !! Constant-term difference of the Millero (1995) seawater-scale and the Guide's total-scale
      !! forms of Kw, K1p, K2p, K3p and Ksi (ln units).
   real(wp), parameter :: WL_M10_PK_TOL = 0.002_wp
      !! Agreement of the converted seawater-scale and the total-scale Millero (2010) pK fits: above
      !! their measured 0.0011 disagreement, below the 0.0097 a scale error would cause.
   real(wp), parameter :: SENTINEL = -777.0_wp
   character(len=*), parameter :: DATA_FILE = "wombatlite_carbonate_reference.txt"

contains

   subroutine collect_wombatlite_carbonate_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("carbonate_total_salts_lee_dickson", test_totals), &
                  new_unittest("carbonate_constants_check_values", test_check_values), &
                  new_unittest("carbonate_surface_vs_mocsy_table2", test_table2), &
                  new_unittest("carbonate_reference_dataset", test_reference_dataset), &
                  new_unittest("carbonate_speciation_sums_to_dic", test_speciation_sum), &
                  new_unittest("carbonate_alkalinity_roundtrip", test_alk_roundtrip), &
                  new_unittest("carbonate_monotonicity", test_monotone), &
                  new_unittest("carbonate_robustness_sweep", test_sweep), &
                  new_unittest("carbonate_nan_in_nan_out_counter", test_nan), &
                  new_unittest("carbonate_field_equals_scalar_masked_untouched", test_field) &
                  ]
   end subroutine collect_wombatlite_carbonate_tests

   subroutine solve(t, s, dic, alk, no3, z, h, co2, hco3, co3, oc, oa, alpha, pco2, nit, ok)
      !! The OM3 call: phosphate = no3/16 (floored at 0), constant silicate.
      real(wp), intent(in) :: t, s, dic, alk, no3, z
      real(wp), intent(out) :: h, co2, hco3, co3, oc, oa, alpha, pco2
      integer, intent(out) :: nit
      logical, intent(out) :: ok
      call wl_carbonate_cell(t, s, dic, alk, max(0.0_wp, no3/16.0_wp), SIL_OM3, z, h, co2, hco3, &
                             co3, oc, oa, alpha, pco2, nit, ok)
   end subroutine solve

   subroutine test_totals(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: tis, tk, tkf, ptot, k0, k1, k2, kb, kw, ks, kf, kspc, kspa, k1p, k2p, k3p, ksi, st, ft, bt
      logical :: ok
      call wl_carbonate_constants(10.0_wp, 35.0_wp, 0.0_wp, tis, tk, tkf, ptot, k0, k1, k2, kb, kw, ks, kf, &
                                  kspc, kspa, k1p, k2p, k3p, ksi, st, ft, bt, ok)
      call check(error, ok, "constants evaluated")
      if (allocated(error)) return
      call check(error, abs(bt/4.326e-4_wp - 1.0_wp) < 1.0e-3_wp, "total boron 432.6 umol/kg at S=35 (Lee 2010)")
      if (allocated(error)) return
      call check(error, abs(st/0.02824_wp - 1.0_wp) < 1.0e-3_wp, "total sulfate 28.24 mmol/kg at S=35 (Dickson 2007)")
      if (allocated(error)) return
      call check(error, abs(ft/6.83e-5_wp - 1.0_wp) < 1.0e-2_wp, "total fluoride 68.3 umol/kg at S=35 (Dickson 2007)")
      if (allocated(error)) return
      call check(error, abs(tis - 10.0_wp) < 1.0e-3_wp, "surface in-situ T equals potential T")
      if (allocated(error)) return
      call check(error, abs(ptot - 1.0_wp) < 1.0e-12_wp, "total pressure at the surface is 1 atm")
   end subroutine test_totals

   subroutine test_check_values(error)
      !! Each constant at S = 35, t = 25 degC, 0 dbar against its published check value, to half a
      !! unit in the value's last printed digit. Kw, K1p-K3p, Ksi: the Guide's values are for its
      !! total-scale forms, whose constant term is 0.015 below the Millero (1995) seawater-scale forms
      !! the module evaluates (148.9652 vs 148.9802, 115.525 vs 115.540, ...); the module instead
      !! converts with the in-situ `sws2total` (Dickson & Riley KF), as mocsy does, so each is
      !! asserted at the offset `0.015 + ln(sws2total)` (-0.0073 here), kept for OM3 parity.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: tis, tk, tkf, ptot, k0, k1, k2, kb, kw, ks, kf, kspc, kspa, k1p, k2p, k3p, ksi, st, ft, bt
      real(wp) :: off, pk1_tot, pk2_tot
      logical :: ok
      character(len=200) :: msg
      call wl_carbonate_constants(25.0_wp, 35.0_wp, 0.0_wp, tis, tk, tkf, ptot, k0, k1, k2, kb, kw, ks, kf, &
                                  kspc, kspa, k1p, k2p, k3p, ksi, st, ft, bt, ok)
      call check(error, ok, "constants evaluated")
      if (allocated(error)) return
      off = M95_SWS_MINUS_TOTAL + log((1.0_wp + st/ks)/(1.0_wp + st/ks + ft*(1.0_wp + st/ks)/kf))
      write (msg, '(a,f9.6)') "check values: SWS-fit offset 0.015 + ln(sws2total) = ", off
      call global_logger%info(trim(msg))
      ! Weiss (1974), Dickson (1990) KB (total) and KS (free; MQ_KS_C771 moves it by -1.6e-5 only).
      call check(error, abs(log(k0) - (-3.5617_wp)) <= 0.5e-4_wp, "ln K0 = -3.5617 (Weiss 1974)")
      if (allocated(error)) return
      call check(error, abs(log(kb) - (-19.7964_wp)) <= 0.5e-4_wp, "ln KB = -19.7964 (Dickson 1990)")
      if (allocated(error)) return
      call check(error, abs(log(ks) - (-2.30_wp)) <= 0.5e-2_wp, "ln KS = -2.30 (Dickson 1990, free scale)")
      if (allocated(error)) return
      call check(error, abs(log(kw) - (-30.434_wp + off)) <= 0.5e-3_wp, "ln Kw = -30.434 + offset (Millero 1995)")
      if (allocated(error)) return
      call check(error, abs(log(k1p) - (-3.71_wp + off)) <= 0.5e-2_wp, "ln K1P = -3.71 + offset (Millero 1995)")
      if (allocated(error)) return
      call check(error, abs(log(k2p) - (-13.727_wp + off)) <= 0.5e-3_wp, "ln K2P = -13.727 + offset (Millero 1995)")
      if (allocated(error)) return
      call check(error, abs(log(k3p) - (-20.24_wp + off)) <= 0.5e-2_wp, "ln K3P = -20.24 + offset (Millero 1995)")
      if (allocated(error)) return
      call check(error, abs(log(ksi) - (-21.61_wp + off)) <= 0.5e-2_wp, "ln KSi = -21.61 + offset (Millero 1995)")
      if (allocated(error)) return
      ! Mucci (1983) as tabulated by Zeebe & Wolf-Gladrow (2001, App. A): 4.27e-7 and 6.48e-7.
      call check(error, abs(kspc - 4.27e-7_wp) <= 0.005e-7_wp, "Ksp calcite = 4.27e-7 (Mucci 1983)")
      if (allocated(error)) return
      call check(error, abs(kspa - 6.48e-7_wp) <= 0.005e-7_wp, "Ksp aragonite = 6.48e-7 (Mucci 1983)")
      if (allocated(error)) return
      ! K1, K2: the module's seawater-scale Millero (2010) set, converted, against Millero's own
      ! total-scale fit (no single-point check value printed). The fits agree to 0.0005 / 0.0011
      ! here; a missing or doubled SWS -> total conversion would shift pK by log10(sws2total) =
      ! 0.0097, so WL_M10_PK_TOL pins the scale.
      pk1_tot = millero2010_total_pk(1, tk, 35.0_wp)
      pk2_tot = millero2010_total_pk(2, tk, 35.0_wp)
      write (msg, '(a,2f9.5,a,2f9.5)') "check values: pK1, pK2 ", -log10(k1), -log10(k2), &
         "; Millero 2010 total-scale fit ", pk1_tot, pk2_tot
      call global_logger%info(trim(msg))
      call check(error, abs(-log10(k1) - pk1_tot) <= WL_M10_PK_TOL, "pK1 matches the Millero (2010) total-scale fit")
      if (allocated(error)) return
      call check(error, abs(-log10(k2) - pk2_tot) <= WL_M10_PK_TOL, "pK2 matches the Millero (2010) total-scale fit")
   end subroutine test_check_values

   pure function millero2010_total_pk(n, tk, s) result(pk)
      !! pK1 (`n` = 1) or pK2 (`n` = 2) of Millero (2010, Mar. Freshw. Res. 61, 139-142) with the
      !! TOTAL-scale coefficients, at `tk` (K) and salinity `s`.
      integer, intent(in) :: n
      real(wp), intent(in) :: tk, s
      real(wp) :: pk
      real(wp) :: sq, lt
      sq = sqrt(s)
      lt = log(tk)
      if (n == 1) then
         pk = -126.34048_wp + 6320.813_wp/tk + 19.568224_wp*lt &
              + (13.4051_wp*sq + 0.03185_wp*s - 5.218e-5_wp*s*s) &
              + (-531.095_wp*sq - 5.7031_wp*s)/tk + (-2.0663_wp*sq)*lt
      else
         pk = -90.18333_wp + 5143.692_wp/tk + 14.613358_wp*lt &
              + (21.5724_wp*sq + 0.1212_wp*s - 3.714e-4_wp*s*s) &
              + (-798.292_wp*sq - 18.951_wp*s)/tk + (-3.403_wp*sq)*lt
      end if
   end function millero2010_total_pk

   subroutine test_table2(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h, co2, hco3, co3, oc, oa, alpha, pco2, ph
      integer :: nit
      logical :: ok
      call wl_carbonate_cell(2.0_wp, 35.0_wp, 2154.0e-6_wp, 2295.0e-6_wp, 0.0_wp, 0.0_wp, 0.0_wp, h, co2, &
                             hco3, co3, oc, oa, alpha, pco2, nit, ok)
      call check(error, ok, "converged")
      if (allocated(error)) return
      ph = -log10(h)
      call check(error, abs(ph - 8.0546_wp) < WL_TABLE_PH_BAND, "pH within the K1/K2 band of mocsy Table 2")
      if (allocated(error)) return
      call check(error, abs(pco2/382.8_wp - 1.0_wp) < WL_TABLE_PCO2_RBAND, "pCO2 near mocsy Table 2")
      if (allocated(error)) return
      call check(error, abs(co3/104.2e-6_wp - 1.0_wp) < 0.04_wp, "CO3 near mocsy Table 2")
      if (allocated(error)) return
      call check(error, abs(oc - 2.49_wp) < 0.15_wp, "omega calcite near mocsy Table 2")
      if (allocated(error)) return
      call check(error, abs(alpha*pco2*1.0e-6_wp/co2 - 1.0_wp) < 1.0e-14_wp, "alpha = CO2*/(pCO2 1e-6)")
   end subroutine test_table2

   subroutine test_reference_dataset(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=512) :: root, path, line, msg
      integer :: n, nrow, u, ios, i, nit, nfail_row, k
      real(wp) :: row(13), got(7), worst(7), r, hco3
      logical :: ok
      character(len=7), parameter :: NAMES(7) = ["htotal ", "co3    ", "omega_c", "omega_a", "pco2   ", "alpha  ", "co2star"]

      call get_environment_variable("RDB_SOURCE_DIR", root, length=n)
      if (n > 0) then
         path = trim(root)//"/tests/data/"//DATA_FILE
      else
         path = "tests/data/"//DATA_FILE
      end if
      open (newunit=u, file=trim(path), status="old", action="read", iostat=ios)
      call check(error, ios, 0, "open "//trim(path))
      if (allocated(error)) return
      nrow = 0
      nfail_row = 0
      worst = 0.0_wp
      do
         read (u, '(a)', iostat=ios) line
         if (ios /= 0) exit
         if (len_trim(line) == 0 .or. line(1:1) == "#") cycle
         read (line, *, iostat=ios) row
         if (ios /= 0) then
            nfail_row = nfail_row + 1
            cycle
         end if
         nrow = nrow + 1
         call solve(row(1), row(2), row(3), row(4), row(5), row(6), got(1), got(7), hco3, got(2), got(3), got(4), got(6), &
                    got(5), nit, ok)
         if (.not. ok) then
            nfail_row = nfail_row + 1
            cycle
         end if
         ! row(7:13) = htotal co3 omega_c omega_a pco2 alpha co2star
         do i = 1, 7
            r = abs(got(i)/row(6 + i) - 1.0_wp)
            worst(i) = max(worst(i), r)
         end do
      end do
      close (u)
      call check(error, nrow >= 100, "reference dataset has rows")
      if (allocated(error)) return
      call check(error, nfail_row, 0, "every reference row parses and solves")
      if (allocated(error)) return
      do k = 1, 7
         write (msg, '(a,i0,a,a,a,es10.3)') "reference dataset (", nrow, " cells) ", NAMES(k), ": max rel diff ", worst(k)
         call global_logger%info(trim(msg))
         call check(error, worst(k) < WL_ORACLE_RTOL(k), "reference "//trim(NAMES(k))//" within WL_ORACLE_RTOL")
         if (allocated(error)) return
      end do
   end subroutine test_reference_dataset

   subroutine test_speciation_sum(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h, co2, hco3, co3, oc, oa, alpha, pco2
      integer :: nit, i
      logical :: ok
      real(wp), parameter :: TS(4, 5) = reshape([ &
                                                28.0_wp, 34.0_wp, 1.95e-3_wp, 2.30e-3_wp, &
                                                -1.8_wp, 34.7_wp, 2.30e-3_wp, 2.40e-3_wp, &
                                                10.0_wp, 5.0_wp, 4.0e-4_wp, 5.0e-4_wp, &
                                                2.0_wp, 34.7_wp, 2.35e-3_wp, 2.40e-3_wp, &
                                                20.0_wp, 36.0_wp, 1.0e-3_wp, 3.0e-3_wp], [4, 5])
      do i = 1, 5
         call solve(TS(1, i), TS(2, i), TS(3, i), TS(4, i), 5.0e-6_wp, 1500.0_wp, h, co2, hco3, co3, oc, oa, alpha, &
                    pco2, nit, ok)
         call check(error, ok, "converged")
         if (allocated(error)) return
         call check(error, abs((co2 + hco3 + co3)/TS(3, i) - 1.0_wp) < WL_SPECIATION_RTOL, "CO2* + HCO3 + CO3 = DIC")
         if (allocated(error)) return
      end do
   end subroutine test_speciation_sum

   subroutine test_alk_roundtrip(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h, co2, hco3, co3, oc, oa, alpha, pco2, f, dfdh
      real(wp) :: tis, tk, tkf, ptot, k0, k1, k2, kb, kw, ks, kf, kspc, kspa, k1p, k2p, k3p, ksi, st, ft, bt
      real(wp) :: t, s, dic, alk, no3, z, pt
      integer :: nit, i
      logical :: ok
      real(wp), parameter :: CASE(6, 4) = reshape([ &
                                                  18.0_wp, 35.0_wp, 2.05e-3_wp, 2.32e-3_wp, 1.0e-5_wp, 0.0_wp, &
                                                  2.0_wp, 34.7_wp, 2.30e-3_wp, 2.38e-3_wp, 3.0e-5_wp, 3000.0_wp, &
                                                  28.0_wp, 30.0_wp, 1.80e-3_wp, 2.10e-3_wp, 0.0_wp, 50.0_wp, &
                                                  8.0_wp, 15.0_wp, 1.50e-3_wp, 1.70e-3_wp, 2.0e-5_wp, 6000.0_wp], [6, 4])
      do i = 1, 4
         t = CASE(1, i); s = CASE(2, i); dic = CASE(3, i); alk = CASE(4, i); no3 = CASE(5, i); z = CASE(6, i)
         call solve(t, s, dic, alk, no3, z, h, co2, hco3, co3, oc, oa, alpha, pco2, nit, ok)
         call check(error, ok, "converged")
         if (allocated(error)) return
         call wl_carbonate_constants(t, s, z, tis, tk, tkf, ptot, k0, k1, k2, kb, kw, ks, kf, kspc, kspa, k1p, k2p, k3p, ksi, &
                                     st, ft, bt, ok)
         pt = max(0.0_wp, no3/16.0_wp)
         pt = max(pt, 1.0e-10_wp)
         call wl_alk_residual(alk, h, dic, bt, pt, SIL_OM3, st, ft, k1, k2, kb, kw, ks, kf, k1p, k2p, k3p, ksi, f, dfdh)
         call check(error, abs(f)/alk < WL_ALK_RESID_RTOL, "alkalinity recomputed from the solved [H+] matches the input")
         if (allocated(error)) return
      end do
   end subroutine test_alk_roundtrip

   subroutine test_monotone(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h, co2, hco3, co3, oc, oa, alpha, pco2, pco2_prev, h_prev, oc_prev, dic, alk
      integer :: nit, i, ip
      logical :: ok
      pco2_prev = -1.0_wp
      do i = 0, 40
         dic = 1.8e-3_wp + 0.015e-3_wp*real(i, wp)
         call solve(15.0_wp, 35.0_wp, dic, 2.3e-3_wp, 5.0e-6_wp, 100.0_wp, h, co2, hco3, co3, oc, oa, alpha, pco2, nit, ok)
         call check(error, ok, "converged")
         if (allocated(error)) return
         call check(error, pco2 > pco2_prev, "pCO2 increases with DIC at fixed alkalinity")
         if (allocated(error)) return
         pco2_prev = pco2
      end do
      h_prev = huge(1.0_wp)
      oc_prev = -1.0_wp
      do ip = 0, 40
         alk = 2.1e-3_wp + 0.01e-3_wp*real(ip, wp)
         call solve(15.0_wp, 35.0_wp, 2.0e-3_wp, alk, 5.0e-6_wp, 100.0_wp, h, co2, hco3, co3, oc, oa, alpha, pco2, nit, ok)
         call check(error, ok, "converged")
         if (allocated(error)) return
         call check(error, h < h_prev, "[H+] decreases with alkalinity at fixed DIC")
         if (allocated(error)) return
         call check(error, oc > oc_prev, "omega calcite increases with alkalinity")
         if (allocated(error)) return
         h_prev = h
         oc_prev = oc
      end do
   end subroutine test_monotone

   subroutine test_sweep(error)
      !! (T, S, depth) x (DIC, alk) grid including the extremes. Each cell either solves with
      !! [H+] > 0 and finite outputs inside the iteration bound or is a counted failure with NaN
      !! outputs. Unphysical pairs (alk >> DIC at S = 200) solve to a negative CO3, as in mocsy;
      !! only the 4 mol/kg ceiling pairs at depth (no root with a finite pCO2) may fail.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: TT(6) = [-2.0_wp, 0.0_wp, 10.0_wp, 20.0_wp, 28.0_wp, 35.0_wp]
      real(wp), parameter :: SS(6) = [0.1_wp, 2.0_wp, 20.0_wp, 35.0_wp, 40.0_wp, 200.0_wp]
      real(wp), parameter :: ZZ(5) = [0.0_wp, 5.0_wp, 1000.0_wp, 4000.0_wp, 6000.0_wp]
      real(wp), parameter :: CA(2, 12) = reshape([ &
                                                 2.0e-3_wp, 2.3e-3_wp, 1.0e-3_wp, 2.4e-3_wp, 2.4e-3_wp, 2.3e-3_wp, &
                                                 5.0e-5_wp, 2.3e-3_wp, 2.3e-3_wp, 2.0e-3_wp, 1.0e-10_wp, 1.0e-10_wp, &
                                                 0.5_wp, 0.5_wp, 0.0_wp, 0.0_wp, -1.0e-3_wp, 2.3e-3_wp, &
                                                 3.0e-3_wp, 0.1_wp, 3.9_wp, 3.9_wp, 4.5_wp, 5.0_wp], [2, 12])
      real(wp) :: h, co2, hco3, co3, oc, oa, alpha, pco2, mean_it
      integer :: it, is, iz, ic, nit, ncell, nfail, nfail_phys, nmax, ncounted, nhist(0:WL_MAX_ITER), nbad_nan
      logical :: ok
      character(len=200) :: msg

      ncell = 0
      nfail = 0
      nfail_phys = 0
      nmax = 0
      mean_it = 0.0_wp
      nbad_nan = 0
      nhist = 0
      do it = 1, size(TT)
         do is = 1, size(SS)
            do iz = 1, size(ZZ)
               do ic = 1, size(CA, 2)
                  call solve(TT(it), SS(is), CA(1, ic), CA(2, ic), 5.0e-6_wp, ZZ(iz), h, co2, hco3, co3, oc, oa, alpha, &
                             pco2, nit, ok)
                  ncell = ncell + 1
                  call check(error, nit >= 0 .and. nit <= WL_MAX_ITER, "iteration count within the bound")
                  if (allocated(error)) return
                  if (ok) then
                     nhist(nit) = nhist(nit) + 1
                     nmax = max(nmax, nit)
                     mean_it = mean_it + real(nit, wp)
                     if (.not. (h > 0.0_wp .and. ieee_is_finite(pco2) .and. ieee_is_finite(co3))) nbad_nan = nbad_nan + 1
                  else
                     nfail = nfail + 1
                     if (CA(1, ic) < 3.0_wp) nfail_phys = nfail_phys + 1
                     if (.not. (ieee_is_nan(h) .and. ieee_is_nan(pco2) .and. ieee_is_nan(co3) .and. ieee_is_nan(alpha))) &
                        nbad_nan = nbad_nan + 1
                  end if
               end do
            end do
         end do
      end do
      ncounted = ncell - nfail
      mean_it = mean_it/real(max(1, ncounted), wp)
      write (msg, '(a,i0,a,i0,a,i0,a,f6.2)') "carbonate sweep: ", ncell, " cells, ", nfail, " failed, max iterations ", &
         nmax, ", mean ", mean_it
      call global_logger%info(trim(msg))
      write (msg, '(a,*(i0,1x))') "iteration histogram (0..): ", nhist(0:nmax)
      call global_logger%info(trim(msg))
      call check(error, nbad_nan, 0, "every solved cell has [H+] > 0 and is finite, every failure is all-NaN")
      if (allocated(error)) return
      call check(error, nmax <= WL_MAX_ITER, "max iterations within the bound")
      if (allocated(error)) return
      call check(error, nfail_phys, 0, "no failure below the 4 mol/kg ceiling pairs")
      if (allocated(error)) return
      call check(error, nfail > 0, "the ceiling pairs exercise the failure path")
   end subroutine test_sweep

   subroutine test_nan(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: N = 3, NK = 2
      real(wp) :: t(N, N, NK), s(N, N, NK), dic(N, N, NK), alk(N, N, NK), phos(N, N, NK), z(N, N, NK), hl(N, N, NK)
      real(wp) :: o(N, N, NK, 8)
      integer(int32) :: st(N, N, NK)
      integer :: nfail
      t = 12.0_wp; s = 35.0_wp; dic = 2.0e-3_wp; alk = 2.3e-3_wp; phos = 1.0e-6_wp; z = 100.0_wp; hl = 10.0_wp
      o = SENTINEL
      st = 5_int32
      call field_call(N, N, NK, 1, N, 1, N, t, s, dic, alk, phos, z, hl, o, st, nfail)
      call check(error, nfail, 0, "finite inputs: failure counter 0")
      if (allocated(error)) return
      call check(error, all(st == 0_int32), "finite inputs: every status 0")
      if (allocated(error)) return
      dic(2, 2, 1) = ieee_value(1.0_wp, ieee_quiet_nan)
      t(3, 1, 2) = ieee_value(1.0_wp, ieee_quiet_nan)
      alk(1, 3, 2) = ieee_value(1.0_wp, ieee_quiet_nan)
      o = SENTINEL
      call field_call(N, N, NK, 1, N, 1, N, t, s, dic, alk, phos, z, hl, o, st, nfail)
      call check(error, nfail, 3, "three NaN inputs: failure counter 3")
      if (allocated(error)) return
      call check(error, ieee_is_nan(o(2, 2, 1, 1)) .and. ieee_is_nan(o(3, 1, 2, 8)) .and. ieee_is_nan(o(1, 3, 2, 7)), &
                 "NaN in, NaN out")
      if (allocated(error)) return
      call check(error, ieee_is_finite(o(1, 1, 1, 1)) .and. st(1, 1, 1) == 0_int32, "neighbours unaffected")
   end subroutine test_nan

   subroutine field_call(nx, ny, nz, ia, ib, ja, jb, t, s, dic, alk, phos, z, hl, o, st, nfail)
      !! Maps every array (inputs and the sentinel-filled outputs), runs the driver and the
      !! failure counter, brings the results back. Outputs: o(:,:,:,1..8) = htotal, co2star,
      !! hco3, co3, omega_c, omega_a, alpha, pco2.
      integer, intent(in) :: nx, ny, nz, ia, ib, ja, jb
      real(wp), intent(in) :: t(nx, ny, nz), s(nx, ny, nz), dic(nx, ny, nz), alk(nx, ny, nz), phos(nx, ny, nz)
      real(wp), intent(in) :: z(nx, ny, nz), hl(nx, ny, nz)
      real(wp), intent(inout) :: o(nx, ny, nz, 8)
      integer(int32), intent(inout) :: st(nx, ny, nz)
      integer, intent(out) :: nfail
      real(wp) :: o1(nx, ny, nz), o2(nx, ny, nz), o3(nx, ny, nz), o4(nx, ny, nz)
      real(wp) :: o5(nx, ny, nz), o6(nx, ny, nz), o7(nx, ny, nz), o8(nx, ny, nz)

      o1 = o(:, :, :, 1); o2 = o(:, :, :, 2); o3 = o(:, :, :, 3); o4 = o(:, :, :, 4)
      o5 = o(:, :, :, 5); o6 = o(:, :, :, 6); o7 = o(:, :, :, 7); o8 = o(:, :, :, 8)
      !$omp target enter data map(to: t, s, dic, alk, phos, z, hl, o1, o2, o3, o4, o5, o6, o7, o8, st)
      call wl_carbonate_field_impl(nx, ny, nz, ia, ib, ja, jb, hl, t, s, dic, alk, phos, SIL_OM3, z, o1, o2, o3, o4, o5, &
                                   o6, o7, o8, st)
      call wl_carbonate_count_failed(nx, ny, nz, ia, ib, ja, jb, st, nfail)
      !$omp target update from(o1, o2, o3, o4, o5, o6, o7, o8, st)
      !$omp target exit data map(delete: t, s, dic, alk, phos, z, hl, o1, o2, o3, o4, o5, o6, o7, o8, st)
      o(:, :, :, 1) = o1; o(:, :, :, 2) = o2; o(:, :, :, 3) = o3; o(:, :, :, 4) = o4
      o(:, :, :, 5) = o5; o(:, :, :, 6) = o6; o(:, :, :, 7) = o7; o(:, :, :, 8) = o8
   end subroutine field_call

   subroutine test_field(error)
      !! Field driver == scalar helper per cell (bitwise on the host build); thin cells and cells
      !! outside the window keep their outputs and status untouched.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 5, NY = 4, NZ = 3
      real(wp) :: t(NX, NY, NZ), s(NX, NY, NZ), dic(NX, NY, NZ), alk(NX, NY, NZ), phos(NX, NY, NZ), z(NX, NY, NZ)
      real(wp) :: hl(NX, NY, NZ), o(NX, NY, NZ, 8)
      integer(int32) :: st(NX, NY, NZ)
      integer :: i, j, k, m, nit, nfail, nbad_val, nbad_mask, ia, ib, ja, jb
      real(wp) :: r(8)
      logical :: ok, in_win, live

      ia = 2; ib = 4; ja = 1; jb = 3
      do k = 1, NZ
         do j = 1, NY
            do i = 1, NX
               t(i, j, k) = -1.5_wp + 3.0_wp*real(i + k, wp)
               s(i, j, k) = 5.0_wp + 6.0_wp*real(i, wp) + real(j, wp)
               dic(i, j, k) = 1.8e-3_wp + 0.05e-3_wp*real(i + 2*j + k, wp)
               alk(i, j, k) = 2.2e-3_wp + 0.03e-3_wp*real(j + k, wp)
               phos(i, j, k) = 1.0e-6_wp*real(k, wp)
               z(i, j, k) = 750.0_wp*real(k - 1, wp)
               hl(i, j, k) = 10.0_wp
            end do
         end do
      end do
      hl(3, 2, 2) = H_VANISHED          ! a layer AT the threshold is not live
      hl(4, 3, 3) = 0.0_wp
      o = SENTINEL
      st = 9_int32
      call field_call(NX, NY, NZ, ia, ib, ja, jb, t, s, dic, alk, phos, z, hl, o, st, nfail)
      nbad_val = 0
      nbad_mask = 0
      do k = 1, NZ
         do j = 1, NY
            do i = 1, NX
               in_win = i >= ia .and. i <= ib .and. j >= ja .and. j <= jb
               live = in_win .and. hl(i, j, k) > H_VANISHED
               if (live) then
                  call wl_carbonate_cell(t(i, j, k), s(i, j, k), dic(i, j, k), alk(i, j, k), phos(i, j, k), SIL_OM3, &
                                         z(i, j, k), r(1), r(2), r(3), r(4), r(5), r(6), r(7), r(8), nit, ok)
                  do m = 1, 8
                     if (.not. values_agree(o(i, j, k, m), r(m))) nbad_val = nbad_val + 1
                  end do
                  if (st(i, j, k) /= merge(0_int32, 1_int32, ok)) nbad_mask = nbad_mask + 1
               else if (in_win) then
                  if (any(o(i, j, k, :) /= SENTINEL) .or. st(i, j, k) /= -1_int32) nbad_mask = nbad_mask + 1
               else
                  if (any(o(i, j, k, :) /= SENTINEL) .or. st(i, j, k) /= 9_int32) nbad_mask = nbad_mask + 1
               end if
            end do
         end do
      end do
      call check(error, nbad_val, 0, "field driver equals the scalar helper per cell")
      if (allocated(error)) return
      call check(error, nbad_mask, 0, "dead and out-of-window cells untouched, status coded")
      if (allocated(error)) return
      call check(error, nfail, 0, "no failures on a physical field")
   end subroutine test_field

   logical function values_agree(x, y) result(agree)
      !! Bitwise on the host build; device kernels may contract FMAs, so 1e-13 there.
      real(wp), intent(in) :: x, y
#ifdef RDB_GPU_OFFLOAD
      agree = abs(x - y) <= 1.0e-13_wp*abs(y)
#else
      agree = x == y
#endif
   end function values_agree

end module test_wombatlite_carbonate
