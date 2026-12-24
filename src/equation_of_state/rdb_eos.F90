!! Ocean equation-of-state state + kernel.
module rdb_eos
   !! Holds EOS variants and kernels that compute density and its
   !! derivatives from temperature, salinity and pressure. Linear and
   !! Wright (1997) forms serve validation and production runs; the
   !! Roquet specific-volume and density polynomials provide TEOS-10
   !! accuracy. The full TEOS-10 EOS variant remains unimplemented.
   !!
   !! The kernels use an outer shim to pass registered tracer arrays as
   !! bare 3D arrays to flat `_impl` routines, avoiding device-side
   !! dereferences through the tracer registry. This module has no
   !! ocean-state dependency; model-specific shims own that interface.
   use rdb_constants, only: wp, H_VANISHED, SEAWATER_CP_DEFAULT
   use rdb_grid, only: hgrid_t
   use rdb_teos10_convert, only: SR_FACTOR, CP0, CT_SFAC, ct_from_pt, &
                                 ct_freezing_poly
   implicit none
   private

   public :: eos_t
   public :: eos_compute_arrays
   public :: eos_validate
   public :: eos_wright_pgf_column_sweep_impl
   public :: eos_specvol_derivs
   public :: eos_density_derivs
   public :: eos_buoyancy_coeffs
   public :: eos_density_point
   public :: eos_density_specvol_derivs
   public :: eos_freezing_point
   public :: parse_eos_variant
   public :: parse_tfreeze_set
   public :: eos_apply_tfreeze_set
   public :: parse_ts_convention, parse_tfreeze_form
   public :: eos_apply_ts_convention
   public :: roquet_spv_ts_coeffs
   public :: roquet_spv_value
   public :: roquet_rho_ts_coeffs
   public :: roquet_rho_value, roquet_rho_point

   integer, parameter, public :: EOS_VARIANT_LINEAR = 1
      !! Linear T/S (debug / lock-exchange / Eady).
   integer, parameter, public :: EOS_VARIANT_WRIGHT_97 = 2
      !! Wright (1997) "An Equation of State for Use in Ocean
      !! Models: Eckart's Formula Revisited" (JAOT 14:735-740).
      !! Rational form: ρ = (P + p_0) / (λ + α_0*(P + p_0)) with
      !! cubic / linear polynomials in (T, S). Matches the MOM6
      !! default EOS. Pointwise calls use `eos%p_ref` (0 by default);
      !! pressure-force integration evaluates density at in-situ pressure.
   integer, parameter, public :: EOS_VARIANT_TEOS10 = 3
      !! Reserved for a full TEOS-10 EOS implementation.
   integer, parameter, public :: EOS_VARIANT_ROQUET_SPV = 4
      !! Roquet et al. (2015) TEOS-10 specific-volume (SpV) polynomial (NEMO / MOM6
      !! `Roquet_SpV`): ~75 terms in (CT, SA, p). Self-contained parameter arithmetic, no LUT.
      !! Consumers work in model (PT, SP). This branch converts SR = SP*(35.16504/35) and
      !! CT = ct_from_pt(SR, PT) locally, stays device-callable, and returns derivatives w.r.t.
      !! the model (PT, SP) via the analytic chain rule.
   integer, parameter, public :: EOS_VARIANT_ROQUET_RHO = 5
      !! Roquet et al. (2015) in-situ density polynomial (polyTEOS10_55t; NEMO / MOM6
      !! `Roquet_rho`), dS = 32 g/kg. An independent fit from the SpV branch (dS = 24 g/kg): the two
      !! agree only to the paper's rms (~1e-3 kg/m^3), so switching between them changes answers.
      !! Returns rho directly, with no 1/SV division. Same conversion chain and derivative contract
      !! as `EOS_VARIANT_ROQUET_SPV`.

   integer, parameter, public :: TS_POT_PRAC = 1
      !! Tracer T/S convention: potential temperature + practical
      !! salinity (the model-prognostic pair).  Identity for the
      !! linear and Wright (1997) branches — they consume (PT, SP)
      !! directly.  Default.
   integer, parameter, public :: TS_CONS_ABS = 2
      !! Conservative temperature + absolute salinity (CT, SA), the
      !! TEOS-10 pair (IOC/SCOR/IAPSO 2010).  Selected by
      !! `[ocean.eos] ts_convention = "cons_abs"`; only the two
      !! Roquet et al. (2015) variants accept it (`validate_config`
      !! refuses it elsewhere).  Under it the Roquet points take T as CT
      !! and S as SA DIRECTLY: no Reference-Salinity factor, no PT->CT
      !! conversion, unit Jacobian.  The heat capacity is the separate
      !! `eos_t%c_p` (`[ocean.eos] c_p`); it does not follow the
      !! convention.
   integer, parameter, public :: TS_INVALID = 0
      !! Unrecognised `ts_convention` string (`validate_config` fails loud).
   integer, parameter, public :: TFREEZE_FORM_INVALID = 0
      !! Unrecognised `tfreeze_form` string (`validate_config` fails loud).
   integer, parameter, public :: TFREEZE_FORM_LINEAR = 1
      !! Linear liquidus `T_f = l1*S + l2 + l3*p` (`tfreeze_set`).  Default.
   integer, parameter, public :: TFREEZE_FORM_TEOS_POLY = 2
      !! TEOS-10 polynomial liquidus `CT_f(SA, p, sat_frac)` (IOC/SCOR/IAPSO
      !! 2010, manual section 3.33; McDougall & Barker 2011).  S is read as
      !! SA and the result is a Conservative Temperature, so it requires
      !! `ts_convention = "cons_abs"`.

   ! ======================================================================
   ! Seawater freezing-point (liquidus) coefficient SETS.
   ! ----------------------------------------------------------------------
   ! Both sets evaluate T_f = lambda_1*S + lambda_2 + lambda_3*p and differ only in their three
   ! numbers. `tfreeze_set` picks one; it is held on the handle (`eos%tfr_s/tfr_0/tfr_p`) so every
   ! `eos_t` copy inherits it. The sets differ by 0.03 °C at S = 34.5, enough to flip the sign of
   ! an ice-shelf basal melt rate. Sea ice wants SIS2, ISOMIP+ requires its own: picking one
   ! silently is the bug.
   ! ======================================================================

   integer, parameter, public :: TFREEZE_SET_INVALID = 0
      !! Unrecognised `tfreeze_set` string — `validate_config` fails loud
      !! on this rather than falling back to a default (a mistyped
      !! liquidus is a 0.03 °C physics change with no symptom).
   integer, parameter, public :: TFREEZE_SET_SEAICE = 1
      !! SIS2/MOM6 sea-ice linear liquidus (`TFR_*_COEFF` below).  The
      !! DEFAULT — every run that predates this knob is bit-identical.
   integer, parameter, public :: TFREEZE_SET_ISOMIP = 2
      !! ISOMIP+ ice-shelf-cavity liquidus (`TFR_ISOMIP_*` below).

   ! ---- `tfreeze_set = "seaice"` (default) ----
   ! SIS2/MOM6 linear form `T_Freeze` (sea-ice PR 1, PLAN_SEA_ICE.md
   ! "Prerequisites").  Zero intercept by construction.
   real(wp), parameter, public :: TFR_S_COEFF = -0.054_wp
      !! Liquidus slope dT_f/dS (degC per g/kg) — SIS2's `T_Freeze`
      !! μ = −0.054 °C/(g/kg); T_f(S=35) = −1.89 °C.
   real(wp), parameter, public :: TFR_0_COEFF = 0.0_wp
      !! Liquidus intercept (degC).  EXACTLY zero for this set — the
      !! SIS2 form has no constant term.  Named (rather than left
      !! implicit) so the handle's default and `eos_freezing_point`'s
      !! bit-identity contract cannot drift apart.
   real(wp), parameter, public :: TFR_P_COEFF = -7.53e-8_wp
      !! Pressure depression dT_f/dp (degC/Pa) — MOM6 `DTFREEZE_DP`
      !! reference value (−7.53e-8 °C/Pa ≈ −0.75 °C per 1000 dbar).

   ! ---- `tfreeze_set = "isomip"` ----
   ! Asay-Davis, X. S., et al. (2016), Table 4 (p. 2483, common experiments) and eq. (25)
   ! (p. 2485): T_zd = lambda1*S + lambda2 + lambda3*p, with p a positive pressure in Pa.
   ! Based on Jenkins et al. (2010), modified to give the potential freezing point.
   real(wp), parameter, public :: TFR_ISOMIP_S_COEFF = -0.0573_wp
      !! ISOMIP+ λ1, liquidus slope (degC per PSU).
   real(wp), parameter, public :: TFR_ISOMIP_0_COEFF = 0.0832_wp
      !! ISOMIP+ λ2, liquidus intercept (degC).
   real(wp), parameter, public :: TFR_ISOMIP_P_COEFF = -7.53e-8_wp
      !! ISOMIP+ λ3, liquidus pressure coefficient (degC/Pa).  Numerically
      !! equal to `TFR_P_COEFF`; kept as its own named constant so the two
      !! sets stay independently editable.

   ! Wright (1997) coefficients from Table A1 of the paper.  Units: SI
   ! throughout (T in degC, S in PSU, P in Pa, ρ in kg/m^3).  This is the
   ! REDUCED-range fit — MOM6 `EQN_OF_STATE = "WRIGHT"` / `"WRIGHT_RED"`,
   ! not `"WRIGHT_FULL"`.  Public so the FV-MOM6 in-situ PGF can inline
   ! them into its closed-form layer integral (`wright_pcm_dpa_intz`).
   real(wp), parameter, public :: WRIGHT_A0 = 7.057924e-4_wp
   real(wp), parameter, public :: WRIGHT_A1 = 3.480336e-7_wp
   real(wp), parameter, public :: WRIGHT_A2 = -1.112733e-7_wp
   real(wp), parameter, public :: WRIGHT_B0 = 5.790749e8_wp
   real(wp), parameter, public :: WRIGHT_B1 = 3.516535e6_wp
   real(wp), parameter, public :: WRIGHT_B2 = -4.002714e4_wp
   real(wp), parameter, public :: WRIGHT_B3 = 2.084372e2_wp
   real(wp), parameter, public :: WRIGHT_B4 = 5.944068e5_wp
   real(wp), parameter, public :: WRIGHT_B5 = -9.643486e3_wp
   real(wp), parameter, public :: WRIGHT_C0 = 1.704853e5_wp
   real(wp), parameter, public :: WRIGHT_C1 = 7.904722e2_wp
   real(wp), parameter, public :: WRIGHT_C2 = -7.984422e0_wp
   real(wp), parameter, public :: WRIGHT_C3 = 5.140652e-2_wp
   real(wp), parameter, public :: WRIGHT_C4 = -2.302158e2_wp
   real(wp), parameter, public :: WRIGHT_C5 = -3.079464e0_wp

   ! ======================================================================
   ! Roquet et al. (2015) specific-volume (SpV) polynomial coefficients.
   ! ----------------------------------------------------------------------
   ! Roquet, F., Madec, G., McDougall, T. J., Barker, P. M. (2015), Ocean Modelling 90:29-43.
   ! The I_Ts / Pa2kb scalings are folded into the coefficients: evaluation uses degC and Pa.
   !
   ! Normalisation constants (g/kg, degC, Pa).
   real(wp), parameter :: ROQ_PA2KB = 1.0e-8_wp
      !! Pa -> kbar.
   real(wp), parameter :: ROQ_RDELTAS = 24.0_wp
      !! Salinity offset before the sqrt (g/kg).
   real(wp), parameter :: ROQ_R1_S0 = 0.875_wp/35.16504_wp
      !! Inverse plausible salinity range (kg/g).
   real(wp), parameter :: ROQ_I_TS = 0.025_wp
      !! Inverse plausible temperature range (1/degC).
   real(wp), parameter :: ROQ_SR_FACTOR = SR_FACTOR
      !! SP -> SR (Reference Salinity) conversion factor; the one copy
      !! lives in `rdb_teos10_convert`.

   ! Reference-profile (SV00p) pressure coefficients, in Pa-powers.  Public
   ! -- with the SV table and the SR / CT constants below (the `public`
   ! statement after the table) -- because the VALUE half of the EOS is the
   ! shared include `rdb_roquet_spv.inc`: a kernel module that evaluates ONE
   ! water parcel at several pressures (the FV-MOM6 in-situ PGF's vertical
   ! quadrature) includes it for a module-local, inlinable copy and imports
   ! the coefficients from here.
   real(wp), parameter, public :: ROQ_V00 = -4.4015007269e-05_wp*ROQ_PA2KB
   real(wp), parameter, public :: ROQ_V01 = 6.9232335784e-06_wp*ROQ_PA2KB**2
   real(wp), parameter, public :: ROQ_V02 = -7.5004675975e-07_wp*ROQ_PA2KB**3
   real(wp), parameter, public :: ROQ_V03 = 1.7009109288e-08_wp*ROQ_PA2KB**4
   real(wp), parameter, public :: ROQ_V04 = -1.6884162004e-08_wp*ROQ_PA2KB**5
   real(wp), parameter, public :: ROQ_V05 = 1.9613503930e-09_wp*ROQ_PA2KB**6

   ! SV(zs,zt,zp) term coefficients  SPV_abc * zs**a * zt**b * zp**c.
   real(wp), parameter :: SPV000 = 1.0772899069e-03_wp
   real(wp), parameter :: SPV100 = -3.1263658781e-04_wp
   real(wp), parameter :: SPV200 = 6.7615860683e-04_wp
   real(wp), parameter :: SPV300 = -8.6127884515e-04_wp
   real(wp), parameter :: SPV400 = 5.9010812596e-04_wp
   real(wp), parameter :: SPV500 = -2.1503943538e-04_wp
   real(wp), parameter :: SPV600 = 3.2678954455e-05_wp
   real(wp), parameter :: SPV010 = -1.4949652640e-05_wp*ROQ_I_TS
   real(wp), parameter :: SPV110 = 3.1866349188e-05_wp*ROQ_I_TS
   real(wp), parameter :: SPV210 = -3.8070687610e-05_wp*ROQ_I_TS
   real(wp), parameter :: SPV310 = 2.9818473563e-05_wp*ROQ_I_TS
   real(wp), parameter :: SPV410 = -1.0011321965e-05_wp*ROQ_I_TS
   real(wp), parameter :: SPV510 = 1.0751931163e-06_wp*ROQ_I_TS
   real(wp), parameter :: SPV020 = 2.7546851539e-05_wp*ROQ_I_TS**2
   real(wp), parameter :: SPV120 = -3.6597334199e-05_wp*ROQ_I_TS**2
   real(wp), parameter :: SPV220 = 3.4489154625e-05_wp*ROQ_I_TS**2
   real(wp), parameter :: SPV320 = -1.7663254122e-05_wp*ROQ_I_TS**2
   real(wp), parameter :: SPV420 = 3.5965131935e-06_wp*ROQ_I_TS**2
   real(wp), parameter :: SPV030 = -1.6506828994e-05_wp*ROQ_I_TS**3
   real(wp), parameter :: SPV130 = 2.4412359055e-05_wp*ROQ_I_TS**3
   real(wp), parameter :: SPV230 = -1.4606740723e-05_wp*ROQ_I_TS**3
   real(wp), parameter :: SPV330 = 2.3293406656e-06_wp*ROQ_I_TS**3
   real(wp), parameter :: SPV040 = 6.7896174634e-06_wp*ROQ_I_TS**4
   real(wp), parameter :: SPV140 = -8.7951832993e-06_wp*ROQ_I_TS**4
   real(wp), parameter :: SPV240 = 4.4249040774e-06_wp*ROQ_I_TS**4
   real(wp), parameter :: SPV050 = -7.2535743349e-07_wp*ROQ_I_TS**5
   real(wp), parameter :: SPV150 = -3.4680559205e-07_wp*ROQ_I_TS**5
   real(wp), parameter :: SPV060 = 1.9041365570e-07_wp*ROQ_I_TS**6
   real(wp), parameter :: SPV001 = -1.6889436589e-05_wp*ROQ_PA2KB
   real(wp), parameter :: SPV101 = 2.1106556158e-05_wp*ROQ_PA2KB
   real(wp), parameter :: SPV201 = -2.1322804368e-05_wp*ROQ_PA2KB
   real(wp), parameter :: SPV301 = 1.7347655458e-05_wp*ROQ_PA2KB
   real(wp), parameter :: SPV401 = -4.3209400767e-06_wp*ROQ_PA2KB
   real(wp), parameter :: SPV011 = 1.5355844621e-05_wp*(ROQ_I_TS*ROQ_PA2KB)
   real(wp), parameter :: SPV111 = 2.0914122241e-06_wp*(ROQ_I_TS*ROQ_PA2KB)
   real(wp), parameter :: SPV211 = -5.7751479725e-06_wp*(ROQ_I_TS*ROQ_PA2KB)
   real(wp), parameter :: SPV311 = 1.0767234341e-06_wp*(ROQ_I_TS*ROQ_PA2KB)
   real(wp), parameter :: SPV021 = -9.6659393016e-06_wp*(ROQ_I_TS**2*ROQ_PA2KB)
   real(wp), parameter :: SPV121 = -7.0686982208e-07_wp*(ROQ_I_TS**2*ROQ_PA2KB)
   real(wp), parameter :: SPV221 = 1.4488066593e-06_wp*(ROQ_I_TS**2*ROQ_PA2KB)
   real(wp), parameter :: SPV031 = 3.1134283336e-06_wp*(ROQ_I_TS**3*ROQ_PA2KB)
   real(wp), parameter :: SPV131 = 7.9562529879e-08_wp*(ROQ_I_TS**3*ROQ_PA2KB)
   real(wp), parameter :: SPV041 = -5.6590253863e-07_wp*(ROQ_I_TS**4*ROQ_PA2KB)
   real(wp), parameter :: SPV002 = 1.0500241168e-06_wp*ROQ_PA2KB**2
   real(wp), parameter :: SPV102 = 1.9600661704e-06_wp*ROQ_PA2KB**2
   real(wp), parameter :: SPV202 = -2.1666693382e-06_wp*ROQ_PA2KB**2
   real(wp), parameter :: SPV012 = -3.8541359685e-06_wp*(ROQ_I_TS*ROQ_PA2KB**2)
   real(wp), parameter :: SPV112 = 1.0157632247e-06_wp*(ROQ_I_TS*ROQ_PA2KB**2)
   real(wp), parameter :: SPV022 = 1.7178343158e-06_wp*(ROQ_I_TS**2*ROQ_PA2KB**2)
   real(wp), parameter :: SPV003 = -4.1503454190e-07_wp*ROQ_PA2KB**3
   real(wp), parameter :: SPV103 = 3.5627020989e-07_wp*ROQ_PA2KB**3
   real(wp), parameter :: SPV013 = -1.1293871415e-07_wp*(ROQ_I_TS*ROQ_PA2KB**3)

   ! dSV/dCT coefficient table (ALP = d/dzt of the SV table; b-power -> b*coef).
   real(wp), parameter :: ALP000 = SPV010, ALP100 = SPV110, ALP200 = SPV210
   real(wp), parameter :: ALP300 = SPV310, ALP400 = SPV410, ALP500 = SPV510
   real(wp), parameter :: ALP010 = 2.0_wp*SPV020, ALP110 = 2.0_wp*SPV120
   real(wp), parameter :: ALP210 = 2.0_wp*SPV220, ALP310 = 2.0_wp*SPV320
   real(wp), parameter :: ALP410 = 2.0_wp*SPV420
   real(wp), parameter :: ALP020 = 3.0_wp*SPV030, ALP120 = 3.0_wp*SPV130
   real(wp), parameter :: ALP220 = 3.0_wp*SPV230, ALP320 = 3.0_wp*SPV330
   real(wp), parameter :: ALP030 = 4.0_wp*SPV040, ALP130 = 4.0_wp*SPV140
   real(wp), parameter :: ALP230 = 4.0_wp*SPV240
   real(wp), parameter :: ALP040 = 5.0_wp*SPV050, ALP140 = 5.0_wp*SPV150
   real(wp), parameter :: ALP050 = 6.0_wp*SPV060
   real(wp), parameter :: ALP001 = SPV011, ALP101 = SPV111, ALP201 = SPV211
   real(wp), parameter :: ALP301 = SPV311
   real(wp), parameter :: ALP011 = 2.0_wp*SPV021, ALP111 = 2.0_wp*SPV121
   real(wp), parameter :: ALP211 = 2.0_wp*SPV221
   real(wp), parameter :: ALP021 = 3.0_wp*SPV031, ALP121 = 3.0_wp*SPV131
   real(wp), parameter :: ALP031 = 4.0_wp*SPV041
   real(wp), parameter :: ALP002 = SPV012, ALP102 = SPV112
   real(wp), parameter :: ALP012 = 2.0_wp*SPV022
   real(wp), parameter :: ALP003 = SPV013

   ! dSV/dSA coefficient table (BET). Fold the 0.5*r1_S0 zs chain factor
   ! into each coefficient; apply the residual 1/zs at the call site.
   real(wp), parameter :: BET000 = 0.5_wp*SPV100*ROQ_R1_S0, BET100 = SPV200*ROQ_R1_S0
   real(wp), parameter :: BET200 = 1.5_wp*SPV300*ROQ_R1_S0, BET300 = 2.0_wp*SPV400*ROQ_R1_S0
   real(wp), parameter :: BET400 = 2.5_wp*SPV500*ROQ_R1_S0, BET500 = 3.0_wp*SPV600*ROQ_R1_S0
   real(wp), parameter :: BET010 = 0.5_wp*SPV110*ROQ_R1_S0, BET110 = SPV210*ROQ_R1_S0
   real(wp), parameter :: BET210 = 1.5_wp*SPV310*ROQ_R1_S0, BET310 = 2.0_wp*SPV410*ROQ_R1_S0
   real(wp), parameter :: BET410 = 2.5_wp*SPV510*ROQ_R1_S0
   real(wp), parameter :: BET020 = 0.5_wp*SPV120*ROQ_R1_S0, BET120 = SPV220*ROQ_R1_S0
   real(wp), parameter :: BET220 = 1.5_wp*SPV320*ROQ_R1_S0, BET320 = 2.0_wp*SPV420*ROQ_R1_S0
   real(wp), parameter :: BET030 = 0.5_wp*SPV130*ROQ_R1_S0, BET130 = SPV230*ROQ_R1_S0
   real(wp), parameter :: BET230 = 1.5_wp*SPV330*ROQ_R1_S0
   real(wp), parameter :: BET040 = 0.5_wp*SPV140*ROQ_R1_S0, BET140 = SPV240*ROQ_R1_S0
   real(wp), parameter :: BET050 = 0.5_wp*SPV150*ROQ_R1_S0
   real(wp), parameter :: BET001 = 0.5_wp*SPV101*ROQ_R1_S0, BET101 = SPV201*ROQ_R1_S0
   real(wp), parameter :: BET201 = 1.5_wp*SPV301*ROQ_R1_S0, BET301 = 2.0_wp*SPV401*ROQ_R1_S0
   real(wp), parameter :: BET011 = 0.5_wp*SPV111*ROQ_R1_S0, BET111 = SPV211*ROQ_R1_S0
   real(wp), parameter :: BET211 = 1.5_wp*SPV311*ROQ_R1_S0
   real(wp), parameter :: BET021 = 0.5_wp*SPV121*ROQ_R1_S0, BET121 = SPV221*ROQ_R1_S0
   real(wp), parameter :: BET031 = 0.5_wp*SPV131*ROQ_R1_S0
   real(wp), parameter :: BET002 = 0.5_wp*SPV102*ROQ_R1_S0, BET102 = SPV202*ROQ_R1_S0
   real(wp), parameter :: BET012 = 0.5_wp*SPV112*ROQ_R1_S0
   real(wp), parameter :: BET003 = 0.5_wp*SPV103*ROQ_R1_S0

   ! PT->CT conversion constants, aliased from their single copies in
   ! `rdb_teos10_convert` for the consumers of `rdb_roquet_spv.inc`.
   real(wp), parameter :: ROQ_CP0 = CP0
      !! TEOS-10 cp0 (J/(kg K)).
   real(wp), parameter :: ROQ_CT_SFAC = CT_SFAC
      !! (35.16504/35)/40  [(g/kg)^-1] — normalises SR for the poly.

   ! The value half of the SpV table + the SR / CT constants, for the
   ! consumers of `rdb_roquet_spv.inc` (see the SV00p note above).
   public :: SPV000, SPV001, SPV002, SPV003, SPV010, SPV011, SPV012, SPV013, SPV020, &
             SPV021, SPV022, SPV030, SPV031, SPV040, SPV041, SPV050, SPV060, SPV100, SPV101, &
             SPV102, SPV103, SPV110, SPV111, SPV112, SPV120, SPV121, SPV130, SPV131, SPV140, &
             SPV150, SPV200, SPV201, SPV202, SPV210, SPV211, SPV220, SPV221, SPV230, SPV240, &
             SPV300, SPV301, SPV310, SPV311, SPV320, SPV330, SPV400, SPV401, SPV410, SPV420, &
             SPV500, SPV510, SPV600
   public :: ROQ_CP0, ROQ_CT_SFAC, ROQ_R1_S0, ROQ_RDELTAS, ROQ_SR_FACTOR
   public :: roquet_model_ct, roquet_model_ct_derivs

   ! ======================================================================
   ! Roquet et al. (2015) in-situ DENSITY polynomial coefficients (polyTEOS10_55t fit,
   ! dS = 32 g/kg; distinct from the SpV fit above, dS = 24 g/kg).
   ! ----------------------------------------------------------------------
   ! Citation of record: Roquet, F., Madec, G., McDougall, T. J., Barker, P. M. (2015),
   ! Ocean Modelling 90:29-43.
   !
   ! Returns in-situ density directly (rho = R0(zp) + R'(zs,zt,zp)), so no 1/SV division.
   ! It is an independent fit, not bit-identical to the SpV form. The I_Ts / Pa2kb / r1_S0
   ! constants are shared with the SpV table; only the salinity offset differs.
   real(wp), parameter :: ROQ_RHO_RDELTAS = 32.0_wp
      !! Salinity offset before the sqrt (g/kg), this fit's ΔS.

   ! Reference-profile (rho00p) pressure coefficients, in Pa-powers --
   ! same Horner shape as `ROQ_V00..ROQ_V05` above.
   real(wp), parameter :: ROQ_RHO_R00 = 4.6494977072e+01_wp*ROQ_PA2KB
   real(wp), parameter :: ROQ_RHO_R01 = -5.2099962525_wp*ROQ_PA2KB**2
   real(wp), parameter :: ROQ_RHO_R02 = 2.2601900708e-01_wp*ROQ_PA2KB**3
   real(wp), parameter :: ROQ_RHO_R03 = 6.4326772569e-02_wp*ROQ_PA2KB**4
   real(wp), parameter :: ROQ_RHO_R04 = 1.5616995503e-02_wp*ROQ_PA2KB**5
   real(wp), parameter :: ROQ_RHO_R05 = -1.7243708991e-03_wp*ROQ_PA2KB**6

   ! RHO(zs,zt,zp) term coefficients  RHO_abc * zs**a * zt**b * zp**c.
   real(wp), parameter :: RHO000 = 8.0189615746e+02_wp
   real(wp), parameter :: RHO100 = 8.6672408165e+02_wp
   real(wp), parameter :: RHO200 = -1.7864682637e+03_wp
   real(wp), parameter :: RHO300 = 2.0375295546e+03_wp
   real(wp), parameter :: RHO400 = -1.2849161071e+03_wp
   real(wp), parameter :: RHO500 = 4.3227585684e+02_wp
   real(wp), parameter :: RHO600 = -6.0579916612e+01_wp
   real(wp), parameter :: RHO010 = 2.6010145068e+01_wp*ROQ_I_TS
   real(wp), parameter :: RHO110 = -6.5281885265e+01_wp*ROQ_I_TS
   real(wp), parameter :: RHO210 = 8.1770425108e+01_wp*ROQ_I_TS
   real(wp), parameter :: RHO310 = -5.6888046321e+01_wp*ROQ_I_TS
   real(wp), parameter :: RHO410 = 1.7681814114e+01_wp*ROQ_I_TS
   real(wp), parameter :: RHO510 = -1.9193502195_wp*ROQ_I_TS
   real(wp), parameter :: RHO020 = -3.7074170417e+01_wp*ROQ_I_TS**2
   real(wp), parameter :: RHO120 = 6.1548258127e+01_wp*ROQ_I_TS**2
   real(wp), parameter :: RHO220 = -6.0362551501e+01_wp*ROQ_I_TS**2
   real(wp), parameter :: RHO320 = 2.9130021253e+01_wp*ROQ_I_TS**2
   real(wp), parameter :: RHO420 = -5.4723692739_wp*ROQ_I_TS**2
   real(wp), parameter :: RHO030 = 2.1661789529e+01_wp*ROQ_I_TS**3
   real(wp), parameter :: RHO130 = -3.3449108469e+01_wp*ROQ_I_TS**3
   real(wp), parameter :: RHO230 = 1.9717078466e+01_wp*ROQ_I_TS**3
   real(wp), parameter :: RHO330 = -3.1742946532_wp*ROQ_I_TS**3
   real(wp), parameter :: RHO040 = -8.3627885467_wp*ROQ_I_TS**4
   real(wp), parameter :: RHO140 = 1.1311538584e+01_wp*ROQ_I_TS**4
   real(wp), parameter :: RHO240 = -5.3563304045_wp*ROQ_I_TS**4
   real(wp), parameter :: RHO050 = 5.4048723791e-01_wp*ROQ_I_TS**5
   real(wp), parameter :: RHO150 = 4.8169980163e-01_wp*ROQ_I_TS**5
   real(wp), parameter :: RHO060 = -1.9083568888e-01_wp*ROQ_I_TS**6
   real(wp), parameter :: RHO001 = 1.9681925209e+01_wp*ROQ_PA2KB
   real(wp), parameter :: RHO101 = -4.2549998214e+01_wp*ROQ_PA2KB
   real(wp), parameter :: RHO201 = 5.0774768218e+01_wp*ROQ_PA2KB
   real(wp), parameter :: RHO301 = -3.0938076334e+01_wp*ROQ_PA2KB
   real(wp), parameter :: RHO401 = 6.6051753097_wp*ROQ_PA2KB
   real(wp), parameter :: RHO011 = -1.3336301113e+01_wp*(ROQ_I_TS*ROQ_PA2KB)
   real(wp), parameter :: RHO111 = -4.4870114575_wp*(ROQ_I_TS*ROQ_PA2KB)
   real(wp), parameter :: RHO211 = 5.0042598061_wp*(ROQ_I_TS*ROQ_PA2KB)
   real(wp), parameter :: RHO311 = -6.5399043664e-01_wp*(ROQ_I_TS*ROQ_PA2KB)
   real(wp), parameter :: RHO021 = 6.7080479603_wp*(ROQ_I_TS**2*ROQ_PA2KB)
   real(wp), parameter :: RHO121 = 3.5063081279_wp*(ROQ_I_TS**2*ROQ_PA2KB)
   real(wp), parameter :: RHO221 = -1.8795372996_wp*(ROQ_I_TS**2*ROQ_PA2KB)
   real(wp), parameter :: RHO031 = -2.4649669534_wp*(ROQ_I_TS**3*ROQ_PA2KB)
   real(wp), parameter :: RHO131 = -5.5077101279e-01_wp*(ROQ_I_TS**3*ROQ_PA2KB)
   real(wp), parameter :: RHO041 = 5.5927935970e-01_wp*(ROQ_I_TS**4*ROQ_PA2KB)
   real(wp), parameter :: RHO002 = 2.0660924175_wp*ROQ_PA2KB**2
   real(wp), parameter :: RHO102 = -4.9527603989_wp*ROQ_PA2KB**2
   real(wp), parameter :: RHO202 = 2.5019633244_wp*ROQ_PA2KB**2
   real(wp), parameter :: RHO012 = 2.0564311499_wp*(ROQ_I_TS*ROQ_PA2KB**2)
   real(wp), parameter :: RHO112 = -2.1311365518e-01_wp*(ROQ_I_TS*ROQ_PA2KB**2)
   real(wp), parameter :: RHO022 = -1.2419983026_wp*(ROQ_I_TS**2*ROQ_PA2KB**2)
   real(wp), parameter :: RHO003 = -2.3342758797e-02_wp*ROQ_PA2KB**3
   real(wp), parameter :: RHO103 = -1.8507636718e-02_wp*ROQ_PA2KB**3
   real(wp), parameter :: RHO013 = 3.7969820455e-01_wp*(ROQ_I_TS*ROQ_PA2KB**3)

   ! The value half of the in-situ-density table + its ΔS offset, for the
   ! consumers of `rdb_roquet_rho.inc` (see that file's header). The RALP*/
   ! RBET* derivative tables below stay module-private -- only `roquet_rho_point`
   ! (the derivative oracle) needs them.
   public :: RHO000, RHO001, RHO002, RHO003, RHO010, RHO011, RHO012, RHO013, RHO020, &
             RHO021, RHO022, RHO030, RHO031, RHO040, RHO041, RHO050, RHO060, RHO100, RHO101, &
             RHO102, RHO103, RHO110, RHO111, RHO112, RHO120, RHO121, RHO130, RHO131, RHO140, &
             RHO150, RHO200, RHO201, RHO202, RHO210, RHO211, RHO220, RHO221, RHO230, RHO240, &
             RHO300, RHO301, RHO310, RHO311, RHO320, RHO330, RHO400, RHO401, RHO410, RHO420, &
             RHO500, RHO510, RHO600
   public :: ROQ_RHO_R00, ROQ_RHO_R01, ROQ_RHO_R02, ROQ_RHO_R03, ROQ_RHO_R04, ROQ_RHO_R05
   public :: ROQ_RHO_RDELTAS
   ! The SpV / density derivative tables, for the consumers of
   ! `rdb_eos_specvol_derivs.inc` (see that file's header).
   public :: ALP000, ALP001, ALP002, ALP003, ALP010, ALP011, ALP012, ALP020, ALP021, ALP030, &
             ALP031, ALP040, ALP050, ALP100, ALP101, ALP102, ALP110, ALP111, ALP120, ALP121, &
             ALP130, ALP140, ALP200, ALP201, ALP210, ALP211, ALP220, ALP230, ALP300, ALP301, &
             ALP310, ALP320, ALP400, ALP410, ALP500, BET000, BET001, BET002, BET003, BET010, &
             BET011, BET012, BET020, BET021, BET030, BET031, BET040, BET050, BET100, BET101, &
             BET102, BET110, BET111, BET120, BET121, BET130, BET140, BET200, BET201, BET210, &
             BET211, BET220, BET230, BET300, BET301, BET310, BET320, BET400, BET410, BET500, &
             RALP000, RALP001, RALP002, RALP003, RALP010, RALP011, RALP012, RALP020, RALP021, &
             RALP030, RALP031, RALP040, RALP050, RALP100, RALP101, RALP102, RALP110, RALP111, &
             RALP120, RALP121, RALP130, RALP140, RALP200, RALP201, RALP210, RALP211, RALP220, &
             RALP230, RALP300, RALP301, RALP310, RALP320, RALP400, RALP410, RALP500, RBET000, &
             RBET001, RBET002, RBET003, RBET010, RBET011, RBET012, RBET020, RBET021, RBET030, &
             RBET031, RBET040, RBET050, RBET100, RBET101, RBET102, RBET110, RBET111, RBET120, &
             RBET121, RBET130, RBET140, RBET200, RBET201, RBET210, RBET211, RBET220, RBET230, &
             RBET300, RBET301, RBET310, RBET320, RBET400, RBET410, RBET500

   ! d(RHO)/dzt (-> d(rho)/dCT) coefficients -- mirrors RHO* exactly as
   ! the SpV table's ALP* mirrors SPV* (differentiate-the-Horner, one
   ! derivative order lower in zt per group).
   real(wp), parameter :: RALP000 = RHO010, RALP100 = RHO110, RALP200 = RHO210
   real(wp), parameter :: RALP300 = RHO310, RALP400 = RHO410, RALP500 = RHO510
   real(wp), parameter :: RALP010 = 2.0_wp*RHO020, RALP110 = 2.0_wp*RHO120
   real(wp), parameter :: RALP210 = 2.0_wp*RHO220, RALP310 = 2.0_wp*RHO320
   real(wp), parameter :: RALP410 = 2.0_wp*RHO420
   real(wp), parameter :: RALP020 = 3.0_wp*RHO030, RALP120 = 3.0_wp*RHO130
   real(wp), parameter :: RALP220 = 3.0_wp*RHO230, RALP320 = 3.0_wp*RHO330
   real(wp), parameter :: RALP030 = 4.0_wp*RHO040, RALP130 = 4.0_wp*RHO140
   real(wp), parameter :: RALP230 = 4.0_wp*RHO240
   real(wp), parameter :: RALP040 = 5.0_wp*RHO050, RALP140 = 5.0_wp*RHO150
   real(wp), parameter :: RALP050 = 6.0_wp*RHO060
   real(wp), parameter :: RALP001 = RHO011, RALP101 = RHO111, RALP201 = RHO211
   real(wp), parameter :: RALP301 = RHO311
   real(wp), parameter :: RALP011 = 2.0_wp*RHO021, RALP111 = 2.0_wp*RHO121
   real(wp), parameter :: RALP211 = 2.0_wp*RHO221
   real(wp), parameter :: RALP021 = 3.0_wp*RHO031, RALP121 = 3.0_wp*RHO131
   real(wp), parameter :: RALP031 = 4.0_wp*RHO041
   real(wp), parameter :: RALP002 = RHO012, RALP102 = RHO112
   real(wp), parameter :: RALP012 = 2.0_wp*RHO022
   real(wp), parameter :: RALP003 = RHO013

   ! d(RHO)/dzs (-> d(rho)/dSA, via the /zs below) coefficients -- mirrors
   ! the SpV table's BET*, with the SAME 0.5*r1_S0-per-order folding.
   real(wp), parameter :: RBET000 = 0.5_wp*RHO100*ROQ_R1_S0, RBET100 = RHO200*ROQ_R1_S0
   real(wp), parameter :: RBET200 = 1.5_wp*RHO300*ROQ_R1_S0, RBET300 = 2.0_wp*RHO400*ROQ_R1_S0
   real(wp), parameter :: RBET400 = 2.5_wp*RHO500*ROQ_R1_S0, RBET500 = 3.0_wp*RHO600*ROQ_R1_S0
   real(wp), parameter :: RBET010 = 0.5_wp*RHO110*ROQ_R1_S0, RBET110 = RHO210*ROQ_R1_S0
   real(wp), parameter :: RBET210 = 1.5_wp*RHO310*ROQ_R1_S0, RBET310 = 2.0_wp*RHO410*ROQ_R1_S0
   real(wp), parameter :: RBET410 = 2.5_wp*RHO510*ROQ_R1_S0
   real(wp), parameter :: RBET020 = 0.5_wp*RHO120*ROQ_R1_S0, RBET120 = RHO220*ROQ_R1_S0
   real(wp), parameter :: RBET220 = 1.5_wp*RHO320*ROQ_R1_S0, RBET320 = 2.0_wp*RHO420*ROQ_R1_S0
   real(wp), parameter :: RBET030 = 0.5_wp*RHO130*ROQ_R1_S0, RBET130 = RHO230*ROQ_R1_S0
   real(wp), parameter :: RBET230 = 1.5_wp*RHO330*ROQ_R1_S0
   real(wp), parameter :: RBET040 = 0.5_wp*RHO140*ROQ_R1_S0, RBET140 = RHO240*ROQ_R1_S0
   real(wp), parameter :: RBET050 = 0.5_wp*RHO150*ROQ_R1_S0
   real(wp), parameter :: RBET001 = 0.5_wp*RHO101*ROQ_R1_S0, RBET101 = RHO201*ROQ_R1_S0
   real(wp), parameter :: RBET201 = 1.5_wp*RHO301*ROQ_R1_S0, RBET301 = 2.0_wp*RHO401*ROQ_R1_S0
   real(wp), parameter :: RBET011 = 0.5_wp*RHO111*ROQ_R1_S0, RBET111 = RHO211*ROQ_R1_S0
   real(wp), parameter :: RBET211 = 1.5_wp*RHO311*ROQ_R1_S0
   real(wp), parameter :: RBET021 = 0.5_wp*RHO121*ROQ_R1_S0, RBET121 = RHO221*ROQ_R1_S0
   real(wp), parameter :: RBET031 = 0.5_wp*RHO131*ROQ_R1_S0
   real(wp), parameter :: RBET002 = 0.5_wp*RHO102*ROQ_R1_S0, RBET102 = RHO202*ROQ_R1_S0
   real(wp), parameter :: RBET012 = 0.5_wp*RHO112*ROQ_R1_S0
   real(wp), parameter :: RBET003 = 0.5_wp*RHO103*ROQ_R1_S0

   type :: eos_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.  Prefer this to
         !! `allocated(...)` — tracks GPU device attachment too.
      integer  :: variant = EOS_VARIANT_LINEAR
         !! Active EOS variant.  Defaults to linear two-tracer
         !! (the simplest implemented branch).  Wright (1997)
         !! rational EOS is also shipped — opt in by setting
         !! `variant = EOS_VARIANT_WRIGHT_97`.  TEOS-10 reserved.
      real(wp) :: rho0 = 1035.0_wp
         !! Boussinesq reference density (kg/m^3).
      real(wp) :: T_ref = 10.0_wp
         !! Reference temperature for linear EOS (degC).
      real(wp) :: S_ref = 35.0_wp
         !! Reference salinity for linear EOS (PSU).
      real(wp) :: alpha_T = 1.7e-4_wp
         !! Thermal expansion coeff (linear EOS), kg/m^3 per degC.
         !! NOTE: this default is ~1000× smaller than the standard
         !! seawater value (~0.17 kg/m³/K).  The small value
         !! suppresses baroclinic feedback from PPM round-off in
         !! tests that don't care about realistic density gradients.
         !! Density-driven tests (e.g. `lock_exchange_2layer`) MUST
         !! override to the realistic value.
      real(wp) :: beta_S = 7.6e-4_wp
         !! Haline contraction coeff (linear EOS), kg/m^3 per PSU.
         !! See `alpha_T` for the rationale on this small default.
      real(wp) :: p_ref = 0.0_wp
          !! Reference pressure (Pa) at which `eos_compute_arrays` evaluates `ms%rho_layer`,
          !! from `[ocean.eos] p_ref` (default 0, surface density). Used by the Wright and Roquet
          !! branches. **Keep it a horizontally uniform SCALAR:** a per-column value would make
          !! identical water differ along layers and create a spurious density gradient. Surface
          !! loads belong in `[ocean.psurf] in_eos`. Raising it (e.g. 2e7 Pa for cavities) moves
          !! the thermobaric alpha/beta. Distinct from `[vcoord] rho_ref_pressure`. Flat POD, read
          !! by value (no device update needed under `mem:separate`).
      real(wp) :: tfr_s = TFR_S_COEFF
         !! Liquidus slope λ1 (degC per PSU) — the `S` coefficient of
         !! `eos_freezing_point`.  Selected as a NAMED SET by
         !! `[ocean.eos] tfreeze_set` (`eos_apply_tfreeze_set`), never
         !! knob-by-knob: the three numbers are a fitted triple and
         !! mixing λ1 from one source with λ2 from another is a silent
         !! physics error.  Default = the SIS2 sea-ice set ⇒ bit-identical
         !! to every run before the knob existed.
      real(wp) :: tfr_0 = TFR_0_COEFF
         !! Liquidus intercept λ2 (degC).  Exactly `0.0` for the default
         !! sea-ice set — see `eos_freezing_point` for the (signed-zero
         !! only) bit-identity argument this exactness underwrites.
      real(wp) :: tfr_p = TFR_P_COEFF
         !! Liquidus pressure coefficient λ3 (degC/Pa).
      integer :: ts_convention = TS_POT_PRAC
         !! Tracer T/S convention this EOS expects (TS_POT_PRAC /
         !! TS_CONS_ABS), written at configure from
         !! `[ocean.eos] ts_convention` by `eos_apply_ts_convention`.
         !! Identity for linear + Wright.  This type is
         !! a flat POD — NO allocatable component — so it copies into
         !! registers for free when passed by value into the device
         !! point routines (`!$acc routine seq`).
      integer :: tfreeze_form = TFREEZE_FORM_LINEAR
         !! Liquidus functional form (`TFREEZE_FORM_*`), from
         !! `[ocean.eos] tfreeze_form`.  Default linear (bit-identical).
      real(wp) :: tfreeze_sat_frac = 0.0_wp
         !! Air-saturation fraction of the TEOS-10 polynomial liquidus
         !! (`TFREEZE_FORM_TEOS_POLY`); unused by the linear form.
      real(wp) :: c_p = SEAWATER_CP_DEFAULT
         !! Seawater heat capacity (J/(kg K)) for the ocean-side heat-flux
         !! <-> temperature conversion, from `[ocean.eos] c_p` (MOM6
         !! `C_P`).  The default equals `SEAWATER_CP` (bit-identical).
   contains
      procedure, non_overridable :: init => eos_init
      procedure, non_overridable :: destroy => eos_destroy
   end type eos_t

contains

   subroutine eos_init(this, grid)
      class(eos_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      if (.false.) this%rho0 = real(grid%nx_total, wp)
      ! NOTE: the device-callable-variant gate is NOT run here anymore.
      ! `eos%variant` is still at its default at `init` time; the config
      ! knob (`[ocean.eos] eos=...`) is applied later, in
      ! `configure_ocean_pgf`, which calls `eos_validate` POST-config
      ! (so it sees the real variant) plus the FV_WRIGHT+Roquet fail-loud.
      this%is_init = .true.
   end subroutine eos_init

   subroutine eos_validate(eos, ierr)
      !! Host-side fail-loud gate over the device-supported variant
      !! set.  Device point routines (`!$acc routine seq`) cannot
      !! `error stop`, so membership in the device-callable set is
      !! guaranteed HERE at configure time; the device `else` branch
      !! is then unreachable-by-contract.
      use rdb_error_ring, only: fail
      use rdb_ocean_status, only: OCEAN_STATUS_ERR_SETUP, OCEAN_STATUS_OK
      type(eos_t), intent(in) :: eos
      integer, intent(out), optional :: ierr
         !! `OCEAN_STATUS_ERR_SETUP` on an unsupported/unknown EOS variant
         !! when present; absent behaves as today (`error stop`).
      select case (eos%variant)
      case (EOS_VARIANT_LINEAR, EOS_VARIANT_WRIGHT_97, EOS_VARIANT_ROQUET_SPV, EOS_VARIANT_ROQUET_RHO)
         ! Device-callable — OK.
      case (EOS_VARIANT_TEOS10)
         call fail("ocean_eos: TEOS-10 variant is not yet device-callable", ierr, &
                   OCEAN_STATUS_ERR_SETUP)
         return
      case default
         call fail("ocean_eos: unknown eos%variant", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end select
      if (present(ierr)) ierr = OCEAN_STATUS_OK
   end subroutine eos_validate

   subroutine eos_destroy(this)
      class(eos_t), intent(inout) :: this
      this%is_init = .false.
   end subroutine eos_destroy

   pure function parse_eos_variant(name) result(code)
      !! Translate a `[ocean.eos] eos=...` string into an
      !! `EOS_VARIANT_*` code.  Unrecognised values fall back to
      !! `EOS_VARIANT_LINEAR` (the default = bit-identical to runs that
      !! omit the knob).  Membership in the device-callable set is
      !! enforced separately by `eos_validate` at configure time.
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("linear", "LINEAR")
         code = EOS_VARIANT_LINEAR
      case ("wright", "WRIGHT", "wright_97", "wright97")
         code = EOS_VARIANT_WRIGHT_97
      case ("roquet_spv", "ROQUET_SPV", "roquet", "ROQUET")
         code = EOS_VARIANT_ROQUET_SPV
      case ("roquet_rho", "ROQUET_RHO")
         code = EOS_VARIANT_ROQUET_RHO
      case ("teos10", "TEOS10", "teos-10")
         code = EOS_VARIANT_TEOS10
      case default
         code = EOS_VARIANT_LINEAR
      end select
   end function parse_eos_variant

   pure function parse_tfreeze_set(name) result(code)
      !! Translate a `[ocean.eos] tfreeze_set=...` string into a
      !! `TFREEZE_SET_*` code.  Unlike `parse_eos_variant` this one does
      !! NOT fall back to a default on a typo: it returns
      !! `TFREEZE_SET_INVALID` and `validate_config` aborts.  Silently
      !! defaulting would turn a mistyped liquidus into a 0.03 °C shift
      !! in the freezing point — a melt-rate sign change at the margin,
      !! with no run-time symptom at all.
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("seaice", "SEAICE", "sea_ice", "sis2")
         code = TFREEZE_SET_SEAICE
      case ("isomip", "ISOMIP", "isomip+", "isomip_plus")
         code = TFREEZE_SET_ISOMIP
      case default
         code = TFREEZE_SET_INVALID
      end select
   end function parse_tfreeze_set

   pure function parse_ts_convention(name) result(code)
      !! `[ocean.eos] ts_convention` string -> `TS_*` code.  No default
      !! fallback: a typo returns `TS_INVALID` and `validate_config` aborts
      !! (silently running the wrong convention is a ~0.3 degC error).
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("pot_prac", "POT_PRAC")
         code = TS_POT_PRAC
      case ("cons_abs", "CONS_ABS")
         code = TS_CONS_ABS
      case default
         code = TS_INVALID
      end select
   end function parse_ts_convention

   pure function parse_tfreeze_form(name) result(code)
      !! `[ocean.eos] tfreeze_form` string -> `TFREEZE_FORM_*` code; a
      !! typo returns `TFREEZE_FORM_INVALID` (fails loud in `validate_config`).
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("linear", "LINEAR")
         code = TFREEZE_FORM_LINEAR
      case ("teos_poly", "TEOS_POLY")
         code = TFREEZE_FORM_TEOS_POLY
      case default
         code = TFREEZE_FORM_INVALID
      end select
   end function parse_tfreeze_form

   pure subroutine eos_apply_ts_convention(eos, ts_code, form_code, sat_frac)
      !! Write the T/S convention and liquidus form onto the EOS handle.
      !! Same configure-time contract as `eos_apply_tfreeze_set`: called
      !! once before the flat-POD handle is copied onto slots and before
      !! `enter_data`, so no `!$acc update device` is owed.  Invalid codes
      !! leave the handle untouched (`validate_config` owns the abort).
      type(eos_t), intent(inout) :: eos
      integer, intent(in) :: ts_code, form_code
      real(wp), intent(in) :: sat_frac
      if (ts_code == TS_POT_PRAC .or. ts_code == TS_CONS_ABS) eos%ts_convention = ts_code
      if (form_code == TFREEZE_FORM_LINEAR .or. form_code == TFREEZE_FORM_TEOS_POLY) then
         eos%tfreeze_form = form_code
      end if
      eos%tfreeze_sat_frac = sat_frac
   end subroutine eos_apply_ts_convention

   pure subroutine eos_apply_tfreeze_set(eos, code)
       !! Write the named liquidus coefficient SET onto the EOS handle. Called once at configure
       !! time, before the handle is copied to the mixing slots and `ocean_state_enter_data`, so
       !! every copy and device kernel sees the configured set (same contract as `rho0`/`p_ref`).
       !! `TFREEZE_SET_INVALID` leaves the handle untouched: `validate_config` owns the abort, and
       !! this `pure` routine cannot report.
      type(eos_t), intent(inout) :: eos
      integer, intent(in) :: code

      select case (code)
      case (TFREEZE_SET_ISOMIP)
         eos%tfr_s = TFR_ISOMIP_S_COEFF
         eos%tfr_0 = TFR_ISOMIP_0_COEFF
         eos%tfr_p = TFR_ISOMIP_P_COEFF
      case (TFREEZE_SET_SEAICE)
         eos%tfr_s = TFR_S_COEFF
         eos%tfr_0 = TFR_0_COEFF
         eos%tfr_p = TFR_P_COEFF
      case default
         ! TFREEZE_SET_INVALID (and anything else): leave the handle at
         ! whatever it already carries — the default sea-ice set unless a
         ! caller has already applied one.  `validate_config` owns the
         ! fail-loud; this routine is `pure` and cannot report.
      end select
   end subroutine eos_apply_tfreeze_set

   subroutine eos_compute_arrays(eos, h_layer, S_layer, T_layer, &
                                 rho_layer, nx, ny, nz)
       !! Variant dispatch on bare 3D arrays: the state-agnostic body of `ocean_eos_compute`.
       !! All impls evaluate at the single, horizontally uniform reference pressure `eos%p_ref`
       !! (default 0, surface density), with the `H_VANISHED` fallback to `eos%rho0`.
       !!
       !! **`rho_layer` is a POTENTIAL density, so `p_ref` must stay horizontally uniform.** Its
       !! consumers difference it along layers (Montgomery PGF, FV-lite integrands) and vertically
       !! (vmix N^2). A per-column reference pressure, e.g. one carrying an ice-shelf load, would
       !! create a spurious along-layer density gradient and so a spurious PGF. Surface loads belong
       !! in the in-situ builders (`[ocean.psurf] in_eos`), never here.
      type(eos_t), intent(in) :: eos
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: S_layer(nx, ny, nz)
      real(wp), intent(in) :: T_layer(nx, ny, nz)
      real(wp), intent(out) :: rho_layer(nx, ny, nz)

      select case (eos%variant)
      case (EOS_VARIANT_LINEAR)
         call eos_linear_impl(h_layer, S_layer, T_layer, rho_layer, &
                              eos%rho0, eos%beta_S, eos%S_ref, &
                              eos%alpha_T, eos%T_ref, &
                              nx, ny, nz)
      case (EOS_VARIANT_WRIGHT_97)
         call eos_wright_impl(h_layer, S_layer, T_layer, rho_layer, &
                              eos%rho0, eos%p_ref, &
                              nx, ny, nz)
      case (EOS_VARIANT_ROQUET_SPV)
         call eos_roquet_spv_impl(h_layer, S_layer, T_layer, rho_layer, &
                                  eos%rho0, eos%p_ref, &
                                  eos%ts_convention == TS_CONS_ABS, &
                                  nx, ny, nz)
      case (EOS_VARIANT_ROQUET_RHO)
         call eos_roquet_rho_impl(h_layer, S_layer, T_layer, rho_layer, &
                                  eos%rho0, eos%p_ref, &
                                  eos%ts_convention == TS_CONS_ABS, &
                                  nx, ny, nz)
      case default
         error stop "eos_compute_arrays: unknown eos%variant"
      end select
   end subroutine eos_compute_arrays

   pure subroutine eos_linear_impl(h_layer, S_layer, T_layer, rho_layer, &
                                   rho_0, beta_S, S_ref, &
                                   alpha_T, T_ref, &
                                   nx, ny, nz)
       !! Linear two-tracer EOS, flat-impl form:
       !!
       !!   rho_k = rho_0 + beta_S * (S_k - S_ref) - alpha_T * (T_k - T_ref)
       !! `beta_S` and `alpha_T` are kg/m^3 per unit S / T (seawater: 0.78, 0.17).
       !! Vanishing layers gate on `h_layer > H_VANISHED`, not `> 0`: the PPM positivity limiter
       !! keeps `h >= 0` but not `h >= H_VANISHED`, so a thin layer would feed a stale filler
       !! concentration to the EOS. Layers at or below `H_VANISHED` return `rho_0`. Under
       !! ZSTAR_FULL,
       !! bed layers floored to `zstar_h_min` take the same fallback, which is intended: they hold
       !! no water (see `rdb_vcoord :: vcoord_h_min_role`).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: S_layer(nx, ny, nz)
      real(wp), intent(in) :: T_layer(nx, ny, nz)
      real(wp), intent(out) :: rho_layer(nx, ny, nz)
      real(wp), intent(in) :: rho_0, beta_S, S_ref, alpha_T, T_ref

      integer :: i, j, k
      real(wp) :: S_k, T_k

      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(S_k, T_k)
         if (h_layer(i, j, k) > H_VANISHED) then
            S_k = S_layer(i, j, k)
            T_k = T_layer(i, j, k)
         else
            S_k = S_ref
            T_k = T_ref
         end if
         rho_layer(i, j, k) = rho_0 + beta_S*(S_k - S_ref) - alpha_T*(T_k - T_ref)
      end do
   end subroutine eos_linear_impl

   pure subroutine eos_wright_impl(h_layer, S_layer, T_layer, rho_layer, &
                                   rho_0, p_ref, nx, ny, nz)
       !! Wright (1997) rational EOS at a single reference pressure `p_ref` (a SCALAR, see the
       !! horizontal-uniformity contract in `eos_compute_arrays`). Same shim signature as
       !! `eos_linear_impl`; vanishing layers fall back to `rho_0`.
       !!
       !!   alpha_0(T, S) = a0 + a1*T + a2*S
       !!   p_0(T, S)     = b0 + b1*T + b2*T^2 + b3*T^3 + b4*S + b5*S*T
       !!   lambda(T, S)  = c0 + c1*T + c2*T^2 + c3*T^3 + c4*S + c5*S*T
       !!   rho = (P + p_0) / (lambda + alpha_0*(P + p_0)),  P = `p_ref`
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: S_layer(nx, ny, nz)
      real(wp), intent(in) :: T_layer(nx, ny, nz)
      real(wp), intent(out) :: rho_layer(nx, ny, nz)
      real(wp), intent(in) :: rho_0, p_ref

      integer :: i, j, k
      real(wp) :: S_k, T_k, T_sq, T_cu
      real(wp) :: alpha_0, p_0, lambda, p_plus_p0, denom

      do concurrent(k=1:nz, j=1:ny, i=1:nx) &
         local(S_k, T_k, T_sq, T_cu, &
               alpha_0, p_0, lambda, p_plus_p0, denom)
         if (h_layer(i, j, k) > H_VANISHED) then
            S_k = S_layer(i, j, k)
            T_k = T_layer(i, j, k)
            T_sq = T_k*T_k
            T_cu = T_sq*T_k

            alpha_0 = WRIGHT_A0 + WRIGHT_A1*T_k + WRIGHT_A2*S_k
            p_0 = WRIGHT_B0 + WRIGHT_B1*T_k + WRIGHT_B2*T_sq + WRIGHT_B3*T_cu + &
                  WRIGHT_B4*S_k + WRIGHT_B5*S_k*T_k
            lambda = WRIGHT_C0 + WRIGHT_C1*T_k + WRIGHT_C2*T_sq + WRIGHT_C3*T_cu + &
                     WRIGHT_C4*S_k + WRIGHT_C5*S_k*T_k

            p_plus_p0 = p_ref + p_0
            denom = lambda + alpha_0*p_plus_p0
            rho_layer(i, j, k) = p_plus_p0/denom
         else
            rho_layer(i, j, k) = rho_0
         end if
      end do
   end subroutine eos_wright_impl

   pure subroutine eos_roquet_spv_impl(h_layer, S_layer, T_layer, rho_layer, &
                                       rho_0, p_ref, cons, nx, ny, nz)
       !! Roquet et al. (2015) SpV EOS at a single reference pressure `p_ref` (a SCALAR, see
       !! `eos_compute_arrays`). Same shim signature as the other impls; model (PT, SP) tracers.
       !!
       !!   rho = 1 / SV(CT(SR, PT), SR, p_ref),  SR = SP*(35.16504/35),  CT = ct_from_pt(SR, PT)
       !!
       !! The conversions live in the fused `roquet_spv_point` (the only sqrt path). FV_LITE and
       !! FV_MOM6 read `rho_layer` generically, so they pick this up. FV_WRIGHT re-evaluates Wright
       !! in its Picard sweep and is unsupported with Roquet (refused at configure).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: S_layer(nx, ny, nz)
      real(wp), intent(in) :: T_layer(nx, ny, nz)
      real(wp), intent(out) :: rho_layer(nx, ny, nz)
      real(wp), intent(in) :: rho_0, p_ref
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are (CT, SA) (`TS_CONS_ABS`): no conversion.

      integer :: i, j, k
      real(wp) :: S_k, T_k, sv_k

      ! Value-only (`roquet_spv_value`): the derivatives `roquet_spv_point`
      ! also returns were discarded here.
      do concurrent(k=1:nz, j=1:ny, i=1:nx) &
         local(S_k, T_k, sv_k)
         if (h_layer(i, j, k) > H_VANISHED) then
            S_k = S_layer(i, j, k)
            T_k = T_layer(i, j, k)
            sv_k = roquet_spv_value(T_k, S_k, p_ref, cons)
            rho_layer(i, j, k) = 1.0_wp/sv_k
         else
            rho_layer(i, j, k) = rho_0
         end if
      end do
   end subroutine eos_roquet_spv_impl

   pure subroutine eos_roquet_rho_impl(h_layer, S_layer, T_layer, rho_layer, &
                                       rho_0, p_ref, cons, nx, ny, nz)
      !! Roquet et al. (2015) in-situ-density EOS (polyTEOS10_55t)
      !! evaluated at a single reference pressure `p_ref` (a SCALAR by
      !! design — see the horizontal-uniformity contract in
      !! `eos_compute_arrays`).  Same outer-shim signature as
      !! `eos_roquet_spv_impl` — bare 3D arrays, model (PT, SP)
      !! tracers, vanishing-layer fallback to `rho_0` — but returns RHO
      !! directly (no 1/SV division): `roquet_rho_value` is the density
      !! polynomial, not specific volume.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: S_layer(nx, ny, nz)
      real(wp), intent(in) :: T_layer(nx, ny, nz)
      real(wp), intent(out) :: rho_layer(nx, ny, nz)
      real(wp), intent(in) :: rho_0, p_ref
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are (CT, SA) (`TS_CONS_ABS`): no conversion.

      integer :: i, j, k
      real(wp) :: S_k, T_k

      do concurrent(k=1:nz, j=1:ny, i=1:nx) &
         local(S_k, T_k)
         ! substitutes rho_0 on a vanished layer, the same
         ! fallback eos_linear_impl/eos_wright_impl/eos_roquet_spv_impl use.
         if (h_layer(i, j, k) > H_VANISHED) then
            S_k = S_layer(i, j, k)
            T_k = T_layer(i, j, k)
            rho_layer(i, j, k) = roquet_rho_value(T_k, S_k, p_ref, cons)
         else
            rho_layer(i, j, k) = rho_0
         end if
      end do
   end subroutine eos_roquet_rho_impl

   pure subroutine eos_wright_pgf_column_sweep_impl(h_layer, S_layer, T_layer, &
                                                    rho_layer_seed, p_top, p_edge_out, &
                                                    rho_insitu_out, gravity, rho_0, &
                                                    nx, ny, nz)
       !! FV-Wright PGF column sweep: top-down per-column pass giving the hydrostatic anomaly stack
       !! `p_edge_out` and in-situ density `rho_insitu_out` per layer centre. Per layer, one Picard
       !! step:
       !! seed `p_centre = p_top + p_above + 0.5*g*rho_seed*h`, re-evaluate Wright there for
       !! `rho_insitu(k)`, then `p_edge(k) = p_above + g*rho_insitu(k)*h`.
       !!
       !! `rho_layer_seed` must be `ms%rho_layer` from `EOS_VARIANT_WRIGHT_97`. `p_top` reaches the
       !! EOS argument only: `p_edge_out` stays a zero-seeded anomaly stack, so the PGF top boundary
       !! condition is unchanged. A per-column `p_top` is safe here, since `rho_insitu` is never
       !! differenced along a layer. Vanishing layers (`h_layer <= 0`) take `rho_insitu = rho_0`.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: S_layer(nx, ny, nz)
      real(wp), intent(in) :: T_layer(nx, ny, nz)
      real(wp), intent(in) :: rho_layer_seed(nx, ny, nz)
      real(wp), intent(in) :: p_top(nx, ny)
         !! Top-of-column pressure (Pa, `>= 0`) the EOS argument is
         !! measured down from.  Does NOT enter `p_edge_out`.
      real(wp), intent(out) :: p_edge_out(nx, ny, nz + 1)
      real(wp), intent(out) :: rho_insitu_out(nx, ny, nz)
      real(wp), intent(in) :: gravity, rho_0

      integer :: i, j, k
      real(wp) :: p_above, p_centre_seed, p_top_ij, S_k, T_k, T_sq, T_cu
      real(wp) :: alpha_0, p_0, lambda, p_plus_p0, denom, rho_k

      do concurrent(j=1:ny, i=1:nx) &
         local(k, p_above, p_centre_seed, p_top_ij, S_k, T_k, T_sq, T_cu, &
               alpha_0, p_0, lambda, p_plus_p0, denom, rho_k)
         p_edge_out(i, j, nz + 1) = 0.0_wp
         p_above = 0.0_wp
         p_top_ij = p_top(i, j)
         do k = nz, 1, -1
            if (h_layer(i, j, k) > H_VANISHED) then
               S_k = S_layer(i, j, k)
               T_k = T_layer(i, j, k)
               T_sq = T_k*T_k
               T_cu = T_sq*T_k

               p_centre_seed = p_top_ij + p_above + &
                               0.5_wp*gravity*rho_layer_seed(i, j, k)*h_layer(i, j, k)

               alpha_0 = WRIGHT_A0 + WRIGHT_A1*T_k + WRIGHT_A2*S_k
               p_0 = WRIGHT_B0 + WRIGHT_B1*T_k + WRIGHT_B2*T_sq + WRIGHT_B3*T_cu + &
                     WRIGHT_B4*S_k + WRIGHT_B5*S_k*T_k
               lambda = WRIGHT_C0 + WRIGHT_C1*T_k + WRIGHT_C2*T_sq + WRIGHT_C3*T_cu + &
                        WRIGHT_C4*S_k + WRIGHT_C5*S_k*T_k

               p_plus_p0 = p_centre_seed + p_0
               denom = lambda + alpha_0*p_plus_p0
               rho_k = p_plus_p0/denom
            else
               rho_k = rho_0
            end if
            rho_insitu_out(i, j, k) = rho_k
            p_above = p_above + gravity*rho_k*h_layer(i, j, k)
            p_edge_out(i, j, k) = p_above
         end do
      end do
   end subroutine eos_wright_pgf_column_sweep_impl

   pure function roquet_model_ct(T_pt, S_sp, cons) result(ct)
      !! Conservative Temperature (degC) of the model's (potential
      !! temperature degC, practical salinity) state, as every Roquet EOS
      !! path converts it: SR = SP·ROQ_SR_FACTOR, CT = ct_from_pt(SR, PT)
      !! (McDougall & Barker 2011). Public so the conversion the EOS
      !! actually uses can be pinned against the TEOS-10 check value.
      !$omp declare target
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are already (CT, SA) (`TS_CONS_ABS`): no SR
         !! factor, no PT->CT conversion, unit Jacobian.
      real(wp), intent(in) :: T_pt  !! Potential temperature, p_ref = 0 (degC).
      real(wp), intent(in) :: S_sp  !! Practical salinity.
      real(wp) :: ct
      if (cons) then
         ct = T_pt
      else
         ct = ct_from_pt(S_sp*ROQ_SR_FACTOR, T_pt)
      end if
   end function roquet_model_ct

   pure subroutine roquet_model_ct_derivs(T_pt, S_sp, SR, CT, dct_dpt, dct_dsr, cons)
      !! `roquet_model_ct` plus SR and the analytic dCT/dPT (1) and
      !! dCT/dSR (degC per g/kg) the Roquet points chain-rule through.
      !$omp declare target
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are already (CT, SA) (`TS_CONS_ABS`): no SR
         !! factor, no PT->CT conversion, unit Jacobian.
      real(wp), intent(in) :: T_pt  !! Potential temperature, p_ref = 0 (degC).
      real(wp), intent(in) :: S_sp  !! Practical salinity.
      real(wp), intent(out) :: SR   !! Reference Salinity (g/kg).
      real(wp), intent(out) :: CT   !! Conservative Temperature (degC).
      real(wp), intent(out) :: dct_dpt, dct_dsr
      call rdb_svd_model_ct_derivs(T_pt, S_sp, SR, CT, dct_dpt, dct_dsr, cons)
   end subroutine roquet_model_ct_derivs

   pure subroutine roquet_spv_point(T_pt, S_sp, p, sv, dsv_dt_model, dsv_ds_model, cons)
       !! Fused Roquet et al. (2015) SpV evaluation at a point, in MODEL variables (PT degC, SP PSU,
       !! p Pa): specific volume `sv` (m^3/kg) and derivatives w.r.t. the model variables
       !! (`dsv_dt_model` = dSV/dPT, `dsv_ds_model` = dSV/dSP).
       !! Convention: SR = S_sp*(35.16504/35), CT = ct_from_pt(SR, T_pt); SR stands in for SA.
       !! The SP derivative has two routes, both kept (the CT-via-SR term is ~0.5 % of dSV/dSP):
       !!
       !!   dSV/dPT = (dSV/dCT)*(dCT/dPT)
       !!   dSV/dSP = [dSV/dSA + (dSV/dCT)*(dCT/dSR)] * (35.16504/35)
       !!
       !! dCT/dPT and dCT/dSR come from `rdb_teos10_convert`; one sqrt is shared.
      !$omp declare target
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are already (CT, SA) (`TS_CONS_ABS`): no SR
         !! factor, no PT->CT conversion, unit Jacobian.
      real(wp), intent(in) :: T_pt, S_sp, p
      real(wp), intent(out) :: sv, dsv_dt_model, dsv_ds_model
      call rdb_svd_spv_point(T_pt, S_sp, p, sv, dsv_dt_model, dsv_ds_model, cons)
   end subroutine roquet_spv_point

   pure subroutine roquet_spv_ts_coeffs(T_pt, S_sp, sv0, sv1, sv2, sv3, cons)
       !! (T, S)-dependent coefficients of the Roquet et al. (2015) SpV polynomial as a polynomial
       !! in pressure (PT degC, SP PSU):
       !!
       !!   SV(p) = (sv0 + p*(sv1 + p*(sv2 + p*sv3))) + SV00p(p)
       !!
       !! `SV00p` is the (T, S)-independent reference profile. Value only, no derivatives. Split for
       !! cost: the sqrt, PT->CT and ~50-term sums depend on T and S alone, so one parcel at several
       !! pressures pays only the pressure Horner. Body is `rdb_roq_ts_coeffs` (`rdb_roquet_spv.inc`).
      !$omp declare target
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are already (CT, SA) (`TS_CONS_ABS`): no SR
         !! factor, no PT->CT conversion, unit Jacobian.
      real(wp), intent(in)  :: T_pt
         !! Potential temperature (degC).
      real(wp), intent(in)  :: S_sp
         !! Practical salinity (PSU).
      real(wp), intent(out) :: sv0
         !! Pressure-independent part, `sv_ts0 + sv_0s0` (m^3/kg).
      real(wp), intent(out) :: sv1, sv2, sv3
         !! Coefficients of `p`, `p^2`, `p^3` (Pa-powers folded in).

      call rdb_roq_ts_coeffs(T_pt, S_sp, sv0, sv1, sv2, sv3, cons)
   end subroutine roquet_spv_ts_coeffs

   pure function roquet_spv_value(T_pt, S_sp, p, cons) result(sv)
      !! VALUE-ONLY Roquet et al. (2015) specific volume (m^3/kg) at a point,
      !! model variables (PT degC, SP PSU, p Pa).  The same number as
      !! `roquet_spv_point`'s `sv` without the dSV/dT, dSV/dS and PT->CT
      !! chain-rule work that a density-only consumer (`rho_layer`,
      !! `eos_density_point`) would discard -- roughly half the arithmetic.
      !$omp declare target
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are already (CT, SA) (`TS_CONS_ABS`): no SR
         !! factor, no PT->CT conversion, unit Jacobian.
      real(wp), intent(in) :: T_pt, S_sp, p
      real(wp) :: sv

      real(wp) :: sv0, sv1, sv2, sv3

      call rdb_roq_ts_coeffs(T_pt, S_sp, sv0, sv1, sv2, sv3, cons)
      sv = rdb_roq_spv_p(sv0, sv1, sv2, sv3, p)
   end function roquet_spv_value

   pure subroutine roquet_rho_ts_coeffs(T_pt, S_sp, r0, r1, r2, r3, cons)
       !! (T, S)-dependent coefficients of the Roquet et al. (2015) in-situ DENSITY polynomial as a
       !! polynomial in pressure (model variables PT degC, SP PSU):
       !!
       !!   rho(p) = (r0 + p*(r1 + p*(r2 + p*r3))) + R00p(p)
       !!
       !! `R00p` is the (T, S)-independent reference profile. This is the value half of
       !! `roquet_rho_point`, with dS = 32 (not the SpV fit's 24) and no derivative work.
       !! The body is `rdb_roq_rho_ts_coeffs` (`rdb_roquet_rho.inc`), included by kernel modules.
      !$omp declare target
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are already (CT, SA) (`TS_CONS_ABS`): no SR
         !! factor, no PT->CT conversion, unit Jacobian.
      real(wp), intent(in)  :: T_pt
         !! Potential temperature (degC).
      real(wp), intent(in)  :: S_sp
         !! Practical salinity (PSU).
      real(wp), intent(out) :: r0
         !! Pressure-independent part, `rho_ts0 + rho_0s0` (kg/m^3).
      real(wp), intent(out) :: r1, r2, r3
         !! Coefficients of `p`, `p^2`, `p^3` (Pa-powers folded in).

      call rdb_roq_rho_ts_coeffs(T_pt, S_sp, r0, r1, r2, r3, cons)
   end subroutine roquet_rho_ts_coeffs

   pure subroutine roquet_rho_point(T_pt, S_sp, p, rho, drho_dt_model, drho_ds_model, cons)
       !! Fused Roquet et al. (2015) in-situ DENSITY evaluation at a point, in MODEL variables
       !! (PT degC, SP PSU, p Pa): density `rho` (kg/m^3) and sensitivities w.r.t. PT and SP
       !! (`drho_dt_model`, `drho_ds_model`). The polyTEOS10_55t fit (dS = 32 g/kg) is independent
       !! of,
       !! and not bit-identical to, the SpV fit (dS = 24 g/kg). Conversion chain as in
       !! `roquet_spv_point`: SR = SP*(35.16504/35), CT = ct_from_pt_derivs(SR, PT).
      !$omp declare target
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are already (CT, SA) (`TS_CONS_ABS`): no SR
         !! factor, no PT->CT conversion, unit Jacobian.
      real(wp), intent(in) :: T_pt, S_sp, p
      real(wp), intent(out) :: rho, drho_dt_model, drho_ds_model
      call rdb_svd_rho_point(T_pt, S_sp, p, rho, drho_dt_model, drho_ds_model, cons)
   end subroutine roquet_rho_point

   pure function roquet_rho_value(T_pt, S_sp, p, cons) result(rho)
       !! VALUE-ONLY Roquet et al. (2015) in-situ density (kg/m^3) at a point, model variables
       !! (PT degC, SP PSU, p Pa). Same number as `roquet_rho_point`'s `rho`, without derivative
       !! work.
       !! The body is `rdb_roq_rho_ts_coeffs` + `rdb_roq_rho_p` (`rdb_roquet_rho.inc`), included
       !! here
       !! for a local, inlinable copy.
      !$omp declare target
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are already (CT, SA) (`TS_CONS_ABS`): no SR
         !! factor, no PT->CT conversion, unit Jacobian.
      real(wp), intent(in) :: T_pt, S_sp, p
      real(wp) :: rho

      real(wp) :: r0, r1, r2, r3

      call rdb_roq_rho_ts_coeffs(T_pt, S_sp, r0, r1, r2, r3, cons)
      rho = rdb_roq_rho_p(r0, r1, r2, r3, p)
   end function roquet_rho_value

   pure subroutine eos_specvol_derivs(eos, T, S, p, dsv_dt, dsv_ds)
       !! Analytic specific-volume sensitivities dSV/dT and dSV/dS (SV = 1/rho) at a point. Needed
       !! by
       !! the EPBL energy bookkeeping and kappa-shear buoyancy: dSV/dX = -(1/rho^2) d(rho)/dX.
       !! Takes `eos_t` by value (flat POD) so the device copy is register-resident. The variant
       !! `select` is warp-uniform (one variant per run).
       !! Linear: dSV/dT = +alpha_T/rho0^2 and dSV/dS = -beta_S/rho0^2, at the reference density.
       !! Wright (1997): SV = alpha_0(T,S) + lambda(T,S)/P with P = p + p_0(T,S), so
       !!   dSV/dX = d(alpha_0)/dX + d(lambda)/dX / P - lambda * d(p_0)/dX / P^2.
       !! The `else` is unreachable by contract: `eos_validate` runs at configure, and device code
       !! cannot `error stop`.
      !$omp declare target
      type(eos_t), intent(in) :: eos
         !! Shared EOS handle (variant + scalar coeffs), by value.
      real(wp), intent(in) :: T, S
         !! In-situ temperature (degC) and salinity (PSU).
      real(wp), intent(in) :: p
         !! Pressure (Pa), hydrostatic surface-relative.
      real(wp), intent(out) :: dsv_dt
         !! dSV/dT (m^3/kg/degC); > 0 for warm-expands water.
      real(wp), intent(out) :: dsv_ds
         !! dSV/dS (m^3/kg/PSU); < 0 (salt contracts).
      call rdb_svd_eos_specvol_derivs(eos, T, S, p, dsv_dt, dsv_ds)
   end subroutine eos_specvol_derivs

   pure elemental subroutine eos_buoyancy_coeffs(eos, T, S, p, alpha_T, beta_S)
       !! Thermal-expansion and haline-contraction coefficients of the ACTIVE EOS at a point, in the
       !! dimensional convention of the `eos_t` members `alpha_T` / `beta_S`:
       !!   alpha_T = -d(rho)/dT (kg/m^3 per degC, > 0),  beta_S = +d(rho)/dS (kg/m^3 per PSU, > 0)
       !! These are NOT the fractional alpha = -(1/rho) d(rho)/dT. Expansion is state-dependent
       !! (thermobaricity), so a constant alpha is inconsistent with a nonlinear rho field.
       !! Per branch, in closed form: linear returns the handle members bit for bit (`p` ignored);
       !! Wright is the quotient rule on rho = P/D; Roquet SpV uses d(rho)/dX = -SV_X/SV^2 from the
       !! fused `roquet_spv_point`. Do not use -rho^2*dSV/dX for linear: it equals `alpha_T` only to
       !! round-off. The `else` is unreachable by contract (`eos_validate`, configure time).
      !$omp declare target
      type(eos_t), intent(in) :: eos
         !! Shared EOS handle (variant + scalar coeffs), by value.
      real(wp), intent(in) :: T, S
         !! Potential temperature (degC) and practical salinity (PSU) —
         !! the model-prognostic pair, per the `TS_POT_PRAC` convention.
      real(wp), intent(in) :: p
         !! Pressure (Pa) at which to evaluate.  Which pressure is the
         !! CONSUMER's choice and is documented at each call site: a
         !! surface buoyancy flux wants the top of the column
         !! (`multilayer_state_t%p_top` under `[ocean.psurf] in_eos`,
         !! else `eos%p_ref`); an interior-interface closure wants the
         !! true in-situ hydrostatic pressure there.  Never a
         !! horizontally-varying value fed back into `ms%rho_layer` —
         !! see the `p_top` seam contract on `multilayer_state_t%p_top`.
      real(wp), intent(out) :: alpha_T
         !! −∂ρ/∂T (kg/m³ per degC).
      real(wp), intent(out) :: beta_S
         !! +∂ρ/∂S (kg/m³ per PSU).

      real(wp) :: T_sq, alpha_0, p_0, lambda, big_p, denom, inv_d2
      real(wp) :: dp0_dt, dlam_dt, dp0_ds, dlam_ds
      real(wp) :: sv_roq, dsv_dt_roq, dsv_ds_roq, inv_sv2
      real(wp) :: rho_roq, drho_dt_roq, drho_ds_roq

      if (eos%variant == EOS_VARIANT_ROQUET_SPV) then
         call roquet_spv_point(T, S, p, sv_roq, dsv_dt_roq, dsv_ds_roq, eos%ts_convention == TS_CONS_ABS)
         inv_sv2 = 1.0_wp/(sv_roq*sv_roq)
         alpha_T = dsv_dt_roq*inv_sv2
         beta_S = -dsv_ds_roq*inv_sv2
      else if (eos%variant == EOS_VARIANT_ROQUET_RHO) then
         ! alpha_T = -d(rho)/dT, beta_S = +d(rho)/dS, direct from the
         ! density-form point routine (no SV round-trip needed).
         call roquet_rho_point(T, S, p, rho_roq, drho_dt_roq, drho_ds_roq, eos%ts_convention == TS_CONS_ABS)
         alpha_T = -drho_dt_roq
         beta_S = drho_ds_roq
      else if (eos%variant == EOS_VARIANT_WRIGHT_97) then
         T_sq = T*T
         alpha_0 = WRIGHT_A0 + WRIGHT_A1*T + WRIGHT_A2*S
         p_0 = WRIGHT_B0 + WRIGHT_B1*T + WRIGHT_B2*T_sq + WRIGHT_B3*T_sq*T + &
               WRIGHT_B4*S + WRIGHT_B5*S*T
         lambda = WRIGHT_C0 + WRIGHT_C1*T + WRIGHT_C2*T_sq + WRIGHT_C3*T_sq*T + &
                  WRIGHT_C4*S + WRIGHT_C5*S*T
         dp0_dt = WRIGHT_B1 + 2.0_wp*WRIGHT_B2*T + 3.0_wp*WRIGHT_B3*T_sq + &
                  WRIGHT_B5*S
         dlam_dt = WRIGHT_C1 + 2.0_wp*WRIGHT_C2*T + 3.0_wp*WRIGHT_C3*T_sq + &
                   WRIGHT_C5*S
         dp0_ds = WRIGHT_B4 + WRIGHT_B5*T
         dlam_ds = WRIGHT_C4 + WRIGHT_C5*T
         big_p = p + p_0
         denom = lambda + alpha_0*big_p
         inv_d2 = 1.0_wp/(denom*denom)
         alpha_T = -(dp0_dt*denom &
                     - big_p*(dlam_dt + WRIGHT_A1*big_p + alpha_0*dp0_dt))*inv_d2
         beta_S = (dp0_ds*denom &
                   - big_p*(dlam_ds + WRIGHT_A2*big_p + alpha_0*dp0_ds))*inv_d2
      else
         alpha_T = eos%alpha_T
         beta_S = eos%beta_S
      end if
   end subroutine eos_buoyancy_coeffs

   pure elemental subroutine eos_density_derivs(eos, T, S, p, drho_dt, drho_ds)
       !! Density sensitivities d(rho)/dT and d(rho)/dS of the ACTIVE EOS at a point: the signed
       !! twin
       !! of `eos_buoyancy_coeffs`. d(rho)/dT = -alpha_T, d(rho)/dS = +beta_S. Negation is exact in
       !! IEEE-754, so this is never a second EOS evaluation. Prefer it for density gradients.
       !! `eos_specvol_derivs` stays the entry point for consumers working in specific volume.
      !$omp declare target
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: T, S
      real(wp), intent(in) :: p
      real(wp), intent(out) :: drho_dt
         !! ∂ρ/∂T (kg/m³ per degC).
      real(wp), intent(out) :: drho_ds
         !! ∂ρ/∂S (kg/m³ per PSU).

      real(wp) :: alpha_T, beta_S

      call eos_buoyancy_coeffs(eos, T, S, p, alpha_T, beta_S)
      drho_dt = -alpha_T
      drho_ds = beta_S
   end subroutine eos_density_derivs

   pure function eos_density_point(eos, T, S, p) result(rho)
      !! Scalar density evaluation at a point — the same formulas the
      !! 3D `eos_*_impl` kernels apply, exposed for finite-difference
      !! verification of `eos_specvol_derivs` and for host-side
      !! diagnostics.  Takes the shared `eos_t` handle by value.
      !! The `else` is unreachable-by-contract (see
      !! `eos_validate`).
      !$omp declare target
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: T, S, p
      real(wp) :: rho

      real(wp) :: T_sq, alpha_0, p_0, lambda, p_plus_p0

      if (eos%variant == EOS_VARIANT_ROQUET_SPV) then
         ! Value-only: no discarded derivative work.
         rho = 1.0_wp/roquet_spv_value(T, S, p, eos%ts_convention == TS_CONS_ABS)
      else if (eos%variant == EOS_VARIANT_ROQUET_RHO) then
         rho = roquet_rho_value(T, S, p, eos%ts_convention == TS_CONS_ABS)
      else if (eos%variant == EOS_VARIANT_WRIGHT_97) then
         T_sq = T*T
         alpha_0 = WRIGHT_A0 + WRIGHT_A1*T + WRIGHT_A2*S
         p_0 = WRIGHT_B0 + WRIGHT_B1*T + WRIGHT_B2*T_sq + WRIGHT_B3*T_sq*T + &
               WRIGHT_B4*S + WRIGHT_B5*S*T
         lambda = WRIGHT_C0 + WRIGHT_C1*T + WRIGHT_C2*T_sq + WRIGHT_C3*T_sq*T + &
                  WRIGHT_C4*S + WRIGHT_C5*S*T
         p_plus_p0 = p + p_0
         rho = p_plus_p0/(lambda + alpha_0*p_plus_p0)
      else
         rho = eos%rho0 + eos%beta_S*(S - eos%S_ref) - eos%alpha_T*(T - eos%T_ref)
      end if
   end function eos_density_point

   pure subroutine eos_density_specvol_derivs(eos, T, S, p, rho, dsv_dt, dsv_ds)
      !! `eos_density_point` AND `eos_specvol_derivs` at the same point from
      !! ONE evaluation of the active EOS.  The isopycnal-slope and Redi
      !! builders need both (`drho/dX = -rho^2 * dSV/dX`, locally
      !! referenced); calling the two routines separately evaluated the EOS
      !! twice -- under Roquet, two full `roquet_spv_point` calls, the first
      !! of which threw its derivatives away.  Each branch uses the same
      !! expressions as the two routines it fuses, so `rho`, `dsv_dt` and
      !! `dsv_ds` are the numbers they return.
      !$omp declare target
      type(eos_t), intent(in) :: eos
         !! Shared EOS handle (variant + scalar coeffs), by value.
      real(wp), intent(in) :: T, S
         !! Potential temperature (degC) and practical salinity (PSU).
      real(wp), intent(in) :: p
         !! Pressure (Pa).
      real(wp), intent(out) :: rho
         !! In-situ density (kg/m^3), as `eos_density_point`.
      real(wp), intent(out) :: dsv_dt, dsv_ds
         !! dSV/dT, dSV/dS, as `eos_specvol_derivs`.

      real(wp) :: T_sq, alpha_0, p_0, lambda, p_plus_p0, inv_p, inv_p2
      real(wp) :: dp0_dt, dlam_dt, dp0_ds, dlam_ds
      real(wp) :: sv_roq
      real(wp) :: drho_dt_roq, drho_ds_roq, inv_rho2

      if (eos%variant == EOS_VARIANT_ROQUET_SPV) then
         call roquet_spv_point(T, S, p, sv_roq, dsv_dt, dsv_ds, eos%ts_convention == TS_CONS_ABS)
         rho = 1.0_wp/sv_roq
      else if (eos%variant == EOS_VARIANT_ROQUET_RHO) then
         call roquet_rho_point(T, S, p, rho, drho_dt_roq, drho_ds_roq, eos%ts_convention == TS_CONS_ABS)
         inv_rho2 = 1.0_wp/(rho*rho)
         dsv_dt = -drho_dt_roq*inv_rho2
         dsv_ds = -drho_ds_roq*inv_rho2
      else if (eos%variant == EOS_VARIANT_WRIGHT_97) then
         T_sq = T*T
         alpha_0 = WRIGHT_A0 + WRIGHT_A1*T + WRIGHT_A2*S
         p_0 = WRIGHT_B0 + WRIGHT_B1*T + WRIGHT_B2*T_sq + WRIGHT_B3*T_sq*T + &
               WRIGHT_B4*S + WRIGHT_B5*S*T
         lambda = WRIGHT_C0 + WRIGHT_C1*T + WRIGHT_C2*T_sq + WRIGHT_C3*T_sq*T + &
                  WRIGHT_C4*S + WRIGHT_C5*S*T
         p_plus_p0 = p + p_0
         rho = p_plus_p0/(lambda + alpha_0*p_plus_p0)
         dp0_dt = WRIGHT_B1 + 2.0_wp*WRIGHT_B2*T + 3.0_wp*WRIGHT_B3*T_sq + &
                  WRIGHT_B5*S
         dlam_dt = WRIGHT_C1 + 2.0_wp*WRIGHT_C2*T + 3.0_wp*WRIGHT_C3*T_sq + &
                   WRIGHT_C5*S
         dp0_ds = WRIGHT_B4 + WRIGHT_B5*T
         dlam_ds = WRIGHT_C4 + WRIGHT_C5*T
         inv_p = 1.0_wp/p_plus_p0
         inv_p2 = inv_p*inv_p
         dsv_dt = WRIGHT_A1 + dlam_dt*inv_p - lambda*dp0_dt*inv_p2
         dsv_ds = WRIGHT_A2 + dlam_ds*inv_p - lambda*dp0_ds*inv_p2
      else
         rho = eos%rho0 + eos%beta_S*(S - eos%S_ref) - eos%alpha_T*(T - eos%T_ref)
         dsv_dt = eos%alpha_T/(eos%rho0*eos%rho0)
         dsv_ds = -eos%beta_S/(eos%rho0*eos%rho0)
      end if
   end subroutine eos_density_specvol_derivs

   pure elemental function eos_freezing_point(eos, S, p) result(T_f)
       !! Seawater freezing point T_f (degC) at salinity `S` and pressure `p`. Point function,
       !! device-callable, `elemental`.
       !! Linear: T_f = lambda1*S + lambda2 + lambda3*p; coefficients on the handle, chosen by
       !! `[ocean.eos] tfreeze_set` ("seaice" default, SIS2/MOM6; "isomip", Asay-Davis et al. 2016).
       !! Linear for every variant unless `tfreeze_form` is set (MOM6 parity). `tfreeze_form =
       !! "teos_poly"` instead gives the TEOS-10 polynomial (manual sec. 3.33) as Conservative
       !! Temperature, which needs `ts_convention = "cons_abs"`.
       !! Keep `(lambda1*S) + (lambda3*p)` grouped and lambda2 last, for bit-identity.
       !! Signed zero: `+0.0` at S = p = 0 where the legacy form gave `-0.0`; no consumer branches
       !! on it.
      !$omp declare target
      type(eos_t), intent(in) :: eos
         !! Shared EOS handle, by value — carries the liquidus
         !! coefficient set (`tfr_s`/`tfr_0`/`tfr_p`) written at configure
         !! by `eos_apply_tfreeze_set` and the selected liquidus form.
      real(wp), intent(in) :: S
         !! Salinity (PSU / g/kg).
      real(wp), intent(in) :: p
         !! Pressure (Pa).
      real(wp) :: T_f

      if (eos%tfreeze_form == TFREEZE_FORM_TEOS_POLY) then
         ! TEOS-10 polynomial: S is SA (g/kg), result is CT.  The
         ! polynomial wants sea pressure in dbar; callers pass Pa.
         T_f = ct_freezing_poly(S, p*1.0e-4_wp, eos%tfreeze_sat_frac)
      else
         T_f = (eos%tfr_s*S + eos%tfr_p*p) + eos%tfr_0
      end if
   end function eos_freezing_point

#include "rdb_roquet_spv.inc"
#include "rdb_roquet_rho.inc"
#include "rdb_teos10_ct.inc"
#include "rdb_eos_specvol_derivs.inc"

end module rdb_eos
