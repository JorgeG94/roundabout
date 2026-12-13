! -*- f90 -*-  (vim: set ft=fortran: )
!
! rdb_roquet_spv.inc -- the VALUE of the Roquet et al. (2015) specific-volume polynomial, split
! into its (T, S) part and its pressure part, as inlinable bodies.
!
! `#include` in the `contains` section of any module evaluating Roquet SpV inside a
! `do concurrent` kernel.  `rdb_eos` includes it (`roquet_spv_ts_coeffs` / `roquet_spv_value` are
! these bodies), as do the FV-MOM6 in-situ PGF kernels (`rdb_ocean_pressure_force`), whose
! vertical Boole rules evaluate one parcel at five pressures.  A module-local copy is used
! because the out-of-line `rdb_eos` routine was not inlined across the module boundary on
! nvfortran (a real `call` in the PTX).
!
!   SV(T, S, p) = (sv0 + p*(sv1 + p*(sv2 + p*sv3))) + SV00p(p),
!   SV00p(p)    = p*(ROQ_V00 + p*(ROQ_V01 + ... + p*ROQ_V05)),
!
! `sv0..sv3` from `rdb_roq_ts_coeffs` (model variables: potential temperature degC, practical
! salinity PSU -> SR -> CT inside), `SV(p)` from `rdb_roq_spv_p`.  Term for term the value half
! of `rdb_eos`'s `roquet_spv_point`, so the pair reproduces its `sv` exactly.
!
! The consuming module must already `use rdb_constants, only: wp` and have the coefficient
! table in scope: `rdb_eos` declares it; other consumers import from it the `SPV*` coefficients
! plus `ROQ_CP0, ROQ_CT_SFAC, ROQ_R1_S0, ROQ_RDELTAS, ROQ_SR_FACTOR` and `ROQ_V00 .. ROQ_V05`.
! Everything here is `pure` and device-callable.  Do NOT add state, logging, or anything impure.
!
! The PT->CT surface polynomial `rdb_roq_ct_of` is ONE of THREE copies of the same TEOS-10
! polynomial; the others are `rdb_ct_from_pt` and `rdb_ct_from_pt_derivs` in `rdb_teos10_ct.inc`
! (`rdb_teos10_convert`'s `ct_from_pt` / `ct_from_pt_derivs` are thin wrappers over them, and
! `rdb_eos_specvol_derivs.inc`'s Roquet points call them).  Change one, change all three:
! `test_ocean_eos_roquet :: roquet_3d_fill_matches_point` ties this copy to the point routine
! (1e-9) and `roquet_model_ct_pins_gsw` ties that to TEOS-10.  `rdb_roq_ts_coeffs` and
! `rdb_roquet_rho.inc`'s `rdb_roq_rho_ts_coeffs` (dS = 32 instead of 24) both call
! `rdb_roq_ct_of`, so a consumer of the density inc must `#include` this SpV inc FIRST in the
! same module `contains`.

   pure function rdb_roq_ct_of(t_roq, s_roq, cons_roq) result(ct_roq)
      !$acc routine seq
      !! CT = ct_from_pt(SR, PT), the GSW surface polynomial (McDougall & Barker 2011; GSW
      !! `gsw_ct_from_pt`), same nesting as `rdb_teos10_ct.inc`'s `rdb_ct_from_pt`.  Kept as an
      !! inline module-local copy (a cross-module call would not inline; see file header).
      !! Shared by `rdb_roq_ts_coeffs` (dS = 24) and `rdb_roq_rho_ts_coeffs` (dS = 32): the
      !! conversion does not depend on the dS offset the caller folds into `zs` afterwards.
      real(wp), intent(in)  :: t_roq
         !! Potential temperature (degC).
      real(wp), intent(in)  :: s_roq
         !! Practical salinity (PSU).
      logical, intent(in)   :: cons_roq
         !! `.true.` = `t_roq` already IS Conservative Temperature
         !! (`TS_CONS_ABS`): returned unchanged, no conversion.
      real(wp) :: ct_roq
         !! Conservative Temperature (degC).

      real(wp) :: x2_roq, xx_roq, yy_roq, hh_roq

      if (cons_roq) then
         ct_roq = t_roq
         return
      end if
      x2_roq = max(ROQ_CT_SFAC*(s_roq*ROQ_SR_FACTOR), 1.0e-20_wp)
      xx_roq = sqrt(x2_roq)
      yy_roq = t_roq*0.025_wp
      hh_roq = 61.01362420681071_wp &
               + yy_roq*(168776.46138048015_wp &
                         + yy_roq*(-2735.2785605119625_wp &
                                   + yy_roq*(2574.2164453821433_wp &
                                             + yy_roq*(-1536.6644434977543_wp &
                                                       + yy_roq*(545.7340497931629_wp &
                                                                 + (-50.91091728474331_wp - 18.30489878927802_wp*yy_roq)*yy_roq))))) &
               + x2_roq*(268.5520265845071_wp &
                         + yy_roq*(-12019.028203559312_wp &
                                   + yy_roq*(3734.858026725145_wp &
                                             + yy_roq*(-2046.7671145057618_wp &
                                                       + yy_roq*(465.28655623826234_wp &
                                                                 + (-0.6370820302376359_wp - 10.650848542359153_wp*yy_roq)*yy_roq)))) &
                         + xx_roq*(937.2099110620707_wp &
                                   + yy_roq*(588.1802812170108_wp &
                                             + yy_roq*(248.39476522971285_wp &
                                                       + (-3.871557904936333_wp - 2.6268019854268356_wp*yy_roq)*yy_roq)) &
                                   + xx_roq*(-1687.914374187449_wp &
                                             + xx_roq*(246.9598888781377_wp &
                                                       + xx_roq*(123.59576582457964_wp - 48.5891069025409_wp*xx_roq)) &
                                             + yy_roq*(936.3206544460336_wp &
                                                       + yy_roq*(-942.7827304544439_wp &
                                                                 + yy_roq*(369.4389437509002_wp &
                                                                           + (-33.83664947895248_wp - 9.987880382780322_wp*yy_roq)*yy_roq))))))
      ct_roq = hh_roq/ROQ_CP0
   end function rdb_roq_ct_of

   pure subroutine rdb_roq_ts_coeffs(t_roq, s_roq, sv0_roq, sv1_roq, sv2_roq, sv3_roq, cons_roq)
      !$acc routine seq
      logical, intent(in)   :: cons_roq
         !! `.true.` = (T, S) are already (CT, SA) (`TS_CONS_ABS`): no SR
         !! factor, no PT->CT conversion.
      !! The (T, S)-dependent coefficients of the Roquet SpV polynomial viewed as a polynomial in
      !! PRESSURE.  The expensive part (two sqrt, the degree-7 PT->CT polynomial, the ~50-term
      !! (zs, zt) sums) is here; a caller evaluating ONE parcel at several pressures pays it once,
      !! then `rdb_roq_spv_p` per pressure.
      real(wp), intent(in)  :: t_roq
         !! Potential temperature (degC).
      real(wp), intent(in)  :: s_roq
         !! Practical salinity (PSU).
      real(wp), intent(out) :: sv0_roq
         !! Pressure-independent part, `sv_ts0 + sv_0s0` (m^3/kg).
      real(wp), intent(out) :: sv1_roq, sv2_roq, sv3_roq
         !! Coefficients of `p`, `p^2`, `p^3` (Pa-powers folded in).

      real(wp) :: zt_roq, zs_roq
      real(wp) :: svts0_roq, sv0s0_roq

      ! CT, through the one shared helper (`rdb_roq_ct_of` above).
      zt_roq = rdb_roq_ct_of(t_roq, s_roq, cons_roq)
      ! Branch, not `merge`: the pot_prac line must stay textually the same expression so the
      ! compiler contracts it identically (a `merge`d SR broke the s*F + delta FMA on the GPU).
      if (cons_roq) then
         zs_roq = sqrt(abs(s_roq + ROQ_RDELTAS)*ROQ_R1_S0)
      else
         zs_roq = sqrt(abs(s_roq*ROQ_SR_FACTOR + ROQ_RDELTAS)*ROQ_R1_S0)
      end if

      sv3_roq = SPV003 + (zs_roq*SPV103 + zt_roq*SPV013)
      sv2_roq = SPV002 + (zs_roq*(SPV102 + zs_roq*SPV202) &
                          + zt_roq*(SPV012 + (zs_roq*SPV112 + zt_roq*SPV022)))
      sv1_roq = SPV001 + (zs_roq*(SPV101 + zs_roq*(SPV201 + zs_roq*(SPV301 + zs_roq*SPV401))) &
                          + zt_roq*(SPV011 + (zs_roq*(SPV111 + zs_roq*(SPV211 + zs_roq*SPV311)) &
                                              + zt_roq*(SPV021 + (zs_roq*(SPV121 + zs_roq*SPV221) &
                                                                  + zt_roq*(SPV031 + (zs_roq*SPV131 &
                                                                                      + zt_roq*SPV041)))))))
      svts0_roq = zt_roq*(SPV010 &
                          + (zs_roq*(SPV110 + zs_roq*(SPV210 + zs_roq*(SPV310 + zs_roq*(SPV410 + zs_roq*SPV510)))) &
                             + zt_roq*(SPV020 + (zs_roq*(SPV120 + zs_roq*(SPV220 + zs_roq*(SPV320 + zs_roq*SPV420))) &
                                                 + zt_roq*(SPV030 + (zs_roq*(SPV130 + zs_roq*(SPV230 + zs_roq*SPV330)) &
                                                                     + zt_roq*(SPV040 + (zs_roq*(SPV140 + zs_roq*SPV240) &
                                                                                         + zt_roq*(SPV050 &
                                                                                                   + (zs_roq*SPV150 &
                                                                                                      + zt_roq*SPV060))))))))))
      sv0s0_roq = SPV000 + zs_roq*(SPV100 + zs_roq*(SPV200 + zs_roq*(SPV300 + zs_roq*(SPV400 &
                                                                                      + zs_roq*(SPV500 + zs_roq*SPV600)))))
      sv0_roq = svts0_roq + sv0s0_roq
   end subroutine rdb_roq_ts_coeffs

   pure function rdb_roq_spv_p(sv0_roq, sv1_roq, sv2_roq, sv3_roq, p_roq) result(sv_roq)
      !$acc routine seq
      !! Roquet specific volume (m^3/kg) at pressure `p_roq` (Pa) of the parcel whose (T, S)
      !! coefficients `rdb_roq_ts_coeffs` returned: the degree-3 pressure polynomial plus the
      !! (T, S)-independent degree-6 reference profile `SV00p`.
      real(wp), intent(in) :: sv0_roq, sv1_roq, sv2_roq, sv3_roq
         !! `rdb_roq_ts_coeffs` results.
      real(wp), intent(in) :: p_roq
         !! Pressure (Pa).
      real(wp) :: sv_roq

      sv_roq = (sv0_roq + p_roq*(sv1_roq + p_roq*(sv2_roq + p_roq*sv3_roq))) &
               + p_roq*(ROQ_V00 + p_roq*(ROQ_V01 + p_roq*(ROQ_V02 + p_roq*(ROQ_V03 &
                                                                        + p_roq*(ROQ_V04 + p_roq*ROQ_V05)))))
   end function rdb_roq_spv_p
