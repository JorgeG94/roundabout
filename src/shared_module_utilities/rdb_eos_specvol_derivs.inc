! -*- f90 -*-  (vim: set ft=fortran: )
!
! rdb_eos_specvol_derivs.inc -- the specific-volume sensitivities dSV/dT and dSV/dS of the
! active equation of state at a point (`rdb_eos :: eos_specvol_derivs`) and the fused Roquet
! points it dispatches to, as inlinable bodies.
!
! `#include` in the `contains` section of a module that evaluates them inside a `do concurrent`
! kernel, AFTER `#include "rdb_teos10_ct.inc"` (the Roquet points call
! `rdb_ct_from_pt_derivs`).  `rdb_eos` includes it (`eos_specvol_derivs`,
! `roquet_model_ct_derivs`, `roquet_spv_point` and `roquet_rho_point` are thin wrappers over
! these bodies), as does the kappa-shear column solve (`rdb_ocean_kappa_shear`), which calls it
! at every interface of every column.  Measured there (nvfortran, V100, benchmark_ale_large):
! the out-of-line `rdb_eos` routine and the `rdb_teos10_convert` call under it stayed real device
! calls with stack frames, ~11 % of the kernel's stall samples.
!
! The consuming module must already have in scope: `wp`; `eos_t`, `EOS_VARIANT_ROQUET_SPV`,
! `EOS_VARIANT_ROQUET_RHO`, `EOS_VARIANT_WRIGHT_97`, `TS_CONS_ABS`, `WRIGHT_A1`, `WRIGHT_A2`,
! `WRIGHT_B0 .. WRIGHT_B5`, `WRIGHT_C0 .. WRIGHT_C5`; the Roquet SpV table `SPV*` with its
! derivative tables `ALP*` and `BET*`; the density table `RHO*` with `RALP*` and `RBET*`;
! `ROQ_V00 .. ROQ_V05`, `ROQ_RHO_R00 .. ROQ_RHO_R05`, `ROQ_RDELTAS`, `ROQ_RHO_RDELTAS`,
! `ROQ_R1_S0`, `ROQ_SR_FACTOR` (all from `rdb_eos`); and `rdb_teos10_ct.inc`.  Everything here
! is `pure` and device-callable.  Do NOT add state, logging, or anything impure.

   pure subroutine rdb_svd_model_ct_derivs(T_pt_svd, S_sp_svd, SR_svd, CT_svd, dct_dpt_svd, dct_dsr_svd, cons_svd)
      !$acc routine seq
      logical, intent(in) :: cons_svd
      real(wp), intent(in) :: T_pt_svd  !! Potential temperature, p_ref = 0 (degC).
      real(wp), intent(in) :: S_sp_svd  !! Practical salinity.
      real(wp), intent(out) :: SR_svd   !! Reference Salinity (g/kg).
      real(wp), intent(out) :: CT_svd   !! Conservative Temperature (degC).
      real(wp), intent(out) :: dct_dpt_svd, dct_dsr_svd
      if (cons_svd) then
         SR_svd = S_sp_svd
         CT_svd = T_pt_svd
         dct_dpt_svd = 1.0_wp
         dct_dsr_svd = 0.0_wp
      else
         SR_svd = S_sp_svd*ROQ_SR_FACTOR
         call rdb_ct_from_pt_derivs(SR_svd, T_pt_svd, CT_svd, dct_dpt_svd, dct_dsr_svd)
      end if
   end subroutine rdb_svd_model_ct_derivs

   pure subroutine rdb_svd_spv_point(T_pt_svd, S_sp_svd, p_svd, sv_svd, dsv_dt_model_svd, dsv_ds_model_svd, cons_svd)
      !$acc routine seq
      logical, intent(in) :: cons_svd
      real(wp), intent(in) :: T_pt_svd, S_sp_svd, p_svd
      real(wp), intent(out) :: sv_svd, dsv_dt_model_svd, dsv_ds_model_svd

      real(wp) :: SR_svd, CT_svd, dct_dpt_svd, dct_dsr_svd
      real(wp) :: zt_svd, zs_svd, zp_svd
      real(wp) :: sv_ts0_svd, sv_ts1_svd, sv_ts2_svd, sv_ts3_svd, sv_0s0_svd, sv_00p_svd
      real(wp) :: dvdzt0_svd, dvdzt1_svd, dvdzt2_svd, dvdzt3_svd, dsv_dct_svd
      real(wp) :: dvdzs0_svd, dvdzs1_svd, dvdzs2_svd, dvdzs3_svd, dsv_dsa_svd

      ! SR and CT = ct_from_pt(SR, PT) + analytic dCT/dPT, dCT/dSR, through
      ! the one conversion both Roquet points share. The module floors its
      ! internal x2 at a tiny positive so dct_dsr never hits 0/0 at SP=0
      ! (fresh water) -- bit-identical for any real-ocean salinity.
      call rdb_svd_model_ct_derivs(T_pt_svd, S_sp_svd, SR_svd, CT_svd, dct_dpt_svd, dct_dsr_svd, cons_svd)

      zt_svd = CT_svd
      if (cons_svd) then
         zs_svd = sqrt(abs(S_sp_svd + ROQ_RDELTAS)*ROQ_R1_S0)
      else
         zs_svd = sqrt(abs(S_sp_svd*ROQ_SR_FACTOR + ROQ_RDELTAS)*ROQ_R1_S0)
      end if
      zp_svd = p_svd

      ! --- specific volume SV(zs, zt, zp) ---
      sv_ts3_svd = SPV003 + (zs_svd*SPV103 + zt_svd*SPV013)
      sv_ts2_svd = SPV002 + (zs_svd*(SPV102 + zs_svd*SPV202) &
                         + zt_svd*(SPV012 + (zs_svd*SPV112 + zt_svd*SPV022)))
      sv_ts1_svd = SPV001 + (zs_svd*(SPV101 + zs_svd*(SPV201 + zs_svd*(SPV301 + zs_svd*SPV401))) &
                         + zt_svd*(SPV011 + (zs_svd*(SPV111 + zs_svd*(SPV211 + zs_svd*SPV311)) &
                                         + zt_svd*(SPV021 + (zs_svd*(SPV121 + zs_svd*SPV221) &
                                                         + zt_svd*(SPV031 + (zs_svd*SPV131 + zt_svd*SPV041)))))))
      sv_ts0_svd = zt_svd*(SPV010 &
                   + (zs_svd*(SPV110 + zs_svd*(SPV210 + zs_svd*(SPV310 + zs_svd*(SPV410 + zs_svd*SPV510)))) &
                      + zt_svd*(SPV020 + (zs_svd*(SPV120 + zs_svd*(SPV220 + zs_svd*(SPV320 + zs_svd*SPV420))) &
                                      + zt_svd*(SPV030 + (zs_svd*(SPV130 + zs_svd*(SPV230 + zs_svd*SPV330)) &
                                                      + zt_svd*(SPV040 + (zs_svd*(SPV140 + zs_svd*SPV240) &
                                                                      + zt_svd*(SPV050 + (zs_svd*SPV150 + zt_svd*SPV060))))))))))
      sv_0s0_svd = SPV000 + zs_svd*(SPV100 + zs_svd*(SPV200 + zs_svd*(SPV300 + zs_svd*(SPV400 &
                                                                   + zs_svd*(SPV500 + zs_svd*SPV600)))))
      sv_00p_svd = zp_svd*(ROQ_V00 + zp_svd*(ROQ_V01 + zp_svd*(ROQ_V02 + zp_svd*(ROQ_V03 &
                                                             + zp_svd*(ROQ_V04 + zp_svd*ROQ_V05)))))
      sv_svd = ((sv_ts0_svd + sv_0s0_svd) + zp_svd*(sv_ts1_svd + zp_svd*(sv_ts2_svd + zp_svd*sv_ts3_svd))) + sv_00p_svd

      ! --- dSV/dCT ---
      dvdzt3_svd = ALP003
      dvdzt2_svd = ALP002 + (zs_svd*ALP102 + zt_svd*ALP012)
      dvdzt1_svd = ALP001 + (zs_svd*(ALP101 + zs_svd*(ALP201 + zs_svd*ALP301)) &
                         + zt_svd*(ALP011 + (zs_svd*(ALP111 + zs_svd*ALP211) &
                                         + zt_svd*(ALP021 + (zs_svd*ALP121 + zt_svd*ALP031)))))
      dvdzt0_svd = ALP000 + (zs_svd*(ALP100 + zs_svd*(ALP200 + zs_svd*(ALP300 + zs_svd*(ALP400 + zs_svd*ALP500)))) &
                         + zt_svd*(ALP010 + (zs_svd*(ALP110 + zs_svd*(ALP210 + zs_svd*(ALP310 + zs_svd*ALP410))) &
                                         + zt_svd*(ALP020 + (zs_svd*(ALP120 + zs_svd*(ALP220 + zs_svd*ALP320)) &
                                                         + zt_svd*(ALP030 + (zt_svd*(ALP040 + (zs_svd*ALP140 + zt_svd*ALP050)) &
                                                                         + zs_svd*(ALP130 + zs_svd*ALP230))))))))
      dsv_dct_svd = dvdzt0_svd + zp_svd*(dvdzt1_svd + zp_svd*(dvdzt2_svd + zp_svd*dvdzt3_svd))

      ! --- dSV/dSA (per-coef 0.5*r1_S0 folded into BET; residual /zs here) ---
      dvdzs3_svd = BET003
      dvdzs2_svd = BET002 + (zs_svd*BET102 + zt_svd*BET012)
      dvdzs1_svd = BET001 + (zs_svd*(BET101 + zs_svd*(BET201 + zs_svd*BET301)) &
                         + zt_svd*(BET011 + (zs_svd*(BET111 + zs_svd*BET211) &
                                         + zt_svd*(BET021 + (zs_svd*BET121 + zt_svd*BET031)))))
      dvdzs0_svd = BET000 + (zs_svd*(BET100 + zs_svd*(BET200 + zs_svd*(BET300 + zs_svd*(BET400 + zs_svd*BET500)))) &
                         + zt_svd*(BET010 + (zs_svd*(BET110 + zs_svd*(BET210 + zs_svd*(BET310 + zs_svd*BET410))) &
                                         + zt_svd*(BET020 + (zs_svd*(BET120 + zs_svd*(BET220 + zs_svd*BET320)) &
                                                         + zt_svd*(BET030 + (zt_svd*(BET040 + (zs_svd*BET140 + zt_svd*BET050)) &
                                                                         + zs_svd*(BET130 + zs_svd*BET230))))))))
      dsv_dsa_svd = (dvdzs0_svd + zp_svd*(dvdzs1_svd + zp_svd*(dvdzs2_svd + zp_svd*dvdzs3_svd)))/zs_svd

      ! Chain rule to the model variables (PT, SP).  The SP route includes
      ! the CT-via-SR coupling (CT depends on SR = SP·factor).
      dsv_dt_model_svd = dsv_dct_svd*dct_dpt_svd
      if (cons_svd) then
         dsv_ds_model_svd = dsv_dsa_svd + dsv_dct_svd*dct_dsr_svd
      else
         dsv_ds_model_svd = (dsv_dsa_svd + dsv_dct_svd*dct_dsr_svd)*ROQ_SR_FACTOR
      end if
   end subroutine rdb_svd_spv_point

   pure subroutine rdb_svd_rho_point(T_pt_svd, S_sp_svd, p_svd, rho_svd, drho_dt_model_svd, drho_ds_model_svd, cons_svd)
      !$acc routine seq
      logical, intent(in) :: cons_svd
      real(wp), intent(in) :: T_pt_svd, S_sp_svd, p_svd
      real(wp), intent(out) :: rho_svd, drho_dt_model_svd, drho_ds_model_svd

      real(wp) :: SR_svd, CT_svd, dct_dpt_svd, dct_dsr_svd
      real(wp) :: zt_svd, zs_svd, zp_svd
      real(wp) :: rho_ts0_svd, rho_ts1_svd, rho_ts2_svd, rho_ts3_svd, rho_0s0_svd, rho_00p_svd
      real(wp) :: drdzt0_svd, drdzt1_svd, drdzt2_svd, drdzt3_svd, drho_dct_svd
      real(wp) :: drdzs0_svd, drdzs1_svd, drdzs2_svd, drdzs3_svd, drho_dsa_svd

      ! Same shared conversion as `roquet_spv_point`.
      call rdb_svd_model_ct_derivs(T_pt_svd, S_sp_svd, SR_svd, CT_svd, dct_dpt_svd, dct_dsr_svd, cons_svd)

      zt_svd = CT_svd
      zs_svd = sqrt(abs(SR_svd + ROQ_RHO_RDELTAS)*ROQ_R1_S0)
      zp_svd = p_svd

      ! --- density RHO(zs, zt, zp) ---
      rho_ts3_svd = RHO003 + (zs_svd*RHO103 + zt_svd*RHO013)
      rho_ts2_svd = RHO002 + (zs_svd*(RHO102 + zs_svd*RHO202) &
                          + zt_svd*(RHO012 + (zs_svd*RHO112 + zt_svd*RHO022)))
      rho_ts1_svd = RHO001 + (zs_svd*(RHO101 + zs_svd*(RHO201 + zs_svd*(RHO301 + zs_svd*RHO401))) &
                          + zt_svd*(RHO011 + (zs_svd*(RHO111 + zs_svd*(RHO211 + zs_svd*RHO311)) &
                                          + zt_svd*(RHO021 + (zs_svd*(RHO121 + zs_svd*RHO221) &
                                                          + zt_svd*(RHO031 + (zs_svd*RHO131 + zt_svd*RHO041)))))))
      rho_ts0_svd = zt_svd*(RHO010 &
                    + (zs_svd*(RHO110 + zs_svd*(RHO210 + zs_svd*(RHO310 + zs_svd*(RHO410 + zs_svd*RHO510)))) &
                       + zt_svd*(RHO020 + (zs_svd*(RHO120 + zs_svd*(RHO220 + zs_svd*(RHO320 + zs_svd*RHO420))) &
                                       + zt_svd*(RHO030 + (zs_svd*(RHO130 + zs_svd*(RHO230 + zs_svd*RHO330)) &
                                                       + zt_svd*(RHO040 + (zs_svd*(RHO140 + zs_svd*RHO240) &
                                                                       + zt_svd*(RHO050 + (zs_svd*RHO150 + zt_svd*RHO060))))))))))
      rho_0s0_svd = RHO000 + zs_svd*(RHO100 + zs_svd*(RHO200 + zs_svd*(RHO300 + zs_svd*(RHO400 &
                                                                    + zs_svd*(RHO500 + zs_svd*RHO600)))))
      rho_00p_svd = zp_svd*(ROQ_RHO_R00 + zp_svd*(ROQ_RHO_R01 + zp_svd*(ROQ_RHO_R02 + zp_svd*(ROQ_RHO_R03 &
                                                                          + zp_svd*(ROQ_RHO_R04 + zp_svd*ROQ_RHO_R05)))))
      rho_svd = ((rho_ts0_svd + rho_0s0_svd) + zp_svd*(rho_ts1_svd + zp_svd*(rho_ts2_svd + zp_svd*rho_ts3_svd))) + rho_00p_svd

      ! --- d(rho)/dCT ---
      drdzt3_svd = RALP003
      drdzt2_svd = RALP002 + (zs_svd*RALP102 + zt_svd*RALP012)
      drdzt1_svd = RALP001 + (zs_svd*(RALP101 + zs_svd*(RALP201 + zs_svd*RALP301)) &
                          + zt_svd*(RALP011 + (zs_svd*(RALP111 + zs_svd*RALP211) &
                                           + zt_svd*(RALP021 + (zs_svd*RALP121 + zt_svd*RALP031)))))
      drdzt0_svd = RALP000 + (zs_svd*(RALP100 + zs_svd*(RALP200 + zs_svd*(RALP300 + zs_svd*(RALP400 + zs_svd*RALP500)))) &
                          + zt_svd*(RALP010 + (zs_svd*(RALP110 + zs_svd*(RALP210 + zs_svd*(RALP310 + zs_svd*RALP410))) &
                                           + zt_svd*(RALP020 + (zs_svd*(RALP120 + zs_svd*(RALP220 + zs_svd*RALP320)) &
                                                            + zt_svd*(RALP030 + (zt_svd*(RALP040 &
                                                               + (zs_svd*RALP140 + zt_svd*RALP050)) &
                                                                             + zs_svd*(RALP130 + zs_svd*RALP230))))))))
      drho_dct_svd = drdzt0_svd + zp_svd*(drdzt1_svd + zp_svd*(drdzt2_svd + zp_svd*drdzt3_svd))

      ! --- d(rho)/dSA (per-coef 0.5*r1_S0 folded into RBET; residual /zs) ---
      drdzs3_svd = RBET003
      drdzs2_svd = RBET002 + (zs_svd*RBET102 + zt_svd*RBET012)
      drdzs1_svd = RBET001 + (zs_svd*(RBET101 + zs_svd*(RBET201 + zs_svd*RBET301)) &
                          + zt_svd*(RBET011 + (zs_svd*(RBET111 + zs_svd*RBET211) &
                                           + zt_svd*(RBET021 + (zs_svd*RBET121 + zt_svd*RBET031)))))
      drdzs0_svd = RBET000 + (zs_svd*(RBET100 + zs_svd*(RBET200 + zs_svd*(RBET300 + zs_svd*(RBET400 + zs_svd*RBET500)))) &
                          + zt_svd*(RBET010 + (zs_svd*(RBET110 + zs_svd*(RBET210 + zs_svd*(RBET310 + zs_svd*RBET410))) &
                                           + zt_svd*(RBET020 + (zs_svd*(RBET120 + zs_svd*(RBET220 + zs_svd*RBET320)) &
                                                            + zt_svd*(RBET030 + (zt_svd*(RBET040 &
                                                               + (zs_svd*RBET140 + zt_svd*RBET050)) &
                                                                             + zs_svd*(RBET130 + zs_svd*RBET230))))))))
      drho_dsa_svd = (drdzs0_svd + zp_svd*(drdzs1_svd + zp_svd*(drdzs2_svd + zp_svd*drdzs3_svd)))/zs_svd

      ! Chain rule to the model variables (PT, SP); same structure as
      ! roquet_spv_point's chain rule, for density instead of SV.
      drho_dt_model_svd = drho_dct_svd*dct_dpt_svd
      if (cons_svd) then
         drho_ds_model_svd = drho_dsa_svd + drho_dct_svd*dct_dsr_svd
      else
         drho_ds_model_svd = (drho_dsa_svd + drho_dct_svd*dct_dsr_svd)*ROQ_SR_FACTOR
      end if
   end subroutine rdb_svd_rho_point

   pure subroutine rdb_svd_eos_specvol_derivs(eos_svd, T_svd, S_svd, p_svd, dsv_dt_svd, dsv_ds_svd)
      !$acc routine seq
      type(eos_t), intent(in) :: eos_svd
      real(wp), intent(in) :: T_svd, S_svd
      real(wp), intent(in) :: p_svd
      real(wp), intent(out) :: dsv_dt_svd
      real(wp), intent(out) :: dsv_ds_svd

      real(wp) :: T_sq_svd, p_0_svd, lambda_svd, big_p_svd, inv_p_svd, inv_p2_svd
      real(wp) :: dp0_dt_svd, dlam_dt_svd, dp0_ds_svd, dlam_ds_svd
      real(wp) :: sv_roq_svd
      real(wp) :: rho_roq_svd, drho_dt_roq_svd, drho_ds_roq_svd, inv_rho2_svd

      if (eos_svd%variant == EOS_VARIANT_ROQUET_SPV) then
         call rdb_svd_spv_point(T_svd, S_svd, p_svd, sv_roq_svd, dsv_dt_svd, dsv_ds_svd, eos_svd%ts_convention == TS_CONS_ABS)
      else if (eos_svd%variant == EOS_VARIANT_ROQUET_RHO) then
         ! dSV/dX = -drho/dX / rho^2 (SV = 1/rho).
         call rdb_svd_rho_point(T_svd, S_svd, p_svd, rho_roq_svd, drho_dt_roq_svd, drho_ds_roq_svd, &
                                eos_svd%ts_convention == TS_CONS_ABS)
         inv_rho2_svd = 1.0_wp/(rho_roq_svd*rho_roq_svd)
         dsv_dt_svd = -drho_dt_roq_svd*inv_rho2_svd
         dsv_ds_svd = -drho_ds_roq_svd*inv_rho2_svd
      else if (eos_svd%variant == EOS_VARIANT_WRIGHT_97) then
         T_sq_svd = T_svd*T_svd
         p_0_svd = WRIGHT_B0 + WRIGHT_B1*T_svd + WRIGHT_B2*T_sq_svd + WRIGHT_B3*T_sq_svd*T_svd + &
               WRIGHT_B4*S_svd + WRIGHT_B5*S_svd*T_svd
         lambda_svd = WRIGHT_C0 + WRIGHT_C1*T_svd + WRIGHT_C2*T_sq_svd + WRIGHT_C3*T_sq_svd*T_svd + &
                  WRIGHT_C4*S_svd + WRIGHT_C5*S_svd*T_svd
         dp0_dt_svd = WRIGHT_B1 + 2.0_wp*WRIGHT_B2*T_svd + 3.0_wp*WRIGHT_B3*T_sq_svd + &
                  WRIGHT_B5*S_svd
         dlam_dt_svd = WRIGHT_C1 + 2.0_wp*WRIGHT_C2*T_svd + 3.0_wp*WRIGHT_C3*T_sq_svd + &
                   WRIGHT_C5*S_svd
         dp0_ds_svd = WRIGHT_B4 + WRIGHT_B5*T_svd
         dlam_ds_svd = WRIGHT_C4 + WRIGHT_C5*T_svd
         big_p_svd = p_svd + p_0_svd
         inv_p_svd = 1.0_wp/big_p_svd
         inv_p2_svd = inv_p_svd*inv_p_svd
         dsv_dt_svd = WRIGHT_A1 + dlam_dt_svd*inv_p_svd - lambda_svd*dp0_dt_svd*inv_p2_svd
         dsv_ds_svd = WRIGHT_A2 + dlam_ds_svd*inv_p_svd - lambda_svd*dp0_ds_svd*inv_p2_svd
      else
         dsv_dt_svd = eos_svd%alpha_T/(eos_svd%rho0*eos_svd%rho0)
         dsv_ds_svd = -eos_svd%beta_S/(eos_svd%rho0*eos_svd%rho0)
      end if
   end subroutine rdb_svd_eos_specvol_derivs
