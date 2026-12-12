! -*- f90 -*-  (vim: set ft=fortran: )
!
! rdb_teos10_ct.inc -- Conservative Temperature from potential temperature (McDougall & Barker
! 2011; GSW `gsw_ct_from_pt`), its value and its analytic derivatives dCT/dPT and dCT/dSA, as
! inlinable bodies.
!
! `#include` in the `contains` section of any module that evaluates the conversion inside a
! `do concurrent` kernel.  `rdb_teos10_convert` includes it (`ct_from_pt` / `ct_from_pt_derivs`
! are thin wrappers over these bodies, so the tree keeps ONE text of the polynomial for them);
! `rdb_eos` and `rdb_ocean_kappa_shear` include it under `rdb_eos_specvol_derivs.inc`, which
! calls `rdb_ct_from_pt_derivs`.  A module-local copy is used because the out-of-line
! `rdb_teos10_convert` routine stayed a real device `call` (with a stack frame) in the
! kappa-shear column kernel on nvfortran.
!
! The consuming module must already have `wp` (`rdb_constants`) and `CT_SFAC`, `CP0`
! (`rdb_teos10_convert`) in scope.  Everything here is `pure` and device-callable.  Do NOT add
! state, logging, or anything impure.  `rdb_roquet_spv.inc`'s `rdb_roq_ct_of` is a separate
! copy of the value polynomial (see its header); change one, change both.

   pure function rdb_ct_from_pt(sa_ct, pt_ct) result(ct_ct)
      !$acc routine seq
      real(wp), intent(in) :: sa_ct  !! Reference/Absolute Salinity (g/kg).
      real(wp), intent(in) :: pt_ct  !! Potential temperature, p_ref=0 (degC).
      real(wp) :: ct_ct  !! Conservative Temperature (degC).
      real(wp) :: x2_ct, x_ct, y_ct, pot_enthalpy_ct

      x2_ct = CT_SFAC*max(sa_ct, 0.0_wp)
      x_ct = sqrt(x2_ct)
      y_ct = pt_ct*0.025_wp

      pot_enthalpy_ct = 61.01362420681071_wp &
                     + y_ct*(168776.46138048015_wp &
                          + y_ct*(-2735.2785605119625_wp &
                               + y_ct*(2574.2164453821433_wp &
                                    + y_ct*(-1536.6644434977543_wp &
                                         + y_ct*(545.7340497931629_wp &
                                              + (-50.91091728474331_wp - 18.30489878927802_wp*y_ct)*y_ct))))) &
                     + x2_ct*(268.5520265845071_wp &
                           + y_ct*(-12019.028203559312_wp &
                                + y_ct*(3734.858026725145_wp &
                                     + y_ct*(-2046.7671145057618_wp &
                                          + y_ct*(465.28655623826234_wp &
                                               + (-0.6370820302376359_wp - 10.650848542359153_wp*y_ct)*y_ct)))) &
                           + x_ct*(937.2099110620707_wp &
                                + y_ct*(588.1802812170108_wp &
                                     + y_ct*(248.39476522971285_wp &
                                          + (-3.871557904936333_wp - 2.6268019854268356_wp*y_ct)*y_ct)) &
                                + x_ct*(-1687.914374187449_wp &
                                     + x_ct*(246.9598888781377_wp &
                                          + x_ct*(123.59576582457964_wp - 48.5891069025409_wp*x_ct)) &
                                     + y_ct*(936.3206544460336_wp &
                                          + y_ct*(-942.7827304544439_wp &
                                               + y_ct*(369.4389437509002_wp &
                                                    + (-33.83664947895248_wp - 9.987880382780322_wp*y_ct)*y_ct))))))
      ct_ct = pot_enthalpy_ct/CP0
   end function rdb_ct_from_pt

   pure subroutine rdb_ct_from_pt_derivs(sa_ct, pt_ct, ct_ct, dct_dpt_ct, dct_dsa_ct)
      !$acc routine seq
      real(wp), intent(in) :: sa_ct  !! Reference/Absolute Salinity (g/kg).
      real(wp), intent(in) :: pt_ct  !! Potential temperature, p_ref=0 (degC).
      real(wp), intent(out) :: ct_ct  !! Conservative Temperature (degC).
      real(wp), intent(out) :: dct_dpt_ct  !! dCT/dPT (dimensionless).
      real(wp), intent(out) :: dct_dsa_ct  !! dCT/dSA ((degC)/(g/kg)).
      real(wp) :: x2_ct, x_ct, y_ct, dh_dy_ct, dh_dx_ct
      real(wp) :: c1_ct, c2_ct, c3_ct, c4_ct, c5_ct, c6_ct, c7_ct
      real(wp) :: dc0_ct, dc1_ct, dc2_ct, dc3_ct, dc4_ct, dc5_ct, dc6_ct

      ct_ct = rdb_ct_from_pt(sa_ct, pt_ct)

      x2_ct = max(CT_SFAC*max(sa_ct, 0.0_wp), 1.0e-20_wp)
      x_ct = sqrt(x2_ct)
      y_ct = pt_ct*0.025_wp

      ! c_k(x): the y^k Horner coefficient of the pot_enthalpy polynomial,
      ! k=1..7 (c0 is not needed -- dh_dy does not use it).
      c1_ct = 168776.46138048015_wp + x2_ct*(-12019.028203559312_wp + x_ct*(588.1802812170108_wp + x_ct*936.3206544460336_wp))
      c2_ct = -2735.2785605119625_wp + x2_ct*(3734.858026725145_wp + x_ct*(248.39476522971285_wp + x_ct*(-942.7827304544439_wp)))
      c3_ct = 2574.2164453821433_wp + x2_ct*(-2046.7671145057618_wp + x_ct*(-3.871557904936333_wp + x_ct*369.4389437509002_wp))
      c4_ct = -1536.6644434977543_wp &
           + x2_ct*(465.28655623826234_wp + x_ct*(-2.6268019854268356_wp + x_ct*(-33.83664947895248_wp)))
      c5_ct = 545.7340497931629_wp + x2_ct*(-0.6370820302376359_wp + x2_ct*(-9.987880382780322_wp))
      c6_ct = -50.91091728474331_wp - x2_ct*10.650848542359153_wp
      c7_ct = -18.30489878927802_wp
      dh_dy_ct = c1_ct + y_ct*(2.0_wp*c2_ct + y_ct*(3.0_wp*c3_ct + y_ct*(4.0_wp*c4_ct &
                                                    + y_ct*(5.0_wp*c5_ct + y_ct*(6.0_wp*c6_ct + y_ct*7.0_wp*c7_ct)))))

      ! dc_k/dx, k=0..6 (dc7/dx == 0: c7 has no x dependence).
      dc0_ct = x_ct*(2.0_wp*268.5520265845071_wp &
               + x_ct*(3.0_wp*937.2099110620707_wp &
                    + x_ct*(4.0_wp*(-1687.914374187449_wp) &
                         + x_ct*(5.0_wp*246.9598888781377_wp &
                              + x_ct*(6.0_wp*123.59576582457964_wp - 7.0_wp*48.5891069025409_wp*x_ct)))))
      dc1_ct = x_ct*(2.0_wp*(-12019.028203559312_wp) + x_ct*(3.0_wp*588.1802812170108_wp + x_ct*4.0_wp*936.3206544460336_wp))
      dc2_ct = x_ct*(2.0_wp*3734.858026725145_wp + x_ct*(3.0_wp*248.39476522971285_wp + x_ct*4.0_wp*(-942.7827304544439_wp)))
      dc3_ct = x_ct*(2.0_wp*(-2046.7671145057618_wp) + x_ct*(3.0_wp*(-3.871557904936333_wp) + x_ct*4.0_wp*369.4389437509002_wp))
      dc4_ct = x_ct*(2.0_wp*465.28655623826234_wp &
               + x_ct*(3.0_wp*(-2.6268019854268356_wp) + x_ct*4.0_wp*(-33.83664947895248_wp)))
      dc5_ct = x_ct*(2.0_wp*(-0.6370820302376359_wp) - 4.0_wp*9.987880382780322_wp*x2_ct)
      dc6_ct = -2.0_wp*10.650848542359153_wp*x_ct
      dh_dx_ct = dc0_ct + y_ct*(dc1_ct + y_ct*(dc2_ct + y_ct*(dc3_ct + y_ct*(dc4_ct + y_ct*(dc5_ct + y_ct*dc6_ct)))))

      dct_dpt_ct = 0.025_wp*dh_dy_ct/CP0
      dct_dsa_ct = dh_dx_ct*(CT_SFAC/(2.0_wp*x_ct))/CP0
   end subroutine rdb_ct_from_pt_derivs
