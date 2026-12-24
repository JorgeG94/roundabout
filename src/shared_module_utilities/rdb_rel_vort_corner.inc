! -*- f90 -*-  (vim: set ft=fortran: )
!
! rdb_rel_vort_corner.inc: the C-grid corner relative vorticity (circulation form) at one
! Bu-point, the SW corner of T-cell (i,j): zeta = ( v_e*dyCv_e - v_w*dyCv_w
! - (u_n*dxCu_n - u_s*dxCu_s) ) * iareaBu, times the slip factor `(1-2*ns)*wet_q + 2*ns`.
! `#include` in the `contains` of a `do concurrent` kernel; needs `wp`. The four "inline twin"
! copies in `rdb_coriolis_adv` must be kept in step with it by hand. Pure: no state or logging.

   pure function rdb_rvc_zeta_corner(v_e, v_w, dyCv_e, dyCv_w, &
                                      u_n, u_s, dxCu_n, dxCu_s, &
                                      iareaBu, wet_q, ns) result(zeta)
      !$omp declare target
      !! Circulation-form relative vorticity dv/dx - du/dy at one C-grid (Bu) corner, MOM6's
      !! `RV` / `coriolis_adv`'s `q_corner`; see this file's header.
      real(wp), intent(in) :: v_e, v_w, dyCv_e, dyCv_w
         !! v at the east/west v-faces abutting this corner, and their
         !! `dyCv` face lengths (m).
      real(wp), intent(in) :: u_n, u_s, dxCu_n, dxCu_s
         !! u at the north/south u-faces abutting this corner, and their
         !! `dxCu` face lengths (m).
      real(wp), intent(in) :: iareaBu
         !! 1/(corner cell area), m^-2.
      real(wp), intent(in) :: wet_q
         !! Corner (Bu) open mask, 0 (land corner) or 1 (all 4
         !! surrounding T-cells wet).
      real(wp), intent(in) :: ns
         !! Slip selector: 0.0 = free-slip (default), 1.0 = no-slip.
      real(wp) :: zeta

      zeta = ((1.0_wp - 2.0_wp*ns)*wet_q + 2.0_wp*ns)* &
             ((v_e*dyCv_e - v_w*dyCv_w) - (u_n*dxCu_n - u_s*dxCu_s))* &
             iareaBu
   end function rdb_rvc_zeta_corner
