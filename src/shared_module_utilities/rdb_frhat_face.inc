! -*- f90 -*-  (vim: set ft=fortran: )
!
! rdb_frhat_face.inc: the barotropic face-layer-weight RULE. Given the two columns abutting a
! u/v face, it gives the per-layer face thickness `h_face(k)` that every barotropic depth mean
! in `rdb_barotropic_coupling` must use identically, or the `dt*F_bt` split is inconsistent.
! `[ocean.bt] frhat_scheme`: ARITHMETIC (default) is `0.5*(h_L + h_R)`; HYBRID (MOM6 HYBRID)
! is arithmetic above the shelf and harmonic below it, and a vanished side forces the harmonic.
! `#include` in `contains`; needs `wp`, `H_DIV_EPS`, `H_VANISHED`, `FRHAT_HYBRID`. Pure.

   pure subroutine frhat_h_face_step(h_l, h_r, href_l, href_r, scheme, e_prev, h_face)
      !$omp declare target
      !! One k-step of the MOM6 `btcalc` HYBRID face-thickness sweep (see this file's header).
      !! Call for k = 1, 2, ..., nz IN ORDER with `e_prev` initialised to
      !! `-0.5*(href_l + href_r)` before k=1; it is updated in place.  `scheme /= FRHAT_HYBRID`
      !! gives the plain arithmetic mean and leaves `e_prev` untouched.
      real(wp), intent(in) :: h_l, h_r
         !! This layer's thickness (m) at the left/west (or south) and
         !! right/east (or north) abutting column. Equal at a wall, where
         !! the caller passes the single available column for both.
      real(wp), intent(in) :: href_l, href_r
         !! Reference column depth (m, positive down) at the same two
         !! columns — `barotropic_workstate_t%bt_H_ref`. Unused under
         !! `FRHAT_ARITHMETIC`.
      integer, intent(in) :: scheme
         !! A `FRHAT_*` constant (`rdb_constants`).
      real(wp), intent(inout) :: e_prev
         !! Running elevation (m, mean-bed datum, increasing upward) of the
         !! bottom of the layer about to be processed. Advanced to the top
         !! of this layer on return. Meaningless (and untouched) under
         !! `FRHAT_ARITHMETIC`.
      real(wp), intent(out) :: h_face
         !! This layer's face thickness (m) under the selected scheme.
      real(wp) :: h_arith, h_harm, e_cur, d_shallow, wt_arith

      h_arith = 0.5_wp*(h_l + h_r)
      if (scheme == FRHAT_HYBRID) then
         d_shallow = -min(href_l, href_r)
         e_cur = e_prev + h_arith
         if (h_l <= H_VANISHED .or. h_r <= H_VANISHED) then
            ! Vanished layer (z_fixed/zstar bed filler) on either side: bypass the shelf test
            ! (see "VANISHED-LAYER OVERRIDE" in the header) and take the harmonic value, which
            ! goes to 0 as either side does.
            h_face = (h_l*h_r)/(h_arith + H_DIV_EPS)
         else if (e_prev >= d_shallow) then
            ! This layer lies wholly above the shelf formed by the
            ! shallower column's bed: both columns have real water here.
            h_face = h_arith
         else
            h_harm = (h_l*h_r)/(h_arith + H_DIV_EPS)
            if (e_cur <= d_shallow) then
               ! Wholly below the shelf: suppress the thin side instead of
               ! averaging it up toward the thick one.
               h_face = h_harm
            else
               ! Straddles the shelf: linear blend, wt_arith in (0, 1) by
               ! construction (e_prev < d_shallow <= e_cur).
               wt_arith = (e_cur - d_shallow)/(h_arith + H_DIV_EPS)
               h_face = wt_arith*h_arith + (1.0_wp - wt_arith)*h_harm
            end if
         end if
         e_prev = e_cur
      else
         h_face = h_arith
      end if
   end subroutine frhat_h_face_step
