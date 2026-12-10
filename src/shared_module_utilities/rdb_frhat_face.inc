! -*- f90 -*-  (vim: set ft=fortran: )
!
! rdb_frhat_face.inc -- the barotropic face-layer-weight ("frhat") RULE, as an inlinable body:
! given the two columns abutting a u/v face, the per-layer face thickness `h_face(k)` that every
! barotropic depth mean in `rdb_barotropic_coupling` (`derive_bt_from_layers`,
! `face_depth_mean_u/v`, `face_depth_mean_rem_u/v`, `apply_bt_correction`'s open/visc_rem folds,
! `compute_bt_rem_from_visc_rem`'s `av_rem`) must use IDENTICALLY, or the `dt*F_bt` subtracted
! back out of the layers is not the quantity the fast loop integrated (see
! `face_depth_mean_u`'s docstring on the ISOMIP+ Ocean0 x22.7 bug from one inconsistent site).
!
! Two schemes (`[ocean.bt] frhat_scheme`, `rdb_constants::FRHAT_*`):
!
!   FRHAT_ARITHMETIC (default): the plain two-abutting-cell mean,
!     h_face(k) = 0.5*(h_L(k) + h_R(k)).
!
!   FRHAT_HYBRID: MOM6's HVEL_SCHEME=HYBRID (the MOM6 default), from its `btcalc`.  MOM6 is
!     top-down (k=1 surface) and sweeps k=nz downto 1 (bed to surface), building an elevation
!     `e_u` from a shared mean-bed datum upward with the arithmetic-mean thickness of each
!     layer and comparing it against `D_shallow_u`, the shallower column's bed elevation:
!
!       e_u(nz+1) = -0.5*(D_L + D_R)            ! mean-bed datum
!       D_shallow = -min(D_L, D_R)              ! shallower column's bed
!       do k = nz, 1, -1                        ! bed -> surface
!          h_arith = 0.5*(h_L(k) + h_R(k))
!          e_u(k)  = e_u(k+1) + h_arith         ! top of layer k
!          if (e_u(k+1) >= D_shallow) then
!             h_face(k) = h_arith               ! layer wholly above the shelf
!          else
!             h_harm = h_L(k)*h_R(k) / (h_arith + eps)
!             if (e_u(k) <= D_shallow) then
!                h_face(k) = h_harm             ! layer wholly below the shelf
!             else
!                wt = (e_u(k) - D_shallow) / (h_arith + eps)
!                h_face(k) = wt*h_arith + (1-wt)*h_harm   ! straddles it
!             end if
!          end if
!       end do
!
!     roundabout is bottom-up (k=1 bed), so the SAME sweep runs k = 1, 2, ..., nz (still bed to
!     surface) and is isomorphic term for term; nothing depends on the absolute k, only on the
!     sweep order.  `eps` is `rdb_constants::H_DIV_EPS` (1/0 armour, MOM6's `h_neglect`), not a
!     physical floor.
!
!     Above the shelf the face thickness is the arithmetic mean; below it the harmonic mean
!     `h_L*h_R/(h_L+h_R)` VANISHES with the thinner side instead of being dragged up toward the
!     thicker one (`docs/visc_rem_bt_rem_plan.md` Section 7).  Where both columns are identical
!     (a wall, the caller passes the same column twice) `h_arith == h_harm == h_L(k)`, so the
!     two schemes are byte-identical there.
!
!     VANISHED-LAYER OVERRIDE: the `e_prev`/`d_shallow` shelf test assumes ONE real
!     partial-step transition per face.  `z_fixed`/`zstar` instead carry a whole stack of
!     bed-side FILLER layers (`h <= H_VANISHED`) in a shallow column, each paired against a
!     full-thickness layer on a deep neighbour.  `e_prev` accumulates `h_arith` every step, so
!     on such a face it climbs off the deep column's thickness and can cross `d_shallow` while
!     fillers remain; a remaining filler would then take the ARITHMETIC branch and get an
!     `h_arith`-scale weight with no real water on one side.  That corrupts `av_rem` in
!     `compute_bt_rem_from_visc_rem` on open faces (a filler's `visc_rem` is ~1, so `bt_rem` is
!     under-damped and the barotropic mode grows); closed faces mask it through
!     `metrics%open_u/open_v`.  So whenever EITHER side is vanished the shelf test is bypassed
!     and the harmonic value is used (`h_harm -> 0` as either side does, as MOM6's `btcalc`
!     weights a vanished layer ~Angstrom).  `e_prev` still accumulates `h_arith` every step (it
!     is column-height bookkeeping for later layers).  A genuine partial-step cell (e.g. 0.74 m)
!     is far above `H_VANISHED = 1.5e-4 m`, so `tests/test_ocean_bt_frhat.F90` is unaffected.
!
! `frhat_h_face_step` is one per-k STEP of the sweep: the caller carries the running elevation
! `e_prev` as a `local()` scalar across its own `do k = 1, nz` loop and initialises it to
! `-0.5*(href_L + href_R)` before k=1.  `href_L`/`href_R` are the two columns' reference
! bathymetric depths (`barotropic_workstate_t%bt_H_ref`, MOM6 `G%bathyT`, positive down).  Under
! `FRHAT_ARITHMETIC` the branch is unconditional and `e_prev` does not affect `h_face`.
!
! The consuming module must already `use rdb_constants, only: wp, H_DIV_EPS, H_VANISHED,
! FRHAT_HYBRID`.  Everything here is `pure` and device-callable (`!$acc routine seq`).
! Do NOT add state, logging, or anything impure to this file.

   pure subroutine frhat_h_face_step(h_l, h_r, href_l, href_r, scheme, e_prev, h_face)
      !$acc routine seq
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
