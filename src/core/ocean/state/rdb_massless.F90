!! Massless-layer merge column helper (ocean dyn-core, D4).
module rdb_massless
   !! Pure column helpers that merge vanished (sub-`H_VANISHED`) layers into a
   !! "massive" grid (`nzc <= nz`) so the column solver never divides by a
   !! vanished thickness: thickness-weighted means onto the merged grid, plus
   !! the inverse interpolation of an interface quantity back to the original
   !! interfaces. Reference: Jackson, Hallberg & Legg (2008), JPO 38, 1033.
   !!
   !! ORDERING (load-bearing): LOCAL SURFACE-DOWN indices — local `k=1` =
   !! surface, `k=nz` = bed; interfaces `K=1` (surface) ... `K=nz+1` (bed).
   !! The consumer does the global(bed-up) <-> local(surface-down) flip; the
   !! helper never sees global indices.
   !!
   !! MERGE DIRECTION (do not invent a symmetric rule): walking surface-down, a
   !! merged layer opens only when the current cluster already has mass AND the
   !! incoming layer is massive (> h_min). So a vanished layer folds into the
   !! preceding (surfaceward) massive layer; a leading surface run folds into
   !! the first massive layer beneath; a trailing bed run folds into the last
   !! massive layer above.
   !!
   !! GPU NOTE: `!$acc routine seq`, callable cross-module from the kappa-shear `do concurrent`
   !! column kernel; these run once per merged column per compute (thermo cadence), so the call
   !! cost is acceptable.
   !!
   !! ARRAY LAYOUT: every real column array is a `x(ld, nz)` (layer) or `x(ld, nz + 1)`
   !! (interface) dummy read as `x(1, k)`, and the integer map is `kc(ldk, nz + 1)`, so a caller
   !! passes either a plain 1-D column (`ld = ldk = 1`) or one lane of a warp-blocked workspace
   !! (see `rdb_constants :: WS_LANES`): `ld` is the distance between one column's levels in the
   !! real workspace (`WS_LANES*nslot` when the slot sits inside the level index, as in
   !! kappa-shear) and `ldk` the same distance in the caller's integer workspace.  Nothing is
   !! sized at compile time, and the one scratch array the merge needs (`hc_acc`) is the caller's.
   use rdb_constants, only: wp, H_DIV_EPS
   implicit none
   private

   public :: massless_build_maps
   public :: massless_merge_fields
   public :: massless_interp_back

contains

   pure subroutine massless_build_maps(ld, ldk, h, nz, h_min, nzc, hc, kc, kf)
      !! Build the merged massive-layer grid and the maps `kc`, `kf`.
      !! `kc(k)` (k=1..nz) = merged-layer index original layer `k` folds into;
      !! `kc(nz+1) = nzc+1` is the bed sentinel. `kf(K)` = fractional position
      !! of original interface `K` inside merged layer `kc(K)` (0 = coincides
      !! with a merged interface -> pure lookup; (0,1) = interior -> linear
      !! blend in `massless_interp_back`).
      !! Identity case (no layer < h_min): `nzc==nz`, `kc(k)==k`, `kf(k)==0`,
      !! `hc==h` bit-for-bit.
      !$acc routine seq
      integer, intent(in) :: ld
         !! Leading dimension (lane stride) of every column array.
      integer, intent(in) :: ldk
         !! Leading dimension (lane stride) of the integer map `kc`.
      integer, intent(in) :: nz
      real(wp), intent(in) :: h(ld, nz)
         !! Local surface-down layer thicknesses (m), >= 0.
      real(wp), intent(in) :: h_min
         !! Merge threshold (H_VANISHED).
      integer, intent(out) :: nzc
         !! Number of merged massive layers (<= nz).
      real(wp), intent(out) :: hc(ld, nz)
         !! Merged thicknesses (m), valid 1..nzc.
      integer, intent(out) :: kc(ldk, nz + 1)
         !! Layer/interface -> merged index, valid 1..nz+1 (sentinel at nz+1).
      real(wp), intent(out) :: kf(ld, nz + 1)
         !! Fractional interface weight, valid 1..nz+1.

      integer :: k
      real(wp) :: dz_in

      ! Build loop (surface-down, 1-based).
      nzc = 1
      hc(1, 1) = 0.0_wp
      do k = 1, nz
         ! Open a new merged layer iff the current cluster has mass AND
         ! this layer is massive.
         if (hc(1, nzc) > 0.0_wp .and. h(1, k) > h_min) then
            nzc = nzc + 1
            hc(1, nzc) = 0.0_wp
         end if
         kc(1, k) = nzc
         hc(1, nzc) = hc(1, nzc) + h(1, k)
      end do
      kc(1, nz + 1) = nzc + 1   ! bed-interface sentinel

      ! --- kf: interface interpolation weights ---
      kf(1, 1) = 0.0_wp
      dz_in = h(1, 1)
      do k = 2, nz
         if (kc(1, k) > kc(1, k - 1)) then
            ! Interface k sits ON a merged interface.
            kf(1, k) = 0.0_wp
            dz_in = h(1, k)
         else
            ! Interface k is interior to merged layer kc(k).
            kf(1, k) = dz_in/max(hc(1, kc(1, k)), H_DIV_EPS)
            dz_in = dz_in + h(1, k)
         end if
      end do
      kf(1, nz + 1) = 0.0_wp
   end subroutine massless_build_maps

   pure subroutine massless_merge_fields(ld, ldk, h, kc, nz, nzc, &
                                         u, v, t, s, uc, vc, tc, sc, hc_acc)
      !! Thickness-weighted merged means for u, v, T, S — the solver receives
      !! MEANS, not integrals, and must not re-divide. Accumulation runs in the
      !! same surface-down `k` order as `massless_build_maps` so the
      !! column-integral conservation holds to round-off.
      !$acc routine seq
      integer, intent(in) :: ld
         !! Leading dimension (lane stride) of every column array.
      integer, intent(in) :: ldk
         !! Leading dimension (lane stride) of the integer map `kc`.
      integer, intent(in) :: nz, nzc
      real(wp), intent(in) :: h(ld, nz)
      integer, intent(in) :: kc(ldk, nz + 1)
      real(wp), intent(in) :: u(ld, nz), v(ld, nz), t(ld, nz), s(ld, nz)
      real(wp), intent(out) :: uc(ld, nz), vc(ld, nz), tc(ld, nz), sc(ld, nz)
      real(wp), intent(out) :: hc_acc(ld, nz)
         !! Scratch: merged-thickness accumulator (valid 1..nzc).

      integer :: k, kk
      real(wp) :: denom

      do kk = 1, nzc
         hc_acc(1, kk) = 0.0_wp
         uc(1, kk) = 0.0_wp
         vc(1, kk) = 0.0_wp
         tc(1, kk) = 0.0_wp
         sc(1, kk) = 0.0_wp
      end do

      do k = 1, nz
         kk = kc(1, k)
         hc_acc(1, kk) = hc_acc(1, kk) + h(1, k)
         uc(1, kk) = uc(1, kk) + u(1, k)*h(1, k)
         vc(1, kk) = vc(1, kk) + v(1, k)*h(1, k)
         tc(1, kk) = tc(1, kk) + t(1, k)*h(1, k)
         sc(1, kk) = sc(1, kk) + s(1, k)*h(1, k)
      end do

      ! Finalise means.  hc_acc(kk) > 0 for every kk (a cluster opens only
      ! on a massive layer or holds an absorbed leading run + its first
      ! massive layer), so H_DIV_EPS is armour, not a clamp.
      do kk = 1, nzc
         denom = max(hc_acc(1, kk), H_DIV_EPS)
         uc(1, kk) = uc(1, kk)/denom
         vc(1, kk) = vc(1, kk)/denom
         tc(1, kk) = tc(1, kk)/denom
         sc(1, kk) = sc(1, kk)/denom
      end do
   end subroutine massless_merge_fields

   pure subroutine massless_interp_back(ld, ldk, qc, kc, kf, nz, q)
      !! Inverse map: interpolate an interface quantity `qc(1:nzc+1)` on the
      !! merged grid back to the original `nz+1` interfaces. `kf==0` takes a
      !! pure lookup; interior interfaces take the linear blend between merged
      !! interfaces `kc(K)` and `kc(K)+1` (in range since `kf>0` only when
      !! `kc(K) < nzc+1`). Identity case: `kf==0` everywhere -> `q==qc`.
      !$acc routine seq
      integer, intent(in) :: ld
         !! Leading dimension (lane stride) of every column array.
      integer, intent(in) :: ldk
         !! Leading dimension (lane stride) of the integer map `kc`.
      integer, intent(in) :: nz
      real(wp), intent(in) :: qc(ld, nz + 1)
         !! Interface quantity on the merged grid (valid 1..nzc+1).
      integer, intent(in) :: kc(ldk, nz + 1)
      real(wp), intent(in) :: kf(ld, nz + 1)
      real(wp), intent(out) :: q(ld, nz + 1)
         !! Interface quantity on the original grid (filled 1..nz+1).

      integer :: kk

      do kk = 1, nz + 1
         if (kf(1, kk) == 0.0_wp) then
            q(1, kk) = qc(1, kc(1, kk))
         else
            q(1, kk) = (1.0_wp - kf(1, kk))*qc(1, kc(1, kk)) + kf(1, kk)*qc(1, kc(1, kk) + 1)
         end if
      end do
   end subroutine massless_interp_back

end module rdb_massless
