!! WOMBAT-lite light: the column sweep that turns surface PAR into layer-mean and mixed-layer-mean PAR.
module rdb_wombatlite_light
   !! Adapted from WOMBAT-lite (Buchanan et al., CSIRO; ACCESS-NRI GFDL-generic-tracers, CC-BY-4.0,
   !! see LICENSES/CC-BY-4.0-WOMBAT-lite.txt).
   !! Visible light for the WOMBAT-lite ecosystem (Buchanan et al., 2025, model description,
   !! "Light"): the PAR entering the ocean, split evenly into a blue, a green and a red band, is
   !! attenuated down each column by pure water plus chlorophyll (the reference's three-band table
   !! `rdb_wombatlite_chl_table`, provenance there), detritus (Dutkiewicz et al., 2015) and CaCO3
   !! (Soja-Wozniak et al., 2019). The layer-mean PAR is the integral of the exponential across the
   !! layer (Baird et al., 2020, eq. 19); the mixed-layer mean averages it over the layers whose
   !! LOWER interface lies at or above the boundary-layer depth.
   !!
   !! One call per source step, from the START-of-step pools; the result is held over the ecosystem
   !! sub-steps (OM3-parity choice: the reference computes light once per step). Bottom-up storage:
   !! the sweep starts at the first LIVE layer from the top and goes down; a layer with
   !! `h <= H_VANISHED` takes no part and is never written. The top PAR of the layer below is this
   !! layer's top times `exp(-ek)`, so the bed layer uses its own exponential like every other.
   !! OM3-parity choices (the description is silent or differs; each is marked in the text): PAR
   !! is already restricted to the bands below 710 nm and negatives floored by the caller;
   !! unit conversions chl = pchl 12 / c, N-detritus = det 16/122 14 / c, CaCO3 = caco3 100.09e-6 / c
   !! with `c = 1e-3/Rho_0`; detritus and CaCO3 floored at 0, chlorophyll not; table row
   !! `nint(41 + 20 log10(chl clipped to 0.05..10) + 1e-30)`; euphotic depth = lower interface
   !! of the deepest layer whose MID-point PAR exceeds 1 % of the surface PAR and 0.01 W m-2;
   !! the mixed-layer test is on the lower interface, so a layer straddling the base is excluded.
   !! A non-finite input makes the layers from there down NaN (never a silent dark column).
   !! Device contract: explicit-shape dummies, integer dims first, `do concurrent` over `(i, j)`
   !! with column-local scalars only, every `exp`/`log` through `rdb_safe_math`.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_constants, only: wp, H_VANISHED
   use rdb_safe_math, only: safe_exp, safe_log
   use rdb_wombatlite_chl_table, only: WL_CHL_KD
   use rdb_wombatlite_types, only: WL_NAN
   implicit none
   private

   public :: wl_light_impl
   public :: wl_par0_impl
   public :: wl_fill2d_impl
   public :: wl_copy2d_impl
   public :: wl_light_optical_depth
   public :: WL_DBGR, WL_CBGR

   real(wp), parameter :: WL_EPSI = 1.0e-30_wp
      !! Pure 1/0 armour of the reference (reference epsi).
   real(wp), parameter :: WL_LOG10E = 1.0_wp/2.302585092994045684018_wp
      !! `log10(x) = ln(x) * WL_LOG10E`.
   real(wp), parameter :: WL_DBGR(3) = [0.01006_wp, 0.009007_wp, 0.007264_wp]
      !! Detritus attenuation (m2 (mg N)-1) for blue, green, red (Dutkiewicz et al., 2015), the
      !! values of the WOMBAT-lite reference configuration.
   real(wp), parameter :: WL_CBGR(3) = [1.55641_wp, 3.200139_wp, 20.068027_wp]
      !! CaCO3 attenuation (m2 (kg CaCO3)-1) for blue, green, red (Soja-Wozniak et al., 2019), the
      !! values of the WOMBAT-lite reference configuration.

contains

   pure subroutine wl_light_optical_depth(pchl, det, caco3, dz, rho0, ek1, ek2, ek3)
      !! Optical depth `ek_b = (Kd_chl + Kd_det + Kd_CaCO3) dz` of one layer for the blue, green and
      !! red bands (`ek1..3`). `pchl`, `det`, `caco3` in mol kg-1, `dz` in m, `rho0` the reference
      !! density converting to mg m-3 / kg m-3.
      !$omp declare target
      real(wp), intent(in) :: pchl, det, caco3, dz, rho0
      real(wp), intent(out) :: ek1, ek2, ek3
      real(wp) :: cm, chl, ndet, carb, zchl, x
      integer :: ichl

      if (.not. (ieee_is_finite(pchl) .and. ieee_is_finite(det) .and. ieee_is_finite(caco3) &
                 .and. ieee_is_finite(dz))) then
         ek1 = WL_NAN
         ek2 = WL_NAN
         ek3 = WL_NAN
         return
      end if
      cm = 1.0e-3_wp/rho0
      chl = pchl*12.0_wp/cm
      ndet = max(0.0_wp, det)*16.0_wp/122.0_wp*14.0_wp/cm
      carb = max(0.0_wp, caco3)/cm*100.09_wp*1.0e-3_wp*1.0e-3_wp
      zchl = max(0.05_wp, min(10.0_wp, chl))
      x = 41.0_wp + 20.0_wp*(safe_log(zchl)*WL_LOG10E) + WL_EPSI
      ichl = nint(x)
      ichl = max(1, min(size(WL_CHL_KD, 1), ichl))
      ek1 = (WL_CHL_KD(ichl, 1) + ndet*WL_DBGR(1) + carb*WL_CBGR(1))*dz
      ek2 = (WL_CHL_KD(ichl, 2) + ndet*WL_DBGR(2) + carb*WL_CBGR(2))*dz
      ek3 = (WL_CHL_KD(ichl, 3) + ndet*WL_DBGR(3) + carb*WL_CBGR(3))*dz
   end subroutine wl_light_optical_depth

   subroutine wl_par0_impl(nx, ny, vis, sw, par0)
      !! Visible PAR entering the ocean `par0 = vis * sw` (W m-2, negatives floored at 0; a
      !! non-finite value becomes NaN, never 0) from the net shortwave `sw` that enters the ocean (ice already folded in) and
      !! the visible share `vis` of it (the bands below 710 nm; `SW_VIS_FRAC` = 0.42 in this model).
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: vis
      real(wp), intent(in) :: sw(nx, ny)
      real(wp), intent(inout) :: par0(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         par0(i, j) = vis*sw(i, j)
         if (.not. ieee_is_finite(par0(i, j))) then
            par0(i, j) = WL_NAN   ! an `if (< 0)` clamp alone would launder a NaN under -fast
         else if (par0(i, j) < 0.0_wp) then
            par0(i, j) = 0.0_wp
         end if
      end do
   end subroutine wl_par0_impl

   subroutine wl_fill2d_impl(nx, ny, v, a)
      !! `a = v` on `(1:nx, 1:ny)`.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: v
      real(wp), intent(inout) :: a(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         a(i, j) = v
      end do
   end subroutine wl_fill2d_impl

   subroutine wl_copy2d_impl(nx, ny, src, dst)
      !! `dst = src` on `(1:nx, 1:ny)`.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: src(nx, ny)
      real(wp), intent(inout) :: dst(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         dst(i, j) = src(i, j)
      end do
   end subroutine wl_copy2d_impl

   subroutine wl_light_impl(nx, ny, nz, rho0, h, pchl, det, caco3, par0, hbl, zw, radbio, radmld, zeuphot)
      !! Light of every column of `(1:nx, 1:ny)`. `h` thickness (m, bottom-up, `k = nz` surface),
      !! `pchl`/`det`/`caco3` start-of-step pools (mol kg-1), `par0` visible PAR entering the ocean
      !! (W m-2, >= 0), `hbl` boundary-layer depth (m). Writes, for LIVE layers only, `zw` (lower
      !! interface depth), `radbio` (layer-mean PAR) and `radmld` (mixed-layer-mean PAR); and
      !! `zeuphot` per column (0 for a dark or empty column). Dead layers are left untouched.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: rho0
      real(wp), intent(in) :: h(nx, ny, nz), pchl(nx, ny, nz), det(nx, ny, nz), caco3(nx, ny, nz)
      real(wp), intent(in) :: par0(nx, ny), hbl(nx, ny)
      real(wp), intent(inout) :: zw(nx, ny, nz), radbio(nx, ny, nz), radmld(nx, ny, nz)
      real(wp), intent(inout) :: zeuphot(nx, ny)
      integer :: i, j, k
      logical :: first, lit
      real(wp) :: zsum, mld_sum, mld_z, dz, par, hb, rb
      real(wp) :: e1, e2, e3, p1, p2, p3, m1, m2, m3, q1, q2, q3, n1, n2, n3
      real(wp) :: ze, rmid, mldmean

      do concurrent(j=1:ny, i=1:nx) local(k, first, lit, zsum, mld_sum, mld_z, dz, par, hb, rb, e1, e2, e3, &
                                          p1, p2, p3, m1, m2, m3, q1, q2, q3, n1, n2, n3, ze, rmid, mldmean)
         par = par0(i, j)
         hb = hbl(i, j)
         lit = ieee_is_finite(par) .and. (par > 0.0_wp)
         zsum = 0.0_wp
         mld_sum = 0.0_wp
         mld_z = 0.0_wp
         ze = 0.0_wp
         first = .true.
         ! previous live layer's top PAR / mid PAR / optical depth, per band
         p1 = 0.0_wp
         p2 = 0.0_wp
         p3 = 0.0_wp
         m1 = 0.0_wp
         m2 = 0.0_wp
         m3 = 0.0_wp
         q1 = 0.0_wp
         q2 = 0.0_wp
         q3 = 0.0_wp
         do k = nz, 1, -1
            if (.not. rdb_vl_is_live(h(i, j, k))) cycle
            dz = h(i, j, k)
            zsum = zsum + dz
            zw(i, j, k) = zsum
            call wl_light_optical_depth(pchl(i, j, k), det(i, j, k), caco3(i, j, k), dz, rho0, e1, e2, e3)
            if (.not. (ieee_is_finite(par) .and. ieee_is_finite(hb))) then
               ! a non-finite surface PAR or boundary-layer depth poisons the column
               radbio(i, j, k) = WL_NAN
               mld_sum = WL_NAN
               first = .false.
               cycle
            end if
            if (lit) then
               if (first) then
                  p1 = par/3.0_wp
                  p2 = par/3.0_wp
                  p3 = par/3.0_wp
                  m1 = par/3.0_wp*safe_exp(-0.5_wp*e1)
                  m2 = par/3.0_wp*safe_exp(-0.5_wp*e2)
                  m3 = par/3.0_wp*safe_exp(-0.5_wp*e3)
               else
                  p1 = p1*safe_exp(-q1)
                  p2 = p2*safe_exp(-q2)
                  p3 = p3*safe_exp(-q3)
                  m1 = m1*safe_exp(-0.5_wp*(q1 + e1))
                  m2 = m2*safe_exp(-0.5_wp*(q2 + e2))
                  m3 = m3*safe_exp(-0.5_wp*(q3 + e3))
               end if
               rmid = (m1 + m2) + m3
               if (rmid > 0.01_wp*par .and. rmid > 0.01_wp) ze = zsum
               n1 = p1*safe_exp(-e1)
               n2 = p2*safe_exp(-e2)
               n3 = p3*safe_exp(-e3)
               rb = ((p1 - n1)/e1 + (p2 - n2)/e2) + (p3 - n3)/e3
               radbio(i, j, k) = rb
            else
               radbio(i, j, k) = 0.0_wp
               rb = 0.0_wp
            end if
            first = .false.
            q1 = e1
            q2 = e2
            q3 = e3
            if (zsum <= hb) then
               mld_sum = mld_sum + rb*dz
               mld_z = mld_z + dz
            end if
         end do
         zeuphot(i, j) = ze
         mldmean = mld_sum*(1.0_wp/(mld_z + WL_EPSI))
         do k = nz, 1, -1
            if (.not. rdb_vl_is_live(h(i, j, k))) cycle
            if (zw(i, j, k) <= hb) then
               radmld(i, j, k) = mldmean
            else
               radmld(i, j, k) = radbio(i, j, k)
            end if
         end do
      end do
   end subroutine wl_light_impl

#include "rdb_vanished_layer.inc"

end module rdb_wombatlite_light
