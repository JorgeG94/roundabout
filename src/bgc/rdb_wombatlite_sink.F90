!! WOMBAT-lite sinking of particles, sediment pools, bottom fluxes and burial (column kernels).
module rdb_wombatlite_sink
   !! Sinking of detritus carbon, detrital iron and CaCO3, the sediment pools, their remineralisation into the
   !! bottom water and burial. Adapted from WOMBAT-lite (Buchanan et al., CSIRO; ACCESS-NRI GFDL-generic-tracers,
   !! CC-BY-4.0, see LICENSES/CC-BY-4.0-WOMBAT-lite.txt; Buchanan et al. 2025 model description; Cael et al. 2021
   !! and Wickman et al. 2024 for the speed law; Dunne et al. 2007 and Dale et al. 2015 for burial; Bohlen et
   !! al. 2012 for denitrification; Paulmier et al. 2009; Orr & Epitalon 2015).
   !!
   !! The sinking is COUPLED into the implicit vertical diffusion: `wl_sink_solve_impl` solves, per particle
   !! tracer and column, the diffusion matrix of `rdb_ocean_vdiff` plus a backward-Euler first-order upwind
   !! sinking term (unconditionally positive, exactly conservative in itself: the sediment iron floor is an external
   !! iron source, booked in the ledger `fe_sed_floor`). The three tracers are
   !! `do_vertical_diffusion = .false.`, so `vdiff_apply_tracers` is untouched (bit-identical, no cost, with
   !! WOMBAT-lite or sinking off). Order in a thermo interval: source step (ecosystem, speeds, sediment
   !! deposit into the bed layer), `vdiff_apply_tracers`, the coupled solves, the burial step.
   !! The bed is the first live layer from the bed (`rdb_vl_first_live_up`, per column per call; `k_bot` is
   !! not used); fillers are transparent to sinking. Where the description and the reference differ, the
   !! reference is followed and noted at the code.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp, H_VANISHED, H_DIV_EPS
   use rdb_teos10_convert, only: pt_from_ct, sp_from_sr
   use rdb_wombatlite_carbonate, only: wl_carbonate_cell
   use rdb_wombatlite_types, only: wl_params_t, WL_NAN
   implicit none
   private

   public :: wl_sink_speed_impl
   public :: wl_sink_solve_impl
   public :: wl_sed_remin_impl
   public :: wl_bury_impl
   public :: wl_sink_kd_fill_impl
   public :: wl_sed_count_failed

   real(wp), parameter :: WL_BALLAST = 10.0_wp/86400.0_wp
      !! Maximum speed-up of sinking by CaCO3 ballast (m s-1): hard-coded in the reference.
   real(wp), parameter :: WL_N2C = 16.0_wp/122.0_wp
      !! Nitrogen:carbon of the organic matter.
   real(wp), parameter :: WL_O2C = 164.0_wp/122.0_wp
      !! Oxygen:carbon of remineralisation (reference value; the description says 172/122).
   real(wp), parameter :: WL_DENIT_MAX = 0.9_wp*94.0_wp/122.0_wp
      !! Upper limit of the nitrate-consuming share of the remineralised carbon.
   real(wp), parameter :: WL_WDET_DEPTH = 5000.0_wp
      !! Depth (m) of `zw` over which the detritus speed is pulled linearly toward `wdetmax` (reached there,
      !! exceeded below it): hard-coded in the reference.
   real(wp), parameter :: WL_SED_FE_FLOOR_DEPTH = 200.0_wp
      !! Bed depth (m, `zw` of the bed layer) up to which (inclusive) the sediment iron pool is floored at
      !! `detfesedfloor` (the eco module's `WL_DFE_DEPTH` is the same depth for the dissolved iron).
   real(wp), parameter :: WL_RATIO_ANOXIC = 1.0e30_wp
      !! Stand-in for the carbon-rain-to-oxygen ratio of the iron burial where the bed oxygen is <= 0 (no
      !! oxygen): `tanh` of it is 1, so the iron burial fraction is `ffeburymin`.

   ! Position-independent pow/tanh (`rdb_sm_*`): constants here, bodies in `contains`.
#include "rdb_safe_math_consts.inc"

contains

   subroutine wl_sink_speed_impl(nx, ny, nz, p, h, phy, det, caco3, zw, wdet)
      !! Detritus speed `wdetbio*max(0, phy_surface - phybiot)**0.21` (mmol C m-3 of the first live layer from the
      !! top), plus up to 10 m/day with the CaCO3 share, pulled linearly toward `wdetmax` over 5000 m of `zw`
      !! (`wdetmax` at 5000 m, MORE than `wdetmax` below it, as the reference).
      !! Detrital iron sinks with the detritus, CaCO3 at `wcaco3/wdetbio` of it.
      !! Sinking speed of the detritus of every live layer (m s-1, positive down; 0 in dead layers; NaN
      !! where an input is not finite). `zw` is the lower-interface depth of the light sweep. The
      !! speed uses the phytoplankton of the first live layer from the TOP, not blindly `nz`.
      integer, intent(in) :: nx, ny, nz
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: h(nx, ny, nz), phy(nx, ny, nz), det(nx, ny, nz), caco3(nx, ny, nz)
      real(wp), intent(in) :: zw(nx, ny, nz)
      real(wp), intent(inout) :: wdet(nx, ny, nz)
      integer :: i, j, k, kt
      real(wp) :: phys, base, w0, wk, tot, frac

      do concurrent(j=1:ny, i=1:nx) local(k, kt, phys, base, w0, wk, tot, frac)
         kt = rdb_vl_first_live(nx, ny, nz, h, i, j, nz)
         phys = phy(i, j, kt)*1.0e3_wp*p%Rho_0
         base = phys - p%phybiot
         w0 = 0.0_wp
         if (base > 0.0_wp) w0 = p%wdetbio*rdb_sm_pow(base, 0.21_wp)
         do k = 1, nz
            if (rdb_vl_is_live(h(i, j, k))) then
               ! Non-finite pools: no clamp (a `max`/`min` would launder a NaN under -fast); the
               ! result is flagged NaN below.
               tot = 0.0_wp
               frac = 0.0_wp
               if (ieee_is_finite(caco3(i, j, k)) .and. ieee_is_finite(det(i, j, k))) then
                  tot = max(caco3(i, j, k), 0.0_wp) + max(det(i, j, k), 0.0_wp)
                  if (tot > 0.0_wp) frac = min(1.0_wp, max(caco3(i, j, k), 0.0_wp)/tot)
               else
                  tot = WL_NAN
               end if
               wk = w0 + WL_BALLAST*frac
               ! a non-finite `zw` makes `wk` NaN here and is flagged below (it is in the finite test)
               wk = wk + max(0.0_wp, zw(i, j, k)/WL_WDET_DEPTH*(p%wdetmax - wk))
               if (.not. (ieee_is_finite(phys) .and. ieee_is_finite(wk) .and. ieee_is_finite(tot) .and. &
                          ieee_is_finite(zw(i, j, k)))) wk = WL_NAN
               wdet(i, j, k) = wk
            else
               wdet(i, j, k) = 0.0_wp
            end if
         end do
      end do
   end subroutine wl_sink_speed_impl

   subroutine wl_sink_kd_fill_impl(nx, ny, nz, kappa, kd)
      !! Scalar diffusivity `kappa` at every interior interface, 0 at the bed and surface ones (the
      !! closure-free `vdiff` buffer, `fill_kv_scalar_buf`). Deliberately a copy, not an include: it
      !! is a whole `do concurrent` kernel rather than a leaf called from inside one (fails rule 3 of
      !! `src/shared_module_utilities/README.md`), and `fill_kv_scalar_buf` is private to `rdb_ocean_vdiff`.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: kappa
      real(wp), intent(inout) :: kd(nx, ny, nz + 1)
      integer :: i, j, k

      do concurrent(k=1:nz + 1, j=1:ny, i=1:nx)
         if (k == 1 .or. k == nz + 1) then
            kd(i, j, k) = 0.0_wp
         else
            kd(i, j, k) = kappa
         end if
      end do
   end subroutine wl_sink_kd_fill_impl

   subroutine wl_sink_solve_impl(nx, ny, nz, use_harmonic, dt, rho0, wscale, kappa, h, w, c, cp, rhs, dep)
      !! One tracer's backward-Euler vertical diffusion + upwind sinking, in one tridiagonal per column.
      !! `kappa(:, :, k)` is the diffusivity at the bottom interface of layer `k` (`vdiff`'s layout),
      !! `w` the detritus speed, `wscale` the tracer's speed relative to it (1 for detritus and its
      !! iron). `c` (mol kg-1) is replaced; `dep(i,j)` is the content that left the bed layer through the
      !! bed (mol m-2, `Rho_0`-weighted, the tracer's own unit per area); `cp`, `rhs` are scratch. Dead
      !! layers are not read as donors or receivers and keep `c`; the bed row is the first live layer from
      !! the bed. See the module header.
      integer, intent(in) :: nx, ny, nz
      logical, intent(in) :: use_harmonic
      real(wp), intent(in) :: dt, rho0, wscale
      real(wp), intent(in) :: kappa(nx, ny, nz + 1), h(nx, ny, nz), w(nx, ny, nz)
      real(wp), intent(inout) :: c(nx, ny, nz), cp(nx, ny, nz), rhs(nx, ny, nz)
      real(wp), intent(inout) :: dep(nx, ny)
      integer :: i, j, k, kn, kb, kl
      real(wp) :: hk, hn, sk, sn, alpha, beta, diag, sup, sub, piv, cp_prev, rhs_prev, c_next, sb, dtw

      dtw = dt*wscale
      do concurrent(j=1:ny, i=1:nx) local(k, kn, kb, kl, hk, hn, sk, sn, alpha, beta, diag, sup, sub, piv, &
                                          cp_prev, rhs_prev, c_next, sb)
         kb = 0
         kl = 0
         sb = 0.0_wp
         cp_prev = 0.0_wp
         rhs_prev = 0.0_wp
         ! ---- forward elimination over the live layers, bed first ----
         do k = 1, nz
            if (rdb_vl_is_live(h(i, j, k))) then
               hk = h(i, j, k)
               sk = 0.0_wp
               ! The interface below a layer carries the speed of the layer BELOW it (the one that
               ! receives; the bed layer, which has none, its own): the reference's convention,
               ! measured against it (the other choices differ by ~5e-4 in a 5 m layer stack).
               if (c(i, j, k) > 0.0_wp) then
                  sk = dtw*w(i, j, k)
                  if (kl >= 1) sk = dtw*w(i, j, kl)
               end if
               ! diffusion to the layer below: only between ADJACENT live layers
               beta = 0.0_wp
               if (kl >= 1 .and. kl == k - 1) then
                  beta = dt*kappa(i, j, k)/(hk*rdb_ft_face_thick(h(i, j, k - 1), hk, use_harmonic))
               end if
               ! diffusion to the layer above, and the sinking that arrives from the next live layer
               alpha = 0.0_wp
               sn = 0.0_wp
               kn = k + 1
               if (kn <= nz) then
                  if (rdb_vl_is_live(h(i, j, kn))) then
                     hn = h(i, j, kn)
                     alpha = dt*kappa(i, j, kn)/(hk*rdb_ft_face_thick(hk, hn, use_harmonic))
                  end if
               end if
               do while (kn <= nz)
                  if (rdb_vl_is_live(h(i, j, kn))) exit
                  kn = kn + 1
               end do
               if (kn <= nz) then
                  if (c(i, j, kn) > 0.0_wp) sn = dtw*w(i, j, k)
               end if
               diag = 1.0_wp + alpha + beta + sk/hk
               sup = -(alpha + sn/hk)
               sub = -beta
               piv = diag - sub*cp_prev
               cp(i, j, k) = sup/piv
               rhs(i, j, k) = (c(i, j, k) - sub*rhs_prev)/piv
               cp_prev = cp(i, j, k)
               rhs_prev = rhs(i, j, k)
               if (kb == 0) then
                  kb = k
                  sb = sk
               end if
               kl = k
            end if
         end do
         ! ---- back substitution, surface first ----
         c_next = 0.0_wp
         do k = nz, 1, -1
            if (rdb_vl_is_live(h(i, j, k))) then
               c(i, j, k) = rhs(i, j, k) - cp(i, j, k)*c_next
               c_next = c(i, j, k)
            end if
         end do
         dep(i, j) = 0.0_wp
         if (kb > 0) dep(i, j) = sb*c(i, j, kb)*rho0
      end do
   end subroutine wl_sink_solve_impl

   subroutine wl_sed_remin_impl(nx, ny, nz, p, dt, convert, sil, h, zw, temp, salt, no3, o2, dic, alk, fe, &
                                det_sed, detfe_sed, caco3_sed, fe_floor, bad)
      !! Remineralisation at `detlrem_sed*bbioh**T` (CaCO3: `caco3lrem_sed`, `max(1-omegamax_sed, 1-omega_sed)**4.5`),
      !! denitrification `min(0.9*94/122, 0.083+0.21*0.98**(O2-NO3))` of the carbon; fluxes no3 `rC*16/122 - denit`,
      !! o2 `-rC*164/122*(1-fdenit)`, dic `rC + D`, alk `-(no3 flux) + 2D`, fe. A pool loses `min(1, dt*rate)`.
      !! One step: bottom-water mean over `bottom_thickness`, the iron floor of the pool in columns <= 200 m
      !! (an EXTERNAL iron source, as the reference; booked in `fe_floor`, mol Fe m-2 cumulative), the
      !! pore-water carbonate solve, the fluxes into the first live layer from the bed (content sources over
      !! `dt`) and the pool decrements. Columns without live water are skipped. A failed carbonate solve
      !! leaves NaN in the dissolution and sets `bad(i,j) = 1` (else 0); the caller counts the owned cells
      !! (`wl_sed_count_failed`) and stops every rank.
      integer, intent(in) :: nx, ny, nz
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: dt, sil
      logical, intent(in) :: convert
      real(wp), intent(in) :: h(nx, ny, nz), zw(nx, ny, nz), temp(nx, ny, nz), salt(nx, ny, nz)
      real(wp), intent(inout) :: no3(nx, ny, nz), o2(nx, ny, nz), dic(nx, ny, nz), alk(nx, ny, nz)
      real(wp), intent(inout) :: fe(nx, ny, nz)
      real(wp), intent(inout) :: det_sed(nx, ny), detfe_sed(nx, ny), caco3_sed(nx, ny)
      real(wp), intent(inout) :: fe_floor(nx, ny)
      real(wp), intent(inout) :: bad(nx, ny)
      integer :: i, j, k, kb, nit
      real(wp) :: acc, wk, st, ss, so, sn, sd, sa, tavg, savg, oavg, navg, davg, aavg
      real(wp) :: tt, sp, ft, rate_c, amt_c, amt_fe, amt_ca, rc, dn, frdn, fden, gn, go2, gfe, dcal
      real(wp) :: phos, omsed, depth, flr, r_h, r_co2, r_hco3, r_co3, r_oc, r_oa, r_al, r_pco2, fac, o2m, no3m
      real(wp) :: dtr, fl_new
      logical :: good

      dtr = dt/p%Rho_0
      flr = p%detfesedfloor*1.0e-6_wp
      do concurrent(j=1:ny, i=1:nx) local(k, kb, nit, phos, acc, wk, st, ss, so, sn, sd, sa, tavg, savg, oavg, navg, &
                                          davg, aavg, tt, sp, ft, rate_c, amt_c, amt_fe, amt_ca, rc, dn, frdn, &
                                          fden, gn, go2, gfe, dcal, omsed, depth, r_h, r_co2, r_hco3, r_co3, &
                                          r_oc, r_oa, r_al, r_pco2, fac, o2m, no3m, good, fl_new)
         bad(i, j) = 0.0_wp
         kb = rdb_vl_first_live_up(nx, ny, nz, h, i, j, 1)
         if (rdb_vl_is_live(h(i, j, kb))) then
            ! bottom-water means over the lowest `bottom_thickness` metres of live water
            acc = 0.0_wp
            st = 0.0_wp
            ss = 0.0_wp
            so = 0.0_wp
            sn = 0.0_wp
            sd = 0.0_wp
            sa = 0.0_wp
            do k = kb, nz
               if (rdb_vl_is_live(h(i, j, k))) then
                  wk = min(h(i, j, k), p%bottom_thickness - acc)
                  if (wk <= 0.0_wp) exit
                  st = st + wk*temp(i, j, k)
                  ss = ss + wk*salt(i, j, k)
                  so = so + wk*o2(i, j, k)
                  sn = sn + wk*no3(i, j, k)
                  sd = sd + wk*dic(i, j, k)
                  sa = sa + wk*alk(i, j, k)
                  acc = acc + wk
                  if (acc >= p%bottom_thickness) exit
               end if
            end do
            tavg = st/acc
            savg = ss/acc
            oavg = so/acc
            navg = sn/acc
            davg = sd/acc
            aavg = sa/acc
            depth = zw(i, j, kb)
            ! iron floor of the pool in shallow columns (written back and booked in `fe_floor`)
            if (depth <= WL_SED_FE_FLOOR_DEPTH) then
               if (ieee_is_finite(detfe_sed(i, j))) then
                  fl_new = max(detfe_sed(i, j), flr)
                  fe_floor(i, j) = fe_floor(i, j) + (fl_new - detfe_sed(i, j))
                  detfe_sed(i, j) = fl_new
               end if
            end if
            ! temperature factor, remineralised amounts (mol m-2 over dt) and rates
            ft = rdb_sm_pow(p%bbioh, tavg)
            rate_c = WL_NAN
            if (ieee_is_finite(ft)) rate_c = min(1.0_wp, dt*p%detlrem_sed*ft)
            amt_c = rate_c*det_sed(i, j)
            amt_fe = rate_c*detfe_sed(i, j)
            rc = amt_c/dt
            ! benthic denitrification
            dn = 0.0_wp
            fden = 0.0_wp
            if (p%do_benthic_denitrification) then
               o2m = oavg*1.0e3_wp*p%Rho_0
               no3m = navg*1.0e3_wp*p%Rho_0
               frdn = 0.083_wp + 0.21_wp*rdb_sm_pow(0.98_wp, o2m - no3m)
               if (ieee_is_finite(frdn)) then
                  frdn = min(WL_DENIT_MAX, frdn)
               else
                  frdn = WL_NAN
               end if
               dn = rc*frdn
               fden = frdn*122.0_wp/94.0_wp
            end if
            gn = rc*WL_N2C - dn
            go2 = -rc*WL_O2C*(1.0_wp - fden)
            gfe = amt_fe/dt
            ! pore-water calcite saturation: bottom DIC + the sediment carbon over `bottom_thickness`
            tt = tavg
            sp = savg
            if (convert) then
               tt = pt_from_ct(sp, tt)
               sp = sp_from_sr(sp)
            end if
            phos = navg/16.0_wp
            if (ieee_is_finite(phos)) phos = max(phos, 0.0_wp)    ! a NaN stays NaN and fails the solve
            call wl_carbonate_cell(tt, sp, davg + det_sed(i, j)/(p%bottom_thickness*p%Rho_0), aavg, phos, sil, &
                                   depth, r_h, r_co2, r_hco3, r_co3, r_oc, r_oa, r_al, r_pco2, nit, good)
            if (.not. good) bad(i, j) = 1.0_wp
            omsed = r_oc
            fac = WL_NAN
            if (ieee_is_finite(omsed)) fac = max(1.0_wp - p%omegamax_sed, 1.0_wp - omsed)
            dcal = p%caco3lrem_sed*ft*rdb_sm_pow(fac, 4.5_wp)
            amt_ca = WL_NAN
            if (ieee_is_finite(dcal)) amt_ca = min(1.0_wp, dt*dcal)*caco3_sed(i, j)
            dcal = amt_ca/dt
            ! deposit into the bed layer, then the pools
            no3(i, j, kb) = rdb_conc_add_source(no3(i, j, kb), h(i, j, kb), gn*dtr)
            o2(i, j, kb) = rdb_conc_add_source(o2(i, j, kb), h(i, j, kb), go2*dtr)
            dic(i, j, kb) = rdb_conc_add_source(dic(i, j, kb), h(i, j, kb), (rc + dcal)*dtr)
            alk(i, j, kb) = rdb_conc_add_source(alk(i, j, kb), h(i, j, kb), (-gn + 2.0_wp*dcal)*dtr)
            fe(i, j, kb) = rdb_conc_add_source(fe(i, j, kb), h(i, j, kb), gfe*dtr)
            det_sed(i, j) = det_sed(i, j) - amt_c
            detfe_sed(i, j) = detfe_sed(i, j) - amt_fe
            caco3_sed(i, j) = caco3_sed(i, j) - amt_ca
         end if
      end do
   end subroutine wl_sed_remin_impl

   subroutine wl_sed_count_failed(nx, ny, is, ie, js, je, bad, nfail)
      !! Number of cells of the OWNED range `is:ie, js:je` flagged by `wl_sed_remin_impl` (its pore-water
      !! carbonate solve failed). Ghost cells are not counted: the caller reduces over ranks.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: bad(nx, ny)
      integer, intent(out) :: nfail
      integer :: i, j

      nfail = 0
      !$omp target teams distribute parallel do collapse(2) reduction(+:nfail)
      do j = js, je
         do i = is, ie
            if (bad(i, j) > 0.5_wp) nfail = nfail + 1
         end do
      end do
   end subroutine wl_sed_count_failed

   subroutine wl_bury_impl(nx, ny, nz, p, dt, h, o2, dep_det, dep_detfe, dep_caco3, det_sed, detfe_sed, &
                           caco3_sed, bury_c, bury_fe, bury_caco3)
      !! Buried fraction of detritus and CaCO3 `0.013 + 0.53 f**2/(7+f)**2`, `f` in mmol C m-2 DAY-1 (Dunne et
      !! al. 2007; the reference's units); of iron `ffeburymin + (max-min)*(1 - tanh(f/O2))`, O2 in mmol m-3.
      !! What left the bed layer this step (`dep_*`, mol m-2): the buried share goes to the ledgers, the
      !! rest to the sediment pools. Without `do_burial` nothing is buried. `o2` is the oxygen of the
      !! first live layer from the bed (mmol m-3 = `o2 * 1e3 * Rho_0`), as the caller has it: after the
      !! sediment fluxes and the diffusion solve. The reference reads the bottom-water oxygen before them
      !! (`sedo2`); that is the whole of the iron-pool difference to the reference (`test_wombatlite_sink`,
      !! `ORACLE_RTOL_FE`).
      integer, intent(in) :: nx, ny, nz
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: h(nx, ny, nz), o2(nx, ny, nz)
      real(wp), intent(in) :: dep_det(nx, ny), dep_detfe(nx, ny), dep_caco3(nx, ny)
      real(wp), intent(inout) :: det_sed(nx, ny), detfe_sed(nx, ny), caco3_sed(nx, ny)
      real(wp), intent(inout) :: bury_c(nx, ny), bury_fe(nx, ny), bury_caco3(nx, ny)
      integer :: i, j, kb
      real(wp) :: forg, fbury, ffe, o2m, ratio

      do concurrent(j=1:ny, i=1:nx) local(kb, forg, fbury, ffe, o2m, ratio)
         kb = rdb_vl_first_live_up(nx, ny, nz, h, i, j, 1)
         if (rdb_vl_is_live(h(i, j, kb))) then
            fbury = 0.0_wp
            ffe = 0.0_wp
            if (p%do_burial) then
               ! carbon rain rate in mmol C m-2 day-1 (Dunne et al., 2007)
               forg = dep_det(i, j)/dt*1.0e3_wp*86400.0_wp
               fbury = 0.013_wp + 0.53_wp*forg*forg/((7.0_wp + forg)*(7.0_wp + forg))
               o2m = o2(i, j, kb)*1.0e3_wp*p%Rho_0
               if (.not. ieee_is_finite(o2m)) then
                  ratio = WL_NAN     ! a NaN oxygen must not give a finite iron burial fraction
               else if (o2m > 0.0_wp) then
                  ratio = forg/o2m
               else
                  ratio = WL_RATIO_ANOXIC
               end if
               ffe = p%ffeburymin + (p%ffeburymax - p%ffeburymin)*(1.0_wp - rdb_sm_tanh(ratio))
            end if
            bury_c(i, j) = bury_c(i, j) + dep_det(i, j)*fbury
            bury_fe(i, j) = bury_fe(i, j) + dep_detfe(i, j)*ffe
            bury_caco3(i, j) = bury_caco3(i, j) + dep_caco3(i, j)*fbury
            det_sed(i, j) = det_sed(i, j) + dep_det(i, j)*(1.0_wp - fbury)
            detfe_sed(i, j) = detfe_sed(i, j) + dep_detfe(i, j)*(1.0_wp - ffe)
            caco3_sed(i, j) = caco3_sed(i, j) + dep_caco3(i, j)*(1.0_wp - fbury)
         end if
      end do
   end subroutine wl_bury_impl

#include "rdb_vanished_layer.inc"
#include "rdb_tracer_conc.inc"
#include "rdb_face_thick.inc"
#include "rdb_safe_math_core.inc"
#include "rdb_safe_math_pow.inc"
#include "rdb_safe_math_hyp.inc"

end module rdb_wombatlite_sink
