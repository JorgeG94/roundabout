!! WOMBAT-lite ecosystem: the cell-local source-minus-sink step of the 13 tracers (no transport).
module rdb_wombatlite_eco
   !! Adapted from WOMBAT-lite (Buchanan et al., CSIRO; ACCESS-NRI GFDL-generic-tracers, CC-BY-4.0,
   !! see LICENSES/CC-BY-4.0-WOMBAT-lite.txt).
   !! The biology of WOMBAT-lite (Buchanan et al., 2025, model description): nutrient limitation
   !! (Wickman et al., 2024; Droop quota), Eppley temperature factors, light limitation and chlorophyll
   !! synthesis (Geider et al., 1997), iron uptake and chemistry (Liu & Millero, 2002; Aumont et al.,
   !! 2015; Tagliabue et al., 2023), mortality, grazing with prey switching (Gentleman et al., 2003),
   !! CaCO3 production and dissolution (Lehmann & Bach, 2025; Kwon et al., 2024), nitrogen fixation.
   !! Light and carbonate are computed once per source step and held over the sub-steps (OM3 parity).
   !!
   !! Time stepping (the description gives the tendencies, not the scheme): `nint(dt/dt_npzd)` (>= 1)
   !! sub-steps, each a pool-by-pool semi-implicit (Patankar, 1980; Burchard et al., 2003) update:
   !! production explicit from the sub-step-start state, a loss in the pool itself implicit,
   !! `B_new = B*/(1 + dt k)`. Pool order: phy, pchl, zoo, zoofe, det, no3, dFe, phyfe, detfe, o2, caco3,
   !! dic, alk; later pools use the rates back-calculated from earlier pools' NEW values. Negative
   !! pools are carried through (never clipped); rates use the pools floored at 0.
   !!
   !! Where the description is silent or disagrees with the reference the REFERENCE is followed (OM3
   !! parity); each place is marked `Parity` at the code: chlorophyll
   !! target, ligand constants and scavenging, coagulation, PIC:POC, O2:C = 164/122, the dissolved-iron
   !! floor on every level of columns deeper than 200 m, fixation adding nitrate but not alkalinity, and
   !! total iron not conserved while CaCO3 > 0. Dead layers are skipped, where the reference runs them.
   !! A cell with a non-finite input leaves with all 13 pools NaN. Device contract: `wl_eco_cell` is
   !! `pure`, `!$acc routine seq`; kernels are explicit-shape `do concurrent`; transcendentals via
   !! `rdb_safe_math`; the parameter bundle is passed by value.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_constants, only: wp, H_VANISHED
   use rdb_safe_math, only: safe_exp, safe_log, safe_pow, safe_tanh
#ifdef LFORTRAN_PASSING
   use rdb_wombatlite_types, only: wl_params_t, wl_dgmap_t, WL_NAN, WL_NO3, WL_PHY, WL_PHYFE, WL_O2, &
                                   WL_ZOO, WL_ZOOFE, WL_DET, WL_DETFE, WL_CACO3, WL_DIC, WL_ALK, WL_FE, &
                                   WL_PCHL, WL_DG_NPP3D, WL_DG_ZSP3D, WL_DG_PHY_MU, WL_DG_PCHL_MU, WL_DG_PHYGROW, &
                                   WL_DG_PHYMORL, WL_DG_PHYMORQ, WL_DG_PHY_LPAR, WL_DG_PHY_LNIT, WL_DG_PHY_LFER, &
                                   WL_DG_PHY_DFEUPT, WL_DG_ZOOEPS, WL_DG_ZOOGRAZPHY, WL_DG_ZOOGRAZDET, &
                                   WL_DG_DETREMI, WL_DG_PIC2POC, WL_DG_FESOURCES, WL_DG_FESINKS
#else
   use rdb_wombatlite_diags, only: WL_NDG
   use rdb_wombatlite_types, only: wl_params_t, wl_dgmap_t, WL_NAN, WL_NTRACER, WL_NO3, WL_PHY, WL_PHYFE, WL_O2, &
                                   WL_ZOO, WL_ZOOFE, WL_DET, WL_DETFE, WL_CACO3, WL_DIC, WL_ALK, WL_FE, &
                                   WL_PCHL, WL_DG_NPP3D, WL_DG_ZSP3D, WL_DG_PHY_MU, WL_DG_PCHL_MU, WL_DG_PHYGROW, &
                                   WL_DG_PHYMORL, WL_DG_PHYMORQ, WL_DG_PHY_LPAR, WL_DG_PHY_LNIT, WL_DG_PHY_LFER, &
                                   WL_DG_PHY_DFEUPT, WL_DG_ZOOEPS, WL_DG_ZOOGRAZPHY, WL_DG_ZOOGRAZDET, &
                                   WL_DG_DETREMI, WL_DG_PIC2POC, WL_DG_FESOURCES, WL_DG_FESINKS
#endif
   implicit none

#ifdef LFORTRAN_PASSING
   integer, parameter :: WL_NTRACER = 13
      !! LFortran 0.64 workaround (an imported parameter used as an explicit-shape dummy bound
      !! inside a PURE call becomes an impure getter): `rdb_wombatlite_types :: WL_NTRACER`, the
      !! `x` bound of `wl_eco_cell`. Keep in sync (=13).
   integer, parameter :: WL_NDG = 18
      !! The same workaround for `rdb_wombatlite_diags :: WL_NDG`, the `dgc` bound of `wl_eco_cell_diag`.
      !! Keep in sync (=18).
#endif
   private

   public :: wl_eco_cell, wl_eco_impl
   public :: wl_eco_cell_diag, wl_eco_diag_impl
   public :: wl_dfe_floor_impl
   public :: wl_nsub

   real(wp), parameter :: WL_EPSI = 1.0e-30_wp
      !! Pure 1/0 armour of the reference (denominators of the limitation, quota and scavenging terms).
   real(wp), parameter :: WL_HP_PH79 = 1.25893e-8_wp
      !! Total-scale [H+] (mol kg-1) of pH 7.9 (= 10**-7.9, rounded as the reference writes it): the
      !! value used where the carbonate solve gave no positive [H+].
   real(wp), parameter :: WL_GRAZ_MIN = 1.0e-10_wp
      !! Prey-capture sum (m3 mmol-1 s-1 scale of `Xzoo`) at or below which grazing is switched off.
   real(wp), parameter :: WL_TRI_TMIN = 15.8_wp
      !! Temperature (degC) above which nitrogen fixation can grow (the fit below is positive only there).
   real(wp), parameter :: WL_DFE_DEPTH = 200.0_wp
      !! Live column thickness (m) above which the dissolved-iron floor applies (on every level).
   real(wp), parameter :: WL_LOG10E = 1.0_wp/2.302585092994045684018_wp
      !! `log10(x) = ln(x) * WL_LOG10E`.

contains

   pure function wl_nsub(dt, dt_npzd) result(n)
      !! Ecosystem sub-steps of one source call: `max(1, nint(dt/dt_npzd))` (round half away from zero).
      real(wp), intent(in) :: dt, dt_npzd
      integer :: n
      n = max(1, nint(dt/dt_npzd))
   end function wl_nsub

   ! One source text, two kernels: `wl_eco_impl` (the ecosystem step alone) and `wl_eco_diag_impl` (the same
   ! step that also publishes the process rates, `WL_ECO_DIAG`). The caller picks one on the host. A device
   ! kernel's register allocation is fixed per kernel, so the rate bookkeeping must not exist in the plain one.
#undef WL_ECO_DIAG
#define WL_ECO_CELL_NAME wl_eco_cell
#define WL_ECO_IMPL_NAME wl_eco_impl
#include "rdb_wombatlite_eco_body.inc"
#undef WL_ECO_CELL_NAME
#undef WL_ECO_IMPL_NAME

#define WL_ECO_DIAG
#define WL_ECO_CELL_NAME wl_eco_cell_diag
#define WL_ECO_IMPL_NAME wl_eco_diag_impl
#include "rdb_wombatlite_eco_body.inc"
#undef WL_ECO_CELL_NAME
#undef WL_ECO_IMPL_NAME
#undef WL_ECO_DIAG

   subroutine wl_dfe_floor_impl(nx, ny, nz, p, h, fe)
      !! Dissolved-iron floor `dfefloor` (umol m-3) on EVERY live level of a column whose live
      !! thickness exceeds 200 m (OM3 parity: the description says "below 200 m"). A
      !! non-finite value is left as it is.
      integer, intent(in) :: nx, ny, nz
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: h(nx, ny, nz)
      real(wp), intent(inout) :: fe(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: depth, flr

      flr = p%dfefloor*1.0e-6_wp/p%Rho_0
      do concurrent(j=1:ny, i=1:nx) local(k, depth)
         depth = 0.0_wp
         do k = 1, nz
            if (rdb_vl_is_live(h(i, j, k))) depth = depth + h(i, j, k)
         end do
         if (depth > WL_DFE_DEPTH) then
            do k = 1, nz
               if (rdb_vl_is_live(h(i, j, k))) then
                  if (ieee_is_finite(fe(i, j, k))) fe(i, j, k) = max(fe(i, j, k), flr)
               end if
            end do
         end if
      end do
   end subroutine wl_dfe_floor_impl

#include "rdb_vanished_layer.inc"

end module rdb_wombatlite_eco
