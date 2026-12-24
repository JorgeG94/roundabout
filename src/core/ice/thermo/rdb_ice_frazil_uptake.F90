!! Frazil-heat-bank spend: new-ice formation from the ocean-side supercooling bank (SIS2 port).
module rdb_ice_frazil_uptake
   !! Port of `add_frazil_SIS2` (SIS2_ice_thm.F90, Apache-2.0), bulk-salinity mode only. Spends the
   !! WHOLE per-cell frazil bank (`ocean_sea_ice_t%frazil_heat`, banked by `rdb_ice_frazil`) once per
   !! thermo step by depositing new ice mass, split evenly across the `nk_ice` layers of one category.
   !!
   !! **TRAP #1.** The ocean-water enthalpy consumed by the freeze is the LIQUID form
   !! `ice_enthalpy_liquid(sst, s_surf)`, never the frozen `ice_enth_from_ts` (see `rdb_ice_column`).
   !! **TRAP #2.** `enth_ice`/`sal_ice` are BOTTOM-UP but the bank is spent TOP-DOWN; the flip happens
   !! only inside `ice_frazil_uptake_column`.
   !! **Two modes.** `ncat == 1` (`ice_frazil_uptake_impl`): all frazil ice goes to category 1, per unit
   !! CELL area. `ncat > 1` (`ice_frazil_uptake_multicat_impl`): the bank annexes open water into the
   !! thinnest occupied-or-empty category at constant mass, then spends per unit ICE area. SIS2's
   !! default thin-category filling mode is NOT ported.
   !! **Salt.** Virtual-flux convention: `salt_flux_diag = (m_frozen*s_surf - salt_to_ice)/dt_therm`.
   !! The ocean's water mass is not reduced. It goes negative when `s_surf < ICE_BULK_SALINITY`
   !! (freezing freshens locally), as in SIS2; it is not clamped.
   !! **Energy.** `Q_heat` is NOT written here: the surface clamp already credited the frazil latent
   !! heat, and spending it as ice latent heat closes that exchange. A second write would double-count.
   !!
   !! Outer shim, flat impl and `!$acc routine seq` column worker, as in `rdb_ice_frazil`.
   use rdb_constants, only: H_DIV_EPS, wp, H_VANISHED
   use rdb_eos, only: eos_t, eos_freezing_point, TS_CONS_ABS
   use rdb_grid, only: hgrid_t
   use rdb_ice_column, only: ICE_BULK_SALINITY, ICE_NK_MAX
   use rdb_ice_enthalpy, only: ICE_LAT_FUS, ICE_LIQ_LIM, ice_enthalpy_liquid, &
                               ice_enth_from_ts, ice_t_freeze
   use rdb_ice_mass, only: ice_rebalance_layers
   use rdb_ice_state, only: ocean_sea_ice_t, ice_select_mask
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_teos10_convert, only: pt_from_ct, sp_from_sr
   implicit none
   private

   public :: ice_frazil_uptake

   real(wp), parameter, public :: ICE_FRAZIL_T_OFFSET = 0.5_wp
      !! SIS2 `frazil_temp_offset` default (degC) — SIS2_ice_thm.F90:130.
      !! The per-layer frazil crystal forms `ICE_FRAZIL_T_OFFSET` degC
      !! BELOW the local layer freezing point, matching the observed
      !! slight supercooling of newly nucleated frazil ice.

contains

   subroutine ice_frazil_uptake(grid, eos, ms, ice, dt_therm)
      !! Outer shim (outer-shim + flat-impl pattern): dereference the tracer registry
      !! (`ms%tracers(idx)%c`) on the HOST and forward bare arrays to the device kernel (NVHPC stdpar
      !! cannot follow the array-of-derived-types indirection inside a do-concurrent body, as in
      !! `ice_frazil_accumulate`).  No-op when either S or T is unregistered.
      !!
      !! Dispatch (module docstring): `ncat==1` calls `ice_frazil_uptake_impl`, `ncat>1` calls
      !! `ice_frazil_uptake_multicat_impl`.  The branch lives ONLY here, never inside a kernel.
      type(hgrid_t), intent(in) :: grid
      type(eos_t), intent(in) :: eos
      type(multilayer_state_t), intent(in), target :: ms
         !! READ-ONLY: SST/SSS are SAMPLED here, never written — the
         !! ocean-side effect of the uptake (brine rejection) arrives
         !! only via `Q_salt` on the NEXT thermo window, through
         !! `ice_ocean_brine_flux` + `ocean_surface_flux_apply_tracers`.
      type(ocean_sea_ice_t), intent(inout), target :: ice
      real(wp), intent(in) :: dt_therm
         !! Effective thermo timestep (s) — `ocean_dyn_t%therm_dt(dt)`.

      integer :: idx_T, idx_S
      real(wp), pointer, contiguous :: open_t(:, :)
         !! Where sea ice may exist (`ice_select_mask`).

      idx_T = ms%idx_temperature
      idx_S = ms%idx_salinity
      if (idx_T <= 0 .or. idx_S <= 0) return

      call ice_select_mask(ice, ms%wet_mask, open_t)
      if (ice%ncat == 1) then
         call ice_frazil_uptake_impl(ms%tracers(idx_T)%c, ms%tracers(idx_S)%c, &
                                     ms%h_layer, open_t, eos, &
                                     ice%frazil_heat, ice%m_ice, ice%m_snow, &
                                     ice%enth_ice, ice%sal_ice, &
                                     ice%m_frozen_diag, ice%salt_flux_diag, &
                                     dt_therm, grid%nghost, ice%ncat, ice%nk_ice, &
                                     ms%nz_ml, grid%nx_total, grid%ny_total)
      else
         call ice_frazil_uptake_multicat_impl(ms%tracers(idx_T)%c, ms%tracers(idx_S)%c, &
                                              ms%h_layer, open_t, eos, &
                                              ice%frazil_heat, ice%part_size, ice%m_ice, &
                                              ice%m_snow, ice%enth_ice, ice%sal_ice, &
                                              ice%m_frozen_diag, ice%salt_flux_diag, &
                                              dt_therm, grid%nghost, ice%ncat, ice%nk_ice, &
                                              ms%nz_ml, grid%nx_total, grid%ny_total)
      end if
   end subroutine ice_frazil_uptake

   pure subroutine ice_frazil_uptake_impl(c_T, c_S, h_layer, wet_mask, eos, &
                                          frazil_heat, m_ice, m_snow, enth_ice, sal_ice, &
                                          m_frozen_diag, salt_flux_diag, &
                                          dt_therm, nghost, ncat, nk, nz, nx, ny)
      !! Device kernel over PHYSICAL cells (same contract as `ice_frazil_accumulate_impl`). Per wet,
      !! non-vanished, banked cell: sample SST/SSS at `k = nz`, spend the WHOLE bank on category 1's
      !! column via `ice_frazil_uptake_column`, and reset `frazil_heat` to 0. The per-cell diags
      !! (`m_frozen_diag`, `salt_flux_diag`) are zeroed unconditionally first, then set under the gate.
      !! A bank on dry or vanished columns is kept, never discarded. Decl-order; inner `if` gate only.
      integer, intent(in) :: nghost, ncat, nk, nz, nx, ny
      real(wp), intent(in) :: c_T(nx, ny, nz)
      real(wp), intent(in) :: c_S(nx, ny, nz)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: wet_mask(nx, ny)
      type(eos_t), intent(in) :: eos
      real(wp), intent(inout) :: frazil_heat(nx, ny)
      real(wp), intent(inout) :: m_ice(nx, ny, ncat)
      real(wp), intent(inout) :: m_snow(nx, ny, ncat)
      real(wp), intent(inout) :: enth_ice(nx, ny, ncat, nk)
      real(wp), intent(inout) :: sal_ice(nx, ny, ncat, nk)
      real(wp), intent(inout) :: m_frozen_diag(nx, ny)
      real(wp), intent(inout) :: salt_flux_diag(nx, ny)
      real(wp), intent(in) :: dt_therm

      integer :: i, j, i_lo, i_hi, j_lo, j_hi
      integer :: k_sfc
      real(wp) :: h, sst, s_surf, tfw
      logical :: cons
      real(wp) :: m_snow_pt, m_ice_pt, m_frozen_pt, salt_to_ice_pt
      real(wp) :: enth_ice_col(ICE_NK_MAX), sal_ice_col(ICE_NK_MAX)

      cons = eos%ts_convention == TS_CONS_ABS

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) local(k_sfc, h, sst, s_surf, tfw, &
                                                    m_snow_pt, m_ice_pt, m_frozen_pt, &
                                                    salt_to_ice_pt, enth_ice_col, sal_ice_col)
         m_frozen_diag(i, j) = 0.0_wp
         salt_flux_diag(i, j) = 0.0_wp
         k_sfc = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, nz)
         h = h_layer(i, j, k_sfc)
         if (wet_mask(i, j) > 0.5_wp .and. rdb_vl_is_live(h) .and. frazil_heat(i, j) > 0.0_wp) then
            sst = c_T(i, j, k_sfc)
            s_surf = c_S(i, j, k_sfc)
            tfw = eos_freezing_point(eos, s_surf, 0.0_wp)
            if (cons) then
               ! Ice-boundary conversion (IOC/SCOR/IAPSO 2010; McDougall &
               ! Barker 2011): the ice stores theta/SP, so hand it theta, SP
               ! and the theta freezing point (the ice liquidus it is compared
               ! against in the column is theta-based).
               tfw = pt_from_ct(s_surf, tfw)
               sst = pt_from_ct(s_surf, sst)
               s_surf = sp_from_sr(s_surf)
            end if

            m_snow_pt = m_snow(i, j, 1)
            m_ice_pt = m_ice(i, j, 1)
            enth_ice_col(1:nk) = enth_ice(i, j, 1, 1:nk)
            sal_ice_col(1:nk) = sal_ice(i, j, 1, 1:nk)

            call ice_frazil_uptake_column(nk, frazil_heat(i, j), tfw, sst, s_surf, &
                                          m_snow_pt, m_ice_pt, enth_ice_col(1:nk), &
                                          sal_ice_col(1:nk), m_frozen_pt, salt_to_ice_pt)

            m_ice(i, j, 1) = m_ice_pt
            enth_ice(i, j, 1, 1:nk) = enth_ice_col(1:nk)
            sal_ice(i, j, 1, 1:nk) = sal_ice_col(1:nk)
            m_frozen_diag(i, j) = m_frozen_pt
            salt_flux_diag(i, j) = (m_frozen_pt*s_surf - salt_to_ice_pt)/dt_therm
            frazil_heat(i, j) = 0.0_wp
         end if
      end do
   end subroutine ice_frazil_uptake_impl

   pure subroutine ice_frazil_uptake_multicat_impl(c_T, c_S, h_layer, wet_mask, eos, &
                                                   frazil_heat, part_size, m_ice, m_snow, &
                                                   enth_ice, sal_ice, &
                                                   m_frozen_diag, salt_flux_diag, &
                                                   dt_therm, nghost, ncat, nk, nz, nx, ny)
      !! `ncat>1` SIS2 ITD-mode spend (port of SIS2 `SIS_slow_thermo.F90`, non-filling mode). Per banked
      !! cell, with the same gate as `ice_frazil_uptake_impl`:
      !!   1. Annex open water: if `part(0) > 0`, dilute `k_merge` at constant mass (`m_ice`, `m_snow`
      !!      scale by `part(k_merge)/(part(k_merge)+part(0))`; `part(k_merge)` absorbs `part(0)`).
      !!   2. Spend per unit ice area: `frazil_col = frazil_heat/part(k_merge)` on `k_merge`'s column.
      !!   3. Diags are part-weighted back to CELL-area units; `frazil_heat` reset to 0.
      !! Diags are zeroed unconditionally at loop top; inner `if` gate only.
      integer, intent(in) :: nghost, ncat, nk, nz, nx, ny
      real(wp), intent(in) :: c_T(nx, ny, nz)
      real(wp), intent(in) :: c_S(nx, ny, nz)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: wet_mask(nx, ny)
      type(eos_t), intent(in) :: eos
      real(wp), intent(inout) :: frazil_heat(nx, ny)
      real(wp), intent(inout) :: part_size(nx, ny, 0:ncat)
      real(wp), intent(inout) :: m_ice(nx, ny, ncat)
      real(wp), intent(inout) :: m_snow(nx, ny, ncat)
      real(wp), intent(inout) :: enth_ice(nx, ny, ncat, nk)
      real(wp), intent(inout) :: sal_ice(nx, ny, ncat, nk)
      real(wp), intent(inout) :: m_frozen_diag(nx, ny)
      real(wp), intent(inout) :: salt_flux_diag(nx, ny)
      real(wp), intent(in) :: dt_therm

      integer :: i, j, i_lo, i_hi, j_lo, j_hi
      integer :: cat, k_merge
      integer :: k_sfc
      real(wp) :: h, sst, s_surf, tfw, i_part
      logical :: cons
      real(wp) :: m_snow_pt, m_ice_pt, m_frozen_pt, salt_to_ice_pt, frazil_col
      real(wp) :: enth_ice_col(ICE_NK_MAX), sal_ice_col(ICE_NK_MAX)

      cons = eos%ts_convention == TS_CONS_ABS

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) local(k_sfc, h, sst, s_surf, tfw, i_part, &
                                                    cat, k_merge, &
                                                    m_snow_pt, m_ice_pt, m_frozen_pt, &
                                                    salt_to_ice_pt, frazil_col, &
                                                    enth_ice_col, sal_ice_col)
         m_frozen_diag(i, j) = 0.0_wp
         salt_flux_diag(i, j) = 0.0_wp
         k_sfc = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, nz)
         h = h_layer(i, j, k_sfc)
         if (wet_mask(i, j) > 0.5_wp .and. rdb_vl_is_live(h) .and. frazil_heat(i, j) > 0.0_wp) then
            sst = c_T(i, j, k_sfc)
            s_surf = c_S(i, j, k_sfc)
            tfw = eos_freezing_point(eos, s_surf, 0.0_wp)
            if (cons) then
               ! Ice-boundary conversion (IOC/SCOR/IAPSO 2010; McDougall &
               ! Barker 2011): the ice stores theta/SP, so hand it theta, SP
               ! and the theta freezing point (the ice liquidus it is compared
               ! against in the column is theta-based).
               tfw = pt_from_ct(s_surf, tfw)
               sst = pt_from_ct(s_surf, sst)
               s_surf = sp_from_sr(s_surf)
            end if

            ! ---- 1. k_merge scan (SIS2:1124-1129) ----
            k_merge = 1
            do cat = 1, ncat
               if (part_size(i, j, 0) + part_size(i, j, cat) > 0.01_wp) then
                  k_merge = cat
                  exit
               end if
            end do

            ! ---- 2. Open-water annexation (SIS2:1131-1145) ----
            if (part_size(i, j, 0) > 0.0_wp) then
               i_part = 1.0_wp/(part_size(i, j, k_merge) + part_size(i, j, 0))
               m_snow(i, j, k_merge) = (m_snow(i, j, k_merge)*part_size(i, j, k_merge))*i_part
               m_ice(i, j, k_merge) = (m_ice(i, j, k_merge)*part_size(i, j, k_merge))*i_part
               part_size(i, j, k_merge) = part_size(i, j, k_merge) + part_size(i, j, 0)
               part_size(i, j, 0) = 0.0_wp
            end if

            ! ---- 3. Per-ice-area spend (SIS2:1181-1186) ----
            frazil_col = frazil_heat(i, j)/part_size(i, j, k_merge)

            m_snow_pt = m_snow(i, j, k_merge)
            m_ice_pt = m_ice(i, j, k_merge)
            enth_ice_col(1:nk) = enth_ice(i, j, k_merge, 1:nk)
            sal_ice_col(1:nk) = sal_ice(i, j, k_merge, 1:nk)

            call ice_frazil_uptake_column(nk, frazil_col, tfw, sst, s_surf, &
                                          m_snow_pt, m_ice_pt, enth_ice_col(1:nk), &
                                          sal_ice_col(1:nk), m_frozen_pt, salt_to_ice_pt)

            m_ice(i, j, k_merge) = m_ice_pt
            enth_ice(i, j, k_merge, 1:nk) = enth_ice_col(1:nk)
            sal_ice(i, j, k_merge, 1:nk) = sal_ice_col(1:nk)

            ! ---- 4. Diags (per cell) ----
            m_frozen_diag(i, j) = part_size(i, j, k_merge)*m_frozen_pt
            salt_flux_diag(i, j) = part_size(i, j, k_merge) &
                                   *(m_frozen_pt*s_surf - salt_to_ice_pt)/dt_therm
            frazil_heat(i, j) = 0.0_wp
         end if
      end do
   end subroutine ice_frazil_uptake_multicat_impl

   pure subroutine ice_frazil_uptake_column(nk, frazil, tfw, sst, s_surf, m_snow, &
                                            m_ice_tot, enth_ice_bu, sal_ice_bu, &
                                            m_frozen, salt_to_ice)
      !! Per-(cell, category-1) column worker: gather and flip (bottom-up to top-down), spend the whole
      !! `frazil` bank evenly over the `nk` layers, rebalance, scatter and flip back. Port of
      !! `add_frazil_SIS2`, bulk-salinity mode only (`ice_rel_salin` is NOT ported).
      !! The snow slot (`m_snow`, local index 0) is untouched; the spend loop writes only `k = 1..nk`.
      !! With `m_lay(k) = 0` on entry the mixture reduces to `enth_frazil` and `ICE_BULK_SALINITY`. The
      !! SIS2 empty-column reset is not ported (unreachable: a spend always deposits mass).
      !$omp declare target
      integer, intent(in) :: nk
         !! Number of ice layers (declared first — decl-order).
      real(wp), intent(in) :: frazil
         !! Whole per-cell frazil bank to spend this call (J/m² of cell).
      real(wp), intent(in) :: tfw
         !! Seawater freezing temperature at the surface (degC).
      real(wp), intent(in) :: sst
         !! Sea-surface temperature (degC) — feeds the TRAP-#1 liquid
         !! ocean enthalpy.
      real(wp), intent(in) :: s_surf
         !! Sea-surface salinity (PSU) — feeds the TRAP-#1 liquid ocean
         !! enthalpy (unused by the linear formula, kept for call-site
         !! parity with `ice_enthalpy_liquid`).
      real(wp), intent(in) :: m_snow
         !! Snow mass per unit CELL area (kg/m²) — untouched, carried
         !! through only to seed the local column's slot 0.
      real(wp), intent(inout) :: m_ice_tot
         !! Total category-1 ice mass per unit CELL area (kg/m²); in =
         !! prior step, out = post-freeze.
      real(wp), intent(inout) :: enth_ice_bu(nk)
         !! BOTTOM-UP ice specific enthalpies (J/kg) — state order,
         !! `enth_ice_bu(1)` = ice bottom.
      real(wp), intent(inout) :: sal_ice_bu(nk)
         !! BOTTOM-UP ice bulk salinities (PSU) — state order.
      real(wp), intent(out) :: m_frozen
         !! Total new-ice mass formed this call (kg/m² of cell).
      real(wp), intent(out) :: salt_to_ice
         !! Salt content retained by the new ice (g/m² of cell) —
         !! `m_frozen * ICE_BULK_SALINITY`.

      real(wp) :: m_lay(0:ICE_NK_MAX), enthalpy(0:ICE_NK_MAX), salin(0:ICE_NK_MAX)
      real(wp) :: frazil_per_layer, enth_ocean, min_denth, t_frazil, enth_frazil, m_frazil
      real(wp) :: mtot_ice
      integer :: k

      ! ---- Gather + flip (TRAP #2): bottom-up state -> top-down local ----
      do k = 1, nk
         enthalpy(k) = enth_ice_bu(nk + 1 - k)
         salin(k) = sal_ice_bu(nk + 1 - k)
      end do
      m_lay(0) = m_snow
      enthalpy(0) = 0.0_wp
      salin(0) = 0.0_wp
      do k = 1, nk
         m_lay(k) = m_ice_tot/real(nk, wp)
      end do

      ! ---- Spend the whole bank, evenly split, top-down (SIS2:1402) ----
      frazil_per_layer = frazil/real(nk, wp)
      enth_ocean = ice_enthalpy_liquid(sst, s_surf)   ! TRAP #1
      min_denth = ICE_LAT_FUS*(1.0_wp - ICE_LIQ_LIM)
      m_frozen = 0.0_wp
      salt_to_ice = 0.0_wp
      do k = 1, nk
         t_frazil = min(tfw, ice_t_freeze(salin(k)) - ICE_FRAZIL_T_OFFSET)
         enth_frazil = min(ice_enth_from_ts(t_frazil, salin(k)), enth_ocean - min_denth)
         m_frazil = frazil_per_layer/(enth_ocean - enth_frazil)
         enthalpy(k) = (m_lay(k)*enthalpy(k) + m_frazil*enth_frazil)/(m_lay(k) + m_frazil)
         salin(k) = (m_lay(k)*salin(k) + m_frazil*ICE_BULK_SALINITY)/(m_lay(k) + m_frazil)
         m_lay(k) = m_lay(k) + m_frazil
         m_frozen = m_frozen + m_frazil
         salt_to_ice = salt_to_ice + m_frazil*ICE_BULK_SALINITY
      end do

      call ice_rebalance_layers(nk, m_lay(0:nk), enthalpy(0:nk), salin(0:nk), mtot_ice)

      ! ---- Scatter + flip back: top-down local -> bottom-up state ----
      m_ice_tot = mtot_ice
      do k = 1, nk
         enth_ice_bu(nk + 1 - k) = enthalpy(k)
         sal_ice_bu(nk + 1 - k) = salin(k)
      end do
   end subroutine ice_frazil_uptake_column

#include "rdb_vanished_layer.inc"

#include "rdb_tracer_conc.inc"

end module rdb_ice_frazil_uptake
