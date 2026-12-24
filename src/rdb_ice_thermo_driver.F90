!! Driver-facing ice thermodynamics: run the column step, reduce the per-(cell,cat) exchange into
!! the ocean-coupling seam diags.
module rdb_ice_thermo_driver
   !! Bridges the column outputs into the ocean-coupling seam: runs `ice_thermo_columns`, then reduces
   !! `h2o_ocn_to_ice`, `h2o_ice_to_ocn` and `heat_to_ocn` over categories into the per-cell
   !! `heat_flux_diag`, `m_melt_diag`, and the net-melt salt added to `salt_flux_diag`:
   !!   Q_heat = sum_cat(heat_to_ocn)/dt_therm - fb        [W/m^2, +down]
   !!   m_net  = sum_cat(h2o_ocn_to_ice - h2o_ice_to_ocn)  [kg/m^2, +freeze]
   !!   salt  += m_net*(s_surf - ICE_BULK_SALINITY)/dt_therm   (ADD, not set)
   !!   sw_thru_diag = sum_cat(sw_thru)                    [W/m^2, +down]
   !! `sw_thru_diag` is kept OUT of `heat_flux_diag` (non-shortwave heat only); `ice_ocean_sw_flux`
   !! delivers it so the energy reaches `Q_heat` once in either component mode.
   !!
   !! Ordering (driver-enforced): runs AFTER `ice_frazil_uptake`, which overwrites `salt_flux_diag`;
   !! this module ADDS its net-melt term and never zeroes `salt_flux_diag`.
   !!
   !! fb guard: the column folds `fb` into `bmelt` (`rdb_ice_column` TRAP #3), so `fb` enters the energy
   !! accounting only in the `Q_heat` formula above.
   !!
   !! Multicat (`ncat > 1`): `ice%fb_part_sum` is filled BEFORE the columns run, with the PRE-column gate,
   !! so a category that melts out this step is still counted in the weight it was charged `fb` under.
   !!
   !! Snowfall: `ice_snow_part_ocn_fill_impl` runs under the same PRE-column contract when
   !! `ice%has_snowfall`; `rdb_ice_snow` delivers the ocean share after this step. Snow-ice flooding is
   !! column-internal and is not reduced here.
   use rdb_constants, only: wp, H_VANISHED
   use rdb_eos, only: eos_t
   use rdb_grid, only: hgrid_t
   use rdb_ice_column, only: ice_thermo_columns, ICE_BULK_SALINITY, ICE_RHO_ICE
   use rdb_ice_state, only: ocean_sea_ice_t, ice_select_mask
   use rdb_multilayer_state, only: multilayer_state_t
   implicit none
   private
   public :: ice_thermo_driver_step
contains

   subroutine ice_thermo_driver_step(grid, eos, ms, ice, dt_therm)
      !! Outer shim (outer-shim + flat-impl pattern): `ms`/`eos` are accepted for call-site parity with the
      !! other thermo-cadence kernels (`ice_compute_basal_flux`, `ice_frazil_uptake`), though this step
      !! reads its ocean-surface sample from the `ice%sst_seam`/`ssurf_seam`/`tfw_seam` scratch filled by
      !! `ice_compute_basal_flux` earlier in the same window.  `eos` is unused.
      type(hgrid_t), intent(in) :: grid
      type(eos_t), intent(in) :: eos
      type(multilayer_state_t), intent(in), target :: ms
      type(ocean_sea_ice_t), intent(inout), target :: ice
      real(wp), intent(in) :: dt_therm
         !! Effective thermo timestep (s) — `ocean_dyn_t%therm_dt(dt)`.
      real(wp), pointer, contiguous :: open_t(:, :)
         !! Where sea ice may exist (`ice_select_mask`).

      associate (unused => eos)
      end associate

      call ice_select_mask(ice, ms%wet_mask, open_t)
      if (ice%ncat > 1) then
         call ice_fb_part_sum_fill_impl(open_t, ice%part_size, ice%m_ice, ice%fb_part_sum, &
                                        grid%nghost, ice%ncat, grid%nx_total, grid%ny_total)
      end if

      if (ice%has_snowfall) then
         call ice_snow_part_ocn_fill_impl(open_t, ice%part_size, ice%m_ice, &
                                          ice%snow_part_ocn, grid%nghost, ice%ncat, &
                                          grid%nx_total, grid%ny_total)
      end if

      call ice_thermo_columns(grid%nghost, grid%nx_total, grid%ny_total, &
                              ice%ncat, ice%nk_ice, dt_therm, ice%snow_ice, open_t, &
                              ice%m_ice, ice%m_snow, ice%enth_ice, ice%enth_snow, &
                              ice%sal_ice, ice%atm_sf0, ice%atm_dsfdt, ice%atm_sw_dn, &
                              ice%atm_fprec, ice%tfw_seam, ice%fb, ice%sst_seam, &
                              ice%ssurf_seam, ice%tsurf_out, ice%h2o_ocn_to_ice, &
                              ice%h2o_ice_to_ocn, ice%heat_to_ocn, ice%sw_thru, &
                              ice%snow_to_ice, ice%melt_top_ice, ice%melt_bot_ice)

      ! CICE-named window masses (diag `congel`/`meltt`/`meltb`/`snoice`/
      ! `frazil`/`dvidtt`): the window length is recorded host-side so the
      ! rate fills can divide by it, and the per-cell part-weighted masses
      ! are written fresh on every thermo step (zero on land/ghost).
      ice%dt_win = dt_therm
      call ice_thermo_window_mass_impl(open_t, ice%part_size, ice%h2o_ocn_to_ice, &
                                       ice%melt_top_ice, ice%melt_bot_ice, ice%snow_to_ice, &
                                       ice%m_congel_win, ice%m_meltt_win, ice%m_meltb_win, &
                                       ice%m_snoice_win, grid%nghost, ice%ncat, &
                                       grid%nx_total, grid%ny_total)

      if (ice%ncat == 1) then
         call ice_thermo_driver_reduce_impl(open_t, ice%h2o_ocn_to_ice, &
                                            ice%h2o_ice_to_ocn, ice%heat_to_ocn, &
                                            ice%sw_thru, ice%ssurf_seam, ice%fb, &
                                            ice%heat_flux_diag, ice%sw_thru_diag, &
                                            ice%m_melt_diag, &
                                            ice%salt_flux_diag, dt_therm, grid%nghost, &
                                            ice%ncat, grid%nx_total, grid%ny_total)
      else
         call ice_thermo_driver_reduce_multicat_impl(open_t, ice%part_size, &
                                                     ice%h2o_ocn_to_ice, ice%h2o_ice_to_ocn, &
                                                     ice%heat_to_ocn, ice%sw_thru, &
                                                     ice%ssurf_seam, ice%fb, &
                                                     ice%fb_part_sum, &
                                                     ice%heat_flux_diag, ice%sw_thru_diag, &
                                                     ice%m_melt_diag, &
                                                     ice%salt_flux_diag, dt_therm, grid%nghost, &
                                                     ice%ncat, grid%nx_total, grid%ny_total)
      end if
   end subroutine ice_thermo_driver_step

   pure subroutine ice_thermo_window_mass_impl(wet_mask, part_size, h2o_ocn_to_ice, &
                                               melt_top_ice, melt_bot_ice, snow_to_ice, &
                                               m_congel_win, m_meltt_win, m_meltb_win, &
                                               m_snoice_win, nghost, ncat, nx, ny)
      !! Part-weighted per-cell window masses (kg/m^2 of CELL) for the
      !! CICE-named rate diagnostics: `congel` (basal congelation,
      !! `h2o_ocn_to_ice`), `meltt`/`meltb` (ICE-only top/bottom melt, the
      !! snow share excluded), `snoice` (snow-to-ice conversion). Weight
      !! is `part_size` at ncat>1 and 1 at ncat==1 (the lumped convention
      !! of the existing reduces). Every entry is written unconditionally:
      !! wet interior cells get the sum, land/ghost/ice-free cells get 0,
      !! so a stale window never leaks into the rate fills.
      !! Decl-order: integer dims before the explicit-shape arrays.
      integer, intent(in) :: nghost, ncat, nx, ny
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(in) :: part_size(nx, ny, 0:ncat)
      real(wp), intent(in) :: h2o_ocn_to_ice(nx, ny, ncat)
      real(wp), intent(in) :: melt_top_ice(nx, ny, ncat)
      real(wp), intent(in) :: melt_bot_ice(nx, ny, ncat)
      real(wp), intent(in) :: snow_to_ice(nx, ny, ncat)
      real(wp), intent(inout) :: m_congel_win(nx, ny)
      real(wp), intent(inout) :: m_meltt_win(nx, ny)
      real(wp), intent(inout) :: m_meltb_win(nx, ny)
      real(wp), intent(inout) :: m_snoice_win(nx, ny)

      integer :: i, j, cat, i_lo, i_hi, j_lo, j_hi
      real(wp) :: w, s_cg, s_mt, s_mb, s_sn

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) local(cat, w, s_cg, s_mt, s_mb, s_sn)
         m_congel_win(i, j) = 0.0_wp
         m_meltt_win(i, j) = 0.0_wp
         m_meltb_win(i, j) = 0.0_wp
         m_snoice_win(i, j) = 0.0_wp
         if (wet_mask(i, j) > 0.5_wp) then
            s_cg = 0.0_wp
            s_mt = 0.0_wp
            s_mb = 0.0_wp
            s_sn = 0.0_wp
            do cat = 1, ncat
               if (ncat == 1) then
                  w = 1.0_wp
               else
                  w = part_size(i, j, cat)
               end if
               s_cg = s_cg + w*h2o_ocn_to_ice(i, j, cat)
               s_mt = s_mt + w*melt_top_ice(i, j, cat)
               s_mb = s_mb + w*melt_bot_ice(i, j, cat)
               s_sn = s_sn + w*snow_to_ice(i, j, cat)
            end do
            m_congel_win(i, j) = s_cg
            m_meltt_win(i, j) = s_mt
            m_meltb_win(i, j) = s_mb
            m_snoice_win(i, j) = s_sn
         end if
      end do
   end subroutine ice_thermo_window_mass_impl

   pure subroutine ice_fb_part_sum_fill_impl(wet_mask, part_size, m_ice, fb_part_sum, &
                                             nghost, ncat, nx, ny)
      !! Fill `fb_part_sum(i,j) = Σ_c part_size(i,j,c)` restricted to
      !! categories passing the column's OWN entry gate
      !! (`m_ice(i,j,c) > ICE_RHO_ICE*H_VANISHED`) — MUST run BEFORE
      !! `ice_thermo_columns` mutates `m_ice` (module docstring). Device
      !! kernel over PHYSICAL cells, inner `if`/serial `do cat` — never a
      !! masked `do concurrent` header.
      !!
      !! Decl-order: all integer dims declared before the explicit-shape
      !! arrays that use them.
      integer, intent(in) :: nghost, ncat, nx, ny
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(in) :: part_size(nx, ny, 0:ncat)
      real(wp), intent(in) :: m_ice(nx, ny, ncat)
      real(wp), intent(inout) :: fb_part_sum(nx, ny)

      integer :: i, j, cat, i_lo, i_hi, j_lo, j_hi

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) local(cat)
         fb_part_sum(i, j) = 0.0_wp
         if (wet_mask(i, j) > 0.5_wp) then
            do cat = 1, ncat
               if (m_ice(i, j, cat) > ICE_RHO_ICE*H_VANISHED) then
                  fb_part_sum(i, j) = fb_part_sum(i, j) + part_size(i, j, cat)
               end if
            end do
         end if
      end do
   end subroutine ice_fb_part_sum_fill_impl

   pure subroutine ice_snow_part_ocn_fill_impl(wet_mask, part_size, m_ice, snow_part_ocn, &
                                               nghost, ncat, nx, ny)
      !! Fill `snow_part_ocn(i,j)`, the ice-free share a uniform snowfall lands on, under the PRE-column
      !! contract: run BEFORE `ice_thermo_columns` mutates `m_ice`, with the column's own gate.
      !! At `ncat==1` the share is binary (1 if the cell has no ice). At `ncat>1` it is
      !! `1 - sum_{c: gate passes} part_size(c)`, clamped at 0; categories failing the gate but carrying
      !! `part_size > 0` count toward the ocean share. Decl-order; inner `if`/serial `do cat` only.
      integer, intent(in) :: nghost, ncat, nx, ny
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(in) :: part_size(nx, ny, 0:ncat)
      real(wp), intent(in) :: m_ice(nx, ny, ncat)
      real(wp), intent(inout) :: snow_part_ocn(nx, ny)

      integer :: i, j, cat, i_lo, i_hi, j_lo, j_hi
      real(wp) :: cover

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) local(cat, cover)
         snow_part_ocn(i, j) = 0.0_wp
         if (wet_mask(i, j) > 0.5_wp) then
            if (ncat == 1) then
               if (m_ice(i, j, 1) > ICE_RHO_ICE*H_VANISHED) then
                  snow_part_ocn(i, j) = 0.0_wp
               else
                  snow_part_ocn(i, j) = 1.0_wp
               end if
            else
               cover = 0.0_wp
               do cat = 1, ncat
                  if (m_ice(i, j, cat) > ICE_RHO_ICE*H_VANISHED) then
                     cover = cover + part_size(i, j, cat)
                  end if
               end do
               snow_part_ocn(i, j) = max(0.0_wp, 1.0_wp - cover)
            end if
         end if
      end do
   end subroutine ice_snow_part_ocn_fill_impl

   pure subroutine ice_thermo_driver_reduce_impl(wet_mask, h2o_ocn_to_ice, h2o_ice_to_ocn, &
                                                 heat_to_ocn, sw_thru, ssurf_seam, fb, &
                                                 heat_flux_diag, sw_thru_diag, m_melt_diag, &
                                                 salt_flux_diag, &
                                                 dt_therm, nghost, ncat, nx, ny)
      !! Device kernel over PHYSICAL cells: reduces per-category column outputs into the per-cell
      !! coupling diags. `heat_flux_diag`, `sw_thru_diag`, `m_melt_diag` are zeroed at loop top;
      !! `salt_flux_diag` is NOT (already written this window by `ice_frazil_uptake`), and this kernel
      !! adds its net-melt term, gated on wet. `sw_thru_diag = sum_cat sw_thru` (lumped, no part-weight).
      !! Ice-free wet cells give zero here. Decl-order; inner `if`/serial `do cat` only.
      integer, intent(in) :: nghost, ncat, nx, ny
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(in) :: h2o_ocn_to_ice(nx, ny, ncat)
      real(wp), intent(in) :: h2o_ice_to_ocn(nx, ny, ncat)
      real(wp), intent(in) :: heat_to_ocn(nx, ny, ncat)
      real(wp), intent(in) :: sw_thru(nx, ny, ncat)
      real(wp), intent(in) :: ssurf_seam(nx, ny)
      real(wp), intent(in) :: fb(nx, ny)
      real(wp), intent(inout) :: heat_flux_diag(nx, ny)
      real(wp), intent(inout) :: sw_thru_diag(nx, ny)
      real(wp), intent(inout) :: m_melt_diag(nx, ny)
      real(wp), intent(inout) :: salt_flux_diag(nx, ny)
      real(wp), intent(in) :: dt_therm

      integer :: i, j, cat, i_lo, i_hi, j_lo, j_hi
      real(wp) :: sum_ocn, sum_ice, sum_heat, sum_sw, m_net

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) &
         local(cat, sum_ocn, sum_ice, sum_heat, sum_sw, m_net)
         heat_flux_diag(i, j) = 0.0_wp
         sw_thru_diag(i, j) = 0.0_wp
         m_melt_diag(i, j) = 0.0_wp
         if (wet_mask(i, j) > 0.5_wp) then
            sum_ocn = 0.0_wp
            sum_ice = 0.0_wp
            sum_heat = 0.0_wp
            sum_sw = 0.0_wp
            do cat = 1, ncat
               sum_ocn = sum_ocn + h2o_ocn_to_ice(i, j, cat)
               sum_ice = sum_ice + h2o_ice_to_ocn(i, j, cat)
               sum_heat = sum_heat + heat_to_ocn(i, j, cat)
               sum_sw = sum_sw + sw_thru(i, j, cat)
            end do
            m_net = sum_ocn - sum_ice
            m_melt_diag(i, j) = sum_ice - sum_ocn
            heat_flux_diag(i, j) = sum_heat/dt_therm - fb(i, j)
            sw_thru_diag(i, j) = sum_sw
            salt_flux_diag(i, j) = salt_flux_diag(i, j) &
                                   + m_net*(ssurf_seam(i, j) - ICE_BULK_SALINITY)/dt_therm
         end if
      end do
   end subroutine ice_thermo_driver_reduce_impl

   pure subroutine ice_thermo_driver_reduce_multicat_impl(wet_mask, part_size, h2o_ocn_to_ice, &
                                                          h2o_ice_to_ocn, heat_to_ocn, sw_thru, &
                                                          ssurf_seam, fb, fb_part_sum, &
                                                          heat_flux_diag, sw_thru_diag, &
                                                          m_melt_diag, &
                                                          salt_flux_diag, dt_therm, nghost, &
                                                          ncat, nx, ny)
      !! `ncat>1` SIS2 ITD-mode reduce. Same zero, gate and ordering contract as
      !! `ice_thermo_driver_reduce_impl`, except that per-category sums are part-weighted (the column
      !! outputs are per unit ICE area) and `fb_part_sum*fb` is subtracted instead of `fb`.
      !! `sw_thru_diag = sum_cat part_size*sw_thru`, in its own field. Decl-order; inner `if` only.
      integer, intent(in) :: nghost, ncat, nx, ny
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(in) :: part_size(nx, ny, 0:ncat)
      real(wp), intent(in) :: h2o_ocn_to_ice(nx, ny, ncat)
      real(wp), intent(in) :: h2o_ice_to_ocn(nx, ny, ncat)
      real(wp), intent(in) :: heat_to_ocn(nx, ny, ncat)
      real(wp), intent(in) :: sw_thru(nx, ny, ncat)
      real(wp), intent(in) :: ssurf_seam(nx, ny)
      real(wp), intent(in) :: fb(nx, ny)
      real(wp), intent(in) :: fb_part_sum(nx, ny)
      real(wp), intent(inout) :: heat_flux_diag(nx, ny)
      real(wp), intent(inout) :: sw_thru_diag(nx, ny)
      real(wp), intent(inout) :: m_melt_diag(nx, ny)
      real(wp), intent(inout) :: salt_flux_diag(nx, ny)
      real(wp), intent(in) :: dt_therm

      integer :: i, j, cat, i_lo, i_hi, j_lo, j_hi
      real(wp) :: sum_ocn, sum_ice, sum_heat, sum_sw, m_net

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) &
         local(cat, sum_ocn, sum_ice, sum_heat, sum_sw, m_net)
         heat_flux_diag(i, j) = 0.0_wp
         sw_thru_diag(i, j) = 0.0_wp
         m_melt_diag(i, j) = 0.0_wp
         if (wet_mask(i, j) > 0.5_wp) then
            sum_ocn = 0.0_wp
            sum_ice = 0.0_wp
            sum_heat = 0.0_wp
            sum_sw = 0.0_wp
            do cat = 1, ncat
               sum_ocn = sum_ocn + part_size(i, j, cat)*h2o_ocn_to_ice(i, j, cat)
               sum_ice = sum_ice + part_size(i, j, cat)*h2o_ice_to_ocn(i, j, cat)
               sum_heat = sum_heat + part_size(i, j, cat)*heat_to_ocn(i, j, cat)
               sum_sw = sum_sw + part_size(i, j, cat)*sw_thru(i, j, cat)
            end do
            m_net = sum_ocn - sum_ice
            m_melt_diag(i, j) = sum_ice - sum_ocn
            heat_flux_diag(i, j) = sum_heat/dt_therm - fb_part_sum(i, j)*fb(i, j)
            sw_thru_diag(i, j) = sum_sw
            salt_flux_diag(i, j) = salt_flux_diag(i, j) &
                                   + m_net*(ssurf_seam(i, j) - ICE_BULK_SALINITY)/dt_therm
         end if
      end do
   end subroutine ice_thermo_driver_reduce_multicat_impl

end module rdb_ice_thermo_driver
