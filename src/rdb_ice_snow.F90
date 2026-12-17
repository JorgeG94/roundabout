!! Ice-free share of the snowfall source term, delivered to the ocean (SIS2 port).
module rdb_ice_snow
   !! Complements `rdb_ice_mass%ice_snow_accumulate`: the share of `[ocean.ice] snowfall` landing where
   !! there is no ice (open water, ice-free cells, or categories failing the column's entry gate) melts on
   !! contact with seawater. This module delivers that mass's latent heat and virtual freshening to the
   !! ocean through the `heat_flux_diag`/`salt_flux_diag` seam. Without it, such snowfall would silently
   !! annihilate mass and energy.
   !!
   !! Physics: per unit cell area, `m_ocn = snow_part_ocn*atm_fprec*dt_therm` [kg m-2] arrives as fresh
   !! solid at 0 degC, enthalpy `ENTH_SNOWFALL = -LI` (SIS2 convention). Bringing it to the ocean's liquid
   !! enthalpy `enth_ocean` gives `heat_flux_diag -= m_ocn*(enth_ocean - ENTH_SNOWFALL)/dt_therm`. The fresh
   !! water (`S_snow = 0`) gives `salt_flux_diag -= m_ocn*ssurf_seam/dt_therm`. The ocean's water mass is
   !! not increased (volume-conserving virtual-salt flux).
   !!
   !! Contributor order (mandatory, driver-enforced): runs AFTER `ice_thermo_driver_step` and BEFORE
   !! `ice_ocean_brine_flux`/`ice_ocean_heat_flux`, which overwrite `Q_salt`/`Q_heat`. It ADDS to both
   !! diags and never zeroes them.
   !!
   !! Seam field: `ocean_sea_ice_t%fprec_ocn_diag` [kg m-2 s-1, per cell area]. Scratch, rewritten each
   !! thermo window, not restart-carried.
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ice_enthalpy, only: ICE_ENTH_LIQ_0, ICE_LAT_FUS, ice_enthalpy_liquid
   use rdb_ice_state, only: ocean_sea_ice_t
   implicit none
   private

   public :: ice_snowfall_ocean_share

   real(wp), parameter :: ENTH_SNOWFALL = ICE_ENTH_LIQ_0 - ICE_LAT_FUS
      !! Specific enthalpy of frozen precipitation entering the ocean (J/kg): `ice_enth_from_ts(0, 0)` in
      !! closed form (fresh water, T<=0: `(ICE_ENTH_LIQ_0 - ICE_LAT_FUS) + ICE_CP_ICE*0`); SIS2's "-LI"
      !! convention (SIS_sum_output.F90:783).

contains

   pure subroutine ice_snowfall_ocean_share(grid, ice, dt_therm)
      !! Outer shim (outer-shim + flat-impl pattern): forward the ice slot's arrays to the device kernel.
      !! Called only when `ice%has_snowfall` (driver gate, `rdb_driver.F90`).
      type(hgrid_t), intent(in) :: grid
      type(ocean_sea_ice_t), intent(inout) :: ice
      real(wp), intent(in) :: dt_therm
         !! Effective thermo timestep (s) -- `ocean_dyn_t%therm_dt(dt)`.

      call ice_snowfall_ocean_share_impl(ice%snow_part_ocn, ice%atm_fprec, &
                                         ice%sst_seam, ice%ssurf_seam, &
                                         ice%fprec_ocn_diag, ice%heat_flux_diag, &
                                         ice%salt_flux_diag, dt_therm, grid%nghost, &
                                         ice%nx_total, ice%ny_total)
   end subroutine ice_snowfall_ocean_share

   pure subroutine ice_snowfall_ocean_share_impl(snow_part_ocn, atm_fprec, sst_seam, &
                                                 ssurf_seam, fprec_ocn_diag, &
                                                 heat_flux_diag, salt_flux_diag, &
                                                 dt_therm, nghost, nx, ny)
      !! Device kernel over PHYSICAL cells. Gated on `snow_part_ocn(i,j) > 0`: the fill in
      !! `rdb_ice_thermo_driver` already zeroes that field on land, dry and fully ice-covered cells.
      !! `fprec_ocn_diag` is zeroed unconditionally at loop top; `heat_flux_diag`/`salt_flux_diag` are
      !! added to. Reuses the `sst_seam`/`ssurf_seam` sample of this thermo window. Inner `if` gate only.
      integer, intent(in) :: nghost, nx, ny
      real(wp), intent(in) :: snow_part_ocn(nx, ny)
      real(wp), intent(in) :: atm_fprec(nx, ny)
      real(wp), intent(in) :: sst_seam(nx, ny)
      real(wp), intent(in) :: ssurf_seam(nx, ny)
      real(wp), intent(inout) :: fprec_ocn_diag(nx, ny)
      real(wp), intent(inout) :: heat_flux_diag(nx, ny)
      real(wp), intent(inout) :: salt_flux_diag(nx, ny)
      real(wp), intent(in) :: dt_therm

      integer :: i, j, i_lo, i_hi, j_lo, j_hi
      real(wp) :: m_ocn, enth_ocean

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) local(m_ocn, enth_ocean)
         fprec_ocn_diag(i, j) = 0.0_wp
         if (snow_part_ocn(i, j) > 0.0_wp) then
            fprec_ocn_diag(i, j) = snow_part_ocn(i, j)*atm_fprec(i, j)
            m_ocn = fprec_ocn_diag(i, j)*dt_therm
            enth_ocean = ice_enthalpy_liquid(sst_seam(i, j), ssurf_seam(i, j))
            heat_flux_diag(i, j) = heat_flux_diag(i, j) &
                                   - m_ocn*(enth_ocean - ENTH_SNOWFALL)/dt_therm
            ! Virtual-salt term: the ocean's water mass is not changed by the snowfall.
            salt_flux_diag(i, j) = salt_flux_diag(i, j) - m_ocn*ssurf_seam(i, j)/dt_therm
         end if
      end do
   end subroutine ice_snowfall_ocean_share_impl

end module rdb_ice_snow
