!! Ice -> ocean adapters of the CICE-port sea ice: surface-flux fields (roundabout-original).
module rdb_ice_cice_adapters
   !! Adapt the CICE-port ice's window-mean or single-step cell fluxes using
   !! Icepack signs. Kernels write owned cells only; `ice_cice_apply_window`
   !! exchanges the written centre-field halos before ocean application.
   !!
   !! `fhocn` [W m-2, positive into ocean] maps to `heat_ice` (components on)
   !! or `Q_heat` (off); `fswthru` [W m-2, positive down] maps to `sw_ice`
   !! or is included in `Q_heat`. `fsalt` and `fresh` [kg m-2 s-1] map to
   !! `salt_ice` or `Q_salt`, with the virtual-salt formula below. `fresh`
   !! is also returned by `ice_cice_apply_window`; visible shortwave is not
   !! adapted. With components enabled, write only the shared ice slots
   !! `heat_ice`, `sw_ice`, `salt_ice` so other ocean forcing survives; the
   !! assembler sums these with open-water forcing. `sw_ice` contributes to
   !! `sw_net`. The validated CICE scheme requires components; the off branch
   !! remains for adapter equivalence tests. Inputs are grid-cell means,
   !! already weighted by ice area.
   !!
   !! For `freshwater = "none"` or `"virtual"`, volume is conserved and
   !! `Q_salt = 1000*fsalt - S_surf*fresh`, where `S_surf` is the first
   !! live ocean layer's salinity (`ice_ocean_in_t%sss_ocn`) at hand-off.
   !! Positive `fresh` dilutes and negative `fresh` concentrates; ice growth
   !! rejects brine and melt freshens: for growth `dhi > 0`,
   !! `fresh = -rhoi*dhi/dt`, `fsalt = -Sref*1e-3*rhoi*dhi/dt`, and
   !! `Q_salt = rhoi*dhi*(S_surf-Sref)/dt`. Dilution uses the ocean's own
   !! salinity variable; equivalence to the SIS2 expression holds only for
   !! Practical Salinity, not under `cons_abs`. Water is not separately
   !! added to the ocean and is returned as `fresh_mass_out`. With
   !! `[ocean.forcing] freshwater = "mass"`, write `fresh` as `seaice_melt`
   !! for the real volume change and use `salt_ice = 1000*fsalt` (no
   !! duplicate dilution term); the ocean's surface pressure must carry the
   !! ice load (`[ocean.psurf] ice_load`; Campin et al. 2008). These forms
   !! are mutually exclusive. `update_ocn_f` is not interpreted here: the
   !! adapters pass emitted `fresh`/`fsalt` unchanged.
   !!
   !! Rain on the covered fraction is included in `fresh`; the forcing hook
   !! removes its rain-through part only for prescribed `freshwater="none"`.
   !! For virtual and mass forms, open and covered shares are handled through
   !! `salt_fw` or `lprec`/`seaice_melt` exactly once. Snow on open water
   !! differs from snow stored on ice. Stress is blended on the C-grid by
   !! `rdb_ice_cice_hooks`, not here. Each outer step accumulates ice fluxes;
   !! `ice_cice_apply_window` adapts and resets them only at the thermo step,
   !! refusing an empty window rather than zeroing ocean forcing. The ocean's
   !! diagnosed/mirrored `tau` is the hand-off blend after the ice step, not
   !! the top-of-step blend consumed by ocean dynamics.
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   use rdb_ocean_halo_state, only: ocean_halo_exchange_centre_field
   use rdb_ice_flux_avg, only: ice_flux_avg_t, ice_flux_avg_reset, ice_flux_avg_scale
   implicit none
   private

   public :: ice_cice_to_surface_flux, ice_cice_apply_window
   public :: ICE_ADAPT_ERR_WINDOW
   public :: ice_adapt_heat_impl, ice_adapt_set_impl, ice_adapt_salt_impl
   public :: ICE_ADAPT_OK, ICE_ADAPT_ERR_SHAPE, ICE_ADAPT_ERR_EMPTY
   public :: PSU_PER_MASS_FRACTION

   real(wp), parameter :: PSU_PER_MASS_FRACTION = 1000.0_wp
      !! [psu per (kg salt / kg water)]: the ocean carries salinity in ppt-like units.

   integer, parameter :: ICE_ADAPT_OK = 0
      !! Call ran.
   integer, parameter :: ICE_ADAPT_ERR_SHAPE = 1
      !! A slot is uninitialised or the shapes disagree; nothing ran.
   integer, parameter :: ICE_ADAPT_ERR_WINDOW = 4
      !! The accumulated time differs from the expected thermo-window length; nothing ran.
   integer, parameter :: ICE_ADAPT_ERR_EMPTY = 2
      !! The averaging window holds no ice step; nothing ran, the ocean fields are untouched.

contains

   subroutine ice_cice_to_surface_flux(grid, sf, fresh, fsalt, fhocn, fswthru, sss_ocn, ierr)
      !! Write the ocean surface forcing from the (window-mean or single-step) ice
      !! fluxes, the three adapters of the module table, in the two modes of the
      !! SIS2 couplers (`sf%use_components`): components OFF overwrites `Q_heat`
      !! (`Q_heat_const + fhocn`, then `+ fswthru`) and `Q_salt`; components ON
      !! overwrites the shared ice components `heat_ice` (`fhocn`), `sw_ice` (`fswthru`) and
      !! `salt_ice`, summed by the assembler.  Latches `has_heat`, `has_salt`.  No halo exchange here (see
      !! `ice_cice_apply_window`).  OWNED cells only.  All arrays are `(nx_total, ny_total)`; mapped on an
      !! offload build.
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_flux_t), intent(inout) :: sf
      real(wp), intent(in) :: fresh(:, :), fsalt(:, :), fhocn(:, :), fswthru(:, :), sss_ocn(:, :)
      integer, intent(out) :: ierr

      integer :: nx, ny, is, ie, js, je

      ierr = ICE_ADAPT_OK
      nx = grid%nx_total
      ny = grid%ny_total
      if (.not. sf%is_init .or. any([size(fresh, 1), size(fsalt, 1), size(fhocn, 1), size(fswthru, 1), &
                                     size(sss_ocn, 1)] /= nx) .or. &
          any([size(fresh, 2), size(fsalt, 2), size(fhocn, 2), size(fswthru, 2), size(sss_ocn, 2)] /= ny)) then
         ierr = ICE_ADAPT_ERR_SHAPE
         return
      end if
      is = grid%nghost + 1
      ie = grid%nghost + grid%nx_phys
      js = grid%nghost + 1
      je = grid%nghost + grid%ny_phys
      if (sf%use_components) then
         call ice_adapt_set_impl(nx, ny, is, ie, js, je, fhocn, sf%heat_ice)
         call ice_adapt_set_impl(nx, ny, is, ie, js, je, fswthru, sf%sw_ice)
         if (sf%fw_mass) then
            ! Real mass: the water is `seaice_melt` and the salt hand-off loses its dilution term.
            call ice_adapt_set_impl(nx, ny, is, ie, js, je, fresh, sf%seaice_melt)
            call ice_adapt_salt_mass_impl(nx, ny, is, ie, js, je, fsalt, 0.0_wp, sf%salt_ice)
         else
            call ice_adapt_salt_impl(nx, ny, is, ie, js, je, fsalt, fresh, sss_ocn, 0.0_wp, sf%salt_ice)
         end if
      else
         call ice_adapt_heat_impl(nx, ny, is, ie, js, je, fhocn, fswthru, sf%Q_heat_const, sf%Q_heat)
         call ice_adapt_salt_impl(nx, ny, is, ie, js, je, fsalt, fresh, sss_ocn, sf%Q_salt_const, sf%Q_salt)
      end if
      sf%has_heat = .true.
      sf%has_salt = .true.
   end subroutine ice_cice_to_surface_flux

   subroutine ice_cice_apply_window(grid, bc, avg, sf, sss_ocn, ierr, fresh_mass_out, window_expected, t_window, &
                                    t_first_window)
      !! The thermo-step hand-off: adapt the window mean held by `avg`
      !! (`ice_cice_to_surface_flux` on `avg%acc_*`), optionally copy the mean
      !! `fresh` [kg m-2 s-1, + into ocean] into `fresh_mass_out(nx_total, ny_total)`,
      !! exchange the seam ghosts of every field written (centre exchange + periodic
      !! wrap + tripolar fold), then `ice_flux_avg_reset`.  An empty window
      !! (`avg%n_acc < 1`) returns `ICE_ADAPT_ERR_EMPTY` and touches nothing.
      !! `t_window` returns the seconds the window accumulated; with `window_expected`
      !! (the thermo-window length, `dt_therm_ratio*dt`) a mismatch beyond 1e-9 relative
      !! returns `ICE_ADAPT_ERR_WINDOW` and touches nothing (a skipped or doubled ice step
      !! would otherwise be applied for the wrong duration).  `t_first_window` (>= 0): the one window
      !! that may be SHORT, the first after a cold start in the deferred order
      !! (`diabatic_first = false`), whose hand-off comes `dt_therm_ratio - 1` steps in; a window
      !! of exactly that length is accepted and its mean scaled by `t_acc/window_expected`, so the
      !! amount the ocean spends over the thermo interval is what the ice booked over its shorter
      !! window (mean flux times `window_expected` would hand it `ratio/(ratio-1)` too much).
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
         !! Supplies `north_fold` for the exchange; `ocean_halo_init` must have run.
      type(ice_flux_avg_t), intent(inout) :: avg
      type(ocean_surface_flux_t), intent(inout) :: sf
      real(wp), intent(in) :: sss_ocn(:, :)
      integer, intent(out) :: ierr
      real(wp), intent(inout), optional :: fresh_mass_out(:, :)
      real(wp), intent(in), optional :: window_expected
      real(wp), intent(out), optional :: t_window
      real(wp), intent(in), optional :: t_first_window
      real(wp) :: scale_f

      scale_f = 1.0_wp
      ierr = ICE_ADAPT_OK
      if (present(t_window)) t_window = 0.0_wp
      if (.not. avg%is_init .or. avg%nx /= grid%nx_total .or. avg%ny /= grid%ny_total) then
         ierr = ICE_ADAPT_ERR_SHAPE
         return
      end if
      if (avg%n_acc < 1.0_wp) then
         ierr = ICE_ADAPT_ERR_EMPTY
         return
      end if
      if (present(t_window)) t_window = avg%t_acc
      if (present(window_expected)) then
         if (.not. (abs(avg%t_acc - window_expected) <= 1.0e-9_wp*abs(window_expected))) then
            ierr = ICE_ADAPT_ERR_WINDOW
            if (present(t_first_window)) then
               if (t_first_window > 0.0_wp .and. t_first_window < window_expected .and. &
                   abs(avg%t_acc - t_first_window) <= 1.0e-9_wp*abs(window_expected)) then
                  ierr = ICE_ADAPT_OK
                  scale_f = avg%t_acc/window_expected
               end if
            end if
            if (ierr /= ICE_ADAPT_OK) return
         end if
      end if
      if (present(fresh_mass_out)) then
         if (size(fresh_mass_out, 1) /= grid%nx_total .or. size(fresh_mass_out, 2) /= grid%ny_total) then
            ierr = ICE_ADAPT_ERR_SHAPE
            return
         end if
      end if
      if (scale_f /= 1.0_wp) call ice_flux_avg_scale(avg, scale_f)
      call ice_cice_to_surface_flux(grid, sf, avg%acc_fresh, avg%acc_fsalt, avg%acc_fhocn, avg%acc_fswthru, &
                                    sss_ocn, ierr)
      if (ierr /= ICE_ADAPT_OK) return
      if (present(fresh_mass_out)) then
         call ice_adapt_set_impl(grid%nx_total, grid%ny_total, grid%nghost + 1, grid%nghost + grid%nx_phys, &
                                 grid%nghost + 1, grid%nghost + grid%ny_phys, avg%acc_fresh, fresh_mass_out)
         call ocean_halo_exchange_centre_field(fresh_mass_out, grid, bc)
      end if
      if (sf%use_components) then
         call ocean_halo_exchange_centre_field(sf%heat_ice, grid, bc)
         call ocean_halo_exchange_centre_field(sf%sw_ice, grid, bc)
         call ocean_halo_exchange_centre_field(sf%salt_ice, grid, bc)
         if (sf%fw_mass) call ocean_halo_exchange_centre_field(sf%seaice_melt, grid, bc)
      else
         call ocean_halo_exchange_centre_field(sf%Q_heat, grid, bc)
         call ocean_halo_exchange_centre_field(sf%Q_salt, grid, bc)
      end if
      call ice_flux_avg_reset(avg)
   end subroutine ice_cice_apply_window

   pure subroutine ice_adapt_heat_impl(nx, ny, is, ie, js, je, fhocn, fswthru, Q_const, Q_heat)
      !! `Q_heat = (Q_const + fhocn) + fswthru` [W m-2, + warms the ocean]: the
      !! operand order of the SIS2 heat then shortwave couplers.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: fhocn(nx, ny), fswthru(nx, ny)
      real(wp), intent(in) :: Q_const
      real(wp), intent(inout) :: Q_heat(nx, ny)
      integer :: i, j

      do concurrent(j=js:je, i=is:ie)
         Q_heat(i, j) = (Q_const + fhocn(i, j)) + fswthru(i, j)
      end do
   end subroutine ice_adapt_heat_impl

   pure subroutine ice_adapt_set_impl(nx, ny, is, ie, js, je, src, dst)
      !! `dst = src` over the owned cells: `heat_added <- fhocn`, `q_sw <- fswthru`,
      !! the mass flux `<- fresh`.  Signs unchanged (ice sign = ocean sign).
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: src(nx, ny)
      real(wp), intent(inout) :: dst(nx, ny)
      integer :: i, j

      do concurrent(j=js:je, i=is:ie)
         dst(i, j) = src(i, j)
      end do
   end subroutine ice_adapt_set_impl

   pure subroutine ice_adapt_salt_impl(nx, ny, is, ie, js, je, fsalt, fresh, sss_ocn, Q_const, Q_salt)
      !! `Q_salt = Q_const + (1000*fsalt - sss_ocn*fresh)` [psu kg m-2 s-1,
      !! + salinifies]: the virtual-salt form of the module docstring.  A
      !! non-finite input gives a non-finite `Q_salt` (no clamp).
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: fsalt(nx, ny), fresh(nx, ny), sss_ocn(nx, ny)
      real(wp), intent(in) :: Q_const
      real(wp), intent(inout) :: Q_salt(nx, ny)
      integer :: i, j

      do concurrent(j=js:je, i=is:ie)
         Q_salt(i, j) = Q_const + (PSU_PER_MASS_FRACTION*fsalt(i, j) - sss_ocn(i, j)*fresh(i, j))
      end do
   end subroutine ice_adapt_salt_impl

   pure subroutine ice_adapt_salt_mass_impl(nx, ny, is, ie, js, je, fsalt, Q_const, Q_salt)
      !! `Q_salt = Q_const + 1000*fsalt` [psu kg m-2 s-1, + salinifies]: the real-mass form of the
      !! salt hand-off (the water is `seaice_melt`; there is no `-S*fresh` dilution term).
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: fsalt(nx, ny)
      real(wp), intent(in) :: Q_const
      real(wp), intent(inout) :: Q_salt(nx, ny)
      integer :: i, j

      do concurrent(j=js:je, i=is:ie)
         Q_salt(i, j) = Q_const + PSU_PER_MASS_FRACTION*fsalt(i, j)
      end do
   end subroutine ice_adapt_salt_mass_impl

end module rdb_ice_cice_adapters
