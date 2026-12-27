!! Surface heat and salt flux diagnostics: what the water column took, and the parts of it.
module rdb_ocean_surface_flux_diag
   !! Fills `surface_flux%diag_flux`, one 2-D plane per `SFD_*` slot, for the catalog entries of
   !! `rdb_ocean_diag_derived`. Allocated only when one of those entries is requested.
   !!
   !! **Applied slots (1 to `SFD_NAPPLIED`).** The rate at which the outer step that just ended
   !! changed the column content, from the difference of the column sums of the conservation
   !! accumulators the console reports (`ms%heat_budget_surface`, `ms%salt_budget_surface`,
   !! `ice%heat_budget_frazil`), with the same stage weight. Every writer that books its deposit is
   !! therefore in the total: assembled flux, shortwave, restoring, cavity melt, the enthalpy of
   !! fresh-water mass (relative to 0 degC). No time offset: the integral over any window is the
   !! content the surface gave the column in that window. With `dt_therm_ratio = N > 1` the deposit
   !! of `N` steps lands on one step, so a single sample is `N` times the flux or zero; only a time
   !! mean or integral is a flux (the registration refuses the other operators).
   !! Not included: `[ocean.ice] bound_salinity`, which no accumulator books.
   !!
   !! **Assembled slots (the rest).** The components as `ocean_surface_flux_assemble` summed them
   !! into `Q_heat` / `Q_salt` (cover masked, interval means at `N > 1`), held until the next
   !! assembly. The assembler runs at the end of a step and the NEXT thermo step spends the
   !! result, so these lead the applied slots by one thermo interval.
   !!
   !! **Water components (`sf%diag_water`, `SFW_*`).** At `N > 1` the per-step fillers overwrite
   !! `lprec`, `evap` and the others with single samples between assemblies, and the ocean never
   !! spends those. A diagnostic of the water flux therefore reads the copy taken at the assembly,
   !! through `surface_flux_diag_water_plane` or `diag_water` itself, never the bare component. At
   !! `N = 1` every step assembles, there is no copy, and the component is the value spent.
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use rdb_constants, only: wp
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
   implicit none
   private

   public :: surface_flux_diag_request
   public :: surface_flux_diag_applied
   public :: surface_flux_diag_components
   public :: surface_flux_diag_restore_probe
   public :: surface_flux_diag_water_request
   public :: surface_flux_diag_water_hold
   public :: surface_flux_diag_water_plane

   integer, parameter, public :: SFD_HEAT = 1
      !! Net heat flux into the column, frazil included.
   integer, parameter, public :: SFD_FRAZIL = 2
      !! Heat the frazil clamp gives the water.
   integer, parameter, public :: SFD_HEAT_RESTORE = 3
      !! SST restoring part of `SFD_HEAT`.
   integer, parameter, public :: SFD_SALT = 4
      !! Net salt flux into the column.
   integer, parameter, public :: SFD_SALT_RESTORE = 5
      !! SSS restoring part of `SFD_SALT`.
   integer, parameter, public :: SFD_NAPPLIED = 5
      !! Slots taken from the accumulators.
   integer, parameter, public :: SFD_SW = 6
      !! Net shortwave, open water plus transmitted through ice.
   integer, parameter, public :: SFD_LW = 7
      !! Net longwave.
   integer, parameter, public :: SFD_LATENT = 8
      !! Latent heat: evaporation plus the fusion of snow and frozen runoff.
   integer, parameter, public :: SFD_SENSIBLE = 9
      !! Sensible heat.
   integer, parameter, public :: SFD_FUSION_SNOW = 10
      !! Fusion of snow, a part of `SFD_LATENT`.
   integer, parameter, public :: SFD_FUSION_RUNOFF = 11
      !! Fusion of frozen runoff, a part of `SFD_LATENT`.
   integer, parameter, public :: SFD_ICE_HEAT = 12
      !! Sea-ice heat without shortwave and frazil.
   integer, parameter, public :: SFD_HEAT_ADDED = 13
      !! Constant flux plus the data-override or API heat flux.
   integer, parameter, public :: SFD_ICE_SALT = 14
      !! Sea-ice salt.
   integer, parameter, public :: SFD_NSLOT = 14
      !! Planes in `surface_flux%diag_flux`.

   integer, parameter, public :: SFW_LPREC = 1, SFW_FPREC = 2, SFW_EVAP = 3, SFW_LRUNOFF = 4
   integer, parameter, public :: SFW_FRUNOFF = 5, SFW_VPREC = 6, SFW_ICE_MELT = 7
   integer, parameter, public :: SFW_HEAT_LPREC = 8, SFW_HEAT_FPREC = 9
      !! Planes of `surface_flux%diag_water`: the component of the same name (`SFW_ICE_MELT` is
      !! `seaice_melt`, `SFW_HEAT_*` is `heat_content_*`).
   integer, parameter, public :: SFW_NSLOT = 9
      !! Planes in `surface_flux%diag_water`.

   real(wp), parameter :: KG_PER_G = 1.0e-3_wp

contains

   subroutine surface_flux_diag_request(sf, ms, nx, ny, slot)
      !! Allocate what `slot` needs. Host only, before `enter_data`; idempotent.
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: nx, ny
      integer, intent(in) :: slot
         !! `SFD_*`.

      if (.not. allocated(sf%diag_flux)) then
         allocate (sf%diag_flux(nx, ny, SFD_NSLOT), source=0.0_wp)
         allocate (sf%diag_prev(nx, ny, SFD_NAPPLIED), source=0.0_wp)
      end if
      if (slot == SFD_HEAT_RESTORE .and. .not. allocated(ms%heat_budget_restore)) then
         allocate (ms%heat_budget_restore(nx, ny), source=0.0_wp)
      end if
      if (slot == SFD_SALT_RESTORE .and. .not. allocated(ms%salt_budget_restore)) then
         allocate (ms%salt_budget_restore(nx, ny), source=0.0_wp)
      end if
   end subroutine surface_flux_diag_request

   subroutine surface_flux_diag_applied(sf, ms, dt, stage_weight, heat_budget_frazil)
      !! Applied slots of the outer step that just ended. Call once per outer step, after every
      !! deposit. No-op unless a surface flux diagnostic was requested.
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: dt
         !! Outer step (s), also when the thermo step is longer.
      real(wp), intent(in) :: stage_weight
         !! `ocean_budget_stage_weight` of the time scheme.
      real(wp), intent(in), optional :: heat_budget_frazil(:, :, :)
         !! `ice%heat_budget_frazil` (K m, full weight); absent or unallocated without sea ice.
      ! assumed-shape-ok: forwarded to an explicit-shape `_impl` before any device loop.
      integer :: nx, ny, nz
      real(wp) :: to_heat, to_salt

      if (.not. allocated(sf%diag_flux)) return
      nx = size(sf%diag_flux, 1)
      ny = size(sf%diag_flux, 2)
      nz = ms%nz_ml
      to_heat = sf%rho0*sf%cp/dt
      to_salt = sf%rho0*KG_PER_G/dt
      call applied_slot_impl(nx, ny, nz, SFD_HEAT, ms%heat_budget_surface, stage_weight, to_heat, &
                             sf%diag_prev, sf%diag_flux)
      call applied_slot_impl(nx, ny, nz, SFD_SALT, ms%salt_budget_surface, stage_weight, to_salt, &
                             sf%diag_prev, sf%diag_flux)
      if (present(heat_budget_frazil)) then
         call applied_slot_impl(nx, ny, 1, SFD_FRAZIL, heat_budget_frazil, 1.0_wp, to_heat, &
                                sf%diag_prev, sf%diag_flux)
         call add_frazil_impl(nx, ny, sf%diag_flux)
      end if
      if (allocated(ms%heat_budget_restore)) then
         call applied_slot_impl(nx, ny, 1, SFD_HEAT_RESTORE, ms%heat_budget_restore, stage_weight, to_heat, &
                                sf%diag_prev, sf%diag_flux)
      end if
      if (allocated(ms%salt_budget_restore)) then
         call applied_slot_impl(nx, ny, 1, SFD_SALT_RESTORE, ms%salt_budget_restore, stage_weight, to_salt, &
                                sf%diag_prev, sf%diag_flux)
      end if
      call mask_land_impl(nx, ny, 1, SFD_NAPPLIED, ms%wet_mask, ieee_value(0.0_wp, ieee_quiet_nan), &
                          sf%diag_flux)
   end subroutine surface_flux_diag_applied

   subroutine surface_flux_diag_components(sf, ms, assembled, cover_frac)
      !! Assembled slots. Call after `ocean_surface_flux_assemble`; between assemblies the last
      !! values stand. No-op unless requested and the component set is on.
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(multilayer_state_t), intent(in) :: ms
      logical, intent(in) :: assembled
         !! The assembler ran in this call of the finalize.
      real(wp), intent(in) :: cover_frac(:, :)
         !! `metrics%cover_frac`; ignored when placeholder-sized (no cavity).
      ! assumed-shape-ok: forwarded to an explicit-shape `_impl` before any device loop.
      integer :: nx, ny
      real(wp) :: qnan

      if (.not. allocated(sf%diag_flux)) return
      if (.not. sf%use_components) return
      ! A run resumed inside a thermo interval has no earlier assembly to hold: take the
      ! components as they stand.
      if (sf%diag_components_set .and. .not. assembled) return
      sf%diag_components_set = .true.
      nx = size(sf%diag_flux, 1)
      ny = size(sf%diag_flux, 2)
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      if (size(cover_frac, 1) == nx .and. size(cover_frac, 2) == ny) then
         call components_impl(nx, ny, sf%q_sw, sf%sw_ice, sf%q_lw, sf%q_lat, sf%q_sens, sf%q_fus, sf%q_fus_rof, &
                              sf%heat_ice, sf%heat_added, sf%salt_ice, cover_frac, .true., &
                              sf%Q_heat_const, sf%rof_shelf_latent, sf%diag_flux)
      else
         call components_impl(nx, ny, sf%q_sw, sf%sw_ice, sf%q_lw, sf%q_lat, sf%q_sens, sf%q_fus, sf%q_fus_rof, &
                              sf%heat_ice, sf%heat_added, sf%salt_ice, sf%heat_added, .false., &
                              sf%Q_heat_const, sf%rof_shelf_latent, sf%diag_flux)
      end if
      call mask_land_impl(nx, ny, SFD_NAPPLIED + 1, SFD_NSLOT, ms%wet_mask, qnan, sf%diag_flux)
   end subroutine surface_flux_diag_components

   subroutine surface_flux_diag_water_request(sf)
      !! Allocate the held water components when the interval mean is on. Host only, after
      !! `set_interval_mean` and before `enter_data`; idempotent.
      type(ocean_surface_flux_t), intent(inout) :: sf

      if (.not. sf%accum_on) return
      if (allocated(sf%diag_water)) return
      allocate (sf%diag_water(size(sf%lprec, 1), size(sf%lprec, 2), SFW_NSLOT), source=0.0_wp)
      sf%diag_water_set = .false.
   end subroutine surface_flux_diag_water_request

   subroutine surface_flux_diag_water_hold(sf, assembled)
      !! Copy the water components the assembler just used. Call once per outer step, after
      !! `ocean_surface_flux_assemble` and before the diagnostics; between assemblies the last copy
      !! stands. No-op unless requested.
      type(ocean_surface_flux_t), intent(inout) :: sf
      logical, intent(in) :: assembled
         !! The assembler ran in this call of the finalize.

      if (.not. allocated(sf%diag_water)) return
      ! Before the first assembly of a run there is nothing to hold: take the components as they stand.
      if (sf%diag_water_set .and. .not. assembled) return
      sf%diag_water_set = .true.
      call water_hold_impl(size(sf%diag_water, 1), size(sf%diag_water, 2), sf%lprec, sf%fprec, sf%evap, &
                           sf%lrunoff, sf%frunoff, sf%vprec, sf%seaice_melt, sf%heat_content_lprec, &
                           sf%heat_content_fprec, sf%diag_water)
   end subroutine surface_flux_diag_water_hold

   subroutine surface_flux_diag_water_plane(sf, slot, buf)
      !! `buf(:, :, 1)` = one water component as the ocean spends it: the held copy when there is
      !! one, else the component.
      type(ocean_surface_flux_t), intent(in) :: sf
      integer, intent(in) :: slot
         !! `SFW_LPREC` to `SFW_ICE_MELT`.
      real(wp), intent(inout) :: buf(:, :, :)
      ! assumed-shape-ok: forwarded to an explicit-shape `_impl` before any device loop.
      integer :: nx, ny

      nx = size(buf, 1)
      ny = size(buf, 2)
      if (allocated(sf%diag_water)) then
         call water_plane_impl(nx, ny, SFW_NSLOT, slot, sf%diag_water, buf)
         return
      end if
      select case (slot)
      case (SFW_LPREC)
         call water_plane_impl(nx, ny, 1, 1, sf%lprec, buf)
      case (SFW_FPREC)
         call water_plane_impl(nx, ny, 1, 1, sf%fprec, buf)
      case (SFW_EVAP)
         call water_plane_impl(nx, ny, 1, 1, sf%evap, buf)
      case (SFW_LRUNOFF)
         call water_plane_impl(nx, ny, 1, 1, sf%lrunoff, buf)
      case (SFW_FRUNOFF)
         call water_plane_impl(nx, ny, 1, 1, sf%frunoff, buf)
      case (SFW_VPREC)
         call water_plane_impl(nx, ny, 1, 1, sf%vprec, buf)
      case (SFW_ICE_MELT)
         call water_plane_impl(nx, ny, 1, 1, sf%seaice_melt, buf)
      case default
         error stop "surface_flux_diag_water_plane: not a water component slot"
      end select
   end subroutine surface_flux_diag_water_plane

   pure subroutine water_plane_impl(nx, ny, ns, slot, src, buf)
      integer, intent(in) :: nx, ny, ns, slot
      real(wp), intent(in) :: src(nx, ny, ns)
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = src(i, j, slot)
      end do
   end subroutine water_plane_impl

   pure subroutine water_hold_impl(nx, ny, lprec, fprec, evap, lrunoff, frunoff, vprec, melt, hc_lprec, &
                                   hc_fprec, held)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: lprec(nx, ny), fprec(nx, ny), evap(nx, ny), lrunoff(nx, ny)
      real(wp), intent(in) :: frunoff(nx, ny), vprec(nx, ny), melt(nx, ny)
      real(wp), intent(in) :: hc_lprec(nx, ny), hc_fprec(nx, ny)
      real(wp), intent(inout) :: held(nx, ny, SFW_NSLOT)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         held(i, j, SFW_LPREC) = lprec(i, j)
         held(i, j, SFW_FPREC) = fprec(i, j)
         held(i, j, SFW_EVAP) = evap(i, j)
         held(i, j, SFW_LRUNOFF) = lrunoff(i, j)
         held(i, j, SFW_FRUNOFF) = frunoff(i, j)
         held(i, j, SFW_VPREC) = vprec(i, j)
         held(i, j, SFW_ICE_MELT) = melt(i, j)
         held(i, j, SFW_HEAT_LPREC) = hc_lprec(i, j)
         held(i, j, SFW_HEAT_FPREC) = hc_fprec(i, j)
      end do
   end subroutine water_hold_impl

   pure subroutine surface_flux_diag_restore_probe(nx, ny, nz, budget, sgn, restore)
      !! `restore += sgn * sum_k budget`. Called with -1 before the restoring kernels and +1 after
      !! them, it adds exactly what they booked, whichever restoring ran.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: budget(nx, ny, nz)
         !! `ms%heat_budget_surface` or `ms%salt_budget_surface`.
      real(wp), intent(in) :: sgn
      real(wp), intent(inout) :: restore(nx, ny)
      integer :: i, j, k
      real(wp) :: col

      do concurrent(j=1:ny, i=1:nx) local(col, k)
         col = 0.0_wp
         do k = 1, nz
            col = col + budget(i, j, k)
         end do
         restore(i, j) = restore(i, j) + sgn*col
      end do
   end subroutine surface_flux_diag_restore_probe

   pure subroutine applied_slot_impl(nx, ny, nz, slot, budget, weight, factor, prev, flux)
      !! `flux(slot) = factor * (weight * sum_k budget - prev(slot))`, then `prev(slot)` moves on.
      integer, intent(in) :: nx, ny, nz, slot
      real(wp), intent(in) :: budget(nx, ny, nz)
      real(wp), intent(in) :: weight, factor
      real(wp), intent(inout) :: prev(nx, ny, SFD_NAPPLIED)
      real(wp), intent(inout) :: flux(nx, ny, SFD_NSLOT)
      integer :: i, j, k
      real(wp) :: col

      do concurrent(j=1:ny, i=1:nx) local(col, k)
         col = 0.0_wp
         do k = 1, nz
            col = col + budget(i, j, k)
         end do
         col = weight*col
         flux(i, j, slot) = factor*(col - prev(i, j, slot))
         prev(i, j, slot) = col
      end do
   end subroutine applied_slot_impl

   pure subroutine add_frazil_impl(nx, ny, flux)
      !! The frazil heat is part of the net heat flux.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: flux(nx, ny, SFD_NSLOT)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         flux(i, j, SFD_HEAT) = flux(i, j, SFD_HEAT) + flux(i, j, SFD_FRAZIL)
      end do
   end subroutine add_frazil_impl

   pure subroutine mask_land_impl(nx, ny, first, last, wet_mask, qnan, flux)
      !! Missing data on land, slots `first` to `last`.
      integer, intent(in) :: nx, ny, first, last
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(in) :: qnan
         !! Quiet NaN, built on the host.
      real(wp), intent(inout) :: flux(nx, ny, SFD_NSLOT)
      integer :: i, j, n

      do concurrent(n=first:last, j=1:ny, i=1:nx)
         if (wet_mask(i, j) <= 0.5_wp) flux(i, j, n) = qnan
      end do
   end subroutine mask_land_impl

   pure subroutine components_impl(nx, ny, q_sw, sw_ice, q_lw, q_lat, q_sens, q_fus, q_fus_rof, heat_ice, &
                                   heat_added, salt_ice, cover_frac, use_cover, q_const, rof_lat, flux)
      !! The groups of `ocean_surfflux_assemble_cover_impl`, with its cover factors.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: q_sw(nx, ny), sw_ice(nx, ny), q_lw(nx, ny), q_lat(nx, ny), q_sens(nx, ny)
      real(wp), intent(in) :: q_fus(nx, ny), q_fus_rof(nx, ny)
      real(wp), intent(in) :: heat_ice(nx, ny), heat_added(nx, ny), salt_ice(nx, ny)
      real(wp), intent(in) :: cover_frac(nx, ny)
         !! Read only when `use_cover`.
      logical, intent(in) :: use_cover
      real(wp), intent(in) :: q_const
         !! `Q_heat_const`.
      real(wp), intent(in) :: rof_lat
         !! Share of `q_fus_rof` a covered cell keeps.
      real(wp), intent(inout) :: flux(nx, ny, SFD_NSLOT)
      integer :: i, j
      real(wp) :: open_f, cover, fus_rof

      do concurrent(j=1:ny, i=1:nx) local(open_f, cover, fus_rof)
         cover = 0.0_wp
         if (use_cover) cover = cover_frac(i, j)
         open_f = 1.0_wp - cover
         fus_rof = open_f*q_fus_rof(i, j) + cover*rof_lat*q_fus_rof(i, j)
         flux(i, j, SFD_SW) = open_f*(q_sw(i, j) + sw_ice(i, j))
         flux(i, j, SFD_LW) = open_f*q_lw(i, j)
         flux(i, j, SFD_LATENT) = open_f*(q_lat(i, j) + q_fus(i, j)) + fus_rof
         flux(i, j, SFD_SENSIBLE) = open_f*q_sens(i, j)
         flux(i, j, SFD_FUSION_SNOW) = open_f*q_fus(i, j)
         flux(i, j, SFD_FUSION_RUNOFF) = fus_rof
         flux(i, j, SFD_ICE_HEAT) = open_f*heat_ice(i, j)
         flux(i, j, SFD_HEAT_ADDED) = open_f*(q_const + heat_added(i, j))
         flux(i, j, SFD_ICE_SALT) = open_f*salt_ice(i, j)*KG_PER_G
      end do
   end subroutine components_impl

end module rdb_ocean_surface_flux_diag
