!! WOMBAT-lite tracer registration and initial condition (transport only, no sources).
module rdb_wombatlite
   !! Registers the 13 WOMBAT-lite tracers (Buchanan et al., 2025, WOMBAT-lite model description)
   !! as passive tracers and seeds them. Same contract and call sites as the pseudo-salt and load
   !! tracers (`docs/howto/add_passive_tracer.md`): register after `multilayer%init` and before
   !! `ocean_bc_state_init` sizes `bc%n_tracers` (so the OBC reservoirs and the batched drain, halo
   !! and Redi paths see them), seed after the last write to the salinity / temperature initial
   !! condition and before `enter_data`.
   !!
   !! There is no source term here: with a copy of salinity as the initial condition each tracer
   !! must stay bitwise equal to salinity through advection, the ALE remap, vertical and lateral
   !! diffusion (`tests/test_ocean_wombatlite_registry.F90`). Because they ride the registry they
   !! are checkpointed automatically; they are NOT in the budget ledger (`budget_id = NONE`) and
   !! KPP's non-local transport is not applied to them (the biogeochemistry targets the EPBL
   !! configuration).
   use rdb_constants, only: wp, H_VANISHED
   use rdb_config, only: ocean_wombatlite_config_t
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_wombatlite_types, only: ocean_wombatlite_t, WL_NTRACER, WL_NAME, WL_LONG_NAME, WL_UNITS
   use pic_logger, only: global_logger
   use rdb_error_ring, only: error_ring_push
   implicit none
   private

   public :: ocean_wombatlite_register
   public :: ocean_wombatlite_seed
   public :: wombatlite_uniform_values

contains

   subroutine ocean_wombatlite_register(ms, grid, wl)
      !! Register the 13 tracers in `WL_NAME` order and record their registry positions in
      !! `wl%idx`. `error stop`s on refusal (registry not initialised, or already locked by
      !! `enter_data`): a caller here has decided to register, so a silent no-op is worse.
      type(multilayer_state_t), intent(inout) :: ms
      type(hgrid_t), intent(in) :: grid
      type(ocean_wombatlite_t), intent(inout) :: wl
      integer :: n, idx

      do n = 1, WL_NTRACER
         call ms%register_passive_tracer(grid, trim(WL_NAME(n)), WL_UNITS, trim(WL_LONG_NAME(n)), idx)
         if (idx <= 0) then
            call error_ring_push("ocean_wombatlite_register: register_passive_tracer refused for "// &
                                 trim(WL_NAME(n)))
            call global_logger%error("ocean_wombatlite_register: register_passive_tracer refused for "// &
                                     trim(WL_NAME(n))//" (registry not initialised, or already locked "// &
                                     "by enter_data)")
            error stop "ocean_wombatlite_register: registration refused"
         end if
         wl%idx(n) = idx
      end do
      call global_logger%info("WOMBATlite:       registered 13 passive tracers (transport only, no sources)")
   end subroutine ocean_wombatlite_register

   pure function wombatlite_uniform_values(cfg) result(v)
      !! The `ic_uniform_<name>` knobs as a vector in registration order.
      type(ocean_wombatlite_config_t), intent(in) :: cfg
      real(wp) :: v(WL_NTRACER)
      v = [cfg%ic_uniform_no3, cfg%ic_uniform_phy, cfg%ic_uniform_phyfe, cfg%ic_uniform_o2, &
           cfg%ic_uniform_zoo, cfg%ic_uniform_zoofe, cfg%ic_uniform_det, cfg%ic_uniform_detfe, &
           cfg%ic_uniform_caco3, cfg%ic_uniform_dic, cfg%ic_uniform_alk, cfg%ic_uniform_fe, &
           cfg%ic_uniform_pchl]
   end function wombatlite_uniform_values

   pure subroutine ocean_wombatlite_seed(ms, wl, cfg)
      !! Seed every registered WOMBAT-lite tracer over the full array shape, ghosts included.
      !! `ic_source = "salinity"` / `"temperature"` copies that tracer's field (land and filler
      !! cells included, as `ocean_load_tracers_seed`); `"uniform"` writes the `ic_uniform_<name>`
      !! value into every LIVE layer and leaves land and vanished layers at 0. No-op when none is
      !! registered (knob off). Run after the last write to the salinity / temperature initial
      !! condition and before `enter_data`.
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_wombatlite_t), intent(in) :: wl
      type(ocean_wombatlite_config_t), intent(in) :: cfg
      real(wp) :: v(WL_NTRACER)
      integer :: n, it, i, j, k, src

      if (all(wl%idx <= 0)) return
      select case (trim(cfg%ic_source))
      case ("salinity", "temperature")
         src = merge(ms%idx_salinity, ms%idx_temperature, trim(cfg%ic_source) == "salinity")
         if (src <= 0) return
         do n = 1, WL_NTRACER
            it = wl%idx(n)
            if (it > 0) ms%tracers(it)%c = ms%tracers(src)%c
         end do
      case ("uniform")
         v = wombatlite_uniform_values(cfg)
         do n = 1, WL_NTRACER
            it = wl%idx(n)
            if (it <= 0) cycle
            ms%tracers(it)%c = 0.0_wp
            do k = 1, size(ms%h_layer, 3)
               do j = 1, size(ms%h_layer, 2)
                  do i = 1, size(ms%h_layer, 1)
                     if (rdb_vl_is_live(ms%h_layer(i, j, k))) ms%tracers(it)%c(i, j, k) = v(n)
                  end do
               end do
            end do
         end do
      case default
         ! Unreachable: `ic_source` is a schema enum; leave the tracers as allocated (0).
         return
      end select
   end subroutine ocean_wombatlite_seed

#include "rdb_vanished_layer.inc"

end module rdb_wombatlite
