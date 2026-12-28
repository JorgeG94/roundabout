!! WOMBAT-lite tracer registration, initial condition, the light + ecosystem source step, the air-sea gas
!! exchange shims and the sinking shim.
module rdb_wombatlite
   !! Registers the 13 WOMBAT-lite tracers (Buchanan et al., 2025, WOMBAT-lite model description) as passive tracers
   !! and seeds them. Same contract and call sites as the pseudo-salt and load tracers
   !! (`docs/howto/add_passive_tracer.md`): register after `multilayer%init` and before `ocean_bc_state_init` sizes
   !! `bc%n_tracers`, seed after the last write to the salinity / temperature initial condition and before
   !! `enter_data`. With `sources` off there is no source term: a copy of salinity as the initial condition stays
   !! bitwise equal to salinity through advection, remap and diffusion (`tests/test_ocean_wombatlite_registry.F90`).
   !! They ride the registry, so they are checkpointed automatically; they are NOT in the budget ledger
   !! (`budget_id = NONE`) and KPP's non-local transport is not applied to them.
   !!
   !! `ocean_wombatlite_source` is the source-minus-sink step, called by `rdb_ocean_dyn` EXACTLY ONCE per thermo
   !! interval with `dt = therm_dt`: from `apply_deferred_thermo` (after the ideal-age source) when the thermo
   !! applies are deferred, else from the `pred_corr` corrector stage (`ssp_rk2` and the unsplit solver are
   !! refused). In order: light sweep and carbonate system from the START-of-step pools, the air-sea gas fluxes from
   !! the same surface state (`gas_exchange`), `nint(dt/dt_npzd)` ecosystem sub-steps with both held fixed, dFe
   !! floor, sinking speeds and sediment (`sinking`, see `rdb_wombatlite_sink`), the gas deposit into the first live
   !! layer, then (`runoff_loads`, `virtual_flux`) the load deposit of `rdb_wombatlite_inputs` and last
   !! (`dust_file`) the dust iron deposit into `fe`. With `co2_file` the series value at the middle of the forcing
   !! window the call consumes replaces the constant `xco2`. Law, timing, interval-mean inputs and the parity
   !! differences (thin-layer cap, pressure and O2 constants): `rdb_wombatlite_gasex`; its wind, ice and pressure:
   !! `ocean_wombatlite_gas_inputs`. Differences from the reference (OM3): dead layers (`h <= H_VANISHED`) are not
   !! computed; the source sees the thicknesses AFTER the fresh-water mass step; visible PAR is `SW_VIS_FRAC` (0.42,
   !! Manizza et al., 2005) of `sf%sw_net`; the boundary-layer depth is `epbl%mld`, else the KPP depth (neither:
   !! refused at configure). Adapted from WOMBAT-lite (Buchanan et al., CSIRO; ACCESS-NRI GFDL-generic-tracers,
   !! CC-BY-4.0, see LICENSES/CC-BY-4.0-WOMBAT-lite.txt).
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_types, only: dp
   use rdb_config, only: ocean_wombatlite_config_t
   use rdb_constants, only: wp, H_VANISHED
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_wombatlite_gasex, only: wl_gasex_flux_impl, wl_gasex_deposit_impl, wl_gasex_count_nonfinite, &
                                   wl_gasex_count_capped, wl_gasex_accumulate_impl, wl_gasex_effective_impl, &
                                   wl_gasex_surface_diag_impl
   use rdb_wombatlite_types, only: ocean_wombatlite_t, wl_dgmap_t, wl_dgmap_from_slots, WL_NTRACER, WL_NAME, &
                                   WL_LONG_NAME, WL_UNITS, &
                                   WL_NO3, WL_PHY, WL_PHYFE, WL_O2, WL_ZOO, WL_ZOOFE, WL_DET, WL_DETFE, &
                                   WL_CACO3, WL_DIC, WL_ALK, WL_FE, WL_PCHL
#ifndef RDB_NO_NETCDF
   use rdb_wombatlite_gasex, only: wl_gasex_inputs_impl
#endif
   use rdb_ocean_epbl, only: ocean_epbl_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t, SW_VIS_FRAC
   use rdb_wombatlite_carbonate, only: wl_carbonate_eco_impl, wl_carbonate_count_nonfinite
   use rdb_wombatlite_eco, only: wl_eco_impl, wl_eco_diag_impl, wl_dfe_floor_impl, wl_nsub
   use rdb_wombatlite_inputs, only: wl_loads_accumulate_impl, wl_loads_flux_impl, wl_loads_deposit_impl, wl_co2_interp, &
                                    wl_dust_deposit_impl, wl_dust_count_nonfinite
   use rdb_wombatlite_light, only: wl_light_impl, wl_par0_impl, wl_fill2d_impl, wl_copy2d_impl
#ifndef RDB_NO_NETCDF
   use rdb_atm_state, only: atm_state_t
   use rdb_ocean_bulk_forcing, only: bulk_forcing_t
#endif
   use pic_logger, only: global_logger
   use rdb_error_ring, only: error_ring_push
   use rdb_halo, only: halo_allreduce_max, halo_allreduce_sum_i8
   use rdb_ocean_vdiff, only: ocean_vdiff_t
   use rdb_ocean_vmix, only: ocean_vmix_t
   use rdb_profiler, only: profiler_start, profiler_stop
   use rdb_wombatlite_sink, only: wl_sink_speed_impl, wl_sink_solve_impl, wl_sed_remin_impl, wl_bury_impl, &
                                  wl_sink_kd_fill_impl, wl_sed_count_failed
   implicit none
   private

   public :: ocean_wombatlite_register
   public :: ocean_wombatlite_seed
   public :: wombatlite_uniform_values
   public :: ocean_wombatlite_source
   public :: ocean_wombatlite_carbonate_verdict
   public :: ocean_wombatlite_sink
#ifndef RDB_NO_NETCDF
   public :: ocean_wombatlite_gas_inputs
#endif
   public :: ocean_wombatlite_gas_accumulate
   public :: ocean_wombatlite_step_inputs
   public :: ocean_wombatlite_loads_accumulate
   public :: SIL_SURF

   real(wp), parameter :: SIL_SURF = 35.0e-3_wp/1035.0_wp
      !! Silicate of the carbonate chemistry (mol kg-1), the constant OM3 passes (35 mmol m-3 / 1035).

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
         ! With sinking, det, detfe and caco3 are diffused by their own coupled solve
         ! (`ocean_wombatlite_sink`), not by `vdiff_apply_tracers`.
         if (wl%sinking .and. (n == WL_DET .or. n == WL_DETFE .or. n == WL_CACO3)) then
            ms%tracers(idx)%do_vertical_diffusion = .false.
         end if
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
      !! value on every layer, vanished fillers included, as `seed_tracer_uniform_impl` does, so a
      !! filler that re-inflates starts from the uniform value. `ocean_state_seed_land_cells`
      !! zeroes land afterwards. No-op when none is registered (knob off). Run after the last write
      !! to the salinity / temperature initial condition and before `enter_data`.
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_wombatlite_t), intent(inout) :: wl
      type(ocean_wombatlite_config_t), intent(in) :: cfg
      real(wp) :: v(WL_NTRACER)
      integer :: n, it, i, j, src, kb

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
            ms%tracers(it)%c = v(n)
         end do
         if (allocated(wl%det_sediment)) then
            ! Sediment pools: the uniform value on every column that has live water.
            wl%det_sediment = 0.0_wp
            wl%detfe_sediment = 0.0_wp
            wl%caco3_sediment = 0.0_wp
            do j = 1, size(ms%h_layer, 2)
               do i = 1, size(ms%h_layer, 1)
                  kb = rdb_vl_first_live_up(size(ms%h_layer, 1), size(ms%h_layer, 2), size(ms%h_layer, 3), &
                                            ms%h_layer, i, j, 1)
                  if (rdb_vl_is_live(ms%h_layer(i, j, kb))) then
                     wl%det_sediment(i, j) = cfg%ic_uniform_det_sediment
                     wl%detfe_sediment(i, j) = cfg%ic_uniform_detfe_sediment
                     wl%caco3_sediment(i, j) = cfg%ic_uniform_caco3_sediment
                  end if
               end do
            end do
         end if
      case default
         ! Unreachable: `ic_source` is a schema enum; leave the tracers as allocated (0).
         return
      end select
   end subroutine ocean_wombatlite_seed

   subroutine ocean_wombatlite_carbonate_verdict(grid, ms, wl, nfail_glob)
      !! The carbonate-chemistry solve of the start-of-step pools and the RANK-UNIFORM verdict on it: the owned-cell
      !! count of failed solves of this rank is reduced (an exact max of small integers) so every rank gets the same
      !! `nfail_glob` and takes the same branch (`ocean_wombatlite_source` stops every rank together when it is
      !! positive). Split out of the source step so the decomposition test can inject a bad cell on ONE rank and
      !! check the verdict without ending the process. Collective over the compute communicator.
      !! Requires `sources` (the work fields are allocated; stops loudly otherwise) and a current `wl%zw`, i.e. the
      !! light kernel has run for the state being judged (it has, inside the source step and after any engine step).
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(in) :: ms
      type(ocean_wombatlite_t), intent(inout) :: wl
      real(wp), intent(out) :: nfail_glob
         !! Largest per-rank failure count (0 = every rank solved every owned cell).
      integer :: nx, ny, nz, nfail, itemp, isal, ng

      if (.not. wl%sources .or. any(wl%idx <= 0) .or. .not. allocated(wl%zw)) then
         call error_ring_push("ocean_wombatlite_carbonate_verdict: needs sources (tracers and work fields)")
         error stop "ocean_wombatlite_carbonate_verdict: needs sources (tracers and work fields)"
      end if
      itemp = ms%idx_temperature
      isal = ms%idx_salinity
      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      ng = grid%nghost
      call wl_carbonate_eco_impl(nx, ny, nz, ms%h_layer, ms%tracers(itemp)%c, ms%tracers(isal)%c, &
                                 ms%tracers(wl%idx(WL_NO3))%c, ms%tracers(wl%idx(WL_DIC))%c, &
                                 ms%tracers(wl%idx(WL_ALK))%c, SIL_SURF, wl%zw, wl%convert_ts, &
                                 wl%htotal, wl%co2s, wl%co3, wl%omega_c, wl%omega_a)
      call wl_carbonate_count_nonfinite(nx, ny, nz, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, &
                                        ms%h_layer, wl%htotal, nfail)
      call halo_allreduce_max(real(nfail, wp), nfail_glob)
   end subroutine ocean_wombatlite_carbonate_verdict

   subroutine ocean_wombatlite_source(grid, ms, wl, dt, sf, epbl, vmix)
      !! One light + ecosystem source step (see the module header) over the thermo interval `dt` (`therm_dt`);
      !! no-op unless `wl%sources`. Host shim over flat kernels (outer-shim + flat-impl); allocates nothing.
      !! Visible PAR is `SW_VIS_FRAC * sf%sw_net` with the shortwave component set on and `sw_source = "q_sw"`,
      !! else the column is dark. The boundary-layer depth is `epbl%mld` (EPBL) or the KPP depth; with neither
      !! the shim stops (configure refuses it first). In-stage (`dt_therm_ratio = 1`) this call precedes the
      !! step's mixing coefficients, so that depth is the PREVIOUS step's; deferred, it is current. With
      !! `wl%sinking` it also sets `wl%wsink` from the end-of-step pools, floors sediment iron in columns at most
      !! 200 m deep (booked in `wl%fe_sed_floor`), remineralises the three sediment pools into the first live
      !! layer from the bed (no3, o2, dic, alk, fe) before `ocean_wombatlite_sink`'s diffusion solve. A failed
      !! carbonate solve (any owned cell) or pore-water solve (any owned column) stops EVERY rank (global count).
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_wombatlite_t), intent(inout) :: wl
      real(wp), intent(in) :: dt
      type(ocean_surface_flux_t), intent(in), optional :: sf
      type(ocean_epbl_t), intent(in), optional :: epbl
      type(ocean_vmix_t), intent(in), optional :: vmix
      integer :: nx, ny, nz, nsub, nfail, it, itemp, isal, ng
      real(wp) :: nfail_glob
      integer(int64) :: ncap_glob
      character(len=160) :: cap_msg
      logical :: have_sw, have_hbl_epbl, have_hbl_kpp
      real(dp) :: t_mid
      real(wp) :: dtsb, xco2_now
      integer :: co2_oor
      type(wl_dgmap_t) :: dgm

      if (.not. wl%sources) return
      if (any(wl%idx <= 0) .or. .not. allocated(wl%zw)) then
         call error_ring_push("ocean_wombatlite_source: sources on but the tracers or work fields are missing")
         error stop "ocean_wombatlite_source: sources on but the tracers or work fields are missing"
      end if
      itemp = ms%idx_temperature
      isal = ms%idx_salinity
      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      nsub = wl_nsub(dt, wl%p%dt_npzd)
      dtsb = dt/real(nsub, wp)
      wl%n_source_calls = wl%n_source_calls + 1

      have_sw = .false.
      if (present(sf)) have_sw = sf%use_components .and. sf%sw_from_qsw .and. allocated(sf%sw_net)
      have_hbl_epbl = .false.
      have_hbl_kpp = .false.
      if (present(epbl)) have_hbl_epbl = epbl%enable .and. allocated(epbl%mld)
      if (present(vmix) .and. .not. have_hbl_epbl) have_hbl_kpp = vmix%use_kpp .and. allocated(vmix%bl_depth)

      call profiler_start("ocean_wombatlite_source")
      ! Surface PAR and boundary-layer depth of this call.
      if (have_sw) then
         call wl_par0_impl(nx, ny, SW_VIS_FRAC, sf%sw_net, wl%par0)
      else
         call wl_fill2d_impl(nx, ny, 0.0_wp, wl%par0)
      end if
      if (have_hbl_epbl) then
         call wl_copy2d_impl(nx, ny, epbl%mld, wl%hbl)
      else if (have_hbl_kpp) then
         call wl_copy2d_impl(nx, ny, vmix%bl_depth, wl%hbl)
      else
         ! Backstop of the `wombatlite_validate` refusal, for a caller that bypassed it: a depth of
         ! 0 would silently put every layer below the mixed layer.
         call error_ring_push("ocean_wombatlite_source: no boundary-layer depth (neither EPBL nor KPP)")
         call global_logger%error("ocean_wombatlite_source: sources need a boundary-layer depth, from "// &
                                  "[ocean.epbl] enable or [ocean.vmix] use_kpp; neither is active")
         error stop "ocean_wombatlite_source: no boundary-layer depth (neither EPBL nor KPP)"
      end if

      ! Light and carbonate system from the START-of-step pools, held over the sub-steps.
      call wl_light_impl(nx, ny, nz, wl%p%Rho_0, ms%h_layer, ms%tracers(wl%idx(WL_PCHL))%c, &
                         ms%tracers(wl%idx(WL_DET))%c, ms%tracers(wl%idx(WL_CACO3))%c, wl%par0, wl%hbl, &
                         wl%zw, wl%radbio, wl%radmld, wl%zeuphot)
      ng = grid%nghost
      call ocean_wombatlite_carbonate_verdict(grid, ms, wl, nfail_glob)
      if (nfail_glob > 0.0_wp) then
         call error_ring_push("ocean_wombatlite_source: carbonate solve failed")
         call global_logger%error("ocean_wombatlite_source: the carbonate-chemistry solve failed in "// &
                                  "at least one cell (non-finite or non-convergent input)")
         error stop "ocean_wombatlite_source: carbonate solve failed"
      end if

      ! Air-sea fluxes from the same START-of-call surface state (before the ecosystem changes it); the
      ! deposit is at the end of the call. A non-finite flux (failed solve, bad wind / ice / pressure) stops EVERY rank.
      if (wl%gas_exchange) then
         if (.not. allocated(wl%stf_dic)) then
            call error_ring_push("ocean_wombatlite_source: gas exchange on but its work fields are missing")
            error stop "ocean_wombatlite_source: gas exchange on but its work fields are missing"
         end if
         ! No step of this window was accumulated (no per-step refresh in this build): the current inputs are the window.
         if (wl%gx_n_acc <= 0.0_wp) call ocean_wombatlite_gas_accumulate(grid, wl, dt)
         ! Atmospheric CO2: the constant, or the series at the middle of the forcing window this call consumes (the
         ! window the gas inputs above are the mean of: `[t_step_end - gx_t_acc, t_step_end]`, the whole interval on the
         ! deferred path, the steps since the previous call on the in-stage path; always inside [0, t_end]). A host scalar.
         xco2_now = wl%xco2
         if (allocated(wl%co2_t)) then
            t_mid = wl%t_step_end - 0.5_wp*wl%gx_t_acc
            wl%co2_t_read = t_mid
            call wl_co2_interp(size(wl%co2_t), wl%co2_t, wl%co2_v, t_mid, xco2_now, co2_oor)
            wl%xco2_applied = xco2_now
            if (co2_oor /= 0 .and. .not. wl%co2_hold) then
               call error_ring_push("ocean_wombatlite_source: the model time left the CO2 table")
               call global_logger%error("ocean_wombatlite_source: the model time is outside the co2_file table "// &
                                        "(co2_oor = refuse)")
               error stop "ocean_wombatlite_source: the model time left the CO2 table"
            end if
         end if
         call wl_gasex_effective_impl(nx, ny, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, wl%gx_acc_wo, &
                                      wl%gx_acc_wop, wl%gx_u10sq, wl%gx_openw, wl%gx_patm)
         call wl_gasex_flux_impl(nx, ny, nz, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, dt, &
                                 wl%p%Rho_0, xco2_now, wl%xo2, wl%convert_ts, SIL_SURF, ms%h_layer, ms%k_top, wl%zw, &
                                 ms%tracers(itemp)%c, ms%tracers(isal)%c, ms%tracers(wl%idx(WL_NO3))%c, &
                                 ms%tracers(wl%idx(WL_DIC))%c, ms%tracers(wl%idx(WL_ALK))%c, &
                                 ms%tracers(wl%idx(WL_O2))%c, wl%gx_u10sq, wl%gx_openw, wl%gx_patm, wl%hbl, &
                                 wl%stf_dic, wl%stf_o2, wl%kw_co2, wl%kw_o2, wl%gx_capped)
         ! Surface pCO2 / CO2* diagnostics (`pco2`, `dic_csurf`): the same surface solve, only when requested.
         if (wl%diag_surf) then
            call wl_gasex_surface_diag_impl(nx, ny, nz, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, &
                                            wl%convert_ts, SIL_SURF, ms%h_layer, ms%k_top, wl%zw, &
                                            ms%tracers(itemp)%c, ms%tracers(isal)%c, ms%tracers(wl%idx(WL_NO3))%c, &
                                            ms%tracers(wl%idx(WL_DIC))%c, ms%tracers(wl%idx(WL_ALK))%c, &
                                            wl%pco2_s, wl%csurf_s)
         end if
         ! The window is consumed: open the next one.
         call wl_fill2d_impl(nx, ny, 0.0_wp, wl%gx_acc_wo)
         call wl_fill2d_impl(nx, ny, 0.0_wp, wl%gx_acc_wop)
         wl%gx_t_acc = 0.0_wp
         wl%gx_n_acc = 0.0_wp
         call wl_gasex_count_nonfinite(nx, ny, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, &
                                       wl%stf_dic, wl%stf_o2, nfail)
         call halo_allreduce_max(real(nfail, wp), nfail_glob)
         if (nfail_glob > 0.0_wp) then
            call error_ring_push("ocean_wombatlite_source: non-finite air-sea gas flux")
            call global_logger%error("ocean_wombatlite_source: the air-sea CO2 or O2 flux is not finite in at "// &
                                     "least one cell (failed surface carbonate solve, or a non-finite wind, "// &
                                     "ice or pressure input)")
            error stop "ocean_wombatlite_source: non-finite air-sea gas flux"
         end if
         call wl_gasex_count_capped(nx, ny, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, wl%gx_capped, nfail)
         call halo_allreduce_sum_i8(int(nfail, int64), ncap_glob)
         ! The first call that caps is logged at info level, every later one at debug level: thin coastal top
         ! layers can cap in every interval of a long run.
         if (ncap_glob > 0_int64) then
            write (cap_msg, "(a,i0,a,i0,a)") "WOMBATlite: gas exchange: the thin-layer cap limited the piston velocity in ", &
               ncap_glob, " cell(s) this call (", wl%n_capped + ncap_glob, " cell-calls so far)"
            if (wl%n_capped == 0_int64) then
               call global_logger%info(trim(cap_msg)//"; later calls are logged at debug level")
            else
               call global_logger%debug(trim(cap_msg))
            end if
            wl%n_capped = wl%n_capped + ncap_glob
         end if
      end if

      ! Ecosystem sub-steps, then the dissolved-iron floor.
      it = wl%idx(WL_NO3)
      ! The diagnostic variant of the kernel only when a process rate is requested: with none the ecosystem
      ! step is the plain kernel, with none of the rate bookkeeping (its register footprint).
      if (wl%ndg > 0) then
         dgm = wl_dgmap_from_slots(wl%dg_slot)
         call wl_eco_diag_impl(nx, ny, nz, wl%p, dtsb, nsub, ms%h_layer, ms%tracers(itemp)%c, ms%tracers(isal)%c, &
                               wl%hbl, wl%zw, wl%radbio, wl%radmld, wl%htotal, wl%co3, wl%co2s, wl%omega_c, &
                               wl%omega_a, ms%tracers(it)%c, ms%tracers(wl%idx(WL_PHY))%c, &
                               ms%tracers(wl%idx(WL_PHYFE))%c, ms%tracers(wl%idx(WL_O2))%c, &
                               ms%tracers(wl%idx(WL_ZOO))%c, ms%tracers(wl%idx(WL_ZOOFE))%c, &
                               ms%tracers(wl%idx(WL_DET))%c, ms%tracers(wl%idx(WL_DETFE))%c, &
                               ms%tracers(wl%idx(WL_CACO3))%c, ms%tracers(wl%idx(WL_DIC))%c, &
                               ms%tracers(wl%idx(WL_ALK))%c, ms%tracers(wl%idx(WL_FE))%c, &
                               ms%tracers(wl%idx(WL_PCHL))%c, size(wl%dg, 4), dgm, wl%dg)
      else
         call wl_eco_impl(nx, ny, nz, wl%p, dtsb, nsub, ms%h_layer, ms%tracers(itemp)%c, ms%tracers(isal)%c, &
                          wl%hbl, wl%zw, wl%radbio, wl%radmld, wl%htotal, wl%co3, wl%co2s, wl%omega_c, &
                          wl%omega_a, ms%tracers(it)%c, ms%tracers(wl%idx(WL_PHY))%c, &
                          ms%tracers(wl%idx(WL_PHYFE))%c, ms%tracers(wl%idx(WL_O2))%c, &
                          ms%tracers(wl%idx(WL_ZOO))%c, ms%tracers(wl%idx(WL_ZOOFE))%c, &
                          ms%tracers(wl%idx(WL_DET))%c, ms%tracers(wl%idx(WL_DETFE))%c, &
                          ms%tracers(wl%idx(WL_CACO3))%c, ms%tracers(wl%idx(WL_DIC))%c, &
                          ms%tracers(wl%idx(WL_ALK))%c, ms%tracers(wl%idx(WL_FE))%c, &
                          ms%tracers(wl%idx(WL_PCHL))%c)
      end if
      call wl_dfe_floor_impl(nx, ny, nz, wl%p, ms%h_layer, ms%tracers(wl%idx(WL_FE))%c)

      ! Sinking: the speeds of the end-of-step pools (used by the coupled solve after the vertical
      ! diffusion), then the sediment remineralisation, deposited into the bed layer before the diffusion
      ! solve so that it enters that solve's right-hand side.
      if (wl%sinking) then
         call wl_sink_speed_impl(nx, ny, nz, wl%p, ms%h_layer, ms%tracers(wl%idx(WL_PHY))%c, &
                                 ms%tracers(wl%idx(WL_DET))%c, ms%tracers(wl%idx(WL_CACO3))%c, wl%zw, wl%wsink)
         call wl_sed_remin_impl(nx, ny, nz, wl%p, dt, wl%convert_ts, SIL_SURF, ms%h_layer, wl%zw, &
                                ms%tracers(itemp)%c, ms%tracers(isal)%c, ms%tracers(wl%idx(WL_NO3))%c, &
                                ms%tracers(wl%idx(WL_O2))%c, ms%tracers(wl%idx(WL_DIC))%c, &
                                ms%tracers(wl%idx(WL_ALK))%c, ms%tracers(wl%idx(WL_FE))%c, &
                                wl%det_sediment, wl%detfe_sediment, wl%caco3_sediment, wl%fe_sed_floor, &
                                wl%dep_caco3)
         ! `dep_caco3` is scratch here (the sinking solve rewrites it): the per-cell failure flag of the
         ! pore-water carbonate solve. Same rank-uniform verdict as the water-column solve above.
         call wl_sed_count_failed(nx, ny, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, wl%dep_caco3, &
                                  nfail)
         call halo_allreduce_max(real(nfail, wp), nfail_glob)
         if (nfail_glob > 0.0_wp) then
            call error_ring_push("ocean_wombatlite_source: sediment pore-water carbonate solve failed")
            call global_logger%error("ocean_wombatlite_source: the sediment pore-water carbonate-chemistry "// &
                                     "solve failed in at least one column (non-finite or non-convergent input)")
            error stop "ocean_wombatlite_source: sediment carbonate solve failed"
         end if
      end if
      ! Gas exchange deposit: after the whole source step (as the reference applies the surface flux after its source
      ! call), into the first live layer, before the implicit vertical solve.
      if (wl%gas_exchange) then
         call wl_gasex_deposit_impl(nx, ny, nz, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, dt, wl%p%Rho_0, &
                                    ms%h_layer, ms%k_top, wl%stf_dic, wl%stf_o2, ms%tracers(wl%idx(WL_DIC))%c, &
                                    ms%tracers(wl%idx(WL_O2))%c)
      end if
      ! Runoff and virtual-flux loads: assembled here (the runoff mean of the interval and the restoring flux
      ! exported by this thermo step's restoring apply) and deposited after the gas deposit, into the first live layer.
      if (wl%runoff_loads .or. wl%virtual_flux) then
         call wombatlite_loads_deposit(grid, ms, wl, dt, sf)
      end if
      ! Dust iron: the window mean of the steps' flux, deposited into the first live layer after the loads.
      if (wl%dust) call wombatlite_dust_deposit(grid, ms, wl, dt)
      call profiler_stop("ocean_wombatlite_source")
   end subroutine ocean_wombatlite_source

   subroutine wombatlite_dust_deposit(grid, ms, wl, dt)
      !! Deposit the window-mean dust flux `wl%dust_acc` (filled step by step by `rdb_wombatlite_dust ::
      !! wombatlite_dust_apply`) into `fe` of the first live layer, keep it as `wl%ld_fe`, and open the next window.
      !! A non-finite mean on any rank stops every rank (rank-uniform verdict) before anything is deposited. An EMPTY
      !! window (no step folded since the last deposit) is a stop too, unlike the surface loads, which fold the current
      !! value: dust exists only with the engine's reader, so an empty window is a wiring bug, not a missing input.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_wombatlite_t), intent(inout) :: wl
      real(wp), intent(in) :: dt
      integer :: nx, ny, nz, ng, nfail
      real(wp) :: nfail_glob

      if (.not. allocated(wl%dust_acc)) then
         call error_ring_push("ocean_wombatlite_source: dust on but its work fields are missing")
         error stop "ocean_wombatlite_source: dust on but its work fields are missing"
      end if
      if (wl%dust_n_acc <= 0.0_wp) then
         call error_ring_push("ocean_wombatlite_source: dust on but no step of the window was folded")
         error stop "ocean_wombatlite_source: dust on but no step of the window was folded"
      end if
      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      ng = grid%nghost
      call wl_dust_count_nonfinite(nx, ny, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, wl%dust_acc, nfail)
      call halo_allreduce_max(real(nfail, wp), nfail_glob)
      if (nfail_glob > 0.0_wp) then
         call error_ring_push("ocean_wombatlite_source: non-finite dust flux")
         call global_logger%error("ocean_wombatlite_source: the dust flux is not finite on at least one wet cell "// &
                                  "(a NaN or fill value in dust_file, or a non-finite open-water fraction)")
         error stop "ocean_wombatlite_source: non-finite dust flux"
      end if
      call wl_dust_deposit_impl(nx, ny, nz, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, dt, wl%p%Rho_0, &
                                ms%h_layer, ms%k_top, wl%dust_acc, wl%ld_fe, ms%tracers(wl%idx(WL_FE))%c)
      call wl_fill2d_impl(nx, ny, 0.0_wp, wl%dust_acc)
      wl%dust_t_acc = 0.0_wp
      wl%dust_n_acc = 0.0_wp
   end subroutine wombatlite_dust_deposit

   subroutine wombatlite_loads_deposit(grid, ms, wl, dt, sf)
      !! Assemble the four load fluxes (`wl%ld_no3 ld_det ld_dic ld_alk`) from the window-mean liquid runoff and the
      !! exported restoring flux, deposit them, and open the next runoff window. Host shim over explicit-shape kernels.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_wombatlite_t), intent(inout) :: wl
      real(wp), intent(in) :: dt
      type(ocean_surface_flux_t), intent(in), optional :: sf
      integer :: nx, ny, nz, ng

      if (.not. allocated(wl%ld_no3)) then
         call error_ring_push("ocean_wombatlite_source: loads on but their work fields are missing")
         error stop "ocean_wombatlite_source: loads on but their work fields are missing"
      end if
      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      ng = grid%nghost
      if (wl%runoff_loads .and. wl%ld_n_acc <= 0.0_wp) then
         ! No step of this window was accumulated (no per-step call in this build): the current runoff is the window.
         if (.not. present(sf)) then
            call error_ring_push("ocean_wombatlite_source: runoff loads on but no surface flux slot")
            error stop "ocean_wombatlite_source: runoff loads on but no surface flux slot"
         end if
         call ocean_wombatlite_loads_accumulate(grid, sf, wl, dt)
      end if
      call wl_loads_flux_impl(nx, ny, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, wl%runoff_loads, &
                              wl%virtual_flux, wl%r_no3, wl%r_det, wl%r_dic, wl%r_alk, wl%v_no3, wl%v_dic, wl%v_alk, &
                              wl%ld_acc_lr, wl%vf_restore, wl%ld_no3, wl%ld_det, wl%ld_dic, wl%ld_alk)
      call wl_loads_deposit_impl(nx, ny, nz, ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, dt, wl%p%Rho_0, &
                                 wl%runoff_loads, ms%h_layer, ms%k_top, wl%ld_no3, wl%ld_det, wl%ld_dic, wl%ld_alk, &
                                 ms%tracers(wl%idx(WL_NO3))%c, ms%tracers(wl%idx(WL_DET))%c, &
                                 ms%tracers(wl%idx(WL_DIC))%c, ms%tracers(wl%idx(WL_ALK))%c)
      ! The runoff window is consumed: open the next one.
      if (wl%runoff_loads) then
         call wl_fill2d_impl(nx, ny, 0.0_wp, wl%ld_acc_lr)
         wl%ld_t_acc = 0.0_wp
         wl%ld_n_acc = 0.0_wp
      end if
   end subroutine wombatlite_loads_deposit

   subroutine ocean_wombatlite_loads_accumulate(grid, sf, wl, dt)
      !! Fold the current liquid runoff `sf%lrunoff` into the window mean `wl%ld_acc_lr` over the owned cells
      !! (`rdb_wombatlite_inputs :: wl_loads_accumulate_impl`, `w = dt/(t_acc + dt)`, `dt` the length of this step), then
      !! advance the window counters. No-op unless `runoff_loads`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_flux_t), intent(in) :: sf
      type(ocean_wombatlite_t), intent(inout) :: wl
      real(wp), intent(in) :: dt
      integer :: ng
      real(wp) :: w

      if (.not. wl%runoff_loads) return
      if (.not. allocated(wl%ld_acc_lr) .or. .not. allocated(sf%lrunoff)) return
      ng = grid%nghost
      w = dt/(wl%ld_t_acc + dt)
      call wl_loads_accumulate_impl(grid%nx_total, grid%ny_total, ng + 1, ng + grid%nx_phys, ng + 1, &
                                    ng + grid%ny_phys, w, sf%lrunoff, wl%ld_acc_lr)
      wl%ld_t_acc = wl%ld_t_acc + dt
      wl%ld_n_acc = wl%ld_n_acc + 1.0_wp
   end subroutine ocean_wombatlite_loads_accumulate

   subroutine ocean_wombatlite_step_inputs(grid, sf, wl, t, dt)
      !! Once per outer step, after the surface-forcing fillers: record the model time of the end of the step (`t + dt`,
      !! for the CO2 series) and fold the step's liquid runoff into the window mean of the thermo interval (the surface
      !! flux slot holds only the latest step's sample at the time of the source call). No-op unless the slot has
      !! `runoff_loads` or a CO2 series.
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_flux_t), intent(in) :: sf
      type(ocean_wombatlite_t), intent(inout) :: wl
      real(dp), intent(in) :: t
      real(wp), intent(in) :: dt

      wl%t_step_end = t + dt
      call ocean_wombatlite_loads_accumulate(grid, sf, wl, dt)
   end subroutine ocean_wombatlite_step_inputs

   subroutine ocean_wombatlite_gas_accumulate(grid, wl, dt)
      !! Fold the current gas-exchange inputs (`gx_u10sq`, `gx_openw`, `gx_patm`) into the window means over the owned
      !! cells (`rdb_wombatlite_gasex :: wl_gasex_accumulate_impl`, `w = dt/(t_acc + dt)`, with `dt` the length of
      !! this step), then advance the window counters. Called every outer step by `ocean_wombatlite_gas_inputs`, and by
      !! the source call itself when no step of its window was accumulated. No-op unless `gas_exchange`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_wombatlite_t), intent(inout) :: wl
      real(wp), intent(in) :: dt
      integer :: ng
      real(wp) :: w

      if (.not. wl%gas_exchange) return
      if (.not. allocated(wl%gx_acc_wo)) return
      ng = grid%nghost
      w = dt/(wl%gx_t_acc + dt)
      call wl_gasex_accumulate_impl(grid%nx_total, grid%ny_total, ng + 1, ng + grid%nx_phys, ng + 1, &
                                    ng + grid%ny_phys, w, wl%gx_u10sq, wl%gx_openw, wl%gx_patm, wl%gx_acc_wo, &
                                    wl%gx_acc_wop)
      wl%gx_t_acc = wl%gx_t_acc + dt
      wl%gx_n_acc = wl%gx_n_acc + 1.0_wp
   end subroutine ocean_wombatlite_gas_accumulate

#ifndef RDB_NO_NETCDF
   subroutine ocean_wombatlite_gas_inputs(grid, metrics, atm, ms, bulk, wl, dt)
      !! Refresh the three inputs of the gas exchange from the prescribed atmosphere and the bulk forcing, once per
      !! outer step right after `bulk_forcing_apply`, and fold them into the window means the source call uses (at
      !! `dt_therm_ratio > 1` the mean over the steps of the thermo interval, as OM3 couples): squared 10 m wind speed
      !! (relative to the surface current when `[ocean.atm_forcing] wind_relative`, as the bulk formulae), the
      !! open-water fraction `bulk%open_water` (the ice fraction every other ocean consumer uses, set by the sea-ice
      !! slot when `[ocean.ice] enable`, else 1) and the sea-level pressure in atm. Owned cells only. `dt` is the outer
      !! step. No-op unless `gas_exchange`. In the constant-wind test mode (`wind_const >= 0`) the inputs stay at their
      !! allocation values but are still folded into the window, so that path exercises the same state. Needs the
      !! NetCDF build, which has the bulk forcing; without it only the test-only constant wind exists.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(atm_state_t), intent(in) :: atm
      type(multilayer_state_t), intent(in) :: ms
      type(bulk_forcing_t), intent(in) :: bulk
      type(ocean_wombatlite_t), intent(inout) :: wl
      real(wp), intent(in) :: dt
      ! assumed-shape-ok: the outer shim passes plain allocatables to explicit-shape `_impl` kernels

      if (.not. wl%gas_exchange) return
      if (wl%wind_const < 0.0_wp) then
         if (.not. (bulk%enable .and. atm%enable)) return
         call wl_gasex_inputs_impl(grid%nx_total, grid%ny_total, grid%nghost, grid%nx_phys, grid%ny_phys, ms%nz_ml, &
                                   bulk%cfg_atm%wind_relative, metrics%wet_T, metrics%angle_dx, atm%uas, atm%vas, &
                                   atm%psl, bulk%open_water, ms%u_face_x_layer, ms%v_face_y_layer, ms%h_layer, &
                                   ms%k_top, wl%pa_per_atm, wl%gx_u10sq, wl%gx_openw, wl%gx_patm)
      end if
      call ocean_wombatlite_gas_accumulate(grid, wl, dt)
   end subroutine ocean_wombatlite_gas_inputs
#endif

   subroutine ocean_wombatlite_sink(grid, ms, wl, dt, vd, vmix)
      !! The coupled sinking solve and the burial step of one thermo interval, called right after
      !! `vdiff_apply_tracers` with the same `dt` (see `rdb_wombatlite_sink`). Detritus, detrital iron and
      !! CaCO3 are not diffused by `vdiff_apply_tracers` (`do_vertical_diffusion = .false.`); here each is
      !! solved with the diffusion matrix of the other passive tracers (`vmix%ks` with a mixing closure,
      !! else the scalar `K_v_tracer`) plus the upwind sinking, and what leaves the bed layer goes to the
      !! sediment and the burial ledgers. No-op unless `wl%sinking`. Host shim over explicit-shape kernels.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_wombatlite_t), intent(inout) :: wl
      real(wp), intent(in) :: dt
      type(ocean_vdiff_t), intent(in) :: vd
      type(ocean_vmix_t), intent(in) :: vmix
      integer :: nx, ny, nz
      real(wp) :: kscalar

      if (.not. wl%sinking) return
      if (any(wl%idx <= 0) .or. .not. allocated(wl%wsink)) then
         call error_ring_push("ocean_wombatlite_sink: sinking on but the tracers or work fields are missing")
         error stop "ocean_wombatlite_sink: sinking on but the tracers or work fields are missing"
      end if
      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      call profiler_start("ocean_wombatlite_sink")
      if (vmix%use_closure .and. allocated(vmix%ks)) then
         call sink_three(nx, ny, nz, vd%use_harmonic, dt, ms, wl, vmix%ks)
      else
         kscalar = max(vd%K_v_tracer, 0.0_wp)
         call wl_sink_kd_fill_impl(nx, ny, nz, kscalar, wl%kd)
         call sink_three(nx, ny, nz, vd%use_harmonic, dt, ms, wl, wl%kd)
      end if
      wl%n_sink_calls = wl%n_sink_calls + 1
      call wl_bury_impl(nx, ny, nz, wl%p, dt, ms%h_layer, ms%tracers(wl%idx(WL_O2))%c, wl%dep_det, &
                        wl%dep_detfe, wl%dep_caco3, wl%det_sediment, wl%detfe_sediment, wl%caco3_sediment, &
                        wl%bury_c, wl%bury_fe, wl%bury_caco3)
      call profiler_stop("ocean_wombatlite_sink")
   end subroutine ocean_wombatlite_sink

   subroutine sink_three(nx, ny, nz, use_harmonic, dt, ms, wl, kappa)
      !! The three coupled solves (detritus, detrital iron, CaCO3) with one diffusivity field.
      integer, intent(in) :: nx, ny, nz
      logical, intent(in) :: use_harmonic
      real(wp), intent(in) :: dt
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_wombatlite_t), intent(inout) :: wl
      real(wp), intent(in) :: kappa(nx, ny, nz + 1)
      integer :: it

      it = wl%idx(WL_DET)
      call wl_sink_solve_impl(nx, ny, nz, use_harmonic, dt, wl%p%Rho_0, 1.0_wp, kappa, ms%h_layer, wl%wsink, &
                              ms%tracers(it)%c, wl%sk_cp, wl%sk_rhs, wl%dep_det)
      it = wl%idx(WL_DETFE)
      call wl_sink_solve_impl(nx, ny, nz, use_harmonic, dt, wl%p%Rho_0, 1.0_wp, kappa, ms%h_layer, wl%wsink, &
                              ms%tracers(it)%c, wl%sk_cp, wl%sk_rhs, wl%dep_detfe)
      it = wl%idx(WL_CACO3)
      call wl_sink_solve_impl(nx, ny, nz, use_harmonic, dt, wl%p%Rho_0, wl%p%wcaco3/wl%p%wdetbio, kappa, &
                              ms%h_layer, wl%wsink, ms%tracers(it)%c, wl%sk_cp, wl%sk_rhs, wl%dep_caco3)
   end subroutine sink_three

#include "rdb_vanished_layer.inc"

end module rdb_wombatlite
