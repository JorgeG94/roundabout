submodule(rdb_ocean_state) rdb_ocean_state_restart
   !! Host-only restart registry, metadata and read bodies (restart WRITE stays in the parent,
   !! `rdb_ocean_state.F90`, because it is the D->H pull side; see it for the public interface).
   use rdb_ice_cice_restart, only: ice_legacy_t, ice_cice_restart_resume, ICE_RESUME_V2, ICE_RESUME_FAILED, ICE_RESUME_COLD
   use rdb_ice_restart_convert, only: ice_convert_report_t
   use rdb_ice_restart_register, only: ice_cice_register_restart
#ifndef RDB_NO_NETCDF
   use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension, &
                     nf90_nowrite, nf90_noerr
#endif
   implicit none

contains

   module subroutine ocean_state_build_restart_registry(state, grid, reg)
      !!Walk the ocean god state and register every field that must checkpoint for a bit-exact
      !!step-(N+1) resume: barotropic `h`, `u_face_x`, `v_face_y`; multilayer `h_layer`,
      !!`u/v_face_x/y_layer`; every `tracers(:)%c`; and the allocated extras in the body (`vmix%kv`
      !!is read before it is recomputed, so it must persist).
      !!Excluded: `Q_heat`/`Q_salt` views (unless the surface flux is on), RK saves, barotropic
      !!accumulators, `bt_H_ref` and `metrics%z_draft` (rebuilt from the input at configure),
      !!per-stage `mass_flux_*`, and the `ocean_obc_t` lines and the `data_*` arrays of `bc`
      !!(rebuilt from the edge files at the top of every step). A slot joins with `reg%register_2d`/`_3d`/`_scalar`;
      !!entries are required on read unless `optional=.true.`. Read runs before
      !!`ocean_state_enter_data`; same-decomposition resume only.
      type(ocean_state_t), intent(in), target :: state
      type(hgrid_t), intent(in) :: grid
      type(restart_registry_t), intent(inout) :: reg
      logical :: cice_wind_req, sis2_wind

      integer :: it
      character(len=64) :: tag

      ! The prescribed-atmosphere bulk forcing is a NetCDF-only slot; without NetCDF it cannot be on.
#ifndef RDB_NO_NETCDF
      cice_wind_req = state%bulk_forcing%cice_wind
      sis2_wind = state%bulk_forcing%sis2_wind
#else
      cice_wind_req = .false.
      sis2_wind = .false.
#endif
      call reg%clear()

      !Ghost policy: physical wall ghosts are owned state (the slow-tendency operators read them and
      !no wall-mirror op rebuilds them), so they are written. Periodic/fold seam and halo ghosts are
      !redundant (rebuilt by the stage-entry wrap and the halo exchange on resume). The owned-slice
      !machinery in `restart_entry_t` serves the ghostless edge buffers (OBC rings).
      call reg%register_2d("bt_h", state%barotropic%h, 0, &
                           size(state%barotropic%h, 1), size(state%barotropic%h, 2))
      call reg%register_2d("bt_u_face_x", state%barotropic%u_face_x, 0, &
                           size(state%barotropic%u_face_x, 1), size(state%barotropic%u_face_x, 2))
      call reg%register_2d("bt_v_face_y", state%barotropic%v_face_y, 0, &
                           size(state%barotropic%v_face_y, 1), size(state%barotropic%v_face_y, 2))

      if (state%use_multilayer) then
         ! --- Multilayer prognostics ---
         call register_full_3d(reg, "ml_h_layer", state%multilayer%h_layer)
         call register_full_3d(reg, "ml_u_face_x_layer", state%multilayer%u_face_x_layer)
         call register_full_3d(reg, "ml_v_face_y_layer", state%multilayer%v_face_y_layer)

         ! --- Tracers (registry-of-registries) ---
         if (allocated(state%multilayer%tracers)) then
            do it = 1, size(state%multilayer%tracers)
               if (it == state%ice_frazil%idx) cycle
               write (tag, "(A,I0)") "tracer_c_", it
               call register_full_3d(reg, trim(tag), state%multilayer%tracers(it)%c)
            end do
         end if
         ! --- Suspended frazil crystals: their own OPTIONAL tag, not counted in the file's
         !     `n_tracers`, so an experiment with crystals branches from a checkpoint without them
         !     (they start at zero) and the reverse. ---
         if (state%ice_frazil%idx > 0) then
            call register_full_3d_opt(reg, "ice_frazil_conc", state%multilayer%tracers(state%ice_frazil%idx)%c)
         end if
         ! --- pred_corr step time-means.  Under `[ocean.bt] split_scheme="pred_corr"` these are
         !     CARRIED STATE, not scratch: the predictor's Coriolis-advection and horizontal
         !     viscosity read u_av/v_av/h_av, and the dyn loop seeds them from the initial state
         !     only at `outer_step_count == 0`.  A resume restores outer_step_count from the file,
         !     so that seed does not re-fire; without checkpointing them the first post-restart
         !     predictor reads the allocation zeros (a zero-thickness h_av) and the resume is not
         !     bit-exact.  `optional=.true.`: an ssp_rk2 checkpoint has no such variables (they are
         !     unread there) and must still resume. ---
         if (allocated(state%multilayer%u_av_layer)) then
            call reg%register_3d("ml_u_av_layer", state%multilayer%u_av_layer, 0, &
                                 size(state%multilayer%u_av_layer, 1), &
                                 size(state%multilayer%u_av_layer, 2), optional=.true.)
         end if
         if (allocated(state%multilayer%v_av_layer)) then
            call reg%register_3d("ml_v_av_layer", state%multilayer%v_av_layer, 0, &
                                 size(state%multilayer%v_av_layer, 1), &
                                 size(state%multilayer%v_av_layer, 2), optional=.true.)
         end if
         if (allocated(state%multilayer%h_av_layer)) then
            call reg%register_3d("ml_h_av_layer", state%multilayer%h_av_layer, 0, &
                                 size(state%multilayer%h_av_layer, 1), &
                                 size(state%multilayer%h_av_layer, 2), optional=.true.)
         end if
         ! --- pred_corr carried viscous tendency.  The predictor does NOT recompute the lateral
         !     viscosity: it reuses the previous step's corrector `du_visc`/`dv_visc` (MOM6
         !     `diffu(u[n-1])`, `rdb_ocean_dyn`'s `is_pred` gate), so these buffers are CARRIED
         !     STATE under pred_corr.  Unregistered, the first post-restart predictor reads the
         !     device-zeroed payload (one step with no lateral viscosity) and the resume is not
         !     bit-exact.  Under ssp_rk2 they are recomputed before every read, so restoring them
         !     is inert.  `optional=.true.` so an older checkpoint still resumes. ---
         if (allocated(state%hvisc%du_visc%data)) then
            call register_full_3d_opt(reg, "hvisc_du_visc", state%hvisc%du_visc%data)
         end if
         if (allocated(state%hvisc%dv_visc%data)) then
            call register_full_3d_opt(reg, "hvisc_dv_visc", state%hvisc%dv_visc%data)
         end if
         ! --- ab3: the two older time levels it extrapolates from, and how many
         !     of them are filled.  `optional=.true.`: from a checkpoint of another
         !     scheme the count stays 0 and `ab3` starts with an Euler step. ---
         if (allocated(state%dyn%ab_cor_u1)) then
            call register_full_3d_opt(reg, "ab_cor_u1", state%dyn%ab_cor_u1)
            call register_full_3d_opt(reg, "ab_cor_u2", state%dyn%ab_cor_u2)
            call register_full_3d_opt(reg, "ab_cor_v1", state%dyn%ab_cor_v1)
            call register_full_3d_opt(reg, "ab_cor_v2", state%dyn%ab_cor_v2)
            call reg%register_2d("ab_ref_u1", state%dyn%ab_ref_u1, 0, &
                                 size(state%dyn%ab_ref_u1, 1), size(state%dyn%ab_ref_u1, 2), optional=.true.)
            call reg%register_2d("ab_ref_u2", state%dyn%ab_ref_u2, 0, &
                                 size(state%dyn%ab_ref_u2, 1), size(state%dyn%ab_ref_u2, 2), optional=.true.)
            call reg%register_2d("ab_ref_v1", state%dyn%ab_ref_v1, 0, &
                                 size(state%dyn%ab_ref_v1, 1), size(state%dyn%ab_ref_v1, 2), optional=.true.)
            call reg%register_2d("ab_ref_v2", state%dyn%ab_ref_v2, 0, &
                                 size(state%dyn%ab_ref_v2, 1), size(state%dyn%ab_ref_v2, 2), optional=.true.)
            call reg%register_scalar("ab_n_old", state%dyn%ab_n_old, optional=.true.)
         end if
      end if

      ! --- rho_layer: diagnosed each stage, but NOT recomputed on dt_therm-skipped slow steps, so
      !     the value carried forward is thermo-step-dependent.  Checkpoint it. ---
      if (state%use_multilayer .and. allocated(state%multilayer%rho_layer)) then
         call register_full_3d(reg, "ml_rho_layer", state%multilayer%rho_layer)
      end if

      call register_mixing_state(state, reg)

      call register_ice_flux_diags(state, reg)

      call register_surface_flux(state, reg)

      call register_ice_dynamics_column(state, reg)

      call register_wombatlite(state, reg)

      ! --- CICE-port ice state (v2 tags, `ice_state_version`): only when the
      !     slot is live, i.e. `scheme = "cice"`; never under "sis2". ---
      if (state%ice%cice%is_init) call ice_cice_register_restart(state%ice%cice, reg)
      ! The run slots of the same scheme: the persistent centre ice-ocean stress and the
      ! mid-window flux averager.
      if (state%icec%is_init) call state%icec%register_restart(reg)

      call register_ice_cgrid(state, reg, cice_wind_req, sis2_wind)

      ! --- Tidal-mixing + law-of-the-wall BBL kd_int (merged every stage).  Their column solves
      !     refresh once per thermo interval, so a resume between refreshes (always the case under
      !     `diabatic_first = .false.`, where the refresh is the interval's last step) must carry
      !     the interval's diffusivity: a cold zero would drop the closure for the rest of the
      !     interval.  `optional` for older checkpoints. ---
      if (allocated(state%vmix_tidal%kd_int)) then
         call register_full_3d_opt(reg, "tidal_kd_int", state%vmix_tidal%kd_int)
      end if
      if (allocated(state%vdiff%bbl_mix%kd_int)) then
         call register_full_3d_opt(reg, "bbl_kd_int", state%vdiff%bbl_mix%kd_int)
      end if

      ! --- Kappa-shear kd_int / tke_int (merged every stage) ---
      if (allocated(state%kshear%kd_int)) then
         call register_full_3d(reg, "kshear_kd_int", state%kshear%kd_int)
      end if
      if (allocated(state%kshear%tke_int)) then
         call register_full_3d(reg, "kshear_tke_int", state%kshear%tke_int)
      end if

      ! --- Kappa-shear vertex corner diffusivity `kd_corner`: written by `kappa_shear_compute` and
      !     read by `vdiff_apply_momentum`'s `kv_corner_source`, but refreshed only at stage 1 of a
      !     thermo step, while `visc_rem_precompute` reads it at the start of every stage.
      !     Unregistered, a warm restart drops the corner viscosity from the first stage's remnant
      !     matrix (compat row c069). `optional=.true.`: an older checkpoint re-seeds 0 for the
      !     first stage only. ---
      if (allocated(state%kshear%kd_corner)) then
         call register_full_3d_opt(reg, "kshear_kd_corner", state%kshear%kd_corner)
      end if

      ! --- Live persistent BC state ---
      ! Chapman radiation corner scalars: host-side, always present.
      call reg%register_scalar("bc_eta_old_chapman_w", state%bc%eta_old_chapman_w)
      call reg%register_scalar("bc_eta_old_chapman_e", state%bc%eta_old_chapman_e)
      call reg%register_scalar("bc_eta_old_chapman_s", state%bc%eta_old_chapman_s)
      call reg%register_scalar("bc_eta_old_chapman_n", state%bc%eta_old_chapman_n)
      ! Tracer reservoirs: rank-3 (edge, layer, tracer); device-mapped
      ! when allocated, so they join the update-self walk by default.
      if (allocated(state%bc%tres_west)) then
         call register_full_3d(reg, "bc_tres_west", state%bc%tres_west)
      end if
      if (allocated(state%bc%tres_east)) then
         call register_full_3d(reg, "bc_tres_east", state%bc%tres_east)
      end if
      if (allocated(state%bc%tres_south)) then
         call register_full_3d(reg, "bc_tres_south", state%bc%tres_south)
      end if
      if (allocated(state%bc%tres_north)) then
         call register_full_3d(reg, "bc_tres_north", state%bc%tres_north)
      end if
   end subroutine ocean_state_build_restart_registry

   subroutine register_mixing_state(state, reg)
      !! Boundary-layer depths, diffusivities, eddy energy, GM/MLE carry-over, wet mask and viscous remnant.
      type(ocean_state_t), intent(in), target :: state
      type(restart_registry_t), intent(inout) :: reg

      ! --- KPP lagged BL-depth seed: the V_t^2 wstar3_lagged term reads the previous step's
      !     bl_depth.  Allocated unconditionally; required for a bit-exact KPP resume. ---
      if (allocated(state%vmix%bl_depth)) then
         call reg%register_2d("vmix_bl_depth", state%vmix%bl_depth, 0, &
                              size(state%vmix%bl_depth, 1), size(state%vmix%bl_depth, 2))
      end if

      ! --- vmix%kv. `visc_rem_precompute` runs at the start of every pred_corr stage, before this
      !     stage's `vmix_apply_in_stage` recomputes `kv`, so it reads the previous stage's `kv` by
      !     design. Unregistered, a warm restart re-seeds `kv` from the cold background and perturbs
      !     the first resumed `visc_rem` (gate:
      !     `tests/regression/compat_expect.py::restart_visc_rem`). Always registered (one extra
      !     `(nx, ny, nz+1)` field); `optional=.true.`, so an older checkpoint re-seeds `kv` cold.
      !     ---
      if (allocated(state%vmix%kv)) then
         call register_full_3d_opt(reg, "vmix_kv", state%vmix%kv)
      end if

      ! --- EPBL prev-MLD seed + kd_int (merged every stage) ---
      if (allocated(state%epbl%mld)) then
         call reg%register_2d("epbl_mld", state%epbl%mld, 0, &
                              size(state%epbl%mld, 1), size(state%epbl%mld, 2))
      end if
      if (allocated(state%epbl%kd_int)) then
         call register_full_3d(reg, "epbl_kd_int", state%epbl%kd_int)
      end if
      ! The last solve's surface buoyancy flux, which the Bodner MLE reads at the top of the next
      ! step (its w* scale) before EPBL refreshes it.  optional: an older checkpoint keeps 0.
      if (allocated(state%epbl%b0)) then
         call reg%register_2d("epbl_b0", state%epbl%b0, 0, &
                              size(state%epbl%b0, 1), size(state%epbl%b0, 2), optional=.true.)
      end if

      ! --- MEKE prognostic eddy-energy field: without it the spun-up eddy field cold-resets to 0
      !     each restart.  Allocated whenever the multilayer path is on. ---
      if (allocated(state%meke%meke)) then
         call reg%register_2d("meke", state%meke%meke, 0, &
                              size(state%meke%meke, 1), size(state%meke%meke, 2))
      end if

      ! --- Gent-McWilliams carried state.  The GM operator runs AFTER the dynamics of step n
      !     (`run_gm_step`) and leaves its PE release `gm_src`, which MEKE reads at the top of
      !     step n+1: carried, so a resume between the two must restore it.  With
      !     `dt_therm_ratio > 1` the GM operator also runs on the steps BETWEEN thermo refreshes,
      !     reading the slopes and the VarMix(+MEKE) base KhTh the last thermo step left, which
      !     are carried as well (at ratio 1 they are recomputed before every read, so restoring
      !     them is inert).  Registered on EVERY GM run: this registry is built for the read
      !     BEFORE `configure_ocean_vmix` sets `dyn%dt_therm_ratio`, so the ratio cannot gate it
      !     (gate `restart_engine_bit_exact_gm_meke_varmix_therm2`).  All optional: an older
      !     checkpoint still resumes. ---
      if (state%gm%enable .and. allocated(state%gm%gm_src)) then
         call reg%register_2d("gm_src", state%gm%gm_src, 0, &
                              size(state%gm%gm_src, 1), size(state%gm%gm_src, 2), optional=.true.)
         if (allocated(state%slopes%slope_x)) then
            call register_full_3d_opt(reg, "slopes_slope_x", state%slopes%slope_x)
            call register_full_3d_opt(reg, "slopes_slope_y", state%slopes%slope_y)
            call register_full_3d_opt(reg, "slopes_n2_u", state%slopes%n2_u)
            call register_full_3d_opt(reg, "slopes_n2_v", state%slopes%n2_v)
         end if
         if (state%varmix%enable .and. allocated(state%varmix%khth_u)) then
            call reg%register_2d("varmix_khth_u", state%varmix%khth_u, 0, &
                                 size(state%varmix%khth_u, 1), size(state%varmix%khth_u, 2), &
                                 optional=.true.)
            call reg%register_2d("varmix_khth_v", state%varmix%khth_v, 0, &
                                 size(state%varmix%khth_v, 1), size(state%varmix%khth_v, 2), &
                                 optional=.true.)
         end if
      end if

      ! --- Fox-Kemper / Bodner MLE running-mean MLD (`mld_decay_time > 0`, e.g. OM3's 30-day
      !     filter): carried across steps, so a resume that re-seeded it from the instantaneous
      !     MLD changed the restratifying transport from the first step.  Registered whenever the
      !     MLE is on (the decay time is set at configure, after this read); optional: a
      !     checkpoint without it keeps the unseeded sentinel and re-seeds as before. ---
      if (state%mle%enable .and. allocated(state%mle%mld_filtered)) then
         call reg%register_2d("mle_mld_filtered", state%mle%mld_filtered, 0, &
                              size(state%mle%mld_filtered, 1), size(state%mle%mld_filtered, 2), &
                              optional=.true.)
      end if

      ! --- Wet/dry hysteresis mask: persistent front state (wet/dry/held-in-band).  optional: a
      !     checkpoint without it re-seeds from depth at configure instead of failing. ---
      if (allocated(state%dyn%bt_work%wd_wet_dyn)) then
         call reg%register_2d("wd_wet_dyn", state%dyn%bt_work%wd_wet_dyn, 0, &
                              size(state%dyn%bt_work%wd_wet_dyn, 1), &
                              size(state%dyn%bt_work%wd_wet_dyn, 2), optional=.true.)
      end if

      ! --- Viscous remnant gamma (`bt_work%visc_rem_u/v`): REFRESHED, not re-derived from scratch,
      !     by the stage-end vdiff producer (`bt_visc_rem_producer`) and the pre-substep
      !     `visc_rem_precompute` (`forcing_visc_rem`/`renorm_visc_rem`/`bt_rem_from_visc_rem`).
      !     A cold resume without it would restart every post-restart stage from the `source=1.0`
      !     init value, one stage's refresh behind a continued run (consumers read the PREVIOUS
      !     stage's gamma by design; see `bt_visc_rem_producer` in `rdb_barotropic_workstate`).
      !     Allocated unconditionally by `barotropic_workstate_t%init`.  `optional=.true.`: an
      !     older checkpoint re-seeds at 1.0, as a cold start (gate: compat row
      !     `restart_visc_rem`). ---
      if (allocated(state%dyn%bt_work%visc_rem_u)) then
         call register_full_3d_opt(reg, "bt_visc_rem_u", state%dyn%bt_work%visc_rem_u)
      end if
      if (allocated(state%dyn%bt_work%visc_rem_v)) then
         call register_full_3d_opt(reg, "bt_visc_rem_v", state%dyn%bt_work%visc_rem_v)
      end if
   end subroutine register_mixing_state

   subroutine register_ice_flux_diags(state, reg)
      !! Sea-ice frazil bank and flux diagnostics.
      type(ocean_state_t), intent(in), target :: state
      type(restart_registry_t), intent(inout) :: reg

      ! --- Sea-ice frazil bank: un-spent supercooling heat the ice model consumes.  PERSISTENT
      !     (accumulates across steps), so a restart must carry it or banked energy is silently
      !     discarded.  optional: only ice-on runs write it, and an ice-on resume from an older
      !     checkpoint re-seeds 0. ---
      if (allocated(state%ice%frazil_heat)) then
         call reg%register_2d("ice_frazil_heat", state%ice%frazil_heat, 0, &
                              size(state%ice%frazil_heat, 1), &
                              size(state%ice%frazil_heat, 2), optional=.true.)
      end if

      ! --- Sea-ice flux diagnostics. `salt_flux_diag`, `heat_flux_diag` and `sw_thru_diag` are
      !     REQUIRED for restart-exact Q_salt/Q_heat/shortwave refill (the coupler rebuilds them
      !     from these every thermo step; the resume fold re-applies them). `m_frozen_diag` and
      !     `m_melt_diag` are diagnostic continuity only. All optional: an older checkpoint re-seeds
      !     0 (a one-window cold start) rather than failing. Per-step scratch (the
      !     atmospheric-forcing seam, the column driver buffers, `sw_thru`) is recomputed every
      !     thermo step and deliberately NOT registered. ---
      if (allocated(state%ice%m_frozen_diag)) then
         call reg%register_2d("ice_m_frozen_diag", state%ice%m_frozen_diag, 0, &
                              size(state%ice%m_frozen_diag, 1), &
                              size(state%ice%m_frozen_diag, 2), optional=.true.)
      end if
      if (allocated(state%ice%salt_flux_diag)) then
         call reg%register_2d("ice_salt_flux_diag", state%ice%salt_flux_diag, 0, &
                              size(state%ice%salt_flux_diag, 1), &
                              size(state%ice%salt_flux_diag, 2), optional=.true.)
      end if
      if (allocated(state%ice%m_melt_diag)) then
         call reg%register_2d("ice_m_melt_diag", state%ice%m_melt_diag, 0, &
                              size(state%ice%m_melt_diag, 1), &
                              size(state%ice%m_melt_diag, 2), optional=.true.)
      end if
      if (allocated(state%ice%m_congel_win)) then
         call reg%register_2d("ice_m_congel_win", state%ice%m_congel_win, 0, &
                              size(state%ice%m_congel_win, 1), &
                              size(state%ice%m_congel_win, 2), optional=.true.)
      end if
      if (allocated(state%ice%m_meltt_win)) then
         call reg%register_2d("ice_m_meltt_win", state%ice%m_meltt_win, 0, &
                              size(state%ice%m_meltt_win, 1), &
                              size(state%ice%m_meltt_win, 2), optional=.true.)
      end if
      if (allocated(state%ice%m_meltb_win)) then
         call reg%register_2d("ice_m_meltb_win", state%ice%m_meltb_win, 0, &
                              size(state%ice%m_meltb_win, 1), &
                              size(state%ice%m_meltb_win, 2), optional=.true.)
      end if
      if (allocated(state%ice%m_snoice_win)) then
         call reg%register_2d("ice_m_snoice_win", state%ice%m_snoice_win, 0, &
                              size(state%ice%m_snoice_win, 1), &
                              size(state%ice%m_snoice_win, 2), optional=.true.)
      end if
      if (allocated(state%ice%heat_flux_diag)) then
         call reg%register_2d("ice_heat_flux_diag", state%ice%heat_flux_diag, 0, &
                              size(state%ice%heat_flux_diag, 1), &
                              size(state%ice%heat_flux_diag, 2), optional=.true.)
      end if
      if (allocated(state%ice%sw_thru_diag)) then
         call reg%register_2d("ice_sw_thru_diag", state%ice%sw_thru_diag, 0, &
                              size(state%ice%sw_thru_diag, 1), &
                              size(state%ice%sw_thru_diag, 2), optional=.true.)
      end if
   end subroutine register_ice_flux_diags

   subroutine register_surface_flux(state, reg)
      !! Cavity melt and the assembled surface fluxes.
      type(ocean_state_t), intent(in), target :: state
      type(restart_registry_t), intent(inout) :: reg

      ! --- Ice-shelf cavity basal melt: the two OWNED surface-flux components are registered
      !     (`Q_heat`/`Q_salt` stay derived). `heat_cavity`/`salt_cavity` are time-varying (written
      !     at the end of step N, integrated on N+1), so without them a warm restart applies zero
      !     melt on its first step; `optional=.true.` resumes an older checkpoint with the zero
      !     seed. Carried slot state the first resumed step reads before the finalize rewrites it:
      !     `cavity_melt`, `cavity_active`, `cavity_s_far`, `cavity_t_b` (for `freshwater='mass'`),
      !     `cavity_ustar` and `shelf_stress` (KPP/EPBL read the previous outer step's
      !     `stress_shelf`). The other slot arrays are written by the finalize before anything reads
      !     them. ---
      if (allocated(state%surface_flux%heat_cavity)) then
         call reg%register_2d("sf_heat_cavity", state%surface_flux%heat_cavity, 0, &
                              size(state%surface_flux%heat_cavity, 1), &
                              size(state%surface_flux%heat_cavity, 2), optional=.true.)
      end if
      if (allocated(state%surface_flux%salt_cavity)) then
         call reg%register_2d("sf_salt_cavity", state%surface_flux%salt_cavity, 0, &
                              size(state%surface_flux%salt_cavity, 1), &
                              size(state%surface_flux%salt_cavity, 2), optional=.true.)
      end if

      if (state%cavity_flux%enable .and. allocated(state%cavity_flux%melt)) then
         ! `optional`: an older checkpoint resumes with the zero seed (a 'mass' run drops one mass
         ! step, a melt-only run runs one step with no under-ice u_*).  Host arrays here; the read
         ! lands BEFORE `cavity_flux%enter_data` (copyin + update device), so they reach the device
         ! with the rest of the slot; the write pulls them with the registry's component-array
         ! `update self`.
         call reg%register_2d("cavity_melt", state%cavity_flux%melt, 0, &
                              size(state%cavity_flux%melt, 1), &
                              size(state%cavity_flux%melt, 2), optional=.true.)
         call reg%register_2d("cavity_active", state%cavity_flux%active, 0, &
                              size(state%cavity_flux%active, 1), &
                              size(state%cavity_flux%active, 2), optional=.true.)
         call reg%register_2d("cavity_s_far", state%cavity_flux%s_far, 0, &
                              size(state%cavity_flux%s_far, 1), &
                              size(state%cavity_flux%s_far, 2), optional=.true.)
         call reg%register_2d("cavity_t_b", state%cavity_flux%t_b, 0, &
                              size(state%cavity_flux%t_b, 1), &
                              size(state%cavity_flux%t_b, 2), optional=.true.)
         call reg%register_2d("cavity_ustar", state%cavity_flux%ustar, 0, &
                              size(state%cavity_flux%ustar, 1), &
                              size(state%cavity_flux%ustar, 2), optional=.true.)
         call reg%register_2d("shelf_stress", state%surface_stress%stress_shelf, 0, &
                              size(state%surface_stress%stress_shelf, 1), &
                              size(state%surface_stress%stress_shelf, 2), optional=.true.)
      end if

      ! --- Assembled net surface fluxes under the component set.  With `use_components` the
      !     assembler derives Q_heat/Q_salt at the END of each thermo step and the following steps
      !     read them, so they are carried state (an end-of-window checkpoint is read by the very
      !     next step); `sf_q_assembled` says the arrays hold an assembly (engine_setup then
      !     resumes them instead of the configure seed + ice fold, which sum the same terms in a
      !     different order and miss every non-ice component).  Optional: an older checkpoint
      !     resumes with the seed + fold.  `set_components` runs BEFORE the restart read in
      !     engine_setup, so these (and sf_heat_cavity/sf_salt_cavity above) exist when the read
      !     walks the registry. ---
      if (state%surface_flux%use_components) then
         call reg%register_2d("sf_Q_heat", state%surface_flux%Q_heat, 0, &
                              size(state%surface_flux%Q_heat, 1), &
                              size(state%surface_flux%Q_heat, 2), optional=.true.)
         call reg%register_2d("sf_Q_salt", state%surface_flux%Q_salt, 0, &
                              size(state%surface_flux%Q_salt, 1), &
                              size(state%surface_flux%Q_salt, 2), optional=.true.)
         call reg%register_scalar("sf_q_assembled", state%surface_flux%q_assembled, &
                                  optional=.true.)
         ! Interval-mean treatment (`dt_therm_ratio > 1`): a checkpoint can fall inside a thermo
         ! interval, where the running sums of the per-step atmospheric components, their step
         ! count and the interval-mean `sw_net` (formed only at the assembling step) are live
         ! state the straight run carries, so a resume needs all three.  Registered only when the
         ! treatment is on, so every ratio-1 restart file is unchanged.
         if (state%surface_flux%accum_on .and. allocated(state%surface_flux%accum)) then
            call reg%register_3d("sf_accum", state%surface_flux%accum, 0, &
                                 size(state%surface_flux%accum, 1), &
                                 size(state%surface_flux%accum, 2), optional=.true.)
            call reg%register_scalar("sf_accum_n", state%surface_flux%accum_n, optional=.true.)
            ! Not gated on `sw_from_qsw`: the read registry is built before `set_sw_penetration`
            ! latches it, and `sw_net` is allocated with the component set.
            call reg%register_2d("sf_sw_net", state%surface_flux%sw_net, 0, &
                                 size(state%surface_flux%sw_net, 1), &
                                 size(state%surface_flux%sw_net, 2), optional=.true.)
         end if
         ! Real fresh-water mass (`freshwater="mass"`): the assembled snapshot the mass step
         ! spends and the tracer salt flux the deposit reads are carried between thermo steps
         ! exactly like `Q_heat`/`Q_salt` (the deferred path spends the one assembled after
         ! step N-1 at step N), so a warm restart needs both.  Registered only under the mode,
         ! so every other restart file is unchanged.
         if (state%surface_flux%fw_mass) then
            call reg%register_2d("sf_fw_net", state%surface_flux%fw_net, 0, &
                                 size(state%surface_flux%fw_net, 1), &
                                 size(state%surface_flux%fw_net, 2), optional=.true.)
            call reg%register_2d("sf_Q_salt_tracer", state%surface_flux%Q_salt_tracer, 0, &
                                 size(state%surface_flux%Q_salt_tracer, 1), &
                                 size(state%surface_flux%Q_salt_tracer, 2), optional=.true.)
         end if
         ! Ice mass loading: the load the ocean was last told about is carried (the ice state at
         ! the last DELIVERY of the fresh water plus the drift since, so it lags the restored ice
         ! state by the undelivered thermodynamic change and cannot be rebuilt from it).  `p_surf`
         ! itself is reassembled at resume.
         if (state%surface_flux%ice_load .and. allocated(state%surface_flux%p_ice_load)) then
            call reg%register_2d("sf_p_ice_load", state%surface_flux%p_ice_load, 0, &
                                 size(state%surface_flux%p_ice_load, 1), &
                                 size(state%surface_flux%p_ice_load, 2), optional=.true.)
            call reg%register_scalar("sf_p_ice_valid", state%surface_flux%p_ice_valid, optional=.true.)
         end if
         ! CICE-port ice: the shortwave through the ice (`sw_ice`, window mean of `fswthru`) is
         ! refreshed only at the thermo hand-off yet read EVERY step through `sw_net`, so a
         ! checkpoint inside a window must carry it.  The SIS2-derived scheme's `sw_ice` is NOT
         ! registered: its resume folds the restart-carried `sw_thru_diag` into `Q_heat` only, so
         ! after a mid-window resume its `sw_net` lacks the ice shortwave until the next hand-off
         ! (a gap older than this tag; `restart_time_varying` gates the CICE-port side).
         if (state%ice%cice%is_init .and. allocated(state%surface_flux%sw_ice)) then
            call reg%register_2d("sf_sw_ice", state%surface_flux%sw_ice, 0, &
                                 size(state%surface_flux%sw_ice, 1), &
                                 size(state%surface_flux%sw_ice, 2), optional=.true.)
         end if
      end if
   end subroutine register_surface_flux

   subroutine register_ice_dynamics_column(state, reg)
      !! Sea-ice EVP prognostics and the Winton column.
      type(ocean_state_t), intent(in), target :: state
      type(restart_registry_t), intent(inout) :: reg
      integer :: it

      ! --- Sea-ice C-grid EVP prognostics. `u_ice`/`v_ice` are prognostic under dynamics; `str_d`, `str_t`, `str_s` are the
      !     H&D stress tensor. `fxoc`/`fyoc` are the drag that the bulk forcing's blend reads at the top of the next step and
      !     that `rdb_ocean_set_wind` blends with a new wind before the first resumed step. All optional: an older checkpoint
      !     re-seeds 0 (a one-window cold start). `tau_a_x/y` are NOT registered: a resumed run starts from the configured
      !     wind (or the bulk forcing's), not from the last `rdb_ocean_set_wind`.
      !
      !`tau_ocn_x/y` + `tau_ocn_valid` make the ice->ocean stress mediation restart-exact: `ice_ocean_stress_resume_apply`
      !copies them into `surface_stress%tau_x/y` after the wind re-seed. Rebuilding the blend from the post-thermo `ci` would
      !be wrong; under bulk forcing the next step's blend replaces it. `tau_ocn_valid` is a host-only scalar gated on the
      !same `allocated` check as the arrays. ---
      if (allocated(state%ice%u_ice)) then
         call reg%register_2d("ice_u_ice", state%ice%u_ice, 0, &
                              size(state%ice%u_ice, 1), &
                              size(state%ice%u_ice, 2), optional=.true.)
      end if
      if (allocated(state%ice%v_ice)) then
         call reg%register_2d("ice_v_ice", state%ice%v_ice, 0, &
                              size(state%ice%v_ice, 1), &
                              size(state%ice%v_ice, 2), optional=.true.)
      end if
      if (allocated(state%ice%str_d)) then
         call reg%register_2d("ice_str_d", state%ice%str_d, 0, &
                              size(state%ice%str_d, 1), &
                              size(state%ice%str_d, 2), optional=.true.)
      end if
      if (allocated(state%ice%str_t)) then
         call reg%register_2d("ice_str_t", state%ice%str_t, 0, &
                              size(state%ice%str_t, 1), &
                              size(state%ice%str_t, 2), optional=.true.)
      end if
      if (allocated(state%ice%str_s)) then
         call reg%register_2d("ice_str_s", state%ice%str_s, 0, &
                              size(state%ice%str_s, 1), &
                              size(state%ice%str_s, 2), optional=.true.)
      end if
      if (allocated(state%ice%fxoc)) then
         call reg%register_2d("ice_fxoc", state%ice%fxoc, 0, &
                              size(state%ice%fxoc, 1), &
                              size(state%ice%fxoc, 2), optional=.true.)
      end if
      if (allocated(state%ice%fyoc)) then
         call reg%register_2d("ice_fyoc", state%ice%fyoc, 0, &
                              size(state%ice%fyoc, 1), &
                              size(state%ice%fyoc, 2), optional=.true.)
      end if
      ! The ice->ocean tau mediation seam (see the comment block above).  The allocated(...) gate
      ! is mandatory for all THREE entries, including the scalar: tau_ocn_valid lives on the type
      ! whether or not the ice slot is live, and gating it on the array's allocation keeps an
      ! ocean-only restart file free of a stray ice_tau_ocn_valid variable.
      if (allocated(state%ice%tau_ocn_x)) then
         call reg%register_2d("ice_tau_ocn_x", state%ice%tau_ocn_x, 0, &
                              size(state%ice%tau_ocn_x, 1), &
                              size(state%ice%tau_ocn_x, 2), optional=.true.)
         call reg%register_2d("ice_tau_ocn_y", state%ice%tau_ocn_y, 0, &
                              size(state%ice%tau_ocn_y, 1), &
                              size(state%ice%tau_ocn_y, 2), optional=.true.)
         call reg%register_scalar("ice_tau_ocn_valid", state%ice%tau_ocn_valid, &
                                  optional=.true.)
      end if

      ! --- Sea-ice Winton column prognostics: part_size, m_ice, m_snow are rank-3 (register
      !     directly); enth_ice/sal_ice (rank-4, per-k bottom-up) and enth_snow (rank-4, nk=1) are
      !     registered as per-k rank-3 slices (the registry is rank-2/3 only).  All optional: an
      !     older checkpoint warns-and-seeds the init values (part_size all open water,
      !     m_ice/m_snow/enth_* = 0, sal_ice = ICE_BULK_SALINITY) rather than failing. ---
      if (allocated(state%ice%part_size) .and. .not. state%ice%cice%is_init) then
         call reg%register_3d("ice_part_size", state%ice%part_size, 0, &
                              size(state%ice%part_size, 1), &
                              size(state%ice%part_size, 2), optional=.true.)
      end if
      if (allocated(state%ice%m_ice) .and. .not. state%ice%cice%is_init) then
         call reg%register_3d("ice_m_ice", state%ice%m_ice, 0, &
                              size(state%ice%m_ice, 1), &
                              size(state%ice%m_ice, 2), optional=.true.)
      end if
      if (allocated(state%ice%m_snow) .and. .not. state%ice%cice%is_init) then
         call reg%register_3d("ice_m_snow", state%ice%m_snow, 0, &
                              size(state%ice%m_snow, 1), &
                              size(state%ice%m_snow, 2), optional=.true.)
      end if
      if (allocated(state%ice%enth_ice) .and. .not. state%ice%cice%is_init) then
         do it = 1, size(state%ice%enth_ice, 4)
            call reg%register_3d("ice_enth_ice_k"//to_string(it), &
                                 state%ice%enth_ice(:, :, :, it), 0, &
                                 size(state%ice%enth_ice, 1), &
                                 size(state%ice%enth_ice, 2), optional=.true.)
         end do
      end if
      if (allocated(state%ice%sal_ice) .and. .not. state%ice%cice%is_init) then
         do it = 1, size(state%ice%sal_ice, 4)
            call reg%register_3d("ice_sal_ice_k"//to_string(it), &
                                 state%ice%sal_ice(:, :, :, it), 0, &
                                 size(state%ice%sal_ice, 1), &
                                 size(state%ice%sal_ice, 2), optional=.true.)
         end do
      end if
      if (allocated(state%ice%enth_snow) .and. .not. state%ice%cice%is_init) then
         do it = 1, size(state%ice%enth_snow, 4)
            call reg%register_3d("ice_enth_snow_k"//to_string(it), &
                                 state%ice%enth_snow(:, :, :, it), 0, &
                                 size(state%ice%enth_snow, 1), &
                                 size(state%ice%enth_snow, 2), optional=.true.)
         end do
      end if
   end subroutine register_ice_dynamics_column

   subroutine register_wombatlite(state, reg)
      !! WOMBAT-lite window means and sediment pools.
      type(ocean_state_t), intent(in), target :: state
      type(restart_registry_t), intent(inout) :: reg

      ! --- WOMBAT-lite gas exchange (with `gas_exchange`): the running means of the open thermo window and their
      !     counters, so a checkpoint inside an interval resumes the same interval mean. Optional (a file written
      !     without the exchange starts an empty window). ---
      if (allocated(state%wombatlite%gx_acc_wo)) then
         call reg%register_2d("wl_gx_acc_wo", state%wombatlite%gx_acc_wo, 0, &
                              size(state%wombatlite%gx_acc_wo, 1), size(state%wombatlite%gx_acc_wo, 2), optional=.true.)
         call reg%register_2d("wl_gx_acc_wop", state%wombatlite%gx_acc_wop, 0, &
                              size(state%wombatlite%gx_acc_wop, 1), size(state%wombatlite%gx_acc_wop, 2), optional=.true.)
         call reg%register_scalar("wl_gx_n", state%wombatlite%gx_n_acc, optional=.true.)
         call reg%register_scalar("wl_gx_t", state%wombatlite%gx_t_acc, optional=.true.)
      end if

      ! --- WOMBAT-lite runoff loads (with `runoff_loads`): the running mean of the liquid runoff over the open thermo
      !     window and its counters, so a checkpoint inside an interval resumes the same interval mean. Optional (a file
      !     written without the loads starts an empty window). The exported restoring flux is rewritten by every
      !     restoring apply before the source reads it, so it is not state. ---
      if (state%wombatlite%runoff_loads .and. allocated(state%wombatlite%ld_acc_lr)) then
         call reg%register_2d("wl_ld_acc_lr", state%wombatlite%ld_acc_lr, 0, &
                              size(state%wombatlite%ld_acc_lr, 1), size(state%wombatlite%ld_acc_lr, 2), optional=.true.)
         call reg%register_scalar("wl_ld_n", state%wombatlite%ld_n_acc, optional=.true.)
         call reg%register_scalar("wl_ld_t", state%wombatlite%ld_t_acc, optional=.true.)
      end if

      ! --- WOMBAT-lite dust iron (with `dust_file`): the running mean of the dust flux over the open thermo window
      !     and its counters, so a checkpoint inside an interval resumes the same interval mean. Optional (a file
      !     written without dust starts an empty window). The blended field and `ld_fe` are rewritten before they
      !     are read, so they are not state. ---
      if (state%wombatlite%dust .and. allocated(state%wombatlite%dust_acc)) then
         call reg%register_2d("wl_dust_acc", state%wombatlite%dust_acc, 0, &
                              size(state%wombatlite%dust_acc, 1), size(state%wombatlite%dust_acc, 2), optional=.true.)
         call reg%register_scalar("wl_dust_n", state%wombatlite%dust_n_acc, optional=.true.)
         call reg%register_scalar("wl_dust_t", state%wombatlite%dust_t_acc, optional=.true.)
      end if

      ! --- WOMBAT-lite sediment pools (with `sinking`): carried state, the sink of the particle flux.
      !     The burial and iron-floor ledgers are diagnostic continuity only, so they are optional. ---
      if (allocated(state%wombatlite%det_sediment)) then
         call reg%register_2d("wl_det_sediment", state%wombatlite%det_sediment, 0, &
                              size(state%wombatlite%det_sediment, 1), size(state%wombatlite%det_sediment, 2))
         call reg%register_2d("wl_detfe_sediment", state%wombatlite%detfe_sediment, 0, &
                              size(state%wombatlite%detfe_sediment, 1), size(state%wombatlite%detfe_sediment, 2))
         call reg%register_2d("wl_caco3_sediment", state%wombatlite%caco3_sediment, 0, &
                              size(state%wombatlite%caco3_sediment, 1), size(state%wombatlite%caco3_sediment, 2))
         call reg%register_2d("wl_bury_c", state%wombatlite%bury_c, 0, &
                              size(state%wombatlite%bury_c, 1), size(state%wombatlite%bury_c, 2), optional=.true.)
         call reg%register_2d("wl_bury_fe", state%wombatlite%bury_fe, 0, &
                              size(state%wombatlite%bury_fe, 1), size(state%wombatlite%bury_fe, 2), optional=.true.)
         call reg%register_2d("wl_bury_caco3", state%wombatlite%bury_caco3, 0, &
                              size(state%wombatlite%bury_caco3, 1), size(state%wombatlite%bury_caco3, 2), &
                              optional=.true.)
         call reg%register_2d("wl_fe_sed_floor", state%wombatlite%fe_sed_floor, 0, &
                              size(state%wombatlite%fe_sed_floor, 1), size(state%wombatlite%fe_sed_floor, 2), &
                              optional=.true.)
      end if
   end subroutine register_wombatlite

   subroutine register_ice_cgrid(state, reg, cice_wind_req, sis2_wind)
      !! C-grid EVP dynamics under the SIS2-derived ice state.
      type(ocean_state_t), intent(in), target :: state
      type(restart_registry_t), intent(inout) :: reg
      logical, intent(in) :: cice_wind_req, sis2_wind

      ! --- C-grid EVP dynamics under the SIS2-derived state (`dyn_scheme = "cice_c"`, D9.2): the T
      !     and corner stresses (whole arrays, ghost rings included, so no exchange is needed after
      !     the read), the 0/1 mirrors of the two face ice masks (they decide the start velocity of
      !     a newly covered face) and the ice-ocean stress per ice area at T (read one step late by
      !     the basal heat).  The ice velocity itself is `ice_u_ice`/`ice_v_ice` above.  Optional:
      !     a checkpoint from a run without the C-grid core resumes with the zero state (so does one
      !     without the implicit-drag fields: one explicit step).  Never registered under the
      !     default "sis2_c". ---
      if (state%ice%dync%is_init) then
         call reg%register_scalar("ice_dyn_scheme_id", state%ice%dync%scheme_id, optional=.true.)
         call reg%register_2d("ice_dync_stresspT", state%ice%dync%w%stresspT, 0, &
                              size(state%ice%dync%w%stresspT, 1), &
                              size(state%ice%dync%w%stresspT, 2), optional=.true.)
         call reg%register_2d("ice_dync_stressmT", state%ice%dync%w%stressmT, 0, &
                              size(state%ice%dync%w%stressmT, 1), &
                              size(state%ice%dync%w%stressmT, 2), optional=.true.)
         call reg%register_2d("ice_dync_stress12U", state%ice%dync%w%stress12U, 0, &
                              size(state%ice%dync%w%stress12U, 1), &
                              size(state%ice%dync%w%stress12U, 2), optional=.true.)
         call reg%register_2d("ice_dync_emask", state%ice%dync%emask_r, 0, &
                              size(state%ice%dync%emask_r, 1), &
                              size(state%ice%dync%emask_r, 2), optional=.true.)
         call reg%register_2d("ice_dync_nmask", state%ice%dync%nmask_r, 0, &
                              size(state%ice%dync%nmask_r, 1), &
                              size(state%ice%dync%nmask_r, 2), optional=.true.)
         ! The implicit ice-ocean drag (allocated iff `implicit_ocean_drag`): lambda and the ocean
         ! velocity the ice saw, read by the NEXT step's vertical friction.  Whole arrays (ghost faces
         ! included).  Optional: a file without them resumes with lambda = 0, i.e. one explicit step.
         if (allocated(state%ice%dync%lam_u)) then
            call reg%register_2d("ice_dync_lam_u", state%ice%dync%lam_u, 0, &
                                 size(state%ice%dync%lam_u, 1), size(state%ice%dync%lam_u, 2), optional=.true.)
            call reg%register_2d("ice_dync_uref_u", state%ice%dync%uref_u, 0, &
                                 size(state%ice%dync%uref_u, 1), size(state%ice%dync%uref_u, 2), optional=.true.)
            call reg%register_2d("ice_dync_lam_v", state%ice%dync%lam_v, 0, &
                                 size(state%ice%dync%lam_v, 1), size(state%ice%dync%lam_v, 2), optional=.true.)
            call reg%register_2d("ice_dync_uref_v", state%ice%dync%uref_v, 0, &
                                 size(state%ice%dync%uref_v, 1), size(state%ice%dync%uref_v, 2), optional=.true.)
         end if
         ! Under `scheme = "cice"` the centre stress is owned by the step work slot
         ! (`ice_strocnTx/y`); the dynamics slot's copy is a per-step scratch.
         if (.not. state%ice%cice%is_init) then
            call reg%register_2d("ice_dync_strocnT_x", state%ice%dync%strocnT_x, 0, &
                                 size(state%ice%dync%strocnT_x, 1), &
                                 size(state%ice%dync%strocnT_x, 2), optional=.true.)
            call reg%register_2d("ice_dync_strocnT_y", state%ice%dync%strocnT_y, 0, &
                                 size(state%ice%dync%strocnT_y, 1), &
                                 size(state%ice%dync%strocnT_y, 2), optional=.true.)
            ! Under bulk forcing the ocean blend reads the face stress at the top of the next step, as
            ! below.  Optional: an older checkpoint resumes with one step of wind and no ice drag.
            if (sis2_wind) then
               call reg%register_2d("ice_dync_strocnxE", state%ice%dync%w%strocnxE, 0, &
                                    size(state%ice%dync%w%strocnxE, 1), &
                                    size(state%ice%dync%w%strocnxE, 2), optional=.true.)
               call reg%register_2d("ice_dync_strocnyN", state%ice%dync%w%strocnyN, 0, &
                                    size(state%ice%dync%w%strocnyN, 1), &
                                    size(state%ice%dync%w%strocnyN, 2), optional=.true.)
            end if
         else
            ! The ice-ocean stress the ocean blend (`tau = (1 - a) tau_wind - strocn`) reads at the TOP of
            ! the next outer step.  The face concentration is rebuilt from the restart-carried aggregate
            ! there, so only the stress is state.  REQUIRED under the prescribed atmosphere (a missing
            ! tag would hand the ocean the bare wind under ice); optional otherwise.
            call reg%register_2d("ice_dync_strocnxE", state%ice%dync%w%strocnxE, 0, &
                                 size(state%ice%dync%w%strocnxE, 1), size(state%ice%dync%w%strocnxE, 2), &
                                 optional=.not. cice_wind_req)
            call reg%register_2d("ice_dync_strocnyN", state%ice%dync%w%strocnyN, 0, &
                                 size(state%ice%dync%w%strocnyN, 1), size(state%ice%dync%w%strocnyN, 2), &
                                 optional=.not. cice_wind_req)
         end if
      end if
   end subroutine register_ice_cgrid

   subroutine register_full_3d(reg, tag, arr)
      !! Register a rank-3 field as a FULL local array (interior + ghosts), ng=0 over the total
      !! extent.  See the ghost-cell policy note in `ocean_state_build_restart_registry`.
      type(restart_registry_t), intent(inout) :: reg
      character(len=*), intent(in) :: tag
      real(wp), target, intent(in) :: arr(:, :, :)
      call reg%register_3d(tag, arr, 0, size(arr, 1), size(arr, 2))
   end subroutine register_full_3d

   subroutine register_full_3d_opt(reg, tag, arr)
      !! `register_full_3d`, but OPTIONAL on read: an older checkpoint still resumes.
      type(restart_registry_t), intent(inout) :: reg
      character(len=*), intent(in) :: tag
      real(wp), target, intent(in) :: arr(:, :, :)
      call reg%register_3d(tag, arr, 0, size(arr, 1), size(arr, 2), optional=.true.)
   end subroutine register_full_3d_opt

#ifndef RDB_NO_NETCDF
   module subroutine ocean_state_fill_restart_metadata(state, grid, meta)
      !! Build the grid/vcoord/tracer fingerprint validated on resume.
      type(ocean_state_t), intent(in) :: state
      type(hgrid_t), intent(in) :: grid
      type(ocean_restart_metadata_t), intent(out) :: meta
      meta%nz_ml = state%multilayer%nz_ml
      meta%nghost = grid%nghost
      meta%vcoord_type = state%vcoord%coord_type
      meta%vcoord_name = vcoord_type_name(state%vcoord%coord_type)
      meta%idx_salinity = state%multilayer%idx_salinity
      meta%idx_temperature = state%multilayer%idx_temperature
      if (allocated(state%multilayer%tracers)) then
         ! The crystal tracer carries its own optional tag (see the registry) and is not counted.
         meta%n_tracers = size(state%multilayer%tracers) - merge(1, 0, state%ice_frazil%idx > 0)
      else
         meta%n_tracers = 0
      end if
   end subroutine ocean_state_fill_restart_metadata
#endif

   pure function vcoord_type_name(code) result(name)
      !! Human-readable tag for a VCOORD_* enum (mismatch messages only; the integer enum is what
      !! is validated).
      use rdb_constants, only: VCOORD_SIGMA, VCOORD_ZSIGMA, VCOORD_ZSTAR, &
                               VCOORD_ZSTAR_SIGMA, VCOORD_ZSTAR_FULL, &
                               VCOORD_EULERIAN_Z, VCOORD_LAGRANGIAN
      integer, intent(in) :: code
      character(len=32) :: name
      select case (code)
      case (VCOORD_SIGMA)
         name = "sigma"
      case (VCOORD_ZSIGMA)
         name = "zsigma"
      case (VCOORD_ZSTAR)
         name = "zstar"
      case (VCOORD_ZSTAR_SIGMA)
         name = "zstar_sigma"
      case (VCOORD_ZSTAR_FULL)
         name = "zstar_full"
      case (VCOORD_EULERIAN_Z)
         name = "eulerian_z"
      case (VCOORD_LAGRANGIAN)
         name = "lagrangian"
      case default
         name = "code_"//to_string(code)
      end select
   end function vcoord_type_name

   module subroutine ocean_state_restart_read(state, grid, decomp, filename, t, step, ierr)
      !! Read a per-rank ocean restart into the (host) prognostic arrays.  MUST run BEFORE
      !! `ocean_state_enter_data` (the subsequent H->D copy carries the restored values to the
      !! device).  Restores `dyn%outer_step_count` (dt_therm alignment).
      !!
      !! Error policy: when the caller PASSES `ierr`, a decomp/schema/grid mismatch returns it
      !! non-zero (the test path).  When the caller OMITS `ierr` (the production driver path), a
      !! mismatch is FATAL (`error stop` naming the kind + the file), so a mismatched resume dies
      !! loudly instead of silently cold-starting and then clobbering the good checkpoint at the
      !! next cadence.
      type(ocean_state_t), intent(inout), target :: state
      type(hgrid_t), intent(in) :: grid
      type(decomp_t), intent(in) :: decomp
      character(len=*), intent(in) :: filename
      real(wp), intent(out) :: t
      integer, intent(out) :: step
      integer, intent(out), optional :: ierr
#ifndef RDB_NO_NETCDF
      type(restart_registry_t) :: reg
      type(ocean_restart_metadata_t) :: meta
      integer :: osc, local_ierr, file_id, cfg_id

      call ocean_state_build_restart_registry(state, grid, reg)
      ! The dynamics-scheme id is registered (and so written) only under
      ! dyn_scheme = "cice_c"; the READ side probes it under "sis2_c" too, so a
      ! file written by the other core is refused rather than resumed half-mixed.
      if (.not. state%ice%dync%is_init) then
         ! (the slot's own scalar is the target: a local would be a dangling pointer)
         state%ice%dync%scheme_id = 0.0_wp
         call reg%register_scalar("ice_dyn_scheme_id", state%ice%dync%scheme_id, optional=.true.)
      end if
      call ocean_state_fill_restart_metadata(state, grid, meta)
      call ocean_restart_read_local(filename, reg, decomp, meta, t, step, osc, &
                                    ierr=local_ierr)
      if (local_ierr == 0 .and. state%ice%cice%is_init) then
         call resume_cice_ice(state, grid, decomp, filename, reg, meta, local_ierr)
         if (local_ierr /= 0) then
            if (present(ierr)) then
               ierr = OCEAN_STATUS_ERR_RESTART_GRID
               return
            end if
            call fail("ice restart: the sea-ice state of "//trim(filename)//" cannot be resumed under "// &
                      "scheme = 'cice' (see the log above); refusing.", code=OCEAN_STATUS_ERR_RESTART_GRID)
         end if
      end if
      if (local_ierr == 0 .and. state%ice%enable .and. state%ice%dynamics .and. .not. state%ice%cice%is_init) then
         if (reg%entry_found("ice_dyn_scheme_id")) then
            file_id = merge(1, 0, state%ice%dync%scheme_id > 0.5_wp)
         else
            file_id = 0
         end if
         cfg_id = merge(1, 0, state%ice%dync%is_init)
         if (file_id /= cfg_id) then
            call fail("Ocean restart "//trim(filename)//" was written with [ocean.ice_dyn] "// &
                      "dyn_scheme = '"//merge("cice_c", "sis2_c", file_id == 1)// &
                      "' (a file without the scheme id is the existing 'sis2_c'), but this run is "// &
                      "configured with dyn_scheme = '"//merge("cice_c", "sis2_c", cfg_id == 1)// &
                      "': the ice stresses and velocities of the two cores are not interchangeable; "// &
                      "refusing to resume.", ierr, restart_mismatch_status_code(3))
            return
         end if
      end if
      if (present(ierr)) then
         ! Translate the INTERNAL 1-4 restart_mismatch_kind convention (private to
         ! `ocean_restart_check_decomp`/`ocean_restart_read_local`) into a named
         ! `OCEAN_STATUS_ERR_RESTART_*` code before it reaches the caller: the raw integers collide
         ! with `OCEAN_STATUS_ERR_CONFIG_PARSE`/`_CONFIG_VALIDATE`/`_SETUP`.
         if (local_ierr /= 0) then
            ierr = restart_mismatch_status_code(local_ierr)
         else
            ierr = OCEAN_STATUS_OK
         end if
      else if (local_ierr /= 0) then
         call fail("Ocean restart resume aborted: "// &
                   restart_mismatch_kind(local_ierr)//" mismatch reading "// &
                   trim(filename)//".  A mismatched resume would cold-start "// &
                   "and then overwrite the good checkpoint; refusing.", &
                   code=restart_mismatch_status_code(local_ierr))
      end if
      if (local_ierr == 0) then
         call convert_legacy_tracer_content(state, reg)
         if (state%ice_frazil%idx <= 0 .and. file_holds_frazil(filename)) then
            call logger%warning("Restart file "//trim(filename)//" holds suspended frazil (ice_frazil_conc) but "// &
                                "[ocean.ice_frazil] is off: the crystals and their latent heat are dropped")
         end if
         state%dyn%outer_step_count = osc
         ! Record whether THIS read found vmix_kv (vs. an older checkpoint without it, or this
         ! call never running on a mismatch); `configure_ocean_lateral`'s config-copy reads it to
         ! decide whether to skip reseeding `kv` (see `ocean_vmix_t%kv_from_restart`).
         state%vmix%kv_from_restart = reg%entry_found("vmix_kv")
         ! The SIS2-derived ice was not in the file (a CICE-port checkpoint) and starts empty, but its C-grid
         ! drag was: the bulk blend applies it with no ice weight, so drop it, with its implicit part.
         if (state%bulk_forcing%sis2_wind .and. state%ice%dync%is_init .and. &
             .not. reg%entry_found("ice_part_size")) then
            state%ice%dync%w%strocnxE = 0.0_wp
            state%ice%dync%w%strocnyN = 0.0_wp
            if (allocated(state%ice%dync%lam_u)) then
               state%ice%dync%lam_u = 0.0_wp
               state%ice%dync%lam_v = 0.0_wp
            end if
         end if
         ! Interval-mean treatment: a checkpoint without `sf_sw_net` leaves `sw_net` zero against
         ! the restored `Q_heat`; the first resumed step forms it once (see `sw_net_stale`).
         if (state%surface_flux%accum_on) state%surface_flux%sw_net_stale = .not. reg%entry_found("sf_sw_net")
      end if
#else
      t = 0.0_wp
      step = 0
      call fail("ocean restart requires RDB_ENABLE_NETCDF=ON", ierr, OCEAN_STATUS_ERR_IO)
      return
#endif
   end subroutine ocean_state_restart_read

#ifndef RDB_NO_NETCDF
   function file_holds_frazil(filename) result(holds)
      !! Whether a restart file carries the suspended-frazil crystals (false when it cannot be opened).
      character(len=*), intent(in) :: filename
      logical :: holds
      integer :: ncid, varid

      holds = .false.
      if (nf90_open(trim(filename), nf90_nowrite, ncid) /= nf90_noerr) return
      holds = nf90_inq_varid(ncid, "ice_frazil_conc", varid) == nf90_noerr
      varid = nf90_close(ncid)
   end function file_holds_frazil

   subroutine resume_cice_ice(state, grid, decomp, filename, reg, meta, ierr)
      !! Start path of the CICE-port ice state after the run registry was read: v2 tags (read
      !! already), a SIS2 checkpoint (read into a short-lived legacy registry, converted ONCE,
      !! logged), or no ice state (cold, empty).  A v2 file must also carry the flux averager's
      !! window counters (a checkpoint that lost part of a window is refused, never resumed
      !! with an empty window).  Host, before `enter_data`.  `ierr /= 0`: refused.
      type(ocean_state_t), intent(inout), target :: state
      type(hgrid_t), intent(in) :: grid
      type(decomp_t), intent(in) :: decomp
      character(len=*), intent(in) :: filename
      type(restart_registry_t), intent(in) :: reg
      type(ocean_restart_metadata_t), intent(in) :: meta
      integer, intent(out) :: ierr
      type(ice_legacy_t), target :: legacy
      type(restart_registry_t) :: reg_legacy
      type(ice_convert_report_t) :: rep
      real(wp) :: t2, tf
      integer :: step2, osc2, e2, status

      ierr = 0
#ifndef RDB_NO_NETCDF
      ! Probe the file's SIS2 category dimension BEFORE the legacy read: a file written with another
      ! category count would abort the reader on a shape mismatch instead of being refused.
      block
         integer, parameter :: MAXDIM = 8
         integer :: ncid, varid, ndims, len3, st
         integer :: dimids(MAXDIM)
         st = nf90_open(trim(filename), nf90_nowrite, ncid)
         if (st == nf90_noerr) then
            if (nf90_inq_varid(ncid, "ice_part_size", varid) == nf90_noerr) then
               st = nf90_inquire_variable(ncid, varid, ndims=ndims, dimids=dimids)
               if (st == nf90_noerr .and. ndims == 3) then
                  st = nf90_inquire_dimension(ncid, dimids(3), len=len3)
                  if (st == nf90_noerr .and. len3 /= state%ice%ncat + 1) then
                     call logger%error("ice restart: the SIS2 checkpoint has "//to_string(len3 - 1)// &
                                       " ice categories, this run's [ocean.ice] ncat is "// &
                                       to_string(state%ice%ncat)//"; refusing to convert")
                     ierr = 14
                  end if
               end if
            end if
            st = nf90_close(ncid)
         end if
      end block
      if (ierr /= 0) return
#endif
      call legacy%init(grid%nx_total, grid%ny_total, state%ice%ncat, state%ice%nk_ice, grid%nghost)
      call legacy%register_restart(reg_legacy)
      call ocean_restart_read_local(filename, reg_legacy, decomp, meta, t2, step2, osc2, ierr=e2)
      if (e2 /= 0) then
         call logger%error("ice restart: the SIS2 tags of "//trim(filename)//" could not be read into the "// &
                           "legacy registry (a different category count or extents than this run's input?)")
         ierr = 11
         call legacy%destroy()
         return
      end if
      tf = -state%ice%cice%p%c%depressT*state%eos%S_ref
      call ice_cice_restart_resume(state%ice%cice, legacy, reg, reg_legacy, tf, status, rep)
      call legacy%destroy()
      if (status == ICE_RESUME_FAILED) then
         ierr = 12
         return
      end if
      if (status == ICE_RESUME_COLD) then
         state%icec%resume_cold = .true.
         call logger%info("ice restart: the checkpoint holds no ice state (ocean-only file): the CICE-port "// &
                          "ice cold-starts from [ocean.ice_ic]")
      end if
      if (status == ICE_RESUME_V2 .and. state%icec%is_init) then
         if (.not. (reg%entry_found("ice_avg_n") .and. reg%entry_found("ice_avg_t") .and. &
                    reg%entry_found("ice_avg_fresh") .and. reg%entry_found("ice_avg_fhocn"))) then
            call logger%error("ice restart: a CICE-port checkpoint without the flux averager's window "// &
                              "state (ice_avg_*); refusing to resume with an empty window")
            ierr = 13
         end if
      end if
   end subroutine resume_cice_ice
#endif

   subroutine convert_legacy_tracer_content(state, reg)
      !! One-time conversion of a pre-concentration restart: every tracer entry satisfied from the
      !! legacy `tracer_hTr_<n>` variable holds CONTENT `h*c` and becomes `c = (h*c)/h` on live
      !! layers (`h > H_VANISHED`).  A filler (`h <= H_VANISHED`) takes its donor's concentration:
      !! the nearest live layer above it, else the topmost live layer; a column with no live
      !! layer holds `c = 0`.
      type(ocean_state_t), intent(inout) :: state
      type(restart_registry_t), intent(in) :: reg
      integer :: e, it, i, j, k, kk, nx, ny, nz
      character(len=64) :: tag
      real(wp) :: hk, c_don

      if (.not. allocated(state%multilayer%tracers)) return
      nx = size(state%multilayer%h_layer, 1)
      ny = size(state%multilayer%h_layer, 2)
      nz = size(state%multilayer%h_layer, 3)
      do it = 1, size(state%multilayer%tracers)
         write (tag, "(A,I0)") "tracer_c_", it
         do e = 1, reg%n
            if (trim(reg%entries(e)%tag) /= trim(tag)) cycle
            if (.not. reg%entries(e)%legacy_content) cycle
            do j = 1, ny
               do i = 1, nx
                  ! Live layers first (in place), then fillers from live c.
                  do k = 1, nz
                     hk = state%multilayer%h_layer(i, j, k)
                     if (hk > H_VANISHED) then  ! geometry (live-layer test), not a tracer update
                        state%multilayer%tracers(it)%c(i, j, k) = &
                           state%multilayer%tracers(it)%c(i, j, k)/hk
                     end if
                  end do
                  c_don = 0.0_wp
                  do k = nz, 1, -1  ! topmost live layer (fallback donor)
                     if (state%multilayer%h_layer(i, j, k) > H_VANISHED) then  ! geometry (live-layer test), not a tracer update
                        c_don = state%multilayer%tracers(it)%c(i, j, k)
                        exit
                     end if
                  end do
                  do k = 1, nz
                     if (state%multilayer%h_layer(i, j, k) > H_VANISHED) cycle  ! geometry (live-layer test), not a tracer update
                     state%multilayer%tracers(it)%c(i, j, k) = c_don
                     do kk = k + 1, nz  ! nearest live layer above
                        if (state%multilayer%h_layer(i, j, kk) > H_VANISHED) then  ! geometry (live-layer test), not a tracer update
                           state%multilayer%tracers(it)%c(i, j, k) = &
                              state%multilayer%tracers(it)%c(i, j, kk)
                           exit
                        end if
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine convert_legacy_tracer_content

   pure function restart_mismatch_kind(code) result(kind)
      !! Map the check-decomp ierr code (INTERNAL 1-4 convention, see
      !! `ocean_restart_check_decomp`) to a human-readable kind for the legacy `error stop` message.
      integer, intent(in) :: code
      character(len=:), allocatable :: kind
      select case (code)
      case (1)
         kind = "schema-version"
      case (2)
         kind = "decomposition"
      case (3)
         kind = "grid/vcoord/tracer"
      case (4)
         kind = "file"
      case default
         kind = "unknown"
      end select
   end function restart_mismatch_kind

   pure function restart_mismatch_status_code(code) result(status_code)
      !! Map the check-decomp ierr code (INTERNAL 1-4 convention) onto the PUBLIC, collision-free
      !! `OCEAN_STATUS_ERR_RESTART_*` codes returned through `ocean_state_restart_read`'s `ierr`.
      !! review F4).
      integer, intent(in) :: code
      integer :: status_code
      select case (code)
      case (1)
         status_code = OCEAN_STATUS_ERR_RESTART_SCHEMA
      case (2)
         status_code = OCEAN_STATUS_ERR_RESTART_DECOMP
      case (3)
         status_code = OCEAN_STATUS_ERR_RESTART_GRID
      case (4)
         status_code = OCEAN_STATUS_ERR_IO
      case default
         status_code = OCEAN_STATUS_ERR_RESTART_GRID
      end select
   end function restart_mismatch_status_code

end submodule rdb_ocean_state_restart
