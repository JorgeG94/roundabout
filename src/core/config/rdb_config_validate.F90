submodule(rdb_config) rdb_config_validate
   !! validate_config and its helper predicates.
   use rdb_decomp_split, only: decomp_split_min_width, decomp_x_widths_check, &
                               XW_OK, XW_ERR_COUNT, XW_ERR_NONINT, XW_ERR_PREFIX, XW_ERR_SUM
   use rdb_error_ring, only: error_ring_push
   use rdb_ocean_passive_tracers, only: parse_passive_tracers, passive_tracer_t
   use rdb_safe_math, only: safe_exp
   use rdb_wombatlite_diags, only: N_WL_DIAG, WL_DIAG_NAME, WL_DIAG_NEEDS, WL_NEEDS_SINKING, WL_NEEDS_GAS, &
                                   wl_diag_scan, wl_diag_needs_name, N_WL_TRACER_NAME, WL_TRACER_NAME, wl_name_scan
   implicit none

   real(wp), parameter :: VORTEX_F_MIN = 1.0e-6_wp
      !! Smallest |f| (1/s) the balanced-vortex IC accepts anywhere on the grid
      !! (ghosts included): `u = -phi_y/f` is singular at f = 0, and below this
      !! (within ~0.4 deg of the equator) geostrophy is not meaningful.
   real(wp), parameter :: VORTEX_MIN_CELLS_PER_RADIUS = 3.0_wp
      !! The vortex radius must span at least this many cells (R >= 3 dx) so the
      !! centred-difference velocity error stays second-order small.

contains

   module subroutine validate_config(cfg, ierr)
      !! Validate configuration parameters after reading
      !!
      !! Logs errors for invalid values that would crash the solver,
      !! and warnings for suspicious but non-fatal settings.
      !!
      !! `ierr`, when present, returns `OCEAN_STATUS_ERR_CONFIG_VALIDATE`
      !! instead of `error stop`-ing on the first accumulated failure
      !! (every individual check logs its reason and pushes it to the
      !! error ring, `report_error`); absent behaves as today.
      type(config_t), intent(in) :: cfg
      integer, intent(out), optional :: ierr
         !! Non-zero on any cross-knob semantic validation failure when
         !! present; absent behaves as today (`error stop`).

      logical :: has_error

      has_error = .false.

      call validate_run_grid_time(cfg, has_error)
      call validate_tracer_scheme(cfg, has_error)
      call validate_surface_selectors(cfg, has_error)
      call validate_eos(cfg, has_error)
      call validate_diag(cfg, has_error)
      call validate_topo_ic(cfg, has_error)
      call validate_vcoord(cfg, has_error)
      call validate_lateral_tracer(cfg, has_error)
      call validate_lateral_viscosity(cfg, has_error)
      call validate_meke_viscosity(cfg, has_error)
      call validate_coriolis(cfg, has_error)
      call validate_drag_pgf_mixing(cfg, has_error)
      call validate_ocean_edges(cfg, has_error)
      call validate_barotropic(cfg, has_error)
      call validate_vmix_tide(cfg, has_error)
      call validate_surface_pressure(cfg, has_error)
      call validate_pgf_zinit(cfg, has_error)
      call validate_cavity_trim(cfg, has_error)
      call validate_cavity_geometry(cfg, has_error)
      call validate_cavity_forcing_pgf(cfg, has_error)
      call validate_cavity_vcoord(cfg, has_error)
      call validate_cavity_exclusions(cfg, has_error)
      call validate_cavity_melt(cfg, has_error)
      call validate_top_drag_wetdry(cfg, has_error)
      call validate_restore_pseudo_salt(cfg, has_error)
      call validate_sea_ice(cfg, has_error)
      call validate_sea_ice_dynamics(cfg, has_error)
      call validate_sponge_map(cfg, has_error)
      call validate_bt_step_wave_drag(cfg, has_error)
      call validate_sea_ice_state(cfg, has_error)
      call validate_bt_halo_misc(cfg, has_error)
      call validate_surface_forcing(cfg, has_error)

      if (has_error) then
         ! The reasons are already in the error ring, so the rollup is logged but not pushed:
         ! it would only push the oldest of them out.
         call logger%error("Configuration validation failed — see errors above")
         if (.not. present(ierr)) error stop "Configuration validation failed — see errors above"
         ierr = OCEAN_STATUS_ERR_CONFIG_VALIDATE
         return
      end if
      if (present(ierr)) ierr = OCEAN_STATUS_OK

   end subroutine validate_config

   subroutine report_error(msg)
      !! Log one reason the configuration is refused, and keep it in the error ring for the C ABI.
      character(len=*), intent(in) :: msg

      call error_ring_push(msg)
      call logger%error(msg)
   end subroutine report_error

   subroutine validate_run_grid_time(cfg, has_error)
      !! Tile widths, run regime, grid extents and time parameters.
      use rdb_calendar, only: date_t, parse_date, calendar_name_is_implemented
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.
      integer :: xw_code
      type(date_t) :: start_date_parsed
      logical :: start_date_ok

      ! [mpi] x_widths: explicit tile-column widths (one per x process, summing to nx)
      xw_code = decomp_x_widths_check(cfg%nx, cfg%px, cfg%x_widths)
      select case (xw_code)
      case (XW_ERR_PREFIX)
         call report_error("[mpi] x_widths: the positive entries must be one contiguous run from "// &
                           "the first (no gaps or non-positive values among them); unset entries are -1.")
         has_error = .true.
      case (XW_ERR_COUNT)
         call report_error("[mpi] x_widths: needs exactly px = "//to_string(cfg%px)// &
                           " entries (set px explicitly; x_widths is not auto-factored).")
         has_error = .true.
      case (XW_ERR_NONINT)
         call report_error("[mpi] x_widths: every width must be a whole number of cells >= 1.")
         has_error = .true.
      case (XW_ERR_SUM)
         call report_error("[mpi] x_widths: widths must sum to nx = "//to_string(cfg%nx)//".")
         has_error = .true.
      case default
         ! XW_OK: unset or well formed
      end select

      if (xw_code == XW_OK .and. any(cfg%x_widths > 0.0_wp) .and. cfg%px > 1) then
         if (decomp_split_min_width(cfg%nx, cfg%px, cfg%x_widths) < cfg%nghost + 1) then
            call report_error("[mpi] x_widths: the narrowest tile column is "// &
                              to_string(decomp_split_min_width(cfg%nx, cfg%px, cfg%x_widths))// &
                              " cells, narrower than nghost + 1 = "//to_string(cfg%nghost + 1)//".")
            has_error = .true.
         end if
      end if

      ! Simulation regime
      if (trim(cfg%sim_type) /= "ocean") then
         call report_error("Invalid sim_type = '"//trim(cfg%sim_type)// &
                           "': must be 'ocean' (the coastal regime was split out into "// &
                           "its own repository)")
         has_error = .true.
      end if

      ! Grid parameters
      if (cfg%nx < 1) then
         call report_error("Invalid nx = "//to_string(cfg%nx)//": must be >= 1")
         has_error = .true.
      end if
      if (cfg%ny < 1) then
         call report_error("Invalid ny = "//to_string(cfg%ny)//": must be >= 1")
         has_error = .true.
      end if
      if (cfg%nghost < 1) then
         call report_error("Invalid nghost = "//to_string(cfg%nghost)//": must be >= 1")
         has_error = .true.
      end if
      if (cfg%dx <= 0.0_wp) then
         call report_error("Invalid dx = "//to_string(cfg%dx)//": must be > 0")
         has_error = .true.
      end if
      if (cfg%dy <= 0.0_wp) then
         call report_error("Invalid dy = "//to_string(cfg%dy)//": must be > 0")
         has_error = .true.
      end if

      ! Time parameters
      if (cfg%cfl <= 0.0_wp .or. cfg%cfl > 1.0_wp) then
         call report_error("Invalid cfl = "//to_string(cfg%cfl)//": must be in (0, 1]")
         has_error = .true.
      end if
      if (cfg%t_end <= 0.0_wp) then
         call report_error("Invalid t_end = "//to_string(cfg%t_end)//": must be > 0")
         has_error = .true.
      end if
      if (.not. calendar_name_is_implemented(cfg%calendar)) then
         call report_error("Invalid calendar = '"//trim(cfg%calendar)// &
                           "': only gregorian/standard/proleptic_gregorian are "// &
                           "implemented (noleap/360_day are a different day-count rule)")
         has_error = .true.
      end if
      if (len_trim(cfg%start_date) > 0) then
         call parse_date(cfg%start_date, start_date_parsed, start_date_ok)
         if (.not. start_date_ok) then
            call report_error("Invalid start_date = '"//trim(cfg%start_date)// &
                              "': want 'YYYY-MM-DD' or 'YYYY-MM-DD hh:mm:ss'")
            has_error = .true.
         end if
      end if
   end subroutine validate_run_grid_time

   subroutine validate_tracer_scheme(cfg, has_error)
      !! Layer count and the tracer-advection scheme envelope.
      use rdb_constants, only: VCOORD_EULERIAN_Z, VCOORD_LAGRANGIAN
      use rdb_vcoord, only: parse_vcoord_type
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! Multilayer parameters
      if (cfg%use_multilayer) then
         if (cfg%nz_layers < 1) then
            call report_error("Invalid nz_layers = "//to_string(cfg%nz_layers)// &
                              ": must be >= 1 for multilayer")
            has_error = .true.
         end if
      end if

      ! tracer_advection_scheme = ppm_h3 also drives the windowed drain
      ! (ratio > 1), where it REPLACES the drain reconstruction; combining
      ! it with a WENO tracer_recon would silently ignore one of the two.
      if (trim(cfg%sim_type) == "ocean") then
         if (trim(cfg%ocean%vmix%tracer_advection_scheme) == "ppm_h3" .and. &
             cfg%ocean%vmix%dt_tracer_advect_ratio > 1 .and. &
             trim(cfg%ocean%vmix%tracer_recon) /= "ppm") then
            call report_error("[ocean.vmix] tracer_advection_scheme='ppm_h3' with "// &
                              "dt_tracer_advect_ratio > 1 requires tracer_recon = 'ppm' "// &
                              "(the drain uses ONE reconstruction)")
            has_error = .true.
         end if
      end if

      ! Injecting Angstrom floor x windowed tracer advection: NOT YET
      ! SUPPORTED.  The floor's added thickness lands in the window-end h, so
      ! the drain reconstructs hprev = h_start + delta and delta*c of tracer
      ! content appears; the every-step keep-content update does not cover the
      ! window.  Temporary limitation (the combination is legal in the
      ! reference model and is meant to work later).
      if (trim(cfg%sim_type) == "ocean") then
         if (cfg%ocean%isopycnal%angstrom_h > 0.0_wp .and. &
             .not. cfg%ocean%isopycnal%conservative_floor .and. &
             cfg%ocean%vmix%dt_tracer_advect_ratio > 1 .and. &
             parse_vcoord_type(cfg%vcoord_type, VCOORD_EULERIAN_Z) == VCOORD_LAGRANGIAN) then
            call report_error("[ocean.isopycnal] angstrom_h > 0 (injecting floor, "// &
                              "conservative_floor off) with [ocean.vmix] "// &
                              "dt_tracer_advect_ratio > 1 is NOT YET SUPPORTED: the "// &
                              "windowed tracer drain does not carry the thickness the "// &
                              "floor adds, so tracer content is created.  Use "// &
                              "dt_tracer_advect_ratio = 1, or conservative_floor = "// &
                              "true  (temporary limitation)")
            has_error = .true.
         end if
      end if

      ! Ocean windowed-drain tracer_recon guard (Q6).  A SEPARATE knob from
      ! the coastal tracer_recon above — it lives in `[ocean.vmix]` and
      ! only takes effect on sim_type='ocean' (ignored on coastal, like all
      ! ocean knobs).  Reuses the coastal parse + per-rung nghost helpers
      ! but NOT the coastal support-status predicate (which rejects ocean by
      ! design).  Fail loud on pqm/unknown and on an insufficient nghost for
      ! the requested rung (weno5→3, weno7→4, weno9→5).  The default nghost
      ! is 3 (bumped from 2 — see the grid config default), so ppm/weno5 are
      ! satisfied by default and only weno7/9 need an explicit extra column.
      if (trim(cfg%sim_type) == "ocean") then
         block
            use rdb_recon_weno, only: parse_tracer_recon, &
                                      tracer_recon_required_nghost, &
                                      TRACER_RECON_PPM
            integer :: ocn_recon_code
            ocn_recon_code = parse_tracer_recon(trim(cfg%ocean%vmix%tracer_recon))
            if (ocn_recon_code == -2) then
               call report_error("[ocean.vmix] tracer_recon='pqm' is not implemented; "// &
                                 "use ppm, weno5, weno7 or weno9")
               has_error = .true.
            else if (ocn_recon_code < 0) then
               call report_error("[ocean.vmix] tracer_recon='"// &
                                 trim(cfg%ocean%vmix%tracer_recon)// &
                                 "' not recognised; valid: ppm, weno5, weno7, weno9")
               has_error = .true.
            else if (ocn_recon_code /= TRACER_RECON_PPM) then
               if (cfg%nghost < tracer_recon_required_nghost(ocn_recon_code)) then
                  call report_error("[ocean.vmix] tracer_recon='"// &
                                    trim(cfg%ocean%vmix%tracer_recon)// &
                                    "' requires nghost >= "// &
                                    to_string(tracer_recon_required_nghost(ocn_recon_code))// &
                                    " but nghost = "//to_string(cfg%nghost))
                  has_error = .true.
               end if
            end if
         end block
      end if
   end subroutine validate_tracer_scheme

   subroutine validate_surface_selectors(cfg, has_error)
      !! Shortwave, coupling, sponge-width and retired-tracer knobs.
      use rdb_ocean_surface_flux, only: sw_source_is_implemented
      use rdb_ocean_vmix, only: kpp_sw_method_is_implemented
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! (PR-21) Shortwave source + boundary-layer coupling selectors.
      ! Fail-loud on unknown strings (PR-6 idiom); q_sw source requires
      ! the PR-12 component set (makes the host-side source branch total);
      ! the net-heat source with penetrating SW warns about the
      ! night-time negative-I0 hazard (§2.4 of the plan).
      if (trim(cfg%sim_type) == "ocean") then
         if (.not. sw_source_is_implemented(trim(cfg%ocean%thermo%sw_source))) then
            call report_error("[ocean.thermo] sw_source='"// &
                              trim(cfg%ocean%thermo%sw_source)// &
                              "' not recognised; valid: net_heat, q_sw")
            has_error = .true.
         end if
         if (.not. kpp_sw_method_is_implemented(trim(cfg%ocean%thermo%kpp_sw_method))) then
            call report_error("[ocean.thermo] kpp_sw_method='"// &
                              trim(cfg%ocean%thermo%kpp_sw_method)// &
                              "' not recognised; valid: all_sw, mxl_sw, lv1_sw")
            has_error = .true.
         end if
         if (trim(cfg%ocean%thermo%sw_source) == "q_sw" .and. &
             .not. cfg%ocean%forcing%enable_components) then
            call report_error("[ocean.thermo] sw_source='q_sw' requires "// &
                              "[ocean.forcing] enable_components=true "// &
                              "(q_sw is allocated only with the component set)")
            has_error = .true.
         end if
         if (trim(cfg%ocean%thermo%sw_source) == "net_heat" .and. &
             cfg%ocean%thermo%sw_pen_frac > 0.0_wp) then
            call logger%warning("shortwave penetration is reading the NET heat flux "// &
                                "([ocean.thermo] sw_source='net_heat', sw_pen_frac>0): "// &
                                "I0 < 0 wherever Q_heat < 0, which drives unphysical "// &
                                "negative irradiance down the two-band profile. Set "// &
                                "sw_source='q_sw' with [ocean.forcing] "// &
                                "enable_components=true")
         end if
         ! Chlorophyll-dependent N-band shortwave (Manizza et al. 2005): the
         ! scheme band-absorbs the WHOLE shortwave, so it has no separate
         ! penetrating fraction -- refuse a conflicting `sw_pen_frac`
         ! rather than silently mixing the two formulations.
         if (trim(cfg%ocean%thermo%sw_scheme) == "manizza05") then
            if (len_trim(cfg%ocean%thermo%sw_chl_file) == 0) then
               call report_error("[ocean.thermo] sw_scheme='manizza05' requires "// &
                                 "sw_chl_file (surface chlorophyll climatology)")
               has_error = .true.
            end if
            if (len_trim(cfg%ocean%thermo%sw_chl_var) == 0) then
               call report_error("[ocean.thermo] sw_scheme='manizza05' requires sw_chl_var")
               has_error = .true.
            end if
            if (cfg%ocean%thermo%sw_nbands < 3 .or. &
                cfg%ocean%thermo%sw_nbands > MAX_SW_BANDS) then
               call report_error("[ocean.thermo] sw_scheme='manizza05' needs sw_nbands "// &
                                 "in 3.."//to_string(MAX_SW_BANDS)//", got "// &
                                 to_string(cfg%ocean%thermo%sw_nbands))
               has_error = .true.
            end if
            if (cfg%ocean%thermo%sw_pen_frac /= 0.0_wp .and. &
                cfg%ocean%thermo%sw_pen_frac /= 1.0_wp) then
               call report_error("[ocean.thermo] sw_scheme='manizza05' band-absorbs the "// &
                                 "whole shortwave: sw_pen_frac must be 0 (unset) or 1, got "// &
                                 to_string(cfg%ocean%thermo%sw_pen_frac))
               has_error = .true.
            end if
         else if (len_trim(cfg%ocean%thermo%sw_chl_file) > 0) then
            call logger%warning("[ocean.thermo] sw_chl_file is set but "// &
                                "sw_scheme='default': the chlorophyll file is ignored")
         end if
         ! `.not. (x >= 0)` also refuses a NaN (every comparison with NaN is false).
         if (.not. (cfg%ocean%thermo%sw_bed_absorb_minthick >= 0.0_wp)) then
            call report_error("[ocean.thermo] sw_bed_absorb_minthick must be a "// &
                              "thickness >= 0 m, got "// &
                              to_string(cfg%ocean%thermo%sw_bed_absorb_minthick))
            has_error = .true.
         end if
      end if

      ! Sponge width
      if (cfg%sponge_width < 0) then
         call report_error("Invalid sponge_width = "//to_string(cfg%sponge_width)// &
                           ": must be >= 0")
         has_error = .true.
      end if

      ! Warn about unknown BC strings (they silently default to WALL)
      call warn_unknown_bc(cfg%bc_west, "bc_west")
      call warn_unknown_bc(cfg%bc_east, "bc_east")
      call warn_unknown_bc(cfg%bc_south, "bc_south")
      call warn_unknown_bc(cfg%bc_north, "bc_north")

      ! `thickness_config` is consumed only by the ocean state builder's IC
      ! seed.  The coastal regimes lay their layers on a separate path and
      ! would silently ignore a non-default value, so fail loud instead.
      if (trim(cfg%thickness_config) /= "sigma" .and. &
          trim(cfg%sim_type) /= "ocean") then
         call report_error("thickness_config = '"//trim(cfg%thickness_config)// &
                           "' is an ocean-path knob (sim_type = 'ocean'); the coastal "// &
                           "regimes seed their layers on a separate path and would "// &
                           "silently ignore it")
         has_error = .true.
      end if

      ! Retired coastal-legacy `[tracer]` linear-EOS quartet.  These
      ! four keys reach `tracer_t%eos_coeff`/`eos_ref` and nothing else;
      ! the C-grid ocean path's linear EOS reads `[ocean.ic]` alone.
      ! A knob that validates and silently does nothing is the bug, so
      ! moving any of them off its historical default is fatal and names
      ! the live replacement rather than being quietly ignored.
      if (cfg%alpha_T /= LEGACY_TRACER_ALPHA_T) then
         call report_error("[tracer] alpha_T is RETIRED on the ocean path: it only ever "// &
                           "reached tracer_t%eos_coeff, which no ocean kernel reads, so "// &
                           "setting it changed nothing. Use [ocean.ic] alpha_T "// &
                           "(kg/m^3 per degC) instead, or delete the key.")
         has_error = .true.
      end if
      if (cfg%beta_S /= LEGACY_TRACER_BETA_S) then
         call report_error("[tracer] beta_S is RETIRED on the ocean path: it only ever "// &
                           "reached tracer_t%eos_coeff, which no ocean kernel reads, so "// &
                           "setting it changed nothing. Use [ocean.ic] beta_S "// &
                           "(kg/m^3 per PSU) instead, or delete the key.")
         has_error = .true.
      end if
      if (cfg%T_ref /= LEGACY_TRACER_T_REF) then
         call report_error("[tracer] T_ref is RETIRED on the ocean path: it only ever "// &
                           "reached tracer_t%eos_ref, which no ocean kernel reads, so "// &
                           "setting it changed nothing. Use [ocean.ic] T_ref (degC) "// &
                           "instead, or delete the key.")
         has_error = .true.
      end if
      if (cfg%S_ref /= LEGACY_TRACER_S_REF) then
         call report_error("[tracer] S_ref is RETIRED on the ocean path: it only ever "// &
                           "reached tracer_t%eos_ref, which no ocean kernel reads, so "// &
                           "setting it changed nothing. Use [ocean.ic] S_ref (PSU) "// &
                           "instead, or delete the key.")
         has_error = .true.
      end if
   end subroutine validate_surface_selectors

   subroutine validate_eos(cfg, has_error)
      !! Linear and TEOS-10 equation-of-state selectors.
      use rdb_eos, only: parse_tfreeze_set, TFREEZE_SET_INVALID, parse_ts_convention, &
                         parse_tfreeze_form, parse_eos_variant, TS_INVALID, TS_CONS_ABS, &
                         TFREEZE_FORM_INVALID, TFREEZE_FORM_TEOS_POLY, EOS_VARIANT_ROQUET_SPV, &
                         EOS_VARIANT_ROQUET_RHO
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! Linear-EOS stratified salinity IC: both ends must be set (the
      ! seed gates on `/= 0` for BOTH, mirroring T_init_surface/bottom),
      ! so exactly one non-zero is a silently-uniform column — the same
      ! class of bug the retired knobs above were.
      if ((cfg%S_init_surface /= 0.0_wp) .neqv. (cfg%S_init_bottom /= 0.0_wp)) then
         call report_error("[tracer] S_init_surface / S_init_bottom must BOTH be "// &
                           "non-zero to build the linear S(z) IC (they gate together, "// &
                           "exactly as T_init_surface/T_init_bottom do); one alone is "// &
                           "ignored and the column stays uniform at initial_salinity.")
         has_error = .true.
      end if

      ! Freezing-point (liquidus) coefficient set.  Belt-and-braces on top
      ! of the `nml_enum allowed=` list, in the style of the
      ! `conc_config` check above — and NOT optional: `parse_tfreeze_set`
      ! deliberately has no default fallback, so a string that reaches
      ! `eos_apply_tfreeze_set` unrecognised would silently leave the
      ! sea-ice set in place.  At S = 34.5 the two shipped sets differ by
      ! ~0.03 degC, which is enough to flip the sign of an ice-shelf
      ! basal melt rate — a mistyped liquidus must stop the run.
      if (parse_tfreeze_set(cfg%ocean%eos%tfreeze_set) == TFREEZE_SET_INVALID) then
         call report_error("[ocean.eos] tfreeze_set = '"// &
                           trim(cfg%ocean%eos%tfreeze_set)// &
                           "' is not recognised (allowed: seaice, isomip). "// &
                           "'seaice' is the SIS2/MOM6 sea-ice liquidus "// &
                           "(-0.054*S - 7.53e-8*p); 'isomip' is the ISOMIP+ "// &
                           "ice-shelf-cavity set (-0.0573*S + 0.0832 - 7.53e-8*p, "// &
                           "Asay-Davis et al. 2016 Table 4).")
         has_error = .true.
      end if

      ! ---- TEOS-10 tracer convention + liquidus form (`[ocean.eos]`) ----
      ! Fail-loud matrix.  Every refusal names the knob and the reason; none
      ! is a silent downgrade.  `cons_abs` flips the meaning of the T/S
      ! tracers everywhere, so each place that would still read them as
      ! theta/SP must be refused until it converts (PR-3 initial conditions).  Sea ice converts at
      ! the coupler boundary (theta/SP on the ice side), so it is allowed.
      if (parse_ts_convention(cfg%ocean%eos%ts_convention) == TS_INVALID) then
         call report_error("[ocean.eos] ts_convention = '"// &
                           trim(cfg%ocean%eos%ts_convention)// &
                           "' is not recognised (allowed: pot_prac, cons_abs).")
         has_error = .true.
      end if
      if (parse_tfreeze_form(cfg%ocean%eos%tfreeze_form) == TFREEZE_FORM_INVALID) then
         call report_error("[ocean.eos] tfreeze_form = '"// &
                           trim(cfg%ocean%eos%tfreeze_form)// &
                           "' is not recognised (allowed: linear, teos_poly).")
         has_error = .true.
      end if
      if (cfg%ocean%eos%c_p < 3000.0_wp .or. cfg%ocean%eos%c_p > 4500.0_wp) then
         call report_error("[ocean.eos] c_p is outside the physical seawater range "// &
                           "3000-4500 J kg-1 K-1 (MOM6 C_P is ~3992).")
         has_error = .true.
      end if
      if (parse_ts_convention(cfg%ocean%eos%ts_convention) == TS_CONS_ABS) then
         if (parse_eos_variant(cfg%ocean%eos%eos) /= EOS_VARIANT_ROQUET_SPV .and. &
             parse_eos_variant(cfg%ocean%eos%eos) /= EOS_VARIANT_ROQUET_RHO) then
            call report_error("[ocean.eos] ts_convention='cons_abs' requires "// &
                              "eos='roquet_rho' or 'roquet_spv' (got '"// &
                              trim(cfg%ocean%eos%eos)//"'): the linear and Wright "// &
                              "EOS are fits in potential temperature / practical "// &
                              "salinity, so reading CT/SA into them is a silent "// &
                              "~0.3 degC physics error.")
            has_error = .true.
         end if
      end if
      if (trim(adjustl(cfg%ocean%zinit%input_convention)) /= "pot_prac" .and. &
          trim(adjustl(cfg%ocean%zinit%input_convention)) /= "cons_abs") then
         call report_error("[ocean.zinit] input_convention = '"// &
                           trim(cfg%ocean%zinit%input_convention)// &
                           "' is not recognised (allowed: pot_prac, cons_abs).")
         has_error = .true.
      end if
      if (parse_ts_convention(cfg%ocean%eos%ts_convention) /= TS_CONS_ABS .and. &
          trim(adjustl(cfg%ocean%zinit%input_convention)) == "cons_abs") then
         call report_error("[ocean.zinit] input_convention='cons_abs' requires "// &
                           "[ocean.eos] ts_convention='cons_abs': there is no "// &
                           "CT/SA -> theta/SP initial-condition path, so a CT/SA "// &
                           "file would be read as theta/SP silently.")
         has_error = .true.
      end if
      if (parse_tfreeze_form(cfg%ocean%eos%tfreeze_form) == TFREEZE_FORM_TEOS_POLY .and. &
          parse_ts_convention(cfg%ocean%eos%ts_convention) /= TS_CONS_ABS) then
         call report_error("[ocean.eos] tfreeze_form='teos_poly' requires "// &
                           "ts_convention='cons_abs': the TEOS-10 liquidus is "// &
                           "CT_freezing(SA, p) by construction, so evaluating it on "// &
                           "theta/SP would silently skip the conversion.")
         has_error = .true.
      end if
   end subroutine validate_eos

   subroutine validate_diag(cfg, has_error)
      !! Diagnostic manager grids and output interval.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! Ocean diag manager
      if (trim(cfg%sim_type) /= "ocean") return

      if (trim(cfg%ocean%diag%vgrid) /= "layer" .and. &
          trim(cfg%ocean%diag%vgrid) /= "z_fixed" .and. &
          trim(cfg%ocean%diag%vgrid) /= "sigma" .and. &
          trim(cfg%ocean%diag%vgrid) /= "zstar" .and. &
          trim(cfg%ocean%diag%vgrid) /= "density") then
         call report_error("Invalid ocean_diag_vgrid = '"// &
                           trim(cfg%ocean%diag%vgrid)// &
                           "': must be 'layer', 'z_fixed', 'sigma', 'zstar', or 'density'")
         has_error = .true.
      end if
      if (trim(cfg%ocean%diag%vgrid) == "z_fixed" .and. &
          cfg%ocean%diag%n_z_levels <= 0) then
         call report_error("ocean_diag_vgrid = 'z_fixed' requires "// &
                           "ocean_diag_n_z_levels > 0")
         has_error = .true.
      end if
      if (cfg%ocean%diag%enabled .and. cfg%ocean%diag%n_z_levels <= 0 .and. &
          diag_requests_z(trim(cfg%ocean%diag%diags))) then
         call report_error("[ocean.diag] a ':z' entry in diags requires n_z_levels > 0 and z_levels")
         has_error = .true.
      end if
      if (cfg%ocean%diag%n_z_levels < 0 .or. &
          cfg%ocean%diag%n_z_levels > MAX_OCEAN_DIAG_Z_LEVELS) then
         call report_error("ocean_diag_n_z_levels = "// &
                           to_string(cfg%ocean%diag%n_z_levels)// &
                           " out of range [0, "// &
                           to_string(MAX_OCEAN_DIAG_Z_LEVELS)//"]")
         has_error = .true.
      end if
      ! Density bins have no auto-fill (unlike sigma/z*), so the global
      ! vgrid='density' selection OR any per-diagnostic ':density'/':rho'
      ! attribute in `diags` requires a valid rho_levels list.
      if (.not. diag_density_levels_ok(trim(cfg%ocean%diag%vgrid), &
                                       trim(cfg%ocean%diag%diags), &
                                       cfg%ocean%diag%n_rho_levels, &
                                       cfg%ocean%diag%rho_levels)) then
         call report_error("[ocean.diag] vgrid='density' (or a ':density'/':rho' "// &
                           "entry in diags) requires n_rho_levels > 0, "// &
                           "rho_levels(1:n_rho_levels) strictly increasing, and "// &
                           "n_rho_levels <= "//to_string(MAX_OCEAN_DIAG_Z_LEVELS))
         has_error = .true.
      end if
      if (.not. diag_monthly_ok(cfg)) then
         call report_error("[ocean.diag] monthly output (default_cadence = 'monthly' or a ':monthly' "// &
                           "entry in diags) requires [time] start_date: calendar months need the date "// &
                           "of model time 0")
         has_error = .true.
      end if
      if (cfg%ocean%diag%enabled .and. cfg%ocean%diag%dt_out <= 0.0_wp) then
         call report_error("ocean_diag_dt_out must be > 0 when "// &
                           "ocean_diag_enabled = true")
         has_error = .true.
      end if
      if (cfg%ocean%diag%enabled .and. cfg%ocean%diag%dt_out > cfg%t_end) then
         call logger%warning("ocean_diag_dt_out ("// &
                             to_string(cfg%ocean%diag%dt_out)//" s) > t_end ("// &
                             to_string(cfg%t_end)//" s): the diagnostic will "// &
                             "fire at most once — is dt_out in your time_unit "// &
                             "(e.g. days), not seconds?")
      end if
   end subroutine validate_diag

   subroutine validate_topo_ic(cfg, has_error)
      !! Topography, wind and initial-condition selectors.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      if (trim(cfg%sim_type) /= "ocean") return

      if (trim(cfg%ocean%topo%topo_config) /= "flat" .and. &
          trim(cfg%ocean%topo%topo_config) /= "spoon" .and. &
          trim(cfg%ocean%topo%topo_config) /= "seamount" .and. &
          trim(cfg%ocean%topo%topo_config) /= "neverworld2" .and. &
          trim(cfg%ocean%topo%topo_config) /= "benchmark" .and. &
          trim(cfg%ocean%topo%topo_config) /= "island" .and. &
          trim(cfg%ocean%topo%topo_config) /= "double_drake" .and. &
          trim(cfg%ocean%topo%topo_config) /= "isomip_plus" .and. &
          trim(cfg%ocean%topo%topo_config) /= "file") then
         call report_error("Invalid topo_config = '"//trim(cfg%ocean%topo%topo_config)// &
                           "': must be 'flat', 'spoon', 'seamount', 'neverworld2', 'benchmark', "// &
                           "'island', 'double_drake', 'isomip_plus', or 'file'")
         has_error = .true.
      end if
      if (trim(cfg%ocean%ic%ic_config) /= "" .and. &
          trim(cfg%ocean%ic%ic_config) /= "eady" .and. &
          trim(cfg%ocean%ic%ic_config) /= "geostrophic_adjustment" .and. &
          trim(cfg%ocean%ic%ic_config) /= "baroclinic_jet" .and. &
          trim(cfg%ocean%ic%ic_config) /= "balanced_vortex") then
         call report_error("Invalid ic_config = '"//trim(cfg%ocean%ic%ic_config)// &
                           "': must be '', 'eady', 'geostrophic_adjustment', "// &
                           "'baroclinic_jet', or 'balanced_vortex'")
         has_error = .true.
      end if
      if (trim(cfg%ocean%ic%ic_config) == "balanced_vortex") then
         call validate_balanced_vortex(cfg, has_error)
      end if
      if (cfg%ocean%ic%perturb_temp_amp < 0.0_wp) then
         call report_error("ocean_ic: perturb_temp_amp must be >= 0")
         has_error = .true.
      end if
      if (trim(cfg%ocean%topo%topo_config) == "file" .and. &
          len_trim(cfg%bathymetry_file) == 0) then
         call report_error("topo_config = 'file' requires bathymetry_file "// &
                           "to be set in [output]")
         has_error = .true.
      end if
      if (trim(cfg%ocean%topo%wind_config) /= "constant" .and. &
          trim(cfg%ocean%topo%wind_config) /= "2gyre" .and. &
          trim(cfg%ocean%topo%wind_config) /= "neverworld2") then
         call report_error("Invalid wind_config = '"//trim(cfg%ocean%topo%wind_config)// &
                           "': must be 'constant', '2gyre', or 'neverworld2'")
         has_error = .true.
      end if
      if (cfg%ocean%topo%max_depth <= 0.0_wp) then
         call report_error("ocean_max_depth must be > 0")
         has_error = .true.
      end if
      if (trim(cfg%ocean%topo%topo_config) == "spoon") then
         if (cfg%ocean%topo%edge_depth <= 0.0_wp) then
            call report_error("ocean_edge_depth must be > 0 for spoon bathymetry")
            has_error = .true.
         end if
         if (cfg%ocean%topo%edge_depth >= cfg%ocean%topo%max_depth) then
            call report_error("ocean_edge_depth must be < ocean_max_depth")
            has_error = .true.
         end if
         if (cfg%ocean%topo%slope_scale <= 0.0_wp) then
            call report_error("ocean_slope_scale must be > 0 for spoon bathymetry")
            has_error = .true.
         end if
      end if

      ! `uniform_z` seeds collapsed layers at the isopycnal `angstrom_h`
      ! floor, whereas the wet/dry path pins the emerged-column invariant
      ! `Sum h_layer = nz*2*H_VANISHED` and floors `bt_h` to exactly that
      ! same value.  Mixing the two would seed a bt_h that disagrees with
      ! Sum h_layer on every emerged column, so refuse the combination.
      if (trim(cfg%thickness_config) == "uniform_z" .and. &
          cfg%ocean%wetdry%enable) then
         call report_error("thickness_config = 'uniform_z' is incompatible with "// &
                           "[ocean.wetdry] enable = true: the emerged-column "// &
                           "seed invariant (bt_h = nz*2*H_VANISHED) assumes the "// &
                           "'sigma' even split")
         has_error = .true.
      end if
   end subroutine validate_topo_ic

   subroutine validate_vcoord(cfg, has_error)
      !! Vertical-coordinate profiles, floors and remap kernel.
      use rdb_constants, only: VCOORD_ZSTAR, VCOORD_EULERIAN_Z, VCOORD_ZSIGMA, VCOORD_Z_FIXED, &
                               VCOORD_RHO, VCOORD_HYCOM, H_VANISHED
      use rdb_vcoord, only: parse_vcoord_type, vcoord_h_min_is_coherent, parse_z_fixed_profile, &
                            z_fixed_nominal_dz, ZFIXED_PROFILE_INVALID, ZFIXED_PROFILE_UNIFORM, &
                            ZFIXED_PROFILE_LIST, ZFIXED_DZ_OK, ZFIXED_DZ_ERR_COUNT, &
                            ZFIXED_DZ_ERR_TOO_DEEP
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      if (trim(cfg%sim_type) /= "ocean") return

      ! Stretched z* nominal profile.  Default "uniform" ⇒ no check
      ! fires and nothing downstream changes.  Anything else must be on
      ! a family that reads it — `z_fixed` (its levels), `zstar` (MOM6 z*
      ! levels) or `hycom` (its z* nominal floor); silently ignoring it
      ! would be the bug — and must build: list length = nz_layers, tanh
      ! parameters in range and leaving room to stretch.
      block
         integer :: zf_code, zf_ierr
         real(wp), allocatable :: zf_dz(:)
         zf_code = parse_z_fixed_profile(cfg%z_fixed_profile)
         if (zf_code == ZFIXED_PROFILE_INVALID) then
            call report_error("[vcoord] z_fixed_profile = '"// &
                              trim(cfg%z_fixed_profile)//"' is not one of "// &
                              "'uniform', 'list', 'tanh'")
            has_error = .true.
         else if (zf_code /= ZFIXED_PROFILE_UNIFORM) then
            if (parse_vcoord_type(cfg%vcoord_type, VCOORD_EULERIAN_Z) /= VCOORD_Z_FIXED .and. &
                parse_vcoord_type(cfg%vcoord_type, VCOORD_EULERIAN_Z) /= VCOORD_ZSTAR .and. &
                parse_vcoord_type(cfg%vcoord_type, VCOORD_EULERIAN_Z) /= VCOORD_HYCOM) then
               call report_error("[vcoord] z_fixed_profile = '"// &
                                 trim(cfg%z_fixed_profile)//"' is only read by "// &
                                 "vcoord_type = 'z_fixed', 'zstar' or 'hycom' (got '"// &
                                 trim(cfg%vcoord_type)//"'); it would be silently ignored")
               has_error = .true.
            else if (cfg%nz_layers >= 1) then
               allocate (zf_dz(cfg%nz_layers))
               call z_fixed_nominal_dz(zf_code, cfg%nz_layers, cfg%ocean%topo%max_depth, &
                                       cfg%z_fixed_dz, cfg%z_fixed_dz_top, &
                                       cfg%z_fixed_tanh_center, cfg%z_fixed_tanh_width, &
                                       zf_dz, zf_ierr)
               if (zf_ierr == ZFIXED_DZ_ERR_COUNT) then
                  call report_error("[vcoord] z_fixed_profile = 'list' needs exactly "// &
                                    "nz_layers = "//to_string(cfg%nz_layers)// &
                                    " leading positive z_fixed_dz entries (surface first, "// &
                                    "no gaps), got "//to_string(count(cfg%z_fixed_dz > 0.0_wp)))
                  has_error = .true.
               else if (zf_ierr == ZFIXED_DZ_ERR_TOO_DEEP) then
                  call report_error("[vcoord] z_fixed_profile = 'tanh': nz_layers * "// &
                                    "z_fixed_dz_top = "// &
                                    to_string(real(cfg%nz_layers, wp)*cfg%z_fixed_dz_top)// &
                                    " m is not below [ocean.topo] max_depth = "// &
                                    to_string(cfg%ocean%topo%max_depth)// &
                                    " m — there is no depth left to stretch into")
                  has_error = .true.
               else if (zf_ierr /= ZFIXED_DZ_OK) then
                  call report_error("[vcoord] z_fixed_profile = 'tanh' needs "// &
                                    "[ocean.topo] max_depth > 0, z_fixed_dz_top > 0, "// &
                                    "z_fixed_tanh_width > 0 and 0 <= z_fixed_tanh_center <= 1")
                  has_error = .true.
               else if (zf_code == ZFIXED_PROFILE_LIST .and. &
                        sum(zf_dz) < cfg%ocean%topo%max_depth) then
                  call logger%warning("[vcoord] z_fixed_dz sums to "// &
                                      to_string(sum(zf_dz))//" m, shallower than "// &
                                      "[ocean.topo] max_depth = "// &
                                      to_string(cfg%ocean%topo%max_depth)// &
                                      " m: columns deeper than the profile carry the "// &
                                      "excess in their bed layer")
               end if
            end if
         end if
      end block

      ! Target-density profile of the density families.  Default
      ! "uniform" ⇒ the light→dense linspace, nothing checked.  "list"
      ! must be on rho/hycom (nothing else reads it) and give exactly
      ! nz_layers+1 strictly increasing interface densities, light first.
      block
         integer :: n_rho, kr, vc_code
         logical :: rho_ok
         vc_code = parse_vcoord_type(cfg%vcoord_type, VCOORD_EULERIAN_Z)
         if (trim(cfg%rho_target_profile) /= "uniform" .and. &
             trim(cfg%rho_target_profile) /= "list") then
            call report_error("[vcoord] rho_target_profile = '"// &
                              trim(cfg%rho_target_profile)//"' is not one of "// &
                              "'uniform', 'list'")
            has_error = .true.
         else if (trim(cfg%rho_target_profile) == "list") then
            if (vc_code /= VCOORD_RHO .and. vc_code /= VCOORD_HYCOM) then
               call report_error("[vcoord] rho_target_profile = 'list' is only "// &
                                 "read by vcoord_type = 'rho' or 'hycom' (got '"// &
                                 trim(cfg%vcoord_type)//"'); it would be silently ignored")
               has_error = .true.
            else
               ! Leading positive entries, no gaps.
               n_rho = 0
               do kr = 1, size(cfg%rho_target_list)
                  if (cfg%rho_target_list(kr) <= 0.0_wp) exit
                  n_rho = n_rho + 1
               end do
               rho_ok = n_rho == cfg%nz_layers + 1 .and. &
                        count(cfg%rho_target_list > 0.0_wp) == n_rho
               if (rho_ok) then
                  do kr = 2, n_rho
                     if (cfg%rho_target_list(kr) <= cfg%rho_target_list(kr - 1)) then
                        rho_ok = .false.
                     end if
                  end do
               end if
               if (.not. rho_ok) then
                  call report_error("[vcoord] rho_target_profile = 'list' needs "// &
                                    "exactly nz_layers+1 = "// &
                                    to_string(cfg%nz_layers + 1)// &
                                    " leading positive, strictly increasing "// &
                                    "rho_target_list entries (lightest first, no gaps), "// &
                                    "got "//to_string(n_rho))
                  has_error = .true.
               end if
            end if
         else if (count(cfg%rho_target_list > 0.0_wp) > 0) then
            call report_error("[vcoord] rho_target_list is set but "// &
                              "rho_target_profile = 'uniform' ignores it; set "// &
                              "rho_target_profile = 'list'")
            has_error = .true.
         end if
      end block

      if (trim(cfg%remap_kernel) /= "stream" .and. &
          trim(cfg%remap_kernel) /= "reference") then
         call report_error("[vcoord] remap_kernel = '"//trim(cfg%remap_kernel)// &
                           "' is not one of 'stream', 'reference'")
         has_error = .true.
      end if

      ! `VCOORD_ZSIGMA` is NOT a working coordinate on the ocean path: its deep branch reads
      ! `z_ref_global` as absolute depths in metres, but the only writer (`ocean_vcoord_init`)
      ! fills it dimensionless (`k/nz`), so every layer collapses into the bed layer. Refused
      ! rather than run broken; no shipped input selects it. Follow-up: fill `z_ref_global` in
      ! metres (the natural seat for a sigma-near-top HYBRID), then drop this refusal and the
      ! `documents_zsigma_dimensionless_zref_collapse` test. `VCOORD_ZSTAR_SIGMA` reads the same
      ! table fractionally and is unaffected.
      if (parse_vcoord_type(cfg%vcoord_type, default_code=VCOORD_EULERIAN_Z) &
          == VCOORD_ZSIGMA) then
         call report_error("[vcoord] vcoord_type = 'zsigma' is refused on the "// &
                           "ocean path: its deep branch reads `z_ref_global` as "// &
                           "absolute depths in METRES, but the only writer of that "// &
                           "table is the dimensionless `k/nz` init, so every "// &
                           "z-level interval is 1/nz metres and the whole column "// &
                           "collapses into the bed layer (the column sum is still "// &
                           "exact, which is why it looked healthy).  Use 'sigma', "// &
                           "'zstar', 'zstar_sigma' or 'zstar_full'; ZSIGMA returns "// &
                           "when `z_ref_global` is filled in metres.")
         has_error = .true.
      end if

      ! `[vcoord] zstar_h_min` has two contracts, picked by coordinate family (`rdb_vcoord ::
      ! vcoord_h_min_role`). GEOMETRIC families (ZSTAR_FULL, Z_FIXED): anti-zero floor for
      ! below-bed filler layers, which must sit at or below `H_VANISHED`. DENSITY families (RHO,
      ! HYCOM): collapsed layers carry tracer mass, so the floor is `max(zstar_h_min,
      ! 2*H_VANISHED)`. Above `H_VANISHED` an inert-role filler becomes a live layer: a
      ! conservation hole where layers vanish against the top (ice-shelf cavity). `zstar_h_min =
      ! H_VANISHED` exactly is legal (the tests are strict `>`); relaxing them to `>=` refuses
      ! the double-gyre reference (`test_ocean_vcoord_hygiene ::
      ! h_min_on_the_marker_is_accepted`). A non-positive floor is refused.
      block
         integer :: hmin_vcoord_code
         hmin_vcoord_code = parse_vcoord_type(cfg%vcoord_type, &
                                              default_code=VCOORD_EULERIAN_Z)
         if (.not. vcoord_h_min_is_coherent(hmin_vcoord_code, cfg%zstar_h_min)) then
            if (cfg%zstar_h_min <= 0.0_wp) then
               call report_error("[vcoord] zstar_h_min = "// &
                                 to_string(cfg%zstar_h_min)//" must be > 0: it exists "// &
                                 "so a vanishing layer's target thickness is never "// &
                                 "exactly zero (kernels that divide by h_layer)")
            else
               call report_error("[vcoord] zstar_h_min = "// &
                                 to_string(cfg%zstar_h_min)//" m exceeds H_VANISHED = "// &
                                 to_string(H_VANISHED)//" m under vcoord_type = '"// &
                                 trim(cfg%vcoord_type)//"': that family uses the knob "// &
                                 "as an anti-zero floor for filler layers that are "// &
                                 "MEANT to stay vanished — above H_VANISHED they "// &
                                 "become dynamically live (EOS/PGF/remap-drain/vdiff) "// &
                                 "while the coordinate still treats them as "// &
                                 "throwaway.  Use a value <= "// &
                                 to_string(H_VANISHED)//"; for a genuinely live "// &
                                 "minimum layer thickness use [ocean.isopycnal] "// &
                                 "angstrom_h (the D4 floor knob); the rho/hycom "// &
                                 "regrid has its own keep-alive floor")
            end if
            has_error = .true.
         end if
         ! NOTE the boundary, deliberately NOT warned about at runtime:
         ! the five shipped inputs set `zstar_h_min = 1.5e-4`, which is
         ! H_VANISHED EXACTLY.  That is legal — every downstream vanish
         ! test is a strict `> H_VANISHED`, so a layer sitting on the
         ! marker still reads as vanished — but it carries zero margin,
         ! and any gate relaxed to `>=` would change those runs' answers.
         ! A per-run warning here would fire on the canonical double-gyre
         ! reference forever while recommending nothing an operator can do
         ! without changing answers, so the fact lives in the docs and at
         ! the gate (`rdb_ocean_remap :: H_FLOOR`) instead.
      end block
   end subroutine validate_vcoord

   subroutine validate_lateral_tracer(cfg, has_error)
      !! GM, Redi, VarMix, EBT wave speed and MEKE.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      if (trim(cfg%sim_type) /= "ocean") return

      ! GM thickness diffusion consumes the stored isopycnal slope, so
      ! the slopes slot MUST be enabled.  Loud invariant (the kernel is
      ! pure/device and cannot fail loud); a silent no-op would hide a
      ! misconfigured GM run.
      if (cfg%ocean%gm%enable .and. .not. cfg%ocean%slopes%enable) then
         call report_error("[ocean.gm] enable=true requires "// &
                           "[ocean.slopes] enable=true (GM reads the stored slope)")
         has_error = .true.
      end if
      ! The EBT vertical structure of KhTh (`use_ebt_struct`) is read from
      ! the wave-speed slot's `ebt_struct`, which exists only with
      ! `use_ebt`; and it is a GM option.  Refused loud, never ignored.
      if (cfg%ocean%gm%use_ebt_struct) then
         if (.not. cfg%ocean%gm%enable) then
            call report_error("[ocean.gm] use_ebt_struct=true requires "// &
                              "[ocean.gm] enable=true (it shapes the GM thickness diffusivity)")
            has_error = .true.
         end if
         if (.not. cfg%ocean%wavespeed%enable .or. .not. cfg%ocean%wavespeed%use_ebt) then
            call report_error("[ocean.gm] use_ebt_struct=true requires "// &
                              "[ocean.wavespeed] enable=true and use_ebt=true "// &
                              "(the structure is the wave-speed slot's ebt_struct)")
            has_error = .true.
         end if
      end if
      ! khth_slope_max enters as 1/slope_max^2 in the safe-streamfunction
      ! limiter; a zero/negative value divides by zero.
      if (cfg%ocean%gm%enable .and. cfg%ocean%gm%khth_slope_max <= 0.0_wp) then
         call report_error("[ocean.gm] khth_slope_max must be > 0 "// &
                           "(enters the safe-streamfunction limiter as 1/slope_max^2)")
         has_error = .true.
      end if

      ! gm_src_form = "work" replaces the GM PE-release source by the work
      ! of the final bolus transports: needs the GM operator to exist.
      if (trim(cfg%ocean%gm%gm_src_form) == "work" .and. .not. cfg%ocean%gm%enable) then
         call report_error("[ocean.gm] gm_src_form='work' requires "// &
                           "[ocean.gm] enable=true")
         has_error = .true.
      end if

      ! FGNV streamfunction (Ferrari et al. 2010): needs GM (it replaces
      ! its streamfunction) and the first-baroclinic cg1 (wavespeed slot);
      ! the BVP coefficients must keep the tridiagonal system SPD.
      if (cfg%ocean%gm%use_fgnv) then
         if (.not. cfg%ocean%gm%enable) then
            call report_error("[ocean.gm] use_fgnv=true requires "// &
                              "[ocean.gm] enable=true (FGNV replaces the GM streamfunction)")
            has_error = .true.
         end if
         if (.not. cfg%ocean%wavespeed%enable) then
            call report_error("[ocean.gm] use_fgnv=true requires "// &
                              "[ocean.wavespeed] enable=true (FGNV needs cg1)")
            has_error = .true.
         end if
         if (cfg%ocean%gm%fgnv_filter_scale <= 0.0_wp) then
            call report_error("[ocean.gm] fgnv_filter_scale must be > 0")
            has_error = .true.
         end if
         if (cfg%ocean%gm%fgnv_strat_floor <= 0.0_wp) then
            call report_error("[ocean.gm] fgnv_strat_floor must be > 0")
            has_error = .true.
         end if
         if (cfg%ocean%gm%fgnv_c_min < 0.0_wp) then
            call report_error("[ocean.gm] fgnv_c_min must be >= 0")
            has_error = .true.
         end if
      end if

      ! Redi (capability [3]) ships the CONTINUOUS variant only; the
      ! discontinuous (regula-falsi) path is deferred (R4).  Loud
      ! invariant — the device kernel cannot fail loud.
      if (cfg%ocean%redi%enable .and. .not. cfg%ocean%redi%continuous) then
         call report_error("[ocean.redi] continuous=false (discontinuous "// &
                           "variant) is not implemented yet (deferred R4)")
         has_error = .true.
      end if

      ! Neutral diffusion REPLACES the along-coordinate tracer Laplacian in
      ! a single-operator configuration (ACCESS-OM3 runs kappa_h = 0);
      ! running both double-counts lateral tracer diffusion.  Warn only.
      if (cfg%ocean%redi%enable .and. cfg%ocean%hdiff%kappa_h > 0.0_wp) then
         call logger%warning("[ocean.hdiff] kappa_h > 0 together with "// &
                             "[ocean.redi] enable: the along-coordinate "// &
                             "Laplacian AUGMENTS neutral diffusion. Neutral "// &
                             "diffusion normally replaces it (OM3 parity: kappa_h = 0)")
      end if

      ! VarMix (capability [4]) needs the stored slope + N² (slopes slot)
      ! for the Eady term AND the first-mode cg1 (wavespeed slot) for the
      ! resolution function.  Loud invariant — the kernel is pure/device.
      if (cfg%ocean%varmix%enable .and. .not. cfg%ocean%slopes%enable) then
         call report_error("[ocean.varmix] enable=true requires "// &
                           "[ocean.slopes] enable=true (VarMix reads the stored slope + N^2)")
         has_error = .true.
      end if
      if (cfg%ocean%varmix%enable .and. .not. cfg%ocean%wavespeed%enable) then
         call report_error("[ocean.varmix] enable=true requires "// &
                           "[ocean.wavespeed] enable=true (the resolution function needs cg1)")
         has_error = .true.
      end if
      ! `mono_n2` (N^2 monotonisation of the EBT path) is not implemented;
      ! a silently ignored knob is a trap, so refuse it with `use_ebt`.
      if (cfg%ocean%wavespeed%use_ebt .and. cfg%ocean%wavespeed%mono_n2 >= 0.0_wp) then
         call report_error("[ocean.wavespeed] mono_n2 >= 0 with use_ebt=true: "// &
                           "N^2 monotonisation of the EBT mode is not implemented yet")
         has_error = .true.
      end if
      ! The resolution-function power is an integer >= 1 (Hallberg 2013
      ! form `s^p/(s^p + (alpha*cg1)^p)`); p < 1 has no meaning and would
      ! divide by zero or invert the limits.  Refused regardless of enable.
      if (cfg%ocean%varmix%kh_res_fn_power < 1) then
         call report_error("[ocean.varmix] kh_res_fn_power must be >= 1 "// &
                           "(the resolution-function power p; 2 is the production form)")
         has_error = .true.
      end if

      ! Resolution-scaled momentum viscosity (Gap 1) reads the VarMix
      ! resolution function `Res_fn`, so VarMix MUST be enabled.  Loud
      ! invariant — the lateral-mix kernel is pure/device.
      if (cfg%ocean%hvisc%resoln_scaled_visc .and. .not. cfg%ocean%varmix%enable) then
         call report_error("[ocean.hvisc] resoln_scaled_visc=true requires "// &
                           "[ocean.varmix] enable=true (the resolution function lives in VarMix)")
         has_error = .true.
      end if

      ! MEKE (capability [5]) sources its eddy energy from the GM PE
      ! release (`gm%gm_src`), so GM MUST be enabled.  Loud invariant —
      ! the kernel is pure/device and cannot fail loud.  (The VarMix
      ! feedback seam is OPTIONAL: with VarMix off, MEKE still evolves E
      ! but `meke%kh` has no face accumulator to feed — documented, not an
      ! error.)
      if (cfg%ocean%meke%enable .and. .not. cfg%ocean%gm%enable) then
         call report_error("[ocean.meke] enable=true requires "// &
                           "[ocean.gm] enable=true (MEKE sources from gm_src)")
         has_error = .true.
      end if
   end subroutine validate_lateral_tracer

   subroutine validate_lateral_viscosity(cfg, has_error)
      !! Lateral closures and the horizontal-viscosity bounds.
      use rdb_ocean_horizontal_viscosity, only: aniso_mode_is_implemented
      use rdb_ocean_lateral_mix, only: parse_lateral_closure, lateral_closure_is_implemented, &
                                       lateral_closure_conflicts_smag_ah, LMIX_LEITH_BIHARM
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.
      integer :: lateral_closure_code

      if (trim(cfg%sim_type) /= "ocean") return

      ! ---- Lateral-mixing closure: fail loud on unimplemented tags ----
      ! `parse_lateral_closure` maps the [ocean.hvisc] string to an
      ! LMIX_* code; a mistyped/garbage string yields LMIX_INVALID and a
      ! tag with no dispatcher path is not implemented.  Either case must
      ! ABORT here — never silently fall through to background-only
      ! viscosity (the original silent-wrong-answer foot-gun).
      lateral_closure_code = parse_lateral_closure(cfg%ocean%hvisc%lateral_closure)
      if (.not. lateral_closure_is_implemented(lateral_closure_code)) then
         call report_error("Invalid/unimplemented [ocean.hvisc] lateral_closure = '"// &
                           trim(cfg%ocean%hvisc%lateral_closure)//"': must be one of "// &
                           "'none', 'leith', 'smagorinsky'/'smag', 'biharmonic', "// &
                           "'leith_biharm' — a closure with no kernel must not "// &
                           "silently disable lateral viscosity")
         has_error = .true.
      end if
      ! `leith_biharm` and `smag_ah` are BOTH flow-aware biharmonic
      ! closures that fill the same `nu4_face_*` arrays; the dispatcher
      ! runs the closure first, then `compute_smag_ah` unconditionally,
      ! so an enabled `smag_ah` would silently OVERWRITE the
      ! Leith-biharmonic fill.  Fail loud rather than let one closure
      ! silently win (MOM6 max-combines them; we do not).
      if (lateral_closure_conflicts_smag_ah(lateral_closure_code, &
                                            cfg%ocean%hvisc%smag_ah)) then
         call report_error("[ocean.hvisc] lateral_closure='leith_biharm' and "// &
                           "smag_ah=true are both flow-aware biharmonic closures "// &
                           "filling nu4_face — smag_ah would overwrite the "// &
                           "Leith-biharmonic fill; enable only one")
         has_error = .true.
      end if
      ! `nu_4` floors the per-face biharmonic: a floor at the cap leaves a constant.
      if ((cfg%ocean%hvisc%smag_ah .or. lateral_closure_code == LMIX_LEITH_BIHARM) .and. &
          .not. cfg%ocean%hvisc%biharm_stress .and. &
          max(cfg%ocean%hvisc%nu_4_bg, cfg%ocean%hvisc%nu_4) >= cfg%ocean%hvisc%nu_4_max) then
         call logger%warning("[ocean.hvisc] max(nu_4_bg, nu_4) >= nu_4_max: the "// &
                             "flow-aware biharmonic (smag_ah / leith_biharm) is a "// &
                             "constant nu_4_max everywhere")
      end if
      ! OM3 viscosity floors + Coriolis bound (all default off).  The
      ! biharmonic knobs live inside the Smagorinsky biharmonic kernel, so
      ! without `smag_ah` they would be silently ignored.  The latitude
      ! floor needs real latitudes: `geolat` is identically zero on a
      ! cartesian grid (same stance as `bkgnd_henyey`).
      if (cfg%ocean%hvisc%bound_coriolis_biharm .and. .not. cfg%ocean%hvisc%smag_ah) then
         call report_error("[ocean.hvisc] bound_coriolis_biharm=true requires "// &
                           "smag_ah=true - the Coriolis bound is a term of the "// &
                           "Smagorinsky biharmonic and would be silently ignored")
         has_error = .true.
      end if
      if (cfg%ocean%hvisc%ah_vel_scale > 0.0_wp .and. .not. cfg%ocean%hvisc%smag_ah) then
         call report_error("[ocean.hvisc] ah_vel_scale > 0 requires smag_ah=true - "// &
                           "it is the background floor of the Smagorinsky biharmonic "// &
                           "and would be silently ignored")
         has_error = .true.
      end if
      if (cfg%ocean%hvisc%ah_vel_scale < 0.0_wp .or. cfg%ocean%hvisc%kh_sin_lat < 0.0_wp) then
         call report_error("[ocean.hvisc] ah_vel_scale and kh_sin_lat must be >= 0")
         has_error = .true.
      end if
      if (cfg%ocean%hvisc%bound_coriolis_biharm .and. &
          .not. (cfg%ocean%hvisc%bound_coriolis_vel > 0.0_wp)) then
         call report_error("[ocean.hvisc] bound_coriolis_vel must be > 0 "// &
                           "when bound_coriolis_biharm=true")
         has_error = .true.
      end if
      if (cfg%ocean%hvisc%kh_sin_lat > 0.0_wp .and. &
          trim(cfg%ocean%grid%grid_config) == "cartesian") then
         call report_error("[ocean.hvisc] kh_sin_lat > 0 requires a non-cartesian "// &
                           "grid_config - geolat is identically zero on cartesian, so "// &
                           "the |sin(lat)| floor would vanish everywhere")
         has_error = .true.
      end if
      if (cfg%ocean%hvisc%bound_thin_layer .and. .not. cfg%ocean%hvisc%stress_tensor) then
         call report_error("[ocean.hvisc] bound_thin_layer=true requires "// &
                           "stress_tensor=true - the thin-layer ratio and harmonic "// &
                           "corner thickness act only in the stress-form assembly")
         has_error = .true.
      end if
      if (cfg%ocean%hvisc%biharm_stress) then
         if (cfg%nghost < 4) then
            call report_error("[ocean.hvisc] biharm_stress=true needs nghost >= 4 "// &
                              "(got "//to_string(cfg%nghost)//"): the stress-form biharmonic "// &
                              "chains strain -> Laplacian -> strain -> divergence, a stencil "// &
                              "four cells deep; with fewer ghost rows a decomposed run reads "// &
                              "stale halo data and the answer depends on the process grid")
            has_error = .true.
         end if
         if (.not. cfg%ocean%hvisc%stress_tensor) then
            call report_error("[ocean.hvisc] biharm_stress=true requires "// &
                              "stress_tensor=true - the biharmonic is folded into "// &
                              "the stress tensor assembly")
            has_error = .true.
         end if
         if (cfg%ocean%hvisc%no_slip) then
            call report_error("[ocean.hvisc] biharm_stress=true is incompatible "// &
                              "with no_slip=true (the biharmonic is free-slip only)")
            has_error = .true.
         end if
         if (lateral_closure_code == LMIX_LEITH_BIHARM) then
            call report_error("[ocean.hvisc] biharm_stress=true is incompatible "// &
                              "with lateral_closure='leith_biharm' (its nu4 field "// &
                              "is not consumed by the stress-form biharmonic)")
            has_error = .true.
         end if
         if (.not. (cfg%ocean%hvisc%nu_4 > 0.0_wp .or. &
                    (cfg%ocean%hvisc%smag_ah .and. cfg%ocean%hvisc%smag_bi_const > 0.0_wp))) then
            call report_error("[ocean.hvisc] biharm_stress=true needs a biharmonic "// &
                              "coefficient: nu_4>0 or smag_ah=true with smag_bi_const>0")
            has_error = .true.
         end if
      end if
      if (cfg%ocean%hvisc%kh_bg_at_points .and. .not. cfg%ocean%hvisc%stress_tensor) then
         call report_error("[ocean.hvisc] kh_bg_at_points=true requires "// &
                           "stress_tensor=true - the point statics seed the "// &
                           "T/corner coefficients that only the stress path reads")
         has_error = .true.
      end if
      if (cfg%ocean%hvisc%kh_bg_at_points .and. cfg%ocean%hvisc%kh_vel_scale < 0.0_wp) then
         call report_error("[ocean.hvisc] kh_vel_scale must be >= 0")
         has_error = .true.
      end if
      ! Only anisotropy mode 0 (grid-relative `aniso_dir`) has an
      ! implemented direction tensor; a requested-but-unimplemented mode
      ! must abort, not silently fall back to the grid-i default.
      if (.not. aniso_mode_is_implemented(cfg%ocean%hvisc%aniso_mode)) then
         call report_error("[ocean.hvisc] aniso_mode must be 0 "// &
                           "(grid-relative aniso_dir) — other modes are not "// &
                           "implemented and must not silently fall back to grid-i")
         has_error = .true.
      end if
   end subroutine validate_lateral_viscosity

   subroutine validate_meke_viscosity(cfg, has_error)
      !! Negative and positive MEKE viscosities.
      use rdb_ocean_lateral_mix, only: parse_lateral_closure, has_biharmonic_backstop, &
                                       harmonic_face_visc_active
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.
      integer :: lateral_closure_code

      if (trim(cfg%sim_type) /= "ocean") return

      lateral_closure_code = parse_lateral_closure(cfg%ocean%hvisc%lateral_closure)
      ! MEKE backscatter injects a NEGATIVE harmonic viscosity that
      ! amplifies grid-scale modes; only a POSITIVE biharmonic
      ! (nu_4 / smag_ah / leith_biharm) can dissipate them.  Abort if
      ! backscatter is on without a biharmonic backstop configured —
      ! the CFL floor bounds the growth rate, it does not make a
      ! negative harmonic operator stable on its own.
      if (cfg%ocean%meke%backscatter .and. &
          .not. has_biharmonic_backstop(cfg%ocean%hvisc%nu_4, &
                                        cfg%ocean%hvisc%smag_ah, &
                                        cfg%ocean%hvisc%smag_bi_const, &
                                        lateral_closure_code, &
                                        cfg%ocean%hvisc%c_leith_bi, &
                                        cfg%ocean%hvisc%nu_4_bg)) then
         call report_error("[ocean.meke] backscatter=true requires a "// &
                           "biharmonic backstop with a NON-ZERO coefficient "// &
                           "([ocean.hvisc] nu_4>0, or smag_ah=true with "// &
                           "smag_bi_const>0, or lateral_closure='leith_biharm' "// &
                           "with c_leith_bi>0 — or nu_4_bg>0 as a floor in "// &
                           "either flow-aware case) — the negative harmonic "// &
                           "backscatter is unstable without one")
         has_error = .true.
      end if
      ! `ku_visc_coeff` is MOM6's MEKE_VISCOSITY_COEFF_KU with MOM6's sign, but only its
      ! positive (added-viscosity) half: a negative value would subtract viscosity with
      ! `backscatter` off, bypassing the backstop guard above.  Backscatter goes through
      ! `backscatter = true` with `backscatter_visc_coeff_ku = -MEKE_VISCOSITY_COEFF_KU`.
      if (cfg%ocean%meke%ku_visc_coeff < 0.0_wp) then
         call report_error("[ocean.meke] ku_visc_coeff must be >= 0 (MOM6 "// &
                           "MEKE_VISCOSITY_COEFF_KU < 0 is backscatter: set backscatter=true "// &
                           "with backscatter_visc_coeff_ku = -MEKE_VISCOSITY_COEFF_KU)")
         has_error = .true.
      end if
      ! Both MEKE viscosities are filled by `meke_step` and edit the per-face harmonic
      ! viscosity, so each is silently inert without MEKE or without a face-viscosity path.
      if (cfg%ocean%meke%backscatter .or. cfg%ocean%meke%ku_visc_coeff > 0.0_wp) then
         if (.not. cfg%ocean%meke%enable) then
            call report_error("[ocean.meke] backscatter / ku_visc_coeff > 0 require "// &
                              "[ocean.meke] enable=true (meke_step fills their viscosity)")
            has_error = .true.
         end if
         if (.not. harmonic_face_visc_active(lateral_closure_code, &
                                             cfg%ocean%hvisc%kh_vel_scale_live, &
                                             cfg%ocean%hvisc%kh_sin_lat)) then
            call report_error("[ocean.meke] backscatter / ku_visc_coeff > 0 edit the "// &
                              "per-face harmonic viscosity, which the Laplacian reads only "// &
                              "with [ocean.hvisc] lateral_closure='leith' or 'smagorinsky', "// &
                              "kh_vel_scale_live > 0 or kh_sin_lat > 0")
            has_error = .true.
         end if
      end if
   end subroutine validate_meke_viscosity

   subroutine validate_coriolis(cfg, has_error)
      !! Potential-vorticity form, scheme and Coriolis bound.
      use rdb_coriolis_adv, only: parse_pv_variant, pv_variant_is_implemented, parse_pv_adv_scheme, &
                                  pv_adv_scheme_is_implemented, bound_coriolis_is_supported, &
                                  pv_adv_required_nghost
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      if (trim(cfg%sim_type) /= "ocean") return

      ! ---- PR-6 fail-loud dispatch pack ----
      ! Each of these string→enum / config→kernel seams previously
      ! accepted a value the schema (or a hand-written reader) advertised,
      ! then silently ran DIFFERENT physics than the name promised.  Each
      ! guard consumes a `pure` predicate next to its dispatcher and
      ! aborts once via `has_error` — same idiom as the lateral-closure
      ! guard above.  Every guard is inert on valid config (bit-identical).
      ! Coriolis form: a typo (→ PV_VARIANT_INVALID) or the
      ! reserved-but-unwired `al81` (→ PV_VARIANT_AL81) must NOT silently
      ! run enstrophy-only Sadourny — a different conservation law.
      if (.not. pv_variant_is_implemented( &
          parse_pv_variant(cfg%ocean%coriolis%form))) then
         call report_error("[ocean.coriolis] form = '"// &
                           trim(cfg%ocean%coriolis%form)//"' is not implemented — "// &
                           "must be 'sadourny', 'sadourny_hk' or 'sadourny_energy' "// &
                           "('al81' is reserved but its Arakawa-Lamb kernel is not "// &
                           "yet wired)")
         has_error = .true.
      end if
      ! PV face-interpolation scheme: a typo (→ PV_ADV_INVALID) must not
      ! silently fall back to centred.
      if (.not. pv_adv_scheme_is_implemented( &
          parse_pv_adv_scheme(cfg%ocean%coriolis%pv_adv_scheme))) then
         call report_error("[ocean.coriolis] pv_adv_scheme = '"// &
                           trim(cfg%ocean%coriolis%pv_adv_scheme)//"' is not recognised — "// &
                           "must be 'centered', 'weno3', 'weno5' or 'weno7'")
         has_error = .true.
      end if
      ! weno5/weno7 (stencil radius 3/4) need a halo of radius + 1 = 4/5
      ! (at radius alone a decomposed run is not bit-identical to one rank;
      ! see `pv_adv_required_nghost`) — fail-loud, mirroring the
      ! tracer-WENO ladder's per-rung nghost gate.
      if (cfg%nghost < pv_adv_required_nghost( &
          parse_pv_adv_scheme(cfg%ocean%coriolis%pv_adv_scheme))) then
         call report_error("[ocean.coriolis] pv_adv_scheme='"// &
                           trim(cfg%ocean%coriolis%pv_adv_scheme)//"' requires nghost >= "// &
                           to_string(pv_adv_required_nghost( &
                                     parse_pv_adv_scheme(cfg%ocean%coriolis%pv_adv_scheme)))// &
                           " but nghost = "//to_string(cfg%nghost))
         has_error = .true.
      end if
      ! WENO PV reconstruction is wired only into the Sadourny enstrophy
      ! path; pairing it with the hk/energy forms would silently run the
      ! centred interpolation those kernels hard-code.
      if (trim(cfg%ocean%coriolis%pv_adv_scheme) /= "centered" .and. &
          trim(cfg%ocean%coriolis%form) /= "sadourny") then
         call report_error("[ocean.coriolis] pv_adv_scheme='"// &
                           trim(cfg%ocean%coriolis%pv_adv_scheme)// &
                           "' is only wired into form='sadourny'; got form='"// &
                           trim(cfg%ocean%coriolis%form)//"'")
         has_error = .true.
      end if
      ! Mass-consistent CorAdCalc (use_state_fluxes): only the
      ! sadourny_energy transport form consumes uh/vh, and only the
      ! mom6 corrector has a predictor continuity solve to be
      ! consistent WITH — any other combination would silently run
      ! the recompute path while the input promised otherwise.
      if (cfg%ocean%coriolis%use_state_fluxes) then
         if (trim(cfg%ocean%coriolis%form) /= "sadourny_energy") then
            call report_error("[ocean.coriolis] use_state_fluxes requires "// &
                              "form='sadourny_energy' (the transport form is what "// &
                              "consumes uh/vh); got form='"// &
                              trim(cfg%ocean%coriolis%form)//"'")
            has_error = .true.
         end if
         if (trim(cfg%ocean%bt%split_scheme) /= "pred_corr") then
            call report_error("[ocean.coriolis] use_state_fluxes requires "// &
                              "[ocean.bt] split_scheme='pred_corr' (the corrector "// &
                              "consumes the predictor chain's fluxes); got "// &
                              "split_scheme='"//trim(cfg%ocean%bt%split_scheme)//"'")
            has_error = .true.
         end if
      end if
      ! BOUND_CORIOLIS clamps the Coriolis term into the (f+ζ)·v
      ! velocity-form range.  Defined for the energy form and for the
      ! enstrophy form with centred PV interpolation; refused for
      ! sadourny_hk and for WENO PV interpolation (see
      ! bound_coriolis_is_supported).  Silently ignoring it would be a
      ! positivity-request foot-gun, so fail loud.
      if (cfg%ocean%coriolis%bound_coriolis .and. .not. &
          bound_coriolis_is_supported( &
          parse_pv_variant(cfg%ocean%coriolis%form), &
          parse_pv_adv_scheme(cfg%ocean%coriolis%pv_adv_scheme))) then
         call report_error("[ocean.coriolis] bound_coriolis is implemented for "// &
                           "form='sadourny_energy' and for form='sadourny' with "// &
                           "pv_adv_scheme='centered' only; got form='"// &
                           trim(cfg%ocean%coriolis%form)//"', pv_adv_scheme='"// &
                           trim(cfg%ocean%coriolis%pv_adv_scheme)//"'")
         has_error = .true.
      end if
      ! corner_h="mom6_area" is wired into the energy impl's Pass 2 only
      ! (MOM6 shares the q construction across schemes, but Roundabout's
      ! enstrophy/hk are separate kernels — v1 covers the audit target).
      if (trim(cfg%ocean%coriolis%corner_h) == "mom6_area" .and. &
          trim(cfg%ocean%coriolis%form) /= "sadourny_energy") then
         call report_error("[ocean.coriolis] corner_h='mom6_area' is implemented for "// &
                           "form='sadourny_energy' only; got form='"// &
                           trim(cfg%ocean%coriolis%form)//"'")
         has_error = .true.
      end if
   end subroutine validate_coriolis

   subroutine validate_drag_pgf_mixing(cfg, has_error)
      !! Bottom drag, reduced gravity and inert closures.
      use rdb_ocean_bottom_drag, only: parse_bdrag_variant, bdrag_variant_is_implemented
      use rdb_ocean_lateral_mix, only: parse_lateral_closure, leith_biharm_is_inert
      use rdb_ocean_pressure_force, only: parse_opgf_variant, gprime_nz_is_supported
      use rdb_ocean_tidal_mixing, only: tidal_mixing_is_inert
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.
      integer :: lateral_closure_code

      if (trim(cfg%sim_type) /= "ocean") return

      lateral_closure_code = parse_lateral_closure(cfg%ocean%hvisc%lateral_closure)
      ! Bottom-drag form: linear (τ=ρ·r·u) and quadratic (τ=ρ·C_d·|u|·u)
      ! obey different physics; a typo must abort, not silently pick the
      ! quadratic default.
      if (.not. bdrag_variant_is_implemented( &
          parse_bdrag_variant(cfg%ocean%bdrag%form))) then
         call report_error("[ocean.bdrag] form = '"// &
                           trim(cfg%ocean%bdrag%form)//"' is not implemented — "// &
                           "must be 'linear'/'rayleigh' or 'quadratic'/'cd'")
         has_error = .true.
      end if
      ! gprime PGF is a 2-layer reduced-gravity form — it hard-writes
      ! ONLY the top+bottom layer, so nz/=2 silently zeros the PGF on the
      ! other layers.  Config-time check against nz_layers (not nz_ml).
      if (.not. gprime_nz_is_supported( &
          parse_opgf_variant(cfg%ocean%pgf%form), cfg%nz_layers)) then
         call report_error("[ocean.pgf] form = 'gprime' requires "// &
                           "[nonhydrostatic] nz_layers = 2 (the reduced-gravity "// &
                           "form writes only the top + bottom layer; use "// &
                           "the default form='mont' for a general-nz PGF)")
         has_error = .true.
      end if
      ! Leith-biharmonic with c_leith_bi<=0 is a provable no-op (ν₄ is
      ! linear in c_leith_bi) — the user asked for biharmonic dissipation
      ! and got none.  Promoted from a configure-time warning to an abort.
      if (leith_biharm_is_inert(lateral_closure_code, cfg%ocean%hvisc%c_leith_bi)) then
         call report_error("[ocean.hvisc] lateral_closure='leith_biharm' with "// &
                           "c_leith_bi <= 0 is inert (ν₄ is linear in c_leith_bi) — "// &
                           "set c_leith_bi > 0 or choose a different closure")
         has_error = .true.
      end if
      ! Tidal mixing enabled with no energy source (e_uniform<=0 and
      ! e_compute off) makes Kd ≡ 0 — the whole flux sweep runs for
      ! nothing.
      if (tidal_mixing_is_inert(cfg%ocean%tidal_mixing%enable, &
                                cfg%ocean%tidal_mixing%e_uniform, &
                                cfg%ocean%tidal_mixing%e_compute)) then
         call report_error("[ocean.tidal_mixing] enable=true with e_uniform <= 0 "// &
                           "and e_compute=false supplies no energy — Kd is "// &
                           "identically zero; set e_uniform > 0 or e_compute=true")
         has_error = .true.
      end if
   end subroutine validate_drag_pgf_mixing

   subroutine validate_ocean_edges(cfg, has_error)
      !! Ocean edge strings and the y-periodic grid.
      use rdb_ocean_boundary_types, only: ocean_bc_type_from_string, OBC_PERIODIC, OBC_INVALID
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      if (trim(cfg%sim_type) /= "ocean") return

      ! OBC edge strings bypass the schema (external group), so a typo
      ! silently closed the boundary to a wall.  Reject INVALID per edge,
      ! naming which edge (the guard runs before configure_ocean_bc, so an
      ! invalid tag never reaches the setup path).
      if (ocean_bc_type_from_string(cfg%ocean%bc%west) == OBC_INVALID) then
         call report_error("[ocean.bc] west = '"//trim(cfg%ocean%bc%west)// &
                           "' is not a recognised boundary type (wall/open/tidal/"// &
                           "nested/inflow/discharge/clamped/sponge/chapman/periodic/"// &
                           "tripolar_fold)")
         has_error = .true.
      end if
      if (ocean_bc_type_from_string(cfg%ocean%bc%east) == OBC_INVALID) then
         call report_error("[ocean.bc] east = '"//trim(cfg%ocean%bc%east)// &
                           "' is not a recognised boundary type")
         has_error = .true.
      end if
      if (ocean_bc_type_from_string(cfg%ocean%bc%south) == OBC_INVALID) then
         call report_error("[ocean.bc] south = '"//trim(cfg%ocean%bc%south)// &
                           "' is not a recognised boundary type")
         has_error = .true.
      end if
      if (ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_INVALID) then
         call report_error("[ocean.bc] north = '"//trim(cfg%ocean%bc%north)// &
                           "' is not a recognised boundary type")
         has_error = .true.
      end if
      ! A y-periodic axis needs a y-UNIFORM grid.  The first and last
      ! corner rows of the domain are one and the same row under the wrap
      ! but are stored twice (`ng + 1`, `ng + ny + 1`), and nothing wraps
      ! the Coriolis parameter or the metrics across it: a beta plane has
      ! f(y_bottom) /= f(y_top), a lon-lat sector has rows of different
      ! length.  The two copies then compute different values for the
      ! seam face, which one is kept depends on how the domain is split,
      ! and a 1 x 2 split differs from one rank by 1e-4 in u (measured).
      ! f is discontinuous across such a wrap anyway: not a well-posed
      ! configuration.  Periodic x is unaffected (nothing varies in x).
      if (ocean_bc_type_from_string(cfg%ocean%bc%south) == OBC_PERIODIC .or. &
          ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_PERIODIC) then
         if (cfg%ocean%topo%coriolis_beta /= 0.0_wp .or. &
             trim(cfg%ocean%grid%grid_config) /= "cartesian") then
            call report_error("[ocean.bc] south/north = 'periodic' needs a "// &
                              "y-uniform grid: grid_config = 'cartesian' and "// &
                              "[ocean.topo] coriolis_beta = 0 (an f-plane).  "// &
                              "A beta plane or a lon-lat / supergrid sector has "// &
                              "f and metrics that differ between the south and "// &
                              "north edge, which the periodic wrap does not "// &
                              "reconcile, so the seam row is not well defined "// &
                              "(and a decomposed run would differ from one rank).")
            has_error = .true.
         end if
      end if

      ! Along-coordinate tracer Laplacian (`[ocean.hdiff] kappa_h`):
      ! the explicit forward-Euler stability bound
      ! kappa_h*dt_therm*(1/dx^2+1/dy^2) <= 0.5 used to be checked HERE
      ! with the nominal `cfg%dx`/`cfg%dy` — broken on non-Cartesian
      ! grids (DEGREES there, not metres) and blind to the true minimum
      ! cell even on Cartesian.  MOVED to `ocean_stability_audit`
      ! (`rdb_ocean_stability_audit.F90`), which runs AFTER the real
      ! per-cell `ocean_metrics_t` arrays are built and works on every
      ! grid type.  See that module's docstring, or
      ! docs/CAPABILITIES_AND_LIMITATIONS.md, for the full check list.
   end subroutine validate_ocean_edges

   subroutine validate_barotropic(cfg, has_error)
      !! Implicit vertical diffusion and the barotropic coupling knobs.
      use rdb_constants, only: VCOORD_EULERIAN_Z
      use rdb_ocean_pressure_force, only: parse_opgf_variant, OPGF_VARIANT_FV_MOM6
      use rdb_vcoord, only: parse_vcoord_type
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! ---- Implicit vdiff stress/drag folding (mutual exclusions) ----
      ! `implicit_drag` (fold into the vdiff bed diagonal) is mutually
      ! exclusive with the legacy `[ocean.bdrag] implicit` split-apply
      ! path (both would damp the bed velocity ⇒ double drag), and the
      ! bed-only fold cannot represent HBBL-distributed drag (`hbbl > 0`)
      ! — that needs a per-layer rate (follow-up PR).  Fail loud.  (Not a
      ! `k = 1` problem: the fold and the HBBL band both start at the
      ! face's first live layer `k_bot_u/v`; what is missing is a 3-D
      ! `lambda_bot` the vdiff interior rows can add to their diagonal.)
      if (cfg%ocean%vdiff%implicit_drag .and. cfg%ocean%bdrag%implicit) then
         call report_error("ocean_vdiff implicit_drag is mutually exclusive with "// &
                           "ocean_bdrag implicit (split-apply): set only one")
         has_error = .true.
      end if
      if (cfg%ocean%vdiff%implicit_drag .and. cfg%ocean%bdrag%hbbl > 0.0_wp &
          .and. .not. bbl_glue_is_effective(cfg)) then
         ! Exempt only while the glue is EFFECTIVE (it carries the band):
         ! a requested glue that setup turns off (no drag coefficient)
         ! would otherwise leave the unsupported fold + band running.
         call report_error("ocean_vdiff implicit_drag does not yet support "// &
                           "HBBL-distributed drag (ocean_bdrag hbbl > 0); use the "// &
                           "split-apply path (ocean_bdrag implicit) for HBBL, or "// &
                           "bbl_glue with a nonzero bottom drag (quadratic cd > 0, "// &
                           "or linear r > 0 with bg_vel > 0)")
         has_error = .true.
      end if
      ! `implicit_top_drag` is the `k = nz` twin of the rule above, plus
      ! one of its own: the surface row is the row the WIND stress owns
      ! as a Neumann RHS, so the fold both adds a diagonal term and
      ! masks that RHS off on the faces the ice covers.  That is only
      ! meaningful with a top drag configured.
      if (cfg%ocean%vdiff%implicit_top_drag) then
         if (.not. cfg%ocean%tdrag%enable) then
            call report_error("[ocean.vdiff] implicit_top_drag=true requires "// &
                              "[ocean.tdrag] enable=true  The fold consumes the "// &
                              "top-drag slot's lambda_top_u/v and its face cover "// &
                              "masks; with the slot disabled those are placeholder "// &
                              "arrays and the knob would silently do nothing except "// &
                              "look like a top drag was configured.")
            has_error = .true.
         end if
         if (cfg%ocean%tdrag%implicit) then
            call report_error("[ocean.vdiff] implicit_top_drag is mutually "// &
                              "exclusive with [ocean.tdrag] implicit: both damp "// &
                              "the top layer, so running both is a DOUBLE COUNT, not "// &
                              "a stronger drag.  Pick one — the vdiff fold if the "// &
                              "column also has real vertical viscosity to couple "// &
                              "against, the in-kernel backward-Euler form otherwise.")
            has_error = .true.
         end if
         if (cfg%ocean%tdrag%htbl > 0.0_wp) then
            call report_error("[ocean.vdiff] implicit_top_drag does not support "// &
                              "the HTBL-distributed top drag ([ocean.tdrag] htbl "// &
                              "> 0): the fold is a SINGLE k = nz Rayleigh rate on the "// &
                              "diagonal and cannot represent a band spread over "// &
                              "several layers (the mirror of the implicit_drag/HBBL "// &
                              "restriction).  Use [ocean.tdrag] implicit for a "// &
                              "distributed top drag.")
            has_error = .true.
         end if
      end if
      ! `bbl_glue` (MOM6 BOTTOMDRAGLAW) needs the height-above-bed stack
      ! that only the hvel_mom6 path accumulates.  It composes with every
      ! drag form and fold: its piston IS the bed sink (the explicit apply,
      ! the `[ocean.bdrag] implicit` split-apply and the `implicit_drag`
      ! fold are all skipped on the layers; the explicit tendency still
      ! feeds the barotropic F_slow, as under `implicit_drag`), which is
      ! also why `implicit_drag` + `hbbl > 0` is accepted under it.
      if (cfg%ocean%vdiff%bbl_glue) then
         if (.not. cfg%ocean%vdiff%hvel_mom6) then
            call report_error("ocean_vdiff bbl_glue requires hvel_mom6=true — the "// &
                              "botfn glue reads the height-above-bed stack that only "// &
                              "the hvel_mom6 face-thickness build accumulates")
            has_error = .true.
         end if
      end if
      ! `implicit_stress` injects the wind stress at the surface row (k=nz)
      ! only — it cannot represent the DIRECT_STRESS distribution of stress
      ! over the top `hmix_stress` metres (`vmix%direct_stress`).  Enabling
      ! both would silently drop the distribution (the fold wins).  Symmetric
      ! to the implicit_drag/HBBL guard above.  Fail loud.
      if (cfg%ocean%vdiff%implicit_stress .and. cfg%ocean%vmix%direct_stress) then
         call report_error("ocean_vdiff implicit_stress is incompatible with "// &
                           "distributed wind stress (ocean_vmix direct_stress): the "// &
                           "surface-row fold cannot spread stress over hmix_stress")
         has_error = .true.
      end if

      ! RETIRED `correction_h_weighted`: the h-weighted barotropic-
      ! correction fold is not energy-conserving on any column whose
      ! (open) layers differ in thickness — which is every column of a
      ! stretched z_fixed stack — and MOM6 has no such fold.  Refused,
      ! never silently ignored, so an input that relied on it learns
      ! that its answer changes.  See `apply_bt_correction`.
      if (cfg%ocean%bt%correction_h_weighted) then
         ! Pushed to the error ring as well as logged, so a C/Python
         ! caller (and `test_ocean_bt_correction_weight`) reads the
         ! specific reason, not only the generic validation rollup.
         block
            character(len=*), parameter :: msg = &
                                           "[ocean.bt] correction_h_weighted is RETIRED: the h-weighted "// &
                                           "barotropic-correction fold was energy-non-conserving (beyond the "// &
                                           "barotropic KE change it adds a positive source 0.5*D^2*H*(kappa-1), "// &
                                           "kappa = sum(h^3)sum(h)/sum(h^2)^2 >= 1, plus a shear feedback that grew "// &
                                           "stretched z_fixed runs non-finite). MOM6 has no h-weighted fold; the "// &
                                           "uniform fold is the default and MOM6's own one (accel_layer_u applies "// &
                                           "the BT acceleration uniformly). For drag-aware damping use "// &
                                           "visc_rem_chain=true (with [ocean.vdiff] implicit_drag or "// &
                                           "bbl_glue) -- it does NOT re-weight this fold (correction_visc_rem, "// &
                                           "the knob that used to, is itself retired), it feeds visc_rem into "// &
                                           "bt_rem/av_rem instead. Else delete the key."
            call error_ring_push(msg)
            call report_error(msg)
         end block
         has_error = .true.
      end if
      ! Without `implicit_drag` or `bbl_glue`, the viscous operator cannot
      ! remove a uniform acceleration: `visc_rem` is 1 and each consumer
      ! reduces to its unweighted form. This is valid but inert, so warn.
      ! The producer runs whenever any remnant consumer is enabled.
      if (ocean_bt_visc_rem_producer_on(cfg) .and. .not. &
          (cfg%ocean%vdiff%implicit_drag .or. cfg%ocean%vdiff%bbl_glue)) then
         call logger%warning("[ocean.bt] forcing_visc_rem/renorm_visc_rem/"// &
                             "bt_rem_from_visc_rem/visc_rem_chain is on but neither "// &
                             "[ocean.vdiff] implicit_drag nor bbl_glue is: the vdiff "// &
                             "operator then carries no drag, so visc_rem = 1 identically "// &
                             "and every consumer is a no-op")
      end if
      ! The bc-PGF correction needs `pgf%e_face`, which only FV_MOM6
      ! populates. Other forms are surface-relative or use a reduced
      ! fast-mode gravity, so their pressure response is incompatible.
      if (cfg%ocean%bt%correction_bc_pgf .and. &
          parse_opgf_variant(cfg%ocean%pgf%form) /= OPGF_VARIANT_FV_MOM6) then
         call report_error("[ocean.bt] correction_bc_pgf=true requires "// &
                           "[ocean.pgf] form='fv_mom6' (got '"// &
                           trim(adjustl(cfg%ocean%pgf%form))//"'). compute_pbce "// &
                           "builds the per-layer pressure response from the FV_MOM6 "// &
                           "interface-height stack (pgf%e_face), which no other PGF "// &
                           "form fills.")
         has_error = .true.
      end if
      ! pred_corr (SPEC S4) envelope: any ALE / Lagrangian-within-step vcoord (lagrangian, sigma,
      ! zstar, zsigma, zstar_sigma, zstar_full), as in MOM6: the pc corrector flows into the
      ! thermo-cadence ALE remap. The LEGACY pure Eulerian-z path stays refused: its per-stage
      ! vertical advection and BT-fold h-rescale would double-apply eta inside the loop (untested).
      if (trim(cfg%ocean%bt%split_scheme) == "pred_corr") then
         if (parse_vcoord_type(cfg%vcoord_type, &
                               default_code=VCOORD_EULERIAN_Z) == VCOORD_EULERIAN_Z) then
            call report_error("[ocean.bt] split_scheme='pred_corr' requires an ALE "// &
                              "vertical coordinate (lagrangian/sigma/zstar/zsigma/"// &
                              "zstar_sigma/zstar_full) — the legacy 'eulerian_z' "// &
                              "per-stage vertical-advection + h-rescale path is not "// &
                              "wired through the restructured pc loop; got '"// &
                              trim(cfg%vcoord_type)//"'. pred_corr is the DEFAULT, so "// &
                              "set split_scheme='ssp_rk2' to keep this configuration.")
            has_error = .true.
         end if
         ! z-level closed faces need their SOLID WALLS to be walls. With `mask_wall_velocity =
         ! .false.` a wall face keeps a free per-layer velocity carrying no mass, and under
         ! pred_corr nothing restores its baroclinic part (the renormaliser never writes `u_av`
         ! there), so it integrates its neighbour's Coriolis without bound. Reproduced on the
         ! rotating ledge basin (`tests/test_ocean_zfixed_cor_ref.F90`): masked walls stay bounded,
         ! unmasked ones grow. The mask is the DEFAULT; refused rather than silently overridden.
         if (cfg%zfixed_closed_faces .and. .not. cfg%ocean%bc%mask_wall_velocity) then
            call report_error("[ocean.bt] split_scheme='pred_corr' with "// &
                              "[vcoord] zfixed_closed_faces=true requires "// &
                              "[ocean.bc] mask_wall_velocity=true (the default): "// &
                              "an unmasked solid-wall face carries a baroclinic layer "// &
                              "velocity that pred_corr's u_av-evaluated Coriolis never "// &
                              "rotates, so it grows without bound. Set "// &
                              "mask_wall_velocity=true, or split_scheme='ssp_rk2'.")
            has_error = .true.
         end if
      end if
      ! diabatic_first = .false. (thermo work after the tracer drain): the
      ! deferred tracer applies are single (per outer step) and weighted 1.0 in
      ! the console budget, which is the pred_corr convention; the real-mass
      ! cavity coupling is interleaved with the in-stage surface-flux apply.
      if (.not. cfg%ocean%vmix%diabatic_first .and. cfg%ocean%vmix%dt_therm_ratio > 1) then
         if (trim(cfg%ocean%bt%split_scheme) /= "pred_corr") then
            call report_error("[ocean.vmix] diabatic_first=false with dt_therm_ratio > 1 "// &
                              "requires split_scheme='pred_corr' (the deferred thermo applies "// &
                              "run once per outer step; the ssp_rk2 budget weight assumes two).")
            has_error = .true.
         end if
         if (cfg%ocean%cavity_melt%enable) then
            call report_error("[ocean.vmix] diabatic_first=false with dt_therm_ratio > 1 "// &
                              "is not supported with [ocean.cavity_melt] enable (the cavity "// &
                              "mass step is coupled to the in-stage surface-flux apply).")
            has_error = .true.
         end if
      end if
      ! Retired: MOM6 applies barotropic acceleration uniformly across
      ! layers. Supported remnant-weighted corrections are handled by
      ! `renorm_visc_rem` and `rescale_strong_drag`.
      if (cfg%ocean%vdiff%accel_visc_rem) then
         block
            character(len=*), parameter :: msg = &
                                           "[ocean.vdiff] accel_visc_rem is RETIRED: PR-3's audit found no "// &
                                           "MOM6 state-update equivalent -- MOM6's btstep_layer_accel applies "// &
                                           "the depth-mean barotropic acceleration uniformly across every "// &
                                           "layer, with no visc_rem weight. The real MOM6 mechanisms that "// &
                                           "multiply a velocity correction by visc_rem are "// &
                                           "[ocean.bt] renorm_visc_rem (continuity u_cor = u + du*visc_rem) "// &
                                           "and rescale_strong_drag. Use one of those, or delete the key."
            call error_ring_push(msg)
            call report_error(msg)
         end block
         has_error = .true.
      end if
      ! RETIRED `correction_visc_rem`: MOM6's `accel_layer_u` applies the BT correction unweighted,
      ! and the glue's implicit friction then distributes it once. This path applies
      ! `apply_bt_correction` BEFORE that friction and weights it by `visc_rem_k/⟨visc_rem⟩_h`: a
      ! second, unbounded-ratio damping that concentrates the correction into the least-damped
      ! layers. Under D1 this fold has no standalone input path; refused, never silently ignored.
      ! The kernel's `use_visc_rem` dispatch and its unit tests
      ! (`tests/test_ocean_bt_correction_weight.F90`) are untouched: they call it with a raw
      ! logical, not through `cfg`.
      if (cfg%ocean%bt%correction_visc_rem) then
         block
            character(len=*), parameter :: msg = &
                                           "[ocean.bt] correction_visc_rem is RETIRED: MOM6's accel_layer_u "// &
                                           "applies the barotropic acceleration UNIFORMLY across every layer, "// &
                                           "before vertvisc distributes it via "// &
                                           "the SAME implicit friction the glue uses -- this fold re-weights it "// &
                                           "a second time by visc_rem/<visc_rem>_h, an unbounded ratio that "// &
                                           "NaNs the 1-degree Southern Ocean z* open-step case under bbl_glue "// &
                                           "at step ~40. Use visc_rem_chain (producer + bt_rem_from_av_rem + "// &
                                           "wt_u forcing + renorm_visc_rem, uniform BT-correction fold) instead, "// &
                                           "or delete the key."
            call error_ring_push(msg)
            call report_error(msg)
         end block
         has_error = .true.
      end if
      ! D2: `substep_drag`'s linear piston and the visc_rem chain both put
      ! bed drag into bt_rem — composing them double-counts it (once via
      ! the glue/implicit_drag fold inside visc_rem, once via the piston).
      if (ocean_bt_rem_from_visc_rem_on(cfg) .and. cfg%ocean%bt%substep_drag) then
         call report_error("[ocean.bt] bt_rem_from_visc_rem=true (or "// &
                           "visc_rem_chain=true) is mutually exclusive with "// &
                           "substep_drag=true (bed drag would be double-counted: once "// &
                           "inside the visc_rem producer via the bbl_glue/implicit_drag "// &
                           "fold, once again via the linear piston law)")
         has_error = .true.
      end if
      ! D3: BT_STRONG_DRAG / RESCALE_STRONG_DRAG are refinements OF the
      ! av_rem chain, not independent knobs.
      if (cfg%ocean%bt%strong_drag .and. .not. ocean_bt_rem_from_visc_rem_on(cfg)) then
         call report_error("[ocean.bt] strong_drag=true requires "// &
                           "bt_rem_from_visc_rem=true (or visc_rem_chain=true) — "// &
                           "the rational-approximation bt_rem form is only defined in "// &
                           "terms of av_rem")
         has_error = .true.
      end if
      if (cfg%ocean%bt%rescale_strong_drag .and. .not. cfg%ocean%bt%strong_drag) then
         call report_error("[ocean.bt] rescale_strong_drag=true requires "// &
                           "strong_drag=true — the rescale corrects for the rational "// &
                           "form's bt_rem**n_inner /= av_rem gap, which the plain power "// &
                           "form does not have")
         has_error = .true.
      end if
      if (substep_drag_ignores_bdrag_form(cfg)) then
         call logger%warning("[ocean.bt] substep_drag=true with "// &
                             "[ocean.bdrag] form='"// &
                             trim(adjustl(cfg%ocean%bdrag%form))//"': the "// &
                             "barotropic substep damping is built from the "// &
                             "LINEAR coefficient [ocean.bdrag] r (times hbbl) "// &
                             "only, so it does NOT follow this bottom drag — "// &
                             "with r = 0 (the default) substep_drag is a no-op, "// &
                             "otherwise it damps the barotropic mode with a "// &
                             "linear drag the slow step never applies.  Use "// &
                             "form='linear', or drop substep_drag")
      end if
   end subroutine validate_barotropic

   subroutine validate_vmix_tide(cfg, has_error)
      !! Equilibrium tide and background vertical mixing.
      use rdb_ocean_vmix, only: parse_vmix_interior_closure, VMIX_INTERIOR_NONE, &
                                bkgnd_henyey_conflicts_profile
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! Equilibrium tide (C1) requires lat/lon — meaningless on a
      ! cartesian grid (geolatT/geolonT stay 0).  Fail loud rather than
      ! silently forcing a flat basin.
      if (cfg%ocean%tides%enable .and. &
          trim(cfg%ocean%grid%grid_config) == "cartesian") then
         call report_error("[ocean.tides]: enable=true requires a "// &
                           "non-cartesian grid_config (spherical/tripolar/"// &
                           "supergrid) — the equilibrium tide needs lat/lon")
         has_error = .true.
      end if
      if (cfg%ocean%tides%enable .and. len_trim(cfg%ocean%tides%constituents) == 0) then
         call report_error("[ocean.tides]: enable=true but constituents "// &
                           "list is empty")
         has_error = .true.
      end if

      ! Interior closure selector: unknown/reserved spellings fail loud, and
      ! "none" selects inside the closure pipeline so it needs use_closure.
      if (parse_vmix_interior_closure(trim(cfg%ocean%vmix%interior_closure)) < 0) then
         call report_error("[ocean.vmix] interior_closure='"// &
                           trim(cfg%ocean%vmix%interior_closure)// &
                           "' not recognised; valid: pp81, none (large94/cvmix are reserved)")
         has_error = .true.
      else if (parse_vmix_interior_closure(trim(cfg%ocean%vmix%interior_closure)) == &
               VMIX_INTERIOR_NONE .and. .not. cfg%ocean%vmix%use_closure) then
         call report_error("[ocean.vmix] interior_closure='none' requires "// &
                           "use_closure=true")
         has_error = .true.
      end if

      ! C7 Henyey latitude factor: copy of the equilibrium-tide cartesian
      ! guard above.  `geolatT` is identically zero on a cartesian grid (only
      ! the spherical/supergrid/tripolar fills populate it), so EVERY column
      ! would take the equatorial factor L(0 deg) = 0 and the background
      ! would collapse to a uniform `bkgnd_kd_min` everywhere while the
      ! console cheerfully logged "Henyey IGW latitude factor ON".  The
      ! `kd_min` floor makes that less catastrophic than the unfloored
      ! zeroing it used to be, but it is still a latitude parameterisation
      ! on a grid with no meaningful latitude — strictly worse than leaving
      ! the knob off, so refuse at configure.
      if (cfg%ocean%vmix%bkgnd_henyey .and. &
          trim(cfg%ocean%grid%grid_config) == "cartesian") then
         call report_error("[ocean.vmix] bkgnd_henyey=true requires a "// &
                           "non-cartesian [ocean.grid] grid_config (spherical/"// &
                           "tripolar/supergrid) — geolatT is meaningless on cartesian, "// &
                           "so every column would take the equatorial L(0 deg)=0 and "// &
                           "the background would flatten to a uniform bkgnd_kd_min")
         has_error = .true.
      end if
      ! `bkgnd_prandtl`: -1 (the exact sentinel) is off, > 0 is the ratio.  The
      ! half-open range (-1, 0] used to mean "zero momentum floor under
      ! Bryan-Lewis" and would now silently resolve to 1 -- refuse it.
      if (cfg%ocean%vmix%bkgnd_prandtl /= -1.0_wp .and. &
          cfg%ocean%vmix%bkgnd_prandtl <= 0.0_wp) then
         call report_error("[ocean.vmix] bkgnd_prandtl = "// &
                           to_string(cfg%ocean%vmix%bkgnd_prandtl)// &
                           " is not legal: use -1 (off) or a positive Prandtl number")
         has_error = .true.
      end if
      ! Bryan-Lewis and Henyey are MUTUALLY EXCLUSIVE background schemes,
      ! matching the reference code, which FATALs when a second background
      ! scheme is selected.  Henyey scales the SCALAR background; letting it
      ! also multiply the Bryan-Lewis deep asymptote would suppress abyssal /
      ! internal-tide mixing at the equator, which is not what the Henyey
      ! scaling describes.
      if (bkgnd_henyey_conflicts_profile(cfg%ocean%vmix%bkgnd_henyey, &
                                         cfg%ocean%vmix%bkgnd_profile)) then
         call report_error("[ocean.vmix] bkgnd_henyey and bkgnd_profile are "// &
                           "mutually exclusive background schemes — pick ONE "// &
                           "(Bryan-Lewis depth profile, or the Henyey latitude "// &
                           "factor on the scalar background)")
         has_error = .true.
      end if
   end subroutine validate_vmix_tide

   subroutine validate_surface_pressure(cfg, has_error)
      !! Surface-pressure loading, sea-ice load and rigid ice.
      use rdb_ice_config, only: ice_scheme_is_cice
      use rdb_ocean_surface_flux, only: parse_surface_freshwater, SURF_FW_MASS
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! Surface-pressure loading / inverse barometer (PR-17).  The seam it
      ! folds into (`eta_forcing`) lives in the barotropic substep, so the
      ! feature is split-solver only; the `p_surf` field it reads is
      ! allocated only with the PR-12 component set.  Every violation fails
      ! loud rather than silently reading an unallocated array (a silent
      ! stale device read on the mem:separate GPU build).
      if (cfg%ocean%psurf%enable) then
         if (.not. cfg%ocean%forcing%enable_components) then
            call report_error("[ocean.psurf] enable=true requires "// &
                              "[ocean.forcing] enable_components=true "// &
                              "(p_surf is allocated only with the component set)")
            has_error = .true.
         end if
         if (cfg%ocean%bt%n_inner < 1 .and. .not. bt_split_derived(cfg%ocean%bt)) then
            call report_error("[ocean.psurf] enable=true requires the "// &
                              "split-explicit solver ([ocean.bt] n_inner >= 1 "// &
                              "or auto_n_inner=true) — the eta_forcing seam "// &
                              "lives in the barotropic substep")
            has_error = .true.
         end if
         ! A UNIFORM surface pressure has no gradient => provably inert
         ! (gauge invariance).  A user enabling p_surf with only a uniform
         ! constant and no file/override path gets nothing — say so rather
         ! than repeat the [ocean.tidal_mixing] e_uniform silent-no-op.
         if (cfg%ocean%psurf%p_surf_const /= 0.0_wp) then
            if (cfg%ocean%psurf%in_eos) then
               ! With in_eos the gauge argument does NOT apply to the EOS:
               ! it is nonlinear in pressure, so a spatially UNIFORM load
               ! still changes the IN-SITU densities it reaches.  Say so
               ! instead of the (then wrong) "provably inert" warning.
               call logger%info("[ocean.psurf] in_eos=true: a uniform "// &
                                "p_surf_const is inert on the barotropic seam "// &
                                "(only grad(p_surf) is physical there) but NOT "// &
                                "in the IN-SITU EOS pressure — it compresses "// &
                                "the water. The potential density ms%rho_layer "// &
                                "is unaffected either way (uniform p_ref).")
            else
               call logger%warning("[ocean.psurf] enable=true with a uniform "// &
                                   "p_surf_const and no file/override path: only "// &
                                   "grad(p_surf) is physical, so a spatially "// &
                                   "constant load is inert (gauge invariance). "// &
                                   "File-driven p_surf lands in PR-14/PR-15.")
            end if
         end if
      end if
      ! Sea-ice mass loading of the surface pressure.  It owns `sf%p_surf`'s ice part, so it
      ! needs the seam (`enable`), the CICE-port ice that supplies the volumes, and real
      ! fresh-water mass: under "none"/"virtual" no water leaves the ocean when ice grows, so
      ! the load would depress the sea surface under the ice with nothing to balance it.
      if (cfg%ocean%psurf%ice_load) then
         if (.not. cfg%ocean%psurf%enable) then
            call report_error("[ocean.psurf] ice_load=true requires enable=true "// &
                              "(the load rides the eta_forcing seam)")
            has_error = .true.
         end if
         if (.not. (cfg%ocean%ice%enable .and. ice_scheme_is_cice(cfg))) then
            call report_error("[ocean.psurf] ice_load=true requires sea ice with "// &
                              "[ocean.ice] scheme='cice' (the CICE-port aggregates supply "// &
                              "the ice and snow volumes)")
            has_error = .true.
         end if
         if (parse_surface_freshwater(cfg%ocean%forcing%freshwater) /= SURF_FW_MASS) then
            call report_error("[ocean.psurf] ice_load=true requires "// &
                              "[ocean.forcing] freshwater='mass': without real fresh-water "// &
                              "mass the growing ice takes no water from the ocean, so its "// &
                              "weight would depress the sea surface under the ice for nothing.")
            has_error = .true.
         end if
      end if
      ! Open edges under a load: the exterior sea level follows the load at the edge.
      block
         character(len=16) :: ps_edge(4)
         logical :: ps_open, ps_other
         ps_edge = [character(len=16) :: adjustl(cfg%ocean%bc%west), adjustl(cfg%ocean%bc%east), &
                    adjustl(cfg%ocean%bc%south), adjustl(cfg%ocean%bc%north)]
         ps_open = any(ps_edge == "open") .or. any(ps_edge == "tidal")
         ps_other = any(ps_edge == "chapman") .or. any(ps_edge == "nested")
         if (cfg%ocean%psurf%obc_inverse_barometer) then
            if (.not. cfg%ocean%psurf%enable) then
               call report_error("[ocean.psurf] obc_inverse_barometer=true requires enable=true")
               has_error = .true.
            end if
            if (.not. (cfg%ocean%psurf%ice_load .or. cfg%ocean%psurf%atm_load)) then
               call report_error("[ocean.psurf] obc_inverse_barometer=true requires ice_load or atm_load "// &
                                 "(a uniform pressure moves no water: it would be silently inert)")
               has_error = .true.
            end if
            if (.not. (cfg%ocean%psurf%obc_p_ref >= 0.0_wp)) then
               call report_error("[ocean.psurf] obc_p_ref must be >= 0")
               has_error = .true.
            end if
            if (.not. ps_open) then
               call report_error("[ocean.psurf] obc_inverse_barometer=true requires an 'open' or 'tidal' edge "// &
                                 "(it would be silently inert)")
               has_error = .true.
            end if
            if (cfg%ocean%tides%enable) then
               call report_error("[ocean.psurf] obc_inverse_barometer=true is not supported with [ocean.tides] "// &
                                 "enable (the equilibrium tide shares the seam the edge reads)")
               has_error = .true.
            end if
            if (cfg%ocean%wetdry%enable) then
               call report_error("[ocean.psurf] obc_inverse_barometer=true is not supported with [ocean.wetdry] "// &
                                 "enable (unproven in the wet/dry fast loop)")
               has_error = .true.
            end if
            if (ps_other) then
               call report_error("[ocean.psurf] obc_inverse_barometer=true is not supported with 'chapman' or "// &
                                 "'nested' edges (it is built for the per-cell radiation of 'open' and 'tidal')")
               has_error = .true.
            end if
         else if (cfg%ocean%psurf%ice_load .and. ice_scheme_is_cice(cfg) .and. ps_other) then
            call report_error("[ocean.psurf] ice_load=true is not supported with 'chapman' or 'nested' edges "// &
                              "(no inverse barometer is built for them; use 'open' or 'tidal')")
            has_error = .true.
         else if (cfg%ocean%psurf%ice_load .and. ice_scheme_is_cice(cfg) .and. ps_open) then
            call report_error("[ocean.psurf] ice_load=true with an open edge needs obc_inverse_barometer=true: "// &
                              "the edge would pour water in under the weight of the ice")
            has_error = .true.
         end if
      end block
      ! The ocean of a larger model at the open edges.
      block
         character(len=5), parameter :: OD_EDGE(4) = [character(len=5) :: "west", "east", "south", "north"]
         character(len=16) :: od_bc(4)
         logical :: od_file(4), od_vel(4)
         real(wp) :: od_ext(4)
         integer :: od_k
         associate (od => cfg%ocean%obc_data, bcc => cfg%ocean%bc)
            od_bc = [character(len=16) :: adjustl(bcc%west), adjustl(bcc%east), adjustl(bcc%south), adjustl(bcc%north)]
            od_file = [len_trim(od%west_file), len_trim(od%east_file), len_trim(od%south_file), &
                       len_trim(od%north_file)] > 0
            od_vel = od_file .and. [len_trim(od%var_u), len_trim(od%var_u), len_trim(od%var_v), len_trim(od%var_v)] > 0
            od_ext = [bcc%west_ext_u, bcc%east_ext_u, bcc%south_ext_v, bcc%north_ext_v]
            do od_k = 1, 4
               if (.not. od_file(od_k)) cycle
               if (od_bc(od_k) /= "open" .and. od_bc(od_k) /= "tidal") then
                  call report_error("[ocean.obc_data] "//trim(OD_EDGE(od_k))//"_file needs [ocean.bc] "// &
                                    trim(OD_EDGE(od_k))//" = 'open' or 'tidal'")
                  has_error = .true.
               end if
               if (od_vel(od_k) .and. od_ext(od_k) /= 0.0_wp) then
                  call report_error("[ocean.obc_data] "//trim(OD_EDGE(od_k))//"_file has a velocity and [ocean.bc] "// &
                                    trim(OD_EDGE(od_k))//merge("_ext_u", "_ext_v", od_k <= 2)//" sets one too")
                  has_error = .true.
               end if
            end do
            if (any(od_file)) then
               if (len_trim(od%var_temp) + len_trim(od%var_salt) + len_trim(od%var_ssh) == 0 .and. &
                   any(od_file .and. .not. od_vel)) then
                  call report_error("[ocean.obc_data] every variable name is empty: nothing would be read")
                  has_error = .true.
               end if
               if (len_trim(od%var_depth) == 0 .and. &
                   (len_trim(od%var_temp) + len_trim(od%var_salt) > 0 .or. any(od_vel))) then
                  call report_error("[ocean.obc_data] var_depth is needed: temperature, salinity and velocity are "// &
                                    "on depth levels")
                  has_error = .true.
               end if
               if (od%time_mode == "cyclic" .and. .not. od%cycle_period > 0.0_wp) then
                  call report_error("[ocean.obc_data] time_mode='cyclic' needs cycle_period > 0")
                  has_error = .true.
               end if
               if (any(od_vel) .and. bcc%radiation_scheme == "orlanski" .and. .not. bcc%nudge_tau_in > 0.0_wp) then
                  call report_error("[ocean.obc_data] a velocity from a file with [ocean.bc] radiation_scheme="// &
                                    "'orlanski' needs nudge_tau_in > 0 (the time the layers that flow in take to it)")
                  has_error = .true.
               end if
               if (any(od_vel) .and. bcc%radiation_scheme /= "orlanski" .and. &
                   (bcc%nudge_tau_in > 0.0_wp .or. bcc%nudge_tau_out > 0.0_wp)) then
                  call report_error("[ocean.obc_data] a velocity from a file with [ocean.bc] nudge_tau_in/out needs "// &
                                    "radiation_scheme='orlanski' ('anomaly' takes the layers that flow in from the file)")
                  has_error = .true.
               end if
               if (bcc%res_lscale_in > 0.0_wp .or. bcc%res_lscale_out > 0.0_wp) then
                  call report_error("[ocean.obc_data] is not supported with [ocean.bc] res_lscale_in/out (the "// &
                                    "reservoirs relax to the constants)")
                  has_error = .true.
               end if
               if (cfg%ocean%wetdry%enable) then
                  call report_error("[ocean.obc_data] is not supported with [ocean.wetdry] enable (unproven in the "// &
                                    "wet/dry fast loop)")
                  has_error = .true.
               end if
               if (cfg%ocean%bt%bt_halo > 0) then
                  call report_error("[ocean.obc_data] is mutually exclusive with [ocean.bt] bt_halo > 0 (the "// &
                                    "wide-halo clones carry no copy of the edge data)")
                  has_error = .true.
               end if
               if (cfg%ocean%bt%inhalo_march) then
                  call report_error("[ocean.obc_data] is not supported with [ocean.bt] inhalo_march (unproven "// &
                                    "without the per-substep exchange)")
                  has_error = .true.
               end if
               if (od%ssh_offset /= 0.0_wp .and. len_trim(od%var_ssh) == 0) then
                  call report_error("[ocean.obc_data] ssh_offset without var_ssh would be silently inert")
                  has_error = .true.
               end if
            end if
         end associate
      end block
      ! Grounded ice: a per-cell cap on the load that reaches `p_surf`.
      if (.not. (cfg%ocean%psurf%ice_load_min_column >= 0.0_wp)) then
         call report_error("[ocean.psurf] ice_load_min_column must be >= 0")
         has_error = .true.
      else if (cfg%ocean%psurf%ice_load_min_column > 0.0_wp .and. .not. cfg%ocean%psurf%ice_load) then
         call report_error("[ocean.psurf] ice_load_min_column > 0 requires ice_load=true "// &
                           "(it caps the ice weight on the surface pressure)")
         has_error = .true.
      end if
      ! Rigid sea ice: a dynamic surface pressure inside the barotropic substeps, from the load mass
      ! `p_surf/g`.  It needs the seam (`enable`).  The wet/dry fast loop (Pass 1w) and the wide-halo
      ! march-in (`bt_halo > 0`, whose wide clones carry no copy of the coefficient) are unproven.
      if (cfg%ocean%psurf%rigid_ice) then
         if (.not. cfg%ocean%psurf%enable) then
            call report_error("[ocean.psurf] rigid_ice=true requires enable=true "// &
                              "(the load mass is p_surf/g)")
            has_error = .true.
         end if
         if (cfg%ocean%wetdry%enable) then
            call report_error("[ocean.psurf] rigid_ice=true is not supported with "// &
                              "[ocean.wetdry] enable (unproven in the wet/dry fast loop)")
            has_error = .true.
         end if
         if (cfg%ocean%bt%bt_halo > 0) then
            call report_error("[ocean.psurf] rigid_ice=true is mutually exclusive with "// &
                              "[ocean.bt] bt_halo > 0 (the wide-halo clones carry no copy of "// &
                              "the rigidity coefficient)")
            has_error = .true.
         end if
         if (.not. (cfg%ocean%psurf%rigid_ice_mass >= 0.0_wp)) then
            call report_error("[ocean.psurf] rigid_ice_mass must be >= 0")
            has_error = .true.
         end if
         if (.not. (cfg%ocean%psurf%rigid_ice_kv > 0.0_wp .and. cfg%ocean%psurf%rigid_ice_density > 0.0_wp &
                    .and. cfg%ocean%psurf%rigid_ice_length > 0.0_wp)) then
            call report_error("[ocean.psurf] rigid_ice_kv, rigid_ice_density and rigid_ice_length "// &
                              "must be > 0")
            has_error = .true.
         end if
         if (.not. (cfg%ocean%psurf%rigid_ice_const > 0.0_wp .and. cfg%ocean%psurf%rigid_ice_const <= 1.0_wp)) then
            call report_error("[ocean.psurf] rigid_ice_const must be in (0, 1] (a fraction of the "// &
                              "substep stability limit)")
            has_error = .true.
         end if
      end if
      ! The atmosphere's pressure joins `p_surf` only on request (`atm_load`): the bulk forcing's
      ! `psl` is the one writer of `p_surf_atm`, so without it the knob would add a uniform seed.
      if (cfg%ocean%psurf%atm_load) then
         if (.not. cfg%ocean%psurf%enable) then
            call report_error("[ocean.psurf] atm_load=true requires enable=true "// &
                              "(the load rides the eta_forcing seam)")
            has_error = .true.
         end if
         if (.not. cfg%ocean%bulk_flux%enable) then
            call report_error("[ocean.psurf] atm_load=true requires "// &
                              "[ocean.bulk_flux] enable=true: the bulk forcing's sea-level "// &
                              "pressure is the only writer of the atmospheric pressure field.")
            has_error = .true.
         end if
      end if
   end subroutine validate_surface_pressure

   subroutine validate_pgf_zinit(cfg, has_error)
      !! Kappa-shear balancing, in-EOS pressure, z initial state and PGF.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! ---- Kappa-shear load balancing: only on the cell-centred solve ----
      ! The balancing ships cell-centred columns; the vertex form (`at_vertex`) solves corner
      ! columns and never runs it, and the step-1 self-test's same-rank records path is skipped
      ! while it is on.  Either combination would be silently ignored, so refuse both.
      if (cfg%ocean%kshear%load_balance .and. cfg%ocean%kshear%at_vertex) then
         call report_error("[ocean.kappa_shear] load_balance=true is not supported with "// &
                           "at_vertex=true: the balancing ships cell-centred columns and the "// &
                           "vertex solve never runs it")
         has_error = .true.
      end if
      if (cfg%ocean%kshear%massless_dz_mom6 .and. .not. cfg%ocean%kshear%massless_merge) then
         call report_error("[ocean.kappa_shear] massless_dz_mom6=true requires "// &
                           "massless_merge=true: it only sets the merge threshold, and "// &
                           "nothing merges without massless_merge")
         has_error = .true.
      end if
      if (cfg%ocean%kshear%diag_counters .and. &
          (cfg%ocean%kshear%at_vertex .or. cfg%ocean%kshear%load_balance .or. &
           cfg%ocean%kshear%load_balance_selftest_rows > 0)) then
         call report_error("[ocean.kappa_shear] diag_counters=true counts the cell-centred local "// &
                           "solve only: it is not supported with at_vertex, load_balance or "// &
                           "load_balance_selftest_rows")
         has_error = .true.
      end if
      if (cfg%ocean%kshear%load_balance .and. cfg%ocean%kshear%load_balance_selftest_rows > 0) then
         call report_error("[ocean.kappa_shear] load_balance=true and "// &
                           "load_balance_selftest_rows > 0 are mutually exclusive: the "// &
                           "self-test's records path does not run while balancing is on")
         has_error = .true.
      end if
      ! `in_eos` offsets the EOS in-situ pressure arguments by `ms%p_top`. v1 ports one consumer
      ! only: the FV_WRIGHT Picard column sweep. It does NOT touch `ms%rho_layer` (potential density
      ! at the uniform `[ocean.eos] p_ref`). Every other in-situ consumer builds a surface-relative
      ! hydrostatic pressure from 0 Pa at the free surface and is not ported; against a loaded
      ! column the two conventions would mix silently in one step. Refused fail-loud; each line
      ! below is a named follow-up, not a permanent limit.
      if (cfg%ocean%psurf%in_eos) then
         ! Inert-configuration warning, not a refusal: with no in-situ
         ! consumer selected the knob legitimately does nothing, and the
         ! house rule (cf. [ocean.tidal_mixing] e_uniform) is to SAY so
         ! rather than let a user believe a cavity load reached the EOS.
         ! E4 adds a THIRD ported consumer: `buoyancy_coeffs="eos"` seeds
         ! the KPP B_0 coefficients at `p_top` and the double-diffusion
         ! interface stack from it, so the knob is no longer inert when
         ! that is selected.
         if (trim(adjustl(cfg%ocean%pgf%form)) /= "fv_wright" .and. &
             .not. cfg%ocean%epbl%enable .and. &
             trim(adjustl(cfg%ocean%vmix%buoyancy_coeffs)) /= "eos") then
            call logger%warning("[ocean.psurf] in_eos=true is INERT for "// &
                                "[ocean.pgf] form='"// &
                                trim(adjustl(cfg%ocean%pgf%form))//"' with no "// &
                                "other ported in-situ consumer: the ported ones "// &
                                "are the FV_WRIGHT Picard column sweep, the "// &
                                "EPBL column stack ([ocean.epbl]) and the "// &
                                "EOS-derived buoyancy coefficients "// &
                                "([ocean.vmix] buoyancy_coeffs='eos'). The "// &
                                "other PGF forms read the POTENTIAL density "// &
                                "ms%rho_layer, which is referenced to the "// &
                                "uniform [ocean.eos] p_ref BY DESIGN and is "// &
                                "not offset by the load.")
         end if
         if (.not. cfg%ocean%psurf%enable) then
            call report_error("[ocean.psurf] in_eos=true requires "// &
                              "enable=true (p_top is filled from the "// &
                              "assembled sf%p_surf the seam owns)")
            has_error = .true.
         end if
         ! EPBL was refused here until Phase 4b.  It is PORTED now:
         ! `epbl_column_kernel` seeds its stack at `ms%p_top(i,j)` when
         ! `in_eos`, which moves BOTH consumers of that stack (the
         ! in-situ `eos_specvol_derivs` argument and the PE weight
         ! `dmass*p_mid*dsv`) together.  Gate:
         ! `test_ocean_bl_under_ice` (`epbl_p_top_*`).
         if (cfg%ocean%kshear%enable) then
            call report_error("[ocean.psurf] in_eos=true is not supported "// &
                              "with [ocean.kappa_shear] enable=true — "// &
                              "ks_solve_column builds its own interface pressure "// &
                              "from 0 Pa at the surface; not yet ported to p_top")
            has_error = .true.
         end if
         if (cfg%ocean%tidal_mixing%enable) then
            call report_error("[ocean.psurf] in_eos=true is not supported "// &
                              "with [ocean.tidal_mixing] enable=true — "// &
                              "tidal_mixing_column_kernel builds its own interface "// &
                              "pressure from 0 Pa at the surface; not yet ported")
            has_error = .true.
         end if
         if (cfg%ocean%redi%enable) then
            call report_error("[ocean.psurf] in_eos=true is not supported "// &
                              "with [ocean.redi] enable=true — "// &
                              "redi_build_column seeds Pint(1)=0 at the surface; "// &
                              "not yet ported to p_top")
            has_error = .true.
         end if
         if (cfg%ocean%slopes%enable) then
            call report_error("[ocean.psurf] in_eos=true is not supported "// &
                              "with [ocean.slopes] enable=true — "// &
                              "pressure_above_x sums g*rho0*h down from 0 Pa at "// &
                              "the surface; not yet ported to p_top")
            has_error = .true.
         end if
         if (cfg%ocean%pgf%reconstruct_for_pressure) then
            call report_error("[ocean.psurf] in_eos=true is not supported "// &
                              "with [ocean.pgf] reconstruct_for_pressure=true "// &
                              "— boole_dpa_intz_layer builds the EOS pressure as "// &
                              "p = -g*rho0*z from the surface-relative interface "// &
                              "height; not yet ported to p_top")
            has_error = .true.
         end if
         if (trim(adjustl(cfg%ocean%pgf%form)) == "fv_mom6" .and. &
             .not. cfg%ocean%pgf%reconstruct_for_pressure .and. &
             cfg%ocean%pgf%insitu_density .and. &
             trim(adjustl(cfg%ocean%eos%eos)) /= "linear") then
            call report_error("[ocean.psurf] in_eos=true is not supported "// &
                              "with the FV_MOM6 in-situ PCM density ([ocean.pgf] "// &
                              "insitu_density=true, the default, under a "// &
                              "pressure-dependent EOS) — boole_dpa_intz_layer builds "// &
                              "the EOS pressure as p = -g*rho0*z; not yet ported to "// &
                              "p_top.  Set insitu_density=false for the legacy "// &
                              "potential-density integral")
            has_error = .true.
         end if
         if (cfg%ocean%ice%enable) then
            call report_error("[ocean.psurf] in_eos=true is not supported "// &
                              "with [ocean.ice] enable=true — the freezing "// &
                              "point is evaluated at p=0 in the frazil / basal-flux "// &
                              "kernels, and the liquidus pressure depression is "// &
                              "exactly what an ice-shelf load changes; not yet ported")
            has_error = .true.
         end if
      end if
      ! ---- Z-level T/S initial-condition overlay (`[ocean.zinit]`) ----
      if (cfg%ocean%zinit%enable) then
         select case (trim(adjustl(cfg%ocean%zinit%source)))
         case ("file")
            if (len_trim(cfg%ocean%zinit%file) == 0) then
               call report_error("[ocean.zinit] enable=true with "// &
                                 "source='file' requires a non-blank file= path.")
               has_error = .true.
            end if
         case ("linear")
            ! An analytic profile plus a file path is ambiguous: the file
            ! would be silently ignored.  Say so rather than pick one.
            if (len_trim(cfg%ocean%zinit%file) > 0) then
               call report_error("[ocean.zinit] source='linear' takes the "// &
                                 "analytic lin_* profile and opens NOTHING, so the "// &
                                 "file='"//trim(adjustl(cfg%ocean%zinit%file))// &
                                 "' you also set would be silently ignored.  Pick "// &
                                 "one: drop file=, or set source='file'.")
               has_error = .true.
            end if
         case default
            call report_error("[ocean.zinit] source='"// &
                              trim(adjustl(cfg%ocean%zinit%source))// &
                              "' is not a known profile source; expected 'file' "// &
                              "(pre-regridded NetCDF) or 'linear' (analytic "// &
                              "affine T(z)/S(z)).")
            has_error = .true.
         end select
      end if
      ! ---- Exact along-face integral for the linear EOS ----
      if (cfg%ocean%pgf%linear_eos_exact_face) then
         if (trim(adjustl(cfg%ocean%pgf%form)) /= "fv_mom6") then
            call report_error("[ocean.pgf] linear_eos_exact_face=true requires "// &
                              "form='fv_mom6' (got '"// &
                              trim(adjustl(cfg%ocean%pgf%form))//"'). No other form "// &
                              "integrates pressure along the face.")
            has_error = .true.
         else if (trim(adjustl(cfg%ocean%eos%eos)) /= "linear") then
            call logger%warning("[ocean.pgf] linear_eos_exact_face=true has no effect "// &
                                "with [ocean.eos] eos='"// &
                                trim(adjustl(cfg%ocean%eos%eos))//"': it changes the "// &
                                "linear EOS only.")
         else if (cfg%ocean%pgf%reconstruct_for_pressure) then
            call logger%warning("[ocean.pgf] linear_eos_exact_face=true has no effect "// &
                                "with reconstruct_for_pressure=true, which already uses "// &
                                "a five-point rule along the face.")
         end if
      end if
      ! ---- Top-of-column load in the PGF surface boundary condition (P5.0) ----
      ! `pa(nz+1) = rho_ref*g*eta_geo + ms%p_top`.  Only the FV_MOM6 family
      ! builds a `pa` stack at all — `mont` hard-zeroes `M(nz)` and
      ! `fv_lite`/`fv_wright` seed `p_edge(nz+1) = 0` — so there is
      ! literally no boundary condition to inject anywhere else.  Refuse
      ! rather than accept a knob that would silently do nothing on a form
      ! the user believes is carrying an ice load.
      if (cfg%ocean%pgf%p_top_in_bc) then
         if (trim(adjustl(cfg%ocean%pgf%form)) /= "fv_mom6") then
            call report_error("[ocean.pgf] p_top_in_bc=true requires "// &
                              "form='fv_mom6' (got '"// &
                              trim(adjustl(cfg%ocean%pgf%form))//"'). Only the "// &
                              "FV_MOM6 family builds the pa(nz+1) pressure-stack "// &
                              "boundary condition the load is injected into; mont "// &
                              "hard-zeroes M(nz) and fv_lite/fv_wright seed "// &
                              "p_edge(nz+1)=0.")
            has_error = .true.
         end if
         ! Inert-configuration warning, not a refusal (house rule, cf. `[ocean.psurf] in_eos` and
         ! `[ocean.tidal_mixing] e_uniform`). `ms%p_top = metrics%p_ice_ref + sf%p_surf` has TWO
         ! producers, and the warning names both: the `[ocean.psurf]` seam (`sf%p_surf`) and the
         ! `[ocean.cavity_dyn]` ice-shelf load (`p_ice_ref`, assembled in `configure_ocean_cavity`).
         ! Under a cavity `p_top_in_bc` is REQUIRED for a varying draft (refused above and again at
         ! configure). The warning fires only when NEITHER producer is on, the one case where
         ! `p_top` really is the zero array.
         if (.not. p_top_has_producer(cfg)) then
            call logger%warning("[ocean.pgf] p_top_in_bc=true is INERT "// &
                                "without a producer for ms%p_top: enable "// &
                                "[ocean.psurf] (the atmospheric surface-pressure "// &
                                "seam) or [ocean.cavity_dyn] (the static "// &
                                "ice-shelf load), else p_top is the zero array and "// &
                                "pa(nz+1) is unchanged.")
         end if
      end if
   end subroutine validate_pgf_zinit

   subroutine validate_cavity_trim(cfg, has_error)
      !! The initial-state trim needs a cavity.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! ---- Static ice-shelf cavity geometry ([ocean.cavity_dyn], P5.1) ----
      ! The draft is absorbed into the barotropic DATUM (bt_H_ref =
      ! b - z_draft), so every consumer of the water-column thickness
      ! D = bt_H_ref + bt_eta is correct with no cavity branch of its own.
      ! What that buys is paid for by a narrow envelope, and EVERY
      ! restriction below fails loud naming the knob and the reason: a
      ! cavity that silently runs outside it looks plausible and is wrong
      ! (a coordinate anchored at z = 0 under 500 m of ice, a second
      ! un-reconciled surface load, a wide-halo BT clone with no draft).
      if (cfg%ocean%cavity_dyn%trim_ic_for_p_surf .and. &
          .not. cfg%ocean%cavity_dyn%enable) then
         call report_error("[ocean.cavity_dyn] trim_ic_for_p_surf=true "// &
                           "requires enable=true (there is no ice load to "// &
                           "trim the initial column against)")
         has_error = .true.
      end if
   end subroutine validate_cavity_trim

   subroutine validate_cavity_geometry(cfg, has_error)
      !! Ice-shelf draft source and geometry.
      use rdb_ocean_cavity, only: parse_cavity_draft_sign, CAVITY_SIGN_INVALID
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      if (.not. cfg%ocean%cavity_dyn%enable) return

      if (trim(cfg%sim_type) /= "ocean") then
         call report_error("[ocean.cavity_dyn] enable=true requires "// &
                           "sim_type='ocean'")
         has_error = .true.
      end if
      ! --- geometry source envelope ---
      select case (trim(adjustl(cfg%ocean%cavity_dyn%draft_config)))
      case ("none", "flat", "linear")
         continue
      case ("file")
         ! Reads through the PR-14 static-2-D reader
         ! (`ocean_data_input_load_static_2d`), which applies the global
         ! offset, so each rank reads its own window on any rank count
         ! (`cavity_file*` decomposition cases).
         if (len_trim(cfg%ocean%cavity_dyn%draft_file) == 0) then
            call report_error("[ocean.cavity_dyn] draft_config='file' requires "// &
                              "draft_file")
            has_error = .true.
         end if
         if (len_trim(cfg%ocean%cavity_dyn%draft_var) == 0) then
            call report_error("[ocean.cavity_dyn] draft_config='file' requires "// &
                              "draft_var (the 2-D variable name; ISOMIP+ ships "// &
                              "'iceDraft')")
            has_error = .true.
         end if
         if (parse_cavity_draft_sign(cfg%ocean%cavity_dyn%draft_sign) == &
             CAVITY_SIGN_INVALID) then
            call report_error("[ocean.cavity_dyn] draft_sign='"// &
                              trim(adjustl(cfg%ocean%cavity_dyn%draft_sign))// &
                              "' is not recognised (depth|positive_down|"// &
                              "elevation|positive_up).  There is no default that "// &
                              "guesses from the data: the ISOMIP+ file carries an "// &
                              "ELEVATION (z_d <= 0) and a depth file carries "// &
                              "z_draft >= 0, and the two differ by the whole load.")
            has_error = .true.
         end if
      case default
         call report_error("[ocean.cavity_dyn] draft_config='"// &
                           trim(adjustl(cfg%ocean%cavity_dyn%draft_config))// &
                           "' is not recognised (none|flat|linear|file)")
         has_error = .true.
      end select
      select case (trim(adjustl(cfg%ocean%cavity_dyn%draft_source)))
      case ("draft", "thickness")
         continue
      case ("in_situ")
         call report_error("[ocean.cavity_dyn] draft_source='in_situ' (true "// &
                           "isostasy, p_ice = g*int(rho)) is not implemented: it "// &
                           "needs a per-column root find and does NOT admit exact "// &
                           "discrete rest in the split solver.  Use 'draft' "// &
                           "(the Boussinesq-isostatic flotation load ISOMIP+ "// &
                           "prescribes) or 'thickness'.")
         has_error = .true.
      case default
         call report_error("[ocean.cavity_dyn] draft_source='"// &
                           trim(adjustl(cfg%ocean%cavity_dyn%draft_source))// &
                           "' is not recognised (draft|thickness|in_situ)")
         has_error = .true.
      end select
      ! `"linear"` measures its profile from `draft_x0`, so an
      ! unbounded (sentinel) anchor would make `draft_depth` meaningless
      ! and the whole shelf depth an artefact of 1e30*slope.
      if (trim(adjustl(cfg%ocean%cavity_dyn%draft_config)) == "linear" .and. &
          abs(cfg%ocean%cavity_dyn%draft_x0) >= 1.0e29_wp) then
         call report_error("[ocean.cavity_dyn] draft_config='linear' requires "// &
                           "a finite draft_x0: it is the ANCHOR of the profile "// &
                           "(draft_depth is the draft AT draft_x0), not just the "// &
                           "western edge of the box.")
         has_error = .true.
      end if
      if (cfg%ocean%cavity_dyn%draft_depth < 0.0_wp) then
         call report_error("[ocean.cavity_dyn] draft_depth must be >= 0 "// &
                           "(it is a DEPTH below z = 0, positive down)")
         has_error = .true.
      end if
      if (cfg%ocean%cavity_dyn%h_min_cavity <= 0.0_wp) then
         call report_error("[ocean.cavity_dyn] h_min_cavity must be > 0 "// &
                           "(the grounding cutoff; 0 would admit a zero-thickness "// &
                           "water column under the ice)")
         has_error = .true.
      end if
      if (cfg%ocean%cavity_dyn%grounded_max_frac <= 0.0_wp .or. &
          cfg%ocean%cavity_dyn%grounded_max_frac > 1.0_wp) then
         call report_error("[ocean.cavity_dyn] grounded_max_frac must be in "// &
                           "(0, 1] (the fraction of interior columns allowed to "// &
                           "ground)")
         has_error = .true.
      end if
      if (trim(adjustl(cfg%ocean%cavity_dyn%draft_source)) == "thickness" .and. &
          cfg%ocean%cavity_dyn%rho_ice <= 0.0_wp) then
         call report_error("[ocean.cavity_dyn] draft_source='thickness' "// &
                           "requires rho_ice > 0")
         has_error = .true.
      end if
      ! MOM6 TRIM_IC_FOR_P_SURF.  The trim depth solves
      ! g*int_{-s}^{0} rho dz = p_ice_ref in CLOSED FORM, which needs a
      ! density that is affine in z above the ice base: the linear EOS
      ! over the analytic linear zinit profile.  A nonlinear EOS or a
      ! file profile would need a per-column root find against the
      ! column's own extrapolated T/S (MOM6 cut_off_column_top) and is
      ! not wired; a uniform_z seed lays interfaces from z = 0, not from
      ! the (trimmed) ice base.
      if (cfg%ocean%cavity_dyn%trim_ic_for_p_surf) then
         if (trim(adjustl(cfg%ocean%eos%eos)) /= "linear") then
            call report_error("[ocean.cavity_dyn] trim_ic_for_p_surf=true "// &
                              "requires [ocean.eos] eos='linear' (the trim "// &
                              "depth is the closed-form root for a density "// &
                              "affine in z; a nonlinear-EOS trim is not wired)")
            has_error = .true.
         end if
         if (.not. cfg%ocean%zinit%enable .or. &
             trim(adjustl(cfg%ocean%zinit%source)) /= "linear") then
            call report_error("[ocean.cavity_dyn] trim_ic_for_p_surf=true "// &
                              "requires [ocean.zinit] enable=true, "// &
                              "source='linear': the analytic T(z)/S(z) profile "// &
                              "is what defines the density of the water the "// &
                              "ice displaces")
            has_error = .true.
         end if
         if (trim(cfg%thickness_config) == "uniform_z") then
            call report_error("[ocean.cavity_dyn] trim_ic_for_p_surf=true "// &
                              "is incompatible with thickness_config='uniform_z'")
            has_error = .true.
         end if
      end if
   end subroutine validate_cavity_geometry

   subroutine validate_cavity_forcing_pgf(cfg, has_error)
      !! Forcing and pressure-gradient limits under a shelf.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      if (.not. cfg%ocean%cavity_dyn%enable) return

      ! --- pressure-gradient envelope ---
      if (trim(adjustl(cfg%ocean%pgf%form)) /= "fv_mom6") then
         call report_error("[ocean.cavity_dyn] enable=true requires "// &
                           "[ocean.pgf] form='fv_mom6' (got '"// &
                           trim(adjustl(cfg%ocean%pgf%form))//"'). Only the "// &
                           "FV_MOM6 family builds the pa(nz+1) pressure-stack "// &
                           "boundary condition the ice load is injected into; "// &
                           "mont hard-zeroes M(nz) and fv_lite/fv_wright seed "// &
                           "p_edge(nz+1)=0.")
         has_error = .true.
      end if
      ! `p_top_in_bc` is the only route by which the isostatic load `rho_ref*g*z_draft` reaches
      ! the FV_MOM6 `pa(nz+1)` surface BC. Without it a varying draft leaves the pressure stack
      ! off its anomaly scale, and a non-uniform BT-correction weight turns the depth-uniform
      ! force into a per-layer shear. REFUSED rather than auto-enabled: an answer-changing knob
      ! that a second input group switches on behind the user's back is the silent coupling this
      ! file exists to prevent. A UNIFORM draft is exempt (a load with no gradient is
      ! bit-identically inert in the top BC, see `compute_fv_mom6_impl`). `draft_config` "none"
      ! is uniform; "flat" only when no box bound clips it.
      if (.not. cfg%ocean%pgf%p_top_in_bc) then
         block
            character(len=:), allocatable :: dcfg
            dcfg = trim(adjustl(cfg%ocean%cavity_dyn%draft_config))
            if (.not. cavity_draft_is_uniform(cfg)) then
               call report_error("[ocean.cavity_dyn] enable=true with "// &
                                 "draft_config='"//dcfg//"' requires "// &
                                 "[ocean.pgf] p_top_in_bc=true  That knob is "// &
                                 "the ONLY route by which the isostatic load "// &
                                 "rho_ref*g*z_draft reaches the FV_MOM6 pa(nz+1) "// &
                                 "surface boundary condition; without it a draft "// &
                                 "that VARIES leaves the pressure stack ~5e6 Pa "// &
                                 "off its anomaly scale and the column out of "// &
                                 "hydrostatic balance.  Only a draft that is "// &
                                 "uniform over the whole domain is exempt (a load "// &
                                 "with no gradient is provably inert there).")
               has_error = .true.
            end if
         end block
      end if
      if (cfg%ocean%pgf%gfs_scale /= 1.0_wp) then
         call report_error("[ocean.cavity_dyn] enable=true requires "// &
                           "[ocean.pgf] gfs_scale=1: the datum "// &
                           "(bt_H_ref, which the barotropic substep feels "// &
                           "through g_bt = gfs_scale*GRAVITY) and the load "// &
                           "(rho_ref*GRAVITY*z_draft, which the PGF feels "// &
                           "through GRAVITY) would then sit on two different "// &
                           "gravities and drift apart.")
         has_error = .true.
      end if
   end subroutine validate_cavity_forcing_pgf

   subroutine validate_cavity_vcoord(cfg, has_error)
      !! Vertical coordinates allowed under a shelf.
      use rdb_constants, only: VCOORD_SIGMA, VCOORD_ZSTAR, VCOORD_EULERIAN_Z, VCOORD_ZSIGMA, &
                               VCOORD_LAGRANGIAN, VCOORD_ZSTAR_SIGMA, VCOORD_ZSTAR_FULL, &
                               VCOORD_Z_FIXED
      use rdb_vcoord, only: parse_vcoord_type, vcoord_is_sigma_shelf_zstar, parse_z_fixed_profile, &
                            z_fixed_nominal_dz, ZFIXED_PROFILE_INVALID, ZFIXED_PROFILE_UNIFORM, &
                            ZFIXED_DZ_OK
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      if (.not. cfg%ocean%cavity_dyn%enable) return

      ! --- vertical-coordinate envelope --- sigma (and zstar-lite) rescales the live column and
      ! follows the draft for free. `z_fixed` is the first family taught the ice base: it keeps
      ! GEOPOTENTIAL nominal interfaces, vanishes the layers that outcrop into the ice and cuts
      ! the first live layer at the draft (Yung et al. 2026, JAMES 18, e2025MS005645, Fig. 1b).
      ! Its own envelope is fenced below.
      !
      ! The accept test stays a whitelist (nothing else is validated under a shelf), but the
      ! refusal names the offending family and its OWN reason. Three of the seven refused
      ! families are datum-safe and refused only for want of validation: a different, recoverable
      ! no. Measured per family in `test_ocean_vcoord_interface_depths`.
      block
         integer :: cav_vcoord_code
         real(wp) :: cav_h_nominal
         character(len=:), allocatable :: cav_reason
         cav_vcoord_code = parse_vcoord_type(cfg%vcoord_type, &
                                             default_code=VCOORD_EULERIAN_Z)
         if (.not. (cav_vcoord_code == VCOORD_SIGMA .or. &
                    cav_vcoord_code == VCOORD_Z_FIXED)) then
            select case (cav_vcoord_code)
            case (VCOORD_ZSTAR)
               cav_reason = "under an ice shelf 'zstar' means MOM6's "// &
                            "geopotential form of z* (build_zstar_column with "// &
                            "z_rigid_top): the levels stay at their open-ocean "// &
                            "depths and vanish where the ice displaces them.  "// &
                            "That form is not ported.  'sigma_shelf_zstar' is "// &
                            "the squeezed form (the whole profile scaled into "// &
                            "the water column), also refused under a cavity "// &
                            "for now.  Use 'z_fixed' (the z-like family taught "// &
                            "the ice base) or 'sigma'"
               if (vcoord_is_sigma_shelf_zstar(cfg%vcoord_type)) then
                  cav_reason = "the 'sigma_shelf_zstar' target grid (MOM6 "// &
                               "SIGMA_SHELF_ZSTAR: the nominal profile squeezed "// &
                               "into the water column below the ice) is in place, "// &
                               "but no cavity run and no closure has been validated "// &
                               "on it yet, so it is refused under a cavity for now.  "// &
                               "Without a cavity it is 'zstar'.  Use 'z_fixed' or "// &
                               "'sigma'"
               end if
            case (VCOORD_LAGRANGIAN)
               cav_reason = "'lagrangian' is geometrically datum-FREE (the target "// &
                            "IS the live h_layer and the remap is a no-op), so the "// &
                            "placement objection does not apply to it.  It is "// &
                            "refused in v1 only because no cavity run has been "// &
                            "validated on an isopycnal coordinate; it is the "// &
                            "intended isopycnal control leg of the coordinate study"
            case (VCOORD_EULERIAN_Z)
               cav_reason = "'eulerian_z' is a stretched SIGMA with the free "// &
                            "surface DROPPED (it is not a geopotential coordinate "// &
                            "despite the name), and the dropped eta — not a z "// &
                            "anchor — is why it cannot carry an ice-base "// &
                            "displacement"
            case (VCOORD_ZSIGMA)
               cav_reason = "'zsigma' is refused on EVERY path, cavity or not: its "// &
                            "deep branch reads z_ref_global as metres while the "// &
                            "only writer fills it with the dimensionless k/nz"
            case (VCOORD_ZSTAR_SIGMA)
               cav_reason = "'zstar_sigma' is a purely FRACTIONAL rescale of the "// &
                            "global reference table, hence datum-invariant and "// &
                            "geometrically safe under a draft.  It is refused in "// &
                            "v1 only because it follows BOTH boundaries (so it "// &
                            "solves nothing a cavity needs) and no cavity run has "// &
                            "been validated on it"
            case (VCOORD_ZSTAR_FULL)
               cav_reason = "'zstar_full' builds its per-column reference table "// &
                            "from the TRUE bed while the target walk sees only the "// &
                            "live thickness, so under a draft it keeps the table's "// &
                            "SHALLOW entries: the fine near-surface band lands "// &
                            "against the ice base and the deep water is carried by "// &
                            "shallow-ocean spacing.  It does not merely anchor at "// &
                            "z = 0, it inverts which half of the column is resolved"
            case default
               cav_reason = "'"//trim(cfg%vcoord_type)//"' is a DENSITY-space "// &
                            "coordinate with no geometric anchor, so the placement "// &
                            "objection does not apply.  It is refused in v1 because "// &
                            "cavity x isopycnal is unvalidated; note also that "// &
                            "hycom's z* nominal-floor band accumulates from the "// &
                            "column top, so under a shelf that band is "// &
                            "draft-FOLLOWING and must not be quoted as z-like"
            end select
            call report_error("[ocean.cavity_dyn] enable=true accepts "// &
                              "vcoord_type='sigma' or 'z_fixed' ONLY — the family "// &
                              "that rescales the live column and so follows the "// &
                              "ice base for free, plus the one that has been "// &
                              "TAUGHT the ice base "// &
                              "(z_fixed reads vcoord%z_top, keeps its nominal "// &
                              "interface depths geopotential, and vanishes the "// &
                              "layers that outcrop into the ice).  Got '"// &
                              trim(cfg%vcoord_type)//"': "//cav_reason//".")
            has_error = .true.
         end if

         if (cav_vcoord_code == VCOORD_Z_FIXED) then
            ! Staircase: the ice base cuts a z-like coordinate into steps. Where the draft
            ! crosses a nominal level the filler counts differ by one and the interface offset
            ! jumps by up to `h_nominal`; the FV_MOM6 acceleration in a vanished layer is
            ! h-independent. The corrections that arrest it (top-side mass weighting, interior
            ! reference interface; Yung et al. 2026, JAMES 18, e2025MS005645, sec. 3.2-3.3.2) are
            ! NOT implemented. A UNIFORM draft has no staircase and is validated; a VARYING draft
            ! is not, and fails without them. `[vcoord] zfixed_closed_faces` (Adcroft et al.
            ! 1997) closes the staircase faces and lets the case run, but residuals on the open
            ! faces stay far above the sigma leg. A warning, not a refusal, so the corrections
            ! can be developed here; the user must not walk into it silently.
            if (.not. cavity_draft_is_uniform(cfg)) then
               if (cfg%zfixed_closed_faces) then
                  call logger%warning("[vcoord] vcoord_type='z_fixed' under "// &
                                      "[ocean.cavity_dyn] with a draft that VARIES "// &
                                      "(draft_config='"// &
                                      trim(adjustl(cfg%ocean%cavity_dyn%draft_config))// &
                                      "') is EXPERIMENTAL.  [vcoord] "// &
                                      "zfixed_closed_faces=true closes the ice-base "// &
                                      "STAIRCASE faces, which is what makes this "// &
                                      "configuration runnable: the sloping-lid rest "// &
                                      "case completes 30 days and ISOMIP+ Ocean0 runs "// &
                                      "30 days.  It does not remove the staircase "// &
                                      "residual on the faces that stay open — the "// &
                                      "top-side mass weighting (MWIPG) and the interior "// &
                                      "reference interface, Yung, Hallberg, Adcroft & "// &
                                      "Morrison (2026), JAMES 18, e2025MS005645, "// &
                                      "sections 3.3.2 and 3.2, are not implemented — so "// &
                                      "the resting sloping-lid case still carries about "// &
                                      "two decades more spurious energy than its sigma "// &
                                      "leg.  Only a UNIFORM draft is bit-zero at rest.")
               else
                  call logger%warning("[vcoord] vcoord_type='z_fixed' under "// &
                                      "[ocean.cavity_dyn] with a draft that VARIES "// &
                                      "(draft_config='"// &
                                      trim(adjustl(cfg%ocean%cavity_dyn%draft_config))// &
                                      "') and [vcoord] zfixed_closed_faces=false "// &
                                      "is NOT VALIDATED.  Only a UNIFORM draft is: "// &
                                      "there every column vanishes the same layers and "// &
                                      "cuts at the same depth, so the answer is "// &
                                      "bit-zero at rest.  Where the draft crosses a "// &
                                      "nominal level the filler count changes column "// &
                                      "to column and the FV pressure gradient across "// &
                                      "the open ice-base STAIRCASE drives a spurious "// &
                                      "flow: measured at rest, 47x the sigma leg's "// &
                                      "step-1 residual, and the run does not survive "// &
                                      "30 days.  Set zfixed_closed_faces=true (the "// &
                                      "partial-step face closure, with which a varying "// &
                                      "draft does survive 30 days), or use "// &
                                      "vcoord_type='sigma' for a sloping lid.")
               end if
            end if
            ! Under a quasi-geopotential coordinate the ice base cuts the nominal stack: on an
            ! ICE-COVERED column `k = nz` is an inert filler, not the ice-adjacent live layer. No
            ! consumer has seen this state yet, so until the shared `k_top(i,j)` (first live
            ! layer, counting down) lands, this combination may run ADIABATIC DYNAMICS only. Not
            ! refused: OPEN-OCEAN columns (`z_top = 0`) are unchanged, and on COVERED columns the
            ! cover mask already zeroes the atmospheric inputs at source (wind, surface
            ! heat/salt, shortwave, restoring). Cavity melt and top drag use the shared
            ! first-live-layer indices (`k_top` and its face twins), so they are valid here.
            if (cfg%ocean%vmix%use_kpp) then
               call report_error("[ocean.vmix] use_kpp=true is refused with "// &
                                 "vcoord_type='z_fixed' under a cavity: KPP's "// &
                                 "surface reference column is k = nz "// &
                                 "(b_ref = -g*rho_layer(nz)/rho_0, "// &
                                 "d_centre_ref = h(nz)/2), which on a covered "// &
                                 "column is the filler — a spurious buoyancy jump "// &
                                 "at the very first interface and a reference "// &
                                 "depth of ~1e-4 m.  Set use_kpp=false (an "// &
                                 "adiabatic cavity run is the v1 envelope).  "// &
                                 "Needs the shared k_top: follow-up P6.4.")
               has_error = .true.
            end if
            if (cfg%ocean%epbl%enable) then
               call report_error("[ocean.epbl] enable=true is refused with "// &
                                 "vcoord_type='z_fixed' under a cavity: the EPBL "// &
                                 "column captures the surface at k = nz and gates "// &
                                 "on `h > 0` rather than on H_VANISHED, so a "// &
                                 "filler top layer reaches the specific-volume "// &
                                 "derivatives as an absurd concentration.  Needs "// &
                                 "the shared k_top: follow-up P6.4.")
               has_error = .true.
            end if
            if (cfg%ocean%tracers%enable_ideal_age) then
               call report_error("[ocean.tracers] enable_ideal_age=true is "// &
                                 "refused with vcoord_type='z_fixed' under a "// &
                                 "cavity: the young-band reset writes "// &
                                 "c_age(:,:,nz) = young_eff, which on a "// &
                                 "covered column ventilates a filler (and there "// &
                                 "is no ventilation under a shelf at all).  "// &
                                 "Follow-up P6.3.")
               has_error = .true.
            end if
            if (cfg%ocean%gm%enable) then
               call report_error("[ocean.gm] enable=true is refused with "// &
                                 "vcoord_type='z_fixed' under a cavity: without "// &
                                 "zfixed_closed_faces the non-divergence closure "// &
                                 "dumps the residual streamfunction transport "// &
                                 "into k = nz (a filler under the ice); with it "// &
                                 "the closure is open-column, but the slopes "// &
                                 "slot GM needs is itself refused under a "// &
                                 "cavity (below).  GM x cavity is unvalidated "// &
                                 "on any coordinate; revisited with the "// &
                                 "coordinate study.")
               has_error = .true.
            end if
            if (cfg%ocean%redi%enable .or. cfg%ocean%slopes%enable) then
               call report_error("[ocean.redi] / [ocean.slopes] enable="// &
                                 "true is refused with vcoord_type='z_fixed' "// &
                                 "under a cavity: the isopycnal-slope surface "// &
                                 "fill is built from h(:,:,nz), the filler on a "// &
                                 "covered column.  Unvalidated with a cavity on "// &
                                 "any coordinate; revisited with the coordinate "// &
                                 "study.")
               has_error = .true.
            end if
            ! `kappa_h` is refused only with the face mask off. Along-coordinate tracer diffusion
            ! gates its flux on `h > 0` (not `H_VANISHED`), weights faces by the ARITHMETIC mean
            ! thickness (a filler beside a 20 m cell is weighted by 10 m) and has no mass
            ! limiter, so it can drive a vanished cell's `c` strongly negative in one step.
            ! `[vcoord] zfixed_closed_faces` answers it: `ocean_hdiff_tracer_step` multiplies
            ! every face flux by `metrics%open_u/open_v`, zero wherever a filler is on either
            ! side. Flux-zero, not flux-limited, so the scheme stays conservative.
            if (cfg%ocean%hdiff%kappa_h /= 0.0_wp .and. &
                .not. cfg%zfixed_closed_faces) then
               call report_error("[ocean.hdiff] kappa_h /= 0 is refused with "// &
                                 "vcoord_type='z_fixed' under a cavity UNLESS "// &
                                 "[vcoord] zfixed_closed_faces=true: the "// &
                                 "along-coordinate tracer diffusion gates its "// &
                                 "flux on `h > 0` (1/0 armour), "// &
                                 "not on H_VANISHED, weights the face flux by the "// &
                                 "ARITHMETIC mean thickness — so a filler beside "// &
                                 "a 20 m cell is weighted by 10 m — and has no "// &
                                 "mass-availability limiter, so it can drive a "// &
                                 "vanished cell's concentration strongly negative in one "// &
                                 "step.  With the partial-step face mask on, "// &
                                 "every face touching a filler is CLOSED and the "// &
                                 "flux is exactly zero, which answers all three.  "// &
                                 "Set zfixed_closed_faces=true, or kappa_h=0.")
               has_error = .true.
            end if
            if (cfg%ocean%kshear%enable) then
               call report_error("[ocean.kappa_shear] enable=true is refused "// &
                                 "with vcoord_type='z_fixed' under a cavity: the "// &
                                 "JHL08 column solve closes its SURFACE row on "// &
                                 "k = nz (u_c/v_c/t_c/s_c(nz)), which on a "// &
                                 "covered column is an inert filler inside the "// &
                                 "ice draft, and its own massless-merge helper is "// &
                                 "off by default.  Not covered by the shared "// &
                                 "k_top (P6.3/P6.4), which routes the FORCING "// &
                                 "sites; a column solver wants the compacted "// &
                                 "column rdb_massless already builds.")
               has_error = .true.
            end if
            if (cfg%ocean%tidal_mixing%enable) then
               call report_error("[ocean.tidal_mixing] enable=true is "// &
                                 "refused with vcoord_type='z_fixed' under a "// &
                                 "cavity: the N^2 column sets its top boundary "// &
                                 "at k = nz and forms the k = nz-1 interface "// &
                                 "spacing as 0.5*(h(nz-1) + h(nz)), which on a "// &
                                 "covered column HALVES that spacing against a "// &
                                 "filler and inflates the buoyancy frequency at "// &
                                 "the first live interface.  Unvalidated under a "// &
                                 "rigid top.")
               has_error = .true.
            end if
            if (cfg%regrid_time_scale > 0.0_wp) then
               call report_error("[vcoord] regrid_time_scale > 0 is refused "// &
                                 "with vcoord_type='z_fixed' under a cavity: the "// &
                                 "grid time-filter is a per-layer convex blend "// &
                                 "that does not respect the vanish marker, so a "// &
                                 "filler relaxing toward h_min from a live "// &
                                 "thickness passes THROUGH H_VANISHED and the "// &
                                 "layer oscillates live/dead on successive steps "// &
                                 "— the remap drain deleting its content on the "// &
                                 "step it reads dead.  Excluding the fillers from "// &
                                 "the blend is its own change.")
               has_error = .true.
            end if
            ! In-layer T/S reconstruction for the PGF: REFUSED. The PLM/PPM edge build reads the
            ! inert top-side fillers as neighbouring water at the partial top cell, so the knob
            ! drives spurious flow within hours. The filler-aware reconstruction that skips them
            ! is a held slice; until it lands, a refusal, not a warning.
            ! (`cavity_rest_growth_diagnosis.md` §Q.0 item 9.)
            if (cfg%ocean%pgf%reconstruct_for_pressure) then
               call report_error("[ocean.pgf] reconstruct_for_pressure=true "// &
                                 "is refused with vcoord_type='z_fixed' under a "// &
                                 "cavity: the in-layer PLM/PPM T/S edge build "// &
                                 "reads the layer means of the inert top-side "// &
                                 "FILLERS as neighbouring water at the partial top "// &
                                 "cell — ISOMIP+ Ocean0 (melt off, from rest) spins "// &
                                 "up a spurious En ~ 1E-03 m2/s2 within hours, "// &
                                 "19 000x the layer-mean-density run.  Pending the "// &
                                 "filler-aware reconstruction that skips vanished "// &
                                 "layers; set reconstruct_for_pressure=false "// &
                                 "(the layer-mean PCM density) until it lands.")
               has_error = .true.
            end if
            ! ---- Lateral viscosity lower envelope: a WARNING ----
            !
            ! Not a refusal: the vcoord stability matrix runs this
            ! combination inviscid on purpose, to measure the mode.
            ! But a user who sets nu_h below the envelope should be
            ! told.  See `zfixed_cavity_nu_h_below_envelope`.
            if (zfixed_cavity_nu_h_below_envelope(cfg)) then
               call logger%warning("[ocean.hvisc] nu_h = "// &
                                   to_string(cfg%ocean%hvisc%nu_h)// &
                                   " m2/s is below the "// &
                                   to_string(ZFIXED_CAVITY_NU_H_MIN)// &
                                   " m2/s lower envelope of vcoord_type='z_fixed' "// &
                                   "under a cavity.  Measured on ISOMIP+ Ocean0 "// &
                                   "(2 km, melt off): nu_h = 0 carries an INVISCID "// &
                                   "mode that grows EXPONENTIALLY at 0.18 /day "// &
                                   "(5.6-day e-folding, accelerating; En 1.4E-06 at "// &
                                   "day 30, 26x the protocol leg) while nu_h = 2 "// &
                                   "already decelerates.  Flow-aware closures do "// &
                                   "not replace it at these speeds (Smagorinsky "// &
                                   "adds ~1 m2/s).  The ISOMIP+ Table-4 value is "// &
                                   "6; nu_h >= 30 also removes the calving-front "// &
                                   "partial-cell jet (cavity_rest_growth_diagnosis "// &
                                   "section Q).  Proceeding, as configured.")
            end if
            ! ISOMIP+ (Asay-Davis et al. 2016, sec. 3.1.5) asks for a minimum thickness of about
            ! two grid cells. Under a z-like coordinate a column thinner than `2*h_nominal`
            ! carries ONE partial live layer and nz-1 fillers, so every column-walking consumer
            ! operates on a single cell. `h_nominal` is `max_depth/nz`; Z_FIXED's spacing is
            ! written from `[ocean.topo] max_depth`, with no second spelling.
            cav_h_nominal = 0.0_wp
            if (cfg%nz_layers > 0) then
               cav_h_nominal = cfg%ocean%topo%max_depth/real(cfg%nz_layers, wp)
            end if
            ! A stretched profile has no single `h_nominal`: whether a
            ! thin cavity column spans two layers depends on the DEPTH
            ! of its draft, which configure does not see.  The check
            ! is then made against the thickest nominal layer and
            ! downgraded to a warning — conservative, and it never
            ! refuses a configuration the geometry might satisfy.
            if (parse_z_fixed_profile(cfg%z_fixed_profile) /= ZFIXED_PROFILE_UNIFORM .and. &
                parse_z_fixed_profile(cfg%z_fixed_profile) /= ZFIXED_PROFILE_INVALID .and. &
                cfg%nz_layers > 0) then
               block
                  real(wp), allocatable :: cav_dz(:)
                  integer :: cav_ierr
                  allocate (cav_dz(cfg%nz_layers))
                  call z_fixed_nominal_dz(parse_z_fixed_profile(cfg%z_fixed_profile), &
                                          cfg%nz_layers, cfg%ocean%topo%max_depth, &
                                          cfg%z_fixed_dz, cfg%z_fixed_dz_top, &
                                          cfg%z_fixed_tanh_center, &
                                          cfg%z_fixed_tanh_width, cav_dz, cav_ierr)
                  if (cav_ierr == ZFIXED_DZ_OK .and. &
                      cfg%ocean%cavity_dyn%h_min_cavity < 2.0_wp*maxval(cav_dz)) then
                     call logger%warning("[ocean.cavity_dyn] h_min_cavity = "// &
                                         to_string(cfg%ocean%cavity_dyn%h_min_cavity)// &
                                         " m is below twice the thickest nominal "// &
                                         "z_fixed layer ("//to_string(maxval(cav_dz))// &
                                         " m) of the stretched profile: a cavity column "// &
                                         "thinner than two nominal layers AT ITS DEPTH "// &
                                         "carries a single partial live layer (ISOMIP+ "// &
                                         "Asay-Davis et al. 2016, §3.1.5).  Not refused: "// &
                                         "under a stretched profile it depends on the draft.")
                  end if
               end block
               cav_h_nominal = 0.0_wp
            end if
            if (cav_h_nominal > 0.0_wp .and. &
                cfg%ocean%cavity_dyn%h_min_cavity < 2.0_wp*cav_h_nominal) then
               call report_error("[ocean.cavity_dyn] h_min_cavity = "// &
                                 to_string(cfg%ocean%cavity_dyn%h_min_cavity)// &
                                 " m is below 2*h_nominal = "// &
                                 to_string(2.0_wp*cav_h_nominal)//" m "// &
                                 "(h_nominal = [ocean.topo] max_depth / "// &
                                 "nz_layers = "//to_string(cav_h_nominal)// &
                                 " m), which vcoord_type='z_fixed' requires under "// &
                                 "a cavity: a thinner water column carries a "// &
                                 "single partial live layer and nz-1 inert "// &
                                 "fillers.  This is ISOMIP+'s own rule "// &
                                 "(Asay-Davis et al. 2016, GMD 9, 2471, "// &
                                 "§3.1.5).  NOTE it moves the grounding line "// &
                                 "relative to a sigma leg — a confound the "// &
                                 "coordinate study must control for.")
               has_error = .true.
            end if
         end if
      end block
   end subroutine validate_cavity_vcoord

   subroutine validate_cavity_exclusions(cfg, has_error)
      !! Capabilities a cavity excludes, and inertness warnings.
      use rdb_ice_config, only: ice_scheme_is_cice
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      if (.not. cfg%ocean%cavity_dyn%enable) return

      if (trim(cfg%thickness_config) == "uniform_z") then
         call report_error("[ocean.cavity_dyn] enable=true is mutually "// &
                           "exclusive with thickness_config='uniform_z': that "// &
                           "seed lays uniform z interfaces from z = 0 down, so "// &
                           "under a draft it would fill the ice with water.  Use "// &
                           "the default sigma-style split.")
         has_error = .true.
      end if
      ! `[ocean.zinit]` uses the column-top depth; under a cavity the
      ! seed passes `metrics%z_draft`.
      ! --- solver envelope ---
      if (cfg%ocean%bt%n_inner < 1 .and. .not. bt_split_derived(cfg%ocean%bt)) then
         call report_error("[ocean.cavity_dyn] enable=true requires the "// &
                           "SPLIT solver ([ocean.bt] n_inner >= 1, or "// &
                           "auto_n_inner): the unsplit driver has neither the "// &
                           "barotropic correction nor the eta_forcing seam, so it "// &
                           "carries no barotropic response to a surface load and "// &
                           "the cavity is unvalidated there.")
         has_error = .true.
      end if
      if (cfg%ocean%bt%bt_halo > 0) then
         call report_error("[ocean.cavity_dyn] enable=true is mutually "// &
                           "exclusive with [ocean.bt] bt_halo > 0: the "// &
                           "wide-halo BT solve is not proven against the "// &
                           "ice-base datum (z_draft, the ice-load eta_forcing "// &
                           "and the shelf geometry), so it stays refused.")
         has_error = .true.
      end if
      ! --- mutually exclusive capabilities ---
      if (cfg%ocean%wetdry%enable) then
         call report_error("[ocean.cavity_dyn] enable=true is mutually "// &
                           "exclusive with [ocean.wetdry] enable: both decide "// &
                           "whether a column can carry water, from different "// &
                           "thresholds.")
         has_error = .true.
      end if
      if (cfg%ocean%porous%enable) then
         call report_error("[ocean.cavity_dyn] enable=true is mutually "// &
                           "exclusive with [ocean.porous] enable: both narrow "// &
                           "the same faces from static geometry and the "// &
                           "combination is unvalidated.")
         has_error = .true.
      end if
      ! Both sea-ice schemes treat the shelf as land (`ice_cgrid%hm`, `ice%ice_mask`).  Two limits are
      ! SIS2's own.
      if (cfg%ocean%ice%enable .and. .not. ice_scheme_is_cice(cfg)) then
         if (.not. cfg%ocean%forcing%enable_components) then
            call report_error("[ocean.cavity_dyn] enable=true with [ocean.ice] "// &
                              "scheme='sis2' requires [ocean.forcing] "// &
                              "enable_components=true: without the component set "// &
                              "the ice overwrites the net surface flux, and the "// &
                              "shelf's cover is applied when the components are "// &
                              "assembled.")
            has_error = .true.
         end if
         if (cfg%ocean%bulk_flux%enable) then
            call report_error("[ocean.cavity_dyn] enable=true with [ocean.ice] "// &
                              "scheme='sis2' is refused with [ocean.bulk_flux] "// &
                              "enable=true: that combination has not been "// &
                              "tested.  Use scheme='cice'.")
            has_error = .true.
         end if
      end if
      if (cfg%ocean%tides%enable .and. cfg%ocean%tides%use_sal) then
         call report_error("[ocean.cavity_dyn] enable=true is mutually "// &
                           "exclusive with [ocean.tides] use_sal: the scalar "// &
                           "SAL elevation is beta_sal*bt_eta, and under the cavity "// &
                           "datum bt_eta is the departure from the LOADED "// &
                           "equilibrium, not the sea-surface elevation the SAL "// &
                           "response is defined on.  The body tide itself "// &
                           "(enable alone) is datum-independent and allowed.")
         has_error = .true.
      end if
      ! --- honest-inertness warnings (the house rule: warn, do not refuse) ---
      if (trim(adjustl(cfg%ocean%cavity_dyn%draft_config)) == "none") then
         call logger%warning("[ocean.cavity_dyn] enable=true with "// &
                             "draft_config='none': z_draft is identically zero, so "// &
                             "bt_H_ref = b and the run is bit-identical to a "// &
                             "cavity-free one.")
      end if
      ! Design Q4: WARN, do not refuse, on cavity x in_eos=.false.  The
      ! load is depth-uniform in `pa`, so the rest and equivalence
      ! gates pass either way; what is wrong without `in_eos` is the
      ! THERMOBARICITY, and only a pressure-dependent EOS has any.  A
      ! linear EOS is pressure-blind, so there the knob is honestly
      ! inert and there is nothing to warn about.
      if (.not. cfg%ocean%psurf%in_eos .and. &
          trim(adjustl(cfg%ocean%eos%eos)) /= "linear") then
         call logger%warning("[ocean.cavity_dyn] enable=true with a "// &
                             "NONLINEAR equation of state ([ocean.eos] eos='"// &
                             trim(adjustl(cfg%ocean%eos%eos))//"') but without "// &
                             "[ocean.psurf] in_eos=true: the in-situ EOS "// &
                             "pressure still starts at 0 Pa at the ice base, so "// &
                             "the EOS ignores up to ~5e6 Pa of ice load (wrong "// &
                             "thermobaricity, wrong freezing point).  Harmless "// &
                             "for the rest and equivalence gates; not for a "// &
                             "production cavity.")
         ! `in_eos` is refused with any sea ice (the [ocean.psurf] block above).
         if (cfg%ocean%ice%enable) then
            call logger%warning("[ocean.cavity_dyn] with [ocean.ice] enable=true: do "// &
                                "not set [ocean.psurf] in_eos=true to cure the "// &
                                "previous warning, it is refused with sea ice.  A "// &
                                "cavity beside sea ice has no ice load in a "// &
                                "nonlinear EOS in this version.")
         end if
      end if
   end subroutine validate_cavity_exclusions

   subroutine validate_cavity_melt(cfg, has_error)
      !! Ice-shelf basal melt.
      use rdb_eos, only: parse_ts_convention, TS_CONS_ABS
      use rdb_ocean_cavity_melt, only: parse_cavity_exchange_law, parse_cavity_ice_mode, &
                                       CAVITY_LAW_INVALID, CAVITY_LAW_CONST_GAMMA, CAVITY_LAW_HJ99, &
                                       CAVITY_LAW_YUNG25, CAVITY_ICE_INVALID, &
                                       CAVITY_ICE_INSULATING, CAVITY_ICE_ADV_DIFF, &
                                       parse_cavity_freshwater, parse_cavity_volume_comp, &
                                       CAVITY_FW_INVALID, CAVITY_FW_MASS, CAVITY_VC_INVALID, &
                                       CAVITY_VC_UNIFORM_OPEN
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! ---- Ice-shelf basal melt, v1 scope (Phase 2b) ----
      ! Every restriction fails loud.  One of them exists because a piece
      ! of the coupling is NOT in this slice: there is no per-cell cover
      ! mask on the atmospheric forcing yet, and leaving that silently
      ! half-wired would run an atmosphere through several hundred metres
      ! of solid ice.  The interface pressure is NOT such a gap — the
      ! cavity assembles `ms%p_top = p_ice_ref + sf%p_surf` (P5.2) and
      ! the melt liquidus is its third consumer.
      if (.not. cfg%ocean%cavity_melt%enable) return

      if (.not. cfg%ocean%cavity_dyn%enable) then
         call report_error("[ocean.cavity_melt] enable=true requires "// &
                           "[ocean.cavity_dyn] enable=true  The melt "// &
                           "interface stands on that group's geometry: without a "// &
                           "draft there is no ice base, cover_frac is identically "// &
                           "zero and the kernel would never be called.")
         has_error = .true.
      end if
      ! Under cons_abs the melt solver carries its own isomip liquidus (`cavity_liquidus_eos`)
      ! and never reads `tfreeze_set`, which then matters only to frazil and sea ice.
      if (trim(adjustl(cfg%ocean%eos%tfreeze_set)) /= "isomip" .and. &
          parse_ts_convention(cfg%ocean%eos%ts_convention) /= TS_CONS_ABS) then
         call report_error("[ocean.cavity_melt] enable=true requires "// &
                           "[ocean.eos] tfreeze_set='isomip' (got '"// &
                           trim(adjustl(cfg%ocean%eos%tfreeze_set))//"').  The "// &
                           "two shipped liquidi differ by ~0.03 degC at S = 34.5, "// &
                           "which is enough to flip the SIGN of the basal melt "// &
                           "rate over a 0.03 degC band of far-field temperature — "// &
                           "the sea-ice set is not a defensible default for a "// &
                           "cavity.")
         has_error = .true.
      end if
      if (.not. cfg%ocean%forcing%enable_components) then
         call report_error("[ocean.cavity_melt] enable=true requires "// &
                           "[ocean.forcing] enable_components=true  The melt "// &
                           "fluxes are delivered as the OWNED components "// &
                           "heat_cavity/salt_cavity, which are allocated only "// &
                           "with the component set, and only "// &
                           "ocean_surface_flux_assemble folds them into "// &
                           "Q_heat/Q_salt.  Writing Q_heat/Q_salt directly is "// &
                           "refused by the fill contract — the sea-ice coupler "// &
                           "full-overwrites those.")
         has_error = .true.
      end if
      block
         integer :: melt_law_code, melt_ice_code
         melt_law_code = parse_cavity_exchange_law(cfg%ocean%cavity_melt%exchange_law)
         select case (melt_law_code)
         case (CAVITY_LAW_CONST_GAMMA, CAVITY_LAW_HJ99, CAVITY_LAW_YUNG25)
            continue
         case (CAVITY_LAW_INVALID)
            call report_error("[ocean.cavity_melt] exchange_law = '"// &
                              trim(adjustl(cfg%ocean%cavity_melt%exchange_law))// &
                              "' is not recognised (shipped: const_gamma, hj99, "// &
                              "yung25).")
            has_error = .true.
         case default
            call report_error("[ocean.cavity_melt] exchange_law = '"// &
                              trim(adjustl(cfg%ocean%cavity_melt%exchange_law))// &
                              "' is RESERVED, not implemented "// &
                              "(CAVITY_MELT_NOT_IMPLEMENTED).  Its enum value is "// &
                              "nailed down so adding it later is not a "// &
                              "renumbering, and the Python prototype has it, but "// &
                              "no Fortran physics ships.  Shipped: const_gamma, "// &
                              "hj99, yung25.")
            has_error = .true.
         end select
         ! Holland & Jenkins (1999) eq. (15) p. 1792 takes
         ! `ln(u* xi_N eta*^2 / (|f| h_nu))` and eq. (18) divides by
         ! `f L_O`: the law does not exist on the equator.  The
         ! per-column check over the covered cells is taken at
         ! configure (`configure_ocean_cavity_melt`), where f_centre
         ! exists; here we can only catch the whole-domain f = 0 case,
         ! and catching it early is worth the duplication.
         if (melt_law_code == CAVITY_LAW_HJ99) then
            if (cfg%coriolis_f == 0.0_wp .and. &
                cfg%ocean%topo%coriolis_beta == 0.0_wp) then
               call report_error("[ocean.cavity_melt] exchange_law='hj99' on an "// &
                                 "f = 0 grid (coriolis_f = 0, coriolis_beta = 0). "// &
                                 "Holland & Jenkins (1999) eq. (15) takes "// &
                                 "ln(.../|f| h_nu) and eq. (18) divides by f*L_O, "// &
                                 "so the law has no value there — the same "// &
                                 "fail-loud stance [ocean.vmix] bkgnd_henyey "// &
                                 "takes on a cartesian grid.  Use "// &
                                 "exchange_law='const_gamma' or set a Coriolis "// &
                                 "parameter.")
               has_error = .true.
            end if
         end if
         melt_ice_code = parse_cavity_ice_mode(cfg%ocean%cavity_melt%ice_conduction)
         select case (melt_ice_code)
         case (CAVITY_ICE_INSULATING, CAVITY_ICE_ADV_DIFF)
            continue
         case (CAVITY_ICE_INVALID)
            call report_error("[ocean.cavity_melt] ice_conduction = '"// &
                              trim(adjustl(cfg%ocean%cavity_melt%ice_conduction))// &
                              "' is not recognised (shipped: insulating, "// &
                              "adv_diff).")
            has_error = .true.
         case default
            call report_error("[ocean.cavity_melt] ice_conduction = '"// &
                              trim(adjustl(cfg%ocean%cavity_melt%ice_conduction))// &
                              "' is RESERVED, not implemented "// &
                              "(CAVITY_MELT_NOT_IMPLEMENTED).  The steady "// &
                              "diffusive form makes q_ice independent of m_mass, "// &
                              "so sign(m) = sign(T*) no longer holds and the "// &
                              "pre-solve melt/freeze branch has to be revisited — "// &
                              "it is not a coefficient change.")
            has_error = .true.
         end select
      end block
      if (cfg%ocean%cavity_melt%gamma_t <= 0.0_wp) then
         call report_error("[ocean.cavity_melt] gamma_t must be > 0 (it "// &
                           "multiplies u* to give the heat exchange velocity; "// &
                           "zero is identically zero melt, which is what "// &
                           "enable=false is for).")
         has_error = .true.
      end if
      if (cfg%ocean%cavity_melt%gamma_s >= 0.0_wp .and. &
          cfg%ocean%cavity_melt%gamma_s <= 0.0_wp) then
         call report_error("[ocean.cavity_melt] gamma_s = 0 is refused: the "// &
                           "three-equation form divides by gamma_s.  Leave it "// &
                           "NEGATIVE (the default) to take the ISOMIP+ "// &
                           "gamma_t/35, or set a positive value.")
         has_error = .true.
      end if
      if (cfg%ocean%cavity_melt%far_field_depth <= 0.0_wp) then
         call report_error("[ocean.cavity_melt] far_field_depth must be > 0 m "// &
                           "(it is the thickness the far-field T/S/u are averaged "// &
                           "over; zero would sample nothing).")
         has_error = .true.
      end if
      ! Real freshwater MASS (`freshwater="mass"`) moves the meltwater as a Boussinesq volume on
      ! the top layer. Two envelope holes are refused by name, since each would desync the mass
      ! source from the machinery that owns `h_layer(:,:,nz)`:
      !   * dynamic wet/dry re-decides the wet columns each step, and its positive-definite
      !     outflow limiter is another writer of top-layer thickness; composing them needs the
      !     limiter to see the melt volume;
      !   * a windowed tracer-advection ratio > 1 freezes `c` for `ratio` steps while `h` keeps
      !     moving, so the mass-form dilution would act on a deliberately stale tracer load.
      block
         integer :: fw_code, vc_code
         fw_code = parse_cavity_freshwater(cfg%ocean%cavity_melt%freshwater)
         vc_code = parse_cavity_volume_comp(cfg%ocean%cavity_melt%volume_compensation)
         if (fw_code == CAVITY_FW_INVALID) then
            call report_error("[ocean.cavity_melt] freshwater = '"// &
                              trim(adjustl(cfg%ocean%cavity_melt%freshwater))// &
                              "' is not recognised (shipped: virtual, mass).")
            has_error = .true.
         end if
         if (vc_code == CAVITY_VC_INVALID) then
            call report_error("[ocean.cavity_melt] volume_compensation = '"// &
                              trim(adjustl(cfg%ocean%cavity_melt%volume_compensation))// &
                              "' is not recognised (shipped: none, "// &
                              "uniform_open_ocean).")
            has_error = .true.
         end if
         if (fw_code == CAVITY_FW_MASS) then
            if (cfg%ocean%wetdry%enable) then
               call report_error("[ocean.cavity_melt] freshwater='mass' is "// &
                                 "refused with [ocean.wetdry] enable=true  "// &
                                 "Wet/dry owns the other top-layer thickness "// &
                                 "source (its positive-definite outflow limiter) "// &
                                 "and re-decides per step which columns hold "// &
                                 "water; composing the two needs the limiter to "// &
                                 "see the melt volume.  Follow-up: "// &
                                 "'cavity real freshwater under wet/dry'.")
               has_error = .true.
            end if
            if (cfg%ocean%vmix%dt_tracer_advect_ratio > 1) then
               call report_error("[ocean.cavity_melt] freshwater='mass' is "// &
                                 "refused with [ocean.vmix] "// &
                                 "dt_tracer_advect_ratio > 1.  The windowed drain "// &
                                 "holds c fixed for the window while h keeps "// &
                                 "moving, so the dilution the mass form relies on "// &
                                 "would act on a deliberately stale tracer load.  "// &
                                 "Follow-up: 'cavity real freshwater under the "// &
                                 "windowed tracer-advect drain'.")
               has_error = .true.
            end if
         end if
         if (vc_code == CAVITY_VC_UNIFORM_OPEN .and. fw_code /= CAVITY_FW_MASS) then
            call report_error("[ocean.cavity_melt] volume_compensation="// &
                              "'uniform_open_ocean' requires freshwater='mass'.  "// &
                              "The virtual form adds no volume, so there is "// &
                              "nothing to compensate and the sink would be a "// &
                              "pure, unexplained mass loss.")
            has_error = .true.
         end if
      end block
      ! Cover mask (atmospheric forcing masked per cell):
      ! * wind pair: masked face-wise at configure (`ocean_surface_stress_apply_cover`), which
      !   also silences the implicit vdiff stress fold and the MLE front sampler and refreshes
      !   `stress_mag`, so KPP/EPBL `u*` is zero-wind under cover;
      ! * `q_heat`/`q_salt`, bands, mass-flux enthalpies and `salt_flux`: masked in
      !   `ocean_surface_flux_assemble` (cover-aware twin), so KPP/EPBL `B_0` reads the masked
      !   values;
      ! * shortwave penetration and surface restoring carry the factor themselves. `[ocean.psurf]
      !   enable` is not refused: the cavity is the `ms%p_top` producer, so the seam composes
      !   with the ice load rather than clobbering it.

      ! (E4) Constant α/β under a NONLINEAR EOS in a cavity — a WARNING,
      ! deliberately, not a refusal.  ISOMIP+ prescribes the LINEAR EOS
      ! (Asay-Davis et al. 2016 Table 4), and there the constants ARE
      ! that EOS's exact coefficients, so every shipped cavity input
      ! is unaffected and must keep running untouched.  Under Wright or
      ! Roquet the pair is a constant stand-in for a coefficient that
      ! collapses toward zero at the freezing point and roughly doubles
      ! by 1000 dbar — exactly the corner a cavity sits in.
      if (trim(adjustl(cfg%ocean%vmix%buoyancy_coeffs)) == "constant" .and. &
          trim(adjustl(cfg%ocean%eos%eos)) /= "linear") then
         call logger%warning("[ocean.cavity_melt] enable=true with a "// &
                             "NONLINEAR EOS ([ocean.eos] eos='"// &
                             trim(adjustl(cfg%ocean%eos%eos))//"') but "// &
                             "[ocean.vmix] buoyancy_coeffs='constant'.  The "// &
                             "KPP surface buoyancy flux B_0 and the "// &
                             "double-diffusion density ratio will size the "// &
                             "melt-driven buoyancy with the SCALAR "// &
                             "[ocean.ic] alpha_T/beta_S, not with the "// &
                             "derivatives of the density this run actually "// &
                             "integrates.  Near the freezing point thermal "// &
                             "expansion is several times smaller than at 10 degC "// &
                             "and grows strongly with pressure, so the boundary "// &
                             "layer under the shelf can be mis-sized (and in the "// &
                             "cold-fresh corner mis-signed).  Set "// &
                             "buoyancy_coeffs='eos' unless you are reproducing a "// &
                             "constant-coefficient reference.")
      end if
   end subroutine validate_cavity_melt

   subroutine validate_top_drag_wetdry(cfg, has_error)
      !! Ice-shelf top drag and wetting/drying.
      use rdb_constants, only: VCOORD_SIGMA, VCOORD_EULERIAN_Z
      use rdb_ocean_top_drag, only: parse_tdrag_variant, tdrag_variant_is_implemented, &
                                    TDRAG_LINEAR, TDRAG_QUADRATIC
      use rdb_vcoord, only: parse_vcoord_type
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! ---- Ice-shelf TOP drag ([ocean.tdrag], Phase 4a) ----
      ! Default off ⇒ this whole block is skipped and every path is
      ! bit-identical.  Every restriction below fails loud: a top drag
      ! that is silently inert (no cover, no coefficient) is worse than
      ! no top drag, because a cavity circulation would then be
      ! frictionless at the ice and LOOK like it was damped.
      if (cfg%ocean%tdrag%enable) then
         if (.not. cfg%ocean%cavity_dyn%enable) then
            call report_error("[ocean.tdrag] enable=true requires "// &
                              "[ocean.cavity_dyn] enable=true  The top drag "// &
                              "stands on that group's geometry: without a draft "// &
                              "there is no ice base, cover_frac is identically zero, "// &
                              "and every face mask would be zero — an inert kernel "// &
                              "with a cost.  An OPEN surface's momentum boundary "// &
                              "condition is the wind stress ([ocean.topo] "// &
                              "wind_config), not a drag.")
            has_error = .true.
         end if
         block
            integer :: tdrag_code
            tdrag_code = parse_tdrag_variant(cfg%ocean%tdrag%form)
            if (.not. tdrag_variant_is_implemented(tdrag_code)) then
               call report_error("[ocean.tdrag] form = '"// &
                                 trim(adjustl(cfg%ocean%tdrag%form))// &
                                 "' is not recognised (quadratic|linear).  The two "// &
                                 "forms take coefficients of DIFFERENT dimensions "// &
                                 "(cd dimensionless, r in 1/s), so a typo cannot be "// &
                                 "defaulted.")
               has_error = .true.
            else if (tdrag_code == TDRAG_QUADRATIC .and. cfg%ocean%tdrag%cd <= 0.0_wp) then
               call report_error("[ocean.tdrag] form='quadratic' requires cd > 0 "// &
                                 "(ISOMIP+ prescribes 2.5e-3).  cd = 0 is an "// &
                                 "identically zero drag, which is what enable=false "// &
                                 "is for.")
               has_error = .true.
            else if (tdrag_code == TDRAG_LINEAR .and. cfg%ocean%tdrag%r <= 0.0_wp) then
               call report_error("[ocean.tdrag] form='linear' requires r > 0 "// &
                                 "(1/s).  r = 0 is an identically zero drag, which "// &
                                 "is what enable=false is for.")
               has_error = .true.
            end if
            ! ---- ONE drag coefficient for momentum and melt ----
            ! MOM6 carries two independent top-drag coefficients (one in
            ! the momentum BC, one in the melt u*); we deliberately do
            ! not.  A cavity in which the ice base takes momentum out of
            ! the flow at one C_d and reports a friction velocity built
            ! on another is not a closure, it is two closures sharing a
            ! boundary.  So: when both groups are on, the melt slot TAKES
            ! its C_d from this group (`configure_ocean_cavity_melt`), and
            ! a user who set both to DIFFERENT values is told rather than
            ! silently overridden.
            if (cfg%ocean%cavity_melt%enable .and. tdrag_code == TDRAG_QUADRATIC) then
               if (cfg%ocean%cavity_melt%cdrag_top /= cfg%ocean%tdrag%cd) then
                  call report_error("[ocean.tdrag] cd = "// &
                                    to_string(cfg%ocean%tdrag%cd)//" and "// &
                                    "[ocean.cavity_melt] cdrag_top = "// &
                                    to_string(cfg%ocean%cavity_melt%cdrag_top)// &
                                    " disagree.  There is ONE ice-base drag "// &
                                    "coefficient in this model: the same C_d sets "// &
                                    "the momentum sink and the melt friction "// &
                                    "velocity u* = sqrt(C_d*(U^2 + u_tide^2)).  Set "// &
                                    "them equal (or leave cdrag_top at its default "// &
                                    "and set [ocean.tdrag] cd alone).")
                  has_error = .true.
               end if
            end if
            if (cfg%ocean%cavity_melt%enable .and. tdrag_code == TDRAG_LINEAR) then
               call logger%warning("[ocean.tdrag] form='linear' with "// &
                                   "[ocean.cavity_melt] enable=true: the melt "// &
                                   "friction velocity is quadratic by construction "// &
                                   "(u* = sqrt(C_d*(U^2 + u_tide^2))), so it keeps "// &
                                   "its own cdrag_top and the momentum sink uses r. "// &
                                   "The two boundary conditions are then NOT the "// &
                                   "same closure — intended for analytic work only.")
            end if
         end block
      end if
      ! ---- Dynamic wetting/drying v1 scope ----
      if (cfg%ocean%wetdry%heat_full_depth > 0.0_wp) then
         if (.not. cfg%ocean%wetdry%enable) then
            call report_error("[ocean.wetdry] heat_full_depth > 0 requires enable=true "// &
                              "(it would be silently ignored)")
            has_error = .true.
         else if (cfg%ocean%wetdry%heat_full_depth <= cfg%ocean%wetdry%dry_depth) then
            call report_error("[ocean.wetdry] heat_full_depth must exceed dry_depth: a "// &
                              "column below dry_depth takes no surface heat, so the ramp "// &
                              "would never act")
            has_error = .true.
         end if
         if (cfg%ocean%ice%enable) then
            call report_error("[ocean.wetdry] heat_full_depth > 0 is refused with sea ice "// &
                              "([ocean.ice] enable=true): the ice-ocean heat exchange rides the "// &
                              "same flux, and scaling it would lose heat the ice already counted")
            has_error = .true.
         end if
      end if
      ! Every restriction fails loud: silently running wet/dry outside its
      ! validated envelope is the coastal ZSTAR_FULL salt-leak foot-gun class.
      if (cfg%ocean%wetdry%enable) then
         if (.not. (cfg%ocean%wetdry%rewet_depth > cfg%ocean%wetdry%dry_depth &
                    .and. cfg%ocean%wetdry%dry_depth > 0.0_wp)) then
            call report_error("[ocean.wetdry] requires rewet_depth > dry_depth > 0 "// &
                              "(hysteresis band; equal thresholds flip-flop the front)")
            has_error = .true.
         end if
         ! v1 restriction: sigma only. On sigma all layers scale to zero TOGETHER as D -> 0, so a
         ! dry column is just "all layers vanished". ZSTAR_FULL bed layers pinch independently of
         ! the surface, the argument fails, and an intertidal salt leak would compound. `zstar` is
         ! refused too: as MOM6 z* it carries `zstar_h_min` bed fillers where the wet/dry seed
         ! assumes an emerged column, and its dilation is floored at a dry column; unvalidated.
         ! Parse the value, do not string-compare: the vcoord string has aliases ("z-star", "SIGMA",
         ! ...).
         block
            integer :: wd_vcoord_code
            wd_vcoord_code = parse_vcoord_type(cfg%vcoord_type, &
                                               default_code=VCOORD_EULERIAN_Z)
            if (.not. (wd_vcoord_code == VCOORD_SIGMA)) then
               call report_error("[ocean.wetdry] enable=true supports "// &
                                 "vcoord_type='sigma' only — got '"// &
                                 trim(cfg%vcoord_type)//"' (ZSTAR_FULL bed layers "// &
                                 "pinch independently; 'zstar' is MOM6 z* with bed "// &
                                 "fillers below the wet/dry emerged-column floor; "// &
                                 "other coords unvalidated)")
               has_error = .true.
            end if
         end block
         ! Positive-definite continuity composes its own per-layer outflux
         ! limiter; wet/dry owns the barotropic drying limiter.  The two
         ! positivity machineries have not been reconciled (v1) — fail loud
         ! rather than run both over the same faces.
         if (cfg%ocean%continuity%positive_definite) then
            call report_error("[ocean.wetdry] enable=true is mutually "// &
                              "exclusive with [ocean.continuity] "// &
                              "positive_definite=true (wet/dry owns its own "// &
                              "barotropic limiter; composition deferred)")
            has_error = .true.
         end if
         ! Layer-side positivity is the continuity-PPM limiter's job — the BT
         ! limiter bounds the column, ppm_limit_pos bounds each layer.
         if (.not. cfg%ocean%continuity%ppm_limit_pos) then
            call report_error("[ocean.wetdry] enable=true requires "// &
                              "[ocean.continuity] ppm_limit_pos=true "// &
                              "(per-layer positivity under drying transports)")
            has_error = .true.
         end if
         ! The BT_cont / upstream-h Pass-1 flux branches are not composed
         ! with the wet/dry upwind+limiter branch in v1 (each replaces the
         ! same face-thickness logic).
         if (cfg%ocean%bt%use_cont_type .or. cfg%ocean%bt%upstream_h_face) then
            call report_error("[ocean.wetdry] enable=true is mutually "// &
                              "exclusive with [ocean.bt] use_cont_type / "// &
                              "upstream_h_face (all three replace the BT Pass-1 "// &
                              "face thickness; composition deferred)")
            has_error = .true.
         end if
         ! Wet/dry needs the split solver: the limiter lives in the BT substep.
         if (cfg%ocean%bt%n_inner < 1 .and. .not. bt_split_derived(cfg%ocean%bt)) then
            call report_error("[ocean.wetdry] enable=true requires the "// &
                              "split-explicit solver ([ocean.bt] n_inner >= 1 "// &
                              "or auto_n_inner=true)")
            has_error = .true.
         end if
         ! Surface-flux composition: only the MAIN heat/salt deposit is
         ! dynamic-mask gated in v1.  sw_pen removes the surface deposit
         ! and re-adds a distributed profile — on a masked (dry) column
         ! it would remove heat that was never added; the restoring
         ! piston rate lambda = piston/h_top and geothermal's bed deposit
         ! blow up on a ~0-thickness sliver.  All three mis-compose:
         ! fail loud, defer the gated variants.
         if (cfg%ocean%thermo%sw_pen_frac > 0.0_wp) then
            call report_error("[ocean.wetdry] enable=true does not yet "// &
                              "compose with shortwave penetration "// &
                              "([ocean.thermo] sw_pen_frac > 0): the additive "// &
                              "correction would withdraw a surface deposit the "// &
                              "dry-column mask never made")
            has_error = .true.
         end if
         if (cfg%ocean%restore%enable_restore_temp .or. &
             cfg%ocean%restore%enable_restore_salt) then
            call report_error("[ocean.wetdry] enable=true does not yet "// &
                              "compose with surface restoring ([ocean.restore]): "// &
                              "the piston rate lambda = piston/h_top diverges on a "// &
                              "drying column")
            has_error = .true.
         end if
         if (cfg%ocean%geothermal%enable) then
            call report_error("[ocean.wetdry] enable=true does not yet "// &
                              "compose with geothermal heating "// &
                              "([ocean.geothermal]): the bed deposit blows up "// &
                              "a dried column's vanished bed layer")
            has_error = .true.
         end if
      end if
   end subroutine validate_top_drag_wetdry

   subroutine validate_restore_pseudo_salt(cfg, has_error)
      !! Surface salinity restoring and the pseudo-salt tracer.
      use rdb_ocean_pseudo_salt, only: pseudo_salt_conflicts_restore, pseudo_salt_conflicts_ice, &
                                       pseudo_salt_needs_thermo_warning
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! ---- [ocean.restore]: file-based SSS restoring ----
      ! Every sss_* knob is inert without `sss_file`; a knob that would be
      ! silently ignored is refused instead.
      if (len_trim(cfg%ocean%restore%sss_file) > 0) then
#ifdef RDB_NO_NETCDF
         call report_error("[ocean.restore] sss_file requires a NetCDF build "// &
                           "(RDB_ENABLE_NETCDF=ON); the reader is compiled out here")
         has_error = .true.
#endif
         if (.not. cfg%ocean%restore%enable_restore_salt) then
            call report_error("[ocean.restore] sss_file is set but "// &
                              "enable_restore_salt = false")
            has_error = .true.
         end if
         if (cfg%ocean%restore%piston_s <= 0.0_wp) then
            call report_error("[ocean.restore] sss_file needs piston_s > 0 "// &
                              "(OM3 FLUXCONST, m/day)")
            has_error = .true.
         end if
         if (len_trim(cfg%ocean%restore%sss_var) == 0) then
            call report_error("[ocean.restore] sss_file is set but sss_var is blank")
            has_error = .true.
         end if
         if (.not. cfg%ocean%restore%sss_as_sflux) then
            call report_error("[ocean.restore] sss_file needs sss_as_sflux = true: "// &
                              "the salt-flux form is the only file restoring form "// &
                              "(there is no virtual-precipitation form)")
            has_error = .true.
         end if
         if (cfg%ocean%restore%sss_time_cyclic .and. &
             cfg%ocean%restore%sss_cycle_period <= 0.0_wp) then
            call report_error("[ocean.restore] sss_time_cyclic = true needs "// &
                              "sss_cycle_period > 0")
            has_error = .true.
         end if
         if (cfg%ocean%restore%sss_adjust_by_scaling .and. &
             .not. cfg%ocean%restore%sss_adjust_net_zero) then
            call report_error("[ocean.restore] sss_adjust_by_scaling = true "// &
                              "needs sss_adjust_net_zero = true")
            has_error = .true.
         end if
         select case (trim(cfg%ocean%restore%sss_convention))
         case ("model", "practical")
         case default
            call report_error("[ocean.restore] sss_convention = '"// &
                              trim(cfg%ocean%restore%sss_convention)// &
                              "' is not recognised (allowed: model, practical)")
            has_error = .true.
         end select
      else
         if (cfg%ocean%restore%sss_adjust_net_zero .or. &
             cfg%ocean%restore%sss_adjust_by_scaling .or. &
             cfg%ocean%restore%max_delta_sss < 999.0_wp) then
            call report_error("[ocean.restore] max_delta_sss / sss_adjust_net_zero / "// &
                              "sss_adjust_by_scaling act on the file restoring only; "// &
                              "set sss_file (the scalar target path ignores them)")
            has_error = .true.
         end if
      end if
      ! ---- Pseudo-salt: fail-loud exclusions ----
      ! Pseudo-salt's contract is "receives EXACTLY the operators salinity
      ! receives" (PR-28).  SSS piston restoring and sea-ice frazil/basal
      ! salt exchange are salinity sources this PR does NOT mirror into
      ! pseudo-salt — an un-mirrored source would make the deviation
      ! diagnostic (pseudo_salt - S) measure that source instead of the
      ! passive-transport-path error it exists to isolate.  Abort rather
      ! than silently ship a lying diagnostic.
      if (pseudo_salt_conflicts_restore(cfg%ocean%tracers%enable_pseudo_salt, &
                                        cfg%ocean%restore%enable_restore_salt)) then
         call report_error("[ocean.tracers] enable_pseudo_salt=true does not "// &
                           "compose with [ocean.restore] enable_restore_salt=true "// &
                           "(SSS piston restoring): the deviation diagnostic would "// &
                           "measure the un-mirrored restoring term, not the "// &
                           "passive-transport-path error")
         has_error = .true.
      end if
      if (pseudo_salt_conflicts_ice(cfg%ocean%tracers%enable_pseudo_salt, &
                                    cfg%ocean%ice%enable)) then
         call report_error("[ocean.tracers] enable_pseudo_salt=true does not "// &
                           "compose with [ocean.ice] enable=true: sea-ice "// &
                           "frazil/basal salt exchange is an un-mirrored salinity "// &
                           "source that would corrupt the deviation diagnostic")
         has_error = .true.
      end if
      if (pseudo_salt_needs_thermo_warning(cfg%ocean%tracers%enable_pseudo_salt, &
                                           cfg%ocean%thermo%enable_thermodynamics)) then
         call logger%warning("[ocean.tracers] enable_pseudo_salt=true with "// &
                             "[ocean.thermo] enable_thermodynamics=false: "// &
                             "pseudo-salt will never receive the surface salt flux "// &
                             "or KPP non-local mirrors, so it measures pure "// &
                             "advection/diffusion transport only — a legitimate "// &
                             "but narrower use of the diagnostic")
      end if
   end subroutine validate_restore_pseudo_salt

   subroutine validate_sea_ice(cfg, has_error)
      !! Sea-ice slot, frazil and category transport.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! ---- Sea-ice: whole-slot envelope (applies to enable=.true.) ----
      ! The sea ice runs on the ocean's decomposition: the category state,
      ! the EVP ice velocity and the blended surface stress are
      ! halo-exchanged (`engine_step_ice`) and, on a tripolar north fold,
      ! folded across the seam through the same px-aware fold dispatcher
      ! as the ocean state (A7, #143), so a folded grid runs on any px.
      if (cfg%ocean%ice%enable) then
         ! Sea ice is performance-tuned for global, ice-covered basins, not
         ! for regional/coastal runs: it runs every outer step over the whole
         ! grid, ice-free cells included.  Warn loudly so it is never mistaken
         ! for a free rider on a coastal run.
         call logger%warning("=====================================================")
         call logger%warning("[ocean.ice] enable=true: SEA ICE IS ON.")
         call logger%warning("Sea ice is performance-tuned for GLOBAL, ice-covered "// &
                             "simulations. Expect it to be SLOW on regional/coastal "// &
                             "domains where most of the grid is ice-free.")
         call logger%warning("=====================================================")
      end if
      if (cfg%ocean%ice%pressure_dependent_frazil .and. .not. cfg%ocean%ice%frazil_column) then
         call report_error("[ocean.ice] pressure_dependent_frazil=true requires "// &
                           "frazil_column=true (the surface-only clamp is at p=0 by "// &
                           "construction)")
         has_error = .true.
      end if
      if (cfg%ocean%ice%hfreeze /= -1.0_wp) then
         if (.not. (cfg%ocean%ice%hfreeze > 0.0_wp)) then
            call report_error("[ocean.ice] hfreeze must be > 0 (m) or exactly -1 (off)")
            has_error = .true.
         else if (.not. cfg%ocean%ice%enable) then
            call report_error("[ocean.ice] hfreeze > 0 requires enable=true "// &
                              "(the melt potential is handed to the ice model)")
            has_error = .true.
         end if
      end if
      if (cfg%ocean%ice%frazil_column .and. .not. cfg%ocean%ice%enable) then
         call report_error("[ocean.ice] frazil_column=true requires enable=true "// &
                           "(frazil is handed to the ice model)")
         has_error = .true.
      end if
      ! ---- Sea-ice PR 4b: category ice transport envelope ----
      ! `transport=.true.` is a request to run `ice_transport_step` every
      ! thermo window; the v1 envelope excludes configurations the kernel
      ! does not (yet) handle — fail loud rather than silently produce a
      ! wrong/unstable answer.
      if (cfg%ocean%ice%transport) then
         if (.not. cfg%ocean%ice%enable) then
            call report_error("[ocean.ice] transport=true requires "// &
                              "enable=true (the ice slot must be live)")
            has_error = .true.
         end if
         if (cfg%ocean%ice%ncat <= 1) then
            call report_error("[ocean.ice] transport=true requires ncat > 1 "// &
                              "(ncat==1 is the frozen legacy lumped mode — no ITD, "// &
                              "nothing to transport by category)")
            has_error = .true.
         end if
         ! The driver only reaches `ice_transport_step` inside the
         ! `enable_thermodynamics .and. is_thermo_step()` ice block, so
         ! `transport=.true.` with thermo off is a WORDLESS no-op — fail
         ! loud (house rule) instead.
         if (.not. cfg%ocean%thermo%enable_thermodynamics) then
            call report_error("[ocean.ice] transport=true requires "// &
                              "[ocean.thermo] enable_thermodynamics=true "// &
                              "(the transport call fires only on the thermo cadence)")
            has_error = .true.
         end if
         ! Periodic edges and more than one rank are both fine: the CAS
         ! masses and riding tracers are halo-exchanged (or, on one rank,
         ! wrapped) at the top of every advective substep, and a seam face
         ! is never zeroed as a wall (`rdb_ice_transport`).
         if (cfg%ocean%ice%adv_substeps < 1) then
            call report_error("[ocean.ice] adv_substeps must be >= 1")
            has_error = .true.
         end if
      end if
   end subroutine validate_sea_ice

   subroutine validate_sea_ice_dynamics(cfg, has_error)
      !! C-grid EVP dynamics and truncation knobs of the sea ice.
      use rdb_ice_config, only: ice_scheme_is_cice
      use rdb_ocean_boundary_types, only: ocean_bc_type_from_string, OBC_PERIODIC, OBC_WALL, &
                                          OBC_TRIPOLAR_FOLD
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! ---- Sea-ice PR 5: C-grid EVP dynamics envelope ----
      ! `dynamics=.true.` requests `ice_evp_step` every outer step; the v1
      ! envelope excludes configurations the kernel does not (yet) handle —
      ! fail loud rather than silently produce a wrong/unstable answer.
      ! EVP allows periodic edges (the ghost-wrap machinery in `rdb_ice_evp`
      ! mirrors the ocean's own periodic-wrap contract, as transport now
      ! does too); its edge envelope is its own, not a re-use of the
      ! transport block above.
      ! Multi-rank: the ice velocity is halo-exchanged every subcycle.
      if (cfg%ocean%ice%dynamics) then
         if (.not. cfg%ocean%ice%enable) then
            call report_error("[ocean.ice] dynamics=true requires "// &
                              "enable=true (the ice slot must be live)")
            has_error = .true.
         end if
         ! Every edge must be WALL or PERIODIC under the SIS2 ice, whose momentum solve has no notion of an
         ! open ice boundary. The CICE port has one (`[ocean.ice_obc]`); `ice_config_check` checks its edges.
         if (.not. ice_scheme_is_cice(cfg) .and. ( &
             .not. any(ocean_bc_type_from_string(cfg%ocean%bc%west) == &
                       [OBC_WALL, OBC_PERIODIC]) .or. &
             .not. any(ocean_bc_type_from_string(cfg%ocean%bc%east) == &
                       [OBC_WALL, OBC_PERIODIC]) .or. &
             .not. any(ocean_bc_type_from_string(cfg%ocean%bc%south) == &
                       [OBC_WALL, OBC_PERIODIC]) .or. &
             .not. any(ocean_bc_type_from_string(cfg%ocean%bc%north) == &
                       [OBC_WALL, OBC_PERIODIC, OBC_TRIPOLAR_FOLD]))) then
            call report_error("[ocean.ice] dynamics=true requires every "// &
                              "[ocean.bc] edge to be 'wall' or 'periodic' (the north "// &
                              "edge may also be 'tripolar_fold') under scheme='sis2'; "// &
                              "scheme='cice' supports open edges through [ocean.ice_obc]")
            has_error = .true.
         end if
         ! Tripolar north fold (A6, #164; multi-rank A7, #143): EVP folds the
         ! ice velocity every subcycle and recomputes its stencil one row past
         ! the seam, which needs two ghost rows.
         if (trim(cfg%ocean%bc%north) == "tripolar_fold" .and. cfg%nghost < 2) then
            call report_error("[ocean.ice] dynamics=true with north='tripolar_fold' "// &
                              "needs nghost >= 2 (the EVP stencil reads one row past "// &
                              "the fold line); nghost = "//to_string(cfg%nghost))
            has_error = .true.
         end if
         if (cfg%ocean%ice%evp_sub_steps < 1) then
            call report_error("[ocean.ice] evp_sub_steps must be >= 1")
            has_error = .true.
         end if
         ! Physical-parameter positivity guards — fail loud on a typo/garbage
         ! value that would silently produce a wrong or NaN rheology. `ec`
         ! allows 0 (the documented cavitating-fluid mode: `i_ec2` is forced
         ! to 0 in `rdb_ice_evp`), so it is guarded `>= 0`, not `> 0`.
         ! `tdamp` is legitimately sign-free (`< 0` selects the
         ! fraction-of-slow-step form) — no guard.
         if (cfg%ocean%ice%p0 <= 0.0_wp) then
            call report_error("[ocean.ice] p0 (ice-strength P*) must be > 0")
            has_error = .true.
         end if
         if (cfg%ocean%ice%c0 <= 0.0_wp) then
            call report_error("[ocean.ice] c0 (ice-strength C*) must be > 0")
            has_error = .true.
         end if
         if (cfg%ocean%ice%ec < 0.0_wp) then
            call report_error("[ocean.ice] ec (yield ellipticity) must be >= 0 "// &
                              "(0 = cavitating-fluid rheology)")
            has_error = .true.
         end if
         if (cfg%ocean%ice%cdw <= 0.0_wp) then
            call report_error("[ocean.ice] cdw (ice-ocean drag coefficient) must be > 0")
            has_error = .true.
         end if
         if (cfg%ocean%ice%rho_ocean <= 0.0_wp) then
            call report_error("[ocean.ice] rho_ocean (ice-drag reference density) "// &
                              "must be > 0")
            has_error = .true.
         end if
         if (cfg%ocean%ice%del_sh_min_scale <= 0.0_wp) then
            call report_error("[ocean.ice] del_sh_min_scale (viscosity-floor scale) "// &
                              "must be > 0")
            has_error = .true.
         end if
         ! Drift-only mode (dynamics without transport) has no CFL backstop
         ! on u_ice: transport's positivity abort is the only ice-velocity
         ! guard. Warn (NOT error — the envelope is unchanged); this
         ! combination is unvalidated.
         if (.not. cfg%ocean%ice%transport) then
            call logger%warning("[ocean.ice] dynamics=true without "// &
                                "transport=true: drift-only mode has no CFL backstop "// &
                                "on u_ice (transport's positivity abort is the only "// &
                                "ice-velocity guard) and is unvalidated")
         end if
         ! PR 36: the per-iteration clip needs a ceiling to clip to — SIS2's
         ! own triple gate (`do_trunc_its = CFL_check_its .and. CFL_trunc>0
         ! .and. dt_slow>0`) makes this combination a silent no-op; fail
         ! loud instead of silently reproducing SIS2's silence.
         if (cfg%ocean%ice%cfl_trunc_dyn_its .and. cfg%ocean%ice%cfl_trunc <= 0.0_wp) then
            call report_error("[ocean.ice] cfl_trunc_dyn_its=true requires "// &
                              "cfl_trunc > 0 (the per-iteration check needs a ceiling)")
            has_error = .true.
         end if
         ! SIS2 permits cfl_trunc > 1 but calls it unwise ("instability can
         ! occur past 0.5") — warn, do not fail loud.
         if (cfg%ocean%ice%cfl_trunc > 1.0_wp) then
            call logger%warning("[ocean.ice] cfl_trunc > 1.0 is permitted but unwise "// &
                                "(SIS2: 'instability can occur past 0.5')")
         end if
      end if

      ! ---- Sea-ice PR 36: cfl_trunc / cfl_trunc_dyn_its / project_ci ----
      ! require dynamics; a knob that only has meaning inside a disabled
      ! feature is a wordless no-op — fail loud instead (same pattern as
      ! a_face_stress below). Deliberately OUTSIDE the `if (dynamics)`
      ! envelope above: it must fire precisely when `dynamics` is false.
      if (cfg%ocean%ice%cfl_trunc > 0.0_wp .and. .not. cfg%ocean%ice%dynamics) then
         call report_error("[ocean.ice] cfl_trunc > 0 requires dynamics=true "// &
                           "(the knob only reaches the EVP velocity solve)")
         has_error = .true.
      end if
      if (cfg%ocean%ice%cfl_trunc_dyn_its .and. .not. cfg%ocean%ice%dynamics) then
         call report_error("[ocean.ice] cfl_trunc_dyn_its=true requires "// &
                           "dynamics=true (the knob only reaches the EVP velocity solve)")
         has_error = .true.
      end if
      if (cfg%ocean%ice%project_ci .and. .not. cfg%ocean%ice%dynamics) then
         call report_error("[ocean.ice] project_ci=true requires dynamics=true "// &
                           "(the knob only reaches the EVP subcycle loop)")
         has_error = .true.
      end if
   end subroutine validate_sea_ice_dynamics

   subroutine validate_sponge_map(cfg, has_error)
      !! Map-driven sponge.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! ---- Map-driven sponge ([ocean.sponge], PR-23) ----
      if (cfg%ocean%sponge%enable) then
         if (.not. sponge_source_is_implemented(cfg%ocean%sponge%damp_source)) then
            call report_error("[ocean.sponge] enable=true with unimplemented "// &
                              "damp_source = '"//trim(cfg%ocean%sponge%damp_source)// &
                              "': must be 'band' ('file' is PR-23b, needs the PR-14 reader)")
            has_error = .true.
         end if
         if (.not. sponge_target_is_implemented(cfg%ocean%sponge%target_source)) then
            call report_error("[ocean.sponge] enable=true with unimplemented "// &
                              "target_source = '"//trim(cfg%ocean%sponge%target_source)// &
                              "': must be 'ic' or 'linear_z' "// &
                              "('file' is PR-23b, needs the PR-14 reader)")
            has_error = .true.
         end if
         if (.not. sponge_ramp_is_valid(cfg%ocean%sponge%ramp)) then
            call report_error("[ocean.sponge] ramp = '"//trim(cfg%ocean%sponge%ramp)// &
                              "': must be 'cosine' (default, the legacy band shape) "// &
                              "or 'linear' (ISOMIP+ Eq. 20)")
            has_error = .true.
         end if
         ! A `linear_z` target with both gradients AND both references left
         ! at their defaults would relax toward T = 0 degC / S = 35 PSU
         ! everywhere — almost certainly not what was meant, and silent.
         if (trim(cfg%ocean%sponge%target_source) == "linear_z" .and. &
             cfg%ocean%sponge%lin_t_ref == 0.0_wp .and. &
             cfg%ocean%sponge%lin_dt_dz == 0.0_wp .and. &
             cfg%ocean%sponge%lin_ds_dz == 0.0_wp) then
            call logger%warning("[ocean.sponge] target_source='linear_z' with "// &
                                "lin_t_ref = lin_dt_dz = lin_ds_dz = 0: the sponge will "// &
                                "relax toward a uniform T = 0 degC column. Set the "// &
                                "lin_* profile knobs.")
         end if
         ! Refuse unsupported interior-interface thickness damping rather
         ! than silently ignoring the knob.
         if (cfg%ocean%sponge%relax_h) then
            call report_error("[ocean.sponge] relax_h=true is not implemented "// &
                              "in PR-23 v1 (interior-interface thickness damping is "// &
                              "deferred to PR-23b; see docs/plans/PLAN_PR23_real_sponge.md "// &
                              "§14 Q1) — leave relax_h=false")
            has_error = .true.
         end if
         ! The sponge is dispatched only from run_stage_split (the split
         ! barotropic solver); the unsplit run_stage never receives bc or sp.
         ! With auto_n_inner=.true. n_inner resolves later at setup, so only
         ! a HARD n_inner < 1 with auto off is an error here (mirrors the
         ! [ocean.wetdry] n_inner precedent above).
         if (cfg%ocean%bt%n_inner < 1 .and. .not. bt_split_derived(cfg%ocean%bt)) then
            call report_error("[ocean.sponge] enable=true requires the "// &
                              "split-explicit solver ([ocean.bt] n_inner >= 1 "// &
                              "or auto_n_inner=true) — the sponge is dispatched only "// &
                              "from the split barotropic path")
            has_error = .true.
         end if
         ! A "band" idamp source with no OBC_SPONGE-tagged edge would build
         ! an all-zero map — the sponge would silently do nothing.
         if (trim(cfg%ocean%sponge%damp_source) == "band") then
            if (trim(cfg%ocean%bc%west) /= "sponge" .and. &
                trim(cfg%ocean%bc%east) /= "sponge" .and. &
                trim(cfg%ocean%bc%south) /= "sponge" .and. &
                trim(cfg%ocean%bc%north) /= "sponge") then
               call report_error("[ocean.sponge] enable=true, damp_source='band' "// &
                                 "requires at least one [ocean.bc] edge = 'sponge' "// &
                                 "(otherwise idamp_h/u/v would build all-zero)")
               has_error = .true.
            end if
         end if
         ! Per-edge width/strength overrides: sentinel is < 0 (inherit); a
         ! non-sentinel width must be non-negative, and a positive width
         ! paired with a zero strength is a silent no-op sponge.
         if (cfg%ocean%sponge%west_width < -1 .or. cfg%ocean%sponge%east_width < -1 .or. &
             cfg%ocean%sponge%south_width < -1 .or. cfg%ocean%sponge%north_width < -1) then
            call report_error("[ocean.sponge] *_width overrides must be >= -1 "// &
                              "(-1 = inherit [ocean.bc] sponge_width)")
            has_error = .true.
         end if
         if ((cfg%ocean%sponge%west_width > 0 .and. cfg%ocean%sponge%west_strength == 0.0_wp) .or. &
             (cfg%ocean%sponge%east_width > 0 .and. cfg%ocean%sponge%east_strength == 0.0_wp) .or. &
             (cfg%ocean%sponge%south_width > 0 .and. cfg%ocean%sponge%south_strength == 0.0_wp) .or. &
             (cfg%ocean%sponge%north_width > 0 .and. cfg%ocean%sponge%north_strength == 0.0_wp)) then
            call report_error("[ocean.sponge] a positive *_width override with "// &
                              "*_strength == 0.0 would build an all-zero band on that "// &
                              "edge — set a nonzero *_strength or leave *_width at -1")
            has_error = .true.
         end if
      end if
   end subroutine validate_sponge_map

   subroutine validate_bt_step_wave_drag(cfg, has_error)
      !! Barotropic substep choice and linear wave drag.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! [ocean.bt] dtbt: the OM3-style substep definition REPLACES the
      ! n_inner derivation, so it may not be combined with the other one.
      if (bt_dtbt_is_set(cfg%ocean%bt)) then
         if (cfg%ocean%bt%auto_n_inner) then
            call report_error("[ocean.bt] dtbt and auto_n_inner = true are "// &
                              "mutually exclusive: dtbt replaces auto_n_inner/cfl_bt_safety")
            has_error = .true.
         end if
         if (cfg%ocean%bt%cfl_bt_safety /= CFL_BT_SAFETY_DEFAULT) then
            call report_error("[ocean.bt] dtbt and cfl_bt_safety are mutually "// &
                              "exclusive: dtbt replaces cfl_bt_safety (drop one)")
            has_error = .true.
         end if
         if (cfg%dt_fixed <= 0.0_wp) then
            call report_error("[ocean.bt] dtbt requires a positive fixed time step")
            has_error = .true.
         end if
         if (cfg%ocean%bt%dtbt < -1.0_wp) then
            call report_error("[ocean.bt] dtbt < -1 would exceed the stable step "// &
                              "(|dtbt| is a fraction of the largest stable substep)")
            has_error = .true.
         end if
      else if (cfg%ocean%bt%dtbt_reset_period >= 0.0_wp) then
         call report_error("[ocean.bt] dtbt_reset_period >= 0 has no effect without "// &
                           "dtbt (set dtbt, or leave dtbt_reset_period < 0)")
         has_error = .true.
      end if

      ! ---- Barotropic linear wave drag ([ocean.bt] wave_drag) ----
      ! Enum validation rejects unknown values during input parsing.
      ! "file" is recognized but has no reader, so refuse it rather than
      ! silently treating it as a no-op.
      if (trim(cfg%ocean%bt%wave_drag_form) == "file") then
         call report_error("[ocean.bt] wave_drag_form='file' is not "// &
                           "implemented — the NetCDF map reader is PR-14; "// &
                           "use wave_drag_form='uniform' or 'roughness_proxy'")
         has_error = .true.
      end if
      if (cfg%ocean%bt%wave_drag_scale < 0.0_wp) then
         call report_error("[ocean.bt] wave_drag_scale must be >= 0 "// &
                           "(negative r_H makes bt_rem > 1, exponentially "// &
                           "growing the barotropic mode)")
         has_error = .true.
      end if
      if (cfg%ocean%bt%wave_drag_r_uniform < 0.0_wp) then
         call report_error("[ocean.bt] wave_drag_r_uniform must be >= 0")
         has_error = .true.
      end if
      if (cfg%ocean%bt%wave_drag_kappa <= 0.0_wp) then
         call report_error("[ocean.bt] wave_drag_kappa must be > 0")
         has_error = .true.
      end if
      if (cfg%ocean%bt%wave_drag_n_bot < 0.0_wp) then
         call report_error("[ocean.bt] wave_drag_n_bot must be >= 0")
         has_error = .true.
      end if
      if (cfg%ocean%bt%wave_drag_h2_max <= 0.0_wp) then
         call report_error("[ocean.bt] wave_drag_h2_max must be > 0")
         has_error = .true.
      end if
      if (cfg%ocean%bt%wave_drag) then
         if (trim(cfg%ocean%bt%wave_drag_form) == "uniform" .and. &
             cfg%ocean%bt%wave_drag_r_uniform <= 0.0_wp) then
            call logger%warning("[ocean.bt] wave_drag=true with "// &
                                "wave_drag_form='uniform' and wave_drag_r_uniform <= 0 "// &
                                "=> inert (r_H == 0 everywhere)")
         end if
         if (trim(cfg%ocean%bt%wave_drag_form) == "roughness_proxy") then
            call logger%warning("[ocean.bt] wave_drag_form='roughness_proxy' derives "// &
                                "<h^2> from RESOLVED bathymetry variance — it is a "// &
                                "placeholder for a real subgrid roughness map "// &
                                "(PR-14/PR-30), not a substitute")
         end if
      end if
   end subroutine validate_bt_step_wave_drag

   subroutine validate_sea_ice_state(cfg, has_error)
      !! Category bounds, CICE config, initial ice, snow and flooding.
      use rdb_ice_config, only: ice_config_validate
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! ---- Sea-ice PR-58: ITD category-bound override envelope ----
      ! `hlim=...` is consumed entirely inside `ice%init` (called from
      ! `ocean_state_init_from_config`, BEFORE the thermo cadence), so —
      ! unlike transport/dynamics — there is no `enable_thermodynamics`
      ! clause to copy here: a wordless no-op would require the value to
      ! be read on a cadence it never reaches, and `hlim` has no such gate.
      if (ice_hlim_count(cfg%ocean%ice%hlim) > 0) then
         if (.not. cfg%ocean%ice%enable) then
            call report_error("[ocean.ice] hlim=... requires enable=true "// &
                              "(the ice slot must be live for the override to apply)")
            has_error = .true.
         end if
         block
            logical :: hlim_ok
            character(len=:), allocatable :: reason
            call ice_hlim_spec_is_valid(cfg%ocean%ice%hlim, cfg%ocean%ice%ncat, hlim_ok, reason)
            if (.not. hlim_ok) then
               call report_error("[ocean.ice] hlim: "//reason)
               has_error = .true.
            end if
         end block
      end if
      ! ---- CICE-port ice config (scheme / structure / thermo / albedo) ----
      call ice_config_validate(cfg, has_error)
      ! ---- Sea-ice PR 24: analytic initial-condition envelope ----
      ! `conc_config /= "zero"` is a request to seed a live ice pack
      ! before the first step; the envelope excludes configurations the
      ! seeder cannot handle consistently — fail loud rather than
      ! silently seed a meaningless or self-melting pack.
      if (trim(cfg%ocean%ice_ic%conc_config) /= "zero") then
         ! V1: mirrors "transport=true requires enable=true" above.
         if (.not. cfg%ocean%ice%enable) then
            call report_error("[ocean.ice_ic] conc_config /= 'zero' requires "// &
                              "[ocean.ice] enable=true (the ice slot must be live)")
            has_error = .true.
         end if
         ! V2: an IC with no thickness is a wordless no-op; h_ice > 0
         ! also keeps the pack above h_lim(1) = 1e-10 m so the ITD cat-1
         ! compress cannot fire on the very first thermo window.
         if (cfg%ocean%ice_ic%h_ice <= 0.0_wp) then
            call report_error("[ocean.ice_ic] conc_config /= 'zero' requires "// &
                              "h_ice > 0 (an IC with no thickness is a wordless no-op, "// &
                              "and h_ice must clear the category-1 floor)")
            has_error = .true.
         end if
         ! V3: mirrors the "wordless no-op => fail loud" argument used
         ! for transport above.
         if (trim(cfg%ocean%ice_ic%conc_config) == "uniform" .and. &
             cfg%ocean%ice_ic%conc <= 0.0_wp) then
            call report_error("[ocean.ice_ic] conc_config='uniform' requires "// &
                              "conc > 0 (conc <= 0 is a wordless open-water no-op)")
            has_error = .true.
         end if
         ! V4: copy of the equilibrium-tide cartesian-grid guard above —
         ! geolatT/geolonT stay 0 on a cartesian grid (only
         ! metrics_init_spherical fills them), so a latitudes IC would
         ! silently ice the whole basin or none of it.
         if (trim(cfg%ocean%ice_ic%conc_config) == "latitudes" .and. &
             trim(cfg%ocean%grid%grid_config) == "cartesian") then
            call report_error("[ocean.ice_ic] conc_config='latitudes' requires a "// &
                              "non-cartesian [ocean.grid] grid_config (spherical/"// &
                              "tripolar/supergrid) — geolatT is meaningless on cartesian")
            has_error = .true.
         end if
         ! V5: the legacy lumped mode (ncat==1) has no partial-cover
         ! representation — ice_cell_concentration_impl returns a BINARY
         ! ci, so a fractional conc would be silently reinterpreted.
         if (cfg%ocean%ice%ncat == 1 .and. &
             trim(cfg%ocean%ice_ic%conc_config) == "uniform" .and. &
             cfg%ocean%ice_ic%conc /= 1.0_wp) then
            call report_error("[ocean.ice_ic] conc_config='uniform' with "// &
                              "[ocean.ice] ncat==1 requires conc == 1.0 (the legacy "// &
                              "lumped mode has no partial-cover representation — "// &
                              "ice_cell_concentration_impl returns a BINARY ci)")
            has_error = .true.
         end if
         ! V6: at/above the liquidus, ice_enth_from_ts returns the
         ! LIQUID-WATER branch — the pack would carry m_ice > 0 whose
         ! enthalpy says "this is water" and melt out on the first
         ! thermo step, silently.
         if (cfg%ocean%ice_ic%t_ice >= ice_t_freeze(cfg%ocean%ice_ic%s_ice)) then
            call report_error("[ocean.ice_ic] conc_config /= 'zero' requires "// &
                              "t_ice < the liquidus at s_ice (t_ice >= t_freeze(s_ice) "// &
                              "silently yields LIQUID-WATER enthalpy — the pack would "// &
                              "melt out on the first thermo step)")
            has_error = .true.
         end if
         ! V7: orphan snow. The column entry gate is on m_ice, and
         ! ice_adjust_categories' massless-cleanup step would silently
         ! absorb snow-with-no-ice into the "massless" taxonomy.
         if (cfg%ocean%ice_ic%h_snow > 0.0_wp .and. cfg%ocean%ice_ic%h_ice <= 0.0_wp) then
            call report_error("[ocean.ice_ic] h_snow > 0 requires h_ice > 0 "// &
                              "(orphan snow with no ice is silently absorbed as "// &
                              "'massless' by the ITD restore)")
            has_error = .true.
         end if
         ! V8: belt-and-braces on top of nml_enum allowed= — catches an
         ! unrecognised conc_config string even if the schema layer is
         ! ever bypassed.
         if (ice_ic_parse_conc_config(cfg%ocean%ice_ic%conc_config) == ICE_IC_CONC_INVALID) then
            call report_error("[ocean.ice_ic] conc_config='"// &
                              trim(cfg%ocean%ice_ic%conc_config)// &
                              "' is not recognised (allowed: zero, uniform, latitudes)")
            has_error = .true.
         end if
         ! V9: the IC is skipped on resume (a restart REPLACES it, never
         ! merges) — warn, don't abort, so the legitimate "same nml, cold
         ! then warm" workflow still works.
         if (len_trim(cfg%restart_file) > 0) then
            call logger%warning("[ocean.ice_ic] conc_config /= 'zero' with "// &
                                "restart_file set: the ice IC is SKIPPED on a warm "// &
                                "restart (the restart replaces it, it does not merge "// &
                                "with it) — this input's ice IC knobs have no effect "// &
                                "on this run")
         end if
      end if
      ! ---- Sea-ice PR 26: snowfall source-term envelope ----
      ! `snowfall > 0` is a request for `ice_atm_forcing_restoring` +
      ! `ice_thermo_driver_step`/`ice_snowfall_ocean_share` to fire every
      ! thermo window; both live inside the `enable_thermodynamics .and.
      ! is_thermo_step()` ice block in the driver, so a config with the
      ! ice slot or thermodynamics off would leave `snowfall` a wordless
      ! no-op — fail loud instead (house rule, mirrors the transport
      ! envelope above).
      if (cfg%ocean%ice%snowfall > 0.0_wp) then
         if (.not. cfg%ocean%ice%enable) then
            call report_error("[ocean.ice] snowfall > 0 requires "// &
                              "enable=true (the ice slot must be live)")
            has_error = .true.
         end if
         if (.not. cfg%ocean%thermo%enable_thermodynamics) then
            call report_error("[ocean.ice] snowfall > 0 requires "// &
                              "[ocean.thermo] enable_thermodynamics=true "// &
                              "(the atmospheric-forcing fill and the column "// &
                              "snow add both fire only on the thermo cadence)")
            has_error = .true.
         end if
      end if

      ! ---- Sea-ice PR 62: a_face_stress requires dynamics ----
      ! `a_face_stress` only reaches the EVP momentum solve — with
      ! `dynamics=.false.` it would be a wordless no-op.  Fail loud instead
      ! (house rule).  Deliberately OUTSIDE the `if (dynamics)` envelope
      ! above: it must fire precisely when `dynamics` is false.
      if (cfg%ocean%ice%a_face_stress .and. .not. cfg%ocean%ice%dynamics) then
         call report_error("[ocean.ice] a_face_stress=true requires dynamics=true "// &
                           "(the knob only reaches the EVP momentum solve)")
         has_error = .true.
      end if

      ! ---- Sea-ice PR 27: Archimedes snow-ice flooding envelope ----
      ! `snow_ice=.true.` is a request for `ice_snow_ice_flood` to fire
      ! inside `ice_column_step`'s resize stage every thermo window; that
      ! call lives inside the `enable_thermodynamics .and. is_thermo_
      ! step()` ice block in the driver, so a config with the ice slot or
      ! thermodynamics off would leave `snow_ice` a wordless no-op — fail
      ! loud instead (house rule, mirrors the transport/snowfall envelopes
      ! above).
      if (cfg%ocean%ice%snow_ice) then
         if (.not. cfg%ocean%ice%enable) then
            call report_error("[ocean.ice] snow_ice=true requires "// &
                              "enable=true (the ice slot must be live)")
            has_error = .true.
         end if
         if (.not. cfg%ocean%thermo%enable_thermodynamics) then
            call report_error("[ocean.ice] snow_ice=true requires "// &
                              "[ocean.thermo] enable_thermodynamics=true "// &
                              "(the column runs only on the thermo cadence)")
            has_error = .true.
         end if
      end if
   end subroutine validate_sea_ice_state

   subroutine validate_bt_halo_misc(cfg, has_error)
      !! Barotropic wide halo, porous barriers and ideal age.
      use rdb_ocean_boundary_types, only: ocean_bc_type_from_string, OBC_TRIPOLAR_FOLD
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.

      ! ---- BT wide-halo march-in (bt_halo > 0) exclusions ----
      if (cfg%ocean%bt%bt_halo > 0) then
         if (cfg%ocean%wetdry%enable) then
            call report_error("[ocean.bt] bt_halo > 0 is mutually exclusive "// &
                              "with [ocean.wetdry] enable (wd arrays not widened in v1)")
            has_error = .true.
         end if
         if (cfg%ocean%bt%use_cont_type) then
            call report_error("[ocean.bt] bt_halo > 0 is mutually exclusive "// &
                              "with use_cont_type (BTCL arrays not widened in v1)")
            has_error = .true.
         end if
         if (cfg%ocean%bt%upstream_h_face) then
            call report_error("[ocean.bt] bt_halo > 0 is mutually exclusive "// &
                              "with upstream_h_face (upstream h-face arrays not widened in v1)")
            has_error = .true.
         end if
         if (any_chapman_edge(cfg)) then
            ! The Chapman edge mean is gathered from the NORMAL-width
            ! `bt_eta` on the device, and the march-in's wide clone is not
            ! bit-identical with open boundaries (the wide band evolves
            ! under array-edge closures the OBC target does not see).
            call report_error("[ocean.bt] bt_halo > 0 is mutually exclusive "// &
                              "with a chapman [ocean.bc] edge (the Chapman "// &
                              "target is gathered from the normal-width barotropic "// &
                              "state; the wide-halo march-in is not bit-identical "// &
                              "with open boundaries)")
            has_error = .true.
         end if
         if (cfg%ocean%cavity_dyn%enable) then
            ! The wide clone's reference depth would be the BED, not the ice
            ! base: the cavity datum (`z_draft`) reaches the fast loop through
            ! `bt_H_ref` and the per-solve wide copy has not been proven
            ! bitwise against it.
            call report_error("[ocean.bt] bt_halo > 0 is mutually exclusive "// &
                              "with [ocean.cavity_dyn] enable (the wide-halo "// &
                              "BT solve is not proven against the ice-base datum)")
            has_error = .true.
         end if
         if (ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_TRIPOLAR_FOLD) then
            ! Across the tripolar fold (Murray 1996 bipolar cap) the band folds
            ! `nghost + bt_halo` rows of the north tile -- read from rows below
            ! the fold line, so the north tile must be taller than the band --
            ! and, under an east-west split (`px > 1`, the owner-routed fold),
            ! every tile must be wider than it.  Checked here for the process
            ! grid the namelist names; `engine_setup` repeats it for an
            ! auto-factored one.
            if (cfg%nghost + cfg%ocean%bt%bt_halo - mod(cfg%ocean%bt%bt_halo, 2) + 1 > &
                cfg%ny/max(cfg%py, 1) .or. &
                (cfg%px > 1 .and. cfg%nghost + cfg%ocean%bt%bt_halo - &
                 mod(cfg%ocean%bt%bt_halo, 2) + 1 > &
                 decomp_split_min_width(cfg%nx, cfg%px, cfg%x_widths))) then
               call report_error("[ocean.bt] bt_halo > 0 across north='tripolar_fold' "// &
                                 "needs tiles of at least nghost + W + 1 rows "// &
                                 "(and, with px > 1, columns; the narrowest tile column is "// &
                                 to_string(decomp_split_min_width(cfg%nx, cfg%px, cfg%x_widths))// &
                                 merge(", from [mpi] x_widths", "                     ", &
                                       any(cfg%x_widths > 0.0_wp))//"), W = bt_halo "// &
                                 "rounded down to even: the fold reads the whole "// &
                                 "wide band from the north tile.  Reduce bt_halo or use "// &
                                 "fewer ranks.")
               has_error = .true.
            end if
         end if
      end if
      ! ---- BT in-halo march (inhalo_march) exclusions (EXPERIMENTAL) ----
      if (cfg%ocean%bt%inhalo_march) then
         if (cfg%ocean%bt%bt_halo > 0) then
            call report_error("[ocean.bt] inhalo_march is mutually exclusive with "// &
                              "bt_halo > 0 (two different ways of skipping the "// &
                              "per-substep exchange)")
            has_error = .true.
         end if
         if (cfg%ocean%wetdry%enable) then
            call report_error("[ocean.bt] inhalo_march is mutually exclusive with "// &
                              "[ocean.wetdry] enable (the outflow limiter and the "// &
                              "wet mask carry no ghost-reach analysis)")
            has_error = .true.
         end if
         if (cfg%ocean%bt%use_cont_type .or. cfg%ocean%bt%upstream_h_face) then
            call report_error("[ocean.bt] inhalo_march is mutually exclusive with "// &
                              "use_cont_type / upstream_h_face (their ghost bands are "// &
                              "built once per stage, not proven images)")
            has_error = .true.
         end if
         if (cfg%ocean%tides%enable .or. cfg%ocean%psurf%enable) then
            call report_error("[ocean.bt] inhalo_march is mutually exclusive with "// &
                              "tides / psurf (eta_forcing ghost band not exchanged)")
            has_error = .true.
         end if
         if (any_chapman_edge(cfg)) then
            call report_error("[ocean.bt] inhalo_march is mutually exclusive with "// &
                              "a chapman [ocean.bc] edge (the collective edge "// &
                              "mean inside the fast loop is untested with the "// &
                              "skipped exchanges)")
            has_error = .true.
         end if
         if (cfg%ocean%bt%inhalo_stride < 0) then
            call report_error("[ocean.bt] inhalo_stride must be >= 0")
            has_error = .true.
         end if
         if (cfg%ocean%bt%inhalo_stride > cfg%nghost - 1) then
            call report_error("[ocean.bt] inhalo_stride exceeds the bound "// &
                              "nghost - 1 (the top-level nghost): the ghost "// &
                              "band shrinks one ring per substep, so a longer "// &
                              "stride leaves the owned cells inexact")
            has_error = .true.
         end if
      else if (cfg%ocean%bt%inhalo_stride /= 0) then
         call logger%warning("[ocean.bt] inhalo_stride is set but inhalo_march "// &
                             "= false; the stride is ignored")
      end if
      ! ---- Porous barriers ([ocean.porous]) exclusions ----
      if (cfg%ocean%porous%enable) then
         if (cfg%ocean%wetdry%enable) then
            ! A drying column drives every layer's face thickness below
            ! H_VANISHED, where the open fractions all go to zero and the
            ! barotropic width goes with them.  That is self-consistent but
            ! wholly untested against the wet/dry outflow limiter, and the
            ! two schemes each own part of the same "can this face carry
            ! transport" decision.  Refuse the combination rather than ship
            ! an unvalidated interaction.
            call report_error("[ocean.porous] enable is mutually exclusive with "// &
                              "[ocean.wetdry] enable (the vanishing-column "// &
                              "interaction between the open fractions and the "// &
                              "wet/dry outflow limiter is unvalidated)")
            has_error = .true.
         end if
      end if

      ! ---- Ideal-age tracer knob sanity (PR-7, fail-quiet class) ----
      ! Neither combination is unsafe, so both are warnings, not aborts —
      ! and the default (0/0) must not trip either guard.
      if (cfg%ocean%tracers%ideal_age_sfc_growth_rate /= 0.0_wp .and. &
          cfg%ocean%tracers%ideal_age_young_val == 0.0_wp) then
         call logger%warning("[ocean.tracers] ideal_age_sfc_growth_rate is nonzero but "// &
                             "ideal_age_young_val = 0: young_val*exp(...) is identically 0, "// &
                             "so the growth-rate knob is silently inert (MOM6 seeds its "// &
                             "vintage tracer with young_val = 1e-20 for exactly this reason)")
      end if
      if (.not. cfg%ocean%tracers%enable_ideal_age .and. &
          (cfg%ocean%tracers%ideal_age_young_val /= 0.0_wp .or. &
           cfg%ocean%tracers%ideal_age_sfc_growth_rate /= 0.0_wp)) then
         call logger%warning("[ocean.tracers] ideal_age_young_val / "// &
                             "ideal_age_sfc_growth_rate are set but enable_ideal_age = "// &
                             "false: no age tracer is registered, so both knobs are "// &
                             "silently inert")
      end if
      block
         type(passive_tracer_t), allocatable :: list(:)
         character(len=:), allocatable :: reason

         call parse_passive_tracers(cfg%ocean%tracers%passive, list, reason)
         if (len(reason) > 0) then
            call report_error("[ocean.tracers] passive is refused: "//reason)
            has_error = .true.
         end if
      end block
   end subroutine validate_bt_halo_misc

   subroutine validate_surface_forcing(cfg, has_error)
      !! Surface components, freshwater, file and atmosphere forcing.
      use rdb_ice_config, only: ice_scheme_is_cice
      use rdb_ocean_surface_flux, only: parse_surface_freshwater, SURF_FW_NONE, SURF_FW_VIRTUAL, &
                                        SURF_FW_MASS, parse_runoff_under_shelf, &
                                        ROF_SHELF_MOM6, ROF_SHELF_INVALID
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
         !! Set on a failure, never cleared.
      integer :: atm_code

      ! ---- Surface-flux component set (PR-12) ----
      ! The component set only feeds the thermo path (the assembler
      ! derives Q_heat/Q_salt, which apply_tracers stamps onto the
      ! tracer c); with thermo off the whole thing is inert. Fail loud
      ! rather than let a user carry the (real, gated-off) device memory
      ! for nothing.
      if (forcing_components_need_thermo(cfg%ocean%forcing%enable_components, &
                                         cfg%ocean%thermo%enable_thermodynamics)) then
         call report_error("[ocean.forcing] enable_components=true requires "// &
                           "[ocean.thermo] enable_thermodynamics=true "// &
                           "(the component set feeds the tracer path; it is inert "// &
                           "under enable_thermodynamics=false)")
         has_error = .true.
      end if

      ! ---- [ocean.forcing] freshwater (surface fresh-water mass fluxes) ----
      ! 'virtual' turns lprec/fprec/evap/lrunoff/frunoff into the virtual salt
      ! flux `salt_fw`, a component only the component set allocates.  'mass'
      ! (the real Boussinesq flux) is a reserved value: refused until it ships.
      select case (parse_surface_freshwater(cfg%ocean%forcing%freshwater))
      case (SURF_FW_NONE)
         continue
      case (SURF_FW_VIRTUAL)
         if (.not. cfg%ocean%forcing%enable_components) then
            call report_error("[ocean.forcing] freshwater='virtual' requires "// &
                              "enable_components=true (the virtual salt flux is a "// &
                              "component of the surface-flux set)")
            has_error = .true.
         end if
         ! SIS2-derived ice: two overlaps the virtual flux would create.  (1) The lumped
         ! `ncat = 1` mode keeps `aice0 = 1` under any cover, so the bulk forcing hands the
         ! whole cell's rain/snow/evaporation to `salt_fw` while the ice also stores the snow and
         ! returns it on melt.  (2) `snowfall /= 0` runs `ice_snowfall_ocean_share`, which already
         ! dilutes the ocean by the open-water share of the snow (and charges its latent heat)
         ! through the ice's salt flux, while the bulk `fprec` is the same snow again.
         if (cfg%ocean%ice%enable .and. .not. ice_scheme_is_cice(cfg)) then
            if (cfg%ocean%ice%ncat == 1) then
               call report_error("[ocean.forcing] freshwater='virtual' is refused with "// &
                                 "SIS2-derived sea ice at [ocean.ice] ncat = 1: the lumped mode "// &
                                 "keeps the open-water fraction at 1 under any cover, so the whole "// &
                                 "cell's P - E would enter the ocean while the ice also stores the "// &
                                 "snow.  Use ncat >= 2 or scheme = 'cice'.")
               has_error = .true.
            end if
            if (cfg%ocean%ice%snowfall /= 0.0_wp) then
               call report_error("[ocean.forcing] freshwater='virtual' is refused with "// &
                                 "[ocean.ice] snowfall /= 0 under SIS2-derived ice: "// &
                                 "ice_snowfall_ocean_share already dilutes the ocean by the "// &
                                 "open-water snow (and charges its latent heat), and the bulk "// &
                                 "fprec is the same snow, so it would count twice.  Set snowfall = 0.")
               has_error = .true.
            end if
         end if
      case (SURF_FW_MASS)
         ! Real Boussinesq fresh-water MASS (`rdb_ocean_surface_fw_mass`).  Needs the component
         ! set (`fw_net`, `Q_salt_tracer` are components).  Envelope holes are refused BY NAME:
         call fw_mass_validate(cfg, has_error)
      case default
         call report_error("[ocean.forcing] freshwater = '"// &
                           trim(adjustl(cfg%ocean%forcing%freshwater))// &
                           "' is not recognised (shipped: none, virtual, mass)")
         has_error = .true.
      end select

      ! ---- [ocean.forcing] runoff_under_shelf ----
      select case (parse_runoff_under_shelf(cfg%ocean%forcing%runoff_under_shelf))
      case (ROF_SHELF_INVALID)
         call report_error("[ocean.forcing] runoff_under_shelf = '"// &
                           trim(adjustl(cfg%ocean%forcing%runoff_under_shelf))// &
                           "' is not recognised (shipped: conserve, mom6)")
         has_error = .true.
      case (ROF_SHELF_MOM6)
         if (.not. (cfg%ocean%cavity_dyn%enable .and. cfg%ocean%dataovr%enable .and. &
                    len_trim(cfg%ocean%dataovr%frunoff%file) > 0)) then
            call logger%warning("[ocean.forcing] runoff_under_shelf='mom6' has no effect: it "// &
                                "needs [ocean.cavity_dyn] and an [ocean.dataovr] frunoff_file")
         end if
      case default
         continue
      end select

      ! ---- [ocean.dataovr] (file-backed surface forcing) ----
      !
      ! Validated here, not at registration: `ocean_data_forcing_configure` runs late in setup, so a
      ! typo would cost the whole grid and IC build first. Everything below is decidable from `cfg`.
      !
      ! The fail-loud guards inside `rdb_ocean_data_forcing` STAY: they gate programmatic callers
      ! that register fields directly and never parse an input, so this block is unreachable for
      ! them.
      if (cfg%ocean%dataovr%enable) then
#ifdef RDB_NO_NETCDF
         call report_error("[ocean.dataovr] enable=true requires a NetCDF build "// &
                           "(RDB_ENABLE_NETCDF=ON); the reader is compiled out here")
         has_error = .true.
#endif
         ! D1: a named file with no variable name.  No guessed fallbacks
         ! for forcing — an unintended variable is worse than a stop.
         if (.not. dataovr_entry_is_valid(cfg%ocean%dataovr%tau_x)) then
            call report_error("[ocean.dataovr] tau_x_file is set but tau_x_var is blank")
            has_error = .true.
         end if
         if (.not. dataovr_entry_is_valid(cfg%ocean%dataovr%tau_y)) then
            call report_error("[ocean.dataovr] tau_y_file is set but tau_y_var is blank")
            has_error = .true.
         end if
         if (.not. dataovr_entry_is_valid(cfg%ocean%dataovr%heat)) then
            call report_error("[ocean.dataovr] heat_file is set but heat_var is blank")
            has_error = .true.
         end if
         if (.not. dataovr_entry_is_valid(cfg%ocean%dataovr%evap)) then
            call report_error("[ocean.dataovr] evap_file is set but evap_var is blank")
            has_error = .true.
         end if
         if (.not. dataovr_entry_is_valid(cfg%ocean%dataovr%lprec)) then
            call report_error("[ocean.dataovr] lprec_file is set but lprec_var is blank")
            has_error = .true.
         end if
         if (.not. dataovr_entry_is_valid(cfg%ocean%dataovr%salt)) then
            call report_error("[ocean.dataovr] salt_file is set but salt_var is blank")
            has_error = .true.
         end if
         if (.not. dataovr_entry_is_valid(cfg%ocean%dataovr%lrunoff)) then
            call report_error("[ocean.dataovr] lrunoff_file is set but lrunoff_var is blank")
            has_error = .true.
         end if
         if (.not. dataovr_entry_is_valid(cfg%ocean%dataovr%frunoff)) then
            call report_error("[ocean.dataovr] frunoff_file is set but frunoff_var is blank")
            has_error = .true.
         end if

         ! D2: cyclic climatology with no period is undecidable, not
         ! defaultable — there is no sane fallback for "one year".
         if (.not. dataovr_time_is_valid(cfg%ocean%dataovr)) then
            call report_error("[ocean.dataovr] time_mode='cyclic' requires cycle_period > 0")
            has_error = .true.
         end if

         ! D3: the freshwater tags exist ONLY in the surface-flux
         ! component set; without it there is no slot to write into.
         if (dataovr_freshwater_needs_components(cfg%ocean%dataovr, &
                                                 cfg%ocean%forcing%enable_components)) then
            call report_error("[ocean.dataovr] evap/lprec/lrunoff/frunoff file forcing requires "// &
                              "[ocean.forcing] enable_components=true "// &
                              "(there is no non-component freshwater slot to write into)")
            has_error = .true.
         end if

         ! D3b: components OFF, a heat/salt file AND sea ice.  The reader
         ! writes `Q_heat`/`Q_salt` directly every step and the ice couplers
         ! full-overwrite the same arrays on thermo steps, so one of the two
         ! is silently lost (the reader's next write erases the ice's heat,
         ! brine and transmitted shortwave before the apply reads them).
         ! With components on, each has its own slot.
         if (dataovr_heat_salt_clobbers_ice(cfg%ocean%dataovr, &
                                            cfg%ocean%forcing%enable_components, &
                                            cfg%ocean%ice%enable)) then
            call report_error("[ocean.dataovr] heat/salt file forcing with "// &
                              "[ocean.ice] enable=true requires "// &
                              "[ocean.forcing] enable_components=true (without it the "// &
                              "reader and the ice coupler overwrite the same Q_heat/Q_salt "// &
                              "and the ice's heat, brine and shortwave never reach the ocean)")
            has_error = .true.
         end if

         ! D4: a named file that does not exist.  A typo'd path is the
         ! single most common way to get this group wrong, and without
         ! this check it surfaces only once registration opens the file
         ! — deep in setup, as a bare "NetCDF operation failed" that
         ! does not even name the path.  `inquire` needs no NetCDF, so
         ! this works in every build.  It is a genuine
         ! time-of-check/time-of-use race (the file could vanish before
         ! registration), which is fine: registration still fails loud,
         ! this only moves the COMMON case earlier and makes it legible.
         call check_dataovr_file(cfg%ocean%dataovr%tau_x, "tau_x", has_error)
         call check_dataovr_file(cfg%ocean%dataovr%tau_y, "tau_y", has_error)
         call check_dataovr_file(cfg%ocean%dataovr%heat, "heat", has_error)
         call check_dataovr_file(cfg%ocean%dataovr%evap, "evap", has_error)
         call check_dataovr_file(cfg%ocean%dataovr%lprec, "lprec", has_error)
         call check_dataovr_file(cfg%ocean%dataovr%salt, "salt", has_error)
         call check_dataovr_file(cfg%ocean%dataovr%lrunoff, "lrunoff", has_error)
         call check_dataovr_file(cfg%ocean%dataovr%frunoff, "frunoff", has_error)

         ! D3c: runoff is a mass flux that only a fresh-water mode spends.  Under
         ! `freshwater = "none"` the slot is read by nothing (the assembler's legacy sums
         ! never see it), so the file would be silently inert: refuse it by name.  `"virtual"`
         ! accepts it (it enters the virtual salt flux `salt_fw`, the dilution without volume);
         ! `"mass"` spends it as real volume.  No atmosphere prerequisite: the runoff tags
         ! are not among the ones `[ocean.atm_forcing]` conflicts with (it writes none).
         if (dataovr_runoff_needs_freshwater(cfg%ocean%dataovr, &
                                             parse_surface_freshwater(cfg%ocean%forcing%freshwater))) then
            call report_error("[ocean.dataovr] lrunoff/frunoff file forcing requires "// &
                              "[ocean.forcing] freshwater = 'virtual' or 'mass' (under 'none' "// &
                              "no consumer reads the runoff slots, so the file would be silently inert)")
            has_error = .true.
         end if

         ! D5: enabled but nothing driven is a wordless no-op — the
         ! house "silent no-op => fail loud" rule (cf. V2/V3 above).
         if (.not. dataovr_any_tag_set(cfg%ocean%dataovr)) then
            call report_error("[ocean.dataovr] enable=true but no <tag>_file is set — "// &
                              "either name a forcing file or set enable=false")
            has_error = .true.
         end if
      end if

      ! ---- [ocean.atm_forcing] (PR-C2c: JRA55-do prescribed atm state) ----
      if (cfg%ocean%atm_forcing%enable) then
#ifdef RDB_NO_NETCDF
         call report_error("[ocean.atm_forcing] enable=true requires a NetCDF "// &
                           "build (RDB_ENABLE_NETCDF=ON); the reader is compiled out here")
         has_error = .true.
#endif
         atm_code = atm_forcing_prereq_code(cfg)
         if (atm_code /= ATM_PREREQ_OK) then
            call report_error(atm_forcing_prereq_message(atm_code))
            has_error = .true.
         end if
      end if
      ! Atmospheric forcing supplies the state consumed by bulk fluxes;
      ! enabling bulk fluxes without that provider is refused below.
      if (cfg%ocean%bulk_flux%enable .and. .not. cfg%ocean%atm_forcing%enable) then
         call report_error("[ocean.bulk_flux] enable=true requires "// &
                           "[ocean.atm_forcing] enable=true -- the bulk-flux "// &
                           "kernel has no atmospheric state to act on standalone")
         has_error = .true.
      end if

      ! ---- [ocean.atm_slab]: prognostic air temperature and humidity ----
      call atm_slab_validate(cfg, has_error)

      ! ---- [ocean.wombatlite] sources: the closed-column light + ecosystem step ----
      call wombatlite_validate(cfg, has_error)
   end subroutine validate_surface_forcing

   subroutine atm_slab_validate(cfg, has_error)
      !! Configure-time envelope of `[ocean.atm_slab]`. The slab replaces the file `tas`/`huss` between
      !! `atm_state_update` and the bulk fluxes, so it needs both; the uniform ice atmosphere
      !! (`[ocean.ice_atm] uni_*`) is already refused with `[ocean.atm_forcing]`.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
      real(wp), parameter :: SLAB_TRANSFER_COEF = 2.0e-3_wp
         !! Upper end of the bulk transfer coefficients of heat and vapour at the high winds that decide here.

      if (.not. cfg%ocean%atm_slab%enable) return
      if (.not. cfg%ocean%atm_forcing%enable) then
         call logger%error("[ocean.atm_slab] enable=true requires [ocean.atm_forcing] enable=true "// &
                           "(the slab relaxes to the file tas/huss and takes its winds, pressure "// &
                           "and radiation from the files)")
         has_error = .true.
      end if
      if (.not. cfg%ocean%bulk_flux%enable) then
         call logger%error("[ocean.atm_slab] enable=true requires [ocean.bulk_flux] enable=true "// &
                           "(the slab is heated and moistened by the bulk fluxes)")
         has_error = .true.
      end if
      if (cfg%ocean%ice%enable .and. trim(adjustl(cfg%ocean%ice%scheme)) /= "cice") then
         call logger%error("[ocean.atm_slab] enable=true with sea ice requires [ocean.ice] "// &
                           "scheme='cice': under scheme='sis2' the heat and vapour the ice exchanges "// &
                           "with the air are not available to the slab, so its budget would not close")
         has_error = .true.
      end if
      ! Written so that a NaN fails too.
      if (.not. (cfg%ocean%atm_slab%height >= 1.0_wp .and. cfg%ocean%atm_slab%height <= 1.0e5_wp)) then
         call logger%error("[ocean.atm_slab] height must be between 1 m and 1e5 m")
         has_error = .true.
      end if
      if (.not. (cfg%ocean%atm_slab%relax_time >= 0.0_wp .and. &
                 cfg%ocean%atm_slab%relax_time <= huge(1.0_wp))) then
         call logger%error("[ocean.atm_slab] relax_time must be finite and >= 0")
         has_error = .true.
      end if
      ! The slab answers the fluxes of its own air explicitly: with an exchange coefficient above 1 one step
      ! carries the air past the surface it exchanges with.
      if (SLAB_TRANSFER_COEF*cfg%ocean%atm_slab%wind_max*cfg%dt_fixed > cfg%ocean%atm_slab%height) then
         call logger%error("[ocean.atm_slab] height = "//to_string(cfg%ocean%atm_slab%height)//" m is too thin for "// &
                           "[time] dt_fixed = "//to_string(cfg%dt_fixed)//" s: at wind_max = "// &
                           to_string(cfg%ocean%atm_slab%wind_max)//" m/s one step exchanges more air with the "// &
                           "surface than the layer holds. Use height >= "// &
                           to_string(SLAB_TRANSFER_COEF*cfg%ocean%atm_slab%wind_max*cfg%dt_fixed)// &
                           " m, a shorter step or a smaller wind_max")
         has_error = .true.
      end if
      if (cfg%ocean%wetdry%enable) then
         call logger%error("[ocean.atm_slab] enable=true is refused with [ocean.wetdry] enable=true: the slab evolves "// &
                           "on the cells that are wet at the start, so cells that dry or flood would exchange "// &
                           "with the wrong air")
         has_error = .true.
      end if
      if (cfg%ocean%atm_slab%advection) then
         if (.not. (cfg%ocean%atm_slab%wind_max >= 1.0_wp .and. cfg%ocean%atm_slab%wind_max <= 500.0_wp)) then
            call logger%error("[ocean.atm_slab] wind_max must be between 1 and 500 m/s")
            has_error = .true.
         end if
         if (cfg%nghost < 2) then
            call logger%error("[ocean.atm_slab] advection=true needs [grid] nghost >= 2")
            has_error = .true.
         end if
      end if
      ! ([time] start_date and the NetCDF build, which the reference needs too, are required by
      ! [ocean.atm_forcing] above.)
      if (trim(cfg%ocean%atm_slab%flux_reference) == "file") then
         if (len_trim(cfg%ocean%atm_slab%shf_ref_file) == 0 .or. len_trim(cfg%ocean%atm_slab%evap_ref_file) == 0) then
            call logger%error("[ocean.atm_slab] flux_reference='file' requires shf_ref_file and evap_ref_file "// &
                              "(docs/howto/prepare_slab_reference_files.md)")
            has_error = .true.
         end if
         if (len_trim(cfg%ocean%atm_slab%shf_ref_var) == 0 .or. len_trim(cfg%ocean%atm_slab%evap_ref_var) == 0) then
            call logger%error("[ocean.atm_slab] flux_reference='file' requires shf_ref_var and evap_ref_var")
            has_error = .true.
         end if
      else if (len_trim(cfg%ocean%atm_slab%shf_ref_file) > 0 .or. len_trim(cfg%ocean%atm_slab%evap_ref_file) > 0) then
         call logger%error("[ocean.atm_slab] a reference file is set but flux_reference='none' would not read it; "// &
                           "set flux_reference='file' or remove the file")
         has_error = .true.
      end if
   end subroutine atm_slab_validate

   subroutine wombatlite_validate(cfg, has_error)
      !! Configure-time envelope of `[ocean.wombatlite] sources`, `gas_exchange`, the external inputs
      !! (`runoff_loads`, `virtual_flux`, `co2_file`, `dust_file`), the uniform initial condition (DIC and
      !! alkalinity > 0 with `sources`) and the WOMBAT-lite tracers and diagnostics named in `[ocean.diag] diags`. Every
      !! refusal names its reason: a silent composition here would be a wrong answer, not a crash. Each reason is
      !! logged and pushed to the error ring (`test_wombatlite_eco :: test_refusals`, for the gas exchange
      !! `test_wombatlite_gasex :: test_refusals`, for the inputs `test_wombatlite_inputs :: test_refusals`, for
      !! the dust `test_dust_refusals` and for the diagnostics `test_wombatlite_diags :: test_refusals` read it
      !! back).
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error

      call wl_check_named_diags(cfg, has_error)
      call wl_check_ic_gas(cfg, has_error)
      call wl_check_loads_files(cfg, has_error)
      call wl_check_sources(cfg, has_error)
   end subroutine wombatlite_validate

   subroutine wl_check_named_diags(cfg, has_error)
      !! WOMBAT-lite tracers and diagnostics named in `[ocean.diag] diags`.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
      logical :: want(N_WL_DIAG)
      logical :: want_tr(N_WL_TRACER_NAME)
      logical :: part_on
      integer :: i

      ! The 13 tracers are registered (canonical, so nameable in `diags`) only with the package on: naming one with it
      ! off is refused, like the 32 fields below, rather than leaving a run with no tracer output and one warning.
      call wl_name_scan(cfg%ocean%diag%diags, WL_TRACER_NAME, want_tr)
      if (.not. cfg%ocean%wombatlite%enable) then
         do i = 1, N_WL_TRACER_NAME
            if (.not. want_tr(i)) cycle
            call wl_refuse(has_error, "[ocean.diag] diags names the WOMBAT-lite tracer '"//trim(WL_TRACER_NAME(i))// &
                           "', which needs [ocean.wombatlite] enable = true")
         end do
      end if
      ! A WOMBAT-lite diagnostic named in `[ocean.diag] diags` needs the part of the package that computes it:
      ! refused here rather than answered with a plane of zeros (every reason is logged).
      call wl_diag_scan(cfg%ocean%diag%diags, want)
      do i = 1, N_WL_DIAG
         if (.not. want(i)) cycle
         select case (WL_DIAG_NEEDS(i))
         case (WL_NEEDS_SINKING)
            part_on = cfg%ocean%wombatlite%sources .and. cfg%ocean%wombatlite%sinking
         case (WL_NEEDS_GAS)
            part_on = cfg%ocean%wombatlite%sources .and. cfg%ocean%wombatlite%gas_exchange
         case default
            part_on = cfg%ocean%wombatlite%sources
         end select
         if (.not. cfg%ocean%wombatlite%enable) then
            call wl_refuse(has_error, "[ocean.diag] diags names the WOMBAT-lite diagnostic '"//trim(WL_DIAG_NAME(i))// &
                           "', which needs [ocean.wombatlite] enable = true")
         else if (.not. part_on) then
            call wl_refuse(has_error, "[ocean.diag] diags names the WOMBAT-lite diagnostic '"//trim(WL_DIAG_NAME(i))// &
                           "', which needs [ocean.wombatlite] "//trim(wl_diag_needs_name(WL_DIAG_NEEDS(i)))// &
                           " = true (and sources = true)")
         end if
      end do
   end subroutine wl_check_named_diags

   subroutine wl_check_ic_gas(cfg, has_error)
      !! Initial condition, sinking and gas exchange.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error

      if (cfg%ocean%wombatlite%sources .and. trim(cfg%ocean%wombatlite%ic_source) == "uniform") then
         if (.not. (cfg%ocean%wombatlite%ic_uniform_dic > 0.0_wp .and. cfg%ocean%wombatlite%ic_uniform_alk > 0.0_wp)) then
            call wl_refuse(has_error, '[ocean.wombatlite] sources = true with ic_source = "uniform" needs '// &
                           "ic_uniform_dic > 0 and ic_uniform_alk > 0 (mol kg-1): the carbonate solve "// &
                           "fails at the first step on a zero or negative DIC or alkalinity")
         end if
      end if
      if (cfg%ocean%wombatlite%sinking .and. .not. cfg%ocean%wombatlite%sources) then
         call report_error("[ocean.wombatlite] sinking = true requires sources = true "// &
                           "(the sinking speeds come from the source step)")
         has_error = .true.
      end if
      if (cfg%ocean%wombatlite%gas_exchange .and. .not. cfg%ocean%wombatlite%sources) then
         call wl_refuse(has_error, "[ocean.wombatlite] gas_exchange = true requires sources = true "// &
                        "(the flux uses the surface carbonate solve of the source step)")
      end if
      if (cfg%ocean%wombatlite%gas_exchange) then
         if (cfg%ocean%wombatlite%wind_const < 0.0_wp .and. .not. cfg%ocean%bulk_flux%enable) then
            call wl_refuse(has_error, "[ocean.wombatlite] gas_exchange = true needs a wind: enable the bulk forcing "// &
                           "([ocean.atm_forcing] + [ocean.bulk_flux]), which also supplies the ice fraction "// &
                           "and the sea-level pressure (the test-only wind_const >= 0 is the other source)")
         end if
         if (.not. (cfg%ocean%wombatlite%xco2 >= 0.0_wp .and. cfg%ocean%wombatlite%xco2 <= 1.0_wp)) then
            call wl_refuse(has_error, "[ocean.wombatlite] xco2 is a mole fraction and must lie in [0, 1] (mol mol-1)")
         end if
         if (.not. (cfg%ocean%wombatlite%xo2 >= 0.0_wp .and. cfg%ocean%wombatlite%xo2 <= 1.0_wp)) then
            call wl_refuse(has_error, "[ocean.wombatlite] xo2 is a mole fraction and must lie in [0, 1] (mol mol-1)")
         end if
         if (.not. (cfg%ocean%wombatlite%pa_per_atm > 0.0_wp)) then
            call wl_refuse(has_error, "[ocean.wombatlite] pa_per_atm (Pa per atmosphere) must be > 0")
         end if
         if (cfg%ocean%wombatlite%wind_const >= 0.0_wp .and. (cfg%ocean%bulk_flux%enable .or. cfg%ocean%ice%enable)) then
            call wl_refuse(has_error, "[ocean.wombatlite] wind_const (test only) is refused with the bulk forcing or sea ice: "// &
                           "it would silently ignore the real wind and the ice cover")
         end if
      end if
   end subroutine wl_check_ic_gas

   subroutine wl_check_loads_files(cfg, has_error)
      !! Runoff loads, virtual fluxes, and the CO2 and dust files.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error

      if (cfg%ocean%wombatlite%runoff_loads) then
         if (.not. cfg%ocean%wombatlite%sources) then
            call wl_refuse(has_error, "[ocean.wombatlite] runoff_loads = true requires sources = true "// &
                           "(the loads are deposited by the source step)")
         end if
         if (trim(cfg%ocean%forcing%freshwater) /= "mass") then
            call wl_refuse(has_error, "[ocean.wombatlite] runoff_loads = true requires [ocean.forcing] freshwater = "// &
                           '"mass": under "virtual" or "none" the runoff water never dilutes the tracers, '// &
                           "so a load would be a pure source with no matching volume")
         end if
         if (.not. (cfg%ocean%dataovr%enable .and. len_trim(cfg%ocean%dataovr%lrunoff%file) > 0)) then
            call wl_refuse(has_error, "[ocean.wombatlite] runoff_loads = true needs a liquid-runoff source: "// &
                           "[ocean.dataovr] enable = true with an lrunoff_file")
         end if
      end if
      if (cfg%ocean%wombatlite%virtual_flux) then
         if (.not. cfg%ocean%wombatlite%sources) then
            call wl_refuse(has_error, "[ocean.wombatlite] virtual_flux = true requires sources = true "// &
                           "(the virtual fluxes are deposited by the source step)")
         end if
         if (len_trim(cfg%ocean%restore%sss_file) == 0 .or. .not. cfg%ocean%restore%enable_restore_salt .or. &
             .not. cfg%ocean%restore%piston_s > 0.0_wp) then
            call wl_refuse(has_error, "[ocean.wombatlite] virtual_flux = true needs the file salinity restoring "// &
                           "([ocean.restore] enable_restore_salt, piston_s > 0, sss_file): the virtual fluxes "// &
                           "scale its salt flux")
         end if
         if (.not. cfg%ocean%wombatlite%sal_global > 0.0_wp) then
            call wl_refuse(has_error, "[ocean.wombatlite] sal_global must be positive")
         end if
      end if
      if (len_trim(cfg%ocean%wombatlite%co2_file) > 0) then
         if (.not. cfg%ocean%wombatlite%gas_exchange) then
            call wl_refuse(has_error, "[ocean.wombatlite] co2_file needs gas_exchange = true")
         end if
         if (len_trim(cfg%start_date) == 0) then
            call wl_refuse(has_error, "[ocean.wombatlite] co2_file needs [time] start_date: the series is stamped in "// &
                           "absolute dates")
         end if
#ifdef RDB_NO_NETCDF
         call wl_refuse(has_error, "[ocean.wombatlite] co2_file needs a NetCDF build (RDB_ENABLE_NETCDF=OFF)")
#endif
         if (len_trim(cfg%ocean%wombatlite%co2_var) == 0) then
            call wl_refuse(has_error, "[ocean.wombatlite] co2_file is set but co2_var is blank")
         end if
      end if
      if (len_trim(cfg%ocean%wombatlite%dust_file) > 0) then
         if (.not. cfg%ocean%wombatlite%sources) then
            call wl_refuse(has_error, "[ocean.wombatlite] dust_file requires sources = true "// &
                           "(the dust is deposited by the source step)")
         end if
#ifdef RDB_NO_NETCDF
         call wl_refuse(has_error, "[ocean.wombatlite] dust_file needs a NetCDF build (RDB_ENABLE_NETCDF=OFF)")
#endif
         if (len_trim(cfg%ocean%wombatlite%dust_var) == 0) then
            call wl_refuse(has_error, "[ocean.wombatlite] dust_file is set but dust_var is blank")
         end if
         select case (trim(cfg%ocean%wombatlite%dust_under_ice))
         case ("full")
            continue
         case ("open_water")
            if (.not. cfg%ocean%bulk_flux%enable) then
               call wl_refuse(has_error, '[ocean.wombatlite] dust_under_ice = "open_water" needs the bulk forcing '// &
                              "([ocean.bulk_flux] enable): the open-water fraction comes from it")
            end if
         case default
            call wl_refuse(has_error, "[ocean.wombatlite] dust_under_ice must be 'full' or 'open_water', got '"// &
                           trim(cfg%ocean%wombatlite%dust_under_ice)//"'")
         end select
      end if
   end subroutine wl_check_loads_files

   subroutine wl_check_sources(cfg, has_error)
      !! What the source step needs from the rest of the configuration.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error

      if (.not. cfg%ocean%wombatlite%sources) return
      if (.not. cfg%ocean%wombatlite%enable) then
         call wl_refuse(has_error, "[ocean.wombatlite] sources = true requires enable = true "// &
                        "(the source step acts on the 13 registered tracers)")
      end if
      if (trim(cfg%ocean%bt%split_scheme) /= "pred_corr") then
         call wl_refuse(has_error, "[ocean.wombatlite] sources = true requires [ocean.bt] "// &
                        "split_scheme = 'pred_corr': a non-linear source applied on the two "// &
                        "identical stages of 'ssp_rk2' and averaged is not one application "// &
                        "(v1 refuses it rather than approximate it)")
      end if
      if (cfg%ocean%bt%n_inner < 1 .and. .not. bt_split_derived(cfg%ocean%bt)) then
         call wl_refuse(has_error, "[ocean.wombatlite] sources = true requires the split-explicit solver "// &
                        "([ocean.bt] n_inner >= 1 or auto_n_inner = true): the unsplit stepper "// &
                        "is a two-stage average and has no single application point")
      end if
      if (.not. cfg%ocean%thermo%enable_thermodynamics) then
         call wl_refuse(has_error, "[ocean.wombatlite] sources = true requires [ocean.thermo] "// &
                        "enable_thermodynamics = true (the source rides the thermo cadence)")
      end if
      if (.not. cfg%ocean%forcing%enable_components .or. &
          trim(cfg%ocean%thermo%sw_source) /= "q_sw") then
         call wl_refuse(has_error, "[ocean.wombatlite] sources = true requires the shortwave component: "// &
                        "[ocean.forcing] enable_components = true and [ocean.thermo] "// &
                        "sw_source = 'q_sw' (the light model reads the net shortwave sw_net; "// &
                        "without it every column would be dark)")
      end if
      if (cfg%ocean%cavity_dyn%enable) then
         call wl_refuse(has_error, "[ocean.wombatlite] sources = true is refused with an ice-shelf cavity "// &
                        "([ocean.cavity_dyn] enable = true): the carbonate chemistry takes its pressure from "// &
                        "the depth below the top of the live column, which under a cavity is the ice base, "// &
                        "not the sea surface")
      end if
      if (cfg%ocean%wetdry%enable) then
         call wl_refuse(has_error, "[ocean.wombatlite] sources = true is refused with dynamic wetting and drying "// &
                        "([ocean.wetdry] enable = true): the light and ecosystem step is untested in "// &
                        "columns that dry to a centimetre-scale film")
      end if
      if (.not. (cfg%ocean%epbl%enable .or. (cfg%ocean%vmix%use_closure .and. cfg%ocean%vmix%use_kpp))) then
         call wl_refuse(has_error, "[ocean.wombatlite] sources = true requires a boundary-layer depth: [ocean.epbl] "// &
                        "enable = true, or [ocean.vmix] use_kpp = true with use_closure = true. Without one "// &
                        "the depth would be 0 m, so no layer would count as mixed (the mixed-layer light "// &
                        "would be the layer light and the iron coagulation would use its below-mixed-layer "// &
                        "factor everywhere)")
      end if
      if (cfg%ocean%wombatlite%dt_npzd < 1.0_wp) then
         call wl_refuse(has_error, "[ocean.wombatlite] dt_npzd must be >= 1 s")
      end if
   end subroutine wl_check_sources

   subroutine wl_refuse(has_error, reason)
      !! Log `reason`, push it to the error ring and mark the configuration refused.
      logical, intent(inout) :: has_error
      character(len=*), intent(in) :: reason
      call report_error(reason)
      call error_ring_push(reason)
      has_error = .true.
   end subroutine wl_refuse

   subroutine fw_mass_validate(cfg, has_error)
      !! Configure-time envelope of `[ocean.forcing] freshwater = "mass"` (real Boussinesq
      !! fresh-water volume, `rdb_ocean_surface_fw_mass`).  Every refusal names its reason: a
      !! silent composition here would be a wrong answer, not a crash.
      use rdb_constants, only: VCOORD_EULERIAN_Z, VCOORD_LAGRANGIAN
      use rdb_ice_config, only: ice_scheme_is_cice
      use rdb_vcoord, only: parse_vcoord_type
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
      integer :: vc
      logical :: deferred

      if (.not. cfg%ocean%forcing%enable_components) then
         call report_error("[ocean.forcing] freshwater='mass' requires enable_components=true "// &
                           "(fw_net and Q_salt_tracer are assembler outputs of the component set)")
         has_error = .true.
      end if
      if (.not. cfg%ocean%thermo%enable_thermodynamics) then
         call report_error("[ocean.forcing] freshwater='mass' requires "// &
                           "[ocean.thermo] enable_thermodynamics=true (the mass step rides "// &
                           "the thermo-cadence surface-flux application)")
         has_error = .true.
      end if
      if (.not. (cfg%ocean%forcing%fw_evap_cfl_limit > 0.0_wp .and. &
                 cfg%ocean%forcing%fw_evap_cfl_limit < 1.0_wp)) then
         call report_error("[ocean.forcing] fw_evap_cfl_limit must lie in (0, 1): a "// &
                           "limit of 1 would let one withdrawal empty a layer and take its "// &
                           "dissolved content with it")
         has_error = .true.
      end if
      if (cfg%ocean%bt%n_inner < 1 .and. .not. bt_split_derived(cfg%ocean%bt)) then
         call report_error("[ocean.forcing] freshwater='mass' requires the split-explicit "// &
                           "solver ([ocean.bt] n_inner >= 1 or auto_n_inner=true): the "// &
                           "unsplit stepper has no ALE remap and no bt_eta re-derive, so the "// &
                           "added volume would pile up in the top layer for ever")
         has_error = .true.
      end if
      vc = parse_vcoord_type(cfg%vcoord_type, VCOORD_EULERIAN_Z)
      if (vc == VCOORD_EULERIAN_Z) then
         call report_error("[ocean.forcing] freshwater='mass' is refused with the 'eulerian_z' "// &
                           "vertical coordinate: its remap returns early and its target ignores "// &
                           "eta, so the added volume would pile up in the top layer for ever.  "// &
                           "Use sigma, zstar, zstar_full, zstar_sigma, z_fixed, rho or hycom.")
         has_error = .true.
      end if
      if (vc == VCOORD_LAGRANGIAN) then
         call report_error("[ocean.forcing] freshwater='mass' is refused with the 'lagrangian' "// &
                           "vertical coordinate: it has no remap, so the top layer would grow "// &
                           "without bound under a persistent P - E.  Use sigma, zstar, zstar_full, "// &
                           "zstar_sigma, z_fixed, rho or hycom.")
         has_error = .true.
      end if
      if (cfg%ocean%wetdry%enable) then
         call report_error("[ocean.forcing] freshwater='mass' is refused with [ocean.wetdry] "// &
                           "enable=true: its positive-definite outflow limiter is the other "// &
                           "writer of the top-layer thickness and would have to see the volume.")
         has_error = .true.
      end if
      if (cfg%ocean%cavity_dyn%enable .or. cfg%ocean%cavity_melt%enable) then
         call report_error("[ocean.forcing] freshwater='mass' is refused with the ice-shelf "// &
                           "cavity ([ocean.cavity_dyn] / [ocean.cavity_melt]): the "// &
                           "cover-masked mass twin is untested.")
         has_error = .true.
      end if
      if (cfg%ocean%ice%enable) then
         if (.not. ice_scheme_is_cice(cfg)) then
            call report_error("[ocean.forcing] freshwater='mass' is refused with sea ice "// &
                              "scheme='sis2': the SIS2-derived brine coupler has no mass slot.")
            has_error = .true.
         else
            ! The CICE-port hand-off under real mass: the ocean takes the ice's fresh water as
            ! `seaice_melt` and loses it when ice grows, so (a) the frazil mass and salt must
            ! reach the hand-off at all (`update_ocn_f`), else the ice gains water the ocean
            ! does not lose and the coupled ledger cannot close, and (b) the ice's weight
            ! rides the surface pressure (`ice_load`), else the ocean loses the water from
            ! under the ice only and a metre-scale sea-surface step at the ice edge drives a
            ! spurious barotropic flow (Campin et al. 2008; Adcroft et al. 2019).
            if (.not. cfg%ocean%ice_thermo%update_ocn_f) then
               call report_error("[ocean.forcing] freshwater='mass' with sea ice requires "// &
                                 "[ocean.ice_thermo] update_ocn_f=true: with false the "// &
                                 "frazil water and salt never reach the hand-off, so the ice "// &
                                 "gains mass the ocean does not lose and the coupled water "// &
                                 "ledger cannot close.")
               has_error = .true.
            end if
            if (.not. cfg%ocean%psurf%enable) then
               call report_error("[ocean.forcing] freshwater='mass' with sea ice requires "// &
                                 "[ocean.psurf] enable=true (the ice mass loading rides the "// &
                                 "surface-pressure seam).")
               has_error = .true.
            end if
            if (.not. cfg%ocean%psurf%ice_load) then
               call report_error("[ocean.forcing] freshwater='mass' with sea ice requires "// &
                                 "[ocean.psurf] ice_load=true: without the ice's weight on "// &
                                 "the surface pressure the water frozen out is removed from "// &
                                 "under the ice only, a sea-surface step of the ice thickness "// &
                                 "that drives a spurious barotropic flow.")
               has_error = .true.
            end if
         end if
      end if
      deferred = cfg%ocean%vmix%dt_therm_ratio > 1 .and. .not. cfg%ocean%vmix%diabatic_first
      if (cfg%ocean%vmix%dt_tracer_advect_ratio > 1 .and. .not. deferred) then
         call report_error("[ocean.forcing] freshwater='mass' with [ocean.vmix] "// &
                           "dt_tracer_advect_ratio > 1 requires the deferred thermo order "// &
                           "(dt_therm_ratio > 1 and diabatic_first=false): an in-window source "// &
                           "on a frozen tracer breaks the window drain's thickness reconstruction.")
         has_error = .true.
      end if
   end subroutine fw_mass_validate

   subroutine validate_balanced_vortex(cfg, has_error)
      !! Config conflicts of `ic_config = "balanced_vortex"`.  The IC is
      !! built from an analytic Boussinesq hydrostatic pressure anomaly, so
      !! it needs a linear EOS (the density anomaly is `-alpha_T * dT`), a
      !! cartesian beta-plane f, a flat bed, and a vortex that the grid
      !! resolves (R >= 3 dx).  Gradient-wind real-root existence depends on
      !! the field and is checked at seed time.
      type(config_t), intent(in) :: cfg
      logical, intent(inout) :: has_error
      real(wp) :: dmax, dtdz_min, y_lo, y_hi, f_lo, f_hi

      if (trim(cfg%ocean%eos%eos) /= "linear") then
         call report_error("ic_config='balanced_vortex' requires [ocean.eos] "// &
                           "eos='linear' (the analytic pressure anomaly uses "// &
                           "rho' = -alpha_T*dT); got '"//trim(cfg%ocean%eos%eos)//"'")
         has_error = .true.
      end if
      if (trim(cfg%ocean%grid%grid_config) /= "cartesian") then
         call report_error("ic_config='balanced_vortex' requires [ocean.grid] "// &
                           "grid_config='cartesian'")
         has_error = .true.
      end if
      if (trim(cfg%ocean%grid%coriolis_scheme) /= "beta_plane") then
         call report_error("ic_config='balanced_vortex' requires "// &
                           "coriolis_scheme='beta_plane' (f0 + beta*(y-y_ref))")
         has_error = .true.
      end if
      if (trim(cfg%ocean%topo%topo_config) /= "flat") then
         call report_error("ic_config='balanced_vortex' requires topo_config='flat'")
         has_error = .true.
      end if
      if (abs(cfg%coriolis_f) < VORTEX_F_MIN) then
         call report_error("ic_config='balanced_vortex' requires coriolis_f /= 0 "// &
                           "(|f0| >= "//to_string(VORTEX_F_MIN)//" 1/s): geostrophy is "// &
                           "singular on an f = 0 grid")
         has_error = .true.
      end if
      ! f = f0 + beta (y - y_ref) is linear in y, so its minimum |f| over the
      ! whole grid (ghost rows included: y from -nghost*dy to (ny+nghost)*dy)
      ! is at an end or at the zero crossing the seed would divide by.
      y_lo = -real(cfg%nghost, wp)*cfg%dy
      y_hi = (real(cfg%ny, wp) + real(cfg%nghost, wp))*cfg%dy
      f_lo = cfg%coriolis_f + cfg%ocean%topo%coriolis_beta*(y_lo - cfg%ocean%topo%coriolis_y_ref)
      f_hi = cfg%coriolis_f + cfg%ocean%topo%coriolis_beta*(y_hi - cfg%ocean%topo%coriolis_y_ref)
      if (f_lo*f_hi <= 0.0_wp .and. cfg%ocean%topo%coriolis_beta /= 0.0_wp) then
         call report_error("ic_config='balanced_vortex': f changes sign on the grid; f = 0 at y = "// &
                           to_string(cfg%ocean%topo%coriolis_y_ref - &
                                     cfg%coriolis_f/cfg%ocean%topo%coriolis_beta)// &
                           " m (grid spans y = "//to_string(y_lo)//" .. "//to_string(y_hi)// &
                           " m); geostrophy is singular there")
         has_error = .true.
      else if (min(abs(f_lo), abs(f_hi)) < VORTEX_F_MIN) then
         call report_error("ic_config='balanced_vortex': |f| falls below "// &
                           to_string(VORTEX_F_MIN)//" 1/s at the grid edge (f = "// &
                           to_string(f_lo)//" at y = "//to_string(y_lo)//", "// &
                           to_string(f_hi)//" at y = "//to_string(y_hi)//" m)")
         has_error = .true.
      end if
      dmax = max(cfg%dx, cfg%dy)
      if (cfg%ocean%ic%vortex_radius < VORTEX_MIN_CELLS_PER_RADIUS*dmax) then
         call report_error("vortex_radius = "//to_string(cfg%ocean%ic%vortex_radius)// &
                           " m must be >= "//to_string(VORTEX_MIN_CELLS_PER_RADIUS)// &
                           " dx = "//to_string(VORTEX_MIN_CELLS_PER_RADIUS*dmax)//" m")
         has_error = .true.
      end if
      if (cfg%ocean%ic%vortex_hv <= 0.0_wp) then
         call report_error("vortex_hv must be > 0")
         has_error = .true.
      end if
      ! Static stability.  Warm core: the anomaly adds stratification.  Cold
      ! core (dT < 0): the anomaly -|dT| exp(-d^2/Hv^2) warms with depth, with
      ! largest gradient at d = Hv/sqrt(2) of sqrt(2) exp(-1/2) |dT|/Hv =
      ! 0.858 |dT|/Hv (K/m); the background dT/dz must exceed it or N^2 < 0.
      if (cfg%ocean%ic%vortex_dT < 0.0_wp .and. cfg%ocean%ic%vortex_hv > 0.0_wp) then
         dtdz_min = sqrt(2.0_wp)*safe_exp(-0.5_wp)*abs(cfg%ocean%ic%vortex_dT)/cfg%ocean%ic%vortex_hv
         if (cfg%ocean%ic%vortex_dT_dz <= dtdz_min) then
            call report_error("balanced_vortex is statically UNSTABLE (N^2 < 0 in the core): "// &
                              "a cold core dT = "//to_string(cfg%ocean%ic%vortex_dT)// &
                              " degC needs vortex_dT_dz > sqrt(2)*exp(-1/2)*|dT|/Hv = "// &
                              to_string(dtdz_min)//" K/m; got "// &
                              to_string(cfg%ocean%ic%vortex_dT_dz))
            has_error = .true.
         end if
      end if
      if (trim(cfg%ocean%ic%vortex_balance) /= "geostrophic" .and. &
          trim(cfg%ocean%ic%vortex_balance) /= "gradient" .and. &
          trim(cfg%ocean%ic%vortex_balance) /= "none") then
         call report_error("vortex_balance must be 'geostrophic', 'gradient', or 'none'")
         has_error = .true.
      end if
   end subroutine validate_balanced_vortex

   ! ======================================================================
   ! [ocean.dataovr] predicates (PR-15).
   !
   ! Pure and non-aborting by design: a `pure` function cannot `error
   ! stop`, which is exactly what makes these testable from both sides
   ! without a subprocess/death-test harness — the house idiom, see
   ! `ice_hlim_spec_is_valid` / `zinit_dims_ok` / `data_input_dims_ok`.
   ! `validate_config` turns a `.false.` into the abort.
   ! ======================================================================

   module subroutine check_dataovr_file(e, tag, has_error)
      !! Existence check for one tag's file.  NOT `pure` — `inquire` is
      !! an I/O statement, which is exactly why this is a subroutine
      !! setting `has_error` rather than another predicate: the pure
      !! ones above stay pure and independently testable, and this
      !! keeps the filesystem dependency in one visible place.
      !! Silent for a tag that names no file.
      type(dataovr_entry_config_t), intent(in) :: e
      character(len=*), intent(in) :: tag
      logical, intent(inout) :: has_error
      logical :: exists

      if (len_trim(e%file) == 0) return
      inquire (file=trim(e%file), exist=exists)
      if (.not. exists) then
         call report_error("[ocean.dataovr] "//tag//"_file not found: '"// &
                           trim(e%file)//"'")
         has_error = .true.
      end if
   end subroutine check_dataovr_file

   pure module function dataovr_entry_is_valid(e) result(ok)
      !! `.true.` unless a tag names a file without naming the variable
      !! inside it.  A blank `file` (tag not file-driven) is valid, and
      !! a `var` with no `file` is harmless — the tag simply never
      !! registers — so only the one combination is rejected.
      type(dataovr_entry_config_t), intent(in) :: e
      logical :: ok
      ok = .not. (len_trim(e%file) > 0 .and. len_trim(e%var) == 0)
   end function dataovr_entry_is_valid

   pure module function dataovr_time_is_valid(cfg) result(ok)
      !! `.true.` unless `time_mode='cyclic'` was requested without a
      !! positive `cycle_period`.  Checked only for the cyclic mode;
      !! `cycle_period` is ignored by `linear`/`static`.
      type(ocean_dataovr_config_t), intent(in) :: cfg
      logical :: ok
      ok = .true.
      if (trim(cfg%time_mode) == "cyclic") ok = (cfg%cycle_period > 0.0_wp)
   end function dataovr_time_is_valid

   pure module function dataovr_freshwater_needs_components(cfg, use_components) result(bad)
      !! `.true.` when `evap`/`lprec` are file-driven but the
      !! surface-flux component set they write into is switched off.
      !! Note the polarity: this reports the PROBLEM, not validity —
      !! named for how it reads at the call site.
      type(ocean_dataovr_config_t), intent(in) :: cfg
      logical, intent(in) :: use_components
      logical :: bad
      bad = (len_trim(cfg%evap%file) > 0 .or. len_trim(cfg%lprec%file) > 0 .or. &
             len_trim(cfg%lrunoff%file) > 0 .or. len_trim(cfg%frunoff%file) > 0) &
            .and. (.not. use_components)
   end function dataovr_freshwater_needs_components

   pure module function dataovr_runoff_needs_freshwater(cfg, fw_mode) result(bad)
      !! `.true.` when a runoff tag is file-driven under `freshwater = "none"` (the legacy
      !! sums never read `lrunoff`/`frunoff`).  Reports the PROBLEM, like its siblings.
      use rdb_ocean_surface_flux, only: SURF_FW_NONE
      type(ocean_dataovr_config_t), intent(in) :: cfg
      integer, intent(in) :: fw_mode
         !! `parse_surface_freshwater` of `[ocean.forcing] freshwater`.
      logical :: bad
      bad = (len_trim(cfg%lrunoff%file) > 0 .or. len_trim(cfg%frunoff%file) > 0) &
            .and. fw_mode == SURF_FW_NONE
   end function dataovr_runoff_needs_freshwater

   pure module function dataovr_heat_salt_clobbers_ice(cfg, use_components, ice_enable) result(bad)
      !! `.true.` when a heat/salt data file, sea ice and the component set
      !! OFF coincide: the reader and the ice coupler then write the same
      !! `Q_heat`/`Q_salt`.  Reports the PROBLEM (like its freshwater twin).
      type(ocean_dataovr_config_t), intent(in) :: cfg
      logical, intent(in) :: use_components, ice_enable
      logical :: bad
      bad = ice_enable .and. (.not. use_components) .and. &
            (len_trim(cfg%heat%file) > 0 .or. len_trim(cfg%salt%file) > 0)
   end function dataovr_heat_salt_clobbers_ice

   pure module function atm_forcing_prereq_code(cfg) result(code)
      !! First failing prerequisite of `[ocean.atm_forcing] enable` as an
      !! `ATM_PREREQ_*` code (`ATM_PREREQ_OK` when all hold). Independent of
      !! the NetCDF build and of the engine-wiring refusal, so each reason
      !! is testable on every toolchain.
      type(config_t), intent(in) :: cfg
      integer :: code

      code = ATM_PREREQ_OK
      if (len_trim(cfg%start_date) == 0) then
         code = ATM_PREREQ_START_DATE
      else if (.not. cfg%ocean%forcing%enable_components) then
         code = ATM_PREREQ_COMPONENTS
      else if (trim(cfg%ocean%grid%grid_config) == "cartesian") then
         code = ATM_PREREQ_CARTESIAN
      else if (len_trim(cfg%ocean%atm_forcing%filelist_tas) == 0 .or. &
               len_trim(cfg%ocean%atm_forcing%filelist_huss) == 0 .or. &
               len_trim(cfg%ocean%atm_forcing%filelist_uas) == 0 .or. &
               len_trim(cfg%ocean%atm_forcing%filelist_vas) == 0 .or. &
               len_trim(cfg%ocean%atm_forcing%filelist_psl) == 0 .or. &
               len_trim(cfg%ocean%atm_forcing%filelist_rlds) == 0 .or. &
               len_trim(cfg%ocean%atm_forcing%filelist_rsds) == 0 .or. &
               len_trim(cfg%ocean%atm_forcing%filelist_prra) == 0 .or. &
               len_trim(cfg%ocean%atm_forcing%filelist_prsn) == 0) then
         code = ATM_PREREQ_FILELIST
      else if (cfg%ocean%thermo%sw_pen_frac > 0.0_wp .and. &
               trim(cfg%ocean%thermo%sw_source) /= "q_sw") then
         code = ATM_PREREQ_SW_SOURCE
      else if (len_trim(cfg%ocean%dataovr%tau_x%file) > 0 .or. &
               len_trim(cfg%ocean%dataovr%tau_y%file) > 0 .or. &
               len_trim(cfg%ocean%dataovr%heat%file) > 0 .or. &
               len_trim(cfg%ocean%dataovr%evap%file) > 0 .or. &
               len_trim(cfg%ocean%dataovr%lprec%file) > 0) then
         code = ATM_PREREQ_DATAOVR
      else if (.not. cfg%ocean%bulk_flux%enable) then
         code = ATM_PREREQ_BULK_FLUX
      else if (.not. bulk_flux_config_n_iter_ok(cfg%ocean%bulk_flux)) then
         code = ATM_PREREQ_N_ITER
      else if (cfg%ocean%atm_forcing%orb_year /= 1990) then
         code = ATM_PREREQ_ORB_YEAR
      end if
   end function atm_forcing_prereq_code

   pure module function atm_forcing_prereq_message(code) result(msg)
      !! The fail-loud message for an `ATM_PREREQ_*` code.
      integer, intent(in) :: code
      character(len=:), allocatable :: msg

      select case (code)
      case (ATM_PREREQ_START_DATE)
         msg = "[ocean.atm_forcing] enable=true requires [time] start_date "// &
               "(absolute file-time axes need a model-clock epoch)"
      case (ATM_PREREQ_COMPONENTS)
         msg = "[ocean.atm_forcing] enable=true requires [ocean.forcing] "// &
               "enable_components=true (the bulk-flux outputs land on the component set)"
      case (ATM_PREREQ_CARTESIAN)
         msg = "[ocean.atm_forcing] enable=true requires a non-cartesian "// &
               "[ocean.grid] grid_config (spherical/supergrid/tripolar) -- a "// &
               "cartesian grid has no geographic lon/lat to regrid the atmosphere onto"
      case (ATM_PREREQ_FILELIST)
         msg = "[ocean.atm_forcing] enable=true requires all nine filelist_<field> "// &
               "paths (tas/huss/uas/vas/psl/rlds/rsds/prra/prsn) -- a blank one is a "// &
               "fail-loud setup, never a silently-skipped field"
      case (ATM_PREREQ_SW_SOURCE)
         msg = "[ocean.atm_forcing] enable=true with [ocean.thermo] "// &
               "sw_pen_frac > 0 requires sw_source='q_sw' (the atmosphere writes "// &
               "q_sw, not net_heat)"
      case (ATM_PREREQ_DATAOVR)
         msg = "[ocean.atm_forcing] enable=true conflicts with [ocean.dataovr] "// &
               "tau_x/tau_y/heat/evap/lprec -- both would write the same surface-flux "// &
               "components (a salt_file MAY coexist: SSS restoring is independent)"
      case (ATM_PREREQ_BULK_FLUX)
         msg = "[ocean.atm_forcing] enable=true requires [ocean.bulk_flux] "// &
               "enable=true (set it explicitly)"
      case (ATM_PREREQ_N_ITER)
         msg = "[ocean.bulk_flux] n_iter must be >= 1"
      case (ATM_PREREQ_ORB_YEAR)
         msg = "[ocean.atm_forcing] orb_year is not wired yet (the coszen kernel "// &
               "uses fixed Spencer (1971) coefficients); leave it at the default 1990"
      case default
         msg = ""
      end select
   end function atm_forcing_prereq_message

   pure module function dataovr_any_tag_set(cfg) result(any_set)
      !! `.true.` when at least one tag names a file, i.e. enabling the
      !! group would actually do something.
      type(ocean_dataovr_config_t), intent(in) :: cfg
      logical :: any_set
      any_set = len_trim(cfg%tau_x%file) > 0 .or. len_trim(cfg%tau_y%file) > 0 .or. &
                len_trim(cfg%heat%file) > 0 .or. len_trim(cfg%evap%file) > 0 .or. &
                len_trim(cfg%lprec%file) > 0 .or. len_trim(cfg%salt%file) > 0 .or. &
                len_trim(cfg%lrunoff%file) > 0 .or. len_trim(cfg%frunoff%file) > 0
   end function dataovr_any_tag_set

   pure module function ice_hlim_count(hlim) result(n)
      !! Length of the LEADING run of non-sentinel (>= 0) entries in
      !! `[ocean.ice] hlim` (PR-58). Contiguity matters here (unlike
      !! `apply_layer_rho_init`'s bare `count(>= 0)`): a value AFTER the
      !! first sentinel is silently dropped by this count, so
      !! `ice_hlim_spec_is_valid` checks contiguity explicitly rather than
      !! trusting the count alone.
      real(wp), intent(in) :: hlim(:)
      integer :: n
      integer :: k

      n = 0
      do k = 1, size(hlim)
         if (hlim(k) < 0.0_wp) exit
         n = n + 1
      end do
   end function ice_hlim_count

   pure module subroutine ice_hlim_spec_is_valid(hlim, ncat, ok, reason)
      !! Shape/monotonicity predicate for a supplied `[ocean.ice] hlim` list. A SUBROUTINE (a pure
      !! function may not carry `intent(out)`). `n = ice_hlim_count(hlim)`; `ok` iff ALL of:
      !!   (a) n >= 2: one edge leaves no width to extrapolate (fails loud, not SIS2's default).
      !!   (b) n <= ncat + 1: more edges than ITD bins.
      !!   (c) all(hlim(n+1:) < 0): contiguity, no value after the first sentinel.
      !!   (d) hlim(1) > 0: `mh_lim(1) > 0` is a live gate in `ice_adjust_categories`.
      !!   (e) hlim(k+1) > hlim(k), k = 1..n-1: strictly increasing.
      !! (d) and (e) on the supplied list suffice for the full `h_lim` (extrapolation keeps both).
      real(wp), intent(in) :: hlim(:)
      integer, intent(in) :: ncat
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: reason
      integer :: n, k

      n = ice_hlim_count(hlim)
      ok = .false.
      reason = ""

      if (n < 2) then
         reason = "hlim must supply >= 2 entries (a single edge has no "// &
                  "width to extrapolate); got "//to_string(n)
         return
      end if
      if (n > ncat + 1) then
         reason = "hlim supplies "//to_string(n)//" entries, more than "// &
                  "ncat+1 ("//to_string(ncat + 1)//")"
         return
      end if
      if (.not. all(hlim(n + 1:) < 0.0_wp)) then
         reason = "hlim is not a contiguous leading run: a value follows "// &
                  "the first sentinel (entry "//to_string(n + 1)//")"
         return
      end if
      if (hlim(1) <= 0.0_wp) then
         reason = "hlim(1) must be > 0"
         return
      end if
      do k = 1, n - 1
         if (.not. (hlim(k + 1) > hlim(k))) then
            reason = "hlim must be strictly increasing (violated at entry "// &
                     to_string(k + 1)//")"
            return
         end if
      end do

      ok = .true.
      reason = "ok"
   end subroutine ice_hlim_spec_is_valid

   pure module function resolve_bt_halo(requested, compute_size, exclusion_active, nghost, min_tile, n_inner, &
                                        fold) result(width)
      !! Resolve the `[ocean.bt] bt_halo` sentinel to a concrete march-in width.
      !!   * `requested >= 0` (explicit): returned UNCHANGED; the fail-loud checks police it.
      !!   * `requested == BT_HALO_AUTO_SENTINEL` (-1, default): AUTO, resolved to
      !!     * 0 on one rank, or when a feature not proven bitwise by `test_ocean_decomp_bitid_mpi`
      !!       is active (`exclusion_active`, see `bt_halo_auto_exclusion`); or
      !!     * else the widest `BT_HALO_AUTO_LADDER` rung not above `BT_HALO_AUTO_WIDTH`, shrunk
      !!       (never refused) to fit: `n_inner` (a width past `n_inner - nghost + 2` buys nothing)
      !!       and `nghost + W <= min_tile` (one more across the tripolar fold); 0 when none fits or
      !!       `n_inner` is known and below `BT_HALO_AUTO_MIN_NINNER`.
      !! `n_inner <= 0` means not known yet; the engine narrows the result later.
      integer, intent(in) :: requested
         !! The input value: BT_HALO_AUTO_SENTINEL (-1) for auto, else >= 0.
      integer, intent(in) :: compute_size
         !! Number of compute ranks (1 = serial).
      logical, intent(in) :: exclusion_active
         !! .true. iff any march-in exclusion feature is on (see
         !! `bt_halo_auto_exclusion`).
      integer, intent(in) :: nghost
         !! Model ghost width.
      integer, intent(in) :: min_tile
         !! Smallest tile extent, `min(nx/px, ny/py)` cells.
      integer, intent(in) :: n_inner
         !! Barotropic substeps per solve; <= 0 if not known yet.
      logical, intent(in) :: fold
         !! .true. across a tripolar north fold (tile must be one cell larger).
      integer :: width
      integer :: w, cap, c
      width = 0
      if (requested >= 0) then
         width = requested
         return
      end if
      if (compute_size <= 1 .or. exclusion_active) return
      if (n_inner > 0) then
         if (n_inner < BT_HALO_AUTO_MIN_NINNER) return
      end if
      ! Only widths a `bth*` case proves: 2, 4, 8 (and 16 once a case does);
      ! take the widest candidate not above the target / n_inner cap that fits.
      cap = BT_HALO_AUTO_WIDTH
      if (n_inner > 0) cap = min(cap, n_inner - nghost + 2)
      do c = 1, size(BT_HALO_AUTO_LADDER)
         w = BT_HALO_AUTO_LADDER(c)
         if (w > cap) cycle
         if (nghost + w + merge(1, 0, fold) > min_tile) cycle
         width = w
         exit
      end do
   end function resolve_bt_halo

   pure function any_chapman_edge(cfg) result(any_ch)
      !! True iff any of the four `[ocean.bc]` edges is `chapman`.
      use rdb_ocean_boundary_types, only: ocean_bc_type_from_string, OBC_CHAPMAN
      type(config_t), intent(in) :: cfg
      logical :: any_ch
      any_ch = ocean_bc_type_from_string(cfg%ocean%bc%west) == OBC_CHAPMAN .or. &
               ocean_bc_type_from_string(cfg%ocean%bc%east) == OBC_CHAPMAN .or. &
               ocean_bc_type_from_string(cfg%ocean%bc%south) == OBC_CHAPMAN .or. &
               ocean_bc_type_from_string(cfg%ocean%bc%north) == OBC_CHAPMAN
   end function any_chapman_edge

   pure module subroutine bt_halo_auto_exclusion(cfg, excluded, reason)
      !! Single source of truth for the AUTO exclusion set: every configuration
      !! NOT covered by a passing bitwise `bth*` / `bthx*` case of
      !! `test_ocean_decomp_bitid_mpi` resolves AUTO to 0.  Reports whether ANY
      !! exclusion is active and names the first one (for the AUTO resolution
      !! log).  When none is active, `reason` is "".  The first seven also
      !! refuse an EXPLICIT `bt_halo > 0` in `validate_config`; the rest are
      !! only "unproven", so an explicit width is honoured there.
      use rdb_ocean_boundary_types, only: ocean_bc_type_from_string, OBC_WALL, OBC_OPEN, OBC_TIDAL, &
                                          OBC_PERIODIC, OBC_TRIPOLAR_FOLD
      type(config_t), intent(in) :: cfg
      logical, intent(out) :: excluded
      character(len=:), allocatable, intent(out) :: reason
      integer :: e
      integer :: et(4)
      character(len=16), parameter :: EDGE_NAME(4) = [character(len=16) :: "west", "east", "south", "north"]
      reason = ""
      if (cfg%ocean%wetdry%enable) then
         reason = "wetdry enable"
      else if (cfg%ocean%bt%use_cont_type) then
         reason = "use_cont_type"
      else if (cfg%ocean%bt%upstream_h_face) then
         reason = "upstream_h_face"
      else if (any_chapman_edge(cfg)) then
         reason = "chapman [ocean.bc] edge"
      else if (cfg%ocean%cavity_dyn%enable) then
         reason = "cavity_dyn enable"
      else if (cfg%ocean%psurf%rigid_ice) then
         reason = "[ocean.psurf] rigid_ice"
      else if (len_trim(cfg%ocean%obc_data%west_file) + len_trim(cfg%ocean%obc_data%east_file) + &
               len_trim(cfg%ocean%obc_data%south_file) + len_trim(cfg%ocean%obc_data%north_file) > 0) then
         reason = "[ocean.obc_data] edge files"
      else if (cfg%ocean%bt%inhalo_march) then
         reason = "inhalo_march"
      else if (bt_dtbt_is_set(cfg%ocean%bt) .and. cfg%ocean%bt%dtbt_reset_period >= 0.0_wp) then
         reason = "dtbt_reset_period >= 0 (n_inner re-derived mid-run)"
      else if (cfg%ocean%cavity_melt%enable) then
         reason = "cavity_melt enable"
      else if (cfg%ocean%sponge%enable) then
         reason = "[ocean.sponge] enable"
      end if
      if (len_trim(reason) == 0) then
         ! Edges: only the types a `bth*` case proves (wall, Flather / open,
         ! tidal, periodic, the tripolar fold).  Clamped, sponge, nested,
         ! inflow and discharge edges have none.
         et = [ocean_bc_type_from_string(cfg%ocean%bc%west), ocean_bc_type_from_string(cfg%ocean%bc%east), &
               ocean_bc_type_from_string(cfg%ocean%bc%south), ocean_bc_type_from_string(cfg%ocean%bc%north)]
         do e = 1, 4
            if (et(e) /= OBC_WALL .and. et(e) /= OBC_OPEN .and. et(e) /= OBC_TIDAL .and. &
                et(e) /= OBC_PERIODIC .and. et(e) /= OBC_TRIPOLAR_FOLD) then
               reason = trim(EDGE_NAME(e))//" [ocean.bc] edge type (clamped / sponge / nested / inflow / discharge)"
               exit
            end if
         end do
      end if
      if (len_trim(reason) == 0) then
         if (cfg%ocean%bc%radiation_scheme /= "anomaly") then
            reason = "[ocean.bc] radiation_scheme /= anomaly (Orlanski)"
         else if (cfg%ocean%bc%nudge_tau_in /= 0.0_wp .or. cfg%ocean%bc%nudge_tau_out /= 0.0_wp) then
            reason = "[ocean.bc] open-edge nudging"
         else if (cfg%ocean%bc%res_lscale_out /= 0.0_wp .or. cfg%ocean%bc%res_lscale_in /= 0.0_wp) then
            reason = "[ocean.bc] open-edge tracer reservoir"
         end if
      end if
      excluded = len_trim(reason) > 0
   end subroutine bt_halo_auto_exclusion

   pure module function p_top_has_producer(cfg) result(has)
      !! What writes `multilayer_state_t%p_top`? `p_top = metrics%p_ice_ref + sf%p_surf` has two
      !! producers, and both count:
      !!   * `[ocean.psurf] enable`: the atmospheric seam, refreshed once per outer step;
      !!   * `[ocean.cavity_dyn] enable`: the STATIC ice-shelf load `p_ice_ref =
      !!     rho_ref*GRAVITY*z_draft`, assembled at configure. Static is not absent: the draft never
      !!     changes, so nothing refreshes.
      !! The `[ocean.pgf] p_top_in_bc` inert-knob warning must name both: under a cavity with a
      !! varying draft `p_top_in_bc` is REQUIRED, not inert.
      type(config_t), intent(in) :: cfg
      logical :: has
      has = cfg%ocean%psurf%enable .or. cfg%ocean%cavity_dyn%enable
   end function p_top_has_producer

   pure module function bbl_glue_is_effective(cfg) result(on)
      !! Will `[ocean.vdiff] bbl_glue` actually be ON after setup?
      !!
      !! `vdiff_bbl_configure` (`rdb_ocean_vdiff.F90`) turns a requested
      !! glue OFF when its effective drag coefficient or BBL thickness is
      !! not positive: quadratic `cd <= 0`, linear `bg_vel <= 0` (no
      !! `cd = r·hbbl/bg_vel`) or `r <= 0`, or `hbbl` and its `hbbl_visc`
      !! fallback both `<= 0`.  This is the same predicate on `cfg`, so a
      !! configure check that only holds while the glue is on (the
      !! `implicit_drag` + `hbbl > 0` exception) cannot accept an input
      !! the setup then runs without it.  Keep the two in step.
      type(config_t), intent(in) :: cfg
      logical :: on
      real(wp) :: hbbl, cd_eff
      on = .false.
      if (.not. cfg%ocean%vdiff%bbl_glue) return
      hbbl = cfg%ocean%bdrag%hbbl
      if (hbbl <= 0.0_wp) hbbl = cfg%ocean%vdiff%hbbl_visc
      if (trim(adjustl(cfg%ocean%bdrag%form)) == "linear") then
         cd_eff = 0.0_wp
         if (cfg%ocean%bdrag%bg_vel > 0.0_wp) then
            cd_eff = cfg%ocean%bdrag%r*hbbl/cfg%ocean%bdrag%bg_vel
         end if
      else
         cd_eff = cfg%ocean%bdrag%cd
      end if
      on = cd_eff > 0.0_wp .and. hbbl > 0.0_wp
   end function bbl_glue_is_effective

   pure module function substep_drag_ignores_bdrag_form(cfg) result(ignores)
      !! Is `[ocean.bt] substep_drag` blind to the configured bottom drag? `compute_bt_rem` builds
      !! the barotropic substep damping from the LINEAR coefficient `[ocean.bdrag] r` alone. Under
      !! any `form` other than `"linear"` the slow bottom drag is not that operator, so the knob
      !! either does nothing (`r = 0`, the default) or damps the barotropic mode with a linear drag
      !! the slow step never applies. The configure WARNING naming both knobs reads this predicate.
      !! A warning, not a refusal: a deliberate BT-only linear sponge is a legitimate request.
      type(config_t), intent(in) :: cfg
      logical :: ignores
      ignores = cfg%ocean%bt%substep_drag .and. &
                trim(adjustl(cfg%ocean%bdrag%form)) /= "linear"
   end function substep_drag_ignores_bdrag_form

   pure module function ocean_bt_forcing_visc_rem_on(cfg) result(on)
      !! PR-3 (D1): is the MOM6 `wt_u` BT-forcing weight on, either
      !! directly (`forcing_visc_rem`) or via `visc_rem_chain`?
      type(config_t), intent(in) :: cfg
      logical :: on
      on = cfg%ocean%bt%visc_rem_chain .or. cfg%ocean%bt%forcing_visc_rem
   end function ocean_bt_forcing_visc_rem_on

   pure module function ocean_bt_renorm_visc_rem_on(cfg) result(on)
      !! PR-3 (D1): is the MOM6 continuity `u_cor = u + du*visc_rem`
      !! transport-matching renormaliser on, either directly
      !! (`renorm_visc_rem`) or via `visc_rem_chain`?
      type(config_t), intent(in) :: cfg
      logical :: on
      on = cfg%ocean%bt%visc_rem_chain .or. cfg%ocean%bt%renorm_visc_rem
   end function ocean_bt_renorm_visc_rem_on

   pure module function ocean_bt_rem_from_visc_rem_on(cfg) result(on)
      !! PR-3 (D1): is `bt_rem` built from `av_rem` (MOM6's barotropic
      !! viscous-remnant depth mean) on, either directly
      !! (`bt_rem_from_visc_rem`) or via `visc_rem_chain`?
      type(config_t), intent(in) :: cfg
      logical :: on
      on = cfg%ocean%bt%visc_rem_chain .or. cfg%ocean%bt%bt_rem_from_visc_rem
   end function ocean_bt_rem_from_visc_rem_on

   pure module function ocean_bt_visc_rem_producer_on(cfg) result(on)
      !! Is the `visc_rem` PRODUCER needed, independent of the retired weighted BT-correction fold?
      !! `.true.` whenever ANY real consumer is on (`forcing_visc_rem`, `renorm_visc_rem`,
      !! `bt_rem_from_visc_rem`, each `.or.`-ed with `visc_rem_chain`), or the legacy
      !! `correction_visc_rem` field itself, so a test that builds `cfg` directly still gets a live
      !! producer. `configure_ocean_bt` wires it into `bt_work%bt_visc_rem_producer`, read by
      !! `vmix_apply_in_stage`'s `do_remnant`, NOT `bt_work%bt_correction_visc_rem`, which drives
      !! only the weighted-fold dispatch in `apply_bt_correction`.
      type(config_t), intent(in) :: cfg
      logical :: on
      on = cfg%ocean%bt%correction_visc_rem .or. ocean_bt_forcing_visc_rem_on(cfg) &
           .or. ocean_bt_renorm_visc_rem_on(cfg) .or. ocean_bt_rem_from_visc_rem_on(cfg)
   end function ocean_bt_visc_rem_producer_on

   pure module function cavity_draft_is_uniform(cfg) result(uniform)
      !! Is the configured ice-shelf draft UNIFORM over the whole array? One predicate, so the two
      !! rules that turn on it cannot drift apart: the `[ocean.pgf] p_top_in_bc` refusal and the
      !! `z_fixed` x cavity staircase WARNING (only a uniform draft is validated on a
      !! quasi-geopotential coordinate).
      !!
      !! `draft_config = "none"` is uniform (identically zero). `"flat"` is uniform only when NO box
      !! bound clips it: a clipped draft has a calving front, which is a step. `"linear"` and
      !! `"file"` are never assumed uniform; this input-level predicate cannot see the filled array
      !! (the configure-time twin in `configure_ocean_cavity` tests `maxval /= minval` on the
      !! field).
      type(config_t), intent(in) :: cfg
      logical :: uniform
      character(len=:), allocatable :: dcfg
      dcfg = trim(adjustl(cfg%ocean%cavity_dyn%draft_config))
      uniform = (dcfg == "none")
      if (dcfg == "flat") then
         uniform = abs(cfg%ocean%cavity_dyn%draft_x0) >= 1.0e29_wp .and. &
                   abs(cfg%ocean%cavity_dyn%draft_x1) >= 1.0e29_wp .and. &
                   abs(cfg%ocean%cavity_dyn%draft_y0) >= 1.0e29_wp .and. &
                   abs(cfg%ocean%cavity_dyn%draft_y1) >= 1.0e29_wp
      end if
   end function cavity_draft_is_uniform

   pure module function zfixed_cavity_nu_h_below_envelope(cfg) result(below)
      !! Is the constant harmonic viscosity below the `z_fixed` x cavity lower envelope
      !! `ZFIXED_CAVITY_NU_H_MIN`? The predicate behind `validate_config`'s WARNING (never a
      !! refusal: the vcoord stability matrix runs this combination inviscid on purpose).
      !!
      !! The envelope is measured, not derived (ISOMIP+ Ocean0 idealised, `z_fixed` +
      !! `zfixed_closed_faces`, melt off; `cavity_rest_growth_diagnosis.md` §Q.3). `nu_h = 0` grows
      !! exponentially; the inviscid mode is arrested somewhere in `0 < nu_h < 2`. The bracket below
      !! 2 was not refined, so 2 is the bound of record.
      !!
      !! `.false.` whenever the cavity is off or the coordinate is not `z_fixed`.
      use rdb_constants, only: VCOORD_EULERIAN_Z, VCOORD_Z_FIXED
      use rdb_vcoord, only: parse_vcoord_type
      type(config_t), intent(in) :: cfg
      logical :: below
      below = .false.
      if (.not. cfg%ocean%cavity_dyn%enable) return
      if (parse_vcoord_type(cfg%vcoord_type, default_code=VCOORD_EULERIAN_Z) &
          /= VCOORD_Z_FIXED) return
      below = cfg%ocean%hvisc%nu_h < ZFIXED_CAVITY_NU_H_MIN
   end function zfixed_cavity_nu_h_below_envelope

   module subroutine warn_unknown_bc(bc_str, param_name)
      !! Warn if a BC string does not match any known type
      character(len=*), intent(in) :: bc_str
      character(len=*), intent(in) :: param_name

      select case (trim(bc_str))
      case ("wall", "open", "tidal", "nested", "inflow", &
            "discharge", "clamped", "sponge", "chapman")
         continue
      case default
         call logger%warning("Unknown boundary type '"//trim(bc_str)// &
                             "' for "//param_name//", defaulting to wall")
      end select

   end subroutine warn_unknown_bc

   pure logical module function forcing_components_need_thermo(enable_components, &
                                                               enable_thermodynamics) result(bad)
      !! `[ocean.forcing] enable_components=true` with
      !! `[ocean.thermo] enable_thermodynamics=false` is a
      !! configuration that validates but does nothing (the component
      !! set only feeds the assembler->apply_tracers thermo path) —
      !! named predicate per the `lateral_closure_is_implemented` idiom
      !! so `validate_config` reads as one line.
      logical, intent(in) :: enable_components, enable_thermodynamics
      bad = enable_components .and. .not. enable_thermodynamics
   end function forcing_components_need_thermo

   pure logical module function diag_density_levels_ok(vgrid, diags, n_rho_levels, rho_levels) result(ok)
      !! .true. iff a density-coordinate diagnostic selection (global
      !! `vgrid='density'`, or a per-diagnostic `:density`/`:rho` attribute
      !! anywhere in `diags`) has a usable `rho_levels` axis: at least one
      !! entry, strictly increasing (`invert_density_targets_l` assumes a
      !! monotone light->dense target list), and within the declared
      !! `MAX_OCEAN_DIAG_Z_LEVELS` array bound.  Unlike sigma/z*, density
      !! bins have no auto-fill, so an unset axis must abort rather than
      !! silently size to zero.  When density is not requested at all this
      !! is unconditionally `.true.` (no constraint).
      character(len=*), intent(in) :: vgrid
      character(len=*), intent(in) :: diags
      integer, intent(in) :: n_rho_levels
      real(wp), intent(in) :: rho_levels(:)
      logical :: density_requested
      integer :: k

      density_requested = (trim(vgrid) == "density") .or. &
                          (index(diags, ":density") > 0) .or. &
                          (index(diags, ":rho") > 0)
      if (.not. density_requested) then
         ok = .true.
         return
      end if

      ok = .true.
      if (n_rho_levels <= 0) then
         ok = .false.
         return
      end if
      if (n_rho_levels > size(rho_levels)) then
         ok = .false.
         return
      end if
      do k = 2, n_rho_levels
         if (rho_levels(k) <= rho_levels(k - 1)) then
            ok = .false.
            return
         end if
      end do
   end function diag_density_levels_ok

   pure logical module function diag_requests_z(diags) result(requested)
      !! `.true.` iff an entry of `diags` carries the fixed-depth attribute `:z` (not `:zstar`, `:z*`).
      character(len=*), intent(in) :: diags
      character(len=:), allocatable :: s
      character(len=1) :: next
      integer :: i

      requested = .false.
      s = to_lower(diags)//" "
      do i = 1, len(s) - 2
         if (s(i:i + 1) /= ":z") cycle
         next = s(i + 2:i + 2)
         if (next == " " .or. next == "," .or. next == ":") requested = .true.
      end do
   end function diag_requests_z

   pure logical module function diag_monthly_ok(cfg) result(ok)
      !! `.false.` iff diagnostics are on, some output is monthly (`default_cadence = "monthly"` or a
      !! `:monthly` attribute anywhere in `diags`) and `[time] start_date` is blank or malformed.
      use rdb_calendar, only: date_t, parse_date
      type(config_t), intent(in) :: cfg
      type(date_t) :: date

      ok = .true.
      if (.not. cfg%ocean%diag%enabled) return
      if (trim(cfg%ocean%diag%default_cadence) == "monthly" .or. &
          index(to_lower(cfg%ocean%diag%diags), ":monthly") > 0) then
         call parse_date(cfg%start_date, date, ok)
      end if
   end function diag_monthly_ok

   pure logical module function sponge_source_is_implemented(tag) result(ok)
      !! .true. iff `[ocean.sponge] damp_source` names a source that is actually filled. `"file"` is
      !! recognised (it needs the file reader) but has no kernel yet, so it must abort, not silently
      !! build an all-zero map (the `lateral_closure_is_implemented` idiom).
      !!
      !! Kept under its original name because it is the DAMP axis. The TARGET axis has its own
      !! predicate below, because a shared list would accept `damp_source="linear_z"`, which has no
      !! meaning on this axis.
      character(len=*), intent(in) :: tag
      select case (trim(tag))
      case ("band")
         ok = .true.
      case default
         ok = .false.
      end select
   end function sponge_source_is_implemented

   pure logical module function sponge_target_is_implemented(tag) result(ok)
      !! .true. iff `[ocean.sponge] target_source` names a reference
      !! state that is actually filled: `"ic"` (snapshot of the seeded
      !! initial condition) or `"linear_z"` (analytic affine geopotential
      !! profile, re-evaluated on the live layer geometry). `"file"` is
      !! recognised but has no reader yet (PR-23b).
      character(len=*), intent(in) :: tag
      select case (trim(tag))
      case ("ic", "linear_z")
         ok = .true.
      case default
         ok = .false.
      end select
   end function sponge_target_is_implemented

   pure logical module function sponge_ramp_is_valid(tag) result(ok)
      !! .true. iff `[ocean.sponge] ramp` names a band shape the
      !! `damp_source="band"` filler implements.
      character(len=*), intent(in) :: tag
      select case (trim(tag))
      case ("cosine", "linear")
         ok = .true.
      case default
         ok = .false.
      end select
   end function sponge_ramp_is_valid

end submodule rdb_config_validate
