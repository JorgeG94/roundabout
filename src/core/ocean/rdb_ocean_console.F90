!! Console reporting object for the ocean time loop.
module rdb_ocean_console
   !! Owns the console cadence and everything printed at it: the conservation block, the ice
   !! ledger line, the status line, the CFL-truncation line and the positive-definite limiter
   !! line. The driver asks `due` after each step and calls `report`; `report` is collective.
   !! It also prints the run's bookends on the console rank: `print_header` after setup,
   !! `print_summary` after the time loop and `print_totals` after the device unmap.
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use pic_types, only: int64, dp
   use rdb_banner, only: print_banner
   use rdb_column_pool, only: column_pool_reserved_bytes
   use rdb_config, only: config_t
   use rdb_console_stats, only: console_stats_t
   use rdb_constants, only: wp
   use rdb_eos, only: TS_CONS_ABS
   use rdb_field_pool, only: field_pool_reserved_bytes
   use rdb_halo, only: halo_allreduce_sum
   use rdb_ice_cice_hooks, only: ice_cice_ledger_report
   use rdb_mem_report, only: mem_log_device_growth, mem_log_computed_budget, &
                             mem_log_computed_line
   use rdb_ocean_budgets, only: RK2_STAGE_WEIGHT, ocean_budget_stage_weight
   use rdb_ocean_console_stats, only: ocean_console_stats_report
   use rdb_ocean_dyn, only: SPLIT_SCHEME_PRED_CORR
   use rdb_ocean_engine, only: ocean_engine_t
   use rdb_ocean_vmix, only: vmix_resolve_kd_min
   use rdb_sim_clock, only: sim_clock_t
   implicit none
   private

   public :: ocean_console_t, format_startup_detail, format_startup_real

   type :: ocean_console_t
      !! Console state: the reference snapshot, the cadence and the running counters.
      type(console_stats_t) :: stats
         !! Reference state the drift columns are measured against.
      logical :: reproducing_sums = .false.
         !! Order-invariant reductions (`[ocean.diag] reproducing_sums`).
      real(wp) :: stage_weight = RK2_STAGE_WEIGHT
         !! Per-outer-step salt/heat budget weight of the split scheme.
      real(wp) :: cfl_vtol = 0.0_wp
         !! Vanished-layer tolerance for the max-CFL reduction.
      real(wp) :: status_interval = 0.0_wp
         !! Simulated seconds between reports; `<= 0` selects every 100 steps.
      real(wp) :: next_status_time = 0.0_wp
         !! Simulation time of the next report in the interval mode.
      logical :: is_root = .false.
         !! This rank prints.
      integer :: compute_rank = -1
         !! This rank's index in the compute communicator; -1 until `init`.
      logical :: baseline_done = .false.
         !! The first `report` only captures the reference snapshot.
      integer :: ntrunc_last_report = 0
         !! CFL truncations already reported.
      integer(int64) :: n_limited_last_report = 0_int64
         !! Positive-definite limiter events already reported.
   contains
      procedure :: init => ocean_console_init
      procedure :: due => ocean_console_due
      procedure :: report => ocean_console_report
      procedure :: print_header => ocean_console_print_header
      procedure :: print_summary => ocean_console_print_summary
      procedure :: print_totals => ocean_console_print_totals
   end type ocean_console_t

contains

   subroutine ocean_console_init(this, cfg, engine, compute_rank)
      !! Latch the cadence and the settings that are fixed once the engine is set up. Call after
      !! `engine_enter_data`.
      class(ocean_console_t), intent(inout) :: this
      type(config_t), intent(in) :: cfg
      type(ocean_engine_t), intent(in) :: engine
      integer, intent(in) :: compute_rank
         !! This rank's index in the compute communicator (0 prints).

      this%compute_rank = compute_rank
      this%is_root = (compute_rank == 0)
      this%reproducing_sums = cfg%ocean%diag%reproducing_sums
      this%stage_weight = ocean_budget_stage_weight( &
                          engine%state%dyn%split_scheme == SPLIT_SCHEME_PRED_CORR)
      this%cfl_vtol = engine%cfl_vtol
      this%status_interval = cfg%status_interval
      this%next_status_time = 0.0_wp
      this%baseline_done = .false.
      this%ntrunc_last_report = 0
      this%n_limited_last_report = 0_int64
      this%stats%report_thermodynamics = cfg%ocean%thermo%enable_thermodynamics
   end subroutine ocean_console_init

   pure logical function ocean_console_due(this, clock) result(due)
      !! Whether a report is due after the step the clock describes: simulation time reached
      !! `next_status_time` in the interval mode, every 100th step otherwise.
      class(ocean_console_t), intent(in) :: this
      type(sim_clock_t), intent(in) :: clock

      if (this%status_interval > 0.0_wp) then
         due = clock%t >= this%next_status_time
      else
         due = mod(clock%step, 100) == 0
      end if
   end function ocean_console_due

   subroutine ocean_console_report(this, engine, clock)
      !! Print the console block for the state the clock describes. COLLECTIVE: every compute
      !! rank calls it. The first call only captures the reference snapshot and arms the
      !! cadence; later calls also print the ledger, status, truncation and limiter lines.
      class(ocean_console_t), intent(inout) :: this
      type(ocean_engine_t), intent(in) :: engine
      type(sim_clock_t), intent(in) :: clock

      logical :: first
      real(wp) :: nt_l, nt_g, nl_l, nl_g

      first = .not. this%baseline_done

      call ocean_console_stats_report(this%stats, engine%grid, engine%state%metrics, &
                                      engine%state%multilayer, &
                                      clock%t, clock%dt, clock%step, &
                                      cfl_vanish_tol=this%cfl_vtol, &
                                      heat_budget_frazil=engine%state%ice%heat_budget_frazil, &
                                      ice_aice=engine%state%ice%aice, &
                                      ice_vice=engine%state%ice%vice, &
                                      compute_rank=this%compute_rank, &
                                      budget_stage_weight=this%stage_weight, &
                                      reproducing_sums=this%reproducing_sums)

      if (first) then
         this%baseline_done = .true.
         if (this%status_interval > 0.0_wp) then
            this%next_status_time = clock%t + this%status_interval
         end if
         return
      end if

      call ice_cice_ledger_report(engine%state, this%compute_rank)

      ! Sum CFL truncations across ranks.
      nt_l = real(engine%state%dyn%ntrunc_total, wp)
      call halo_allreduce_sum(nt_l, nt_g)
      if (this%is_root) then
         call print_status_line(clock%step, clock%t, clock%dt, &
                                real(clock%wall%get_elapsed_time(), wp), clock%t_end)
         if (nint(nt_g) > this%ntrunc_last_report) then
            call logger%info("CFL truncations:  "// &
                             to_string(nint(nt_g) - this%ntrunc_last_report)// &
                             " this report ("//to_string(nint(nt_g))// &
                             " total)")
            this%ntrunc_last_report = nint(nt_g)
         end if
         ! Warn once if device memory grew beyond its baseline (interval mode only).
         if (this%status_interval > 0.0_wp) then
            call mem_log_device_growth("ocean status", quiet=.true.)
         end if
      end if

      ! Sum positive-definite limiter events across ranks.
      nl_l = real(engine%state%continuity%n_limited_total, wp)
      call halo_allreduce_sum(nl_l, nl_g)
      if (this%is_root) then
         if (nint(nl_g, int64) > this%n_limited_last_report) then
            call logger%info("positive-definite limiter:  "// &
                             to_string(nint(nl_g, int64) - this%n_limited_last_report)// &
                             " faces limited this report ("//to_string(nint(nl_g, int64))// &
                             " total)")
            this%n_limited_last_report = nint(nl_g, int64)
         end if
      end if

      if (this%status_interval > 0.0_wp) then
         this%next_status_time = this%next_status_time + this%status_interval
      end if
   end subroutine ocean_console_report

   subroutine ocean_console_print_header(this, cfg, engine, setup_seconds, enter_data_seconds)
      !! Print the startup report once setup and the device mapping are done: the banner,
      !! the run configuration, the counted state memory, the setup timings and the
      !! status-table heading. Host-only, not collective; prints on the console rank only.
      class(ocean_console_t), intent(in) :: this
      type(config_t), intent(in) :: cfg
      type(ocean_engine_t), intent(in) :: engine
      real(dp), intent(in) :: setup_seconds
         !! Wall time of the whole setup, device mapping included (s).
      real(dp), intent(in) :: enter_data_seconds
         !! Wall time of the device mapping alone (s).

      integer(int64) :: b_total, b_baro, b_layers

      if (.not. this%is_root) return

      call print_banner("ocean")
      call print_configuration_details(cfg, engine)
      call logger%info("")
      call logger%info("Run")
      call logger%info("  Grid:     "//to_string(cfg%nx)//" x "//to_string(cfg%ny)// &
                       " x "//to_string(cfg%nz_layers))
      call logger%info("  Vertical: "//trim(cfg%vcoord_type))
      call logger%info("  Duration: "//trim(format_startup_real(cfg%t_end))//" s | dt="// &
                       trim(format_startup_real(cfg%dt_fixed))//" s")
      if (cfg%ocean%diag%enabled) then
         if (trim(cfg%ocean%diag%default_cadence) == "monthly") then
            call logger%info("  Diag:     "//trim(cfg%ocean%diag%filename)//" every calendar month")
         else
            call logger%info("  Diag:     "//trim(cfg%ocean%diag%filename)// &
                             " every "//trim(format_startup_real(cfg%ocean%diag%dt_out))//" s")
         end if
      end if

      call logger%info("")
      call logger%info("Physics")
      if (cfg%ocean%thermo%enable_thermodynamics) then
         call logger%info("  EOS:      "//trim(cfg%ocean%eos%eos)//" | thermodynamics=on")
      else
         call logger%info("  EOS:      "//trim(cfg%ocean%eos%eos)//" | thermodynamics=off")
      end if
      call logger%info("  Coriolis: "//trim(cfg%ocean%coriolis%form))
      call logger%info("  PGF:      "//trim(cfg%ocean%pgf%form))
      if (cfg%ocean%bdrag%cd > 0.0_wp .or. cfg%ocean%bdrag%r > 0.0_wp) then
         call logger%info("  Bottom drag: "//trim(cfg%ocean%bdrag%form))
      else
         call logger%info("  Bottom drag: off")
      end if
      if (cfg%ocean%epbl%enable) then
         if (cfg%ocean%vmix%use_closure .and. trim(cfg%ocean%vmix%interior_closure) == "pp81") then
            call logger%info("  Vertical mixing: PP81 + EPBL")
         else
            call logger%info("  Vertical mixing: EPBL")
         end if
      else if (cfg%ocean%vmix%use_closure .and. trim(cfg%ocean%vmix%interior_closure) == "none") then
         if (engine%state%vmix%use_kpp) then
            call logger%info("  Vertical mixing: KPP (no PP81 interior)")
         else
            call logger%info("  Vertical mixing: no PP81 interior")
         end if
      else if (cfg%ocean%vmix%use_closure .and. cfg%ocean%vmix%use_kpp) then
         call logger%info("  Vertical mixing: PP81 + KPP")
      else if (cfg%ocean%vmix%use_closure) then
         call logger%info("  Vertical mixing: PP81")
      else
         call logger%info("  Vertical mixing: scalar K_v")
      end if
      call logger%info("  Lateral closure: "//trim(cfg%ocean%hvisc%lateral_closure))
      if (cfg%ocean%hvisc%smag_ah) call logger%info("  Biharmonic closure: Smagorinsky")
      if (cfg%ocean%vmix%harmonic_visc) call logger%info("  Vertical viscosity: harmonic face thickness")
      call logger%info("  Boundaries: west="//trim(cfg%ocean%bc%west)// &
                       " east="//trim(cfg%ocean%bc%east)// &
                       " south="//trim(cfg%ocean%bc%south)// &
                       " north="//trim(cfg%ocean%bc%north))

      call logger%info("")
      call logger%info("Barotropic")
      if (engine%n_inner >= 1) then
         call logger%info("  n_inner: "//to_string(engine%n_inner)// &
                          " | dt_bt="//trim(format_startup_real(cfg%dt_fixed/real(engine%n_inner, wp)))//" s")
      else
         call logger%info("  n_inner: unsplit")
      end if
      if (engine%state%dyn%split_scheme == SPLIT_SCHEME_PRED_CORR) then
         call logger%info("  Split: pred_corr")
      else
         call logger%info("  Split: ssp_rk2 (experimental; can grow internal gravity waves)")
      end if
      call logger%info("  BEBT: bebt="//trim(format_startup_real(cfg%ocean%bt%bebt)))
      call logger%info("  Halo: "//to_string(cfg%ocean%bt%bt_halo))

      b_total = engine%state%bytes()
      b_baro = engine%state%barotropic%bytes()
      b_layers = 0_int64
      if (engine%state%use_multilayer) b_layers = engine%state%multilayer%bytes()
      call logger%info("")
      call logger%info("Memory")
      call mem_log_computed_budget("ocean state", b_total)
      call mem_log_computed_line("barotropic (C-grid)", b_baro)
      call mem_log_computed_line("layers + tracers", b_layers)
      call mem_log_computed_line("metrics + dyn-core + closures", &
                                 max(b_total - b_baro - b_layers, 0_int64))
      call mem_log_computed_line("column pool (maps at 1st step)", &
                                 column_pool_reserved_bytes())
      call mem_log_computed_line("field pool (maps at 1st use)", &
                                 field_pool_reserved_bytes())
      ! Per-slot breakdown (>= 1 % of the counted state), largest first: where the footprint lives.
      block
         integer, parameter :: N_SLOTS = 37
            !! Number of state slots in the per-slot memory breakdown below.
         character(len=24) :: nm(N_SLOTS)
         integer(int64) :: by(N_SLOTS)
         integer :: order(N_SLOTS)
         integer :: k, m
         nm(1) = "metrics"
         by(1) = engine%state%metrics%bytes()
         nm(2) = "dyn"
         by(2) = engine%state%dyn%bytes()
         nm(3) = "continuity"
         by(3) = engine%state%continuity%bytes()
         nm(4) = "coriolis_adv"
         by(4) = engine%state%coriolis_adv%bytes()
         nm(5) = "pressure_force"
         by(5) = engine%state%pressure_force%bytes()
         nm(6) = "vmix"
         by(6) = engine%state%vmix%bytes()
         nm(7) = "wavespeed"
         by(7) = engine%state%wavespeed%bytes()
         nm(8) = "lateral_mix"
         by(8) = engine%state%lateral_mix%bytes()
         nm(9) = "hvisc"
         by(9) = engine%state%hvisc%bytes()
         nm(10) = "bdrag"
         by(10) = engine%state%bdrag%bytes()
         nm(11) = "tdrag"
         by(11) = engine%state%tdrag%bytes()
         nm(12) = "surface_stress"
         by(12) = engine%state%surface_stress%bytes()
         nm(13) = "surface_flux"
         by(13) = engine%state%surface_flux%bytes()
         nm(14) = "cavity_flux"
         by(14) = engine%state%cavity_flux%bytes()
         nm(15) = "vert_advect"
         by(15) = engine%state%vert_advect%bytes()
         nm(16) = "hdiff_tracer"
         by(16) = engine%state%hdiff_tracer%bytes()
         nm(17) = "vdiff"
         by(17) = engine%state%vdiff%bytes()
         nm(18) = "vcoord"
         by(18) = engine%state%vcoord%bytes()
         nm(19) = "diag"
         by(19) = engine%state%diag%bytes()
         nm(20) = "epbl"
         by(20) = engine%state%epbl%bytes()
         nm(21) = "kshear"
         by(21) = engine%state%kshear%bytes()
         nm(22) = "vmix_tidal"
         by(22) = engine%state%vmix_tidal%bytes()
         nm(23) = "slopes"
         by(23) = engine%state%slopes%bytes()
         nm(24) = "mle"
         by(24) = engine%state%mle%bytes()
         nm(25) = "gm"
         by(25) = engine%state%gm%bytes()
         nm(26) = "redi"
         by(26) = engine%state%redi%bytes()
         nm(27) = "varmix"
         by(27) = engine%state%varmix%bytes()
         nm(28) = "meke"
         by(28) = engine%state%meke%bytes()
         nm(29) = "ice"
         by(29) = engine%state%ice%bytes()
         nm(30) = "icec"
         by(30) = engine%state%icec%bytes()
         nm(31) = "ice_cgrid"
         by(31) = engine%state%ice_cgrid%bytes()
         nm(32) = "tides"
         by(32) = engine%state%tides%bytes()
         nm(33) = "p_surf"
         by(33) = engine%state%p_surf%bytes()
         nm(34) = "obc"
         by(34) = engine%state%obc%bytes()
         nm(35) = "bc"
         by(35) = engine%state%bc%bytes()
         nm(36) = "sponge"
         by(36) = engine%state%sponge%bytes()
         nm(37) = "shadj"
         by(37) = engine%state%shadj%bytes()
         do k = 1, size(by)
            order(k) = k
         end do
         do k = 1, size(by) - 1
            do m = k + 1, size(by)
               if (by(order(m)) > by(order(k))) order([k, m]) = order([m, k])
            end do
         end do
         do k = 1, size(by)
            if (by(order(k))*100_int64 < b_total) exit
            call mem_log_computed_line("  slot "//trim(nm(order(k))), by(order(k)))
         end do
      end block

      call logger%info("  Setup time: "//trim(format_startup_real(real(setup_seconds, wp)))//" s")
      call logger%info("    enter_data: "//trim(format_startup_real(real(enter_data_seconds, wp)))//" s")
      call logger%info("")
      call print_status_heading()
   end subroutine ocean_console_print_header

   subroutine print_configuration_details(cfg, engine)
      type(config_t), intent(in) :: cfg
      type(ocean_engine_t), intent(in) :: engine

      character(len=32) :: kv_max_text, kd_max_text, factor_text
      character(len=64) :: option_text
      integer :: n

      call logger%info("")
      call logger%info("Configuration details")
      if (allocated(engine%staged_metrics_x)) then
         call print_startup_detail("Grid config", "injected (in-memory supergrid arrays)")
      else
         select case (trim(cfg%ocean%grid%grid_config))
         case ("spherical")
            call print_startup_detail("Grid config", "spherical lon-lat sector")
         case ("supergrid")
            call print_startup_detail("Grid config", "supergrid (mosaic) from "// &
                                      trim(cfg%ocean%grid%supergrid_file))
         case ("tripolar")
            call print_startup_detail("Grid config", "tripolar (Murray 1996), phi_join="// &
                                      trim(format_startup_real(cfg%ocean%grid%phi_join))// &
                                      " lon_pole="//trim(format_startup_real(cfg%ocean%grid%lon_pole)))
         case default
            call print_startup_detail("Grid config", "cartesian")
         end select
      end if
      if (engine%state%vcoord%z_fixed_use_profile) then
         if (allocated(engine%state%vcoord%z_fixed_dz)) then
            n = size(engine%state%vcoord%z_fixed_dz)
            call print_startup_detail("Vertical profile", trim(cfg%vcoord_type)//" "// &
                                      trim(cfg%z_fixed_profile)//"; nominal dz "// &
                                      trim(format_startup_real(engine%state%vcoord%z_fixed_dz(n)))// &
                                      " m at surface, "// &
                                      trim(format_startup_real(engine%state%vcoord%z_fixed_dz(1)))// &
                                      " m at bed; total "// &
                                      trim(format_startup_real(engine%state%vcoord%z_fixed_h_ref))// &
                                      " m over "//to_string(n)//" layers")
         end if
      end if
      if (cfg%ocean%geothermal%enable .and. cfg%ocean%geothermal%q_geo /= 0.0_wp) then
         call print_startup_detail("Geothermal flux", &
                                   "Q_geo = "//trim(format_startup_real(cfg%ocean%geothermal%q_geo))//" W/m2")
      end if
      if (cfg%ocean%coriolis%bound_coriolis) then
         call print_startup_detail("Coriolis bound", "ON - "//trim(cfg%ocean%coriolis%form)// &
                                   " acceleration clamped to the (f+zeta)*v velocity-form range (MOM6)")
      end if
      if (engine%state%eos%ts_convention == TS_CONS_ABS) then
         call print_startup_detail("T/S convention", &
                                   "cons_abs (T = Conservative Temperature, S = Absolute Salinity)")
      end if
      if (cfg%ocean%vmix%bkgnd_profile) then
         call print_startup_detail("Background mixing", "Bryan-Lewis (Kd_sfc="// &
                                   trim(format_startup_real(cfg%ocean%vmix%bkgnd_kd_sfc))// &
                                   "; Kd_deep="//trim(format_startup_real(cfg%ocean%vmix%bkgnd_kd_deep))// &
                                   "; z0="//trim(format_startup_real(cfg%ocean%vmix%bkgnd_z0))//" m)")
      end if
      if (cfg%ocean%vmix%bkgnd_henyey) then
         call print_startup_detail("Background mixing", "Henyey IGW latitude factor (N0_2Omega="// &
                                   trim(format_startup_real(cfg%ocean%vmix%bkgnd_henyey_n0_2omega))// &
                                   "; max_lat="//trim(format_startup_real(cfg%ocean%vmix%bkgnd_henyey_max_lat))// &
                                   " degN; Kd_min="// &
                                   trim(format_startup_real(vmix_resolve_kd_min( &
                                                            cfg%ocean%vmix%bkgnd_kd_min, cfg%ocean%vmix%pp81_kappa_bg)))// &
                                   " m^2/s)")
      end if
      if (cfg%ocean%vmix%kd_max < huge(1.0_wp) .or. cfg%ocean%vmix%kv_max < huge(1.0_wp)) then
         kv_max_text = "unbounded"
         kd_max_text = "unbounded"
         if (cfg%ocean%vmix%kv_max < huge(1.0_wp)) then
            kv_max_text = format_startup_real(cfg%ocean%vmix%kv_max)
         end if
         if (cfg%ocean%vmix%kd_max < huge(1.0_wp)) then
            kd_max_text = format_startup_real(cfg%ocean%vmix%kd_max)
         end if
         call print_startup_detail("Vmix limits", "kv_max="// &
                                   trim(kv_max_text)//"; kd_max="//trim(kd_max_text)//" m^2/s")
      end if
      if (cfg%ocean%vmix%kd_smooth_iterations > 0) then
         call print_startup_detail("Vmix smoothing", &
                                   to_string(cfg%ocean%vmix%kd_smooth_iterations)// &
                                   " 1-2-1 pass(es) on kv/kt (wet-mask aware)")
      end if
      if (cfg%ocean%vmix%vmix_guard) then
         call print_startup_detail("Vmix guard", "negative/NaN guard ON")
      end if
      if (trim(cfg%ocean%vmix%tracer_advection_scheme) == "ppm_h3") then
         call print_startup_detail("Tracer advection", "ppm_h3 (Huynh 3rd-order edges + CW84 limiter)")
      end if
      if (cfg%ocean%tracers%enable_ideal_age) then
         call print_startup_detail("Ideal age", "surface reset after rk2_average + remap")
         if (cfg%ocean%tracers%ideal_age_sfc_growth_rate /= 0.0_wp) then
            call print_startup_detail("Ideal age vintage", "young_val="// &
                                      trim(format_startup_real(cfg%ocean%tracers%ideal_age_young_val))// &
                                      "; growth_rate="// &
                                      trim(format_startup_real(cfg%ocean%tracers%ideal_age_sfc_growth_rate))// &
                                      " 1/s")
         end if
      end if
      if (cfg%ocean%epbl%enable .and. cfg%ocean%epbl%use_lt) then
         call print_startup_detail("EPBL Langmuir", "LF17 wind-only; scheme="// &
                                   trim(cfg%ocean%epbl%lt_scheme)//"; coef="// &
                                   trim(format_startup_real(cfg%ocean%epbl%lt_enhance_coef))//"; exp="// &
                                   trim(format_startup_real(cfg%ocean%epbl%lt_enhance_exp)))
      end if
      if (cfg%ocean%epbl%enable) then
         call print_startup_detail("EPBL", "mstar="//trim(cfg%ocean%epbl%mstar_scheme)// &
                                   "; nstar="//trim(format_startup_real(cfg%ocean%epbl%nstar))// &
                                   "; tke_decay="//trim(format_startup_real(cfg%ocean%epbl%tke_decay))// &
                                   "; rivermix_depth="// &
                                   trim(format_startup_real(cfg%ocean%epbl%rivermix_depth))// &
                                   "; vstar="//trim(cfg%ocean%epbl%vel_scale_scheme)// &
                                   "; combine="//trim(cfg%ocean%epbl%combine))
      end if
      if (cfg%ocean%kshear%enable) then
         if (cfg%ocean%kshear%at_vertex) then
            call print_startup_detail("Kappa-shear", "interior closure enabled (ri_crit="// &
                                      trim(format_startup_real(cfg%ocean%kshear%ri_crit))// &
                                      "; prandtl_turb="// &
                                      trim(format_startup_real(cfg%ocean%kshear%prandtl_turb))// &
                                      "; at_vertex)")
         else
            call print_startup_detail("Kappa-shear", "interior closure enabled (ri_crit="// &
                                      trim(format_startup_real(cfg%ocean%kshear%ri_crit))// &
                                      "; prandtl_turb="// &
                                      trim(format_startup_real(cfg%ocean%kshear%prandtl_turb))//")")
         end if
      end if
      if (cfg%ocean%shadj%enable) then
         write (factor_text, "(i0)") cfg%ocean%shadj%coarsest_factor
         option_text = ""
         if (cfg%ocean%shadj%bulk_length) option_text = "; bulk_length"
         if (cfg%ocean%shadj%cap_start_shear) option_text = trim(option_text)//"; cap_start_shear"
         if (cfg%ocean%shadj%spread) then
            option_text = trim(option_text)//"; spread, c_q="//trim(format_startup_real(cfg%ocean%shadj%c_q))
            if (cfg%ocean%shadj%spread_energy) option_text = trim(option_text)//"; spread_energy"
         end if
         call print_startup_detail("Shear adjustment", "interior closure enabled (ri_m="// &
                                   trim(format_startup_real(cfg%ocean%shadj%ri_m))// &
                                   "; c_r="//trim(format_startup_real(cfg%ocean%shadj%c_r))// &
                                   "; coarsest_factor="//trim(factor_text)//trim(option_text)//")")
      end if
      if (cfg%ocean%bbl_mixing%enable) then
         call print_startup_detail("BBL mixing", "law-of-the-wall diffusivity enabled (effic="// &
                                   trim(format_startup_real(cfg%ocean%bbl_mixing%effic))// &
                                   "; max_decay="// &
                                   trim(format_startup_real(cfg%ocean%bbl_mixing%max_decay))// &
                                   "; kd_max="//trim(format_startup_real(cfg%ocean%bbl_mixing%kd_max))//")")
      end if
      if (cfg%ocean%foxkemper%enable) then
         if (cfg%ocean%foxkemper%use_bodner) then
            call print_startup_detail("Fox-Kemper MLE", "restratification enabled; "// &
                                      "Bodner-2023 frontogenesis arrest (Cr="// &
                                      trim(format_startup_real(cfg%ocean%foxkemper%cr))//")")
         else
            if (cfg%ocean%foxkemper%use_mom_mixrate) then
               call print_startup_detail("Fox-Kemper MLE", "restratification enabled (Ce="// &
                                         trim(format_startup_real(cfg%ocean%foxkemper%ce))// &
                                         "; timescale=FK11-mixrate)")
            else
               call print_startup_detail("Fox-Kemper MLE", "restratification enabled (Ce="// &
                                         trim(format_startup_real(cfg%ocean%foxkemper%ce))// &
                                         "; timescale=bare Ce/|f|)")
            end if
         end if
      end if
      if (cfg%ocean%vmix%pp81_nu0 /= 1.0e-2_wp .or. cfg%ocean%vmix%pp81_nu_bg /= 1.0e-4_wp .or. &
          cfg%ocean%vmix%pp81_kappa_bg /= 1.0e-5_wp .or. cfg%ocean%vmix%pp81_alpha /= 5.0_wp .or. &
          cfg%ocean%vmix%shear2_floor /= 1.0e-10_wp) then
         call print_startup_detail("PP81 closure", "nu0="// &
                                   trim(format_startup_real(cfg%ocean%vmix%pp81_nu0))// &
                                   "; nu_bg="//trim(format_startup_real(cfg%ocean%vmix%pp81_nu_bg))// &
                                   "; kappa_bg="//trim(format_startup_real(cfg%ocean%vmix%pp81_kappa_bg))// &
                                   "; alpha="//trim(format_startup_real(cfg%ocean%vmix%pp81_alpha))// &
                                   "; shear2_floor="//trim(format_startup_real(cfg%ocean%vmix%shear2_floor)))
      end if
      call logger%info("")
   end subroutine print_configuration_details

   subroutine print_startup_detail(label, value)
      character(len=*), intent(in) :: label, value

      call logger%info(format_startup_detail(label, value))
   end subroutine print_startup_detail

   pure function format_startup_detail(label, value) result(line)
      character(len=*), intent(in) :: label, value
      character(len=:), allocatable :: line
      integer, parameter :: LABEL_WIDTH = 20
      integer :: padding

      padding = max(1, LABEL_WIDTH - len_trim(label))
      line = "  "//trim(label)//repeat(" ", padding)//": "//trim(value)
   end function format_startup_detail

   function format_startup_real(value) result(text)
      !! Compact six-significant-digit display; does not change the stored value.
      real(wp), intent(in) :: value
      character(len=32) :: text
      character(len=32) :: raw
      integer :: dot, exponent, last

      write (raw, "(g0.6)") value
      raw = adjustl(raw)
      exponent = scan(raw, "Ee")
      last = len_trim(raw)
      if (exponent > 0) last = exponent - 1
      dot = index(raw(:last), ".")
      if (dot > 0) then
         do while (last > dot)
            if (raw(last:last) /= "0") exit
            last = last - 1
         end do
         if (last == dot) last = last - 1
      end if
      if (exponent > 0) then
         text = raw(:last)//trim(raw(exponent:))
      else
         text = raw(:last)
      end if
      if (text(1:1) == ".") text = "0"//trim(text)
      if (text(1:2) == "-.") text = "-0"//trim(text(2:))
   end function format_startup_real

   subroutine ocean_console_print_summary(this, cfg, clock, compute_size)
      !! Print the end-of-loop summary: steps, wall time, throughput, and any device-memory
      !! growth from lazily allocated workspaces. Host-only; prints on the console rank only.
      class(ocean_console_t), intent(in) :: this
      type(config_t), intent(in) :: cfg
      type(sim_clock_t), intent(in) :: clock
      integer, intent(in) :: compute_size
         !! Number of compute ranks.

      real(wp) :: wall_elapsed

      if (.not. this%is_root) return

      wall_elapsed = clock%wall%get_elapsed_time()
      call logger%info("")
      call logger%info("Solver complete: "//to_string(clock%step)//" steps in "// &
                       to_string(wall_elapsed)//" s")
      call print_throughput(real(cfg%nx, wp)*real(cfg%ny, wp), clock%step, wall_elapsed, &
                            compute_size)
      call mem_log_device_growth("ocean end of run")
   end subroutine ocean_console_print_summary

   subroutine ocean_console_print_totals(this, clock)
      !! Print the step count and the total wall time, device unmapping included.
      !! Host-only; prints on the console rank only.
      class(ocean_console_t), intent(in) :: this
      type(sim_clock_t), intent(in) :: clock

      if (.not. this%is_root) return

      call logger%info("Total steps: "//to_string(clock%step))
      call logger%info("Total wall time: "//to_string(clock%wall%get_elapsed_time())//" s")
   end subroutine ocean_console_print_totals

   subroutine print_throughput(global_cells, n_steps, elapsed, compute_size)
      !! Print horizontal throughput per GPU and in total.
      real(wp), intent(in) :: global_cells
      integer, intent(in) :: n_steps
      real(wp), intent(in) :: elapsed
         !! Wall time of the time loop (s).
      integer, intent(in) :: compute_size

      real(wp) :: per_gpu, total

      total = 0.0_wp
      per_gpu = 0.0_wp
      if (elapsed > 0.0_wp .and. compute_size > 0) then
         total = global_cells*real(n_steps, wp)/elapsed/1.0e6_wp
         per_gpu = total/real(compute_size, wp)
      end if
      call logger%info("  throughput: "//to_string(per_gpu)//" Mcells/s per GPU, "// &
                       to_string(total)//" Mcells/s total ("// &
                       to_string(compute_size)//" rank(s))")
   end subroutine print_throughput

   subroutine print_status_heading()
      !! Column heading for `print_status_line`; keep the two in step.
      call logger%info("     Step         t (s)         dt (s)     Wall (s)  Remaining (s)")
      call logger%info("  -------  ------------  ------------  -----------  -------------")
   end subroutine print_status_heading

   subroutine print_status_line(step, t, dt, wall, t_end)
      !! Print status and estimated remaining time, under `print_status_heading`'s columns.
      integer, intent(in) :: step
      real(wp), intent(in) :: t, dt, wall, t_end

      real(wp) :: remaining
      character(len=256) :: line

      if (t > 0.0_wp) then
         remaining = wall*(t_end - t)/t
      else
         remaining = 0.0_wp
      end if

      write (line, "(I9,F14.2,F14.4,13X,F13.2,F15.2)") &
         step, t, dt, wall, remaining
      call logger%info("  "//trim(line))
   end subroutine print_status_line

end module rdb_ocean_console
