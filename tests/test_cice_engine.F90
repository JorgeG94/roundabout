!! The CICE-port sea ice (`[ocean.ice] scheme = "cice"`) through the PRODUCTION engine path (D11.4):
!! `engine_setup` -> `engine_enter_data` -> `engine_step` -> `engine_step_ice` -> `engine_step_finalize`.
!!
!! Cases:
!!   * `default_untouched`     the default scheme allocates, maps and registers nothing of the new one.
!!   * `refusals`              every configure-time refusal of the first runnable version names its cause,
!!                             and a supported configuration has none (the old "not runnable" text is gone).
!!   * `hooks_installed`       every hook slot of the sequencer holds a production implementation.
!!   * `column_growth_closure` one ocean column's worth of ice under a cold atmosphere: ice grows, no error bits,
!!                             the ice ledger (water, salt, heat) closes every step and the ocean's heat and
!!                             virtual-salt content change by exactly what the ice handed over.
!!   * `column_melt_closure`   warm air and shortwave: ice melts; the same closures.
!!   * `ratio3_closure`        `dt_therm_ratio = 3` (the averager and the melt cap): ocean receives the window mean.
!!   * `smoke_2d`              closed basin, wind, thermodynamics + dynamics + transport + ridging: finite, area <= 1
!!                             after every step, mass and salt conserved against the fluxes, ridging happens.
!!   * `restart_round_trip`    N + checkpoint (mid thermo window) + N == 2N, every registry field bitwise.
!!   * `suspended_frazil_*`    `[ocean.ice_frazil]`: a freeze-up whose supercooling becomes ice only through rising
!!                             crystals, with the same closures (the crystals' latent heat counted as ocean heat);
!!                             the refusals; the restart round trip; branching on <-> off from one checkpoint; buoyancy.
!!   * `consumers_follow`      the scheme-neutral aggregates the diagnostics, console totals and the bulk forcing read
!!                             are the new state's.
module test_cice_engine
   use, intrinsic :: iso_fortran_env, only: int32, int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_ice, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_ocean_state, only: ocean_state_restart_write, ocean_state_build_restart_registry
   use rdb_ocean_restart, only: restart_registry_t
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use netcdf, only: nf90_open, nf90_redef, nf90_def_var, nf90_enddef, nf90_put_var, nf90_close, nf90_write, nf90_double, &
                     nf90_noerr
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_ice_config, only: ice_config_check, ICE_CONFIG_MSG_LEN, ICE_CONFIG_MAX_MSGS
   use rdb_eos, only: eos_t, eos_density_point
   use rdb_ocean_eos_compute, only: ocean_eos_compute
   use rdb_ice_ledger, only: ice_ledger_mirror_t, ICE_LEDGER_WATER, ICE_LEDGER_SALT, ICE_LEDGER_HEAT
   use rdb_ice_cice_hooks, only: ice_cice_bind, ice_cice_hooks_manifest, ice_cice_post_enter
   use rdb_ice_step_cice, only: ICE_NSTAGE
   use rdb_ice_thickness, only: ICE_FERRMAX
   use rdb_ocean_console_stats, only: compute_total_tracer
   implicit none
   private

   public :: collect_cice_engine_tests

   real(wp), parameter :: DT = 600.0_wp
   character(len=*), parameter :: FN = "test_cice_engine_rt.nc"
   integer, parameter :: MAXF = 260
   logical :: comm_inited = .false.

   type :: field_t
      character(len=64) :: tag = ""
      real(wp), allocatable :: a(:, :, :)
   end type field_t

   type :: snapshot_t
      integer :: n = 0
      type(field_t) :: f(MAXF)
   end type snapshot_t

   type :: closure_t
      !! Worst closure residuals over a run, each relative to the sum of the absolute terms of its line.
      real(wp) :: water = 0.0_wp, salt = 0.0_wp, heat = 0.0_wp
      real(wp) :: ocean_heat = 0.0_wp, ocean_salt = 0.0_wp
      real(wp) :: vice_first = 0.0_wp, vice_last = 0.0_wp, aice_max = 0.0_wp
      real(wp) :: ridge_max = 0.0_wp
      real(wp) :: hr_max = 0.0_wp, hr_sum = 0.0_wp
         !! Per-step ice heat residual over its bound `0.9 ICE_FERRMAX dt sum(A aice_init)`: max and sum.
      integer :: hr_n = 0, hr_over = 0
         !! Steps counted, and steps whose residual exceeded the bound (plus the round-off allowance).
      logical :: finite = .true.
   end type closure_t

contains

   subroutine collect_cice_engine_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("default_untouched", test_default_untouched), &
                  new_unittest("refusals", test_refusals), &
                  new_unittest("hooks_installed", test_hooks_installed), &
                  new_unittest("column_growth_closure", test_column_growth), &
                  new_unittest("column_melt_closure", test_column_melt), &
                  new_unittest("ratio3_closure", test_ratio3), &
                  new_unittest("smoke_2d", test_smoke_2d), &
                  new_unittest("remap_accepted_and_ledger_exposed", test_remap_config), &
                  new_unittest("remap_smoke_2d_closure", test_remap_smoke), &
                  new_unittest("remap_vs_upwind", test_remap_vs_upwind), &
                  new_unittest("remap_channel_closure", test_remap_channel), &
                  new_unittest("shift_equivariance_remap", test_shift_remap), &
                  new_unittest("shift_equivariance_upwind", test_shift_upwind), &
                  new_unittest("remap_restart_round_trip", test_remap_restart), &
                  new_unittest("restart_round_trip", test_restart), &
                  new_unittest("consumers_follow", test_consumers), &
                  new_unittest("melt_cap_pending_ratio3", test_melt_cap_pending), &
                  new_unittest("ice_free_freezeup_closure", test_freezeup), &
                  new_unittest("suspended_frazil_freezeup_closure", test_frazil_freezeup), &
                  new_unittest("suspended_frazil_refusals", test_frazil_refusals), &
                  new_unittest("suspended_frazil_restart", test_frazil_restart), &
                  new_unittest("suspended_frazil_branch_on_off", test_frazil_branch), &
                  new_unittest("suspended_frazil_buoyancy", test_frazil_buoyancy), &
                  new_unittest("island_and_cold_start", test_island), &
                  new_unittest("wind_handoff_open_and_covered", test_wind_handoff), &
                  new_unittest("sis2_file_conversion", test_sis2_conversion), &
                  new_unittest("sis2_file_wrong_ncat_refused", test_sis2_wrong_ncat) &
                  ]
   end subroutine collect_cice_engine_tests

   ! ------------------------------------------------------------------
   ! inputs and engine plumbing
   ! ------------------------------------------------------------------

   function case_nml(geom, extra) result(nml)
      !! `geom`: `column` (doubly periodic 8x8, uniform, no wind), `basin` (closed 24x16, wind),
      !! `channel` (periodic x, walls y, a seamount, wind).  `extra`: more input text appended
      !! (later groups of the same name override nothing: use `set_nml` to change a key).
      character(len=*), intent(in) :: geom
      character(len=*), intent(in), optional :: extra
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=:), allocatable :: bc, topo, phys, grid, ic, atm, vmix

      bc = "[ocean.bc]"//NL// &
           'west = "periodic"'//NL// &
           'east = "periodic"'//NL// &
           'south = "periodic"'//NL// &
           'north = "periodic"'//NL
      topo = "[ocean.topo]"//NL// &
             'topo_config = "flat"'//NL// &
             "max_depth = 100.0"//NL
      phys = "[physics]"//NL// &
             "coriolis_f = 1.4e-4"//NL// &
             "wind_stress_x = 0.0"//NL// &
             "wind_stress_y = 0.0"//NL
      grid = "[grid]"//NL// &
             "nx = 8"//NL// &
             "ny = 8"//NL// &
             "nghost = 3"//NL// &
             "dx = 20000.0"//NL// &
             "dy = 20000.0"//NL
      ic = "[ocean.ice_ic]"//NL// &
           'conc_config = "uniform"'//NL// &
           "h_ice = 0.5"//NL// &
           "conc = 1.0"//NL// &
           "h_snow = 0.0"//NL// &
           "t_ice = -10.0"//NL
      atm = "[ocean.ice_atm]"//NL// &
            "uni_tas = 250.0"//NL// &
            "uni_rlds = 150.0"//NL// &
            "uni_uas = 3.0"//NL// &
            "uni_vas = 0.0"//NL
      vmix = "[ocean.vmix]"//NL// &
             "dt_therm_ratio = 1"//NL
      select case (geom)
      case ("column")
         continue
      case ("basin")
         bc = "[ocean.bc]"//NL// &
              'west = "wall"'//NL// &
              'east = "wall"'//NL// &
              'south = "wall"'//NL// &
              'north = "wall"'//NL
         phys = "[physics]"//NL// &
                "coriolis_f = 1.0e-4"//NL// &
                "wind_stress_x = 0.1"//NL// &
                "wind_stress_y = 0.03"//NL
         grid = "[grid]"//NL// &
                "nx = 24"//NL// &
                "ny = 16"//NL// &
                "nghost = 3"//NL// &
                "dx = 20000.0"//NL// &
                "dy = 20000.0"//NL
         ic = "[ocean.ice_ic]"//NL// &
              'conc_config = "uniform"'//NL// &
              "h_ice = 1.0"//NL// &
              "conc = 0.9"//NL// &
              "h_snow = 0.1"//NL// &
              "t_ice = -8.0"//NL
         atm = "[ocean.ice_atm]"//NL// &
               "uni_tas = 255.0"//NL// &
               "uni_rlds = 180.0"//NL// &
               "uni_uas = 12.0"//NL// &
               "uni_vas = 3.0"//NL
         vmix = "[ocean.vmix]"//NL// &
                "dt_therm_ratio = 2"//NL
      case ("channel")
         bc = "[ocean.bc]"//NL// &
              'west = "periodic"'//NL// &
              'east = "periodic"'//NL// &
              'south = "wall"'//NL// &
              'north = "wall"'//NL
         phys = "[physics]"//NL// &
                "coriolis_f = 1.4e-4"//NL// &
                "wind_stress_x = 0.1"//NL// &
                "wind_stress_y = 0.04"//NL
         topo = "[ocean.topo]"//NL// &
                'topo_config = "seamount"'//NL// &
                "max_depth = 1000.0"//NL// &
                "edge_depth = 800.0"//NL// &
                "slope_scale = 60000.0"//NL
         grid = "[grid]"//NL// &
                "nx = 24"//NL// &
                "ny = 16"//NL// &
                "nghost = 3"//NL// &
                "dx = 20000.0"//NL// &
                "dy = 20000.0"//NL
         ic = "[ocean.ice_ic]"//NL// &
              'conc_config = "uniform"'//NL// &
              "h_ice = 1.0"//NL// &
              "conc = 0.7"//NL// &
              "h_snow = 0.2"//NL// &
              "t_ice = -8.0"//NL
         atm = "[ocean.ice_atm]"//NL// &
               "uni_tas = 255.0"//NL// &
               "uni_rlds = 180.0"//NL// &
               "uni_uas = 8.0"//NL// &
               "uni_vas = 2.0"//NL
         vmix = "[ocean.vmix]"//NL// &
                "dt_therm_ratio = 2"//NL
      case default
         error stop "test_cice_engine: unknown geometry"
      end select
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 86400.0"//NL// &
            "dt_fixed = 600.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 3"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = -1.0"//NL// &
            "initial_salinity = 34.0"//NL// &
            "T_init_surface = -1.0"//NL// &
            "T_init_bottom = -1.0"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            grid//NL// &
            phys//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "sigma"'//NL// &
            topo//NL// &
            "[ocean.thermo]"//NL// &
            "enable_thermodynamics = true"//NL// &
            "[ocean.forcing]"//NL// &
            "enable_components = true"//NL// &
            vmix//NL// &
            "[ocean.ice]"//NL// &
            "enable = true"//NL// &
            'scheme = "cice"'//NL// &
            "ncat = 5"//NL// &
            "nilyr = 4"//NL// &
            "hfreeze = 10.0"//NL// &
            "dynamics = true"//NL// &
            "transport = true"//NL// &
            "[ocean.ice_thermo]"//NL// &
            "update_ocn_f = true"//NL// &
            "[ocean.ice_dyn]"//NL// &
            'advection = "upwind"'//NL// &
            "ndte = 40"//NL// &
            ic//NL// &
            atm//NL// &
            bc//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
      if (present(extra)) nml = nml//extra
   end function case_nml

   subroutine ensure_comm()
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine ensure_comm

   subroutine make_engine(engine, cfg, nml, ok, restart_file, t0, step0)
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      character(len=*), intent(in) :: nml
      logical, intent(out) :: ok
      character(len=*), intent(in), optional :: restart_file
      real(dp), intent(out), optional :: t0
      integer, intent(out), optional :: step0
      integer :: ierr

      ok = .false.
      call ensure_comm()
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      if (present(restart_file)) then
         call engine_setup(engine, cfg, ierr, restart_file=restart_file, t_restart=t0, step_restart=step0)
      else
         call engine_setup(engine, cfg, ierr)
      end if
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(engine, cfg)
      ok = .true.
   end subroutine make_engine

   subroutine finish_engine(engine)
      type(ocean_engine_t), intent(inout) :: engine
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine finish_engine

   subroutine one_step(engine, cfg, t, ok)
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      real(dp), intent(inout) :: t
      logical, intent(out) :: ok
      integer :: ierr

      ok = .false.
      call engine_step(engine, DT, t, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_step_finalize(engine, DT, t, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      t = t + DT
      ok = .true.
   end subroutine one_step

   subroutine advance(engine, cfg, t, nsteps, ok)
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      real(dp), intent(inout) :: t
      integer, intent(in) :: nsteps
      logical, intent(out) :: ok
      integer :: n

      ok = .false.
      do n = 1, nsteps
         call one_step(engine, cfg, t, ok)
         if (.not. ok) return
      end do
   end subroutine advance

   subroutine pull_cice(engine)
      !! Device -> host of the component arrays the cases read.
      type(ocean_engine_t), intent(inout) :: engine
      !$acc update self(engine%state%ice%cice%aicen, engine%state%ice%cice%vicen, engine%state%ice%cice%vsnon)
      !$acc update self(engine%state%ice%cice%aice, engine%state%ice%cice%vice, engine%state%ice%cice%vsno)
      !$acc update self(engine%state%ice%cice%aice0, engine%state%ice%cice%aice_init, engine%state%ice%cice%ice_err)
      !$acc update self(engine%state%ice%aice, engine%state%ice%vice, engine%state%ice%vsno, engine%state%ice%aice0)
      !$acc update self(engine%state%icec%flux%dardg1dt, engine%state%icec%work%niter)
   end subroutine pull_cice

   function rho0_cp(engine) result(r)
      type(ocean_engine_t), intent(in) :: engine
      real(wp) :: r
      r = engine%state%eos%rho0*engine%state%eos%c_p
   end function rho0_cp

   subroutine ocean_totals(engine, heat, salt)
      !! `sum(rho0 cp h T A)` [J] and `sum(rho0 h S A)` [kg of salinity-mass] over the owned cells. With
      !! suspended frazil the heat is `cp T - Lfresh c`: what crystals gave the water is not yet handed over.
      type(ocean_engine_t), intent(inout) :: engine
      real(wp), intent(out) :: heat, salt
      associate (ms => engine%state%multilayer)
         heat = rho0_cp(engine)*compute_total_tracer(ms%tracers(ms%idx_temperature)%c, ms%h_layer, &
                                                     engine%state%metrics%areaT, engine%grid%nghost)
         salt = engine%state%eos%rho0*compute_total_tracer(ms%tracers(ms%idx_salinity)%c, ms%h_layer, &
                                                           engine%state%metrics%areaT, engine%grid%nghost)
         if (engine%state%ice_frazil%idx > 0) then
            heat = heat - engine%state%eos%rho0*engine%state%ice_frazil%p%Lfresh* &
                   compute_total_tracer(ms%tracers(engine%state%ice_frazil%idx)%c, ms%h_layer, &
                                        engine%state%metrics%areaT, engine%grid%nghost)
         end if
      end associate
   end subroutine ocean_totals

   subroutine run_closed(engine, cfg, t, nsteps, ok, cl, flw_uni, ratio)
      !! Step with the ice ledger around every ice step; accumulate the ocean-side closure over the
      !! whole run.  The ocean receives each window's hand-over during the NEXT window, so the
      !! comparison holds every window but the last: heat `sum A (fhocn + fswthru) dt`, salt the
      !! per-CELL virtual-salt form `sum A (1000 sum(fsalt dt) - sss_handoff sum(fresh dt))` with the
      !! surface salinity of the hand-off step (`oin%sss_ocn`).  `nsteps` is a multiple of `ratio`.
      type(ocean_engine_t), intent(inout), target :: engine
      type(config_t), intent(inout) :: cfg
      real(dp), intent(inout) :: t
      integer, intent(in) :: nsteps
      logical, intent(out) :: ok
      type(closure_t), intent(out) :: cl
      real(wp), intent(in) :: flw_uni
      integer, intent(in) :: ratio
      type(ice_ledger_mirror_t) :: led
      real(wp) :: h0, s0, h1, s1, sum_h, sum_s, prev_h, prev_s, win_h, dh, ds, hext, scl, efrz, spent, stock
      real(wp) :: asum, hbound, hratio
      integer :: n, i, j, ng, is, ie, js, je
      real(wp), allocatable :: area(:, :), acc_fs(:, :), acc_fr(:, :)

      ng = engine%grid%nghost
      is = ng + 1
      ie = ng + engine%grid%nx_phys
      js = ng + 1
      je = ng + engine%grid%ny_phys
      ok = .true.
      cl = closure_t()
      sum_h = 0.0_wp
      sum_s = 0.0_wp
      prev_h = 0.0_wp
      prev_s = 0.0_wp
      win_h = 0.0_wp
      spent = 0.0_wp
      stock = 0.0_wp
      associate (m => engine%state%metrics)
         allocate (area(size(m%areaT, 1), size(m%areaT, 2)), acc_fs(size(m%areaT, 1), size(m%areaT, 2)), &
                   acc_fr(size(m%areaT, 1), size(m%areaT, 2)))
         area = m%areaT
      end associate
      acc_fs = 0.0_wp
      acc_fr = 0.0_wp
      call ocean_totals(engine, h0, s0)
      do n = 1, nsteps
         stock = 0.0_wp
         call led%open(engine%state%ice%cice, engine%state%ice_cgrid%tarea, DT, 1)
         call one_step(engine, cfg, t, ok)
         if (.not. ok) return
         call pull_cice(engine)
         associate (c => engine%state%ice%cice, f => engine%state%icec%flux)
            !$acc update self(f%fresh, f%fsalt, f%fhocn, f%fswthru)
            !$acc update self(engine%state%ice%frazil_heat, engine%state%ice%frzmlt)
            !$acc update self(engine%state%icec%oin%sss_ocn)
            hext = 0.0_wp
            do j = js, je
               do i = is, ie
                  hext = hext + DT*area(i, j)*c%aice_init(i, j)*flw_uni
                  ! bank spent by new ice this step: offered (frzmlt > 0, the bank at the import) minus left
                  efrz = DT*area(i, j)*max(engine%state%ice%frzmlt(i, j), 0.0_wp) &
                         - area(i, j)*engine%state%ice%frazil_heat(i, j)
                  hext = hext - efrz   ! the ice state loses enthalpy by what the bank gave up
                  spent = spent + efrz
                  stock = stock + area(i, j)*engine%state%ice%frazil_heat(i, j)
                  acc_fs(i, j) = acc_fs(i, j) + f%fsalt(i, j)*DT
                  acc_fr(i, j) = acc_fr(i, j) + f%fresh(i, j)*DT
               end do
            end do
            ! the remap update's guards drop content from the ice state outside the flux terms: the energy
            ! they remove (ice enthalpy, snow enthalpy out of the packed frame) is an external change
            hext = hext - (engine%state%icec%tres%ledger%drop_eice &
                           + engine%state%icec%tres%ledger%drop_esno &
                           - c%p%c%rhos*c%p%c%Lfresh*engine%state%icec%tres%ledger%drop_vsno)
            call led%close(c, f, engine%state%ice_cgrid%tarea, 0.0_wp, hext)
            asum = 0.0_wp
            do j = js, je
               do i = is, ie
                  asum = asum + area(i, j)*c%aice_init(i, j)
               end do
            end do
            hbound = 0.9_wp*ICE_FERRMAX*DT*asum
            hratio = abs(led%res(ICE_LEDGER_HEAT))/max(hbound, tiny(1.0_wp))
            cl%hr_max = max(cl%hr_max, hratio)
            cl%hr_sum = cl%hr_sum + hratio
            cl%hr_n = cl%hr_n + 1
            if (abs(led%res(ICE_LEDGER_HEAT)) > hbound + 1.0e-12_wp*led%scale(ICE_LEDGER_HEAT)) cl%hr_over = cl%hr_over + 1
            cl%water = max(cl%water, abs(led%res(ICE_LEDGER_WATER))/max(led%scale(ICE_LEDGER_WATER), tiny(1.0_wp)))
            cl%salt = max(cl%salt, abs(led%res(ICE_LEDGER_SALT))/max(led%scale(ICE_LEDGER_SALT), tiny(1.0_wp)))
            cl%heat = max(cl%heat, abs(led%res(ICE_LEDGER_HEAT))/max(led%scale(ICE_LEDGER_HEAT), tiny(1.0_wp)))
            if (.not. ieee_is_finite(led%res(1) + led%res(2) + led%res(3))) cl%finite = .false.
            if (any(c%ice_err /= 0_int32)) cl%finite = .false.
            if (n == 1) cl%vice_first = sum(c%vice(is:ie, js:je))
            cl%vice_last = sum(c%vice(is:ie, js:je))
            cl%aice_max = max(cl%aice_max, maxval(c%aice(is:ie, js:je)))
            cl%ridge_max = max(cl%ridge_max, maxval(f%dardg1dt(is:ie, js:je)))
            win_h = win_h + led%i_fhocn + led%i_fswthru
            if (mod(n, ratio) == 0) then
               prev_h = sum_h
               prev_s = sum_s
               sum_h = sum_h + win_h
               win_h = 0.0_wp
               do j = js, je
                  do i = is, ie
                     sum_s = sum_s + area(i, j)*(1000.0_wp*acc_fs(i, j) &
                                                 - engine%state%icec%oin%sss_ocn(i, j)*acc_fr(i, j))
                  end do
               end do
               acc_fs = 0.0_wp
               acc_fr = 0.0_wp
            end if
         end associate
      end do
      call ocean_totals(engine, h1, s1)
      ! freezing at the clamp RELEASES latent heat into the ocean (T back to the freezing point) and fills
      ! the bank with it: the ocean gained (bank stock + what new ice spent) on top of the hand-over
      write (*, '(a,5(1x,es12.4))') "  ocean heat: dH, bank stock, bank spent, hand-over (applied windows):", h1 - h0, stock, spent, prev_h
      dh = h1 - h0 - (stock + spent)
      ds = s1 - s0
      scl = max(abs(h1 - h0), abs(prev_h), abs(stock + spent), 1.0_wp)   ! the largest term of the line
      cl%ocean_heat = abs(dh - prev_h)/scl
      scl = max(abs(ds), abs(prev_s), 1.0_wp)
      cl%ocean_salt = abs(ds - prev_s)/scl
   end subroutine run_closed

   ! ------------------------------------------------------------------
   ! tests
   ! ------------------------------------------------------------------

   subroutine test_default_untouched(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(restart_registry_t) :: reg
      logical :: ok
      character(len=:), allocatable :: nml
      integer :: e
      logical :: found_new

  nml = replace(case_nml("column"), 'scheme = "cice"'//new_line('a')//"ncat = 5"//new_line('a')//"nilyr = 4"//new_line('a')//"hfreeze = 10.0"//new_line('a')//"dynamics = true"//new_line('a')//"transport = true", &
                    "ncat = 5"//new_line('a')//"nk_ice = 2")
      nml = replace(nml, "[ocean.ice_dyn]"//new_line('a')// &
                    'advection = "upwind"'//new_line('a')// &
                    "ndte = 40"//new_line('a'), "[ocean.ice_dyn]"//new_line('a')// &
                    "ndte = 40"//new_line('a'))
      call make_engine(engine, cfg, nml, ok)
      call check(error, ok, "default-scheme engine setup failed")
      if (allocated(error)) return
      call check(error,.not. engine%state%ice%cice%is_init, "the new state slot is not initialised")
      if (allocated(error)) goto 900
      call check(error,.not. engine%state%icec%is_init, "the run slots are not initialised")
      if (allocated(error)) goto 900
      call check(error, engine%state%icec%bytes() == 0_int64, "the run slots count no bytes")
      if (allocated(error)) goto 900
      call check(error, engine%state%ice_frazil%idx == 0 .and. engine%state%ice_frazil%bytes() == 0_int64 .and. &
                 size(engine%state%multilayer%tracers) == 2, "no crystal tracer without [ocean.ice_frazil]")
      if (allocated(error)) goto 900
      call check(error,.not. engine%state%ice%dync%is_init, "the C-grid slot is absent under sis2_c")
      call ocean_state_build_restart_registry(engine%state, engine%grid, reg)
      found_new = .false.
      do e = 1, reg%n
         if (index(reg%entries(e)%tag, "ice_avg_") == 1 .or. index(reg%entries(e)%tag, "ice_strocnT") == 1 .or. &
             index(reg%entries(e)%tag, "ice_state_version") == 1 .or. index(reg%entries(e)%tag, "ice_aicen") == 1) &
            found_new = .true.
      end do
      if (allocated(error)) goto 900
      call check(error,.not. found_new, "no restart tag of the new scheme under sis2")
900   continue
      call finish_engine(engine)
   end subroutine test_default_untouched

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      character(len=ICE_CONFIG_MSG_LEN) :: msgs(ICE_CONFIG_MAX_MSGS)
      integer :: n, ierr, k
      character(len=*), parameter :: NL = new_line("a")
      character(len=64), parameter :: what(15) = [character(len=64) :: &
                                                  "transport_buffer_mib", "ndtd", "nghost", "tripolar", "wetdry", "cavity OK", &
                               "open edge", "thermodynamics", "components", "hfreeze", "ledger+px*py OK", "dynamics", "transport", &
                                                  "atm forcing + uniform", "dataovr wind"]
      character(len=:), allocatable :: nml
      character(len=80) :: key(15)
      logical :: hit

      call ensure_comm()
      nml = case_nml("column")
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the supported configuration parses")
      if (allocated(error)) return
      call ice_config_check(cfg, msgs, n)
      call check(error, n == 0, "the supported configuration has no refusal")
      if (allocated(error)) return
      do k = 1, n
         if (allocated(error)) return
         if (index(msgs(k), "not runnable") > 0) call check(error, .false., "the 'not runnable' refusal is gone")
      end do
      key = [character(len=80) :: "transport_buffer_mib", "ndtd /= 1", "nghost >= 3", "tripolar north fold", &
             "wetdry", "(accepted)", "needs [ocean.ice_obc] west", "enable_thermodynamics", "enable_components", &
             "hfreeze > 0", "(accepted)", "needs dynamics=true", "needs transport=true", &
             "is ambiguous", "tau_x/tau_y files"]
      do k = 1, 15
         select case (k)
         case (1)
    nml = replace(case_nml("column"), 'advection = "upwind"'//new_line('a')//"ndte = 40", 'advection = "remap"'//new_line('a')//"transport_buffer_mib = 0"//new_line('a')//"ndte = 40")
         case (2)
            nml = replace(case_nml("column"), "ndte = 40", "ndte = 40"//new_line('a')//"ndtd = 2")
         case (3)
            nml = replace(case_nml("column"), "nghost = 3", "nghost = 2")
         case (4)
            nml = replace(case_nml("column"), 'north = "periodic"', 'north = "tripolar_fold"')
         case (5)
            nml = case_nml("column", "[ocean.wetdry]"//NL// &
                           "enable = true"//NL)
         case (6)
            nml = case_nml("column", "[ocean.cavity_dyn]"//NL// &
                           "enable = true"//NL)
         case (7)
            nml = replace(case_nml("column"), 'west = "periodic"'//new_line('a')//'east = "periodic"', 'west = "open"'//new_line('a')//'east = "periodic"')
         case (8)
            nml = replace(case_nml("column"), "[ocean.thermo]"//new_line('a')// &
                          "enable_thermodynamics = true"//new_line('a'), &
                          "[ocean.thermo]"//new_line('a')// &
                          "enable_thermodynamics = false"//new_line('a'))
         case (9)
            nml = replace(case_nml("column"), "enable_components = true", "enable_components = false")
         case (10)
            nml = replace(case_nml("column"), "hfreeze = 10.0", "hfreeze = -1.0")
         case (11)
            nml = replace(case_nml("column", "[mpi]"//new_line('a')// &
                                   "px = 2"//new_line('a')// &
                                   "py = 1"//new_line('a')), "hfreeze = 10.0"//new_line('a')//"dynamics", &
                          "hfreeze = 10.0"//new_line('a')//"ledger = true"//new_line('a')//"dynamics")
         case (12)
            nml = replace(case_nml("column"), "hfreeze = 10.0"//new_line('a')//"dynamics = true", "hfreeze = 10.0"//new_line('a')//"dynamics = false")
         case (13)
            nml = replace(case_nml("column"), "transport = true", "transport = false")
         case (14)
            nml = case_nml("column", "[ocean.atm_forcing]"//NL// &
                           "enable = true"//NL)   ! with the uniform knobs set: ambiguous
         case (15)
            nml = case_nml("column", "[ocean.dataovr]"//NL// &
                           'tau_x_file = "wind.nc"'//NL)
         end select
         call read_config_from_toml_string(nml, cfg, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) then
            if (allocated(error)) return
            call check(error, .false., "refusal case "//trim(what(k))//": the input did not parse")
            return
         end if
         call ice_config_check(cfg, msgs, n)
         if (k == 6 .or. k == 11) then
            ! 6: an ice-shelf cavity is land to this scheme (`test_cice_cavity`); 11: the named-term ledger runs on
            ! several ranks (global EFP sums): NOT refusals any more
            if (allocated(error)) return
            call check(error, n == 0, "'"//trim(what(k))//"' is accepted: "//trim(msgs(max(n, 1))))
            if (allocated(error)) return
            cycle
         end if
         hit = mentions(msgs, n, trim(key(k)))
         if (allocated(error)) return
        call check(error, n > 0 .and. hit, "refusal '"//trim(what(k))//"' is reported and names its cause: "//trim(msgs(max(n, 1))))
         if (allocated(error)) return
      end do
   end subroutine test_refusals

   function mentions(msgs, n, key) result(yes)
      character(len=*), intent(in) :: msgs(:), key
      integer, intent(in) :: n
      logical :: yes
      integer :: i
      yes = .false.
      do i = 1, n
         if (index(msgs(i), key) > 0) yes = .true.
      end do
   end function mentions

   subroutine test_hooks_installed(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      logical :: ok, inst(ICE_NSTAGE)

      call make_engine(engine, cfg, case_nml("column"), ok)
      call check(error, ok, "engine setup failed")
      if (allocated(error)) return
      call ice_cice_bind(engine%state, engine%grid)
      call ice_cice_hooks_manifest(inst)
      call check(error, all(inst), "every stage of the manifest has an implementation")
      call finish_engine(engine)
   end subroutine test_hooks_installed

   subroutine report_closure(label, cl)
      character(len=*), intent(in) :: label
      type(closure_t), intent(in) :: cl
      write (*, '(a,a,5(1x,es10.3),a,3(1x,es10.3))') "  closure ", label, cl%water, cl%salt, cl%heat, cl%ocean_heat, &
         cl%ocean_salt, "  vice0/vice1/aice_max", cl%vice_first, cl%vice_last, cl%aice_max
 write (*, '(a,a,2(1x,es10.3),a,i0,a,i0)') "  heat residual / BL99 bound ", label, cl%hr_max, cl%hr_sum/real(max(cl%hr_n, 1), wp), &
         " (max, mean) steps over the bound: ", cl%hr_over, " of ", cl%hr_n
   end subroutine report_closure

   subroutine test_column_growth(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(closure_t) :: cl
      real(dp) :: t
      logical :: ok
      character(len=:), allocatable :: nml

      nml = replace(case_nml("column"), "initial_temperature = -1.0", "initial_temperature = -1.84")
      nml = replace(nml, "T_init_surface = -1.0"//new_line('a')//"T_init_bottom = -1.0", "T_init_surface = -1.84"//new_line('a')//"T_init_bottom = -1.84")
      call make_engine(engine, cfg, nml, ok)
      call check(error, ok, "engine setup failed")
      if (allocated(error)) return
      t = 0.0_wp
      call run_closed(engine, cfg, t, 288, ok, cl, 150.0_wp, 1)
      call check(error, ok, "288 ice steps ran (no error bit, no refusal)")
      if (.not. allocated(error)) call report_closure("growth (water salt heat | ocean heat salt)", cl)
      if (.not. allocated(error)) call check(error, cl%finite, "finite, no error bit in any cell")
      if (.not. allocated(error)) call check(error, cl%vice_last > 1.02_wp*cl%vice_first, "the ice grew")
      if (.not. allocated(error)) call check(error, cl%water < 1.0e-9_wp, "ice water ledger closes")
      if (.not. allocated(error)) call check(error, cl%salt < 1.0e-9_wp, "ice salt ledger closes")
      if (.not. allocated(error)) call check(error, cl%heat < 1.0e-5_wp, "ice heat ledger closes (BL99 tolerance)")
      if (.not. allocated(error)) call check(error, cl%ocean_heat < 1.0e-6_wp, "ocean heat = what the ice handed over")
      if (.not. allocated(error)) call check(error, cl%ocean_salt < 1.0e-6_wp, "ocean salt = virtual-salt hand-off (per cell, hand-off salinity)")
      call finish_engine(engine)
   end subroutine test_column_growth

   subroutine test_column_melt(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(closure_t) :: cl
      real(dp) :: t
      logical :: ok
      character(len=:), allocatable :: nml

      nml = replace(case_nml("column"), "uni_tas = 250.0"//new_line('a')//"uni_rlds = 150.0", "uni_tas = 275.0"//new_line('a')//"uni_rlds = 300.0")
      nml = replace(nml, "hfreeze = 10.0", "hfreeze = 10.0"//new_line('a')//"sw_down = 250.0")
      nml = replace(nml, "h_ice = 0.5", "h_ice = 0.8")
      call make_engine(engine, cfg, nml, ok)
      call check(error, ok, "engine setup failed")
      if (allocated(error)) return
      t = 0.0_wp
      call run_closed(engine, cfg, t, 288, ok, cl, 300.0_wp, 1)
      call check(error, ok, "288 ice steps ran")
      if (.not. allocated(error)) call report_closure("melt   (water salt heat | ocean heat salt)", cl)
      if (.not. allocated(error)) call check(error, cl%finite, "finite, no error bit in any cell")
      if (.not. allocated(error)) call check(error, cl%vice_last < 0.995_wp*cl%vice_first, "the ice melted")
      if (.not. allocated(error)) call check(error, cl%water < 1.0e-9_wp, "ice water ledger closes")
      if (.not. allocated(error)) call check(error, cl%salt < 1.0e-9_wp, "ice salt ledger closes")
      if (.not. allocated(error)) call check(error, cl%heat < 1.0e-5_wp, "ice heat ledger closes (BL99 tolerance)")
      if (.not. allocated(error)) call check(error, cl%ocean_heat < 1.0e-6_wp, "ocean heat = what the ice handed over")
      if (.not. allocated(error)) call check(error, cl%ocean_salt < 1.0e-9_wp, "ocean salt = virtual-salt hand-off")
      call finish_engine(engine)
   end subroutine test_column_melt

   subroutine test_ratio3(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(closure_t) :: cl
      real(dp) :: t
      logical :: ok
      character(len=:), allocatable :: nml

      nml = replace(case_nml("column"), "dt_therm_ratio = 1", "dt_therm_ratio = 3")
      nml = replace(nml, "initial_temperature = -1.0", "initial_temperature = -1.84")
      nml = replace(nml, "T_init_surface = -1.0"//new_line('a')//"T_init_bottom = -1.0", "T_init_surface = -1.84"//new_line('a')//"T_init_bottom = -1.84")
      call make_engine(engine, cfg, nml, ok)
      call check(error, ok, "engine setup failed")
      if (allocated(error)) return
      t = 0.0_wp
      call run_closed(engine, cfg, t, 144, ok, cl, 150.0_wp, 3)
      call check(error, ok, "144 ice steps with dt_therm_ratio = 3 ran")
      if (.not. allocated(error)) call report_closure("ratio3 (water salt heat | ocean heat salt)", cl)
      if (.not. allocated(error)) call check(error, cl%finite, "finite, no error bit in any cell")
      if (.not. allocated(error)) call check(error, cl%water < 1.0e-9_wp .and. cl%salt < 1.0e-9_wp, "ice water and salt close")
      if (.not. allocated(error)) call check(error, cl%ocean_heat < 1.0e-8_wp, "the ocean received the window-mean heat")
      if (.not. allocated(error)) call check(error, cl%ocean_salt < 1.0e-9_wp, "the ocean received the window-mean salt")
      call finish_engine(engine)
   end subroutine test_ratio3

   subroutine test_smoke_2d(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(closure_t) :: cl
      real(dp) :: t
      logical :: ok

      call make_engine(engine, cfg, case_nml("basin"), ok)
      call check(error, ok, "engine setup failed")
      if (allocated(error)) return
      t = 0.0_wp
      call run_closed(engine, cfg, t, 300, ok, cl, 180.0_wp, 2)
      call check(error, ok, "300 steps of the closed basin ran")
      if (.not. allocated(error)) call report_closure("basin  (water salt heat | ocean heat salt)", cl)
      if (.not. allocated(error)) write (*, '(a,es10.3)') "  basin max area loss rate to ridging [1/s]: ", cl%ridge_max
      if (.not. allocated(error)) call check(error, cl%finite, "finite, no error bit in any cell")
      if (.not. allocated(error)) call check(error, cl%aice_max <= 1.0_wp + 1.0e-9_wp, "ice area <= 1 after every step")
     if (.not. allocated(error)) call check(error, cl%water < 1.0e-9_wp, "water conserved against the fluxes (transport + ridging)")
      if (.not. allocated(error)) call check(error, cl%salt < 1.0e-9_wp, "salt conserved against the fluxes")
      if (.not. allocated(error)) call check(error, cl%hr_over == 0, "ice heat: every step within the BL99 energy-error bound")
      if (.not. allocated(error)) call check(error, cl%ridge_max > 0.0_wp, "ridging happens under convergence")
      if (.not. allocated(error)) call check(error, cl%ocean_heat < 1.0e-8_wp, "ocean heat = what the ice handed over")
      if (.not. allocated(error)) call check(error, cl%ocean_salt < 1.0e-9_wp, "ocean salt = virtual-salt hand-off")
      call finish_engine(engine)
   end subroutine test_smoke_2d

   subroutine test_remap_config(error)
      !! `advection = 'remap'` is accepted under `scheme = 'cice'`; the engine builds the remap workspace and
      !! the transport result carries the ledger.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      character(len=ICE_CONFIG_MSG_LEN) :: msgs(ICE_CONFIG_MAX_MSGS)
      real(dp) :: t
      integer :: n, ierr
      logical :: ok

      call ensure_comm()
      call read_config_from_toml_string(replace(case_nml("basin"), 'advection = "upwind"', 'advection = "remap"'), cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the remap configuration parses")
      if (allocated(error)) return
      call ice_config_check(cfg, msgs, n)
      call check(error, n == 0, "advection = 'remap' has no refusal under scheme = 'cice'")
      if (allocated(error)) return
      call make_engine(engine, cfg, replace(case_nml("basin"), 'advection = "upwind"', 'advection = "remap"'), ok)
      call check(error, ok, "engine setup with remap")
      if (allocated(error)) return
      call check(error, engine%state%icec%tws%remap, "the transport workspace holds the remap buffers")
      if (allocated(error)) return
      ! The engine builds the workspace POOLED: its large real buffers are field-pool views bound
      ! per step (`ice_step_transport`), so they are not in the slot's bytes.
      call check(error, engine%state%icec%tws%pooled, "the engine's transport workspace is pooled")
      if (allocated(error)) return
      call check(error, engine%state%icec%tws%pool_elems() > 0_int64, &
                 "the pooled transport workspace takes its real buffers from the field pool")
      if (allocated(error)) return
      if (.not. allocated(error)) write (*, '(a,i0,a,i0,a)') "  engine ice slot bytes ", engine%state%icec%bytes(), &
         " (transport workspace ", engine%state%icec%tws%bytes(), ")"
      t = 0.0_wp
      if (.not. allocated(error)) call advance(engine, cfg, t, 6, ok)
      if (.not. allocated(error)) call check(error, ok, "6 coupled steps with remap")
      if (.not. allocated(error)) call check(error, engine%state%icec%tres%stepped, "the transport stepped")
      if (.not. allocated(error)) call check(error, engine%state%icec%tres%ierr == 0, "no transport error bit")
      if (.not. allocated(error)) then
         call check(error, ieee_is_finite(engine%state%icec%tres%ledger%clip_area + engine%state%icec%tres%ledger%drop_vice), &
                    "the last step's transport clip record is finite")
         write (*, '(a,6(1x,es10.2))') "  transport clip record, last of 6 steps: clipped cells, area, vice, vsno, eice, esno:", &
            real(engine%state%icec%tres%ledger%n_clip, wp), engine%state%icec%tres%ledger%clip_area, &
            engine%state%icec%tres%ledger%drop_vice, engine%state%icec%tres%ledger%drop_vsno, &
            engine%state%icec%tres%ledger%drop_eice, engine%state%icec%tres%ledger%drop_esno
      end if
      call finish_engine(engine)
   end subroutine test_remap_config

   subroutine test_remap_smoke(error)
      !! The closed basin of `test_smoke_2d` with remap: dynamics, ridging, the same closure bounds.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(closure_t) :: cl
      real(dp) :: t
      logical :: ok

      call make_engine(engine, cfg, replace(case_nml("basin"), 'advection = "upwind"', 'advection = "remap"'), ok)
      call check(error, ok, "engine setup failed")
      if (allocated(error)) return
      t = 0.0_wp
      call run_closed(engine, cfg, t, 300, ok, cl, 180.0_wp, 2)
      call check(error, ok, "300 steps of the closed basin ran with remap")
      if (.not. allocated(error)) call report_closure("basin remap (water salt heat | ocean heat salt)", cl)
 if (.not. allocated(error)) write (*, '(a,6(1x,es10.2))') "  remap clip record, last step (n_clip, area, vice, vsno, eice, esno): ", &
 real(engine%state%icec%tres%ledger%n_clip, wp), engine%state%icec%tres%ledger%clip_area, engine%state%icec%tres%ledger%drop_vice, &
         engine%state%icec%tres%ledger%drop_vsno, engine%state%icec%tres%ledger%drop_eice, engine%state%icec%tres%ledger%drop_esno
      if (.not. allocated(error)) call check(error, cl%finite, "finite, no error bit in any cell")
      if (.not. allocated(error)) call check(error, cl%aice_max <= 1.0_wp + 1.0e-9_wp, "ice area <= 1 after every step")
     if (.not. allocated(error)) call check(error, cl%water < 1.0e-9_wp, "water conserved against the fluxes (transport + ridging)")
      if (.not. allocated(error)) call check(error, cl%salt < 1.0e-9_wp, "salt conserved against the fluxes")
      if (.not. allocated(error)) call check(error, cl%hr_over == 0, "ice heat: every step within the BL99 energy-error bound")
      if (.not. allocated(error)) call check(error, cl%ridge_max > 0.0_wp, "ridging happens under convergence")
      if (.not. allocated(error)) call check(error, cl%ocean_heat < 1.0e-8_wp, "ocean heat = what the ice handed over")
      if (.not. allocated(error)) call check(error, cl%ocean_salt < 1.0e-9_wp, "ocean salt = virtual-salt hand-off")
      call finish_engine(engine)
   end subroutine test_remap_smoke

   subroutine test_remap_vs_upwind(error)
      !! The same closed basin under both schemes: the same ice volume to a few per cent (transport conserves;
      !! the schemes differ in the ridging and thermodynamics they feed), and remap keeps the sharper field:
      !! a larger spatial variance of the ice volume.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: eu, er
      type(config_t) :: cu, cr
      real(wp) :: vu, vr, varu, varr, mu, mr
      real(dp) :: tu, tr
      integer :: ng, is, ie, js, je
      logical :: ok

      call make_engine(eu, cu, case_nml("basin"), ok)
      call check(error, ok, "upwind engine setup")
      if (allocated(error)) return
      call make_engine(er, cr, replace(case_nml("basin"), 'advection = "upwind"', 'advection = "remap"'), ok)
      call check(error, ok, "remap engine setup")
      if (allocated(error)) then
         call finish_engine(eu)
         return
      end if
      tu = 0.0_wp
      tr = 0.0_wp
      call advance(eu, cu, tu, 200, ok)
      call check(error, ok, "upwind run")
      if (.not. allocated(error)) call advance(er, cr, tr, 200, ok)
      if (.not. allocated(error)) call check(error, ok, "remap run")
      if (.not. allocated(error)) then
         call pull_cice(eu)
         call pull_cice(er)
         ng = eu%grid%nghost
         is = ng + 1; ie = ng + eu%grid%nx_phys; js = ng + 1; je = ng + eu%grid%ny_phys
         vu = sum(eu%state%ice%cice%vice(is:ie, js:je))
         vr = sum(er%state%ice%cice%vice(is:ie, js:je))
         mu = vu/real((ie - is + 1)*(je - js + 1), wp)
         mr = vr/real((ie - is + 1)*(je - js + 1), wp)
         varu = sum((eu%state%ice%cice%vice(is:ie, js:je) - mu)**2)/real((ie - is + 1)*(je - js + 1), wp)
         varr = sum((er%state%ice%cice%vice(is:ie, js:je) - mr)**2)/real((ie - is + 1)*(je - js + 1), wp)
write (*, '(a,2es12.4,a,2es12.4)') "  basin 200 steps: total ice volume upwind/remap", vu, vr, "; variance upwind/remap", varu, varr
         call check(error, abs(vr - vu) <= 0.05_wp*abs(vu), "the same total ice volume to 5 %")
         if (.not. allocated(error)) call check(error, varr >= varu, "remap keeps the sharper ice-volume field")
      end if
      call finish_engine(eu)
      call finish_engine(er)
   end subroutine test_remap_vs_upwind

   function channel_flat_nml(adv) result(nml)
      !! The periodic channel (x periodic, walls south/north) with a FLAT bed: x-uniform geometry, forcing
      !! and ocean state.
      character(len=*), intent(in) :: adv
      character(len=:), allocatable :: nml
      nml = replace(case_nml("channel"), 'topo_config = "seamount"'//new_line('a')//"max_depth = 1000.0"//new_line('a')//"edge_depth = 800.0"//new_line('a')//&
                    "slope_scale = 60000.0", 'topo_config = "flat"'//new_line('a')//"max_depth = 1000.0")
      nml = replace(nml, 'advection = "upwind"', 'advection = "'//adv//'"')
   end function channel_flat_nml

   subroutine test_remap_channel(error)
      !! The closed-run conservation of the periodic channel under remap: a stale periodic ghost would leak
      !! through the seam.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(closure_t) :: cl
      real(dp) :: t
      logical :: ok

      call make_engine(engine, cfg, channel_flat_nml("remap"), ok)
      call check(error, ok, "engine setup failed")
      if (allocated(error)) return
      t = 0.0_wp
      call run_closed(engine, cfg, t, 200, ok, cl, 180.0_wp, 2)
      call check(error, ok, "200 steps of the periodic channel ran with remap")
      if (.not. allocated(error)) call report_closure("channel remap (water salt heat | ocean heat salt)", cl)
      if (.not. allocated(error)) call check(error, cl%finite, "finite, no error bit in any cell")
      if (.not. allocated(error)) call check(error, cl%water < 1.0e-9_wp, "water conserved through the seam")
      if (.not. allocated(error)) call check(error, cl%salt < 1.0e-9_wp, "salt conserved through the seam")
      if (.not. allocated(error)) call check(error, cl%hr_over == 0, "ice heat: every step within the BL99 energy-error bound")
      if (.not. allocated(error)) call check(error, cl%ocean_heat < 1.0e-8_wp, "ocean heat = what the ice handed over")
      if (.not. allocated(error)) call check(error, cl%ocean_salt < 1.0e-9_wp, "ocean salt = virtual-salt hand-off")
      call finish_engine(engine)
   end subroutine test_remap_channel

   subroutine apply_shifted_feature(engine, k)
      !! Overwrite the ice state of an engine (host, then device) by its x-uniform initial state times a
      !! factor `f(ix - k)`, `f = 1` on cells 5..10 and 0.3 elsewhere (periodic in x, ghosts included): the
      !! area, volumes and snow volume scale together, so the thicknesses and every tracer are unchanged.
      type(ocean_engine_t), intent(inout), target :: engine
      integer, intent(in) :: k
      integer :: i, j, n, ng, nxp, ix
      real(wp) :: fac

      ng = engine%grid%nghost
      nxp = engine%grid%nx_phys
      associate (c => engine%state%ice%cice)
         !$acc update self(c%aicen, c%vicen, c%vsnon, c%aice0)
         do j = 1, c%ny
            do i = 1, c%nx
               ix = 1 + modulo(i - ng - 1 - k, nxp)
               fac = merge(1.0_wp, 0.3_wp, ix >= 5 .and. ix <= 10)
               do n = 1, c%ncat
                  c%aicen(i, j, n) = c%aicen(i, j, n)*fac
                  c%vicen(i, j, n) = c%vicen(i, j, n)*fac
                  c%vsnon(i, j, n) = c%vsnon(i, j, n)*fac
               end do
               c%aice0(i, j) = 1.0_wp - sum(c%aicen(i, j, :))
            end do
         end do
         !$acc update device(c%aicen, c%vicen, c%vsnon, c%aice0)
      end associate
      call ice_cice_post_enter(engine%state, engine%grid)
   end subroutine apply_shifted_feature

   subroutine compare_shifted(error, sa, sb, k, ng, nxp, label)
      !! `sb` (the run with the feature shifted by `k`) equals `sa` shifted by `k` in x, bit for bit, on the owned
      !! columns of every restart-registry field (ocean and ice).
      type(error_type), allocatable, intent(out) :: error
      type(snapshot_t), intent(in) :: sa, sb
      integer, intent(in) :: k, ng, nxp
      character(len=*), intent(in) :: label
      integer :: e, i, j, kk, ia, nbad, nb
      character(len=:), allocatable :: msg

      nbad = 0
      msg = ""
      do e = 1, sa%n
         if (size(sa%f(e)%a, 2) == 1 .and. size(sa%f(e)%a, 1) == 1) then
            ! host scalars (window counters, ...)
            if (transfer(sa%f(e)%a(1, 1, 1), 0_int64) /= transfer(sb%f(e)%a(1, 1, 1), 0_int64)) then
               nbad = nbad + 1
               msg = msg//" "//trim(sa%f(e)%tag)
            end if
            cycle
         end if
         nb = 0
         do kk = 1, size(sa%f(e)%a, 3)
            do j = 1, size(sa%f(e)%a, 2)
               do i = ng + 1, ng + nxp
                  ia = ng + 1 + modulo(i - ng - 1 - k, nxp)
                  if (transfer(sb%f(e)%a(i, j, kk), 0_int64) /= transfer(sa%f(e)%a(ia, j, kk), 0_int64)) then
                     if (nb == 0) write (*, '(a,a,a,3(1x,i0),a,es24.16,a,es24.16)') label, ": ", trim(sa%f(e)%tag)//" first at", &
                        i, j, kk, ": shifted run ", sb%f(e)%a(i, j, kk), " vs reference ", sa%f(e)%a(ia, j, kk)
                     nb = nb + 1
                  end if
               end do
            end do
         end do
         if (nb > 0) then
            nbad = nbad + 1
            msg = msg//" "//trim(sa%f(e)%tag)
         end if
      end do
      call check(error, nbad == 0, "shift equivariance "//label//": fields differ:"//msg)
   end subroutine compare_shifted

   subroutine shift_case(error, adv, k, nsteps)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: adv
      integer, intent(in) :: k, nsteps
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg_a, cfg_b
      type(snapshot_t) :: sa, sb
      real(wp) :: umax
      real(dp) :: t_a, t_b
      logical :: ok
      character(len=64) :: label

      write (label, '(a,a,i0)') trim(adv), " k=", k
      call make_engine(ea, cfg_a, channel_flat_nml(adv), ok)
      call check(error, ok, "engine A setup failed")
      if (allocated(error)) return
      call make_engine(eb, cfg_b, channel_flat_nml(adv), ok)
      call check(error, ok, "engine B setup failed")
      if (allocated(error)) then
         call finish_engine(ea)
         return
      end if
      call apply_shifted_feature(ea, 0)
      call apply_shifted_feature(eb, k)
      t_a = 0.0_wp
      t_b = 0.0_wp
      call advance(ea, cfg_a, t_a, nsteps, ok)
      call check(error, ok, "engine A ran")
      if (.not. allocated(error)) call advance(eb, cfg_b, t_b, nsteps, ok)
      if (.not. allocated(error)) call check(error, ok, "engine B ran")
      if (.not. allocated(error)) then
         call take_snapshot(ea, sa)
         call take_snapshot(eb, sb)
         !$acc update self(ea%state%ice%u_ice)
         umax = maxval(abs(ea%state%ice%u_ice))
         call check(error, umax > 1.0e-7_wp, "the ice moves in the equivariance case")
         if (.not. allocated(error)) call compare_shifted(error, sa, sb, k, ea%grid%nghost, ea%grid%nx_phys, trim(label))
      end if
      call finish_engine(ea)
      call finish_engine(eb)
   end subroutine shift_case

   subroutine test_shift_remap(error)
      type(error_type), allocatable, intent(out) :: error
      call shift_case(error, "remap", 1, 8)
      if (allocated(error)) return
      call shift_case(error, "remap", 20, 8)     ! the feature crosses the periodic seam (cells 25..30 -> 1..6)
   end subroutine test_shift_remap

   subroutine test_shift_upwind(error)
      type(error_type), allocatable, intent(out) :: error
      call shift_case(error, "upwind", 1, 8)
      if (allocated(error)) return
      call shift_case(error, "upwind", 20, 8)
   end subroutine test_shift_upwind

   subroutine test_melt_cap_pending(error)
      !! Ratio 3, a warm ocean offering a small melt potential (`hfreeze` tiny): the ice draws about half
      !! of it per window.  The hand-over of window 1 reaches the ocean only at the end of window 2, so
      !! the cap of window 2 must count it as already taken: over the five steps before that debit the ice
      !! never takes (much) more than the potential the ocean offered.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: taken, mp, area_sum
      real(dp) :: t
      logical :: ok
      character(len=:), allocatable :: nml
      integer :: n, i, j, ng

      nml = replace(case_nml("column"), "dt_therm_ratio = 1", "dt_therm_ratio = 3")
      nml = replace(nml, "hfreeze = 10.0", "hfreeze = 0.04")
      nml = replace(nml, "initial_temperature = -1.0", "initial_temperature = 3.0")
      nml = replace(nml, "T_init_surface = -1.0"//new_line('a')//"T_init_bottom = -1.0", "T_init_surface = 3.0"//new_line('a')//"T_init_bottom = 3.0")
      nml = replace(nml, "h_ice = 0.5", "h_ice = 1.0")
      call make_engine(engine, cfg, nml, ok)
      call check(error, ok, "engine setup failed")
      if (allocated(error)) return
      t = 0.0_wp
      taken = 0.0_wp
      ng = engine%grid%nghost
      area_sum = 0.0_wp
      do n = 1, 5
         call one_step(engine, cfg, t, ok)
         if (.not. ok) exit
         !$acc update self(engine%state%icec%flux%fhocn)
         do j = ng + 1, ng + engine%grid%ny_phys
            do i = ng + 1, ng + engine%grid%nx_phys
               taken = taken - engine%state%icec%flux%fhocn(i, j)*DT*engine%state%metrics%areaT(i, j)
               if (n == 1) area_sum = area_sum + engine%state%metrics%areaT(i, j)
            end do
         end do
      end do
      call check(error, ok, "5 steps ran")
      if (.not. allocated(error)) then
         mp = 1035.0_wp*engine%state%eos%c_p*0.04_wp*(3.0_wp + 0.054_wp*34.0_wp)*area_sum
         write (*, '(a,2(1x,es11.4),a,f7.3)') "  melt cap: taken / potential offered [J]:", taken, mp, "  ratio", taken/mp
         call check(error, taken > 0.3_wp*mp, "the ice does draw a good part of the offered potential")
         if (.not. allocated(error)) call check(error, taken <= 1.02_wp*mp, &
                                                "two windows never take more than the ocean offered")
      end if
      call finish_engine(engine)
   end subroutine test_melt_cap_pending

   subroutine test_freezeup(error)
      !! An initially ICE-FREE, supercooled ocean: frazil, new ice, growth under a cold atmosphere.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(closure_t) :: cl
      real(dp) :: t
      logical :: ok
      character(len=:), allocatable :: nml

      nml = replace(case_nml("column"), 'conc_config = "uniform"'//new_line('a')//"h_ice = 0.5"//new_line('a')//"conc = 1.0", &
                    'conc_config = "zero"'//new_line('a')//"h_ice = 0.5"//new_line('a')//"conc = 0.0")
      nml = replace(nml, "initial_temperature = -1.0", "initial_temperature = -2.0")
      nml = replace(nml, "T_init_surface = -1.0"//new_line('a')//"T_init_bottom = -1.0", "T_init_surface = -2.0"//new_line('a')//"T_init_bottom = -2.0")
      call make_engine(engine, cfg, nml, ok)
      call check(error, ok, "engine setup failed")
      if (allocated(error)) return
      t = 0.0_wp
      call run_closed(engine, cfg, t, 288, ok, cl, 150.0_wp, 1)
      call check(error, ok, "288 steps from an ice-free ocean ran")
      if (.not. allocated(error)) call report_closure("freezeup (water salt heat | ocean heat salt)", cl)
      if (.not. allocated(error)) call check(error, cl%finite, "finite, no error bit")
      if (.not. allocated(error)) call check(error, cl%vice_first > 0.0_wp, "frazil made ice in the first step")
      if (.not. allocated(error)) call check(error, cl%vice_last > cl%vice_first, "and it grew")
      if (.not. allocated(error)) call check(error, cl%water < 1.0e-9_wp .and. cl%salt < 1.0e-9_wp, "ice water and salt close")
      if (.not. allocated(error)) call check(error, cl%heat < 1.0e-5_wp, "ice heat closes")
      if (.not. allocated(error)) call check(error, cl%ocean_heat < 1.0e-6_wp, "ocean heat closes")
      if (.not. allocated(error)) call check(error, cl%ocean_salt < 1.0e-9_wp, "ocean salt closes")
      call finish_engine(engine)
   end subroutine test_freezeup

   function cold_nml(geom, frazil) result(nml)
      !! A case with an ice-free ocean below its freezing point everywhere, with or without crystals.
      character(len=*), intent(in) :: geom
      logical, intent(in) :: frazil
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")

      nml = replace(case_nml(geom), 'conc_config = "uniform"', 'conc_config = "zero"')
      nml = replace(nml, "initial_temperature = -1.0", "initial_temperature = -2.0")
      nml = replace(nml, "T_init_surface = -1.0"//NL//"T_init_bottom = -1.0", &
                    "T_init_surface = -2.0"//NL//"T_init_bottom = -2.0")
      if (frazil) nml = nml//"[ocean.ice_frazil]"//NL//"enable = true"//NL//"radius = 2.0e-4"//NL
   end function cold_nml

   subroutine test_frazil_freezeup(error)
      !! From open supercooled water to ice, all ledgers closed: a column stepped every step, and a windy
      !! channel over a seamount with tracers stepped every second step.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(closure_t) :: cl
      real(wp) :: in_suspension
      real(dp) :: t
      logical :: ok
      integer :: ratio

      do ratio = 1, 2
         if (ratio == 1) call make_engine(engine, cfg, cold_nml("column", .true.), ok)
         if (ratio == 2) call make_engine(engine, cfg, cold_nml("channel", .true.), ok)
         call check(error, ok, "engine setup failed")
         if (allocated(error)) return
         t = 0.0_wp
         call run_closed(engine, cfg, t, 144, ok, cl, merge(150.0_wp, 180.0_wp, ratio == 1), ratio)
         call check(error, ok, "144 steps ran")
         if (.not. allocated(error)) call report_closure("frazil (water salt heat | ocean heat salt)", cl)
         associate (c => engine%state%multilayer%tracers(engine%state%ice_frazil%idx)%c)
            !$acc update self(c)
            in_suspension = maxval(c)
         end associate
         if (.not. allocated(error)) call check(error, cl%finite, "finite, no error bit")
         if (.not. allocated(error)) call check(error, in_suspension > 1.0e-9_wp, "crystals are in suspension at the end")
         if (.not. allocated(error)) call check(error, cl%vice_last > cl%vice_first, "surfaced crystals made ice")
         if (.not. allocated(error)) call check(error, cl%water < 1.0e-9_wp .and. cl%salt < 1.0e-9_wp, "ice water and salt close")
         if (.not. allocated(error)) call check(error, cl%heat < 1.0e-5_wp, "ice heat closes")
         if (.not. allocated(error)) call check(error, cl%ocean_heat < 1.0e-6_wp, "ocean heat closes")
         if (.not. allocated(error)) call check(error, cl%ocean_salt < 1.0e-9_wp, "ocean salt closes")
         call finish_engine(engine)
         if (allocated(error)) return
      end do
   end subroutine test_frazil_freezeup

   subroutine test_frazil_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      character(len=ICE_CONFIG_MSG_LEN) :: msgs(ICE_CONFIG_MAX_MSGS)
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=32) :: line(9), key(9), key2(4)
      integer :: k, n, ierr

      call ensure_comm()
      line(1) = ""
      key(1) = ""
      line(2) = "radius = 5.0e-6"
      key(2) = "radius must"
      line(3) = "radius = 0.0"
      key(3) = "radius must"
      line(4) = "radius = 4.0e-3"
      key(4) = "radius must"
      line(5) = "aspect_ratio = 1.0"
      key(5) = "aspect_ratio"
      line(6) = "nusselt = 0.0"
      key(6) = "nusselt"
      line(7) = "growth_factor = 0.0"
      key(7) = "growth_factor"
      line(8) = "rise_velocity = -0.5"
      key(8) = "rise_velocity"
      line(9) = "seed = 0.0"
      key(9) = "seed must"
      key2(1) = "cavity_dyn"
      key2(2) = "frazil_column"
      key2(3) = "update_ocn_f"
      key2(4) = "scheme='cice'"
      do k = 1, size(line)
         nml = cold_nml("column", .false.)//"[ocean.ice_frazil]"//NL//"enable = true"//NL//trim(line(k))//NL
         call read_config_from_toml_string(nml, cfg, ierr=ierr)
         call ice_config_check(cfg, msgs, n)
         if (k == 1) then
            call check(error, ierr == OCEAN_STATUS_OK .and. n == 0, "the defaults are accepted: "//trim(msgs(1)))
         else
            call check(error, n == 1 .and. mentions(msgs, n, trim(key(k))), trim(line(k))//" is refused by name")
         end if
         if (allocated(error)) return
      end do
      do k = 1, size(key2)
         nml = cold_nml("column", .true.)
         select case (k)
         case (1)
            nml = nml//"[ocean.cavity_dyn]"//NL//"enable = true"//NL
         case (2)
            nml = replace(nml, "nilyr = 4", "nilyr = 4"//NL//"frazil_column = true")
         case (3)
            nml = replace(nml, "update_ocn_f = true", "update_ocn_f = false")
         case default
            nml = replace(nml, 'scheme = "cice"', 'scheme = "sis2"')
         end select
         call read_config_from_toml_string(nml, cfg, ierr=ierr)
         call ice_config_check(cfg, msgs, n)
         call check(error, any(index(msgs(1:n), "[ocean.ice_frazil]") > 0 .and. index(msgs(1:n), trim(key2(k))) > 0), &
                    "refused with its cause: "//trim(key2(k)))
         if (allocated(error)) return
      end do
      ! A linear equation of state blind to salinity cannot carry the crystals' buoyancy.
      call read_config_from_toml_string(cold_nml("column", .true.), cfg, ierr=ierr)
      cfg%ocean%ic%beta_S = 0.0_wp
      call ice_config_check(cfg, msgs, n)
      call check(error, n == 1 .and. mentions(msgs, n, "buoyancy"), "buoyancy without beta_S is refused")
      if (allocated(error)) return
      cfg%ocean%ice_frazil%buoyancy = .false.
      call ice_config_check(cfg, msgs, n)
      call check(error, n == 0, "passive crystals run without beta_S")
   end subroutine test_frazil_refusals

   subroutine test_frazil_buoyancy(error)
      !! `buoyancy` reaches the density of an engine run: with it the stored density is that of the water
      !! less the crystals' part, without it that of the water; and the flow responds.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: dev(2), lift
      real(dp) :: t
      real(wp), allocatable :: u(:, :, :), water(:, :, :)
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      integer :: arm
      logical :: ok

      do arm = 1, 2
         nml = cold_nml("channel", .true.)
         if (arm == 2) nml = nml//"buoyancy = false"//NL
         call make_engine(engine, cfg, nml//"[ocean.eos]"//NL//'eos = "wright"'//NL, ok)
         call check(error, ok, "engine setup failed")
         if (allocated(error)) return
         t = 0.0_wp
         call advance(engine, cfg, t, 48, ok)
         call check(error, ok, "48 steps ran")
         if (allocated(error)) return
         associate (ms => engine%state%multilayer, eos => engine%state%eos, idx => engine%state%ice_frazil%idx)
            call ocean_eos_compute(eos, ms)
            associate (rho => ms%rho_layer, c => ms%tracers(idx)%c, ts => ms%tracers(ms%idx_salinity)%c, &
                       tt => ms%tracers(ms%idx_temperature)%c, uf => ms%u_face_x_layer)
               !$acc update self(rho, c, ts, tt, uf, ms%h_layer)
               allocate (water, mold=rho)
               call eos_wright_reference(eos, tt, ts, water)
               lift = maxval((water - rho)*merge(1.0_wp, 0.0_wp, ms%h_layer > 1.0e-3_wp))
               dev(arm) = lift/(1028.0_wp*maxval(c))
               if (arm == 1) u = uf
               if (arm == 2 .and. .not. allocated(error)) call check(error, maxval(abs(u - uf)) > 0.0_wp, "the flow responds")
            end associate
            if (.not. allocated(error)) call check(error, ms%idx_buoyant_ice == merge(idx, 0, arm == 1), "option latched")
         end associate
         deallocate (water)
         call finish_engine(engine)
         if (allocated(error)) return
      end do
      ! 1/917 against 1/1027 less the brine: 0.093 of the water density per unit crystal fraction
      call check(error, dev(1) > 0.08_wp .and. dev(1) < 0.11_wp, "crystals lighten the water by their buoyancy")
      if (allocated(error)) return
      call check(error, dev(2) < 1.0e-6_wp, "passive crystals do not")
   end subroutine test_frazil_buoyancy

   subroutine eos_wright_reference(eos, tt, ts, rho)
      !! Host density of the water without its crystals, at the reference pressure of `rho_layer`.
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: tt(:, :, :), ts(:, :, :)
      real(wp), intent(out) :: rho(:, :, :)
      integer :: i, j, k
      do k = 1, size(rho, 3)
         do j = 1, size(rho, 2)
            do i = 1, size(rho, 1)
               rho(i, j, k) = eos_density_point(eos, tt(i, j, k), ts(i, j, k), eos%p_ref)
            end do
         end do
      end do
   end subroutine eos_wright_reference

   subroutine test_frazil_restart(error)
      type(error_type), allocatable, intent(out) :: error
      call restart_case(error, cold_nml("channel", .true.))
   end subroutine test_frazil_restart

   subroutine test_frazil_branch(error)
      !! One checkpoint starts both arms of an on/off experiment: a file without crystals resumes with them
      !! at zero, a file with crystals resumes without them.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: a, b
      type(config_t) :: cfg_a, cfg_b
      real(dp) :: t
      real(wp), allocatable :: t_a(:, :, :)
      integer :: arm, step, ierr
      logical :: ok

      do arm = 1, 2
         call make_engine(a, cfg_a, cold_nml("column", arm == 2), ok)
         call check(error, ok, "engine A setup failed")
         if (allocated(error)) return
         t = 0.0_wp
         call advance(a, cfg_a, t, 3, ok)
         call ocean_state_restart_write(a%state, a%grid, a%decomp, FN, t, 3, ierr=ierr)
         ! the restart write has brought the host copies up to date
         if (arm == 2) call check(error, maxval(a%state%multilayer%tracers(a%state%ice_frazil%idx)%c) > 1.0e-9_wp, &
                                  "the checkpoint holds crystals")
         t_a = a%state%multilayer%tracers(a%state%multilayer%idx_temperature)%c
         call finish_engine(a)
         if (allocated(error)) return
         call check(error, ok .and. ierr == OCEAN_STATUS_OK, "checkpoint written")
         if (allocated(error)) return
         call make_engine(b, cfg_b, cold_nml("column", arm == 1), ok, restart_file=FN, t0=t, step0=step)
         call check(error, ok .and. step == 3, "the other arm resumes")
         if (allocated(error)) return
         if (arm == 1) then
            call check(error, maxval(abs(b%state%multilayer%tracers(b%state%ice_frazil%idx)%c)) <= 0.0_wp, &
                       "crystals start at zero")
         else
            call check(error, b%state%ice_frazil%idx == 0 .and. size(b%state%multilayer%tracers) == 2, "no crystal tracer")
         end if
         if (.not. allocated(error)) then
            call check(error, maxval(abs(b%state%multilayer%tracers(b%state%multilayer%idx_temperature)%c - t_a)) <= 0.0_wp, &
                       "both arms start from the same temperature")
         end if
         call advance(b, cfg_b, t, 3, ok)
         if (.not. allocated(error)) call check(error, ok, "and runs on")
         call finish_engine(b)
         call delete_file(FN)
         if (allocated(error)) return
      end do
   end subroutine test_frazil_branch

   subroutine test_island(error)
      !! A land mask with an island inside the basin: the cold start from `[ocean.ice_ic]` seeds wet cells only,
      !! ice never appears on land, and the water and salt ledgers close around it.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      type(closure_t) :: cl
      real(dp) :: t
      logical :: ok
      character(len=:), allocatable :: nml
      integer :: i, j, nland, nbad, ng, nwet

      nml = replace(case_nml("basin"), 'topo_config = "flat"'//new_line('a')//"max_depth = 100.0", 'topo_config = "island"'//new_line('a')//"max_depth = 100.0"//new_line('a')//"slope_scale = 0.2")
      call make_engine(engine, cfg, nml, ok)
      call check(error, ok, "engine setup failed")
      if (allocated(error)) return
      ng = engine%grid%nghost
      call pull_cice(engine)
      nland = 0
      nwet = 0
      nbad = 0
      associate (c => engine%state%ice%cice, hm => engine%state%ice_cgrid%hm)
         do j = ng + 1, ng + engine%grid%ny_phys
            do i = ng + 1, ng + engine%grid%nx_phys
               if (hm(i, j) < 0.5_wp) then
                  nland = nland + 1
                  if (c%aice(i, j) /= 0.0_wp) nbad = nbad + 1
               else
                  nwet = nwet + 1
               end if
           if (hm(i, j) >= 0.5_wp .and. (abs(c%aice(i, j) - 0.9_wp) > 1.0e-12_wp .or. abs(c%vice(i, j) - 0.9_wp) > 1.0e-12_wp)) then
                  nbad = nbad + 1
               end if
            end do
         end do
      end associate
      write (*, '(a,2(1x,i0))') "  island case: land / wet owned cells:", nland, nwet
      call check(error, nland > 0 .and. nwet > 50, "the island exists and most of the basin is wet")
      if (.not. allocated(error)) call check(error, nbad == 0, "cold start: wet cells = IC concentration and thickness, land empty")
      if (allocated(error)) then
         call finish_engine(engine)
         return
      end if
      t = 0.0_wp
      call run_closed(engine, cfg, t, 200, ok, cl, 180.0_wp, 2)
      call check(error, ok, "200 steps around the island ran")
      if (.not. allocated(error)) call report_closure("island (water salt heat | ocean heat salt)", cl)
      if (.not. allocated(error)) call check(error, cl%finite, "finite, no error bit")
      if (.not. allocated(error)) call check(error, cl%water < 1.0e-9_wp .and. cl%salt < 1.0e-9_wp, "water and salt close")
      call pull_cice(engine)
      nbad = 0
      associate (c => engine%state%ice%cice, hm => engine%state%ice_cgrid%hm)
         do j = ng + 1, ng + engine%grid%ny_phys
            do i = ng + 1, ng + engine%grid%nx_phys
               if (hm(i, j) < 0.5_wp .and. c%aice(i, j) /= 0.0_wp) nbad = nbad + 1
            end do
         end do
      end associate
      if (.not. allocated(error)) call check(error, nbad == 0, "no ice on land after the run")
      call finish_engine(engine)
   end subroutine test_island

   subroutine test_wind_handoff(error)
      !! The ocean's wind stress after the hand-off: an ICE-FREE basin passes the wind through unchanged; an ice-covered one
      !! gets `(1 - a) tau_a - strocn` face by face (`a` the face concentration of the solver): the momentum
      !! identity of the ice + ocean pair against the atmosphere.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg
      character(len=:), allocatable :: nml
      real(wp) :: dmax, dx, dy, expect
      real(dp) :: t
      logical :: ok
      integer :: i, j, ng

      nml = replace(case_nml("basin"), 'conc_config = "uniform"'//new_line('a')//"h_ice = 1.0"//new_line('a')//"conc = 0.9", &
                    'conc_config = "zero"'//new_line('a')//"h_ice = 1.0"//new_line('a')//"conc = 0.0")
      call make_engine(ea, cfg, nml, ok)
      call check(error, ok, "ice-free engine setup failed")
      if (allocated(error)) return
      t = 0.0_wp
      call advance(ea, cfg, t, 3, ok)
      call check(error, ok, "3 ice-free steps")
      if (.not. allocated(error)) then
         !$acc update self(ea%state%surface_stress%tau_x, ea%state%surface_stress%tau_y)
         ng = ea%grid%nghost
         dx = 0.0_wp
         dy = 0.0_wp
         do j = ng + 2, ng + ea%grid%ny_phys - 1
            do i = ng + 2, ng + ea%grid%nx_phys - 1
               dx = max(dx, abs(ea%state%surface_stress%tau_x(i, j) - 0.1_wp))
               dy = max(dy, abs(ea%state%surface_stress%tau_y(i, j) - 0.03_wp))
            end do
         end do
         call check(error, dx <= 1.0e-12_wp .and. dy <= 1.0e-12_wp, "ice-free: the open ocean gets the wind unchanged")
      end if
      call finish_engine(ea)
      if (allocated(error)) return

      call make_engine(eb, cfg, case_nml("basin"), ok)
      call check(error, ok, "ice-covered engine setup failed")
      if (allocated(error)) return
      t = 0.0_wp
      call advance(eb, cfg, t, 3, ok)
      call check(error, ok, "3 ice-covered steps")
      if (.not. allocated(error)) then
         !$acc update self(eb%state%surface_stress%tau_x, eb%state%ice%tau_a_x, eb%state%ice%dync%w%strocnxE)
         !$acc update self(eb%state%ice%dync%w%aiE, eb%state%metrics%wet_u)
         ng = eb%grid%nghost
         dmax = 0.0_wp
         do j = ng + 1, ng + eb%grid%ny_phys
            do i = ng + 2, ng + eb%grid%nx_phys
               expect = ((1.0_wp - eb%state%ice%dync%w%aiE(i - 1, j))*eb%state%ice%tau_a_x(i, j) &
                         - eb%state%ice%dync%w%strocnxE(i - 1, j))*eb%state%metrics%wet_u(i, j)
               dmax = max(dmax, abs(eb%state%surface_stress%tau_x(i, j) - expect))
            end do
         end do
         call check(error, dmax <= 1.0e-12_wp, "covered: tau_ocean = (1 - a) tau_a - strocn at every face")
         if (allocated(error)) goto 900
         call check(error, maxval(abs(eb%state%ice%dync%w%strocnxE)) > 0.0_wp, "and the ice does exert a stress")
      end if
900   continue
      call finish_engine(eb)
   end subroutine test_wind_handoff

   function sis2_nml(ncat) result(nml)
      integer, intent(in) :: ncat
      character(len=:), allocatable :: nml
      character(len=8) :: sn

      write (sn, "(i0)") ncat
  nml = replace(case_nml("column"), 'scheme = "cice"'//new_line('a')//"ncat = 5"//new_line('a')//"nilyr = 4"//new_line('a')//"hfreeze = 10.0"//new_line('a')//"dynamics = true"//new_line('a')//"transport = true", &
                    "ncat = "//trim(sn)//new_line('a')//"nk_ice = 2")
      nml = replace(nml, "[ocean.ice_atm]"//new_line('a')// &
                    "uni_tas = 250.0"//new_line('a')// &
                    "uni_rlds = 150.0"//new_line('a')// &
                    "uni_uas = 3.0"//new_line('a')// &
                    "uni_vas = 0.0"//new_line('a'), "")
      nml = replace(nml, "[ocean.ice_thermo]"//new_line('a')// &
                    "update_ocn_f = true"//new_line('a'), "")
      nml = replace(nml, "[ocean.ice_dyn]"//new_line('a')// &
                    'advection = "upwind"'//new_line('a')// &
                    "ndte = 40"//new_line('a'), "")
   end function sis2_nml

   subroutine write_sis2_file(ncat, ok, mass)
      !! A SIS2-scheme run with ice, a few steps, a checkpoint in `FN`; `mass` = its ice + snow mass [kg].
      integer, intent(in) :: ncat
      logical, intent(out) :: ok
      real(wp), intent(out) :: mass
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      real(dp) :: t
      integer :: ierr, i, j, c, ng

      mass = 0.0_wp
      call make_engine(e, cfg, sis2_nml(ncat), ok)
      if (.not. ok) return
      t = 0.0_wp
      call advance(e, cfg, t, 4, ok)
      if (.not. ok) return
      call ocean_state_restart_write(e%state, e%grid, e%decomp, FN, t, 4, ierr=ierr)
      ok = ierr == OCEAN_STATUS_OK
      !$acc update self(e%state%ice%part_size, e%state%ice%m_ice, e%state%ice%m_snow)
      ng = e%grid%nghost
      do c = 1, ncat
         do j = ng + 1, ng + e%grid%ny_phys
            do i = ng + 1, ng + e%grid%nx_phys
               mass = mass + e%state%metrics%areaT(i, j)*e%state%ice%part_size(i, j, c)* &
                      (e%state%ice%m_ice(i, j, c) + e%state%ice%m_snow(i, j, c))
            end do
         end do
      end do
      call finish_engine(e)
   end subroutine write_sis2_file

   subroutine test_sis2_conversion(error)
      !! A checkpoint written by the SIS2 scheme starts the new scheme: converted once (mass conserved), then the run proceeds.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      real(wp) :: m_sis2, m_new
      real(dp) :: t
      real(dp) :: t0
      integer :: i, j, ng, step0
      logical :: ok

      call write_sis2_file(5, ok, m_sis2)
      call check(error, ok, "the SIS2 checkpoint was written")
      if (allocated(error)) return
      call make_engine(e, cfg, case_nml("column"), ok, restart_file=FN, t0=t0, step0=step0)
      call check(error, ok, "the new scheme starts from the SIS2 checkpoint")
      if (allocated(error)) return
      call pull_cice(e)
      ng = e%grid%nghost
      m_new = 0.0_wp
      do j = ng + 1, ng + e%grid%ny_phys
         do i = ng + 1, ng + e%grid%nx_phys
            m_new = m_new + e%state%metrics%areaT(i, j)*(e%state%ice%cice%p%c%rhoi*e%state%ice%cice%vice(i, j) &
                                                         + e%state%ice%cice%p%c%rhos*e%state%ice%cice%vsno(i, j))
         end do
      end do
      write (*, '(a,2(1x,es14.6),a,es10.2)') "  SIS2 -> CICE ice+snow mass [kg] in / out:", m_sis2, m_new, "  rel", &
         abs(m_new - m_sis2)/m_sis2
      call check(error, m_sis2 > 0.0_wp .and. abs(m_new - m_sis2) <= 1.0e-6_wp*m_sis2, "mass conserved by the conversion")
      if (.not. allocated(error)) then
         t = t0
         call advance(e, cfg, t, 10, ok)
         call check(error, ok, "the converted run proceeds")
      end if
      call finish_engine(e)
      call delete_file(FN)
   end subroutine test_sis2_conversion

   subroutine test_sis2_wrong_ncat(error)
      !! A SIS2 file written with another category count than the input is refused, not converted.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      real(wp) :: m
      real(dp) :: t0
      integer :: step0
      logical :: ok

      call write_sis2_file(3, ok, m)
      call check(error, ok, "the 3-category SIS2 checkpoint was written")
      if (allocated(error)) return
      call make_engine(e, cfg, case_nml("column"), ok, restart_file=FN, t0=t0, step0=step0)
      call check(error,.not. ok, "a different category count is refused")
      call delete_file(FN)
   end subroutine test_sis2_wrong_ncat

   subroutine take_snapshot(engine, snap)
      type(ocean_engine_t), intent(inout), target :: engine
      type(snapshot_t), intent(inout) :: snap
      type(restart_registry_t) :: reg
      integer :: e

      call ocean_state_build_restart_registry(engine%state, engine%grid, reg)
      snap%n = 0
      do e = 1, reg%n
         associate (en => reg%entries(e))
            if (en%device_mapped .and. en%rank == 2) then
               !$acc update self(en%p2)
            else if (en%device_mapped .and. en%rank == 3) then
               !$acc update self(en%p3)
            end if
            if (snap%n >= MAXF) error stop "test_cice_engine: raise MAXF"
            snap%n = snap%n + 1
            snap%f(snap%n)%tag = en%tag
            select case (en%rank)
            case (0)
               snap%f(snap%n)%a = reshape([en%p0], [1, 1, 1])
            case (2)
               snap%f(snap%n)%a = reshape(en%p2, [size(en%p2, 1), size(en%p2, 2), 1])
            case default
               snap%f(snap%n)%a = en%p3
            end select
         end associate
      end do
   end subroutine take_snapshot

   subroutine compare(error, sa, sb, when, n_new)
      type(error_type), allocatable, intent(out) :: error
      type(snapshot_t), intent(in) :: sa, sb
      character(len=*), intent(in) :: when
      integer, intent(out) :: n_new
      integer :: e, i, j, k, nbad, nb
      character(len=:), allocatable :: msg

      n_new = 0
      nbad = 0
      msg = ""
      call check(error, sa%n == sb%n, "registry field count differs "//when)
      if (allocated(error)) return
      do e = 1, sa%n
         if (sa%f(e)%tag /= sb%f(e)%tag) then
            call check(error, .false., "registry field order differs: "//trim(sa%f(e)%tag))
            return
         end if
         if (index(sa%f(e)%tag, "ice_avg_") == 1 .or. index(sa%f(e)%tag, "ice_strocnT") == 1 .or. &
             index(sa%f(e)%tag, "ice_aicen") == 1 .or. index(sa%f(e)%tag, "ice_qicen") == 1 .or. &
             index(sa%f(e)%tag, "ice_dync") == 1) n_new = n_new + 1
         if (any(shape(sa%f(e)%a) /= shape(sb%f(e)%a))) then
            nbad = nbad + 1
            msg = msg//" "//trim(sa%f(e)%tag)//"(shape)"
            cycle
         end if
         nb = 0
         do k = 1, size(sa%f(e)%a, 3)
            do j = 1, size(sa%f(e)%a, 2)
               do i = 1, size(sa%f(e)%a, 1)
                  if (transfer(sa%f(e)%a(i, j, k), 0_int64) /= transfer(sb%f(e)%a(i, j, k), 0_int64)) then
                     if (nb == 0) write (*, '(a,a,3(1x,i0),a,es24.16,a,es24.16)') when//": ", &
                        trim(sa%f(e)%tag)//" first at", i, j, k, ": ", sa%f(e)%a(i, j, k), " vs ", &
                        sb%f(e)%a(i, j, k)
                     nb = nb + 1
                  end if
               end do
            end do
         end do
         if (nb > 0) then
            nbad = nbad + 1
            msg = msg//" "//trim(sa%f(e)%tag)
         end if
      end do
      call check(error, nbad == 0, "fields differ "//when//":"//msg)
   end subroutine compare

   subroutine test_restart(error)
      type(error_type), allocatable, intent(out) :: error
      call restart_case(error, case_nml("channel"))
   end subroutine test_restart

   subroutine test_remap_restart(error)
      type(error_type), allocatable, intent(out) :: error
      call restart_case(error, replace(case_nml("channel"), 'advection = "upwind"', 'advection = "remap"'))
   end subroutine test_remap_restart

   subroutine restart_case(error, nml)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: nml
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg_a, cfg_b
      type(snapshot_t) :: sa, sb, sa0, sb0
      real(wp) :: umax
      real(dp) :: t_b
      real(dp) :: t_a
      integer :: step_b, ierr, nw, na, n_new
      logical :: ok

      nw = 5          ! odd: the checkpoint falls inside a thermodynamics window (ratio 2)
      na = 4
      call make_engine(ea, cfg_a, nml, ok)
      call check(error, ok, "engine A setup failed")
      if (allocated(error)) return
      t_a = 0.0_wp
      call advance(ea, cfg_a, t_a, nw, ok)
      call check(error, ok, "engine A failed before the checkpoint")
      if (allocated(error)) return
      call ocean_state_restart_write(ea%state, ea%grid, ea%decomp, FN, t_a, nw, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "checkpoint write failed")
      if (allocated(error)) return
      ! a file written BEFORE the `ice_remap_*` scalars were dropped from the registry still carries them: the resume
      ! must ignore the present-but-unregistered tags
      call add_old_remap_tags(FN, ok)
      call check(error, ok, "the old-format tags were appended to the checkpoint")
      if (allocated(error)) return
      call take_snapshot(ea, sa0)
      call advance(ea, cfg_a, t_a, na, ok)
      call check(error, ok, "engine A failed after the checkpoint")
      if (allocated(error)) return
      call take_snapshot(ea, sa)
      !$acc update self(ea%state%ice%u_ice)
      umax = maxval(abs(ea%state%ice%u_ice))
      call finish_engine(ea)
      call check(error, umax > 1.0e-7_wp, "the ice moves in the restart case")
      if (allocated(error)) return

      call make_engine(eb, cfg_b, nml, ok, restart_file=FN, t0=t_b, step0=step_b)
      call check(error, ok, "engine B (warm restart) setup failed")
      if (allocated(error)) return
      call check(error, step_b == nw .and. eb%warm_restart, "warm restart taken at the written step")
      if (allocated(error)) return
      call take_snapshot(eb, sb0)
      call compare(error, sa0, sb0, "at the resume point", n_new)
      if (allocated(error)) then
         call finish_engine(eb)
         return
      end if
      call check(error, n_new >= 15, "the CICE-port tags (state, averager, stress, dynamics) are in the comparison")
      if (allocated(error)) return
      call advance(eb, cfg_b, t_b, na, ok)
      call check(error, ok, "engine B failed after the restart")
      if (allocated(error)) return
      call take_snapshot(eb, sb)
      call finish_engine(eb)
      call delete_file(FN)
      call compare(error, sa, sb, "after the resumed steps", n_new)
   end subroutine restart_case

   subroutine test_consumers(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(dp) :: t
      logical :: ok
      integer :: i, j
      real(wp) :: dmax

      call make_engine(engine, cfg, case_nml("basin"), ok)
      call check(error, ok, "engine setup failed")
      if (allocated(error)) return
      t = 0.0_wp
      call advance(engine, cfg, t, 20, ok)
      call check(error, ok, "20 steps ran")
      if (allocated(error)) return
      call pull_cice(engine)
      dmax = 0.0_wp
      associate (c => engine%state%ice%cice, s => engine%state%ice)
         do j = 1, c%ny
            do i = 1, c%nx
               dmax = max(dmax, abs(c%aice(i, j) - s%aice(i, j)), abs(c%vice(i, j) - s%vice(i, j)), &
                          abs(c%vsno(i, j) - s%vsno(i, j)), abs(c%aice0(i, j) - s%aice0(i, j)))
            end do
         end do
         call check(error, dmax == 0.0_wp, "the scheme-neutral aggregates are the new state's, bitwise")
         if (allocated(error)) goto 900
         call check(error, maxval(s%aice) > 0.5_wp, "and carry ice")
      end associate
900   continue
      call finish_engine(engine)
   end subroutine test_consumers

   function replace(s, a, b) result(r)
      character(len=*), intent(in) :: s, a, b
      character(len=:), allocatable :: r
      integer :: p
      p = index(s, a)
      if (p == 0) error stop "test_cice_engine: replace(): needle not found in the case text: "//a
      r = s(1:p - 1)//b//s(p + len(a):)
   end function replace

   subroutine delete_file(fn_)
      character(len=*), intent(in) :: fn_
      integer :: u, stat
      open (newunit=u, file=fn_, status="old", iostat=stat)
      if (stat == 0) close (u, status="delete")
   end subroutine delete_file

   subroutine add_old_remap_tags(fn, ok)
      !! Append the two scalar tags of the pre-change checkpoint format (`ice_remap_n_clip`, `ice_remap_clip_area`).
      character(len=*), intent(in) :: fn
      logical, intent(out) :: ok
      integer :: nc, vid, st

      ok = .false.
      st = nf90_open(fn, nf90_write, nc)
      if (st /= nf90_noerr) return
      st = nf90_redef(nc)
      if (st == nf90_noerr) st = nf90_def_var(nc, "ice_remap_n_clip", nf90_double, vid)
      if (st == nf90_noerr) st = nf90_def_var(nc, "ice_remap_clip_area", nf90_double, vid)
      if (st == nf90_noerr) st = nf90_enddef(nc)
      if (st == nf90_noerr) st = nf90_put_var(nc, vid, 1.5e-3_wp)
      ok = st == nf90_noerr
      st = nf90_close(nc)
   end subroutine add_old_remap_tags

end module test_cice_engine
