!! Unit tests for configuration reading (TOML) and the validation gates behind it
module test_config
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, DEG2RAD
   use rdb_config, only: config_t, read_config, read_config_from_toml_string, &
                         resolve_bt_halo, bt_halo_auto_exclusion, &
                         BT_HALO_AUTO_SENTINEL, BT_HALO_AUTO_WIDTH, BT_HALO_AUTO_MIN_NINNER, BT_HALO_AUTO_LADDER, &
                         diag_density_levels_ok, diag_requests_z, MAX_OCEAN_DIAG_Z_LEVELS, &
                         ice_hlim_count, ice_hlim_spec_is_valid, MAX_ICE_HLIM_VALS, &
                         validate_config, atm_forcing_prereq_code, &
                         ATM_PREREQ_OK, ATM_PREREQ_START_DATE, ATM_PREREQ_COMPONENTS, &
                         ATM_PREREQ_CARTESIAN, ATM_PREREQ_FILELIST, ATM_PREREQ_SW_SOURCE, &
                         ATM_PREREQ_DATAOVR, ATM_PREREQ_BULK_FLUX, ATM_PREREQ_N_ITER, &
                         ATM_PREREQ_ORB_YEAR
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_CONFIG_VALIDATE, OCEAN_STATUS_ERR_CONFIG_PARSE
   use rdb_test_clock, only: wall_seconds
   implicit none
   private

   public :: collect_config_tests

   character(len=*), parameter :: NL = new_line('a')
   character(len=*), parameter :: SIM_GRID = &
                                  "[sim]"//NL//"sim_type = 'ocean'"//NL// &
                                  "[grid]"//NL//"nx = 24"//NL//"ny = 16"//NL//"nghost = 3"//NL// &
                                  "dx = 20000.0"//NL//"dy = 20000.0"//NL
      !! The minimal 24x16 Cartesian ocean header most validation tests start from.

contains

   subroutine portable_sleep(seconds)
      !! Portable sleep using the wall clock (works on gfortran + nvhpc)
      integer, intent(in) :: seconds
      real(wp) :: count_start, count_end

      count_start = wall_seconds()
      do
         count_end = wall_seconds()
         if ((count_end - count_start) >= real(seconds, wp)) exit
      end do
   end subroutine portable_sleep

   subroutine wait_for_file(filename)
      !! Wait until file is visible and readable (parallel FS flush delay)
      character(len=*), intent(in) :: filename
      logical :: exists
      integer :: i, sz

      call portable_sleep(1)

      do i = 1, 100
         inquire (file=filename, exist=exists, size=sz)
         if (exists .and. sz > 0) return
         call portable_sleep(1)
      end do
   end subroutine wait_for_file

   subroutine collect_config_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("defaults", test_defaults), &
                  new_unittest("read_grid_table", test_read_grid), &
                  new_unittest("read_all_tables", test_read_all), &
                  new_unittest("missing_file_keeps_defaults", test_missing_file), &
                  new_unittest("read_ocean_subnmls", test_read_ocean_subnmls), &
                  new_unittest("ocean_diag_dt_out_time_unit", test_ocean_diag_time_unit), &
                  new_unittest("cartesian_degrees_extent", test_cartesian_degrees), &
                  new_unittest("post_parse_cascade_refusals", test_post_parse_refusals), &
                  new_unittest("cartesian_meters_default_bitident", test_cartesian_meters_default), &
                  new_unittest("bt_halo_default_is_auto_sentinel", test_bt_halo_default_sentinel), &
                  new_unittest("resolve_bt_halo", test_resolve_bt_halo), &
                  new_unittest("bt_halo_auto_exclusion", test_bt_halo_auto_exclusion), &
                  new_unittest("chapman_bt_halo_refused", test_chapman_bt_halo_refused), &
                  new_unittest("kshear_load_balance_combos_refused", test_kshear_load_balance_refused), &
                  new_unittest("tidal_edge_bt_halo_refused", test_tidal_edge_bt_halo_refused), &
                  new_unittest("periodic_y_needs_uniform_grid", test_periodic_y_needs_uniform_grid), &
                  new_unittest("diag_requests_z", test_diag_requests_z), &
                  new_unittest("diag_density_requires_rho_levels", test_diag_density_requires_rho_levels), &
                  new_unittest("ice_hlim_count_leading_run", test_ice_hlim_count_leading_run), &
                  new_unittest("ice_hlim_spec_validity", test_ice_hlim_spec_validity), &
                  new_unittest("deep_column_accepted", test_deep_column_accepted), &
                  new_unittest("pv_weno_nghost_gate_radius_plus_one", test_pv_weno_nghost_gate), &
                  new_unittest("implicit_drag_hbbl_needs_effective_glue", test_glue_hbbl_gate), &
                  new_unittest("meke_ku_visc_guards", test_meke_ku_visc_guards), &
                  new_unittest("varmix_res_fn_power_must_be_positive", test_varmix_resfn_power), &
                  new_unittest("angstrom_floor_refused_with_windowed_advect", test_angstrom_window_gate), &
                  new_unittest("calendar_names_fit_and_validate", test_calendar_names), &
                  new_unittest("roquet_rho_insitu_pgf_accepted", test_roquet_rho_insitu_pgf_accepted), &
                  new_unittest("atm_forcing_prereq_codes", test_atm_forcing_prereq_codes), &
                  new_unittest("atm_forcing_wired_accepted", test_atm_forcing_wired_accepted), &
                  new_unittest("inhalo_march_refusals", test_inhalo_march_refusals), &
                  new_unittest("first_direction", test_first_direction), &
                  new_unittest("rk3_envelope", test_rk3_envelope), &
                  new_unittest("ab3_envelope", test_ab3_envelope), &
                  new_unittest("freshwater_mass_envelope", test_freshwater_mass_envelope) &
                  ]
   end subroutine collect_config_tests

   subroutine test_deep_column_accepted(error)
      !! No kernel sizes per-thread scratch by a compile-time layer bound, so
      !! `validate_config` sets no ceiling on `nz`: 400 layers validate.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr

      ierr = -999
      call read_config_from_toml_string(SIM_GRID//"[nonhydrostatic]"//NL//"nz_layers = 400"//NL, &
                                        cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK .and. cfg%nz_layers == 400, &
                 "deep column: the input must read with nz_layers = 400")
      if (allocated(error)) return
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "deep column: validate_config must accept nz = 400")
   end subroutine test_deep_column_accepted

   subroutine test_pv_weno_nghost_gate(error)
      !! `validate_config` asks the WENO PV face interpolation for a halo of
      !! its stencil radius + 1 (`pv_adv_required_nghost`): at nghost =
      !! radius a decomposed run is not bit-identical to one rank (compat
      !! matrix row `decomp_weno_pv`, closed by this gate).  weno7 (radius 4)
      !! is refused at nghost = 4 and accepted at 5; weno5 (radius 3) is
      !! refused at 3 and accepted at 4.
      type(error_type), allocatable, intent(out) :: error
      integer :: ierr

      ierr = validate_pv(4, "weno7")
      call check(error, ierr == OCEAN_STATUS_ERR_CONFIG_VALIDATE, &
                 "weno7 at nghost = 4 must be refused (needs radius + 1 = 5)")
      if (allocated(error)) return
      ierr = validate_pv(5, "weno7")
      call check(error, ierr == OCEAN_STATUS_OK, "weno7 at nghost = 5 must be accepted")
      if (allocated(error)) return
      ierr = validate_pv(3, "weno5")
      call check(error, ierr == OCEAN_STATUS_ERR_CONFIG_VALIDATE, &
                 "weno5 at nghost = 3 must be refused (needs radius + 1 = 4)")
      if (allocated(error)) return
      ierr = validate_pv(4, "weno5")
      call check(error, ierr == OCEAN_STATUS_OK, "weno5 at nghost = 4 must be accepted")
   end subroutine test_pv_weno_nghost_gate

   subroutine test_glue_hbbl_gate(error)
      !! `implicit_drag` + HBBL-distributed drag (`hbbl > 0`) is accepted only
      !! while the BBL glue is EFFECTIVE (`bbl_glue_is_effective`): a
      !! requested glue that setup turns off -- linear drag with
      !! `bg_vel = 0`, or `cd = 0` -- would otherwise run the unsupported
      !! fold + band.  Accepted with quadratic `cd > 0`; refused with
      !! linear `bg_vel = 0` and with quadratic `cd = 0`.
      type(error_type), allocatable, intent(out) :: error
      integer :: ierr

      ierr = validate_glue("form = 'quadratic'"//NL//"cd = 3.0e-3"//NL//"hbbl = 10.0")
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "implicit_drag + hbbl > 0 + effective glue (quadratic cd > 0) must be accepted")
      if (allocated(error)) return
      ierr = validate_glue("form = 'linear'"//NL//"r = 3.0e-4"//NL//"bg_vel = 0.0"//NL//"hbbl = 10.0")
      call check(error, ierr == OCEAN_STATUS_ERR_CONFIG_VALIDATE, &
                 "glue with linear bg_vel = 0 is turned off by setup: hbbl > 0 must be refused")
      if (allocated(error)) return
      ierr = validate_glue("form = 'quadratic'"//NL//"cd = 0.0"//NL//"hbbl = 10.0")
      call check(error, ierr == OCEAN_STATUS_ERR_CONFIG_VALIDATE, &
                 "glue with cd = 0 is turned off by setup: hbbl > 0 must be refused")
   end subroutine test_glue_hbbl_gate

   subroutine test_meke_ku_visc_guards(error)
      !! `[ocean.meke] ku_visc_coeff` (MOM6 `MEKE_VISCOSITY_COEFF_KU`) is accepted with MEKE on and
      !! a per-face harmonic viscosity (`smagorinsky`, or a face floor under `lateral_closure =
      !! 'none'`: OM3 uses `kh_sin_lat`, which needs a spherical grid, so this uses the live
      !! floor).  Refused when negative (that would be unguarded backscatter), with MEKE off, and
      !! with no face-viscosity path (it would be inert).
      type(error_type), allocatable, intent(out) :: error
      integer :: ierr
      character(len=*), parameter :: SMAG = "lateral_closure = 'smagorinsky'"

      ierr = validate_meke_ku("1.0", "true", SMAG)
      call check(error, ierr == OCEAN_STATUS_OK, "ku_visc_coeff > 0 with MEKE + Smagorinsky must be accepted")
      if (allocated(error)) return
      ierr = validate_meke_ku("1.0", "true", "lateral_closure = 'none'"//NL//"kh_vel_scale_live = 0.01")
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "ku_visc_coeff > 0 with only a live face floor (no closure) must be accepted")
      if (allocated(error)) return
      ierr = validate_meke_ku("-1.0", "true", SMAG)
      call check(error, ierr == OCEAN_STATUS_ERR_CONFIG_VALIDATE, "ku_visc_coeff < 0 must be refused")
      if (allocated(error)) return
      ierr = validate_meke_ku("1.0", "false", SMAG)
      call check(error, ierr == OCEAN_STATUS_ERR_CONFIG_VALIDATE, "ku_visc_coeff > 0 with MEKE off must be refused")
      if (allocated(error)) return
      ierr = validate_meke_ku("1.0", "true", "lateral_closure = 'none'")
      call check(error, ierr == OCEAN_STATUS_ERR_CONFIG_VALIDATE, &
                 "ku_visc_coeff > 0 with no per-face harmonic viscosity must be refused")
   end subroutine test_meke_ku_visc_guards

   subroutine test_varmix_resfn_power(error)
      !! `kh_res_fn_power` is the integer resolution-function power p; p < 1 is
      !! refused by `validate_config`, the default p = 2 is accepted.
      type(error_type), allocatable, intent(out) :: error
      integer :: ierr

      ierr = validate_resfn_power(0)
      call check(error, ierr == OCEAN_STATUS_ERR_CONFIG_VALIDATE, &
                 "kh_res_fn_power = 0 must be refused")
      if (allocated(error)) return
      ierr = validate_resfn_power(3)
      call check(error, ierr == OCEAN_STATUS_OK, "kh_res_fn_power = 3 must be accepted")
   end subroutine test_varmix_resfn_power

   subroutine test_angstrom_window_gate(error)
      !! The injecting Angstrom floor with a windowed tracer drain
      !! (`dt_tracer_advect_ratio > 1`) is refused (not yet supported); the
      !! same floor at ratio 1, and the conservative floor at ratio 2, pass.
      type(error_type), allocatable, intent(out) :: error
      integer :: ierr

      ierr = validate_angstrom(2, "false")
      call check(error, ierr == OCEAN_STATUS_ERR_CONFIG_VALIDATE, &
                 "injecting angstrom_h + dt_tracer_advect_ratio = 2 must be refused")
      if (allocated(error)) return
      ierr = validate_angstrom(1, "false")
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "injecting angstrom_h + dt_tracer_advect_ratio = 1 must be accepted")
      if (allocated(error)) return
      ierr = validate_angstrom(2, "true")
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "conservative_floor + dt_tracer_advect_ratio = 2 must be accepted")
   end subroutine test_angstrom_window_gate

   function validate_angstrom(ratio, cons) result(ierr)
      !! `validate_config` status of a minimal Lagrangian ocean input with
      !! an Angstrom floor, the given window ratio and `conservative_floor`.
      integer, intent(in) :: ratio
      character(len=*), intent(in) :: cons
      integer :: ierr
      type(config_t) :: cfg
      character(len=8) :: sr

      write (sr, '(i0)') ratio
      ierr = -999
      call read_config_from_toml_string( &
         SIM_GRID// &
         "[vcoord]"//NL//"vcoord_type = 'lagrangian'"//NL// &
         "[ocean.isopycnal]"//NL//"angstrom_h = 1.0e-3"//NL// &
         "conservative_floor = "//cons//NL// &
         "[ocean.vmix]"//NL//"dt_tracer_advect_ratio = "//trim(sr)//NL, &
         cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr=ierr)
   end function validate_angstrom

   function validate_resfn_power(p) result(ierr)
      !! `validate_config` status of a minimal ocean input with the given
      !! VarMix resolution-function power.
      integer, intent(in) :: p
      integer :: ierr
      type(config_t) :: cfg
      character(len=8) :: sp

      write (sp, '(i0)') p
      ierr = -999
      call read_config_from_toml_string( &
         SIM_GRID// &
         "[ocean.varmix]"//NL//"kh_res_fn_power = "//trim(sp)//NL, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr=ierr)
   end function validate_resfn_power

   function validate_glue(bdrag) result(ierr)
      !! `validate_config` status of a minimal ocean input with
      !! `implicit_drag` + `hvel_mom6` + `bbl_glue` and the given bottom drag.
      character(len=*), intent(in) :: bdrag
      integer :: ierr
      type(config_t) :: cfg

      ierr = -999
      call read_config_from_toml_string( &
         SIM_GRID// &
         "[ocean.vdiff]"//NL//"implicit_drag = true"//NL//"hvel_mom6 = true"//NL// &
         "bbl_glue = true"//NL// &
         "[ocean.bdrag]"//NL//bdrag//NL, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr=ierr)
   end function validate_glue

   function validate_meke_ku(coeff, meke_on, hvisc) result(ierr)
      !! `validate_config` status of a minimal GM input with `[ocean.meke] ku_visc_coeff = coeff`,
      !! `enable = meke_on` and the given `[ocean.hvisc]` lines.
      character(len=*), intent(in) :: coeff, meke_on, hvisc
      integer :: ierr
      type(config_t) :: cfg

      ierr = -999
      call read_config_from_toml_string( &
         SIM_GRID// &
         "[ocean.hvisc]"//NL//"nu_h = 200.0"//NL//hvisc//NL// &
         "[ocean.slopes]"//NL//"enable = true"//NL// &
         "[ocean.gm]"//NL//"enable = true"//NL//"khth = 500.0"//NL// &
         "[ocean.meke]"//NL//"enable = "//meke_on//NL//"ku_visc_coeff = "//coeff//NL, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr=ierr)
   end function validate_meke_ku

   function validate_pv(nghost, scheme) result(ierr)
      !! `validate_config` status of a minimal ocean input on the Sadourny
      !! enstrophy path with the given PV scheme and halo.
      integer, intent(in) :: nghost
      character(len=*), intent(in) :: scheme
      integer :: ierr
      type(config_t) :: cfg
      character(len=8) :: sng

      write (sng, '(i0)') nghost
      ierr = -999
      call read_config_from_toml_string( &
         "[sim]"//NL//"sim_type = 'ocean'"//NL// &
         "[grid]"//NL//"nx = 24"//NL//"ny = 16"//NL//"nghost = "//trim(sng)//NL// &
         "dx = 20000.0"//NL//"dy = 20000.0"//NL// &
         "[ocean.coriolis]"//NL//"form = 'sadourny'"//NL// &
         "pv_adv_scheme = '"//scheme//"'"//NL, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr=ierr)
   end function validate_pv

   subroutine test_cartesian_degrees(error)
      !! MOM6-style Cartesian sizing: len_lon/len_lat in degrees over nx/ny
      !! cells derive uniform dx/dy in metres via the arc-length formula
      !! (dx = rad_earth·len·π/180/n, no cos(lat)).  Mirrors the MOM6
      !! double_gyre: 22°×20° over 300×300 ⇒ dx≈8163.3, dy≈7421.1 m.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      real(wp) :: dx_exp, dy_exp

      call read_config_from_toml_string( &
         "[sim]"//NL// &
         '   sim_type = "ocean"'//NL// &
         "[grid]"//NL// &
         "   nx = 300"//NL// &
         "   ny = 300"//NL// &
         "[ocean.grid]"//NL// &
         '   grid_config = "cartesian"'//NL// &
         '   axis_units = "degrees"'//NL// &
         "   len_lon = 22.0"//NL// &
         "   len_lat = 20.0"//NL, cfg)

      ! rad_earth defaults to 6.378e6 (MOM6); dx = rad_earth·len·DEG2RAD/n.
      dx_exp = 6.378e6_wp*22.0_wp*DEG2RAD/300.0_wp
      dy_exp = 6.378e6_wp*20.0_wp*DEG2RAD/300.0_wp
      call check(error, abs(cfg%dx - dx_exp) < 1.0e-6_wp, &
                 "cartesian degrees: dx should be "//" derived from len_lon")
      if (allocated(error)) return
      call check(error, abs(cfg%dy - dy_exp) < 1.0e-6_wp, &
                 "cartesian degrees: dy should be derived from len_lat")
      if (allocated(error)) return
      ! Sanity: the concrete MOM6 double_gyre numbers.
      call check(error, abs(cfg%dx - 8163.26_wp) < 0.1_wp, "dx ~ 8163.3 m")
      if (allocated(error)) return
      call check(error, abs(cfg%dy - 7421.14_wp) < 0.1_wp, "dy ~ 7421.1 m")
   end subroutine test_cartesian_degrees

   subroutine test_post_parse_refusals(error)
      !! A bad `time_unit` and a misused `len_lon`/`len_lat` are REFUSED at read time
      !! (`OCEAN_STATUS_ERR_CONFIG_PARSE`) by the post-parse cascades, not logged and carried on with.
      !! The parser accepts these inputs (`time_unit` is a free string up to 8 characters), so the
      !! refusal under test is the cascade's own.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr
      character(len=*), parameter :: GRID = "[grid]"//NL//"   nx = 30"//NL//"   ny = 30"//NL
      character(len=*), parameter :: OG = "[ocean.grid]"//NL//'   grid_config = "cartesian"'//NL

      call read_config_from_toml_string("[time]"//NL//'   time_unit = "wk"'//NL//"   t_end = 3.0"//NL, cfg, ierr=ierr)
      call check(error, ierr, OCEAN_STATUS_ERR_CONFIG_PARSE, "invalid time_unit is refused")
      if (allocated(error)) return
      call read_config_from_toml_string("[time]"//NL//'   time_unit = "day"'//NL//"   t_end = 3.0"//NL, cfg, ierr=ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "valid time_unit accepted")
      if (allocated(error)) return
      call check(error, abs(cfg%t_end - 3.0_wp*86400.0_wp) < 1.0e-9_wp, "t_end converted to seconds")
      if (allocated(error)) return
      ! only one of the two extents set
      call read_config_from_toml_string(GRID//OG//"   len_lon = 10.0"//NL, cfg, ierr=ierr)
      call check(error, ierr, OCEAN_STATUS_ERR_CONFIG_PARSE, "len_lon without len_lat is refused")
      if (allocated(error)) return
      ! extents on a non-cartesian grid
      call read_config_from_toml_string(GRID//"[ocean.grid]"//NL//'   grid_config = "spherical"'//NL// &
                                        "   len_lon = 10.0"//NL//"   len_lat = 10.0"//NL, cfg, ierr=ierr)
      call check(error, ierr, OCEAN_STATUS_ERR_CONFIG_PARSE, "len_lon/len_lat on a spherical grid is refused")
      if (allocated(error)) return
   end subroutine test_post_parse_refusals

   subroutine test_cartesian_meters_default(error)
      !! Default axis_units="meters" with len_lon unset leaves [grid]
      !! dx/dy untouched — bit-identical to the pre-feature path.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call read_config_from_toml_string( &
         "[sim]"//NL// &
         '   sim_type = "ocean"'//NL// &
         "[grid]"//NL// &
         "   nx = 300"//NL// &
         "   ny = 300"//NL// &
         "   dx = 8163.3"//NL// &
         "   dy = 7421.1"//NL// &
         "[ocean.grid]"//NL// &
         '   grid_config = "cartesian"'//NL, cfg)

      call check(error, abs(cfg%dx - 8163.3_wp) < 1.0e-9_wp, &
                 "meters default: dx untouched")
      if (allocated(error)) return
      call check(error, abs(cfg%dy - 7421.1_wp) < 1.0e-9_wp, &
                 "meters default: dy untouched")
   end subroutine test_cartesian_meters_default

   subroutine test_bt_halo_default_sentinel(error)
      !! The shipping default must be the AUTO sentinel (-1), not a concrete
      !! width — resolution (to 0; the march-in is opt-in) happens later in
      !! the driver.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      call check(error, cfg%ocean%bt%bt_halo == BT_HALO_AUTO_SENTINEL, &
                 "bt_halo default is not the AUTO sentinel")
      if (allocated(error)) return
      call check(error, BT_HALO_AUTO_SENTINEL == -1, "AUTO sentinel changed from -1")
      if (allocated(error)) return
      call check(error, BT_HALO_AUTO_WIDTH == 8, "AUTO target width changed from 8")
   end subroutine test_bt_halo_default_sentinel

   subroutine test_resolve_bt_halo(error)
      !! The AUTO resolution table: ranks, exclusion, n_inner cap, tile fit,
      !! fold, and the explicit-value pass-through.  Arguments:
      !! (requested, compute_size, exclusion_active, nghost, min_tile, n_inner, fold).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: AUTO = BT_HALO_AUTO_SENTINEL
      integer, parameter :: W = BT_HALO_AUTO_WIDTH

      ! One rank => 0, whatever else is true.
      call check(error, resolve_bt_halo(AUTO, 1, .false., 3, 500, 40, .false.) == 0, "auto serial must be 0")
      if (allocated(error)) return
      call check(error, resolve_bt_halo(AUTO, 0, .false., 3, 500, 40, .false.) == 0, "auto size 0 must be 0")
      if (allocated(error)) return
      ! N ranks, plain, roomy tile, plenty of substeps => the target width.
      call check(error, resolve_bt_halo(AUTO, 2, .false., 3, 500, 40, .false.) == W, &
                 "auto multi-rank plain should be the target width")
      if (allocated(error)) return
      call check(error, resolve_bt_halo(AUTO, 64, .false., 3, 500, 40, .false.) == W, "auto 64 ranks plain")
      if (allocated(error)) return
      ! Any exclusion => 0.
      call check(error, resolve_bt_halo(AUTO, 2, .true., 3, 500, 40, .false.) == 0, "auto excluded must be 0")
      if (allocated(error)) return
      ! n_inner not yet known (<= 0): no n_inner cap, the width is still resolved.
      call check(error, resolve_bt_halo(AUTO, 2, .false., 3, 500, 0, .false.) == W, "auto, n_inner unknown")
      if (allocated(error)) return
      ! Too few substeps to gain => 0.
      call check(error, resolve_bt_halo(AUTO, 2, .false., 3, 500, BT_HALO_AUTO_MIN_NINNER - 1, .false.) == 0, &
                 "auto with n_inner below the minimum must be 0")
      if (allocated(error)) return
      ! n_inner cap: a cycle of nghost + W - 2 substeps; n_inner = 5, nghost = 3 caps W at 4.
      call check(error, resolve_bt_halo(AUTO, 2, .false., 3, 500, 5, .false.) == 4, "auto n_inner cap (5 -> 4)")
      if (allocated(error)) return
      call check(error, resolve_bt_halo(AUTO, 2, .false., 3, 500, 4, .false.) == 2, "auto n_inner cap (4 -> 2)")
      if (allocated(error)) return
      ! Tile fit: nghost + W <= min_tile; AUTO shrinks to the widest proven rung, never errors.
      call check(error, resolve_bt_halo(AUTO, 4, .false., 3, 11, 40, .false.) == 8, "tile 11 holds W = 8")
      if (allocated(error)) return
      call check(error, resolve_bt_halo(AUTO, 4, .false., 3, 10, 40, .false.) == 4, "tile 10 shrinks 8 -> 4")
      if (allocated(error)) return
      call check(error, resolve_bt_halo(AUTO, 4, .false., 3, 6, 40, .false.) == 2, "tile 6 shrinks to 2")
      if (allocated(error)) return
      call check(error, resolve_bt_halo(AUTO, 4, .false., 3, 4, 40, .false.) == 0, "tile 4 cannot hold any width: 0")
      if (allocated(error)) return
      ! Across the fold the tile must be one cell larger.
      call check(error, resolve_bt_halo(AUTO, 4, .false., 3, 11, 40, .true.) == 4, "fold: tile 11 shrinks 8 -> 4")
      if (allocated(error)) return
      call check(error, resolve_bt_halo(AUTO, 4, .false., 3, 12, 40, .true.) == 8, "fold: tile 12 holds 8")
      if (allocated(error)) return
      call check(error, resolve_bt_halo(AUTO, 4, .false., 3, 5, 40, .true.) == 0, "fold: tile 5 holds nothing")
      if (allocated(error)) return
      ! The widths AUTO picks are always on the proven ladder and even.
      call check(error, any(resolve_bt_halo(AUTO, 4, .false., 3, 40, 40, .false.) == BT_HALO_AUTO_LADDER), &
                 "auto width must be a ladder rung")
      if (allocated(error)) return
      ! Explicit values are returned unchanged: 0, a width, serial, excluded, ill-fitting.
      call check(error, resolve_bt_halo(0, 4, .false., 3, 500, 40, .false.) == 0, "explicit 0 must stay 0")
      if (allocated(error)) return
      call check(error, resolve_bt_halo(8, 1, .false., 3, 500, 40, .false.) == 8, "explicit 8 must stay 8 (serial)")
      if (allocated(error)) return
      call check(error, resolve_bt_halo(8, 2, .false., 3, 500, 40, .false.) == 8, "explicit 8 must stay 8 (multi)")
      if (allocated(error)) return
      call check(error, resolve_bt_halo(4, 2, .true., 3, 500, 40, .false.) == 4, "explicit width unchanged by exclusion")
      if (allocated(error)) return
      call check(error, resolve_bt_halo(6, 2, .false., 3, 4, 2, .true.) == 6, "explicit width unchanged by a small tile")
   end subroutine test_resolve_bt_halo

   subroutine test_periodic_y_needs_uniform_grid(error)
      !! A y-periodic axis is refused on a beta plane or a non-Cartesian grid
      !! (f and the metrics differ between the south and north edge, so the
      !! duplicated seam row is not well defined: a 1x2 split differed from one
      !! rank by 1e-4 in u).  An f-plane Cartesian y-periodic channel and a
      !! beta plane periodic in x only stay accepted.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr
      character(len=*), parameter :: GR = SIM_GRID

      call read_config_from_toml_string(GR// &
                                        "[ocean.topo]"//NL//"coriolis_beta = 2.0e-11"//NL// &
                                        "[ocean.bc]"//NL//"south = 'periodic'"//NL//"north = 'periodic'"//NL, &
                                        cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "beta plane + periodic y must be refused")
      if (allocated(error)) return

      call read_config_from_toml_string( &
         "[sim]"//NL//"sim_type = 'ocean'"//NL// &
         "[grid]"//NL//"nx = 24"//NL//"ny = 16"//NL//"nghost = 3"//NL//"dx = 0.2"//NL//"dy = 0.2"//NL// &
         "[ocean.grid]"//NL//"grid_config = 'spherical'"//NL//"lon_west = 0.0"//NL// &
         "lat_south = 20.0"//NL// &
         "[ocean.bc]"//NL//"south = 'periodic'"//NL//"north = 'periodic'"//NL, cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "lon-lat sector + periodic y must be refused")
      if (allocated(error)) return

      call read_config_from_toml_string(GR// &
                                        "[ocean.bc]"//NL//"south = 'periodic'"//NL//"north = 'periodic'"//NL, &
                                        cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "f-plane Cartesian periodic y must be accepted")
      if (allocated(error)) return

      call read_config_from_toml_string(GR// &
                                        "[ocean.topo]"//NL//"coriolis_beta = 2.0e-11"//NL// &
                                        "[ocean.bc]"//NL//"west = 'periodic'"//NL//"east = 'periodic'"//NL, &
                                        cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "beta plane periodic in x only must be accepted")
   end subroutine test_periodic_y_needs_uniform_grid

   subroutine test_kshear_load_balance_refused(error)
      !! Kappa-shear `load_balance` runs on the cell-centred solve only: with `at_vertex` it
      !! would be a silent no-op, and with `load_balance_selftest_rows > 0` the self-test would
      !! be silently skipped, so `validate_config` refuses both.  The control (balancing alone)
      !! is accepted, so each refusal is that rule and nothing else.
      !! Also `massless_dz_mom6` without `massless_merge`, which would set a threshold nothing reads.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr
      character(len=*), parameter :: KS = "[ocean.kappa_shear]"//NL//"enable = true"//NL// &
                                     "load_balance = true"//NL

      call read_config_from_toml_string(SIM_GRID//KS, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "kappa-shear load_balance input must parse")
      if (allocated(error)) return
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "control: load_balance alone must be accepted")
      if (allocated(error)) return

      call read_config_from_toml_string(SIM_GRID//KS//"at_vertex = true"//NL, cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "load_balance with at_vertex must be refused")
      if (allocated(error)) return

      call read_config_from_toml_string(SIM_GRID//KS//"load_balance_selftest_rows = 2"//NL, cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, &
                 "load_balance with load_balance_selftest_rows > 0 must be refused")
      if (allocated(error)) return

      ! massless_dz_mom6 only sets the merge threshold: refused without massless_merge.
      call read_config_from_toml_string(SIM_GRID//"[ocean.kappa_shear]"//NL//"enable = true"//NL// &
                                        "massless_dz_mom6 = true"//NL, cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "massless_dz_mom6 without massless_merge must be refused")
      if (allocated(error)) return
      call read_config_from_toml_string(SIM_GRID//"[ocean.kappa_shear]"//NL//"enable = true"//NL// &
                                        "massless_merge = true"//NL//"massless_dz_mom6 = true"//NL, &
                                        cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "massless_dz_mom6 with massless_merge must be accepted")
   end subroutine test_kshear_load_balance_refused

   subroutine test_chapman_bt_halo_refused(error)
      !! A chapman OBC edge excludes the wide-halo BT march-in: AUTO resolves
      !! to 0, an explicit `bt_halo > 0` is refused, `bt_halo = 0` accepted.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      logical :: excluded
      character(len=:), allocatable :: reason
      integer :: ierr

      cfg%ocean%bc%east = "chapman"
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error, excluded, "chapman edge not detected as bt_halo exclusion")
      if (allocated(error)) return

      call read_config_from_toml_string( &
         SIM_GRID// &
         "[ocean.bc]"//NL//"east = 'chapman'"//NL// &
         "[ocean.bt]"//NL//"bt_halo = 4"//NL, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "chapman + bt_halo input must parse")
      if (allocated(error)) return
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, &
                 "chapman edge with explicit bt_halo > 0 must be refused")
      if (allocated(error)) return

      ! CONTROL: the same input WITHOUT the chapman edge must be accepted,
      ! so the refusal above is the Chapman rule and nothing else.  The
      ! `visc_rem_chain` default (on) is accepted with bt_halo > 0: the fast
      ! loop reads only the wide-exchanged `bt_rem` and force.
      call read_config_from_toml_string( &
         SIM_GRID// &
         "[ocean.bt]"//NL//"bt_halo = 4"//NL, cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "control (no chapman edge) with bt_halo = 4 must be accepted")
      if (allocated(error)) return

      call read_config_from_toml_string( &
         SIM_GRID// &
         "[ocean.bc]"//NL//"east = 'chapman'"//NL// &
         "[ocean.bt]"//NL//"bt_halo = 0"//NL, cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "chapman edge with bt_halo = 0 must be accepted")
   end subroutine test_chapman_bt_halo_refused

   subroutine test_tidal_edge_bt_halo_refused(error)
      !! A tidal `[ocean.bc]` edge is ACCEPTED with `bt_halo > 0` (the wide
      !! fast loop receives the model time, so the eta target follows the clock
      !! exactly as on one rank; bitwise cases `bthx_tidal_*`), and is no
      !! longer an AUTO exclusion.  Name kept from the stage that refused it.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      logical :: excluded
      character(len=:), allocatable :: reason
      integer :: ierr

      cfg%ocean%bc%west = "tidal"
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error,.not. excluded, "a tidal edge must not be a bt_halo exclusion any more")
      if (allocated(error)) return

      call read_config_from_toml_string( &
         SIM_GRID// &
         "[ocean.bc]"//NL//"west = 'tidal'"//NL//"west_n_tidal = 1"//NL//"west_tidal_amp = 0.5"//NL// &
         "west_tidal_phase = 0.0"//NL//"west_tidal_omega = 1.4051890e-4"//NL// &
         "[ocean.bt]"//NL//"bt_halo = 4"//NL, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "tidal + bt_halo config must parse")
      if (allocated(error)) return
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "tidal edge with explicit bt_halo > 0 must be accepted")
      if (allocated(error)) return

      call read_config_from_toml_string( &
         SIM_GRID// &
         "[ocean.bc]"//NL//"east = 'open'"//NL//"flather_form = 'full'"//NL// &
         "[ocean.bt]"//NL//"bt_halo = 4"//NL, cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "full-Flather open edge with bt_halo = 4 must be accepted")
      if (allocated(error)) return

      ! Porous barriers ride the owners' narrowed widths (refreshed per solve).
      call read_config_from_toml_string( &
         SIM_GRID// &
         "[ocean.porous]"//NL//"enable = true"//NL// &
         "[ocean.bt]"//NL//"bt_halo = 4"//NL, cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "porous with bt_halo = 4 must be accepted")
      if (allocated(error)) return

      ! Equilibrium tide / pressure loading: the wide eta_forcing.
      call read_config_from_toml_string( &
         "[sim]"//NL//"sim_type = 'ocean'"//NL// &
         "[grid]"//NL//"nx = 24"//NL//"ny = 16"//NL//"nghost = 3"//NL//"dx = 0.2"//NL//"dy = 0.2"//NL// &
         "[ocean.grid]"//NL//"grid_config = 'spherical'"//NL//"lon_west = 0.0"//NL//"lat_south = 20.0"//NL// &
         "[ocean.tides]"//NL//"enable = true"//NL//"constituents = 'M2'"//NL// &
         "[ocean.bt]"//NL//"bt_halo = 4"//NL, cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "body tide with bt_halo = 4 must be accepted")
      if (allocated(error)) return

      ! Still refused: use_cont_type, upstream_h_face.  (The tripolar fold is
      ! accepted, with a tile-size rule: see the end of this test.)
      call read_config_from_toml_string( &
         SIM_GRID// &
         "[ocean.bt]"//NL//"bt_halo = 4"//NL//"use_cont_type = true"//NL, cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "use_cont_type with bt_halo = 4 must stay refused")
      if (allocated(error)) return
      call read_config_from_toml_string( &
         SIM_GRID// &
         "[ocean.bt]"//NL//"bt_halo = 4"//NL//"upstream_h_face = true"//NL, cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "upstream_h_face with bt_halo = 4 must stay refused")
      if (allocated(error)) return
      call read_config_from_toml_string( &
         SIM_GRID// &
         "[ocean.bt]"//NL//"bt_halo = 4"//NL, cfg, ierr=ierr)
      cfg%ocean%bc%north = "tripolar_fold"
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "tripolar_fold with bt_halo = 4 must be accepted")
      if (allocated(error)) return
      ! The fold reads the whole wide band from the north tile: a process
      ! grid whose tiles are no taller than nghost + bt_halo (here 12 rows
      ! against 3 + 8 + 1) is refused, as is an east-west split of a grid
      ! whose tiles are no wider than it.
      call read_config_from_toml_string( &
         "[sim]"//NL//"sim_type = 'ocean'"//NL// &
         "[grid]"//NL//"nx = 48"//NL//"ny = 32"//NL//"nghost = 3"//NL//"dx = 20000.0"//NL//"dy = 20000.0"//NL// &
         "[mpi]"//NL//"px = 1"//NL//"py = 4"//NL// &
         "[ocean.bt]"//NL//"bt_halo = 8"//NL, cfg, ierr=ierr)
      cfg%ocean%bc%north = "tripolar_fold"
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, &
                 "tripolar_fold, bt_halo = 8 on 8-row tiles must be refused")
      if (allocated(error)) return
      call read_config_from_toml_string( &
         "[sim]"//NL//"sim_type = 'ocean'"//NL// &
         "[grid]"//NL//"nx = 48"//NL//"ny = 32"//NL//"nghost = 3"//NL//"dx = 20000.0"//NL//"dy = 20000.0"//NL// &
         "[mpi]"//NL//"px = 4"//NL//"py = 1"//NL// &
         "[ocean.bt]"//NL//"bt_halo = 8"//NL, cfg, ierr=ierr)
      cfg%ocean%bc%north = "tripolar_fold"
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "tripolar_fold, bt_halo = 8 on 12-column tiles (3 + 8 + 1) must be accepted")
      if (allocated(error)) return
      call read_config_from_toml_string( &
         "[sim]"//NL//"sim_type = 'ocean'"//NL// &
         "[grid]"//NL//"nx = 48"//NL//"ny = 32"//NL//"nghost = 3"//NL//"dx = 20000.0"//NL//"dy = 20000.0"//NL// &
         "[mpi]"//NL//"px = 6"//NL//"py = 1"//NL// &
         "[ocean.bt]"//NL//"bt_halo = 8"//NL, cfg, ierr=ierr)
      cfg%ocean%bc%north = "tripolar_fold"
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, &
                 "tripolar_fold, bt_halo = 8 on 8-column tiles under px > 1 must be refused")
      if (allocated(error)) return
      ! Boundary of the tile-fit rule: nghost + W + 1 = 12 is the smallest
      ! accepted tile, 11 the largest refused one (W = bt_halo rounded down to
      ! even: bt_halo = 9 has the same threshold as 8).
      call fold_fit(error, 44, 4, 1, 8, .false., "11-row tile (bt_halo = 8)")
      if (allocated(error)) return
      call fold_fit(error, 48, 4, 1, 8, .true., "12-row tile (bt_halo = 8)")
      if (allocated(error)) return
      call fold_fit(error, 44, 1, 4, 8, .false., "11-column tile, px > 1 (bt_halo = 8)")
      if (allocated(error)) return
      call fold_fit(error, 48, 1, 4, 8, .true., "12-column tile, px > 1 (bt_halo = 8)")
      if (allocated(error)) return
      call fold_fit(error, 48, 4, 1, 9, .true., "12-row tile (bt_halo = 9, W = 8)")
      if (allocated(error)) return
      call fold_fit(error, 44, 4, 1, 9, .false., "11-row tile (bt_halo = 9, W = 8)")
   end subroutine test_tidal_edge_bt_halo_refused

   subroutine fold_fit(error, n, py, px, halo, want_ok, what)
      !! Square-ish `n` x `n` grid with `px` x `py` ranks (one of them 1) and a
      !! tripolar north fold: `validate_config` accepts iff `want_ok`.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: n, py, px, halo
      logical, intent(in) :: want_ok
      character(len=*), intent(in) :: what
      type(config_t) :: cfg
      integer :: ierr
      character(len=16) :: sn, spx, spy, sh
      write (sn, '(i0)') n
      write (spx, '(i0)') px
      write (spy, '(i0)') py
      write (sh, '(i0)') halo
      call read_config_from_toml_string( &
         "[sim]"//NL//"sim_type = 'ocean'"//NL// &
         "[grid]"//NL//"nx = "//trim(sn)//NL//"ny = "//trim(sn)//NL//"nghost = 3"//NL//"dx = 20000.0"//NL//"dy = 20000.0"//NL// &
         "[mpi]"//NL//"px = "//trim(spx)//NL//"py = "//trim(spy)//NL// &
         "[ocean.bt]"//NL//"bt_halo = "//trim(sh)//NL, cfg, ierr=ierr)
      cfg%ocean%bc%north = "tripolar_fold"
      call validate_config(cfg, ierr=ierr)
      call check(error, (ierr == OCEAN_STATUS_OK) .eqv. want_ok, &
                 "tripolar_fold tile-fit boundary: "//what//merge(" must be accepted", " must be refused ", want_ok))
   end subroutine fold_fit

   subroutine test_bt_halo_auto_exclusion(error)
      !! The exclusion detector mirrors validate_config's explicit-bt_halo>0 set.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      logical :: excluded
      character(len=:), allocatable :: reason

      ! Clean default config => no exclusion.
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error,.not. excluded, "clean config wrongly flagged as excluded")
      if (allocated(error)) return
      call check(error, len_trim(reason) == 0, "clean config should have empty reason")
      if (allocated(error)) return

      ! Each excluded feature must flip the flag.
      cfg%ocean%wetdry%enable = .true.
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error, excluded, "wetdry enable not detected as exclusion")
      if (allocated(error)) return
      cfg%ocean%wetdry%enable = .false.

      ! Lifted by the owner-filled wide fields and the wide `eta_forcing`:
      ! tides, psurf, porous barriers, a tidal edge, a supergrid are NOT
      ! exclusions any more (bitwise cases `bthx_*` in
      ! test_ocean_decomp_bitid_mpi).
      cfg%ocean%tides%enable = .true.
      cfg%ocean%psurf%enable = .true.
      cfg%ocean%porous%enable = .true.
      cfg%ocean%bc%west = "tidal"
      cfg%ocean%grid%grid_config = "supergrid"
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error,.not. excluded, "tides/psurf/porous/tidal edge/supergrid wrongly excluded")
      if (allocated(error)) return
      cfg%ocean%tides%enable = .false.
      cfg%ocean%psurf%enable = .false.
      cfg%ocean%porous%enable = .false.
      cfg%ocean%bc%west = "wall"
      cfg%ocean%grid%grid_config = "cartesian"

      ! Ice-shelf cavity: the wide BT solve is not proven against the
      ! ice-base datum.  AUTO must resolve to 0 rather than manufacture a
      ! width that then trips the explicit refusal the user never asked for.
      cfg%ocean%cavity_dyn%enable = .true.
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error, excluded, "cavity_dyn enable not detected as exclusion")
      if (allocated(error)) return
      call check(error, resolve_bt_halo(BT_HALO_AUTO_SENTINEL, 4, excluded, 3, 500, 40, .false.) == 0, &
                 "cavity + auto bt_halo on 4 ranks must resolve to 0, not the "// &
                 "wide-halo march-in")
      if (allocated(error)) return
      cfg%ocean%cavity_dyn%enable = .false.

      ! The tripolar fold is no longer an exclusion (the wide band folds).
      cfg%ocean%grid%grid_config = "tripolar"
      cfg%ocean%bc%north = "tripolar_fold"
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error,.not. excluded, "tripolar fold wrongly flagged as an exclusion")
      if (allocated(error)) return
      cfg%ocean%grid%grid_config = "cartesian"
      cfg%ocean%bc%north = "wall"

      ! Edge types the `bth*` cases prove stay allowed (wall / open / tidal /
      ! periodic); every other type is excluded and the reason names the edge.
      cfg%ocean%bc%west = "periodic"
      cfg%ocean%bc%east = "periodic"
      cfg%ocean%bc%south = "open"
      cfg%ocean%bc%north = "tidal"
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error,.not. excluded, "periodic / open / tidal edges wrongly excluded")
      if (allocated(error)) return
      cfg%ocean%bc%west = "wall"
      cfg%ocean%bc%east = "wall"
      cfg%ocean%bc%south = "wall"
      cfg%ocean%bc%north = "wall"
      cfg%ocean%bc%east = "clamped"
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error, excluded .and. index(reason, "east") > 0, "clamped east edge not excluded")
      if (allocated(error)) return
      cfg%ocean%bc%east = "sponge"
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error, excluded, "sponge edge not excluded")
      if (allocated(error)) return
      cfg%ocean%bc%east = "wall"

      ! Features without a wide-halo case: each flips the flag on its own.
      ! Sea ice has wide-halo cases (`sea_ice*+w<W>`): it is NOT excluded.
      cfg%ocean%ice%enable = .true.
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error, excluded .eqv. .false., "sea ice excluded despite its wide-halo cases")
      if (allocated(error)) return
      cfg%ocean%ice%enable = .false.
      cfg%ocean%sponge%enable = .true.
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error, excluded, "map-driven sponge not excluded")
      if (allocated(error)) return
      cfg%ocean%sponge%enable = .false.
      ! Wave drag has a wide-halo case (`bthx_drgwave`): it is NOT excluded.
      cfg%ocean%bt%wave_drag = .true.
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error, excluded .eqv. .false., "wave_drag excluded despite its bthx_drgwave case")
      if (allocated(error)) return
      cfg%ocean%bt%wave_drag = .false.
      cfg%ocean%bt%inhalo_march = .true.
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error, excluded, "inhalo_march not excluded")
      if (allocated(error)) return
      cfg%ocean%bt%inhalo_march = .false.
      cfg%ocean%bc%radiation_scheme = "orlanski"
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error, excluded, "Orlanski radiation not excluded")
      if (allocated(error)) return
      cfg%ocean%bc%radiation_scheme = "anomaly"
      cfg%ocean%bc%nudge_tau_in = 3600.0_wp
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error, excluded, "open-edge nudging not excluded")
      if (allocated(error)) return
      cfg%ocean%bc%nudge_tau_in = 0.0_wp
      cfg%ocean%bt%dtbt_reset_period = 0.0_wp
      cfg%ocean%bt%dtbt = 30.0_wp
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error, excluded, "dtbt with dtbt_reset_period >= 0 not excluded")
      if (allocated(error)) return
      cfg%ocean%bt%dtbt_reset_period = -1.0_wp
      call bt_halo_auto_exclusion(cfg, excluded, reason)
      call check(error,.not. excluded, "init-only dtbt wrongly excluded")
   end subroutine test_bt_halo_auto_exclusion

   subroutine test_ice_hlim_count_leading_run(error)
      !! PR-58 case 7 (PLAN_PR58_ice_hlim_override.md §9): the count
      !! derivation, including the non-contiguous case that feeds case 8
      !! (c). The `0` case matters most — it is the default-off dispatch
      !! gate (`ocean_state_init_from_config`'s latch reads
      !! `ice_hlim_count(...) > 0`).
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: hlim(MAX_ICE_HLIM_VALS)

      ! Sentinel-filled => 0.
      hlim = -1.0_wp
      call check(error, ice_hlim_count(hlim) == 0, "all-sentinel hlim must count 0")
      if (allocated(error)) return

      ! [0.1, 0.3, -1, -1, ...] => 2.
      hlim = -1.0_wp
      hlim(1) = 0.1_wp
      hlim(2) = 0.3_wp
      call check(error, ice_hlim_count(hlim) == 2, "leading run of 2 must count 2")
      if (allocated(error)) return

      ! [0.1, -5.0, 0.3, -1, ...] => 1 (leading run only, non-contiguous
      ! trailing value dropped from the count by design).
      hlim = -1.0_wp
      hlim(1) = 0.1_wp
      hlim(2) = -5.0_wp
      hlim(3) = 0.3_wp
      call check(error, ice_hlim_count(hlim) == 1, "non-contiguous list must count only the leading run")
   end subroutine test_ice_hlim_count_leading_run

   subroutine test_ice_hlim_spec_validity(error)
      !! PR-58 case 8 (PLAN_PR58_ice_hlim_override.md §9): each rejected
      !! case is a real failure downstream, not hygiene — (d)/(e)/(f)
      !! are what keep every `mh_lim(c+1)` divisor in `rdb_ice_itd`/
      !! `rdb_ice_transport` positive and the ladder ordered. Testing the
      !! predicate directly is the only way to reach these:
      !! `validate_config` `error stop`s (test_ocean_ice_transport.F90's
      !! stated constraint for this exact envelope class).
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: hlim(MAX_ICE_HLIM_VALS)
      logical :: ok
      character(len=:), allocatable :: reason
      integer, parameter :: NCAT = 5

      ! Valid: [0.05, 0.5, 1.2, -1, ...] at ncat=5.
      hlim = -1.0_wp
      hlim(1) = 0.05_wp
      hlim(2) = 0.5_wp
      hlim(3) = 1.2_wp
      call ice_hlim_spec_is_valid(hlim, NCAT, ok, reason)
      call check(error, ok, "a valid 3-entry list at ncat=5 must pass: "//reason)
      if (allocated(error)) return

      ! (a) n=1: [0.5, -1, ...] -- D1, the deliberate divergence from
      ! SIS2's silent fallback.
      hlim = -1.0_wp
      hlim(1) = 0.5_wp
      call ice_hlim_spec_is_valid(hlim, NCAT, ok, reason)
      call check(error,.not. ok, "a 1-element hlim must be rejected (D1)")
      if (allocated(error)) return

      ! (b) n > ncat+1: 7 entries at ncat=5 (ncat+1=6).
      hlim = -1.0_wp
      hlim(1:7) = [0.05_wp, 0.2_wp, 0.4_wp, 0.6_wp, 0.8_wp, 1.0_wp, 1.2_wp]
      call ice_hlim_spec_is_valid(hlim, NCAT, ok, reason)
      call check(error,.not. ok, "more than ncat+1 entries must be rejected")
      if (allocated(error)) return

      ! (c) non-contiguous: [0.1, -5.0, 0.3, ...].
      hlim = -1.0_wp
      hlim(1) = 0.1_wp
      hlim(2) = -5.0_wp
      hlim(3) = 0.3_wp
      call ice_hlim_spec_is_valid(hlim, NCAT, ok, reason)
      call check(error,.not. ok, "a non-contiguous list must be rejected")
      if (allocated(error)) return

      ! (d) hlim(1) == 0.0.
      hlim = -1.0_wp
      hlim(1) = 0.0_wp
      hlim(2) = 0.5_wp
      call ice_hlim_spec_is_valid(hlim, NCAT, ok, reason)
      call check(error,.not. ok, "hlim(1) == 0 must be rejected")
      if (allocated(error)) return

      ! (e) non-increasing: [0.1, 0.5, 0.4, ...].
      hlim = -1.0_wp
      hlim(1) = 0.1_wp
      hlim(2) = 0.5_wp
      hlim(3) = 0.4_wp
      call ice_hlim_spec_is_valid(hlim, NCAT, ok, reason)
      call check(error,.not. ok, "a non-increasing list must be rejected")
      if (allocated(error)) return

      ! (f) repeated edge: [0.1, 0.5, 0.5, ...] -- STRICT, not >=.
      hlim = -1.0_wp
      hlim(1) = 0.1_wp
      hlim(2) = 0.5_wp
      hlim(3) = 0.5_wp
      call ice_hlim_spec_is_valid(hlim, NCAT, ok, reason)
      call check(error,.not. ok, "a repeated edge must be rejected (strict, not >=)")
   end subroutine test_ice_hlim_spec_validity

   subroutine test_read_ocean_subnmls(error)
      !! Round-trip the 11 ocean sub-inputs through read_config and
      !! assert each `cfg%ocean%group%field` parsed.  Locks in the
      !! PR-B2 split + prefix-drop.  In particular the three distinct
      !! `form` keys (coriolis / pgf / bdrag) verify the per-sub-nml
      !! local-var scoping doesn't leak across groups.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: io_unit

      open (newunit=io_unit, file="test_ocean.toml", status="replace", action="write")
      write (io_unit, '(a)') "[sim]"
      write (io_unit, '(a)') 'sim_type = "ocean"'
      write (io_unit, '(a)') "[ocean.coriolis]"
      write (io_unit, '(a)') 'form = "sadourny_energy"'
      write (io_unit, '(a)') "[ocean.thermo]"
      write (io_unit, '(a)') "enable_thermodynamics = false"
      write (io_unit, '(a)') "[ocean.tracers]"
      write (io_unit, '(a)') "enable_ideal_age = true"
      write (io_unit, '(a)') "[ocean.bt]"
      write (io_unit, '(a)') "n_inner = 60"
      write (io_unit, '(a)') "use_cont_type = true"
      write (io_unit, '(a)') "correction_visc_rem = true"
      write (io_unit, '(a)') "[ocean.pgf]"
      write (io_unit, '(a)') 'form = "fv_mom6"'
      write (io_unit, '(a)') "gfs_scale = 0.98"
      write (io_unit, '(a)') "[ocean.bdrag]"
      write (io_unit, '(a)') 'form = "linear"'
      write (io_unit, '(a)') "r = 2.5e-5"
      write (io_unit, '(a)') "hbbl = 10.0"
      write (io_unit, '(a)') "[ocean.hvisc]"
      write (io_unit, '(a)') "nu_h = 10000.0"
      write (io_unit, '(a)') "smag_ah = true"
      write (io_unit, '(a)') "[ocean.vmix]"
      write (io_unit, '(a)') "use_closure = false"
      write (io_unit, '(a)') "dt_therm_ratio = 2"
      write (io_unit, '(a)') "[ocean.continuity]"
      write (io_unit, '(a)') "ppm_limit_pos = true"
      write (io_unit, '(a)') "h_min = 2.0"
      write (io_unit, '(a)') "[ocean.topo]"
      write (io_unit, '(a)') 'topo_config = "spoon"'
      write (io_unit, '(a)') "max_depth = 4000.0"
      write (io_unit, '(a)') "coriolis_beta = 1.76e-11"
      write (io_unit, '(a)') "[ocean.ic]"
      write (io_unit, '(a)') 'ic_config = "eady"'
      write (io_unit, '(a)') "alpha_T = 2.0e-4"
      write (io_unit, '(a)') "[ocean.diag]"
      write (io_unit, '(a)') "enabled = true"
      write (io_unit, '(a)') 'vgrid = "z_fixed"'
      close (io_unit)

      call wait_for_file("test_ocean.toml")
      call read_config("test_ocean.toml", cfg)

      ! coriolis / pgf / bdrag all have a `form` key — the three must
      ! land in their own sub-structs without cross-contamination.
      call check(error, trim(cfg%ocean%coriolis%form) == "sadourny_energy", &
                 "ocean%coriolis%form should be sadourny_energy")
      if (allocated(error)) return
      call check(error, trim(cfg%ocean%pgf%form) == "fv_mom6", &
                 "ocean%pgf%form should be fv_mom6")
      if (allocated(error)) return
      call check(error, trim(cfg%ocean%bdrag%form) == "linear", &
                 "ocean%bdrag%form should be linear")
      if (allocated(error)) return
      ! thermo
      call check(error,.not. cfg%ocean%thermo%enable_thermodynamics, &
                 "ocean%thermo%enable_thermodynamics should be .false.")
      if (allocated(error)) return
      ! tracers
      call check(error, cfg%ocean%tracers%enable_ideal_age, &
                 "ocean%tracers%enable_ideal_age should be .true.")
      if (allocated(error)) return
      ! bt
      call check(error, cfg%ocean%bt%n_inner == 60, "ocean%bt%n_inner should be 60")
      if (allocated(error)) return
      call check(error, cfg%ocean%bt%use_cont_type, "ocean%bt%use_cont_type should be .true.")
      if (allocated(error)) return
      call check(error, cfg%ocean%bt%correction_visc_rem, &
                 "ocean%bt%correction_visc_rem should be .true.")
      if (allocated(error)) return
      ! pgf / bdrag scalars
      call check(error, abs(cfg%ocean%pgf%gfs_scale - 0.98_wp) < 1.0e-12_wp, &
                 "ocean%pgf%gfs_scale should be 0.98")
      if (allocated(error)) return
      call check(error, abs(cfg%ocean%bdrag%r - 2.5e-5_wp) < 1.0e-12_wp, &
                 "ocean%bdrag%r should be 2.5e-5")
      if (allocated(error)) return
      call check(error, abs(cfg%ocean%bdrag%hbbl - 10.0_wp) < 1.0e-12_wp, &
                 "ocean%bdrag%hbbl should be 10.0")
      if (allocated(error)) return
      ! hvisc
      call check(error, abs(cfg%ocean%hvisc%nu_h - 10000.0_wp) < 1.0e-9_wp, &
                 "ocean%hvisc%nu_h should be 10000")
      if (allocated(error)) return
      call check(error, cfg%ocean%hvisc%smag_ah, "ocean%hvisc%smag_ah should be .true.")
      if (allocated(error)) return
      ! vmix
      call check(error,.not. cfg%ocean%vmix%use_closure, &
                 "ocean%vmix%use_closure should be .false.")
      if (allocated(error)) return
      call check(error, cfg%ocean%vmix%dt_therm_ratio == 2, &
                 "ocean%vmix%dt_therm_ratio should be 2")
      if (allocated(error)) return
      ! continuity
      call check(error, cfg%ocean%continuity%ppm_limit_pos, &
                 "ocean%continuity%ppm_limit_pos should be .true.")
      if (allocated(error)) return
      call check(error, abs(cfg%ocean%continuity%h_min - 2.0_wp) < 1.0e-12_wp, &
                 "ocean%continuity%h_min should be 2.0")
      if (allocated(error)) return
      ! topo
      call check(error, trim(cfg%ocean%topo%topo_config) == "spoon", &
                 "ocean%topo%topo_config should be spoon")
      if (allocated(error)) return
      call check(error, abs(cfg%ocean%topo%max_depth - 4000.0_wp) < 1.0e-9_wp, &
                 "ocean%topo%max_depth should be 4000")
      if (allocated(error)) return
      call check(error, abs(cfg%ocean%topo%coriolis_beta - 1.76e-11_wp) < 1.0e-20_wp, &
                 "ocean%topo%coriolis_beta should be 1.76e-11")
      if (allocated(error)) return
      ! ic
      call check(error, trim(cfg%ocean%ic%ic_config) == "eady", &
                 "ocean%ic%ic_config should be eady")
      if (allocated(error)) return
      call check(error, abs(cfg%ocean%ic%alpha_T - 2.0e-4_wp) < 1.0e-12_wp, &
                 "ocean%ic%alpha_T should be 2.0e-4")
      if (allocated(error)) return
      ! diag
      call check(error, cfg%ocean%diag%enabled, "ocean%diag%enabled should be .true.")
      if (allocated(error)) return
      call check(error, trim(cfg%ocean%diag%vgrid) == "z_fixed", &
                 "ocean%diag%vgrid should be z_fixed")
      if (allocated(error)) return

      ! A knob NOT set in the file keeps its default (bdrag%bed_factor = 1.0).
      call check(error, abs(cfg%ocean%bdrag%bed_factor - 1.0_wp) < 1.0e-12_wp, &
                 "unset ocean%bdrag%bed_factor should keep default 1.0")

      open (newunit=io_unit, file="test_ocean.toml", status="old")
      close (io_unit, status="delete")
   end subroutine test_read_ocean_subnmls

   subroutine test_ocean_diag_time_unit(error)
      !! `ocean%diag%dt_out` must pick up the `[time] time_unit`
      !! multiplier (regression: PR-B2 initially left the cascade
      !! operating on a dead local instead of cfg%ocean%diag%dt_out).
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: io_unit

      open (newunit=io_unit, file="test_diag_tu.toml", status="replace", action="write")
      write (io_unit, '(a)') "[sim]"
      write (io_unit, '(a)') '   sim_type = "ocean"'
      write (io_unit, '(a)') "[time]"
      write (io_unit, '(a)') "   t_end     = 1.0"
      write (io_unit, '(a)') '   time_unit = "day"'
      write (io_unit, '(a)') "[ocean.diag]"
      write (io_unit, '(a)') "   dt_out = 0.25"   ! quarter-day → 21600 s
      close (io_unit)

      call wait_for_file("test_diag_tu.toml")
      call read_config("test_diag_tu.toml", cfg)

      ! 0.25 day × 86400 s/day = 21600 s.
      call check(error, abs(cfg%ocean%diag%dt_out - 21600.0_wp) < 1.0e-6_wp, &
                 "ocean%diag%dt_out (0.25 day) should convert to 21600 s")

      open (newunit=io_unit, file="test_diag_tu.toml", status="old")
      close (io_unit, status="delete")
   end subroutine test_ocean_diag_time_unit

   subroutine test_defaults(error)
      !! Default config_t values should be sensible
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call check(error, cfg%nx == 200, "default nx should be 200")
      if (allocated(error)) return
      call check(error, cfg%ny == 1, "default ny should be 1")
      if (allocated(error)) return
      call check(error, abs(cfg%cfl - 0.45_wp) < 1.0e-15_wp, "default cfl should be 0.45")
      if (allocated(error)) return
      call check(error, cfg%nghost == 3, "default nghost should be 3")
      if (allocated(error)) return
      call check(error, trim(cfg%bc_west) == "wall", "default bc_west should be wall")
   end subroutine test_defaults

   subroutine test_read_grid(error)
      !! Reading a TOML file should override grid defaults
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: io_unit

      ! Write a temporary TOML file
      open (newunit=io_unit, file="test_grid.toml", status="replace", action="write")
      write (io_unit, '(a)') "[grid]"
      write (io_unit, '(a)') "  nx = 500"
      write (io_unit, '(a)') "  ny = 100"
      write (io_unit, '(a)') "  dx = 50.0"
      write (io_unit, '(a)') "  dy = 25.0"
      close (io_unit)
      call wait_for_file("test_grid.toml")

      call read_config("test_grid.toml", cfg)

      call check(error, cfg%nx == 500, "nx should be 500")
      if (allocated(error)) return
      call check(error, cfg%ny == 100, "ny should be 100")
      if (allocated(error)) return
      call check(error, abs(cfg%dx - 50.0_wp) < 1.0e-12_wp, "dx should be 50.0")
      if (allocated(error)) return
      call check(error, abs(cfg%dy - 25.0_wp) < 1.0e-12_wp, "dy should be 25.0")
      if (allocated(error)) return
      ! Unset values should keep defaults
      call check(error, abs(cfg%cfl - 0.45_wp) < 1.0e-15_wp, &
                 "cfl should keep default 0.45")

      ! Clean up
      open (newunit=io_unit, file="test_grid.toml", status="old")
      close (io_unit, status="delete")
   end subroutine test_read_grid

   subroutine test_read_all(error)
      !! Reading all groups should populate all fields
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: io_unit

      open (newunit=io_unit, file="test_all.toml", status="replace", action="write")
      write (io_unit, '(a)') "[grid]"
      write (io_unit, '(a)') "  nx = 300"
      write (io_unit, '(a)') "  ny = 200"
      write (io_unit, '(a)') "  dx = 10.0"
      write (io_unit, '(a)') "  dy = 10.0"
      write (io_unit, '(a)') "[time]"
      write (io_unit, '(a)') "  t_end = 86400.0"
      write (io_unit, '(a)') "  cfl = 0.3"
      write (io_unit, '(a)') "  dt_max = 5.0"
      write (io_unit, '(a)') "[physics]"
      write (io_unit, '(a)') "  manning_n = 0.025"
      write (io_unit, '(a)') "  wind_stress_x = 0.1"
      write (io_unit, '(a)') "[boundary]"
      write (io_unit, '(a)') "  bc_west = 'tidal'"
      write (io_unit, '(a)') "  bc_east = 'open'"
      close (io_unit)
      call wait_for_file("test_all.toml")

      call read_config("test_all.toml", cfg)

      call check(error, cfg%nx == 300, "nx should be 300")
      if (allocated(error)) return
      call check(error, abs(cfg%t_end - 86400.0_wp) < 1.0e-10_wp, &
                 "t_end should be 86400")
      if (allocated(error)) return
      call check(error, abs(cfg%cfl - 0.3_wp) < 1.0e-15_wp, "cfl should be 0.3")
      if (allocated(error)) return
      call check(error, abs(cfg%dt_max - 5.0_wp) < 1.0e-15_wp, "dt_max should be 5.0")
      if (allocated(error)) return
      call check(error, abs(cfg%manning_n - 0.025_wp) < 1.0e-15_wp, &
                 "manning_n should be 0.025")
      if (allocated(error)) return
      call check(error, abs(cfg%wind_stress_x - 0.1_wp) < 1.0e-15_wp, &
                 "wind_stress_x should be 0.1")
      if (allocated(error)) return
      call check(error, trim(cfg%bc_west) == "tidal", "bc_west should be tidal")
      if (allocated(error)) return
      call check(error, trim(cfg%bc_east) == "open", "bc_east should be open")

      open (newunit=io_unit, file="test_all.toml", status="old")
      close (io_unit, status="delete")
   end subroutine test_read_all

   subroutine test_calendar_names(error)
      !! `[time] calendar`: the longest accepted name
      !! ("proleptic_gregorian", 19 characters) survives both the config
      !! field and the enum without truncation and validates; a calendar
      !! that is not implemented ("noleap") is refused.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr

      ierr = -999
      call read_config_from_toml_string( &
         SIM_GRID// &
         "[time]"//NL//"calendar = 'proleptic_gregorian'"//NL//"start_date = '1958-01-01'"//NL, &
         cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "calendar=proleptic_gregorian must parse")
      if (allocated(error)) return
      call check(error, trim(cfg%calendar) == "proleptic_gregorian", &
                 "calendar name truncated: '"//trim(cfg%calendar)//"'")
      if (allocated(error)) return
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "calendar=proleptic_gregorian must validate")
      if (allocated(error)) return

      ierr = OCEAN_STATUS_OK
      call read_config_from_toml_string( &
         SIM_GRID// &
         "[time]"//NL//"calendar = 'noleap'"//NL, cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "calendar=noleap must be refused")
   end subroutine test_calendar_names

   subroutine test_inhalo_march_refusals(error)
      !! `[ocean.bt] inhalo_march` (EXPERIMENTAL) is accepted on a clean
      !! nghost = 3 ocean input and refused, one fence at a time, with
      !! `bt_halo > 0`, wet/dry, `use_cont_type`, `upstream_h_face`, tides,
      !! psurf, a chapman edge, and a stride above `nghost - 1`.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr, k

      do k = 0, 8
         ierr = -999
         call read_config_from_toml_string( &
            SIM_GRID// &
            "[ocean.bt]"//NL//"inhalo_march = true"//NL, cfg, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "inhalo_march input must parse")
         if (allocated(error)) return
         select case (k)
         case (1); cfg%ocean%bt%bt_halo = 4
         case (2); cfg%ocean%wetdry%enable = .true.
         case (3); cfg%ocean%bt%use_cont_type = .true.
         case (4); cfg%ocean%bt%upstream_h_face = .true.
         case (5); cfg%ocean%tides%enable = .true.
         case (6); cfg%ocean%psurf%enable = .true.
         case (7); cfg%ocean%bt%inhalo_stride = 3     ! > nghost - 1 = 2
         case (8); cfg%ocean%bc%west = "chapman"
         case default
            cfg%ocean%bt%inhalo_stride = 2            ! == nghost - 1: accepted
         end select
         call validate_config(cfg, ierr=ierr)
         if (k == 0) then
            call check(error, ierr == OCEAN_STATUS_OK, &
                       "inhalo_march with stride nghost-1 must validate")
         else
            call check(error, ierr /= OCEAN_STATUS_OK, &
                       "inhalo_march fence not refused (case index in k)")
         end if
         if (allocated(error)) return
      end do
   end subroutine test_inhalo_march_refusals

   subroutine test_first_direction(error)
      !! `[ocean.bt] first_direction` defaults to x, takes y, and is refused (as is
      !! `alternate_direction`) under a tripolar fold.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr, k

      call read_config_from_toml_string(SIM_GRID, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK .and. trim(cfg%ocean%bt%first_direction) == "x" .and. &
                 .not. cfg%ocean%bt%alternate_direction, "the defaults are not x first, every substep")
      if (allocated(error)) return
      call read_config_from_toml_string(SIM_GRID//"[ocean.bt]"//NL//'first_direction = "z"'//NL, cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, 'first_direction = "z" was accepted')
      if (allocated(error)) return
      do k = 1, 2
         call read_config_from_toml_string( &
            SIM_GRID//"[ocean.bt]"//NL// &
            trim(merge('first_direction = "y"      ', "alternate_direction = true ", k == 1))//NL, cfg, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "the sweep-order input must parse")
         if (allocated(error)) return
         call validate_config(cfg, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "the sweep order was refused without a fold")
         if (allocated(error)) return
         cfg%ocean%bc%west = "periodic"
         cfg%ocean%bc%east = "periodic"
         cfg%ocean%bc%north = "tripolar_fold"
         call validate_config(cfg, ierr=ierr)
         call check(error, ierr /= OCEAN_STATUS_OK, "the sweep order was accepted under a fold")
         if (allocated(error)) return
      end do
   end subroutine test_first_direction

   function fw_mass_ierr(vcoord, scheme, vmix_keys, forcing_keys, thermo_on, extra, bt_keys) result(ierr)
      !! `validate_config` verdict of an otherwise-valid `freshwater = 'mass'` input; every table
      !! appears ONCE (the schema parser refuses a duplicate), the knobs under test are arguments:
      !! each `*_keys` argument is newline-separated `key = value` lines, `extra` whole tables.
      character(len=*), intent(in) :: vcoord, scheme, vmix_keys, forcing_keys, extra
      logical, intent(in) :: thermo_on
      character(len=*), intent(in), optional :: bt_keys
         !! Replaces the default `auto_n_inner = true` of the `[ocean.bt]` table.
      integer :: ierr
      type(config_t) :: cfg
      integer :: ierr_read
      character(len=:), allocatable :: bt_s

      bt_s = "auto_n_inner = true"
      if (present(bt_keys)) bt_s = bt_keys
      call read_config_from_toml_string("[sim]"//NL//"sim_type = 'ocean'"//NL// &
                                        "[ocean.thermo]"//NL//"enable_thermodynamics = "// &
                                        merge("true ", "false", thermo_on)//NL// &
                                        "[vcoord]"//NL//"vcoord_type = '"//vcoord//"'"//NL// &
                                        "[ocean.bt]"//NL//"split_scheme = '"//scheme//"'"//NL//bt_s//NL// &
                                        "[ocean.vmix]"//NL//vmix_keys//NL// &
                                        "[ocean.forcing]"//NL//forcing_keys//NL// &
                                        extra//NL// &
                                        "[ocean.diag]"//NL//"enabled = false"//NL// &
                                        "[output]"//NL//"output_to_file = false"//NL, cfg, ierr=ierr_read)
      if (ierr_read /= OCEAN_STATUS_OK) then
         ierr = -ierr_read - 1000
         return
      end if
      call validate_config(cfg, ierr)
   end function fw_mass_ierr

   subroutine test_rk3_envelope(error)
      !! What `split_scheme = "rk3"` accepts and refuses.  Every refused case
      !! differs from the accepted baseline by one knob, which `pred_corr` or
      !! `ssp_rk2` accepts.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: REFUSED = OCEAN_STATUS_ERR_CONFIG_VALIDATE
      character(len=*), parameter :: VOL_CFL = "[ocean.continuity]"//NL//"vol_cfl = true"//NL
      character(len=*), parameter :: WETDRY = "[ocean.wetdry]"//NL//"enable = true"//NL// &
                                     "[ocean.continuity]"//NL//"ppm_limit_pos = true"//NL
      character(len=*), parameter :: HALO = "auto_n_inner = true"//NL//"bt_halo = 4"
      character(len=*), parameter :: KPP = "use_kpp = true"

      call check(error, fw_mass_ierr("zstar", "rk3", KPP, "", .true., "") == OCEAN_STATUS_OK, "rk3 baseline")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "rk3", "dt_therm_ratio = 2"//NL//"diabatic_first = false", "", &
                                     .true., "") == OCEAN_STATUS_OK, "rk3 with the deferred thermo order")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "rk3", KPP, "", .true., VOL_CFL) == REFUSED, "refused: vol_cfl")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", KPP, "", .true., VOL_CFL) == OCEAN_STATUS_OK, &
                 "vol_cfl is accepted by pred_corr")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "rk3", KPP, "", .true., "", bt_keys=HALO) == REFUSED, "refused: bt_halo")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", KPP, "", .true., "", bt_keys=HALO) == OCEAN_STATUS_OK, &
                 "bt_halo is accepted by pred_corr")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("eulerian_z", "rk3", KPP, "", .true., "") == REFUSED, "refused: eulerian_z")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("eulerian_z", "ssp_rk2", KPP, "", .true., "") == OCEAN_STATUS_OK, &
                 "eulerian_z is accepted by ssp_rk2")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("sigma", "rk3", KPP, "", .true., WETDRY) == REFUSED, "refused: wet/dry")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("sigma", "ssp_rk2", KPP, "", .true., WETDRY) == OCEAN_STATUS_OK, &
                 "wet/dry is accepted by ssp_rk2")
   end subroutine test_rk3_envelope

   subroutine test_ab3_envelope(error)
      !! `split_scheme = "ab3"` has the envelope of `pred_corr`: it also
      !! accepts the two knobs `rk3` refuses.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: REFUSED = OCEAN_STATUS_ERR_CONFIG_VALIDATE
      character(len=*), parameter :: VOL_CFL = "[ocean.continuity]"//NL//"vol_cfl = true"//NL
      character(len=*), parameter :: WETDRY = "[ocean.wetdry]"//NL//"enable = true"//NL// &
                                     "[ocean.continuity]"//NL//"ppm_limit_pos = true"//NL
      character(len=*), parameter :: HALO = "auto_n_inner = true"//NL//"bt_halo = 4"
      character(len=*), parameter :: KPP = "use_kpp = true"

      call check(error, fw_mass_ierr("zstar", "ab3", KPP, "", .true., "") == OCEAN_STATUS_OK, "ab3 baseline")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "ab3", KPP, "", .true., VOL_CFL) == OCEAN_STATUS_OK, "ab3 with vol_cfl")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "ab3", KPP, "", .true., "", bt_keys=HALO) == OCEAN_STATUS_OK, &
                 "ab3 with bt_halo")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("eulerian_z", "ab3", KPP, "", .true., "") == REFUSED, "refused: eulerian_z")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("sigma", "ab3", KPP, "", .true., WETDRY) == REFUSED, "refused: wet/dry")
   end subroutine test_ab3_envelope

   subroutine test_freshwater_mass_envelope(error)
      !! `[ocean.forcing] freshwater = 'mass'`: what `validate_config` accepts and the holes it
      !! refuses by name.  Every refused case differs from the accepted baseline by ONE knob, and is
      !! refused by `validate_config` itself (a parse failure would not count).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: REFUSED = OCEAN_STATUS_ERR_CONFIG_VALIDATE
      character(len=*), parameter :: FW = "enable_components = true"//NL//"freshwater = 'mass'"
      character(len=*), parameter :: ICE = "[ocean.ice]"//NL//"enable = true"//NL//"scheme = 'cice'"//NL// &
                                     "hfreeze = 10.0"//NL//"dynamics = true"//NL//"transport = true"//NL
      character(len=*), parameter :: THERMO_UPD = "[ocean.ice_thermo]"//NL//"update_ocn_f = true"//NL
      character(len=*), parameter :: ICE_OK = ICE//THERMO_UPD// &
                                     "[ocean.psurf]"//NL//"enable = true"//NL//"ice_load = true"//NL

      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., "") == OCEAN_STATUS_OK, &
                 "baseline (zstar, pred_corr, components) accepted")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("sigma", "ssp_rk2", "use_kpp = true", FW, .true., "") == OCEAN_STATUS_OK, &
                 "ssp_rk2 + sigma accepted")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "dt_therm_ratio = 2"//NL//"diabatic_first = false"//NL// &
                                     "dt_tracer_advect_ratio = 2", FW, .true., "") == OCEAN_STATUS_OK, &
                 "the deferred thermo order (with windowed tracer advection) accepted")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "dt_therm_ratio = 2", FW, .true., "") == OCEAN_STATUS_OK, &
                 "dt_therm_ratio 2 in-stage accepted")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "dt_tracer_advect_ratio = 2", FW, .true., "") == REFUSED, &
                 "refused: windowed tracer advection without the deferred order")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "dt_therm_ratio = 2"//NL//"dt_tracer_advect_ratio = 2", FW, &
                                     .true., "") == REFUSED, "refused: windowed advection with diabatic_first = true")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("sigma", "ssp_rk2", "use_kpp = true", FW, .true., &
                                     "[ocean.wetdry]"//NL//"enable = true"//NL) == REFUSED, "refused: dynamic wet/dry")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., &
                                     "[ocean.ice]"//NL//"enable = true"//NL) == REFUSED, &
                 "refused: the SIS2-derived ice (its brine coupler has no mass slot)")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., &
                                     ICE) == REFUSED, &
                 "refused: CICE-port sea ice without update_ocn_f, the psurf seam and the ice load")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., &
                                     ICE_OK) == OCEAN_STATUS_OK, &
                 "accepted: CICE-port sea ice with update_ocn_f, the psurf seam and ice_load")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("sigma", "ssp_rk2", "use_kpp = true", FW, .true., ICE_OK) == OCEAN_STATUS_OK, &
                 "accepted: the same with ssp_rk2")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., &
                                     ICE// &
                                     "[ocean.psurf]"//NL//"enable = true"//NL//"ice_load = true"//NL) == REFUSED, &
                 "refused: sea ice under real mass without update_ocn_f (the ledger could not close)")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., &
                                     ICE// &
                                     THERMO_UPD// &
                                     "[ocean.psurf]"//NL//"enable = true"//NL) == REFUSED, &
                 "refused: sea ice under real mass without ice_load (a spurious flow at the ice edge)")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., &
                                     ICE// &
                                     THERMO_UPD) == REFUSED, &
                 "refused: sea ice under real mass without the psurf seam")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", "enable_components = true", .true., &
                                     ICE_OK) == REFUSED, "refused: ice_load without real mass (freshwater = 'none')")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", &
                                     "enable_components = true"//NL//"freshwater = 'virtual'", .true., ICE_OK) == REFUSED, &
                 "refused: ice_load with freshwater = 'virtual'")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., &
                                     "[ocean.psurf]"//NL//"enable = true"//NL//"ice_load = true"//NL) == REFUSED, &
                 "refused: ice_load with no sea ice")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., &
                                     ICE// &
                                     THERMO_UPD// &
                                     "[ocean.psurf]"//NL//"ice_load = true"//NL) == REFUSED, &
                 "refused: ice_load without [ocean.psurf] enable")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., &
                                     "[ocean.psurf]"//NL//"enable = true"//NL//"atm_load = true"//NL) == REFUSED, &
                 "refused: atm_load without the bulk forcing (its only writer)")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., &
                                     "[ocean.psurf]"//NL//"atm_load = true"//NL) == REFUSED, &
                 "refused: atm_load without [ocean.psurf] enable")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW//NL//"fw_evap_cfl_limit = 0.0", &
                                     .true., "") == REFUSED, "refused: fw_evap_cfl_limit = 0")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW//NL//"fw_evap_cfl_limit = 1.01", &
                                     .true., "") == REFUSED, "refused: fw_evap_cfl_limit > 1")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW//NL//"fw_evap_cfl_limit = 1.0", &
                                     .true., "") == REFUSED, "refused: fw_evap_cfl_limit = 1 (it could empty a layer)")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW//NL//"fw_evap_cfl_limit = 0.99", &
                                     .true., "") == OCEAN_STATUS_OK, "fw_evap_cfl_limit = 0.99 accepted")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., "", &
                                     bt_keys="n_inner = 0") == REFUSED, &
                 "refused: the unsplit solver (no remap, no bt_eta re-derive)")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., "", &
                                     bt_keys="n_inner = 4") == OCEAN_STATUS_OK, "accepted: an explicit n_inner >= 1")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("eulerian_z", "ssp_rk2", "use_kpp = true", FW, .true., "") == REFUSED, &
                 "refused: eulerian_z (the remap cannot return the volume)")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("lagrangian", "ssp_rk2", "use_kpp = true", FW, .true., "") == REFUSED, &
                 "refused: lagrangian (no remap, the top layer would grow without bound)")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .false., "") == REFUSED, &
                 "refused: thermodynamics off")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", "freshwater = 'mass'", .true., "") &
                 == REFUSED, "refused: without the component set")
      if (allocated(error)) return
      call check(error, fw_mass_ierr("zstar", "pred_corr", "use_kpp = true", FW, .true., &
                                     "[ocean.cavity_dyn]"//NL//"enable = true"//NL//"draft_config = 'linear'"//NL// &
                                     "draft_depth = 100.0"//NL//"draft_slope = -1.0e-3"//NL// &
                                     "draft_x0 = 0.0"//NL//"h_min_cavity = 50.0"//NL) == REFUSED, "refused: the ice-shelf cavity")
   end subroutine test_freshwater_mass_envelope

   function atm_forcing_baseline(grid_config, dataovr_block, bulk_enable) result(doc)
      !! A minimal otherwise-valid `[ocean.atm_forcing]` TOML document
      !! (enable_components, start_date, all nine filelists set) with
      !! `grid_config`, an optional single `[ocean.dataovr]` table text,
      !! and the `[ocean.bulk_flux] enable` value all parameterised --
      !! the C2c-1 tests mutate the parsed `config_t` one field at a time
      !! rather than writing a second copy of a table (the schema parser
      !! refuses a duplicate).
      character(len=*), intent(in) :: grid_config, dataovr_block
      logical, intent(in) :: bulk_enable
      character(len=:), allocatable :: doc

      doc = "[sim]"//NL//"sim_type = 'ocean'"//NL// &
            "[grid]"//NL//"nx = 24"//NL//"ny = 16"//NL//"nghost = 3"//NL//"dx = 1.0"//NL//"dy = 1.0"//NL// &
            "[time]"//NL//"start_date = '1958-01-01'"//NL// &
            "[ocean.grid]"//NL//"grid_config = '"//trim(grid_config)//"'"//NL//"lon_west = 0.0"//NL// &
            "lat_south = 0.0"//NL// &
            "[ocean.forcing]"//NL//"enable_components = true"//NL// &
            "[ocean.atm_forcing]"//NL//"enable = true"//NL// &
            "filelist_tas = 'a.txt'"//NL//"filelist_huss = 'a.txt'"//NL//"filelist_uas = 'a.txt'"//NL// &
            "filelist_vas = 'a.txt'"//NL//"filelist_psl = 'a.txt'"//NL//"filelist_rlds = 'a.txt'"//NL// &
            "filelist_rsds = 'a.txt'"//NL//"filelist_prra = 'a.txt'"//NL//"filelist_prsn = 'a.txt'"//NL
      if (bulk_enable) then
         doc = doc//"[ocean.bulk_flux]"//NL//"enable = true"//NL
      else
         doc = doc//"[ocean.bulk_flux]"//NL//"enable = false"//NL
      end if
      if (len_trim(dataovr_block) > 0) doc = doc//trim(dataovr_block)//NL
   end function atm_forcing_baseline

   subroutine test_roquet_rho_insitu_pgf_accepted(error)
      !! `eos='roquet_rho'` with the FV-MOM6 in-situ density PGF (the
      !! default) now has its own factored in-situ PCM + reconstruction
      !! kernels (mirroring the Wright and Roquet-SpV paths), so the
      !! combination VALIDATES with the default `insitu_density=.true.`.
      !! `insitu_density=.false.` (explicit opt-in to the potential-density
      !! integral) and `roquet_spv` both still validate too.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr
      character(len=*), parameter :: HEAD = "[sim]"//NL//"sim_type = 'ocean'"//NL

      call read_config_from_toml_string(HEAD//"[ocean.eos]"//NL//"eos = 'roquet_rho'"//NL// &
                                        "[ocean.pgf]"//NL//"form = 'fv_mom6'"//NL, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "roquet_rho + fv_mom6 input must parse")
      if (allocated(error)) return
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "roquet_rho + fv_mom6 in-situ PGF (default insitu_density) must validate")
      if (allocated(error)) return

      call read_config_from_toml_string(HEAD//"[ocean.eos]"//NL//"eos = 'roquet_rho'"//NL// &
                                        "[ocean.pgf]"//NL//"form = 'fv_mom6'"//NL//"insitu_density = false"//NL, &
                                        cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "roquet_rho + fv_mom6 with insitu_density=false must validate")
      if (allocated(error)) return

      call read_config_from_toml_string(HEAD//"[ocean.eos]"//NL//"eos = 'roquet_spv'"//NL// &
                                        "[ocean.pgf]"//NL//"form = 'fv_mom6'"//NL, cfg, ierr=ierr)
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "roquet_spv + fv_mom6 in-situ PGF must validate")
   end subroutine test_roquet_rho_insitu_pgf_accepted

   subroutine test_atm_forcing_prereq_codes(error)
      !! C2c-1: every `[ocean.atm_forcing] enable` prerequisite, one at a
      !! time, through the pure `atm_forcing_prereq_code` (independent of the
      !! NetCDF build and of the not-yet-wired refusal, so this runs on every
      !! toolchain). The spherical baseline passes; each single mutation is
      !! refused with its own code; a coexisting dataovr `salt` file passes.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: base, cfg
      integer :: ierr

      ierr = -999
      call read_config_from_toml_string(atm_forcing_baseline("spherical", "", .true.), base, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "atm_forcing baseline must parse")
      if (allocated(error)) return
      call check(error, atm_forcing_prereq_code(base) == ATM_PREREQ_OK, &
                 "atm_forcing spherical baseline must meet every prerequisite")
      if (allocated(error)) return

      cfg = base
      cfg%start_date = ""
      call check(error, atm_forcing_prereq_code(cfg) == ATM_PREREQ_START_DATE, "blank start_date")
      if (allocated(error)) return
      cfg = base
      cfg%ocean%forcing%enable_components = .false.
      call check(error, atm_forcing_prereq_code(cfg) == ATM_PREREQ_COMPONENTS, "enable_components off")
      if (allocated(error)) return
      cfg = base
      cfg%ocean%grid%grid_config = "cartesian"
      call check(error, atm_forcing_prereq_code(cfg) == ATM_PREREQ_CARTESIAN, "cartesian grid")
      if (allocated(error)) return
      cfg = base
      cfg%ocean%atm_forcing%filelist_rsds = ""
      call check(error, atm_forcing_prereq_code(cfg) == ATM_PREREQ_FILELIST, "blank filelist_rsds")
      if (allocated(error)) return
      cfg = base
      cfg%ocean%thermo%sw_pen_frac = 0.5_wp
      cfg%ocean%thermo%sw_source = "net_heat"
      call check(error, atm_forcing_prereq_code(cfg) == ATM_PREREQ_SW_SOURCE, &
                 "sw_pen_frac > 0 with sw_source='net_heat'")
      if (allocated(error)) return
      cfg = base
      cfg%ocean%dataovr%tau_x%file = "a.nc"
      call check(error, atm_forcing_prereq_code(cfg) == ATM_PREREQ_DATAOVR, "dataovr tau_x file set")
      if (allocated(error)) return
      cfg = base
      cfg%ocean%dataovr%salt%file = "a.nc"
      call check(error, atm_forcing_prereq_code(cfg) == ATM_PREREQ_OK, &
                 "a dataovr salt file may coexist with atm forcing")
      if (allocated(error)) return
      cfg = base
      cfg%ocean%bulk_flux%enable = .false.
      call check(error, atm_forcing_prereq_code(cfg) == ATM_PREREQ_BULK_FLUX, "bulk_flux enable off")
      if (allocated(error)) return
      cfg = base
      cfg%ocean%bulk_flux%n_iter = 0
      call check(error, atm_forcing_prereq_code(cfg) == ATM_PREREQ_N_ITER, "bulk_flux n_iter = 0")
      if (allocated(error)) return
      cfg = base
      cfg%ocean%atm_forcing%orb_year = 2000
      call check(error, atm_forcing_prereq_code(cfg) == ATM_PREREQ_ORB_YEAR, "non-default orb_year")
   end subroutine test_atm_forcing_prereq_codes

   subroutine test_atm_forcing_wired_accepted(error)
      !! C2c-3a: both the atm-state provider (`atm_state_update`) and the
      !! ocean bulk-flux consumer (`bulk_forcing_apply`) are wired into the
      !! engine, so the atm_forcing baseline -- every `atm_forcing_prereq_code`
      !! prerequisite met, which already requires `[ocean.bulk_flux]
      !! enable` -- is now ACCEPTED on a NetCDF build (on a no-NetCDF build
      !! the explicit `RDB_ENABLE_NETCDF=ON` requirement still refuses it).
      !! `[ocean.bulk_flux] enable` on its OWN (no atm provider) is still
      !! refused -- it has no atmospheric state to act on standalone -- with
      !! its own honest message, not the old generic "not yet wired" one.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr

      ierr = -999
      call read_config_from_toml_string(atm_forcing_baseline("spherical", "", .true.), cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "atm_forcing baseline must parse")
      if (allocated(error)) return
      call validate_config(cfg, ierr=ierr)
#ifdef RDB_NO_NETCDF
      call check(error, ierr /= OCEAN_STATUS_OK, &
                 "atm_forcing enable=true must still be refused on a no-NetCDF build")
#else
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "atm_forcing enable=true with every prerequisite met must now validate (C2c-3a)")
#endif
      if (allocated(error)) return

      ierr = -999
      call read_config_from_toml_string("[sim]"//NL//"sim_type = 'ocean'"//NL// &
                                        "[ocean.bulk_flux]"//NL//"enable = true"//NL, &
                                        cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "bulk_flux-only input must parse")
      if (allocated(error)) return
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, &
                 "bulk_flux enable=true on its own (no atm provider) must still be refused")
   end subroutine test_atm_forcing_wired_accepted

   subroutine test_missing_file(error)
      !! A missing input file is refused (never silently defaulted); the
      !! empty-string TOML entry is the way to ask for pure defaults.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr

      call read_config("nonexistent_file_12345.toml", cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_ERR_CONFIG_PARSE, "a missing file must be refused")
      if (allocated(error)) return

      call read_config_from_toml_string("", cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the empty document is accepted")
      if (allocated(error)) return
      call check(error, cfg%nx == 200, "nx keeps its default on the empty document")
      if (allocated(error)) return
      call check(error, abs(cfg%cfl - 0.45_wp) < 1.0e-15_wp, &
                 "cfl keeps its default on the empty document")
   end subroutine test_missing_file

   subroutine test_diag_requests_z(error)
      !! `:z` output without `z_levels` passed the configure check and then segfaulted: the predicate
      !! `validate_config` refuses on must see `:z` in any position, and must not see `:zstar` or `:z*`.
      type(error_type), allocatable, intent(out) :: error

      call check(error, diag_requests_z("vmo:z") .and. diag_requests_z("SSH vmo:Z:mean:as=vmo_z") .and. &
                 diag_requests_z("vmo:mean:z,umo"), "':z' must be seen in any position")
      if (allocated(error)) return
      call check(error,.not. (diag_requests_z("") .or. diag_requests_z("temperature:zstar u:z*:mean zoo:mean")), &
                 "':zstar', ':z*' and names must not count as ':z'")
   end subroutine test_diag_requests_z

   subroutine test_diag_density_requires_rho_levels(error)
      !! PR-9 §9.5 / §5B guard.  Density bins have no auto-fill (unlike
      !! sigma/z*), so the config-time predicate `diag_density_levels_ok`
      !! must reject vgrid='density' (or a ':density'/':rho' diags entry)
      !! with no/non-monotone/oversized rho_levels, and accept a valid
      !! increasing list.  `validate_config` calls this predicate and
      !! `error stop`s on failure — tested here at the predicate level
      !! (the house pattern: `si_bc_supported`/`lateral_closure_is_implemented`)
      !! rather than by exercising the fatal `error stop` path.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: levels(MAX_OCEAN_DIAG_Z_LEVELS)
      real(wp) :: oversized(MAX_OCEAN_DIAG_Z_LEVELS + 1)

      checks: block
         ! Density not requested at all -> always ok, regardless of levels.
         levels = -1.0_wp
         call check(error, diag_density_levels_ok("layer", "", 0, levels), &
                    "density not requested => no constraint")
         if (allocated(error)) exit checks

         ! vgrid='density' with n_rho_levels = 0 -> reject.
         call check(error,.not. diag_density_levels_ok("density", "", 0, levels), &
                    "vgrid='density' with n_rho_levels=0 must be rejected")
         if (allocated(error)) exit checks

         ! Per-diagnostic ':density' attribute (vgrid stays 'layer') with
         ! n_rho_levels = 0 -> also reject.
         call check(error,.not. diag_density_levels_ok("layer", "temperature:density", 0, levels), &
                    "diags ':density' with n_rho_levels=0 must be rejected")
         if (allocated(error)) exit checks

         ! ':rho' spelling triggers the same requirement.
         call check(error,.not. diag_density_levels_ok("layer", "salinity:rho", 0, levels), &
                    "diags ':rho' with n_rho_levels=0 must be rejected")
         if (allocated(error)) exit checks

         ! Non-monotone rho_levels -> reject.
         levels(1:3) = [1024.0_wp, 1023.0_wp, 1025.0_wp]
         call check(error,.not. diag_density_levels_ok("density", "", 3, levels), &
                    "non-monotone rho_levels must be rejected")
         if (allocated(error)) exit checks

         ! Oversized n_rho_levels (> MAX_OCEAN_DIAG_Z_LEVELS) -> reject.
         oversized = 0.0_wp
         oversized(1) = 1020.0_wp
         call check(error,.not. diag_density_levels_ok("density", "", &
                                                       MAX_OCEAN_DIAG_Z_LEVELS + 1, oversized), &
                    "n_rho_levels > MAX_OCEAN_DIAG_Z_LEVELS must be rejected")
         if (allocated(error)) exit checks

         ! Valid strictly-increasing list -> accept.
         levels(1:4) = [1021.0_wp, 1022.5_wp, 1024.0_wp, 1027.0_wp]
         call check(error, diag_density_levels_ok("density", "", 4, levels), &
                    "valid strictly-increasing rho_levels must be accepted")
      end block checks
   end subroutine test_diag_density_requires_rho_levels

end module test_config
