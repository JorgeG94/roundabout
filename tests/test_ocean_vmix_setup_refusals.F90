!! Configure-time refusal battery for the vmix-group `configure_ocean_*`
!! bodies in `rdb_ocean_setup_vmix`: every fail-loud guard no other test
!! reaches, one knob per case, via three idioms:
!!
!!   * engine-level: the case TOML parses AND passes `validate_config`
!!     (both asserted), then `engine_setup` must fail with the guard's
!!     message on the error ring (`error_ring_get(0)` is the freshest push).
!!     A failed setup leaves nothing to tear down (no finalizer; scope exit
!!     frees the partial state). Two canary cases pin that both base recipes
!!     set up clean, so a wrong-order failure cannot pass for the guard.
!!   * mutation: guards shadowed by the parser schema or `validate_config`
!!     are reached by mutating the parsed config between validate and setup
!!     (`dt_tracer_advect_ratio` schema min 1; `vertex_geomean_kdmin` schema
!!     min 0; `at_vertex`'s nghost, shadowed by the reconstruction rung gate).
!!   * bare-state: guards shadowed by `validate_config` but firing before
!!     the first state/grid dereference call the configure directly on a
!!     default `ocean_state_t` (the Henyey pair; the EPBL enum tags, which
!!     need a post-parse string overwrite since TOML enums reject bad names).
!!
!! The lateral configures run epbl -> kappa_shear -> tidal_mixing -> bbl ->
!! conv -> ddiff -> foxkemper, ONE closure enabled per case, so each case
!! fails in the configure under test and nowhere earlier. Tidal-mixing cases
!! use the spherical base (the closure, like Henyey, needs a non-cartesian
!! grid); everything else is cartesian.
module test_ocean_vmix_setup_refusals
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_constants, only: wp
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_exit_data, engine_teardown
   use rdb_ocean_state, only: ocean_state_t
   use rdb_ocean_setup, only: configure_ocean_vmix, configure_ocean_epbl
   use rdb_error_ring, only: error_ring_clear, error_ring_get
   use rdb_grid, only: hgrid_t
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   implicit none
   private

   public :: collect_ocean_vmix_setup_refusals_tests

   character(len=1), parameter :: NL = new_line("a")

   logical :: comm_inited = .false.

contains

   subroutine collect_ocean_vmix_setup_refusals_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("cartesian_base_setups_clean", &
                               test_cartesian_base_setups_clean), &
                  new_unittest("spherical_base_setups_clean", &
                               test_spherical_base_setups_clean), &
                  new_unittest("isopycnal_floor_needs_angstrom", &
                               test_isopycnal_floor_needs_angstrom), &
                  new_unittest("isopycnal_floor_needs_lagrangian", &
                               test_isopycnal_floor_needs_lagrangian), &
                  new_unittest("vmix_dt_ratios_not_integer_multiple", &
                               test_vmix_dt_ratios_not_integer_multiple), &
                  new_unittest("vmix_dt_tracer_ratio_zero", &
                               test_vmix_dt_tracer_ratio_zero), &
                  new_unittest("vmix_henyey_profile_exclusive", &
                               test_vmix_henyey_profile_exclusive), &
                  new_unittest("vmix_henyey_needs_non_cartesian", &
                               test_vmix_henyey_needs_non_cartesian), &
                  new_unittest("epbl_rivermix_depth_negative", &
                               test_epbl_rivermix_depth_negative), &
                  new_unittest("epbl_rivermix_without_enable", &
                               test_epbl_rivermix_without_enable), &
                  new_unittest("epbl_rivermix_needs_runoff", &
                               test_epbl_rivermix_needs_runoff), &
                  new_unittest("epbl_needs_use_closure", &
                               test_epbl_needs_use_closure), &
                  new_unittest("epbl_needs_thermodynamics", &
                               test_epbl_needs_thermodynamics), &
                  new_unittest("epbl_translay_scale_range", &
                               test_epbl_translay_scale_range), &
                  new_unittest("epbl_max_shear_refuses_kpp", &
                               test_epbl_max_shear_refuses_kpp), &
                  new_unittest("epbl_bad_mstar_scheme", &
                               test_epbl_bad_mstar_scheme), &
                  new_unittest("epbl_bad_vel_scale_scheme", &
                               test_epbl_bad_vel_scale_scheme), &
                  new_unittest("epbl_bad_combine_tag", &
                               test_epbl_bad_combine_tag), &
                  new_unittest("epbl_bad_lt_scheme", &
                               test_epbl_bad_lt_scheme), &
                  new_unittest("foxkemper_needs_epbl", &
                               test_foxkemper_needs_epbl), &
                  new_unittest("foxkemper_resolution_taper_unavailable", &
                               test_foxkemper_resolution_taper_unavailable), &
                  new_unittest("foxkemper_tail_dh_deferred", &
                               test_foxkemper_tail_dh_deferred), &
                  new_unittest("kshear_needs_use_closure", &
                               test_kshear_needs_use_closure), &
                  new_unittest("kshear_needs_thermodynamics", &
                               test_kshear_needs_thermodynamics), &
                  new_unittest("kshear_ri_crit_zero", &
                               test_kshear_ri_crit_zero), &
                  new_unittest("kshear_at_vertex_needs_nghost", &
                               test_kshear_at_vertex_needs_nghost), &
                  new_unittest("kshear_kappa_0_zero", &
                               test_kshear_kappa_0_zero), &
                  new_unittest("kshear_tol_err_zero", &
                               test_kshear_tol_err_zero), &
                  new_unittest("kshear_prandtl_turb_zero", &
                               test_kshear_prandtl_turb_zero), &
                  new_unittest("kshear_kdmin_negative", &
                               test_kshear_kdmin_negative), &
                  new_unittest("tidal_needs_use_closure", &
                               test_tidal_needs_use_closure), &
                  new_unittest("tidal_needs_thermodynamics", &
                               test_tidal_needs_thermodynamics), &
                  new_unittest("tidal_zeta_zero", &
                               test_tidal_zeta_zero), &
                  new_unittest("tidal_prandtl_tidal_zero", &
                               test_tidal_prandtl_tidal_zero), &
                  new_unittest("tidal_polzin_needs_e_compute", &
                               test_tidal_polzin_needs_e_compute), &
                  new_unittest("tidal_polzin_scale_factor_zero", &
                               test_tidal_polzin_scale_factor_zero), &
                  new_unittest("tidal_file_source_needs_e_compute", &
                               test_tidal_file_source_needs_e_compute), &
                  new_unittest("tidal_file_source_needs_path", &
                               test_tidal_file_source_needs_path), &
                  new_unittest("bbl_needs_use_closure", &
                               test_bbl_needs_use_closure), &
                  new_unittest("bbl_needs_thermodynamics", &
                               test_bbl_needs_thermodynamics), &
                  new_unittest("bbl_effic_negative", &
                               test_bbl_effic_negative), &
                  new_unittest("conv_needs_use_closure", &
                               test_conv_needs_use_closure), &
                  new_unittest("conv_needs_thermodynamics", &
                               test_conv_needs_thermodynamics), &
                  new_unittest("conv_kd_conv_negative", &
                               test_conv_kd_conv_negative), &
                  new_unittest("conv_prandtl_conv_zero", &
                               test_conv_prandtl_conv_zero), &
                  new_unittest("ddiff_needs_use_closure", &
                               test_ddiff_needs_use_closure), &
                  new_unittest("ddiff_needs_thermodynamics", &
                               test_ddiff_needs_thermodynamics), &
                  new_unittest("ddiff_strat_param_max_one", &
                               test_ddiff_strat_param_max_one), &
                  new_unittest("ddiff_kappa_ddiff_s_negative", &
                               test_ddiff_kappa_ddiff_s_negative) &
                  ]
   end subroutine collect_ocean_vmix_setup_refusals_tests

   subroutine ensure_comm()
      !! Same reasoning as the budget-sponge exemplar: on an
      !! `RDB_ENABLE_MPI=ON` build the first collective in `engine_setup`
      !! hits `MPI_Comm_f2c` before `MPI_Init` without this.
      !! No-op-equivalent on the single-rank backend.  Finalised by the
      !! shared per-test main.
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine ensure_comm

   function cartesian_nml(extra) result(nml)
      !! Minimal cartesian all-wall engine case: parses, validates and
      !! sets up cleanly, so any refusal is the case's own knob.  pred_corr
      !! because the vmix dt-ratio case needs the deferred-thermo order;
      !! default vcoord (not lagrangian) because the isopycnal-floor cases
      !! must fail the lagrangian guard.
      character(len=*), intent(in) :: extra
      character(len=:), allocatable :: nml
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 2700.0"//NL// &
            "dt_fixed = 900.0"//NL// &
            "[grid]"//NL// &
            "nx = 12"//NL// &
            "ny = 10"//NL// &
            "nghost = 3"//NL// &
            "dx = 20000.0"//NL// &
            "dy = 20000.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 4"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = 12.0"//NL// &
            "initial_salinity = 35.0"//NL// &
            "T_init_surface = 20.0"//NL// &
            "T_init_bottom = 4.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = 1.0e-4"//NL// &
            "wind_stress_x = 0.05"//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "flat"'//NL// &
            "max_depth = 500.0"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            'split_scheme = "pred_corr"'//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL// &
            extra
   end function cartesian_nml

   function spherical_nml(extra) result(nml)
      !! The body-tide exemplar's spherical sigma box minus the tide: the
      !! non-cartesian grid the tidal-mixing closure requires (cartesian is
      !! refused at validate for it, which would shadow the configure-time
      !! guards under test).
      character(len=*), intent(in) :: extra
      character(len=:), allocatable :: nml
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 2700.0"//NL// &
            "dt_fixed = 900.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 4"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = 12.0"//NL// &
            "initial_salinity = 35.0"//NL// &
            "T_init_surface = 20.0"//NL// &
            "T_init_bottom = 4.0"//NL// &
            "[grid]"//NL// &
            "nx = 12"//NL// &
            "ny = 10"//NL// &
            "nghost = 3"//NL// &
            "dx = 0.25"//NL// &
            "dy = 0.25"//NL// &
            "[ocean.grid]"//NL// &
            'grid_config = "spherical"'//NL// &
            "lon_west = 20.0"//NL// &
            "lat_south = -30.0"//NL// &
            "rad_earth = 6.371e6"//NL// &
            'coriolis_scheme = "planetary"'//NL// &
            "[physics]"//NL// &
            "wind_stress_x = 0.0"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "flat"'//NL// &
            "max_depth = 500.0"//NL// &
            "[ocean.bc]"//NL// &
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            'split_scheme = "pred_corr"'//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL// &
            extra
   end function spherical_nml

   function minimal_nml(extra) result(nml)
      !! Bare-configure cases never touch the engine: the same parse-proven
      !! skeleton as the BBL-mixing fail-loud test.
      character(len=*), intent(in) :: extra
      character(len=:), allocatable :: nml
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[grid]"//NL// &
            "nx = 4"//NL// &
            "ny = 4"//NL// &
            "dx = 2000.0"//NL// &
            "dy = 2000.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 3"//NL// &
            "[time]"//NL// &
            "t_end = 3600.0"//NL// &
            "dt_fixed = 300.0"//NL// &
            extra
   end function minimal_nml

   subroutine expect_setup_refusal(error, nml, substr, label)
      !! Engine-level idiom: parse (asserted), validate_config ACCEPTS
      !! (asserted -- the configure-time guard is what must fire), then
      !! engine_setup fails with `substr` in the freshest ring message.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: nml, substr, label
      type(config_t) :: cfg
      integer :: ierr

      call ensure_comm()
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, label//" TOML parse failed")
      if (allocated(error)) return
      call validate_config(cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, &
                 label//" validate_config refused a case meant to fail at configure time")
      if (allocated(error)) return
      call expect_engine_fail(error, cfg, substr, label)
   end subroutine expect_setup_refusal

   subroutine expect_engine_fail(error, cfg, substr, label)
      !! Tail of the engine-level idiom for the mutation cases, which hand
      !! in an already parsed/validated/mutated config.  After a failed
      !! setup there is nothing to enter or tear down: no finalizer, the
      !! scope exit deallocates the partial engine.
      type(error_type), allocatable, intent(out) :: error
      type(config_t), intent(inout) :: cfg
      character(len=*), intent(in) :: substr, label
      type(ocean_engine_t) :: engine
      character(len=:), allocatable :: msg
      integer :: ierr

      call ensure_comm()
      call error_ring_clear()
      call engine_setup(engine, cfg, ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, &
                 label//" engine_setup succeeded but must fail loud")
      if (allocated(error)) return
      msg = trim(error_ring_get(0))
      call check(error, index(msg, substr) > 0, label//" wrong refusal; got: "//msg)
   end subroutine expect_engine_fail

   subroutine expect_vmix_refusal_bare(error, nml, substr, label)
      !! Direct `configure_ocean_vmix` on a default state: both Henyey
      !! guards fire before the first state allocation (the smooth-scratch
      !! reserve and the BBL glue), so no engine is needed.
      !! `validate_config` is skipped on purpose: its own Henyey gates
      !! shadow these paths.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: nml, substr, label
      type(config_t) :: cfg
      type(ocean_state_t) :: st
      character(len=:), allocatable :: msg
      integer :: ierr

      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, label//" TOML parse failed")
      if (allocated(error)) return
      call error_ring_clear()
      call configure_ocean_vmix(cfg, st, 1, ierr=ierr)
      msg = trim(error_ring_get(0))
      call check(error, ierr /= OCEAN_STATUS_OK .and. index(msg, substr) > 0, &
                 label//" wrong refusal; got: "//msg)
   end subroutine expect_vmix_refusal_bare

   subroutine expect_epbl_enum_refusal(error, nml, field, substr, label)
      !! Direct `configure_ocean_epbl` with an enum string overwritten
      !! post-parse (the TOML enums only accept valid spellings).  The
      !! unknown-tag guards fire before the first grid touch, so a default
      !! `ocean_state_t`/`hgrid_t` pair is safe.  `validate_config` is
      !! skipped: its enum gates shadow these paths.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: nml, substr, label
      integer, intent(in) :: field
      type(config_t) :: cfg
      type(ocean_state_t) :: st
      type(hgrid_t) :: grid
      character(len=:), allocatable :: msg
      integer :: ierr

      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, label//" TOML parse failed")
      if (allocated(error)) return
      select case (field)
      case (1)
         cfg%ocean%epbl%mstar_scheme = "no_such_scheme"
      case (2)
         cfg%ocean%epbl%vel_scale_scheme = "no_such_scheme"
      case (3)
         cfg%ocean%epbl%combine = "no_such_mode"
      case (4)
         cfg%ocean%epbl%lt_scheme = "no_such_scheme"
      end select
      call error_ring_clear()
      call configure_ocean_epbl(cfg, st, grid, 1, ierr)
      msg = trim(error_ring_get(0))
      call check(error, ierr /= OCEAN_STATUS_OK .and. index(msg, substr) > 0, &
                 label//" wrong refusal; got: "//msg)
   end subroutine expect_epbl_enum_refusal

   ! ------------------------------------------------------------------
   ! Base canaries: both recipes must set up clean, or every later
   ! "refusal" is suspect.
   ! ------------------------------------------------------------------
   subroutine test_cartesian_base_setups_clean(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      integer :: ierr

      call ensure_comm()
      call read_config_from_toml_string(cartesian_nml(""), cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "cartesian base: parse")
      if (allocated(error)) return
      call validate_config(cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "cartesian base: validate_config")
      if (allocated(error)) return
      call engine_setup(engine, cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "cartesian base: engine_setup")
      if (allocated(error)) return
      call engine_enter_data(engine, cfg)
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine test_cartesian_base_setups_clean

   subroutine test_spherical_base_setups_clean(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      integer :: ierr

      call ensure_comm()
      call read_config_from_toml_string(spherical_nml(""), cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "spherical base: parse")
      if (allocated(error)) return
      call validate_config(cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "spherical base: validate_config")
      if (allocated(error)) return
      call engine_setup(engine, cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "spherical base: engine_setup")
      if (allocated(error)) return
      call engine_enter_data(engine, cfg)
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine test_spherical_base_setups_clean

   ! ------------------------------------------------------------------
   ! [ocean.isopycnal]: the conservative-floor guards in configure_ocean_drag
   ! ------------------------------------------------------------------
   subroutine test_isopycnal_floor_needs_angstrom(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.isopycnal]"//NL// &
                                "conservative_floor = true"//NL), &
                                "conservative_floor=true requires", &
                                "isopycnal floor without angstrom:")
   end subroutine test_isopycnal_floor_needs_angstrom

   subroutine test_isopycnal_floor_needs_lagrangian(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.isopycnal]"//NL// &
                                "conservative_floor = true"//NL// &
                                "angstrom_h = 1.0e-3"//NL), &
                                "is only valid with vcoord_type='lagrangian'", &
                                "isopycnal floor on non-lagrangian:")
   end subroutine test_isopycnal_floor_needs_lagrangian

   ! ------------------------------------------------------------------
   ! [ocean.vmix]: dt-ratio guards + the Henyey background pair
   ! ------------------------------------------------------------------
   subroutine test_vmix_dt_ratios_not_integer_multiple(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.vmix]"//NL// &
                                "dt_therm_ratio = 3"//NL// &
                                "dt_tracer_advect_ratio = 2"//NL// &
                                "diabatic_first = false"//NL), &
                                "must be an integer multiple of dt_tracer_advect_ratio", &
                                "vmix dt_therm_ratio=3 dt_tracer_advect_ratio=2:")
   end subroutine test_vmix_dt_ratios_not_integer_multiple

   subroutine test_vmix_dt_tracer_ratio_zero(error)
      !! The schema minimum of 1 shadows the guard, so mutate past
      !! validate_config.  Still engine-level (not bare-state) because
      !! configure_ocean_vmix dereferences h_layer at the BBL glue before
      !! this guard fires.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr

      call ensure_comm()
      call read_config_from_toml_string(cartesian_nml(""), cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "vmix dt_tracer_ratio=0: parse")
      if (allocated(error)) return
      call validate_config(cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "vmix dt_tracer_ratio=0: validate_config")
      if (allocated(error)) return
      cfg%ocean%vmix%dt_tracer_advect_ratio = 0
      call expect_engine_fail(error, cfg, "dt_tracer_advect_ratio must be >= 1", &
                              "vmix dt_tracer_ratio=0:")
   end subroutine test_vmix_dt_tracer_ratio_zero

   subroutine test_vmix_henyey_profile_exclusive(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_vmix_refusal_bare(error, minimal_nml( &
                                    "[ocean.vmix]"//NL// &
                                    "bkgnd_henyey = true"//NL// &
                                    "bkgnd_profile = true"//NL), &
                                    "bkgnd_henyey and bkgnd_profile", &
                                    "vmix henyey + profile:")
   end subroutine test_vmix_henyey_profile_exclusive

   subroutine test_vmix_henyey_needs_non_cartesian(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_vmix_refusal_bare(error, minimal_nml( &
                                    "[ocean.vmix]"//NL// &
                                    "bkgnd_henyey = true"//NL), &
                                    "requires a non-cartesian", &
                                    "vmix henyey on cartesian:")
   end subroutine test_vmix_henyey_needs_non_cartesian

   ! ------------------------------------------------------------------
   ! [ocean.epbl]
   ! ------------------------------------------------------------------
   subroutine test_epbl_rivermix_depth_negative(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.epbl]"//NL// &
                                "rivermix_depth = -10.0"//NL), &
                                "rivermix_depth must be finite and >= 0", &
                                "epbl rivermix_depth = -10:")
   end subroutine test_epbl_rivermix_depth_negative

   subroutine test_epbl_rivermix_without_enable(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.epbl]"//NL// &
                                "rivermix_depth = 10.0"//NL), &
                                "rivermix_depth > 0 requires enable=true", &
                                "epbl rivermix_depth without enable:")
   end subroutine test_epbl_rivermix_without_enable

   subroutine test_epbl_rivermix_needs_runoff(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.epbl]"//NL// &
                                "enable = true"//NL// &
                                "rivermix_depth = 10.0"//NL), &
                                "needs a runoff source", &
                                "epbl rivermix_depth without runoff:")
   end subroutine test_epbl_rivermix_needs_runoff

   subroutine test_epbl_needs_use_closure(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.epbl]"//NL// &
                                "enable = true"//NL// &
                                "[ocean.vmix]"//NL// &
                                "use_closure = false"//NL), &
                                "use_closure=true (EPBL folds", &
                                "epbl without use_closure:")
   end subroutine test_epbl_needs_use_closure

   subroutine test_epbl_needs_thermodynamics(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.epbl]"//NL// &
                                "enable = true"//NL// &
                                "[ocean.thermo]"//NL// &
                                "enable_thermodynamics = false"//NL), &
                                "active thermodynamics (EPBL reads T, S)", &
                                "epbl without thermodynamics:")
   end subroutine test_epbl_needs_thermodynamics

   subroutine test_epbl_translay_scale_range(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.epbl]"//NL// &
                                "enable = true"//NL// &
                                "mld_iteration = true"//NL// &
                                "translay_scale = 1.0"//NL), &
                                "translay_scale must be in", &
                                "epbl translay_scale = 1.0:")
   end subroutine test_epbl_translay_scale_range

   subroutine test_epbl_max_shear_refuses_kpp(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.epbl]"//NL// &
                                "enable = true"//NL// &
                                'combine = "max_shear"'//NL// &
                                "[ocean.vmix]"//NL// &
                                "use_kpp = true"//NL), &
                                "combine='max_shear' is refused", &
                                "epbl max_shear with use_kpp:")
   end subroutine test_epbl_max_shear_refuses_kpp

   subroutine test_epbl_bad_mstar_scheme(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_epbl_enum_refusal(error, minimal_nml( &
                                    "[ocean.epbl]"//NL// &
                                    "enable = true"//NL), 1, &
                                    "unknown mstar_scheme", "epbl bogus mstar_scheme:")
   end subroutine test_epbl_bad_mstar_scheme

   subroutine test_epbl_bad_vel_scale_scheme(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_epbl_enum_refusal(error, minimal_nml( &
                                    "[ocean.epbl]"//NL// &
                                    "enable = true"//NL), 2, &
                                    "unknown vel_scale_scheme", "epbl bogus vel_scale_scheme:")
   end subroutine test_epbl_bad_vel_scale_scheme

   subroutine test_epbl_bad_combine_tag(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_epbl_enum_refusal(error, minimal_nml( &
                                    "[ocean.epbl]"//NL// &
                                    "enable = true"//NL), 3, &
                                    "unknown combine", "epbl bogus combine tag:")
   end subroutine test_epbl_bad_combine_tag

   subroutine test_epbl_bad_lt_scheme(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_epbl_enum_refusal(error, minimal_nml( &
                                    "[ocean.epbl]"//NL// &
                                    "enable = true"//NL// &
                                    "use_lt = true"//NL), 4, &
                                    "unknown lt_scheme", "epbl bogus lt_scheme:")
   end subroutine test_epbl_bad_lt_scheme

   ! ------------------------------------------------------------------
   ! [ocean.foxkemper]
   ! ------------------------------------------------------------------
   subroutine test_foxkemper_needs_epbl(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.foxkemper]"//NL// &
                                "enable = true"//NL), &
                                "B5 reads epbl%mld", &
                                "foxkemper without epbl:")
   end subroutine test_foxkemper_needs_epbl

   subroutine test_foxkemper_resolution_taper_unavailable(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.epbl]"//NL// &
                                "enable = true"//NL// &
                                "[ocean.foxkemper]"//NL// &
                                "enable = true"//NL// &
                                "resolution_taper = true"//NL), &
                                "resolution_taper=true", &
                                "foxkemper resolution_taper:")
   end subroutine test_foxkemper_resolution_taper_unavailable

   subroutine test_foxkemper_tail_dh_deferred(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.epbl]"//NL// &
                                "enable = true"//NL// &
                                "[ocean.foxkemper]"//NL// &
                                "enable = true"//NL// &
                                "tail_dh = 0.1"//NL), &
                                "tail_dh /= 0", &
                                "foxkemper tail_dh = 0.1:")
   end subroutine test_foxkemper_tail_dh_deferred

   ! ------------------------------------------------------------------
   ! [ocean.kappa_shear]
   ! ------------------------------------------------------------------
   subroutine test_kshear_needs_use_closure(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.kappa_shear]"//NL// &
                                "enable = true"//NL// &
                                "[ocean.vmix]"//NL// &
                                "use_closure = false"//NL), &
                                "use_closure=true (kappa-shear folds", &
                                "kshear without use_closure:")
   end subroutine test_kshear_needs_use_closure

   subroutine test_kshear_needs_thermodynamics(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.kappa_shear]"//NL// &
                                "enable = true"//NL// &
                                "[ocean.thermo]"//NL// &
                                "enable_thermodynamics = false"//NL), &
                                "active thermodynamics (kappa-shear reads T, S)", &
                                "kshear without thermodynamics:")
   end subroutine test_kshear_needs_thermodynamics

   subroutine test_kshear_ri_crit_zero(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.kappa_shear]"//NL// &
                                "enable = true"//NL// &
                                "ri_crit = 0.0"//NL), &
                                "ri_crit must be > 0", &
                                "kshear ri_crit = 0:")
   end subroutine test_kshear_ri_crit_zero

   subroutine test_kshear_at_vertex_needs_nghost(error)
      !! nghost = 1 in the TOML is refused by validate_config's
      !! reconstruction rung gate (the default ppm reconstruction needs
      !! nghost >= 2), which shadows this guard: shrink nghost past
      !! validate instead.  engine_setup then builds the grid with one ghost
      !! row, so the state init, the IC seed and every configure before
      !! kappa-shear run on a grid validate_config would refuse.  None of
      !! them refuses it and no kernel runs before the guard, so the setup
      !! reaches the kappa-shear configure, whose refusal this test pins.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr

      call ensure_comm()
      call read_config_from_toml_string(cartesian_nml( &
                                        "[ocean.kappa_shear]"//NL// &
                                        "enable = true"//NL// &
                                        "at_vertex = true"//NL), cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "kshear at_vertex nghost=1: parse")
      if (allocated(error)) return
      call validate_config(cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "kshear at_vertex nghost=1: validate_config")
      if (allocated(error)) return
      cfg%nghost = 1
      call expect_engine_fail(error, cfg, "at_vertex requires", "kshear at_vertex nghost=1:")
   end subroutine test_kshear_at_vertex_needs_nghost

   subroutine test_kshear_kappa_0_zero(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.kappa_shear]"//NL// &
                                "enable = true"//NL// &
                                "kappa_0 = 0.0"//NL), &
                                "kappa_0 must be > 0", &
                                "kshear kappa_0 = 0:")
   end subroutine test_kshear_kappa_0_zero

   subroutine test_kshear_tol_err_zero(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.kappa_shear]"//NL// &
                                "enable = true"//NL// &
                                "tol_err = 0.0"//NL), &
                                "tol_err must be > 0", &
                                "kshear tol_err = 0:")
   end subroutine test_kshear_tol_err_zero

   subroutine test_kshear_prandtl_turb_zero(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.kappa_shear]"//NL// &
                                "enable = true"//NL// &
                                "prandtl_turb = 0.0"//NL), &
                                "prandtl_turb must be > 0", &
                                "kshear prandtl_turb = 0:")
   end subroutine test_kshear_prandtl_turb_zero

   subroutine test_kshear_kdmin_negative(error)
      !! The schema minimum of 0 (a negative floor is meaningless) shadows
      !! the guard, so mutate past validate_config exactly like the
      !! dt_tracer_advect_ratio case.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr

      call ensure_comm()
      call read_config_from_toml_string(cartesian_nml( &
                                        "[ocean.kappa_shear]"//NL// &
                                        "enable = true"//NL), cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "kshear vertex_geomean_kdmin = -1: parse")
      if (allocated(error)) return
      call validate_config(cfg, ierr)
      call check(error, ierr == OCEAN_STATUS_OK, &
                 "kshear vertex_geomean_kdmin = -1: validate_config")
      if (allocated(error)) return
      cfg%ocean%kshear%vertex_geomean_kdmin = -1.0_wp
      call expect_engine_fail(error, cfg, "vertex_geomean_kdmin must be >= 0", &
                              "kshear vertex_geomean_kdmin = -1:")
   end subroutine test_kshear_kdmin_negative

   ! ------------------------------------------------------------------
   ! [ocean.tidal_mixing] (spherical base: the closure needs lat/lon the
   ! same way the Henyey background does)
   ! ------------------------------------------------------------------
   subroutine test_tidal_needs_use_closure(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, spherical_nml( &
                                "[ocean.tidal_mixing]"//NL// &
                                "enable = true"//NL// &
                                "e_uniform = 1.0e-3"//NL// &
                                "zeta = 500.0"//NL// &
                                "prandtl_tidal = 1.0"//NL// &
                                "[ocean.vmix]"//NL// &
                                "use_closure = false"//NL), &
                                "use_closure=true (tidal mixing folds", &
                                "tidal without use_closure:")
   end subroutine test_tidal_needs_use_closure

   subroutine test_tidal_needs_thermodynamics(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, spherical_nml( &
                                "[ocean.tidal_mixing]"//NL// &
                                "enable = true"//NL// &
                                "e_uniform = 1.0e-3"//NL// &
                                "zeta = 500.0"//NL// &
                                "prandtl_tidal = 1.0"//NL// &
                                "[ocean.thermo]"//NL// &
                                "enable_thermodynamics = false"//NL), &
                                "active thermodynamics (tidal mixing reads T, S", &
                                "tidal without thermodynamics:")
   end subroutine test_tidal_needs_thermodynamics

   subroutine test_tidal_zeta_zero(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, spherical_nml( &
                                "[ocean.tidal_mixing]"//NL// &
                                "enable = true"//NL// &
                                "e_uniform = 1.0e-3"//NL// &
                                "zeta = 0.0"//NL// &
                                "prandtl_tidal = 1.0"//NL), &
                                "zeta must be > 0", &
                                "tidal zeta = 0:")
   end subroutine test_tidal_zeta_zero

   subroutine test_tidal_prandtl_tidal_zero(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, spherical_nml( &
                                "[ocean.tidal_mixing]"//NL// &
                                "enable = true"//NL// &
                                "e_uniform = 1.0e-3"//NL// &
                                "zeta = 500.0"//NL// &
                                "prandtl_tidal = 0.0"//NL), &
                                "prandtl_tidal must be > 0", &
                                "tidal prandtl_tidal = 0:")
   end subroutine test_tidal_prandtl_tidal_zero

   subroutine test_tidal_polzin_needs_e_compute(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, spherical_nml( &
                                "[ocean.tidal_mixing]"//NL// &
                                "enable = true"//NL// &
                                "e_uniform = 1.0e-3"//NL// &
                                "zeta = 500.0"//NL// &
                                "prandtl_tidal = 1.0"//NL// &
                                'profile = "polzin"'//NL), &
                                "profile = 'polzin' requires", &
                                "tidal polzin without e_compute:")
   end subroutine test_tidal_polzin_needs_e_compute

   subroutine test_tidal_polzin_scale_factor_zero(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, spherical_nml( &
                                "[ocean.tidal_mixing]"//NL// &
                                "enable = true"//NL// &
                                "e_compute = true"//NL// &
                                "zeta = 500.0"//NL// &
                                "prandtl_tidal = 1.0"//NL// &
                                'profile = "polzin"'//NL// &
                                "polzin_scale_max_factor = 0.0"//NL), &
                                "polzin constants must be", &
                                "tidal polzin_scale_max_factor = 0:")
   end subroutine test_tidal_polzin_scale_factor_zero

   subroutine test_tidal_file_source_needs_e_compute(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, spherical_nml( &
                                "[ocean.tidal_mixing]"//NL// &
                                "enable = true"//NL// &
                                "e_uniform = 1.0e-3"//NL// &
                                "zeta = 500.0"//NL// &
                                "prandtl_tidal = 1.0"//NL// &
                                'tideamp_source = "file"'//NL), &
                                "tideamp_source/h2_source = 'file'", &
                                "tidal file tideamp without e_compute:")
   end subroutine test_tidal_file_source_needs_e_compute

   subroutine test_tidal_file_source_needs_path(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, spherical_nml( &
                                "[ocean.tidal_mixing]"//NL// &
                                "enable = true"//NL// &
                                "e_compute = true"//NL// &
                                "zeta = 500.0"//NL// &
                                "prandtl_tidal = 1.0"//NL// &
                                'tideamp_source = "file"'//NL), &
                                "'file' needs the", &
                                "tidal file tideamp without a path:")
   end subroutine test_tidal_file_source_needs_path

   ! ------------------------------------------------------------------
   ! [ocean.bbl_mixing]: the closure reads the per-face viscous BBL's
   ! u*, so every case carries [ocean.vdiff] bbl_glue plus a quadratic
   ! bottom drag with hbbl > 0 past the two precondition guards.
   ! ------------------------------------------------------------------
   function bbl_nml(extra) result(nml)
      character(len=*), intent(in) :: extra
      character(len=:), allocatable :: nml
      nml = cartesian_nml( &
            "[ocean.bdrag]"//NL// &
            'form = "quadratic"'//NL// &
            "cd = 0.003"//NL// &
            "hbbl = 10.0"//NL// &
            "[ocean.vdiff]"//NL// &
            "bbl_glue = true"//NL// &
            "hvel_mom6 = true"//NL// &
            "[ocean.bbl_mixing]"//NL// &
            "enable = true"//NL// &
            extra)
   end function bbl_nml

   subroutine test_bbl_needs_use_closure(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, bbl_nml( &
                                "[ocean.vmix]"//NL// &
                                "use_closure = false"//NL), &
                                "use_closure=true (folds into kt)", &
                                "bbl without use_closure:")
   end subroutine test_bbl_needs_use_closure

   subroutine test_bbl_needs_thermodynamics(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, bbl_nml( &
                                "[ocean.thermo]"//NL// &
                                "enable_thermodynamics = false"//NL), &
                                "active thermodynamics (N^2 from T, S)", &
                                "bbl without thermodynamics:")
   end subroutine test_bbl_needs_thermodynamics

   subroutine test_bbl_effic_negative(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, bbl_nml("effic = -1.0"//NL), &
                                "need effic >= 0", &
                                "bbl effic = -1:")
   end subroutine test_bbl_effic_negative

   ! ------------------------------------------------------------------
   ! [ocean.conv]
   ! ------------------------------------------------------------------
   subroutine test_conv_needs_use_closure(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.conv]"//NL// &
                                "enable = true"//NL// &
                                "[ocean.vmix]"//NL// &
                                "use_closure = false"//NL), &
                                "use_closure=true (convection folds", &
                                "conv without use_closure:")
   end subroutine test_conv_needs_use_closure

   subroutine test_conv_needs_thermodynamics(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.conv]"//NL// &
                                "enable = true"//NL// &
                                "[ocean.thermo]"//NL// &
                                "enable_thermodynamics = false"//NL), &
                                "active thermodynamics (convection reads rho_layer", &
                                "conv without thermodynamics:")
   end subroutine test_conv_needs_thermodynamics

   subroutine test_conv_kd_conv_negative(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.conv]"//NL// &
                                "enable = true"//NL// &
                                "kd_conv = -1.0"//NL), &
                                "kd_conv must be >= 0", &
                                "conv kd_conv = -1:")
   end subroutine test_conv_kd_conv_negative

   subroutine test_conv_prandtl_conv_zero(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.conv]"//NL// &
                                "enable = true"//NL// &
                                "prandtl_conv = 0.0"//NL), &
                                "prandtl_conv must be > 0", &
                                "conv prandtl_conv = 0:")
   end subroutine test_conv_prandtl_conv_zero

   ! ------------------------------------------------------------------
   ! [ocean.ddiff]
   ! ------------------------------------------------------------------
   subroutine test_ddiff_needs_use_closure(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.ddiff]"//NL// &
                                "enable = true"//NL// &
                                "[ocean.vmix]"//NL// &
                                "use_closure = false"//NL), &
                                "use_closure=true (double diffusion folds", &
                                "ddiff without use_closure:")
   end subroutine test_ddiff_needs_use_closure

   subroutine test_ddiff_needs_thermodynamics(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.ddiff]"//NL// &
                                "enable = true"//NL// &
                                "[ocean.thermo]"//NL// &
                                "enable_thermodynamics = false"//NL), &
                                "active thermodynamics (double diffusion reads T/S", &
                                "ddiff without thermodynamics:")
   end subroutine test_ddiff_needs_thermodynamics

   subroutine test_ddiff_strat_param_max_one(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.ddiff]"//NL// &
                                "enable = true"//NL// &
                                "strat_param_max = 1.0"//NL), &
                                "strat_param_max must be > 1", &
                                "ddiff strat_param_max = 1.0:")
   end subroutine test_ddiff_strat_param_max_one

   subroutine test_ddiff_kappa_ddiff_s_negative(error)
      type(error_type), allocatable, intent(out) :: error
      call expect_setup_refusal(error, cartesian_nml( &
                                "[ocean.ddiff]"//NL// &
                                "enable = true"//NL// &
                                "kappa_ddiff_s = -1.0"//NL), &
                                "kappa_ddiff_s and mol_diff must be >= 0", &
                                "ddiff kappa_ddiff_s = -1:")
   end subroutine test_ddiff_kappa_ddiff_s_negative

end module test_ocean_vmix_setup_refusals
