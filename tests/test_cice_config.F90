!! Sea-ice (CICE port) configuration: analytical test A20.
!!
!! Every refusal fires with its message, the defaults are the upstream code
!! defaults (transcribed from the upstream parameter tables, not computed by
!! the module under test), both constants sets select correctly and
!! `ice_params_from_config` round-trips each knob.  This test links the main
!! library because the config types live there; it is still a `cice` test.
module test_cice_config
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_CONFIG_VALIDATE
   use rdb_error_ring, only: error_ring_clear, error_ring_count
   use rdb_ice_dims, only: ICE_NCAT_MAX, ICE_NILYR_MAX
   use rdb_ice_params, only: ICE_ADVECT_UPWIND, ICE_ADVECT_REMAP, ice_params_t, ICE_CONSTANTS_ICEPACK, ICE_CONSTANTS_CESM, &
                             ICE_TFRZ_LINEAR_SALT, ICE_TFRZ_CONSTANT, ICE_TFRZ_MINUS1P8, &
                             ICE_CONDUCT_BUBBLY, ICE_CONDUCT_MU71, ICE_VISC_AVG_ZETA, ICE_VISC_AVG_STRENGTH
   use rdb_ice_shortwave, only: ice_albedo_fhtan, ice_albedos_ccsm3, ice_absorbed_ccsm3, &
                                ICE_ALBICEV_DEFAULT, ICE_ALBICEI_DEFAULT, ICE_ALBSNOWV_DEFAULT, &
                                ICE_ALBSNOWI_DEFAULT, ICE_AHMAX_DEFAULT, ICE_SNOWPATCH_DEFAULT
   use rdb_ice_config, only: ice_params_from_config, ice_config_check, ice_config_validate, &
                             ICE_CONFIG_MSG_LEN, ICE_CONFIG_MAX_MSGS
   implicit none
   private

   public :: collect_cice_config_tests

   character(len=*), parameter :: BASE_NML = &
                                  "[sim]"//new_line('a')// &
                                  'sim_type = "ocean"'//new_line('a')// &
                                  "[grid]"//new_line('a')// &
                                  "nx = 24"//new_line('a')// &
                                  "ny = 16"//new_line('a')// &
                                  "nghost = 3"//new_line('a')// &
                                  "dx = 20000.0"//new_line('a')// &
                                  "dy = 20000.0"//new_line('a')

contains

   subroutine collect_cice_config_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("defaults_are_upstream", test_defaults), &
                  new_unittest("default_sis2_validates", test_default_validates), &
                  new_unittest("scheme_cice_refused_not_runnable", test_scheme_cice), &
                  new_unittest("structure_refusals", test_structure_refusals), &
                  new_unittest("structure_limits", test_structure_limits), &
                  new_unittest("unsupported_option_refusals", test_option_refusals), &
                  new_unittest("bound_salinity_floor_below_freezing", test_bound_salinity_floor), &
                  new_unittest("ahmax_nonpositive_refused", test_ahmax), &
                  new_unittest("all_reasons_reported", test_all_reasons), &
                  new_unittest("reasons_kept_for_the_c_api", test_refusal_is_kept), &
                  new_unittest("constants_sets_select", test_constants_sets), &
                  new_unittest("params_round_trip", test_round_trip), &
                  new_unittest("ridge_atm_floe_defaults_are_upstream", test_ridge_atm_defaults), &
                  new_unittest("ridge_refusals", test_ridge_refusals), &
                  new_unittest("atm_floe_refusals", test_atm_floe_refusals), &
                  new_unittest("atm_cesm_constants", test_atm_cesm_constants), &
                  new_unittest("ridge_atm_all_reasons_reported", test_ridge_atm_all_reasons), &
                  new_unittest("ridge_atm_round_trip_om3", test_ridge_atm_round_trip), &
                  new_unittest("sw_defaults_are_upstream", test_sw_defaults), &
                  new_unittest("sw_refusals", test_sw_refusals), &
                  new_unittest("sw_edge_values_accepted", test_sw_edges), &
                  new_unittest("sw_all_reasons_reported", test_sw_all_reasons), &
                  new_unittest("sw_round_trip_om3", test_sw_round_trip), &
                  new_unittest("sw_kernel_default_params_bitwise", test_sw_kernel_defaults), &
                  new_unittest("transport_defaults_are_upstream", test_transport_defaults), &
                  new_unittest("transport_refusals", test_transport_refusals), &
                  new_unittest("transport_round_trip", test_transport_round_trip), &
                  new_unittest("ice_ocean_coupling_knobs", test_ice_ocean_coupling_knobs), &
                  new_unittest("dyn_defaults_are_upstream", test_dyn_defaults), &
                  new_unittest("dyn_refusals", test_dyn_refusals), &
                  new_unittest("dyn_all_reasons_reported", test_dyn_all_reasons), &
                  new_unittest("dyn_round_trip", test_dyn_round_trip), &
                  new_unittest("step_envelope_defaults", test_step_defaults), &
                  new_unittest("step_envelope_refusals", test_step_refusals), &
                  new_unittest("step_envelope_all_reasons", test_step_all_reasons), &
                  new_unittest("unrepresentable_options_rejected", test_unrepresentable) &
                  ]
   end subroutine collect_cice_config_tests

   subroutine parse(extra, cfg, error)
      character(len=*), intent(in) :: extra
      type(config_t), intent(out) :: cfg
      type(error_type), allocatable, intent(out) :: error
      integer :: ierr

      ierr = -999
      call read_config_from_toml_string(BASE_NML//extra, cfg, ierr=ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "input text must parse: "//extra)
   end subroutine parse

   function parse_fails(extra) result(failed)
      !! The input text is rejected by the parser.
      character(len=*), intent(in) :: extra
      logical :: failed
      type(config_t) :: cfg
      integer :: ierr

      ierr = OCEAN_STATUS_OK
      call read_config_from_toml_string(BASE_NML//extra, cfg, ierr=ierr)
      failed = ierr /= OCEAN_STATUS_OK
   end function parse_fails

   function count_msgs(cfg) result(n)
      type(config_t), intent(in) :: cfg
      integer :: n
      character(len=ICE_CONFIG_MSG_LEN) :: msgs(ICE_CONFIG_MAX_MSGS)
      call ice_config_check(cfg, msgs, n)
   end function count_msgs

   function has_msg(cfg, needle) result(found)
      type(config_t), intent(in) :: cfg
      character(len=*), intent(in) :: needle
      logical :: found
      character(len=ICE_CONFIG_MSG_LEN) :: msgs(ICE_CONFIG_MAX_MSGS)
      integer :: n, i

      call ice_config_check(cfg, msgs, n)
      found = .false.
      do i = 1, n
         if (index(msgs(i), needle) > 0) found = .true.
      end do
   end function has_msg

   subroutine expect_refusal(extra, needle, error)
      !! `extra` parses, and the check reports a message containing `needle`.
      character(len=*), intent(in) :: extra, needle
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      character(len=ICE_CONFIG_MSG_LEN) :: msgs(ICE_CONFIG_MAX_MSGS)
      integer :: n, i
      logical :: found

      call parse(extra, cfg, error)
      if (allocated(error)) return
      call ice_config_check(cfg, msgs, n)
      found = .false.
      do i = 1, n
         if (index(msgs(i), needle) > 0) found = .true.
      end do
      call check(error, found, "refusal containing '"//needle//"' for: "//extra)
   end subroutine expect_refusal

   subroutine test_refusal_is_kept(error)
      !! `ice_config_validate` leaves each reason in the error ring, where the C API reads it.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      logical :: refused

      call parse("[ocean.ice]"//new_line('a')//'enable = true'//new_line('a')// &
                 'scheme = "cice"'//new_line('a')//'dynamics = false'//new_line('a'), cfg, error)
      if (allocated(error)) return
      call error_ring_clear()
      refused = .false.
      call ice_config_validate(cfg, refused)
      call check(error, refused .and. error_ring_count() == count_msgs(cfg), &
                 "every refusal is in the error ring")
   end subroutine test_refusal_is_kept

   subroutine test_defaults(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ice_params_t) :: p
      real(wp), parameter :: tol = 1.0e-15_wp

      call check(error, count_msgs(cfg), 0, "default config has no refusal")
      if (allocated(error)) return
      call check(error, trim(cfg%ocean%ice%scheme), "sis2")
      if (allocated(error)) return
      p = ice_params_from_config(cfg)
      ! Upstream CICE code defaults (not OM3 values).
      call check(error, p%constants_set, ICE_CONSTANTS_ICEPACK)
      if (allocated(error)) return
      call check(error, p%ncat, 5)
      if (allocated(error)) return
      call check(error, p%nilyr, 7)
      if (allocated(error)) return
      call check(error, p%nslyr, 1)
      if (allocated(error)) return
      call check(error, p%itd%kcatbound, 1)
      if (allocated(error)) return
      call check(error, p%itd%kitd, 1)
      if (allocated(error)) return
      call check(error, p%thermo%ktherm, 1)
      if (allocated(error)) return
      call check(error, p%thermo%conduct, ICE_CONDUCT_BUBBLY)
      if (allocated(error)) return
      call check(error, p%thermo%tfrz_option, ICE_TFRZ_LINEAR_SALT)
      if (allocated(error)) return
      call check(error, p%thermo%update_ocn_f, .false.)
      if (allocated(error)) return
      call check(error, p%thermo%calc_Tsfc, .true.)
      if (allocated(error)) return
      call check(error, abs(p%thermo%ice_ref_salinity - 4.0_wp) < tol, "ice_ref_salinity 4")
      if (allocated(error)) return
      call check(error, abs(p%thermo%ustar_min - 0.005_wp) < tol, "ustar_min 0.005")
      if (allocated(error)) return
      call check(error, abs(p%thermo%emissivity - 0.985_wp) < tol, "emissivity 0.985")
      if (allocated(error)) return
      call check(error, abs(p%thermo%hfrazilmin - 0.05_wp) < tol, "hfrazilmin 0.05")
      if (allocated(error)) return
      call check(error, abs(p%thermo%hi_min - 0.01_wp) < tol, "hi_min 0.01")
      if (allocated(error)) return
      call check(error, abs(p%thermo%floediam - 300.0_wp) < tol, "floediam 300")
      if (allocated(error)) return
      call check(error, abs(p%c%ksno - 0.3_wp) < tol, "ksno 0.3")
      if (allocated(error)) return
      call check(error, abs(p%c%snowpatch - 0.02_wp) < tol, "snowpatch follows icepack set")
      if (allocated(error)) return
      call check(error, abs(p%sw%albicev - 0.78_wp) < tol, "albicev 0.78")
      if (allocated(error)) return
      call check(error, abs(p%sw%albicei - 0.36_wp) < tol, "albicei 0.36")
      if (allocated(error)) return
      call check(error, abs(p%sw%albsnowv - 0.98_wp) < tol, "albsnowv 0.98")
      if (allocated(error)) return
      call check(error, abs(p%sw%albsnowi - 0.70_wp) < tol, "albsnowi 0.70")
      if (allocated(error)) return
      call check(error, abs(p%sw%ahmax - 0.3_wp) < tol, "ahmax 0.3")
   end subroutine test_defaults

   subroutine test_default_validates(error)
      !! The default scheme and the new knobs at their defaults leave
      !! `validate_config` accepting a minimal ocean input.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr

      call parse("", cfg, error)
      if (allocated(error)) return
      ierr = -999
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "default sis2 input validates")
   end subroutine test_default_validates

   subroutine test_scheme_cice(error)
      !! The parser accepts scheme='cice'; configure refuses it, and the
      !! full `validate_config` path (what --validate-only runs) reports it.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr

      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          "enable = true"//new_line('a')// &
                          'scheme = "cice"'//new_line('a'), &
                          "scheme='cice' needs enable_components", error)
      if (allocated(error)) return
      call parse("[ocean.ice]"//new_line('a')// &
                 "enable = true"//new_line('a')// &
                 'scheme = "cice"'//new_line('a'), cfg, error)
      if (allocated(error)) return
      ierr = -999
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr, OCEAN_STATUS_ERR_CONFIG_VALIDATE, &
                 "validate_config refuses a scheme='cice' input outside the envelope")
      if (allocated(error)) return
      call check(error, parse_fails("[ocean.ice]"//new_line('a')// &
                                    'scheme = "bogus"'//new_line('a')), &
                 "an unknown scheme is a parse error")
   end subroutine test_scheme_cice

   subroutine test_structure_refusals(error)
      type(error_type), allocatable, intent(out) :: error

      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          'scheme = "cice"'//new_line('a')// &
                          "nslyr = 2"//new_line('a'), "nslyr /= 1", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          'scheme = "cice"'//new_line('a')// &
                          "nilyr = 1"//new_line('a'), "nilyr >= 2", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          'scheme = "cice"'//new_line('a')// &
                          "ncat = 1"//new_line('a'), "ncat >= 2", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          'scheme = "cice"'//new_line('a')// &
                          "kcatbound = -1"//new_line('a'), "kcatbound must be 0..3", &
                          error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          'scheme = "cice"'//new_line('a')// &
                          "kcatbound = 4"//new_line('a'), "kcatbound must be 0..3", &
                          error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          'scheme = "cice"'//new_line('a')// &
                          "kcatbound = 2"//new_line('a')// &
                          "ncat = 4"//new_line('a'), &
                          "kcatbound=2", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          'scheme = "cice"'//new_line('a')// &
                          "kcatbound = 2"//new_line('a')// &
                          "ncat = 8"//new_line('a'), &
                          "kcatbound=2", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          'scheme = "cice"'//new_line('a')// &
                          "hlim = [0.0, 0.6, 1.4]"//new_line('a'), "hlim", error)
   end subroutine test_structure_refusals

   subroutine test_structure_limits(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      character(len=16) :: s1, s2

      write (s1, "(i0)") ICE_NILYR_MAX + 1
      write (s2, "(i0)") ICE_NCAT_MAX + 1
      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          'scheme = "cice"'//new_line('a')// &
                          "nilyr = "//trim(s1)//new_line('a'), &
                          "ICE_NILYR_MAX", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          'scheme = "cice"'//new_line('a')// &
                          "ncat = "//trim(s2)//new_line('a'), &
                          "ICE_NCAT_MAX", error)
      if (allocated(error)) return
      ! The maxima themselves are legal: only the 'not runnable' reason remains.
      write (s1, "(i0)") ICE_NILYR_MAX
      write (s2, "(i0)") ICE_NCAT_MAX
      call parse("[ocean.ice]"//new_line('a')// &
                 'scheme = "cice"'//new_line('a')// &
                 "nilyr = "//trim(s1)//new_line('a')// &
                 "ncat = "//trim(s2)//new_line('a')// &
                 "[ocean.ice_dyn]"//new_line('a')// &
                 'advection = "upwind"'//new_line('a'), cfg, error)
      if (allocated(error)) return
 call check(error, count_msgs(cfg), 5, "only the envelope reasons (enable, components, hfreeze, dynamics, transport) at the maxima")
      if (allocated(error)) return
      ! Under scheme='sis2' the structure keys are inert.
      call parse("[ocean.ice]"//new_line('a')// &
                 "nilyr = 1"//new_line('a')// &
                 "nslyr = 3"//new_line('a')// &
                 "kcatbound = 9"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "structure keys inert under sis2")
   end subroutine test_structure_limits

   subroutine test_option_refusals(error)
      type(error_type), allocatable, intent(out) :: error

      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          "ktherm = 2"//new_line('a'), "ktherm /= 1", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          "ktherm = 0"//new_line('a'), "ktherm /= 1", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          'tfrz_option = "mushy"'//new_line('a'), "mushy", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          'congel_freeze = "one-step"'//new_line('a'), "congel_freeze='one-step' is not supported", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          'saltflux_option = "prognostic"'//new_line('a'), &
                          "saltflux_option", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          'fbot_xfer_type = "Cdn_ocn"'//new_line('a'), &
                          "fbot_xfer_type", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          'cpl_frazil = "internal"'//new_line('a'), "cpl_frazil", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          'cpl_frazil = "external"'//new_line('a'), "cpl_frazil", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          "floediam = 0.0"//new_line('a'), "floediam must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          "kitd = 0"//new_line('a'), "kitd /= 1", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          "calc_Tsfc = false"//new_line('a'), "calc_Tsfc", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          "semi_implicit_Tsfc = true"//new_line('a'), &
                          "semi_implicit_Tsfc", error)
   end subroutine test_option_refusals

   subroutine test_bound_salinity_floor(error)
      !! `bound_salinity` with a floor at S = 0 (the default `min_salinity`, OM3's `MIN_SALINITY`)
      !! is refused under scheme='cice' + linear_salt: the floored column's freezing point is 0,
      !! which the basal growth refuses (`ICE_ERR_TBOT`).  A positive floor is accepted, and so is
      !! the zero floor with a salinity-independent freezing point.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      character(len=*), parameter :: ICE = "[ocean.ice]"//new_line('a')//"enable = true"//new_line('a')// &
                                     'scheme = "cice"'//new_line('a')//"bound_salinity = true"//new_line('a')
      character(len=*), parameter :: NEEDLE = "bound_salinity needs min_salinity > 0"

      call expect_refusal(ICE, NEEDLE, error)
      if (allocated(error)) return
      call expect_refusal(ICE//"min_salinity = 1.0e-12"//new_line('a'), NEEDLE, error)
      if (allocated(error)) return
      call parse(ICE//"min_salinity = 0.01"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error,.not. has_msg(cfg, NEEDLE), "min_salinity = 0.01 is accepted")
      if (allocated(error)) return
      call parse(ICE//"[ocean.ice_thermo]"//new_line('a')//'tfrz_option = "minus1p8"'//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error,.not. has_msg(cfg, NEEDLE), "a constant freezing point needs no positive floor")
      if (allocated(error)) return
      call parse("[ocean.ice]"//new_line('a')//"enable = true"//new_line('a')//'scheme = "cice"'//new_line('a'), &
                 cfg, error)
      if (allocated(error)) return
      call check(error,.not. has_msg(cfg, NEEDLE), "no floor requested: nothing to refuse")
   end subroutine test_bound_salinity_floor

   subroutine test_ahmax(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          "ahmax = 0.0"//new_line('a'), "ahmax must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          "ahmax = -0.1"//new_line('a'), "ahmax must be > 0", error)
      if (allocated(error)) return
      call parse("[ocean.ice_sw]"//new_line('a')// &
                 "ahmax = 1.0e-6"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "a tiny positive ahmax is accepted")
   end subroutine test_ahmax

   subroutine test_all_reasons(error)
      !! Every reason is reported, not just the first.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call parse("[ocean.ice]"//new_line('a')// &
                 'scheme = "cice"'//new_line('a')// &
                 "nilyr = 1"//new_line('a')// &
                 "nslyr = 2"//new_line('a')// &
                 "[ocean.ice_thermo]"//new_line('a')// &
                 "ktherm = 2"//new_line('a')// &
                 "kitd = 0"//new_line('a')// &
                 "[ocean.ice_sw]"//new_line('a')// &
                 "ahmax = 0.0"//new_line('a')// &
                 "[ocean.ice_dyn]"//new_line('a')// &
                 'advection = "upwind"'//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 10, "envelope x5 + nilyr + nslyr + ktherm + kitd + ahmax")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "needs enable=true"), "envelope reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "nilyr >= 2"), "nilyr reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "nslyr /= 1"), "nslyr reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "ktherm /= 1"), "ktherm reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "kitd /= 1"), "kitd reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "ahmax must be > 0"), "ahmax reason")
   end subroutine test_all_reasons

   subroutine test_constants_sets(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ice_params_t) :: p
      real(wp), parameter :: tol = 1.0e-12_wp

      call parse("[ocean.ice]"//new_line('a')// &
                 'constants_set = "cesm"'//new_line('a'), cfg, error)
      if (allocated(error)) return
      p = ice_params_from_config(cfg)
      call check(error, p%constants_set, ICE_CONSTANTS_CESM)
      if (allocated(error)) return
      call check(error, abs(p%c%cp_ocn - 3996.0_wp) < tol, "cesm cp_ocn")
      if (allocated(error)) return
      call check(error, abs(p%c%snowpatch - 0.005_wp) < tol, "cesm snowpatch follows the set")
      if (allocated(error)) return
      ! An explicit snowpatch wins over either set.
      call parse("[ocean.ice]"//new_line('a')// &
                 'constants_set = "cesm"'//new_line('a')// &
                 "[ocean.ice_sw]"//new_line('a')// &
                 "snowpatch = 0.013"//new_line('a'), cfg, error)
      if (allocated(error)) return
      p = ice_params_from_config(cfg)
      call check(error, abs(p%c%snowpatch - 0.013_wp) < tol, "explicit snowpatch (cesm)")
      if (allocated(error)) return
      call parse("[ocean.ice]"//new_line('a')// &
                 'constants_set = "icepack"'//new_line('a')// &
                 "[ocean.ice_sw]"//new_line('a')// &
                 "snowpatch = 0.013"//new_line('a'), cfg, error)
      if (allocated(error)) return
      p = ice_params_from_config(cfg)
      call check(error, p%constants_set, ICE_CONSTANTS_ICEPACK)
      if (allocated(error)) return
      call check(error, abs(p%c%cp_ocn - 4218.0_wp) < tol, "icepack cp_ocn")
      if (allocated(error)) return
      call check(error, abs(p%c%snowpatch - 0.013_wp) < tol, "explicit snowpatch (icepack)")
      if (allocated(error)) return
      call check(error, parse_fails("[ocean.ice]"//new_line('a')// &
                                    'constants_set = "bogus"'//new_line('a')), &
                 "an unknown constants_set is a parse error")
   end subroutine test_constants_sets

   subroutine test_round_trip(error)
      !! Every non-default knob reaches `ice_params_t` unchanged (OM3 values).
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ice_params_t) :: p
      real(wp), parameter :: tol = 1.0e-15_wp

      call parse("[ocean.ice]"//new_line('a')// &
                 "ncat = 5"//new_line('a')// &
                 "nilyr = 4"//new_line('a')// &
                 "nslyr = 1"//new_line('a')// &
                 "kcatbound = 0"//new_line('a')// &
                 'constants_set = "cesm"'//new_line('a')// &
                 "[ocean.ice_thermo]"//new_line('a')// &
                 'conduct = "MU71"'//new_line('a')// &
                 'tfrz_option = "constant"'//new_line('a')// &
                 "ice_ref_salinity = 5.0"//new_line('a')// &
                 "update_ocn_f = true"//new_line('a')// &
                 "hfrazilmin = 0.07"//new_line('a')// &
                 "hi_min = 0.02"//new_line('a')// &
                 "ustar_min = 5.0e-4"//new_line('a')// &
                 "floediam = 250.0"//new_line('a')// &
                 "ksno = 0.31"//new_line('a')// &
                 "emissivity = 0.95"//new_line('a')// &
                 "[ocean.ice_sw]"//new_line('a')// &
                 "albicev = 0.86"//new_line('a')// &
                 "albicei = 0.44"//new_line('a')// &
                 "albsnowv = 0.97"//new_line('a')// &
                 "albsnowi = 0.69"//new_line('a')// &
                 "ahmax = 0.1"//new_line('a')// &
                 "snowpatch = 0.011"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "OM3-style values need no refusal under sis2")
      if (allocated(error)) return
      p = ice_params_from_config(cfg)
      call check(error, p%ncat, 5)
      if (allocated(error)) return
      call check(error, p%nilyr, 4)
      if (allocated(error)) return
      call check(error, p%nslyr, 1)
      if (allocated(error)) return
      call check(error, p%itd%kcatbound, 0)
      if (allocated(error)) return
      call check(error, p%constants_set, ICE_CONSTANTS_CESM)
      if (allocated(error)) return
      call check(error, p%thermo%conduct, ICE_CONDUCT_MU71)
      if (allocated(error)) return
      call check(error, p%thermo%tfrz_option, ICE_TFRZ_CONSTANT)
      if (allocated(error)) return
      call check(error, p%thermo%update_ocn_f, .true.)
      if (allocated(error)) return
      call check(error, abs(p%thermo%ice_ref_salinity - 5.0_wp) < tol, "ice_ref_salinity")
      if (allocated(error)) return
      call check(error, abs(p%thermo%hfrazilmin - 0.07_wp) < tol, "hfrazilmin")
      if (allocated(error)) return
      call check(error, abs(p%thermo%hi_min - 0.02_wp) < tol, "hi_min")
      if (allocated(error)) return
      call check(error, abs(p%thermo%ustar_min - 5.0e-4_wp) < tol, "ustar_min")
      if (allocated(error)) return
      call check(error, abs(p%thermo%floediam - 250.0_wp) < tol, "floediam")
      if (allocated(error)) return
      call check(error, abs(p%c%ksno - 0.31_wp) < tol, "ksno")
      if (allocated(error)) return
      call check(error, abs(p%thermo%emissivity - 0.95_wp) < tol, "emissivity")
      if (allocated(error)) return
      call check(error, abs(p%sw%albicev - 0.86_wp) < tol, "albicev")
      if (allocated(error)) return
      call check(error, abs(p%sw%albicei - 0.44_wp) < tol, "albicei")
      if (allocated(error)) return
      call check(error, abs(p%sw%albsnowv - 0.97_wp) < tol, "albsnowv")
      if (allocated(error)) return
      call check(error, abs(p%sw%albsnowi - 0.69_wp) < tol, "albsnowi")
      if (allocated(error)) return
      call check(error, abs(p%sw%ahmax - 0.1_wp) < tol, "ahmax")
      if (allocated(error)) return
      call check(error, abs(p%c%snowpatch - 0.011_wp) < tol, "snowpatch")
      if (allocated(error)) return
      ! The other two tfrz spellings.
      call parse("[ocean.ice_thermo]"//new_line('a')// &
                 'tfrz_option = "minus1p8"'//new_line('a'), cfg, error)
      if (allocated(error)) return
      p = ice_params_from_config(cfg)
      call check(error, p%thermo%tfrz_option, ICE_TFRZ_MINUS1P8)
   end subroutine test_round_trip

   subroutine test_ridge_atm_defaults(error)
      !! Upstream CICE code defaults, transcribed from its parameter table.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ice_params_t) :: p
      real(wp), parameter :: tol = 1.0e-15_wp

      p = ice_params_from_config(cfg)
      call check(error, p%ridge%kstrength, 1)
      if (allocated(error)) return
      call check(error, p%ridge%krdg_partic, 1)
      if (allocated(error)) return
      call check(error, p%ridge%krdg_redist, 1)
      if (allocated(error)) return
      call check(error, abs(p%ridge%mu_rdg - 3.0_wp) < tol, "mu_rdg 3")
      if (allocated(error)) return
      call check(error, abs(p%ridge%Cf - 17.0_wp) < tol, "Cf 17")
      if (allocated(error)) return
      call check(error, abs(p%ridge%Pstar - 2.75e4_wp) < tol*1.0e4_wp, "Pstar 2.75e4")
      if (allocated(error)) return
      call check(error, abs(p%ridge%Cstar - 20.0_wp) < tol, "Cstar 20")
      if (allocated(error)) return
      call check(error, p%atm%highfreq, .false.)
      if (allocated(error)) return
      call check(error, p%atm%natmiter, 5)
      if (allocated(error)) return
      call check(error, abs(p%atm%atmiter_conv) < tol, "atmiter_conv 0")
      if (allocated(error)) return
      call check(error, abs(p%atm%iceruf - 5.0e-4_wp) < tol, "iceruf 5e-4")
      if (allocated(error)) return
      ! rdn = kappa/ln(zref/iceruf) = 0.4/ln(20000) written out from the closed form.
      call check(error, abs(p%atm%rdn - 0.4_wp/log(10.0_wp/5.0e-4_wp)) < 1.0e-12_wp, &
                 "neutral drag finalised at the default roughness")
      if (allocated(error)) return
      call check(error, abs(p%thermo%floeshape - 0.66_wp) < tol, "floeshape 0.66")
      if (allocated(error)) return
      call check(error, abs(p%thermo%floediam - 300.0_wp) < tol, "floediam 300")
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "defaults need no refusal")
   end subroutine test_ridge_atm_defaults

   subroutine test_ridge_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call expect_refusal("[ocean.ice_ridge]"//new_line('a')// &
                          "kstrength = 2"//new_line('a'), "kstrength must be 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_ridge]"//new_line('a')// &
                          "kstrength = -1"//new_line('a'), "kstrength must be 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_ridge]"//new_line('a')// &
                          "krdg_partic = 2"//new_line('a'), "krdg_partic must be 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_ridge]"//new_line('a')// &
                          "krdg_redist = 3"//new_line('a'), "krdg_redist must be 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_ridge]"//new_line('a')// &
                          "mu_rdg = 0.0"//new_line('a'), "mu_rdg must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_ridge]"//new_line('a')// &
                          "mu_rdg = -1.0"//new_line('a'), "mu_rdg must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_ridge]"//new_line('a')// &
                          "Cf = 0.0"//new_line('a'), "Cf must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_ridge]"//new_line('a')// &
                          "Cf = -17.0"//new_line('a'), "Cf must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_ridge]"//new_line('a')// &
                          "Pstar = -2.75e4"//new_line('a'), "Pstar must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_ridge]"//new_line('a')// &
                          "Pstar = 0.0"//new_line('a'), "Pstar must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_ridge]"//new_line('a')// &
                          "Cstar = -20.0"//new_line('a'), "Cstar must be > 0", error)
      if (allocated(error)) return
      ! Every legal option combination is accepted (upstream documents no
      ! discouraged pairing, so there is no warning either).
      call parse("[ocean.ice_ridge]"//new_line('a')// &
                 "kstrength = 1"//new_line('a')// &
                 "krdg_partic = 0"//new_line('a')// &
                 "krdg_redist = 0"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "legal option combination accepted")
   end subroutine test_ridge_refusals

   subroutine test_atm_floe_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call expect_refusal("[ocean.ice_atm]"//new_line('a')// &
                          "natmiter = -1"//new_line('a'), "natmiter must be >= 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_atm]"//new_line('a')// &
                          "atmiter_conv = -1.0e-3"//new_line('a'), "atmiter_conv must be >= 0", &
                          error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_atm]"//new_line('a')// &
                          "iceruf = 0.0"//new_line('a'), "iceruf must be > 0 and below", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_atm]"//new_line('a')// &
                          "iceruf = -1.0e-3"//new_line('a'), "iceruf must be > 0 and below", &
                          error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_atm]"//new_line('a')// &
                          "iceruf = 10.0"//new_line('a'), "iceruf must be > 0 and below", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_atm]"//new_line('a')// &
                          "iceruf = 12.5"//new_line('a'), "iceruf must be > 0 and below", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_atm]"//new_line('a')// &
                          "iceruf = 12.5"//new_line('a'), "zref=10", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_atm]"//new_line('a')// &
                          'atmbndy = "constant"'//new_line('a'), "atmbndy /= 'similarity'", &
                          error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_atm]"//new_line('a')// &
                          'atmbndy = "mixed"'//new_line('a'), "atmbndy /= 'similarity'", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_atm]"//new_line('a')// &
                          "formdrag = true"//new_line('a'), "formdrag=true", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_atm]"//new_line('a')// &
                          "calc_strair = false"//new_line('a'), "calc_strair=false", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          "floeshape = 0.0"//new_line('a'), "floeshape must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_thermo]"//new_line('a')// &
                          "floeshape = -0.66"//new_line('a'), "floeshape must be > 0", error)
      if (allocated(error)) return
      call check(error, parse_fails("[ocean.ice_thermo]"//new_line('a')// &
                                    "floediam = -5.0"//new_line('a')), "negative floediam is a parse error (schema minimum)")
      if (allocated(error)) return
      ! natmiter = 0 (neutral drag only) and a roughness just below zref are legal.
      call parse("[ocean.ice_atm]"//new_line('a')// &
                 "natmiter = 0"//new_line('a')// &
                 "iceruf = 9.99"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "natmiter=0 and iceruf<zref accepted")
   end subroutine test_atm_floe_refusals

   subroutine test_atm_cesm_constants(error)
      !! The iceruf bound and the neutral drag follow the selected constants set
      !! (zref is 10 m in both sets; rdn is the closed form for the set's kappa).
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ice_params_t) :: p

      call parse("[ocean.ice]"//new_line('a')// &
                 'constants_set = "cesm"'//new_line('a')// &
                 "[ocean.ice_atm]"//new_line('a')// &
                 "iceruf = 2.0e-3"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "cesm set with iceruf=2e-3 accepted")
      if (allocated(error)) return
      p = ice_params_from_config(cfg)
      call check(error, p%constants_set, ICE_CONSTANTS_CESM)
      if (allocated(error)) return
      call check(error, abs(p%atm%rdn - p%c%vonkar/log(p%c%zref/2.0e-3_wp)) < 1.0e-12_wp, &
                 "rdn = kappa/ln(zref/iceruf) with the cesm set's constants")
      if (allocated(error)) return
      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          'constants_set = "cesm"'//new_line('a')// &
                          "[ocean.ice_atm]"//new_line('a')// &
                          "iceruf = 11.0"//new_line('a'), "iceruf must be > 0 and below", error)
   end subroutine test_atm_cesm_constants

   subroutine test_ridge_atm_all_reasons(error)
      !! Every new refusal is reported together, not just the first.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call parse("[ocean.ice_ridge]"//new_line('a')// &
                 "kstrength = 2"//new_line('a')// &
                 "krdg_partic = 5"//new_line('a')// &
                 "krdg_redist = -1"//new_line('a')// &
                 "mu_rdg = 0.0"//new_line('a')// &
                 "Cf = 0.0"//new_line('a')// &
                 "Pstar = 0.0"//new_line('a')// &
                 "Cstar = 0.0"//new_line('a')// &
                 "[ocean.ice_atm]"//new_line('a')// &
                 "natmiter = -2"//new_line('a')// &
                 "atmiter_conv = -1.0"//new_line('a')// &
                 "iceruf = 20.0"//new_line('a')// &
                 'atmbndy = "mixed"'//new_line('a')// &
                 "formdrag = true"//new_line('a')// &
                 "calc_strair = false"//new_line('a')// &
                 "[ocean.ice_thermo]"//new_line('a')// &
                 "floediam = 0.0"//new_line('a')// &
                 "floeshape = 0.0"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 15, "7 ridge + 6 atm + 2 floe reasons")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "kstrength must be 0"), "kstrength reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "krdg_partic must be 0"), "krdg_partic reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "krdg_redist must be 0"), "krdg_redist reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "mu_rdg must be > 0"), "mu_rdg reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "Cf must be > 0"), "Cf reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "Pstar must be > 0"), "Pstar reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "Cstar must be > 0"), "Cstar reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "natmiter must be >= 0"), "natmiter reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "atmiter_conv must be >= 0"), "atmiter_conv reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "iceruf must be > 0 and below"), "iceruf reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "atmbndy /= 'similarity'"), "atmbndy reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "formdrag=true"), "formdrag reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "calc_strair=false"), "calc_strair reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "floediam must be > 0"), "floediam reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "floeshape must be > 0"), "floeshape reason")
   end subroutine test_ridge_atm_all_reasons

   subroutine test_ridge_atm_round_trip(error)
      !! OM3 sets highfreq=.true. and no ridge key; the rest are non-default
      !! values chosen to be distinguishable.  `atm%rdn` follows `iceruf`.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ice_params_t) :: p
      real(wp), parameter :: tol = 1.0e-15_wp

      call parse("[ocean.ice_atm]"//new_line('a')// &
                 "highfreq = true"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "OM3 atmosphere settings accepted")
      if (allocated(error)) return
      p = ice_params_from_config(cfg)
      call check(error, p%atm%highfreq, .true.)
      if (allocated(error)) return

      call parse("[ocean.ice_ridge]"//new_line('a')// &
                 "kstrength = 0"//new_line('a')// &
                 "krdg_partic = 0"//new_line('a')// &
                 "krdg_redist = 0"//new_line('a')// &
                 "mu_rdg = 4.5"//new_line('a')// &
                 "Cf = 12.0"//new_line('a')// &
                 "Pstar = 3.0e4"//new_line('a')// &
                 "Cstar = 15.0"//new_line('a')// &
                 "[ocean.ice_atm]"//new_line('a')// &
                 "highfreq = true"//new_line('a')// &
                 "natmiter = 3"//new_line('a')// &
                 "atmiter_conv = 1.0e-3"//new_line('a')// &
                 "iceruf = 1.0e-3"//new_line('a')// &
                 'atmbndy = "similarity"'//new_line('a')// &
                 "formdrag = false"//new_line('a')// &
                 "calc_strair = true"//new_line('a')// &
                 "[ocean.ice_thermo]"//new_line('a')// &
                 "floediam = 250.0"//new_line('a')// &
                 "floeshape = 0.5"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "non-default legal values accepted")
      if (allocated(error)) return
      p = ice_params_from_config(cfg)
      call check(error, p%ridge%kstrength, 0)
      if (allocated(error)) return
      call check(error, p%ridge%krdg_partic, 0)
      if (allocated(error)) return
      call check(error, p%ridge%krdg_redist, 0)
      if (allocated(error)) return
      call check(error, abs(p%ridge%mu_rdg - 4.5_wp) < tol, "mu_rdg")
      if (allocated(error)) return
      call check(error, abs(p%ridge%Cf - 12.0_wp) < tol, "Cf")
      if (allocated(error)) return
      call check(error, abs(p%ridge%Pstar - 3.0e4_wp) < tol*1.0e4_wp, "Pstar")
      if (allocated(error)) return
      call check(error, abs(p%ridge%Cstar - 15.0_wp) < tol, "Cstar")
      if (allocated(error)) return
      call check(error, p%atm%natmiter, 3)
      if (allocated(error)) return
      call check(error, abs(p%atm%atmiter_conv - 1.0e-3_wp) < tol, "atmiter_conv")
      if (allocated(error)) return
      call check(error, abs(p%atm%iceruf - 1.0e-3_wp) < tol, "iceruf")
      if (allocated(error)) return
      ! rdn finalised from the configured roughness: kappa/ln(zref/iceruf).
      call check(error, abs(p%atm%rdn - 0.4_wp/log(10.0_wp/1.0e-3_wp)) < 1.0e-12_wp, "rdn")
      if (allocated(error)) return
      call check(error, abs(p%thermo%floeshape - 0.5_wp) < tol, "floeshape")
      if (allocated(error)) return
      call check(error, abs(p%thermo%floediam - 250.0_wp) < tol, "floediam")
   end subroutine test_ridge_atm_round_trip

   subroutine test_sw_defaults(error)
      !! Upstream code defaults of the shortwave knobs (the values are written here from
      !! the upstream parameter tables, not read back from the module under test).
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ice_params_t) :: p
      real(wp), parameter :: tol = 1.0e-15_wp

      call check(error, trim(cfg%ocean%ice_sw%shortwave), "ccsm3", "shortwave default ccsm3")
      if (allocated(error)) return
      call check(error, trim(cfg%ocean%ice_sw%albedo_type), "ccsm3", "albedo_type default ccsm3")
      if (allocated(error)) return
      p = ice_params_from_config(cfg)
      call check(error, p%sw%sw_redist, .false., "sw_redist upstream default .false.")
      if (allocated(error)) return
      call check(error, abs(p%sw%sw_frac - 0.9_wp) < tol, "sw_frac upstream default 0.9")
      if (allocated(error)) return
      call check(error, abs(p%sw%sw_dtemp - 0.02_wp) < tol, "sw_dtemp upstream default 0.02")
      if (allocated(error)) return
      ! Interim roundabout choice, not an upstream value: CICE standalone 0.28 + 0.24.
      call check(error, abs(p%sw%sw_vis_frac - 0.52_wp) < tol, "sw_vis_frac interim 0.52")
   end subroutine test_sw_defaults

   subroutine test_sw_refusals(error)
      type(error_type), allocatable, intent(out) :: error

      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          'shortwave = "dEdd"'//new_line('a'), "shortwave='dEdd' is not ported", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          'shortwave = "dEdd_snicar_ad"'//new_line('a'), "is not ported", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          'albedo_type = "constant"'//new_line('a'), &
                          "albedo_type='constant' is not ported", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          "albicev = 1.01"//new_line('a'), "albicev must lie in [0, 1]", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          "albicei = -0.01"//new_line('a'), "albicei must lie in [0, 1]", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          "albsnowv = 1.5"//new_line('a'), "albsnowv must lie in [0, 1]", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          "albsnowi = -1.0"//new_line('a'), "albsnowi must lie in [0, 1]", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          "sw_frac = 0.0"//new_line('a'), "sw_frac must lie in (0, 1]", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          "sw_frac = 1.2"//new_line('a'), "sw_frac must lie in (0, 1]", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          "sw_dtemp = -0.01"//new_line('a'), "sw_dtemp must be >= 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          "sw_vis_frac = -0.1"//new_line('a'), "sw_vis_frac must lie in [0, 1]", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_sw]"//new_line('a')// &
                          "sw_vis_frac = 1.1"//new_line('a'), "sw_vis_frac must lie in [0, 1]", error)
   end subroutine test_sw_refusals

   subroutine test_sw_edges(error)
      !! The closed ends of every range are legal.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call parse("[ocean.ice_sw]"//new_line('a')// &
                 "albicev = 0.0"//new_line('a')// &
                 "albicei = 1.0"//new_line('a')// &
                 "albsnowv = 1.0"//new_line('a')// &
                 "albsnowi = 0.0"//new_line('a')// &
                 "sw_frac = 1.0"//new_line('a')// &
                 "sw_dtemp = 0.0"//new_line('a')// &
                 "sw_vis_frac = 0.0"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "closed range ends accepted (vis_frac 0)")
      if (allocated(error)) return
      call parse("[ocean.ice_sw]"//new_line('a')// &
                 "sw_vis_frac = 1.0"//new_line('a')// &
                 "sw_frac = 1.0e-6"//new_line('a')// &
                 'shortwave = "ccsm3"'//new_line('a')// &
                 'albedo_type = "ccsm3"'//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "sw_vis_frac 1 and tiny sw_frac accepted")
   end subroutine test_sw_edges

   subroutine test_sw_all_reasons(error)
      !! Every shortwave reason is reported together, none hidden by the schema.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call parse("[ocean.ice_sw]"//new_line('a')// &
                 'shortwave = "dEdd"'//new_line('a')// &
                 'albedo_type = "constant"'//new_line('a')// &
                 "albicev = 2.0"//new_line('a')// &
                 "albicei = -1.0"//new_line('a')// &
                 "albsnowv = 3.0"//new_line('a')// &
                 "albsnowi = -3.0"//new_line('a')// &
                 "ahmax = 0.0"//new_line('a')// &
                 "sw_frac = 0.0"//new_line('a')// &
                 "sw_dtemp = -1.0"//new_line('a')// &
                 "sw_vis_frac = 2.0"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 10, "ten shortwave reasons at once")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "shortwave='dEdd'"), "scheme reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "albedo_type='constant'"), "albedo_type reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "sw_vis_frac"), "band fraction reason")
   end subroutine test_sw_all_reasons

   subroutine test_sw_round_trip(error)
      !! OM3 values (`ice_in`: albicev .86, albicei .44, albsnowv .98, albsnowi .7, ahmax .1,
      !! sw_redist .true.; sw_frac and sw_dtemp unset so upstream) reach `ice_sw_params_t`.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ice_params_t) :: p
      real(wp), parameter :: tol = 1.0e-15_wp

      call parse("[ocean.ice_sw]"//new_line('a')// &
                 'shortwave = "ccsm3"'//new_line('a')// &
                 'albedo_type = "ccsm3"'//new_line('a')// &
                 "albicev = 0.86"//new_line('a')// &
                 "albicei = 0.44"//new_line('a')// &
                 "albsnowv = 0.98"//new_line('a')// &
                 "albsnowi = 0.7"//new_line('a')// &
                 "ahmax = 0.1"//new_line('a')// &
                 "sw_redist = true"//new_line('a')// &
                 "sw_frac = 0.8"//new_line('a')// &
                 "sw_dtemp = 0.03"//new_line('a')// &
                 "sw_vis_frac = 0.6"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "OM3 shortwave values accepted")
      if (allocated(error)) return
      p = ice_params_from_config(cfg)
      call check(error, abs(p%sw%albicev - 0.86_wp) < tol, "albicev")
      if (allocated(error)) return
      call check(error, abs(p%sw%albicei - 0.44_wp) < tol, "albicei")
      if (allocated(error)) return
      call check(error, abs(p%sw%albsnowv - 0.98_wp) < tol, "albsnowv")
      if (allocated(error)) return
      call check(error, abs(p%sw%albsnowi - 0.7_wp) < tol, "albsnowi")
      if (allocated(error)) return
      call check(error, abs(p%sw%ahmax - 0.1_wp) < tol, "ahmax")
      if (allocated(error)) return
      call check(error, p%sw%sw_redist, .true., "sw_redist")
      if (allocated(error)) return
      call check(error, abs(p%sw%sw_frac - 0.8_wp) < tol, "sw_frac")
      if (allocated(error)) return
      call check(error, abs(p%sw%sw_dtemp - 0.03_wp) < tol, "sw_dtemp")
      if (allocated(error)) return
      call check(error, abs(p%sw%sw_vis_frac - 0.6_wp) < tol, "sw_vis_frac")
   end subroutine test_sw_round_trip

   subroutine test_sw_kernel_defaults(error)
      !! The D7.2 kernels fed with the parameters of the default config give bit-for-bit the
      !! result they give with their own module defaults.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ice_params_t) :: p
      real(wp), parameter :: hi(4) = [0.05_wp, 0.4_wp, 1.3_wp, 3.0_wp]
      real(wp), parameter :: hs(4) = [0.0_wp, 0.03_wp, 0.2_wp, 0.0_wp]
      real(wp), parameter :: ts(4) = [-15.0_wp, -0.5_wp, 0.0_wp, -3.0_wp]
      real(wp) :: a(8), b(8), fa(3), fb(3), ia(4), ib(4), fhp, fhd
      integer :: m

      p = ice_params_from_config(cfg)
      fhp = ice_albedo_fhtan(p%sw%ahmax)
      fhd = ice_albedo_fhtan(ICE_AHMAX_DEFAULT)
      do m = 1, 4
         call ice_albedos_ccsm3(hi(m), hs(m), ts(m), p%sw%albicev, p%sw%albicei, p%sw%albsnowv, &
                                p%sw%albsnowi, fhp, p%c%snowpatch, a(1), a(2), a(3), a(4), a(5), a(6), a(7))
         call ice_albedos_ccsm3(hi(m), hs(m), ts(m), ICE_ALBICEV_DEFAULT, ICE_ALBICEI_DEFAULT, &
                                ICE_ALBSNOWV_DEFAULT, ICE_ALBSNOWI_DEFAULT, fhd, ICE_SNOWPATCH_DEFAULT, &
                                b(1), b(2), b(3), b(4), b(5), b(6), b(7))
         call check(error, all(a(1:7) == b(1:7)), "albedos bitwise equal")
         if (allocated(error)) return
         call ice_absorbed_ccsm3(4, hi(m), a(5), 100.0_wp*p%sw%sw_vis_frac, 100.0_wp*(1.0_wp - p%sw%sw_vis_frac), &
                                 a(1), a(2), a(3), a(4), fa(1), fa(2), fa(3), ia)
         call ice_absorbed_ccsm3(4, hi(m), b(5), 100.0_wp*0.52_wp, 100.0_wp*(1.0_wp - 0.52_wp), b(1), b(2), b(3), b(4), &
                                 fb(1), fb(2), fb(3), ib)
         call check(error, all(fa == fb) .and. all(ia == ib), "absorbed solar bitwise equal")
         if (allocated(error)) return
      end do
   end subroutine test_sw_kernel_defaults

   subroutine test_transport_defaults(error)
      !! `advection = 'remap'` (upstream default) and `transport_check = .false.`;
      !! the default configuration (scheme sis2) needs no refusal.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ice_params_t) :: p

      p = ice_params_from_config(cfg)
      call check(error, p%transport%advection, ICE_ADVECT_REMAP, "advection default is remap")
      if (allocated(error)) return
      call check(error, p%transport%check, .false., "transport_check default off")
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "defaults need no refusal under sis2")
   end subroutine test_transport_defaults

   subroutine test_transport_refusals(error)
      !! Every refusal of the transport keys, with its message.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      ! remap and upwind are both accepted (remap is runnable since the remap PR), under sis2 and under cice
      call parse("[ocean.ice_dyn]"//new_line('a')// &
                 'advection = "remap"'//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, has_msg(cfg, "advection="), .false., "remap accepted under sis2")
      if (allocated(error)) return
      call parse("[ocean.ice]"//new_line('a')// &
                 'scheme = "cice"'//new_line('a')// &
                 "[ocean.ice_dyn]"//new_line('a')// &
                 'advection = "remap"'//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, has_msg(cfg, "advection="), .false., "remap accepted under cice")
      if (allocated(error)) return
      call parse("[ocean.ice]"//new_line('a')// &
                 'scheme = "cice"'//new_line('a')// &
                 "[ocean.ice_dyn]"//new_line('a')// &
                 'advection = "upwind"'//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, has_msg(cfg, "advection="), .false., "upwind accepted under cice")
      if (allocated(error)) return
      ! an unknown spelling fails the strict schema
      call check(error, parse_fails("[ocean.ice_dyn]"//new_line('a')// &
                                    'advection = "ppm"'//new_line('a')), "unknown advection spelling rejected")
      if (allocated(error)) return
      call check(error, parse_fails("[ocean.ice_dyn]"//new_line('a')// &
                                    "transport_check = 3"//new_line('a')), "transport_check is a logical")
   end subroutine test_transport_refusals

   subroutine test_ice_ocean_coupling_knobs(error)
      !! `[ocean.ice_dyn] implicit_ocean_drag` (default on) and `tilt_ssh` (`"bt_mean"` default, `"snapshot"`):
      !! defaults, a round trip, the enum refusal, and no configure-time refusal for either spelling.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call check(error, cfg%ocean%ice_dyn%implicit_ocean_drag, .true., "implicit_ocean_drag defaults on")
      if (allocated(error)) return
      call check(error, trim(cfg%ocean%ice_dyn%tilt_ssh) == "bt_mean", .true., "tilt_ssh defaults to bt_mean")
      if (allocated(error)) return
      call parse("[ocean.ice_dyn]"//new_line('a')// &
                 "implicit_ocean_drag = false"//new_line('a')// &
                 'tilt_ssh = "snapshot"'//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, cfg%ocean%ice_dyn%implicit_ocean_drag, .false., "implicit_ocean_drag round trip")
      if (allocated(error)) return
      call check(error, trim(cfg%ocean%ice_dyn%tilt_ssh) == "snapshot", .true., "tilt_ssh round trip")
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "both knobs are inert (never refused) under the default scheme")
      if (allocated(error)) return
      call check(error, parse_fails("[ocean.ice_dyn]"//new_line('a')// &
                                    'tilt_ssh = "mean"'//new_line('a')), "an unknown tilt_ssh spelling is rejected")
      if (allocated(error)) return
      call check(error, parse_fails("[ocean.ice_dyn]"//new_line('a')// &
                                    "implicit_ocean_drag = 3"//new_line('a')), "implicit_ocean_drag is a logical")
   end subroutine test_ice_ocean_coupling_knobs

   subroutine test_transport_round_trip(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ice_params_t) :: p

      call parse("[ocean.ice_dyn]"//new_line('a')// &
                 'advection = "upwind"'//new_line('a')// &
                 "transport_check = true"//new_line('a'), cfg, error)
      if (allocated(error)) return
      p = ice_params_from_config(cfg)
      call check(error, p%transport%advection, ICE_ADVECT_UPWIND, "advection round trip")
      if (allocated(error)) return
      call check(error, p%transport%check, .true., "transport_check round trip")
   end subroutine test_transport_round_trip

   subroutine test_dyn_defaults(error)
      !! `[ocean.ice_dyn]` defaults are the upstream CICE code defaults
      !! (written out from its parameter table).
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ice_params_t) :: p
      real(wp), parameter :: tol = 1.0e-15_wp

      p = ice_params_from_config(cfg)
      call check(error, p%dyn%ndte, 120)
      if (allocated(error)) return
      call check(error, abs(p%dyn%elasticDamp - 0.36_wp) < tol, "elasticDamp 0.36")
      if (allocated(error)) return
      call check(error, p%dyn%revised_evp, .false.)
      if (allocated(error)) return
      call check(error, abs(p%dyn%arlx - 300.0_wp) < tol .and. abs(p%dyn%brlx - 300.0_wp) < tol, "arlx = brlx = 300")
      if (allocated(error)) return
      call check(error, abs(p%dyn%e_yieldcurve - 2.0_wp) < tol .and. abs(p%dyn%e_plasticpot - 2.0_wp) < tol, "e = 2")
      if (allocated(error)) return
      call check(error, abs(p%dyn%Ktens) < tol, "Ktens 0")
      if (allocated(error)) return
      call check(error, abs(p%dyn%deltaminEVP - 1.0e-11_wp) < 1.0e-26_wp, "deltaminEVP 1e-11")
      if (allocated(error)) return
      call check(error, p%dyn%capping_max, .true., "capping max")
      if (allocated(error)) return
      call check(error, abs(p%dyn%dyn_area_min - 1.0e-11_wp) < 1.0e-26_wp, "dyn_area_min 1e-11")
      if (allocated(error)) return
      call check(error, abs(p%dyn%dyn_mass_min - 1.0e-10_wp) < 1.0e-25_wp, "dyn_mass_min 1e-10")
      if (allocated(error)) return
      call check(error, abs(p%dyn%rheo_area_min - 1.0e-3_wp) < 1.0e-18_wp, "rheo_area_min 1e-3")
      if (allocated(error)) return
      call check(error, p%dyn%free_drift_approx, .true., "free_drift_approx")
      if (allocated(error)) return
      call check(error, p%dyn%visc_method, ICE_VISC_AVG_ZETA)
      if (allocated(error)) return
      call check(error, abs(p%dyn%cdn_ocn - 0.00536_wp) < tol, "cdn_ocn 0.00536")
      if (allocated(error)) return
      call check(error, abs(p%dyn%vel_cap - 10.0_wp) < tol, "vel_cap 10")
      if (allocated(error)) return
      call check(error, abs(p%dyn%cosw - 1.0_wp) < tol .and. abs(p%dyn%sinw) < tol, "no turning angle")
   end subroutine test_dyn_defaults

   subroutine test_dyn_refusals(error)
      !! Every illegal value is accepted by the parser and refused by the check
      !! with a message naming the knob.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "ndte = 0"//new_line('a'), "ndte must be >= 1", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "ndte = -5"//new_line('a'), "ndte must be >= 1", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "elasticDamp = 0.0"//new_line('a'), "elasticDamp must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "revised_evp = true"//new_line('a')// &
                          "arlx = 0.0"//new_line('a'), "arlx must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "revised_evp = true"//new_line('a')// &
                          "brlx = -1.0"//new_line('a'), "brlx must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "e_yieldcurve = 0.0"//new_line('a'), "e_yieldcurve must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "e_plasticpot = -2.0"//new_line('a'), "e_plasticpot must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "Ktens = 1.0"//new_line('a'), "Ktens must be in [0, 1)", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "Ktens = -0.1"//new_line('a'), "Ktens must be in [0, 1)", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "deltaminEVP = 0.0"//new_line('a'), "deltaminEVP must be > 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          'capping_method = "min"'//new_line('a'), "capping_method must be", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "dyn_area_min = -1.0e-3"//new_line('a'), "dyn_area_min must be >= 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "dyn_mass_min = -1.0"//new_line('a'), "dyn_mass_min must be >= 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "rheo_area_min = -1.0"//new_line('a'), "rheo_area_min must be >= 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          'visc_method = "avg_viscosity"'//new_line('a'), "visc_method must be", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "cdn_ocn = -0.1"//new_line('a'), "cdn_ocn must be >= 0", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice_dyn]"//new_line('a')// &
                          "vel_cap = 0.0"//new_line('a'), "vel_cap must be > 0", error)
      if (allocated(error)) return
      ! legal alternatives are accepted
      call parse("[ocean.ice_dyn]"//new_line('a')// &
                 "revised_evp = true"//new_line('a')// &
                 'capping_method = "sum"'//new_line('a')// &
                 'visc_method = "avg_strength"'//new_line('a')// &
                 "Ktens = 0.2"//new_line('a')// &
                 "ndte = 240"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "legal alternatives accepted")
      if (allocated(error)) return
      ! revised-only relaxation parameters are not checked under the classic EVP
      call parse("[ocean.ice_dyn]"//new_line('a')// &
                 "arlx = -3.0"//new_line('a')// &
                 "brlx = 0.0"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 0, "arlx/brlx unused (classic EVP) are not refused")
   end subroutine test_dyn_refusals

   subroutine test_dyn_all_reasons(error)
      !! Every dynamics refusal is reported together (and with the other groups').
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call parse("[ocean.ice_dyn]"//new_line('a')// &
                 "ndte = 0"//new_line('a')// &
                 "elasticDamp = -1.0"//new_line('a')// &
                 "e_yieldcurve = 0.0"//new_line('a')// &
                 "e_plasticpot = 0.0"//new_line('a')// &
                 "Ktens = 2.0"//new_line('a')// &
                 "deltaminEVP = 0.0"//new_line('a')// &
                 'capping_method = "x"'//new_line('a')// &
                 "dyn_area_min = -1.0"//new_line('a')// &
                 "dyn_mass_min = -1.0"//new_line('a')// &
                 "rheo_area_min = -1.0"//new_line('a')// &
                 'visc_method = "x"'//new_line('a')// &
                 "cdn_ocn = -1.0"//new_line('a')// &
                 "vel_cap = -1.0"//new_line('a')// &
                 "[ocean.ice_ridge]"//new_line('a')// &
                 "Cf = 0.0"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 14, "13 dynamics reasons + 1 ridge reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "ndte must be >= 1") .and. has_msg(cfg, "elasticDamp must be > 0") .and. &
                 has_msg(cfg, "Ktens must be in") .and. has_msg(cfg, "capping_method must be") .and. &
                 has_msg(cfg, "visc_method must be") .and. has_msg(cfg, "vel_cap must be > 0") .and. &
                 has_msg(cfg, "Cf must be > 0"), "reasons present")
      if (allocated(error)) return
      call parse("[ocean.ice_dyn]"//new_line('a')// &
                 "revised_evp = true"//new_line('a')// &
                 "arlx = 0.0"//new_line('a')// &
                 "brlx = 0.0"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 2, "revised EVP: arlx and brlx both reported")
   end subroutine test_dyn_all_reasons

   subroutine test_step_defaults(error)
      !! The step-envelope knobs default to the supported values, and a plain `scheme='cice'` input trips none of
      !! them (only the three envelope reasons a bare input lacks).
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call check(error, cfg%ocean%ice_dyn%ndtd, 1, "ndtd default")
      if (allocated(error)) return
      call check(error, cfg%ocean%ice%dt_ice <= 0.0_wp, "dt_ice default: the outer step")
      if (allocated(error)) return
      call parse("[ocean.ice]"//new_line('a')// &
                 'scheme = "cice"'//new_line('a')// &
                 "[ocean.ice_dyn]"//new_line('a')// &
                 'advection = "upwind"'//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error, count_msgs(cfg), 5, "only the envelope refusals (enable, components, hfreeze, dynamics, transport)")
   end subroutine test_step_defaults

   subroutine test_step_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      character(len=*), parameter :: CICE = "[ocean.ice]"//new_line('a')// &
                                     'scheme = "cice"'//new_line('a')// &
                                     "[ocean.ice_dyn]"//new_line('a')// &
                                     'advection = "upwind"'//new_line('a')

      call parse(CICE, cfg, error)
      if (allocated(error)) return
      cfg%nghost = 2
      call check(error, has_msg(cfg, "nghost >= 3"), "nghost = 2 refused")
      if (allocated(error)) return
      cfg%nghost = 3
      cfg%px = 2
      call check(error,.not. has_msg(cfg, "single-rank"), "px*py > 1 is accepted (stage A: no fold)")
      if (allocated(error)) return
      cfg%ocean%ice%ledger = .true.
      call check(error,.not. has_msg(cfg, "ledger"), "the ledger on several ranks is accepted (global EFP sums)")
      if (allocated(error)) return
      cfg%ocean%ice%ledger = .false.
      cfg%px = 1
      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          'scheme = "cice"'//new_line('a')// &
                          "[ocean.ice_dyn]"//new_line('a')// &
                          'advection = "upwind"'//new_line('a')// &
                          "ndtd = 2"//new_line('a'), "ndtd /= 1", error)
      if (allocated(error)) return
      call expect_refusal("[ocean.ice]"//new_line('a')// &
                          'scheme = "cice"'//new_line('a')// &
                          "dt_ice = 450.0"//new_line('a')// &
                          "[ocean.ice_dyn]"//new_line('a')// &
                          'advection = "upwind"'//new_line('a')// &
                          "[time]"//new_line('a')// &
                          "dt_fixed = 900.0"//new_line('a'), &
                          "dt_ice must equal the outer step", error)
      if (allocated(error)) return
      ! the equal value is accepted
      call parse("[ocean.ice]"//new_line('a')// &
                 'scheme = "cice"'//new_line('a')// &
                 "dt_ice = 900.0"//new_line('a')// &
                 "[ocean.ice_dyn]"//new_line('a')// &
                 'advection = "upwind"'//new_line('a')// &
                 "[time]"//new_line('a')// &
                 "dt_fixed = 900.0"//new_line('a'), cfg, error)
      if (allocated(error)) return
      call check(error,.not. has_msg(cfg, "dt_ice"), "dt_ice = dt_fixed accepted")
      if (allocated(error)) return
      ! a non-finite dt_ice is refused
      call parse(CICE, cfg, error)
      if (allocated(error)) return
      cfg%ocean%ice%dt_ice = ieee_value(1.0_wp, ieee_quiet_nan)
      call check(error, has_msg(cfg, "dt_ice must be finite"), "a NaN dt_ice is refused")
      if (allocated(error)) return
      ! none of the envelope refusals applies under the default scheme
      call parse("[ocean.ice_dyn]"//new_line('a')// &
                 "ndtd = 2"//new_line('a'), cfg, error)
      if (allocated(error)) return
      cfg%nghost = 2
      call check(error, count_msgs(cfg), 0, "scheme='sis2' untouched by the cice envelope")
   end subroutine test_step_refusals

   subroutine test_step_all_reasons(error)
      !! Every envelope reason is reported together with the scheme refusal.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg

      call parse("[ocean.ice]"//new_line('a')// &
                 'scheme = "cice"'//new_line('a')// &
                 "dt_ice = 100.0"//new_line('a')// &
                 "[ocean.ice_dyn]"//new_line('a')// &
                 'advection = "upwind"'//new_line('a')// &
                 "ndtd = 3"//new_line('a')// &
                 "[time]"//new_line('a')// &
                 "dt_fixed = 900.0"//new_line('a'), cfg, error)
      if (allocated(error)) return
      cfg%nghost = 2
      cfg%px = 2
      cfg%ocean%ice%ledger = .true.
      call check(error, count_msgs(cfg), 8, "envelope x5 + nghost + ndtd + dt_ice (the ledger on several ranks is not a refusal)")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "needs enable=true"), "envelope reason")
      if (allocated(error)) return
      call check(error, has_msg(cfg, "nghost >= 3") .and. has_msg(cfg, "ndtd /= 1") .and. has_msg(cfg, "dt_ice must equal") &
                 .and. .not. has_msg(cfg, "single-rank"), "every envelope reason")
   end subroutine test_step_all_reasons

   subroutine test_unrepresentable(error)
      !! The options the port excludes entirely (melt ponds, floe-size distribution, wave fracture, biogeochemistry,
      !! aerosols, snow physics, EAP/VP rheology) have NO knob: the input parser rejects each one, so they cannot be
      !! requested; those that do have a knob (mushy, delta-Eddington, `calc_Tsfc`, ...) are refused by the earlier tests.
      type(error_type), allocatable, intent(out) :: error

      call check(error, parse_fails("[ocean.ice]"//new_line('a')// &
                                    "tr_pond_lvl = true"//new_line('a')), "melt ponds have no knob")
      if (allocated(error)) return
      call check(error, parse_fails("[ocean.ice]"//new_line('a')// &
                                    "tr_fsd = true"//new_line('a')), "the floe size distribution has no knob")
      if (allocated(error)) return
      call check(error, parse_fails("[ocean.ice]"//new_line('a')// &
                                    "wave_spec = true"//new_line('a')), "wave fracture has no knob")
      if (allocated(error)) return
      call check(error, parse_fails("[ocean.ice]"//new_line('a')// &
                                    "tr_aero = true"//new_line('a')), "aerosols have no knob")
      if (allocated(error)) return
      call check(error, parse_fails("[ocean.ice_dyn]"//new_line('a')// &
                                    "kdyn = 2"//new_line('a')), "VP/EAP rheology has no knob")
      if (allocated(error)) return
      call check(error, parse_fails("[ponds]"//new_line('a')// &
                                    "tr_pond_topo = true"//new_line('a')), "no ponds input")
   end subroutine test_unrepresentable

   subroutine test_dyn_round_trip(error)
      !! Each knob reaches `ice_params_t%dyn`.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ice_params_t) :: p
      real(wp), parameter :: tol = 1.0e-15_wp

      call parse("[ocean.ice_dyn]"//new_line('a')// &
                 "ndte = 240"//new_line('a')// &
                 "elasticDamp = 0.5"//new_line('a')// &
                 "revised_evp = true"//new_line('a')// &
                 "arlx = 150.0"//new_line('a')// &
                 "brlx = 250.0"//new_line('a')// &
                 "e_yieldcurve = 1.5"//new_line('a')// &
                 "e_plasticpot = 2.5"//new_line('a')// &
                 "Ktens = 0.2"//new_line('a')// &
                 "deltaminEVP = 2.0e-9"//new_line('a')// &
                 'capping_method = "sum"'//new_line('a')// &
                 "dyn_area_min = 1.0e-6"//new_line('a')// &
                 "dyn_mass_min = 1.0e-4"//new_line('a')// &
                 "rheo_area_min = 5.0e-3"//new_line('a')// &
                 "free_drift_approx = false"//new_line('a')// &
                 'visc_method = "avg_strength"'//new_line('a')// &
                 "cdn_ocn = 0.0045"//new_line('a')// &
                 "vel_cap = 3.0"//new_line('a'), cfg, error)
      if (allocated(error)) return
      p = ice_params_from_config(cfg)
      call check(error, p%dyn%ndte, 240)
      if (allocated(error)) return
      call check(error, abs(p%dyn%elasticDamp - 0.5_wp) < tol, "elasticDamp")
      if (allocated(error)) return
      call check(error, p%dyn%revised_evp, .true., "revised_evp")
      if (allocated(error)) return
      call check(error, abs(p%dyn%arlx - 150.0_wp) < tol .and. abs(p%dyn%brlx - 250.0_wp) < tol, "arlx brlx")
      if (allocated(error)) return
      call check(error, abs(p%dyn%e_yieldcurve - 1.5_wp) < tol .and. abs(p%dyn%e_plasticpot - 2.5_wp) < tol, "e")
      if (allocated(error)) return
      call check(error, abs(p%dyn%Ktens - 0.2_wp) < tol, "Ktens")
      if (allocated(error)) return
      call check(error, abs(p%dyn%deltaminEVP - 2.0e-9_wp) < 1.0e-24_wp, "deltaminEVP")
      if (allocated(error)) return
      call check(error, p%dyn%capping_max, .false., "capping sum")
      if (allocated(error)) return
      call check(error, abs(p%dyn%dyn_area_min - 1.0e-6_wp) < 1.0e-21_wp, "dyn_area_min")
      if (allocated(error)) return
      call check(error, abs(p%dyn%dyn_mass_min - 1.0e-4_wp) < 1.0e-19_wp, "dyn_mass_min")
      if (allocated(error)) return
      call check(error, abs(p%dyn%rheo_area_min - 5.0e-3_wp) < 1.0e-18_wp, "rheo_area_min")
      if (allocated(error)) return
      call check(error, p%dyn%free_drift_approx, .false., "free_drift_approx")
      if (allocated(error)) return
      call check(error, p%dyn%visc_method, ICE_VISC_AVG_STRENGTH)
      if (allocated(error)) return
      call check(error, abs(p%dyn%cdn_ocn - 0.0045_wp) < tol .and. abs(p%dyn%vel_cap - 3.0_wp) < tol, "cdn_ocn vel_cap")
   end subroutine test_dyn_round_trip

end module test_cice_config
