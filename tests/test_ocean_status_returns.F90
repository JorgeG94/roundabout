!! Unit tests for the ocean solver-creation path's optional `ierr` contract
!! (`rdb_ocean_status.F90`, P0 of the Python runtime API plan).  Closes the
!! P0.1 adversarial-review finding F3: before this file, none of the ~99
!! `ierr`-present branches P0 added were exercised by the test suite — the
!! 177/177-green result P0 shipped with only ever ran the ABSENT half of
!! every new branch.
!!
!! Also serves as the F1 regression gate: `metrics_fill_from_supergrid` on a
!! missing NetCDF file, called with `ierr` PRESENT, must RETURN
!! `OCEAN_STATUS_ERR_IO` — not `error stop` the process.  Before the F1 fix,
!! this test would abort the whole ctest binary instead of failing cleanly.
!!
!! NetCDF I/O (the F1 gate opens/reads a file) — must run with
!! OMP_NUM_THREADS=1, same as every other NetCDF-touching test.
module test_ocean_status_returns
   use, intrinsic :: iso_c_binding, only: c_associated, c_char, c_int, c_null_ptr, c_ptr
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_teardown
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_eos, only: eos_t, eos_validate
   use rdb_ocean_metrics, only: ocean_metrics_t, metrics_fill_from_supergrid
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_CONFIG_PARSE, &
                               OCEAN_STATUS_ERR_CONFIG_VALIDATE, OCEAN_STATUS_ERR_SETUP, &
                               OCEAN_STATUS_ERR_IO
   use rdb_error_ring, only: error_ring_clear, error_ring_get, error_ring_count, &
                             ERROR_RING_MSG_LEN
   implicit none
   private

   public :: collect_ocean_status_returns_tests

   interface
      function rdb_ocean_create_from_string(config_text, config_len, handle_out) &
         result(status) bind(c, name="rdb_ocean_create_from_string")
         import :: c_char, c_int, c_ptr
         implicit none
         integer(c_int), intent(in), value :: config_len
         character(kind=c_char), intent(in) :: config_text(config_len)
         type(c_ptr), intent(out) :: handle_out
         integer(c_int) :: status
      end function rdb_ocean_create_from_string

      function rdb_ocean_destroy(c_handle) result(status) &
         bind(c, name="rdb_ocean_destroy")
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), intent(inout) :: c_handle
         integer(c_int) :: status
      end function rdb_ocean_destroy

      function rdb_ocean_last_error(idx, buf, cap) result(len_out) &
         bind(c, name="rdb_ocean_last_error")
         import :: c_char, c_int
         implicit none
         integer(c_int), intent(in), value :: idx
         integer(c_int), intent(in), value :: cap
         character(kind=c_char), intent(out) :: buf(cap)
         integer(c_int) :: len_out
      end function rdb_ocean_last_error
   end interface

   integer(c_int), parameter :: ERR_IO = 5

contains

   subroutine collect_ocean_status_returns_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("status_bad_nml_returns_config_parse", &
                               test_bad_nml_returns_config_parse), &
                  new_unittest("status_bad_crossknob_returns_config_validate", &
                               test_bad_crossknob_returns_config_validate), &
                  new_unittest("status_bad_eos_variant_returns_setup", &
                               test_bad_eos_variant_returns_setup), &
                  new_unittest("status_missing_supergrid_file_returns_io_no_abort", &
                               test_missing_supergrid_file_returns_io), &
                  new_unittest("status_good_config_returns_ok", &
                               test_good_config_returns_ok), &
                  new_unittest("status_no_barotropic_step_is_refused", &
                               test_no_barotropic_step_is_refused), &
                  new_unittest("status_ring_carries_specific_message", &
                               test_ring_carries_specific_message), &
                  new_unittest("status_ring_survives_threading_wrapper", &
                               test_ring_survives_threading_wrapper) &
                  ]
   end subroutine collect_ocean_status_returns_tests

   subroutine test_bad_nml_returns_config_parse(error)
      !! `read_config_from_toml_string` with `ierr` PRESENT on an unknown
      !! input key must return `ERR_CONFIG_PARSE`, not `error stop`.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      character(len=:), allocatable :: nml
      integer :: ierr

      nml = "[grid]"//new_line("a")// &
            "nx = 8"//new_line("a")// &
            "ny = 6"//new_line("a")// &
            "totally_bogus_key = 1"//new_line("a")
      ierr = -999
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_ERR_CONFIG_PARSE, &
                 "unknown input key returns ERR_CONFIG_PARSE")
   end subroutine test_bad_nml_returns_config_parse

   subroutine test_bad_crossknob_returns_config_validate(error)
      !! `validate_config` with `ierr` PRESENT on a semantically-invalid
      !! cross-knob (nx < 1) must return `ERR_CONFIG_VALIDATE`, not
      !! `error stop`.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr

      cfg%nx = 0
      ierr = -999
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_ERR_CONFIG_VALIDATE, &
                 "nx < 1 returns ERR_CONFIG_VALIDATE")
   end subroutine test_bad_crossknob_returns_config_validate

   subroutine test_bad_eos_variant_returns_setup(error)
      !! `eos_validate` with `ierr` PRESENT on an unrecognised
      !! `eos%variant` must return `ERR_SETUP`, not `error stop` — the
      !! `configure_ocean_*` setup-chain stage of the status taxonomy.
      type(error_type), allocatable, intent(out) :: error
      type(eos_t) :: eos
      integer :: ierr

      eos%variant = -999
      ierr = -999
      call eos_validate(eos, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_ERR_SETUP, &
                 "unknown eos%variant returns ERR_SETUP")
   end subroutine test_bad_eos_variant_returns_setup

   subroutine test_missing_supergrid_file_returns_io(error)
      !! F1 regression gate: `metrics_fill_from_supergrid` on a missing
      !! file, with `ierr` PRESENT, must RETURN `OCEAN_STATUS_ERR_IO`.
      !! Before the F1 fix, `nc_check` (`rdb_io_netcdf.F90`) sat under
      !! this call with no status path and `error stop`-ed unconditionally
      !! — this test would have aborted the whole ctest binary rather than
      !! failing cleanly.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      integer :: ierr

      call grid%init(8, 6, 3, 1.0_wp, 1.0_wp)
      call metrics%init(grid)
      ierr = -999
      call metrics_fill_from_supergrid(metrics, grid, &
                                       "tests/does_not_exist_p0_1_f1_gate.nc", ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_ERR_IO, &
                 "missing supergrid file returns ERR_IO instead of aborting")
   end subroutine test_missing_supergrid_file_returns_io

   subroutine test_good_config_returns_ok(error)
      !! The success path: a well-formed input string + a valid config
      !! must both report `OCEAN_STATUS_OK` through `ierr`, not merely
      !! "no abort" — the ABSENT-`ierr` legacy tests never assert the
      !! numeric value on success either.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      character(len=:), allocatable :: nml
      integer :: ierr

      nml = "[sim]"//new_line("a")// &
            'sim_type = "ocean"'//new_line("a")// &
            "[grid]"//new_line("a")// &
            "nx = 8"//new_line("a")// &
            "ny = 6"//new_line("a")// &
            "dx = 2000.0"//new_line("a")// &
            "dy = 2000.0"//new_line("a")// &
            "[nonhydrostatic]"//new_line("a")// &
            "nz_layers = 3"//new_line("a")// &
            "[time]"//new_line("a")// &
            "t_end = 86400.0"//new_line("a")// &
            "dt_fixed = 300.0"//new_line("a")
      ierr = -999
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "well-formed input parses to OCEAN_STATUS_OK")
      if (allocated(error)) return

      ierr = -999
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "well-formed config validates to OCEAN_STATUS_OK")
   end subroutine test_good_config_returns_ok

   subroutine test_no_barotropic_step_is_refused(error)
      !! `[ocean.bt]` with none of `n_inner`, `auto_n_inner`, `dtbt` is refused by
      !! `engine_setup`, naming the line to add; each of them, and an explicit
      !! `n_inner = 0`, is accepted.
      !! Diagnostics are off because a build without NetCDF refuses them.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: NL = new_line("a")
      character(len=*), parameter :: KEYS(5) = [character(len=20) :: "", "auto_n_inner = true", &
                                                                                       "n_inner = 20", "dtbt = -0.9", "n_inner = 0"]
      type(config_t) :: cfg
      type(ocean_engine_t) :: engine
      integer :: ierr, i

      call comm_env_init()
      call comm_env_setup_roles(.false.)
      do i = 1, size(KEYS)
         call read_config_from_toml_string("[grid]"//NL//"nx = 6"//NL//"ny = 4"//NL//"dx = 1000.0"//NL// &
                                           "dy = 1000.0"//NL//"[time]"//NL//"dt_fixed = 100.0"//NL// &
                                           "t_end = 800.0"//NL//"[nonhydrostatic]"//NL//"nz_layers = 4"//NL// &
                                           "[ocean.topo]"//NL//"max_depth = 100.0"//NL// &
                                           "[ocean.diag]"//NL//"enabled = false"//NL// &
                                           "[ocean.bt]"//NL//trim(KEYS(i))//NL, cfg, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "input did not parse: "//trim(KEYS(i)))
         if (allocated(error)) return
         call error_ring_clear()
         call engine_setup(engine, cfg, ierr, validate_only=.true.)
         call check(error, ierr == merge(OCEAN_STATUS_ERR_SETUP, OCEAN_STATUS_OK, i == 1), &
                    "engine_setup verdict for '"//trim(KEYS(i))//"'")
         if (allocated(error)) return
         if (i == 1) then
            call check(error, index(error_ring_get(0), "auto_n_inner = true") > 0, &
                       "the refusal names the line to add")
            if (allocated(error)) return
         end if
         call engine_teardown(engine)
      end do
   end subroutine test_no_barotropic_step_is_refused

   subroutine test_ring_carries_specific_message(error)
      !! The error ring: `fail()` (called internally by `eos_validate` on an
      !! unknown `eos%variant`, migrated in this same phase) must push the
      !! SPECIFIC reason onto the ring, retrievable at index 0 — not just
      !! set the coarse `ierr` code. `RuntimeError: error 3` is exactly
      !! what this ring exists to prevent (D4.1,
      !! `06_python_surface_design.md`).
      type(error_type), allocatable, intent(out) :: error
      type(eos_t) :: eos
      integer :: ierr
      character(len=ERROR_RING_MSG_LEN) :: msg

      call error_ring_clear()
      call check(error, error_ring_count() == 0, "ring starts empty after clear")
      if (allocated(error)) return

      eos%variant = -999
      ierr = -999
      call eos_validate(eos, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_ERR_SETUP, "unknown eos%variant returns ERR_SETUP")
      if (allocated(error)) return

      call check(error, error_ring_count() >= 1, "the failure pushed at least one ring entry")
      if (allocated(error)) return
      msg = error_ring_get(0)
      call check(error, index(msg, "eos%variant") > 0, &
                 "ring[0] carries the SPECIFIC reason ('unknown eos%variant'), "// &
                 "not just the coarse ERR_SETUP code")
   end subroutine test_ring_carries_specific_message

   subroutine test_ring_survives_threading_wrapper(error)
      !! The error ring: the missing-supergrid-file path threads `ierr` from
      !! `metrics_fill_from_supergrid` up through `configure_ocean_metrics`, which must NOT push
      !! its own generic message when `ierr` is present. The ring's last entry must be the
      !! specific NetCDF reason, not a wrapper sentence: a single last-error slot would let the
      !! outer wrapper overwrite the inner one, and a ring keeps it.
      !!
      !! Drives the real C-ABI (`rdb_ocean_create_from_string` + `rdb_ocean_last_error`), not the
      !! bare Fortran routine, so it tests the Python-facing contract.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle
      character(len=:), allocatable :: nml
      character(kind=c_char) :: buf(256)
      integer(c_int) :: status, msg_len
      character(len=256) :: msg
      integer :: i

      nml = "[sim]"//new_line("a")// &
            'sim_type = "ocean"'//new_line("a")// &
            "[grid]"//new_line("a")// &
            "nx = 8"//new_line("a")// &
            "ny = 6"//new_line("a")// &
            "dx = 2000.0"//new_line("a")// &
            "dy = 2000.0"//new_line("a")// &
            "[nonhydrostatic]"//new_line("a")// &
            "nz_layers = 3"//new_line("a")// &
            "[time]"//new_line("a")// &
            "t_end = 86400.0"//new_line("a")// &
            "dt_fixed = 300.0"//new_line("a")// &
            "[ocean.topo]"//new_line("a")// &
            "max_depth = 200.0"//new_line("a")// &
            "[ocean.bt]"//new_line("a")// &
            "auto_n_inner = true"//new_line("a")// &
            "[tracer]"//new_line("a")// &
            "initial_salinity = 35.0"//new_line("a")// &
            "initial_temperature = 12.0"//new_line("a")// &
            "[ocean.diag]"//new_line("a")// &
            "enabled = false"//new_line("a")// &
            "[output]"//new_line("a")// &
            "output_to_file = false"//new_line("a")// &
            "[ocean.grid]"//new_line("a")// &
            'grid_config = "supergrid"'//new_line("a")// &
            'supergrid_file = "tests/does_not_exist_p0_1_f1_gate.nc"'//new_line("a")

      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      call check(error, status == ERR_IO, "create() with a missing supergrid_file returns ERR_IO")
      if (allocated(error)) return
      call check(error,.not. c_associated(handle), "rejected create leaves handle_out null")
      if (allocated(error)) return

      msg_len = rdb_ocean_last_error(0_c_int, buf, int(len(msg), c_int))
      call check(error, msg_len > 0, "the ring has a message at index 0")
      if (allocated(error)) return

      msg = ""
      do i = 1, min(int(msg_len), len(msg))
         msg(i:i) = buf(i)
      end do

      call check(error, index(msg, "NetCDF") > 0, &
                 "ring[0] is the SPECIFIC NetCDF reason (mentions 'NetCDF'), "// &
                 "surviving the configure_ocean_metrics threading wrapper")
      if (allocated(error)) return
      call check(error, index(msg, "configure_ocean_metrics") == 0, &
                 "ring[0] is NOT the generic outer-wrapper text — "// &
                 "the F2 regression this ring design exists to close")
      if (allocated(error)) return

      ! An out-of-range index is "nothing there", not an error/crash.
      msg_len = rdb_ocean_last_error(999_c_int, buf, int(len(msg), c_int))
      call check(error, msg_len == 0_c_int, "an out-of-range ring index returns length 0")
   end subroutine test_ring_survives_threading_wrapper

end module test_ocean_status_returns
