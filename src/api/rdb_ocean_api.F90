!! Ocean C ABI: lifecycle, accessors and the error ring.
!!
!! `bind(c)` entry points for create / step / destroy, introspection (time, step count, grid
!! shape, scalar diagnostics), the error ring, and the state-array getters/setters. The D<->H
!! contract is at `host_is_current` in `rdb_handle`; how to add an entry, in `docs/howto/extend_c_api.md`.
!!
!! Every entry point returns `integer(c_int)` status and never `error stop`: a library cannot
!! abort its host. Status codes reuse `rdb_ocean_status`, plus three handle-specific codes.
!!
!! Setup follows `benchmarks/bench_ocean.F90` exactly; that init ordering is load-bearing.
!!
!! Single live ocean handle, enforced by `g_handle_live`. Several modules hold process-global
!! state for "the one running simulation" (`rdb_ocean_halo`, `rdb_profiler`, ...), so a second
!! concurrent create would silently corrupt the first. The guard is ocean policy, so it lives here.
!!
!! `comm_env_finalize` is never exposed (irreversible). `comm_env_init` runs on every create.
!!
!! Failure contract: `rdb_ocean_create_from_string` calls `handle_destroy` on every non-OK branch,
!! so half-configured state is never reused. The one rollback boundary is destroy-the-whole-handle
!! at `create()`; do not add retry-with-the-same-handle.
module rdb_ocean_api
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_c_binding, only: c_char, c_double, c_int, c_loc, c_null_ptr, c_ptr
   use, intrinsic :: iso_fortran_env, only: output_unit
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use rdb_comm_env, only: comm_env_init
   use rdb_config, only: read_config_from_toml_string, validate_config
   use rdb_constants, only: wp
   use rdb_error_ring, only: fail, error_ring_push, error_ring_get, error_ring_count, &
                             error_ring_clear, ERROR_RING_MSG_LEN
#ifndef RDB_NO_NETCDF
   use rdb_io_netcdf, only: ensure_directory_exists
#endif
   use rdb_handle, only: ocean_handle_t, handle_create, handle_destroy, handle_check, &
                         HANDLE_OK
   use rdb_ice_dyn_c, only: ice_dyn_c_face_fraction
   use rdb_ice_ocean_coupler, only: ice_ocean_stress_flux, ice_ocean_stress_flux_c
   use rdb_ocean_balance_velocity, only: BALANCE_GEOSTROPHIC, BALANCE_GRADIENT
   ! NetCDF-free (deliberately NOT `rdb_bathymetry`, which requires
   ! RDB_ENABLE_NETCDF=ON purely because it also contains the NetCDF
   ! reader — see rdb_ocean_bathymetry_inject's module docstring). Renamed
   ! on import so the existing rdb_ocean_set_bathymetry call sites below
   ! are untouched.
   use rdb_ocean_bathymetry_inject, only: fill_bathymetry_ghosts_array => bathymetry_fill_ghosts_array
   use rdb_ocean_console, only: print_status_heading
   use rdb_ocean_diag_derived, only: derived_catalog_size, derived_catalog_name
   use rdb_ocean_diag_fills, only: canonical_diag_catalog_size, canonical_diag_catalog_name
   use rdb_ocean_dyn, only: ocean_dyn_flush_tracer_window
   use rdb_ocean_engine, only: engine_setup, engine_enter_data, engine_step, &
                               engine_step_ice, engine_step_finalize, engine_exit_data, &
                               engine_teardown
   use rdb_ocean_eos_compute, only: ocean_eos_compute
   use rdb_ocean_fold_apply, only: ocean_fold_wrap_eta_2d
   use rdb_ocean_halo, only: ocean_halo_is_decomposed
   use rdb_ocean_halo_state, only: ocean_halo_exchange_centre_field, &
                                   ocean_seam_refresh_surface_stress
   use rdb_ocean_halo_width, only: required_halo
   use rdb_ocean_ic_inject, only: staged_tracer_t
   use rdb_ocean_metrics, only: GRID_CONFIG_CARTESIAN, parse_grid_config
   use rdb_ocean_periodic, only: ocean_periodic_wrap_centre_2d
   use rdb_ocean_reinit, only: ocean_rebaseline_apply, ocean_balance_apply
   use rdb_ocean_state, only: ocean_state_restart_write
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_CONFIG_VALIDATE, &
                               OCEAN_STATUS_ERR_SETUP, OCEAN_STATUS_ERR_BAD_HANDLE, &
                               OCEAN_STATUS_ERR_ALREADY_EXISTS, &
                               OCEAN_STATUS_ERR_NOT_INITIALISED, &
                               OCEAN_STATUS_ERR_NOT_FOUND, OCEAN_STATUS_ERR_BAD_SHAPE, &
                               OCEAN_STATUS_ERR_NOT_PENDING, OCEAN_STATUS_ERR_IC_SEED
   use rdb_ocean_surface_flux, only: ocean_surface_flux_complete_interval
   implicit none
   private

   integer(c_int), parameter :: ABI_VERSION = 1_c_int
      !! Version of this interface. Keep equal to `RDB_OCEAN_ABI_VERSION` in `include/rdb_ocean.h`
      !! and to `ABI_VERSION` in `python/rdb/_ffi.py` (`python/tests/test_library.py` compares them),
      !! and raise all three when an existing function changes its arguments or meaning.

   public :: rdb_ocean_create_from_string
   public :: rdb_ocean_step
   public :: rdb_ocean_write_restart
   public :: rdb_ocean_destroy
   ! ---- pre-create geometry injection ----
   public :: rdb_ocean_create_pending
   public :: rdb_ocean_create_finalize
   public :: rdb_ocean_stage_bathymetry
   public :: rdb_ocean_stage_metrics
   public :: rdb_ocean_stage_topology
   public :: rdb_ocean_stage_h
   public :: rdb_ocean_stage_u
   public :: rdb_ocean_stage_v
   public :: rdb_ocean_stage_tracer
   public :: rdb_ocean_required_halo
   public :: rdb_ocean_get_time
   public :: rdb_ocean_get_step_count
   public :: rdb_ocean_get_flux_components
   public :: rdb_ocean_get_grid_info
   public :: rdb_ocean_get_total_mass
   public :: rdb_working_precision
   public :: rdb_ocean_abi_version
   ! ---- error ring ----
   public :: rdb_ocean_last_error
   public :: rdb_flush_logs
   ! ---- D<->H refresh ----
   public :: rdb_ocean_refresh_host
   ! ---- getters ----
   public :: rdb_ocean_get_h_layer_ptr
   public :: rdb_ocean_get_u_face_x_layer_ptr
   public :: rdb_ocean_get_v_face_y_layer_ptr
   public :: rdb_ocean_get_hu_ptr
   public :: rdb_ocean_get_hv_ptr
   public :: rdb_ocean_get_w_interface_ptr
   public :: rdb_ocean_get_rho_layer_ptr
   public :: rdb_ocean_get_b_ptr
   public :: rdb_ocean_get_bt_eta_ptr
   public :: rdb_ocean_get_tau_x_ptr
   public :: rdb_ocean_get_tau_y_ptr
   public :: rdb_ocean_get_q_heat_ptr
   public :: rdb_ocean_get_q_salt_ptr
   public :: rdb_ocean_get_kv_ptr
   public :: rdb_ocean_get_kt_ptr
   public :: rdb_ocean_get_ks_ptr
   public :: rdb_ocean_get_wet_t_ptr
   public :: rdb_ocean_get_field2d_ptr
   public :: rdb_ocean_get_has_lonlat
   ! ---- tracers by name ----
   public :: rdb_ocean_get_tracer_count
   public :: rdb_ocean_list_tracers
   public :: rdb_ocean_get_tracer_ptr
   ! ---- narrow setters ----
   public :: rdb_ocean_set_tracer
   public :: rdb_ocean_rebaseline
   public :: rdb_ocean_balance_live
   public :: rdb_ocean_stage_balance
   public :: rdb_ocean_set_h
   public :: rdb_ocean_set_u
   public :: rdb_ocean_set_v
   public :: rdb_ocean_set_bathymetry
   public :: rdb_ocean_set_wind
   public :: rdb_ocean_set_heat_flux
   public :: rdb_ocean_set_salt_flux
   ! ---- scalar diagnostics ----
   public :: rdb_ocean_get_kinetic_energy
   ! ---- diagnostics discoverability ----
   public :: rdb_ocean_derived_catalog_size
   public :: rdb_ocean_derived_catalog_name
   public :: rdb_ocean_canonical_catalog_size
   public :: rdb_ocean_canonical_catalog_name
   public :: rdb_ocean_get_diag_count
   public :: rdb_ocean_list_diags
   ! ---- in-memory diagnostic access ----
   public :: rdb_ocean_get_diagnostic_ptr

   logical, save :: g_handle_live = .false.
      !! True from a successful create() until destroy(). Guards the single-
      !! live-ocean-handle invariant (see module header). Module-`save`
      !! state is the correct tool here — it mirrors the process-global
      !! singletons it is protecting against, not a design smell.

   real(wp), parameter :: RHO0_DIAG = 1025.0_wp
      !! Reference density used ONLY to give the total-mass diagnostic
      !! (`rdb_ocean_get_total_mass`) units of kg. The solver itself is
      !! Boussinesq (continuity conserves volume/thickness, not mass), so
      !! this constant does not feed back into the dynamics anywhere — it
      !! exists purely so the diagnostic is dimensionally a mass rather than
      !! a bare volume, and cancels out of any before/after conservation
      !! check a caller does with it.

contains

   ! ================================================================
   ! Lifecycle
   ! ================================================================

   function rdb_ocean_create_from_string(config_text, config_len, handle_out) &
      result(status) bind(c, name="rdb_ocean_create_from_string")
      !! Build a config from an in-memory TOML document (no filesystem
      !! touch), set up the ocean dyn-core exactly as `bench_ocean` /
      !! `driver_run_ocean` do, map it onto the device, and hand back an
      !! opaque handle. On ANY failure, `handle_out` is `c_null_ptr` and the
      !! partially-built handle (if one was allocated) is freed — never a
      !! half-initialised handle escaping to the caller.
      integer(c_int), intent(in), value :: config_len
      character(kind=c_char), intent(in) :: config_text(config_len)
      type(c_ptr), intent(out) :: handle_out
      integer(c_int) :: status

      type(c_ptr) :: c_handle
      type(ocean_handle_t), pointer :: h
      character(len=:), allocatable :: text

      handle_out = c_null_ptr
      call error_ring_clear()

      if (g_handle_live) then
         call error_ring_push("rdb_ocean_create_from_string: a live ocean handle "// &
                              "already exists in this process (multi-instance is not "// &
                              "supported) — destroy it before creating another")
         status = int(OCEAN_STATUS_ERR_ALREADY_EXISTS, c_int)
         return
      end if

      call c_to_f_string(config_text, config_len, text)

      call build_pending_handle(text, c_handle, h, status)
      if (status /= int(OCEAN_STATUS_OK, c_int)) return   ! already destroyed
      g_handle_live = .true.

      ! Initialize the handle through the shared, config-driven engine setup.
      call complete_ocean_create(c_handle, h, status)
      handle_out = c_handle   ! c_null_ptr iff complete_ocean_create failed
   end function rdb_ocean_create_from_string

   subroutine build_pending_handle(text, c_handle, h, status)
       !! Shared prefix of `rdb_ocean_create_from_string` and `rdb_ocean_create_pending`: allocate
       !! a handle, parse and validate the config, check `dt_fixed`. Does NOT set `g_handle_live`;
       !! callers do, once they know their flow. On success `h` is fresh (not pending or
       !! initialised).
       !! On failure the handle is already destroyed and `h` is null; `c_handle` must not be
       !! touched.
      character(len=*), intent(in) :: text
      type(c_ptr), intent(out) :: c_handle
      type(ocean_handle_t), pointer, intent(out) :: h
      integer(c_int), intent(out) :: status

      integer :: ierr, hstat

      ! Bring the comm env up before anything touches it. `comm_world()` before MPI_Init aborts the
      ! process in an RDB_ENABLE_MPI=ON build, even for this single-rank API. `comm_env_init` is
      ! idempotent, so calling it per create is free. This does NOT help a host that has already
      ! called MPI_Init (mpi4py, a C driver): `pic_mpi_init` would double-initialise, and the
      ! `no-mpi-in-rdb` rule means this file cannot query MPI. That needs an upstream wrapper.
      call comm_env_init()

      c_handle = handle_create()
      hstat = handle_check(c_handle, h)
      if (hstat /= HANDLE_OK) then
         ! Unreachable in practice (we just created it), but never trust a
         ! resolve blindly — fail loud rather than dereference a null h.
         call handle_destroy(c_handle)
         h => null()
         status = int(OCEAN_STATUS_ERR_BAD_HANDLE, c_int)
         return
      end if

      call read_config_from_toml_string(text, h%cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) then
         status = int(ierr, c_int)
         call handle_destroy(c_handle)
         h => null()
         return
      end if

      call validate_config(h%cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) then
         status = int(ierr, c_int)
         call handle_destroy(c_handle)
         h => null()
         return
      end if

      if (h%cfg%dt_fixed <= 0.0_wp) then
         call error_ring_push("[time] dt_fixed must be positive, got "//to_string(h%cfg%dt_fixed)// &
                              ": the model advances with a fixed time step")
         status = int(OCEAN_STATUS_ERR_CONFIG_VALIDATE, c_int)
         call handle_destroy(c_handle)
         h => null()
         return
      end if

      status = int(OCEAN_STATUS_OK, c_int)
   end subroutine build_pending_handle

   subroutine complete_ocean_create(c_handle, h, status)
      !! Shared tail of `rdb_ocean_create_from_string` AND
      !! `rdb_ocean_create_finalize`: `engine_setup` ->
      !! resolved-`n_inner` check -> `engine_enter_data` -> finalize handle
      !! bookkeeping. Consumes whatever geometry `h%engine%staged_*` fields
      !! carry (empty/unset for the single-call path — byte-identical to
      !! a create without staging). On any failure, destroys the WHOLE handle (F9) and
      !! clears the single-live-handle guard; `c_handle` is `c_null_ptr` and
      !! `h` is null on return in that case, matching `rdb_ocean_destroy`'s
      !! out-null convention.
      type(c_ptr), intent(inout) :: c_handle
      type(ocean_handle_t), pointer, intent(inout) :: h
      integer(c_int), intent(out) :: status

      integer :: ierr, is
      logical :: pseudo_staged

      ! engine_setup consumes the staged tracers; remember whether the caller
      ! staged pseudo-salt itself before the balance tail decides on a re-seed.
      pseudo_staged = .false.
      if (allocated(h%engine%staged_tracers)) then
         do is = 1, size(h%engine%staged_tracers)
            if (trim(h%engine%staged_tracers(is)%name) == "pseudo_salt") pseudo_staged = .true.
            if (is_ts_name(h%engine%staged_tracers(is)%name)) h%user_set_ts = .true.
         end do
      end if

      call refuse_restart_misuse(h, ierr)
      if (ierr == OCEAN_STATUS_OK) then
         call engine_setup(h%engine, h%cfg, ierr, restart_file=h%cfg%restart_file, &
                           t_restart=h%clock%t, step_restart=h%clock%step)
      end if
      if (ierr /= OCEAN_STATUS_OK) then
         status = int(ierr, c_int)
         call handle_destroy(c_handle)
         g_handle_live = .false.
         h => null()
         return
      end if

      if (h%engine%n_inner < 1) then
         call error_ring_push("rdb_ocean_create: barotropic substep count "// &
                              "n_inner is unresolved (< 1) — set [ocean.bt] auto_n_inner "// &
                              "= .true. or n_inner explicitly")
         status = int(OCEAN_STATUS_ERR_SETUP, c_int)
         call handle_destroy(c_handle)
         g_handle_live = .false.
         h => null()
         return
      end if
      h%n_inner = h%engine%n_inner

      ! ---- Device placement ----
      call engine_enter_data(h%engine, h%cfg)
      ! `h%grid`/`h%state` are views onto the engine (see `ocean_handle_t`'s
      ! docstring) so every accessor body below (`h%grid%...`,
      ! `h%state%...`) keeps working unchanged.
      h%grid = h%engine%grid
      h%state => h%engine%state
      h%device_mapped = .true.
      call pull_ice_fields(h)

      ! Staged balance: needs the device-resident state, so it runs here and
      ! not inside `engine_setup`.  The rebaseline tail follows, so the caller
      ! never sees the intermediate (unbalanced) state.
      if (h%engine%staged_balance_mode /= 0) then
         call balance_and_rebaseline(h, h%engine%staged_balance_mode, &
                                     h%engine%staged_balance_ref_level, &
                                     .not. pseudo_staged, ierr)
         if (ierr /= OCEAN_STATUS_OK) then
            status = int(ierr, c_int)
            call handle_destroy(c_handle)
            g_handle_live = .false.
            h => null()
            return
         end if
      end if

      if (parse_grid_config(h%cfg%ocean%grid%grid_config) /= GRID_CONFIG_CARTESIAN) h%has_lonlat = .true.
      call start_run_services(h)

      h%is_initialised = .true.
      h%is_pending = .false.
      status = int(OCEAN_STATUS_OK, c_int)
   end subroutine complete_ocean_create

   subroutine refuse_restart_misuse(h, ierr)
      !! Restarts the run cannot honour. A build without NetCDF writes none, so a cadence is refused
      !! as `restart_file` already is. A restart replaces `h`, `u`, `v` and the tracers, so a staged initial state would be read,
      !! accepted and lost. Staged geometry is not part of the restart and stays allowed.
      type(ocean_handle_t), pointer, intent(in) :: h
      integer, intent(out) :: ierr

      ierr = OCEAN_STATUS_OK
#ifdef RDB_NO_NETCDF
      if (h%cfg%restart_interval > 0.0_wp) then
         call fail("rdb_ocean_create: [output] restart_interval is set, but this library was built "// &
                   "without NetCDF and cannot write restarts", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
#endif
      if (len_trim(h%cfg%restart_file) == 0) return
      if (allocated(h%engine%staged_h) .or. allocated(h%engine%staged_u) .or. &
          allocated(h%engine%staged_v) .or. allocated(h%engine%staged_tracers) .or. &
          h%engine%staged_balance_mode /= 0) then
         call fail("rdb_ocean_create: an initial state (h, u, v, a tracer or a balance) was staged, but "// &
                   "[output] restart_file replaces the initial state; drop one of the two", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
      end if
   end subroutine refuse_restart_misuse

   subroutine start_run_services(h)
      !! Arm the restart cadence and the console report from the start time, as the `rdb` driver
      !! does. The console stays silent unless `[logging] status_interval` is set.
      type(ocean_handle_t), pointer, intent(in) :: h

      h%clock%dt = h%cfg%dt_fixed
      h%clock%t_end = h%cfg%t_end
#ifndef RDB_NO_NETCDF
      if (h%cfg%restart_interval > 0.0_wp) call ensure_directory_exists(trim(h%cfg%output_dir))
      call h%restarts%init(h%cfg, h%clock, 0)
#endif
      call h%console%init(h%cfg, h%engine, 0)
      if (h%cfg%status_interval > 0.0_wp) then
         ! The first report is the reference the drift is measured against.
         call h%console%report(h%engine, h%clock)
         call print_status_heading()
         call h%clock%wall%start()
      end if
   end subroutine start_run_services

   pure function is_ts_name(name) result(is_ts)
      !! `.true.` for the two tracers that set the equation-of-state density.
      character(len=*), intent(in) :: name
      logical :: is_ts
      is_ts = (trim(name) == "temperature" .or. trim(name) == "salinity")
   end function is_ts_name

   function ts_without_thermo_refused(h, where, force) result(status)
      !! Refuse a balance request whose T/S writes cannot reach `rho_layer`
      !! (thermodynamics off): the result would be an exactly-zero velocity.
      type(ocean_handle_t), intent(in) :: h
      character(len=*), intent(in) :: where
      logical, intent(in), optional :: force
         !! Treat T/S as written (the caller is about to stage one).
      integer(c_int) :: status
      integer :: ierr_local, is
      logical :: ts_written

      status = int(OCEAN_STATUS_OK, c_int)
      if (h%cfg%ocean%thermo%enable_thermodynamics) return
      ts_written = h%user_set_ts
      if (present(force)) ts_written = ts_written .or. force
      if (allocated(h%engine%staged_tracers)) then
         do is = 1, size(h%engine%staged_tracers)
            if (is_ts_name(h%engine%staged_tracers(is)%name)) ts_written = .true.
         end do
      end if
      if (.not. ts_written) return
      call fail(where//": balance with enable_thermodynamics = false uses the "// &
                "prescribed layer densities; staged/set T/S do not change rho -- "// &
                "enable thermodynamics, or set layer densities instead", &
                ierr_local, OCEAN_STATUS_ERR_IC_SEED)
      status = int(ierr_local, c_int)
   end function ts_without_thermo_refused

   function ref_level_name(code) result(name)
      !! `RDB_REF_LEVEL_*` code -> the routine's `ref_level` string ("" if bad).
      integer, intent(in) :: code
      character(len=11) :: name
      select case (code)
      case (1)
         name = "keep_h"
      case (2)
         name = "bottom_rest"
      case default
         name = ""
      end select
   end function ref_level_name

   function balance_args_ok(mode, ref_level, where) result(status)
      !! Argument validation shared by the live and staged entry points.
      integer(c_int), intent(in) :: mode, ref_level
      character(len=*), intent(in) :: where
      integer(c_int) :: status
      integer :: ierr_local

      status = int(OCEAN_STATUS_OK, c_int)
      if (mode == BALANCE_GRADIENT) then
         call fail(where//": gradient-wind balance is not implemented yet; "// &
                   "use geostrophic", ierr_local, OCEAN_STATUS_ERR_IC_SEED)
         status = int(ierr_local, c_int)
      else if (mode /= BALANCE_GEOSTROPHIC) then
         call fail(where//": unknown balance mode "//to_string(int(mode))// &
                   " (1 = geostrophic)", ierr_local, OCEAN_STATUS_ERR_IC_SEED)
         status = int(ierr_local, c_int)
      else if (len_trim(ref_level_name(int(ref_level))) == 0) then
         call fail(where//": unknown ref_level "//to_string(int(ref_level))// &
                   " (1 = keep_h, 2 = bottom_rest)", ierr_local, OCEAN_STATUS_ERR_IC_SEED)
         status = int(ierr_local, c_int)
      end if
   end function balance_args_ok

   subroutine balance_and_rebaseline(h, mode, ref_level, reseed_pseudo_salt, ierr)
      !! Thin handle adapter over `ocean_balance_apply` (kept out of this
      !! module: a procedure whose C binding label equals the balance module's
      !! name makes gfortran bind the `ocean_balance_velocity` call to the C
      !! symbol).  Host is authoritative on entry.
      type(ocean_handle_t), intent(inout) :: h
      integer, intent(in) :: mode, ref_level
      logical, intent(in) :: reseed_pseudo_salt
      integer, intent(out) :: ierr

      call ocean_balance_apply(h%state, h%grid, h%cfg, mode, trim(ref_level_name(ref_level)), &
                               h%state%dyn%enable_thermodynamics, reseed_pseudo_salt, ierr)
   end subroutine balance_and_rebaseline

   function rdb_ocean_stage_balance(c_handle, mode, ref_level) result(status) &
      bind(c, name="rdb_ocean_stage_balance")
      !! Request a balanced velocity on the PENDING handle: at finalize, after
      !! the staged `h`/tracers are applied and the state is device-mapped,
      !! `ocean_balance_velocity` runs and is followed by the rebaseline tail.
      !! It therefore overrides any staged `u`/`v`.  `mode` and `ref_level` are
      !! validated here; grid-dependent refusals (and the unimplemented
      !! gradient mode) surface at finalize.  Staging again keeps the last.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: mode, ref_level
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      status = resolve_ocean_pending(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      status = balance_args_ok(mode, ref_level, "rdb_ocean_stage_balance")
      if (status /= OCEAN_STATUS_OK) return
      status = ts_without_thermo_refused(h, "rdb_ocean_stage_balance")
      if (status /= OCEAN_STATUS_OK) return
      h%engine%staged_balance_mode = int(mode)
      h%engine%staged_balance_ref_level = int(ref_level)
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_stage_balance

   function rdb_ocean_balance_live(c_handle, mode, ref_level) result(status) &
      bind(c, name="rdb_ocean_balance")
       !! C symbol `rdb_ocean_balance`. No module may be named `rdb_ocean_balance`: a binding label
       !! must differ from every other global identifier (F2018 19.2p2), hence
       !! `rdb_ocean_balance_velocity`.
       !!
       !! Balances a live, not-yet-stepped model: sets `u`/`v` geostrophically with the model's own
       !! density field and PGF. For `ref_level = RDB_REF_LEVEL_BOTTOM_REST`, first re-levels the
       !! sea
       !! surface so the bottom pressure anomaly is zero. Includes the rebaseline tail. Refused with
       !! `OCEAN_STATUS_ERR_SETUP` once stepped. Gradient mode and unsupported grids fail with
       !! `OCEAN_STATUS_ERR_IC_SEED` and leave `u`/`v` untouched.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: mode, ref_level
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      integer :: ierr_local

      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (h%state%dyn%outer_step_count /= 0) then
         call fail("rdb_ocean_balance: the model has already stepped ("// &
                   to_string(int(h%state%dyn%outer_step_count))//" outer steps); balancing "// &
                   "a running model would silently redefine the sponge target.  "// &
                   "Call it before the first step.", ierr_local, OCEAN_STATUS_ERR_SETUP)
         status = int(ierr_local, c_int)
         return
      end if
      status = balance_args_ok(mode, ref_level, "rdb_ocean_balance")
      if (status /= OCEAN_STATUS_OK) return
      status = ts_without_thermo_refused(h, "rdb_ocean_balance")
      if (status /= OCEAN_STATUS_OK) return

      call ocean_dyn_flush_tracer_window(h%grid, h%state%metrics, h%state%dyn, &
                                         h%state%continuity, h%state%multilayer, &
                                         bc=h%state%bc)
      h%host_is_current = .false.
      call ocean_handle_refresh_host(h)

      call balance_and_rebaseline(h, int(mode), int(ref_level), &
                                  .not. h%user_set_pseudo_salt, ierr_local)
      status = int(ierr_local, c_int)
      if (ierr_local == OCEAN_STATUS_OK) h%user_set_pseudo_salt = .false.
      h%host_is_current = .true.
   end function rdb_ocean_balance_live

   function rdb_ocean_create_pending(config_text, config_len, handle_out) &
      result(status) bind(c, name="rdb_ocean_create_pending")
       !! Phase 1 of 2: build and validate like `rdb_ocean_create_from_string`, but do NOT run
       !! `engine_setup` or map the device. Claims the single-live-handle guard immediately, so a
       !! second create is refused even though no global state is touched yet.
       !!
       !! Until `rdb_ocean_create_finalize`, the `rdb_ocean_stage_*` entry points inject geometry
       !! (bathymetry, metrics, topology) that `engine_setup` consumes. Callers with no geometry to
       !! inject should use `rdb_ocean_create_from_string`.
      integer(c_int), intent(in), value :: config_len
      character(kind=c_char), intent(in) :: config_text(config_len)
      type(c_ptr), intent(out) :: handle_out
      integer(c_int) :: status

      type(c_ptr) :: c_handle
      type(ocean_handle_t), pointer :: h
      character(len=:), allocatable :: text

      handle_out = c_null_ptr
      call error_ring_clear()

      if (g_handle_live) then
         call error_ring_push("rdb_ocean_create_pending: a live ocean handle "// &
                              "already exists in this process (multi-instance is not "// &
                              "supported) — destroy it before creating another")
         status = int(OCEAN_STATUS_ERR_ALREADY_EXISTS, c_int)
         return
      end if

      call c_to_f_string(config_text, config_len, text)

      call build_pending_handle(text, c_handle, h, status)
      if (status /= int(OCEAN_STATUS_OK, c_int)) return   ! already destroyed

      h%is_pending = .true.
      g_handle_live = .true.
      handle_out = c_handle
   end function rdb_ocean_create_pending

   function rdb_ocean_create_finalize(c_handle) result(status) &
      bind(c, name="rdb_ocean_create_finalize")
       !! Phase 2 of 2: complete a handle from `rdb_ocean_create_pending` (after any
       !! `rdb_ocean_stage_*`
       !! calls). Runs `engine_setup` through device mapping, as the tail of
       !! `rdb_ocean_create_from_string`.
       !!
       !! On success `c_handle` is unchanged and fully initialised. On failure the WHOLE handle is
       !! destroyed and `c_handle` is set to `c_null_ptr`, as in `rdb_ocean_destroy`.
      type(c_ptr), intent(inout) :: c_handle
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      integer :: hstat

      call error_ring_clear()
      hstat = handle_check(c_handle, h)
      if (hstat /= HANDLE_OK) then
         status = int(OCEAN_STATUS_ERR_BAD_HANDLE, c_int)
         return
      end if
      if (.not. h%is_pending) then
         call error_ring_push("rdb_ocean_create_finalize: handle is not in the "// &
                              "pending (staging) window — call rdb_ocean_create_pending "// &
                              "first (this handle may already have been finalised)")
         status = int(OCEAN_STATUS_ERR_NOT_PENDING, c_int)
         return
      end if

      call complete_ocean_create(c_handle, h, status)
   end function rdb_ocean_create_finalize

   function rdb_ocean_stage_bathymetry(c_handle, b_data, nx_p, ny_p, convention) &
      result(status) bind(c, name="rdb_ocean_stage_bathymetry")
      !! Stage an interior-sized `(nx_p, ny_p)` bathymetry array on
      !! the PENDING handle `c_handle` (`rdb_ocean_create_pending`).
      !! Consumed by `engine_setup` inside `rdb_ocean_create_finalize` —
      !! see `rdb_ocean_bathymetry_inject` for the sign-normalisation +
      !! wet-fraction validation the array goes through THERE (not here:
      !! shape can't be checked against `nx_phys`/`ny_phys` until the grid
      !! exists, which `engine_setup` builds).
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: nx_p, ny_p
      real(c_double), intent(in) :: b_data(nx_p, ny_p)
      integer(c_int), intent(in), value :: convention
         !! `BATHY_CONVENTION_DEPTH_POSITIVE_DOWN` (1) or
         !! `_HEIGHT_POSITIVE_UP` (2) — REQUIRED, no default (D6.2: sign is
         !! the single most dangerous argument in this API). Any other
         !! value is rejected at `create_finalize` time (not here).
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      status = resolve_ocean_pending(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return

      if (allocated(h%engine%staged_bathymetry)) deallocate (h%engine%staged_bathymetry)
      allocate (h%engine%staged_bathymetry(nx_p, ny_p), source=real(b_data, wp))
      h%engine%staged_bathymetry_convention = int(convention)
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_stage_bathymetry

   function rdb_ocean_stage_metrics(c_handle, x, y, dx, dy, area, nxp, nyp, nx, ny) &
      result(status) bind(c, name="rdb_ocean_stage_metrics")
       !! Stage MOM6-style supergrid arrays on the PENDING handle, in the
       !! `metrics_assemble_from_supergrid_arrays` layout: `x`/`y` `(nxp,nyp)` degrees; `dx`
       !! `(nx,nyp)`
       !! m; `dy` `(nxp,ny)` m; `area` `(nx,ny)` m^2, with `nxp = 2*nx_phys+1`, `nyp = 2*ny_phys+1`,
       !! `nx = 2*nx_phys`, `ny = 2*ny_phys`. Consumed by `rdb_ocean_create_finalize`, bypassing
       !! `cfg%ocean%grid%grid_config`. Shape is validated at finalize.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: nxp, nyp, nx, ny
      real(c_double), intent(in) :: x(nxp, nyp), y(nxp, nyp)
      real(c_double), intent(in) :: dx(nx, nyp), dy(nxp, ny)
      real(c_double), intent(in) :: area(nx, ny)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      status = resolve_ocean_pending(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return

      if (allocated(h%engine%staged_metrics_x)) then
         deallocate (h%engine%staged_metrics_x, h%engine%staged_metrics_y, &
                     h%engine%staged_metrics_dx, h%engine%staged_metrics_dy, &
                     h%engine%staged_metrics_area)
      end if
      allocate (h%engine%staged_metrics_x(nxp, nyp), source=real(x, wp))
      allocate (h%engine%staged_metrics_y(nxp, nyp), source=real(y, wp))
      allocate (h%engine%staged_metrics_dx(nx, nyp), source=real(dx, wp))
      allocate (h%engine%staged_metrics_dy(nxp, ny), source=real(dy, wp))
      allocate (h%engine%staged_metrics_area(nx, ny), source=real(area, wp))
      h%has_lonlat = .true.
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_stage_metrics

   function rdb_ocean_stage_topology(c_handle, periodic_x, periodic_y) &
      result(status) bind(c, name="rdb_ocean_stage_topology")
      !! Stage Oceananigans-style grid topology (per-dimension
      !! periodicity — "the grid owns periodicity", not the per-edge
      !! `[ocean.bc]` tags) on the PENDING handle `c_handle`. Consumed
      !! inside `rdb_ocean_create_finalize` via
      !! `ocean_bc_state_set_topology`, run AFTER the config edge tags
      !! are parsed and OVERRIDING whatever they derived for
      !! `periodic_x`/`periodic_y` (an axis NOT marked periodic here keeps
      !! whatever physical BC the config gave it).
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: periodic_x, periodic_y
         !! Nonzero = periodic on that axis.
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      status = resolve_ocean_pending(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return

      h%engine%staged_periodic_x = (periodic_x /= 0_c_int)
      h%engine%staged_periodic_y = (periodic_y /= 0_c_int)
      h%engine%has_staged_topology = .true.
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_stage_topology

   function rdb_ocean_stage_h(c_handle, data, nx_p, ny_p, nz_p) &
      result(status) bind(c, name="rdb_ocean_stage_h")
      !! Stage a layer-thickness field `(nx_p, ny_p, nz_p)` [m], k = 1 the
      !! bed, on the PENDING handle. Applied inside `rdb_ocean_create_finalize`
      !! by `ocean_ic_apply_staged` (see `rdb_ocean_ic_inject` for the order,
      !! the `h > 0` / column-sum checks and the ghost rule). Shape is
      !! validated at finalize, against the grid that does not exist yet.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: nx_p, ny_p, nz_p
      real(c_double), intent(in) :: data(nx_p, ny_p, nz_p)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      status = resolve_ocean_pending(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (allocated(h%engine%staged_h)) deallocate (h%engine%staged_h)
      allocate (h%engine%staged_h(nx_p, ny_p, nz_p), source=real(data, wp))
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_stage_h

   function rdb_ocean_stage_u(c_handle, data, nx_p, ny_p, nz_p) &
      result(status) bind(c, name="rdb_ocean_stage_u")
      !! Stage the x-face velocity `(nx_p, ny_p, nz_p)` [m/s] with
      !! `nx_p = nx_phys + 1` (west face of cell i is face i), k = 1 the bed,
      !! on the PENDING handle. Closed/land faces are zeroed by the ordinary
      !! land mask after the apply.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: nx_p, ny_p, nz_p
      real(c_double), intent(in) :: data(nx_p, ny_p, nz_p)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      status = resolve_ocean_pending(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (allocated(h%engine%staged_u)) deallocate (h%engine%staged_u)
      allocate (h%engine%staged_u(nx_p, ny_p, nz_p), source=real(data, wp))
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_stage_u

   function rdb_ocean_stage_v(c_handle, data, nx_p, ny_p, nz_p) &
      result(status) bind(c, name="rdb_ocean_stage_v")
      !! Stage the y-face velocity `(nx_p, ny_p, nz_p)` [m/s] with
      !! `ny_p = ny_phys + 1`, k = 1 the bed, on the PENDING handle.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: nx_p, ny_p, nz_p
      real(c_double), intent(in) :: data(nx_p, ny_p, nz_p)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      status = resolve_ocean_pending(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (allocated(h%engine%staged_v)) deallocate (h%engine%staged_v)
      allocate (h%engine%staged_v(nx_p, ny_p, nz_p), source=real(data, wp))
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_stage_v

   function rdb_ocean_stage_tracer(c_handle, name, name_len, data, nx_p, ny_p, nz_p) &
      result(status) bind(c, name="rdb_ocean_stage_tracer")
      !! Stage the CONCENTRATION field `(nx_p, ny_p, nz_p)` (the tracer's own
      !! units) of the tracer named `name` on the PENDING handle. The name is
      !! resolved against the registry at finalize
      !! (`OCEAN_STATUS_ERR_NOT_FOUND` if unknown); the concentration `c = conc`
      !! is formed against the final (possibly staged) `h`. Staging the same
      !! name twice keeps the last.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: name_len
      character(kind=c_char), intent(in) :: name(name_len)
      integer(c_int), intent(in), value :: nx_p, ny_p, nz_p
      real(c_double), intent(in) :: data(nx_p, ny_p, nz_p)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      character(len=:), allocatable :: fname
      type(staged_tracer_t), allocatable :: grown(:)
      integer :: n, is, slot

      status = resolve_ocean_pending(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return

      call c_to_f_string(name, name_len, fname)
      if (h%engine%staged_balance_mode /= 0 .and. is_ts_name(fname)) then
         status = ts_without_thermo_refused(h, "rdb_ocean_stage_tracer(after stage_balance)", &
                                            force=.true.)
         if (status /= OCEAN_STATUS_OK) return
      end if
      n = 0
      if (allocated(h%engine%staged_tracers)) n = size(h%engine%staged_tracers)
      slot = n + 1
      do is = 1, n
         if (trim(h%engine%staged_tracers(is)%name) == trim(fname)) slot = is
      end do
      if (slot == n + 1) then
         allocate (grown(n + 1))
         do is = 1, n
            grown(is)%name = h%engine%staged_tracers(is)%name
            call move_alloc(h%engine%staged_tracers(is)%conc, grown(is)%conc)
         end do
         call move_alloc(grown, h%engine%staged_tracers)
      end if
      h%engine%staged_tracers(slot)%name = fname
      if (allocated(h%engine%staged_tracers(slot)%conc)) deallocate (h%engine%staged_tracers(slot)%conc)
      allocate (h%engine%staged_tracers(slot)%conc(nx_p, ny_p, nz_p), source=real(data, wp))
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_stage_tracer

   function rdb_ocean_required_halo(pv_adv_scheme, pv_adv_scheme_len, &
                                    tracer_recon, tracer_recon_len, &
                                    periodic, tripolar_fold, decomposed, &
                                    kappa_shear_at_vertex, ice_cice) result(ng) &
      bind(c, name="rdb_ocean_required_halo")
      !! Stateless (no handle required — like `rdb_working_precision`):
      !! the minimum `nghost` for a given scheme/topology selection,
      !! folding the scattered per-scheme/per-topology minimums behind
      !! `rdb_ocean_halo_width::required_halo` so a Python caller sizing
      !! a grid's halo before `create()` agrees with what `engine_setup`
      !! will itself enforce. A zero-length scheme string means "unset"
      !! (baseline 2), matching the Fortran function's
      !! absent-optional-argument behaviour.
      integer(c_int), intent(in), value :: pv_adv_scheme_len
      character(kind=c_char), intent(in) :: pv_adv_scheme(pv_adv_scheme_len)
      integer(c_int), intent(in), value :: tracer_recon_len
      character(kind=c_char), intent(in) :: tracer_recon(tracer_recon_len)
      integer(c_int), intent(in), value :: periodic, tripolar_fold, decomposed
      integer(c_int), intent(in), value :: kappa_shear_at_vertex, ice_cice
      integer(c_int) :: ng

      character(len=:), allocatable :: pv_s, tr_s

      call c_to_f_string(pv_adv_scheme, pv_adv_scheme_len, pv_s)
      call c_to_f_string(tracer_recon, tracer_recon_len, tr_s)
      ng = int(required_halo(pv_adv_scheme=pv_s, tracer_recon=tr_s, &
                             periodic=(periodic /= 0_c_int), &
                             tripolar_fold=(tripolar_fold /= 0_c_int), &
                             decomposed=(decomposed /= 0_c_int), &
                             kappa_shear_at_vertex=(kappa_shear_at_vertex /= 0_c_int), &
                             ice_cice=(ice_cice /= 0_c_int)), c_int)
   end function rdb_ocean_required_halo

   function rdb_ocean_step(c_handle, n_steps) result(status) &
      bind(c, name="rdb_ocean_step")
      !! Advance `n_steps` fixed-`dt` outer steps. Each step advances the
      !! dyn-core, runs sea-ice physics, then assembles surface fluxes and
      !! diagnostics. Sea-ice physics is a no-op when disabled. A restart is written and the
      !! console reports at the cadences `[output] restart_interval` and `[logging]
      !! status_interval` give.
      !! `n_steps <= 0` is a successful no-op.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: n_steps
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      integer :: i
      real(wp) :: dt
      integer :: step_ierr

      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (n_steps <= 0_c_int) return

      ! D<->H contract: a step only
      ! CLEARS the lazy-sync flag, never syncs — the next accessor that
      ! needs a live host view calls rdb_ocean_refresh_host itself.
      ! Before the loop: a failed step returns with the device state changed.
      h%host_is_current = .false.
      dt = h%cfg%dt_fixed
      do i = 1, int(n_steps)
         call engine_step(h%engine, dt, h%clock%t, ierr=step_ierr)
         if (step_ierr /= OCEAN_STATUS_OK) then
            status = int(step_ierr, c_int)
            return
         end if
         call engine_step_ice(h%engine, h%cfg, dt, h%clock%t, ierr=step_ierr)
         if (step_ierr /= OCEAN_STATUS_OK) then
            status = int(step_ierr, c_int)
            return
         end if
         call complete_short_interval(h)
         call engine_step_finalize(h%engine, dt, h%clock%t, ierr=step_ierr)
         if (step_ierr /= OCEAN_STATUS_OK) then
            status = int(step_ierr, c_int)
            return
         end if
         call restore_held_fluxes(h)
         h%clock%t = h%clock%t + dt
         h%clock%step = h%clock%step + 1
#ifndef RDB_NO_NETCDF
         if (h%restarts%due(h%clock, h%engine)) then
            call h%restarts%checkpoint(h%engine, h%clock, ierr=step_ierr)
            if (step_ierr /= OCEAN_STATUS_OK) then
               status = int(step_ierr, c_int)
               return
            end if
         end if
#endif
         if (h%cfg%status_interval > 0.0_wp) then
            if (h%console%due(h%clock)) call h%console%report(h%engine, h%clock)
         end if
      end do
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_step

   function rdb_ocean_write_restart(c_handle, path, path_len) result(status) &
      bind(c, name="rdb_ocean_write_restart")
      !! Write a restart of the current state to `path` (`path_len = 0`: the file the cadence
      !! writes, `<output_dir>/restart_rank_000000.nc`). The device copy stays authoritative.
      !!
      !! Refused inside an open tracer-advection window (`dt_tracer_advect_ratio > 1`), which the
      !! file does not carry: draining it early would change the trajectory (`rdb_restart_schedule`).
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: path_len
      character(kind=c_char), intent(in) :: path(path_len)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      character(len=:), allocatable :: fname
      integer :: ierr_local

      call error_ring_clear()
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (h%state%continuity%t_dyn_rel_adv > 0.0_wp) then
         call fail("rdb_ocean_write_restart: a tracer advection interval is open; write after a "// &
                   "whole number of dt_tracer_advect_ratio steps", ierr_local, OCEAN_STATUS_ERR_SETUP)
         status = int(ierr_local, c_int)
         return
      end if
      call c_to_f_string(path, path_len, fname)
#ifndef RDB_NO_NETCDF
      if (len_trim(fname) == 0) then
         call ensure_directory_exists(trim(h%cfg%output_dir))
         fname = h%restarts%filename
      end if
#endif
      call ocean_state_restart_write(h%engine%state, h%engine%grid, h%engine%decomp, trim(fname), &
                                     h%clock%t, h%clock%step, ierr=ierr_local)
      status = int(ierr_local, c_int)
   end function rdb_ocean_write_restart

   function rdb_ocean_destroy(c_handle) result(status) &
      bind(c, name="rdb_ocean_destroy")
      !! Idempotent: a null/already-destroyed/garbage handle is a no-op
      !! success (so a Python `__del__` can call this blind). On a live
      !! handle: unwind device residency (`engine_exit_data`) then release
      !! the god-state's host-side allocations + the process-global ocean-
      !! halo module state (`engine_teardown`), then free the handle itself
      !! and clear the single-live-handle guard.
      type(c_ptr), intent(inout) :: c_handle
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      integer :: hstat

      hstat = handle_check(c_handle, h)
      if (hstat /= HANDLE_OK) then
         ! Already destroyed, never created, or garbage: idempotent no-op.
         c_handle = c_null_ptr
         status = int(OCEAN_STATUS_OK, c_int)
         return
      end if

      if (h%device_mapped) then
         call engine_exit_data(h%engine)
         h%device_mapped = .false.
      end if
      ! A handle that never got past rdb_ocean_create_pending (no
      ! finalize call, abandoned mid-staging) never ran engine_setup —
      ! engine%state was never init_from_config'd, ocean_halo_init/
      ! engine%geo%init never ran, so there is nothing for engine_teardown
      ! to tear down. Guard on engine%is_setup (set only at the tail of
      ! engine_setup) rather than calling it unconditionally.
      if (h%engine%is_setup) call engine_teardown(h%engine)
      h%state => null()

      call handle_destroy(c_handle)
      g_handle_live = .false.
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_destroy

   ! ================================================================
   ! Queries
   ! ================================================================

   function rdb_ocean_get_time(c_handle, t_out) result(status) &
      bind(c, name="rdb_ocean_get_time")
      !! Current simulation time (seconds).
      type(c_ptr), intent(in), value :: c_handle
      real(c_double), intent(out) :: t_out
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      t_out = 0.0_c_double
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      t_out = real(h%clock%t, c_double)
   end function rdb_ocean_get_time

   function rdb_ocean_get_step_count(c_handle, step_out) result(status) &
      bind(c, name="rdb_ocean_get_step_count")
      !! Outer-step counter. Reads `dyn%outer_step_count` directly (the
      !! kernel's own bookkeeping) rather than keeping a second counter on
      !! the handle, so there is exactly one source of truth.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(out) :: step_out
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      step_out = 0_c_int
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      step_out = int(h%state%dyn%outer_step_count, c_int)
   end function rdb_ocean_get_step_count

   function rdb_ocean_get_flux_components(c_handle, on_out) result(status) &
      bind(c, name="rdb_ocean_get_flux_components")
      !! 1 when `[ocean.forcing] enable_components` is on, else 0.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(out) :: on_out
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      on_out = 0_c_int
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (h%state%surface_flux%use_components) on_out = 1_c_int
   end function rdb_ocean_get_flux_components

   function rdb_ocean_get_grid_info(c_handle, nx, ny, nz, nghost) result(status) &
      bind(c, name="rdb_ocean_get_grid_info")
      !! Physical (interior, ghost-excluded) grid shape + ghost width.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(out) :: nx, ny, nz, nghost
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      nx = 0
      ny = 0
      nz = 0
      nghost = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      nx = int(h%grid%nx_phys, c_int)
      ny = int(h%grid%ny_phys, c_int)
      nz = int(h%state%multilayer%nz_ml, c_int)
      nghost = int(h%grid%nghost, c_int)
   end function rdb_ocean_get_grid_info

   function rdb_ocean_get_total_mass(c_handle, m_out) result(status) &
      bind(c, name="rdb_ocean_get_total_mass")
      !! One scalar diagnostic — total water mass over the physical domain
      !! (`sum(h_layer * areaT) * RHO0_DIAG`) — so a caller can prove the
      !! solver actually advanced (and, in a closed quiescent/wall basin,
      !! that it is conserving mass) without any state-array accessor.
      !! `!$acc update self` on the leaf array via `associate` (never the
      !! aggregate `ocean_state_t`/`multilayer_state_t`) before summing, per
      !! the D<->H contract — inert on a host build, load-bearing on GPU.
      type(c_ptr), intent(in), value :: c_handle
      real(c_double), intent(out) :: m_out
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp) :: total

      m_out = 0.0_c_double
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return

      associate (hlayer => h%state%multilayer%h_layer, ng => h%grid%nghost, &
                 nxp => h%grid%nx_phys, nyp => h%grid%ny_phys)
         !$acc update self(hlayer)
         if (handle_has_area(h)) then
            ! Curvilinear (spherical / supergrid / tripolar) cells differ
            ! in area, and `grid%dx*grid%dy` is a placeholder there (1 m^2
            ! on a supergrid), so weight each column by its own `areaT`.
            total = cell_area_weighted_sum(hlayer, h%state%metrics%areaT, ng, nxp, nyp)
         else
            total = sum(hlayer(ng + 1:ng + nxp, ng + 1:ng + nyp, :))*h%grid%dx*h%grid%dy
         end if
      end associate

      m_out = real(total*RHO0_DIAG, c_double)
   end function rdb_ocean_get_total_mass

   function handle_has_area(h) result(has_area)
      !! True when the handle's metrics carry a full ghosted `areaT` (every
      !! grid the engine builds does); anything else falls back to
      !! `grid%dx*grid%dy`.
      type(ocean_handle_t), pointer, intent(in) :: h
      logical :: has_area
      has_area = .false.
      if (.not. allocated(h%state%metrics%areaT)) return
      has_area = size(h%state%metrics%areaT, 1) == size(h%state%multilayer%h_layer, 1) &
                 .and. size(h%state%metrics%areaT, 2) == size(h%state%multilayer%h_layer, 2)
   end function handle_has_area

   pure function cell_area_weighted_sum(f, area, ng, nxp, nyp) result(total)
      !! `sum_k sum_ij f(i,j,k)*area(i,j)` over the physical interior.
      ! assumed-shape-ok: host-side scalar diagnostic, not a device kernel.
      real(wp), intent(in) :: f(:, :, :), area(:, :)
      integer, intent(in) :: ng, nxp, nyp
      real(wp) :: total
      integer :: i, j, k
      total = 0.0_wp
      do k = 1, size(f, 3)
         do j = ng + 1, ng + nyp
            do i = ng + 1, ng + nxp
               total = total + f(i, j, k)*area(i, j)
            end do
         end do
      end do
   end function cell_area_weighted_sum

   function rdb_working_precision() result(bytes) &
      bind(c, name="rdb_working_precision")
      !! Bytes per `wp` (4 or 8) — so a Python caller resolves float32 vs
      !! float64 at load time instead of guessing. No handle needed: this
      !! is a build-time constant.
      integer(c_int) :: bytes

      bytes = int(storage_size(1.0_wp)/8, c_int)
   end function rdb_working_precision

   pure function rdb_ocean_abi_version() result(version) &
      bind(c, name="rdb_ocean_abi_version")
      !! Version of the C interface this library was built with.
      integer(c_int) :: version

      version = ABI_VERSION
   end function rdb_ocean_abi_version

   ! ================================================================
   ! The error ring
   ! ================================================================

   function rdb_ocean_last_error(idx, buf, cap) result(len_out) &
      bind(c, name="rdb_ocean_last_error")
      !! Read the error ring at ring-relative index `idx` (0 = most
      !! recent push). Copies up to `cap` bytes of the trimmed message into
      !! `buf`, NUL-terminating if room remains, and returns the FULL
      !! trimmed message length — a `snprintf`-style contract: a returned
      !! length >= `cap` means the copy was truncated. Returns 0 (buf
      !! untouched) if `idx` is out of `[0, count)` or `cap <= 0`.
      !!
      !! The ring is the ONLY channel a caller should trust for the
      !! SPECIFIC reason behind a coarse status code (D4.3,
      !! `06_python_surface_design.md`) — never scrape stdout.
      integer(c_int), intent(in), value :: idx
      integer(c_int), intent(in), value :: cap
      character(kind=c_char), intent(out) :: buf(cap)
      integer(c_int) :: len_out

      character(len=ERROR_RING_MSG_LEN) :: msg
      integer :: n, ncopy, i

      len_out = 0_c_int
      if (idx < 0_c_int .or. idx >= int(error_ring_count(), c_int) .or. cap <= 0_c_int) return

      msg = error_ring_get(int(idx))
      n = len_trim(msg)
      len_out = int(n, c_int)
      ncopy = min(n, int(cap))
      do i = 1, ncopy
         buf(i) = msg(i:i)
      end do
      if (ncopy < cap) buf(ncopy + 1) = achar(0)
   end function rdb_ocean_last_error

   subroutine rdb_flush_logs() bind(c, name="rdb_flush_logs")
      !! Flush the buffered log stream (unit 6 / stdout — what
      !! `pic_logger`'s `global_logger` writes to; it exposes no flush of
      !! its own). Call this in a `finally` around a C entry point if the
      !! human-readable log needs to be ordered relative to Python's own
      !! stdout (D4.4) — the ring (above) is still the only channel to
      !! trust for the SPECIFIC failure reason.
      flush (output_unit)
   end subroutine rdb_flush_logs

   ! ================================================================
   ! D<->H refresh
   ! ================================================================

   function rdb_ocean_refresh_host(c_handle) result(status) &
      bind(c, name="rdb_ocean_refresh_host")
      !! Lazy device->host refresh of every exposed leaf array, gated on
      !! `host_is_current` (a second call with nothing new on device is a
      !! cheap flag check, not a re-copy). `!$acc update self` runs on
      !! LEAF component names only, via `associate` — never the aggregate
      !! `ocean_state_t`/sub-state derived type (the documented
      !! `rdb_ocean_dyn.F90:2949` segfault: an aggregate D->H copy
      !! overwrites the host allocatable descriptors with DEVICE
      !! addresses). Inert on a host-only build (no `!$acc` support) —
      !! see CLAUDE.md's GPU-verification caveat.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      call ocean_handle_refresh_host(h)
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_refresh_host

   ! ================================================================
   ! Getters: (ptr, extents..., generation)
   !
   ! Getters do not refresh the host copy. The pointer and `generation` (`dyn%outer_step_count`
   ! at issue) are cheap to return, so the caller compares `generation` with its last value and
   ! calls `rdb_ocean_refresh_host` on a mismatch. `mass_flux_*_layer` and `flux_h_layer` are not
   ! exposed: they are device-only.
   ! ================================================================

   function rdb_ocean_get_h_layer_ptr(c_handle, ptr, nx, ny, nz, gen) result(status) &
      bind(c, name="rdb_ocean_get_h_layer_ptr")
      !! Layer thickness (m), cell-centred, FULL extent (ghosts included):
      !! `multilayer%h_layer`, shape `(nx_total, ny_total, nz_ml)`.
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, nz, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      nz = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%multilayer%h_layer
      call fill_getter_3d(ptr, nx, ny, nz, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_h_layer_ptr

   function rdb_ocean_get_u_face_x_layer_ptr(c_handle, ptr, nx, ny, nz, gen) result(status) &
      bind(c, name="rdb_ocean_get_u_face_x_layer_ptr")
      !! West-face x-velocity (m/s): `multilayer%u_face_x_layer`, shape
      !! `(nx_total+1, ny_total, nz_ml)`.
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, nz, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      nz = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%multilayer%u_face_x_layer
      call fill_getter_3d(ptr, nx, ny, nz, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_u_face_x_layer_ptr

   function rdb_ocean_get_v_face_y_layer_ptr(c_handle, ptr, nx, ny, nz, gen) result(status) &
      bind(c, name="rdb_ocean_get_v_face_y_layer_ptr")
      !! South-face y-velocity (m/s): `multilayer%v_face_y_layer`, shape
      !! `(nx_total, ny_total+1, nz_ml)`.
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, nz, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      nz = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%multilayer%v_face_y_layer
      call fill_getter_3d(ptr, nx, ny, nz, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_v_face_y_layer_ptr

   function rdb_ocean_get_hu_ptr(c_handle, ptr, nx, ny, nz, gen) result(status) &
      bind(c, name="rdb_ocean_get_hu_ptr")
      !! West-face x transport (h*u, m^2/s): `multilayer%hu_face_x_layer`,
      !! same shape/stagger as `u_face_x_layer`.
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, nz, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      nz = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%multilayer%hu_face_x_layer
      call fill_getter_3d(ptr, nx, ny, nz, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_hu_ptr

   function rdb_ocean_get_hv_ptr(c_handle, ptr, nx, ny, nz, gen) result(status) &
      bind(c, name="rdb_ocean_get_hv_ptr")
      !! South-face y transport (h*v, m^2/s): `multilayer%hv_face_y_layer`,
      !! same shape/stagger as `v_face_y_layer`.
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, nz, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      nz = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%multilayer%hv_face_y_layer
      call fill_getter_3d(ptr, nx, ny, nz, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_hv_ptr

   function rdb_ocean_get_w_interface_ptr(c_handle, ptr, nx, ny, nz, gen) result(status) &
      bind(c, name="rdb_ocean_get_w_interface_ptr")
      !! Vertical velocity at layer interfaces (m/s):
      !! `multilayer%w_interface`, shape `(nx_total, ny_total, nz_ml+1)`,
      !! k=1 bed .. k=nz_ml+1 surface.
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, nz, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      nz = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%multilayer%w_interface
      call fill_getter_3d(ptr, nx, ny, nz, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_w_interface_ptr

   function rdb_ocean_get_rho_layer_ptr(c_handle, ptr, nx, ny, nz, gen) result(status) &
      bind(c, name="rdb_ocean_get_rho_layer_ptr")
      !! In-situ density (kg/m^3): `multilayer%rho_layer`, same shape as
      !! `h_layer`. Filled by the EOS each thermo step (and by every
      !! setter that touches T/S/h).
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, nz, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      nz = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%multilayer%rho_layer
      call fill_getter_3d(ptr, nx, ny, nz, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_rho_layer_ptr

   function rdb_ocean_get_b_ptr(c_handle, ptr, nx, ny, gen) result(status) &
      bind(c, name="rdb_ocean_get_b_ptr")
      !! Bathymetry (m, POSITIVE DOWN — `eta = sum(h) - b`):
      !! `barotropic%b`, shape `(nx_total, ny_total)`.
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%barotropic%b
      call fill_getter_2d(ptr, nx, ny, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_b_ptr

   function rdb_ocean_get_bt_eta_ptr(c_handle, ptr, nx, ny, gen) result(status) &
      bind(c, name="rdb_ocean_get_bt_eta_ptr")
      !! Sea-surface height (m): `dyn%bt_work%bt_eta`, shape
      !! `(nx_total, ny_total)`. Diagnostic (`sum_k(h_layer) - bt_H_ref`),
      !! not independently settable — write `h` or `b` instead.
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%dyn%bt_work%bt_eta
      call fill_getter_2d(ptr, nx, ny, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_bt_eta_ptr

   function rdb_ocean_get_tau_x_ptr(c_handle, ptr, nx, ny, gen) result(status) &
      bind(c, name="rdb_ocean_get_tau_x_ptr")
      !! East-face surface stress the ocean consumes (N/m^2): `surface_stress%tau_x`, shape
      !! `(nx_total+1, ny_total)`. The wind stress, except under moving sea ice: there the
      !! ice-ocean blend, not the wind given to `rdb_ocean_set_wind`.
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%surface_stress%tau_x
      call fill_getter_2d(ptr, nx, ny, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_tau_x_ptr

   function rdb_ocean_get_tau_y_ptr(c_handle, ptr, nx, ny, gen) result(status) &
      bind(c, name="rdb_ocean_get_tau_y_ptr")
      !! North-face surface stress the ocean consumes (N/m^2): `surface_stress%tau_y`, shape
      !! `(nx_total, ny_total+1)`. See `rdb_ocean_get_tau_x_ptr` for moving sea ice.
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%surface_stress%tau_y
      call fill_getter_2d(ptr, nx, ny, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_tau_y_ptr

   function rdb_ocean_get_q_heat_ptr(c_handle, ptr, nx, ny, gen) result(status) &
      bind(c, name="rdb_ocean_get_q_heat_ptr")
      !! Net surface heat flux (W/m^2): `h%state%surface_flux%Q_heat`, the TOTAL the ocean takes, sea
      !! ice's and every other share included, not just what `rdb_ocean_set_heat_flux` was given.
      !! Shape `(nx_total, ny_total)`.
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%surface_flux%Q_heat
      call fill_getter_2d(ptr, nx, ny, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_q_heat_ptr

   function rdb_ocean_get_q_salt_ptr(c_handle, ptr, nx, ny, gen) result(status) &
      bind(c, name="rdb_ocean_get_q_salt_ptr")
      !! Net surface salt flux: `h%state%surface_flux%Q_salt`, the TOTAL (see
      !! `rdb_ocean_get_q_heat_ptr`).
      !! Shape `(nx_total, ny_total)`.
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%surface_flux%Q_salt
      call fill_getter_2d(ptr, nx, ny, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_q_salt_ptr

   function rdb_ocean_get_kv_ptr(c_handle, ptr, nx, ny, nz, gen) result(status) &
      bind(c, name="rdb_ocean_get_kv_ptr")
      !! Vertical viscosity (m^2/s): `vmix%kv`, shape
      !! `(nx_total, ny_total, nz_ml+1)` (layer INTERFACES).
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, nz, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      nz = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%vmix%kv
      call fill_getter_3d(ptr, nx, ny, nz, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_kv_ptr

   function rdb_ocean_get_kt_ptr(c_handle, ptr, nx, ny, nz, gen) result(status) &
      bind(c, name="rdb_ocean_get_kt_ptr")
      !! Vertical heat diffusivity (m^2/s): `vmix%kt`, shape
      !! `(nx_total, ny_total, nz_ml+1)` (layer INTERFACES).
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, nz, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      nz = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%vmix%kt
      call fill_getter_3d(ptr, nx, ny, nz, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_kt_ptr

   function rdb_ocean_get_ks_ptr(c_handle, ptr, nx, ny, nz, gen) result(status) &
      bind(c, name="rdb_ocean_get_ks_ptr")
      !! Vertical salt (+ every passive tracer) diffusivity (m^2/s):
      !! `vmix%ks`, shape `(nx_total, ny_total, nz_ml+1)` (layer
      !! INTERFACES). `ks ≡ kt` unless `[ocean.ddiff]` double diffusion
      !! is enabled.
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, nz, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      nz = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%vmix%ks
      call fill_getter_3d(ptr, nx, ny, nz, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_ks_ptr

   function rdb_ocean_get_wet_t_ptr(c_handle, ptr, nx, ny, gen) result(status) &
      bind(c, name="rdb_ocean_get_wet_t_ptr")
      !! Wet mask at T points (1 = wet, 0 = land): `metrics%wet_T`, shape
      !! `(nx_total, ny_total)`. Read-only (no setter — land masking is a
      !! configure-time / bathymetry concern).
      type(c_ptr), intent(in), value :: c_handle
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :)

      ptr = c_null_ptr
      nx = 0
      ny = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      tmp => h%state%metrics%wet_T
      call fill_getter_2d(ptr, nx, ny, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_wet_t_ptr

   function rdb_ocean_get_has_lonlat(c_handle, on_out) result(status) &
      bind(c, name="rdb_ocean_get_has_lonlat")
      !! 1 when the grid has longitudes and latitudes, 0 on a Cartesian grid.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(out) :: on_out
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      on_out = 0_c_int
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (h%has_lonlat) on_out = 1_c_int
   end function rdb_ocean_get_has_lonlat

   function rdb_ocean_get_field2d_ptr(c_handle, name, name_len, ptr, nx, ny, gen) &
      result(status) bind(c, name="rdb_ocean_get_field2d_ptr")
      !! A 2D array by name (list in `include/rdb_ocean.h`). The extents give the stagger: one
      !! more than `nx_total` / `ny_total` on an axis means faces or corners. Read-only by contract.
      !! `OCEAN_STATUS_ERR_NOT_FOUND` for a name that does not exist or that this run does not have.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: name_len
      character(kind=c_char), intent(in) :: name(name_len)
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :)
      character(len=:), allocatable :: fname
      integer :: ierr_local

      ptr = c_null_ptr
      nx = 0
      ny = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return

      call c_to_f_string(name, name_len, fname)
      call find_field2d(h, fname, tmp)
      if (.not. associated(tmp)) then
         call fail("rdb_ocean_get_field2d_ptr: this run has no field '"//fname//"'", &
                   ierr_local, OCEAN_STATUS_ERR_NOT_FOUND)
         status = int(ierr_local, c_int)
         return
      end if
      call fill_getter_2d(ptr, nx, ny, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_field2d_ptr

   subroutine find_field2d(h, name, arr)
      !! The array behind a `rdb_ocean_get_field2d_ptr` name; null when there is none. An array that
      !! changes while the model steps must also be in `ocean_handle_refresh_host`; the grid metrics
      !! are fixed after setup and valid on the host.
      type(ocean_handle_t), pointer, intent(in) :: h
      character(len=*), intent(in) :: name
      real(wp), pointer, intent(out) :: arr(:, :)

      nullify (arr)
      select case (name)
      case ("geolon")
         arr => h%state%metrics%geolonT
      case ("geolat")
         arr => h%state%metrics%geolatT
      case ("geolon_corner")
         arr => h%state%metrics%geolonBu
      case ("geolat_corner")
         arr => h%state%metrics%geolatBu
      case ("dx")
         arr => h%state%metrics%dxT
      case ("dy")
         arr => h%state%metrics%dyT
      case ("area")
         arr => h%state%metrics%areaT
      case ("dy_u")
         arr => h%state%metrics%dy_cu
      case ("dx_v")
         arr => h%state%metrics%dx_cv
      case ("ice_shelf_draft")
         if (h%state%metrics%use_cavity) arr => h%state%metrics%z_draft
      case default
         ! Not one of these: `arr` stays null, which is the "not found" answer.
      end select

      if (.not. h%state%ice%is_init) return
      select case (name)
      case ("ice_concentration")
         arr => h%state%ice%aice
      case ("ice_volume")
         arr => h%state%ice%vice
      case ("snow_volume")
         arr => h%state%ice%vsno
      case ("ice_u")
         arr => h%state%ice%u_ice
      case ("ice_v")
         arr => h%state%ice%v_ice
      case default
         ! Keep what the first list found, or null.
      end select
   end subroutine find_field2d

   ! ================================================================
   ! Tracers by name (not index; budget attribution is
   ! `tracer_t%budget_id`, not an index comparison, and the recovered
   ! code had none)
   ! ================================================================

   function rdb_ocean_get_tracer_count(c_handle, count_out) result(status) &
      bind(c, name="rdb_ocean_get_tracer_count")
      !! Number of registered tracers (S, T, + any passive tracers) —
      !! bounds for `rdb_ocean_list_tracers`'s index argument.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(out) :: count_out
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      count_out = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (allocated(h%state%multilayer%tracers)) then
         count_out = int(size(h%state%multilayer%tracers), c_int)
      end if
   end function rdb_ocean_get_tracer_count

   function rdb_ocean_list_tracers(c_handle, idx, buf, cap) result(len_out) &
      bind(c, name="rdb_ocean_list_tracers")
      !! Name of the tracer at registry index `idx` (0-based). Same
      !! `snprintf`-style contract as `rdb_ocean_last_error`: copies up
      !! to `cap` bytes, NUL-terminates if room remains, returns the FULL
      !! trimmed name length. Returns 0 (buf untouched) on a bad handle,
      !! an out-of-range `idx`, or `cap <= 0`.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: idx
      integer(c_int), intent(in), value :: cap
      character(kind=c_char), intent(out) :: buf(cap)
      integer(c_int) :: len_out

      type(ocean_handle_t), pointer :: h
      integer :: hstat, n, ncopy, i
      character(len=32) :: name

      len_out = 0_c_int
      hstat = resolve_ocean(c_handle, h)
      if (hstat /= OCEAN_STATUS_OK) return
      if (.not. allocated(h%state%multilayer%tracers)) return
      if (idx < 0_c_int .or. idx >= int(size(h%state%multilayer%tracers), c_int)) return
      if (cap <= 0_c_int) return

      name = h%state%multilayer%tracers(int(idx) + 1)%name
      n = len_trim(name)
      len_out = int(n, c_int)
      ncopy = min(n, int(cap))
      do i = 1, ncopy
         buf(i) = name(i:i)
      end do
      if (ncopy < cap) buf(ncopy + 1) = achar(0)
   end function rdb_ocean_list_tracers

   function rdb_ocean_get_tracer_ptr(c_handle, name, name_len, ptr, nx, ny, nz, gen) &
      result(status) bind(c, name="rdb_ocean_get_tracer_ptr")
      !! Stored CONCENTRATION (not `h*Tr` content) for the tracer named
      !! `name`, by NAME (never index — the recovered code had no tracer
      !! accessors, and index comparison is already the wrong idiom in the
      !! Fortran itself). `OCEAN_STATUS_ERR_NOT_FOUND` if no registered
      !! tracer matches. Shape `(nx_total, ny_total, nz_ml)`.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: name_len
      character(kind=c_char), intent(in) :: name(name_len)
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, nz, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :, :)
      character(len=:), allocatable :: fname
      integer :: it, found, ierr_local

      ptr = c_null_ptr
      nx = 0
      ny = 0
      nz = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return

      call c_to_f_string(name, name_len, fname)
      found = tracer_index_by_name(h, fname)
      if (found == 0) then
         call fail("rdb_ocean_get_tracer_ptr: no tracer named '"//fname//"'", &
                   ierr_local, OCEAN_STATUS_ERR_NOT_FOUND)
         status = int(ierr_local, c_int)
         return
      end if
      tmp => h%state%multilayer%tracers(found)%c
      call fill_getter_3d(ptr, nx, ny, nz, gen, tmp, h%state%dyn%outer_step_count)
   end function rdb_ocean_get_tracer_ptr

   ! ================================================================
   ! Narrow setters: each pushes only the
   ! device array(s) it just mutated, so calling one mid-run with no
   ! intervening read/refresh cannot rewind live device state to a stale
   ! host snapshot — the exact regression `ocean_setter_no_clobber` guards.
   ! The tracer is stored as concentration, so the tracer setter is a plain
   ! overwrite of `c` on the physical interior, like every other setter.
   ! ================================================================

   function rdb_ocean_set_h(c_handle, h_data, nx_p, ny_p, nz_p) result(status) &
      bind(c, name="rdb_ocean_set_h")
      !! Overwrite `h_layer` on the physical interior (k=1 bed .. k=nz
      !! surface), narrow-push it, then recompute `rho_layer` from the new
      !! thickness against whatever T/S currently sit on device (pulling
      !! the recomputed density back to host so the host stays
      !! authoritative). The recompute honours `enable_thermodynamics`
      !! exactly as the time step does: with it off, prescribed densities
      !! (`layer_rho_init`) are left untouched. No other prognostic slot is
      !! touched.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: nx_p, ny_p, nz_p
      real(c_double), intent(in) :: h_data(nx_p, ny_p, nz_p)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      integer :: ng, i, j, k, ierr_local

      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (.not. shape_matches_interior(h, nx_p, ny_p, nz_p)) then
         call fail("rdb_ocean_set_h: shape mismatch against the physical interior", &
                   ierr_local, OCEAN_STATUS_ERR_BAD_SHAPE)
         status = int(ierr_local, c_int)
         return
      end if

      ng = h%grid%nghost
      associate (hl => h%state%multilayer%h_layer)
         do k = 1, nz_p
            do j = 1, ny_p
               do i = 1, nx_p
                  hl(ng + i, ng + j, k) = real(h_data(i, j, k), wp)
               end do
            end do
         end do
         !$acc update device(hl)
      end associate
      call ocean_eos_compute(h%state%eos, h%state%multilayer, &
                             active=h%state%dyn%enable_thermodynamics)
      associate (rl => h%state%multilayer%rho_layer)
         !$acc update self(rl)
      end associate
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_set_h

   function rdb_ocean_set_u(c_handle, u_data, nx_p, ny_p, nz_p) result(status) &
      bind(c, name="rdb_ocean_set_u")
      !! Overwrite `u_face_x_layer` on the physical interior faces
      !! (`nx_p+1` west faces bracketing `nx_p` physical columns) and
      !! narrow-push it. Does NOT re-derive `hu_face_x_layer` (a separate
      !! prognostic transport slot) — that stays whatever it was until the
      !! next step recomputes it.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: nx_p, ny_p, nz_p
      real(c_double), intent(in) :: u_data(nx_p + 1, ny_p, nz_p)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      integer :: ng, ierr_local

      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (.not. shape_matches_interior(h, nx_p, ny_p, nz_p)) then
         call fail("rdb_ocean_set_u: shape mismatch against the physical interior", &
                   ierr_local, OCEAN_STATUS_ERR_BAD_SHAPE)
         status = int(ierr_local, c_int)
         return
      end if

      ng = h%grid%nghost
      associate (uf => h%state%multilayer%u_face_x_layer)
         uf(ng + 1:ng + nx_p + 1, ng + 1:ng + ny_p, :) = real(u_data, wp)
         !$acc update device(uf)
      end associate
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_set_u

   function rdb_ocean_set_v(c_handle, v_data, nx_p, ny_p, nz_p) result(status) &
      bind(c, name="rdb_ocean_set_v")
      !! Overwrite `v_face_y_layer` on the physical interior faces
      !! (`ny_p+1` south faces bracketing `ny_p` physical rows) and
      !! narrow-push it. See `rdb_ocean_set_u` for the
      !! `hv_face_y_layer` caveat (not re-derived).
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: nx_p, ny_p, nz_p
      real(c_double), intent(in) :: v_data(nx_p, ny_p + 1, nz_p)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      integer :: ng, ierr_local

      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (.not. shape_matches_interior(h, nx_p, ny_p, nz_p)) then
         call fail("rdb_ocean_set_v: shape mismatch against the physical interior", &
                   ierr_local, OCEAN_STATUS_ERR_BAD_SHAPE)
         status = int(ierr_local, c_int)
         return
      end if

      ng = h%grid%nghost
      associate (vf => h%state%multilayer%v_face_y_layer)
         vf(ng + 1:ng + nx_p, ng + 1:ng + ny_p + 1, :) = real(v_data, wp)
         !$acc update device(vf)
      end associate
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_set_v

   function rdb_ocean_set_bathymetry(c_handle, b_data, nx_p, ny_p) result(status) &
      bind(c, name="rdb_ocean_set_bathymetry")
       !! Overwrite bathymetry `b` (m, POSITIVE DOWN) on the physical interior, fill ghosts, re-wrap
       !! the periodic/fold seam, re-derive `bt_H_ref = b` and re-wrap it, then narrow-push both. No
       !! prognostic slot is touched.
       !!
       !! Mid-run only: does NOT re-derive the ALE `z_ref` table (ZSTAR_FULL), the static land mask
       !! or the C-grid face metrics. Re-seed from a config or restart for those.
       !!
       !! REFUSED under an ice-shelf cavity (`[ocean.cavity_dyn] enable`): the datum there is
       !! `bt_H_ref = b - z_draft`, so a new bed would change which columns ground without
       !! rebuilding the wet mask.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: nx_p, ny_p
      real(c_double), intent(in) :: b_data(nx_p, ny_p)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      integer :: ng, ierr_local
      logical :: wrap_seam

      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (nx_p /= h%grid%nx_phys .or. ny_p /= h%grid%ny_phys) then
         call fail("rdb_ocean_set_bathymetry: shape mismatch against the physical interior", &
                   ierr_local, OCEAN_STATUS_ERR_BAD_SHAPE)
         status = int(ierr_local, c_int)
         return
      end if

      if (h%state%metrics%use_cavity) then
         call fail("rdb_ocean_set_bathymetry: refused with [ocean.cavity_dyn] "// &
                   "enable — the datum is bt_H_ref = b - z_draft, and a mid-run bed "// &
                   "swap would both drop the ice load from it and change which "// &
                   "columns ground (this entry point does not rebuild the wet mask). "// &
                   "Re-seed from the config instead.", &
                   ierr_local, OCEAN_STATUS_ERR_SETUP)
         status = int(ierr_local, c_int)
         return
      end if

      ng = h%grid%nghost
      ! Single-rank by construction: the API builds its engine through
      ! `engine_setup` with no compute rank/size (one rank, px = py = 1), so
      ! the local periodic wrap and the fold below hold the whole grid (the
      ! fold dispatcher takes its local-kernel branch).  Audited for the
      ! distributed fold (plan site A1): no px > 1 path reaches this.
      wrap_seam = h%state%bc%periodic_x .or. h%state%bc%periodic_y .or. h%state%bc%north_fold

      associate (b => h%state%barotropic%b)
         b(ng + 1:ng + nx_p, ng + 1:ng + ny_p) = real(b_data, wp)
         call fill_bathymetry_ghosts_array(b, h%grid)
         if (wrap_seam) then
            call ocean_periodic_wrap_centre_2d(b, h%grid%nx_total, h%grid%ny_total, &
                                               h%grid%nx_phys, h%grid%ny_phys, h%grid%nghost, &
                                               h%state%bc%periodic_x, h%state%bc%periodic_y)
            call ocean_fold_wrap_eta_2d(h%grid, h%state%bc, b)
         end if
         !$acc update device(b)
      end associate
      ! The isopycnal slopes' bed datum is a copy of `b` (no-op when the
      ! slot is off); refresh it from the re-wrapped field.
      if (h%state%slopes%is_init) then
         call h%state%slopes%set_bathymetry(h%state%barotropic%b)
         !$acc update device(h%state%slopes%bathy)
      end if

      if (h%state%dyn%n_inner >= 1) then
         associate (bref => h%state%dyn%bt_work%bt_H_ref)
            bref = h%state%barotropic%b
            if (wrap_seam) then
               call ocean_periodic_wrap_centre_2d(bref, h%grid%nx_total, h%grid%ny_total, &
                                                  h%grid%nx_phys, h%grid%ny_phys, h%grid%nghost, &
                                                  h%state%bc%periodic_x, h%state%bc%periodic_y)
               call ocean_fold_wrap_eta_2d(h%grid, h%state%bc, bref)
            end if
            !$acc update device(bref)
         end associate
      end if
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_set_bathymetry

   function rdb_ocean_set_wind(c_handle, taux_data, tauy_data, nx_p, ny_p) result(status) &
      bind(c, name="rdb_ocean_set_wind")
      !! Overwrite the C-grid surface WIND stress (N/m^2) mid-run: `taux_data` is `(nx_p+1, ny_p)` (east faces), `tauy_data`
      !! is `(nx_p, ny_p+1)` (north faces) over the physical interior; ghost faces beyond a wall keep the configured wind. The
      !! wind holds until the next call. Under moving sea ice the ocean gets `(1 - a) wind + ice drag`, see
      !! `blend_wind_with_moving_ice`; pass the atmosphere's stress, never a blend. Ice under `scheme = "cice"` keeps the wind
      !! of its own atmosphere: this call never drives it, and in a cell fully covered by ice the wind given here reaches
      !! nothing (one warning per handle). Under `[ocean.bulk_flux]` the next step overwrites the stress; a `[ocean.dataovr]`
      !! stress file overwrites only its own component, and the other one holds unless the ice moves. Both leave the ice's
      !! wind alone. With an ice-shelf cavity, faces touching a covered cell get no wind: the values given there are zero.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: nx_p, ny_p
      real(c_double), intent(in) :: taux_data(nx_p + 1, ny_p)
      real(c_double), intent(in) :: tauy_data(nx_p, ny_p + 1)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      integer :: ng, ierr_local
      logical :: moving_ice

      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (nx_p /= h%grid%nx_phys .or. ny_p /= h%grid%ny_phys) then
         call fail("rdb_ocean_set_wind: shape mismatch against the physical interior", &
                   ierr_local, OCEAN_STATUS_ERR_BAD_SHAPE)
         status = int(ierr_local, c_int)
         return
      end if

      ng = h%grid%nghost
      moving_ice = h%state%ice%enable .and. h%state%ice%dynamics .and. .not. wind_has_own_source(h)
      if (moving_ice .and. h%state%ice%scheme_cice .and. .not. h%warned_cice_wind) then
         call logger%warning("rdb_ocean_set_wind: ice under [ocean.ice] scheme='cice' keeps the wind of "// &
                             "[ocean.ice_atm]. The wind given here drives only the open-water share of the "// &
                             "ocean, and nothing where ice covers the whole cell.")
         h%warned_cice_wind = .true.
      end if
      associate (tx => h%state%surface_stress%tau_x, ty => h%state%surface_stress%tau_y)
         if (moving_ice) then
            ! `tx`/`ty` hold the last blend; start from the last WIND, so the ghost faces that no
            ! exchange fills are not blended again by every call.
            tx = h%state%ice%tau_a_x
            ty = h%state%ice%tau_a_y
         end if
         tx(ng + 1:ng + nx_p + 1, ng + 1:ng + ny_p) = real(taux_data, wp)
         ty(ng + 1:ng + nx_p, ng + 1:ng + ny_p + 1) = real(tauy_data, wp)
         !$acc update device(tx, ty)
      end associate
      ! Physical faces only were written: exchange / wrap / fold the ghost faces
      ! and re-derive `stress_mag` (the `u_*` KPP/EPBL read).
      call ocean_seam_refresh_surface_stress(h%state%surface_stress, h%grid, h%state%bc, &
                                             cover_frac=h%state%metrics%cover_frac)
      if (moving_ice) call blend_wind_with_moving_ice(h)
      !$acc update self(h%state%surface_stress%tau_x, h%state%surface_stress%tau_y, h%state%surface_stress%stress_mag)
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_set_wind

   pure function wind_has_own_source(h) result(yes)
      !! `.true.` when the model rewrites the wind stress itself at the top of every step: the bulk
      !! forcing, or a wind-stress file.
      type(ocean_handle_t), pointer, intent(in) :: h
      logical :: yes

      yes = .false.
#ifndef RDB_NO_NETCDF
      yes = h%state%bulk_forcing%enable .or. h%state%data_forcing%id_tau_x > 0 .or. &
            h%state%data_forcing%id_tau_y > 0
#endif
   end function wind_has_own_source

   subroutine blend_wind_with_moving_ice(h)
      !! `surface_stress` holds a new WIND stress, ghosts valid. Publish it as the atmospheric stress
      !! of the ice step (`ice%tau_a_x/y`: read by the end-of-step blend, and by the dynamics of the
      !! SIS2-derived ice; the CICE scheme's ice takes its own wind from its atmosphere), then let the
      !! blend rewrite `surface_stress` as `(1 - a) wind + drag`, with the drag of the last ice step (0
      !! before the first) and the face mean `a` of the current concentration. Overwriting without
      !! this drops the ice drag for a step, and the ice step then restores the configured wind.
      type(ocean_handle_t), pointer, intent(inout) :: h

      associate (ss => h%state%surface_stress, ice => h%state%ice)
         !$acc update self(ss%tau_x, ss%tau_y)
         ice%tau_a_x = ss%tau_x
         ice%tau_a_y = ss%tau_y
         !$acc update device(ice%tau_a_x, ice%tau_a_y)
         if (ice%dync%enable) then
            call ice_dyn_c_face_fraction(h%grid, h%state%bc, h%state%ice_cgrid, ice)
            call ice_ocean_stress_flux_c(h%state%metrics, ss, ice, h%grid, h%state%bc)
         else
            call ice_ocean_stress_flux(h%state%metrics, ss, ice, h%grid, h%state%bc)
         end if
      end associate
   end subroutine blend_wind_with_moving_ice

   function rdb_ocean_set_heat_flux(c_handle, q_data, nx_p, ny_p) result(status) &
      bind(c, name="rdb_ocean_set_heat_flux")
      !! Set the EXTERNAL net surface heat flux (W/m^2 of cell area, positive into the ocean), held until
      !! the next call, in place of `[ocean.thermo] q_heat`. The model adds its own shares; `Q_heat` is the
      !! total. Shortwave and refusals (`check_setter_flux`): see `include/rdb_ocean.h`.
      !!
      !! Component set off: written into `Q_heat`, zero under an ice shelf. A thermodynamic step spends
      !! the flux held then over its whole interval; at `dt_therm_ratio > 1` one replaced before that step
      !! is never used, so a flux that varies inside an interval needs `enable_components = true`.
      !! Component set on: written into `heat_added`. At ratio 1 `Q_heat` takes the change at once, for the
      !! next step; at a ratio > 1 only through the interval mean, spent by the next thermodynamic step.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: nx_p, ny_p
      real(c_double), intent(in) :: q_data(nx_p, ny_p)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), allocatable :: change(:, :)
      integer :: ng, ierr_local
      logical :: first_call, at_once, ignore

      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (nx_p /= h%grid%nx_phys .or. ny_p /= h%grid%ny_phys) then
         call fail("rdb_ocean_set_heat_flux: shape mismatch against the physical interior", &
                   ierr_local, OCEAN_STATUS_ERR_BAD_SHAPE)
         status = int(ierr_local, c_int)
         return
      end if

      call check_setter_flux(h, "rdb_ocean_set_heat_flux", "heat", q_data, status, ignore)
      if (status /= OCEAN_STATUS_OK .or. ignore) return

      ! The tracer deposit runs only when latched (left alone for an all-zero flux).
      if (any(q_data /= 0.0_c_double)) h%state%surface_flux%has_heat = .true.

      ng = h%grid%nghost
      if (h%state%surface_flux%use_components) then
         ! The assembler adds `Q_heat_const`, which the caller's flux replaces.
         first_call = .not. allocated(h%held_heat)
         h%held_heat = real(q_data, wp) - h%state%surface_flux%Q_heat_const
         allocate (change(nx_p, ny_p))
         call write_flux_component(h%grid%nx_total, h%grid%ny_total, int(nx_p), int(ny_p), ng, &
                                   h%held_heat, h%state%surface_flux%heat_added, change)
         call net_flux_change(h, first_call, h%state%surface_flux%Q_heat_const, change, at_once)
         if (at_once) call add_to_net_flux(h, change, h%state%surface_flux%Q_heat)
         status = int(OCEAN_STATUS_OK, c_int)
         return
      end if

      associate (qh => h%state%surface_flux%Q_heat)
         qh(ng + 1:ng + nx_p, ng + 1:ng + ny_p) = real(q_data, wp)
         if (h%state%metrics%use_cavity) then
            ! Nothing later masks the shelf here: with the component set on, the assembler does.
            qh(ng + 1:ng + nx_p, ng + 1:ng + ny_p) = qh(ng + 1:ng + nx_p, ng + 1:ng + ny_p)* &
                                                     (1.0_wp - h%state%metrics%cover_frac(ng + 1:ng + nx_p, ng + 1:ng + ny_p))
         end if
         !$acc update device(qh)
      end associate
      ! Physical cells only were written; KPP/EPBL read the ghost columns.
      ! (device-resident exchange, then the host copy follows)
      call ocean_halo_exchange_centre_field(h%state%surface_flux%Q_heat, h%grid, h%state%bc)
      !$acc update self(h%state%surface_flux%Q_heat)
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_set_heat_flux

   function rdb_ocean_set_salt_flux(c_handle, q_data, nx_p, ny_p) result(status) &
      bind(c, name="rdb_ocean_set_salt_flux")
      !! Salt twin of `rdb_ocean_set_heat_flux`: the external surface salt flux, positive salinifying,
      !! in g/m^2/s (salinity units times kg/m^2/s: `dS/dt = Q_salt/(rho0*h)`). Same rules on when it
      !! acts and when it is refused. It replaces `[ocean.thermo] q_salt` and goes into `Q_salt`, or with
      !! the component set on into `salt_flux`; under `freshwater = "mass"` the salt the tracer deposit
      !! reads (`Q_salt_tracer`) follows as well.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: nx_p, ny_p
      real(c_double), intent(in) :: q_data(nx_p, ny_p)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), allocatable :: change(:, :)
      integer :: ng, ierr_local
      logical :: first_call, at_once, ignore

      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (nx_p /= h%grid%nx_phys .or. ny_p /= h%grid%ny_phys) then
         call fail("rdb_ocean_set_salt_flux: shape mismatch against the physical interior", &
                   ierr_local, OCEAN_STATUS_ERR_BAD_SHAPE)
         status = int(ierr_local, c_int)
         return
      end if

      call check_setter_flux(h, "rdb_ocean_set_salt_flux", "salt", q_data, status, ignore)
      if (status /= OCEAN_STATUS_OK .or. ignore) return

      ! The tracer deposit runs only when latched (left alone for an all-zero flux).
      if (any(q_data /= 0.0_c_double)) h%state%surface_flux%has_salt = .true.

      ng = h%grid%nghost
      if (h%state%surface_flux%use_components) then
         ! The assembler adds `Q_salt_const`, which the caller's flux replaces.
         first_call = .not. allocated(h%held_salt)
         h%held_salt = real(q_data, wp) - h%state%surface_flux%Q_salt_const
         allocate (change(nx_p, ny_p))
         call write_flux_component(h%grid%nx_total, h%grid%ny_total, int(nx_p), int(ny_p), ng, &
                                   h%held_salt, h%state%surface_flux%salt_flux, change)
         call net_flux_change(h, first_call, h%state%surface_flux%Q_salt_const, change, at_once)
         if (at_once) then
            call add_to_net_flux(h, change, h%state%surface_flux%Q_salt)
            if (h%state%surface_flux%fw_mass) then
               call add_to_net_flux(h, change, h%state%surface_flux%Q_salt_tracer)
            end if
         end if
         status = int(OCEAN_STATUS_OK, c_int)
         return
      end if

      associate (qs => h%state%surface_flux%Q_salt)
         qs(ng + 1:ng + nx_p, ng + 1:ng + ny_p) = real(q_data, wp)
         if (h%state%metrics%use_cavity) then
            ! Nothing later masks the shelf here: with the component set on, the assembler does.
            qs(ng + 1:ng + nx_p, ng + 1:ng + ny_p) = qs(ng + 1:ng + nx_p, ng + 1:ng + ny_p)* &
                                                     (1.0_wp - h%state%metrics%cover_frac(ng + 1:ng + nx_p, ng + 1:ng + ny_p))
         end if
         !$acc update device(qs)
      end associate
      call ocean_halo_exchange_centre_field(h%state%surface_flux%Q_salt, h%grid, h%state%bc)
      !$acc update self(h%state%surface_flux%Q_salt)
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_set_salt_flux

   subroutine check_setter_flux(h, caller, tag, flux, status, ignore)
      !! Refuse a flux with a NaN or an infinity, which the component set would keep in the net flux
      !! (it adds new minus old), and the runs in which the caller's heat / salt flux (`tag` = "heat" or
      !! "salt") would be lost: no thermodynamics (an all-zero flux passes), sea ice without the
      !! component set (the ice couplers overwrite `Q_heat` / `Q_salt`, and the call would erase the
      !! ice's share), and an `[ocean.dataovr]` file for the same flux (it rewrites the same array at
      !! every step).  In the last two an all-zero flux asks for nothing, unless it would replace a
      !! configured flux: `ignore` tells the setter to return without writing.
      type(ocean_handle_t), pointer, intent(in) :: h
      character(len=*), intent(in) :: caller, tag
      real(c_double), intent(in) :: flux(:, :)
      integer(c_int), intent(out) :: status
      logical, intent(out) :: ignore

      integer :: ierr_local
      logical :: from_file, asks_nothing

      status = int(OCEAN_STATUS_OK, c_int)
      ignore = .false.
      if (any(.not. ieee_is_finite(flux))) then
         call fail(caller//": refused, the flux holds a NaN or an infinity (land cells count too).", &
                   ierr_local, OCEAN_STATUS_ERR_SETUP)
         status = int(ierr_local, c_int)
         return
      end if

      if (.not. h%state%dyn%enable_thermodynamics .and. any(flux /= 0.0_c_double)) then
         call fail(caller//": refused with [ocean.thermo] enable_thermodynamics = false: the "//tag// &
                   " flux would never reach the ocean.  Set enable_thermodynamics = true.", &
                   ierr_local, OCEAN_STATUS_ERR_SETUP)
         status = int(ierr_local, c_int)
         return
      end if

      asks_nothing = all(flux == 0.0_c_double)
      if (tag == "heat") then
         asks_nothing = asks_nothing .and. h%state%surface_flux%Q_heat_const == 0.0_wp
      else
         asks_nothing = asks_nothing .and. h%state%surface_flux%Q_salt_const == 0.0_wp
      end if

      if (h%state%ice%enable .and. .not. h%state%surface_flux%use_components) then
         ignore = asks_nothing
         if (ignore) return
         call fail(caller//": refused with sea ice and [ocean.forcing] enable_components = false: "// &
                   "the ice and the caller would overwrite each other's flux.  Set "// &
                   "enable_components = true.", ierr_local, OCEAN_STATUS_ERR_SETUP)
         status = int(ierr_local, c_int)
         return
      end if

      from_file = .false.
#ifndef RDB_NO_NETCDF
      if (tag == "heat") then
         from_file = h%state%data_forcing%id_heat > 0
      else
         from_file = h%state%data_forcing%id_salt > 0
      end if
#endif
      if (from_file) then
         ignore = asks_nothing
         if (ignore) return
         call fail(caller//": refused with [ocean.dataovr] "//tag//"_file: the file rewrites this "// &
                   "flux at every step, so the caller's would be lost.  Use one or the other.", &
                   ierr_local, OCEAN_STATUS_ERR_SETUP)
         status = int(ierr_local, c_int)
      end if
   end subroutine check_setter_flux

   pure subroutine net_flux_change(h, first_call, q_const, change, at_once)
      !! Component set on: what the assembled `Q_heat` / `Q_salt` takes from a setter call, and whether
      !! it takes anything. At `dt_therm_ratio = 1` the component's own `change`. At a ratio > 1 nothing,
      !! since the flux is spent through the interval mean, except that the first call takes the
      !! configured constant it replaces out of the seed the first thermodynamic step spends.
      !! Not for a resumed run: its `Q_heat` would hold the caller's flux already, `heat_added` be 0.
      type(ocean_handle_t), pointer, intent(in) :: h
      logical, intent(in) :: first_call
      real(wp), intent(in) :: q_const
      real(wp), intent(inout) :: change(:, :)
      logical, intent(out) :: at_once

      at_once = .true.
      if (.not. h%state%surface_flux%accum_on) return
      change = -q_const
      at_once = first_call .and. q_const /= 0.0_wp .and. h%state%surface_flux%q_assembled < 0.5_wp
   end subroutine net_flux_change

   subroutine write_flux_component(nx, ny, nx_p, ny_p, ng, flux, slot, change)
      !! `slot = flux` on the physical interior of a surface-flux component, host and device; `change`
      !! is new minus old. Ghosts stay: the engine exchanges the assembled flux, not the components.
      integer, intent(in) :: nx, ny, nx_p, ny_p, ng
      real(wp), intent(in) :: flux(nx_p, ny_p)
      real(wp), intent(inout) :: slot(nx, ny)
      real(wp), intent(out), optional :: change(nx_p, ny_p)

      !$acc update self(slot)
      if (present(change)) change = flux - slot(ng + 1:ng + nx_p, ng + 1:ng + ny_p)
      slot(ng + 1:ng + nx_p, ng + 1:ng + ny_p) = flux
      !$acc update device(slot)
   end subroutine write_flux_component

   subroutine add_to_net_flux(h, change, q_net)
      !! Add the change of a component to an assembled flux with the assembler's own weights (wet mask,
      !! and `1 - cover_frac` under an ice shelf), so every other share, the sea ice's included, stays.
      type(ocean_handle_t), pointer, intent(in) :: h
      real(wp), intent(in) :: change(:, :)
      real(wp), intent(inout) :: q_net(h%grid%nx_total, h%grid%ny_total)

      integer :: i, j, ng
      real(wp) :: share

      ng = h%grid%nghost
      !$acc update self(q_net)
      do j = 1, size(change, 2)
         do i = 1, size(change, 1)
            share = h%state%multilayer%wet_mask(ng + i, ng + j)
            if (h%state%metrics%use_cavity) share = share*(1.0_wp - h%state%metrics%cover_frac(ng + i, ng + j))
            q_net(ng + i, ng + j) = q_net(ng + i, ng + j) + share*change(i, j)
         end do
      end do
      !$acc update device(q_net)
      call ocean_halo_exchange_centre_field(q_net, h%grid, h%state%bc)
      !$acc update self(q_net)
   end subroutine add_to_net_flux

   subroutine complete_short_interval(h)
      !! Before the assembly of a thermodynamic interval that has fewer samples than steps (the first
      !! one under `diabatic_first = false`): keep the caller's flux exact. No-op otherwise.
      type(ocean_handle_t), pointer, intent(in) :: h

      if (.not. (allocated(h%held_heat) .or. allocated(h%held_salt))) return
      if (.not. h%state%dyn%is_thermo_step()) return
      call ocean_surface_flux_complete_interval(h%grid, h%state%surface_flux, h%state%dyn%dt_therm_ratio, &
                                                heat=allocated(h%held_heat), salt=allocated(h%held_salt))
   end subroutine complete_short_interval

   subroutine restore_held_fluxes(h)
      !! After an assembly at `dt_therm_ratio > 1` the components hold the mean of the interval. Put the
      !! caller's flux back, so that a flux changed inside an interval holds in full from then on.
      type(ocean_handle_t), pointer, intent(in) :: h

      if (.not. h%state%surface_flux%accum_on) return
      if (h%state%surface_flux%accum_n > 0.5_wp) return
      if (allocated(h%held_heat)) then
         call write_flux_component(h%grid%nx_total, h%grid%ny_total, h%grid%nx_phys, h%grid%ny_phys, &
                                   h%grid%nghost, h%held_heat, h%state%surface_flux%heat_added)
      end if
      if (allocated(h%held_salt)) then
         call write_flux_component(h%grid%nx_total, h%grid%ny_total, h%grid%nx_phys, h%grid%ny_phys, &
                                   h%grid%nghost, h%held_salt, h%state%surface_flux%salt_flux)
      end if
   end subroutine restore_held_fluxes

   function rdb_ocean_set_tracer(c_handle, name, name_len, data, nx_p, ny_p, nz_p) &
      result(status) bind(c, name="rdb_ocean_set_tracer")
       !! Set the tracer named `name` to `data` (its own units, e.g. degC or PSU) on the physical
       !! interior. Flushes the windowed-advection accumulator, refreshes host, overwrites the
       !! stored
       !! concentration `c`, narrow-pushes it, then recomputes `rho_layer` (pulled back to host).
       !! The rho step honours `enable_thermodynamics`, so prescribed `layer_rho_init` densities
       !! survive when it is off. `OCEAN_STATUS_ERR_NOT_FOUND` if no registered tracer matches.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: name_len
      character(kind=c_char), intent(in) :: name(name_len)
      integer(c_int), intent(in), value :: nx_p, ny_p, nz_p
      real(c_double), intent(in) :: data(nx_p, ny_p, nz_p)
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      character(len=:), allocatable :: fname
      integer :: ng, i, j, k, it, ierr_local

      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (.not. shape_matches_interior(h, nx_p, ny_p, nz_p)) then
         call fail("rdb_ocean_set_tracer: shape mismatch against the physical interior", &
                   ierr_local, OCEAN_STATUS_ERR_BAD_SHAPE)
         status = int(ierr_local, c_int)
         return
      end if

      call c_to_f_string(name, name_len, fname)
      it = tracer_index_by_name(h, fname)
      if (it == 0) then
         call fail("rdb_ocean_set_tracer: no tracer named '"//fname//"'", &
                   ierr_local, OCEAN_STATUS_ERR_NOT_FOUND)
         status = int(ierr_local, c_int)
         return
      end if

      ! Drain any open windowed tracer-advection accumulation BEFORE
      ! reading/overwriting the tracer, so pending transport (accumulated
      ! against the OLD field) is never later applied to the NEW one.
      ! Hard no-op at dt_tracer_advect_ratio<=1 (default; bit-identical).
      call ocean_dyn_flush_tracer_window(h%grid, h%state%metrics, h%state%dyn, &
                                         h%state%continuity, h%state%multilayer, &
                                         bc=h%state%bc)
      call ocean_handle_refresh_host(h)

      ng = h%grid%nghost
      associate (conc => h%state%multilayer%tracers(it)%c)
         do k = 1, nz_p
            do j = 1, ny_p
               do i = 1, nx_p
                  conc(ng + i, ng + j, k) = real(data(i, j, k), wp)
               end do
            end do
         end do
         !$acc update device(conc)
      end associate
      call ocean_eos_compute(h%state%eos, h%state%multilayer, &
                             active=h%state%dyn%enable_thermodynamics)
      associate (rl => h%state%multilayer%rho_layer)
         !$acc update self(rl)
      end associate
      h%host_is_current = .true.
      if (it == h%state%multilayer%idx_pseudo_salt) h%user_set_pseudo_salt = .true.
      if (is_ts_name(h%state%multilayer%tracers(it)%name)) h%user_set_ts = .true.
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_set_tracer

   function rdb_ocean_rebaseline(c_handle) result(status) &
      bind(c, name="rdb_ocean_rebaseline")
       !! Re-derive the setup-time snapshots of a live, not-yet-stepped model after its initial
       !! state was overwritten through `rdb_ocean_set_h/u/v/tracer`. Setters do NOT call this
       !! (per-layer calls would re-snapshot `nz` times): batch the sets, call this once, then step.
       !! The staged-IC path needs no rebaseline.
       !!
       !! Refused with `OCEAN_STATUS_ERR_SETUP` on a decomposed run and once the model has stepped:
       !! re-baselining a running model would redefine the sponge target and pseudo-salt ledger.
       !!
       !! Known limit: the tidal-mixing static fields and the wet/dry hysteresis mask are not
       !! re-derived.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      integer :: ierr_local

      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      if (ocean_halo_is_decomposed()) then
         call fail("rdb_ocean_rebaseline: single-rank only; the API handle is "// &
                   "single-rank by construction (the rebaseline tail itself is "// &
                   "decomposition-safe, see ocean_rebaseline_apply)", ierr_local, OCEAN_STATUS_ERR_SETUP)
         status = int(ierr_local, c_int)
         return
      end if
      if (h%state%dyn%outer_step_count /= 0) then
         call fail("rdb_ocean_rebaseline: the model has already stepped ("// &
                   to_string(int(h%state%dyn%outer_step_count))//" outer steps); re-baselining "// &
                   "a running model would silently redefine the sponge target and the "// &
                   "pseudo-salt ledger.  Call it after the post-create sets and before "// &
                   "the first step, or use the staged initial-state path.", &
                   ierr_local, OCEAN_STATUS_ERR_SETUP)
         status = int(ierr_local, c_int)
         return
      end if

      ! 1. Drain any open windowed tracer-advection accumulation (hard no-op
      !    at dt_tracer_advect_ratio <= 1 and before the first step).
      call ocean_dyn_flush_tracer_window(h%grid, h%state%metrics, h%state%dyn, &
                                         h%state%continuity, h%state%multilayer, &
                                         bc=h%state%bc)
      ! 2. The flush may have moved device h/c: force the host refresh.
      h%host_is_current = .false.
      call ocean_handle_refresh_host(h)

      ! 3-8. Ghosts, land mask, pseudo-salt, EOS, sponge snapshot, BT state.
      call ocean_rebaseline_apply(h%state, h%grid, &
                                  thermo_active=h%state%dyn%enable_thermodynamics, &
                                  reseed_pseudo_salt=.not. h%user_set_pseudo_salt)
      h%user_set_pseudo_salt = .false.
      h%host_is_current = .true.
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_rebaseline

   ! ================================================================
   ! Scalar diagnostics
   ! ================================================================

   function rdb_ocean_get_kinetic_energy(c_handle, ke_out) result(status) &
      bind(c, name="rdb_ocean_get_kinetic_energy")
       !! Total kinetic energy (J, without the Boussinesq `rho0` factor, as
       !! `rdb_ocean_get_total_mass`) over the physical interior: `sum(0.5*h_layer*(u_c^2 +
       !! v_c^2)*areaT)`,
       !! faces averaged to centres (same formula as `budget_total_ke`). Uses the metrics' `areaT`,
       !! so
       !! it is correct on spherical, supergrid and tripolar grids. Unlike the raw-pointer getters,
       !! this
       !! refreshes the host itself, since it returns a number, not a pointer.
      type(c_ptr), intent(in), value :: c_handle
      real(c_double), intent(out) :: ke_out
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp) :: total, uc, vc
      integer :: i, j, k, ng, nxp, nyp
      logical :: use_area

      ke_out = 0.0_c_double
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return

      call ocean_handle_refresh_host(h)
      use_area = handle_has_area(h)
      ng = h%grid%nghost
      nxp = h%grid%nx_phys
      nyp = h%grid%ny_phys
      total = 0.0_wp
      associate (ms => h%state%multilayer)
         do k = 1, ms%nz_ml
            do j = 1, nyp
               do i = 1, nxp
                  uc = 0.5_wp*(ms%u_face_x_layer(ng + i, ng + j, k) + &
                               ms%u_face_x_layer(ng + i + 1, ng + j, k))
                  vc = 0.5_wp*(ms%v_face_y_layer(ng + i, ng + j, k) + &
                               ms%v_face_y_layer(ng + i, ng + j + 1, k))
                  if (use_area) then
                     total = total + ms%h_layer(ng + i, ng + j, k)*0.5_wp*(uc*uc + vc*vc)* &
                             h%state%metrics%areaT(ng + i, ng + j)
                  else
                     total = total + ms%h_layer(ng + i, ng + j, k)*0.5_wp*(uc*uc + vc*vc)
                  end if
               end do
            end do
         end do
      end associate
      if (use_area) then
         ke_out = real(total, c_double)
      else
         ke_out = real(total*h%grid%dx*h%grid%dy, c_double)
      end if
      status = int(OCEAN_STATUS_OK, c_int)
   end function rdb_ocean_get_kinetic_energy

   ! ================================================================
   ! Diagnostics discoverability. Two STATIC catalogs (no handle
   ! needed — a Python user should be able to ask "what CAN I request"
   ! before ever calling create()) plus the LIVE registered set on one
   ! handle ("what IS this instance actually emitting"). Mirrors the
   ! `rdb_ocean_list_tracers` name-by-index / snprintf-style contract
   ! throughout: copies up to `cap` bytes, NUL-terminates if room
   ! remains, returns the FULL trimmed name length; 0 (buf untouched) on
   ! an out-of-range index or `cap <= 0`.
   ! ================================================================

   function rdb_ocean_derived_catalog_size() result(n) &
      bind(c, name="rdb_ocean_derived_catalog_size")
      !! Number of names in the DERIVED diagnostic catalog (vorticity_z,
      !! ke_total, mld_density, ... — `rdb_ocean_diag_derived`'s static
      !! table, opt-in via `[ocean.diag] diags`). No handle required:
      !! this is build-time information, reachable before `create()`.
      integer(c_int) :: n
      n = int(derived_catalog_size(), c_int)
   end function rdb_ocean_derived_catalog_size

   function rdb_ocean_derived_catalog_name(idx, buf, cap) result(len_out) &
      bind(c, name="rdb_ocean_derived_catalog_name")
      !! Name of derived-catalog entry `idx` (0-based, < the size above).
      integer(c_int), intent(in), value :: idx
      integer(c_int), intent(in), value :: cap
      character(kind=c_char), intent(out) :: buf(cap)
      integer(c_int) :: len_out

      character(len=64) :: name
      integer :: n, ncopy, i

      len_out = 0_c_int
      if (idx < 0_c_int .or. idx >= int(derived_catalog_size(), c_int)) return
      if (cap <= 0_c_int) return

      name = derived_catalog_name(int(idx) + 1)
      n = len_trim(name)
      len_out = int(n, c_int)
      ncopy = min(n, int(cap))
      do i = 1, ncopy
         buf(i) = name(i:i)
      end do
      if (ncopy < cap) buf(ncopy + 1) = achar(0)
   end function rdb_ocean_derived_catalog_name

   function rdb_ocean_canonical_catalog_size() result(n) &
      bind(c, name="rdb_ocean_canonical_catalog_size")
      !! Number of names in the CANONICAL diagnostic catalog (SSH,
      !! temperature, salinity, u, v, KE, ... — the set
      !! `register_default_diags` MAY register at setup; some entries
      !! are gated by another config table, e.g. `temperature` needs
      !! `[ocean.thermo] enable_thermodynamics`). No handle required.
      !! Use `rdb_ocean_get_diag_count`/`rdb_ocean_list_diags` on a
      !! live handle to see what actually registered.
      integer(c_int) :: n
      n = int(canonical_diag_catalog_size(), c_int)
   end function rdb_ocean_canonical_catalog_size

   function rdb_ocean_canonical_catalog_name(idx, buf, cap) result(len_out) &
      bind(c, name="rdb_ocean_canonical_catalog_name")
      !! Name of canonical-catalog entry `idx` (0-based, < the size above).
      integer(c_int), intent(in), value :: idx
      integer(c_int), intent(in), value :: cap
      character(kind=c_char), intent(out) :: buf(cap)
      integer(c_int) :: len_out

      character(len=16) :: name
      integer :: n, ncopy, i

      len_out = 0_c_int
      if (idx < 0_c_int .or. idx >= int(canonical_diag_catalog_size(), c_int)) return
      if (cap <= 0_c_int) return

      name = canonical_diag_catalog_name(int(idx) + 1)
      n = len_trim(name)
      len_out = int(n, c_int)
      ncopy = min(n, int(cap))
      do i = 1, ncopy
         buf(i) = name(i:i)
      end do
      if (ncopy < cap) buf(ncopy + 1) = achar(0)
   end function rdb_ocean_canonical_catalog_name

   function rdb_ocean_get_diag_count(c_handle, count_out) result(status) &
      bind(c, name="rdb_ocean_get_diag_count")
      !! Number of diagnostics REGISTERED on this live instance right
      !! now (canonical + derived + anything the `[ocean.diag] diags`
      !! token list added) — bounds for `rdb_ocean_list_diags`'s
      !! index argument. This is the "selected" set, as opposed to the
      !! two static "available" catalogs above.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(out) :: count_out
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h

      count_out = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return
      count_out = int(h%state%diag%nvars, c_int)
   end function rdb_ocean_get_diag_count

   function rdb_ocean_list_diags(c_handle, idx, buf, cap) result(len_out) &
      bind(c, name="rdb_ocean_list_diags")
      !! Name of the registered diagnostic at index `idx` (0-based).
      !! Same snprintf-style contract as `rdb_ocean_list_tracers`.
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: idx
      integer(c_int), intent(in), value :: cap
      character(kind=c_char), intent(out) :: buf(cap)
      integer(c_int) :: len_out

      type(ocean_handle_t), pointer :: h
      integer :: hstat, n, ncopy, i
      character(len=64) :: name

      len_out = 0_c_int
      hstat = resolve_ocean(c_handle, h)
      if (hstat /= OCEAN_STATUS_OK) return
      if (idx < 0_c_int .or. idx >= int(h%state%diag%nvars, c_int)) return
      if (cap <= 0_c_int) return

      name = h%state%diag%vars(int(idx) + 1)%name
      n = len_trim(name)
      len_out = int(n, c_int)
      ncopy = min(n, int(cap))
      do i = 1, ncopy
         buf(i) = name(i:i)
      end do
      if (ncopy < cap) buf(ncopy + 1) = achar(0)
   end function rdb_ocean_list_diags

   ! ================================================================
   ! In-memory diagnostics: the diag manager's own `output_buffer` for a registered diagnostic,
   ! by name, with no NetCDF round-trip. The buffer is pulled host-ward at every cadence fire, so
   ! no `refresh_host` is needed: once `rdb_ocean_step` returns, fired diagnostics are
   ! host-current.
   ! The generation is `fire_count`, not `dyn%outer_step_count`, so a slow-cadence diagnostic does
   ! not look stale between fires.
   ! ================================================================

   function rdb_ocean_get_diagnostic_ptr(c_handle, name, name_len, ptr, &
                                         nx, ny, nz, gen) result(status) &
      bind(c, name="rdb_ocean_get_diagnostic_ptr")
      !! Raw `output_buffer` for the diagnostic named `name` (LAYER vgrid:
      !! `(nx_total, ny_total, nz_ml)` for a layered var, `(nx_total,
      !! ny_total, 1)` for a 2D var; a non-LAYER `output_vgrid` reports
      !! the remapped shape, e.g. `nz` z-levels). `OCEAN_STATUS_ERR_NOT_FOUND`
      !! if `name` is not currently REGISTERED on this instance (it may
      !! still be a legal name on one of the two static catalogs, just
      !! gated off or not selected — see `rdb_ocean_get_diag_count`/
      !! `rdb_ocean_list_diags` to discover what IS registered).
      type(c_ptr), intent(in), value :: c_handle
      integer(c_int), intent(in), value :: name_len
      character(kind=c_char), intent(in) :: name(name_len)
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, nz, gen
      integer(c_int) :: status

      type(ocean_handle_t), pointer :: h
      real(wp), pointer :: tmp(:, :, :)
      character(len=:), allocatable :: fname
      integer :: iv, found, ierr_local

      ptr = c_null_ptr
      nx = 0
      ny = 0
      nz = 0
      gen = 0
      status = resolve_ocean(c_handle, h)
      if (status /= OCEAN_STATUS_OK) return

      call c_to_f_string(name, name_len, fname)
      found = 0
      do iv = 1, h%state%diag%nvars
         if (trim(h%state%diag%vars(iv)%name) == fname) then
            found = iv
            exit
         end if
      end do
      if (found == 0) then
         call fail("rdb_ocean_get_diagnostic_ptr: no diagnostic named '"//fname// &
                   "' is currently registered (see rdb_ocean_list_diags)", &
                   ierr_local, OCEAN_STATUS_ERR_NOT_FOUND)
         status = int(ierr_local, c_int)
         return
      end if
      if (.not. allocated(h%state%diag%vars(found)%output_buffer)) then
         call fail("rdb_ocean_get_diagnostic_ptr: '"//fname// &
                   "' has no output_buffer allocated", ierr_local, OCEAN_STATUS_ERR_NOT_FOUND)
         status = int(ierr_local, c_int)
         return
      end if
      tmp => h%state%diag%vars(found)%output_buffer
      ptr = c_loc(tmp(1, 1, 1))
      nx = int(size(tmp, 1), c_int)
      ny = int(size(tmp, 2), c_int)
      nz = int(size(tmp, 3), c_int)
      gen = int(h%state%diag%vars(found)%fire_count, c_int)
   end function rdb_ocean_get_diagnostic_ptr

   ! ================================================================
   ! Internal helpers
   ! ================================================================

   function resolve_ocean(c_handle, h) result(status)
      !! Resolve + verify a handle is a live, fully-initialised ocean
      !! simulation. Every query/step entry point funnels through this so
      !! the bad-handle and not-yet-initialised cases are reported with one
      !! consistent status code each, in one place.
      type(c_ptr), intent(in) :: c_handle
      type(ocean_handle_t), pointer, intent(out) :: h
      integer(c_int) :: status

      integer :: hstat

      hstat = handle_check(c_handle, h)
      if (hstat /= HANDLE_OK) then
         h => null()
         status = int(OCEAN_STATUS_ERR_BAD_HANDLE, c_int)
         return
      end if
      if (.not. h%is_initialised) then
         h => null()
         status = int(OCEAN_STATUS_ERR_NOT_INITIALISED, c_int)
         return
      end if
      status = int(OCEAN_STATUS_OK, c_int)
   end function resolve_ocean

   function resolve_ocean_pending(c_handle, h) result(status)
      !! Resolve + verify a handle is a live, PENDING (not yet
      !! finalised) ocean simulation — the window every
      !! `rdb_ocean_stage_*` geometry-injection call requires. Mirrors
      !! `resolve_ocean`'s shape, checking `is_pending` instead of
      !! `is_initialised`.
      type(c_ptr), intent(in) :: c_handle
      type(ocean_handle_t), pointer, intent(out) :: h
      integer(c_int) :: status

      integer :: hstat

      hstat = handle_check(c_handle, h)
      if (hstat /= HANDLE_OK) then
         h => null()
         status = int(OCEAN_STATUS_ERR_BAD_HANDLE, c_int)
         return
      end if
      if (.not. h%is_pending) then
         h => null()
         status = int(OCEAN_STATUS_ERR_NOT_PENDING, c_int)
         return
      end if
      status = int(OCEAN_STATUS_OK, c_int)
   end function resolve_ocean_pending

   subroutine c_to_f_string(c_str, c_len, f_str)
      !! Convert a `bind(c)` `character(kind=c_char)` buffer + explicit
      !! length into a Fortran allocatable string. No null-termination
      !! assumption — `c_len` is authoritative (matches the recovered
      !! precedent's convention).
      integer(c_int), intent(in) :: c_len
      character(kind=c_char), intent(in) :: c_str(c_len)
      character(len=:), allocatable, intent(out) :: f_str

      integer :: i

      allocate (character(len=c_len) :: f_str)
      do i = 1, c_len
         f_str(i:i) = c_str(i)
      end do
   end subroutine c_to_f_string

   subroutine fill_getter_3d(ptr, nx, ny, nz, gen, arr, step)
      !! Shared tail of every 3D getter: base-address `c_loc`, actual
      !! array extents (never assumed from grid metadata — read straight
      !! off the pointer), and the generation stamp. `arr` must already be
      !! pointer-associated with a live, non-empty state array.
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, nz, gen
      real(wp), pointer, intent(in) :: arr(:, :, :)
      integer, intent(in) :: step

      ptr = c_loc(arr(1, 1, 1))
      nx = int(size(arr, 1), c_int)
      ny = int(size(arr, 2), c_int)
      nz = int(size(arr, 3), c_int)
      gen = int(step, c_int)
   end subroutine fill_getter_3d

   subroutine fill_getter_2d(ptr, nx, ny, gen, arr, step)
      !! 2D counterpart of `fill_getter_3d`.
      type(c_ptr), intent(out) :: ptr
      integer(c_int), intent(out) :: nx, ny, gen
      real(wp), pointer, intent(in) :: arr(:, :)
      integer, intent(in) :: step

      ptr = c_loc(arr(1, 1))
      nx = int(size(arr, 1), c_int)
      ny = int(size(arr, 2), c_int)
      gen = int(step, c_int)
   end subroutine fill_getter_2d

   subroutine ocean_handle_refresh_host(h)
      !! Lazy D->H refresh of every exposed leaf array, gated on
      !! `h%host_is_current`. `!$acc update self` on LEAF component names
      !! only, via `associate` — never the aggregate `ocean_state_t`/
      !! sub-state derived type (`rdb_ocean_dyn.F90:2949`). Inert on a
      !! host-only build.
      type(ocean_handle_t), pointer, intent(inout) :: h

      integer :: it

      if (h%host_is_current) return

      associate (ms => h%state%multilayer, bt => h%state%barotropic, &
                 bw => h%state%dyn%bt_work, ss => h%state%surface_stress, &
                 vm => h%state%vmix, mt => h%state%metrics, sf => h%state%surface_flux)
         !$acc update self(ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer, &
         !$acc&            ms%hu_face_x_layer, ms%hv_face_y_layer, &
         !$acc&            ms%w_interface, ms%rho_layer)
         if (allocated(ms%tracers)) then
            do it = 1, size(ms%tracers)
               !$acc update self(ms%tracers(it)%c)
            end do
         end if
         !$acc update self(bt%b, bw%bt_eta)
         !$acc update self(ss%tau_x, ss%tau_y)
         !$acc update self(sf%Q_heat, sf%Q_salt)
         !$acc update self(vm%kv, vm%kt, vm%ks)
         !$acc update self(mt%wet_T)
      end associate
      call pull_ice_fields(h)
      h%host_is_current = .true.
   end subroutine ocean_handle_refresh_host

   subroutine pull_ice_fields(h)
      !! D->H copy of the exposed sea ice arrays; no-op without ice. Called by the lazy refresh and
      !! once at create: `ice%enter_data` builds the aggregates on the device only, so the host copies
      !! are still zero when `host_is_current` starts out true.
      type(ocean_handle_t), pointer, intent(in) :: h

      if (.not. h%state%ice%is_init) return
      associate (ice => h%state%ice)
         !$acc update self(ice%aice, ice%vice, ice%vsno, ice%u_ice, ice%v_ice)
      end associate
   end subroutine pull_ice_fields

   pure function tracer_index_by_name(h, name) result(idx)
      !! Registry index (1-based) of the tracer named `name`, or 0 if none
      !! matches. Name comparison is `trim`-both-sides (registry names are
      !! fixed-length `character(len=32)`).
      type(ocean_handle_t), pointer, intent(in) :: h
      character(len=*), intent(in) :: name
      integer :: idx

      integer :: it

      idx = 0
      if (.not. allocated(h%state%multilayer%tracers)) return
      do it = 1, size(h%state%multilayer%tracers)
         if (trim(h%state%multilayer%tracers(it)%name) == trim(name)) then
            idx = it
            return
         end if
      end do
   end function tracer_index_by_name

   pure function shape_matches_interior(h, nx_p, ny_p, nz_p) result(ok)
      !! True iff `(nx_p, ny_p, nz_p)` matches the live handle's physical
      !! interior shape (`grid%nx_phys`, `grid%ny_phys`,
      !! `multilayer%nz_ml`) — the shape every 3D setter's caller-
      !! supplied array must have.
      type(ocean_handle_t), pointer, intent(in) :: h
      integer(c_int), intent(in) :: nx_p, ny_p, nz_p
      logical :: ok

      ok = (nx_p == h%grid%nx_phys) .and. (ny_p == h%grid%ny_phys) .and. &
           (nz_p == h%state%multilayer%nz_ml)
   end function shape_matches_interior

end module rdb_ocean_api
