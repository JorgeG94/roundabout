!! Opaque handle type for the ocean C ABI.
!!
!! Manages handle allocation, validation, and idempotent destruction.
!! Ocean-specific policy belongs in `rdb_ocean_api`.
module rdb_handle
   use, intrinsic :: iso_c_binding, only: c_associated, c_f_pointer, c_loc, &
                                                                             c_null_ptr, c_ptr
   use rdb_config, only: config_t
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ocean_console, only: ocean_console_t
   use rdb_ocean_engine, only: ocean_engine_t
   use rdb_ocean_state, only: ocean_state_t
#ifndef RDB_NO_NETCDF
   use rdb_restart_schedule, only: restart_schedule_t
#endif
   use rdb_sim_clock, only: sim_clock_t
   implicit none
   private

   public :: ocean_handle_t
   public :: handle_create, handle_destroy, handle_check
   public :: HANDLE_OK, HANDLE_ERR_NULL, HANDLE_ERR_INVALID

   !! Magic-number sentinel. Arbitrary but unlikely-in-uninitialised-memory,
   !! and distinct from MAGIC_DESTROYED so a stale/garbage pointer and an
   !! already-destroyed handle are both rejected by `handle_check`.
   integer, parameter :: MAGIC_OCEAN = int(z'72616B4F')      !! 'rakO'
   integer, parameter :: MAGIC_DESTROYED = int(z'DEADBEEF')

   !! handle_check return codes.
   integer, parameter :: HANDLE_OK = 0
   integer, parameter :: HANDLE_ERR_NULL = 1
   integer, parameter :: HANDLE_ERR_INVALID = 2

   type :: ocean_handle_t
      !! One ocean simulation. `engine` owns the configured state;
      !! `state` points to `engine%state` for the handle lifetime, and
      !! `grid` is a setup-time copy of read-only metadata.
      integer :: magic = 0
      type(config_t) :: cfg
      type(ocean_engine_t) :: engine
         !! Not declared `target` — component attributes may not include
         !! `target` (illegal syntax) — but this needs none: `h` is only
         !! ever reached through a `pointer` variable (`c_f_pointer` off
         !! the opaque `c_ptr` handle), and a pointer's entire pointee,
         !! subobjects included, is a valid pointer-association target
         !! for as long as that association persists. `h%state =>
         !! h%engine%state` below relies on exactly this.
      type(hgrid_t) :: grid
      type(ocean_state_t), pointer :: state => null()
      integer :: n_inner = 0
         !! Mirrors `engine%n_inner`; the C ABI requires it to resolve to >= 1.
      type(sim_clock_t) :: clock
         !! Model time and outer step, from the restart file on a warm start.
      type(ocean_console_t) :: console
         !! Status and conservation lines; reports only when `[logging] status_interval > 0`.
#ifndef RDB_NO_NETCDF
      type(restart_schedule_t) :: restarts
         !! `[output] restart_interval` cadence and the default restart filename.
#endif
      logical :: has_lonlat = .false.
         !! The grid has longitudes and latitudes: any `grid_config` but Cartesian, or a staged
         !! supergrid.
      logical :: is_initialised = .false.
         !! True once create() has completed device mapping. `step`/
         !! `get_*` reject a handle that never got this far.
      logical :: is_pending = .false.
         !! True between pending creation and finalize. Geometry staging
         !! requires this state; failed finalize destroys the handle.
      logical :: device_mapped = .false.
         !! True between `ocean_state_enter_data` and `ocean_state_exit_data`
         !! — tells `destroy` whether an exit_data pairing is owed.
      logical :: host_is_current = .true.
         !! P2 lazy-sync gate (`docs/ocean_python_api_plan.md`,
         !! `06_python_surface_design.md` D3.4): true iff the HOST copies of
         !! the API-exposed prognostic/forcing arrays match the (possibly
         !! more advanced) device copies. `rdb_ocean_step` clears it
         !! unconditionally — it does not sync; `rdb_ocean_refresh_host`
         !! is the only thing that sets it back to true (via a leaf-array
         !! `!$acc update self`, never the aggregate `state`). Starts `true`:
         !! right after `create()` the host seed IS what `enter_data` copied
         !! to the device, so the two agree with nothing to refresh yet.
      logical :: user_set_ts = .false.
         !! Latched when temperature or salinity was staged or set through the
         !! API since create.  With `enable_thermodynamics = .false.` the EOS
         !! never runs, so such a write cannot change `rho_layer` and a balance
         !! request would silently return zero velocity; the balance entry
         !! points refuse on this flag.
      logical :: user_set_pseudo_salt = .false.
         !! Latched by `rdb_ocean_set_tracer` when the caller overwrites the
         !! pseudo-salt tracer itself; `rdb_ocean_rebaseline` then keeps it
         !! instead of re-seeding it from salinity, and clears the flag.
      logical :: warned_cice_wind = .false.
         !! Latched by `rdb_ocean_set_wind` once it has logged that the wind
         !! does not drive the CICE scheme's ice.
      real(wp), allocatable :: held_heat(:, :), held_salt(:, :)
         !! Physical interior, host only: what `rdb_ocean_set_heat_flux` / `_set_salt_flux` last put
         !! into `heat_added` / `salt_flux` (component set on). `rdb_ocean_step` writes it back after
         !! an interval mean (`dt_therm_ratio > 1`) has replaced it. Unallocated until the first call.
   end type ocean_handle_t

contains

   function handle_create() result(c_handle)
      !! Allocate a new ocean handle and return its opaque C pointer. Caller
      !! (`rdb_ocean_create_from_string`) is responsible for eventually
      !! passing it to `handle_destroy` — including on every early-return
      !! failure path, so a handle that never reached `is_initialised` does
      !! not leak.
      type(c_ptr) :: c_handle
      type(ocean_handle_t), pointer :: h

      allocate (h)
      h%magic = MAGIC_OCEAN
      c_handle = c_loc(h)
   end function handle_create

   subroutine handle_destroy(c_handle)
      !! Free an ocean handle. Idempotent on null/already-destroyed/garbage
      !! handles — silently no-ops rather than aborting, so a Python
      !! `__del__` can call this blind. Caller is responsible for having
      !! already unwound device residency and called `engine_teardown`
      !! (`engine%state%destroy()` releases the god-state's Fortran
      !! allocations) — `h%state` is only a pointer VIEW onto
      !! `h%engine%state` (see `ocean_handle_t`'s docstring), never
      !! separately allocated, so there is nothing to deallocate through
      !! it here; this only releases the handle's own heap block
      !! (which takes `engine` — a value component — down with it).
      type(c_ptr), intent(inout) :: c_handle
      type(ocean_handle_t), pointer :: h

      if (.not. c_associated(c_handle)) return
      call c_f_pointer(c_handle, h)
      if (h%magic /= MAGIC_OCEAN) return   !! garbage or already destroyed
      h%magic = MAGIC_DESTROYED
      h%state => null()
      deallocate (h)
      c_handle = c_null_ptr
   end subroutine handle_destroy

   function handle_check(c_handle, h) result(status)
      !! Resolve an opaque `c_ptr` to a Fortran pointer and verify it.
      !!
      !! On success: `h` is associated and `status == HANDLE_OK`.
      !! On failure: `h` is null and `status` is one of `HANDLE_ERR_*`.
      !! Callers in `rdb_ocean_api` translate this into the ocean status
      !! code table (`OCEAN_STATUS_ERR_BAD_HANDLE`).
      type(c_ptr), intent(in) :: c_handle
      type(ocean_handle_t), pointer, intent(out) :: h
      integer :: status

      h => null()
      if (.not. c_associated(c_handle)) then
         status = HANDLE_ERR_NULL
         return
      end if
      call c_f_pointer(c_handle, h)
      if (h%magic /= MAGIC_OCEAN) then
         h => null()
         status = HANDLE_ERR_INVALID
         return
      end if
      status = HANDLE_OK
   end function handle_check

end module rdb_handle
