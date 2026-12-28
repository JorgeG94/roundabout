!! The shared time-varying NetCDF input reader.
module rdb_ocean_data_input
   !! Generic, decomposition-aware, device-resident reader for time-varying NetCDF fields `field(x, y[, z], t)`.
   !! Owns the file handles, the time axis, the bracket bookkeeping, the H->D motion (only when the bracket
   !! advances) and the linear-in-time blend kernel. Owns NO field names or state slots: a consumer registers
   !! `(file, variable, destination)` via `ocean_data_input_register_2d/_3d` and gets back an opaque `id`.
   !!
   !! **The binding seam:**
   !!
   !!   * The reader never touches state. It blends into the caller's own MAPPED, explicit-shape, WHOLE array at
   !!     `(dest_i0, dest_j0)`; passing a section would force a host copy and detach from the device map.
   !!   * The consumer owns the halo exchange and the k orientation: a z axis is read AS STORED.
   !!   * Out-of-range time aborts (`DATA_OOR_ERROR`) unless the field opts into `DATA_OOR_CLAMP`.
   !!   * No horizontal interpolation (files are pre-regridded), no vertical remap, no calendar, except the
   !!     opt-in calendar-year mode below. Time is linear between records; `DATA_TIME_CYCLIC` wraps by a fixed
   !!     period in seconds; `DATA_TIME_STATIC` reads record 1 once.
   !!   * Calendar-year cyclic mode (`clim_start_date` on `register_2d`): a 365-day-year 2-D climatology is read
   !!     against the model CALENDAR (`calendar_clim365_time`: month-anchored, a leap February stretched, 1 March =
   !!     day 59.0 every year). The file axis is ONE year with CF time `units` (or an explicit `t_scale`): with
   !!     units every stamp, inside [0, 365 d) or not, is mapped onto the 365-day year through the reference date
   !!     (plain fold for `calendar = noleap`; the identity for 1 January 00:00 of a non-leap year), rotated to
   !!     start at its earliest record, and refused unless strictly increasing; with an explicit `t_scale` (no
   !!     reference date) it is used as stamped and must lie inside [0, 365 d). Missing or unknown units are
   !!     refused. `clim_axis` gives a plain cyclic registration (`time_mode = "cyclic"`, `cycle_period` = 365 d,
   !!     else refused) the same axis rule. Absent: the old path.
   !!
   !! Storage order: files must be FORTRAN-ordered `(x, y[, z], t)`; a horizontal-dimension mismatch aborts (no transpose).
   use, intrinsic :: iso_fortran_env, only: int64
   use netcdf, only: nf90_noerr, nf90_inq_varid, nf90_inquire_variable, &
                     nf90_inquire_dimension
   use pic_ascii, only: to_lower
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use pic_types, only: dp
   use rdb_calendar, only: date_t, parse_date, parse_time_units, seconds_to_date, calendar_noleap_clim365_time, &
                           date_to_seconds_since, date_to_string, calendar_ryf_wrap_time, calendar_clim365_time, &
                           calendar_name_is_implemented, CLIM365_YEAR_SECONDS
   use rdb_config, only: ocean_data_config_t
   use rdb_constants, only: wp
   use rdb_error_ring, only: fail
   use rdb_grid, only: hgrid_t
   use rdb_io_netcdf, only: nc_check, nc_open_read, nc_close, nc_get_time_axis, &
                            nc_get_var_slab_3d, nc_get_att_text
   use rdb_mem_report, only: arr_bytes
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP, OCEAN_STATUS_ERR_IO
   implicit none
   private

   public :: ocean_data_input_t
   public :: data_input_field_t

   ! --- time modes ---
   public :: DATA_TIME_LINEAR, DATA_TIME_CYCLIC, DATA_TIME_STATIC
   ! --- out-of-range policy ---
   public :: DATA_OOR_ERROR, DATA_OOR_CLAMP
   ! --- edge tags (segment registration, PR-22) ---
   public :: DATA_EDGE_WEST, DATA_EDGE_EAST, DATA_EDGE_SOUTH, DATA_EDGE_NORTH

   public :: ocean_data_input_register_2d
   public :: ocean_data_input_register_3d
   public :: ocean_data_input_register_segment_2d
   public :: ocean_data_input_register_segment_3d
   public :: ocean_data_input_register_2d_filelist
   public :: ocean_data_input_update_2d
   public :: ocean_data_input_update_3d
   public :: ocean_data_input_fill_static_host
   public :: ocean_data_input_fill_static_host_3d
   public :: ocean_data_input_load_static_2d
   public :: ocean_data_input_update_all

   public :: data_input_locate
   public :: data_input_time_scale_from_units
   public :: data_input_time_mode_is_implemented
   public :: data_input_time_mode_from_string
   public :: data_input_dims_ok
   public :: data_input_oor_from_iaf

   integer, parameter :: DATA_TIME_LINEAR = 1
   integer, parameter :: DATA_TIME_CYCLIC = 2
   integer, parameter :: DATA_TIME_STATIC = 3

   integer, parameter :: DATA_OOR_ERROR = 1
   integer, parameter :: DATA_OOR_CLAMP = 2

   integer, parameter :: DATA_EDGE_WEST = 1
   integer, parameter :: DATA_EDGE_EAST = 2
   integer, parameter :: DATA_EDGE_SOUTH = 3
   integer, parameter :: DATA_EDGE_NORTH = 4

   type :: data_input_field_t
      !! One registered `(file, variable, destination-shape)` triple.  Array-of-derived-type
      !! element: NEVER dereference it inside a `do concurrent`/device-kernel body (outer-shim +
      !! flat-impl rule); every use below is a host-side registry walk that hands plain
      !! explicit-shape arrays to a `pure` flat-impl kernel.
      logical :: active = .false.
      integer :: ncid = -1
      integer :: varid = -1
      logical :: is_3d = .false.
      integer :: time_mode = DATA_TIME_LINEAR
      integer :: oor = DATA_OOR_ERROR
      logical :: oor_warned = .false.

      ! Source-slab extents (this rank's own subdomain slab, source-k
      ! order, source-z count for a 3-D field, else 1).
      integer :: nx = 0, ny = 0, nz = 1
      ! File-side 1-based start offsets for THIS rank's horizontal slab.
      integer :: i0 = 1, j0 = 1
      ! Where the slab lands in the consumer's `dest` array.
      integer :: dest_i0 = 1, dest_j0 = 1
      ! Shape metadata of the consumer's `dest` — validated, not stored
      ! as a pointer (see module docstring).
      integer :: dest_n1 = 0, dest_n2 = 0, dest_n3 = 1

      real(wp) :: scale = 1.0_wp
      real(wp) :: add_offset = 0.0_wp
      real(dp) :: t_offset = 0.0_dp
      real(dp) :: cycle_period = 0.0_dp

      logical :: hold = .false.
         !! When `.true.`, `data_input_refresh_brackets` forces `w = 0` right after the bracket
         !! search: piecewise-constant hold at record `n0` (the record whose interval contains
         !! `t`) instead of the linear blend toward `n1`.  Set only by `register_2d_filelist`'s
         !! `hold` argument (held-interval shortwave, paired with a diurnal coszen factor applied
         !! by the consumer).

      integer :: nt = 0
      real(dp), allocatable :: t_axis(:)
         !! File time axis, converted to seconds (scale + t_offset NOT applied here; t_offset is
         !! applied to the QUERY time, see `data_input_refresh_brackets`).

      real(wp), allocatable :: f0(:, :, :), f1(:, :, :)
         !! Bracketing records, shape `(nx, ny, nz)`.  Device-mapped by `ocean_data_input_t%enter_data`.
      integer :: rec_shift = 0
         !! Climatology axis rotated to start at its earliest record: file record = `modulo(rec - 1 + rec_shift, nt) + 1`.
      integer :: rec0 = -1, rec1 = -1
         !! Currently-loaded file record indices (1-based); -1 = nothing loaded yet.
      real(wp) :: w = 0.0_wp
         !! Current blend weight: `f = (1-w)*f0 + w*f1`.
      real(dp) :: t_last = -huge(1.0_dp)
         !! Model time `update_all` most recently refreshed this field at; `update_2d/_3d` asserts
         !! the caller's `t` matches.  Ignored for `DATA_TIME_STATIC`.
      integer :: nreads = 0
         !! Slab-read counter (test hook: a STATIC field is read exactly once per run).

      ! --- multi-file absolute-date time axis ---
      logical :: multifile = .false.
         !! `.true.` for a field registered via `register_2d_filelist`: `t_axis` is absolute
         !! seconds since that call's `start_date`, concatenated across `nfiles` files, and reads
         !! route through `file_ncid(:)`/`file_varid(:)` (picked per record by
         !! `file_rec_start(:)`/`file_nrec(:)`) instead of the single `ncid`/`varid` above.
      integer :: nfiles = 0
      integer, allocatable :: file_ncid(:), file_varid(:)
      integer, allocatable :: file_nrec(:)
         !! Record count owned by each file.
      integer, allocatable :: file_rec_start(:)
         !! 1-based global-record index of each file's first record (its offset into `t_axis`).
      logical :: ryf_enabled = .false.
         !! Repeat-year forcing: the query time is folded into
         !! `[ryf_start_t, ryf_start_t + cycle_period)` by `calendar_ryf_wrap_time` before the
         !! (then ordinary) CYCLIC bracket search; `time_mode`/`cycle_period` are set to
         !! `DATA_TIME_CYCLIC`/the RYF period at registration, so the window's wrap seam
         !! interpolates through the same machinery as a plain climatology.
      real(dp) :: ryf_start_t = 0.0_dp
      logical :: clim_cal = .false.
         !! Calendar-year cyclic mode (`clim_start_date` given at registration): the query time is
         !! mapped through `calendar_clim365_time` against `clim_epoch` before the cyclic search.
      type(date_t) :: clim_epoch
         !! Date of model time `t = 0` in calendar-year cyclic mode.
   end type data_input_field_t

   type :: ocean_data_input_t
      logical :: is_init = .false.
      logical :: verbose = .false.
      integer :: nfields = 0
      integer :: nfields_max = 0
      type(data_input_field_t), allocatable :: fields(:)
   contains
      procedure, non_overridable :: init => ocean_data_input_init
      procedure, non_overridable :: destroy => ocean_data_input_destroy
      procedure, non_overridable :: enter_data => ocean_data_input_enter_data
      procedure, non_overridable :: exit_data => ocean_data_input_exit_data
      procedure, non_overridable :: bytes => ocean_data_input_bytes
   end type ocean_data_input_t

   ! Module-level host read-scratch, allocated at registration time only (no per-step allocate
   ! on `-stdpar=gpu`); it never touches the device, so it carries no `!$acc` directives.
   real(wp), allocatable :: data_input_ws(:, :, :)

contains

   ! ======================================================================
   ! Pure, independently-testable helpers
   ! ======================================================================

   pure subroutine data_input_locate(t_axis, nt, mode, cycle_period, t, n0, n1, w, out_of_range)
      !! Bracket search + blend weight for a query time `t` (already in file-time units/offset;
      !! the caller applies `t_offset`/`t_scale`).  `nt == 1` is degenerate: always returns
      !! `n0 = n1 = 1`, `w = 0`, never out of range.
      integer, intent(in) :: nt, mode
      real(dp), intent(in) :: t_axis(nt)
      real(dp), intent(in) :: cycle_period, t
      integer, intent(out) :: n0, n1
      real(wp), intent(out) :: w
      logical, intent(out) :: out_of_range

      integer :: k
      real(dp) :: t_eff, gap

      out_of_range = .false.

      if (nt <= 1) then
         n0 = 1
         n1 = 1
         w = 0.0_wp
         return
      end if

      if (mode == DATA_TIME_CYCLIC) then
         t_eff = t_axis(1) + modulo(t - t_axis(1), cycle_period)
         if (t_eff >= t_axis(nt)) then
            ! The seam bracket (nt, 1).  Gap is NOT the mean record spacing but the wrap distance
            ! from the last record to the first record of the NEXT cycle.
            n0 = nt
            n1 = 1
            gap = (t_axis(1) + cycle_period) - t_axis(nt)
            if (gap > 0.0_wp) then
               w = (t_eff - t_axis(nt))/gap
            else
               w = 0.0_wp
            end if
         else
            n0 = 1
            do k = 1, nt - 1
               if (t_eff >= t_axis(k) .and. t_eff < t_axis(k + 1)) then
                  n0 = k
                  exit
               end if
            end do
            n1 = n0 + 1
            w = (t_eff - t_axis(n0))/(t_axis(n1) - t_axis(n0))
         end if
      else
         ! DATA_TIME_LINEAR (STATIC never reaches here: the caller returns first).
         if (t < t_axis(1)) then
            n0 = 1
            n1 = 1
            w = 0.0_wp
            out_of_range = .true.
         else if (t > t_axis(nt)) then
            n0 = nt
            n1 = nt
            w = 0.0_wp
            out_of_range = .true.
         else if (t >= t_axis(nt)) then
            n0 = nt
            n1 = nt
            w = 0.0_wp
         else
            n0 = 1
            do k = 1, nt - 1
               if (t >= t_axis(k) .and. t < t_axis(k + 1)) then
                  n0 = k
                  exit
               end if
            end do
            n1 = n0 + 1
            w = (t - t_axis(n0))/(t_axis(n1) - t_axis(n0))
         end if
      end if
   end subroutine data_input_locate

   pure subroutine data_input_time_scale_from_units(units, scale, ok)
      !! CF `units` attribute ("seconds since ...", "hours since ...", ...) -> a multiplier
      !! converting the raw file time axis to seconds.  Only the leading unit word matters (no
      !! calendar, no reference date).  `ok = .false.` for an unrecognised leading word; the
      !! caller decides the fallback.
      character(len=*), intent(in) :: units
      real(dp), intent(out) :: scale
      logical, intent(out) :: ok

      character(len=:), allocatable :: u

      u = to_lower(adjustl(units))
      ok = .true.
      if (index(u, "second") == 1 .or. index(u, "sec") == 1) then
         scale = 1.0_dp
      else if (index(u, "minute") == 1 .or. index(u, "min") == 1) then
         scale = 60.0_dp
      else if (index(u, "hour") == 1) then
         scale = 3600.0_dp
      else if (index(u, "day") == 1) then
         scale = 86400.0_dp
      else
         scale = 1.0_dp
         ok = .false.
      end if
   end subroutine data_input_time_scale_from_units

   pure logical function data_input_time_mode_is_implemented(tag) result(ok)
      !! `.true.` iff `tag` (case-insensitive) names a shipped time mode; drives the fail-loud
      !! dispatch in `data_input_time_mode_from_string` (house idiom, see
      !! `lateral_closure_is_implemented`).
      character(len=*), intent(in) :: tag
      select case (to_lower(trim(tag)))
      case ("linear", "cyclic", "static")
         ok = .true.
      case default
         ok = .false.
      end select
   end function data_input_time_mode_is_implemented

   function data_input_time_mode_from_string(tag) result(mode)
      !! Translate an input/registration-time string into a `DATA_TIME_*` code.  Fail-loud on
      !! anything not covered by `data_input_time_mode_is_implemented`: an unrecognised tag never
      !! falls back to a default mode.
      character(len=*), intent(in) :: tag
      integer :: mode
      select case (to_lower(trim(tag)))
      case ("linear")
         mode = DATA_TIME_LINEAR
      case ("cyclic")
         mode = DATA_TIME_CYCLIC
      case ("static")
         mode = DATA_TIME_STATIC
      case default
         call logger%error("ocean_data_input: unimplemented time_mode '"//trim(tag)// &
                           "' (implemented: linear, cyclic, static)")
         error stop "ocean_data_input: unimplemented time_mode"
      end select
   end function data_input_time_mode_from_string

   pure subroutine data_input_oor_from_iaf(tag, oor, ok)
      !! IAF out-of-range taxonomy (OM3 taxmode naming) mapped onto the `DATA_OOR_*` codes:
      !! `"limit"` aborts outside the concatenated axis (taxmode LIMIT, the interannual states'
      !! policy); `"extend"` clamps at either end (taxmode EXTEND, the interannual fluxes'
      !! policy).  `ok = .false.` on anything else; `oor` then defaults to `DATA_OOR_ERROR`.
      character(len=*), intent(in) :: tag
      integer, intent(out) :: oor
      logical, intent(out) :: ok
      ok = .true.
      select case (to_lower(trim(tag)))
      case ("limit")
         oor = DATA_OOR_ERROR
      case ("extend")
         oor = DATA_OOR_CLAMP
      case default
         oor = DATA_OOR_ERROR
         ok = .false.
      end select
   end subroutine data_input_oor_from_iaf

   pure subroutine data_input_axis_append(axis, n, new_vals, nnew)
      !! Grow the concatenated multi-file time axis by one file's records (already absolute
      !! seconds since `start_date`).  Uses automatic reallocation on assignment, legal in `pure`.
      real(dp), allocatable, intent(inout) :: axis(:)
      integer, intent(inout) :: n
      integer, intent(in) :: nnew
      real(dp), intent(in) :: new_vals(nnew)
      if (.not. allocated(axis)) then
         axis = new_vals
      else
         axis = [axis, new_vals]
      end if
      n = n + nnew
   end subroutine data_input_axis_append

   pure subroutine data_input_locate_file(fld, global_rec, ifile, local_rec)
      !! Which file (and which record within it) owns global record index `global_rec` of a
      !! `multifile` field's concatenated axis.  `nfiles` is small, so a linear scan is enough.
      type(data_input_field_t), intent(in) :: fld
      integer, intent(in) :: global_rec
      integer, intent(out) :: ifile, local_rec
      integer :: k
      ifile = fld%nfiles
      do k = 1, fld%nfiles
         if (global_rec < fld%file_rec_start(k) + fld%file_nrec(k)) then
            ifile = k
            exit
         end if
      end do
      local_rec = global_rec - fld%file_rec_start(ifile) + 1
   end subroutine data_input_locate_file

   pure logical function dims_geometry_ok(nd, expect_nd, d_horiz1, d_horiz2, &
                                          expect1, expect2) result(ok)
      !! Low-level geometry check used inline by `register_common`: `.true.` iff the variable has
      !! the expected rank and its two validated-length dims are each at least as long as required
      !! (decomposition-safe: a subdomain slab only needs `offset+extent` to fit).  Never aborts.
      integer, intent(in) :: nd, expect_nd, d_horiz1, d_horiz2, expect1, expect2
      ok = (nd == expect_nd) .and. (d_horiz1 >= expect1) .and. (d_horiz2 >= expect2)
   end function dims_geometry_ok

   function data_input_dims_ok(filename, var, nx_phys, ny_phys, is_3d, nz_src) result(ok)
      !! Self-contained, non-erroring dimension validator: the single-rank
      !! (`i_offset_global = j_offset_global = 0`) testable twin of `register_common`'s inline
      !! checks; mirrors `zinit_dims_ok`.  Opens `filename`, inspects `var`'s rank and lengths, and
      !! returns `.false.` on any mismatch, missing variable or I/O error; NEVER aborts, so tests
      !! can probe the false branch.
      use netcdf, only: nf90_open, nf90_close, nf90_nowrite
      character(len=*), intent(in) :: filename, var
      integer, intent(in) :: nx_phys, ny_phys
      logical, intent(in) :: is_3d
      integer, intent(in), optional :: nz_src
      logical :: ok

      integer :: ncid, varid, ierr, var_ndims, expect_nd
      integer :: var_dimids(4)
      integer :: d1, d2, d3

      ok = .false.
      ierr = nf90_open(trim(filename), nf90_nowrite, ncid)
      if (ierr /= nf90_noerr) return

      expect_nd = merge(4, 3, is_3d)
      ierr = nf90_inq_varid(ncid, trim(var), varid)
      if (ierr == nf90_noerr) then
         ierr = nf90_inquire_variable(ncid, varid, ndims=var_ndims, &
                                      dimids=var_dimids(1:expect_nd))
      end if
      if (ierr == nf90_noerr .and. var_ndims /= expect_nd) ierr = -1
      if (ierr == nf90_noerr) ierr = nf90_inquire_dimension(ncid, var_dimids(1), len=d1)
      if (ierr == nf90_noerr) ierr = nf90_inquire_dimension(ncid, var_dimids(2), len=d2)
      if (is_3d .and. ierr == nf90_noerr) then
         ierr = nf90_inquire_dimension(ncid, var_dimids(3), len=d3)
      end if

      if (ierr == nf90_noerr) then
         ok = (d1 >= nx_phys) .and. (d2 >= ny_phys)
         if (is_3d .and. present(nz_src)) ok = ok .and. (d3 == nz_src)
      end if

      ierr = nf90_close(ncid)
   end function data_input_dims_ok

   ! ======================================================================
   ! Blend kernels: pure, explicit-shape, integer dims declared first (decl-order), one
   ! `do concurrent` each.  Called ONLY from the outer-shim `update_2d/_3d` with plain arrays
   ! pulled out of the registry; never pass `this%fields(id)%f0` etc. into a kernel body.
   ! ======================================================================

   pure subroutine data_input_blend_2d_impl(nxs, nys, dn1, dn2, i0, j0, f0, f1, w, dest)
      integer, intent(in) :: nxs, nys, dn1, dn2, i0, j0
      real(wp), intent(in) :: f0(nxs, nys), f1(nxs, nys)
      real(wp), intent(in) :: w
      real(wp), intent(inout) :: dest(dn1, dn2)
      integer :: i, j
      do concurrent(j=1:nys, i=1:nxs)
         dest(i0 + i - 1, j0 + j - 1) = (1.0_wp - w)*f0(i, j) + w*f1(i, j)
      end do
   end subroutine data_input_blend_2d_impl

   pure subroutine data_input_blend_3d_impl(nxs, nys, nzs, dn1, dn2, dn3, i0, j0, f0, f1, w, dest)
      integer, intent(in) :: nxs, nys, nzs, dn1, dn2, dn3, i0, j0
      real(wp), intent(in) :: f0(nxs, nys, nzs), f1(nxs, nys, nzs)
      real(wp), intent(in) :: w
      real(wp), intent(inout) :: dest(dn1, dn2, dn3)
      integer :: i, j, k
      do concurrent(k=1:nzs, j=1:nys, i=1:nxs)
         dest(i0 + i - 1, j0 + j - 1, k) = (1.0_wp - w)*f0(i, j, k) + w*f1(i, j, k)
      end do
   end subroutine data_input_blend_3d_impl

   ! ======================================================================
   ! Lifecycle
   ! ======================================================================

   subroutine ocean_data_input_init(this, cfg)
      !! Allocate the field registry.  `cfg` is optional so `ocean_state_init` (called by many
      !! tests with no `config_t`) builds a default-sized (16 slots, quiet) reader;
      !! `ocean_state_init_from_config` re-calls this with the real `cfg%ocean%data`, which is
      !! safe because nothing is registered between the two calls.
      class(ocean_data_input_t), intent(inout) :: this
      type(ocean_data_config_t), intent(in), optional :: cfg
      integer :: max_fields
      logical :: verbose

      max_fields = 16
      verbose = .false.
      if (present(cfg)) then
         max_fields = cfg%max_fields
         verbose = cfg%verbose
      end if

      call this%destroy()
      allocate (this%fields(max(max_fields, 1)))
      this%nfields = 0
      this%nfields_max = max_fields
      this%verbose = verbose
      this%is_init = .true.
   end subroutine ocean_data_input_init

   subroutine ocean_data_input_destroy(this)
      class(ocean_data_input_t), intent(inout) :: this
      integer :: i
      if (allocated(this%fields)) then
         do i = 1, this%nfields
            if (this%fields(i)%ncid >= 0) call nc_close(this%fields(i)%ncid)
            if (this%fields(i)%multifile) call filelist_close_partial(this%fields(i), &
                                                                      this%fields(i)%nfiles)
         end do
         deallocate (this%fields)
      end if
      this%nfields = 0
      this%nfields_max = 0
      this%is_init = .false.
      call data_input_workspace_cleanup()
   end subroutine ocean_data_input_destroy

   subroutine ocean_data_input_enter_data(this)
      !! Type-bound wrapper; delegates to the non-polymorphic impl (AMD libomptarget
      !! cross-slot-overlap fix, see `rdb_ocean_surface_stress.F90`).
      class(ocean_data_input_t), intent(inout) :: this
      select type (this)
      type is (ocean_data_input_t)
         call ocean_data_input_enter_data_impl(this)
      end select
   end subroutine ocean_data_input_enter_data

   subroutine ocean_data_input_enter_data_impl(this)
      type(ocean_data_input_t), intent(inout) :: this
      integer :: i
      if (.not. this%is_init) return
      do i = 1, this%nfields
         if (.not. allocated(this%fields(i)%f0)) cycle
         !$acc enter data copyin(this%fields(i)%f0, this%fields(i)%f1)
         ! Create-mapped arrays do NOT carry the host values read at registration: push them.
         !$acc update device(this%fields(i)%f0, this%fields(i)%f1)
      end do
   end subroutine ocean_data_input_enter_data_impl

   subroutine ocean_data_input_exit_data(this)
      class(ocean_data_input_t), intent(inout) :: this
      select type (this)
      type is (ocean_data_input_t)
         call ocean_data_input_exit_data_impl(this)
      end select
   end subroutine ocean_data_input_exit_data

   subroutine ocean_data_input_exit_data_impl(this)
      type(ocean_data_input_t), intent(inout) :: this
      integer :: i
      if (.not. this%is_init) return
      do i = 1, this%nfields
         if (.not. allocated(this%fields(i)%f0)) cycle
         !$acc exit data delete(this%fields(i)%f0, this%fields(i)%f1)
      end do
   end subroutine ocean_data_input_exit_data_impl

   pure function ocean_data_input_bytes(this) result(nbytes)
      !! Counted allocatable footprint (0 when unallocated): every registered field's `f0`/`f1`
      !! (`t_axis` is small and excluded; device-resident footprint only).
      class(ocean_data_input_t), intent(in) :: this
      integer(int64) :: nbytes
      integer :: i
      nbytes = 0_int64
      if (.not. allocated(this%fields)) return
      do i = 1, this%nfields
         nbytes = nbytes + arr_bytes(this%fields(i)%f0) + arr_bytes(this%fields(i)%f1)
      end do
   end function ocean_data_input_bytes

   ! ======================================================================
   ! Registration
   ! ======================================================================

   subroutine ocean_data_input_register_2d(this, file, var, grid, dest_n1, dest_n2, &
                                           dest_i0, dest_j0, id, time_mode, cycle_period, &
                                           t_offset, t_scale, scale, add_offset, oor, &
                                           nx_extra, ny_extra, clim_start_date, clim_axis, whole_grid, ierr)
      !! Register a 2-D time-varying field `f(x, y, t)`.  Opens the file now and keeps the handle
      !! for the run.  See the module docstring for the destination-offset contract.
      !! `clim_start_date` (date of model `t = 0`, "YYYY-MM-DD[ hh:mm:ss]") selects the calendar-year cyclic
      !! mode of the module docstring (`time_mode` absent or `"cyclic"`, `cycle_period` absent).
      !! `clim_axis` gives a plain cyclic registration (`time_mode = "cyclic"`, `cycle_period` = 365 d, else refused)
      !! the same file-axis rule, with no calendar map of the query time.
      !!
      !! `nx_extra`/`ny_extra` (default 0) widen this rank's slab by that many values in x/y, for C-grid FACE
      !! fields: the trailing face is OWNED by this rank (west/south-owns-the-seam), so no exchange can supply
      !! it and it must come from the file.  A cell-centred field leaves both at 0.
      class(ocean_data_input_t), intent(inout) :: this
      character(len=*), intent(in) :: file, var
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: dest_n1, dest_n2, dest_i0, dest_j0
      integer, intent(out) :: id
      character(len=*), intent(in), optional :: time_mode
      real(dp), intent(in), optional :: cycle_period, t_offset, t_scale
      real(wp), intent(in), optional :: scale, add_offset
      integer, intent(in), optional :: oor
      integer, intent(in), optional :: nx_extra, ny_extra
      character(len=*), intent(in), optional :: clim_start_date
      logical, intent(in), optional :: clim_axis
      logical, intent(in), optional :: whole_grid
         !! `.true.`: refuse a file whose horizontal extents are not those of the global grid. A file of a larger
         !! grid is otherwise cropped to its lower-left corner in silence.
      integer, intent(out), optional :: ierr
         !! Non-zero (`OCEAN_STATUS_ERR_SETUP`/`OCEAN_STATUS_ERR_IO`) on a registry/file/dimension
         !! failure when present; absent => `error stop`.

      integer :: nxe, nye, nx_file, ny_file

      nxe = 0
      if (present(nx_extra)) nxe = nx_extra
      nye = 0
      if (present(ny_extra)) nye = ny_extra

      nx_file = 0
      ny_file = 0
      if (present(whole_grid)) then
         if (whole_grid) then
            nx_file = grid%nx_global + nxe
            ny_file = grid%ny_global + nye
         end if
      end if

      call register_common(this, file, var, .false., &
                           grid%i_offset_global + 1, grid%j_offset_global + 1, &
                           grid%nx_phys + nxe, grid%ny_phys + nye, 1, &
                           dest_i0, dest_j0, dest_n1, dest_n2, 1, &
                           time_mode, cycle_period, t_offset, t_scale, scale, add_offset, oor, id, &
                           clim_start_date=clim_start_date, clim_axis=clim_axis, nx_file=nx_file, ny_file=ny_file, ierr=ierr)
   end subroutine ocean_data_input_register_2d

   subroutine ocean_data_input_register_3d(this, file, var, grid, nz_src, dest_n1, dest_n2, &
                                           dest_n3, dest_i0, dest_j0, id, time_mode, &
                                           cycle_period, t_offset, t_scale, scale, add_offset, oor, &
                                           ierr)
      !! Register a 3-D time-varying field `f(x, y, z, t)`.  `nz_src` is the source z-level count
      !! (the consumer's concern: the reader validates it against the file's z dim and does NOT
      !! flip or remap k).
      class(ocean_data_input_t), intent(inout) :: this
      character(len=*), intent(in) :: file, var
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: nz_src, dest_n1, dest_n2, dest_n3, dest_i0, dest_j0
      integer, intent(out) :: id
      character(len=*), intent(in), optional :: time_mode
      real(dp), intent(in), optional :: cycle_period, t_offset, t_scale
      real(wp), intent(in), optional :: scale, add_offset
      integer, intent(in), optional :: oor
      integer, intent(out), optional :: ierr

      call register_common(this, file, var, .true., &
                           grid%i_offset_global + 1, grid%j_offset_global + 1, &
                           grid%nx_phys, grid%ny_phys, nz_src, &
                           dest_i0, dest_j0, dest_n1, dest_n2, dest_n3, &
                           time_mode, cycle_period, t_offset, t_scale, scale, add_offset, oor, id, &
                           ierr=ierr)
   end subroutine ocean_data_input_register_3d

   subroutine ocean_data_input_register_segment_2d(this, file, var, grid, edge, &
                                                   dest_n1, dest_n2, id, time_mode, &
                                                   cycle_period, t_offset, t_scale, &
                                                   scale, add_offset, oor, whole_line, start_date, ierr)
      !! Register a 2-D OBC-segment field.  The degenerate horizontal axis (x for west/east, y for
      !! south/north) reads as `start=1, count=1`; the along-edge axis slices from the global
      !! index range as `register_2d` does.  `dest_i0`/`dest_j0` are implied by `edge`
      !! (degenerate axis -> 1; along-edge axis -> `grid%nghost + 1`), not arguments.
      !! `whole_line`: the slab is the whole edge of the global grid on every rank that registers it, landing at
      !! 1, and the file must have exactly that length. `start_date` dates the axis, see `register_common`.
      class(ocean_data_input_t), intent(inout) :: this
      character(len=*), intent(in) :: file, var
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: edge, dest_n1, dest_n2
      integer, intent(out) :: id
      character(len=*), intent(in), optional :: time_mode
      real(dp), intent(in), optional :: cycle_period, t_offset, t_scale
      real(wp), intent(in), optional :: scale, add_offset
      integer, intent(in), optional :: oor
      logical, intent(in), optional :: whole_line
      character(len=*), intent(in), optional :: start_date
      integer, intent(out), optional :: ierr

      integer :: i0, j0, nx, ny, di0, dj0, nx_file, ny_file

      call segment_geometry(grid, edge, i0, j0, nx, ny, di0, dj0, ierr=ierr)
      if (present(ierr)) then
         if (ierr /= OCEAN_STATUS_OK) return
      end if
      call whole_line_geometry(grid, edge, whole_line, i0, j0, nx, ny, di0, dj0, nx_file, ny_file)
      call register_common(this, file, var, .false., i0, j0, nx, ny, 1, &
                           di0, dj0, dest_n1, dest_n2, 1, &
                           time_mode, cycle_period, t_offset, t_scale, scale, add_offset, oor, id, &
                           edge=edge, nx_file=nx_file, ny_file=ny_file, start_date=start_date, ierr=ierr)
   end subroutine ocean_data_input_register_segment_2d

   subroutine ocean_data_input_register_segment_3d(this, file, var, grid, edge, nz_src, &
                                                   dest_n1, dest_n2, dest_n3, id, time_mode, &
                                                   cycle_period, t_offset, t_scale, &
                                                   scale, add_offset, oor, whole_line, start_date, ierr)
      !! 3-D twin of `register_segment_2d`.
      class(ocean_data_input_t), intent(inout) :: this
      character(len=*), intent(in) :: file, var
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: edge, nz_src, dest_n1, dest_n2, dest_n3
      integer, intent(out) :: id
      character(len=*), intent(in), optional :: time_mode
      real(dp), intent(in), optional :: cycle_period, t_offset, t_scale
      real(wp), intent(in), optional :: scale, add_offset
      integer, intent(in), optional :: oor
      logical, intent(in), optional :: whole_line
      character(len=*), intent(in), optional :: start_date
      integer, intent(out), optional :: ierr

      integer :: i0, j0, nx, ny, di0, dj0, nx_file, ny_file

      call segment_geometry(grid, edge, i0, j0, nx, ny, di0, dj0, ierr=ierr)
      if (present(ierr)) then
         if (ierr /= OCEAN_STATUS_OK) return
      end if
      call whole_line_geometry(grid, edge, whole_line, i0, j0, nx, ny, di0, dj0, nx_file, ny_file)
      call register_common(this, file, var, .true., i0, j0, nx, ny, nz_src, &
                           di0, dj0, dest_n1, dest_n2, dest_n3, &
                           time_mode, cycle_period, t_offset, t_scale, scale, add_offset, oor, id, &
                           edge=edge, nx_file=nx_file, ny_file=ny_file, start_date=start_date, ierr=ierr)
   end subroutine ocean_data_input_register_segment_3d

   pure subroutine whole_line_geometry(grid, edge, whole_line, i0, j0, nx, ny, di0, dj0, nx_file, ny_file)
      !! Replace the slab of `segment_geometry` by the whole edge of the global grid under `whole_line`, which the
      !! file must then match exactly (`nx_file`, `ny_file`; 0: not checked).
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: edge
      logical, intent(in), optional :: whole_line
      integer, intent(inout) :: i0, j0, nx, ny, di0, dj0
      integer, intent(out) :: nx_file, ny_file

      nx_file = 0
      ny_file = 0
      if (.not. present(whole_line)) return
      if (.not. whole_line) return
      i0 = 1
      j0 = 1
      if (edge == DATA_EDGE_SOUTH .or. edge == DATA_EDGE_NORTH) nx = grid%nx_global
      if (edge == DATA_EDGE_WEST .or. edge == DATA_EDGE_EAST) ny = grid%ny_global
      di0 = 1
      dj0 = 1
      nx_file = nx
      ny_file = ny
   end subroutine whole_line_geometry

   subroutine ocean_data_input_register_2d_filelist(this, files, var, grid, dest_n1, dest_n2, &
                                                    dest_i0, dest_j0, start_date, id, &
                                                    oor_mode, time_mode, ryf_start_date, &
                                                    ryf_period_days, scale, add_offset, &
                                                    t_offset, win_i0, win_j0, win_nx, win_ny, &
                                                    hold, quiet_clamp, ierr)
      !! Register a 2-D time-varying field from an ORDERED LIST of files sharing one variable name
      !! (`tools/jra_filelist.py`). One absolute time axis spans every file: each file's CF `units`
      !! reference date (REQUIRED) goes through `rdb_calendar` to seconds since `start_date`.
      !!
      !! `oor_mode` (`"limit"`/`"extend"`) maps to `DATA_OOR_ERROR`/`_CLAMP`.
      !! `time_mode="repeat_year"` wraps the query time into `[ryf_start_date, +ryf_period_days)`,
      !! so `ryf_start_date` must be the date of the first file's first record, to within one record
      !! (interval means are stamped mid-interval): refused otherwise. `win_*` (all or none)
      !! override the read hyperslab. `hold` freezes the field at record `n0`; `quiet_clamp`
      !! silences the extend warning.
      class(ocean_data_input_t), intent(inout) :: this
      character(len=*), intent(in) :: files(:)
      character(len=*), intent(in) :: var
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: dest_n1, dest_n2, dest_i0, dest_j0
      character(len=*), intent(in) :: start_date
      integer, intent(out) :: id
      character(len=*), intent(in), optional :: oor_mode
      character(len=*), intent(in), optional :: time_mode
      character(len=*), intent(in), optional :: ryf_start_date
      real(wp), intent(in), optional :: ryf_period_days
      real(dp), intent(in), optional :: t_offset
      real(wp), intent(in), optional :: scale, add_offset
      integer, intent(in), optional :: win_i0, win_j0, win_nx, win_ny
      logical, intent(in), optional :: hold, quiet_clamp
      integer, intent(out), optional :: ierr

      type(date_t) :: epoch_date, file_epoch, file_date, ryf_date
      integer :: nfiles, ifile, ncid, varid, var_ndims
      integer :: var_dimids(4)
      integer :: d1, d2, dt, tvarid, tdimid, status, local_ierr, k, cum, oor_code
      real(dp) :: t_scale_eff, ryf_start_t, rec_spacing
      character(len=:), allocatable :: units_str
      logical :: units_ok, date_ok, is_ryf
      real(dp), allocatable :: raw_axis(:), abs_axis(:)

      if (present(ierr)) ierr = OCEAN_STATUS_OK

      nfiles = size(files)
      if (nfiles < 1) then
         call fail("ocean_data_input: register_2d_filelist needs at least one file", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if
      if (this%nfields >= this%nfields_max) then
         call fail("ocean_data_input: registry full (max_fields = "// &
                   to_string(this%nfields_max)//"); raise [ocean.data] max_fields", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if

      call parse_date(start_date, epoch_date, date_ok)
      if (.not. date_ok) then
         call fail("ocean_data_input: bad start_date '"//trim(start_date)// &
                   "' (want 'YYYY-MM-DD' or 'YYYY-MM-DD hh:mm:ss')", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if

      oor_code = DATA_OOR_ERROR
      if (present(oor_mode)) then
         call data_input_oor_from_iaf(oor_mode, oor_code, date_ok)
         if (.not. date_ok) then
            call fail("ocean_data_input: unknown oor_mode '"//trim(oor_mode)// &
                      "' (expected 'limit' or 'extend')", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
      end if

      is_ryf = .false.
      if (present(time_mode)) then
         if (to_lower(trim(time_mode)) == "repeat_year") then
            is_ryf = .true.
         else if (to_lower(trim(time_mode)) /= "interannual") then
            call fail("ocean_data_input: unknown time_mode '"//trim(time_mode)// &
                      "' (expected 'interannual' or 'repeat_year')", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
      end if
      if (is_ryf .and. (.not. present(ryf_start_date) .or. .not. present(ryf_period_days))) then
         call fail("ocean_data_input: time_mode='repeat_year' requires "// &
                   "ryf_start_date + ryf_period_days", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if

      if (present(win_i0) .or. present(win_j0) .or. present(win_nx) .or. present(win_ny)) then
         if (.not. (present(win_i0) .and. present(win_j0) .and. &
                    present(win_nx) .and. present(win_ny))) then
            call fail("ocean_data_input: register_2d_filelist win_i0/win_j0/win_nx/win_ny "// &
                      "must be given all four together, or not at all", &
                      ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
         if (win_nx < 1 .or. win_ny < 1 .or. win_i0 < 1 .or. win_j0 < 1) then
            call fail("ocean_data_input: register_2d_filelist window must have "// &
                      "win_i0, win_j0, win_nx, win_ny >= 1 (the far edge is checked "// &
                      "against each file's dimensions at open)", &
                      ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
      end if

      id = this%nfields + 1
      associate (fld => this%fields(id))
         fld%multifile = .true.
         fld%is_3d = .false.
         fld%nz = 1
         fld%oor = oor_code
         fld%dest_i0 = dest_i0
         fld%dest_j0 = dest_j0
         fld%dest_n1 = dest_n1
         fld%dest_n2 = dest_n2
         fld%dest_n3 = 1
         fld%scale = 1.0_wp
         if (present(scale)) fld%scale = scale
         fld%add_offset = 0.0_wp
         if (present(add_offset)) fld%add_offset = add_offset
         fld%t_offset = 0.0_wp
         if (present(t_offset)) fld%t_offset = t_offset
         if (present(win_nx)) then
            fld%i0 = win_i0
            fld%j0 = win_j0
            fld%nx = win_nx
            fld%ny = win_ny
         else
            fld%i0 = grid%i_offset_global + 1
            fld%j0 = grid%j_offset_global + 1
            fld%nx = grid%nx_phys
            fld%ny = grid%ny_phys
         end if
         fld%hold = .false.
         if (present(hold)) fld%hold = hold
         if (present(quiet_clamp)) fld%oor_warned = quiet_clamp
         fld%nfiles = nfiles
         fld%nt = 0
         allocate (fld%file_ncid(nfiles), fld%file_varid(nfiles), &
                   fld%file_nrec(nfiles), fld%file_rec_start(nfiles))

         cum = 0
         do ifile = 1, nfiles
            call nc_open_read(trim(files(ifile)), ncid, ierr=local_ierr)
            if (.not. reg_io_ok(local_ierr, ierr)) then
               call filelist_close_partial(fld, ifile - 1)
               return
            end if
            call nc_check(nf90_inq_varid(ncid, trim(var), varid), &
                          "ocean_data_input: finding variable '"//trim(var)//"' in "// &
                          trim(files(ifile)), local_ierr)
            if (.not. reg_io_ok(local_ierr, ierr, ncid)) then
               call filelist_close_partial(fld, ifile - 1)
               return
            end if
            call nc_check(nf90_inquire_variable(ncid, varid, ndims=var_ndims, &
                                                dimids=var_dimids(1:3)), &
                          "ocean_data_input: querying variable '"//trim(var)//"'", local_ierr)
            if (.not. reg_io_ok(local_ierr, ierr, ncid)) then
               call filelist_close_partial(fld, ifile - 1)
               return
            end if
            if (var_ndims /= 3) then
               call nc_close(ncid)
               call filelist_close_partial(fld, ifile - 1)
               call fail("ocean_data_input: '"//trim(var)//"' in "//trim(files(ifile))// &
                         " has "//to_string(var_ndims)//" dims; expected 3 (x,y,t) — "// &
                         "register_2d_filelist is 2-D only", ierr, OCEAN_STATUS_ERR_IO)
               return
            end if
            call nc_check(nf90_inquire_dimension(ncid, var_dimids(1), len=d1), &
                          "ocean_data_input: dim 1", local_ierr)
            if (.not. reg_io_ok(local_ierr, ierr, ncid)) then
               call filelist_close_partial(fld, ifile - 1)
               return
            end if
            call nc_check(nf90_inquire_dimension(ncid, var_dimids(2), len=d2), &
                          "ocean_data_input: dim 2", local_ierr)
            if (.not. reg_io_ok(local_ierr, ierr, ncid)) then
               call filelist_close_partial(fld, ifile - 1)
               return
            end if
            if (.not. dims_geometry_ok(var_ndims, 3, d1, d2, fld%i0 + fld%nx - 1, fld%j0 + fld%ny - 1)) then
               call nc_close(ncid)
               call filelist_close_partial(fld, ifile - 1)
               call fail("ocean_data_input: '"//trim(var)//"' in "//trim(files(ifile))// &
                         " horizontal dims too small for this rank's slab", ierr, OCEAN_STATUS_ERR_IO)
               return
            end if
            call nc_check(nf90_inquire_dimension(ncid, var_dimids(3), len=dt), &
                          "ocean_data_input: dim 3 (t)", local_ierr)
            if (.not. reg_io_ok(local_ierr, ierr, ncid)) then
               call filelist_close_partial(fld, ifile - 1)
               return
            end if
            if (dt < 1) then
               call nc_close(ncid)
               call filelist_close_partial(fld, ifile - 1)
               call fail("ocean_data_input: '"//trim(var)//"' in "//trim(files(ifile))// &
                         " has no time records", ierr, OCEAN_STATUS_ERR_IO)
               return
            end if

            tdimid = var_dimids(3)
            call resolve_time_var(ncid, tdimid, tvarid, status)
            if (status /= nf90_noerr) then
               call nc_close(ncid)
               call filelist_close_partial(fld, ifile - 1)
               call fail("ocean_data_input: no time coordinate variable found for '"// &
                         trim(var)//"' in "//trim(files(ifile)), ierr, OCEAN_STATUS_ERR_IO)
               return
            end if

            call nc_get_att_text(ncid, tvarid, "units", units_str, units_ok)
            if (.not. units_ok) then
               call nc_close(ncid)
               call filelist_close_partial(fld, ifile - 1)
               call fail("ocean_data_input: '"//trim(files(ifile))//"' has no CF time "// &
                         "'units' attribute — register_2d_filelist requires one "// &
                         "(absolute-date axis)", ierr, OCEAN_STATUS_ERR_IO)
               return
            end if
            call parse_time_units(trim(units_str), t_scale_eff, file_epoch, units_ok)
            if (.not. units_ok) then
               call nc_close(ncid)
               call filelist_close_partial(fld, ifile - 1)
               call fail("ocean_data_input: unparsable time units '"//trim(units_str)// &
                         "' in "//trim(files(ifile)), ierr, OCEAN_STATUS_ERR_IO)
               return
            end if

            if (allocated(raw_axis)) deallocate (raw_axis)
            allocate (raw_axis(dt))
            call nc_get_time_axis(ncid, tvarid, raw_axis)

            if (allocated(abs_axis)) deallocate (abs_axis)
            allocate (abs_axis(dt))
            do k = 1, dt
               call seconds_to_date(raw_axis(k)*t_scale_eff, file_epoch, file_date)
               abs_axis(k) = date_to_seconds_since(file_date, epoch_date)
            end do
            call data_input_axis_append(fld%t_axis, fld%nt, abs_axis, dt)

            fld%file_ncid(ifile) = ncid
            fld%file_varid(ifile) = varid
            fld%file_nrec(ifile) = dt
            fld%file_rec_start(ifile) = cum + 1
            cum = cum + dt
         end do

         do k = 2, fld%nt
            if (fld%t_axis(k) <= fld%t_axis(k - 1)) then
               call filelist_close_partial(fld, nfiles)
               call fail("ocean_data_input: '"//trim(var)//"' concatenated "// &
                         "file-list time axis not monotonically increasing at "// &
                         "record "//to_string(k)//" — check file ordering", &
                         ierr, OCEAN_STATUS_ERR_IO)
               return
            end if
         end do

         if (is_ryf) then
            call parse_date(ryf_start_date, ryf_date, date_ok)
            if (.not. date_ok) then
               call filelist_close_partial(fld, nfiles)
               call fail("ocean_data_input: bad ryf_start_date '"//trim(ryf_start_date)// &
                         "'", ierr, OCEAN_STATUS_ERR_SETUP)
               return
            end if
            ryf_start_t = date_to_seconds_since(ryf_date, epoch_date)
            rec_spacing = 86400.0_wp
            if (fld%nt > 1) rec_spacing = fld%t_axis(2) - fld%t_axis(1)
            if (abs(fld%t_axis(1) - ryf_start_t) > rec_spacing) then
               call seconds_to_date(fld%t_axis(1), epoch_date, file_date)
               call filelist_close_partial(fld, nfiles)
               call fail("ocean_data_input: ryf_start_date '"//trim(ryf_start_date)//"' is not the start of '"// &
                         trim(var)//"': the first record of "//trim(files(1))//" is at "// &
                         date_to_string(file_date)//". The year would repeat out of step with the calendar. "// &
                         "Set ryf_start_date to the date of the first record", ierr, OCEAN_STATUS_ERR_SETUP)
               return
            end if
            fld%ryf_enabled = .true.
            fld%ryf_start_t = ryf_start_t
            fld%time_mode = DATA_TIME_CYCLIC
            fld%cycle_period = real(ryf_period_days, dp)*86400.0_dp
         else
            fld%time_mode = DATA_TIME_LINEAR
            fld%cycle_period = 0.0_wp
         end if

         allocate (fld%f0(fld%nx, fld%ny, 1))
         allocate (fld%f1(fld%nx, fld%ny, 1))
         fld%active = .true.
      end associate
      this%nfields = id
   end subroutine ocean_data_input_register_2d_filelist

   subroutine filelist_close_partial(fld, n_opened)
      !! Undo a `register_2d_filelist` that aborted after claiming its slot's storage: close the
      !! first `n_opened` NetCDF handles and release the slot's per-file arrays and time axis.
      !! The registry count was never incremented, so the next registration reuses the slot and
      !! must not find these arrays still allocated.
      type(data_input_field_t), intent(inout) :: fld
      integer, intent(in) :: n_opened
      integer :: k, discard_ierr
      if (allocated(fld%file_ncid)) then
         do k = 1, min(n_opened, size(fld%file_ncid))
            call nc_close(fld%file_ncid(k), ierr=discard_ierr)
         end do
      end if
      if (allocated(fld%file_ncid)) deallocate (fld%file_ncid)
      if (allocated(fld%file_varid)) deallocate (fld%file_varid)
      if (allocated(fld%file_nrec)) deallocate (fld%file_nrec)
      if (allocated(fld%file_rec_start)) deallocate (fld%file_rec_start)
      if (allocated(fld%t_axis)) deallocate (fld%t_axis)
      fld%nt = 0
      fld%nfiles = 0
      fld%multifile = .false.
   end subroutine filelist_close_partial

   subroutine segment_geometry(grid, edge, i0, j0, nx, ny, dest_i0, dest_j0, ierr)
      !! Degenerate-axis + along-edge slab geometry for an OBC-segment registration.
      !! `i0`/`j0`/`nx`/`ny` are FILE-side (start, count); `dest_i0`/`dest_j0` are where the slab
      !! lands in the consumer's staging array.
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: edge
      integer, intent(out) :: i0, j0, nx, ny, dest_i0, dest_j0
      integer, intent(out), optional :: ierr
         !! Non-zero (`OCEAN_STATUS_ERR_SETUP`) on an unrecognised `edge` tag when present; absent
         !! => `error stop`.

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      select case (edge)
      case (DATA_EDGE_WEST, DATA_EDGE_EAST)
         i0 = 1
         nx = 1
         j0 = grid%j_offset_global + 1
         ny = grid%ny_phys
         dest_i0 = 1
         dest_j0 = grid%nghost + 1
      case (DATA_EDGE_SOUTH, DATA_EDGE_NORTH)
         i0 = grid%i_offset_global + 1
         nx = grid%nx_phys
         j0 = 1
         ny = 1
         dest_i0 = grid%nghost + 1
         dest_j0 = 1
      case default
         call fail("ocean_data_input: unknown edge tag "//to_string(edge)// &
                   " (expected DATA_EDGE_WEST/EAST/SOUTH/NORTH)", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end select
   end subroutine segment_geometry

   subroutine register_common(this, file, var, is_3d, i0, j0, nx, ny, nz, &
                              dest_i0, dest_j0, dest_n1, dest_n2, dest_n3, &
                              time_mode, cycle_period, t_offset, t_scale, scale, add_offset, &
                              oor, id, edge, clim_start_date, clim_axis, nx_file, ny_file, start_date, ierr)
      !! Shared registration body for register_2d/_3d/_segment_2d/_segment_3d.
      !! `(i0, j0, nx, ny, nz)` are FILE-side start/count (already resolved by the caller: global
      !! offset slicing for the base variants, degenerate-axis geometry for the segment variants).
      class(ocean_data_input_t), intent(inout) :: this
      character(len=*), intent(in) :: file, var
      logical, intent(in) :: is_3d
      integer, intent(in) :: i0, j0, nx, ny, nz
      integer, intent(in) :: dest_i0, dest_j0, dest_n1, dest_n2, dest_n3
      character(len=*), intent(in), optional :: time_mode
      real(dp), intent(in), optional :: cycle_period, t_offset, t_scale
      real(wp), intent(in), optional :: scale, add_offset
      integer, intent(in), optional :: oor
      integer, intent(out) :: id
      integer, intent(in), optional :: edge
      character(len=*), intent(in), optional :: clim_start_date
         !! Calendar-year cyclic mode (2-D `register_2d` only; see the module docstring).
      logical, intent(in), optional :: clim_axis
         !! Read the file axis as ONE climatological year (units and calendar handling of the module docstring)
         !! without the calendar-year query map: the plain-cyclic twin of `clim_start_date`. Needs `time_mode =
         !! "cyclic"` and `cycle_period = CLIM365_YEAR_SECONDS` on a 2-D field, else the registration is refused.
      integer, intent(in), optional :: nx_file, ny_file
         !! Horizontal extents the file must have exactly; absent or 0: any that hold this rank's slab.
      character(len=*), intent(in), optional :: start_date
         !! Date of model time `t = 0` (blank: none). With it, an axis whose CF units carry a reference date is
         !! read at its own dates (proleptic Gregorian only, else refused). Otherwise the axis counts from `t = 0`.
      integer, intent(out), optional :: ierr
         !! Non-zero (`OCEAN_STATUS_ERR_SETUP`/`OCEAN_STATUS_ERR_IO`) on a registry/file/dimension
         !! failure when present; absent => `error stop`.

      integer :: ncid, varid, tvarid, tdimid, status
      integer :: var_ndims
      integer :: var_dimids(4)
      integer :: expect_nd, d1, d2, dz, dt, nt
      character(len=:), allocatable :: units_str
      logical :: units_ok
      real(dp) :: t_scale_eff
      integer :: k
      integer :: local_ierr
      logical :: clim_ok
      real(dp) :: t_lo, t_hi
      type(date_t) :: clim_epoch, file_epoch
      logical :: clim_axis_mode, have_epoch, noleap, cal_ok, dated
      real(dp) :: t_map
      integer :: shift
      character(len=:), allocatable :: cal_str, bad_msg

      if (present(ierr)) ierr = OCEAN_STATUS_OK

      ! Calendar-year cyclic mode: validate the arguments before anything is opened.
      if (present(clim_start_date)) then
         call parse_date(clim_start_date, clim_epoch, clim_ok)
         if (.not. clim_ok) then
            call fail("ocean_data_input: '"//trim(var)//"' clim_start_date '"//trim(clim_start_date)// &
                      "' is not a YYYY-MM-DD[ hh:mm:ss] date", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
         if (is_3d) then
            call fail("ocean_data_input: '"//trim(var)//"' clim_start_date is a 2-D registration option", &
                      ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if
         if (present(time_mode)) then
            if (data_input_time_mode_from_string(time_mode) /= DATA_TIME_CYCLIC) then
               call fail("ocean_data_input: '"//trim(var)//"' clim_start_date needs time_mode = 'cyclic'", &
                         ierr, OCEAN_STATUS_ERR_SETUP)
               return
            end if
         end if
         if (present(cycle_period)) then
            if (cycle_period /= CLIM365_YEAR_SECONDS) then
               call fail("ocean_data_input: '"//trim(var)//"' clim_start_date fixes the cycle period at 365 days", &
                         ierr, OCEAN_STATUS_ERR_SETUP)
               return
            end if
         end if
      end if

      if (present(clim_axis)) then
         if (clim_axis) then
            ! The axis is folded onto ONE 365-day year: a linear search, or a cyclic one with another period, would
            ! read the folded axis wrongly (a negative bracket gap, weight 0) with no message.
            clim_ok = .not. is_3d .and. present(time_mode) .and. present(cycle_period)
            if (clim_ok) then
               clim_ok = data_input_time_mode_from_string(time_mode) == DATA_TIME_CYCLIC .and. &
                         cycle_period == CLIM365_YEAR_SECONDS
            end if
            if (.not. clim_ok) then
               call fail("ocean_data_input: '"//trim(var)//"' clim_axis is a 2-D option of a cyclic registration "// &
                         "with the 365-day period (time_mode = 'cyclic', cycle_period = 31536000 s)", &
                         ierr, OCEAN_STATUS_ERR_SETUP)
               return
            end if
         end if
      end if

      if (this%nfields >= this%nfields_max) then
         call fail("ocean_data_input: registry full (max_fields = "// &
                   to_string(this%nfields_max)//"); raise [ocean.data] max_fields", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if

      call nc_open_read(trim(file), ncid, ierr=local_ierr)
      if (.not. reg_io_ok(local_ierr, ierr)) return
      call nc_check(nf90_inq_varid(ncid, trim(var), varid), &
                    "ocean_data_input: finding variable '"//trim(var)//"' in "//trim(file), local_ierr)
      if (.not. reg_io_ok(local_ierr, ierr, ncid)) return
      call nc_check(nf90_inquire_variable(ncid, varid, ndims=var_ndims, &
                                          dimids=var_dimids(1:merge(4, 3, is_3d))), &
                    "ocean_data_input: querying variable '"//trim(var)//"'", local_ierr)
      if (.not. reg_io_ok(local_ierr, ierr, ncid)) return

      expect_nd = merge(4, 3, is_3d)
      if (var_ndims /= expect_nd) then
         call nc_close(ncid)
         call fail("ocean_data_input: '"//trim(var)//"' in "//trim(file)// &
                   " has "//to_string(var_ndims)//" dims; expected "// &
                   to_string(expect_nd)//" (x,y[,z],t) — Fortran storage order required, "// &
                   "no in-core transpose (regrid/reorder the file)", ierr, OCEAN_STATUS_ERR_IO)
         return
      end if

      call nc_check(nf90_inquire_dimension(ncid, var_dimids(1), len=d1), &
                    "ocean_data_input: dim 1", local_ierr)
      if (.not. reg_io_ok(local_ierr, ierr, ncid)) return
      call nc_check(nf90_inquire_dimension(ncid, var_dimids(2), len=d2), &
                    "ocean_data_input: dim 2", local_ierr)
      if (.not. reg_io_ok(local_ierr, ierr, ncid)) return
      if (is_3d) then
         call nc_check(nf90_inquire_dimension(ncid, var_dimids(3), len=dz), &
                       "ocean_data_input: dim 3 (z)", local_ierr)
         if (.not. reg_io_ok(local_ierr, ierr, ncid)) return
         call nc_check(nf90_inquire_dimension(ncid, var_dimids(4), len=dt), &
                       "ocean_data_input: dim 4 (t)", local_ierr)
         if (.not. reg_io_ok(local_ierr, ierr, ncid)) return
      else
         dz = 1
         call nc_check(nf90_inquire_dimension(ncid, var_dimids(3), len=dt), &
                       "ocean_data_input: dim 3 (t)", local_ierr)
         if (.not. reg_io_ok(local_ierr, ierr, ncid)) return
      end if

      if (present(edge)) then
         ! Degenerate-axis fail-loud check: a registration that claims horizontal extent 1 (a
         ! segment file) must find extent 1 in the file.
         if (nx == 1 .and. d1 /= 1) then
            call nc_close(ncid)
            call fail("ocean_data_input: segment '"//trim(var)//"' edge "// &
                      to_string(edge)//" expects a degenerate x axis (extent 1); "// &
                      "file has extent "//to_string(d1), ierr, OCEAN_STATUS_ERR_IO)
            return
         end if
         if (ny == 1 .and. d2 /= 1) then
            call nc_close(ncid)
            call fail("ocean_data_input: segment '"//trim(var)//"' edge "// &
                      to_string(edge)//" expects a degenerate y axis (extent 1); "// &
                      "file has extent "//to_string(d2), ierr, OCEAN_STATUS_ERR_IO)
            return
         end if
      end if

      if (.not. dims_geometry_ok(var_ndims, expect_nd, d1, d2, i0 + nx - 1, j0 + ny - 1)) then
         call nc_close(ncid)
         call fail("ocean_data_input: '"//trim(var)//"' in "//trim(file)// &
                   " horizontal dims too small for this rank's slab: file ("// &
                   to_string(d1)//","//to_string(d2)//"), need offset+extent ("// &
                   to_string(i0 + nx - 1)//","//to_string(j0 + ny - 1)//")", ierr, OCEAN_STATUS_ERR_IO)
         return
      end if
      if (present(nx_file) .and. present(ny_file)) then
         if (nx_file > 0 .and. (d1 /= nx_file .or. d2 /= ny_file)) then
            call nc_close(ncid)
            call fail("ocean_data_input: '"//trim(var)//"' in "//trim(file)//" is "//to_string(d1)//" x "// &
                      to_string(d2)//", the model grid "//to_string(nx_file)//" x "//to_string(ny_file)// &
                      ": the file is for another grid", ierr, OCEAN_STATUS_ERR_IO)
            return
         end if
      end if
      if (is_3d .and. dz /= nz) then
         call nc_close(ncid)
         call fail("ocean_data_input: '"//trim(var)//"' in "//trim(file)// &
                   " has "//to_string(dz)//" z-levels; caller expects nz_src = "// &
                   to_string(nz), ierr, OCEAN_STATUS_ERR_IO)
         return
      end if

      nt = dt
      if (nt < 1) then
         call nc_close(ncid)
         call fail("ocean_data_input: '"//trim(var)//"' in "//trim(file)//" has no time records", &
                   ierr, OCEAN_STATUS_ERR_IO)
         return
      end if

      ! Time axis: the time DIMENSION and its coordinate VARIABLE share the CF name by convention;
      ! try that, then fall back to "time".
      tdimid = var_dimids(expect_nd)
      call resolve_time_var(ncid, tdimid, tvarid, status)
      if (status /= nf90_noerr) then
         call nc_close(ncid)
         call fail("ocean_data_input: no time coordinate variable found for '"// &
                   trim(var)//"' in "//trim(file), ierr, OCEAN_STATUS_ERR_IO)
         return
      end if

      id = this%nfields + 1
      this%nfields = id
      associate (fld => this%fields(id))
         fld%active = .true.
         fld%ncid = ncid
         fld%varid = varid
         fld%is_3d = is_3d
         fld%nx = nx
         fld%ny = ny
         fld%nz = merge(nz, 1, is_3d)
         fld%i0 = i0
         fld%j0 = j0
         fld%dest_i0 = dest_i0
         fld%dest_j0 = dest_j0
         fld%dest_n1 = dest_n1
         fld%dest_n2 = dest_n2
         fld%dest_n3 = dest_n3
         fld%nt = nt

         fld%scale = 1.0_wp
         if (present(scale)) fld%scale = scale
         fld%add_offset = 0.0_wp
         if (present(add_offset)) fld%add_offset = add_offset
         fld%t_offset = 0.0_wp
         if (present(t_offset)) fld%t_offset = t_offset
         fld%cycle_period = 0.0_wp
         if (present(cycle_period)) fld%cycle_period = cycle_period
         fld%oor = DATA_OOR_ERROR
         if (present(oor)) fld%oor = oor

         fld%time_mode = DATA_TIME_LINEAR
         if (present(time_mode)) fld%time_mode = data_input_time_mode_from_string(time_mode)
         if (present(clim_start_date)) then
            fld%time_mode = DATA_TIME_CYCLIC
            fld%cycle_period = CLIM365_YEAR_SECONDS
            fld%clim_cal = .true.
            fld%clim_epoch = clim_epoch
         end if
         if (fld%time_mode == DATA_TIME_CYCLIC .and. fld%cycle_period <= 0.0_wp) then
            fld%active = .false.
            this%nfields = this%nfields - 1
            call nc_close(ncid)
            call fail("ocean_data_input: '"//trim(var)//"' time_mode='cyclic' requires "// &
                      "cycle_period > 0", ierr, OCEAN_STATUS_ERR_SETUP)
            return
         end if

         allocate (fld%t_axis(nt))
         call nc_get_time_axis(ncid, tvarid, fld%t_axis)

         clim_chk: block
            t_scale_eff = 1.0_wp
            clim_axis_mode = fld%clim_cal
            if (present(clim_axis)) clim_axis_mode = clim_axis_mode .or. clim_axis
            have_epoch = .false.
            if (present(t_scale)) then
               t_scale_eff = t_scale
            else if (clim_axis_mode) then
               ! A climatology axis is read through its reference date, so the unit attribute is mandatory: a missing
               ! or unrecognised one (say "months since ...") would be taken as seconds and, being small, pass the
               ! range check silently.
               call nc_get_att_text(ncid, tvarid, "units", units_str, units_ok)
               if (units_ok) call parse_time_units(trim(units_str), t_scale_eff, file_epoch, units_ok)
               if (.not. units_ok) then
                  bad_msg = "needs a recognised CF time 'units' attribute (<second|minute|hour|day>s since "// &
                            "<date>) on the time axis, or an explicit t_scale"
                  exit clim_chk
               end if
               have_epoch = .true.
            else
               call nc_get_att_text(ncid, tvarid, "units", units_str, units_ok)
               dated = .false.
               if (units_ok .and. present(start_date)) dated = len_trim(start_date) > 0 .and. index(units_str, " since ") > 0
               if (units_ok) then
                  call data_input_time_scale_from_units(trim(units_str), t_scale_eff, units_ok)
               end if
               ! units_ok = .false. (absent/unrecognised attribute) keeps the seconds-default, the
               ! common case for a model-native file with no CF units attribute.
               if (dated) then
                  call parse_date(start_date, clim_epoch, cal_ok)
                  if (cal_ok) call parse_time_units(trim(units_str), t_map, file_epoch, cal_ok)
                  if (.not. cal_ok) then
                     bad_msg = "cannot be read by date: '"//trim(units_str)//"' against start_date '"//trim(start_date)// &
                               "' (<second|minute|hour|day>s since YYYY-MM-DD[ hh:mm:ss])"
                     exit clim_chk
                  end if
                  fld%t_offset = fld%t_offset + date_to_seconds_since(clim_epoch, file_epoch)
                  call nc_get_att_text(ncid, tvarid, "calendar", cal_str, cal_ok)
                  if (cal_ok) then
                     if (.not. calendar_name_is_implemented(cal_str)) then
                        bad_msg = "has calendar '"//trim(cal_str)//"'; only the Gregorian one can be read by date"
                        exit clim_chk
                     end if
                  end if
               end if
            end if
            fld%t_axis = fld%t_axis*t_scale_eff

            if (clim_axis_mode) then
               ! The climatology is ONE 365-day year (after `t_offset`). With CF units (the reference date is known)
               ! every stamp is mapped onto the 365-day year through it, wherever it lies: the model calendar's
               ! month-anchored map for a Gregorian file (`calendar_clim365_time`), a plain fold into the year for a
               ! `noleap` / `365_day` one. An axis inside [0, 365 d) is NOT taken as stamped: counted from 1 July, or
               ! from 1 January of a leap year, it would be read months or a day off. For a non-leap reference year
               ! from 1 January 00:00 the map is the identity, and a stamp it maps to itself is left untouched
               ! (bitwise). The mapped axis must then be strictly increasing once rotated to start at its earliest
               ! record (`rec_shift`), i.e. exactly one year of distinct records: two years of records, or two
               ! records on the same calendar day, are refused. An explicit `t_scale` has no reference date: the axis
               ! is used as stamped and must lie inside [0, 365 d).
               t_lo = minval(fld%t_axis) - fld%t_offset
               t_hi = maxval(fld%t_axis) - fld%t_offset
               if (have_epoch) then
                  noleap = .false.
                  call nc_get_att_text(ncid, tvarid, "calendar", cal_str, cal_ok)
                  if (cal_ok) then
                     cal_str = to_lower(trim(cal_str))
                     noleap = (cal_str == "noleap" .or. cal_str == "365_day" .or. cal_str == "no_leap")
                  end if
                  do k = 1, nt
                     if (noleap) then
                        call calendar_noleap_clim365_time(fld%t_axis(k) - fld%t_offset, file_epoch, t_map)
                     else
                        call calendar_clim365_time(fld%t_axis(k) - fld%t_offset, file_epoch, t_map)
                     end if
                     if (t_map /= fld%t_axis(k) - fld%t_offset) fld%t_axis(k) = t_map + fld%t_offset
                  end do
                  shift = minloc(fld%t_axis, 1) - 1
                  if (shift > 0) then
                     fld%t_axis = [fld%t_axis(shift + 1:nt), fld%t_axis(1:shift)]
                     fld%rec_shift = shift
                  end if
                  do k = 2, nt
                     if (fld%t_axis(k) <= fld%t_axis(k - 1)) then
                        bad_msg = "holds more than one year of records: its stamps, mapped onto the 365-day "// &
                                  "year, are not strictly increasing (record "//to_string(k)//")"
                        exit clim_chk
                     end if
                  end do
               else if (.not. (t_lo >= 0.0_wp .and. t_hi < CLIM365_YEAR_SECONDS)) then
                  bad_msg = "needs the time axis (after t_offset) inside [0, 365 d) = [0, 31536000) s "// &
                            "when t_scale is given (no reference date); it spans ["// &
                            to_string(t_lo)//", "//to_string(t_hi)//"] s"
                  exit clim_chk
               end if
            end if
         end block clim_chk
         if (allocated(bad_msg)) then
            fld%active = .false.
            fld%clim_cal = .false.
            fld%rec_shift = 0
            this%nfields = this%nfields - 1
            deallocate (fld%t_axis)
            call nc_close(ncid)
            call fail("ocean_data_input: '"//trim(var)//"' in "//trim(file)//": the time axis "//bad_msg, &
                      ierr, OCEAN_STATUS_ERR_IO)
            return
         end if

         do k = 2, nt
            if (fld%t_axis(k) <= fld%t_axis(k - 1)) then
               call logger%error("ocean_data_input: '"//trim(var)//"' time axis not "// &
                                 "monotonically increasing at record "//to_string(k)//" ("// &
                                 to_string(fld%t_axis(k))//" <= "//to_string(fld%t_axis(k - 1))//")")
               error stop "ocean_data_input: non-monotonic time axis"
            end if
         end do

         allocate (fld%f0(fld%nx, fld%ny, fld%nz))
         allocate (fld%f1(fld%nx, fld%ny, fld%nz))

         if (fld%time_mode == DATA_TIME_STATIC) then
            call data_input_read_slab_impl(fld, 1)
            fld%f1 = fld%f0
            fld%rec0 = 1
            fld%rec1 = 1
            fld%w = 0.0_wp
         end if
      end associate
   end subroutine register_common

   function reg_io_ok(local_ierr, ierr, ncid) result(ok)
      !! Translate a raw `nc_check`-style status (0 = ok) from an `nc_*` reader call in
      !! `register_common` into the caller's `ierr` contract: `.true.` on success; on failure
      !! `.false.` with `ierr = OCEAN_STATUS_ERR_IO` when `ierr` is present (closing `ncid` first,
      !! when given, so no file handle leaks), or `error stop` with a generic message when absent
      !! (the specific reason was already logged by `nc_check`/`fail`; same idiom as
      !! `rdb_bathymetry::bathy_io_ok`).
      integer, intent(in) :: local_ierr
      integer, intent(out), optional :: ierr
      integer, intent(in), optional :: ncid
      logical :: ok

      integer :: discard_ierr

      ok = (local_ierr == 0)
      if (ok) return

      if (present(ierr)) then
         if (present(ncid)) call nc_close(ncid, ierr=discard_ierr)
         ierr = OCEAN_STATUS_ERR_IO
         return
      end if

      error stop "ocean_data_input: NetCDF registration failure"
   end function reg_io_ok

   subroutine resolve_time_var(ncid, tdimid, tvarid, status)
      !! Look up the time coordinate variable by the CF convention (dim name == var name), else a
      !! variable literally named "time".  `status` is `nf90_noerr` iff found.
      integer, intent(in) :: ncid, tdimid
      integer, intent(out) :: tvarid, status
      character(len=64) :: dname

      status = nf90_inquire_dimension(ncid, tdimid, name=dname)
      if (status == nf90_noerr) status = nf90_inq_varid(ncid, trim(dname), tvarid)
      if (status /= nf90_noerr) status = nf90_inq_varid(ncid, "time", tvarid)
   end subroutine resolve_time_var

   ! ======================================================================
   ! Per-step path
   ! ======================================================================

   subroutine ocean_data_input_update_all(this, t)
      !! Driver hook: refresh every registered field's bracket for model time `t` (reading + pushing
      !! a new slab to the device only when the bracket advances).  No-op when `nfields == 0`.
      !! Writes into NO consumer array (see module docstring); call `update_2d/_3d` for that.
      class(ocean_data_input_t), intent(inout) :: this
      real(dp), intent(in) :: t
      integer :: i
      if (this%nfields == 0) return
      do i = 1, this%nfields
         call data_input_refresh_brackets(this, i, t)
      end do
   end subroutine ocean_data_input_update_all

   subroutine data_input_refresh_brackets(this, id, t)
      !! Host-side registry walk (outer shim) for field `id`.
      class(ocean_data_input_t), intent(inout) :: this
      integer, intent(in) :: id
      real(dp), intent(in) :: t
      integer :: n0, n1
      real(dp) :: t_query, t_eff
      real(wp) :: w
      logical :: oor

      associate (fld => this%fields(id))
         if (fld%time_mode == DATA_TIME_STATIC) then
            fld%t_last = t
            return
         end if

         t_query = t + fld%t_offset
         t_eff = t_query
         if (fld%ryf_enabled) then
            ! RYF date arithmetic: fold the absolute query time into the window
            ! `[ryf_start_t, ryf_start_t + cycle_period)` BEFORE the ordinary bracket search;
            ! `time_mode` is `DATA_TIME_CYCLIC`, so the wrapped `t_eff` lands in
            ! `data_input_locate`'s normal range and its (nt, 1) seam branch interpolates the wrap.
            call calendar_ryf_wrap_time(t_query, fld%ryf_start_t, fld%cycle_period, t_eff)
         end if
         if (fld%clim_cal) then
            ! Calendar-year cyclic mode: model time -> calendar date -> time on the 365-day axis.
            call calendar_clim365_time(t, fld%clim_epoch, t_eff)
            t_eff = t_eff + fld%t_offset
         end if
         call data_input_locate(fld%t_axis, fld%nt, fld%time_mode, fld%cycle_period, &
                                t_eff, n0, n1, w, oor)
         if (fld%hold) w = 0.0_wp

         if (oor) then
            if (fld%oor == DATA_OOR_ERROR) then
               call logger%error("ocean_data_input: query time "//to_string(t_query)// &
                                 "s is outside the file time axis ["// &
                                 to_string(fld%t_axis(1))//", "// &
                                 to_string(fld%t_axis(fld%nt))//"]s (field id "// &
                                 to_string(id)//"); pass oor=DATA_OOR_CLAMP to clamp instead")
               error stop "ocean_data_input: query time out of range"
            end if
            if (.not. fld%oor_warned) then
               call logger%warning("ocean_data_input: field id "//to_string(id)// &
                                   "clamped at the time-axis boundary (query time "// &
                                   to_string(t_query)//"s out of range)")
               fld%oor_warned = .true.
            end if
         end if

         ! `!$acc update device(...)` is only correct HERE (the per-step path, always after
         ! `ocean_state_enter_data` has mapped `fld%f0`/`fld%f1`), never inside
         ! `data_input_read_slab_impl`, which `register_common` also calls at SETUP time for a
         ! STATIC field before anything is device-mapped (`update device` on an unmapped array is
         ! undefined).
         if (n0 /= fld%rec0) then
            if (n0 == fld%rec1) then
               ! The bracket moved on by one record: its old upper record is the new lower one.
               fld%f0 = fld%f1
            else if (fld%multifile) then
               call data_input_read_slab_multifile_impl(fld, n0, into_f1=.false.)
            else
               call data_input_read_slab_impl(fld, n0, into_f1=.false.)
            end if
            !$acc update device(fld%f0)
         end if
         if (n1 /= fld%rec1) then
            if (n1 == n0) then
               fld%f1 = fld%f0
               !$acc update device(fld%f1)
            else if (fld%multifile) then
               call data_input_read_slab_multifile_impl(fld, n1, into_f1=.true.)
               !$acc update device(fld%f1)
            else
               call data_input_read_slab_impl(fld, n1, into_f1=.true.)
               !$acc update device(fld%f1)
            end if
         end if
         if (n0 /= fld%rec0 .or. n1 /= fld%rec1) then
            if (this%verbose) then
               call logger%info("ocean_data_input: field id "//to_string(id)// &
                                " bracket advanced to records ("//to_string(n0)//", "// &
                                to_string(n1)//"), w = "//to_string(w)// &
                                ", t = "//to_string(t))
            end if
         end if
         fld%rec0 = n0
         fld%rec1 = n1
         fld%w = w
         fld%t_last = t
      end associate
   end subroutine data_input_refresh_brackets

   subroutine data_input_read_slab_impl(fld, rec, into_f1)
      !! Host-ONLY NetCDF slab read for file record `rec` -> `fld%f0` (default) or `fld%f1`
      !! (`into_f1 = .true.`), applying `scale`/`add_offset` once.  Uses the module-level host
      !! workspace (registration/bracket-advance time only).  Deliberately carries NO `!$acc`
      !! directive: it runs before `enter_data` (STATIC field at registration) and after it
      !! (bracket advance), so the caller pushes to the device itself where that is correct
      !! (`data_input_refresh_brackets`).
      type(data_input_field_t), intent(inout) :: fld
      integer, intent(in) :: rec
      logical, intent(in), optional :: into_f1
      integer :: start4(4), count4(4)
      integer :: frec
      logical :: to_f1

      to_f1 = .false.
      if (present(into_f1)) to_f1 = into_f1
      frec = rec
      if (fld%rec_shift /= 0) frec = modulo(rec - 1 + fld%rec_shift, fld%nt) + 1

      call data_input_workspace_ensure(fld%nx, fld%ny, fld%nz)

      if (fld%is_3d) then
         start4 = [fld%i0, fld%j0, 1, frec]
         count4 = [fld%nx, fld%ny, fld%nz, 1]
         call nc_get_var_slab_3d(fld%ncid, fld%varid, start4, count4, data_input_ws)
      else
         start4(1:3) = [fld%i0, fld%j0, frec]
         count4(1:3) = [fld%nx, fld%ny, 1]
         call nc_get_var_slab_3d(fld%ncid, fld%varid, start4(1:3), count4(1:3), data_input_ws)
      end if

      data_input_ws = fld%scale*data_input_ws + fld%add_offset

      if (to_f1) then
         fld%f1 = data_input_ws(1:fld%nx, 1:fld%ny, 1:fld%nz)
      else
         fld%f0 = data_input_ws(1:fld%nx, 1:fld%ny, 1:fld%nz)
      end if
      fld%nreads = fld%nreads + 1
   end subroutine data_input_read_slab_impl

   subroutine data_input_read_slab_multifile_impl(fld, global_rec, into_f1)
      !! `multifile` twin of `data_input_read_slab_impl`: `global_rec` indexes the CONCATENATED
      !! axis; translate to (owning file, local record) via `data_input_locate_file` and read from
      !! THAT file's handle.  2-D only, like `register_2d_filelist`.
      type(data_input_field_t), intent(inout) :: fld
      integer, intent(in) :: global_rec
      logical, intent(in), optional :: into_f1
      integer :: ifile, local_rec
      integer :: start3(3), count3(3)
      logical :: to_f1

      to_f1 = .false.
      if (present(into_f1)) to_f1 = into_f1

      call data_input_locate_file(fld, global_rec, ifile, local_rec)
      call data_input_workspace_ensure(fld%nx, fld%ny, fld%nz)

      start3 = [fld%i0, fld%j0, local_rec]
      count3 = [fld%nx, fld%ny, 1]
      call nc_get_var_slab_3d(fld%file_ncid(ifile), fld%file_varid(ifile), start3, count3, &
                              data_input_ws)

      data_input_ws = fld%scale*data_input_ws + fld%add_offset

      if (to_f1) then
         fld%f1 = data_input_ws(1:fld%nx, 1:fld%ny, 1:fld%nz)
      else
         fld%f0 = data_input_ws(1:fld%nx, 1:fld%ny, 1:fld%nz)
      end if
      fld%nreads = fld%nreads + 1
   end subroutine data_input_read_slab_multifile_impl

   subroutine data_input_workspace_ensure(nx, ny, nz)
      integer, intent(in) :: nx, ny, nz
      logical :: need_alloc
      need_alloc = .false.
      if (.not. allocated(data_input_ws)) then
         need_alloc = .true.
      else if (size(data_input_ws, 1) /= nx .or. size(data_input_ws, 2) /= ny .or. &
               size(data_input_ws, 3) /= nz) then
         deallocate (data_input_ws)
         need_alloc = .true.
      end if
      if (need_alloc) allocate (data_input_ws(nx, ny, nz))
   end subroutine data_input_workspace_ensure

   subroutine data_input_workspace_cleanup()
      if (allocated(data_input_ws)) deallocate (data_input_ws)
   end subroutine data_input_workspace_cleanup

   subroutine ocean_data_input_update_2d(this, id, t, n1, n2, dest)
      !! Blend field `id`'s current bracket into the caller's WHOLE, device-mapped `dest(n1, n2)`
      !! array at the registration-time offset.  `t` must equal the value `update_all` most
      !! recently refreshed this field with (fail-loud ordering check: calling this before
      !! `update_all` has run for the current step is a bug, not a stale read).  Exempt for
      !! `DATA_TIME_STATIC` fields.
      class(ocean_data_input_t), intent(in) :: this
      integer, intent(in) :: id, n1, n2
      real(dp), intent(in) :: t
      real(wp), intent(inout) :: dest(n1, n2)

      call check_registered(this, id, is_3d=.false., n1=n1, n2=n2)
      call check_fresh(this, id, t)
      call data_input_blend_2d_impl(this%fields(id)%nx, this%fields(id)%ny, n1, n2, &
                                    this%fields(id)%dest_i0, this%fields(id)%dest_j0, &
                                    this%fields(id)%f0, this%fields(id)%f1, &
                                    this%fields(id)%w, dest)
   end subroutine ocean_data_input_update_2d

   subroutine ocean_data_input_update_3d(this, id, t, n1, n2, n3, dest)
      !! 3-D twin of `update_2d`.
      class(ocean_data_input_t), intent(in) :: this
      integer, intent(in) :: id, n1, n2, n3
      real(dp), intent(in) :: t
      real(wp), intent(inout) :: dest(n1, n2, n3)

      call check_registered(this, id, is_3d=.true., n1=n1, n2=n2, n3=n3)
      call check_fresh(this, id, t)
      call data_input_blend_3d_impl(this%fields(id)%nx, this%fields(id)%ny, this%fields(id)%nz, &
                                    n1, n2, n3, &
                                    this%fields(id)%dest_i0, this%fields(id)%dest_j0, &
                                    this%fields(id)%f0, this%fields(id)%f1, &
                                    this%fields(id)%w, dest)
   end subroutine ocean_data_input_update_3d

   subroutine ocean_data_input_fill_static_host(this, id, n1, n2, dest)
      !! One-shot HOST-side fill of a `DATA_TIME_STATIC` field: copies the already-read record-1
      !! slab into `dest` at the registration-time offsets.  Touches NO device memory, so it is
      !! callable at setup before `dest` is mapped.  Plain host `do` loops, NOT `do concurrent`:
      !! on `-stdpar=gpu` a bare `do concurrent` is offloaded regardless of whether `dest` is
      !! mapped, a silent stale write.  Fails loud for any non-static field.
      class(ocean_data_input_t), intent(in) :: this
      integer, intent(in) :: id, n1, n2
      real(wp), intent(inout) :: dest(n1, n2)
      integer :: i, j

      call check_registered(this, id, is_3d=.false., n1=n1, n2=n2)
      if (this%fields(id)%time_mode /= DATA_TIME_STATIC) then
         call logger%error("ocean_data_input: fill_static_host called on field id "// &
                           to_string(id)//", which is not DATA_TIME_STATIC")
         error stop "ocean_data_input: fill_static_host on a non-static field"
      end if
      do j = 1, this%fields(id)%ny
         do i = 1, this%fields(id)%nx
            dest(this%fields(id)%dest_i0 + i - 1, this%fields(id)%dest_j0 + j - 1) = &
               this%fields(id)%f0(i, j, 1)
         end do
      end do
   end subroutine ocean_data_input_fill_static_host

   subroutine ocean_data_input_load_static_2d(file, var, grid, n1, n2, dest_i0, dest_j0, &
                                              dest, whole_grid, ierr)
      !! One-shot STATIC 2-D read (register, fill, close) for a field read ONCE and never updated,
      !! e.g. the `[ocean.cavity_dyn] draft_config="file"` geometry. The reader is LOCAL and
      !! destroyed on return, so the static geometry stays out of `enter_data`.
      !!
      !! FILE CONTRACT: `var` is rank 3 in FORTRAN order `(x, y, t)` with a time COORDINATE
      !! VARIABLE, its horizontal extents cover this rank's slab, and record 1 is read. NO
      !! horizontal interpolation: the file must already be on the model grid. HOST-ONLY (before
      !! `dest` is mapped). `whole_grid` refuses a file of another grid size (see `ocean_data_input_register_2d`).
      character(len=*), intent(in) :: file, var
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: n1, n2
         !! Shape of `dest` — the FULL ghosted `(nx_total, ny_total)`.
      integer, intent(in) :: dest_i0, dest_j0
         !! Destination index of the first PHYSICAL cell (`nghost + 1`).
      real(wp), intent(inout) :: dest(n1, n2)
      logical, intent(in), optional :: whole_grid
      integer, intent(out), optional :: ierr
         !! Non-zero on a registry / file / dimension failure when present; absent => `error stop`.

      type(ocean_data_input_t) :: reader
      integer :: id, local_ierr

      if (present(ierr)) ierr = OCEAN_STATUS_OK

      call reader%init()
      if (present(ierr)) then
         call ocean_data_input_register_2d(reader, file, var, grid, &
                                           dest_n1=n1, dest_n2=n2, &
                                           dest_i0=dest_i0, dest_j0=dest_j0, &
                                           id=id, time_mode="static", whole_grid=whole_grid, ierr=local_ierr)
         if (local_ierr /= OCEAN_STATUS_OK) then
            call reader%destroy()
            ierr = local_ierr
            return
         end if
      else
         call ocean_data_input_register_2d(reader, file, var, grid, &
                                           dest_n1=n1, dest_n2=n2, &
                                           dest_i0=dest_i0, dest_j0=dest_j0, &
                                           id=id, time_mode="static", whole_grid=whole_grid)
      end if

      call ocean_data_input_fill_static_host(reader, id, n1, n2, dest)
      call reader%destroy()
   end subroutine ocean_data_input_load_static_2d

   subroutine ocean_data_input_fill_static_host_3d(this, id, n1, n2, n3, dest)
      !! 3-D twin of `fill_static_host`.
      class(ocean_data_input_t), intent(in) :: this
      integer, intent(in) :: id, n1, n2, n3
      real(wp), intent(inout) :: dest(n1, n2, n3)
      integer :: i, j, k

      call check_registered(this, id, is_3d=.true., n1=n1, n2=n2, n3=n3)
      if (this%fields(id)%time_mode /= DATA_TIME_STATIC) then
         call logger%error("ocean_data_input: fill_static_host_3d called on field id "// &
                           to_string(id)//", which is not DATA_TIME_STATIC")
         error stop "ocean_data_input: fill_static_host_3d on a non-static field"
      end if
      do k = 1, this%fields(id)%nz
         do j = 1, this%fields(id)%ny
            do i = 1, this%fields(id)%nx
               dest(this%fields(id)%dest_i0 + i - 1, this%fields(id)%dest_j0 + j - 1, k) = &
                  this%fields(id)%f0(i, j, k)
            end do
         end do
      end do
   end subroutine ocean_data_input_fill_static_host_3d

   subroutine check_registered(this, id, is_3d, n1, n2, n3)
      !! Fail-loud guard shared by every per-step/fill accessor: `id` must name an active field of
      !! the right rank, and the caller's `dest` shape must match the registration.
      class(ocean_data_input_t), intent(in) :: this
      integer, intent(in) :: id, n1, n2
      logical, intent(in) :: is_3d
      integer, intent(in), optional :: n3
      integer :: dn3

      if (id < 1 .or. id > this%nfields) then
         call logger%error("ocean_data_input: invalid field id "//to_string(id))
         error stop "ocean_data_input: invalid field id"
      end if
      if (.not. this%fields(id)%active) then
         call logger%error("ocean_data_input: field id "//to_string(id)//" is not active")
         error stop "ocean_data_input: field id not active"
      end if
      if (this%fields(id)%is_3d .neqv. is_3d) then
         call logger%error("ocean_data_input: field id "//to_string(id)// &
                           " rank mismatch (registered "// &
                           merge("3-D", "2-D", this%fields(id)%is_3d)//", called as "// &
                           merge("3-D", "2-D", is_3d)//")")
         error stop "ocean_data_input: field rank mismatch"
      end if
      dn3 = 1
      if (present(n3)) dn3 = n3
      if (n1 /= this%fields(id)%dest_n1 .or. n2 /= this%fields(id)%dest_n2 .or. &
          dn3 /= this%fields(id)%dest_n3) then
         call logger%error("ocean_data_input: field id "//to_string(id)// &
                           " dest shape ("//to_string(n1)//","//to_string(n2)//","// &
                           to_string(dn3)//") does not match the registered shape ("// &
                           to_string(this%fields(id)%dest_n1)//","// &
                           to_string(this%fields(id)%dest_n2)//","// &
                           to_string(this%fields(id)%dest_n3)//")")
         error stop "ocean_data_input: dest shape mismatch"
      end if
   end subroutine check_registered

   subroutine check_fresh(this, id, t)
      !! Ordering guard: `update_2d/_3d` must be called with the same `t` `update_all` most
      !! recently refreshed this field's bracket with (skipped for STATIC, whose bracket never
      !! changes).  Catches a consumer calling `update_2d/_3d` before `update_all` this step, which
      !! would silently blend a stale bracket.
      class(ocean_data_input_t), intent(in) :: this
      integer, intent(in) :: id
      real(dp), intent(in) :: t
      if (this%fields(id)%time_mode == DATA_TIME_STATIC) return
      if (t /= this%fields(id)%t_last) then
         call logger%error("ocean_data_input: field id "//to_string(id)// &
                           " queried at t = "//to_string(t)// &
                           "s but its bracket was last refreshed at t = "// &
                           to_string(this%fields(id)%t_last)// &
                           "s — call ocean_data_input_update_all(this, t) first")
         error stop "ocean_data_input: stale bracket (update_all not called for this t)"
      end if
   end subroutine check_fresh

end module rdb_ocean_data_input
