!! Ocean diagnostics manager.
module rdb_ocean_diag
   !! Owns the diagnostics pipeline for the ocean dynamical core: a
   !! registry of named diagnostics, each with a cadence, a time operator
   !! (instantaneous / MEAN / MAX / MIN / INTEGRAL) and an output vertical
   !! grid.  Design points:
   !!
   !!   1. **Pull model, not push.**  Kernels write to `state` and stay diag-agnostic: never call a
   !!      diag `send` from a slot's kernel. This manager iterates its registry on each cadence
   !!      fire, fills a device-side buffer through a procedure-pointer fill
   !!      (`rdb_ocean_diag_fills`, `rdb_ocean_diag_derived`), remaps onto the configured output
   !!      vertical grid (layer->z / sigma / z* / density), accumulates time means, and copies
   !!      H<-D only when a diagnostic fires. A new derived quantity adds a fill and a registry
   !!      entry; its kernel stays untouched.
   !!
   !!   2. **Compute-side remap.**  Vertical remap and time accumulation
   !!      happen on the compute rank before the write, so the writer only
   !!      does compression and NetCDF (`rdb_ocean_diag_netcdf`, one file per
   !!      rank; merge offline with `tools/merge_output.py`).
   !!
   !!   3. **Vanished layers are missing, not zero** (NaN in the buffer,
   !!      excluded from console min/max/mean, zero weight in a remap); see
   !!      the consumer table in `docs/codebase/CONTRACTS.md`.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
   use, intrinsic :: iso_fortran_env, only: int64, real32
   use pic_logger, only: logger => global_logger
   use rdb_calendar, only: date_t, next_month_start
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_ocean_diag_mask, only: diag_mask_t, diag_mask_destroy
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   implicit none
   private

   public :: ocean_diag_t, diag_var_t, diag_fill_proc, diag_remap_proc
   public :: diag_emit_proc, ocean_diag_nc_stream_t
   public :: diag_spec_t, parse_diag_spec, diag_spec_output_name
   public :: cadence_is_monthly
   public :: diag_reduce_stats, diag_field_stats
      !! Exposed for `test_ocean_diag_reduce`: the emit-path statistics
      !! reduction is the only device kernel in this module, so it is unit
      !! tested directly (numerics + `mem:separate` residency) rather than
      !! only through `step`.

   abstract interface
      subroutine diag_fill_proc(state_handle, buf)
          !! Fill routine signature.  `state_handle` is polymorphic so this module stays decoupled
          !! from `ocean_state_t` (which composes `ocean_diag_t`). Implementations live in
          !! `rdb_ocean_diag_fills` and `select type` to the concrete ocean state. `buf` is the
          !! pre-allocated output buffer the manager owns.
         import :: wp
         implicit none
         class(*), intent(in) :: state_handle
         real(wp), intent(inout) :: buf(:, :, :)
      end subroutine diag_fill_proc

      subroutine diag_emit_proc(diag, ivar, t)
          !! Optional post-fire emit hook. Called by `step` once per cadence-fire AFTER the log
          !! line; the NetCDF writer uses it to append a slice. Abstract so this module stays free
          !! of NetCDF deps; `rdb_ocean_diag_netcdf` provides the implementation.
         import :: wp
         implicit none
         class(*), intent(inout) :: diag
         integer, intent(in) :: ivar
         real(wp), intent(in) :: t
      end subroutine diag_emit_proc

      subroutine diag_remap_proc(state_handle, z_out, layer_buf, output_buf, is_extensive)
          !! Vertical-remap routine signature, called by the manager after `fill` when a var's
          !! `output_vgrid` is not LAYER. `layer_buf` is the native-grid scratch `fill` wrote into;
          !! `output_buf` is the remap target on the output vgrid. State the remap needs (e.g.
          !! `h_layer`, bathy) comes via `select type` on `state_handle`.
          !!
          !! Conservation: `is_extensive` (from `diag_var_t%is_extensive`) selects the operator.
          !! `.false.` (INTENSIVE): target is the thickness-weighted mean of source layers.
          !! `.true.` (EXTENSIVE): column integral is conservatively REDISTRIBUTED (sum conserved).
         import :: wp
         implicit none
         class(*), intent(in) :: state_handle
         real(wp), intent(in) :: z_out(:)
         real(wp), intent(in) :: layer_buf(:, :, :)
         real(wp), intent(inout) :: output_buf(:, :, :)
         logical, intent(in) :: is_extensive
      end subroutine diag_remap_proc

      subroutine diag_fold_group_proc(state_handle, levels, nf, b1, b2, b3, b4, dt, a1, a2, a3, a4, done)
          !! Remap `nf` (2 to 4) intensive fields to one output grid and add each to its time mean:
          !! `diag_remap_proc` and the mean's fold for all of them in one pass.  Only the first `nf`
          !! of `b*` / `a*` are touched.  `done = .false.`: not supported here, nothing was changed.
         import :: wp
         implicit none
         class(*), intent(in) :: state_handle
         real(wp), intent(in) :: levels(:)
         integer, intent(in) :: nf
         real(wp), intent(in) :: b1(:, :, :), b2(:, :, :), b3(:, :, :), b4(:, :, :)
         real(wp), intent(in) :: dt
         real(wp), intent(inout) :: a1(:, :, :), a2(:, :, :), a3(:, :, :), a4(:, :, :)
         logical, intent(out) :: done
      end subroutine diag_fold_group_proc
   end interface

   ! ---- Source-array location tags ----
   ! Identifies where in `ocean_state` the source data lives, so the
   ! remap step knows which stagger / shape to consume.
   integer, parameter, public :: DIAG_LOC_CENTER = 1  !! cell centre
   integer, parameter, public :: DIAG_LOC_FACE_X = 2  !! east face
   integer, parameter, public :: DIAG_LOC_FACE_Y = 3  !! north face
   integer, parameter, public :: DIAG_LOC_CORNER = 4  !! south-west corner

   ! ---- Vertical-grid tags ----
   ! Source vgrid: what the model stores.  Output vgrid: what we remap to before output.
   integer, parameter, public :: DIAG_VGRID_LAYER = 1
      !! Model layers (k=1 bed, k=nz surface).
   integer, parameter, public :: DIAG_VGRID_Z_FIXED = 2
      !! Fixed z-levels (e.g., 50 standard depths).
   integer, parameter, public :: DIAG_VGRID_DENSITY = 3
      !! Isopycnal bins for watermass analysis.
   integer, parameter, public :: DIAG_VGRID_SURFACE = 4
      !! 2D surface slice (no remap needed).
   integer, parameter, public :: DIAG_VGRID_BOTTOM = 5
      !! 2D bed slice.
   integer, parameter, public :: DIAG_VGRID_ZSTAR = 6
      !! Fixed z*-levels: SSH-tracking stretched-depth output grid
      !! (each column's target depths scale with col_h / resting depth).
   integer, parameter, public :: DIAG_VGRID_SIGMA = 7
      !! Fixed sigma-levels: terrain-following fractional-depth output
      !! grid (target interface depth = sigma fraction * col_h).

   integer, parameter, public :: DIAG_VGRID_GLOBAL = 8
      !! No grid at all: the `remap` reduces the field to one number for the whole ocean.

   real(wp), parameter, public :: DIAG_MISSING_VALUE = 1.0e20_wp
      !! Sentinel written into remapped output cells that overlap no water
      !! (below-bottom / pinched-out) when vanished-target masking is on,
      !! and advertised as the NetCDF `_FillValue` / `missing_value`.

   ! ---- Time-operator tags ----
   integer, parameter, public :: DIAG_OP_INSTANT = 1  !! snapshot at cadence
   integer, parameter, public :: DIAG_OP_MEAN = 2  !! dt-weighted time mean over cadence
   integer, parameter, public :: DIAG_OP_MAX = 3
   integer, parameter, public :: DIAG_OP_MIN = 4
   integer, parameter, public :: DIAG_OP_INTEGRAL = 5
      !! Cumulative time integral over the cadence window —
      !! emits Σ(sample · dt) without dividing.  Used for budget
      !! closure: time-integrated fluxes through a surface or
      !! through an OBC face are the conserved quantity, not
      !! their per-step rate.

   ! ---- Calendar cadence ----
   real(wp), parameter, public :: DIAG_DT_MONTHLY = -2.0_wp
      !! `dt_out` value meaning "every calendar month" instead of a length in seconds: the window
      !! ends at the first of the month, 00:00, of `ocean_diag_t%start_date + t`.
      !! Test it with `cadence_is_monthly`.
   real(wp), parameter :: MONTH_END_TOL = 1.0e-3_wp
      !! A step ending this close before a month boundary (s) has reached it: round-off of `t`.

   ! ---- Unified diagnostic-selection spec ----
   integer, parameter, public :: DIAG_OP_UNSET = -1
      !! `diag_spec_t%time_op` sentinel: attribute not given => keep the
      !! diagnostic's canonical default time-operator.
   integer, parameter, public :: DIAG_COORD_UNSET = 0
      !! `diag_spec_t%coord` sentinel: no `:coord` attribute given => keep
      !! the diagnostic's default output vgrid (the global `[ocean.diag]
      !! vgrid`).  Set values are `DIAG_VGRID_*` (layer / z / zstar / sigma).

   type :: diag_spec_t
      !! One parsed entry of the `[ocean.diag] diags` selection list.
      !! Produced by `parse_diag_spec`; consumed by `register_default_diags`
      !! (canonical-default overrides / skips) and the derived-diagnostic
      !! orchestrator (`apply_diag_selection`).  Unset attributes carry
      !! sentinels so the consumer falls back to the canonical default.
      character(len=64) :: name = ""        !! diagnostic name (catalog or canonical)
      logical  :: off = .false.             !! `:off` => skip this diagnostic
      integer  :: time_op = DIAG_OP_UNSET   !! `:instant/mean/max/min` override
      real(wp) :: dt_out = -1.0_wp
         !! `:<n>s/m/h/d` cadence override (s), or `DIAG_DT_MONTHLY` for `:monthly`; -1 = unset
      integer  :: coord = DIAG_COORD_UNSET  !! `:layer/z/zstar/sigma` output-vgrid override
      character(len=64) :: alias = ""       !! `:as=<name>` output name (case kept); blank => `name`
      character(len=128) :: entry = ""      !! the entry as written, for messages
      character(len=256) :: problem = ""    !! why an attribute is not usable; blank => fine
   end type diag_spec_t

   type :: ocean_diag_nc_stream_t
      !! NetCDF output stream state.  Carried inline on `ocean_diag_t`
      !! so the diag module stays NetCDF-free (no `use netcdf` here);
      !! the actual file operations live in `rdb_ocean_diag_netcdf`
      !! which manipulates these fields.
      logical :: is_open = .false.
      integer :: ncid = -1
      character(len=256) :: filename = ""
      integer :: x_dimid = -1
      integer :: y_dimid = -1
      integer :: xtype = -1
          !! Resolved NetCDF element type for the DATA variables of this stream (`NC_WP` / `NC_R4`,
          !! see `rdb_io_netcdf`). `-1` = unset; `open_stream` resolves it from `[ocean.diag]
          !! output_precision` ("double", the default, => `NC_WP`). A bare integer so this module
          !! stays NetCDF-free; only `rdb_ocean_diag_netcdf` interprets it.
          !!
          !! Scope: this governs the DIAGNOSTIC stream only. Restarts, gauges, console conservation
          !! totals and checksums are always `NC_WP`/`wp`; no knob makes a restart lossy.
      real(real32), allocatable :: stage(:, :, :)
          !! Host staging buffer for the fp64 -> fp32 conversion before `nf90_put_var`. Allocated
          !! by `open_stream` ONLY when `xtype == NC_R4`, sized to the largest registered
          !! variable's `output_buffer`.
   end type ocean_diag_nc_stream_t

   type :: diag_var_t
      !! Per-variable diagnostic record.  Owned by ocean_diag_t.
      character(len=64)  :: name = ""
         !! Short netcdf variable name.
      character(len=128) :: long_name = ""
         !! CF-compliant long_name attribute.
      character(len=32)  :: units = ""
      character(len=80)  :: standard_name = ""

      ! ---- Source binding ----
      ! Procedure pointer to the per-var fill routine. Set at `register` time by the slot that
      ! owns the source data; invoked on cadence-fire to populate the buffer. `nopass` because
      ! the registry holds the bind, not the var.
      procedure(diag_fill_proc), pointer, nopass :: fill => null()
      procedure(diag_remap_proc), pointer, nopass :: remap => null()
         !! Optional vertical-remap routine.  Set at register time
         !! when `output_vgrid /= DIAG_VGRID_LAYER`; null otherwise.
      integer :: source_loc = DIAG_LOC_CENTER
      integer :: source_vgrid = DIAG_VGRID_LAYER

      ! ---- Output binding ----
      integer  :: output_vgrid = DIAG_VGRID_LAYER
      integer  :: time_op = DIAG_OP_MEAN
      real(wp) :: dt_out = 3600.0_wp
         !! Output cadence (s).  Manager keeps a per-var counter and
         !! fires when the accumulated dt passes the threshold.
         !! `DIAG_DT_MONTHLY` fires at calendar month ends instead.

      ! ---- Buffers ----
      ! `output_buffer` is the post-remap buffer that gets written. `layer_buffer` is the
      ! manager-owned native-grid scratch the `fill` writes into when a remap is required; for
      ! `output_vgrid == LAYER` the fill writes directly to `output_buffer` and `layer_buffer`
      ! stays unallocated. `accumulator` is the running-sum buffer used when
      ! `time_op /= DIAG_OP_INSTANT`.
      real(wp), allocatable :: output_buffer(:, :, :)
      real(wp), allocatable :: layer_buffer(:, :, :)
      real(wp), allocatable :: accumulator(:, :, :)
      integer :: n_accum = 0
         !! Number of contributions in the current accumulator window.
      real(wp) :: dt_accum = 0.0_wp
         !! Wall time accumulated into this var's window (s).
      logical :: thermo_paced = .false.
         !! The field only changes on thermodynamic steps (`diag_is_thermo_paced`), on the model's
         !! own layers. With `sample_slow_once` it is sampled once per thermo interval.
      integer :: work_out = 0, work_layer = 0
         !! Entries of `ocean_diag_t%work` that stand in for `output_buffer` and `layer_buffer` on the
         !! device; 0 = the variable's own buffer.
      real(wp) :: dt_pending = 0.0_wp
         !! Time (s) since the last sample, folded with the next one.

      ! ---- Region restriction ----
      type(diag_mask_t), allocatable :: mask
          !! Optional region mask. When allocated, `fold_sample` multiplies each sample by
          !! `mask%weight(i, j)` before folding, so cells outside the region contribute zero. The
          !! output buffer keeps the full-domain shape (zeros outside the mask).

      ! ---- Vertical quantity kind ----
      logical :: is_extensive = .false.
          !! `.false.` (default): field is INTENSIVE (per-unit-thickness: temperature, salinity,
          !! velocity, density). When remapped to a non-LAYER vgrid the column value is
          !! weight-averaged across overlapping source layers.
          !!
          !! `.true.`: field is EXTENSIVE (already thickness-integrated, e.g. tracer content `h·c`,
          !! KE per layer, transport per layer `h·u`). When remapped, column values are
          !! conservatively REDISTRIBUTED across the target layers (sum preserved), not averaged.

      ! ---- Enable gate ----
      logical :: enabled = .true.
          !! When `.false.` the dispatcher skips this var entirely (no `fill_*` kernel, no
          !! accumulator fold, no emit), so an unrequested diagnostic costs zero GPU work.
          !! Default `.true.`.

      ! ---- Vanished-target masking ----
      logical :: has_missing = .false.
          !! When `.true.` the remap fills target cells that overlap no water (below-bottom /
          !! pinched-out in a shallow column) with `DIAG_MISSING_VALUE` instead of 0, and the
          !! NetCDF writer tags the variable with `_FillValue` / `missing_value`. Set at register
          !! time for non-LAYER diagnostics when `[ocean.diag] mask_vanished_layers` is on.
          !! Default `.false.`: below-bottom cells read 0.

      ! ---- Output stream binding ----
      integer :: stream_id = 0
          !! ID of the output stream this var ships to.

      ! ---- Per-var NetCDF state ----
      ! Populated by `rdb_ocean_diag_netcdf` when the stream is
      ! opened; consumed by the NetCDF emit hook on each fire.
      integer :: nc_varid = -1
      integer :: nc_time_dimid = -1
      integer :: nc_time_varid = -1
      integer :: nc_z_dimid = -1
         !! -1 for 2D vars; set for 3D vars when the stream is opened.
      integer :: nc_time_index = 0
         !! Number of slices already written for this var (1-indexed
         !! position of the NEXT write).

      ! ---- In-memory access generation ----
      integer :: fire_count = 0
          !! Number of times this var's `output_buffer` has been refreshed (filled/folded/finalised
          !! + pulled host-ward) since registration. Incremented unconditionally in
          !! `ocean_diag_step` at the same point as the per-fire `update self`, independent of
          !! whether a NetCDF stream is open. This is the `generation` the C ABI's
          !! `rdb_ocean_get_diagnostic_ptr` returns: a change tells a Python `Field` that
          !! `output_buffer` is already host-current.
   contains
      procedure, non_overridable :: bytes => diag_var_bytes
   end type diag_var_t

   type :: diag_work_t
      !! One shared device work array.
      real(wp), allocatable :: a(:, :, :)
      logical :: is_layer = .false.
         !! Stands in for a `layer_buffer`, never for the `output_buffer` it is remapped to.
   contains
      procedure, non_overridable :: bytes => diag_work_bytes
   end type diag_work_t

   type :: ocean_diag_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.  Prefer this to
         !! `allocated(...)` — tracks GPU device attachment too.
      logical :: on_device = .false.
          !! `.true.` between `enter_data` and `exit_data`. The emit-time statistics reduction
          !! reads `output_buffer` where it lives: on the device via `do concurrent ... reduce`
          !! when mapped, on the host otherwise (unit tests that skip `enter_data`). A device read
          !! of an unmapped buffer under `-gpu=mem:separate` returns garbage silently.

      ! ---- Registry ----
      integer :: nvars = 0
         !! Live count of registered diagnostics.
      integer :: nvars_max = 0
         !! Capacity of `vars(:)`.  Grown via reallocation on
         !! `register` overflow.
      type(diag_var_t), allocatable :: vars(:)

      ! ---- Output vertical grids ----
      ! Configured at init from the input. The manager looks up `vars(i)%output_vgrid` and
      ! dispatches the remap onto the matching array.
      integer  :: nz_out = 0
      real(wp), allocatable :: z_out(:)
         !! Output z-levels (m, positive up; surface at index nz_out).
      integer  :: n_rho_out = 0
      real(wp), allocatable :: rho_out(:)
         !! Output isopycnal bin edges (kg/m^3).
      integer  :: n_sigma_out = 0
      real(wp), allocatable :: sigma_out(:)
         !! Output sigma levels: cumulative fractions (0..1, shallow->deep).
      integer  :: n_zstar_out = 0
      real(wp), allocatable :: zstar_out(:)
         !! Output z* reference interface depths (m, positive-down; deepest =
         !! reference total depth H_ref).  Per-column grid stretched by
         !! col_h / H_ref (SSH-tracking).

      ! ---- Send buffer ----
      ! Pre-allocated, reused across diag pushes; sized to the largest registered variable's
      ! `output_buffer`. Sending uses a zero-copy `c_loc` view into this buffer.
      real(wp), allocatable :: send_buf(:, :, :)

      ! ---- Triggering scalars ----
      logical :: enabled = .true.
          !! Master switch.
      real(wp) :: dt_last_eval = 0.0_wp
         !! Wall time at last evaluation pass (s).

      ! ---- Calendar ----
      type(diag_work_t), allocatable :: work(:)
         !! Device work arrays shared by all variables, one per buffer shape and role. A sample only
         !! lives from its fill to its fold or emit, so device memory grows by one accumulator per
         !! mean, not by two or three full arrays. Built in `enter_data`.
      type(diag_work_t), allocatable :: group(:)
         !! `GROUP_MAX` device arrays the fields of one group are filled into (`fold_groups`).
         !! Allocated only when at least two variables can be grouped.
      procedure(diag_remap_proc), pointer, nopass :: group_remap => null()
         !! The remap `fold_group` stands in for: only variables bound to it are grouped.
      procedure(diag_fold_group_proc), pointer, nopass :: fold_group => null()
      logical :: sample_slow_once = .false.
         !! Sample `thermo_paced` fields once per thermo interval (`[ocean.diag] sample_slow_once`,
         !! latched by the engine only when the stepping makes them constant in between).
      logical :: has_start_date = .false.
         !! `start_date` is set. Required by `DIAG_DT_MONTHLY`.
      type(date_t) :: start_date
         !! Proleptic-Gregorian date of model time 0 (`[time] start_date`).
      real(wp) :: t_month_end = -huge(1.0_wp)
         !! Model time (s) at which the open calendar-month window ends. Derived from the absolute
         !! time of the first step after a start or resume, so it needs no checkpoint.

      ! ---- NetCDF stream ----
      ! Inline state (no `use netcdf` here); `rdb_ocean_diag_netcdf` opens / writes / closes
      ! against this.
      type(ocean_diag_nc_stream_t) :: nc_stream
      procedure(diag_emit_proc), pointer, nopass :: emit_post_fire => null()
          !! Optional post-fire hook the manager calls after the log line.
          !! `rdb_ocean_diag_netcdf::open_stream` binds it to the NetCDF writer; unbound = log-only.

      type(hgrid_t) :: grid
          !! Cached grid (scalar-only struct, cheap to copy). Derived diagnostic fills read
          !! `grid%nghost` from here (per-cell spacing comes from `state%metrics`); they only see
          !! `state_handle`, so the grid has to be reachable through the state composition.
   contains
      procedure, non_overridable :: init => ocean_diag_init
      procedure, non_overridable :: destroy => ocean_diag_destroy
      procedure, non_overridable :: register => ocean_diag_register
      procedure, non_overridable :: disable => ocean_diag_disable
      procedure, non_overridable :: is_registered => ocean_diag_is_registered
      procedure, non_overridable :: step => ocean_diag_step
      procedure, non_overridable :: set_output_z_levels => ocean_diag_set_output_z_levels
      procedure, non_overridable :: set_output_density_levels => ocean_diag_set_output_density_levels
      procedure, non_overridable :: set_output_sigma_levels => ocean_diag_set_output_sigma_levels
      procedure, non_overridable :: set_output_zstar_levels => ocean_diag_set_output_zstar_levels
      procedure, non_overridable :: enter_data => ocean_diag_enter_data
      procedure, non_overridable :: exit_data => ocean_diag_exit_data
      procedure, non_overridable :: bytes => ocean_diag_bytes
   end type ocean_diag_t

   integer, parameter :: INITIAL_CAPACITY = 16
   integer, parameter :: GROUP_MAX = 4
      !! Fields `fold_group` takes at once.
   integer, parameter :: MAX_ALIAS_LEN = 63
      !! Longest `as=` name: `diag_var_t%name` holds 64, and the 64-byte name buffer the Python layer hands
      !! the C ABI needs room for the terminating null.

contains

   function parse_diag_spec(spec) result(specs)
      !! Parse the `[ocean.diag] diags` selection string into structured entries. Entries are
      !! whitespace/comma-separated; colon-separated attributes within an entry are order-free:
      !!   * `off` skips the diagnostic
      !!   * `instant`/`mean`/`max`/`min` override the time operator
      !!   * `<int><unit>` (s/m/h/d) overrides the cadence; `monthly` = every calendar month
      !!   * `as=<name>` sets the output name, which lets one field appear in several entries
      !! The first colon field is the diagnostic name (case-sensitive); attributes are
      !! case-insensitive. A blank string yields a zero-length array (the bit-identical default).
      !! An unrecognised attribute or a bad `as=` is recorded in `problem`, and repeats are not judged
      !! here: `apply_diag_selection` refuses them.
      character(len=*), intent(in) :: spec
      type(diag_spec_t), allocatable :: specs(:)
      character(len=len(spec)) :: buf
      integer :: i, j, n, ntok, k

      ! Normalise commas to spaces so both separators work.
      buf = spec
      do i = 1, len(buf)
         if (buf(i:i) == ",") buf(i:i) = " "
      end do
      n = len_trim(buf)

      ! Pass 1: count whitespace-delimited tokens.
      ntok = 0
      i = 1
      do while (i <= n)
         if (buf(i:i) == " ") then
            i = i + 1
            cycle
         end if
         ntok = ntok + 1
         do while (i <= n)
            if (buf(i:i) == " ") exit
            i = i + 1
         end do
      end do

      allocate (specs(ntok))
      if (ntok == 0) return

      ! Pass 2: parse each token into name + attributes.
      k = 0
      i = 1
      do while (i <= n)
         if (buf(i:i) == " ") then
            i = i + 1
            cycle
         end if
         j = i
         do while (j <= n)
            if (buf(j:j) == " ") exit
            j = j + 1
         end do
         k = k + 1
         call parse_one_spec_token(buf(i:j - 1), specs(k))
         i = j + 1
      end do
   end function parse_diag_spec

   subroutine parse_one_spec_token(tok, s)
      !! Parse a single `name[:attr]...` token into a `diag_spec_t`.
      !! The first unrecognised attribute or bad `as=` is recorded in `s%problem`, and ends the parse.
      character(len=*), intent(in) :: tok
      type(diag_spec_t), intent(out) :: s
      integer :: p, q, m
      real(wp) :: secs
      logical :: ok
      character(len=:), allocatable :: attr

      m = len_trim(tok)
      s%entry = tok(1:m)
      ! First colon field is the name.
      p = index(tok(1:m), ":")
      if (p == 0) then
         s%name = tok(1:m)
         return
      end if
      s%name = tok(1:p - 1)

      ! Remaining colon-separated fields are attributes.
      p = p + 1
      do while (p <= m .and. len_trim(s%problem) == 0)
         q = index(tok(p:m), ":")
         if (q == 0) then
            attr = tok(p:m)
            p = m + 1
         else
            attr = tok(p:p + q - 2)
            p = p + q
         end if
         if (len_trim(attr) == 0) cycle
         if (index(lower_ascii(attr), "as=") == 1) then
            call parse_alias_attr(attr(4:), s)
            cycle
         end if
         attr = lower_ascii(attr)

         select case (attr)
         case ("off")
            s%off = .true.
         case ("instant")
            s%time_op = DIAG_OP_INSTANT
         case ("mean")
            s%time_op = DIAG_OP_MEAN
         case ("max")
            s%time_op = DIAG_OP_MAX
         case ("min")
            s%time_op = DIAG_OP_MIN
         case ("integral")
            s%time_op = DIAG_OP_INTEGRAL
         case ("layer")
            s%coord = DIAG_VGRID_LAYER
         case ("z")
            s%coord = DIAG_VGRID_Z_FIXED
         case ("zstar", "z*")
            s%coord = DIAG_VGRID_ZSTAR
         case ("sigma")
            s%coord = DIAG_VGRID_SIGMA
         case ("density", "rho")
            s%coord = DIAG_VGRID_DENSITY
         case ("monthly")
            s%dt_out = DIAG_DT_MONTHLY
         case default
            call parse_cadence_attr(attr, secs, ok)
            if (ok) then
               s%dt_out = secs
            else
               s%problem = "unknown attribute '"//attr// &
                           "'; valid: off, instant, mean, max, min, integral, layer, z, zstar, "// &
                           "sigma, density, <int>s/m/h/d, monthly, as=<name>"
            end if
         end select
      end do
   end subroutine parse_one_spec_token

   pure elemental function cadence_is_monthly(dt_out) result(monthly)
      !! `.true.` when `dt_out` is the calendar-month cadence `DIAG_DT_MONTHLY`.
      real(wp), intent(in) :: dt_out
      logical :: monthly
      monthly = dt_out <= DIAG_DT_MONTHLY
   end function cadence_is_monthly

   pure subroutine parse_alias_attr(alias, s)
      !! Store the `as=` output name in `s%alias`, or say in `s%problem` why it cannot be one. Allowed: a
      !! letter, then letters, digits and underscores (the CF naming rule, legal in every NetCDF format).
      !! `x`, `y` and the `time_` / `z_` prefixes are the file's own dimension and coordinate names.
      character(len=*), intent(in) :: alias
      type(diag_spec_t), intent(inout) :: s
      character(len=*), parameter :: LETTERS = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"

      if (len_trim(s%alias) > 0) then
         s%problem = "it has more than one 'as='"
      else if (len(alias) == 0) then
         s%problem = "'as=' has no name"
      else if (len(alias) > MAX_ALIAS_LEN) then
         s%problem = "the 'as=' name is longer than 63 characters"
      else if (verify(alias(1:1), LETTERS) /= 0 .or. verify(alias, LETTERS//"0123456789_") /= 0) then
         s%problem = "the 'as=' name must be a letter followed by letters, digits or underscores"
      else if (alias == "x" .or. alias == "y" .or. index(alias, "time_") == 1 .or. index(alias, "z_") == 1) then
         s%problem = "'x', 'y', 'time_...' and 'z_...' are reserved for the dimensions of the output file"
      else
         s%alias = alias
      end if
   end subroutine parse_alias_attr

   pure function diag_spec_output_name(s) result(name)
      !! Name the entry's diagnostic is registered and written under: its `as=` name, else the field name.
      type(diag_spec_t), intent(in) :: s
      character(len=64) :: name
      name = s%name
      if (len_trim(s%alias) > 0) name = s%alias
   end function diag_spec_output_name

   pure subroutine parse_cadence_attr(s, secs, ok)
      !! Parse a cadence attribute `<int><unit>` (unit s/m/h/d) to seconds.
      !! `ok=.false.` if `s` is not a well-formed positive cadence.
      character(len=*), intent(in) :: s
      real(wp), intent(out) :: secs
      logical, intent(out) :: ok
      integer :: n, ios, val
      character :: unit
      character(len=128) :: ferr

      secs = -1.0_wp
      ok = .false.
      n = len_trim(s)
      if (n < 2) return
      unit = s(n:n)
      read (s(1:n - 1), *, iostat=ios, iomsg=ferr) val
      if (ios /= 0 .or. val <= 0) return
      select case (unit)
      case ("s")
         secs = real(val, wp)
      case ("m")
         secs = real(val, wp)*60.0_wp
      case ("h")
         secs = real(val, wp)*3600.0_wp
      case ("d")
         secs = real(val, wp)*86400.0_wp
      case default
         return
      end select
      ok = .true.
   end subroutine parse_cadence_attr

   pure function lower_ascii(s) result(out)
      !! ASCII lowercase a string (attribute matching is case-insensitive).
      character(len=*), intent(in) :: s
      character(len=len(s)) :: out
      integer :: i, c
      do i = 1, len(s)
         c = iachar(s(i:i))
         if (c >= iachar("A") .and. c <= iachar("Z")) then
            out(i:i) = achar(c + 32)
         else
            out(i:i) = s(i:i)
         end if
      end do
   end function lower_ascii

   subroutine ocean_diag_init(this, grid)
      !! Allocate an empty registry sized at `INITIAL_CAPACITY` slots.
      !! Subsequent `register` calls grow the array via doubling.
      class(ocean_diag_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      this%grid = grid
      this%has_start_date = .false.
      this%t_month_end = -huge(1.0_wp)
      this%nvars = 0
      this%nvars_max = INITIAL_CAPACITY
      allocate (this%vars(this%nvars_max))
      this%is_init = .true.
   end subroutine ocean_diag_init

   subroutine ocean_diag_destroy(this)
      class(ocean_diag_t), intent(inout) :: this
      integer :: i
      this%is_init = .false.
      if (allocated(this%vars)) then
         do i = 1, this%nvars
            if (allocated(this%vars(i)%output_buffer)) deallocate (this%vars(i)%output_buffer)
            if (allocated(this%vars(i)%layer_buffer)) deallocate (this%vars(i)%layer_buffer)
            if (allocated(this%vars(i)%accumulator)) deallocate (this%vars(i)%accumulator)
            if (allocated(this%vars(i)%mask)) then
               call diag_mask_destroy(this%vars(i)%mask)
               deallocate (this%vars(i)%mask)
            end if
            nullify (this%vars(i)%fill)
            nullify (this%vars(i)%remap)
         end do
         deallocate (this%vars)
      end if
      if (allocated(this%work)) deallocate (this%work)
      this%nvars = 0
      this%nvars_max = 0
      if (allocated(this%z_out)) deallocate (this%z_out)
      if (allocated(this%rho_out)) deallocate (this%rho_out)
      if (allocated(this%sigma_out)) deallocate (this%sigma_out)
      if (allocated(this%zstar_out)) deallocate (this%zstar_out)
      if (allocated(this%send_buf)) deallocate (this%send_buf)
      ! Host-only fp32 staging buffer for the single-precision diag stream (never device-mapped).
      ! Normally released by `close_stream`; freed here too so a destroy without a close does not
      ! leak.
      if (allocated(this%nc_stream%stage)) deallocate (this%nc_stream%stage)
   end subroutine ocean_diag_destroy

   subroutine ocean_diag_enter_data(this)
       !! Attach each registered var's per-buffer allocatables to the device. Called by
       !! `ocean_state_enter_data` after `register_default_diags` has populated `vars(:)`
       !! (buffers are sized at register time). Per-var bookkeeping (dt_accum, n_accum, time_op,
       !! ...) stays on host; the step loop is host code dispatching device kernels via the outer
       !! shim + flat impl. Only the accumulators, the shared work arrays and the mask weights need
       !! device residency; `output_buffer` stays on the host and is refreshed when a variable fires.
       !! Type-bound wrapper delegating to the non-polymorphic impl so the map base is the heap
       !! object, not a polymorphic stack box (AMD libomptarget cross-slot-overlap fix).
      class(ocean_diag_t), intent(inout) :: this
      select type (this)
      type is (ocean_diag_t)
         call ocean_diag_enter_data_impl(this)
      end select
   end subroutine ocean_diag_enter_data

   subroutine ocean_diag_enter_data_impl(this)
      type(ocean_diag_t), intent(inout) :: this
      integer :: i
      if (.not. this%is_init) return
      if (allocated(this%vars)) then
         call assign_work(this)
         do i = 1, size(this%work)
            !$acc enter data copyin(this%work(i)%a)
         end do
         if (allocated(this%group)) then
            do i = 1, size(this%group)
               !$acc enter data create(this%group(i)%a)
            end do
         end if
         do i = 1, this%nvars
            ! Full component paths, no `associate`: ifx can materialise an
            ! associate name as a stack copy, so a map through it gets a
            ! stack parent whose stale entries overlap the next var's map
            ! ("explicit extension not allowed").
            if (allocated(this%vars(i)%accumulator)) then
               !$acc enter data create(this%vars(i)%accumulator)
            end if
            if (allocated(this%vars(i)%mask)) then
               !$acc enter data copyin(this%vars(i)%mask)
               if (allocated(this%vars(i)%mask%weight)) then
                  !$acc enter data copyin(this%vars(i)%mask%weight)
               end if
            end if
         end do
      end if
      if (allocated(this%z_out)) then
         !$acc enter data copyin(this%z_out)
      end if
      if (allocated(this%rho_out)) then
         !$acc enter data copyin(this%rho_out)
      end if
      if (allocated(this%sigma_out)) then
         !$acc enter data copyin(this%sigma_out)
      end if
      if (allocated(this%zstar_out)) then
         !$acc enter data copyin(this%zstar_out)
      end if
      if (allocated(this%send_buf)) then
         !$acc enter data copyin(this%send_buf)
      end if
      this%on_device = .true.
   end subroutine ocean_diag_enter_data_impl

   subroutine assign_work(this)
      !! Give every variable its shared work arrays: one per distinct shape and role.
      type(ocean_diag_t), intent(inout) :: this
      type(diag_work_t), allocatable :: pool(:)
      integer :: i, n

      if (allocated(this%work)) deallocate (this%work)
      allocate (pool(2*this%nvars))
      n = 0
      do i = 1, this%nvars
         if (allocated(this%vars(i)%output_buffer)) then
            call find_work(pool, n, shape(this%vars(i)%output_buffer), .false., this%vars(i)%work_out)
         end if
         if (allocated(this%vars(i)%layer_buffer)) then
            call find_work(pool, n, shape(this%vars(i)%layer_buffer), .true., this%vars(i)%work_layer)
         end if
      end do
      allocate (this%work(n))
      do i = 1, n
         this%work(i)%is_layer = pool(i)%is_layer
         call move_alloc(pool(i)%a, this%work(i)%a)
      end do
      call assign_group(this)
   end subroutine assign_work

   subroutine assign_group(this)
      !! Allocate the arrays of `fold_groups` when two variables or more can use them.
      type(ocean_diag_t), intent(inout) :: this
      integer :: i, first, n, dims(3)

      if (allocated(this%group)) deallocate (this%group)
      first = 0
      n = 0
      do i = 1, this%nvars
         if (.not. can_group(this, i)) cycle
         if (first == 0) first = i
         if (all(shape(this%vars(i)%layer_buffer) == shape(this%vars(first)%layer_buffer))) n = n + 1
      end do
      if (n < 2) return
      dims = shape(this%vars(first)%layer_buffer)
      allocate (this%group(GROUP_MAX))
      do i = 1, GROUP_MAX
         this%group(i)%is_layer = .true.
         ! Scratch, filled on the device before it is read: the host pages stay untouched.
         allocate (this%group(i)%a(dims(1), dims(2), dims(3)))
      end do
   end subroutine assign_group

   function can_group(this, i) result(yes)
      !! Can variable `i` be folded by `fold_group`: an unmasked time mean or integral of an
      !! intensive field, remapped by `group_remap`?
      type(ocean_diag_t), intent(in) :: this
      integer, intent(in) :: i
      logical :: yes

      yes = .false.
      if (.not. associated(this%fold_group)) return
      if (.not. associated(this%vars(i)%fill)) return
      if (.not. associated(this%vars(i)%remap, this%group_remap)) return
      if (.not. allocated(this%vars(i)%accumulator)) return
      if (.not. allocated(this%vars(i)%layer_buffer)) return
      if (allocated(this%vars(i)%mask)) return
      yes = this%vars(i)%enabled .and. .not. this%vars(i)%is_extensive .and. &
            .not. this%vars(i)%thermo_paced .and. &
            (this%vars(i)%time_op == DIAG_OP_MEAN .or. this%vars(i)%time_op == DIAG_OP_INTEGRAL)
   end function can_group

   subroutine find_work(pool, n, dims, is_layer, slot)
      !! Entry of `pool(1:n)` with this shape and role, added when missing.
      type(diag_work_t), intent(inout) :: pool(:)
      integer, intent(inout) :: n
      integer, intent(in) :: dims(3)
      logical, intent(in) :: is_layer
      integer, intent(out) :: slot

      do slot = 1, n
         if ((pool(slot)%is_layer .eqv. is_layer) .and. all(shape(pool(slot)%a) == dims)) return
      end do
      n = n + 1
      slot = n
      pool(slot)%is_layer = is_layer
      allocate (pool(slot)%a(dims(1), dims(2), dims(3)), source=0.0_wp)
   end subroutine find_work

   subroutine ocean_diag_exit_data(this)
      !! Detach in reverse order of enter_data.  Idempotency-safe via
      !! `is_init` gate — repeated calls without intervening enter_data
      !! become no-ops once the manager is destroyed.
      class(ocean_diag_t), intent(inout) :: this
      select type (this)
      type is (ocean_diag_t)
         call ocean_diag_exit_data_impl(this)
      end select
   end subroutine ocean_diag_exit_data

   subroutine ocean_diag_exit_data_impl(this)
      type(ocean_diag_t), intent(inout) :: this
      integer :: i
      if (.not. this%is_init) return
      if (allocated(this%send_buf)) then
         !$acc exit data delete(this%send_buf)
      end if
      if (allocated(this%zstar_out)) then
         !$acc exit data delete(this%zstar_out)
      end if
      if (allocated(this%sigma_out)) then
         !$acc exit data delete(this%sigma_out)
      end if
      if (allocated(this%rho_out)) then
         !$acc exit data delete(this%rho_out)
      end if
      if (allocated(this%z_out)) then
         !$acc exit data delete(this%z_out)
      end if
      if (allocated(this%vars)) then
         do i = this%nvars, 1, -1
            if (allocated(this%vars(i)%mask)) then
               if (allocated(this%vars(i)%mask%weight)) then
                  !$acc exit data delete(this%vars(i)%mask%weight)
               end if
               !$acc exit data delete(this%vars(i)%mask)
            end if
            if (allocated(this%vars(i)%accumulator)) then
               !$acc exit data delete(this%vars(i)%accumulator)
            end if
            this%vars(i)%work_out = 0
            this%vars(i)%work_layer = 0
         end do
      end if
      if (allocated(this%group)) then
         do i = size(this%group), 1, -1
            !$acc exit data delete(this%group(i)%a)
         end do
         deallocate (this%group)
      end if
      if (allocated(this%work)) then
         do i = size(this%work), 1, -1
            !$acc exit data delete(this%work(i)%a)
         end do
         deallocate (this%work)
      end if
      this%on_device = .false.
   end subroutine ocean_diag_exit_data_impl

   subroutine ocean_diag_register(this, name, units, fill, n1, n2, n3, &
                                  long_name, standard_name, time_op, dt_out, &
                                  output_vgrid, remap, mask, is_extensive, has_missing, thermo_paced)
      !! Register a new diagnostic variable, growing the registry by capacity doubling on overflow.
      !! Buffer allocation depends on `output_vgrid`:
      !!   * `LAYER` (default): one `output_buffer(n1, n2, n3)`, which `fill` writes directly.
      !!   * non-LAYER (e.g. `Z_FIXED`): `layer_buffer(n1, n2, n3)` for the fill plus
      !!     `output_buffer(n1, n2, this%nz_out)` for the remapped result. Caller must call
      !!     `set_output_z_levels` first and bind a `remap` proc.
      !!   * `GLOBAL`: `layer_buffer(n1, n2, n3)` and an `output_buffer(1, 1, 1)`.
      !! Caller binds `fill` to a routine that fills the layer-native buffer from the state handle.
      !! `mask` (optional) restricts accumulation to cells where `mask%weight > 0` (see
      !! `rdb_ocean_diag_mask`).
      class(ocean_diag_t), intent(inout) :: this
      character(len=*), intent(in) :: name
      character(len=*), intent(in) :: units
      procedure(diag_fill_proc) :: fill
      integer, intent(in) :: n1, n2, n3
      character(len=*), intent(in), optional :: long_name, standard_name
      integer, intent(in), optional :: time_op
      real(wp), intent(in), optional :: dt_out
      integer, intent(in), optional :: output_vgrid
      procedure(diag_remap_proc), optional :: remap
      type(diag_mask_t), intent(in), optional :: mask
      logical, intent(in), optional :: is_extensive
      logical, intent(in), optional :: has_missing
      logical, intent(in), optional :: thermo_paced
         !! The field only changes on thermodynamic steps. Ignored off the model's layers: a remap
         !! follows the layer thickness, which changes every step.
      type(diag_var_t), allocatable :: tmp(:)
      integer :: i, ovgrid, nzout

      if (.not. this%is_init) return

      if (this%nvars == this%nvars_max) then
         allocate (tmp(2*this%nvars_max))
         do i = 1, this%nvars
            call move_var(this%vars(i), tmp(i))
         end do
         call move_alloc(tmp, this%vars)
         this%nvars_max = size(this%vars)
      end if

      ovgrid = DIAG_VGRID_LAYER
      if (present(output_vgrid)) ovgrid = output_vgrid

      this%nvars = this%nvars + 1
      associate (v => this%vars(this%nvars))
         v%name = name
         v%units = units
         v%fill => fill
         v%output_vgrid = ovgrid
         if (present(remap)) v%remap => remap
         if (present(long_name)) v%long_name = long_name
         if (present(standard_name)) v%standard_name = standard_name
         if (present(time_op)) v%time_op = time_op
         if (present(dt_out)) v%dt_out = dt_out
         if (present(has_missing)) v%has_missing = has_missing
         if (present(is_extensive)) v%is_extensive = is_extensive
         if (present(thermo_paced)) v%thermo_paced = thermo_paced .and. ovgrid == DIAG_VGRID_LAYER

         if (ovgrid == DIAG_VGRID_LAYER) then
            allocate (v%output_buffer(n1, n2, n3), source=0.0_wp)
         else
            ! Neither this nor the accumulator is set here: on a GPU only their device copies are
            ! used, and an untouched host array takes no memory.
            allocate (v%layer_buffer(n1, n2, n3))
            select case (ovgrid)
            case (DIAG_VGRID_DENSITY)
               nzout = this%n_rho_out
            case (DIAG_VGRID_SIGMA)
               nzout = this%n_sigma_out
            case (DIAG_VGRID_ZSTAR)
               nzout = this%n_zstar_out
            case default
               nzout = this%nz_out
            end select
            if (nzout <= 0) nzout = n3
            if (ovgrid == DIAG_VGRID_GLOBAL) then
               allocate (v%output_buffer(1, 1, 1), source=0.0_wp)
            else
               allocate (v%output_buffer(n1, n2, nzout), source=0.0_wp)
            end if
         end if

         if (v%time_op /= DIAG_OP_INSTANT) then
            allocate (v%accumulator(size(v%output_buffer, 1), &
                                    size(v%output_buffer, 2), &
                                    size(v%output_buffer, 3)))
         end if
         v%n_accum = 0
         v%dt_accum = 0.0_wp
         v%dt_pending = 0.0_wp

         if (present(mask)) then
            allocate (v%mask, source=mask)
         end if
      end associate
   end subroutine ocean_diag_register

   subroutine move_var(from, to)
      !! Move one registry entry, buffers included. A plain assignment would copy every buffer: twice
      !! the memory while the registry grows, and it would fill the arrays only the device uses.
      type(diag_var_t), intent(inout) :: from
      type(diag_var_t), intent(inout) :: to
      real(wp), allocatable :: output(:, :, :), layer(:, :, :), accum(:, :, :)

      if (allocated(from%output_buffer)) call move_alloc(from%output_buffer, output)
      if (allocated(from%layer_buffer)) call move_alloc(from%layer_buffer, layer)
      if (allocated(from%accumulator)) call move_alloc(from%accumulator, accum)
      to = from
      if (allocated(output)) call move_alloc(output, to%output_buffer)
      if (allocated(layer)) call move_alloc(layer, to%layer_buffer)
      if (allocated(accum)) call move_alloc(accum, to%accumulator)
   end subroutine move_var

   subroutine ocean_diag_disable(this, name)
      !! Turn OFF the registered diagnostic with output name `name` (its
      !! `as=` name if it has one) so the dispatcher skips it entirely (no fill, no fold, no emit).  Fail-loud if `name`
      !! matches no registered var — a typo must not silently leave a
      !! diagnostic running.  Lists the registered names on abort.
      class(ocean_diag_t), intent(inout) :: this
      character(len=*), intent(in) :: name
      integer :: i
      character(len=1024) :: avail

      do i = 1, this%nvars
         if (trim(this%vars(i)%name) == trim(name)) then
            this%vars(i)%enabled = .false.
            return
         end if
      end do

      avail = ""
      do i = 1, this%nvars
         avail = trim(avail)//" "//trim(this%vars(i)%name)
      end do
      call logger%error("ocean_diag%disable: no registered diagnostic named '"// &
                        trim(name)//"' — registered:"//trim(avail))
      error stop "ocean_diag%disable: unknown diagnostic name"
   end subroutine ocean_diag_disable

   pure function ocean_diag_is_registered(this, name) result(yes)
      !! `.true.` iff a diagnostic named `name` is registered (enabled or
      !! not).  Registration state only — says nothing about whether it
      !! will actually fire (see `enabled`); a `disable`d diagnostic is
      !! still registered and this returns `.true.` for it.
      class(ocean_diag_t), intent(in) :: this
      character(len=*), intent(in) :: name
      logical :: yes
      integer :: i
      yes = .false.
      do i = 1, this%nvars
         if (trim(this%vars(i)%name) == trim(name)) then
            yes = .true.
            return
         end if
      end do
   end function ocean_diag_is_registered

   pure subroutine reset_accumulator(v)
      !! Zero (MEAN), -huge (MAX), or +huge (MIN) the accumulator —
      !! before the first sample of a window.  Runs on device
      !! via the flat-impl shim because `v%accumulator` is reached
      !! through the `vars(:)` array-of-derived-types indirection that
      !! NVHPC can't follow inside a `do concurrent`.
      type(diag_var_t), intent(inout) :: v
      real(wp) :: seed
      if (.not. allocated(v%accumulator)) return
      select case (v%time_op)
      case (DIAG_OP_MAX)
         seed = -huge(0.0_wp)
      case (DIAG_OP_MIN)
         seed = huge(0.0_wp)
      case default
         seed = 0.0_wp
      end select
      call fill_buffer_impl(v%accumulator, seed)
   end subroutine reset_accumulator

   pure subroutine fill_buffer_impl(buf, val)
       !! Device-side scalar fill, used by `reset_accumulator`.
      ! assumed-shape-ok: diag accumulator reset — fires once per output frame.
      real(wp), intent(inout) :: buf(:, :, :)
      real(wp), intent(in)    :: val
      integer :: i, j, k, nx, ny, nz
      nx = size(buf, 1)
      ny = size(buf, 2)
      nz = size(buf, 3)
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         buf(i, j, k) = val
      end do
   end subroutine fill_buffer_impl

   subroutine ocean_diag_set_output_z_levels(this, z, ierr)
      !! Configure the fixed-z output grid.  Stored copy; the original
      !! `z` array is not retained.  Must be called BEFORE any
      !! `register` with `output_vgrid == DIAG_VGRID_Z_FIXED` so the
      !! manager knows the output buffer shape.
      class(ocean_diag_t), intent(inout) :: this
      real(wp), intent(in) :: z(:)
      integer, intent(out), optional :: ierr
          !! Always `OCEAN_STATUS_OK`: any number of levels is accepted (the remaps size their
          !! column workspace from it).  Kept for the callers' status plumbing.
      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. this%is_init) return
      if (allocated(this%z_out)) deallocate (this%z_out)
      this%nz_out = size(z)
      allocate (this%z_out(this%nz_out), source=z)
   end subroutine ocean_diag_set_output_z_levels

   subroutine ocean_diag_set_output_density_levels(this, rho, ierr)
      !! Configure the isopycnal (DENSITY) output grid — monotone-increasing
      !! target potential densities (kg/m³).  Stored copy; must be called
      !! BEFORE any `register` with `output_vgrid == DIAG_VGRID_DENSITY` so
      !! the manager knows the output buffer shape (one cell per target).
      class(ocean_diag_t), intent(inout) :: this
      real(wp), intent(in) :: rho(:)
      integer, intent(out), optional :: ierr
      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. this%is_init) return
      if (allocated(this%rho_out)) deallocate (this%rho_out)
      this%n_rho_out = size(rho)
      allocate (this%rho_out(this%n_rho_out), source=rho)
   end subroutine ocean_diag_set_output_density_levels

   subroutine ocean_diag_set_output_sigma_levels(this, sigma, ierr)
      !! Configure the terrain-following (SIGMA) output grid — cumulative
      !! sigma fractions (0..1, monotone shallow->deep).  Stored copy; must
      !! be called BEFORE any `register` with `output_vgrid ==
      !! DIAG_VGRID_SIGMA` so the manager knows the output buffer shape.
      class(ocean_diag_t), intent(inout) :: this
      real(wp), intent(in) :: sigma(:)
      integer, intent(out), optional :: ierr
      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. this%is_init) return
      if (allocated(this%sigma_out)) deallocate (this%sigma_out)
      this%n_sigma_out = size(sigma)
      allocate (this%sigma_out(this%n_sigma_out), source=sigma)
   end subroutine ocean_diag_set_output_sigma_levels

   subroutine ocean_diag_set_output_zstar_levels(this, zstar, ierr)
      !! Configure the SSH-tracking (ZSTAR) output grid — reference interface
      !! depths (m, positive-down, monotone shallow->deep; deepest = H_ref).
      !! Stored copy; must be called BEFORE any `register` with
      !! `output_vgrid == DIAG_VGRID_ZSTAR` so the manager knows the buffer
      !! shape.
      class(ocean_diag_t), intent(inout) :: this
      real(wp), intent(in) :: zstar(:)
      integer, intent(out), optional :: ierr
      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. this%is_init) return
      if (allocated(this%zstar_out)) deallocate (this%zstar_out)
      this%n_zstar_out = size(zstar)
      allocate (this%zstar_out(this%n_zstar_out), source=zstar)
   end subroutine ocean_diag_set_output_zstar_levels

   subroutine ocean_diag_step(this, state_handle, dt, t, slow_changes_next)
      !! Advance every registered variable. INSTANT fills once when `dt_accum >= dt_out` and emits;
      !! MEAN / INTEGRAL / MAX / MIN fold a sample every step (after the remap, if there is one) and
      !! emit and reset when the window closes. Stamps (CF-1.8): MEAN and INTEGRAL at the window
      !! centre, the others at its end. The console line counts finite cells only.
      !!
      !! With `sample_slow_once`, a `thermo_paced` field is constant between thermo steps, so it is
      !! sampled once, on the last step before it changes or when the window closes, and folded with
      !! the time that sample stands for. The mean is the same to round-off, MAX and MIN exactly.
      class(ocean_diag_t), intent(inout), target :: this
      class(*), intent(in) :: state_handle
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: t
      logical, intent(in), optional :: slow_changes_next
         !! The next step is a thermodynamic step. Absent: every field is sampled every step.
      integer :: i, n_valid, n_total
      real(wp) :: vmin, vmax, vmean, t_emit
      logical :: fire, month_end, hold_slow
      character(len=256) :: line
      character(len=64) :: missing_tag
      logical :: grouped(this%nvars)
         !! This step's sample is already in the mean (`fold_groups`).
      real(wp), pointer, contiguous :: out(:, :, :), layer(:, :, :)
         !! The current variable's sample: shared work arrays, or its own buffers before `enter_data`.

      if (.not. this%is_init) return
      if (.not. this%enabled) return

      hold_slow = .false.
      if (present(slow_changes_next)) hold_slow = this%sample_slow_once .and. .not. slow_changes_next

      ! Calendar-month variables fire on the first step that reaches a month boundary, found from `t`
      ! and `start_date`, never from `dt_accum`: no drift, and a resumed run stays on the calendar.
      month_end = .false.
      if (this%has_start_date) then
         if (this%t_month_end < 0.0_wp) then
            this%t_month_end = next_month_start(t - dt + MONTH_END_TOL, this%start_date)
         end if
         month_end = t + MONTH_END_TOL >= this%t_month_end
         if (month_end) this%t_month_end = next_month_start(t + MONTH_END_TOL, this%start_date)
      end if

      call fold_groups(this, state_handle, dt, grouped)

      do i = 1, this%nvars
         associate (v => this%vars(i))
            v%dt_accum = v%dt_accum + dt
            if (cadence_is_monthly(v%dt_out)) then
               if (.not. this%has_start_date) error stop "ocean_diag%step: monthly output needs a start date"
               fire = month_end
            else
               fire = (v%dt_accum + 1.0e-9_wp >= v%dt_out)
            end if

            if (.not. associated(v%fill)) cycle
            if (.not. v%enabled) cycle

            layer => null()
            if (v%work_out > 0) then
               out => this%work(v%work_out)%a
               if (v%work_layer > 0) layer => this%work(v%work_layer)%a
            else
               out => this%vars(i)%output_buffer
               if (allocated(v%layer_buffer)) layer => this%vars(i)%layer_buffer
            end if

            select case (v%time_op)
            case (DIAG_OP_INSTANT)
               if (.not. fire) cycle
               call fill_and_remap(v, out, layer, state_handle, this%z_out, this%rho_out, &
                                   this%sigma_out, this%zstar_out)
            case (DIAG_OP_MEAN, DIAG_OP_INTEGRAL, DIAG_OP_MAX, DIAG_OP_MIN)
               v%dt_pending = v%dt_pending + dt
               if (v%thermo_paced .and. hold_slow .and. .not. fire) cycle
               if (.not. grouped(i)) then
                  call fill_and_remap(v, out, layer, state_handle, this%z_out, this%rho_out, &
                                      this%sigma_out, this%zstar_out)
                  call fold_sample(v, out, v%dt_pending)
               end if
               v%dt_pending = 0.0_wp
               if (.not. fire) cycle
               call finalise_accumulator(v, out)
            case default
               error stop "ocean_diag%step: unknown v%time_op"
            end select

            select case (v%time_op)
            case (DIAG_OP_MEAN, DIAG_OP_INTEGRAL)
               t_emit = t - 0.5_wp*v%dt_accum
            case default
               t_emit = t
            end select

            ! Statistics first, where the data already is. On a GPU build the buffer is
            ! device-resident, so one fused device reduction returns a few scalars instead of
            ! three host passes. Without device residency (unit tests that skip `enter_data`)
            ! the host path is the only correct one (a device read of an unmapped buffer under
            ! `-gpu=mem:separate` returns garbage). Both skip the NaN missing-data sentinel; see
            ! `diag_field_stats`.
            call diag_field_stats(out, this%on_device, &
                                  vmin, vmax, vmean, n_valid, n_total)

            ! The NetCDF write below needs the array on the host; `if_present` keeps unit tests
            ! that skip `enter_data` working.
            !$acc update self(out) if_present
            if (v%work_out > 0) v%output_buffer = out
            v%fire_count = v%fire_count + 1
            write (line, "(A,F12.2,A,A,A,A,A,ES13.5,A,ES13.5,A,ES13.5)") &
               "[diag] t=", t_emit, " ", trim(v%name), " [", trim(v%units), &
               "]  min=", vmin, "  max=", vmax, "  mean=", vmean
            ! Only appended when cells were actually excluded.
            if (n_valid < n_total) then
               write (missing_tag, "(A,I0,A,I0)") "  missing=", n_total - n_valid, &
                  "/", n_total
               line = trim(line)//trim(missing_tag)
            end if
            call logger%info(trim(line))
            if (associated(this%emit_post_fire)) then
               call this%emit_post_fire(this, i, t_emit)
            end if
            v%dt_accum = 0.0_wp
            v%n_accum = 0
         end associate
      end do
      this%dt_last_eval = t
   end subroutine ocean_diag_step

   pure subroutine diag_field_stats(buf, on_device, vmin, vmax, vmean, n_valid, n_total)
       !! Min / max / mean of one diagnostic buffer for the `[diag]` console line, over finite
       !! cells only. NaN is the "no water here" sentinel (land columns, and ZSTAR_FULL bed layers
       !! pinched out below `zstar_h_min`); 0 degC / 0 PSU are legal values, so not zero. The mean
       !! divides by `n_valid`, not the array size. Unguarded `minval`/`maxval`/`sum` are not
       !! portable: NaN-false comparisons hide NaN from min/max while `sum` propagates it, and
       !! nvfortran may lower an unguarded `min`/`max` to a NaN-blind select (clamps launder NaN).
       !!
       !! `n_valid == n_total` takes the unmasked intrinsics. `n_valid == 0` reports
       !! `DIAG_MISSING_VALUE` for all three, not the reduction seeds or a legal-looking zero.
      real(wp), intent(in) :: buf(:, :, :)  ! assumed-shape-ok: diag emit — cadence-bounded
      logical, intent(in) :: on_device
         !! `.true.` when `buf` is device-resident, so the fused device
         !! reduction is the correct (and only correct) reader — a host
         !! read of a mapped buffer under `-gpu=mem:separate` is stale.
      real(wp), intent(out) :: vmin, vmax, vmean
      integer, intent(out) :: n_valid, n_total
      real(wp) :: vsum

      n_total = size(buf)
      if (on_device) then
         call diag_reduce_stats(buf, size(buf, 1), size(buf, 2), size(buf, 3), &
                                vmin, vmax, vsum, n_valid)
      else
         n_valid = count(ieee_is_finite(buf))
         if (n_valid == n_total) then
            vmin = minval(buf)
            vmax = maxval(buf)
            vsum = sum(buf)
         else
            vmin = minval(buf, mask=ieee_is_finite(buf))
            vmax = maxval(buf, mask=ieee_is_finite(buf))
            vsum = sum(buf, mask=ieee_is_finite(buf))
         end if
      end if

      if (n_valid > 0) then
         vmean = vsum/real(n_valid, wp)
      else
         vmin = DIAG_MISSING_VALUE
         vmax = DIAG_MISSING_VALUE
         vmean = DIAG_MISSING_VALUE
      end if
   end subroutine diag_field_stats

   pure subroutine diag_reduce_stats(buf, n1, n2, n3, vmin, vmax, vsum, n_valid)
       !! Whole-array min / max / sum of a diagnostic buffer in ONE pass over FINITE cells only,
       !! as a single `do concurrent ... reduce` so a GPU build runs where the buffer lives.
       !!
       !! NaN is the missing-data sentinel, so each cell is `ieee_is_finite`-guarded and `n_valid`
       !! counts contributors; the caller divides the sum by it. NaN-false comparisons alone leave
       !! `sum` poisoned, and nvfortran may lower an unguarded `min`/`max` to a NaN-blind select.
       !!
       !! `n_valid == 0` leaves the `+huge` / `-huge` / `0` seeds; the caller substitutes sentinel.
       !! Call only when the buffer is device-resident on a GPU build (`ocean_diag_t%on_device`).
      integer, intent(in) :: n1, n2, n3
      real(wp), intent(in) :: buf(n1, n2, n3)
      real(wp), intent(out) :: vmin, vmax, vsum
      integer, intent(out), optional :: n_valid
          !! Number of finite cells folded in.
      integer :: i, j, k, nv
      vmin = huge(1.0_wp)
      vmax = -huge(1.0_wp)
      vsum = 0.0_wp
      nv = 0
      do concurrent(k=1:n3, j=1:n2, i=1:n1) reduce(min:vmin) reduce(max:vmax) &
         reduce(+:vsum) reduce(+:nv)
         if (ieee_is_finite(buf(i, j, k))) then
            vmin = min(vmin, buf(i, j, k))
            vmax = max(vmax, buf(i, j, k))
            vsum = vsum + buf(i, j, k)
            nv = nv + 1
         end if
      end do
      if (present(n_valid)) n_valid = nv
   end subroutine diag_reduce_stats

   subroutine fold_groups(this, state_handle, dt, grouped)
      !! Sample the variables that share `group_remap` up to `GROUP_MAX` at a time.  The remap
      !! reads the same thickness and depths for each of them, so one pass for several costs little
      !! more than for one.  `grouped(i)` tells `ocean_diag_step` that variable `i` is folded.
      type(ocean_diag_t), intent(inout), target :: this
      class(*), intent(in) :: state_handle
      real(wp), intent(in) :: dt
      logical, intent(out) :: grouped(:)
      integer :: i, k, nf, ids(GROUP_MAX)
      logical :: done

      grouped = .false.
      if (.not. allocated(this%group)) return
      nf = 0
      do i = 1, this%nvars + 1
         if (i <= this%nvars) then
            if (.not. can_group(this, i)) cycle
            if (any(shape(this%vars(i)%layer_buffer) /= shape(this%group(1)%a))) cycle
            nf = nf + 1
            ids(nf) = i
            if (nf < GROUP_MAX) cycle
         end if
         if (nf < 2) exit   ! a single field left over takes the ordinary path
         ids(nf + 1:) = ids(1)
         do k = 1, nf
            call this%vars(ids(k))%fill(state_handle, this%group(k)%a)
            if (this%vars(ids(k))%n_accum == 0) call reset_accumulator(this%vars(ids(k)))
         end do
         call fold_group_call(this, state_handle, nf, dt, ids, done)
         if (.not. done) return
         do k = 1, nf
            this%vars(ids(k))%n_accum = this%vars(ids(k))%n_accum + 1
            grouped(ids(k)) = .true.
         end do
         nf = 0
      end do
   end subroutine fold_groups

   subroutine fold_group_call(this, state_handle, nf, dt, ids, done)
      !! `fold_group` on the means of variables `ids(1:nf)`.  The places past `nf` get a shared work
      !! array of the same shape, which the kernel does not touch.
      type(ocean_diag_t), intent(inout), target :: this
      class(*), intent(in) :: state_handle
      integer, intent(in) :: nf, ids(GROUP_MAX)
      real(wp), intent(in) :: dt
      logical, intent(out) :: done
      real(wp), pointer, contiguous :: a3(:, :, :), a4(:, :, :)

      a3 => this%work(this%vars(ids(1))%work_out)%a
      a4 => a3
      if (nf >= 3) a3 => this%vars(ids(3))%accumulator
      if (nf >= 4) a4 => this%vars(ids(4))%accumulator
      call this%fold_group(state_handle, this%z_out, nf, this%group(1)%a, this%group(2)%a, &
                           this%group(3)%a, this%group(4)%a, dt, this%vars(ids(1))%accumulator, &
                           this%vars(ids(2))%accumulator, a3, a4, done)
   end subroutine fold_group_call

   subroutine fill_and_remap(v, out, layer, state_handle, z_out, rho_out, sigma_out, zstar_out)
      !! Invoke the var's `fill` (and `remap` if non-LAYER) so
      !! `out` holds the current sample.  The accumulation
      !! / log emission step consumes `out` after this.
      !!
      !! The single target-levels array the `remap` proc receives is
      !! selected by the var's `output_vgrid`: Z_FIXED gets the z-level
      !! depths (`z_out`), DENSITY the isopycnal targets (`rho_out`), SIGMA
      !! the sigma fractions (`sigma_out`), ZSTAR the reference depths
      !! (`zstar_out`); other non-LAYER vgrids fall back to `z_out`.
      type(diag_var_t), intent(inout) :: v
      real(wp), pointer, contiguous, intent(in) :: out(:, :, :), layer(:, :, :)
      class(*), intent(in) :: state_handle
      ! Allocatable so an unconfigured (unallocated) target array is a legal actual argument: the
      ! select case below dereferences only the array matching the var's output_vgrid.
      ! (Non-allocatable dummies would make an unallocated actual undefined, F2018 15.5.2.4.)
      real(wp), intent(in), allocatable :: z_out(:)
      real(wp), intent(in), allocatable :: rho_out(:)
      real(wp), intent(in), allocatable :: sigma_out(:)
      real(wp), intent(in), allocatable :: zstar_out(:)
      if (v%output_vgrid == DIAG_VGRID_LAYER) then
         call v%fill(state_handle, out)
      else
         call v%fill(state_handle, layer)
         if (associated(v%remap)) then
            select case (v%output_vgrid)
            case (DIAG_VGRID_DENSITY)
               call v%remap(state_handle, rho_out, layer, out, &
                            v%is_extensive)
            case (DIAG_VGRID_SIGMA)
               call v%remap(state_handle, sigma_out, layer, out, &
                            v%is_extensive)
            case (DIAG_VGRID_ZSTAR)
               call v%remap(state_handle, zstar_out, layer, out, &
                            v%is_extensive)
            case default
               call v%remap(state_handle, z_out, layer, out, &
                            v%is_extensive)
            end select
         else
            ! Identity passthrough when a non-LAYER output vgrid has no remap proc: device-side
            ! copy, both buffers being device-resident.
            call finalise_copy_impl(out, layer)
         end if
      end if
   end subroutine fill_and_remap

   subroutine fold_sample(v, out, dt)
      !! Combine the current `out` sample into `accumulator` per `time_op`.
      !! MEAN and INTEGRAL fold dt-weighted (`accumulator += sample · dt`): `(1/T) ∫ f dt` and
      !! `∫ f dt`; fixed `dt` matches a count-weighted sum. MAX / MIN are dt-independent.
      !!
      !! With `v%mask` allocated, the sample is multiplied by the mask weight (broadcast across z)
      !! before folding, so zero-weight cells add nothing to MEAN / INTEGRAL. MAX / MIN take masked
      !! cells as `-huge` / `+huge` so they never win.
      !!
      !! One `DIAG_MISSING_VALUE` sample makes the cell missing for the whole window: the sentinel
      !! is not data, and added to a sum it gave means of order 1e18 beside the bed.
      type(diag_var_t), intent(inout) :: v
      real(wp), pointer, contiguous, intent(in) :: out(:, :, :)
      real(wp), intent(in) :: dt
      if (.not. allocated(v%accumulator)) return
      if (v%n_accum == 0) call reset_accumulator(v)
      if (allocated(v%mask)) then
         call fold_sample_masked_impl(v%accumulator, out, &
                                      v%mask%weight, v%mask%nx, v%mask%ny, &
                                      dt, v%time_op)
      else
         call fold_sample_unmasked_impl(v%accumulator, out, &
                                        dt, v%time_op)
      end if
      v%n_accum = v%n_accum + 1
   end subroutine fold_sample

   pure subroutine fold_sample_unmasked_impl(accum, out, dt, time_op)
      !! Whole-buffer fold without a region mask.  One `do concurrent`
      !! per op so the compiler can specialise — case-inside-loop blocks
      !! NVHPC device codegen.
      ! assumed-shape-ok: diag fold — fires once per output frame (cadence-bounded).
      real(wp), intent(inout) :: accum(:, :, :)
      real(wp), intent(in)    :: out(:, :, :)  ! assumed-shape-ok: diag fold — cadence-bounded
      real(wp), intent(in)    :: dt
      integer, intent(in)    :: time_op
      integer :: i, j, k, nx, ny, nz
      nx = size(accum, 1)
      ny = size(accum, 2)
      nz = size(accum, 3)
      select case (time_op)
      case (DIAG_OP_MEAN, DIAG_OP_INTEGRAL)
         do concurrent(k=1:nz, j=1:ny, i=1:nx)
            if (is_missing(out(i, j, k)) .or. is_missing(accum(i, j, k))) then
               accum(i, j, k) = DIAG_MISSING_VALUE
            else
               accum(i, j, k) = accum(i, j, k) + out(i, j, k)*dt
            end if
         end do
      case (DIAG_OP_MAX)
         do concurrent(k=1:nz, j=1:ny, i=1:nx)
            if (is_missing(out(i, j, k)) .or. is_missing(accum(i, j, k))) then
               accum(i, j, k) = DIAG_MISSING_VALUE
            else
               accum(i, j, k) = max(accum(i, j, k), out(i, j, k))
            end if
         end do
      case (DIAG_OP_MIN)
         do concurrent(k=1:nz, j=1:ny, i=1:nx)
            if (is_missing(out(i, j, k)) .or. is_missing(accum(i, j, k))) then
               accum(i, j, k) = DIAG_MISSING_VALUE
            else
               accum(i, j, k) = min(accum(i, j, k), out(i, j, k))
            end if
         end do
      case default
         ! INSTANT and unknown ops don't accumulate; `fold_sample` already returns early when
         ! `accumulator` is unallocated (the INSTANT path), so an unknown op is a defensive no-op.
      end select
   end subroutine fold_sample_unmasked_impl

   pure subroutine fold_sample_masked_impl(accum, out, weight, mask_nx, mask_ny, &
                                           dt, time_op)
      !! Masked fold — multiplies sample by `weight(i, j)` before folding.
      !! MAX/MIN treat `weight == 0` as "don't update" so masked-out cells
      !! keep their seed value.  Loop bounds clip to whichever extent is
      !! smaller (accumulator vs mask) so an undersized mask doesn't OOB.
      ! assumed-shape-ok: diag fold — fires once per output frame (cadence-bounded).
      real(wp), intent(inout) :: accum(:, :, :)
      real(wp), intent(in)    :: out(:, :, :)  ! assumed-shape-ok: diag fold — cadence-bounded
      real(wp), intent(in)    :: weight(:, :)  ! assumed-shape-ok: diag fold — cadence-bounded
      integer, intent(in)    :: mask_nx, mask_ny
      real(wp), intent(in)    :: dt
      integer, intent(in)    :: time_op
      integer :: i, j, k, nx, ny, nz
      real(wp) :: w
      nx = min(size(accum, 1), mask_nx)
      ny = min(size(accum, 2), mask_ny)
      nz = size(accum, 3)
      select case (time_op)
      case (DIAG_OP_MEAN, DIAG_OP_INTEGRAL)
         do concurrent(k=1:nz, j=1:ny, i=1:nx)
            if ((weight(i, j) > 0.0_wp .and. is_missing(out(i, j, k))) .or. &
                is_missing(accum(i, j, k))) then
               accum(i, j, k) = DIAG_MISSING_VALUE
            else
               accum(i, j, k) = accum(i, j, k) + &
                                weight(i, j)*out(i, j, k)*dt
            end if
         end do
      case (DIAG_OP_MAX)
         do concurrent(k=1:nz, j=1:ny, i=1:nx) &
            local(w)
            w = weight(i, j)
            if (w > 0.0_wp) then
               if (is_missing(out(i, j, k)) .or. is_missing(accum(i, j, k))) then
                  accum(i, j, k) = DIAG_MISSING_VALUE
               else
                  accum(i, j, k) = max(accum(i, j, k), out(i, j, k))
               end if
            end if
         end do
      case (DIAG_OP_MIN)
         do concurrent(k=1:nz, j=1:ny, i=1:nx) &
            local(w)
            w = weight(i, j)
            if (w > 0.0_wp) then
               if (is_missing(out(i, j, k)) .or. is_missing(accum(i, j, k))) then
                  accum(i, j, k) = DIAG_MISSING_VALUE
               else
                  accum(i, j, k) = min(accum(i, j, k), out(i, j, k))
               end if
            end if
         end do
      case default
         ! INSTANT and unknown ops don't accumulate (caller-gated).
      end select
   end subroutine fold_sample_masked_impl

   pure elemental function is_missing(x) result(yes)
      !$acc routine seq
      !! Is `x` the missing-value sentinel? NaN is not: it spreads through a sum by itself.
      real(wp), intent(in) :: x
      logical :: yes
      yes = (x == DIAG_MISSING_VALUE)
   end function is_missing

   subroutine finalise_accumulator(v, out)
      !! Copy the accumulator into `out`.  Called at
      !! cadence-fire BEFORE log / NetCDF emission consumes
      !! `out`.
      !!
      !! MEAN     -> `accumulator / dt_accum`  (dt-weighted time mean)
      !! INTEGRAL -> `accumulator`             (raw cumulative integral)
      !! MAX/MIN  -> `accumulator`             (running extremum; NaN where no sample was finite)
      type(diag_var_t), intent(inout) :: v
      real(wp), pointer, contiguous, intent(in) :: out(:, :, :)
      real(wp), parameter :: TINY_DT = 1.0e-12_wp
      if (.not. allocated(v%accumulator)) return
      if (v%n_accum == 0) return
      select case (v%time_op)
      case (DIAG_OP_MEAN)
         if (v%dt_accum < TINY_DT) return
         call finalise_scale_impl(out, v%accumulator, &
                                  1.0_wp/v%dt_accum)
      case (DIAG_OP_INTEGRAL)
         call finalise_copy_impl(out, v%accumulator)
      case (DIAG_OP_MAX, DIAG_OP_MIN)
         call finalise_extremum_impl(size(v%accumulator, 1), size(v%accumulator, 2), size(v%accumulator, 3), &
                                     out, v%accumulator, ieee_value(0.0_wp, ieee_quiet_nan))
      case default
         return
      end select
   end subroutine finalise_accumulator

   pure subroutine finalise_scale_impl(out, accum, scale_factor)
      !! Device-side `out = accum * scale_factor`.  Used for MEAN
      !! finalise where `scale_factor = 1/dt_accum`.
      !!
       !! Local var named `scale_factor` (not `scale`) to dodge the NVHPC 26.3 intrinsic-shadow
       !! bug.
      ! assumed-shape-ok: diag finalise — fires once per output frame (cadence-bounded).
      real(wp), intent(inout) :: out(:, :, :)
      real(wp), intent(in)    :: accum(:, :, :)  ! assumed-shape-ok: diag finalise — cadence-bounded
      real(wp), intent(in)    :: scale_factor
      integer :: i, j, k, nx, ny, nz
      nx = size(out, 1)
      ny = size(out, 2)
      nz = size(out, 3)
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         if (is_missing(accum(i, j, k))) then
            out(i, j, k) = DIAG_MISSING_VALUE
         else
            out(i, j, k) = accum(i, j, k)*scale_factor
         end if
      end do
   end subroutine finalise_scale_impl

   pure subroutine finalise_extremum_impl(nx, ny, nz, out, accum, no_sample)
      !! Device-side copy of a running extremum. A cell still at its `-huge` / `+huge` seed (land,
      !! or outside the region mask) becomes `no_sample`; in single precision it read as infinity.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(inout) :: out(nx, ny, nz)
      real(wp), intent(in) :: accum(nx, ny, nz)
      real(wp), intent(in) :: no_sample
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         if (abs(accum(i, j, k)) >= huge(0.0_wp)) then
            out(i, j, k) = no_sample
         else
            out(i, j, k) = accum(i, j, k)
         end if
      end do
   end subroutine finalise_extremum_impl

   pure subroutine finalise_copy_impl(out, accum)
      ! assumed-shape-ok: diag finalise — fires once per output frame (cadence-bounded).
      real(wp), intent(inout) :: out(:, :, :)
      real(wp), intent(in)    :: accum(:, :, :)  ! assumed-shape-ok: diag finalise — cadence-bounded
      integer :: i, j, k, nx, ny, nz
      nx = size(out, 1)
      ny = size(out, 2)
      nz = size(out, 3)
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         out(i, j, k) = accum(i, j, k)
      end do
   end subroutine finalise_copy_impl

   pure function diag_var_bytes(this) result(nbytes)
       !! Counted allocatable footprint of ONE registered diagnostic (0 for every unallocated
       !! buffer): the two host buffers, and the accumulator and mask, which are device-mapped. Conditionality
       !! rides `arr_bytes`: `layer_buffer` is allocated only when `output_vgrid /= LAYER`,
       !! `accumulator` only when `time_op /= INSTANT`, `mask` only when a region was supplied at
       !! register time.
      class(diag_var_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%output_buffer) &
               + arr_bytes(this%layer_buffer) &
               + arr_bytes(this%accumulator)
      if (allocated(this%mask)) nbytes = nbytes + this%mask%bytes()
   end function diag_var_bytes

   pure function diag_work_bytes(this) result(nbytes)
      !! Counted allocatable footprint of one shared device work array.
      class(diag_work_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%a)
   end function diag_work_bytes

   pure function ocean_diag_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the diagnostics slot: the flat
      !! remap-level arrays, the host NetCDF staging buffer, AND the
      !! per-variable registry buffers (0 when unallocated).  One
      !! arr_bytes term per array — add a term here when a new allocatable
      !! joins the type; new `diag_var_t` buffers go in `diag_var_bytes`.
      class(ocean_diag_t), intent(in) :: this
      integer(int64) :: nbytes
      integer :: i
      nbytes = arr_bytes(this%z_out) &
               + arr_bytes(this%rho_out) &
               + arr_bytes(this%sigma_out) &
               + arr_bytes(this%zstar_out) &
               + arr_bytes(this%send_buf)
      ! `nc_stream%stage` is real32, which `arr_bytes` (real(wp) only) does not cover: counted
      ! inline at 4 bytes/element. Unallocated on the default double-precision stream.
      if (allocated(this%nc_stream%stage)) then
         nbytes = nbytes + 4_int64*int(size(this%nc_stream%stage), int64)
      end if
      ! Registry: `nvars` live entries out of `nvars_max` capacity; bound the loop by `nvars` so
      ! the term tracks what is registered (and mapped).
      if (allocated(this%vars)) then
         do i = 1, min(this%nvars, size(this%vars))
            nbytes = nbytes + this%vars(i)%bytes()
         end do
      end if
      if (allocated(this%work)) then
         do i = 1, size(this%work)
            nbytes = nbytes + this%work(i)%bytes()
         end do
      end if
      if (allocated(this%group)) then
         do i = 1, size(this%group)
            nbytes = nbytes + this%group(i)%bytes()
         end do
      end if
   end function ocean_diag_bytes

end module rdb_ocean_diag
