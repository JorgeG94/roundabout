!! Sea-ice horizontal transport step of the CICE-port scheme: checks, pack,
!! upwind or incremental-remapping advection, conservation test, unpack,
!! post-transport state update.
module rdb_ice_transport_cice
   !! Roundabout-original driver (no upstream ancestry; the kernels it calls
   !! carry their own attribution).  Donor-cell advection: Lipscomb and Hunke
   !! (2004, Mon. Wea. Rev. 132 1341) for the tracer hierarchy it carries; the
   !! remap branch is the incremental remapping of Dukowicz and Baumgardner
   !! (2000, J. Comput. Phys. 160 318) and Lipscomb and Hunke (2004).
   !!
   !! **What one call does** (`ice_step_transport`, in this order; every step
   !! is one device launch over the cells, no host loop over cells, no
   !! transfer of fields):
   !!
   !! 0. host: the configuration (`advection`, counts, range, tracer table) is
   !!    checked before any launch;
   !! 1. ALWAYS: face copy + CFL check on the velocities (a face displacement
   !!    above the narrower of its two cells, either sign, is an error, never
   !!    clamped);
   !! 2. pack the state into the workspace (`transport_pack`, with
   !!    `thick_floor = UPWIND_THICK_FLOOR`: the volume of a category of
   !!    negligible area is carried, as the reference's extensive fields do);
   !! 3. non-finite and negative-area entry checks on the packed fields (per
   !!    cell; always when the pack counted a non-finite value, and under
   !!    `transport_check`), and under `transport_check` the EFP conservation
   !!    sums "before" and the monotonicity bounds (only if the workspace was
   !!    built `want_bounds`);
   !! 4. if any entry check fired: STOP here (the state was never written);
   !! 5. advection into the second workspace: `advection = "upwind"` runs
   !!    `rdb_ice_upwind` (one launch); `advection = "remap"` runs
   !!    `rdb_ice_remap_flux::remap_advect` (departure geometry once, the
   !!    reconstruction, then per category batch the edge fluxes and the update;
   !!    five launches per category batch plus nine once), see below;
   !! 6. the advection counts non-finite new products and new areas below
   !!    `-puny`; when it counted any, and under `transport_check`, the per-cell
   !!    checks run on the result; under `transport_check` also the EFP sums
   !!    "after", their comparison and the monotonicity check;
   !! 7. if any fatal bit fired: STOP (the state is untouched: the advection
   !!    wrote only the second workspace);
   !! 8. unpack over the owned cells, then `upwind_empty_tsfc`
   !!    (`Tsfc = Tf` on an emptied category, `0` on land);
   !! 9. the post step selected by `post`:
   !!    `ICE_TRANSPORT_POST_NONE` (state only; aggregates stale),
   !!    `ICE_TRANSPORT_POST_AGGREGATE` (`ice_aggregate_state_impl`: `aice`,
   !!    `vice`, `vsno`, and `aice0 = max(1 - aice, 0)`) or
   !!    `ICE_TRANSPORT_POST_CLEANUP` (the clean-up of the ridging step,
   !!    `ice_cleanup_itd_step` with rebin, `limit_aice` and the aggregate).
   !!
   !! **The remap branch.**  It needs the corner metrics of the C grid
   !! (`dxU, dyU, earea, narea, uvm`, the optional trailing arguments; without them
   !! the call is refused with `TRANSPORT_CFG_PARAMS`) and a workspace built with
   !! `init(..., remap = .true.)` (`TRANSPORT_CFG_REMAP` otherwise).  HALO: three
   !! ghost cells (`is >= 4`, `ie <= nx - 3`, likewise in `j`: `TRANSPORT_CFG_RANGE`)
   !! with the state valid on the owned window plus TWO rings (the packed fields are
   !! formed on `is-2:ie+2, js-2:je+2`; the reconstruction reads one ring, the flux
   !! integrals of an owned edge one more), the face velocities and the metrics on the
   !! geometry's documented windows (`rdb_ice_remap_geom`).  The geometry's own error
   !! word (CFL: a departure displacement beyond a corner length, crossing departure
   !! points; non-finite input; the edge flux adjustment not closing) is folded into
   !! `ice_err` and `res%n_geom` counts the cells; a non-finite value in the
   !! reconstruction's read ring, or a land mask other than 0/1, refuses the step.
   !! `hm` must be exactly 0/1.  Memory: the geometry, the reconstruction and the
   !! flux and reconstruction buffers of one category batch (`remap_flux_bytes_max`, default 1 GiB)
   !! on top of the two packed workspaces; `tcw_bytes` reports the total.
   !!
   !! **The reference sequence, and which post step the step driver uses.**
   !! The reference runs transport, then the ridging (which closes the ADVECTED
   !! open-water fraction `aice0` and whose own clean-up removes slivers), then
   !! the aggregate.  The step sequencer therefore calls this driver
   !! with `ICE_TRANSPORT_POST_NONE`, run the ridging on the advected state
   !! (the advected open-water category stays in `aice0`), and aggregate after
   !! it.  `POST_AGGREGATE` before the ridging would replace the open water by
   !! `max(1 - aice, 0)` and so change the closing rate; `POST_CLEANUP` raises
   !! the FATAL `ICE_ERR_AICE_RANGE` bit on every convergent cell (aice above
   !! `1 + puny`, which only the ridging removes).  Both are for tests and
   !! diagnostics, not for the model step.
   !!
   !! **Fatal means "step not taken", and the cell error word says so.**  The
   !! error bits of `rdb_ice_errors` (`ICE_ERR_NONFINITE`,
   !! `_TRANSPORT_CFL`, `_TRANSPORT_NEG_AREA`, `_TRANSPORT_CONSERV`) are ORed
   !! into `ice_err(i,j)` AND into `res%ierr`, with `transport_check` on or
   !! off, so a caller that enforces through the cell error word (`ice_err`
   !! reduction and `ice_err_enforce`) never sees a silently skipped
   !! transport: a refused step has `res%stepped = .false.` and at least one
   !! cell bit.  With the checks off the attribution is by cell of the result
   !! (a NaN velocity marks the cells it reached), not of the first offence.
   !! A CFL violation is counted (`res%n_cfl` cells), never clamped.  A NaN
   !! face velocity refuses the step even on a masked (land) face: the
   !! dynamics must hand over finite velocities on every face.
   !!
   !! **What must be valid on entry** (owned range `is:ie, js:je`, one ghost
   !! ring around it, `is >= 2`, `ie <= nx - 1`, likewise in `j`):
   !! the state arrays (`aicen, vicen, vsnon, Tsfcn, qicen, sicen, qsnon`,
   !! `aice0`) over `is-1:ie+1, js-1:je+1` (the ring is a copy of the
   !! neighbour's owned cells: after a halo exchange / periodic wrap /
   !! fold); `u(is:ie+1, js-1:je)` and `v(is-1:ie, js:je+1)` (the owned faces
   !! and the ring faces the CFL check reads; the seam face is stored on both
   !! sides, equal); `HTE, HTN, epm, npm` at `i = is-1:ie`, `j = js-1:je`;
   !! `tarea` over the owned cells; `dxT, dyT` over `is-1:ie+1, js-1:je+1`;
   !! `Tf` and `hm` on the owned cells.  Slivers (`0 < aicen <= puny`) are
   !! allowed: their volume is carried (the reference removes them in the
   !! ridging step's clean-up).  **On exit** the state is advanced on the OWNED
   !! cells only; its ghost ring is the old one and MUST be refreshed (halo
   !! exchange, periodic wrap, fold) before anything reads it.
   !!
   !! **Several ranks and the tripolar fold (D10.6).**  The input arrives with valid
   !! rings (the caller's halos: `ice_halo_category_state` for the category state and
   !! `aice0`, `ice_halo_faces` for the face velocities, the metrics from the ocean's
   !! own halo; two state rings and three metric rings for the remap) and `w%seam`
   !! (`rdb_ice_transport_seam`, bound by `ice_transport_seam_bind`) says what else the
   !! step needs.  (a) EVERY decision is rank-uniform: the counts and the error word
   !! of the CFL check, the pack, the entry checks, the geometry, the reconstruction
   !! input, the result checks and the unpack are summed (OR-ed) over the ranks before
   !! the step goes on or stops, so `res%ierr` and `res%cfg` are the same on every rank
   !! (`res%ledger` stays this rank's owned plain sum, a diagnostic; the conservation ledger books the per-cell record `fw%clip` with the EFP sums instead).  The configuration
   !! verdict (tile range, table, workspace) and the `ok` flags of the conservation sums and
   !! the bounds are reduced too (a refusing or unable tile refuses/disables everywhere).  The
   !! counts `res%n_*` are decomposition-DEPENDENT diagnostics: the CFL check and the entry
   !! checks run over the ghost rings, so a seam face or cell is counted by both ranks, and a
   !! failure with no cell of its own marks the first owned cell of EVERY rank; only their
   !! being zero or not is serial-equal.  (b) the category BATCH is the minimum of the ranks'
   !! capacities (`w%seam%nbatch`, set by `ice_transport_seam_bind`): the fold pairing is a
   !! collective per batch, so tiles of different width (hence different buffers under the
   !! same `transport_buffer_mib`) must still run the same batches.  Binding the seam is
   !! REQUIRED before a multi-rank call;
   !! (c) the EFP sums "before"/"after" are combined bin-wise over the ranks, so the
   !! conservation comparison and `res%worst_rel` are the global ones, bitwise the
   !! same for every layout; (d) at the fold the north fluxes of the fold row are
   !! PAIRED before the update (what leaves a cell enters its mirror cell in the same
   !! bits), locally at `px = 1` and by the ocean's owner-routed fold exchange at
   !! `px > 1`.  Each face flux is otherwise computed by both cells it joins from the
   !! same (halo-exchanged) inputs, so the cross-rank face needs no exchange of fluxes.
   !! Pinned by `test_cice_remap_decomp_mpi` (every px x py layout of 1, 2 and 4 ranks
   !! against the serial run, owned cells bitwise, the fold with `px = 1` and `px > 1`).
   !! Not gated: the `upwind` advection's fold seam (it computes each face flux from
   !! one donor, and its fold row is not paired: `TRANSPORT_CFG_FOLD` refuses it across the fold), and the configuration refusals (range, table) are assumed uniform: a
   !! tile too small for the ring is refused on that rank only.
   !!
   !! **Conservation** is to round-off (one division by the cell area, the
   !! packed-frame re-multiply, possible FMA asymmetry of a face flux on the
   !! device), checked under `transport_check` by
   !! `transport_conservation_compare_floor`: per quantity the change must stay
   !! within `puny` times the quantity, or, for a nearly empty category, within
   !! `puny * (total area) * (the category's mean of that field)` (the area
   !! tracer content of cells whose new area is `<= puny` is dropped by design,
   !! so a relative-only test would fail on categories that hold almost
   !! nothing).  A genuine loss of a non-negligible amount still trips it.
   !!
   !! **Memory.**  Two packed workspaces (`2 x (1 + ntrace*ncat/(ncat+1)) *
   !! (ncat + 1)` fields of the grid), the check scratch (`rows`, `tot`, and
   !! `tmin`/`tmax` only with `want_bounds`) and two face copies; mapped once
   !! (`enter_data`), never allocated per call.
   use, intrinsic :: iso_fortran_env, only: int32, int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
   use rdb_constants, only: wp
   use rdb_efp, only: efp_t, efp_to_real
   use rdb_field_pool, only: field_pool_reserve, field_pool_acquire, field_pool_release
   use rdb_ice_errors, only: ICE_ERR_NONE, ICE_ERR_NONFINITE, ICE_ERR_TRANSPORT_CFL, &
                             ICE_ERR_TRANSPORT_NEG_AREA, ICE_ERR_TRANSPORT_CONSERV
   use rdb_ice_params, only: ice_params_t, ice_transport_params_valid, ICE_ADVECT_REMAP
   use rdb_ice_aggregate, only: ice_aggregate_state_impl
   use rdb_ice_itd_cleanup, only: ice_cleanup_itd_step
   use rdb_ice_transport_pack, only: transport_workspace_t, transport_tracer_table_build, TT_OK, &
                                     transport_pack, transport_unpack
   use rdb_ice_transport_checks, only: transport_check_workspace_t, transport_nquantities, &
                                       transport_check_finite, transport_check_neg_area, transport_check_cfl, &
                                       transport_conserved_sums, transport_bounds, transport_check_monotone
   use rdb_ice_remap_geom, only: remap_geom_workspace_t
   use rdb_ice_transport_seam, only: transport_seam_t, seam_sum_int, seam_sum_one, seam_or_bits, seam_sum_efp, seam_all_true
   use rdb_ice_remap_recon, only: recon_table_ok
   use rdb_ice_remap_recon_batch, only: remap_recon_batch_t
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use rdb_ice_remap_flux, only: remap_flux_workspace_t, remap_ledger_t, remap_flux_bytes_per_index, remap_advect, &
                                 remap_clip_reset, remap_default_nbatch, REMAP_CFG_OK, REMAP_CFG_TABLE, REMAP_CFG_RANGE
   use rdb_ice_upwind, only: upwind_advect, upwind_empty_tsfc, upwind_table_ok, UPWIND_CFG_OK, UPWIND_CFG_DEPEND, &
                             UPWIND_THICK_FLOOR
   implicit none
   private

   public :: ICE_TRANSPORT_POST_NONE, ICE_TRANSPORT_POST_AGGREGATE, ICE_TRANSPORT_POST_CLEANUP
   public :: TRANSPORT_CFG_OK, TRANSPORT_CFG_PARAMS, TRANSPORT_CFG_WORKSPACE, TRANSPORT_CFG_TABLE, TRANSPORT_CFG_RANGE
   public :: TRANSPORT_CFG_REMAP, TRANSPORT_CFG_FOLD, TRANSPORT_REMAP_FLUX_BYTES_MAX
   public :: transport_cice_ws_t, transport_result_t
   public :: ice_step_transport, transport_conservation_compare_floor

   integer, parameter :: ICE_TRANSPORT_POST_NONE = 0
      !! Unpack only.
   integer, parameter :: ICE_TRANSPORT_POST_AGGREGATE = 1
      !! Unpack, then `aice`, `vice`, `vsno`, `aice0 = max(1 - aice, 0)`.
   integer, parameter :: ICE_TRANSPORT_POST_CLEANUP = 2
      !! Unpack, then the small-area / rebin / limiter clean-up with the aggregates.

   integer, parameter :: TRANSPORT_CFG_OK = 0
      !! Call accepted.
   integer, parameter :: TRANSPORT_CFG_PARAMS = 1
      !! `advection` is not one the transport implements, `ncat`/`nilyr`/`nslyr` differ from the workspace's, or
      !! `advection = remap` without the corner metrics (`dxU, dyU, earea, narea, uvm`).
   integer, parameter :: TRANSPORT_CFG_WORKSPACE = 2
      !! The workspace is not initialised / not the shape of the arrays.
   integer, parameter :: TRANSPORT_CFG_TABLE = 3
      !! The tracer table carries a dependent of a parent tracer (not supported by the upwind kernel).
   integer, parameter :: TRANSPORT_CFG_RANGE = 4
      !! The range has no room for the ghost ring (one cell for upwind, THREE for remap).
   integer, parameter :: TRANSPORT_CFG_REMAP = 5
      !! `advection = remap` and the workspace was not built with `remap = .true.`, or the remap refused (land mask not 0/1,
      !! workspaces of different extents).
   integer, parameter :: TRANSPORT_CFG_FOLD = 6
      !! `advection = upwind` across a tripolar fold: its fold-row face flux is not paired (the configure-time refusal
      !! of `ice_config_check` backstopped here for a caller that skips validation).
   integer(int64), parameter :: TRANSPORT_REMAP_FLUX_BYTES_MAX = 1073741824_int64
      !! Default budget of the remap flux and reconstruction buffers (1 GiB): the category batch is the largest that fits.

   type :: transport_cice_ws_t
      !! Persistent buffers of the driver (see the module docstring, Memory).
      logical :: is_init = .false.
      logical :: mapped = .false.
      integer :: nx = 0, ny = 0, ncat = 0, nilyr = 0, nslyr = 0, ntrace = 0, nq = 0
      type(transport_workspace_t) :: a
         !! Packed input.
      type(transport_workspace_t) :: b
         !! Advected output.
      type(transport_check_workspace_t) :: chk
      logical :: remap = .false.
         !! Built with the remap buffers (`gw`, `rw`, `fw`).
      logical :: pooled = .false.
         !! The real buffers of `a`, `b`, `gw`, `rb` and `fw` are views of the shared field pool, taken by
         !! `ice_step_transport` for the call (`rdb_field_pool`): nothing in them survives a call, so the workspace
         !! costs no memory of its own between transport steps.  Default `.false.` (owned, zeroed at init).
      type(remap_geom_workspace_t) :: gw
         !! Departure geometry (category independent, built once per step).
      type(remap_recon_batch_t) :: rb
         !! Reconstruction of one category batch (no stored masks).
      type(remap_flux_workspace_t) :: fw
         !! Flux buffers of one category batch.
      type(efp_t), allocatable :: before(:), after(:)
      real(wp), allocatable :: uE(:, :), vN(:, :)
         !! Face velocities shifted to the T-cell index (`uE(i,j) = u(i+1,j)`) for the CFL check.
      type(transport_seam_t) :: seam
         !! The decomposition: rank-uniform decisions and the fold seam (module `rdb_ice_transport_seam`).
         !! Default one rank, no fold; the owner binds it once at setup, not per call.
   contains
      procedure :: init => tcw_init
      procedure :: enter_data => tcw_enter_data
      procedure :: exit_data => tcw_exit_data
      procedure :: destroy => tcw_destroy
      procedure :: bytes => tcw_bytes
      procedure :: pool_elems => tcw_pool_elems
      procedure :: pool_hold => tcw_pool_hold
      procedure :: pool_drop => tcw_pool_drop
   end type transport_cice_ws_t

   type :: transport_result_t
      !! What one call did (host scalars).
      integer(int32) :: ierr = ICE_ERR_NONE
         !! OR of the global bits raised by the transport checks.
      integer :: cfg = TRANSPORT_CFG_OK
         !! `TRANSPORT_CFG_*`: nonzero means nothing was run.
      logical :: stepped = .false.
         !! The state was advanced.
      integer :: n_cfl = 0
         !! Faces violating the CFL check (check on).
      integer :: n_slivers = 0
         !! Sliver categories at entry (check on).
      integer :: n_nonfinite = 0
         !! Non-finite packed values at entry + non-finite new products (always) plus entry cells (check on).
      integer :: n_neg = 0
         !! Categories with a new area below `-puny` (always) / entry cells (check on).
      integer :: n_mono = 0
         !! Cells outside the monotonicity bound (bounds on).
      real(wp) :: worst_rel = 0.0_wp
         !! Largest relative change of a conserved quantity (check on).
      integer :: worst_q = 0
         !! Index of that quantity.
      logical :: conserv_done = .false.
         !! The conservation comparison ran (check on and the range small enough for the EFP sums).
      integer :: n_launch = 0
         !! Device launches issued by the driver (kernels, not the one-off host work).
      type(remap_ledger_t) :: ledger
         !! Remap: what the update's guards created or dropped (for the conservation ledger).
      integer :: n_geom = 0
         !! Remap: cells whose departure geometry raised a fatal bit (CFL, non-finite, area mismatch).
   end type transport_result_t

contains

   ! ------------------------------------------------------------------
   ! workspace
   ! ------------------------------------------------------------------

   subroutine tcw_init(this, nx, ny, ncat, nilyr, nslyr, want_bounds, ierr, remap, remap_nbatch, remap_flux_bytes_max, ledger, &
                       pooled)
      !! Build the table for `nilyr`/`nslyr`, allocate both packed workspaces
      !! and the check scratch.  `ierr /= 0` (a `TT_ERR_*` or
      !! `TRANSPORT_CFG_*`): nothing is left allocated.  `remap = .true.`
      !! also allocates the incremental-remapping buffers (geometry,
      !! reconstruction, flux); the flux buffers hold `remap_nbatch` category
      !! indices (`1..ncat+1`), by default the largest batch within
      !! `remap_flux_bytes_max` (default `TRANSPORT_REMAP_FLUX_BYTES_MAX`).
      class(transport_cice_ws_t), intent(inout) :: this
      integer, intent(in) :: nx, ny, ncat, nilyr, nslyr
      logical, intent(in) :: want_bounds
      integer, intent(out) :: ierr
      logical, intent(in), optional :: remap
      integer, intent(in), optional :: remap_nbatch
      integer(int64), intent(in), optional :: remap_flux_bytes_max
      logical, intent(in), optional :: ledger
         !! Also the remap's per-cell clip record (`fw%clip`) for the conservation ledger (default off).
      logical, intent(in), optional :: pooled
         !! The real buffers are field-pool views taken per call (default `.false.`: allocated here); reserves
         !! the pool.
      type(transport_workspace_t) :: tmp
      logical :: pool
      integer :: ierr2, nbatch
      integer(int64) :: bmax

      ierr = 0
      call this%destroy()
      ! a fresh decomposition seam: a workspace re-initialised for a new run must not carry the previous run's binding (a
      ! stale `nbatch` skips the bind and with it the fold-buffer reserve)
      this%seam = transport_seam_t()
      if (nslyr /= 1) then
         ierr = TRANSPORT_CFG_PARAMS
         return
      end if
      call transport_tracer_table_build(nilyr, nslyr, tmp%tab)
      if (tmp%tab%ierr /= TT_OK) then
         ierr = tmp%tab%ierr
         return
      end if
      pool = .false.
      if (present(pooled)) pool = pooled
      call this%a%init(nx, ny, ncat, tmp%tab, ierr2, pooled=pool)
      if (ierr2 /= 0) then
         ierr = ierr2
         return
      end if
      call this%b%init(nx, ny, ncat, tmp%tab, ierr2, pooled=pool)
      if (ierr2 /= 0) then
         call this%destroy()
         ierr = ierr2
         return
      end if
      this%nx = nx
      this%ny = ny
      this%ncat = ncat
      this%nilyr = nilyr
      this%nslyr = nslyr
      this%ntrace = tmp%tab%ntrace
      this%nq = transport_nquantities(ncat, this%ntrace)
      call this%chk%init(nx, ny, ncat, this%ntrace, want_bounds)
      allocate (this%before(this%nq), this%after(this%nq))
      allocate (this%uE(nx, ny), this%vN(nx, ny))
      this%uE = 0.0_wp
      this%vN = 0.0_wp
      if (present(remap)) this%remap = remap
      if (this%remap) then
         bmax = TRANSPORT_REMAP_FLUX_BYTES_MAX
         if (present(remap_flux_bytes_max)) bmax = remap_flux_bytes_max
         nbatch = remap_default_nbatch(nx, ny, ncat, this%ntrace, bmax)
         if (present(remap_nbatch)) nbatch = remap_nbatch
         call this%gw%init(nx, ny, pooled=pool)
         call this%rb%init(nx, ny, ncat, this%ntrace, nbatch, ierr2, pooled=pool)
         if (ierr2 == 0) call this%fw%init(nx, ny, ncat, this%ntrace, nbatch, ierr2, ledger=ledger, pooled=pool)
         if (ierr2 /= 0) then
            call this%destroy()
            ierr = TRANSPORT_CFG_REMAP
            return
         end if
         call logger%info("ice remap transport workspace: "//to_string(nbatch)//" category index(es) per batch of "// &
                          to_string(ncat + 1)//", "//to_string(this%bytes())//" bytes in all ("// &
                          to_string(remap_flux_bytes_per_index(nx, ny, this%ntrace))//" per category index, budget "// &
                          to_string(bmax)//")")
         if (remap_flux_bytes_per_index(nx, ny, this%ntrace) > bmax) then
            call logger%warning("ice remap transport: ONE category index ("// &
                                to_string(remap_flux_bytes_per_index(nx, ny, this%ntrace))// &
                                " bytes of flux and reconstruction buffers) exceeds the buffer budget ("// &
                                to_string(bmax)//" bytes): the batch is one index, the least the scheme can run "// &
                                "([ocean.ice_dyn] transport_buffer_mib)")
         end if
      end if
      this%pooled = pool
      if (pool) call field_pool_reserve(this%pool_elems())
      this%is_init = .true.
   end subroutine tcw_init

   pure function tcw_pool_elems(this) result(n)
      !! Real elements a pooled workspace takes from the field pool for one call (0 when not pooled).
      class(transport_cice_ws_t), intent(in) :: this
      integer(int64) :: n
      n = 0_int64
      if (.not. this%pooled) return
      n = this%a%pool_elems() + this%b%pool_elems()
      if (this%remap) n = n + this%gw%pool_elems() + this%rb%pool_elems() + this%fw%pool_elems()
   end function tcw_pool_elems

   subroutine tcw_pool_hold(this, owner)
      !! Pooled workspace: acquire the field pool as `owner` and bind the buffers of `a`, `b` (and `gw`, `rb`, `fw`
      !! with the remap) onto it.  `ice_step_transport` holds it for its call; a test that reaches into the buffers
      !! between calls holds it around that use.  Nothing survives between holds.  A no-op when not pooled.
      class(transport_cice_ws_t), intent(inout) :: this
      character(len=*), intent(in) :: owner
      integer(int64) :: o
      if (.not. (this%is_init .and. this%pooled)) return
      call field_pool_acquire(this%pool_elems(), 0_int64, owner)
      o = 1_int64
      call this%a%pool_bind(o)
      call this%b%pool_bind(o)
      if (this%remap) then
         call this%gw%pool_bind(o)
         call this%rb%pool_bind(o)
         call this%fw%pool_bind(o)
      end if
      if (o - 1_int64 /= this%pool_elems()) error stop "transport_cice_ws_t%pool_hold: layout disagrees with pool_elems"
   end subroutine tcw_pool_hold

   subroutine tcw_pool_drop(this, owner)
      !! Undo `pool_hold`: drop the views and release the pool held as `owner`.  A no-op when not pooled.
      class(transport_cice_ws_t), intent(inout) :: this
      character(len=*), intent(in) :: owner
      if (.not. (this%is_init .and. this%pooled)) return
      call this%a%pool_unbind()
      call this%b%pool_unbind()
      if (this%remap) then
         call this%gw%pool_unbind()
         call this%rb%pool_unbind()
         call this%fw%pool_unbind()
      end if
      call field_pool_release(owner)
   end subroutine tcw_pool_drop

   subroutine tcw_enter_data(this)
      !! Map the component arrays once (never the aggregate).
      class(transport_cice_ws_t), intent(inout) :: this
      if (.not. this%is_init .or. this%mapped) return
      call this%a%enter_data()
      call this%b%enter_data()
      call this%chk%enter_data()
      if (this%remap) then
         call this%gw%enter_data()
         call this%rb%enter_data()
         call this%fw%enter_data()
      end if
      !$acc enter data copyin(this%uE, this%vN)
      this%mapped = .true.
   end subroutine tcw_enter_data

   subroutine tcw_exit_data(this)
      class(transport_cice_ws_t), intent(inout) :: this
      if (.not. this%mapped) return
      !$acc exit data delete(this%uE, this%vN)
      if (this%remap) then
         call this%fw%exit_data()
         call this%rb%exit_data()
         call this%gw%exit_data()
      end if
      call this%chk%exit_data()
      call this%b%exit_data()
      call this%a%exit_data()
      this%mapped = .false.
   end subroutine tcw_exit_data

   subroutine tcw_destroy(this)
      class(transport_cice_ws_t), intent(inout) :: this
      call this%exit_data()
      call this%a%destroy()
      call this%b%destroy()
      call this%chk%destroy()
      call this%fw%destroy()
      call this%rb%destroy()
      call this%gw%destroy()
      this%remap = .false.
      this%pooled = .false.
      if (allocated(this%before)) deallocate (this%before)
      if (allocated(this%after)) deallocate (this%after)
      if (allocated(this%uE)) deallocate (this%uE)
      if (allocated(this%vN)) deallocate (this%vN)
      this%is_init = .false.
      this%nx = 0
      this%ny = 0
      this%ncat = 0
      this%nilyr = 0
      this%nslyr = 0
      this%ntrace = 0
      this%nq = 0
   end subroutine tcw_destroy

   pure function tcw_bytes(this) result(b)
      !! Bytes of the grid-sized buffers (host copy; the device mirror is the same).
      class(transport_cice_ws_t), intent(in) :: this
      integer(int64) :: b
      b = this%a%bytes() + this%b%bytes() + this%chk%bytes()
      if (this%remap) b = b + this%gw%bytes() + this%rb%bytes() + this%fw%bytes()
      if (allocated(this%uE)) b = b + int(size(this%uE), int64)*8_int64
      if (allocated(this%vN)) b = b + int(size(this%vN), int64)*8_int64
   end function tcw_bytes

   ! ------------------------------------------------------------------
   ! driver
   ! ------------------------------------------------------------------

   subroutine ice_step_transport(w, p, dt, post, is, ie, js, je, u, v, HTE, HTN, tarea, dxT, dyT, epm, npm, hm, Tf, &
                                 hin_max, aice0, aicen, vicen, vsnon, Tsfcn, qicen, sicen, qsnon, &
                                 aice, vice, vsno, Tsfc_c, qice_c, sice_c, qsno_c, fresh, fsalt, fhocn, ice_err, res, &
                                 dxU, dyU, earea, narea, uvm)
      !! One transport step of the owned cells `is:ie, js:je` over the
      !! SoA state (see the module docstring for the order, the entry/exit
      !! contract and what the post step is).  Every array must be
      !! device-present on an offload build; the parameter bundle `p` is read
      !! on the host and its scalars passed to the kernels.  `dt` is the
      !! dynamics step [s].  `hin_max(0:ncat)` and the flux/aggregate arrays are
      !! read or written only by `ICE_TRANSPORT_POST_CLEANUP`
      !! (`aice`, `vice`, `vsno` also by `_AGGREGATE`).  `ice_err` is ORed into,
      !! never reset.
      !!
      !! A pooled workspace (`w%pooled`) takes its buffers from the shared field pool for this call
      !! (`rdb_field_pool`, owner `"ice_transport"`): `pool_hold` / `pool_drop` around the body.
      type(transport_cice_ws_t), intent(inout) :: w
      type(ice_params_t), intent(in) :: p
      real(wp), intent(in) :: dt
      integer, intent(in) :: post, is, ie, js, je
      real(wp), intent(in) :: u(w%nx + 1, w%ny), v(w%nx, w%ny + 1)
      real(wp), intent(in) :: HTE(w%nx, w%ny), HTN(w%nx, w%ny), tarea(w%nx, w%ny), dxT(w%nx, w%ny), dyT(w%nx, w%ny)
      real(wp), intent(in) :: epm(w%nx, w%ny), npm(w%nx, w%ny), hm(w%nx, w%ny), Tf(w%nx, w%ny)
      real(wp), intent(in) :: hin_max(0:w%ncat)
      real(wp), intent(inout) :: aice0(w%nx, w%ny), aicen(w%nx, w%ny, w%ncat), vicen(w%nx, w%ny, w%ncat)
      real(wp), intent(inout) :: vsnon(w%nx, w%ny, w%ncat), Tsfcn(w%nx, w%ny, w%ncat)
      real(wp), intent(inout) :: qicen(w%nx, w%ny, w%ncat, w%nilyr), sicen(w%nx, w%ny, w%ncat, w%nilyr)
      real(wp), intent(inout) :: qsnon(w%nx, w%ny, w%ncat, w%nslyr)
      real(wp), intent(inout) :: aice(w%nx, w%ny), vice(w%nx, w%ny), vsno(w%nx, w%ny)
      real(wp), intent(inout) :: Tsfc_c(w%nx, w%ny), qice_c(w%nx, w%ny, w%nilyr), sice_c(w%nx, w%ny, w%nilyr)
      real(wp), intent(inout) :: qsno_c(w%nx, w%ny, w%nslyr)
      real(wp), intent(inout) :: fresh(w%nx, w%ny), fsalt(w%nx, w%ny), fhocn(w%nx, w%ny)
      integer(int32), intent(inout) :: ice_err(w%nx, w%ny)
      type(transport_result_t), intent(out) :: res
      real(wp), intent(in), optional :: dxU(w%nx, w%ny), dyU(w%nx, w%ny), earea(w%nx, w%ny), narea(w%nx, w%ny)
      real(wp), intent(in), optional :: uvm(w%nx, w%ny)

      call w%pool_hold("ice_transport")
      call ice_step_transport_body(w, p, dt, post, is, ie, js, je, u, v, HTE, HTN, tarea, dxT, dyT, epm, npm, hm, &
                                   Tf, hin_max, aice0, aicen, vicen, vsnon, Tsfcn, qicen, sicen, qsnon, aice, vice, &
                                   vsno, Tsfc_c, qice_c, sice_c, qsno_c, fresh, fsalt, fhocn, ice_err, res, dxU, &
                                   dyU, earea, narea, uvm)
      call w%pool_drop("ice_transport")
   end subroutine ice_step_transport

   subroutine ice_step_transport_body(w, p, dt, post, is, ie, js, je, u, v, HTE, HTN, tarea, dxT, dyT, epm, npm, hm, Tf, &
                                      hin_max, aice0, aicen, vicen, vsnon, Tsfcn, qicen, sicen, qsnon, &
                                      aice, vice, vsno, Tsfc_c, qice_c, sice_c, qsno_c, fresh, fsalt, fhocn, ice_err, res, &
                                      dxU, dyU, earea, narea, uvm)
      !! The body of `ice_step_transport` (which holds the field pool around it for a pooled workspace).
      type(transport_cice_ws_t), intent(inout) :: w
      type(ice_params_t), intent(in) :: p
      real(wp), intent(in) :: dt
      integer, intent(in) :: post, is, ie, js, je
      real(wp), intent(in) :: u(w%nx + 1, w%ny), v(w%nx, w%ny + 1)
      real(wp), intent(in) :: HTE(w%nx, w%ny), HTN(w%nx, w%ny), tarea(w%nx, w%ny), dxT(w%nx, w%ny), dyT(w%nx, w%ny)
      real(wp), intent(in) :: epm(w%nx, w%ny), npm(w%nx, w%ny), hm(w%nx, w%ny), Tf(w%nx, w%ny)
      real(wp), intent(in) :: hin_max(0:w%ncat)
      real(wp), intent(inout) :: aice0(w%nx, w%ny), aicen(w%nx, w%ny, w%ncat), vicen(w%nx, w%ny, w%ncat)
      real(wp), intent(inout) :: vsnon(w%nx, w%ny, w%ncat), Tsfcn(w%nx, w%ny, w%ncat)
      real(wp), intent(inout) :: qicen(w%nx, w%ny, w%ncat, w%nilyr), sicen(w%nx, w%ny, w%ncat, w%nilyr)
      real(wp), intent(inout) :: qsnon(w%nx, w%ny, w%ncat, w%nslyr)
      real(wp), intent(inout) :: aice(w%nx, w%ny), vice(w%nx, w%ny), vsno(w%nx, w%ny)
      real(wp), intent(inout) :: Tsfc_c(w%nx, w%ny), qice_c(w%nx, w%ny, w%nilyr), sice_c(w%nx, w%ny, w%nilyr)
      real(wp), intent(inout) :: qsno_c(w%nx, w%ny, w%nslyr)
      real(wp), intent(inout) :: fresh(w%nx, w%ny), fsalt(w%nx, w%ny), fhocn(w%nx, w%ny)
      integer(int32), intent(inout) :: ice_err(w%nx, w%ny)
      type(transport_result_t), intent(out) :: res
      real(wp), intent(in), optional :: dxU(w%nx, w%ny), dyU(w%nx, w%ny), earea(w%nx, w%ny), narea(w%nx, w%ny)
      real(wp), intent(in), optional :: uvm(w%nx, w%ny)

      integer :: nxg, nyg, ncatg, nilg, nslg, ntrg
      integer :: ni, nviol, nbad, nneg, cfg, nbadv
      integer :: nrecon, nlaunch, pi0, pi1, pj0, pj1
      integer :: ngeo(3), gi2(2)
      integer(int32) :: ierr_pack, ierr_cmp
      logical :: check, ok, okb, remap
      real(wp) :: puny

      res%ierr = ICE_ERR_NONE
      res%cfg = TRANSPORT_CFG_OK
      nxg = w%nx
      nyg = w%ny
      ncatg = w%ncat
      nilg = w%nilyr
      nslg = w%nslyr
      ntrg = w%ntrace
      remap = p%transport%advection == ICE_ADVECT_REMAP
      ! the conservation ledger's per-cell clip record is zero unless this step's remap writes it (an early return leaves zero)
      call remap_clip_reset(w%fw)
      pi0 = is - 1
      pi1 = ie + 1
      pj0 = js - 1
      pj1 = je + 1
      ! Configuration verdict.  It depends on rank-local facts (tile shape, workspace), and every later step is
      ! collective, so it is taken over the ranks: one refusing tile refuses the call on every rank.
      cfg = TRANSPORT_CFG_OK
      if (.not. w%is_init) then
         cfg = TRANSPORT_CFG_WORKSPACE
      else if (.not. ice_transport_params_valid(p%transport) &
               .or. p%ncat /= ncatg .or. p%nilyr /= nilg .or. p%nslyr /= nslg) then
         cfg = TRANSPORT_CFG_PARAMS
      else if (remap) then
         if (.not. (present(dxU) .and. present(dyU) .and. present(earea) .and. present(narea) .and. present(uvm))) then
            cfg = TRANSPORT_CFG_PARAMS
         else if (.not. w%remap) then
            cfg = TRANSPORT_CFG_REMAP
         else if (.not. recon_table_ok(w%a)) then
            cfg = TRANSPORT_CFG_TABLE
         else if (is < 4 .or. ie > nxg - 3 .or. js < 4 .or. je > nyg - 3 .or. ie < is .or. je < js) then
            ! three ghost cells: the departure geometry reads `earea` three cells to the west / south of the window
            cfg = TRANSPORT_CFG_RANGE
         end if
      else
         if (w%seam%fold) then
            cfg = TRANSPORT_CFG_FOLD
         else if (.not. upwind_table_ok(w%a)) then
            cfg = TRANSPORT_CFG_TABLE
         else if (is < 2 .or. ie > nxg - 1 .or. js < 2 .or. je > nyg - 1 .or. ie < is .or. je < js) then
            cfg = TRANSPORT_CFG_RANGE
         end if
      end if
      ni = merge(1, 0, cfg /= TRANSPORT_CFG_OK)
      call seam_sum_one(w%seam, ni)
      if (ni > 0) then
         res%cfg = merge(cfg, TRANSPORT_CFG_WORKSPACE, cfg /= TRANSPORT_CFG_OK)
         return
      end if
      if (remap) then
         pi0 = is - 2
         pi1 = ie + 2
         pj0 = js - 2
         pj1 = je + 2
      end if
      puny = p%c%puny
      check = p%transport%check
      okb = .false.

      ! 1. velocities: finite and within the CFL displacement (always)
      call shift_faces(nxg, nyg, is - 1, ie, js - 1, je, u, v, w%uE, w%vN, nbadv)
      call transport_check_cfl(nxg, nyg, is - 1, ie, js - 1, je, dt, w%uE, w%vN, dxT, dyT, ice_err, nviol)
      gi2 = [nbadv, nviol]
      call seam_sum_int(w%seam, 2, gi2)
      nbadv = gi2(1)
      nviol = gi2(2)
      res%n_cfl = nviol
      res%n_launch = res%n_launch + 2
      if (nbadv > 0) res%ierr = ior(res%ierr, ICE_ERR_NONFINITE)
      if (nviol > 0 .and. nbadv == 0) res%ierr = ior(res%ierr, ICE_ERR_TRANSPORT_CFL)
      res%n_nonfinite = res%n_nonfinite + nbadv
      if (res%ierr /= ICE_ERR_NONE) return

      ! 2. pack over the owned cells plus one ring (remap: two); volumes of negligible areas are carried
      call transport_pack(w%a, p%c, nilg, nslg, pi0, pi1, pj0, pj1, aice0, aicen, vicen, vsnon, &
                          Tsfcn, qicen, sicen, qsnon, ierr_pack, thick_floor=UPWIND_THICK_FLOOR)
      res%n_launch = res%n_launch + 1
      call seam_or_bits(w%seam, ierr_pack)
      res%ierr = ior(res%ierr, ierr_pack)

      ! 3. entry checks on the packed fields (per cell: always when the pack saw a non-finite value)
      if (check .or. ierr_pack /= ICE_ERR_NONE) then
         call transport_check_finite(nxg, nyg, ncatg, ntrg, pi0, pi1, pj0, pj1, w%a%aim, w%a%trm, ice_err, nviol)
         call seam_sum_one(w%seam, nviol)
         if (nviol > 0) res%ierr = ior(res%ierr, ICE_ERR_NONFINITE)
         res%n_nonfinite = res%n_nonfinite + nviol
         res%n_launch = res%n_launch + 1
      end if
      if (check) then
         call transport_check_neg_area(nxg, nyg, ncatg, pi0, pi1, pj0, pj1, puny, w%a%aim, ice_err, nviol)
         call seam_sum_one(w%seam, nviol)
         if (nviol > 0) res%ierr = ior(res%ierr, ICE_ERR_TRANSPORT_NEG_AREA)
         res%n_neg = res%n_neg + nviol
         res%n_launch = res%n_launch + 1
      end if
      if (res%ierr /= ICE_ERR_NONE) return

      if (check) then
         call transport_conserved_sums(w%chk, nxg, nyg, ncatg, ntrg, is, ie, js, je, w%a%tab%depend(1:ntrg), tarea, &
                                       w%a%aim, w%a%trm, w%before, ok)
         call seam_sum_efp(w%seam, w%nq, w%before)
         res%n_launch = res%n_launch + 2
         res%conserv_done = seam_all_true(w%seam, ok)
         if (w%chk%has_bounds) then
            call transport_bounds(w%chk, nxg, nyg, ncatg, ntrg, is + 1, ie - 1, js + 1, je - 1, puny, &
                                  w%a%tab%tracer_type(1:ntrg), w%a%tab%depend(1:ntrg), w%a%aim, w%a%trm, okb)
            okb = seam_all_true(w%seam, okb)
            res%n_launch = res%n_launch + 1
         end if
      end if

      ! 5. advection: upwind (one launch) or incremental remapping (geometry, reconstruction, fluxes, update)
      if (remap) then
         call remap_advect(w%a, w%b, w%gw, w%rb, w%fw, is, ie, js, je, dt, puny, u, v, dxU, dyU, HTE, HTN, tarea, earea, &
                           narea, epm, npm, uvm, hm, ice_err, nbad, nneg, ngeo, nrecon, nlaunch, res%ledger, cfg, w%seam)
         if (cfg /= REMAP_CFG_OK) then
            if (cfg == REMAP_CFG_TABLE) then
               res%cfg = TRANSPORT_CFG_TABLE
            else if (cfg == REMAP_CFG_RANGE) then
               res%cfg = TRANSPORT_CFG_RANGE
            else
               res%cfg = TRANSPORT_CFG_REMAP
            end if
            return
         end if
         res%n_launch = res%n_launch + nlaunch
         res%n_geom = sum(ngeo)
         if (ngeo(1) > 0) res%ierr = ior(res%ierr, ICE_ERR_TRANSPORT_CFL)
         if (ngeo(2) > 0) res%ierr = ior(res%ierr, ICE_ERR_NONFINITE)
         if (ngeo(3) > 0) res%ierr = ior(res%ierr, ICE_ERR_TRANSPORT_CONSERV)
         if (nrecon > 0) then
            res%ierr = ior(res%ierr, ICE_ERR_NONFINITE)
            res%n_nonfinite = res%n_nonfinite + nrecon
            call mark_first_cell(ice_err, nxg, nyg, is, js, ICE_ERR_NONFINITE)
         end if
         if (res%ierr /= ICE_ERR_NONE) return
      else
         call upwind_advect(w%a, w%b, is, ie, js, je, dt, puny, u, v, HTE, HTN, tarea, epm, npm, nbad, nneg, cfg)
         if (cfg /= UPWIND_CFG_OK) then
            res%cfg = merge(TRANSPORT_CFG_TABLE, TRANSPORT_CFG_WORKSPACE, cfg == UPWIND_CFG_DEPEND)
            return
         end if
         res%n_launch = res%n_launch + 1
         gi2 = [nbad, nneg]
         call seam_sum_int(w%seam, 2, gi2)
         nbad = gi2(1)
         nneg = gi2(2)
      end if
      res%n_nonfinite = res%n_nonfinite + nbad
      res%n_neg = res%n_neg + nneg
      if (nbad > 0) res%ierr = ior(res%ierr, ICE_ERR_NONFINITE)
      if (nneg > 0) res%ierr = ior(res%ierr, ICE_ERR_TRANSPORT_NEG_AREA)

      ! 6. per-cell bits on the result (always when the advection counted something) and the sums
      if (check .or. nbad > 0 .or. nneg > 0) then
         call transport_check_finite(nxg, nyg, ncatg, ntrg, is, ie, js, je, w%b%aim, w%b%trm, ice_err, nviol)
         call seam_sum_one(w%seam, nviol)
         if (nviol > 0) res%ierr = ior(res%ierr, ICE_ERR_NONFINITE)
         call transport_check_neg_area(nxg, nyg, ncatg, is, ie, js, je, puny, w%b%aim, ice_err, nviol)
         call seam_sum_one(w%seam, nviol)
         if (nviol > 0) res%ierr = ior(res%ierr, ICE_ERR_TRANSPORT_NEG_AREA)
         res%n_launch = res%n_launch + 2
      end if
      if (check .and. res%conserv_done .and. res%ierr == ICE_ERR_NONE) then
         call transport_conserved_sums(w%chk, nxg, nyg, ncatg, ntrg, is, ie, js, je, w%b%tab%depend(1:ntrg), tarea, &
                                       w%b%aim, w%b%trm, w%after, ok)
         call seam_sum_efp(w%seam, w%nq, w%after)
         res%n_launch = res%n_launch + 2
         call transport_conservation_compare_floor(ncatg, ntrg, w%before, w%after, puny, ierr_cmp, res%worst_rel, &
                                                   res%worst_q)
         res%ierr = ior(res%ierr, ierr_cmp)
         if (ierr_cmp /= ICE_ERR_NONE) call mark_all_conserv(ice_err, nxg, nyg, is, js)
      end if
      if (check .and. w%chk%has_bounds .and. okb .and. res%ierr == ICE_ERR_NONE) then
         call transport_check_monotone(w%chk, nxg, nyg, ncatg, ntrg, is + 1, ie - 1, js + 1, je - 1, puny, &
                                       w%b%tab%tracer_type(1:ntrg), w%b%tab%depend(1:ntrg), w%b%aim, w%b%trm, &
                                       ice_err, ni, ok)
         call seam_sum_one(w%seam, ni)
         res%n_mono = ni
         res%n_launch = res%n_launch + 1
         if (ni > 0) res%ierr = ior(res%ierr, ICE_ERR_TRANSPORT_CONSERV)
      end if
      if (res%ierr /= ICE_ERR_NONE) return

      ! 8. unpack (owned cells) and the surface temperature of emptied categories
      call transport_unpack(w%b, p%c, nilg, nslg, is, ie, js, je, aice0, aicen, vicen, vsnon, &
                            Tsfcn, qicen, sicen, qsnon, ierr_pack)
      call upwind_empty_tsfc(nxg, nyg, ncatg, is, ie, js, je, puny, Tf, hm, aicen, Tsfcn)
      res%n_launch = res%n_launch + 2
      call seam_or_bits(w%seam, ierr_pack)
      res%ierr = ior(res%ierr, ierr_pack)
      res%stepped = .true.
      if (ierr_pack /= ICE_ERR_NONE) return

      ! 9. post step
      select case (post)
      case (ICE_TRANSPORT_POST_AGGREGATE)
         call ice_aggregate_state_impl(nxg, nyg, ncatg, is, ie, js, je, aicen, vicen, vsnon, aice, vice, vsno, aice0, ice_err)
         res%n_launch = res%n_launch + 1
      case (ICE_TRANSPORT_POST_CLEANUP)
         call ice_cleanup_itd_step(nxg, nyg, ncatg, nilg, nslg, is, ie, js, je, p, hin_max, dt, Tf, &
                                   .true., .true., .true., aicen, vicen, vsnon, Tsfcn, qicen, sicen, qsnon, &
                                   aice, vice, vsno, aice0, Tsfc_c, qice_c, sice_c, qsno_c, fresh, fsalt, fhocn, ice_err)
         res%n_launch = res%n_launch + 1
      case default
      end select
   end subroutine ice_step_transport_body

   subroutine mark_all_conserv(ice_err, nx, ny, is, js)
      !! A global conservation failure has no cell: mark the first owned cell so the cell error word carries it.
      integer, intent(in) :: nx, ny, is, js
      integer(int32), intent(inout) :: ice_err(nx, ny)

      call mark_first_cell(ice_err, nx, ny, is, js, ICE_ERR_TRANSPORT_CONSERV)
   end subroutine mark_all_conserv

   subroutine mark_first_cell(ice_err, nx, ny, is, js, bit)
      !! OR `bit` into the first owned cell (a failure with no cell of its own).
      integer, intent(in) :: nx, ny, is, js
      integer(int32), intent(inout) :: ice_err(nx, ny)
      integer(int32), intent(in) :: bit
      integer :: i, j

      i = is
      j = js
      !$acc serial present(ice_err)
      ice_err(i, j) = ior(ice_err(i, j), bit)
      !$acc end serial
   end subroutine mark_first_cell

   subroutine transport_conservation_compare_floor(ncat, ntrace, before, after, puny, ierr, worst_rel, worst_q)
      !! Conservation comparison with an absolute floor (host, a few scalars).  Quantity order as
      !! `transport_nquantities`: the first `ncat + 1` are the category areas (`n = 0..ncat`), then
      !! `ncat*ntrace` tracer contents.  With `Aref = sum of the category areas before` (the owned
      !! area, to the extent the fractions sum to 1) the change of quantity `q` must satisfy
      !! `|after - before| <= puny*max(|before|, floor_q)`, `floor_q = Aref` for an area and
      !! `Aref*|before|/|area of its category|` for a tracer content (`Aref` times the category's
      !! mean of that field): a category that holds almost nothing is allowed `puny*Aref*mean`,
      !! which is what dropping the area-tracer content of its sub-`puny` cells costs, and a real
      !! loss, far above that, still trips.  A non-finite total is a violation.  `worst_rel` is
      !! the largest `|change|/max(|before|, floor_q)` (NaN if poisoned), `worst_q` its quantity.
      !! The reference comparison (`transport_conservation_compare`) is unchanged for other users.
      integer, intent(in) :: ncat, ntrace
      type(efp_t), intent(in) :: before(:), after(:)
      real(wp), intent(in) :: puny
      integer(int32), intent(out) :: ierr
      real(wp), intent(out) :: worst_rel
      integer, intent(out) :: worst_q
      integer :: q, nq, n, qq
      real(wp) :: b, a, aref, narea, fl, ref, rel

      nq = transport_nquantities(ncat, ntrace)
      ierr = ICE_ERR_NONE
      worst_rel = 0.0_wp
      worst_q = 0
      if (size(before) < nq .or. size(after) < nq) then
         ierr = ICE_ERR_TRANSPORT_CONSERV
         worst_rel = ieee_value(worst_rel, ieee_quiet_nan)
         return
      end if
      aref = 0.0_wp
      do q = 1, ncat + 1
         aref = aref + efp_to_real(before(q))
      end do
      do q = 1, nq
         b = efp_to_real(before(q))
         a = efp_to_real(after(q))
         if (.not. (ieee_is_finite(b) .and. ieee_is_finite(a))) then
            ierr = ICE_ERR_TRANSPORT_CONSERV
            worst_rel = ieee_value(worst_rel, ieee_quiet_nan)
            worst_q = q
            return
         end if
         if (q <= ncat + 1) then
            fl = max(aref, 0.0_wp)
         else
            qq = q - ncat - 1
            n = (qq - 1)/ntrace + 1
            narea = efp_to_real(before(n + 1))
            fl = 0.0_wp
            if (narea > 0.0_wp) fl = max(aref, 0.0_wp)*abs(b)/narea
         end if
         ref = max(abs(b), fl)
         if (ref > 0.0_wp) then
            rel = abs(a - b)/ref
            if (rel > worst_rel) then
               worst_rel = rel
               worst_q = q
            end if
            if (rel > puny) ierr = ICE_ERR_TRANSPORT_CONSERV
         else if (a /= b) then
            ierr = ICE_ERR_TRANSPORT_CONSERV
         end if
      end do
   end subroutine transport_conservation_compare_floor

   subroutine shift_faces(nx, ny, is, ie, js, je, u, v, uE, vN, nbad)
      !! `uE(i,j) = u(i+1,j)`, `vN(i,j) = v(i,j+1)` over `is:ie, js:je` (one launch):
      !! the T-cell indexing the CFL check wants.  `nbad` counts non-finite faces.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: u(nx + 1, ny), v(nx, ny + 1)
      real(wp), intent(inout) :: uE(nx, ny), vN(nx, ny)
      integer, intent(out) :: nbad
      integer :: i, j

      nbad = 0
      !$acc data present(u, v, uE, vN)
      do concurrent(j=js:je, i=is:ie) reduce(+:nbad)
         uE(i, j) = u(i + 1, j)
         vN(i, j) = v(i, j + 1)
         if (.not. ieee_is_finite(uE(i, j))) nbad = nbad + 1
         if (.not. ieee_is_finite(vN(i, j))) nbad = nbad + 1
      end do
      !$acc end data
   end subroutine shift_faces

end module rdb_ice_transport_cice
