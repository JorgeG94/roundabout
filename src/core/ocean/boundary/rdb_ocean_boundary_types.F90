!! Ocean open-boundary condition types.
module rdb_ocean_boundary_types
   !! Type taxonomy + per-edge BC config + the composed slot on `ocean_state_t`.  Six BC types are
   !! implemented end-to-end (WALL, OPEN, TIDAL, CLAMPED, SPONGE, CHAPMAN); INFLOW/DISCHARGE/NESTED
   !! tags are declared but `error stop` if encountered.  Per-edge granularity: each of the four outer
   !! edges carries one `ocean_bc_face_tag_t`, read independently by the dispatch helpers in
   !! `rdb_ocean_boundary`.
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_ascii, only: to_lower
   use pic_logger, only: logger => global_logger
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   use rdb_ocean_tide_astro, only: TIDE_OMEGA, TIDES_CATALOG_SIZE
   implicit none
   private

   public :: ocean_bc_face_tag_t
   public :: ocean_bc_state_t
   public :: ocean_bc_state_init, ocean_bc_state_destroy
   public :: ocean_bc_state_enter_data, ocean_bc_state_exit_data
   public :: ocean_bc_state_set_edges
   public :: ocean_bc_state_set_topology
   public :: ocean_bc_type_from_string
   public :: ocean_bc_outer_face_tag
   public :: ocean_bc_validate_periodic
   public :: ocean_bc_validate_fold
   public :: obc_match_constituent
   public :: obc_tide_nodal_fill

   real(wp), parameter, public :: OBC_TIDE_MATCH_TOL = 1.0e-4_wp
      !! Relative tolerance for matching an OBC edge constituent's angular
      !! frequency to a catalog entry (`rdb_ocean_tide_astro::TIDE_OMEGA`).
      !! The catalog ω's are well separated (min gap S2↔K2 ≈ 0.3 %), so any
      !! physical constituent resolves unambiguously; a farther-than-tol
      !! nearest match signals an unknown constituent (fail-loud at setup).

   ! ---- BC type tags ----
   ! One integer tag per BC type; config strings parse to these.
   integer, parameter, public :: OBC_WALL = 1
      !! Closed wall (hard-zero). Default for every edge.
   integer, parameter, public :: OBC_OPEN = 2
      !! Flather radiation — gravity-wave outflow + η clamped to a reference
      !! (zero by default, supplied via `data_eta_*`).
   integer, parameter, public :: OBC_TIDAL = 3
      !! Prescribed multi-constituent η; composed into `data_eta_*`.
   integer, parameter, public :: OBC_NESTED = 4
      !! Two-way nesting (not yet implemented). Behaves like OPEN to kernels.
   integer, parameter, public :: OBC_INFLOW = 5
      !! Prescribed normal velocity + tracer. Cross-backend symmetry only.
   integer, parameter, public :: OBC_DISCHARGE = 6
      !! Prescribed volume flux. Cross-backend symmetry only.
   integer, parameter, public :: OBC_CLAMPED = 7
      !! Hard Dirichlet on η + u + v + per-tracer values, sourced from `data_*`.
   integer, parameter, public :: OBC_SPONGE = 8
      !! Relaxation band — BC kernel falls through to WALL at the outer face;
      !! the sponge kernel relaxes the interior band toward `data_*` targets.
      !! Every no-normal-flow closure keyed on `OBC_WALL` must read the tag
      !! through `ocean_bc_outer_face_tag`, which maps SPONGE to WALL.
   integer, parameter, public :: OBC_CHAPMAN = 9
      !! Orlanski radiation on η with implicit phase-speed estimation. Uses
      !! persistent `eta_old_<edge>` state across timesteps.
   integer, parameter, public :: OBC_PERIODIC = 10
      !! Ghost-wrap periodic boundary: ghost columns/rows hold copies of the
      !! opposite interior so kernels see a seamless domain. Requires
      !! `nghost >= 3` (PPM + biharmonic stencil) and must be paired
      !! same edge.
   integer, parameter, public :: OBC_TRIPOLAR_FOLD = 11
      !! Tripolar north-fold seam (Murray 1996). NORTH edge only. The fold
      !! exchange (`rdb_ocean_fold`) halo-fills the north ghost rows
      !! (reversed-i, sign-flipped for vector normals) and antisymmetrically
      !! projects the on-line v/corner row. Requires `grid_config="tripolar"`
      !! and periodic west/east (fold reads already-wrapped corner columns).
   integer, parameter, public :: OBC_INVALID = -1
      !! Sentinel returned by `ocean_bc_type_from_string` for an unrecognised edge string.  A misspelled
      !! edge must NOT silently close the boundary to a wall (a wall reflects every outgoing gravity wave,
      !! a materially different model with no message); `validate_config` rejects it before
      !! `configure_ocean_bc` consumes the parse result.

   ! ---- Sea ice at an edge (`[ocean.ice_obc]`) ----
   integer, parameter, public :: ICE_EDGE_CLOSED = 0
      !! Land for the ice (every edge without a mode).
   integer, parameter, public :: ICE_EDGE_ZERO_GRADIENT = 1
      !! Open; the ice beyond the edge is a copy of the edge cell.
   integer, parameter, public :: ICE_EDGE_PRESCRIBED = 2
      !! Open; the ice beyond the edge is a constant column.

   ! Multi-constituent tidal forcing: one TPXO/FES table feeds every edge.
   integer, parameter, public :: OBC_MAX_TIDAL_CONSTITUENTS = 8

   ! ---- Per-edge tag ----
   type :: ocean_bc_face_tag_t
      !! Configuration for one outer edge. Defaults yield a closed wall.
      integer :: bc_type = OBC_WALL

      ! Clamped (Dirichlet) reference values
      real(wp) :: clamped_eta = 0.0_wp
      real(wp) :: clamped_u = 0.0_wp
      real(wp) :: clamped_v = 0.0_wp
      real(wp), allocatable :: clamped_tracer(:)
         !! Per-tracer Dirichlet values for CLAMPED inflow.  Size
         !! `n_tracers`; only consulted on inflow faces.

      ! Tidal constituents (per-edge — different tide at each open edge)
      integer  :: n_tidal_constituents = 0
      real(wp) :: tidal_amp(OBC_MAX_TIDAL_CONSTITUENTS) = 0.0_wp
      real(wp) :: tidal_phase(OBC_MAX_TIDAL_CONSTITUENTS) = 0.0_wp
      real(wp) :: tidal_omega(OBC_MAX_TIDAL_CONSTITUENTS) = 0.0_wp
      ! Nodal/astronomical correction (capability C3).  Baked once at setup
      ! from the shared tide reference epoch when `ocean_bc_state_t%tidal_nodal`
      ! is on; the defaults (f=1, arg=0) leave the legacy static-phase OBC sum
      ! bit-identical.  Fixed-size members ⇒ ride the parent bc GPU mapping.
      real(wp) :: tidal_fnodal(OBC_MAX_TIDAL_CONSTITUENTS) = 1.0_wp
         !! 18.6-yr nodal amplitude factor `f_c` per edge constituent.
      real(wp) :: tidal_arg(OBC_MAX_TIDAL_CONSTITUENTS) = 0.0_wp
         !! Equilibrium + nodal phase `(V_c + u_c)` (rad) per edge constituent.

      ! Sponge config (only meaningful when bc_type == OBC_SPONGE).
      integer  :: sponge_width = 0
      real(wp) :: sponge_strength = 0.0_wp
      logical  :: sponge_relax_tracers = .false.
         !! When .true. the band sponge relaxes tracer `c` (concentration held toward `clamped_tracer(:)`,
         !! mass `h_layer` left untouched) in the edge band.  Default .false. is bit-identical.  `h_layer`
         !! relaxation is a separate, map-driven capability gated by `[ocean.sponge] relax_h`, restricted to
         !! `VCOORD_LAGRANGIAN` (see `rdb_ocean_sponge.F90`).

      ! Sea ice (`rdb_ice_obc`; host-read only).
      integer :: ice_mode = ICE_EDGE_CLOSED
         !! `ICE_EDGE_*`. Set by `configure_ocean_bc`; acts on the rank that owns the edge (`has_*`).
      logical :: ice_inflow = .false.
         !! `ICE_EDGE_PRESCRIBED` with ice to bring in (concentration above 0).
   end type ocean_bc_face_tag_t

   ! ---- Composed slot on ocean_state_t ----
   type :: ocean_bc_state_t
      !! Per-state OBC bookkeeping. Composed onto `ocean_state_t`; the
      !! dispatch helpers in `rdb_ocean_boundary` consume it via `class(*)`
      !! polymorphism, keeping kernels decoupled from the full state.
      logical :: is_init = .false.

      ! Per-edge tag (the load-bearing config).
      type(ocean_bc_face_tag_t) :: west, east, south, north

      ! Derived periodic flags — cached at init from the edge tags.
      ! Kernels read these two logicals (never re-derive from tags per step).
      logical :: periodic_x = .false.
         !! True when west and east edges are both OBC_PERIODIC.
      logical :: periodic_y = .false.
         !! True when south and north edges are both OBC_PERIODIC.
      logical :: north_fold = .false.
         !! True when THIS RANK applies the tripolar north fold: the north
         !! edge is OBC_TRIPOLAR_FOLD AND this subdomain owns the physical
         !! north edge (`has_north`).  Gates every fold exchange in the dyn
         !! loop + BT substep + continuity + setup wraps.  On a north-south
         !! split (px = 1, py > 1) only the north rank row folds; every other
         !! rank's north ghosts are an MPI seam the halo exchange fills, and
         !! folding them would overwrite that with a mirror of the rank's
         !! own tile.  (`ocean_bc_state_set_edges` re-derives it once the
         !! decomposition is known.)  Default .false. is bit-identical.
      logical :: has_west = .true.
         !! False when the west edge of this subdomain is an MPI seam (a neighbouring rank owns the cells
         !! beyond it), true when it is a physical domain edge.  Set from decomp%has_west at BC configure.
         !! Default .true. => single-rank / physical-edge behaviour.
      logical :: has_east = .true.
         !! False when the east edge of this subdomain is an MPI seam; true
         !! when it is a physical domain edge.  (analogous to has_west)
      logical :: has_south = .true.
         !! False when the south edge of this subdomain is an MPI seam; true
         !! when it is a physical domain edge.  (analogous to has_west)
      logical :: has_north = .true.
         !! False when the north edge of this subdomain is an MPI seam; true
         !! when it is a physical domain edge.  (analogous to has_west)
      logical :: tidal_nodal = .false.
         !! Global switch (capability C3): apply the 18.6-yr nodal factor `f_c`
         !! + equilibrium/nodal phase `(V_c + u_c)` to the OBC tidal elevation
         !! forcing. Baked into the per-edge `tidal_fnodal`/`tidal_arg` at setup
         !! from the shared `[ocean.tides]` reference epoch. Cached into the
         !! barotropic substep like `periodic_x`. Default .false. ⇒ bit-identical
         !! legacy static-phase sum. When .true. the phase convention flips: the
         !! Greenwich phase `tidal_phase` becomes a LAG (subtracted).

      ! Persistent Chapman state: previous-timestep η at the wet side of each open edge.  The per-cell
      ! `eta_old_<edge>(:)` arrays are currently unallocated (scalar Chapman on edge-mean η is used).
      real(wp), allocatable :: eta_old_west(:), eta_old_east(:)
      real(wp), allocatable :: eta_old_south(:), eta_old_north(:)

      ! Scalar Chapman state — one persistent η per edge, used by the
      ! barotropic substep's OBC_CHAPMAN dispatch when no per-cell array is
      ! supplied.  Updated at the end of each barotropic-substep call so the
      ! next call sees the radiation history.
      real(wp) :: eta_old_chapman_w = 0.0_wp
      real(wp) :: eta_old_chapman_e = 0.0_wp
      real(wp) :: eta_old_chapman_s = 0.0_wp
      real(wp) :: eta_old_chapman_n = 0.0_wp

      ! Chapman phase-speed scale: `bt_H_ref` and `idx_cu` at the GLOBAL
      ! south-west corner cell, latched once at engine setup
      ! (`chapman_setup_corner`, static data, identical on every rank).
      ! `chapman_corner_ready = .false.` (direct kernel callers that skip
      ! engine setup) makes the substep read its own tile's corner.
      real(wp) :: chapman_h_corner = 0.0_wp
      real(wp) :: chapman_idx_corner = 0.0_wp
      logical :: chapman_corner_ready = .false.

      ! Open-edge tracer reservoirs. Allocated only when res_lscale_out > 0
      ! or res_lscale_in > 0 on an open-ish edge. Shape per edge:
      !   tres_west/east : (ny_total, nz_ml, n_tracers)
      !   tres_south/north : (nx_total, nz_ml, n_tracers)
      real(wp), allocatable :: tres_west(:, :, :)   !! West  reservoir concentration
      real(wp), allocatable :: tres_east(:, :, :)   !! East  reservoir concentration
      real(wp), allocatable :: tres_south(:, :, :)  !! South reservoir concentration
      real(wp), allocatable :: tres_north(:, :, :)  !! North reservoir concentration
      ! Cached length-scale knobs (m, default 0 = feature disabled).
      real(wp) :: res_lscale_out = 0.0_wp
         !! Outflow reservoir length scale (m).  0 ⇒ instantaneous outflow.
      real(wp) :: res_lscale_in = 0.0_wp
         !! Inflow reservoir length scale (m).  0 ⇒ instantaneous inflow.

      ! Per-layer Orlanski radiation state. Allocated when
      ! radiation_scheme == "orlanski" AND the edge radiates.
      ! Shapes: rx_*/u_prev_* west/east (ny_total, nz_ml), south/north
      ! (nx_total, nz_ml).
      ! rx:     running-mean nondimensional phase speed (grid cells / step).
      !         Not restart-registered ⇒ restarts cold.
      ! u_prev: first-interior-face normal velocity from the previous call
      !         (seeded from u_new on first call ⇒ rx = 0 cold start).
      real(wp), allocatable :: rx_west(:, :)     !! Running-mean rx, west  edge.
      real(wp), allocatable :: rx_east(:, :)     !! Running-mean rx, east  edge.
      real(wp), allocatable :: rx_south(:, :)    !! Running-mean rx, south edge.
      real(wp), allocatable :: rx_north(:, :)    !! Running-mean rx, north edge.
      real(wp), allocatable :: u_prev_west(:, :)  !! Prev-call u at first interior face, west.
      real(wp), allocatable :: u_prev_east(:, :)  !! Prev-call u at first interior face, east.
      real(wp), allocatable :: u_prev_south(:, :)  !! Prev-call v at first interior face, south.
      real(wp), allocatable :: u_prev_north(:, :)  !! Prev-call v at first interior face, north.

      ! Cached Orlanski / nudging / Flather knobs (set from config in configure_ocean_bc).
      integer  :: radiation_scheme = 0
         !! 0 = anomaly (default); 1 = orlanski.
      real(wp) :: orlanski_rx_max = 10.0_wp
         !! Upper clamp on the nondimensional phase speed (Orlanski 1976).
      real(wp) :: orlanski_gamma = 1.0_wp
         !! Running-mean weight.  1.0 = no running mean (instant rx).
      real(wp) :: nudge_tau_in = 0.0_wp
         !! Inflow nudging timescale (s, Marchesiello et al. 2001).  0 = off.
      real(wp) :: nudge_tau_out = 0.0_wp
         !! Outflow nudging timescale (s).  0 = off.

      ! Cached Flather-form knob.
      logical  :: use_full_flather = .false.
         !! .false. = legacy (default, bit-identical); .true. = full Flather
         !! (Flather 1976 half-characteristic form with exterior velocity).
      logical  :: inverse_barometer = .false.
         !! `[ocean.psurf] obc_inverse_barometer`: the exterior sea level of the open edges stands at the inverse
         !! barometer of the load at the edge, so the barotropic radiation acts on `eta - (eta_ib - ib_ref)`.
      real(wp) :: ib_p_ref = 0.0_wp
         !! The surface pressure [Pa] under which the exterior sea level is the target of the edge.
      real(wp) :: ib_ref = 0.0_wp
         !! Its `-p/(rho0 g_bt)` [m]; written by `p_surf_open_edges`.
      real(wp) :: ext_u_west = 0.0_wp  !! Exterior barotropic u, west  (m/s).
      real(wp) :: ext_u_east = 0.0_wp  !! Exterior barotropic u, east  (m/s).
      real(wp) :: ext_v_south = 0.0_wp  !! Exterior barotropic v, south (m/s).
      real(wp) :: ext_v_north = 0.0_wp  !! Exterior barotropic v, north (m/s).

      ! Boundary data of the step on the layers of the edge cells (`ocean_obc_build`). Allocated per edge that this
      ! rank owns and that reads a file (`[ocean.obc_data]`), each for the variables the file has.
      ! `data_u/v`: anomaly of the velocity across the edge from its depth mean `data_ub/vb`.
      real(wp), allocatable :: data_u_west(:, :), data_u_east(:, :)
      real(wp), allocatable :: data_v_south(:, :), data_v_north(:, :)
      real(wp), allocatable :: data_ub_west(:), data_ub_east(:), data_vb_south(:), data_vb_north(:)
      real(wp), allocatable :: data_eta_west(:), data_eta_east(:)
      real(wp), allocatable :: data_eta_south(:), data_eta_north(:)
      real(wp), allocatable :: data_tracer_west(:, :, :), data_tracer_east(:, :, :)
      real(wp), allocatable :: data_tracer_south(:, :, :), data_tracer_north(:, :, :)
         !! (ny_total|nx_total, nz_ml, n_tracers); a tracer that is not in the file keeps `clamped_tracer`.

      ! Cached grid metadata (avoids passing the grid through every helper).
      integer :: nx_total = 0, ny_total = 0
      integer :: nx_phys = 0, ny_phys = 0
      integer :: nghost = 0
      integer :: nz_ml = 0
      integer :: n_tracers = 0
   contains
      procedure, non_overridable :: bytes => ocean_bc_state_bytes
   end type ocean_bc_state_t

contains

   subroutine ocean_bc_state_init(this, grid, nz_ml, n_tracers)
      !! Cache grid extents and derive periodic flags. Data buffers stay
      !! unallocated until a data source asks for them. Call
      !! `ocean_bc_validate_periodic` after setting per-edge tags if any edge
      !! is OBC_PERIODIC; init itself only derives the convenience flags.
      type(ocean_bc_state_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: nz_ml
      integer, intent(in), optional :: n_tracers

      this%nx_total = grid%nx_total
      this%ny_total = grid%ny_total
      this%nx_phys = grid%nx_phys
      this%ny_phys = grid%ny_phys
      this%nghost = grid%nghost
      this%nz_ml = nz_ml
      this%n_tracers = 0
      if (present(n_tracers)) this%n_tracers = n_tracers
      ! Reset edge tags to WALL so re-init after destroy doesn't inherit
      ! stale tags.
      this%west%bc_type = OBC_WALL
      this%east%bc_type = OBC_WALL
      this%south%bc_type = OBC_WALL
      this%north%bc_type = OBC_WALL
      this%west%ice_mode = ICE_EDGE_CLOSED
      this%east%ice_mode = ICE_EDGE_CLOSED
      this%south%ice_mode = ICE_EDGE_CLOSED
      this%north%ice_mode = ICE_EDGE_CLOSED
      this%west%ice_inflow = .false.
      this%east%ice_inflow = .false.
      this%south%ice_inflow = .false.
      this%north%ice_inflow = .false.
      ! Pre-allocate per-edge clamped_tracer arrays (zero) so callers can set
      ! Dirichlet values without allocating; only consulted on OBC_CLAMPED.
      if (this%n_tracers > 0) then
         allocate (this%west%clamped_tracer(this%n_tracers), source=0.0_wp)
         allocate (this%east%clamped_tracer(this%n_tracers), source=0.0_wp)
         allocate (this%south%clamped_tracer(this%n_tracers), source=0.0_wp)
         allocate (this%north%clamped_tracer(this%n_tracers), source=0.0_wp)
      end if
      ! Derive convenience periodic flags.  Tags may still be at the
      ! default OBC_WALL here if the caller sets them after init — the
      ! caller must call ocean_bc_validate_periodic after finalising tags.
      this%periodic_x = (this%west%bc_type == OBC_PERIODIC .and. &
                         this%east%bc_type == OBC_PERIODIC)
      this%periodic_y = (this%south%bc_type == OBC_PERIODIC .and. &
                         this%north%bc_type == OBC_PERIODIC)
      this%north_fold = (this%north%bc_type == OBC_TRIPOLAR_FOLD)
      this%is_init = .true.
   end subroutine ocean_bc_state_init

   subroutine ocean_bc_validate_periodic(this, ierr)
      !! Validate periodic pairing, ghost width and sponge incompatibility.
      !! Call after all per-edge tags are set and after `ocean_bc_state_init`.
      !! Derives `periodic_x` / `periodic_y` from the final tags; stops with a
      !! diagnostic if a rule fails. Rules (design §1.3): (a) west periodic iff
      !! east periodic; (b) south periodic iff north periodic; (c) periodic needs
      !! nghost >= 3 (PPM 5-point + biharmonic); (d) a periodic edge cannot pair
      !! with OBC_SPONGE on any edge of the same axis pair.
      type(ocean_bc_state_t), intent(inout) :: this
      integer, intent(out), optional :: ierr
         !! Non-zero on a periodic-BC pairing/ghost-width violation when
         !! present; absent behaves as today (`error stop`).

      logical :: w_per, e_per, s_per, n_per

      w_per = (this%west%bc_type == OBC_PERIODIC)
      e_per = (this%east%bc_type == OBC_PERIODIC)
      s_per = (this%south%bc_type == OBC_PERIODIC)
      n_per = (this%north%bc_type == OBC_PERIODIC)

      ! Rule (a): zonal pairing
      if (w_per .neqv. e_per) then
         call logger%error("ocean_bc_validate_periodic: west periodic requires east "// &
                           "periodic (must be paired)")
         if (present(ierr)) then
            ierr = OCEAN_STATUS_ERR_SETUP
            return
         end if

         error stop "ocean_bc_validate_periodic: west periodic requires east periodic (must be paired)"
      end if
      ! Rule (b): meridional pairing
      if (s_per .neqv. n_per) then
         call logger%error("ocean_bc_validate_periodic: south periodic requires north "// &
                           "periodic (must be paired)")
         if (present(ierr)) then
            ierr = OCEAN_STATUS_ERR_SETUP
            return
         end if

         error stop "ocean_bc_validate_periodic: south periodic requires north periodic (must be paired)"
      end if
      ! Rule (c): ghost width
      if ((w_per .or. s_per) .and. this%nghost < 3) then
         call logger%error("ocean_bc_validate_periodic: periodic BC requires nghost "// &
                           ">= 3 (PPM + biharmonic stencil depth)")
         if (present(ierr)) then
            ierr = OCEAN_STATUS_ERR_SETUP
            return
         end if

         error stop "ocean_bc_validate_periodic: periodic BC requires nghost >= 3 (PPM + biharmonic stencil depth)"
      end if
      ! Rule (d) "a periodic edge cannot be a sponge edge" is enforced
      ! structurally: each edge carries exactly one tag, and rules (a)/(b)
      ! force the partner edge of a periodic edge to be periodic too — so
      ! no edge on a periodic axis can carry OBC_SPONGE.  Cross-axis
      ! combinations (e.g. periodic-x with sponge bands at the y-walls —
      ! the reentrant-channel configuration) are deliberately allowed.

      ! Update derived flags now that tags are finalised.
      this%periodic_x = w_per
      this%periodic_y = s_per
      if (present(ierr)) ierr = OCEAN_STATUS_OK
   end subroutine ocean_bc_validate_periodic

   subroutine ocean_bc_validate_fold(this, ierr)
      !! Validate the tripolar north-fold tag. Call after all per-edge tags are
      !! set and after `ocean_bc_state_init`. Refreshes `north_fold`; stops with a
      !! diagnostic if a rule fails. Rules (design Appendix A): (a) OBC_TRIPOLAR_FOLD
      !! is accepted only on the NORTH edge; (b) the fold needs periodic west and
      !! east; (c) it needs nghost >= 3. The reverse rule (a tripolar grid requires
      !! the fold tag) is checked at the configure-metrics site.
      type(ocean_bc_state_t), intent(inout) :: this
      integer, intent(out), optional :: ierr
         !! Non-zero on a tripolar-fold configuration violation when
         !! present; absent behaves as today (`error stop`).

      logical :: n_fold

      n_fold = (this%north%bc_type == OBC_TRIPOLAR_FOLD)

      ! Rule (a): only the north edge may carry the fold tag.
      if (this%west%bc_type == OBC_TRIPOLAR_FOLD .or. &
          this%east%bc_type == OBC_TRIPOLAR_FOLD .or. &
          this%south%bc_type == OBC_TRIPOLAR_FOLD) then
         call logger%error("ocean_bc_validate_fold: tripolar_fold is accepted "// &
                           "only on the north edge")
         if (present(ierr)) then
            ierr = OCEAN_STATUS_ERR_SETUP
            return
         end if

         error stop "ocean_bc_validate_fold: tripolar_fold is accepted only on the north edge"
      end if

      if (n_fold) then
         ! Rule (b): periodic west+east mandatory.
         if (this%west%bc_type /= OBC_PERIODIC .or. &
             this%east%bc_type /= OBC_PERIODIC) then
            call logger%error("ocean_bc_validate_fold: north='tripolar_fold' "// &
                              "requires periodic west+east edges")
            if (present(ierr)) then
               ierr = OCEAN_STATUS_ERR_SETUP
               return
            end if

            error stop "ocean_bc_validate_fold: north='tripolar_fold' requires periodic west+east edges"
         end if
         ! Rule (c): ghost width.
         if (this%nghost < 3) then
            call logger%error("ocean_bc_validate_fold: tripolar_fold requires "// &
                              "nghost >= 3 (PPM + biharmonic stencil depth)")
            if (present(ierr)) then
               ierr = OCEAN_STATUS_ERR_SETUP
               return
            end if

            error stop "ocean_bc_validate_fold: tripolar_fold requires nghost >= 3 (PPM + biharmonic stencil depth)"
         end if
      end if

      ! Rank-local: only the rank that owns the physical north edge folds.
      this%north_fold = n_fold .and. this%has_north
      if (present(ierr)) ierr = OCEAN_STATUS_OK
   end subroutine ocean_bc_validate_fold

   subroutine ocean_bc_state_destroy(this)
      type(ocean_bc_state_t), intent(inout) :: this
      this%is_init = .false.
      if (allocated(this%west%clamped_tracer)) deallocate (this%west%clamped_tracer)
      if (allocated(this%east%clamped_tracer)) deallocate (this%east%clamped_tracer)
      if (allocated(this%south%clamped_tracer)) deallocate (this%south%clamped_tracer)
      if (allocated(this%north%clamped_tracer)) deallocate (this%north%clamped_tracer)
      if (allocated(this%eta_old_west)) deallocate (this%eta_old_west)
      if (allocated(this%eta_old_east)) deallocate (this%eta_old_east)
      if (allocated(this%eta_old_south)) deallocate (this%eta_old_south)
      if (allocated(this%eta_old_north)) deallocate (this%eta_old_north)
      ! Reservoir arrays.
      if (allocated(this%tres_west)) deallocate (this%tres_west)
      if (allocated(this%tres_east)) deallocate (this%tres_east)
      if (allocated(this%tres_south)) deallocate (this%tres_south)
      if (allocated(this%tres_north)) deallocate (this%tres_north)
      ! Orlanski radiation arrays.
      if (allocated(this%rx_west)) deallocate (this%rx_west)
      if (allocated(this%rx_east)) deallocate (this%rx_east)
      if (allocated(this%rx_south)) deallocate (this%rx_south)
      if (allocated(this%rx_north)) deallocate (this%rx_north)
      if (allocated(this%u_prev_west)) deallocate (this%u_prev_west)
      if (allocated(this%u_prev_east)) deallocate (this%u_prev_east)
      if (allocated(this%u_prev_south)) deallocate (this%u_prev_south)
      if (allocated(this%u_prev_north)) deallocate (this%u_prev_north)
      if (allocated(this%data_u_west)) deallocate (this%data_u_west)
      if (allocated(this%data_u_east)) deallocate (this%data_u_east)
      if (allocated(this%data_v_south)) deallocate (this%data_v_south)
      if (allocated(this%data_v_north)) deallocate (this%data_v_north)
      if (allocated(this%data_ub_west)) deallocate (this%data_ub_west)
      if (allocated(this%data_ub_east)) deallocate (this%data_ub_east)
      if (allocated(this%data_vb_south)) deallocate (this%data_vb_south)
      if (allocated(this%data_vb_north)) deallocate (this%data_vb_north)
      if (allocated(this%data_eta_west)) deallocate (this%data_eta_west)
      if (allocated(this%data_eta_east)) deallocate (this%data_eta_east)
      if (allocated(this%data_eta_south)) deallocate (this%data_eta_south)
      if (allocated(this%data_eta_north)) deallocate (this%data_eta_north)
      if (allocated(this%data_tracer_west)) deallocate (this%data_tracer_west)
      if (allocated(this%data_tracer_east)) deallocate (this%data_tracer_east)
      if (allocated(this%data_tracer_south)) deallocate (this%data_tracer_south)
      if (allocated(this%data_tracer_north)) deallocate (this%data_tracer_north)
   end subroutine ocean_bc_state_destroy

   subroutine ocean_bc_state_enter_data(this)
      !! GPU mapping for `ocean_bc_state_t`.
      !!
      !! Parent-first rule (design §1, GPU storage): `copyin(this)` MUST precede
      !! the component copies so the device descriptor for `this` is live before
      !! the component attach.  Reverse applies on exit (components first, parent
      !! last).  Missing the parent copyin causes UVM-page-fault per DC launch.
      !!
      !! The reservoir and Orlanski radiation arrays are mapped; the data_* arrays of edges that read a file.
      !! They are allocated before this runs and filled on the device once per step.
      type(ocean_bc_state_t), intent(inout) :: this
      if (.not. this%is_init) return
      !$omp target enter data map(to: this)
      if (allocated(this%tres_west)) then
         !$omp target enter data map(to: this%tres_west)
      end if
      if (allocated(this%tres_east)) then
         !$omp target enter data map(to: this%tres_east)
      end if
      if (allocated(this%tres_south)) then
         !$omp target enter data map(to: this%tres_south)
      end if
      if (allocated(this%tres_north)) then
         !$omp target enter data map(to: this%tres_north)
      end if
      ! Orlanski rx and u_prev arrays (§2, v2).
      if (allocated(this%rx_west)) then
         !$omp target enter data map(to: this%rx_west)
      end if
      if (allocated(this%rx_east)) then
         !$omp target enter data map(to: this%rx_east)
      end if
      if (allocated(this%rx_south)) then
         !$omp target enter data map(to: this%rx_south)
      end if
      if (allocated(this%rx_north)) then
         !$omp target enter data map(to: this%rx_north)
      end if
      if (allocated(this%u_prev_west)) then
         !$omp target enter data map(to: this%u_prev_west)
      end if
      if (allocated(this%u_prev_east)) then
         !$omp target enter data map(to: this%u_prev_east)
      end if
      if (allocated(this%u_prev_south)) then
         !$omp target enter data map(to: this%u_prev_south)
      end if
      if (allocated(this%u_prev_north)) then
         !$omp target enter data map(to: this%u_prev_north)
      end if
      ! Boundary data read from files.
      if (allocated(this%data_u_west)) then
         !$omp target enter data map(to: this%data_u_west)
      end if
      if (allocated(this%data_ub_west)) then
         !$omp target enter data map(to: this%data_ub_west)
      end if
      if (allocated(this%data_eta_west)) then
         !$omp target enter data map(to: this%data_eta_west)
      end if
      if (allocated(this%data_tracer_west)) then
         !$omp target enter data map(to: this%data_tracer_west)
      end if
      if (allocated(this%data_u_east)) then
         !$omp target enter data map(to: this%data_u_east)
      end if
      if (allocated(this%data_ub_east)) then
         !$omp target enter data map(to: this%data_ub_east)
      end if
      if (allocated(this%data_eta_east)) then
         !$omp target enter data map(to: this%data_eta_east)
      end if
      if (allocated(this%data_tracer_east)) then
         !$omp target enter data map(to: this%data_tracer_east)
      end if
      if (allocated(this%data_v_south)) then
         !$omp target enter data map(to: this%data_v_south)
      end if
      if (allocated(this%data_vb_south)) then
         !$omp target enter data map(to: this%data_vb_south)
      end if
      if (allocated(this%data_eta_south)) then
         !$omp target enter data map(to: this%data_eta_south)
      end if
      if (allocated(this%data_tracer_south)) then
         !$omp target enter data map(to: this%data_tracer_south)
      end if
      if (allocated(this%data_v_north)) then
         !$omp target enter data map(to: this%data_v_north)
      end if
      if (allocated(this%data_vb_north)) then
         !$omp target enter data map(to: this%data_vb_north)
      end if
      if (allocated(this%data_eta_north)) then
         !$omp target enter data map(to: this%data_eta_north)
      end if
      if (allocated(this%data_tracer_north)) then
         !$omp target enter data map(to: this%data_tracer_north)
      end if
   end subroutine ocean_bc_state_enter_data

   subroutine ocean_bc_state_exit_data(this)
      !! GPU unmapping — components first, parent last (reverse of enter_data).
      type(ocean_bc_state_t), intent(inout) :: this
      if (.not. this%is_init) return
      ! Boundary data read from files.
      if (allocated(this%data_tracer_north)) then
         !$omp target exit data map(delete: this%data_tracer_north)
      end if
      if (allocated(this%data_eta_north)) then
         !$omp target exit data map(delete: this%data_eta_north)
      end if
      if (allocated(this%data_vb_north)) then
         !$omp target exit data map(delete: this%data_vb_north)
      end if
      if (allocated(this%data_v_north)) then
         !$omp target exit data map(delete: this%data_v_north)
      end if
      if (allocated(this%data_tracer_south)) then
         !$omp target exit data map(delete: this%data_tracer_south)
      end if
      if (allocated(this%data_eta_south)) then
         !$omp target exit data map(delete: this%data_eta_south)
      end if
      if (allocated(this%data_vb_south)) then
         !$omp target exit data map(delete: this%data_vb_south)
      end if
      if (allocated(this%data_v_south)) then
         !$omp target exit data map(delete: this%data_v_south)
      end if
      if (allocated(this%data_tracer_east)) then
         !$omp target exit data map(delete: this%data_tracer_east)
      end if
      if (allocated(this%data_eta_east)) then
         !$omp target exit data map(delete: this%data_eta_east)
      end if
      if (allocated(this%data_ub_east)) then
         !$omp target exit data map(delete: this%data_ub_east)
      end if
      if (allocated(this%data_u_east)) then
         !$omp target exit data map(delete: this%data_u_east)
      end if
      if (allocated(this%data_tracer_west)) then
         !$omp target exit data map(delete: this%data_tracer_west)
      end if
      if (allocated(this%data_eta_west)) then
         !$omp target exit data map(delete: this%data_eta_west)
      end if
      if (allocated(this%data_ub_west)) then
         !$omp target exit data map(delete: this%data_ub_west)
      end if
      if (allocated(this%data_u_west)) then
         !$omp target exit data map(delete: this%data_u_west)
      end if
      ! Orlanski arrays (§2, v2) — reverse allocation order.
      if (allocated(this%u_prev_north)) then
         !$omp target exit data map(delete: this%u_prev_north)
      end if
      if (allocated(this%u_prev_south)) then
         !$omp target exit data map(delete: this%u_prev_south)
      end if
      if (allocated(this%u_prev_east)) then
         !$omp target exit data map(delete: this%u_prev_east)
      end if
      if (allocated(this%u_prev_west)) then
         !$omp target exit data map(delete: this%u_prev_west)
      end if
      if (allocated(this%rx_north)) then
         !$omp target exit data map(delete: this%rx_north)
      end if
      if (allocated(this%rx_south)) then
         !$omp target exit data map(delete: this%rx_south)
      end if
      if (allocated(this%rx_east)) then
         !$omp target exit data map(delete: this%rx_east)
      end if
      if (allocated(this%rx_west)) then
         !$omp target exit data map(delete: this%rx_west)
      end if
      ! Reservoir arrays.
      if (allocated(this%tres_north)) then
         !$omp target exit data map(delete: this%tres_north)
      end if
      if (allocated(this%tres_south)) then
         !$omp target exit data map(delete: this%tres_south)
      end if
      if (allocated(this%tres_east)) then
         !$omp target exit data map(delete: this%tres_east)
      end if
      if (allocated(this%tres_west)) then
         !$omp target exit data map(delete: this%tres_west)
      end if
      !$omp target exit data map(delete: this)
   end subroutine ocean_bc_state_exit_data

   pure subroutine ocean_bc_state_set_edges(this, has_west, has_east, has_south, has_north)
      !! Set the physical-domain-edge flags from a decomposition descriptor.
      !! Called once by the driver after configure_ocean_bc so kernels can
      !! gate wall / BC / periodic closures on physical edges (a subdomain
      !! seam is never a wall), and re-derives the rank-local `north_fold`
      !! (the fold is applied only by the rank that owns the north edge).
      !! Default .true. keeps single-rank bit-identity.
      type(ocean_bc_state_t), intent(inout) :: this
      logical, intent(in) :: has_west
         !! True when the west edge is a physical domain edge, false at an MPI seam.
      logical, intent(in) :: has_east
         !! True when the east edge is a physical domain edge, false at an MPI seam.
      logical, intent(in) :: has_south
         !! True when the south edge is a physical domain edge, false at an MPI seam.
      logical, intent(in) :: has_north
         !! True when the north edge is a physical domain edge, false at an MPI seam.
      this%has_west = has_west
      this%has_east = has_east
      this%has_south = has_south
      this%has_north = has_north
      ! The tripolar fold is a north-EDGE operation: a rank whose north edge
      ! is an MPI seam must not fold (see `north_fold`).
      this%north_fold = (this%north%bc_type == OBC_TRIPOLAR_FOLD) .and. has_north
   end subroutine ocean_bc_state_set_edges

   subroutine ocean_bc_state_set_topology(this, periodic_x, periodic_y, ierr)
      !! Pre-create grid topology injection: force per-dimension periodicity
      !! (the grid owns periodicity, see `docs/ocean_python_api_plan.md` S5b)
      !! instead of the per-edge `[ocean.bc]` tags. Sets `periodic_x`/`periodic_y`
      !! and back-fills both edge tags on each periodic axis, so a west/east or
      !! south/north mismatch cannot be expressed. Other axes keep the tags
      !! `configure_ocean_bc` derived. Call AFTER `configure_ocean_bc` and BEFORE
      !! anything reading `periodic_x`/`_y` (periodic ghost wrap, `ocean_halo_init`,
      !! `configure_ocean_land_mask`).
      type(ocean_bc_state_t), intent(inout) :: this
      logical, intent(in) :: periodic_x
      logical, intent(in) :: periodic_y
      integer, intent(out), optional :: ierr
         !! Non-zero (`OCEAN_STATUS_ERR_SETUP`) when a requested periodic
         !! axis violates the `nghost >= 3` PPM/biharmonic stencil-depth
         !! requirement (`ocean_bc_validate_periodic`'s rule (c), mirrored
         !! here since this entry point bypasses that routine) when
         !! present; absent behaves as today (`error stop`).

      if ((periodic_x .or. periodic_y) .and. this%nghost < 3) then
         call logger%error("ocean_bc_state_set_topology: periodic topology requires "// &
                           "nghost >= 3 (PPM + biharmonic stencil depth)")
         if (present(ierr)) then
            ierr = OCEAN_STATUS_ERR_SETUP
            return
         end if
         error stop "ocean_bc_state_set_topology: periodic topology requires nghost >= 3"
      end if

      this%periodic_x = periodic_x
      this%periodic_y = periodic_y
      if (periodic_x) then
         this%west%bc_type = OBC_PERIODIC
         this%east%bc_type = OBC_PERIODIC
      end if
      if (periodic_y) then
         this%south%bc_type = OBC_PERIODIC
         this%north%bc_type = OBC_PERIODIC
      end if
      if (present(ierr)) ierr = OCEAN_STATUS_OK
   end subroutine ocean_bc_state_set_topology

   pure function ocean_bc_type_from_string(name) result(bc_type)
      !! Convert a config-input edge string → integer OBC tag.  Case-INSENSITIVE (`to_lower`), so
      !! "OPEN"/"Open"/"open" all parse to `OBC_OPEN`.  An unrecognised name returns `OBC_INVALID`: a typo
      !! must NOT silently close the boundary to a wall.  `validate_config` rejects `OBC_INVALID` (naming
      !! the edge) before `configure_ocean_bc` consumes any parse result.
      !! no production caller ever sees the sentinel at a live edge.
      character(len=*), intent(in) :: name
      integer :: bc_type
      select case (to_lower(trim(name)))
      case ("wall")
         bc_type = OBC_WALL
      case ("open")
         bc_type = OBC_OPEN
      case ("tidal")
         bc_type = OBC_TIDAL
      case ("nested")
         bc_type = OBC_NESTED
      case ("inflow")
         bc_type = OBC_INFLOW
      case ("discharge")
         bc_type = OBC_DISCHARGE
      case ("clamped")
         bc_type = OBC_CLAMPED
      case ("sponge")
         bc_type = OBC_SPONGE
      case ("chapman")
         bc_type = OBC_CHAPMAN
      case ("periodic")
         bc_type = OBC_PERIODIC
      case ("tripolar_fold")
         bc_type = OBC_TRIPOLAR_FOLD
      case default
         bc_type = OBC_INVALID
      end select
   end function ocean_bc_type_from_string

   pure integer function ocean_bc_outer_face_tag(bc_type) result(tag)
      !! The tag an edge's OUTER FACE behaves as for the no-normal-flow closures
      !! (continuity mass-flux zeroing, `uhbt`/`vhbt` wall reconciliation, lateral
      !! tracer-diffusion walls).
      !!
      !! `OBC_SPONGE` is a wall at its outer face (the relaxation band is interior),
      !! so it maps to `OBC_WALL`; every other tag is returned unchanged. Closures
      !! must test the mapped tag, not the raw one: a raw `== OBC_WALL` test leaves
      !! the slow continuity open while the barotropic mode is shut, and the ghost
      !! row beyond the face becomes an unbudgeted mass reservoir.
      integer, intent(in) :: bc_type
         !! Raw per-edge tag (`ocean_bc_face_tag_t%bc_type`).
      tag = bc_type
      if (bc_type == OBC_SPONGE) tag = OBC_WALL
   end function ocean_bc_outer_face_tag

   pure function obc_match_constituent(omega) result(ic)
      !! Resolve an OBC edge constituent's angular frequency `omega` (rad/s)
      !! to the tide catalog index (`rdb_ocean_tide_astro::TIDE_OMEGA`) whose
      !! frequency matches within the relative tolerance `OBC_TIDE_MATCH_TOL`.
      !! Returns 0 when no catalog entry is within tolerance (unknown
      !! constituent) or when `omega <= 0` — the caller (OBC setup) converts a
      !! 0 to a fail-loud `error stop`, keeping this function `pure`.
      real(wp), intent(in) :: omega
      integer :: ic
      integer :: c, best_c
      real(wp) :: best_rel, rel
      ic = 0
      if (omega <= 0.0_wp) return
      best_c = 0
      best_rel = huge(1.0_wp)
      do c = 1, TIDES_CATALOG_SIZE
         rel = abs(omega - TIDE_OMEGA(c))/omega
         if (rel < best_rel) then
            best_rel = rel
            best_c = c
         end if
      end do
      if (best_rel <= OBC_TIDE_MATCH_TOL) ic = best_c
   end function obc_match_constituent

   pure subroutine obc_tide_nodal_fill(face, f_all, u_all, v_all, ierr)
      !! Bake the nodal/astronomical correction into one edge's per-constituent
      !! `tidal_fnodal` / `tidal_arg`.  For each of `face%n_tidal_constituents`,
      !! resolve the constituent by frequency (`obc_match_constituent`) and set
      !! `tidal_fnodal(nc) = f_all(ic)`, `tidal_arg(nc) = v_all(ic) + u_all(ic)`.
      !! `f_all` / `u_all` come from `nodal_fu`, `v_all` from
      !! `equilibrium_arguments`, all sized `TIDES_CATALOG_SIZE`.  On an
      !! unmatched constituent it leaves that entry untouched and returns
      !! `ierr = nc` (the 1-based edge slot that failed) so the caller can fail
      !! loud; `ierr = 0` on success.  `pure` — no logging / no `error stop`.
      type(ocean_bc_face_tag_t), intent(inout) :: face
      real(wp), intent(in) :: f_all(TIDES_CATALOG_SIZE)
      real(wp), intent(in) :: u_all(TIDES_CATALOG_SIZE)
      real(wp), intent(in) :: v_all(TIDES_CATALOG_SIZE)
      integer, intent(out) :: ierr
      integer :: nc, ic
      ierr = 0
      do nc = 1, face%n_tidal_constituents
         ic = obc_match_constituent(face%tidal_omega(nc))
         if (ic == 0) then
            ierr = nc
            return
         end if
         face%tidal_fnodal(nc) = f_all(ic)
         face%tidal_arg(nc) = v_all(ic) + u_all(ic)
      end do
   end subroutine obc_tide_nodal_fill

   pure function ocean_bc_state_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the boundary state slot (0 when
      !! unallocated).
      class(ocean_bc_state_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%eta_old_west) &
               + arr_bytes(this%eta_old_east) &
               + arr_bytes(this%eta_old_south) &
               + arr_bytes(this%eta_old_north) &
               + arr_bytes(this%tres_west) &
               + arr_bytes(this%tres_east) &
               + arr_bytes(this%tres_south) &
               + arr_bytes(this%tres_north) &
               + arr_bytes(this%rx_west) &
               + arr_bytes(this%rx_east) &
               + arr_bytes(this%rx_south) &
               + arr_bytes(this%rx_north) &
               + arr_bytes(this%u_prev_west) &
               + arr_bytes(this%u_prev_east) &
               + arr_bytes(this%u_prev_south) &
               + arr_bytes(this%u_prev_north) &
               + arr_bytes(this%data_u_west) &
               + arr_bytes(this%data_u_east) &
               + arr_bytes(this%data_v_south) &
               + arr_bytes(this%data_v_north) &
               + arr_bytes(this%data_ub_west) &
               + arr_bytes(this%data_ub_east) &
               + arr_bytes(this%data_vb_south) &
               + arr_bytes(this%data_vb_north) &
               + arr_bytes(this%data_eta_west) &
               + arr_bytes(this%data_eta_east) &
               + arr_bytes(this%data_eta_south) &
               + arr_bytes(this%data_eta_north) &
               + arr_bytes(this%data_tracer_west) &
               + arr_bytes(this%data_tracer_east) &
               + arr_bytes(this%data_tracer_south) &
               + arr_bytes(this%data_tracer_north)
   end function ocean_bc_state_bytes

end module rdb_ocean_boundary_types
