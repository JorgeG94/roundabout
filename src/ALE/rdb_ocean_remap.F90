!! ALE remap orchestrator for the ocean dynamical core (centre-cell pass).
module rdb_ocean_remap
   !! Drives the conservative vertical remap of `multilayer.h_layer` + every
   !! registered `multilayer.tracers(t)%c` from the current (Lagrangian) grid
   !! to `vcoord%target_h`. The kernel is the per-column `remap_column` from
   !! `rdb_remap_column` (shared with coastal); this module wires it across the
   !! registered tracer slot list plus the face-velocity pass.
   !!
   !! Per-column conservation: sum_k(h*c) is preserved to round-off (the
   !! content the bounding moves and the few-ulp sliver of a column-total
   !! mismatch land in the remap budget slot, which is how they are measured).
   !!
   !! **The tracer remap computes on the stored CONCENTRATION** (White &
   !! Adcroft 2008; Griffies et al. 2020).  The PPM reconstruction (Colella &
   !! Woodward 1984) and the overlap integral run on `c`, giving `c_new`
   !! directly; a vanished source layer is just a cell value in the stencil
   !! (it keeps its last `c`); the target is bounded by the source cells that
   !! contributed, and an empty target takes the mean of the source cell
   !! containing its bottom interface.  There are no read/write pool merges
   !! and no defect fold around the kernel.
#ifdef LFORTRAN_PASSING
   use rdb_constants, only: wp, REMAP_PCM, REMAP_PLM, REMAP_PPM, REMAP_PPM_H4, REMAP_PQM, &
                            H_VANISHED, H_DIV_EPS
#else
   use rdb_constants, only: WS_LANES, wp, REMAP_PCM, REMAP_PLM, REMAP_PPM, &
                            REMAP_PPM_H4, REMAP_PQM, H_VANISHED, H_DIV_EPS
#endif
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_grid, only: hgrid_t
#ifdef LFORTRAN_PASSING
   use rdb_remap_column, only: remap_column, REMAP_CLOSE_RTOL
#else
   use rdb_remap_column, only: remap_column, REMAP_NSLOT, REMAP_CLOSE_RTOL
#endif
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_column_pool, only: col_pool
   use rdb_eos, only: eos_t
   use rdb_field_pool, only: field_pool_acquire, field_pool_release
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_density_salinity, only: density_salinity
   use rdb_ocean_vcoord, only: ocean_vcoord_t, VCOORD_EULERIAN_Z, VCOORD_LAGRANGIAN, &
                               VCOORD_RHO, VCOORD_HYCOM, REMAP_WS_NCOL, REMAP_WS_NSLOT, &
                               ocean_vcoord_remap_ws_ensure, ocean_vcoord_fp_real, ocean_vcoord_fp_bind, &
                               ocean_vcoord_fp_unbind
   use rdb_tracer, only: TRACER_BUDGET_HEAT, TRACER_BUDGET_SALT
   implicit none
   private

   ! Degenerate-COLUMN guard for `rescale_anomaly_ke` — a face column whose
   ! whole depth is at or below the vanish marker has no barotropic mean to
   ! rescale about.  Aliased to `H_VANISHED` (same value) so there is ONE
   ! definition of "vanished" in the tree; it used to be a bare `1.5e-4_wp`
   ! literal here, which is a third definition waiting to drift from the
   ! constant of record.
   !
   ! Every test of the marker is a STRICT `>`: a layer sitting exactly ON it
   ! reads as vanished, which is what the geometric vcoord families rely on
   ! (see `rdb_vcoord :: vcoord_h_min_role`).
   real(wp), parameter :: H_FLOOR = H_VANISHED

   real(wp), parameter, public :: OCEAN_REMAP_PRECOND_RTOL = max(1.0e-9_wp, 128.0_wp*epsilon(1.0_wp))
      !! Relative tolerance on `sum(h_old) == sum(target_h)` for the
      !! precondition assertion.  The target builders reach the sum by a
      !! different arithmetic route than the continuity update does, so a
      !! few ulp of drift per layer is expected and is not the failure mode
      !! being hunted: the violations that matter (a degenerate column that
      !! manufactures `nz*h_min` of water, a short target that deletes its
      !! tail) are percent-level, decades above this.

   public :: ocean_apply_ale_remap_centres
   public :: ocean_remap_scan_preconditions
   public :: ocean_apply_ale_remap_faces
   public :: ocean_apply_ale_remap_step
   public :: ocean_remap_tracer_column   ! exposed for unit tests
   public :: ocean_remap_tracer_field_ws   ! reference kernel, exposed for the stream test
   public :: ocean_remap_tracer_field_stream
   public :: remap_use_stream
   public :: ocean_remap_variance_production

#ifdef LFORTRAN_PASSING
   integer, parameter :: RM_WL = 1
      !! LFortran 0.64 workaround (an imported parameter used as an explicit-shape dummy bound
      !! inside a PURE call becomes an impure getter under LFortran): the lane width, as `rdb_constants :: WS_LANES` on a CPU build.
   integer, parameter :: RM_NSLOT = 23
      !! Same workaround: `rdb_ocean_vcoord :: REMAP_WS_NSLOT`.  Keep in sync (=23).
   integer, parameter :: REMAP_NSLOT = 17
      !! Same workaround: `rdb_remap_column :: REMAP_NSLOT`, the `wsl` dummy bound of the
      !! pure `remap_column_l` this module gets from `rdb_remap_column_core.inc`.  Keep in sync (=17).
#else
   integer, parameter :: RM_WL = WS_LANES
      !! Lane width of the column-remap workspace (`rdb_constants :: WS_LANES`).
   integer, parameter :: RM_NSLOT = REMAP_WS_NSLOT
      !! Slots of the column-remap workspace.
#endif

   ! Slot layout of the column-remap workspace (a view of the shared `rdb_column_pool`),
   ! `ws(RM_WL, nz+1, RM_NSLOT, nblk)`: worker `w` owns lane `mod(w-1, RM_WL)+1`
   ! of block `(w-1)/RM_WL+1` and walks the columns `w, w+nwork, ...`.  Every
   ! per-column array of the remap kernels lives in a slot instead of a
   ! fixed-size local: no compile-time `nz` cap, and no CUDA local-memory
   ! reservation of (frame) x 2048 threads x every SM.
   integer, parameter :: S_HO = 1
      !! Source thickness column (cell or face).
   integer, parameter :: S_HN = 2
      !! Target thickness column.
   integer, parameter :: S_QO = 3
      !! Stored source value (tracer concentration / face velocity).
   integer, parameter :: S_QN = 4
      !! Remapped value.
   integer, parameter :: S_CDON = 5
      !! Donor-substituted source concentration (tracer path).
   integer, parameter :: S_CLAMP = 6
      !! Content the bounding moved (tracer path).
   integer, parameter :: S_OPEN = S_CDON
      !! 1 where the face layer is open, 0 where it is closed (velocity path).
   integer, parameter :: S_R0 = REMAP_WS_NCOL + 1
      !! First of the `REMAP_NSLOT` scratch slots of `remap_column_l`, shared
      !! (one at a time) with `remap_close_column_l` and `remap_bound_column`.

   ! The column-remap cores, inlined into this module's kernels (see the include).
#include "rdb_remap_column_consts.inc"

contains

   subroutine ocean_apply_ale_remap_centres(grid, vcoord, ms, bt_eta, bt_H_ref, method, eos, dt)
      !! Orchestrate the centre-cell pass of the ALE remap step (h_layer +
      !! tracers). Public only for the unit-test suite.
      !! Sequence: skip if EULERIAN_Z/LAGRANGIAN; snapshot column total + h_old;
      !! build `vcoord%target_h`; remap each tracer h_old→target_h via the PPM
      !! column kernel; set h_layer = target_h; recompute
      !! bt_eta = sum_k(h_layer) - bt_H_ref. Face velocities remapped separately.
      !! Takes bt_eta/bt_H_ref directly (not ocean_dyn_t) so this module sits
      !! below the split driver in the dependency tree.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vcoord_t), intent(inout) :: vcoord
      type(multilayer_state_t), intent(inout), target :: ms
      ! assumed-shape-ok: outer-driver allocatable; grid%nx_total available; deferred.
      real(wp), intent(inout) :: bt_eta(:, :)
         !! Free-surface anomaly η at cell centres (m).  Updated to
         !! `sum_k(h_layer) - bt_H_ref` on exit (step 7).
      real(wp), intent(in) :: bt_H_ref(:, :)  ! assumed-shape-ok: same as bt_eta above
         !! Reference column depth H (m, positive-down).  Constant for
         !! the ocean path; passed in so the routine doesn't need a
         !! handle on the split-driver state.
      type(eos_t), intent(in), optional :: eos
         !! Device-resident EOS handle — required only for `VCOORD_RHO`
         !! (isopycnal density inversion); ignored by the geometric coords.
      real(wp), intent(in), optional :: dt
         !! Outer/thermo timestep (s) for the grid time-filter.  Absent or
         !! `regrid_time_scale = 0` (default) ⇒ filter skipped ⇒
         !! bit-identical.  See `ocean_apply_ale_remap_step`.
      integer, intent(in), optional :: method
         !! REMAP_PCM / REMAP_PLM / REMAP_PPM. Defaults to PPM (parabolic stencil
         !! cuts the spurious vertical mixing a 1st-order limiter introduces).

      integer :: t, m, nx, ny, nz
      real(wp) :: wtd
      logical :: do_tfilter, use_stream
      real(wp), pointer, contiguous :: s_rho(:, :, :)

      ! Eulerian-z and Lagrangian/isopycnal both skip remap: the former
      ! holds h at H·dsig via vert-advection cancellation, the latter
      ! lets h evolve freely (target = current h).
      if (vcoord%coord_type == VCOORD_EULERIAN_Z .or. &
          vcoord%coord_type == VCOORD_LAGRANGIAN) return
      if (.not. vcoord%is_init) return
      if (.not. allocated(ms%h_layer)) return

      m = REMAP_PPM
      if (present(method)) m = method
      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      ! Call scratch (`remap_conc_*`, the stream fields): the field pool, held to the end.
      call field_pool_acquire(ocean_vcoord_fp_real(vcoord), 0_int64, "ale_remap")
      call ocean_vcoord_fp_bind(vcoord)

      ! --- 2-4a. Column total, h_old snapshot and the h_ref the target_h build reads
      call rmc_snapshot_impl(nx, ny, nz, ms%h_layer, bt_eta, vcoord%remap_total_h, &
                             vcoord%remap_h_old, vcoord%remap_h_ref)

      ! --- 4. Populate target_h (geometric vs isopycnal dispatch) ---
      if ((vcoord%coord_type == VCOORD_RHO .or. vcoord%coord_type == VCOORD_HYCOM) &
          .and. present(eos) .and. allocated(ms%tracers) &
          .and. ms%idx_temperature > 0 .and. ms%idx_salinity > 0) then
         call density_salinity(ms, s_rho)
         call build_ts_concentration(nx, ny, nz, &
                                     ms%tracers(ms%idx_temperature)%c, &
                                     s_rho, vcoord%remap_conc_t, vcoord%remap_conc_s)
         ! HYCOM = RHO inversion + z*-floor/monotonize deltas (hybrid=.true.);
         ! pure RHO passes hybrid=.false. (bit-identical to RHO-only kernel).
         call vcoord%compute_target_h_rho(vcoord%remap_h_ref, bt_eta, &
                                          vcoord%remap_conc_t, vcoord%remap_conc_s, eos, &
                                          hybrid=(vcoord%coord_type == VCOORD_HYCOM))
      else
         call vcoord%compute_target_h(vcoord%remap_h_ref, bt_eta)
      end if

      ! --- 4b. Grid time-filter (White & Adcroft 2008): relax target toward it
      ! from the old grid by wtd = dt/(τ+dt). Convex blend ⇒ column total
      ! conserved. τ=0 (default) or dt absent ⇒ skipped, bit-identical.
      do_tfilter = vcoord%regrid_time_scale > 0.0_wp .and. present(dt)
      if (do_tfilter) then
         wtd = dt/(vcoord%regrid_time_scale + dt)
         call rmp_tfilter_impl(nx, ny, nz, wtd, vcoord%remap_h_old, vcoord%target_h)
      end if

      ! --- 4c. Close each target column onto its source total (bit for bit) so
      ! the overlap sweep neither drops nor dilutes the top sliver.
      call ocean_vcoord_remap_ws_ensure(vcoord)
      call ocean_remap_close_targets(nx, ny, nz, vcoord%remap_h_old, ms%k_top, vcoord%target_h, &
                                     vcoord%remap_nwork, vcoord%remap_nzw, vcoord%remap_nblk, col_pool)

      ! --- 5. Remap every tracer ---
      use_stream = remap_use_stream(vcoord, nz, m, vcoord%remap_boundary_extrap, &
                                    vcoord%remap_nonuniform_weights)
      if (allocated(ms%tracers)) then
         do t = 1, size(ms%tracers)
            if (.not. allocated(ms%tracers(t)%c)) cycle
            select case (ms%tracers(t)%budget_id)
            case (TRACER_BUDGET_HEAT)
               if (use_stream) then
                  call ocean_remap_tracer_field_stream( &
                     nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, ms%tracers(t)%c, &
                     vcoord%remap_c_old, vcoord%remap_z_old, vcoord%remap_z_new, &
                     vcoord%remap_q_l, vcoord%remap_q_r, vcoord%remap_q_6, &
                     budget=ms%heat_budget_remap)
               else
                  call ocean_vcoord_remap_ws_ensure(vcoord)
                  call ocean_remap_tracer_field_ws( &
                     nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, ms%tracers(t)%c, m, &
                     vcoord%remap_boundary_extrap, vcoord%remap_nonuniform_weights, &
                     vcoord%remap_nwork, vcoord%remap_nzw, vcoord%remap_nblk, col_pool, &
                     budget=ms%heat_budget_remap)
               end if
            case (TRACER_BUDGET_SALT)
               if (use_stream) then
                  call ocean_remap_tracer_field_stream( &
                     nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, ms%tracers(t)%c, &
                     vcoord%remap_c_old, vcoord%remap_z_old, vcoord%remap_z_new, &
                     vcoord%remap_q_l, vcoord%remap_q_r, vcoord%remap_q_6, &
                     budget=ms%salt_budget_remap)
               else
                  call ocean_vcoord_remap_ws_ensure(vcoord)
                  call ocean_remap_tracer_field_ws( &
                     nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, ms%tracers(t)%c, m, &
                     vcoord%remap_boundary_extrap, vcoord%remap_nonuniform_weights, &
                     vcoord%remap_nwork, vcoord%remap_nzw, vcoord%remap_nblk, col_pool, &
                     budget=ms%salt_budget_remap)
               end if
            case default
               if (use_stream) then
                  call ocean_remap_tracer_field_stream( &
                     nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, ms%tracers(t)%c, &
                     vcoord%remap_c_old, vcoord%remap_z_old, vcoord%remap_z_new, &
                     vcoord%remap_q_l, vcoord%remap_q_r, vcoord%remap_q_6)
               else
                  call ocean_vcoord_remap_ws_ensure(vcoord)
                  call ocean_remap_tracer_field_ws( &
                     nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, ms%tracers(t)%c, m, &
                     vcoord%remap_boundary_extrap, vcoord%remap_nonuniform_weights, &
                     vcoord%remap_nwork, vcoord%remap_nzw, vcoord%remap_nblk, col_pool)
               end if
            end select
         end do
      end if

      ! --- 6. h_layer = target_h; capture mass-budget delta ---
      ! --- 7. Recompute bt_eta from new sum (round-off-tight) ---
      call rmp_finalize_impl(nx, ny, nz, vcoord%target_h, vcoord%remap_h_old, bt_H_ref, &
                             ms%mass_budget_remap, ms%h_layer, bt_eta)
      call ocean_vcoord_fp_unbind(vcoord)
      call field_pool_release("ale_remap")
   end subroutine ocean_apply_ale_remap_centres

   pure subroutine ocean_remap_close_targets(nx, ny, nz, h_old, k_top, h_new, nwork, nzw, nblk, ws)
      !! Per-column `remap_close_column` over the domain: the driver's
      !! guarantee of the `sum(h_old) == sum(h_new)` precondition of the
      !! overlap sweep.  The residual goes to the first live layer at or below
      !! `k_top` (the rigid-top-aware surface layer, `nz` off a rigid top).
      !! Columns the remap does not regrid (target == source, land, vanished)
      !! have a zero or out-of-tolerance residual and are untouched.
      !! The face-velocity remaps close their own face columns (their totals
      !! are `0.5*(a+b)` sums that do not inherit this closure bitwise).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_old(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(inout) :: h_new(nx, ny, nz)
      integer, intent(in) :: nwork
         !! Workers (`vcoord%remap_nwork`).
      integer, intent(in) :: nzw, nblk
         !! Extents of `ws` (`vcoord%remap_nzw`, `vcoord%remap_nblk`).
      real(wp), intent(inout) :: ws(RM_WL, nzw, RM_NSLOT, nblk)
         !! Column-remap workspace (`col_pool`); slot layout at the top
         !! of this module.

      integer :: w, lane, blk, col, i, j, k

      call remap_ws_check(nz, nwork, nzw, nblk)
      !$acc data present(ws)
      do concurrent(w=1:nwork) local(lane, blk, col, i, j, k)
         lane = mod(w - 1, RM_WL) + 1
         blk = (w - 1)/RM_WL + 1
         !$acc loop seq
         do col = w, nx*ny, nwork
            i = mod(col - 1, nx) + 1
            j = (col - 1)/nx + 1
            !$acc loop seq
            do k = 1, nz
               ws(lane, k, S_HO, blk) = h_old(i, j, k)
               ws(lane, k, S_HN, blk) = h_new(i, j, k)
            end do
            call remap_close_column_l(RM_WL, nz, ws(lane, 1, S_HO, blk), ws(lane, 1, S_HN, blk), k_top(i, j), &
                                      ws(lane, 1, S_R0, blk), ws(lane, 1, S_R0 + 1, blk))
            !$acc loop seq
            do k = 1, nz
               h_new(i, j, k) = ws(lane, k, S_HN, blk)
            end do
         end do
      end do
      !$acc end data
   end subroutine ocean_remap_close_targets

   pure subroutine remap_ws_check(nz, nwork, nzw, nblk)
      !! Fail loud on a column-remap workspace that cannot hold `nwork`
      !! workers of an `nz`-layer column.
      integer, intent(in) :: nz, nwork, nzw, nblk
      if (nz + 1 > nzw) error stop "rdb_ocean_remap: workspace shorter than nz + 1"
      if (nwork < 1 .or. nwork > RM_WL*(nblk - 1)) then
         error stop "rdb_ocean_remap: nwork out of range for the workspace"
      end if
   end subroutine remap_ws_check

   pure subroutine ocean_remap_tracer_field_ws(nx, ny, nz, h_old, h_new, c, method, &
                                               bnd_extrap, nonunif, nwork, nzw, nblk, ws, &
                                               budget, c_new_out, clamp_out)
      !! REFERENCE tracer remap of the stored concentration `c` on a caller workspace (production
      !! passes the shared column pool). Per column: donor-substituted `c_don`; per-column remap;
      !! each filler's excess `c_old - c_don` added back over its overlap; bounding and
      !! empty-target fallback (`remap_bound_column`); then `c = c_new`. Filler stale values never
      !! enter a live stencil, and `sum(h_old*c_old)` is conserved exactly. Concentration form
      !! (White & Adcroft 2008; Griffies et al. 2020): no pool merge, no defect fold.
      !! `budget` (optional) accumulates `h_new*c_new - h_old*c_old` before the overwrite.
      !! Flat args: GPU codegen must not chase the array-of-derived-types pointer.
      !!
      !! `(h_old, h_new)` is the call boundary (`vcoord%remap_h_old`, `vcoord%target_h`).
      integer, intent(in) :: nx, ny, nz, method
      real(wp), intent(in) :: h_old(nx, ny, nz)
      real(wp), intent(in) :: h_new(nx, ny, nz)
      real(wp), intent(inout) :: c(nx, ny, nz)
         !! Tracer concentration: read as `c_old`, overwritten with `c_new`.
      logical, intent(in) :: bnd_extrap
         !! Linear-exact boundary-cell reconstruction in the column kernel
         !! (`[vcoord] remap_boundary_extrap`); `.false.` ⇒ the PCM
         !! flatten.
      logical, intent(in) :: nonunif
         !! Non-uniform-grid PLM/PPM reconstruction weights in the column
         !! kernel (`[vcoord] remap_nonuniform_weights`); `.false.` ⇒ the
         !! equal-thickness specialisations.
      integer, intent(in) :: nwork
         !! Workers (`vcoord%remap_nwork`).
      integer, intent(in) :: nzw, nblk
         !! Extents of `ws` (`vcoord%remap_nzw`, `vcoord%remap_nblk`).
      real(wp), intent(inout) :: ws(RM_WL, nzw, RM_NSLOT, nblk)
         !! Column-remap workspace (`col_pool`); slot layout at the top
         !! of this module.
      real(wp), intent(inout), optional :: budget(nx, ny, nz)
      real(wp), intent(inout), optional :: c_new_out(nx, ny, nz)
         !! Diagnostic / test hook: the bounded target concentration.
      real(wp), intent(inout), optional :: clamp_out(nx, ny, nz)
         !! Diagnostic / test hook: the content the bounding moved,
         !! `h_new·(c_bounded − c_raw)`.
      integer :: w, lane, blk, col, i, j, k
      real(wp) :: p_new, p_old

      call remap_ws_check(nz, nwork, nzw, nblk)
      ! Gate the budget write INSIDE the one loop (as vdiff does); splitting
      ! present(budget) into two loops makes NVHPC compile the no-budget branch
      ! ~25x slower.
      !$acc data present(ws)
      do concurrent(w=1:nwork) local(lane, blk, col, i, j, k, p_new, p_old)
         lane = mod(w - 1, RM_WL) + 1
         blk = (w - 1)/RM_WL + 1
         !$acc loop seq
         do col = w, nx*ny, nwork
            i = mod(col - 1, nx) + 1
            j = (col - 1)/nx + 1
            !$acc loop seq
            do k = 1, nz
               ws(lane, k, S_HO, blk) = h_old(i, j, k)
               ws(lane, k, S_HN, blk) = h_new(i, j, k)
               ws(lane, k, S_QO, blk) = c(i, j, k)
            end do
            call rdb_vl_column_conc_l(RM_WL, nz, ws(lane, 1, S_HO, blk), ws(lane, 1, S_QO, blk), ws(lane, 1, S_CDON, blk))
            call remap_column_l(method, RM_WL, nz, nzw, ws(lane, 1, S_HO, blk), ws(lane, 1, S_HN, blk), &
                                ws(lane, 1, S_CDON, blk), ws(lane, 1, S_QN, blk), bnd_extrap, nonunif, ws(lane, 1, S_R0, blk))
            call remap_add_filler_excess(RM_WL, nz, ws(lane, 1, S_HO, blk), ws(lane, 1, S_HN, blk), ws(lane, 1, S_CDON, blk), &
                                         ws(lane, 1, S_QO, blk), ws(lane, 1, S_QN, blk))
            call remap_bound_column(RM_WL, nz, ws(lane, 1, S_HO, blk), ws(lane, 1, S_HN, blk), ws(lane, 1, S_CDON, blk), &
                                    ws(lane, 1, S_QO, blk), ws(lane, 1, S_QN, blk), ws(lane, 1, S_CLAMP, blk), bnd_extrap, &
                                    ws(lane, 1, S_R0, blk), ws(lane, 1, S_R0 + 1, blk))
            !$acc loop seq
            do k = 1, nz
               if (present(budget)) then
                  p_new = ws(lane, k, S_HN, blk)*ws(lane, k, S_QN, blk)
                  p_old = ws(lane, k, S_HO, blk)*ws(lane, k, S_QO, blk)
                  budget(i, j, k) = budget(i, j, k) + (p_new - p_old)
               end if
               if (present(c_new_out)) c_new_out(i, j, k) = ws(lane, k, S_QN, blk)
               if (present(clamp_out)) clamp_out(i, j, k) = ws(lane, k, S_CLAMP, blk)
               c(i, j, k) = ws(lane, k, S_QN, blk)
            end do
         end do
      end do
      !$acc end data
   end subroutine ocean_remap_tracer_field_ws

   subroutine remap_variance_open(vcoord, budget_id, nx, ny, nz, c)
      !! Keep heat's or salt's concentration ahead of its remap when `*_varprod_remap` is requested.
      type(ocean_vcoord_t), intent(inout) :: vcoord
      integer, intent(in) :: budget_id, nx, ny, nz
      real(wp), intent(in) :: c(nx, ny, nz)
      if (budget_id == TRACER_BUDGET_HEAT .and. allocated(vcoord%varprod_t)) then
         call rmc_copy_impl(nx, ny, nz, c, vcoord%varprod_t)
      else if (budget_id == TRACER_BUDGET_SALT .and. allocated(vcoord%varprod_s)) then
         call rmc_copy_impl(nx, ny, nz, c, vcoord%varprod_s)
      end if
   end subroutine remap_variance_open

   subroutine remap_variance_close(vcoord, budget_id, nx, ny, nz, c, method, dt)
      !! Turn the concentration `remap_variance_open` kept into the variance production.
      type(ocean_vcoord_t), intent(inout) :: vcoord
      integer, intent(in) :: budget_id, nx, ny, nz, method
      real(wp), intent(in) :: c(nx, ny, nz)
      real(wp), intent(in), optional :: dt
         !! Time between remaps (s); without it the production is zero.
      real(wp) :: idt
      idt = 0.0_wp
      if (present(dt)) then
         if (dt > 0.0_wp) idt = 1.0_wp/dt
      end if
      if (budget_id == TRACER_BUDGET_HEAT .and. allocated(vcoord%varprod_t)) then
         call ocean_vcoord_remap_ws_ensure(vcoord)
         call ocean_remap_variance_production(nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, c, method, &
                                              vcoord%remap_boundary_extrap, vcoord%remap_nonuniform_weights, idt, &
                                              vcoord%remap_nwork, vcoord%remap_nzw, vcoord%remap_nblk, col_pool, &
                                              vcoord%varprod_t)
      else if (budget_id == TRACER_BUDGET_SALT .and. allocated(vcoord%varprod_s)) then
         call ocean_vcoord_remap_ws_ensure(vcoord)
         call ocean_remap_variance_production(nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, c, method, &
                                              vcoord%remap_boundary_extrap, vcoord%remap_nonuniform_weights, idt, &
                                              vcoord%remap_nwork, vcoord%remap_nzw, vcoord%remap_nblk, col_pool, &
                                              vcoord%varprod_s)
      end if
   end subroutine remap_variance_close

   pure subroutine rmc_copy_impl(nx, ny, nz, src, dst)
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: src(nx, ny, nz)
      real(wp), intent(inout) :: dst(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         dst(i, j, k) = src(i, j, k)
      end do
   end subroutine rmc_copy_impl

   pure subroutine ocean_remap_variance_production(nx, ny, nz, h_old, h_new, c_new, method, bnd_extrap, nonunif, &
                                                   idt, nwork, nzw, nblk, ws, vp)
      !! MOM6 `remapping_variance_production`. Cut the column at every old and new interface; with
      !! `c_s` the mean of the reconstruction in sub-cell `s`, layer `k` produces
      !! `sum_{s in old k} h_s (c_s - c_old)^2 - sum_{s in new k} h_s (c_s - c_new)^2`, whose column
      !! sum is the change of `sum(h c^2)`. The `c_s` come from the remap core itself, by remapping
      !! onto the cut grid `nz - 2` sub-cells at a time (the first and last target cells take the
      !! rest of the column), so every method is covered. Left at zero for fewer than 3 layers.
      integer, intent(in) :: nx, ny, nz, method
      real(wp), intent(in) :: h_old(nx, ny, nz), h_new(nx, ny, nz)
      real(wp), intent(in) :: c_new(nx, ny, nz)
         !! The remapped concentration.
      logical, intent(in) :: bnd_extrap, nonunif
      real(wp), intent(in) :: idt
         !! One over the time between remaps (1/s).
      integer, intent(in) :: nwork, nzw, nblk
      real(wp), intent(inout) :: ws(RM_WL, nzw, RM_NSLOT, nblk)
      real(wp), intent(inout) :: vp(nx, ny, nz)
         !! In: the concentration before the remap. Out: the production (conc2 m/s).
      integer :: w, lane, blk, col, i, j, k, ko, kn, ko0, kn0
      real(wp) :: r_o, r_n, r_o0, r_n0, tot, below, acc, dz, du

      call remap_ws_check(nz, nwork, nzw, nblk)
      !$acc data present(ws)
      do concurrent(w=1:nwork) local(lane, blk, col, i, j, k, ko, kn, ko0, kn0, r_o, r_n, r_o0, r_n0, tot, below, &
                                     acc, dz, du)
         lane = mod(w - 1, RM_WL) + 1
         blk = (w - 1)/RM_WL + 1
         !$acc loop seq
         do col = w, nx*ny, nwork
            i = mod(col - 1, nx) + 1
            j = (col - 1)/nx + 1
            tot = 0.0_wp
            !$acc loop seq
            do k = 1, nz
               ws(lane, k, S_HO, blk) = h_old(i, j, k)
               ws(lane, k, S_QO, blk) = vp(i, j, k)
               vp(i, j, k) = 0.0_wp
               tot = tot + h_old(i, j, k)
            end do
            if (nz < 3 .or. tot <= real(nz + 1, wp)*H_VANISHED) cycle
            call rdb_vl_column_conc_l(RM_WL, nz, ws(lane, 1, S_HO, blk), ws(lane, 1, S_QO, blk), ws(lane, 1, S_CDON, blk))
            ko = 1
            kn = 1
            r_o = h_old(i, j, 1)
            r_n = h_new(i, j, 1)
            below = 0.0_wp
            do while (ko <= nz .and. kn <= nz)
               ko0 = ko
               kn0 = kn
               r_o0 = r_o
               r_n0 = r_n
               acc = below
               ws(lane, 1, S_HN, blk) = below
               !$acc loop seq
               do k = 2, nz - 1
                  dz = 0.0_wp
                  if (ko <= nz .and. kn <= nz) then
                     dz = min(r_o, r_n)
                     if (r_o <= r_n) then
                        r_n = r_n - r_o
                        ko = ko + 1
                        if (ko <= nz) r_o = h_old(i, j, ko)
                     else
                        r_o = r_o - r_n
                        kn = kn + 1
                        if (kn <= nz) r_n = h_new(i, j, kn)
                     end if
                  end if
                  ws(lane, k, S_HN, blk) = dz
                  acc = acc + dz
               end do
               ws(lane, nz, S_HN, blk) = max(tot - acc, 0.0_wp)
               call remap_column_l(method, RM_WL, nz, nzw, ws(lane, 1, S_HO, blk), ws(lane, 1, S_HN, blk), &
                                   ws(lane, 1, S_CDON, blk), ws(lane, 1, S_QN, blk), bnd_extrap, nonunif, &
                                   ws(lane, 1, S_R0, blk))
               ! The same walk again, now with the sub-cell means.
               !$acc loop seq
               do k = 2, nz - 1
                  if (ko0 <= nz .and. kn0 <= nz) then
                     dz = ws(lane, k, S_HN, blk)
                     if (dz > H_VANISHED) then
                        du = ws(lane, k, S_QN, blk) - ws(lane, ko0, S_CDON, blk)
                        vp(i, j, ko0) = vp(i, j, ko0) + dz*du*du
                        du = ws(lane, k, S_QN, blk) - c_new(i, j, kn0)
                        vp(i, j, kn0) = vp(i, j, kn0) - dz*du*du
                     end if
                     if (r_o0 <= r_n0) then
                        r_n0 = r_n0 - r_o0
                        ko0 = ko0 + 1
                        if (ko0 <= nz) r_o0 = h_old(i, j, ko0)
                     else
                        r_o0 = r_o0 - r_n0
                        kn0 = kn0 + 1
                        if (kn0 <= nz) r_n0 = h_new(i, j, kn0)
                     end if
                  end if
               end do
               below = acc
            end do
            !$acc loop seq
            do k = 1, nz
               vp(i, j, k) = vp(i, j, k)*idt
            end do
         end do
      end do
      !$acc end data
   end subroutine ocean_remap_variance_production

   pure subroutine remap_bound_column(ld, nz, h_old_col, h_new_col, c_old, c_own, c_new, clamp_amt, &
                                      bnd_extrap, z_old, z_new)
      !$acc routine seq
      !! Concentration-form closure of one remapped column (reference path; stream kernel 3 does
      !! the same per cell). Per target layer `k`, over its contributing source cells:
      !!  * `h_new(k) > 0` with a contributor: clamp `c_new(k)` to `[min, max]` of `c_old` over the
      !!    contributors' stencils (White & Adcroft 2008; Griffies et al. 2020). A non-finite raw
      !!    value is left alone, since an `if/else` clamp would launder it.
      !!  * `h_new(k) <= 0` or no contributor: `c_new(k)` is the mean of the source cell holding
      !!    the target's bottom interface, never a made-up 0.
      !! `clamp_amt(k) = h_new(k)*(c_new_final - c_new_raw)` is the content moved; it is in the
      !! remap budget. Under `bnd_extrap` the range is widened by the mirror point `2c - c_nbr`
      !! (the boundary closure reaches outside `[c_nbr, c]`), so bounding stays a no-op there.
      integer, intent(in) :: ld
         !! Lane stride: 1 for a plain column, `RM_WL` for one lane of the
         !! column-remap workspace.
      integer, intent(in) :: nz
      real(wp), intent(in) :: h_old_col(ld, nz)
      real(wp), intent(in) :: h_new_col(ld, nz)
      real(wp), intent(in) :: c_old(ld, nz)
         !! Donor-substituted source concentration (`rdb_vl_column_conc`):
         !! the column the reconstruction was built on.
      real(wp), intent(in) :: c_own(ld, nz)
         !! STORED source concentration.  A filler contributor's profile is its
         !! donor parabola shifted by `c_own − c_old`, so its range is shifted
         !! the same; the empty-target fallback reads the stored value.
      real(wp), intent(inout) :: c_new(ld, nz)
         !! Raw target concentration in, bounded concentration out.
      real(wp), intent(out) :: clamp_amt(ld, nz)
      logical, intent(in) :: bnd_extrap
         !! The column kernel ran with the linear-exact boundary closure
         !! (`[vcoord] remap_boundary_extrap`): widen the range of the two
         !! boundary cells to the line they carry (see above).
      real(wp), intent(inout) :: z_old(ld, nz), z_new(ld, nz)
         !! Scratch: source / target interface heights.
      real(wp) :: zacc_o, zacc_n, zn_lo, zn_hi, zo_lo, zo_hi, overlap
      real(wp) :: c_lo, c_hi, c_raw, cs_lo, cs_hi
      integer :: k, ko, ko0, n_hit

      zacc_o = 0.0_wp
      zacc_n = 0.0_wp
      do k = 1, nz
         zacc_o = zacc_o + h_old_col(1, k)
         zacc_n = zacc_n + h_new_col(1, k)
         z_old(1, k) = zacc_o
         z_new(1, k) = zacc_n
      end do

      ko0 = 1
      do k = 1, nz
         zn_hi = z_new(1, k)
         zn_lo = 0.0_wp
         if (k > 1) zn_lo = z_new(1, k - 1)
         ! First source cell whose top lies above the target's bottom (z_old
         ! is non-decreasing, so the pointer only moves up with k).
         do while (ko0 <= nz)
            if (z_old(1, ko0) > zn_lo) exit
            ko0 = ko0 + 1
         end do
         c_raw = c_new(1, k)
         n_hit = 0
         c_lo = 0.0_wp
         c_hi = 0.0_wp
         if (h_new_col(1, k) > 0.0_wp) then
            ko = ko0
            zo_lo = 0.0_wp
            if (ko > 1 .and. ko <= nz) zo_lo = z_old(1, ko - 1)
            do while (ko <= nz)
               if (zo_lo >= zn_hi) exit
               zo_hi = z_old(1, ko)
               overlap = min(zn_hi, zo_hi) - max(zn_lo, zo_lo)
               if (overlap > 0.0_wp .and. h_old_col(1, ko) > 0.0_wp) then
                  ! Range of the contributor's reconstruction stencil
                  ! (ko-1, ko, ko+1): the limited parabola cannot leave it.
                  cs_lo = min(c_old(1, max(ko - 1, 1)), min(c_old(1, ko), c_old(1, min(ko + 1, nz))))
                  cs_hi = max(c_old(1, max(ko - 1, 1)), max(c_old(1, ko), c_old(1, min(ko + 1, nz))))
                  if (bnd_extrap .and. nz >= 2) then
                     if (ko == 1) then
                        cs_lo = min(cs_lo, 2.0_wp*c_old(1, 1) - c_old(1, 2))
                        cs_hi = max(cs_hi, 2.0_wp*c_old(1, 1) - c_old(1, 2))
                     else if (ko == nz) then
                        cs_lo = min(cs_lo, 2.0_wp*c_old(1, nz) - c_old(1, nz - 1))
                        cs_hi = max(cs_hi, 2.0_wp*c_old(1, nz) - c_old(1, nz - 1))
                     end if
                  end if
                  if (h_old_col(1, ko) <= H_VANISHED) then
                     cs_lo = cs_lo + (c_own(1, ko) - c_old(1, ko))
                     cs_hi = cs_hi + (c_own(1, ko) - c_old(1, ko))
                  end if
                  if (n_hit == 0) then
                     c_lo = cs_lo
                     c_hi = cs_hi
                  else
                     c_lo = min(c_lo, cs_lo)
                     c_hi = max(c_hi, cs_hi)
                  end if
                  n_hit = n_hit + 1
               end if
               zo_lo = zo_hi
               ko = ko + 1
            end do
         end if
         if (n_hit > 0) then
            if (ieee_is_finite(c_raw)) c_new(1, k) = max(c_lo, min(c_hi, c_raw))
         else
            c_new(1, k) = c_own(1, min(ko0, nz))
         end if
         clamp_amt(1, k) = h_new_col(1, k)*(c_new(1, k) - c_raw)
      end do
   end subroutine remap_bound_column

   pure subroutine remap_add_filler_excess(ld, nz, h_old_col, h_new_col, c_don, c_own, c_new)
      !$acc routine seq
      !! Reference-path half of the filler rule (the stream kernel 2 shifts the
      !! filler's parabola instead).  The column kernel ran on the
      !! donor-substituted `c_don`; each source filler `m` (`0 < h_old <=
      !! H_VANISHED`) owns `h_old(m)·(c_own(m) − c_don(m))` more, carried as a
      !! uniform offset over its interval: every target `k` with `h_new > 0`
      !! gains `s·overlap/h_new(k)`.  Exactly restores `sum(h_old·c_own)`.
      !! A column without fillers is untouched (bit-identical).
      integer, intent(in) :: ld
         !! Lane stride: 1 for a plain column, `RM_WL` for one lane of the
         !! column-remap workspace.
      integer, intent(in) :: nz
      real(wp), intent(in) :: h_old_col(ld, nz), h_new_col(ld, nz)
      real(wp), intent(in) :: c_don(ld, nz), c_own(ld, nz)
      real(wp), intent(inout) :: c_new(ld, nz)
      real(wp) :: zo_lo, zo_hi, zn_lo, zn_hi, overlap, s
      integer :: k, m

      zo_lo = 0.0_wp
      do m = 1, nz
         zo_hi = zo_lo + h_old_col(1, m)
         if (h_old_col(1, m) > 0.0_wp .and. h_old_col(1, m) <= H_VANISHED) then
            s = c_own(1, m) - c_don(1, m)
            if (s /= 0.0_wp) then
               zn_lo = 0.0_wp
               do k = 1, nz
                  zn_hi = zn_lo + h_new_col(1, k)
                  overlap = min(zn_hi, zo_hi) - max(zn_lo, zo_lo)
                  if (overlap > 0.0_wp .and. h_new_col(1, k) > 0.0_wp) then
                     c_new(1, k) = c_new(1, k) + s*overlap/h_new_col(1, k)
                  end if
                  zn_lo = zn_hi
               end do
            end if
         end if
         zo_lo = zo_hi
      end do
   end subroutine remap_add_filler_excess

   pure function remap_use_stream(vcoord, nz, method, bnd_extrap, nonunif) result(use_stream)
      !! Host-side dispatch of the tracer remap: `.true.` when the streaming
      !! kernel (`ocean_remap_tracer_field_stream`) can and should run.  The
      !! stream implements exactly the default PPM column (`REMAP_PPM`,
      !! `nz >= 3`, uniform-weight edges, PCM boundary cells) and needs its
      !! global scratch buffers (field-pool views the remap call binds); everything else (other methods,
      !! `nz <= 2`, `remap_boundary_extrap`, `remap_nonuniform_weights`,
      !! `[vcoord] remap_kernel = "reference"`) takes the per-column
      !! reference kernel (one worker per column on the column workspace).  The stream
      !! kernel has no per-column fallback, hence the decision is taken here,
      !! not per column.
      type(ocean_vcoord_t), intent(in) :: vcoord
      integer, intent(in) :: nz, method
      logical, intent(in) :: bnd_extrap, nonunif
      logical :: use_stream
      use_stream = vcoord%remap_stream .and. method == REMAP_PPM .and. nz >= 3 &
                   .and. .not. bnd_extrap .and. .not. nonunif
   end function remap_use_stream

   pure function remap_ppm_edge(ko, nz, c_m1, c_0, c_p1, c_p2) result(e_hi)
      !$acc routine seq
      !! Raw (unlimited) PPM edge between source cells `ko` and `ko+1` from
      !! the four-cell window `c(ko-1..ko+2)`: Colella & Woodward (1984) eq.
      !! 1.9 for uniform cells, the two-point mean next to either boundary.
      integer, intent(in) :: ko, nz
      real(wp), intent(in) :: c_m1, c_0, c_p1, c_p2
      real(wp) :: e_hi
      if (ko == nz) then
         e_hi = c_0
      else if (ko == 1 .or. ko == nz - 1) then
         e_hi = 0.5_wp*(c_0 + c_p1)
      else
         e_hi = (7.0_wp/12.0_wp)*(c_0 + c_p1) &
                - (1.0_wp/12.0_wp)*(c_m1 + c_p2)
      end if
   end function remap_ppm_edge

   pure function remap_c_at(nx, ny, nz, i, j, kk, c_old) result(c)
      !$acc routine seq
      !! Source concentration of layer `kk` of column `(i,j)`, `0` outside
      !! `1..nz`.
      integer, intent(in) :: nx, ny, nz, i, j, kk
      real(wp), intent(in) :: c_old(nx, ny, nz)
      real(wp) :: c
      if (kk < 1 .or. kk > nz) then
         c = 0.0_wp
      else
         c = c_old(i, j, kk)
      end if
   end function remap_c_at

   pure function remap_c_don_at(nx, ny, nz, i, j, kk, c_old, h_old) result(c)
      !$acc routine seq
      !! DONOR-substituted source concentration of layer `kk` of column
      !! `(i,j)` (`0` outside `1..nz`): the stored value on a live layer; on a
      !! filler (`h_old <= H_VANISHED`) the nearest live layer above it, or the
      !! topmost live layer for a run reaching the top; `0` in a column with
      !! no live layer.  The per-layer form of `rdb_vl_column_conc`, so the
      !! stream kernels need no extra scratch.  A filler's stale value must not
      !! enter a LIVE neighbour's PPM edge stencil.
      integer, intent(in) :: nx, ny, nz, i, j, kk
      real(wp), intent(in) :: c_old(nx, ny, nz), h_old(nx, ny, nz)
      real(wp) :: c
      integer :: m, m_don
      ! Kernel 2 only.  Called from kernel 3, nvfortran's device code was
      ! wrong by O(1) even on filler-free columns (host builds correct), so
      ! kernel 3 carries its own inline walk.
      c = 0.0_wp
      if (kk >= 1 .and. kk <= nz) then
         if (h_old(i, j, kk) > H_VANISHED) then
            c = c_old(i, j, kk)
         else
            ! Nearest live layer above: the last live one seen walking down to kk+1.
            m_don = 0
            do m = nz, kk + 1, -1
               if (h_old(i, j, m) > H_VANISHED) m_don = m
            end do
            ! None above: the topmost live layer below (last seen walking up).
            if (m_don == 0) then
               do m = 1, kk - 1
                  if (h_old(i, j, m) > H_VANISHED) m_don = m
               end do
            end if
            if (m_don > 0) c = c_old(i, j, m_don)
         end if
      end if
   end function remap_c_don_at

   pure subroutine remap_ppm_cell(ko, nz, c_m1, c_0, c_p1, c_p2, e_lo, e_hi, q_l, q_r, q_6)
      !$acc routine seq
      !! One source cell of the uniform-weight PPM column, from its window:
      !! the RAW right edge `e_hi` shared with cell `ko+1`, and the Colella &
      !! Woodward (1984) limited parabola `(q_l, q_r, q_6)` of cell `ko`.
      !! Statement-for-statement the edge estimate + limiter of
      !! `remap_column_ppm` (steps 1-2) for one `k`; `e_lo` is the RAW left
      !! edge (`remap_ppm_edge` of cell `ko-1`; ignored for cell 1, whose left
      !! edge is `c_0`), NOT the previous cell's limited right edge.
      integer, intent(in) :: ko, nz
      real(wp), intent(in) :: c_m1, c_0, c_p1, c_p2, e_lo
      real(wp), intent(out) :: e_hi, q_l, q_r, q_6
      real(wp) :: q_min, q_max, dq, dq_l, dq_r

      e_hi = remap_ppm_edge(ko, nz, c_m1, c_0, c_p1, c_p2)

      q_min = c_0
      q_max = c_0
      if (ko > 1) then
         q_min = min(q_min, c_m1)
         q_max = max(q_max, c_m1)
      end if
      if (ko < nz) then
         q_min = min(q_min, c_p1)
         q_max = max(q_max, c_p1)
      end if
      if (ko == 1) then
         q_l = max(q_min, min(q_max, c_0))
      else
         q_l = max(q_min, min(q_max, e_lo))
      end if
      q_r = max(q_min, min(q_max, e_hi))
      dq = q_r - q_l
      dq_l = c_0 - q_l
      dq_r = q_r - c_0
      if (dq_l*dq_r <= 0.0_wp) then
         q_l = c_0
         q_r = c_0
      else
         q_6 = 6.0_wp*c_0 - 3.0_wp*(q_l + q_r)
         if (abs(q_6) > abs(dq)) then
            if (q_6*dq > 0.0_wp) then
               q_l = 3.0_wp*c_0 - 2.0_wp*q_r
            else
               q_r = 3.0_wp*c_0 - 2.0_wp*q_l
            end if
         end if
      end if
      q_6 = 6.0_wp*c_0 - 3.0_wp*(q_l + q_r)
   end subroutine remap_ppm_cell

   pure subroutine ocean_remap_tracer_field_stream(nx, ny, nz, h_old, h_new, c, &
                                                   c_old, z_old, z_new, &
                                                   q_lft, q_rgt, q_six, budget, &
                                                   c_new_out, clamp_out)
      !! Parallel-in-`k` twin of `ocean_remap_tracer_field_ws` for the default PPM column
      !! (`REMAP_PPM`, `nz >= 3`, `bnd_extrap = nonunif = .false.`), in concentration form.
      !! The caller (`remap_use_stream`) guarantees the preconditions.
      !!  1. `do concurrent(j,i)`, serial `k`: prefix sums `z_old`, `z_new`; `c_old = c`.
      !!  2. `do concurrent(k,j,i)`: per source cell, limited parabola (Colella & Woodward 1984).
      !!  3. `do concurrent(k,j,i)`: per target cell, overlap integral (White & Adcroft 2008),
      !!     bounded as in `remap_bound_column`; commit `budget += c_new*h_new - c*h_old`,
      !!     then `c = c_new`.
      !! Same terms in the same order as the reference walk: bit-identical on a filler-free column.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_old(nx, ny, nz)
      real(wp), intent(in) :: h_new(nx, ny, nz)
      real(wp), intent(inout) :: c(nx, ny, nz)
         !! Tracer concentration: read as the source `c_old`, overwritten with `c_new`.
      real(wp), intent(inout) :: c_old(nx, ny, nz)
         !! Scratch: snapshot of the stored source concentration (kernels 2-3
         !! read a filler through its donor, `remap_c_don_at`).
      real(wp), intent(inout) :: z_old(nx, ny, nz)
         !! Scratch: source interface `z_old(k)` (top of layer `k`; the bed is 0).
      real(wp), intent(inout) :: z_new(nx, ny, nz)
         !! Scratch: target interface `z_new(k)`.
      real(wp), intent(inout) :: q_lft(nx, ny, nz)
         !! Scratch: limited left edge of each source cell.
      real(wp), intent(inout) :: q_rgt(nx, ny, nz)
         !! Scratch: limited right edge of each source cell.
      real(wp), intent(inout) :: q_six(nx, ny, nz)
         !! Scratch: parabola curvature `q6` of each source cell.
      real(wp), intent(inout), optional :: budget(nx, ny, nz)
      real(wp), intent(inout), optional :: c_new_out(nx, ny, nz)
         !! Diagnostic / test hook: the bounded target concentration.
      real(wp), intent(inout), optional :: clamp_out(nx, ny, nz)
         !! Diagnostic / test hook: the content the bounding moved,
         !! `h_new·(c_bounded − c_raw)`.
      integer :: i, j, k, ko, lo, hi, mid, stp, k_fb, n_hit, km, kp, m, m_don
      logical :: srch
      real(wp) :: c_m2, c_m1, c_0, c_p1, c_p2, e_lo, e_hi, q_l, q_r, q_6
      real(wp) :: zo_lo, zo_hi, dzo, zn_lo, zn_hi, dzn
      real(wp) :: z_lo, z_hi, overlap, xi_lo, xi_hi, integral, c_raw, c_new, p_new, p_old
      real(wp) :: c_lo, c_hi, cs_lo, cs_hi, zacc_o, zacc_n, s_fill

      ! ---- kernel 1: interfaces + a snapshot of the source concentration ----
      ! (`c` is overwritten in kernel 3 while neighbouring targets still read
      ! the source stencil, so the source is copied to the scratch `c_old`.)
      do concurrent(j=1:ny, i=1:nx) local(k, zacc_o, zacc_n)
         zacc_o = 0.0_wp
         zacc_n = 0.0_wp
         do k = 1, nz
            zacc_o = zacc_o + h_old(i, j, k)
            zacc_n = zacc_n + h_new(i, j, k)
            z_old(i, j, k) = zacc_o
            z_new(i, j, k) = zacc_n
            c_old(i, j, k) = c(i, j, k)
         end do
      end do

      ! ---- kernel 2: limited parabola of every source cell ----
      ! Every stencil read is DONOR-substituted (`remap_c_don_at`), so a
      ! filler's stale value never tilts a live cell's parabola.  A filler's
      ! own profile is the donor parabola shifted by `s = c_fill − c_donor`
      ! (q_l, q_r += s; q6 unchanged), which integrates to the filler's OWN
      ! content: the remap stays exactly conservative per source cell, and a
      ! filler that maps onto itself keeps its value.
      do concurrent(j=1:ny, k=1:nz, i=1:nx) &
         local(c_m2, c_m1, c_0, c_p1, c_p2, e_lo, e_hi, q_l, q_r, q_6, s_fill)
         c_m2 = remap_c_don_at(nx, ny, nz, i, j, k - 2, c_old, h_old)
         c_m1 = remap_c_don_at(nx, ny, nz, i, j, k - 1, c_old, h_old)
         c_0 = remap_c_don_at(nx, ny, nz, i, j, k, c_old, h_old)
         c_p1 = remap_c_don_at(nx, ny, nz, i, j, k + 1, c_old, h_old)
         c_p2 = remap_c_don_at(nx, ny, nz, i, j, k + 2, c_old, h_old)
         e_lo = 0.0_wp
         if (k > 1) e_lo = remap_ppm_edge(k - 1, nz, c_m2, c_m1, c_0, c_p1)
         call remap_ppm_cell(k, nz, c_m1, c_0, c_p1, c_p2, e_lo, e_hi, q_l, q_r, q_6)
         if (h_old(i, j, k) <= H_VANISHED) then
            s_fill = c_old(i, j, k) - c_0
            q_l = q_l + s_fill
            q_r = q_r + s_fill
         end if
         q_lft(i, j, k) = q_l
         q_rgt(i, j, k) = q_r
         q_six(i, j, k) = q_6
      end do

      ! ---- kernel 3: overlap integral + bounding + commit, one thread per target cell ----
      ! One loop for budget / no budget (splitting present(budget) makes NVHPC
      ! compile the no-budget branch ~25x slower).
      do concurrent(j=1:ny, k=1:nz, i=1:nx) &
         local(srch, ko, lo, hi, mid, stp, k_fb, n_hit, q_l, q_r, q_6, zo_lo, zo_hi, dzo, zn_lo, zn_hi, dzn, &
               z_lo, z_hi, overlap, xi_lo, xi_hi, integral, c_raw, c_new, p_new, p_old, c_lo, c_hi, cs_lo, cs_hi, &
               c_m1, c_0, c_p1, s_fill, km, kp, m, m_don)
         dzn = h_new(i, j, k)
         zn_hi = z_new(i, j, k)
         zn_lo = 0.0_wp
         if (k > 1) zn_lo = z_new(i, j, k - 1)
         ! First source cell whose top lies above the target's bottom: the
         ! smallest m with z_old(m) > zn_lo (z_old is non-decreasing;
         ! m = nz+1 if none).  Gallop outward from the same index k --
         ! neighbouring grids are close, so the lanes of a warp read the
         ! same layer and stay coalesced -- then bisect.  The answer is
         ! independent of the starting guess.
         ko = min(k, nz)
         if (z_old(i, j, ko) > zn_lo) then
            hi = ko
            lo = 0
            stp = 1
            ! `exit` is spelled as the `srch` flag: AMD flang 24.4 keeps a do concurrent
            ! with these two exiting searches on the host.
            srch = .true.
            do while (srch .and. hi > 1)
               mid = hi - stp
               if (mid < 1) then
                  srch = .false.
               else if (z_old(i, j, mid) > zn_lo) then
                  hi = mid
                  stp = 2*stp
               else
                  lo = mid
                  srch = .false.
               end if
            end do
         else
            lo = ko
            hi = nz + 1
            stp = 1
            srch = .true.
            do while (srch .and. lo < nz)
               mid = lo + stp
               if (mid > nz) then
                  srch = .false.
               else if (z_old(i, j, mid) > zn_lo) then
                  hi = mid
                  srch = .false.
               else
                  lo = mid
                  stp = 2*stp
               end if
            end do
         end if
         do while (hi - lo > 1)
            mid = (lo + hi)/2
            if (z_old(i, j, mid) > zn_lo) then
               hi = mid
            else
               lo = mid
            end if
         end do
         ko = hi
         k_fb = min(ko, nz)
         c_raw = 0.0_wp
         n_hit = 0
         c_lo = 0.0_wp
         c_hi = 0.0_wp
         if (dzn > 0.0_wp) then
            zo_lo = 0.0_wp
            if (ko > 1 .and. ko <= nz) zo_lo = z_old(i, j, ko - 1)
            integral = 0.0_wp
            do while (ko <= nz)
               if (zo_lo >= zn_hi) exit
               zo_hi = z_old(i, j, ko)
               z_lo = max(zn_lo, zo_lo)
               z_hi = min(zn_hi, zo_hi)
               overlap = z_hi - z_lo
               dzo = h_old(i, j, ko)
               if (overlap > 0.0_wp .and. dzo > 0.0_wp) then
                  q_l = q_lft(i, j, ko)
                  q_r = q_rgt(i, j, ko)
                  q_6 = q_six(i, j, ko)
                  xi_lo = (z_lo - zo_lo)/dzo
                  xi_hi = (z_hi - zo_lo)/dzo
                  integral = integral + dzo*( &
                             (xi_hi - xi_lo)*q_l &
                             + 0.5_wp*(xi_hi*xi_hi - xi_lo*xi_lo)*(q_r - q_l + q_6) &
                             - (xi_hi*xi_hi*xi_hi - xi_lo*xi_lo*xi_lo)*q_6/3.0_wp)
                  ! Range of the contributor's (donor-substituted) stencil;
                  ! a filler's profile is shifted by its `s_fill`, so is its
                  ! range.  The donor walk is INLINE: nvfortran miscompiles a
                  ! `remap_c_don_at` call in this kernel (kernel 2 is fine).
                  ! One walk suffices.  Live `ko`: a filler below reads `ko`;
                  ! a filler above reads the first live layer above it, else
                  ! `ko`.  Filler `ko`: its donor `c_0`, which its filler
                  ! neighbours share.
                  km = max(ko - 1, 1)
                  kp = min(ko + 1, nz)
                  if (dzo > H_VANISHED) then
                     c_0 = c_old(i, j, ko)
                     m_don = ko
                     if (h_old(i, j, kp) <= H_VANISHED) then
                        do m = nz, kp + 1, -1
                           if (h_old(i, j, m) > H_VANISHED) m_don = m
                        end do
                     end if
                     c_p1 = c_old(i, j, kp)
                     if (h_old(i, j, kp) <= H_VANISHED) c_p1 = c_old(i, j, m_don)
                     c_m1 = c_old(i, j, km)
                     if (h_old(i, j, km) <= H_VANISHED) c_m1 = c_0
                  else
                     m_don = 0
                     do m = nz, ko + 1, -1
                        if (h_old(i, j, m) > H_VANISHED) m_don = m
                     end do
                     if (m_don == 0) then
                        do m = 1, ko - 1
                           if (h_old(i, j, m) > H_VANISHED) m_don = m
                        end do
                     end if
                     c_0 = 0.0_wp
                     if (m_don > 0) c_0 = c_old(i, j, m_don)
                     c_m1 = c_0
                     if (h_old(i, j, km) > H_VANISHED) c_m1 = c_old(i, j, km)
                     c_p1 = c_0
                     if (h_old(i, j, kp) > H_VANISHED) c_p1 = c_old(i, j, kp)
                  end if
                  cs_lo = min(c_m1, min(c_0, c_p1))
                  cs_hi = max(c_m1, max(c_0, c_p1))
                  if (dzo <= H_VANISHED) then
                     s_fill = c_old(i, j, ko) - c_0
                     cs_lo = cs_lo + s_fill
                     cs_hi = cs_hi + s_fill
                  end if
                  if (n_hit == 0) then
                     c_lo = cs_lo
                     c_hi = cs_hi
                  else
                     c_lo = min(c_lo, cs_lo)
                     c_hi = max(c_hi, cs_hi)
                  end if
                  n_hit = n_hit + 1
               end if
               zo_lo = zo_hi
               ko = ko + 1
            end do
            c_raw = integral/dzn
         end if
         c_new = c_raw
         if (n_hit > 0) then
            if (ieee_is_finite(c_raw)) c_new = max(c_lo, min(c_hi, c_raw))
         else
            c_new = c_old(i, j, k_fb)
         end if
         if (present(budget)) then
            p_new = h_new(i, j, k)*c_new
            p_old = h_old(i, j, k)*c_old(i, j, k)
            budget(i, j, k) = budget(i, j, k) + (p_new - p_old)
         end if
         if (present(c_new_out)) c_new_out(i, j, k) = c_new
         if (present(clamp_out)) clamp_out(i, j, k) = dzn*(c_new - c_raw)
         c(i, j, k) = c_new
      end do
   end subroutine ocean_remap_tracer_field_stream

   subroutine ocean_apply_ale_remap_faces(grid, vcoord, h_old, h_new, u_face_x, v_face_y, method, &
                                          conserve_ke, zlevel_faces, bnd_extrap, nonunif)
      !! Face-velocity pass of the ALE remap. Remaps u_face_x_layer and
      !! v_face_y_layer h_old→h_new using arithmetic-mean face thicknesses and
      !! the per-column kernel. Public only for the unit-test suite.
      !! Velocity treated as the face "concentration" (analogous to the tracer c at
      !! centres); per-face conservation sum_k(h_face·u_face) preserved
      !! (momentum-conserving; with closed faces, over the column with its closed
      !! layers at the borrowed velocity). Outer-wall faces take the adjacent cell's
      !! thickness verbatim (no across-cell to average).
      type(hgrid_t), intent(in) :: grid
      type(ocean_vcoord_t), intent(inout) :: vcoord
         !! Supplies the column workspace extents (`remap_nwork`, `remap_nzw`,
         !! `remap_nblk`); the workspace is the shared column pool.
      real(wp), intent(in) :: h_old(:, :, :)
      real(wp), intent(in) :: h_new(:, :, :)
      real(wp), intent(inout) :: u_face_x(:, :, :)
         !! Eastward face velocity, shape `(nx+1, ny, nz)`.
      real(wp), intent(inout) :: v_face_y(:, :, :)
         !! Northward face velocity, shape `(nx, ny+1, nz)`.
      integer, intent(in), optional :: method
      logical, intent(in), optional :: conserve_ke
         !! Enable the KE-conserving baroclinic-anomaly rescale (default
         !! `.false.` ⇒ momentum-only remap, bit-identical).
      logical, intent(in), optional :: zlevel_faces
         !! `[vcoord] zfixed_closed_faces` — a layer that is a filler on
         !! either side (`min(h_L, h_R) <= H_VANISHED`) is closed: it ends
         !! with zero velocity and does not touch the open layers' velocity.
         !! Default `.false.` ⇒ bit-identical.  See `remap_face_velocity_ws`.
      logical, intent(in), optional :: bnd_extrap
         !! Linear-exact boundary-cell reconstruction (default `.false.`
         !! ⇒ the PCM flatten, bit-identical).
      logical, intent(in), optional :: nonunif
         !! Non-uniform-grid PLM/PPM weights (default `.false.` ⇒ the
         !! equal-thickness specialisations, bit-identical).

      integer :: m, nx, ny, nz, nwork, nzw, nblk
      logical :: ke, zf, be, nu
      m = REMAP_PPM
      if (present(method)) m = method
      ke = .false.
      if (present(conserve_ke)) ke = conserve_ke
      zf = .false.
      if (present(zlevel_faces)) zf = zlevel_faces
      be = .false.
      if (present(bnd_extrap)) be = bnd_extrap
      nu = .false.
      if (present(nonunif)) nu = nonunif
      nx = grid%nx_total
      ny = grid%ny_total
      nz = size(u_face_x, 3)

      nwork = vcoord%remap_nwork
      nzw = vcoord%remap_nzw
      nblk = vcoord%remap_nblk
      call ocean_vcoord_remap_ws_ensure(vcoord)
      call remap_face_velocity_ws(1, nx, ny, nz, h_old, h_new, nx + 1, ny, u_face_x, m, ke, zf, be, nu, &
                                  nwork, nzw, nblk, col_pool)
      call ocean_vcoord_remap_ws_ensure(vcoord)
      call remap_face_velocity_ws(2, nx, ny, nz, h_old, h_new, nx, ny + 1, v_face_y, m, ke, zf, be, nu, &
                                  nwork, nzw, nblk, col_pool)
   end subroutine ocean_apply_ale_remap_faces

   pure subroutine remap_face_velocity_ws(dir, nx, ny, nz, h_old, h_new, nfx, nfy, vel, method, &
                                          conserve_ke, zlevel_faces, bnd_extrap, nonunif, &
                                          nwork, nzw, nblk, ws)
      !! ALE remap of one face-velocity component, every face column at once, on the
      !! warp-blocked workspace. `dir = 1`: x faces (`u_face_x(nx+1,ny,nz)`, face `I` between
      !! cells `I-1` and `I`); `dir = 2`: y faces. The face column is the mean of the two
      !! cell columns (the one cell at an array edge); the target is closed onto the source
      !! total; `conserve_ke` adds the baroclinic-anomaly KE rescale (`rescale_anomaly_ke`).
      !! Column cores are inlined from `rdb_remap_column_core.inc`, so each `case` passes a
      !! literal method to `face_column`, which keeps each loop's registers to one method.
      integer, intent(in) :: dir
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_old(nx, ny, nz)
      real(wp), intent(in) :: h_new(nx, ny, nz)
      integer, intent(in) :: nfx, nfy
         !! Face-array extents: `(nx + 1, ny)` for `dir = 1`, `(nx, ny + 1)` for `dir = 2`.
      real(wp), intent(inout) :: vel(nfx, nfy, nz)
      integer, intent(in) :: method
         !! `REMAP_*`; anything else remaps PLM (as `remap_column_l`).
      logical, intent(in) :: conserve_ke
         !! KE-conserving baroclinic-anomaly rescale.
      logical, intent(in) :: zlevel_faces
         !! Closes a layer that is at or below `H_VANISHED` in either cell, before or after
         !! the regrid. Every layer keeps the mean thickness, so source and target totals
         !! match and the open layers stay on their target. A closed layer enters with the
         !! velocity of the open layer next to it and leaves with zero, so what crosses its
         !! interface neither dilutes nor drains the open column. (Dropping it instead leaves
         !! the open totals unequal wherever its thickness moves, and the surface pays.)
         !! `.false.` (default) uses the mean in every layer, bit-identical.
      logical, intent(in) :: bnd_extrap
         !! Linear-exact boundary-cell reconstruction in the column kernel.
      logical, intent(in) :: nonunif
         !! Non-uniform-grid PLM/PPM weights in the column kernel.
      integer, intent(in) :: nwork
         !! Workers (`vcoord%remap_nwork`).
      integer, intent(in) :: nzw, nblk
         !! Extents of `ws` (`vcoord%remap_nzw`, `vcoord%remap_nblk`).
      real(wp), intent(inout) :: ws(RM_WL, nzw, RM_NSLOT, nblk)
         !! Column-remap workspace (`col_pool`); slot layout at the top
         !! of this module.
      integer :: w, lane, blk, col

      call remap_ws_check(nz, nwork, nzw, nblk)
      if (dir == 1) then
         if (nfx /= nx + 1 .or. nfy /= ny) error stop "remap_face_velocity_ws: x-face extents"
      else if (dir == 2) then
         if (nfx /= nx .or. nfy /= ny + 1) error stop "remap_face_velocity_ws: y-face extents"
      else
         error stop "remap_face_velocity_ws: dir must be 1 or 2"
      end if
      !$acc data present(ws)
      select case (method)
      case (REMAP_PCM)
         do concurrent(w=1:nwork) local(lane, blk, col)
            lane = mod(w - 1, RM_WL) + 1
            blk = (w - 1)/RM_WL + 1
            !$acc loop seq
            do col = w, nfx*nfy, nwork
               call face_column(REMAP_PCM, dir, col, lane, blk, nx, ny, nz, h_old, h_new, nfx, nfy, vel, &
                                conserve_ke, zlevel_faces, bnd_extrap, nonunif, nzw, nblk, ws)
            end do
         end do
      case (REMAP_PPM)
         do concurrent(w=1:nwork) local(lane, blk, col)
            lane = mod(w - 1, RM_WL) + 1
            blk = (w - 1)/RM_WL + 1
            !$acc loop seq
            do col = w, nfx*nfy, nwork
               call face_column(REMAP_PPM, dir, col, lane, blk, nx, ny, nz, h_old, h_new, nfx, nfy, vel, &
                                conserve_ke, zlevel_faces, bnd_extrap, nonunif, nzw, nblk, ws)
            end do
         end do
      case (REMAP_PPM_H4)
         do concurrent(w=1:nwork) local(lane, blk, col)
            lane = mod(w - 1, RM_WL) + 1
            blk = (w - 1)/RM_WL + 1
            !$acc loop seq
            do col = w, nfx*nfy, nwork
               call face_column(REMAP_PPM_H4, dir, col, lane, blk, nx, ny, nz, h_old, h_new, nfx, nfy, vel, &
                                conserve_ke, zlevel_faces, bnd_extrap, nonunif, nzw, nblk, ws)
            end do
         end do
      case (REMAP_PQM)
         do concurrent(w=1:nwork) local(lane, blk, col)
            lane = mod(w - 1, RM_WL) + 1
            blk = (w - 1)/RM_WL + 1
            !$acc loop seq
            do col = w, nfx*nfy, nwork
               call face_column(REMAP_PQM, dir, col, lane, blk, nx, ny, nz, h_old, h_new, nfx, nfy, vel, &
                                conserve_ke, zlevel_faces, bnd_extrap, nonunif, nzw, nblk, ws)
            end do
         end do
      case default
         do concurrent(w=1:nwork) local(lane, blk, col)
            lane = mod(w - 1, RM_WL) + 1
            blk = (w - 1)/RM_WL + 1
            !$acc loop seq
            do col = w, nfx*nfy, nwork
               call face_column(REMAP_PLM, dir, col, lane, blk, nx, ny, nz, h_old, h_new, nfx, nfy, vel, &
                                conserve_ke, zlevel_faces, bnd_extrap, nonunif, nzw, nblk, ws)
            end do
         end do
      end select
      !$acc end data
   end subroutine remap_face_velocity_ws

   pure subroutine face_column(mth, dir, col, lane, blk, nx, ny, nz, h_old, h_new, nfx, nfy, vel, &
                               conserve_ke, zlevel_faces, bnd_extrap, nonunif, nzw, nblk, ws)
      !$acc routine seq
      !! One face column of `remap_face_velocity_ws`: gather, close, remap,
      !! optional KE rescale, scatter.  `mth` is a literal at every call.
      integer, intent(in) :: mth, dir, col, lane, blk
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_old(nx, ny, nz)
      real(wp), intent(in) :: h_new(nx, ny, nz)
      integer, intent(in) :: nfx, nfy
      real(wp), intent(inout) :: vel(nfx, nfy, nz)
      logical, intent(in) :: conserve_ke, zlevel_faces, bnd_extrap, nonunif
      integer, intent(in) :: nzw, nblk
      real(wp), intent(inout) :: ws(RM_WL, nzw, RM_NSLOT, nblk)
      integer :: a, b, il, jl, ih, jh, k, k_low, k_open
      logical :: lo_edge, hi_edge

      ! Face (a, b) sits between the cells (il, jl) and (a, b).
      a = mod(col - 1, nfx) + 1
      b = (col - 1)/nfx + 1
      if (dir == 1) then
         il = a - 1
         jl = b
      else
         il = a
         jl = b - 1
      end if
      lo_edge = il < 1 .or. jl < 1
      hi_edge = a > nx .or. b > ny
      ! The one cell of an array-edge face stands on both sides.
      ih = a
      jh = b
      if (hi_edge) then
         ih = il
         jh = jl
      else if (lo_edge) then
         il = a
         jl = b
      end if
      !$acc loop seq
      do k = 1, nz
         if (lo_edge) then
            ws(lane, k, S_HO, blk) = h_old(a, b, k)
            ws(lane, k, S_HN, blk) = h_new(a, b, k)
         else if (hi_edge) then
            ws(lane, k, S_HO, blk) = h_old(il, jl, k)
            ws(lane, k, S_HN, blk) = h_new(il, jl, k)
         else
            ws(lane, k, S_HO, blk) = 0.5_wp*(h_old(il, jl, k) + h_old(a, b, k))
            ws(lane, k, S_HN, blk) = 0.5_wp*(h_new(il, jl, k) + h_new(a, b, k))
         end if
         ws(lane, k, S_QO, blk) = vel(a, b, k)
      end do
      if (conserve_ke .and. .not. zlevel_faces) then
         !$acc loop seq
         do k = 1, nz
            ws(lane, k, S_OPEN, blk) = 1.0_wp
         end do
      end if
      if (zlevel_faces) then
         ! A closed layer borrows the velocity of the open layer below it, or of the lowest
         ! open one where nothing is open below.
         k_low = 0
         k_open = 0
         !$acc loop seq
         do k = 1, nz
            if (min(h_old(il, jl, k), h_old(ih, jh, k), h_new(il, jl, k), h_new(ih, jh, k)) <= H_VANISHED) then
               ws(lane, k, S_OPEN, blk) = 0.0_wp
               if (k_open > 0) ws(lane, k, S_QO, blk) = vel(a, b, k_open)
            else
               ws(lane, k, S_OPEN, blk) = 1.0_wp
               if (k_low == 0) k_low = k
               k_open = k
            end if
         end do
         !$acc loop seq
         do k = 1, k_low - 1
            ws(lane, k, S_QO, blk) = vel(a, b, k_low)
         end do
      end if
      call remap_close_column_l(RM_WL, nz, ws(lane, 1, S_HO, blk), ws(lane, 1, S_HN, blk), 0, &
                                ws(lane, 1, S_R0, blk), ws(lane, 1, S_R0 + 1, blk))
      call remap_column_l(mth, RM_WL, nz, nzw, ws(lane, 1, S_HO, blk), ws(lane, 1, S_HN, blk), &
                          ws(lane, 1, S_QO, blk), ws(lane, 1, S_QN, blk), bnd_extrap, nonunif, &
                          ws(lane, 1, S_R0, blk))
      if (conserve_ke) then
         call rescale_anomaly_ke(RM_WL, nz, ws(lane, 1, S_HO, blk), ws(lane, 1, S_HN, blk), &
                                 ws(lane, 1, S_OPEN, blk), ws(lane, 1, S_QO, blk), ws(lane, 1, S_QN, blk))
      end if
      !$acc loop seq
      do k = 1, nz
         vel(a, b, k) = ws(lane, k, S_QN, blk)
      end do
      if (zlevel_faces) then
         !$acc loop seq
         do k = 1, nz
            if (ws(lane, k, S_OPEN, blk) == 0.0_wp) vel(a, b, k) = 0.0_wp
         end do
      end if
   end subroutine face_column

   pure subroutine rescale_anomaly_ke(ld, nz, h_old_face, h_new_face, open_col, u_old_col, u_new_col)
      !$acc routine seq
      !$omp declare target
      !! KE-conserving rescale of a remapped face-velocity column.
      !! The column remap conserves momentum (Σ h·u) but not KE; restore it by
      !! rescaling ONLY the baroclinic anomaly (Adcroft & Hallberg 2006):
      !!   scale = sqrt(KE_old_anom/KE_new_anom), clamped to [0, 1.25]
      !!   u_new(k) = u_bar_new + scale·(u_new(k) - u_bar_new)
      !! Barotropic mean u_bar preserved verbatim; degenerate columns untouched.
      !! With closed layers the scale comes from the whole column, whose old and new totals
      !! match, and is applied about the mean of the open layers, which is what is kept.
      integer, intent(in) :: ld
         !! Lane stride: 1 for a plain column, `RM_WL` for one lane of the
         !! column-remap workspace.
      integer, intent(in) :: nz
      real(wp), intent(in) :: h_old_face(ld, nz)
      real(wp), intent(in) :: h_new_face(ld, nz)
      real(wp), intent(in) :: open_col(ld, nz)
         !! 1 in an open layer, 0 in a closed one.
      real(wp), intent(in) :: u_old_col(ld, nz)
      real(wp), intent(inout) :: u_new_col(ld, nz)
      integer :: k
      real(wp) :: h_old_sum, h_new_sum, mom_old, mom_new
      real(wp) :: u_bar_old, u_bar_new, ke_old, ke_new, anom, scale_fac

      h_old_sum = 0.0_wp
      h_new_sum = 0.0_wp
      mom_old = 0.0_wp
      mom_new = 0.0_wp
      do k = 1, nz
         h_old_sum = h_old_sum + h_old_face(1, k)
         h_new_sum = h_new_sum + h_new_face(1, k)
         mom_old = mom_old + h_old_face(1, k)*u_old_col(1, k)
         mom_new = mom_new + h_new_face(1, k)*u_new_col(1, k)
      end do
      ! Dry / vanishing column: nothing to rescale.
      if (h_old_sum <= H_FLOOR .or. h_new_sum <= H_FLOOR) return
      u_bar_old = mom_old/h_old_sum
      u_bar_new = mom_new/h_new_sum

      ke_old = 0.0_wp
      ke_new = 0.0_wp
      do k = 1, nz
         anom = u_old_col(1, k) - u_bar_old
         ke_old = ke_old + 0.5_wp*h_old_face(1, k)*anom*anom
         anom = u_new_col(1, k) - u_bar_new
         ke_new = ke_new + 0.5_wp*h_new_face(1, k)*anom*anom
      end do
      ! No anomaly KE on either side ⇒ pure barotropic column, leave as-is.
      if (ke_new <= 0.0_wp .or. ke_old <= 0.0_wp) return
      scale_fac = sqrt(ke_old/ke_new)
      if (scale_fac > 1.25_wp) scale_fac = 1.25_wp
      if (scale_fac < 0.0_wp) scale_fac = 0.0_wp
      h_new_sum = 0.0_wp
      mom_new = 0.0_wp
      do k = 1, nz
         h_new_sum = h_new_sum + open_col(1, k)*h_new_face(1, k)
         mom_new = mom_new + open_col(1, k)*h_new_face(1, k)*u_new_col(1, k)
      end do
      if (h_new_sum <= H_FLOOR) return
      u_bar_new = mom_new/h_new_sum
      do k = 1, nz
         u_new_col(1, k) = u_bar_new + scale_fac*(u_new_col(1, k) - u_bar_new)
      end do
   end subroutine rescale_anomaly_ke

   subroutine ocean_apply_ale_remap_step(grid, vcoord, ms, bt_eta, bt_H_ref, method, eos, dt)
      !! Top-level entry the driver calls between outer steps: snapshot h_old once,
      !! remap centres (h_layer + tracers) AND faces using the same snapshot, then
      !! re-derive bt_eta. Returns early for EULERIAN_Z/LAGRANGIAN.
      !! `eos` (optional): required ONLY for VCOORD_RHO (isopycnal density inversion).
      !! `dt` (optional, s): only for the grid time-filter (regrid_time_scale > 0);
      !! absent or τ=0 (default) ⇒ filter skipped, bit-identical.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vcoord_t), intent(inout) :: vcoord
      type(multilayer_state_t), intent(inout), target :: ms
      ! assumed-shape-ok: outer-driver allocatable; grid%nx_total available; deferred.
      real(wp), intent(inout) :: bt_eta(:, :)
      real(wp), intent(in) :: bt_H_ref(:, :)  ! assumed-shape-ok: outer-driver allocatable; grid%nx_total available; deferred
      integer, intent(in), optional :: method
      type(eos_t), intent(in), optional :: eos
      real(wp), intent(in), optional :: dt

      integer :: t, m, nx, ny, nz
      real(wp) :: wtd
      logical :: do_tfilter, conserve_ke, bnd_extrap, nonunif, use_stream
      real(wp), pointer, contiguous :: s_rho(:, :, :)

      ! Eulerian-z and Lagrangian/isopycnal both skip remap: the former
      ! holds h at H·dsig via vert-advection cancellation, the latter
      ! lets h evolve freely (target = current h).
      if (vcoord%coord_type == VCOORD_EULERIAN_Z .or. &
          vcoord%coord_type == VCOORD_LAGRANGIAN) return
      if (.not. vcoord%is_init) return
      if (.not. allocated(ms%h_layer)) return

      m = REMAP_PPM
      if (present(method)) m = method
      bnd_extrap = vcoord%remap_boundary_extrap
      nonunif = vcoord%remap_nonuniform_weights
      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      ! Call scratch (`remap_conc_*`, the stream fields): the field pool, held to the end.
      call field_pool_acquire(ocean_vcoord_fp_real(vcoord), 0_int64, "ale_remap")
      call ocean_vcoord_fp_bind(vcoord)

      ! 1-2. Column total, h_ref, and the h_old snapshot (see `rms_snapshot_impl`).
      call rms_snapshot_impl(nx, ny, nz, ms%h_layer, bt_eta, vcoord%remap_total_h, &
                             vcoord%remap_h_ref, vcoord%remap_h_old)

      ! 3. Populate target_h. Geometric coords use compute_target_h; isopycnal
      ! needs per-layer T/S concentrations + EOS via compute_target_h_rho.
      ! Concentrations copied into persistent scratch.
      if ((vcoord%coord_type == VCOORD_RHO .or. vcoord%coord_type == VCOORD_HYCOM) &
          .and. present(eos) .and. allocated(ms%tracers) &
          .and. ms%idx_temperature > 0 .and. ms%idx_salinity > 0) then
         call density_salinity(ms, s_rho)
         call build_ts_concentration(nx, ny, nz, &
                                     ms%tracers(ms%idx_temperature)%c, &
                                     s_rho, vcoord%remap_conc_t, vcoord%remap_conc_s)
         ! HYCOM = RHO inversion + z*-floor/monotonize deltas (hybrid=.true.);
         ! pure RHO passes hybrid=.false. (bit-identical to RHO-only kernel).
         call vcoord%compute_target_h_rho(vcoord%remap_h_ref, bt_eta, &
                                          vcoord%remap_conc_t, vcoord%remap_conc_s, eos, &
                                          hybrid=(vcoord%coord_type == VCOORD_HYCOM))
      else
         call vcoord%compute_target_h(vcoord%remap_h_ref, bt_eta)
      end if

      ! 3b. Grid time-filter (White & Adcroft 2008): relax target toward it from
      ! the old grid by wtd = dt/(τ+dt). Convex blend ⇒ column total conserved.
      ! τ=0 (default) or dt absent ⇒ skipped, bit-identical.
      do_tfilter = vcoord%regrid_time_scale > 0.0_wp .and. present(dt)
      if (do_tfilter) then
         wtd = dt/(vcoord%regrid_time_scale + dt)
         call rmp_tfilter_impl(nx, ny, nz, wtd, vcoord%remap_h_old, vcoord%target_h)
      end if

      ! 3c. Close each target column onto its source total, bit for bit: the
      ! overlap sweep drops (short) or dilutes (long) the top sliver otherwise.
      call ocean_vcoord_remap_ws_ensure(vcoord)
      call ocean_remap_close_targets(nx, ny, nz, vcoord%remap_h_old, ms%k_top, vcoord%target_h, &
                                     vcoord%remap_nwork, vcoord%remap_nzw, vcoord%remap_nblk, col_pool)

      ! `vcoord%remap_h_old` and `vcoord%target_h` are the exact pair every
      ! column kernel below consumes, and neither is overwritten by steps 4-7
      ! — so `ocean_remap_scan_preconditions` can assert them from the
      ! (impure) driver AFTER this call.  See `[vcoord]
      ! remap_check_preconditions` and `rdb_ocean_dyn :: ocean_dyn_step_split`.

      ! 4. Tracer remap (centre cells)
      use_stream = remap_use_stream(vcoord, nz, m, bnd_extrap, nonunif)
      if (allocated(ms%tracers)) then
         do t = 1, size(ms%tracers)
            if (.not. allocated(ms%tracers(t)%c)) cycle
            call remap_variance_open(vcoord, ms%tracers(t)%budget_id, nx, ny, nz, ms%tracers(t)%c)
            select case (ms%tracers(t)%budget_id)
            case (TRACER_BUDGET_HEAT)
               if (use_stream) then
                  call ocean_remap_tracer_field_stream( &
                     nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, ms%tracers(t)%c, &
                     vcoord%remap_c_old, vcoord%remap_z_old, vcoord%remap_z_new, &
                     vcoord%remap_q_l, vcoord%remap_q_r, vcoord%remap_q_6, &
                     budget=ms%heat_budget_remap)
               else
                  call ocean_vcoord_remap_ws_ensure(vcoord)
                  call ocean_remap_tracer_field_ws( &
                     nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, ms%tracers(t)%c, m, &
                     bnd_extrap, nonunif, &
                     vcoord%remap_nwork, vcoord%remap_nzw, vcoord%remap_nblk, col_pool, budget=ms%heat_budget_remap)
               end if
            case (TRACER_BUDGET_SALT)
               if (use_stream) then
                  call ocean_remap_tracer_field_stream( &
                     nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, ms%tracers(t)%c, &
                     vcoord%remap_c_old, vcoord%remap_z_old, vcoord%remap_z_new, &
                     vcoord%remap_q_l, vcoord%remap_q_r, vcoord%remap_q_6, &
                     budget=ms%salt_budget_remap)
               else
                  call ocean_vcoord_remap_ws_ensure(vcoord)
                  call ocean_remap_tracer_field_ws( &
                     nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, ms%tracers(t)%c, m, &
                     bnd_extrap, nonunif, &
                     vcoord%remap_nwork, vcoord%remap_nzw, vcoord%remap_nblk, col_pool, budget=ms%salt_budget_remap)
               end if
            case default
               if (use_stream) then
                  call ocean_remap_tracer_field_stream( &
                     nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, ms%tracers(t)%c, &
                     vcoord%remap_c_old, vcoord%remap_z_old, vcoord%remap_z_new, &
                     vcoord%remap_q_l, vcoord%remap_q_r, vcoord%remap_q_6)
               else
                  call ocean_vcoord_remap_ws_ensure(vcoord)
                  call ocean_remap_tracer_field_ws( &
                     nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, ms%tracers(t)%c, m, &
                     bnd_extrap, nonunif, &
                     vcoord%remap_nwork, vcoord%remap_nzw, vcoord%remap_nblk, col_pool)
               end if
            end select
            call remap_variance_close(vcoord, ms%tracers(t)%budget_id, nx, ny, nz, ms%tracers(t)%c, m, dt)
         end do
      end if

      ! 5. Face-velocity remap (h_old → target_h). KE-conserving anomaly rescale
      ! gated on the vcoord knob (default off ⇒ momentum-only, bit-identical).
      conserve_ke = vcoord%remap_vel_conserve_ke
      if (allocated(ms%u_face_x_layer) .and. allocated(ms%v_face_y_layer)) then
         call ocean_vcoord_remap_ws_ensure(vcoord)
         call remap_face_velocity_ws(1, nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, nx + 1, ny, &
                                     ms%u_face_x_layer, m, conserve_ke, &
                                     vcoord%zfixed_closed_faces, bnd_extrap, nonunif, vcoord%remap_nwork, &
                                     vcoord%remap_nzw, vcoord%remap_nblk, col_pool)
         call ocean_vcoord_remap_ws_ensure(vcoord)
         call remap_face_velocity_ws(2, nx, ny, nz, vcoord%remap_h_old, vcoord%target_h, nx, ny + 1, &
                                     ms%v_face_y_layer, m, conserve_ke, &
                                     vcoord%zfixed_closed_faces, bnd_extrap, nonunif, vcoord%remap_nwork, &
                                     vcoord%remap_nzw, vcoord%remap_nblk, col_pool)
      end if

      ! 6. h_layer = target_h; capture mass-budget delta
      ! 7. Re-derive bt_eta
      call rmp_finalize_impl(nx, ny, nz, vcoord%target_h, vcoord%remap_h_old, bt_H_ref, &
                             ms%mass_budget_remap, ms%h_layer, bt_eta)
      call ocean_vcoord_fp_unbind(vcoord)
      call field_pool_release("ale_remap")
   end subroutine ocean_apply_ale_remap_step

   pure subroutine rmc_snapshot_impl(nx, ny, nz, h_layer, bt_eta, remap_total_h, remap_h_old, &
                                     remap_h_ref)
      !! Flat explicit-shape impl of `ocean_apply_ale_remap_centres` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components): steps 2-4a.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz), bt_eta(nx, ny)
      real(wp), intent(inout) :: remap_total_h(nx, ny), remap_h_old(nx, ny, nz)
      real(wp), intent(inout) :: remap_h_ref(nx, ny)
      integer :: i, j, k

      ! --- 2. Current column total (persistent device-mapped scratch on vcoord)
      do concurrent(j=1:ny, i=1:nx) local(k)
         remap_total_h(i, j) = 0.0_wp
         do k = 1, nz
            remap_total_h(i, j) = remap_total_h(i, j) &
                                  + h_layer(i, j, k)
         end do
      end do

      ! --- 3. Snapshot h_old on-device (host source= reads stale memory after a
      ! dynamics-side OpenACC kernel). Before target_h so VCOORD_RHO can read it.
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         remap_h_old(i, j, k) = h_layer(i, j, k)
      end do

      ! --- 4a. Reference depth the target_h build reads ---
      do concurrent(j=1:ny, i=1:nx)
         remap_h_ref(i, j) = remap_total_h(i, j) - bt_eta(i, j)
      end do
   end subroutine rmc_snapshot_impl

   pure subroutine rms_snapshot_impl(nx, ny, nz, h_layer, bt_eta, remap_total_h, remap_h_ref, &
                                     remap_h_old)
      !! Flat explicit-shape impl of `ocean_apply_ale_remap_step` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components): steps 1-2.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz), bt_eta(nx, ny)
      real(wp), intent(inout) :: remap_total_h(nx, ny), remap_h_ref(nx, ny)
      real(wp), intent(inout) :: remap_h_old(nx, ny, nz)
      integer :: i, j, k

      ! 1. Column total + target_h (persistent scratch on vcoord — per-call
      ! allocates here generate H↔D transfers, not being in the present table).
      do concurrent(j=1:ny, i=1:nx) local(k)
         remap_total_h(i, j) = 0.0_wp
         do k = 1, nz
            remap_total_h(i, j) = remap_total_h(i, j) &
                                  + h_layer(i, j, k)
         end do
      end do
      do concurrent(j=1:ny, i=1:nx)
         remap_h_ref(i, j) = remap_total_h(i, j) - bt_eta(i, j)
      end do

      ! 2. Snapshot h_old on-device (host source= reads stale memory after a
      ! dynamics-side OpenACC kernel). Before target_h for VCOORD_RHO's inversion.
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         remap_h_old(i, j, k) = h_layer(i, j, k)
      end do
   end subroutine rms_snapshot_impl

   pure subroutine rmp_tfilter_impl(nx, ny, nz, wtd, remap_h_old, target_h)
      !! Flat explicit-shape impl of `ocean_apply_ale_remap_centres` and `ocean_apply_ale_remap_step`
      !! (ifx re-maps a parent object on every launch of a loop indexing its components): the grid
      !! time-filter.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: wtd
      real(wp), intent(in) :: remap_h_old(nx, ny, nz)
      real(wp), intent(inout) :: target_h(nx, ny, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         target_h(i, j, k) = remap_h_old(i, j, k) &
                             + wtd*(target_h(i, j, k) - remap_h_old(i, j, k))
      end do
   end subroutine rmp_tfilter_impl

   pure subroutine rmp_finalize_impl(nx, ny, nz, target_h, remap_h_old, bt_H_ref, mass_budget_remap, &
                                     h_layer, bt_eta)
      !! Flat explicit-shape impl of `ocean_apply_ale_remap_centres` and `ocean_apply_ale_remap_step`
      !! (ifx re-maps a parent object on every launch of a loop indexing its components): steps 6-7,
      !! `h_layer = target_h` with the mass-budget delta, then `bt_eta` from the new sum.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: target_h(nx, ny, nz), remap_h_old(nx, ny, nz), bt_H_ref(nx, ny)
      real(wp), intent(inout) :: mass_budget_remap(nx, ny, nz), h_layer(nx, ny, nz)
      real(wp), intent(inout) :: bt_eta(nx, ny)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         mass_budget_remap(i, j, k) = mass_budget_remap(i, j, k) &
                                      + (target_h(i, j, k) - remap_h_old(i, j, k))
         h_layer(i, j, k) = target_h(i, j, k)
      end do

      do concurrent(j=1:ny, i=1:nx) local(k)
         bt_eta(i, j) = -bt_H_ref(i, j)
         do k = 1, nz
            bt_eta(i, j) = bt_eta(i, j) + h_layer(i, j, k)
         end do
      end do
   end subroutine rmp_finalize_impl

   pure subroutine ocean_remap_scan_preconditions(nx, ny, nz, h_old, h_new, rel_tol, &
                                                  n_bad, worst_rel, worst_neg)
      !! Scan every column for the two remap preconditions and report how badly they are
      !! missed: the domain-wide counterpart of `rdb_remap_column :: remap_column_preconditions_ok`.
      !! `pure` and flat-arg: the caller owns the fail-loud decision; three scalars come back.
      !! Public for the unit-test suite.
      !!
      !! CALLER CONTRACT under `-gpu=...,mem:separate`: `h_old` and `h_new` must be
      !! device-present (the reduction declares them `present`, so a missing map aborts rather
      !! than scanning stale host values). Production maps them via
      !! `ocean_vcoord_enter_data_impl`; a host-side caller needs its own `enter data copyin`
      !! and an `update device` after every host edit.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_old(nx, ny, nz)
         !! Source thicknesses (the pre-remap `h_layer` snapshot).
      real(wp), intent(in) :: h_new(nx, ny, nz)
         !! Target thicknesses (`vcoord%target_h`, after any time filter).
      real(wp), intent(in) :: rel_tol
         !! Relative tolerance on the column-total match.
      integer, intent(out) :: n_bad
         !! Number of columns violating either precondition.
      real(wp), intent(out) :: worst_rel
         !! Largest relative column-total mismatch over the domain.
      real(wp), intent(out) :: worst_neg
         !! Most negative thickness found (0 when there is none).

      integer :: i, j, k
      real(wp) :: s_old, s_new, rel, hmin

      n_bad = 0
      worst_rel = 0.0_wp
      worst_neg = 0.0_wp
      do concurrent(j=1:ny, i=1:nx) local(k, s_old, s_new, rel, hmin) &
         reduce(+:n_bad) reduce(max:worst_rel) reduce(min:worst_neg)
         s_old = 0.0_wp
         s_new = 0.0_wp
         hmin = 0.0_wp
         do k = 1, nz
            s_old = s_old + h_old(i, j, k)
            s_new = s_new + h_new(i, j, k)
            hmin = min(hmin, h_old(i, j, k), h_new(i, j, k))
         end do
         ! Relative to the LARGER total, so a land column (both zero)
         ! scores 0 rather than tripping on a 0/0.
         rel = abs(s_new - s_old)/max(abs(s_old), abs(s_new), H_DIV_EPS)
         worst_rel = max(worst_rel, rel)
         worst_neg = min(worst_neg, hmin)
         if (hmin < 0.0_wp .or. rel > rel_tol) n_bad = n_bad + 1
      end do
   end subroutine ocean_remap_scan_preconditions

   pure subroutine build_ts_concentration(nx, ny, nz, c_T, c_S, conc_t, conc_s)
      !! Copy the stored layer-mean T/S concentrations into the VCOORD_RHO /
      !! HYCOM density-inversion scratch (the tracers ARE concentrations, so
      !! this is a plain copy).
      !! Flat-impl, explicit-shape; one cadence-bounded launch per remap.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: c_T(nx, ny, nz)
      real(wp), intent(in) :: c_S(nx, ny, nz)
      real(wp), intent(out) :: conc_t(nx, ny, nz)
      real(wp), intent(out) :: conc_s(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         conc_t(i, j, k) = c_T(i, j, k)
         conc_s(i, j, k) = c_S(i, j, k)
      end do
   end subroutine build_ts_concentration

   subroutine ocean_remap_tracer_column(nz, h_old, h_new, c_inout, method, c_new_out, clamp_out)
      !! Single-column unit-test entry: wraps `remap_column` with the SAME
      !! pipeline the production reference kernel runs (donor column ->
      !! `remap_column` -> `remap_add_filler_excess` -> `remap_bound_column`
      !! -> `c = c_new`), so this entry cannot drift from
      !! `ocean_remap_tracer_field_ws`. Production callers go through that one.
      integer, intent(in) :: nz, method
      real(wp), intent(in) :: h_old(nz), h_new(nz)
      real(wp), intent(inout) :: c_inout(nz)
         !! Column concentration: read as `c_old`, overwritten with `c_new`.
      real(wp), intent(out), optional :: c_new_out(nz)
         !! The bounded target concentration.
      real(wp), intent(out), optional :: clamp_out(nz)
         !! The content the bounding moved, `h_new·(c_bounded − c_raw)`.
      real(wp) :: c_old(nz), c_new(nz), clamp_col(nz), c_don(nz)
      real(wp) :: h_old_col(nz), h_new_col(nz), z_old(nz), z_new(nz)
      integer :: k
      do k = 1, nz
         h_old_col(k) = h_old(k)
         h_new_col(k) = h_new(k)
         c_old(k) = c_inout(k)
      end do
      call rdb_vl_column_conc(nz, h_old_col, c_old, c_don)
      call remap_column(method, nz, h_old, h_new, c_don(1:nz), c_new(1:nz))
      call remap_add_filler_excess(1, nz, h_old_col(1), h_new_col(1), c_don(1), c_old(1), c_new(1))
      call remap_bound_column(1, nz, h_old_col(1), h_new_col(1), c_don(1), c_old(1), c_new(1), &
                              clamp_col(1), .false., z_old(1), z_new(1))
      do k = 1, nz
         c_inout(k) = c_new(k)
      end do
      if (present(c_new_out)) c_new_out(1:nz) = c_new(1:nz)
      if (present(clamp_out)) clamp_out(1:nz) = clamp_col(1:nz)
   end subroutine ocean_remap_tracer_column

#include "rdb_vanished_layer.inc"

#include "rdb_remap_column_core.inc"

end module rdb_ocean_remap
