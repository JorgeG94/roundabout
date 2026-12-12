module rdb_ocean_min_thickness
   !! Conservative minimum-layer-thickness adjustment for the isopycnal (`VCOORD_LAGRANGIAN`)
   !! ocean path.
   !!
   !! In the remap-free Lagrangian coordinate an eddy can displace an interface so far that a
   !! layer thins to ~0 ("outcropping"), and then `u = hu/h` blows up.  An `angstrom_h` floor
   !! `max(h_new, angstrom_h)` would INJECT mass (total column thickness, SSH and tracer mass all
   !! drift up on every floored step).  This module instead adjusts CONSERVATIVELY: when a layer
   !! thins below the floor, the deficit is borrowed from the surplus layers of the SAME water
   !! column (the interface moves, no mass is created).  Per water column these are conserved to
   !! round-off:
   !!   * total thickness   Sigma_k h_k   (SSH unchanged)
   !!   * momentum          Sigma_k h_face_k . u_face_k   (per C-grid face)
   !!   * every tracer mass Sigma_k h_k . Tr_k
   !!
   !! The adjustment is a STRICT no-op on any column where all layers already meet the floor:
   !! those columns (and their faces) are left byte-unchanged so the isopycnal interface
   !! structure, and hence the baroclinic mode, is never pinned.  This is the load-bearing
   !! constraint that distinguishes it from a z*/sigma remap.
   !!
   !! Implementation: the conservative per-column `remap_column` primitive (the ALE remap's
   !! engine) with a "floor-only" target column, each sub-floor layer inflated to the floor and the
   !! excess drawn from the surplus layers so the column total is preserved.
   !!
   !! COST STRUCTURE: the borrow is a no-op on every non-grounded column, so ONE coalesced pass
   !! builds a 2D grounded mask + a global count; zero grounded columns => the whole call returns
   !! after that read.  Otherwise every kernel consults the mask (2 loads) and only grounded
   !! columns / active faces do work, reading `h_old` on non-grounded neighbours (where
   !! `h_new == h_old` by construction).  No per-face neighbour-column re-scans (k-strided access).
   !!
   !! COLUMN SCRATCH: the target builder works in place on the 3-D fields (column stride
   !! `nx*ny`).  The three remap kernels run `nwork` persistent workers over their cells / faces,
   !! each keeping its columns in one lane of a `(WS_LANES, MT_NSLOT, nz+1, nblk)` workspace
   !! (slot inside the layer index; FORTRAN_STYLE.md): a region of the shared column pool
   !! (`rdb_column_pool`).  No compile-time bound on `nz`.
#ifdef LFORTRAN_PASSING
   use rdb_constants, only: H_VANISHED, H_DIV_EPS, wp
#else
   use rdb_constants, only: H_VANISHED, H_DIV_EPS, wp, WS_LANES
#endif
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_remap_column, only: remap_column_ppm_l
   use rdb_array_utils, only: ws_balanced_nwork
   use rdb_column_pool, only: col_pool, column_pool_ensure, column_pool_reserve
   use, intrinsic :: iso_fortran_env, only: int64

   implicit none

#ifdef LFORTRAN_PASSING
   integer, parameter :: WS_LANES = 1
      !! LFortran 0.64 workaround (an imported parameter used as an explicit-shape
      !! dummy bound inside a PURE call becomes an impure getter): `rdb_constants :: WS_LANES` on a CPU build.
#endif
   private

   public :: ocean_apply_conservative_min_thickness
   public :: min_thickness_target_column   ! exposed for unit tests
   public :: min_thickness_set_nwork        ! test hook
   public :: min_thickness_ws_reserve

   integer, parameter :: M_HO = 1, M_HN = 2, M_QO = 3, M_QN = 4
      !! Workspace slots: source / target thickness, source / remapped value.
   integer, parameter :: M_S0 = 5
      !! First of PPM's six scratch slots (z_old, z_new, q_L, q_R, q6, dq_cw).
   integer, parameter :: MT_NSLOT = 10
      !! Slots of the column workspace.
   integer, parameter :: MT_LD = WS_LANES*MT_NSLOT
      !! Column stride of a workspace slot.
   integer, parameter :: MT_NWORK_CAP = merge(16384, 1024, WS_LANES > 1)
      !! Most workers a remap kernel uses (the borrow is rare and patchy: a modest cap keeps the
      !! workspace small).
   integer, save :: mt_nwork_override = 0
      !! `> 0`: every kernel uses exactly this many workers (test hook).

contains

   pure subroutine min_thickness_target_column(nz, h_old, h_floor, h_new, grounded)
      !! Plain-column entry of `min_thickness_target_column_l` (`ld = 1`).
      integer, intent(in) :: nz
      real(wp), intent(in) :: h_old(nz)
      real(wp), intent(in) :: h_floor
      real(wp), intent(out) :: h_new(nz)
      logical, intent(out) :: grounded
      call min_thickness_target_column_l(1, nz, h_old, h_floor, h_new, grounded)
   end subroutine min_thickness_target_column

   pure subroutine min_thickness_target_column_l(ld, nz, h_old, h_floor, h_new, grounded)
      !$acc routine seq
      !$omp declare target
      !! Build the floor-only conservative target thickness column.
      !!
      !! `grounded` (out): `.true.` iff any layer is strictly below `floor`.
      !! When `.false.`, `h_new` is an exact copy of `h_old` (no-op) and the
      !! caller must leave the column untouched.
      !!
      !! When grounded, each sub-floor layer is inflated to `floor` and the
      !! required volume is removed from the surplus layers (`h_old > floor`)
      !! in proportion to their surplus, so `Sigma h_new == Sigma h_old` and
      !! every returned `h_new(k) >= floor` (feasible whenever the column can
      !! hold `nz*floor`).  The largest-surplus layer absorbs the summation
      !! round-off so the column total is exact to a single ULP.
      !!
      !! Degenerate fallback: if the whole column cannot hold `nz*floor`
      !! (never reached in a deep isopycnal ocean), the mass is spread
      !! uniformly — still conservative, floor not guaranteed.
      !!
      !! Layer `k` of a column is element `(k-1)*ld + 1`: `ld = 1` for a plain
      !! column, `nx*ny` for a column of an `(nx,ny,nz)` field passed from its
      !! `(i,j,1)` element (the 1-D shape is exactly what the stride reaches,
      !! so the sequence association conforms).
      integer, intent(in) :: ld
      integer, intent(in) :: nz
      real(wp), intent(in) :: h_old((nz - 1)*ld + 1)
      real(wp), intent(in) :: h_floor
      real(wp), intent(out) :: h_new((nz - 1)*ld + 1)
      logical, intent(out) :: grounded

      integer :: k, k_donor
      real(wp) :: total, surplus_sum, deficit_sum, surplus_k
      real(wp) :: give, sum_new, best_surplus

      grounded = .false.
      total = 0.0_wp
      do k = 1, nz
         h_new((k - 1)*ld + 1) = h_old((k - 1)*ld + 1)
         total = total + h_old((k - 1)*ld + 1)
         if (h_old((k - 1)*ld + 1) < h_floor) grounded = .true.
      end do
      if (.not. grounded) return

      ! Degenerate: not enough water to floor every layer -> spread uniformly.
      if (total <= real(nz, wp)*h_floor) then
         do k = 1, nz
            h_new((k - 1)*ld + 1) = total/real(nz, wp)
         end do
         return
      end if

      ! Surplus available above the floor and total deficit below it.
      surplus_sum = 0.0_wp
      deficit_sum = 0.0_wp
      do k = 1, nz
         surplus_k = h_old((k - 1)*ld + 1) - h_floor
         if (surplus_k > 0.0_wp) then
            surplus_sum = surplus_sum + surplus_k
         else
            deficit_sum = deficit_sum - surplus_k
         end if
      end do
      ! total > nz*floor guarantees surplus_sum >= deficit_sum (feasible).

      ! Inflate sub-floor layers to the floor; draw the deficit from surplus
      ! layers proportionally to their surplus.
      do k = 1, nz
         surplus_k = h_old((k - 1)*ld + 1) - h_floor
         if (surplus_k > 0.0_wp) then
            give = (surplus_k/surplus_sum)*deficit_sum
            h_new((k - 1)*ld + 1) = h_old((k - 1)*ld + 1) - give
         else
            h_new((k - 1)*ld + 1) = h_floor
         end if
      end do

      ! Absorb summation round-off into the largest-surplus layer so the
      ! column total is preserved to a single ULP (exact conservation of h).
      k_donor = 1
      best_surplus = -1.0_wp
      sum_new = 0.0_wp
      do k = 1, nz
         sum_new = sum_new + h_new((k - 1)*ld + 1)
         surplus_k = h_old((k - 1)*ld + 1) - h_floor
         if (surplus_k > best_surplus) then
            best_surplus = surplus_k
            k_donor = k
         end if
      end do
      h_new((k_donor - 1)*ld + 1) = h_new((k_donor - 1)*ld + 1) + (total - sum_new)
   end subroutine min_thickness_target_column_l

   subroutine ocean_apply_conservative_min_thickness(grid, ms, h_new, grounded_mask, &
                                                     h_floor)
      !! Apply the conservative minimum-thickness adjustment in place on `ms`.
      !!
      !! `h_new` is caller-owned device-resident scratch shaped
      !! `(nx_total, ny_total, nz_ml)` (a `scratch_3d_buffer_t%data` slot);
      !! `grounded_mask` is `(nx_total, ny_total, 1)` scratch (`ct%mt_grounded`).
      !! On grounded columns `h_new` receives the floor-only target thickness;
      !! non-grounded columns are never written (their target ≡ h_old).
      !!
      !! Order (each step a separate device launch so the h_old reads all
      !! complete before h_layer is overwritten):
      !!   0. build the 2D grounded mask + global count (ONE coalesced pass);
      !!      count == 0 ⇒ return — the entire adjustment is a byte-no-op.
      !!   1. build the target field h_new on grounded columns,
      !!   2. remap every tracer   (h_old -> h_new) on grounded columns,
      !!   3. remap the face velocities (h_old -> h_new) on active faces,
      !!   4. h_layer := h_new on grounded columns.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(inout) :: h_new(grid%nx_total, grid%ny_total, ms%nz_ml)
      real(wp), intent(inout) :: grounded_mask(grid%nx_total, grid%ny_total, 1)
      real(wp), intent(in) :: h_floor
         !! Minimum layer thickness (m); the isopycnal `angstrom_h`.

      integer :: nx, ny, nz, t, n_grounded, nwork_ws, nzw, nblk
      integer(int64) :: nws

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      call build_grounded_mask(nx, ny, nz, ms%h_layer, h_floor, grounded_mask, &
                               n_grounded)
      if (n_grounded == 0) return

      call build_target_field(nx, ny, nz, ms%h_layer, h_floor, grounded_mask, h_new)

      ! Column workspace: a `(WS_LANES, MT_NSLOT, nz+1, nwork_ws/WS_LANES + 1)` region of the
      ! shared pool (`rdb_column_pool`); one spare block keeps the last lane's sequence
      ! association conforming.  Ensured before every launch (the pool's protocol).
      nwork_ws = mt_ws_nwork(nx, ny)
      nzw = nz + 1
      nblk = nwork_ws/WS_LANES + 1
      nws = mt_ws_elems(nx, ny, nz)

      if (allocated(ms%tracers)) then
         do t = 1, size(ms%tracers)
            if (.not. allocated(ms%tracers(t)%c)) cycle
            call column_pool_ensure(nws)
            call remap_tracer_grounded(nx, ny, nz, ms%h_layer, h_new, grounded_mask, &
                                       ms%tracers(t)%c, mt_kernel_nwork(nwork_ws, nx*ny), &
                                       nzw, nblk, col_pool)
         end do
      end if

      call column_pool_ensure(nws)
      call remap_x_face_grounded(nx, ny, nz, ms%h_layer, h_new, grounded_mask, &
                                 ms%u_face_x_layer, mt_kernel_nwork(nwork_ws, (nx + 1)*ny), &
                                 nzw, nblk, col_pool)
      call column_pool_ensure(nws)
      call remap_y_face_grounded(nx, ny, nz, ms%h_layer, h_new, grounded_mask, &
                                 ms%v_face_y_layer, mt_kernel_nwork(nwork_ws, nx*(ny + 1)), &
                                 nzw, nblk, col_pool)

      call assign_h_layer(nx, ny, nz, h_new, grounded_mask, ms%h_layer)
   end subroutine ocean_apply_conservative_min_thickness

   subroutine build_grounded_mask(nx, ny, nz, h_old, h_floor, mask, n_grounded)
      !! ONE coalesced pass: mask(i,j,1) = 1.0 iff any layer of column (i,j)
      !! is strictly below the floor; `n_grounded` counts them (explicit
      !! OpenACC reduction — a `sum()` on a present-mapped array would run
      !! host-side under NVHPC non-managed mode and read the stale shadow).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_old(nx, ny, nz)
      real(wp), intent(in) :: h_floor
      real(wp), intent(out) :: mask(nx, ny, 1)
      integer, intent(out) :: n_grounded

      integer :: i, j, k, n
      logical :: g

      n = 0
      do concurrent(j=1:ny, i=1:nx) local(g, k) reduce(+:n)
         g = .false.
         do k = 1, nz
            if (h_old(i, j, k) < h_floor) g = .true.
         end do
         if (g) then
            mask(i, j, 1) = 1.0_wp
            n = n + 1
         else
            mask(i, j, 1) = 0.0_wp
         end if
      end do
      n_grounded = n
   end subroutine build_grounded_mask

   pure subroutine build_target_field(nx, ny, nz, h_old, h_floor, mask, h_new)
      !! Flat-impl: per grounded (i,j) column build the floor-only conservative
      !! target.  Non-grounded columns are SKIPPED — their h_new is never read
      !! downstream (every consumer falls back to h_old via the mask).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_old(nx, ny, nz)
      real(wp), intent(in) :: h_floor
      real(wp), intent(in) :: mask(nx, ny, 1)
      real(wp), intent(out) :: h_new(nx, ny, nz)
      integer :: i, j
      logical :: grounded

      ! In place on the 3-D fields: the column of (i,j) has stride nx*ny.
      do concurrent(j=1:ny, i=1:nx) local(grounded)
         if (mask(i, j, 1) > 0.5_wp) then
            call min_thickness_target_column_l(nx*ny, nz, h_old(i, j, 1), h_floor, &
                                               h_new(i, j, 1), grounded)
         end if
      end do
   end subroutine build_target_field

   pure subroutine remap_tracer_grounded(nx, ny, nz, h_old, h_new, mask, c, nwork, nzw, nblk, ws)
      !! Conservative tracer remap gated on the grounded mask.  Non-grounded
      !! columns are skipped -> c byte-unchanged; the source concentration
      !! is the stored `c` itself (no divide), remapped only on grounded
      !! columns.  `nwork` workers walk the cells, each in its lane of `ws`.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_old(nx, ny, nz)
      real(wp), intent(in) :: h_new(nx, ny, nz)
      real(wp), intent(in) :: mask(nx, ny, 1)
      real(wp), intent(inout) :: c(nx, ny, nz)
      integer, intent(in) :: nwork
         !! Workers (`mt_kernel_nwork`).
      integer, intent(in) :: nzw, nblk
         !! Extents of `ws` (`size(ws, 3)`, `size(ws, 4)`).
      real(wp), intent(inout) :: ws(WS_LANES, MT_NSLOT, nzw, nblk)
      integer :: w, lane, blk, cell, i, j, k

      call mt_ws_check(nz, nwork, nzw, nblk)
      !$acc data present(ws)
      do concurrent(w=1:nwork) local(lane, blk, cell, i, j, k)
         lane = mod(w - 1, WS_LANES) + 1
         blk = (w - 1)/WS_LANES + 1
         !$acc loop seq
         do cell = w, nx*ny, nwork
            i = mod(cell - 1, nx) + 1
            j = (cell - 1)/nx + 1
            if (mask(i, j, 1) > 0.5_wp) then
               !$acc loop seq
               do k = 1, nz
                  ws(lane, M_HO, k, blk) = h_old(i, j, k)
                  ws(lane, M_HN, k, blk) = h_new(i, j, k)
                  ws(lane, M_QO, k, blk) = c(i, j, k)
               end do
               call mt_remap_lane(nz, nzw, ws(lane, 1, 1, blk))
               !$acc loop seq
               do k = 1, nz
                  c(i, j, k) = ws(lane, M_QN, k, blk)
               end do
            end if
         end do
      end do
      !$acc end data
   end subroutine remap_tracer_grounded

   pure subroutine remap_x_face_grounded(nx, ny, nz, h_old, h_new, mask, u_face_x, &
                                         nwork, nzw, nblk, ws)
      !! Conservative east-face velocity remap gated on the grounded mask.  A
      !! face is active iff either adjacent cell is grounded (2 mask loads —
      !! no neighbour-column re-scan); inactive faces are left byte-unchanged.
      !! Face thickness is the arithmetic mean of the two adjacent cells
      !! (outer walls take the single interior cell); the target side reads
      !! h_new only where the mask is set — elsewhere h_new ≡ h_old by
      !! construction, so h_old is read directly.  The remap preserves the
      !! per-face momentum Sigma h_face . u.  `nwork` workers walk the faces.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_old(nx, ny, nz)
      real(wp), intent(in) :: h_new(nx, ny, nz)
      real(wp), intent(in) :: mask(nx, ny, 1)
      real(wp), intent(inout) :: u_face_x(nx + 1, ny, nz)
      integer, intent(in) :: nwork, nzw, nblk
      real(wp), intent(inout) :: ws(WS_LANES, MT_NSLOT, nzw, nblk)
      integer :: w, lane, blk, f, I, j, k
      real(wp) :: hnw, hne
      logical :: active, gw, ge

      call mt_ws_check(nz, nwork, nzw, nblk)
      !$acc data present(ws)
      do concurrent(w=1:nwork) local(lane, blk, f, I, j, k, hnw, hne, active, gw, ge)
         lane = mod(w - 1, WS_LANES) + 1
         blk = (w - 1)/WS_LANES + 1
         !$acc loop seq
         do f = w, (nx + 1)*ny, nwork
            I = mod(f - 1, nx + 1) + 1
            j = (f - 1)/(nx + 1) + 1
            gw = .false.
            ge = .false.
            if (I >= 2) gw = mask(I - 1, j, 1) > 0.5_wp
            if (I <= nx) ge = mask(I, j, 1) > 0.5_wp
            active = gw .or. ge
            if (active) then
               !$acc loop seq
               do k = 1, nz
                  if (I == 1) then
                     ws(lane, M_HO, k, blk) = h_old(1, j, k)
                     ws(lane, M_HN, k, blk) = merge(h_new(1, j, k), h_old(1, j, k), ge)
                  else if (I == nx + 1) then
                     ws(lane, M_HO, k, blk) = h_old(nx, j, k)
                     ws(lane, M_HN, k, blk) = merge(h_new(nx, j, k), h_old(nx, j, k), gw)
                  else
                     ws(lane, M_HO, k, blk) = 0.5_wp*(h_old(I - 1, j, k) + h_old(I, j, k))
                     hnw = merge(h_new(I - 1, j, k), h_old(I - 1, j, k), gw)
                     hne = merge(h_new(I, j, k), h_old(I, j, k), ge)
                     ws(lane, M_HN, k, blk) = 0.5_wp*(hnw + hne)
                  end if
                  ws(lane, M_QO, k, blk) = u_face_x(I, j, k)
               end do
               call mt_remap_lane(nz, nzw, ws(lane, 1, 1, blk))
               !$acc loop seq
               do k = 1, nz
                  u_face_x(I, j, k) = ws(lane, M_QN, k, blk)
               end do
            end if
         end do
      end do
      !$acc end data
   end subroutine remap_x_face_grounded

   pure subroutine remap_y_face_grounded(nx, ny, nz, h_old, h_new, mask, v_face_y, &
                                         nwork, nzw, nblk, ws)
      !! Conservative north-face velocity remap, mirror of the x routine.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_old(nx, ny, nz)
      real(wp), intent(in) :: h_new(nx, ny, nz)
      real(wp), intent(in) :: mask(nx, ny, 1)
      real(wp), intent(inout) :: v_face_y(nx, ny + 1, nz)
      integer, intent(in) :: nwork, nzw, nblk
      real(wp), intent(inout) :: ws(WS_LANES, MT_NSLOT, nzw, nblk)
      integer :: w, lane, blk, f, i, J, k
      real(wp) :: hns, hnn
      logical :: active, gs, gn

      call mt_ws_check(nz, nwork, nzw, nblk)
      !$acc data present(ws)
      do concurrent(w=1:nwork) local(lane, blk, f, i, J, k, hns, hnn, active, gs, gn)
         lane = mod(w - 1, WS_LANES) + 1
         blk = (w - 1)/WS_LANES + 1
         !$acc loop seq
         do f = w, nx*(ny + 1), nwork
            i = mod(f - 1, nx) + 1
            J = (f - 1)/nx + 1
            gs = .false.
            gn = .false.
            if (J >= 2) gs = mask(i, J - 1, 1) > 0.5_wp
            if (J <= ny) gn = mask(i, J, 1) > 0.5_wp
            active = gs .or. gn
            if (active) then
               !$acc loop seq
               do k = 1, nz
                  if (J == 1) then
                     ws(lane, M_HO, k, blk) = h_old(i, 1, k)
                     ws(lane, M_HN, k, blk) = merge(h_new(i, 1, k), h_old(i, 1, k), gn)
                  else if (J == ny + 1) then
                     ws(lane, M_HO, k, blk) = h_old(i, ny, k)
                     ws(lane, M_HN, k, blk) = merge(h_new(i, ny, k), h_old(i, ny, k), gs)
                  else
                     ws(lane, M_HO, k, blk) = 0.5_wp*(h_old(i, J - 1, k) + h_old(i, J, k))
                     hns = merge(h_new(i, J - 1, k), h_old(i, J - 1, k), gs)
                     hnn = merge(h_new(i, J, k), h_old(i, J, k), gn)
                     ws(lane, M_HN, k, blk) = 0.5_wp*(hns + hnn)
                  end if
                  ws(lane, M_QO, k, blk) = v_face_y(i, J, k)
               end do
               call mt_remap_lane(nz, nzw, ws(lane, 1, 1, blk))
               !$acc loop seq
               do k = 1, nz
                  v_face_y(i, J, k) = ws(lane, M_QN, k, blk)
               end do
            end if
         end do
      end do
      !$acc end data
   end subroutine remap_y_face_grounded

   pure subroutine mt_remap_lane(nz, nzw, wsl)
      !$acc routine seq
      !! PPM remap of the lane's `M_QO` column from the `M_HO` to the `M_HN`
      !! thicknesses into `M_QN` (default closures, as `remap_column(REMAP_PPM, ...)`).
      !! `wsl` is the worker's lane of the workspace (`ws(lane, 1, 1, blk)`), indexed `(1, slot, k)`.
      integer, intent(in) :: nz, nzw
      real(wp), intent(inout) :: wsl(WS_LANES, MT_NSLOT, nzw)
      call remap_column_ppm_l(MT_LD, nz, wsl(1, M_HO, 1), wsl(1, M_HN, 1), wsl(1, M_QO, 1), &
                              wsl(1, M_QN, 1), .false., .false., wsl(1, M_S0, 1), &
                              wsl(1, M_S0 + 1, 1), wsl(1, M_S0 + 2, 1), wsl(1, M_S0 + 3, 1), &
                              wsl(1, M_S0 + 4, 1), wsl(1, M_S0 + 5, 1))
   end subroutine mt_remap_lane

   pure subroutine mt_ws_check(nz, nwork, nzw, nblk)
      !! Fail loud when the workspace cannot hold `nz + 1` levels for `nwork` workers.
      integer, intent(in) :: nz, nwork, nzw, nblk
      if (nzw < nz + 1 .or. (nwork + WS_LANES - 1)/WS_LANES > nblk) then
         error stop "rdb_ocean_min_thickness: workspace smaller than nz+1 levels x nwork workers"
      end if
   end subroutine mt_ws_check

   pure subroutine assign_h_layer(nx, ny, nz, h_new, mask, h_layer)
      !! Copy the target field into h_layer on grounded columns only —
      !! non-grounded columns' h_new was never written, and their old
      !! h_layer is already the exact target.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_new(nx, ny, nz)
      real(wp), intent(in) :: mask(nx, ny, 1)
      real(wp), intent(inout) :: h_layer(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         if (mask(i, j, 1) > 0.5_wp) then
            h_layer(i, j, k) = h_new(i, j, k)
         end if
      end do
   end subroutine assign_h_layer

   pure function mt_ws_nwork(nx, ny) result(nwork)
      !! Workers the column workspace holds (whole lanes, capped; the largest face set).
      integer, intent(in) :: nx, ny
      integer :: nwork
      nwork = min(MT_NWORK_CAP, (nx + 1)*(ny + 1))
      nwork = ((nwork + WS_LANES - 1)/WS_LANES)*WS_LANES
   end function mt_ws_nwork

   pure function mt_ws_elems(nx, ny, nz) result(n)
      !! Elements of the `(WS_LANES, MT_NSLOT, nz+1, nwork/WS_LANES + 1)` pool region.
      integer, intent(in) :: nx, ny, nz
      integer(int64) :: n
      n = int(WS_LANES*MT_NSLOT, int64)*(nz + 1)*(mt_ws_nwork(nx, ny)/WS_LANES + 1)
   end function mt_ws_elems

   subroutine min_thickness_ws_reserve(nx, ny, nz)
      !! Announce the column workspace to the shared pool at setup (only when the
      !! conservative floor is on), so the pool is sized before the first step.
      integer, intent(in) :: nx, ny, nz
      call column_pool_reserve(mt_ws_elems(nx, ny, nz))
   end subroutine min_thickness_ws_reserve

   subroutine min_thickness_set_nwork(nwork)
      !! Test hook: run every remap kernel with `nwork` workers (at most the workspace's;
      !! `0` restores the balanced default).  The answers must not depend on it.
      integer, intent(in) :: nwork
      mt_nwork_override = max(nwork, 0)
   end subroutine min_thickness_set_nwork

   pure function mt_kernel_nwork(nwork_ws, ncol) result(nwork)
      !! Workers for a kernel over `ncol` columns: the balanced count, at most the workspace's.
      integer, intent(in) :: nwork_ws, ncol
      integer :: nwork
      nwork = max(1, min(nwork_ws, ws_balanced_nwork(ncol, MT_NWORK_CAP)))
      if (mt_nwork_override > 0) nwork = min(mt_nwork_override, nwork_ws)
   end function mt_kernel_nwork

#include "rdb_tracer_conc.inc"

end module rdb_ocean_min_thickness
