!! Barotropic-substep kernels for the split-explicit ocean driver.
module rdb_barotropic_substep
   !! **Reproducibility.** The tidal open-boundary elevation target uses `safe_cos`
   !! (`rdb_safe_math`) on a phase reduced with `modulo(., 2 pi)`, never intrinsic `cos`, so it is
   !! independent of vector position and evaluation time.
   !!
   !! Two kernels:
   !!   `barotropic_substep_linear`: linearized shallow water, closed walls, no Coriolis or
   !!     advection. Analytic unit-test anchor only; not called by the production split driver.
   !!   `barotropic_substep_nonlinear`: production substep with free-surface continuity (`(H_ref +
   !!     eta)` face thickness), Sadourny enstrophy Coriolis `(zeta + f)·v_perp`, and
   !!     vector-invariant advection. Called by the split RK2 driver inside each outer baroclinic
   !!     step.
   !!
   !! Both read `force_u`, `force_v` as constant slow forcing and write time means back into
   !! `bt_eta`, `bt_work%bt_ubt`, `bt_work%bt_vbt`. Per-substep sums go to `bt_work%eta_sum`,
   !! `ubt_sum`, `vbt_sum`.
   !!
   !! Closed walls: `u_bt`/`v_bt` stay zero at array edges and at the physical walls, otherwise
   !! `sum_k(h_layer)` drifts from `H+bt_eta`. Zeta at the outer corner ring is clamped to zero.
   !!
   !! Stability: forward-backward Euler (eta first, then u/v), stable for `dt_inner·sqrt(g·H)/dx` ≤
   !! 1.
   !!
   !! The eta update uses distinct `local()` face-thickness variables per direction: reusing one
   !! miscompiled the flux divergence with gfortran 15.1 at `-O3 -funroll-loops`.
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use rdb_barotropic_workstate, only: barotropic_workstate_t, local_BT_cont_u_type, local_BT_cont_v_type
   use rdb_bt_cont_type, only: find_uhbt, find_vhbt
   use rdb_constants, only: wp, FROUDE_CAP, H_DIV_EPS, TWO_PI
   use rdb_grid, only: hgrid_t
   use rdb_halo, only: halo_allreduce_sum_vec
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, OBC_WALL, OBC_OPEN, OBC_CLAMPED, &
                                       OBC_TIDAL, OBC_CHAPMAN, OBC_PERIODIC, OBC_TRIPOLAR_FOLD
   use rdb_ocean_fold_exchange, only: ocean_fold_is_distributed, ocean_fold_begin, &
                                      ocean_fold_pack, ocean_fold_exchange, &
                                      ocean_fold_unpack, ocean_fold_end, &
                                      ocean_fold_north_v_face, FOLD_STAG_T, FOLD_STAG_U, &
                                      FOLD_CTX_NORMAL, FOLD_CTX_WIDE, &
                                      ocean_fold_ctx_is_distributed
   use rdb_ocean_halo, only: ocean_halo_face_x, ocean_halo_face_y, &
                             ocean_halo_packed_wide, &
                             ocean_halo_is_decomposed, &
                             ocean_halo_is_decomposed_x, ocean_halo_is_decomposed_y, &
                             ocean_halo_global_extent, ocean_halo_centre
   use rdb_ocean_halo_counters, only: oh_count_bt_u_mid, &
                                      oh_count_suppress_on, oh_count_suppress_off
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_profiler, only: profiler_start, profiler_stop
   use rdb_safe_math, only: safe_cos
   implicit none
   private

   public :: barotropic_substep_linear
   public :: bt_wide_cycle_len
   public :: WIDE_CYCLE_MARGIN
   public :: barotropic_substep_nonlinear
   public :: barotropic_substep_nonlinear_interior
   public :: chapman_setup_corner
   public :: chapman_workspace_cleanup
   public :: barotropic_rigid_ice_set_mass, barotropic_rigid_ice_cleanup, barotropic_rigid_ice_coef_impl

   real(wp), allocatable :: ch_lbuf(:)
      !! Chapman edge line at GLOBAL index (device-mapped; host mirror).
   real(wp), allocatable :: ch_gbuf(:)
      !! Chapman edge line after the cross-rank sum (host only).

   ! Rigid sea ice (`[ocean.psurf] rigid_ice`): persistent device workspaces of the fast loop.  With the
   ! knob off they are a 1 x 1 sentinel that the (untaken) branches of Pass 2b / 2c reference.
   real(wp), allocatable :: rig_mass(:, :)
      !! Load mass per unit area `p_surf/g` [kg/m2] of the current outer step, ghosts exchanged.
   real(wp), allocatable :: rig_c(:, :)
      !! Dynamic surface-pressure coefficient divided by `g_bt` (dimensionless): the fast loop adds
      !! `rig_c (eta_pred - eta)` to the surface height its pressure gradient reads.
   real(wp), allocatable :: rig_eo(:, :)
      !! `eta_pred - eta` of the current substep [m]: the forward change of `bt_eta` under the
      !! substep's starting velocities, without the `bebt` projection (MOM6 `btloop_eta_predictor`).

   integer, parameter :: WIDE_CYCLE_MARGIN = 1
      !! Substeps of safety left below the proven reach of the wide march-in. One substep
      !! invalidates one more outer ghost layer, so the proven limit is `nghost_wide - 1` substeps
      !! per exchange (see `bt_wide_cycle_len`; the `*_btwide_cycle_limit` ctests break one substep
      !! past it). The margin covers what small tests cannot show (an unexercised ghost reader, or a
      !! differently rounded remainder cell). Cost: 1/(nghost_wide - 1) more exchanges.

contains

   pure function bt_wide_cycle_len(ng_wide) result(n)
      !! Substeps between in-loop wide exchanges: `ng_wide - 1 - WIDE_CYCLE_MARGIN`
      !! (never below 1).  Reach: the first valid eta cell after `k` substeps is
      !! `k + 1`, the first valid u / v face `k + 2`, counted from the outer
      !! array edge (`eta_new(i)` reads eta(i-1..i+1) and the previous u / v;
      !! `u_new(i)` reads `eta_new(i-1..i)`; `v_new` reads `u_new(i..i+1)`).  The
      !! first owned face is `ng_wide + 1`, hence `k <= ng_wide - 1`.
      integer, intent(in) :: ng_wide
      integer :: n
      n = max(1, ng_wide - 1 - WIDE_CYCLE_MARGIN)
   end function bt_wide_cycle_len

   pure function tidal_cos(phase) result(c)
      !! `cos(phase)` for the tidal OBC target.  `phase = omega*t + ...` grows
      !! with model time, so it is first reduced to [0, 2 pi) (`modulo`: a
      !! deterministic host scalar, computed once per constituent per call, so
      !! every rank gets the same value) and then passed to the position-
      !! independent `safe_cos` (valid to 1.6e6 rad; an M2 phase reaches that in
      !! ~120 model years).  Cody & Waite (1980), ch. 8.
      real(wp), intent(in) :: phase
      real(wp) :: c
      c = safe_cos(modulo(phase, TWO_PI))
   end function tidal_cos

   pure function bc_fuse_mode(tag, has_edge, is_north) result(m)
      !! How one physical edge's barotropic face BC can be folded into Pass 2b / 2c:
      !! 0 nothing to do (seam, periodic, fold), 1 hard zero (the select-case
      !! `default`), 2 clamped constant, 3 radiation (reads a neighbour written by the
      !! same pass: needs the stand-alone sweep).  Mirrors the select-cases there.
      integer, intent(in) :: tag
         !! OBC tag of the edge
      logical, intent(in) :: has_edge
         !! Edge is a physical (not MPI seam) edge
      logical, intent(in) :: is_north
         !! North edge (tripolar fold is a no-op there, `default` zero elsewhere)
      integer :: m

      if (.not. has_edge) then
         m = 0
         return
      end if
      select case (tag)
      case (OBC_OPEN, OBC_TIDAL, OBC_CHAPMAN)
         m = 3
      case (OBC_CLAMPED)
         m = 2
      case (OBC_PERIODIC)
         m = 0
      case (OBC_TRIPOLAR_FOLD)
         m = merge(0, 1, is_north)
      case default
         m = 1
      end select
   end function bc_fuse_mode

   subroutine rigid_workspace_ensure(nx, ny)
      !! Allocate and map the rigid-ice workspaces at `(nx, ny)` (zeroed), replacing any of another extent.
      integer, intent(in) :: nx, ny

      if (allocated(rig_mass)) then
         if (size(rig_mass, 1) == nx .and. size(rig_mass, 2) == ny) return
         call barotropic_rigid_ice_cleanup()
      end if
      allocate (rig_mass(nx, ny), rig_c(nx, ny), rig_eo(nx, ny))
      rig_mass = 0.0_wp
      rig_c = 0.0_wp
      rig_eo = 0.0_wp
      !$acc enter data copyin(rig_mass, rig_c, rig_eo)
   end subroutine rigid_workspace_ensure

   subroutine barotropic_rigid_ice_cleanup()
      !! Release the rigid-ice workspaces (device mirror first).
      if (allocated(rig_mass)) then
         !$acc exit data delete(rig_mass, rig_c, rig_eo)
         deallocate (rig_mass, rig_c, rig_eo)
      end if
   end subroutine barotropic_rigid_ice_cleanup

   subroutine barotropic_rigid_ice_set_mass(nx, ny, p_surf, g_earth)
      !! Once per outer step, before the barotropic solves: the load mass `p_surf/g_earth` [kg/m2] on
      !! every cell, then its seam ghosts exchanged (the same treatment as the `eta_forcing` seam built
      !! from the same `p_surf`), so the coefficient of an owned cell and of its ghost image agree.
      !! A negative `p_surf` counts as no load.  `p_surf` is device-present.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: p_surf(nx, ny)
      real(wp), intent(in) :: g_earth
      integer :: i, j
      real(wp) :: ig

      call rigid_workspace_ensure(nx, ny)
      ig = 1.0_wp/g_earth
      !$acc data present(p_surf, rig_mass)
      do concurrent(j=1:ny, i=1:nx)
         rig_mass(i, j) = max(p_surf(i, j), 0.0_wp)*ig
      end do
      !$acc end data
      call ocean_halo_centre(rig_mass, device_resident=.true.)
   end subroutine barotropic_rigid_ice_set_mass

   subroutine barotropic_rigid_ice_coef_impl(nx, ny, dtbt, g, bebt, mass0, kv_rho, length, cdyn, mass, H_ref, dy_cu, &
                                             dx_cv, idx_cu, idy_cv, iarea_t, f_corner, c)
      !! Rigid-ice dynamic surface-pressure coefficient over `g` (dimensionless), per cell; zero on the outer
      !! ring and where the load is not rigid. MOM6's construction (`USE_RIGID_SEA_ICE` with
      !! `DYNAMIC_SURFACE_PRESSURE`): a face's rigidity is `kv_rho (m - m0)^2/(m + m0)` on the lighter of its
      !! two cells' load masses `m` above `m0`; the cell's strength is its four faces' rigidities over
      !! `length^2 dtbt`, capped at `cdyn (1 - dtbt^2 S)/(dtbt^2 D)`, with `D = (1/A) sum_faces H w/l` and
      !! `S = (1 + 2 bebt)/2 g D + sum_corners f^2`. `H` is `H_ref` at the face (no free surface: the deeper,
      !! smaller limit). Sums are symmetric pairs, so the value is invariant under the fold's point
      !! reflection (an owned cell and its ghost image agree bitwise). All arrays are device-present.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: dtbt, g, bebt, mass0, kv_rho, length, cdyn
      real(wp), intent(in) :: mass(nx, ny), H_ref(nx, ny)
      real(wp), intent(in) :: dy_cu(nx + 1, ny), dx_cv(nx, ny + 1), idx_cu(nx + 1, ny), idy_cv(nx, ny + 1)
      real(wp), intent(in) :: iarea_t(nx, ny), f_corner(nx + 1, ny + 1)
      real(wp), intent(inout) :: c(nx, ny)
      integer :: i, j
      real(wp) :: mc, rig, hsum, s2, cmax, strength, he, hw, hn, hs

      !$acc data present(mass, H_ref, dy_cu, dx_cv, idx_cu, idy_cv, iarea_t, f_corner, c)
      do concurrent(j=1:ny, i=1:nx) local(mc, rig, hsum, s2, cmax, strength, he, hw, hn, hs)
         c(i, j) = 0.0_wp
         if (i > 1 .and. i < nx .and. j > 1 .and. j < ny) then
            mc = mass(i, j)
            rig = (rigid_face_eff(min(mc, mass(i + 1, j)), mass0) + rigid_face_eff(min(mc, mass(i - 1, j)), mass0)) + &
                  (rigid_face_eff(min(mc, mass(i, j + 1)), mass0) + rigid_face_eff(min(mc, mass(i, j - 1)), mass0))
            if (rig > 0.0_wp) then
               he = 0.5_wp*(H_ref(i, j) + H_ref(i + 1, j))
               hw = 0.5_wp*(H_ref(i, j) + H_ref(i - 1, j))
               hn = 0.5_wp*(H_ref(i, j) + H_ref(i, j + 1))
               hs = 0.5_wp*(H_ref(i, j) + H_ref(i, j - 1))
               hsum = iarea_t(i, j)*((max(he, 0.0_wp)*dy_cu(i + 1, j)*idx_cu(i + 1, j) + &
                                      max(hw, 0.0_wp)*dy_cu(i, j)*idx_cu(i, j)) + &
                                     (max(hn, 0.0_wp)*dx_cv(i, j + 1)*idy_cv(i, j + 1) + &
                                      max(hs, 0.0_wp)*dx_cv(i, j)*idy_cv(i, j)))
               if (hsum > 0.0_wp) then
                  s2 = 0.5_wp*(1.0_wp + 2.0_wp*bebt)*g*hsum + &
                       ((f_corner(i, j)**2 + f_corner(i + 1, j + 1)**2) + (f_corner(i + 1, j)**2 + f_corner(i, j + 1)**2))
                  cmax = cdyn*max(0.0_wp, 1.0_wp - dtbt*dtbt*s2)/(dtbt*dtbt*hsum)
                  strength = kv_rho*rig/(length*length*dtbt)
                  c(i, j) = min(cmax, strength)/g
               end if
            end if
         end if
      end do
      !$acc end data
   end subroutine barotropic_rigid_ice_coef_impl

   pure function rigid_face_eff(m, m0) result(e)
      !! Effective rigid mass of a face, `(m - m0)^2/(m + m0)` above `m0`, else 0 [kg/m2].
      !$acc routine seq
      real(wp), intent(in) :: m, m0
      real(wp) :: e

      e = 0.0_wp
      if (m > m0) e = (m - m0)**2/(m + m0)
   end function rigid_face_eff

   subroutine chapman_workspace_ensure(n)
      !! Lazy-allocate the persistent Chapman line buffers (host + device
      !! mirror for `ch_lbuf`, host-only `ch_gbuf`) to at least `n` entries.
      !! Released by `chapman_workspace_cleanup`.
      integer, intent(in) :: n

      if (allocated(ch_lbuf)) then
         if (size(ch_lbuf) >= n) return
         call chapman_workspace_cleanup()
      end if
      allocate (ch_lbuf(n), ch_gbuf(n))
      ch_lbuf = 0.0_wp
      ch_gbuf = 0.0_wp
      !$acc enter data copyin(ch_lbuf)
   end subroutine chapman_workspace_ensure

   subroutine chapman_workspace_cleanup()
      !! Release the Chapman line buffers (device mirror first).
      if (allocated(ch_lbuf)) then
         !$acc exit data delete(ch_lbuf)
         deallocate (ch_lbuf)
      end if
      if (allocated(ch_gbuf)) deallocate (ch_gbuf)
   end subroutine chapman_workspace_cleanup

   pure function chapman_line_sum(x, n) result(s)
      !! Sequential, in-index-order sum of the global edge line.  ONE
      !! non-inlined instance serves every Chapman edge and the end-of-call
      !! refresh, so the summation order is a single compiled order that
      !! cannot differ between call sites or rank counts.
      integer, intent(in) :: n
      real(wp), intent(in) :: x(n)
      real(wp) :: s
      integer :: i
      !dir$ noinline
      !gcc$ attributes noinline :: chapman_line_sum
      s = 0.0_wp
      ! No vectorisation (no reassociated partial sums).  Per compiler, since
      ! nvfortran reads a preceding `dir$ novector` as cancelling its own
      ! `pgi$l novector`: gfortran needs none (no FP reassociation without
      ! fast-math).
#ifdef __NVCOMPILER
      !pgi$l novector
#elif defined(__INTEL_LLVM_COMPILER) || defined(__INTEL_COMPILER)
      !dir$ novector
#endif
      do i = 1, n
         s = s + x(i)
      end do
   end function chapman_line_sum

   subroutine chapman_edge_mean(n, mean)
      !! Global Chapman edge mean from the line already written at its
      !! GLOBAL index into `ch_lbuf(1:n)` (device) by the caller's kernel:
      !! pull the line, ONE collective sums it (exactly one nonzero addend
      !! per slot; identity on one rank), then `chapman_line_sum` and the
      !! division by the global count `n`.  The mean is the same expression
      !! for every edge, split or not, at any rank count.
      !! COLLECTIVE: all ranks must call it, in the same order.
      integer, intent(in) :: n
      real(wp), intent(out) :: mean

      !$acc update self(ch_lbuf(1:n))
      if (ocean_halo_is_decomposed()) then
         call halo_allreduce_sum_vec(ch_lbuf, ch_gbuf, n)
      else
         ! One rank (or no halo module, direct kernel callers): the line is
         ! already global.
         ch_gbuf(1:n) = ch_lbuf(1:n)
      end if
      mean = chapman_line_sum(ch_gbuf, n)/real(n, wp)
   end subroutine chapman_edge_mean

   subroutine chapman_setup_corner(grid, bt_H_ref, idx_cu, bc)
      !! Configure-time (static data): latch `bt_H_ref` and `idx_cu` at the
      !! GLOBAL south-west corner cell (the Chapman phase-speed scale) into
      !! `bc`, delivered to every rank from the rank that owns it (all
      !! others add +0).  The substep then reads two scalars.  COLLECTIVE
      !! when decomposed: every rank must call it.
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: bt_H_ref(grid%nx_total, grid%ny_total)
      real(wp), intent(in) :: idx_cu(grid%nx_total + 1, grid%ny_total)
      type(ocean_bc_state_t), intent(inout) :: bc
      integer :: i0, j0, nxg, nyg
      real(wp) :: l(2), g(2)

      l = 0.0_wp
      if (.not. ocean_halo_is_decomposed()) then
         l(1) = bt_H_ref(grid%nghost + 1, grid%nghost + 1)
         l(2) = idx_cu(grid%nghost + 1, grid%nghost + 1)
         g = l
      else
         call ocean_halo_global_extent(i0, j0, nxg, nyg)
         if (i0 == 1 .and. j0 == 1) then
            l(1) = bt_H_ref(grid%nghost + 1, grid%nghost + 1)
            l(2) = idx_cu(grid%nghost + 1, grid%nghost + 1)
         end if
         call halo_allreduce_sum_vec(l, g, 2)
      end if
      bc%chapman_h_corner = g(1)
      bc%chapman_idx_corner = g(2)
      bc%chapman_corner_ready = .true.
   end subroutine chapman_setup_corner

   pure function poison_value(mode, ig, jg, qnan) result(v)
      !! Debug garbage for the in-halo reach test (`bt_work%inhalo_poison`):
      !! a large finite, global-index-dependent (hence rank-dependent) value,
      !! or the quiet NaN `qnan` for `mode == 2`.  `qnan` is built on the HOST
      !! by the caller: `ieee_value(.., ieee_quiet_nan)` in this device routine
      !! instantiates the derived-type `ieee_quiet_nan` in device code, which
      !! segfaults nvfortran's fort2 under this file's (long) name.
      !$acc routine seq
      integer, intent(in) :: mode, ig, jg
      real(wp), intent(in) :: qnan
      real(wp) :: v
      if (mode == 2) then
         v = qnan
      else
         v = 10.0_wp*real(1 + mod(abs(7*ig + 13*jg), 11), wp)
      end if
   end function poison_value

   pure subroutine barotropic_substep_linear(grid, metrics, bt_work, force_u, force_v, n_steps, dt_inner, &
                                             eta_forcing)
      !! Public only for the unit-test suite; ignore when developing production code. Linearized
      !! barotropic substep: forward-Euler on (eta, ubt, vbt) at dt_inner for n_steps against
      !! constant slow forcing `force_u`, `force_v`. Accumulates `ubt_sum`, `vbt_sum`, `eta_sum`,
      !! then stores the time mean back into `bt_eta`, `bt_ubt`, `bt_vbt`.
      !!
      !! Closed walls, no Coriolis, no advection (unit-test gravity waves only):
      !!   ∂η/∂t = -∂(H_ref·u_bt)/∂x - ∂(H_ref·v_bt)/∂y
      !!   ∂u_bt/∂t = -g·∂η/∂x + force_u,   ∂v_bt/∂t = -g·∂η/∂y + force_v
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(barotropic_workstate_t), intent(inout) :: bt_work
      ! Explicit-shape (not assumed-shape): a `(:, :)` dummy carries an array
      ! descriptor that must be device-resident inside the `do concurrent`
      ! kernel.  stdpar manages that, but the OpenMP-target variant reads a
      ! non-mapped descriptor → CUDA illegal/misaligned access in the fast
      ! loop.  Explicit shape passes base + dims (no descriptor) and also
      ! avoids the per-launch descriptor-walk memcpys.
      real(wp), intent(in) :: force_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in) :: force_v(grid%nx_total, grid%ny_total + 1)
      integer, intent(in) :: n_steps
      real(wp), intent(in) :: dt_inner
      real(wp), intent(in), optional :: eta_forcing(grid%nx_total, grid%ny_total)
         !! Optional equilibrium-tide elevation (m); when present the PGF
         !! drives grad(eta - eta_forcing).  Absent => bit-identical.

      integer :: i, j, n, nx, ny, ng, nxp, nyp
      logical :: tide_on
      real(wp) :: inv_n
      real(wp) :: h_face_E, h_face_W, h_face_N, h_face_S
      real(wp) :: flux_x_R, flux_x_L, flux_y_N, flux_y_S, div_h_u
      real(wp) :: G   !! η-gradient PGF coefficient, sourced from
                      !! `bt_work%g_bt`.  Defaults to 9.81 (full gravity)
                      !! but the gprime path can lower it to g_FS.

      nx = grid%nx_total
      ny = grid%ny_total
      ng = grid%nghost
      nxp = grid%nx_phys
      nyp = grid%ny_phys
      G = bt_work%g_bt
      tide_on = present(eta_forcing)

      ! Reset running sums.
      call lin_reset_impl(nx, ny, bt_work%eta_sum, bt_work%ubt_sum, bt_work%vbt_sum)

      do n = 1, n_steps
         ! ---- Pass 1: eta update at every cell ----
         do concurrent(j=1:ny, i=1:nx) &
            local(h_face_E, h_face_W, h_face_N, h_face_S, &
                  flux_x_R, flux_x_L, flux_y_N, flux_y_S, div_h_u)
            if (i < nx) then
               h_face_E = 0.5_wp*(bt_work%bt_H_ref(i, j) + bt_work%bt_H_ref(i + 1, j))
            else
               h_face_E = bt_work%bt_H_ref(i, j)
            end if
            if (i > 1) then
               h_face_W = 0.5_wp*(bt_work%bt_H_ref(i - 1, j) + bt_work%bt_H_ref(i, j))
            else
               h_face_W = bt_work%bt_H_ref(i, j)
            end if
            if (j < ny) then
               h_face_N = 0.5_wp*(bt_work%bt_H_ref(i, j) + bt_work%bt_H_ref(i, j + 1))
            else
               h_face_N = bt_work%bt_H_ref(i, j)
            end if
            if (j > 1) then
               h_face_S = 0.5_wp*(bt_work%bt_H_ref(i, j - 1) + bt_work%bt_H_ref(i, j))
            else
               h_face_S = bt_work%bt_H_ref(i, j)
            end if
            if (bt_work%use_bt_cont_type) then
               ! MOM6 piecewise-cubic flux closure: transport is capped
               ! by the upstream column's per-layer h sum so the BT mode
               ! can't pump mass through a face where the upstream
               ! column lacks the height to supply it.  BTCL_u/v were
               ! built from the slow ML snapshot in
               ! `set_local_BT_cont_types`.
               flux_x_R = find_uhbt(bt_work%bt_ubt(i + 1, j), bt_work%BTCL_u(i + 1, j))*metrics%dy_cu_bt(i + 1, j)
               flux_x_L = find_uhbt(bt_work%bt_ubt(i, j), bt_work%BTCL_u(i, j))*metrics%dy_cu_bt(i, j)
               flux_y_N = find_vhbt(bt_work%bt_vbt(i, j + 1), bt_work%BTCL_v(i, j + 1))*metrics%dx_cv_bt(i, j + 1)
               flux_y_S = find_vhbt(bt_work%bt_vbt(i, j), bt_work%BTCL_v(i, j))*metrics%dx_cv_bt(i, j)
            else if (bt_work%use_upstream_h_face) then
               ! Upstream-PPM h_face from the slow ML snapshot.  Same
               ! convention slow continuity uses, so the BT mode's
               ! mass flux and the per-layer mass flux carry the
               ! same face thickness — eliminates the centred-vs-
               ! upstream mismatch that leaves phantom bed-layer
               ! velocity at slopes.  Built once per outer step in
               ! `compute_h_face_upstream`.  bt_H_ref unused on
               ! this branch — the upstream column sum carries the
               ! total thickness (incl. η at top of stage).
               flux_x_R = bt_work%h_face_up_x(i + 1, j)*bt_work%bt_ubt(i + 1, j)*metrics%dy_cu_bt(i + 1, j)
               flux_x_L = bt_work%h_face_up_x(i, j)*bt_work%bt_ubt(i, j)*metrics%dy_cu_bt(i, j)
               flux_y_N = bt_work%h_face_up_y(i, j + 1)*bt_work%bt_vbt(i, j + 1)*metrics%dx_cv_bt(i, j + 1)
               flux_y_S = bt_work%h_face_up_y(i, j)*bt_work%bt_vbt(i, j)*metrics%dx_cv_bt(i, j)
            else
               flux_x_R = h_face_E*bt_work%bt_ubt(i + 1, j)*metrics%dy_cu_bt(i + 1, j)
               flux_x_L = h_face_W*bt_work%bt_ubt(i, j)*metrics%dy_cu_bt(i, j)
               flux_y_N = h_face_N*bt_work%bt_vbt(i, j + 1)*metrics%dx_cv_bt(i, j + 1)
               flux_y_S = h_face_S*bt_work%bt_vbt(i, j)*metrics%dx_cv_bt(i, j)
            end if
            ! Conservative transport divergence · iareaT (= inv_dx/inv_dy on uniform).
            div_h_u = ((flux_x_R - flux_x_L) + (flux_y_N - flux_y_S))*metrics%iareaT(i, j)
            bt_work%bt_eta(i, j) = bt_work%bt_eta(i, j) - dt_inner*div_h_u
         end do

         ! `eta_forcing` is read only under `tide_on`; `bt_H_ref` stands in when absent.
         if (tide_on) then
            call lin_uv_step_impl(nx, ny, ng, nxp, nyp, tide_on, G, dt_inner, bt_work%bt_eta, eta_forcing, &
                                  metrics%idxCu, metrics%idyCv, force_u, force_v, bt_work%bt_ubt, &
                                  bt_work%bt_vbt, bt_work%eta_sum, bt_work%ubt_sum, bt_work%vbt_sum)
         else
            call lin_uv_step_impl(nx, ny, ng, nxp, nyp, tide_on, G, dt_inner, bt_work%bt_eta, &
                                  bt_work%bt_H_ref, metrics%idxCu, metrics%idyCv, force_u, force_v, &
                                  bt_work%bt_ubt, bt_work%bt_vbt, bt_work%eta_sum, bt_work%ubt_sum, &
                                  bt_work%vbt_sum)
         end if
      end do

      inv_n = 1.0_wp/real(n_steps, wp)
      call lin_finish_impl(nx, ny, inv_n, bt_work%eta_sum, bt_work%ubt_sum, bt_work%vbt_sum, bt_work%bt_eta, &
                           bt_work%bt_ubt, bt_work%bt_vbt, bt_work%bt_eta_end, bt_work%bt_ubt_end, &
                           bt_work%bt_vbt_end)
   end subroutine barotropic_substep_linear

   pure subroutine lin_reset_impl(nx, ny, eta_sum, ubt_sum, vbt_sum)
      !! Running-sum reset of `barotropic_substep_linear`.
      !! Flat explicit-shape impl: ifx re-maps a derived-type parent on every launch.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: eta_sum(nx, ny), ubt_sum(nx + 1, ny), vbt_sum(nx, ny + 1)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         eta_sum(i, j) = 0.0_wp
      end do
      do concurrent(j=1:ny, i=1:nx + 1)
         ubt_sum(i, j) = 0.0_wp
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         vbt_sum(i, j) = 0.0_wp
      end do
   end subroutine lin_reset_impl

   pure subroutine lin_uv_step_impl(nx, ny, ng, nxp, nyp, tide_on, G, dt_inner, bt_eta, eta_forcing, idxCu, &
                                    idyCv, force_u, force_v, bt_ubt, bt_vbt, eta_sum, ubt_sum, vbt_sum)
      !! Passes 2-3 (u/v update, wall closure) and the running sums of one
      !! `barotropic_substep_linear` substep.
      !! Flat explicit-shape impl: ifx re-maps a derived-type parent on every launch.
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      logical, intent(in) :: tide_on
      real(wp), intent(in) :: G, dt_inner
      real(wp), intent(in) :: bt_eta(nx, ny), eta_forcing(nx, ny)
      real(wp), intent(in) :: idxCu(nx + 1, ny), idyCv(nx, ny + 1)
      real(wp), intent(in) :: force_u(nx + 1, ny), force_v(nx, ny + 1)
      real(wp), intent(inout) :: bt_ubt(nx + 1, ny), bt_vbt(nx, ny + 1)
      real(wp), intent(inout) :: eta_sum(nx, ny), ubt_sum(nx + 1, ny), vbt_sum(nx, ny + 1)
      integer :: i, j
      real(wp) :: d_eta

      ! ---- Pass 2: ubt update at interior east faces ----
      ! Single-rank reference kernel; physical-edge gating lives in
      ! the nonlinear production variant (barotropic_substep_nonlinear).
      do concurrent(j=1:ny, i=2:nx) local(d_eta)
         d_eta = bt_eta(i, j) - bt_eta(i - 1, j)
         if (tide_on) d_eta = d_eta - (eta_forcing(i, j) - eta_forcing(i - 1, j))
         bt_ubt(i, j) = bt_ubt(i, j) + dt_inner*( &
                        -G*d_eta*idxCu(i, j) + &
                        force_u(i, j))
      end do
      do concurrent(j=1:ny)
         bt_ubt(1, j) = 0.0_wp
         bt_ubt(nx + 1, j) = 0.0_wp
         ! Physical-wall closure — slow continuity blocks flow at
         ! these faces, so the substep loop must too.  See header.
         bt_ubt(ng + 1, j) = 0.0_wp
         bt_ubt(ng + nxp + 1, j) = 0.0_wp
      end do

      ! ---- Pass 3: vbt update at interior north faces ----
      do concurrent(j=2:ny, i=1:nx) local(d_eta)
         d_eta = bt_eta(i, j) - bt_eta(i, j - 1)
         if (tide_on) d_eta = d_eta - (eta_forcing(i, j) - eta_forcing(i, j - 1))
         bt_vbt(i, j) = bt_vbt(i, j) + dt_inner*( &
                        -G*d_eta*idyCv(i, j) + &
                        force_v(i, j))
      end do
      do concurrent(i=1:nx)
         bt_vbt(i, 1) = 0.0_wp
         bt_vbt(i, ny + 1) = 0.0_wp
         bt_vbt(i, ng + 1) = 0.0_wp
         bt_vbt(i, ng + nyp + 1) = 0.0_wp
      end do

      ! ---- Accumulate running sums ----
      do concurrent(j=1:ny, i=1:nx)
         eta_sum(i, j) = eta_sum(i, j) + bt_eta(i, j)
      end do
      do concurrent(j=1:ny, i=1:nx + 1)
         ubt_sum(i, j) = ubt_sum(i, j) + bt_ubt(i, j)
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         vbt_sum(i, j) = vbt_sum(i, j) + bt_vbt(i, j)
      end do
   end subroutine lin_uv_step_impl

   pure subroutine lin_finish_impl(nx, ny, inv_n, eta_sum, ubt_sum, vbt_sum, bt_eta, bt_ubt, bt_vbt, &
                                   bt_eta_end, bt_ubt_end, bt_vbt_end)
      !! End-of-loop snapshot and time mean of `barotropic_substep_linear`.
      !! Flat explicit-shape impl: ifx re-maps a derived-type parent on every launch.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: inv_n
      real(wp), intent(in) :: eta_sum(nx, ny), ubt_sum(nx + 1, ny), vbt_sum(nx, ny + 1)
      real(wp), intent(inout) :: bt_eta(nx, ny), bt_ubt(nx + 1, ny), bt_vbt(nx, ny + 1)
      real(wp), intent(inout) :: bt_eta_end(nx, ny), bt_ubt_end(nx + 1, ny), bt_vbt_end(nx, ny + 1)
      integer :: i, j

      ! Snapshot end-of-loop η/u/v BEFORE the time-mean overwrite.
      ! `apply_bt_correction` uses all three so the recombined
      ! per-layer momentum and the h_layer rescale both live at
      ! t + dt_outer (Hallberg 2009).  Mixing end-step velocity with
      ! time-mean SSH puts the two legs half a substep out of phase
      ! and corrupts the gravity-wave dispersion.
      do concurrent(j=1:ny, i=1:nx)
         bt_eta_end(i, j) = bt_eta(i, j)
      end do
      do concurrent(j=1:ny, i=1:nx + 1)
         bt_ubt_end(i, j) = bt_ubt(i, j)
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         bt_vbt_end(i, j) = bt_vbt(i, j)
      end do

      ! Time-mean: divide running sum by n_steps, store back into bt_*.
      do concurrent(j=1:ny, i=1:nx)
         bt_eta(i, j) = eta_sum(i, j)*inv_n
      end do
      do concurrent(j=1:ny, i=1:nx + 1)
         bt_ubt(i, j) = ubt_sum(i, j)*inv_n
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         bt_vbt(i, j) = vbt_sum(i, j)*inv_n
      end do
   end subroutine lin_finish_impl

   ! allow(S901)
   subroutine barotropic_substep_nonlinear(grid, bt_work, force_u, force_v, n_steps, dt_inner, &
                                           bt_eta, bt_H_ref, bt_eta_new, bt_ke_centre, eta_sum, bt_eta_end, &
                                           bt_ubt, bt_ubt_prev, bt_rem_u, ubt_sum, uhbt_sum, bt_uhbt, bt_ubt_end, &
                                           bt_vbt, bt_vbt_prev, bt_rem_v, vbt_sum, vhbt_sum, bt_vhbt, bt_vbt_end, &
                                           bt_zeta_corner, f_corner, &
                                           area_cu, area_cv, dx_cu, dx_cv, dy_cu, dy_cv, &
                                           iarea_bu, iarea_t, idx_cu, idy_cv, &
                                           bc, t, eta_forcing, bt_halo)
      !! Nonlinear barotropic substep, same accumulator pattern as `barotropic_substep_linear`, with
      !! (1) free-surface continuity (fluxes use the `(H_ref + eta)` face thickness), (2) Coriolis
      !! on the barotropic mode (4-point average times `f_at_face` from `coriolis_adv_t%f_corner`),
      !! and (3) vector-invariant advection `(zeta + f)·v_perp - d(g·eta + KE)/dx` (Sadourny
      !! enstrophy form).
      !!
      !! OBC: an absent `bc` hard-zeros every physical wall face. OBC_OPEN edges use Flather
      !! radiation with eta_ext = 0 (`u_face = ±sqrt(g/H)·eta_interior`, sign outward). The
      !! fast-loop 2D arrays are explicit-shape dummies so a march-in caller can pass wider shadows.
      type(hgrid_t), intent(in) :: grid
      ! Promoted metric arrays (explicit-shape, device-resident, added to the
      ! present() clauses below) — replaces the per-substep `metrics%<field>`
      ! derived-type-dummy derefs that forced NVHPC into per-launch
      ! present_or_copyin (descriptor copies dominated the barotropic profile).
      ! Shapes mirror ocean_metrics_t: Cu=(nx+1,ny), Cv=(nx,ny+1), Bu=(nx+1,ny+1).
      real(wp), intent(in) :: area_cu(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in) :: area_cv(grid%nx_total, grid%ny_total + 1)
      real(wp), intent(in) :: dx_cu(grid%nx_total + 1, grid%ny_total)
      ! Porous barriers: the caller passes `metrics%dx_cv_bt` /
      ! `dy_cu_bt` here, NOT the slow-path widths.  They are a byte copy
      ! of `dx_cv` / `dy_cu` unless porous barriers are on, in which case
      ! they carry the column-integrated open fraction so the barotropic
      ! transport sees the barrier too (otherwise the per-layer
      ! renormalisation to `uhbt` would hand the blocked transport back).
      real(wp), intent(in) :: dx_cv(grid%nx_total, grid%ny_total + 1)
      real(wp), intent(in) :: dy_cu(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in) :: dy_cv(grid%nx_total, grid%ny_total + 1)
      real(wp), intent(in) :: iarea_bu(grid%nx_total + 1, grid%ny_total + 1)
      real(wp), intent(in) :: iarea_t(grid%nx_total, grid%ny_total)
      real(wp), intent(in) :: idx_cu(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in) :: idy_cv(grid%nx_total, grid%ny_total + 1)
      type(barotropic_workstate_t), intent(inout) :: bt_work
         !! Carries scalars (g_bt, bebt, wetdry_enable, use_bt_cont_type, use_upstream_h_face,
         !! bt_substep_drag, wd_*) and the BTCL_u/v, h_face_up_x/y, wd_* arrays not promoted to
         !! dummies.
      ! Explicit shape, not assumed: an assumed-shape `(:, :)` dummy carries a descriptor that must
      ! be device-resident inside the `do concurrent` kernel (the OpenMP-target variant faults on
      ! it). Explicit shape passes base address and dims only.
      real(wp), intent(in) :: force_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in) :: force_v(grid%nx_total, grid%ny_total + 1)
      integer, intent(in) :: n_steps
      real(wp), intent(in) :: dt_inner
      ! ---- Promoted fast-loop 2D arrays (explicit-shape, same pattern as force_u/v) ----
      ! Centre scalars (nx_total, ny_total):
      real(wp), intent(inout) :: bt_eta(grid%nx_total, grid%ny_total)
         !! Barotropic SSH at cell centres; read+written every substep.
      real(wp), intent(in) :: bt_H_ref(grid%nx_total, grid%ny_total)
         !! Reference column thickness (m); read-only inside the fast loop.
      real(wp), intent(inout) :: bt_eta_new(grid%nx_total, grid%ny_total)
         !! Per-substep η^{n+1} Jacobi scratch; written in Pass 1, read in η-swap.
      real(wp), intent(inout) :: bt_ke_centre(grid%nx_total, grid%ny_total)
         !! Barotropic KE at cell centres; written in Pass 1, read in Pass 2b/2c.
      real(wp), intent(inout) :: eta_sum(grid%nx_total, grid%ny_total)
         !! η time-mean accumulator; zeroed at entry, accumulated each substep.
      real(wp), intent(inout) :: bt_eta_end(grid%nx_total, grid%ny_total)
         !! End-of-loop η snapshot (before time-mean overwrite).
      ! East-face u (nx_total+1, ny_total):
      real(wp), intent(inout) :: bt_ubt(grid%nx_total + 1, grid%ny_total)
         !! Depth-mean u at east faces; read+written every substep.
      real(wp), intent(inout) :: bt_ubt_prev(grid%nx_total + 1, grid%ny_total)
         !! u^{n-1} BEBT projection snapshot; read+written when bebt > 0.
      real(wp), intent(in) :: bt_rem_u(grid%nx_total + 1, grid%ny_total)
         !! BT-substep multiplicative drag factor at u-faces; read-only.
      real(wp), intent(inout) :: ubt_sum(grid%nx_total + 1, grid%ny_total)
         !! u time-mean accumulator; zeroed at entry, accumulated each substep.
      real(wp), intent(inout) :: uhbt_sum(grid%nx_total + 1, grid%ny_total)
         !! Depth-integrated u transport accumulator; zeroed and accumulated.
      real(wp), intent(inout) :: bt_uhbt(grid%nx_total + 1, grid%ny_total)
         !! Time-mean east-face transport (m²/s); written at loop end.
      real(wp), intent(inout) :: bt_ubt_end(grid%nx_total + 1, grid%ny_total)
         !! End-of-loop u snapshot (before time-mean overwrite).
      ! North-face v (nx_total, ny_total+1):
      real(wp), intent(inout) :: bt_vbt(grid%nx_total, grid%ny_total + 1)
         !! Depth-mean v at north faces; read+written every substep.
      real(wp), intent(inout) :: bt_vbt_prev(grid%nx_total, grid%ny_total + 1)
         !! v^{n-1} BEBT projection snapshot; read+written when bebt > 0.
      real(wp), intent(in) :: bt_rem_v(grid%nx_total, grid%ny_total + 1)
         !! BT-substep multiplicative drag factor at v-faces; read-only.
      real(wp), intent(inout) :: vbt_sum(grid%nx_total, grid%ny_total + 1)
         !! v time-mean accumulator; zeroed at entry, accumulated each substep.
      real(wp), intent(inout) :: vhbt_sum(grid%nx_total, grid%ny_total + 1)
         !! Depth-integrated v transport accumulator; zeroed and accumulated.
      real(wp), intent(inout) :: bt_vhbt(grid%nx_total, grid%ny_total + 1)
         !! Time-mean north-face transport (m²/s); written at loop end.
      real(wp), intent(inout) :: bt_vbt_end(grid%nx_total, grid%ny_total + 1)
         !! End-of-loop v snapshot (before time-mean overwrite).
      ! Corner ζ (nx_total+1, ny_total+1):
      real(wp), intent(inout) :: bt_zeta_corner(grid%nx_total + 1, grid%ny_total + 1)
         !! Barotropic relative vorticity at corners; written in Pass 1, read in Pass 2b/2c.
      real(wp), intent(in) :: f_corner(grid%nx_total + 1, grid%ny_total + 1)
         !! Coriolis parameter at corners (from coriolis_adv_t%f_corner); read-only.
         !! Passed explicitly so a wide-halo caller can supply a
         !! wide f_corner without touching the arithmetic body.
      type(ocean_bc_state_t), intent(inout), optional :: bc
         !! `intent(inout)` so the routine can update the persistent
         !! `eta_old_chapman_*` scalars used by the OBC_CHAPMAN
         !! radiation BC.  Other BC types (WALL/OPEN/CLAMPED/TIDAL)
         !! treat `bc` as read-only — the inout intent is for the
         !! Chapman state lifecycle.
      real(wp), intent(in), optional :: t
         !! Outer-step wall time (s) used to evaluate the per-edge
         !! tidal constituent table for OBC_TIDAL.  Treated as a
         !! constant across the barotropic substeps (tidal periods are
         !! orders of magnitude longer than the inner dt).  Absent
         !! ⇒ t = 0; the OBC_TIDAL formula degenerates to OBC_OPEN.
      real(wp), intent(in), optional :: eta_forcing(grid%nx_total, grid%ny_total)
         !! Optional equilibrium-tide elevation (m); when present the PGF
         !! drives grad(eta - eta_forcing).  Absent => bit-identical.
      integer, intent(in), optional :: bt_halo
         !! Wide-halo march-in width. When > 0 the caller has
         !! supplied wide shadow arrays and `grid` has nghost = nghost + bt_halo.
         !! The mid-substep u exchange is absorbed and the per-substep group
         !! exchange is replaced by one wide exchange every `bt_halo/2` substeps.
         !! Absent or 0 => per-substep exchange path (bit-identical).

      integer :: i, j, n, nx, ny, gw, isweep
      logical :: tide_on
      logical :: v_lead
         !! This substep updates v before u.
      real(wp) :: inv_n
      real(wp) :: G   !! η-gradient PGF coefficient, sourced from
                      !! `bt_work%g_bt`.  See the linear substep above
                      !! for rationale.
      real(wp) :: bebt
         !! BEBT velocity-projection coefficient, sourced from
         !! `bt_work%bebt`.  `bebt = 0` ⇒ pure forward-backward Euler
         !! transport (bit-identical to pre-knob behaviour); MOM6's
         !! `BT_PROJECT_VELOCITY=True` default is 0.2.
      real(wp) :: w_nl
         !! Live-nonlinear-term weight from `bt_work%substep_zeta_ke`:
         !! 1 (default) ⇒ Pass 2b/2c integrate live `ζ_bt`/∇KE
         !! (`1.0*x = x` exactly — bit-identical); 0 ⇒ MOM6-parity
         !! planetary-only substeps (ζ/KE stay frozen in `force_u/v`;
         !! the Cor_ref subtraction is reduced to match in
         !! `subtract_fast_cor_ref`).
      integer :: bc_w, bc_e, bc_s, bc_n
      logical :: has_w, has_e, has_s, has_n
         !! Physical-domain-edge flags cached from bc%has_west/east/south/north.
         !! .true. (default) => this edge is a physical domain boundary and
         !! wall/BC closures apply.  .false. => this edge is an MPI seam;
         !! the halo fill corrects it, so closures are skipped here.
         !! Default .true. preserves single-rank bit-identity.
      logical :: per_x, per_y
      logical :: per_x_tag, per_y_tag
         !! The edge TAGS are periodic (whether the wrap is local or an MPI
         !! exchange): a periodic edge is never a physical wall-like edge.
         !! Periodic-axis flags cached from bc%periodic_x/y before the
         !! `do concurrent` loops so they are loop-invariant scalars.
      logical :: do_fold
         !! Tripolar north-fold flag cached from bc%north_fold.  Gates the
         !! inline fold DC loops in the fast loop; .false. ⇒ bit-identical.
      integer :: fold_ctx
         !! Context of the owner-routed fold plan this call uses: the plan
         !! built for `grid%nghost`, which is `nghost + bt_halo` on the wide
         !! clone (`FOLD_CTX_WIDE`) and `nghost` otherwise.
      logical :: dist_fold
         !! `do_fold` on an east-west split north row (`px > 1`): the inline
         !! fold loops are skipped and the owner-routed exchange
         !! (`rdb_ocean_fold_exchange`) folds instead, at two points per
         !! substep — η + ubt after the mid-substep u exchange (`bt_mid`),
         !! vbt after Pass 2c, before the time-mean accumulators (`bt_late`).
      integer :: nf_isum, nf_jsum_c, nf_jsum_v, nf_jfold, nf_jlo_c, nf_p, nf_pm
         !! Cached fold index constants (centre/v-face/u-face maps).
      integer :: i_w_face, i_e_face, j_s_face, j_n_face
      integer :: i_w_int, i_e_int, j_s_int, j_n_int
      real(wp) :: clamped_u_w, clamped_u_e, clamped_v_s, clamped_v_n
      real(wp) :: eta_target_w, eta_target_e, eta_target_s, eta_target_n
      real(wp) :: t_now
      integer :: nc
      real(wp) :: eta_int_mean_w, eta_int_mean_e, eta_int_mean_s, eta_int_mean_n
      real(wp) :: chapman_alpha, h_corner, idx_corner
      integer :: gi0, gj0, gnx, gny, jg, jl
         !! Chapman: global offset + extent of the decomposed domain.
      ! Full-Flather (§4, v2): pre-cached scalars for the interior DC.
      logical  :: ib_on
         !! The open edges radiate `eta - eta_forcing` (`bc%inverse_barometer`).
      logical  :: use_ff       !! .true. = full-Flather form, .false. = legacy.
      real(wp) :: ext_u_w, ext_u_e, ext_v_s, ext_v_n  !! Exterior velocities.
      logical  :: use_nodal_bc
         !! OBC tidal nodal/astronomical correction (C3), cached from
         !! bc%tidal_nodal.  .false. ⇒ legacy static-phase OBC tidal sum
         !! (bit-identical).  .true. ⇒ per-constituent f_c amplitude factor +
         !! (V_c+u_c) equilibrium/nodal phase, with tidal_phase read as a LAG.
      ! Per-iteration locals for full-Flather computation (used in local() clauses).
      real(wp) :: D_int_w, Cg_w, cfl_w, u_inlet_w, ssh_in_w
      real(wp) :: D_int_e, Cg_e, cfl_e, u_inlet_e, ssh_in_e
      real(wp) :: D_int_s, Cg_s, cfl_s, v_inlet_s, ssh_in_s
      real(wp) :: D_int_n, Cg_n, cfl_n, v_inlet_n, ssh_in_n
      ! Wet/dry branch (docs/ocean_wetdry_plan.md).  All locals are
      ! single-assignment per iteration (feedback_gfortran_local_reassign:
      ! gfortran 15.1 corrupts do-concurrent locals reassigned across
      ! if/else branches — hence merge() single-write forms below).
      logical :: wd_on
         !! Loop-invariant cache of `bt_work%wetdry_enable`.
      logical :: fuse_u, fuse_v, uzw, uze, ucw, uce, vzs, vzn, vcs, vcn
         !! Wall-BC fusion switches (see the `bc_fuse_mode` block): the physical
         !! west/east (south/north) wall treatment folded into Pass 2b (2c) and the
         !! outer-edge zeros into the eta-swap (sum) sweep, so the stand-alone
         !! BC sweep is not launched.  `*zw/e` zero a wall face, `*cw/e` clamp it.
      integer :: mode_w, mode_e, mode_s, mode_n
      integer :: ng_k, nxp_k, nyp_k
         !! Loop-invariant copies of grid%nghost / nx_phys / ny_phys: a kernel that
         !! reads the `grid` aggregate gets a per-region present_or_copyin of it.
      logical :: use_bct_k, use_uph_k
      real(wp) :: wd_dry_k, wd_rewet_k
         !! Loop-invariant copies of the bt_work scalars the kernels read (same reason).
      logical :: marchin
      logical :: rig_on
         !! `bt_work%rigid_ice`: the rigid-ice dynamic surface pressure is on.
         !! .true. when the wide-halo march-in path is active (bt_halo > 0).
      integer :: num_cycles
         !! Substeps between wide grouped exchanges (bt_halo/2); loop-invariant.
      integer :: ins_w, ins_e, ins_s, ins_n
         !! Wide-halo PHYSICAL-EDGE insets (cells): bt_halo at a physical (non-seam, non-periodic,
         !! non-fold) edge under march-in, else 0. Re-anchors the array-edge closures (forced-zero
         !! outer faces, one-sided stencils, zeta ring clamp) at the normal array edge. Without it
         !! the ghost-band dynamics change, and the difference is dynamically unstable. Seam,
         !! periodic and fold edges keep the full wide march.
      integer :: ilo_c, ihi_c, jlo_c, jhi_c
         !! Effective array-edge CELL indices: first/last cell of the
         !! v1-equivalent band (`1 + ins_w`, `nx - ins_e`, ...).  At
         !! bt_halo = 0 these are exactly 1 / nx / 1 / ny — every use below
         !! reduces to the v1 constant, bit-identical.
      integer :: inhalo_k, inhalo_phase
         !! In-halo march (`bt_work%inhalo_stride`, 0 = off): substeps per
         !! ghost exchange; substeps since the last exchange.  Host integers, tested once
         !! per substep.
      logical :: pz_w, pz_e, pz_s, pz_n
         !! Debug poison: which sides are MPI seams.

      nx = grid%nx_total
      ny = grid%ny_total
      G = bt_work%g_bt
      bebt = bt_work%bebt
      w_nl = merge(1.0_wp, 0.0_wp, bt_work%substep_zeta_ke)
      tide_on = present(eta_forcing)
      wd_on = bt_work%wetdry_enable
      ng_k = grid%nghost
      nxp_k = grid%nx_phys
      nyp_k = grid%ny_phys
      use_bct_k = bt_work%use_bt_cont_type
      use_uph_k = bt_work%use_upstream_h_face
      wd_dry_k = bt_work%wd_dry_depth
      wd_rewet_k = bt_work%wd_rewet_depth
      ! NOTE: no single-expression `present(x) .and. x > 0` — Fortran does
      ! not short-circuit .and., and nvfortran evaluates the absent optional
      ! (nil deref, segfault); gfortran happened to tolerate it.
      marchin = .false.
      if (present(bt_halo)) marchin = bt_halo > 0
      num_cycles = 0
      if (marchin) then
         num_cycles = bt_wide_cycle_len(grid%nghost)
         ! Test hook only (`RDB_BT_INHALO_POISON` thousands digit): stretch the
         ! cadence by that many substeps to prove where the real limit is.
         if (bt_work%inhalo_poison > 0) num_cycles = num_cycles + bt_work%inhalo_poison/1000
      end if
      inhalo_k = bt_work%inhalo_stride
      if (marchin) inhalo_k = 0

      ! Seed the BEBT velocity-projection snapshots from the incoming
      ! state so the first substep's projection is a no-op
      ! (`ubt_trans = ubt^0`).  After the first substep we refresh
      ! these from `bt_ubt / bt_vbt` between Passes 1 and 2b/2c so
      ! the next substep sees the correct `ubt^{n-1}`.  Skip when
      ! `bebt = 0` to keep the per-call cost of the no-knob path at zero.
      if (bebt > 0.0_wp) then
         do concurrent(j=1:ny, i=1:nx + 1)
            bt_ubt_prev(i, j) = bt_ubt(i, j)
         end do
         do concurrent(j=1:ny + 1, i=1:nx)
            bt_vbt_prev(i, j) = bt_vbt(i, j)
         end do
      end if

      ! Compute physical-wall face and adjacent interior indices before
      ! the Chapman branch reads the corresponding `bt_eta` values.
      i_w_face = grid%nghost + 1
      i_e_face = grid%nghost + grid%nx_phys + 1
      j_s_face = grid%nghost + 1
      j_n_face = grid%nghost + grid%ny_phys + 1
      i_w_int = i_w_face            ! cell column just east of west wall
      i_e_int = i_e_face - 1        ! cell column just west of east wall
      j_s_int = j_s_face            ! cell row    just north of south wall
      j_n_int = j_n_face - 1        ! cell row    just south of north wall

      ! Cache per-edge tags as scalars so the do-concurrent wall
      ! closures don't deref the optional struct on every iteration.
      bc_w = OBC_WALL
      bc_e = OBC_WALL
      bc_s = OBC_WALL
      bc_n = OBC_WALL
      ! Physical-edge defaults: .true. => single-rank bit-identical behaviour.
      has_w = .true.
      has_e = .true.
      has_s = .true.
      has_n = .true.
      per_x = .false.
      per_y = .false.
      per_x_tag = .false.
      per_y_tag = .false.
      do_fold = .false.
      dist_fold = .false.
      fold_ctx = FOLD_CTX_NORMAL
      if (marchin) fold_ctx = FOLD_CTX_WIDE
      ! Fold index constants (storage maps, Appendix A).
      nf_isum = 2*grid%nghost + grid%nx_phys + 1      ! centre/v i-map sum
      nf_jsum_c = 2*grid%nghost + 2*grid%ny_phys + 1   ! T/u j-halo sum
      nf_jsum_v = 2*grid%nghost + 2*grid%ny_phys + 2   ! v j-map sum (SOUTH-face v)
      nf_jfold = grid%nghost + grid%ny_phys + 1        ! v fold-line row (= j_n_face)
      nf_jlo_c = grid%nghost + grid%ny_phys + 1        ! first T/u north halo row
      clamped_u_w = 0.0_wp
      clamped_u_e = 0.0_wp
      clamped_v_s = 0.0_wp
      clamped_v_n = 0.0_wp
      eta_target_w = 0.0_wp
      eta_target_e = 0.0_wp
      eta_target_s = 0.0_wp
      eta_target_n = 0.0_wp
      ! Full-Flather: default to legacy (bit-identical when bc absent).
      use_ff = .false.
      ib_on = .false.
      ext_u_w = 0.0_wp
      ext_u_e = 0.0_wp
      ext_v_s = 0.0_wp
      ext_v_n = 0.0_wp
      use_nodal_bc = .false.
      t_now = 0.0_wp
      if (present(t)) t_now = t
      if (present(bc)) then
         bc_w = bc%west%bc_type
         bc_e = bc%east%bc_type
         bc_s = bc%south%bc_type
         bc_n = bc%north%bc_type
         per_x_tag = bc%periodic_x
         per_y_tag = bc%periodic_y
         per_x = bc%periodic_x .and. .not. ocean_halo_is_decomposed_x()
         per_y = bc%periodic_y .and. .not. ocean_halo_is_decomposed_y()
         do_fold = bc%north_fold
         dist_fold = do_fold .and. ocean_fold_is_distributed()
         if (marchin .and. dist_fold) then
            ! The march-in folds the wide band every substep on the wide
            ! routing plan; without it the fold would silently be skipped
            ! (the inline loops are off under `dist_fold`).
            if (.not. ocean_fold_ctx_is_distributed(FOLD_CTX_WIDE)) then
               error stop "barotropic_substep_nonlinear: bt_halo > 0 on a distributed "// &
                  "tripolar fold needs the wide fold plan (FOLD_CTX_WIDE), which "// &
                  "ocean_fold_exchange_init builds from nghost_wide = nghost + bt_halo"
            end if
         end if
         ! Physical-edge flags: .false. at an MPI seam (halo fills it);
         ! .true. at a physical domain edge (wall/BC closure applies).
         has_w = bc%has_west
         has_e = bc%has_east
         has_s = bc%has_south
         has_n = bc%has_north
         clamped_u_w = bc%west%clamped_u
         clamped_u_e = bc%east%clamped_u
         clamped_v_s = bc%south%clamped_v
         clamped_v_n = bc%north%clamped_v
         ! Full-Flather exterior velocities (§4, v2).
         use_ff = bc%use_full_flather
         ib_on = tide_on .and. bc%inverse_barometer
         ext_u_w = bc%ext_u_west
         ext_u_e = bc%ext_u_east
         ext_v_s = bc%ext_v_south
         ext_v_n = bc%ext_v_north
         ! OBC_TIDAL eta target: edge-uniform sum of constituents, frozen during the barotropic
         ! substeps (tidal periods are O(hr), substep blocks O(s)).
         !
         ! Nodal correction (C3, `use_nodal_bc`): per-constituent 18.6-yr amplitude `tidal_fnodal`
         ! and phase `tidal_arg` (V_c+u_c); `tidal_phase` is a Greenwich phase LAG (subtracted, MOM6
         ! OBC_TIDE). When off, fnodal = 1 and arg = 0, reproducing the legacy additive sum bit for
         ! bit. The branch is loop-invariant and kept inside the loop.
         use_nodal_bc = bc%tidal_nodal
         do nc = 1, bc%west%n_tidal_constituents
            if (use_nodal_bc) then
               eta_target_w = eta_target_w + bc%west%tidal_fnodal(nc)*bc%west%tidal_amp(nc)* &
                              tidal_cos(bc%west%tidal_omega(nc)*t_now + bc%west%tidal_arg(nc) &
                                        - bc%west%tidal_phase(nc))
            else
               eta_target_w = eta_target_w + bc%west%tidal_amp(nc)* &
                              tidal_cos(bc%west%tidal_omega(nc)*t_now + bc%west%tidal_phase(nc))
            end if
         end do
         do nc = 1, bc%east%n_tidal_constituents
            if (use_nodal_bc) then
               eta_target_e = eta_target_e + bc%east%tidal_fnodal(nc)*bc%east%tidal_amp(nc)* &
                              tidal_cos(bc%east%tidal_omega(nc)*t_now + bc%east%tidal_arg(nc) &
                                        - bc%east%tidal_phase(nc))
            else
               eta_target_e = eta_target_e + bc%east%tidal_amp(nc)* &
                              tidal_cos(bc%east%tidal_omega(nc)*t_now + bc%east%tidal_phase(nc))
            end if
         end do
         do nc = 1, bc%south%n_tidal_constituents
            if (use_nodal_bc) then
               eta_target_s = eta_target_s + bc%south%tidal_fnodal(nc)*bc%south%tidal_amp(nc)* &
                              tidal_cos(bc%south%tidal_omega(nc)*t_now + bc%south%tidal_arg(nc) &
                                        - bc%south%tidal_phase(nc))
            else
               eta_target_s = eta_target_s + bc%south%tidal_amp(nc)* &
                              tidal_cos(bc%south%tidal_omega(nc)*t_now + bc%south%tidal_phase(nc))
            end if
         end do
         do nc = 1, bc%north%n_tidal_constituents
            if (use_nodal_bc) then
               eta_target_n = eta_target_n + bc%north%tidal_fnodal(nc)*bc%north%tidal_amp(nc)* &
                              tidal_cos(bc%north%tidal_omega(nc)*t_now + bc%north%tidal_arg(nc) &
                                        - bc%north%tidal_phase(nc))
            else
               eta_target_n = eta_target_n + bc%north%tidal_amp(nc)* &
                              tidal_cos(bc%north%tidal_omega(nc)*t_now + bc%north%tidal_phase(nc))
            end if
         end do

         ! Chapman target — Sommerfeld-style radiation update from
         ! the persistent edge-mean η to the current interior η, at
         ! the gravity-wave phase speed.  Edge-uniform scalar form
         ! for v1 (per-cell adaptive Orlanski is a follow-on).
         !
         !     eta_target = eta_old + α · (eta_int_mean − eta_old)
         !     α = c · n_steps · dt_inner / dx  where c = √(g·H_ref)
         !
         ! α is clamped to [0, 1]; α = 1 ⇒ wall fully tracks interior
         ! (perfect outflow), α = 0 ⇒ wall holds eta_old (closed-ish).
         if (bc_w == OBC_CHAPMAN .or. bc_e == OBC_CHAPMAN .or. &
             bc_s == OBC_CHAPMAN .or. bc_n == OBC_CHAPMAN) then
            if (bc%chapman_corner_ready) then
               h_corner = bc%chapman_h_corner
               idx_corner = bc%chapman_idx_corner
            else
               ! Direct kernel callers (unit tests) that never ran engine
               ! setup: the tile's own corner (== the global one on 1 rank).
               h_corner = bt_H_ref(grid%nghost + 1, grid%nghost + 1)
               idx_corner = idx_cu(grid%nghost + 1, grid%nghost + 1)
            end if
            chapman_alpha = min(1.0_wp, &
                                sqrt(G*max(h_corner, 1.0e-6_wp))* &
                                real(n_steps, wp)*dt_inner*idx_corner)
            call ocean_halo_global_extent(gi0, gj0, gnx, gny)
            if (gnx <= 0 .or. gny <= 0) then
               ! Halo module not initialised (direct kernel callers).
               gi0 = 1
               gj0 = 1
               gnx = grid%nx_phys
               gny = grid%ny_phys
            end if
            call chapman_workspace_ensure(max(gnx, gny))
            if (bc_w == OBC_CHAPMAN) then
               do concurrent(jg=1:gny) local(jl)
                  jl = jg - gj0 + 1
                  if (has_w .and. jl >= 1 .and. jl <= nyp_k) then
                     ch_lbuf(jg) = bt_eta(i_w_int, ng_k + jl)
                  else
                     ch_lbuf(jg) = 0.0_wp
                  end if
               end do
               call chapman_edge_mean(gny, eta_int_mean_w)
               eta_target_w = bc%eta_old_chapman_w + &
                              chapman_alpha*(eta_int_mean_w - bc%eta_old_chapman_w)
            end if
            if (bc_e == OBC_CHAPMAN) then
               do concurrent(jg=1:gny) local(jl)
                  jl = jg - gj0 + 1
                  if (has_e .and. jl >= 1 .and. jl <= nyp_k) then
                     ch_lbuf(jg) = bt_eta(i_e_int, ng_k + jl)
                  else
                     ch_lbuf(jg) = 0.0_wp
                  end if
               end do
               call chapman_edge_mean(gny, eta_int_mean_e)
               eta_target_e = bc%eta_old_chapman_e + &
                              chapman_alpha*(eta_int_mean_e - bc%eta_old_chapman_e)
            end if
            if (bc_s == OBC_CHAPMAN) then
               do concurrent(jg=1:gnx) local(jl)
                  jl = jg - gi0 + 1
                  if (has_s .and. jl >= 1 .and. jl <= nxp_k) then
                     ch_lbuf(jg) = bt_eta(ng_k + jl, j_s_int)
                  else
                     ch_lbuf(jg) = 0.0_wp
                  end if
               end do
               call chapman_edge_mean(gnx, eta_int_mean_s)
               eta_target_s = bc%eta_old_chapman_s + &
                              chapman_alpha*(eta_int_mean_s - bc%eta_old_chapman_s)
            end if
            if (bc_n == OBC_CHAPMAN) then
               do concurrent(jg=1:gnx) local(jl)
                  jl = jg - gi0 + 1
                  if (has_n .and. jl >= 1 .and. jl <= nxp_k) then
                     ch_lbuf(jg) = bt_eta(ng_k + jl, j_n_int)
                  else
                     ch_lbuf(jg) = 0.0_wp
                  end if
               end do
               call chapman_edge_mean(gnx, eta_int_mean_n)
               eta_target_n = bc%eta_old_chapman_n + &
                              chapman_alpha*(eta_int_mean_n - bc%eta_old_chapman_n)
            end if
         end if
      end if

      ! Physical-edge insets (see the ins_* declaration comment).  Needs the
      ! cached has_* / per_* / do_fold flags, so computed after the bc block.
      ! Seams (has_* = .false.), periodic edges (the local wrap OR, on a
      ! decomposed axis, the MPI exchange owns the band — `has_*` is .true.
      ! at the domain's periodic edge, so the TAG decides, not `per_*`,
      ! which is .false. there once the axis is decomposed), and the
      ! tripolar fold keep inset 0 — full wide march.
      ins_w = 0
      ins_e = 0
      ins_s = 0
      ins_n = 0
      if (marchin) then
         if (has_w .and. .not. per_x_tag) ins_w = bt_halo
         if (has_e .and. .not. per_x_tag) ins_e = bt_halo
         if (has_s .and. .not. per_y_tag) ins_s = bt_halo
         if (has_n .and. .not. (per_y_tag .or. do_fold)) ins_n = bt_halo
      end if
      ilo_c = 1 + ins_w
      ihi_c = nx - ins_e
      jlo_c = 1 + ins_s
      jhi_c = ny - ins_n

      ! Wall-BC fusion.  Per edge: 0 = nothing to do, 1 = hard zero (the select
      ! `case default`), 2 = clamped constant, 3 = needs the stand-alone sweep
      ! (Flather / tidal / Chapman read neighbours written by the same pass).
      mode_w = bc_fuse_mode(bc_w, has_w, .false.)
      mode_e = bc_fuse_mode(bc_e, has_e, .false.)
      mode_s = bc_fuse_mode(bc_s, has_s, .false.)
      mode_n = bc_fuse_mode(bc_n, has_n, .true.)
      ! u: the outer-edge column zeros move ahead of Pass 2b (which neither reads
      ! nor writes columns 1 and nx + 1); needs the un-marched array edge.
      fuse_u = ilo_c == 1 .and. ihi_c == nx .and. mode_w < 3 .and. mode_e < 3
      ! v: the outer v rows (1, ny + 1) are zeroed in the sum sweep.  With
      ! jlo_c = 1, jhi_c = ny (required here) Pass 2b's v_at_u reads rows 2..ny
      ! only, and Pass 2c neither reads nor writes them, so the zero could move
      ! ahead of 2b; it stays at the sum sweep (the first reader of the rows, via
      ! vbt_sum) so the eta-swap sweep's BEBT stash sees the unzeroed value.  Any
      ! wrap or fold between Pass 2c and the sum would copy the unzeroed rows.
      fuse_v = jlo_c == 1 .and. jhi_c == ny .and. mode_s < 3 .and. mode_n < 3 .and. &
               .not. per_x .and. .not. per_y .and. .not. do_fold
      uzw = fuse_u .and. mode_w == 1
      uze = fuse_u .and. mode_e == 1
      ucw = fuse_u .and. mode_w == 2
      uce = fuse_u .and. mode_e == 2
      vzs = fuse_v .and. mode_s == 1
      vzn = fuse_v .and. mode_n == 1
      vcs = fuse_v .and. mode_s == 2
      vcn = fuse_v .and. mode_n == 2

      ! One structured data region around the setup kernels, the `do n = 1, n_steps` substep loop
      ! and the end-of-loop time-mean pass, so the promoted explicit-shape dummies resolve PRESENT
      ! once per call rather than per `!$acc kernels` launch (the dominant scaling cost). Only
      ! always-mapped promoted arrays are listed; the lazily mapped wetdry / BTCL / upstream-h
      ! components and `eta_forcing` keep implicit handling, since a blanket `default(present)`
      ! would fault the default configuration.
      !$acc data present(force_u, force_v, bt_eta, bt_H_ref, bt_eta_new, &
      !$acc              bt_ke_centre, eta_sum, bt_eta_end, bt_ubt, bt_ubt_prev, &
      !$acc              bt_rem_u, ubt_sum, uhbt_sum, bt_uhbt, bt_ubt_end, &
      !$acc              bt_vbt, bt_vbt_prev, bt_rem_v, vbt_sum, vhbt_sum, &
      !$acc              bt_vhbt, bt_vbt_end, bt_zeta_corner, f_corner, &
      !$acc              area_cu, area_cv, dx_cu, dx_cv, dy_cu, dy_cv, &
      !$acc              iarea_bu, iarea_t, idx_cu, idy_cv)
      !$acc kernels async(1)
      do concurrent(j=1:ny, i=1:nx)
         eta_sum(i, j) = 0.0_wp
      end do
      do concurrent(j=1:ny, i=1:nx + 1)
         ubt_sum(i, j) = 0.0_wp
         uhbt_sum(i, j) = 0.0_wp
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         vbt_sum(i, j) = 0.0_wp
         vhbt_sum(i, j) = 0.0_wp
      end do
      !$acc end kernels

      ! Rigid sea ice: the dynamic surface-pressure coefficient of this solve (its stability cap uses
      ! this solve's dt_inner and bebt).  `barotropic_rigid_ice_set_mass` filled the mass this outer step.
      rig_on = bt_work%rigid_ice
      if (rig_on) then
         if (marchin) error stop "barotropic_substep_nonlinear: rigid_ice with bt_halo > 0 (refused at configure)"
         if (.not. allocated(rig_mass)) error stop "barotropic_substep_nonlinear: rigid_ice mass not set"
         if (size(rig_mass, 1) /= nx .or. size(rig_mass, 2) /= ny) then
            error stop "barotropic_substep_nonlinear: rigid_ice mass has the wrong extent"
         end if
         !$acc wait(1)
         call barotropic_rigid_ice_coef_impl(nx, ny, dt_inner, G, bebt, bt_work%rigid_mass0, bt_work%rigid_kv_rho, &
                                             bt_work%rigid_length, bt_work%rigid_const, rig_mass, bt_H_ref, dy_cu, &
                                             dx_cv, idx_cu, idy_cv, iarea_t, f_corner, rig_c)
      else if (.not. allocated(rig_c)) then
         call rigid_workspace_ensure(1, 1)
      end if
      do n = 1, n_steps
         ! Drained by the !$acc wait(1) after the n_steps loop; the `bsn_*_impl`
         ! calls launch on the same async(1) queue.  Explicit present() on the always-mapped promoted arrays drops the
         ! per-launch copy-fallback pre-check (the lazily-mapped bt_work
         ! components / optional eta_forcing keep implicit present_or_copyin).
         ! The rigid-ice pressure is `rig_c (eta_pred - eta)` with MOM6's predictor: the forward
         ! change under the UNPROJECTED u^n, v^n (centred face depth, MOM6's `Datu ubt` form).
         ! The projected change Pass 1 makes, from `(1 + bebt) u^n - bebt u^(n-1)`, is not
         ! stable at MOM6's cap `cdyn (1 - dtbt^2 S)/(dtbt^2 D)`. Near the local CFL limit it
         ! grows the 2-dx mode for any `bebt > 0`. At `bebt = 0` the two forms are equal.
         if (rig_on) call bsn_rig_eo_impl(nx, ny, dt_inner, bt_H_ref, bt_eta, bt_ubt, bt_vbt, dy_cu, &
                                          dx_cv, iarea_t, rig_eo)
         if (wd_on) then
            ! ---- Pass 1w (wet/dry): positive-definite upwind flux form ----
            ! Replaces the centred Pass 1 when `[ocean.wetdry] enable` (docs/ocean_wetdry_plan.md
            ! §3). Four sweeps on one async queue: 1w-a provisional upwind fluxes (total depth, plus
            ! the FROUDE_CAP thin-face velocity guard); 1w-b per-cell outflow limiter theta = min(1,
            ! avail/outflow); 1w-c scale each face by min(theta_L, theta_R) and accumulate the
            ! LIMITED transport into uhbt_sum/vhbt_sum; 1w-d divergence to eta_new, hysteresis
            ! wet-mask update, KE and zeta fills. The limiter guarantees D >= 0 each substep;
            ! pure-inflow (rewetting) cells keep theta = 1.
            call bsn_pass1w_impl(nx, ny, bebt, G, wd_dry_k, wd_rewet_k, dt_inner, bt_ubt, bt_ubt_prev, &
                                 bt_vbt, bt_vbt_prev, bt_H_ref, bt_eta, dy_cu, dx_cv, dy_cv, dx_cu, &
                                 iarea_t, iarea_bu, area_cu, area_cv, bt_work%wd_flux_x, &
                                 bt_work%wd_flux_y, bt_work%wd_theta, bt_work%wd_wet_dyn, uhbt_sum, &
                                 vhbt_sum, bt_eta_new, bt_ke_centre, bt_zeta_corner)
         else
            ! ---- Pass 1: eta update with (H_ref + eta) face thickness ----
            ! Each cell owns its east (i+1) and north (j+1) faces for the transport accumulator, so
            ! per-face sums are race-free. West/south wall faces (index 1) stay zero from init
            ! (closed walls). Face velocity is the MOM6 BEBT projection `ubt_trans = (1 +
            ! bebt)·ubt^n - bebt·ubt^{n-1}`, a forward-time extrapolation; at bebt = 0 (pure FB;
            ! MOM6 default 0.1) it collapses to ubt^n and is bit-identical to the pre-knob FBE
            ! scheme (see `bt_work%bebt`). The two Pass-1 copies differ ONLY in the flux-bounded
            ! (BT_cont) branch; keep both bodies identical. The find_uhbt/find_vhbt calls in a body
            ! stop nvfortran collapsing the (j, i) nest (about 20 % occupancy, 3x device time).
            if (.not. use_bct_k) then
               ! `h_face_up_x/y` exist only with `use_uph_k`; otherwise the same-shape
               ! `dy_cu`/`dx_cv` stand in (the impl reads them only under `use_uph_k`).
               if (use_uph_k) then
                  call bsn_pass1_impl(nx, ny, ilo_c, ihi_c, jlo_c, jhi_c, bebt, dt_inner, use_bct_k, &
                                      use_uph_k, bt_H_ref, bt_eta, bt_ubt, bt_ubt_prev, bt_vbt, &
                                      bt_vbt_prev, bt_work%h_face_up_x, bt_work%h_face_up_y, dy_cu, &
                                      dx_cv, dy_cv, dx_cu, iarea_t, iarea_bu, area_cu, area_cv, &
                                      bt_eta_new, uhbt_sum, vhbt_sum, bt_ke_centre, bt_zeta_corner)
               else
                  call bsn_pass1_impl(nx, ny, ilo_c, ihi_c, jlo_c, jhi_c, bebt, dt_inner, use_bct_k, &
                                      use_uph_k, bt_H_ref, bt_eta, bt_ubt, bt_ubt_prev, bt_vbt, &
                                      bt_vbt_prev, dy_cu, dx_cv, dy_cu, &
                                      dx_cv, dy_cv, dx_cu, iarea_t, iarea_bu, area_cu, area_cv, &
                                      bt_eta_new, uhbt_sum, vhbt_sum, bt_ke_centre, bt_zeta_corner)
               end if
            else if (use_uph_k) then
               call bsn_pass1_bct_impl(nx, ny, ilo_c, ihi_c, jlo_c, jhi_c, bebt, dt_inner, use_bct_k, &
                                       use_uph_k, bt_H_ref, bt_eta, bt_ubt, bt_ubt_prev, bt_vbt, &
                                       bt_vbt_prev, bt_work%h_face_up_x, bt_work%h_face_up_y, dy_cu, &
                                       dx_cv, dy_cv, dx_cu, iarea_t, iarea_bu, area_cu, area_cv, &
                                       bt_eta_new, uhbt_sum, vhbt_sum, bt_ke_centre, bt_zeta_corner, &
                                       bt_work%BTCL_u, bt_work%BTCL_v)
            else
               call bsn_pass1_bct_impl(nx, ny, ilo_c, ihi_c, jlo_c, jhi_c, bebt, dt_inner, use_bct_k, &
                                       use_uph_k, bt_H_ref, bt_eta, bt_ubt, bt_ubt_prev, bt_vbt, &
                                       bt_vbt_prev, dy_cu, dx_cv, dy_cu, &
                                       dx_cv, dy_cv, dx_cu, iarea_t, iarea_bu, area_cu, area_cv, &
                                       bt_eta_new, uhbt_sum, vhbt_sum, bt_ke_centre, bt_zeta_corner, &
                                       bt_work%BTCL_u, bt_work%BTCL_v)
            end if
         end if
         !$acc kernels async(1) &
         !$acc   present(force_u, force_v, bt_eta, bt_H_ref, bt_eta_new, &
         !$acc           bt_ke_centre, eta_sum, bt_eta_end, bt_ubt, bt_ubt_prev, &
         !$acc           bt_rem_u, ubt_sum, uhbt_sum, bt_uhbt, bt_ubt_end, &
         !$acc           bt_vbt, bt_vbt_prev, bt_rem_v, vbt_sum, vhbt_sum, &
         !$acc           bt_vhbt, bt_vbt_end, bt_zeta_corner, f_corner, &
         !$acc           area_cu, area_cv, dx_cu, dx_cv, dy_cu, dy_cv, &
         !$acc           iarea_bu, iarea_t, idx_cu, idy_cv)
         ! η-swap + ζ wall closure — one barrier sweep over the corner
         ! grid. Both must finish before Pass 2b reads η/ζ neighbours, and
         ! they write disjoint arrays (η centres vs ζ corner ring), so the
         ! merge is bit-identical. Guards reproduce the old per-loop index
         ! sets; the interior ζ written in Pass 1 is untouched here.
         do concurrent(j=1:ny + 1, i=1:nx + 1)
            if (i <= nx .and. j <= ny) bt_eta(i, j) = bt_eta_new(i, j)
            ! BEBT stash of the outer edge faces that Pass 2b (i = 2:nx) / 2c
            ! (j = 2:ny) do not sweep; ubt / vbt are untouched until then.
            if (bebt > 0.0_wp) then
               if (j <= ny .and. (i == 1 .or. i == nx + 1)) bt_ubt_prev(i, j) = bt_ubt(i, j)
               if (i <= nx .and. (j == 1 .or. j == ny + 1)) bt_vbt_prev(i, j) = bt_vbt(i, j)
            end if
            ! Fused wall BC (u): outer-edge face columns zero (the stand-alone BC sweep's
            ! first statements); nothing before Pass 2b reads them after this point.
            ! Edge selected by an in-loop compound guard (cf. CLAUDE.md, "Exclude an array
            ! edge by LOOP RANGE"): checked bitwise, ghost ring included, base vs this
            ! on nvfortran 26.5 CPU (-O2) with nx + 1 and ny + 1 multiples of 8 (31x23,
            ! 15x15, 63x31), closed walls, bebt = 0.1: no difference (the stash and both
            ! zeros take the right branch at i = nx + 1 / j = ny + 1).
            if (fuse_u .and. j <= ny .and. (i == 1 .or. i == nx + 1)) bt_ubt(i, j) = 0.0_wp
            ! Zeta is zero on the outer ring and at physical walls (free slip), so (zeta+f)·v
            ! reduces to f·v. Zeta is zeroed on the boundary corner line for all non-PERIODIC tags
            ! (OPEN, WALL, TIDAL, CLAMPED, CHAPMAN, ...): ghost velocities there evolve under
            ! unphysical array-edge dynamics and would inject noise. PERIODIC keeps its computed
            ! value so Coriolis crosses the seam. KE at the first ghost cell feeds ke_grad only at
            ! non-WALL faces, which Flather overwrites after Pass 2b/2c, so no change is needed
            ! (design §3). The array outer ring lies outside the ghost band (always land,
            ! decomposition-invariant). Under march-in the EFFECTIVE ring (normal-array edge) is
            ! clamped at physical edges; ilo_c/ihi_c reduce to 1/nx at bt_halo = 0.
            if (i == ilo_c .or. i == ihi_c + 1) bt_zeta_corner(i, j) = 0.0_wp
            if (j == jlo_c .or. j == jhi_c + 1) bt_zeta_corner(i, j) = 0.0_wp
            ! Physical-wall corner-zeta closure: gate on has_* so an MPI
            ! seam face is left for the halo to correct (bit-identical at
            ! has_*=.true. / single-rank; no-op at seam with has_*=.false.).
            if (bc_w /= OBC_PERIODIC .and. has_w .and. i == ng_k + 1) bt_zeta_corner(i, j) = 0.0_wp
            if (bc_e /= OBC_PERIODIC .and. has_e .and. i == ng_k + nxp_k + 1) bt_zeta_corner(i, j) = 0.0_wp
            if (bc_s /= OBC_PERIODIC .and. has_s .and. j == ng_k + 1) bt_zeta_corner(i, j) = 0.0_wp
            ! The tripolar fold line is a seam (interior corners), not a wall.
            if (bc_n /= OBC_PERIODIC .and. bc_n /= OBC_TRIPOLAR_FOLD .and. has_n .and. &
                j == ng_k + nyp_k + 1) bt_zeta_corner(i, j) = 0.0_wp
         end do
         ! Periodic η ghost-wrap (design §1.5 step 3).  Required before
         ! Pass 2b because the u-update at the west wall face reads
         ! bt_eta(nghost, j) — a ghost whose Pass-1 update used the
         ! zeroed array-edge fluxes and thus holds garbage without this wrap.
         ! Inline DC (not a subroutine call) to stay inside async(1).
         ! Two sequential passes (x first, then y): a fused loop races at
         ! the doubly-periodic corner ghosts — the y-branch reads x-ghost
         ! columns that other iterations' x-branch is writing.  The y-pass
         ! reading the already-x-wrapped columns is also what makes the
         ! corner ghosts correct (same convention as rdb_ocean_periodic).
         if (per_x) then
            do concurrent(j=1:ny, i=1:nx)
               if (i <= ng_k) then
                  bt_eta(i, j) = bt_eta(i + nxp_k, j)
               end if
               if (i > nxp_k + ng_k) then
                  bt_eta(i, j) = bt_eta(i - nxp_k, j)
               end if
            end do
         end if
         if (per_y) then
            do concurrent(j=1:ny, i=1:nx)
               if (j <= ng_k) then
                  bt_eta(i, j) = bt_eta(i, j + nyp_k)
               end if
               if (j > nyp_k + ng_k) then
                  bt_eta(i, j) = bt_eta(i, j - nyp_k)
               end if
            end do
         end if
         ! Tripolar north-fold of η (centre, copy): runs AFTER the periodic-x
         ! η wrap (Appendix A: fold reads cyclically-wrapped corner columns).
         ! Fills the north halo rows from the reflected interior; the on-line
         ! T row is strictly below the seam (pure halo image), so no on-row op.
         ! px > 1 (`dist_fold`): deferred to the `bt_mid` exchange after
         ! Pass 2b — Pass 2b reads η only on its own row (d_eta = η(i,j) −
         ! η(i−1,j)), so no owned value depends on an η north ghost before
         ! then; Pass 2c's fold-row v update is the first reader.
         if (do_fold .and. .not. dist_fold) then
            do concurrent(j=nf_jlo_c:ny, i=1:nx)
               bt_eta(i, j) = bt_eta(nf_isum - i, nf_jsum_c - j)
            end do
         end if

         ! Open-edge eta ghost fill: zero-gradient extrapolation from the first interior cell, the
         ! analogue of the periodic wrap above (otherwise the ghost evolves under Pass-1's zeroed
         ! array-edge fluxes). Unfilled, the eta corner ghost feeds the barotropic correction
         ! (target_h = H_ref + bt_eta_end) and blows up h_layer there. x-pass over the full j
         ! extent, then the y-pass; must precede Pass 2b. WALL/PERIODIC are no-ops. An MPI seam
         ! (`has_*` false) holds the neighbour's interior, filled by the halo exchange; a
         ! zero-gradient copy there made decomposed OBC runs diverge.
         if (has_w .and. (bc_w == OBC_OPEN .or. bc_w == OBC_TIDAL .or. &
                          bc_w == OBC_CHAPMAN .or. bc_w == OBC_CLAMPED)) then
            do concurrent(j=1:ny, i=1:ng_k)
               bt_eta(i, j) = bt_eta(i_w_int, j)
            end do
         end if
         if (has_e .and. (bc_e == OBC_OPEN .or. bc_e == OBC_TIDAL .or. &
                          bc_e == OBC_CHAPMAN .or. bc_e == OBC_CLAMPED)) then
            do concurrent(j=1:ny, i=i_e_int + 1:nx)
               bt_eta(i, j) = bt_eta(i_e_int, j)
            end do
         end if
         ! y-pass: south / north ghost rows over the FULL i extent (x-ghost columns included), at
         ! every x tag. It runs after the periodic-x wrap, so a periodic x-ghost corner is
         ! overwritten from its own first interior row (the value every layout must agree on).
         ! Excluding those corners left Pass-1 garbage there, which differed by decomposition. A
         ! wall x-edge ghost is still overwritten.
         if (has_s .and. (bc_s == OBC_OPEN .or. bc_s == OBC_TIDAL .or. &
                          bc_s == OBC_CHAPMAN .or. bc_s == OBC_CLAMPED)) then
            do concurrent(j=1:ng_k, i=1:nx)
               bt_eta(i, j) = bt_eta(i, j_s_int)
            end do
         end if
         if (has_n .and. (bc_n == OBC_OPEN .or. bc_n == OBC_TIDAL .or. &
                          bc_n == OBC_CHAPMAN .or. bc_n == OBC_CLAMPED)) then
            do concurrent(j=j_n_int + 1:ny, i=1:nx)
               bt_eta(i, j) = bt_eta(i, j_n_int)
            end do
         end if

         ! BEBT projection prep (the `ubt^n` / `vbt^n` stash that the next
         ! substep's Pass 1 extrapolates from) is folded into the sweeps that
         ! overwrite them: Pass 2b / 2c copy their own face before updating it
         ! (own-cell read then write: no neighbour reads), the outer edge faces
         ! neither sweep owns are stashed in the eta-swap sweep above.  Skipped at
         ! `bebt = 0`.  Same values as the old stand-alone copies, two launches fewer.
         ! ---- Pass 2b: u_bt update at interior east faces ----
         ! `wd_*` exist only with `wd_on`, `eta_forcing` only with `tide_on`; otherwise
         ! same-shape arrays the impl never reads (or writes) under the false flag stand in.
         !$acc end kernels
         ! The second velocity component reads the first one just updated, so the order is a
         ! choice (`first_direction`, `alternate_direction`; MOM6 `v_first`).
         v_lead = bt_work%y_first .neqv. (bt_work%alternate_direction .and. mod(n, 2) == 0)
         do isweep = 1, 2
            if ((isweep == 1) .neqv. v_lead) then
               if (wd_on .and. tide_on) then
                  call bsn_pass2b_impl(nx, ny, jlo_c, jhi_c, i_w_face, i_e_face, bebt, w_nl, G, dt_inner, &
                                       tide_on, wd_on, wd_dry_k, uzw, uze, ucw, uce, clamped_u_w, clamped_u_e, &
                                       bt_ubt, bt_ubt_prev, bt_vbt, bt_zeta_corner, f_corner, bt_ke_centre, &
                                       idx_cu, bt_eta, eta_forcing, bt_rem_u, force_u, bt_H_ref, &
                                       bt_work%wd_wet_dyn, bt_work%wd_open_u, &
                                       rig_on, size(rig_c, 1), size(rig_c, 2), rig_c, rig_eo)
               else if (wd_on) then
                  call bsn_pass2b_impl(nx, ny, jlo_c, jhi_c, i_w_face, i_e_face, bebt, w_nl, G, dt_inner, &
                                       tide_on, wd_on, wd_dry_k, uzw, uze, ucw, uce, clamped_u_w, clamped_u_e, &
                                       bt_ubt, bt_ubt_prev, bt_vbt, bt_zeta_corner, f_corner, bt_ke_centre, &
                                       idx_cu, bt_eta, bt_H_ref, bt_rem_u, force_u, bt_H_ref, &
                                       bt_work%wd_wet_dyn, bt_work%wd_open_u, &
                                       rig_on, size(rig_c, 1), size(rig_c, 2), rig_c, rig_eo)
               else if (tide_on) then
                  call bsn_pass2b_impl(nx, ny, jlo_c, jhi_c, i_w_face, i_e_face, bebt, w_nl, G, dt_inner, &
                                       tide_on, wd_on, wd_dry_k, uzw, uze, ucw, uce, clamped_u_w, clamped_u_e, &
                                       bt_ubt, bt_ubt_prev, bt_vbt, bt_zeta_corner, f_corner, bt_ke_centre, &
                                       idx_cu, bt_eta, eta_forcing, bt_rem_u, force_u, bt_H_ref, &
                                       bt_H_ref, uhbt_sum, &
                                       rig_on, size(rig_c, 1), size(rig_c, 2), rig_c, rig_eo)
               else
                  call bsn_pass2b_impl(nx, ny, jlo_c, jhi_c, i_w_face, i_e_face, bebt, w_nl, G, dt_inner, &
                                       tide_on, wd_on, wd_dry_k, uzw, uze, ucw, uce, clamped_u_w, clamped_u_e, &
                                       bt_ubt, bt_ubt_prev, bt_vbt, bt_zeta_corner, f_corner, bt_ke_centre, &
                                       idx_cu, bt_eta, bt_H_ref, bt_rem_u, force_u, bt_H_ref, &
                                       bt_H_ref, uhbt_sum, &
                                       rig_on, size(rig_c, 1), size(rig_c, 2), rig_c, rig_eo)
               end if
               !$acc kernels async(1) &
               !$acc   present(force_u, force_v, bt_eta, bt_H_ref, bt_eta_new, &
               !$acc           bt_ke_centre, eta_sum, bt_eta_end, bt_ubt, bt_ubt_prev, &
               !$acc           bt_rem_u, ubt_sum, uhbt_sum, bt_uhbt, bt_ubt_end, &
               !$acc           bt_vbt, bt_vbt_prev, bt_rem_v, vbt_sum, vhbt_sum, &
               !$acc           bt_vhbt, bt_vbt_end, bt_zeta_corner, f_corner, &
               !$acc           area_cu, area_cv, dx_cu, dx_cv, dy_cu, dy_cv, &
               !$acc           iarea_bu, iarea_t, idx_cu, idy_cv)
               ! BC dispatch for west and east u-faces. has_w/has_e wrap the whole select-case: at an MPI
               ! seam (has_*=.false.) no physical-BC treatment fires, since OPEN/TIDAL/CLAMPED/CHAPMAN
               ! would impose global-domain values on an interior seam face (the halo exchange corrects
               ! it). Guards stay inside the do concurrent to keep the async(1) region. Array outer-ring
               ! zeros (i=1, i=nx+1) stay UNGATED.
               if (.not. fuse_u) then
                  do concurrent(j=1:ny) &
                     local(D_int_w, Cg_w, cfl_w, u_inlet_w, ssh_in_w, &
                           D_int_e, Cg_e, cfl_e, u_inlet_e, ssh_in_e)
                     ! Effective array-edge face zeros (ilo_c = 1, ihi_c + 1 = nx + 1
                     ! at bt_halo = 0 — bit-identical).  Under march-in these land on
                     ! the NORMAL array-edge faces at physical edges, exactly where v1
                     ! zeroes them.
                     bt_ubt(ilo_c, j) = 0.0_wp
                     bt_ubt(ihi_c + 1, j) = 0.0_wp
                     ! Physical-wall closure, dispatched on the bc tag. OBC_WALL (default) hard-zeroes;
                     ! OBC_OPEN applies Flather radiation with eta_ext = 0 (Flather 1976,
                     ! half-characteristic):
                     !   u_b = 0.5·[(u_inlet + u_ext) + (Cg/D_int)·(ssh_in - eta_target)], cfl =
                     !     dt_inner·Cg/dx, Cg = sqrt(G·D_int).
                     ! Outward normal: west = -x (legacy `u = -sqrt(G/D)·(eta-eta_tgt)`), east = +x. The
                     ! legacy form doubles the response and stays the default because changing it alters
                     ! results. OBC_PERIODIC keeps the Pass-2b values and wraps ghost faces below.
                     if (has_w) then
                        if (bc_w == OBC_OPEN) then
                           if (use_ff) then
                              D_int_w = max(bt_H_ref(i_w_int, j) + bt_eta(i_w_int, j), 1.0e-6_wp)
                              Cg_w = sqrt(G*D_int_w)
                              cfl_w = min(dt_inner*Cg_w*idx_cu(i_w_face, j), 1.0_wp)
                              u_inlet_w = cfl_w*bt_ubt(i_w_int + 1, j) + &
                                          (1.0_wp - cfl_w)*bt_ubt(i_w_face, j)
                              ssh_in_w = bt_eta(i_w_int, j) + &
                                         (0.5_wp - cfl_w)*(bt_eta(i_w_int, j) - &
                                                           bt_eta(i_w_int + 1, j))
                              bt_ubt(i_w_face, j) = 0.5_wp*( &
                                                    (u_inlet_w + ext_u_w) - (Cg_w/D_int_w)*ssh_in_w)
                           else
                              bt_ubt(i_w_face, j) = &
                                 -sqrt(G/max(bt_H_ref(i_w_int, j) + bt_eta(i_w_int, j), 1.0e-6_wp))* &
                                 bt_eta(i_w_int, j)
                           end if
                        else if (bc_w == OBC_TIDAL .or. bc_w == OBC_CHAPMAN) then
                           if (use_ff) then
                              D_int_w = max(bt_H_ref(i_w_int, j) + bt_eta(i_w_int, j), 1.0e-6_wp)
                              Cg_w = sqrt(G*D_int_w)
                              cfl_w = min(dt_inner*Cg_w*idx_cu(i_w_face, j), 1.0_wp)
                              u_inlet_w = cfl_w*bt_ubt(i_w_int + 1, j) + &
                                          (1.0_wp - cfl_w)*bt_ubt(i_w_face, j)
                              ssh_in_w = bt_eta(i_w_int, j) + &
                                         (0.5_wp - cfl_w)*(bt_eta(i_w_int, j) - &
                                                           bt_eta(i_w_int + 1, j))
                              bt_ubt(i_w_face, j) = 0.5_wp*( &
                                                    (u_inlet_w + ext_u_w) - (Cg_w/D_int_w)*(ssh_in_w - eta_target_w))
                           else
                              bt_ubt(i_w_face, j) = &
                                 -sqrt(G/max(bt_H_ref(i_w_int, j) + bt_eta(i_w_int, j), 1.0e-6_wp))* &
                                 (bt_eta(i_w_int, j) - eta_target_w)
                           end if
                        else if (bc_w == OBC_CLAMPED) then
                           bt_ubt(i_w_face, j) = clamped_u_w
                        else if (bc_w == OBC_PERIODIC) then
                           ! Leave the computed value — it will be overwritten by the
                           ! ghost wrap below; kept here to not write zero over it.
                        else
                           bt_ubt(i_w_face, j) = 0.0_wp
                        end if
                     end if
                     if (has_e) then
                        if (bc_e == OBC_OPEN) then
                           if (use_ff) then
                              D_int_e = max(bt_H_ref(i_e_int, j) + bt_eta(i_e_int, j), 1.0e-6_wp)
                              Cg_e = sqrt(G*D_int_e)
                              cfl_e = min(dt_inner*Cg_e*idx_cu(i_e_face, j), 1.0_wp)
                              u_inlet_e = cfl_e*bt_ubt(i_e_int, j) + &
                                          (1.0_wp - cfl_e)*bt_ubt(i_e_face, j)
                              ssh_in_e = bt_eta(i_e_int, j) + &
                                         (0.5_wp - cfl_e)*(bt_eta(i_e_int, j) - &
                                                           bt_eta(i_e_int - 1, j))
                              bt_ubt(i_e_face, j) = 0.5_wp*( &
                                                    (u_inlet_e + ext_u_e) + (Cg_e/D_int_e)*ssh_in_e)
                           else
                              bt_ubt(i_e_face, j) = &
                                 +sqrt(G/max(bt_H_ref(i_e_int, j) + bt_eta(i_e_int, j), 1.0e-6_wp))* &
                                 bt_eta(i_e_int, j)
                           end if
                        else if (bc_e == OBC_TIDAL .or. bc_e == OBC_CHAPMAN) then
                           if (use_ff) then
                              D_int_e = max(bt_H_ref(i_e_int, j) + bt_eta(i_e_int, j), 1.0e-6_wp)
                              Cg_e = sqrt(G*D_int_e)
                              cfl_e = min(dt_inner*Cg_e*idx_cu(i_e_face, j), 1.0_wp)
                              u_inlet_e = cfl_e*bt_ubt(i_e_int, j) + &
                                          (1.0_wp - cfl_e)*bt_ubt(i_e_face, j)
                              ssh_in_e = bt_eta(i_e_int, j) + &
                                         (0.5_wp - cfl_e)*(bt_eta(i_e_int, j) - &
                                                           bt_eta(i_e_int - 1, j))
                              bt_ubt(i_e_face, j) = 0.5_wp*( &
                                                    (u_inlet_e + ext_u_e) + (Cg_e/D_int_e)*(ssh_in_e - eta_target_e))
                           else
                              bt_ubt(i_e_face, j) = &
                                 +sqrt(G/max(bt_H_ref(i_e_int, j) + bt_eta(i_e_int, j), 1.0e-6_wp))* &
                                 (bt_eta(i_e_int, j) - eta_target_e)
                           end if
                        else if (bc_e == OBC_CLAMPED) then
                           bt_ubt(i_e_face, j) = clamped_u_e
                        else if (bc_e == OBC_PERIODIC) then
                           ! Leave the computed value.
                        else
                           bt_ubt(i_e_face, j) = 0.0_wp
                        end if
                     end if
                  end do
               end if
               ! Periodic u ghost-wrap + belt-and-braces seam copy (design §1.5 step 4).
               ! Inline DC inside async(1) — wraps ghost faces and ensures
               ! u(i_w_face) == u(i_e_face) bit-for-bit.  Generic in nghost: the
               ! g-loop covers all nghost ghost faces on each side (nghost is a
               ! loop-invariant scalar, legal inside the async region).
               if (per_x) then
                  do concurrent(j=1:ny, gw=1:ng_k)
                     ! West ghost faces i=1..nghost ← interior face i+nx_phys
                     bt_ubt(gw, j) = bt_ubt(gw + nxp_k, j)
                     ! East ghost faces i=nx_phys+nghost+2..nx+1 ← interior face i-nx_phys.
                     ! i_e_face = nghost+nx_phys+1, so the ghost faces beyond it are
                     ! i_e_face+1 .. i_e_face+nghost == nx+1.
                     bt_ubt(i_e_face + gw, j) = &
                        bt_ubt(i_e_face + gw - nxp_k, j)
                  end do
                  ! Belt-and-braces: enforce i_w == i_e seam identity.
                  do concurrent(j=1:ny)
                     bt_ubt(i_e_face, j) = bt_ubt(i_w_face, j)
                  end do
               end if
               ! Periodic-y wrap of the u GHOST ROWS.  ubt is centre-type in y
               ! (rows 1..nghost and ny_phys+nghost+1..ny are ghosts).  Without
               ! this, next substep's Pass-1 ζ at the y-seam corners reads ubt
               ! ghost rows that evolved under the zeroed array-edge ζ ring —
               ! the corruption creeps inward one row per substep and reaches
               ! the seam vorticity from substep nghost+2 onward.  Runs after
               ! the x-wrap so doubly-periodic corner faces read the already
               ! x-wrapped columns.
               if (per_y) then
                  do concurrent(gw=1:ng_k, i=1:nx + 1)
                     bt_ubt(i, gw) = bt_ubt(i, gw + nyp_k)
                     bt_ubt(i, nyp_k + ng_k + gw) = &
                        bt_ubt(i, ng_k + gw)
                  end do
               end if
               ! Tripolar north-fold of ubt (u-face Cu, NEGATE — true vector).
               ! u i-map is the symmetric f' = ni+2-f; reads the already periodic-x
               ! wrapped faces.  Halo rows only (u points lie strictly below the seam).
               if (do_fold .and. .not. dist_fold) then
                  do concurrent(j=nf_jlo_c:ny, i=1:nx + 1)
                     bt_ubt(i, j) = -bt_ubt(nf_isum + 1 - i, nf_jsum_c - j)
                  end do
               end if

               ! Mid-substep u seam exchange (D4 mirror of the periodic u ghost-wrap above). The substep
               ! is alternating forward-backward: Pass 2c's Coriolis u_at_v reads the u that Pass 2b just
               ! wrote, so the seam-adjacent u must carry the OWNER's post-2b values before 2c. Skipping
               ! it makes a uniform-T seamount on px=2 go unstable (NaN); flat-bottom or f=0 tests cannot
               ! catch it. Gated on a real decomposition; single-rank keeps the async(1) queue un-drained
               ! (bit-identical).
               !$acc end kernels
               if (ib_on) then
                  if (has_w .and. (bc_w == OBC_OPEN .or. bc_w == OBC_TIDAL)) then
                     call bsn_obc_ib_u_impl(nx, ny, i_w_face, i_w_int, i_w_int + 1, -1.0_wp, G, dt_inner, use_ff, &
                                            idx_cu, bt_H_ref, bt_eta, eta_forcing, bc%ib_ref, bt_ubt)
                  end if
                  if (has_e .and. (bc_e == OBC_OPEN .or. bc_e == OBC_TIDAL)) then
                     call bsn_obc_ib_u_impl(nx, ny, i_e_face, i_e_int, i_e_int - 1, 1.0_wp, G, dt_inner, use_ff, &
                                            idx_cu, bt_H_ref, bt_eta, eta_forcing, bc%ib_ref, bt_ubt)
                  end if
               end if
               ! The larger model beyond an open edge (`[ocean.obc_data]`).
               if (present(bc)) then
                  if (has_w .and. allocated(bc%data_eta_west)) then
                     call bsn_obc_file_u_impl(nx, ny, i_w_face, i_w_int, -1.0_wp, G, use_ff, bt_H_ref, bt_eta, &
                                              bc%data_ub_west, bc%data_eta_west, bt_ubt)
                  end if
                  if (has_e .and. allocated(bc%data_eta_east)) then
                     call bsn_obc_file_u_impl(nx, ny, i_e_face, i_e_int, 1.0_wp, G, use_ff, bt_H_ref, bt_eta, &
                                              bc%data_ub_east, bc%data_eta_east, bt_ubt)
                  end if
               end if
               ! Mid-substep u seam exchange (D4 mirror of the periodic u ghost-wrap
               ! above).  Absorbed at bt_halo>0: the 2-cell/substep stencil budget
               ! already covers Pass 2c's u_at_v consumption inside the wide band.
               ! Not needed when v went first: nothing reads u before the group exchange.
               if (isweep == 1 .and. .not. marchin .and. inhalo_k == 0 .and. ocean_halo_is_decomposed()) then
                  call profiler_start("ocean_comms_bt")
                  !$acc wait(1)
                  call oh_count_bt_u_mid()
                  call oh_count_suppress_on()
                  call ocean_halo_face_x(bt_ubt)
                  call oh_count_suppress_off()
                  call profiler_stop("ocean_comms_bt")
               end if
               ! `bt_mid` (px > 1): the η fold (B1) and the ubt fold (B2) as one
               ! owner-routed group, after the mid-substep u exchange and before
               ! Pass 2c, whose fold-line v update reads both the η and the ubt
               ! north ghost rows.  The pack reads `bt_eta`/`bt_ubt` on the host
               ! side of the queue, so drain async(1) here unconditionally: the
               ! u exchange above drains it too, but it is skipped under the
               ! march-in (`bt_halo > 0`), and a wait on an empty queue is free.
               if (dist_fold) then
                  call profiler_start("ocean_comms_bt")
                  !$acc wait(1)
                  call ocean_fold_begin(2*grid%nghost, fold_ctx)
                  call ocean_fold_pack(bt_eta, nx, ny, FOLD_STAG_T, ctx=fold_ctx)
                  call ocean_fold_pack(bt_ubt, nx + 1, ny, FOLD_STAG_U, ctx=fold_ctx)
                  call ocean_fold_exchange(ctx=fold_ctx)
                  call ocean_fold_unpack(bt_eta, nx, ny, FOLD_STAG_T, .false., ctx=fold_ctx)
                  call ocean_fold_unpack(bt_ubt, nx + 1, ny, FOLD_STAG_U, .true., ctx=fold_ctx)
                  call ocean_fold_end(fold_ctx)
                  call profiler_stop("ocean_comms_bt")
               end if
            else
               ! Placeholder actuals as for Pass 2b.
               if (wd_on .and. tide_on) then
                  call bsn_pass2c_impl(nx, ny, ilo_c, ihi_c, j_s_face, j_n_face, bebt, w_nl, G, dt_inner, &
                                       tide_on, wd_on, wd_dry_k, vzs, vzn, vcs, vcn, clamped_v_s, clamped_v_n, &
                                       bt_vbt, bt_vbt_prev, bt_ubt, bt_zeta_corner, f_corner, bt_ke_centre, &
                                       idy_cv, bt_eta, eta_forcing, bt_rem_v, force_v, bt_H_ref, &
                                       bt_work%wd_wet_dyn, bt_work%wd_open_v, &
                                       rig_on, size(rig_c, 1), size(rig_c, 2), rig_c, rig_eo)
               else if (wd_on) then
                  call bsn_pass2c_impl(nx, ny, ilo_c, ihi_c, j_s_face, j_n_face, bebt, w_nl, G, dt_inner, &
                                       tide_on, wd_on, wd_dry_k, vzs, vzn, vcs, vcn, clamped_v_s, clamped_v_n, &
                                       bt_vbt, bt_vbt_prev, bt_ubt, bt_zeta_corner, f_corner, bt_ke_centre, &
                                       idy_cv, bt_eta, bt_H_ref, bt_rem_v, force_v, bt_H_ref, &
                                       bt_work%wd_wet_dyn, bt_work%wd_open_v, &
                                       rig_on, size(rig_c, 1), size(rig_c, 2), rig_c, rig_eo)
               else if (tide_on) then
                  call bsn_pass2c_impl(nx, ny, ilo_c, ihi_c, j_s_face, j_n_face, bebt, w_nl, G, dt_inner, &
                                       tide_on, wd_on, wd_dry_k, vzs, vzn, vcs, vcn, clamped_v_s, clamped_v_n, &
                                       bt_vbt, bt_vbt_prev, bt_ubt, bt_zeta_corner, f_corner, bt_ke_centre, &
                                       idy_cv, bt_eta, eta_forcing, bt_rem_v, force_v, bt_H_ref, &
                                       bt_H_ref, vhbt_sum, &
                                       rig_on, size(rig_c, 1), size(rig_c, 2), rig_c, rig_eo)
               else
                  call bsn_pass2c_impl(nx, ny, ilo_c, ihi_c, j_s_face, j_n_face, bebt, w_nl, G, dt_inner, &
                                       tide_on, wd_on, wd_dry_k, vzs, vzn, vcs, vcn, clamped_v_s, clamped_v_n, &
                                       bt_vbt, bt_vbt_prev, bt_ubt, bt_zeta_corner, f_corner, bt_ke_centre, &
                                       idy_cv, bt_eta, bt_H_ref, bt_rem_v, force_v, bt_H_ref, &
                                       bt_H_ref, vhbt_sum, &
                                       rig_on, size(rig_c, 1), size(rig_c, 2), rig_c, rig_eo)
               end if
               !$acc kernels async(1) &
               !$acc   present(force_u, force_v, bt_eta, bt_H_ref, bt_eta_new, &
               !$acc           bt_ke_centre, eta_sum, bt_eta_end, bt_ubt, bt_ubt_prev, &
               !$acc           bt_rem_u, ubt_sum, uhbt_sum, bt_uhbt, bt_ubt_end, &
               !$acc           bt_vbt, bt_vbt_prev, bt_rem_v, vbt_sum, vhbt_sum, &
               !$acc           bt_vhbt, bt_vbt_end, bt_zeta_corner, f_corner, &
               !$acc           area_cu, area_cv, dx_cu, dx_cv, dy_cu, dy_cv, &
               !$acc           iarea_bu, iarea_t, idx_cu, idy_cv)
               ! BC dispatch for south and north v-faces.  has_s/has_n wrap the
               ! ENTIRE select-case (same rationale as the west/east comment
               ! above): a seam face receives NO physical-BC treatment of any kind;
               ! the halo corrects it after the substep.  Guards remain INSIDE the
               ! do concurrent to stay on the async(1) ACC kernels region; has_*
               ! are loop-invariant scalars cached above.  Array outer-ring zeros
               ! (j=1, j=ny+1) are decomposition-invariant and stay UNGATED.
               if (.not. fuse_v) then
                  do concurrent(i=1:nx) &
                     local(D_int_s, Cg_s, cfl_s, v_inlet_s, ssh_in_s, &
                           D_int_n, Cg_n, cfl_n, v_inlet_n, ssh_in_n)
                     ! Effective array-edge face zeros (jlo_c = 1, jhi_c + 1 = ny + 1
                     ! at bt_halo = 0 — bit-identical; see the u-side comment).
                     bt_vbt(i, jlo_c) = 0.0_wp
                     bt_vbt(i, jhi_c + 1) = 0.0_wp
                     if (has_s) then
                        if (bc_s == OBC_OPEN) then
                           if (use_ff) then
                              D_int_s = max(bt_H_ref(i, j_s_int) + bt_eta(i, j_s_int), 1.0e-6_wp)
                              Cg_s = sqrt(G*D_int_s)
                              cfl_s = min(dt_inner*Cg_s*idy_cv(i, j_s_face), 1.0_wp)
                              v_inlet_s = cfl_s*bt_vbt(i, j_s_int + 1) + &
                                          (1.0_wp - cfl_s)*bt_vbt(i, j_s_face)
                              ssh_in_s = bt_eta(i, j_s_int) + &
                                         (0.5_wp - cfl_s)*(bt_eta(i, j_s_int) - &
                                                           bt_eta(i, j_s_int + 1))
                              bt_vbt(i, j_s_face) = 0.5_wp*( &
                                                    (v_inlet_s + ext_v_s) - (Cg_s/D_int_s)*ssh_in_s)
                           else
                              bt_vbt(i, j_s_face) = &
                                 -sqrt(G/max(bt_H_ref(i, j_s_int) + bt_eta(i, j_s_int), 1.0e-6_wp))* &
                                 bt_eta(i, j_s_int)
                           end if
                        else if (bc_s == OBC_TIDAL .or. bc_s == OBC_CHAPMAN) then
                           if (use_ff) then
                              D_int_s = max(bt_H_ref(i, j_s_int) + bt_eta(i, j_s_int), 1.0e-6_wp)
                              Cg_s = sqrt(G*D_int_s)
                              cfl_s = min(dt_inner*Cg_s*idy_cv(i, j_s_face), 1.0_wp)
                              v_inlet_s = cfl_s*bt_vbt(i, j_s_int + 1) + &
                                          (1.0_wp - cfl_s)*bt_vbt(i, j_s_face)
                              ssh_in_s = bt_eta(i, j_s_int) + &
                                         (0.5_wp - cfl_s)*(bt_eta(i, j_s_int) - &
                                                           bt_eta(i, j_s_int + 1))
                              bt_vbt(i, j_s_face) = 0.5_wp*( &
                                                    (v_inlet_s + ext_v_s) - (Cg_s/D_int_s)*(ssh_in_s - eta_target_s))
                           else
                              bt_vbt(i, j_s_face) = &
                                 -sqrt(G/max(bt_H_ref(i, j_s_int) + bt_eta(i, j_s_int), 1.0e-6_wp))* &
                                 (bt_eta(i, j_s_int) - eta_target_s)
                           end if
                        else if (bc_s == OBC_CLAMPED) then
                           bt_vbt(i, j_s_face) = clamped_v_s
                        else if (bc_s == OBC_PERIODIC) then
                        else
                           bt_vbt(i, j_s_face) = 0.0_wp
                        end if
                     end if
                     if (has_n) then
                        if (bc_n == OBC_OPEN) then
                           if (use_ff) then
                              D_int_n = max(bt_H_ref(i, j_n_int) + bt_eta(i, j_n_int), 1.0e-6_wp)
                              Cg_n = sqrt(G*D_int_n)
                              cfl_n = min(dt_inner*Cg_n*idy_cv(i, j_n_face), 1.0_wp)
                              v_inlet_n = cfl_n*bt_vbt(i, j_n_int) + &
                                          (1.0_wp - cfl_n)*bt_vbt(i, j_n_face)
                              ssh_in_n = bt_eta(i, j_n_int) + &
                                         (0.5_wp - cfl_n)*(bt_eta(i, j_n_int) - &
                                                           bt_eta(i, j_n_int - 1))
                              bt_vbt(i, j_n_face) = 0.5_wp*( &
                                                    (v_inlet_n + ext_v_n) + (Cg_n/D_int_n)*ssh_in_n)
                           else
                              bt_vbt(i, j_n_face) = &
                                 +sqrt(G/max(bt_H_ref(i, j_n_int) + bt_eta(i, j_n_int), 1.0e-6_wp))* &
                                 bt_eta(i, j_n_int)
                           end if
                        else if (bc_n == OBC_TIDAL .or. bc_n == OBC_CHAPMAN) then
                           if (use_ff) then
                              D_int_n = max(bt_H_ref(i, j_n_int) + bt_eta(i, j_n_int), 1.0e-6_wp)
                              Cg_n = sqrt(G*D_int_n)
                              cfl_n = min(dt_inner*Cg_n*idy_cv(i, j_n_face), 1.0_wp)
                              v_inlet_n = cfl_n*bt_vbt(i, j_n_int) + &
                                          (1.0_wp - cfl_n)*bt_vbt(i, j_n_face)
                              ssh_in_n = bt_eta(i, j_n_int) + &
                                         (0.5_wp - cfl_n)*(bt_eta(i, j_n_int) - &
                                                           bt_eta(i, j_n_int - 1))
                              bt_vbt(i, j_n_face) = 0.5_wp*( &
                                                    (v_inlet_n + ext_v_n) + (Cg_n/D_int_n)*(ssh_in_n - eta_target_n))
                           else
                              bt_vbt(i, j_n_face) = &
                                 +sqrt(G/max(bt_H_ref(i, j_n_int) + bt_eta(i, j_n_int), 1.0e-6_wp))* &
                                 (bt_eta(i, j_n_int) - eta_target_n)
                           end if
                        else if (bc_n == OBC_CLAMPED) then
                           bt_vbt(i, j_n_face) = clamped_v_n
                        else if (bc_n == OBC_PERIODIC .or. bc_n == OBC_TRIPOLAR_FOLD) then
                           ! Seam, not a wall: the fold-line face is an interior
                           ! face (projected antisymmetric by the fold below).
                        else
                           bt_vbt(i, j_n_face) = 0.0_wp
                        end if
                     end if
                  end do
               end if
               ! Periodic-x wrap of the v GHOST COLUMNS.  vbt is centre-type in
               ! x (columns 1..nghost and nx_phys+nghost+1..nx are ghosts).
               ! Mirror of the ubt ghost-row wrap above: without it, next
               ! substep's ζ at the x-seam corners reads vbt ghost columns that
               ! diverged from their interior partners (zeroed array-edge ζ
               ! ring), and the corruption creeps into the seam momentum from
               ! substep nghost+2 onward — confirmed by the shifted-domain
               ! bit-identity test at N_INNER > nghost+1.  Runs before the
               ! y-wrap so doubly-periodic corner faces wrap correctly.
               if (per_x) then
                  do concurrent(j=1:ny + 1, gw=1:ng_k)
                     bt_vbt(gw, j) = bt_vbt(gw + nxp_k, j)
                     bt_vbt(nxp_k + ng_k + gw, j) = &
                        bt_vbt(ng_k + gw, j)
                  end do
               end if
               ! Periodic v ghost-wrap + belt-and-braces seam copy (design §1.5 step 5).
               ! Generic in nghost (g-loop covers all ghost faces on each side).
               if (per_y) then
                  do concurrent(i=1:nx, gw=1:ng_k)
                     ! South ghost faces j=1..nghost ← interior face j+ny_phys
                     bt_vbt(i, gw) = bt_vbt(i, gw + nyp_k)
                     ! North ghost faces j=ny_phys+nghost+2..ny+1 ← interior face j-ny_phys
                     bt_vbt(i, j_n_face + gw) = &
                        bt_vbt(i, j_n_face + gw - nyp_k)
                  end do
                  ! Belt-and-braces: enforce j_s == j_n seam identity.
                  do concurrent(i=1:nx)
                     bt_vbt(i, j_n_face) = bt_vbt(i, j_s_face)
                  end do
               end if
               ! Tripolar north-fold of vbt (v-face Cv, NEGATE + on-row projection).
               ! Two ops (Appendix A): (1) halo rows above the fold line filled from
               ! the reflected+negated interior; (2) the self-conjugate fold row
               ! j=nf_jfold antisymmetrised — west half overwritten from the negated
               ! east mirror, self-fixed column (odd ni) → 0.  Runs after periodic-x.
               ! The fold-line row is j_n_face (north face of the last T-row,
               ! SOUTH-face storage); the substep updated it as an interior face
               ! (the north BC dispatch above skips OBC_TRIPOLAR_FOLD).  Same
               ! periodic-aware projection as `fold_north_v_face` (rdb_ocean_fold).
               if (do_fold .and. .not. dist_fold) then
                  do concurrent(j=nf_jfold + 1:ny + 1, i=1:nx)
                     bt_vbt(i, j) = -bt_vbt(nf_isum - i, nf_jsum_v - j)
                  end do
                  do concurrent(i=1:nx) local(nf_p, nf_pm)
                     nf_p = modulo(i - ng_k - 1, nxp_k) + 1
                     nf_pm = nxp_k + 1 - nf_p
                     if (nf_p < nf_pm) then
                        bt_vbt(i, nf_jfold) = -bt_vbt(ng_k + nf_pm, nf_jfold)
                     else if (nf_p == nf_pm) then
                        bt_vbt(i, nf_jfold) = 0.0_wp
                     end if
                  end do
               end if

               !$acc end kernels
               if (ib_on) then
                  if (has_s .and. (bc_s == OBC_OPEN .or. bc_s == OBC_TIDAL)) then
                     call bsn_obc_ib_v_impl(nx, ny, j_s_face, j_s_int, j_s_int + 1, -1.0_wp, G, dt_inner, use_ff, &
                                            idy_cv, bt_H_ref, bt_eta, eta_forcing, bc%ib_ref, bt_vbt)
                  end if
                  if (has_n .and. (bc_n == OBC_OPEN .or. bc_n == OBC_TIDAL)) then
                     call bsn_obc_ib_v_impl(nx, ny, j_n_face, j_n_int, j_n_int - 1, 1.0_wp, G, dt_inner, use_ff, &
                                            idy_cv, bt_H_ref, bt_eta, eta_forcing, bc%ib_ref, bt_vbt)
                  end if
               end if
               ! The larger model beyond an open edge (`[ocean.obc_data]`).
               if (present(bc)) then
                  if (has_s .and. allocated(bc%data_eta_south)) then
                     call bsn_obc_file_v_impl(nx, ny, j_s_face, j_s_int, -1.0_wp, G, use_ff, bt_H_ref, bt_eta, &
                                              bc%data_vb_south, bc%data_eta_south, bt_vbt)
                  end if
                  if (has_n .and. allocated(bc%data_eta_north)) then
                     call bsn_obc_file_v_impl(nx, ny, j_n_face, j_n_int, 1.0_wp, G, use_ff, bt_H_ref, bt_eta, &
                                              bc%data_vb_north, bc%data_eta_north, bt_vbt)
                  end if
               end if
               ! `bt_late` (px > 1): the vbt fold + fold-line projection (B3) as
               ! an owner-routed exchange, BEFORE the accumulators, so they sum
               ! the projected fold-line v exactly as the serial run does.  The
               ! region is split here on every run (async(1) is one in-order
               ! queue, so the split changes no result).
               if (dist_fold) then
                  call profiler_start("ocean_comms_bt")
                  !$acc wait(1)
                  call ocean_fold_north_v_face(bt_vbt, nx, ny + 1, grid%nx_phys, grid%ny_phys, &
                                               ng_k, ctx=fold_ctx)
                  call profiler_stop("ocean_comms_bt")
               end if
               ! v first: its seam faces must carry the owner's values before Pass 2b
               ! reads them (the y twin of the u exchange above).
               if (isweep == 1 .and. .not. marchin .and. inhalo_k == 0 .and. ocean_halo_is_decomposed()) then
                  call profiler_start("ocean_comms_bt")
                  !$acc wait(1)
                  call oh_count_bt_u_mid()
                  call oh_count_suppress_on()
                  call ocean_halo_face_y(bt_vbt)
                  call oh_count_suppress_off()
                  call profiler_stop("ocean_comms_bt")
               end if
            end if
         end do
         !$acc kernels async(1) &
         !$acc   present(force_u, force_v, bt_eta, bt_H_ref, bt_eta_new, &
         !$acc           bt_ke_centre, eta_sum, bt_eta_end, bt_ubt, bt_ubt_prev, &
         !$acc           bt_rem_u, ubt_sum, uhbt_sum, bt_uhbt, bt_ubt_end, &
         !$acc           bt_vbt, bt_vbt_prev, bt_rem_v, vbt_sum, vhbt_sum, &
         !$acc           bt_vhbt, bt_vbt_end, bt_zeta_corner, f_corner, &
         !$acc           area_cu, area_cv, dx_cu, dx_cv, dy_cu, dy_cv, &
         !$acc           iarea_bu, iarea_t, idx_cu, idy_cv)
         ! Time-mean accumulators — three disjoint, independent writes
         ! fused over the staggered union (η centres, u/v faces) with
         ! per-array index guards; one launch instead of three.
         do concurrent(j=1:ny + 1, i=1:nx + 1)
            ! Fused wall BC (v): outer-edge face rows zero, ahead of their first reader (vbt_sum below);
            ! Pass 2b reads rows 2..ny only, so this could move earlier (see fuse_v).
            if (fuse_v .and. i <= nx .and. (j == 1 .or. j == ny + 1)) bt_vbt(i, j) = 0.0_wp
            if (i <= nx .and. j <= ny) then
               eta_sum(i, j) = eta_sum(i, j) + bt_eta(i, j)
            end if
            if (j <= ny) then
               ubt_sum(i, j) = ubt_sum(i, j) + bt_ubt(i, j)
            end if
            if (i <= nx) then
               vbt_sum(i, j) = vbt_sum(i, j) + bt_vbt(i, j)
            end if
         end do
         !$acc end kernels
         ! End-of-substep ghost refresh. v1 path (marchin=.false.): drain async(1), then ONE packed
         ! exchange per substep (`ocean_halo_packed_wide` at model ghost width; same strips and
         ! corner route as the three sequential exchanges it replaced). March-in path: ONE packed
         ! wide exchange every num_cycles substeps (`bt_wide_cycle_len`), skipping the last substep
         ! (copy_out follows). The wide band absorbs the mid-substep u exchange. Across the tripolar
         ! fold the order is seams, then the next substep's periodic wrap, then fold. The fold runs
         ! EVERY substep, so rows beyond it are exact each substep and consume no reach.
         if (inhalo_k > 0) then
            ! In-halo march: exchange every inhalo_k substeps and always on
            ! the last one (the stage reads exact end-state ghosts).  The
            ! exchange also carries the previous-substep velocities that
            ! Pass 1's BEBT projection reads in the ghost band (stashed
            ! locally, hence inexact there after a skipped exchange).
            inhalo_phase = mod(n, inhalo_k)
            if (inhalo_phase == 0 .or. n == n_steps) then
               call profiler_start("ocean_comms_bt")
               !$acc wait(1)
               if (bebt > 0.0_wp .and. n < n_steps .and. ocean_halo_is_decomposed()) then
                  ! The previous-substep velocities ride the same packed round.
                  call ocean_halo_packed_wide(grid%nghost, bt_eta, bt_ubt, bt_vbt, &
                                              xa=bt_ubt_prev, ya=bt_vbt_prev)
               else
                  call ocean_halo_packed_wide(grid%nghost, bt_eta, bt_ubt, bt_vbt)
               end if
               call profiler_stop("ocean_comms_bt")
            else if (bt_work%inhalo_poison > 0) then
               ! Test hook (RDB_BT_INHALO_POISON, read once at setup): prove
               ! the reach by overwriting the ghost layers the march declares
               ! invalid with rank-dependent garbage.  Owned results must not
               ! change.
               pz_w = ocean_halo_is_decomposed_x() .and. (.not. has_w .or. per_x_tag)
               pz_e = ocean_halo_is_decomposed_x() .and. (.not. has_e .or. per_x_tag)
               pz_s = ocean_halo_is_decomposed_y() .and. (.not. has_s .or. per_y_tag)
               pz_n = ocean_halo_is_decomposed_y() .and. (.not. has_n .or. per_y_tag)
               call inhalo_poison_ghosts(nx, ny, bt_eta, bt_ubt, bt_vbt, &
                                         mod(bt_work%inhalo_poison, 10), &
                                         inhalo_phase + bt_work%inhalo_poison/10, &
                                         pz_w, pz_e, pz_s, pz_n, &
                                         grid%i_offset_global, grid%j_offset_global)
            end if
         else if (marchin) then
            if (mod(n, num_cycles) == 0 .and. n < n_steps) then
               call profiler_start("ocean_comms_bt")
               !$acc wait(1)
               if (bebt > 0.0_wp) then
                  ! Pass 1's BEBT projection reads `ubt_prev`/`vbt_prev` in the
                  ! ghost band; they are stashed from the locally marched u
                  ! (above), so without this refresh the invalid front restarts
                  ! `num_cycles - 1` cells deeper every cycle and reaches the
                  ! owned cells after a few cycles.  Exchanged WITH the group,
                  ! at the same point: the stash is the pre-update u of this
                  ! substep, the group the post-update one.
                  call ocean_halo_packed_wide(grid%nghost, bt_eta, bt_ubt, bt_vbt, &
                                              xa=bt_ubt_prev, ya=bt_vbt_prev)
               else
                  call ocean_halo_packed_wide(grid%nghost, bt_eta, bt_ubt, bt_vbt)
               end if
               call profiler_stop("ocean_comms_bt")
            else if (bt_work%inhalo_poison > 0) then
               ! Test hook (`RDB_BT_INHALO_POISON`, read once at setup): prove the
               ! march-in's reach by overwriting, between exchanges, every wide
               ! ghost layer that one cell per substep has already invalidated
               ! (`mod(n, num_cycles)` layers from the outer array edge) with
               ! rank-dependent garbage.  Owned results must not change.
               pz_w = ocean_halo_is_decomposed_x() .and. (.not. has_w .or. per_x_tag)
               pz_e = ocean_halo_is_decomposed_x() .and. (.not. has_e .or. per_x_tag)
               pz_s = ocean_halo_is_decomposed_y() .and. (.not. has_s .or. per_y_tag)
               pz_n = ocean_halo_is_decomposed_y() .and. (.not. has_n .or. per_y_tag)
               call inhalo_poison_ghosts(nx, ny, bt_eta, bt_ubt, bt_vbt, &
                                         mod(mod(bt_work%inhalo_poison, 1000), 10), &
                                         mod(n, num_cycles) + mod(bt_work%inhalo_poison/10, 100), &
                                         pz_w, pz_e, pz_s, pz_n, &
                                         grid%i_offset_global, grid%j_offset_global)
               if (bebt > 0.0_wp) then
                  call wide_poison_prev(nx, ny, bt_ubt_prev, bt_vbt_prev, &
                                        mod(mod(bt_work%inhalo_poison, 1000), 10), &
                                        mod(n, num_cycles) + mod(bt_work%inhalo_poison/10, 100), &
                                        pz_w, pz_e, pz_s, pz_n, &
                                        grid%i_offset_global, grid%j_offset_global)
               end if
            end if
         else
            call profiler_start("ocean_comms_bt")
            !$acc wait(1)
            call ocean_halo_packed_wide(grid%nghost, bt_eta, bt_ubt, bt_vbt)
            call profiler_stop("ocean_comms_bt")
         end if
      end do

      ! Snapshot end-of-loop η/u/v BEFORE the time-mean overwrite.
      ! See barotropic_substep_linear for the Hallberg 2009 rationale.
      ! Stays on async(1) from the fast loop; one drain after the time-mean.
      inv_n = 1.0_wp/real(n_steps, wp)
      !$acc kernels async(1)
      do concurrent(j=1:ny, i=1:nx)
         bt_eta_end(i, j) = bt_eta(i, j)
      end do
      do concurrent(j=1:ny, i=1:nx + 1)
         bt_ubt_end(i, j) = bt_ubt(i, j)
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         bt_vbt_end(i, j) = bt_vbt(i, j)
      end do

      do concurrent(j=1:ny, i=1:nx)
         bt_eta(i, j) = eta_sum(i, j)*inv_n
      end do
      do concurrent(j=1:ny, i=1:nx + 1)
         bt_ubt(i, j) = ubt_sum(i, j)*inv_n
         bt_uhbt(i, j) = uhbt_sum(i, j)*inv_n
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         bt_vbt(i, j) = vbt_sum(i, j)*inv_n
         bt_vhbt(i, j) = vhbt_sum(i, j)*inv_n
      end do
      !$acc end kernels
      !$acc wait(1)   ! single drain: the whole substep ran on async(1)
      !$acc end data
      ! Exit seam freshen.  The accumulators above add each substep's η/u/v
      ! BEFORE that substep's packed exchange, so a seam ghost of the time
      ! mean holds this rank's own (inexact) ghost-row march, not the
      ! neighbour's owned value -- and the pred_corr corrector reads it.
      ! Refresh once here; the march-in path does the same after `copy_out`.
      ! Single rank, non-periodic: no-op.
      if (.not. marchin) then
         call profiler_start("ocean_comms_bt")
         call ocean_halo_packed_wide(grid%nghost, bt_eta, bt_ubt, bt_vbt)
         call profiler_stop("ocean_comms_bt")
      end if

      ! Refresh the persistent Chapman state from the end-of-step η.
      ! Next outer-step's substep block reads this as `eta_old` when
      ! computing the radiation target.  For each Chapman edge a device
      ! kernel writes the edge's η line at its GLOBAL index into the
      ! persistent line buffer `ch_lbuf` (this rank's owned cells only, +0
      ! elsewhere), `chapman_edge_mean` pulls that line (`update self`),
      ! sums it across ranks when decomposed, and takes the in-order mean.
      ! The scalar `bc%eta_old_chapman_*` is host state, never read inside
      ! a `do concurrent`.
      if (present(bc)) then
         if (bc_w == OBC_CHAPMAN .or. bc_e == OBC_CHAPMAN .or. &
             bc_s == OBC_CHAPMAN .or. bc_n == OBC_CHAPMAN) then
            call ocean_halo_global_extent(gi0, gj0, gnx, gny)
            if (gnx <= 0 .or. gny <= 0) then
               ! Halo module not initialised (direct kernel callers).
               gi0 = 1
               gj0 = 1
               gnx = grid%nx_phys
               gny = grid%ny_phys
            end if
            call chapman_workspace_ensure(max(gnx, gny))
            if (bc_w == OBC_CHAPMAN) then
               do concurrent(jg=1:gny) local(jl)
                  jl = jg - gj0 + 1
                  if (has_w .and. jl >= 1 .and. jl <= nyp_k) then
                     ch_lbuf(jg) = bt_eta_end(i_w_int, ng_k + jl)
                  else
                     ch_lbuf(jg) = 0.0_wp
                  end if
               end do
               call chapman_edge_mean(gny, bc%eta_old_chapman_w)
            end if
            if (bc_e == OBC_CHAPMAN) then
               do concurrent(jg=1:gny) local(jl)
                  jl = jg - gj0 + 1
                  if (has_e .and. jl >= 1 .and. jl <= nyp_k) then
                     ch_lbuf(jg) = bt_eta_end(i_e_int, ng_k + jl)
                  else
                     ch_lbuf(jg) = 0.0_wp
                  end if
               end do
               call chapman_edge_mean(gny, bc%eta_old_chapman_e)
            end if
            if (bc_s == OBC_CHAPMAN) then
               do concurrent(jg=1:gnx) local(jl)
                  jl = jg - gi0 + 1
                  if (has_s .and. jl >= 1 .and. jl <= nxp_k) then
                     ch_lbuf(jg) = bt_eta_end(ng_k + jl, j_s_int)
                  else
                     ch_lbuf(jg) = 0.0_wp
                  end if
               end do
               call chapman_edge_mean(gnx, bc%eta_old_chapman_s)
            end if
            if (bc_n == OBC_CHAPMAN) then
               do concurrent(jg=1:gnx) local(jl)
                  jl = jg - gi0 + 1
                  if (has_n .and. jl >= 1 .and. jl <= nxp_k) then
                     ch_lbuf(jg) = bt_eta_end(ng_k + jl, j_n_int)
                  else
                     ch_lbuf(jg) = 0.0_wp
                  end if
               end do
               call chapman_edge_mean(gnx, bc%eta_old_chapman_n)
            end if
         end if
      end if
   end subroutine barotropic_substep_nonlinear

   subroutine bsn_pass1w_impl(nx, ny, bebt, G, wd_dry_k, wd_rewet_k, dt_inner, bt_ubt, bt_ubt_prev, bt_vbt, &
                              bt_vbt_prev, bt_H_ref, bt_eta, dy_cu, dx_cv, dy_cv, dx_cu, iarea_t, iarea_bu, &
                              area_cu, area_cv, wd_flux_x, wd_flux_y, wd_theta, wd_wet_dyn, uhbt_sum, &
                              vhbt_sum, bt_eta_new, bt_ke_centre, bt_zeta_corner)
      !! Pass 1w (wet/dry upwind flux form) of `barotropic_substep_nonlinear`.
      !! Flat explicit-shape impl: ifx re-maps a derived-type parent on every launch.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: bebt, G, wd_dry_k, wd_rewet_k, dt_inner
      real(wp), intent(in) :: bt_ubt(nx + 1, ny), bt_ubt_prev(nx + 1, ny), dy_cu(nx + 1, ny)
      real(wp), intent(in) :: dx_cu(nx + 1, ny), area_cu(nx + 1, ny)
      real(wp), intent(in) :: bt_vbt(nx, ny + 1), bt_vbt_prev(nx, ny + 1), dx_cv(nx, ny + 1)
      real(wp), intent(in) :: dy_cv(nx, ny + 1), area_cv(nx, ny + 1)
      real(wp), intent(in) :: bt_H_ref(nx, ny), bt_eta(nx, ny), iarea_t(nx, ny)
      real(wp), intent(in) :: iarea_bu(nx + 1, ny + 1)
      real(wp), intent(inout) :: wd_flux_x(nx + 1, ny), uhbt_sum(nx + 1, ny)
      real(wp), intent(inout) :: wd_flux_y(nx, ny + 1), vhbt_sum(nx, ny + 1)
      real(wp), intent(inout) :: wd_theta(nx, ny), wd_wet_dyn(nx, ny), bt_eta_new(nx, ny)
      real(wp), intent(inout) :: bt_ke_centre(nx, ny)
      real(wp), intent(inout) :: bt_zeta_corner(nx + 1, ny + 1)
      integer :: i, j, iw_f, ie_f, js_f, jn_f
      real(wp) :: ubt_R, vbt_N, h_up_w, h_up_e, h_up_f, cmax_f, u_cap_f
      real(wp) :: out_rate, out_vol, avail_v, th_face, div_h_u, d_new

      !$acc kernels async(1) &
      !$acc   present(bt_ubt, bt_ubt_prev, bt_vbt, bt_vbt_prev, bt_H_ref, bt_eta, dy_cu, &
      !$acc           dx_cv, dy_cv, dx_cu, iarea_t, iarea_bu, area_cu, area_cv, uhbt_sum, &
      !$acc           vhbt_sum, bt_eta_new, bt_ke_centre, bt_zeta_corner)
      do concurrent(j=1:ny, i=1:nx + 1) &
         local(ubt_R, iw_f, ie_f, h_up_w, h_up_e, h_up_f, cmax_f, u_cap_f)
         ubt_R = (1.0_wp + bebt)*bt_ubt(i, j) - bebt*bt_ubt_prev(i, j)
         iw_f = max(i - 1, 1)
         ie_f = min(i, nx)
         h_up_w = max(bt_H_ref(iw_f, j) + bt_eta(iw_f, j), 0.0_wp)
         h_up_e = max(bt_H_ref(ie_f, j) + bt_eta(ie_f, j), 0.0_wp)
         h_up_f = merge(h_up_w, h_up_e, ubt_R >= 0.0_wp)
         ! FROUDE_CAP is a runaway guard, NOT a physics limiter — the
         ! Fr=1 variant measurably destroyed supercritical runup
         ! (prototype: u error 102%); the sqrt floor only keeps the
         ! argument positive at zero-depth faces.
         cmax_f = FROUDE_CAP*sqrt(G*max(h_up_f, 0.5_wp*wd_dry_k))
         u_cap_f = sign(min(abs(ubt_R), cmax_f), ubt_R)
         wd_flux_x(i, j) = h_up_f*u_cap_f*dy_cu(i, j)
      end do
      do concurrent(j=1:ny + 1, i=1:nx) &
         local(vbt_N, js_f, jn_f, h_up_w, h_up_e, h_up_f, cmax_f, u_cap_f)
         vbt_N = (1.0_wp + bebt)*bt_vbt(i, j) - bebt*bt_vbt_prev(i, j)
         js_f = max(j - 1, 1)
         jn_f = min(j, ny)
         h_up_w = max(bt_H_ref(i, js_f) + bt_eta(i, js_f), 0.0_wp)
         h_up_e = max(bt_H_ref(i, jn_f) + bt_eta(i, jn_f), 0.0_wp)
         h_up_f = merge(h_up_w, h_up_e, vbt_N >= 0.0_wp)
         cmax_f = FROUDE_CAP*sqrt(G*max(h_up_f, 0.5_wp*wd_dry_k))
         u_cap_f = sign(min(abs(vbt_N), cmax_f), vbt_N)
         wd_flux_y(i, j) = h_up_f*u_cap_f*dx_cv(i, j)
      end do
      do concurrent(j=1:ny, i=1:nx) &
         local(out_rate, out_vol, avail_v)
         out_rate = max(wd_flux_x(i + 1, j), 0.0_wp) + &
                    max(-wd_flux_x(i, j), 0.0_wp) + &
                    max(wd_flux_y(i, j + 1), 0.0_wp) + &
                    max(-wd_flux_y(i, j), 0.0_wp)
         out_vol = dt_inner*out_rate*iarea_t(i, j)
         avail_v = max(bt_H_ref(i, j) + bt_eta(i, j), 0.0_wp)
         ! theta = 1 unless this substep would drain more depth than
         ! the cell holds; H_DIV_EPS is pure 1/0 armour (out_vol >
         ! avail_v >= 0 implies out_vol > 0 whenever the ratio is used).
         wd_theta(i, j) = merge(avail_v/max(out_vol, H_DIV_EPS), 1.0_wp, &
                                out_vol > avail_v)
      end do
      do concurrent(j=1:ny, i=1:nx + 1) local(th_face)
         th_face = min(wd_theta(max(i - 1, 1), j), &
                       wd_theta(min(i, nx), j))
         wd_flux_x(i, j) = wd_flux_x(i, j)*th_face
         uhbt_sum(i, j) = uhbt_sum(i, j) + wd_flux_x(i, j)
      end do
      do concurrent(j=1:ny + 1, i=1:nx) local(th_face)
         th_face = min(wd_theta(i, max(j - 1, 1)), &
                       wd_theta(i, min(j, ny)))
         wd_flux_y(i, j) = wd_flux_y(i, j)*th_face
         vhbt_sum(i, j) = vhbt_sum(i, j) + wd_flux_y(i, j)
      end do
      do concurrent(j=1:ny, i=1:nx) local(div_h_u, d_new)
         div_h_u = ((wd_flux_x(i + 1, j) - wd_flux_x(i, j)) + &
                    (wd_flux_y(i, j + 1) - wd_flux_y(i, j)))* &
                   iarea_t(i, j)
         ! Round-off armour only: the limiter keeps D >= 0 analytically;
         ! the max() clamps float round-off at exactly-drained cells.
         ! It must NEVER inject finite water (the thin-film floor broke
         ! conservation at 2e-2 in the prototype; no-floor conserves to
         ! round-off).
         bt_eta_new(i, j) = max(bt_eta(i, j) - dt_inner*div_h_u, &
                                -bt_H_ref(i, j))
         d_new = bt_H_ref(i, j) + bt_eta_new(i, j)
         ! Hysteresis wet mask: wet above rewet_depth, dry below
         ! dry_depth, HOLD previous state in the band (kills wet/dry
         ! front chatter).  Own-cell read+write only — race-free.
         if (d_new > wd_rewet_k) then
            wd_wet_dyn(i, j) = 1.0_wp
         else if (d_new < wd_dry_k) then
            wd_wet_dyn(i, j) = 0.0_wp
         end if
         ! KE + interior zeta: identical to the centred path (Pass 2b/2c
         ! consume both regardless of the Pass-1 branch).
         bt_ke_centre(i, j) = 0.25_wp*iarea_t(i, j)*( &
                              area_cu(i, j)*bt_ubt(i, j)**2 + &
                              area_cu(i + 1, j)*bt_ubt(i + 1, j)**2 + &
                              area_cv(i, j)*bt_vbt(i, j)**2 + &
                              area_cv(i, j + 1)*bt_vbt(i, j + 1)**2)
         if (i >= 2 .and. j >= 2) then
            bt_zeta_corner(i, j) = &
               ((bt_vbt(i, j)*dy_cv(i, j) - bt_vbt(i - 1, j)*dy_cv(i - 1, j)) - &
                (bt_ubt(i, j)*dx_cu(i, j) - bt_ubt(i, j - 1)*dx_cu(i, j - 1)))* &
               iarea_bu(i, j)
         end if
      end do
      !$acc end kernels
   end subroutine bsn_pass1w_impl

   subroutine bsn_pass1_impl(nx, ny, ilo_c, ihi_c, jlo_c, jhi_c, bebt, dt_inner, use_bct_k, use_uph_k, &
                             bt_H_ref, bt_eta, bt_ubt, bt_ubt_prev, bt_vbt, bt_vbt_prev, h_face_up_x, &
                             h_face_up_y, dy_cu, dx_cv, dy_cv, dx_cu, iarea_t, iarea_bu, area_cu, area_cv, &
                             bt_eta_new, uhbt_sum, vhbt_sum, bt_ke_centre, bt_zeta_corner)
      !! Pass 1 (centred / upstream-h eta update, KE, interior zeta) of
      !! `barotropic_substep_nonlinear`, off the BT_cont path.
      !! Flat explicit-shape impl: ifx re-maps a derived-type parent on every launch.
      integer, intent(in) :: nx, ny, ilo_c, ihi_c, jlo_c, jhi_c
      real(wp), intent(in) :: bebt, dt_inner
      logical, intent(in) :: use_bct_k, use_uph_k
      real(wp), intent(in) :: bt_H_ref(nx, ny), bt_eta(nx, ny), iarea_t(nx, ny)
      real(wp), intent(in) :: bt_ubt(nx + 1, ny), bt_ubt_prev(nx + 1, ny), h_face_up_x(nx + 1, ny)
      real(wp), intent(in) :: dy_cu(nx + 1, ny), dx_cu(nx + 1, ny), area_cu(nx + 1, ny)
      real(wp), intent(in) :: bt_vbt(nx, ny + 1), bt_vbt_prev(nx, ny + 1), h_face_up_y(nx, ny + 1)
      real(wp), intent(in) :: dx_cv(nx, ny + 1), dy_cv(nx, ny + 1), area_cv(nx, ny + 1)
      real(wp), intent(in) :: iarea_bu(nx + 1, ny + 1)
      real(wp), intent(inout) :: bt_eta_new(nx, ny), bt_ke_centre(nx, ny)
      real(wp), intent(inout) :: uhbt_sum(nx + 1, ny)
      real(wp), intent(inout) :: vhbt_sum(nx, ny + 1)
      real(wp), intent(inout) :: bt_zeta_corner(nx + 1, ny + 1)
      integer :: i, j
      real(wp) :: h_face_E, h_face_W, h_face_N, h_face_S, ubt_R, ubt_L, vbt_N, vbt_S
      real(wp) :: flux_x_R, flux_x_L, flux_y_N, flux_y_S, div_h_u
      logical :: in_band

      !$acc kernels async(1) &
      !$acc   present(bt_H_ref, bt_eta, bt_ubt, bt_ubt_prev, bt_vbt, bt_vbt_prev, dy_cu, &
      !$acc           dx_cv, dy_cv, dx_cu, iarea_t, iarea_bu, area_cu, area_cv, bt_eta_new, &
      !$acc           uhbt_sum, vhbt_sum, bt_ke_centre, bt_zeta_corner)
      do concurrent(j=1:ny, i=1:nx) &
         local(h_face_E, h_face_W, h_face_N, h_face_S, &
               ubt_R, ubt_L, vbt_N, vbt_S, &
               flux_x_R, flux_x_L, flux_y_N, flux_y_S, div_h_u, in_band)
         ! March-in physical-edge emulation: cells beyond the effective
         ! band do not exist in v1 — skip them entirely (their η/KE/ζ
         ! are never consumed by band cells once the closures below are
         ! anchored at ilo_c/ihi_c/jlo_c/jhi_c, and skipping keeps their
         ! scattered uhbt_sum/vhbt_sum writes from contaminating the
         ! effective-edge face sums).  At bt_halo = 0 the band is the
         ! whole array — the branch is uniformly true, bit-identical.
         in_band = i >= ilo_c .and. i <= ihi_c .and. &
                   j >= jlo_c .and. j <= jhi_c
         if (in_band) then
         if (i < ihi_c) then
            h_face_E = 0.5_wp*((bt_H_ref(i, j) + bt_eta(i, j)) + &
                               (bt_H_ref(i + 1, j) + bt_eta(i + 1, j)))
         else
            h_face_E = bt_H_ref(i, j) + bt_eta(i, j)
         end if
         if (i > ilo_c) then
            h_face_W = 0.5_wp*((bt_H_ref(i - 1, j) + bt_eta(i - 1, j)) + &
                               (bt_H_ref(i, j) + bt_eta(i, j)))
         else
            h_face_W = bt_H_ref(i, j) + bt_eta(i, j)
         end if
         if (j < jhi_c) then
            h_face_N = 0.5_wp*((bt_H_ref(i, j) + bt_eta(i, j)) + &
                               (bt_H_ref(i, j + 1) + bt_eta(i, j + 1)))
         else
            h_face_N = bt_H_ref(i, j) + bt_eta(i, j)
         end if
         if (j > jlo_c) then
            h_face_S = 0.5_wp*((bt_H_ref(i, j - 1) + bt_eta(i, j - 1)) + &
                               (bt_H_ref(i, j) + bt_eta(i, j)))
         else
            h_face_S = bt_H_ref(i, j) + bt_eta(i, j)
         end if
         ubt_R = (1.0_wp + bebt)*bt_ubt(i + 1, j) - bebt*bt_ubt_prev(i + 1, j)
         ubt_L = (1.0_wp + bebt)*bt_ubt(i, j) - bebt*bt_ubt_prev(i, j)
         vbt_N = (1.0_wp + bebt)*bt_vbt(i, j + 1) - bebt*bt_vbt_prev(i, j + 1)
         vbt_S = (1.0_wp + bebt)*bt_vbt(i, j) - bebt*bt_vbt_prev(i, j)
         if (use_bct_k) then
            ! Never taken here (the BT_cont sweep below owns it): keeps the
            ! flux select the same three-way merge as that sweep.
            flux_x_R = 0.0_wp
            flux_x_L = 0.0_wp
            flux_y_N = 0.0_wp
            flux_y_S = 0.0_wp
         else if (use_uph_k) then
            ! Upstream-PPM h_face from the slow ML snapshot, held constant across the
            ! substep (`h_face_up_x` = Σ_k h_layer(upstream) at stage top = (H_ref +
            ! eta)_upstream). The centred eta anomaly is deliberately omitted (adding it
            ! would double-count eta_at_top); the eta change during the substep is
            ! O(sub-cm) against H ~ 100s m. Uses BEBT-projected velocities (bebt=0 ⇒
            ! bit-identical).
            flux_x_R = h_face_up_x(i + 1, j)*ubt_R*dy_cu(i + 1, j)
            flux_x_L = h_face_up_x(i, j)*ubt_L*dy_cu(i, j)
            flux_y_N = h_face_up_y(i, j + 1)*vbt_N*dx_cv(i, j + 1)
            flux_y_S = h_face_up_y(i, j)*vbt_S*dx_cv(i, j)
         else
            flux_x_R = h_face_E*ubt_R*dy_cu(i + 1, j)
            flux_x_L = h_face_W*ubt_L*dy_cu(i, j)
            flux_y_N = h_face_N*vbt_N*dx_cv(i, j + 1)
            flux_y_S = h_face_S*vbt_S*dx_cv(i, j)
         end if
         ! Conservative transport divergence · iareaT (= inv_dx/inv_dy on uniform).
         div_h_u = ((flux_x_R - flux_x_L) + (flux_y_N - flux_y_S))*iarea_t(i, j)
         bt_eta_new(i, j) = bt_eta(i, j) - dt_inner*div_h_u
         ! MOM6-style transport accumulator.  Cell (i,j) owns its
         ! east face (i+1, j) and north face (i, j+1).  Uses the
         ! BEBT-projected face velocity for consistency with the
         ! η flux divergence above.
         uhbt_sum(i + 1, j) = uhbt_sum(i + 1, j) + flux_x_R
         vhbt_sum(i, j + 1) = vhbt_sum(i, j + 1) + flux_y_N
         ! KE (centre) and interior ζ (NE corner) read only the
         ! pre-update ubt/vbt and write disjoint arrays, so they ride
         ! along Pass 1's sweep — bit-identical, one fewer launch each.
         ! Wall-ζ closure stays below (it overwrites the corners).
         bt_ke_centre(i, j) = 0.25_wp*iarea_t(i, j)*( &
                              area_cu(i, j)*bt_ubt(i, j)**2 + &
                              area_cu(i + 1, j)*bt_ubt(i + 1, j)**2 + &
                              area_cv(i, j)*bt_vbt(i, j)**2 + &
                              area_cv(i, j + 1)*bt_vbt(i, j + 1)**2)
         if (i >= ilo_c + 1 .and. j >= jlo_c + 1) then
            bt_zeta_corner(i, j) = &
               ((bt_vbt(i, j)*dy_cv(i, j) - bt_vbt(i - 1, j)*dy_cv(i - 1, j)) - &
                (bt_ubt(i, j)*dx_cu(i, j) - bt_ubt(i, j - 1)*dx_cu(i, j - 1)))* &
               iarea_bu(i, j)
         end if
         end if   ! in_band
      end do
      !$acc end kernels
   end subroutine bsn_pass1_impl

   subroutine bsn_pass1_bct_impl(nx, ny, ilo_c, ihi_c, jlo_c, jhi_c, bebt, dt_inner, use_bct_k, use_uph_k, &
                                 bt_H_ref, bt_eta, bt_ubt, bt_ubt_prev, bt_vbt, bt_vbt_prev, h_face_up_x, &
                                 h_face_up_y, dy_cu, dx_cv, dy_cv, dx_cu, iarea_t, iarea_bu, area_cu, &
                                 area_cv, bt_eta_new, uhbt_sum, vhbt_sum, bt_ke_centre, bt_zeta_corner, &
                                 BTCL_u, BTCL_v)
      !! Pass 1 of `barotropic_substep_nonlinear` on the flux-bounded BT_cont path
      !! (`find_uhbt`/`find_vhbt`).
      !! Flat explicit-shape impl: ifx re-maps a derived-type parent on every launch.
      integer, intent(in) :: nx, ny, ilo_c, ihi_c, jlo_c, jhi_c
      real(wp), intent(in) :: bebt, dt_inner
      logical, intent(in) :: use_bct_k, use_uph_k
      real(wp), intent(in) :: bt_H_ref(nx, ny), bt_eta(nx, ny), iarea_t(nx, ny)
      real(wp), intent(in) :: bt_ubt(nx + 1, ny), bt_ubt_prev(nx + 1, ny), h_face_up_x(nx + 1, ny)
      real(wp), intent(in) :: dy_cu(nx + 1, ny), dx_cu(nx + 1, ny), area_cu(nx + 1, ny)
      real(wp), intent(in) :: bt_vbt(nx, ny + 1), bt_vbt_prev(nx, ny + 1), h_face_up_y(nx, ny + 1)
      real(wp), intent(in) :: dx_cv(nx, ny + 1), dy_cv(nx, ny + 1), area_cv(nx, ny + 1)
      real(wp), intent(in) :: iarea_bu(nx + 1, ny + 1)
      real(wp), intent(inout) :: bt_eta_new(nx, ny), bt_ke_centre(nx, ny)
      real(wp), intent(inout) :: uhbt_sum(nx + 1, ny)
      real(wp), intent(inout) :: vhbt_sum(nx, ny + 1)
      real(wp), intent(inout) :: bt_zeta_corner(nx + 1, ny + 1)
      type(local_BT_cont_u_type), intent(in) :: BTCL_u(nx + 1, ny)
      type(local_BT_cont_v_type), intent(in) :: BTCL_v(nx, ny + 1)
      integer :: i, j
      real(wp) :: h_face_E, h_face_W, h_face_N, h_face_S, ubt_R, ubt_L, vbt_N, vbt_S
      real(wp) :: flux_x_R, flux_x_L, flux_y_N, flux_y_S, div_h_u
      logical :: in_band

      !$acc kernels async(1) &
      !$acc   present(bt_H_ref, bt_eta, bt_ubt, bt_ubt_prev, bt_vbt, bt_vbt_prev, dy_cu, &
      !$acc           dx_cv, dy_cv, dx_cu, iarea_t, iarea_bu, area_cu, area_cv, bt_eta_new, &
      !$acc           uhbt_sum, vhbt_sum, bt_ke_centre, bt_zeta_corner)
      do concurrent(j=1:ny, i=1:nx) &
         local(h_face_E, h_face_W, h_face_N, h_face_S, &
               ubt_R, ubt_L, vbt_N, vbt_S, &
               flux_x_R, flux_x_L, flux_y_N, flux_y_S, div_h_u, in_band)
         ! March-in physical-edge emulation: cells beyond the effective
         ! band do not exist in v1 — skip them entirely (their η/KE/ζ
         ! are never consumed by band cells once the closures below are
         ! anchored at ilo_c/ihi_c/jlo_c/jhi_c, and skipping keeps their
         ! scattered uhbt_sum/vhbt_sum writes from contaminating the
         ! effective-edge face sums).  At bt_halo = 0 the band is the
         ! whole array — the branch is uniformly true, bit-identical.
         in_band = i >= ilo_c .and. i <= ihi_c .and. &
                   j >= jlo_c .and. j <= jhi_c
         if (in_band) then
         if (i < ihi_c) then
            h_face_E = 0.5_wp*((bt_H_ref(i, j) + bt_eta(i, j)) + &
                               (bt_H_ref(i + 1, j) + bt_eta(i + 1, j)))
         else
            h_face_E = bt_H_ref(i, j) + bt_eta(i, j)
         end if
         if (i > ilo_c) then
            h_face_W = 0.5_wp*((bt_H_ref(i - 1, j) + bt_eta(i - 1, j)) + &
                               (bt_H_ref(i, j) + bt_eta(i, j)))
         else
            h_face_W = bt_H_ref(i, j) + bt_eta(i, j)
         end if
         if (j < jhi_c) then
            h_face_N = 0.5_wp*((bt_H_ref(i, j) + bt_eta(i, j)) + &
                               (bt_H_ref(i, j + 1) + bt_eta(i, j + 1)))
         else
            h_face_N = bt_H_ref(i, j) + bt_eta(i, j)
         end if
         if (j > jlo_c) then
            h_face_S = 0.5_wp*((bt_H_ref(i, j - 1) + bt_eta(i, j - 1)) + &
                               (bt_H_ref(i, j) + bt_eta(i, j)))
         else
            h_face_S = bt_H_ref(i, j) + bt_eta(i, j)
         end if
         ubt_R = (1.0_wp + bebt)*bt_ubt(i + 1, j) - bebt*bt_ubt_prev(i + 1, j)
         ubt_L = (1.0_wp + bebt)*bt_ubt(i, j) - bebt*bt_ubt_prev(i, j)
         vbt_N = (1.0_wp + bebt)*bt_vbt(i, j + 1) - bebt*bt_vbt_prev(i, j + 1)
         vbt_S = (1.0_wp + bebt)*bt_vbt(i, j) - bebt*bt_vbt_prev(i, j)
         if (use_bct_k) then
            ! Flux-bounded BT continuity — see the linear-substep
            ! comment for rationale.  Fed the BEBT-projected face
            ! velocities so BT_cont and BT_PROJECT_VELOCITY compose
            ! (bebt=0 ⇒ projection is a no-op, bit-identical).
            flux_x_R = find_uhbt(ubt_R, BTCL_u(i + 1, j))*dy_cu(i + 1, j)
            flux_x_L = find_uhbt(ubt_L, BTCL_u(i, j))*dy_cu(i, j)
            flux_y_N = find_vhbt(vbt_N, BTCL_v(i, j + 1))*dx_cv(i, j + 1)
            flux_y_S = find_vhbt(vbt_S, BTCL_v(i, j))*dx_cv(i, j)
         else if (use_uph_k) then
            ! Upstream-PPM h_face from the slow ML snapshot, held constant across the
            ! substep (`h_face_up_x` = Σ_k h_layer(upstream) at stage top = (H_ref +
            ! eta)_upstream). The centred eta anomaly is deliberately omitted (adding it
            ! would double-count eta_at_top); the eta change during the substep is
            ! O(sub-cm) against H ~ 100s m. Uses BEBT-projected velocities (bebt=0 ⇒
            ! bit-identical).
            flux_x_R = h_face_up_x(i + 1, j)*ubt_R*dy_cu(i + 1, j)
            flux_x_L = h_face_up_x(i, j)*ubt_L*dy_cu(i, j)
            flux_y_N = h_face_up_y(i, j + 1)*vbt_N*dx_cv(i, j + 1)
            flux_y_S = h_face_up_y(i, j)*vbt_S*dx_cv(i, j)
         else
            flux_x_R = h_face_E*ubt_R*dy_cu(i + 1, j)
            flux_x_L = h_face_W*ubt_L*dy_cu(i, j)
            flux_y_N = h_face_N*vbt_N*dx_cv(i, j + 1)
            flux_y_S = h_face_S*vbt_S*dx_cv(i, j)
         end if
         ! Conservative transport divergence · iareaT (= inv_dx/inv_dy on uniform).
         div_h_u = ((flux_x_R - flux_x_L) + (flux_y_N - flux_y_S))*iarea_t(i, j)
         bt_eta_new(i, j) = bt_eta(i, j) - dt_inner*div_h_u
         ! MOM6-style transport accumulator.  Cell (i,j) owns its
         ! east face (i+1, j) and north face (i, j+1).  Uses the
         ! BEBT-projected face velocity for consistency with the
         ! η flux divergence above.
         uhbt_sum(i + 1, j) = uhbt_sum(i + 1, j) + flux_x_R
         vhbt_sum(i, j + 1) = vhbt_sum(i, j + 1) + flux_y_N
         ! KE (centre) and interior ζ (NE corner) read only the
         ! pre-update ubt/vbt and write disjoint arrays, so they ride
         ! along Pass 1's sweep — bit-identical, one fewer launch each.
         ! Wall-ζ closure stays below (it overwrites the corners).
         bt_ke_centre(i, j) = 0.25_wp*iarea_t(i, j)*( &
                              area_cu(i, j)*bt_ubt(i, j)**2 + &
                              area_cu(i + 1, j)*bt_ubt(i + 1, j)**2 + &
                              area_cv(i, j)*bt_vbt(i, j)**2 + &
                              area_cv(i, j + 1)*bt_vbt(i, j + 1)**2)
         if (i >= ilo_c + 1 .and. j >= jlo_c + 1) then
            bt_zeta_corner(i, j) = &
               ((bt_vbt(i, j)*dy_cv(i, j) - bt_vbt(i - 1, j)*dy_cv(i - 1, j)) - &
                (bt_ubt(i, j)*dx_cu(i, j) - bt_ubt(i, j - 1)*dx_cu(i, j - 1)))* &
               iarea_bu(i, j)
         end if
         end if   ! in_band
      end do
      !$acc end kernels
   end subroutine bsn_pass1_bct_impl

   subroutine bsn_obc_ib_u_impl(nx, ny, i_face, i_int, i_in2, sgn, G, dt_inner, use_ff, idx_cu, bt_H_ref, &
                                bt_eta, eta_ib, ib_ref, bt_ubt)
      !! `[ocean.psurf] obc_inverse_barometer` on a west or east edge: the radiation of Pass 2b is linear in the
      !! sea level at the edge, so that of `eta - (eta_ib - ib_ref)` is that of `eta` less the same form of `eta_ib - ib_ref`.
      integer, intent(in) :: nx, ny, i_face, i_int, i_in2
         !! The edge face, its cell inside, and the next cell inside.
      real(wp), intent(in) :: sgn
         !! Outward normal: -1 west, +1 east.
      real(wp), intent(in) :: G, dt_inner, ib_ref
      logical, intent(in) :: use_ff
      real(wp), intent(in) :: idx_cu(nx + 1, ny), bt_H_ref(nx, ny), bt_eta(nx, ny), eta_ib(nx, ny)
      real(wp), intent(inout) :: bt_ubt(nx + 1, ny)
      integer :: j
      real(wp) :: D_int, cfl, ib_in

      !$acc kernels async(1) present(bt_ubt, bt_eta, eta_ib, bt_H_ref, idx_cu)
      do concurrent(j=1:ny) local(D_int, cfl, ib_in)
         D_int = max(bt_H_ref(i_int, j) + bt_eta(i_int, j), 1.0e-6_wp)
         if (use_ff) then
            cfl = min(dt_inner*sqrt(G*D_int)*idx_cu(i_face, j), 1.0_wp)
            ib_in = 0.5_wp*((eta_ib(i_int, j) - ib_ref) + (0.5_wp - cfl)*(eta_ib(i_int, j) - eta_ib(i_in2, j)))
         else
            ib_in = eta_ib(i_int, j) - ib_ref
         end if
         bt_ubt(i_face, j) = bt_ubt(i_face, j) - sgn*sqrt(G/D_int)*ib_in
      end do
      !$acc end kernels
   end subroutine bsn_obc_ib_u_impl

   subroutine bsn_obc_ib_v_impl(nx, ny, j_face, j_int, j_in2, sgn, G, dt_inner, use_ff, idy_cv, bt_H_ref, &
                                bt_eta, eta_ib, ib_ref, bt_vbt)
      !! `bsn_obc_ib_u_impl` on a south (`sgn = -1`) or north (`+1`) edge.
      integer, intent(in) :: nx, ny, j_face, j_int, j_in2
      real(wp), intent(in) :: sgn, G, dt_inner, ib_ref
      logical, intent(in) :: use_ff
      real(wp), intent(in) :: idy_cv(nx, ny + 1), bt_H_ref(nx, ny), bt_eta(nx, ny), eta_ib(nx, ny)
      real(wp), intent(inout) :: bt_vbt(nx, ny + 1)
      integer :: i
      real(wp) :: D_int, cfl, ib_in

      !$acc kernels async(1) present(bt_vbt, bt_eta, eta_ib, bt_H_ref, idy_cv)
      do concurrent(i=1:nx) local(D_int, cfl, ib_in)
         D_int = max(bt_H_ref(i, j_int) + bt_eta(i, j_int), 1.0e-6_wp)
         if (use_ff) then
            cfl = min(dt_inner*sqrt(G*D_int)*idy_cv(i, j_face), 1.0_wp)
            ib_in = 0.5_wp*((eta_ib(i, j_int) - ib_ref) + (0.5_wp - cfl)*(eta_ib(i, j_int) - eta_ib(i, j_in2)))
         else
            ib_in = eta_ib(i, j_int) - ib_ref
         end if
         bt_vbt(i, j_face) = bt_vbt(i, j_face) - sgn*sqrt(G/D_int)*ib_in
      end do
      !$acc end kernels
   end subroutine bsn_obc_ib_v_impl

   subroutine bsn_obc_file_u_impl(nx, ny, i_face, i_int, sgn, G, use_ff, bt_H_ref, bt_eta, u_ext, eta_ext, bt_ubt)
      !! `[ocean.obc_data]` on a west or east edge: the radiation of Pass 2b is linear in the exterior state, so
      !! that of a velocity `u_ext` and a sea level `eta_ext` is added to that of an exterior at rest. Both are 0
      !! on land, where `D_int` is the floor.
      integer, intent(in) :: nx, ny, i_face, i_int
         !! The edge face and its cell inside.
      real(wp), intent(in) :: sgn
         !! Outward normal: -1 west, +1 east.
      real(wp), intent(in) :: G
      logical, intent(in) :: use_ff
         !! The half-characteristic form takes half of the exterior state.
      real(wp), intent(in) :: bt_H_ref(nx, ny), bt_eta(nx, ny), u_ext(ny), eta_ext(ny)
      real(wp), intent(inout) :: bt_ubt(nx + 1, ny)
      integer :: j
      real(wp) :: D_int, part

      part = merge(0.5_wp, 1.0_wp, use_ff)
      !$acc kernels async(1) present(bt_ubt, bt_eta, bt_H_ref, u_ext, eta_ext)
      do concurrent(j=1:ny) local(D_int)
         D_int = max(bt_H_ref(i_int, j) + bt_eta(i_int, j), 1.0e-6_wp)
         bt_ubt(i_face, j) = bt_ubt(i_face, j) + part*(u_ext(j) - sgn*sqrt(G/D_int)*eta_ext(j))
      end do
      !$acc end kernels
   end subroutine bsn_obc_file_u_impl

   subroutine bsn_obc_file_v_impl(nx, ny, j_face, j_int, sgn, G, use_ff, bt_H_ref, bt_eta, v_ext, eta_ext, bt_vbt)
      !! `bsn_obc_file_u_impl` on a south (`sgn = -1`) or north (`+1`) edge.
      integer, intent(in) :: nx, ny, j_face, j_int
      real(wp), intent(in) :: sgn, G
      logical, intent(in) :: use_ff
      real(wp), intent(in) :: bt_H_ref(nx, ny), bt_eta(nx, ny), v_ext(nx), eta_ext(nx)
      real(wp), intent(inout) :: bt_vbt(nx, ny + 1)
      integer :: i
      real(wp) :: D_int, part

      part = merge(0.5_wp, 1.0_wp, use_ff)
      !$acc kernels async(1) present(bt_vbt, bt_eta, bt_H_ref, v_ext, eta_ext)
      do concurrent(i=1:nx) local(D_int)
         D_int = max(bt_H_ref(i, j_int) + bt_eta(i, j_int), 1.0e-6_wp)
         bt_vbt(i, j_face) = bt_vbt(i, j_face) + part*(v_ext(i) - sgn*sqrt(G/D_int)*eta_ext(i))
      end do
      !$acc end kernels
   end subroutine bsn_obc_file_v_impl

   subroutine bsn_pass2b_impl(nx, ny, jlo_c, jhi_c, i_w_face, i_e_face, bebt, w_nl, G, dt_inner, tide_on, &
                              wd_on, wd_dry_k, uzw, uze, ucw, uce, clamped_u_w, clamped_u_e, bt_ubt, &
                              bt_ubt_prev, bt_vbt, bt_zeta_corner, f_corner, bt_ke_centre, idx_cu, bt_eta, &
                              eta_forcing, bt_rem_u, force_u, bt_H_ref, wd_wet_dyn, wd_open_u, rig_on, &
                              rnx, rny, rig_c, rig_eo)
      !! Pass 2b (u_bt update at interior east faces) of `barotropic_substep_nonlinear`.
      !! Flat explicit-shape impl: ifx re-maps a derived-type parent on every launch.
      integer, intent(in) :: nx, ny, jlo_c, jhi_c, i_w_face, i_e_face, rnx, rny
      real(wp), intent(in) :: bebt, w_nl, G, dt_inner, wd_dry_k, clamped_u_w, clamped_u_e
      logical, intent(in) :: tide_on, wd_on, uzw, uze, ucw, uce, rig_on
      real(wp), intent(in) :: rig_c(rnx, rny), rig_eo(rnx, rny)
         !! Rigid-ice coefficient and the substep's `eta_pred - eta`: `(nx, ny)` under `rig_on`,
         !! the unread 1 x 1 workspace otherwise.
      real(wp), intent(inout) :: bt_ubt(nx + 1, ny), bt_ubt_prev(nx + 1, ny), wd_open_u(nx + 1, ny)
      real(wp), intent(in) :: bt_vbt(nx, ny + 1)
      real(wp), intent(in) :: bt_zeta_corner(nx + 1, ny + 1), f_corner(nx + 1, ny + 1)
      real(wp), intent(in) :: bt_ke_centre(nx, ny), bt_eta(nx, ny), eta_forcing(nx, ny), bt_H_ref(nx, ny)
      real(wp), intent(in) :: wd_wet_dyn(nx, ny)
      real(wp), intent(in) :: idx_cu(nx + 1, ny), bt_rem_u(nx + 1, ny), force_u(nx + 1, ny)
      integer :: i, j
      real(wp) :: zeta_at_u, f_at_u, v_at_u, ke_grad_x, d_eta, wet_l, wet_r, zb_l, zb_r, open_f

      !$acc kernels async(1) &
      !$acc   present(bt_ubt, bt_ubt_prev, bt_vbt, bt_zeta_corner, f_corner, bt_ke_centre, &
      !$acc           idx_cu, bt_eta, bt_rem_u, force_u, bt_H_ref, rig_c, rig_eo)
      do concurrent(j=1:ny, i=2:nx) &
         local(zeta_at_u, f_at_u, v_at_u, ke_grad_x, d_eta, &
               wet_l, wet_r, zb_l, zb_r, open_f)
         if (bebt > 0.0_wp) bt_ubt_prev(i, j) = bt_ubt(i, j)
         zeta_at_u = w_nl*0.5_wp*(bt_zeta_corner(i, j) + bt_zeta_corner(i, j + 1))
         f_at_u = 0.5_wp*(f_corner(i, j) + f_corner(i, j + 1))
         ! One-sided rows anchored at the EFFECTIVE array edge (jlo_c/jhi_c
         ! reduce to 1/ny at bt_halo = 0 — bit-identical).
         if (j > jlo_c .and. j < jhi_c) then
            v_at_u = 0.25_wp*(bt_vbt(i - 1, j) + bt_vbt(i - 1, j + 1) + &
                              bt_vbt(i, j) + bt_vbt(i, j + 1))
         else if (j == jlo_c) then
            v_at_u = 0.5_wp*(bt_vbt(i - 1, j + 1) + bt_vbt(i, j + 1))
         else
            v_at_u = 0.5_wp*(bt_vbt(i - 1, j) + bt_vbt(i, j))
         end if
         ke_grad_x = w_nl*(bt_ke_centre(i, j) - bt_ke_centre(i - 1, j))*idx_cu(i, j)
         d_eta = bt_eta(i, j) - bt_eta(i - 1, j)
         if (tide_on) d_eta = d_eta - (eta_forcing(i, j) - eta_forcing(i - 1, j))
         ! Rigid sea ice: the dynamic surface pressure (as a height) joins the gradient (MOM6
         ! `btloop_add_dyn_PF`), read at the points the term above reads.
         if (rig_on) d_eta = d_eta + (rig_c(i, j)*rig_eo(i, j) - rig_c(i - 1, j)*rig_eo(i - 1, j))
         ! Multiplicative drag damping (MOM6 bt_rem_u):
         ! ubt_new = bt_rem · (ubt_old + dt·forces).  When the
         ! `bt_substep_drag` knob is off, `bt_rem_u` stays at 1.0
         ! (init value) and this collapses to the standard FBE update.
         bt_ubt(i, j) = bt_rem_u(i, j)*( &
                        bt_ubt(i, j) + dt_inner*( &
                        (zeta_at_u + f_at_u)*v_at_u &
                        - G*d_eta*idx_cu(i, j) &
                        - ke_grad_x &
                        + force_u(i, j)))
         if (wd_on) then
            ! Bed-blocking gate (wet/dry, plan §3.4): a face into a dry
            ! cell is a WALL unless the wet side's surface stands above
            ! the dry side's bed elevation (+ dry_depth headroom) —
            ! without this the drying-bank face feels a spurious PGF from
            ! the ghost surface (eta_dry ≈ bed) and the front lags the
            ! analytic shoreline.  Uniform branch inside the one DC loop
            ! (splitting per-case doubles GPU launches).  open_f is a
            ! single-assignment merge — no local reassignment.
            wet_l = wd_wet_dyn(i - 1, j)
            wet_r = wd_wet_dyn(i, j)
            zb_l = -bt_H_ref(i - 1, j)
            zb_r = -bt_H_ref(i, j)
            open_f = merge(1.0_wp, 0.0_wp, &
                           (wet_l > 0.5_wp .and. wet_r > 0.5_wp) .or. &
                           (wet_l > 0.5_wp .and. &
                            bt_eta(i - 1, j) > zb_r + wd_dry_k) .or. &
                           (wet_r > 0.5_wp .and. &
                            bt_eta(i, j) > zb_l + wd_dry_k))
            wd_open_u(i, j) = open_f
            bt_ubt(i, j) = bt_ubt(i, j)*open_f
         end if
         ! Fused wall BC (u): the select-case's `default` (zero) / CLAMPED (constant)
         ! legs, applied after the wet/dry gate exactly where the stand-alone sweep
         ! applied them.  Branch-free selects; all flags false unless fuse_u.
         bt_ubt(i, j) = merge(0.0_wp, bt_ubt(i, j), &
                              (uzw .and. i == i_w_face) .or. (uze .and. i == i_e_face))
         bt_ubt(i, j) = merge(clamped_u_w, bt_ubt(i, j), ucw .and. i == i_w_face)
         bt_ubt(i, j) = merge(clamped_u_e, bt_ubt(i, j), uce .and. i == i_e_face)
      end do
      !$acc end kernels
   end subroutine bsn_pass2b_impl

   subroutine bsn_pass2c_impl(nx, ny, ilo_c, ihi_c, j_s_face, j_n_face, bebt, w_nl, G, dt_inner, tide_on, &
                              wd_on, wd_dry_k, vzs, vzn, vcs, vcn, clamped_v_s, clamped_v_n, bt_vbt, &
                              bt_vbt_prev, bt_ubt, bt_zeta_corner, f_corner, bt_ke_centre, idy_cv, bt_eta, &
                              eta_forcing, bt_rem_v, force_v, bt_H_ref, wd_wet_dyn, wd_open_v, rig_on, &
                              rnx, rny, rig_c, rig_eo)
      !! Pass 2c (v_bt update at interior north faces) of `barotropic_substep_nonlinear`.
      !! Flat explicit-shape impl: ifx re-maps a derived-type parent on every launch.
      integer, intent(in) :: nx, ny, ilo_c, ihi_c, j_s_face, j_n_face, rnx, rny
      real(wp), intent(in) :: bebt, w_nl, G, dt_inner, wd_dry_k, clamped_v_s, clamped_v_n
      logical, intent(in) :: tide_on, wd_on, vzs, vzn, vcs, vcn, rig_on
      real(wp), intent(in) :: rig_c(rnx, rny), rig_eo(rnx, rny)
         !! As in `bsn_pass2b_impl`.
      real(wp), intent(inout) :: bt_vbt(nx, ny + 1), bt_vbt_prev(nx, ny + 1), wd_open_v(nx, ny + 1)
      real(wp), intent(in) :: bt_ubt(nx + 1, ny)
      real(wp), intent(in) :: bt_zeta_corner(nx + 1, ny + 1), f_corner(nx + 1, ny + 1)
      real(wp), intent(in) :: bt_ke_centre(nx, ny), bt_eta(nx, ny), eta_forcing(nx, ny), bt_H_ref(nx, ny)
      real(wp), intent(in) :: wd_wet_dyn(nx, ny)
      real(wp), intent(in) :: idy_cv(nx, ny + 1), bt_rem_v(nx, ny + 1), force_v(nx, ny + 1)
      integer :: i, j
      real(wp) :: zeta_at_v, f_at_v, u_at_v, ke_grad_y, d_eta, wet_l, wet_r, zb_l, zb_r, open_f

      !$acc kernels async(1) &
      !$acc   present(bt_vbt, bt_vbt_prev, bt_ubt, bt_zeta_corner, f_corner, bt_ke_centre, &
      !$acc           idy_cv, bt_eta, bt_rem_v, force_v, bt_H_ref, rig_c, rig_eo)
      do concurrent(j=2:ny, i=1:nx) &
         local(zeta_at_v, f_at_v, u_at_v, ke_grad_y, d_eta, &
               wet_l, wet_r, zb_l, zb_r, open_f)
         if (bebt > 0.0_wp) bt_vbt_prev(i, j) = bt_vbt(i, j)
         zeta_at_v = w_nl*0.5_wp*(bt_zeta_corner(i, j) + bt_zeta_corner(i + 1, j))
         f_at_v = 0.5_wp*(f_corner(i, j) + f_corner(i + 1, j))
         ! One-sided columns anchored at the EFFECTIVE array edge
         ! (ilo_c/ihi_c reduce to 1/nx at bt_halo = 0 — bit-identical).
         if (i > ilo_c .and. i < ihi_c) then
            u_at_v = 0.25_wp*(bt_ubt(i, j - 1) + bt_ubt(i + 1, j - 1) + &
                              bt_ubt(i, j) + bt_ubt(i + 1, j))
         else if (i == ilo_c) then
            u_at_v = 0.5_wp*(bt_ubt(i + 1, j - 1) + bt_ubt(i + 1, j))
         else
            u_at_v = 0.5_wp*(bt_ubt(i, j - 1) + bt_ubt(i, j))
         end if
         ke_grad_y = w_nl*(bt_ke_centre(i, j) - bt_ke_centre(i, j - 1))*idy_cv(i, j)
         d_eta = bt_eta(i, j) - bt_eta(i, j - 1)
         if (tide_on) d_eta = d_eta - (eta_forcing(i, j) - eta_forcing(i, j - 1))
         if (rig_on) d_eta = d_eta + (rig_c(i, j)*rig_eo(i, j) - rig_c(i, j - 1)*rig_eo(i, j - 1))
         ! Multiplicative drag damping (MOM6 bt_rem_v).  See u-side
         ! comment above; same no-op-when-knob-off semantics.
         bt_vbt(i, j) = bt_rem_v(i, j)*( &
                        bt_vbt(i, j) + dt_inner*( &
                        -(zeta_at_v + f_at_v)*u_at_v &
                        - G*d_eta*idy_cv(i, j) &
                        - ke_grad_y &
                        + force_v(i, j)))
         if (wd_on) then
            ! Bed-blocking gate — v-face mirror of the Pass-2b comment.
            wet_l = wd_wet_dyn(i, j - 1)
            wet_r = wd_wet_dyn(i, j)
            zb_l = -bt_H_ref(i, j - 1)
            zb_r = -bt_H_ref(i, j)
            open_f = merge(1.0_wp, 0.0_wp, &
                           (wet_l > 0.5_wp .and. wet_r > 0.5_wp) .or. &
                           (wet_l > 0.5_wp .and. &
                            bt_eta(i, j - 1) > zb_r + wd_dry_k) .or. &
                           (wet_r > 0.5_wp .and. &
                            bt_eta(i, j) > zb_l + wd_dry_k))
            wd_open_v(i, j) = open_f
            bt_vbt(i, j) = bt_vbt(i, j)*open_f
         end if
         ! Fused wall BC (v), mirror of the u legs in Pass 2b.
         bt_vbt(i, j) = merge(0.0_wp, bt_vbt(i, j), &
                              (vzs .and. j == j_s_face) .or. (vzn .and. j == j_n_face))
         bt_vbt(i, j) = merge(clamped_v_s, bt_vbt(i, j), vcs .and. j == j_s_face)
         bt_vbt(i, j) = merge(clamped_v_n, bt_vbt(i, j), vcn .and. j == j_n_face)
      end do
      !$acc end kernels
   end subroutine bsn_pass2c_impl

   subroutine bsn_rig_eo_impl(nx, ny, dt_inner, bt_H_ref, bt_eta, bt_ubt, bt_vbt, dy_cu, dx_cv, iarea_t, &
                              rig_eo)
      !! Rigid sea ice: `rig_eo = eta_pred - eta`, the forward change of `bt_eta` over one substep
      !! under the substep's starting velocities (MOM6 `btloop_eta_predictor`), with centred face
      !! depths `H_ref + eta`. Every cell, one-sided at the array edge, as Pass 1 (rigid ice
      !! refuses `bt_halo > 0`).
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: dt_inner
      real(wp), intent(in) :: bt_H_ref(nx, ny), bt_eta(nx, ny), iarea_t(nx, ny)
      real(wp), intent(in) :: bt_ubt(nx + 1, ny), dy_cu(nx + 1, ny)
      real(wp), intent(in) :: bt_vbt(nx, ny + 1), dx_cv(nx, ny + 1)
      real(wp), intent(inout) :: rig_eo(nx, ny)
      integer :: i, j
      real(wp) :: h_face_E, h_face_W, h_face_N, h_face_S, div_h_u

      !$acc kernels async(1) present(bt_H_ref, bt_eta, iarea_t, bt_ubt, dy_cu, bt_vbt, dx_cv, rig_eo)
      do concurrent(j=1:ny, i=1:nx) local(h_face_E, h_face_W, h_face_N, h_face_S, div_h_u)
         h_face_E = bt_H_ref(i, j) + bt_eta(i, j)
         h_face_W = h_face_E
         h_face_N = h_face_E
         h_face_S = h_face_E
         if (i < nx) h_face_E = 0.5_wp*(h_face_E + (bt_H_ref(i + 1, j) + bt_eta(i + 1, j)))
         if (i > 1) h_face_W = 0.5_wp*((bt_H_ref(i - 1, j) + bt_eta(i - 1, j)) + h_face_W)
         if (j < ny) h_face_N = 0.5_wp*(h_face_N + (bt_H_ref(i, j + 1) + bt_eta(i, j + 1)))
         if (j > 1) h_face_S = 0.5_wp*((bt_H_ref(i, j - 1) + bt_eta(i, j - 1)) + h_face_S)
         div_h_u = ((h_face_E*bt_ubt(i + 1, j)*dy_cu(i + 1, j) - h_face_W*bt_ubt(i, j)*dy_cu(i, j)) + &
                    (h_face_N*bt_vbt(i, j + 1)*dx_cv(i, j + 1) - h_face_S*bt_vbt(i, j)*dx_cv(i, j)))* &
                   iarea_t(i, j)
         rig_eo(i, j) = -dt_inner*div_h_u
      end do
      !$acc end kernels
   end subroutine bsn_rig_eo_impl

   subroutine barotropic_substep_nonlinear_interior(grid, metrics, bt_work, f_corner, &
                                                    n_steps, dt_inner, bc, t, eta_forcing)
      !! Interior (normal-width) entry point for the nonlinear barotropic
      !! fast loop.  Unpacks the `bt_work` fast-loop arrays and forwards them
      !! to `barotropic_substep_nonlinear` (bt_halo=0), so the ~20-array
      !! plumbing lives here once instead of at every call site.  The optional
      !! `bc`/`t`/`eta_forcing` propagate by absence (F2018 15.5.2.13), so this
      !! single entry reproduces the former present()-branch call variants
      !! bit-for-bit.  See `bt_wide_substep` for the wide-halo march-in twin.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(barotropic_workstate_t), intent(inout) :: bt_work
      real(wp), intent(in) :: f_corner(grid%nx_total + 1, grid%ny_total + 1)
         !! Coriolis at corners (`coriolis_adv_t%f_corner`); forwarded read-only.
      integer, intent(in) :: n_steps
      real(wp), intent(in) :: dt_inner
      type(ocean_bc_state_t), intent(inout), optional :: bc
      real(wp), intent(in), optional :: t
      real(wp), intent(in), optional :: eta_forcing(grid%nx_total, grid%ny_total)
      logical :: inhalo
         !! In-halo march active on a decomposed run (entry/exit exchanges).

      inhalo = bt_work%inhalo_stride > 0 .and. ocean_halo_is_decomposed()
      if (inhalo) then
         ! In-halo march entry: every ghost-band input of the first substeps
         ! must be an exact image of its owner (the skipped exchanges never
         ! refresh them).  Once per solve: the state, the slow force and the
         ! bt_rem weights.  (One rank: the fast loop's own periodic wrap
         ! covers it, the off path exchanges none of these.)
         call profiler_start("ocean_comms_bt")
         !$acc wait(1)
         call ocean_halo_packed_wide(grid%nghost, bt_work%bt_eta, bt_work%bt_ubt, bt_work%bt_vbt, &
                                     xa=bt_work%F_bt_u_fast, xb=bt_work%bt_rem_u, &
                                     ya=bt_work%F_bt_v_fast, yb=bt_work%bt_rem_v)
         call profiler_stop("ocean_comms_bt")
      end if
      call barotropic_substep_nonlinear(grid, bt_work, &
                                        bt_work%F_bt_u_fast, bt_work%F_bt_v_fast, &
                                        n_steps, dt_inner, &
                                        bt_eta=bt_work%bt_eta, bt_H_ref=bt_work%bt_H_ref, &
                                        bt_eta_new=bt_work%bt_eta_new, bt_ke_centre=bt_work%bt_ke_centre, &
                                        eta_sum=bt_work%eta_sum, bt_eta_end=bt_work%bt_eta_end, &
                                        bt_ubt=bt_work%bt_ubt, bt_ubt_prev=bt_work%bt_ubt_prev, &
                                        bt_rem_u=bt_work%bt_rem_u, ubt_sum=bt_work%ubt_sum, &
                                        uhbt_sum=bt_work%uhbt_sum, bt_uhbt=bt_work%bt_uhbt, &
                                        bt_ubt_end=bt_work%bt_ubt_end, &
                                        bt_vbt=bt_work%bt_vbt, bt_vbt_prev=bt_work%bt_vbt_prev, &
                                        bt_rem_v=bt_work%bt_rem_v, vbt_sum=bt_work%vbt_sum, &
                                        vhbt_sum=bt_work%vhbt_sum, bt_vhbt=bt_work%bt_vhbt, &
                                        bt_vbt_end=bt_work%bt_vbt_end, &
                                        bt_zeta_corner=bt_work%bt_zeta_corner, &
                                        f_corner=f_corner, &
                                        area_cu=metrics%areaCu, area_cv=metrics%areaCv, &
                                        dx_cu=metrics%dxCu, dx_cv=metrics%dx_cv_bt, &
                                        dy_cu=metrics%dy_cu_bt, dy_cv=metrics%dyCv, &
                                        iarea_bu=metrics%iareaBu, iarea_t=metrics%iareaT, &
                                        idx_cu=metrics%idxCu, idy_cv=metrics%idyCv, &
                                        bc=bc, t=t, eta_forcing=eta_forcing)
      if (inhalo) then
         ! The time-mean transports accumulated the inexact ghost march of
         ! the skipped substeps; the slow continuity renormalises on them.
         call profiler_start("ocean_comms_bt")
         call ocean_halo_face_x(bt_work%bt_uhbt)
         call ocean_halo_face_y(bt_work%bt_vhbt)
         call profiler_stop("ocean_comms_bt")
      end if
   end subroutine barotropic_substep_nonlinear_interior

   subroutine wide_poison_prev(nx, ny, bt_ubt_prev, bt_vbt_prev, pmode, pz, &
                               pz_w, pz_e, pz_s, pz_n, ioff, joff)
      !! Wide march-in poison hook, previous-substep velocities: after `k` substeps
      !! without an exchange `ubt_prev`/`vbt_prev` are valid from face `k + 1`
      !! (the stash is the previous substep's u), so the outer `pz = k` layers
      !! are overwritten with rank-dependent garbage.
      integer, intent(in) :: nx, ny, pmode, pz, ioff, joff
      logical, intent(in) :: pz_w, pz_e, pz_s, pz_n
      real(wp), intent(inout) :: bt_ubt_prev(nx + 1, ny)
      real(wp), intent(inout) :: bt_vbt_prev(nx, ny + 1)
      integer :: i, j
      real(wp) :: qnan
      qnan = ieee_value(1.0_wp, ieee_quiet_nan)
      !$acc wait(1)
      !$acc kernels async(1) present(bt_ubt_prev, bt_vbt_prev)
      do concurrent(j=1:ny, i=1:nx + 1)
         if ((pz_w .and. i <= pz) .or. (pz_e .and. i > nx + 1 - pz) .or. &
             (pz_s .and. j <= pz) .or. (pz_n .and. j > ny - pz)) then
            bt_ubt_prev(i, j) = poison_value(pmode, i + ioff + 3000, j + joff, qnan)
         end if
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         if ((pz_w .and. i <= pz) .or. (pz_e .and. i > nx - pz) .or. &
             (pz_s .and. j <= pz) .or. (pz_n .and. j > ny + 1 - pz)) then
            bt_vbt_prev(i, j) = poison_value(pmode, i + ioff, j + joff + 4000, qnan)
         end if
      end do
      !$acc end kernels
      !$acc wait(1)
   end subroutine wide_poison_prev

   subroutine inhalo_poison_ghosts(nx, ny, bt_eta, bt_ubt, bt_vbt, pmode, pz, &
                                   pz_w, pz_e, pz_s, pz_n, ioff, joff)
      !! Test hook behind `RDB_BT_INHALO_POISON` (1 finite garbage, 2 NaN,
      !! +10 per extra layer): overwrite the `pz` outer ghost layers at MPI
      !! seams with rank-dependent garbage between exchanges.
      integer, intent(in) :: nx, ny, pmode, pz, ioff, joff
      logical, intent(in) :: pz_w, pz_e, pz_s, pz_n
      real(wp), intent(inout) :: bt_eta(nx, ny)
      real(wp), intent(inout) :: bt_ubt(nx + 1, ny)
      real(wp), intent(inout) :: bt_vbt(nx, ny + 1)
      integer :: i, j
      real(wp) :: qnan
      qnan = ieee_value(1.0_wp, ieee_quiet_nan)
      !$acc wait(1)
      !$acc kernels async(1) present(bt_eta, bt_ubt, bt_vbt)
      do concurrent(j=1:ny, i=1:nx)
         if ((pz_w .and. i <= pz) .or. (pz_e .and. i > nx - pz) .or. &
             (pz_s .and. j <= pz) .or. (pz_n .and. j > ny - pz)) then
            bt_eta(i, j) = poison_value(pmode, i + ioff, j + joff, qnan)
         end if
      end do
      do concurrent(j=1:ny, i=1:nx + 1)
         if ((pz_w .and. i <= pz + 1) .or. (pz_e .and. i > nx - pz) .or. &
             (pz_s .and. j <= pz) .or. (pz_n .and. j > ny - pz)) then
            bt_ubt(i, j) = poison_value(pmode, i + ioff, j + joff + 1000, qnan)
         end if
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         if ((pz_w .and. i <= pz + 1) .or. (pz_e .and. i > nx - pz - 1) .or. &
             (pz_s .and. j <= pz + 1) .or. (pz_n .and. j > ny - pz)) then
            bt_vbt(i, j) = poison_value(pmode, i + ioff + 2000, j + joff, qnan)
         end if
      end do
      !$acc end kernels
      !$acc wait(1)
   end subroutine inhalo_poison_ghosts

end module rdb_barotropic_substep
