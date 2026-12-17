!! Barotropic ↔ multilayer coupling kernels for the split-explicit ocean
!! driver — the bt↔ml bridges run around each barotropic-substep call:
!! `derive_bt_from_layers` (layers → bt state, depth-averaged),
!! `sum_slow_tendencies_into_F_slow` (per-kernel scratch → composite F_slow),
!! `face_depth_mean_u/_v` (3D slow tendency → 2D face forcing),
!! `apply_bt_correction` (bt time-mean → per-layer correction + h rescale).
module rdb_barotropic_coupling
   use rdb_constants, only: wp, GRAVITY, H_DIV_EPS, H_VANISHED, FRHAT_HYBRID, FRHAT_ARITHMETIC
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_grid, only: hgrid_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_barotropic_workstate, only: barotropic_workstate_t, local_BT_cont_u_type, &
                                       local_BT_cont_v_type
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_coriolis_adv, only: coriolis_adv_t
   use rdb_ocean_pressure_force, only: ocean_pressure_force_t, OPGF_VARIANT_FV_MOM6, &
                                       OPGF_VARIANT_GPRIME
   use rdb_ocean_horizontal_viscosity, only: ocean_horizontal_viscosity_t
   use rdb_ocean_bottom_drag, only: ocean_bottom_drag_t
   use rdb_ocean_top_drag, only: ocean_top_drag_t
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   use rdb_ocean_boundary_types, only: OBC_PERIODIC, OBC_TRIPOLAR_FOLD
   implicit none
   private

   public :: derive_bt_from_layers
   public :: compute_h_face_upstream
   public :: sum_slow_tendencies_into_F_slow
   public :: add_top_drag_into_F_slow
   public :: subtract_fast_cor_ref
   public :: set_cor_ref_velocity
   public :: face_depth_mean_u
   public :: face_depth_mean_v
   public :: face_depth_mean_rem_u
   public :: face_depth_mean_rem_v
   public :: apply_bt_correction
   public :: snapshot_eta_PF
   public :: set_fast_forcing_eta_pf
   public :: pgf_free_surface_gravity
   public :: compute_pbce
   public :: compute_gtot_faces
   public :: compute_e_anom
   public :: compute_bt_rem
   public :: reset_bt_rem
   public :: compute_bt_rem_from_visc_rem
   public :: compute_bt_rem_wave_drag
   public :: mask_bt_rem
   ! BT_cont_type producer — fills BTCL_u/v on bt_work
   public :: set_local_BT_cont_types
   ! frhat port (src/shared_module_utilities/rdb_frhat_face.inc) -- exported
   ! for its own direct unit tests; every production call site reaches it
   ! through the routines above instead.
   public :: frhat_h_face_step

   ! Floor below which a layer counts as "vanished" for FA accumulation.
   real(wp), parameter :: BTC_H_NEGLECT = 1.0e-10_wp
   ! Volume-CFL safety factor (vol_CFL = 0.5). NOTE: too loose for the
   ! upstream-h-sum producer — the closure stays in the cubic-near-zero
   ! branch (≈ naive u·h_face); real saturation needs a PPM-perturbation FA.
   real(wp), parameter :: BTC_VOL_CFL = 0.5_wp
   ! MOM6 `wt_u`'s round-off guard (its barotropic solver module parameter
   ! `subroundoff`) — only ever used inside the `wt_u` floor below.
   real(wp), parameter :: VISC_REM_SUBROUNDOFF = 1.0e-30_wp

   ! Position-independent exp/log/pow (`rdb_sm_*`): the per-face
   ! `bt_rem = av_rem**(1/n_inner)` below must not depend on a face's place
   ! in a vectorised loop, or a decomposed run rounds it differently from
   ! one rank.  Constants once here, bodies in `contains`.
#include "rdb_safe_math_consts.inc"

contains

   pure subroutine derive_bt_from_layers(grid, bt_work, ms, metrics)
      !! Populate `bt_eta`, `bt_ubt`, `bt_vbt` from the current multilayer
      !! state. `bt_H_ref` must already be set.
      !!   bt_eta = Σ_k h_layer − H_ref;  bt_ubt = Σ_k(u·h_face)/Σ_k h_face.
      !! Face thickness averages the two abutting columns (wall faces use the
      !! single cell). With `use_upstream_h_face`, the interior face-h is the
      !! first-order upwind pick — consistent with `compute_h_face_upstream`.
      type(hgrid_t), intent(in) :: grid
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(multilayer_state_t), intent(in) :: ms
      type(ocean_metrics_t), intent(in) :: metrics
         !! REQUIRED. Under `[vcoord] zfixed_closed_faces` a closed layer carries no transport, so
         !! the face mean is over the open column only (weight `h_face·open`, `ubt` = open-column
         !! mean). Deriving `ubt_at_n` from the full column would make the fold's `Δu` mix two
         !! quantities. It was optional once: a call site omitted it and silently took the
         !! full-column branch (the `pred_corr` Coriolis-reference defect), so it is mandatory now.
         !!
         !! `metrics%use_closed_faces = .false.` (default) runs the ORIGINAL loops, byte-identical.
         !! The open branch is a separate block so the default kernel never names `open_u`/`open_v`:
         !! those are `(1,1,1)` placeholders, and indexing one inside `do concurrent` faults under
         !! `mem:separate`.

      integer :: nx, ny, nz, nx_face, ny_face
      logical :: use_upstream, use_open
      integer :: scheme

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      nx_face = size(ms%u_face_x_layer, 1)
      ny_face = size(ms%v_face_y_layer, 2)
      use_upstream = bt_work%use_upstream_h_face
      use_open = metrics%use_closed_faces
      ! Gated exactly like `compute_bt_rem_from_visc_rem`'s av_rem (see that
      ! routine's `av_rem_scheme` docstring, fix(bt) d885304234): HYBRID's
      ! shelf test is built for a genuine z_fixed/zstar partial-step bed, the
      ! only case `metrics%use_closed_faces` represents.  Off that family
      ! (hycom, eulerian_z, rho, sigma, lagrangian, ...) `href`/`e_prev`'s
      ! "shelf" has no such meaning, and HYBRID measurably corrupts the
      ! barotropic coupling there -- see FRHAT_HYBRID's gate in
      ! `face_depth_mean_u` for the full writeup and the two matrix
      ! witnesses (`decomp_hycom_visc_rem_chain`, `budget_eulerian_z_bc_pgf`)
      ! that found it.
      scheme = merge(bt_work%frhat_scheme, FRHAT_ARITHMETIC, use_open)

      if (use_open) then
         call bc_derive_bt_impl(nx, ny, nz, nx_face, ny_face, use_upstream, use_open, scheme, &
                                ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer, &
                                metrics%open_u, metrics%open_v, bt_work%bt_H_ref, &
                                bt_work%bt_eta, bt_work%bt_ubt, bt_work%bt_vbt)
      else
         ! `open_*` are `(1,1,1)` placeholders here: the face velocities
         ! stand in (right shape, mapped, `intent(in)`, never indexed).
         call bc_derive_bt_impl(nx, ny, nz, nx_face, ny_face, use_upstream, use_open, scheme, &
                                ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer, &
                                ms%u_face_x_layer, ms%v_face_y_layer, bt_work%bt_H_ref, &
                                bt_work%bt_eta, bt_work%bt_ubt, bt_work%bt_vbt)
      end if
   end subroutine derive_bt_from_layers

   pure subroutine bc_derive_bt_impl(nx, ny, nz, nx_face, ny_face, use_upstream, use_open, scheme, &
                                     h_layer, u_face_x_layer, v_face_y_layer, open_u, open_v, &
                                     bt_H_ref, bt_eta, bt_ubt, bt_vbt)
      !! Flat explicit-shape impl of `derive_bt_from_layers`: `bt_eta`, `bt_ubt`, `bt_vbt`.
      !! `open_u`/`open_v` are indexed only when `use_open`.
      integer, intent(in) :: nx, ny, nz, nx_face, ny_face
      logical, intent(in) :: use_upstream, use_open
      integer, intent(in) :: scheme
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: u_face_x_layer(nx_face, ny, nz), v_face_y_layer(nx, ny_face, nz)
      real(wp), intent(in) :: open_u(nx_face, ny, nz), open_v(nx, ny_face, nz)
      real(wp), intent(in) :: bt_H_ref(nx, ny)
      real(wp), intent(inout) :: bt_eta(nx, ny), bt_ubt(nx_face, ny), bt_vbt(nx, ny_face)
      integer :: i, j, k, il, ir, jl, jr
      real(wp) :: total_h, hu_sum, h_face_sum, h_face, hv_sum
      real(wp) :: href_l, href_r, e_prev

      do concurrent(j=1:ny, i=1:nx) local(k, total_h)
         total_h = 0.0_wp
         do k = 1, nz
            total_h = total_h + h_layer(i, j, k)
         end do
         bt_eta(i, j) = total_h - bt_H_ref(i, j)
      end do

      ! `il`/`ir` are the two columns a u-face abuts (equal at a wall, where
      ! `frhat_h_face_step` degenerates to the single available column —
      ! see that routine's docstring).  `use_upstream` (no MOM6 frhat
      ! counterpart — a roundabout-only alternative orthogonal to
      ! centred/hybrid) bypasses the frhat sweep entirely and is untouched.
      if (use_open) then
         do concurrent(j=1:ny, i=1:nx_face) &
            local(k, il, ir, href_l, href_r, e_prev, hu_sum, h_face_sum, h_face)
            il = max(1, i - 1)
            ir = min(nx, i)
            href_l = bt_H_ref(il, j)
            href_r = bt_H_ref(ir, j)
            e_prev = -0.5_wp*(href_l + href_r)
            hu_sum = 0.0_wp
            h_face_sum = 0.0_wp
            do k = 1, nz
               if (use_upstream .and. i > 1 .and. i < nx_face) then
                  if (u_face_x_layer(i, j, k) >= 0.0_wp) then
                     h_face = h_layer(i - 1, j, k)
                  else
                     h_face = h_layer(i, j, k)
                  end if
               else
                  call frhat_h_face_step(h_layer(il, j, k), h_layer(ir, j, k), &
                                         href_l, href_r, scheme, e_prev, h_face)
               end if
               h_face = h_face*open_u(i, j, k)
               hu_sum = hu_sum + u_face_x_layer(i, j, k)*h_face
               h_face_sum = h_face_sum + h_face
            end do
            if (h_face_sum > 0.0_wp) then
               bt_ubt(i, j) = hu_sum/h_face_sum
            else
               bt_ubt(i, j) = 0.0_wp
            end if
         end do
      else
         do concurrent(j=1:ny, i=1:nx_face) &
            local(k, il, ir, href_l, href_r, e_prev, hu_sum, h_face_sum, h_face)
            il = max(1, i - 1)
            ir = min(nx, i)
            href_l = bt_H_ref(il, j)
            href_r = bt_H_ref(ir, j)
            e_prev = -0.5_wp*(href_l + href_r)
            hu_sum = 0.0_wp
            h_face_sum = 0.0_wp
            do k = 1, nz
               if (use_upstream .and. i > 1 .and. i < nx_face) then
                  if (u_face_x_layer(i, j, k) >= 0.0_wp) then
                     h_face = h_layer(i - 1, j, k)
                  else
                     h_face = h_layer(i, j, k)
                  end if
               else
                  call frhat_h_face_step(h_layer(il, j, k), h_layer(ir, j, k), &
                                         href_l, href_r, scheme, e_prev, h_face)
               end if
               hu_sum = hu_sum + u_face_x_layer(i, j, k)*h_face
               h_face_sum = h_face_sum + h_face
            end do
            if (h_face_sum > 0.0_wp) then
               bt_ubt(i, j) = hu_sum/h_face_sum
            else
               bt_ubt(i, j) = 0.0_wp
            end if
         end do
      end if

      if (use_open) then
         do concurrent(j=1:ny_face, i=1:nx) &
            local(k, jl, jr, href_l, href_r, e_prev, hv_sum, h_face_sum, h_face)
            jl = max(1, j - 1)
            jr = min(ny, j)
            href_l = bt_H_ref(i, jl)
            href_r = bt_H_ref(i, jr)
            e_prev = -0.5_wp*(href_l + href_r)
            hv_sum = 0.0_wp
            h_face_sum = 0.0_wp
            do k = 1, nz
               if (use_upstream .and. j > 1 .and. j < ny_face) then
                  if (v_face_y_layer(i, j, k) >= 0.0_wp) then
                     h_face = h_layer(i, j - 1, k)
                  else
                     h_face = h_layer(i, j, k)
                  end if
               else
                  call frhat_h_face_step(h_layer(i, jl, k), h_layer(i, jr, k), &
                                         href_l, href_r, scheme, e_prev, h_face)
               end if
               h_face = h_face*open_v(i, j, k)
               hv_sum = hv_sum + v_face_y_layer(i, j, k)*h_face
               h_face_sum = h_face_sum + h_face
            end do
            if (h_face_sum > 0.0_wp) then
               bt_vbt(i, j) = hv_sum/h_face_sum
            else
               bt_vbt(i, j) = 0.0_wp
            end if
         end do
      else
         do concurrent(j=1:ny_face, i=1:nx) &
            local(k, jl, jr, href_l, href_r, e_prev, hv_sum, h_face_sum, h_face)
            jl = max(1, j - 1)
            jr = min(ny, j)
            href_l = bt_H_ref(i, jl)
            href_r = bt_H_ref(i, jr)
            e_prev = -0.5_wp*(href_l + href_r)
            hv_sum = 0.0_wp
            h_face_sum = 0.0_wp
            do k = 1, nz
               if (use_upstream .and. j > 1 .and. j < ny_face) then
                  if (v_face_y_layer(i, j, k) >= 0.0_wp) then
                     h_face = h_layer(i, j - 1, k)
                  else
                     h_face = h_layer(i, j, k)
                  end if
               else
                  call frhat_h_face_step(h_layer(i, jl, k), h_layer(i, jr, k), &
                                         href_l, href_r, scheme, e_prev, h_face)
               end if
               hv_sum = hv_sum + v_face_y_layer(i, j, k)*h_face
               h_face_sum = h_face_sum + h_face
            end do
            if (h_face_sum > 0.0_wp) then
               bt_vbt(i, j) = hv_sum/h_face_sum
            else
               bt_vbt(i, j) = 0.0_wp
            end if
         end do
      end if
   end subroutine bc_derive_bt_impl

   pure subroutine compute_h_face_upstream(grid, bt_work, ms, metrics)
      !! Per-face upstream column-sum thickness `h_face_up_x/y(I,j) =
      !! Σ_k h_layer(I_upstream,j,k)` used by the BT chain when
      !! `use_upstream_h_face = .true.`. First-order upwind pick by face-velocity
      !! sign (sampled at the top of the outer step). Wall faces use the single
      !! available cell. No-op when the knob is off.
      !!
      !! Under `[vcoord] zfixed_closed_faces` the sum is over the OPEN
      !! column instead — see `metrics` and `h_face_upstream_open_impl`.
      type(hgrid_t), intent(in) :: grid
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(multilayer_state_t), intent(in) :: ms
      type(ocean_metrics_t), intent(in) :: metrics
         !! REQUIRED, for the reason given in `derive_bt_from_layers`.
         !!
         !! `metrics%use_closed_faces = .false.` (default) runs the ORIGINAL full-column loops,
         !! byte-identical, and names neither `open_*` nor `dy_cu_bt`. `.true.` selects
         !! `h_face_upstream_open_impl`: the full-column sum would make the barotropic transport
         !! disagree with the renormalised layer transports by up to ~2 at a staircase face.

      integer :: nx, ny, nz, nx_face, ny_face

      if (.not. bt_work%use_upstream_h_face) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      nx_face = size(bt_work%h_face_up_x, 1)
      ny_face = size(bt_work%h_face_up_y, 2)

      if (metrics%use_closed_faces) then
         ! Two calls, one per porous state: with porous OFF the
         ! `por_face_area_*` arrays are the `(1,1,1)` placeholder and must
         ! NOT reach the callee's explicit-shape dummy (nvfortran builds
         ! the `do concurrent` data clause from the loop bounds, so a
         ! placeholder aborts under `mem:separate` even when the branch
         ! that indexes it is never taken).  The mask itself is the inert
         ! stand-in — right shape, already mapped, `intent(in)` at both
         ! dummies — the same device the `ocean_porous_refresh` call uses.
         if (metrics%use_porous) then
            call h_face_upstream_open_impl(nx, ny, nz, .true., ms%h_layer, &
                                           ms%u_face_x_layer, ms%v_face_y_layer, &
                                           metrics%open_u, metrics%open_v, &
                                           metrics%por_face_area_u, &
                                           metrics%por_face_area_v, &
                                           metrics%dy_cu, metrics%dx_cv, &
                                           metrics%dy_cu_bt, metrics%dx_cv_bt, &
                                           bt_work%h_face_up_x, bt_work%h_face_up_y)
         else
            call h_face_upstream_open_impl(nx, ny, nz, .false., ms%h_layer, &
                                           ms%u_face_x_layer, ms%v_face_y_layer, &
                                           metrics%open_u, metrics%open_v, &
                                           metrics%open_u, metrics%open_v, &
                                           metrics%dy_cu, metrics%dx_cv, &
                                           metrics%dy_cu_bt, metrics%dx_cv_bt, &
                                           bt_work%h_face_up_x, bt_work%h_face_up_y)
         end if
         return
      end if

      call bc_h_face_up_impl(nx, ny, nz, nx_face, ny_face, ms%h_layer, ms%u_face_x_layer, &
                             ms%v_face_y_layer, bt_work%h_face_up_x, bt_work%h_face_up_y)
   end subroutine compute_h_face_upstream

   pure subroutine bc_h_face_up_impl(nx, ny, nz, nx_face, ny_face, h_layer, u_face_x_layer, &
                                     v_face_y_layer, h_face_up_x, h_face_up_y)
      !! Flat explicit-shape impl of `compute_h_face_upstream`'s full-column (default) branch.
      integer, intent(in) :: nx, ny, nz, nx_face, ny_face
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: u_face_x_layer(nx_face, ny, nz), v_face_y_layer(nx, ny_face, nz)
      real(wp), intent(inout) :: h_face_up_x(nx_face, ny), h_face_up_y(nx, ny_face)
      integer :: i, j, k
      real(wp) :: h_sum, h_k

      ! East-face: upstream pick from u_face_x_layer sign.
      do concurrent(j=1:ny, i=1:nx_face) local(k, h_sum, h_k)
         h_sum = 0.0_wp
         do k = 1, nz
            if (i == 1) then
               h_k = h_layer(1, j, k)
            else if (i == nx_face) then
               h_k = h_layer(nx, j, k)
            else if (u_face_x_layer(i, j, k) >= 0.0_wp) then
               h_k = h_layer(i - 1, j, k)
            else
               h_k = h_layer(i, j, k)
            end if
            h_sum = h_sum + h_k
         end do
         h_face_up_x(i, j) = h_sum
      end do

      ! North-face: upstream pick from v_face_y_layer sign.
      do concurrent(j=1:ny_face, i=1:nx) local(k, h_sum, h_k)
         h_sum = 0.0_wp
         do k = 1, nz
            if (j == 1) then
               h_k = h_layer(i, 1, k)
            else if (j == ny_face) then
               h_k = h_layer(i, ny, k)
            else if (v_face_y_layer(i, j, k) >= 0.0_wp) then
               h_k = h_layer(i, j - 1, k)
            else
               h_k = h_layer(i, j, k)
            end if
            h_sum = h_sum + h_k
         end do
         h_face_up_y(i, j) = h_sum
      end do
   end subroutine bc_h_face_up_impl

   pure subroutine h_face_upstream_open_impl(nx, ny, nz, use_por, h_layer, &
                                             u_face, v_face, open_u, open_v, &
                                             por_u, por_v, dy_cu, dx_cv, &
                                             dy_cu_bt, dx_cv_bt, h_up_x, h_up_y)
      !! OPEN-column upstream face thickness, for `upstream_h_face` under `[vcoord]
      !! zfixed_closed_faces`.
      !!
      !! The barotropic transport must equal the open-column upstream transport the renormaliser
      !! uses, else its `du` is nonzero. The substep multiplies by `dy_cu_bt`, which already carries
      !! the open fraction, so a full-column sum is off by up to 2x at a staircase face.
      !!
      !! Stores `h_face_up = s·dy_cu/dy_cu_bt`, `s = Σ_k h_up,k·por_k·open_k`, so that
      !! `h_face_up·dy_cu_bt = s·dy_cu` (storing `s` would count the open fraction twice). A face
      !! with `dy_cu_bt = 0` stores `s`. `por_u`/`por_v` are never indexed when `.false.`.
      integer, intent(in) :: nx, ny, nz
      logical, intent(in) :: use_por
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: u_face(nx + 1, ny, nz), v_face(nx, ny + 1, nz)
      real(wp), intent(in) :: open_u(nx + 1, ny, nz), open_v(nx, ny + 1, nz)
      real(wp), intent(in) :: por_u(nx + 1, ny, nz), por_v(nx, ny + 1, nz)
      real(wp), intent(in) :: dy_cu(nx + 1, ny), dx_cv(nx, ny + 1)
      real(wp), intent(in) :: dy_cu_bt(nx + 1, ny), dx_cv_bt(nx, ny + 1)
      real(wp), intent(inout) :: h_up_x(nx + 1, ny), h_up_y(nx, ny + 1)

      integer :: i, j, k
      real(wp) :: s, h_k, w

      do concurrent(j=1:ny, i=1:nx + 1) local(k, s, h_k, w)
         s = 0.0_wp
         do k = 1, nz
            if (i == 1) then
               h_k = h_layer(1, j, k)
            else if (i == nx + 1) then
               h_k = h_layer(nx, j, k)
            else if (u_face(i, j, k) >= 0.0_wp) then
               h_k = h_layer(i - 1, j, k)
            else
               h_k = h_layer(i, j, k)
            end if
            w = open_u(i, j, k)
            if (use_por) w = w*por_u(i, j, k)
            s = s + h_k*w
         end do
         if (dy_cu_bt(i, j) > 0.0_wp) then
            h_up_x(i, j) = s*(dy_cu(i, j)/dy_cu_bt(i, j))
         else
            h_up_x(i, j) = s
         end if
      end do

      do concurrent(j=1:ny + 1, i=1:nx) local(k, s, h_k, w)
         s = 0.0_wp
         do k = 1, nz
            if (j == 1) then
               h_k = h_layer(i, 1, k)
            else if (j == ny + 1) then
               h_k = h_layer(i, ny, k)
            else if (v_face(i, j, k) >= 0.0_wp) then
               h_k = h_layer(i, j - 1, k)
            else
               h_k = h_layer(i, j, k)
            end if
            w = open_v(i, j, k)
            if (use_por) w = w*por_v(i, j, k)
            s = s + h_k*w
         end do
         if (dx_cv_bt(i, j) > 0.0_wp) then
            h_up_y(i, j) = s*(dx_cv(i, j)/dx_cv_bt(i, j))
         else
            h_up_y(i, j) = s
         end if
      end do
   end subroutine h_face_upstream_open_impl

   pure subroutine sum_slow_tendencies_into_F_slow(bt_work, pgf, cor, hv, bd, ss, ms)
      !! Sum the per-kernel slow-tendency buffers into `bt_work%F_slow_u`/`_v`, the frozen forcing
      !! the barotropic substep integrates (each kernel must run first). A new layer tendency inside
      !! the corrected set needs a decision, recorded here:
      !! * Summed (default): an additive `du/dt` buffer the barotropic mode should feel in the
      !!   substeps.
      !!   Add it to both `do concurrent` bodies below.
      !! * Omitted: an implicit or multiplicative operator with no buffer, e.g. side-wall channel
      !!   drag. Tendencies applied after `apply_bt_correction` (baroclinic OBC, sponges, implicit
      !!   vertical friction) must NOT be summed. `bd%du_drag` and `ss%du_stress` stay summed even
      !!   when vdiff folds skip their explicit apply. Gate: `tests/test_ocean_bt_slow_forcing.F90`.
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(ocean_pressure_force_t), intent(in) :: pgf
      type(coriolis_adv_t), intent(in) :: cor
      type(ocean_horizontal_viscosity_t), intent(in) :: hv
      type(ocean_bottom_drag_t), intent(in) :: bd
      type(ocean_surface_stress_t), intent(in) :: ss
      type(multilayer_state_t), intent(in) :: ms

      integer :: nu, nv, nx, ny, nz

      nu = size(bt_work%F_slow_u, 1)
      nv = size(bt_work%F_slow_v, 2)
      nx = size(bt_work%F_slow_v, 1)
      ny = size(bt_work%F_slow_u, 2)
      nz = ms%nz_ml

      call bc_sum_slow_impl(nu, nv, nx, ny, nz, pgf%dpdx_face%data, cor%pv_flux_x%data, &
                            hv%du_visc%data, bd%du_drag%data, ss%du_stress%data, &
                            pgf%dpdy_face%data, cor%pv_flux_y%data, hv%dv_visc%data, &
                            bd%dv_drag%data, ss%dv_stress%data, bt_work%F_slow_u, bt_work%F_slow_v)
   end subroutine sum_slow_tendencies_into_F_slow

   pure subroutine bc_sum_slow_impl(nu, nv, nx, ny, nz, dpdx_face, pv_flux_x, du_visc, du_drag, &
                                    du_stress, dpdy_face, pv_flux_y, dv_visc, dv_drag, dv_stress, &
                                    F_slow_u, F_slow_v)
      !! Flat explicit-shape impl of `sum_slow_tendencies_into_F_slow`.
      integer, intent(in) :: nu, nv, nx, ny, nz
      real(wp), intent(in) :: dpdx_face(nu, ny, nz), pv_flux_x(nu, ny, nz), du_visc(nu, ny, nz)
      real(wp), intent(in) :: du_drag(nu, ny, nz), du_stress(nu, ny, nz)
      real(wp), intent(in) :: dpdy_face(nx, nv, nz), pv_flux_y(nx, nv, nz), dv_visc(nx, nv, nz)
      real(wp), intent(in) :: dv_drag(nx, nv, nz), dv_stress(nx, nv, nz)
      real(wp), intent(inout) :: F_slow_u(nu, ny, nz), F_slow_v(nx, nv, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nu)
         F_slow_u(i, j, k) = dpdx_face(i, j, k) + &
                                     pv_flux_x(i, j, k) + &
                                     du_visc(i, j, k) + &
                                     du_drag(i, j, k) + &
                                     du_stress(i, j, k)
      end do
      do concurrent(k=1:nz, j=1:nv, i=1:nx)
         F_slow_v(i, j, k) = dpdy_face(i, j, k) + &
                                     pv_flux_y(i, j, k) + &
                                     dv_visc(i, j, k) + &
                                     dv_drag(i, j, k) + &
                                     dv_stress(i, j, k)
      end do
   end subroutine bc_sum_slow_impl

   pure subroutine add_top_drag_into_F_slow(bt_work, td, ms)
      !! Add the ice-shelf top-drag tendency into the already-summed slow forcing. It is kept out of
      !! `sum_slow_tendencies_into_F_slow` because the top-drag slot is optional down the driver
      !! chain and that sum must stay one unconditional kernel. It has to be in `F_slow` at all: a
      !! tendency applied to the layers but not in `F_slow` is invisible to the fast mode and is not
      !! subtracted by `apply_bt_correction`, so its damping re-enters one stage late. Bottom drag
      !! is summed for this reason; side-wall channel drag is not (the standing counter-example).
      !! The buffer is added whether or not the explicit apply runs (folded vdiff drag is implicit
      !! after the correction, while the fast mode still needs the explicit estimate). No-op when
      !! the slot is disabled (its buffers are `(1,1,1)` placeholders).
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(ocean_top_drag_t), intent(in) :: td
      type(multilayer_state_t), intent(in) :: ms

      integer :: nu, nv, nx, ny, nz

      if (.not. td%enable) return

      nu = size(bt_work%F_slow_u, 1)
      nv = size(bt_work%F_slow_v, 2)
      nx = size(bt_work%F_slow_v, 1)
      ny = size(bt_work%F_slow_u, 2)
      nz = ms%nz_ml

      call bc_add_top_drag_impl(nu, nv, nx, ny, nz, td%du_drag%data, td%dv_drag%data, &
                                bt_work%F_slow_u, bt_work%F_slow_v)
   end subroutine add_top_drag_into_F_slow

   pure subroutine bc_add_top_drag_impl(nu, nv, nx, ny, nz, du_drag, dv_drag, F_slow_u, F_slow_v)
      !! Flat explicit-shape impl of `add_top_drag_into_F_slow`.
      integer, intent(in) :: nu, nv, nx, ny, nz
      real(wp), intent(in) :: du_drag(nu, ny, nz), dv_drag(nx, nv, nz)
      real(wp), intent(inout) :: F_slow_u(nu, ny, nz), F_slow_v(nx, nv, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nu)
         F_slow_u(i, j, k) = F_slow_u(i, j, k) + &
                                     du_drag(i, j, k)
      end do
      do concurrent(k=1:nz, j=1:nv, i=1:nx)
         F_slow_v(i, j, k) = F_slow_v(i, j, k) + &
                                     dv_drag(i, j, k)
      end do
   end subroutine bc_add_top_drag_impl

   pure subroutine subtract_fast_cor_ref(grid, metrics, bt_work, f_corner, &
                                         bc_w, bc_e, bc_s, bc_n, &
                                         has_w, has_e, has_s, has_n)
      !! Subtract the fast-loop Coriolis and vector-invariant advection, evaluated at the reference
      !! velocity `bt_work%cor_ref_u`/`_v` (from `set_cor_ref_velocity`), from
      !! `F_bt_u_fast`/`F_bt_v_fast`. The reference must be the depth mean of the same layer
      !! velocity the slow `cor%pv_flux_*` used, else a near-constant per-substep forcing survives:
      !! `bt_ubt`/`bt_vbt` under `ssp_rk2`, the depth mean of `u_av`/`v_av` under `pred_corr`.
      !! Without this the Coriolis term is integrated twice (the substep re-integrates it live),
      !! which pumps the exponential wall/corner barotropic mode on shelf rims under
      !! `VCOORD_LAGRANGIAN`. Uses `bt_zeta_corner` and `bt_ke_centre` as scratch, mirroring the
      !! substep's ζ/KE and wall closures so the τ=0 cancellation holds at walls. Seam rows on the
      !! wide-halo path differ at O(ghost).
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(barotropic_workstate_t), intent(inout) :: bt_work
      real(wp), intent(in) :: f_corner(grid%nx_total + 1, grid%ny_total + 1)
      integer, intent(in) :: bc_w, bc_e, bc_s, bc_n
         !! Per-edge OBC tags (OBC_WALL when no bc present).
      logical, intent(in) :: has_w, has_e, has_s, has_n
         !! Physical-edge flags (.false. at an MPI seam).

      integer :: nx, ny
      real(wp) :: w_nl
         !! Mirror of the substep's live-nonlinear weight
         !! (`bt_work%substep_zeta_ke`): the reference MUST subtract
         !! exactly what the substep re-integrates live — full
         !! `(ζ+f)·v − ∇KE` when live (1), planetary `f·v̄` only when
         !! the substep is planetary-only (0).

      nx = grid%nx_total
      ny = grid%ny_total
      w_nl = merge(1.0_wp, 0.0_wp, bt_work%substep_zeta_ke)

      call bc_sub_cor_ref_impl(nx, ny, grid%nghost, grid%nx_phys, grid%ny_phys, bc_w, bc_e, bc_s, &
                               bc_n, has_w, has_e, has_s, has_n, w_nl, f_corner, metrics%dyCv, &
                               metrics%dxCu, metrics%iareaBu, metrics%iareaT, metrics%areaCu, &
                               metrics%areaCv, metrics%idxCu, metrics%idyCv, bt_work%cor_ref_u, &
                               bt_work%cor_ref_v, bt_work%bt_zeta_corner, bt_work%bt_ke_centre, &
                               bt_work%F_bt_u_fast, bt_work%F_bt_v_fast)
   end subroutine subtract_fast_cor_ref

   pure subroutine bc_sub_cor_ref_impl(nx, ny, nghost, nx_phys, ny_phys, bc_w, bc_e, bc_s, bc_n, &
                                       has_w, has_e, has_s, has_n, w_nl, f_corner, dyCv, dxCu, &
                                       iareaBu, iareaT, areaCu, areaCv, idxCu, idyCv, cor_ref_u, &
                                       cor_ref_v, bt_zeta_corner, bt_ke_centre, F_bt_u_fast, &
                                       F_bt_v_fast)
      !! Flat explicit-shape impl of `subtract_fast_cor_ref`: corner ζ, centre KE, then the u- and
      !! v-face reference subtraction.
      integer, intent(in) :: nx, ny, nghost, nx_phys, ny_phys
      integer, intent(in) :: bc_w, bc_e, bc_s, bc_n
      logical, intent(in) :: has_w, has_e, has_s, has_n
      real(wp), intent(in) :: w_nl
      real(wp), intent(in) :: f_corner(nx + 1, ny + 1), dyCv(nx, ny + 1), dxCu(nx + 1, ny)
      real(wp), intent(in) :: iareaBu(nx + 1, ny + 1), iareaT(nx, ny)
      real(wp), intent(in) :: areaCu(nx + 1, ny), areaCv(nx, ny + 1)
      real(wp), intent(in) :: idxCu(nx + 1, ny), idyCv(nx, ny + 1)
      real(wp), intent(in) :: cor_ref_u(nx + 1, ny), cor_ref_v(nx, ny + 1)
      real(wp), intent(inout) :: bt_zeta_corner(nx + 1, ny + 1), bt_ke_centre(nx, ny)
      real(wp), intent(inout) :: F_bt_u_fast(nx + 1, ny), F_bt_v_fast(nx, ny + 1)
      integer :: i, j
      real(wp) :: zeta_at_u, f_at_u, v_at_u, ke_grad_x
      real(wp) :: zeta_at_v, f_at_v, u_at_v, ke_grad_y

      ! ---- ζ at corners from the stage-entry bt state (substep Pass-1
      ! formula + closure).  Corner ring + physical-wall lines → 0.
      do concurrent(j=1:ny + 1, i=1:nx + 1)
         if (i >= 2 .and. i <= nx .and. j >= 2 .and. j <= ny) then
            bt_zeta_corner(i, j) = &
               ((cor_ref_v(i, j)*dyCv(i, j) &
                 - cor_ref_v(i - 1, j)*dyCv(i - 1, j)) - &
                (cor_ref_u(i, j)*dxCu(i, j) &
                 - cor_ref_u(i, j - 1)*dxCu(i, j - 1)))* &
               iareaBu(i, j)
         else
            bt_zeta_corner(i, j) = 0.0_wp
         end if
         if (bc_w /= OBC_PERIODIC .and. has_w .and. i == nghost + 1) then
            bt_zeta_corner(i, j) = 0.0_wp
         end if
         if (bc_e /= OBC_PERIODIC .and. has_e .and. i == nghost + nx_phys + 1) then
            bt_zeta_corner(i, j) = 0.0_wp
         end if
         if (bc_s /= OBC_PERIODIC .and. has_s .and. j == nghost + 1) then
            bt_zeta_corner(i, j) = 0.0_wp
         end if
         ! The tripolar fold line is a seam (interior corners), not a wall.
         if (bc_n /= OBC_PERIODIC .and. bc_n /= OBC_TRIPOLAR_FOLD .and. has_n .and. &
             j == nghost + ny_phys + 1) then
            bt_zeta_corner(i, j) = 0.0_wp
         end if
      end do

      ! ---- KE at centres (substep Pass-1 formula). ----
      do concurrent(j=1:ny, i=1:nx)
         bt_ke_centre(i, j) = 0.25_wp*iareaT(i, j)*( &
                                      areaCu(i, j)*cor_ref_u(i, j)**2 + &
                                      areaCu(i + 1, j)*cor_ref_u(i + 1, j)**2 + &
                                      areaCv(i, j)*cor_ref_v(i, j)**2 + &
                                      areaCv(i, j + 1)*cor_ref_v(i, j + 1)**2)
      end do

      ! ---- Subtract the u-face reference (substep Pass-2b operand). ----
      do concurrent(j=1:ny, i=2:nx) local(zeta_at_u, f_at_u, v_at_u, ke_grad_x)
         zeta_at_u = w_nl*0.5_wp*(bt_zeta_corner(i, j) + bt_zeta_corner(i, j + 1))
         f_at_u = 0.5_wp*(f_corner(i, j) + f_corner(i, j + 1))
         if (j > 1 .and. j < ny) then
            v_at_u = 0.25_wp*(cor_ref_v(i - 1, j) + cor_ref_v(i - 1, j + 1) + &
                              cor_ref_v(i, j) + cor_ref_v(i, j + 1))
         else if (j == 1) then
            v_at_u = 0.5_wp*(cor_ref_v(i - 1, j + 1) + cor_ref_v(i, j + 1))
         else
            v_at_u = 0.5_wp*(cor_ref_v(i - 1, j) + cor_ref_v(i, j))
         end if
         ke_grad_x = w_nl*(bt_ke_centre(i, j) - bt_ke_centre(i - 1, j))*idxCu(i, j)
         F_bt_u_fast(i, j) = F_bt_u_fast(i, j) - &
                                     ((zeta_at_u + f_at_u)*v_at_u - ke_grad_x)
      end do

      ! ---- Subtract the v-face reference (substep Pass-2c operand). ----
      do concurrent(j=2:ny, i=1:nx) local(zeta_at_v, f_at_v, u_at_v, ke_grad_y)
         zeta_at_v = w_nl*0.5_wp*(bt_zeta_corner(i, j) + bt_zeta_corner(i + 1, j))
         f_at_v = 0.5_wp*(f_corner(i, j) + f_corner(i + 1, j))
         if (i > 1 .and. i < nx) then
            u_at_v = 0.25_wp*(cor_ref_u(i, j - 1) + cor_ref_u(i + 1, j - 1) + &
                              cor_ref_u(i, j) + cor_ref_u(i + 1, j))
         else if (i == 1) then
            u_at_v = 0.5_wp*(cor_ref_u(i + 1, j - 1) + cor_ref_u(i + 1, j))
         else
            u_at_v = 0.5_wp*(cor_ref_u(i, j - 1) + cor_ref_u(i, j))
         end if
         ke_grad_y = w_nl*(bt_ke_centre(i, j) - bt_ke_centre(i, j - 1))*idyCv(i, j)
         F_bt_v_fast(i, j) = F_bt_v_fast(i, j) - &
                                     (-(zeta_at_v + f_at_v)*u_at_v - ke_grad_y)
      end do
   end subroutine bc_sub_cor_ref_impl

   pure subroutine set_cor_ref_velocity(grid, bt_work, ms, from_u_av, metrics, n_inner)
      !! Fill `bt_work%cor_ref_u/v`, the barotropic velocity at which `subtract_fast_cor_ref`
      !! evaluates the Coriolis/advection reference (MOM6 `ubt_Cor`). It MUST be the depth mean of
      !! the layer velocity whose `cor%pv_flux_*` went into `F_bt_u/v`, under the same weights; a
      !! mismatch leaves an `f × (v̄_ref − v̄_slow)` substep forcing that can pump the gravest
      !! seiche. `from_u_av = .false.` (`ssp_rk2`): depth mean of `u^n`. `.true.` (`pred_corr`): of
      !! `u_av/v_av`. Under `[vcoord] zfixed_closed_faces` the weights matter: closed layers carry
      !! zero velocity but non-zero `h_face`, so the full-column mean is `φ·ū_open` and leaves an
      !! amplifying `f·(1−φ)·v̄`.
      type(hgrid_t), intent(in) :: grid
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(multilayer_state_t), intent(in) :: ms
      logical, intent(in) :: from_u_av
         !! `.true.` under `split_scheme = "pred_corr"`.
      type(ocean_metrics_t), intent(in) :: metrics
         !! The closed-face mask carrier, REQUIRED — see the paragraph
         !! above, and `face_depth_mean_u`'s own `metrics` docstring.
         !! Knob off ⇒ the depth means take their original branch and
         !! this is byte-identical.
      integer, intent(in), optional :: n_inner
         !! Barotropic substep count, forwarded to `face_depth_mean_rem_u/v`'s
         !! MOM6 `wt_u` floor when `bt_forcing_visc_rem` is on.  Optional
         !! (defaults to 1) ONLY so call sites that never set
         !! `forcing_visc_rem` (that branch is then never taken) need not
         !! be touched — a real `forcing_visc_rem` run must pass the true
         !! value or the floor's `Instep` is wrong.

      integer :: nu, nv, nx, ny, n_inner_use
      logical :: use_av

      n_inner_use = 1
      if (present(n_inner)) n_inner_use = n_inner
      use_av = from_u_av
      if (use_av) use_av = allocated(ms%u_av_layer) .and. allocated(ms%v_av_layer)

      if (use_av) then
         if (bt_work%bt_forcing_visc_rem) then
            call face_depth_mean_rem_u(grid, ms%u_av_layer, ms%h_layer, &
                                       bt_work%visc_rem_u, bt_work%cor_ref_u, ms%nz_ml, metrics, &
                                       n_inner_use, bt_work%bt_H_ref, bt_work%frhat_scheme)
            call face_depth_mean_rem_v(grid, ms%v_av_layer, ms%h_layer, &
                                       bt_work%visc_rem_v, bt_work%cor_ref_v, ms%nz_ml, metrics, &
                                       n_inner_use, bt_work%bt_H_ref, bt_work%frhat_scheme)
         else
            call face_depth_mean_u(grid, ms%u_av_layer, ms%h_layer, bt_work%cor_ref_u, &
                                   ms%nz_ml, metrics, bt_work%bt_H_ref, bt_work%frhat_scheme)
            call face_depth_mean_v(grid, ms%v_av_layer, ms%h_layer, bt_work%cor_ref_v, &
                                   ms%nz_ml, metrics, bt_work%bt_H_ref, bt_work%frhat_scheme)
         end if
      else
         nu = size(bt_work%bt_ubt, 1)
         ny = size(bt_work%bt_ubt, 2)
         nx = size(bt_work%bt_vbt, 1)
         nv = size(bt_work%bt_vbt, 2)
         call bc_cor_ref_copy_impl(nu, nv, nx, ny, bt_work%bt_ubt, bt_work%bt_vbt, &
                                   bt_work%cor_ref_u, bt_work%cor_ref_v)
      end if
   end subroutine set_cor_ref_velocity

   pure subroutine bc_cor_ref_copy_impl(nu, nv, nx, ny, bt_ubt, bt_vbt, cor_ref_u, cor_ref_v)
      !! Flat explicit-shape impl of `set_cor_ref_velocity`'s `ssp_rk2` branch (copy `bt_ubt/vbt`).
      integer, intent(in) :: nu, nv, nx, ny
      real(wp), intent(in) :: bt_ubt(nu, ny), bt_vbt(nx, nv)
      real(wp), intent(inout) :: cor_ref_u(nu, ny), cor_ref_v(nx, nv)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nu)
         cor_ref_u(i, j) = bt_ubt(i, j)
      end do
      do concurrent(j=1:nv, i=1:nx)
         cor_ref_v(i, j) = bt_vbt(i, j)
      end do
   end subroutine bc_cor_ref_copy_impl

   pure subroutine face_depth_mean_u(grid, F_3d, h_layer, F_mean_2d, nz, metrics, href, scheme)
      !! Depth-average a u-face 3D field, weighted by the per-layer face
      !! thickness `frhat_h_face_step` returns (`[ocean.bt]
      !! frhat_scheme`; `FRHAT_ARITHMETIC` = the plain mean of the two
      !! abutting cell columns' `h_layer` values, today's default; the
      !! argument is otherwise unchanged).  Writes to a 2D field at the
      !! same u-face shape.  Wall faces (i=1, nx+1) fall back to the
      !! single available cell (`frhat_h_face_step` degenerates there for
      !! either scheme — see its docstring).
      type(hgrid_t), intent(in) :: grid
      ! assumed-shape-ok: face arrays have shape (nx+1,ny,nz) / (nx,ny+1,nz);
      ! a single (nx,ny,nz) explicit-shape triplet would mis-bound the face axis.
      ! size() is used to derive loop bounds from the actual face dimension.
      real(wp), intent(in) :: F_3d(:, :, :)
      real(wp), intent(in) :: h_layer(:, :, :)  ! assumed-shape-ok: face-sized array; size() derives loop bounds
      real(wp), intent(out) :: F_mean_2d(:, :)  ! assumed-shape-ok: face-sized array; size() derives loop bounds
      integer, intent(in) :: nz
      type(ocean_metrics_t), intent(in) :: metrics
         !! REQUIRED. Under `[vcoord] zfixed_closed_faces` every depth mean in the split chain must
         !! use the same `h_face·open` weights as `derive_bt_from_layers` and `apply_bt_correction`,
         !! else the `dt·F_bt` the fold subtracts is not what the fast loop integrated (a permanent
         !! per-face bias). It was optional once, and a call site that omitted it pumped the
         !! barotropic mode, so it stays required. `use_closed_faces = .false.` runs the ORIGINAL
         !! loop, byte-identical.
      real(wp), intent(in) :: href(:, :)  ! assumed-shape-ok: cell-centred (nx,ny); size() unused, indexed by column
         !! Reference column depth (m), `barotropic_workstate_t%bt_H_ref` —
         !! REQUIRED for the same reason `metrics` is: every call site has
         !! a `bt_work` to hand, and an omitted/mismatched `href` would
         !! silently change `FRHAT_HYBRID`'s answer. Unused under
         !! `FRHAT_ARITHMETIC` but still dereferenced (no branch to skip
         !! it), so it must be a real, fully-sized array on every call,
         !! never a placeholder.
      integer, intent(in) :: scheme
         !! A `FRHAT_*` constant (`rdb_constants`; `[ocean.bt]
         !! frhat_scheme`, via `bt_work%frhat_scheme`).
      integer :: nu, ny, nx_cells
      logical :: use_open
      integer :: eff_scheme

      nu = size(F_3d, 1)
      ny = size(F_3d, 2)
      nx_cells = grid%nx_total
      use_open = metrics%use_closed_faces
      ! FRHAT_HYBRID only under closed faces -- see `derive_bt_from_layers`'
      ! matching comment; off that family this is FRHAT_ARITHMETIC
      ! regardless of what the caller passed as `scheme`.
      eff_scheme = merge(scheme, FRHAT_ARITHMETIC, use_open)

      if (use_open) then
         call bc_fdm_u_impl(nu, ny, nx_cells, nz, use_open, eff_scheme, F_3d, h_layer, &
                            metrics%open_u, href, F_mean_2d)
      else
         ! `open_u` is the `(1,1,1)` placeholder: `F_3d` stands in (never indexed).
         call bc_fdm_u_impl(nu, ny, nx_cells, nz, use_open, eff_scheme, F_3d, h_layer, &
                            F_3d, href, F_mean_2d)
      end if
   end subroutine face_depth_mean_u

   pure subroutine bc_fdm_u_impl(nu, ny, nx_cells, nz, use_open, eff_scheme, F_3d, h_layer, &
                                 open_u, href, F_mean_2d)
      !! Flat explicit-shape impl of `face_depth_mean_u`. `open_u` is indexed only when `use_open`.
      integer, intent(in) :: nu, ny, nx_cells, nz
      logical, intent(in) :: use_open
      integer, intent(in) :: eff_scheme
      real(wp), intent(in) :: F_3d(nu, ny, nz), h_layer(nx_cells, ny, nz), open_u(nu, ny, nz)
      real(wp), intent(in) :: href(nx_cells, ny)
      real(wp), intent(out) :: F_mean_2d(nu, ny)
      integer :: i, j, k, il, ir
      real(wp) :: h_face, num, denom, href_l, href_r, e_prev

      if (use_open) then
         do concurrent(j=1:ny, i=1:nu) local(k, il, ir, href_l, href_r, e_prev, h_face, num, denom)
            il = max(1, i - 1)
            ir = min(nx_cells, i)
            href_l = href(il, j)
            href_r = href(ir, j)
            e_prev = -0.5_wp*(href_l + href_r)
            num = 0.0_wp
            denom = 0.0_wp
            do k = 1, nz
               call frhat_h_face_step(h_layer(il, j, k), h_layer(ir, j, k), &
                                      href_l, href_r, eff_scheme, e_prev, h_face)
               h_face = h_face*open_u(i, j, k)
               num = num + F_3d(i, j, k)*h_face
               denom = denom + h_face
            end do
            if (denom > 0.0_wp) then
               F_mean_2d(i, j) = num/denom
            else
               F_mean_2d(i, j) = 0.0_wp
            end if
         end do
      else
         do concurrent(j=1:ny, i=1:nu) local(k, il, ir, href_l, href_r, e_prev, h_face, num, denom)
            il = max(1, i - 1)
            ir = min(nx_cells, i)
            href_l = href(il, j)
            href_r = href(ir, j)
            e_prev = -0.5_wp*(href_l + href_r)
            num = 0.0_wp
            denom = 0.0_wp
            do k = 1, nz
               call frhat_h_face_step(h_layer(il, j, k), h_layer(ir, j, k), &
                                      href_l, href_r, eff_scheme, e_prev, h_face)
               num = num + F_3d(i, j, k)*h_face
               denom = denom + h_face
            end do
            if (denom > 0.0_wp) then
               F_mean_2d(i, j) = num/denom
            else
               F_mean_2d(i, j) = 0.0_wp
            end if
         end do
      end if
   end subroutine bc_fdm_u_impl

   pure subroutine face_depth_mean_rem_u(grid, F_3d, h_layer, rem, F_mean_2d, nz, metrics, n_inner, &
                                         href, scheme)
      !! `face_depth_mean_u` weighted by `h_face·visc_rem(k)` (`[ocean.bt] forcing_visc_rem`, MOM6
      !! `wt_u`), so layers the implicit vertical friction will damp (grounded slivers, visc_rem →
      !! 0) add nothing to the barotropic forcing. An all-remnant-zero column returns zero output.
      !! `rem` gets MOM6's `wt_u` floor before weighting: `vr = min(rem, 1)`, `vr = max(vr, 1 -
      !! 0.5·Instep/(vr + subroundoff))`, `vr = max(vr, 0)`, `Instep = 1/n_inner`. It is not a plain
      !! `[0,1]` clamp: that lets a near-zero `visc_rem` weight the forcing closer to zero than MOM6
      !! does. `ieee_is_finite` guards it, so a non-finite `rem` passes through unmasked.
      type(hgrid_t), intent(in) :: grid
      ! assumed-shape-ok: face arrays have shape (nx+1,ny,nz); a single (nx,ny,nz)
      ! explicit-shape triplet would mis-bound the face axis.
      real(wp), intent(in) :: F_3d(:, :, :)
      real(wp), intent(in) :: h_layer(:, :, :)  ! assumed-shape-ok: face-sized array; size() derives loop bounds
      real(wp), intent(in) :: rem(:, :, :)      ! assumed-shape-ok: face-sized array; size() derives loop bounds
      real(wp), intent(out) :: F_mean_2d(:, :)  ! assumed-shape-ok: face-sized array; size() derives loop bounds
      integer, intent(in) :: nz
      type(ocean_metrics_t), intent(in) :: metrics
         !! REQUIRED (see `face_depth_mean_u`): the weight becomes
         !! `h_face·visc_rem·open`.  It must match
         !! `derive_bt_from_layers` and `apply_bt_correction` or the
         !! `dt·F_bt` the fold subtracts is not what the fast loop
         !! integrated.  Note a CLOSED layer's `visc_rem` is ~1, not 0 —
         !! the closed-face vdiff decoupling leaves it uncoupled, so
         !! `visc_rem` alone does NOT stand in for the mask here.
         !! Knob off ⇒ the ORIGINAL loop, byte-identical.
      integer, intent(in) :: n_inner
         !! Barotropic substep count (MOM6 `nstep`); `Instep = 1/n_inner`
         !! in the `wt_u` floor.  `max(n_inner, 1)` guards the unsplit
         !! (`n_inner = 0`) configuration.
      real(wp), intent(in) :: href(:, :)  ! assumed-shape-ok: cell-centred (nx,ny); see face_depth_mean_u
      integer, intent(in) :: scheme
         !! A `FRHAT_*` constant.  See `face_depth_mean_u`.
      integer :: nu, ny, nx_cells
      real(wp) :: instep
      logical :: use_open
      integer :: eff_scheme

      nu = size(F_3d, 1)
      ny = size(F_3d, 2)
      nx_cells = grid%nx_total

      use_open = metrics%use_closed_faces
      ! FRHAT_HYBRID only under closed faces -- see `derive_bt_from_layers`'
      ! matching comment.
      eff_scheme = merge(scheme, FRHAT_ARITHMETIC, use_open)
      instep = 1.0_wp/real(max(n_inner, 1), wp)

      if (use_open) then
         call bc_fdm_rem_u_impl(nu, ny, nx_cells, nz, use_open, eff_scheme, instep, F_3d, &
                                h_layer, rem, metrics%open_u, href, F_mean_2d)
      else
         ! `open_u` is the `(1,1,1)` placeholder: `F_3d` stands in (never indexed).
         call bc_fdm_rem_u_impl(nu, ny, nx_cells, nz, use_open, eff_scheme, instep, F_3d, &
                                h_layer, rem, F_3d, href, F_mean_2d)
      end if
   end subroutine face_depth_mean_rem_u

   pure subroutine bc_fdm_rem_u_impl(nu, ny, nx_cells, nz, use_open, eff_scheme, instep, F_3d, &
                                     h_layer, rem, open_u, href, F_mean_2d)
      !! Flat explicit-shape impl of `face_depth_mean_rem_u`. `open_u` is indexed only when
      !! `use_open`.
      integer, intent(in) :: nu, ny, nx_cells, nz
      logical, intent(in) :: use_open
      integer, intent(in) :: eff_scheme
      real(wp), intent(in) :: instep
      real(wp), intent(in) :: F_3d(nu, ny, nz), h_layer(nx_cells, ny, nz), rem(nu, ny, nz)
      real(wp), intent(in) :: open_u(nu, ny, nz), href(nx_cells, ny)
      real(wp), intent(out) :: F_mean_2d(nu, ny)
      integer :: i, j, k, il, ir
      real(wp) :: h_face, wt, num, denom, vr, href_l, href_r, e_prev

      if (use_open) then
         do concurrent(j=1:ny, i=1:nu) &
            local(k, il, ir, href_l, href_r, e_prev, h_face, wt, num, denom, vr)
            il = max(1, i - 1)
            ir = min(nx_cells, i)
            href_l = href(il, j)
            href_r = href(ir, j)
            e_prev = -0.5_wp*(href_l + href_r)
            num = 0.0_wp
            denom = 0.0_wp
            do k = 1, nz
               call frhat_h_face_step(h_layer(il, j, k), h_layer(ir, j, k), &
                                      href_l, href_r, eff_scheme, e_prev, h_face)
               if (ieee_is_finite(rem(i, j, k))) then
                  ! Clamp to [0, 1] BEFORE MOM6's floor: MOM6's remnant is
                  ! non-negative by construction, but a round-off -1e-17 here
                  ! would make 1 - 0.5*Instep/vr ~ +5e15 and survive max(., 0).
                  vr = max(min(rem(i, j, k), 1.0_wp), 0.0_wp)
                  vr = max(vr, 1.0_wp - 0.5_wp*instep/(vr + VISC_REM_SUBROUNDOFF))
                  vr = max(vr, 0.0_wp)
               else
                  vr = rem(i, j, k)
               end if
               wt = open_u(i, j, k)*h_face*vr
               num = num + F_3d(i, j, k)*wt
               denom = denom + wt
            end do
            if (denom > 0.0_wp) then
               F_mean_2d(i, j) = num/denom
            else
               F_mean_2d(i, j) = 0.0_wp
            end if
         end do
      else
         do concurrent(j=1:ny, i=1:nu) &
            local(k, il, ir, href_l, href_r, e_prev, h_face, wt, num, denom, vr)
            il = max(1, i - 1)
            ir = min(nx_cells, i)
            href_l = href(il, j)
            href_r = href(ir, j)
            e_prev = -0.5_wp*(href_l + href_r)
            num = 0.0_wp
            denom = 0.0_wp
            do k = 1, nz
               call frhat_h_face_step(h_layer(il, j, k), h_layer(ir, j, k), &
                                      href_l, href_r, eff_scheme, e_prev, h_face)
               if (ieee_is_finite(rem(i, j, k))) then
                  ! Clamp to [0, 1] BEFORE MOM6's floor: MOM6's remnant is
                  ! non-negative by construction, but a round-off -1e-17 here
                  ! would make 1 - 0.5*Instep/vr ~ +5e15 and survive max(., 0).
                  vr = max(min(rem(i, j, k), 1.0_wp), 0.0_wp)
                  vr = max(vr, 1.0_wp - 0.5_wp*instep/(vr + VISC_REM_SUBROUNDOFF))
                  vr = max(vr, 0.0_wp)
               else
                  vr = rem(i, j, k)
               end if
               wt = h_face*vr
               num = num + F_3d(i, j, k)*wt
               denom = denom + wt
            end do
            if (denom > 0.0_wp) then
               F_mean_2d(i, j) = num/denom
            else
               F_mean_2d(i, j) = 0.0_wp
            end if
         end do
      end if
   end subroutine bc_fdm_rem_u_impl

   pure subroutine face_depth_mean_rem_v(grid, F_3d, h_layer, rem, F_mean_2d, nz, metrics, n_inner, &
                                         href, scheme)
      !! Symmetric v-face counterpart of `face_depth_mean_rem_u` — same
      !! MOM6 `wt_u` floor, `ieee_is_finite`-guarded the same way.
      type(hgrid_t), intent(in) :: grid
      ! assumed-shape-ok: face arrays have shape (nx,ny+1,nz); a single (nx,ny,nz)
      ! explicit-shape triplet would mis-bound the face axis.
      real(wp), intent(in) :: F_3d(:, :, :)
      real(wp), intent(in) :: h_layer(:, :, :)  ! assumed-shape-ok: face-sized array; size() derives loop bounds
      real(wp), intent(in) :: rem(:, :, :)      ! assumed-shape-ok: face-sized array; size() derives loop bounds
      real(wp), intent(out) :: F_mean_2d(:, :)  ! assumed-shape-ok: face-sized array; size() derives loop bounds
      integer, intent(in) :: nz
      type(ocean_metrics_t), intent(in) :: metrics
         !! REQUIRED (see `face_depth_mean_u`): the weight becomes
         !! `h_face·visc_rem·open`.  It must match
         !! `derive_bt_from_layers` and `apply_bt_correction` or the
         !! `dt·F_bt` the fold subtracts is not what the fast loop
         !! integrated.  Note a CLOSED layer's `visc_rem` is ~1, not 0 —
         !! the closed-face vdiff decoupling leaves it uncoupled, so
         !! `visc_rem` alone does NOT stand in for the mask here.
         !! Knob off ⇒ the ORIGINAL loop, byte-identical.
      integer, intent(in) :: n_inner
         !! Barotropic substep count (MOM6 `nstep`); see `face_depth_mean_rem_u`.
      real(wp), intent(in) :: href(:, :)  ! assumed-shape-ok: cell-centred (nx,ny); see face_depth_mean_u
      integer, intent(in) :: scheme
         !! A `FRHAT_*` constant.  See `face_depth_mean_u`.
      integer :: nx, nv, ny_cells
      real(wp) :: instep
      logical :: use_open
      integer :: eff_scheme

      nx = size(F_3d, 1)
      nv = size(F_3d, 2)
      ny_cells = grid%ny_total

      use_open = metrics%use_closed_faces
      ! FRHAT_HYBRID only under closed faces -- see `derive_bt_from_layers`'
      ! matching comment.
      eff_scheme = merge(scheme, FRHAT_ARITHMETIC, use_open)
      instep = 1.0_wp/real(max(n_inner, 1), wp)

      if (use_open) then
         call bc_fdm_rem_v_impl(nx, nv, ny_cells, nz, use_open, eff_scheme, instep, F_3d, &
                                h_layer, rem, metrics%open_v, href, F_mean_2d)
      else
         ! `open_v` is the `(1,1,1)` placeholder: `F_3d` stands in (never indexed).
         call bc_fdm_rem_v_impl(nx, nv, ny_cells, nz, use_open, eff_scheme, instep, F_3d, &
                                h_layer, rem, F_3d, href, F_mean_2d)
      end if
   end subroutine face_depth_mean_rem_v

   pure subroutine bc_fdm_rem_v_impl(nx, nv, ny_cells, nz, use_open, eff_scheme, instep, F_3d, &
                                     h_layer, rem, open_v, href, F_mean_2d)
      !! Flat explicit-shape impl of `face_depth_mean_rem_v`. `open_v` is indexed only when
      !! `use_open`.
      integer, intent(in) :: nx, nv, ny_cells, nz
      logical, intent(in) :: use_open
      integer, intent(in) :: eff_scheme
      real(wp), intent(in) :: instep
      real(wp), intent(in) :: F_3d(nx, nv, nz), h_layer(nx, ny_cells, nz), rem(nx, nv, nz)
      real(wp), intent(in) :: open_v(nx, nv, nz), href(nx, ny_cells)
      real(wp), intent(out) :: F_mean_2d(nx, nv)
      integer :: i, j, k, jl, jr
      real(wp) :: h_face, wt, num, denom, vr, href_l, href_r, e_prev

      if (use_open) then
         do concurrent(j=1:nv, i=1:nx) &
            local(k, jl, jr, href_l, href_r, e_prev, h_face, wt, num, denom, vr)
            jl = max(1, j - 1)
            jr = min(ny_cells, j)
            href_l = href(i, jl)
            href_r = href(i, jr)
            e_prev = -0.5_wp*(href_l + href_r)
            num = 0.0_wp
            denom = 0.0_wp
            do k = 1, nz
               call frhat_h_face_step(h_layer(i, jl, k), h_layer(i, jr, k), &
                                      href_l, href_r, eff_scheme, e_prev, h_face)
               if (ieee_is_finite(rem(i, j, k))) then
                  ! Clamp to [0, 1] BEFORE MOM6's floor: MOM6's remnant is
                  ! non-negative by construction, but a round-off -1e-17 here
                  ! would make 1 - 0.5*Instep/vr ~ +5e15 and survive max(., 0).
                  vr = max(min(rem(i, j, k), 1.0_wp), 0.0_wp)
                  vr = max(vr, 1.0_wp - 0.5_wp*instep/(vr + VISC_REM_SUBROUNDOFF))
                  vr = max(vr, 0.0_wp)
               else
                  vr = rem(i, j, k)
               end if
               wt = open_v(i, j, k)*h_face*vr
               num = num + F_3d(i, j, k)*wt
               denom = denom + wt
            end do
            if (denom > 0.0_wp) then
               F_mean_2d(i, j) = num/denom
            else
               F_mean_2d(i, j) = 0.0_wp
            end if
         end do
      else
         do concurrent(j=1:nv, i=1:nx) &
            local(k, jl, jr, href_l, href_r, e_prev, h_face, wt, num, denom, vr)
            jl = max(1, j - 1)
            jr = min(ny_cells, j)
            href_l = href(i, jl)
            href_r = href(i, jr)
            e_prev = -0.5_wp*(href_l + href_r)
            num = 0.0_wp
            denom = 0.0_wp
            do k = 1, nz
               call frhat_h_face_step(h_layer(i, jl, k), h_layer(i, jr, k), &
                                      href_l, href_r, eff_scheme, e_prev, h_face)
               if (ieee_is_finite(rem(i, j, k))) then
                  ! Clamp to [0, 1] BEFORE MOM6's floor: MOM6's remnant is
                  ! non-negative by construction, but a round-off -1e-17 here
                  ! would make 1 - 0.5*Instep/vr ~ +5e15 and survive max(., 0).
                  vr = max(min(rem(i, j, k), 1.0_wp), 0.0_wp)
                  vr = max(vr, 1.0_wp - 0.5_wp*instep/(vr + VISC_REM_SUBROUNDOFF))
                  vr = max(vr, 0.0_wp)
               else
                  vr = rem(i, j, k)
               end if
               wt = h_face*vr
               num = num + F_3d(i, j, k)*wt
               denom = denom + wt
            end do
            if (denom > 0.0_wp) then
               F_mean_2d(i, j) = num/denom
            else
               F_mean_2d(i, j) = 0.0_wp
            end if
         end do
      end if
   end subroutine bc_fdm_rem_v_impl

   pure subroutine face_depth_mean_v(grid, F_3d, h_layer, F_mean_2d, nz, metrics, href, scheme)
      !! Symmetric v-face counterpart of `face_depth_mean_u`.
      type(hgrid_t), intent(in) :: grid
      ! assumed-shape-ok: face arrays have shape (nx,ny+1,nz); a single (nx,ny,nz)
      ! explicit-shape triplet would mis-bound the face axis.
      real(wp), intent(in) :: F_3d(:, :, :)
      real(wp), intent(in) :: h_layer(:, :, :)  ! assumed-shape-ok: face-sized array; size() derives loop bounds
      real(wp), intent(out) :: F_mean_2d(:, :)  ! assumed-shape-ok: face-sized array; size() derives loop bounds
      integer, intent(in) :: nz
      type(ocean_metrics_t), intent(in) :: metrics
         !! REQUIRED.  See `face_depth_mean_u` for the argument and for
         !! why it is not optional; knob off ⇒ the ORIGINAL loop,
         !! byte-identical.
      real(wp), intent(in) :: href(:, :)  ! assumed-shape-ok: cell-centred (nx,ny); see face_depth_mean_u
      integer, intent(in) :: scheme
         !! A `FRHAT_*` constant.  See `face_depth_mean_u`.
      integer :: nx, nv, ny_cells
      logical :: use_open
      integer :: eff_scheme

      nx = size(F_3d, 1)
      nv = size(F_3d, 2)
      ny_cells = grid%ny_total
      use_open = metrics%use_closed_faces
      ! FRHAT_HYBRID only under closed faces -- see `derive_bt_from_layers`'
      ! matching comment.
      eff_scheme = merge(scheme, FRHAT_ARITHMETIC, use_open)

      if (use_open) then
         call bc_fdm_v_impl(nx, nv, ny_cells, nz, use_open, eff_scheme, F_3d, h_layer, &
                            metrics%open_v, href, F_mean_2d)
      else
         ! `open_v` is the `(1,1,1)` placeholder: `F_3d` stands in (never indexed).
         call bc_fdm_v_impl(nx, nv, ny_cells, nz, use_open, eff_scheme, F_3d, h_layer, &
                            F_3d, href, F_mean_2d)
      end if
   end subroutine face_depth_mean_v

   pure subroutine bc_fdm_v_impl(nx, nv, ny_cells, nz, use_open, eff_scheme, F_3d, h_layer, &
                                 open_v, href, F_mean_2d)
      !! Flat explicit-shape impl of `face_depth_mean_v`. `open_v` is indexed only when `use_open`.
      integer, intent(in) :: nx, nv, ny_cells, nz
      logical, intent(in) :: use_open
      integer, intent(in) :: eff_scheme
      real(wp), intent(in) :: F_3d(nx, nv, nz), h_layer(nx, ny_cells, nz), open_v(nx, nv, nz)
      real(wp), intent(in) :: href(nx, ny_cells)
      real(wp), intent(out) :: F_mean_2d(nx, nv)
      integer :: i, j, k, jl, jr
      real(wp) :: h_face, num, denom, href_l, href_r, e_prev

      if (use_open) then
         do concurrent(j=1:nv, i=1:nx) local(k, jl, jr, href_l, href_r, e_prev, h_face, num, denom)
            jl = max(1, j - 1)
            jr = min(ny_cells, j)
            href_l = href(i, jl)
            href_r = href(i, jr)
            e_prev = -0.5_wp*(href_l + href_r)
            num = 0.0_wp
            denom = 0.0_wp
            do k = 1, nz
               call frhat_h_face_step(h_layer(i, jl, k), h_layer(i, jr, k), &
                                      href_l, href_r, eff_scheme, e_prev, h_face)
               h_face = h_face*open_v(i, j, k)
               num = num + F_3d(i, j, k)*h_face
               denom = denom + h_face
            end do
            if (denom > 0.0_wp) then
               F_mean_2d(i, j) = num/denom
            else
               F_mean_2d(i, j) = 0.0_wp
            end if
         end do
      else
         do concurrent(j=1:nv, i=1:nx) local(k, jl, jr, href_l, href_r, e_prev, h_face, num, denom)
            jl = max(1, j - 1)
            jr = min(ny_cells, j)
            href_l = href(i, jl)
            href_r = href(i, jr)
            e_prev = -0.5_wp*(href_l + href_r)
            num = 0.0_wp
            denom = 0.0_wp
            do k = 1, nz
               call frhat_h_face_step(h_layer(i, jl, k), h_layer(i, jr, k), &
                                      href_l, href_r, eff_scheme, e_prev, h_face)
               num = num + F_3d(i, j, k)*h_face
               denom = denom + h_face
            end do
            if (denom > 0.0_wp) then
               F_mean_2d(i, j) = num/denom
            else
               F_mean_2d(i, j) = 0.0_wp
            end if
         end do
      end if
   end subroutine bc_fdm_v_impl

   pure subroutine apply_bt_correction(bt_work, ms, dt, metrics, skip_h_rescale, &
                                       grid, use_bc_pgf, use_visc_rem, scale, n_nonfin, n_inner, &
                                       rescale_tracers)
      !! Replace the bt mode in the per-layer face velocities with the end-of-step value: add
      !! `Δu·wt_k` to every layer, `Δu = u_bt_end − u_bt_at_n − dt·F_bt_u` (same for v). Both legs
      !! use the same end-step anchor (Hallberg 2009). Also rescales `h_layer` so the column matches
      !! `H_ref + η_end` (unless `skip_h_rescale`). The tracer content `h·c` is not rescaled (that
      !! breaks mass conservation); `c` is divided by the `h` ratio instead. `wt_k = open_k·vr_k /
      !! ⟨vr⟩_h`, `⟨vr⟩_h = Σ h_o·vr / Σ h_o`, `h_o = h_face·open`, so the OPEN-column mean moves by
      !! exactly `Δu`; `vr_k = visc_rem(k)` under `use_visc_rem`, else 1. Do not weight by `h`: that
      !! adds a positive-definite KE source and a shear feedback that destabilised `z_fixed`.
      !! `use_bc_pgf` adds the baroclinic-PGF retro-correction (depth-mean zero).
      type(barotropic_workstate_t), intent(in) :: bt_work
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      type(ocean_metrics_t), intent(in) :: metrics
         !! Curvilinear metrics, read by the bc-PGF retro-correction, and the carrier of the z-level
         !! closed-face mask. **REQUIRED**, like `metrics` in `derive_bt_from_layers`: an omitted
         !! `metrics` would silently select the full-column fold. With `use_closed_faces` a CLOSED
         !! layer gets `wt = 0` by construction, because the weight carries `open` and `⟨vr⟩_h` is
         !! the open-column mean, so that mean shifts by exactly `Δu`.
      logical, intent(in), optional :: skip_h_rescale
      logical, intent(in), optional :: rescale_tracers
         !! Default `.true.`: divide each `c` by the ratio `h` is multiplied by
         !! so the content `h*c` survives the rescale.  The pred_corr PREDICTOR
         !! passes `.false.`: its provisional `h` is discarded afterwards and
         !! its tracers are never advanced.
      type(hgrid_t), intent(in), optional :: grid
      logical, intent(in), optional :: use_bc_pgf
      logical, intent(in), optional :: use_visc_rem
         !! Weight the fold by `visc_rem/⟨visc_rem⟩_h`.  RETIRED as a live
         !! input path (`[ocean.bt] correction_visc_rem` is
         !! fail-loud at configure, D1 follow-up — MOM6's `accel_layer_u`
         !! never weights this fold) but the kernel dispatch stays, for
         !! its own direct unit tests.  Default `.false.` ⇒ the uniform
         !! fold, which `visc_rem_chain` also uses.
      real(wp), intent(in), optional :: scale
         !! Multiplier on the Δu correction (default 1, bit-identical).
         !! The pred_corr PREDICTOR passes `BE` so the provisional velocity
         !! is `up = u + dt_pred·(u_bc_accel + u_accel_bt)` with
         !! `dt_pred = BE·dt` (SPEC §2 P8) — the tendency applies are
         !! scaled by BE at their call sites, and this scales the
         !! barotropic-increment leg to match.
      integer, intent(out), optional :: n_nonfin
         !! Count of faces whose barotropic-correction Δ (`bt_*_end − *_at_n −
         !! dt·F_bt`) is NON-FINITE.  In a supercritical hot state the BT
         !! substep loop can reach Inf on at-floor columns, and the fold's
         !! `finite − Inf` mints NaN into the layer velocity; the guard SKIPS
         !! the fold write for such a face (leaving its velocity as-is for the
         !! truncation's NaN-catch backstop) and this counts it loudly.  0 on
         !! a healthy run.
      integer, intent(in), optional :: n_inner
         !! Barotropic substeps per outer step.  REQUIRED when
         !! `bt_work%bt_rescale_strong_drag` is on (PR-2, MOM6
         !! `RESCALE_STRONG_DRAG`):
         !! `bt_strong_drag`'s rational-approximation `bt_rem` does not
         !! satisfy `bt_rem**n_in == av_rem` exactly (unlike the plain
         !! power form, which does by construction), so the Δu/Δv
         !! correction is rescaled by `min(bt_rem**n_in/av_rem, 1.0)`
         !! before being distributed into the layers — keeping the
         !! correction consistent with the TRUE depth-mean remnant.
         !! Ignored when `bt_rescale_strong_drag` is off.

      integer :: nu, nv, nx, ny, nz, nfin
      integer :: nxh, nyh
      integer :: n_in
         !! Local copy of the optional `n_inner`.  Never read an absent
         !! optional inside `do concurrent`: ifx lowers the loop to an
         !! OpenMP region and loads every captured scalar at region entry,
         !! so a null reference segfaults even on a branch never taken.
      real(wp) :: du_scale
      integer :: frhat_scheme
      logical :: do_rescale, do_bc_pgf, do_visc_rem, do_open, do_bt_rescale
      integer :: it
      logical :: do_tr_rescale

      ! FRHAT_HYBRID only under closed faces -- see `derive_bt_from_layers`'
      ! matching comment (the same gate `compute_bt_rem_from_visc_rem`
      ! already applies to av_rem, extended here to this fold's two
      ! `do concurrent` blocks and their hand-inlined GPU twins below).
      frhat_scheme = merge(bt_work%frhat_scheme, FRHAT_ARITHMETIC, metrics%use_closed_faces)
      do_rescale = .true.
      if (present(skip_h_rescale)) do_rescale = .not. skip_h_rescale
      do_bc_pgf = .false.
      if (present(use_bc_pgf)) do_bc_pgf = use_bc_pgf
      do_visc_rem = .false.
      if (present(use_visc_rem)) do_visc_rem = use_visc_rem
      du_scale = 1.0_wp
      if (present(scale)) du_scale = scale
      do_open = metrics%use_closed_faces
      n_in = 1
      if (present(n_inner)) n_in = n_inner
      do_bt_rescale = bt_work%bt_rescale_strong_drag
      if (do_bt_rescale .and. .not. present(n_inner)) then
         error stop "apply_bt_correction: rescale_strong_drag requires n_inner"
      end if
      if (do_bc_pgf .and. .not. present(grid)) then
         error stop "apply_bt_correction: use_bc_pgf=true requires grid"
      end if

      nu = size(ms%u_face_x_layer, 1)
      ny = size(ms%u_face_x_layer, 2)
      nx = size(ms%v_face_y_layer, 1)
      nv = size(ms%v_face_y_layer, 2)
      nz = ms%nz_ml

      ! Loud count of non-finite fold Δ (2D, once per face) — the BT loop can
      ! reach Inf on at-floor columns in a supercritical state.  Read-only
      ! reduction (write out of the reduction loop, per the truncation fix).
      ! (No `present()` clause: this kernel's fold uses stdpar `do concurrent`
      ! managed memory, so callers do not acc-map bt_work; present_or_copyin
      ! reads the device copy in production and copies-in host data in the
      ! unmapped unit tests.)
      if (present(n_nonfin)) then
         nfin = 0
         call bc_nonfin_impl(nu, nv, nx, ny, dt, bt_work%bt_ubt_end, bt_work%ubt_at_n, &
                             bt_work%F_bt_u, bt_work%bt_vbt_end, bt_work%vbt_at_n, &
                             bt_work%F_bt_v, nfin)
         n_nonfin = nfin
      end if

      if (do_open) then
         call bc_fold_impl(nu, nv, nx, ny, nz, dt, du_scale, n_in, frhat_scheme, do_open, &
                           do_visc_rem, do_bt_rescale, bt_work%bt_ubt_end, bt_work%ubt_at_n, &
                           bt_work%F_bt_u, bt_work%av_rem_u, bt_work%bt_rem_u, bt_work%visc_rem_u, &
                           metrics%open_u, bt_work%bt_vbt_end, bt_work%vbt_at_n, bt_work%F_bt_v, &
                           bt_work%av_rem_v, bt_work%bt_rem_v, bt_work%visc_rem_v, metrics%open_v, &
                           bt_work%bt_H_ref, ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer)
      else
         ! `open_*` are `(1,1,1)` placeholders here: `visc_rem_*` stand in
         ! (right shape, `intent(in)`, never indexed as `open_*`).
         call bc_fold_impl(nu, nv, nx, ny, nz, dt, du_scale, n_in, frhat_scheme, do_open, &
                           do_visc_rem, do_bt_rescale, bt_work%bt_ubt_end, bt_work%ubt_at_n, &
                           bt_work%F_bt_u, bt_work%av_rem_u, bt_work%bt_rem_u, bt_work%visc_rem_u, &
                           bt_work%visc_rem_u, bt_work%bt_vbt_end, bt_work%vbt_at_n, bt_work%F_bt_v, &
                           bt_work%av_rem_v, bt_work%bt_rem_v, bt_work%visc_rem_v, bt_work%visc_rem_v, &
                           bt_work%bt_H_ref, ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer)
      end if

      ! bc-PGF additive per-layer correction. L = west/south cell, R =
      ! east/north cell. Each (pbce(k) - gtot_face) term is depth-mean-zero per
      ! column, so the column-mean velocity is unchanged (mass-flux invariant
      ! preserved). Interior faces only (wall faces already BT-zeroed).
      if (do_bc_pgf) then
         call bc_bc_pgf_impl(nu, nv, nx, ny, nz, dt, bt_work%pbce, bt_work%gtot_E, bt_work%gtot_W, &
                             bt_work%gtot_N, bt_work%gtot_S, bt_work%e_anom, metrics%idxCu, &
                             metrics%idyCv, ms%u_face_x_layer, ms%v_face_y_layer)
      end if

      if (do_rescale) then
         ! The tracer CONTENT `h*c` must survive the rescale (the slow
         ! continuity moved tracer and water together; this step only
         ! re-anchors the column total on the barotropic mode), so each
         ! `c` is divided by the same ratio `h` is multiplied by.  Runs
         ! BEFORE the `h` rescale, which it reads.
         do_tr_rescale = .true.
         if (present(rescale_tracers)) do_tr_rescale = rescale_tracers
         if (allocated(ms%tracers) .and. do_tr_rescale) then
            do it = 1, size(ms%tracers)
               call bt_rescale_conc_impl(size(ms%h_layer, 1), size(ms%h_layer, 2), nz, &
                                         ms%h_layer, bt_work%bt_H_ref, bt_work%bt_eta_end, &
                                         ms%tracers(it)%c)
            end do
         end if
         ! Bounds hoisted: `size()` in the loop header crashes ifx 2026.1's
         ! spir64 do-concurrent offload (ICE #5633).
         nxh = size(ms%h_layer, 1)
         nyh = size(ms%h_layer, 2)
         call bc_h_rescale_impl(nxh, nyh, nz, bt_work%bt_H_ref, bt_work%bt_eta_end, ms%h_layer)
      end if
   end subroutine apply_bt_correction

   pure subroutine bc_nonfin_impl(nu, nv, nx, ny, dt, bt_ubt_end, ubt_at_n, F_bt_u, bt_vbt_end, &
                                  vbt_at_n, F_bt_v, nfin)
      !! Flat explicit-shape impl of `apply_bt_correction`'s non-finite fold-Δ count.
      integer, intent(in) :: nu, nv, nx, ny
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: bt_ubt_end(nu, ny), ubt_at_n(nu, ny), F_bt_u(nu, ny)
      real(wp), intent(in) :: bt_vbt_end(nx, nv), vbt_at_n(nx, nv), F_bt_v(nx, nv)
      integer, intent(inout) :: nfin
      integer :: i, j

      do concurrent(j=1:ny, i=1:nu) reduce(+:nfin)
         if (.not. ieee_is_finite(bt_ubt_end(i, j) - ubt_at_n(i, j) &
                                  - dt*F_bt_u(i, j))) nfin = nfin + 1
      end do
      do concurrent(j=1:nv, i=1:nx) reduce(+:nfin)
         if (.not. ieee_is_finite(bt_vbt_end(i, j) - vbt_at_n(i, j) &
                                  - dt*F_bt_v(i, j))) nfin = nfin + 1
      end do
   end subroutine bc_nonfin_impl

   pure subroutine bc_fold_impl(nu, nv, nx, ny, nz, dt, du_scale, n_in, frhat_scheme, do_open, &
                                do_visc_rem, do_bt_rescale, bt_ubt_end, ubt_at_n, F_bt_u, av_rem_u, &
                                bt_rem_u, visc_rem_u, open_u, bt_vbt_end, vbt_at_n, F_bt_v, av_rem_v, &
                                bt_rem_v, visc_rem_v, open_v, bt_H_ref, h_layer, u_face_x_layer, &
                                v_face_y_layer)
      !! Flat explicit-shape impl of `apply_bt_correction`'s Δu/Δv fold (open-layer, uniform and
      !! visc_rem-weighted branches). `open_u`/`open_v` are indexed only when `do_open`.
      integer, intent(in) :: nu, nv, nx, ny, nz
      real(wp), intent(in) :: dt, du_scale
      integer, intent(in) :: n_in, frhat_scheme
      logical, intent(in) :: do_open, do_visc_rem, do_bt_rescale
      real(wp), intent(in) :: bt_ubt_end(nu, ny), ubt_at_n(nu, ny), F_bt_u(nu, ny)
      real(wp), intent(in) :: av_rem_u(nu, ny), bt_rem_u(nu, ny)
      real(wp), intent(in) :: visc_rem_u(nu, ny, nz), open_u(nu, ny, nz)
      real(wp), intent(in) :: bt_vbt_end(nx, nv), vbt_at_n(nx, nv), F_bt_v(nx, nv)
      real(wp), intent(in) :: av_rem_v(nx, nv), bt_rem_v(nx, nv)
      real(wp), intent(in) :: visc_rem_v(nx, nv, nz), open_v(nx, nv, nz)
      real(wp), intent(in) :: bt_H_ref(nx, ny), h_layer(nx, ny, nz)
      real(wp), intent(inout) :: u_face_x_layer(nu, ny, nz), v_face_y_layer(nx, nv, nz)
      integer :: i, j, k, il, ir, jl, jr
      real(wp) :: delta_u, delta_v
      real(wp) :: h_face, sum_h, sum_hvr, vr_bar, wt, vr_k
      real(wp) :: href_l, href_r, e_prev
      real(wp) :: hl_loc, hr_loc, h_arith_loc, h_harm_loc, e_cur_loc, d_shallow_loc, wt_arith_loc
         !! Hand-inlined `frhat_h_face_step` locals for the visc_rem-weighted
         !! fold's two `do concurrent` blocks below -- see the comment at
         !! their first use for why this is inlined rather than called.

      if (do_open) then
         ! OPEN-LAYER fold (`[vcoord] zfixed_closed_faces`):
         ! `wt = open·vr/⟨vr⟩_h` over `h_o = h_face·open`.  A CLOSED layer
         ! receives nothing.  Without visc_rem `wt = open` — written as
         ! exactly that (not `open·1/1`) so the no-visc_rem closed-face
         ! answer is the one this branch always gave.
         do concurrent(j=1:ny, i=1:nu) &
            local(k, il, ir, href_l, href_r, e_prev, delta_u, sum_h, sum_hvr, h_face, vr_bar, wt, vr_k, &
                  hl_loc, hr_loc, h_arith_loc, h_harm_loc, e_cur_loc, d_shallow_loc, wt_arith_loc)
            ! `frhat_h_face_step` hand-inlined -- see the comment at the
            ! visc_rem-weighted fold below (same `apply_bt_correction`
            ! call-site miscompile under NVHPC 25.5 `-stdpar=gpu`,
            ! reproduced here too via compute-sanitizer).
            delta_u = du_scale*(bt_ubt_end(i, j) - ubt_at_n(i, j) - dt*F_bt_u(i, j))
            if (do_bt_rescale) then
               if (av_rem_u(i, j) > 0.0_wp .and. ieee_is_finite(av_rem_u(i, j))) then
                  delta_u = delta_u*min(bt_rem_u(i, j)**n_in/av_rem_u(i, j), 1.0_wp)
               end if
            end if
            il = max(1, i - 1)
            ir = min(nu - 1, i)
            href_l = bt_H_ref(il, j)
            href_r = bt_H_ref(ir, j)
            e_prev = -0.5_wp*(href_l + href_r)
            sum_h = 0.0_wp
            sum_hvr = 0.0_wp
            do k = 1, nz
               hl_loc = h_layer(il, j, k)
               hr_loc = h_layer(ir, j, k)
               h_arith_loc = 0.5_wp*(hl_loc + hr_loc)
               if (frhat_scheme == FRHAT_HYBRID) then
                  d_shallow_loc = -min(href_l, href_r)
                  e_cur_loc = e_prev + h_arith_loc
                  ! hand-inlined frhat_h_face_step copy (NVHPC call-site miscompile, see local() comment above)
                  if (hl_loc <= H_VANISHED .or. hr_loc <= H_VANISHED) then
                     h_face = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
                  else if (e_prev >= d_shallow_loc) then
                     h_face = h_arith_loc
                  else
                     h_harm_loc = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
                     if (e_cur_loc <= d_shallow_loc) then
                        h_face = h_harm_loc
                     else
                        wt_arith_loc = (e_cur_loc - d_shallow_loc)/(h_arith_loc + H_DIV_EPS)
                        h_face = wt_arith_loc*h_arith_loc + (1.0_wp - wt_arith_loc)*h_harm_loc
                     end if
                  end if
                  e_prev = e_cur_loc
               else
                  h_face = h_arith_loc
               end if
               h_face = h_face*open_u(i, j, k)
               if (do_visc_rem) then
                  vr_k = visc_rem_u(i, j, k)
               else
                  vr_k = 1.0_wp
               end if
               sum_h = sum_h + h_face
               sum_hvr = sum_hvr + h_face*vr_k
            end do
            if (sum_h > 0.0_wp .and. ieee_is_finite(delta_u)) then
               vr_bar = 1.0_wp
               if (do_visc_rem .and. sum_hvr > 0.0_wp) vr_bar = sum_hvr/sum_h
               do k = 1, nz
                  if (do_visc_rem) then
                     wt = open_u(i, j, k)*visc_rem_u(i, j, k)/vr_bar
                  else
                     wt = open_u(i, j, k)
                  end if
                  u_face_x_layer(i, j, k) = u_face_x_layer(i, j, k) + delta_u*wt
               end do
            end if
         end do
         do concurrent(j=1:nv, i=1:nx) &
            local(k, jl, jr, href_l, href_r, e_prev, delta_v, sum_h, sum_hvr, h_face, vr_bar, wt, vr_k, &
                  hl_loc, hr_loc, h_arith_loc, h_harm_loc, e_cur_loc, d_shallow_loc, wt_arith_loc)
            ! See the matching comment in the u-branch above.
            delta_v = du_scale*(bt_vbt_end(i, j) - vbt_at_n(i, j) - dt*F_bt_v(i, j))
            if (do_bt_rescale) then
               if (av_rem_v(i, j) > 0.0_wp .and. ieee_is_finite(av_rem_v(i, j))) then
                  delta_v = delta_v*min(bt_rem_v(i, j)**n_in/av_rem_v(i, j), 1.0_wp)
               end if
            end if
            jl = max(1, j - 1)
            jr = min(nv - 1, j)
            href_l = bt_H_ref(i, jl)
            href_r = bt_H_ref(i, jr)
            e_prev = -0.5_wp*(href_l + href_r)
            sum_h = 0.0_wp
            sum_hvr = 0.0_wp
            do k = 1, nz
               hl_loc = h_layer(i, jl, k)
               hr_loc = h_layer(i, jr, k)
               h_arith_loc = 0.5_wp*(hl_loc + hr_loc)
               if (frhat_scheme == FRHAT_HYBRID) then
                  d_shallow_loc = -min(href_l, href_r)
                  e_cur_loc = e_prev + h_arith_loc
                  ! hand-inlined frhat_h_face_step copy, same reason as the u-branch above
                  if (hl_loc <= H_VANISHED .or. hr_loc <= H_VANISHED) then
                     h_face = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
                  else if (e_prev >= d_shallow_loc) then
                     h_face = h_arith_loc
                  else
                     h_harm_loc = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
                     if (e_cur_loc <= d_shallow_loc) then
                        h_face = h_harm_loc
                     else
                        wt_arith_loc = (e_cur_loc - d_shallow_loc)/(h_arith_loc + H_DIV_EPS)
                        h_face = wt_arith_loc*h_arith_loc + (1.0_wp - wt_arith_loc)*h_harm_loc
                     end if
                  end if
                  e_prev = e_cur_loc
               else
                  h_face = h_arith_loc
               end if
               h_face = h_face*open_v(i, j, k)
               if (do_visc_rem) then
                  vr_k = visc_rem_v(i, j, k)
               else
                  vr_k = 1.0_wp
               end if
               sum_h = sum_h + h_face
               sum_hvr = sum_hvr + h_face*vr_k
            end do
            if (sum_h > 0.0_wp .and. ieee_is_finite(delta_v)) then
               vr_bar = 1.0_wp
               if (do_visc_rem .and. sum_hvr > 0.0_wp) vr_bar = sum_hvr/sum_h
               do k = 1, nz
                  if (do_visc_rem) then
                     wt = open_v(i, j, k)*visc_rem_v(i, j, k)/vr_bar
                  else
                     wt = open_v(i, j, k)
                  end if
                  v_face_y_layer(i, j, k) = v_face_y_layer(i, j, k) + delta_v*wt
               end do
            end if
         end do
      else if (.not. do_visc_rem) then
         ! Uniform Δu distribution — every layer gets the same Δu.  The finite
         ! guard skips a face whose Δ is non-finite (Inf/NaN from a blown-up BT
         ! loop) so the fold never mints NaN into the layer velocity.
         do concurrent(k=1:nz, j=1:ny, i=1:nu) local(delta_u)
            delta_u = du_scale*(bt_ubt_end(i, j) - ubt_at_n(i, j) - dt*F_bt_u(i, j))
            if (do_bt_rescale) then
               if (av_rem_u(i, j) > 0.0_wp .and. ieee_is_finite(av_rem_u(i, j))) then
                  delta_u = delta_u*min(bt_rem_u(i, j)**n_in/av_rem_u(i, j), 1.0_wp)
               end if
            end if
            if (ieee_is_finite(delta_u)) then
               u_face_x_layer(i, j, k) = u_face_x_layer(i, j, k) + delta_u
            end if
         end do
         do concurrent(k=1:nz, j=1:nv, i=1:nx) local(delta_v)
            delta_v = du_scale*(bt_vbt_end(i, j) - vbt_at_n(i, j) - dt*F_bt_v(i, j))
            if (do_bt_rescale) then
               if (av_rem_v(i, j) > 0.0_wp .and. ieee_is_finite(av_rem_v(i, j))) then
                  delta_v = delta_v*min(bt_rem_v(i, j)**n_in/av_rem_v(i, j), 1.0_wp)
               end if
            end if
            if (ieee_is_finite(delta_v)) then
               v_face_y_layer(i, j, k) = v_face_y_layer(i, j, k) + delta_v
            end if
         end do
      else
         ! visc_rem-weighted fold on the full column: `wt = vr/⟨vr⟩_h`.
         ! A column with no thickness, or with `Σ h·vr = 0` (every layer
         ! fully damped), takes the uniform increment: `wt ≡ 1` is the
         ! only weight with the right depth mean when `⟨vr⟩_h` is
         ! undefined.
         do concurrent(j=1:ny, i=1:nu) &
            local(k, il, ir, href_l, href_r, e_prev, delta_u, sum_h, sum_hvr, h_face, vr_bar, wt, &
                  hl_loc, hr_loc, h_arith_loc, h_harm_loc, e_cur_loc, d_shallow_loc, wt_arith_loc)
            ! `frhat_h_face_step` is called BY HAND here, not via `call`: under NVHPC 25.5
            ! `-stdpar=gpu,mem:separate` this call site faulted inside the callee (a device-codegen
            ! defect; bounds and device mappings were fine). The inline body is textually identical
            ! to the body of `rdb_frhat_face.inc` (see the cross-TU inlining gotcha in `CLAUDE.md`).
            il = max(1, i - 1)
            ir = min(nu - 1, i)
            href_l = bt_H_ref(il, j)
            href_r = bt_H_ref(ir, j)
            delta_u = du_scale*(bt_ubt_end(i, j) - ubt_at_n(i, j) - dt*F_bt_u(i, j))
            if (do_bt_rescale) then
               if (av_rem_u(i, j) > 0.0_wp .and. ieee_is_finite(av_rem_u(i, j))) then
                  delta_u = delta_u*min(bt_rem_u(i, j)**n_in/av_rem_u(i, j), 1.0_wp)
               end if
            end if
            if (ieee_is_finite(delta_u)) then
               e_prev = -0.5_wp*(href_l + href_r)
               sum_h = 0.0_wp
               sum_hvr = 0.0_wp
               do k = 1, nz
                  hl_loc = h_layer(il, j, k)
                  hr_loc = h_layer(ir, j, k)
                  h_arith_loc = 0.5_wp*(hl_loc + hr_loc)
                  if (frhat_scheme == FRHAT_HYBRID) then
                     d_shallow_loc = -min(href_l, href_r)
                     e_cur_loc = e_prev + h_arith_loc
                     ! hand-inlined frhat_h_face_step copy (NVHPC call-site miscompile, see local() comment above)
                     if (hl_loc <= H_VANISHED .or. hr_loc <= H_VANISHED) then
                        h_face = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
                     else if (e_prev >= d_shallow_loc) then
                        h_face = h_arith_loc
                     else
                        h_harm_loc = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
                        if (e_cur_loc <= d_shallow_loc) then
                           h_face = h_harm_loc
                        else
                           wt_arith_loc = (e_cur_loc - d_shallow_loc)/(h_arith_loc + H_DIV_EPS)
                           h_face = wt_arith_loc*h_arith_loc + (1.0_wp - wt_arith_loc)*h_harm_loc
                        end if
                     end if
                     e_prev = e_cur_loc
                  else
                     h_face = h_arith_loc
                  end if
                  sum_h = sum_h + h_face
                  sum_hvr = sum_hvr + h_face*visc_rem_u(i, j, k)
               end do
               if (sum_h > 0.0_wp .and. sum_hvr > 0.0_wp) then
                  vr_bar = sum_hvr/sum_h
                  do k = 1, nz
                     wt = visc_rem_u(i, j, k)/vr_bar
                     u_face_x_layer(i, j, k) = u_face_x_layer(i, j, k) + delta_u*wt
                  end do
               else
                  do k = 1, nz
                     u_face_x_layer(i, j, k) = u_face_x_layer(i, j, k) + delta_u
                  end do
               end if
            end if
         end do
         do concurrent(j=1:nv, i=1:nx) &
            local(k, jl, jr, href_l, href_r, e_prev, delta_v, sum_h, sum_hvr, h_face, vr_bar, wt, &
                  hl_loc, hr_loc, h_arith_loc, h_harm_loc, e_cur_loc, d_shallow_loc, wt_arith_loc)
            ! See the matching comment in the u-branch above -- `jl`/`jr`/
            ! `href_l`/`href_r` computed unconditionally, and
            ! `frhat_h_face_step` inlined by hand for the same reason.
            jl = max(1, j - 1)
            jr = min(nv - 1, j)
            href_l = bt_H_ref(i, jl)
            href_r = bt_H_ref(i, jr)
            delta_v = du_scale*(bt_vbt_end(i, j) - vbt_at_n(i, j) - dt*F_bt_v(i, j))
            if (do_bt_rescale) then
               if (av_rem_v(i, j) > 0.0_wp .and. ieee_is_finite(av_rem_v(i, j))) then
                  delta_v = delta_v*min(bt_rem_v(i, j)**n_in/av_rem_v(i, j), 1.0_wp)
               end if
            end if
            if (ieee_is_finite(delta_v)) then
               e_prev = -0.5_wp*(href_l + href_r)
               sum_h = 0.0_wp
               sum_hvr = 0.0_wp
               do k = 1, nz
                  hl_loc = h_layer(i, jl, k)
                  hr_loc = h_layer(i, jr, k)
                  h_arith_loc = 0.5_wp*(hl_loc + hr_loc)
                  if (frhat_scheme == FRHAT_HYBRID) then
                     d_shallow_loc = -min(href_l, href_r)
                     e_cur_loc = e_prev + h_arith_loc
                     ! hand-inlined frhat_h_face_step copy, same reason as the u-branch above
                     if (hl_loc <= H_VANISHED .or. hr_loc <= H_VANISHED) then
                        h_face = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
                     else if (e_prev >= d_shallow_loc) then
                        h_face = h_arith_loc
                     else
                        h_harm_loc = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
                        if (e_cur_loc <= d_shallow_loc) then
                           h_face = h_harm_loc
                        else
                           wt_arith_loc = (e_cur_loc - d_shallow_loc)/(h_arith_loc + H_DIV_EPS)
                           h_face = wt_arith_loc*h_arith_loc + (1.0_wp - wt_arith_loc)*h_harm_loc
                        end if
                     end if
                     e_prev = e_cur_loc
                  else
                     h_face = h_arith_loc
                  end if
                  sum_h = sum_h + h_face
                  sum_hvr = sum_hvr + h_face*visc_rem_v(i, j, k)
               end do
               if (sum_h > 0.0_wp .and. sum_hvr > 0.0_wp) then
                  vr_bar = sum_hvr/sum_h
                  do k = 1, nz
                     wt = visc_rem_v(i, j, k)/vr_bar
                     v_face_y_layer(i, j, k) = v_face_y_layer(i, j, k) + delta_v*wt
                  end do
               else
                  do k = 1, nz
                     v_face_y_layer(i, j, k) = v_face_y_layer(i, j, k) + delta_v
                  end do
               end if
            end if
         end do
      end if
   end subroutine bc_fold_impl

   pure subroutine bc_bc_pgf_impl(nu, nv, nx, ny, nz, dt, pbce, gtot_E, gtot_W, gtot_N, gtot_S, &
                                  e_anom, idxCu, idyCv, u_face_x_layer, v_face_y_layer)
      !! Flat explicit-shape impl of `apply_bt_correction`'s bc-PGF per-layer correction.
      integer, intent(in) :: nu, nv, nx, ny, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: pbce(nx, ny, nz), e_anom(nx, ny)
      real(wp), intent(in) :: gtot_E(nx, ny), gtot_W(nx, ny), gtot_N(nx, ny), gtot_S(nx, ny)
      real(wp), intent(in) :: idxCu(nu, ny), idyCv(nx, nv)
      real(wp), intent(inout) :: u_face_x_layer(nu, ny, nz), v_face_y_layer(nx, nv, nz)
      integer :: i, j, k
      real(wp) :: du_bc, dv_bc

      do concurrent(k=1:nz, j=1:ny, i=2:nu - 1) local(du_bc)
         du_bc = -dt*((pbce(i, j, k) - gtot_W(i, j)) &
                      *e_anom(i, j) &
                      - (pbce(i - 1, j, k) - gtot_E(i - 1, j)) &
                      *e_anom(i - 1, j))*idxCu(i, j)
         if (ieee_is_finite(du_bc)) u_face_x_layer(i, j, k) = u_face_x_layer(i, j, k) + du_bc
      end do
      do concurrent(k=1:nz, j=2:nv - 1, i=1:nx) local(dv_bc)
         dv_bc = -dt*((pbce(i, j, k) - gtot_S(i, j)) &
                      *e_anom(i, j) &
                      - (pbce(i, j - 1, k) - gtot_N(i, j - 1)) &
                      *e_anom(i, j - 1))*idyCv(i, j)
         if (ieee_is_finite(dv_bc)) v_face_y_layer(i, j, k) = v_face_y_layer(i, j, k) + dv_bc
      end do
   end subroutine bc_bc_pgf_impl

   pure subroutine bc_h_rescale_impl(nxh, nyh, nz, bt_H_ref, bt_eta_end, h_layer)
      !! Flat explicit-shape impl of `apply_bt_correction`'s column `h` rescale to `H_ref + η_end`.
      integer, intent(in) :: nxh, nyh, nz
      real(wp), intent(in) :: bt_H_ref(nxh, nyh), bt_eta_end(nxh, nyh)
      real(wp), intent(inout) :: h_layer(nxh, nyh, nz)
      integer :: i, j, k
      real(wp) :: total_h_old, total_h_new, ratio

      do concurrent(j=1:nyh, i=1:nxh) &
         local(k, total_h_old, total_h_new, ratio)
         total_h_old = 0.0_wp
         do k = 1, nz
            total_h_old = total_h_old + h_layer(i, j, k)
         end do
         total_h_new = bt_H_ref(i, j) + bt_eta_end(i, j)
         if (total_h_old > 0.0_wp) then
            ratio = total_h_new/total_h_old
            do k = 1, nz
               h_layer(i, j, k) = h_layer(i, j, k)*ratio
            end do
         end if
      end do
   end subroutine bc_h_rescale_impl

   pure subroutine bt_rescale_conc_impl(nx, ny, nz, h_layer, H_ref, eta_end, c)
      !! Companion of the `h` rescale in `apply_bt_correction`: the column's
      !! layers are scaled by `ratio = (H_ref + eta_end)/Σ_k h`, so the stored
      !! concentration is divided by `ratio` and the content `h*c` is
      !! unchanged (conserved tracer content).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: H_ref(nx, ny), eta_end(nx, ny)
      real(wp), intent(inout) :: c(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: total_h_old, ratio
      do concurrent(j=1:ny, i=1:nx) local(k, total_h_old, ratio)
         total_h_old = 0.0_wp
         do k = 1, nz
            total_h_old = total_h_old + h_layer(i, j, k)
         end do
         ratio = (H_ref(i, j) + eta_end(i, j))/max(total_h_old, tiny(1.0_wp))
         if (total_h_old > 0.0_wp .and. ratio > 0.0_wp) then
            do k = 1, nz
               c(i, j, k) = c(i, j, k)/ratio
            end do
         end if
      end do
   end subroutine bt_rescale_conc_impl

   pure subroutine snapshot_eta_PF(bt_work)
      !! Snapshot `bt_eta` into `eta_PF` — the free-surface height the slow PGF
      !! sees this stage. Later differenced by `compute_e_anom`.
      type(barotropic_workstate_t), intent(inout) :: bt_work
      integer :: nx, ny
      nx = size(bt_work%bt_eta, 1)
      ny = size(bt_work%bt_eta, 2)
      call bc_snapshot_eta_impl(nx, ny, bt_work%bt_eta, bt_work%eta_PF)
   end subroutine snapshot_eta_PF

   pure subroutine bc_snapshot_eta_impl(nx, ny, bt_eta, eta_PF)
      !! Flat explicit-shape impl of `snapshot_eta_PF`.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: bt_eta(nx, ny)
      real(wp), intent(inout) :: eta_PF(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         eta_PF(i, j) = bt_eta(i, j)
      end do
   end subroutine bc_snapshot_eta_impl

   pure function pgf_free_surface_gravity(pgf) result(g_pf)
      !! The gravity of the free-surface term the slow layer PGF carries, `−∂⟨PGF⟩/∂(∇η)` (m/s²) for
      !! uniform density:
      !! * MONT, FV_LITE and FV_WRIGHT are built from the free surface down, so carry none (0).
      !! * FV_MOM6 carries `gfs_scale·g·ρ_ref/ρ₀` after MOM6's `GFS_scale` correction.
      !! * GPRIME's top layer carries `g_FS`. The barotropic substep's own `−g_bt·∇η` duplicates
      !!   this, so it is the only part of `⟨PGF⟩` the fast forcing may shed
      !!   (`set_fast_forcing_eta_pf`).
      type(ocean_pressure_force_t), intent(in) :: pgf
      real(wp) :: g_pf
      select case (pgf%variant)
      case (OPGF_VARIANT_FV_MOM6)
         g_pf = pgf%gfs_scale*GRAVITY*pgf%rho_ref/pgf%rho0
      case (OPGF_VARIANT_GPRIME)
         g_pf = pgf%gprime_gfs
      case default
         g_pf = 0.0_wp
      end select
   end function pgf_free_surface_gravity

   pure subroutine set_fast_forcing_eta_pf(grid, metrics, bt_work, nx, ny, g_pf, eta_seam, use_seam)
      !! The substep's frozen forcing under the MOM6 split (`[ocean.bt] bc_pgf_forcing`):
      !!     F_bt_u_fast = F_bt_u + g_pf·(η_PF(i) − η_PF(i−1))·idxCu
      !! The substep integrates `−g_bt·∇η` live, so only the free-surface term the slow PGF carries
      !! (`pgf_free_surface_gravity`, at `η_PF = bt_eta`) is shed. Shedding the whole depth-mean PGF
      !! would also lose its baroclinic (JEBAR) part. `eta_seam`/`use_seam`: if the surface-pressure
      !! load also enters the slow PGF (`[ocean.pgf] p_top_in_bc`), shed `g_pf·∇η_ib` here to count
      !! it once. Otherwise pass any full-size array and `.false.`.
      integer, intent(in) :: nx, ny
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(barotropic_workstate_t), intent(inout) :: bt_work
      real(wp), intent(in) :: g_pf
      real(wp), intent(in) :: eta_seam(nx, ny)
      logical, intent(in) :: use_seam
      integer :: nu, nv

      if (.false.) nu = grid%nx_total
      nu = nx + 1
      nv = ny + 1
      call bc_fast_forcing_impl(nx, ny, nu, nv, g_pf, use_seam, eta_seam, bt_work%bt_eta, &
                                bt_work%F_bt_u, bt_work%F_bt_v, metrics%idxCu, metrics%idyCv, &
                                bt_work%F_bt_u_fast, bt_work%F_bt_v_fast)
   end subroutine set_fast_forcing_eta_pf

   pure subroutine bc_fast_forcing_impl(nx, ny, nu, nv, g_pf, use_seam, eta_seam, bt_eta, F_bt_u, &
                                        F_bt_v, idxCu, idyCv, F_bt_u_fast, F_bt_v_fast)
      !! Flat explicit-shape impl of `set_fast_forcing_eta_pf`.
      integer, intent(in) :: nx, ny, nu, nv
      real(wp), intent(in) :: g_pf
      logical, intent(in) :: use_seam
      real(wp), intent(in) :: eta_seam(nx, ny), bt_eta(nx, ny)
      real(wp), intent(in) :: F_bt_u(nu, ny), F_bt_v(nx, nv), idxCu(nu, ny), idyCv(nx, nv)
      real(wp), intent(inout) :: F_bt_u_fast(nu, ny), F_bt_v_fast(nx, nv)
      integer :: i, j
      real(wp) :: d_eta

      do concurrent(j=1:ny, i=1:nu) local(d_eta)
         if (i == 1 .or. i == nu) then
            F_bt_u_fast(i, j) = F_bt_u(i, j)
         else
            d_eta = bt_eta(i, j) - bt_eta(i - 1, j)
            if (use_seam) d_eta = d_eta - (eta_seam(i, j) - eta_seam(i - 1, j))
            F_bt_u_fast(i, j) = F_bt_u(i, j) + g_pf*d_eta*idxCu(i, j)
         end if
      end do
      do concurrent(j=1:nv, i=1:nx) local(d_eta)
         if (j == 1 .or. j == nv) then
            F_bt_v_fast(i, j) = F_bt_v(i, j)
         else
            d_eta = bt_eta(i, j) - bt_eta(i, j - 1)
            if (use_seam) d_eta = d_eta - (eta_seam(i, j) - eta_seam(i, j - 1))
            F_bt_v_fast(i, j) = F_bt_v(i, j) + g_pf*d_eta*idyCv(i, j)
         end if
      end do
   end subroutine bc_fast_forcing_impl

   pure subroutine compute_pbce(grid, bt_work, pgf, ms)
      !! Per-layer pressure-anomaly gravity coefficient (m/s²): the response of layer k's pressure
      !! to a unit change in η. Montgomery form, bottom-up (k=1 bed, k=nz surface):
      !!     pbce(:,:,nz) = g·ρ_ref/ρ_0
      !!     do k = nz-1, 1, -1:  pbce(:,:,k) = pbce(:,:,k+1) + g_prime_K·(e_top_of_k − e_bed)/H
      !! Uniform-density column ⇒ pbce−gtot ≡ 0 ⇒ the bc-PGF correction is a no-op. Reads
      !! `pgf%e_face`, which only the `fv_mom6` variant populates (`configure_ocean_pgf` refuses
      !! `correction_bc_pgf` otherwise; the `error stop` below is a backstop).
      type(hgrid_t), intent(in) :: grid
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(ocean_pressure_force_t), intent(in) :: pgf
      type(multilayer_state_t), intent(in) :: ms

      integer :: nx, ny, nz
      real(wp) :: g_surf, inv_rho0

      if (pgf%variant /= OPGF_VARIANT_FV_MOM6) then
         error stop "compute_pbce: requires ocean_pgf_form = 'fv_mom6' "// &
            "(pgf%e_face is not populated by other variants)."
      end if

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      inv_rho0 = 1.0_wp/pgf%rho0
      g_surf = GRAVITY*pgf%rho_ref*inv_rho0

      call bc_pbce_impl(nx, ny, nz, g_surf, inv_rho0, ms%h_layer, ms%rho_layer, &
                        pgf%e_face%data, bt_work%pbce)
   end subroutine compute_pbce

   pure subroutine bc_pbce_impl(nx, ny, nz, g_surf, inv_rho0, h_layer, rho_layer, e_face, pbce)
      !! Flat explicit-shape impl of `compute_pbce`.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: g_surf, inv_rho0
      real(wp), intent(in) :: h_layer(nx, ny, nz), rho_layer(nx, ny, nz), e_face(nx, ny, nz + 1)
      real(wp), intent(inout) :: pbce(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: h_col, g_prime_K, e_above, e_bed

      do concurrent(j=1:ny, i=1:nx) local(k, h_col, g_prime_K, e_above, e_bed)
         h_col = 0.0_wp
         do k = 1, nz
            h_col = h_col + h_layer(i, j, k)
         end do
         if (h_col <= 0.0_wp) h_col = 1.0_wp     ! dry cell — pbce won't be used
         e_bed = e_face(i, j, 1)
         pbce(i, j, nz) = g_surf
         do k = nz - 1, 1, -1
            g_prime_K = GRAVITY*(rho_layer(i, j, k + 1) - rho_layer(i, j, k))*inv_rho0
            e_above = e_face(i, j, k + 1)
            pbce(i, j, k) = pbce(i, j, k + 1) &
                                    + g_prime_K*(e_above - e_bed)/h_col
         end do
      end do
   end subroutine bc_pbce_impl

   pure subroutine compute_gtot_faces(grid, bt_work, ms, metrics)
      !! Face-centred depth-weighted column averages of `pbce` (gtot_E/W/N/S). Wall cells fall back
      !! to `pbce(:,:,nz)`. Σ_k h_face(k)·(pbce(k) − gtot_face) = 0 per column, so the bc-PGF Δu
      !! correction is depth-mean zero, but only under the SAME `h_face` weight the fast loop
      !! integrates (`frhat_h_face_step`, gated on `metrics%use_closed_faces` as in
      !! `derive_bt_from_layers`). A plain arithmetic mean breaks that. `frhat_h_face_step` is
      !! hand-inlined in all four face loops rather than `call`ed, for the NVHPC `-stdpar=gpu`
      !! miscompile documented in `apply_bt_correction`. The inline copy is textually identical to
      !! `rdb_frhat_face.inc`'s body.
      type(hgrid_t), intent(in) :: grid
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(multilayer_state_t), intent(in) :: ms
      type(ocean_metrics_t), intent(in) :: metrics
         !! REQUIRED, like every other frhat call site's `metrics` --
         !! see `derive_bt_from_layers`'s docstring for why an optional
         !! here is the defect class, not a defect.

      integer :: nx, ny, nz, scheme

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      ! Gated exactly like every other frhat call site in this module --
      ! see `derive_bt_from_layers`'s matching comment.
      scheme = merge(bt_work%frhat_scheme, FRHAT_ARITHMETIC, metrics%use_closed_faces)

      call bc_gtot_impl(nx, ny, nz, scheme, bt_work%bt_H_ref, ms%h_layer, bt_work%pbce, &
                        bt_work%gtot_E, bt_work%gtot_W, bt_work%gtot_N, bt_work%gtot_S)
   end subroutine compute_gtot_faces

   pure subroutine bc_gtot_impl(nx, ny, nz, scheme, bt_H_ref, h_layer, pbce, gtot_E, gtot_W, &
                                gtot_N, gtot_S)
      !! Flat explicit-shape impl of `compute_gtot_faces` (E, W, N, S faces and their walls).
      integer, intent(in) :: nx, ny, nz, scheme
      real(wp), intent(in) :: bt_H_ref(nx, ny), h_layer(nx, ny, nz), pbce(nx, ny, nz)
      real(wp), intent(inout) :: gtot_E(nx, ny), gtot_W(nx, ny), gtot_N(nx, ny), gtot_S(nx, ny)
      integer :: i, j, k
      real(wp) :: h_face, h_sum, p_sum, href_l, href_r, e_prev
      real(wp) :: hl_loc, hr_loc, h_arith_loc, h_harm_loc, e_cur_loc, d_shallow_loc, wt_arith_loc
         !! Hand-inlined `frhat_h_face_step` locals -- see `compute_gtot_faces`'
         !! docstring for why this routine inlines rather than calls.

      do concurrent(j=1:ny, i=1:nx - 1) &
         local(k, h_face, h_sum, p_sum, href_l, href_r, e_prev, &
               hl_loc, hr_loc, h_arith_loc, h_harm_loc, e_cur_loc, d_shallow_loc, wt_arith_loc)
         href_l = bt_H_ref(i, j)
         href_r = bt_H_ref(i + 1, j)
         e_prev = -0.5_wp*(href_l + href_r)
         h_sum = 0.0_wp
         p_sum = 0.0_wp
         do k = 1, nz
            ! `frhat_h_face_step` hand-inlined -- see this routine's
            ! docstring above (NVHPC call-site miscompile).
            hl_loc = h_layer(i, j, k)
            hr_loc = h_layer(i + 1, j, k)
            h_arith_loc = 0.5_wp*(hl_loc + hr_loc)
            if (scheme == FRHAT_HYBRID) then
               d_shallow_loc = -min(href_l, href_r)
               e_cur_loc = e_prev + h_arith_loc
               ! hand-inlined frhat_h_face_step copy (NVHPC call-site miscompile, see docstring above)
               if (hl_loc <= H_VANISHED .or. hr_loc <= H_VANISHED) then
                  h_face = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
               else if (e_prev >= d_shallow_loc) then
                  h_face = h_arith_loc
               else
                  h_harm_loc = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
                  if (e_cur_loc <= d_shallow_loc) then
                     h_face = h_harm_loc
                  else
                     wt_arith_loc = (e_cur_loc - d_shallow_loc)/(h_arith_loc + H_DIV_EPS)
                     h_face = wt_arith_loc*h_arith_loc + (1.0_wp - wt_arith_loc)*h_harm_loc
                  end if
               end if
               e_prev = e_cur_loc
            else
               h_face = h_arith_loc
            end if
            h_sum = h_sum + h_face
            p_sum = p_sum + h_face*pbce(i, j, k)
         end do
         if (h_sum > 0.0_wp) then
            gtot_E(i, j) = p_sum/h_sum
         else
            gtot_E(i, j) = pbce(i, j, nz)
         end if
      end do
      do concurrent(j=1:ny)
         gtot_E(nx, j) = pbce(nx, j, nz)
      end do

      do concurrent(j=1:ny, i=2:nx) &
         local(k, h_face, h_sum, p_sum, href_l, href_r, e_prev, &
               hl_loc, hr_loc, h_arith_loc, h_harm_loc, e_cur_loc, d_shallow_loc, wt_arith_loc)
         href_l = bt_H_ref(i - 1, j)
         href_r = bt_H_ref(i, j)
         e_prev = -0.5_wp*(href_l + href_r)
         h_sum = 0.0_wp
         p_sum = 0.0_wp
         do k = 1, nz
            ! See the matching comment in the E-face loop above.
            hl_loc = h_layer(i - 1, j, k)
            hr_loc = h_layer(i, j, k)
            h_arith_loc = 0.5_wp*(hl_loc + hr_loc)
            if (scheme == FRHAT_HYBRID) then
               d_shallow_loc = -min(href_l, href_r)
               e_cur_loc = e_prev + h_arith_loc
               ! hand-inlined frhat_h_face_step copy, same reason as the E-face loop above
               if (hl_loc <= H_VANISHED .or. hr_loc <= H_VANISHED) then
                  h_face = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
               else if (e_prev >= d_shallow_loc) then
                  h_face = h_arith_loc
               else
                  h_harm_loc = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
                  if (e_cur_loc <= d_shallow_loc) then
                     h_face = h_harm_loc
                  else
                     wt_arith_loc = (e_cur_loc - d_shallow_loc)/(h_arith_loc + H_DIV_EPS)
                     h_face = wt_arith_loc*h_arith_loc + (1.0_wp - wt_arith_loc)*h_harm_loc
                  end if
               end if
               e_prev = e_cur_loc
            else
               h_face = h_arith_loc
            end if
            h_sum = h_sum + h_face
            p_sum = p_sum + h_face*pbce(i, j, k)
         end do
         if (h_sum > 0.0_wp) then
            gtot_W(i, j) = p_sum/h_sum
         else
            gtot_W(i, j) = pbce(i, j, nz)
         end if
      end do
      do concurrent(j=1:ny)
         gtot_W(1, j) = pbce(1, j, nz)
      end do

      do concurrent(j=1:ny - 1, i=1:nx) &
         local(k, h_face, h_sum, p_sum, href_l, href_r, e_prev, &
               hl_loc, hr_loc, h_arith_loc, h_harm_loc, e_cur_loc, d_shallow_loc, wt_arith_loc)
         href_l = bt_H_ref(i, j)
         href_r = bt_H_ref(i, j + 1)
         e_prev = -0.5_wp*(href_l + href_r)
         h_sum = 0.0_wp
         p_sum = 0.0_wp
         do k = 1, nz
            ! See the matching comment in the E-face loop above.
            hl_loc = h_layer(i, j, k)
            hr_loc = h_layer(i, j + 1, k)
            h_arith_loc = 0.5_wp*(hl_loc + hr_loc)
            if (scheme == FRHAT_HYBRID) then
               d_shallow_loc = -min(href_l, href_r)
               e_cur_loc = e_prev + h_arith_loc
               ! hand-inlined frhat_h_face_step copy, same reason as the E-face loop above
               if (hl_loc <= H_VANISHED .or. hr_loc <= H_VANISHED) then
                  h_face = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
               else if (e_prev >= d_shallow_loc) then
                  h_face = h_arith_loc
               else
                  h_harm_loc = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
                  if (e_cur_loc <= d_shallow_loc) then
                     h_face = h_harm_loc
                  else
                     wt_arith_loc = (e_cur_loc - d_shallow_loc)/(h_arith_loc + H_DIV_EPS)
                     h_face = wt_arith_loc*h_arith_loc + (1.0_wp - wt_arith_loc)*h_harm_loc
                  end if
               end if
               e_prev = e_cur_loc
            else
               h_face = h_arith_loc
            end if
            h_sum = h_sum + h_face
            p_sum = p_sum + h_face*pbce(i, j, k)
         end do
         if (h_sum > 0.0_wp) then
            gtot_N(i, j) = p_sum/h_sum
         else
            gtot_N(i, j) = pbce(i, j, nz)
         end if
      end do
      do concurrent(i=1:nx)
         gtot_N(i, ny) = pbce(i, ny, nz)
      end do

      do concurrent(j=2:ny, i=1:nx) &
         local(k, h_face, h_sum, p_sum, href_l, href_r, e_prev, &
               hl_loc, hr_loc, h_arith_loc, h_harm_loc, e_cur_loc, d_shallow_loc, wt_arith_loc)
         href_l = bt_H_ref(i, j - 1)
         href_r = bt_H_ref(i, j)
         e_prev = -0.5_wp*(href_l + href_r)
         h_sum = 0.0_wp
         p_sum = 0.0_wp
         do k = 1, nz
            ! See the matching comment in the E-face loop above.
            hl_loc = h_layer(i, j - 1, k)
            hr_loc = h_layer(i, j, k)
            h_arith_loc = 0.5_wp*(hl_loc + hr_loc)
            if (scheme == FRHAT_HYBRID) then
               d_shallow_loc = -min(href_l, href_r)
               e_cur_loc = e_prev + h_arith_loc
               ! hand-inlined frhat_h_face_step copy, same reason as the E-face loop above
               if (hl_loc <= H_VANISHED .or. hr_loc <= H_VANISHED) then
                  h_face = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
               else if (e_prev >= d_shallow_loc) then
                  h_face = h_arith_loc
               else
                  h_harm_loc = (hl_loc*hr_loc)/(h_arith_loc + H_DIV_EPS)
                  if (e_cur_loc <= d_shallow_loc) then
                     h_face = h_harm_loc
                  else
                     wt_arith_loc = (e_cur_loc - d_shallow_loc)/(h_arith_loc + H_DIV_EPS)
                     h_face = wt_arith_loc*h_arith_loc + (1.0_wp - wt_arith_loc)*h_harm_loc
                  end if
               end if
               e_prev = e_cur_loc
            else
               h_face = h_arith_loc
            end if
            h_sum = h_sum + h_face
            p_sum = p_sum + h_face*pbce(i, j, k)
         end do
         if (h_sum > 0.0_wp) then
            gtot_S(i, j) = p_sum/h_sum
         else
            gtot_S(i, j) = pbce(i, j, nz)
         end if
      end do
      do concurrent(i=1:nx)
         gtot_S(i, 1) = pbce(i, 1, nz)
      end do
   end subroutine bc_gtot_impl

   pure subroutine compute_e_anom(bt_work)
      !! SSH anomaly = 0.5·(bt_eta_end + bt_eta) − eta_PF: the part of η the BT
      !! substep produced beyond what the slow PGF saw. Zero at steady state.
      type(barotropic_workstate_t), intent(inout) :: bt_work
      integer :: nx, ny
      nx = size(bt_work%e_anom, 1)
      ny = size(bt_work%e_anom, 2)
      call bc_e_anom_impl(nx, ny, bt_work%bt_eta_end, bt_work%bt_eta, bt_work%eta_PF, &
                          bt_work%e_anom)
   end subroutine compute_e_anom

   pure subroutine bc_e_anom_impl(nx, ny, bt_eta_end, bt_eta, eta_PF, e_anom)
      !! Flat explicit-shape impl of `compute_e_anom`.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: bt_eta_end(nx, ny), bt_eta(nx, ny), eta_PF(nx, ny)
      real(wp), intent(inout) :: e_anom(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         e_anom(i, j) = 0.5_wp*(bt_eta_end(i, j) + bt_eta(i, j)) &
                                - eta_PF(i, j)
      end do
   end subroutine bc_e_anom_impl

   pure subroutine compute_bt_rem(grid, bt_work, ms, metrics, r_linear, hbbl, dt_inner)
      !! Per-face multiplicative damping factor for the BT-substep velocity
      !! update (linear-drag branch):
      !!     bt_rem_face = Htot_face / (Htot_face + r·hbbl·dt_inner)
      !! applied as ubt_new = bt_rem_u·(ubt_old + dt_inner·forces) each inner
      !! step. When the `bt_substep_drag` knob is off this must NOT be called and
      !! the workspace stays at 1 (no-op, bit-identical).
      type(hgrid_t), intent(in) :: grid
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(multilayer_state_t), intent(in) :: ms
      type(ocean_metrics_t), intent(in) :: metrics
         !! REQUIRED (see `derive_bt_from_layers`).  Under
         !! `[vcoord] zfixed_closed_faces` `Htot_face` is the OPEN-column
         !! face depth `Σ_k h_face·open` — the column `ubt` is the mean of
         !! and the one the fast loop transports on — so the bed stress
         !! `r·hbbl·ubt` is spread over the depth that actually carries the
         !! barotropic momentum.  The full-column depth would under-damp a
         !! partially closed face by its closed fraction.  `.false.` (the
         !! default) ⇒ the original loops, textually unchanged; `open_*`
         !! is never named.
      real(wp), intent(in) :: r_linear   !! Linear drag rate at the bed (1/s)
      real(wp), intent(in) :: hbbl       !! BBL thickness over which drag acts (m)
      real(wp), intent(in) :: dt_inner   !! BT-substep dt (s)

      integer :: nx, ny, nz
      real(wp) :: drag_dt

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      drag_dt = r_linear*hbbl*dt_inner   ! product is in metres

      if (metrics%use_closed_faces) then
         call bt_rem_open_impl(nx, ny, nz, ms%h_layer, metrics%open_u, &
                               metrics%open_v, drag_dt, &
                               bt_work%bt_rem_u, bt_work%bt_rem_v)
         return
      end if

      call bc_bt_rem_impl(nx, ny, nz, ms%h_layer, drag_dt, bt_work%bt_rem_u, bt_work%bt_rem_v)
   end subroutine compute_bt_rem

   pure subroutine bc_bt_rem_impl(nx, ny, nz, h_layer, drag_dt, bt_rem_u, bt_rem_v)
      !! Flat explicit-shape impl of `compute_bt_rem`'s full-column (default) branch.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: drag_dt
      real(wp), intent(inout) :: bt_rem_u(nx + 1, ny), bt_rem_v(nx, ny + 1)
      integer :: i, j, k
      real(wp) :: htot_face

      do concurrent(j=1:ny, i=2:nx) local(k, htot_face)
         htot_face = 0.0_wp
         do k = 1, nz
            htot_face = htot_face + 0.5_wp*(h_layer(i - 1, j, k) + h_layer(i, j, k))
         end do
         if (htot_face > 0.0_wp) then
            bt_rem_u(i, j) = htot_face/(htot_face + drag_dt)
         else
            bt_rem_u(i, j) = 1.0_wp
         end if
      end do
      do concurrent(j=1:ny)
         bt_rem_u(1, j) = 1.0_wp
         bt_rem_u(nx + 1, j) = 1.0_wp
      end do

      do concurrent(j=2:ny, i=1:nx) local(k, htot_face)
         htot_face = 0.0_wp
         do k = 1, nz
            htot_face = htot_face + 0.5_wp*(h_layer(i, j - 1, k) + h_layer(i, j, k))
         end do
         if (htot_face > 0.0_wp) then
            bt_rem_v(i, j) = htot_face/(htot_face + drag_dt)
         else
            bt_rem_v(i, j) = 1.0_wp
         end if
      end do
      do concurrent(i=1:nx)
         bt_rem_v(i, 1) = 1.0_wp
         bt_rem_v(i, ny + 1) = 1.0_wp
      end do
   end subroutine bc_bt_rem_impl

   pure subroutine reset_bt_rem(grid, bt_work)
      !! `bt_rem_u/v` ≡ 1 (the init value). Wave drag MULTIPLIES into it, so something must reset it
      !! to 1 each stage, else it compounds geometrically across outer steps and annihilates the
      !! barotropic mode. Multiplicative-accumulator contract: exactly ONE routine resets
      !! `bt_rem_u/v` each stage: `compute_bt_rem` (`[ocean.bt] substep_drag`),
      !! `compute_bt_rem_from_visc_rem`, or, when both are off, this routine (picked by the dispatch
      !! in `run_stage_split`). Every other contributor (today `compute_bt_rem_wave_drag`)
      !! MULTIPLIES, and `mask_bt_rem` runs last. A new contributor must extend that dispatch, or
      !! use one unconditional reset plus independent contributors (the `vmix_assemble` idiom).
      !! Gate: `test_ocean_wave_drag :: wave_drag_no_compounding`.
      type(hgrid_t), intent(in) :: grid
      type(barotropic_workstate_t), intent(inout) :: bt_work
      integer :: nx, ny

      nx = grid%nx_total
      ny = grid%ny_total
      call bc_reset_bt_rem_impl(nx, ny, bt_work%bt_rem_u, bt_work%bt_rem_v)
   end subroutine reset_bt_rem

   pure subroutine bc_reset_bt_rem_impl(nx, ny, bt_rem_u, bt_rem_v)
      !! Flat explicit-shape impl of `reset_bt_rem`.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: bt_rem_u(nx + 1, ny), bt_rem_v(nx, ny + 1)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx + 1)
         bt_rem_u(i, j) = 1.0_wp
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         bt_rem_v(i, j) = 1.0_wp
      end do
   end subroutine bc_reset_bt_rem_impl

   pure subroutine compute_bt_rem_from_visc_rem(grid, bt_work, ms, metrics, n_inner)
      !! Build the barotropic multiplier from the viscous remnant used by the layered momentum
      !! solve. A resetter, mutually exclusive with `bt_substep_drag`; composes with `bt_halo`.
      !! `av_rem = sum(h_face·visc_rem)/sum(h_face)` over the open column (not the `h_face·visc_rem`
      !! forcing weight). `bt_rem = av_rem**(1/n_inner)` for positive `av_rem`, else zero; strong
      !! drag uses `n_inner·av_rem/(1+(n_inner−1)·av_rem)`. Land and dry faces are masked after the
      !! reset. Loops cover ghosts too, so `visc_rem` halos must be valid first.
      type(hgrid_t), intent(in) :: grid
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(multilayer_state_t), intent(in) :: ms
      type(ocean_metrics_t), intent(in) :: metrics
         !! REQUIRED — see `derive_bt_from_layers`/`face_depth_mean_u`.
      integer, intent(in) :: n_inner
         !! Barotropic substeps per outer step (MOM6 `nstep`; must be
         !! >= 1 — `auto_n_inner`/the input floor already enforce
         !! that).  `Instep = 1/n_inner`.

      integer :: nu, nv, ny_u, nx_v
      real(wp) :: instep
      real(wp) :: rn
      integer :: av_rem_scheme
         !! `frhat_scheme` is forced to FRHAT_ARITHMETIC under OPEN z_fixed/zstar steps (`.not.
         !! metrics%use_closed_faces`). On the 1-degree Southern Ocean open-step case HYBRID
         !! weighting pulls `av_rem` UP, i.e. less barotropic damping, and En grew without bound.
         !! Under CLOSED faces it is masked downstream and HYBRID is required
         !! (`docs/visc_rem_bt_rem_plan.md` Section 7). Why the sign flips is not fully understood;
         !! this gate is the conservative fix.

      av_rem_scheme = merge(bt_work%frhat_scheme, FRHAT_ARITHMETIC, metrics%use_closed_faces)
      call face_depth_mean_u(grid, bt_work%visc_rem_u, ms%h_layer, bt_work%av_rem_u, &
                             ms%nz_ml, metrics, bt_work%bt_H_ref, av_rem_scheme)
      call face_depth_mean_v(grid, bt_work%visc_rem_v, ms%h_layer, bt_work%av_rem_v, &
                             ms%nz_ml, metrics, bt_work%bt_H_ref, av_rem_scheme)

      nu = size(bt_work%av_rem_u, 1)
      ny_u = size(bt_work%av_rem_u, 2)
      nx_v = size(bt_work%av_rem_v, 1)
      nv = size(bt_work%av_rem_v, 2)
      instep = 1.0_wp/real(n_inner, wp)
      rn = real(n_inner, wp)

      call bc_bt_rem_visc_impl(nu, nv, ny_u, nx_v, bt_work%bt_strong_drag, instep, rn, &
                               bt_work%av_rem_u, bt_work%av_rem_v, bt_work%bt_rem_u, &
                               bt_work%bt_rem_v)
   end subroutine compute_bt_rem_from_visc_rem

   pure subroutine bc_bt_rem_visc_impl(nu, nv, ny_u, nx_v, bt_strong_drag, instep, rn, av_rem_u, &
                                       av_rem_v, bt_rem_u, bt_rem_v)
      !! Flat explicit-shape impl of `compute_bt_rem_from_visc_rem`: `bt_rem` from `av_rem`.
      integer, intent(in) :: nu, nv, ny_u, nx_v
      logical, intent(in) :: bt_strong_drag
      real(wp), intent(in) :: instep, rn
      real(wp), intent(in) :: av_rem_u(nu, ny_u), av_rem_v(nx_v, nv)
      real(wp), intent(inout) :: bt_rem_u(nu, ny_u), bt_rem_v(nx_v, nv)
      integer :: i, j

      if (bt_strong_drag) then
         do concurrent(j=1:ny_u, i=1:nu)
            bt_rem_u(i, j) = 0.0_wp
            if (av_rem_u(i, j) > 0.0_wp .and. ieee_is_finite(av_rem_u(i, j))) then
               bt_rem_u(i, j) = (rn*av_rem_u(i, j))/ &
                                        (1.0_wp + (rn - 1.0_wp)*av_rem_u(i, j))
            end if
         end do
         do concurrent(j=1:nv, i=1:nx_v)
            bt_rem_v(i, j) = 0.0_wp
            if (av_rem_v(i, j) > 0.0_wp .and. ieee_is_finite(av_rem_v(i, j))) then
               bt_rem_v(i, j) = (rn*av_rem_v(i, j))/ &
                                        (1.0_wp + (rn - 1.0_wp)*av_rem_v(i, j))
            end if
         end do
      else
         do concurrent(j=1:ny_u, i=1:nu)
            bt_rem_u(i, j) = 0.0_wp
            if (av_rem_u(i, j) > 0.0_wp .and. ieee_is_finite(av_rem_u(i, j))) then
               bt_rem_u(i, j) = rdb_sm_pow(av_rem_u(i, j), instep)
            end if
         end do
         do concurrent(j=1:nv, i=1:nx_v)
            bt_rem_v(i, j) = 0.0_wp
            if (av_rem_v(i, j) > 0.0_wp .and. ieee_is_finite(av_rem_v(i, j))) then
               bt_rem_v(i, j) = rdb_sm_pow(av_rem_v(i, j), instep)
            end if
         end do
      end if
   end subroutine bc_bt_rem_visc_impl

   pure subroutine bt_rem_open_impl(nx, ny, nz, h_layer, open_u, open_v, drag_dt, &
                                    bt_rem_u, bt_rem_v)
      !! `compute_bt_rem` under `[vcoord] zfixed_closed_faces`: the
      !! same `H/(H + r·hbbl·dt_inner)` with `H = Σ_k h_face·open` (the
      !! OPEN-column centred face depth, the weight `face_depth_mean_*`
      !! uses).  A face whose every layer is closed has `H = 0` and keeps
      !! `bt_rem = 1`, exactly like a dry face on the original path (it
      !! carries no barotropic transport: `dy_cu_bt = 0` there).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: open_u(nx + 1, ny, nz), open_v(nx, ny + 1, nz)
      real(wp), intent(in) :: drag_dt
         !! `r_linear·hbbl·dt_inner` (m).
      real(wp), intent(inout) :: bt_rem_u(nx + 1, ny), bt_rem_v(nx, ny + 1)
      integer :: i, j, k
      real(wp) :: htot_face

      do concurrent(j=1:ny, i=2:nx) local(k, htot_face)
         htot_face = 0.0_wp
         do k = 1, nz
            htot_face = htot_face + &
                        0.5_wp*(h_layer(i - 1, j, k) + h_layer(i, j, k))*open_u(i, j, k)
         end do
         if (htot_face > 0.0_wp) then
            bt_rem_u(i, j) = htot_face/(htot_face + drag_dt)
         else
            bt_rem_u(i, j) = 1.0_wp
         end if
      end do
      do concurrent(j=1:ny)
         bt_rem_u(1, j) = 1.0_wp
         bt_rem_u(nx + 1, j) = 1.0_wp
      end do

      do concurrent(j=2:ny, i=1:nx) local(k, htot_face)
         htot_face = 0.0_wp
         do k = 1, nz
            htot_face = htot_face + &
                        0.5_wp*(h_layer(i, j - 1, k) + h_layer(i, j, k))*open_v(i, j, k)
         end do
         if (htot_face > 0.0_wp) then
            bt_rem_v(i, j) = htot_face/(htot_face + drag_dt)
         else
            bt_rem_v(i, j) = 1.0_wp
         end if
      end do
      do concurrent(i=1:nx)
         bt_rem_v(i, 1) = 1.0_wp
         bt_rem_v(i, ny + 1) = 1.0_wp
      end do
   end subroutine bt_rem_open_impl

   pure subroutine compute_bt_rem_wave_drag(grid, bt_work, ms, metrics, dt_inner)
      !! MULTIPLIES the Egbert & Ray (2001) / Jayne & St Laurent (2001)
      !! linear (Rayleigh) barotropic wave drag into `bt_rem_u/v`:
      !!     bt_rem_u *= Htot_face / (Htot_face + lwd_drag_u·dt_inner)
      !! `lwd_drag_u/v` is a static, face-resident piston velocity [m/s]
      !! built once at configure by `configure_ocean_wave_drag`. Uses the
      !! IDENTICAL `Htot_face` expression as `compute_bt_rem` (reuse, not
      !! a second `H_tot`). Composes with `substep_drag` exactly as MOM6
      !! composes `lin_drag_u` with the viscous remnant. `Htot_face <= 0`
      !! ⇒ leave `bt_rem` unmodified (MOM6's guard).
      type(hgrid_t), intent(in) :: grid
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(multilayer_state_t), intent(in) :: ms
      type(ocean_metrics_t), intent(in) :: metrics
         !! REQUIRED.  Under `[vcoord] zfixed_closed_faces`
         !! `Htot_face = Σ_k h_face·open` — the same OPEN-column depth
         !! `compute_bt_rem` uses there, so the "identical `Htot_face`"
         !! contract above holds on both paths: the piston velocity
         !! `r_H` damps the column that carries `ubt`, at the rate
         !! `r_H/H_open`.  `.false.` ⇒ the original loops, unchanged.
      real(wp), intent(in) :: dt_inner   !! BT-substep dt (s)

      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      if (metrics%use_closed_faces) then
         call bt_rem_wave_drag_open_impl(nx, ny, nz, ms%h_layer, metrics%open_u, &
                                         metrics%open_v, bt_work%lwd_drag_u, &
                                         bt_work%lwd_drag_v, dt_inner, &
                                         bt_work%bt_rem_u, bt_work%bt_rem_v)
         return
      end if

      call bc_wave_drag_impl(nx, ny, nz, ms%h_layer, bt_work%lwd_drag_u, bt_work%lwd_drag_v, &
                             dt_inner, bt_work%bt_rem_u, bt_work%bt_rem_v)
   end subroutine compute_bt_rem_wave_drag

   pure subroutine bc_wave_drag_impl(nx, ny, nz, h_layer, lwd_drag_u, lwd_drag_v, dt_inner, &
                                     bt_rem_u, bt_rem_v)
      !! Flat explicit-shape impl of `compute_bt_rem_wave_drag`'s full-column (default) branch.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: lwd_drag_u(nx + 1, ny), lwd_drag_v(nx, ny + 1)
      real(wp), intent(in) :: dt_inner
      real(wp), intent(inout) :: bt_rem_u(nx + 1, ny), bt_rem_v(nx, ny + 1)
      integer :: i, j, k
      real(wp) :: htot_face

      do concurrent(j=1:ny, i=2:nx) local(k, htot_face)
         htot_face = 0.0_wp
         do k = 1, nz
            htot_face = htot_face + 0.5_wp*(h_layer(i - 1, j, k) + h_layer(i, j, k))
         end do
         if (htot_face > 0.0_wp) then
            bt_rem_u(i, j) = bt_rem_u(i, j)* &
                                     (htot_face/(htot_face + lwd_drag_u(i, j)*dt_inner))
         end if
      end do

      do concurrent(j=2:ny, i=1:nx) local(k, htot_face)
         htot_face = 0.0_wp
         do k = 1, nz
            htot_face = htot_face + 0.5_wp*(h_layer(i, j - 1, k) + h_layer(i, j, k))
         end do
         if (htot_face > 0.0_wp) then
            bt_rem_v(i, j) = bt_rem_v(i, j)* &
                                     (htot_face/(htot_face + lwd_drag_v(i, j)*dt_inner))
         end if
      end do
   end subroutine bc_wave_drag_impl

   pure subroutine bt_rem_wave_drag_open_impl(nx, ny, nz, h_layer, open_u, open_v, &
                                              lwd_u, lwd_v, dt_inner, bt_rem_u, bt_rem_v)
      !! `compute_bt_rem_wave_drag` under `[vcoord] zfixed_closed_faces`:
      !! MULTIPLIES `H/(H + r_H·dt_inner)` into `bt_rem` with the OPEN-column
      !! face depth `H = Σ_k h_face·open` (the `bt_rem_open_impl` depth).
      !! `H <= 0` (every layer closed) ⇒ unmodified, MOM6's guard.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: open_u(nx + 1, ny, nz), open_v(nx, ny + 1, nz)
      real(wp), intent(in) :: lwd_u(nx + 1, ny), lwd_v(nx, ny + 1)
      real(wp), intent(in) :: dt_inner
      real(wp), intent(inout) :: bt_rem_u(nx + 1, ny), bt_rem_v(nx, ny + 1)
      integer :: i, j, k
      real(wp) :: htot_face

      do concurrent(j=1:ny, i=2:nx) local(k, htot_face)
         htot_face = 0.0_wp
         do k = 1, nz
            htot_face = htot_face + &
                        0.5_wp*(h_layer(i - 1, j, k) + h_layer(i, j, k))*open_u(i, j, k)
         end do
         if (htot_face > 0.0_wp) then
            bt_rem_u(i, j) = bt_rem_u(i, j)*(htot_face/(htot_face + lwd_u(i, j)*dt_inner))
         end if
      end do

      do concurrent(j=2:ny, i=1:nx) local(k, htot_face)
         htot_face = 0.0_wp
         do k = 1, nz
            htot_face = htot_face + &
                        0.5_wp*(h_layer(i, j - 1, k) + h_layer(i, j, k))*open_v(i, j, k)
         end do
         if (htot_face > 0.0_wp) then
            bt_rem_v(i, j) = bt_rem_v(i, j)*(htot_face/(htot_face + lwd_v(i, j)*dt_inner))
         end if
      end do
   end subroutine bt_rem_wave_drag_open_impl

   pure subroutine mask_bt_rem(grid, metrics, bt_work)
      !! Fold the static land face masks into the BT-substep damping factor
      !! (bt_rem_u(land)=0 ⇒ no velocity across a land face). Runs every outer
      !! step AFTER `compute_bt_rem` (which resets bt_rem each step, so the mask
      !! must be re-applied). All-wet ⇒ wet_u/v≡1 ⇒ no-op (bit-identical).
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(barotropic_workstate_t), intent(inout) :: bt_work
      integer :: nx, ny

      nx = grid%nx_total
      ny = grid%ny_total
      call bc_mask_bt_rem_impl(nx, ny, metrics%wet_u, metrics%wet_v, bt_work%bt_rem_u, &
                               bt_work%bt_rem_v)
   end subroutine mask_bt_rem

   pure subroutine bc_mask_bt_rem_impl(nx, ny, wet_u, wet_v, bt_rem_u, bt_rem_v)
      !! Flat explicit-shape impl of `mask_bt_rem`.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: wet_u(nx + 1, ny), wet_v(nx, ny + 1)
      real(wp), intent(inout) :: bt_rem_u(nx + 1, ny), bt_rem_v(nx, ny + 1)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx + 1)
         bt_rem_u(i, j) = wet_u(i, j)*bt_rem_u(i, j)
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         bt_rem_v(i, j) = wet_v(i, j)*bt_rem_v(i, j)
      end do
   end subroutine bc_mask_bt_rem_impl

   pure subroutine set_local_BT_cont_types(grid, metrics, bt_work, ms, dt_outer)
      !! Populate `bt_work%BTCL_u/v` — the per-face flux-closure coefficients
      !! consumed by `find_uhbt` — from the current `h_layer`. Upstream-h-sum
      !! approach: FA_u_W0=FA_u_E0=Σ_k h_face (centred); FA_u_WW=Σ_k h_layer(west)
      !! and FA_u_EE=Σ_k h_layer(east) (saturated-regime upstream draw); uBT_WW/EE
      !! = ±VOL_CFL·dx/dt_outer pin the saturation velocity; uh_crv*/uh_** are the
      !! C¹-matching coefficients (Hallberg & Adcroft 2009). No-op when
      !! `use_bt_cont_type = .false.` (BTCL_u/v unallocated).
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(barotropic_workstate_t), intent(inout) :: bt_work
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: dt_outer

      integer :: nx, ny, nz
      real(wp) :: inv_dt

      ! Boundary u/v-faces are not written — they keep their type-default zero;
      ! find_uhbt(0, zero_BTC) = 0, matching the wall-zero ubt they carry.

      if (.not. bt_work%use_bt_cont_type) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      inv_dt = 1.0_wp/dt_outer

      call bc_btcl_impl(nx, ny, nz, inv_dt, metrics%dxCu, metrics%dyCv, ms%h_layer, &
                        bt_work%BTCL_u, bt_work%BTCL_v)

      ! Boundary u-faces (i=1, i=nx_face) and v-faces (j=1, j=ny_face)
      ! stay at their type-default zero — wall faces in our setup carry
      ! ubt=0 and find_uhbt(0, anything)=0, so no flux through them.
   end subroutine set_local_BT_cont_types

   pure subroutine bc_btcl_impl(nx, ny, nz, inv_dt, dxCu, dyCv, h_layer, BTCL_u, BTCL_v)
      !! Flat explicit-shape impl of `set_local_BT_cont_types`. `BTCL_u/v` are arrays of a POD
      !! derived type, so the element `%` stays; no parent object is mapped.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: inv_dt
      real(wp), intent(in) :: dxCu(nx + 1, ny), dyCv(nx, ny + 1), h_layer(nx, ny, nz)
      type(local_BT_cont_u_type), intent(inout) :: BTCL_u(nx + 1, ny)
      type(local_BT_cont_v_type), intent(inout) :: BTCL_v(nx, ny + 1)
      real(wp), parameter :: C1_3 = 1.0_wp/3.0_wp
      integer :: i, j, k
      real(wp) :: fa_centre, fa_up_W, fa_up_E, fa_up_N, fa_up_S
      real(wp) :: h_face, u_cfl_x, u_cfl_y, inv_ucfl_x2, inv_ucfl_y2
      ! u_cfl_x/y + inv_ucfl_x2/y2 are written per-iteration as DC locals
      ! (declared here so the `local()` clause can name them).

      ! ---- u-faces (i in 2..nx) ----
      ! Per-face CFL velocity BTC_VOL_CFL·dxCu/dt_outer.
      do concurrent(j=1:ny, i=2:nx) &
         local(k, fa_centre, fa_up_W, fa_up_E, h_face, u_cfl_x, inv_ucfl_x2)
         u_cfl_x = BTC_VOL_CFL*dxCu(i, j)*inv_dt
         inv_ucfl_x2 = 0.0_wp
         if (u_cfl_x > 0.0_wp) inv_ucfl_x2 = 1.0_wp/(u_cfl_x*u_cfl_x)
         fa_centre = 0.0_wp
         fa_up_W = 0.0_wp
         fa_up_E = 0.0_wp
         do k = 1, nz
            h_face = 0.5_wp*(h_layer(i - 1, j, k) + h_layer(i, j, k))
            if (h_face > BTC_H_NEGLECT) fa_centre = fa_centre + h_face
            if (h_layer(i - 1, j, k) > BTC_H_NEGLECT) then
               fa_up_W = fa_up_W + h_layer(i - 1, j, k)
            end if
            if (h_layer(i, j, k) > BTC_H_NEGLECT) then
               fa_up_E = fa_up_E + h_layer(i, j, k)
            end if
         end do

         BTCL_u(i, j)%FA_u_W0 = fa_centre
         BTCL_u(i, j)%FA_u_E0 = fa_centre
         BTCL_u(i, j)%FA_u_WW = fa_up_W
         BTCL_u(i, j)%FA_u_EE = fa_up_E
         BTCL_u(i, j)%uBT_WW = u_cfl_x
         BTCL_u(i, j)%uBT_EE = -u_cfl_x
         BTCL_u(i, j)%uh_crvW = C1_3*(fa_up_W - fa_centre)*inv_ucfl_x2
         BTCL_u(i, j)%uh_crvE = C1_3*(fa_up_E - fa_centre)*inv_ucfl_x2
         BTCL_u(i, j)%uh_WW = u_cfl_x*C1_3*(2.0_wp*fa_centre + fa_up_W)
         BTCL_u(i, j)%uh_EE = -u_cfl_x*C1_3*(2.0_wp*fa_centre + fa_up_E)
      end do

      ! ---- v-faces (j in 2..ny) ----
      do concurrent(j=2:ny, i=1:nx) &
         local(k, fa_centre, fa_up_N, fa_up_S, h_face, u_cfl_y, inv_ucfl_y2)
         u_cfl_y = BTC_VOL_CFL*dyCv(i, j)*inv_dt
         inv_ucfl_y2 = 0.0_wp
         if (u_cfl_y > 0.0_wp) inv_ucfl_y2 = 1.0_wp/(u_cfl_y*u_cfl_y)
         fa_centre = 0.0_wp
         fa_up_N = 0.0_wp
         fa_up_S = 0.0_wp
         do k = 1, nz
            h_face = 0.5_wp*(h_layer(i, j - 1, k) + h_layer(i, j, k))
            if (h_face > BTC_H_NEGLECT) fa_centre = fa_centre + h_face
            if (h_layer(i, j - 1, k) > BTC_H_NEGLECT) then
               fa_up_S = fa_up_S + h_layer(i, j - 1, k)
            end if
            if (h_layer(i, j, k) > BTC_H_NEGLECT) then
               fa_up_N = fa_up_N + h_layer(i, j, k)
            end if
         end do

         ! Convention: vBT_SS > 0 → southward-draw saturation (v > 0 flow,
         ! upstream is cell j-1, the "S" column).  vBT_NN < 0 → northward-
         ! draw saturation.  Mirrors MOM6's local_BT_cont_v_type.
         BTCL_v(i, j)%FA_v_S0 = fa_centre
         BTCL_v(i, j)%FA_v_N0 = fa_centre
         BTCL_v(i, j)%FA_v_SS = fa_up_S
         BTCL_v(i, j)%FA_v_NN = fa_up_N
         BTCL_v(i, j)%vBT_SS = u_cfl_y
         BTCL_v(i, j)%vBT_NN = -u_cfl_y
         BTCL_v(i, j)%vh_crvS = C1_3*(fa_up_S - fa_centre)*inv_ucfl_y2
         BTCL_v(i, j)%vh_crvN = C1_3*(fa_up_N - fa_centre)*inv_ucfl_y2
         BTCL_v(i, j)%vh_SS = u_cfl_y*C1_3*(2.0_wp*fa_centre + fa_up_S)
         BTCL_v(i, j)%vh_NN = -u_cfl_y*C1_3*(2.0_wp*fa_centre + fa_up_N)
      end do
   end subroutine bc_btcl_impl

#include "rdb_frhat_face.inc"

#include "rdb_safe_math_core.inc"

#include "rdb_safe_math_pow.inc"

end module rdb_barotropic_coupling
