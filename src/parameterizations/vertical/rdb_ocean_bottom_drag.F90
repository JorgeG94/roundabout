!! Bottom drag for the ocean dynamical core.  Applies a momentum sink at the bed-adjacent LIVE
!! layer of each face: `ms%k_bot_u/v`, the first layer live on both sides counting up from the
!! bed (bed at k=1, surface at k=nz).  `k_bot ≡ 1` on every coordinate without a static bed
!! filler; under `z_fixed` the layers below it are inert fillers the vdiff solve cuts out of
!! the column, and a drag on `k = 1` would never reach water.  Two variants, selected by a tag:
!!
!!   BDRAG_LINEAR    — Rayleigh-style: du/dt = -r * u, `r` in 1/s.
!!   BDRAG_QUADRATIC — log-layer drag: du/dt = -C_d * |U_bot| * u / h_bot, a closure for the
!!                     unresolved bottom boundary layer; C_d ~ 2.5e-3 is the MOM6 / ROMS default.
!!
!! Only the bed layer feels the drag (unless `hbbl > 0`): the kernel writes into its own
!! tendency buffer (`du_drag`, `dv_drag`) and the apply step adds `dt * tendency` to
!! `u_face_x_layer` / `v_face_y_layer`, the additive-tendency pattern of Coriolis, PGF and
!! hvisc.
module rdb_ocean_bottom_drag
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp, H_VANISHED
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_scratch_3d, only: scratch_3d_buffer_t, &
                             scratch_3d_buffer_enter_data_impl, &
                             scratch_3d_buffer_exit_data_impl
   implicit none
   private

   public :: ocean_bottom_drag_t
   public :: ocean_bottom_drag_compute_tendencies
   public :: ocean_bottom_drag_apply_tendencies
   public :: ocean_channel_drag_compute_tendencies
   public :: ocean_channel_drag_apply_tendencies
   public :: parse_bdrag_variant
   public :: bdrag_variant_is_implemented

   real(wp), parameter :: SIDE_H_VANISH = 1.5e-4_wp
      !! Layer-thickness threshold below which a cross-stream neighbour layer counts as "blocked by
      !! sloping bathymetry" for the channel-drag perimeter fraction (the `H_VANISHED` role).

   integer, parameter, public :: BDRAG_LINEAR = 1
      !! Linear Rayleigh drag.  Use for analytic / regression tests
      !! where energy decay rate must be predictable.
   integer, parameter, public :: BDRAG_QUADRATIC = 2
      !! Log-layer / quadratic drag.  Production default.
   integer, parameter, public :: BDRAG_INVALID = -1
      !! Sentinel returned by `parse_bdrag_variant` for an unrecognised string.  Linear
      !! (`τ = ρ·r·u`) and quadratic (`τ = ρ·C_d·|u|·u`) have different coefficient dimensions and
      !! energy-decay laws, so a typo must abort rather than silently pick one.

   type :: ocean_bottom_drag_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.
      integer :: variant = BDRAG_QUADRATIC
         !! Active drag variant.
      real(wp) :: r_linear = 0.0_wp
         !! Linear Rayleigh coefficient (1/s).  Zero disables the linear branch even if the variant
         !! tag selects it.
      real(wp) :: c_drag = 0.0_wp
         !! Quadratic-drag coefficient (dimensionless).  Zero disables the quadratic branch.  MOM6 /
         !! ROMS default is 2.5e-3.
      real(wp) :: h_min = 1.0e-3_wp
         !! Floor on the bottom-layer thickness inside the `u / h_bot` division (the bottom layer can
         !! pinch out under ZSTAR_FULL).
      real(wp) :: hbbl = 0.0_wp
         !! Bottom-boundary-layer thickness (m) over which the drag is distributed (MOM6 HBBL).  Zero
         !! (default): the drag is applied to the bed layer only.  Positive: the stress is spread
         !! across the bottom `hbbl` metres so very thin bed layers don't see all the damping.
      real(wp) :: drag_bg_vel = 0.0_wp
         !! Background velocity floor (m/s) for the quadratic and distributed forms (MOM6
         !! DRAG_BG_VEL): the effective bottom speed is `max(drag_bg_vel, |u_bbl|)`.  MOM6 production
         !! default 0.1 m/s; zero (default) disables the floor.
      real(wp) :: bbl_thick_min = 0.0_wp
         !! Minimum effective BBL thickness (m) in the `stress / h_bbl` denominator (MOM6
         !! BBL_THICK_MIN), guarding `hbbl - sum(h_bottom_layers)` against zero when the bottom layers
         !! are very thin.  Zero (default): no floor (falls back to `h_min`).
      real(wp) :: bed_factor = 1.0_wp
         !! Multiplier on the bed-layer (`k = k_bot`) drag tendency only; layers above it are
         !! unchanged.  Default `1.0`.  Driver writes from `cfg%ocean%bdrag%bed_factor` at init; see
         !! `compute_distributed_drag`.
      logical :: zlevel_faces = .false.
         !! `[vcoord] zfixed_closed_faces`; mirrors `ocean_vdiff_t%zlevel_faces`, which
         !! `diffuse_velocity_columns_impl` uses to place its own bed-BC row.  Feeds the shared
         !! `rdb_blf_is_live` `kb_live` search so both modules walk a vanished static `kb` up to the
         !! same first-live row for the same face.  The driver writes it alongside
         !! `ocean_state%vdiff%zlevel_faces` when closed faces latch ON (`rdb_ocean_setup.F90`).
         !! Default `.false.`.
      logical :: implicit = .false.
         !! Backward-Euler (implicit) bottom drag when `.true.`: `u^{n+1} = u/(1 + dt·λ)`,
         !! unconditionally stable for any bottom-layer thickness (MOM6's implicit bottom-BC drag).
         !! Default `.false.`: explicit forward-Euler tendency, conditionally unstable on thin shelf
         !! bottom layers (`dt·λ > 1`).  Driver writes from `cfg%ocean%bdrag%implicit` at init.

      logical :: channel_drag = .false.
         !! Enable the per-layer lateral side-wall (channel) Rayleigh drag (MOM6 CHANNEL_DRAG
         !! analogue).  Default `.false.`: the channel-drag kernels are skipped and
         !! `lambda_side_u/v` are never allocated.  Driver writes from
         !! `cfg%ocean%bdrag%channel_drag` after `init`, before `enter_data` (which builds them).
      integer :: fp_nx = 0, fp_ny = 0, fp_nz = 0
         !! Extents latched at `init` for the lazily built `lambda_side_u/v`.
      real(wp) :: cdrag_side = 0.0_wp
         !! Side-wall drag coefficient (dimensionless).  Zero (default): zero side-drag rate even when
         !! `channel_drag = .true.`.

      type(scratch_3d_buffer_t) :: du_drag
         !! Drag tendency at east faces, shape (nx+1, ny, nz).
         !! In the bed-only mode only `k = k_bot_u` (the face's first live
         !! layer, `1` off `z_fixed`) carries a non-zero value.
      type(scratch_3d_buffer_t) :: dv_drag
         !! Drag tendency at north faces, shape (nx, ny+1, nz).

      logical :: implicit_fold = .false.
         !! When `.true.`, also fill the bed-layer (`k = k_bot`) Rayleigh RATE fields
         !! `lambda_bot_u/v` (1/s) in `compute_tendencies` so the vdiff solver can fold the drag into
         !! its tridiagonal diagonal (`[ocean.vdiff] implicit_drag`).  The explicit `du_drag` tendency
         !! is then NOT applied by the driver, to avoid double-counting.  Default `.false.`.  Driver
         !! sets this from `cfg%ocean%vdiff%implicit_drag` at configure.

      real(wp), allocatable :: lambda_bot_u(:, :)
         !! Bed-layer (`k = k_bot_u`) bottom-drag Rayleigh RATE λ (1/s) at east faces, `(nx+1, ny)`.
         !! `λ = c_d·|U_bbl|/h_kb` (quadratic) or `r` (linear), `|U|` frozen at uⁿ.  Consumed by
         !! `vdiff_apply_momentum` as the `+dt·λ` diagonal add when `implicit_drag`.  Zero unless
         !! `implicit_fold = .true.`.
      real(wp), allocatable :: lambda_bot_v(:, :)
         !! Bed-layer bottom-drag Rayleigh rate λ (1/s) at north faces,
         !! shape (nx, ny+1).

      type(scratch_3d_buffer_t) :: lambda_side_u
         !! Per-layer side-drag Rayleigh RATE (1/s) at east faces,
         !! shape (nx+1, ny, nz).  Stored (not a tendency) so the apply
         !! can use the implicit form `u/(1+dt*lambda)`.  Zero where no
         !! lateral perimeter is blocked (all-wet / flat-bottom).
      type(scratch_3d_buffer_t) :: lambda_side_v
         !! Per-layer side-drag Rayleigh rate (1/s) at north faces,
         !! shape (nx, ny+1, nz).
   contains
      procedure, non_overridable :: init => ocean_bdrag_init
      procedure, non_overridable :: destroy => ocean_bdrag_destroy
      procedure, non_overridable :: enter_data => ocean_bdrag_enter_data
      procedure, non_overridable :: exit_data => ocean_bdrag_exit_data
      procedure, non_overridable :: bytes => ocean_bottom_drag_bytes
   end type ocean_bottom_drag_t

contains

   subroutine ocean_bdrag_init(this, grid, nz_ml)
      class(ocean_bottom_drag_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = 1
      if (present(nz_ml)) nz = nz_ml

      call this%du_drag%init(nx + 1, ny, nz, "ocean_bdrag_du_drag")
      call this%dv_drag%init(nx, ny + 1, nz, "ocean_bdrag_dv_drag")
      allocate (this%lambda_bot_u(nx + 1, ny), source=0.0_wp)
      allocate (this%lambda_bot_v(nx, ny + 1), source=0.0_wp)
      ! `lambda_side_u/v` exist only with `channel_drag` (set after `init`): allocated and
      ! mapped by `enter_data`, never otherwise (compute and apply skip without them).
      this%fp_nx = nx
      this%fp_ny = ny
      this%fp_nz = nz
      this%is_init = .true.
   end subroutine ocean_bdrag_init

   subroutine ocean_bdrag_destroy(this)
      class(ocean_bottom_drag_t), intent(inout) :: this
      this%is_init = .false.
      call this%du_drag%destroy()
      call this%dv_drag%destroy()
      if (allocated(this%lambda_bot_u)) deallocate (this%lambda_bot_u)
      if (allocated(this%lambda_bot_v)) deallocate (this%lambda_bot_v)
      call this%lambda_side_u%destroy()
      call this%lambda_side_v%destroy()
   end subroutine ocean_bdrag_destroy

   subroutine ocean_bdrag_enter_data(this)
      class(ocean_bottom_drag_t), intent(inout) :: this
      select type (this)
      type is (ocean_bottom_drag_t)
         call ocean_bdrag_enter_data_impl(this)
      end select
   end subroutine ocean_bdrag_enter_data

   subroutine ocean_bdrag_enter_data_impl(this)
      type(ocean_bottom_drag_t), intent(inout) :: this
      call scratch_3d_buffer_enter_data_impl(this%du_drag)
      call scratch_3d_buffer_enter_data_impl(this%dv_drag)
      !$omp target enter data map(to: this%lambda_bot_u, this%lambda_bot_v)
      if (this%channel_drag .and. .not. allocated(this%lambda_side_u%data)) then
         call this%lambda_side_u%init(this%fp_nx + 1, this%fp_ny, this%fp_nz, "ocean_bdrag_lambda_side_u")
         call this%lambda_side_v%init(this%fp_nx, this%fp_ny + 1, this%fp_nz, "ocean_bdrag_lambda_side_v")
      end if
      call scratch_3d_buffer_enter_data_impl(this%lambda_side_u)
      call scratch_3d_buffer_enter_data_impl(this%lambda_side_v)
   end subroutine ocean_bdrag_enter_data_impl

   subroutine ocean_bdrag_exit_data(this)
      class(ocean_bottom_drag_t), intent(inout) :: this
      select type (this)
      type is (ocean_bottom_drag_t)
         call ocean_bdrag_exit_data_impl(this)
      end select
   end subroutine ocean_bdrag_exit_data

   subroutine ocean_bdrag_exit_data_impl(this)
      type(ocean_bottom_drag_t), intent(inout) :: this
      call scratch_3d_buffer_exit_data_impl(this%du_drag)
      call scratch_3d_buffer_exit_data_impl(this%dv_drag)
      !$omp target exit data map(delete: this%lambda_bot_u, this%lambda_bot_v)
      call scratch_3d_buffer_exit_data_impl(this%lambda_side_u)
      call scratch_3d_buffer_exit_data_impl(this%lambda_side_v)
   end subroutine ocean_bdrag_exit_data_impl

   pure subroutine ocean_bottom_drag_compute_tendencies(grid, this, ms, dt)
      !! Fill `du_drag`/`dv_drag` with the bottom-layer drag acceleration on each face's first LIVE
      !! layer `k_bot_u/v` (`≡ 1` off `z_fixed`); other layers get zero in bed-only mode (default).
      !! With `hbbl > 0` the stress is spread over the bottom-most `hbbl` metres.
      !!
      !! `implicit=.true.` makes the drag backward-Euler in the dragged velocity (`u^{n+1} =
      !! u/(1+dt·λ)`, formed as the tendency `-λ·u/(1+dt·λ)`), unconditionally stable for any `h`;
      !! the explicit form needs `λ·dt ≤ 1`.
      !!
      !! Wall faces (i=1, i=nx+1 for u; j=1, j=ny+1 for v) get zero tendency.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bottom_drag_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: dt
         !! Outer-step length (s); only read when `this%implicit`.

      integer :: nx, ny, nz
      real(wp) :: r, c_d, h_floor, dt_imp
      real(wp) :: hbbl, bg_vel, bbl_min
      logical :: implicit_drag, fold

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      r = this%r_linear
      c_d = this%c_drag
      h_floor = this%h_min
      hbbl = this%hbbl
      bg_vel = this%drag_bg_vel
      bbl_min = this%bbl_thick_min
      if (bbl_min <= 0.0_wp) bbl_min = h_floor
      implicit_drag = this%implicit
      dt_imp = merge(dt, 0.0_wp, implicit_drag)  ! 0 ⇒ explicit (bit-identical)
      fold = this%implicit_fold

      call bd_bed_rate_impl(nx, ny, nz, this%variant, fold, r, c_d, h_floor, this%zlevel_faces, &
                            ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer, ms%wet_mask, &
                            ms%k_bot_u, ms%k_bot_v, this%du_drag%data, this%dv_drag%data, &
                            this%lambda_bot_u, this%lambda_bot_v)

      ! ---- HBBL-distributed branch (MOM6 LINEAR_DRAG / BBL_THICK_MIN) ----
      if (hbbl > 0.0_wp) then
         call compute_distributed_drag(this%du_drag%data, this%dv_drag%data, &
                                       ms%u_face_x_layer, ms%v_face_y_layer, &
                                       ms%h_layer, ms%wet_mask, ms%k_bot_u, ms%k_bot_v, &
                                       this%variant, r, c_d, hbbl, bg_vel, bbl_min, &
                                       this%bed_factor, dt_imp, this%zlevel_faces, &
                                       size(ms%u_face_x_layer, 1), size(ms%u_face_x_layer, 2), &
                                       size(ms%v_face_y_layer, 1), size(ms%v_face_y_layer, 2), &
                                       nx, ny, nz)
         return
      end if

      call bd_bed_drag_impl(nx, ny, nz, this%variant, r, c_d, h_floor, dt_imp, this%zlevel_faces, &
                            ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer, ms%wet_mask, &
                            ms%k_bot_u, ms%k_bot_v, this%du_drag%data, this%dv_drag%data)
   end subroutine ocean_bottom_drag_compute_tendencies

   pure subroutine bd_bed_rate_impl(nx, ny, nz, variant, fold, r, c_d, h_floor, zlevel_faces, h_layer, &
                                    u_face_x_layer, v_face_y_layer, wet_mask, k_bot_u, k_bot_v, du_drag, &
                                    dv_drag, lambda_bot_u, lambda_bot_v)
      !! Zeroing and implicit-fold bed rates of `ocean_bottom_drag_compute_tendencies`.
      !! Flat explicit-shape impl: ifx re-maps a derived-type parent on every launch.
      integer, intent(in) :: nx, ny, nz, variant
      logical, intent(in) :: fold, zlevel_faces
      real(wp), intent(in) :: r, c_d, h_floor
      real(wp), intent(in) :: h_layer(nx, ny, nz), u_face_x_layer(nx + 1, ny, nz)
      real(wp), intent(in) :: v_face_y_layer(nx, ny + 1, nz), wet_mask(nx, ny)
      integer, intent(in) :: k_bot_u(nx + 1, ny), k_bot_v(nx, ny + 1)
      real(wp), intent(inout) :: du_drag(nx + 1, ny, nz), dv_drag(nx, ny + 1, nz)
      real(wp), intent(inout) :: lambda_bot_u(nx + 1, ny), lambda_bot_v(nx, ny + 1)
      integer :: i, j, k, kb, kb_live
      real(wp) :: u_bot, v_bot, h_face, u_at_v, v_at_u, speed_at_u, speed_at_v

      ! ---- Zero every level first; only k = k_bot will get filled ----
      do concurrent(k=1:nz, j=1:ny, i=1:nx + 1)
         du_drag(i, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, j=1:ny + 1, i=1:nx)
         dv_drag(i, j, k) = 0.0_wp
      end do
      ! Always re-zero the implicit-fold bed-rate fields so a face that
      ! left the wet stencil between steps doesn't carry a stale rate.
      do concurrent(j=1:ny, i=1:nx + 1)
         lambda_bot_u(i, j) = 0.0_wp
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         lambda_bot_v(i, j) = 0.0_wp
      end do

      ! ---- Bed-only implicit-fold rate fields (k = k_bot) ----
      ! λ is the Rayleigh RATE the vdiff diagonal consumes (`+dt·λ`): r (linear) or c_d·|U_bbl|/h_kb
      ! (quadratic, |U| frozen at uⁿ), read on the face's first LIVE layer `kb = k_bot_u/v`, the
      ! SAME row `diffuse_velocity_columns_impl` adds it to.  Filled from the SAME stencil that
      ! forms du_drag so there is one drag algebra.  Configure forbids hbbl>0 + fold, so the
      ! bed-only 2D field suffices.  Zero where the face touches land (mask).
      if (fold) then
         if (variant == BDRAG_LINEAR .and. r > 0.0_wp) then
            do concurrent(j=1:ny, i=2:nx)
               lambda_bot_u(i, j) = min(wet_mask(i - 1, j), wet_mask(i, j))*r
            end do
            do concurrent(j=2:ny, i=1:nx)
               lambda_bot_v(i, j) = min(wet_mask(i, j - 1), wet_mask(i, j))*r
            end do
         else if (variant == BDRAG_QUADRATIC .and. c_d > 0.0_wp) then
            ! The static `kb = k_bot_u/v` (filled at configure from the η=0 target) can be a vanished
            ! z_fixed bed filler once a free-surface drawdown eats the nominal bed sliver, and then
            ! `u_bot`/`v_bot` read there are ~0 and so is the fold rate `lambda_bot` (no drag).
            ! `kb_live` is the first k >= kb whose face thickness is LIVE by the shared
            ! `rdb_blf_is_live` criterion (`rdb_bed_live_face.inc`), the SAME search
            ! `diffuse_velocity_columns_impl` runs to place its bed-BC row, so the rate lands on the row
            ! the solver glues the drag to.  Falls back to `kb` when every row at/above it is vanished;
            ! `kb_live = kb` => bit-identical.
            do concurrent(j=1:ny, i=2:nx) local(kb, kb_live, k, u_bot, v_at_u, h_face, speed_at_u)
               kb = k_bot_u(i, j)
               kb_live = kb
               do k = kb, nz
                  if (rdb_blf_is_live(h_layer(i - 1, j, k), h_layer(i, j, k), zlevel_faces)) then
                     kb_live = k
                     exit
                  end if
               end do
               u_bot = u_face_x_layer(i, j, kb_live)
               v_at_u = 0.25_wp*( &
                        v_face_y_layer(i - 1, j, kb_live) + v_face_y_layer(i, j, kb_live) + &
                        v_face_y_layer(i - 1, j + 1, kb_live) + v_face_y_layer(i, j + 1, kb_live))
               h_face = max(0.5_wp*(h_layer(i - 1, j, kb_live) + h_layer(i, j, kb_live)), h_floor)
               speed_at_u = sqrt(u_bot*u_bot + v_at_u*v_at_u)
               lambda_bot_u(i, j) = min(wet_mask(i - 1, j), wet_mask(i, j))* &
                                    c_d*speed_at_u/h_face
            end do
            do concurrent(j=2:ny, i=1:nx) local(kb, kb_live, k, v_bot, u_at_v, h_face, speed_at_v)
               kb = k_bot_v(i, j)
               kb_live = kb
               do k = kb, nz
                  if (rdb_blf_is_live(h_layer(i, j - 1, k), h_layer(i, j, k), zlevel_faces)) then
                     kb_live = k
                     exit
                  end if
               end do
               v_bot = v_face_y_layer(i, j, kb_live)
               u_at_v = 0.25_wp*( &
                        u_face_x_layer(i, j - 1, kb_live) + u_face_x_layer(i + 1, j - 1, kb_live) + &
                        u_face_x_layer(i, j, kb_live) + u_face_x_layer(i + 1, j, kb_live))
               h_face = max(0.5_wp*(h_layer(i, j - 1, kb_live) + h_layer(i, j, kb_live)), h_floor)
               speed_at_v = sqrt(v_bot*v_bot + u_at_v*u_at_v)
               lambda_bot_v(i, j) = min(wet_mask(i, j - 1), wet_mask(i, j))* &
                                    c_d*speed_at_v/h_face
            end do
         end if
      end if
   end subroutine bd_bed_rate_impl

   pure subroutine bd_bed_drag_impl(nx, ny, nz, variant, r, c_d, h_floor, dt_imp, zlevel_faces, h_layer, &
                                    u_face_x_layer, v_face_y_layer, wet_mask, k_bot_u, k_bot_v, du_drag, &
                                    dv_drag)
      !! Bed-only linear / quadratic drag tendency of `ocean_bottom_drag_compute_tendencies`.
      !! Flat explicit-shape impl: ifx re-maps a derived-type parent on every launch.
      integer, intent(in) :: nx, ny, nz, variant
      logical, intent(in) :: zlevel_faces
      real(wp), intent(in) :: r, c_d, h_floor, dt_imp
      real(wp), intent(in) :: h_layer(nx, ny, nz), u_face_x_layer(nx + 1, ny, nz)
      real(wp), intent(in) :: v_face_y_layer(nx, ny + 1, nz), wet_mask(nx, ny)
      integer, intent(in) :: k_bot_u(nx + 1, ny), k_bot_v(nx, ny + 1)
      real(wp), intent(inout) :: du_drag(nx + 1, ny, nz), dv_drag(nx, ny + 1, nz)
      integer :: i, j, k, kb, kb_live
      real(wp) :: u_bot, v_bot, h_face, u_at_v, v_at_u, speed_at_u, speed_at_v

      ! Face wet-mask: drag only fires at faces between two ocean cells.
      ! `min(wet_left, wet_right)` zeros the tendency at any face that
      ! touches land.  All-1.0 mask (analytical tests) is a no-op.

      ! ---- Linear branch ----
      ! Implicit (dt_imp>0): u^{n+1}=u/(1+dt·r) via tendency -r·u/(1+dt·r).  Write/read at
      ! `kb_live` (see the quadratic-fold block above).  This explicit tendency feeds `F_slow`
      ! unconditionally (even under `bbl_glue`, which replaces only the IMPLICIT fold), so it needs
      ! the live-row fix independent of `fold`.
      if (variant == BDRAG_LINEAR .and. r > 0.0_wp) then
         do concurrent(j=1:ny, i=2:nx) local(kb, kb_live, k, u_bot)
            kb = k_bot_u(i, j)
            kb_live = kb
            do k = kb, nz
               if (rdb_blf_is_live(h_layer(i - 1, j, k), h_layer(i, j, k), zlevel_faces)) then
                  kb_live = k
                  exit
               end if
            end do
            u_bot = u_face_x_layer(i, j, kb_live)
            du_drag(i, j, kb_live) = &
               min(wet_mask(i - 1, j), wet_mask(i, j))*(-r*u_bot/(1.0_wp + dt_imp*r))
         end do
         do concurrent(j=2:ny, i=1:nx) local(kb, kb_live, k, v_bot)
            kb = k_bot_v(i, j)
            kb_live = kb
            do k = kb, nz
               if (rdb_blf_is_live(h_layer(i, j - 1, k), h_layer(i, j, k), zlevel_faces)) then
                  kb_live = k
                  exit
               end if
            end do
            v_bot = v_face_y_layer(i, j, kb_live)
            dv_drag(i, j, kb_live) = &
               min(wet_mask(i, j - 1), wet_mask(i, j))*(-r*v_bot/(1.0_wp + dt_imp*r))
         end do
         return
      end if

      ! ---- Quadratic branch ----
      ! Same `kb_live` fix as the linear branch: the always-on explicit path feeding `F_slow`.
      if (variant == BDRAG_QUADRATIC .and. c_d > 0.0_wp) then
         ! du/dt = -C_d * |U| * u / h_bot, where |U| = sqrt(u^2 + v^2)
         ! evaluated at the same face.  For u-faces we average v from
         ! the four surrounding v-faces (standard C-grid stencil); for
         ! v-faces we average u from the four surrounding u-faces.
         do concurrent(j=1:ny, i=2:nx) &
            local(kb, kb_live, k, u_bot, v_at_u, h_face, speed_at_u)
            kb = k_bot_u(i, j)
            kb_live = kb
            do k = kb, nz
               if (rdb_blf_is_live(h_layer(i - 1, j, k), h_layer(i, j, k), zlevel_faces)) then
                  kb_live = k
                  exit
               end if
            end do
            u_bot = u_face_x_layer(i, j, kb_live)
            v_at_u = 0.25_wp*( &
                     v_face_y_layer(i - 1, j, kb_live) + v_face_y_layer(i, j, kb_live) + &
                     v_face_y_layer(i - 1, j + 1, kb_live) + v_face_y_layer(i, j + 1, kb_live))
            h_face = 0.5_wp*(h_layer(i - 1, j, kb_live) + h_layer(i, j, kb_live))
            h_face = max(h_face, h_floor)
            speed_at_u = sqrt(u_bot*u_bot + v_at_u*v_at_u)
            ! Implicit: denom h_face → h_face + dt·c_d·|U| ⇒ u/(1+dt·c_d·|U|/h).
            du_drag(i, j, kb_live) = &
               min(wet_mask(i - 1, j), wet_mask(i, j))* &
               (-c_d*speed_at_u*u_bot/(h_face + dt_imp*c_d*speed_at_u))
         end do
         do concurrent(j=2:ny, i=1:nx) &
            local(kb, kb_live, k, v_bot, u_at_v, h_face, speed_at_v)
            kb = k_bot_v(i, j)
            kb_live = kb
            do k = kb, nz
               if (rdb_blf_is_live(h_layer(i, j - 1, k), h_layer(i, j, k), zlevel_faces)) then
                  kb_live = k
                  exit
               end if
            end do
            v_bot = v_face_y_layer(i, j, kb_live)
            u_at_v = 0.25_wp*( &
                     u_face_x_layer(i, j - 1, kb_live) + u_face_x_layer(i + 1, j - 1, kb_live) + &
                     u_face_x_layer(i, j, kb_live) + u_face_x_layer(i + 1, j, kb_live))
            h_face = 0.5_wp*(h_layer(i, j - 1, kb_live) + h_layer(i, j, kb_live))
            h_face = max(h_face, h_floor)
            speed_at_v = sqrt(v_bot*v_bot + u_at_v*u_at_v)
            dv_drag(i, j, kb_live) = &
               min(wet_mask(i, j - 1), wet_mask(i, j))* &
               (-c_d*speed_at_v*v_bot/(h_face + dt_imp*c_d*speed_at_v))
         end do
      end if
   end subroutine bd_bed_drag_impl

   pure subroutine compute_distributed_drag(du_drag, dv_drag, u_face, v_face, &
                                            h_layer, wet_mask, k_bot_u, k_bot_v, &
                                            variant, r, c_d, hbbl, bg_vel, bbl_min, &
                                            bed_factor, dt_imp, zlevel_faces, &
                                            nx_u, ny_u, nx_v, ny_v, nx, ny, nz)
      !! HBBL-distributed bottom drag (MOM6 LINEAR_DRAG and quadratic-with-HBBL): the stress is
      !! spread over the bottom `hbbl` metres, not dumped into the bed-most layer. Linear
      !! (`BDRAG_LINEAR`): `du_k/dt = -r·u_k·(h_in_bbl_k/h_face_k)·f_k`. Quadratic
      !! (`BDRAG_QUADRATIC`): `U_bbl = Σ_k u_k·h_in_bbl_k / max(Σ_k h_in_bbl_k, bbl_min)`, `|U_eff|
      !! = max(bg_vel, |U_bbl|)`, and `du_k/dt = -c_d·|U_eff|·u_k·(h_in_bbl_k/h_face_k)·f_k /
      !! max(h_in_bbl_total, bbl_min)`. `f_k = bed_factor` at the bed layer, else 1. The band walk
      !! starts at `kb_live`, the first LIVE layer at or above the static bed `kb = k_bot_u/v`: a
      !! free-surface drawdown can vanish the bed sliver, and exiting there would zero the whole
      !! band. `kb_live` uses the `rdb_blf_is_live` criterion (`rdb_bed_live_face.inc`), falling
      !! back to `kb`. Flat-impl: explicit-shape dummies, no derived-type derefs in device kernels.
      integer, intent(in) :: nx_u, ny_u, nx_v, ny_v, nx, ny, nz, variant
      real(wp), intent(in) :: r, c_d, hbbl, bg_vel, bbl_min, bed_factor
      real(wp), intent(in) :: dt_imp
         !! Implicit timestep: dt for backward-Euler drag, 0 for explicit.
      logical, intent(in) :: zlevel_faces
         !! `[vcoord] zfixed_closed_faces`; feeds the shared `rdb_blf_is_live` `kb_live` search.
      real(wp), intent(in)    :: u_face(nx_u, ny_u, nz), v_face(nx_v, ny_v, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(in)    :: wet_mask(nx, ny)
      integer, intent(in)     :: k_bot_u(nx_u, ny_u), k_bot_v(nx_v, ny_v)
         !! `ms%k_bot_u/v` — first live layer of the face, counting up.
      real(wp), intent(inout) :: du_drag(nx_u, ny_u, nz), dv_drag(nx_v, ny_v, nz)

      integer :: i, j, k, kb, kb_live
      real(wp) :: cumul_h, h_face_k, h_in_bbl, mask_face, f_k
      real(wp) :: h_in_bbl_total, u_bbl_int, v_bbl_int, u_bbl, v_bbl
      real(wp) :: u_at_v, v_at_u, abs_U_eff, h_eff_denom

      ! Linear: per-layer independent — single pass walks k=kb_live upward,
      ! accumulating BBL thickness and applying the per-layer drag.
      ! Bed layer (k=kb_live) scaled by `bed_factor`; layers above unchanged.
      if (variant == BDRAG_LINEAR .and. r > 0.0_wp) then
         do concurrent(j=1:ny, i=2:nx) &
            local(k, kb, kb_live, cumul_h, h_face_k, h_in_bbl, mask_face, f_k)
            mask_face = min(wet_mask(i - 1, j), wet_mask(i, j))
            kb = k_bot_u(i, j)
            kb_live = kb
            do k = kb, nz
               if (rdb_blf_is_live(h_layer(i - 1, j, k), h_layer(i, j, k), zlevel_faces)) then
                  kb_live = k
                  exit
               end if
            end do
            cumul_h = 0.0_wp
            do k = kb_live, nz
               if (cumul_h >= hbbl) exit
               h_face_k = 0.5_wp*(h_layer(i - 1, j, k) + h_layer(i, j, k))
               if (h_face_k > 0.0_wp) then
                  h_in_bbl = max(0.0_wp, min(h_face_k, hbbl - cumul_h))
                  if (k == kb_live) then
                     f_k = bed_factor
                  else
                     f_k = 1.0_wp
                  end if
                  du_drag(i, j, k) = mask_face*(-r*u_face(i, j, k)*h_in_bbl/h_face_k)*f_k &
                                     /(1.0_wp + dt_imp*r*(h_in_bbl/h_face_k)*f_k)
                  cumul_h = cumul_h + h_face_k
               else
                  exit
               end if
            end do
         end do
         do concurrent(j=2:ny, i=1:nx) &
            local(k, kb, kb_live, cumul_h, h_face_k, h_in_bbl, mask_face, f_k)
            mask_face = min(wet_mask(i, j - 1), wet_mask(i, j))
            kb = k_bot_v(i, j)
            kb_live = kb
            do k = kb, nz
               if (rdb_blf_is_live(h_layer(i, j - 1, k), h_layer(i, j, k), zlevel_faces)) then
                  kb_live = k
                  exit
               end if
            end do
            cumul_h = 0.0_wp
            do k = kb_live, nz
               if (cumul_h >= hbbl) exit
               h_face_k = 0.5_wp*(h_layer(i, j - 1, k) + h_layer(i, j, k))
               if (h_face_k > 0.0_wp) then
                  h_in_bbl = max(0.0_wp, min(h_face_k, hbbl - cumul_h))
                  if (k == kb_live) then
                     f_k = bed_factor
                  else
                     f_k = 1.0_wp
                  end if
                  dv_drag(i, j, k) = mask_face*(-r*v_face(i, j, k)*h_in_bbl/h_face_k)*f_k &
                                     /(1.0_wp + dt_imp*r*(h_in_bbl/h_face_k)*f_k)
                  cumul_h = cumul_h + h_face_k
               else
                  exit
               end if
            end do
         end do
         return
      end if

      ! Quadratic with HBBL: need U_bbl, then apply.  Two-pass per
      ! face encoded as one DC with a sequential inner k-loop that
      ! does both passes (sum then write).
      if (variant == BDRAG_QUADRATIC .and. c_d > 0.0_wp) then
         do concurrent(j=2:ny, i=2:nx) &
            local(k, kb, kb_live, cumul_h, h_face_k, h_in_bbl, mask_face, f_k, &
                  h_in_bbl_total, u_bbl_int, v_bbl_int, u_bbl, v_bbl, &
                  v_at_u, abs_U_eff, h_eff_denom)
            mask_face = min(wet_mask(i - 1, j), wet_mask(i, j))
            kb = k_bot_u(i, j)
            kb_live = kb
            do k = kb, nz
               if (rdb_blf_is_live(h_layer(i - 1, j, k), h_layer(i, j, k), zlevel_faces)) then
                  kb_live = k
                  exit
               end if
            end do
            ! Pass 1: integrate u_face * h_in_bbl over the BBL band.
            cumul_h = 0.0_wp
            u_bbl_int = 0.0_wp
            v_bbl_int = 0.0_wp
            h_in_bbl_total = 0.0_wp
            do k = kb_live, nz
               if (cumul_h >= hbbl) exit
               h_face_k = 0.5_wp*(h_layer(i - 1, j, k) + h_layer(i, j, k))
               if (h_face_k <= 0.0_wp) exit
               h_in_bbl = max(0.0_wp, min(h_face_k, hbbl - cumul_h))
               u_bbl_int = u_bbl_int + u_face(i, j, k)*h_in_bbl
               v_at_u = 0.25_wp*( &
                        v_face(i - 1, j, k) + v_face(i, j, k) + &
                        v_face(i - 1, j + 1, k) + v_face(i, j + 1, k))
               v_bbl_int = v_bbl_int + v_at_u*h_in_bbl
               h_in_bbl_total = h_in_bbl_total + h_in_bbl
               cumul_h = cumul_h + h_face_k
            end do
            h_eff_denom = max(h_in_bbl_total, bbl_min)
            u_bbl = u_bbl_int/h_eff_denom
            v_bbl = v_bbl_int/h_eff_denom
            abs_U_eff = max(bg_vel, sqrt(u_bbl*u_bbl + v_bbl*v_bbl))
            ! Pass 2: apply stress per-layer.  Bed layer (k=kb_live) scaled
            ! by `bed_factor`; layers above unchanged.
            cumul_h = 0.0_wp
            do k = kb_live, nz
               if (cumul_h >= hbbl) exit
               h_face_k = 0.5_wp*(h_layer(i - 1, j, k) + h_layer(i, j, k))
               if (h_face_k <= 0.0_wp) exit
               h_in_bbl = max(0.0_wp, min(h_face_k, hbbl - cumul_h))
               if (k == kb_live) then
                  f_k = bed_factor
               else
                  f_k = 1.0_wp
               end if
               du_drag(i, j, k) = mask_face*( &
                                  -c_d*abs_U_eff*u_face(i, j, k)* &
                                  (h_in_bbl/h_face_k)/h_eff_denom)*f_k &
                                  /(1.0_wp + dt_imp*c_d*abs_U_eff*(h_in_bbl/h_face_k)/h_eff_denom*f_k)
               cumul_h = cumul_h + h_face_k
            end do
         end do
         do concurrent(j=2:ny, i=2:nx) &
            local(k, kb, kb_live, cumul_h, h_face_k, h_in_bbl, mask_face, f_k, &
                  h_in_bbl_total, u_bbl_int, v_bbl_int, u_bbl, v_bbl, &
                  u_at_v, abs_U_eff, h_eff_denom)
            mask_face = min(wet_mask(i, j - 1), wet_mask(i, j))
            kb = k_bot_v(i, j)
            kb_live = kb
            do k = kb, nz
               if (rdb_blf_is_live(h_layer(i, j - 1, k), h_layer(i, j, k), zlevel_faces)) then
                  kb_live = k
                  exit
               end if
            end do
            cumul_h = 0.0_wp
            u_bbl_int = 0.0_wp
            v_bbl_int = 0.0_wp
            h_in_bbl_total = 0.0_wp
            do k = kb_live, nz
               if (cumul_h >= hbbl) exit
               h_face_k = 0.5_wp*(h_layer(i, j - 1, k) + h_layer(i, j, k))
               if (h_face_k <= 0.0_wp) exit
               h_in_bbl = max(0.0_wp, min(h_face_k, hbbl - cumul_h))
               v_bbl_int = v_bbl_int + v_face(i, j, k)*h_in_bbl
               u_at_v = 0.25_wp*( &
                        u_face(i, j - 1, k) + u_face(i + 1, j - 1, k) + &
                        u_face(i, j, k) + u_face(i + 1, j, k))
               u_bbl_int = u_bbl_int + u_at_v*h_in_bbl
               h_in_bbl_total = h_in_bbl_total + h_in_bbl
               cumul_h = cumul_h + h_face_k
            end do
            h_eff_denom = max(h_in_bbl_total, bbl_min)
            u_bbl = u_bbl_int/h_eff_denom
            v_bbl = v_bbl_int/h_eff_denom
            abs_U_eff = max(bg_vel, sqrt(u_bbl*u_bbl + v_bbl*v_bbl))
            cumul_h = 0.0_wp
            do k = kb_live, nz
               if (cumul_h >= hbbl) exit
               h_face_k = 0.5_wp*(h_layer(i, j - 1, k) + h_layer(i, j, k))
               if (h_face_k <= 0.0_wp) exit
               h_in_bbl = max(0.0_wp, min(h_face_k, hbbl - cumul_h))
               if (k == kb_live) then
                  f_k = bed_factor
               else
                  f_k = 1.0_wp
               end if
               dv_drag(i, j, k) = mask_face*( &
                                  -c_d*abs_U_eff*v_face(i, j, k)* &
                                  (h_in_bbl/h_face_k)/h_eff_denom)*f_k &
                                  /(1.0_wp + dt_imp*c_d*abs_U_eff*(h_in_bbl/h_face_k)/h_eff_denom*f_k)
               cumul_h = cumul_h + h_face_k
            end do
         end do
      end if
   end subroutine compute_distributed_drag

   subroutine ocean_bottom_drag_apply_tendencies(this, ms, dt, no_wait)
      !! `no_wait` (optional, default .false.): when .true. the apply DC
      !! loops run on OpenACC queue 1 and the routine returns WITHOUT
      !! syncing, so the batched velocity-apply chain in `run_stage_split`
      !! `!$acc wait(1)`s ONCE.  Default ⇒ blocking (safe for the unsplit
      !! `run_stage`).  Not `pure` because of the async/wait directives.
      type(ocean_bottom_drag_t), intent(in) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      logical, intent(in), optional :: no_wait
      integer :: nx_face, ny_uface, nx_vface, ny_face, nz
      logical :: lwait

      lwait = .true.
      if (present(no_wait)) lwait = .not. no_wait

      nx_face = size(ms%u_face_x_layer, 1)
      ny_uface = size(ms%u_face_x_layer, 2)
      nx_vface = size(ms%v_face_y_layer, 1)
      ny_face = size(ms%v_face_y_layer, 2)
      nz = ms%nz_ml

      call bd_apply_impl(nx_face, ny_uface, nx_vface, ny_face, nz, dt, this%du_drag%data, &
                         this%dv_drag%data, ms%u_face_x_layer, ms%v_face_y_layer)
      if (lwait) then
         ! [acc->omp] dropped CUDA-graph wrapper: wait (1)
      end if
   end subroutine ocean_bottom_drag_apply_tendencies

   subroutine bd_apply_impl(nx_face, ny_uface, nx_vface, ny_face, nz, dt, du_drag, dv_drag, &
                            u_face_x_layer, v_face_y_layer)
      !! Explicit tendency apply of `ocean_bottom_drag_apply_tendencies` (async queue 1, no wait).
      !! Flat explicit-shape impl: ifx re-maps a derived-type parent on every launch.
      integer, intent(in) :: nx_face, ny_uface, nx_vface, ny_face, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: du_drag(nx_face, ny_uface, nz), dv_drag(nx_vface, ny_face, nz)
      real(wp), intent(inout) :: u_face_x_layer(nx_face, ny_uface, nz)
      real(wp), intent(inout) :: v_face_y_layer(nx_vface, ny_face, nz)
      integer :: i, j, k

      ! [acc->omp] dropped CUDA-graph wrapper: kernels async(1)
      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_face)
         u_face_x_layer(i, j, k) = u_face_x_layer(i, j, k) + &
                                   dt*du_drag(i, j, k)
      end do
      do concurrent(k=1:nz, j=1:ny_face, i=1:nx_vface)
         v_face_y_layer(i, j, k) = v_face_y_layer(i, j, k) + &
                                   dt*dv_drag(i, j, k)
      end do
      ! [acc->omp] dropped CUDA-graph wrapper: end kernels
   end subroutine bd_apply_impl

   ! =================================================================
   ! Channel (side-wall) drag — per-layer lateral Rayleigh drag
   ! =================================================================

   pure subroutine ocean_channel_drag_compute_tendencies(grid, metrics, this, ms)
      !! Per-layer lateral side-wall (channel) Rayleigh RATE (`lambda_side_u/v`, 1/s) for every
      !! velocity face whose cross-stream perimeter is partly blocked by land or a vanished
      !! neighbour layer. It fires at EVERY layer that intersects the obstruction, not just the bed.
      !! `f_blocked` is the blocked perimeter fraction over the two flanking `wet_q` corners (each
      !! 0.5; a corner also counts as blocked when its cross-stream min `h_layer < SIDE_H_VANISH`).
      !! `lambda = cdrag_side·|U_face|·f_blocked/max(W, eps)`, `W` the cross-stream face length.
      !! All-wet or flat gives `lambda ≡ 0`; `channel_drag=.false.` or `cdrag_side=0` gives zero.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_bottom_drag_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms

      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      ! Off (the default): no rates exist and the apply is skipped (`u/(1 + dt·0)` is `u`).
      if (.not. this%channel_drag) return
      call compute_channel_drag_rates(this%lambda_side_u%data, this%lambda_side_v%data, &
                                      ms%u_face_x_layer, ms%v_face_y_layer, &
                                      ms%h_layer, metrics%wet_q, &
                                      metrics%dyCu, metrics%dxCv, &
                                      this%channel_drag, this%cdrag_side, &
                                      size(ms%u_face_x_layer, 1), size(ms%u_face_x_layer, 2), &
                                      size(ms%v_face_y_layer, 1), size(ms%v_face_y_layer, 2), &
                                      nx, ny, nz)
   end subroutine ocean_channel_drag_compute_tendencies

   pure subroutine compute_channel_drag_rates(lambda_u, lambda_v, u_face, v_face, &
                                              h_layer, wet_q, dyCu, dxCv, &
                                              channel_drag, cdrag_side, &
                                              nx_u, ny_u, nx_v, ny_v, nx, ny, nz)
      !! Device kernel for the per-layer side-drag Rayleigh rate.  See
      !! `ocean_channel_drag_compute_tendencies` for the derivation.
      !! `wet_q` is `(nx+1, ny+1)`; `dyCu` is `(nx+1, ny)` (u-face length
      !! normal to the zonal flow); `dxCv` is `(nx, ny+1)`.
      integer, intent(in) :: nx_u, ny_u, nx_v, ny_v, nx, ny, nz
      logical, intent(in) :: channel_drag
      real(wp), intent(in) :: cdrag_side
      real(wp), intent(in) :: u_face(nx_u, ny_u, nz), v_face(nx_v, ny_v, nz)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: wet_q(nx + 1, ny + 1)
      real(wp), intent(in) :: dyCu(nx + 1, ny), dxCv(nx, ny + 1)
      real(wp), intent(out) :: lambda_u(nx_u, ny_u, nz), lambda_v(nx_v, ny_v, nz)

      integer :: i, j, k
      real(wp) :: f_s, f_n, f_blocked, speed, width, v_at_u, u_at_v
      real(wp), parameter :: WIDTH_EPS = 1.0e-20_wp

      ! ---- Zero everywhere first (also the all-disabled short-circuit) ----
      do concurrent(k=1:nz, j=1:ny_u, i=1:nx_u)
         lambda_u(i, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, j=1:ny_v, i=1:nx_v)
         lambda_v(i, j, k) = 0.0_wp
      end do
      if (.not. channel_drag) return
      if (cdrag_side <= 0.0_wp) return

      ! ---- u-faces: blocked by the two flanking corners (i,j),(i,j+1) ----
      ! Cross-stream cells at corner (i,j): T(i-1,j-1),T(i,j-1).
      ! Cross-stream cells at corner (i,j+1): T(i-1,j),T(i,j).
      ! Face range `j=2:ny` keeps the diagonal T reads in bounds: the
      ! south corner reads row `j-1` (>=1) and the north corner reads
      ! row `j` (<=ny); `wet_q(i,j+1)` reaches `j+1<=ny+1`, in bounds.
      ! Row `j=1` is a ghost row with no prognostic velocity, so leaving
      ! its rate at 0 is exact.
      do concurrent(k=1:nz, j=2:ny, i=2:nx) &
         local(f_s, f_n, f_blocked, speed, width, v_at_u)
         ! South corner (i,j): land OR layer vanished in T(i-1,j-1),T(i,j-1).
         f_s = 1.0_wp - wet_q(i, j)
         if (min(h_layer(i - 1, j - 1, k), h_layer(i, j - 1, k)) < SIDE_H_VANISH) then
            f_s = 1.0_wp
         end if
         ! North corner (i,j+1): land OR layer vanished in T(i-1,j),T(i,j).
         f_n = 1.0_wp - wet_q(i, j + 1)
         if (min(h_layer(i - 1, j, k), h_layer(i, j, k)) < SIDE_H_VANISH) then
            f_n = 1.0_wp
         end if
         f_blocked = 0.5_wp*f_s + 0.5_wp*f_n
         v_at_u = 0.25_wp*( &
                  v_face(i - 1, j, k) + v_face(i, j, k) + &
                  v_face(i - 1, j + 1, k) + v_face(i, j + 1, k))
         speed = sqrt(u_face(i, j, k)*u_face(i, j, k) + v_at_u*v_at_u)
         width = max(dyCu(i, j), WIDTH_EPS)
         lambda_u(i, j, k) = cdrag_side*speed*f_blocked/width
      end do

      ! ---- v-faces: blocked by the two flanking corners (i,j),(i+1,j) ----
      ! Cross-stream cells at corner (i,j): T(i-1,j-1),T(i-1,j).
      ! Cross-stream cells at corner (i+1,j): T(i,j-1),T(i,j).
      ! Face range `i=2:nx` keeps the diagonal T reads in bounds: the
      ! west corner reads column `i-1` (>=1) and the east corner reads
      ! column `i` (<=nx); `wet_q(i+1,j)` reaches `i+1<=nx+1`, in bounds.
      ! Column `i=1` is a ghost column with no prognostic velocity.
      do concurrent(k=1:nz, j=2:ny, i=2:nx) &
         local(f_s, f_n, f_blocked, speed, width, u_at_v)
         ! West corner (i,j): land OR layer vanished in T(i-1,j-1),T(i-1,j).
         f_s = 1.0_wp - wet_q(i, j)
         if (min(h_layer(i - 1, j - 1, k), h_layer(i - 1, j, k)) < SIDE_H_VANISH) then
            f_s = 1.0_wp
         end if
         ! East corner (i+1,j): land OR layer vanished in T(i,j-1),T(i,j).
         f_n = 1.0_wp - wet_q(i + 1, j)
         if (min(h_layer(i, j - 1, k), h_layer(i, j, k)) < SIDE_H_VANISH) then
            f_n = 1.0_wp
         end if
         f_blocked = 0.5_wp*f_s + 0.5_wp*f_n
         u_at_v = 0.25_wp*( &
                  u_face(i, j - 1, k) + u_face(i + 1, j - 1, k) + &
                  u_face(i, j, k) + u_face(i + 1, j, k))
         speed = sqrt(v_face(i, j, k)*v_face(i, j, k) + u_at_v*u_at_v)
         width = max(dxCv(i, j), WIDTH_EPS)
         lambda_v(i, j, k) = cdrag_side*speed*f_blocked/width
      end do
   end subroutine compute_channel_drag_rates

   subroutine ocean_channel_drag_apply_tendencies(this, ms, dt, no_wait)
      !! Apply the per-layer side drag IMPLICITLY:
      !!   `u <- u / (1 + dt·lambda_side_u)`,
      !!   `v <- v / (1 + dt·lambda_side_v)`.
      !! The implicit (backward-Euler) form is unconditionally stable on
      !! thin layers where an explicit `u - dt·lambda·u` would overshoot.
      !! `lambda ≡ 0` (default-off / all-wet / flat-bottom) ⇒ division by
      !! `1` ⇒ exact no-op.  `no_wait` semantics mirror
      !! `ocean_bottom_drag_apply_tendencies`.  Not `pure` (async/wait).
      type(ocean_bottom_drag_t), intent(in) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      logical, intent(in), optional :: no_wait
      integer :: nx_face, ny_uface, nx_vface, ny_face, nz
      logical :: lwait

      ! Off (the default): the rates are identically zero, so the apply is the identity.
      if (.not. this%channel_drag) return
      lwait = .true.
      if (present(no_wait)) lwait = .not. no_wait

      nx_face = size(ms%u_face_x_layer, 1)
      ny_uface = size(ms%u_face_x_layer, 2)
      nx_vface = size(ms%v_face_y_layer, 1)
      ny_face = size(ms%v_face_y_layer, 2)
      nz = ms%nz_ml

      call cd_apply_impl(nx_face, ny_uface, nx_vface, ny_face, nz, dt, this%lambda_side_u%data, &
                         this%lambda_side_v%data, ms%u_face_x_layer, ms%v_face_y_layer)
      if (lwait) then
         ! [acc->omp] dropped CUDA-graph wrapper: wait (1)
      end if
   end subroutine ocean_channel_drag_apply_tendencies

   subroutine cd_apply_impl(nx_face, ny_uface, nx_vface, ny_face, nz, dt, lambda_side_u, &
                            lambda_side_v, u_face_x_layer, v_face_y_layer)
      !! Implicit side-drag apply of `ocean_channel_drag_apply_tendencies` (async queue 1, no wait).
      !! Flat explicit-shape impl: ifx re-maps a derived-type parent on every launch.
      integer, intent(in) :: nx_face, ny_uface, nx_vface, ny_face, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: lambda_side_u(nx_face, ny_uface, nz)
      real(wp), intent(in) :: lambda_side_v(nx_vface, ny_face, nz)
      real(wp), intent(inout) :: u_face_x_layer(nx_face, ny_uface, nz)
      real(wp), intent(inout) :: v_face_y_layer(nx_vface, ny_face, nz)
      integer :: i, j, k

      ! [acc->omp] dropped CUDA-graph wrapper: kernels async(1)
      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_face)
         u_face_x_layer(i, j, k) = u_face_x_layer(i, j, k)/ &
                                   (1.0_wp + dt*lambda_side_u(i, j, k))
      end do
      do concurrent(k=1:nz, j=1:ny_face, i=1:nx_vface)
         v_face_y_layer(i, j, k) = v_face_y_layer(i, j, k)/ &
                                   (1.0_wp + dt*lambda_side_v(i, j, k))
      end do
      ! [acc->omp] dropped CUDA-graph wrapper: end kernels
   end subroutine cd_apply_impl

   pure function parse_bdrag_variant(name) result(code)
      !! Translate an input string into a `BDRAG_*` code.  An unrecognised string returns
      !! `BDRAG_INVALID` (fail-loud: the two variants obey different physics).
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("quadratic", "QUADRATIC", "cd", "CD")
         code = BDRAG_QUADRATIC
      case ("linear", "LINEAR", "rayleigh", "RAYLEIGH")
         code = BDRAG_LINEAR
      case default
         code = BDRAG_INVALID
      end select
   end function parse_bdrag_variant

   pure function bdrag_variant_is_implemented(code) result(ok)
      !! `.true.` only for a bottom-drag variant with a real kernel (`BDRAG_LINEAR` /
      !! `BDRAG_QUADRATIC`); `BDRAG_INVALID` returns `.false.`.  The single gate `validate_config`
      !! consumes.
      integer, intent(in) :: code
      logical :: ok
      ok = (code == BDRAG_LINEAR) .or. (code == BDRAG_QUADRATIC)
   end function bdrag_variant_is_implemented

   pure function ocean_bottom_drag_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the bottom drag slot
      !! (0 when unallocated). One arr_bytes term per array — add a
      !! term here when a new allocatable joins the type.
      class(ocean_bottom_drag_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = this%du_drag%bytes() &
               + this%dv_drag%bytes() &
               + arr_bytes(this%lambda_bot_u) &
               + arr_bytes(this%lambda_bot_v) &
               + this%lambda_side_u%bytes() &
               + this%lambda_side_v%bytes()
   end function ocean_bottom_drag_bytes

#include "rdb_vanished_layer.inc"
#include "rdb_bed_live_face.inc"

end module rdb_ocean_bottom_drag
