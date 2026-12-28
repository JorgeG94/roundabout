!! Ocean lateral mixing parameterisation state.
module rdb_ocean_lateral_mix
   !! Flow-aware harmonic / biharmonic viscosity for the ocean dyn-core: per-face `ah_face_*`
   !! (m^2/s) and `nu4_face_*` (m^4/s), recomputed each step from the local flow and read by the
   !! horizontal-viscosity kernel in place of the scalar `nu_h`/`nu_4` (closure `LMIX_NONE` =>
   !! scalar fallback => bit-identical).  The default is Leith, which scales with vorticity
   !! gradient and avoids over-damping coherent eddies.  Leith (1968); Smagorinsky (1963);
   !! Fox-Kemper & Menemenlis (2008); Griffies & Hallberg (2000).
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp, PI, DEG2RAD
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_safe_math, only: safe_pow, safe_sin
   use rdb_scratch_3d, only: scratch_3d_buffer_t, &
                             scratch_3d_buffer_enter_data_impl, &
                             scratch_3d_buffer_exit_data_impl
   implicit none
   private

   public :: ocean_lateral_mix_t
   public :: ocean_lateral_mix_compute_leith
   public :: ocean_lateral_mix_compute_smag
   public :: ocean_lateral_mix_compute_smag_ah
   public :: ocean_lateral_mix_compute_lat_floor
   public :: kh_lat_floor, vel_scale_floor
   public :: ocean_lateral_mix_compute_leith_biharm
   public :: ocean_lateral_mix_compute_vel_scale
   public :: ocean_lateral_mix_compute
   public :: parse_lateral_closure
   public :: lateral_closure_is_implemented
   public :: lateral_closure_conflicts_smag_ah
   public :: leith_biharm_is_inert
   public :: has_biharmonic_backstop
   public :: harmonic_face_visc_active
   public :: LMIX_NONE, LMIX_LEITH, LMIX_SMAGORINSKY, LMIX_BIHARMONIC, LMIX_LEITH_BIHARM
   public :: LMIX_INVALID

   ! Lateral closure tags.
   integer, parameter :: LMIX_INVALID = -1
      !! Sentinel for an unrecognised input string; aborts loudly at
      !! configure rather than silently falling back to background-only.
   integer, parameter :: LMIX_NONE = 0
      !! No flow-aware closure — falls back to the scalar `nu_h` field.
   integer, parameter :: LMIX_LEITH = 1
      !! Leith vorticity-gradient closure (default eddy-resolving).
   integer, parameter :: LMIX_SMAGORINSKY = 2
      !! Smagorinsky strain-rate closure.
   integer, parameter :: LMIX_BIHARMONIC = 3
      !! Constant-coefficient biharmonic.
   integer, parameter :: LMIX_LEITH_BIHARM = 4
      !! Leith-scaled biharmonic (Griffies & Hallberg 2000).

   type :: ocean_lateral_mix_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.  Prefer this to
         !! `allocated(...)` — tracks GPU device attachment too.
      integer  :: closure = LMIX_NONE
         !! Active closure tag.  Default `LMIX_NONE` ⇒ scalar-`nu_h`
         !! behaviour, bit-identical.
      logical  :: no_slip = .false.
         !! Lateral BC at coasts (shared with Coriolis).  `.false.`
         !! (default) = free-slip: corner shear strain `sh_xy` (and the
         !! Leith corner vorticity) is multiplied by `wet_q` so a land
         !! corner adds nothing.  `.true.` = no-slip: factor `2 - wet_q`.
         !! All-wet ⇒ `wet_q≡1` ⇒ bit-identical.
      real(wp) :: c_leith = 1.0_wp
         !! Leith dimensionless coefficient.  Typical 1.0–2.0.
      real(wp) :: c_smag = 0.15_wp
         !! Smagorinsky dimensionless coefficient (fallback).
      real(wp) :: ah_bg = 0.0_wp
         !! Background harmonic viscosity (m^2/s), floored beneath the
         !! closure to avoid zero damping in laminar patches.
      real(wp) :: ah_max = 1.0e4_wp
         !! Upper clip on harmonic viscosity (m^2/s).  Caps Leith spikes
         !! and enforces the viscous-CFL bound (nu·dt/dx² ≤ 0.5).

      real(wp) :: kh_pwr_of_sine = 4.0_wp
         !! Exponent of `|sin φ|` in the `kh_sin_lat` floor.
      real(wp) :: kh_vel_scale_live = 0.0_wp
         !! Live velocity-scale viscosity coefficient (m/s).  When
         !! positive, `A_vel = kh_vel_scale_live · L_grid · |u|`
         !! (`L_grid = sqrt(dxT·dyT)`) is `max`-combined into the
         !! per-face harmonic viscosity every step.  Default 0 ⇒ never
         !! computed ⇒ bit-identical.  State-dependent (evaluated per
         !! step); distinct from the `kh_vel_scale` background-floor knob
         !! set once at configure.  MOM6 `KH_VEL_SCALE` (Kh = U·Δ).

      ! ---- Biharmonic Smagorinsky ----
      logical  :: smag_ah_active = .false.
         !! When true, `compute_smag_ah` fills `nu4_face_x/y` each step
         !! from the local strain rate; the biharmonic kernel reads them
         !! instead of the scalar `nu_4`.  Independent of `closure` —
         !! Smag_KH (Laplacian) and Smag_AH (biharmonic) can both be on.
      logical  :: resoln_scaled_visc = .false.
         !! Hallberg (2013) resolution scaling.  When `.true.` AND the
         !! optional VarMix `res_fn_u/v` face fields are passed, the
         !! dynamic coefficients are multiplied by `Res_fn ∈ [0,1]`
         !! before the clamps (suppressed where the deformation radius
         !! is resolved).  Default `.false.` ⇒ unscaled ⇒ bit-identical.
      real(wp) :: smag_bi_const = 0.06_wp
         !! Nondimensional biharmonic Smagorinsky constant (typical
         !! 0.015–0.06).
      real(wp) :: c_leith_bi = 0.0_wp
         !! Nondimensional biharmonic Leith constant for
         !! `LMIX_LEITH_BIHARM` (Griffies & Hallberg 2000).  Default 0.0
         !! is a no-op; selecting the closure with it 0.0 warns at startup.
      real(wp) :: nu4_bg = 0.0_wp
         !! Floor of `nu4_face_*` (m⁴/s).  Configure sets it to
         !! `max(nu_4_bg, nu_4)`, so a constant `nu_4` still acts here.
      real(wp) :: nu4_max = 1.0e12_wp
         !! Static upper clip on biharmonic viscosity (m⁴/s) applied when
         !! filling `nu4_face_*` — a cheap ceiling on the strain term.
         !! The true stability guard is the per-cell biharmonic-CFL clamp
         !! applied downstream in the biharmonic kernel.

      ! ---- OM3 viscosity floors + Coriolis bound (all default off) ----
      real(wp) :: kh_sin_lat = 0.0_wp
         !! Latitude Laplacian floor amplitude (m²/s); > 0 engages the
         !! `kh_floor_x/y` max-combine into `ah_face_*`.
      real(wp) :: ah_vel_scale = 0.0_wp
         !! Biharmonic velocity-scale floor (m/s): per-face background
         !! `max(nu4_bg, ah_vel_scale·(Δ²)^(3/2))` under Smagorinsky_AH.
      logical  :: bound_coriolis_biharm = .false.
         !! Add the Coriolis term `Δ⁶·f_max·|S|²/(5V²)` to Smagorinsky_AH.
      real(wp) :: bound_coriolis_vel = 6.0_wp
         !! `V` (m/s) of the Coriolis bound.
      real(wp), allocatable :: kh_floor_x(:, :)
         !! Static latitude floor `kh_sin_lat·|sin φ|^p` at u-faces,
         !! `(nx+1, ny)`; allocated only when `kh_sin_lat > 0`.
      real(wp), allocatable :: kh_floor_y(:, :)
         !! Same at v-faces, `(nx, ny+1)`.
      real(wp), allocatable :: f_max_T(:, :)
         !! Largest `|f|` of the four corners of each T cell, `(nx, ny)`;
         !! allocated only when `bound_coriolis_biharm`.

      ! ---- Cached extents ----
      integer :: nx_total = 0
      integer :: ny_total = 0
      integer :: nz_ml = 0

      ! ---- Face-located viscosity coefficients ----
      ! Recomputed every outer step (or per RK2 stage) from the local
      ! flow.  Shape matches u_face_x_layer / v_face_y_layer.
      real(wp), allocatable :: ah_face_x(:, :, :)
         !! Harmonic viscosity at east faces (m^2/s), shape
         !! `(nx+1, ny, nz_ml)`.
      real(wp), allocatable :: ah_face_y(:, :, :)
         !! Harmonic viscosity at north faces (m^2/s), shape
         !! `(nx, ny+1, nz_ml)`.
      real(wp), allocatable :: nu4_face_x(:, :, :)
         !! Biharmonic viscosity at east faces (m⁴/s), shape
         !! `(nx+1, ny, nz_ml)`.  Populated only when
         !! `smag_ah_active = .true.`.
      real(wp), allocatable :: nu4_face_y(:, :, :)
         !! Biharmonic viscosity at north faces (m⁴/s), shape
         !! `(nx, ny+1, nz_ml)`.  Populated only when
         !! `smag_ah_active = .true.`.

      ! ---- Vorticity-gradient scratch (Leith) ----
      ! ζ at corners, computed once per call from the face velocities.
      ! Shape `(nx+1, ny+1, nz_ml)`.
      type(scratch_3d_buffer_t) :: vort_corner
         !! Relative vorticity at C-grid corners.
   contains
      procedure, non_overridable :: init => ocean_lateral_mix_init
      procedure, non_overridable :: build_statics => ocean_lateral_mix_build_statics
      procedure, non_overridable :: destroy => ocean_lateral_mix_destroy
      procedure, non_overridable :: enter_data => ocean_lateral_mix_enter_data
      procedure, non_overridable :: exit_data => ocean_lateral_mix_exit_data
      procedure, non_overridable :: bytes => ocean_lateral_mix_bytes
   end type ocean_lateral_mix_t

contains

   subroutine ocean_lateral_mix_init(this, grid, nz_ml)
      !! Allocate the face viscosity coefficients + corner-vorticity
      !! scratch.  Default `nz_ml = 1` preserves the barotropic-only
      !! constructor; pass `nz_ml = ms%nz_ml` for the multilayer driver.
      class(ocean_lateral_mix_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = 1
      if (present(nz_ml)) nz = nz_ml
      if (nz < 1) nz = 1
      this%nx_total = nx
      this%ny_total = ny
      this%nz_ml = nz

      allocate (this%ah_face_x(nx + 1, ny, nz), source=0.0_wp)
      allocate (this%ah_face_y(nx, ny + 1, nz), source=0.0_wp)
      allocate (this%nu4_face_x(nx + 1, ny, nz), source=0.0_wp)
      allocate (this%nu4_face_y(nx, ny + 1, nz), source=0.0_wp)
      call this%vort_corner%init(nx + 1, ny + 1, nz, "lateral_mix_vort_corner")
      this%is_init = .true.
   end subroutine ocean_lateral_mix_init

   pure elemental function kh_lat_floor(lat_deg, ks, p) result(f)
      !! Latitude Laplacian floor `ks·|sin φ|^p` (m²/s) at latitude
      !! `lat_deg` (degrees).  Shared by the face statics (velocity path)
      !! and the T/corner point statics (stress path).
      real(wp), intent(in) :: lat_deg, ks, p
      real(wp) :: f
      f = ks*safe_pow(abs(safe_sin(lat_deg*DEG2RAD)), p)
   end function kh_lat_floor

   pure elemental function vel_scale_floor(c, dx2, dy2) result(f)
      !! Velocity-scale floor `c·Δ` (m²/s) with the harmonic cell length
      !! `Δ = sqrt(2·dx²·dy²/(dx²+dy²))` from the squared spacings.
      real(wp), intent(in) :: c, dx2, dy2
      real(wp) :: f
      if (dx2 + dy2 > 0.0_wp) then
         f = c*sqrt(2.0_wp*dx2*dy2/(dx2 + dy2))
      else
         f = 0.0_wp   ! degenerate (zero-spacing ghost) cell
      end if
   end function vel_scale_floor

   subroutine ocean_lateral_mix_build_statics(this, geolatBu, f_corner)
      !! Host-side, once at configure and BEFORE `enter_data`: build the
      !! static per-face latitude floor (`kh_sin_lat > 0`) and the per-T-cell
      !! `f_max_T` (`bound_coriolis_biharm`) from the corner latitudes
      !! `geolatBu` (degrees) and the corner Coriolis parameter `f_corner`
      !! (both `(nx+1, ny+1)`).  The floor at a face is evaluated at the
      !! face-centre latitude, the mean of the face's two corner latitudes.
      !! Reads `kh_sin_lat`, `kh_pwr_of_sine` and `bound_coriolis_biharm`
      !! from `this`, so set those first.
      class(ocean_lateral_mix_t), intent(inout) :: this
      real(wp), intent(in) :: geolatBu(:, :)
      real(wp), intent(in) :: f_corner(:, :)
      integer :: i, j, nx, ny
      real(wp) :: lat

      nx = this%nx_total
      ny = this%ny_total
      if (size(geolatBu, 1) < nx + 1 .or. size(geolatBu, 2) < ny + 1 .or. &
          size(f_corner, 1) < nx + 1 .or. size(f_corner, 2) < ny + 1) then
         error stop "ocean_lateral_mix_build_statics: corner arrays smaller than (nx+1, ny+1)"
      end if
      if (this%kh_sin_lat > 0.0_wp) then
         if (.not. allocated(this%kh_floor_x)) allocate (this%kh_floor_x(nx + 1, ny))
         if (.not. allocated(this%kh_floor_y)) allocate (this%kh_floor_y(nx, ny + 1))
         do j = 1, ny
            do i = 1, nx + 1
               lat = 0.5_wp*(geolatBu(i, j) + geolatBu(i, j + 1))
               this%kh_floor_x(i, j) = kh_lat_floor(lat, this%kh_sin_lat, this%kh_pwr_of_sine)
            end do
         end do
         do j = 1, ny + 1
            do i = 1, nx
               lat = 0.5_wp*(geolatBu(i, j) + geolatBu(i + 1, j))
               this%kh_floor_y(i, j) = kh_lat_floor(lat, this%kh_sin_lat, this%kh_pwr_of_sine)
            end do
         end do
      end if
      if (this%bound_coriolis_biharm) then
         if (.not. allocated(this%f_max_T)) allocate (this%f_max_T(nx, ny))
         do j = 1, ny
            do i = 1, nx
               this%f_max_T(i, j) = max(abs(f_corner(i, j)), abs(f_corner(i + 1, j)), &
                                        abs(f_corner(i, j + 1)), abs(f_corner(i + 1, j + 1)))
            end do
         end do
      end if
   end subroutine ocean_lateral_mix_build_statics

   subroutine ocean_lateral_mix_destroy(this)
      class(ocean_lateral_mix_t), intent(inout) :: this
      this%is_init = .false.
      if (allocated(this%ah_face_x)) deallocate (this%ah_face_x)
      if (allocated(this%ah_face_y)) deallocate (this%ah_face_y)
      if (allocated(this%nu4_face_x)) deallocate (this%nu4_face_x)
      if (allocated(this%nu4_face_y)) deallocate (this%nu4_face_y)
      if (allocated(this%kh_floor_x)) deallocate (this%kh_floor_x)
      if (allocated(this%kh_floor_y)) deallocate (this%kh_floor_y)
      if (allocated(this%f_max_T)) deallocate (this%f_max_T)
      call this%vort_corner%destroy()
      this%nx_total = 0
      this%ny_total = 0
      this%nz_ml = 0
   end subroutine ocean_lateral_mix_destroy

   subroutine ocean_lateral_mix_enter_data(this)
      ! No bare `copyin(this)`: mapping the polymorphic dummy's stack
      ! descriptor makes a deep struct mapper on a recycled stack address
      ! that AMD libomptarget rejects (cross-slot overlap).  Slot header +
      ! scalar presence come from the orchestrator's root copyin(state)
      ! (every slot is inline in ocean_state_t).
      class(ocean_lateral_mix_t), intent(inout) :: this
      select type (this)
      type is (ocean_lateral_mix_t)
         call ocean_lateral_mix_enter_data_impl(this)
      end select
   end subroutine ocean_lateral_mix_enter_data

   subroutine ocean_lateral_mix_enter_data_impl(this)
      type(ocean_lateral_mix_t), intent(inout) :: this
      if (.not. this%is_init) return
      !$acc enter data copyin(this%ah_face_x, this%ah_face_y)
      !$acc enter data copyin(this%nu4_face_x, this%nu4_face_y)
      if (allocated(this%kh_floor_x)) then
         !$acc enter data copyin(this%kh_floor_x, this%kh_floor_y)
      end if
      if (allocated(this%f_max_T)) then
         !$acc enter data copyin(this%f_max_T)
      end if
      call scratch_3d_buffer_enter_data_impl(this%vort_corner)
   end subroutine ocean_lateral_mix_enter_data_impl

   subroutine ocean_lateral_mix_exit_data(this)
      class(ocean_lateral_mix_t), intent(inout) :: this
      select type (this)
      type is (ocean_lateral_mix_t)
         call ocean_lateral_mix_exit_data_impl(this)
      end select
   end subroutine ocean_lateral_mix_exit_data

   subroutine ocean_lateral_mix_exit_data_impl(this)
      type(ocean_lateral_mix_t), intent(inout) :: this
      if (.not. this%is_init) return
      call scratch_3d_buffer_exit_data_impl(this%vort_corner)
      if (allocated(this%f_max_T)) then
         !$acc exit data delete(this%f_max_T)
      end if
      if (allocated(this%kh_floor_x)) then
         !$acc exit data delete(this%kh_floor_y, this%kh_floor_x)
      end if
      !$acc exit data delete(this%nu4_face_y, this%nu4_face_x)
      !$acc exit data delete(this%ah_face_y, this%ah_face_x)
   end subroutine ocean_lateral_mix_exit_data_impl

   pure subroutine ocean_lateral_mix_compute_leith(grid, metrics, this, ms, &
                                                   res_fn_u, res_fn_v)
      !! Public only for the unit-test suite; ignore in production code.
      !! Populate `ah_face_x`/`ah_face_y` (m^2/s) with the Leith viscosity
      !!     A_h(face) = max(ah_bg, min(ah_max, (C_L · dx)^3 · |∇ζ|))
      !! where ζ is relative vorticity at C-grid corners (pass 1) and |∇ζ|
      !! the 2D gradient magnitude at each face (pass 2).  Wall faces get
      !! the background viscosity.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_lateral_mix_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in), optional :: res_fn_u(grid%nx_total + 1, grid%ny_total)
         !! VarMix resolution function at u-faces (nondim, [0,1]).  When
         !! present AND `this%resoln_scaled_visc`, scales `A_h` before clamp.
      real(wp), intent(in), optional :: res_fn_v(grid%nx_total, grid%ny_total + 1)
         !! VarMix resolution function at v-faces.

      integer :: nx, ny, nz
      real(wp) :: c_leith_local, ah_bg_local, ah_max_local
      real(wp) :: ns
      logical :: do_resoln

      if (.not. this%is_init) return
      if (.not. allocated(ms%u_face_x_layer)) return
      if (.not. allocated(ms%v_face_y_layer)) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      ! Hoist scalar fields off `this` to locals — `do concurrent`
      ! bodies see plain real(wp) instead of a derived-type deref.
      ah_bg_local = this%ah_bg
      ah_max_local = this%ah_max
      c_leith_local = this%c_leith
      ns = merge(1.0_wp, 0.0_wp, this%no_slip)   ! free-slip(0)/no-slip(1) selector
      ! Resolution-function scaling (Hallberg 2013) active only when the knob is on AND the
      ! VarMix face fields were supplied; gated INSIDE the face loops so the optional is
      ! referenced only when present.
      do_resoln = this%resoln_scaled_visc .and. present(res_fn_u) .and. &
                  present(res_fn_v)

      ! Leith dimensionful prefactor: (C_L · L_grid)^3 with the grid scale
      ! `L_grid = sqrt(dxT·dyT)` evaluated per cell (= dx on uniform square metrics).  |∇ζ| has
      ! units 1/(m·s).  A face takes the mean L_grid of its two T cells.

      call lm_vort_corner_impl(nx, ny, nz, ns, ms%u_face_x_layer, ms%v_face_y_layer, metrics%wet_q, &
                               metrics%dyCv, metrics%dxCu, metrics%iareaBu, this%vort_corner%data)
      ! `res_fn_u/v` are referenced in the impl only under `do_resoln`; when absent, pass
      ! same-shape metric arrays that are never read.
      if (do_resoln) then
         call lm_leith_face_impl(nx, ny, nz, c_leith_local, ah_bg_local, ah_max_local, do_resoln, &
                                 metrics%dxT, metrics%dyT, metrics%idxCu, metrics%idyCu, &
                                 metrics%idxCv, metrics%idyCv, res_fn_u, res_fn_v, &
                                 this%vort_corner%data, this%ah_face_x, this%ah_face_y)
      else
         call lm_leith_face_impl(nx, ny, nz, c_leith_local, ah_bg_local, ah_max_local, do_resoln, &
                                 metrics%dxT, metrics%dyT, metrics%idxCu, metrics%idyCu, &
                                 metrics%idxCv, metrics%idyCv, metrics%idxCu, metrics%idyCv, &
                                 this%vort_corner%data, this%ah_face_x, this%ah_face_y)
      end if
   end subroutine ocean_lateral_mix_compute_leith

   pure subroutine ocean_lateral_mix_compute_smag(grid, metrics, this, ms, &
                                                  res_fn_u, res_fn_v)
      !! Populate `ah_face_x`/`ah_face_y` (m^2/s) with the Smagorinsky
      !! Laplacian viscosity
      !!     A_h(face) = max(ah_bg, min(ah_max, (C_S · dx)^2 · |D|))
      !! where `|D| = sqrt(D_T^2 + D_S^2)` is the deformation-tensor
      !! magnitude — tension `D_T = ∂u/∂x − ∂v/∂y` (cell centred) and
      !! shear `D_S = ∂v/∂x + ∂u/∂y` (corner) — averaged onto the face.
      !! Wall faces get the background viscosity (wall-adjacent rows
      !! re-use the next interior row).  Smagorinsky (1963); C_S ≈ 0.15–0.2.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_lateral_mix_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in), optional :: res_fn_u(grid%nx_total + 1, grid%ny_total)
         !! VarMix resolution function at u-faces (nondim, [0,1]).  When
         !! present AND `this%resoln_scaled_visc`, scales `A_h` before clamp.
      real(wp), intent(in), optional :: res_fn_v(grid%nx_total, grid%ny_total + 1)
         !! VarMix resolution function at v-faces.

      integer :: nx, ny, nz
      real(wp) :: c_smag_local, ah_bg_local, ah_max_local
      real(wp) :: ns
      logical :: do_resoln

      if (.not. this%is_init) return
      if (.not. allocated(ms%u_face_x_layer)) return
      if (.not. allocated(ms%v_face_y_layer)) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      ! Hoist scalar reads off `this` to local variables (see Leith
      ! sibling) — guards against device-side descriptor walks.
      ah_bg_local = this%ah_bg
      ah_max_local = this%ah_max
      c_smag_local = this%c_smag
      ns = merge(1.0_wp, 0.0_wp, this%no_slip)   ! free-slip(0)/no-slip(1) selector
      ! Resolution-function scaling (Hallberg 2013): see compute_leith.
      do_resoln = this%resoln_scaled_visc .and. present(res_fn_u) .and. &
                  present(res_fn_v)

      ! `res_fn_u/v` are referenced in the impl only under `do_resoln` (see compute_leith).
      if (do_resoln) then
         call lm_smag_face_impl(nx, ny, nz, c_smag_local, ah_bg_local, ah_max_local, ns, do_resoln, &
                                metrics%dxT, metrics%dyT, metrics%idxT, metrics%idyT, metrics%wet_q, &
                                metrics%dy_dxBu, metrics%dx_dyBu, metrics%idyCv, metrics%idxCu, &
                                ms%u_face_x_layer, ms%v_face_y_layer, res_fn_u, res_fn_v, &
                                this%ah_face_x, this%ah_face_y)
      else
         call lm_smag_face_impl(nx, ny, nz, c_smag_local, ah_bg_local, ah_max_local, ns, do_resoln, &
                                metrics%dxT, metrics%dyT, metrics%idxT, metrics%idyT, metrics%wet_q, &
                                metrics%dy_dxBu, metrics%dx_dyBu, metrics%idyCv, metrics%idxCu, &
                                ms%u_face_x_layer, ms%v_face_y_layer, metrics%idxCu, metrics%idyCv, &
                                this%ah_face_x, this%ah_face_y)
      end if
   end subroutine ocean_lateral_mix_compute_smag

   pure subroutine ocean_lateral_mix_compute_smag_ah(grid, metrics, this, ms)
      !! Public only for the unit-test suite; ignore in production code.
      !! Populate `nu4_face_x`/`nu4_face_y` (m⁴/s) with the biharmonic
      !! Smagorinsky viscosity
      !!     A_4(face) = clamp(C_b · L⁴ · |D|, nu4_bg, nu4_max)
      !! where `L² = 2·dx²·dy²/(dx²+dy²)` (harmonic mean of dx²,dy²) and
      !! `|D|` is the strain-rate magnitude from `compute_smag`.  Wall
      !! faces get `nu4_bg`.  `SMAG_BI_CONST` ≈ 0.015–0.06.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_lateral_mix_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms

      integer :: nx, ny, nz
      real(wp) :: smag_bi_const_local, nu4_bg_local, nu4_max_local
      real(wp) :: ah_vel_scale_local, cor_coef
      logical :: use_ah_vel, use_cor
      real(wp) :: ns

      if (.not. this%is_init) return
      if (.not. allocated(ms%u_face_x_layer)) return
      if (.not. allocated(ms%v_face_y_layer)) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      ns = merge(1.0_wp, 0.0_wp, this%no_slip)   ! free-slip(0)/no-slip(1) selector
      ! Biharmonic ν₄ is deliberately NOT resolution-scaled: the Hallberg (2013) resolution
      ! function suppresses only the scale-non-selective Laplacian; the ∝k⁴ biharmonic already
      ! spares the resolved scales.

      ! `C_b · (grid_sp_h2)^2` (MOM6 `Biharm_const_xx`), with grid_sp_h2 =
      ! 2·dx2h·dy2h/(dx2h+dy2h) the harmonic mean of the per-cell dxT²/dyT² (= the uniform value on
      ! square metrics), averaged over the two T cells of a face.  Strain inverses per stagger as in `compute_smag`.
      nu4_bg_local = this%nu4_bg
      nu4_max_local = this%nu4_max
      smag_bi_const_local = this%smag_bi_const
      ! OM3 extras (default off ⇒ the expressions below are the unchanged
      ! ones).  `use_cor` needs `f_max_T`, built by `build_statics`.
      ah_vel_scale_local = this%ah_vel_scale
      use_ah_vel = ah_vel_scale_local > 0.0_wp
      use_cor = this%bound_coriolis_biharm .and. allocated(this%f_max_T)
      cor_coef = 1.0_wp/(5.0_wp*this%bound_coriolis_vel*this%bound_coriolis_vel)

      ! `f_max_T` is referenced in the impl only under `use_cor`; when it is not built, pass a
      ! same-shape metric array that is never read.
      if (use_cor) then
         call lm_smag_ah_face_impl(nx, ny, nz, smag_bi_const_local, nu4_bg_local, nu4_max_local, &
                                   ah_vel_scale_local, cor_coef, ns, use_ah_vel, use_cor, &
                                   metrics%dx2h, metrics%dy2h, metrics%idxT, metrics%idyT, &
                                   metrics%wet_q, metrics%dy_dxBu, metrics%dx_dyBu, metrics%idyCv, &
                                   metrics%idxCu, ms%u_face_x_layer, ms%v_face_y_layer, &
                                   this%f_max_T, this%nu4_face_x, this%nu4_face_y)
      else
         call lm_smag_ah_face_impl(nx, ny, nz, smag_bi_const_local, nu4_bg_local, nu4_max_local, &
                                   ah_vel_scale_local, cor_coef, ns, use_ah_vel, use_cor, &
                                   metrics%dx2h, metrics%dy2h, metrics%idxT, metrics%idyT, &
                                   metrics%wet_q, metrics%dy_dxBu, metrics%dx_dyBu, metrics%idyCv, &
                                   metrics%idxCu, ms%u_face_x_layer, ms%v_face_y_layer, &
                                   metrics%dx2h, this%nu4_face_x, this%nu4_face_y)
      end if
   end subroutine ocean_lateral_mix_compute_smag_ah

   pure subroutine ocean_lateral_mix_compute_leith_biharm(grid, metrics, this, ms)
      !! Public only for the unit-test suite; ignore in production code.
      !! Populate `nu4_face_x`/`nu4_face_y` (m⁴/s) with the 2-D Leith
      !! biharmonic viscosity
      !!     A_4(face) = clamp(C_lb · grid_sp⁶ · inv_PI6 · |∇²ζ|,
      !!                       nu4_bg, nu4_max)
      !! where ζ is C-grid corner relative vorticity, `∇²ζ` its 5-point
      !! corner Laplacian, `grid_sp⁶ = grid_sp_h2³`, and `inv_PI6 = (1/π)⁶`.
      !! Per-face |∇²ζ| is the mean of the two adjacent corner Laplacians.
      !! Wall faces get `nu4_bg`.  Leith (1968); Griffies & Hallberg (2000).
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_lateral_mix_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms

      integer :: nx, ny, nz
      real(wp) :: c_leith_bi_local, nu4_bg_local, nu4_max_local, ns, inv_pi6

      if (.not. this%is_init) return
      if (.not. allocated(ms%u_face_x_layer)) return
      if (.not. allocated(ms%v_face_y_layer)) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      ! Hoist scalar fields off `this` to locals (see Leith/Smag
      ! siblings) — `do concurrent` bodies see plain real(wp).
      nu4_bg_local = this%nu4_bg
      nu4_max_local = this%nu4_max
      c_leith_bi_local = this%c_leith_bi
      ns = merge(1.0_wp, 0.0_wp, this%no_slip)   ! free-slip(0)/no-slip(1) selector
      inv_pi6 = (1.0_wp/PI)**6

      ! ---- Pass 1: relative vorticity at SW corners, per layer ----
      ! Identical circulation/area form to compute_leith (consistent
      ! with the Coriolis kernel's converted zeta).  Outer-most corners
      ! stay zero (closed-wall convention) so the corner Laplacian below
      ! sees a finite neighbourhood at the first interior corners.
      call lm_vort_corner_impl(nx, ny, nz, ns, ms%u_face_x_layer, ms%v_face_y_layer, metrics%wet_q, &
                               metrics%dyCv, metrics%dxCu, metrics%iareaBu, this%vort_corner%data)

      call lm_leith_bi_face_impl(nx, ny, nz, c_leith_bi_local, nu4_bg_local, nu4_max_local, inv_pi6, &
                                 metrics%dx2h, metrics%dy2h, metrics%dx2q, metrics%dy2q, &
                                 this%vort_corner%data, this%nu4_face_x, this%nu4_face_y)
   end subroutine ocean_lateral_mix_compute_leith_biharm

   pure subroutine ocean_lateral_mix_compute_lat_floor(this, seed_bg)
      !! Public only for the unit-test suite; ignore in production code.
      !! Latitude Laplacian floor (`kh_sin_lat·|sin φ|^kh_pwr_of_sine`):
      !! `max`-combine the static `kh_floor_x/y` into `ah_face_*`, so it
      !! floors — never reduces — the active closure.  `seed_bg = .true.`
      !! first takes `max(ah_bg, floor)` (no closure and no live
      !! velocity-scale floor filled the field this step).  No-op when
      !! `kh_sin_lat <= 0` or the floor arrays were not built.
      type(ocean_lateral_mix_t), intent(inout) :: this
      logical, intent(in) :: seed_bg

      integer :: nx, ny, nz
      real(wp) :: ah_bg_local

      if (.not. this%is_init) return
      if (this%kh_sin_lat <= 0.0_wp) return
      if (.not. allocated(this%kh_floor_x)) return

      nx = this%nx_total
      ny = this%ny_total
      nz = this%nz_ml
      ah_bg_local = this%ah_bg

      call lm_lat_floor_impl(nx, ny, nz, ah_bg_local, seed_bg, this%kh_floor_x, this%kh_floor_y, &
                             this%ah_face_x, this%ah_face_y)
   end subroutine ocean_lateral_mix_compute_lat_floor

   pure subroutine ocean_lateral_mix_compute_vel_scale(grid, metrics, this, ms, seed_bg)
      !! Public only for the unit-test suite; ignore in production code.
      !! Live velocity-scale viscosity (MOM6 `KH_VEL_SCALE`, Kh = U·Δ):
      !! per face `A_vel = kh_vel_scale_live · L_grid · |u_face|`
      !! (`L_grid = sqrt(dxT·dyT)`), `max`-combined into `ah_face_*` so it
      !! floors — never reduces — the active closure.  `seed_bg = .true.`
      !! first fills every face with `ah_bg` (used when no closure ran);
      !! `.false.` only raises faces where `A_vel` exceeds the closure.
      !! No-op when `kh_vel_scale_live <= 0`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_lateral_mix_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      logical, intent(in) :: seed_bg

      integer :: nx, ny, nz
      real(wp) :: vel_scale_local, ah_bg_local, ah_max_local

      if (.not. this%is_init) return
      if (this%kh_vel_scale_live <= 0.0_wp) return
      if (.not. allocated(ms%u_face_x_layer)) return
      if (.not. allocated(ms%v_face_y_layer)) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      vel_scale_local = this%kh_vel_scale_live
      ah_bg_local = this%ah_bg
      ah_max_local = this%ah_max

      call lm_vel_scale_impl(nx, ny, nz, vel_scale_local, ah_bg_local, ah_max_local, seed_bg, &
                             metrics%dxT, metrics%dyT, ms%u_face_x_layer, ms%v_face_y_layer, &
                             this%ah_face_x, this%ah_face_y)
   end subroutine ocean_lateral_mix_compute_vel_scale

   pure subroutine lm_vort_corner_impl(nx, ny, nz, ns, u_face_x_layer, v_face_y_layer, wet_q, dyCv, &
                                       dxCu, iareaBu, vort_corner)
      !! Corner relative vorticity (pass 1) of `ocean_lateral_mix_compute_leith` and
      !! `ocean_lateral_mix_compute_leith_biharm`.
      !! Flat explicit-shape impl: with the loops indexing `this%`/`metrics%`/`ms%` components, ifx
      !! re-maps the parent object on every launch (cost grows with its mapped components).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: ns
      real(wp), intent(in) :: u_face_x_layer(nx + 1, ny, nz)
      real(wp), intent(in) :: v_face_y_layer(nx, ny + 1, nz)
      real(wp), intent(in) :: wet_q(nx + 1, ny + 1)
      real(wp), intent(in) :: dyCv(nx, ny + 1)
      real(wp), intent(in) :: dxCu(nx + 1, ny)
      real(wp), intent(in) :: iareaBu(nx + 1, ny + 1)
      real(wp), intent(inout) :: vort_corner(nx + 1, ny + 1, nz)
      integer :: i, j, k

      ! ---- Pass 1: relative vorticity at SW corners, per layer ----
      ! Circulation/area form (consistent with the Coriolis kernel's
      ! converted zeta): ζ = (Δ(v·dyCv) − Δ(u·dxCu))·iareaBu.  Reduces
      ! to (Δv)/dx − (Δu)/dy on uniform square metrics.  Outer-most
      ! corners stay zero (closed-wall convention).
      do concurrent(k=1:nz, j=2:ny, i=2:nx)
         vort_corner(i, j, k) = &
            ((1.0_wp - 2.0_wp*ns)*wet_q(i, j) + 2.0_wp*ns)* &
            ((v_face_y_layer(i, j, k)*dyCv(i, j) - &
              v_face_y_layer(i - 1, j, k)*dyCv(i - 1, j)) - &
             (u_face_x_layer(i, j, k)*dxCu(i, j) - &
              u_face_x_layer(i, j - 1, k)*dxCu(i, j - 1)))* &
            iareaBu(i, j)
      end do
      do concurrent(k=1:nz, j=1:ny + 1)
         vort_corner(1, j, k) = 0.0_wp
         vort_corner(nx + 1, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, i=1:nx + 1)
         vort_corner(i, 1, k) = 0.0_wp
         vort_corner(i, ny + 1, k) = 0.0_wp
      end do
   end subroutine lm_vort_corner_impl

   pure subroutine lm_leith_face_impl(nx, ny, nz, c_leith_local, ah_bg_local, ah_max_local, &
                                      do_resoln, dxT, dyT, idxCu, idyCu, idxCv, idyCv, res_fn_u, &
                                      res_fn_v, vort_corner, ah_face_x, ah_face_y)
      !! Face viscosities (passes 2a-2b) of `ocean_lateral_mix_compute_leith`.
      !! Flat explicit-shape impl: with the loops indexing `this%`/`metrics%`/`ms%` components, ifx
      !! re-maps the parent object on every launch (cost grows with its mapped components).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: c_leith_local, ah_bg_local, ah_max_local
      logical, intent(in) :: do_resoln
      real(wp), intent(in) :: dxT(nx, ny)
      real(wp), intent(in) :: dyT(nx, ny)
      real(wp), intent(in) :: idxCu(nx + 1, ny)
      real(wp), intent(in) :: idyCu(nx + 1, ny)
      real(wp), intent(in) :: idxCv(nx, ny + 1)
      real(wp), intent(in) :: idyCv(nx, ny + 1)
      real(wp), intent(in) :: res_fn_u(nx + 1, ny)
      real(wp), intent(in) :: res_fn_v(nx, ny + 1)
      real(wp), intent(in) :: vort_corner(nx + 1, ny + 1, nz)
      real(wp), intent(inout) :: ah_face_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: ah_face_y(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: dzeta_dx, dzeta_dy, grad_mag, A_raw, l_grid, leith_scale

      ! ---- Pass 2a: A_h at u-faces (i-1/2, j) ----
      ! Adjacent corners: (i, j) at (i-1/2, j-1/2) and (i, j+1) at
      ! (i-1/2, j+1/2).  Across-face corners (one cell west/east):
      ! (i-1, j), (i-1, j+1), (i+1, j), (i+1, j+1).
      !
      ! ∂ζ/∂y at u-face: (ζ(i, j+1) - ζ(i, j))·idyCu  (along the face).
      ! ∂ζ/∂x at u-face: idxCu·[(ζ_E_S + ζ_E_N) - (ζ_W_S + ζ_W_N)]/4
      ! leith_scale = (C_L·L)³, L the mean sqrt(dxT·dyT) of the face's two T cells (= (C_L·dx)³ on uniform square
      ! metrics).
      do concurrent(k=1:nz, j=1:ny, i=2:nx) &
         local(dzeta_dx, dzeta_dy, grad_mag, A_raw, l_grid, leith_scale)
         l_grid = 0.5_wp*(sqrt(dxT(i - 1, j)*dyT(i - 1, j)) + sqrt(dxT(i, j)*dyT(i, j)))
         leith_scale = (c_leith_local*l_grid)**3
         dzeta_dy = (vort_corner(i, j + 1, k) - &
                     vort_corner(i, j, k))*idyCu(i, j)
         dzeta_dx = 0.25_wp*((vort_corner(i + 1, j, k) - &
                              vort_corner(i - 1, j, k)) + &
                             (vort_corner(i + 1, j + 1, k) - &
                              vort_corner(i - 1, j + 1, k)))*idxCu(i, j)
         grad_mag = sqrt(dzeta_dx*dzeta_dx + dzeta_dy*dzeta_dy)
         ! Resolution scaling applied BEFORE the clamp, as one assignment to the `local()` var
         ! `A_raw` per `do_resoln` branch (a conditional REASSIGN of a `do concurrent local()` var
         ! miscompiles on gfortran 15.1).
         if (do_resoln) then
            A_raw = leith_scale*grad_mag*res_fn_u(i, j)
         else
            A_raw = leith_scale*grad_mag
         end if
         ah_face_x(i, j, k) = min(ah_max_local, max(ah_bg_local, A_raw))
      end do
      ! Wall faces and i=1 edge: use background viscosity.
      do concurrent(k=1:nz, j=1:ny)
         ah_face_x(1, j, k) = ah_bg_local
         ah_face_x(nx + 1, j, k) = ah_bg_local
      end do

      ! ---- Pass 2b: A_h at v-faces (i, j-1/2) ----
      do concurrent(k=1:nz, j=2:ny, i=1:nx) &
         local(dzeta_dx, dzeta_dy, grad_mag, A_raw, l_grid, leith_scale)
         l_grid = 0.5_wp*(sqrt(dxT(i, j - 1)*dyT(i, j - 1)) + sqrt(dxT(i, j)*dyT(i, j)))
         leith_scale = (c_leith_local*l_grid)**3
         dzeta_dx = (vort_corner(i + 1, j, k) - &
                     vort_corner(i, j, k))*idxCv(i, j)
         dzeta_dy = 0.25_wp*((vort_corner(i, j + 1, k) - &
                              vort_corner(i, j - 1, k)) + &
                             (vort_corner(i + 1, j + 1, k) - &
                              vort_corner(i + 1, j - 1, k)))*idyCv(i, j)
         grad_mag = sqrt(dzeta_dx*dzeta_dx + dzeta_dy*dzeta_dy)
         if (do_resoln) then
            A_raw = leith_scale*grad_mag*res_fn_v(i, j)
         else
            A_raw = leith_scale*grad_mag
         end if
         ah_face_y(i, j, k) = min(ah_max_local, max(ah_bg_local, A_raw))
      end do
      ! Wall faces: background viscosity.
      do concurrent(k=1:nz, i=1:nx)
         ah_face_y(i, 1, k) = ah_bg_local
         ah_face_y(i, ny + 1, k) = ah_bg_local
      end do
   end subroutine lm_leith_face_impl

   pure subroutine lm_smag_face_impl(nx, ny, nz, c_smag_local, ah_bg_local, ah_max_local, ns, &
                                     do_resoln, dxT, dyT, idxT, idyT, wet_q, dy_dxBu, dx_dyBu, &
                                     idyCv, idxCu, u_face_x_layer, v_face_y_layer, res_fn_u, &
                                     res_fn_v, ah_face_x, ah_face_y)
      !! Face viscosities of `ocean_lateral_mix_compute_smag`.
      !! Flat explicit-shape impl: with the loops indexing `this%`/`metrics%`/`ms%` components, ifx
      !! re-maps the parent object on every launch (cost grows with its mapped components).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: c_smag_local, ah_bg_local, ah_max_local, ns
      logical, intent(in) :: do_resoln
      real(wp), intent(in) :: dxT(nx, ny)
      real(wp), intent(in) :: dyT(nx, ny)
      real(wp), intent(in) :: idxT(nx, ny)
      real(wp), intent(in) :: idyT(nx, ny)
      real(wp), intent(in) :: wet_q(nx + 1, ny + 1)
      real(wp), intent(in) :: dy_dxBu(nx + 1, ny + 1)
      real(wp), intent(in) :: dx_dyBu(nx + 1, ny + 1)
      real(wp), intent(in) :: idyCv(nx, ny + 1)
      real(wp), intent(in) :: idxCu(nx + 1, ny)
      real(wp), intent(in) :: u_face_x_layer(nx + 1, ny, nz)
      real(wp), intent(in) :: v_face_y_layer(nx, ny + 1, nz)
      real(wp), intent(in) :: res_fn_u(nx + 1, ny)
      real(wp), intent(in) :: res_fn_v(nx, ny + 1)
      real(wp), intent(inout) :: ah_face_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: ah_face_y(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: l_grid, smag_scale
      real(wp) :: D_T_W, D_T_E, D_T_S, D_T_N, D_T_face
      real(wp) :: D_S_S, D_S_N, D_S_W, D_S_E, D_S_face
      real(wp) :: strain_mag, A_raw

      ! Strain components use per-stagger metric inverses: tension ∂u/∂x, ∂v/∂y on cell
      ! (idxT/idyT); shear ∂v/∂x, ∂u/∂y on the corner (idxBu/idyBu).  smag_scale =
      ! (C_S·L)², L the mean sqrt(dxT·dyT) of the face's two T cells (= (C_S·dx)² on uniform square metrics).

      ! ---- u-face viscosity (i-1/2, j) ---- D_T at the face: mean of D_T(i-1, j) and D_T(i, j).
      ! D_S at the face: mean of the corner values D_S(i, j) (SW) and D_S(i, j+1) (NW). Curvilinear
      ! D_S at corner Bu(i,j): D_S = dvdx + dudy, with
      !   dvdx = dy_dxBu*(v(i,j)*idyCv(i,j) - v(i-1,j)*idyCv(i-1,j)),
      !   dudy = dx_dyBu*(u(i,j)*idxCu(i,j) - u(i,j-1)*idxCu(i,j-1)).
      ! On uniform square metrics this collapses to the plain-difference form (mirrors MOM6
      ! MOM_hor_visc).
      do concurrent(k=1:nz, j=2:ny - 1, i=2:nx) &
         local(D_T_W, D_T_E, D_S_S, D_S_N, D_T_face, D_S_face, &
               strain_mag, A_raw, l_grid, smag_scale)
         l_grid = 0.5_wp*(sqrt(dxT(i - 1, j)*dyT(i - 1, j)) + sqrt(dxT(i, j)*dyT(i, j)))
         smag_scale = (c_smag_local*l_grid)**2
         ! Cell-centred D_T at (i-1, j) and (i, j)
         D_T_W = (u_face_x_layer(i, j, k) - u_face_x_layer(i - 1, j, k))*idxT(i - 1, j) &
                 - (v_face_y_layer(i - 1, j + 1, k) - v_face_y_layer(i - 1, j, k))*idyT(i - 1, j)
         D_T_E = (u_face_x_layer(i + 1, j, k) - u_face_x_layer(i, j, k))*idxT(i, j) &
                 - (v_face_y_layer(i, j + 1, k) - v_face_y_layer(i, j, k))*idyT(i, j)
         D_T_face = 0.5_wp*(D_T_W + D_T_E)
         ! Corner D_S: ratio-bundle form.  Bu(i,j) = SW corner of T(i,j); v at Cv(i,j) / Cv(i-1,j),
         ! u at Cu(i,j) / Cu(i,j-1).  Corner shear strain sh_xy masked by slip factor: free-slip
         ! ×wet_q / no-slip ×(2-wet_q).  Bit-identical for all-wet.
         D_S_S = ((1.0_wp - 2.0_wp*ns)*wet_q(i, j) + 2.0_wp*ns)* &
                 (dy_dxBu(i, j)* &
                  (v_face_y_layer(i, j, k)*idyCv(i, j) - &
                   v_face_y_layer(i - 1, j, k)*idyCv(i - 1, j)) + &
                  dx_dyBu(i, j)* &
                  (u_face_x_layer(i, j, k)*idxCu(i, j) - &
                   u_face_x_layer(i, j - 1, k)*idxCu(i, j - 1)))
         D_S_N = ((1.0_wp - 2.0_wp*ns)*wet_q(i, j + 1) + 2.0_wp*ns)* &
                 (dy_dxBu(i, j + 1)* &
                  (v_face_y_layer(i, j + 1, k)*idyCv(i, j + 1) - &
                   v_face_y_layer(i - 1, j + 1, k)*idyCv(i - 1, j + 1)) + &
                  dx_dyBu(i, j + 1)* &
                  (u_face_x_layer(i, j + 1, k)*idxCu(i, j + 1) - &
                   u_face_x_layer(i, j, k)*idxCu(i, j)))
         D_S_face = 0.5_wp*(D_S_S + D_S_N)
         strain_mag = sqrt(D_T_face*D_T_face + D_S_face*D_S_face)
         if (do_resoln) then
            A_raw = smag_scale*strain_mag*res_fn_u(i, j)
         else
            A_raw = smag_scale*strain_mag
         end if
         ah_face_x(i, j, k) = min(ah_max_local, max(ah_bg_local, A_raw))
      end do
      ! j=1 and j=ny rows: re-use the j=2 / j=ny-1 values one row in.
      ! Avoids the j-1 / j+1 stencil walking into the wall.
      do concurrent(k=1:nz, i=2:nx)
         ah_face_x(i, 1, k) = ah_face_x(i, 2, k)
         ah_face_x(i, ny, k) = ah_face_x(i, ny - 1, k)
      end do
      ! Wall faces (i=1, i=nx+1): background.
      do concurrent(k=1:nz, j=1:ny)
         ah_face_x(1, j, k) = ah_bg_local
         ah_face_x(nx + 1, j, k) = ah_bg_local
      end do

      ! ---- v-face viscosity (i, j-1/2) ----
      ! Mirror of the u-face stencil.
      do concurrent(k=1:nz, j=2:ny, i=2:nx - 1) &
         local(D_T_S, D_T_N, D_S_W, D_S_E, D_T_face, D_S_face, &
               strain_mag, A_raw, l_grid, smag_scale)
         l_grid = 0.5_wp*(sqrt(dxT(i, j - 1)*dyT(i, j - 1)) + sqrt(dxT(i, j)*dyT(i, j)))
         smag_scale = (c_smag_local*l_grid)**2
         ! Cell-centred D_T at (i, j-1) and (i, j)
         D_T_S = (u_face_x_layer(i + 1, j - 1, k) - u_face_x_layer(i, j - 1, k))*idxT(i, j - 1) &
                 - (v_face_y_layer(i, j, k) - v_face_y_layer(i, j - 1, k))*idyT(i, j - 1)
         D_T_N = (u_face_x_layer(i + 1, j, k) - u_face_x_layer(i, j, k))*idxT(i, j) &
                 - (v_face_y_layer(i, j + 1, k) - v_face_y_layer(i, j, k))*idyT(i, j)
         D_T_face = 0.5_wp*(D_T_S + D_T_N)
         ! Corner D_S: ratio-bundle form.  Bu(i,j) = SW corner of T(i,j); v at Cv(i,j) / Cv(i-1,j),
         ! u at Cu(i,j) / Cu(i,j-1).  Corner shear strain sh_xy masked by slip factor.
         D_S_W = ((1.0_wp - 2.0_wp*ns)*wet_q(i, j) + 2.0_wp*ns)* &
                 (dy_dxBu(i, j)* &
                  (v_face_y_layer(i, j, k)*idyCv(i, j) - &
                   v_face_y_layer(i - 1, j, k)*idyCv(i - 1, j)) + &
                  dx_dyBu(i, j)* &
                  (u_face_x_layer(i, j, k)*idxCu(i, j) - &
                   u_face_x_layer(i, j - 1, k)*idxCu(i, j - 1)))
         D_S_E = ((1.0_wp - 2.0_wp*ns)*wet_q(i + 1, j) + 2.0_wp*ns)* &
                 (dy_dxBu(i + 1, j)* &
                  (v_face_y_layer(i + 1, j, k)*idyCv(i + 1, j) - &
                   v_face_y_layer(i, j, k)*idyCv(i, j)) + &
                  dx_dyBu(i + 1, j)* &
                  (u_face_x_layer(i + 1, j, k)*idxCu(i + 1, j) - &
                   u_face_x_layer(i + 1, j - 1, k)*idxCu(i + 1, j - 1)))
         D_S_face = 0.5_wp*(D_S_W + D_S_E)
         strain_mag = sqrt(D_T_face*D_T_face + D_S_face*D_S_face)
         if (do_resoln) then
            A_raw = smag_scale*strain_mag*res_fn_v(i, j)
         else
            A_raw = smag_scale*strain_mag
         end if
         ah_face_y(i, j, k) = min(ah_max_local, max(ah_bg_local, A_raw))
      end do
      ! i=1, i=nx columns: re-use the i=2 / i=nx-1 values.
      do concurrent(k=1:nz, j=2:ny)
         ah_face_y(1, j, k) = ah_face_y(2, j, k)
         ah_face_y(nx, j, k) = ah_face_y(nx - 1, j, k)
      end do
      ! Wall faces (j=1, j=ny+1): background.
      do concurrent(k=1:nz, i=1:nx)
         ah_face_y(i, 1, k) = ah_bg_local
         ah_face_y(i, ny + 1, k) = ah_bg_local
      end do
   end subroutine lm_smag_face_impl

   pure subroutine lm_smag_ah_face_impl(nx, ny, nz, smag_bi_const_local, nu4_bg_local, &
                                        nu4_max_local, ah_vel_scale_local, cor_coef, ns, use_ah_vel, &
                                        use_cor, dx2h, dy2h, idxT, idyT, wet_q, dy_dxBu, dx_dyBu, &
                                        idyCv, idxCu, u_face_x_layer, v_face_y_layer, f_max_T, &
                                        nu4_face_x, nu4_face_y)
      !! Face biharmonic viscosities of `ocean_lateral_mix_compute_smag_ah`.
      !! Flat explicit-shape impl: with the loops indexing `this%`/`metrics%`/`ms%` components, ifx
      !! re-maps the parent object on every launch (cost grows with its mapped components).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: smag_bi_const_local, nu4_bg_local, nu4_max_local, ah_vel_scale_local, &
                              cor_coef, ns
      logical, intent(in) :: use_ah_vel, use_cor
      real(wp), intent(in) :: dx2h(nx, ny)
      real(wp), intent(in) :: dy2h(nx, ny)
      real(wp), intent(in) :: idxT(nx, ny)
      real(wp), intent(in) :: idyT(nx, ny)
      real(wp), intent(in) :: wet_q(nx + 1, ny + 1)
      real(wp), intent(in) :: dy_dxBu(nx + 1, ny + 1)
      real(wp), intent(in) :: dx_dyBu(nx + 1, ny + 1)
      real(wp), intent(in) :: idyCv(nx, ny + 1)
      real(wp), intent(in) :: idxCu(nx + 1, ny)
      real(wp), intent(in) :: u_face_x_layer(nx + 1, ny, nz)
      real(wp), intent(in) :: v_face_y_layer(nx, ny + 1, nz)
      real(wp), intent(in) :: f_max_T(nx, ny)
      real(wp), intent(inout) :: nu4_face_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: nu4_face_y(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: smag_bi_scale, grid_sp_h2, nu4_bg_c
      real(wp) :: D_T_W, D_T_E, D_T_S, D_T_N, D_T_face
      real(wp) :: D_S_S, D_S_N, D_S_W, D_S_E, D_S_face
      real(wp) :: strain_mag, A_raw

      ! ---- u-face viscosity (i-1/2, j) ----
      do concurrent(k=1:nz, j=2:ny - 1, i=2:nx) &
         local(D_T_W, D_T_E, D_S_S, D_S_N, D_T_face, D_S_face, &
               strain_mag, A_raw, grid_sp_h2, smag_bi_scale, nu4_bg_c)
         grid_sp_h2 = 0.5_wp*((2.0_wp*dx2h(i - 1, j)*dy2h(i - 1, j))/(dx2h(i - 1, j) + dy2h(i - 1, j)) + &
                              (2.0_wp*dx2h(i, j)*dy2h(i, j))/(dx2h(i, j) + dy2h(i, j)))
         smag_bi_scale = smag_bi_const_local*(grid_sp_h2*grid_sp_h2)
         nu4_bg_c = nu4_bg_local
         if (use_ah_vel) nu4_bg_c = max(nu4_bg_local, ah_vel_scale_local*grid_sp_h2*sqrt(grid_sp_h2))
         D_T_W = (u_face_x_layer(i, j, k) - u_face_x_layer(i - 1, j, k))*idxT(i - 1, j) &
                 - (v_face_y_layer(i - 1, j + 1, k) - v_face_y_layer(i - 1, j, k))*idyT(i - 1, j)
         D_T_E = (u_face_x_layer(i + 1, j, k) - u_face_x_layer(i, j, k))*idxT(i, j) &
                 - (v_face_y_layer(i, j + 1, k) - v_face_y_layer(i, j, k))*idyT(i, j)
         D_T_face = 0.5_wp*(D_T_W + D_T_E)
         ! Corner D_S: ratio-bundle form (see compute_smag).  Corner shear strain sh_xy masked by
         ! slip factor: free-slip ×wet_q / no-slip ×(2-wet_q).  Bit-identical for all-wet.
         D_S_S = ((1.0_wp - 2.0_wp*ns)*wet_q(i, j) + 2.0_wp*ns)* &
                 (dy_dxBu(i, j)* &
                  (v_face_y_layer(i, j, k)*idyCv(i, j) - &
                   v_face_y_layer(i - 1, j, k)*idyCv(i - 1, j)) + &
                  dx_dyBu(i, j)* &
                  (u_face_x_layer(i, j, k)*idxCu(i, j) - &
                   u_face_x_layer(i, j - 1, k)*idxCu(i, j - 1)))
         D_S_N = ((1.0_wp - 2.0_wp*ns)*wet_q(i, j + 1) + 2.0_wp*ns)* &
                 (dy_dxBu(i, j + 1)* &
                  (v_face_y_layer(i, j + 1, k)*idyCv(i, j + 1) - &
                   v_face_y_layer(i - 1, j + 1, k)*idyCv(i - 1, j + 1)) + &
                  dx_dyBu(i, j + 1)* &
                  (u_face_x_layer(i, j + 1, k)*idxCu(i, j + 1) - &
                   u_face_x_layer(i, j, k)*idxCu(i, j)))
         D_S_face = 0.5_wp*(D_S_S + D_S_N)
         strain_mag = sqrt(D_T_face*D_T_face + D_S_face*D_S_face)
         A_raw = smag_bi_scale*strain_mag
         if (use_cor) then
            ! Coriolis bound: + Δ⁶·f_max·|S|²/(5V²) on top of C_b·Δ⁴·|S|.
            A_raw = A_raw + (grid_sp_h2*grid_sp_h2*grid_sp_h2)*(0.5_wp*(f_max_T(i - 1, j) + f_max_T(i, j)))* &
                    cor_coef*strain_mag*strain_mag
         end if
         nu4_face_x(i, j, k) = min(nu4_max_local, max(nu4_bg_c, A_raw))
      end do
      do concurrent(k=1:nz, i=2:nx)
         nu4_face_x(i, 1, k) = nu4_face_x(i, 2, k)
         nu4_face_x(i, ny, k) = nu4_face_x(i, ny - 1, k)
      end do
      do concurrent(k=1:nz, j=1:ny)
         nu4_face_x(1, j, k) = nu4_bg_local
         nu4_face_x(nx + 1, j, k) = nu4_bg_local
      end do

      ! ---- v-face viscosity (i, j-1/2) ----
      do concurrent(k=1:nz, j=2:ny, i=2:nx - 1) &
         local(D_T_S, D_T_N, D_S_W, D_S_E, D_T_face, D_S_face, &
               strain_mag, A_raw, grid_sp_h2, smag_bi_scale, nu4_bg_c)
         grid_sp_h2 = 0.5_wp*((2.0_wp*dx2h(i, j - 1)*dy2h(i, j - 1))/(dx2h(i, j - 1) + dy2h(i, j - 1)) + &
                              (2.0_wp*dx2h(i, j)*dy2h(i, j))/(dx2h(i, j) + dy2h(i, j)))
         smag_bi_scale = smag_bi_const_local*(grid_sp_h2*grid_sp_h2)
         nu4_bg_c = nu4_bg_local
         if (use_ah_vel) nu4_bg_c = max(nu4_bg_local, ah_vel_scale_local*grid_sp_h2*sqrt(grid_sp_h2))
         D_T_S = (u_face_x_layer(i + 1, j - 1, k) - u_face_x_layer(i, j - 1, k))*idxT(i, j - 1) &
                 - (v_face_y_layer(i, j, k) - v_face_y_layer(i, j - 1, k))*idyT(i, j - 1)
         D_T_N = (u_face_x_layer(i + 1, j, k) - u_face_x_layer(i, j, k))*idxT(i, j) &
                 - (v_face_y_layer(i, j + 1, k) - v_face_y_layer(i, j, k))*idyT(i, j)
         D_T_face = 0.5_wp*(D_T_S + D_T_N)
         ! Corner D_S: ratio-bundle form (see compute_smag), masked by the slip factor.
         D_S_W = ((1.0_wp - 2.0_wp*ns)*wet_q(i, j) + 2.0_wp*ns)* &
                 (dy_dxBu(i, j)* &
                  (v_face_y_layer(i, j, k)*idyCv(i, j) - &
                   v_face_y_layer(i - 1, j, k)*idyCv(i - 1, j)) + &
                  dx_dyBu(i, j)* &
                  (u_face_x_layer(i, j, k)*idxCu(i, j) - &
                   u_face_x_layer(i, j - 1, k)*idxCu(i, j - 1)))
         D_S_E = ((1.0_wp - 2.0_wp*ns)*wet_q(i + 1, j) + 2.0_wp*ns)* &
                 (dy_dxBu(i + 1, j)* &
                  (v_face_y_layer(i + 1, j, k)*idyCv(i + 1, j) - &
                   v_face_y_layer(i, j, k)*idyCv(i, j)) + &
                  dx_dyBu(i + 1, j)* &
                  (u_face_x_layer(i + 1, j, k)*idxCu(i + 1, j) - &
                   u_face_x_layer(i + 1, j - 1, k)*idxCu(i + 1, j - 1)))
         D_S_face = 0.5_wp*(D_S_W + D_S_E)
         strain_mag = sqrt(D_T_face*D_T_face + D_S_face*D_S_face)
         A_raw = smag_bi_scale*strain_mag
         if (use_cor) then
            ! Coriolis bound: + Δ⁶·f_max·|S|²/(5V²) on top of C_b·Δ⁴·|S|.
            A_raw = A_raw + (grid_sp_h2*grid_sp_h2*grid_sp_h2)*(0.5_wp*(f_max_T(i, j - 1) + f_max_T(i, j)))* &
                    cor_coef*strain_mag*strain_mag
         end if
         nu4_face_y(i, j, k) = min(nu4_max_local, max(nu4_bg_c, A_raw))
      end do
      do concurrent(k=1:nz, j=2:ny)
         nu4_face_y(1, j, k) = nu4_face_y(2, j, k)
         nu4_face_y(nx, j, k) = nu4_face_y(nx - 1, j, k)
      end do
      do concurrent(k=1:nz, i=1:nx)
         nu4_face_y(i, 1, k) = nu4_bg_local
         nu4_face_y(i, ny + 1, k) = nu4_bg_local
      end do
   end subroutine lm_smag_ah_face_impl

   pure subroutine lm_leith_bi_face_impl(nx, ny, nz, c_leith_bi_local, nu4_bg_local, nu4_max_local, &
                                         inv_pi6, dx2h, dy2h, dx2q, dy2q, vort_corner, nu4_face_x, &
                                         nu4_face_y)
      !! Face biharmonic viscosities (passes 2a-2b) of `ocean_lateral_mix_compute_leith_biharm`.
      !! Flat explicit-shape impl: with the loops indexing `this%`/`metrics%`/`ms%` components, ifx
      !! re-maps the parent object on every launch (cost grows with its mapped components).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: c_leith_bi_local, nu4_bg_local, nu4_max_local, inv_pi6
      real(wp), intent(in) :: dx2h(nx, ny)
      real(wp), intent(in) :: dy2h(nx, ny)
      real(wp), intent(in) :: dx2q(nx + 1, ny + 1)
      real(wp), intent(in) :: dy2q(nx + 1, ny + 1)
      real(wp), intent(in) :: vort_corner(nx + 1, ny + 1, nz)
      real(wp), intent(inout) :: nu4_face_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: nu4_face_y(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: grid_sp_h2, grid_sp6, leith_bi_scale
      real(wp) :: del2_a, del2_b, del2_face, A_raw

      ! ---- Pass 2a: A_4 at u-faces (i-1/2, j) ----
      ! ∇²ζ at the two adjacent corners Bu(i,j) (SW) and Bu(i,j+1) (NW)
      ! averaged onto the face; |∇²ζ| scaled by C_lb·grid_sp⁶·inv_PI6.
      ! Corner Laplacian needs j∈[2,ny-1] (j-1/j+1 in range for the NW
      ! corner at j+1); wall-adjacent rows are filled by row-copy below.
      do concurrent(k=1:nz, j=2:ny - 1, i=2:nx) &
         local(grid_sp_h2, grid_sp6, leith_bi_scale, &
               del2_a, del2_b, del2_face, A_raw)
         grid_sp_h2 = 0.5_wp*((2.0_wp*dx2h(i - 1, j)*dy2h(i - 1, j))/(dx2h(i - 1, j) + dy2h(i - 1, j)) + &
                              (2.0_wp*dx2h(i, j)*dy2h(i, j))/(dx2h(i, j) + dy2h(i, j)))
         grid_sp6 = grid_sp_h2*grid_sp_h2*grid_sp_h2
         leith_bi_scale = c_leith_bi_local*grid_sp6*inv_pi6
         ! ∇²ζ at SW corner Bu(i,j): 5-point corner Laplacian.
         del2_a = ((vort_corner(i + 1, j, k) + vort_corner(i - 1, j, k)) - &
                   2.0_wp*vort_corner(i, j, k))/dx2q(i, j) + &
                  ((vort_corner(i, j + 1, k) + vort_corner(i, j - 1, k)) - &
                   2.0_wp*vort_corner(i, j, k))/dy2q(i, j)
         ! ∇²ζ at NW corner Bu(i,j+1).
         del2_b = ((vort_corner(i + 1, j + 1, k) + vort_corner(i - 1, j + 1, k)) - &
                   2.0_wp*vort_corner(i, j + 1, k))/dx2q(i, j + 1) + &
                  ((vort_corner(i, j + 2, k) + vort_corner(i, j, k)) - &
                   2.0_wp*vort_corner(i, j + 1, k))/dy2q(i, j + 1)
         del2_face = 0.5_wp*(del2_a + del2_b)
         A_raw = leith_bi_scale*abs(del2_face)
         nu4_face_x(i, j, k) = min(nu4_max_local, max(nu4_bg_local, A_raw))
      end do
      do concurrent(k=1:nz, i=2:nx)
         nu4_face_x(i, 1, k) = nu4_face_x(i, 2, k)
         nu4_face_x(i, ny, k) = nu4_face_x(i, ny - 1, k)
      end do
      do concurrent(k=1:nz, j=1:ny)
         nu4_face_x(1, j, k) = nu4_bg_local
         nu4_face_x(nx + 1, j, k) = nu4_bg_local
      end do

      ! ---- Pass 2b: A_4 at v-faces (i, j-1/2) ----
      ! Adjacent corners Bu(i,j) (SW) and Bu(i+1,j) (SE) averaged onto
      ! the face.  i∈[2,nx-1] keeps i-1/i+1 in range for the SE corner.
      do concurrent(k=1:nz, j=2:ny, i=2:nx - 1) &
         local(grid_sp_h2, grid_sp6, leith_bi_scale, &
               del2_a, del2_b, del2_face, A_raw)
         grid_sp_h2 = 0.5_wp*((2.0_wp*dx2h(i, j - 1)*dy2h(i, j - 1))/(dx2h(i, j - 1) + dy2h(i, j - 1)) + &
                              (2.0_wp*dx2h(i, j)*dy2h(i, j))/(dx2h(i, j) + dy2h(i, j)))
         grid_sp6 = grid_sp_h2*grid_sp_h2*grid_sp_h2
         leith_bi_scale = c_leith_bi_local*grid_sp6*inv_pi6
         ! ∇²ζ at SW corner Bu(i,j).
         del2_a = ((vort_corner(i + 1, j, k) + vort_corner(i - 1, j, k)) - &
                   2.0_wp*vort_corner(i, j, k))/dx2q(i, j) + &
                  ((vort_corner(i, j + 1, k) + vort_corner(i, j - 1, k)) - &
                   2.0_wp*vort_corner(i, j, k))/dy2q(i, j)
         ! ∇²ζ at SE corner Bu(i+1,j).
         del2_b = ((vort_corner(i + 2, j, k) + vort_corner(i, j, k)) - &
                   2.0_wp*vort_corner(i + 1, j, k))/dx2q(i + 1, j) + &
                  ((vort_corner(i + 1, j + 1, k) + vort_corner(i + 1, j - 1, k)) - &
                   2.0_wp*vort_corner(i + 1, j, k))/dy2q(i + 1, j)
         del2_face = 0.5_wp*(del2_a + del2_b)
         A_raw = leith_bi_scale*abs(del2_face)
         nu4_face_y(i, j, k) = min(nu4_max_local, max(nu4_bg_local, A_raw))
      end do
      do concurrent(k=1:nz, j=2:ny)
         nu4_face_y(1, j, k) = nu4_face_y(2, j, k)
         nu4_face_y(nx, j, k) = nu4_face_y(nx - 1, j, k)
      end do
      do concurrent(k=1:nz, i=1:nx)
         nu4_face_y(i, 1, k) = nu4_bg_local
         nu4_face_y(i, ny + 1, k) = nu4_bg_local
      end do
   end subroutine lm_leith_bi_face_impl

   pure subroutine lm_lat_floor_impl(nx, ny, nz, ah_bg_local, seed_bg, kh_floor_x, kh_floor_y, &
                                     ah_face_x, ah_face_y)
      !! Latitude-floor max-combine of `ocean_lateral_mix_compute_lat_floor`.
      !! Flat explicit-shape impl: with the loops indexing `this%`/`metrics%`/`ms%` components, ifx
      !! re-maps the parent object on every launch (cost grows with its mapped components).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: ah_bg_local
      logical, intent(in) :: seed_bg
      real(wp), intent(in) :: kh_floor_x(nx + 1, ny)
      real(wp), intent(in) :: kh_floor_y(nx, ny + 1)
      real(wp), intent(inout) :: ah_face_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: ah_face_y(nx, ny + 1, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=1:nx + 1)
         if (seed_bg) then
            ah_face_x(i, j, k) = max(ah_bg_local, kh_floor_x(i, j))
         else
            ah_face_x(i, j, k) = max(ah_face_x(i, j, k), kh_floor_x(i, j))
         end if
      end do
      do concurrent(k=1:nz, j=1:ny + 1, i=1:nx)
         if (seed_bg) then
            ah_face_y(i, j, k) = max(ah_bg_local, kh_floor_y(i, j))
         else
            ah_face_y(i, j, k) = max(ah_face_y(i, j, k), kh_floor_y(i, j))
         end if
      end do
   end subroutine lm_lat_floor_impl

   pure subroutine lm_vel_scale_impl(nx, ny, nz, vel_scale_local, ah_bg_local, ah_max_local, &
                                     seed_bg, dxT, dyT, u_face_x_layer, v_face_y_layer, ah_face_x, &
                                     ah_face_y)
      !! Live velocity-scale floor of `ocean_lateral_mix_compute_vel_scale`.
      !! Flat explicit-shape impl: with the loops indexing `this%`/`metrics%`/`ms%` components, ifx
      !! re-maps the parent object on every launch (cost grows with its mapped components).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: vel_scale_local, ah_bg_local, ah_max_local
      logical, intent(in) :: seed_bg
      real(wp), intent(in) :: dxT(nx, ny)
      real(wp), intent(in) :: dyT(nx, ny)
      real(wp), intent(in) :: u_face_x_layer(nx + 1, ny, nz)
      real(wp), intent(in) :: v_face_y_layer(nx, ny + 1, nz)
      real(wp), intent(inout) :: ah_face_x(nx + 1, ny, nz)
      real(wp), intent(inout) :: ah_face_y(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: a_vel, l_grid

      ! ---- u-faces (i-1/2, j): A_vel from |u_face_x| ----
      ! Interior faces i=2:nx (the closures' range); L_grid is
      ! the mean of the two adjacent T cells.  Cap and floor as the closures
      ! do.  Wall faces (i=1, i=nx+1) get the background under seeding.
      do concurrent(k=1:nz, j=1:ny, i=2:nx) local(a_vel, l_grid)
         l_grid = 0.5_wp*(sqrt(dxT(i - 1, j)*dyT(i - 1, j)) + sqrt(dxT(i, j)*dyT(i, j)))
         a_vel = min(ah_max_local, vel_scale_local*l_grid*abs(u_face_x_layer(i, j, k)))
         if (seed_bg) then
            ah_face_x(i, j, k) = max(ah_bg_local, a_vel)
         else
            ah_face_x(i, j, k) = max(ah_face_x(i, j, k), a_vel)
         end if
      end do
      do concurrent(k=1:nz, j=1:ny)
         if (seed_bg) then
            ah_face_x(1, j, k) = ah_bg_local
            ah_face_x(nx + 1, j, k) = ah_bg_local
         end if
      end do

      ! ---- v-faces (i, j-1/2): A_vel from |v_face_y| ----
      ! Interior faces j=2:ny; L_grid as on the u-faces.
      do concurrent(k=1:nz, j=2:ny, i=1:nx) local(a_vel, l_grid)
         l_grid = 0.5_wp*(sqrt(dxT(i, j - 1)*dyT(i, j - 1)) + sqrt(dxT(i, j)*dyT(i, j)))
         a_vel = min(ah_max_local, vel_scale_local*l_grid*abs(v_face_y_layer(i, j, k)))
         if (seed_bg) then
            ah_face_y(i, j, k) = max(ah_bg_local, a_vel)
         else
            ah_face_y(i, j, k) = max(ah_face_y(i, j, k), a_vel)
         end if
      end do
      do concurrent(k=1:nz, i=1:nx)
         if (seed_bg) then
            ah_face_y(i, 1, k) = ah_bg_local
            ah_face_y(i, ny + 1, k) = ah_bg_local
         end if
      end do
   end subroutine lm_vel_scale_impl

   subroutine ocean_lateral_mix_compute(grid, metrics, this, ms, &
                                        res_fn_u, res_fn_v)
      !! Dispatcher — runs the compute kernel for the active closure tag.
      !! `LMIX_LEITH`/`LMIX_SMAGORINSKY` → harmonic `ah_face_*`;
      !! `LMIX_LEITH_BIHARM` → biharmonic `nu4_face_*`; `LMIX_BIHARMONIC`
      !! → scalar `nu_4` in the apply step (no per-face fill); `LMIX_NONE`
      !! → no-op.  The independent `smag_ah_active` switch separately
      !! fills `nu4_face_*` from the strain rate.  `this` is optional so
      !! the driver can call unconditionally.  `res_fn_u/v` (optional
      !! VarMix resolution-function fields): when supplied AND
      !! `resoln_scaled_visc`, scale the dynamic coefficients before the
      !! clamps; absent ⇒ unscaled ⇒ bit-identical.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_lateral_mix_t), intent(inout), optional :: this
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in), optional :: res_fn_u(grid%nx_total + 1, grid%ny_total)
      real(wp), intent(in), optional :: res_fn_v(grid%nx_total, grid%ny_total + 1)
      logical :: ran_closure

      if (.not. present(this)) return
      if (.not. this%is_init) return
      ! `ran_closure` tracks whether a flow-aware closure populated the
      ! HARMONIC `ah_face_*` field this step — only LMIX_LEITH/SMAGORINSKY
      ! do (the biharmonic closures fill `nu4_face_*` instead).  It gates
      ! whether the live velocity-scale floor must first seed `ah_bg`.
      ran_closure = .false.
      ! Forward the resolution-function fields straight through; Fortran
      ! 2008+ propagates `present()` across optional dummies, so an absent
      ! actual stays absent in the callee (kernels self-gate on present).
      select case (this%closure)
      case (LMIX_LEITH)
         call ocean_lateral_mix_compute_leith(grid, metrics, this, ms, &
                                              res_fn_u=res_fn_u, res_fn_v=res_fn_v)
         ran_closure = .true.
      case (LMIX_SMAGORINSKY)
         call ocean_lateral_mix_compute_smag(grid, metrics, this, ms, &
                                             res_fn_u=res_fn_u, res_fn_v=res_fn_v)
         ran_closure = .true.
      case (LMIX_LEITH_BIHARM)
         call ocean_lateral_mix_compute_leith_biharm(grid, metrics, this, ms)
      case (LMIX_BIHARMONIC)
         ! Constant biharmonic — driven by the scalar `nu_4` in the
         ! apply step; no flow-aware per-face fill required.
      case default
         ! LMIX_NONE — scalar `nu_h` Laplacian, no flow-aware closure.
      end select
      ! Live velocity-scale floor — max-combined into `ah_face_*`; seed the
      ! background first only when no harmonic closure populated the field.
      if (this%kh_vel_scale_live > 0.0_wp) then
         call ocean_lateral_mix_compute_vel_scale(grid, metrics, this, ms, &
                                                  seed_bg=.not. ran_closure)
      end if
      ! Latitude floor — last of the harmonic floors; seeds only when
      ! neither a closure nor the live velocity floor filled the field.
      if (this%kh_sin_lat > 0.0_wp) then
         call ocean_lateral_mix_compute_lat_floor( &
            this, seed_bg=.not. (ran_closure .or. this%kh_vel_scale_live > 0.0_wp))
      end if
      if (this%smag_ah_active) then
         call ocean_lateral_mix_compute_smag_ah(grid, metrics, this, ms)
      end if
   end subroutine ocean_lateral_mix_compute

   pure function lateral_closure_is_implemented(code) result(ok)
      !! `.true.` iff the closure code has a working dispatcher path (drives the configure-time
      !! fail-loud guard).  Keep in lock-step with the `select case` in `ocean_lateral_mix_compute`.
      integer, intent(in) :: code
      logical :: ok
      select case (code)
      case (LMIX_NONE, LMIX_LEITH, LMIX_SMAGORINSKY, &
            LMIX_BIHARMONIC, LMIX_LEITH_BIHARM)
         ok = .true.
      case default
         ok = .false.
      end select
   end function lateral_closure_is_implemented

   pure function lateral_closure_conflicts_smag_ah(code, smag_ah) result(conflict)
      !! `.true.` iff the closure is `LMIX_LEITH_BIHARM` and `smag_ah` is
      !! on — both would fill `nu4_face_*` and `smag_ah` runs last, so it
      !! would silently overwrite the Leith-biharmonic fill (we do not
      !! max-combine biharmonic closures).  Drives a fail-loud guard.
      integer, intent(in) :: code
      logical, intent(in) :: smag_ah
      logical :: conflict
      conflict = (code == LMIX_LEITH_BIHARM) .and. smag_ah
   end function lateral_closure_conflicts_smag_ah

   pure function leith_biharm_is_inert(code, c_leith_bi) result(inert)
      !! `.true.` iff the Leith-biharmonic closure is selected but its coefficient is <= 0
      !! (fail-loud).  ν₄ is linear in `c_leith_bi`, so `c_leith_bi <= 0` makes the closure a no-op
      !! although biharmonic dissipation was requested.  `.false.` for any other closure (they do not
      !! read `c_leith_bi`).
      integer, intent(in) :: code
      real(wp), intent(in) :: c_leith_bi
      logical :: inert
      inert = (code == LMIX_LEITH_BIHARM) .and. (c_leith_bi <= 0.0_wp)
   end function leith_biharm_is_inert

   pure function harmonic_face_visc_active(code, kh_vel_scale_live, kh_sin_lat) result(active)
      !! `.true.` iff the hvisc Laplacian reads the per-face `ah_face_*` (a harmonic closure or a
      !! live harmonic floor fills it) rather than the scalar `nu_h`.  Anything that edits
      !! `ah_face_*` (MEKE backscatter, `ku_visc_coeff`) is inert otherwise, so its configure guard
      !! keys on this.  **Binding contract**: the `use_face_visc` gate of
      !! `ocean_horizontal_viscosity_compute_tendencies` calls this.
      integer, intent(in) :: code
      real(wp), intent(in) :: kh_vel_scale_live
      real(wp), intent(in) :: kh_sin_lat
      logical :: active
      active = code == LMIX_LEITH .or. code == LMIX_SMAGORINSKY .or. &
               kh_vel_scale_live > 0.0_wp .or. kh_sin_lat > 0.0_wp
   end function harmonic_face_visc_active

   pure function has_biharmonic_backstop(nu_4, smag_ah, smag_bi_const, code, &
                                         c_leith_bi, nu_4_bg) result(ok)
      !! `.true.` iff the configured biharmonic dispatch gives a STRICTLY POSITIVE dissipation
      !! somewhere. Drives the configure-time guard that requires a biharmonic backstop when MEKE
      !! backscatter is on (backscatter feeds a grid-scale mode only a positive biharmonic can
      !! dissipate).
      !!
      !! Trap: a flow-aware closure with a zero coefficient (`c_leith_bi`, `smag_bi_const`) fills
      !! `nu4_face = 0`, no backstop unless its floor `max(nu_4_bg, nu_4)` is positive.
      !!
      !! **Binding contract**: keep in step with `ocean_horizontal_viscosity_compute_tendencies`.
      real(wp), intent(in) :: nu_4
      logical, intent(in) :: smag_ah
      real(wp), intent(in) :: smag_bi_const
      integer, intent(in) :: code
      real(wp), intent(in) :: c_leith_bi
      real(wp), intent(in) :: nu_4_bg
      logical :: ok
      logical :: face_path
      real(wp) :: coeff

      ! `nu_4` dissipates on both paths: as the scalar arm, or as part of the face path's floor.
      ok = (nu_4 > 0.0_wp)
      ! Mirrors the dispatch guard: the flow-aware face path is taken whenever smag_ah is active
      ! or the closure is Leith-biharmonic (mutually exclusive at configure:
      ! `lateral_closure_conflicts_smag_ah`).
      face_path = smag_ah .or. (code == LMIX_LEITH_BIHARM)
      if (face_path) then
         ! nu4_face = clamp(coeff * scale * |strain|, floor, nu4_max): a positive coefficient OR a
         ! positive floor both guarantee nu4_face > 0 somewhere.
         coeff = merge(smag_bi_const, c_leith_bi, smag_ah)
         ok = ok .or. (coeff > 0.0_wp) .or. (nu_4_bg > 0.0_wp)
      end if
   end function has_biharmonic_backstop

   pure function parse_lateral_closure(name) result(code)
      !! Translate an input string into an `LMIX_*` code.  Returns
      !! `LMIX_INVALID` on an unrecognised value (fail loud at configure);
      !! only "none"/"off"/"" map to `LMIX_NONE`.
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("none", "NONE", "off", "OFF", "")
         code = LMIX_NONE
      case ("leith", "LEITH")
         code = LMIX_LEITH
      case ("smag", "SMAG", "smagorinsky", "SMAGORINSKY")
         code = LMIX_SMAGORINSKY
      case ("biharmonic", "BIHARMONIC")
         code = LMIX_BIHARMONIC
      case ("leith_biharm", "LEITH_BIHARM", "leith_biharmonic")
         code = LMIX_LEITH_BIHARM
      case default
         code = LMIX_INVALID
      end select
   end function parse_lateral_closure

   pure function ocean_lateral_mix_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the lateral viscosity slot
      !! (0 when unallocated). One arr_bytes term per array — add a
      !! term here when a new allocatable joins the type.
      class(ocean_lateral_mix_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%ah_face_x) &
               + arr_bytes(this%ah_face_y) &
               + arr_bytes(this%nu4_face_x) &
               + arr_bytes(this%nu4_face_y) &
               + arr_bytes(this%kh_floor_x) &
               + arr_bytes(this%kh_floor_y) &
               + arr_bytes(this%f_max_T) &
               + this%vort_corner%bytes()
   end function ocean_lateral_mix_bytes

end module rdb_ocean_lateral_mix
