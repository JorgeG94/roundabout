!! C-grid Coriolis and horizontal-momentum-advection kernels.
module rdb_coriolis_adv
   !! Holds scheme settings and PV workspaces for the combined
   !! Coriolis-advection kernels. Supported forms include Sadourny
   !! enstrophy-conserving (default), Sadourny energy-conserving, and
   !! the Hollingsworth-Kallen correction.
   use, intrinsic :: iso_fortran_env, only: int64, real64
   use rdb_barotropic_state, only: barotropic_state_t
   use rdb_constants, only: wp, H_DIV_EPS
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_ocean_porous, only: porous_narrow_3d
   use rdb_scratch_3d, only: scratch_3d_buffer_t, &
                             scratch_3d_buffer_enter_data_impl, &
                             scratch_3d_buffer_exit_data_impl
   implicit none
   private

   public :: coriolis_adv_t
   public :: coriolis_adv_compute_tendencies_barotropic
   public :: coriolis_adv_apply_tendencies_barotropic
   public :: coriolis_adv_compute_tendencies
   public :: coriolis_adv_apply_tendencies
   public :: coriolis_adv_compute_tendencies_hk
   public :: coriolis_adv_compute_tendencies_sadourny_energy
   public :: parse_pv_variant
   public :: pv_variant_is_implemented
   public :: bound_coriolis_is_supported
   public :: parse_pv_adv_scheme
   public :: pv_adv_scheme_is_implemented
   public :: pv_adv_required_nghost
   public :: weno3_recon, weno5_recon, weno7_recon

   ! PV-scheme variant tags. `AL81` is reserved; Sadourny
   ! enstrophy-conserving is the default.
   integer, parameter, public :: PV_VARIANT_SADOURNY = 1
      !! Sadourny enstrophy-conserving — the default.
   integer, parameter, public :: PV_VARIANT_AL81 = 2
      !! Reserved Arakawa-Lamb 1981 variant; rejected by config validation.
   integer, parameter, public :: PV_VARIANT_SADOURNY_HK = 3
      !! Sadourny + Arakawa-Hsu (1990) "HK correction" — wider
      !! 3-corner stencil; suppresses the Hollingsworth-Källén
      !! instability that biases vanilla Sadourny at eddy-resolving
      !! resolutions.  Implemented in
      !! `coriolis_adv_compute_tendencies_hk`.
   integer, parameter, public :: PV_VARIANT_SADOURNY_ENERGY = 4
      !! Sadourny 1975 ENERGY-conserving (MOM6's `SADOURNY75_ENERGY`). Same stencil as the enstrophy
      !! form, but the PV is grouped per corner with its own v-fluxes:
      !!   ENSTRO: CAu = 0.5·avg(q_N, q_S) · avg(v_NW, v_NE, v_SW, v_SE)
      !!   ENERGY: CAu = 0.5·[q_N · 0.5·(v_NW + v_NE) + q_S · 0.5·(v_SW + v_SE)]
      !! Conserves total kinetic energy (the enstrophy form conserves squared vorticity). ENSTRO
      !! dissipates v at asymmetric WBC fronts; ENERGY preserves it. Engaged via
      !! `ocean_coriolis_form = "sadourny_energy"`.
   integer, parameter, public :: PV_VARIANT_INVALID = -1
      !! Sentinel returned by `parse_pv_variant` for an unrecognised
      !! string. Distinct from the reserved `PV_VARIANT_AL81`; both are
      !! rejected by `pv_variant_is_implemented`, allowing callers to
      !! distinguish an invalid name from an unsupported variant.

   ! PV face-interpolation scheme (orthogonal to PV_VARIANT_*): how the corner absolute vorticity
   ! reaches the velocity faces in the Sadourny enstrophy path. `centered` (default) is the 2-point
   ! corner average (bit-identical). `weno{3,5,7}` use an essentially non-oscillatory, upwind-biased
   ! reconstruction (MOM6 CoriolisAdv WENO-VI, Large et al. WENO-Z weights). The halo must be the
   ! stencil radius + 1 (`pv_adv_required_nghost`, fail-loud at configure); weno5/weno7 need
   ! nghost>=4/5, while weno3 and centered keep the nghost>=2 baseline.
   integer, parameter, public :: PV_ADV_CENTERED = 0
      !! 2-point corner average (default; preserves the centered scheme).
   integer, parameter, public :: PV_ADV_WENO3 = 1
      !! 3rd-order WENO-Z PV reconstruction (MOM6 WENOVI3RD, radius 2).
   integer, parameter, public :: PV_ADV_WENO5 = 2
      !! 5th-order WENO-Z PV reconstruction (MOM6 WENOVI5TH, radius 3 =>
      !! nghost>=4, radius + 1).
   integer, parameter, public :: PV_ADV_WENO7 = 3
      !! 7th-order WENO-Z PV reconstruction (MOM6 WENOVI7TH, radius 4 =>
      !! nghost>=5, radius + 1).
   integer, parameter, public :: PV_ADV_INVALID = -1
      !! Sentinel for an unrecognised string (fail-loud, mirrors
      !! `PV_VARIANT_INVALID`).

   real(wp), parameter :: PV_WENO_EPS_REL = 1.0e-20_wp
      !! MOM6 `fac_fn` guard threshold: a smoothness indicator `b` with
      !! `|b| <= PV_WENO_EPS_REL*tau` is treated as degenerate (that stencil
      !! dominates, factor -> PV_WENO_FAC_DEGEN).  Matches MOM6's implicit
      !! (no additive-epsilon) WENO-Z regulariser exactly.
   real(wp), parameter :: PV_WENO_FAC_DEGEN = &
                          real(min(1.0e40_real64, sqrt(real(huge(1.0_wp), real64))), wp)
      !! Degenerate-stencil nonlinear factor (MOM6's literal `1.0e40`; capped at
      !! `sqrt(huge)` when `wp` is single, where 1e40 overflows).

   real(wp), parameter :: CORIOLIS_H_MIN_PV = 1.0e-12_wp
      !! Floor for the corner-h divide in the PV construction (shared by the
      !! energy/hk impls and the BOUND_CORIOLIS abs_vort recovery so the
      !! recomputed `h_corner` matches the pass-2 value bit-for-bit).
   real(wp), parameter :: PV_VOL_NEGLECT = 1.0e-20_wp
      !! Roundabout analogue of MOM6's `vol_neglect`
      !! (`H_subroundoff·(1e-4 m)²`): a corner VOLUME so small it is pure 1/0
      !! armor, NOT a physical floor.  Used only under `corner_h="mom6_area"`
      !! in `q = abs_vort·Area_q/(hArea_q + PV_VOL_NEGLECT)`.  Unlike the
      !! `cell_mean` path's `CORIOLIS_H_MIN_PV` thickness cap, this does NOT
      !! bound `q` at a vanishing corner — matching MOM6.
   integer, parameter, public :: CORNER_H_CELL_MEAN = 0
      !! `corner_h="cell_mean"` (default): wet-area 4-cell mean, `H_MIN_PV`-capped.
   integer, parameter, public :: CORNER_H_MOM6_AREA = 1
      !! `corner_h="mom6_area"`: MOM6 `q = abs_vort·Area_q/(hArea_q + vol_neglect)`.

   type :: coriolis_adv_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.  Prefer this to
         !! `allocated(...)` — tracks GPU device attachment too.
      integer :: pv_variant = PV_VARIANT_SADOURNY
         !! Active PV/Coriolis scheme variant.  Defaults to Sadourny;
         !! set to `PV_VARIANT_SADOURNY_HK` to engage the Arakawa-Hsu
         !! correction.  Driven from `[ocean.coriolis]
         !! form` via `parse_pv_variant`.
      logical :: use_hk_correction = .false.
         !! Convenience flag mirroring `pv_variant == SADOURNY_HK`.
         !! Diagnostic only — the dispatch in `ocean_dyn` reads
         !! `pv_variant` directly.
      integer :: pv_adv_scheme = PV_ADV_CENTERED
         !! PV face-interpolation scheme (orthogonal to `pv_variant`):
         !! `PV_ADV_CENTERED` (default, 2-pt corner average -> bit-identical)
         !! or `PV_ADV_WENO{3,5,7}` (upwind-biased WENO-Z reconstruction of the
         !! corner absolute vorticity onto the faces in the Sadourny path).
         !! Driven from `[ocean.coriolis] pv_adv_scheme` via
         !! `parse_pv_adv_scheme`; weno5/weno7 require nghost>=4/5
         !! (`pv_adv_required_nghost`).
      logical :: weno_velocity_smooth = .false.
         !! `[ocean.coriolis] weno_velocity_smooth` (MOM6
         !! `WENO_VELOCITY_SMOOTH`, default off): when on, the WENO
         !! smoothness indicators are computed from the tangential velocity
         !! rather than the vorticity.  Off = vorticity-based (MOM6 default).
      logical :: state_fluxes = .false.
         !! `[ocean.coriolis] use_state_fluxes` — mass-consistent
         !! CorAdCalc.  Config guarantees `form="sadourny_energy"` +
         !! `split_scheme="pred_corr"`; the dyn driver forwards it to
         !! `coriolis_adv_compute_tendencies(use_state_fluxes=)` in the
         !! CORRECTOR stage only (the predictor keeps the recompute —
         !! its continuity has not run yet this step).
      logical :: no_slip = .false.
         !! Lateral boundary condition at coasts (spec §14 C1).
         !! `.false.` (default) = FREE-SLIP: the corner relative
         !! vorticity is multiplied by `wet_q` so a land corner
         !! contributes zero rel-vort (tangential velocity free at the
         !! wall, MOM6's free-slip closure).  `.true.` = NO-SLIP:
         !! the factor becomes `2 - wet_q` (image vorticity, MOM6's no-slip).
         !! Set from `[ocean.hvisc] no_slip` (shared with the lateral
         !! strain).  All-wet ⇒ `wet_q≡1` ⇒ factor `≡1` ⇒ bit-identical.
      logical :: hk_pair_floor = .false.
         !! Run the `sadourny_hk` PAIR-FLOORED passes (pair coefficient inlined in passes 5f/6f)
         !! even with `[vcoord] zfixed_closed_faces` off. Latched at setup for coordinates with
         !! STATIC bed fillers (`z_fixed`, `zstar`, `zstar_full`): over a stepped bed an open face
         !! pairs a live cell with a filler, so the HK cross pair meets a filler corner (`h_corner ~
         !! 1e-4 m`). The floor is inactive where no cell outweighs the other three of its corner,
         !! so a flat bed stays bit-identical. Off (default) for every other coordinate.
      integer :: corner_h_variant = CORNER_H_CELL_MEAN
         !! PV corner-thickness construction (energy scheme).
         !! `CORNER_H_CELL_MEAN` (default, bit-identical) — wet-area 4-cell
         !! mean, `CORIOLIS_H_MIN_PV`-capped.  `CORNER_H_MOM6_AREA` — MOM6's
         !! `q = abs_vort·Area_q/(hArea_q + PV_VOL_NEGLECT)`.  The two are
         !! algebraically identical above the floor; they differ only in the
         !! vanishing-thickness guard.  Set from `[ocean.coriolis] corner_h`
         !! at setup (config fail-loud on non-energy forms); read host-side
         !! into a local flag in the kernel.
      logical :: bound_coriolis = .false.
         !! MOM6 `BOUND_CORIOLIS`.  When
         !! `.true.` (energy scheme, or enstrophy `sadourny` with centred PV
         !! interpolation — `[ocean.coriolis] bound_coriolis`, config
         !! fail-loud on any other form) the Coriolis term is
         !! clamped into the range of the four neighbouring `(f+ζ)·v`
         !! velocity-form estimates BEFORE the KE-gradient subtraction, capping
         !! the thin-layer `q·vh` blow-up.  Read host-side into a local flag in
         !! the kernel; default `.false.` ⇒ untaken branch ⇒ bit-identical.

      ! ---- Coriolis parameter field ----
      ! `f_corner` holds f at C-grid corners (SW corner of cell
      ! (i, j) sits at position (i-1/2, j-1/2)).  Both kernels read
      ! it here and average to the relevant face.  Shape (nx+1, ny+1).
      !
      ! Initialised to `f_0` everywhere by `init`; switch to a
      ! `f = f_0 + beta * (y - y_ref)` profile via
      ! `coriolis_adv_set_beta_plane`.  For an f-plane just leave
      ! `f_0` at the desired value and skip the beta call.
      real(wp), allocatable :: f_corner(:, :)
         !! Coriolis parameter (1/s) at C-grid corners, shape
         !! (nx+1, ny+1).
      real(wp) :: f_0 = 0.0_wp
         !! f-plane baseline.  `init` fills `f_corner = f_0`; later
         !! re-population (`set_beta_plane`) overrides on a per-
         !! corner basis.
      real(wp) :: beta = 0.0_wp
         !! Meridional gradient `df/dy` (1/(s·m)).  Diagnostic /
         !! convenience storage — the field-of-record is `f_corner`.

      ! ---- Per-step scratch ----
      type(scratch_3d_buffer_t) :: q_corner
         !! Sadourny path: relative vorticity ζ at corners.
         !! HK path: per-mass PV q = (f + ζ) / h_at_corner at corners.
         !! Both kernels write-then-read this in a single call so the
         !! repurposing is safe — they never coexist within one stage.
      type(scratch_3d_buffer_t) :: ke_centre
         !! Kinetic energy at cell centres for the gradient(KE) form.
      type(scratch_3d_buffer_t) :: pv_flux_x
         !! du/dt at east faces.
      type(scratch_3d_buffer_t) :: pv_flux_y
         !! dv/dt at north faces.
      type(scratch_3d_buffer_t) :: mass_flux_u
         !! HK path: u_face_x * h_at_u_face (mass flux per face) at
         !! east faces.  Same shape as `pv_flux_x` — (nx+1, ny, nz).
         !! Unused by the Sadourny path; allocated regardless so the
         !! lifecycle is uniform.
      type(scratch_3d_buffer_t) :: mass_flux_v
         !! HK path: v_face_y * h_at_v_face at north faces.  Shape
         !! (nx, ny+1, nz).  Same usage caveat as `mass_flux_u`.
   contains
      procedure, non_overridable :: init => coriolis_adv_init
      procedure, non_overridable :: destroy => coriolis_adv_destroy
      procedure, non_overridable :: enter_data => coriolis_adv_enter_data
      procedure, non_overridable :: exit_data => coriolis_adv_exit_data
      procedure, non_overridable :: set_beta_plane => coriolis_adv_set_beta_plane
      procedure, non_overridable :: bytes => coriolis_adv_bytes
   end type coriolis_adv_t

contains

   subroutine coriolis_adv_init(this, grid, nz_ml)
      !! Allocate the 4 scratch buffers sized at
      !! (nx_face / ny_face / corner, nz).  Default nz=1 covers the
      !! barotropic kernel; passing `nz_ml` sizes them for the
      !! multilayer kernel.  Same backward-compatible pattern as
      !! `continuity_init`.
      class(coriolis_adv_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = 1
      if (present(nz_ml)) nz = nz_ml

      ! Corner-located: (nx+1, ny+1, nz)
      call this%q_corner%init(nx + 1, ny + 1, nz, "coriolis_adv_q_corner")
      ! Cell-centred: (nx, ny, nz)
      call this%ke_centre%init(nx, ny, nz, "coriolis_adv_ke_centre")
      ! East-face: (nx+1, ny, nz) — same shape as u_face_x_layer
      call this%pv_flux_x%init(nx + 1, ny, nz, "coriolis_adv_pv_flux_x")
      ! North-face: (nx, ny+1, nz) — same shape as v_face_y_layer
      call this%pv_flux_y%init(nx, ny + 1, nz, "coriolis_adv_pv_flux_y")
      ! HK mass fluxes — same shapes as pv_flux_x / pv_flux_y.
      call this%mass_flux_u%init(nx + 1, ny, nz, "coriolis_adv_mass_flux_u")
      call this%mass_flux_v%init(nx, ny + 1, nz, "coriolis_adv_mass_flux_v")

      ! Coriolis parameter at corners, initialised to f_0 everywhere.
      allocate (this%f_corner(nx + 1, ny + 1), source=this%f_0)

      this%is_init = .true.
   end subroutine coriolis_adv_init

   subroutine coriolis_adv_destroy(this)
      class(coriolis_adv_t), intent(inout) :: this
      this%is_init = .false.
      call this%q_corner%destroy()
      call this%ke_centre%destroy()
      call this%pv_flux_x%destroy()
      call this%pv_flux_y%destroy()
      call this%mass_flux_u%destroy()
      call this%mass_flux_v%destroy()
      if (allocated(this%f_corner)) deallocate (this%f_corner)
   end subroutine coriolis_adv_destroy

   subroutine coriolis_adv_enter_data(this)
      ! Bare `copyin(this)` removed (stack-descriptor map → AMD cross-slot
      ! overlap; see ocean_surfstress_enter_data).  f_corner + the scratch
      ! buffers attach below; cor-descriptor presence (so DCs reading
      ! cor%f_corner(i,j) don't per-launch memcpy) comes from the root
      ! copyin(state) in ocean_state_enter_data.  A V100 A/B with copyin(this)
      ! gone is bit-identical and faster overall, so the root copy covers it.
      class(coriolis_adv_t), intent(inout) :: this
      select type (this)
      type is (coriolis_adv_t)
         call coriolis_adv_enter_data_impl(this)
      end select
   end subroutine coriolis_adv_enter_data

   subroutine coriolis_adv_enter_data_impl(this)
      type(coriolis_adv_t), intent(inout) :: this
      ! f_corner first: on ifx a member map maps the whole of `this`, which may not
      ! extend over the scratch buffers already mapped below.
      !$acc enter data copyin(this%f_corner)
      call scratch_3d_buffer_enter_data_impl(this%q_corner)
      call scratch_3d_buffer_enter_data_impl(this%ke_centre)
      call scratch_3d_buffer_enter_data_impl(this%pv_flux_x)
      call scratch_3d_buffer_enter_data_impl(this%pv_flux_y)
      call scratch_3d_buffer_enter_data_impl(this%mass_flux_u)
      call scratch_3d_buffer_enter_data_impl(this%mass_flux_v)
   end subroutine coriolis_adv_enter_data_impl

   subroutine coriolis_adv_exit_data(this)
      class(coriolis_adv_t), intent(inout) :: this
      select type (this)
      type is (coriolis_adv_t)
         call coriolis_adv_exit_data_impl(this)
      end select
   end subroutine coriolis_adv_exit_data

   subroutine coriolis_adv_exit_data_impl(this)
      type(coriolis_adv_t), intent(inout) :: this
      call scratch_3d_buffer_exit_data_impl(this%q_corner)
      call scratch_3d_buffer_exit_data_impl(this%ke_centre)
      call scratch_3d_buffer_exit_data_impl(this%pv_flux_x)
      call scratch_3d_buffer_exit_data_impl(this%pv_flux_y)
      call scratch_3d_buffer_exit_data_impl(this%mass_flux_u)
      call scratch_3d_buffer_exit_data_impl(this%mass_flux_v)
      !$acc exit data delete(this%f_corner)  ! last: it was mapped first
   end subroutine coriolis_adv_exit_data_impl

   subroutine coriolis_adv_set_beta_plane(this, grid, f_0, beta, y_ref)
      !! Populate `f_corner` with a beta-plane profile `f(y) = f_0 + beta * (y - y_ref)`. The SW
      !! corner of cell (i, j) sits at `y = (j - 1 - nghost) * dy`. The caller picks `y_ref`
      !! (typically the domain centre). Also records `f_0` and `beta` on the type. Call after `init`
      !! (`f_corner` allocated) and before `enter_data` on GPU (or follow with a host-to-device
      !! update if already mapped).
      class(coriolis_adv_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: f_0, beta, y_ref

      integer :: i, j, nx, ny
      real(wp) :: y

      nx = grid%nx_total
      ny = grid%ny_total
      this%f_0 = f_0
      this%beta = beta

      do j = 1, ny + 1
         y = real(j - 1 - grid%nghost, wp)*grid%dy
         do i = 1, nx + 1
            this%f_corner(i, j) = f_0 + beta*(y - y_ref)
         end do
      end do
   end subroutine coriolis_adv_set_beta_plane

   pure subroutine coriolis_adv_compute_tendencies_barotropic(grid, metrics, this, bs)
      !! Sadourny (1975) energy-conserving Coriolis + horizontal momentum advection on the
      !! barotropic C-grid state: du/dt = +(zeta+f)·v_at_u - d/dx(KE), dv/dt = -(zeta+f)·u_at_v -
      !! d/dy(KE), with KE at cell centres from the four surrounding face velocities (1/4 form).
      !! Walls: zeta uses a zero fallback at outer corners; domain-wall face tendencies are zeroed.
      !! Loop order is j-then-i for NVHPC GPU coalescing.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(coriolis_adv_t), intent(inout) :: this
      type(barotropic_state_t), intent(in) :: bs

      integer :: nx, ny, nzb
      real(wp) :: ns

      nx = grid%nx_total
      ny = grid%ny_total
      ! Slip selector (C1): ns=0 ⇒ factor=wet_q (free-slip); ns=1 ⇒
      ! factor=2-wet_q (no-slip image vorticity).  Branchless per corner.
      ns = merge(1.0_wp, 0.0_wp, this%no_slip)

      nzb = size(this%q_corner%data, 3)
      call cb_tendencies_impl(nx, ny, nzb, ns, bs%u_face_x, bs%v_face_y, bs%h, metrics%wet_q, &
                              metrics%dyCv, metrics%dxCu, metrics%iareaBu, metrics%iareaT, &
                              metrics%areaCu, metrics%areaCv, metrics%idxCu, metrics%idyCv, &
                              this%f_corner, this%q_corner%data, this%ke_centre%data, &
                              this%pv_flux_x%data, this%pv_flux_y%data)
   end subroutine coriolis_adv_compute_tendencies_barotropic

   pure subroutine cb_tendencies_impl(nx, ny, nzb, ns, u_face_x, v_face_y, h, wet_q, dyCv, dxCu, &
                                      iareaBu, iareaT, areaCu, areaCv, idxCu, idyCv, f_corner, &
                                      q_corner, ke_centre, pv_flux_x, pv_flux_y)
      !! Passes 1-3 of `coriolis_adv_compute_tendencies_barotropic` (k = 1 slice of the buffers).
      !! Flat explicit-shape impl of `coriolis_adv_compute_tendencies_barotropic`: with the loops indexing
      !! `this%`/`metrics%` components, ifx re-maps the parent object
      !! on every launch (cost grows with its mapped components).
      integer, intent(in) :: nx, ny, nzb
         !! `nzb`: depth of the scratch buffers (only k = 1 is touched).
      real(wp), intent(in) :: ns
      real(wp), intent(in) :: u_face_x(nx + 1, ny), v_face_y(nx, ny + 1), h(nx, ny)
      real(wp), intent(in) :: wet_q(nx + 1, ny + 1), dyCv(nx, ny + 1), dxCu(nx + 1, ny)
      real(wp), intent(in) :: iareaBu(nx + 1, ny + 1), iareaT(nx, ny)
      real(wp), intent(in) :: areaCu(nx + 1, ny), areaCv(nx, ny + 1)
      real(wp), intent(in) :: idxCu(nx + 1, ny), idyCv(nx, ny + 1), f_corner(nx + 1, ny + 1)
      real(wp), intent(inout) :: q_corner(nx + 1, ny + 1, nzb), ke_centre(nx, ny, nzb)
      real(wp), intent(inout) :: pv_flux_x(nx + 1, ny, nzb), pv_flux_y(nx, ny + 1, nzb)
      integer :: i, j
      real(wp) :: v_at_u, u_at_v, zeta_at_u, zeta_at_v
      real(wp) :: f_at_u, f_at_v, ke_grad_x, ke_grad_y
      real(wp) :: h_vf_SW, h_vf_NW, h_vf_SE, h_vf_NE
      real(wp) :: h_uf_SW, h_uf_NW, h_uf_SE, h_uf_NE
      real(wp) :: vh_sum, uh_sum, h_eff_sum

      ! ---- Pass 1: relative vorticity at SW corners (circulation/area) ----
      ! Inline twin of `rdb_rvc_zeta_corner` (shared_module_utilities/rdb_rel_vort_corner.inc, read
      ! by the `vorticity_z` diag): keep in step. Curvilinear circulation form (design §2):
      !   zeta(i,j) = ( v(i,j)·dyCv(i,j) - v(i-1,j)·dyCv(i-1,j)
      !               - (u(i,j)·dxCu(i,j) - u(i,j-1)·dxCu(i,j-1)) ) · iareaBu(i,j)
      ! Interior corners i=2..nx, j=2..ny; outer corners get zero (no cell across the wall).
      ! Multiplied by the slip factor `(1-2·ns)·wet_q + 2·ns` (C1); planetary f is added later,
      ! unmasked. Interior land corners are zeroed like the domain-wall corners.
      do concurrent(j=2:ny, i=2:nx)
         q_corner(i, j, 1) = &
            ((1.0_wp - 2.0_wp*ns)*wet_q(i, j) + 2.0_wp*ns)* &
            ((v_face_y(i, j)*dyCv(i, j) - v_face_y(i - 1, j)*dyCv(i - 1, j)) - &
             (u_face_x(i, j)*dxCu(i, j) - u_face_x(i, j - 1)*dxCu(i, j - 1)))* &
            iareaBu(i, j)
      end do
      ! Outer-corner fallback: zero vorticity at the boundary.
      do concurrent(j=1:ny + 1)
         q_corner(1, j, 1) = 0.0_wp
         q_corner(nx + 1, j, 1) = 0.0_wp
      end do
      do concurrent(i=1:nx + 1)
         q_corner(i, 1, 1) = 0.0_wp
         q_corner(i, ny + 1, 1) = 0.0_wp
      end do

      ! ---- Pass 2: kinetic energy at cell centres (area-weighted) ----
      ! KE_centre(i,j) = 0.25·iareaT·( areaCu(i)·u(i)² + areaCu(i+1)·u(i+1)²
      !                              + areaCv(j)·v(j)² + areaCv(j+1)·v(j+1)² )
      ! On uniform metrics areaCu=areaCv=areaT, iareaT=1/areaT, so this
      ! reduces to the simple 0.25·(u²+u²+v²+v²) form bitwise.
      do concurrent(j=1:ny, i=1:nx)
         ke_centre(i, j, 1) = 0.25_wp*iareaT(i, j)*( &
                              (areaCu(i, j)*u_face_x(i, j)**2 + &
                               areaCu(i + 1, j)*u_face_x(i + 1, j)**2) + &
                              (areaCv(i, j)*v_face_y(i, j)**2 + &
                               areaCv(i, j + 1)*v_face_y(i, j + 1)**2))
      end do

      ! ---- Pass 3a: du/dt at interior east faces ----
      ! Thickness-weighted v at the u-face: average `bs%mass_flux_y`
      ! (= v · h_face) over the 4 abutting v-faces, divide by the
      ! sum of the v-face thicknesses.  See the multilayer kernel
      ! comment for the rationale — same form, dropped k axis.
      ! For uniform h this is bit-identical to the simple 4-point
      ! velocity average.
      do concurrent(j=1:ny, i=2:nx) &
         local(f_at_u, h_vf_SW, h_vf_NW, h_vf_SE, h_vf_NE, &
               vh_sum, h_eff_sum)
         h_vf_SW = 0.5_wp*(h(i - 1, max(1, j - 1)) + h(i - 1, j))
         h_vf_NW = 0.5_wp*(h(i - 1, j) + h(i - 1, min(ny, j + 1)))
         h_vf_SE = 0.5_wp*(h(i, max(1, j - 1)) + h(i, j))
         h_vf_NE = 0.5_wp*(h(i, j) + h(i, min(ny, j + 1)))
         vh_sum = (v_face_y(i - 1, j)*h_vf_SW + v_face_y(i - 1, j + 1)*h_vf_NW) + &
                  (v_face_y(i, j)*h_vf_SE + v_face_y(i, j + 1)*h_vf_NE)
         h_eff_sum = (h_vf_SW + h_vf_NW) + (h_vf_SE + h_vf_NE)
         if (h_eff_sum > 0.0_wp) then
            v_at_u = vh_sum/h_eff_sum
         else
            v_at_u = 0.0_wp
         end if
         zeta_at_u = 0.5_wp*(q_corner(i, j, 1) + &
                             q_corner(i, j + 1, 1))
         f_at_u = 0.5_wp*(f_corner(i, j) + f_corner(i, j + 1))
         ke_grad_x = (ke_centre(i, j, 1) - &
                      ke_centre(i - 1, j, 1))*idxCu(i, j)
         pv_flux_x(i, j, 1) = (zeta_at_u + f_at_u)*v_at_u - ke_grad_x
      end do
      do concurrent(j=1:ny)
         pv_flux_x(1, j, 1) = 0.0_wp
         pv_flux_x(nx + 1, j, 1) = 0.0_wp
      end do

      ! ---- Pass 3b: dv/dt at interior north faces ----
      do concurrent(j=2:ny, i=1:nx) &
         local(f_at_v, h_uf_SW, h_uf_NW, h_uf_SE, h_uf_NE, &
               uh_sum, h_eff_sum)
         h_uf_SW = 0.5_wp*(h(max(1, i - 1), j - 1) + h(i, j - 1))
         h_uf_SE = 0.5_wp*(h(i, j - 1) + h(min(nx, i + 1), j - 1))
         h_uf_NW = 0.5_wp*(h(max(1, i - 1), j) + h(i, j))
         h_uf_NE = 0.5_wp*(h(i, j) + h(min(nx, i + 1), j))
         uh_sum = (u_face_x(i, j - 1)*h_uf_SW + u_face_x(i + 1, j - 1)*h_uf_SE) + &
                  (u_face_x(i, j)*h_uf_NW + u_face_x(i + 1, j)*h_uf_NE)
         h_eff_sum = (h_uf_SW + h_uf_SE) + (h_uf_NW + h_uf_NE)
         if (h_eff_sum > 0.0_wp) then
            u_at_v = uh_sum/h_eff_sum
         else
            u_at_v = 0.0_wp
         end if
         zeta_at_v = 0.5_wp*(q_corner(i, j, 1) + &
                             q_corner(i + 1, j, 1))
         f_at_v = 0.5_wp*(f_corner(i, j) + f_corner(i + 1, j))
         ke_grad_y = (ke_centre(i, j, 1) - &
                      ke_centre(i, j - 1, 1))*idyCv(i, j)
         pv_flux_y(i, j, 1) = -(zeta_at_v + f_at_v)*u_at_v - ke_grad_y
      end do
      do concurrent(i=1:nx)
         pv_flux_y(i, 1, 1) = 0.0_wp
         pv_flux_y(i, ny + 1, 1) = 0.0_wp
      end do
   end subroutine cb_tendencies_impl

   subroutine coriolis_adv_compute_tendencies(grid, metrics, this, ms, u_src, v_src, h_src, &
                                              use_state_fluxes)
      !! Per-layer Coriolis + advection dispatcher: routes on `this%pv_variant` to `_hk`
      !! (Arakawa-Hsu 1990), `_sadourny_energy` (MOM6 SADOURNY75_ENERGY transport form) or
      !! `_sadourny` (enstrophy, default). Tests call the variant kernels directly.
      !!
      !! `use_state_fluxes` (optional, default .false.): use the continuity-renormalised
      !! `ms%mass_flux_*_layer` transports instead of the kernel's `u*h_face` recompute. Only the
      !! `sadourny_energy` form honours it (config fail-loud enforces this).
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(coriolis_adv_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      ! assumed-shape-ok: outer-shim passthrough, resolved to explicit-shape
      ! dummies in the variant bodies; never indexed here.
      real(wp), intent(in), optional :: u_src(:, :, :), v_src(:, :, :), h_src(:, :, :)
         !! Optional velocity/thickness source override (SPEC §4 S3,
         !! `split_scheme = "pred_corr"`): the driver passes the step
         !! time-means `ms%u_av_layer` / `v_av_layer` / `h_av_layer` so the
         !! Coriolis-advection tendency is evaluated on the MOM6 `u_av`
         !! family, never the prognostic (MOM6's `CorAdCalc(u_av, v_av,
         !! h_av, ...)`).  All three must be
         !! passed together.  Absent ⇒ prognostic arrays, bit-identical.
      logical, intent(in), optional :: use_state_fluxes

      logical :: usf

      usf = .false.
      if (present(use_state_fluxes)) usf = use_state_fluxes

      if (present(u_src)) then
         if (this%pv_variant == PV_VARIANT_SADOURNY_HK) then
            call coriolis_adv_compute_tendencies_hk(grid, metrics, this, ms, &
                                                    u_src, v_src, h_src)
         else if (this%pv_variant == PV_VARIANT_SADOURNY_ENERGY) then
            call coriolis_adv_compute_tendencies_sadourny_energy(grid, metrics, this, ms, &
                                                                 u_src, v_src, h_src, &
                                                                 use_state_fluxes=usf)
         else
            call coriolis_adv_compute_tendencies_sadourny(grid, metrics, this, ms, &
                                                          u_src, v_src, h_src)
         end if
      else if (this%pv_variant == PV_VARIANT_SADOURNY_HK) then
         call coriolis_adv_compute_tendencies_hk(grid, metrics, this, ms, &
                                                 ms%u_face_x_layer, ms%v_face_y_layer, ms%h_layer)
      else if (this%pv_variant == PV_VARIANT_SADOURNY_ENERGY) then
         call coriolis_adv_compute_tendencies_sadourny_energy(grid, metrics, this, ms, &
                                                              ms%u_face_x_layer, ms%v_face_y_layer, ms%h_layer, &
                                                              use_state_fluxes=usf)
      else
         call coriolis_adv_compute_tendencies_sadourny(grid, metrics, this, ms, &
                                                       ms%u_face_x_layer, ms%v_face_y_layer, ms%h_layer)
      end if
   end subroutine coriolis_adv_compute_tendencies

   pure subroutine coriolis_adv_compute_tendencies_sadourny(grid, metrics, this, ms, u, v, h)
      !! Per-layer Sadourny Coriolis + advection tendency: the barotropic algorithm with a k-axis on
      !! every loop. Each k-slice is independent, so kernels parallelise over (k, j, i). f is read
      !! from `this%f_corner` (uniform `f_0` by default; `this%set_beta_plane` switches to a
      !! beta-plane profile).
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(coriolis_adv_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: u(grid%nx_total + 1, grid%ny_total, ms%nz_ml)
         !! Face-velocity / thickness source arrays (outer-shim; the
         !! dispatcher forwards either the prognostic components or the
         !! `u_av` time-mean family under `split_scheme = "pred_corr"`).
      real(wp), intent(in) :: v(grid%nx_total, grid%ny_total + 1, ms%nz_ml)
      real(wp), intent(in) :: h(grid%nx_total, grid%ny_total, ms%nz_ml)

      integer :: nx, ny, nz, pv_scheme
      real(wp) :: ns
      logical :: do_bound

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      ! BOUND_CORIOLIS host flag (read once; clamp branches untaken when off
      ! => bit-identical).  Centred PV interpolation only (config-guaranteed).
      do_bound = this%bound_coriolis
      ! Hoist the loop-invariant PV face-interp scheme to a plain scalar so
      ! the do-concurrent kernels never touch a derived-type component.
      pv_scheme = this%pv_adv_scheme
      ns = merge(1.0_wp, 0.0_wp, this%no_slip)

      call cs_tendencies_impl(nx, ny, nz, ns, pv_scheme, do_bound, u, v, h, metrics%wet_q, &
                              metrics%dyCv, metrics%dxCu, metrics%iareaBu, metrics%iareaT, &
                              metrics%areaCu, metrics%areaCv, metrics%idxCu, metrics%idyCv, &
                              this%f_corner, this%q_corner%data, this%ke_centre%data, &
                              this%pv_flux_x%data, this%pv_flux_y%data)
   end subroutine coriolis_adv_compute_tendencies_sadourny

   pure subroutine cs_tendencies_impl(nx, ny, nz, ns, pv_scheme, do_bound, u, v, h, wet_q, dyCv, &
                                      dxCu, iareaBu, iareaT, areaCu, areaCv, idxCu, idyCv, &
                                      f_corner, q_corner, ke_centre, pv_flux_x, pv_flux_y)
      !! Passes 1-4 of `coriolis_adv_compute_tendencies_sadourny` (enstrophy form).
      !! Flat explicit-shape impl of `coriolis_adv_compute_tendencies_sadourny`: with the loops indexing
      !! `this%`/`metrics%` components, ifx re-maps the parent object
      !! on every launch (cost grows with its mapped components).
      integer, intent(in) :: nx, ny, nz, pv_scheme
      real(wp), intent(in) :: ns
      logical, intent(in) :: do_bound
      real(wp), intent(in) :: u(nx + 1, ny, nz), v(nx, ny + 1, nz), h(nx, ny, nz)
      real(wp), intent(in) :: wet_q(nx + 1, ny + 1), dyCv(nx, ny + 1), dxCu(nx + 1, ny)
      real(wp), intent(in) :: iareaBu(nx + 1, ny + 1), iareaT(nx, ny)
      real(wp), intent(in) :: areaCu(nx + 1, ny), areaCv(nx, ny + 1)
      real(wp), intent(in) :: idxCu(nx + 1, ny), idyCv(nx, ny + 1), f_corner(nx + 1, ny + 1)
      real(wp), intent(inout) :: q_corner(nx + 1, ny + 1, nz), ke_centre(nx, ny, nz)
      real(wp), intent(inout) :: pv_flux_x(nx + 1, ny, nz), pv_flux_y(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: v_at_u, u_at_v, zeta_at_u, zeta_at_v
      real(wp) :: ke_grad_x, ke_grad_y
      real(wp) :: h_vf_SW, h_vf_NW, h_vf_SE, h_vf_NE
      real(wp) :: h_uf_SW, h_uf_NW, h_uf_SE, h_uf_NE
      real(wp) :: vh_sum, uh_sum, h_eff_sum
      real(wp) :: av_a, av_b, fv1, fv2, fv3, fv4

      ! ---- Pass 1: relative vorticity at SW corners, per layer ----
      ! Inline twin of `rdb_rvc_zeta_corner` (shared_module_utilities/
      ! rdb_rel_vort_corner.inc, read by the `vorticity_z` diag): keep in step.
      ! Circulation/area (design §2) — see the barotropic kernel for the
      ! reduction to `(Δv)/dx - (Δu)/dy` on uniform square metrics.
      ! Slip factor `(1-2·ns)·wet_q + 2·ns` masks the rel-vort at land
      ! corners (C1, free-slip default); planetary f stays unmasked.
      do concurrent(k=1:nz, j=2:ny, i=2:nx)
         q_corner(i, j, k) = &
            ((1.0_wp - 2.0_wp*ns)*wet_q(i, j) + 2.0_wp*ns)* &
            ((v(i, j, k)*dyCv(i, j) - &
              v(i - 1, j, k)*dyCv(i - 1, j)) - &
             (u(i, j, k)*dxCu(i, j) - &
              u(i, j - 1, k)*dxCu(i, j - 1)))* &
            iareaBu(i, j)
      end do
      do concurrent(k=1:nz, j=1:ny + 1)
         q_corner(1, j, k) = 0.0_wp
         q_corner(nx + 1, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, i=1:nx + 1)
         q_corner(i, 1, k) = 0.0_wp
         q_corner(i, ny + 1, k) = 0.0_wp
      end do

      ! ---- Pass 2: KE at cell centres, per layer (area-weighted) ----
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         ke_centre(i, j, k) = 0.25_wp*iareaT(i, j)*( &
                              (areaCu(i, j)*u(i, j, k)**2 + &
                               areaCu(i + 1, j)*u(i + 1, j, k)**2) + &
                              (areaCv(i, j)*v(i, j, k)**2 + &
                               areaCv(i, j + 1)*v(i, j + 1, k)**2))
      end do

      ! ---- Pass 3a: u-face Coriolis-advection term (zeta+f)·v_at_u ----
      ! v_at_u is the h-weighted mean of the four abutting v-faces. The -grad(KE) term is subtracted
      ! in Pass 3c; the optional BOUND_CORIOLIS clip applies before it. This is the Sadourny
      ! ENSTROPHY form (the energy form is `sadourny_energy`). Components are spelled out, not an
      ! ASSOCIATE: ifx (2025/2026) miscompiles an ASSOCIATE on a derived-type allocatable inside
      ! this `do concurrent` (f_corner reads as 0 under -qopenmp).
      do concurrent(k=1:nz, j=1:ny, i=2:nx) &
         local(h_vf_SW, h_vf_NW, h_vf_SE, h_vf_NE, &
               vh_sum, h_eff_sum, av_a, av_b, fv1, fv2, fv3, fv4)
         h_vf_SW = 0.5_wp*(h(i - 1, max(1, j - 1), k) + h(i - 1, j, k))
         h_vf_NW = 0.5_wp*(h(i - 1, j, k) + h(i - 1, min(ny, j + 1), k))
         h_vf_SE = 0.5_wp*(h(i, max(1, j - 1), k) + h(i, j, k))
         h_vf_NE = 0.5_wp*(h(i, j, k) + h(i, min(ny, j + 1), k))
         vh_sum = (v(i - 1, j, k)*h_vf_SW + &
                   v(i - 1, j + 1, k)*h_vf_NW) + &
                  (v(i, j, k)*h_vf_SE + &
                   v(i, j + 1, k)*h_vf_NE)
         h_eff_sum = (h_vf_SW + h_vf_NW) + (h_vf_SE + h_vf_NE)
         if (h_eff_sum > 0.0_wp) then
            v_at_u = vh_sum/h_eff_sum
         else
            v_at_u = 0.0_wp
         end if
         ! Absolute vorticity (f+zeta) interpolated onto the u-face along j,
         ! upwind on v_at_u.  WENO reconstructs it directly (f baked into the
         ! stencil, MOM6 reconstructs f+zeta); centred = the 2-point average.
         ! Each order falls back to centred within its stencil radius of the
         ! j=1 / j=ny array edges (the nghost gate keeps every PHYSICAL face
         ! inside the band, so only ghost faces degrade).
         if (pv_scheme == PV_ADV_WENO7 .and. j >= 4 .and. j <= ny - 3) then
            zeta_at_u = weno7_recon( &
                        q_corner(i, j - 3, k) + f_corner(i, j - 3), &
                        q_corner(i, j - 2, k) + f_corner(i, j - 2), &
                        q_corner(i, j - 1, k) + f_corner(i, j - 1), &
                        q_corner(i, j, k) + f_corner(i, j), &
                        q_corner(i, j + 1, k) + f_corner(i, j + 1), &
                        q_corner(i, j + 2, k) + f_corner(i, j + 2), &
                        q_corner(i, j + 3, k) + f_corner(i, j + 3), &
                        q_corner(i, j + 4, k) + f_corner(i, j + 4), v_at_u)
         else if (pv_scheme == PV_ADV_WENO5 .and. j >= 3 .and. j <= ny - 2) then
            zeta_at_u = weno5_recon( &
                        q_corner(i, j - 2, k) + f_corner(i, j - 2), &
                        q_corner(i, j - 1, k) + f_corner(i, j - 1), &
                        q_corner(i, j, k) + f_corner(i, j), &
                        q_corner(i, j + 1, k) + f_corner(i, j + 1), &
                        q_corner(i, j + 2, k) + f_corner(i, j + 2), &
                        q_corner(i, j + 3, k) + f_corner(i, j + 3), v_at_u)
         else if (pv_scheme == PV_ADV_WENO3 .and. j >= 2 .and. j <= ny - 1) then
            zeta_at_u = weno3_recon( &
                        q_corner(i, j - 1, k) + f_corner(i, j - 1), &
                        q_corner(i, j, k) + f_corner(i, j), &
                        q_corner(i, j + 1, k) + f_corner(i, j + 1), &
                        q_corner(i, j + 2, k) + f_corner(i, j + 2), v_at_u)
         else
            zeta_at_u = 0.5_wp*(q_corner(i, j, k) + q_corner(i, j + 1, k)) + &
                        0.5_wp*(f_corner(i, j) + f_corner(i, j + 1))
         end if
         pv_flux_x(i, j, k) = zeta_at_u*v_at_u
         if (do_bound) then
            ! BOUND_CORIOLIS: clamp the Coriolis term into the range of the
            ! four neighbouring (f+zeta)*v velocity-form estimates BEFORE the
            ! KE gradient is subtracted (Pass 3c).  Staggering map: the u-face
            ! (i,j) is flanked by corners (i,j) [south] and (i,j+1) [north];
            ! each corner is paired with the two v-faces on its west/east side,
            ! v(i-1,.) and v(i,.) at the same j -- the same four neighbours as
            ! the energy-scheme clamp.  Absolute vorticity is read directly
            ! (q_corner holds zeta here, no h recovery).  Non-finite input
            ! passes through unclamped: min/max would launder NaN into a bound.
            ! abs(x) <= huge(x) = ieee_is_finite(x), without a call (see the energy-form passes)
            if (abs(pv_flux_x(i, j, k)) <= huge(pv_flux_x(i, j, k))) then
               av_a = q_corner(i, j, k) + f_corner(i, j)
               av_b = q_corner(i, j + 1, k) + f_corner(i, j + 1)
               fv1 = av_b*v(i - 1, j + 1, k)
               fv2 = av_b*v(i, j + 1, k)
               fv3 = av_a*v(i - 1, j, k)
               fv4 = av_a*v(i, j, k)
               pv_flux_x(i, j, k) = max(min(pv_flux_x(i, j, k), &
                                            max(max(fv1, fv2), max(fv3, fv4))), &
                                        min(min(fv1, fv2), min(fv3, fv4)))
            end if
         end if
      end do
      ! ---- Pass 3c: subtract −∇KE from u-tendency ----
      do concurrent(k=1:nz, j=1:ny, i=2:nx) local(ke_grad_x)
         ke_grad_x = (ke_centre(i, j, k) - &
                      ke_centre(i - 1, j, k))*idxCu(i, j)
         pv_flux_x(i, j, k) = pv_flux_x(i, j, k) - ke_grad_x
      end do
      do concurrent(k=1:nz, j=1:ny)
         pv_flux_x(1, j, k) = 0.0_wp
         pv_flux_x(nx + 1, j, k) = 0.0_wp
      end do

      ! ---- Pass 4a: v-face Coriolis-advection term −(ζ+f)·u_at_v ----
      ! Mirror of Pass 3a.  Writes −(ζ+f)·u_at_v ONLY; ∇KE handled in 4c.
      do concurrent(k=1:nz, j=2:ny, i=1:nx) &
         local(h_uf_SW, h_uf_NW, h_uf_SE, h_uf_NE, &
               uh_sum, h_eff_sum, av_a, av_b, fv1, fv2, fv3, fv4)
         h_uf_SW = 0.5_wp*(h(max(1, i - 1), j - 1, k) + h(i, j - 1, k))
         h_uf_SE = 0.5_wp*(h(i, j - 1, k) + h(min(nx, i + 1), j - 1, k))
         h_uf_NW = 0.5_wp*(h(max(1, i - 1), j, k) + h(i, j, k))
         h_uf_NE = 0.5_wp*(h(i, j, k) + h(min(nx, i + 1), j, k))
         uh_sum = (u(i, j - 1, k)*h_uf_SW + &
                   u(i + 1, j - 1, k)*h_uf_SE) + &
                  (u(i, j, k)*h_uf_NW + &
                   u(i + 1, j, k)*h_uf_NE)
         h_eff_sum = (h_uf_SW + h_uf_SE) + (h_uf_NW + h_uf_NE)
         if (h_eff_sum > 0.0_wp) then
            u_at_v = uh_sum/h_eff_sum
         else
            u_at_v = 0.0_wp
         end if
         ! Absolute vorticity onto the v-face along i, upwind on u_at_v.
         ! Sign mirrors the centred form (CAv = -(f+zeta)*u_at_v).  Same
         ! per-order boundary fallback as the u-face.
         if (pv_scheme == PV_ADV_WENO7 .and. i >= 4 .and. i <= nx - 3) then
            zeta_at_v = weno7_recon( &
                        q_corner(i - 3, j, k) + f_corner(i - 3, j), &
                        q_corner(i - 2, j, k) + f_corner(i - 2, j), &
                        q_corner(i - 1, j, k) + f_corner(i - 1, j), &
                        q_corner(i, j, k) + f_corner(i, j), &
                        q_corner(i + 1, j, k) + f_corner(i + 1, j), &
                        q_corner(i + 2, j, k) + f_corner(i + 2, j), &
                        q_corner(i + 3, j, k) + f_corner(i + 3, j), &
                        q_corner(i + 4, j, k) + f_corner(i + 4, j), u_at_v)
         else if (pv_scheme == PV_ADV_WENO5 .and. i >= 3 .and. i <= nx - 2) then
            zeta_at_v = weno5_recon( &
                        q_corner(i - 2, j, k) + f_corner(i - 2, j), &
                        q_corner(i - 1, j, k) + f_corner(i - 1, j), &
                        q_corner(i, j, k) + f_corner(i, j), &
                        q_corner(i + 1, j, k) + f_corner(i + 1, j), &
                        q_corner(i + 2, j, k) + f_corner(i + 2, j), &
                        q_corner(i + 3, j, k) + f_corner(i + 3, j), u_at_v)
         else if (pv_scheme == PV_ADV_WENO3 .and. i >= 2 .and. i <= nx - 1) then
            zeta_at_v = weno3_recon( &
                        q_corner(i - 1, j, k) + f_corner(i - 1, j), &
                        q_corner(i, j, k) + f_corner(i, j), &
                        q_corner(i + 1, j, k) + f_corner(i + 1, j), &
                        q_corner(i + 2, j, k) + f_corner(i + 2, j), u_at_v)
         else
            zeta_at_v = 0.5_wp*(q_corner(i, j, k) + q_corner(i + 1, j, k)) + &
                        0.5_wp*(f_corner(i, j) + f_corner(i + 1, j))
         end if
         pv_flux_y(i, j, k) = -zeta_at_v*u_at_v
         if (do_bound) then
            ! BOUND_CORIOLIS, v-face mirror of Pass 3a: v-face (i,j) is flanked
            ! by corners (i,j) [west] and (i+1,j) [east]; each pairs with
            ! -u(.,j) and -u(.,j-1) on its own i-column (u(i,.) west,
            ! u(i+1,.) east) -- the energy-scheme neighbours.
            ! abs(x) <= huge(x) = ieee_is_finite(x), without a call (see the energy-form passes)
            if (abs(pv_flux_y(i, j, k)) <= huge(pv_flux_y(i, j, k))) then
               av_a = q_corner(i, j, k) + f_corner(i, j)
               av_b = q_corner(i + 1, j, k) + f_corner(i + 1, j)
               fv1 = -av_b*u(i + 1, j, k)
               fv2 = -av_b*u(i + 1, j - 1, k)
               fv3 = -av_a*u(i, j, k)
               fv4 = -av_a*u(i, j - 1, k)
               pv_flux_y(i, j, k) = max(min(pv_flux_y(i, j, k), &
                                            max(max(fv1, fv2), max(fv3, fv4))), &
                                        min(min(fv1, fv2), min(fv3, fv4)))
            end if
         end if
      end do

      ! ---- Pass 4c: subtract −∇KE from v-tendency ----
      do concurrent(k=1:nz, j=2:ny, i=1:nx) local(ke_grad_y)
         ke_grad_y = (ke_centre(i, j, k) - &
                      ke_centre(i, j - 1, k))*idyCv(i, j)
         pv_flux_y(i, j, k) = pv_flux_y(i, j, k) - ke_grad_y
      end do
      do concurrent(k=1:nz, i=1:nx)
         pv_flux_y(i, 1, k) = 0.0_wp
         pv_flux_y(i, ny + 1, k) = 0.0_wp
      end do
   end subroutine cs_tendencies_impl

   pure subroutine coriolis_adv_compute_tendencies_hk(grid, metrics, this, ms, u, v, h)
      !! Public only for the unit-test suite; ignore when developing production code. Per-layer
      !! PV-conserving Coriolis + advection tendency, Arakawa-Hsu (1990) "HK correction": the wider
      !! 3-corner PV stencil suppresses the Hollingsworth-Källén instability that biases the
      !! Sadourny 2-corner form.
      !!
      !! Uniform h and v: each PV coefficient is `q/4`, so the result is bit-identical to Sadourny.
      !! With `[vcoord] zfixed_closed_faces` or `hk_pair_floor`, passes 5/6 use a PAIR-FLOORED twin:
      !! each pair PV uses a corner thickness of at least half the pair's larger face thickness.
      !! Without it, cross pairs give an unbounded `h_face/h_corner` (a thin partial cell runs
      !! away). The floor keeps pair coefficients symmetric. Other coordinates are bit-identical.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(coriolis_adv_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: u(grid%nx_total + 1, grid%ny_total, ms%nz_ml)
         !! Face-velocity / thickness source arrays (outer-shim; the
         !! dispatcher forwards either the prognostic components or the
         !! `u_av` time-mean family under `split_scheme = "pred_corr"`).
      real(wp), intent(in) :: v(grid%nx_total, grid%ny_total + 1, ms%nz_ml)
      real(wp), intent(in) :: h(grid%nx_total, grid%ny_total, ms%nz_ml)

      integer :: nx, ny, nz, nu, nv
      real(wp) :: ns
      logical :: pair_floor
         !! `[vcoord] zfixed_closed_faces` or `hk_pair_floor`: Passes 5f/6f.

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      nu = size(u, 1)
      nv = size(v, 2)
      ns = merge(1.0_wp, 0.0_wp, this%no_slip)

      call hk_pv_corner_impl(nx, ny, nz, ns, u, v, h, metrics%wet_q, metrics%dyCv, metrics%dxCu, &
                             metrics%iareaBu, metrics%wet_T, metrics%areaT, this%f_corner, &
                             this%q_corner%data)

      ! ---- Pass 3a/3b: face transports uh / vh ----
      ! Shared with the energy scheme (identical loops); `usf = .false.`, so the
      ! two state-flux arguments are never read: `u` / `v` stand in (same shapes).
      call se_transport_impl(nx, ny, nz, .false., u, v, h, u, v, metrics%dy_cu, metrics%dx_cv, &
                             this%mass_flux_u%data, this%mass_flux_v%data)

      ! ---- Porous barriers (Adcroft 2013) ----
      ! The PV/advection transports must carry the SAME narrowed face
      ! width continuity uses, or the two mass-flux definitions disagree.
      ! Host-side gate => no kernel launch and no textual change to the
      ! passes above when the knob is off (byte-identical).
      if (metrics%use_porous) then
         call porous_narrow_3d(nu, ny, nz, metrics%por_face_area_u, &
                               this%mass_flux_u%data)
         call porous_narrow_3d(nx, nv, nz, metrics%por_face_area_v, &
                               this%mass_flux_v%data)
      end if

      ! ---- z-level closed faces ([vcoord] zfixed_closed_faces) ----
      ! The SAME argument as the porous pass above, and a SEPARATE factor:
      ! the transport-Coriolis PV flux must see the same per-layer walls
      ! continuity does, or a closed layer contributes transport the mass
      ! budget never moved.  See the composition rule on
      ! `ocean_metrics_t%open_v`.
      if (metrics%use_closed_faces) then
         call porous_narrow_3d(nu, ny, nz, metrics%open_u, &
                               this%mass_flux_u%data)
         call porous_narrow_3d(nx, nv, nz, metrics%open_v, &
                               this%mass_flux_v%data)
      end if

      pair_floor = metrics%use_closed_faces .or. this%hk_pair_floor
      call hk_tendency_impl(nx, ny, nz, pair_floor, u, v, h, metrics%iareaT, metrics%areaCu, &
                            metrics%areaCv, metrics%idxCu, metrics%idyCv, metrics%wet_T, &
                            metrics%areaT, this%q_corner%data, this%mass_flux_u%data, &
                            this%mass_flux_v%data, this%ke_centre%data, this%pv_flux_x%data, &
                            this%pv_flux_y%data)
   end subroutine coriolis_adv_compute_tendencies_hk

   pure subroutine hk_pv_corner_impl(nx, ny, nz, ns, u, v, h, wet_q, dyCv, dxCu, iareaBu, wet_T, &
                                     areaT, f_corner, q_corner)
      !! Passes 1-2 of `coriolis_adv_compute_tendencies_hk`: corner relative vorticity, then PV.
      !! Flat explicit-shape impl (ifx re-maps a parent object per launch); mirrors
      !! `se_pv_corner_impl` (keep in sync), without the `corner_h` MOM6 branch.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: ns
      real(wp), intent(in) :: u(nx + 1, ny, nz), v(nx, ny + 1, nz), h(nx, ny, nz)
      real(wp), intent(in) :: wet_q(nx + 1, ny + 1), dyCv(nx, ny + 1), dxCu(nx + 1, ny)
      real(wp), intent(in) :: iareaBu(nx + 1, ny + 1), wet_T(nx, ny), areaT(nx, ny)
      real(wp), intent(in) :: f_corner(nx + 1, ny + 1)
      real(wp), intent(inout) :: q_corner(nx + 1, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: zeta_corner, h_corner
      real(wp) :: aSW, aSE, aNW, aNE, hm_num, hm_den
      integer :: iw, ie, js, jn
      real(wp), parameter :: H_MIN_PV = 1.0e-12_wp
         !! Floor for the corner-h divide; vanishing-layer columns
         !! get q ≈ (f+ζ)/H_MIN_PV which is large but finite — paired
         !! with `mass_flux ≈ 0` at the same column so the product
         !! decays cleanly toward zero rather than blowing up.

      ! ---- Pass 1: relative vorticity at corners (circulation/area) ----
      ! Inline twin of `rdb_rvc_zeta_corner` (shared_module_utilities/
      ! rdb_rel_vort_corner.inc, read by the `vorticity_z` diag): keep in step.
      ! Slip factor masks the rel-vort at land corners (C1); Pass 2 reads
      ! this back as `zeta_corner` and adds the UNMASKED planetary f.
      do concurrent(k=1:nz, j=2:ny, i=2:nx)
         q_corner(i, j, k) = &
            ((1.0_wp - 2.0_wp*ns)*wet_q(i, j) + 2.0_wp*ns)* &
            ((v(i, j, k)*dyCv(i, j) - &
              v(i - 1, j, k)*dyCv(i - 1, j)) - &
             (u(i, j, k)*dxCu(i, j) - &
              u(i, j - 1, k)*dxCu(i, j - 1)))* &
            iareaBu(i, j)
      end do
      do concurrent(k=1:nz, j=1:ny + 1)
         q_corner(1, j, k) = 0.0_wp
         q_corner(nx + 1, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, i=1:nx + 1)
         q_corner(i, 1, k) = 0.0_wp
         q_corner(i, ny + 1, k) = 0.0_wp
      end do

      ! ---- Pass 2: PV q = (f + ζ) / h_at_corner ----
      ! h_at_corner is the AREA-WEIGHTED mean of the four surrounding
      ! T cells, with min/max wall clamps — wall corners collapse onto
      ! the available cells (single cell at the four grid corners;
      ! two-cell mean along an edge).  Area weighting (each T thickness
      ! weighted by its own areaT, normalised by the summed areas) is the
      ! conservative corner thickness on curvilinear grids where
      ! areaT varies cell-to-cell; on uniform Cartesian every areaT is
      ! equal so it reduces to the plain 4-cell mean (same value).
      do concurrent(k=1:nz, j=1:ny + 1, i=1:nx + 1) &
         local(zeta_corner, h_corner, iw, ie, js, jn, &
               aSW, aSE, aNW, aNE, hm_num, hm_den)
         zeta_corner = q_corner(i, j, k)
         iw = max(1, i - 1)
         ie = min(nx, i)
         js = max(1, j - 1)
         jn = min(ny, j)
         ! Mask-weighted corner area (MOM6 `Area_h = mask2dT·areaT`): a blocked T-column adds zero
         ! area and thickness, so `h_corner` is the wet-column mean (all-wet is bit-identical).
         ! `hm_den` is floored at H_DIV_EPS for a fully-land corner (zeta=0, fluxes 0). This matches
         ! MOM6 SADOURNY75_ENERGY land treatment; MOM6's OBC-only area mirroring does not apply.
         aSW = wet_T(iw, js)*areaT(iw, js)
         aSE = wet_T(ie, js)*areaT(ie, js)
         aNW = wet_T(iw, jn)*areaT(iw, jn)
         aNE = wet_T(ie, jn)*areaT(ie, jn)
         hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                  (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
         hm_den = (aSW + aNE) + (aSE + aNW)
         h_corner = hm_num/max(hm_den, H_DIV_EPS)
         h_corner = max(h_corner, H_MIN_PV)
         q_corner(i, j, k) = (f_corner(i, j) + zeta_corner)/h_corner
      end do
   end subroutine hk_pv_corner_impl

   pure subroutine hk_tendency_impl(nx, ny, nz, pair_floor, u, v, h, iareaT, areaCu, areaCv, idxCu, &
                                    idyCv, wet_T, areaT, q_corner, mass_flux_u, mass_flux_v, &
                                    ke_centre, pv_flux_x, pv_flux_y)
      !! Passes 4-6 of `coriolis_adv_compute_tendencies_hk`: centre KE, then the u- and v-face
      !! HK tendencies (pair-floored twin when `pair_floor`). Flat explicit-shape impl (ifx
      !! re-maps a parent object per launch); mirrors `se_tendency_impl`.
      integer, intent(in) :: nx, ny, nz
      logical, intent(in) :: pair_floor
      real(wp), intent(in) :: u(nx + 1, ny, nz), v(nx, ny + 1, nz), h(nx, ny, nz)
      real(wp), intent(in) :: iareaT(nx, ny), areaCu(nx + 1, ny), areaCv(nx, ny + 1)
      real(wp), intent(in) :: idxCu(nx + 1, ny), idyCv(nx, ny + 1), wet_T(nx, ny), areaT(nx, ny)
      real(wp), intent(in) :: q_corner(nx + 1, ny + 1, nz)
      real(wp), intent(in) :: mass_flux_u(nx + 1, ny, nz), mass_flux_v(nx, ny + 1, nz)
      real(wp), intent(inout) :: ke_centre(nx, ny, nz)
      real(wp), intent(inout) :: pv_flux_x(nx + 1, ny, nz), pv_flux_y(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: aSW, aSE, aNW, aNE, hm_num, hm_den
      integer :: iw, ie, js, jn
      real(wp) :: q_S, q_N, q_W, q_E, q_NE, q_NW, q_SE, q_SW
      real(wp) :: a_NE, b_NW, c_SW, d_SE
      real(wp) :: ke_grad_x, ke_grad_y
      real(wp) :: h_S, h_N, h_W, h_E, h_NE, h_NW, h_SE, h_SW
         !! Closed-face branch only: corner thicknesses of the stencil.
      real(wp) :: h_u, h_v, hv_NE, hv_NW, hv_SW, hv_SE, hu_NE, hu_NW, hu_SW, hu_SE
         !! Closed-face branch only: face thicknesses of the stencil.
      real(wp) :: hh, p1, p2, p3
      real(wp), parameter :: C1_12 = 1.0_wp/12.0_wp

      ! ---- Pass 4: KE at cell centres (area-weighted) ----
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         ke_centre(i, j, k) = 0.25_wp*iareaT(i, j)*( &
                              (areaCu(i, j)*u(i, j, k)**2 + &
                               areaCu(i + 1, j)*u(i + 1, j, k)**2) + &
                              (areaCv(i, j)*v(i, j, k)**2 + &
                               areaCv(i, j + 1)*v(i, j + 1, k)**2))
      end do

      if (pair_floor) then
         ! ---- Passes 5f/6f: the same stencil with PAIR-FLOORED PV ----
         ! Used when `[vcoord] zfixed_closed_faces` or `hk_pair_floor` is set; the ELSE branch
         ! (original Passes 5/6) is untouched, so other runs stay bit-identical. Inline, not a call
         ! (a call in a `do concurrent` body stops nvfortran collapsing the nest). Each pair PV uses
         ! a corner thickness of at least half the pair's larger face thickness, the bound
         ! `sadourny_energy` has by construction. Without it, cross pairs carry an unbounded
         ! `h_face/h_corner` on a thin partial cell. u and v tendencies share the floor. See the
         ! routine docstring.
         do concurrent(k=1:nz, j=1:ny, i=2:nx) &
            local(q_S, q_N, q_NE, q_NW, q_SE, q_SW, &
                  a_NE, b_NW, c_SW, d_SE, ke_grad_x, &
                  h_S, h_N, h_NE, h_NW, h_SE, h_SW, h_u, &
                  hv_NE, hv_NW, hv_SW, hv_SE) &
            local(iw, ie, js, jn, aSW, aSE, aNW, aNE, hm_num, hm_den, &
                  hh, p1, p2, p3)
            q_S = q_corner(i, j, k)
            q_N = q_corner(i, j + 1, k)
            q_NE = q_corner(i + 1, j + 1, k)
            q_NW = q_corner(i - 1, j + 1, k)
            q_SE = q_corner(i + 1, j, k)
            q_SW = q_corner(i - 1, j, k)
            iw = max(1, i - 1)
            ie = min(nx, i)
            js = max(1, j - 1)
            jn = min(ny, j)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            h_S = hm_num/max(hm_den, H_DIV_EPS)
            h_S = max(h_S, CORIOLIS_H_MIN_PV)
            iw = max(1, i - 1)
            ie = min(nx, i)
            js = max(1, j)
            jn = min(ny, j + 1)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            h_N = hm_num/max(hm_den, H_DIV_EPS)
            h_N = max(h_N, CORIOLIS_H_MIN_PV)
            iw = max(1, i)
            ie = min(nx, i + 1)
            js = max(1, j)
            jn = min(ny, j + 1)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            h_NE = hm_num/max(hm_den, H_DIV_EPS)
            h_NE = max(h_NE, CORIOLIS_H_MIN_PV)
            iw = max(1, (i - 1) - 1)
            ie = min(nx, i - 1)
            js = max(1, j)
            jn = min(ny, j + 1)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            h_NW = hm_num/max(hm_den, H_DIV_EPS)
            h_NW = max(h_NW, CORIOLIS_H_MIN_PV)
            iw = max(1, i)
            ie = min(nx, i + 1)
            js = max(1, j - 1)
            jn = min(ny, j)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            h_SE = hm_num/max(hm_den, H_DIV_EPS)
            h_SE = max(h_SE, CORIOLIS_H_MIN_PV)
            iw = max(1, (i - 1) - 1)
            ie = min(nx, i - 1)
            js = max(1, j - 1)
            jn = min(ny, j)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            h_SW = hm_num/max(hm_den, H_DIV_EPS)
            h_SW = max(h_SW, CORIOLIS_H_MIN_PV)
            ! Face thicknesses exactly as Pass 3 builds the transports
            ! (one-sided at the array edge: 0.5·(a+a) == a).
            h_u = 0.5_wp*(h(i - 1, j, k) + h(i, j, k))
            hv_NE = 0.5_wp*(h(i, j, k) + h(i, min(ny, j + 1), k))
            hv_NW = 0.5_wp*(h(i - 1, j, k) + h(i - 1, min(ny, j + 1), k))
            hv_SW = 0.5_wp*(h(i - 1, max(1, j - 1), k) + h(i - 1, j, k))
            hv_SE = 0.5_wp*(h(i, max(1, j - 1), k) + h(i, j, k))
            hh = 0.5_wp*(max(h_u, hv_NE))
            p1 = q_N
            p2 = q_NE
            p3 = q_S
            if (h_N < hh) p1 = q_N*(h_N/hh)
            if (h_NE < hh) p2 = q_NE*(h_NE/hh)
            if (h_S < hh) p3 = q_S*(h_S/hh)
            a_NE = ((p1 + p3) + p2)*C1_12
            hh = 0.5_wp*(max(h_u, hv_NW))
            p1 = q_N
            p2 = q_NW
            p3 = q_S
            if (h_N < hh) p1 = q_N*(h_N/hh)
            if (h_NW < hh) p2 = q_NW*(h_NW/hh)
            if (h_S < hh) p3 = q_S*(h_S/hh)
            b_NW = ((p1 + p3) + p2)*C1_12
            hh = 0.5_wp*(max(h_u, hv_SW))
            p1 = q_N
            p2 = q_SW
            p3 = q_S
            if (h_N < hh) p1 = q_N*(h_N/hh)
            if (h_SW < hh) p2 = q_SW*(h_SW/hh)
            if (h_S < hh) p3 = q_S*(h_S/hh)
            c_SW = ((p1 + p3) + p2)*C1_12
            hh = 0.5_wp*(max(h_u, hv_SE))
            p1 = q_N
            p2 = q_SE
            p3 = q_S
            if (h_N < hh) p1 = q_N*(h_N/hh)
            if (h_SE < hh) p2 = q_SE*(h_SE/hh)
            if (h_S < hh) p3 = q_S*(h_S/hh)
            d_SE = ((p1 + p3) + p2)*C1_12
            ke_grad_x = (ke_centre(i, j, k) - &
                         ke_centre(i - 1, j, k))*idxCu(i, j)
            pv_flux_x(i, j, k) = &
               ((a_NE*mass_flux_v(i, j + 1, k) + &
                 c_SW*mass_flux_v(i - 1, j, k)) + &
                (b_NW*mass_flux_v(i - 1, j + 1, k) + &
                 d_SE*mass_flux_v(i, j, k)))*idxCu(i, j) - ke_grad_x
         end do
         ! ---- Pass 6f: v-face ----
         do concurrent(k=1:nz, j=2:ny, i=1:nx) &
            local(q_W, q_E, q_NE, q_NW, q_SE, q_SW, &
                  a_NE, b_NW, c_SW, d_SE, ke_grad_y, &
                  h_W, h_E, h_NE, h_NW, h_SE, h_SW, h_v, &
                  hu_NE, hu_NW, hu_SW, hu_SE) &
            local(iw, ie, js, jn, aSW, aSE, aNW, aNE, hm_num, hm_den, &
                  hh, p1, p2, p3)
            q_W = q_corner(i, j, k)
            q_E = q_corner(i + 1, j, k)
            q_NE = q_corner(i + 1, j + 1, k)
            q_NW = q_corner(i, j + 1, k)
            q_SE = q_corner(i + 1, j - 1, k)
            q_SW = q_corner(i, j - 1, k)
            iw = max(1, i - 1)
            ie = min(nx, i)
            js = max(1, j - 1)
            jn = min(ny, j)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            h_W = hm_num/max(hm_den, H_DIV_EPS)
            h_W = max(h_W, CORIOLIS_H_MIN_PV)
            iw = max(1, i)
            ie = min(nx, i + 1)
            js = max(1, j - 1)
            jn = min(ny, j)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            h_E = hm_num/max(hm_den, H_DIV_EPS)
            h_E = max(h_E, CORIOLIS_H_MIN_PV)
            iw = max(1, i)
            ie = min(nx, i + 1)
            js = max(1, j)
            jn = min(ny, j + 1)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            h_NE = hm_num/max(hm_den, H_DIV_EPS)
            h_NE = max(h_NE, CORIOLIS_H_MIN_PV)
            iw = max(1, i - 1)
            ie = min(nx, i)
            js = max(1, j)
            jn = min(ny, j + 1)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            h_NW = hm_num/max(hm_den, H_DIV_EPS)
            h_NW = max(h_NW, CORIOLIS_H_MIN_PV)
            iw = max(1, i)
            ie = min(nx, i + 1)
            js = max(1, (j - 1) - 1)
            jn = min(ny, j - 1)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            h_SE = hm_num/max(hm_den, H_DIV_EPS)
            h_SE = max(h_SE, CORIOLIS_H_MIN_PV)
            iw = max(1, i - 1)
            ie = min(nx, i)
            js = max(1, (j - 1) - 1)
            jn = min(ny, j - 1)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            h_SW = hm_num/max(hm_den, H_DIV_EPS)
            h_SW = max(h_SW, CORIOLIS_H_MIN_PV)
            h_v = 0.5_wp*(h(i, j - 1, k) + h(i, j, k))
            hu_NE = 0.5_wp*(h(i, j, k) + h(min(nx, i + 1), j, k))
            hu_NW = 0.5_wp*(h(max(1, i - 1), j, k) + h(i, j, k))
            hu_SW = 0.5_wp*(h(max(1, i - 1), j - 1, k) + h(i, j - 1, k))
            hu_SE = 0.5_wp*(h(i, j - 1, k) + h(min(nx, i + 1), j - 1, k))
            hh = 0.5_wp*(max(h_v, hu_NE))
            p1 = q_W
            p2 = q_NE
            p3 = q_E
            if (h_W < hh) p1 = q_W*(h_W/hh)
            if (h_NE < hh) p2 = q_NE*(h_NE/hh)
            if (h_E < hh) p3 = q_E*(h_E/hh)
            a_NE = ((p1 + p3) + p2)*C1_12
            hh = 0.5_wp*(max(h_v, hu_NW))
            p1 = q_W
            p2 = q_NW
            p3 = q_E
            if (h_W < hh) p1 = q_W*(h_W/hh)
            if (h_NW < hh) p2 = q_NW*(h_NW/hh)
            if (h_E < hh) p3 = q_E*(h_E/hh)
            b_NW = ((p1 + p3) + p2)*C1_12
            hh = 0.5_wp*(max(h_v, hu_SW))
            p1 = q_W
            p2 = q_SW
            p3 = q_E
            if (h_W < hh) p1 = q_W*(h_W/hh)
            if (h_SW < hh) p2 = q_SW*(h_SW/hh)
            if (h_E < hh) p3 = q_E*(h_E/hh)
            c_SW = ((p1 + p3) + p2)*C1_12
            hh = 0.5_wp*(max(h_v, hu_SE))
            p1 = q_W
            p2 = q_SE
            p3 = q_E
            if (h_W < hh) p1 = q_W*(h_W/hh)
            if (h_SE < hh) p2 = q_SE*(h_SE/hh)
            if (h_E < hh) p3 = q_E*(h_E/hh)
            d_SE = ((p1 + p3) + p2)*C1_12
            ke_grad_y = (ke_centre(i, j, k) - &
                         ke_centre(i, j - 1, k))*idyCv(i, j)
            pv_flux_y(i, j, k) = &
               -((a_NE*mass_flux_u(i + 1, j, k) + &
                  c_SW*mass_flux_u(i, j - 1, k)) + &
                 (b_NW*mass_flux_u(i, j, k) + &
                  d_SE*mass_flux_u(i + 1, j - 1, k)))*idyCv(i, j) - ke_grad_y
         end do
      else
         ! ---- Pass 5: u-face HK tendency ----
         do concurrent(k=1:nz, j=1:ny, i=2:nx) &
            local(q_S, q_N, q_NE, q_NW, q_SE, q_SW, &
                  a_NE, b_NW, c_SW, d_SE, ke_grad_x)
            q_S = q_corner(i, j, k)
            q_N = q_corner(i, j + 1, k)
            q_NE = q_corner(i + 1, j + 1, k)
            q_NW = q_corner(i - 1, j + 1, k)
            q_SE = q_corner(i + 1, j, k)
            q_SW = q_corner(i - 1, j, k)
            a_NE = ((q_N + q_S) + q_NE)*C1_12
            b_NW = ((q_N + q_S) + q_NW)*C1_12
            c_SW = ((q_N + q_S) + q_SW)*C1_12
            d_SE = ((q_N + q_S) + q_SE)*C1_12
            ke_grad_x = (ke_centre(i, j, k) - &
                         ke_centre(i - 1, j, k))*idxCu(i, j)
            ! q·vh sum is a transport-weighted PV flux (m³/s); the u-face
            ! IdxCu closes it to a per-length acceleration (= /dx on uniform).
            pv_flux_x(i, j, k) = &
               ((a_NE*mass_flux_v(i, j + 1, k) + &
                 c_SW*mass_flux_v(i - 1, j, k)) + &
                (b_NW*mass_flux_v(i - 1, j + 1, k) + &
                 d_SE*mass_flux_v(i, j, k)))*idxCu(i, j) - ke_grad_x
         end do

         ! ---- Pass 6: v-face HK tendency ----
         do concurrent(k=1:nz, j=2:ny, i=1:nx) &
            local(q_W, q_E, q_NE, q_NW, q_SE, q_SW, &
                  a_NE, b_NW, c_SW, d_SE, ke_grad_y)
            q_W = q_corner(i, j, k)
            q_E = q_corner(i + 1, j, k)
            q_NE = q_corner(i + 1, j + 1, k)
            q_NW = q_corner(i, j + 1, k)
            q_SE = q_corner(i + 1, j - 1, k)
            q_SW = q_corner(i, j - 1, k)
            a_NE = ((q_W + q_E) + q_NE)*C1_12
            b_NW = ((q_W + q_E) + q_NW)*C1_12
            c_SW = ((q_W + q_E) + q_SW)*C1_12
            d_SE = ((q_W + q_E) + q_SE)*C1_12
            ke_grad_y = (ke_centre(i, j, k) - &
                         ke_centre(i, j - 1, k))*idyCv(i, j)
            pv_flux_y(i, j, k) = &
               -((a_NE*mass_flux_u(i + 1, j, k) + &
                  c_SW*mass_flux_u(i, j - 1, k)) + &
                 (b_NW*mass_flux_u(i, j, k) + &
                  d_SE*mass_flux_u(i + 1, j - 1, k)))*idyCv(i, j) - ke_grad_y
         end do
      end if
      ! Array-edge faces carry no tendency (both branches).
      do concurrent(k=1:nz, j=1:ny)
         pv_flux_x(1, j, k) = 0.0_wp
         pv_flux_x(nx + 1, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, i=1:nx)
         pv_flux_y(i, 1, k) = 0.0_wp
         pv_flux_y(i, ny + 1, k) = 0.0_wp
      end do
   end subroutine hk_tendency_impl

   pure subroutine coriolis_adv_compute_tendencies_sadourny_energy(grid, metrics, this, ms, &
                                                                   u, v, h, use_state_fluxes)
      !! Faithful MOM6 SADOURNY75_ENERGY (Sadourny 1975 energy-conserving) per-layer Coriolis and
      !! horizontal-advection tendency, TRANSPORT form: the absolute-vorticity flux is `q =
      !! (f+zeta)/h_at_corner` times the layer mass transport (`vh`/`uh`), so the discrete Coriolis
      !! term conserves total KE. The enstrophy form (`_sadourny`) matches this only for uniform
      !! thickness.
      !!   CAu(i,j) = 0.25·( q_N·(vh_NW+vh_NE) + q_S·(vh_SW+vh_SE) )·idxCu − d/dx KE
      !! Passes 1-4 (zeta, PV, mass transports, centre KE) mirror `_hk`: KEEP THEM IN SYNC.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(coriolis_adv_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: u(grid%nx_total + 1, grid%ny_total, ms%nz_ml)
         !! Face-velocity / thickness source arrays (outer-shim; the
         !! dispatcher forwards either the prognostic components or the
         !! `u_av` time-mean family under `split_scheme = "pred_corr"`).
      real(wp), intent(in) :: v(grid%nx_total, grid%ny_total + 1, ms%nz_ml)
      real(wp), intent(in) :: h(grid%nx_total, grid%ny_total, ms%nz_ml)
      logical, intent(in), optional :: use_state_fluxes
         !! Mass-consistent CorAdCalc (MOM6 parity): fill the transport
         !! buffers from `ms%mass_flux_*_layer` — the continuity solve's
         !! renormalised uh/vh (same `u·h_face·dy_cu` m³/s convention,
         !! same shape, physical walls already zeroed) — instead of
         !! recomputing from the u/h source arrays.  In the pred_corr
         !! CORRECTOR those are the PREDICTOR chain's fluxes, i.e. exactly
         !! the transport field that produced the `u_av` evaluation state,
         !! so the q·vh product is energy-consistent on rim columns where
         !! the renorm/wall-zero and the naive `u·h_face` recompute
         !! disagree.  Absent / `.false.` ⇒ bit-identical recompute path.

      integer :: nx, ny, nz, nu, nv
      real(wp) :: ns
      logical :: usf
      logical :: do_bound, use_mom6_ch
      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      nu = size(u, 1)
      nv = size(v, 2)
      ns = merge(1.0_wp, 0.0_wp, this%no_slip)
      usf = .false.
      if (present(use_state_fluxes)) usf = use_state_fluxes
      ! BOUND_CORIOLIS host flag (read once; the clamp branch is untaken when
      ! off ⇒ bit-identical).  Energy scheme only (config-guaranteed).
      do_bound = this%bound_coriolis
      ! corner_h host flag: MOM6 area-weighted PV corner thickness.  Read once;
      ! the mom6 branch is untaken (and the div-then-cap path bit-identical to
      ! pre-knob) when off.  Energy scheme only (config-guaranteed).
      use_mom6_ch = this%corner_h_variant == CORNER_H_MOM6_AREA

      call se_pv_corner_impl(nx, ny, nz, ns, use_mom6_ch, u, v, h, metrics%wet_q, metrics%dyCv, &
                             metrics%dxCu, metrics%iareaBu, metrics%wet_T, metrics%areaT, &
                             this%f_corner, this%q_corner%data)

      call se_transport_impl(nx, ny, nz, usf, u, v, h, ms%mass_flux_x_layer, ms%mass_flux_y_layer, &
                             metrics%dy_cu, metrics%dx_cv, this%mass_flux_u%data, &
                             this%mass_flux_v%data)
      if (.not. usf) then
         ! ---- Porous barriers (Adcroft 2013) ----
         ! Only off `usf`: the `usf` path copies continuity's mass
         ! fluxes, which are ALREADY narrowed, so applying the fraction
         ! again would square it.
         if (metrics%use_porous) then
            call porous_narrow_3d(nu, ny, nz, metrics%por_face_area_u, &
                                  this%mass_flux_u%data)
            call porous_narrow_3d(nx, nv, nz, metrics%por_face_area_v, &
                                  this%mass_flux_v%data)
         end if

         ! ---- z-level closed faces ----
         ! Also only off `usf`, for the same reason: the `usf` path
         ! copies continuity's fluxes, which the mask already closed.
         if (metrics%use_closed_faces) then
            call porous_narrow_3d(nu, ny, nz, metrics%open_u, &
                                  this%mass_flux_u%data)
            call porous_narrow_3d(nx, nv, nz, metrics%open_v, &
                                  this%mass_flux_v%data)
         end if
      end if

      call se_tendency_impl(nx, ny, nz, do_bound, use_mom6_ch, u, v, h, metrics%iareaT, &
                            metrics%areaCu, metrics%areaCv, metrics%idxCu, metrics%idyCv, &
                            metrics%wet_T, metrics%areaT, this%q_corner%data, &
                            this%mass_flux_u%data, this%mass_flux_v%data, &
                            this%ke_centre%data, this%pv_flux_x%data, this%pv_flux_y%data)
   end subroutine coriolis_adv_compute_tendencies_sadourny_energy

   pure subroutine se_pv_corner_impl(nx, ny, nz, ns, use_mom6_ch, u, v, h, wet_q, dyCv, dxCu, &
                                     iareaBu, wet_T, areaT, f_corner, q_corner)
      !! Passes 1-2 of `coriolis_adv_compute_tendencies_sadourny_energy`: corner relative vorticity, then PV.
      !! Flat explicit-shape impl of `coriolis_adv_compute_tendencies_sadourny_energy`: with the loops indexing
      !! `this%`/`metrics%` components, ifx re-maps the parent object
      !! on every launch (cost grows with its mapped components).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: ns
      logical, intent(in) :: use_mom6_ch
      real(wp), intent(in) :: u(nx + 1, ny, nz), v(nx, ny + 1, nz), h(nx, ny, nz)
      real(wp), intent(in) :: wet_q(nx + 1, ny + 1), dyCv(nx, ny + 1), dxCu(nx + 1, ny)
      real(wp), intent(in) :: iareaBu(nx + 1, ny + 1), wet_T(nx, ny), areaT(nx, ny)
      real(wp), intent(in) :: f_corner(nx + 1, ny + 1)
      real(wp), intent(inout) :: q_corner(nx + 1, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: zeta_corner, h_corner, h_face
      real(wp) :: aSW, aSE, aNW, aNE, hm_num, hm_den
      integer :: iw, ie, js, jn
      real(wp) :: q_S, q_N, q_W, q_E, ke_grad_x, ke_grad_y
      real(wp) :: pv_part, av_a, av_b, fv1, fv2, fv3, fv4
      real(wp), parameter :: H_MIN_PV = CORIOLIS_H_MIN_PV

      ! ---- Pass 1: relative vorticity at corners (circulation/area) ----
      ! Inline twin of `rdb_rvc_zeta_corner` (shared_module_utilities/
      ! rdb_rel_vort_corner.inc, read by the `vorticity_z` diag): keep in step.
      ! Slip factor masks the rel-vort at land corners (C1); Pass 2 reads
      ! this back and adds the UNMASKED planetary f.
      do concurrent(k=1:nz, j=2:ny, i=2:nx)
         q_corner(i, j, k) = &
            ((1.0_wp - 2.0_wp*ns)*wet_q(i, j) + 2.0_wp*ns)* &
            ((v(i, j, k)*dyCv(i, j) - &
              v(i - 1, j, k)*dyCv(i - 1, j)) - &
             (u(i, j, k)*dxCu(i, j) - &
              u(i, j - 1, k)*dxCu(i, j - 1)))* &
            iareaBu(i, j)
      end do
      do concurrent(k=1:nz, j=1:ny + 1)
         q_corner(1, j, k) = 0.0_wp
         q_corner(nx + 1, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, i=1:nx + 1)
         q_corner(i, 1, k) = 0.0_wp
         q_corner(i, ny + 1, k) = 0.0_wp
      end do

      ! ---- Pass 2: PV q = (f + ζ) / h_at_corner ----
      ! h_at_corner is the wet-area-weighted 4-cell mean (MOM6 `Area_h =
      ! mask2dT·areaT`; land cells contribute zero area + thickness).  q =
      ! abs_vort·Area_q/hArea_q = abs_vort/h_corner.  All-wet ⇒ plain mean.
      ! `hm_num` ≡ MOM6 `hArea_q` (Σ area·h), `hm_den` ≡ MOM6 `Area_q` (Σ area)
      ! — the two constructions share these EXACTLY; they differ only in the
      ! vanishing-thickness guard (cell_mean caps h_corner at H_MIN_PV;
      ! mom6_area's PV_VOL_NEGLECT is pure 1/0 armor, matching MOM6).
      do concurrent(k=1:nz, j=1:ny + 1, i=1:nx + 1) &
         local(zeta_corner, h_corner, iw, ie, js, jn, &
               aSW, aSE, aNW, aNE, hm_num, hm_den)
         zeta_corner = q_corner(i, j, k)
         iw = max(1, i - 1)
         ie = min(nx, i)
         js = max(1, j - 1)
         jn = min(ny, j)
         aSW = wet_T(iw, js)*areaT(iw, js)
         aSE = wet_T(ie, js)*areaT(ie, js)
         aNW = wet_T(iw, jn)*areaT(iw, jn)
         aNE = wet_T(ie, jn)*areaT(ie, jn)
         hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                  (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
         hm_den = (aSW + aNE) + (aSE + aNW)
         if (use_mom6_ch) then
            ! MOM6 area form: q = abs_vort·Area_q/(hArea_q + vol_neglect).
            ! No thickness cap — vol_neglect is pure 1/0 armor.
            q_corner(i, j, k) = (f_corner(i, j) + zeta_corner)* &
                                hm_den/(hm_num + PV_VOL_NEGLECT)
         else
            h_corner = hm_num/max(hm_den, H_DIV_EPS)
            h_corner = max(h_corner, H_MIN_PV)
            q_corner(i, j, k) = (f_corner(i, j) + zeta_corner)/h_corner
         end if
      end do
   end subroutine se_pv_corner_impl

   pure subroutine se_transport_impl(nx, ny, nz, usf, u, v, h, mf_x_layer, mf_y_layer, &
                                     dy_cu, dx_cv, mass_flux_u, mass_flux_v)
      !! Pass 3 of `coriolis_adv_compute_tendencies_sadourny_energy`: face transports uh / vh.
      !! Flat explicit-shape impl of `coriolis_adv_compute_tendencies_sadourny_energy`: with the loops indexing
      !! `this%`/`metrics%` components, ifx re-maps the parent object
      !! on every launch (cost grows with its mapped components).
      integer, intent(in) :: nx, ny, nz
      logical, intent(in) :: usf
      real(wp), intent(in) :: u(nx + 1, ny, nz), v(nx, ny + 1, nz), h(nx, ny, nz)
      real(wp), intent(in) :: mf_x_layer(nx + 1, ny, nz), mf_y_layer(nx, ny + 1, nz)
      real(wp), intent(in) :: dy_cu(nx + 1, ny), dx_cv(nx, ny + 1)
      real(wp), intent(inout) :: mass_flux_u(nx + 1, ny, nz), mass_flux_v(nx, ny + 1, nz)
      integer :: i, j, k, nu, nv
      real(wp) :: h_face

      nu = nx + 1
      nv = ny + 1
      if (usf) then
         do concurrent(k=1:nz, j=1:ny, i=1:nu)
            mass_flux_u(i, j, k) = mf_x_layer(i, j, k)
         end do
         do concurrent(k=1:nz, j=1:nv, i=1:nx)
            mass_flux_v(i, j, k) = mf_y_layer(i, j, k)
         end do
      else
         ! Pass 3a: u-face transport uh = u·h·dy_cu
         do concurrent(k=1:nz, j=1:ny, i=1:nu) local(h_face)
            if (i == 1) then
               h_face = h(1, j, k)
            else if (i == nu) then
               h_face = h(nx, j, k)
            else
               h_face = 0.5_wp*(h(i - 1, j, k) + h(i, j, k))
            end if
            mass_flux_u(i, j, k) = u(i, j, k)*h_face*dy_cu(i, j)
         end do

         ! Pass 3b: v-face transport vh = v·h·dx_cv
         do concurrent(k=1:nz, j=1:nv, i=1:nx) local(h_face)
            if (j == 1) then
               h_face = h(i, 1, k)
            else if (j == nv) then
               h_face = h(i, ny, k)
            else
               h_face = 0.5_wp*(h(i, j - 1, k) + h(i, j, k))
            end if
            mass_flux_v(i, j, k) = v(i, j, k)*h_face*dx_cv(i, j)
         end do
      end if
   end subroutine se_transport_impl

   pure subroutine se_tendency_impl(nx, ny, nz, do_bound, use_mom6_ch, u, v, h, iareaT, areaCu, &
                                    areaCv, idxCu, idyCv, wet_T, areaT, q_corner, mass_flux_u, &
                                    mass_flux_v, ke_centre, pv_flux_x, pv_flux_y)
      !! Passes 4-6 of `coriolis_adv_compute_tendencies_sadourny_energy`: centre KE, then the u- and v-face tendencies.
      !! Flat explicit-shape impl of `coriolis_adv_compute_tendencies_sadourny_energy`: with the loops indexing
      !! `this%`/`metrics%` components, ifx re-maps the parent object
      !! on every launch (cost grows with its mapped components).
      integer, intent(in) :: nx, ny, nz
      logical, intent(in) :: do_bound, use_mom6_ch
      real(wp), intent(in) :: u(nx + 1, ny, nz), v(nx, ny + 1, nz), h(nx, ny, nz)
      real(wp), intent(in) :: iareaT(nx, ny), areaCu(nx + 1, ny), areaCv(nx, ny + 1)
      real(wp), intent(in) :: idxCu(nx + 1, ny), idyCv(nx, ny + 1), wet_T(nx, ny), areaT(nx, ny)
      real(wp), intent(in) :: q_corner(nx + 1, ny + 1, nz)
      real(wp), intent(in) :: mass_flux_u(nx + 1, ny, nz), mass_flux_v(nx, ny + 1, nz)
      real(wp), intent(inout) :: ke_centre(nx, ny, nz)
      real(wp), intent(inout) :: pv_flux_x(nx + 1, ny, nz), pv_flux_y(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: zeta_corner, h_corner, h_face
      real(wp) :: aSW, aSE, aNW, aNE, hm_num, hm_den
      integer :: iw, ie, js, jn
      real(wp) :: q_S, q_N, q_W, q_E, ke_grad_x, ke_grad_y
      real(wp) :: pv_part, av_a, av_b, fv1, fv2, fv3, fv4
      real(wp), parameter :: H_MIN_PV = CORIOLIS_H_MIN_PV

      ! ---- Pass 4: KE at cell centres (area-weighted) ----
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         ke_centre(i, j, k) = 0.25_wp*iareaT(i, j)*( &
                              (areaCu(i, j)*u(i, j, k)**2 + &
                               areaCu(i + 1, j)*u(i + 1, j, k)**2) + &
                              (areaCv(i, j)*v(i, j, k)**2 + &
                               areaCv(i, j + 1)*v(i, j + 1, k)**2))
      end do

      ! ---- Pass 5: u-face energy tendency (2-corner Sadourny, q·vh) ----
      ! q·vh sum is a transport-weighted PV flux (m³/s); idxCu closes it to
      ! a per-length acceleration (= /dx on uniform).
      do concurrent(k=1:nz, j=1:ny, i=2:nx) &
         local(q_S, q_N, ke_grad_x, pv_part, av_a, av_b, fv1, fv2, fv3, fv4) &
         local(iw, ie, js, jn, aSW, aSE, aNW, aNE, hm_num, hm_den, h_corner)
         q_S = q_corner(i, j, k)
         q_N = q_corner(i, j + 1, k)
         ke_grad_x = (ke_centre(i, j, k) - &
                      ke_centre(i - 1, j, k))*idxCu(i, j)
         pv_part = 0.25_wp*( &
                   q_N*(mass_flux_v(i - 1, j + 1, k) + &
                        mass_flux_v(i, j + 1, k)) &
                   + q_S*(mass_flux_v(i - 1, j, k) + &
                          mass_flux_v(i, j, k)))* &
                   idxCu(i, j)
         if (do_bound) then
            ! BOUND_CORIOLIS (MOM6): clamp the PV flux into the range of the four neighbour
            ! (f+zeta)·v estimates (north corner x v(i-1/i,j+1); south corner x v(i-1/i,j)), before
            ! -grad(KE). abs_vort = q·h_corner must use the SAME corner thickness as Pass 2 (same
            ! hm_num/hm_den and `corner_h` variant) so (f+zeta) returns to round-off. Keep it
            ! inline: any call in this loop body stops nvfortran collapsing the nest.
            iw = max(1, i - 1)
            ie = min(nx, i)
            js = max(1, j)
            jn = min(ny, j + 1)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            if (use_mom6_ch) then
               h_corner = (hm_num + PV_VOL_NEGLECT)/max(hm_den, H_DIV_EPS)
            else
               h_corner = hm_num/max(hm_den, H_DIV_EPS)
               h_corner = max(h_corner, CORIOLIS_H_MIN_PV)
            end if
            av_b = q_N*h_corner
            iw = max(1, i - 1)
            ie = min(nx, i)
            js = max(1, j - 1)
            jn = min(ny, j)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            if (use_mom6_ch) then
               h_corner = (hm_num + PV_VOL_NEGLECT)/max(hm_den, H_DIV_EPS)
            else
               h_corner = hm_num/max(hm_den, H_DIV_EPS)
               h_corner = max(h_corner, CORIOLIS_H_MIN_PV)
            end if
            av_a = q_S*h_corner
            fv1 = av_b*v(i - 1, j + 1, k)
            fv2 = av_b*v(i, j + 1, k)
            fv3 = av_a*v(i - 1, j, k)
            fv4 = av_a*v(i, j, k)
            ! Non-finite pv_part passes through unclamped: nvfortran -fast
            ! lowers min/max to a NaN-blind select that would launder it
            ! into one of the bounds (the velocity-form clamp guards alike).
            ! Finite test as `abs(x) <= huge(x)` (false for NaN and +-Inf, as ieee_is_finite),
            ! NOT ieee_is_finite / transfer: either is a call that stops nvfortran collapsing
            ! this nest, which then ran on nz thread blocks (75 for a 75x546x726 nest). The
            ! comparison survives -fast (only min/max and if/else clamps launder NaN).
            if (abs(pv_part) <= huge(pv_part)) then
               pv_part = min(pv_part, max(max(fv1, fv2), max(fv3, fv4)))
               pv_part = max(pv_part, min(min(fv1, fv2), min(fv3, fv4)))
            end if
         end if
         pv_flux_x(i, j, k) = pv_part - ke_grad_x
      end do
      do concurrent(k=1:nz, j=1:ny)
         pv_flux_x(1, j, k) = 0.0_wp
         pv_flux_x(nx + 1, j, k) = 0.0_wp
      end do

      ! ---- Pass 6: v-face energy tendency (2-corner Sadourny, −q·uh) ----
      do concurrent(k=1:nz, j=2:ny, i=1:nx) &
         local(q_W, q_E, ke_grad_y, pv_part, av_a, av_b, fv1, fv2, fv3, fv4) &
         local(iw, ie, js, jn, aSW, aSE, aNW, aNE, hm_num, hm_den, h_corner)
         q_W = q_corner(i, j, k)
         q_E = q_corner(i + 1, j, k)
         ke_grad_y = (ke_centre(i, j, k) - &
                      ke_centre(i, j - 1, k))*idyCv(i, j)
         pv_part = -0.25_wp*( &
                   q_E*(mass_flux_u(i + 1, j, k) + &
                        mass_flux_u(i + 1, j - 1, k)) &
                   + q_W*(mass_flux_u(i, j, k) + &
                          mass_flux_u(i, j - 1, k)))* &
                   idyCv(i, j)
         if (do_bound) then
            ! BOUND_CORIOLIS (MOM6): clamp into the four neighbour
            ! −(f+ζ)·u estimates — east corner (i+1,j) × u(i+1,j/j-1); west
            ! corner (i,j) × u(i,j/j-1) — BEFORE subtracting the KE gradient.
            ! Inline, not a call -- see Pass 5.
            iw = max(1, i)
            ie = min(nx, i + 1)
            js = max(1, j - 1)
            jn = min(ny, j)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            if (use_mom6_ch) then
               h_corner = (hm_num + PV_VOL_NEGLECT)/max(hm_den, H_DIV_EPS)
            else
               h_corner = hm_num/max(hm_den, H_DIV_EPS)
               h_corner = max(h_corner, CORIOLIS_H_MIN_PV)
            end if
            av_b = q_E*h_corner
            iw = max(1, i - 1)
            ie = min(nx, i)
            js = max(1, j - 1)
            jn = min(ny, j)
            aSW = wet_T(iw, js)*areaT(iw, js)
            aSE = wet_T(ie, js)*areaT(ie, js)
            aNW = wet_T(iw, jn)*areaT(iw, jn)
            aNE = wet_T(ie, jn)*areaT(ie, jn)
            hm_num = (aSW*h(iw, js, k) + aNE*h(ie, jn, k)) + &
                     (aSE*h(ie, js, k) + aNW*h(iw, jn, k))
            hm_den = (aSW + aNE) + (aSE + aNW)
            if (use_mom6_ch) then
               h_corner = (hm_num + PV_VOL_NEGLECT)/max(hm_den, H_DIV_EPS)
            else
               h_corner = hm_num/max(hm_den, H_DIV_EPS)
               h_corner = max(h_corner, CORIOLIS_H_MIN_PV)
            end if
            av_a = q_W*h_corner
            fv1 = -av_b*u(i + 1, j, k)
            fv2 = -av_b*u(i + 1, j - 1, k)
            fv3 = -av_a*u(i, j, k)
            fv4 = -av_a*u(i, j - 1, k)
            ! Non-finite pv_part passes through unclamped: nvfortran -fast
            ! lowers min/max to a NaN-blind select that would launder it
            ! into one of the bounds (the velocity-form clamp guards alike).
            ! Finite test as `abs(x) <= huge(x)` (false for NaN and +-Inf, as ieee_is_finite),
            ! NOT ieee_is_finite / transfer: either is a call that stops nvfortran collapsing
            ! this nest, which then ran on nz thread blocks (75 for a 75x546x726 nest). The
            ! comparison survives -fast (only min/max and if/else clamps launder NaN).
            if (abs(pv_part) <= huge(pv_part)) then
               pv_part = min(pv_part, max(max(fv1, fv2), max(fv3, fv4)))
               pv_part = max(pv_part, min(min(fv1, fv2), min(fv3, fv4)))
            end if
         end if
         pv_flux_y(i, j, k) = pv_part - ke_grad_y
      end do
      do concurrent(k=1:nz, i=1:nx)
         pv_flux_y(i, 1, k) = 0.0_wp
         pv_flux_y(i, ny + 1, k) = 0.0_wp
      end do
   end subroutine se_tendency_impl

   subroutine coriolis_adv_apply_tendencies(this, ms, dt, no_wait)
      !! Per-layer forward-Euler velocity update.
      !! `no_wait` (optional, default .false.): when .true. the apply DC
      !! loops are issued on OpenACC queue 1 and the routine returns WITHOUT
      !! syncing, so a batched caller (`run_stage_split` velocity-apply chain)
      !! can pipeline the whole additive apply sequence and `!$acc wait(1)`
      !! ONCE. Default ⇒ self-contained blocking apply, suitable for
      !! non-batched callers such as the unsplit `run_stage`. Not `pure`
      !! because of the async/wait directives; still functionally pure.
      type(coriolis_adv_t), intent(in) :: this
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

      call ca_apply_ml_impl(nx_face, ny_uface, nx_vface, ny_face, nz, dt, ms%u_face_x_layer, &
                            ms%v_face_y_layer, this%pv_flux_x%data, this%pv_flux_y%data)
      if (lwait) then
         !$acc wait(1)
      end if
   end subroutine coriolis_adv_apply_tendencies

   subroutine ca_apply_ml_impl(nx_face, ny_uface, nx_vface, ny_face, nz, dt, u_face_x_layer, &
                               v_face_y_layer, pv_flux_x, pv_flux_y)
      !! Flat explicit-shape body of `coriolis_adv_apply_tendencies` (async queue 1, no wait):
      !! with the loops indexing `this%`/`ms%` components, ifx re-maps the parent per launch.
      integer, intent(in) :: nx_face, ny_uface, nx_vface, ny_face, nz
      real(wp), intent(in) :: dt
      real(wp), intent(inout) :: u_face_x_layer(nx_face, ny_uface, nz)
      real(wp), intent(inout) :: v_face_y_layer(nx_vface, ny_face, nz)
      real(wp), intent(in) :: pv_flux_x(nx_face, ny_uface, nz), pv_flux_y(nx_vface, ny_face, nz)
      integer :: i, j, k

      !$acc kernels async(1)
      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_face)
         u_face_x_layer(i, j, k) = u_face_x_layer(i, j, k) + &
                                   dt*pv_flux_x(i, j, k)
      end do
      do concurrent(k=1:nz, j=1:ny_face, i=1:nx_vface)
         v_face_y_layer(i, j, k) = v_face_y_layer(i, j, k) + &
                                   dt*pv_flux_y(i, j, k)
      end do
      !$acc end kernels
   end subroutine ca_apply_ml_impl

   pure subroutine coriolis_adv_apply_tendencies_barotropic(this, bs, dt)
      !! Forward-Euler velocity update from the tendencies the
      !! compute step wrote into pv_flux_x / pv_flux_y.
      !!   u_face_x(i, j) <- u_face_x(i, j) + dt * pv_flux_x(i, j)
      !!   v_face_y(i, j) <- v_face_y(i, j) + dt * pv_flux_y(i, j)
      !! The split-explicit RK2 driver applies this around its RK2
      !! averaging pass.
      type(coriolis_adv_t), intent(in) :: this
      type(barotropic_state_t), intent(inout) :: bs
      real(wp), intent(in) :: dt
      integer :: nx_face, ny_uface, nx_vface, ny_face, nzb

      nx_face = size(bs%u_face_x, 1)
      ny_uface = size(bs%u_face_x, 2)
      nx_vface = size(bs%v_face_y, 1)
      ny_face = size(bs%v_face_y, 2)
      nzb = size(this%pv_flux_x%data, 3)
      call ca_apply_bt_impl(nx_face, ny_uface, nx_vface, ny_face, nzb, dt, bs%u_face_x, &
                            bs%v_face_y, this%pv_flux_x%data, this%pv_flux_y%data)
   end subroutine coriolis_adv_apply_tendencies_barotropic

   pure subroutine ca_apply_bt_impl(nx_face, ny_uface, nx_vface, ny_face, nzb, dt, u_face_x, &
                                    v_face_y, pv_flux_x, pv_flux_y)
      !! Flat explicit-shape body of `coriolis_adv_apply_tendencies_barotropic` (k = 1 slice):
      !! with the loops indexing `this%`/`bs%` components, ifx re-maps the parent per launch.
      integer, intent(in) :: nx_face, ny_uface, nx_vface, ny_face, nzb
      real(wp), intent(in) :: dt
      real(wp), intent(inout) :: u_face_x(nx_face, ny_uface), v_face_y(nx_vface, ny_face)
      real(wp), intent(in) :: pv_flux_x(nx_face, ny_uface, nzb), pv_flux_y(nx_vface, ny_face, nzb)
      integer :: i, j

      do concurrent(j=1:ny_uface, i=1:nx_face)
         u_face_x(i, j) = u_face_x(i, j) + dt*pv_flux_x(i, j, 1)
      end do

      do concurrent(j=1:ny_face, i=1:nx_vface)
         v_face_y(i, j) = v_face_y(i, j) + dt*pv_flux_y(i, j, 1)
      end do
   end subroutine ca_apply_bt_impl

   pure function parse_pv_variant(name) result(code)
      !! Translate an input string into a `PV_VARIANT_*` code.
      !! An unrecognised string returns `PV_VARIANT_INVALID` (fail-loud:
      !! a typo must NOT silently degrade to `SADOURNY`,
      !! which is a materially different conservation law).  `"al81"`
      !! still maps to `PV_VARIANT_AL81` (reserved), but that
      !! code is rejected by `pv_variant_is_implemented` at configure.
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("sadourny", "SADOURNY")
         code = PV_VARIANT_SADOURNY
      case ("sadourny_hk", "SADOURNY_HK", "hk", "HK")
         code = PV_VARIANT_SADOURNY_HK
      case ("sadourny_energy", "SADOURNY_ENERGY", "energy", "ENERGY")
         code = PV_VARIANT_SADOURNY_ENERGY
      case ("al81", "AL81")
         code = PV_VARIANT_AL81
      case default
         code = PV_VARIANT_INVALID
      end select
   end function parse_pv_variant

   pure function bound_coriolis_is_supported(variant, pv_adv) result(ok)
      !! `.true.` when `bound_coriolis` is defined for the Coriolis form
      !! `variant` (`PV_VARIANT_*`) with PV interpolation `pv_adv`
      !! (`PV_ADV_*`): the Sadourny energy form, and the Sadourny enstrophy
      !! form with the centred 2-corner interpolation.  Refused: `sadourny_hk`
      !! (3-corner stencil, no velocity-form bracket of its own) and the WENO
      !! PV variants (an upwind-biased reconstruction legitimately leaves the
      !! two-corner range, so clamping it to the corner estimates would
      !! silently strip the scheme).  Single gate `validate_config` consumes.
      integer, intent(in) :: variant
      integer, intent(in) :: pv_adv
      logical :: ok
      ok = (variant == PV_VARIANT_SADOURNY_ENERGY) .or. &
           (variant == PV_VARIANT_SADOURNY .and. pv_adv == PV_ADV_CENTERED)
   end function bound_coriolis_is_supported

   pure function pv_variant_is_implemented(code) result(ok)
      !! `.true.` only for a Coriolis-advection variant that has a real
      !! kernel wired into `coriolis_adv_compute_tendencies`
      !! (SADOURNY / SADOURNY_HK / SADOURNY_ENERGY).  `PV_VARIANT_AL81`
      !! returns `.false.` — the variant is reserved, and the AL81 promise
      !! (simultaneous energy + enstrophy conservation) must not be
      !! silently substituted by the enstrophy-only Sadourny kernel.
      !! `PV_VARIANT_INVALID` also returns `.false.`.  The predicate is
      !! the single gate consumed by `validate_config`.
      integer, intent(in) :: code
      logical :: ok
      ok = (code == PV_VARIANT_SADOURNY) .or. &
           (code == PV_VARIANT_SADOURNY_HK) .or. &
           (code == PV_VARIANT_SADOURNY_ENERGY)
   end function pv_variant_is_implemented

   pure function parse_pv_adv_scheme(name) result(code)
      !! Translate an input string into a `PV_ADV_*` code.  An
      !! unrecognised string returns `PV_ADV_INVALID` (fail-loud — a typo
      !! must not silently degrade the PV interpolation).  `weno5`/`weno7`
      !! are implemented; they additionally require `nghost >= 4`/`5`
      !! (`pv_adv_required_nghost`), checked at configure.
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("centered", "CENTERED", "centred", "center")
         code = PV_ADV_CENTERED
      case ("weno3", "WENO3")
         code = PV_ADV_WENO3
      case ("weno5", "WENO5")
         code = PV_ADV_WENO5
      case ("weno7", "WENO7")
         code = PV_ADV_WENO7
      case default
         code = PV_ADV_INVALID
      end select
   end function parse_pv_adv_scheme

   pure function pv_adv_scheme_is_implemented(code) result(ok)
      !! `.true.` for every wired PV face-interpolation scheme: `PV_ADV_CENTERED`
      !! + `PV_ADV_WENO3`/`WENO5`/`WENO7`.  weno5/weno7 additionally require a
      !! wider halo (`pv_adv_required_nghost`), checked separately at configure.
      !! `PV_ADV_INVALID` returns `.false.` (fail-loud on a typo).
      integer, intent(in) :: code
      logical :: ok
      ok = (code == PV_ADV_CENTERED) .or. (code == PV_ADV_WENO3) .or. &
           (code == PV_ADV_WENO5) .or. (code == PV_ADV_WENO7)
   end function pv_adv_scheme_is_implemented

   pure function pv_adv_required_nghost(code) result(ng)
      !! Minimum `nghost` for a PV face-interp scheme: the stencil RADIUS + 1 (weno5 -> 4, weno7 ->
      !! 5; centered and weno3 keep the nghost>=2 baseline).
      !!
      !! At nghost = radius a decomposed run is not bit-identical to one rank: the outermost ghost
      !! ring of `u`/`v` is not the neighbour's image, so the edge corner the stencil reads is one
      !! ring short. Radius + 1 keeps every corner off that ring. `configure` rejects an
      !! under-provisioned halo (fail-loud).
      integer, intent(in) :: code
      integer :: ng
      select case (code)
      case (PV_ADV_WENO5)
         ng = 4
      case (PV_ADV_WENO7)
         ng = 5
      case default
         ng = 2
      end select
   end function pv_adv_required_nghost

   pure function weno3_recon(qm1, q0, qp1, qp2, adv_vel) result(qf)
      !! 3rd-order WENO-Z reconstruction of a corner quantity onto the face between `q0` and `qp1`,
      !! upwind-biased on the sign of `adv_vel` (MOM6 `weno_three_h_weight_reconstruction`). Blends
      !! a central candidate (ideal weight 2/3) with an upwind linear extrapolation (1/3). The
      !! WENO-Z factor `(1+tau/b)^2` suppresses the candidate that straddles a PV front (ENO).
      !! `f`-baked absolute vorticity is passed in; thickness weighting lives in the face velocity.
      !!
      !! Branchless apart from the upwind sign pick and the divide guard `|b| <= eps*tau`, both
      !! scalar per-lane predicates (GPU-safe in `do concurrent`).
      !$acc routine seq
      real(wp), intent(in) :: qm1, q0, qp1, qp2
      real(wp), intent(in) :: adv_vel
      real(wp) :: qf
      real(wp) :: c0, c1, b0, b1, tau, w0, w1, f0, f1, sinv

      if (adv_vel > 0.0_wp) then
         c0 = 0.5_wp*(q0 + qp1)
         c1 = 0.5_wp*(-qm1 + 3.0_wp*q0)
         b0 = (q0 - qp1)**2
         b1 = (qm1 - q0)**2
      else
         c0 = 0.5_wp*(qp1 + q0)
         c1 = 0.5_wp*(-qp2 + 3.0_wp*qp1)
         b0 = (qp1 - q0)**2
         b1 = (qp2 - qp1)**2
      end if

      tau = abs(b0 - b1)
      f0 = fac_weno(tau, b0)
      f1 = fac_weno(tau, b1)
      w0 = (2.0_wp/3.0_wp)*f0
      w1 = (1.0_wp/3.0_wp)*f1
      sinv = 1.0_wp/(w0 + w1)
      qf = (w0*c0 + w1*c1)*sinv
   end function weno3_recon

   pure function fac_weno(tau, b) result(fac)
      !! MOM6 `fac_fn`: the WENO-Z nonlinear factor `(1+tau/b)^2`, EXACT-clamped
      !! (not an additive epsilon) to a dominant value when the smoothness
      !! indicator `b` is degenerate (`|b| <= eps*tau`), so a locally constant
      !! stencil takes over without a 0/0.  Shared by weno3/5/7.
      !$acc routine seq
      real(wp), intent(in) :: tau, b
      real(wp) :: fac
      if (abs(b) > PV_WENO_EPS_REL*tau) then
         fac = (1.0_wp + tau/b)**2
      else
         fac = PV_WENO_FAC_DEGEN
      end if
   end function fac_weno

   pure function beta5_0(a, b, c) result(w)
      !$acc routine seq
      real(wp), intent(in) :: a, b, c
      real(wp) :: w
      w = a*(10.0_wp*a - 31.0_wp*b + 11.0_wp*c) + b*(25.0_wp*b - 19.0_wp*c) + 4.0_wp*c*c
   end function beta5_0

   pure function beta5_1(a, b, c) result(w)
      !$acc routine seq
      real(wp), intent(in) :: a, b, c
      real(wp) :: w
      w = a*(4.0_wp*a - 13.0_wp*b + 5.0_wp*c) + b*(13.0_wp*b - 13.0_wp*c) + 4.0_wp*c*c
   end function beta5_1

   pure function beta5_2(a, b, c) result(w)
      !$acc routine seq
      real(wp), intent(in) :: a, b, c
      real(wp) :: w
      w = a*(4.0_wp*a - 19.0_wp*b + 11.0_wp*c) + b*(25.0_wp*b - 31.0_wp*c) + 10.0_wp*c*c
   end function beta5_2

   pure function weno5_recon(q1, q2, q3, q4, q5, q6, adv_vel) result(qf)
      !! 5th-order WENO-Z reconstruction (MOM6 `weno_five_h_weight_reconstruction`)
      !! of a 6-point corner stencil onto the face between the two central points
      !! `q3,q4`, upwind-biased on `adv_vel`.  Three 3-point candidates blended by
      !! WENO-Z (ideal weights 3/10, 3/5, 1/10; tau = |b0-b2|).  Applied to the
      !! absolute vorticity directly (see `weno3_recon`).  Radius 3 (nghost>=3).
      !$acc routine seq
      real(wp), intent(in) :: q1, q2, q3, q4, q5, q6
      real(wp), intent(in) :: adv_vel
      real(wp) :: qf
      real(wp) :: c0, c1, c2, b0, b1, b2, tau, w0, w1, w2, sinv

      if (adv_vel > 0.0_wp) then
         c0 = (2.0_wp*q3 + 5.0_wp*q4 - q5)/6.0_wp
         b0 = beta5_0(q3, q4, q5)
         c1 = (-q2 + 5.0_wp*q3 + 2.0_wp*q4)/6.0_wp
         b1 = beta5_1(q2, q3, q4)
         c2 = (2.0_wp*q1 - 7.0_wp*q2 + 11.0_wp*q3)/6.0_wp
         b2 = beta5_2(q1, q2, q3)
      else
         c0 = (2.0_wp*q4 + 5.0_wp*q3 - q2)/6.0_wp
         b0 = beta5_0(q4, q3, q2)
         c1 = (-q5 + 5.0_wp*q4 + 2.0_wp*q3)/6.0_wp
         b1 = beta5_1(q5, q4, q3)
         c2 = (2.0_wp*q6 - 7.0_wp*q5 + 11.0_wp*q4)/6.0_wp
         b2 = beta5_2(q6, q5, q4)
      end if

      tau = abs(b0 - b2)
      w0 = 0.3_wp*fac_weno(tau, b0)
      w1 = 0.6_wp*fac_weno(tau, b1)
      w2 = 0.1_wp*fac_weno(tau, b2)
      sinv = 1.0_wp/((w0 + w1) + w2)
      qf = ((w0*c0) + (w1*c1) + (w2*c2))*sinv
   end function weno5_recon

   pure function beta7_0(a, b, c, d) result(w)
      !$acc routine seq
      real(wp), intent(in) :: a, b, c, d
      real(wp) :: w
      w = a*(2.107_wp*a - 9.402_wp*b + 7.042_wp*c - 1.854_wp*d) &
          + b*(11.003_wp*b - 17.246_wp*c + 4.642_wp*d) &
          + c*(7.043_wp*c - 3.882_wp*d) + 0.547_wp*d*d
   end function beta7_0

   pure function beta7_1(a, b, c, d) result(w)
      !$acc routine seq
      real(wp), intent(in) :: a, b, c, d
      real(wp) :: w
      w = a*(0.547_wp*a - 2.522_wp*b + 1.922_wp*c - 0.494_wp*d) &
          + b*(3.443_wp*b - 5.966_wp*c + 1.602_wp*d) &
          + c*(2.843_wp*c - 1.642_wp*d) + 0.267_wp*d*d
   end function beta7_1

   pure function beta7_2(a, b, c, d) result(w)
      !$acc routine seq
      real(wp), intent(in) :: a, b, c, d
      real(wp) :: w
      w = a*(0.267_wp*a - 1.642_wp*b + 1.602_wp*c - 0.494_wp*d) &
          + b*(2.843_wp*b - 5.966_wp*c + 1.922_wp*d) &
          + c*(3.443_wp*c - 2.522_wp*d) + 0.547_wp*d*d
   end function beta7_2

   pure function beta7_3(a, b, c, d) result(w)
      !$acc routine seq
      real(wp), intent(in) :: a, b, c, d
      real(wp) :: w
      w = a*(0.547_wp*a - 3.882_wp*b + 4.642_wp*c - 1.854_wp*d) &
          + b*(7.043_wp*b - 17.246_wp*c + 7.042_wp*d) &
          + c*(11.003_wp*c - 9.402_wp*d) + 2.107_wp*d*d
   end function beta7_3

   pure function weno7_recon(q1, q2, q3, q4, q5, q6, q7, q8, adv_vel) result(qf)
      !! 7th-order WENO-Z reconstruction (MOM6 `weno_seven_h_weight_reconstruction`)
      !! of an 8-point corner stencil onto the face between the two central points
      !! `q4,q5`, upwind-biased on `adv_vel`.  Four 4-point candidates blended by
      !! WENO-Z (ideal weights 4/35, 18/35, 12/35, 1/35; Balsara-Shu smoothness;
      !! tau = |(b0-b3) + 3(b1-b2)|).  Applied to the absolute vorticity directly.
      !! Radius 4 (nghost>=4).
      !$acc routine seq
      real(wp), intent(in) :: q1, q2, q3, q4, q5, q6, q7, q8
      real(wp), intent(in) :: adv_vel
      real(wp) :: qf
      real(wp) :: c0, c1, c2, c3, b0, b1, b2, b3, tau, w0, w1, w2, w3, sinv

      if (adv_vel > 0.0_wp) then
         c0 = (6.0_wp*q4 + 26.0_wp*q5 - 10.0_wp*q6 + 2.0_wp*q7)/24.0_wp
         b0 = beta7_0(q4, q5, q6, q7)
         c1 = (-2.0_wp*q3 + 14.0_wp*q4 + 14.0_wp*q5 - 2.0_wp*q6)/24.0_wp
         b1 = beta7_1(q3, q4, q5, q6)
         c2 = (2.0_wp*q2 - 10.0_wp*q3 + 26.0_wp*q4 + 6.0_wp*q5)/24.0_wp
         b2 = beta7_2(q2, q3, q4, q5)
         c3 = (-6.0_wp*q1 + 26.0_wp*q2 - 46.0_wp*q3 + 50.0_wp*q4)/24.0_wp
         b3 = beta7_3(q1, q2, q3, q4)
      else
         c0 = (6.0_wp*q5 + 26.0_wp*q4 - 10.0_wp*q3 + 2.0_wp*q2)/24.0_wp
         b0 = beta7_0(q5, q4, q3, q2)
         c1 = (-2.0_wp*q6 + 14.0_wp*q5 + 14.0_wp*q4 - 2.0_wp*q3)/24.0_wp
         b1 = beta7_1(q6, q5, q4, q3)
         c2 = (2.0_wp*q7 - 10.0_wp*q6 + 26.0_wp*q5 + 6.0_wp*q4)/24.0_wp
         b2 = beta7_2(q7, q6, q5, q4)
         c3 = (-6.0_wp*q8 + 26.0_wp*q7 - 46.0_wp*q6 + 50.0_wp*q5)/24.0_wp
         b3 = beta7_3(q8, q7, q6, q5)
      end if

      tau = abs((b0 - b3) + 3.0_wp*(b1 - b2))
      w0 = (4.0_wp/35.0_wp)*fac_weno(tau, b0)
      w1 = (18.0_wp/35.0_wp)*fac_weno(tau, b1)
      w2 = (12.0_wp/35.0_wp)*fac_weno(tau, b2)
      w3 = (1.0_wp/35.0_wp)*fac_weno(tau, b3)
      sinv = 1.0_wp/((w0 + w1) + (w2 + w3))
      qf = ((w0*c0) + (w1*c1) + (w2*c2) + (w3*c3))*sinv
   end function weno7_recon

   pure function coriolis_adv_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the Coriolis-advection slot
      !! (0 when unallocated). One arr_bytes term per array — add a
      !! term here when a new allocatable joins the type.
      class(coriolis_adv_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%f_corner) &
               + this%q_corner%bytes() &
               + this%ke_centre%bytes() &
               + this%pv_flux_x%bytes() &
               + this%pv_flux_y%bytes() &
               + this%mass_flux_u%bytes() &
               + this%mass_flux_v%bytes()
   end function coriolis_adv_bytes

end module rdb_coriolis_adv
