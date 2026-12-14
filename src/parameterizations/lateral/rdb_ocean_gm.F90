!! Gent-McWilliams thickness-diffusion (eddy-induced bolus transport) slot.
module rdb_ocean_gm
   !! Gent & McWilliams (1990) / Griffies (1998) skew-flux thickness diffusion.  The
   !! eddy-induced ("bolus") overturning is realized as a layer THICKNESS flux (never an explicit
   !! velocity), applied as its OWN sequential operator on the CURRENT thickness, after the
   !! dynamics of every outer step (`rdb_continuity :: continuity_gm_apply`, driven by
   !! `rdb_ocean_dyn :: run_gm_step`), as MOM6 applies `thickness_diffuse`; `h` is updated in
   !! place.
   !!
   !! ### Why sequential, not folded
   !!
   !! The per-face availability cap `h_avail = A·(h − H_VANISHED)/(4·dt)` bounds four faces'
   !! outflow by `h − H_VANISHED`, so `h_new >= H_VANISHED`, but ONLY for the `h` it was computed
   !! from.  Folding `uhD` from the stage-entry `h` into the resolved continuity sweeps would let
   !! the resolved outflow come on top of the capped GM outflow and drive a thin partial bed cell
   !! negative.  Computed from the thickness the dynamics LEFT, the cap bounds what is there.
   !!
   !! At each u/v face the eddy streamfunction is
   !!     Sfn_unlim = -(KhTh * dy_Cu) * Slope
   !! using the STORED isopycnal slope from the slopes slot.  The per-layer
   !! bolus transport is the vertical difference of the limited
   !! streamfunction, formed by the column recurrence (surface->bed,
   !! uhtot=0 at surface):
   !!     uhD(k) = max( min(Sfn_in_H - uhtot, h_avail_i), -h_avail_{i+1} )
   !!     uhtot  = uhtot + uhD(k)
   !! so `Sum_k uhD = 0` (closes at the bed) — mass/tracer conservative.
   !!
   !! Bottom-blocking (MOM6's rule for the GM streamfunction) acts on the
   !! UNLIMITED streamfunction first: no transport from a donor layer that
   !! lies entirely below the receiving column's bed, and a share scaled by
   !! the fraction above it for a donor layer that straddles it
   !! (`gm_block_below_bed`).  On an open z-level step this is what keeps GM
   !! from pouring deep water through the step into the fillers below the
   !! shallow column's bed.
   !!
   !! Three limiters, in order: (1) safe-streamfunction blend toward a
   !! column-spread return flow where slope > slope_max; (2) mass-
   !! availability rsum bound (the conservation guard keeping each layer
   !! >= H_VANISHED); (3) per-layer donor cap.  The donor side is keyed on
   !! the SIGN of `uhtot` (column i when uhtot<=0, else i+1).
   !!
   !! KhTh is a 2D face field, constant-filled from `[ocean.gm] khth` (the VarMix/MEKE seam adds
   !! to it via +=), CFL-clamped per face.  `gm_src(nx,ny)` carries the GM PE release (>= 0 for
   !! a stable tilted column).
   !!
   !! Bottom-up convention (k=1 bed, k=nz surface; interface K=1 bed,
   !! K=nz+1 surface); the slopes slot zeroes the slope at both caps so the
   !! streamfunction vanishes there and the recurrence closes.
   !!
   !! ### Partial-step z-level faces (`[vcoord] zfixed_closed_faces`)
   !!
   !! Under `z_fixed` a layer that is an inert FILLER on either side of a face (inside the bed or
   !! the ice draft) is a WALL for that layer at that face (`metrics%open_u/open_v == 0`).
   !! Continuity applies that mask to the resolved flux; GM does not pass through it, so GM
   !! builds its overturning on the OPEN part of each face column itself.  With the knob on,
   !! each face first marks its open layers,
   !!     ok(k) = open(k) .and. live(h_W(k)) .and. live(h_E(k))
   !! (`rdb_vl_is_live`), and the recurrence then:
   !!
   !!   * gives a not-`ok` layer ZERO transport and zero availability (`h_avail = 0`, so it adds
   !!     nothing to `rsum`): the streamfunction is carried UNCHANGED across it, so it is 0 at
   !!     the BOTTOM of the open column;
   !!   * closes the column into the TOPMOST open layer `k_top_open` (`uhD(k_top_open) = -uhtot`)
   !!     instead of `k = nz`, so the streamfunction is also 0 at the TOP of the open column (the
   !!     free surface, or the ice base with fillers above it).
   !!
   !! Hence `uhD == 0` on every closed face-layer and filler, and `Sum_k uhD = 0` at every face.
   !! With nothing closed `ok` is all-true, `k_top_open = nz` and the arithmetic is the
   !! full-column form operation for operation.  The slopes slot zeroes slope / N^2 at every
   !! interface not strictly inside a face's open column on this path, so `gm_src` sees only the
   !! open column as well.  Knob OFF => `use_open = .false.`, the masks are never indexed =>
   !! byte-identical.
   !!
   !! Non-finite guard: the streamfunction limiters are `min`/`max` clamps, which nvfortran's
   !! relaxed FP lowers NaN-blind (CLAUDE.md), so a non-finite slope is read as ZERO slope (no GM
   !! at that interface) before any clamp sees it; finite inputs are untouched.
   !!
   !! ### FGNV streamfunction (`use_fgnv`)
   !!
   !! With `use_fgnv` the local `Sfn_unlim` is replaced, per face column, by
   !! the solution of the Ferrari, Griffies, Nurser & Vallis (2010) vertical
   !! boundary-value problem
   !!     c^2 d2(psi)/dz2 - N^2 psi = -N^2 (1+s) psi_unlim,  psi = 0 at surface and bed,
   !! discretised as a symmetric positive-definite tridiagonal system over
   !! the interior interfaces and solved by Thomas (`gm_fgnv_solve_column`,
   !! called from the existing face-column kernels).  `psi_unlim` is the
   !! (bottom-blocked) local streamfunction, built from the same per-interface
   !! diffusivity as the local form (so the EBT structure of `use_ebt_struct`
   !! enters it); the limiter chain then runs unchanged on the SOLVED psi, so
   !! `Sum_k uhD = 0` still holds by construction.
   !! `c^2 = s * c_face^2` with `s = fgnv_filter_scale` and
   !! `c_face = (cg1_L + cg1_R)/2`: the filter scale multiplies the smoothing
   !! TERM, so the effective speed is `sqrt(s)*cg1` (OM3, 0.1: `0.316 cg1`).
   !! `psi_unlim` is amplified by `(1 + s)` before the solve, so the small-`c`
   !! limit is `(1+s)*psi_unlim` and `c^2 = 0` short-circuits to exactly that
   !! (no solve).  `N^2 >= (fgnv_strat_floor*Omega)^2`.  `fgnv_c_min` is
   !! accepted for input parity but not applied.  Away from the caps
   !! (`c/N` small against the vertical scale of the slope) psi follows
   !! psi_unlim; near the surface and bed it is smoothed over the deformation
   !! depth `c/N` and forced to zero, replacing ad-hoc tapering.
   !!
   !! `gm_src` defaults to the PE release `rho0*KH*S^2*N^2*h/4` of the
   !! LOCAL form (`gm_pe_release`), which does not see FGNV, the EBT
   !! structure or the limiters, so with FGNV on it overstates the release
   !! actually performed near the caps.  `src_work`
   !! (`[ocean.gm] gm_src_form = "work"`) instead has `gm_work_source`
   !! replace it by the rate of potential-energy release of the FINAL
   !! transports, face by face (see `gm_work_face`).
   !!
   !! Refs: Gent & McWilliams (1990); Gent et al. (1995); Griffies (1998);
   !! Ferrari, Griffies, Nurser & Vallis (2010), Ocean Modelling 32, 143-156.
#ifdef LFORTRAN_PASSING
   use rdb_constants, only: wp, H_VANISHED, H_DIV_EPS, GRAVITY, OMEGA_EARTH
#else
   use rdb_constants, only: wp, H_VANISHED, H_DIV_EPS, GRAVITY, OMEGA_EARTH, WS_LANES
#endif
   use rdb_array_utils, only: ws_balanced_nwork
   use rdb_column_pool, only: col_pool, column_pool_ensure, column_pool_reserve
   use rdb_grid, only: hgrid_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_isopycnal_slopes, only: ocean_slopes_t
   use rdb_eos, only: eos_t, eos_density_specvol_derivs
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_mem_report, only: arr_bytes
   use rdb_field_pool, only: fld_pool, field_pool_reserve, field_pool_acquire, field_pool_release
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none

#ifdef LFORTRAN_PASSING
   integer, parameter :: WS_LANES = 1
      !! LFortran 0.64 workaround (an imported parameter used as an explicit-shape
      !! dummy bound inside a PURE call becomes an impure getter): `rdb_constants :: WS_LANES` on a CPU build.
#endif
   private

   ! ---- Face-column workspace (a region of `rdb_column_pool :: col_pool`) ----
   ! The u- and v-face column kernels run `nwork` persistent workers over their interior faces;
   ! worker `w` keeps its column scratch in lane `mod(w-1, WS_LANES)+1` of block
   ! `(w-1)/WS_LANES+1` of `ws(WS_LANES, GM_NSLOT, nz+1, nblk)`, read through a dummy
   ! `x(GM_LD, nz+1)` as `x(1, k)` (slot inside the layer index, so every slot is one base plus
   ! a compile-time offset; FORTRAN_STYLE.md).  The scratch follows the run's `nz`.  The face
   ! availability `h_avail` and the open-layer test are recomputed where read, and the two
   ! columns' interface heights come from the per-cell `e_int`, so only these need a slot:
   integer, parameter :: G_RSL = 1, G_RSR = 2
      !! `rsum` of the left / right column: availability above each interface.
   integer, parameter :: G_HH = 3, G_N2K = 4, G_PSIU = 5, G_PSIS = 6, G_CP = 7, G_DP = 8
      !! FGNV: face thickness, N^2, local and solved streamfunction, Thomas sweep.
   integer, parameter :: GM_NSLOT = 8
      !! Slots of `ws`.
   integer, parameter :: GM_LD = WS_LANES*GM_NSLOT
      !! Column stride of a `ws` slot.
   integer, parameter :: GM_NWORK_CAP = merge(32768, 1024, WS_LANES > 1)
      !! Most workers a face kernel uses (`ws_balanced_nwork`); also caps the allocation.

   public :: ocean_gm_t
   public :: gm_compute_transports
   public :: gm_fgnv_solve_column
   public :: gm_work_source
   public :: gm_work_source_impl

   type :: ocean_gm_t
      !! Gent-McWilliams thickness-diffusion state.  All fields default to
      !! the inert (`enable=.false.`) configuration so an ocean run that
      !! never sets `[ocean.gm]` is bit-identical.
      logical :: is_init = .false.
         !! True between `init` and `destroy`; gate on this (never on
         !! `allocated`, which misses the GPU mapping).
      logical :: enable = .false.
         !! Master switch.  Off => `gm_compute_transports` and
         !! `continuity_gm_apply` are no-ops => bit-identity preserved.  Requires the
         !! slopes slot (`[ocean.slopes] enable`); the loud invariant is
         !! checked at configure (`configure_ocean_gm`).
      real(wp) :: khth = 0.0_wp
         !! Thickness-diffusion coefficient KhTh (m^2/s); constant-filled
         !! into the 2D face fields (production 1e2-1e3).
      real(wp) :: khth_max_cfl = 0.1_wp
         !! Fraction of the diffusive CFL the face KH may use:
         !! `KH = min(khth, 0.25*max_cfl/(dt*(idxCu^2+idyCv^2)))`.
      real(wp) :: khth_slope_max = 0.01_wp
         !! Slope magnitude (nondim) above which the safe-streamfunction
         !! blend takes over (`slope_max`).
      real(wp) :: rho0 = 1035.0_wp
         !! Reference density (kg/m^3) for the `gm_src` PE-release scaling.
      logical :: use_fgnv = .false.
         !! FGNV streamfunction BVP on (see module docstring).  Needs the
         !! `cg1` argument of `gm_compute_transports`.
      real(wp) :: fgnv_filter_scale = 1.0_wp
         !! Smoothing-term scale `s`: `c^2 = s*c_face^2`, `psi_unlim` gain `1+s`.
      real(wp) :: fgnv_strat_floor = 1.0e-15_wp
         !! `N^2 >= (floor*Omega)^2` (fraction of the rotation rate).
      logical :: use_ebt_struct = .false.
         !! Give the thickness diffusivity the vertical shape of the
         !! equivalent-barotropic mode (Hallberg 2013; Killworth & Blundell
         !! 2003): at each interior interface the 2-D face KhTh (after the
         !! CFL clamp) is multiplied by the mean of the two straddling
         !! columns' `ebt_struct` in the layer just above that interface.
         !! Needs `ebt_struct` passed to `gm_compute_transports`; off ⇒ the
         !! kernels are byte-identical.
      logical :: src_work = .false.
         !! `[ocean.gm] gm_src_form = "work"`: `gm_work_source` REPLACES
         !! `gm_src` by the PE-release rate of the final bolus transports
         !! (MOM6 `MEKE_GM_SRC_ALT = False`).  Off ⇒ the local form,
         !! bit-identical.

      ! ---- Cached extents ----
      integer :: nx_total = 0
      integer :: ny_total = 0
      integer :: nz_ml = 0

      ! ---- 2D face KhTh fields (CFL-clamped) ----
      real(wp), allocatable :: khth_u(:, :)
         !! Thickness diffusivity at u-faces (m^2/s), `(nx+1,ny)`.
      real(wp), allocatable :: khth_v(:, :)
         !! Thickness diffusivity at v-faces (m^2/s), `(nx,ny+1)`.

      ! ---- Per-layer GM bolus transports (faces) ----
      ! k=1 bed, k=nz surface.  Sum_k over each face is ~0 (closed
      ! overturning).  Step-internal: filled from the current h and spent
      ! by `continuity_gm_apply` in the same outer step (not restart state).
      real(wp), allocatable :: uhD(:, :, :)
         !! GM x-face transport (m^3/s), `(nx+1,ny,nz)`.  Filled every outer
         !! step from the post-dynamics thickness and applied at once by
         !! `continuity_gm_apply`.
      real(wp), allocatable :: vhD(:, :, :)
         !! GM y-face transport (m^3/s), `(nx,ny+1,nz)`.

      ! ---- 2D GM PE-release source (for MEKE) ----
      real(wp), allocatable :: gm_src(:, :)
         !! Potential-energy release `-1/4 Sum_k rho0 KH Slope^2 N^2 h` (W/m^2-ish; >= 0 for a
         !! stable tilted column), `(nx,ny)`.  CARRIED state: filled after the dynamics of step n,
         !! read by `meke_step` at the top of step n+1, so it is in the restart registry (`gm_src`).

      ! ---- Step-internal scratch (not restart state) ----
      ! The interface heights `e_int (nx,ny,nz+1)` (m, bed-up from `z = -D`, interface `k` below
      ! layer `k`) are rebuilt from the current `h_layer` by each kernel that reads them: call
      ! scratch of `gm_compute_transports` / `gm_work_source`, in the shared field pool.
      integer :: nwork = 0
         !! Workers the column workspace is sized for; a face kernel uses
         !! `min(nwork, ws_balanced_nwork(its face count, GM_NWORK_CAP))`.  May be LOWERED after
         !! `init` (a test does), never raised past it.
      integer :: ws_nblk = 0
         !! Blocks of the column workspace, fixed at `init` (`nwork/WS_LANES + 1`: whole blocks
         !! plus the spare one), so lowering `nwork` afterwards cannot drop the spare block.
   contains
      procedure, non_overridable :: init => ocean_gm_init
      procedure, non_overridable :: destroy => ocean_gm_destroy
      procedure, non_overridable :: enter_data => ocean_gm_enter_data
      procedure, non_overridable :: exit_data => ocean_gm_exit_data
      procedure, non_overridable :: bytes => ocean_gm_bytes
   end type ocean_gm_t

contains

   subroutine ocean_gm_init(this, grid, nz_ml)
      !! Allocate the 2D face KhTh fields, per-layer face transports and `gm_src`.  Always
      !! allocates (configure runs after init); host allocation.
      class(ocean_gm_t), intent(inout) :: this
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

      allocate (this%khth_u(nx + 1, ny), source=0.0_wp)
      allocate (this%khth_v(nx, ny + 1), source=0.0_wp)
      allocate (this%uhD(nx + 1, ny, nz), source=0.0_wp)
      allocate (this%vhD(nx, ny + 1, nz), source=0.0_wp)
      allocate (this%gm_src(nx, ny), source=0.0_wp)
      call field_pool_reserve(int(nx, int64)*ny*(nz + 1), 0_int64)
      ! Column scratch for at most one worker per face (fewer on big tiles); the kernels split
      ! their faces evenly within it (`gm_kernel_nwork`).  No compile-time bound on `nz`.
      this%nwork = min(GM_NWORK_CAP, (nx + 1)*(ny + 1))
      this%nwork = ((this%nwork + WS_LANES - 1)/WS_LANES)*WS_LANES
      ! The workspace itself is a `(WS_LANES, GM_NSLOT, nz+1, ws_nblk)` region of the shared
      ! column pool (`rdb_column_pool`; one spare block keeps the last lane's sequence
      ! association conforming), sized before every launch.
      this%ws_nblk = this%nwork/WS_LANES + 1
      call column_pool_reserve(gm_ws_size(nz, this%ws_nblk))
      this%is_init = .true.
   end subroutine ocean_gm_init

   subroutine ocean_gm_destroy(this)
      class(ocean_gm_t), intent(inout) :: this
      this%is_init = .false.
      if (allocated(this%khth_u)) deallocate (this%khth_u)
      if (allocated(this%khth_v)) deallocate (this%khth_v)
      if (allocated(this%uhD)) deallocate (this%uhD)
      if (allocated(this%vhD)) deallocate (this%vhD)
      if (allocated(this%gm_src)) deallocate (this%gm_src)
      this%nwork = 0
      this%ws_nblk = 0
      this%nx_total = 0
      this%ny_total = 0
      this%nz_ml = 0
   end subroutine ocean_gm_destroy

   subroutine ocean_gm_enter_data(this)
      ! Poly TBP delegating to a `type(...)`-arg `_impl` (bare polymorphic `copyin(this)` maps
      ! the stack descriptor, which crashes on AMD).
      class(ocean_gm_t), intent(inout) :: this
      select type (this)
      type is (ocean_gm_t)
         call ocean_gm_enter_data_impl(this)
      end select
   end subroutine ocean_gm_enter_data

   subroutine ocean_gm_enter_data_impl(this)
      type(ocean_gm_t), intent(inout) :: this
      if (.not. this%is_init) return
      !$acc enter data copyin(this%khth_u, this%khth_v)
      !$acc enter data copyin(this%uhD, this%vhD, this%gm_src)
   end subroutine ocean_gm_enter_data_impl

   subroutine ocean_gm_exit_data(this)
      class(ocean_gm_t), intent(inout) :: this
      select type (this)
      type is (ocean_gm_t)
         call ocean_gm_exit_data_impl(this)
      end select
   end subroutine ocean_gm_exit_data

   subroutine ocean_gm_exit_data_impl(this)
      type(ocean_gm_t), intent(inout) :: this
      if (.not. this%is_init) return
      !$acc exit data delete(this%uhD, this%vhD, this%gm_src)
      !$acc exit data delete(this%khth_u, this%khth_v)
   end subroutine ocean_gm_exit_data_impl

   ! =================================================================
   ! Compute kernel
   ! =================================================================

   subroutine gm_compute_transports(grid, metrics, this, slopes, ms, dt, &
                                    khth_ext_u, khth_ext_v, ebt_struct, cg1)
      !! Fill `uhD`/`vhD` (m^3/s) with the GM bolus thickness transport and
      !! `gm_src` with the PE release, from the CURRENT `ms%h_layer` and the
      !! stored slopes.  Run every outer step AFTER the dynamics, and
      !! immediately followed by `continuity_gm_apply` with the SAME `dt`
      !! and the same, untouched `h_layer`: the availability cap
      !! `A·(h − H_VANISHED)/(4·dt)` bounds that `h` and no other (see the
      !! module docstring).  No-op when disabled, uninitialised, or the
      !! slopes slot is absent/disabled.
      !!
      !! `khth_ext_u/khth_ext_v` (optional): spatially-varying PRE-CFL base KhTh face field from
      !! VarMix.  When present the per-face CFL clamp uses it instead of the scalar `khth`.
      !!
      !! `ebt_struct` (with `this%use_ebt_struct`): the vertical shape of
      !! KhTh.  At interior interface `K` of a face the 2-D face KhTh is
      !! multiplied by `½(ebt_struct(L,ka) + ebt_struct(R,ka))`, `ka = K`
      !! the layer just ABOVE the interface (bottom-up: layer `k` lies
      !! between interfaces `k` and `k+1`).
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_gm_t), intent(inout) :: this
      type(ocean_slopes_t), intent(in) :: slopes
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: dt
      real(wp), intent(in), optional :: khth_ext_u(:, :)
      real(wp), intent(in), optional :: khth_ext_v(:, :)
      real(wp), intent(in), optional, contiguous :: ebt_struct(:, :, :)
         !! `ocean_wave_speed_t%ebt_struct` `(nx,ny,nz)`; read only when
         !! `this%use_ebt_struct` (required then).
      real(wp), intent(in), optional, contiguous :: cg1(:, :)
         !! First-baroclinic wave speed (m/s, cell centres) from the wave-speed
         !! slot; read only when `this%use_fgnv` (required then).

      integer :: nx, ny, nz
      logical :: use_ext, use_open, use_struct, use_fg

      if (.not. this%is_init) return
      if (.not. this%enable) return
      if (.not. slopes%is_init) return
      if (.not. allocated(ms%h_layer)) return
      if (.not. allocated(slopes%slope_x)) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      if (this%nz_ml /= nz) return
      if (slopes%nz_ml /= nz) return

      ! Call scratch: the interface heights `e_int (nx,ny,nz+1)` at the start of the field pool.
      call field_pool_acquire(int(nx, int64)*ny*(nz + 1), 0_int64, "gm")
      use_ext = present(khth_ext_u) .and. present(khth_ext_v)
      use_open = metrics%use_closed_faces
      use_fg = this%use_fgnv
      if (use_fg .and. .not. present(cg1)) then
         error stop "gm_compute_transports: use_fgnv requires the cg1 argument"
      end if

      use_struct = this%use_ebt_struct .and. present(ebt_struct)
      if (this%use_ebt_struct .and. .not. present(ebt_struct)) then
         error stop "gm_compute_transports: use_ebt_struct needs the ebt_struct field"
      end if
      if (use_struct) then
         if (size(ebt_struct, 1) /= nx .or. size(ebt_struct, 2) /= ny .or. &
             size(ebt_struct, 3) /= nz) then
            error stop "gm_compute_transports: ebt_struct extent mismatch (needs use_ebt)"
         end if
         if (use_fg) then
            call gm_dispatch(.true., ebt_struct, cg1)
         else
            call gm_dispatch(.true., ebt_struct, metrics%areaT)
         end if
      else
         ! Inert, device-present stand-in with the dummy's shape; never read.
         if (use_fg) then
            call gm_dispatch(.false., ms%h_layer, cg1)
         else
            call gm_dispatch(.false., ms%h_layer, metrics%areaT)
         end if
      end if
      call field_pool_release("gm")

   contains

      subroutine gm_dispatch(use_struct_in, ebt, cgd)
         !! The four `gm_compute_impl` call shapes (open/ext), with the
         !! structure field handed over as an explicit-shape actual.
         logical, intent(in) :: use_struct_in
         real(wp), intent(in) :: ebt(nx, ny, nz)
         real(wp), intent(in) :: cgd(nx, ny)
            !! `cg1` when FGNV is on, else an inert `(nx,ny)` stand-in.
         call column_pool_ensure(gm_ws_size(nz, this%ws_nblk))
         ! Explicit-shape flat-impl: pass the top-level allocatables so NVHPC does not
         ! descriptor-walk per launch.  Without the external VarMix base, `this%khth_u/khth_v` is a
         ! placeholder for the `khth_ext_*` dummy, gated off with `use_ext`.
         !
         ! The z-level open masks follow the continuity convention (the `open_f` dummy of the
         ! barotropic renormaliser): with the knob OFF they are `(1,1,1)` placeholders, and NVHPC takes
         ! an explicit-shape dummy's present-check extent from its DECLARED bounds, so the placeholder
         ! aborts `mem:separate` ("partially present") even though `use_open = .false.` never indexes
         ! it.  The knob-off calls therefore pass the slopes' own read-only `slope_x`/`slope_y`
         ! (`(nx+1,ny,nz+1)`/`(nx,ny+1,nz+1)`, device-mapped) as the inert stand-in.
         if (use_open) then
            if (use_ext) then
               call gm_compute_impl(nx, ny, nz, dt, this%khth, this%khth_max_cfl, &
                                    this%khth_slope_max, this%rho0, use_ext, use_open, &
                                    metrics%dy_cu, metrics%dx_cv, metrics%idxCu, &
                                    metrics%idyCv, metrics%idyCu, metrics%idxCv, &
                                    metrics%areaT, metrics%wet_u, metrics%wet_v, &
                                    ms%h_layer, slopes%bathy, slopes%slope_x, slopes%slope_y, &
                                    slopes%n2_u, slopes%n2_v, khth_ext_u, khth_ext_v, &
                                    metrics%open_u, metrics%open_v, &
                                    this%khth_u, this%khth_v, &
                                    this%uhD, this%vhD, this%gm_src, &
                                    use_struct_in, ebt, &
                                    use_fg, this%fgnv_filter_scale, this%fgnv_strat_floor, cgd, &
                                    fld_pool(1), this%nwork, nz + 1, this%ws_nblk, col_pool)
            else
               call gm_compute_impl(nx, ny, nz, dt, this%khth, this%khth_max_cfl, &
                                    this%khth_slope_max, this%rho0, use_ext, use_open, &
                                    metrics%dy_cu, metrics%dx_cv, metrics%idxCu, &
                                    metrics%idyCv, metrics%idyCu, metrics%idxCv, &
                                    metrics%areaT, metrics%wet_u, metrics%wet_v, &
                                    ms%h_layer, slopes%bathy, slopes%slope_x, slopes%slope_y, &
                                    slopes%n2_u, slopes%n2_v, this%khth_u, this%khth_v, &
                                    metrics%open_u, metrics%open_v, &
                                    this%khth_u, this%khth_v, &
                                    this%uhD, this%vhD, this%gm_src, &
                                    use_struct_in, ebt, &
                                    use_fg, this%fgnv_filter_scale, this%fgnv_strat_floor, cgd, &
                                    fld_pool(1), this%nwork, nz + 1, this%ws_nblk, col_pool)
            end if
         else if (use_ext) then
            call gm_compute_impl(nx, ny, nz, dt, this%khth, this%khth_max_cfl, &
                                 this%khth_slope_max, this%rho0, use_ext, use_open, &
                                 metrics%dy_cu, metrics%dx_cv, metrics%idxCu, &
                                 metrics%idyCv, metrics%idyCu, metrics%idxCv, &
                                 metrics%areaT, metrics%wet_u, metrics%wet_v, &
                                 ms%h_layer, slopes%bathy, slopes%slope_x, slopes%slope_y, &
                                 slopes%n2_u, slopes%n2_v, khth_ext_u, khth_ext_v, &
                                 slopes%slope_x, slopes%slope_y, &
                                 this%khth_u, this%khth_v, &
                                 this%uhD, this%vhD, this%gm_src, &
                                 use_struct_in, ebt, &
                                 use_fg, this%fgnv_filter_scale, this%fgnv_strat_floor, cgd, &
                                 fld_pool(1), this%nwork, nz + 1, this%ws_nblk, col_pool)
         else
            call gm_compute_impl(nx, ny, nz, dt, this%khth, this%khth_max_cfl, &
                                 this%khth_slope_max, this%rho0, use_ext, use_open, &
                                 metrics%dy_cu, metrics%dx_cv, metrics%idxCu, &
                                 metrics%idyCv, metrics%idyCu, metrics%idxCv, &
                                 metrics%areaT, metrics%wet_u, metrics%wet_v, &
                                 ms%h_layer, slopes%bathy, slopes%slope_x, slopes%slope_y, &
                                 slopes%n2_u, slopes%n2_v, this%khth_u, this%khth_v, &
                                 slopes%slope_x, slopes%slope_y, &
                                 this%khth_u, this%khth_v, &
                                 this%uhD, this%vhD, this%gm_src, &
                                 use_struct_in, ebt, &
                                 use_fg, this%fgnv_filter_scale, this%fgnv_strat_floor, cgd, &
                                 fld_pool(1), this%nwork, nz + 1, this%ws_nblk, col_pool)
         end if
      end subroutine gm_dispatch
   end subroutine gm_compute_transports

   subroutine gm_compute_impl(nx, ny, nz, dt, khth, khth_max_cfl, slope_max, &
                              rho0, use_ext, use_open, dy_cu, dx_cv, idxCu, &
                              idyCv, idyCu, idxCv, areaT, wet_u, wet_v, h_layer, &
                              bathy, slope_x, slope_y, &
                              n2_u, n2_v, khth_ext_u, khth_ext_v, open_u, open_v, &
                              khth_u, khth_v, uhD, vhD, gm_src, &
                              use_struct, ebt_struct, &
                              use_fgnv, fgnv_filter_scale, fgnv_strat_floor, cg1, &
                              e_int, nwork_ws, nzw, nblk, ws)
      !! Flat-impl GM kernel.  Passes: CFL-clamp the 2D face KhTh, the
      !! u-face and v-face column recurrences into `uhD`/`vhD`, the
      !! `gm_src` PE release.  Each face's column sweep is serial in k (the
      !! `uhtot` recurrence) but faces parallelise over (i,j).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt, khth, khth_max_cfl, slope_max, rho0
      logical, intent(in) :: use_ext
      logical, intent(in) :: use_open
         !! z-level closed faces active (`metrics%use_closed_faces`).
         !! `.false.` ⇒ `open_u`/`open_v` are never indexed.
      real(wp), intent(in) :: dy_cu(nx + 1, ny)
      real(wp), intent(in) :: dx_cv(nx, ny + 1)
      real(wp), intent(in) :: idxCu(nx + 1, ny)
      real(wp), intent(in) :: idyCv(nx, ny + 1)
      real(wp), intent(in) :: idyCu(nx + 1, ny)
      real(wp), intent(in) :: idxCv(nx, ny + 1)
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: wet_u(nx + 1, ny)
      real(wp), intent(in) :: wet_v(nx, ny + 1)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: bathy(nx, ny)
         !! Bed depth `D` (m, positive down; `slopes%bathy`): the column bed is at `z = −D`.
      real(wp), intent(in) :: slope_x(nx + 1, ny, nz + 1)
      real(wp), intent(in) :: slope_y(nx, ny + 1, nz + 1)
      real(wp), intent(in) :: n2_u(nx + 1, ny, nz + 1)
      real(wp), intent(in) :: n2_v(nx, ny + 1, nz + 1)
      real(wp), intent(in) :: khth_ext_u(nx + 1, ny)
      real(wp), intent(in) :: khth_ext_v(nx, ny + 1)
      real(wp), intent(in) :: open_u(nx + 1, ny, nz)
         !! Per-layer 0/1 u-face open mask (`metrics%open_u`), read only
         !! when `use_open`; an inert device-present stand-in otherwise.
      real(wp), intent(in) :: open_v(nx, ny + 1, nz)
         !! v-face twin of `open_u`.
      real(wp), intent(out) :: khth_u(nx + 1, ny)
      real(wp), intent(out) :: khth_v(nx, ny + 1)
      real(wp), intent(out) :: uhD(nx + 1, ny, nz)
      real(wp), intent(out) :: vhD(nx, ny + 1, nz)
      real(wp), intent(out) :: gm_src(nx, ny)
      logical, intent(in) :: use_struct
      logical, intent(in) :: use_fgnv
         !! FGNV BVP on.  `.false.` ⇒ `cg1` and the two scalars below are
         !! never read (`cg1` is then an inert device-present stand-in).
      real(wp), intent(in) :: fgnv_filter_scale, fgnv_strat_floor
      real(wp), intent(in) :: cg1(nx, ny)
         !! EBT vertical structure of KhTh on (`[ocean.gm] use_ebt_struct`).
      real(wp), intent(in) :: ebt_struct(nx, ny, nz)
         !! T-cell EBT structure; an inert device-present stand-in when
         !! `use_struct = .false.` (never indexed).
      real(wp), intent(out) :: e_int(nx, ny, nz + 1)
         !! Scratch: interface heights (`gm_interface_heights`).
      integer, intent(in) :: nwork_ws
         !! Workers `ws` holds (`ocean_gm_t%nwork`).
      integer, intent(in) :: nzw, nblk
         !! Extents of `ws` (`size(ws, 3)`, `size(ws, 4)`).
      real(wp), intent(inout) :: ws(WS_LANES, GM_NSLOT, nzw, nblk)

      real(wp) :: i_smax2, i4dt, n2_floor
      integer :: i, j, k

      i_smax2 = 1.0_wp/(slope_max*slope_max)
      i4dt = 1.0_wp/(4.0_wp*dt)
      n2_floor = (fgnv_strat_floor*OMEGA_EARTH)**2

      ! ---- 1. CFL-clamp the constant KhTh onto the 2D face fields, using
      ! native face metrics (idxCu/idyCu at u-faces, idxCv/idyCv at
      ! v-faces) — exact on curvilinear grids.  Wall faces -> 0.
      call gm_clamp_khth(nx, ny, dt, khth, khth_max_cfl, use_ext, &
                         khth_ext_u, khth_ext_v, idxCu, idyCu, &
                         idxCv, idyCv, wet_u, wet_v, khth_u, khth_v)

      ! ---- 2. Interface heights of every column (both face kernels read them).
      call gm_interface_heights(nx, ny, nz, bathy, h_layer, e_int)

      ! ---- 3. u-face bolus transport (column recurrence).
      do concurrent(k=1:nz, j=1:ny)
         uhD(1, j, k) = 0.0_wp
         uhD(nx + 1, j, k) = 0.0_wp
      end do
      call gm_column_dir(1, nx, ny, nz, nx + 1, ny, i_smax2, i4dt, use_open, &
                         dy_cu, areaT, h_layer, e_int, slope_x, khth_u, open_u, uhD, &
                         use_struct, ebt_struct, &
                         use_fgnv, fgnv_filter_scale, n2_floor, cg1, n2_u, &
                         gm_kernel_nwork(nwork_ws, (nx - 1)*ny), nzw, nblk, ws)

      ! ---- 4. v-face bolus transport (mirror).
      do concurrent(k=1:nz, i=1:nx)
         vhD(i, 1, k) = 0.0_wp
         vhD(i, ny + 1, k) = 0.0_wp
      end do
      call gm_column_dir(2, nx, ny, nz, nx, ny + 1, i_smax2, i4dt, use_open, &
                         dx_cv, areaT, h_layer, e_int, slope_y, khth_v, open_v, vhD, &
                         use_struct, ebt_struct, &
                         use_fgnv, fgnv_filter_scale, n2_floor, cg1, n2_v, &
                         gm_kernel_nwork(nwork_ws, nx*(ny - 1)), nzw, nblk, ws)

      ! ---- 5. gm_src PE release (cell centres).
      call gm_pe_release(nx, ny, nz, slope_max, rho0, h_layer, &
                         slope_x, slope_y, n2_u, n2_v, khth_u, khth_v, gm_src, &
                         use_struct, ebt_struct)
   end subroutine gm_compute_impl

   pure subroutine gm_clamp_khth(nx, ny, dt, khth, khth_max_cfl, use_ext, &
                                 khth_ext_u, khth_ext_v, idxCu, idyCu, &
                                 idxCv, idyCv, wet_u, wet_v, khth_u, khth_v)
      !! Fill the 2D face KhTh fields from the per-face base, CFL-clamped
      !! per face (native u-face idxCu/idyCu, v-face idxCv/idyCv) and zeroed
      !! on wall faces.  Base = VarMix `khth_ext_*` when `use_ext`, else the
      !! scalar `khth`; the same diffusive-CFL `min` is applied either way.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: dt, khth, khth_max_cfl
      logical, intent(in) :: use_ext
      real(wp), intent(in) :: khth_ext_u(nx + 1, ny)
      real(wp), intent(in) :: khth_ext_v(nx, ny + 1)
      real(wp), intent(in) :: idxCu(nx + 1, ny)
      real(wp), intent(in) :: idyCu(nx + 1, ny)
      real(wp), intent(in) :: idxCv(nx, ny + 1)
      real(wp), intent(in) :: idyCv(nx, ny + 1)
      real(wp), intent(in) :: wet_u(nx + 1, ny)
      real(wp), intent(in) :: wet_v(nx, ny + 1)
      real(wp), intent(out) :: khth_u(nx + 1, ny)
      real(wp), intent(out) :: khth_v(nx, ny + 1)
      integer :: i, j
      real(wp) :: idy2, idx2, kh_cfl, denom, base

      ! u-faces: native idxCu/idyCu at the u-point.
      do concurrent(j=1:ny, i=1:nx + 1) local(idy2, idx2, kh_cfl, denom, base)
         khth_u(i, j) = 0.0_wp
         if (i >= 2 .and. i <= nx .and. wet_u(i, j) > 0.0_wp) then
            base = khth
            if (use_ext) base = khth_ext_u(i, j)
            idx2 = idxCu(i, j)*idxCu(i, j)
            idy2 = idyCu(i, j)*idyCu(i, j)
            denom = dt*(idx2 + idy2)
            kh_cfl = base
            if (denom > 0.0_wp) kh_cfl = min(base, 0.25_wp*khth_max_cfl/denom)
            khth_u(i, j) = kh_cfl
         end if
      end do
      ! v-faces: native idxCv/idyCv at the v-point.
      do concurrent(j=1:ny + 1, i=1:nx) local(idy2, idx2, kh_cfl, denom, base)
         khth_v(i, j) = 0.0_wp
         if (j >= 2 .and. j <= ny .and. wet_v(i, j) > 0.0_wp) then
            base = khth
            if (use_ext) base = khth_ext_v(i, j)
            idy2 = idyCv(i, j)*idyCv(i, j)
            idx2 = idxCv(i, j)*idxCv(i, j)
            denom = dt*(idx2 + idy2)
            kh_cfl = base
            if (denom > 0.0_wp) kh_cfl = min(base, 0.25_wp*khth_max_cfl/denom)
            khth_v(i, j) = kh_cfl
         end if
      end do
   end subroutine gm_clamp_khth

   pure function gm_h_frac(h_avail_k, rsum_k) result(hf)
      !$acc routine seq
      !! Donor mass fraction `h_avail(k)/rsum_above(k)` (0 when no mass is
      !! available above).  `rsum_above(k)` is the cumulative availability
      !! from the surface down to and including layer k, so `hf in [0,1]`.
      real(wp), intent(in) :: h_avail_k, rsum_k
      real(wp) :: hf
      hf = 0.0_wp
      if (h_avail_k > 0.0_wp) hf = h_avail_k/(rsum_k + H_DIV_EPS)
   end function gm_h_frac

   pure subroutine gm_interface_heights(nx, ny, nz, bathy, h_layer, e_int)
      !! Interface heights of every column, bed-up from `z = -D`:
      !! `e(1) = -bathy`, `e(k+1) = e(k) + h(k)` (the face kernels and
      !! `gm_work_face` read them for the bottom-blocking limiter and the PE
      !! work).  One build per cell instead of one per face side.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: bathy(nx, ny)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(out) :: e_int(nx, ny, nz + 1)
      integer :: i, j, k

      do concurrent(j=1:ny, i=1:nx) local(k)
         e_int(i, j, 1) = -bathy(i, j)
         do k = 1, nz
            e_int(i, j, k + 1) = e_int(i, j, k) + h_layer(i, j, k)
         end do
      end do
   end subroutine gm_interface_heights

   pure function gm_kernel_nwork(nwork_ws, ncol) result(nwork)
      !! Workers for a face kernel over `ncol` faces: the balanced count
      !! (`ws_balanced_nwork`), never more than the workspace holds.
      integer, intent(in) :: nwork_ws, ncol
      integer :: nwork
      nwork = max(1, min(nwork_ws, ws_balanced_nwork(ncol, GM_NWORK_CAP)))
   end function gm_kernel_nwork

   pure function gm_face_ok(use_open, open_k, h_l, h_r) result(ok)
      !$acc routine seq
      !! Layer `k` is part of the face's OPEN column: always without closed
      !! faces, else when the face layer is open and live on both sides.
      logical, intent(in) :: use_open
      real(wp), intent(in) :: open_k, h_l, h_r
      logical :: ok
      ok = .true.
      if (use_open) ok = open_k > 0.5_wp .and. rdb_vl_is_live(h_l) .and. rdb_vl_is_live(h_r)
   end function gm_face_ok

   pure function gm_hav(i4dt, area, h) result(hav)
      !$acc routine seq
      !! Transport a layer can give up in one step: `A·(h − H_VANISHED)/(4·dt)`, at least 0.
      real(wp), intent(in) :: i4dt, area, h
      real(wp) :: hav
      hav = max(i4dt*area*(h - H_VANISHED), 0.0_wp)
   end function gm_hav

   pure subroutine gm_column_dir(dir, nx, ny, nz, nfx, nfy, i_smax2, i4dt, use_open, &
                                 dl, areaT, h_layer, e_int, slope, khth_f, open_f, uh, &
                                 use_struct, ebt_struct, &
                                 use_fgnv, fgnv_filter_scale, n2_floor, cg1, n2_f, &
                                 nwork, nzw, nblk, ws)
      !! GM streamfunction + bolus-transport column recurrence on the interior
      !! u-faces (`dir = 1`, `i = 2..nx`, columns `i-1 | i`) or v-faces
      !! (`dir = 2`, `j = 2..ny`, columns `j-1 | j`).  `nwork` persistent
      !! workers split the faces; each face is `gm_face_column`.  The face
      !! arrays are `(nfx, nfy)`: `(nx+1, ny)` for u, `(nx, ny+1)` for v.
      integer, intent(in) :: dir
      integer, intent(in) :: nx, ny, nz, nfx, nfy
      real(wp), intent(in) :: i_smax2, i4dt
      logical, intent(in) :: use_open
      real(wp), intent(in) :: dl(nfx, nfy)
         !! Face length (`dy_cu` / `dx_cv`).
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: e_int(nx, ny, nz + 1)
      real(wp), intent(in) :: slope(nfx, nfy, nz + 1)
      real(wp), intent(in) :: khth_f(nfx, nfy)
      real(wp), intent(in) :: open_f(nfx, nfy, nz)
         !! Per-layer 0/1 face open mask, read only when `use_open`.
      real(wp), intent(inout) :: uh(nfx, nfy, nz)
      logical, intent(in) :: use_struct
      real(wp), intent(in) :: ebt_struct(nx, ny, nz)
      logical, intent(in) :: use_fgnv
      real(wp), intent(in) :: fgnv_filter_scale, n2_floor
      real(wp), intent(in) :: cg1(nx, ny)
      real(wp), intent(in) :: n2_f(nfx, nfy, nz + 1)
      integer, intent(in) :: nwork
         !! Workers (`gm_kernel_nwork`).
      integer, intent(in) :: nzw, nblk
         !! Extents of `ws` (`size(ws, 3)`, `size(ws, 4)`).
      real(wp), intent(inout) :: ws(WS_LANES, GM_NSLOT, nzw, nblk)
      integer :: w, lane, blk, f, nfi

      ! `nblk - 1`: the last block is the spare one the helpers' sequence association needs.
      if (nzw < nz + 1 .or. (nwork + WS_LANES - 1)/WS_LANES > nblk - 1) then
         error stop "gm_column_dir: workspace smaller than nz+1 levels x nwork workers + spare block"
      end if
      if (dir == 1) then
         nfi = (nx - 1)*ny
      else
         nfi = nx*(ny - 1)
      end if
      !$acc data present(ws)
      if (dir == 1) then
         do concurrent(w=1:nwork) local(lane, blk, f)
            lane = mod(w - 1, WS_LANES) + 1
            blk = (w - 1)/WS_LANES + 1
            !$acc loop seq
            do f = w, nfi, nwork
               call gm_face_column(1, f, nx, ny, nz, nfx, nfy, i_smax2, i4dt, use_open, &
                                   dl, areaT, h_layer, e_int, slope, khth_f, open_f, uh, &
                                   use_struct, ebt_struct, use_fgnv, fgnv_filter_scale, &
                                   n2_floor, cg1, n2_f, nzw, ws(lane, 1, 1, blk))
            end do
         end do
      else
         do concurrent(w=1:nwork) local(lane, blk, f)
            lane = mod(w - 1, WS_LANES) + 1
            blk = (w - 1)/WS_LANES + 1
            !$acc loop seq
            do f = w, nfi, nwork
               call gm_face_column(2, f, nx, ny, nz, nfx, nfy, i_smax2, i4dt, use_open, &
                                   dl, areaT, h_layer, e_int, slope, khth_f, open_f, uh, &
                                   use_struct, ebt_struct, use_fgnv, fgnv_filter_scale, &
                                   n2_floor, cg1, n2_f, nzw, ws(lane, 1, 1, blk))
            end do
         end do
      end if
      !$acc end data
   end subroutine gm_column_dir

   pure subroutine gm_face_column(dir, f, nx, ny, nz, nfx, nfy, i_smax2, i4dt, use_open, &
                                  dl, areaT, h_layer, e_int, slope, khth_f, open_f, uh, &
                                  use_struct, ebt_struct, use_fgnv, fgnv_filter_scale, &
                                  n2_floor, cg1, n2_f, nzw, wsl)
      !$acc routine seq
      !! One interior face `f` of `gm_column_dir`, between the left column
      !! `(il, jl)` (west / south) and the right column `(ir, jr)`.
      !! Bottom-up sweep: interior interfaces Kr=2 (bed-most) -> nz
      !! (surface-most), uhtot=0 at the bed; the surface BC (Sfn=0 at
      !! Kr=nz+1) is closed after the loop by `uh(nz)=-uhtot`, giving
      !! `Sum_k uh=0` exactly.  Interface Kr straddles ka=Kr (above) and
      !! kb=Kr-1 (below) and fills LAYER kb; the rsum bound keys on ka, the
      !! donor `h_frac` and per-layer cap on kb.
      !!
      !! OPEN COLUMN (`use_open`, `[vcoord] zfixed_closed_faces`): a layer is
      !! part of the face column only if `gm_face_ok` (open, and live on both
      !! sides).  A layer outside it has nothing available and gets `uh = 0`,
      !! leaving `uhtot` (the streamfunction at its top) unchanged, and the
      !! closure lands in the topmost open layer `ktop` instead of `nz` —
      !! Sfn = 0 at the bottom AND the top of the open column (see the module
      !! docstring).  `use_open = .false.` ⇒ every layer open, `ktop = nz`:
      !! the full-column recurrence verbatim.
      !!
      !! EBT structure (`use_struct`): interior interface `Kr` has layer
      !! `ka = Kr` above it, so its diffusivity is
      !! `kh*½(ebt_struct(L,ka) + ebt_struct(R,ka))` (Hallberg 2013).
      !!
      !! DIVERGENCE (MOM6 nk_linear): MOM6's `thickness_diffuse_full` uses `nk_linear =
      !! max(GV%nkml, 1)`, and in ALE mode `GV%nkml = 0`, so its top layer always takes a linear
      !! return-flow closure ("Balance the deeper flow with a return flow uniformly distributed
      !! though the remaining near-surface layers"; MOM6 is top-down, so `k <= nk_linear` is the
      !! SURFACE region).  Here the layout is bottom-up and this column's `kb = k - 1` is the layer
      !! BELOW the interface, so porting `nk_linear=1` as written would put the return-flow region
      !! at the SEABED.  There is no `nk_linear` field: the limited path runs for every `kb >= 1`.
      !! A correct surface linear return-flow region is a documented physics divergence from MOM6's
      !! default GM (it would change GM answers and needs an analytical test, Psi -> 0 through the
      !! top layer).
      !!
      !! `wsl` is the worker's lane of the column workspace in `col_pool` (`ws(lane, 1, 1, blk)`),
      !! indexed `(1, slot, k)`.
      integer, intent(in) :: dir, f
      integer, intent(in) :: nx, ny, nz, nfx, nfy
      real(wp), intent(in) :: i_smax2, i4dt
      logical, intent(in) :: use_open
      real(wp), intent(in) :: dl(nfx, nfy)
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: e_int(nx, ny, nz + 1)
      real(wp), intent(in) :: slope(nfx, nfy, nz + 1)
      real(wp), intent(in) :: khth_f(nfx, nfy)
      real(wp), intent(in) :: open_f(nfx, nfy, nz)
      real(wp), intent(inout) :: uh(nfx, nfy, nz)
      logical, intent(in) :: use_struct
      real(wp), intent(in) :: ebt_struct(nx, ny, nz)
      logical, intent(in) :: use_fgnv
      real(wp), intent(in) :: fgnv_filter_scale, n2_floor
      real(wp), intent(in) :: cg1(nx, ny)
      real(wp), intent(in) :: n2_f(nfx, nfy, nz + 1)
      integer, intent(in) :: nzw
      real(wp), intent(inout) :: wsl(WS_LANES, GM_NSLOT, nzw)

      integer :: a, b, il, jl, ir, jr, k, ka, kb, ktop
      real(wp) :: uhtot, slp, s2r, sfn_unlim, sfn_safe, sfn_est, sfn_in_h
      real(wp) :: h_frac_d, uhd_k, kh, khk, hav_l, hav_r, cgf, c2
      logical :: fg

      if (dir == 1) then
         a = mod(f - 1, nx - 1) + 2
         b = (f - 1)/(nx - 1) + 1
         il = a - 1
         jl = b
      else
         a = mod(f - 1, nx) + 1
         b = (f - 1)/nx + 2
         il = a
         jl = b - 1
      end if
      ir = a
      jr = b
      kh = khth_f(a, b)

      ! The face's OPEN column (every layer without closed faces).
      ktop = 0
      !$acc loop seq
      do k = nz, 1, -1
         if (gm_face_ok(use_open, open_f(a, b, k), h_layer(il, jl, k), h_layer(ir, jr, k))) then
            ktop = k
            exit
         end if
      end do

      ! Cumulative availability from the SURFACE down:
      ! rsum(k) = Sum_{k'=k}^{nz} h_avail(k') (mass above interface k).
      ! A layer outside the open column has nothing available here.
      wsl(1, G_RSL, nz + 1) = 0.0_wp
      wsl(1, G_RSR, nz + 1) = 0.0_wp
      !$acc loop seq
      do k = nz, 1, -1
         if (gm_face_ok(use_open, open_f(a, b, k), h_layer(il, jl, k), h_layer(ir, jr, k))) then
            hav_l = gm_hav(i4dt, areaT(il, jl), h_layer(il, jl, k))
            hav_r = gm_hav(i4dt, areaT(ir, jr), h_layer(ir, jr, k))
         else
            hav_l = 0.0_wp
            hav_r = 0.0_wp
         end if
         wsl(1, G_RSL, k) = wsl(1, G_RSL, k + 1) + hav_l
         wsl(1, G_RSR, k) = wsl(1, G_RSR, k + 1) + hav_r
      end do

      ! FGNV: replace the local streamfunction by the BVP solution on the
      ! open column (interfaces 2..ktop; zero at the bed and above ktop).
      ! `psiu` is built from the SAME per-interface diffusivity as the
      ! local form (`khk` under the EBT structure, else `kh`).
      fg = .false.
      if (use_fgnv .and. ktop >= 2) then
         cgf = 0.5_wp*(cg1(il, jl) + cg1(ir, jr))
         if (.not. ieee_is_finite(cgf)) cgf = 0.0_wp
         c2 = fgnv_filter_scale*cgf*cgf
         fg = .true.
         !$acc loop seq
         do k = 1, ktop
            wsl(1, G_HH, k) = max(2.0_wp*h_layer(il, jl, k)*h_layer(ir, jr, k)/ &
                                  (h_layer(il, jl, k) + h_layer(ir, jr, k) + H_DIV_EPS), H_VANISHED)
         end do
         wsl(1, G_PSIU, 1) = 0.0_wp
         wsl(1, G_PSIU, ktop + 1) = 0.0_wp
         wsl(1, G_N2K, 1) = n2_floor
         wsl(1, G_N2K, ktop + 1) = n2_floor
         !$acc loop seq
         do k = 2, ktop
            slp = slope(a, b, k)
            if (.not. ieee_is_finite(slp)) slp = 0.0_wp
            if (use_struct) then
               khk = kh*(0.5_wp*(ebt_struct(il, jl, k) + ebt_struct(ir, jr, k)))
               wsl(1, G_PSIU, k) = gm_block_below_bed(-(khk*dl(a, b))*slp, &
                                                      e_int(il, jl, k), e_int(il, jl, k - 1), &
                                                      e_int(ir, jr, 1), e_int(ir, jr, k), &
                                                      e_int(ir, jr, k - 1), e_int(il, jl, 1))
            else
               wsl(1, G_PSIU, k) = gm_block_below_bed(-(kh*dl(a, b))*slp, &
                                                      e_int(il, jl, k), e_int(il, jl, k - 1), &
                                                      e_int(ir, jr, 1), e_int(ir, jr, k), &
                                                      e_int(ir, jr, k - 1), e_int(il, jl, 1))
            end if
            wsl(1, G_N2K, k) = gm_fgnv_n2(n2_f(a, b, k), n2_floor)
         end do
         call gm_fgnv_solve_column_l(GM_LD, ktop, c2, 1.0_wp + fgnv_filter_scale, &
                                     wsl(1, G_HH, 1), wsl(1, G_N2K, 1), wsl(1, G_PSIU, 1), &
                                     wsl(1, G_PSIS, 1), wsl(1, G_CP, 1), wsl(1, G_DP, 1))
      end if

      ! Sweep interior interfaces bed-most (Kr=2) -> surface-most (Kr=nz).
      uhtot = 0.0_wp
      uh(a, b, nz) = 0.0_wp
      !$acc loop seq
      do k = 2, nz       ! k is the interface index Kr
         ka = k           ! layer above interface (surface side)
         kb = k - 1       ! layer below interface (bed side) -> uh(kb)
         if (.not. gm_face_ok(use_open, open_f(a, b, kb), h_layer(il, jl, kb), &
                              h_layer(ir, jr, kb)) .or. kb >= ktop) then
            ! Outside the open column, or its top layer (closed below):
            ! no transport, Sfn carried unchanged across it.
            uh(a, b, kb) = 0.0_wp
            cycle
         end if
         slp = slope(a, b, k)
         ! NaN-safe: a non-finite slope must not reach the min/max
         ! limiters below (they launder NaN into a bound, CLAUDE.md).
         if (.not. ieee_is_finite(slp)) slp = 0.0_wp
         s2r = slp*slp*i_smax2
         if (fg) then
            sfn_unlim = wsl(1, G_PSIS, k)
         else
            if (use_struct) then
               khk = kh*(0.5_wp*(ebt_struct(il, jl, ka) + ebt_struct(ir, jr, ka)))
               sfn_unlim = gm_block_below_bed(-(khk*dl(a, b))*slp, &
                                              e_int(il, jl, k), e_int(il, jl, k - 1), &
                                              e_int(ir, jr, 1), e_int(ir, jr, k), &
                                              e_int(ir, jr, k - 1), e_int(il, jl, 1))
            else
               sfn_unlim = gm_block_below_bed(-(kh*dl(a, b))*slp, &
                                              e_int(il, jl, k), e_int(il, jl, k - 1), &
                                              e_int(ir, jr, 1), e_int(ir, jr, k), &
                                              e_int(ir, jr, k - 1), e_int(il, jl, 1))
            end if
         end if
         ! Layer kb is in the open column here, so its availability is the plain cap.
         hav_l = gm_hav(i4dt, areaT(il, jl), h_layer(il, jl, kb))
         hav_r = gm_hav(i4dt, areaT(ir, jr), h_layer(ir, jr, kb))
         if (uhtot <= 0.0_wp) then
            h_frac_d = gm_h_frac(hav_l, wsl(1, G_RSL, kb))
         else
            h_frac_d = gm_h_frac(hav_r, wsl(1, G_RSR, kb))
         end if
         sfn_safe = uhtot*(1.0_wp - h_frac_d)
         sfn_est = (sfn_unlim + s2r*sfn_safe)/(1.0_wp + s2r)
         ! Mass above interface Kr bounds the streamfunction.
         sfn_in_h = min(max(sfn_est, -wsl(1, G_RSL, ka)), wsl(1, G_RSR, ka))
         uhd_k = max(min(sfn_in_h - uhtot, hav_l), -hav_r)
         uh(a, b, kb) = uhd_k
         uhtot = uhtot + uhd_k
      end do
      ! Top BC (Sfn=0 above the topmost open layer, `nz` without closed
      ! faces): close the column so Sum=0.  No open layer ⇒ all zero.
      if (ktop > 0) uh(a, b, ktop) = -uhtot
   end subroutine gm_face_column

   pure function gm_fgnv_n2(n2, n2_floor) result(nf)
      !$acc routine seq
      !! FGNV stratification: `max(N^2, floor)` with a non-finite `N^2` read
      !! as the floor (a bare `max` is NaN-blind under relaxed FP).
      real(wp), intent(in) :: n2, n2_floor
      real(wp) :: nf
      nf = n2_floor
      if (ieee_is_finite(n2)) nf = max(n2, n2_floor)
   end function gm_fgnv_n2

   pure subroutine gm_fgnv_solve_column(nl, c2, gain, h, n2, psi_unlim, psi)
      !! Ferrari, Griffies, Nurser & Vallis (2010) streamfunction column
      !! solve on plain columns (host entry; the face kernel calls the
      !! lane-strided core `gm_fgnv_solve_column_l` with workspace columns).
      !! See the core for the discretisation.
      integer, intent(in) :: nl
      real(wp), intent(in) :: c2, gain
      real(wp), intent(in) :: h(nl)
      real(wp), intent(in) :: n2(nl + 1)
      real(wp), intent(in) :: psi_unlim(nl + 1)
      real(wp), intent(out) :: psi(nl + 1)
      real(wp) :: cp(max(nl, 1)), dp(max(nl, 1))

      call gm_fgnv_solve_column_l(1, nl, c2, gain, h, n2, psi_unlim, psi, cp, dp)
   end subroutine gm_fgnv_solve_column

   pure subroutine gm_fgnv_solve_column_l(ld, nl, c2, gain, h, n2, psi_unlim, psi, cp, dp)
      !$acc routine seq
      !! Ferrari, Griffies, Nurser & Vallis (2010) streamfunction column
      !! solve.  Interfaces `K = 1..nl+1` are numbered bed -> surface
      !! (`K = 1` the bed, `K = nl+1` the surface; layer `k` lies between
      !! interfaces `k` and `k+1`).  Solves
      !!     c2 d2(psi)/dz2 - N2 psi = -N2 gain psi_unlim,  psi(1) = psi(nl+1) = 0
      !! at the interior interfaces `K = 2..nl` with the symmetric form
      !!     -c2/h(K-1) psi(K-1) + [c2/h(K-1) + c2/h(K) + N2(K) dz(K)] psi(K)
      !!     - c2/h(K) psi(K+1) = N2(K) dz(K) gain psi_unlim(K),
      !!     dz(K) = (h(K-1) + h(K))/2,
      !! (second-order accurate, SPD so the Thomas sweep needs no pivoting).
      !! `gain = 1 + fgnv_filter_scale` amplifies `psi_unlim` before the
      !! solve, so the small-`c` limit is `gain*psi_unlim` and the large-`c/N`
      !! (capped) limit is unchanged.  `h` must already be floored
      !! (`H_VANISHED`) and `n2` floored positive; `c2 >= 0` is the squared
      !! filter speed (`c2 = 0` returns `psi = gain*psi_unlim` exactly, no
      !! solve).  Every array is one column of stride `ld` (`GM_LD` in the
      !! face kernel, 1 for a plain column), indexed `x(1, k)`; `cp`, `dp`
      !! are the Thomas sweep's scratch.
      integer, intent(in) :: ld
      integer, intent(in) :: nl
      real(wp), intent(in) :: c2, gain
      real(wp), intent(in) :: h(ld, nl)
      real(wp), intent(in) :: n2(ld, nl + 1)
      real(wp), intent(in) :: psi_unlim(ld, nl + 1)
      real(wp), intent(out) :: psi(ld, nl + 1)
      real(wp), intent(inout) :: cp(ld, nl), dp(ld, nl)

      real(wp) :: lo, up, dz, dg, den
      integer :: k

      psi(1, 1) = 0.0_wp
      psi(1, nl + 1) = 0.0_wp
      if (nl < 2) return
      if (c2 <= 0.0_wp) then
         !$acc loop seq
         do k = 2, nl
            psi(1, k) = gain*psi_unlim(1, k)
         end do
         return
      end if
      cp(1, 1) = 0.0_wp
      dp(1, 1) = 0.0_wp
      !$acc loop seq
      do k = 2, nl
         dz = 0.5_wp*(h(1, k - 1) + h(1, k))
         lo = c2/h(1, k - 1)
         up = c2/h(1, k)
         dg = lo + up + n2(1, k)*dz
         den = dg + lo*cp(1, k - 1)
         cp(1, k) = -up/den
         dp(1, k) = (n2(1, k)*dz*gain*psi_unlim(1, k) + lo*dp(1, k - 1))/den
      end do
      psi(1, nl) = dp(1, nl)
      !$acc loop seq
      do k = nl - 1, 2, -1
         psi(1, k) = dp(1, k) - cp(1, k)*psi(1, k + 1)
      end do
   end subroutine gm_fgnv_solve_column_l

   pure function gm_block_below_bed(sfn, e_top_l, e_bot_l, bed_r, e_top_r, e_bot_r, bed_l) &
      result(sfn_b)
      !$acc routine seq
      !! MOM6 bottom-blocking ("Avoid moving dense water upslope from below the
      !! level of the bottom on the receiving side").  `sfn` is the unlimited
      !! streamfunction at an interface: the transport of everything BELOW
      !! it, `> 0` from L to R.  Its donor layer is the one just below the
      !! interface on the donor side (`[e_bot, e_top]`).
      !!
      !!   * donor layer entirely below the RECEIVING column's bed
      !!     (`e_top < bed`): zero — GM may not push water into the rock (on
      !!     an open z-level step, into the fillers below the shallow column's
      !!     bed, which the remap then hands to its bottom live layer: a
      !!     transport THROUGH the step);
      !!   * donor layer straddling that bed: scaled by the fraction of the
      !!     donor layer above it.
      !!
      !! Bottom-up heights (m, +up): `e_top_*`/`e_bot_*` the top/bottom of the
      !! donor layer on each side, `bed_*` each column's bed `−D`.
      real(wp), intent(in) :: sfn, e_top_l, e_bot_l, bed_r, e_top_r, e_bot_r, bed_l
      real(wp) :: sfn_b
      sfn_b = sfn
      if (sfn > 0.0_wp) then
         if (e_top_l < bed_r) then
            sfn_b = 0.0_wp
         else if (bed_r > e_bot_l) then
            sfn_b = sfn*((e_top_l - bed_r)/((e_top_l - e_bot_l) + H_DIV_EPS))
         end if
      else
         if (e_top_r < bed_l) then
            sfn_b = 0.0_wp
         else if (bed_l > e_bot_r) then
            sfn_b = sfn*((e_top_r - bed_l)/((e_top_r - e_bot_r) + H_DIV_EPS))
         end if
      end if
   end function gm_block_below_bed

   pure function gm_clamp_slope(s, smax) result(sc)
      !$acc routine seq
      !! Clamp a slope to +/- smax (bounded slope for the PE release).
      !! A non-finite slope reads as 0 (no release) rather than being
      !! laundered into `±smax` by the NaN-blind clamp (CLAUDE.md).
      real(wp), intent(in) :: s, smax
      real(wp) :: sc
      sc = s
      if (.not. ieee_is_finite(sc)) sc = 0.0_wp
      if (sc > smax) sc = smax
      if (sc < -smax) sc = -smax
   end function gm_clamp_slope

   pure function gm_pos_n2(n2) result(np)
      !$acc routine seq
      !! `max(N^2, 0)` for the PE release, with a non-finite N^2 read as 0
      !! (a bare `max` is NaN-blind under relaxed FP, CLAUDE.md).
      real(wp), intent(in) :: n2
      real(wp) :: np
      np = 0.0_wp
      if (ieee_is_finite(n2)) np = max(n2, 0.0_wp)
   end function gm_pos_n2

   pure subroutine gm_pe_release(nx, ny, nz, slope_max, rho0, h_layer, &
                                 slope_x, slope_y, n2_u, n2_v, &
                                 khth_u, khth_v, gm_src, &
                                 use_struct, ebt_struct)
      !! GM potential-energy release at cell centres for the MEKE seam:
      !!   gm_src = 1/4 * Sum_k rho0 * (KH*Slope^2*N^2) * h
      !! over the four straddling faces, summed over interior interfaces;
      !! slope clamped to `slope_max`, N^2 floored at 0.  `gm_src >= 0` for
      !! a stable tilted column.  An interface value is attributed to the
      !! layer below it (kb=K-1); bed + surface carry zero slope/N^2.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: slope_max, rho0
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: slope_x(nx + 1, ny, nz + 1)
      real(wp), intent(in) :: slope_y(nx, ny + 1, nz + 1)
      real(wp), intent(in) :: n2_u(nx + 1, ny, nz + 1)
      real(wp), intent(in) :: n2_v(nx, ny + 1, nz + 1)
      real(wp), intent(in) :: khth_u(nx + 1, ny)
      real(wp), intent(in) :: khth_v(nx, ny + 1)
      real(wp), intent(out) :: gm_src(nx, ny)
      logical, intent(in) :: use_struct
      real(wp), intent(in) :: ebt_struct(nx, ny, nz)
         !! EBT structure; with `use_struct` each face KhTh at interface
         !! `Kr` is scaled by the mean structure of its two columns in the
         !! layer above (`ka = Kr`), exactly as in `gm_column_x/y`, so MEKE
         !! sees the structured diffusivity.  A domain-edge face has one
         !! real column: its structure is that column's own (its `khth` is
         !! the wall value 0 anyway).

      integer :: i, j, k, kb, iw0, ie0, js0, jn0
      real(wp) :: acc, fsum, sx_w, sx_e, sy_s, sy_n
      real(wp) :: n2w, n2e, n2s, n2n, kuw, kue, kvs, kvn

      do concurrent(j=1:ny, i=1:nx) &
         local(k, kb, acc, fsum, sx_w, sx_e, sy_s, sy_n, n2w, n2e, n2s, n2n, &
               kuw, kue, kvs, kvn, iw0, ie0, js0, jn0)
         acc = 0.0_wp
         iw0 = max(i - 1, 1)
         ie0 = min(i + 1, nx)
         js0 = max(j - 1, 1)
         jn0 = min(j + 1, ny)
         do k = 2, nz                 ! interior interface index Kr
            kb = k - 1                 ! layer below the interface
            sx_w = gm_clamp_slope(slope_x(i, j, k), slope_max)
            sx_e = gm_clamp_slope(slope_x(i + 1, j, k), slope_max)
            sy_s = gm_clamp_slope(slope_y(i, j, k), slope_max)
            sy_n = gm_clamp_slope(slope_y(i, j + 1, k), slope_max)
            n2w = gm_pos_n2(n2_u(i, j, k))
            n2e = gm_pos_n2(n2_u(i + 1, j, k))
            n2s = gm_pos_n2(n2_v(i, j, k))
            n2n = gm_pos_n2(n2_v(i, j + 1, k))
            if (use_struct) then
               kuw = khth_u(i, j)*(0.5_wp*(ebt_struct(iw0, j, k) + ebt_struct(i, j, k)))
               kue = khth_u(i + 1, j)*(0.5_wp*(ebt_struct(i, j, k) + ebt_struct(ie0, j, k)))
               kvs = khth_v(i, j)*(0.5_wp*(ebt_struct(i, js0, k) + ebt_struct(i, j, k)))
               kvn = khth_v(i, j + 1)*(0.5_wp*(ebt_struct(i, j, k) + ebt_struct(i, jn0, k)))
               fsum = (kuw*sx_w*sx_w*n2w + kue*sx_e*sx_e*n2e) + &
                      (kvs*sy_s*sy_s*n2s + kvn*sy_n*sy_n*n2n)
            else
               fsum = (khth_u(i, j)*sx_w*sx_w*n2w + khth_u(i + 1, j)*sx_e*sx_e*n2e) + &
                      (khth_v(i, j)*sy_s*sy_s*n2s + khth_v(i, j + 1)*sy_n*sy_n*n2n)
            end if
            acc = acc + fsum*h_layer(i, j, kb)
         end do
         gm_src(i, j) = 0.25_wp*rho0*acc
      end do
   end subroutine gm_pe_release

   subroutine gm_work_source(grid, metrics, eos, this, slopes, ms)
      !! Replace `gm_src` by the potential-energy release rate of the FINAL
      !! bolus transports (`[ocean.gm] gm_src_form = "work"`).  Run after
      !! `gm_compute_transports` and BEFORE `continuity_gm_apply`, so
      !! `uhD`/`vhD` (limited, FGNV, EBT-structured) and `h_layer` are the
      !! pair the operator will apply.  T/S come from the slopes slot's
      !! vert-filled copies (refreshed at thermo cadence); interface heights
      !! are rebuilt from the CURRENT `h_layer`.  No-op unless `src_work`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(eos_t), intent(in) :: eos
      type(ocean_gm_t), intent(inout) :: this
      type(ocean_slopes_t), intent(in) :: slopes
      type(multilayer_state_t), intent(in) :: ms

      integer :: nx, ny, nz

      if (.not. this%is_init) return
      if (.not. this%enable) return
      if (.not. this%src_work) return
      if (.not. slopes%is_init) return
      if (.not. allocated(ms%h_layer)) return
      if (.not. allocated(slopes%t_fill)) return
      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      if (this%nz_ml /= nz) return
      if (slopes%nz_ml /= nz) return
      ! Call scratch: the interface heights `e_int (nx,ny,nz+1)` at the start of the field pool.
      call field_pool_acquire(int(nx, int64)*ny*(nz + 1), 0_int64, "gm")

      ! The z-level open masks follow `gm_dispatch`: knob off ⇒ the slopes'
      ! own (nx+1,ny,nz+1) arrays stand in (device-present, never read).
      if (metrics%use_closed_faces) then
         call gm_work_source_impl(nx, ny, nz, eos, this%rho0, .true., metrics%areaT, &
                                  ms%h_layer, slopes%bathy, slopes%t_fill, slopes%s_fill, &
                                  this%uhD, this%vhD, metrics%open_u, metrics%open_v, this%gm_src, &
                                  fld_pool(1))
      else
         call gm_work_source_impl(nx, ny, nz, eos, this%rho0, .false., metrics%areaT, &
                                  ms%h_layer, slopes%bathy, slopes%t_fill, slopes%s_fill, &
                                  this%uhD, this%vhD, slopes%slope_x, slopes%slope_y, this%gm_src, &
                                  fld_pool(1))
      end if
      call field_pool_release("gm")
   end subroutine gm_work_source

   subroutine gm_work_source_impl(nx, ny, nz, eos, rho0, use_open, areaT, h_layer, bathy, &
                                  t_fill, s_fill, uhD, vhD, open_u, open_v, gm_src, e_int)
      !! Flat-impl: `gm_src(i,j) = (1/2A) (W_u(i) + W_u(i+1) + W_v(j) + W_v(j+1))`
      !! (W m^-2), each face's work from `gm_work_face`.  A face is shared by
      !! its two cells, hence the 1/2.  Wall faces carry no transport.  `e_int`
      !! is scratch: the interface heights of the current `h_layer`.
      integer, intent(in) :: nx, ny, nz
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: rho0
      logical, intent(in) :: use_open
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: bathy(nx, ny)
      real(wp), intent(in) :: t_fill(nx, ny, nz)
      real(wp), intent(in) :: s_fill(nx, ny, nz)
      real(wp), intent(in) :: uhD(nx + 1, ny, nz)
      real(wp), intent(in) :: vhD(nx, ny + 1, nz)
      real(wp), intent(in) :: open_u(nx + 1, ny, nz)
         !! Per-layer u-face open mask, read only when `use_open`.
      real(wp), intent(in) :: open_v(nx, ny + 1, nz)
      real(wp), intent(out) :: gm_src(nx, ny)
      real(wp), intent(out) :: e_int(nx, ny, nz + 1)

      integer :: i, j
      real(wp) :: wsum

      call gm_interface_heights(nx, ny, nz, bathy, h_layer, e_int)
      do concurrent(j=1:ny, i=1:nx) local(wsum)
         wsum = 0.0_wp
         if (i >= 2) then               ! west face, columns (i-1, i)
            wsum = wsum + gm_work_face(nx, ny, nz, nx + 1, ny, eos, rho0, h_layer, e_int, t_fill, &
                                       s_fill, i - 1, j, i, j, uhD, open_u, i, j, use_open)
         end if
         if (i + 1 <= nx) then          ! east face, columns (i, i+1)
            wsum = wsum + gm_work_face(nx, ny, nz, nx + 1, ny, eos, rho0, h_layer, e_int, t_fill, &
                                       s_fill, i, j, i + 1, j, uhD, open_u, i + 1, j, use_open)
         end if
         if (j >= 2) then               ! south face, columns (j-1, j)
            wsum = wsum + gm_work_face(nx, ny, nz, nx, ny + 1, eos, rho0, h_layer, e_int, t_fill, &
                                       s_fill, i, j - 1, i, j, vhD, open_v, i, j, use_open)
         end if
         if (j + 1 <= ny) then          ! north face, columns (j, j+1)
            wsum = wsum + gm_work_face(nx, ny, nz, nx, ny + 1, eos, rho0, h_layer, e_int, t_fill, &
                                       s_fill, i, j, i, j + 1, vhD, open_v, i, j + 1, use_open)
         end if
         gm_src(i, j) = 0.5_wp*wsum/areaT(i, j)
      end do
   end subroutine gm_work_source_impl

   pure function gm_work_face(nx, ny, nz, nfx, nfy, eos, rho0, h_layer, e_int, t_fill, s_fill, &
                              il, jl, ir, jr, uh, op, fa, fb, use_open) result(w)
      !$acc routine seq
      !! Potential-energy release rate (W) of the bolus transports
      !! `uhf(k) = uh(fa, fb, k)` (m^3/s, positive from column L to column R,
      !! bottom-up layers) through one face (`uh`/`op` are the u- or v-face
      !! arrays, `(nfx, nfy)`).  Boussinesq PE per area is
      !! `g Sum_k rho_k (e_{k+1}^2 - e_k^2)/2`, `e` the geopotential interface
      !! height (surface datum z = 0, bed at `-bathy`).  The layer mass flux
      !! `uhD_k` moves the interfaces (`de_K/dt = div U_K`, `U_K = Sum_{k>=K}
      !! uhD_k` the transport ABOVE interface K, 0 at the bed and the
      !! surface because `Sum uhD = 0`) and advects layer density at the
      !! face-mean value, `h_k d rho_k/dt = -q_k . grad rho_k`.  Then
      !!
      !!   W = -dPE/dt = g Sum_k uhD_k dRho_k ebar_k + g Sum_{K=2}^{nz} U_K (D_R - D_L)
      !!
      !! with `dRho_k = rho_R - rho_L` along layer k, `ebar_k` the mean of the
      !! four interface heights bounding layer k in both columns and
      !! `D = (rho_below - rho_above) e_K` per column (the second sum is the
      !! interface-motion term after one horizontal integration by parts).
      !! Both sums are positive for GM flattening a tilted front.  Density
      !! differences use `drho/dT`, `drho/dS` at the face-mean T/S and the
      !! hydrostatic pressure of the point (`rho0 g` times the water above),
      !! as the slope builder does.  Layer sweep runs surface -> bed.
      integer, intent(in) :: nx, ny, nz, nfx, nfy, il, jl, ir, jr, fa, fb
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: rho0
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: e_int(nx, ny, nz + 1)
         !! Interface heights (`gm_interface_heights`), `el`/`er` below.
      real(wp), intent(in) :: t_fill(nx, ny, nz)
      real(wp), intent(in) :: s_fill(nx, ny, nz)
      real(wp), intent(in) :: uh(nfx, nfy, nz)
      real(wp), intent(in) :: op(nfx, nfy, nz)
         !! Face open mask, read only when `use_open`.
      logical, intent(in) :: use_open
      real(wp) :: w

      integer :: k
      real(wp) :: ubig, p, tm, sm, rho, dsv_dt, dsv_ds, drdt, drds
      real(wp) :: drl, drr, drho_layer, ebar, uhk

      w = 0.0_wp
      ubig = 0.0_wp
      !$acc loop seq
      do k = nz, 1, -1
         uhk = uh(fa, fb, k)
         if (uhk /= 0.0_wp) then
            ! Layer term at the layer-mid pressure and face-mean T/S.
            ! Same hydrostatic pressure as the slope builder's
            ! `pressure_above_x/y` (`rho0 g` times the water above, face
            ! mean), here at the layer MIDPOINT and written from the
            ! interface heights `e_int` this function reads.  Kept
            ! inline, not shared: the slope builder sums `h` from the
            ! surface, and routing it through one helper would re-associate
            ! its default-path arithmetic.  Keep the two in step.
            p = 0.5_wp*GRAVITY*rho0*((e_int(il, jl, nz + 1) &
                                      - 0.5_wp*(e_int(il, jl, k) + e_int(il, jl, k + 1))) + &
                                     (e_int(ir, jr, nz + 1) &
                                      - 0.5_wp*(e_int(ir, jr, k) + e_int(ir, jr, k + 1))))
            tm = 0.5_wp*(t_fill(il, jl, k) + t_fill(ir, jr, k))
            sm = 0.5_wp*(s_fill(il, jl, k) + s_fill(ir, jr, k))
            call eos_density_specvol_derivs(eos, tm, sm, p, rho, dsv_dt, dsv_ds)
            drdt = -(rho*rho)*dsv_dt
            drds = -(rho*rho)*dsv_ds
            drho_layer = drdt*(t_fill(ir, jr, k) - t_fill(il, jl, k)) + &
                         drds*(s_fill(ir, jr, k) - s_fill(il, jl, k))
            ebar = 0.25_wp*((e_int(il, jl, k) + e_int(il, jl, k + 1)) + &
                            (e_int(ir, jr, k) + e_int(ir, jr, k + 1)))
            w = w + GRAVITY*uhk*drho_layer*ebar
         end if
         ubig = ubig + uhk             ! transport above interface K = k
         if (k >= 2 .and. ubig /= 0.0_wp) then
            if (gm_work_open(use_open, op(fa, fb, k), op(fa, fb, k - 1))) then
               ! Interface term: kb = k-1 below, ka = k above.
               p = 0.5_wp*GRAVITY*rho0*((e_int(il, jl, nz + 1) - e_int(il, jl, k)) + &
                                        (e_int(ir, jr, nz + 1) - e_int(ir, jr, k)))
               tm = 0.25_wp*((t_fill(il, jl, k) + t_fill(ir, jr, k)) + &
                             (t_fill(il, jl, k - 1) + t_fill(ir, jr, k - 1)))
               sm = 0.25_wp*((s_fill(il, jl, k) + s_fill(ir, jr, k)) + &
                             (s_fill(il, jl, k - 1) + s_fill(ir, jr, k - 1)))
               call eos_density_specvol_derivs(eos, tm, sm, p, rho, dsv_dt, dsv_ds)
               drdt = -(rho*rho)*dsv_dt
               drds = -(rho*rho)*dsv_ds
               drl = drdt*(t_fill(il, jl, k - 1) - t_fill(il, jl, k)) + &
                     drds*(s_fill(il, jl, k - 1) - s_fill(il, jl, k))
               drr = drdt*(t_fill(ir, jr, k - 1) - t_fill(ir, jr, k)) + &
                     drds*(s_fill(ir, jr, k - 1) - s_fill(ir, jr, k))
               w = w + GRAVITY*ubig*(drr*e_int(ir, jr, k) - drl*e_int(il, jl, k))
            end if
         end if
      end do
   end function gm_work_face

   pure function gm_work_open(use_open, op_ka, op_kb) result(open)
      !$acc routine seq
      !! The interface between layers `kb` (below) and `ka` (above) carries the
      !! interface term: always without closed faces, else when both face
      !! layers are open.
      logical, intent(in) :: use_open
      real(wp), intent(in) :: op_ka, op_kb
      logical :: open
      open = .true.
      if (use_open) open = op_ka > 0.0_wp .and. op_kb > 0.0_wp
   end function gm_work_open

   pure function gm_ws_size(nz, nblk) result(n)
      !! Elements of the `(WS_LANES, GM_NSLOT, nz+1, nblk)` column workspace.
      integer, intent(in) :: nz, nblk
      integer(int64) :: n
      n = int(WS_LANES*GM_NSLOT, int64)*(nz + 1)*nblk
   end function gm_ws_size

   pure function ocean_gm_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the GM slot
      !! (0 when unallocated). One arr_bytes term per array — add a
      !! term here when a new allocatable joins the type.
      class(ocean_gm_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%khth_u) &
               + arr_bytes(this%khth_v) &
               + arr_bytes(this%uhD) &
               + arr_bytes(this%vhD) &
               + arr_bytes(this%gm_src)
   end function ocean_gm_bytes

#include "rdb_vanished_layer.inc"

end module rdb_ocean_gm
