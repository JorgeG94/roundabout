!! Internal-tide-driven interior diapycnal mixing (St-Laurent/Simmons) for the ocean core.
module rdb_ocean_tidal_mixing
   !! Bottom-intensified internal-tide diapycnal diffusivity: a fixed fraction of the conversion
   !! `E(x,y)` [W m-2] dissipates locally; `Kd` decays exponentially upward from the bed with scale
   !! `zeta` via `1/(dz*(N^2+Omega^2))`. Interior closure, added to the others through
   !! `vmix_assemble`.
   !!
   !! Refs: Jayne & St Laurent (2001); St Laurent et al. (2002) (`q`, F(z)); Simmons et al. (2004);
   !! Melet et al. (2013) (near-bed N^2); Polzin (2009) (`profile = "polzin"`). Knobs:
   !! `docs/generated_nml_knobs.md`.
   !!
   !! Static fields (`*_source = "file"`) are folded with the wet mask and `min_zbot` into
   !! `c_e(x,y)` at setup. `energy_limiter = "reinject"` with `bed_share = "lump"` makes the power
   !! bookkeeping exact.
   !!
   !! Polzin profile: `Phi(z*) = P_bot*I_p*z_p*/(z_p*+z*)`, `I_p = 1 + z_p*/H`, `z*` the
   !! WKB-stretched height, `z_p* = f_d*nu*N_ref^2*U/(kappa^2*<h^2>*N_b*Nbar^2)` capped at `f_max*H`
   !! (any zero factor gives the cap).
   !!
   !! Conservative (St Laurent 2002): the power dissipated in each layer gives
   !! `Kd = TKE_lay/(rho*dz*(N^2+Omega^2))`, normalized by `Inv_int = 1/(1-exp(-H/zeta))` so the
   !! deposited power is exactly `q*mu*E`.
   !!
   !! Interface convention: `kd_int(:,:,K)` is the bottom interface of layer K; `kd_int(:,:,1)`
   !! (bed) and `kd_int(:,:,nz+1)` are exactly 0. `Kd_add(k)` is split 50/50 over its two bounding
   !! interfaces.
#ifdef LFORTRAN_PASSING
   use rdb_constants, only: wp, GRAVITY, OMEGA_EARTH, H_VANISHED, H_DIV_EPS
#else
   use rdb_constants, only: wp, GRAVITY, OMEGA_EARTH, &
                            H_VANISHED, H_DIV_EPS, WS_LANES
#endif
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_array_utils, only: ws_balanced_nwork
   use rdb_column_pool, only: col_pool, column_pool_ensure, column_pool_reserve
   use rdb_eos, only: eos_t, eos_specvol_derivs
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_density_salinity, only: density_salinity
   implicit none

#ifdef LFORTRAN_PASSING
   integer, parameter :: WS_LANES = 1
      !! LFortran 0.64 workaround (an imported parameter used as an explicit-shape
      !! dummy bound inside a PURE call becomes an impure getter): `rdb_constants :: WS_LANES` on a CPU build.
#endif
   private

   public :: ocean_tidal_mixing_t
   public :: tidal_mixing_compute
   public :: tidal_mixing_merge_into_kt
   public :: tidal_mixing_is_inert
   public :: tidal_mixing_fold_static_fields
   public :: polzin_stretched_scale
   public :: column_layer_n2
   public :: column_layer_n2_l
   public :: tidal_mixing_set_nwork

   integer, parameter :: TM_N2 = 1, TM_N2L = 2, TM_NSLOT = 2
      !! Slots of a worker's lane of the column workspace: the interface N^2 column and the layer-form N^2
      !! (`n2_mean_interfaces` / Polzin).
   integer, parameter :: TM_LD = WS_LANES*TM_NSLOT
      !! Layer stride of a lane (slot-inside layout).
   integer, parameter :: TM_NWORK_CAP = merge(16384, 1024, WS_LANES > 1)
      !! Most workers of the column kernel.
   integer, save :: tm_nwork_override = 0
      !! Test hook (`tidal_mixing_set_nwork`): > 0 fixes the worker count.

   type :: ocean_tidal_mixing_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.

      ! ---- Master switch ----
      logical :: enable = .false.
         !! Master switch.  Default off.  Requires `vmix%use_closure` + thermodynamics
         !! (validated at configure).

      ! ---- St-Laurent / Simmons knobs (defaults = paper / MOM6) ----
      real(wp) :: gamma = 0.3333_wp
         !! Local-dissipation fraction `q` (GAMMA_ITIDES).
      real(wp) :: mu = 0.2_wp
         !! Mixing efficiency Gamma_mix (MU_ITIDES).
      real(wp) :: zeta = 500.0_wp
         !! Bottom decay scale (m) (INT_TIDE_DECAY_SCALE).
      real(wp) :: kd_max = 1.0e-2_wp
         !! Per-layer physical Kd cap (m^2/s); < 0 => no cap.  Distinct from the `vmix_assemble`
         !! ceiling.
      real(wp) :: prandtl_tidal = 1.0_wp
         !! Kv = prandtl_tidal * Kd into the momentum solve.
      real(wp) :: min_zbot = 0.0_wp
         !! Mask off where column depth H < min_zbot (m).
      real(wp) :: omega2 = OMEGA_EARTH**2
         !! Rotation floor Omega^2 (s^-2) on N^2; physics, not merely a 1/0 guard.  Plain Omega^2
         !! (Melet et al. 2013 efficiency rescaling N^2/(N^2+Omega^2)), not (2*Omega)^2.

      ! ---- Energy source (v1: prescribed scalar/uniform field) ----
      real(wp) :: e_uniform = 0.0_wp
         !! Uniform bottom energy input E (W m-2); default 0 is inert even when enabled.
      logical :: e_compute = .false.
         !! State-dependent E: when on, `e_in = min(TKE_coef*N_bot, e_max)`.  Default off (uses
         !! the prescribed `e_uniform`).
      real(wp) :: kappa_itides = 6.2832e-4_wp
         !! Topographic wavenumber kappa (m^-1) for the `e_compute` E.
      real(wp) :: kappa_h2 = 1.0_wp
         !! KAPPA_H2_FACTOR for the `e_compute` E.
      real(wp) :: utide = 0.0_wp
         !! RMS barotropic tidal velocity amplitude (m/s) for `e_compute`.
      real(wp) :: h2_rough = 0.0_wp
         !! Sub-grid topographic roughness variance <h^2> (m^2) for `e_compute`.
      real(wp) :: frac_rough = 0.1_wp
         !! Roughness clamp: <h^2> <= (frac_rough*H)^2.
      real(wp) :: e_max = 1.0e3_wp
         !! TKE_itide_max cap on E (W m-2).

      ! ---- Static 2-D tide fields and OM3 refinements (all default off) ----
      logical :: use_fields = .false.
         !! True when `tideamp` and/or `h2` come from a file.  Then the `e_compute` coefficient is
         !! read from the setup-folded `c_e` (and the clamped `h2`) instead of the scalars.
      logical :: n2_bot_rough_avg = .false.
         !! Near-bed N^2 = roughness-height average, imposed over that span (Melet et al. 2013).
         !! Default off = raw two-deepest-layer gradient.  OM3 parity value: `.true.`.
      logical :: limiter_reinject = .false.
         !! `energy_limiter = "reinject"`: cap each interior layer's TKE at
         !! `rho0*h*(N^2+Omega^2)*kd_max` and offer the excess to the layer above
         !! (energy-conserving).  Default off = clip Kd and DISCARD the clipped power.  Only
         !! layers `kbed < k < nz` are limited and re-offered, and the surface layer `k = nz`
         !! takes no deposit, so the excess handed up from `k = nz - 1` is still DISCARDED.  OM3
         !! parity value: `.true.` (`kd_max = 0.1`).
      logical :: bed_lump = .false.
         !! `bed_share = "lump"`: the bed layer's share of the dissipated power stays in the
         !! upward flux and is deposited in the first interior layer.  Default off = the share is
         !! discarded (the bed layer belongs to the bottom boundary layer).  OM3 parity value:
         !! `.true.`.

      logical :: n2_mean_interfaces = .false.
         !! `n2_layer_form = "mean_interfaces"`: each layer's `N^2` is the mean of its two
         !! bounding interface density jumps over its own thickness (zero jump at the bed and
         !! surface interfaces).  Default off = the interface `N^2` is the layer value
         !! (bit-identical).  Always used under `polzin`.

      ! ---- Vertical structure (default St Laurent exponential) ----
      logical :: polzin = .false.
         !! `profile = "polzin"`: Polzin (2009) algebraic profile in WKB-stretched height instead
         !! of the St Laurent exponential.  Needs `e_compute` (the scale uses U and <h^2>).
      real(wp) :: nu_polzin = 0.0697_wp
         !! NU_POLZIN: dimensionless constant in the decay scale.
      real(wp) :: nbotref_polzin = 9.61e-4_wp
         !! NBOTREF_POLZIN: reference bottom buoyancy frequency (s^-1).
      real(wp) :: polzin_decay_scale_factor = 1.0_wp
         !! POLZIN_DECAY_SCALE_FACTOR `f_d` on the decay scale.
      real(wp) :: polzin_scale_max_factor = 1.0_wp
         !! POLZIN_SCALE_MAX_FACTOR `f_max`: scale capped at `f_max*H`.
      real(wp) :: polzin_min_decay_scale = 0.0_wp
         !! POLZIN_MIN_DECAY_SCALE: floor on the unstretched scale (m).

      ! ---- EOS hookup (shared flat-POD handle from the eos slot) ----
      type(eos_t) :: eos
         !! Value copy of `ocean_state%eos`, set at configure; the buoyancy derivatives use the
         !! SAME EOS the dyn-core runs.
      real(wp) :: rho0 = 1035.0_wp
         !! Boussinesq reference density (kg/m^3).

      ! ---- Persistent fields ----
      real(wp), allocatable :: e_in(:, :)
         !! Bottom internal-tide energy input E (W m-2), (nx,ny).
      real(wp), allocatable :: tideamp(:, :)
         !! RMS barotropic tidal speed U (m/s), (nx,ny): the file field, or the scalar `utide`
         !! spread uniformly.  Filled at setup.
      real(wp), allocatable :: h2(:, :)
         !! Sub-grid roughness variance <h^2> (m^2), (nx,ny): the file field (after the
         !! `(frac_rough*D)^2` clamp, zeroed on dry cells) or the scalar `h2_rough` spread
         !! uniformly.  Filled at setup.
      real(wp), allocatable :: c_e(:, :)
         !! Folded Jayne & St Laurent coefficient `0.5*rho0*kappa_h2*kappa_itides*<h^2>*U^2`
         !! (kg s-2), (nx,ny), zero on dry cells and where the resting depth is below `min_zbot`.
         !! Read by the kernel only when `use_fields`; the per-step energy is `c_e*N_b`.
      real(wp), allocatable :: kd_int(:, :, :)
         !! Tidal diffusivity at interfaces (m^2/s), (nx,ny,nz+1),
         !! global bottom-up: zero at bed (K=1) and surface (K=nz+1).
      real(wp), allocatable :: work(:, :, :)
         !! Internal-tide power each layer takes (W/m2), for the `Kd_Itidal_Work` diagnostic:
         !! `(nx,ny,nz)` when it is requested, else a `(1,1,1)` placeholder the kernel leaves alone.
   contains
      procedure, non_overridable :: init => ocean_tidal_mixing_init
      procedure, non_overridable :: destroy => ocean_tidal_mixing_destroy
      procedure, non_overridable :: enter_data => ocean_tidal_mixing_enter_data
      procedure, non_overridable :: exit_data => ocean_tidal_mixing_exit_data
      procedure, non_overridable :: set_e_uniform => ocean_tidal_mixing_set_e_uniform
      procedure, non_overridable :: bytes => ocean_tidal_mixing_bytes
   end type ocean_tidal_mixing_t

   ! Position-independent exp (`rdb_sm_*`), so a decomposed run rounds this closure exactly as
   ! one rank does.  Constants once here, bodies in `contains`.
#include "rdb_safe_math_consts.inc"

contains

#include "rdb_safe_math_core.inc"

   pure function tidal_mixing_is_inert(enable, e_uniform, e_compute) result(inert)
      !! `.true.` iff tidal mixing is enabled but has no energy source: `enable .and.
      !! e_uniform <= 0 .and. .not. e_compute`.  `Kd ∝ E`, so that makes `Kd ≡ 0` and the closure
      !! would run its whole flux sweep for nothing.  `e_compute = .true.` supplies E internally
      !! and is not inert.  Drives a configure abort.
      logical, intent(in) :: enable, e_compute
      real(wp), intent(in) :: e_uniform
      logical :: inert
      inert = enable .and. (e_uniform <= 0.0_wp) .and. (.not. e_compute)
   end function tidal_mixing_is_inert

   pure function polzin_stretched_scale(u, h2, n_b, nbar2, h, nu, n_ref, kappa, &
                                        f_d, f_max, z_min) result(zp_st)
      !! Polzin (2009) stretched decay scale
      !!   z_p* = z_p * N_b^2/Nbar^2,
      !!   z_p  = max(f_d*nu*N_ref^2*U / (kappa^2*<h^2>*N_b^3), z_min),
      !! capped at `f_max*h` (`h` the live column depth).  A degenerate
      !! column (U, <h^2>, N_b or Nbar^2 not positive) returns the cap.
      !! `!$acc routine seq` so the column kernel may call it on device.
      !$acc routine seq
      real(wp), intent(in) :: u, h2, n_b, nbar2, h
         !! RMS tidal speed (m/s), roughness variance (m^2), near-bed N
         !! (s^-1), column-mean N^2 (s^-2), column depth (m).
      real(wp), intent(in) :: nu, n_ref, kappa, f_d, f_max, z_min
         !! NU_POLZIN, NBOTREF_POLZIN, topographic wavenumber, decay-scale
         !! factor, cap factor, floor on the unstretched scale.
      real(wp) :: zp_st
      real(wp) :: zp_max, zp_un

      zp_max = f_max*h
      zp_st = zp_max
      if (u > 0.0_wp .and. h2 > 0.0_wp .and. n_b > 0.0_wp .and. nbar2 > 0.0_wp) then
         zp_un = f_d*nu*n_ref**2*u/(kappa**2*h2*n_b**3)
         zp_un = max(zp_un, z_min)
         zp_st = min(zp_un*n_b**2/nbar2, zp_max)
      end if
      zp_st = max(zp_st, H_DIV_EPS)
   end function polzin_stretched_scale

   ! =================================================================
   ! Lifecycle
   ! =================================================================

   subroutine ocean_tidal_mixing_init(this, grid, nz_ml)
      !! Allocate the persistent fields.  Always allocates (configure runs after init, so
      !! `enable` is not yet known); the off-cost is one 2D field + one interface field.
      class(ocean_tidal_mixing_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = 1
      if (present(nz_ml)) nz = nz_ml

      allocate (this%e_in(nx, ny), source=0.0_wp)
      allocate (this%tideamp(nx, ny), source=0.0_wp)
      allocate (this%h2(nx, ny), source=0.0_wp)
      allocate (this%c_e(nx, ny), source=0.0_wp)
      allocate (this%kd_int(nx, ny, nz + 1), source=0.0_wp)
      allocate (this%work(1, 1, 1), source=0.0_wp)
      call column_pool_reserve(tm_ws_elems(nz, ws_balanced_nwork(nx*ny, TM_NWORK_CAP)))

      this%is_init = .true.
   end subroutine ocean_tidal_mixing_init

   subroutine ocean_tidal_mixing_destroy(this)
      class(ocean_tidal_mixing_t), intent(inout) :: this
      this%is_init = .false.
      if (allocated(this%e_in)) deallocate (this%e_in)
      if (allocated(this%tideamp)) deallocate (this%tideamp)
      if (allocated(this%h2)) deallocate (this%h2)
      if (allocated(this%c_e)) deallocate (this%c_e)
      if (allocated(this%kd_int)) deallocate (this%kd_int)
      if (allocated(this%work)) deallocate (this%work)
   end subroutine ocean_tidal_mixing_destroy

   subroutine ocean_tidal_mixing_enter_data(this)
      class(ocean_tidal_mixing_t), intent(inout) :: this
      select type (this)
      type is (ocean_tidal_mixing_t)
         call ocean_tidal_mixing_enter_data_impl(this)
      end select
   end subroutine ocean_tidal_mixing_enter_data

   subroutine ocean_tidal_mixing_enter_data_impl(this)
      type(ocean_tidal_mixing_t), intent(inout) :: this
      if (allocated(this%e_in)) then
         !$acc enter data copyin(this%e_in)
      end if
      if (allocated(this%tideamp)) then
         !$acc enter data copyin(this%tideamp)
      end if
      if (allocated(this%h2)) then
         !$acc enter data copyin(this%h2)
      end if
      if (allocated(this%c_e)) then
         !$acc enter data copyin(this%c_e)
      end if
      if (allocated(this%kd_int)) then
         !$acc enter data copyin(this%kd_int, this%work)
      end if
   end subroutine ocean_tidal_mixing_enter_data_impl

   subroutine ocean_tidal_mixing_exit_data(this)
      class(ocean_tidal_mixing_t), intent(inout) :: this
      select type (this)
      type is (ocean_tidal_mixing_t)
         call ocean_tidal_mixing_exit_data_impl(this)
      end select
   end subroutine ocean_tidal_mixing_exit_data

   subroutine ocean_tidal_mixing_exit_data_impl(this)
      type(ocean_tidal_mixing_t), intent(inout) :: this
      if (allocated(this%kd_int)) then
         !$acc exit data delete(this%work, this%kd_int)
      end if
      if (allocated(this%c_e)) then
         !$acc exit data delete(this%c_e)
      end if
      if (allocated(this%h2)) then
         !$acc exit data delete(this%h2)
      end if
      if (allocated(this%tideamp)) then
         !$acc exit data delete(this%tideamp)
      end if
      if (allocated(this%e_in)) then
         !$acc exit data delete(this%e_in)
      end if
   end subroutine ocean_tidal_mixing_exit_data_impl

   subroutine ocean_tidal_mixing_set_e_uniform(this, e_value)
      !! Fill the bottom energy field `e_in` with a uniform value.
      !! Host loop (setup phase); call after `init`, before `enter_data`.
      class(ocean_tidal_mixing_t), intent(inout) :: this
      real(wp), intent(in) :: e_value
      integer :: i, j

      do j = 1, size(this%e_in, 2)
         do i = 1, size(this%e_in, 1)
            this%e_in(i, j) = e_value
         end do
      end do
   end subroutine ocean_tidal_mixing_set_e_uniform

   pure subroutine tidal_mixing_fold_static_fields(this, nx, ny, depth, wet)
      !! Fold the setup-time masks and clamps into the static 2-D fields.  Call once on the host
      !! after `tideamp` and `h2` hold the raw (file or uniform) values and BEFORE `enter_data`.
      !! Per cell, with `D` the resting column depth:
      !!   * `U = tideamp` where wet and `D >= min_zbot`, else 0;
      !!   * `<h^2> <- min(<h^2>, (frac_rough*D)^2)`, 0 on dry cells (Jayne & St Laurent 2001);
      !!   * `c_e = 0.5*rho0*kappa_h2*kappa_itides*<h^2>*U^2`  [kg s-2],
      !!     so the energy input is `E = min(c_e*N_b, e_max)`.
      type(ocean_tidal_mixing_t), intent(inout) :: this
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: depth(nx, ny)
         !! Resting column depth D (m), positive.  Setup passes `barotropic%b`, so a warm restart
         !! folds the same `min_zbot` mask and `frac_rough*D` cap as the cold run it resumes.
      real(wp), intent(in) :: wet(nx, ny)
         !! Wet mask (1 wet, 0 land).
      integer :: i, j
      real(wp) :: dd, h2c, u

      do j = 1, ny
         do i = 1, nx
            dd = max(depth(i, j), 0.0_wp)
            u = this%tideamp(i, j)
            h2c = this%h2(i, j)
            if (wet(i, j) <= 0.0_wp .or. dd < this%min_zbot) then
               u = 0.0_wp
               h2c = 0.0_wp
            end if
            h2c = min(h2c, (this%frac_rough*dd)**2)
            this%tideamp(i, j) = u
            this%h2(i, j) = h2c
            this%c_e(i, j) = 0.5_wp*this%rho0*this%kappa_h2*this%kappa_itides*h2c*u**2
         end do
      end do
   end subroutine tidal_mixing_fold_static_fields

   ! =================================================================
   ! Merge into the vmix interface fields
   ! =================================================================

   pure subroutine tidal_mixing_merge_into_kt(this, nx, ny, nzp1, kv, kt)
      !! Fold the tidal diffusivity into the vmix interface fields, ADDITIVELY (interior-
      !! diffusivity semantics, like kappa-shear).  Called EVERY stage (PP81 rewrites kv/kt each
      !! stage; `kd_int` itself refreshes at thermo cadence).  Interior interfaces only: K=1
      !! (bed) and K=nzp1 (surface) stay zero in both source and target.
      type(ocean_tidal_mixing_t), intent(in) :: this
      integer, intent(in) :: nx, ny, nzp1
         !! Interface-field extents (explicit shape: assumed-shape dummies in a `do concurrent`
         !! kernel make NVHPC walk the descriptor with per-launch memcpys; this runs every stage).
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
         !! Momentum viscosity at interfaces; gets prandtl_tidal*kd.
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
         !! Tracer diffusivity at interfaces; gets kd.

      call tidal_merge_impl(nx, ny, nzp1, this%prandtl_tidal, this%kd_int, kv, kt)
   end subroutine tidal_mixing_merge_into_kt

   pure subroutine tidal_merge_impl(nx, ny, nzp1, prandtl_tidal, kd_int, kv, kt)
      !! Flat explicit-shape impl of `tidal_mixing_merge_into_kt` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components).
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(in) :: prandtl_tidal
      real(wp), intent(in) :: kd_int(nx, ny, nzp1)
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      integer :: i, j, k

      do concurrent(k=2:nzp1 - 1, j=1:ny, i=1:nx)
         kt(i, j, k) = kt(i, j, k) + kd_int(i, j, k)
         kv(i, j, k) = kv(i, j, k) + prandtl_tidal*kd_int(i, j, k)
      end do
   end subroutine tidal_merge_impl

   ! =================================================================
   ! Main compute (outer shim)
   ! =================================================================

   subroutine tidal_mixing_compute(grid, this, ms, dt)
      !! Run tidal mixing over the domain: fill `this%kd_int` (interface diffusivity).  Call at
      !! thermo cadence with the thermo dt.  Outer shim: dereferences the tracer-registry `c`
      !! arrays on the host (the array-of-DT indirection blocks NVHPC device codegen), then
      !! forwards to the column kernel.  `dt` is unused (the diagnostic Kd is steady) but kept
      !! for signature parity with the other interior closures.  Not `pure`: it sizes the shared
      !! column pool (`rdb_column_pool`).
      type(hgrid_t), intent(in) :: grid
      type(ocean_tidal_mixing_t), intent(inout) :: this
      type(multilayer_state_t), intent(in), target :: ms
      real(wp), intent(in) :: dt

      integer :: nwork, nblk
      real(wp), pointer, contiguous :: s_rho(:, :, :)

      if (dt < 0.0_wp) return
      if (ms%idx_temperature <= 0 .or. ms%idx_salinity <= 0) return
      call density_salinity(ms, s_rho)

      nwork = tm_nwork_override
      if (nwork < 1) nwork = ws_balanced_nwork(grid%nx_total*grid%ny_total, TM_NWORK_CAP)
      nblk = tm_ws_nblk(nwork)
      call column_pool_ensure(tm_ws_elems(ms%nz_ml, nwork))
      call tidal_mixing_column_kernel(this, ms, grid%nx_total, grid%ny_total, ms%nz_ml, &
                                      ms%tracers(ms%idx_temperature)%c, &
                                      s_rho, &
                                      nwork, nblk, col_pool)
   end subroutine tidal_mixing_compute

   pure function tm_ws_nblk(nwork) result(nblk)
      !! Blocks of the column workspace for `nwork` workers: whole blocks plus one spare, so the
      !! last lane's sequence association stays inside it (also for a test-hook `nwork` that is
      !! not a multiple of `WS_LANES`).
      integer, intent(in) :: nwork
      integer :: nblk
      nblk = (nwork + WS_LANES - 1)/WS_LANES + 1
   end function tm_ws_nblk

   pure function tm_ws_elems(nz, nwork) result(n)
      !! Elements of the `(WS_LANES, TM_NSLOT, nz+1, nblk)` region of the shared column pool.
      integer, intent(in) :: nz, nwork
      integer(int64) :: n
      n = int(WS_LANES*TM_NSLOT, int64)*(nz + 1)*tm_ws_nblk(nwork)
   end function tm_ws_elems

   subroutine tidal_mixing_set_nwork(nwork)
      !! Test hook: fix the column kernel's worker count (`<= 0` restores the default).
      integer, intent(in) :: nwork
      tm_nwork_override = nwork
   end subroutine tidal_mixing_set_nwork

   pure subroutine column_layer_n2(eos, rho0, nz, h_col, t_col, s_col, n2_col)
      !! Layer-centred squared buoyancy frequency of ONE column, shared by the internal-tide
      !! kernel and the law-of-the-wall BBL mixing (`rdb_ocean_bbl_mixing`) so both read the
      !! identical stratification.  `n2_col(k)` is the buoyancy gradient between the centres of
      !! layer `k` and the layer above (`k+1`), over their centre spacing `0.5*(h(k)+h(k+1))`:
      !! the N^2 at the TOP interface of layer `k` (interface `k+1`).  Pressure accumulates
      !! downward from the surface for the EOS in-situ derivatives.  The surface layer has no
      !! overlying layer, so `n2_col(nz) = 0`.  Clamped `>= 0`.  Thicknesses are floored at
      !! `H_VANISHED` inside.
      !!
      !! Plain-column entry of `column_layer_n2_l` (both strides 1).
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: rho0
      integer, intent(in) :: nz
      real(wp), intent(in) :: h_col(nz), t_col(nz), s_col(nz)
      real(wp), intent(out) :: n2_col(nz)
      call column_layer_n2_l(eos, rho0, 1, 1, nz, h_col, t_col, s_col, n2_col)
   end subroutine column_layer_n2

   pure subroutine column_layer_n2_l(eos, rho0, ldh, ldn, nz, h_col, t_col, s_col, n2_col)
      !! `column_layer_n2` on strided columns: `h_col`, `t_col`, `s_col` have layer stride `ldh`
      !! (`nx*ny` from a state field's `(i,j,1)` element), `n2_col` stride `ldn` (a workspace
      !! lane).  The thickness is floored at `H_VANISHED` here (idempotent on a floored column),
      !! so a caller can hand in the raw `h_layer`.
      !$acc routine seq
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: rho0
      integer, intent(in) :: ldh, ldn
      integer, intent(in) :: nz
      real(wp), intent(in) :: h_col((nz - 1)*ldh + 1), t_col((nz - 1)*ldh + 1), s_col((nz - 1)*ldh + 1)
      real(wp), intent(out) :: n2_col((nz - 1)*ldn + 1)

      integer :: k, kh, kh1
      real(wp) :: p_int, t_int, s_int, dsv_dt_k, dsv_ds_k, dbuoy_t, dbuoy_s, dz_eff

      p_int = 0.0_wp
      n2_col((nz - 1)*ldn + 1) = 0.0_wp
      do k = nz - 1, 1, -1
         kh = (k - 1)*ldh + 1
         kh1 = k*ldh + 1
         ! Walk pressure down from the surface to the k/k+1 interface.
         p_int = p_int + GRAVITY*rho0*max(h_col(kh1), H_VANISHED)
         t_int = 0.5_wp*(t_col(kh) + t_col(kh1))
         s_int = 0.5_wp*(s_col(kh) + s_col(kh1))
         call eos_specvol_derivs(eos, t_int, s_int, p_int, dsv_dt_k, dsv_ds_k)
         dbuoy_t = GRAVITY*rho0*dsv_dt_k
         dbuoy_s = GRAVITY*rho0*dsv_ds_k
         dz_eff = 0.5_wp*(max(h_col(kh), H_VANISHED) + max(h_col(kh1), H_VANISHED))
         n2_col((k - 1)*ldn + 1) = (dbuoy_t*(t_col(kh1) - t_col(kh)) + &
                                    dbuoy_s*(s_col(kh1) - s_col(kh)))/ &
                                   max(dz_eff, H_VANISHED)
         if (n2_col((k - 1)*ldn + 1) < 0.0_wp) n2_col((k - 1)*ldn + 1) = 0.0_wp
      end do
   end subroutine column_layer_n2_l

   pure subroutine tidal_mixing_column_kernel(this, ms, nx, ny, nz, hT, hS, nwork, nblk, ws)
      !! Per-column St-Laurent flux-bookkeeping sweep, run by `nwork` persistent workers; each
      !! column is a serial upward sweep from the bed.
      !!
      !! "The bed" is `kbed = ms%k_bot(i,j)`, the first LIVE layer (`1` off `z_fixed`). Under
      !! `z_fixed` the layers below are inert fillers: anchoring at `k = 1` would read `N_bot = 0`
      !! across them and hand fillers a TKE share, so every sweep step starts at `kbed`.
      !!
      !! Per column: N^2 from layer-centred buoyancy (clamped >= 0); E = `e_in(i,j)` or
      !! `TKE_coef*N_bot` (`e_compute`), masked where H < min_zbot; sweep with `Inv_int`, TKE
      !! bookkeeping, `Kd_add` capped at `kd_max`, deposited 50/50 at the bounding interfaces.
      type(ocean_tidal_mixing_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      integer, intent(in) :: nx, ny, nz
         !! `grid%nx_total`, `grid%ny_total`, `ms%nz_ml`.
      real(wp), intent(in) :: hT(nx, ny, nz)
         !! Temperature concentration (degC), host-dereferenced by the shim.
      real(wp), intent(in) :: hS(nx, ny, nz)
         !! Salinity concentration (PSU), host-dereferenced by the shim.
      integer, intent(in) :: nwork, nblk
         !! Workers, and blocks of `ws`.
      real(wp), intent(inout) :: ws(WS_LANES, TM_NSLOT, nz + 1, nblk)
         !! Column workspace (a region of `rdb_column_pool :: col_pool`); worker `w` owns lane `mod(w-1, WS_LANES)+1` of block
         !! `(w-1)/WS_LANES+1`.

      real(wp) :: gamma_l, mu_l, zeta_l, kd_max_l, omega2_l, rho0_l, izeta

      gamma_l = this%gamma
      mu_l = this%mu
      zeta_l = this%zeta
      kd_max_l = this%kd_max
      omega2_l = this%omega2
      rho0_l = this%rho0
      izeta = 1.0_wp/zeta_l

      call tm_column_impl(nx, ny, nz, nwork, nblk, hT, hS, ws, gamma_l, mu_l, kd_max_l, omega2_l, &
                          rho0_l, izeta, ms%h_layer, ms%k_bot, ms%wet_mask, this%kd_int, this%e_in, &
                          this%tideamp, this%h2, this%c_e, this%eos, this%bed_lump, this%e_compute, &
                          this%limiter_reinject, this%n2_bot_rough_avg, this%n2_mean_interfaces, &
                          this%polzin, this%use_fields, this%e_max, this%frac_rough, this%h2_rough, &
                          this%kappa_h2, this%kappa_itides, this%min_zbot, this%nbotref_polzin, &
                          this%nu_polzin, this%polzin_decay_scale_factor, this%polzin_min_decay_scale, &
                          this%polzin_scale_max_factor, this%utide, size(this%work, 1), &
                          size(this%work, 2), size(this%work, 3), size(this%work) > 1, this%work)
   end subroutine tidal_mixing_column_kernel

   pure subroutine tm_column_impl(nx, ny, nz, nwork, nblk, hT, hS, ws, gamma_l, mu_l, kd_max_l, &
                                  omega2_l, rho0_l, izeta, h_layer, k_bot, wet_mask, kd_int, e_in, &
                                  tideamp, h2, c_e, eos, bed_lump, e_compute, limiter_reinject, &
                                  n2_bot_rough_avg, n2_mean_interfaces, polzin, use_fields, e_max, &
                                  frac_rough, h2_rough, kappa_h2, kappa_itides, min_zbot, &
                                  nbotref_polzin, nu_polzin, polzin_decay_scale_factor, &
                                  polzin_min_decay_scale, polzin_scale_max_factor, utide, &
                                  nxw, nyw, nzw, do_work, work)
      !! Flat explicit-shape impl of `tidal_mixing_column_kernel` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components).  `eos` is a flat POD, passed whole.
      integer, intent(in) :: nx
      integer, intent(in) :: ny
      integer, intent(in) :: nz
      integer, intent(in) :: nwork
      integer, intent(in) :: nblk
      real(wp), intent(in) :: hT(nx, ny, nz)
      real(wp), intent(in) :: hS(nx, ny, nz)
      real(wp), intent(inout) :: ws(WS_LANES, TM_NSLOT, nz + 1, nblk)
      real(wp), intent(in) :: gamma_l
      real(wp), intent(in) :: mu_l
      real(wp), intent(in) :: kd_max_l
      real(wp), intent(in) :: omega2_l
      real(wp), intent(in) :: rho0_l
      real(wp), intent(in) :: izeta
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      integer, intent(in) :: k_bot(nx, ny)
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(inout) :: kd_int(nx, ny, nz + 1)
      real(wp), intent(in) :: e_in(nx, ny)
      real(wp), intent(in) :: tideamp(nx, ny)
      real(wp), intent(in) :: h2(nx, ny)
      real(wp), intent(in) :: c_e(nx, ny)
      type(eos_t), intent(in) :: eos
      logical, intent(in) :: bed_lump
      logical, intent(in) :: e_compute
      logical, intent(in) :: limiter_reinject
      logical, intent(in) :: n2_bot_rough_avg
      logical, intent(in) :: n2_mean_interfaces
      logical, intent(in) :: polzin
      logical, intent(in) :: use_fields
      real(wp), intent(in) :: e_max
      real(wp), intent(in) :: frac_rough
      real(wp), intent(in) :: h2_rough
      real(wp), intent(in) :: kappa_h2
      real(wp), intent(in) :: kappa_itides
      real(wp), intent(in) :: min_zbot
      real(wp), intent(in) :: nbotref_polzin
      real(wp), intent(in) :: nu_polzin
      real(wp), intent(in) :: polzin_decay_scale_factor
      real(wp), intent(in) :: polzin_min_decay_scale
      real(wp), intent(in) :: polzin_scale_max_factor
      real(wp), intent(in) :: utide
      integer, intent(in) :: nxw, nyw, nzw
      logical, intent(in) :: do_work
         !! `work` is a full field: store the power taken.
      real(wp), intent(inout) :: work(nxw, nyw, nzw)

      integer :: i, j, k, kbed, w, lane, blk, cell
      real(wp) :: e_col, h_tot, n_bot, tke_coef, h2c, e_cap
      real(wp) :: inv_int, hz, tke_bot, tke_rem, z_top, frac_top, tke_lay
      real(wp) :: dz_eff, denom, kd_lay
      real(wp) :: tke_used, tke_cap, h_amp, sum_db, sum_dz, zc_k, span_k, n2_b
      real(wp) :: u_col, nbar2, zp_st, i_p, zs_top, zs_max
      integer :: klast
      logical :: pz_col, mean_if
      real(wp) :: nb_int

      !$acc data present(ws)
      do concurrent(w=1:nwork) &
         local(lane, blk, cell, i, j, k, kbed, e_col, h_tot, n_bot, tke_coef, h2c, e_cap, &
               inv_int, hz, tke_bot, tke_rem, z_top, frac_top, tke_lay, &
               dz_eff, denom, kd_lay, &
               tke_used, tke_cap, h_amp, sum_db, sum_dz, zc_k, span_k, n2_b, klast, &
               u_col, nbar2, zp_st, i_p, zs_top, zs_max, pz_col, mean_if, nb_int)
         lane = mod(w - 1, WS_LANES) + 1
         blk = (w - 1)/WS_LANES + 1
         !$acc loop seq
         do cell = w, nx*ny, nwork
            i = mod(cell - 1, nx) + 1
            j = (cell - 1)/nx + 1

            ! ---- Default output: zero contribution (overwritten if wet) ----
            !$acc loop seq
            do k = 1, nz + 1
               kd_int(i, j, k) = 0.0_wp
            end do
            if (do_work) then
               !$acc loop seq
               do k = 1, nz
                  work(i, j, k) = 0.0_wp
               end do
            end if

            if (wet_mask(i, j) > 0.0_wp) then
               kbed = k_bot(i, j)
               ! ---- Gather (bottom-up; floor thickness, back out T,S) ----
               ! `h_tot` is the LIVE column (the fillers below `kbed` are not water the internal tide
               ! can mix).
               h_tot = 0.0_wp
               !$acc loop seq
               do k = kbed, nz
                  h_tot = h_tot + h_layer(i, j, k)
               end do

               ! ---- Layer-centred N^2 ----
               ! Shared producer (also read by the law-of-the-wall BBL mixing).
               ! h, T, S in place (stride nx*ny; the thickness floor is inside), N^2 into the lane.
               call column_layer_n2_l(eos, rho0_l, nx*ny, TM_LD, nz, h_layer(i, j, 1), &
                                      hT(i, j, 1), hS(i, j, 1), ws(lane, TM_N2, 1, blk))

               ! ---- Energy input E(x,y) ----
               ! Prescribed field, or (`e_compute`) state-dependent internal-tide generation,
               ! Jayne & St Laurent (2001):
               !   E = min( 0.5*rho0*kappa_h2*kappa_itides*<h^2>*U_tide^2 * N_bot, e_max )
               ! with the roughness clamp <h^2> <= (frac_rough*H)^2.  The rho0 factor sets E in
               ! W/m^2, so it lands correctly in the rho0*dz*(N^2+Omega^2) Kd divisor.  N_bot =
               ! sqrt(N^2) at the bed-most interior interface (the N^2 column at `kbed`, the gradient across
               ! the two deepest LIVE layers).
               if (e_compute .or. n2_bot_rough_avg .or. polzin) then
                  if (use_fields) then
                     h2c = h2(i, j)   ! setup-clamped file/uniform field
                  else
                     h2c = min(h2_rough, (frac_rough*h_tot)**2)
                  end if
               end if

               ! ---- Near-bed N^2: roughness-height average (opt-in, Melet et al. 2013) ----
               ! Walk up from the bed interface by interface, accumulating the buoyancy jump and the
               ! centre spacing; z is the centre height of the layer above the interface just taken.
               ! Once z exceeds h_amp = sqrt(<h^2>), ONE MORE interface (if any) is accumulated and
               ! the walk stops, so even h_amp = 0 averages two interfaces (hence not bit-identical
               ! to the raw gradient; gated by the knob).  N_b^2 = sum jumps / sum spans replaces
               ! the layer N^2 over every interface taken.
               mean_if = polzin .or. n2_mean_interfaces
               if (mean_if) then
                  ! Layer N^2 from the RAW interface jumps (db = n2*span): mean of the two bounding
                  ! jumps over the layer thickness; the bed and surface interfaces carry no jump.
                  !$acc loop seq
                  do k = 1, nz
                     ws(lane, TM_N2L, k, blk) = 0.0_wp
                  end do
                  !$acc loop seq
                  do k = kbed, nz
                     sum_db = 0.0_wp
                     if (k > kbed) sum_db = sum_db + ws(lane, TM_N2, k - 1, blk)*0.5_wp* &
                                            (max(h_layer(i, j, k - 1), H_VANISHED) + max(h_layer(i, j, k), H_VANISHED))
                     if (k < nz) sum_db = sum_db + ws(lane, TM_N2, k, blk)*0.5_wp* &
                                          (max(h_layer(i, j, k), H_VANISHED) + max(h_layer(i, j, k + 1), H_VANISHED))
                     ws(lane, TM_N2L, k, blk) = 0.5_wp*sum_db/max(h_layer(i, j, k), H_VANISHED)
                  end do
               end if
               if (n2_bot_rough_avg) then
                  h_amp = sqrt(max(h2c, 0.0_wp))
                  sum_db = 0.0_wp
                  sum_dz = 0.0_wp
                  zc_k = 0.5_wp*max(h_layer(i, j, kbed), H_VANISHED)
                  klast = kbed - 1
                  !$acc loop seq
                  do k = kbed, nz - 1
                     span_k = 0.5_wp*(max(h_layer(i, j, k), H_VANISHED) + &
                                      max(h_layer(i, j, k + 1), H_VANISHED))
                     sum_db = sum_db + ws(lane, TM_N2, k, blk)*span_k
                     sum_dz = sum_dz + span_k
                     klast = k
                     zc_k = zc_k + span_k
                     if (zc_k > h_amp) then
                        if (k + 1 <= nz - 1) then
                           span_k = 0.5_wp*(max(h_layer(i, j, k + 1), H_VANISHED) + &
                                            max(h_layer(i, j, k + 2), H_VANISHED))
                           sum_db = sum_db + ws(lane, TM_N2, k + 1, blk)*span_k
                           sum_dz = sum_dz + span_k
                           klast = k + 1
                        end if
                        exit
                     end if
                  end do
                  if (klast >= kbed) then
                     n2_b = sum_db/max(sum_dz, H_VANISHED)
                     !$acc loop seq
                     do k = kbed, klast
                        ws(lane, TM_N2, k, blk) = n2_b
                        if (mean_if) ws(lane, TM_N2L, k, blk) = n2_b
                     end do
                  end if
               end if

               if (e_compute) then
                  if (use_fields) then
                     tke_coef = c_e(i, j)
                  else
                     tke_coef = 0.5_wp*rho0_l*kappa_h2*kappa_itides*h2c*utide**2
                  end if
                  n_bot = sqrt(max(ws(lane, TM_N2, kbed, blk), 0.0_wp))
                  e_col = tke_coef*n_bot
                  e_cap = e_max
                  if (e_col > e_cap) e_col = e_cap
               else
                  e_col = e_in(i, j)
               end if
               ! Mask off shallow columns (H < min_zbot).
               if (h_tot < min_zbot) e_col = 0.0_wp
               ! Layer-form N^2 feeds the profile and TKE->Kd conversion; the interface near-bed
               ! value (`nb_int`) already set the energy.
               nb_int = sqrt(max(ws(lane, TM_N2, kbed, blk), 0.0_wp))
               if (mean_if) then
                  !$acc loop seq
                  do k = kbed, nz
                     ws(lane, TM_N2, k, blk) = ws(lane, TM_N2L, k, blk)
                  end do
               end if

               ! ---- Inv_int normalization (Adcroft reciprocal) ----
               ! L'Hospital degenerate-thin-column guard: H/zeta -> 0 => 1.
               hz = h_tot*izeta
               if (hz < 1.0e-14_wp) then
                  inv_int = 1.0_wp
               else
                  inv_int = 1.0_wp/(1.0_wp - rdb_sm_exp(-hz))
               end if

               ! ---- Polzin (2009) scale: per-column scalars ----
               ! Replaces `inv_int` by `I_p` and the exponential fraction by the stretched algebraic
               ! one in the sweep below.  `nbar2` is the live-column mean of N^2 (after any near-bed
               ! replacement).
               pz_col = polzin
               if (pz_col) then
                  if (use_fields) then
                     u_col = tideamp(i, j)
                  else
                     u_col = utide
                  end if
                  nbar2 = 0.0_wp
                  !$acc loop seq
                  do k = kbed, nz
                     nbar2 = nbar2 + ws(lane, TM_N2, k, blk)*max(h_layer(i, j, k), H_VANISHED)
                  end do
                  nbar2 = nbar2/max(h_tot, H_DIV_EPS)
                  n_bot = nb_int
                  zp_st = polzin_stretched_scale(u_col, h2c, n_bot, nbar2, h_tot, &
                                                 nu_polzin, nbotref_polzin, &
                                                 kappa_itides, &
                                                 polzin_decay_scale_factor, &
                                                 polzin_scale_max_factor, &
                                                 polzin_min_decay_scale)
                  i_p = 1.0_wp + zp_st/max(h_tot, H_DIV_EPS)
                  zs_max = 1.0e14_wp*max(h_tot, H_DIV_EPS)*nbar2
                  zs_top = 0.0_wp
                  inv_int = i_p
               end if

               ! ---- Flux bookkeeping sweep (St-Laurent 2002), bed -> surf ----
               ! TKE_bot = q*mu*E is the total locally-dissipated power; the 1/rho0 Boussinesq
               ! factor lives in the TKE->Kd divisor (rho0*dz*(N^2+Omega^2)), so
               ! Sum(TKE_lay) == q*mu*E exactly regardless of where rho enters.
               tke_bot = gamma_l*mu_l*e_col
               tke_rem = inv_int*tke_bot
               z_top = 0.0_wp
               ! Layers below `kbed` are inert bed fillers: no share of the TKE (nothing deposited).
               !$acc loop seq
               do k = kbed, nz
                  z_top = z_top + max(h_layer(i, j, k), H_VANISHED)
                  if (pz_col) then
                     ! Stretched height: skip the increment when N^2 ~ 0 (degenerate column).
                     if (nbar2 <= 0.0_wp) then
                        zs_top = z_top   ! unstratified: z* = z
                     else if (max(h_layer(i, j, k), H_VANISHED)*ws(lane, TM_N2, k, blk) < zs_max) then
                        zs_top = zs_top + max(h_layer(i, j, k), H_VANISHED)*ws(lane, TM_N2, k, blk) &
                                 /nbar2
                     end if
                     frac_top = inv_int*zp_st/(zp_st + zs_top)
                  else
                     frac_top = inv_int*rdb_sm_exp(-z_top*izeta)
                  end if
                  tke_lay = tke_rem - tke_bot*frac_top

                  ! TKE_to_Kd = 1/(rho0*dz*(N^2+Omega^2)).  dz floored at H_VANISHED and the divisor
                  ! armoured with H_DIV_EPS.
                  dz_eff = max(h_layer(i, j, k), H_VANISHED)
                  denom = rho0_l*dz_eff*(ws(lane, TM_N2, k, blk) + omega2_l)
                  denom = max(denom, H_DIV_EPS)

                  ! Power taken out of the upward flux by this layer.  Default: the whole natural
                  ! share.  `bed_lump`: the bed layer takes none (its share rides up into the first
                  ! interior layer).  `limiter_reinject`: an interior layer takes at most
                  ! `denom*kd_max` (the TKE that gives exactly Kd = kd_max); the excess stays in the
                  ! flux for the layer above, and a vanished layer takes nothing.
                  tke_used = tke_lay
                  if (bed_lump .and. k == kbed) then
                     tke_used = 0.0_wp
                  else if (limiter_reinject .and. k > kbed .and. k < nz) then
                     ! a vanished layer is skipped (takes no power)
                     if (h_layer(i, j, k) <= H_VANISHED) then
                        tke_used = 0.0_wp
                     else if (kd_max_l >= 0.0_wp) then
                        tke_cap = denom*kd_max_l
                        if (tke_used > tke_cap) tke_used = tke_cap
                     end if
                  end if
                  tke_rem = tke_rem - tke_used
                  if (do_work) work(i, j, k) = tke_used
                  kd_lay = tke_used/denom
                  ! Per-layer physical cap.  Default (`energy_limiter = "clamp"`): a bare Kd_max clip
                  ! that DISCARDS the clipped power; the energy invariant is asserted on the PRE-clip
                  ! TKE_lay.  Under `reinject` the layer TKE is already capped above, so this clip
                  ! only guards round-off.
                  if (kd_max_l >= 0.0_wp .and. kd_lay > kd_max_l) kd_lay = kd_max_l
                  ! ---- D1 + deposit (see below the loop): the bed (`kbed`) and surface (`nz`)
                  ! layers deposit nothing; an interior layer splits its Kd 50/50 onto its bed
                  ! interface k and top interface k+1, in the same order as a deposit pass after
                  ! the sweep (interface k takes layer k-1's half first).
                  if (k > kbed .and. k < nz) then
                     kd_int(i, j, k) = kd_int(i, j, k) + 0.5_wp*kd_lay
                     kd_int(i, j, k + 1) = kd_int(i, j, k + 1) + 0.5_wp*kd_lay
                  end if
               end do

               ! ---- D1: exclude the BED and SURFACE LAYERS from deposition ----
               ! MOM6 (St Laurent/Simmons; MOM_set_diffusivity find_TKE_to_Kd) sets
               ! TKE_to_Kd = 0 on BOTH endpoint layers and deposits the interior only.  Here (bottom-
               ! up) both ends deposit nothing.  The bed layer (`kbed`: k=1, or the first
               ! LIVE layer `k_bot` under z_fixed) belongs to the BBL drag; the surface layer (k=nz)
               ! is the mixed layer, owned by EPBL/KPP, and has no overlying layer so its kernel N^2
               ! is 0 (its Omega^2-only inflated Kd would over-mix interface K=nz on shallow
               ! energetic columns).  Zeroing the deposited Kd does NOT touch the TKE bookkeeping
               ! above (tke_lay/tke_rem are unchanged): the energy invariant is asserted on the
               ! pre-deposit TKE_lay.  The sweep above deposits neither.

               ! ---- Deposit per-layer Kd_add 50/50 at the two bounding interfaces ----
               ! DIVERGENCE D2: MOM6 splits the layer power 0.5/0.5 across its bounding interfaces;
               ! this mirrors that.  Global interface K is the BOTTOM interface of layer K, so layer
               ! k contributes to interfaces k (its bed) and k+1 (its top).
               ! (done in the sweep above)
               ! D1 (cont.): zero the bed (K=kbed) and surface (K=nz+1) interface end-caps;
               ! `vmix_assemble` / EPBL / BBL own them.  With the bed LAYER (k=kbed) and surface
               ! LAYER (k=nz) excluded above, interface K=kbed+1 receives nothing from k=kbed (only
               ! k=kbed+1's bed half) and interface K=nz nothing from k=nz (only k=nz-1's top half):
               ! the full endpoint exclusion.
               kd_int(i, j, kbed) = 0.0_wp
               kd_int(i, j, nz + 1) = 0.0_wp
            end if
         end do
      end do
      !$acc end data
   end subroutine tm_column_impl

   pure function ocean_tidal_mixing_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the tidal mixing slot (0 when unallocated).  One
      !! `arr_bytes` term per array: add a term here when a new allocatable joins the type.
      class(ocean_tidal_mixing_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%e_in) &
               + arr_bytes(this%tideamp) &
               + arr_bytes(this%h2) &
               + arr_bytes(this%c_e) &
               + arr_bytes(this%kd_int) &
               + arr_bytes(this%work)
   end function ocean_tidal_mixing_bytes

end module rdb_ocean_tidal_mixing
