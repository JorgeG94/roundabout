!! Energetics-based planetary boundary layer (EPBL) for the ocean core.
module rdb_ocean_epbl
   !! **Reproducibility.** Every exp/log/pow/cbrt/erfc is the position-independent
   !! `rdb_sm_*` library, never the compiler intrinsic, so a column does not depend on
   !! its place in a vector loop or the tile width.
   !!
   !! Prognostic-energy surface boundary layer (Reichl & Hallberg, 2018, Ocean Modelling
   !! 132): wind gives mechanical TKE (mstar·rho0·u*^3·dt), surface buoyancy loss gives
   !! convective PE (nstar-weighted). Each interface gets the largest diffusivity whose PE
   !! cost the remaining TKE can pay; mixing stops where the energy runs out (the mixed-layer
   !! depth). Energetically closed and unconditionally stable. Knobs:
   !! `docs/generated_nml_knobs.md`.
   !!
   !! **River mixing** (`[ocean.epbl] rivermix_depth` = D; default 0 = off, bit-identical):
   !! external PE of mixing fresh runoff over depth D, `E_river = max(0, 0.5 D g beta_S
   !! S_sfc R dt)` (J/m^2, `epbl_rivermix_energy`; `R = sf%runoff`, `beta_S = -rho0 dSV/dS`),
   !! added to `ctke_sfc` before its sign test. Energy only: not capped at D. The surface
   !! deposit and the `freshwater = "mass"` step run before mixing, so `S_sfc` is post-dilution.
   !!
   !! Scope: surface boundary layer only (no bottom ePBL, no mean-KE->TKE). Langmuir
   !! enhancement is the LF17 wind-only path. `kd_int(:,:,k)` sits at the bottom of layer
   !! k; `kd_int(:,:,1)` (bed) and `kd_int(:,:,nz+1)` (surface) are 0.
   !!
   !! Mutually exclusive with KPP. PP81 interior and background run underneath;
   !! `epbl_merge_into_kv_kt` folds `kd_int` into `vmix%kv`/`vmix%kt` additively or by max.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp, GRAVITY, H_DIV_EPS, H_VANISHED
   use rdb_eos, only: eos_t, eos_specvol_derivs
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_density_salinity, only: density_salinity
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t, &
                                     sw_transmission, sw_pe_cost_shape
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   use rdb_scratch_3d, only: scratch_3d_buffer_t, &
                             scratch_3d_buffer_enter_data_impl, &
                             scratch_3d_buffer_exit_data_impl
   implicit none
   private

   public :: ocean_epbl_t
   public :: epbl_compute
   public :: epbl_merge_into_kv_kt
   public :: epbl_find_mstar
   public :: epbl_rivermix_energy
   public :: epbl_mixlen_shape
   public :: epbl_lf17_wave_state
   public :: epbl_lf17_la
   public :: epbl_lt_enhance
   public :: parse_epbl_mstar_scheme
   public :: parse_epbl_vstar_scheme
   public :: parse_epbl_combine
   public :: epbl_merge_max_shear
   public :: parse_epbl_lt_scheme

   ! mstar (mechanical TKE / u*^3) scheme tags.
   integer, parameter, public :: EPBL_MSTAR_CONSTANT = 1
      !! Fixed mstar (the simplest credible configuration).
   integer, parameter, public :: EPBL_MSTAR_OM4 = 2
      !! Ekman/Obukhov-balance form used by MOM6's OM4 production
      !! config (Reichl & Hallberg 2018 Appendix).
   integer, parameter, public :: EPBL_MSTAR_RH18 = 3
      !! Reichl & Hallberg (2018) eq. fits (cN1..cS2 coefficients).

   ! Turbulent-velocity-scale scheme tags.
   integer, parameter, public :: EPBL_VSTAR_CUBE_ROOT = 1
      !! vstar = vstar_scale_fac * (TKE / (dt rho0))^(1/3).
   integer, parameter, public :: EPBL_VSTAR_RH18 = 2
      !! Separate mechanical (u*-proportional, surface-decaying) +
      !! convective cube-root contributions (RH18).

   ! Combination of kd_epbl with the interior closure's kv/kt.
   integer, parameter, public :: EPBL_COMBINE_ADD = 1
      !! kt += kd ; kv += prandtl*kd  (MOM6 EPBL_IS_ADDITIVE=.true.)
   integer, parameter, public :: EPBL_COMBINE_MAX = 2
      !! kt = max(kt, kd) ; kv = max(kv, prandtl*kd)
   integer, parameter, public :: EPBL_COMBINE_MAX_SHEAR = 3
      !! Kappa-shear and ePBL combine by max, the rest stays additive:
      !! kt = bg + max(kd_shear, kd_epbl) + others, kv = bg +
      !! max(kv_shear, prandtl*kd_epbl) + others (MOM6 EPBL_IS_ADDITIVE=.false.
      !! with a kappa-shear interior).  Needs kappa-shear merged BEFORE
      !! `epbl_merge_max_shear`; without kappa-shear it is exactly "add".

   ! Langmuir-enhancement scheme tags (Reichl & Li 2019 forms).
   integer, parameter, public :: EPBL_LT_NONE = 0
   integer, parameter, public :: EPBL_LT_RESCALE = 1
      !! mstar *= min(max_enh, 1 + coef * La^exp)  (multiplicative)
   integer, parameter, public :: EPBL_LT_ADDITIVE = 2
      !! mstar += coef * La^exp

   ! Thickness regulariser added to every layer thickness used inside the energy solve (MOM6
   ! H_subroundoff role): keeps the pivot products bdt1 = hp_a*hp_b representable when a layer
   ! vanishes.  Division safety only: aliases the constant of record `H_DIV_EPS`.
   real(wp), parameter :: H_NEGLECT = H_DIV_EPS

   ! ---- LF17 / COARE 3.5 empirical constants ----
   ! Parts of the cited formulas, NOT input knobs.  Li & Fox-Kemper (2017) statistical wave
   ! state; Edson et al. (2013) COARE 3.5 drag; Webb & Fox-Kemper (2015) / Breivik et al. (2016)
   ! surface-layer-averaged Stokes drift over a Phillips spectrum.
   real(wp), parameter :: LT_VONKAR_WAVES = 0.40_wp
      !! von Karman constant used by the COARE u*->U10 inversion.
   real(wp), parameter :: LT_NU_AIR = 1.0e-6_wp
      !! Kinematic viscosity of air (m^2/s) for the smooth-flow z0.
   real(wp), parameter :: LT_RHO_AIR = 1.225_wp
      !! Air density (kg/m^3) for the water->air u* conversion.
   real(wp), parameter :: LT_CHARNOCK_MIN = 0.028_wp
      !! Cap on the Charnock parameter.
   real(wp), parameter :: LT_CHARNOCK_SLOPE = 0.0017_wp
      !! d(alpha_Charnock)/dU10 (s/m).
   real(wp), parameter :: LT_CHARNOCK_ICPT = -0.005_wp
      !! Charnock intercept at U10 = 0.
   real(wp), parameter :: LT_US_TO_U10 = 0.0162_wp
      !! Surface Stokes drift / U10 (Webb 2011).
   real(wp), parameter :: LT_SWH_FROM_U10SQ = 0.0246_wp
      !! Significant wave height = c * U10^2 (s^2/m).
   real(wp), parameter :: LT_U19P5_TO_U10 = 1.075_wp
      !! Pierson-Moskowitz U19.5/U10 ratio.
   real(wp), parameter :: LT_FM_INTO_FP = 1.296_wp
      !! Mean / peak frequency ratio (Webb 2011).
   real(wp), parameter :: LT_R_LOSS = 0.667_wp
      !! Stokes-transport loss ratio.
   real(wp), parameter :: LT_PI = 4.0_wp*atan(1.0_wp)
      !! Compile-time constant expression (folded), not a runtime `atan`.

   ! Position-independent exp/log/pow/cbrt/erfc (`rdb_sm_*`): the EPBL energetics must not
   ! depend on a column's place in a vectorised loop, or a decomposed run rounds it differently
   ! from one rank.  Constants once here, bodies in `contains`.
#include "rdb_safe_math_consts.inc"

   type :: ocean_epbl_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.

      ! ---- Scheme selection + master switch ----
      logical :: enable = .false.
         !! Master switch.  Default off.  Requires `vmix%use_closure`; disables the KPP overlay
         !! (configure logs the override).
      integer :: mstar_scheme = EPBL_MSTAR_OM4
      integer :: vstar_scheme = EPBL_VSTAR_CUBE_ROOT
      integer :: combine_mode = EPBL_COMBINE_ADD

      ! ---- mstar knobs ----
      real(wp) :: mstar_const = 1.2_wp
         !! Constant-scheme mstar (MOM6 MSTAR).
      real(wp) :: mstar_cap = -1.0_wp
         !! Cap on mstar for the OM4/RH18 schemes; off when < 0.
      real(wp) :: mstar_coef1 = 0.3_wp
         !! OM4 stabilizing-balance coefficient (MOM6 MSTAR2_COEF1).
      real(wp) :: c_ek = 0.085_wp
         !! OM4 Ekman-limit coefficient (MOM6 MSTAR2_COEF2).
      real(wp) :: mstar_conv_adj = 0.0_wp
         !! Reduce mechanical mstar when convection dominates, in
         !! [0,1]; 0 = off (MOM6 MSTAR_CONV_ADJ).
      real(wp) :: rh18_cn1 = 0.275_wp
      real(wp) :: rh18_cn2 = 8.0_wp
      real(wp) :: rh18_cn3 = -5.0_wp
      real(wp) :: rh18_cs1 = 0.2_wp
      real(wp) :: rh18_cs2 = 0.4_wp
         !! RH18 mstar fit coefficients (paper values).

      ! ---- Energetics knobs ----
      real(wp) :: nstar = 0.2_wp
         !! Fraction of convectively released PE that becomes
         !! entrainment-driving TKE (MOM6 NSTAR).
      real(wp) :: rivermix_depth = 0.0_wp
         !! River-mixing depth D (m; `[ocean.epbl] rivermix_depth`, MOM6 `RIVERMIX_DEPTH` with
         !! `DO_RIVERMIX`).  `0` (default) = off, bit-identical.  `> 0` adds
         !! `epbl_rivermix_energy` to the surface forcing energy `ctke_sfc` where runoff enters.
      real(wp) :: tke_decay = 2.5_wp
         !! Ratio of the natural Ekman depth to the mechanical-TKE
         !! decay scale (MOM6 TKE_DECAY).
      real(wp) :: wstar_ustar_coef = 1.0_wp
         !! Weight of the convective reservoir in the velocity scale.
      real(wp) :: vstar_scale_fac = 1.0_wp
         !! Overall vstar multiplier (∝ diffusivity).
      real(wp) :: vstar_surf_fac = 1.2_wp
         !! RH18 vstar scheme: mechanical surface vstar ∝ u* factor.
      real(wp) :: von_karman = 0.41_wp
         !! kappa in Kd = vstar * kappa * mixing_length.
      real(wp) :: ekman_scale_coef = 1.0_wp
         !! Rotational inhibition of the mixing length.
      real(wp) :: min_mix_len = 0.0_wp
         !! Mixing-length floor (m).
      real(wp) :: mixlen_exponent = 2.0_wp
         !! Shape-function exponent (2 = KPP-like; fast path).
      real(wp) :: translay_scale = 0.1_wp
         !! Transition-layer floor of the shape function; must be in
         !! [0,1) when `mld_iteration` is on.

      ! ---- MLD iteration knobs ----
      logical :: mld_iteration = .true.
         !! Iterate the boundary-layer depth to self-consistency with
         !! the mixing-length shape function (MOM6 USE_MLD_ITERATION).
      real(wp) :: mld_tol = 1.0_wp
         !! Convergence tolerance on the MLD root-find (m).
      integer :: mld_max_its = 20
      logical :: mld_bisection = .false.
         !! Plain bisection instead of false-position.
      logical :: mld_use_prev_guess = .false.
         !! Seed the iteration from the previous step's MLD (faster,
         !! ~1-3 iterations; off = always start at half depth).

      ! ---- Environment ----
      real(wp) :: rho0 = 1035.0_wp
         !! Boussinesq reference density (kg/m^3).
      real(wp) :: omega = 7.2921e-5_wp
         !! Earth rotation rate (1/s), for the omega_frac blend.
      real(wp) :: omega_frac = 0.0_wp
         !! Blend |f| with 2*Omega: absf = sqrt((1-of) f^2 + of 4 Om^2).
      real(wp) :: ustar_min = 1.0e-8_wp
         !! Floor on u* (deliberate rdb floor — pure denominator
         !! guard in the TKE decay scale; MOM6 derives ~1e-10).
      real(wp) :: prandtl = 1.0_wp
         !! Kv = prandtl * Kd into the momentum solve.
      logical :: in_eos = .false.
         !! `[ocean.psurf] in_eos`: start the column pressure stack at `multilayer_state_t%p_top`
         !! (ice-shelf load + surface pressure, Pa) instead of 0 Pa. The stack feeds BOTH the
         !! in-situ EOS pressure and the PE weight `dpe_* = dmass*p_mid*dsv_*`; they must match.
         !! Host scalar set by `configure_ocean_epbl`, passed BY VALUE into the column kernel.
         !! `.false.` (default): start at 0 Pa. The gate, not `p_top`, keeps existing cavity
         !! + EPBL runs bit-identical.
      logical :: tke_diags = .false.
         !! Compute + store the per-column TKE budget terms (W/m^2).  The column ledger closes to
         !! round-off; `test_ocean_epbl` asserts it.

      ! ---- Langmuir turbulence (LF17 wind-only path) ----
      ! One scalar La per column per MLD iteration, computed from u* and the current MLD guess
      ! (Li & Fox-Kemper 2017 statistical waves; no wave model, no Stokes arrays).  The
      ! enhancement applies to mstar only (Reichl & Li 2019).  The LF17 branch uses NEITHER
      ! MOM6's MIN_LANGMUIR nor LA_DEPTH_MIN floors; those belong to the profile-averaging wave
      ! paths only.
      logical :: use_lt = .false.
         !! Master Langmuir switch (default off — bit-identity).
      integer :: lt_scheme = EPBL_LT_RESCALE
         !! Enhancement form: rescale (multiplicative) or additive.
      real(wp) :: lt_enhance_coef = 0.447_wp
         !! Enhancement coefficient (MOM6 LT_ENHANCE_COEF).
      real(wp) :: lt_enhance_exp = -1.33_wp
         !! La exponent (MOM6 LT_ENHANCE_EXP).
      real(wp) :: lt_max_enhance = 5.0_wp
         !! Cap on the multiplicative enhancement factor.
      real(wp) :: la_frac_hbl = 0.04_wp
         !! Stokes surface-layer-average depth as a fraction of the
         !! BLD (MOM6 LA_DEPTH_RATIO).
      real(wp) :: lt_lac1 = -0.87_wp
      real(wp) :: lt_lac2 = 0.0_wp
      real(wp) :: lt_lac3 = 0.0_wp
      real(wp) :: lt_lac4 = 0.95_wp
      real(wp) :: lt_lac5 = 0.95_wp
         !! Stability-modified Langmuir number coefficients (MOM6
         !! LT_MOD_LAC1..5: MLD/Ekman, MLD/Obukhov stable, unstable,
         !! Ekman/Obukhov stable, unstable).  All-zero => La_mod = La.

      ! ---- EOS hookup (shared handle from the eos slot) ----
      ! The energy weights use the SAME EOS the dyn-core runs: a value copy of the flat-POD
      ! `eos_t` (no allocatable) set once at configure from `ocean_state%eos`, mapped onto the
      ! device with the parent `this`, read from registers by the per-column
      ! `eos_specvol_derivs(this%eos, ...)` call.
      type(eos_t) :: eos

      ! ---- Persistent fields ----
      real(wp), allocatable :: f_centre(:, :)
         !! |f| at cell centres (1/s); filled by `set_f_centre`.
      real(wp), allocatable :: mld(:, :)
         !! Converged active-mixing-layer depth (m) from the last call: the next step's first
         !! guess (when `mld_use_prev_guess`) and the primary diagnostic.
      real(wp), allocatable :: b0(:, :)
         !! Surface buoyancy flux (m^2/s^3, > 0 stabilizing) from the last solve: the same
         !! `B0 = g·rho0·(dSV/dT·q_T + dSV/dS·q_S)` the mstar scaling uses, persisted so the
         !! Bodner (2023) MLE restratification can form its convective velocity scale
         !! `w*^3 = max(0,-b0)·mld`.  Zero until the first EPBL step.  Restart-carried (`epbl_b0`).
      real(wp), allocatable :: kd_int(:, :, :)
         !! EPBL diapycnal diffusivity at interfaces (m^2/s),
         !! (nx, ny, nz+1); zero at bed (k=1) and surface (k=nz+1).
      real(wp), allocatable :: mstar_used(:, :), mstar_lt(:, :)
         !! `mstar` of the last mixed-layer iteration, and the part of it the Langmuir enhancement added.
      real(wp), allocatable :: la(:, :)
         !! Turbulent Langmuir number from the last call (diagnostic;
         !! 0 where `use_lt` is off or the column is dry).

      ! ---- Per-step TKE budget diagnostics (W/m^2) ----
      ! Overwritten each `epbl_compute` (final MLD iteration).  The ledger: wind + conv +
      ! forcing - mixing - mech_decay - conv_decay = 0 exactly (forcing <= 0, all others >= 0).
      real(wp), allocatable :: tke_wind(:, :)
      real(wp), allocatable :: tke_conv(:, :)
      real(wp), allocatable :: tke_forcing(:, :)
      real(wp), allocatable :: tke_mixing(:, :)
      real(wp), allocatable :: tke_mech_decay(:, :)
      real(wp), allocatable :: tke_conv_decay(:, :)

      ! ---- Iteration-invariant column workspaces ----
      ! Filled once per call by the column prep sweep; read by every MLD iteration.  All
      ! (nx, ny, nz).  Everything else the sweep needs is carried as scalars: no per-column work
      ! arrays, no per-thread column locals.
      type(scratch_3d_buffer_t) :: t0
         !! Pre-mixing layer temperature (degC).
      type(scratch_3d_buffer_t) :: s0
         !! Pre-mixing layer salinity (PSU).
      type(scratch_3d_buffer_t) :: dpe_t
         !! d(column PE)/d(T_k): rho0*h_k * p_mid * dSV_dT (J/m^2/degC).
      type(scratch_3d_buffer_t) :: dpe_s
         !! d(column PE)/d(S_k) (J/m^2/PSU).
      type(scratch_3d_buffer_t) :: dcolht_t
         !! d(column height)/d(T_k): rho0*h_k * dSV_dT (m/degC) —
         !! steric sensitivity for the gravity-wave radiation term.
      type(scratch_3d_buffer_t) :: dcolht_s
         !! d(column height)/d(S_k) (m/PSU).
      type(scratch_3d_buffer_t) :: ctke_sw
         !! Per-layer TKE cost (J/m^2, <= 0 for solar heating) of homogenising the penetrating
         !! shortwave absorbed IN that layer.  Filled once per call by the prep sweep from the
         !! shared two-band transmission + the in-layer PE-cost shape `Phi(h/zeta)`; the surface
         !! layer's share folds into `ctke_sfc`, the sub-surface layers drain the sweep's TKE
         !! reservoirs.  Zero (never filled) unless `epbl_sw_ctke .and. sf%has_sw`.  Same shape /
         !! lifetime / device contract as `dcolht_s`.
      logical :: epbl_sw_ctke = .true.
         !! Charge the EPBL TKE ledger for penetrating shortwave (`[ocean.thermo]
         !! epbl_sw_ctke`).  Default `.true.`; inert at `sw_pen_frac = 0` (`sf%has_sw = .false.`).
   contains
      procedure, non_overridable :: init => ocean_epbl_init
      procedure, non_overridable :: destroy => ocean_epbl_destroy
      procedure, non_overridable :: enter_data => ocean_epbl_enter_data
      procedure, non_overridable :: exit_data => ocean_epbl_exit_data
      procedure, non_overridable :: set_f_centre => ocean_epbl_set_f_centre
      procedure, non_overridable :: bytes => ocean_epbl_bytes
   end type ocean_epbl_t

contains

#include "rdb_vanished_layer.inc"
#include "rdb_safe_math_core.inc"
#include "rdb_safe_math_pow.inc"
#include "rdb_safe_math_erfc.inc"

   ! =================================================================
   ! Lifecycle
   ! =================================================================

   subroutine ocean_epbl_init(this, grid, nz_ml)
      !! Allocate the persistent fields + column workspaces.  Always allocates (configure runs
      !! after init, so `enable` is not yet known); the off-cost is the 7-field footprint the
      !! vmix slot already pays.
      class(ocean_epbl_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = 1
      if (present(nz_ml)) nz = nz_ml

      allocate (this%f_centre(nx, ny), source=0.0_wp)
      allocate (this%mld(nx, ny), source=0.0_wp)
      allocate (this%b0(nx, ny), source=0.0_wp)
      allocate (this%kd_int(nx, ny, nz + 1), source=0.0_wp)
      allocate (this%la(nx, ny), source=0.0_wp)
      allocate (this%mstar_used(nx, ny), this%mstar_lt(nx, ny), source=0.0_wp)
      allocate (this%tke_wind(nx, ny), source=0.0_wp)
      allocate (this%tke_conv(nx, ny), source=0.0_wp)
      allocate (this%tke_forcing(nx, ny), source=0.0_wp)
      allocate (this%tke_mixing(nx, ny), source=0.0_wp)
      allocate (this%tke_mech_decay(nx, ny), source=0.0_wp)
      allocate (this%tke_conv_decay(nx, ny), source=0.0_wp)
      call this%t0%init(nx, ny, nz, "epbl_t0")
      call this%s0%init(nx, ny, nz, "epbl_s0")
      call this%dpe_t%init(nx, ny, nz, "epbl_dpe_t")
      call this%dpe_s%init(nx, ny, nz, "epbl_dpe_s")
      call this%dcolht_t%init(nx, ny, nz, "epbl_dcolht_t")
      call this%dcolht_s%init(nx, ny, nz, "epbl_dcolht_s")
      call this%ctke_sw%init(nx, ny, nz, "epbl_ctke_sw")

      this%is_init = .true.
   end subroutine ocean_epbl_init

   subroutine ocean_epbl_destroy(this)
      class(ocean_epbl_t), intent(inout) :: this
      this%is_init = .false.
      if (allocated(this%f_centre)) deallocate (this%f_centre)
      if (allocated(this%mld)) deallocate (this%mld)
      if (allocated(this%b0)) deallocate (this%b0)
      if (allocated(this%kd_int)) deallocate (this%kd_int)
      if (allocated(this%la)) deallocate (this%la)
      if (allocated(this%mstar_used)) deallocate (this%mstar_used)
      if (allocated(this%mstar_lt)) deallocate (this%mstar_lt)
      if (allocated(this%tke_wind)) deallocate (this%tke_wind)
      if (allocated(this%tke_conv)) deallocate (this%tke_conv)
      if (allocated(this%tke_forcing)) deallocate (this%tke_forcing)
      if (allocated(this%tke_mixing)) deallocate (this%tke_mixing)
      if (allocated(this%tke_mech_decay)) deallocate (this%tke_mech_decay)
      if (allocated(this%tke_conv_decay)) deallocate (this%tke_conv_decay)
      call this%t0%destroy()
      call this%s0%destroy()
      call this%dpe_t%destroy()
      call this%dpe_s%destroy()
      call this%dcolht_t%destroy()
      call this%dcolht_s%destroy()
      call this%ctke_sw%destroy()
   end subroutine ocean_epbl_destroy

   subroutine ocean_epbl_enter_data(this)
      class(ocean_epbl_t), intent(inout) :: this
      select type (this)
      type is (ocean_epbl_t)
         call ocean_epbl_enter_data_impl(this)
      end select
   end subroutine ocean_epbl_enter_data

   subroutine ocean_epbl_enter_data_impl(this)
      type(ocean_epbl_t), intent(inout) :: this
      if (allocated(this%f_centre)) then
         !$acc enter data copyin(this%f_centre)
      end if
      if (allocated(this%mld)) then
         !$acc enter data copyin(this%mld)
      end if
      if (allocated(this%b0)) then
         !$acc enter data copyin(this%b0)
      end if
      if (allocated(this%kd_int)) then
         !$acc enter data copyin(this%kd_int)
      end if
      if (allocated(this%la)) then
         !$acc enter data copyin(this%la, this%mstar_used, this%mstar_lt)
      end if
      if (allocated(this%tke_wind)) then
         !$acc enter data copyin(this%tke_wind)
      end if
      if (allocated(this%tke_conv)) then
         !$acc enter data copyin(this%tke_conv)
      end if
      if (allocated(this%tke_forcing)) then
         !$acc enter data copyin(this%tke_forcing)
      end if
      if (allocated(this%tke_mixing)) then
         !$acc enter data copyin(this%tke_mixing)
      end if
      if (allocated(this%tke_mech_decay)) then
         !$acc enter data copyin(this%tke_mech_decay)
      end if
      if (allocated(this%tke_conv_decay)) then
         !$acc enter data copyin(this%tke_conv_decay)
      end if
      call scratch_3d_buffer_enter_data_impl(this%t0)
      call scratch_3d_buffer_enter_data_impl(this%s0)
      call scratch_3d_buffer_enter_data_impl(this%dpe_t)
      call scratch_3d_buffer_enter_data_impl(this%dpe_s)
      call scratch_3d_buffer_enter_data_impl(this%dcolht_t)
      call scratch_3d_buffer_enter_data_impl(this%dcolht_s)
      call scratch_3d_buffer_enter_data_impl(this%ctke_sw)
   end subroutine ocean_epbl_enter_data_impl

   subroutine ocean_epbl_exit_data(this)
      class(ocean_epbl_t), intent(inout) :: this
      select type (this)
      type is (ocean_epbl_t)
         call ocean_epbl_exit_data_impl(this)
      end select
   end subroutine ocean_epbl_exit_data

   subroutine ocean_epbl_exit_data_impl(this)
      type(ocean_epbl_t), intent(inout) :: this
      call scratch_3d_buffer_exit_data_impl(this%ctke_sw)
      call scratch_3d_buffer_exit_data_impl(this%dcolht_s)
      call scratch_3d_buffer_exit_data_impl(this%dcolht_t)
      call scratch_3d_buffer_exit_data_impl(this%dpe_s)
      call scratch_3d_buffer_exit_data_impl(this%dpe_t)
      call scratch_3d_buffer_exit_data_impl(this%s0)
      call scratch_3d_buffer_exit_data_impl(this%t0)
      if (allocated(this%tke_conv_decay)) then
         !$acc exit data delete(this%tke_conv_decay)
      end if
      if (allocated(this%tke_mech_decay)) then
         !$acc exit data delete(this%tke_mech_decay)
      end if
      if (allocated(this%tke_mixing)) then
         !$acc exit data delete(this%tke_mixing)
      end if
      if (allocated(this%tke_forcing)) then
         !$acc exit data delete(this%tke_forcing)
      end if
      if (allocated(this%tke_conv)) then
         !$acc exit data delete(this%tke_conv)
      end if
      if (allocated(this%tke_wind)) then
         !$acc exit data delete(this%tke_wind)
      end if
      if (allocated(this%la)) then
         !$acc exit data delete(this%la, this%mstar_used, this%mstar_lt)
      end if
      if (allocated(this%kd_int)) then
         !$acc exit data delete(this%kd_int)
      end if
      if (allocated(this%mld)) then
         !$acc exit data delete(this%mld)
      end if
      if (allocated(this%b0)) then
         !$acc exit data delete(this%b0)
      end if
      if (allocated(this%f_centre)) then
         !$acc exit data delete(this%f_centre)
      end if
   end subroutine ocean_epbl_exit_data_impl

   subroutine ocean_epbl_set_f_centre(this, grid, f_0, beta, y_ref)
      !! Fill `f_centre` with the beta-plane Coriolis magnitude at cell centres,
      !! |f_0 + beta*(y - y_ref)|.  Mirror of `coriolis_adv_set_beta_plane` (which fills
      !! corners).  Call after `init`, before `enter_data`.
      class(ocean_epbl_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: f_0, beta, y_ref
      integer :: i, j, ng
      real(wp) :: y

      ng = grid%nghost
      do j = 1, size(this%f_centre, 2)
         y = (real(j + grid%j_offset_global - ng, wp) - 0.5_wp)*grid%dy
         do i = 1, size(this%f_centre, 1)
            this%f_centre(i, j) = abs(f_0 + beta*(y - y_ref))
         end do
      end do
   end subroutine ocean_epbl_set_f_centre

   ! =================================================================
   ! Parsers (host-side, configure time)
   ! =================================================================

   pure function parse_epbl_mstar_scheme(name) result(tag)
      character(len=*), intent(in) :: name
      integer :: tag
      select case (trim(name))
      case ("constant")
         tag = EPBL_MSTAR_CONSTANT
      case ("om4", "OM4")
         tag = EPBL_MSTAR_OM4
      case ("rh18", "RH18", "reichl_h18")
         tag = EPBL_MSTAR_RH18
      case default
         tag = -1
      end select
   end function parse_epbl_mstar_scheme

   pure function parse_epbl_vstar_scheme(name) result(tag)
      character(len=*), intent(in) :: name
      integer :: tag
      select case (trim(name))
      case ("cube_root", "cube_root_tke")
         tag = EPBL_VSTAR_CUBE_ROOT
      case ("rh18", "RH18", "reichl_h18")
         tag = EPBL_VSTAR_RH18
      case default
         tag = -1
      end select
   end function parse_epbl_vstar_scheme

   pure function parse_epbl_combine(name) result(tag)
      character(len=*), intent(in) :: name
      integer :: tag
      select case (trim(name))
      case ("add", "additive")
         tag = EPBL_COMBINE_ADD
      case ("max")
         tag = EPBL_COMBINE_MAX
      case ("max_shear")
         tag = EPBL_COMBINE_MAX_SHEAR
      case default
         tag = -1
      end select
   end function parse_epbl_combine

   pure function parse_epbl_lt_scheme(name) result(tag)
      character(len=*), intent(in) :: name
      integer :: tag
      select case (trim(name))
      case ("rescale")
         tag = EPBL_LT_RESCALE
      case ("additive", "add")
         tag = EPBL_LT_ADDITIVE
      case default
         tag = -1
      end select
   end function parse_epbl_lt_scheme

   ! =================================================================
   ! Pure helpers (device-callable; unit-tested directly)
   ! =================================================================

   pure function epbl_rivermix_energy(depth, dsv_ds, s_sfc, rho0, runoff, dt) result(e_river)
       !! River-mixing energy (J/m^2) for one thermo step:
       !!     E_river = max(0, 0.5 * D * g * beta_S * S_sfc * R * dt),
       !!     beta_S  = -rho0 * dSV/dS      (haline contraction, 1/psu)
       !!
       !! External energy source for unresolved estuarine mixing: the PE of mixing fresh
       !! runoff (mass flux `R`, kg m-2 s-1, salinity 0) over depth `D` at salinity `S_sfc`.
       !! Same sign convention as `ctke_sfc` (`> 0` releases PE): weighted by `nstar`, feeds
       !! the convective velocity scale. `dsv_ds` is the surface-layer derivative of the skin term.
      real(wp), intent(in) :: depth
         !! `rivermix_depth` (m).
      real(wp), intent(in) :: dsv_ds
         !! dSV/dS at the surface layer (m3 kg-1 psu-1, negative).
      real(wp), intent(in) :: s_sfc
         !! Surface-layer salinity (psu).
      real(wp), intent(in) :: rho0
         !! Reference density (kg m-3).
      real(wp), intent(in) :: runoff
         !! Total (liquid + frozen) runoff mass flux (kg m-2 s-1).
      real(wp), intent(in) :: dt
         !! Thermo step (s).
      real(wp) :: e_river
      !$acc routine seq
      e_river = max(0.0_wp, -0.5_wp*depth*GRAVITY*rho0*dsv_ds*s_sfc*runoff*dt)
   end function epbl_rivermix_energy

   pure subroutine epbl_find_mstar(scheme, mstar_const, mstar_cap, &
                                   mstar_coef1, c_ek, mstar_conv_adj, &
                                   cn1, cn2, cn3, cs1, cs2, &
                                   b0, ustar, bld, absf, mstar)
      !! mstar = (mechanical TKE available for entrainment) / u*^3.
      !! Schemes: constant; OM4 Ekman/Obukhov balance; RH18 fits.
      !! All followed by the optional convective reduction
      !! (mstar_conv_adj in [0,1]; the u*=0 corner multiplies by
      !! (1 - adj), matching the reference behaviour).
      !$acc routine seq
      integer, intent(in) :: scheme
      real(wp), intent(in) :: mstar_const, mstar_cap
      real(wp), intent(in) :: mstar_coef1, c_ek, mstar_conv_adj
      real(wp), intent(in) :: cn1, cn2, cn3, cs1, cs2
      real(wp), intent(in) :: b0
         !! Surface buoyancy flux (m^2/s^3); > 0 stabilizing.
      real(wp), intent(in) :: ustar
         !! Surface friction velocity (m/s), already floored.
      real(wp), intent(in) :: bld
         !! Boundary-layer depth guess (m).
      real(wp), intent(in) :: absf
         !! |Coriolis| (1/s), possibly omega-blended.
      real(wp), intent(out) :: mstar

      real(wp) :: mstar_n, mstar_s, msn_term, absf_floor
      real(wp) :: mscr_t1, mscr_t2

      absf_floor = max(absf, 1.0e-20_wp)
      select case (scheme)
      case (EPBL_MSTAR_OM4)
         mstar_s = mstar_coef1*sqrt(max(0.0_wp, b0)/(ustar*ustar*absf_floor))
         mstar_n = 0.0_wp
         if (ustar > absf_floor*bld) then
            mstar_n = c_ek*rdb_sm_log(ustar/(absf_floor*max(bld, 1.0e-10_wp)))
         end if
         mstar = max(mstar_s, min(1.25_wp, mstar_n))
         if (mstar_cap > 0.0_wp) mstar = min(mstar_cap, mstar)
      case (EPBL_MSTAR_RH18)
         msn_term = cn2*rdb_sm_exp(cn3*bld*absf/ustar)
         mstar_n = cn1*msn_term/(1.0_wp + msn_term)
         mstar_s = cs1*rdb_sm_pow(max(0.0_wp, b0)**2*bld/(ustar**5*absf_floor), cs2)
         mstar = mstar_n + mstar_s
         if (mstar_cap > 0.0_wp) mstar = min(mstar_cap, mstar)
      case default  ! EPBL_MSTAR_CONSTANT
         mstar = mstar_const
      end select

      ! Convective reduction (no-op at the default adj = 0).
      if (mstar_conv_adj > 0.0_wp) then
         mscr_t1 = -bld*min(0.0_wp, b0)
         mscr_t2 = 2.0_wp*mstar*ustar**3
         if (mscr_t2 > 0.0_wp) then
            mstar = mstar*((1.0_wp - mstar_conv_adj)*mscr_t1 + mscr_t2)/ &
                    (mscr_t1 + mscr_t2)
         else
            mstar = mstar*(1.0_wp - mstar_conv_adj)
         end if
      end if
   end subroutine epbl_find_mstar

   pure function epbl_mixlen_shape(z_depth, mld_guess, translay_scale, &
                                   mixlen_exponent, shaped) result(shape_val)
      !! Mixing-length shape factor in [translay_scale, 1]: 1 at the
      !! surface, decaying to the transition-layer floor at the MLD.
      !! `shaped = .false.` (no MLD iteration) returns 1.
      !$acc routine seq
      real(wp), intent(in) :: z_depth
         !! Unconditional interface depth below the surface (m).
      real(wp), intent(in) :: mld_guess, translay_scale, mixlen_exponent
      logical, intent(in) :: shaped
      real(wp) :: shape_val
      real(wp) :: fr

      if ((.not. shaped) .or. translay_scale >= 1.0_wp .or. &
          translay_scale < 0.0_wp .or. mld_guess <= 0.0_wp) then
         shape_val = 1.0_wp
      else
         fr = max(0.0_wp, (mld_guess - z_depth)/mld_guess)
         if (mixlen_exponent == 2.0_wp) then
            shape_val = translay_scale + (1.0_wp - translay_scale)*fr*fr
         else
            shape_val = translay_scale + (1.0_wp - translay_scale)*rdb_sm_pow(fr, mixlen_exponent)
         end if
      end if
   end function epbl_mixlen_shape

   pure subroutine epbl_lf17_wave_state(ustar_w, rho_ocn, u10, ustokes, kphil)
      !! LF17 statistical wave state from the water-side friction
      !! velocity alone: COARE 3.5 fixed-point inversion u* -> U10
      !! (Edson et al. 2013), then the Pierson-Moskowitz-based
      !! surface Stokes drift and Phillips peak wavenumber (Li &
      !! Fox-Kemper 2017; Breivik et al. 2016).  BLD-independent —
      !! call once per column, outside the MLD iteration.
      !$acc routine seq
      real(wp), intent(in) :: ustar_w
         !! Water-side u* (m/s), > 0 (caller floors it).
      real(wp), intent(in) :: rho_ocn
         !! Seawater reference density (kg/m^3).
      real(wp), intent(out) :: u10
         !! 10-m wind speed (m/s).
      real(wp), intent(out) :: ustokes
         !! Surface Stokes drift (m/s).
      real(wp), intent(out) :: kphil
         !! Phillips-spectrum peak wavenumber (1/m).

      real(wp) :: ustar_air, z0_smooth, z0w, alpha_ch, u10_new
      real(wp) :: hm0, f_mean, vstokes
      integer :: itt
      logical :: converged

      ustar_air = ustar_w*sqrt(rho_ocn/LT_RHO_AIR)
      z0_smooth = 0.11_wp*LT_NU_AIR/ustar_air
      u10 = ustar_air*sqrt(1000.0_wp)
      converged = .false.
      do itt = 1, 20
         alpha_ch = min(LT_CHARNOCK_MIN, LT_CHARNOCK_SLOPE*u10 + LT_CHARNOCK_ICPT)
         ! alpha can go negative below U10 ~ 3 m/s; clamp z0 positive
         ! before the log.
         z0w = max(z0_smooth + alpha_ch*ustar_air**2/GRAVITY, 1.0e-10_wp)
         u10_new = ustar_air*rdb_sm_log(10.0_wp/z0w)/LT_VONKAR_WAVES
         if (abs(u10_new - u10) <= 1.0e-3_wp*u10) then
            u10 = u10_new
            converged = .true.
            exit
         end if
         u10 = u10_new
      end do
      if (.not. converged) u10 = 25.82_wp*ustar_air

      ustokes = LT_US_TO_U10*u10
      hm0 = LT_SWH_FROM_U10SQ*u10*u10
      f_mean = LT_FM_INTO_FP*0.877_wp*GRAVITY/ &
               (2.0_wp*LT_PI*LT_U19P5_TO_U10*u10)
      vstokes = 0.125_wp*LT_PI*LT_R_LOSS*f_mean*hm0*hm0
      kphil = 0.176_wp*ustokes/max(vstokes, 1.0e-30_wp)
   end subroutine epbl_lf17_wave_state

   pure function epbl_lf17_la(ustar_w, zsl, ustokes, kphil) result(la)
      !! Turbulent Langmuir number La = sqrt(u*/u_s_SL): the Stokes
      !! drift averaged over the surface layer of thickness `zsl`
      !! under the Phillips spectrum, in the singularity-safe form
      !! (Breivik et al. 2016 with Webb & Fox-Kemper 2015 directional
      !! spreading).  No MIN_LANGMUIR / LA_DEPTH_MIN floors — those
      !! belong to MOM6's profile-averaging wave paths, not LF17.
      !$acc routine seq
      real(wp), intent(in) :: ustar_w
         !! Water-side u* (m/s).
      real(wp), intent(in) :: zsl
         !! Surface-layer average depth (m) = la_frac_hbl * BLD.
      real(wp), intent(in) :: ustokes, kphil
         !! From `epbl_lf17_wave_state`.
      real(wp) :: la

      real(wp) :: xkz, root2kz, r1, r3, r5, ustokes_sl, ec1, ec2

      xkz = kphil*zsl
      root2kz = sqrt(2.0_wp*xkz)
      r1 = (0.302_wp - 1.68_wp*xkz)*one_m_exp_x(2.0_wp*xkz)
      r3 = (0.1264_wp + 0.64_wp*xkz)*one_m_exp_x(5.12_wp*xkz)
      if (root2kz > 1.0e-3_wp) then
         ! erfc(root2kz) and erfc(1.6 root2kz) each appear twice: evaluate once.
         ec1 = rdb_sm_erfc(root2kz)
         ec2 = rdb_sm_erfc(1.6_wp*root2kz)
         r5 = sqrt(LT_PI)*(root2kz*(-0.84_wp*ec1 + 0.2_wp*ec2) + &
                           0.1182_wp*(ec2 - ec1)/root2kz)
      else
         r5 = -0.64_wp*sqrt(LT_PI)*root2kz + &
              (-0.14184_wp + 1.0839648_wp*root2kz*root2kz)
      end if
      ! Floor is a pure numerical guard (UStokes_sl -> 0+ for very
      ! deep surface layers); La then goes huge and the enhancement
      ! vanishes, which is the correct limit.
      ustokes_sl = max(ustokes*(0.715_wp + r1 + r3 + r5), 1.0e-10_wp)
      la = sqrt(ustar_w/ustokes_sl)
   end function epbl_lf17_la

   pure function one_m_exp_x(x) result(f)
      !! (1 - exp(-x)) / x, Taylor-safe at small x.
      !$acc routine seq
      real(wp), intent(in) :: x
      real(wp) :: f
      if (x < 1.0e-4_wp) then
         f = 1.0_wp - x*(0.5_wp - x/6.0_wp)
      else
         f = (1.0_wp - rdb_sm_exp(-x))/x
      end if
   end function one_m_exp_x

   pure subroutine epbl_lt_enhance(scheme, coef, expo, max_enh, vonkar, &
                                   lac1, lac2, lac3, lac4, lac5, &
                                   la, b0, ustar, bld, absf, mstar)
      !! Apply the Langmuir enhancement to mstar (Reichl & Li 2019;
      !! Li et al. 2016 stability modification).  The modified
      !! Langmuir number folds the boundary-layer stability regime in
      !! via Ekman / Obukhov / MLD length-scale ratios, split by the
      !! sign of the surface buoyancy flux; all-zero lac coefficients
      !! give La_mod = La exactly.
      !$acc routine seq
      integer, intent(in) :: scheme
      real(wp), intent(in) :: coef, expo, max_enh, vonkar
      real(wp), intent(in) :: lac1, lac2, lac3, lac4, lac5
      real(wp), intent(in) :: la
         !! Raw turbulent Langmuir number (> 0).
      real(wp), intent(in) :: b0
         !! Surface buoyancy flux (m^2/s^3); > 0 stabilizing.
      real(wp), intent(in) :: ustar, bld, absf
      real(wp), intent(inout) :: mstar

      real(wp) :: mld_ek, ek_ob, mld_ob, la_mod, enh

      mld_ek = bld*absf/ustar
      ek_ob = abs(b0*vonkar)/(max(absf, 1.0e-20_wp)*ustar*ustar)
      mld_ob = abs(bld*b0*vonkar)/ustar**3
      if (b0 >= 0.0_wp) then
         la_mod = la*((1.0_wp + max(-0.5_wp, lac1*mld_ek)) + &
                      lac4*ek_ob + lac2*mld_ob)
      else
         la_mod = la*((1.0_wp + max(-0.5_wp, lac1*mld_ek)) + &
                      lac5*ek_ob + lac3*mld_ob)
      end if
      la_mod = max(la_mod, 1.0e-10_wp)

      if (scheme == EPBL_LT_ADDITIVE) then
         mstar = mstar + coef*rdb_sm_pow(la_mod, expo)
      else
         enh = min(max_enh, 1.0_wp + coef*rdb_sm_pow(la_mod, expo))
         mstar = mstar*enh
      end if
   end subroutine epbl_lt_enhance

   ! =================================================================
   ! Main compute
   ! =================================================================

   subroutine epbl_compute(grid, this, ms, ss, dt, sf)
      !! Run EPBL over the domain: fill `this%kd_int` (interface diffusivity) and `this%mld`.
      !! Call at thermo cadence with the thermo dt.  Outer shim: dereferences the
      !! tracer-registry `c` arrays + the 2D Q_heat/Q_salt forcing fields on the host
      !! (array-of-DT and allocatable indirection blocks NVHPC device codegen), then forwards
      !! to the column kernel, which reads q_T_kin(i,j) / q_S_kin(i,j) per column.
      !!
      !! `sf` (surface-flux slot) is REQUIRED: EPBL computes B_0 from the per-column kinematic
      !! fluxes.  `vmix_apply_in_stage` already errors when `sf` is absent and EPBL is active.
      type(hgrid_t), intent(in) :: grid
      type(ocean_epbl_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      type(ocean_surface_stress_t), intent(in) :: ss
      real(wp), intent(in) :: dt
      type(ocean_surface_flux_t), intent(in) :: sf

      integer :: nx, ny
      logical :: sw_ctke_active, river_active

      if (ms%idx_temperature <= 0 .or. ms%idx_salinity <= 0) return

      nx = grid%nx_total
      ny = grid%ny_total

      ! Kinematic scale factors (column-invariant multipliers):
      !   q_T_kin(i,j) = Q_heat(i,j) / (rho0 · cp)  [degC·m/s]
      !   q_S_kin(i,j) = Q_salt(i,j) / rho0           [PSU·m/s]
      ! The column kernel reads these at (i,j) so spatially-varying forcing is handled.
      !
      ! Penetrating-SW TKE ledger: active only when the ledger is enabled AND penetrating SW is
      ! on.  The irradiance source is selected HOST-SIDE (`sf%sw_from_qsw`); the
      ! conditionally-allocated `q_sw` is passed only on the guarded branch (validate_config
      ! forces enable_components when sw_source="q_sw").  When inactive the kernel never reads
      ! the source array, so `Q_heat` is passed on both branches.
      sw_ctke_active = this%epbl_sw_ctke .and. sf%has_sw
      ! River mixing reads the assembled, halo-exchanged `sf%runoff` (built by
      ! `ocean_data_forcing_apply`; `configure_ocean_epbl` refuses `rivermix_depth > 0` without
      ! a runoff source).  Off, the kernel is handed `Q_salt` in its place and never reads it.
      river_active = this%rivermix_depth > 0.0_wp
      if (river_active) then
         call epbl_compute_runoff(grid, this, ms, ss, dt, sf, sw_ctke_active, river_active, &
                                  sf%runoff, nx, ny)
      else
         call epbl_compute_runoff(grid, this, ms, ss, dt, sf, sw_ctke_active, river_active, &
                                  sf%Q_salt, nx, ny)
      end if
   end subroutine epbl_compute

   subroutine epbl_compute_runoff(grid, this, ms, ss, dt, sf, sw_ctke_active, river_active, &
                                  runoff, nx, ny)
      !! `epbl_compute`'s two kernel calls (shortwave-ledger source branch), with the runoff
      !! actual already chosen by the caller (`sf%runoff` when river mixing is on, else an
      !! unread placeholder).
      type(hgrid_t), intent(in) :: grid
      type(ocean_epbl_t), intent(inout) :: this
      type(multilayer_state_t), intent(in), target :: ms
      type(ocean_surface_stress_t), intent(in) :: ss
      real(wp), intent(in) :: dt
      type(ocean_surface_flux_t), intent(in) :: sf
      logical, intent(in) :: sw_ctke_active, river_active
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: runoff(nx, ny)
      real(wp), pointer, contiguous :: s_rho(:, :, :)

      call density_salinity(ms, s_rho)

      if (sw_ctke_active .and. sf%sw_from_qsw) then
         call epbl_column_kernel(grid, this, ms, &
                                 ms%tracers(ms%idx_temperature)%c, &
                                 s_rho, &
                                 ss, dt, &
                                 sf%Q_heat, 1.0_wp/(this%rho0*sf%cp), &
                                 sf%Q_salt, 1.0_wp/this%rho0, &
                                 sf%sw_net, sw_ctke_active, sf%sw_pen_frac, &
                                 sf%sw_band_ratio, sf%sw_zeta1, sf%sw_zeta2, &
                                 sf%sw_chl, sf%sw_nb, sf%sw_frac, sf%sw_kappa, &
                                 ms%wet_mask, this%in_eos, river_active, runoff)
      else
         call epbl_column_kernel(grid, this, ms, &
                                 ms%tracers(ms%idx_temperature)%c, &
                                 s_rho, &
                                 ss, dt, &
                                 sf%Q_heat, 1.0_wp/(this%rho0*sf%cp), &
                                 sf%Q_salt, 1.0_wp/this%rho0, &
                                 sf%Q_heat, sw_ctke_active, sf%sw_pen_frac, &
                                 sf%sw_band_ratio, sf%sw_zeta1, sf%sw_zeta2, &
                                 sf%sw_chl, sf%sw_nb, sf%sw_frac, sf%sw_kappa, &
                                 ms%wet_mask, this%in_eos, river_active, runoff)
      end if
   end subroutine epbl_compute_runoff

   pure subroutine epbl_column_kernel(grid, this, ms, hT, hS, ss, dt, &
                                      Q_heat_field, inv_rho0_cp, &
                                      Q_salt_field, inv_rho0, &
                                      sw_src_field, sw_ctke_active, sw_pen_frac, &
                                      sw_R, sw_zeta1, sw_zeta2, &
                                      sw_chl, sw_nb, sw_frac, sw_kappa, wet_mask_field, &
                                      p_top_in_eos, river_active, runoff_field)
      !! Per-column EPBL solve (`do concurrent (j, i)`, serial in k; sweep state in scalars).
      !! Kinematic surface fluxes: `q_t_kin = Q_heat_field(i,j) / (rho0 · cp)` [degC·m/s],
      !! `q_s_kin = Q_salt_field(i,j) / rho0` [PSU·m/s].
      !!
      !! Order: prep (T0, S0, PE/steric weights, downward); MLD root-find (mstar and the
      !! mixing-length shape depend on MLD); sweep over interfaces `Ki = k_sfc..2` downward
      !! (`k_sfc` = first live layer): decay mech TKE, rotation-reduce the convective reservoir,
      !! closed-form energy solve for the largest affordable `Kd`, tridiagonal forward elimination.
      type(hgrid_t), intent(in) :: grid
      type(ocean_epbl_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      ! assumed-shape-ok: tracer registry outer-shim — caller host-dereferences
      ! ms%tracers(idx)%c before passing; size varies per tracer slot
      ! (see CLAUDE.md "outer-shim + flat-impl" pattern); thermo cadence.
      real(wp), intent(in) :: hT(:, :, :)
         !! Temperature concentration (degC), host-dereferenced.
      real(wp), intent(in) :: hS(:, :, :)  ! assumed-shape-ok: tracer registry outer-shim; thermo cadence
         !! Salinity concentration (PSU), host-dereferenced.
      type(ocean_surface_stress_t), intent(in) :: ss
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: Q_heat_field(:, :)   ! assumed-shape-ok: outer-shim pass; thermo cadence
         !! 2D heat-flux field (W/m²), host-dereferenced from sf%Q_heat.
      real(wp), intent(in) :: inv_rho0_cp
         !! Precomputed 1/(rho0·cp) multiplier.
      real(wp), intent(in) :: Q_salt_field(:, :)   ! assumed-shape-ok: outer-shim pass; thermo cadence
         !! 2D salt-flux field (g salt/m²/s), host-dereferenced from sf%Q_salt.
      real(wp), intent(in) :: inv_rho0
         !! Precomputed 1/rho0 multiplier.
      real(wp), intent(in) :: sw_src_field(:, :)   ! assumed-shape-ok: outer-shim pass; thermo cadence
         !! 2D irradiance source (W/m², >= 0 on the q_sw path), host-selected from sf%Q_heat or
         !! sf%q_sw.  Read only when `sw_ctke_active`; otherwise `sf%Q_heat` is passed and ignored.
      logical, intent(in) :: sw_ctke_active
         !! Charge the TKE ledger for penetrating SW (host-side `epbl_sw_ctke .and.
         !! sf%has_sw`).  False: the surface energetics + sweep run the unmodified lines.
      real(wp), intent(in) :: sw_pen_frac, sw_R, sw_zeta1, sw_zeta2
         !! Two-band SW parameters (from sf), by value.
      logical, intent(in) :: sw_chl
         !! Chlorophyll N-band scheme gate (`sf%sw_chl`): the ledger then
         !! uses `sw_frac`/`sw_kappa` (Manizza et al. 2005) instead of the
         !! two-band parameters, exactly as the deposition kernel does.
      integer, intent(in) :: sw_nb
      real(wp), intent(in) :: sw_frac(:)   ! assumed-shape-ok: outer-shim pass; thermo cadence
      real(wp), intent(in) :: sw_kappa(:, :, :)   ! assumed-shape-ok: outer-shim pass; thermo cadence
      real(wp), intent(in) :: wet_mask_field(:, :)   ! assumed-shape-ok: outer-shim pass; thermo cadence
         !! Wet mask, mirroring the deposition kernel's I0 gate so the ledger and the tracer field
         !! account the same heat.
      logical, intent(in) :: p_top_in_eos
         !! Seed the column pressure stack at `ms%p_top(i,j)` rather than at 0 Pa
         !! (`[ocean.psurf] in_eos`), by value.
      logical, intent(in) :: river_active
         !! `rivermix_depth > 0`.
      real(wp), intent(in) :: runoff_field(:, :)   ! assumed-shape-ok: outer-shim pass; thermo cadence
         !! Total runoff mass flux (kg/m^2/s), `sf%runoff` (`lrunoff + frunoff`, seam ghosts
         !! exchanged); read only when `river_active`.

      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      call epbl_column_impl(nx, ny, nz, sw_nb, dt, inv_rho0_cp, inv_rho0, sw_ctke_active, sw_pen_frac, &
                            sw_R, sw_zeta1, sw_zeta2, sw_chl, p_top_in_eos, river_active, hT, hS, &
                            Q_heat_field, Q_salt_field, sw_src_field, sw_frac, sw_kappa, wet_mask_field, &
                            runoff_field, ms%h_layer, ms%p_top, this%t0%data, this%s0%data, &
                            this%dpe_t%data, this%dpe_s%data, this%dcolht_t%data, this%dcolht_s%data, &
                            this%ctke_sw%data, ms%k_bot, this%b0, ss%stress_mag, ss%stress_shelf, &
                            this%f_centre, ms%wet_mask, this%kd_int, this%mld, this%la, &
                            this%mstar_used, this%mstar_lt, this%tke_wind, &
                            this%tke_conv, this%tke_forcing, this%tke_mixing, this%tke_mech_decay, &
                            this%tke_conv_decay, this%rho0, this%eos, this%rivermix_depth, &
                            this%ustar_min, this%omega_frac, this%omega, this%tke_decay, this%use_lt, &
                            this%mld_use_prev_guess, this%mld_iteration, this%mld_max_its, &
                            this%mstar_scheme, this%mstar_const, this%mstar_cap, this%mstar_coef1, &
                            this%c_ek, this%mstar_conv_adj, this%rh18_cn1, this%rh18_cn2, this%rh18_cn3, &
                            this%rh18_cs1, this%rh18_cs2, this%la_frac_hbl, this%lt_scheme, &
                            this%lt_enhance_coef, this%lt_enhance_exp, this%lt_max_enhance, &
                            this%von_karman, this%lt_lac1, this%lt_lac2, this%lt_lac3, this%lt_lac4, &
                            this%lt_lac5, this%nstar, this%wstar_ustar_coef, this%translay_scale, &
                            this%mixlen_exponent, this%vstar_scheme, this%vstar_scale_fac, &
                            this%vstar_surf_fac, this%min_mix_len, this%ekman_scale_coef, this%mld_tol, &
                            this%mld_bisection, this%tke_diags)
   end subroutine epbl_column_kernel

   pure subroutine epbl_column_impl(nx, ny, nz, sw_nb, dt, inv_rho0_cp, inv_rho0, sw_ctke_active, &
                                    sw_pen_frac, sw_R, sw_zeta1, sw_zeta2, sw_chl, p_top_in_eos, &
                                    river_active, hT, hS, Q_heat_field, Q_salt_field, sw_src_field, &
                                    sw_frac, sw_kappa, wet_mask_field, runoff_field, h_layer, p_top, t0, &
                                    s0, dpe_t, dpe_s, dcolht_t, dcolht_s, ctke_sw, k_bot, b0_fld, &
                                    stress_mag, stress_shelf, f_centre, wet_mask, kd_int, mld, la, &
                                    mstar_used, mstar_lt, &
                                    tke_wind, tke_conv, tke_forcing, tke_mixing, tke_mech_decay, &
                                    tke_conv_decay, rho0, eos, rivermix_depth, ustar_min, omega_frac, &
                                    omega, tke_decay, use_lt, mld_use_prev_guess, mld_iteration, &
                                    mld_max_its, mstar_scheme, mstar_const, mstar_cap, mstar_coef1, &
                                    c_ek, mstar_conv_adj, rh18_cn1, rh18_cn2, rh18_cn3, rh18_cs1, &
                                    rh18_cs2, la_frac_hbl, lt_scheme, lt_enhance_coef, lt_enhance_exp, &
                                    lt_max_enhance, von_karman, lt_lac1, lt_lac2, lt_lac3, lt_lac4, &
                                    lt_lac5, nstar, wstar_ustar_coef, translay_scale, mixlen_exponent, &
                                    vstar_scheme, vstar_scale_fac, vstar_surf_fac, min_mix_len, &
                                    ekman_scale_coef, mld_tol, mld_bisection, tke_diags)
      !! Flat explicit-shape impl of `epbl_column_kernel` (ifx re-maps a parent object on every
      !! launch of a loop indexing its components).  `eos` is a flat POD, passed whole.
      integer, intent(in) :: nx
      integer, intent(in) :: ny
      integer, intent(in) :: nz
      integer, intent(in) :: sw_nb
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: inv_rho0_cp
      real(wp), intent(in) :: inv_rho0
      logical, intent(in) :: sw_ctke_active
      real(wp), intent(in) :: sw_pen_frac
      real(wp), intent(in) :: sw_R
      real(wp), intent(in) :: sw_zeta1
      real(wp), intent(in) :: sw_zeta2
      logical, intent(in) :: sw_chl
      logical, intent(in) :: p_top_in_eos
      logical, intent(in) :: river_active
      real(wp), intent(in) :: hT(nx, ny, nz)
      real(wp), intent(in) :: hS(nx, ny, nz)
      real(wp), intent(in) :: Q_heat_field(nx, ny)
      real(wp), intent(in) :: Q_salt_field(nx, ny)
      real(wp), intent(in) :: sw_src_field(nx, ny)
      real(wp), intent(in) :: sw_frac(sw_nb)
      real(wp), intent(in) :: sw_kappa(nx, ny, sw_nb)
      real(wp), intent(in) :: wet_mask_field(nx, ny)
      real(wp), intent(in) :: runoff_field(nx, ny)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: p_top(nx, ny)
      real(wp), intent(inout) :: t0(nx, ny, nz)
      real(wp), intent(inout) :: s0(nx, ny, nz)
      real(wp), intent(inout) :: dpe_t(nx, ny, nz)
      real(wp), intent(inout) :: dpe_s(nx, ny, nz)
      real(wp), intent(inout) :: dcolht_t(nx, ny, nz)
      real(wp), intent(inout) :: dcolht_s(nx, ny, nz)
      real(wp), intent(inout) :: ctke_sw(nx, ny, nz)
      integer, intent(in) :: k_bot(nx, ny)
      real(wp), intent(inout) :: b0_fld(nx, ny)
      real(wp), intent(in) :: stress_mag(nx, ny)
      real(wp), intent(in) :: stress_shelf(nx, ny)
      real(wp), intent(in) :: f_centre(nx, ny)
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(inout) :: kd_int(nx, ny, nz + 1)
      real(wp), intent(inout) :: mld(nx, ny)
      real(wp), intent(inout) :: la(nx, ny)
      real(wp), intent(inout) :: mstar_used(nx, ny), mstar_lt(nx, ny)
      real(wp), intent(inout) :: tke_wind(nx, ny)
      real(wp), intent(inout) :: tke_conv(nx, ny)
      real(wp), intent(inout) :: tke_forcing(nx, ny)
      real(wp), intent(inout) :: tke_mixing(nx, ny)
      real(wp), intent(inout) :: tke_mech_decay(nx, ny)
      real(wp), intent(inout) :: tke_conv_decay(nx, ny)
      real(wp), intent(in) :: rho0
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: rivermix_depth
      real(wp), intent(in) :: ustar_min
      real(wp), intent(in) :: omega_frac
      real(wp), intent(in) :: omega
      real(wp), intent(in) :: tke_decay
      logical, intent(in) :: use_lt
      logical, intent(in) :: mld_use_prev_guess
      logical, intent(in) :: mld_iteration
      integer, intent(in) :: mld_max_its
      integer, intent(in) :: mstar_scheme
      real(wp), intent(in) :: mstar_const
      real(wp), intent(in) :: mstar_cap
      real(wp), intent(in) :: mstar_coef1
      real(wp), intent(in) :: c_ek
      real(wp), intent(in) :: mstar_conv_adj
      real(wp), intent(in) :: rh18_cn1
      real(wp), intent(in) :: rh18_cn2
      real(wp), intent(in) :: rh18_cn3
      real(wp), intent(in) :: rh18_cs1
      real(wp), intent(in) :: rh18_cs2
      real(wp), intent(in) :: la_frac_hbl
      integer, intent(in) :: lt_scheme
      real(wp), intent(in) :: lt_enhance_coef
      real(wp), intent(in) :: lt_enhance_exp
      real(wp), intent(in) :: lt_max_enhance
      real(wp), intent(in) :: von_karman
      real(wp), intent(in) :: lt_lac1
      real(wp), intent(in) :: lt_lac2
      real(wp), intent(in) :: lt_lac3
      real(wp), intent(in) :: lt_lac4
      real(wp), intent(in) :: lt_lac5
      real(wp), intent(in) :: nstar
      real(wp), intent(in) :: wstar_ustar_coef
      real(wp), intent(in) :: translay_scale
      real(wp), intent(in) :: mixlen_exponent
      integer, intent(in) :: vstar_scheme
      real(wp), intent(in) :: vstar_scale_fac
      real(wp), intent(in) :: vstar_surf_fac
      real(wp), intent(in) :: min_mix_len
      real(wp), intent(in) :: ekman_scale_coef
      real(wp), intent(in) :: mld_tol
      logical, intent(in) :: mld_bisection
      logical, intent(in) :: tke_diags

      integer :: i, j
      integer :: k
      real(wp) :: q_t_kin, q_s_kin
      real(wp) :: hk, t0k, s0k, dmass, dpres, p_mid, pres
      real(wp) :: dsv_dt_k, dsv_ds_k, dsv_dt_sfc, dsv_ds_sfc, h_sum
      real(wp) :: ustar, absf, idecay, mech_in
      real(wp) :: b0, ctke_sfc
      integer :: obl_it, n_its
      real(wp) :: min_mld, max_mld, mld_guess, mld_found
      real(wp) :: dmld_min, dmld_max
      logical :: have_min, have_max
      real(wp) :: mstar_val, mstar_add, mech_tke, conv_perel, forcing_clip
      integer :: ki, ka, kb, k_sfc
      real(wp) :: htot, z_int, pres_int, mld_output
      logical :: sfc_connected, sfc_disconnect
      real(wp) :: hp_a, dpe_t_a, dpe_s_a, dch_t_a, dch_s_a
      real(wp) :: th_a, sh_a, te_lag, se_lag, kddt_prev, kddt_cur
      real(wp) :: exp_kh, nstar_fc, tot_tke, dt_h, tke_here, vstar
      real(wp) :: h_ka, h_kb, hb_hs, shape_fn, hbs, mixlen, kd_g0
      real(wp) :: hp_b, th_b, sh_b, hps, bdt1, dt_c, ds_c
      real(wp) :: pec_core, colht_core, dkddt, pe_max
      real(wp) :: kd_val, tke_used, frac_bl, pe_g0, dpe_conv
      real(wp) :: b1, c1, r_reduc, te_new, se_new, surf_scale
      real(wp) :: lt_u10, lt_ustokes, lt_kphil, la_val
      real(wp) :: d_wind, d_conv, d_forcing, d_mixing, d_mdecay, d_cdecay
      real(wp) :: i0_col, d_top_sw, d_bot_sw, heat_sw1, heat_sw2, q_nonpen_kin
      real(wp) :: ctke_sw_kb, r_sw, heat_nb, phi_sum, ea, eb
      real(wp) :: e1_top, e2_top, e1_bot, e2_bot
      integer :: nb_i

      do concurrent(j=1:ny, i=1:nx) &
         local(k, k_sfc, hk, t0k, s0k, dmass, dpres, p_mid, pres, &
               dsv_dt_k, dsv_ds_k, dsv_dt_sfc, dsv_ds_sfc, h_sum, &
               ustar, absf, idecay, mech_in, b0, ctke_sfc, &
               obl_it, n_its, min_mld, max_mld, mld_guess, mld_found, &
               dmld_min, dmld_max, have_min, have_max, &
               mstar_val, mstar_add, mech_tke, conv_perel, forcing_clip, &
               ki, ka, kb, htot, z_int, pres_int, mld_output, &
               sfc_connected, sfc_disconnect, &
               hp_a, dpe_t_a, dpe_s_a, dch_t_a, dch_s_a, &
               th_a, sh_a, te_lag, se_lag, kddt_prev, kddt_cur, &
               exp_kh, nstar_fc, tot_tke, dt_h, tke_here, vstar, &
               h_ka, h_kb, hb_hs, shape_fn, hbs, mixlen, kd_g0, &
               hp_b, th_b, sh_b, hps, bdt1, dt_c, ds_c, &
               pec_core, colht_core, dkddt, pe_max, &
               kd_val, tke_used, frac_bl, pe_g0, dpe_conv, &
               b1, c1, r_reduc, te_new, se_new, surf_scale, &
               lt_u10, lt_ustokes, lt_kphil, la_val, &
               d_wind, d_conv, d_forcing, d_mixing, d_mdecay, d_cdecay, &
               q_t_kin, q_s_kin, &
               i0_col, d_top_sw, d_bot_sw, heat_sw1, heat_sw2, q_nonpen_kin, &
               ctke_sw_kb, r_sw, heat_nb, phi_sum, ea, eb, nb_i, &
               e1_top, e2_top, e1_bot, e2_bot)

         ! ---- Column prep: T0/S0 + PE/steric weights (downward) ----
         ! Top of the column: 0 Pa at a free surface, or `p_top(i,j)` (ice-shelf load +
         ! surface pressure) under a lid when `[ocean.psurf] in_eos` is set. Everything below
         ! accumulates `g*rho_0*h` downward, so `p_mid` is a true per-layer hydrostatic pressure.
         ! The surface layer is the first LIVE layer at or below `nz` (a collapsed top layer,
         ! h <= H_VANISHED, holds no water); `k_sfc == nz` whenever the top layer is live.
         k_sfc = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, nz)
         pres = 0.0_wp
         if (p_top_in_eos) pres = p_top(i, j)
         h_sum = 0.0_wp
         dsv_dt_sfc = 0.0_wp
         dsv_ds_sfc = 0.0_wp
         ! Penetrating-SW column irradiance + running depth of the layer TOP below the free
         ! surface (0 at k=nz, growing downward to the opaque bed at k=1).  `i0_col` mirrors the
         ! deposition kernel's `I0 = sw_pen_frac·sw_src·wet_mask` exactly.
         if (sw_ctke_active) then
            i0_col = sw_pen_frac*sw_src_field(i, j)*wet_mask_field(i, j)
         else
            i0_col = 0.0_wp
         end if
         d_top_sw = 0.0_wp
         e1_top = 1.0_wp   ! exp(-0/zeta): transmission at the surface
         e2_top = 1.0_wp
         do k = nz, 1, -1
            hk = h_layer(i, j, k)
            if (hk > 0.0_wp) then
               t0k = hT(i, j, k)
               s0k = hS(i, j, k)
            else
               t0k = 0.0_wp
               s0k = 0.0_wp
            end if
            dmass = rho0*hk
            dpres = GRAVITY*dmass
            p_mid = pres + 0.5_wp*dpres
            call eos_specvol_derivs(eos, t0k, s0k, p_mid, dsv_dt_k, dsv_ds_k)
            t0(i, j, k) = t0k
            s0(i, j, k) = s0k
            dpe_t(i, j, k) = dmass*p_mid*dsv_dt_k
            dpe_s(i, j, k) = dmass*p_mid*dsv_ds_k
            dcolht_t(i, j, k) = dmass*dsv_dt_k
            dcolht_s(i, j, k) = dmass*dsv_ds_k
            ! Per-layer penetrating-SW TKE cost.  Absorbed heat per band (degC·m) is the two-band
            ! difference form with an opaque bed at k = k_bot (the first LIVE layer counting up,
            ! `1` off z_fixed; the inert bed fillers below it absorb and cost nothing), identical
            ! to the deposition kernel, so Σ_k Σ_n heat = I0·dt/(rho0·cp) exactly.  The in-layer
            ! PE cost of homogenising that exponentially-distributed heating is
            ! `Phi(h/zeta) <= 1` of the skin cost; the skin identity
            ! `rho0²·h·dsv_dt ≡ rho0·dcolht_t` makes this division-free.  Dead layers above the
            ! first live one hold no water: they carry no SW cost and do not advance the
            ! irradiance depth.
            if (k > k_sfc) then
               if (sw_ctke_active) ctke_sw(i, j, k) = 0.0_wp
            else
               if (sw_ctke_active .and. sw_chl) then
                  ! Chlorophyll N-band ledger: per-band absorbed heat (same difference form +
                  ! opaque bed as the deposition kernel) and the in-layer PE-cost shape at that
                  ! band's optical depth.
                  d_bot_sw = d_top_sw + hk
                  phi_sum = 0.0_wp
                  do nb_i = 1, sw_nb
                     ea = rdb_sm_exp(-sw_kappa(i, j, nb_i)*d_top_sw)
                     if (k > k_bot(i, j)) then
                        eb = rdb_sm_exp(-sw_kappa(i, j, nb_i)*d_bot_sw)
                     else
                        eb = 0.0_wp   ! opaque bed: absorb the remainder
                     end if
                     heat_nb = i0_col*sw_frac(nb_i)*inv_rho0_cp*dt*(ea - eb)
                     phi_sum = phi_sum + heat_nb*sw_pe_cost_shape(hk*sw_kappa(i, j, nb_i))
                  end do
                  ctke_sw(i, j, k) = &
                     -0.5_wp*GRAVITY*rho0*dcolht_t(i, j, k)*phi_sum
                  if (k < k_bot(i, j)) ctke_sw(i, j, k) = 0.0_wp
                  d_top_sw = d_bot_sw
               else if (sw_ctke_active) then
                  d_bot_sw = d_top_sw + hk
                  if (k > k_bot(i, j)) then
                     ! The layer-top transmissions are the previous layer's bottom ones
                     ! (carried), so each interface is evaluated once.
                     e1_bot = rdb_sm_exp(-d_bot_sw/sw_zeta1)
                     e2_bot = rdb_sm_exp(-d_bot_sw/sw_zeta2)
                     heat_sw1 = i0_col*sw_R*inv_rho0_cp*dt*(e1_top - e1_bot)
                     heat_sw2 = i0_col*(1.0_wp - sw_R)*inv_rho0_cp*dt*(e2_top - e2_bot)
                     e1_top = e1_bot
                     e2_top = e2_bot
                  else
                     ! opaque bed: absorb the whole remaining irradiance.
                     heat_sw1 = i0_col*sw_R*inv_rho0_cp*dt*e1_top
                     heat_sw2 = i0_col*(1.0_wp - sw_R)*inv_rho0_cp*dt*e2_top
                  end if
                  ctke_sw(i, j, k) = &
                     -0.5_wp*GRAVITY*rho0*dcolht_t(i, j, k)* &
                     (heat_sw1*sw_pe_cost_shape(hk/sw_zeta1) + &
                      heat_sw2*sw_pe_cost_shape(hk/sw_zeta2))
                  ! Below the opaque bed row: nothing arrives.  `k_bot ≡ 1` off z_fixed, so this
                  ! never fires there (bit-identical).
                  if (k < k_bot(i, j)) ctke_sw(i, j, k) = 0.0_wp
                  d_top_sw = d_bot_sw
               end if
            end if
            if (k == k_sfc) then
               dsv_dt_sfc = dsv_dt_k
               dsv_ds_sfc = dsv_ds_k
            end if
            ! The column (pressure stack, total thickness) is measured from the first live layer;
            ! for k_sfc == nz this adds every term.
            if (k <= k_sfc) then
               pres = pres + dpres
               h_sum = h_sum + hk
            end if
         end do
         h_sum = h_sum + H_NEGLECT

         ! ---- Surface forcing energetics ----
         ! Kinematic fluxes at this column:
         !   q_T_kin = Q_heat(i,j) / (rho0·cp)  [degC·m/s]
         !   q_S_kin = Q_salt(i,j) / rho0         [PSU·m/s]
         q_t_kin = inv_rho0_cp*Q_heat_field(i, j)
         q_s_kin = inv_rho0*Q_salt_field(i, j)
         ! B0 = g rho0 (dSV_dT q_T + dSV_dS q_S); > 0 stabilizing.  B0 drives mstar / Langmuir
         ! (surface-buoyancy scaling) and uses the FULL net heat flux (as MOM6): penetrating SW
         ! enters ONLY through the per-layer TKE ledger, not the mstar buoyancy scale.
         b0 = GRAVITY*rho0*(dsv_dt_sfc*q_t_kin + dsv_ds_sfc*q_s_kin)
         b0_fld(i, j) = b0   ! persist for the Bodner MLE convective velocity scale
         ! cTKE_sfc: PE released (> 0) / required (< 0) to homogenize the freshly applied SKIN
         ! fluxes through the surface layer.  When penetrating SW is charged to the ledger, the
         ! skin carries only the NON-penetrating heat `q_nonpen = q_heat - I0`; the SW absorbed
         ! within the surface layer is the separately computed `ctke_sw(k_sfc)` (Phi-weighted,
         ! <= the all-skin charge).  I0 = 0 gives q_nonpen = q_heat and ctke_sw(k_sfc) = 0.
         if (sw_ctke_active) then
            q_nonpen_kin = inv_rho0_cp*(Q_heat_field(i, j) - i0_col)
            ctke_sfc = -0.5_wp*GRAVITY*rho0**2*h_layer(i, j, k_sfc)* &
                       (q_nonpen_kin*dt*dsv_dt_sfc + q_s_kin*dt*dsv_ds_sfc) &
                       + ctke_sw(i, j, k_sfc)
         else
            ctke_sfc = -0.5_wp*GRAVITY*rho0**2*h_layer(i, j, k_sfc)* &
                       (q_t_kin*dt*dsv_dt_sfc + q_s_kin*dt*dsv_ds_sfc)
         end if
         ! River mixing (`rivermix_depth > 0`): the energy to mix this step's runoff over D
         ! joins the SAME per-column forcing energy BEFORE the sign test below, so it can
         ! offset a stabilising surface term.  Off (`0`) the line is skipped entirely.
         if (river_active) then
            ctke_sfc = ctke_sfc + epbl_rivermix_energy(rivermix_depth, dsv_ds_sfc, &
                                                       s0(i, j, k_sfc), rho0, &
                                                       runoff_field(i, j), dt)
         end if

         ! |tau| at cell centres is the shared `stress_mag` field (ocean_surface_stress_set_
         ! derived), same FP op order as the inline expression it replaced.  `stress_shelf` adds
         ! the ICE-SHELF base stress, which is not in `tau` (the cover mask zeroes the wind
         ! there).  The supports are disjoint, the field is always allocated, and it is the zero
         ! array without a cavity (`x + 0.0` is `x`).  See `rdb_ocean_surface_stress`.
         ustar = max(sqrt((stress_mag(i, j) + stress_shelf(i, j))/ &
                          rho0), ustar_min)
         absf = sqrt((1.0_wp - omega_frac)*f_centre(i, j)**2 + &
                     omega_frac*4.0_wp*omega**2)
         idecay = tke_decay*absf/ustar
         mech_in = dt*rho0*ustar**3

         ! LF17 wave state is BLD-independent: compute once per
         ! column; only the surface-layer average inside the MLD
         ! iteration depends on the guess.
         la_val = 0.0_wp
         mstar_val = 0.0_wp
         mstar_add = 0.0_wp
         lt_u10 = 0.0_wp
         lt_ustokes = 0.0_wp
         lt_kphil = 0.0_wp
         if (use_lt) then
            call epbl_lf17_wave_state(ustar, rho0, lt_u10, lt_ustokes, lt_kphil)
         end if

         d_wind = 0.0_wp
         d_conv = 0.0_wp
         d_forcing = 0.0_wp
         d_mixing = 0.0_wp
         d_mdecay = 0.0_wp
         d_cdecay = 0.0_wp
         mld_found = 0.0_wp

         if (wet_mask(i, j) <= 0.0_wp .or. h_sum <= 2.0_wp*H_NEGLECT) then
            ! Dry / land column: no mixing.
            do k = 1, nz + 1
               kd_int(i, j, k) = 0.0_wp
            end do
         else

            ! ---- Outer MLD iteration ----
            min_mld = 0.0_wp
            max_mld = h_sum
            dmld_min = 0.0_wp
            dmld_max = 0.0_wp
            have_min = .false.
            have_max = .false.
            mld_guess = 0.5_wp*(min_mld + max_mld)
            if (mld_use_prev_guess .and. mld(i, j) > 0.0_wp) then
               mld_guess = min(mld(i, j), max_mld)
            end if
            n_its = 1
            if (mld_iteration) n_its = mld_max_its

            do obl_it = 1, n_its
               ! Budget ledger restarts each iteration; the last
               ! iteration's values are the ones reported.
               d_wind = 0.0_wp
               d_conv = 0.0_wp
               d_forcing = 0.0_wp
               d_mixing = 0.0_wp
               d_mdecay = 0.0_wp
               d_cdecay = 0.0_wp

               ! (A) mstar at the current MLD guess.
               call epbl_find_mstar(mstar_scheme, mstar_const, &
                                    mstar_cap, mstar_coef1, &
                                    c_ek, mstar_conv_adj, &
                                    rh18_cn1, rh18_cn2, rh18_cn3, &
                                    rh18_cs1, rh18_cs2, &
                                    b0, ustar, mld_guess, absf, mstar_val)
               if (use_lt) then
                  mstar_add = mstar_val
                  la_val = epbl_lf17_la(ustar, la_frac_hbl*mld_guess, &
                                        lt_ustokes, lt_kphil)
                  call epbl_lt_enhance(lt_scheme, lt_enhance_coef, &
                                       lt_enhance_exp, lt_max_enhance, &
                                       von_karman, &
                                       lt_lac1, lt_lac2, lt_lac3, &
                                       lt_lac4, lt_lac5, &
                                       la_val, b0, ustar, mld_guess, absf, mstar_val)
                  mstar_add = mstar_val - mstar_add
               end if
               mech_tke = mstar_val*mech_in
               d_wind = mech_tke

               ! (B) seed the reservoirs from the surface forcing.
               if (ctke_sfc <= 0.0_wp) then
                  forcing_clip = max(ctke_sfc, -mech_tke)
                  mech_tke = mech_tke + forcing_clip
                  conv_perel = 0.0_wp
                  d_forcing = forcing_clip
               else
                  conv_perel = ctke_sfc
                  d_conv = nstar*ctke_sfc
               end if

               ! (C) sweep initialization at the surface layer.
               h_ka = h_layer(i, j, k_sfc) + H_NEGLECT
               hp_a = h_ka
               dpe_t_a = dpe_t(i, j, k_sfc)
               dpe_s_a = dpe_s(i, j, k_sfc)
               dch_t_a = dcolht_t(i, j, k_sfc)
               dch_s_a = dcolht_s(i, j, k_sfc)
               th_a = h_ka*t0(i, j, k_sfc)
               sh_a = h_ka*s0(i, j, k_sfc)
               te_lag = 0.0_wp
               se_lag = 0.0_wp
               kddt_prev = 0.0_wp
               htot = h_layer(i, j, k_sfc)
               z_int = h_layer(i, j, k_sfc)
               pres_int = GRAVITY*rho0*h_layer(i, j, k_sfc)
               mld_output = h_layer(i, j, k_sfc)
               sfc_connected = .true.
               ! interfaces at and above the first live layer's top carry no
               ! mixing (closed surface; dead layers above hold no water).
               do ki = k_sfc + 1, nz + 1
                  kd_int(i, j, ki) = 0.0_wp
               end do

               ! (D) downward sweep over interfaces Ki = k_sfc .. 2.
               ! Layer above the interface: ka = Ki; below: kb = Ki-1.
               do ki = k_sfc, 2, -1
                  ka = ki
                  kb = ki - 1
                  h_ka = h_layer(i, j, ka) + H_NEGLECT
                  h_kb = h_layer(i, j, kb) + H_NEGLECT
                  sfc_disconnect = .false.

                  ! (1) mechanical TKE decays across the layer above
                  !     (Ekman-scale e-folding; no decay at f = 0).
                  exp_kh = rdb_sm_exp(-h_ka*idecay)
                  d_mdecay = d_mdecay + (1.0_wp - exp_kh)*mech_tke
                  mech_tke = mech_tke*exp_kh

                  ! (2) per-layer convective forcing accrual.  The surface layer's cTKE seeds the
                  !     reservoirs in (B); here the sub-surface layer `kb` accrues its
                  !     penetrating-SW cost.  A POSITIVE ctke_sw(kb) (SW cooling: only reachable
                  !     on the net-heat path at night) releases convective PE into conv_perel,
                  !     posted to the convective ledger like the surface seed.  A NEGATIVE
                  !     ctke_sw(kb) (solar heating: the physical case) is a TKE SINK and drains
                  !     the reservoirs in (3b), after tot_tke is formed.
                  if (sw_ctke_active) then
                     ctke_sw_kb = ctke_sw(i, j, kb)
                     if (ctke_sw_kb > 0.0_wp) then
                        conv_perel = conv_perel + ctke_sw_kb
                        d_conv = d_conv + nstar*ctke_sw_kb
                     end if
                  else
                     ctke_sw_kb = 0.0_wp
                  end if

                  ! (3) rotation-reduced convective efficiency.
                  nstar_fc = nstar
                  if (conv_perel > 0.0_wp .and. absf > 0.0_wp) then
                     nstar_fc = nstar*conv_perel/ &
                                (conv_perel + 0.2_wp* &
                                 sqrt(0.5_wp*dt*rho0*(absf*htot)**3*conv_perel))
                  end if
                  tot_tke = mech_tke + nstar_fc*conv_perel

                  ! (3b) penetrating-SW TKE drain.  A negative ctke_sw(kb) (solar heating
                  !      stratifies below the interface) must be paid before any mixing here:
                  !      discard that TKE to homogenise the SW through the next denser cell.
                  !      Mechanical + convective reservoirs drain PROPORTIONATELY (Reichl &
                  !      Hallberg 2018).  The consumed energy is booked to d_mixing (the
                  !      PE-raising work the SW stratification demands), and the nstar-vs-
                  !      nstar_fc slop of the drained convective reservoir to d_cdecay,
                  !      mirroring the closed-form drain (8b), so the column TKE budget closes
                  !      to round-off.  (Posting to d_mixing OR d_forcing balances the ledger;
                  !      posting to BOTH double-counts.)
                  if (sw_ctke_active) then
                     if (ctke_sw_kb < 0.0_wp) then
                        if (ctke_sw_kb + tot_tke < 0.0_wp) then
                           ! SW cost exhausts all the TKE at this interface.
                           d_mixing = d_mixing + tot_tke
                           d_cdecay = d_cdecay + (nstar - nstar_fc)*conv_perel
                           tot_tke = 0.0_wp
                           mech_tke = 0.0_wp
                           conv_perel = 0.0_wp
                        else
                           r_sw = (tot_tke + ctke_sw_kb)/tot_tke
                           d_mixing = d_mixing - ctke_sw_kb
                           d_cdecay = d_cdecay + &
                                      (1.0_wp - r_sw)*(nstar - nstar_fc)*conv_perel
                           tot_tke = r_sw*tot_tke
                           mech_tke = r_sw*mech_tke
                           conv_perel = r_sw*conv_perel
                        end if
                     end if
                  end if

                  ! dt over the interface's thickness. Set before (5): the
                  ! short-circuit leaves kd_val = 0, and the elimination below
                  ! forms kddt_cur = kd_val*dt_h on every path, so dt_h must
                  ! be defined there too (an unset per-column local is
                  ! garbage, possibly NaN, under do concurrent).
                  dt_h = dt/max(0.5_wp*(h_ka + h_kb), 1.0e-15_wp*h_sum)

                  ! (5) static-stability short-circuit: no energy and
                  !     a stable interface => no mixing here.
                  if (tot_tke <= 0.0_wp .and. &
                      0.0_wp <= (dcolht_t(i, j, kb) + dcolht_t(i, j, ka))* &
                      (t0(i, j, ka) - t0(i, j, kb)) + &
                      (dcolht_s(i, j, kb) + dcolht_s(i, j, ka))* &
                      (s0(i, j, ka) - s0(i, j, kb))) then
                     kd_val = 0.0_wp
                     sfc_disconnect = .true.
                  else
                     ! (6) velocity scale, mixing length, first-guess Kd.
                     tke_here = mech_tke + wstar_ustar_coef*conv_perel
                     hb_hs = (h_sum - z_int)/h_sum
                     shape_fn = epbl_mixlen_shape(z_int, mld_guess, &
                                                  translay_scale, &
                                                  mixlen_exponent, &
                                                  mld_iteration)
                     hbs = min(hb_hs, shape_fn)
                     if (tke_here > 0.0_wp) then
                        if (vstar_scheme == EPBL_VSTAR_RH18) then
                           surf_scale = max(0.05_wp, 1.0_wp - htot/mld_guess)
                           vstar = vstar_scale_fac*surf_scale* &
                                   (vstar_surf_fac*ustar + &
                                    rdb_sm_cbrt(wstar_ustar_coef*conv_perel/ &
                                                (dt*rho0)))
                        else
                           vstar = vstar_scale_fac* &
                                   rdb_sm_cbrt(tke_here/(dt*rho0))
                        end if
                        if (mld_iteration) then
                           mixlen = max(min_mix_len, &
                                        (htot*hbs*vstar)/ &
                                        (ekman_scale_coef*absf*htot*hbs + vstar))
                           kd_g0 = vstar*von_karman*mixlen
                        else
                           kd_g0 = vstar*von_karman*(htot*hbs*vstar)/ &
                                   (ekman_scale_coef*absf*htot*hbs + vstar)
                        end if
                     else
                        vstar = 0.0_wp
                        kd_g0 = 0.0_wp
                     end if

                     ! (7) pivot quantities for the layer below.
                     hp_b = h_kb
                     th_b = h_kb*t0(i, j, kb)
                     sh_b = h_kb*s0(i, j, kb)

                     ! (8) closed-form energy solve (direct path).
                     hps = hp_a + hp_b
                     bdt1 = hp_a*hp_b
                     dt_c = hp_a*th_b - hp_b*th_a
                     ds_c = hp_a*sh_b - hp_b*sh_a
                     pec_core = hp_b*(dpe_t_a*dt_c + dpe_s_a*ds_c) - &
                                hp_a*(dpe_t(i, j, kb)*dt_c + &
                                      dpe_s(i, j, kb)*ds_c)
                     colht_core = hp_b*(dch_t_a*dt_c + dch_s_a*ds_c) - &
                                  hp_a*(dcolht_t(i, j, kb)*dt_c + &
                                        dcolht_s(i, j, kb)*ds_c)
                     ! Gravity-wave radiation correction: a shrinking
                     ! column radiates energy that cannot drive mixing.
                     if (colht_core < 0.0_wp) then
                        pec_core = pec_core - pres_int*colht_core
                     end if
                     dkddt = kd_g0*dt_h
                     pe_max = pec_core/(bdt1*hps)

                     if (pe_max < 0.0_wp) then
                        ! (8a) convectively unstable: mixing RELEASES
                        ! PE.  Recompute vstar with the released
                        ! energy included; Kd from the mixing length
                        ! (not energy-limited); bank the release.
                        tke_here = mech_tke + &
                                   wstar_ustar_coef*(conv_perel - pe_max)
                        if (tke_here > 0.0_wp) then
                           if (vstar_scheme == EPBL_VSTAR_RH18) then
                              surf_scale = max(0.05_wp, 1.0_wp - htot/mld_guess)
                              vstar = vstar_scale_fac*surf_scale* &
                                      (vstar_surf_fac*ustar + &
                                       rdb_sm_cbrt(wstar_ustar_coef*conv_perel/ &
                                                   (dt*rho0)))
                           else
                              vstar = vstar_scale_fac* &
                                      rdb_sm_cbrt(tke_here/(dt*rho0))
                           end if
                           if (mld_iteration) then
                              mixlen = max(min_mix_len, &
                                           (htot*hbs*vstar)/ &
                                           (ekman_scale_coef*absf*htot*hbs + vstar))
                              kd_val = vstar*von_karman*mixlen
                           else
                              kd_val = vstar*von_karman*(htot*hbs*vstar)/ &
                                       (ekman_scale_coef*absf*htot*hbs + vstar)
                           end if
                        else
                           vstar = 0.0_wp
                           kd_val = 0.0_wp
                        end if
                        pe_g0 = pec_core*dkddt/(bdt1*(bdt1 + dkddt*hps))
                        dpe_conv = pec_core*(kd_val*dt_h)/ &
                                   (bdt1*(bdt1 + (kd_val*dt_h)*hps))
                        if (dpe_conv > 0.0_wp) then
                           kd_val = kd_g0
                           dpe_conv = pe_g0
                        end if
                        ! dpe_conv < 0 => the reservoir grows; the
                        ! reservoirs are NOT proportionally drained on
                        ! this branch.
                        conv_perel = conv_perel - dpe_conv
                        d_conv = d_conv - nstar*dpe_conv
                        if (sfc_connected) then
                           mld_output = mld_output + h_layer(i, j, kb)
                        end if
                     else
                        ! (8b) stable: direct closed-form Kd from the
                        ! energy budget; drain the reservoirs.
                        if ((pec_core*dkddt <= &
                             tot_tke*(bdt1*(bdt1 + dkddt*hps))) .or. &
                            (pec_core <= 0.0_wp)) then
                           kd_val = kd_g0
                           tke_used = pec_core*dkddt/(bdt1*(bdt1 + dkddt*hps))
                           frac_bl = 1.0_wp
                        else
                           kd_val = (bdt1**2*tot_tke)/ &
                                    (dt_h*(pec_core - bdt1*hps*tot_tke))
                           tke_used = tot_tke
                           frac_bl = tot_tke*(bdt1*(bdt1 + dkddt*hps))/ &
                                     (pec_core*dkddt)
                        end if
                        if (sfc_connected) then
                           mld_output = mld_output + frac_bl*h_layer(i, j, kb)
                        end if
                        if (frac_bl < 1.0_wp) sfc_disconnect = .true.
                        r_reduc = 0.0_wp
                        if (tot_tke > 0.0_wp .and. tot_tke > tke_used) then
                           r_reduc = (tot_tke - tke_used)/tot_tke
                        end if
                        d_mixing = d_mixing + tke_used
                        d_cdecay = d_cdecay + &
                                   (1.0_wp - r_reduc)*(nstar - nstar_fc)*conv_perel
                        mech_tke = r_reduc*mech_tke
                        conv_perel = r_reduc*conv_perel
                     end if
                  end if

                  kd_int(i, j, ki) = kd_val
                  kddt_cur = kd_val*dt_h

                  ! (9) advance the embedded forward elimination.
                  b1 = 1.0_wp/(hp_a + kddt_cur)
                  c1 = kddt_cur*b1
                  if (ki == k_sfc) then
                     te_lag = b1*(h_ka*t0(i, j, ka))
                     se_lag = b1*(h_ka*s0(i, j, ka))
                  else
                     te_new = b1*(h_ka*t0(i, j, ka) + kddt_prev*te_lag)
                     se_new = b1*(h_ka*s0(i, j, ka) + kddt_prev*se_lag)
                     te_lag = te_new
                     se_lag = se_new
                  end if
                  hp_a = h_kb + (hp_a*b1)*kddt_cur
                  dpe_t_a = dpe_t(i, j, kb) + c1*dpe_t_a
                  dpe_s_a = dpe_s(i, j, kb) + c1*dpe_s_a
                  dch_t_a = dcolht_t(i, j, kb) + c1*dch_t_a
                  dch_s_a = dcolht_s(i, j, kb) + c1*dch_s_a
                  th_a = h_kb*t0(i, j, kb) + kddt_cur*te_lag
                  sh_a = h_kb*s0(i, j, kb) + kddt_cur*se_lag
                  kddt_prev = kddt_cur
                  if (sfc_disconnect) then
                     htot = h_layer(i, j, kb)
                     sfc_connected = .false.
                  else
                     htot = htot + h_layer(i, j, kb)
                  end if
                  z_int = z_int + h_layer(i, j, kb)
                  pres_int = pres_int + GRAVITY*rho0*h_layer(i, j, kb)
               end do
               kd_int(i, j, 1) = 0.0_wp

               ! Leftover stocks at the bed count as dissipated.
               d_mdecay = d_mdecay + mech_tke
               d_cdecay = d_cdecay + nstar*conv_perel

               mld_found = mld_output
               if (.not. mld_iteration) exit
               if (abs(mld_found - mld_guess) < mld_tol) exit
               if (obl_it == n_its) exit

               ! Bracket update + next guess (false position with a
               ! bisection fallback; bisection-only when configured).
               if (mld_found > mld_guess) then
                  min_mld = mld_guess
                  dmld_min = mld_found - mld_guess
                  have_min = .true.
               else
                  max_mld = mld_guess
                  dmld_max = mld_found - mld_guess
                  have_max = .true.
               end if
               if (mld_bisection) then
                  mld_guess = 0.5_wp*(min_mld + max_mld)
               else if (have_min .and. have_max .and. obl_it > 2 .and. &
                        mod(obl_it - 1, 4) > 0) then
                  mld_guess = min_mld + dmld_min*(max_mld - min_mld)/ &
                              (dmld_min - dmld_max)
               else if (mld_found > min_mld .and. mld_found < max_mld) then
                  mld_guess = mld_found
               else
                  mld_guess = 0.5_wp*(min_mld + max_mld)
               end if
            end do

         end if

         mld(i, j) = mld_found
         la(i, j) = la_val
         mstar_used(i, j) = mstar_val
         mstar_lt(i, j) = mstar_add
         if (tke_diags) then
            tke_wind(i, j) = d_wind/dt
            tke_conv(i, j) = d_conv/dt
            tke_forcing(i, j) = d_forcing/dt
            tke_mixing(i, j) = d_mixing/dt
            tke_mech_decay(i, j) = d_mdecay/dt
            tke_conv_decay(i, j) = d_cdecay/dt
         end if
      end do
   end subroutine epbl_column_impl

   pure subroutine epbl_merge_into_kv_kt(this, nx, ny, nzp1, kv, kt)
      !! Fold the EPBL diffusivity into the vmix interface fields.  Called EVERY stage (the
      !! interior closure rewrites kv/kt each stage; `kd_int` itself refreshes at thermo
      !! cadence).  Interior interfaces only: k=1 (bed) and k=nz+1 (surface) stay at the
      !! closed-boundary zero in both source and target.
      type(ocean_epbl_t), intent(in) :: this
      integer, intent(in) :: nx, ny, nzp1
         !! Interface-field extents (explicit shape: assumed-shape dummies in a `do concurrent`
         !! kernel make NVHPC walk the descriptor with per-launch memcpys; this runs every stage).
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
         !! Momentum viscosity at interfaces; gets prandtl*kd.
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
         !! Tracer diffusivity at interfaces; gets kd.

      call epbl_merge_impl(nx, ny, nzp1, this%combine_mode, this%prandtl, this%kd_int, kv, kt)
   end subroutine epbl_merge_into_kv_kt

   pure subroutine epbl_merge_impl(nx, ny, nzp1, combine_mode, prandtl, kd_int, kv, kt)
      !! Flat explicit-shape impl of `epbl_merge_into_kv_kt` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components).
      integer, intent(in) :: nx, ny, nzp1
      integer, intent(in) :: combine_mode
      real(wp), intent(in) :: prandtl
      real(wp), intent(in) :: kd_int(nx, ny, nzp1)
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      integer :: i, j, k

      do concurrent(k=2:nzp1 - 1, j=1:ny, i=1:nx)
         if (combine_mode == EPBL_COMBINE_MAX) then
            kt(i, j, k) = max(kt(i, j, k), kd_int(i, j, k))
            kv(i, j, k) = max(kv(i, j, k), prandtl*kd_int(i, j, k))
         else
            kt(i, j, k) = kt(i, j, k) + kd_int(i, j, k)
            kv(i, j, k) = kv(i, j, k) + prandtl*kd_int(i, j, k)
         end if
      end do
   end subroutine epbl_merge_impl

   pure subroutine epbl_merge_max_shear(this, nx, ny, nzp1, kv, kt, kd_shear, kv_fac)
      !! `combine = "max_shear"` merge: `kv`/`kt` already hold background + kappa-shear
      !! (merged first, additively); this adds only the part of the ePBL diffusivity above it:
      !!
      !!   kt += max(kd_epbl - kd_shear, 0)           => bg + max(shear, epbl)
      !!   kv += max(prandtl*kd_epbl - kv_fac*kd_shear, 0)
      !!
      !! `kd_shear` is the persistent `kappa_shear%kd_int` (no copy); `kv_fac` is the factor
      !! the kappa-shear merge applied for kv (`prandtl_turb`, or 0 in the vertex form, where
      !! the combine is additive). Interior interfaces only.
      type(ocean_epbl_t), intent(in) :: this
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      real(wp), intent(in) :: kd_shear(nx, ny, nzp1)
      real(wp), intent(in) :: kv_fac

      call epbl_max_shear_impl(nx, ny, nzp1, this%prandtl, this%kd_int, kv, kt, kd_shear, kv_fac)
   end subroutine epbl_merge_max_shear

   pure subroutine epbl_max_shear_impl(nx, ny, nzp1, prandtl, kd_int, kv, kt, kd_shear, kv_fac)
      !! Flat explicit-shape impl of `epbl_merge_max_shear` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components).
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(in) :: prandtl
      real(wp), intent(in) :: kd_int(nx, ny, nzp1)
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      real(wp), intent(in) :: kd_shear(nx, ny, nzp1)
      real(wp), intent(in) :: kv_fac
      integer :: i, j, k

      do concurrent(k=2:nzp1 - 1, j=1:ny, i=1:nx)
         kt(i, j, k) = kt(i, j, k) + max(kd_int(i, j, k) - kd_shear(i, j, k), 0.0_wp)
         kv(i, j, k) = kv(i, j, k) + &
                       max(prandtl*kd_int(i, j, k) - kv_fac*kd_shear(i, j, k), 0.0_wp)
      end do
   end subroutine epbl_max_shear_impl

   pure function ocean_epbl_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the EPBL slot (0 when unallocated).  One `arr_bytes`
      !! term per array: add a term here when a new allocatable joins the type.
      class(ocean_epbl_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%f_centre) &
               + arr_bytes(this%mld) &
               + arr_bytes(this%b0) &
               + arr_bytes(this%kd_int) &
               + arr_bytes(this%la) + arr_bytes(this%mstar_used) + arr_bytes(this%mstar_lt) &
               + arr_bytes(this%tke_wind) &
               + arr_bytes(this%tke_conv) &
               + arr_bytes(this%tke_forcing) &
               + arr_bytes(this%tke_mixing) &
               + arr_bytes(this%tke_mech_decay) &
               + arr_bytes(this%tke_conv_decay) &
               + this%t0%bytes() &
               + this%s0%bytes() &
               + this%dpe_t%bytes() &
               + this%dpe_s%bytes() &
               + this%dcolht_t%bytes() &
               + this%dcolht_s%bytes() &
               + this%ctke_sw%bytes()
   end function ocean_epbl_bytes

end module rdb_ocean_epbl
