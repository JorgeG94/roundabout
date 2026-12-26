!! Ocean vertical mixing parameterisation state.
module rdb_ocean_vmix
   !! Transcendentals use the position-independent `rdb_sm_*` helpers.
   !! Quantities constant per step or column are hoisted out of cell loops.
   !!
   !! Builds the interface diffusivities `kv`, `kt`, `ks` from the interior and
   !! boundary-layer contributors, consumed by `rdb_ocean_vdiff`.
   !!
   !! `kv(:, :, k)` is at the bottom of layer k (between k-1 and k); `k=1` is the bed and
   !! `k=nz+1` the surface, with closed-boundary zeros as in `rdb_ocean_vdiff`.
   !!
   !! Convection (`N^2 < n2_thresh`, below the active KPP/EPBL depth) applies
   !! `kt = max(kt, kd_conv)` and `kv = max(kv, prandtl_conv*kd_conv)`, using `ms%rho_layer`
   !! at the configured reference pressure.  The `max()` floors need diffusivities rebuilt
   !! each stage.  `ks` is derived from `kt` just before the final assembly gate, including
   !! double-diffusion contributions.
   !!
   !! The vertical solves are backward-Euler tridiagonal, so large convective diffusivities
   !! are stable.  The assembly gate applies `kd_max` (below `kd_conv` it caps the convective
   !! coefficient).
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: H_DIV_EPS, wp, GRAVITY, PI, H_VANISHED, DEG2RAD
   use rdb_eos, only: eos_t, eos_buoyancy_coeffs
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_density_salinity, only: density_salinity
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t, SEAWATER_CP, &
                                     sw_transmission, sw_transmission_nb
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   implicit none
   private

   public :: ocean_vmix_t
   public :: vmix_compute_pp81
   public :: vmix_seed_interior_none
   public :: parse_vmix_interior_closure
   public :: vmix_apply_kpp_overlay
   public :: vmix_apply_nonlocal_tendencies
   public :: vmix_add_kv_ml_invz2
   public :: vmix_split_kd_heat_salt
   public :: vmix_assemble
   public :: vmix_bkgnd_fill_impl
   public :: vmix_assemble_clip_henyey_impl
   public :: vmix_assemble_clip_henyey_pr_impl
   public :: henyey_lat_factor_impl
   public :: vmix_background_kt
   public :: vmix_resolve_kd_min
   public :: bkgnd_henyey_conflicts_profile
   public :: vmix_apply_convection
   public :: vmix_interior_closure_is_implemented
   public :: parse_kpp_sw_method
   public :: kpp_sw_method_is_implemented
   public :: kpp_surface_buoyancy_flux
   public :: parse_buoyancy_coeffs

   ! KPP shortwave-in-boundary-layer methods (MOM6 KPP_SHORTWAVE_METHOD).
   ! The surface buoyancy flux `B_0` is charged only for the SW ABSORBED
   ! inside the boundary layer; the fraction that leaks below `h_b`
   ! cannot stabilise it.  `Q_bl = Q_heat - I0·T(depth)` (Large,
   ! McWilliams & Doney 1994, App. B), with `T` the shared two-band
   ! `sw_transmission`.
   integer, parameter, public :: KPP_SW_ALL = 1
      !! `all_sw`: charge B_0 with the full net heat flux (legacy).
   integer, parameter, public :: KPP_SW_MXL = 2
      !! `mxl_sw` (default): subtract the SW that leaks below `h_b`.
   integer, parameter, public :: KPP_SW_LV1 = 3
      !! `lv1_sw`: subtract the SW that leaks below the top model layer.

   ! Interior-mixing closure tags.  `PP81` (default) and `NONE` are
   ! implemented; `LARGE94` and `CVMIX` are reserved tags for future work.  KPP
   ! ships as an overlay on top of PP81 (`vmix_apply_kpp_overlay_*`),
   ! not as a separate interior tag.
   integer, parameter, public :: VMIX_INTERIOR_PP81 = 1
      !! Pacanowski-Philander 1981 — implemented; the default.
   integer, parameter, public :: VMIX_INTERIOR_LARGE94 = 2
      !! Large et al. 1994 interior closure (future; not yet wired).
   integer, parameter, public :: VMIX_INTERIOR_CVMIX = 3
      !! CVMix-compatible (future).
   integer, parameter, public :: VMIX_INTERIOR_NONE = 4
      !! No shear-driven interior closure.  The interior `kv`/`kt` are
      !! seeded with the BACKGROUND each stage by `vmix_seed_interior_none`
      !! (scalar, Henyey or Bryan-Lewis); the other contributors (ePBL,
      !! kappa-shear, tides, convection, double diffusion, KPP) then act on
      !! top, additively where they are additive.

   ! Source of the thermal-expansion / haline-contraction pair the KPP
   ! `B_0` and the double-diffusion density ratio consume
   ! (`[ocean.vmix] buoyancy_coeffs`, E4).  Keep these arms in lockstep
   ! with `parse_buoyancy_coeffs` AND with the `nml_enum allowed=` list in
   ! `register_ocean_vmix` (rdb_config.F90) — an allowed string with no
   ! `case` arm parses to the fallback and silently does the wrong thing.
   integer, parameter, public :: BUOY_COEFFS_CONSTANT = 1
      !! `constant` (DEFAULT): the scalar `[ocean.ic] alpha_T`/`beta_S`
      !! off the EOS handle, whatever the active EOS.  Exactly right for
      !! `eos = "linear"` (they ARE that EOS's coefficients); a constant
      !! stand-in under `wright`/`roquet`.
   integer, parameter, public :: BUOY_COEFFS_EOS = 2
      !! `eos`: `eos_buoyancy_coeffs` evaluated from the ACTIVE equation
      !! of state at each consumer's own (T, S, p).  Byte-identical to
      !! `constant` under `eos = "linear"`.
   integer, parameter, public :: BUOY_COEFFS_INVALID = 0
      !! Unparsed spelling — `configure_ocean_vmix` fails loud on it
      !! rather than falling back (a silently-wrong α is a physics change
      !! with no symptom).

   real(wp), parameter, public :: HENYEY_MIN_SINLAT = 1.0e-10_wp
      !! Floor on |sin(latitude)| in the `N0_2Omega / |sin(latitude)|` ratio of
      !! `henyey_lat_factor_impl`, avoiding the 1/0 at the equator.  Henyey, Wright &
      !! Flatte (1986) JGR 91:8487; constant-`N0` form of Harrison & Hallberg (2008)
      !! JPO 38:1894.  The outer multiplication uses the true |sin(latitude)|, so the
      !! factor still goes to zero at the equator.  PUBLIC so the tests derive the
      !! clamp oracle from it.

   real(wp), parameter, public :: HENYEY_KD_MIN_FRAC = 0.01_wp
      !! Fraction of the scalar background tracer diffusivity used as the
      !! DEFAULT minimum diffusivity under the Henyey latitude scaling —
      !! MOM6 `KD_MIN`, whose documented default is `0.01*KD`.  Applied by
      !! `vmix_resolve_kd_min` when `bkgnd_kd_min` is left at its negative
      !! "unset" sentinel.  PUBLIC so the unit tests derive the floor
      !! oracle from it rather than hard-coding 1e-7.

   type :: ocean_vmix_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.  Prefer this to
         !! `allocated(...)` — tracks GPU device attachment too.
      logical :: kv_from_restart = .false.
         !! `.true.` iff the restart read found `vmix_kv` in the checkpoint (set by
         !! `ocean_state_restart_read`; a cold start or older checkpoint leaves it
         !! `.false.`).  `vmix_seed_backgrounds` reads it to skip reseeding `kv`.  Host
         !! bookkeeping only: not device-mapped, not in the restart registry.

      ! ---- Scheme selection ----
      logical :: use_closure = .false.
         !! Master switch.  When `.false.` the driver skips the
         !! compute step and `rdb_ocean_vdiff` falls back to its
         !! scalar `K_v_*` constants.  Default off so all existing
         !! tests stay on the scalar path.
      logical :: use_kpp = .false.
         !! Enable KPP surface-boundary-layer scheme (future).
      integer :: interior_closure = VMIX_INTERIOR_PP81
         !! Interior mixing closure tag (`[ocean.vmix] interior_closure`):
         !! `VMIX_INTERIOR_PP81` (default, bit-identical) runs the
         !! Pacanowski & Philander (1981) Richardson-number kernel;
         !! `VMIX_INTERIOR_NONE` runs no shear-driven interior closure —
         !! `vmix_seed_interior_none` seeds the interior `kv`/`kt` with the
         !! background, and the other contributors add on top.

      ! ---- PP81 constants ----
      ! Default values from Pacanowski & Philander (1981) JPO 11:1443.
      real(wp) :: pp81_nu0 = 1.0e-2_wp
         !! Numerator viscosity at Ri=0 (m^2/s).
      real(wp) :: pp81_nu_bg = 1.0e-4_wp
         !! Background interior viscosity (m^2/s).
      real(wp) :: pp81_kappa_bg = 1.0e-5_wp
         !! Background tracer diffusivity (m^2/s).
      real(wp) :: pp81_alpha = 5.0_wp
         !! Richardson-number multiplier in (1 + α*Ri).  Original
         !! paper uses 5; some implementations use 4 or 10.
      real(wp) :: rho0 = 1035.0_wp
         !! Boussinesq reference density (kg/m^3), used in N^2, u_* and the kinematic
         !! surface fluxes.  Assigned from config by `configure_ocean_reference_density`
         !! (`[ocean.ic] rho_0`); the literal is only the pre-configure default.  Read
         !! on-device, so it must be set before `ocean_state_enter_data`'s `copyin`
         !! (as the `pp81_*` scalars are); a later write needs `!$acc update device`.
      real(wp) :: shear2_floor = 1.0e-10_wp
         !! Lower bound on |∂u/∂z|² to avoid Ri = N²/0 blow-up in
         !! quiescent water columns.

      ! ---- EOS handle for the KPP buoyancy flux ----
      ! Flat-POD copy of `ocean_state%eos`, set once at configure.  KPP B_0 reads
      ! `eos%alpha_T` / `eos%beta_S` so the closure tracks the dyn-core EOS.  Maps onto
      ! the device with the parent `this`.  Both are dimensional (kg/m^3 per degC /
      ! psu); see `kpp_surface_buoyancy_flux` for the `1/rho_0`.
      type(eos_t) :: eos

      ! ---- Source of the α/β pair (E4, `[ocean.vmix] buoyancy_coeffs`) ----
      ! The handle members above are the LINEAR EOS's true coefficients.
      ! Under a NONLINEAR EOS they are a constant stand-in for a strongly
      ! state-dependent pair, and `BUOY_COEFFS_EOS` replaces them with
      ! `eos_buoyancy_coeffs(eos, T, S, p)` evaluated where each consumer
      ! needs it.  Default `BUOY_COEFFS_CONSTANT` ⇒ bit-identical; under
      ! `eos = "linear"` the two settings are byte-identical by
      ! construction (that branch of `eos_buoyancy_coeffs` returns the
      ! handle members themselves, no round-trip through ρ²·dSV).
      integer :: buoyancy_coeffs = BUOY_COEFFS_CONSTANT
         !! `BUOY_COEFFS_CONSTANT` | `BUOY_COEFFS_EOS`.  Read ON-DEVICE
         !! (inside `vmix_kpp_overlay_impl`'s `do concurrent` bodies), so
         !! it rides the same configure-precedes-`enter_data` contract as
         !! `rho0` and the `pp81_*` scalars beside it.
      logical :: p_top_in_eos = .false.
         !! Mirror of `[ocean.psurf] in_eos` — whether
         !! `multilayer_state_t%p_top` carries a surface load that the
         !! in-situ EOS pressure must be measured down from.  Seeded at
         !! configure from the same knob EPBL's `in_eos` takes, so the two
         !! boundary-layer schemes build their pressure stacks the same
         !! way.  Only read when `buoyancy_coeffs == BUOY_COEFFS_EOS`
         !! (`p_top` is the zero array when the knob is off anyway — this
         !! is the belt-and-braces gate EPBL already carries).

      ! ---- KPP-specific ----
      real(wp) :: ri_crit = 0.3_wp
         !! Critical bulk Richardson number for KPP BL depth.

      ! ---- KV_ML_INVZ2 surface-band viscosity (MOM6) ----
      real(wp) :: kv_ml_invz2 = 0.0_wp
         !! Extra kinematic viscosity (m²/s) inside the surface band
         !! of thickness `hmix_fixed`.  Profile is `(hmix_fixed / z)²`
         !! where z is the distance from the surface to the interface.
         !! Mirrors MOM6's KV_ML_INVZ2 + HMIX_FIXED combo — provides
         !! the dissipation that lets the wind drive thin surface
         !! layers without exciting a numerical eigenmode.  Zero
         !! (default) means no addition; the kv field comes purely
         !! from PP81 / KPP.
      real(wp) :: hmix_fixed = 20.0_wp
         !! Surface-band thickness (m) over which `kv_ml_invz2`
         !! profile is active.  MOM6 production default 20 m.
      real(wp) :: cs_nonlocal = 6.3_wp
         !! Non-local transport coefficient C_s (LMD94 eq 20).
         !! The full form `6.32·(1 - 0.5·exp(-σ/0.1))` is asymptotic;
         !! at σ > 0.1 it sits within 1% of the limit value 6.32, and
         !! the non-local flux is most important in that range.  Using
         !! the limit value keeps the kernel branch-free and matches
         !! MOM6's `KPP_Cstar` default.
      real(wp) :: c_vt2 = 1.8_wp
         !! Unresolved-turbulence coefficient for the V_t² term in the
         !! bulk-Ri denominator (LMD94 eq 23).  Folded form of
         !! `(C_v · √(-β_T) · √(c_s · ε)) / κ`.  Default 1.8 matches
         !! the standard LMD94 tuning.  Set to 0 to disable V_t² —
         !! recovers the shear-only bulk-Ri sweep bit-identically;
         !! useful as a discriminator in unit tests.
         !! `bl_depth(:, :)` from the previous step seeds w_s for V_t²,
         !! so on the very first call (h_b_lagged = 0) the w_*
         !! contribution evaluates to zero and the algorithm
         !! self-bootstraps.
      integer :: kpp_sw_method = KPP_SW_MXL
         !! Shortwave-in-boundary-layer method for `B_0` (MOM6
         !! `KPP_SHORTWAVE_METHOD`).  Only bites when penetrating SW is
         !! active (`sf%has_sw`); inert at `sw_pen_frac = 0` ⇒ the
         !! default `mxl_sw` is bit-identical to the legacy path there.

      ! ---- Assembly stage: backgrounds / ceilings / smoothing / guard ----
      ! The single downstream gate (`vmix_assemble`) that every interior
      ! and overlay closure feeds into before vdiff consumes kv/kt/ks.
      ! Defaults reproduce the pre-assembly numerics bit-for-bit: the
      ! backgrounds match the constant `pp81_*_bg` that PP81 already adds
      ! (so the floor is a no-op for the closure path), the ceilings are
      ! `huge` (no clip), smoothing is off, and the guard is off.
      real(wp) :: kv_bg = 1.0e-4_wp
         !! Background floor on momentum viscosity (m^2/s).  Default
         !! matches `pp81_nu_bg` so the floor never raises a PP81 value
         !! (PP81 writes `pp81_nu_bg + nu0·factor ≥ pp81_nu_bg`).
      real(wp) :: kt_bg = 1.0e-5_wp
         !! Background floor on temperature diffusivity (m^2/s).
         !! Default matches `pp81_kappa_bg`.
      real(wp) :: ks_bg = 1.0e-5_wp
         !! Background floor on salinity diffusivity (m^2/s).
         !! Default matches `pp81_kappa_bg`.
      real(wp) :: kv_max = huge(1.0_wp)
         !! Ceiling on momentum viscosity (m^2/s).  Default `huge` =
         !! no clip (bit-identical).  MOM6 `Kd_max` momentum analogue.
      real(wp) :: kd_max = huge(1.0_wp)
         !! Ceiling on tracer diffusivity (kt, ks) (m^2/s).  Default
         !! `huge` = no clip.  MOM6 `Kd_max`.
      integer :: kd_smooth_iterations = 0
         !! Number of 1-2-1 horizontal smoothing passes applied to
         !! kv/kt at each interior interface.  Default 0 = off (no
         !! smoothing kernel runs, bit-identical).  MOM6 `Kd_smooth`.
      logical :: vmix_guard = .false.
         !! Debug-gated negative/NaN guard.  When `.true.` the assembly
         !! scans kv/kt/ks for a negative or NaN value and `error stop`s
         !! (or returns a non-zero status via the testable path).
         !! Default off (cheap reduction skipped) so production runs pay
         !! nothing.

      ! ---- C7 background mixing: Bryan-Lewis XOR Henyey ----
      ! Mutually exclusive alternatives to the scalar floor (both on fails at configure):
      !   * `bkgnd_profile`: Bryan & Lewis (1979) JGR 84:2503 depth profile giving a
      !     per-interface `kd_bg` from the current interface depths:
      !       Kd_bg(z) = Kd_sfc + (Kd_deep - Kd_sfc)*(0.5 + atan((|z|-z0)/Delta)/PI)
      !   * `bkgnd_henyey`: Henyey (1986) latitude factor on `kt_bg`/`ks_bg`, floored at
      !     `bkgnd_kd_min`.
      ! Momentum floor under `bkgnd_profile`: `Kv_bg = bkgnd_prandtl * Kd_bg`.
      ! Both off is bit-identical (the scalar floor is used verbatim).
      logical :: bkgnd_profile = .false.
         !! Master switch for the depth-varying Bryan-Lewis background.
         !! Default `.false.` ⇒ `vmix_assemble` uses the scalar
         !! kv_bg/kt_bg/ks_bg floor exactly as before (bit-identical).
      real(wp) :: bkgnd_kd_sfc = 1.0e-5_wp
         !! Surface-asymptote background tracer diffusivity (m^2/s).
         !! MOM6 BRYAN_LEWIS_C2-side default scale.
      real(wp) :: bkgnd_kd_deep = 1.3e-4_wp
         !! Deep-asymptote background tracer diffusivity (m^2/s).
      real(wp) :: bkgnd_z0 = 2500.0_wp
         !! Transition-centre depth (m, positive down) where the profile
         !! reaches the (sfc+deep)/2 midpoint.
      real(wp) :: bkgnd_delta = 222.0_wp
         !! Transition half-width (m): atan argument is (|z|-z0)/Delta.
      real(wp) :: bkgnd_prandtl = -1.0_wp
         !! Background Prandtl number (MOM6 `PRANDTL_BKGND`).  `-1` = off: the momentum
         !! floor is the independent `kv_bg` (bit-identical).  `> 0` gives the floor
         !! `kv_bg + bkgnd_prandtl * kt_background`, with `kt_background` the tracer floor
         !! actually in use (`kt_bg`, or the Henyey `max(bkgnd_kd_min, kt_bg*L(phi))`).
         !! Under `bkgnd_profile` the floor is `bkgnd_prandtl * kd_bg` (no `kv_bg`); an
         !! unset (`<= 0`) value resolves to 1, the historical Bryan-Lewis behaviour.
      logical :: bkgnd_henyey = .false.
         !! Henyey, Wright & Flatte (1986) JGR 91:8487 latitude factor `L(phi)` scaling the
         !! scalar `kt_bg`/`ks_bg`: `kt_floor = max(bkgnd_kd_min, kt_bg * L(phi))`, with `L` from
         !! `geolatT` (`henyey_lat_factor_impl`).  Simplified form of Harrison & Hallberg (2008)
         !! JPO 38:1894 (constant reference `N0`, so no per-step recompute).  Mutually exclusive
         !! with `bkgnd_profile` (fails at configure).  Needs a non-cartesian `grid_config`:
         !! `geolatT` is zero there and the background would collapse to `bkgnd_kd_min`.
         !! Scales the tracer floors only; `kv_bg` is unchanged.  Default `.false.` is
         !! bit-identical.
      real(wp) :: bkgnd_kd_min = -1.0_wp
         !! Minimum background tracer diffusivity (m^2/s) under the Henyey scaling (MOM6
         !! `KD_MIN`): `max(bkgnd_kd_min, kt_bg * L(phi))`, so the floor is not zero at the
         !! equator or the `max_lat` clamp.  Negative = unset, resolved to
         !! `HENYEY_KD_MIN_FRAC * kt_bg`
         !! (MOM6's `0.01*KD`) by `vmix_resolve_kd_min` on every `vmix_assemble` entry.  Read only
         !! when `bkgnd_henyey` is on.
      real(wp) :: bkgnd_henyey_n0_2omega = 20.0_wp
         !! Ratio of the assumed reference buoyancy frequency `N0` to twice
         !! the planetary rotation rate (nondim).  Physically
         !! `N0 >> 2*Omega` always, so this stays well above 1
         !! (configure-time `min=1` guard keeps the internal `acosh`
         !! argument in-domain even under a misconfigured value).
      real(wp) :: bkgnd_henyey_max_lat = 95.0_wp
         !! Latitude (degN) poleward of which the factor is reset to its
         !! equatorial (near-zero) floor.  Deliberately > 90 by default so
         !! the clamp is INERT for any real latitude out of the box; lower
         !! it to activate the optional poleward cutoff.

      ! ---- Convective adjustment (Brunt-Vaisala trigger, CVMix_conv-style) ----
      ! `[ocean.conv]`.  A CONTRIBUTOR that raises kv/kt via max() where
      ! the interior N^2 < n2_thresh, applied strictly below the active
      ! surface boundary layer.  Default off => bit-identical.  See the
      ! module docstring for the D1-D4 divergences from MOM6's
      ! MOM_CVMix_conv and the kd_max interaction.
      logical :: conv_enable = .false.
         !! Master switch.  Requires `use_closure` + thermodynamics
         !! (validated at configure).  Default off => bit-identical.
      real(wp) :: conv_kd = 1.0_wp
         !! Convective tracer diffusivity (m^2/s).  MOM6 `KD_CONV`
         !! default 1.0 -- ~1e5x the background, admissible only because
         !! vdiff is an unconditionally-stable backward-Euler solve.
      real(wp) :: conv_prandtl = 1.0_wp
         !! Kv_conv = conv_prandtl * kd_conv.  MOM6 `PRANDTL_CONV`
         !! default 1.0.
      real(wp) :: conv_n2_thresh = 0.0_wp
         !! Trigger threshold on N^2 (s^-2).  MOM6 `BV_SQR_CONV` default
         !! 0.0.  Strict `<` so an exactly-neutral interface (N^2 == 0)
         !! does not trigger.

      ! ---- Double diffusion (salt fingering + diffusive convection) ----
      ! Not a kv/kt contributor: folded into `vmix_split_kd_heat_salt` (a pre-split ks write
      ! would be clobbered by `ks := kt`), giving `ks = kt_pre + kd_extra_s` and
      ! `kt = kt_pre + kd_extra_t`.  Interior interfaces only, branched on the signed
      ! alpha*dT / beta*dS (never a divided R_rho, which avoids R_rho<=0 and 0/0).  CVMix
      ! closed forms (Large et al. 1994; Marmorino & Caldwell 1976; Kelley 1990).  v1 uses the
      ! constant linear-EOS alpha_T/beta_S from `this%eos`; nonlinear derivatives are deferred.
      logical :: ddiff_enable = .false.
         !! Master switch (MOM6 `USE_CVMIX_DDIFF`).  Requires
         !! thermodynamics (validated at configure).  Default off.
      real(wp) :: ddiff_strat_param_max = 2.55_wp
         !! R_rho salt-fingering cutoff (CVMix `STRAT_PARAM_MAX`).  Above
         !! it fingering diffusivity is zero.
      real(wp) :: ddiff_kappa_s = 1.0e-4_wp
         !! Leading salt-fingering salinity diffusivity K_f (m^2/s,
         !! CVMix `KAPPA_DDIFF_S`).  K_T = 0.7*K_S (0.7 hard-wired).
      real(wp) :: ddiff_exp1 = 1.0_wp
         !! Inner (bracket) exponent of the fingering clamped form
         !! (CVMix `DDIFF_EXP1`).
      real(wp) :: ddiff_exp2 = 3.0_wp
         !! Outer exponent of the fingering clamped form (CVMix
         !! `DDIFF_EXP2`); `exp1=1, exp2=3` is the Large et al. cubic.
      real(wp) :: ddiff_param1 = 0.909_wp
         !! MC76 diffusive-convection exterior coeff (CVMix
         !! `KAPPA_DDIFF_PARAM1`).
      real(wp) :: ddiff_param2 = 4.6_wp
         !! MC76 middle coeff (CVMix `KAPPA_DDIFF_PARAM2`).
      real(wp) :: ddiff_param3 = -0.54_wp
         !! MC76 interior coeff (CVMix `KAPPA_DDIFF_PARAM3`).
      real(wp) :: ddiff_mol_diff = 1.5e-6_wp
         !! Molecular diffusivity scaling the convection branch (m^2/s,
         !! CVMix `MOL_DIFF`) -- the *molecular* value, NOT a background
         !! eddy diffusivity.
      logical :: ddiff_use_k90 = .false.
         !! Diffusive-convection form: `.false.` = Marmorino-Caldwell 1976
         !! (MC76, default), `.true.` = Kelley 1990 (K90).

      ! ---- Diagnostic / prognostic 2D fields (KPP) ----
      real(wp), allocatable :: bl_depth(:, :)
         !! KPP boundary-layer depth (m, positive down).
      real(wp), allocatable :: b0(:, :)
         !! Surface buoyancy flux `B_0` (m^2/s^3) the KPP overlay's
         !! convective scale was built from, persisted per column on the
         !! SECOND pass (the one that uses the freshly-diagnosed
         !! `bl_depth`).  Sign convention matches EPBL's `epbl%b0`:
         !! `> 0` stabilizing (heating / freshening), `< 0` destabilizing
         !! (cooling / salting), and `w_*^3 = max(0, -b0)*bl_depth`.
         !! Diagnostic only — nothing reads it back into the closure; it
         !! exists so the two boundary-layer schemes' surface forcing can
         !! be compared directly (`test_ocean_buoyancy_flux`).  Zero until
         !! the first KPP overlay call.

      ! ---- 3D mixing coefficients on layer interfaces ----
      ! Shape (nx, ny, nz_ml+1); k=1 at the bed, k=nz_ml+1 at the
      ! free surface.  Consumed by the vertical-diffusion solve.
      real(wp), allocatable :: kv(:, :, :)
         !! Momentum (u, v) eddy viscosity at interfaces.
      real(wp), allocatable :: kt(:, :, :)
         !! Temperature eddy diffusivity.
      real(wp), allocatable :: ks(:, :, :)
         !! Salinity eddy diffusivity.

      ! ---- KPP non-local (counter-gradient) transport ----
      ! Interface-located downward flux in tracer-units · m/s.  Only
      ! non-zero inside the BL under destabilizing surface forcing
      ! (B_0 < 0).  Divergence ∂γ/∂z appears as a source in the
      ! tracer-vdiff RHS.  Allocated alongside `kv` / `kt` when
      ! `nz_ml` is supplied; same shape `(nx, ny, nz_ml + 1)`.
      real(wp), allocatable :: gamma_t(:, :, :)
         !! Non-local temperature flux (°C·m/s) at interfaces.
      real(wp), allocatable :: gamma_s(:, :, :)
         !! Non-local salinity flux (PSU·m/s) at interfaces.

      ! ---- Assembly smoothing scratch ----
      ! Double-buffer for the 1-2-1 horizontal smoothing kernel — a
      ! 1-2-1 pass cannot run in place (neighbours must read pre-pass
      ! values).  Allocated in `init` and mapped in `enter_data`
      ! alongside kv/kt so the smoothing kernel never lazy-attaches a
      ! component to an already-mapped parent (that collides with the
      ! present table).  Only read when `kd_smooth_iterations > 0`.
      real(wp), allocatable :: smooth_scratch(:, :, :)
         !! Scratch (nx, ny, nz+1) for one smoothing pass.

      ! ---- C7 Bryan-Lewis background floor field ----
      ! Per-interface tracer-background diffusivity (m^2/s), shape
      ! (nx, ny, nz+1).  Filled by `vmix_bkgnd_fill` (called from
      ! `vmix_assemble`) each stage from the current column thicknesses
      ! when `bkgnd_profile` is on; otherwise never read, and never
      ! allocated: setup builds it (`ensure_kd_bg`) for that knob BEFORE
      ! the slot is mapped (no lazy device attach on a mapped parent).
      real(wp), allocatable :: kd_bg(:, :, :)
         !! Bryan-Lewis depth-profile tracer background (m^2/s) at
         !! interfaces.  kv background floor = bkgnd_prandtl * kd_bg.
   contains
      procedure, non_overridable :: init => ocean_vmix_init
      procedure, non_overridable :: destroy => ocean_vmix_destroy
      procedure, non_overridable :: enter_data => ocean_vmix_enter_data
      procedure, non_overridable :: exit_data => ocean_vmix_exit_data
      procedure, non_overridable :: bytes => ocean_vmix_bytes
      procedure, non_overridable :: seed_backgrounds => vmix_seed_backgrounds
      procedure, non_overridable :: ensure_kd_bg => vmix_ensure_kd_bg
   end type ocean_vmix_t

   ! Position-independent exp/pow/cbrt/atan/acosh/sin (`rdb_sm_*`): the mixing
   ! coefficients must not depend on a column's place in a vectorised loop, or
   ! a decomposed run rounds them differently from one rank.  Constants once
   ! here, bodies in `contains`.
#include "rdb_safe_math_consts.inc"

contains

#include "rdb_vanished_layer.inc"
#include "rdb_safe_math_core.inc"
#include "rdb_safe_math_pow.inc"
#include "rdb_safe_math_trig.inc"
#include "rdb_safe_math_atan.inc"
#include "rdb_safe_math_hyp.inc"

   pure function vmix_interior_closure_is_implemented(code) result(ok)
      !! `.true.` for `VMIX_INTERIOR_PP81` and `VMIX_INTERIOR_NONE` — the
      !! interior closures with a real code path.  `VMIX_INTERIOR_LARGE94`
      !! and `VMIX_INTERIOR_CVMIX` are declared-but-unimplemented
      !! reservations (no kernel); selecting one would leave `kv`/`kt`
      !! stale (no interior mixing at all), so `parse_vmix_interior_closure`
      !! never returns them from an input string and the dispatch in
      !! `vmix_apply_in_stage` refuses them.
      integer, intent(in) :: code
      logical :: ok
      ok = (code == VMIX_INTERIOR_PP81 .or. code == VMIX_INTERIOR_NONE)
   end function vmix_interior_closure_is_implemented

   pure function parse_vmix_interior_closure(name) result(code)
      !! `[ocean.vmix] interior_closure` string to `VMIX_INTERIOR_*` tag:
      !! `"pp81"` (Pacanowski & Philander 1981, default) or `"none"`
      !! (no shear-driven interior closure).  Anything else, including the
      !! reserved `large94`/`cvmix` spellings, returns `-1` so the caller
      !! can fail loud.
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(name))
      case ("pp81")
         code = VMIX_INTERIOR_PP81
      case ("none")
         code = VMIX_INTERIOR_NONE
      case default
         code = -1
      end select
   end function parse_vmix_interior_closure

   pure subroutine vmix_seed_interior_none(grid, this, ms, geolat)
      !! The `interior_closure = "none"` replacement for `vmix_compute_pp81`: seeds the
      !! interior `kv`/`kt` with the background so later contributors add to it.  Rewritten
      !! every stage (else the previous stage's sum would persist), with what `vmix_assemble`'s
      !! floor supplies (Henyey 1986; Harrison & Hallberg 2008):
      !!   scalar:      kt = kt_bg,                     kv = kv_bg
      !!   Henyey:      kt = max(kd_min, kt_bg L(phi)), kv = kv_bg
      !!   Bryan-Lewis: kt = kd_bg(z),                  kv = bkgnd_prandtl kd_bg
      !! With `bkgnd_prandtl > 0` (scalar/Henyey) `kv = bkgnd_prandtl kt + kv_bg`.
      !! `ks` is derived from `kt` afterwards.  Boundary interfaces (k=1, k=nz+1) are zero.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vmix_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in), optional :: geolat(grid%nx_total, grid%ny_total)
         !! T-point latitude (degN); required when `bkgnd_henyey`.

      integer :: nx, ny, nz
      real(wp) :: pr_bl

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      if (this%bkgnd_profile) then
         pr_bl = 1.0_wp
         if (this%bkgnd_prandtl > 0.0_wp) pr_bl = this%bkgnd_prandtl
         call vmix_bkgnd_fill_impl(nx, ny, nz + 1, this%kd_bg, ms%h_layer, &
                                   this%bkgnd_kd_sfc, this%bkgnd_kd_deep, &
                                   this%bkgnd_z0, this%bkgnd_delta)
         call vmix_seed_none_profile_impl(nx, ny, nz + 1, this%kv, this%kt, &
                                          this%kd_bg, pr_bl)
      else if (this%bkgnd_henyey) then
         if (.not. present(geolat)) then
            error stop "vmix_seed_interior_none: bkgnd_henyey requires the geolat "// &
               "argument (thread ocean_metrics_t%geolatT through the caller)"
         end if
         call vmix_seed_none_henyey_impl(nx, ny, nz + 1, this%kv, this%kt, &
                                         this%kv_bg, this%kt_bg, this%bkgnd_prandtl, &
                                         this%bkgnd_henyey_n0_2omega, &
                                         this%bkgnd_henyey_max_lat, &
                                         vmix_resolve_kd_min(this%bkgnd_kd_min, &
                                                             this%kt_bg), geolat)
      else if (this%bkgnd_prandtl > 0.0_wp) then
         call vmix_seed_none_scalar_impl(nx, ny, nz + 1, this%kv, this%kt, &
                                         this%bkgnd_prandtl*this%kt_bg + this%kv_bg, &
                                         this%kt_bg)
      else
         call vmix_seed_none_scalar_impl(nx, ny, nz + 1, this%kv, this%kt, &
                                         this%kv_bg, this%kt_bg)
      end if
   end subroutine vmix_seed_interior_none

   subroutine vmix_background_kt(this, nx, ny, nz, geolat, kt)
      !! Background tracer diffusivity (m2/s) on the BOTTOM interface of each layer, for output: the
      !! constant, its Henyey scaling or the Bryan-Lewis profile, whichever `vmix_assemble` floors with.
      type(ocean_vmix_t), intent(in) :: this
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: geolat(nx, ny)
         !! T-point latitude (degN), read under `bkgnd_henyey` only.
      real(wp), intent(inout) :: kt(nx, ny, nz)

      if (this%bkgnd_profile) then
         call vmix_background_copy_impl(nx, ny, nz, this%kd_bg, kt)
      else
         call vmix_background_scalar_impl(nx, ny, nz, this%kt_bg, this%bkgnd_henyey, &
                                          this%bkgnd_henyey_n0_2omega, this%bkgnd_henyey_max_lat, &
                                          vmix_resolve_kd_min(this%bkgnd_kd_min, this%kt_bg), geolat, kt)
      end if
   end subroutine vmix_background_kt

   pure subroutine vmix_background_copy_impl(nx, ny, nz, kd_bg, kt)
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: kd_bg(nx, ny, nz + 1)
      real(wp), intent(inout) :: kt(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         kt(i, j, k) = kd_bg(i, j, k)
         if (k == 1) kt(i, j, k) = 0.0_wp
      end do
   end subroutine vmix_background_copy_impl

   pure subroutine vmix_background_scalar_impl(nx, ny, nz, kt_bg, henyey, n0_2omega, henyey_max_lat, &
                                               kd_min, geolat, kt)
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: kt_bg
      logical, intent(in) :: henyey
      real(wp), intent(in) :: n0_2omega, henyey_max_lat, kd_min
      real(wp), intent(in) :: geolat(nx, ny)
      real(wp), intent(inout) :: kt(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: hden, val
      hden = henyey_norm_impl(n0_2omega)
      do concurrent(j=1:ny, i=1:nx) local(k, val)
         val = kt_bg
         if (henyey) val = max(kd_min, kt_bg*henyey_lat_factor_core(geolat(i, j), n0_2omega, henyey_max_lat, hden))
         kt(i, j, 1) = 0.0_wp
         do k = 2, nz
            kt(i, j, k) = val
         end do
      end do
   end subroutine vmix_background_scalar_impl

   pure subroutine vmix_seed_none_scalar_impl(nx, ny, nzp1, kv, kt, kv_seed, kt_seed)
      !! Scalar-background seed; boundaries zero.
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      real(wp), intent(in) :: kv_seed, kt_seed

      integer :: i, j, k

      do concurrent(k=1:nzp1, j=1:ny, i=1:nx)
         if (k == 1 .or. k == nzp1) then
            kv(i, j, k) = 0.0_wp
            kt(i, j, k) = 0.0_wp
         else
            kv(i, j, k) = kv_seed
            kt(i, j, k) = kt_seed
         end if
      end do
   end subroutine vmix_seed_none_scalar_impl

   pure subroutine vmix_seed_none_henyey_impl(nx, ny, nzp1, kv, kt, kv_bg, kt_bg, &
                                              prandtl, n0_2omega, henyey_max_lat, &
                                              kd_min, geolat)
      !! Henyey-background seed (see `vmix_seed_interior_none`).
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      real(wp), intent(in) :: kv_bg, kt_bg, prandtl, n0_2omega, henyey_max_lat, kd_min
      real(wp), intent(in) :: geolat(nx, ny)

      integer :: i, j, k
      real(wp) :: kt_floor, kv_floor, lat_fac, hden

      hden = henyey_norm_impl(n0_2omega)

      do concurrent(j=1:ny, i=1:nx) local(kt_floor, kv_floor, k, lat_fac)
         lat_fac = henyey_lat_factor_core(geolat(i, j), n0_2omega, henyey_max_lat, hden)
         kt_floor = max(kd_min, kt_bg*lat_fac)
         kv_floor = kv_bg
         if (prandtl > 0.0_wp) kv_floor = prandtl*kt_floor + kv_bg
         do k = 1, nzp1
            if (k == 1 .or. k == nzp1) then
               kv(i, j, k) = 0.0_wp
               kt(i, j, k) = 0.0_wp
            else
               kv(i, j, k) = kv_floor
               kt(i, j, k) = kt_floor
            end if
         end do
      end do
   end subroutine vmix_seed_none_henyey_impl

   pure subroutine vmix_seed_none_profile_impl(nx, ny, nzp1, kv, kt, kd_bg, prandtl)
      !! Bryan-Lewis seed: kt = kd_bg, kv = prandtl kd_bg; boundaries zero.
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      real(wp), intent(in) :: kd_bg(nx, ny, nzp1)
      real(wp), intent(in) :: prandtl

      integer :: i, j, k

      do concurrent(k=1:nzp1, j=1:ny, i=1:nx)
         if (k == 1 .or. k == nzp1) then
            kv(i, j, k) = 0.0_wp
            kt(i, j, k) = 0.0_wp
         else
            kv(i, j, k) = prandtl*kd_bg(i, j, k)
            kt(i, j, k) = kd_bg(i, j, k)
         end if
      end do
   end subroutine vmix_seed_none_profile_impl

   subroutine ocean_vmix_init(this, grid, nz_ml)
      !! Allocate the kv / kt / ks diffusivity fields at layer interfaces, seeded
      !! `kv = kv_bg` (= pp81_nu_bg) and `kt = ks = kt_bg` (= pp81_kappa_bg) at interior
      !! interfaces; k=1 and k=nz+1 are zeroed (closed BC).  BL fields (`bl_depth`, `gamma_*`)
      !! start at zero.  `vmix_split_kd_heat_salt` derives `ks` from `kt` each stage.
      !! `smooth_scratch` is allocated in `configure_ocean_vmix` only when
      !! `kd_smooth_iterations > 0`, before `ocean_state_enter_data`.
      class(ocean_vmix_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = 1
      if (present(nz_ml)) nz = nz_ml

      allocate (this%kv(nx, ny, nz + 1))
      allocate (this%kt(nx, ny, nz + 1))
      allocate (this%ks(nx, ny, nz + 1))
      ! kv_bg/kt_bg/ks_bg + kv/kt/ks (+ kd_bg once `ensure_kd_bg` built it) seed from pp81_* here
      ! (structural invariant, see `vmix_seed_backgrounds`).  The SAME
      ! call re-derives them after `[ocean.vmix] pp81_*` reaches the
      ! slot at configure — see `rdb_ocean_setup.F90:configure_ocean_lateral`.
      call this%seed_backgrounds()
      allocate (this%bl_depth(nx, ny), source=0.0_wp)
      allocate (this%b0(nx, ny), source=0.0_wp)
      allocate (this%gamma_t(nx, ny, nz + 1), source=0.0_wp)
      allocate (this%gamma_s(nx, ny, nz + 1), source=0.0_wp)

      this%is_init = .true.
   end subroutine ocean_vmix_init

   subroutine vmix_ensure_kd_bg(this)
      !! Build the per-interface Bryan-Lewis background `kd_bg (nx,ny,nz+1)`, seeded to
      !! `pp81_kappa_bg` as `vmix_seed_backgrounds` would, if it does not exist yet.  It is read
      !! only under `bkgnd_profile`, so setup calls this for that knob and nothing else allocates
      !! it (one 3-D interface field saved on every other configuration).  Host side, BEFORE the
      !! slot (or its parent) is mapped: `enter_data` refuses the knob without it.
      class(ocean_vmix_t), intent(inout) :: this
      if (allocated(this%kd_bg)) return
      allocate (this%kd_bg(size(this%kt, 1), size(this%kt, 2), size(this%kt, 3)), &
                source=this%pp81_kappa_bg)
   end subroutine vmix_ensure_kd_bg

   pure subroutine vmix_seed_backgrounds(this, skip_kv)
      !! Seed `kv_bg`/`kt_bg`/`ks_bg` and the `kv`/`kt`/`ks`/`kd_bg` arrays from the
      !! `pp81_nu_bg`/`pp81_kappa_bg` fields, then zero the closed-BC boundary interfaces on
      !! `kv`/`ks`.  Used by both the initial seed and the `[ocean.vmix] pp81_*` config-copy, so
      !! the `vmix_assemble` floor matches the PP81 closure (`kv_bg == pp81_nu_bg`,
      !! `kt_bg == ks_bg == pp81_kappa_bg`).  A bare field copy would leave the floor on the old
      !! background.  Requires the arrays allocated (after `init`).
      class(ocean_vmix_t), intent(inout) :: this
      logical, intent(in), optional :: skip_kv
         !! Default `.false.` = full seed (scalars, `kv`/`kt`/`ks`/`kd_bg`, and the `kv`/`ks`
         !! boundary zero).  The config-copy passes `state%vmix%kv_from_restart`, so `kv` is skipped
         !! only when the restart read found `vmix_kv`: a checkpointed `kv` is carried state
         !! (`visc_rem_precompute` reads the previous stage's `kv`) and re-zeroing its boundary rows
         !! is not provably idempotent, so it is restored verbatim.  `kt`/`ks`/`kd_bg` are never
         !! restart state and always reseed.
      logical :: do_skip_kv
      integer :: nz1

      do_skip_kv = .false.
      if (present(skip_kv)) do_skip_kv = skip_kv

      this%kv_bg = this%pp81_nu_bg
      this%kt_bg = this%pp81_kappa_bg
      this%ks_bg = this%pp81_kappa_bg

      this%kt = this%pp81_kappa_bg
      this%ks = this%pp81_kappa_bg
      if (allocated(this%kd_bg)) this%kd_bg = this%pp81_kappa_bg

      ! Zero the closed-BC boundary interfaces on ks unconditionally (ks
      ! is never restart state).
      nz1 = size(this%ks, 3)
      this%ks(:, :, 1) = 0.0_wp
      this%ks(:, :, nz1) = 0.0_wp

      if (do_skip_kv) return

      this%kv = this%pp81_nu_bg
      this%kv(:, :, 1) = 0.0_wp
      this%kv(:, :, nz1) = 0.0_wp
   end subroutine vmix_seed_backgrounds

   subroutine ocean_vmix_destroy(this)
      class(ocean_vmix_t), intent(inout) :: this
      this%is_init = .false.
      if (allocated(this%bl_depth)) deallocate (this%bl_depth)
      if (allocated(this%b0)) deallocate (this%b0)
      if (allocated(this%kv)) deallocate (this%kv)
      if (allocated(this%kt)) deallocate (this%kt)
      if (allocated(this%ks)) deallocate (this%ks)
      if (allocated(this%gamma_t)) deallocate (this%gamma_t)
      if (allocated(this%gamma_s)) deallocate (this%gamma_s)
      if (allocated(this%smooth_scratch)) deallocate (this%smooth_scratch)
      if (allocated(this%kd_bg)) deallocate (this%kd_bg)
   end subroutine ocean_vmix_destroy

   subroutine ocean_vmix_enter_data(this)
      class(ocean_vmix_t), intent(inout) :: this
      select type (this)
      type is (ocean_vmix_t)
         call ocean_vmix_enter_data_impl(this)
      end select
   end subroutine ocean_vmix_enter_data

   subroutine ocean_vmix_enter_data_impl(this)
      type(ocean_vmix_t), intent(inout) :: this
      if (allocated(this%kv)) then
         !$acc enter data copyin(this%kv)
      end if
      if (allocated(this%kt)) then
         !$acc enter data copyin(this%kt)
      end if
      if (allocated(this%ks)) then
         !$acc enter data copyin(this%ks)
      end if
      if (allocated(this%smooth_scratch)) then
         !$acc enter data copyin(this%smooth_scratch)
      end if
      if (allocated(this%bl_depth)) then
         !$acc enter data copyin(this%bl_depth)
      end if
      if (allocated(this%b0)) then
         !$acc enter data copyin(this%b0)
      end if
      if (allocated(this%gamma_t)) then
         !$acc enter data copyin(this%gamma_t)
      end if
      if (allocated(this%gamma_s)) then
         !$acc enter data copyin(this%gamma_s)
      end if
      ! The Bryan-Lewis field exists only with `bkgnd_profile`, built by `ensure_kd_bg` before
      ! the parent is mapped (a member allocated after its parent's copyin would need a lazy attach).
      if (this%bkgnd_profile .and. .not. allocated(this%kd_bg)) then
         error stop "ocean_vmix_enter_data: bkgnd_profile is on but kd_bg was never built; "// &
            "call vmix%ensure_kd_bg() after setting the knob, before mapping"
      end if
      if (allocated(this%kd_bg)) then
         !$acc enter data copyin(this%kd_bg)
      end if
   end subroutine ocean_vmix_enter_data_impl

   subroutine ocean_vmix_exit_data(this)
      class(ocean_vmix_t), intent(inout) :: this
      select type (this)
      type is (ocean_vmix_t)
         call ocean_vmix_exit_data_impl(this)
      end select
   end subroutine ocean_vmix_exit_data

   subroutine ocean_vmix_exit_data_impl(this)
      type(ocean_vmix_t), intent(inout) :: this
      if (allocated(this%kv)) then
         !$acc exit data delete(this%kv)
      end if
      if (allocated(this%kt)) then
         !$acc exit data delete(this%kt)
      end if
      if (allocated(this%ks)) then
         !$acc exit data delete(this%ks)
      end if
      if (allocated(this%smooth_scratch)) then
         !$acc exit data delete(this%smooth_scratch)
      end if
      if (allocated(this%bl_depth)) then
         !$acc exit data delete(this%bl_depth)
      end if
      if (allocated(this%b0)) then
         !$acc exit data delete(this%b0)
      end if
      if (allocated(this%gamma_t)) then
         !$acc exit data delete(this%gamma_t)
      end if
      if (allocated(this%gamma_s)) then
         !$acc exit data delete(this%gamma_s)
      end if
      if (allocated(this%kd_bg)) then
         !$acc exit data delete(this%kd_bg)
      end if
   end subroutine ocean_vmix_exit_data_impl

   pure subroutine vmix_compute_pp81(grid, this, ms)
      !! Pacanowski-Philander (1981) Richardson-number closure.  Shim over the flat
      !! explicit-shape `vmx_pp81_impl` (an earlier assumed-shape `_impl` cost NVHPC
      !! descriptor memcpys; explicit-shape dummies do not).
      type(hgrid_t), intent(in) :: grid
      type(ocean_vmix_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms

      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      call vmx_pp81_impl(nx, ny, nz, this%pp81_nu_bg, this%pp81_kappa_bg, this%shear2_floor, &
                         this%rho0, this%pp81_alpha, this%pp81_nu0, ms%u_face_x_layer, &
                         ms%v_face_y_layer, ms%h_layer, ms%rho_layer, this%kv, this%kt)
   end subroutine vmix_compute_pp81

   pure subroutine vmx_pp81_impl(nx, ny, nz, pp81_nu_bg, pp81_kappa_bg, shear2_floor, rho0, &
                                 pp81_alpha, pp81_nu0, u_face_x_layer, v_face_y_layer, h_layer, &
                                 rho_layer, kv, kt)
      !! Flat explicit-shape impl of `vmix_compute_pp81` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: pp81_nu_bg, pp81_kappa_bg, shear2_floor, rho0, pp81_alpha, pp81_nu0
      real(wp), intent(in) :: u_face_x_layer(nx + 1, ny, nz), v_face_y_layer(nx, ny + 1, nz)
      real(wp), intent(in) :: h_layer(nx, ny, nz), rho_layer(nx, ny, nz)
      real(wp), intent(inout) :: kv(nx, ny, nz + 1), kt(nx, ny, nz + 1)
      integer :: i, j, k
      real(wp) :: u_km1, v_km1, u_k, v_k
      real(wp) :: du_dz, dv_dz, shear2, dz_face
      real(wp) :: n2, ri, denom, ri_factor

      ! Boundary interfaces: keep them at zero (closed top + bottom).
      do concurrent(j=1:ny, i=1:nx)
         kv(i, j, 1) = 0.0_wp
         kt(i, j, 1) = 0.0_wp
         kv(i, j, nz + 1) = 0.0_wp
         kt(i, j, nz + 1) = 0.0_wp
      end do

      ! Interior interfaces k = 2..nz.  Richardson stability factor
      ! in one pass per (i, j, k).  Loop spans the full (i, j) extent
      ! including walls — face arrays are (nx+1, ny, *) and
      ! (nx, ny+1, *), so i+1 / j+1 reach valid storage.  At closed
      ! walls the face velocities are zero ⇒ shear² floors ⇒ Ri huge
      ! ⇒ same kv as adjacent interior.  A wall-only fallback that
      ! sets kv = pp81_nu_bg breaks horizontal symmetry by O(nu0/denom²)
      ! and seeds a baroclinic-noise instability in stratified
      ! closed basins.
      do concurrent(k=2:nz, j=1:ny, i=1:nx) &
         local(u_km1, v_km1, u_k, v_k, du_dz, dv_dz, &
               shear2, dz_face, n2, ri, denom, ri_factor)
         u_km1 = 0.5_wp*(u_face_x_layer(i, j, k - 1) + u_face_x_layer(i + 1, j, k - 1))
         v_km1 = 0.5_wp*(v_face_y_layer(i, j, k - 1) + v_face_y_layer(i, j + 1, k - 1))
         u_k = 0.5_wp*(u_face_x_layer(i, j, k) + u_face_x_layer(i + 1, j, k))
         v_k = 0.5_wp*(v_face_y_layer(i, j, k) + v_face_y_layer(i, j + 1, k))

         dz_face = 0.5_wp*(h_layer(i, j, k - 1) + h_layer(i, j, k))
         if (dz_face <= 0.0_wp) then
            kv(i, j, k) = pp81_nu_bg
            kt(i, j, k) = pp81_kappa_bg
         else
            du_dz = (u_k - u_km1)/dz_face
            dv_dz = (v_k - v_km1)/dz_face
            shear2 = max(du_dz*du_dz + dv_dz*dv_dz, shear2_floor)

            n2 = -GRAVITY*(rho_layer(i, j, k) - rho_layer(i, j, k - 1))/ &
                 (rho0*dz_face)
            ri = n2/shear2
            denom = 1.0_wp + pp81_alpha*max(ri, 0.0_wp)
            ri_factor = 1.0_wp/(denom*denom)
            kv(i, j, k) = pp81_nu_bg + pp81_nu0*ri_factor
            kt(i, j, k) = pp81_kappa_bg + pp81_nu0*ri_factor/denom
         end if
      end do
   end subroutine vmx_pp81_impl

   subroutine vmix_apply_kpp_overlay(grid, this, ms, ss, sf)
      !! Host-side shim over `vmix_kpp_overlay_impl`, same signature.  Picks the SW
      !! irradiance source on the host (`sf%sw_from_qsw`): `q_sw` exists only under
      !! `use_components`, which `validate_config` forces when `sw_source="q_sw"`.
      !! `sf%has_sw` is the `sw_active` gate (false gives the legacy `B_0`, bit-for-bit).
      !!
      !! Also dereferences the surface T/S (`ms%tracers(t)%c`) here, on the host, and passes
      !! the flat arrays as explicit-shape dummies (array-of-derived-type device rule).  They
      !! are passed unconditionally: a host-gated call costs even when the branch is not taken.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vmix_t), intent(inout) :: this
      type(multilayer_state_t), intent(in), target :: ms
      type(ocean_surface_stress_t), intent(in) :: ss
      type(ocean_surface_flux_t), intent(in) :: sf
      real(wp), pointer, contiguous :: s_rho(:, :, :)

      call density_salinity(ms, s_rho)
      if (sf%sw_from_qsw) then
         call vmix_kpp_overlay_impl(grid, this, ms, ss, sf, &
                                    grid%nx_total, grid%ny_total, ms%nz_ml, sf%sw_net, &
                                    ms%tracers(ms%idx_temperature)%c, &
                                    s_rho, &
                                    sf%has_sw, sf%sw_pen_frac, sf%sw_band_ratio, &
                                    sf%sw_zeta1, sf%sw_zeta2, this%kpp_sw_method, &
                                    sf%sw_chl, sf%sw_nb, sf%sw_frac, sf%sw_kappa)
      else
         call vmix_kpp_overlay_impl(grid, this, ms, ss, sf, &
                                    grid%nx_total, grid%ny_total, ms%nz_ml, sf%Q_heat, &
                                    ms%tracers(ms%idx_temperature)%c, &
                                    s_rho, &
                                    sf%has_sw, sf%sw_pen_frac, sf%sw_band_ratio, &
                                    sf%sw_zeta1, sf%sw_zeta2, this%kpp_sw_method, &
                                    sf%sw_chl, sf%sw_nb, sf%sw_frac, sf%sw_kappa)
      end if
   end subroutine vmix_apply_kpp_overlay

   pure subroutine vmix_kpp_overlay_impl(grid, this, ms, ss, sf, &
                                         nx_arg, ny_arg, nz_arg, sw_src, &
                                         temp_h, salt_h, sw_active, &
                                         sw_pen_frac, sw_R, sw_zeta1, sw_zeta2, &
                                         sw_method, sw_chl, sw_nb, sw_frac, sw_kappa)
      !! KPP boundary-layer overlay on `this%kv`/`this%kt`: shear `u_*`, convective `w_*`, V_t^2.
      !! Langmuir/Stokes enhancement is not implemented.  Pass 1 finds h_b per column by a top-down
      !! bulk-Ri sweep, `Ri_bulk = (B_ref - B)(z - z_ref)/max(|V - V_ref|^2 + V_t^2, shear2_floor)`,
      !! interpolated at the first `ri_crit` crossing; V_t^2 (LMD94 eq 23) uses lagged `bl_depth`.
      !! Pass 2 adds `kv_kpp = h_b w_s G(sigma)` by `max`, for d < h_b, with sigma = d/h_b,
      !! G = sigma (1-sigma)^2, `w_s = sqrt(u_*^2 + w_*^2)`, `u_* = sqrt(|tau|/rho_0)`,
      !! `w_* = max(0, -B_0 h_b)^(1/3)`, `B_0 = (g/rho_0)(alpha_T F_T - beta_S F_S)` (the `1/rho_0`
      !! is load-bearing).  With `sw_active`, `B_0` uses the SW absorbed in the BL (a no-op under
      !! net heating).  `sf` is required.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vmix_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      type(ocean_surface_stress_t), intent(in) :: ss
      type(ocean_surface_flux_t), intent(in) :: sf
      integer, intent(in) :: nx_arg, ny_arg, nz_arg
         !! Grid extents — declared before `sw_src` (decl-order hook).
      real(wp), intent(in) :: sw_src(nx_arg, ny_arg)
         !! Caller-selected irradiance source (`sf%Q_heat` or `sf%q_sw`),
         !! explicit-shape (per-RK2-stage kernel: no assumed-shape waiver).
      real(wp), intent(in) :: temp_h(nx_arg, ny_arg, nz_arg)
         !! The temperature concentration (degC), flattened off the
         !! registry by the shim.  Read ONLY under
         !! `buoyancy_coeffs == BUOY_COEFFS_EOS`, and only at the surface layer
         !! `k_sfc` (the first live layer at or below `nz`).
      real(wp), intent(in) :: salt_h(nx_arg, ny_arg, nz_arg)
         !! The salinity concentration (PSU).  Same contract.
      logical, intent(in) :: sw_active
         !! Host-side `sf%has_sw` gate — false ⇒ `B_0` uses the unmodified
         !! legacy source line (bit-identity).
      real(wp), intent(in) :: sw_pen_frac, sw_R, sw_zeta1, sw_zeta2
         !! Two-band SW parameters (from `sf`), by value.
      integer, intent(in) :: sw_method
         !! `KPP_SW_ALL` | `KPP_SW_MXL` | `KPP_SW_LV1`.
      logical, intent(in) :: sw_chl
         !! Host-side `sf%sw_chl` gate -- true selects the N-band
         !! transmission (`sw_frac`/`sw_kappa`), false the two-band line.
      integer, intent(in) :: sw_nb
      real(wp), intent(in) :: sw_frac(sw_nb)
      real(wp), intent(in) :: sw_kappa(nx_arg, ny_arg, sw_nb)

      integer :: nx, ny, nz
      real(wp) :: p_buoy_ref

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      ! E4: `B_0` is a surface flux, so the alpha/beta pressure is taken at the column top:
      !   * `[ocean.psurf] in_eos` on: `ms%p_top(i,j)`, the ice/atmospheric load (Pa).
      !   * off: `eos%p_ref`, the pressure `ms%rho_layer` is referenced to, so alpha matches it.
      ! Gated on `in_eos`, not `p_top /= 0` (a cavity fills `p_top` regardless).  The select is
      ! on a domain-uniform logical.  alpha is not a density, so the `rho_layer` no-horizontal-
      ! variation contract (`multilayer_state_t%p_top`) does not apply.
      p_buoy_ref = this%eos%p_ref

      ! Surface buoyancy flux B_0 is computed PER COLUMN inside the
      ! BL-depth loop from the 2D flux fields (A7): identical arithmetic
      ! per column to the old host scalar when the fields are constant
      ! (bitwise), spatially varying when data-override fills them.

      call vmx_kpp_impl(nx, ny, nz, sw_nb, sw_src, temp_h, salt_h, sw_active, sw_pen_frac, sw_R, &
                        sw_zeta1, sw_zeta2, sw_method, sw_chl, sw_frac, sw_kappa, p_buoy_ref, &
                        this%eos, this%eos%alpha_T, this%eos%beta_S, sf%cp, this%rho0, &
                        this%c_vt2, this%ri_crit, this%shear2_floor, this%buoyancy_coeffs, &
                        this%p_top_in_eos, this%cs_nonlocal, ms%h_layer, ms%u_face_x_layer, &
                        ms%v_face_y_layer, ms%rho_layer, ms%p_top, ss%stress_mag, ss%stress_shelf, &
                        sf%Q_heat, sf%Q_salt, this%bl_depth, this%b0, this%kv, this%kt, &
                        this%gamma_t, this%gamma_s)
   end subroutine vmix_kpp_overlay_impl

   pure subroutine vmx_kpp_impl(nx, ny, nz, sw_nb, sw_src, temp_h, salt_h, sw_active, sw_pen_frac, &
                                sw_R, sw_zeta1, sw_zeta2, sw_method, sw_chl, sw_frac, sw_kappa, &
                                p_buoy_ref, eos, alpha_T, beta_S, cp, rho0, c_vt2, ri_crit, &
                                shear2_floor, buoyancy_coeffs, p_top_in_eos, cs_nonlocal, h_layer, &
                                u_face_x_layer, v_face_y_layer, rho_layer, p_top, stress_mag, &
                                stress_shelf, Q_heat, Q_salt, bl_depth, b0, kv, kt, gamma_t, gamma_s)
      !! Flat explicit-shape impl of `vmix_kpp_overlay_impl` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components): Passes 1-2.  `eos` is a flat POD
      !! (no allocatable component), so it is passed whole.
      integer, intent(in) :: nx, ny, nz, sw_nb
      real(wp), intent(in) :: sw_src(nx, ny), temp_h(nx, ny, nz), salt_h(nx, ny, nz)
      logical, intent(in) :: sw_active
      real(wp), intent(in) :: sw_pen_frac, sw_R, sw_zeta1, sw_zeta2
      integer, intent(in) :: sw_method
      logical, intent(in) :: sw_chl
      real(wp), intent(in) :: sw_frac(sw_nb), sw_kappa(nx, ny, sw_nb)
      real(wp), intent(in) :: p_buoy_ref
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: alpha_T, beta_S, cp, rho0, c_vt2, ri_crit, shear2_floor
      integer, intent(in) :: buoyancy_coeffs
      logical, intent(in) :: p_top_in_eos
      real(wp), intent(in) :: cs_nonlocal
      real(wp), intent(in) :: h_layer(nx, ny, nz), u_face_x_layer(nx + 1, ny, nz)
      real(wp), intent(in) :: v_face_y_layer(nx, ny + 1, nz), rho_layer(nx, ny, nz), p_top(nx, ny)
      real(wp), intent(in) :: stress_mag(nx, ny), stress_shelf(nx, ny), Q_heat(nx, ny), Q_salt(nx, ny)
      real(wp), intent(inout) :: bl_depth(nx, ny), b0(nx, ny)
      real(wp), intent(inout) :: kv(nx, ny, nz + 1), kt(nx, ny, nz + 1)
      real(wp), intent(inout) :: gamma_t(nx, ny, nz + 1), gamma_s(nx, ny, nz + 1)
      integer :: i, j, k, k_sfc
      real(wp) :: tau_mag, u_star
      real(wp) :: B_0, wstar3, w_star, w_s
      real(wp) :: u_ref, v_ref, b_ref, d_centre_ref
      real(wp) :: u_k, v_k, b_k, d_centre_k, d_running
      real(wp) :: shear2, ri_bulk, ri_prev, d_prev
      real(wp) :: delta_d, frac, denom, h_b
      real(wp) :: sigma, g_shape, kv_kpp, d_face_k
      real(wp) :: q_T_kin, q_S_kin, gamma_factor
      real(wp) :: h_b_lagged, wstar3_lagged, w_s_col
      real(wp) :: delta_b, n_brunt, vt2
      real(wp) :: q_bl
      real(wp) :: a_buoy, b_buoy, t_sfc, s_sfc, h_sfc, p_buoy
      logical :: crossing_found
      logical :: destabilizing

      ! Zero γ before re-populating.
      do concurrent(k=1:nz + 1, j=1:ny, i=1:nx)
         gamma_t(i, j, k) = 0.0_wp
         gamma_s(i, j, k) = 0.0_wp
      end do

      ! ---- Pass 1: per-column BL depth ----
      do concurrent(j=1:ny, i=1:nx) &
         local(k, k_sfc, u_ref, v_ref, b_ref, d_centre_ref, &
               u_k, v_k, b_k, d_centre_k, &
               shear2, ri_bulk, ri_prev, d_prev, &
               delta_d, frac, denom, h_b, crossing_found, &
               tau_mag, u_star, &
               h_b_lagged, wstar3_lagged, w_s_col, &
               delta_b, n_brunt, vt2, B_0, destabilizing, q_T_kin, q_S_kin, q_bl, &
               a_buoy, b_buoy, t_sfc, s_sfc, h_sfc, p_buoy)
         ! The surface layer is the first LIVE one at or below `nz`: a top
         ! layer that has collapsed (h <= H_VANISHED) carries no water, a
         ! zero velocity and the reference density, so it is no surface
         ! reference.  `k_sfc == nz` whenever the top layer is live.
         k_sfc = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, nz)
         u_ref = 0.5_wp*(u_face_x_layer(i, j, k_sfc) + u_face_x_layer(i + 1, j, k_sfc))
         v_ref = 0.5_wp*(v_face_y_layer(i, j, k_sfc) + v_face_y_layer(i, j + 1, k_sfc))
         b_ref = -GRAVITY*rho_layer(i, j, k_sfc)/rho0
         d_centre_ref = 0.5_wp*h_layer(i, j, k_sfc)

         ! |tau| is `stress_mag + stress_shelf`: under an ice shelf the wind is masked out of `tau`
         ! and the BL is driven by the ice-ocean stress in `stress_shelf`.  The supports are
         ! disjoint, so the sum is the total momentum flux (`stress_shelf` is zero without a
         ! cavity; `x + 0.0` is `x` bit-for-bit).  See `rdb_ocean_surface_stress`.
         tau_mag = stress_mag(i, j) + stress_shelf(i, j)
         u_star = sqrt(tau_mag/rho0)
         h_b_lagged = bl_depth(i, j)
         ! B_0 charges only the SW absorbed inside the (lagged) BL depth:
         !   Q_bl = Q_heat - I0·T(h_b)  (MXL_SW).  Gated on sw_active so
         !   sw_pen_frac=0 keeps the unmodified legacy source line.
         if (sw_active) then
            q_bl = Q_heat(i, j)
            if (sw_chl) then
               ! Chlorophyll N-band scheme (Manizza et al. 2005): the same
               ! per-column band opacities the deposition kernel uses.
               if (sw_method == KPP_SW_MXL) then
                  q_bl = q_bl - sw_pen_frac*sw_src(i, j)* &
                         sw_transmission_nb(h_b_lagged, i, j, nx, ny, sw_nb, sw_kappa, sw_frac)
               else if (sw_method == KPP_SW_LV1) then
                  q_bl = q_bl - sw_pen_frac*sw_src(i, j)* &
                         sw_transmission_nb(h_layer(i, j, k_sfc), i, j, nx, ny, sw_nb, &
                                            sw_kappa, sw_frac)
               end if
            else if (sw_method == KPP_SW_MXL) then
               q_bl = q_bl - sw_pen_frac*sw_src(i, j)* &
                      sw_transmission(h_b_lagged, sw_R, sw_zeta1, sw_zeta2)
            else if (sw_method == KPP_SW_LV1) then
               q_bl = q_bl - sw_pen_frac*sw_src(i, j)* &
                      sw_transmission(h_layer(i, j, k_sfc), sw_R, sw_zeta1, sw_zeta2)
            end if
            q_T_kin = q_bl/(rho0*cp)
         else
            q_T_kin = Q_heat(i, j)/(rho0*cp)
         end if
         q_S_kin = Q_salt(i, j)/rho0
         ! E4 — α/β for B_0.  CONSTANT reproduces the pre-knob line
         ! byte-for-byte (the multiply is on the same two handle members,
         ! via a local, which is an FP no-op); EOS evaluates the ACTIVE
         ! equation of state at this column's surface (T, S) and at the
         ! top-of-column pressure.  A vanished surface layer has no
         ! meaningful (T, S), so it keeps the constants rather than
         ! dividing by ~0 — `H_VANISHED` (dynamic-vanish), not
         ! `H_DIV_EPS`, because that is a real skip, not 1/0 armour.
         a_buoy = alpha_T
         b_buoy = beta_S
         if (buoyancy_coeffs == BUOY_COEFFS_EOS) then
            h_sfc = h_layer(i, j, k_sfc)
            ! falls back to the CONSTANT `eos%alpha_T`/`beta_S`, not to a zero
            ! concentration: a vanished surface layer must not hand the
            ! buoyancy flux fresh / 0 degC coefficients.
            if (h_sfc > H_VANISHED) then
               t_sfc = temp_h(i, j, k_sfc)
               s_sfc = salt_h(i, j, k_sfc)
               p_buoy = p_buoy_ref
               if (p_top_in_eos) p_buoy = p_top(i, j)
               call eos_buoyancy_coeffs(eos, t_sfc, s_sfc, p_buoy, &
                                        a_buoy, b_buoy)
            end if
         end if
         B_0 = kpp_surface_buoyancy_flux(a_buoy, b_buoy, rho0, &
                                         q_T_kin, q_S_kin)
         destabilizing = (B_0 < 0.0_wp)
         wstar3_lagged = max(0.0_wp, -B_0)*h_b_lagged
         w_s_col = sqrt(u_star*u_star + rdb_sm_cbrt(wstar3_lagged)**2)

         ri_prev = 0.0_wp
         d_prev = d_centre_ref
         h_b = 0.0_wp
         crossing_found = .false.

         d_centre_k = d_centre_ref
         do k = k_sfc - 1, 1, -1
            if (.not. crossing_found) then
               d_centre_k = d_centre_k + 0.5_wp*(h_layer(i, j, k + 1) + h_layer(i, j, k))
               u_k = 0.5_wp*(u_face_x_layer(i, j, k) + u_face_x_layer(i + 1, j, k))
               v_k = 0.5_wp*(v_face_y_layer(i, j, k) + v_face_y_layer(i, j + 1, k))
               b_k = -GRAVITY*rho_layer(i, j, k)/rho0

               delta_d = d_centre_k - d_centre_ref
               delta_b = b_ref - b_k

               n_brunt = sqrt(max(0.0_wp, delta_b/delta_d))
               vt2 = (c_vt2/ri_crit)*d_centre_k*n_brunt*w_s_col

               shear2 = max((u_k - u_ref)*(u_k - u_ref) + (v_k - v_ref)*(v_k - v_ref) + vt2, &
                            shear2_floor)
               ri_bulk = delta_b*delta_d/shear2

               if (ri_bulk >= ri_crit) then
                  denom = ri_bulk - ri_prev
                  if (abs(denom) > 1.0e-12_wp) then
                     frac = (ri_crit - ri_prev)/denom
                  else
                     frac = 0.5_wp
                  end if
                  h_b = d_prev + frac*(d_centre_k - d_prev)
                  crossing_found = .true.
               end if

               ri_prev = ri_bulk
               d_prev = d_centre_k
            end if
         end do

         if (.not. crossing_found) then
            h_b = 0.0_wp
            do k = 1, k_sfc
               h_b = h_b + h_layer(i, j, k)
            end do
         end if

         bl_depth(i, j) = h_b
      end do

      ! ---- Pass 2: overlay kv_kpp inside the BL ----
      do concurrent(j=1:ny, i=1:nx) &
         local(k, k_sfc, d_running, d_face_k, sigma, g_shape, kv_kpp, h_b, &
               tau_mag, u_star, &
               wstar3, w_star, w_s, gamma_factor, B_0, destabilizing, &
               q_T_kin, q_S_kin, q_bl, &
               a_buoy, b_buoy, t_sfc, s_sfc, h_sfc, p_buoy)
         ! PR-12 dedup + the ice-shelf stress — see Pass 1's comment.
         k_sfc = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, nz)
         tau_mag = stress_mag(i, j) + stress_shelf(i, j)
         u_star = sqrt(tau_mag/rho0)
         h_b = bl_depth(i, j)
         ! B_0 charges only the SW absorbed inside the (current) BL depth
         !   Q_bl = Q_heat - I0·T(h_b)  (MXL_SW).  See Pass 1.  Gated on
         !   sw_active so sw_pen_frac=0 keeps the legacy source line.
         if (sw_active) then
            q_bl = Q_heat(i, j)
            if (sw_chl) then
               ! Chlorophyll N-band scheme (Manizza et al. 2005): the same
               ! per-column band opacities the deposition kernel uses.
               if (sw_method == KPP_SW_MXL) then
                  q_bl = q_bl - sw_pen_frac*sw_src(i, j)* &
                         sw_transmission_nb(h_b, i, j, nx, ny, sw_nb, sw_kappa, sw_frac)
               else if (sw_method == KPP_SW_LV1) then
                  q_bl = q_bl - sw_pen_frac*sw_src(i, j)* &
                         sw_transmission_nb(h_layer(i, j, k_sfc), i, j, nx, ny, sw_nb, &
                                            sw_kappa, sw_frac)
               end if
            else if (sw_method == KPP_SW_MXL) then
               q_bl = q_bl - sw_pen_frac*sw_src(i, j)* &
                      sw_transmission(h_b, sw_R, sw_zeta1, sw_zeta2)
            else if (sw_method == KPP_SW_LV1) then
               q_bl = q_bl - sw_pen_frac*sw_src(i, j)* &
                      sw_transmission(h_layer(i, j, k_sfc), sw_R, sw_zeta1, sw_zeta2)
            end if
            q_T_kin = q_bl/(rho0*cp)
         else
            q_T_kin = Q_heat(i, j)/(rho0*cp)
         end if
         q_S_kin = Q_salt(i, j)/rho0
         ! E4 — same α/β selection as pass 1; see its comment block.
         a_buoy = alpha_T
         b_buoy = beta_S
         if (buoyancy_coeffs == BUOY_COEFFS_EOS) then
            h_sfc = h_layer(i, j, k_sfc)
            ! falls back to the CONSTANT `eos%alpha_T`/`beta_S`, not to a zero
            ! concentration: a vanished surface layer must not hand the
            ! buoyancy flux fresh / 0 degC coefficients.
            if (h_sfc > H_VANISHED) then
               t_sfc = temp_h(i, j, k_sfc)
               s_sfc = salt_h(i, j, k_sfc)
               p_buoy = p_buoy_ref
               if (p_top_in_eos) p_buoy = p_top(i, j)
               call eos_buoyancy_coeffs(eos, t_sfc, s_sfc, p_buoy, &
                                        a_buoy, b_buoy)
            end if
         end if
         B_0 = kpp_surface_buoyancy_flux(a_buoy, b_buoy, rho0, &
                                         q_T_kin, q_S_kin)
         b0(i, j) = B_0
         destabilizing = (B_0 < 0.0_wp)
         wstar3 = max(0.0_wp, -B_0)*h_b
         w_star = rdb_sm_cbrt(wstar3)
         w_s = sqrt(u_star*u_star + w_star*w_star)
         if (h_b > 0.0_wp .and. w_s > 0.0_wp) then
            d_running = 0.0_wp
            ! Depth is counted from the first live layer, and the overlay
            ! (kv/kt/gamma) is written only at interfaces at or below it:
            ! interfaces above a collapsed top layer stay untouched, so the
            ! non-local flux closes at the live surface layer's top.
            do k = k_sfc, 1, -1
               d_running = d_running + h_layer(i, j, k)
               d_face_k = d_running
               if (k > 1 .and. d_face_k < h_b) then
                  sigma = d_face_k/h_b
                  g_shape = sigma*(1.0_wp - sigma)*(1.0_wp - sigma)
                  kv_kpp = h_b*w_s*g_shape
                  kv(i, j, k) = max(kv(i, j, k), kv_kpp)
                  kt(i, j, k) = max(kt(i, j, k), kv_kpp)
                  if (destabilizing) then
                     gamma_factor = cs_nonlocal*g_shape
                     gamma_t(i, j, k) = gamma_factor*q_T_kin
                     gamma_s(i, j, k) = gamma_factor*q_S_kin
                  end if
               end if
            end do
         end if
      end do
   end subroutine vmx_kpp_impl

   pure function kpp_surface_buoyancy_flux(alpha_T, beta_S, rho0, q_T_kin, q_S_kin) &
      result(b0)
      !! Surface buoyancy flux for the KPP convective scale:
      !!   `B_0 = (g/rho_0)(alpha_T F_T - beta_S F_S)`.
      !! `alpha_T` / `beta_S` are DIMENSIONAL linear-EOS sensitivities of
      !! `rho = rho_0 + beta_S (S - S_ref) - alpha_T (T - T_ref)` (kg m^-3 per degC / psu), not the
      !! fractional `(1/rho) d rho/dT`.  The `1/rho_0` is therefore required (dropping it makes
      !! `B_0` ~1035x too large).  A fractional `alpha_T/rho_0` needs `rho0 = 1` and agrees exactly.
      !! `q_T_kin = Q_heat/(rho_0 cp)` [K m/s] and `q_S_kin = Q_salt/rho_0` [psu m/s] are the
      !! kinematic fluxes, with penetrating SW already charged by the caller.  `b0 > 0` is
      !! stabilizing.  Same quantity as EPBL's `b0`, equal to round-off only.
      !$acc routine seq
      real(wp), intent(in) :: alpha_T, beta_S
         !! Dimensional linear-EOS sensitivities (kg/m^3 per degC / psu).
      real(wp), intent(in) :: rho0
         !! Boussinesq reference density (kg/m^3).
      real(wp), intent(in) :: q_T_kin, q_S_kin
         !! Kinematic surface heat / salt fluxes (K m/s, psu m/s).
      real(wp) :: b0

      b0 = (GRAVITY/rho0)*(alpha_T*q_T_kin - beta_S*q_S_kin)
   end function kpp_surface_buoyancy_flux

   pure function parse_kpp_sw_method(name) result(tag)
      !! Map the `[ocean.thermo] kpp_sw_method` string to a
      !! `KPP_SW_*` tag; `-1` for an unrecognised string (fail-loud at
      !! `validate_config`).
      character(len=*), intent(in) :: name
      integer :: tag
      select case (trim(name))
      case ("all_sw")
         tag = KPP_SW_ALL
      case ("mxl_sw")
         tag = KPP_SW_MXL
      case ("lv1_sw")
         tag = KPP_SW_LV1
      case default
         tag = -1
      end select
   end function parse_kpp_sw_method

   pure function parse_buoyancy_coeffs(name) result(tag)
      !! Map the `[ocean.vmix] buoyancy_coeffs` string to a
      !! `BUOY_COEFFS_*` tag; `BUOY_COEFFS_INVALID` for an unrecognised
      !! string, which `configure_ocean_vmix` turns into a fail-loud abort
      !! (never a silent fallback to the constants).  The accepted set
      !! must match the `nml_enum allowed=` list in `register_ocean_vmix`.
      character(len=*), intent(in) :: name
      integer :: tag
      select case (trim(name))
      case ("constant")
         tag = BUOY_COEFFS_CONSTANT
      case ("eos")
         tag = BUOY_COEFFS_EOS
      case default
         tag = BUOY_COEFFS_INVALID
      end select
   end function parse_buoyancy_coeffs

   pure function kpp_sw_method_is_implemented(name) result(ok)
      !! Fail-loud predicate for `kpp_sw_method` — `validate_config`
      !! aborts on any string this rejects.
      character(len=*), intent(in) :: name
      logical :: ok
      ok = (parse_kpp_sw_method(name) > 0)
   end function kpp_sw_method_is_implemented

   pure subroutine vmix_apply_nonlocal_tendencies(grid, this, ms, dt)
      !! KPP non-local (counter-gradient) tracer transport (Large, McWilliams & Doney 1994
      !! eq. 20) from `vmix_apply_kpp_overlay`, in flux form: `h(k) dc(k) = dt (F(k+1) - F(k))`,
      !! with `gamma_t`/`gamma_s` the kinematic flux at each interface (`k+1` above layer `k`).
      !! Column-conserving only if every layer takes its share: `gamma` vanishes at the bed and
      !! surface, and faces next to a vanished layer are closed (zero), as in `hdiff`, since a
      !! vanished layer refuses deposits (`rdb_conc_add_source`).  Bit-identical when no layer
      !! vanishes.  No-op when `gamma` is zero.  Touches T, S and the pseudo-salt mirror (takes
      !! `gamma_s`); other passive tracers are diffusive only under KPP.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vmix_t), intent(in) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt

      integer :: nx, ny, nz, it_T, it_S, it_ps

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      it_T = ms%idx_temperature
      it_S = ms%idx_salinity
      it_ps = ms%idx_pseudo_salt

      if (it_T > 0) then
         call vmx_nonlocal_impl(nx, ny, nz, dt, this%gamma_t, ms%h_layer, ms%tracers(it_T)%c)
      end if
      if (it_S > 0) then
         call vmx_nonlocal_impl(nx, ny, nz, dt, this%gamma_s, ms%h_layer, ms%tracers(it_S)%c)
      end if
      ! Pseudo-salt mirror: identical gamma_s expression, identical dt and
      ! identical face closure (§5.4.2) — `it_ps` is a HOST scalar hoisted
      ! above, exactly like `it_T`/`it_S`, so this is legal inside
      ! `do concurrent`.
      if (it_ps > 0) then
         call vmx_nonlocal_impl(nx, ny, nz, dt, this%gamma_s, ms%h_layer, ms%tracers(it_ps)%c)
      end if
   end subroutine vmix_apply_nonlocal_tendencies

   pure subroutine vmx_nonlocal_impl(nx, ny, nz, dt, gamma, h_layer, c)
      !! Flat explicit-shape impl of `vmix_apply_nonlocal_tendencies` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components): one tracer `c` with its
      !! interface flux `gamma` (`gamma_t` for T, `gamma_s` for S and the pseudo-salt mirror).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: gamma(nx, ny, nz + 1), h_layer(nx, ny, nz)
      real(wp), intent(inout) :: c(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: f_up, f_dn

      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(f_up, f_dn)
         f_up = 0.0_wp
         f_dn = 0.0_wp
         if (k < nz) f_up = nonlocal_face_flux(gamma(i, j, k + 1), &
                                               h_layer(i, j, k), h_layer(i, j, k + 1))
         if (k > 1) f_dn = nonlocal_face_flux(gamma(i, j, k), &
                                              h_layer(i, j, k - 1), h_layer(i, j, k))
         c(i, j, k) = rdb_conc_add_source(c(i, j, k), h_layer(i, j, k), &
                                          dt*(f_up - f_dn))
      end do
   end subroutine vmx_nonlocal_impl

   pure function nonlocal_face_flux(gamma, h_below, h_above) result(flux)
      !$acc routine seq
      !! The KPP non-local flux carried by one interior interface: `gamma`
      !! when BOTH adjacent layers are live (`h > H_VANISHED`), zero
      !! otherwise.  A vanished layer refuses deposits
      !! (`rdb_conc_add_source`), so an interface open onto it would drop
      !! that layer's share of the divergence and break column
      !! conservation; closing it keeps `Σ h·Δc = 0` exactly.
      real(wp), intent(in) :: gamma
         !! Non-local flux at the interface (tracer units · m/s).
      real(wp), intent(in) :: h_below
         !! Thickness (m) of the layer below the interface.
      real(wp), intent(in) :: h_above
         !! Thickness (m) of the layer above the interface.
      real(wp) :: flux
      if (h_below > H_VANISHED .and. h_above > H_VANISHED) then
         flux = gamma
      else
         flux = 0.0_wp
      end if
   end function nonlocal_face_flux

   pure subroutine vmix_add_kv_ml_invz2(grid, this, ms)
      !! Augment `this%kv` with the near-surface viscosity `kv_extra(z) = kv_ml_invz2 (hmix_fixed /
      !! max(z, dz_min))^2`, `z` the interface depth below the surface, active for `z < hmix_fixed`.
      !! Momentum only (`kt` is not touched).  `kv(:,:,k)` sits at the bottom of layer k; the top
      !! interface `k = nz+1` stays zero.  No-op when `kv_ml_invz2 <= 0`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vmix_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms

      integer :: nx, ny, nz
      real(wp) :: hmix, dz_min_safe, hmix_sq

      if (this%kv_ml_invz2 <= 0.0_wp) return
      if (this%hmix_fixed <= 0.0_wp) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      hmix = this%hmix_fixed
      hmix_sq = hmix*hmix

      ! Floor on `z` to prevent the 1/z² profile from diverging right
      ! under the surface.  Half a target layer thickness is a safe,
      ! grid-resolved minimum.
      dz_min_safe = 0.5_wp*hmix/real(max(nz, 1), wp)

      ! Interior interfaces: k = nz (surface-most) down to k = 2.
      ! The depth of interface k below the surface is the cumulative
      ! thickness of layers nz, nz-1, ..., k.
      call vmx_kv_ml_invz2_impl(nx, ny, nz, this%kv_ml_invz2, hmix, hmix_sq, dz_min_safe, ms%h_layer, &
                                this%kv)
   end subroutine vmix_add_kv_ml_invz2

   pure subroutine vmx_kv_ml_invz2_impl(nx, ny, nz, kv_ml_invz2, hmix, hmix_sq, dz_min_safe, h_layer, kv)
      !! Flat explicit-shape impl of `vmix_add_kv_ml_invz2` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: kv_ml_invz2, hmix, hmix_sq, dz_min_safe
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(inout) :: kv(nx, ny, nz + 1)
      integer :: i, j, k
      real(wp) :: kv_extra, z

      do concurrent(j=1:ny, i=1:nx) local(k, z, kv_extra)
         z = 0.0_wp
         do k = nz, 2, -1
            z = z + h_layer(i, j, k)
            if (z >= hmix) exit
            kv_extra = kv_ml_invz2*hmix_sq/(max(z, dz_min_safe)**2)
            kv(i, j, k) = kv(i, j, k) + kv_extra
         end do
      end do
   end subroutine vmx_kv_ml_invz2_impl

   pure subroutine vmix_apply_convection(grid, this, ms, bl_depth)
      !! Brunt-Vaisala-triggered convective adjustment -- a CONTRIBUTOR
      !! into kv/kt (see the module docstring for the full physics and
      !! the D1-D4 divergences from MOM6's `MOM_CVMix_conv`).  Early-
      !! returns when `conv_enable` is off (bit-identical).  `bl_depth`
      !! (m, positive down) is the caller's active surface-boundary-layer
      !! depth: pass `this%bl_depth` under KPP / no BL scheme, `epbl%mld`
      !! under EPBL -- both are permanently-zero, device-resident fields
      !! when their owning scheme is off, so either is a free "no BL
      !! scheme -> mask nothing" default (`z_int(k) >= 0` for every
      !! interior interface).
      type(hgrid_t), intent(in) :: grid
      type(ocean_vmix_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: bl_depth(:, :)

      integer :: nx, ny, nz

      if (.not. this%conv_enable) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      call vmix_convection_impl(nx, ny, nz + 1, this%kv, this%kt, &
                                ms%rho_layer, ms%h_layer, bl_depth, &
                                this%conv_kd, this%conv_prandtl, &
                                this%conv_n2_thresh, this%rho0)
   end subroutine vmix_apply_convection

   pure subroutine vmix_convection_impl(nx, ny, nzp1, kv, kt, rho_layer, h_layer, &
                                        bl_depth, kd_conv, prandtl_conv, n2_thresh, rho0)
      !! Flat explicit-shape kernel (assumed-shape dummies cost per-launch descriptor copies).
      !! Interior interfaces k = 2..nzp1-1 only; the closed-BC boundary zeros are untouched.
      !! `z` is the depth of interface k below the surface, as in `vmix_add_kv_ml_invz2`.
      !! Skipped above the active BL (`z < bl_depth`), which owns convective mixing
      !! (KPP w_* / EPBL).
      !! `n2 = -g (rho_k - rho_km1)/(rho0 dz_face)`, bit-for-bit PP81's.  `dz_face` is gated on
      !! `H_VANISHED`, not `H_DIV_EPS`: a pinched interface must be skipped, since a `0/0` would be
      !! laundered to background by `vmix_assemble`'s unguarded clip.
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      real(wp), intent(in) :: rho_layer(nx, ny, nzp1 - 1)
      real(wp), intent(in) :: h_layer(nx, ny, nzp1 - 1)
      real(wp), intent(in) :: bl_depth(nx, ny)
      real(wp), intent(in) :: kd_conv, prandtl_conv, n2_thresh, rho0

      integer :: i, j, k, nz
      real(wp) :: dz_face, n2, z

      nz = nzp1 - 1

      do concurrent(j=1:ny, i=1:nx) local(k, z, dz_face, n2)
         z = 0.0_wp
         do k = nz, 2, -1
            z = z + h_layer(i, j, k)
            dz_face = 0.5_wp*(h_layer(i, j, k - 1) + h_layer(i, j, k))
            if (dz_face <= H_VANISHED) cycle
            if (z < bl_depth(i, j)) cycle
            n2 = -GRAVITY*(rho_layer(i, j, k) - rho_layer(i, j, k - 1))/(rho0*dz_face)
            if (n2 < n2_thresh) then
               kt(i, j, k) = max(kt(i, j, k), kd_conv)
               kv(i, j, k) = max(kv(i, j, k), prandtl_conv*kd_conv)
            end if
         end do
      end do
   end subroutine vmix_convection_impl
   pure subroutine vmix_split_kd_heat_salt(grid, this, ms)
      !! Split the assembled heat and salt diffusivities. Without double
      !! diffusion, `ks` equals `kt`; otherwise each receives its
      !! tracer-specific contribution computed from the same pre-split
      !! `kt`. Run after all contributors and immediately before
      !! `vmix_assemble`; include boundary interfaces to preserve their
      !! zero values.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vmix_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms

      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      if (this%ddiff_enable .and. this%buoyancy_coeffs == BUOY_COEFFS_EOS) then
         ! E4: same closure, but α/β come from the ACTIVE EOS at each
         ! interface's own (T, S, p) instead of the scalar pair.  A
         ! SEPARATE impl, deliberately, not a branch inside the collapsed
         ! one: the in-situ pressure has to be accumulated DOWN a column,
         ! which forces `do concurrent(j, i)` + a serial k sweep, and the
         ! default path must keep its fully-collapsed (i, j, k) launch —
         ! both for its GPU parallelism and so its byte-identity is
         ! structural rather than argued.
         call vmix_split_ddiff_eos_impl(nx, ny, nz + 1, this%kt, this%ks, &
                                        ms%tracers(ms%idx_temperature)%c, &
                                        ms%tracers(ms%idx_salinity)%c, ms%h_layer, &
                                        ms%p_top, this%eos, this%rho0, &
                                        this%p_top_in_eos, &
                                        this%ddiff_strat_param_max, this%ddiff_kappa_s, &
                                        this%ddiff_exp1, this%ddiff_exp2, &
                                        this%ddiff_param1, this%ddiff_param2, &
                                        this%ddiff_param3, this%ddiff_mol_diff, &
                                        this%ddiff_use_k90)
      else if (this%ddiff_enable) then
         ! Outer shim: dereference the registry tracers (idx 1/2) on the
         ! host and hand the flat top-level arrays to the do-concurrent
         ! impl (array-of-derived-type device indirection rule).
         call vmix_split_ddiff_impl(nx, ny, nz + 1, this%kt, this%ks, &
                                    ms%tracers(ms%idx_temperature)%c, &
                                    ms%tracers(ms%idx_salinity)%c, ms%h_layer, &
                                    this%eos%alpha_T, this%eos%beta_S, &
                                    this%ddiff_strat_param_max, this%ddiff_kappa_s, &
                                    this%ddiff_exp1, this%ddiff_exp2, &
                                    this%ddiff_param1, this%ddiff_param2, &
                                    this%ddiff_param3, this%ddiff_mol_diff, &
                                    this%ddiff_use_k90)
      else
         call vmix_split_kd_heat_salt_impl(nx, ny, nz + 1, this%kt, this%ks)
      end if
   end subroutine vmix_split_kd_heat_salt

   pure subroutine vmix_split_kd_heat_salt_impl(nx, ny, nzp1, kt, ks)
      !! Explicit-shape args so the do concurrent stays descriptor-walk
      !! free (assumed-shape dummies in a do concurrent make NVHPC walk
      !! descriptors per launch -- this runs every stage).
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(in) :: kt(nx, ny, nzp1)
      real(wp), intent(inout) :: ks(nx, ny, nzp1)

      integer :: i, j, k

      do concurrent(k=1:nzp1, j=1:ny, i=1:nx)
         ks(i, j, k) = kt(i, j, k)
      end do
   end subroutine vmix_split_kd_heat_salt_impl

   pure subroutine vmix_split_ddiff_impl(nx, ny, nzp1, kt, ks, temp_h, salt_h, &
                                         h_layer, alpha_T, beta_S, strat_param_max, &
                                         kappa_s, exp1, exp2, param1, param2, param3, &
                                         mol_diff, use_k90)
      !! Double-diffusion split: `ks = kt_pre + kd_extra_s`, `kt = kt_pre + kd_extra_t`, both
      !! from the same pre-split `kt` (read into `kt_pre` first).  CVMix `cvmix_coeffs_ddiff`
      !! algebra (Large et al. 1994 fingering; Marmorino & Caldwell 1976, Kelley 1990 convection).
      !! Interior interfaces k = 2..nz only; the boundary zeros are kept, as in the plain split.
      !! Branches on the signed alpha*dT / beta*dS, so `R_rho` (formed only inside a branch with a
      !! nonzero denominator) never gives R_rho <= 0, R_rho -> inf or 0/0.  No floor/ceiling here:
      !! `vmix_assemble` is the single gate.  Linear-EOS constant alpha_T/beta_S passed by value.
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      real(wp), intent(inout) :: ks(nx, ny, nzp1)
      real(wp), intent(in) :: temp_h(nx, ny, nzp1 - 1)
         !! Temperature concentration (degC).
      real(wp), intent(in) :: salt_h(nx, ny, nzp1 - 1)
         !! Salinity concentration (PSU).
      real(wp), intent(in) :: h_layer(nx, ny, nzp1 - 1)
      real(wp), intent(in) :: alpha_T, beta_S
         !! |d rho/dT| and d rho/dS (kg/m^3 per degC / per PSU).
      real(wp), intent(in) :: strat_param_max, kappa_s, exp1, exp2
      real(wp), intent(in) :: param1, param2, param3, mol_diff
      logical, intent(in) :: use_k90

      integer :: i, j, k, nz
      real(wp) :: kt_pre, adT, bdS, rrho, ddiff, kd_t, kd_s, hu, hl, fing0, fing

      nz = nzp1 - 1

      do concurrent(k=1:nzp1, j=1:ny, i=1:nx) &
         local(kt_pre, adT, bdS, rrho, ddiff, kd_t, kd_s, hu, hl, fing0, fing)
         kt_pre = kt(i, j, k)
         kd_t = 0.0_wp
         kd_s = 0.0_wp

         if (k >= 2 .and. k <= nz) then
            hu = h_layer(i, j, k)      ! upper layer (toward surface)
            hl = h_layer(i, j, k - 1)  ! lower layer
            if (hu > H_VANISHED .and. hl > H_VANISHED) then
               ! alpha*dT and beta*dS across interface k (upper - lower)
               adT = alpha_T*(temp_h(i, j, k) - temp_h(i, j, k - 1))
               bdS = beta_S*(salt_h(i, j, k) - salt_h(i, j, k - 1))

               if (adT >= bdS .and. bdS > 0.0_wp) then
                  ! ---- salt fingering (R_rho >= 1) ----
                  rrho = adT/bdS
                  if (rrho < strat_param_max) then
                     fing0 = (rrho - 1.0_wp)/(strat_param_max - 1.0_wp)
                     ! exp1 = 1 (the cubic default) is exact; other exponents use the library pow.
                     if (exp1 == 1.0_wp) then
                        fing = fing0
                     else
                        fing = rdb_sm_pow(fing0, exp1)
                     end if
                     ddiff = rdb_sm_pow(1.0_wp - fing, exp2)
                     kd_s = kappa_s*ddiff
                  end if
                  kd_t = 0.7_wp*kd_s
               else if (adT >= bdS .and. adT < 0.0_wp) then
                  ! ---- diffusive convection (0 < R_rho < 1) ----
                  rrho = adT/bdS
                  if (use_k90) then
                     ddiff = mol_diff*8.7_wp*rdb_sm_pow(rrho, 1.1_wp)
                  else
                     ddiff = mol_diff*param1* &
                             rdb_sm_exp(param2*rdb_sm_exp(param3*(1.0_wp/rrho - 1.0_wp)))
                  end if
                  kd_t = ddiff
                  if (rrho < 0.5_wp) then
                     kd_s = 0.15_wp*rrho*ddiff
                  else
                     kd_s = (1.85_wp*rrho - 0.85_wp)*ddiff
                  end if
               end if
            end if
         end if

         ks(i, j, k) = kt_pre + kd_s
         kt(i, j, k) = kt_pre + kd_t
      end do
   end subroutine vmix_split_ddiff_impl

   pure subroutine vmix_split_ddiff_eos_impl(nx, ny, nzp1, kt, ks, temp_h, salt_h, &
                                             h_layer, p_top, eos, rho0, p_top_in_eos, &
                                             strat_param_max, kappa_s, exp1, exp2, &
                                             param1, param2, param3, mol_diff, use_k90)
      !! `buoyancy_coeffs = "eos"` twin of `vmix_split_ddiff_impl`: same CVMix closed forms and
      !! outputs, but `alpha`/`beta` are evaluated at each interface's own state (mean of the two
      !! abutting layers, at the in-situ hydrostatic pressure).  A single domain-wide alpha can put
      !! an interface in the wrong regime (fingering vs diffusive convection) under a nonlinear EOS.
      !! Pressure is seeded from `p_top` and accumulated downward as `g rho_0 h`, as EPBL does.
      !! `eos%p_ref` is not used (it would double-count; KPP's surface `B_0` falls back to it).
      !! The pressure is a running sum, so `k` is serial: `do concurrent(j, i)` with a
      !! surface-to-bed
      !! sweep.  Interface `k` lies between layers `k` (upper) and `k-1`; `kd = 0` at `k = 1` and
      !! `k = nzp1` keeps the closed-BC invariant.
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      real(wp), intent(inout) :: ks(nx, ny, nzp1)
      real(wp), intent(in) :: temp_h(nx, ny, nzp1 - 1)
         !! Temperature concentration (degC).
      real(wp), intent(in) :: salt_h(nx, ny, nzp1 - 1)
         !! Salinity concentration (PSU).
      real(wp), intent(in) :: h_layer(nx, ny, nzp1 - 1)
      real(wp), intent(in) :: p_top(nx, ny)
         !! Surface load (Pa) — `multilayer_state_t%p_top`, the zero array
         !! unless `[ocean.psurf] in_eos`.
      type(eos_t), intent(in) :: eos
         !! Active EOS handle, by value.
      real(wp), intent(in) :: rho0
         !! Boussinesq reference density for the hydrostatic accumulation
         !! (the one configured ρ₀ of record, via `vmix%rho0`).
      logical, intent(in) :: p_top_in_eos
         !! Whether to seed the stack from `p_top` — mirrors EPBL's gate.
      real(wp), intent(in) :: strat_param_max, kappa_s, exp1, exp2
      real(wp), intent(in) :: param1, param2, param3, mol_diff
      logical, intent(in) :: use_k90

      integer :: i, j, k, nz
      real(wp) :: kt_pre, adT, bdS, rrho, ddiff, kd_t, kd_s, hu, hl, fing0, fing
      real(wp) :: p_int, t_u, t_l, s_u, s_l, alpha_i, beta_i

      nz = nzp1 - 1

      do concurrent(j=1:ny, i=1:nx) &
         local(k, kt_pre, adT, bdS, rrho, ddiff, kd_t, kd_s, hu, hl, fing0, fing, &
               p_int, t_u, t_l, s_u, s_l, alpha_i, beta_i)
         p_int = 0.0_wp
         if (p_top_in_eos) p_int = p_top(i, j)

         do k = nzp1, 1, -1
            ! Walk down from the free surface: stepping from interface
            ! k+1 to interface k crosses layer k, so charge its weight
            ! first.  At k = nzp1 nothing has been crossed yet and p_int
            ! is still the surface load.
            if (k <= nz) p_int = p_int + GRAVITY*rho0*h_layer(i, j, k)

            kt_pre = kt(i, j, k)
            kd_t = 0.0_wp
            kd_s = 0.0_wp

            if (k >= 2 .and. k <= nz) then
               hu = h_layer(i, j, k)      ! upper layer (toward surface)
               hl = h_layer(i, j, k - 1)  ! lower layer
               ! a PAIRWISE gate — the double-diffusive term needs BOTH layers
               ! live and is skipped otherwise; a per-layer donor read (`rdb_vl_column_conc`) would
               ! silently make the difference finite.
               if (hu > H_VANISHED .and. hl > H_VANISHED) then
                  t_u = temp_h(i, j, k)
                  t_l = temp_h(i, j, k - 1)
                  s_u = salt_h(i, j, k)
                  s_l = salt_h(i, j, k - 1)
                  ! α, β at the interface state: the mean of the two
                  ! abutting layer centres (the same two-point average
                  ! the ΔT / ΔS below are differences of), at the in-situ
                  ! interface pressure.
                  call eos_buoyancy_coeffs(eos, 0.5_wp*(t_u + t_l), &
                                           0.5_wp*(s_u + s_l), p_int, &
                                           alpha_i, beta_i)
                  ! alpha*dT and beta*dS across interface k (upper - lower)
                  adT = alpha_i*(t_u - t_l)
                  bdS = beta_i*(s_u - s_l)

                  if (adT >= bdS .and. bdS > 0.0_wp) then
                     ! ---- salt fingering (R_rho >= 1) ----
                     rrho = adT/bdS
                     if (rrho < strat_param_max) then
                        fing0 = (rrho - 1.0_wp)/(strat_param_max - 1.0_wp)
                        ! exp1 = 1 (the cubic default) is exact; other exponents use the library pow.
                        if (exp1 == 1.0_wp) then
                           fing = fing0
                        else
                           fing = rdb_sm_pow(fing0, exp1)
                        end if
                        ddiff = rdb_sm_pow(1.0_wp - fing, exp2)
                        kd_s = kappa_s*ddiff
                     end if
                     kd_t = 0.7_wp*kd_s
                  else if (adT >= bdS .and. adT < 0.0_wp) then
                     ! ---- diffusive convection (0 < R_rho < 1) ----
                     rrho = adT/bdS
                     if (use_k90) then
                        ddiff = mol_diff*8.7_wp*rdb_sm_pow(rrho, 1.1_wp)
                     else
                        ddiff = mol_diff*param1* &
                                rdb_sm_exp(param2*rdb_sm_exp(param3*(1.0_wp/rrho - 1.0_wp)))
                     end if
                     kd_t = ddiff
                     if (rrho < 0.5_wp) then
                        kd_s = 0.15_wp*rrho*ddiff
                     else
                        kd_s = (1.85_wp*rrho - 0.85_wp)*ddiff
                     end if
                  end if
               end if
            end if

            ks(i, j, k) = kt_pre + kd_s
            kt(i, j, k) = kt_pre + kd_t
         end do
      end do
   end subroutine vmix_split_ddiff_eos_impl

   subroutine vmix_assemble(grid, this, ms, geolat, status)
      !! The single gate of the vmix diffusivity assembly: closures write `kv`/`kt`/`ks` upstream
      !! and none adds its own floor or clip.  Applied to interior interfaces k = 2..nz, in order:
      !!   (a) negative/NaN guard (`vmix_guard`), first (a later clip launders NaN); see `status`.
      !!   (b) floors `kv >= kv_bg`, `kt >= kt_bg`, `ks >= ks_bg`, or one of the exclusive variants
      !!       `bkgnd_profile` (Bryan-Lewis) and `bkgnd_henyey` (Henyey tracer floors).
      !!   (c) ceilings `kv <= kv_max`, `kt, ks <= kd_max`.
      !!   (d) optional 1-2-1 horizontal smoothing (`kd_smooth_iterations`), wet-mask aware.
      !!       Multi-pass smoothing under MPI needs `nghost >= kd_smooth_iterations` and a halo
      !!       refresh.
      !! `ks` is derived from `kt` by `vmix_split_kd_heat_salt` upstream.
      type(hgrid_t), intent(in) :: grid
      type(ocean_vmix_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in), optional :: geolat(grid%nx_total, grid%ny_total)
         !! T-point geographic latitude (degN, `ocean_metrics_t%geolatT` —
         !! the T stagger specifically; `geolatBu` is corner-shaped
         !! `(nx+1, ny+1)` and is NOT interchangeable here).  Explicit-shape
         !! so the value flows into `vmix_assemble_clip_henyey_impl`'s
         !! `do concurrent` without a descriptor walk.  Only read when
         !! `bkgnd_henyey`.  Required in that case —
         !! absent then `error stop`s (a caller forgot to thread `metrics`
         !! through).  Every production call site (`vmix_apply_in_stage`)
         !! has `metrics` in scope and always passes it; test harnesses that
         !! never enable `bkgnd_henyey` may omit it.
      integer, intent(out), optional :: status
         !! 0 = ok; 1 = guard tripped (negative or NaN K).  Only
         !! written when `vmix_guard` is on.  When absent and the guard
         !! trips, the routine `error stop`s instead.

      integer :: nx, ny, nz, it
      integer :: bad_count
      real(wp) :: pr_bl

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      if (present(status)) status = 0

      ! (a) optional negative/NaN guard — BEFORE clip so laundering
      ! (NaN→bg via min/max) cannot suppress a real closure error.
      if (this%vmix_guard) then
         call vmix_guard_impl(nx, ny, nz + 1, this%kv, this%kt, this%ks, bad_count)
         if (bad_count > 0) then
            if (present(status)) then
               status = 1
            else
               error stop "vmix_assemble: negative or NaN diffusivity detected"
            end if
         end if
      end if

      ! (b)+(c) floors + ceilings on interior interfaces.  One DC over
      ! (i,j,k) with explicit-shape args via the _impl helper (assumed-
      ! shape dummies in a do concurrent make NVHPC walk descriptors
      ! per launch).  Two floor paths:
      !   * default (bkgnd_profile off): the SCALAR kv_bg/kt_bg/ks_bg
      !     floor exactly as before — bit-identical.
      !   * C7 Bryan-Lewis on: fill the per-interface kd_bg depth profile
      !     from the current column thicknesses (correct under any vcoord)
      !     and floor with that field; kv floor = bkgnd_prandtl * kd_bg.
      if (this%bkgnd_profile) then
         ! An unset (<= 0) Prandtl number keeps the historical Bryan-Lewis
         ! tie `kv floor = 1 * kd_bg`.
         pr_bl = 1.0_wp
         if (this%bkgnd_prandtl > 0.0_wp) pr_bl = this%bkgnd_prandtl
         call vmix_bkgnd_fill_impl(nx, ny, nz + 1, this%kd_bg, ms%h_layer, &
                                   this%bkgnd_kd_sfc, this%bkgnd_kd_deep, &
                                   this%bkgnd_z0, this%bkgnd_delta)
         call vmix_assemble_clip_profile_impl(nx, ny, nz + 1, this%kv, this%kt, this%ks, &
                                              this%kd_bg, pr_bl, &
                                              this%kv_max, this%kd_max)
      else if (this%bkgnd_henyey .and. this%bkgnd_prandtl > 0.0_wp) then
         ! Henyey + Prandtl-tied momentum floor (OM3): kv floor =
         ! prandtl * max(kd_min, kt_bg L(phi)) + kv_bg.  Separate kernel so
         ! the plain Henyey path below is textually untouched.
         if (.not. present(geolat)) then
            error stop "vmix_assemble: bkgnd_henyey requires the geolat "// &
               "argument (thread ocean_metrics_t%geolatT through the caller)"
         end if
         call vmix_assemble_clip_henyey_pr_impl(nx, ny, nz + 1, this%kv, this%kt, this%ks, &
                                                this%kv_bg, this%kt_bg, this%ks_bg, &
                                                this%kv_max, this%kd_max, &
                                                this%bkgnd_henyey_n0_2omega, &
                                                this%bkgnd_henyey_max_lat, &
                                                vmix_resolve_kd_min(this%bkgnd_kd_min, &
                                                                    this%kt_bg), &
                                                this%bkgnd_prandtl, geolat)
      else if (this%bkgnd_henyey) then
         ! C7 Henyey: the latitude factor scales the SCALAR kt_bg/ks_bg floors, floored at
         ! `bkgnd_kd_min` (see `bkgnd_henyey` and `henyey_lat_factor_impl`).  Unreachable with
         ! `bkgnd_profile` (mutually exclusive), so the Bryan-Lewis deep asymptote is untouched.
         ! `geolat` is required: a missing `metrics%geolatT` is a wiring bug, not a no-op.  A
         ! separate `_impl` with no optional arguments keeps the default kernel body unchanged.
         if (.not. present(geolat)) then
            error stop "vmix_assemble: bkgnd_henyey requires the geolat "// &
               "argument (thread ocean_metrics_t%geolatT through the caller)"
         end if
         call vmix_assemble_clip_henyey_impl(nx, ny, nz + 1, this%kv, this%kt, this%ks, &
                                             this%kv_bg, this%kt_bg, this%ks_bg, &
                                             this%kv_max, this%kd_max, &
                                             this%bkgnd_henyey_n0_2omega, &
                                             this%bkgnd_henyey_max_lat, &
                                             vmix_resolve_kd_min(this%bkgnd_kd_min, &
                                                                 this%kt_bg), &
                                             geolat)
      else if (this%bkgnd_prandtl > 0.0_wp) then
         ! Scalar background with the Prandtl tie: the momentum floor is the
         ! scalar `prandtl * kt_bg + kv_bg`.
         call vmix_assemble_clip_impl(nx, ny, nz + 1, this%kv, this%kt, this%ks, &
                                      this%bkgnd_prandtl*this%kt_bg + this%kv_bg, &
                                      this%kt_bg, this%ks_bg, &
                                      this%kv_max, this%kd_max)
      else
         call vmix_assemble_clip_impl(nx, ny, nz + 1, this%kv, this%kt, this%ks, &
                                      this%kv_bg, this%kt_bg, this%ks_bg, &
                                      this%kv_max, this%kd_max)
      end if

      ! (d) optional 1-2-1 horizontal smoothing of kv / kt.  scratch is a
      ! persistent slot buffer mapped in enter_data — no lazy attach.
      ! Wet-mask aware: dry neighbours are excluded, stencil renormalised.
      if (this%kd_smooth_iterations > 0) then
         do it = 1, this%kd_smooth_iterations
            call vmix_smooth_121_impl(nx, ny, nz + 1, this%kv, this%smooth_scratch, ms%wet_mask)
            call vmix_smooth_121_impl(nx, ny, nz + 1, this%kt, this%smooth_scratch, ms%wet_mask)
            call vmix_smooth_121_impl(nx, ny, nz + 1, this%ks, this%smooth_scratch, ms%wet_mask)
         end do
      end if
   end subroutine vmix_assemble

   pure subroutine vmix_assemble_clip_impl(nx, ny, nzp1, kv, kt, ks, &
                                           kv_bg, kt_bg, ks_bg, kv_max, kd_max)
      !! Floor + ceiling on interior interfaces k = 2..nzp1-1.  Explicit-
      !! shape args so the do concurrent stays descriptor-walk free.
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      real(wp), intent(inout) :: ks(nx, ny, nzp1)
      real(wp), intent(in) :: kv_bg, kt_bg, ks_bg, kv_max, kd_max

      integer :: i, j, k

      do concurrent(k=2:nzp1 - 1, j=1:ny, i=1:nx)
         kv(i, j, k) = min(max(kv(i, j, k), kv_bg), kv_max)
         kt(i, j, k) = min(max(kt(i, j, k), kt_bg), kd_max)
         ks(i, j, k) = min(max(ks(i, j, k), ks_bg), kd_max)
      end do
   end subroutine vmix_assemble_clip_impl

   pure subroutine vmix_bkgnd_fill_impl(nx, ny, nzp1, kd_bg, h_layer, &
                                        kd_sfc, kd_deep, z0, delta)
      !! Fill the per-interface Bryan & Lewis (1979) JGR 84:2503 background diffusivity from the
      !! CURRENT column interface depths (correct under any vcoord):
      !!
      !!   Kd_bg(z) = Kd_sfc + (Kd_deep - Kd_sfc)*[1/2 + atan((|z| - z0)/Delta)/PI]
      !!
      !! `z` is the interface depth below the free surface, accumulated from `h_layer`.  Boundary
      !! interfaces k=1 and k=nzp1 are untouched (the clip floors only k=2..nzp1-1).  No Henyey
      !! variant here: the two are mutually exclusive (see `vmix_assemble_clip_henyey_impl`).
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: kd_bg(nx, ny, nzp1)
      real(wp), intent(in) :: h_layer(nx, ny, nzp1 - 1)
      real(wp), intent(in) :: kd_sfc, kd_deep, z0, delta
         !! Surface / deep asymptotes (m^2/s), transition centre depth (m),
         !! transition half-width (m).

      integer :: i, j, k
      real(wp) :: depth, inv_pi

      inv_pi = 1.0_wp/PI

      ! Per column: walk the interfaces top-down (surface → bed),
      ! accumulating depth.  Interface k sits at the bottom of layer k;
      ! its depth below the surface is the sum of the thicknesses of
      ! layers k+1 .. nz (nz = nzp1-1) — i.e. depth grows as k decreases.
      do concurrent(j=1:ny, i=1:nx) local(depth, k)
         depth = 0.0_wp
         ! Interface k is the bottom of layer k; its depth below the
         ! surface is the cumulative thickness of layers k..nz.  Descending
         ! from nz, adding h_layer(k) before evaluating interface k gives
         ! exactly that running sum.
         do k = nzp1 - 1, 2, -1
            depth = depth + h_layer(i, j, k)
            kd_bg(i, j, k) = kd_sfc + (kd_deep - kd_sfc)* &
                             (0.5_wp + rdb_sm_atan((depth - z0)/delta)*inv_pi)
         end do
      end do
   end subroutine vmix_bkgnd_fill_impl

   pure function henyey_lat_factor_impl(lat_deg, n0_2omega, max_lat) result(fac)
      !$acc routine seq
      !! Henyey, Wright & Flatte (1986) JGR 91:8487 latitude factor, in the simplified constant-`N0`
      !! form of Harrison & Hallberg (2008) JPO 38:1894: `L(phi) = |sin phi| acosh(N0_2Omega /
      !! max(|sin phi|, HENYEY_MIN_SINLAT)) / [sin 30 acosh(N0_2Omega / sin 30)]`, with
      !! `N0_2Omega = N0/(2 Omega)`.  `L(30) = 1` by construction (use 45 or 90 as a test latitude).
      !! The floor guards only the `acosh` ratio, so `L(0) = 0` exactly.  Poleward of `max_lat`
      !! (vs `|lat_deg|`) the floor applies throughout, giving a tiny positive `L` (~1.2e-9).
      !! `pure` + `!$acc routine seq`: called per column from `vmix_assemble_clip_henyey_impl`.
      real(wp), intent(in) :: lat_deg
         !! T-point latitude, degrees north (may be negative).
      real(wp), intent(in) :: n0_2omega
         !! `N0/(2Ω)` reference-stratification ratio (nondim, ≥ 1).
      real(wp), intent(in) :: max_lat
         !! Poleward cutoff latitude (degN, compared against `|lat_deg|`).
      real(wp) :: fac

      real(wp) :: abs_sinlat

      ! ONE write site per local (a `local()` variable reassigned across a
      ! branch is the recorded gfortran-15.1 corruption shape) — `merge`
      ! evaluates both arms, and both are finite for every input: |sin| is
      ! bounded by 1 and n0_2omega ≥ 1, so the acosh argument is always ≥ 1.
      abs_sinlat = merge(HENYEY_MIN_SINLAT, abs(rdb_sm_sin(lat_deg*DEG2RAD)), &
                         abs(lat_deg) > max_lat)
      ! sin(30 deg) = 0.5 exactly; the denominator normalises L(30 deg) = 1.
      fac = abs_sinlat*rdb_sm_acosh(n0_2omega/max(HENYEY_MIN_SINLAT, abs_sinlat)) &
            /henyey_norm_impl(n0_2omega)
   end function henyey_lat_factor_impl

   pure function henyey_norm_impl(n0_2omega) result(den)
      !! `0.5*acosh(2*N0/(2 Omega))`, the normaliser of `L`: depends on the
      !! configuration alone, so the column kernels evaluate it once per
      !! call and hand it to `henyey_lat_factor_core`.
      !$acc routine seq
      real(wp), intent(in) :: n0_2omega
      real(wp) :: den
      den = 0.5_wp*rdb_sm_acosh(2.0_wp*n0_2omega)
   end function henyey_norm_impl

   pure function henyey_lat_factor_core(lat_deg, n0_2omega, max_lat, den) result(fac)
      !! `henyey_lat_factor_impl` with the configuration constant
      !! `den = henyey_norm_impl(n0_2omega)` passed in (bitwise the same value).
      !$acc routine seq
      real(wp), intent(in) :: lat_deg, n0_2omega, max_lat, den
      real(wp) :: fac
      real(wp) :: abs_sinlat
      abs_sinlat = merge(HENYEY_MIN_SINLAT, abs(rdb_sm_sin(lat_deg*DEG2RAD)), &
                         abs(lat_deg) > max_lat)
      fac = abs_sinlat*rdb_sm_acosh(n0_2omega/max(HENYEY_MIN_SINLAT, abs_sinlat)) &
            /den
   end function henyey_lat_factor_core

   pure function bkgnd_henyey_conflicts_profile(bkgnd_henyey, bkgnd_profile) result(conflict)
      !! `.true.` when both background schemes are selected (refused at configure).  Bryan-Lewis and
      !! Henyey are mutually exclusive, as in the reference code.  Henyey scales the scalar
      !! background;
      !! composing it with the Bryan-Lewis profile would also scale the deep asymptote (abyssal /
      !! internal-tide mixing), which Henyey does not describe.  Kept `pure` so the rule is
      !! unit-testable.
      logical, intent(in) :: bkgnd_henyey
         !! `[ocean.vmix] bkgnd_henyey`.
      logical, intent(in) :: bkgnd_profile
         !! `[ocean.vmix] bkgnd_profile` (Bryan-Lewis).
      logical :: conflict

      conflict = bkgnd_henyey .and. bkgnd_profile
   end function bkgnd_henyey_conflicts_profile

   pure function vmix_resolve_kd_min(kd_min, kt_bg) result(kd_min_eff)
      !! Resolve the `bkgnd_kd_min` "unset" sentinel to the reference
      !! default `HENYEY_KD_MIN_FRAC * kt_bg` (MOM6 `KD_MIN`, default
      !! `0.01*KD`).  A NEGATIVE `kd_min` means "not set by the user";
      !! zero and positive values are taken literally, so `kd_min = 0`
      !! is a legal way to ask for no floor at all.
      !!
      !! Called from `vmix_assemble` on every entry rather than resolved
      !! once at configure, so a directly-constructed slot (every unit test
      !! that never goes through `configure_ocean_vmix`) gets exactly the
      !! same default as a production run.  It is a two-flop scalar.
      real(wp), intent(in) :: kd_min
         !! The raw `bkgnd_kd_min` knob; negative = unset sentinel.
      real(wp), intent(in) :: kt_bg
         !! Scalar background tracer diffusivity the default is a fraction of.
      real(wp) :: kd_min_eff

      kd_min_eff = merge(HENYEY_KD_MIN_FRAC*kt_bg, kd_min, kd_min < 0.0_wp)
   end function vmix_resolve_kd_min

   pure subroutine vmix_assemble_clip_henyey_impl(nx, ny, nzp1, kv, kt, ks, &
                                                  kv_bg, kt_bg, ks_bg, kv_max, kd_max, &
                                                  n0_2omega, henyey_max_lat, kd_min, &
                                                  geolat)
      !! `vmix_assemble_clip_impl` with the Henyey factor `L(phi)` (`henyey_lat_factor_impl`)
      !! scaling
      !! the scalar tracer floors, each floored at the minimum diffusivity:
      !!   kt floor = max(kd_min, kt_bg L(phi)),   ks floor = max(kd_min, ks_bg L(phi))
      !! Without the `kd_min` floor the background would collapse at the equator (`L(0) = 0`) and at
      !! the poleward clamp.  The momentum floor stays the scalar `kv_bg` (see `bkgnd_henyey`).
      !! Bryan-Lewis cannot compose here (no depth-profile argument).  Interior interfaces
      !! k = 2..nzp1-1;
      !! the factor is a column constant, computed once per (i,j).
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      real(wp), intent(inout) :: ks(nx, ny, nzp1)
      real(wp), intent(in) :: kv_bg, kt_bg, ks_bg, kv_max, kd_max
      real(wp), intent(in) :: n0_2omega, henyey_max_lat
         !! `N0/(2Ω)` ratio (nondim) and the poleward cutoff latitude (degN).
      real(wp), intent(in) :: kd_min
         !! Minimum background tracer diffusivity (m^2/s), ALREADY resolved
         !! through `vmix_resolve_kd_min` — this kernel never sees the
         !! negative sentinel.
      real(wp), intent(in) :: geolat(nx, ny)
         !! T-point latitude (degN) — `ocean_metrics_t%geolatT`, the T
         !! stagger.  The corner field `geolatBu` is `(nx+1, ny+1)` and is
         !! NOT a substitute.

      integer :: i, j, k
      real(wp) :: kt_floor, ks_floor, lat_fac, hden

      hden = henyey_norm_impl(n0_2omega)

      do concurrent(j=1:ny, i=1:nx) local(kt_floor, ks_floor, k, lat_fac)
         ! ONE write site per local (a `local()` variable reassigned across
         ! a branch is the recorded gfortran-15.1 corruption shape).
         lat_fac = henyey_lat_factor_core(geolat(i, j), n0_2omega, henyey_max_lat, hden)
         kt_floor = max(kd_min, kt_bg*lat_fac)
         ks_floor = max(kd_min, ks_bg*lat_fac)
         do k = 2, nzp1 - 1
            kv(i, j, k) = min(max(kv(i, j, k), kv_bg), kv_max)
            kt(i, j, k) = min(max(kt(i, j, k), kt_floor), kd_max)
            ks(i, j, k) = min(max(ks(i, j, k), ks_floor), kd_max)
         end do
      end do
   end subroutine vmix_assemble_clip_henyey_impl

   pure subroutine vmix_assemble_clip_henyey_pr_impl(nx, ny, nzp1, kv, kt, ks, &
                                                     kv_bg, kt_bg, ks_bg, kv_max, kd_max, &
                                                     n0_2omega, henyey_max_lat, kd_min, &
                                                     prandtl, geolat)
      !! Henyey clip with the momentum floor tied to the Henyey tracer floor by a background Prandtl
      !! number: `kv floor = prandtl * kt floor + kv_bg`.  The tracer clip is unchanged; only
      !! the `kv`
      !! floor differs.  See `vmix_assemble_clip_henyey_impl` for the latitude factor (Henyey et al.
      !! 1986; Harrison & Hallberg 2008).
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      real(wp), intent(inout) :: ks(nx, ny, nzp1)
      real(wp), intent(in) :: kv_bg, kt_bg, ks_bg, kv_max, kd_max
      real(wp), intent(in) :: n0_2omega, henyey_max_lat
      real(wp), intent(in) :: kd_min
      real(wp), intent(in) :: prandtl
         !! Background Prandtl number (> 0).
      real(wp), intent(in) :: geolat(nx, ny)

      integer :: i, j, k
      real(wp) :: kt_floor, ks_floor, kv_floor, lat_fac, hden

      hden = henyey_norm_impl(n0_2omega)

      do concurrent(j=1:ny, i=1:nx) local(kt_floor, ks_floor, kv_floor, k, lat_fac)
         lat_fac = henyey_lat_factor_core(geolat(i, j), n0_2omega, henyey_max_lat, hden)
         kt_floor = max(kd_min, kt_bg*lat_fac)
         ks_floor = max(kd_min, ks_bg*lat_fac)
         kv_floor = prandtl*kt_floor + kv_bg
         do k = 2, nzp1 - 1
            kv(i, j, k) = min(max(kv(i, j, k), kv_floor), kv_max)
            kt(i, j, k) = min(max(kt(i, j, k), kt_floor), kd_max)
            ks(i, j, k) = min(max(ks(i, j, k), ks_floor), kd_max)
         end do
      end do
   end subroutine vmix_assemble_clip_henyey_pr_impl

   pure subroutine vmix_assemble_clip_profile_impl(nx, ny, nzp1, kv, kt, ks, &
                                                   kd_bg, prandtl, kv_max, kd_max)
      !! C7 floor + ceiling: same as `vmix_assemble_clip_impl` but the
      !! tracer floor is the per-interface Bryan-Lewis `kd_bg` field and the
      !! momentum floor is `prandtl·kd_bg` (MOM6 background Prandtl tie).
      !! Interior interfaces k = 2..nzp1-1.
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      real(wp), intent(inout) :: ks(nx, ny, nzp1)
      real(wp), intent(in) :: kd_bg(nx, ny, nzp1)
      real(wp), intent(in) :: prandtl, kv_max, kd_max

      integer :: i, j, k

      do concurrent(k=2:nzp1 - 1, j=1:ny, i=1:nx)
         kv(i, j, k) = min(max(kv(i, j, k), prandtl*kd_bg(i, j, k)), kv_max)
         kt(i, j, k) = min(max(kt(i, j, k), kd_bg(i, j, k)), kd_max)
         ks(i, j, k) = min(max(ks(i, j, k), kd_bg(i, j, k)), kd_max)
      end do
   end subroutine vmix_assemble_clip_profile_impl

   pure subroutine vmix_smooth_121_impl(nx, ny, nzp1, fld, scratch, wet_mask)
      !! One in-plane 1-2-1 horizontal smoothing pass on interior interfaces k = 2..nzp1-1.
      !! Wet-mask aware: dry neighbours (`wet_mask == 0`) are excluded and the 9-point stencil is
      !! renormalised over wet cells; a dry centre column is unchanged.  Reads `fld` into `scratch`
      !! and writes the result back to `fld`.  Edge columns are left unchanged so closed-wall ghost
      !! rows do not bleed into the field.
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: fld(nx, ny, nzp1)
      real(wp), intent(inout) :: scratch(nx, ny, nzp1)
      real(wp), intent(in) :: wet_mask(nx, ny)
         !! 1 = wet, 0 = dry.  Shape (nx, ny).

      integer :: i, j, k
      real(wp) :: w_c, w_e, w_n, w_w, w_s_pt, w_ne, w_nw, w_se, w_sw, wsum

      do concurrent(k=1:nzp1, j=1:ny, i=1:nx)
         scratch(i, j, k) = fld(i, j, k)
      end do
      do concurrent(k=2:nzp1 - 1, j=2:ny - 1, i=2:nx - 1) &
         local(w_c, w_e, w_n, w_w, w_s_pt, w_ne, w_nw, w_se, w_sw, wsum)
         ! Standard 9-point [[1,2,1],[2,4,2],[1,2,1]]/16 weights, masked.
         w_c = 4.0_wp*wet_mask(i, j)
         w_e = 2.0_wp*wet_mask(i + 1, j)
         w_w = 2.0_wp*wet_mask(i - 1, j)
         w_n = 2.0_wp*wet_mask(i, j + 1)
         w_s_pt = 2.0_wp*wet_mask(i, j - 1)
         w_ne = wet_mask(i + 1, j + 1)
         w_nw = wet_mask(i - 1, j + 1)
         w_se = wet_mask(i + 1, j - 1)
         w_sw = wet_mask(i - 1, j - 1)
         wsum = w_c + w_e + w_w + w_n + w_s_pt + w_ne + w_nw + w_se + w_sw
         if (wsum <= 0.0_wp .or. wet_mask(i, j) == 0.0_wp) then
            ! Dry centre or fully isolated cell: leave unchanged.
            fld(i, j, k) = scratch(i, j, k)
         else
            fld(i, j, k) = (w_c*scratch(i, j, k) &
                            + w_e*scratch(i + 1, j, k) + w_w*scratch(i - 1, j, k) &
                            + w_n*scratch(i, j + 1, k) + w_s_pt*scratch(i, j - 1, k) &
                            + w_ne*scratch(i + 1, j + 1, k) + w_nw*scratch(i - 1, j + 1, k) &
                            + w_se*scratch(i + 1, j - 1, k) + w_sw*scratch(i - 1, j - 1, k)) &
                           /wsum
         end if
      end do
   end subroutine vmix_smooth_121_impl

   pure subroutine vmix_guard_impl(nx, ny, nzp1, kv, kt, ks, bad_count)
      !! Count negative or NaN diffusivities across interior interfaces.
      !! A reduction over fresh scratch — uses `do concurrent reduce(+:...)`
      !! (bare `count`/`sum` over device data can silently return 0 on the
      !! mem:separate GPU build).
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(in) :: kv(nx, ny, nzp1)
      real(wp), intent(in) :: kt(nx, ny, nzp1)
      real(wp), intent(in) :: ks(nx, ny, nzp1)
      integer, intent(out) :: bad_count

      integer :: i, j, k

      bad_count = 0
      do concurrent(k=2:nzp1 - 1, j=1:ny, i=1:nx) reduce(+:bad_count)
         if (kv(i, j, k) < 0.0_wp .or. kv(i, j, k) /= kv(i, j, k)) bad_count = bad_count + 1
         if (kt(i, j, k) < 0.0_wp .or. kt(i, j, k) /= kt(i, j, k)) bad_count = bad_count + 1
         if (ks(i, j, k) < 0.0_wp .or. ks(i, j, k) /= ks(i, j, k)) bad_count = bad_count + 1
      end do
   end subroutine vmix_guard_impl

   pure function ocean_vmix_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the vertical mixing slot
      !! (0 when unallocated). One arr_bytes term per array — add a
      !! term here when a new allocatable joins the type.
      class(ocean_vmix_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%bl_depth) &
               + arr_bytes(this%b0) &
               + arr_bytes(this%kv) &
               + arr_bytes(this%kt) &
               + arr_bytes(this%ks) &
               + arr_bytes(this%gamma_t) &
               + arr_bytes(this%gamma_s) &
               + arr_bytes(this%smooth_scratch) &
               + arr_bytes(this%kd_bg)
   end function ocean_vmix_bytes

#include "rdb_tracer_conc.inc"

end module rdb_ocean_vmix
