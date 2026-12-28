!! Physical constants and working precision for the tidal solver
module rdb_constants
   !! Working precision kind parameter and physical constants.
   use pic_types, only: dp, sp
   implicit none
   private

   public :: wp
   public :: GRAVITY, RHO_WATER, OMEGA_EARTH
   public :: CP_WATER, SEAWATER_CP_DEFAULT
   public :: LATENT_HEAT_VAPORIZATION
   public :: DRY_TOLERANCE, SAME_VALUE_RTOL
   public :: NH_MIN_DEPTH
   public :: THIN_LAYER_THRESHOLD
   public :: H_VANISHED, H_DIV_EPS
   public :: LAND_DEPTH_THRESHOLD
   public :: FROUDE_CAP
   public :: PI, TWO_PI, DEG2RAD, RAD2DEG
   public :: WS_LANES
   public :: VCOORD_LAGRANGIAN, VCOORD_EULERIAN_Z, &
             VCOORD_SIGMA, VCOORD_ZSIGMA, VCOORD_ZSTAR, &
             VCOORD_ZSTAR_FULL, VCOORD_ZSTAR_SIGMA, VCOORD_Z_FIXED, &
             VCOORD_RHO, VCOORD_HYCOM
   public :: REMAP_PCM, REMAP_PLM, REMAP_PPM, REMAP_PPM_H4, REMAP_PQM
   public :: KEPS_STAB_CONSTANT, KEPS_STAB_GALPERIN, KEPS_STAB_CANUTO
   public :: FRHAT_ARITHMETIC, FRHAT_HYBRID, parse_frhat_scheme

#ifdef RDB_DOUBLE_PRECISION
   integer, parameter :: wp = dp
      !! Working precision kind parameter (double)
#else
   integer, parameter :: wp = sp
      !! Working precision kind parameter (single)
#endif

   real(wp), parameter :: GRAVITY = 9.80665_wp
      !! Gravitational acceleration (m/s^2)
   real(wp), parameter :: RHO_WATER = 1035.0_wp
      !! Seawater density (kg/m^3)
   real(wp), parameter :: OMEGA_EARTH = 7.2921e-5_wp
      !! Earth angular velocity (rad/s)
   real(wp), parameter :: CP_WATER = 4000.0_wp
   real(wp), parameter :: SEAWATER_CP_DEFAULT = 3992.0_wp
      !! Seawater heat capacity (J/(kg K)): MOM6 `C_P` as set by ACCESS-OM3. Default of
      !! `[ocean.eos] c_p` under both T/S conventions; the exact TEOS-10 value
      !! cp0 = 3991.86795711963 is opt-in.
      !! Specific heat capacity of seawater (J/(kg K)). Converts surface heat flux Q_net [W/m^2]
      !! to kinematic heat flux Q_net/(rho_0*cp) [m K/s].
   real(wp), parameter :: LATENT_HEAT_VAPORIZATION = 2.5e6_wp
      !! Latent heat of vaporization of water (J/kg); representative near-surface value
      !! (2.501e6 at 0 degC). A net evaporation E [m/s] withdraws a heat flux
      !! rho_water*E*L_v [W/m^2] from the top of the water column.
   real(wp), parameter :: DRY_TOLERANCE = 1.0e-6_wp
      !! Minimum depth to consider a cell wet (m)
   real(wp), parameter :: NH_MIN_DEPTH = 1.0e-1_wp
      !! Minimum depth for non-hydrostatic pressure operations (m).
      !! Cells shallower than this are treated as hydrostatic to avoid
      !! 1/h singularities in the NH Poisson operator.
   real(wp), parameter :: THIN_LAYER_THRESHOLD = 1.0e-3_wp
      !! Below this depth, momentum is zeroed to prevent
      !! huge velocities at wet/dry fronts (m)

   ! ---- Thin-layer constants of record (ocean-path semantic split, D4 taxonomy) ----
   real(wp), parameter :: H_VANISHED = 1.5e-4_wp
      !! Dynamic-vanish threshold (m). A layer thinner than this is VANISHED: skip or merge into a
      !! neighbour, never clamp. Gate a division by `h_layer` for a PHYSICAL result on this. Tests
      !! are STRICT `>`: a layer exactly on the marker reads as vanished (the geometric vcoord
      !! families rely on it, `rdb_vcoord :: vcoord_h_min_role`).
      !!
      !! **Do not hand-roll the predicate.** Tracers are CONCENTRATION, so a filler (`h <=
      !! H_VANISHED`) keeps the last concentration it held. Use `rdb_vl_is_live` and
      !! `rdb_vl_column_conc` (`src/shared_module_utilities/rdb_vanished_layer.inc`); the deliberate
      !! substitutes are tabled in `docs/codebase/CONTRACTS.md`.
   real(wp), parameter :: H_DIV_EPS = 1.0e-20_wp
      !! Pure division-safety epsilon (m), far below any physical thickness: `1/(h+H_DIV_EPS)`
      !! only prevents a 1/0. Use where a divisor is ALREADY guaranteed positive (MOM6
      !! `H_subroundoff` role).
   real(wp), parameter :: SAME_VALUE_RTOL = max(1.0e-9_wp, 64.0_wp*epsilon(1.0_wp))
      !! Relative tolerance for "these two reals are the same number" (a step against a
      !! step, a seam column against its partner). 1e-9 in fp64; 7.6e-6 in fp32, where a
      !! bare 1e-9 is below round-off and refuses equal values.
   real(wp), parameter :: LAND_DEPTH_THRESHOLD = 2.0_wp
      !! Cell bathymetry depth (m, positive-down) below which an ocean cell
      !! is treated as LAND for surface-forcing masking.  Consumed by
      !! `ocean_state_seed_from_cfg` to populate `multilayer%wet_mask`.
   real(wp), parameter :: PI = 4.0_wp*atan(1.0_wp)
      !! Pi
   real(wp), parameter :: TWO_PI = 8.0_wp*atan(1.0_wp)
      !! 2*Pi
   real(wp), parameter :: DEG2RAD = PI/180.0_wp
      !! Degrees → radians conversion factor.
   real(wp), parameter :: RAD2DEG = 180.0_wp/PI
      !! Radians → degrees conversion factor.
   real(wp), parameter :: FROUDE_CAP = 10.0_wp
      !! Maximum Froude number allowed at wet/dry fronts.
      !! If |u|/sqrt(g*h) exceeds this, momentum is rescaled.
      !! Physical flows rarely exceed Fr=3; Fr=10 is very permissive.

#ifdef RDB_GPU_OFFLOAD
   integer, parameter :: WS_LANES = 32
#else
   integer, parameter :: WS_LANES = 1
#endif
      !! Lane width of a WARP-BLOCKED column workspace: per-column scratch of a `do concurrent`
      !! kernel lives here, or in a 3-D field it can overwrite, never in a per-thread array sized by
      !! a compile-time layer bound, so no kernel limits `nz`. A column array is
      !! `x(WS_LANES, nz + 1)` indexed `x(1, k)`; with many arrays live the slot goes in the layer
      !! index instead (see FORTRAN_STYLE.md). Worker `w` of the `nwork` persistent workers owns
      !! lane `mod(w-1, WS_LANES)+1` of block `(w-1)/WS_LANES+1`. Keep `WS_LANES` a compile-time
      !! constant (a runtime lead dimension is measurably slower). The `rdb_remap_column` cores take
      !! the stride as dummy `ld` (1 for plain columns, `WS_LANES` from a kernel), which folds to a
      !! constant only where the core inlines (`rdb_remap_column_core.inc`). Size `nwork` to fill
      !! whole waves (`rdb_array_utils :: ws_balanced_nwork`). CPU builds use 1.

   ! ---- Vertical coordinate type constants ----

   integer, parameter :: VCOORD_LAGRANGIAN = -1
      !! Pure Lagrangian / isopycnal: `h_layer` evolves freely and is never remapped.
      !! `compute_target_h` returns the current `h` and the ALE remap is a no-op. Distinct from
      !! `VCOORD_EULERIAN_Z`: LAGRANGIAN tracks material surfaces, so for adiabatic flow it
      !! reproduces MOM6's `COORD_CONFIG="gprime"` NK=2 isopycnal layering.
      !! Parsed from "lagrangian" / "isopycnal".
   integer, parameter :: VCOORD_EULERIAN_Z = 0
      !! Ignore SSH when forming `target_h`; layer thicknesses follow the static `H * dsig(k)`
      !! decomposition (the ocean path's "leave the IC layers alone" default).
   integer, parameter :: VCOORD_SIGMA = 1
      !! Pure terrain-following sigma coordinate (default)
   integer, parameter :: VCOORD_ZSIGMA = 2
      !! z-sigma hybrid: z-levels in deep/steep, sigma in shallow
   integer, parameter :: VCOORD_ZSTAR = 4
      !! z-star "lite" (MOM6-like quasi-horizontal): single global
      !! `z_ref` pattern stretched proportionally per column by H/z_ref(nz).
      !! On the ocean path: MOM6 z*, also spelled "sigma_shelf_zstar"
      !! (`rdb_vcoord :: vcoord_is_sigma_shelf_zstar`).
   integer, parameter :: VCOORD_ZSTAR_FULL = 5
      !! z-star "full" MOM6: per-column `z_ref` anchored to local
      !! bathymetry with vanishing layers below the bed.  Surface
      !! layers stay at a fixed physical thickness independent of H
   integer, parameter :: VCOORD_ZSTAR_SIGMA = 6
      !! z*/sigma hybrid: smoothstep blend from pure sigma in shallow
      !! water (H ≤ depth_transition) to z*-lite in deep water
      !! (H ≥ depth_transition + blend_width).  Coastal wet/dry
      !! friendliness in shallow zones, SSH-tracking in deep zones
   integer, parameter :: VCOORD_Z_FIXED = 7
      !! Fixed-z interfaces with vanishing layers in shallow water. The ALE remap pulls
      !! `h_layer(k) -> h_target(k)` with targets from absolute-depth interfaces
      !! `z_target = (0, h_nominal, 2*h_nominal, ..., h_ref)`, `h_nominal = h_ref/nz_ml`, or
      !! under `[vcoord] z_fixed_profile = "list" | "tanh"` from a stretched per-layer table
      !! (`ocean_vcoord_t%z_fixed_zi`). In deep cells the interfaces stay at those depths; in
      !! shallow cells the bed-side layers vanish to a minimum thickness `h_min` while the
      !! surface layer absorbs the residual. Mirrors MOM6 `COORD_CONFIG = "gprime"`.
   integer, parameter :: VCOORD_RHO = 8
      !! Isopycnal coordinate. Interfaces are placed on prescribed potential-density surfaces
      !! `rho_target(0:nz)` (monotone-increasing, referenced to `rho_ref_pressure`) by inverting
      !! a PPM reconstruction of the column density. Bottom-up: `rho_target(0)` (lightest)
      !! anchors the surface interface (k=nz); `rho_target(nz)` (densest) the bed (k=1).
      !! Validation-grade alone (weakly-stratified columns collapse). See
      !! `rdb_ocean_vcoord :: ocean_vcoord_compute_target_h_rho_impl`.
   integer, parameter :: VCOORD_HYCOM = 9
      !! Hybrid z*/isopycnal coordinate (Bleck 2002, MOM6 `coord_hycom`). The same density-space
      !! inversion (`hybrid=.true.`) plus a bottom-up density monotonize before it and a z*
      !! nominal-floor sweep after it that pushes too-shallow interfaces down to a
      !! fixed-resolution surface band (metres, from the `z_fixed_profile` table). A z* band
      !! near the surface over an isopycnal interior. Reuses `rho_target` / `rho_ref_pressure`.

   ! ---- Vertical remapping method constants ----

   integer, parameter :: REMAP_PCM = 1
      !! Piecewise constant (0th order, donor cell)
   integer, parameter :: REMAP_PLM = 2
      !! Piecewise linear with minmod limiter (1st order)
   integer, parameter :: REMAP_PPM = 3
      !! Piecewise parabolic (2nd order, Colella & Woodward)
   integer, parameter :: REMAP_PPM_H4 = 4
      !! Piecewise parabolic with non-uniform 4th-order (H4) edge values: thickness-weighted
      !! edge estimate (White & Adcroft 2008) feeding the same Colella & Woodward parabola and
      !! monotonicity limiter as REMAP_PPM
   integer, parameter :: REMAP_PQM = 5
      !! Piecewise quartic (PQM_IH4IH3, White & Adcroft 2008): implicit-h4 edge values +
      !! implicit-h3 edge slopes + a quartic per-cell reconstruction with the White & Adcroft
      !! monotonicity limiter and a conservative quartic overlap integral. Requires nz >= 5;
      !! falls back to REMAP_PPM for thinner columns. Boundary cells are PCM.

   ! ---- k-epsilon stability-function scheme constants ----

   integer, parameter :: KEPS_STAB_CONSTANT = 0
      !! Constant c_mu (=0.09) / Pr_t (=1) -- standard high-Re k-epsilon
      !! (default; bit-identical to the original closure).
   integer, parameter :: KEPS_STAB_GALPERIN = 1
      !! Galperin et al. (1988) quasi-equilibrium stratification-aware
      !! stability functions (Mellor-Yamada level-2.5 algebraic form).
   integer, parameter :: KEPS_STAB_CANUTO = 2
      !! Canuto et al. (2001) Model A second-moment-closure stability functions
      !! (rational alpha_M / alpha_N form per Umlauf & Burchard 2003).

   ! ---- Barotropic face-layer-weight ("frhat") scheme constants ----

   integer, parameter :: FRHAT_ARITHMETIC = 0
      !! `[ocean.bt] frhat_scheme = "arithmetic"` (default). Every barotropic depth mean
      !! (`rdb_barotropic_coupling::derive_bt_from_layers`, `face_depth_mean_u/v`,
      !! `face_depth_mean_rem_u/v`, `apply_bt_correction`'s open/visc_rem folds,
      !! `compute_bt_rem_from_visc_rem`'s `av_rem`) weights each layer's face thickness by the
      !! arithmetic mean of the two abutting cells, `h_face(k) = 0.5*(h_L(k) + h_R(k))`.
   integer, parameter :: FRHAT_HYBRID = 1
      !! `[ocean.bt] frhat_scheme = "hybrid"` -- MOM6 `HVEL_SCHEME = HYBRID` (`btcalc`).
      !! Above the shallower of the two abutting columns' bed depths the face thickness is the
      !! arithmetic mean; below it, the harmonic mean `h_L*h_R/(h_L+h_R)`, with a linear blend
      !! across the transition layer. This suppresses the weight of a thin partial-bed layer
      !! next to a thick abutting one. See `rdb_barotropic_coupling::frhat_h_face_step`
      !! (`src/shared_module_utilities/rdb_frhat_face.inc`), a bottom-up port of MOM6's
      !! `e_u`/`D_shallow_u` recursion.

contains

   pure integer function parse_frhat_scheme(str, default_code) result(scheme)
      !! Convert an `[ocean.bt] frhat_scheme` input string to a
      !! `FRHAT_*` constant.  Unrecognised ⇒ `default_code` if given,
      !! else `FRHAT_ARITHMETIC`.
      character(len=*), intent(in) :: str
      integer, intent(in), optional :: default_code
      integer :: fallback
      fallback = FRHAT_ARITHMETIC
      if (present(default_code)) fallback = default_code
      select case (trim(adjustl(str)))
      case ("arithmetic", "ARITHMETIC")
         scheme = FRHAT_ARITHMETIC
      case ("hybrid", "HYBRID")
         scheme = FRHAT_HYBRID
      case default
         scheme = fallback
      end select
   end function parse_frhat_scheme

end module rdb_constants
