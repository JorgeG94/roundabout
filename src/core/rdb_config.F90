!! Runtime configuration (TOML input)
module rdb_config
   !! Reads simulation parameters from a TOML input file
   use pic_ascii, only: to_lower
   use pic_logger, only: logger => global_logger
   use pic_strings, only: to_string
   use rdb_constants, only: wp, DEG2RAD, SEAWATER_CP_DEFAULT
   use rdb_error_ring, only: fail, error_ring_push
   use rdb_ice_enthalpy, only: ice_t_freeze
   use rdb_ice_init, only: ice_ic_parse_conc_config, ICE_IC_CONC_INVALID
   use rdb_nml_schema, only: nml_schema_t, nml_group_t, &
                             nml_real, nml_int, nml_logical, nml_string, &
                             nml_enum, nml_real_array, nml_real_array_key_t
   use rdb_ocean_bulk_flux, only: bulk_flux_config_t, bulk_flux_config_n_iter_ok
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_CONFIG_PARSE, &
                               OCEAN_STATUS_ERR_CONFIG_VALIDATE
   implicit none
   private

   ! ------------------------------------------------------------------
   ! Retired coastal-legacy `[tracer]` linear-EOS quartet. `validate_config` fails loud when
   ! an input moves one off its historical default, naming the live `[ocean.ic]` replacement.
   ! The defaults are named here so the type declaration and the guard cannot drift apart.
   ! ------------------------------------------------------------------
   real(wp), parameter, public :: BT_DTBT_UNSET = -1.0e30_wp
      !! Sentinel for `[ocean.bt] dtbt` "not given".
   real(wp), parameter :: LEGACY_TRACER_S_REF = 0.0_wp
      !! Historical `[tracer] S_ref` default (PSU).
   real(wp), parameter :: LEGACY_TRACER_BETA_S = 0.78_wp
      !! Historical `[tracer] beta_S` default (kg/m^3 per PSU).
   real(wp), parameter :: LEGACY_TRACER_T_REF = 15.0_wp
      !! Historical `[tracer] T_ref` default (degC).
   real(wp), parameter :: LEGACY_TRACER_ALPHA_T = 0.17_wp
      !! Historical `[tracer] alpha_T` default (kg/m^3 per degC).

   public :: MAX_SW_BANDS
   public :: config_t
   public :: ocean_config_t, ocean_grid_config_t, &
             ocean_coriolis_config_t, ocean_thermo_config_t, &
             ocean_ice_config_t, ocean_ice_frazil_config_t, ocean_ice_ic_config_t, &
             ocean_ice_thermo_config_t, ocean_ice_sw_config_t, &
             ocean_ice_ridge_config_t, ocean_ice_atm_config_t, ocean_ice_dyn_config_t, &
             ocean_ice_fast_config_t, &
             ocean_ice_obc_config_t, ocean_ice_obc_edge_config_t, ocean_obc_data_config_t, &
             ocean_restore_config_t, &
             ocean_geothermal_config_t, &
             ocean_sponge_config_t, &
             ocean_tracers_config_t, &
             ocean_wombatlite_config_t, &
             ocean_bt_config_t, ocean_pgf_config_t, ocean_eos_config_t, &
             ocean_bdrag_config_t, &
             ocean_tdrag_config_t, &
             ocean_hdiff_config_t, &
             ocean_hvisc_config_t, ocean_vmix_config_t, &
             ocean_vdiff_config_t, &
             ocean_epbl_config_t, ocean_wave_speed_config_t, &
             ocean_foxkemper_config_t, &
             ocean_kappa_shear_config_t, &
             ocean_gm_config_t, ocean_varmix_config_t, &
             ocean_meke_config_t, &
             ocean_tidal_mixing_config_t, ocean_bbl_mixing_config_t, ocean_conv_config_t, ocean_tides_config_t, &
             ocean_porous_config_t, &
             ocean_psurf_config_t, &
             ocean_cavity_dyn_config_t, ocean_cavity_melt_config_t, &
             ocean_continuity_config_t, ocean_isopycnal_config_t, &
             ocean_topo_config_t, &
             ocean_ic_config_t, ocean_zinit_config_t, &
             ocean_data_config_t, &
             ocean_dataovr_config_t, dataovr_entry_config_t, &
             ocean_atm_forcing_config_t, &
             ocean_atm_slab_config_t, &
             ocean_diag_config_t, ocean_bc_config_t, &
             ocean_wetdry_config_t, ocean_mpi_config_t
   public :: read_config
   public :: read_config_from_toml_string
   public :: validate_config
   public :: diag_density_levels_ok, diag_requests_z
   public :: diag_monthly_ok
   public :: dataovr_entry_is_valid, dataovr_time_is_valid
   public :: dataovr_freshwater_needs_components, dataovr_any_tag_set
   public :: dataovr_runoff_needs_freshwater
   public :: dataovr_heat_salt_clobbers_ice
   public :: build_rdb_schema
   public :: resolve_bt_halo
   public :: bt_dtbt_is_set, bt_split_derived
   public :: bt_halo_auto_exclusion
   public :: p_top_has_producer
   public :: substep_drag_ignores_bdrag_form
   public :: bbl_glue_is_effective
   public :: atm_forcing_prereq_code, atm_forcing_prereq_message
   public :: ATM_PREREQ_OK, ATM_PREREQ_START_DATE, ATM_PREREQ_COMPONENTS, &
             ATM_PREREQ_CARTESIAN, ATM_PREREQ_FILELIST, ATM_PREREQ_SW_SOURCE, &
             ATM_PREREQ_DATAOVR, ATM_PREREQ_BULK_FLUX, ATM_PREREQ_N_ITER, &
             ATM_PREREQ_ORB_YEAR
   integer, parameter :: ATM_PREREQ_OK = 0
      !! `atm_forcing_prereq_code`: every prerequisite holds.
   integer, parameter :: ATM_PREREQ_START_DATE = 1
      !! `[time] start_date` is blank.
   integer, parameter :: ATM_PREREQ_COMPONENTS = 2
      !! `[ocean.forcing] enable_components` is off.
   integer, parameter :: ATM_PREREQ_CARTESIAN = 3
      !! `grid_config = "cartesian"` (no geographic lon/lat).
   integer, parameter :: ATM_PREREQ_FILELIST = 4
      !! A `filelist_<field>` path is blank.
   integer, parameter :: ATM_PREREQ_SW_SOURCE = 5
      !! `sw_pen_frac > 0` without `sw_source = "q_sw"`.
   integer, parameter :: ATM_PREREQ_DATAOVR = 6
      !! A `[ocean.dataovr]` wind/heat/evap/lprec file is set.
   integer, parameter :: ATM_PREREQ_BULK_FLUX = 7
      !! `[ocean.bulk_flux] enable` is not set.
   integer, parameter :: ATM_PREREQ_N_ITER = 8
      !! `[ocean.bulk_flux] n_iter < 1`.
   integer, parameter :: ATM_PREREQ_ORB_YEAR = 9
      !! `orb_year` is not the default (not wired into the coszen kernel).
   public :: ocean_bt_forcing_visc_rem_on
   public :: ocean_bt_renorm_visc_rem_on
   public :: ocean_bt_rem_from_visc_rem_on
   public :: ocean_bt_visc_rem_producer_on
   public :: cavity_draft_is_uniform
   public :: zfixed_cavity_nu_h_below_envelope
   public :: ZFIXED_CAVITY_NU_H_MIN
   public :: MAX_TIDAL_CONSTITUENTS
   public :: MAX_OCEAN_DIAG_Z_LEVELS
   public :: MAX_OCEAN_LAYER_RHO_INIT
   public :: MAX_ICE_HLIM_VALS
   public :: BT_HALO_AUTO_SENTINEL
   public :: BT_HALO_AUTO_WIDTH
   public :: BT_HALO_AUTO_MIN_NINNER
   public :: BT_HALO_AUTO_LADDER
   public :: ice_hlim_count
   public :: ice_hlim_spec_is_valid

   integer, parameter :: BT_HALO_AUTO_SENTINEL = -1
      !! `[ocean.bt] bt_halo` default: AUTO.  Resolved at configure (in the
      !! engine, where `compute_size` and the feature flags are known): one
      !! rank => 0; any configuration the `bth*` / `bthx*` cases of
      !! `test_ocean_decomp_bitid_mpi` do not prove bitwise => 0; else
      !! `BT_HALO_AUTO_WIDTH` capped by `n_inner` and the tile.  See
      !! `resolve_bt_halo`.
   integer, parameter :: BT_HALO_AUTO_WIDTH = 8
      !! The width AUTO aims for (before the `n_inner` and tile caps).
   integer, parameter :: BT_HALO_AUTO_LADDER(3) = [8, 4, 2]
      !! The widths AUTO may pick (each has a `bth*` case in
      !! `test_ocean_decomp_bitid_mpi`): the widest not above the target, the
      !! `n_inner` cap and the tile.
   integer, parameter :: BT_HALO_AUTO_MIN_NINNER = 4
      !! AUTO stays at 0 when the barotropic solve has fewer substeps than this.

   real(wp), parameter :: ZFIXED_CAVITY_NU_H_MIN = 2.0_wp
      !! Lower envelope of `[ocean.hvisc] nu_h` (m²/s) under
      !! `vcoord_type = "z_fixed"` x `[ocean.cavity_dyn] enable`.  Below
      !! it `validate_config` WARNS (see
      !! `zfixed_cavity_nu_h_below_envelope` for the measurement).

   integer, parameter :: MAX_TIDAL_CONSTITUENTS = 10
      !! Maximum number of tidal constituents
   integer, parameter :: MAX_OCEAN_DIAG_Z_LEVELS = 128
      !! Maximum number of z-levels for ocean-diag z_fixed output vgrid.
      !! [C1] Raised 64 -> 128 for ACCESS-OM3 parity: the 75-level OM3
      !! z* grid needs every model interface available as a z_fixed/
      !! sigma/zstar/density diag level.  Sizes four fixed `config_t`
      !! arrays only (`z_levels`, `sigma_levels`, `zstar_levels`,
      !! `rho_levels`, all host-side input storage, never mapped to
      !! device); the diag manager's actual output buffers are
      !! allocated to the USED count (`n_z_levels`, ...), not this bound.
      !! Existing inputs are unaffected: `n_z_levels` (etc.) they set
      !! stays <= 64, so this is bit-identical for them.
   integer, parameter :: MAX_OCEAN_LAYER_RHO_INIT = 64
      !! Maximum number of per-layer density init entries.
   integer, parameter :: MAX_Z_FIXED_DZ = 128
      !! Maximum number of `[vcoord] z_fixed_dz` entries (nominal
      !! `z_fixed` layer thicknesses).
   integer, parameter :: MAX_X_WIDTHS = 1024
      !! Maximum number of `[mpi] x_widths` entries (explicit tile-column widths, one per
      !! process column, so also the largest `px` that can use them).
   integer, parameter :: MAX_SW_BANDS = 6
      !! Maximum number of penetrating-shortwave bands under
      !! `[ocean.thermo] sw_scheme = "manizza05"`.
   real(wp), parameter :: CFL_BT_SAFETY_DEFAULT = 0.65_wp
      !! Default `[ocean.bt] cfl_bt_safety`; `validate_config` compares against it.
   integer, parameter :: MAX_ICE_HLIM_VALS = 16
      !! Maximum number of `[ocean.ice] hlim` entries a user may STATE
      !! (PR-58). Caps how many edges may be listed, not `ncat` (unbounded
      !! elsewhere) — production ITDs are 5-10 categories, so 16 is a
      !! generous soft cap; exceeding it is not possible for `ncat<=15`,
      !! and for larger `ncat` the remaining edges simply extrapolate
      !! (`ice_hlim_spec_is_valid`).  Deliberately NOT matched to
      !! `MAX_OCEAN_LAYER_RHO_INIT` (64) — that cap is dimensioned by
      !! `nz`, this one by `ncat+1`.

   ! Nested ocean config — one sub-type per concern, nested under
   ! `config_t%ocean`.

   type :: ocean_grid_config_t
      !! `[ocean.grid]`: horizontal-grid generator + geometry knobs.
      character(len=16) :: grid_config = "cartesian"
         !! Grid generator: "cartesian" (default, uniform), "spherical"
         !! (lon-lat sector), "supergrid" (MOM6 mosaic NetCDF), "tripolar".
      real(wp) :: lon_west = 0.0_wp
         !! West edge of the physical domain (degrees) — spherical only.
      real(wp) :: lat_south = 0.0_wp
         !! South edge of the physical domain (degrees) — spherical only.
      real(wp) :: rad_earth = 6.378e6_wp
         !! Earth radius for the spherical metric (m).
      character(len=256) :: supergrid_file = ""
         !! Path to the MOM6 supergrid NetCDF — "supergrid" only.
      character(len=16) :: coriolis_scheme = "beta_plane"
         !! Coriolis source for the metrics f-fill: "beta_plane" (default,
         !! f_0 + beta*y) or "planetary" (2*omega*sin(geolat)).
      real(wp) :: omega = 7.2921e-5_wp
         !! Planetary rotation rate (rad/s) — used by "planetary".
      real(wp) :: phi_join = 65.0_wp
         !! Join latitude (degrees) for "tripolar": lon-lat below, bipolar
         !! Arctic cap above.
      real(wp) :: lon_pole = 100.0_wp
         !! Longitude (degrees) of the first tripolar cap pole; partner at
         !! `lon_pole + 180`.
      character(len=16) :: axis_units = "meters"
         !! Units of the Cartesian domain extent (`grid_config="cartesian"`),
         !! mirroring MOM6 AXIS_UNITS: "meters" (default), "degrees", "km".
         !! With "degrees"/"km" the domain is sized by `len_lon`/`len_lat`
         !! below and `[grid] dx`/`dy` are DERIVED (ignored as inputs).
         !! "meters" ⇒ `[grid] dx`/`dy` used verbatim (bit-identical).
      real(wp) :: len_lon = 0.0_wp
         !! Total x-extent of the Cartesian domain in `axis_units` (MOM6
         !! LENLON).  <= 0 (default) ⇒ unset.  > 0 ⇒ a uniform
         !! `dx = to_metres(len_lon)/nx` is derived, where for "degrees"
         !! `to_metres(v) = rad_earth·v·π/180` (arc length, no cos(lat) —
         !! MOM6 cartesian) and for "km" `to_metres(v) = 1000·v`.
      real(wp) :: len_lat = 0.0_wp
         !! Total y-extent of the Cartesian domain in `axis_units` (MOM6
         !! LENLAT).  Paired with `len_lon`; > 0 ⇒ `dy = to_metres(len_lat)/ny`.
      !! NOTE: spherical cell sizes reuse `[grid] dx`/`dy` as dlon/dlat
      !! in DEGREES when `grid_config="spherical"`.
   end type ocean_grid_config_t

   type :: ocean_coriolis_config_t
      !! `[ocean.coriolis]`.
      character(len=16) :: form = "sadourny"
         !! Coriolis-advection variant: "sadourny" (default, enstrophy form),
         !! "sadourny_energy" (energy-conserving transport form q·vh),
         !! "sadourny_hk" (Hollingsworth-Källén).
      character(len=16) :: pv_adv_scheme = "centered"
         !! PV face-interpolation scheme, orthogonal to `form` (Sadourny path
         !! only): "centered" (default, 2-point corner average ⇒ bit-identical)
         !! or "weno3"/"weno5"/"weno7" — upwind-biased WENO-Z reconstruction of
         !! the corner absolute vorticity onto the velocity faces (MOM6
         !! WENOVI{3,5,7}TH), sharpening submesoscale PV fronts without the
         !! centred form's global dissipation.  weno5/weno7 (radius-3/4
         !! stencils) require `nghost >= 3`/`4` (fail-loud otherwise).
      logical :: use_state_fluxes = .false.
         !! MOM6 mass-consistent CorAdCalc: the mom6 corrector's
         !! Coriolis-adv consumes the predictor continuity's renormalised
         !! transports (`ms%mass_flux_*_layer` — the uh/vh from the same
         !! solve that produced `u_av`) instead of recomputing `u·h_face`
         !! from the evaluation-state prognostics.  Requires
         !! `form="sadourny_energy"` + `[ocean.bt] split_scheme="pred_corr"`
         !! (fail-loud).  Default `.false.` = bit-identical.
      character(len=16) :: corner_h = "cell_mean"
         !! PV corner-thickness construction for the energy scheme (fail-loud elsewhere).
         !! `"cell_mean"` (default): wet-area-weighted 4-cell mean, floored at `H_MIN_PV`.
         !! `"mom6_area"`: MOM6's `q = abs_vort*Area_q/(hArea_q + vol_neglect)`.
         !! The two agree above the floor. They differ only in the vanishing-thickness guard:
         !! `q` is capped at `abs_vort/H_MIN_PV` here but not in MOM6, so MOM6's `q` is larger
         !! at sub-`H_MIN_PV` corners. A round-off no-op for realistic layers (`h >~ 1e-12`).
      logical :: bound_coriolis = .false.
         !! MOM6 `BOUND_CORIOLIS`: clamp the
         !! Coriolis acceleration into the range of the four
         !! neighbouring VELOCITY-form estimates `(f+ζ)·v` BEFORE the KE-gradient
         !! subtraction.  Kills the thin-layer PV blow-up: `q=(f+ζ)/h_corner`
         !! is huge at a vanishing edge and `q·vh` can inject an acceleration
         !! the local velocity field cannot support; the `(f+ζ)·v` bound caps
         !! it.  `form="sadourny_energy"`, or `form="sadourny"` (enstrophy) with
         !! `pv_adv_scheme="centered"`; `sadourny_hk` and the WENO PV variants
         !! fail loud.  MOM6's double-gyre control run enables it.  Default
         !! `.false.` ⇒ untaken branch ⇒ bit-identical.
   end type ocean_coriolis_config_t

   type :: ocean_thermo_config_t
      !! Thermodynamics master switches + scalar surface fluxes.
      logical :: enable_thermodynamics = .true.
         !! When `.true.` (default), the dyn step runs EOS + tracer
         !! advection + vertical mixing.  `.false.` = adiabatic.
      real(wp) :: q_heat = 0.0_wp
         !! Scalar net surface heat flux (W/m^2, positive down).
      real(wp) :: q_salt = 0.0_wp
         !! Scalar net surface salt flux (g salt/m^2/s, positive =
         !! surface salinifies): 1000 times the salt mass flux in kg/m^2/s.
      real(wp) :: sw_pen_frac = 0.0_wp
         !! Penetrating fraction of `q_heat` as a two-band exponential
         !! (Paulson & Simpson 1977).  0 = off.
      real(wp) :: sw_band_ratio = 0.58_wp
         !! Band-1 weight `R` of the two-band shortwave decay (Jerlov type I).
      real(wp) :: sw_zeta1 = 0.35_wp
         !! Band-1 (red/near-IR) e-folding depth (m).
      real(wp) :: sw_zeta2 = 23.0_wp
         !! Band-2 (blue/green) e-folding depth (m).
      real(wp) :: sw_bed_absorb_minthick = 1.0_wp
         !! Minimum water thickness (m) over which the penetrating shortwave
         !! still left at the bed is absorbed (MOM6 `PEN_SW_ABSORB_MINTHICK`).
         !! The residual is spread, thickness-weighted, over the deepest live
         !! layers until they hold at least this much water.  `0` puts it
         !! all in the deepest live layer (the pre-2026-12 rule).
      character(len=32) :: sw_source = "net_heat"
         !! (PR-21) Irradiance source for shortwave penetration + the
         !! boundary-layer SW coupling.  `"net_heat"` (default,
         !! bit-identical): `I0 = sw_pen_frac*q_heat`.  `"q_sw"`:
         !! `I0 = sw_pen_frac*q_sw` (the dedicated >= 0 shortwave
         !! component) — kills the night-time negative-`I0` hazard;
         !! REQUIRES `[ocean.forcing] enable_components=true`
         !! (validate_config aborts otherwise).
      character(len=32) :: kpp_sw_method = "mxl_sw"
         !! (PR-21) KPP boundary-layer shortwave method (MOM6
         !! `KPP_SHORTWAVE_METHOD`): `all_sw` | `mxl_sw` (default) |
         !! `lv1_sw`.  Only the SW absorbed inside the boundary layer
         !! stabilises `B_0`.  Inert at `sw_pen_frac = 0` ⇒ bit-identical.
      logical :: epbl_sw_ctke = .true.
         !! (PR-21) Charge the EPBL TKE ledger for penetrating shortwave
         !! (the in-layer PE-cost `Phi(tau)` shape).  Inert at
         !! `sw_pen_frac = 0` ⇒ bit-identical.
      character(len=16) :: sw_scheme = "default"
         !! Penetrating-shortwave scheme. `"default"`: two-band Paulson & Simpson (1977) decay
         !! (`sw_pen_frac`, `sw_band_ratio`, `sw_zeta1/2`). `"manizza05"`: chlorophyll-dependent
         !! N-band scheme of Manizza et al. (2005, GRL 32, L05603); the whole shortwave splits
         !! into bands, each decaying as `exp(-kappa_n z)` with `kappa_n(chl)`. Requires
         !! `sw_chl_file`; `sw_pen_frac` must be 0 or 1, else `validate_config` refuses.
         !! The deposition kernel, KPP `B_0` and the EPBL SW TKE ledger share the opacities.
      integer :: sw_nbands = 3
         !! Number of bands under `"manizza05"` (3 .. MAX_SW_BANDS).  Band
         !! 1 = blue, 2 = red, the near-infrared share is split evenly over
         !! bands 3..n.  Bands beyond 3 need their own `sw_opacity_coef` /
         !! `sw_chl_power` entries.
      real(wp) :: sw_blue_frac = 0.5_wp
         !! Blue share of the visible band (MOM6 `BLUE_FRAC_SW`).  The
         !! visible band is `0.42` of the total shortwave.
      character(len=256) :: sw_chl_file = ""
         !! NetCDF climatology of surface chlorophyll (mg m-3) on the model
         !! horizontal grid, read monthly-cyclic over a 365-day year whose
         !! day 0 is model `t = 0`.  Required under `"manizza05"`.
      character(len=64) :: sw_chl_var = "CHL"
         !! Variable name of the chlorophyll field in `sw_chl_file`.
      real(wp) :: sw_opacity_coef(2*MAX_SW_BANDS) = [0.0232_wp, 0.074_wp, 0.225_wp, &
                                                     0.037_wp, 2.86_wp, 0.0_wp, &
                                                     0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, &
                                                     0.0_wp, 0.0_wp]
         !! Manizza (2005) opacity coefficients `(a_n, b_n)` pairs, m-1:
         !! `kappa_n = a_n + b_n * chl**p_n`.  Defaults are the three-band
         !! values (MOM6 `OPACITY_VALUES_MANIZZA`).
      real(wp) :: sw_chl_power(MAX_SW_BANDS) = [0.674_wp, 0.629_wp, 0.0_wp, &
                                                0.0_wp, 0.0_wp, 0.0_wp]
         !! Chlorophyll exponents `p_n` (MOM6 `CHOROPHYLL_POWER_MANIZZA`).
      real(wp) :: sw_opacity_land = 10.0_wp
         !! Opacity assigned to land columns, m-1 (`OPACITY_LAND_VALUE`).
   end type ocean_thermo_config_t

   type :: ocean_forcing_config_t
      !! `[ocean.forcing]`: PR-12 surface-flux component-set gate.
      !! Default OFF ⇒ bit-identical (no component array allocated, no
      !! assembler kernel runs; `ocean_surface_flux_t%Q_heat`/`Q_salt`
      !! are filled exactly as `[ocean.thermo]` always has).
      logical :: enable_components = .false.
         !! Allocate the surface-flux component set (`q_sw`, `evap`,
         !! `heat_content_*`, ...) on `ocean_surface_flux_t` and run
         !! `ocean_surface_flux_assemble` every thermo step to derive
         !! `Q_heat`/`Q_salt` from it.  Individual components carry no
         !! knobs of their own — they are filled by fillers (readers,
         !! the ice coupler, ...), not by this input.
      character(len=16) :: freshwater = "none"
         !! Surface fresh-water MASS fluxes (`lprec`, `fprec`, `evap`, `lrunoff`, `frunoff`).
         !! `"none"` (default): enthalpy only. `"virtual"`: net `F` (kg m-2 s-1, into the ocean)
         !! becomes virtual salt flux `-S_surf*F` (slot `salt_fw`); no column mass moves
         !! (Griffies et al. 2001). `"mass"`: real volume enters or leaves the first live layer,
         !! evaporation passed down the column, tracers diluted or concentrated; virtual salt
         !! flux kept for boundary-layer buoyancy only. Refused with sea ice, `eulerian_z` or
         !! `lagrangian` vcoords, wet/dry, the ice-shelf cavity, and `dt_tracer_advect_ratio > 1`
         !! with `diabatic_first`. Needs `enable_components`.
      real(wp) :: fw_evap_cfl_limit = 0.8_wp
         !! `freshwater = "mass"` only: the largest fraction of a live layer's
         !! thickness one evaporative withdrawal may take (MOM6 `EVAP_CFL_LIMIT`);
         !! the unmet remainder is passed down the column.  Range (0, 1].
      character(len=16) :: runoff_under_shelf = "conserve"
         !! What `lrunoff`/`frunoff` do on a cell covered by an ice shelf (`[ocean.cavity_dyn]`;
         !! no effect without one). In both modes the water enters the first live layer under the
         !! ice in full, at that layer's temperature. `"conserve"` (default): with the cooling from
         !! melting `frunoff`. `"mom6"`: that cooling is dropped on covered cells, as in MOM6, where
         !! `add_shelf_flux` scales the latent heat by the open fraction but not the runoff.
   end type ocean_forcing_config_t

   type :: ocean_ice_config_t
      !! `[ocean.ice]`: sea-ice model master switch + category/layer
      !! counts (SIS2 port, `PLAN_SEA_ICE.md`).  PR 0 scaffold — the knobs
      !! size the gated `ocean_sea_ice_t` slot.  PR 3c adds the v1 scalar
      !! restoring atmospheric-forcing filler (`air_temp`/`restore_lambda`/
      !! `sw_down`) that drives the column live in the driver.  Default OFF
      !! ⇒ byte-identical.
      logical :: enable = .false.
         !! Master switch.  Off (default) ⇒ the sea-ice slot is never
         !! initialised, mapped, or stepped ⇒ byte-identical.
      integer :: ncat = 5
         !! Number of ice thickness categories (category 0 = open water;
         !! SIS2 default 5).
      real(wp) :: hlim(MAX_ICE_HLIM_VALS) = -1.0_wp
         !! PR-58: ITD category lower thickness edges (m), overriding the
         !! hardcoded SIS2 default table. `-1.0` sentinel (all entries) =
         !! unset.  Semantics when set: `hlim(1..n)` where `n` is the
         !! leading non-sentinel run, `2 <= n <= ncat+1`, strictly
         !! increasing, `hlim(1) > 0`.  Fills `h_lim(1..min(ncat+1,n))`;
         !! the remainder extrapolates by constant width,
         !! `h_lim(k) = 2*h_lim(k-1) - h_lim(k-2)`.  Unset => the
         !! hardcoded SIS2 default table, byte-identical (default-off
         !! house rule).  See `ice_hlim_count`/`ice_hlim_spec_is_valid`.
      integer :: nk_ice = 2
         !! Vertical ice layers per category (2 = Winton two-layer, v1).
      real(wp) :: air_temp = 0.0_wp
         !! Prescribed slab-atmosphere air temperature (degC) for the v1
         !! restoring atmospheric-forcing filler. `SF(T) = restore_lambda*(T - air_temp)`.
      real(wp) :: restore_lambda = 0.0_wp
         !! Surface-flux restoring coefficient (W/m^2/K), i.e. dSF/dT of the
         !! linearized SEB. 0 (default) => a passive column (dsf_dt=0, sf_0=0):
         !! no thermostat, so no restoring drive. A production melt season uses
         !! ~20. NOTE: with restore_lambda=0 the seam fields are (0,0,sw_down)
         !! => the column feels only shortwave + basal flux.
      real(wp) :: sw_down = 0.0_wp
         !! Downwelling shortwave into the ice top (W/m^2) for the v1 filler.
      real(wp) :: snowfall = 0.0_wp
         !! Uniform frozen-precipitation rate onto the ice top (kg/m^2/s)
         !! for the v1 restoring atmospheric-forcing filler (PR 26). Spread
         !! onto the `atm_fprec` seam exactly like `sw_down` -> `atm_sw_dn`.
         !! 0 (default) => byte-identical (`has_snowfall=.false.`, the new
         !! kernels never fire).

      ! ---- PR-27: snow-ice flooding ----
      logical :: snow_ice = .false.
         !! Archimedes freeboard snow-ice conversion (SIS2
         !! `ice_resize_SIS2` final block; diagnosed as SN2IC). When the
         !! snow load submerges the snow-ice interface, convert the
         !! submerged snow mass to ice in the top layer. Default OFF =>
         !! byte-identical.

      ! ---- OM3 FRAZIL / BOUND_SALINITY ----
      logical :: frazil_column = .false.
         !! Full-column frazil (OM3 `FRAZIL`): a bottom-up sweep with a
         !! rising heat carry, instead of clamping the surface layer only
         !! (`rdb_ice_frazil%ice_frazil_accumulate_column`).  Default OFF
         !! (surface-only clamp at p = 0) => byte-identical.
      logical :: pressure_dependent_frazil = .false.
         !! OM3 `PRESSURE_DEPENDENT_FRAZIL`: evaluate the freezing point at
         !! the hydrostatic layer-centre pressure `g rho0 z` (surface
         !! pressure zero).  Used only with `frazil_column`.
      logical :: reclaim_frazil = .true.
         !! OM3 `RECLAIM_FRAZIL`: spend the standing frazil bank on a warm
         !! surface layer before the sweep.  Default `.true.` (the OM3
         !! value) but USED ONLY with `frazil_column`; inert otherwise.
      logical :: ledger = .false.
         !! `scheme = "cice"` only: run the named-term conservation ledger
         !! (`rdb_ice_ledger_terms`) every ice step, restart-carried, and print its
         !! residual line at the console cadence.  Default off: the step takes none of
         !! it and the run is bit-identical.
      real(wp) :: hfreeze = -1.0_wp
         !! Depth cap [m] of the melt-potential integral
         !! (`rdb_ice_melt_potential`; OM3 `HFREEZE` = 10): the sea ice's
         !! `frzmlt` integrates ocean heat above freezing over
         !! `min(hfreeze, boundary-layer depth)`.  -1 (default) = OFF, the
         !! provider is never called => byte-identical; otherwise > 0.
      logical :: bound_salinity = .false.
         !! OM3 `BOUND_SALINITY`: after the surface salt flux (and so the
         !! ice-ocean salt exchange) is applied each thermo step, set
         !! `S = max(S, min_salinity)` in the top layer.  NON-CONSERVING:
         !! it only acts if the ice asks for more salt than the layer
         !! holds, and the created salt is not in the salt budget.
      real(wp) :: min_salinity = 0.0_wp
         !! OM3 `MIN_SALINITY` floor (g/kg or PSU) for `bound_salinity`.

      ! ---- PR 4b: category ice transport + compress_ice ----
      logical :: transport = .false.
         !! Enable horizontal category ice/snow transport
         !! (`rdb_ice_transport%ice_transport_step`) — SIS2's default
         !! (velocity, non-merged) `ice_cat_transport` path. Default OFF ⇒
         !! byte-identical for every existing nml/test (house rule).
      integer :: adv_substeps = 1
         !! Advective sub-iterations per transport call (SIS2 `NSTEPS_ADV`,
         !! default 1). `dt_adv = dt_therm / adv_substeps`.
      real(wp) :: roll_factor = 1.0_wp
         !! SIS2 `SEA_ICE_ROLL_FACTOR` — thin-ice rolling floor in
         !! `cell_ave_state_to_ice_state`. 0 disables rolling.

      ! ---- PR 5: C-grid EVP ice dynamics ----
      logical :: dynamics = .false.
         !! EVP rheology master switch (`rdb_ice_evp%ice_evp_step`).
         !! Default off => byte-identical (the transport sampler keeps
         !! filling `u_ice`/`v_ice` from the ocean surface layer).
      logical :: a_face_stress = .false.
         !! Weight the wind stress AND the ice-ocean drag in the EVP momentum balance by the face ice
         !! concentration `a_u = 0.5*(ci(i-1,j) + ci(i,j))` (on an open face `ice_ocean_stress_flux_impl`'s
         !! `a_u`): `m du/dt = grad.sigma + a*(tau_a - tau_w)` (Hibler 1979 eq. 1), and the ice<->ocean
         !! momentum exchange closes at every fractional cover, not just in steady free drift. Under bulk
         !! forcing the ocean takes the drag with the concentration AFTER the ice thermodynamics and
         !! transport: once per thermo interval the exchange is off by `(a_new - a_old)*fxoc`. Both terms
         !! must be weighted together: the wind alone turns a leak that is zero at steady free drift into
         !! a permanent one. Default off => byte-identical.
      real(wp) :: p0 = 2.75e4_wp
         !! SIS2 `ICE_STRENGTH_PSTAR` — ice-strength pressure constant [Pa].
      real(wp) :: c0 = 20.0_wp
         !! SIS2 `ICE_STRENGTH_CSTAR` — ice-strength exponent constant [nondim].
      real(wp) :: ec = 2.0_wp
         !! SIS2 `ICE_YIELD_ELLIPTICITY` — yield-curve axis ratio [nondim].
         !! 0 => cavitating-fluid rheology (str_t/str_s stay exactly 0).
      real(wp) :: cdw = 3.24e-3_wp
         !! SIS2 `ICE_CDRAG_WATER` — ice-ocean drag coefficient [nondim].
      real(wp) :: rho_ocean = 1030.0_wp
         !! SIS2 `RHO_OCEAN` — ice-drag reference density [kg/m^3].
         !! Deliberately independent of the ocean's `rho0` (usually 1035).
      integer :: evp_sub_steps = 432
         !! SIS2 `NSTEPS_DYN` — EVP subcycles per slow (outer) step.
      real(wp) :: del_sh_min_scale = 2.0_wp
         !! SIS2 `ICE_DEL_SH_MIN_SCALE` — viscosity-floor scale [nondim].
      real(wp) :: tdamp = -0.2_wp
         !! SIS2 `ICE_TDAMP_ELASTIC`. `>0` => seconds; `==0` =>
         !! `max(0.2*dt_slow, 3*dt)`; `<0` => `max(-tdamp*dt_slow, 3*dt)`.

      ! ---- PR 36: EVP velocity CFL truncation + PROJECT_ICE_CONCENTRATION ----
      real(wp) :: cfl_trunc = 0.0_wp
         !! SIS2 `CFL_TRUNCATE` (SIS2 default **0.5**) — transport-CFL
         !! ceiling on the FINAL ice velocity the EVP call hands to
         !! transport: `|u| <= 0.95*cfl_trunc*areaT(donor)/(dt_transport*
         !! dy_cu)`. `0` (Roundabout default, house bit-identity rule) disables
         !! the clip entirely => byte-identical. Recommended production
         !! value 0.5 ("instability can occur past 0.5", SIS2).
      logical :: cfl_trunc_dyn_its = .false.
         !! SIS2 `CFL_TRUNC_DYN_ITS` (SIS2 default `.false.`, matches).
         !! Also clip `u_ice`/`v_ice` to the EXACT (no 0.95 back-off, no
         !! count) bound at the bottom of every EVP subcycle, not just the
         !! final velocity. Requires `cfl_trunc > 0`.
      logical :: project_ci = .false.
         !! SIS2 `PROJECT_ICE_CONCENTRATION` (SIS2 default **`.true.`**).
         !! Project the ice concentration forward along the current
         !! divergence each subcycle (`ci_proj = ci*exp(-t_cum*sh_dd)`) and
         !! recompute `pres_mice` from it, stiffening the rheology under
         !! convergence (and weakening it under divergence) within the
         !! call. `.false.` (Roundabout default, house bit-identity rule) holds
         !! `pres_mice` at its pre-loop value for all subcycles => byte-identical.
      ! ---- CICE port (CICE6/Icepack) structure keys ----
      character(len=8) :: scheme = "sis2"
         !! Ice model: `"sis2"` (default, the shipped SIS2-derived model,
         !! byte-identical) or `"cice"` (the CICE6/Icepack port, runnable
         !! single-rank: see `docs/CAPABILITIES_AND_LIMITATIONS.md`).
      integer :: nilyr = 7
         !! `scheme="cice"` ice layers per category (upstream default 7;
         !! OM3 4).  `scheme="sis2"` keeps `nk_ice`.  `1 < nilyr <=
         !! ICE_NILYR_MAX`.
      integer :: nslyr = 1
         !! `scheme="cice"` snow layers per category; only 1 is supported.
      integer :: kcatbound = 1
         !! `scheme="cice"` category-bound formula (upstream default 1; OM3
         !! 0).  0..3 accepted.
      character(len=8) :: constants_set = "icepack"
         !! `scheme="cice"` physical-constants table: `"icepack"` (upstream
         !! code defaults) or `"cesm"` (the CESM-coupled override set).
      real(wp) :: dt_ice = -1.0_wp
         !! `scheme="cice"` ice time step [s]: `<= 0` (default) is the outer
         !! ocean step; a positive value must equal `[time] dt_fixed`
         !! (the ice step IS the outer step under this scheme, so any other
         !! value is refused by `ice_config_check`).
   end type ocean_ice_config_t

   type :: ocean_ice_thermo_config_t
      !! `[ocean.ice_thermo]`: CICE-port thermodynamics + ITD knobs
      !! (`scheme="cice"` only; inert under `"sis2"`).  Every default is the
      !! upstream CICE code default except `tfrz_option` (OM3's
      !! `linear_salt`; upstream's `mushy` is refused); OM3 values go in the OM3 example
      !! input.  Options outside the supported set are refused by
      !! `validate_config`.
      integer :: ktherm = 1
         !! Thermodynamics: 1 = Bitz-Lipscomb (1999); 2 (mushy) is refused.
      character(len=8) :: conduct = "bubbly"
         !! Ice conductivity: `"bubbly"` (Pringle et al. 2007) / `"MU71"`.
      character(len=16) :: tfrz_option = "linear_salt"
         !! Sea freezing point used by the ice: `linear_salt` / `constant` /
         !! `minus1p8`; `"mushy"` is refused.
      real(wp) :: ice_ref_salinity = 4.0_wp
         !! Salt-flux reference salinity [ppt] (OM3 5.0).
      character(len=16) :: saltflux_option = "constant"
         !! `"constant"` only; `"prognostic"` is refused.
      character(len=16) :: congel_freeze = "two-step"
         !! Congelation freezing: only `"two-step"` runs; `"one-step"` (Plante et al. 2024, mushy-only) is refused.
      character(len=24) :: cpl_frazil = "fresh_ice_correction"
         !! Frazil coupling: only `"fresh_ice_correction"` is supported.
      logical :: update_ocn_f = .false.
         !! Frazil fresh water / salt fluxes to the ocean (OM3 `.true.`).
      real(wp) :: hfrazilmin = 0.05_wp
         !! Minimum new-frazil thickness [m].
      real(wp) :: hi_min = 0.01_wp
         !! Minimum ice thickness for thermodynamics [m].
      real(wp) :: ustar_min = 0.005_wp
         !! Friction-velocity floor [m/s] (OM3 5e-4).
      character(len=8) :: fbot_xfer_type = "constant"
         !! Basal heat-transfer coefficient: `"constant"` only;
         !! `"Cdn_ocn"` is refused.
      real(wp) :: floediam = 300.0_wp
         !! Floe diameter for lateral melt [m] (Steele 1992); must be > 0.
      real(wp) :: floeshape = 0.66_wp
         !! Floe shape factor for lateral melt (Steele 1992); must be > 0.
      real(wp) :: ksno = 0.3_wp
         !! Snow thermal conductivity [W/m/K].
      real(wp) :: emissivity = 0.985_wp
         !! Surface emissivity (OM3 0.95).
      integer :: kitd = 1
         !! Thickness-distribution conversion: 1 = linear remap; 0 (delta)
         !! is refused.
      logical :: calc_tsfc = .true.
         !! Solve for the surface temperature; `.false.` is refused.
      logical :: semi_implicit_tsfc = .false.
         !! Semi-implicit surface-temperature coupling; `.true.` is refused.
   end type ocean_ice_thermo_config_t

   type :: ocean_ice_sw_config_t
      !! `[ocean.ice_sw]`: CICE-port shortwave parameters of the CCSM3
      !! scheme (Briegleb et al. 2004, NCAR/TN-463+STR; `scheme="cice"`
      !! only).  Upstream code defaults; OM3 values go in the OM3 example
      !! input.
      character(len=16) :: shortwave = "ccsm3"
         !! Shortwave scheme.  Only `"ccsm3"` is ported; `"dEdd"` and
         !! `"dEdd_snicar_ad"` are accepted by the schema and refused by
         !! `ice_config_check`.
      character(len=16) :: albedo_type = "ccsm3"
         !! Albedo parameterisation.  `"ccsm3"` is ported; `"constant"` is
         !! refused.
      real(wp) :: albicev = 0.78_wp
         !! Visible albedo of thick ice (OM3 0.86).
      real(wp) :: albicei = 0.36_wp
         !! Near-infrared albedo of thick ice (OM3 0.44).
      real(wp) :: albsnowv = 0.98_wp
         !! Visible albedo of cold snow.
      real(wp) :: albsnowi = 0.70_wp
         !! Near-infrared albedo of cold snow.
      real(wp) :: ahmax = 0.3_wp
         !! Thickness above which the ice albedo is constant [m] (OM3 0.1);
         !! must be > 0 (it divides the thin-ice albedo ramp).
      real(wp) :: snowpatch = -1.0_wp
         !! Snow-cover patchiness length [m]; negative (default) follows
         !! `constants_set` (0.02 icepack, 0.005 cesm).
      logical :: sw_redist = .false.
         !! Move shortwave absorbed in a near-melting layer to the surface
         !! (Bitz and Lipscomb 1999 thermodynamics; OM3 `.true.`).
      real(wp) :: sw_frac = 0.9_wp
         !! Fraction of the internal shortwave `sw_redist` moves to the
         !! surface; must lie in (0, 1].
      real(wp) :: sw_dtemp = 0.02_wp
         !! `sw_redist` temperature offset from melting [K]; must be >= 0.
      real(wp) :: sw_vis_frac = 0.52_wp
         !! Visible fraction of the broadband downwelling shortwave in a
         !! forced run (the near-IR band is the complement); must lie in
         !! [0, 1].  roundabout knob, not an Icepack name.  Interim value
         !! 0.52 = 0.28 + 0.24, the CICE standalone forcing split.
   end type ocean_ice_sw_config_t

   type :: ocean_ice_ridge_config_t
      !! `[ocean.ice_ridge]`: CICE-port ridging and ice-strength knobs
      !! (Thorndike et al. 1975; Rothrock 1975; Hibler 1979, 1980; Flato and
      !! Hibler 1995; Lipscomb et al. 2007).  `scheme="cice"` only.  Upstream
      !! code defaults, which OM3 also uses (it sets none of them).
      integer :: kstrength = 1
         !! Ice strength: 1 = Rothrock (1975), 0 = Hibler (1979).
      integer :: krdg_partic = 1
         !! Ridge participation: 1 = Lipscomb et al. (2007), 0 = Thorndike et al. (1975).
      integer :: krdg_redist = 1
         !! Ridge redistribution: 1 = exponential (Lipscomb et al. 2007),
         !! 0 = Hibler (1980).
      real(wp) :: mu_rdg = 3.0_wp
         !! E-folding scale of ridged ice for `krdg_redist = 1` [m^0.5]; > 0.
      real(wp) :: cf = 17.0_wp
         !! Ratio of ridging work to potential-energy change (Flato and
         !! Hibler 1995); > 0.
      real(wp) :: pstar = 2.75e4_wp
         !! Hibler strength constant [N/m] (`kstrength = 0`); > 0.
      real(wp) :: cstar = 20.0_wp
         !! Hibler concentration constant (`kstrength = 0`); > 0.
   end type ocean_ice_ridge_config_t

   type :: ocean_ice_atm_config_t
      !! `[ocean.ice_atm]`: CICE-port atmosphere-ice boundary-layer knobs
      !! (Monin-Obukhov similarity, Jordan et al. 1999 bulk transfer).
      !! `scheme="cice"` only.  Upstream code defaults (OM3: `highfreq = .true.`).
      logical :: highfreq = .false.
         !! Relative-wind (ice-velocity) stress with a 0.5 m/s floor (OM3 `.true.`).
      integer :: natmiter = 5
         !! Monin-Obukhov iterations; >= 0.
      real(wp) :: atmiter_conv = 0.0_wp
         !! Relative change in ustar that stops the iteration; >= 0.
      real(wp) :: iceruf = 5.0e-4_wp
         !! Ice surface roughness [m]; in (0, 10 m) and below both forcing
         !! reference heights.
      character(len=16) :: atmbndy = "similarity"
         !! Boundary-layer form: only `"similarity"` is supported.
      logical :: formdrag = .false.
         !! Form drag: only `.false.` is supported.
      logical :: calc_strair = .true.
         !! Compute the wind stress in the ice model: only `.true.` is supported.
      real(wp) :: uni_tas = 263.15_wp
         !! Uniform-atmosphere air temperature [K].  The `uni_*` knobs build the ice's
         !! atmosphere when `[ocean.atm_forcing] enable = false` (no prescribed
         !! atmospheric-state files): one value everywhere, with `[ocean.ice] sw_down`
         !! (downward shortwave) and `snowfall` (snow flux) completing it; rain is zero.
      real(wp) :: uni_uas = 0.0_wp
         !! Uniform-atmosphere eastward 10 m wind [m/s] (earth-relative).
      real(wp) :: uni_vas = 0.0_wp
         !! Uniform-atmosphere northward 10 m wind [m/s].
      real(wp) :: uni_psl = 101325.0_wp
         !! Uniform-atmosphere sea-level pressure [Pa]; must be > 0.
      real(wp) :: uni_huss = 1.0e-3_wp
         !! Uniform-atmosphere specific humidity [kg/kg]; must be >= 0.
      real(wp) :: uni_rlds = 200.0_wp
         !! Uniform-atmosphere downward longwave [W/m2]; must be >= 0.
   end type ocean_ice_atm_config_t

   type :: ocean_ice_dyn_config_t
      !! `[ocean.ice_dyn]`: CICE-port ice dynamics and transport knobs (one group, two
      !! owners).  EVP keys: Hunke and Dukowicz 1997; Hunke 2001; Bouillon et al. 2013; Konig
      !! Beatty and Holland 2010; Lemieux et al. 2024 (upstream CICE code defaults for the
      !! C-grid dynamics; OM3 itself runs the B-grid dynamics).  Transport keys: `advection`,
      !! `transport_check`.  The EVP keys act under `dyn_scheme="cice_c"`.
      character(len=8) :: dyn_scheme = "sis2_c"
         !! Dynamics core under the SIS2-derived ice state: `"sis2_c"` (the SIS2 C-grid
         !! EVP, default, unchanged) or `"cice_c"` (the CICE6 C-grid EVP coupled to the
         !! ocean through the sea-surface tilt and the ocean surface current).
      integer :: ndte = 120
         !! Elastic subcycles per dynamics step; >= 1.
      real(wp) :: elasticdamp = 0.36_wp
         !! Damping parameter E of the classic EVP (`arlx = 2 E ndte`); > 0.
      logical :: revised_evp = .false.
         !! Revised EVP (Bouillon et al. 2013): `arlx`/`brlx` apply.
      real(wp) :: arlx = 300.0_wp
         !! Revised EVP stress relaxation parameter alpha; > 0 when `revised_evp`.
      real(wp) :: brlx = 300.0_wp
         !! Revised EVP momentum relaxation parameter beta; > 0 when `revised_evp`.
      real(wp) :: e_yieldcurve = 2.0_wp
         !! Aspect ratio of the elliptical yield curve; > 0.
      real(wp) :: e_plasticpot = 2.0_wp
         !! Aspect ratio of the elliptical plastic potential; > 0.
      real(wp) :: ktens = 0.0_wp
         !! Tensile strength fraction (T = Ktens P); in [0, 1).
      real(wp) :: deltaminevp = 1.0e-11_wp
         !! Minimum Delta of the viscosities [1/s]; > 0.
      character(len=8) :: capping_method = "max"
         !! `"max"` (Hibler 1979) or `"sum"` (Kreyscher et al. 2000).
      real(wp) :: dyn_area_min = 1.0e-11_wp
         !! Minimum concentration for the dynamics; >= 0.
      real(wp) :: dyn_mass_min = 1.0e-10_wp
         !! Minimum mass for the dynamics [kg/m2]; >= 0.
      real(wp) :: rheo_area_min = 1.0e-3_wp
         !! Concentration below which the internal stress is dropped; >= 0.
      logical :: free_drift_approx = .true.
         !! Drop the internal stress below `rheo_area_min`.
      character(len=16) :: visc_method = "avg_zeta"
         !! Corner viscosity: `"avg_zeta"` or `"avg_strength"`.
      real(wp) :: cdn_ocn = 0.00536_wp
         !! Ice-ocean drag coefficient (upstream `dragio`); >= 0.
      real(wp) :: vel_cap = 10.0_wp
         !! Face speed above which `ICE_ERR_DYN_VEL` is raised [m/s]; > 0.
      logical :: implicit_ocean_drag = .true.
         !! Hand the ocean's vertical friction solve the ice-ocean drag as an IMPLICIT term of its
         !! surface row, `tau = tau_now + rho0*lambda*(u_ref - u_new)` with `lambda = a*Cw*cos(w)*|du|`
         !! from the EVP's last iterate, instead of the explicit stress of the previous step on a
         !! 1-2 m top layer (unstable past `|du| ~ 0.5 m/s` at `dt = 900 s`; Hunke and Dukowicz 1997
         !! for the drag law).  Inert unless the C-grid ice dynamics runs.  Restart state; a restart
         !! file without it resumes with one explicit step.
      character(len=8) :: tilt_ssh = "bt_mean"
         !! Sea-surface height the ice tilt reads: `"bt_mean"` (the time mean of the step's final
         !! barotropic solve, Hallberg 1997; exact for `pred_corr`, an approximation under
         !! `ssp_rk2`; falls back to the snapshot without a split barotropic loop) or `"snapshot"`
         !! (the end-of-step sea-surface height).  Inert unless the C-grid ice dynamics runs.
      character(len=8) :: advection = "remap"
         !! Horizontal transport of the ice state: `"remap"` (incremental
         !! remapping, Lipscomb and Hunke 2004; upstream default; needs three
         !! ghost cells) or `"upwind"` (first-order upwind).
      logical :: transport_check = .false.
         !! Run the transport checks (non-finite entry, negative area, CFL,
         !! conservation of area and of area-weighted tracers, monotonicity);
         !! costs extra reductions and, for monotonicity, scratch bounds.
      integer :: transport_buffer_mib = 1024
         !! `advection = "remap"`: budget [MiB] of the flux and reconstruction buffers of ONE category
         !! batch (the largest batch of category indices that fits is used, at least one).  Bigger
         !! is faster (fewer launches), smaller is leaner; at least ONE category index is always
         !! processed per batch, whatever the budget (the workspace logs the batch and warns when one
         !! index alone exceeds it); the packed fields and the departure
         !! geometry are extra.  Inert under `"upwind"`.
      integer :: ndtd = 1
         !! Dynamics substeps per ice step (upstream `ndtd`).  Only 1 is
         !! supported: the transport and ridging steps are written for a
         !! single dynamics step per thermodynamic step; any other value is
         !! refused by `ice_config_check`.
   end type ocean_ice_dyn_config_t

   type :: ocean_ice_fast_config_t
      !! `[ocean.ice_fast]`: landfast ice (`rdb_ice_fast`), ice stopped on chosen cells inside the
      !! C-grid EVP.  `scheme="cice"` only.
      logical :: enable = .false.
         !! Master switch.  Off: nothing allocated, no kernel runs, bit-identical.
      character(len=256) :: berg_file = ""
         !! Model-grid NetCDF file of the grounded-iceberg field.
      character(len=64) :: berg_var = "berg_lambda"
         !! Its variable: summed iceberg width per unit cell area [1/m], `(x, y, t)`.
      real(wp) :: berg_block = 0.25_wp
         !! Blocked fraction of the cell width, `berg_lambda*sqrt(area)`, above which a cell is
         !! flagged; in (0, 1].  Interim value: to be calibrated once at 1/4 degree.
      character(len=8) :: berg_method = "mask"
         !! `"mask"`: flagged cells stop the ice.  `"force"`: every face resists motion with
         !! `berg_k*P*berg_lambda` (P the ice strength), so storms can break the ice out and the
         !! total force in a region does not depend on the grid spacing.
      real(wp) :: berg_k = 1.0_wp
         !! `"force"`: holding force per iceberg width in units of the ice strength; > 0.
      real(wp) :: berg_u0 = 5.0e-5_wp
         !! `"force"`: speed that regularises the holding force near rest [m/s]; > 0.
      character(len=256) :: map_file = ""
         !! Model-grid NetCDF file of observed landfast ice.  Given: the icebergs are off.
      character(len=64) :: map_var = "fast_frac"
         !! Its variable: landfast fraction of the cell, 0 to 1, `(x, y, t)`.
      character(len=16) :: map_time_mode = "linear"
         !! `"linear"`, `"cyclic"` or `"static"`, as `[ocean.dataovr] time_mode`; the axis counts from `[time] start_date`.
      real(wp) :: map_cycle_period = 0.0_wp
         !! Period of `"cyclic"` [s]; > 0 then.
      real(wp) :: map_threshold = 0.5_wp
         !! Landfast fraction at which the ice stops; in (0, 1].
      logical :: indicator = .false.
         !! On-line landfast indicator and polynya ice production; also runs with `enable = false`.
      real(wp) :: indicator_speed_max = 5.0e-4_wp
         !! Daily mean ice speed below which a day counts as landfast [m/s]; > 0.
      real(wp) :: indicator_aice_min = 0.15_wp
         !! Daily mean concentration above which a day counts; in [0, 1).
      integer :: indicator_days = 9
         !! Days that must count, out of the last `indicator_window`.
      integer :: indicator_window = 11
         !! Length of the window [days]; at most 24.
      real(wp) :: polynya_aice_max = 0.7_wp
         !! Daily mean concentration below which the day's ice production is polynya production;
         !! in (0, 1].
   end type ocean_ice_fast_config_t

   type :: ocean_ice_frazil_config_t
      !! `[ocean.ice_frazil]`: suspended frazil ice (`rdb_ice_frazil_suspended`). Crystals are an ocean
      !! tracer that grows in supercooled water, melts in warm water, rises, and becomes sea ice where it
      !! surfaces; replaces the freezing-point clamp. Default OFF = bit-identical, no tracer registered.
      !! Needs `[ocean.ice] scheme="cice"`; the refusals are in `ice_config_check`.
      logical :: enable = .false.
         !! Master switch.
      real(wp) :: radius = 5.0e-4_wp
         !! Crystal radius [m], one size per run; sets the rise speed and the growth rate. In [1e-5, 3.5e-3].
      real(wp) :: aspect_ratio = 0.02_wp
         !! Crystal thickness over diameter; in [1e-3, 1).
      real(wp) :: nusselt = 0.2_wp
         !! Heat transfer to a crystal relative to molecular diffusion in fresh water; in (0, 1e3]. The
         !! default is the slowing by salt rejected at the crystal edge (Rees Jones and Wells 2015, eq. 37:
         !! about 1/6; 0.2 in earlier models); above 1 for turbulence.
      real(wp) :: growth_factor = -1.0_wp
         !! Edge-growth geometry factor; in (0, 1e6], or -1 for the fit in `aspect_ratio` (`frazil_edge_factor`).
      real(wp) :: rise_velocity = -1.0_wp
         !! Rise speed [m/s]; in [0, 1], or -1 for the fit in `radius` (`frazil_rise_speed`).
      real(wp) :: seed = 1.0e-9_wp
         !! Crystal mass fraction assumed present in any supercooled layer (nuclei); in (0, 1e-3].
      logical :: pressure_dependent = .true.
         !! Freezing point at the layer's pressure (about -7.5e-4 K per metre) instead of the surface value.
      logical :: buoyancy = .true.
         !! Suspended crystals lighten the water (`rdb_ocean_density_salinity`); false = passive crystals.
   end type ocean_ice_frazil_config_t

   type :: ocean_ice_obc_edge_config_t
      !! What the sea ice does at one open edge of the ocean (`[ocean.ice_obc] <edge>*`).
      character(len=16) :: mode = "unset"
         !! `"unset"`: moving ice is refused while the ocean edge is open. `"closed"`: the edge is
         !! land for the ice. `"zero_gradient"`: the ice beyond the edge is a copy of the edge cell.
         !! `"prescribed"`: it is the constant column below. `"file"`: it is read from `file`, a column
         !! per cell along the edge, varying in time.
      real(wp) :: conc = 0.0_wp
         !! `"prescribed"`: concentration beyond the edge; in [0, 1]. It enters ice-free water with the free
         !! drift under the OCEAN's wind stress (bulk forcing, else `[physics] wind_stress_x/y`).
      real(wp) :: h_ice = 1.0_wp
         !! Its thickness [m]; > 0.
      real(wp) :: h_snow = 0.0_wp
         !! The snow on it [m]; >= 0.
      real(wp) :: t_ice = -10.0_wp
         !! Its surface temperature [degC]; linear to the freezing point below, as `[ocean.ice_ic]`.
      character(len=256) :: file = ""
         !! `"file"`: NetCDF file of the ice along this edge, extents `(1, ny, t)` for west and east and
         !! `(nx, 1, t)` for south and north (`tools/ice_edge_to_model.f90` writes it).
   end type ocean_ice_obc_edge_config_t

   type :: ocean_ice_obc_config_t
      !! `[ocean.ice_obc]`: moving sea ice at the open edges of the ocean (`rdb_ice_obc`).
      !! `scheme="cice"` only.
      type(ocean_ice_obc_edge_config_t) :: west, east, south, north
      character(len=64) :: var_conc = "aice"
         !! Variable of the edge files: concentration, 0 to 1. The default names are those of CICE output.
      character(len=64) :: var_vice = "hi"
         !! Ice volume per cell area [m] (not the thickness of the floes).
      character(len=64) :: var_vsno = "hs"
         !! Snow volume per cell area [m]; `""`: not in the file, the snow is `<edge>_h_snow` deep on the ice.
      character(len=64) :: var_tsfc = "Tsfc"
         !! Surface temperature [degC]; `""`: not in the file, it is `<edge>_t_ice`.
      character(len=16) :: time_mode = "linear"
         !! `"linear"`, `"cyclic"` or `"static"`. With `[time] start_date` and a reference date in the units
         !! of the axis the records are read at their dates, else the axis counts from model time 0.
      real(wp) :: cycle_period = 0.0_wp
         !! Period of `"cyclic"` [s]; > 0 then.
   end type ocean_ice_obc_config_t

   type :: ocean_obc_data_config_t
      !! `[ocean.obc_data]`: the ocean of a larger model at the `open` and `tidal` edges, read from files
      !! (`rdb_ocean_obc`). An edge without a file keeps the constants of `[ocean.bc]`.
      character(len=256) :: west_file = ""
         !! NetCDF file along the west edge, extents `(1, ny, nz, t)`, the sea level `(1, ny, t)`
         !! (`tools/ocean_edge_to_model.f90` writes it).
      character(len=256) :: east_file = ""
         !! The same for the east edge.
      character(len=256) :: south_file = ""
         !! The south edge, `(nx, 1, nz, t)` and `(nx, 1, t)`.
      character(len=256) :: north_file = ""
         !! The same for the north edge.
      character(len=64) :: var_temp = "temp"
         !! Temperature [degC], the variable the model carries (potential or conservative). `""`, here and below:
         !! not in the files, the constants of `[ocean.bc]` stay.
      character(len=64) :: var_salt = "salt"
         !! Salinity [g/kg].
      character(len=64) :: var_u = "u"
         !! Velocity across a west or east edge [m/s], positive along +x of the model grid.
      character(len=64) :: var_v = "v"
         !! Velocity across a south or north edge [m/s], positive along +y of the model grid.
      character(len=64) :: var_ssh = "ssh"
         !! Sea level [m], without the inverse barometer.
      character(len=64) :: var_depth = "depth"
         !! Depth of the levels [m], positive down, increasing: a coordinate variable.
      real(wp) :: ssh_offset = 0.0_wp
         !! Added to the sea level of the files [m]: the resting level of the model is 0.
      character(len=16) :: time_mode = "linear"
         !! `"linear"`, `"cyclic"` or `"static"`; dates as in `[ocean.ice_obc]`.
      real(wp) :: cycle_period = 0.0_wp
         !! Period of `"cyclic"` [s]; > 0 then.
   end type ocean_obc_data_config_t

   type :: ocean_ice_ic_config_t
      !! `[ocean.ice_ic]`: sea-ice ANALYTIC initial-condition path (PR
      !! 24). Default `conc_config="zero"` early-returns before touching
      !! a single ice array => byte-identical to today for every existing
      !! nml/test. v1 ships `"uniform"` (scalar) and `"latitudes"` (SIS2
      !! polar-cap analytic form) only — file-backed ICs are deliberately
      !! NOT in the allowed list (`"file"` is v1.1, PR-14).
      character(len=32) :: conc_config = "zero"
         !! `"zero"` (default, no-op) / `"uniform"` / `"latitudes"`.
      real(wp) :: conc = 0.0_wp
         !! Uniform-mode concentration [0,1] (nondim). `"uniform"` only.
      real(wp) :: h_ice = 0.0_wp
         !! Ice thickness (m) where seeded — SIS2 `ICE_INIT_MASS` as a
         !! thickness.
      real(wp) :: h_snow = 0.0_wp
         !! Snow thickness (m) where seeded — SIS2 `SNOW_INIT_MASS` as a
         !! thickness. Snow is a one-way street (no snowfall source
         !! anywhere in the tree) — this can only ever melt.
      real(wp) :: t_ice = -4.0_wp
         !! Ice/snow temperature (degC) fed through the exact
         !! `ice_enth_from_ts` inversion — SIS2 `ICE_TEMPERATURE_IC`
         !! default.
      real(wp) :: s_ice = 4.0_wp
         !! Ice bulk salinity (PSU) — SIS2 `ICE_SALINITY_IC` default,
         !! matching `ICE_BULK_SALINITY` (`ocean_sea_ice_init`'s own
         !! `sal_ice` source value).
      real(wp) :: arctic_edge = 91.0_wp
         !! `"latitudes"` Arctic ice edge (degrees_north) — SIS2
         !! `ARCTIC_ICE_EDGE_IC` default (no cell qualifies => no ice).
      real(wp) :: antarctic_edge = -91.0_wp
         !! `"latitudes"` Antarctic ice edge (degrees_north) — SIS2
         !! `ANTARCTIC_ICE_EDGE_IC` default (no cell qualifies => no ice).
   end type ocean_ice_ic_config_t

   type :: ocean_restore_config_t
      !! `[ocean.restore]`: surface buoyancy restoring of top-layer T/S
      !! toward scalar targets via a piston velocity.  Default OFF = bit-identical.
      logical :: enable_restore_temp = .false.
         !! Master switch for SST restoring (effective when `piston_t /= 0`).
      logical :: enable_restore_salt = .false.
         !! Master switch for SSS restoring (`piston_s /= 0`).
      real(wp) :: piston_t = 0.0_wp
         !! SST piston velocity (m/day).
      real(wp) :: piston_s = 0.0_wp
         !! SSS piston velocity (m/day).
      real(wp) :: restore_sst = 0.0_wp
         !! Scalar target SST (degC), in the MODEL convention: potential
         !! temperature under `ts_convention = "pot_prac"`, Conservative
         !! Temperature under `"cons_abs"`.  Never converted.
      real(wp) :: restore_sss = 0.0_wp
         !! Scalar target SSS (PSU), in the MODEL convention: practical
         !! salinity under `ts_convention = "pot_prac"`, Absolute Salinity
         !! under `"cons_abs"` (OM3 restores toward a file variable that is
         !! already Absolute Salinity).  Never converted.
      character(len=256) :: sss_file = ""
         !! File-based SSS restoring (OM3 `SALT_RESTORE_FILE`): NetCDF
         !! `field(x, y, time)` on the model grid, in the convention named by
         !! `sss_convention`.  Blank (default) keeps the scalar target
         !! `restore_sss` and the content-injection path, bit-identical.
         !! Requires `enable_restore_salt` and `piston_s > 0`.  The restoring
         !! acts as a SALT FLUX `F = rho0 * w * dS` (`w = piston_s/86400`,
         !! `dS` clamped to `max_delta_sss`) in the `Q_salt` unit
         !! convention (S in g/kg times kg/m^2/s), deposited in the top layer
         !! and mirrored into the salt budget contributor.
      character(len=64) :: sss_var = "salt"
         !! Variable name in `sss_file` (OM3 `SALT_RESTORE_VARIABLE`).
      logical :: sss_time_cyclic = .true.
         !! `.true.` ⇒ the file is a climatology wrapped with period
         !! `sss_cycle_period` (reader `DATA_TIME_CYCLIC`); `.false.` ⇒
         !! linear in time, out-of-range model time is fatal.
      real(wp) :: sss_cycle_period = 31536000.0_wp
         !! Climatology period (s) for `sss_time_cyclic` (default 365 days).
      real(wp) :: max_delta_sss = 999.0_wp
         !! Cap on `|S_target - S|` (OM3 `MAX_DELTA_SRESTORE`, g/kg).  The
         !! default 999 is "no clamp".  Needs `sss_file`.
      logical :: sss_adjust_net_zero = .false.
         !! Remove the global net salt input (OM3
         !! `ADJUST_NET_SRESTORE_TO_ZERO`).  Needs `sss_file`.
      logical :: sss_adjust_by_scaling = .false.
         !! With `sss_adjust_net_zero`: remove the net by SCALING the larger
         !! of the positive / negative area integrals (OM3
         !! `ADJUST_NET_SRESTORE_BY_SCALING`; zero contour unmoved).
         !! `.false.` ⇒ subtract the area-mean flux over wet cells instead.
      logical :: sss_as_sflux = .false.
         !! OM3 `SRESTORE_AS_SFLUX`.  The only restoring form this model has
         !! is the salt-flux form (no virtual-precipitation form), so with
         !! `sss_file` this MUST be `.true.` (fail-loud otherwise); without a
         !! file the scalar path is already a salt-flux form and either
         !! value is accepted.
      character(len=16) :: sss_convention = "model"
         !! Salinity convention of the FILE: `"model"` (default; used as-is,
         !! OM3's `asalt` under `cons_abs`) or `"practical"` (WOA-style SP,
         !! converted per cell with `sr_from_sp` under `cons_abs`; a no-op
         !! under `pot_prac`).
   end type ocean_restore_config_t

   type :: ocean_geothermal_config_t
      !! `[ocean.geothermal]`: bottom-heat-flux knobs.  Default OFF = bit-identical.
      logical :: enable = .false.
         !! Master switch.  Default `.false.`.
      real(wp) :: q_geo = 0.0_wp
         !! Scalar constant bottom heat flux (W/m^2, positive up).  Typical ~0.05-0.1.
   end type ocean_geothermal_config_t

   type :: ocean_sponge_config_t
      !! `[ocean.sponge]`: the map-driven sponge (PR-23). Default OFF
      !! (`enable = false`) ⇒ the legacy `[ocean.bc]` band kernels run
      !! unchanged ⇒ bit-identical. See `rdb_ocean_sponge.F90`'s module
      !! docstring for the physics; `docs/plans/PLAN_PR23_real_sponge.md`
      !! for the design record.
      logical :: enable = .false.
         !! Master switch. Off ⇒ legacy band kernels ⇒ byte-identical.
      character(len=16) :: damp_source = "band"
         !! How `idamp_h`/`idamp_u`/`idamp_v` are filled. `"band"` (default,
         !! implemented): cosine ramp from every `OBC_SPONGE`-tagged edge,
         !! summed at overlaps. `"file"` recognised but aborts at
         !! `validate_config` in v1 (PR-23b, needs the PR-14 reader).
      character(len=16) :: target_source = "ic"
         !! Reference-state source. `"ic"` (default): snapshot of the seeded initial condition
         !! (a "nudge toward a parent climatology" via `[ocean.zinit]`).
         !! `"linear_z"`: analytic affine profile `T(z) = lin_t_ref + lin_dt_dz*z` (and the
         !! salinity twin), re-evaluated on the live layer geometry each outer step. It is
         !! independent of the initial condition, so a water mass other than the start state
         !! can be restored to (ISOMIP+ Ocean1/2). Tracers other than T and S, and `u_ref`/
         !! `v_ref`, keep the `"ic"` snapshot. `"file"` is recognised but aborts at
         !! `validate_config` (PR-23b).
      character(len=16) :: ramp = "cosine"
         !! Shape of the `damp_source="band"` ramp from the sponge-tagged wall (`d = 0`) inward.
         !! `"cosine"` (default): `0.5*(1 + cos(pi*d/band))`.
         !! `"linear"`: `(band - d - 0.5)/band`, the cell-centre evaluation of a rate rising
         !! linearly from zero at the band's interior edge to `sponge_strength` at the wall.
         !! This is ISOMIP+ Eq. (20), `gamma0*max(0, (x - x_r0)/(x_r1 - x_r0))` (Asay-Davis et
         !! al. 2016), with `gamma0 = sponge_strength` and `band = (x_r1 - x_r0)/dx` cells.
      real(wp) :: lin_t_ref = 0.0_wp
         !! `target_source="linear_z"`: potential temperature (degC) at
         !! the `z = 0` datum. Same convention as `[ocean.zinit]
         !! lin_t_ref`.
      real(wp) :: lin_dt_dz = 0.0_wp
         !! `target_source="linear_z"`: dT/dz (degC/m) with **z positive
         !! UP**, so a stable column has `lin_dt_dz > 0`. Same convention
         !! as `[ocean.zinit] lin_dt_dz`.
      real(wp) :: lin_s_ref = 35.0_wp
         !! `target_source="linear_z"`: salinity (PSU) at the `z = 0`
         !! datum. Same convention as `[ocean.zinit] lin_s_ref`.
      real(wp) :: lin_ds_dz = 0.0_wp
         !! `target_source="linear_z"`: dS/dz (PSU/m), z positive UP, so a
         !! stable column has `lin_ds_dz < 0`. Same convention as
         !! `[ocean.zinit] lin_ds_dz`.
      logical :: relax_uv = .true.
         !! Relax `u`/`v` toward `u_ref`/`v_ref`. Default `.true.` matches
         !! today's legacy path (momentum is the one thing the legacy
         !! sponge always damps); MOM6's `SPONGE_UV` defaults `.false.`.
      logical :: relax_tracers = .true.
         !! Relax every registered tracer toward its 3-D reference field.
      logical :: relax_h = .false.
         !! Interior-interface thickness damping. NOT IMPLEMENTED in PR-23
         !! v1 — `enable=.true., relax_h=.true.` aborts fail-loud at
         !! `validate_config` (deferred to PR-23b; see the plan §14 Q1).
      integer :: west_width = -1
         !! Per-edge sponge-band width override (cells). `< 0` ⇒ inherit
         !! `[ocean.bc] sponge_width`.
      integer :: east_width = -1
      integer :: south_width = -1
      integer :: north_width = -1
      real(wp) :: west_strength = -1.0_wp
         !! Per-edge peak relaxation-rate override (1/s). `< 0` ⇒ inherit
         !! `[ocean.bc] sponge_strength`.
      real(wp) :: east_strength = -1.0_wp
      real(wp) :: south_strength = -1.0_wp
      real(wp) :: north_strength = -1.0_wp
   end type ocean_sponge_config_t

   type :: ocean_tracers_config_t
      !! Prognostic-tracer registry switches.
      logical :: enable_ideal_age = .false.
         !! When `.true.`, register a passive "ideal age" tracer.  Default off.
      real(wp) :: ideal_age_young_val = 0.0_wp
         !! Surface-band age value (s).  Default 0 = today's hard-coded
         !! reset ⇒ bit-identical.  MOM6 CS%young_val.
      real(wp) :: ideal_age_sfc_growth_rate = 0.0_wp
         !! Exponential growth rate of the surface value (1/s).  0 (default)
         !! ⇒ young_val is constant ⇒ no exp() ⇒ bit-identical.  MOM6
         !! CS%growth_rate (which is per-year; 1/30 yr^-1 = 1.057e-9 s^-1).
      integer :: n_load_tracers = 0
         !! BENCHMARK knob: register this many passive "load" tracers (`load_001` ...), seeded as
         !! copies of salinity, with no surface flux and no diagnostic output. They ride every
         !! registry-driven operator (advection, remap, vertical/horizontal/Redi diffusion, halo,
         !! fold, restart), so a physics-only run carries the transport cost of a tracer-heavy
         !! configuration (e.g. ACCESS-OM3 + WOMBAT-lite: 13 BGC tracers + ideal age).
         !! Default 0 => no tracer registered => bit-identical.
      character(len=512) :: passive = ""
         !! Passive tracers to carry: comma-separated `name[:units[:initial]]`, e.g.
         !! `"dye, cfc11: mol m-3: 0.5"` (`rdb_ocean_passive_tracers`). Default empty => none.
      logical :: enable_pseudo_salt = .false.
         !! When `.true.`, register the pseudo-salt verification tracer
         !! (diagnostic; seeded to S, given salinity's boundary fluxes;
         !! typically run to measure passive-vs-active transport-path
         !! error).  Default off.  Incompatible with SSS piston restoring
         !! and sea-ice (both are un-mirrored salinity sources — see
         !! `validate_config`).
   end type ocean_tracers_config_t

   type :: ocean_wombatlite_config_t
      !! WOMBAT-lite ocean biogeochemistry (Buchanan et al., 2025): the 13 prognostic tracers
      !! `no3 phy phyfe o2 zoo zoofe det detfe caco3 dic alk fe pchl` (mol kg-1). They are
      !! registered, seeded, transported, checkpointed and output; with `sources` the light and
      !! ecosystem source-minus-sink step acts on them. `sinking` adds the sinking of detritus,
      !! detrital iron and CaCO3 into the sediment pools, which remineralise into the bottom water
      !! and are partly buried; `gas_exchange` adds the air-sea CO2 / O2 exchange; the inputs below
      !! add runoff loads, virtual fluxes, an atmospheric CO2 series and dust iron (no other external
      !! inputs yet).
      logical :: enable = .false.
         !! Register the 13 WOMBAT-lite tracers as passive tracers. Default off => nothing is
         !! registered or allocated => every existing input is bit-identical.
      logical :: sources = .false.
         !! Apply the light + ecosystem source step once per thermo interval. Requires `enable`,
         !! `[ocean.bt] split_scheme = "pred_corr"` on the split solver, `[ocean.thermo]
         !! enable_thermodynamics`, the shortwave component (`[ocean.forcing] enable_components`
         !! with `[ocean.thermo] sw_source = "q_sw"`) and a boundary-layer depth (`[ocean.epbl]
         !! enable`, or `[ocean.vmix] use_kpp` with `use_closure`). Refused with an ice-shelf cavity
         !! (`[ocean.cavity_dyn] enable`). Default off => bit-identical.
      logical :: sinking = .false.
         !! Sink detritus, detrital iron and CaCO3 coupled into the implicit vertical diffusion, with the
         !! sediment pools, bottom fluxes and burial. Requires `sources`. Default off => bit-identical.
      logical :: gas_exchange = .false.
         !! Air-sea CO2 (into `dic`) and O2 (into `o2`) exchange once per source call (Wanninkhof 1992 / 2014,
         !! Garcia & Gordon 1992, OCMIP-2 flux form). Requires `sources`, and the bulk forcing (wind, ice, sea-level
         !! pressure) unless `wind_const >= 0`. Default off => bit-identical.
      real(wp) :: xco2 = 284.3e-6_wp
         !! Atmospheric CO2 mole fraction (mol mol-1), constant, with `gas_exchange` (`co2_file` replaces it by a series).
      real(wp) :: xo2 = 0.21_wp
         !! Atmospheric O2 mole fraction (mol mol-1), constant, with `gas_exchange`.
      real(wp) :: pa_per_atm = 101325.0_wp
         !! Pa per atmosphere for the sea-level pressure of the gas exchange (`patm = psl/pa_per_atm`). 101325 is the
         !! standard atmosphere; 102500 reproduces the WOMBAT-lite reference / OM3 factor 9.7561e-6 (about 1.15 % lower
         !! air-side pCO2 and pO2). Must be > 0.
      real(wp) :: wind_const = -1.0_wp
         !! TEST ONLY: a constant 10 m wind speed (m s-1) for the gas exchange when there is no bulk forcing; negative
         !! (default) = the wind, ice and pressure come from the bulk forcing. Refused together with the bulk forcing or sea ice.
      logical :: runoff_loads = .false.
         !! Liquid river runoff carries `runoff_no3`, `runoff_det`, `runoff_dic`, `runoff_alk` (mol kg-1): the surface
         !! flux is `conc * lrunoff` (kg m-2 s-1, the interval mean). Requires `sources`, `[ocean.forcing] freshwater =
         !! "mass"` and an `[ocean.dataovr] lrunoff` file. Default off => bit-identical.
      real(wp) :: runoff_no3 = 1.0e-5_wp
         !! Nitrate of liquid runoff (mol kg-1), with `runoff_loads` (OM3 value).
      real(wp) :: runoff_det = 1.0e-6_wp
         !! Detrital nitrogen-carbon of liquid runoff (mol kg-1), with `runoff_loads` (OM3 value).
      real(wp) :: runoff_dic = 1.0e-3_wp
         !! Dissolved inorganic carbon of liquid runoff (mol kg-1), with `runoff_loads` (OM3 value).
      real(wp) :: runoff_alk = 1.2e-3_wp
         !! Alkalinity of liquid runoff (mol kg-1), with `runoff_loads` (OM3 value).
      logical :: virtual_flux = .false.
         !! Virtual fluxes of `no3`, `dic` and `alk` tied to the salinity restoring: `F_x = virtual_flux_scale *
         !! (x_global / sal_global) * F_restore`, with `F_restore` the file-restoring salt flux (g m-2 s-1) after the
         !! net-zero adjustment. Requires `sources` and `[ocean.restore] sss_file`. Default off => bit-identical.
      real(wp) :: sal_global = 34.6_wp
         !! Global-mean salinity (g kg-1) the virtual fluxes are scaled by, with `virtual_flux` (OM3 value).
      real(wp) :: dic_global = 1.90e-3_wp
         !! Global-mean dic (mol kg-1) of the virtual flux, with `virtual_flux` (OM3 value).
      real(wp) :: alk_global = 2.225e-3_wp
         !! Global-mean alk (mol kg-1) of the virtual flux, with `virtual_flux` (OM3 value).
      real(wp) :: no3_global = 4.512e-6_wp
         !! Global-mean no3 (mol kg-1) of the virtual flux, with `virtual_flux` (OM3 value).
      real(wp) :: virtual_flux_scale = 1.0_wp
         !! Factor on the virtual fluxes, with `virtual_flux`. 1.0 takes `F_restore` in g m-2 s-1 as the unit of the
         !! reference's `salt_flux_added`; whether OM3 passes g or kg (a factor 1000) is NOT verified.
      character(len=256) :: co2_file = ""
         !! NetCDF file of an atmospheric CO2 time series (1-D, CF time axis "<unit> since <date>"), with
         !! `gas_exchange`; blank = the constant `xco2`. Needs `[time] start_date`. Interpolated linearly in absolute
         !! time to the middle of each source interval.
      character(len=64) :: co2_var = "co2"
         !! Variable name of the CO2 series in `co2_file`.
      real(wp) :: co2_scale = 1.0e-6_wp
         !! Multiplier taking the file values to a mole fraction (mol mol-1): 1e-6 for ppm, 1 for mol mol-1. A scaled
         !! record outside [1e-5, 1e-2] mol mol-1 (10 to 10 000 ppm) refuses the file, which catches the wrong unit.
      character(len=16) :: co2_oor = "refuse"
         !! Run span (`[time] start_date` to `t_end`) outside the table: `"refuse"` (fail at configure) or `"hold"`
         !! (use the end values).
      character(len=256) :: dust_file = ""
         !! NetCDF file of the dust iron flux on the model grid, `dust_var(x, y, t)` in mol Fe m-2 s-1 (positive into
         !! the ocean), a monthly climatology on a 365-day year (Hamilton et al., 2020); blank = no dust. Needs
         !! `sources` and a NetCDF build. Read in calendar-year cyclic mode with `[time] start_date`, else plain
         !! 365-day cyclic. The file axis is one year of records with CF time units: every stamp is mapped onto the
         !! 365-day year through the reference date (stamps inside [0, 365 d) too).
      character(len=64) :: dust_var = "SFe"
         !! Variable name of the dust iron flux in `dust_file`.
      real(wp) :: dust_factor = 1.0_wp
         !! NET multiplier on the file's flux (+1: `+SFe` into the ocean). OM3's data table says -1.0, which cancels
         !! the reference framework's own -1.0 sign: the net effect is +SFe into the ocean, hence +1 here.
      character(len=16) :: dust_under_ice = "full"
         !! Dust under sea ice. `"full"` (default, OM3 parity): the flux reaches the ocean unweighted by the ice.
         !! `"open_water"`: multiplied by the open-water fraction of the step (the one the gas exchange uses; needs
         !! the bulk forcing).
      logical :: do_burial = .true.
         !! Permanently bury part of the particulate flux that reaches the sediment (with `sinking`).
      logical :: do_benthic_denitrification = .true.
         !! Sedimentary denitrification (Bohlen et al., 2012) in the sediment remineralisation (with `sinking`).
      real(wp) :: bottom_thickness = 0.1_wp
         !! Thickness of the bottom water the sediment sees (m): the mean of the lowest `bottom_thickness`
         !! metres of live water (with `sinking`).
      real(wp) :: ic_uniform_det_sediment = 0.0_wp
         !! Uniform initial sediment detritus carbon (mol m-2) for `ic_source = "uniform"` (with `sinking`).
      real(wp) :: ic_uniform_detfe_sediment = 0.0_wp
         !! Uniform initial sediment detrital iron (mol m-2) for `ic_source = "uniform"` (with `sinking`).
      real(wp) :: ic_uniform_caco3_sediment = 0.0_wp
         !! Uniform initial sediment CaCO3 (mol m-2) for `ic_source = "uniform"` (with `sinking`).
      character(len=16) :: carbonate_ts = "as_is"
         !! T/S the carbonate chemistry sees. `"as_is"` (default, OM3 parity): the model's T and S
         !! unconverted. `"convert"`: under `[ocean.eos] ts_convention = "cons_abs"` turn
         !! Conservative Temperature / Absolute Salinity into potential temperature / practical
         !! salinity first (identical to `"as_is"` under `"pot_prac"`).
      real(wp) :: dt_npzd = 900.0_wp
         !! Ecosystem sub-step (s): a source call of `dt` runs `max(1, nint(dt/dt_npzd))` sub-steps.
      logical :: do_caco3_dynamics = .true.
         !! Dynamic CaCO3 production (PIC:POC, Lehmann & Bach 2025) and dissolution (calcite,
         !! aragonite, detritus-driven, gut). Off: PIC:POC = `f_inorg + 0.025` and a static rate.
      logical :: do_colloidal_shunt = .true.
         !! The iron colloid pool and its coagulation/aggregation sink.
      logical :: do_nitrogen_fixation = .true.
         !! Implicit nitrogen fixation (a nitrate source in warm water).
      character(len=16) :: ic_source = "uniform"
         !! Initial condition of every WOMBAT-lite tracer. `"salinity"` / `"temperature"`: a copy of
         !! that tracer's field (a transport check: each tracer must keep tracking its source;
         !! `"temperature"` gives structure when salinity is uniform). `"uniform"`: the per-tracer
         !! `ic_uniform_<name>` value on every layer of every wet column, vanished fillers included (the default: all zero unless set, so a
         !! biogeochemistry run never starts from a copy of salinity by accident).
      real(wp) :: ic_uniform_no3 = 0.0_wp
         !! Uniform initial nitrate (mol kg-1) for `ic_source = "uniform"`.
      real(wp) :: ic_uniform_phy = 0.0_wp
         !! Uniform initial phytoplankton carbon (mol kg-1) for `ic_source = "uniform"`.
      real(wp) :: ic_uniform_phyfe = 0.0_wp
         !! Uniform initial phytoplankton iron (mol kg-1) for `ic_source = "uniform"`.
      real(wp) :: ic_uniform_o2 = 0.0_wp
         !! Uniform initial dissolved oxygen (mol kg-1) for `ic_source = "uniform"`.
      real(wp) :: ic_uniform_zoo = 0.0_wp
         !! Uniform initial zooplankton carbon (mol kg-1) for `ic_source = "uniform"`.
      real(wp) :: ic_uniform_zoofe = 0.0_wp
         !! Uniform initial zooplankton iron (mol kg-1) for `ic_source = "uniform"`.
      real(wp) :: ic_uniform_det = 0.0_wp
         !! Uniform initial detrital carbon (mol kg-1) for `ic_source = "uniform"`.
      real(wp) :: ic_uniform_detfe = 0.0_wp
         !! Uniform initial detrital iron (mol kg-1) for `ic_source = "uniform"`.
      real(wp) :: ic_uniform_caco3 = 0.0_wp
         !! Uniform initial calcium carbonate (mol kg-1) for `ic_source = "uniform"`.
      real(wp) :: ic_uniform_dic = 0.0_wp
         !! Uniform initial dissolved inorganic carbon (mol kg-1) for `ic_source = "uniform"`. Must be > 0 with
         !! `sources = true` (refused at configure: the carbonate solve fails on a zero or negative DIC).
      real(wp) :: ic_uniform_alk = 0.0_wp
         !! Uniform initial alkalinity (mol kg-1) for `ic_source = "uniform"`. Must be > 0 with `sources = true`
         !! (refused at configure: the carbonate solve fails on a zero or negative alkalinity).
      real(wp) :: ic_uniform_fe = 0.0_wp
         !! Uniform initial dissolved iron (mol kg-1) for `ic_source = "uniform"`.
      real(wp) :: ic_uniform_pchl = 0.0_wp
         !! Uniform initial phytoplankton chlorophyll (mol kg-1) for `ic_source = "uniform"`.
   end type ocean_wombatlite_config_t

   type :: ocean_bt_config_t
      integer :: n_inner = 0
         !! Mode-split barotropic substeps per outer step.  `0` (default)
         !! routes the unsplit `ocean_dyn_step`; `>= 1` routes the split
         !! solver with that many fast substeps (production ~30-100).
         !! Overwritten when `auto_n_inner = .true.`.
      logical :: auto_n_inner = .false.
         !! If `.true.`, derive `n_inner` at setup from the gravity-wave
         !! CFL, evaluated per WET cell (local depth with local cell size,
         !! MOM6 `set_dtbt`; land never limits it).  Default `.false.`.
      real(wp) :: cfl_bt_safety = CFL_BT_SAFETY_DEFAULT
         !! Safety fraction on the shallow-water CFL bound when
         !! `auto_n_inner = .true.` (typical 0.65-0.7).
      real(wp) :: dtbt = BT_DTBT_UNSET
         !! OM3-style barotropic step definition (MOM6 `DTBT`).  Unset
         !! (`BT_DTBT_UNSET`, the default) leaves `n_inner` to `n_inner` /
         !! `auto_n_inner` + `cfl_bt_safety`.  When set it REPLACES them:
         !! `< 0` is the fraction `|dtbt|` of the largest stable step
         !! `dt_max` (domain minimum over wet cells of
         !! `1/dt_max^2 = 1/2 (1 + 2 bebt) [ (1/A_T) sum_faces g D_f dy_f/dx_f
         !! + sum_corners f^2 ]`), `0` means `-0.98`, and `> 0` is a fixed
         !! substep in seconds.  `n_inner = ceiling(dt / dtbt_used)` in every
         !! case.  Fails loud together with `auto_n_inner = .true.` or a
         !! non-default `cfl_bt_safety`.
      real(wp) :: dtbt_reset_period = -1.0_wp
         !! Seconds between recomputations of `dt_max` (and so `n_inner`)
         !! from the live layer thicknesses, when `dtbt` is set: `0`
         !! recomputes every dynamics step, `> 0` every that many seconds
         !! (a mid-period restart re-derives at its first step, so it is not
         !! bit-identical to the uninterrupted run), `< 0` (default) only at
         !! initialisation.  Ignored (fails loud if `>= 0`) when `dtbt` is
         !! unset.
      real(wp) :: bebt = 0.1_wp
         !! BT continuity-flux velocity projection weight (MOM6 `BEBT`).
         !! Default `0.1` = MOM6's own default for that parameter: damps
         !! the barotropic gravity waves at
         !! `|λ|² = 1 − b·a²` per substep (`a = c·dt_bt·k_eff`), which is
         !! what damps the barotropic grid-scale mode under `pred_corr`.
         !! `0.0` = pure forward-backward Euler (neutral, the pre-2026-09-22
         !! default).  The FB stability limit tightens to
         !! `a ≤ 2/√(1+2·bebt)` (MOM6 `set_dtbt`'s `1+2·BEBT` factor).
      logical :: use_cont_type = .false.
         !! When `.true.`, the BT substep uses a piecewise-cubic
         !! flux-bounded closure instead of `uh = u·h_face`.  Default `.false.`.
      logical :: cont_corr_bounds = .false.
         !! When `.true.` (and `use_cont_type`), the η-correction bound
         !! uses the BT_cont face-by-face flux limits.  Default `.false.`.
      logical :: upstream_h_face = .false.
         !! When `.true.`, the BT chain uses per-face upstream-PPM
         !! column-sum thickness instead of centred `h_face`.  Default `.false.`.
      logical :: correction_h_weighted = .false.
         !! RETIRED (2026-10-02) — setting it `.true.` is a fail-loud
         !! `validate_config` error.  It distributed the barotropic
         !! increment by `h_face(k)/⟨h⟩_h`, which is not energy-conserving:
         !! beyond the barotropic `ΔKE` it adds a positive-definite source
         !! `½Δ²·H·(κ−1)`, `κ = Σh³Σh/(Σh²)²`, plus a shear feedback that
         !! grew the stretched-`z_fixed` 1-degree Southern Ocean to a
         !! non-finite state on day 16.  MOM6 has no h-weighted fold (its
         !! barotropic acceleration is the same in every layer).  The key
         !! stays registered only so the refusal can say why; drag-aware
         !! weighting is `correction_visc_rem`.
      logical :: correction_visc_rem = .false.
         !! Retired; `.true.` is refused because MOM6 applies the
         !! barotropic correction uniformly across layers, then lets the
         !! implicit friction distribute it. Remnant-weighting the fold
         !! applies that friction twice and can produce an unbounded
         !! correction. Use `visc_rem_chain`, which retains the uniform
         !! fold.
      logical :: visc_rem_chain = .true.
         !! Enables the MOM6-style viscous-remnant chain for barotropic forcing, continuity
         !! renormalization and drag. Default ON. With `[ocean.vdiff] hvel_mom6` and `bbl_glue`
         !! the fast mode sees the same friction as the layered solve. The barotropic
         !! correction stays uniform across layers, as in MOM6. Without `implicit_drag` or
         !! `bbl_glue`, `visc_rem` is 1 and the chain is a no-op. `strong_drag` and
         !! `rescale_strong_drag` stay separate. Mutually exclusive with `substep_drag`;
         !! `.false.` restores the linear-piston `bt_rem` behaviour.
      character(len=16) :: split_scheme = "pred_corr"
         !! Outer time integration of the split-explicit ocean path (SPEC §4 S3/S4).
         !! `"pred_corr"` (default): MOM6 predictor-corrector, neutrally stable to `ω·dt = 2`.
         !! Refused fail-loud by `validate_config` with `eulerian_z` and `[ocean.wetdry] enable`.
         !! `"ssp_rk2"` (EXPERIMENTAL label on the answer; the path is fully tested): two
         !! identical stages plus an SSP average, with the widest envelope (accepts `eulerian_z`
         !! and wet/dry). It amplifies internal gravity waves by `sqrt(1 + (ω·dt)^4/4)` per
         !! step, so it manufactures energy from a motionless stratified state. That matters
         !! only for quiescent or weakly damped runs. Both support `dt_tracer_advect_ratio > 1`.
      real(wp) :: pc_be = 0.6_wp
         !! pred_corr predictor fraction (MOM6 `BE`, 0.6 in the control run):
         !! the predictor's provisional velocity advances to `BE·dt`; only
         !! the corrector takes the full step.  Unused under ssp_rk2.
      logical :: renorm_visc_rem = .false.
         !! MOM6 continuity-inversion parity (SPEC §4 S2b): pass `visc_rem_u/v` into the
         !! slow-continuity transport renormaliser, which then uses the gamma-weighted form
         !! `u_cor = u + du*gamma_k`. A heavily frictioned layer gets a smaller share of the
         !! barotropic correction, and the same weighting reaches the mass fluxes. Changes
         !! answers when on. Self-sufficient: the visc_rem producer runs whenever this is on,
         !! decoupled from the retired `correction_visc_rem`.
      logical :: forcing_visc_rem = .false.
         !! MOM6 `wt_u` parity for the BT FORCING assembly: weight each layer's contribution to
         !! `F_bt_u/v` (and to the PGF-projection subtraction) by `h_face*visc_rem(k)` instead
         !! of `h_face`. Layers the implicit friction immediately damps (grounded sliver stacks
         !! under the vdiff BBL glue) then contribute nothing to the fast loop, which otherwise
         !! integrates their spurious grounded-layer PGF ballistically (PGF_BUG.md §9).
         !! Self-sufficient: the visc_rem producer runs whenever this is on.
      logical :: bt_rem_from_visc_rem = .false.
         !! Build `bt_rem_u/v` from the viscous remnant used by the
         !! layered momentum solve, matching MOM6:
         !! `av_rem = Σ_k frhat_k·visc_rem_k` (the visc_rem depth mean,
         !! `frhat_k` the face layer fraction `derive_bt_from_layers`
         !! already uses), then `bt_rem = mask·av_rem**(1/n_inner)`,
         !! zero where `mask·av_rem <= 0`. The value is computed once
         !! per barotropic call and used as the substep multiplier.
         !! Default `.false.`; the remnant producer runs when needed.
         !! Mutually exclusive with `substep_drag` to avoid applying
         !! bed drag twice. Composes with `bt_halo > 0` and `wave_drag`.
      logical :: strong_drag = .false.
         !! MOM6 `BT_STRONG_DRAG` (default `.false.`):
         !! replace the plain power form with the rational approximation
         !! `bt_rem = mask·n_inner·av_rem/(1 + (n_inner-1)·av_rem)`, which
         !! damps LESS aggressively per substep for a given `av_rem` —
         !! recommended only if the plain `av_rem**(1/n_inner)` form still
         !! leaves the acceptance-gate run unstable (D3, a measured
         !! deviation to report, not a default).  Requires
         !! `bt_rem_from_visc_rem = .true.`; inert otherwise (checked in
         !! `validate_config`).
      logical :: rescale_strong_drag = .false.
         !! MOM6 `RESCALE_STRONG_DRAG`: under `strong_drag`,
         !! `bt_rem**n_inner /= av_rem` exactly (the rational form is only
         !! an approximation), so the barotropic-correction `Δu` is
         !! rescaled by `min(bt_rem**n_inner/av_rem, 1.0)` before it is
         !! folded into the layers, keeping the correction consistent
         !! with the TRUE depth-mean remnant.  Requires `strong_drag =
         !! .true.`; inert (and refused) otherwise.
      character(len=16) :: frhat_scheme = "hybrid"
         !! Per-layer face-thickness closure for every barotropic depth mean that reads a layer's
         !! face thickness (`derive_bt_from_layers`, `face_depth_mean_u/v`, `forcing_visc_rem`'s
         !! `wt_u`, the `apply_bt_correction` folds, `av_rem`). `"hybrid"` (default): MOM6's
         !! `HVEL_SCHEME=HYBRID`, arithmetic mean above the shallower bed depth of the two
         !! abutting columns and harmonic mean below it, blended across the transition, so a thin
         !! partial-bed layer is not inflated next to a thick neighbour. Does not affect
         !! `use_upstream_h_face`. `"arithmetic"`: plain `0.5*(h_L + h_R)`. With `hvel_mom6`,
         !! `bbl_glue` and `visc_rem_chain` also `.false.`, it restores the pre-flip behaviour.
      logical :: correction_bc_pgf = .false.
         !! Adds a per-layer baroclinic-PGF retro-correction for the η
         !! change during the BT substep.  Requires `pgf%form = "fv_mom6"`.
      logical :: bc_pgf_forcing = .true.
         !! MOM6 split (`BT_force` + `eta_PF`): the barotropic substep is
         !! forced by the depth mean of the FULL slow PGF — baroclinic
         !! part included — minus only the free-surface term that PGF
         !! itself carries at the η it was evaluated on (none for the
         !! surface-relative MONT/FV_LITE/FV_WRIGHT forms), which the
         !! substep's own `-g_bt·∇η` replaces.  `.false.` restores the legacy split, which
         !! subtracted the WHOLE depth-mean PGF and so never let the
         !! barotropic mode feel the baroclinic bottom-pressure gradient
         !! (JEBAR; ~0 Sv through Drake Passage on the global 1° case
         !! against MOM6's ~160 Sv).
      logical :: substep_drag = .false.
         !! Multiplies the per-face BT velocity update by a damping factor
         !! every inner step.
      logical :: substep_zeta_ke = .true.
         !! `.true.` (default, bit-identical): the BT fast loop integrates its live relative
         !! vorticity and KE gradient, `(zeta_bt+f)*v - grad KE_bt`, every substep. `.false.`
         !! (MOM6 parity): planetary Coriolis only (`f*v`). zeta_bt-advection and grad KE stay
         !! frozen in the depth-mean forcing `F_bt_*_fast`, as in MOM6's `btstep_find_Cor`.
         !! `subtract_fast_cor_ref` reduces to its `f*vbar` part so the tau=0 cancellation stays
         !! exact. Needed because the live nonlinear terms host a wall-trapped ~4dx BT mode on
         !! shelf rims that `bound_kh` viscosity cannot damp at large `dt`.
      logical :: wave_drag = .false.
         !! Master switch for the barotropic linear (Rayleigh) wave drag
         !! — the bulk energy sink for the barotropic tide (Egbert & Ray
         !! 2001; Jayne & St Laurent 2001), MOM6 `BT_LINEAR_WAVE_DRAG`.
         !! Default `.false.` => bit-identical.  Composes multiplicatively
         !! with `substep_drag` inside `bt_rem_u/v`.
      character(len=32) :: wave_drag_form = "uniform"
         !! `r_H` filler: "uniform" (global scalar), "roughness_proxy"
         !! (resolved-bathymetry-variance proxy for Jayne & St Laurent
         !! `<h^2>`), or "file" (reserved for PR-14's NetCDF map reader —
         !! fail-loud not-implemented today).
      real(wp) :: wave_drag_scale = 1.0_wp
         !! Global tuning multiplier on `r_H` (MOM6 `BT_WAVE_DRAG_SCALE`).
      real(wp) :: wave_drag_r_uniform = 0.0_wp
         !! Piston velocity `r_H` (m/s) for `wave_drag_form = "uniform"`.
      real(wp) :: wave_drag_kappa = 6.2832e-4_wp
         !! Topographic wavenumber `kappa` (1/m) for
         !! `wave_drag_form = "roughness_proxy"`.  Same default as
         !! `[ocean.tidal_mixing] kappa_itides` — keep them equal.
      real(wp) :: wave_drag_n_bot = 1.0e-3_wp
         !! Reference near-bottom buoyancy frequency `N_bot` (1/s) for
         !! `wave_drag_form = "roughness_proxy"`.
      real(wp) :: wave_drag_h2_max = 2.5e4_wp
         !! Ceiling on the resolved-bathymetry `<h^2>` proxy (m^2; ⇔
         !! h_rms <= 158 m) for `wave_drag_form = "roughness_proxy"`.
      character(len=256) :: wave_drag_file = ""
         !! Reserved for PR-14 (MOM6 `BT_WAVE_DRAG_FILE`); unused today.
      character(len=64) :: wave_drag_var = "rH"
         !! Reserved for PR-14 (MOM6 `BT_WAVE_DRAG_VAR`); unused today.
      integer :: bt_halo = BT_HALO_AUTO_SENTINEL
         !! Wide-halo march-in width. `-1` (default) = AUTO: on more than one rank, the widest of
         !! 8/4/2 that fits (`BT_HALO_AUTO_WIDTH`, `n_inner - nghost + 2`, smallest tile); 0 on
         !! one rank, when nothing fits, when `n_inner` is below `BT_HALO_AUTO_MIN_NINNER`, or
         !! for `bt_halo_auto_exclusion` configurations. `0` = explicit off (per-substep
         !! exchange). `> 0` widens the BT ghost band to `nghost + bt_halo`, one grouped exchange
         !! every `bt_halo/2` substeps; odd values round down with a warning. Set explicitly,
         !! these refuse fail-loud: wet/dry, `use_cont_type`, `upstream_h_face`, Chapman edges,
         !! cavity dynamics, `inhalo_march`, `dtbt_reset_period >= 0`, tiles narrower than
         !! `nghost + bt_halo`. Keep `bt_halo_auto_exclusion` and `validate_config` in lockstep.
      logical :: inhalo_march = .false.
         !! EXPERIMENTAL. In-halo barotropic march: inside the existing `nghost`-wide halo the
         !! fast loop exchanges ghost bands once every `inhalo_stride` substeps and drops the
         !! mid-substep u exchange. `nghost - 1` substeps leave owned cells exact. Contract:
         !! N ranks == 1 rank, bitwise, on owned cells. Default off. Mutually exclusive with
         !! `bt_halo > 0`; refused with wet/dry, `use_cont_type`, `upstream_h_face`, tides, psurf.
         !! See `docs/CAPABILITIES_AND_LIMITATIONS.md`.
      integer :: inhalo_stride = 0
         !! Substeps per ghost exchange under `inhalo_march`.  `0` = derive
         !! (`nghost - 1`, floored at 1).  A larger value breaks the contract
         !! (owned cells go inexact) and is refused at configure.
   end type ocean_bt_config_t

   type :: ocean_debug_config_t
      !! `[ocean.debug]`: forensic probes for the ocean dyn-core.
      !! Every knob defaults off ⇒ bit-identical (untaken branches); all
      !! are HEAVY when on (device waits / serialised apply chains) —
      !! investigation tools, not production diagnostics.  Output is
      !! greppable fixed-format rows (BUDGET / KE_ATTR / CHKSUM /
      !! HOTFACE); reader: `tools/read_chksum.py`.
      logical :: budget = .false.
         !! Per-stage BT power-budget probe (BUDGET rows).
      logical :: ke_attr = .false.
         !! Per-segment layer-KE attribution meter (KE_ATTR rows) —
         !! serialises the velocity-apply chain while sampling.
      integer :: ke_attr_start_step = 0
         !! First outer step the KE meter samples (0 = from start).
      integer :: ke_attr_end_step = 0
         !! Last outer step the KE meter samples (0 = no upper bound).
      logical :: chksum = .false.
         !! MOM6-style per-phase field checksums (CHKSUM rows) + the
         !! HOTFACE argmax-face anatomy at the tendency seams — the
         !! first-diverging-operator / non-finite-minting attribution
         !! probe.  Device waits + reductions per phase seam.
      integer :: chksum_start_step = 0
         !! First outer step the chksum probe samples (0 = from start).
      integer :: chksum_end_step = 0
         !! Last outer step the chksum probe samples (0 = no upper bound).
      logical :: chksum_interior = .false.
         !! Restrict every chksum reduction to PHYSICAL cells (drop the ghost ring). Default
         !! `.false.` = whole-array output. Turn ON to compare a 1-rank run with an N-rank run:
         !! with ghosts included the reduced values differ between decompositions even for
         !! correct code. Interior-only makes the value set identical by construction, and
         !! `bits` (an exact integer reduction) then matches on any layout, so the first stage
         !! whose `bits` disagree marks a decomposition bug.
   end type ocean_debug_config_t

   type :: ocean_mpi_config_t
      !! `[ocean.mpi]`: multi-rank MPI debug and tuning controls.
      logical :: poison_ghosts = .false.
         !! Debug knob — sentinel-NaN the exchange-covered ghost bands at
         !! each outer-step start; any unexchanged-ghost consumption becomes
         !! a loud NaN.  Default `.false.` = bit-identical (untaken branch).
   end type ocean_mpi_config_t

   type :: ocean_wetdry_config_t
      !! `[ocean.wetdry]`: dynamic wetting/drying for the split-explicit
      !! barotropic substep (docs/ocean_wetdry_plan.md).  Default off ⇒
      !! byte-identical everywhere (the wd_* workspaces stay unallocated and
      !! the substep runs its unmodified centred-face path).
      logical :: enable = .false.
         !! Master switch: upwind BT face thickness, the positive-definite outflow
         !! limiter and the bed-blocking momentum gate.  Requires the sigma coordinate and
         !! `[ocean.continuity] ppm_limit_pos`.  Use `pred_corr` for tides: `ssp_rk2` damps
         !! them.  Multi-rank: bit-identical to one rank (`nghost >= 3`); refused on >1 rank
         !! with the tripolar fold, a clamped/chapman/sponge/nested/inflow/discharge edge, or
         !! Orlanski / full Flather / nudging / tracer reservoirs on an open or tidal edge
         !! (unproven).  An OPEN/TIDAL-edge wet column shallower than 10 x `dry_depth` is
         !! refused at configure (any rank count).
      real(wp) :: dry_depth = 0.05_wp
         !! Total-depth dry threshold (m): a column with `D < dry_depth`
         !! is dynamically dry (masked).  Must be > 0.
      real(wp) :: rewet_depth = 0.10_wp
         !! Hysteresis re-wet threshold (m): a dry column re-wets only when
         !! `D > rewet_depth`.  Must be > `dry_depth` (kills wet/dry
         !! flip-flop chatter at the front).
      real(wp) :: land_margin = 5.0_wp
         !! Static-land headroom (m) above rest MSL, used ONLY when enable=.true.
         !! A column is STATIC LAND (metrics zeroed at configure) iff its bed is
         !! above the highest credible water level: `b < -land_margin` (b positive-
         !! down, so -land_margin is `land_margin` metres above rest MSL). Columns
         !! with `-land_margin <= b < LAND_DEPTH_THRESHOLD` are INTERTIDAL: they
         !! seed wet_mask=1 (real metrics) and the dynamic wd_wet_dyn gate handles
         !! their wetting/drying. Set to the expected tidal amplitude + surge. When
         !! enable=.false. this knob is inert (the LAND_DEPTH_THRESHOLD seed runs).
      real(wp) :: heat_full_depth = 0.0_wp
         !! Total depth (m) below which the surface heat flux ramps down linearly, as `D/heat_full_depth`:
         !! a thinner column then warms or cools no faster than one of this depth.  The heat left out
         !! never enters the model (no sediment heat store).  Salt is not scaled, so runoff given as a
         !! virtual salt flux keeps its full effect.  `0` (default): off, the full flux on any wet column.
   end type ocean_wetdry_config_t
   type :: ocean_pgf_config_t
      character(len=16) :: form = "mont"
         !! Pressure-gradient kernel variant. `"mont"` (default): Boussinesq Montgomery-potential
         !! form, valid over sloping bathymetry and every vcoord, identical to `"fv_lite"` on
         !! equal-thickness columns, exact at rest in isopycnal columns, and the cheapest.
         !! `"fv_lite"` and `"fv_wright"`: FV sigma-aware kernels. `"fv_lite"` shares `"mont"`'s
         !! physics (layer-mean rho) and differs only where layer thicknesses are unequal across a
         !! face. `"gprime"`: reduced-gravity layered PGF (NK = 2 only). `"fv_mom6"`: faithful
         !! FV-Bouss port (used by `gfs_scale`).
      real(wp) :: gprime_gfs = 9.81_wp
         !! Free-surface gravity (m/s²) for the gprime PGF.
      real(wp) :: gprime_gint = 0.0098_wp
         !! Internal-interface reduced gravity (m/s²) for the gprime PGF.
      real(wp) :: gfs_scale = 1.0_wp
         !! Free-surface gravity scaling for the FV_MOM6 PGF.  Default 1.0
         !! = no reduction.  When < 1, applies a Montgomery `dM` correction
         !! and evolves η at the reduced gravity.  Active only under
         !! `form = "fv_mom6"`.
      real(wp) :: maxvel = 0.0_wp
         !! Velocity-truncation clamp (m/s): `u = sign(u)·min(|u|, maxvel)`
         !! after each outer dyn step.  Default 0 = disabled.
      real(wp) :: cfl_trunc = 0.0_wp
         !! Advective-CFL velocity truncation threshold (nondimensional).
         !! When > 0, faces with `|u|·dt/dx > cfl_trunc` are clipped to
         !! `0.9·cfl_trunc·dx/dt` (runs before the `maxvel` cap).  Default
         !! 0.0 = disabled (bit-identical).
      logical :: mass_weight = .false.
         !! FV_MOM6 shelf-break mass-weighting.  When `.true.`, biases the
         !! layer density in the horizontal pressure integral toward the
         !! thinner column at unequal-depth faces, cancelling the spurious
         !! bottom-layer PGF.  Reduces to bit-identical on aligned columns.
         !! Default `.false.`.  Active only under `form = "fv_mom6"`.
      logical :: reconstruct_for_pressure = .false.
         !! FV_MOM6 in-layer T/S reconstruction (Adcroft, Hallberg & Harrison 2008; White, Adcroft
         !! & Hallberg 2009). `.false.` (default): layer-mean (PCM) density. `.true.`: each layer's
         !! pressure anomaly by 5-point Boole quadrature of a monotone PLM/PPM T/S profile. Active
         !! only under `form = "fv_mom6"` (fail-loud otherwise). Costs 5 EOS evaluations per layer
         !! and 15 per face per layer, with no hoisting.
      integer :: recon_scheme = 1
         !! In-layer reconstruction scheme: 1 = PLM, 2 = PPM.  Mirrors
         !! MOM6 `Recon_Scheme`.  Only consulted when
         !! `reconstruct_for_pressure = .true.`.
      logical :: insitu_density = .true.
         !! FV_MOM6 constant-by-layer (PCM) density at its IN-SITU pressure `p = -g*rho0*z`
         !! (MOM6 `int_density_dz_generic_pcm`; default). `.false.` = legacy integral of the
         !! POTENTIAL density `ms%rho_layer` at the uniform `[ocean.eos] p_ref`, which loses the
         !! pressure dependence of the horizontal density gradient away from `p_ref`. Consulted
         !! only by `form = "fv_mom6"` with `reconstruct_for_pressure = .false.` and a
         !! pressure-dependent EOS (`wright`, `roquet_spv`); for `linear` the two coincide.
         !! `wright` integrates analytically; `roquet_spv` uses a 5-point Boole rule (costlier).
      logical :: linear_eos_exact_face = .false.
         !! FV_MOM6 with `eos = "linear"`: exact along-face integral of the layer pressure
         !! increment for density and thickness linear along the face, as in MOM6. `.false.`
         !! (default) = average of the two columns, whose error on tilted layers differs from
         !! layer to layer. Mass-weighted faces follow MOM6 too. `validate_config` refuses other
         !! forms. No effect (warning) with a nonlinear EOS or `reconstruct_for_pressure`. A face
         !! with a vanished layer keeps the average.
      logical :: p_top_in_bc = .false.
         !! Add the top-of-column load `multilayer_state_t%p_top` (Pa) to the FV_MOM6 pressure-stack
         !! surface BC: `pa(nz+1) = rho_ref*g*eta_geo + p_top`. Default `.false.` gives
         !! `pa(nz+1) = rho_ref*g*eta_geo`. Not a double count: a depth-uniform `p_top` shifts every
         !! layer's PFu by the same amount, and under the MOM6 split (`[ocean.bt] bc_pgf_forcing`)
         !! its surface part is shed from the barotropic forcing and carried once by `eta_forcing`.
         !! On the unsplit driver (`n_inner = 0`) this term is the load's only path to momentum.
         !! FV_MOM6 only (PCM and `reconstruct_for_pressure` branches); `validate_config` refuses
         !! other forms. Orthogonal to `[ocean.psurf] in_eos`. Inert with `[ocean.psurf] enable =
         !! .false.` (a warning says so).
   end type ocean_pgf_config_t
   type :: ocean_eos_config_t
      character(len=16) :: eos = "linear"
         !! Equation-of-state variant. `"linear"` (default, two-tracer), `"wright"` (Wright 1997
         !! rational), `"roquet_spv"` (Roquet et al. 2015 specific-volume polynomial,
         !! polyTEOS10_75t, dS=24), `"roquet_rho"` (Roquet et al. 2015 in-situ density polynomial,
         !! polyTEOS10_55t, dS=32; no 1/SV division, agrees with `"roquet_spv"` only to the paper's
         !! rms accuracy). Both Roquet variants are refused with the `"fv_wright"` PGF (fail-loud).
         !! `"teos10"` parses but is refused at configure (not implemented).
      character(len=16) :: tfreeze_set = "seaice"
         !! Named freezing-point (liquidus) coefficient set for `eos_freezing_point`:
         !! `T_f = lambda1*S + lambda2 + lambda3*p`, with lambda in degC/PSU, degC and degC/Pa.
         !!   * `"seaice"` (default): SIS2/MOM6 sea-ice liquidus, lambda = (-0.054, 0, -7.53e-8).
         !!   * `"isomip"`: ISOMIP+ liquidus (Asay-Davis et al. 2016, GMD 9, Table 4),
         !!     lambda = (-0.0573, 0.0832, -7.53e-8). Required for ISOMIP+ ice-shelf-cavity runs.
         !! The sets differ by ~0.03 degC at S = 34.5, enough to flip the sign of a basal melt
         !! rate, so a bad value is a fail-loud `validate_config` error. Named sets only, so the
         !! lambdas cannot mix sources. Ocean-side liquidus only: the SIS2 brine-pocket slope
         !! (`ICE_DTF_DS`) is not switched, so the two disagree under `"isomip"`.
      real(wp) :: p_ref = 0.0_wp
         !! Reference pressure (Pa, `>= 0`) at which the POTENTIAL density `ms%rho_layer` is
         !! evaluated. Default 0 (surface density, sigma_0). Read by `"wright"` and `"roquet_spv"`;
         !! `"linear"` ignores it. Must stay horizontally uniform: `rho_layer` is differenced along
         !! layers (Montgomery PGF, FV integrands) and vertically (vmix N^2), so an (i,j)-varying
         !! reference creates a spurious along-layer gradient. Spatially varying surface loads go
         !! to `[ocean.psurf] in_eos`. A representative depth (e.g. 2.0e7 Pa, sigma_2) suits
         !! cavity or abyssal studies. Distinct from `[vcoord] rho_ref_pressure`, which sets the
         !! density-coordinate remap; keep them equal for a density-coordinate run.
      character(len=16) :: ts_convention = "pot_prac"
         !! Meaning of the prognostic T/S tracers. `"pot_prac"` (default): potential temperature
         !! (degC) and practical salinity. `"cons_abs"`: Conservative Temperature and Absolute
         !! Salinity (TEOS-10); requires `eos` in {roquet_rho, roquet_spv}. Under `"cons_abs"`,
         !! theta/SP `[ocean.zinit]` files are converted on read, `[ocean.restore]` targets are
         !! read in model convention, `[ocean.bulk_flux]` uses theta = `pt_from_ct(SA, CT)`,
         !! `[ocean.cavity_melt]` solves in theta/SP on its own liquidus, and the `temperature_pt`
         !! / `salinity_sp` diagnostics give theta/SP. Scalar and analytic ICs are not converted.
      character(len=16) :: tfreeze_form = "linear"
         !! Liquidus functional form for `eos_freezing_point`.
         !!
         !!   * `"linear"` (DEFAULT ⇒ bit-identical) — the `tfreeze_set`
         !!     coefficients.
         !!   * `"teos_poly"` — the TEOS-10 polynomial `CT_f(SA, p,
         !!     sat_frac)` (manual section 3.33; McDougall & Barker 2011).
         !!     S is read as SA, the result is a Conservative Temperature
         !!     (about -1.92 degC at SA = 35.16504, p = 0).  Requires
         !!     `ts_convention = "cons_abs"`.
      real(wp) :: tfreeze_sat_frac = 0.0_wp
         !! Air-saturation fraction of the TEOS-10 polynomial liquidus
         !! (`tfreeze_form = "teos_poly"`; 0 = no dissolved air, 1 = fully
         !! air-saturated).  Ignored by the linear form.  The default 0 is
         !! ACCESS-OM3 parity: OM3 runs `TFREEZE_FORM = "TEOS_POLY"`, the
         !! polynomial without the dissolved-air term.
      real(wp) :: c_p = SEAWATER_CP_DEFAULT
         !! Seawater heat capacity (J/(kg K)) used for every ocean-side
         !! heat-flux <-> temperature-tendency conversion (MOM6 `C_P`).
         !! Default 3992 under BOTH `ts_convention`s: it is the historical
         !! value and the one ACCESS-OM3 sets (its CT/SA run keeps
         !! `C_P = 3992`).  The exact TEOS-10 value for Conservative
         !! Temperature is cp0 = 3991.86795711963 (IOC/SCOR/IAPSO 2010,
         !! eq. 3.3.3); set it explicitly to get Q/(rho0*cp0) as the CT
         !! tendency.  Sea-ice thermodynamics keep their own constant.
   end type ocean_eos_config_t
   type :: ocean_bdrag_config_t
      character(len=16) :: form = "quadratic"
         !! Bottom-drag variant: "quadratic" (default, log-layer
         !! du/dt = -C_d·|U|·u/h) or "linear" (Rayleigh du/dt = -r·u).
      real(wp) :: cd = 0.0_wp
         !! Quadratic drag coefficient (dimensionless).  Typical 2.5e-3.
         !! Zero disables the quadratic branch.
      real(wp) :: r = 0.0_wp
         !! Linear Rayleigh coefficient (1/s).  Active when `form = "linear"`.
      real(wp) :: hbbl = 0.0_wp
         !! Bottom-boundary-layer thickness (m) over which drag is
         !! distributed.  Zero (default) = bed-only mode.
      real(wp) :: bg_vel = 0.0_wp
         !! Background velocity floor (m/s) for the distributed quadratic
         !! form.  Typical 0.1 m/s.
      real(wp) :: bbl_thick_min = 0.0_wp
         !! Minimum effective BBL thickness (m).  Typical 0.1 m.
      real(wp) :: bed_factor = 1.0_wp
         !! Multiplier on the bed-layer (k=1) drag tendency only.  Default
         !! `1.0` = bit-identical.
      logical :: channel_drag = .false.
         !! Lateral side-wall (channel) drag: a per-layer Rayleigh sink at
         !! every layer with a partially blocked cross-stream perimeter.
         !! Default `.false.`.  Flat-bottom/all-wet ⇒ exact no-op.
      real(wp) :: cdrag_side = 0.0_wp
         !! Side-wall drag coefficient (dimensionless) for the channel drag.
         !! Zero (default) disables the branch.
      logical :: implicit = .false.
         !! Backward-Euler (implicit) bottom drag: `u^{n+1}=u/(1+dt·λ)`,
         !! unconditionally stable.  Default `.false.` = explicit
         !! forward-Euler (bit-identical) but unstable on thin shelf layers.
         !! Recommend `.true.` for shallow-shelf runs.
   end type ocean_bdrag_config_t

   type :: ocean_tdrag_config_t
      !! `[ocean.tdrag]` — ICE-SHELF TOP drag, the mirror of
      !! `[ocean.bdrag]` at `k = nz`.  Requires
      !! `[ocean.cavity_dyn] enable` (without a draft there is no ice
      !! base and `cover_frac` is identically zero, so the kernel would
      !! be a no-op with a cost).  Default `enable = .false.` ⇒ the slot
      !! is a placeholder, no kernel runs, every path is bit-identical.
      logical :: enable = .false.
         !! Master switch.  Requires `[ocean.cavity_dyn] enable`.
      character(len=16) :: form = "quadratic"
         !! Top-drag variant: "quadratic" (default, `du/dt =
         !! -C_d*|U|*u/h`, the ISOMIP+ prescription) or "linear"
         !! (Rayleigh `du/dt = -r*u`).  Enum mirrors
         !! `parse_tdrag_variant` in `rdb_ocean_top_drag`.
      real(wp) :: cd = 0.0_wp
         !! Quadratic drag coefficient (dimensionless).  ISOMIP+ value
         !! 2.5e-3 (Asay-Davis et al. 2016 Table 4).  Zero disables the
         !! quadratic branch.  When `[ocean.cavity_melt] enable`, this
         !! is THE `C_d` for both momentum and the melt friction
         !! velocity — see the `cdrag_top` agreement rule in
         !! `validate_config`.
      real(wp) :: r = 0.0_wp
         !! Linear Rayleigh coefficient (1/s).  Active when
         !! `form = "linear"`.
      real(wp) :: htbl = 0.0_wp
         !! Top-boundary-layer thickness (m) the stress is distributed
         !! over (the mirror of `[ocean.bdrag] hbbl`).  Zero (default)
         !! = layer-`nz`-only.  Positive values keep the explicit drag
         !! rate finite where a sigma coordinate thins the top layer near
         !! a grounding line.
      real(wp) :: bg_vel = 0.0_wp
         !! Background velocity floor (m/s) in the quadratic speed.
         !! Zero (default) ⇒ the layer-only quadratic branch is the exact
         !! algebraic mirror of the bottom drag's.
      real(wp) :: tbl_thick_min = 0.0_wp
         !! Minimum effective TBL thickness (m) in the `stress/h_tbl`
         !! denominator.  Zero (default) falls back to the kernel's
         !! `h_min` (1e-3 m), matching the bottom drag.
      logical :: implicit = .false.
         !! Backward-Euler top drag inside the drag kernel:
         !! `u^{n+1} = u/(1 + dt*lambda)`, unconditionally stable for any
         !! top-layer thickness.  Default `.false.` = explicit forward
         !! Euler (bit-identical to the pre-knob path, but conditionally
         !! unstable when `lambda*dt > 1`).  Mutually exclusive with
         !! `[ocean.vdiff] implicit_top_drag`.
   end type ocean_tdrag_config_t

   type :: ocean_hdiff_config_t
      !! `[ocean.hdiff]` — along-coordinate tracer Laplacian
      !! (`rdb_ocean_hdiff_tracer`).  Diffusion along the MODEL
      !! coordinate, not neutral surfaces (that is `[ocean.redi]`,
      !! a separate already-reachable capability).
      real(wp) :: kappa_h = 0.0_wp
         !! Constant horizontal tracer diffusivity (m^2/s).  Zero
         !! (default) is a no-op — the kernel short-circuits without
         !! touching c, so this knob is bit-identical when unset.
         !! Stability bound (explicit forward-Euler), checked at
         !! configure using the coarsest `dx`/`dy` (Cartesian metres):
         !!   kappa_h * dt_therm * (1/dx^2 + 1/dy^2) <= 0.5
   end type ocean_hdiff_config_t
   type :: ocean_hvisc_config_t
      character(len=16) :: lateral_closure = "none"
         !! Lateral-mixing closure tag.  "none" (default) keeps the scalar
         !! `nu_h`.  "leith" = Leith vorticity-gradient scaling;
         !! "smagorinsky"/"smag" = Smagorinsky strain-rate scaling.  Either
         !! gives a per-face viscosity floored at `ah_bg`, capped at `ah_max`.
      real(wp) :: c_smag = 0.15_wp
         !! Dimensionless Smagorinsky coefficient.  Default 0.15 (range 0.1–0.2).
      real(wp) :: c_leith = 1.0_wp
         !! Dimensionless Leith coefficient.  Typical range 1.0–2.0.
      real(wp) :: kh_vel_scale = 0.0_wp
         !! Velocity scale (m/s) for the grid-resolution viscosity floor
         !! `nu_min = kh_vel_scale · dx`.  Typical 3e-3 m/s.
      real(wp) :: ah_bg = -1.0_wp
         !! Background harmonic viscosity (m²/s) for the lateral closure.
         !! Negative (default) = derive from nu_h and kh_vel_scale.
      real(wp) :: ah_max = 1.0e4_wp
         !! Hard cap on the per-face harmonic viscosity (m²/s).
      real(wp) :: kh_vel_scale_live = 0.0_wp
         !! Live velocity-scale viscosity coefficient (m/s).  When positive,
         !! a state-dependent `A_vel = kh_vel_scale_live·dx·|u|` is
         !! max-combined into the per-face harmonic viscosity every step.
         !! Default 0 ⇒ off, bit-identical.
      real(wp) :: kh_sin_lat = 0.0_wp
         !! Latitude-dependent Laplacian viscosity floor amplitude (m²/s):
         !! the background Laplacian becomes
         !! `max(existing, kh_sin_lat·|sin φ|^kh_pwr_of_sine)` (MOM6
         !! `KH_SIN_LAT`).  φ is the face-centre latitude (mean of the two
         !! `geolatBu` corners of the face).  It is a FLOOR under the dynamic
         !! closures (max-combined into the per-face `ah_face_*`, like
         !! `kh_vel_scale_live`).  Default 0 ⇒ off, bit-identical.  Fails
         !! loud on a `cartesian` grid (`geolat ≡ 0`).
      real(wp) :: kh_pwr_of_sine = 4.0_wp
         !! Exponent of `|sin φ|` in the `kh_sin_lat` floor (MOM6
         !! `KH_PWR_OF_SINE`).  Inert while `kh_sin_lat = 0`.
      logical :: bound_thin_layer = .false.
         !! Stress-tensor path only (fails loud without `stress_tensor`):
         !! thin-layer treatment of the stress form.  The Laplacian CFL bound
         !! is scaled by `r = min(1, h_min/(h+eps))` at T and Bu (`h_min` the
         !! smallest surrounding face thickness), the corner thickness is the
         !! harmonic-type mean that vanishes with any one face thickness, and
         !! the face thicknesses are masked by the T wet mask (Griffies &
         !! Hallberg 2000).  Required for stress-form viscosity on z* columns
         !! with vanished layers.  Default `.false.` ⇒ bit-identical.
      logical :: biharm_stress = .false.
         !! Stress-tensor path only; fails loud without `stress_tensor`, with `no_slip`, with
         !! `lateral_closure='leith_biharm'`, with no biharmonic coefficient, or with `nghost < 4`
         !! (the strain -> Laplacian -> strain -> divergence chain is four cells deep). Folds the
         !! biharmonic into the stress tensor (Griffies & Hallberg 2000): `sigma_xx = h_T(Kh e -
         !! Ah e2)`, `sigma_xy = h_q wet_q (Kh s - Ah s2)`, thickness-weighted, coast-masked and
         !! momentum-conserving. `Ah` is bounded jointly with the Laplacian, which takes its
         !! stability budget first. Smagorinsky terms need `smag_ah`. Default `.false.`.
      logical :: kh_bg_at_points = .false.
         !! Stress-tensor path only (fails loud without `stress_tensor`):
         !! build the static Laplacian floor AT the T centres and AT the Bu
         !! corners, `max(nu_h, kh_vel_scale·Δ, kh_sin_lat·|sin φ|^p)` with
         !! the local latitude and the local `Δ = sqrt(2dx²dy²/(dx²+dy²))`,
         !! and `max`-combine it into the T/corner coefficient seed.  This
         !! replaces the face-mean-then-max of the face floors (the
         !! `|sin φ|^p` floor is convex, so the two differ).  Default off
         !! ⇒ bit-identical.
      real(wp) :: ah_vel_scale = 0.0_wp
         !! Biharmonic velocity-scale floor (m/s): the background that the
         !! Smagorinsky biharmonic is `max`ed against becomes
         !! `max(nu_4_bg, nu_4, ah_vel_scale·(Δ²)^(3/2))`, `Δ²` the harmonic mean
         !! of the squared T-cell spacings (MOM6 `AH_VEL_SCALE`).  Requires
         !! `smag_ah`.  Default 0 ⇒ off, bit-identical.
      logical :: bound_coriolis_biharm = .false.
         !! Coriolis bound on the Smagorinsky biharmonic (MOM6
         !! `BOUND_CORIOLIS_BIHARM`): `A = |S|·(C_b·Δ⁴ + Δ⁶·f_max·|S|/(5V²))`
         !! with `V = bound_coriolis_vel` and `f_max` the largest `|f|` of the
         !! T cell's four corners.  Requires `smag_ah`.  Default off.
      real(wp) :: bound_coriolis_vel = 6.0_wp
         !! Velocity scale `V` (m/s, > 0) of the `bound_coriolis_biharm`
         !! term (MOM6 `BOUND_CORIOLIS_VEL`, whose default is `MAXVEL`).
      real(wp) :: kh_aniso = 0.0_wp
         !! Anisotropic Laplacian viscosity magnitude (m²/s; Smith &
         !! McWilliams 2003).  When positive AND `stress_tensor = .true.`,
         !! adds direction-tensor terms aligned with `aniso_dir`.  Default 0
         !! ⇒ isotropic, bit-identical.  Stress-tensor path only.
      integer :: aniso_mode = 0
         !! Anisotropy-direction mode.  Only mode 0 (grid-relative
         !! `(n1,n2) = aniso_dir`) is implemented; other values rejected at
         !! configure (no silent fall-back).
      real(wp) :: aniso_dir(2) = [1.0_wp, 0.0_wp]
         !! Anisotropy direction vector `(n1,n2)` in grid i,j components.
         !! Default `(1,0)` = grid-i.  Normalised internally.
      logical :: smag_ah = .false.
         !! Smagorinsky biharmonic.  When `.true.` the biharmonic viscosity
         !! becomes flow-aware `nu4_face = C_b · L⁴ · |D|`, clamped to
         !! `[max(nu_4_bg, nu_4), nu_4_max]`.
      real(wp) :: smag_bi_const = 0.06_wp
         !! Nondimensional biharmonic Smagorinsky constant.  Typical 0.015–0.06.
      real(wp) :: c_leith_bi = 0.0_wp
         !! Nondimensional biharmonic Leith constant.  Drives
         !! `lateral_closure="leith_biharm"` (per-face
         !! `nu4_face = C_lb · grid_sp⁶ · inv_PI6 · |∇²ζ|`, clamped to
         !! `[max(nu_4_bg, nu_4), nu_4_max]`).  Default 0.0 = no-op (startup warning if
         !! `leith_biharm` selected at 0.0).
      real(wp) :: nu_4_bg = 0.0_wp
         !! Background biharmonic viscosity floor (m⁴/s) for the flow-aware path.
         !! The floor used is `max(nu_4_bg, nu_4)`.
      real(wp) :: nu_4_max = 1.0e12_wp
         !! Static hard cap on per-face biharmonic viscosity (m⁴/s).  The
         !! forward-Euler biharmonic-CFL bound is enforced automatically per
         !! cell (scaled by `bound_coef`), so this is just an extra ceiling.
      real(wp) :: nu_h = 0.0_wp
         !! Constant horizontal eddy viscosity for momentum (m²/s).  Default
         !! 0 = bit-identical; wind-driven runs need this set.
      real(wp) :: nu_4 = 0.0_wp
         !! Constant biharmonic eddy viscosity for momentum (m⁴/s).  Default 0.
         !! Under `smag_ah` or `leith_biharm` it is a floor on the flow-aware
         !! value, and `nu_4_max` caps it.
      logical :: no_slip = .false.
         !! Lateral coast BC (static land mask).  `.false.` (default) =
         !! FREE-SLIP (corner vorticity/shear strain multiplied by `wet_q`);
         !! `.true.` = NO-SLIP (factor `2 - wet_q`).  All-wet ⇒ bit-identical.
      logical :: stress_tensor = .false.
         !! Horizontal-viscosity operator.  `.false.` (default) =
         !! velocity-Laplacian `A·∇²u` with global caps, bit-identical.
         !! `.true.` = thickness-weighted stress-divergence form
         !! (momentum-conserving) with per-cell CFL limiter and coast
         !! masking; reduces to the Laplacian on uniform-grid/h/all-wet.
      real(wp) :: bound_coef = 0.8_wp
         !! CFL safety coefficient for the per-cell viscosity limiters
         !! (harmonic when `stress_tensor`, biharmonic always when `nu_4 > 0`
         !! or Smag_AH).  Default 0.8; must be ≤ 1.
      logical :: bound_kh = .false.
         !! MOM6 `BOUND_KH` analogue for the velocity-Laplacian paths: per-face clamp of the
         !! harmonic viscosity to `bound_coef*0.125/(dt*(1/dx^2 + 1/dy^2))` (~1/4 of the
         !! forward-Euler stability limit). Stops an over-large `nu_h` from anti-damping a
         !! grid-scale rim-trapped barotropic mode. Recommended `.true.` when
         !! `nu*dt*(1/dx^2 + 1/dy^2) >~ 0.1`. Default `.false.`.
      logical :: resoln_scaled_visc = .false.
         !! Resolution-scaled Laplacian viscosity (Hallberg 2013).  When
         !! `.true.` the dynamic Laplacian viscosity is multiplied by the
         !! VarMix resolution function `Res_fn ∈ [0,1]` before the `ah_max`
         !! clamp (biharmonic `nu_4` never scaled).  Requires
         !! `[ocean.varmix] enable=true`.  Default `.false.` ⇒ bit-identical.
   end type ocean_hvisc_config_t
   type :: ocean_vmix_config_t
      logical :: use_closure = .true.
         !! Master switch for the vmix (vertical-mixing) module.  When
         !! `.true.` (default), the chosen interior closure (PP81)
         !! populates `vmix%kv` / `vmix%kt` from the local Richardson
         !! number and vdiff reads them.  When `.false.`, vdiff uses
         !! its scalar `K_v_*` defaults and vmix kernels never run.
      character(len=8) :: interior_closure = "pp81"
         !! Interior mixing closure under `use_closure`: `"pp81"` (default;
         !! Pacanowski & Philander 1981 Richardson-number closure,
         !! bit-identical) or `"none"` (no shear-driven interior closure --
         !! the interior `kv`/`kt` are the background floor (scalar, Henyey
         !! et al. 1986 / Harrison & Hallberg 2008 latitude factor, or
         !! Bryan-Lewis) plus whatever ePBL, kappa-shear, tides, convection
         !! and double diffusion contribute).  `"none"` is how an
         !! ACCESS-OM3-like run (`USE_PP81 = False`) avoids double-counting
         !! shear mixing.  Requires `use_closure`.  `large94`/`cvmix` are
         !! reserved and fail loud.
      logical :: use_kpp = .true.
         !! KPP surface-boundary-layer overlay.  Requires `use_closure`.
         !! Adds the cubic-profile kv overlay plus non-local γ_T/γ_S transport.
      logical :: direct_stress = .false.
         !! When `.true.` the wind stress is distributed across the top
         !! `hmix_stress` metres rather than the surface-most layer.
      real(wp) :: hmix_stress = 20.0_wp
         !! Thickness (m) of the surface slab for `direct_stress`.  Default 20 m.
      real(wp) :: kv_ml_invz2 = 0.0_wp
         !! Extra near-surface vertical viscosity (m²/s) with a `1/(z·hmix)²`
         !! profile in the top `hmix_fixed` metres.  Zero (default) = no change.
      real(wp) :: hmix_fixed = 20.0_wp
         !! Mixed-layer thickness (m) for the `kv_ml_invz2` profile.  Default 20 m.
      logical :: harmonic_visc = .false.
         !! When `.true.` vdiff uses the harmonic mean of adjacent layer
         !! thicknesses in the face-thickness denominator.  Default `.false.`
         !! = arithmetic mean.
      integer :: dt_therm_ratio = 1
         !! Thermodynamic + tracer-advection step runs at `ratio · dt_dynamic`.
         !! Default 1.
      logical :: diabatic_first = .true.
         !! Ordering of the thermo interval when `dt_therm_ratio > 1`.
         !! `.true.` (default, bit-identical to the pre-existing behaviour):
         !! the thermo-cadence work leads the interval (outer steps
         !! `1, N+1, ...`) and, with `dt_tracer_advect_ratio > 1`, the ALE
         !! remap closes it.  `.false.` (ACCESS-OM3 `DIABATIC_FIRST = False`):
         !! the interval is dynamics, then tracer advection, then the thermo
         !! step and the ALE remap together at the END of the interval (outer
         !! steps `N, 2N, ...`); the GM/VarMix/MEKE refresh keeps leading the
         !! interval (`THICKNESSDIFFUSE_FIRST`).  No effect at
         !! `dt_therm_ratio = 1`.
      integer :: dt_tracer_advect_ratio = 1
         !! Horizontal tracer advection runs every `ratio · dt_dynamic` via
         !! accumulated mass fluxes drained in one windowed advect.  1
         !! (default) ⇒ every step, bit-identical.  `dt_therm_ratio` must be
         !! an integer multiple of this (configure-time check).  Multi-rank
         !! safe (drain fields halo-exchanged, pass count is a global max,
         !! tripolar fold through the px-aware fold dispatch).
      real(wp) :: kv_max = huge(1.0_wp)
         !! Ceiling on momentum viscosity kv (m^2/s).  Default `huge` = no clip.
      real(wp) :: kd_max = huge(1.0_wp)
         !! Ceiling on tracer diffusivity kt/ks (m^2/s).  Default `huge` = no clip.
      integer :: kd_smooth_iterations = 0
         !! 1-2-1 horizontal smoothing passes on kv/kt at interfaces.  Default 0 = off.
      logical :: vmix_guard = .false.
         !! Debug-gated negative/NaN diffusivity guard.  Default off.
      logical :: bkgnd_profile = .false.
         !! Enable the Bryan & Lewis (1979) depth-varying background
         !! diffusivity instead of the constant interior background.
         !! Default off (bit-identical).
      real(wp) :: bkgnd_kd_sfc = 1.0e-5_wp
         !! Surface-asymptote background tracer diffusivity (m^2/s).
      real(wp) :: bkgnd_kd_deep = 1.3e-4_wp
         !! Deep-asymptote background tracer diffusivity (m^2/s).
      real(wp) :: bkgnd_z0 = 2500.0_wp
         !! Bryan-Lewis transition-centre depth (m, positive down).
      real(wp) :: bkgnd_delta = 222.0_wp
         !! Bryan-Lewis transition half-width (m).
      real(wp) :: bkgnd_prandtl = -1.0_wp
         !! Background Prandtl number (MOM6 `PRANDTL_BKGND`).  Default -1 =
         !! off (independent `kv_bg` floor, bit-identical).  `> 0`: the
         !! interior momentum floor is `bkgnd_prandtl * kt_background +
         !! kv_bg` with `kt_background` the tracer background in use
         !! (scalar `kt_bg`, or the Henyey `max(bkgnd_kd_min, kt_bg*L(phi))`).
         !! ACCESS-OM3 equivalent: `bkgnd_prandtl = 1`, `pp81_nu_bg = 0`.
         !! Under `bkgnd_profile` the floor is `bkgnd_prandtl * kd_bg` and an
         !! unset value resolves to 1 (historical behaviour).
      logical :: bkgnd_henyey = .false.
         !! Henyey, Wright & Flatte (1986) JGR 91:8487 latitude-dependent
         !! internal-wave factor (constant-`N0` simplification of Harrison &
         !! Hallberg 2008, JPO 38:1894), scaling the SCALAR background tracer
         !! diffusivities `kt_bg`/`ks_bg` and floored at `bkgnd_kd_min`.
         !! MUTUALLY EXCLUSIVE with `bkgnd_profile` (Bryan-Lewis) and
         !! requires a non-cartesian `grid_config` — both fail-loud at
         !! configure.  Default off ⇒ bit-identical.
      real(wp) :: bkgnd_kd_min = -1.0_wp
         !! Minimum background tracer diffusivity (m^2/s) under the Henyey
         !! scaling — `max(Kd_min, Kd*L(phi))`.  Negative = unset ⇒ resolved
         !! to 0.01*kt_bg (the reference `KD_MIN` default).
      real(wp) :: bkgnd_henyey_n0_2omega = 20.0_wp
         !! Ratio of the assumed reference buoyancy frequency N0 to twice
         !! the planetary rotation rate (nondim).
      real(wp) :: bkgnd_henyey_max_lat = 95.0_wp
         !! Latitude (degN) poleward of which the Henyey factor is reset to
         !! its minimum floor; compared against |latitude| so both
         !! hemispheres clamp.  > 90 so inert for any real latitude out of
         !! the box.
      integer :: drain_tracer_batch = 8
         !! Batched ppm_h3 window drain: tracers per flux/update launch (the per-pass face-flux
         !! buffers hold this many).  Bitwise identical for any value; memory grows with it.
      character(len=8) :: tracer_advection_scheme = "ppm"
         !! Horizontal tracer-advection scheme: `"ppm"` (default, van Leer
         !! slope edges, bit-identical) or `"ppm_h3"` (Huynh 1997 3rd-order
         !! edges + Colella & Woodward 1984 limiter + swept-volume flux; OM3
         !! `TRACER_ADVECTION_SCHEME = PPM:H3`).  Applies to the every-step
         !! path and, with `dt_tracer_advect_ratio > 1`, replaces the
         !! windowed-drain face reconstruction (per-pass volumes); then
         !! `tracer_recon` must stay `"ppm"` (fail-loud otherwise).
      character(len=8) :: tracer_recon = "ppm"
         !! Face-reconstruction scheme for the WINDOWED horizontal
         !! tracer-advection drain (`dt_tracer_advect_ratio > 1` path):
         !! ppm (default, CW-PPM, bit-identical) | weno5 | weno7 | weno9
         !! (WENO-Z swept-average, rung-adaptive; reuses the coastal
         !! reconstruction ladder).  Per-rung nghost minimum (weno5→3,
         !! weno7→4, weno9→5) is fail-loud at configure.  This is the
         !! SEPARATE ocean knob — independent of the coastal `tracer_recon`.

      ! ---- PP81 interior closure + KPP BL-depth constants ----
      ! Each default equals the current `ocean_vmix_t` field default
      ! (rdb_ocean_vmix.F90) so an nml that never mentions these keys is
      ! bit-identical.  `kpp_*` names (not bare `ri_crit`/`cs_nonlocal`/
      ! `c_vt2`) avoid a collision with `[ocean.kappa_shear] ri_crit` (a
      ! DIFFERENT physical quantity, the JHL08 critical Ri).  These route
      ! to the OCEAN vmix slot — do not confuse with the similarly-named
      ! `[nonhydrostatic] kpp_*` keys, which are the live COASTAL path.
      real(wp) :: pp81_nu0 = 1.0e-2_wp
         !! PP81 Richardson-dependent viscosity scale (m^2/s).
      real(wp) :: pp81_nu_bg = 1.0e-4_wp
         !! PP81 background viscosity (m^2/s).  Also seeds `vmix%kv_bg`
         !! (the assembly floor) — see `vmix_seed_backgrounds` -- and so
         !! is the additive `kv_bg` term of the `bkgnd_prandtl` floor even
         !! when `interior_closure = "none"` (set 0 for OM3's `KV = 0`).
      real(wp) :: pp81_kappa_bg = 1.0e-5_wp
         !! PP81 background diffusivity (m^2/s).  Also seeds
         !! `vmix%kt_bg`/`vmix%ks_bg`.
      real(wp) :: pp81_alpha = 5.0_wp
         !! PP81 Richardson-number scaling coefficient (paper value 5;
         !! implementations vary 4-10).
      real(wp) :: shear2_floor = 1.0e-10_wp
         !! Floor on |du/dz|^2 + |dv/dz|^2 in the PP81 Ri denominator (1/s^2).
      real(wp) :: kpp_ri_crit = 0.3_wp
         !! Critical bulk Richardson number for the KPP BL-depth sweep
         !! (LMD94 §3; MOM6 KPP_BULK_RI default 0.3).
      real(wp) :: kpp_cs_nonlocal = 6.3_wp
         !! KPP non-local (counter-gradient) transport coefficient C_s
         !! (LMD94 eq 20, limit value).
      real(wp) :: kpp_c_vt2 = 1.8_wp
         !! KPP unresolved-turbulence coefficient for the V_t^2 term in
         !! the bulk-Ri denominator (LMD94 eq 23).  0 disables V_t^2.

      ! ---- Source of the thermal-expansion / haline-contraction pair ----
      character(len=8) :: buoyancy_coeffs = "constant"
         !! Source of alpha (thermal expansion) and beta (haline contraction) for the vmix closures
         !! (parsed by `parse_buoyancy_coeffs`, `rdb_ocean_vmix.F90`; keep `allowed=` and its
         !! `case` arms in lockstep). `"constant"` (default): scalar `[ocean.ic] alpha_T`/`beta_S`,
         !! whatever the EOS. `"eos"`: per column and interface from the active EOS
         !! (`alpha = -d rho/dT`, `beta = +d rho/dS`). The two are identical under `eos = "linear"`,
         !! so the knob bites only for a nonlinear EOS. Routes the KPP `B_0` surface buoyancy flux
         !! and the double-diffusion density ratio. Under ice-shelf cavity melt with a nonlinear
         !! EOS, `"constant"` mis-sizes the melt buoyancy flux, and `validate_config` WARNS.
   end type ocean_vmix_config_t
   type :: ocean_vdiff_config_t
      !! Backward-Euler vertical-friction solver knobs (`[ocean.vdiff]`).
      !! The implicit folds default `.false.` (explicit wind-stress apply);
      !! MOM6's face treatment (`hvel_mom6` + `bbl_glue`) defaults ON.
      logical :: implicit_stress = .false.
         !! Fold the surface wind stress into the vdiff surface (k=nz) RHS
         !! row (Neumann top-BC) instead of the explicit pre-solve add.
      logical :: accel_visc_rem = .false.
         !! Retired; `.true.` is refused because MOM6 applies the
         !! barotropic acceleration uniformly, without viscous-remnant
         !! weighting. Use `[ocean.bt] renorm_visc_rem` or
         !! `rescale_strong_drag` for the supported remnant-weighted
         !! corrections.
      logical :: implicit_drag = .false.
         !! Fold the bottom drag into the vdiff bed-row diagonal (stress
         !! bottom-BC; the row is the face's first LIVE layer `k_bot_u/v`,
         !! `k = 1` off `z_fixed`) instead of the explicit pre-solve add.  Mutually
         !! exclusive with `[ocean.bdrag] implicit` (split-apply) and,
         !! without `bbl_glue`, incompatible with HBBL-distributed drag
         !! (`hbbl > 0`); both fail loud at configure.  Under `bbl_glue`
         !! the glue's piston replaces the fold.
      logical :: hvel_mom6 = .true.
         !! MOM6 momentum face thickness `hvel` for the vertical-friction
         !! solve (`vertvisc_coef`), with MOM6's arithmetic `h_shear` and
         !! the height-above-bed stack the BBL glue reads; the branch is
         !! `hvel_harmonic`.  DEFAULT ON (2026-10, with `bbl_glue`: MOM6's
         !! face treatment everywhere).  `.false.` ⇒ the historical
         !! arithmetic `h_u` / `face_thick` pair.
      real(wp) :: hbbl_visc = 10.0_wp
         !! MOM6 `HBBL` (m) for the `hvel_mom6` botfn blend without the
         !! BBL glue (under the glue each face's `bbl_thick` normalises the
         !! height above the bed), and the glue's HBBL when
         !! `[ocean.bdrag] hbbl = 0`.
      logical :: implicit_top_drag = .false.
         !! Fold the ICE-SHELF TOP drag into the vdiff `k = nz` diagonal (the `[ocean.tdrag]`
         !! mirror of `implicit_drag`) instead of the explicit pre-solve add. On a face the ice
         !! covers, the wind-stress RHS is masked off (no atmosphere under a shelf); that mask is
         !! kept deliberately as belt and braces, so the fold stays correct standalone. Requires
         !! `[ocean.tdrag] enable`. Mutually exclusive with `[ocean.tdrag] implicit` (both would
         !! damp the top layer) and with `htbl > 0` (one `k = nz` rate cannot represent a
         !! distributed band). All fail loud at configure. Default `.false.`.
      logical :: hvel_harmonic = .false.
         !! Which MOM6 face-thickness branch `hvel_mom6` builds (MOM6
         !! `HARMONIC_VISC`).  `.false.` (MOM6's default): arithmetic face
         !! thickness, blended to harmonic near the bed for thin -> thick
         !! flow, height above the bed `max(zh, z_clear)` — every face layer
         !! below the shallower bed of a step sits inside the BBL.  `.true.`:
         !! the harmonic branch (harmonic thickness, upwind-arithmetic blend
         !! gated by `hvel_upwind`) — the historical `hvel_mom6`.
      logical :: bbl_glue = .true.
         !! MOM6 `BOTTOMDRAGLAW`: the bottom drag lives in the vertical viscosity. Default `.true.`;
         !! `.false.` restores the explicit / folded bed drag. MOM6's `set_viscous_BBL` gives
         !! `kv_bbl = sqrt(CDRAG)*u_star*bbl_thick` per face once per outer step; the momentum
         !! solve raises interface viscosity by `(kv_bbl - KV)*botfn` near the bed and sets the bed
         !! row to the piston `kv_bbl/min(hvel_1/2, bbl_thick)`. Drag law and parameters come from
         !! `[ocean.bdrag]` (`form`, `cd` or `r`, `hbbl`, `bg_vel`, `bbl_thick_min`); inert with no
         !! drag configured. Requires `hvel_mom6` (fail-loud at configure).
      real(wp) :: bbl_piston = 3.0e-4_wp
         !! Historical constant BBL piston velocity (m/s), `kv_bbl =
         !! bbl_piston·hbbl_visc`: read only by a hand-built vdiff slot
         !! without the per-face BBL (unit tests).  A configured run's glue
         !! takes its drag from `[ocean.bdrag]`.
      logical :: hvel_upwind = .true.
         !! Near-bed upwind (arithmetic-donor) blend in the `hvel_mom6`
         !! face-thickness build.  Default `.true.` = MOM6 parity /
         !! bit-identical hvel_mom6 behaviour.  `.false.` = pure harmonic
         !! hvel — the blend's u-sign test flip-flops on roundoff
         !! velocities at (near-)rest and collapses the BBL glue at
         !! whichever faces flip (PGF_BUG.md §9.8).
   end type ocean_vdiff_config_t
   type :: ocean_epbl_config_t
      !! Energetics-based planetary boundary layer (`[ocean.epbl]`).
      !! All defaults preserve bit-identity: `enable = .false.` keeps
      !! the existing PP81 + KPP path untouched.  Knob table + MOM6
      !! name mapping: `docs/generated_nml_knobs.md`.
      logical :: enable = .false.
         !! Master switch.  Requires `vmix%use_closure`; replaces the
         !! KPP overlay (configure logs the override).
      character(len=16) :: mstar_scheme = "om4"
         !! "constant" / "om4" / "rh18" (MOM6 EPBL_MSTAR_SCHEME).
      real(wp) :: mstar = 1.2_wp
         !! Constant-scheme mstar (MOM6 MSTAR).
      real(wp) :: mstar_cap = -1.0_wp
         !! Cap for OM4/RH18; off when < 0 (MOM6 MSTAR_CAP).
      real(wp) :: mstar_coef1 = 0.3_wp
         !! OM4 stabilizing coefficient (MOM6 MSTAR2_COEF1).
      real(wp) :: c_ek = 0.085_wp
         !! OM4 Ekman coefficient (MOM6 MSTAR2_COEF2).
      real(wp) :: mstar_conv_adj = 0.0_wp
         !! Convective mstar reduction in [0,1] (MOM6 MSTAR_CONV_ADJ).
      real(wp) :: rh18_cn1 = 0.275_wp
      real(wp) :: rh18_cn2 = 8.0_wp
      real(wp) :: rh18_cn3 = -5.0_wp
      real(wp) :: rh18_cs1 = 0.2_wp
      real(wp) :: rh18_cs2 = 0.4_wp
         !! RH18 mstar fits (MOM6 RH18_MSTAR_CN1..CS2).
      real(wp) :: nstar = 0.2_wp
         !! Convective PE -> TKE efficiency (MOM6 NSTAR).
      real(wp) :: rivermix_depth = 0.0_wp
         !! River-mixing depth (m; MOM6 RIVERMIX_DEPTH with DO_RIVERMIX).  0 = off.
         !! > 0 adds the PE of mixing the runoff over this depth to the EPBL surface
         !! forcing energy; requires `enable`.
      real(wp) :: tke_decay = 2.5_wp
         !! Ekman-depth / TKE-decay-scale ratio (MOM6 TKE_DECAY).
      real(wp) :: wstar_ustar_coef = 1.0_wp
         !! Convective weight in the velocity scale (MOM6 WSTAR_USTAR_COEF).
      character(len=16) :: vel_scale_scheme = "cube_root"
         !! "cube_root" / "rh18" (MOM6 EPBL_VEL_SCALE_SCHEME).
      real(wp) :: vstar_scale_fac = 1.0_wp
         !! Overall vstar multiplier (MOM6 EPBL_VEL_SCALE_FACTOR).
      real(wp) :: vstar_surf_fac = 1.2_wp
         !! RH18 mechanical surface vstar factor (MOM6 VSTAR_SURF_FAC).
      real(wp) :: von_karman = 0.41_wp
         !! kappa in Kd = vstar*kappa*mixlen (MOM6 VON_KARMAN_CONST).
      real(wp) :: ekman_scale_coef = 1.0_wp
         !! Rotational mixing-length rolloff (MOM6 EKMAN_SCALE_COEF).
      real(wp) :: min_mix_len = 0.0_wp
         !! Mixing-length floor, m (MOM6 EPBL_MIN_MIX_LEN).
      real(wp) :: mixlen_exponent = 2.0_wp
         !! Shape-function exponent (MOM6 MIX_LEN_EXPONENT).
      real(wp) :: translay_scale = 0.1_wp
         !! Transition-layer shape floor, must be in [0,1) when
         !! iterating (MOM6 EPBL_TRANSITION_SCALE).
      logical :: mld_iteration = .true.
         !! Self-consistent MLD root-find (MOM6 USE_MLD_ITERATION).
      real(wp) :: mld_tol = 1.0_wp
         !! MLD convergence tolerance, m (MOM6 EPBL_MLD_TOLERANCE).
      integer :: mld_max_its = 20
         !! Max MLD iterations (MOM6 EPBL_MLD_MAX_ITS).
      logical :: mld_bisection = .false.
         !! Bisection instead of false position (MOM6 EPBL_MLD_BISECTION).
      logical :: mld_use_prev_guess = .false.
         !! Seed from the previous step's MLD (MOM6 MLD_ITERATION_GUESS).
      real(wp) :: omega = 7.2921e-5_wp
         !! Earth rotation rate, 1/s (MOM6 OMEGA).
      real(wp) :: omega_frac = 0.0_wp
         !! Blend |f| with 2*Omega (MOM6 ML_OMEGA_FRAC).
      real(wp) :: prandtl = 1.0_wp
         !! Kv = prandtl*Kd into the momentum solve (MOM6 EPBL_PRANDTL).
      character(len=10) :: combine = "add"
         !! "add" / "max" vs the interior closure's kv/kt
         !! (MOM6 EPBL_IS_ADDITIVE), or "max_shear": kappa-shear is merged
         !! first and ePBL adds only what exceeds it, i.e.
         !! bg + max(ePBL, kappa-shear) + others (ACCESS-OM3,
         !! EPBL_IS_ADDITIVE=False).  Identical to "add" when kappa-shear
         !! is off; refused with use_kpp.
      logical :: tke_diags = .false.
         !! Compute the per-column TKE budget diagnostic terms.
      logical :: use_lt = .false.
         !! Langmuir-turbulence enhancement (LF17 wind-only path,
         !! no wave model needed).  MOM6 EPBL_LT / USE_LA_LI2016.
      character(len=16) :: lt_scheme = "rescale"
         !! "rescale" (multiplicative) / "additive"
         !! (MOM6 EPBL_LANGMUIR_SCHEME).
      real(wp) :: lt_enhance_coef = 0.447_wp
         !! Enhancement coefficient (MOM6 LT_ENHANCE_COEF).
      real(wp) :: lt_enhance_exp = -1.33_wp
         !! Langmuir-number exponent (MOM6 LT_ENHANCE_EXP).
      real(wp) :: lt_max_enhance = 5.0_wp
         !! Cap on the multiplicative enhancement.
      real(wp) :: la_frac_hbl = 0.04_wp
         !! Stokes SL-average depth fraction (MOM6 LA_DEPTH_RATIO).
      real(wp) :: lt_lac1 = -0.87_wp
      real(wp) :: lt_lac2 = 0.0_wp
      real(wp) :: lt_lac3 = 0.0_wp
      real(wp) :: lt_lac4 = 0.95_wp
      real(wp) :: lt_lac5 = 0.95_wp
         !! Stability-modified La coefficients (MOM6 LT_MOD_LAC1..5);
         !! set all to 0 for the unmodified La.
   end type ocean_epbl_config_t
   type :: ocean_wave_speed_config_t
      !! `[ocean.wavespeed]`: first-baroclinic wave speed + deformation
      !! radius.  Diagnostic, default off — feeds GM/Redi/MEKE resolution scaling.
      logical :: enable = .false.
         !! Master switch.  Default off — bit-identity preserved.
      real(wp) :: mono_n2 = -1.0_wp
         !! N^2-monotonising depth.  `< 0` = off.  NOT IMPLEMENTED:
         !! `validate_config` refuses `>= 0` together with `use_ebt`.
      logical :: use_ebt = .false.
         !! Also compute the equivalent-barotropic speed `cg1_ebt` and
         !! vertical structure `ebt_struct` (`cg1` stays first-baroclinic).
         !! GM consumes the structure with `[ocean.gm] use_ebt_struct`.
      integer :: n_wavespeed = 1
         !! Recompute cadence (every N steps); slow diagnostic.
   end type ocean_wave_speed_config_t

   type :: ocean_foxkemper_config_t
      !! `[ocean.foxkemper]`: Fox-Kemper mixed-layer-eddy restratification.
      !! Default off ⇒ bit-identical.  Reads `epbl%mld`.
      logical :: enable = .false.
         !! Master switch (off => bit-identity).
      real(wp) :: ce = 0.0625_wp
         !! FK08 coefficient Ce (0.06-0.08).
      real(wp) :: f_floor = 1.0e-5_wp
         !! |f| regularisation floor (1/s).
      real(wp) :: mld_decay_time = 0.0_wp
         !! Running-mean MLD filter time-scale (s) used when the MLD is
         !! retreating.  0 (default) => filter off => instantaneous EPBL MLD
         !! (bit-identical).  Positive damps step-to-step MLD swings.
      real(wp) :: tail_dh = 0.0_wp
         !! mu cubic-tail extension (smoother); default 0 = exact mu.
      logical :: use_mom_mixrate = .false.
         !! FK11 momentum-mixrate timescale vs bare Ce/|f|.  Default off.
      logical :: resolution_taper = .false.
         !! B2 res_fn double-counting hook (hard error if on without B2).
      logical :: use_bodner = .false.
         !! Bodner et al. (2023) frontogenesis-arrest MLE variant: replaces
         !! the `Ce/|f|` timescale with `Cr·Δs·|f|·h/w'u'`, the frontal-arrest
         !! length set by boundary-layer turbulence.  Overrides `ce`/
         !! `use_mom_mixrate`.  Default off ⇒ classic Fox-Kemper.
      real(wp) :: cr = 0.0_wp
         !! Bodner (2023) efficiency coefficient `Cr` (nondim).  Default 0
         !! (MOM6 default) ⇒ no Bodner transport until set (~0.02-0.08).
      real(wp) :: bodner_mstar = 0.5_wp
         !! Bodner mechanical (u*) weight in w'u' = (mstar·u*³+nstar·w*³)^{2/3}.
      real(wp) :: bodner_nstar = 0.066_wp
         !! Bodner convective (w*) weight in the same w'u' estimate.
      real(wp) :: min_wstar2 = 1.0e-24_wp
         !! Floor on w'u' (m²/s²) — pure 1/0 armour when u* and the surface
         !! buoyancy flux both vanish.
   end type ocean_foxkemper_config_t

   type :: ocean_kappa_shear_config_t
      !! `[ocean.kappa_shear]`: shear-driven interior turbulence (Jackson,
      !! Hallberg & Legg 2008).  Coexists with KPP/EPBL/PP81 — kappa is ADDED
      !! to the interior diffusivities.  Default off ⇒ bit-identical.
      logical :: enable = .false.
         !! Master switch.  Requires `vmix%use_closure` + thermodynamics
         !! (validated at configure).
      real(wp) :: ri_crit = 0.25_wp
         !! Critical Richardson number (JHL08 Ri_c).
      real(wp) :: shearmix_rate = 0.089_wp
         !! Shear-source-rate coefficient (JHL08).
      real(wp) :: fri_curvature = -0.97_wp
         !! Ri-function curvature in the shear source (JHL08).
      real(wp) :: c_n = 0.24_wp
         !! TKE decay-rate coefficient vs stratification N (JHL08).
      real(wp) :: c_s = 0.14_wp
         !! TKE decay-rate coefficient vs shear S (JHL08).
      real(wp) :: lambda = 0.82_wp
         !! Buoyancy mixing-length-scale coefficient (JHL08).
      real(wp) :: lz_rescale = 1.0_wp
         !! Boundary-distance length-scale rescale factor (JHL08).
      real(wp) :: kappa_0 = 1.0e-7_wp
         !! Background diffusivity, m^2/s; also the pre-step kappa (JHL08).
      real(wp) :: kappa_seed = 1.0_wp
         !! Iteration seed diffusivity, m^2/s (JHL08).
      real(wp) :: kappa_trunc = 1.0e-9_wp
         !! Diffusivity below this is truncated to 0, m^2/s (JHL08).
      real(wp) :: tke_bg = 0.0_wp
         !! Background TKE, m^2/s^2; Q is a denominator, floored (JHL08).
      real(wp) :: tol_err = 0.1_wp
         !! Picard convergence tolerance (JHL08).
      integer :: max_inner_it = 50
         !! Inner Picard iteration cap (JHL08).
      integer :: max_substep_it = 13
         !! Outer adaptive-substep iteration cap (JHL08).
      integer :: dt_refine_trials = 5
         !! Refinement trials of the adaptive time-step search after its halving pass (the
         !! reference scheme runs 5).  0 accepts the halving result widened by the unresolved
         !! bracket; fewer trials means fewer projected-state evaluations per substep.
      logical :: active_window = .false.
         !! Sweep only the ACTIVE PATCHES of the column in the Picard TKE/kappa solves (the
         !! interfaces with a shear source or a live seed, each widened by `active_window_margin`,
         !! each patch solved separately) instead of the whole live column.  Same equations, not
         !! bitwise the full sweep: kappa is 0 and TKE its floor outside the windows.
      integer :: active_window_margin = 3
         !! Interfaces added on each side of an active patch (and by which a window grows when
         !! its end still carries kappa).  Inert unless `active_window`.
      logical :: longest_first = .false.
         !! Hand columns to the GPU workers in descending order of the previous call's cost
         !! (LPT scheduling), so the most expensive columns start first and do not form the
         !! kernel's tail.  Order-independent per column: bitwise identical.
      logical :: diag_counters = .false.
         !! Per-column iteration counters (inner Picard iterations, substeps, time-step-search
         !! trials, cap hits, min Ri at entry), accumulated over the run into 2-D fields for the
         !! `ks_*` diagnostics plus a rank-0 summary at the end of the run.  Measurement only:
         !! the solution is bitwise unchanged.  Needs the cell-centred, non-load-balanced solve.
      logical :: load_balance = .false.
         !! Cross-rank kappa-shear load balancing: every call executes the plan made from the
         !! previous call's per-column costs (heavy ranks ship whole rows of columns to light
         !! ones and get kappa/TKE back).  Bitwise identical to off on any decomposition.
         !! Cell-centred solve only: refused with `at_vertex` and with
         !! `load_balance_selftest_rows > 0`.
      logical :: load_balance_log = .false.
         !! DEV (load-balancing step 3b-2): compute the cross-rank load-balance plan every call from the
         !! previous call's per-column costs and log it on rank 0; nothing moves.
      integer :: load_balance_selftest_rows = 0
         !! DEV (load-balancing step 1): round-trip the first N owned rows of every rank through the
         !! packed-record path (pack -> record solve -> unpack) on the SAME rank.  Must be bitwise
         !! the plain column kernel.  0 = off.
      real(wp) :: src_max_chg = 10.0_wp
         !! Adaptive-dt source-change tolerance band (JHL08).
      real(wp) :: prandtl_turb = 1.0_wp
         !! Kv = prandtl_turb * Kd into the momentum solve (JHL08).
      real(wp) :: vel_underflow = 0.0_wp
         !! Velocity snap-to-zero magnitude, m/s, in the projection (JHL08).
      logical :: massless_merge = .false.
         !! D4: merge vanished (< H_VANISHED) layers onto the massive
         !! sub-grid before the column solve (vs the blunt gather floor).
         !! Default off (bit-identical); identity columns bypass the merge.
      logical :: massless_dz_mom6 = .false.
         !! With `massless_merge`: merge layers thinner than MOM6's `dz_massless =
         !! 0.1*sqrt(dt*kappa_0)` (KAPPA_SHEAR_ELIM_MASSLESS) instead of only the vanished
         !! (< H_VANISHED) ones. Default off (bit-identical).
      logical :: restrictive_tolerance_check = .false.
         !! MOM6 USE_RESTRICTIVE_TOLERANCE_CHECK: at unstable interfaces the adaptive-substep
         !! halving pass accepts a trial source only inside the NARROWER of the two tolerance
         !! bands (min/max swapped); stable interfaces and the refinement pass keep the wider
         !! band, as in MOM6. Default off (bit-identical: the wider band, MOM6's default).
      logical :: at_vertex = .false.
         !! Solve the JHL08 columns at C-grid CORNERS (vorticity points)
         !! from the native face velocities, then average the corner Kd
         !! back to tracer points and the corner Kv onto the velocity faces
         !! (MOM6 VERTEX_SHEAR — the OM5-class production setting).
         !! Default off ⇒ bit-identical.
      logical :: vertex_geometric_mean = .false.
         !! Geometric (vs arithmetic) mean in the corner->centre Kd
         !! average (MOM6 VERTEX_SHEAR_GEOMETRIC_MEAN).  Pair with
         !! `vertex_geomean_kdmin` — with a 0 floor the geometric mean
         !! hard-zeros Kd along every shear-zone edge.
      real(wp) :: vertex_geomean_kdmin = 0.0_wp
         !! Floor, m^2/s, applied to each corner Kd BEFORE the geometric
         !! mean (MOM6 VERTEX_SHEAR_GEOMETRIC_MEAN_KDMIN; inert unless
         !! `vertex_geometric_mean`).  OM5 configs use 1e-9.
   end type ocean_kappa_shear_config_t
   type :: ocean_slopes_config_t
      !! `[ocean.slopes]`: isopycnal (neutral) slope diagnostics (Griffies
      !! 1998) at C-grid interfaces.  Foundational gate for GM/Redi/VarMix.
      !! Default off ⇒ no-op.
      logical :: enable = .false.
         !! Master switch.  Default off ⇒ `ocean_slopes_compute` no-ops.
      real(wp) :: kd_smooth = 1.0e-6_wp
         !! Vert-fill smoothing diffusivity, m^2/s (× dt fills massless
         !! layers before the gradients are formed).
      real(wp) :: min_dz_for_n2 = 1.0_wp
         !! Minimum layer thickness, m, floored in the N² / drdz
         !! denominator so vanished layers don't spike the slope.
   end type ocean_slopes_config_t
   type :: ocean_gm_config_t
      !! `[ocean.gm]`: Gent-McWilliams thickness diffusion — eddy-induced
      !! bolus transport folded into continuity.  Reads the slopes slot.
      !! Default off ⇒ no bolus flux.
      logical :: enable = .false.
         !! Master switch.  Default off ⇒ `gm_compute_transports` no-ops.
         !! Requires `[ocean.slopes] enable` (configure-time error).
      real(wp) :: khth = 0.0_wp
         !! Thickness diffusivity KhTh, m^2/s (constant-fill for v1;
         !! production 1e2-1e3).  0 ⇒ no bolus transport even when enabled.
      real(wp) :: khth_max_cfl = 0.1_wp
         !! Fraction of the diffusive CFL the face KH may use.
      real(wp) :: khth_slope_max = 0.01_wp
         !! Slope magnitude above which the safe-streamfunction blend takes
         !! over (MOM6 `slope_max`).
      logical :: use_ebt_struct = .false.
         !! MOM6 `KHTH_USE_EBT_STRUCT`: multiply the 2-D face KhTh (base +
         !! Visbeck + MEKE, after the CFL clamp) by the equivalent-barotropic
         !! mode structure at each interface (Hallberg 2013; Killworth &
         !! Blundell 2003).  Requires `[ocean.wavespeed] enable` +
         !! `use_ebt` and GM enabled (configure-time errors).  Default off
         !! ⇒ bit-identical.
      logical :: use_fgnv = .false.
         !! Solve the Ferrari, Griffies, Nurser & Vallis (2010) vertical
         !! boundary-value problem for the GM streamfunction
         !! (MOM6 `KHTH_USE_FGNV_STREAMFUNCTION`).  Default off ⇒ the local
         !! `-KhTh*S` streamfunction, bit-identical.  Requires GM and
         !! `[ocean.wavespeed] enable` (the first-baroclinic `cg1`).
      real(wp) :: fgnv_filter_scale = 1.0_wp
         !! `FGNV_FILTER_SCALE`, > 0.  Scales the SMOOTHING TERM:
         !! `c^2 = fgnv_filter_scale * c_face^2`, and `psi_unlim` is amplified
         !! by `(1 + fgnv_filter_scale)` before the solve, so the
         !! effective filter speed is `sqrt(fgnv_filter_scale) * cg1`
         !! (OM3: 0.1 ⇒ `0.316 cg1`).  Inert unless `use_fgnv`.
      real(wp) :: fgnv_c_min = 0.0_wp
         !! `FGNV_C_MIN`, m/s, >= 0.  Accepted for parity; the reference
         !! formulation does not apply it, so it is INERT here (OM3 sets 0).
      real(wp) :: fgnv_strat_floor = 1.0e-15_wp
         !! `FGNV_STRAT_FLOOR`, > 0.  `N^2` floor as a fraction of the
         !! rotation rate: `N^2 >= (fgnv_strat_floor * Omega)^2`, keeping the
         !! tridiagonal system non-degenerate.
      character(len=16) :: gm_src_form = "local"
         !! Form of the PE-release source `gm_src` that feeds MEKE
         !! (inverse of MOM6 `MEKE_GM_SRC_ALT`).  `"local"` (default,
         !! bit-identical): `rho0/4 Sum KH S^2 N^2 h` from the unlimited local
         !! slope.  `"work"` (OM3, `MEKE_GM_SRC_ALT = False`): the rate of
         !! potential-energy release by the FINAL bolus transports (FGNV,
         !! EBT structure, limiters included), per face then averaged to
         !! cells; needs `[ocean.gm] enable`.
   end type ocean_gm_config_t
   type :: ocean_redi_config_t
      !! `[ocean.redi]`: Redi continuous neutral (along-isopycnal) tracer
      !! diffusion — the rotated diffusion tensor.  Default off ⇒ no neutral flux.
      logical :: enable = .false.
         !! Master switch.  Default off ⇒ no-op ⇒ bit-identical.
      integer :: tracer_batch = 4
         !! Tracers the fast neutral-diffusion path handles per launch (>= 1): each launch works on
         !! (face, tracer) pairs with the tracer fastest, so a warp shares one face's neutral-surface
         !! coefficients.  Memory grows with it (per-tracer reconstruction + flux buffers).
         !! Bitwise identical for any value.
      logical :: continuous = .true.
         !! Continuous variant (closed-form linear neutral surfaces, the
         !! production path).  `.false.` (discontinuous) DEFERRED, rejected
         !! at configure.
      real(wp) :: khtr = 0.0_wp
         !! Redi neutral diffusivity KhTr (m^2/s; production 1e2-1e3).  0 ⇒
         !! no neutral flux even when enabled.
      logical :: check_diffusive_cfl = .false.
         !! Subcycle the neutral flux so the explicit-diffusion stability
         !! limit is respected: `n_itt = max(1, ceiling(max_i CFL_i - 4*epsilon))` with
         !! `CFL_i = 2*sum_f(KhTr_f*dt*dy_f/dx_f)/area_i` (the sum over the
         !! cell's four faces, after the `max_diffusive_cfl` cap).  The
         !! global max is taken over all ranks, so `n_itt` is
         !! decomposition-independent.  Default off.  The MOM6 name
         !! `CHECK_DIFFUSIVE_CFL`; the OM3 value is `True`.
      real(wp) :: max_diffusive_cfl = -1.0_wp
         !! `<= 0` ⇒ off.  Otherwise each face coefficient is capped at
         !! `(max_diffusive_cfl/8)*min(area_L, area_R)` so no cell exceeds
         !! this `CFL_i`; without `check_diffusive_cfl` it also sets
         !! `n_itt = ceiling(max_diffusive_cfl)`.  The MOM6 name
         !! `MAX_TR_DIFFUSION_CFL`; the OM3 value is 2.0.
   end type ocean_redi_config_t
   type :: ocean_varmix_config_t
      !! `[ocean.varmix]`: spatially-varying GM/Redi lateral-diffusivity
      !! coefficients = (background + Visbeck) × resolution_fn, clamped.
      !! Reads the slopes + wavespeed slots.  Default off ⇒ GM keeps constant khth.
      logical :: enable = .false.
         !! Master switch.  Default off.  Requires `[ocean.slopes] enable`
         !! + `[ocean.wavespeed] enable` (configure-time errors).
      logical :: use_visbeck = .false.
         !! Add the Visbeck/Eady `khth_slope_cff·L²·SN` baroclinicity term.
      logical :: resoln_scaled_khth = .false.
         !! Scale the assembled KhTh by the resolution function.
      logical :: resoln_scaled_khtr = .false.
         !! Scale the assembled KhTr by the resolution function.
      logical :: gill_equatorial_ld = .true.
         !! Gill (1982) equatorial-Ld convention (factor 2 in beta_dx2).
      logical :: interpolate_res_fn = .false.
         !! Interpolate the centre Res_fn to faces (`.true.`) vs interpolate
         !! cg1 to faces then recompute Res_fn (`.false.`, MOM6 default).
      integer :: kh_res_fn_power = 2
         !! Resolution-function power p (integer >= 1).
      real(wp) :: kh_res_scale_coef = 1.0_wp
         !! Resolution-function alpha (the `(alpha·cg1)^p` denom coefficient).
      real(wp) :: khth = 0.0_wp
         !! Background thickness diffusivity KhTh (m²/s) the Visbeck term +
         !! Res_fn scale.
      real(wp) :: khtr = 0.0_wp
         !! Background tracer diffusivity KhTr (m²/s) for the future Redi.
      real(wp) :: khth_slope_cff = 0.0_wp
         !! Visbeck coefficient α_s for the KhTh chain.
      real(wp) :: khtr_slope_cff = 0.0_wp
         !! Visbeck coefficient for the KhTr chain.
      real(wp) :: khth_min = 0.0_wp
         !! Lower clamp on the assembled KhTh (m²/s).
      real(wp) :: khth_max = 0.0_wp
         !! Upper clamp on KhTh (m²/s); ≤ 0 ⇒ no cap.
      real(wp) :: khtr_min = 0.0_wp
         !! Lower clamp on KhTr (m²/s).
      real(wp) :: khtr_max = 0.0_wp
         !! Upper clamp on KhTr (m²/s); ≤ 0 ⇒ no cap.
      real(wp) :: visbeck_l_scale = 0.0_wp
         !! Visbeck length scale L (m); if < 0, |L|²·areaCu is used.
      real(wp) :: visbeck_max_slope = 0.0_wp
         !! S² limiter scale; ≤ 0 ⇒ no S² limit.
   end type ocean_varmix_config_t
   type :: ocean_meke_config_t
      !! `[ocean.meke]`: mesoscale eddy kinetic energy — a 2D prognostic
      !! eddy-energy field fed back as a thickness/tracer diffusivity into
      !! VarMix's KhTh/KhTr.  Reads `gm%gm_src`.  Default off ⇒ no-op.
      logical :: enable = .false.
         !! Master switch.  Default off.  Requires `[ocean.gm]
         !! enable=.true.` (configure-time error).
      real(wp) :: gmcoeff = -1.0_wp
         !! Efficiency of PE->MEKE conversion (nondim); < 0 ⇒ GM source off.
      real(wp) :: frcoeff = -1.0_wp
         !! Frictional mean->eddy conversion efficiency (nondim); < 0 ⇒ off
         !! (default).  When >= 0 the lateral-viscosity KE dissipation rate
         !! is sourced into MEKE.
      real(wp) :: bgsrc = 0.0_wp
         !! Background energy source (m^2/s^3).
      real(wp) :: damping = 0.0_wp
         !! Local depth-independent linear MEKE dissipation rate (1/s).
      real(wp) :: kh = -1.0_wp
         !! Background lateral diffusion of MEKE (m^2/s); < 0 ⇒ off.
      real(wp) :: k4 = -1.0_wp
         !! Background biharmonic diffusion of MEKE (m^4/s); < 0 ⇒ off.
      real(wp) :: khcoeff = 1.0_wp
         !! Scaling converting MEKE into Kh (nondim); <= 0 ⇒ closure off.
      real(wp) :: cd_scale = 0.0_wp
         !! Bottom/column eddy-velocity ratio (nondim); enters bottomFac2.
      real(wp) :: cb = 25.0_wp
         !! Coefficient in the gamma_bot (bottomFac2) expression (nondim).
      real(wp) :: ct = 50.0_wp
         !! Coefficient in the gamma_bt (barotrFac2) expression (nondim).
      real(wp) :: min_gamma2 = 1.0e-4_wp
         !! Floor on gamma_b^2 / gamma_t^2 (nondim).
      real(wp) :: uscale = 0.0_wp
         !! Background eddy velocity scale for bottom drag (m/s).
      real(wp) :: dtscale = 1.0_wp
         !! Scale factor accelerating MEKE time-stepping (nondim).
      real(wp) :: khth_fac = 0.0_wp
         !! Factor on the geom-mean kh added into VarMix KhTh (nondim).
         !! 0 (default) ⇒ feedback inert ⇒ bit-identical seam.
      real(wp) :: khtr_fac = 0.0_wp
         !! Factor on the geom-mean kh added into VarMix KhTr (nondim).
      logical :: backscatter = .false.
         !! Enable the MEKE → momentum harmonic backscatter (negative
         !! viscosity) energy return (Gap 2, v1).  Default off ⇒ bit-identical.
         !! Requires a flow-aware lateral closure (`lateral_closure /= none`)
         !! for the returned energy to reach the momentum tendency.
      real(wp) :: backscatter_visc_coeff_ku = 0.0_wp
         !! Harmonic backscatter efficiency: `coeff·sqrt(2·E)·Lmix` (m²/s) is
         !! SUBTRACTED (face-averaged, CFL-floored) from the resolved harmonic
         !! viscosity.  MINUS MOM6's `MEKE_VISCOSITY_COEFF_KU`, which MOM6 adds:
         !! a positive MOM6 value is `ku_visc_coeff`, not this.  0 (default) ⇒
         !! inert.  HARMONIC only (biharmonic `Au` + EBT/SQG structure deferred).
      real(wp) :: ku_visc_coeff = 0.0_wp
         !! MOM6 `MEKE_VISCOSITY_COEFF_KU` with MOM6's sign: `coeff·sqrt(2·E)·Lmix`
         !! is ADDED to the harmonic viscosity (capped at the explicit stability
         !! bound).  Needs `enable` and a per-face harmonic viscosity (`leith` /
         !! `smagorinsky`, `kh_vel_scale_live` or `kh_sin_lat`); refused when
         !! negative (MOM6 backscatter is `backscatter`).  0 (default) ⇒ inert.
      real(wp) :: khmeke_fac = 0.0_wp
         !! Factor relating meke%kh to MEKE's own lateral diffusivity (nondim).
      real(wp) :: advection_factor = 0.0_wp
         !! Barotropic-transport advection scaling (nondim); 0 ⇒ off (v1).
      real(wp) :: cdrag = 2.5e-3_wp
         !! Bottom drag coefficient for MEKE (nondim); enters drag_rate +
         !! Lfrict.  Set from `[ocean.bdrag] cdrag_side` at configure if
         !! that is > 0, else this default.
      logical :: use_bbl_drag = .false.
         !! Add the resolved bottom-boundary-layer eddy velocity to the MEKE
         !! bottom-drag rate: `drag_rate = rho0·i_mass·sqrt(cdrag²·(2·bf2·E +
         !! |u_bed|² + uscale²))` (MOM6 `drag_rate_visc` term, here the
         !! bed-layer speed).  Default `.false.` ⇒ the `|u_bed|²` term is 0 ⇒
         !! bit-identical to the prior MEKE drag.
      real(wp) :: alpha_deform = 0.0_wp
         !! Weight on the deformation length scale (nondim).
      real(wp) :: alpha_rhines = 0.0_wp
         !! Weight on the Rhines length scale (nondim); v1 default 0 ⇒ inert.
      real(wp) :: alpha_eady = 0.0_wp
         !! Weight on the Eady length scale (needs VarMix SN) (nondim).
      real(wp) :: alpha_frict = 0.0_wp
         !! Weight on the frictional-arrest length scale (nondim).
      real(wp) :: alpha_grid = 0.0_wp
         !! Weight on the grid length scale (nondim).
   end type ocean_meke_config_t
   type :: ocean_tidal_mixing_config_t
      !! St-Laurent/Simmons internal-tide interior mixing
      !! (`[ocean.tidal_mixing]`).  Bottom-intensified diapycnal
      !! diffusivity from the local dissipation of internal-tide energy
      !! over rough topography (Jayne & St Laurent 2001; St Laurent et
      !! al. 2002; Simmons et al. 2004).  An INTERIOR closure: its Kd is
      !! ADDED to the surface PBL schemes (KPP or EPBL) and to
      !! PP81/background/kappa-shear.  `enable = .false.` keeps the
      !! existing path bit-identical.  Knob table:
      !! `docs/generated_nml_knobs.md`.
      logical :: enable = .false.
         !! Master switch.  Requires `vmix%use_closure` + thermodynamics
         !! (validated at configure).
      real(wp) :: gamma = 0.3333_wp
         !! Local-dissipation fraction q (GAMMA_ITIDES).
      real(wp) :: mu = 0.2_wp
         !! Mixing efficiency Gamma_mix (MU_ITIDES).
      real(wp) :: zeta = 500.0_wp
         !! Bottom decay scale, m (INT_TIDE_DECAY_SCALE).
      real(wp) :: kd_max = 1.0e-2_wp
         !! Per-layer physical Kd cap, m^2/s; < 0 => no cap.
      real(wp) :: prandtl_tidal = 1.0_wp
         !! Kv = prandtl_tidal * Kd into the momentum solve.
      real(wp) :: min_zbot = 0.0_wp
         !! Mask off where column depth H < min_zbot, m.
      real(wp) :: e_uniform = 0.0_wp
         !! Uniform bottom energy input E, W m-2 (v1 prescribed field;
         !! default 0 => inert even when enabled).
      logical :: e_compute = .false.
         !! v1.1 state-dependent E = min(TKE_coef*N_bot, e_max).
      real(wp) :: kappa_itides = 6.2832e-4_wp
         !! Topographic wavenumber, m^-1 (v1.1 E recompute).
      real(wp) :: kappa_h2 = 1.0_wp
         !! KAPPA_H2_FACTOR (v1.1 E recompute).
      real(wp) :: utide = 0.0_wp
         !! RMS barotropic tidal velocity, m/s (v1.1 E recompute).
      real(wp) :: h2_rough = 0.0_wp
         !! Sub-grid topographic roughness variance <h^2>, m^2.
      real(wp) :: frac_rough = 0.1_wp
         !! Roughness clamp <h^2> <= (frac_rough*H)^2.
      real(wp) :: e_max = 1.0e3_wp
         !! TKE_itide_max cap on E, W m-2.
      character(len=8) :: tideamp_source = "uniform"
         !! RMS barotropic tidal speed source: `"uniform"` (the scalar
         !! `utide`, bit-identical default) | `"file"` (the static 2-D
         !! `tideamp_var` of `tideamp_file`; needs `e_compute`).  File
         !! fields are masked and roughness-clamped ONCE at setup with the
         !! resting column depth D = sum of `h_layer`.
      character(len=256) :: tideamp_file = ""
         !! NetCDF file holding the tidal-amplitude field (`tideamp_source
         !! = "file"`).
      character(len=64) :: tideamp_var = "tideamp"
         !! Variable name in `tideamp_file`, m/s (OM3: `tideamp`).
      character(len=8) :: h2_source = "uniform"
         !! Sub-grid roughness variance source: `"uniform"` (the scalar
         !! `h2_rough`) | `"file"` (the static 2-D `h2_var` of `h2_file`;
         !! needs `e_compute`).
      character(len=256) :: h2_file = ""
         !! NetCDF file holding the roughness-variance field (`h2_source =
         !! "file"`).
      character(len=64) :: h2_var = "h2"
         !! Variable name in `h2_file`, m^2 (OM3: `h2`).
      logical :: n2_bot_rough_avg = .false.
         !! Near-bed stratification averaged over the roughness height
         !! `sqrt(<h^2>)` (Melet et al. 2013): the bed-most interfaces up
         !! to that height give one `N_b^2`, which also REPLACES the layer
         !! `N^2` inside the span.  Default off = the raw two-deepest-layer
         !! gradient (bit-identical).  OM3 parity value: `.true.`.
      character(len=8) :: energy_limiter = "clamp"
         !! Per-layer cap `kd_max` handling: `"clamp"` (default: clip the
         !! layer Kd, DISCARD the clipped power) | `"reinject"` (cap the
         !! layer TKE at `rho0*h*(N^2+Omega^2)*kd_max`, offer the excess to
         !! the layer above; energy-conserving except that the excess handed
         !! up from `k = nz - 1` is still discarded, the surface layer taking
         !! no deposit).  OM3 parity value: `"reinject"` with `kd_max = 0.1`.
      character(len=8) :: bed_share = "discard"
         !! Fate of the bed layer's share of the dissipated power:
         !! `"discard"` (default: owned by the bottom boundary layer, not
         !! deposited) | `"lump"` (carried into the first interior layer).
         !! OM3 parity value: `"lump"`.
      character(len=16) :: n2_layer_form = "legacy"
         !! Layer `N^2` used by the profile and the TKE-to-Kd conversion:
         !! `"legacy"` (default: the interface `N^2` between the layer and
         !! the one above, zero in the surface layer) | `"mean_interfaces"`
         !! (mean of the layer's two bounding interface density jumps over
         !! its thickness; zero jump at the bed and surface, so those
         !! layers get half their one jump).  Always the latter under
         !! `profile = "polzin"`.  OM3 parity value: `"mean_interfaces"`.
      character(len=9) :: profile = "stlaurent"
         !! Vertical structure of the dissipation: `"stlaurent"` (default,
         !! exponential with scale `zeta`) | `"polzin"` (Polzin 2009,
         !! Ocean Modelling 30: algebraic profile in WKB-stretched height,
         !! `eps ~ (1 + z*/z_p*)^-2`; Melet et al. 2013, JPO 43).  Needs
         !! `e_compute` (its scale uses `U` and `<h^2>`).  OM3 parity
         !! value: `"polzin"`.
      real(wp) :: nu_polzin = 0.0697_wp
         !! NU_POLZIN: dimensionless constant of the Polzin decay scale.
      real(wp) :: nbotref_polzin = 9.61e-4_wp
         !! NBOTREF_POLZIN: reference bottom buoyancy frequency (s^-1).
      real(wp) :: polzin_decay_scale_factor = 1.0_wp
         !! POLZIN_DECAY_SCALE_FACTOR: multiplier on the decay scale.
      real(wp) :: polzin_scale_max_factor = 1.0_wp
         !! POLZIN_SCALE_MAX_FACTOR: the stretched scale is capped at this
         !! multiple of the column depth.
      real(wp) :: polzin_min_decay_scale = 0.0_wp
         !! POLZIN_MIN_DECAY_SCALE: floor on the unstretched scale (m).
   end type ocean_tidal_mixing_config_t
   type :: ocean_bbl_mixing_config_t
      !! Law-of-the-wall bottom-boundary-layer diapycnal mixing
      !! (`[ocean.bbl_mixing]`).  The mean-KE the bottom stress removes
      !! in the viscous BBL, `effic * P_bbl`, mixes the water above the bed
      !! with a wall-law diffusivity `kappa u*^2 z (D-z)/(u* D + |f| z
      !! (D-z))` bounded by an upward-decaying energy ledger; ADDED to the
      !! tracer diffusivity only.  Needs the per-face viscous BBL
      !! (`[ocean.vdiff] bbl_glue` + a bottom drag with `hbbl > 0`) and
      !! thermodynamics.  Default off => bit-identical.  Knob table:
      !! `docs/generated_nml_knobs.md`.
      logical :: enable = .false.
         !! Master switch.
      real(wp) :: effic = 0.2_wp
         !! Fraction of the BBL mean-KE loss spent on mixing
         !! (BBL_EFFIC; OM3: 0.01).
      real(wp) :: max_decay = 200.0_wp
         !! Upper bound on the upward power decay length, m
         !! (BBL_MIXING_MAX_DECAY).
      logical :: use_omega = .true.
         !! Floor `N^2` at `Omega^2` in the energy bound
         !! (LOTW_BBL_USE_OMEGA).
      real(wp) :: von_karman = 0.41_wp
         !! Von Karman constant (VON_KARMAN_BBL).
      real(wp) :: kd_max = 0.1_wp
         !! Cap on the BBL diffusivity and unstratified fill value, m^2/s
         !! (KD_MAX).
   end type ocean_bbl_mixing_config_t
   type :: ocean_porous_config_t
      !! Porous barriers (`[ocean.porous]`): subgrid sill/strait
      !! blocking of the C-grid face widths via the Adcroft (2013)
      !! three-parameter fit.  The layer-averaged OPEN-AREA fraction
      !! multiplies `dy_cu` / `dx_cv` in the layer mass transport
      !! (continuity-PPM + Coriolis advection), so a deep sill blocks the
      !! bottom layers while the surface layers stay fully open.
      !! `enable = .false.` keeps the existing path bit-identical.
      !! Knob table: `docs/generated_nml_knobs.md`.
      logical :: enable = .false.
         !! Master switch.  Requires `sim_type='ocean'` + a multilayer
         !! run (validated at configure).
      character(len=32) :: source = "resolved"
         !! Where the along-face min/max/mean topographic heights come
         !! from.  `"resolved"`: three samples of the RESOLVED
         !! bathymetry along the face (two corners + midpoint) — a
         !! documented PROXY, not true subgrid data.  `"file"`: an
         !! offline subgrid-bathymetry file (MOM6 `topog_edge.nc`),
         !! NOT implemented — fails loud pending the file-forcing
         !! backend.
      character(len=32) :: eta_interp = "max"
         !! Interface-height-at-velocity-point rule (MOM6
         !! `PORBAR_ETA_INTERP`): `"max"` (the higher, i.e. shallower, of
         !! the two adjacent interfaces — the default, and the LEAST
         !! blocking, since the open width increases with interface
         !! height), `"min"` (the most blocking), `"arithmetic"`,
         !! `"harmonic"`.
      real(wp) :: masking_depth = 0.0_wp
         !! Faces whose mean along-face depth is SHALLOWER than this
         !! (m, positive below the sea surface) are left fully open
         !! (MOM6 `PORBAR_MASKING_DEPTH`).  0 ⇒ apply everywhere the
         !! face is below sea level.
   end type ocean_porous_config_t

   type :: ocean_conv_config_t
      !! Brunt-Vaisala-triggered convective adjustment (`[ocean.conv]`,
      !! CVMix_conv-style).  Where the interior N^2 < n2_thresh
      !! (dense-over-light), raises kt -> max(kt, kd_conv) and
      !! kv -> max(kv, prandtl_conv*kd_conv), strictly below the active
      !! surface boundary layer (KPP/EPBL own that).  An INTERIOR
      !! closure CONTRIBUTOR -- it does not clip/floor on its own; it
      !! feeds `vmix_assemble`.  `enable = .false.` keeps the existing
      !! path bit-identical.  Knob table: `docs/generated_nml_knobs.md`.
      logical :: enable = .false.
         !! Master switch.  Requires `vmix%use_closure` +
         !! `thermo%enable_thermodynamics` (validated at configure).
      real(wp) :: kd_conv = 1.0_wp
         !! Convective tracer diffusivity (MOM6 `KD_CONV`), m^2/s.
      real(wp) :: prandtl_conv = 1.0_wp
         !! Kv_conv = prandtl_conv * kd_conv (MOM6 `PRANDTL_CONV`),
         !! nondim.
      real(wp) :: n2_thresh = 0.0_wp
         !! Trigger threshold on N^2 (MOM6 `BV_SQR_CONV`), s^-2.
   end type ocean_conv_config_t
   type :: ocean_ddiff_config_t
      !! Double diffusion (`[ocean.ddiff]`, CVMix_ddiff-style): salt
      !! fingering (Large et al. 1994) + diffusive convection
      !! (Marmorino-Caldwell 1976 / Kelley 1990).  Folded INTO the
      !! heat/salt split (not a kv/kt contributor) to give an asymmetric
      !! ks-vs-kt divergence.  Defaults are the CVMix defaults; `enable =
      !! .false.` keeps the path bit-identical.  Knob table:
      !! `docs/generated_nml_knobs.md`.
      logical :: enable = .false.
         !! Master switch (MOM6 `USE_CVMIX_DDIFF`).  Requires
         !! `thermo%enable_thermodynamics` (validated at configure).
      real(wp) :: strat_param_max = 2.55_wp
         !! R_rho salt-fingering cutoff (CVMix `STRAT_PARAM_MAX`), nondim.
      real(wp) :: kappa_ddiff_s = 1.0e-4_wp
         !! Leading salt-fingering salinity diffusivity K_f (CVMix
         !! `KAPPA_DDIFF_S`), m^2/s.  K_T = 0.7*K_S.
      real(wp) :: ddiff_exp1 = 1.0_wp
         !! Inner (bracket) fingering exponent (CVMix `DDIFF_EXP1`).
      real(wp) :: ddiff_exp2 = 3.0_wp
         !! Outer fingering exponent (CVMix `DDIFF_EXP2`); exp1=1,exp2=3
         !! is the Large et al. cubic.
      real(wp) :: param1 = 0.909_wp
         !! MC76 convection exterior coeff (CVMix `KAPPA_DDIFF_PARAM1`).
      real(wp) :: param2 = 4.6_wp
         !! MC76 convection middle coeff (CVMix `KAPPA_DDIFF_PARAM2`).
      real(wp) :: param3 = -0.54_wp
         !! MC76 convection interior coeff (CVMix `KAPPA_DDIFF_PARAM3`).
      real(wp) :: mol_diff = 1.5e-6_wp
         !! Molecular diffusivity scaling the convection branch (CVMix
         !! `MOL_DIFF`), m^2/s -- the molecular value, not a background eddy.
      logical :: use_k90 = .false.
         !! Convection form: `.false.` = Marmorino-Caldwell 1976 (default),
         !! `.true.` = Kelley 1990.
   end type ocean_ddiff_config_t
   type :: ocean_tides_config_t
      !! Equilibrium (astronomical) body-force tide (`[ocean.tides]`,
      !! capability C1).  Drives `-g grad(eta - eta_eq)` in the barotropic
      !! momentum solve from a set of harmonic constituents.  `enable =
      !! .false.` keeps the existing path bit-identical.  Requires a
      !! non-cartesian grid (needs lat/lon).
      logical :: enable = .false.
         !! Master switch (default off => bit-identical).
      logical :: use_sal = .false.
         !! Apply scalar self-attraction & loading (C2). Default off =>
         !! bit-identical.
      real(wp) :: beta_sal = 0.0_wp
         !! Scalar SAL factor beta (~0.085-0.12); `eta_sal = beta_sal*eta`.
      logical :: add_nodal = .false.
         !! Apply the 18.6-yr nodal f/u corrections (fixed at nodal_ref_date).
      character(len=64) :: constituents = "M2 S2 N2 K2 K1 O1 P1 Q1"
         !! Whitespace/comma-separated active constituent list.
      character(len=16) :: ref_date = "1900-01-01"
         !! Astronomical reference date "YYYY-MM-DD"; model t=0 == ref_date.
      character(len=16) :: nodal_ref_date = ""
         !! Nodal reference date; "" => ref_date.
   end type ocean_tides_config_t
   type :: ocean_psurf_config_t
      !! Atmospheric surface-pressure loading / inverse barometer
      !! (`[ocean.psurf]`, PR-17).  Folds `eta_ib = -p_surf/(rho0 g)`
      !! into the barotropic `eta_forcing` seam so an atmospheric high
      !! depresses SSH (~1 cm/hPa; Wunsch & Stammer 1997).  `enable =
      !! .false.` keeps the existing path bit-identical.  Split-solver only
      !! and composes with `[ocean.bt] bt_halo > 0` (wide `eta_forcing`).  Requires
      !! `[ocean.forcing] enable_components=true` (the `p_surf` field
      !! is allocated only with the component set).  ρ₀ is NOT a knob here —
      !! it is taken from `ocean_state%eos%rho0` (the single ρ₀ of record).
      logical :: enable = .false.
         !! Master switch (default off => bit-identical).
      logical :: in_eos = .false.
         !! Include the surface load in the EOS's IN-SITU pressure arguments, as the top-of-column
         !! pressure `p_top` (`multilayer_state_t%p_top`): the hydrostatic pressure starts at
         !! `p_top(i,j)` instead of 0 Pa. Default `.false.`. Matters under ice-shelf cavities, where
         !! 1e6-2e7 Pa of ice load otherwise biases a nonlinear EOS. In-situ only: `ms%rho_layer`
         !! (at `[ocean.eos] p_ref`) is untouched. v1 reaches one consumer, the `fv_wright` Picard
         !! sweep; otherwise inert (rank-0 warning). `validate_config` refuses `in_eos = .true.`
         !! with any closure that builds its own surface-relative pressure (e.g. EPBL, Redi,
         !! sea ice). Requires `enable = .true.`.
      real(wp) :: p_surf_const = 0.0_wp
         !! Uniform atmospheric surface pressure (Pa) seeded into
         !! `sf%p_surf_atm` at configure.  A UNIFORM load is provably inert
         !! (gauge invariance — only grad(p_surf) is physical), so a
         !! non-zero value with no file/override path emits a rank-0
         !! warning.  v1 fill path (the analogue of `[ocean.thermo]
         !! q_heat`).  The NetCDF forcing reader itself ships
         !! (`[ocean.dataovr]`); `p_surf` is simply not one of its six
         !! tags (tau_x, tau_y, heat, salt, evap, lprec) yet, so a
         !! file-driven load needs a `register_tag` entry, not new reader
         !! machinery.
      logical :: ice_load = .false.
         !! Sea-ice + snow MASS loading of the surface pressure: `p_surf = p_surf_const +
         !! g*(rho_i*vice + rho_s*vsno)` (cell-mean CICE-port volumes; Campin et al. 2008; Adcroft
         !! et al. 2019). Overwrites `sf%p_surf` once per outer step via the `eta_forcing` seam.
         !! The load changes with the fresh-water delivery (thermo cadence); ice drift moves no
         !! water and updates the load on the transport step. Required with `[ocean.forcing]
         !! freshwater = "mass"` and `scheme = "cice"`, and refused without mass (no water would
         !! leave under `"none"`/`"virtual"`). Requires `enable = .true.` and `[ocean.ice] scheme`
         !! = `"cice"`. The atmosphere joins only via `atm_load`. Default `.false.`.
      logical :: obc_inverse_barometer = .false.
         !! Open edges under a surface load: the exterior sea level an `open` or `tidal` edge radiates
         !! against is `eta_target + eta_ib`, `eta_ib = -(p_surf - p_ref)/(rho0 g)` in
         !! the edge cell (Flather 1976 on `eta - eta_ib`; `p_ref`: see `obc_p_ref`). Without it the
         !! edge pulls the sea level under the load back to `eta_target`: 0.9 m of water pours in
         !! under each metre of ice.
         !! Required by `ice_load` with an open edge under `[ocean.ice] scheme = "cice"`. Refused with
         !! `[ocean.wetdry]`, `[ocean.tides]` (the prescribed tide holds the whole tide) and
         !! 'chapman' or 'nested' edges (built for the per-cell radiation only). Requires `enable` and a load.
      real(wp) :: obc_p_ref = 101325.0_wp
         !! With `atm_load`: the sea-level pressure (Pa) at which the exterior sea level of an open edge
         !! is `eta_target`; use the mean pressure over the ocean. The edge sees `p_surf - obc_p_ref`.
         !! Without `atm_load` the reference is `p_surf_const`.
      logical :: atm_load = .false.
         !! Add the bulk forcing's sea-level pressure (`p_surf_atm = psl`, Pa) to `p_surf`:
         !! `p_surf = p_surf_atm [+ ice weight]`, i.e. the atmosphere's inverse barometer (~1 cm per
         !! hPa; Wunsch & Stammer 1997) and its gradient force.  Its seam ghosts are exchanged
         !! (periodic wrap and the tripolar fold, as a scalar) every outer step before the
         !! assembly, because the bulk forcing writes owned cells only.  Requires `enable = .true.`
         !! and `[ocean.bulk_flux] enable` (its only writer).  Default off: `p_surf` stays the
         !! configure-time seed (`p_surf_const`) whatever the bulk forcing computes, which is what
         !! every run did before `ice_load` existed => bit-identical.
      logical :: ice_load_balance_ic = .true.
         !! COLD start only, with `ice_load`: lower the initial sea surface under the ice by the
         !! water its weight displaces, `(rho_i*vice + rho_s*vsno)/rho_0`, taken proportionally
         !! from the layers (the column total, hence `eta`, drops by exactly that; the ALE remap
         !! then re-places the interfaces), so a start under an ice sheet is in hydrostatic
         !! balance with its load rather than launching a gravity-wave adjustment (a flat `eta`
         !! under a loaded sheet is a sea-surface step at the ice edge).  Default on because the
         !! alternative is a transient that depends on the ice IC; set `.false.` to start from
         !! the layers as given.  Never applied on a warm restart (the layers are already
         !! balanced), and decomposition-independent (a local per-column operation on the
         !! seam-exchanged load).  Ignored without `ice_load`.
      real(wp) :: ice_load_min_column = 0.0_wp
         !! [m] Grounded ice, with `ice_load`: the ice weight that would press a column's RESTING water
         !! thickness (the barotropic reference depth `H_ref`) below this value is carried by the
         !! seabed, not the ocean. The load entering `p_surf` is capped per cell at
         !! `rho0 g_bt max(H_ref - ice_load_min_column, 0)`; the carried `p_ice_load` keeps the full
         !! weight. Without it, ridged ice thicker than a shoal is deep (a 9.5 m column under 10 m of
         !! water-equivalent load) presses the column empty and the fresh-water mass step stops. `0`
         !! (default) = no cap, bit-identical. Must be >= 0; > 0 requires `ice_load`.
      logical :: rigid_ice = .false.
         !! Rigid sea ice (MOM6 `USE_RIGID_SEA_ICE` with `DYNAMIC_SURFACE_PRESSURE`): where the
         !! surface load is heavy, a non-hydrostatic surface pressure `p_dyn = c (eta_pred -
         !! eta)` resists vertical motion of the sea surface inside every barotropic substep,
         !! which damps the fast barotropic gravity waves under the ice. The load mass is
         !! `p_surf/g` (the full assembled surface pressure, as in MOM6). The coefficient `c` is
         !! the ice rigidity (`rigid_ice_kv`, `rigid_ice_density`, `rigid_ice_mass`,
         !! `rigid_ice_length`) capped at `rigid_ice_const` times the substep's stability limit.
         !! Without it, an `ice_load` run with ice 5-20 m thick grows a grid-scale
         !! load-sea-surface oscillation that ends on TRANSPORT_NEG_AREA. Requires `enable`;
         !! refused with wet/dry and an explicit `[ocean.bt] bt_halo > 0`. Default off.
      real(wp) :: rigid_ice_mass = 1000.0_wp
         !! [kg/m2] Load mass per unit area above which the ice is rigid (MOM6
         !! `SEA_ICE_RIGID_MASS`; OM3 sets 100). Must be >= 0.
      real(wp) :: rigid_ice_kv = 1.0e9_wp
         !! [m2/s] Ice viscosity that sets the rigidity (MOM6 `KV_SEA_ICE`). Must be > 0.
      real(wp) :: rigid_ice_density = 900.0_wp
         !! [kg/m3] Ice density in the rigidity (MOM6 `DENSITY_SEA_ICE`). Must be > 0.
      real(wp) :: rigid_ice_length = 1.0e4_wp
         !! [m] Length at which the rigidity damps like a Laplacian (MOM6 `ICE_LENGTH_DYN_PSURF`).
         !! Must be > 0.
      real(wp) :: rigid_ice_const = 0.9_wp
         !! Fraction of the substep's stability limit the coefficient may reach (MOM6
         !! `CONST_DYN_PSURF`). Must be in (0, 1].
   end type ocean_psurf_config_t
   type :: ocean_cavity_dyn_config_t
      !! Static ice-shelf cavity GEOMETRY (`[ocean.cavity_dyn]`). A prescribed, time-constant ice
      !! draft `z_draft(i,j)` (m, positive DOWN, the ice-base depth below `z = 0`) is laid over the
      !! bed and absorbed into the barotropic datum, `bt_H_ref = b - z_draft`, so the column starts
      !! at `bt_eta = 0` under the shelf (Losch 2008 §2.1). The isostatic load
      !! `p_ice_ref = rho_ref*GRAVITY*z_draft` (Pa) is assembled into `ms%p_top = p_ice_ref +
      !! sf%p_surf`, read by the FV_MOM6 surface BC (`[ocean.pgf] p_top_in_bc`, required unless the
      !! draft is uniform) and by `[ocean.psurf] in_eos`. It is not added to `sf%p_surf`, since the
      !! datum already carries its barotropic effect. `enable = .false.` (default) keeps `z_draft`
      !! at its `(1,1)` placeholder and `bt_H_ref = b`.
      logical :: enable = .false.
         !! Master switch.  Requires the ocean multilayer path, the split
         !! solver, `[ocean.pgf] form="fv_mom6"`, `vcoord_type` in
         !! {sigma, z_fixed}; runs on any rank count and beside sea ice (either
         !! scheme), except with a nested / inflow / discharge `[ocean.bc]` edge or
         !! `[ocean.dataovr] enable`, which are refused on more than one rank.  Mutually
         !! exclusive with wet/dry, porous barriers, `bt_halo > 0`, tidal SAL and
         !! `gfs_scale /= 1` (every one of those fails loud at configure, naming the
         !! knob and the reason).
      character(len=32) :: draft_config = "none"
         !! Analytic draft shape. `"none"` (default): `z_draft = 0` everywhere, the identity.
         !! `"flat"`: uniform `draft_depth` inside the shelf box `[draft_x0, draft_x1] x [draft_y0,
         !! draft_y1]`, 0 outside. `"linear"`: `z_draft = draft_depth + draft_slope*(x - draft_x0)`
         !! inside the same box, clipped at 0 below. `"file"` is NOT implemented (fails loud); a
         !! static 2-D NetCDF reader is a later slice and the only route to an ISOMIP+ draft
         !! (Asay-Davis et al. 2016 §3.1.1).
      character(len=32) :: draft_source = "draft"
         !! What the draft is prescribed FROM.  `"draft"` (default): the
         !! geometry above IS the ice-base depth.  `"thickness"`: the
         !! formula gives an ice THICKNESS, converted by the
         !! Boussinesq-isostatic (flotation) relation
         !! `z_draft = rho_ice*h_ice/rho_0`.  `"in_situ"` (true isostasy,
         !! `p_ice = g*integral(rho_hat)`) needs a per-column root find,
         !! does not admit exact discrete rest, and is deliberately NOT
         !! implemented (fails loud).
      real(wp) :: draft_depth = 0.0_wp
         !! Draft amplitude (m, positive down) — the uniform value for
         !! `"flat"`, the value at `draft_x0` for `"linear"`.  Under
         !! `draft_source = "thickness"` it is an ice THICKNESS instead.
      real(wp) :: draft_slope = 0.0_wp
         !! `"linear"` only: d(draft)/dx, dimensionless (m of draft per m
         !! of x).  Positive deepens the ice base toward +x.  Converted
         !! from metres to GRID units at the dispatch (metres on a
         !! Cartesian grid, degrees on spherical/curvilinear), the same
         !! way `[ocean.topo] slope_scale` is.
      real(wp) :: draft_x0 = -1.0e30_wp
         !! Western edge of the shelf box (m, GLOBAL physical coordinate),
         !! and the ANCHOR of the `"linear"` profile (`draft_depth` is the
         !! draft AT `draft_x0`), which is why `"linear"` requires a
         !! finite value here.  The default +/-1e30 on all four bounds is
         !! the "no limit on this side" sentinel: the shelf then covers
         !! the whole domain INCLUDING the ghost band, which is what a
         !! shelf that reaches a wall needs (a box stopping at x = 0 puts
         !! a phantom calving front one cell outside the west wall).
      real(wp) :: draft_x1 = 1.0e30_wp
         !! Eastern edge of the shelf box = the CALVING FRONT (m): beyond
         !! it the draft is 0 (open ocean).  Default: no eastern limit.
      real(wp) :: draft_y0 = -1.0e30_wp
         !! Southern edge of the shelf box (m).  Default: no limit.
      real(wp) :: draft_y1 = 1.0e30_wp
         !! Northern edge of the shelf box (m).  Default: no limit.
      character(len=256) :: draft_file = ""
         !! `draft_config="file"`: path to the NetCDF carrying the static
         !! ice draft.  The variable named by `draft_var` must be rank 3
         !! in FORTRAN storage order `(x, y, t)` — which is how a C or
         !! Python writer (and `ncdump`) spells `(nTime, ny, nx)` — with a
         !! time coordinate variable; RECORD 1 is read and the field is
         !! never re-read.  There is NO horizontal interpolation: the file
         !! must already be on the model grid (`nx x ny` physical cells),
         !! exactly as `bathymetry_file` and `[ocean.zinit] file`
         !! require.  Any rank count: each rank reads its own window.
      character(len=64) :: draft_var = "iceDraft"
         !! `draft_config="file"`: name of the 2-D variable to read.  The
         !! default is the ISOMIP+ geometry file's own spelling
         !! (Asay-Davis et al. 2016 Sect. 3.3).
      character(len=16) :: draft_sign = "depth"
         !! `draft_config="file"`: SIGN CONVENTION of the file values. No default guesses it, since
         !! the two conventions differ by the whole ice load and open-water zeros look alike.
         !!   * `"depth"` / `"positive_down"` (default): values are the ice-base depth, `>= 0`.
         !!   * `"elevation"` / `"positive_up"`: values are the ice-base elevation `z_d`, `<= 0`
         !!     under a shelf, negated on load. The ISOMIP+ geometry file (`iceDraft`) needs this.
         !! A wrong convention gives negative depths, caught fail-loud by the non-negativity check.
      real(wp) :: h_min_cavity = 10.0_wp
         !! GROUNDING cutoff (m): a column whose water thickness
         !! `b - z_draft` is below this is LAND — it goes through the same
         !! `seed_wet_mask_impl` the bathymetry uses, so the static
         !! metric-zeroing land mask and the finite land-state hold for
         !! free.  Never a thin film of water under grounded ice.
         !! ISOMIP+ §3.1.5 leaves the choice to the modeller and notes
         !! ~40 m (two cells) for z-level models; sigma is less
         !! restricted, hence 10 m.
      real(wp) :: grounded_max_frac = 0.5_wp
         !! Sanity bound: if more than this fraction of the interior
         !! columns ground, configure fails loud rather than silently
         !! running a domain that is mostly land.
      real(wp) :: rho_ice = 918.0_wp
         !! Ice density (kg/m^3), consulted ONLY by
         !! `draft_source = "thickness"`.
      logical :: trim_ic_for_p_surf = .false.
         !! Trim the INITIAL column under the ice so it is at rest (MOM6 `TRIM_IC_FOR_P_SURF`).
         !! `p_ice_ref = rho_ref*g*z_draft` is the displaced weight at the reference density, but a
         !! stratified column's displaced water weighs `g*int rho dz`; the difference is a
         !! depth-uniform bottom-pressure gradient. With the knob on, the load is kept and each
         !! loaded column's initial top moves to the depth `s` where `g*int_{-s}^{0} rho dz =
         !! p_ice_ref`, so `eta = z_draft - s`, and T/S are evaluated at the trimmed layer centres.
         !! Closed form, exact at the discrete FV interfaces. Requires `[ocean.eos] eos="linear"`
         !! and `[ocean.zinit] enable, source="linear"`; else fails loud. Default `.false.`.
   end type ocean_cavity_dyn_config_t

   type :: ocean_cavity_melt_config_t
      !! Ice-shelf basal-melt THERMODYNAMICS (`[ocean.cavity_melt]`). The three-equation interface
      !! of Holland & Jenkins (1999), solved once per thermo step on every ice-covered column and
      !! delivered as two owned surface-flux components (`heat_cavity`, `salt_cavity`).
      !! Geometry (draft, cover mask, barotropic datum) is `[ocean.cavity_dyn]`'s, and this group
      !! requires it: without a draft there is no interface to melt.
      !! `freshwater` picks the meltwater treatment: `"virtual"` (default) gives a virtual salt flux
      !! at fixed column mass; `"mass"` adds real Boussinesq volume to the top layer.
      !! `enable = .false.` (default) allocates nothing and writes no component.
      logical :: enable = .false.
         !! Master switch. Requires `[ocean.cavity_dyn] enable`, `[ocean.eos] tfreeze_set="isomip"`
         !! (not under `ts_convention="cons_abs"`, where the melt always uses its own isomip set)
         !! and `[ocean.forcing] enable_components`. Mutually exclusive with atmospheric surface
         !! forcing (wind stress, surface restoring, shortwave penetration, uniform
         !! `q_heat`/`q_salt`) until the per-cell cover mask lands, and with sea ice. All fail loud.
         !! `[ocean.psurf]` composes freely: the liquidus reads the assembled `ms%p_top`.
      character(len=32) :: exchange_law = "const_gamma"
         !! Turbulent exchange-velocity law. `"const_gamma"` (default): `gamma = Gamma*u*`, Jenkins,
         !! Nicholls & Corr (2010) eqs. (1), (2), (5), and the ISOMIP+ form. `"hj99"`: Holland &
         !! Jenkins (1999) eqs. (14)-(18), needs non-zero Coriolis under the cover. `"yung25"`: Yung
         !! et al. (2025) eqs. (7)-(8). The reserved names `jenkins91`, `rosevear22`, `vt19`,
         !! `mk18`, `burchard22`, `jenkins21` parse but are refused (`CAVITY_MELT_NOT_IMPLEMENTED`).
      real(wp) :: gamma_t = 2.2e-2_wp
         !! Dimensionless heat-transfer coefficient `Gamma_T` of
         !! `gamma_t = Gamma_T*u*`.  ISOMIP+ starting guess, Asay-Davis
         !! et al. (2016) §3.2.1 p. 2487 — **a starting guess, not a
         !! constant of nature**: the protocol has participants tune it,
         !! and Yung et al. (2026) Table 2 p. 2058 shows the twelve
         !! submissions spanning 0.011 to 0.2.  Re-derive it per vertical
         !! coordinate; a single value across a coordinate sweep makes
         !! the sweep measure its own tuning.
      real(wp) :: gamma_s = -1.0_wp
         !! Dimensionless salt-transfer coefficient `Gamma_S`.
         !! **Negative = unset ⇒ resolved to `gamma_t/35`**, the ISOMIP+
         !! ratio (Asay-Davis et al. (2016) Table 4 p. 2483, after
         !! Jenkins, Nicholls & Corr (2010) p. 2309: the ratio "should
         !! lie somewhere in the range 35-70.  Adopting a value at the
         !! lower end of this range...").  Zero and positive values are
         !! taken literally, so `gamma_s = 0` is refused as a range
         !! error rather than silently re-triggering the default.
      real(wp) :: cdrag_top = 2.5e-3_wp
         !! Top drag coefficient `C_D,top` entering the MELT friction
         !! velocity `u*^2 = C_D (U^2 + u_tide^2)`.  ISOMIP+ Table 4
         !! p. 2483.  The least constrained number in the subject: the
         !! literature spans 1.5e-3 (Holland & Jenkins 1999 Table 1) to
         !! 9.7e-3 (Jenkins et al. 2010 Table 2).  **This knob does not
         !! yet drive any momentum drag** — top drag is Phase 4; here it
         !! only scales `u*` for the exchange velocities.
      real(wp) :: u_tide = 1.0e-2_wp
         !! RMS tidal velocity (m/s) in the melt friction velocity —
         !! ISOMIP+ Table 4 p. 2483 and eq. (27) p. 2485, after Jenkins,
         !! Nicholls & Corr (2010) eq. (10) p. 2309.  TRAP, and the
         !! protocol says it outright (p. 2486): "The computation of top
         !! and bottom drag do not incorporate utidal" — it belongs to
         !! the melt `u*` ONLY.
      real(wp) :: ustar_min = 1.0e-4_wp
         !! Friction-velocity floor (m/s) — Yung et al. (2025) eq. (14)
         !! p. 5836, value from their Table 2 p. 5838.  It exists because
         !! "a friction velocity of zero (perhaps created by initialising
         !! the model at rest) will result in identically zero melt ...
         !! which would be inconsistent with the presence of heat
         !! available for melting".
      character(len=32) :: ice_conduction = "insulating"
         !! Ice-side heat conduction.  `"insulating"` (default) is
         !! `q_ice = 0`, which the ISOMIP+ protocol PRESCRIBES
         !! (Asay-Davis et al. (2016) Table 4 p. 2483 sets `kappa_i = 0`
         !! and p. 2485 instructs participants not to use the H&J99
         !! advection-diffusion scheme); `t_ice` is then unread.
         !! `"adv_diff"` is Holland & Jenkins (1999) eq. (31) p. 1794 in
         !! its melting asymptote, which collapses to
         !! `q_ice = m_mass*c_i*(T_b - T_ice)` and is zero on freezing.
         !! `"diffusive"` is RESERVED and refused: it changes the
         !! melt/freeze BRANCH logic, not just a coefficient.
      real(wp) :: t_ice = -25.0_wp
         !! Ice interior temperature (degC), read by
         !! `ice_conduction="adv_diff"` only — Holland & Jenkins (1999)
         !! Table 1 p. 1790 uses `T_S ~ -25`.  Under `"insulating"` the
         !! kernel substitutes exactly zero, so a stale value here cannot
         !! leak into an insulating run.
      real(wp) :: s_ice = 0.0_wp
         !! Ice salinity (g/kg), `>= 0`, in the model convention (practical
         !! salinity, or Absolute under `ts_convention="cons_abs"`).  Zero is the ISOMIP+ value
         !! (Asay-Davis et al. (2016) Table 4 p. 2483).  It must stay
         !! strictly below the far-field salinity — that inequality is
         !! what the three-equation root bracketing rests on — and a
         !! column violating it is COUNTED and given zero melt, not
         !! guessed at.
      real(wp) :: far_field_depth = 10.0_wp
         !! Thickness (m) below the ice base over which the far-field `(T, S, u, v)` are
         !! thickness-averaged, with a partial last layer. Metres, never "layer nz": the melt rate
         !! is roughly linear in the thermal driving, and sampling distance is the dominant
         !! resolution artefact (Gwyther et al. 2020; Burchard et al. 2022). No protocol prescribes
         !! a value; 10 m is the repository default and must stay fixed across any
         !! vertical-coordinate comparison, or the comparison measures the sampling depth.
      character(len=16) :: freshwater = "virtual"
         !! How the meltwater reaches the ocean. `"virtual"` (default): no mass moves; dilution is
         !! emulated at fixed column mass by the exact salt flux `-m*(S_far - s_ice)` (derivation
         !! in `rdb_ocean_cavity_flux`'s module docstring). `"mass"`: a real Boussinesq volume
         !! source on the top layer, `dh = m*dt/rho_0`, and salinity falls by dilution. The virtual
         !! salt flux is then kept only as the surface buoyancy forcing for `B_0` and removed from
         !! salinity by the same kernel; the top layer also gains the enthalpy `m*c_w*T_b`. Refused
         !! fail-loud with dynamic wet/dry and with `dt_tracer_advect_ratio > 1`.
      character(len=32) :: volume_compensation = "none"
         !! Handling of the volume `freshwater="mass"` adds to a CLOSED domain. Requires
         !! `freshwater="mass"`. `"none"` (default): nothing; the domain fills up. Correct for a
         !! short run or a domain with an open boundary that can pass the volume out.
         !! `"uniform_open_ocean"`: each thermo step the domain-integrated melt volume is removed,
         !! spread uniformly per unit area over the wet cells the ice does not cover, each parcel
         !! carrying that cell's own T and S. Tracked as a mass, salt and heat sink in the console
         !! budgets. This is the sea-level compensation ISOMIP+ Sect. 3.1.3 allows for closed
         !! Ocean3/4 domains; Ocean0-2 have a restoring sponge, so without it their cavity fills.
   end type ocean_cavity_melt_config_t

   type :: ocean_continuity_config_t
      real(wp) :: h_min = 1.0e-6_wp
         !! Floor used by the PPM positivity limiter (MOM6
         !! `GV%Angstrom_H`).  When `ppm_limit_pos = .true.` and a
         !! cell's centred thickness is at or below this floor, the
         !! PPM face reconstruction is forced to a constant (= upwind
         !! for that cell); above the floor the parabola's interior
         !! minimum is forced to `h_min` if it would dip below.
         !! Default 1e-6 m preserves "pure positivity" semantics.
         !! MOM6 typically uses 1–4 m (≈ `2·Angstrom_H`).  No-op when
         !! `ppm_limit_pos = .false.`.
      logical :: ppm_limit_pos = .false.
         !! MOM6 `PPM_limit_pos` analogue.  When `.true.`, the PPM
         !! face-thickness reconstruction in continuity adds a
         !! positivity-preserving limiter that prevents the parabola
         !! from dipping below `h_min` inside a cell.  At thin /
         !! vanishing layers (shelf-break, seamount, wet/dry boundary)
         !! the reconstruction collapses to a constant — equivalent
         !! to upwind for that cell.  Bounds mass flux through
         !! near-vanishing layers by the actual layer thickness.
      logical :: vol_cfl = .false.
         !! MOM6 `vol_CFL` analogue.  When `.false.` (default) the
         !! continuity-PPM face thickness is the downwind PPM EDGE
         !! value (the CFL→0 limit), bit-identical to the pre-knob
         !! behaviour.  When `.true.` the donor-side face thickness is
         !! the swept-volume integral of the reconstructed parabola
         !! (adds the missing O(CFL) term).  Fixes the dt-sensitive
         !! near-bed mass residual at steep shelf breaks.
      logical :: positive_definite = .false.
         !! Positive-definite continuity. When `.true.`, the split layer continuity keeps every
         !! layer `>= h_lim` after each direction pass: PPM edges are floored at `2*h_lim`, and
         !! per-donor outfluxes are scaled down (never inflated, so no mass is created). `h_lim` is
         !! `angstrom_h` on VCOORD_LAGRANGIAN, else 0 (floor inert on non-Lagrangian coords).
         !! Default `.false.`. Fail-loud with `[ocean.wetdry] enable` (composition deferred).
      logical :: renorm_consistent_flux = .true.
         !! Continuous flux model in the `uhbt`/`vhbt` Newton renormalisation (see
         !! `continuity_t%renorm_consistent_flux`). A layer whose upwind donor flips under the
         !! barotropic correction carries `(u0 + du)*h_face(new donor)`, not `flux0 + du*h_face`,
         !! which jumps by `u0*(h_new - h_old)` at the flip and can leave the solve with no root
         !! (a wrong-sign layer transport, and an O(eta) layer/barotropic free-surface mismatch at
         !! thickness jumps). Newton is bracketed by bisection (MOM6 `zonal_flux_adjust`). Default
         !! `.true.` (MOM6 behaviour); `.false.` restores the historical discontinuous model.
         !! Ignored by the wet/dry single-step form.
   end type ocean_continuity_config_t
   type :: ocean_isopycnal_config_t
      !! `[ocean.isopycnal]`: grounding-stability controls for the
      !! Lagrangian (isopycnal-class, remap-free) vertical coordinate.
      !! Every knob here engages ONLY under sim_type='ocean' +
      !! VCOORD_LAGRANGIAN, so the whole group is bit-identical on every other
      !! vertical coordinate.  All are default-OFF except
      !! `pgf_skip_nonoverlap`, which is a correctness fix and defaults ON.
      real(wp) :: angstrom_h = 0.0_wp
         !! Minimum-thickness floor (m) on the Lagrangian continuity h-update, the MOM6
         !! `GV%Angstrom_H` analogue applied as `max(h_new, Angstrom_H)`. `0.0` = off (floor loop
         !! skipped). A physical floor, not `H_DIV_EPS` (too small to bound 1/h) and not
         !! `H_VANISHED` (the skip/merge marker). Recommended run value 1e-3..1e-2 m. Not strictly
         !! conservative: injects up to `angstrom_h*areaT` per floored layer-cell (zero on
         !! non-grounding steps). Tracer content is kept and `c` is diluted, except an overdrawn
         !! cell (`h_new <= H_DIV_EPS`) keeps `c`. Not yet supported with `[ocean.vmix]
         !! dt_tracer_advect_ratio > 1`; `validate_config` refuses it unless `conservative_floor`
         !! is on.
      logical :: reset_vanished_u = .false.
         !! Phase 2: zero the face velocity of a layer vanished on BOTH
         !! adjacent cells (a massless layer carries no independent momentum).
      logical :: cfl_ignore_vanished = .false.
         !! Phase 3: exclude vanished layers from the console MaxCFL / panic /
         !! CFL truncation so a thin-layer velocity spike cannot falsely abort.
      logical :: conservative_floor = .false.
         !! Conservative minimum-thickness mode.  When `.true.` (requires
         !! `angstrom_h > 0` and VCOORD_LAGRANGIAN — fail-loud otherwise) the
         !! non-conservative `max(h, angstrom_h)` injection is REPLACED by a
         !! per-column conservative borrow: a sub-floor layer's deficit is taken
         !! from the surplus layers of the same column, so total thickness,
         !! momentum, and every tracer mass are preserved to round-off and the
         !! result is independent of the floor value.  Fires only where a layer
         !! is below floor; a strict no-op elsewhere (isopycnals not pinned).
         !! Default `.false.` ⇒ the legacy injecting floor ⇒ bit-identical.
      logical :: pgf_skip_nonoverlap = .true.
         !! Grounded-layer PGF gate. **Default ON**: a correctness fix, bit-identical everywhere
         !! except VCOORD_LAGRANGIAN, the only coordinate it applies under. The two-point face PGF
         !! cancels at rest only while the abutting layer centres share a z-interval with ambient
         !! density `rho_layer`. A layer grounded on sloping topography breaks that and gives a
         !! spurious acceleration on a motionless ocean. When `.true.` the face PGF is zeroed where
         !! the layer's z-extents do not overlap in the two columns AND the layer sits at the
         !! `angstrom_h` floor on one side (`<= 2*max(angstrom_h, H_VANISHED)`). Non-overlap alone
         !! is not enough (it would break PGF-work/PE exchange). Covers `mont`, `fv_lite`,
         !! `fv_wright`, `fv_mom6`; `gprime` warns. Set `.false.` for the pre-fix behaviour.
      logical :: check_h_positive = .false.
         !! DEBUG GUARD (vcoord-agnostic despite living in this group): abort on
         !! the FIRST negative `h_layer`, naming the pipeline stage that wrote
         !! it plus the offending `(i,j,k)` and that column's full profile.
         !! Without it a negative thickness is only visible later and elsewhere
         !! — as a NaN in the console stats, or as an hourly diagnostic minimum
         !! — by which point the producing kernel is unidentifiable.
         !! Costs one device-side min-reduction over `h_layer` per instrumented
         !! stage (~6% of an outer step at 600x600x50); no H<-D traffic on the
         !! healthy path. Default `.false.` ⇒ not called ⇒ bit-identical.
   end type ocean_isopycnal_config_t
   type :: ocean_topo_config_t
      !! Basin geometry + surface-forcing setup.  Despite the name,
      !! this carries forcing knobs (wind_config / taux_magnitude)
      !! and Coriolis tilt (beta / y_ref) alongside the bathymetry
      !! profile, because all of them live in the same logical
      !! "set up the box and what's pushing it" slot at init — the
      !! `[ocean.topo]` block is read once before the IC is
      !! seeded.  This grouping is settled (reviewed 2026-05-27);
      !! the `form` knob in `[ocean.coriolis]` is the *scheme*
      !! selector (Sadourny vs HK), distinct from the `beta`/`y_ref`
      !! *parameters* here.
      character(len=16) :: topo_config = "flat"
         !! Bathymetry profile selector: "flat", "spoon", "benchmark", etc.
      real(wp) :: max_depth = 2000.0_wp
         !! Basin maximum depth (m).  Used by spoon bathymetry and
         !! as the uniform depth for `topo_config="flat"`.
      real(wp) :: edge_depth = 100.0_wp
         !! Edge depth (m) for spoon bathymetry.  MOM6 default 100 m.
      real(wp) :: slope_scale = 400000.0_wp
         !! Exponential decay scale (m) for spoon bathymetry.  MOM6
         !! default TOPOG_SLOPE_SCALE = 400 km.
      real(wp) :: nl_continent_amp = 1.0_wp
         !! Continent amplitude for topo_config="neverworld2": scales
         !! the continent/ridge terms of the Neverworld2 basin (1.0 =
         !! full continents, 0.0 = aquaplanet with the southern channel
         !! only).  MOM6 NL_CONTINENT_AMP default 1.0.
      real(wp) :: nl_roughness_amp = 0.05_wp
         !! Roughness amplitude for topo_config="neverworld2": amplitude
         !! of the wavy bathymetry signal.  MOM6 NL_ROUGHNESS_AMP default
         !! 0.05.
      real(wp) :: nl_min_depth = 500.0_wp
         !! Minimum-depth floor (m) for topo_config="neverworld2"
         !! (MOM6 MINIMUM_DEPTH analogue).  The fractional-depth formula
         !! drives the depth to 0 (land) at the continent/wall cells; the
         !! C-grid dyn-core has no robust wet/dry path yet, so true land +
         !! the resulting sub-metre surface layers blow up.  Flooring to
         !! `nl_min_depth` keeps the basin all-wet (continents become
         !! shallow steering shelves) and stable.  Lower = stronger
         !! topographic steering but thinner layers (nl_min_depth/nz).
      character(len=16) :: wind_config = "constant"
         !! Surface wind-stress dispatch: "constant" (uniform tau_x/y
         !! from `wind_stress_x/y`) or "2gyre" (MOM6 sinusoidal).
      real(wp) :: taux_magnitude = 0.1_wp
         !! Peak zonal wind stress (Pa) for wind_config = "2gyre".
         !! MOM6 TAUX_MAGNITUDE default.
      real(wp) :: coriolis_beta = 0.0_wp
         !! Meridional gradient of f (s⁻¹ m⁻¹).  0 = f-plane (uses
         !! `cfg%coriolis_f` as a uniform value); non-zero engages
         !! `set_beta_plane` with f₀ = coriolis_f.
      real(wp) :: coriolis_y_ref = 0.0_wp
         !! Reference y-coordinate (m) at which f = coriolis_f under
         !! the beta-plane: f(y) = coriolis_f + beta*(y - y_ref).
      real(wp) :: x_origin = 0.0_wp
         !! Absolute x-coordinate (m) of the domain's WEST edge, for the
         !! formula bathymetries whose published formula is written in an
         !! absolute coordinate frame rather than a domain-relative one.
         !! Read ONLY by `topo_config="isomip_plus"`, whose bedrock
         !! polynomial is a function of the MISMIP+ `x` that runs from the
         !! ice divide at 0, while the ISOMIP+ *ocean* box starts at
         !! `x = 320 km` (Asay-Davis et al. 2016, Table 3 `x0`).  Default
         !! `0` ⇒ the model's own `x = 0` west edge ⇒ bit-identical for
         !! every other `topo_config`.
   end type ocean_topo_config_t
   type :: ocean_ic_config_t
      !! Initial-condition overlay + EOS reference state.  Drives
      !! the analytical configurations (eady-front, geostrophic-
      !! adjustment, …) plus the linear-EOS reference values that
      !! the rest of the ocean dyn step reads.
      character(len=32) :: ic_config = ""
         !! IC overlay tag.  "" (default) keeps the analytical T(z)
         !! + zero-velocity IC.  "eady" runs the Eady-front overlay;
         !! "geostrophic_adjustment" drops a Gaussian SSH bump on an
         !! f-plane; "baroclinic_jet" runs the two-layer reduced-gravity
         !! baroclinic-instability jet (SIM_DETAILS.md §5);
         !! "balanced_vortex" seeds an isolated, geostrophically (or
         !! gradient-wind) balanced warm/cold-core vortex (`vortex_*`).
      real(wp) :: alpha_T = 1.7e-4_wp
         !! Linear-EOS thermal-expansion coefficient, **DIMENSIONAL**
         !! (kg/m³ per °C) — see `beta_S` for the conversion from the
         !! fractional 1/°C coefficient most protocols quote.
      real(wp) :: beta_S = 7.6e-4_wp
         !! Linear-EOS haline contraction coefficient, **DIMENSIONAL** (kg/m^3 per PSU).
         !! UNITS TRAP. The linear EOS is the density-anomaly form
         !! `rho = rho_0 + beta_S*(S - S_ref) - alpha_T*(T - T_ref)`, so `alpha_T`/`beta_S` carry
         !! kg/m^3 per unit T/S. Fractional coefficients (`rho = rho_0*(1 - alpha*(T - T_ref) +
         !! beta*(S - S_ref))`, as ISOMIP+ quotes, Asay-Davis et al. 2016) convert by
         !! `alpha_T = rho_0*alpha` and `beta_S = rho_0*beta`. Feeding fractional values straight
         !! in under-states the density response by ~1000x.
      real(wp) :: T_ref = 10.0_wp
         !! Linear-EOS reference temperature (°C) — the T at which the
         !! thermal anomaly term vanishes.
      real(wp) :: S_ref = 35.0_wp
         !! Linear-EOS reference salinity (PSU) — the S at which the
         !! haline anomaly term vanishes.
      real(wp) :: rho_0 = 1035.0_wp
         !! Reference density (kg/m³) for the linear EOS and Boussinesq
         !! PGF — the density at `(T_ref, S_ref)`.
      real(wp) :: layer_rho_init(MAX_OCEAN_LAYER_RHO_INIT) = -1.0_wp
         !! Per-layer initial density (kg/m³), `k=1` bed → `k=nz`
         !! surface, mirroring MOM6's `COORD_CONFIG="gprime"` IC.  Any
         !! positive value bypasses the EOS-derived init and writes the
         !! user-specified densities straight into `ms%rho_layer` at the
         !! end of `ocean_state_seed_from_cfg`.  Count of non-sentinel
         !! (>= 0) entries must equal `nz_layers`.  Default `-1.0`
         !! sentinel ⇒ existing init path (bit-identical).
      real(wp) :: rho_lightest = -1.0_wp
         !! Linear density-range IC — MOM6 `COORD_CONFIG="linear"`
         !! analogue.  When `>= 0`, generates `nz_layers` linearly-spaced
         !! layer densities spanning `[rho_lightest, rho_lightest +
         !! rho_range]` and writes them into `ms%rho_layer` (bed `k=1`
         !! heaviest → surface `k=nz` lightest), reusing the
         !! `layer_rho_init` write path — so the column scales by just
         !! bumping `nz_layers`, no hand-listed densities.  Mutually
         !! exclusive with `layer_rho_init`.  Default `-1.0` sentinel ⇒
         !! off (bit-identical).
      real(wp) :: rho_range = 2.0_wp
         !! Linear density-range IC: total top-to-bottom density contrast
         !! (kg/m³), MOM6 `DENSITY_RANGE` (default 2.0).  Read only when
         !! `rho_lightest >= 0`.
      real(wp) :: eady_dT_dy = -2.0e-5_wp
         !! Meridional gradient of T (°C/m) for the Eady IC.
      real(wp) :: eady_dT_dz = 0.01_wp
         !! Vertical stratification (°C/m) for the Eady IC.
      real(wp) :: eady_T_ref = 10.0_wp
         !! Reference temperature (°C) for the Eady IC at z=0, y=y_mid.
      real(wp) :: eady_pert_amp = 1.0e-3_wp
         !! Amplitude (°C) of the random temperature perturbation
         !! seeded into the Eady IC to break symmetry.
      integer :: eady_pert_seed = 12345
         !! RNG seed for the Eady IC perturbation.
      real(wp) :: perturb_temp_amp = 0.0_wp
         !! Cold-start temperature perturbation amplitude (K), any IC: each wet, live cell gets
         !! `amp * r(i_global, j_global, k, perturb_seed)`, `r` in (-1, 1) a pure integer hash of
         !! the GLOBAL indices (identical on any decomposition and on CPU/GPU). `0` (default) =
         !! off, bit-identical. Builds ensemble members that differ only by round-off-sized noise.
         !! Applied after the IC seed and any staged initial state (`stage_tracer`/`stage_h`).
      integer :: perturb_seed = 0
         !! Seed of the `perturb_temp_amp` hash (different seeds give independent fields).
      real(wp) :: ga_eta_amp = 1.0_wp
         !! Geostrophic-adjustment IC: amplitude (m) of the Gaussian
         !! SSH bump.
      real(wp) :: ga_length_scale = 50000.0_wp
         !! Geostrophic-adjustment IC: e-folding scale (m) of the
         !! Gaussian SSH bump.
      real(wp) :: ga_x_center = -1.0_wp
         !! x-coordinate (m) of the bump centre.  Negative ⇒ auto
         !! (basin midpoint).
      real(wp) :: ga_y_center = -1.0_wp
         !! y-coordinate (m) of the bump centre.  Negative ⇒ auto
         !! (basin midpoint).
      real(wp) :: jet_half_width = 40000.0_wp
         !! Baroclinic-jet IC (`ic_config="baroclinic_jet"`): tanh jet
         !! half-width L (m).  Spec "tuned" default 40 km; the Julia-
         !! faithful case uses 100 km.  Read only for the baroclinic-jet IC.
      real(wp) :: interface_amp = 200.0_wp
         !! Baroclinic-jet IC: interface displacement amplitude Δξ (m).
         !! Spec "tuned" default 200 m; faithful uses 100 m.
      real(wp) :: pert_amp_frac = 0.2_wp
         !! Baroclinic-jet IC: front-localised meander amplitude as a
         !! fraction of Δξ (`A_pert = pert_amp_frac·Δξ`).  Spec default 0.2.
      integer :: pert_nx = 3
         !! Baroclinic-jet IC: zonal perturbation wavenumber (integer number
         !! of wavelengths across the periodic domain).  Integer so the
         !! analytic x-continuation wraps exactly (`k_x·L_x = 2π·pert_nx`).
         !! Spec default 3.
      real(wp) :: upper_layer_rest = 500.0_wp
         !! Baroclinic-jet IC: rest thickness of the upper (surface, k=2)
         !! layer H₁ (m).  The lower (bed, k=1) rest thickness is
         !! `max_depth − upper_layer_rest`.  Spec §4 default 500 m
         !! (H₂ = 1500 m over the 2000 m column).
      real(wp) :: vortex_x0 = -1.0_wp
         !! Balanced-vortex IC (`ic_config="balanced_vortex"`): x of the
         !! vortex centre (m, cartesian grid units).  Negative => auto
         !! (domain centre).
      real(wp) :: vortex_y0 = -1.0_wp
         !! Balanced-vortex IC: y of the vortex centre (m).  Negative =>
         !! auto (domain centre).
      real(wp) :: vortex_radius = 50000.0_wp
         !! Balanced-vortex IC: Gaussian e-folding radius R (m) of the
         !! temperature anomaly, `exp(-r^2/R^2)`.  Must be >= 3 dx.
      real(wp) :: vortex_hv = 800.0_wp
         !! Balanced-vortex IC: vertical e-folding scale Hv (m) of the
         !! anomaly from the surface, `exp(-depth^2/Hv^2)`.
      real(wp) :: vortex_dT = 1.0_wp
         !! Balanced-vortex IC: peak temperature anomaly at the surface
         !! centre (degC).  Positive = warm core (anticyclone in the
         !! northern hemisphere), negative = cold core (cyclone).
      real(wp) :: vortex_T_surf = 20.0_wp
         !! Balanced-vortex IC: background temperature (degC) at z = 0.
      real(wp) :: vortex_dT_dz = 2.0e-3_wp
         !! Balanced-vortex IC: background stratification dT/dz (degC/m,
         !! z positive up, so a positive value is warmer toward the
         !! surface -- the same sign convention as `eady_dT_dz`).
      character(len=16) :: vortex_balance = "geostrophic"
         !! Balanced-vortex IC: "geostrophic" (f v = d(phi)/dx, f u =
         !! -d(phi)/dy) or "gradient" (adds the cyclostrophic term
         !! v^2/r + f v = d(phi)/dr; fails loud where no real root exists),
         !! or "none" (same density + SSH, zero velocity: the unbalanced
         !! start of the geostrophic-adjustment problem).
   end type ocean_ic_config_t
   type :: ocean_zinit_config_t
      !! Z-level T/S initial-condition overlay (`[ocean.zinit]`,
      !! capability A2).  Reads pre-regridded T/S from a model-grid
      !! NetCDF and interpolates linearly in depth onto the seeded
      !! layer-centre depths, overwriting any analytical T/S.  All
      !! defaults preserve bit-identity: `enable = .false.` is a no-op.
      !! Design + MOM6 divergences: `local_archive/specs/a2_zinit_spec.md`.
      logical :: enable = .false.
         !! Master switch.  Default `.false.` keeps the analytical IC.
         !! Requires `RDB_ENABLE_NETCDF=ON` at build time (the overlay
         !! lives in the NetCDF-gated `rdb_ocean_z_init`, including the
         !! `source = "linear"` path, which opens nothing).
      character(len=32) :: source = "file"
         !! Source of the T(z)/S(z) profile. `"file"` (default): pre-regridded NetCDF named by
         !! `file`, interpolated linearly in depth. `"linear"`: analytic affine profiles
         !! `T(z) = lin_t_ref + lin_dt_dz*z`, `S(z) = lin_s_ref + lin_ds_dz*z` at each layer
         !! centre's geopotential depth; no file, and defined on ghosts and land too. Use this for
         !! an idealised sloping-lid cavity: `[tracer] T_init_surface`/`T_init_bottom` is linear in
         !! layer index, so under a tilted lid the column is not at rest.
      character(len=16) :: input_convention = "pot_prac"
         !! What the `source = "file"` T/S variables hold. `"pot_prac"` (default): potential
         !! temperature (degC) and practical salinity, as WOA `ptemp`/`salt`. Under `[ocean.eos]
         !! ts_convention = "cons_abs"` they are converted on the host after depth interpolation:
         !! SA = sr_from_sp(SP) first, then CT = ct_from_pt(SA, theta) (IOC/SCOR/IAPSO 2010;
         !! McDougall & Barker 2011), with Reference Salinity used as Absolute Salinity.
         !! `"cons_abs"`: the file already holds CT/SA; read as is. Refused fail-loud under a
         !! `pot_prac` model. Dry-column `land_fill_t/s` and the `source = "linear"` profile are
         !! always in the MODEL convention and never converted.
      character(len=256) :: file = ""
         !! Path to the model-grid T/S NetCDF (dims x/y/z; vars
         !! temp/salt/z_src with the documented name-fallbacks).
      character(len=32) :: t_var = ""
         !! Temperature variable-name override; "" tries temp/T/temperature.
      character(len=32) :: s_var = ""
         !! Salinity variable-name override; "" tries salt/S/salinity.
      character(len=32) :: z_var = ""
         !! Source-axis variable-name override; "" tries z_src/z/depth/lev.
      real(wp) :: land_fill_t = 10.0_wp
         !! Fallback temperature (°C) written to dry (wet_mask <= 0) columns.
      real(wp) :: land_fill_s = 35.0_wp
         !! Fallback salinity (PSU) written to dry (wet_mask <= 0) columns.
         !! `source = "file"` only — the analytic path has a value
         !! everywhere and uses it.
      real(wp) :: lin_t_ref = 0.0_wp
         !! `source = "linear"`: temperature (degC) at the `z = 0` datum.
      real(wp) :: lin_dt_dz = 0.0_wp
         !! `source = "linear"`: `dT/dz` (degC/m) with **z positive UP**
         !! — the same convention as `[ocean.ic] eady_dT_dz`.  A
         !! thermally STABLE column has `lin_dt_dz > 0` (warm on top).
         !! `0` (the default) is a uniform column.
      real(wp) :: lin_s_ref = 35.0_wp
         !! `source = "linear"`: salinity (PSU) at the `z = 0` datum.
      real(wp) :: lin_ds_dz = 0.0_wp
         !! `source = "linear"`: `dS/dz` (PSU/m) with **z positive UP**.
         !! Note the polarity is the INVERSE of temperature's: salty
         !! water belongs at the bed, so a halinely STABLE column has
         !! `lin_ds_dz < 0`.  `0` (the default) is a uniform column.
   end type ocean_zinit_config_t
   type :: ocean_data_config_t
      !! `[ocean.data]`: the shared time-varying NetCDF input reader
      !! (`rdb_ocean_data_input`, PR-14).  Deliberately two knobs — this
      !! group carries NO per-field entries.  Registration is
      !! programmatic: each consumer (surface forcing, OBC segments,
      !! sponge targets, tidal-mixing maps, ...) calls
      !! `ocean_data_input_register_2d/_3d` from its OWN input group
      !! at setup and gets back an opaque `id`.  A field never appears
      !! here.  Zero registered fields on every shipped input today
      !! ⇒ `ocean_data_input_update_all` is a no-op ⇒ bit-identical.
      integer :: max_fields = 32
         !! Size of the reader's field registry.  A free slot costs one
         !! descriptor, no field storage.  An OM3 input registers 15, the
         !! slab's reference fluxes 2 more.  A registration beyond
         !! this is a fail-loud abort (`max_fields >= 1` is enforced by
         !! the schema `min=1`).
      logical :: verbose = .false.
         !! Log every bracket advance (field, record pair, weight, model
         !! time) via `logger%info`.  Default off — quiet per-step path.
   end type ocean_data_config_t
   type :: dataovr_entry_config_t
      !! One file-driven surface-forcing tag in `[ocean.dataovr]`.
      !! A blank `file` means "this tag is not file-driven" — the slot
      !! keeps whatever the configure-time scalar/formula path seeded.
      character(len=256) :: file = ""
         !! Path to the pre-regridded `field(x, y, time)` NetCDF.  Blank
         !! ⇒ tag inactive.
      character(len=64) :: var = ""
         !! Variable name inside `file`.  Required when `file` is set —
         !! a blank `var` with a non-blank `file` is a fail-loud setup
         !! abort, never a guessed name.
      real(wp) :: scale = 1.0_wp
         !! Multiplied into the slab once at read (unit conversion).
      real(wp) :: add_offset = 0.0_wp
         !! Added after `scale`, once at read.
   end type dataovr_entry_config_t
   type :: ocean_dataovr_config_t
      !! `[ocean.dataovr]`: file-backed surface forcing. Binds time-varying NetCDF fields, through
      !! the shared reader (`[ocean.data]`), onto the surface stress and surface-flux slots.
      !! `enable = .false.` (default) registers nothing. The heat/freshwater tags write the
      !! surface-flux COMPONENT fields, not `Q_heat`/`Q_salt`, since `ocean_surface_flux_assemble`
      !! overwrites those every thermo step. They therefore require `[ocean.forcing]
      !! enable_components = true` (fail-loud otherwise). Sign conventions are inherited from the
      !! component slots: `evap <= 0`, `lprec >= 0`, both kg/m^2/s.
      logical :: enable = .false.
         !! Master switch.  Default off ⇒ no registration, bit-identical.
         !! Requires `RDB_ENABLE_NETCDF=ON` at build time.
      character(len=16) :: time_mode = "linear"
         !! Shared time-axis mode for every active tag: `linear`
         !! (interannual; out-of-range is an abort unless `oor_clamp`),
         !! `cyclic` (climatology wrapped through `cycle_period`), or
         !! `static` (record 1, read once).  Per-tag overrides are a
         !! documented v2 gap, not an oversight.
      real(wp) :: cycle_period = 0.0_wp
         !! Climatology period (s).  Required > 0 when
         !! `time_mode = "cyclic"`; ignored otherwise.
      real(wp) :: t_offset = 0.0_wp
         !! Added to the model time before the file-axis lookup (s) —
         !! shifts the model epoch onto the file's epoch.
      logical :: oor_clamp = .false.
         !! `.true.` clamps a query outside the file time axis to the
         !! end record (one warning); default `.false.` aborts.
      type(dataovr_entry_config_t) :: tau_x
         !! Zonal wind stress (Pa) -> `surface_stress%tau_x` (east faces).
      type(dataovr_entry_config_t) :: tau_y
         !! Meridional wind stress (Pa) -> `surface_stress%tau_y` (north faces).
      type(dataovr_entry_config_t) :: heat
         !! Net surface heat flux (W/m^2, positive down) ->
         !! `surface_flux%heat_added`.
      type(dataovr_entry_config_t) :: evap
         !! Evaporative mass flux (kg/m^2/s, <= 0) -> `surface_flux%evap`.
      type(dataovr_entry_config_t) :: lprec
         !! Liquid precipitation (kg/m^2/s, >= 0) -> `surface_flux%lprec`.
      type(dataovr_entry_config_t) :: salt
         !! Surface salt flux (g salt/m^2/s, positive salinifies) ->
         !! `surface_flux%salt_flux`.
      type(dataovr_entry_config_t) :: lrunoff
         !! Liquid runoff mass flux (kg/m^2/s, >= 0, INTO the ocean) ->
         !! `surface_flux%lrunoff`.  Already on the model grid, non-zero only on
         !! WET cells (a value on a land cell aborts); see
         !! `tools/om_runoff_to_model.f90`.  Needs `[ocean.forcing] freshwater`
         !! `"virtual"` or `"mass"` (inert, hence refused, under `"none"`).
      type(dataovr_entry_config_t) :: frunoff
         !! Frozen runoff / calving mass flux (kg/m^2/s, >= 0) ->
         !! `surface_flux%frunoff`, and its latent heat of fusion
         !! `q_fus_rof = -L_f*frunoff` is written alongside.  Same contract as `lrunoff`.
   end type ocean_dataovr_config_t

   type :: ocean_atm_forcing_config_t
      !! `[ocean.atm_forcing]`: JRA55-do-style prescribed atmospheric
      !! state (PR-C2c), read through nine `register_2d_filelist`
      !! instances and driving the bulk-flux-computed ocean/ice surface
      !! fluxes.  Default `enable = .false.` registers nothing ⇒
      !! bit-identical.  Field tags throughout are the 9 CMOR/JRA55-do
      !! names: `tas, huss, uas, vas, psl` (instantaneous states),
      !! `rlds, rsds, prra, prsn` (interval-mean fluxes).
      logical :: enable = .false.
         !! Master switch.
      character(len=16) :: source = "jra55do"
         !! Provider tag (currently only `"jra55do"` is implemented).
      character(len=256) :: filelist_tas = ""
         !! Path to a `tools/jra_filelist.py`-style one-file-per-line
         !! list for `tas` (air temperature). Blank = fail loud when
         !! `enable = .true.`.
      character(len=256) :: filelist_huss = ""
         !! Filelist for `huss` (specific humidity).
      character(len=256) :: filelist_uas = ""
         !! Filelist for `uas` (eastward 10 m wind).
      character(len=256) :: filelist_vas = ""
         !! Filelist for `vas` (northward 10 m wind).
      character(len=256) :: filelist_psl = ""
         !! Filelist for `psl` (sea-level pressure).
      character(len=256) :: filelist_rlds = ""
         !! Filelist for `rlds` (downwelling longwave).
      character(len=256) :: filelist_rsds = ""
         !! Filelist for `rsds` (downwelling shortwave, interval mean).
      character(len=256) :: filelist_prra = ""
         !! Filelist for `prra` (liquid precipitation rate).
      character(len=256) :: filelist_prsn = ""
         !! Filelist for `prsn` (frozen precipitation rate).
      character(len=64) :: var_tas = "tas"
         !! Variable name inside the `tas` filelist's files.
      character(len=64) :: var_huss = "huss"
         !! Variable name inside the `huss` filelist's files.
      character(len=64) :: var_uas = "uas"
         !! Variable name inside the `uas` filelist's files.
      character(len=64) :: var_vas = "vas"
         !! Variable name inside the `vas` filelist's files.
      character(len=64) :: var_psl = "psl"
         !! Variable name inside the `psl` filelist's files.
      character(len=64) :: var_rlds = "rlds"
         !! Variable name inside the `rlds` filelist's files.
      character(len=64) :: var_rsds = "rsds"
         !! Variable name inside the `rsds` filelist's files.
      character(len=64) :: var_prra = "prra"
         !! Variable name inside the `prra` filelist's files.
      character(len=64) :: var_prsn = "prsn"
         !! Variable name inside the `prsn` filelist's files.
      character(len=16) :: time_mode = "interannual"
         !! `"interannual"` (default) or `"repeat_year"` (RYF), passed
         !! straight to `register_2d_filelist`.
      character(len=32) :: ryf_start_date = "1990-05-01"
         !! RYF window start date (`time_mode = "repeat_year"` only).
      real(wp) :: ryf_period_days = 365.0_wp
         !! RYF window length in days (`time_mode = "repeat_year"` only).
      character(len=16) :: states_regrid = "bilinear"
         !! Horizontal regrid for the instantaneous states (`tas, huss,
         !! uas, vas, psl`). Only `"bilinear"` is implemented; a
         !! patch-recovery option is not offered.
      character(len=16) :: fluxes_regrid = "conservative"
         !! Horizontal regrid for the interval-mean fluxes (`rlds, rsds,
         !! prra, prsn`): `"conservative"` (default) or `"bilinear"`.
      character(len=16) :: sw_interp = "coszen"
         !! `"coszen"` (default): hold the shortwave record constant
         !! over its interval and modulate by a diurnal cosine-zenith
         !! factor. `"linear"`: plain time-blend like every other flux
         !! (disables the hold + the coszen kernel).
      real(wp) :: sw_offset_s = 5400.0_wp
         !! Time offset (s) ADDED to the `rsds` query time before the
         !! bracket search (`sw_interp = "coszen"`): half the 3-hour
         !! bucket, so a model time inside bucket `[3k h, 3k h + 3 h)`
         !! finds the record stamped at that bucket's CENTRE (JRA55-do
         !! stamps its interval means 01:30, 04:30, ...).
      integer :: orb_year = 1990
         !! Orbital-parameter year, reserved for a future Berger (1978)
         !! upgrade. The v1 coszen kernel uses the fixed Spencer (1971)
         !! Fourier-fit coefficients, so a non-default value is refused
         !! at configure rather than silently ignored.
      logical :: wind_relative = .true.
         !! Subtract the ocean surface current from the atmospheric wind
         !! before computing the bulk-flux relative wind speed.
      real(wp) :: ocean_albedo = 0.066_wp
         !! Ocean surface shortwave albedo (Large & Yeager 2009).
      logical :: verbose = .false.
         !! Log every bracket advance of the 9 underlying readers.
   end type ocean_atm_forcing_config_t

   type :: ocean_atm_slab_config_t
      !! `[ocean.atm_slab]`: one well-mixed layer of air of constant height
      !! over every cell, with a prognostic temperature and humidity that
      !! stand in for the file `tas`/`huss` (`rdb_atm_slab`).  Default
      !! `enable = .false.` allocates nothing => bit-identical.
      logical :: enable = .false.
         !! Master switch.  Needs `[ocean.atm_forcing] enable`.
      real(wp) :: height = 2000.0_wp
         !! Height of the layer (m), constant in space and time. Without a
         !! reference the slab settles off the file air by about
         !! `flux * relax_time / (rho * height)`, so a thin layer needs
         !! `flux_reference = "file"`.
      real(wp) :: relax_time = 21600.0_wp
         !! Relaxation time (s) towards the file `tas`/`huss`.  0 holds the
         !! slab at the file values: the prescribed atmosphere, bit for bit.
      logical :: advection = .true.
         !! Carry the slab with the file 10 m wind.  Needs `nghost >= 2`.
      real(wp) :: wind_max = 60.0_wp
         !! Largest wind speed (m/s) the advection sub-steps are sized for.  A
         !! stronger wind on any cell stops the run.
      logical :: condensation = .true.
         !! Remove humidity above saturation and warm the slab by its latent
         !! heat.  The water is a diagnostic; it is not added to the rain.
      character(len=8) :: flux_reference = "none"
         !! `"none"`: the slab receives the whole surface flux. `"file"`: it
         !! receives the flux minus the reference in `shf_ref_file` and
         !! `evap_ref_file` (`rdb_atm_slab_input`).
      character(len=256) :: shf_ref_file = ""
         !! Model-grid NetCDF file of the reference sensible heat (W/m^2, +
         !! upward, cell mean over water and ice), as `aslab_shf`.
      character(len=256) :: evap_ref_file = ""
         !! The same for the reference vapour flux (kg/m^2/s, + upward), as
         !! `aslab_evap`; may be the file of the sensible heat.
      character(len=64) :: shf_ref_var = "aslab_shf"
         !! Variable of `shf_ref_file`, `(x, y, time)`.
      character(len=64) :: evap_ref_var = "aslab_evap"
         !! Variable of `evap_ref_file`, `(x, y, time)`.
      character(len=16) :: ref_time_mode = "linear"
         !! `"linear"`: records read at their dates. `"cyclic"`: one year of
         !! records, repeated by calendar date. `"static"`: record 1 throughout.
   end type ocean_atm_slab_config_t

   type :: ocean_diag_config_t
      logical :: enabled = .true.
         !! Enable per-step diag-manager hook in driver_run_ocean.
      character(len=256) :: filename = "ocean_diag"
         !! Output file basename — `output_rank_filename` appends the
         !! per-rank suffix.  Final path:
         !! `<output_dir>/<filename>_rank_NNNNNN.nc`.  A warm restart
         !! writes `<filename>_from_step<SSSSSSSS>_rank_NNNNNN.nc` instead
         !! (the step it resumed from), and is refused when that holds output.
      real(wp) :: dt_out = 3600.0_wp
         !! Cadence (s) at which the diag manager fires every variable's
         !! time op (INSTANT writes, MEAN flushes the accumulator, etc.).
      character(len=8) :: default_cadence = "dt_out"
         !! Cadence of the diagnostics that name none in `diags`: `"dt_out"`
         !! (default, a fixed length) or `"monthly"` (calendar months of the
         !! model's proleptic-Gregorian calendar; needs `[time] start_date`,
         !! `dt_out` is then unused).
      character(len=16) :: vgrid = "layer"
         !! Default output vertical grid for layer-shaped diags: "layer"
         !! (native `nz_ml` layers, default), "z_fixed" (conservative remap
         !! to `z_levels`), "sigma" (terrain-following, `sigma_levels`),
         !! "zstar" (SSH-tracking, `zstar_levels`), or "density" (isopycnal
         !! bins, `rho_levels` — requires `n_rho_levels > 0`, strictly
         !! increasing).  Per-diagnostic overrides via the `diags` list
         !! `:layer/z/sigma/zstar/density` attribute.
      real(wp) :: z_levels(MAX_OCEAN_DIAG_Z_LEVELS) = -1.0_wp
         !! Output z-levels (m, positive downward) when vgrid = "z_fixed".
      integer :: n_z_levels = 0
         !! Number of entries used in z_levels (0 = none).
      real(wp) :: sigma_levels(MAX_OCEAN_DIAG_Z_LEVELS) = -1.0_wp
         !! Output sigma levels — cumulative fractions (0..1, shallow->deep)
         !! when sigma output is used.  Empty => auto-generate `nz_ml`
         !! uniform fractions.
      integer :: n_sigma_levels = 0
         !! Number of entries used in sigma_levels (0 = auto-uniform).
      real(wp) :: zstar_levels(MAX_OCEAN_DIAG_Z_LEVELS) = -1.0_wp
         !! Output z* reference interface depths (m, positive-down,
         !! shallow->deep; deepest = H_ref) when z* output is used.  Empty =>
         !! auto-generate `nz_ml` uniform depths (== sigma; supply a
         !! non-uniform reference for z* to differ).
      integer :: n_zstar_levels = 0
         !! Number of entries used in zstar_levels (0 = auto-uniform).
      real(wp) :: rho_levels(MAX_OCEAN_DIAG_Z_LEVELS) = -1.0_wp
         !! Output target potential-density bin edges (kg/m^3, strictly
         !! increasing, light->dense) when vgrid = "density".  No auto-fill —
         !! `validate_config` requires `n_rho_levels > 0` whenever the
         !! density vgrid is selected (globally or per-diagnostic).
      integer :: n_rho_levels = 0
         !! Number of entries used in rho_levels (0 = none).
      logical :: mask_vanished_layers = .false.
         !! When `.true.`, remapped (non-layer) diagnostics fill target cells
         !! that overlap no water (below-bottom / pinched-out in a shallow
         !! column) with a missing sentinel and tag the NetCDF variable with
         !! `_FillValue` / `missing_value`.  Default `.false.` => those cells
         !! read 0 (bit-identical to the legacy writer).
      logical :: reproducing_sums = .true.
         !! When `.true.` (default), the console-conservation totals (Mass/KE/Salt/Heat, sea-ice
         !! area) and the salt/heat budget terms use order-invariant extended-fixed-point (EFP)
         !! summation (`rdb_efp`) instead of plain FP reduction, so the console is identical on
         !! every rank count and reduction order. Only diagnostic TEXT changes, not the trajectory.
         !! `.false.` restores the FP console, whose last digits depend on the decomposition. See
         !! `docs/CAPABILITIES_AND_LIMITATIONS.md` for the conservation contract (`EFP_MAX_RANKS`).
      character(len=16) :: output_precision = "double"
         !! Element width of the DIAGNOSTIC NetCDF data variables: `"double"` (default) or
         !! `"single"` (fp32, about half the bytes per frame, the main lever on diagnostic write
         !! cost). fp32 carries ~7 decimal digits, far below the discretisation error. Diagnostic
         !! stream only: restart files, console totals and checksums are always working precision,
         !! so a restart cannot be made lossy. The diag time coordinates also stay double. A
         !! byte-for-byte NetCDF regression baseline will not match a `"single"` file.
      character(len=16) :: diag_remap_scheme = "ppm"
         !! In-cell reconstruction for the conservative diagnostic vertical
         !! remap (z_fixed / density vgrids): "pcm", "plm", "ppm" (default),
         !! "ppm_h4", or "pqm".  All conserve the column integral; PPM is the
         !! accurate default (PCM stair-steps).  Inert when every diagnostic
         !! is on the native "layer" grid.
      character(len=512) :: diags = ""
         !! Unified diagnostic selection list: whitespace/comma-separated entries, each
         !! `name[:attr]...` with order-free colon attributes: `off` (skip it), a cadence `1h`/`6h`/
         !! `30m`/`1d` (output interval) or `monthly` (calendar months, needs `[time] start_date`),
         !! or an op `instant`/`mean`/`max`/`min` (time reduction).
         !! A `name` matching a canonical default applies its attributes (`:off` drops it); a name
         !! from the derived catalog (`rdb_ocean_diag_derived`) is added. Example:
         !! `"vorticity_z:1d  KE:off  temperature:6h:mean"`. Default empty leaves the canonical set
         !! unchanged. An unknown name fails loud at setup. Per-diagnostic `z*`/`sigma` vertical
         !! attributes are not yet supported; every diag uses the global `vgrid`.
   end type ocean_diag_config_t

   integer, parameter, public :: OBC_MAX_TIDAL_CFG = 8
      !! Maximum tidal constituents per edge in the [ocean.bc] input.
      !! Mirrors OBC_MAX_TIDAL_CONSTITUENTS in rdb_ocean_boundary_types.

   type :: ocean_bc_config_t
      !! Boundary-condition configuration read from `[ocean.bc]`.
      !! All defaults reproduce a closed-wall run — existing nmls that
      !! omit this block are bit-identical to prior behaviour.
      character(len=16) :: west = "wall"
         !! BC type string for the west  edge.  Recognised: "wall" (default),
         !! "open", "tidal", "clamped", "sponge", "chapman", "periodic".
         !! "tripolar_fold" is accepted on the NORTH edge only (Murray
         !! bipolar cap; requires grid_config="tripolar" + periodic w/e).
      character(len=16) :: east = "wall"
      character(len=16) :: south = "wall"
      character(len=16) :: north = "wall"

      ! Clamped Dirichlet values — per-edge, all default 0.
      real(wp) :: west_clamped_eta = 0.0_wp
      real(wp) :: east_clamped_eta = 0.0_wp
      real(wp) :: south_clamped_eta = 0.0_wp
      real(wp) :: north_clamped_eta = 0.0_wp
      real(wp) :: west_clamped_u = 0.0_wp
      real(wp) :: east_clamped_u = 0.0_wp
      real(wp) :: south_clamped_v = 0.0_wp
      real(wp) :: north_clamped_v = 0.0_wp

      ! Inflow tracer concentrations (per-edge; used as clamped_tracer
      ! for salinity index 1 and temperature index 2 by default).
      real(wp) :: west_inflow_S = 35.0_wp
      real(wp) :: west_inflow_T = 10.0_wp
      real(wp) :: east_inflow_S = 35.0_wp
      real(wp) :: east_inflow_T = 10.0_wp
      real(wp) :: south_inflow_S = 35.0_wp
      real(wp) :: south_inflow_T = 10.0_wp
      real(wp) :: north_inflow_S = 35.0_wp
      real(wp) :: north_inflow_T = 10.0_wp

      ! Sponge band — single set shared by whichever edge is OBC_SPONGE.
      integer  :: sponge_width = 0
         !! Number of cells in the sponge band.  0 disables the sponge.
      real(wp) :: sponge_strength = 0.0_wp
         !! Peak relaxation rate (1/s) at the outer face of the band.
      logical  :: sponge_relax_tracers = .false.
         !! When .true., extend the sponge relaxation to h_layer + tracers.
         !! Default .false. — preserves bit-identity of existing sponge runs.

      ! Open-edge tracer reservoir (§1, v2).
      real(wp) :: res_lscale_out = 0.0_wp
         !! Outflow reservoir length scale (m).  0 = feature disabled (v1
         !! sign-switch path unchanged).  Non-zero engages the implicit
         !! Marchesiello et al. 2001 reservoir on all open-ish edges.
      real(wp) :: res_lscale_in = 0.0_wp
         !! Inflow reservoir length scale (m).  0 = instantaneous inflow
         !! (T_data applied on inflow unconditionally — same as v1 for inflow
         !! direction when feature is active).

      ! Per-layer Orlanski radiation (§2, v2).
      character(len=16) :: radiation_scheme = "anomaly"
         !! "anomaly" (default) = v1 BT-mean + zero-gradient anomaly.
         !! "orlanski" = per-layer implicit-upwind radiation (Orlanski 1976).
      real(wp) :: orlanski_rx_max = 10.0_wp
         !! Clamp on the Orlanski nondimensional phase speed (grid cells / step).
      real(wp) :: orlanski_gamma = 1.0_wp
         !! Running-mean weight (0=full running mean, 1=instant; default=1).
      real(wp) :: nudge_tau_in = 0.0_wp
         !! Inflow nudging timescale (s, Marchesiello et al. 2001).  0 = off.
      real(wp) :: nudge_tau_out = 0.0_wp
         !! Outflow nudging timescale (s).  0 = off.

      ! Full Flather with exterior velocity (§4, v2).
      character(len=16) :: flather_form = "legacy"
         !! "legacy" (default) = v1 Flather (u_ext=0, no interior vel);
         !! "full"   = half-characteristic form (Flather 1976).
      real(wp) :: west_ext_u = 0.0_wp  !! Exterior barotropic u, west  (m/s).
      real(wp) :: east_ext_u = 0.0_wp  !! Exterior barotropic u, east  (m/s).
      real(wp) :: south_ext_v = 0.0_wp  !! Exterior barotropic v, south (m/s).
      real(wp) :: north_ext_v = 0.0_wp  !! Exterior barotropic v, north (m/s).

      ! Tidal constituents (west edge only in v1 — extend as needed).
      integer  :: west_n_tidal = 0
      real(wp) :: west_tidal_amp(OBC_MAX_TIDAL_CFG) = 0.0_wp
      real(wp) :: west_tidal_phase(OBC_MAX_TIDAL_CFG) = 0.0_wp
      real(wp) :: west_tidal_omega(OBC_MAX_TIDAL_CFG) = 0.0_wp
      integer  :: east_n_tidal = 0
      real(wp) :: east_tidal_amp(OBC_MAX_TIDAL_CFG) = 0.0_wp
      real(wp) :: east_tidal_phase(OBC_MAX_TIDAL_CFG) = 0.0_wp
      real(wp) :: east_tidal_omega(OBC_MAX_TIDAL_CFG) = 0.0_wp
      integer  :: south_n_tidal = 0
      real(wp) :: south_tidal_amp(OBC_MAX_TIDAL_CFG) = 0.0_wp
      real(wp) :: south_tidal_phase(OBC_MAX_TIDAL_CFG) = 0.0_wp
      real(wp) :: south_tidal_omega(OBC_MAX_TIDAL_CFG) = 0.0_wp
      integer  :: north_n_tidal = 0
      real(wp) :: north_tidal_amp(OBC_MAX_TIDAL_CFG) = 0.0_wp
      real(wp) :: north_tidal_phase(OBC_MAX_TIDAL_CFG) = 0.0_wp
      real(wp) :: north_tidal_omega(OBC_MAX_TIDAL_CFG) = 0.0_wp

      ! Tidal-OBC nodal/astronomical correction (capability C3).
      logical  :: obc_tidal_nodal = .false.
         !! Apply the 18.6-yr nodal factor `f_c` + equilibrium/nodal phase
         !! `(V_c + u_c)` to the open-boundary tidal elevation forcing, keeping
         !! the interior body tide and the boundary tide phase-consistent (same
         !! generator, same shared `[ocean.tides]` reference epoch).  Default
         !! .false. ⇒ legacy static-phase OBC sum (bit-identical).  When .true.
         !! the `*_tidal_phase` becomes a Greenwich phase LAG (subtracted).

      ! Solid-wall velocity masking (MOM6-faithful wall-ghost land fill).
      logical  :: mask_wall_velocity = .true.
         !! Zero the T-cell wet-mask in the ghost cells beyond every solid WALL edge at setup, so
         !! the derived C-grid face masks (`wet_u`/`wet_v`/`wet_q`) are 0 at the wall face and the
         !! per-stage `mask_layer_velocities` clears the wall-normal velocity. A solid wall must
         !! carry zero normal velocity. Only WALL edges are touched; periodic and open/OBC edges
         !! keep their values. Default `.true.`. `.false.` restores the pre-fix legacy answer for a
         !! closed-basin run; it also changes the continuity PPM mirror-h at the wall.
   end type ocean_bc_config_t

   type :: ocean_config_t
      !! All ocean-path knobs, nested by concern.  Parallel to the
      !! state composition pattern (`ocean_state%dyn`, `%vcoord`, etc.).
      !! Read-side: see the per-sub-nml blocks in `read_config`.
      !! Call-side: `cfg%ocean%bt%use_cont_type`,
      !! `cfg%ocean%pgf%form`, etc.
      type(ocean_grid_config_t)       :: grid
      type(ocean_coriolis_config_t)   :: coriolis
      type(ocean_thermo_config_t)     :: thermo
      type(ocean_forcing_config_t)    :: forcing
         !! Surface-flux component-set gate (`[ocean.forcing]`, PR-12).
         !! Default off ⇒ byte-identical.
      type(ocean_ice_config_t)        :: ice
         !! Sea-ice slot config (`[ocean.ice]`).  Default off ⇒
         !! byte-identical (PR 0 scaffold).
      type(ocean_ice_thermo_config_t) :: ice_thermo
         !! CICE-port thermo/ITD knobs (`[ocean.ice_thermo]`).
      type(ocean_ice_sw_config_t)     :: ice_sw
         !! CICE-port albedo knobs (`[ocean.ice_sw]`).
      type(ocean_ice_ridge_config_t)  :: ice_ridge
         !! CICE-port ridging/strength knobs (`[ocean.ice_ridge]`).
      type(ocean_ice_atm_config_t)    :: ice_atm
         !! CICE-port atmosphere boundary-layer knobs (`[ocean.ice_atm]`).
      type(ocean_ice_dyn_config_t)    :: ice_dyn
         !! CICE-port ice dynamics/transport knobs (`[ocean.ice_dyn]`).
      type(ocean_ice_fast_config_t)   :: ice_fast
         !! Landfast ice (`[ocean.ice_fast]`).  Default off => byte-identical.
      type(ocean_ice_frazil_config_t) :: ice_frazil
         !! Suspended frazil ice (`[ocean.ice_frazil]`).  Default off => byte-identical.
      type(ocean_ice_obc_config_t)    :: ice_obc
         !! Sea ice at open edges (`[ocean.ice_obc]`).  Default unset => byte-identical.
      type(ocean_obc_data_config_t)   :: obc_data
         !! The ocean at open edges, read from files (`[ocean.obc_data]`).  Default no file => byte-identical.
      type(ocean_ice_ic_config_t)     :: ice_ic
         !! Sea-ice initial-condition config (`[ocean.ice_ic]`, PR 24).
         !! Default `conc_config="zero"` ⇒ byte-identical.
      type(ocean_restore_config_t)    :: restore
      type(ocean_geothermal_config_t) :: geothermal
      type(ocean_sponge_config_t)     :: sponge
      type(ocean_tracers_config_t)    :: tracers
      type(ocean_wombatlite_config_t) :: wombatlite
         !! WOMBAT-lite biogeochemistry tracers (`[ocean.wombatlite]`). Default off.
      type(ocean_bt_config_t)         :: bt
      type(ocean_debug_config_t)      :: debug
         !! Forensic probes (`[ocean.debug]`).  Default all-off ⇒
         !! bit-identical.
      type(ocean_pgf_config_t)        :: pgf
      type(ocean_eos_config_t)        :: eos
      type(ocean_bdrag_config_t)      :: bdrag
      type(ocean_tdrag_config_t)      :: tdrag
         !! Ice-shelf TOP drag (`[ocean.tdrag]`).  Default off ⇒
         !! bit-identical.
      type(ocean_hdiff_config_t)      :: hdiff
         !! Along-coordinate tracer Laplacian (`[ocean.hdiff]`).
         !! Default `kappa_h = 0.0` ⇒ bit-identical.
      type(ocean_hvisc_config_t)      :: hvisc
      type(ocean_vmix_config_t)       :: vmix
      type(ocean_vdiff_config_t)      :: vdiff
      type(ocean_epbl_config_t)       :: epbl
      type(ocean_wave_speed_config_t) :: wavespeed
      type(ocean_foxkemper_config_t)  :: foxkemper
      type(ocean_kappa_shear_config_t) :: kshear
      type(ocean_slopes_config_t)     :: slopes
      type(ocean_gm_config_t)         :: gm
      type(ocean_redi_config_t)       :: redi
      type(ocean_varmix_config_t)     :: varmix
      type(ocean_meke_config_t)       :: meke
      type(ocean_tidal_mixing_config_t) :: tidal_mixing
      type(ocean_bbl_mixing_config_t) :: bbl_mixing
      type(ocean_conv_config_t)       :: conv
      type(ocean_porous_config_t)     :: porous
      type(ocean_ddiff_config_t)      :: ddiff
      type(ocean_tides_config_t)      :: tides
      type(ocean_psurf_config_t)      :: psurf
      type(ocean_cavity_dyn_config_t) :: cavity_dyn
         !! Static ice-shelf cavity geometry (`[ocean.cavity_dyn]`).
         !! Default-OFF ⇒ bit-identical.
      type(ocean_cavity_melt_config_t) :: cavity_melt
         !! Ice-shelf basal-melt thermodynamics
         !! (`[ocean.cavity_melt]`).  Default-OFF ⇒ bit-identical.
      type(ocean_continuity_config_t)  :: continuity
      type(ocean_isopycnal_config_t)   :: isopycnal
         !! Lagrangian grounding-stability controls (`[ocean.isopycnal]`).
         !! Default-OFF ⇒ bit-identical.
      type(ocean_topo_config_t)        :: topo
      type(ocean_ic_config_t)         :: ic
      type(ocean_zinit_config_t)      :: zinit
      type(ocean_data_config_t)       :: data
         !! Shared time-varying NetCDF input reader (`[ocean.data]`,
         !! PR-14).  Two knobs only — see `ocean_data_config_t`.
      type(ocean_dataovr_config_t)    :: dataovr
         !! File-backed surface forcing (`[ocean.dataovr]`, PR-15) —
         !! the first production consumer of `data`.  Default-OFF ⇒
         !! bit-identical.
      type(ocean_atm_slab_config_t) :: atm_slab
         !! Prognostic slab atmosphere (`[ocean.atm_slab]`).  Default-OFF.
      type(ocean_atm_forcing_config_t) :: atm_forcing
         !! JRA55-do-style prescribed atmospheric state
         !! (`[ocean.atm_forcing]`, PR-C2c).  Default-OFF ⇒
         !! bit-identical.
      type(bulk_flux_config_t)        :: bulk_flux
         !! Bulk-flux kernel configuration (`[ocean.bulk_flux]`).
         !! Default-OFF ⇒ bit-identical. `enable` is REQUIRED (set it
         !! explicitly) whenever `atm_forcing%enable` is on --
         !! `validate_config` refuses atm forcing without it.
      type(ocean_diag_config_t)       :: diag
      type(ocean_bc_config_t)         :: bc
         !! Open-boundary condition config (`[ocean.bc]`).
         !! All defaults = wall — existing nmls without this block are
         !! bit-identical to prior behaviour.
      type(ocean_wetdry_config_t)     :: wetdry
         !! Dynamic wetting/drying (`[ocean.wetdry]`).  Default off ⇒
         !! byte-identical.
      type(ocean_mpi_config_t)        :: mpi
         !! Multi-rank MPI debug / tuning controls (`[ocean.mpi]`).
         !! Default off ⇒ bit-identical.
   end type ocean_config_t

   type :: config_t
      !! Container for all runtime simulation parameters

      ! Simulation regime.  "ocean" (Arakawa C-grid + continuity-PPM) is
      ! the only regime this build ships — the coastal A-grid path was
      ! carved out into its own repository.  Retained as a knob so an
      ! existing input keeps parsing; validate_config rejects any other
      ! value.  See docs/ROADMAP_OCEAN.md.
      character(len=16) :: sim_type = "ocean"
         !! Simulation regime: "coastal" or "ocean"

      ! Grid parameters
      integer :: nx = 200
         !! Number of physical cells in x-direction
      integer :: ny = 1
         !! Number of physical cells in y-direction
      real(wp) :: dx = 1.0_wp
         !! Cell size in x-direction (m)
      real(wp) :: dy = 1.0_wp
         !! Cell size in y-direction (m)
      integer :: nghost = 3
         !! Number of ghost cells on each side. Default 3 (not 2): the continuity/tracer PPM
         !! reconstruction is a 5-point stencil, so a rank-seam donor needs two neighbours beyond
         !! itself, and full-order reconstruction at the seam needs three ghost columns. At
         !! `nghost = 2` the PPM edge fallback degrades seam faces to first order, which leaks
         !! structured tracers (uniform ones still conserve) and is invisible to the mass and salt
         !! closure gates. Single-rank runs are unaffected; the extra column costs a little memory.

      ! Time parameters
      real(wp) :: t_end = 1.0_wp
         !! Simulation end time, interpreted in `time_unit` (default s).
      real(wp) :: cfl = 0.45_wp
         !! CFL number for adaptive timestep
      real(wp) :: dt_max = 1.0e10_wp
         !! Maximum allowable timestep (s) — always in seconds, NOT
         !! affected by `time_unit`.  Timesteps are naturally short
         !! and CFL-bounded; writing them in `"day"` would force
         !! awkward fractional values.
      real(wp) :: dt_fixed = 0.0_wp
         !! Fixed timestep (s), 0 = adaptive CFL.  Same convention
         !! as `dt_max` — always seconds.
      integer :: cfl_interval = 1
         !! Recompute CFL timestep every N steps (1 = every step)
      character(len=32) :: start_date = ""
         !! `[time]`: proleptic-Gregorian calendar date the model
         !! clock's `t=0` corresponds to ("YYYY-MM-DD" or "YYYY-MM-DD
         !! hh:mm:ss"). Empty (the default) leaves `t` a plain relative
         !! clock -- bit-identical to every input shipped before this
         !! knob existed. Validated at `validate_config` (parsed via
         !! `rdb_calendar::parse_date`); consumed by the absolute-date
         !! forcing readers of later OM3 waves, not by anything in this
         !! wave.
      character(len=24) :: calendar = "gregorian"
         !! `[time]`: calendar backing `start_date`. Only proleptic
         !! Gregorian is implemented
         !! (`rdb_calendar::calendar_name_is_implemented` --
         !! gregorian/standard/proleptic_gregorian all mean the same day
         !! count here). `noleap`/`360_day` are not offered: the enum
         !! refuses them rather than silently aliasing them to Gregorian.
      character(len=8) :: time_unit = "s"
         !! Unit applied to the long-time fields: `t_end`,
         !! `status_interval` (logging cadence), `ocean_diag_dt_out`
         !! (diag-write cadence).  `dt_fixed` and `dt_max` stay in
         !! seconds — see their docstrings.  Read at input parse,
         !! then multiplied through so the rest of the code keeps
         !! using seconds internally.  Valid values: `"s"`, `"min"`,
         !! `"hr"`, `"day"`, `"year"`.  Year is 365.25 days (Julian,
         !! matches MOM6 / UDUNITS convention).  Default `"s"`
         !! preserves backward compatibility — every existing nml is
         !! bit-identical.

      ! Physics parameters
      real(wp) :: manning_n = 0.0_wp
         !! Manning roughness coefficient
      real(wp) :: wind_stress_x = 0.0_wp
         !! Surface wind stress in x-direction (Pa)
      real(wp) :: wind_stress_y = 0.0_wp
         !! Surface wind stress in y-direction (Pa)
      real(wp) :: coriolis_f = 0.0_wp
         !! Coriolis parameter f (1/s), typically 2*Omega*sin(lat)

      ! Output parameters
      logical :: output_to_file = .false.
         !! Enable file output (NetCDF snapshots)
      character(len=256) :: output_dir = "./output"
         !! Directory for output files
      real(wp) :: restart_interval = 0.0_wp
         !! Time between restart file writes (s), 0 = no restarts
      logical :: compress_output = .false.
         !! Enable deflate compression for NetCDF output (NetCDF4/HDF5)
      integer :: compress_level = 1
         !! Deflate compression level (1=fast, 9=max). 1 is usually optimal.
      logical :: use_io_server = .false.
         !! Dedicate one MPI rank per node as I/O server (MPI only)

      ! Output variable selection (multilayer)

      ! I/O file parameters
      character(len=256) :: bathymetry_file = ""
         !! Path to NetCDF bathymetry file (empty = flat bottom)
      character(len=256) :: restart_file = ""
         !! Path to restart file for warm start (empty = cold start)

      ! Nesting parameters

      ! Boundary parameters
      character(len=16) :: bc_west = "wall"
         !! West boundary: "wall", "open", "tidal", "nested"
      character(len=16) :: bc_east = "wall"
         !! East boundary: "wall", "open", "tidal", "nested"
      character(len=16) :: bc_south = "wall"
         !! South boundary: "wall", "open", "tidal", "nested"
      character(len=16) :: bc_north = "wall"
         !! North boundary: "wall", "open", "tidal", "nested"

      ! Tidal forcing parameters

      ! Multi-constituent tidal forcing
      integer :: n_tidal_constituents = 0
         !! Number of active tidal constituents (0 = use legacy single)
      real(wp) :: tidal_amp(MAX_TIDAL_CONSTITUENTS) = 0.0_wp
         !! Constituent amplitudes (m)
      real(wp) :: tidal_phase(MAX_TIDAL_CONSTITUENTS) = 0.0_wp
         !! Constituent phases (radians)
      real(wp) :: tidal_omega(MAX_TIDAL_CONSTITUENTS) = 0.0_wp
         !! Constituent angular frequencies (rad/s)

      ! Inflow/discharge/clamped BC parameters
      real(wp) :: inflow_salinity = -1.0_wp
         !! Prescribed salinity for inflow BC (PSU); <0 = zero-gradient
      real(wp) :: inflow_temperature = -999.0_wp
         !! Prescribed temperature for inflow BC (degC); <0 = zero-gradient

      ! Sponge layer parameters
      integer :: sponge_width = 0
         !! Sponge layer width in cells
      real(wp) :: sponge_strength = 0.0_wp
         !! Sponge relaxation rate (1/s)

      ! Metadata parameters

      ! MPI domain decomposition
      integer :: px = 1
         !! Number of MPI processes in x-direction
      integer :: py = 1
         !! Number of MPI processes in y-direction
      real(wp) :: x_widths(MAX_X_WIDTHS) = -1.0_wp
         !! Optional explicit tile-column widths (cells, west to east): the first `px` entries
         !! are whole numbers >= 1 summing to `nx`, the rest stay -1; unset (all -1) => the
         !! even split.  `px` must be set explicitly (a table is not auto-factored).
         !! `validate_config` refuses a wrong count, a non-integer, a gap (`[10, -1, 20]`) or
         !! a wrong sum.  The narrowest entry (`decomp_split_min_width`) replaces `nx/px` in
         !! every minimum-tile check (nghost, the tripolar fold width rule, `bt_halo`).
         !! Balances strips whose columns cost unequal work.

      ! Non-hydrostatic pressure correction
      integer :: nz_layers = 2
         !! Number of sigma layers for NH solver

      ! Coupled hydrostatic multi-layer
      logical :: use_multilayer = .false.
         !! Enable coupled hydrostatic vertical layers (alternative to NH)
      real(wp) :: rho_0 = 1000.0_wp
         !! Reference density for EOS (kg/m^3)
      real(wp) :: kpp_ri_crit = 0.3_wp
         !! Critical bulk Richardson number for the KPP BL-depth sweep.
      real(wp) :: kpp_cs_nonlocal = 6.3_wp
         !! Non-local (counter-gradient) transport coefficient C_s
         !! (LMD94 eq 20, limit value).
      real(wp) :: kpp_c_vt2 = 1.8_wp
         !! Unresolved-turbulence coefficient for the V_t^2 term in the
         !! bulk-Ri denominator (LMD94 eq 23).  Set 0 to disable V_t^2.
      real(wp) :: hdiff_kappa = 0.0_wp
         !! Horizontal diffusion coefficient for tracers (m^2/s).
         !! VESTIGIAL: its only consumers were the coastal solvers, which
         !! left with the carve-out, so nothing reads it today.  The
         !! along-coordinate equivalent is the separate
         !! `[ocean.hdiff] kappa_h` knob (`rdb_ocean_hdiff_tracer`).
         !! Smooths sharp density fronts to reduce BPG overshoot.
         !! Typical values: 1-10 m^2/s depending on grid resolution.

      ! Tracer parameters (salinity + temperature)
      real(wp) :: initial_salinity = 35.0_wp
         !! Initial salinity for all layers (PSU).  Used as a uniform IC
         !! unless `S_init_surface` and `S_init_bottom` are BOTH set
         !! non-zero, in which case the seed builds a linear S(z) profile
         !! from `S_init_bottom` at k=1 (bed) to `S_init_surface` at
         !! k=nz (surface).  NOTE the stable polarity is the inverse of
         !! temperature: salty/dense water belongs at the bed, so a stable
         !! haline column has `S_init_bottom > S_init_surface` (fresh
         !! surface, e.g. a river-plume column).
      real(wp) :: S_init_surface = 0.0_wp
         !! Initial salinity at the surface layer (k=nz_ml, PSU).
         !! Activates linear S(z) stratification when set non-zero
         !! together with `S_init_bottom`.
      real(wp) :: S_init_bottom = 0.0_wp
         !! Initial salinity at the bed (k=1, PSU).
      real(wp) :: S_ref = LEGACY_TRACER_S_REF
         !! RETIRED coastal-legacy EOS reference salinity (PSU).  The live
         !! ocean-path spelling is `[ocean.ic] S_ref`; moving this one
         !! off its default is a fail-loud configure error.
      real(wp) :: beta_S = LEGACY_TRACER_BETA_S
         !! RETIRED coastal-legacy haline contraction coefficient
         !! (kg/m^3 per PSU).  Live spelling: `[ocean.ic] beta_S`.
      real(wp) :: S_min = 0.0_wp
         !! Lower physical bound for salinity (PSU)
      real(wp) :: S_max = 40.0_wp
         !! Upper physical bound for salinity (PSU)
      real(wp) :: kappa_S_bg = 1.0e-5_wp
         !! Background vertical salinity diffusivity (m^2/s)
      real(wp) :: initial_temperature = 15.0_wp
         !! Initial potential temperature for all layers (degC).  Used
         !! as a uniform IC unless `T_init_surface` and `T_init_bottom`
         !! are BOTH set non-zero, in which case the seed builds a
         !! linear T(z) profile from `T_init_bottom` at k=1 (bed) to
         !! `T_init_surface` at k=nz (surface).  Stratified IC is the
         !! prerequisite for baroclinic-instability-driven eddies.
      real(wp) :: T_init_surface = 0.0_wp
         !! Initial temperature at the surface layer (k=nz_ml, degC).
         !! Activates linear T(z) stratification when set non-zero
         !! together with `T_init_bottom`.
      real(wp) :: T_init_bottom = 0.0_wp
         !! Initial temperature at the bed (k=1, degC).
      real(wp) :: T_ref = LEGACY_TRACER_T_REF
         !! RETIRED coastal-legacy EOS reference temperature (degC).  The
         !! live ocean-path spelling is `[ocean.ic] T_ref`; moving this
         !! one off its default is a fail-loud configure error.
      real(wp) :: alpha_T = LEGACY_TRACER_ALPHA_T
         !! RETIRED coastal-legacy thermal expansion coefficient
         !! (kg/m^3 per degC).  Live spelling: `[ocean.ic] alpha_T`.
      real(wp) :: T_min = -2.0_wp
         !! Lower physical bound for temperature (degC); seawater freezing
      real(wp) :: T_max = 40.0_wp
         !! Upper physical bound for temperature (degC)
      real(wp) :: kappa_T_bg = 1.0e-5_wp
         !! Background vertical temperature diffusivity (m^2/s)
      ! Sediment transport (single class, gated; default off = bit-identical).

      ! Initial condition selection
      real(wp) :: h0 = 1.0_wp
         !! Background depth for gaussian_hump IC (m)

      ! Mode splitting parameters

      ! Vertical coordinate parameters
      character(len=32) :: vcoord_type = "sigma"
         !! Vertical coordinate type: "sigma", "zsigma", "zstar", etc. Longer than its siblings:
         !! "sigma_shelf_zstar" has 17 characters.
      character(len=16) :: thickness_config = "sigma"
         !! INITIAL layer-thickness profile for the ocean path (`sim_type = 'ocean'`); ignored by
         !! the coastal regimes. Distinct from `vcoord_type`, which selects the RUNNING coordinate.
         !!   "sigma" (default): even split of the local depth, `h_layer = b/nz_ml`.
         !!   "uniform_z": MOM6 `THICKNESS_CONFIG="uniform"`: uniform z interfaces over the global
         !!     `ocean_max_depth`, clipped bottom-up to the local bathymetry, sub-floor layers
         !!     collapsed to `angstrom_h`. Flat resting isopycnals under a uniform density stack;
         !!     "sigma" instead puts the full `rho_range` across each shelf break at t=0.
      character(len=16) :: remap_method = "ppm"
         !! Vertical remapping method: "pcm", "plm", "ppm", "ppm_h4", "pqm".  Default PPM
         !! (piecewise parabolic, Colella & Woodward 1984) — the state-of-the-art
         !! conservative vertical-remap stencil for the coastal ALE coords. "pqm" is
         !! piecewise quartic (White & Adcroft 2008); it falls back to PPM for nz < 5.
      ! Full MOM6 z* parameters (VCOORD_ZSTAR_FULL)
      real(wp) :: zstar_h_surf_target = 0.0_wp
         !! Target physical thickness of the surface layer (m).
         !! 0 => auto: fall back to the lite (uniform sigma) profile
         !! per column (effectively zstar-lite per-column).  Set > 0 to
         !! anchor the surface layer at a fixed thickness regardless of H.
      character(len=16) :: zstar_stretching = "log"
         !! Surface-concentration stretching: "log" | "uniform"
      real(wp) :: zstar_h_min = 1.0e-4_wp
         !! Vanishing-layer floor (m).  Layers that would land below the
         !! local bed get clipped to this thickness rather than going to zero.
      integer :: zstar_n_surf = 0
         !! Number of "fine" near-surface layers using stretching.
         !! 0 => auto (use max(1, nz/3))
      ! Isopycnal coordinate (VCOORD_RHO) parameters
      real(wp) :: rho_ref_pressure = 2.0e7_wp
         !! Reference pressure (Pa, default 2e7 = 2000 dbar) for the
         !! potential density that defines the VCOORD_RHO coordinate.
      real(wp) :: rho_target_light = 1020.0_wp
         !! Lightest target interface potential density (kg/m³) — the
         !! surface interface for VCOORD_RHO / VCOORD_HYCOM.  With
         !! `rho_target_dense` builds the uniform light→dense
         !! target-density linspace (MOM6 `ALE_COORDINATE_CONFIG=UNIFORM`
         !! analogue) under `rho_target_profile = "uniform"`.
      real(wp) :: rho_target_dense = 1030.0_wp
         !! Densest target interface potential density (kg/m³) — the bed
         !! interface for VCOORD_RHO / VCOORD_HYCOM.  See `rho_target_light`.
      character(len=16) :: rho_target_profile = "uniform"
         !! Target-density profile of `vcoord_type = "rho" | "hycom"`:
         !! `"uniform"` (default — the `rho_target_light`→`rho_target_dense`
         !! linspace, byte-identical) or `"list"` (the `nz_layers+1`
         !! interface densities in `rho_target_list`, light first — MOM6
         !! target densities from a list/file, e.g. the
         !! `HYBRID:file,sigma2,dz` coordinate of OM4).  A uniform list is a
         !! poor fit wherever most of the volume sits in a narrow density
         !! range (the Southern Ocean: half its volume inside ~2 linspace
         !! layers).  Refused on any other coordinate.
      real(wp) :: rho_target_list(MAX_Z_FIXED_DZ + 1) = -1.0_wp
         !! `rho_target_profile = "list"`: interface potential densities
         !! (kg/m³) at `rho_ref_pressure`, LIGHTEST (surface) FIRST, strictly
         !! increasing.  Exactly `nz_layers+1` leading positive entries; the
         !! rest unset (`<= 0`, default `-1`).
      ! ALE-regrid refinements (ocean path)
      real(wp) :: regrid_time_scale = 0.0_wp
         !! Grid time-filter timescale τ (s).  The ALE regrid relaxes the
         !! coordinate a fraction dt/(τ+dt) toward the target each thermo
         !! step instead of jumping (White & Adcroft 2008), damping the
         !! σ/z* per-step grid-motion shock.  0 (default) = jump to target
         !! = bit-identical.
      logical :: remap_vel_conserve_ke = .false.
         !! KE-conserving rescale of the remapped layer velocities: scale
         !! the baroclinic anomaly per column so column KE is preserved
         !! (Adcroft & Hallberg 2006), capped 1.25×; barotropic mean
         !! untouched.  .false. (default) = momentum-only = bit-identical.
      logical :: remap_boundary_extrap = .false.
         !! Linear-exact one-sided reconstruction in the ALE remap's two
         !! boundary cells (MOM6 `BOUNDARY_EXTRAPOLATION`) instead of the
         !! PCM flatten, which leaves PLM/PPM/PPM_H4/PQM first-order at
         !! `k=1` and `k=nz`.  .false. (default) = bit-identical.
      logical :: remap_nonuniform_weights = .false.
         !! Non-uniform-grid reconstruction weights in the ALE remap's PLM
         !! slope and PPM edge estimate (Colella & Woodward 1984 eqs
         !! 1.6-1.8) instead of their equal-thickness specialisations, which
         !! are linear-exact only on a UNIFORM source column.  PPM_H4 and
         !! PQM already carry thickness-weighted stencils and are unchanged.
         !! .false. (default) = bit-identical.
      character(len=16) :: remap_kernel = "stream"
         !! Tracer-remap kernel of the default PPM path: `"stream"` (default,
         !! `ocean_remap_tracer_field_stream` — k-parallel kernels over
         !! global scratch) or
         !! `"reference"` (`ocean_remap_tracer_field_ws`, the per-column
         !! oracle).  Both compute the remap in concentration form and agree
         !! to a few ulp (FMA contraction; `test_ocean_remap_stream` allows 16),
         !! so the default is a performance choice and `"reference"` is the
         !! bisect escape hatch.  Other remap
         !! methods, `nz <= 2`, `remap_boundary_extrap` and
         !! `remap_nonuniform_weights` always use the reference kernel.
      logical :: remap_check_preconditions = .false.
         !! Assert, once per ALE remap (thermo cadence), that every column
         !! satisfies what the overlap sweep has always assumed: non-negative
         !! source AND target thicknesses, and matching column totals.  Both
         !! are caller obligations and neither was ever checked; a violation
         !! silently CREATES or DELETES tracer mass.  Diagnostic knob —
         !! .false. (default) = the check never runs = bit-identical.
      logical :: zfixed_closed_faces = .false.
         !! Partial-step z-level face closure under `vcoord_type = "z_fixed"` (Adcroft, Hill &
         !! Marshall 1997; Losch 2008 for the ice-shelf cavity). A layer whose nominal range lies
         !! inside the bed or the ice draft carries an inert filler of thickness `zstar_h_min`
         !! (`<= H_VANISHED`). A velocity face where layer `k` is a filler on either side is a WALL
         !! for that layer: no normal velocity, no mass or tracer flux, free-slip tangentially. Left
         !! open, the FV pressure gradient integrates across the staircase step and spins up a
         !! resting stratified state. `.true.` builds a static 0/1 per-layer face mask (`open_u`,
         !! `open_v`) at configure from the `z_fixed` target at eta = 0, multiplied into the land
         !! metrics and porous open-area fraction. Default `.false.`. Accepted on `z_fixed`, `zstar`
         !! and `zstar_full`; refused on other coordinates and without fillers to close.
      character(len=16) :: z_fixed_profile = "uniform"
         !! Nominal layer-thickness profile of `vcoord_type = "z_fixed"` and of `"zstar"` (MOM6 z*,
         !! which dilates it per column by `(H + eta)/H`; `"sigma_shelf_zstar"` too): `"uniform"` (default,
         !! `max_depth/nz_layers`),
         !! `"list"` (thicknesses in `z_fixed_dz`, surface first), or `"tanh"` (tanh stretching from
         !! `z_fixed_dz_top` at the surface, scaled to sum to `[ocean.topo] max_depth`; see
         !! `rdb_vcoord :: z_fixed_nominal_dz`). Also read by `vcoord_type = "hycom"` as its z*
         !! nominal floor (interface k kept at least `sum dz*(H+eta)/H` deep; "uniform" there means
         !! `max_depth/nz_layers` metres). Refused on any other coordinate.
      real(wp) :: z_fixed_dz(MAX_Z_FIXED_DZ) = -1.0_wp
         !! `z_fixed_profile = "list"`: nominal layer thicknesses (m),
         !! SURFACE FIRST (MOM6 `ALE_COORDINATE_CONFIG = "PARAM:..."` /
         !! `vgrid` order).  Exactly `nz_layers` leading positive entries;
         !! the rest unset (`<= 0`, default `-1`).  The profile's total is
         !! its sum; a column deeper than that puts the excess in the bed
         !! layer.
      real(wp) :: z_fixed_dz_top = 2.0_wp
         !! `z_fixed_profile = "tanh"`: surface-layer nominal thickness (m).
         !! Must satisfy `nz_layers*z_fixed_dz_top < max_depth`.
      real(wp) :: z_fixed_tanh_center = 0.5_wp
         !! `z_fixed_profile = "tanh"`: transition centre as a fraction of
         !! the layer-index span, `[0, 1]` (0 = surface, 1 = bed).
      real(wp) :: z_fixed_tanh_width = 0.25_wp
         !! `z_fixed_profile = "tanh"`: transition width as a fraction of
         !! the layer-index span (`> 0`; small = abrupt).

      ! Logging parameters
      character(len=16) :: log_level = "info"
         !! Log verbosity: "debug", "verbose", "info", "performance", "warning", "error"
      real(wp) :: status_interval = 0.0_wp
         !! Print status every N seconds of simulation time (0 = default every 100 steps)

      ! Ocean configuration is grouped by concern below.

      type(ocean_config_t) :: ocean
         !! Nested ocean settings grouped by concern.
   end type config_t

   interface
      module subroutine read_config(filename, cfg, schema, ierr)
            !! See submodule [[rdb_config_read]].
         implicit none
         character(len=*), intent(in) :: filename
         type(config_t), target, intent(out) :: cfg
         type(nml_schema_t), intent(out), optional :: schema
         integer, intent(out), optional :: ierr
      end subroutine read_config

      module subroutine read_config_impl(filename, cfg, sch, ierr)
            !! See submodule [[rdb_config_read]].
         implicit none
         character(len=*), intent(in) :: filename
         type(config_t), target, intent(out) :: cfg
         type(nml_schema_t), intent(out) :: sch
         integer, intent(out), optional :: ierr
      end subroutine read_config_impl

      module subroutine read_config_from_toml_string(text, cfg, schema, ierr)
            !! See submodule [[rdb_config_read]].
         implicit none
         character(len=*), intent(in) :: text
         type(config_t), target, intent(out) :: cfg
         type(nml_schema_t), intent(out), optional :: schema
         integer, intent(out), optional :: ierr
      end subroutine read_config_from_toml_string

      module subroutine read_config_from_toml_string_impl(text, cfg, sch, ierr)
            !! See submodule [[rdb_config_read]].
         implicit none
         character(len=*), intent(in) :: text
         type(config_t), target, intent(out) :: cfg
         type(nml_schema_t), intent(out) :: sch
         integer, intent(out), optional :: ierr
      end subroutine read_config_from_toml_string_impl

      module subroutine apply_time_unit_cascade(cfg, ok)
            !! See submodule [[rdb_config_read]].
         implicit none
         type(config_t), intent(inout) :: cfg
         logical, intent(out) :: ok
      end subroutine apply_time_unit_cascade

      module subroutine apply_cartesian_degrees(cfg, ok)
            !! See submodule [[rdb_config_read]].
         implicit none
         type(config_t), intent(inout) :: cfg
         logical, intent(out) :: ok
      end subroutine apply_cartesian_degrees

      module subroutine validate_config(cfg, ierr)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(config_t), intent(in) :: cfg
         integer, intent(out), optional :: ierr
      end subroutine validate_config

      module subroutine check_dataovr_file(e, tag, has_error)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(dataovr_entry_config_t), intent(in) :: e
         character(len=*), intent(in) :: tag
         logical, intent(inout) :: has_error
      end subroutine check_dataovr_file

      pure module function dataovr_entry_is_valid(e) result(ok)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(dataovr_entry_config_t), intent(in) :: e
         logical :: ok
      end function dataovr_entry_is_valid

      pure module function dataovr_time_is_valid(cfg) result(ok)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(ocean_dataovr_config_t), intent(in) :: cfg
         logical :: ok
      end function dataovr_time_is_valid

      pure module function dataovr_freshwater_needs_components(cfg, use_components) result(bad)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(ocean_dataovr_config_t), intent(in) :: cfg
         logical, intent(in) :: use_components
         logical :: bad
      end function dataovr_freshwater_needs_components

      pure module function dataovr_runoff_needs_freshwater(cfg, fw_mode) result(bad)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(ocean_dataovr_config_t), intent(in) :: cfg
         integer, intent(in) :: fw_mode
         logical :: bad
      end function dataovr_runoff_needs_freshwater

      pure module function dataovr_heat_salt_clobbers_ice(cfg, use_components, ice_enable) result(bad)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(ocean_dataovr_config_t), intent(in) :: cfg
         logical, intent(in) :: use_components, ice_enable
         logical :: bad
      end function dataovr_heat_salt_clobbers_ice

      pure module function atm_forcing_prereq_code(cfg) result(code)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(config_t), intent(in) :: cfg
         integer :: code
      end function atm_forcing_prereq_code

      pure module function atm_forcing_prereq_message(code) result(msg)
            !! See submodule [[rdb_config_validate]].
         implicit none
         integer, intent(in) :: code
         character(len=:), allocatable :: msg
      end function atm_forcing_prereq_message

      pure module function dataovr_any_tag_set(cfg) result(any_set)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(ocean_dataovr_config_t), intent(in) :: cfg
         logical :: any_set
      end function dataovr_any_tag_set

      pure module function ice_hlim_count(hlim) result(n)
            !! See submodule [[rdb_config_validate]].
         implicit none
         real(wp), intent(in) :: hlim(:)
         integer :: n
      end function ice_hlim_count

      pure module subroutine ice_hlim_spec_is_valid(hlim, ncat, ok, reason)
            !! See submodule [[rdb_config_validate]].
         implicit none
         real(wp), intent(in) :: hlim(:)
         integer, intent(in) :: ncat
         logical, intent(out) :: ok
         character(len=:), allocatable, intent(out) :: reason
      end subroutine ice_hlim_spec_is_valid

      pure module function resolve_bt_halo(requested, compute_size, exclusion_active, nghost, min_tile, &
                                           n_inner, fold) result(width)
            !! See submodule [[rdb_config_validate]].
         implicit none
         integer, intent(in) :: requested
         integer, intent(in) :: compute_size
         logical, intent(in) :: exclusion_active
         integer, intent(in) :: nghost
         integer, intent(in) :: min_tile
         integer, intent(in) :: n_inner
         logical, intent(in) :: fold
         integer :: width
      end function resolve_bt_halo

      pure module subroutine bt_halo_auto_exclusion(cfg, excluded, reason)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(config_t), intent(in) :: cfg
         logical, intent(out) :: excluded
         character(len=:), allocatable, intent(out) :: reason
      end subroutine bt_halo_auto_exclusion

      pure module function p_top_has_producer(cfg) result(has)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(config_t), intent(in) :: cfg
         logical :: has
      end function p_top_has_producer

      pure module function bbl_glue_is_effective(cfg) result(on)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(config_t), intent(in) :: cfg
         logical :: on
      end function bbl_glue_is_effective

      pure module function substep_drag_ignores_bdrag_form(cfg) result(ignores)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(config_t), intent(in) :: cfg
         logical :: ignores
      end function substep_drag_ignores_bdrag_form

      pure module function ocean_bt_forcing_visc_rem_on(cfg) result(on)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(config_t), intent(in) :: cfg
         logical :: on
      end function ocean_bt_forcing_visc_rem_on

      pure module function ocean_bt_renorm_visc_rem_on(cfg) result(on)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(config_t), intent(in) :: cfg
         logical :: on
      end function ocean_bt_renorm_visc_rem_on

      pure module function ocean_bt_rem_from_visc_rem_on(cfg) result(on)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(config_t), intent(in) :: cfg
         logical :: on
      end function ocean_bt_rem_from_visc_rem_on

      pure module function ocean_bt_visc_rem_producer_on(cfg) result(on)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(config_t), intent(in) :: cfg
         logical :: on
      end function ocean_bt_visc_rem_producer_on

      pure module function cavity_draft_is_uniform(cfg) result(uniform)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(config_t), intent(in) :: cfg
         logical :: uniform
      end function cavity_draft_is_uniform

      pure module function zfixed_cavity_nu_h_below_envelope(cfg) result(below)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(config_t), intent(in) :: cfg
         logical :: below
      end function zfixed_cavity_nu_h_below_envelope

      module subroutine warn_unknown_bc(bc_str, param_name)
            !! See submodule [[rdb_config_validate]].
         implicit none
         character(len=*), intent(in) :: bc_str
         character(len=*), intent(in) :: param_name
      end subroutine warn_unknown_bc

      pure logical module function forcing_components_need_thermo(enable_components, &
                                                                  enable_thermodynamics) result(bad)
            !! See submodule [[rdb_config_validate]].
         implicit none
         logical, intent(in) :: enable_components, enable_thermodynamics
      end function forcing_components_need_thermo

      pure logical module function diag_density_levels_ok(vgrid, diags, n_rho_levels, rho_levels) result(ok)
            !! See submodule [[rdb_config_validate]].
         implicit none
         character(len=*), intent(in) :: vgrid
         character(len=*), intent(in) :: diags
         integer, intent(in) :: n_rho_levels
         real(wp), intent(in) :: rho_levels(:)
      end function diag_density_levels_ok
      pure logical module function diag_requests_z(diags) result(requested)
         !! See the implementation in `rdb_config_validate`.
         implicit none
         character(len=*), intent(in) :: diags
      end function diag_requests_z

      pure logical module function diag_monthly_ok(cfg) result(ok)
            !! See submodule [[rdb_config_validate]].
         implicit none
         type(config_t), intent(in) :: cfg
      end function diag_monthly_ok

      pure logical module function sponge_source_is_implemented(tag) result(ok)
            !! See submodule [[rdb_config_validate]].
         implicit none
         character(len=*), intent(in) :: tag
      end function sponge_source_is_implemented

      pure logical module function sponge_target_is_implemented(tag) result(ok)
            !! See submodule [[rdb_config_validate]].
         implicit none
         character(len=*), intent(in) :: tag
      end function sponge_target_is_implemented

      pure logical module function sponge_ramp_is_valid(tag) result(ok)
            !! See submodule [[rdb_config_validate]].
         implicit none
         character(len=*), intent(in) :: tag
      end function sponge_ramp_is_valid

      module subroutine build_rdb_schema(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(out) :: schema
      end subroutine build_rdb_schema

      module subroutine register_sim(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_sim

      module subroutine register_grid(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_grid

      module subroutine register_time(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_time

      module subroutine register_mpi(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_mpi

      module subroutine register_logging(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_logging

      module subroutine register_vcoord(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_vcoord

      module subroutine register_kappa_shear(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_kappa_shear

      module subroutine register_slopes(cfg, schema)
            !! See submodule [[rdb_config_register_lateral]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_slopes

      module subroutine register_gm(cfg, schema)
            !! See submodule [[rdb_config_register_lateral]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_gm

      module subroutine register_redi(cfg, schema)
            !! See submodule [[rdb_config_register_lateral]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_redi

      module subroutine register_varmix(cfg, schema)
            !! See submodule [[rdb_config_register_lateral]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_varmix

      module subroutine register_meke(cfg, schema)
            !! See submodule [[rdb_config_register_lateral]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_meke

      module subroutine register_tidal_mixing(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_tidal_mixing

      module subroutine register_bbl_mixing(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_bbl_mixing

      module subroutine register_conv(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_conv

      module subroutine register_porous(cfg, schema)
            !! See submodule [[rdb_config_register_lateral]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_porous

      module subroutine register_ddiff(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ddiff

      module subroutine register_ocean_tides(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_tides

      module subroutine register_ocean_psurf(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_psurf

      module subroutine register_ocean_cavity_dyn(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_cavity_dyn

      module subroutine register_ocean_cavity_melt(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_cavity_melt

      module subroutine register_epbl(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_epbl

      module subroutine register_wavespeed(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_wavespeed

      module subroutine register_foxkemper(cfg, schema)
            !! See submodule [[rdb_config_register_lateral]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_foxkemper

      module subroutine register_physics(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_physics

      module subroutine register_output(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_output

      module subroutine register_boundary(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_boundary

      module subroutine register_tracer(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_tracer

      module subroutine register_initial_condition(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_initial_condition

      module subroutine register_nonhydrostatic(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_nonhydrostatic

      module subroutine register_ocean_grid(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_grid

      module subroutine register_ocean_coriolis(cfg, schema)
            !! See submodule [[rdb_config_register_lateral]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_coriolis

      module subroutine register_ocean_thermo(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_thermo

      module subroutine register_ocean_forcing(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_forcing

      module subroutine register_ocean_atm_forcing(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_atm_forcing

      module subroutine register_ocean_atm_slab(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_atm_slab

      module subroutine register_ocean_bulk_flux(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_bulk_flux

      module subroutine register_ocean_ice(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_ice

      module subroutine register_ocean_ice_cice(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_ice_cice

      module subroutine register_ocean_ice_fast(cfg, schema)
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_ice_fast

      module subroutine register_ocean_ice_frazil(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_ice_frazil

      module subroutine register_ocean_ice_obc(cfg, schema)
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_ice_obc

      module subroutine register_ocean_obc_data(cfg, schema)
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_obc_data

      module subroutine register_ocean_ice_ic(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_ice_ic

      module subroutine register_ocean_restore(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_restore

      module subroutine register_ocean_geothermal(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_geothermal

      module subroutine register_ocean_sponge(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_sponge

      module subroutine register_ocean_tracers(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_tracers

      module subroutine register_ocean_wombatlite(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_wombatlite

      module subroutine register_ocean_bt(cfg, schema)
            !! See submodule [[rdb_config_register_lateral]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_bt

      module subroutine register_ocean_debug(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_debug

      module subroutine register_ocean_mpi(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_mpi

      module subroutine register_ocean_wetdry(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_wetdry

      module subroutine register_ocean_pgf(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_pgf

      module subroutine register_ocean_eos(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_eos

      module subroutine register_ocean_bdrag(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_bdrag

      module subroutine register_ocean_tdrag(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_tdrag

      module subroutine register_ocean_hdiff(cfg, schema)
            !! See submodule [[rdb_config_register_lateral]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_hdiff

      module subroutine register_ocean_hvisc(cfg, schema)
            !! See submodule [[rdb_config_register_lateral]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_hvisc

      module subroutine register_ocean_vmix(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_vmix

      module subroutine register_ocean_vdiff(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_vdiff

      module subroutine register_ocean_continuity(cfg, schema)
            !! See submodule [[rdb_config_register_vmix]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_continuity

      module subroutine register_ocean_isopycnal(cfg, schema)
            !! See submodule [[rdb_config_register_lateral]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_isopycnal

      module subroutine register_ocean_topo(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_topo

      module subroutine register_ocean_ic(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_ic

      module subroutine register_ocean_zinit(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_zinit

      module subroutine register_ocean_data(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_data

      module subroutine register_ocean_dataovr(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_dataovr

      module subroutine add_dataovr_entry(g, e, tag, what, units)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(nml_group_t), intent(inout) :: g
         type(dataovr_entry_config_t), target, intent(in) :: e
         character(len=*), intent(in) :: tag, what, units
      end subroutine add_dataovr_entry

      module subroutine register_ocean_diag(cfg, schema)
            !! See submodule [[rdb_config_register_core]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_diag

      module subroutine register_ocean_bc(cfg, schema)
            !! See submodule [[rdb_config_register_forcing]].
         implicit none
         type(config_t), target, intent(in) :: cfg
         type(nml_schema_t), intent(inout) :: schema
      end subroutine register_ocean_bc
   end interface

contains

   pure function bt_dtbt_is_set(bt) result(is_set)
      !! `.true.` when `[ocean.bt] dtbt` was given (differs from the
      !! `BT_DTBT_UNSET` sentinel).
      type(ocean_bt_config_t), intent(in) :: bt
      logical :: is_set
      is_set = bt%dtbt > BT_DTBT_UNSET*0.5_wp
   end function bt_dtbt_is_set

   pure function bt_split_derived(bt) result(derived)
      !! `.true.` when `n_inner` is resolved at setup rather than read from
      !! the input: `auto_n_inner` or an explicit `dtbt`.
      type(ocean_bt_config_t), intent(in) :: bt
      logical :: derived
      derived = bt%auto_n_inner .or. bt_dtbt_is_set(bt)
   end function bt_split_derived

end module rdb_config
