# benchmark_ALE — rdb's coupled-physics ALE integration target

Our analogue of MOM6's `ocean_only/benchmark_ALE`: a spherical, stratified,
wind-forced seamount basin with the **full ALE + coupled-physics stack on a
small cheap grid**. Every closure rdb ships that benchmark_ALE uses is ON in
`benchmark_ale.toml`, with MOM6's values; what rdb cannot yet express is listed
below as a real gap (nothing is substituted or faked).

It is not a closed-form analytical regression (those live in `tests/`). Its job
is to **exercise the whole pipeline at once and surface integration bugs** — the
NaN-on-day-1, the silent conservation leak, the closure that destabilises only
in the presence of another closure — that no single-physics unit test can see.

## Sizes / tiers

| Tier | Grid | Run | Purpose |
|---|---|---|---|
| **this input** | 120 × 60 × 75 | 5 day | MOM6-exact grid, 5-day spin-up; ~2.5 s per simulated day on one V100 |
| MOM6 side-by-side | 120 × 60 × 75 | set `t_end=0.5` | matches MOM6 `DAYMAX` for a direct stats A/B |
| fast dev | 60 × 30 × 75 | halve `nx/ny` (double `dx/dy`), keep `nz_layers` (the FNC1 list has exactly 75 entries) | CPU smoke: 48 steps (1 day) in ~32 s on one gfortran core, finite |

The committed input is the MOM6-faithful geometry: a 100° × 50° spherical sector
from `SOUTHLAT=-45°`, `MAXIMUM_DEPTH=5500 m`, `DT=1800`/`DT_THERM=3600`
(`dt_therm_ratio=2`); MOM6's `DAYMAX` is 0.5 day but we run 5 days so the gyre
spins up. The differences vs MOM6 are the gaps tracked below. Long-time fields (`t_end`, `dt_out`,
`status_interval`) are written in **days** via `[time] time_unit="day"`; the
CFL-bounded `dt_fixed` stays in seconds.

## Measured (2026-12-09, one V100, nvfortran 26.5)

A 50-day run of this input (`t_end = 50`, diagnostics off) is stable: 2400 steps
in 125 s, the energy climbs smoothly (En 1.0e-4 at day 1, 3.4e-3 at day 10,
2.0e-2 at day 50, still spinning up), the max CFL stays below 0.033, and mass
and salt close to round-off (worst daily relative error 2e-16). The heat budget
error grows linearly with the geothermal source (-2.0e-13 relative by day 50,
about 3 ppm of the heat added): small but systematic, an open item. Device
memory is 12.6 GB.

Cost: vertical mixing is about half the run, and kappa-shear is about 85 % of
that. A kappa-shear refresh (once per thermodynamic step) costs 9 ms on day 1
and 46 ms by day 10 as the shear develops. MOM6's own half-day CPU run spends
about 21 % of its main loop in kappa-shear, so the scheme is expensive there
too.

## How to run

```bash
# NVHPC + NetCDF toolchain loaded in this shell — exactly one per shell
cd build_cc90                       # GPU app build (TESTING=OFF)
OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=<gpu> \
   ./rdb ../validation_examples/ocean/benchmark_ale/benchmark_ale.toml
# configure-time check only (exit 0 accepted / 3 refused, every reason logged):
./rdb --validate-only ../validation_examples/ocean/benchmark_ale/benchmark_ale.toml
```

Watch the console status line (every 6 h sim time): SSH / KE / age should stay
finite and bounded. A NaN or runaway KE is a finding — capture the input
diff and the first bad step, not a "it broke."

## MOM6 knob → rdb status

✅ ON in the input · 🟡 partial / substitute · ⬜ needs code (not in the input)

| MOM6 (benchmark_ALE) | rdb knob | Status |
|---|---|---|
| `GRID_CONFIG=spherical`, 120×60, `SOUTHLAT`, `LENLON/LENLAT`, `MAXIMUM_DEPTH` | `[ocean.grid]`, `[grid]`, `[ocean.topo] max_depth` | ✅ |
| `NK=75`, `DT=1800`, `DT_THERM=3600` | `nz_layers`, `dt_fixed`, `[ocean.vmix] dt_therm_ratio=2` | ✅ |
| `EQN_OF_STATE=ROQUET_RHO` | `[ocean.eos] eos="roquet_spv"` + `ts_convention="cons_abs"` (ROQUET_RHO is a conservative-T / absolute-S fit) | ✅ |
| `TFREEZE_FORM=TEOS_POLY`, `C_P=3992` | `tfreeze_form="teos_poly"` (needs `cons_abs`), `c_p` | ✅ (the freezing point is only consumed by frazil, itself a gap) |
| `REGRIDDING_COORDINATE_MODE=ZSTAR` + `ALE_COORDINATE_CONFIG=FNC1:10,5500,1.5,0.1` | `vcoord_type="zstar"`, `z_fixed_profile="list"`, `z_fixed_dz` = the 75 layer thicknesses of `Vertical_coordinate.nc` (10 m at the surface, 168.1 m at the bed, sum 5500) | ✅ |
| `REMAPPING_SCHEME=PLM`, `REGRID_TIME_SCALE=0` | `remap_method="plm"`, `regrid_time_scale` left 0 | ✅ |
| `TRACER_ADVECTION_SCHEME=PPM:H3` | `[ocean.vmix] tracer_advection_scheme="ppm_h3"` | ✅ |
| `WIND_CONFIG=gyres`, `TAUX_SIN_AMP` | `wind_config="2gyre"`, `taux_magnitude=0.1` | ✅ |
| `TS_CONFIG=seamount`, `INITIAL_SST/SSS/T_RANGE` | `[tracer]` stratified IC | ✅ (profile shape: see gap 4) |
| `SADOURNY75_ENSTRO`, `BOUND_CORIOLIS` | `[ocean.coriolis] form="sadourny"`, `bound_coriolis=true` | ✅ |
| FV PGF, `MASS_WEIGHT_IN_PRESSURE_GRADIENT`, `MAXVEL=6` | `[ocean.pgf] form="fv_mom6" mass_weight=true maxvel=6` | ✅ |
| `LAPLACIAN` (`KH=0`), `SMAGORINSKY_AH`, `SMAG_BI_CONST`, `AH_VEL_SCALE` | `[ocean.hvisc] smag_ah smag_bi_const=0.06 ah_vel_scale=0.01 nu_h=0` | ✅ |
| `RESOLN_SCALED_KH` | `[ocean.hvisc] resoln_scaled_visc=true` | 🟡 accepted, but it scales only the dynamic *Laplacian* (Leith / Smagorinsky-KH) viscosity and this input has none (`KH=0`), so it is inert here |
| `BEBT=0.2`, `DTBT=-0.9`, `BT_STRONG_DRAG` | `[ocean.bt] bebt=0.2 auto_n_inner strong_drag` | ✅ (`DTBT=-0.9` ≈ `auto_n_inner`, not the `dtbt` knob) |
| `BOUND_BT_CORRECTION`, `BT_PROJECT_VELOCITY` | no rdb knob | ⬜ (not located in the knob table) |
| `CDRAG`/`HBBL`/`DRAG_BG_VEL`/`BBL_THICK_MIN`/`CHANNEL_DRAG` (`TRIG_CHANNEL_DRAG_WIDTHS=False`) | `[ocean.bdrag] cd=3e-3 hbbl bg_vel bbl_thick_min channel_drag cdrag_side` | ✅ (`cd` is MOM6's default `CDRAG`; the BBL glue and `bbl_mixing` refuse a zero drag law. No `TRIG_CHANNEL_DRAG_WIDTHS` knob — rdb's channel drag uses its own width) |
| `USE_LOTW_BBL_DIFFUSIVITY`, `BBL_EFFIC=0.01`, `KD_MAX=0.1` | `[ocean.bbl_mixing] enable effic=0.01 kd_max=0.1` | ✅ (`BBL_MIXING_AS_MAX=False` has no knob) |
| `KD=1.5e-5`, `KV=0`, `KD_MIN`, `HENYEY_IGW_BACKGROUND`, `HENYEY_MAX_LAT=73`, `KD_MAX` | `[ocean.vmix] pp81_kappa_bg=1.5e-5 pp81_nu_bg=0 bkgnd_henyey bkgnd_kd_min=2e-6 bkgnd_henyey_max_lat=73 kd_max=0.1`, `interior_closure="none"` | ✅ (rdb has no separate `kt_bg` key: the PP81 background knobs seed it, and `interior_closure="none"` keeps PP81 itself out, as MOM6 has none) |
| `ENERGETICS_SFC_PBL` + OM4 mstar, `NSTAR`, `TKE_DECAY`, `MIX_LEN_EXPONENT`, `EPBL_TRANSITION_SCALE`, `ML_OMEGA_FRAC`, `MSTAR2_COEF1/2`, `MSTAR_CONV_ADJ`, `MSTAR_CAP` | `[ocean.epbl]` (all mapped, see TOML) | ✅ |
| `EPBL_IS_ADDITIVE=False` | `[ocean.epbl] combine="max"` | ✅ |
| `USE_LA_LI2016`, `EPBL_LANGMUIR_SCHEME=ADDITIVE`, `LT_ENHANCE_*`, `LT_MOD_LAC1/4/5` | `use_lt`, `lt_scheme="additive"`, `lt_enhance_coef/exp`, `lt_lac1/4/5` | 🟡 rdb's Langmuir number is the wind-only LF17 form (log line: "LF17 wind-only"), not MOM6's full Li et al. 2016 wave-state version |
| `USE_JACKSON_PARAM`, `VERTEX_SHEAR`, `MAX_RINO_IT=25` | `[ocean.kappa_shear] enable at_vertex max_inner_it=25` | ✅ (`USE_RESTRICTIVE_TOLERANCE_CHECK` has no knob) |
| `USE_STORED_SLOPES` | `[ocean.slopes] enable` | ✅ |
| `THICKNESSDIFFUSE` (`KHTH=0`, `KHTH_MAX_CFL=0.1`) | `[ocean.gm] enable khth=0 khth_max_cfl=0.1` | ✅ (`THICKNESSDIFFUSE_FIRST` has no knob) |
| `USE_VARIABLE_MIXING`, `RESOLN_SCALED_KHTH` | `[ocean.varmix] enable resoln_scaled_khth` + `[ocean.wavespeed] enable` (VarMix and MEKE read the first-baroclinic speed) | ✅ |
| `USE_MEKE` (`GMCOEFF`, `BGSRC`, `KHMEKE_FAC`, `ALPHA_RHINES/EADY`) | `[ocean.meke] enable gmcoeff bgsrc khmeke_fac alpha_rhines alpha_eady` (`khth_fac`/`khtr_fac` left 0 as in MOM6) | ✅ |
| `KHTR=0` | no `[ocean.redi]` | ✅ |
| `MIXEDLAYER_RESTRAT`, `USE_BODNER23`, `CR=0.03`, `MIN_WSTAR2` | `[ocean.foxkemper] enable use_bodner cr=0.03 min_wstar2=1e-9` | 🟡 see gap 5 |
| `MLD_DECAYING_TFILTER=2.592e6` | `[ocean.foxkemper] mld_decay_time` (running-mean MLD filter) | ✅ |
| `DO_GEOTHERMAL`, `GEOTHERMAL_SCALE=0.005` | `[ocean.geothermal] enable q_geo=0.005` | ✅ |
| `USE_IDEAL_AGE_TRACER` | `[ocean.tracers] enable_ideal_age` | ✅ |
| `TOPO_CONFIG="benchmark"` | `topo_config="seamount"` | ⬜ gap 1 |
| `BUOY_CONFIG="linear"` + `RESTOREBUOY` | `[ocean.restore]` left off | ⬜ gap 2 |
| `FRAZIL`, `PRESSURE_DEPENDENT_FRAZIL` | — | ⬜ gap 3 |
| `INITIAL_DENSITY_PROFILE="parabolic"` | linear T stratification | ⬜ gap 4 |
| `MLE_USE_PBL_MLD`, `BLD_DECAYING_TFILTER` | — | ⬜ gap 5 |

### Real gaps (no rdb code; nothing faked in the input)

1. **`TOPO_CONFIG="benchmark"`** — no equivalent bathymetry generator; the input keeps the `seamount` profile (`edge_depth`, `slope_scale`). The domain depth range and sector match MOM6, the shape does not.
2. **`BUOY_CONFIG="linear"` SST restoring** — MOM6 relaxes SST toward a profile linear in latitude, `SST_SOUTH=3` to `SST_NORTH=27` degC, at `FLUXCONST=0.5` m/day. `[ocean.restore]` takes only a scalar target SST or an SSS file, so there is no linear-in-latitude target. A scalar substitute would force a different thermal state, so restoring is left off, and the run is therefore unforced thermally apart from geothermal heating (and `GUST_CONST=0.02` Pa gustiness, which has no knob).
3. **`FRAZIL` + `PRESSURE_DEPENDENT_FRAZIL` without sea ice** — rdb's frazil column kernel is only reachable under `[ocean.ice] enable`; there is no ice-free frazil. The freezing-point settings (`tfreeze_form="teos_poly"`) are in place for when it lands.
4. **`INITIAL_DENSITY_PROFILE="parabolic"`** — rdb's stratified IC is linear in depth between `T_init_surface` and `T_init_bottom`.
5. **Bodner MLE inputs** — `MLE_USE_PBL_MLD` (use the boundary-layer scheme's depth instead of the density-threshold MLD) and `BLD_DECAYING_TFILTER=8.64e4` (the second, boundary-layer-depth filter) have no knob; `[ocean.foxkemper]` computes its own MLD and filters it with `mld_decay_time`.

Other unmapped MOM6 parameters (no rdb knob found, all minor): `BOUND_BT_CORRECTION`, `BT_PROJECT_VELOCITY`, `THICKNESSDIFFUSE_FIRST`, `USE_RESTRICTIVE_TOLERANCE_CHECK`, `BBL_MIXING_AS_MAX`, `TRIG_CHANNEL_DRAG_WIDTHS`, `USE_LAND_MASK_FOR_HVISC`, `ETA_TOLERANCE`, `MINIMUM_DEPTH=1`, `HMIX_FIXED`, `GUST_CONST`, `CHECK_DIFFUSIVE_CFL` (only meaningful with Redi, which is off), `MAXTRUNC`.

### Model choices worth knowing

- `[ocean.vmix] interior_closure = "none"`: MOM6 benchmark_ALE has no Pacanowski-Philander interior; the background, kappa-shear, EPBL and BBL contributions are all that set the diffusivities. The PP81 knob names are used only because they seed the background Kd/Kv.
- `[ocean.eos] ts_convention = "cons_abs"`: required by `tfreeze_form="teos_poly"` and the correct reading of the Roquet fits. The `[tracer]` initial values (18 degC / 33 g/kg) are therefore read as Conservative Temperature / Absolute Salinity, as in MOM6 where the same numbers are the T/S state.

## Validation status

`rdb --validate-only benchmark_ale.toml` is **accepted** (exit 0) on the gfortran CPU build. The one refusal met on the way (`[ocean.bbl_mixing]: enable=true requires the per-face viscous BBL ([ocean.vdiff] bbl_glue=true and a bottom drag with hbbl > 0)`) was a missing quadratic drag coefficient (`cd = 0`), fixed with MOM6's default `CDRAG`. CPU smoke at 60×30×75: 1 day (48 steps) in ~32 s, console finite, mass conserved to round-off.

## Roadmap

The remaining gaps are small, separate capabilities: a `benchmark` bathymetry (or a bathymetry file), a latitude-profile SST restoring target, ice-free frazil, a parabolic IC, and the Bodner boundary-layer-depth inputs. When each lands, flip it on in `benchmark_ale.toml` and move its row above to ✅. See `docs/ROADMAP_OCEAN.md` and `docs/CLOSURE_MATRIX.md`.
