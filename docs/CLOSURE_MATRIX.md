# Roundabout — Closure & Scheme Matrix

This page answers one question: **which closure or scheme is switched on in the
ocean model, how do I turn it on or off, and which test guards it?**

Use the tables as a quick lookup. When you need the full story (formulas,
measured numbers, MOM6 parameter mappings, history and `file:line` pointers),
follow the links at the end of each section to the
[archive](CLOSURE_MATRIX_ARCHIVE.md). Nothing was dropped when this page was
restructured; the long text moved into the archive.

Last reconciled with the code: **2026-10-13** (`roquet_rho` added; `roquet_spv` and `roquet_rho` answers changed by the PT→CT fix, see §6). The dated change log is in
[Appendix A](#appendix-a-change-history).

## How to read this page

- **One section per concern** (vertical mixing, lateral closures, pressure
  gradient, and so on). Each section starts with a short table, then links to the
  original long-form text in the archive.
- **Knob notation.** `[ocean.epbl] enable` means the input group
  `[ocean.epbl]` and the key `enable`. Ocean knobs live in
  `[ocean.<group>]`; the `ocean_` prefix is dropped from each *key* inside
  the group (for example `[ocean.bt] split_scheme`). Shared vertical-coordinate
  config lives in `[vcoord]`.
- **Regime.** This build ships the ocean regime only (`sim_type='ocean'`,
  Arakawa C-grid). The coastal A-grid and unstructured paths were split into a
  separate repository.
- **Defaults** in the tables were checked against `src/core/rdb_config.F90`.
  When this page and the code disagree, **the code is the authority and this
  page is the bug**.
- **Defaults are a convenience copy.** The authoritative, generated
  knob-to-default list is [`generated_nml_knobs.md`](generated_nml_knobs.md).
  The source of truth behind it is `src/core/rdb_config.F90`.

### Status words

| Word | Meaning |
|---|---|
| **default** | On unless you choose something else. |
| **opt-in** | Off until you set the knob. With the knob off, results are bit-identical to a build without the feature. |
| **available** | One of several choices for a selector (for example another equation of state). Not the default. |
| **refused** | A configure-time error. `validate_config` fails loud and `./rdb --validate-only case.toml` exits with code 3. |
| **experimental** | Supported and fully tested, but its answer has a known cost. The label describes the answer, not the code path. Only `ssp_rk2` carries it. |
| **retired** | The key still parses, but setting it fails loud and the message says why. |
| **reserved** | The enum value is fixed but not implemented. It is refused, never silently replaced by a default. |
| **validation-grade** | Works, but is not meant for production runs. |
| **not available (`—`)** | A documented absence. Each one has a row so it is not mistaken for an omission. |

### Jargon, defined once

| Term | Plain meaning |
|---|---|
| **bit-identical / byte-identical** | The output is exactly the same as before the feature existed. Most new knobs default off for this reason. |
| **fail-loud** | The model stops with a clear error instead of quietly doing something else. |
| **configure time** | Setup, before the first step. `./rdb --validate-only case.toml` runs only these checks. |
| **layer index** | Layers are numbered bottom-up. `k=1` is the bed and `k=nz` is the surface. |
| **`k_bot` / `k_top`** | `multilayer_state_t%k_bot` is the first layer that is really water, counting up from the bed. `k_top` is the first one counting down from the surface or ice base. They equal `1` and `nz` when no layer is a filler. |
| **filler / vanished layer** | A layer thinner than `H_VANISHED` (1.5e-4 m). It holds no water and takes no part in the physics. Tracers keep their last concentration there; deposits into it are refused (budgets book only what was accepted). |
| **closed face (partial step)** | A velocity face that is a wall for one layer, because that layer is a filler on one side. Switched by `[vcoord] zfixed_closed_faces`. |
| **BT / barotropic** | The fast, depth-averaged part of the split-explicit time step. The slow part is the baroclinic (layered) step. |
| **thermo cadence** | Closures that run once per thermodynamic step instead of every dynamics stage. |
| **ALE remap** | The vertical re-gridding step. Layers move to their target thicknesses and tracers are redistributed conservatively. |
| **PGF** | Pressure-gradient force. |
| **PV** | Potential vorticity. |
| **En** | The energy diagnostic (m²/s²) printed on the console. |
| **XFAIL (scoped)** | A test known to fail for a documented physical reason. It is pinned so the failure cannot grow unnoticed. |
| **MOM6** | The reference ocean model Roundabout follows. "MOM6 parity" means matching its behaviour or defaults. |

More acronyms: [`codebase/CONCEPTS.md`](codebase/CONCEPTS.md). Prose and
limitations: [`CAPABILITIES_AND_LIMITATIONS.md`](CAPABILITIES_AND_LIMITATIONS.md).
Physics and input reference: [`REFERENCE.md`](REFERENCE.md).

**Full notes in the archive:** [the original preface of this page](CLOSURE_MATRIX_ARCHIVE.md#a1)

## Contents

1. [Time stepping and the barotropic mode](#1-time-stepping-and-the-barotropic-mode)
2. [Vertical coordinates and ALE remap](#2-vertical-coordinates-and-ale-remap)
3. [Pressure gradient force](#3-pressure-gradient-force)
4. [Coriolis](#4-coriolis)
5. [Tracer advection and reconstruction](#5-tracer-advection-and-reconstruction)
6. [Equation of state](#6-equation-of-state)
7. [Vertical mixing](#7-vertical-mixing)
8. [Lateral closures and eddy parameterizations](#8-lateral-closures-and-eddy-parameterizations)
9. [Drag and surface stress](#9-drag-and-surface-stress)
10. [Subgrid topography: porous barriers and partial-step faces](#10-subgrid-topography-porous-barriers-and-partial-step-faces)
11. [Surface forcing, initial conditions and other fluxes](#11-surface-forcing-initial-conditions-and-other-fluxes)
12. [Sea ice](#12-sea-ice)
13. [Ice-shelf cavity](#13-ice-shelf-cavity)
14. [Boundaries](#14-boundaries)
15. [Diagnostics](#15-diagnostics)
16. [Tunable parameters](#16-tunable-parameters)
17. [Keeping this current](#17-keeping-this-current)
- [Appendix A: change history](#appendix-a-change-history)

---

## 1. Time stepping and the barotropic mode

The model uses a split-explicit step. A slow, layered (baroclinic) outer step
wraps a fast, depth-averaged (barotropic) loop. `[ocean.bt] split_scheme`
picks the outer step. Both schemes ship and both are tested; the stability suite
runs an `ssp_rk2` twin of every case whose input does not pin a scheme.

| Scheme or feature | Status | Knob (default) | What it does | Tests |
|---|---|---|---|---|
| `pred_corr` | **default** | `[ocean.bt] split_scheme = "pred_corr"` | MOM6 predictor-corrector. Neutrally stable to `ω·dt = 2`. Refused with `eulerian_z`, which pins `ssp_rk2`. Windowed tracer advection (`dt_tracer_advect_ratio > 1`; multi-rank bit-identical, `test_ocean_decomp_bitid_mpi` `drain_ratio*`) works under both schemes: window accumulator weight 0.5 per `ssp_rk2` stage, 1.0 for the `pred_corr` corrector (predictor accumulates nothing); drain budget weight `1/ocean_budget_stage_weight`. | `test_ocean_pred_corr`, `test_ocean_cor_ref_seiche`, `test_ocean_tracer_ratio_pc` |
| `ssp_rk2` | **experimental** (fully supported) | `split_scheme = "ssp_rk2"` | Two identical stages plus an SSP average. The only scheme for `eulerian_z`. Damps depth-mean (barotropic) waves by `cos(ω·dt)` and amplifies internal gravity waves by `√(1+(ω·dt)⁴/4)` in amplitude per step. Do not trust tides or surge under it without checking the [loss rate](CAPABILITIES_AND_LIMITATIONS.md#energy-errors-of-ssp_rk2). | `test_ocean_dyn_split`, `test_ocean_analytical` |
| Fast-loop wave damping (MOM6 `BEBT`) | **default** | `[ocean.bt] bebt` (`0.1`; `0.0` is neutral) | Damps barotropic gravity waves in the fast loop. | `test_ocean_barotropic_substep` |
| OM3-style barotropic step (MOM6 `DTBT`, `DTBT_RESET_PERIOD`) | opt-in; replaces `auto_n_inner`/`cfl_bt_safety` (refused together) | `[ocean.bt] dtbt` (unset), `dtbt_reset_period` (`-1`) | `1/dt_max² = ½(1+2·bebt)[(1/A_T)Σ g·D·dy/dx + Σ f²_corner]` over wet cells, global minimum; multi-rank (min over owned cells, ghost `h` refreshed first, `bt_halo = 0`); `dtbt < 0` is that fraction of `dt_max` (`0` means `-0.98`), `> 0` fixed seconds; `n_inner = ceiling(dt/step)`. Reset `0` re-derives `n_inner` every step from the live `Σh_layer`, `> 0` every that many seconds, `< 0` at setup only. | `test_ocean_bt_cfl` |
| BT forcing by depth-mean baroclinic PGF (MOM6 `BT_force`) | **default** | `bc_pgf_forcing` (`true`) | Keeps the baroclinic bottom-pressure gradient in the barotropic forcing. `false` is the legacy split. | `test_ocean_bt_baroclinic_forcing` |
| Per-layer bc-PGF correction (MOM6 `btstep_layer_accel`) | opt-in; **refused** with `zfixed_closed_faces` | `correction_bc_pgf` (`false`) | Adds a depth-mean-zero pressure response to each layer. Needs `[ocean.pgf] form = "fv_mom6"`. | `test_ocean_pgf_p_top_bc`, `test_ocean_zfixed_closed_faces` |
| Fast-loop Coriolis reference (MOM6 `ubt_Cor`) | **default** (follows the scheme) | none | Removes the Coriolis term already frozen into the slow forcing so it is not integrated twice. | `test_ocean_bt_cor_ref`, `test_ocean_cor_ref_seiche` |
| BT-correction fold weight (MOM6 `u_accel_bt`) | **default**: uniform, the only form | `correction_visc_rem`, `correction_h_weighted` are **retired** | Every layer gets the same barotropic increment. | `test_ocean_bt_correction_weight`, `test_ocean_visc_rem` |
| Viscous-remnant chain (MOM6 `av_rem` / `bt_rem`) | **default** on | `[ocean.bt] visc_rem_chain` (`true`) | One switch for the `visc_rem` producer plus `forcing_visc_rem`, `renorm_visc_rem` and `bt_rem_from_visc_rem`. Inert unless `bbl_glue` or `implicit_drag` is on. | `test_ocean_bt_rem_from_visc_rem`, `test_ocean_visc_rem` |
| Face-thickness mean for BT depth means | **default** `"hybrid"` | `[ocean.bt] frhat_scheme` (`"hybrid"` or `"arithmetic"`) | MOM6 `HVEL_SCHEME=HYBRID`. Active only with `zfixed_closed_faces`; otherwise it falls back to arithmetic. | `test_ocean_bt_frhat` |

**Why `ssp_rk2` is "experimental".** On `resting_stratified_channel.toml` (flat
bed, at rest, no energy source) `ssp_rk2` manufactures `En = 2.992E-05 m²/s²` by
day 25, where `pred_corr` holds `1.739E-09`. It also drains depth-mean waves: a
frictionless 12.4-hour wave keeps 0.6 % of its energy after 5 days at
`dt = 600 s`, where `pred_corr` keeps 98 %. So tides and surge should not be
trusted in `eulerian_z` runs, which only `ssp_rk2` accepts. See
[Energy errors of `ssp_rk2`](CAPABILITIES_AND_LIMITATIONS.md#energy-errors-of-ssp_rk2).
The label describes that cost. It does not deprecate the scheme. Do not close
the scoped XFAIL by raising `en_rest_max`.

**Full notes in the archive:** [full split-scheme table and notes (original text)](CLOSURE_MATRIX_ARCHIVE.md#a2)

## 2. Vertical coordinates and ALE remap

`[vcoord] vcoord_type` picks how layers are placed. Ten families ship. The
ALE remap then moves the layers to their target thicknesses. The remap method is
chosen separately by `[vcoord] remap_method`.

| Coordinate | Status | `vcoord_type` value | What it does | Tests |
|---|---|---|---|---|
| Sigma | **default** | `"sigma"` | Terrain-following: layers share `(H+η)` in fixed fractions. | `test_ocean_vcoord_interface_depths` |
| Z-sigma hybrid | **refused** | `"zsigma"` | The deep branch reads a dimensionless table as metres, so the whole column collapses into the bed layer. | `test_ocean_vcoord_hygiene`, `test_ocean_vcoord_interface_depths` |
| Z-star (MOM6 z*) | available | `"zstar"` (alias `zstar_lite`) | The `z_fixed` profile stretched per column by `(H+η)/H`. Accepts `zfixed_closed_faces`. Refused under a cavity and with wet/dry. | `test_ocean_vcoord_interface_depths`, `test_ocean_zstar_closed_faces` |
| Z-star, shelf form (MOM6 `SIGMA_SHELF_ZSTAR`) | available; **refused under a cavity** until validated there | `"sigma_shelf_zstar"` | A second name for `"zstar"`, the same coordinate bit for bit without an ice shelf. Under an ice draft the whole profile is squeezed into the water column, no layer thinner than MOM6's `min(zstar_h_min, (H+η)/nz)`. With more than centimetres of water, the layer at the ice base is live while `H > 1.5e-4·D/dz_1` m (`D` the bed depth, `dz_1` the nominal top layer). | `test_ocean_vcoord_sigma_shelf_zstar`, `test_ocean_vcoord_interface_depths`, `test_ocean_vcoord_hygiene` |
| Z-star / sigma hybrid | available | `"zstar_sigma"` | Sigma in shallow water, z*-style in deep water. | — |
| Z-star full (per column) | available; **slated for retirement** in favour of `"zstar"` | `"zstar_full"` | Fine z-zone at the surface over a terrain-following coarse zone. | `test_ocean_zstar_full_closed_faces` |
| Eulerian-Z | available | `"eulerian_z"` | `H·dsig(k)`; `η` is ignored. Refused with the default `pred_corr` scheme, so pin `ssp_rk2`. | — |
| Z-fixed (gprime) | available | `"z_fixed"` (aliases `z_levels`, `gprime`) | Fixed-depth interfaces; bed-side layers vanish to fillers. The only z-like family legal under an ice-shelf cavity. | `test_ocean_vcoord_hygiene`, `test_ocean_zfixed_k_bot` |
| Lagrangian / isopycnal | available | `"lagrangian"` (alias `isopycnal`) | Target equals the live layers, so the remap is a no-op. | — |
| Isopycnal (rho) | **validation-grade** | `"rho"` | Interfaces sit on prescribed density surfaces. Weakly stratified columns collapse. | — |
| Hybrid z*/isopycnal (HYCOM) | available | `"hycom"` | Isopycnal interior with a z* near-surface floor in metres. The production isopycnal coordinate. | `test_ocean_vcoord_hycom` |

The `lagrangian` row is not in the old table; the alias list is from
`src/ALE/rdb_vcoord.F90:730`.

### ALE remap methods

All methods conserve column integrals to round-off and are monotone.

| Method | `remap_method` | Order | What it does |
|---|---|---|---|
| Piecewise constant | `"pcm"` | 0 | Donor cell. Diffusive. |
| Piecewise linear | `"plm"` | 1 | Minmod-limited. |
| Piecewise parabolic | `"ppm"` (**default**) | 2 | Colella & Woodward 1984. |
| PPM, non-uniform H4 edges | `"ppm_h4"` | 2 (4th-order edges) | Thickness-weighted edge estimate; less spurious mixing. |
| Piecewise quartic | `"pqm"` | 4 to 5 | White & Adcroft 2008. Falls back to PPM when `N<5`. |

| Remap add-on | Status | Knob (default) | What it does | Test |
|---|---|---|---|---|
| Boundary-cell closure | opt-in | `[vcoord] remap_boundary_extrap` (`false`) | Makes the two outermost cells linear-exact instead of dropping to PCM. Recommended, with `pred_corr`, for quiescent runs over a sloping bed or under a sloping ice base on a coordinate that follows the slope: with the default closure a slow growth appears there. Uses the reference remap kernel, not the streaming one. | `test_remap_boundary_extrap` |
| Non-uniform-grid weights | opt-in | `[vcoord] remap_nonuniform_weights` (`false`) | Uses true layer thicknesses in the PLM and PPM stencils. Swaps PLM's limiter too. | `test_remap_nonuniform` |
| Streaming tracer kernel | on by default | `[vcoord] remap_kernel` (`"stream"`) | Default PPM tracer remap with k-parallel kernels over global scratch (no column stacks); agrees with `"reference"` to a few ulp (FMA contraction; bitwise once the remap files build without FMA). Both read fillers through their donor in the reconstruction stencil. Other methods, `nz <= 2`, boundary closure and non-uniform weights use the reference. | `test_ocean_remap_stream` |
| Concentration-form tracer remap | always on | none | The tracer remap reconstructs and integrates `c` (White and Adcroft 2008), bounds each target to the range of its contributing source stencils (under `remap_boundary_extrap` the two boundary cells' range is widened to the straight line they carry, so a linear profile is never clamped), gives an empty target (`h_new <= 0`) the mean of the source cell holding its bottom interface, and records the content the bounding moves in the remap budget slot. No read or write pool merge, no defect fold. | `test_ocean_remap_stream`, `test_ocean_remap_vanished` |

**Full notes in the archive:**

- [full vertical-coordinate table (original cells, MOM6 mappings, cavity envelope)](CLOSURE_MATRIX_ARCHIVE.md#a3)
- [ALE remap reconstruction, boundary closure and non-uniform weights (formulas and measurements)](CLOSURE_MATRIX_ARCHIVE.md#a4)

## 3. Pressure gradient force

`[ocean.pgf] form` picks the pressure-gradient discretisation.

| Variant | Status | Knob (default) | What it does | Tests |
|---|---|---|---|---|
| Montgomery potential | **default** | `form = "mont"` | Vertical recursion plus one horizontal difference. Valid on any bathymetry and vcoord; exact at rest in isopycnal columns. | `test_ocean_pgf_mont`, `test_ocean_pgf_fv` |
| FV-lite, FV-Wright | available | `form = "fv_lite"`, `"fv_wright"` | Finite-volume forms. Surface-relative. | `test_ocean_pgf_fv` |
| gprime | available | `form = "gprime"` | Two-layer reduced gravity; the interface term differences the interface HEIGHT `h_1 - b`, so a flat interface over a sloping bed is at rest. | `test_ocean_pgf_gprime` |
| FV-MOM6 | available | `form = "fv_mom6"` | MOM6 analytic finite-volume PGF with a pressure-stack surface BC. | `test_ocean_pgf_sigma_rest` |
| In-layer T/S reconstruction | opt-in; **refused** under `z_fixed` with a cavity | `reconstruct_for_pressure` (`false`), `recon_scheme` (`1`) | PLM or PPM T/S inside each layer. Exact at rest for linear EOS and linear T/S. FV-MOM6 only. | `test_ocean_pgf_reconstruct`, `test_ocean_pgf_sigma_rest`, `test_ocean_pgf_eos_fast`, `test_ocean_vcoord_hygiene` |
| In-situ-pressure density (MOM6 `RECONSTRUCT_FOR_PRESSURE=False`) | **default** (FV-MOM6, pressure-dependent EOS only) | `insitu_density` (`true`) | Evaluates density at in-situ pressure. `false` restores the potential-density integral. Refused with `[ocean.psurf] in_eos`. | `test_ocean_pgf_wright_analytic`, `test_ocean_pgf_eos_fast`, `test_ocean_pgf_insitu` |
| Exact along-face integral for the linear EOS | opt-in | `linear_eos_exact_face` (`false`) | FV-MOM6 with layer-mean density and `eos = "linear"`: replaces the two-column average of the layer pressure increment by the exact integral, as MOM6 does. On evenly spaced sigma layers with density linear in depth it removes the layer-to-layer error at rest; a depth-uniform part stays. On stretched layers the layer-mean density still leaves such an error. Refused with another `form`. A face with a vanished layer keeps the average. Where `mass_weight` acts it follows MOM6, which can be worse at rest: in the shelf-break column of `test_ocean_pgf_fv_mom6` the bed-layer error is 4.8e-5 m/s² by default and 8.7e-4 with the knob, about 18 times more. No effect (warning) with `reconstruct_for_pressure`, which has its own five-point rule, or with a nonlinear EOS (a five-point rule with `insitu_density = true`, the average without). | `test_ocean_pgf_linear_face` |
| Top-of-column load in the BC | opt-in | `p_top_in_bc` (`false`) | Adds `ms%p_top` to the pressure-stack surface BC. Required for a cavity whose draft varies. | `test_ocean_pgf_p_top_bc` |
| Reference densities | **default** | `[ocean.ic] rho_0` (`1035`) | One configured `ρ₀` feeds the Boussinesq divisor and the FV-MOM6 baseline. | `test_ocean_pgf_rho_ref` |
| Grounded-layer gate | **default** (Lagrangian vcoord only) | `[ocean.isopycnal] pgf_skip_nonoverlap` (`true`) | Zeroes the face PGF where a grounded isopycnal layer does not overlap its neighbour. | `test_ocean_pgf_grounded`, `test_ocean_lagrangian_staircase` |

**Full notes in the archive:** [full PGF table (method descriptions, measurements, costs, tests)](CLOSURE_MATRIX_ARCHIVE.md#a5)

## 4. Coriolis

`[ocean.coriolis] form` picks the Coriolis-advection scheme.

| Scheme or add-on | Status | Knob (default) | What it does | Tests |
|---|---|---|---|---|
| Sadourny enstrophy PV-flux | **default** | `form = "sadourny"` | Velocity form. | — |
| Sadourny energy-conserving | available | `form = "sadourny_energy"` | Transport form `q·vh` (MOM6 `SADOURNY75_ENERGY`). | — |
| Sadourny plus Hollingsworth-Källén guard | available | `form = "sadourny_hk"` | Arakawa-Hsu PV stencil. A pair-floored twin runs on partial-step z-level grids. | `test_ocean_coriolis_hk_vanished` |
| PV face interpolation | **default** `"centered"` | `pv_adv_scheme` (`"centered"`, or `"weno3"`, `"weno5"`, `"weno7"`) | Corner vorticity to face interpolation in the Sadourny path. WENO is upwind-biased (MOM6 `WENOVI*TH`). `weno5` and `weno7` need `nghost >= 3` and `4`. | `test_coriolis_multilayer` |
| Mass-consistent CorAdCalc | opt-in | `use_state_fluxes` (`false`) | The corrector reuses the predictor continuity's transports. Needs `sadourny_energy` and `pred_corr`. | `test_coriolis_multilayer` |
| `BOUND_CORIOLIS` clamp | opt-in | `bound_coriolis` (`false`) | Clamps the Coriolis term into the `(f+ζ)·v` range before the KE gradient. `sadourny_energy`, or `sadourny` (enstrophy) with `pv_adv_scheme = "centered"`; `sadourny_hk` and WENO PV fail loud. Inert on all-wet energy-form columns. | `test_coriolis_multilayer` (`bound_coriolis_enstrophy_*`) |
| PV corner thickness | **default** `"cell_mean"` | `corner_h` (`"mom6_area"` is available) | MOM6's area-weighted form. Algebraically identical above the `H_MIN_PV` floor. `sadourny_energy` only. | — |

The `pv_adv_scheme` and `use_state_fluxes` rows are not in the old table; they
come from `src/core/rdb_config.F90:207` and `:213`. The test links were checked
by `grep` in `tests/test_coriolis_multilayer.F90`.

**Full notes in the archive:** [full Coriolis table (HK pair floor, thin-layer behaviour, measurements)](CLOSURE_MATRIX_ARCHIVE.md#a6)

## 5. Tracer advection and reconstruction

Tracer transport has three separate reconstruction jobs: horizontal advection,
vertical (in-z) advection, and the conservative ALE vertical remap. They are
separate code paths even when they share a paper.

| Job or modifier | Status | Knob (default) | What it does | Tests |
|---|---|---|---|---|
| Horizontal tracer advection | **default** `"ppm"` | `[ocean.vmix] tracer_advection_scheme` | Van Leer-slope PPM edges, upwind pick, no swept-volume correction; x then y every step; the two cells next to a wall drop to first-order donor. | `test_ocean_tracer_ppm_h3` |
| Horizontal tracer advection, H3 | opt-in; also drives the windowed drain (`dt_tracer_advect_ratio > 1`, requires `tracer_recon = "ppm"`) | `tracer_advection_scheme = "ppm_h3"` | Huynh (1997) 3rd-order bounded edges, Colella & Woodward (1984) limiter, swept-volume flux (OM3 `PPM:H3`). Width-3 stencil. In the drain it replaces the CW parabola / WENO face value and is fed per-pass volumes. | `test_ocean_tracer_ppm_h3`, `test_ocean_tracer_ppm_h3_drain` |
| Vertical (in-z) advection | **default**, no knob | hardcoded | First-order upwind. | — |
| ALE vertical remap | **default** `"ppm"` | `[vcoord] remap_method` | See [section 2](#2-vertical-coordinates-and-ale-remap). | — |
| Positivity limiter | opt-in | `[ocean.continuity] ppm_limit_pos` (`false`) | Modifier on the continuity-PPM face values. | — |
| Positive-definite continuity | opt-in; **refused** with wet/dry | `positive_definite` (`false`) | `2·h_lim` PPM edge floor plus a per-donor outflux limiter. Creates no mass. | — |
| Consistent barotropic renormalisation | **default** | `renorm_consistent_flux` (`true`) | MOM6 `zonal_flux_adjust` behaviour at donor flips. | `test_continuity_multilayer`, `test_ocean_step_bt_mode` |

Two things a reader will get wrong. First, the ocean ALE remap does honour
`remap_method`; the horizontal advection edge scheme is chosen by `tracer_advection_scheme`, not `remap_method`. Second, there are two
separate PPM implementations (ALE remap and continuity) on purpose; each fits its
own loop and conservation constraint.

The windowed tracer-advection path (`[ocean.vmix] dt_tracer_advect_ratio`) is
not tabulated here yet. See the TODO comment at the end of
[section 16](#16-tunable-parameters). Under `ppm_h3` its drain packs every
horizontally advected tracer into one batch at configure time
(`[ocean.vmix] drain_tracer_batch`, `8`: tracers per flux/update launch;
bitwise identical for any value, memory grows with it); the tracer list is
frozen then, so a tracer registered later is never drained. The benchmark knob
`[ocean.tracers] n_load_tracers` (`0`) registers that many passive copies of
salinity to load every registry-driven operator; `0` registers none.
`[ocean.wombatlite] enable` (`false`) registers the 13 WOMBAT-lite tracers the same way (`ic_source` picks their
initial condition); `sources` (`false`) adds their light + ecosystem step; `sinking` (`false`, needs `sources`) sinks
detritus, detrital iron and CaCO3 coupled into the implicit vertical diffusion and adds the sediment pools, bottom
fluxes and burial; `gas_exchange` (`false`, needs `sources`) adds the air-sea exchange of CO2 into `dic` and O2 into `o2`
(Wanninkhof piston velocity, constant `xco2` / `xo2`, or the `co2_file` series); `runoff_loads` (`false`, needs `sources` and
`freshwater = "mass"`) puts `no3` / `det` / `dic` / `alk` into liquid runoff; `virtual_flux` (`false`, needs `sources` and the file
SSS restoring) adds virtual `no3` / `dic` / `alk` fluxes proportional to its salt flux; `dust_file` (needs `sources` and NetCDF;
`dust_var` `"SFe"`, `dust_factor` `+1`, `dust_under_ice` `"full"` | `"open_water"`) deposits a monthly dust-iron climatology into `fe`;
no file IC yet.

**Full notes in the archive:** [reconstruction primitives with file:line pointers, regime matrix, knob declarations, honesty notes](CLOSURE_MATRIX_ARCHIVE.md#a7)

## 6. Equation of state

| EOS | Status | Knob | Notes |
|---|---|---|---|
| Linear two-tracer | **default** | `[ocean.eos] eos = "linear"` | Uses the `[ocean.ic]` coefficients below. |
| Wright (1997) | available | `eos = "wright"` | Nonlinear. |
| Roquet et al. (2015) SpV | available | `eos = "roquet_spv"` | TEOS-10 class: 75-term specific-volume fit, ΔS = 24. Not with the `fv_wright` PGF. |
| Roquet et al. (2015) in-situ density | available | `eos = "roquet_rho"` | TEOS-10 class: 55-term density fit, ΔS = 32 (OM3's `ROQUET_RHO`). An independent fit from `roquet_spv`: they agree to ~1e-3 kg/m³, not bitwise. Not with the `fv_wright` PGF. The FV-MOM6 in-situ density PGF (`[ocean.pgf] insitu_density`, the default) has its own factored roquet_rho PCM + reconstruction kernels (Adcroft, Hallberg & Harrison 2008 analytic-FV form), so the combination VALIDATES and runs the in-situ path by default; `insitu_density = false` still opts into the potential-density integral explicitly. `test_ocean_eos_roquet_rho`, `test_ocean_pgf_roquet_rho`, `test_ocean_pgf_insitu :: thermobaric_face_matches_insitu_oracle_roquet_rho` / `rest_partial_steps_zero_pgf_roquet_rho`, `test_config :: roquet_rho_insitu_pgf_accepted` |

Both Roquet variants take the model's potential temperature and practical
salinity and convert them to CT and SR with the GSW-verified
`rdb_teos10_convert` (`roquet_model_ct`). **Answers changed 2026-10-13:** the
old conversion misplaced two polynomial terms. Over SP 0–42, θ −2 to 32 °C and
p 0/1000/5000 dbar the fix moves CT by up to 2.3e-2 °C and ρ by up to
4.5e-3 kg/m³. No regression golden selects either variant.

Linear-EOS reference state: `ρ = ρ_0 + β_S·(S−S_ref) − α_T·(T−T_ref)`.
`α_T` and `β_S` are **dimensional** (kg/m³ per unit). Multiply a fractional
coefficient by `ρ_0` first.

| Parameter | Knob | Default | Units | Test |
|---|---|---|---|---|
| `α_T` | `[ocean.ic] alpha_T` | `1.7e-4` | kg/m³ per °C | `test_ocean_linear_eos_knobs` |
| `β_S` | `[ocean.ic] beta_S` | `7.6e-4` | kg/m³ per PSU | `test_ocean_linear_eos_knobs` |
| `T_ref` | `[ocean.ic] T_ref` | `10.0` | °C | `test_ocean_linear_eos_knobs` |
| `S_ref` | `[ocean.ic] S_ref` | `35.0` | PSU | `test_ocean_linear_eos_knobs` |
| `ρ_0` | `[ocean.ic] rho_0` | `1035.0` | kg/m³ | `test_ocean_linear_eos_knobs` |

| Related choice | Status | Knob (default) | What it does | Test |
|---|---|---|---|---|
| Source of α/β for KPP `B_0` and double diffusion | **default** `"constant"` | `[ocean.vmix] buoyancy_coeffs` (`"constant"` or `"eos"`) | `"eos"` takes α and β from the active EOS. Byte-identical to `"constant"` under the linear EOS. | `test_ocean_eos_buoyancy` |
| Potential-density reference pressure | opt-in | `[ocean.eos] p_ref` (`0.0`) | Pressure that `ms%rho_layer` is referenced to. Horizontally uniform by design. | `test_ocean_eos_p_top` |
| T/S tracer convention | **default** `"pot_prac"` | `[ocean.eos] ts_convention` (`"pot_prac"` or `"cons_abs"`) | `"cons_abs"` makes the T/S tracers Conservative Temperature and Absolute Salinity (IOC/SCOR/IAPSO 2010): both Roquet et al. (2015) fits take T, S directly (no SR factor, no PT→CT, unit Jacobian); the heat capacity does not follow the convention — it is `[ocean.eos] c_p` (MOM6 `C_P`, default 3992 = ACCESS-OM3's value under CT/SA; TEOS-10 cp0 = 3991.86795711963, manual eq. 3.3.3, is opt-in). Fails loud unless `eos` is `roquet_rho`/`roquet_spv`. Under `cons_abs`: a file `[ocean.zinit]` holding θ/SP (`input_convention = "pot_prac"`, the default, as WOA) is converted on the host after interpolation, SA first (`SA = sr_from_sp(SP)`, Reference Salinity, no δSA) then `CT = ct_from_pt(SA, θ)`; `input_convention = "cons_abs"` reads CT/SA as is and is refused under a `pot_prac` model. `[ocean.bulk_flux]` evaluates its formulae and longwave emission at `θ = pt_from_ct(SA, CT)` of the top layer (heat content of precipitation keeps the model T with `c_p`). `[ocean.restore]` `restore_sst`/`restore_sss` are read in the model convention (OM3 restores toward a variable that is already Absolute Salinity). Derived diagnostics `temperature_pt` (θ, CMOR `thetao`) and `salinity_sp` (SP, CMOR `so`) are identity copies under `pot_prac`; under `cons_abs` `temperature`/`salinity` are CMOR `bigthetao`/`absso`. **Sea ice is allowed:** the coupler boundary converts once (ice side θ/SP: `sst_seam = pt_from_ct`, `ssurf_seam = sp_from_sr`, `tfw_seam = pt_from_ct(SA, CT_f)`; ocean side CT/SA: basal-flux available heat, frazil onset and heat, with `c_p` from the knob). **Cavity melt is allowed:** it solves in θ/SP on its own liquidus (see "Basal melt"). `c_p` is bounded to 3000-4500. | `test_ocean_eos_roquet`, `test_ocean_freezing_point`, `test_ocean_zinit`, `test_ocean_diag`, `test_ocean_bulk_forcing`, `test_ocean_frazil`, `test_ocean_ice_coupling` |
| Liquidus form | **default** `"linear"` | `[ocean.eos] tfreeze_form` (`"linear"` or `"teos_poly"`), `tfreeze_sat_frac` | `"teos_poly"` is the TEOS-10 polynomial `CT_f(SA, p, sat_frac)` (manual section 3.33; McDougall & Barker 2011), about −1.92 °C at SA = 35.16504, p = 0. Needs `ts_convention = "cons_abs"`. `tfreeze_sat_frac` (default 0 = no dissolved air) is ACCESS-OM3 parity (`TFREEZE_FORM = "TEOS_POLY"`). | `test_ocean_freezing_point` |
| Freezing-point coefficient set | **default** `"seaice"` | `[ocean.eos] tfreeze_set` (`"seaice"` or `"isomip"`) | Named liquidus sets. They differ by about 0.031 °C at S = 34.5, enough to flip the sign of an ice-shelf melt rate. | `test_ocean_freezing_point` |
| Top-of-column pressure in the EOS | opt-in | `[ocean.psurf] in_eos` (`false`) | Evaluates in-situ density at `p_top + hydrostatic`. | `test_ocean_eos_p_top`, `test_ocean_bl_under_ice` |

`validate_config` **warns** on cavity melt with a nonlinear EOS and
`buoyancy_coeffs="constant"`. A known, out-of-scope KPP `B_0` units issue is
recorded in the archive.

**Full notes in the archive:** [where α and β come from, consumer table, measured α values, known KPP units issue](CLOSURE_MATRIX_ARCHIVE.md#a8)

## 7. Vertical mixing

Vertical mixing only runs in 3D multilayer mode (it is a no-op at `nz=1`). Every
interior or boundary-layer closure adds its diffusivity into `kv` (momentum) and
`kt` (temperature). The salt diffusivity `ks` is derived from `kt` afterwards.
One assembly step applies floors, ceilings, smoothing and an optional guard.
The solve is implicit (backward-Euler tridiagonal).

| Closure | Status | Knob (default) | What it does | Tests |
|---|---|---|---|---|
| PP81 (Pacanowski-Philander) | **default** | `[ocean.vmix] use_closure` (`true`), `interior_closure` (`"pp81"`) | Richardson-number interior mixing (Pacanowski & Philander 1981). `interior_closure = "none"` drops it: the interior `kv`/`kt` are seeded each stage with the background (scalar, Henyey or Bryan-Lewis; `prandtl·kt + kv_bg` for momentum when `bkgnd_prandtl > 0`) and the other contributors add on top, as on the PP81 path (ACCESS-OM3 runs with no PP81). `use_closure` stays the master switch for the whole pipeline. | `test_ocean_pp81`, `test_ocean_vmix_no_pp81` |
| KPP (Large et al. 1994) | **default** | `[ocean.vmix] use_kpp` (`true`) | Boundary-layer overlay on PP81 with non-local transport, applied as an interface-flux divergence with interfaces next to a vanished layer closed, so the column conserves. Shortwave method `[ocean.thermo] kpp_sw_method` (`"mxl_sw"`). | `test_ocean_kpp*`, `test_ocean_buoyancy_flux`, `test_ocean_sw_bl_coupling` |
| EPBL (Reichl & Hallberg 2018) | opt-in; replaces KPP | `[ocean.epbl] enable` (`false`) | Energetics-based boundary layer with optional Langmuir term. Enabling it logs and disables `use_kpp`. | `test_ocean_epbl`, `test_ocean_sw_bl_coupling` |
| River mixing (`DO_RIVERMIX` / `RIVERMIX_DEPTH`) | opt-in; needs EPBL | `[ocean.epbl] rivermix_depth` (`0.0` m = off; OM3 40) | An external energy source for unresolved estuarine mixing: `E = max(0, 0.5·D·g·β_S·S_sfc·R·dt)` (J/m², `β_S = −ρ₀ dSV/dS` at the surface layer, `R = lrunoff + frunoff`, assembled once into `surface_flux%runoff` and seam-exchanged so ghost columns see it) is added to the surface convective forcing energy before its sign test (weighted by `nstar`, also feeding the convective velocity scale); an energy only, the mixing is not capped at `D`. `S_sfc` is the post-dilution surface salinity (matters only at point-source river mouths, where a very large river in one cell can lower `E` by tens of percent; negligible once runoff is spread). Refused at configure: negative or non-finite `D`, `D > 0` without EPBL (KPP), and `D > 0` with no `[ocean.dataovr] lrunoff`/`frunoff` file. Off at `0` (bit-identical). | `test_ocean_epbl` (`epbl_rivermix_*`), `test_ocean_decomp_bitid_mpi` (`runoff_river*`) |
| kappa-shear (Jackson, Hallberg & Legg 2008) | opt-in | `[ocean.kappa_shear] enable` (`false`) | Prognostic interior shear turbulence, added to the other closures. `at_vertex` selects the corner (MOM6 `VERTEX_SHEAR`) form. OM3 parity also needs `kappa_0 = 1.5e-5` (MOM6 `KD_KAPPA_SHEAR_0` defaults to `KD`), `kappa_trunc = 1.5e-7`, `max_inner_it = 25`, `massless_merge` with `massless_dz_mom6` (MOM6 `KAPPA_SHEAR_ELIM_MASSLESS` threshold `0.1*sqrt(dt*kappa_0)`) and `restrictive_tolerance_check` (MOM6 `USE_RESTRICTIVE_TOLERANCE_CHECK`). MOM6's `KAPPA_SHEAR_ITER_BUG` has no counterpart: the inner solve carries no dK/dQ term. | `test_ocean_kappa_shear`, `test_ocean_massless` |
| Cascade shear adjustment | opt-in; excludes kappa-shear | `[ocean.shear_adjust] enable` (`false`) | Interior shear mixing by a fixed list of solves over the layers an unstable column can mix, for GPU runs where the kappa-shear iteration dominates. Restores `ri_m` on a fixed list of merged grids (`coarsest_factor`, ..., 2, 1, 1 layers), capped at `c_r S l²`, less near bed and surface; the physical basis is Jackson, Hallberg & Legg (2008). Options, off by default: `bulk_length` (`l` for coarse vertical grids), `cap_start_shear` (the cap at long steps), `spread` (mixing past the edges of the layer) and, with it, `spread_energy` (one solve for the energy that sets how far). Tracer points only, turbulent Prandtl number 1, constants provisional. Vanished layers are left out of the solved column. Combines with ePBL by `"add"`, `"max"` or `"max_shear"`. GPU: run on one GH200 (nvfortran 26.9) at commit 104edec80 only, options off and `combine = "add"`: GPU unit tests 424 of 424, `benchmark_ale` 5 days within 0.03% of the CPU total energy, `closures_shadj` (`"add"`) bitwise the serial run on 1, 2 and 4 ranks. Later on the same GPU, without `spread_energy`: GPU unit tests 424 of 424, and `closures_shadj`, `closures_shadj_max` (`"max_shear"`) and `closures_shadj_opts` (`"max_shear"` and the three options; `bulk_length` changes nothing in that case, and nothing checks that `cap_start_shear` does) bitwise the serial run on 1, 2 and 4 ranks. `spread_energy`: GPU unit tests pass (424 of 424), not yet run on several ranks. | `test_ocean_shear_adjust`, `test_ocean_epbl_max_shear`, `test_config` |
| Tidal mixing (St Laurent / Simmons) | opt-in | `[ocean.tidal_mixing] enable` (`false`) | Bottom-intensified internal-tide diffusivity (St Laurent exponential profile). With `e_compute`, the energy input is `min(c_e·N_b, e_max)` (Jayne & St Laurent 2001); `tideamp_source`/`h2_source = "file"` read static 2-D `tideamp` and `h2` fields and fold the mask, `min_zbot` and roughness clamp into `c_e` at setup. OM3-parity refinements, all default to the legacy behaviour: `n2_bot_rough_avg` (near-bed `N²` averaged over the roughness height, Melet et al. 2013), `energy_limiter = "reinject"` (layer TKE capped at the `kd_max` equivalent, excess passed up; default `"clamp"` discards it), `bed_share = "lump"` (bed-layer power deposited in the first interior layer; default `"discard"`). `n2_layer_form = "mean_interfaces"` (layer `N²` = mean of the two bounding interface jumps over the thickness; default `"legacy"`, always used under Polzin). `profile = "polzin"` swaps the exponential for the Polzin (2009) algebraic profile in WKB-stretched height (`Φ = P·I_p·z_p*/(z_p*+z*)`, scale from `U`, `⟨h²⟩`, `N_b`, `N̄²`; Melet et al. 2013), through the same deposit/limiter sweep; constants `nu_polzin`, `nbotref_polzin`, `polzin_decay_scale_factor`, `polzin_scale_max_factor`, `polzin_min_decay_scale`; needs `e_compute`, default `"stlaurent"`. | `test_ocean_tidal_mixing`, `test_static_2d_reader`, `test_ocean_zfixed_k_bot` |
| Law-of-the-wall BBL mixing | opt-in | `[ocean.bbl_mixing] enable` (`false`) | Bottom-drag-driven tracer diffusivity. The BBL mean-KE loss `P_bbl` (per-face `u*` and BBL-mean along-face velocity, from the viscous BBL) times `effic` is spent along a column sweep from the bed: wall-law `Kd = κu*²z(D−z)/(u*D + \|f\|z(D−z))` (Killworth & Edwards 1999 rotation scale), power decaying upward with `1/λ = max(1/max_decay, \|f\|/u*)`, `Kd·Δz·max(N², Ω²)` bounded by the power left; unstratified interfaces fill to `kd_max`. Additive to `kt` only (the BBL viscosity stays `kv_bbl`); `use_omega`, `von_karman`, `kd_max` expose the OM3 values (`effic = 0.01`). Needs the per-face BBL (`bbl_glue` + bottom drag `hbbl > 0`), `c_d > 0`, thermodynamics; fails loud otherwise. Interface `N²` is the tidal kernel's `column_layer_n2`. Diagnostic `Kd_BBL`. | `test_ocean_bbl_mixing` |
| Penetrating shortwave (two-band, Paulson & Simpson 1977) | **default** (inert at `sw_pen_frac = 0`) | `[ocean.thermo] sw_pen_frac` (`0.0`), `sw_source` (`"net_heat"`), `sw_band_ratio`, `sw_zeta1`, `sw_zeta2`, `sw_bed_absorb_minthick` (`1.0` m) | Two-band exponential decay of a fraction of the surface heat. A vanished layer is transparent; the light left at the bed is absorbed, thickness-weighted, by the deepest live layers holding at least `sw_bed_absorb_minthick` of water (MOM6 `PEN_SW_ABSORB_MINTHICK`; `0` = the deepest live layer alone, which heated z* slivers just above `H_VANISHED` by hundreds of kelvin). The same band applies to the Manizza scheme. The EPBL SW TKE ledger still puts its opaque bed at `k_bot`. One transmission function is shared by the deposition kernel, the KPP `B_0` coupling (`kpp_sw_method`) and the EPBL SW TKE ledger (`epbl_sw_ctke`). | `test_ocean_sw_penetration` (incl. `sw_bed_*`), `test_ocean_sw_bl_coupling`, `test_ocean_ktop_consumers` |
| Penetrating shortwave (chlorophyll, Manizza et al. 2005) | opt-in | `[ocean.thermo] sw_scheme` (`"default"`; `"manizza05"`), `sw_chl_file`, `sw_chl_var` (`"CHL"`), `sw_nbands` (`3`), `sw_blue_frac` (`0.5`), `sw_opacity_coef`, `sw_chl_power`, `sw_opacity_land` (`10.0`) | Replaces the two-band profile: the WHOLE shortwave is split 0.42 visible (blue/red by `sw_blue_frac`) and 0.58 near-infrared, and each band decays as `exp(-kappa_n z)` with a per-column `kappa_n = a_n + b_n chl^p_n` from a monthly-cyclic chlorophyll climatology. Deposition, KPP `B_0` and the EPBL ledger consume the same per-column band opacities. Refuses a `sw_pen_frac` other than 0 or 1, and a missing file or variable. The flux-absorption floor (`PEN_SW_FLUX_ABSORB`) is not applied. | `test_ocean_sw_chl` |
| Convective adjustment | opt-in | `[ocean.conv] enable` (`false`; `kd_conv` `1.0`, `n2_thresh` `0.0`) | Raises `kt` and `kv` where `N² < n2_thresh`, below the active boundary layer. Never writes `ks`. | `test_ocean_convection` |
| Double diffusion | opt-in | `[ocean.ddiff] enable` (`false`) | Salt fingering plus diffusive convection. Folded into the heat/salt split, so `ks` and `kt` differ. | `test_ocean_double_diffusion` |
| Background mixing | opt-in; the two forms are mutually exclusive | `[ocean.vmix] bkgnd_profile` **xor** `bkgnd_henyey` (both `false`) | Bryan-Lewis depth profile, or a Henyey latitude factor on the scalar floors (Henyey et al. 1986; Harrison & Hallberg 2008). Henyey is refused on a cartesian grid. `bkgnd_prandtl > 0` (default `-1`, off) ties the interior momentum floor to the tracer background in use, `kv ≥ prandtl·kt_background + kv_bg`, so the latitude factor and `bkgnd_kd_min` reach momentum (OM3: `bkgnd_prandtl = 1`, `pp81_nu_bg = 0`). | `test_ocean_bkgnd_mixing`, `test_ocean_vmix_no_pp81` | `test_ocean_bkgnd_mixing` |
| Assembly gate (`vmix_assemble`) | **default** (inert) | `kv_max`, `kd_max` (`huge`), `kd_smooth_iterations` (`0`), `vmix_guard` (`false`) | Single floors, ceilings, smoothing and guard stage. All defaults are bit-identical. | `test_ocean_vmix_assembly`, `test_ocean_vdiff` |

Not built: the two-equation k-ε closure and the Galperin/Canuto stability
functions (they left with the coastal path), and the GLS-generic family.

The `Double diffusion` row is not in the old table, and the old text said no
double-diffusion contributor was shipped. The code disagrees: see
`src/core/rdb_config.F90:2129` and `tests/CMakeLists.txt:192`.

**Full notes in the archive:** [full vertical-mixing table, diffusivity assembly (C11), MOM6 mappings](CLOSURE_MATRIX_ARCHIVE.md#a9)

## 8. Lateral closures and eddy parameterizations

This section covers horizontal viscosity, mixed-layer restratification, eddy
thickness diffusion (GM), neutral tracer diffusion (Redi) and the eddy-energy
budget (MEKE).

| Closure | Status | Knob (default) | What it does | Tests |
|---|---|---|---|---|
| Constant ν_h floor | **default** | `[ocean.hvisc] nu_h` (`0.0`) | Scalar harmonic viscosity. | — |
| Smagorinsky Laplacian | opt-in | `lateral_closure = "smag"` (`"none"` default; `c_smag` `0.15`) | Strain-rate-scaled viscosity per face. | — (exercised by the multilayer tests) |
| Leith | opt-in | `lateral_closure = "leith"` (`c_leith` `1.0`) | Vorticity-gradient viscosity. | `test_ocean_leith` |
| Biharmonic, constant | opt-in | `nu_4` (`0.0`) | ∇⁴ with constant ν₄. CFL-capped. Under `smag_ah` or `leith_biharm` it is the floor of the flow-aware ν₄. | `test_ocean_hvisc`, `test_ocean_hvisc_biharm_zfixed` |
| Smagorinsky biharmonic | opt-in | `smag_ah` (`false`) | Flow-aware biharmonic, clamped to `[max(nu_4_bg, nu_4), nu_4_max]`. | `test_ocean_smag_ah`, `test_ocean_hvisc_biharm_zfixed` |
| Leith biharmonic | opt-in | `lateral_closure = "leith_biharm"` (`c_leith_bi` `0.0`) | MOM6 `LEITH_AH`. | `test_ocean_hvisc_leith_biharm` |
| Resolution-scaled viscosity | opt-in | `resoln_scaled_visc` (`false`; needs `[ocean.varmix] enable`) | Hallberg 2013 scaling. | `test_ocean_hvisc_resoln` |
| Thin-layer stress treatment | opt-in | `bound_thin_layer` (`false`; needs `stress_tensor`) | Griffies & Hallberg (2000) thin-layer form: Laplacian CFL bound scaled by `r = min(1, h_min/(h+ε))` at T and Bu; harmonic-type corner thickness `h_q = 2·h2uq·h2vq/(ε³+(h2uq+h2vq)·Σh_face)` that vanishes with any one face thickness; `h_u`/`h_v` masked by the T wet mask. Needed for stress-form Kh on z* columns with vanished layers. | `test_ocean_hvisc_thin_layer` |
| Point Laplacian floors (stress path) | opt-in | `kh_bg_at_points` (`false`; needs `stress_tensor`) | `max(nu_h, kh_vel_scale·Δ, kh_sin_lat·\|sin φ\|^p)` evaluated AT the T centre and AT the Bu corner (local latitude, local harmonic `Δ`), `max`-combined into the `ah_t`/`ah_q` seed; not a face mean (the sin floor is convex). Statics `kh_bg_t`/`kh_bg_q` built at configure. | `test_ocean_hvisc_kh_points` |
| Biharmonic inside the stress tensor | opt-in | `biharm_stress` (`false`; needs `stress_tensor` and `nghost >= 4`, refused with `no_slip` / `leith_biharm`) | Griffies & Hallberg (2000): `σ_xx = h_T(Kh·e − Ah·e²)`, `σ_xy = h_q·wet_q(Kh·s − Ah·s²)`, `e²/s²` the strains of the stress-form Laplacian; momentum-conserving, thickness-weighted, coast-masked. `Ah = max(max(nu_4, ah_vel_scale·Δ³), \|S\|(C_b·Δ⁴ + Δ⁶·f·\|S\|/(5V²)))` (`\|S\|` square-then-average; Smag/Coriolis terms from `smag_ah` / `bound_coriolis_biharm`). Joint bound: Laplacian first, `Ah ≤ ρ·r·Ah_max`, `ρ = 1 − Kh/(r·Kh_max)`, `Ah_max = bound_coef·0.5/(dt·D4)` from the discrete stencil (`c_b·Δ⁴/(64·dt)` on a uniform square grid). Replaces the velocity-form `nu_4`/`smag_ah` add-on (`nu_4` becomes the constant `AH`; `nu_4_bg`/`nu_4_max` unused). | `test_ocean_hvisc_biharm_stress` |
| Latitude ν_h floor | opt-in | `kh_sin_lat` (`0.0`), `kh_pwr_of_sine` (`4.0`) | `max(floor, kh_sin_lat·\|sin φ\|^p)` at face-centre latitude, max-combined into `ah_face_*` under the closures (MOM6 `KH_SIN_LAT`). Refused on a cartesian grid. | `test_ocean_hvisc_om3_floors` |
| Biharmonic velocity-scale floor | opt-in | `ah_vel_scale` (`0.0`; needs `smag_ah`) | Background `max(nu_4_bg, nu_4, U·(Δ²)^(3/2))`, `Δ²` the harmonic mean of the T-cell dx², dy² (MOM6 `AH_VEL_SCALE`). | `test_ocean_hvisc_om3_floors` |
| Coriolis bound on Smagorinsky biharmonic | opt-in | `bound_coriolis_biharm` (`false`; needs `smag_ah`), `bound_coriolis_vel` (`6.0`) | `A = \|S\|(C_b·Δ⁴ + Δ⁶·f_max·\|S\|/(5V²))`, `f_max` the largest `\|f\|` of the T cell's four corners (MOM6 `BOUND_CORIOLIS_BIHARM`; Griffies & Hallberg 2000). | `test_ocean_hvisc_om3_floors` |
| Live velocity-scale ν_h | opt-in | `kh_vel_scale_live` (`0.0`) | `Kh = U·dx·\|u\|`. | `test_ocean_hvisc_aniso` |
| Anisotropic ν_h | opt-in | `kh_aniso` (`0.0`) with `aniso_dir`; stress-tensor path only | Smith & McWilliams 2003. | `test_ocean_hvisc_aniso` |
| Stress-tensor Laplacian | opt-in | `stress_tensor` (`false`) | Thickness-weighted stress-divergence form, free-slip walls. Refused with `zfixed_closed_faces`. | — |
| Per-face harmonic clamp | opt-in | `bound_kh` (`false`; `bound_coef` `0.8`) | MOM6 `BOUND_KH`. Load-bearing on the split-explicit path. | `test_ocean_hvisc_kh_bound` |
| Fox-Kemper ML restratification | opt-in | `[ocean.foxkemper] enable` (`false`; needs EPBL) | Mixed-layer eddy overturning, computed and applied on every dynamics step (independent of `dt_therm_ratio`; the MLD filter advances by the dynamics dt). | `test_ocean_foxkemper`, `test_ocean_mle_zfixed`, `test_ocean_dyn_split` (`split_mle_every_step_independent_of_therm_ratio`) |
| Gent-McWilliams thickness diffusion | opt-in | `[ocean.gm] enable` (`false`; needs `[ocean.slopes] enable`) | Eddy-induced bolus transport. `use_fgnv` (`false`; needs `[ocean.wavespeed] enable`) replaces the local streamfunction by the Ferrari, Griffies, Nurser & Vallis (2010) vertical boundary-value solution `c^2 psi'' - N^2 psi = -N^2 psi_unlim`, `psi = 0` at surface and bed, with `psi_unlim` amplified by `(1+fgnv_filter_scale)`, `c^2 = fgnv_filter_scale * cg1^2` (`fgnv_c_min` accepted for parity, not applied) and `N^2 >= (fgnv_strat_floor*Omega)^2`; the limiter chain runs unchanged on the solved psi. `gm_src` (MEKE's GM source) is the local-form PE release `rho0/4 Sum KH S^2 N^2 h` unless `gm_src_form = "work"` (`"local"` default; OM3 `MEKE_GM_SRC_ALT = False`): then it is the potential-energy release rate of the FINAL limited bolus transports (FGNV, EBT structure and limiters included), per face from the layer and interface terms `g[Sum_k uhD_k dRho_k ebar_k + Sum_K U_K (D_R - D_L)]` (`U_K` the transport above interface K, `D = (rho_below - rho_above) e_K`), averaged to cells as `0.5/A` of the four faces, computed after `uhD` is final and before it is applied; Boussinesq `g`, T/S from the slopes slot's thermo-cadence copies. | `test_ocean_gm`, `test_ocean_gm_zfixed`, `test_ocean_slopes_datum`, `test_ocean_gm_fgnv`, `test_ocean_gm_work` |
| GM vertical structure of KhTh (MOM6 `KHTH_USE_EBT_STRUCT`) | opt-in | `[ocean.gm] use_ebt_struct` (`false`; needs GM and `[ocean.wavespeed] enable` + `use_ebt`, refused otherwise) | At each interior interface the post-CFL-clamp 2-D face KhTh (base, Visbeck and MEKE together) is multiplied by the mean of the two columns' EBT structure in the layer above the interface (Hallberg 2013; Killworth & Blundell 2003), in the streamfunction and in the `gm_src` that MEKE reads. Structure 0 (degenerate column) gives KhTh 0, not floored. | `test_ocean_gm` |
| Redi neutral tracer diffusion | opt-in | `[ocean.redi] enable` (`false`), `check_diffusive_cfl` (`false`), `max_diffusive_cfl` (`-1`, off) | Along-isopycnal diffusion (Griffies et al. 1998; Shao et al. 2020 operator). Refused under a cavity. The two CFL knobs are the OM3 `CHECK_DIFFUSIVE_CFL` / `MAX_TR_DIFFUSION_CFL` (`True` / `2.0`): `max_diffusive_cfl > 0` caps each face coefficient so the cell CFL `2·Σ KhTr·dt·dy/dx / area` stays at or below it, and `check_diffusive_cfl` subcycles the flux `n_itt = ceil(max CFL)` times at `dt/n_itt`. Both off is bit-identical. `tracer_batch` (`4`) sets how many tracers the fast path (the engine's default build) handles per launch; bitwise identical for any value, memory grows with it. Neutral diffusion replaces the along-coordinate Laplacian: OM3 parity is `[ocean.hdiff] kappa_h = 0`, and `kappa_h > 0` with Redi on warns at configure. | `test_ocean_redi`, `test_ocean_redi_zfixed` |
| MEKE | opt-in | `[ocean.meke] enable` (`false`; needs GM) | Prognostic eddy kinetic energy. | `test_ocean_meke` |
| MEKE backscatter | opt-in | `[ocean.meke] backscatter` (`false`) with `backscatter_visc_coeff_ku` | Negative-viscosity energy return. Needs `enable`, a per-face harmonic viscosity (as for `ku_visc_coeff`) and a biharmonic backstop, refused otherwise. The coefficient is MINUS MOM6's `MEKE_VISCOSITY_COEFF_KU`: a positive MOM6 value (OM3's 1.0) is NOT backscatter, use `ku_visc_coeff`. | `test_ocean_meke_backscatter` |
| MEKE eddy viscosity (MOM6 `MEKE_VISCOSITY_COEFF_KU`) | opt-in | `[ocean.meke] ku_visc_coeff` (`0.0`; needs `enable` and a per-face harmonic viscosity: `lateral_closure` `leith`/`smagorinsky`, `kh_vel_scale_live > 0` or `kh_sin_lat > 0`; refused otherwise and when negative) | MOM6's sign: `coeff·√(2·E)·Lmix` is added to the per-face harmonic viscosity, capped at the explicit-Laplacian stability bound (never below the resolved value). A negative MOM6 value is backscatter: `backscatter = true` with `backscatter_visc_coeff_ku` = minus it. | `test_ocean_meke_backscatter` |
| Along-coordinate tracer Laplacian | opt-in | `[ocean.hdiff] kappa_h` (`0.0`) | Diffusion along the model coordinate, not neutral surfaces. | — |

`lateral_closure` is fail-loud: an unknown or unimplemented tag aborts at
configure. The knob spellings for the Smagorinsky Laplacian (`lateral_closure =
"smag"`) and the stress-tensor form (`stress_tensor`) were corrected from the old
table; the evidence is in the commit message.

**Full notes in the archive:**

- [viscosity notes (CFL cap, BOUND_KH, free-slip, biharmonic composition)](CLOSURE_MATRIX_ARCHIVE.md#a10)
- [full original closure table](CLOSURE_MATRIX_ARCHIVE.md#a11)
- [Fox-Kemper restratification (B5), including partial-step faces](CLOSURE_MATRIX_ARCHIVE.md#a12)
- [Gent-McWilliams (GM) and Redi, including partial-step faces and the MOM6 divergence note](CLOSURE_MATRIX_ARCHIVE.md#a13)
- [MEKE and MEKE backscatter](CLOSURE_MATRIX_ARCHIVE.md#a14)

## 9. Drag and surface stress

Three momentum sinks and sources live here: the wind stress, the bottom drag and
the ice-shelf top drag. The implicit folds put stress or drag into the
backward-Euler vertical-friction solve so thin layers stay stable.

### Wind stress

| Mode | Status | Knob (default) | What it does | Test |
|---|---|---|---|---|
| Top-layer stress | **default** | `[ocean.vmix] direct_stress` (`false`) | Stress lands in the surface layer. Generates Ekman and mixed-layer shear. | — |
| Distributed stress | opt-in | `direct_stress = true` (`hmix_stress` `20.0` m) | Spreads stress over the top `hmix_stress` metres. | — |
| Implicit fold | opt-in | `[ocean.vdiff] implicit_stress` (`false`) | Folds stress into the vdiff surface row. Incompatible with `direct_stress`. | `test_ocean_vdiff_implicit_stress_drag` |

### Bottom drag

`form` defaults to `"quadratic"`, but `cd`, `r` and `hbbl` all default to `0.0`
(`src/core/rdb_config.F90:1229` to `1237`). A coefficient of zero switches that
branch off, so no drag acts until you set `cd` or `r`.

| Form | Status | Knob (default) | What it does | Tests |
|---|---|---|---|---|
| Quadratic | form **default** | `[ocean.bdrag] form = "quadratic"`, `cd` (`0.0`, typical `2.5e-3`) | Log-layer drag `-C_d·\|U\|·u/h`. | — |
| Linear (Rayleigh) | available | `form = "linear"`, `r` (`0.0`, 1/s) | `-r·u`. | — |
| Bed layer = first live layer | **default** | none | Every bottom-drag form sits on the first live layer (`kb_live`), not on a vanished sliver. | `test_ocean_zfixed_k_bot`, `test_ocean_bottom_drag_live_kbot` |
| HBBL-distributed | opt-in; required with `zstar_full` | `[ocean.bdrag] hbbl` (`0.0` m) | Spreads stress over the bottom `hbbl` metres. | — |
| Split-apply implicit | opt-in | `[ocean.bdrag] implicit` (`false`) | Backward-Euler drag. | — |
| Implicit fold into vdiff | opt-in | `[ocean.vdiff] implicit_drag` (`false`) | Drag on the vdiff bed-row diagonal. Exclusive with `implicit`. | `test_ocean_vdiff_implicit_stress_drag` |
| MOM6 `BOTTOMDRAGLAW` (BBL glue) | **default** (inert with no drag set) | `[ocean.vdiff] bbl_glue` (`true`; needs `hvel_mom6`) | Moves the drag into the vertical viscosity (MOM6 `set_viscous_BBL`). Replaces the explicit, split-apply and fold drag on the layers. | `test_ocean_vdiff_bbl` |
| MOM6 momentum face thickness | **default** | `[ocean.vdiff] hvel_mom6` (`true`) | MOM6 `hvel` and `h_shear` in the friction solve. | `test_ocean_vdiff_bbl` |

The `bbl_glue` and `hvel_mom6` defaults were `false` in the old tunable table.
The code says `true`: `src/core/rdb_config.F90:1601` and `:1638`.

### Ice-shelf top drag (`[ocean.tdrag]`)

Needs `[ocean.cavity_dyn] enable`. A face is under ice if **either** neighbouring
cell is, so the calving-front face is dragged. With `[ocean.cavity_melt]` on,
the melt and the momentum drag share one `C_d`; a disagreeing `cdrag_top` is
refused. `cd` defaults to `0.0` (`src/core/rdb_config.F90:1276`), so set it
(`2.5e-3` is the ISOMIP+ value) for a quadratic drag.

| Form | Status | Knob (default) | What it does | Tests |
|---|---|---|---|---|
| Master switch | opt-in | `[ocean.tdrag] enable` (`false`) | Mirror of the bottom drag at `k=nz`. | `test_ocean_top_drag` |
| Quadratic | form **default** when enabled | `form = "quadratic"`, `cd` | ISOMIP+ log-layer drag. | `test_ocean_top_drag` |
| Linear | available | `form = "linear"`, `r` | Rayleigh drag with a closed-form spin-down. | `test_ocean_top_drag` |
| HTBL-distributed | opt-in | `htbl` (`0.0` m) | Spreads stress over the top `htbl` metres. | `test_ocean_top_drag` |
| Implicit in the drag kernel | opt-in | `implicit` (`false`) | Backward-Euler form of the drag. | `test_ocean_top_drag` |
| Implicit fold into vdiff | opt-in | `[ocean.vdiff] implicit_top_drag` (`false`) | Drag on the `k=nz` diagonal; wind is masked under cover. Exclusive with `implicit` and `htbl > 0`. | `test_ocean_top_drag` |
| Stress magnitude `stress_top` | **default** when enabled | none | Feeds `stress_shelf`, which KPP and EPBL read. | `test_ocean_bl_under_ice` |
| Under-ice `u_*` for KPP and EPBL | **default** when top drag or melt is on | `[ocean.tdrag] enable`, else `[ocean.cavity_melt] enable` | `u_* = √((stress_mag + stress_shelf)/ρ₀)`. | `test_ocean_bl_under_ice` |

**Full notes in the archive:**

- [wind-stress table (original cells)](CLOSURE_MATRIX_ARCHIVE.md#a15)
- [bottom-drag table (original cells, BBL glue formulas, kb_live rule)](CLOSURE_MATRIX_ARCHIVE.md#a16)
- [ice-shelf top drag (face rule, one-C_d rule, original cells)](CLOSURE_MATRIX_ARCHIVE.md#a17)

## 10. Subgrid topography: porous barriers and partial-step faces

Two independent, per-layer face gates. **Porous barriers** narrow a face
continuously for a sill the grid cannot resolve. **Partial-step closure** shuts a
face completely for a layer the coordinate has already declared dead. The
effective width is the product `dy_eff = dy_cu · por_face_area_u · open_u`.

| Scheme | Status | Knob (default) | What it does | Tests |
|---|---|---|---|---|
| Porous barriers (Adcroft 2013) | opt-in | `[ocean.porous] enable` (`false`) | Per-layer open-area fraction from a three-parameter along-face fit; narrows continuity and transport-Coriolis fluxes, and the barotropic widths. Refused with wet/dry; composes with `bt_halo > 0` (widths re-exchanged per solve). Multi-rank bit-identical. | `test_ocean_porous` |
| Porous data source | **default** `"resolved"` | `source` (`"resolved"`; `"file"` is refused) | `"resolved"` samples the resolved bathymetry. It is a proxy that sees only variation along the face. | `test_ocean_porous` |
| Porous interface height | **default** `"max"` | `eta_interp` (`"max"`, `"min"`, `"arithmetic"`, `"harmonic"`) | `"max"` blocks the least. | — |
| Porous masking depth | **default** | `masking_depth` (`0.0` m) | Faces shallower than this stay fully open. | — |
| Partial-step z-level face closure (Adcroft, Hill & Marshall 1997; Losch 2008) | opt-in; **required** over a stepped `z_fixed` bed | `[vcoord] zfixed_closed_faces` (`false`) | A face where a layer is a filler on either side becomes a free-slip wall for that layer. Works with `z_fixed`, `zstar`, `zstar_full`. Single-rank. | `test_ocean_zfixed_closed_faces`, `test_ocean_zfixed_bt_seiche`, `test_ocean_zfixed_cor_ref`, `test_ocean_zstar_full_closed_faces`, `test_ocean_zstar_closed_faces`, `test_ocean_bt_upstream_zfixed`, `test_ocean_hvisc_biharm_zfixed`, `test_ocean_gm_zfixed`, `test_ocean_mle_zfixed`, `test_ocean_coriolis_hk_vanished` |

With `zfixed_closed_faces` off, `z_fixed` is **refused** wherever a wet face joins
two columns whose bed lies in different nominal layers. Flat or step-free beds
stay accepted. With the knob on, these stay **refused**: wet/dry,
`stress_tensor` (and so `kh_aniso`), `correction_bc_pgf`, and `pred_corr` with
`[ocean.bc] mask_wall_velocity = false`.

Seven consumers change when the knob is on: continuity, the barotropic
renormaliser, transport Coriolis, the layer-velocity mask, `kappa_h`, the
harmonic and biharmonic viscosity (free-slip), and the momentum vertical
friction. GM, Redi and Fox-Kemper compose with it through each face's open
column.

**Full notes in the archive:**

- [porous barriers, proxy caveats, multi-rank behaviour](CLOSURE_MATRIX_ARCHIVE.md#a18)
- [partial-step closure (mask construction, every consumer, exclusions, measurements)](CLOSURE_MATRIX_ARCHIVE.md#a19)

## 11. Surface forcing, initial conditions and other fluxes

### Initial conditions (analytical seeds)

| Seed | Status | Knob | Test |
|---|---|---|---|
| Uniform T and S | **default** | `[tracer] initial_temperature`, `initial_salinity` | `test_ocean_salinity_ic` |
| Linear-in-layer T(z) (bed `k=1` to surface `k=nz`) | available | `[tracer] T_init_bottom` and `T_init_surface` (both non-zero) | `test_ocean_eady_ic` |
| Isolated balanced warm/cold-core vortex (geostrophic, gradient-wind, or at rest) | opt-in | `[ocean.ic] ic_config` (`""`) `= "balanced_vortex"`, `vortex_x0`, `vortex_y0`, `vortex_radius`, `vortex_hv`, `vortex_dT`, `vortex_T_surf`, `vortex_dT_dz`, `vortex_balance` (`"geostrophic"`) | `test_ocean_balanced_vortex` |
| Linear-in-layer S(z) | available | `[tracer] S_init_bottom` and `S_init_surface` (both non-zero; one alone fails loud) | `test_ocean_salinity_ic` |

### Boundary and surface fluxes

| Flux | Status | Knob (default) | What it does | Tests |
|---|---|---|---|---|
| Surface heat and salt (top layer) | scalar | `[ocean.thermo] q_heat`, `q_salt` | Uniform scalar fluxes. | `test_ocean_surface_flux` |
| Flux component set | opt-in | `[ocean.forcing] enable_components` (`false`) | Per-component 2D fields (`q_sw`, `q_lw`, mass fluxes, `p_surf`, ...). `Q_heat` and `Q_salt` become derived views. | `test_ocean_surface_forcing_type` |
| Surface fresh-water mass flux, virtual form | opt-in | `[ocean.forcing] freshwater` (`"none"`; `"virtual"`; `"mass"` is the next row) | `F = lprec + fprec + evap + lrunoff + frunoff` (kg m-2 s-1, into the ocean; `evap` is stored <= 0) becomes the virtual salt flux `salt_fw = -S_surf*F` (first live layer, positive salinifies, Griffies et al. 2001) summed by the assembler next to `salt_flux`/`salt_ice`; no column mass moves, and the enthalpy of those fluxes drops out of `Q_heat` (mass at the surface temperature changes nothing). `vprec`, `seaice_melt` and the cavity are not in `F`. Under `scheme="cice"` the rain through the ice stays in the hand-over so both shares of the rain dilute. Needs `enable_components`; refused with SIS2-derived ice at `ncat = 1` (lumped `aice0 = 1`) and with `[ocean.ice] snowfall /= 0` (the ice's own open-water snow path would count twice); `"none"` is bit-identical. | `test_ocean_surface_freshwater`, `test_ocean_restart_engine`, `test_ocean_decomp_bitid_mpi` |
| Surface fresh-water mass flux, real Boussinesq mass | opt-in | `[ocean.forcing] freshwater = "mass"`, `fw_evap_cfl_limit` (`0.8`, range (0, 1): 1 is refused, and no layer is ever taken below `2*H_VANISHED`) | The net open-ocean flux snapshot `fw_net = lprec + fprec + evap + lrunoff + frunoff + (seaice_melt + vprec)` (one assembly per thermo step, restart state) moves real volume `dh = fw_net·dt/ρ₀` into / out of the first live layer (`ocean_surface_fw_mass_step`, in the stage right after the surface-flux apply: weight 0.5 per ssp_rk2 stage, `chain_weight` in the split stage, 1 in the deferred `diabatic_first = false` thermo block). Evaporation takes `min(left, f·h_k, h_k − 2·H_VANISHED)` from each live layer going down (`f = fw_evap_cfl_limit`, the unmet remainder passes down the column; a column that cannot supply it is clamped, counted and fatal). Temperature is not touched (every mass flux joins/leaves at the layer's own `T`; the heat content `dh_k·T_k` is booked into the surface heat budget and `heat_content_*` drop out of `Q_heat`); salinity, pseudo-salt, passive tracers and ideal age keep their content (`c ← c·h0/hn`). `Q_salt` keeps the virtual `salt_fw` for the KPP/EPBL buoyancy `B_0`; the tracer deposit reads `Q_salt_tracer = Q_salt − salt_fw`. `bt_eta` is re-derived before the ALE remap. Needs `enable_components` + thermodynamics; sea ice only as the CICE-port scheme with `update_ocn_f` + `[ocean.psurf] enable`/`ice_load` (the hand-off then writes `seaice_melt = fresh` and `salt_ice = 1000*fsalt`; the ice weight `g_bt*(rho_i*vice + rho_s*vsno)` rides `p_surf` (`[ocean.psurf] ice_load`, with `ice_load_balance_ic` lowering the cold start by the displaced water; the atmosphere's pressure joins `p_surf` only via `atm_load`); the SIS2-derived ice is refused), refused with the cavity, wet/dry, `eulerian_z`/`lagrangian`, the UNSPLIT solver (`n_inner < 1` without `auto_n_inner`/`dtbt`: no remap, no `bt_eta` re-derive), and `dt_tracer_advect_ratio > 1` unless `dt_therm_ratio > 1` with `diabatic_first = false`; runoff is spent as real volume too once `[ocean.dataovr] lrunoff / frunoff` supplies it (next row); river mixing is the EPBL energy term `[ocean.epbl] rivermix_depth` (see the EPBL row). | `test_ocean_surface_fw_mass`, `test_config`, `test_cice_closure` (`cice_*_mass`, `ice_load_no_flow`, `ice_load_drift`, `psurf_*`, `cice_closure_mass_ratio8_deferred`), `test_ocean_decomp_bitid_mpi` (`cice_ice_fw_mass*`) |
| Runoff reader (`lrunoff`, `frunoff`) | opt-in | `[ocean.dataovr] lrunoff_file/_var/_scale/_add`, `frunoff_*` (kg m-2 s-1, into the ocean, model grid, wet cells only); needs `[ocean.forcing] freshwater = "virtual"` or `"mass"` (refused under `"none"`, where nothing reads the slot) | Same windowed per-rank reader and shared time mode (linear / cyclic / static) as every `[ocean.dataovr]` tag; no atmosphere prerequisite. Writes `surface_flux%lrunoff/frunoff`, which the assembler folds into `fw_net` (real volume under `"mass"`, at the layer temperature) or into the virtual salt flux (`"virtual"`). `frunoff` also writes `q_fus_rof = -L_f*frunoff` (`L_f = ICE_LAT_FUS`, W m-2, one owner: the reader's apply), summed into `Q_heat` by both assembler kernels (under an ice shelf: see the next row), so calving cools its top layer by `L_f*frunoff*dt/(rho0*cp*h)`. A non-zero (or non-finite) value on a LAND cell is fatal, rank-uniformly (int64 count over owned cells), checked at the first read and whenever a new record has been read: that mass would vanish silently. Files come from `tools/om_runoff_to_model.f90` (conservative remap of a lon-lat product such as the JRA55-do `friver` / `licalvf`, Tsujino et al. 2018, with land values moved to the nearest wet coastal cell, in-domain total asserted, out-of-domain mass discarded and reported, `--global` makes any discard fatal). IAF multi-file lists, river mixing and the sea-ice hand-off are not part of it. | `test_ocean_runoff`, `rdb_om_runoff_to_model_selftest`, `test_config`, `test_ocean_decomp_bitid_mpi` (`runoff_mass`, `runoff_mass_fold`) |
| Runoff under an ice shelf | with `[ocean.cavity_dyn]` and a runoff file | `[ocean.forcing] runoff_under_shelf` (`"conserve"`; `"mom6"`) | On a covered cell `lrunoff` and `frunoff` enter the first live layer under the ice in full, as a virtual salt flux at that layer's temperature: no volume, also with `[ocean.cavity_melt] freshwater = "mass"`. Rain, snow, evaporation and every other atmospheric term stay off it. `"conserve"` keeps the cooling `q_fus_rof` too, so heat and salt close. `"mom6"` drops that cooling on covered cells: MOM6's `add_shelf_flux` scales the latent heat by the open fraction and leaves the runoff alone. The console heat budget closes there too: the dropped heat is never booked. Ice-shelf basal melt that a runoff product already contains (Antarctic freshwater files often do) must be taken out of the file when `[ocean.cavity_melt]` is on, or it is counted twice; with it off, leave it in: the file is then its only source. Refused under `[ocean.forcing] freshwater = "mass"`, like every cavity. | `test_ocean_cavity_file_forcing`, `test_ocean_surface_freshwater` (`fw_cover_runoff`), `test_ocean_restart_engine` (`cavity_files`) |
| Bulk air-sea fluxes off a prescribed atmosphere (JRA55-do) | opt-in, ocean + sea ice | `[ocean.atm_forcing] enable` + `[ocean.bulk_flux] enable` (`false`, required together) | Large & Yeager (2004, 2009) column kernel over the `atm_state_t` nine-field provider: wind rotated onto the grid axes (`angle_dx`), relative wind against the live surface current, writes `q_sens`/`q_lat`/`q_fus`/`evap`/`q_sw`/`q_lw`/`lprec`/`fprec`/`p_surf_atm` as components (`q_fus = -L_f*fprec`, the cooling of melting the open-water snow; skipped when `[ocean.ice] snowfall /= 0`, where the ice delivers that share), open-water-weighted (`ice%part_size(:,:,0)`) when sea ice is enabled; stress averaged onto the C-grid faces and seam-refreshed. Under moving ice (`[ocean.ice] dynamics`, either scheme) the stress is not weighted here: it is published to the ice (`ice%tau_a_x/y`) and the ocean gets `(1 - a) tau_wind` + the drag of the last ice step. Sea-ice seam (`ice_atm_forcing_from_atm`, OM3 C2c-3b): a SEB linearisation at `T_s = 0 degC` with Large & Yeager's constant over-ice transfer coefficients (`C_D = C_H = C_E = 1.63e-3`, no Monin-Obukhov iteration) feeds `atm_sf0`/`atm_dsfdt`; `atm_sw_dn = rsds`, `atm_fprec = prsn`; dispatched instead of `ice_atm_forcing_restoring` whenever atm forcing is on. | `test_ocean_bulk_forcing`, `test_ocean_bulk_flux`, `test_cice_forcing`, `test_ocean_atm_state`, `test_ocean_atm_state_mpi`, `test_ocean_decomp_bitid_mpi` |
| Geothermal bottom heat | opt-in | `[ocean.geothermal] enable` (`false`), `q_geo` (`0.0` W/m²) | Heat into the lowest massive layer. | `test_ocean_geothermal` |
| Surface buoyancy restoring | opt-in | `[ocean.restore] enable_restore_temp`, `enable_restore_salt` (`false`) | Piston-velocity relaxation of top-layer T and S toward scalar targets. Non-conservative. | `test_ocean_restore` |
| File-based SSS restoring (OM3 `RESTORE_SALINITY`, `SALT_RESTORE_FILE`) | opt-in | `[ocean.restore] sss_file` (`""`), `sss_var`, `sss_time_cyclic` (`true`), `sss_cycle_period`, `max_delta_sss` (`999`), `sss_adjust_net_zero`, `sss_adjust_by_scaling` (`false`), `sss_as_sflux` (`false`, must be `true` with a file), `sss_convention` (`"model"`) | Salt-FLUX form (Griffies et al. 2009, CORE salinity restoring): `F = rho0 w dS` with `dS` clamped to `max_delta_sss`, in the `Q_salt` unit convention (g/kg x kg/m^2/s, i.e. 1e3 x the SI salt mass flux), deposited in the first live layer and mirrored into the salt budget contributor. `sss_adjust_net_zero` removes the global net: with `sss_adjust_by_scaling` the larger-magnitude side of `P = sum A max(F,0)` / `N = sum A min(F,0)` is scaled by `min(P,-N)/max(P,-N)` (zero contour unmoved), otherwise the wet-area mean is subtracted; the sums are EFP fixed point plus one packed allreduce, so they are decomposition independent. The target is blended off the shared reader (cyclic climatology or linear), seam-ghost exchanged, and under `cons_abs` with `sss_convention = "practical"` converted per cell with `sr_from_sp`. Replaces the scalar content-injection gate (no virtual-precipitation form exists; the salt-flux form is the only one). Cells with a non-finite target or a covered (cavity) column do not take part. Refused without `enable_restore_salt` and `piston_s > 0`, with `sss_as_sflux = false`, or when the clamp/net knobs are set without a file. | `test_ocean_sss_restore` |
| Tidal body forcing | opt-in | `[ocean.tides] enable` (`false`) | Equilibrium tide in the barotropic PGF. Ten constituents. Needs a lat/lon grid. | `test_ocean_tides_astronomy`, `test_ocean_tidal_forcing` |
| Barotropic linear wave drag | opt-in | `[ocean.bt] wave_drag` (`false`), `wave_drag_form` (`"uniform"`) | Static per-face piston velocity multiplied into `bt_rem`. Egbert & Ray 2001. | `test_ocean_wave_drag`, `test_ocean_bt_upstream_zfixed`, `test_ocean_bt_substep_drag` |
| Barotropic in-halo march (EXPERIMENTAL) | opt-in; refused with `bt_halo > 0`, wet/dry, `use_cont_type`, `upstream_h_face`, tides, psurf, Chapman edges, and `inhalo_stride > nghost - 1` | `[ocean.bt] inhalo_march` (`false`), `inhalo_stride` (`0` = `nghost - 1`) | The fast loop exchanges its ghost bands once per `nghost - 1` substeps inside the existing halo (one ring invalidated per substep) instead of every substep; force, `bt_rem`, entry state, previous-substep velocities and exit time-mean transports are exchanged once per solve or cycle. Decomposed run bitwise equal to one rank. | `test_ocean_decomp_bitid_mpi` (`_inhalo` ctest legs), `test_config` |
| Surface-pressure loading (inverse barometer) | opt-in | `[ocean.psurf] enable` (`false`) | `η_ib = −p_surf/(ρ₀·g_bt)` on the barotropic `eta_forcing` seam. Split solver only; needs `enable_components`. | `test_ocean_p_surf`, `test_ocean_p_surf_bitident` |
| Inverse barometer at open edges | opt-in; required by `ice_load` with an open edge and moving ice | `[ocean.psurf] obc_inverse_barometer` (`false`), `obc_p_ref` (`101325` Pa) | The exterior sea level of an `open` or `tidal` edge stands at `η_target + η_ib` of the edge cell, so the barotropic radiation (Flather 1976, both forms) acts on `η − η_ib`; land carries no `η_ib`, ghosts copy the edge cell. `η_ib` counts from a reference pressure: `obc_p_ref` with `atm_load`, else `p_surf_const`. Without it the edge pulls the sea level under a load back to `η_target`. Refused without `ice_load` or `atm_load`, and with `[ocean.tides]`, `[ocean.wetdry]`, and `chapman` and `nested` edges. | `test_ice_obc` (`load_at_rest`); `cice_ice_fw_mass_obc` of `test_ocean_decomp_bitid_mpi` |
| Ocean of a larger model at open edges, from files | opt-in | `[ocean.obc_data] west_file`, `east_file`, `south_file`, `north_file` (`""`), `var_temp` (`"temp"`), `var_salt` (`"salt"`), `var_u` (`"u"`), `var_v` (`"v"`), `var_ssh` (`"ssh"`), `var_depth` (`"depth"`), `ssh_offset` (`0.0` m), `time_mode` (`"linear"`; `"cyclic"`, `"static"`), `cycle_period` | On `open` and `tidal` edges. Every step each layer of the edge cell takes the mean of the file's profile over its depth range. Sea level and depth-mean velocity are the exterior state of the Flather condition, added to the tide. The anomaly from the depth mean sets the layers where the file's current enters (`radiation_scheme = "anomaly"`) or relaxes them with `nudge_tau_in`/`nudge_tau_out` (`"orlanski"`, which needs `nudge_tau_in > 0`); the layers keep the barotropic transport. T and S enter with the layers that flow in. Refused: other edge types, `<edge>_ext_u/v` beside a file velocity, `nudge_tau_*` with the anomaly scheme, `res_lscale_*`, `[ocean.wetdry]`, `bt_halo > 0`, `inhalo_march`, a file that ends before `t_end`, a line of another length. A value on a wet cell that is no ocean state stops the run. | `test_ocean_obc_data`; `obc_data`, `obc_data_orlanski`, `obc_data_periodic` of `test_ocean_decomp_bitid_mpi`; `ocean_edge_to_model --selftest` |
| Rigid sea ice (dynamic surface pressure; MOM6 `USE_RIGID_SEA_ICE` + `DYNAMIC_SURFACE_PRESSURE`) | opt-in; refused with wet/dry and `[ocean.bt] bt_halo > 0` (AUTO resolves to 0) | `[ocean.psurf] rigid_ice` (`false`), `rigid_ice_mass` (`1000`, OM3 sets `100`) kg/m², `rigid_ice_kv` (`1e9`) m²/s, `rigid_ice_density` (`900`), `rigid_ice_length` (`1e4`) m, `rigid_ice_const` (`0.9`, in (0, 1]) | Every barotropic substep adds `p_dyn = c (η_pred − η)` (as a height) to the η gradient, `η_pred` the forward change under the substep's unprojected velocities (MOM6 `btloop_eta_predictor`; the `bebt`-projected change is unstable at the cap near the local CFL limit), so a heavy surface load resists vertical surface motion and the fast gravity waves under it are damped. `c` is the ice strength of the cell (the four faces' rigidities `kv/ρ_ice · (m − m0)²/(m + m0)` on the lighter neighbour's load mass `m = p_surf/g`, over `length² dt_bt`), capped at `rigid_ice_const` times the substep's gravity-wave / inertial stability limit (computed per solve from the reference depth). The mass is the full `p_surf` as in MOM6 (with `atm_load` the atmosphere counts too, which is how OM3's sea-level pressure makes its rigidity global). Without it an `ice_load` run with ice 5–20 m thick grows a grid-scale load / sea-surface oscillation (the transport moves the load once per outer step, slower than the barotropic gravity wave) that ends on `TRANSPORT_NEG_AREA`; at a load fraction `L/(H+L)` of ~20 % (60 m water, 15 m ice) it only delays it. | `test_ocean_p_surf` (`rigid_ice_coefficient`), `test_cice_closure` (`rigid_ice_damps_load_wave`) |
| Grounded ice (load cap) | opt-in; needs `ice_load` | `[ocean.psurf] ice_load_min_column` (`0` = off) m | The ice load entering `p_surf` is capped per cell at `ρ₀ g_bt max(H_ref − h_min, 0)`: the weight that would press the resting column below `h_min` is carried by the seabed (the cold-start balance lowers the sea surface by the same floated load). `p_ice_load` keeps the full weight (restart state, drift bookkeeping). Without it, ridged ice thicker than a shoal is deep presses the column empty and the fresh-water mass step stops. | `test_ocean_p_surf` (`ice_load_grounded_cap`) |
| Reference density of forcing terms | **default** | `[ocean.ic] rho_0` (`1035`) | One `ρ₀` feeds every surface source, the wind stress and the geothermal flux. | `test_ocean_forcing_rho_ref` |
| EOS in-situ top pressure | opt-in | `[ocean.psurf] in_eos` (`false`) | See [section 6](#6-equation-of-state). | `test_ocean_eos_p_top`, `test_ocean_bl_under_ice` |
| Potential-density reference pressure | **default** | `[ocean.eos] p_ref` (`0.0`) | See [section 6](#6-equation-of-state). | `test_ocean_eos_p_top` |
| Freezing-point set | **default** `"seaice"` | `[ocean.eos] tfreeze_set` | See [section 6](#6-equation-of-state). | `test_ocean_freezing_point` |

**Full notes in the archive:**

- [initial-condition table (original cells)](CLOSURE_MATRIX_ARCHIVE.md#a20)
- [boundary tracer flux table (original cells, seams, budgets, refusals)](CLOSURE_MATRIX_ARCHIVE.md#a21)

## 12. Sea ice

`[ocean.ice] enable` gates the whole subsystem. Off (the default) means the
slot is never initialised, mapped or stepped, so results are byte-identical. This
is a SIS2 port on the ocean C-grid (`src/core/ice/`). It is a sea-ice
dynamical core and column model, not yet a full sea-ice model. Rows
marked `—` are documented absences. The authoritative knob set is the
`ocean_ice_config_t` block of `src/core/rdb_config.F90`.

Envelope: the slot runs on the ocean decomposition, bit-identical to one rank
on every split, including under a tripolar fold with `px > 1`.
`transport` runs across periodic edges and MPI seams. EVP `dynamics` allows
wall or periodic edges, or a tripolar fold on any rank count (needs `nghost >= 2`),
and no open, tidal, sponge, clamped or Chapman edge.

| Capability | Status | Knob (default) | What it does | Tests |
|---|---|---|---|---|
| Winton (2000) column thermodynamics | opt-in | `[ocean.ice] enable` (`false`), `nk_ice` (`2`) | Two-layer column with enthalpy. | `test_ocean_ice_column`, `test_ocean_ice_enthalpy` |
| Multi-category ice-thickness distribution (ITD) | opt-in | `enable` with `ncat > 1` (`ncat` `5`) | Thickness-space category restore. | `test_ocean_ice_itd` |
| Category transport and `compress_ice` | opt-in | `transport` (`false`; needs `ncat > 1`), `adv_substeps` (`1`) | Category-summed PPM transport. | `test_ocean_ice_transport` |
| C-grid EVP dynamics | opt-in | `dynamics` (`false`), `evp_sub_steps` (`432`), `del_sh_min_scale` (`2.0`), `tdamp` (`-0.2`) | Elastic-viscous-plastic momentum. Also `p0`, `c0`, `ec`, `cdw`, `rho_ocean`, `a_face_stress`, `cfl_trunc`, `cfl_trunc_dyn_its`, `project_ci`. Refused with `[ocean.dataovr] tau_x`/`tau_y` files (they would overwrite the ice-ocean drag). | `test_ocean_ice_evp`, `test_ocean_ice_evp_fold`, `test_cice_forcing` |
| C-grid EVP dynamics, CICE core (CICE port D9.2) | opt-in | `[ocean.ice_dyn] dyn_scheme` (`"sis2_c"`; `"cice_c"` selects it), `ndte`, `elasticDamp`, `revised_evp`, `arlx`, `brlx`, `e_yieldcurve`, `e_plasticpot`, `Ktens`, `deltaminEVP`, `capping_method`, `dyn_area_min`, `dyn_mass_min`, `rheo_area_min`, `free_drift_approx`, `visc_method`, `cdn_ocn`, `vel_cap`, `implicit_ocean_drag` (`true`), `tilt_ssh` (`"bt_mean"`) | The CICE6 C-grid EVP (Hunke and Dukowicz 1997; Bouillon et al. 2013; Lemieux et al. 2024) replaces the SIS2 dynamics call under `scheme="sis2"`, on the aggregates of the SIS2 state (Hibler strength, SIS2 densities 905/330; under `scheme="cice"` the dynamics use the CICE densities 917/330). Sea-surface tilt from the ocean surface height at the faces, ocean surface current at E/N (first live layer), the ice-ocean stress `(1-ai) tau_a - strocn` handed to the ocean surface stress (`sum(area strocn)` is the stress the ocean receives), `strocnT` per ice area at T, velocity guard `ICE_ERR_DYN_VEL`. The category transport follows the new `u_ice`/`v_ice`. Needs `dynamics`, `nghost >= 3` and `[ocean.ice_ridge] kstrength = 0` (Hibler strength of the aggregates with `Pstar`/`Cstar`; the `sis2_c` core reads `p0`/`c0` of `[ocean.ice]`); **any rank count** (D9.4: the face pair is exchanged once per subcycle through the ocean face halo, nothing else is exchanged, the ghost rings of the stresses and corner strain are recomputed; decomposed runs equal the one-rank run bitwise, `sea_ice_cdyn*` of `test_ocean_decomp_bitid_mpi`; `scheme="cice"` as a whole runs on any rank count on walls, periodic edges and the tripolar fold, `cice_ice*` cases of the same test, `cice_ice_fold*` across the fold); a tripolar north fold runs on any rank count, `px > 1` included: the face pair is folded after every subcycle (owner-routed on a split fold row); the strain rates drop the `u/dy` and `v/dx` terms of a zero-length closed face, a bipole of the grid; `test_cice_evp_c_fold`). An open boundary is land for the ice unless `[ocean.ice_obc]` opens it (its own row). **Ice-ocean coupling (default on, answer-changing for every `cice_c` run):** `implicit_ocean_drag` hands the ocean's vertical friction the drag as an implicit term of its surface row, `tau = tau_now + rho0 lambda (u_ref - u_new)`, `lambda = a Cw cos(w) |u_ocn - u_ice|` of the EVP's last iterate (Hunke and Dukowicz 1997), instead of the explicit one-step-lagged stress that is unstable on a 1-2 m top layer past `|du| ~ 0.5 m/s` at `dt = 900 s`; it acts on every vertical friction solve (predictor and remnant-only solves included), only the `cos(w)` part is implicit, and ice + ocean momentum is not exactly conserved within a step (`rho0 lambda (u_ref - u_new)`); `tilt_ssh = "bt_mean"` makes the tilt read the time mean of the step's final barotropic solve (Hallberg 1997; exact for `pred_corr`, an approximation under `ssp_rk2`; the end-of-step snapshot without a split barotropic loop). Both are inert without the C-grid dynamics; together they remove the 2-dt sea-surface-height flip (`test_cice_ice_ocean_flip`: each alone does not). Restart: eleven `ice_dync_*` tags (the four implicit-drag face arrays `lam_u`, `uref_u`, `lam_v`, `uref_v` are optional: a file without them resumes with one explicit step), thirteen with bulk forcing (the face stress `strocnxE`, `strocnyN`; optional under `scheme="sis2"`: a file without them resumes with one step without ice drag), plus `ice_dyn_scheme_id`; a checkpoint of the other core is refused on read. The default viscosity floor `deltaminEVP = 1e-11` is far stiffer than the SIS2 core's `2 dt_sub^2 s/(Tdamp dxharm^2) p0/rho` (about 2e-6 1/s at 20 km, 20 subcycles): a compact pack creeps in `sis2_c` and is nearly rigid in `cice_c`. Default `"sis2_c"` allocates, maps and registers nothing: bit-identical. | `test_cice_dyn_c_kernels`, `test_cice_dyn_c_engine`, `test_cice_ice_ocean_flip`, `test_ocean_vdiff_implicit_stress_drag`, `test_cice_evp_c`, `test_cice_evp_c_fold` |
| Ridging and rafting | **not available** | — | `compress_ice` is area compaction (SIS2 `DO_RIDGING=false`), not a ridging scheme. | — |
| Snowfall source | opt-in | `snowfall` (`0.0`; needs `enable` and `[ocean.thermo] enable_thermodynamics`) | Accumulates `m_snow`. | `test_ocean_ice_snowfall` |
| Snow-ice flooding | opt-in | `snow_ice` (`false`; same prerequisites) | One Archimedes step, SIS2 `SN2IC`. Exchanges nothing with the ocean. | `test_ocean_ice_column` |
| Melt ponds | **not available** | — | `m_pond` is a dead local. | — |
| Lateral melt and floe size | **not available** | — | Surface and basal melt only. | — |
| CICE-named diagnostics | with `enable` | `[ocean.diag] diags` | Window masses from the column outputs (`congel`, `meltt`/`meltb` ice-only, `snoice`, `frazil`); rates in cm/day. `dvidtt` closes against the actual volume change. `meltl` is a structural zero. Under `scheme = "cice"`: per-step flux-slot quantities in CICE's definitions (no window masses), plus `melts`, `dvidtd`, `daidtt`, `daidtd`, `albsni` and the `_ai` fluxes incl. `evapi_ai`/`evaps_ai`/`fswdn_ai` (`rdb_ocean_diag_ice_cice`); `dvidtt` closes against the independent state change and the volume identity (rates + frazil + `evapi_ai`/rhoi) to round-off; `Tsfc` is the ice-area mean. | `test_ocean_ice_driver_column` (`window_mass_closure_*`), `test_ocean_ice_diags`, `test_cice_diags` |
| Frazil | with `enable`; **default** surface-layer clamp at p = 0 | `[ocean.ice] frazil_column`, `pressure_dependent_frazil`, `reclaim_frazil` | `frazil_column` is OM3 `FRAZIL`: a bottom-up sweep with a rising heat carry (cold deep layers freeze, warmer layers above re-melt it, only the surviving carry reaches the bank). `pressure_dependent_frazil` evaluates T_f at the layer-centre pressure g rho0 z. `reclaim_frazil` (default true, used only with `frazil_column`) spends the standing bank on a warm surface first. Virtual salt flux. | `test_ocean_frazil`, `test_ocean_ice_coupling` |
| Melt potential (`frzmlt` provider) | **default** off (`hfreeze = -1`) | `[ocean.ice] hfreeze` (m, OM3 10) | `ice_melt_potential`: `rho Cp sum dh (T - T_f(S, p=0))` over the top `min(hfreeze, h_bl)` m (first live layer down, partial last layer, stops at the bed; ocean EOS freezing point at p = 0, as the frazil clamp), `h_bl` = EPBL `mld` / KPP `bl_depth`, fixed `hfreeze` only under PP81 (no boundary-layer scheme); a zero `h_bl` gives zero melt potential. Called once per THERMO step with the thermo window, before the frazil uptake zeroes the bank (so `bank/dt` is a rate over the window the bank filled in). Zero under an ice shelf. The two slot arrays exist only when `hfreeze > 0`. Signed `frzmlt` [W/m2]: `+bank/dt` where the frazil bank is positive, else `-max(MP,0)/dt`. Provider only: debits nothing; the ocean is paid through the ice's `fhocn` alone. Non-finite input gives NaN. Written to `ice%melt_potential`/`ice%frzmlt`; no consumer until the coupling PRs. | `test_ocean_ice_melt_potential` |
| Suspended frazil | opt-in; replaces the clamp | `[ocean.ice_frazil] enable` (`false`), `radius` (`5e-4` m), `aspect_ratio` (`0.02`), `nusselt` (`0.2`), `growth_factor` (`-1` = from `aspect_ratio`), `rise_velocity` (`-1` = from `radius`), `seed` (`1e-9`), `pressure_dependent` (`true`), `buoyancy` (`true`) | Crystals are one passive tracer (kg ice / kg sea water), one size per run. Per outer step and column: implicit upwind rise, growth / melt `dc/dt = Gamma c (c_eq - c)` (exact in time) with the latent heat in T (Rees Jones and Wells 2015, 2018), then what leaves the top live layer enters the frazil bank the ice step spends, after melting against any warmth of that layer. Rise speed: Morse and Richard (2009). Supercooled water keeps its temperature until crystals grow. With `buoyancy` the crystals lighten the water (ice volume less the salt the frozen water left behind: 0.10 kg/m3 per 1e-3 kg/kg) in every density and stratification evaluation, through the salinity handed to the equation of state (`rdb_ocean_density_salinity`); the S tracer itself is unchanged and double diffusion keeps the true S. No size distribution, no nucleation physics beyond `seed`. Heat closes per column to round-off. **Refused** without `scheme="cice"`, with `[ocean.cavity_dyn]`, `frazil_column` or `update_ocn_f=false`, and outside the ranges of the fits; `buoyancy` with a linear equation of state blind to salinity (`beta_S <= 0`). | `test_ice_frazil_suspended`, `test_ocean_density_salinity` (every consumer), `test_cice_engine` (`suspended_frazil_*`), `test_ocean_decomp_bitid_mpi` (`cice_ice_frzsus`, `cice_ice_fold_frz`) |
| Salinity floor | **default** off | `[ocean.ice] bound_salinity`, `min_salinity` | OM3 `BOUND_SALINITY`: after the surface salt flux, `S = max(S, min_salinity)` in the top layer. Non-conserving (the created salt is not in the salt budget). Under `[ocean.ice] scheme = "cice"` + `tfrz_option = "linear_salt"`, `min_salinity` must be > 0 (refused otherwise: at S = 0 the basal freezing point is 0 and the column stops on `ICE_ERR_TBOT`). | `test_ocean_frazil`, `test_cice_config` |
| Atmospheric forcing | **default** scalar restoring; LY09 bulk with the prescribed atmosphere | `air_temp`, `restore_lambda`, `sw_down` (all `0.0`); `[ocean.atm_forcing] enable` | Default: scalar, uniform, slab-restoring. With `[ocean.atm_forcing] enable` the seam comes from the JRA55-do fields through the LY09 over-ice bulk linearisation (`ice_atm_forcing_from_atm`, constant transfer coefficients; the wind stress on moving ice is the unweighted bulk stress of the step). | `test_ocean_ice_driver_column` |
| Ice to ocean coupling | with `enable` | none | Salt closed (virtual). Heat closed, including transmitted shortwave. Momentum **not conserved** at fractional cover. Freshwater and mass **not coupled**. | `test_ocean_ice_coupling`, `test_ocean_ice_driver_column` |
| Sea ice, CICE-derived scheme (CICE6/Icepack port, BSD-3) | opt-in, **runnable; any rank count on walls, periodic edges, open edges (`[ocean.ice_obc]`) and the tripolar fold (across the fold the upwind advection is refused)** | `[ocean.ice] scheme` (`"sis2"`; `"cice"`), `nilyr` (`7`), `nslyr` (`1`), `kcatbound` (`1`), `constants_set` (`"icepack"` or `"cesm"`) | `scheme="cice"` runs, every outer step, the stage manifest of `ice_step_cice`: ocean import (melt potential, frazil bank), atmosphere inputs, radiation (CCSM3), BL99 vertical thermodynamics, rain, linear ITD remap, new ice, lateral melt, clean-up, ghost refresh, C-grid EVP with the category strength, horizontal transport (incremental remapping or upwind), ridging, then the window-mean hand-off at the ocean thermo step (virtual-salt form into the shared `heat_ice`/`sw_ice`/`salt_ice` components by default; real mass, `seaice_melt`, under `[ocean.forcing] freshwater = "mass"`, which requires `update_ocn_f` and `[ocean.psurf] enable` + `ice_load`) and the face stress blend. Bit-identical default scheme: `scheme="sis2"`. Physics: Bitz and Lipscomb (1999), Lipscomb (2001), Rothrock (1975), Lipscomb et al. (2007), Steele (1992), Briegleb and Light (2007), Hunke and Dukowicz (1997), Bouillon et al. (2013). Restart is bitwise (N + checkpoint + N == 2N); a SIS2 checkpoint is converted once. | `test_cice_engine`, `test_cice_step_plan`, `test_cice_therm1`, `test_cice_therm2`, `test_cice_evp_c`, `test_cice_upwind` |
| Prescribed atmosphere under the CICE scheme | opt-in | `[ocean.atm_forcing] enable` + `[ocean.bulk_flux] enable` (`false`) | The ice's atmosphere inputs are the SAME `atm_state_t` arrays and time level the bulk forcing uses that step; the bulk forcing publishes the UNWEIGHTED wind stress of the step (`ice%tau_a_x/y`); the ocean's surface stress is `(1 - a) tau_wind - strocn` per face with `a` from the CURRENT concentration. Every other open-water flux is weighted by `aice0`; the ice share reaches the ocean only through the hand-over. Under `[ocean.forcing] freshwater = "none"` (the default) open-water precipitation is enthalpy-only, so rain through the ice is removed from the virtual-salt dilution, and snow on open water never freshens the ocean while snow stored on ice does when it melts; under `"virtual"` and `"mass"` the rain-through term is kept and the open and covered shares add to the whole precipitation once (`"mass"`: real volume). In every form the enthalpy of rain on the ice-covered fraction, `cp SST frain aice`, is not delivered (named in the ledger test: 0.14 W m-2 equivalent). A prescribed-atmosphere checkpoint REQUIRES `ice_dync_strocnxE/strocnyN`. | `test_cice_forcing`, `test_cice_closure` |
| Named-term conservation ledger (CICE scheme) | opt-in | `[ocean.ice] ledger` (`false`) | Probes the conserved totals (ice and snow mass, salt, enthalpy) and the flux accumulators between the stages and books each change to a NAMED term (`therm1`, `remap`, `newice`, `lateral`, `cleanup`, `dynamics`, `transport`, `ridging`); order-invariant EFP sums; accumulators restart-carried (`ice_led_*`, global values, identical on every rank); on several ranks every total, residual and accumulator is the GLOBAL one (one EFP collective per step), bitwise the one-rank value; the transport's clip record (`ice_led_clip_*`), the clean-up zaps (`ice_led_zap_*`) and the thin-snow enthalpy reset (`ice_led_snow_reset`, reported, not subtracted) are named terms; a console line `Ice ledger:` at the status cadence. New ice SINKS the stored energy: `-rhoi Lfresh dt sum(A frazil_vol)`. Heat in `therm1` closes to the vertical solver's tolerance, everything else to round-off; the coupled closed-basin budget tests the heat against the delivered atmosphere with the solver tolerance as a BOUND, and REPORTS what is not carried: rain enthalpy on the ice-covered fraction, open-water precipitation, and `H_mass_conv` (`cp T dM`, zero by configuration under virtual salt). `ledger = true` is refused with `scheme = "sis2"`. Off: the step does none of it, bit-identical. See [howto](howto/read_ice_ledger.md). | `test_cice_closure` |
| Moving ice at open edges (CICE scheme) | opt-in; an open ocean edge with `scheme = "cice"` is refused until its mode is set | `[ocean.ice_obc] <edge>` (`"unset"`; `"closed"`, `"zero_gradient"`, `"prescribed"`; `"file"` is the next row), `<edge>_conc` (`0.0`), `<edge>_h_ice` (`1.0` m), `<edge>_h_snow` (`0.0` m), `<edge>_t_ice` (`-10` degC), `<edge>` = `west`, `east`, `south`, `north` | On `open`, `tidal`, `clamped` and `chapman` ocean edges. `closed`: land for the ice. `zero_gradient`: the ghosts hold the edge cell's ice. `prescribed`: they hold one constant column, which enters where the ice drifts in; ice that drifts out leaves as it is. The edge face takes the ice velocity of the next face inside after every EVP subcycle (no strain and no reflected stress at the edge); on a prescribed edge next to ice-free water it takes the free drift `u_ocn + τ/√(\|τ\| ρ_w C_w)` of the open-water wind stress (Leppäranta 2011), or prescribed ice could never enter. Landfast cells at the edge close it. The ice through the edges is a named term of the ledger. A sponge edge takes only `closed`. | `test_ice_obc`; the `cice_ice_obc*` and `cice_ice_fw_mass_obc` cases of `test_ocean_decomp_bitid_mpi` |
| Moving ice at open edges: ice from files | opt-in | `[ocean.ice_obc] <edge> = "file"`, `<edge>_file`, `var_conc` (`"aice"`), `var_vice` (`"hi"`), `var_vsno` (`"hs"`), `var_tsfc` (`"Tsfc"`), `time_mode` (`"linear"`; `"cyclic"`, `"static"`), `cycle_period` | `prescribed` with a column per cell along the edge that varies in time. The file holds concentration, ice and snow volume per cell area and surface temperature on the cells of the edge row, linear in time between records at the start of each step. Each cell brings one slab in the category of its thickness, temperature linear to the freezing point below. With `[time] start_date` and a reference date in the units the records are read at their dates (Gregorian only). Refused: a line of another length, a single record unless `"static"`, an axis that ends before `t_end`, a reference date that cannot be read. A start before the first record, or a value on a wet cell that is no ice state (per cent, kelvins, fill values), stops the run. The ice velocity is not read. | `test_ice_obc` (`file_*`, `restart`); `cice_ice_obc_file_led`, `cice_ice_fold_obc_file` of `test_ocean_decomp_bitid_mpi`; `ice_edge_to_model --selftest` |
| Landfast ice: stopped cells (CICE scheme) | opt-in; `scheme = "cice"` only | `[ocean.ice_fast] enable` (`false`), `berg_file`, `berg_var` (`"berg_lambda"`), `berg_block` (`0.25`), `berg_method` (`"mask"`; `"force"` is the next row) | A cell whose grounded icebergs block more than `berg_block` of its width (`berg_lambda*sqrt(area)`) stops the ice on its four faces inside the C-grid EVP. The ice in it stays, grows and melts; the ocean stays open and feels `(1-a) tau_a - a rho_w Cw abs(u_o) u_o`; the rest of the force goes to the solid earth (`fast_taux`, `fast_tauy`). Remapping corners next to a stopped cell are closed, so no ice leaks (either advection). Static, not restart state. The area of the mask depends on the grid; calibrate `berg_block` per grid. Tensile strength (`[ocean.ice_dyn] Ktens`) and a small `e_yieldcurve` let ice arch between the cells (Konig Beatty and Holland 2010; Lemieux et al. 2016); see GOTCHAS for the EVP settings that needs. Off allocates nothing: bit-identical. | `test_ice_fast`; `cice_ice_fast`, `cice_ice_fold_fast` of `test_ocean_decomp_bitid_mpi`; `tools/test_ice_bergs_to_model.py` |
| Landfast ice: iceberg holding force | opt-in | `[ocean.ice_fast] berg_method = "force"`, `berg_k` (`1.0`), `berg_u0` (`5e-5`) | No cell is stopped; every face resists motion with `berg_k*P*berg_lambda` [N/m2], `P` the ice strength, as an implicit drag `T/(abs(u)+berg_u0)` (the form of Lemieux et al. 2015). The sum over a region depends on the iceberg widths, not on the grid (same drift within 0.1 % from 40 to 5 km in `test_ice_fast`; the half of the force that a coastal cell gives to its closed face is lost), and wind above it breaks the ice out. Ice held below the force is landfast on every grid only with a converged EVP: the default solver leaves 1.7e-4 m/s at 40 km and 2.6e-3 m/s at 5 km (GOTCHAS). `berg_k = 1` is an estimate, not a fit. | `test_ice_fast`; `cice_ice_fast_force`, `cice_ice_fold_fastforce` |
| Landfast ice: observed map | opt-in | `[ocean.ice_fast] map_file`, `map_var` (`"fast_frac"`), `map_threshold` (`0.5`), `map_time_mode` (`"linear"`; `"cyclic"`, `"static"`), `map_cycle_period` | A cell is stopped where the landfast fraction of the file, linear in time, reaches the threshold (after Pirlet et al. 2025). The icebergs are then off (a warning says so). No ice is inserted under the map. A value outside [0, 1] on a wet cell, or a time outside the axis, stops the run; a file of one record is refused unless `"static"`. The time axis counts from `[time] start_date`: the reference date in its units is not read. | `test_ice_fast`; `cice_ice_fast_map`, `cice_ice_fold_fastmap`; `ice_fastmap_to_model --selftest` |
| Landfast ice: indicator and polynya production | opt-in, a diagnostic; runs without `enable` | `[ocean.ice_fast] indicator` (`false`), `indicator_speed_max` (`5e-4`), `indicator_aice_min` (`0.15`), `indicator_days` (`9`), `indicator_window` (`11`, at most 24), `polynya_aice_max` (`0.7`) | `fast_ind` is 1 where the daily-mean speed was below the limit with ice present on at least `indicator_days` of the last `indicator_window` days (a window that looks back, and a mean of the speed, not of the velocity); `fast_prod` is the daily growth where the daily-mean concentration is below `polynya_aice_max`. Restart-carried (`ice_fast_*`). | `test_ice_fast` |
| CICE scheme knob groups and defaults | – | `nilyr` (`7`), `nslyr` (`1`), `kcatbound` (`1`), `constants_set` (`"icepack"` or `"cesm"`); `[ocean.ice_thermo]` (`ktherm` `1`, `conduct` `"bubbly"`, `tfrz_option` `"linear_salt"`, `ice_ref_salinity` `4.0`, `saltflux_option`, `congel_freeze`, `cpl_frazil`, `update_ocn_f` `false`, `hfrazilmin` `0.05`, `hi_min` `0.01`, `ustar_min` `0.005`, `fbot_xfer_type`, `floediam` `300`, `floeshape` `0.66`, `ksno` `0.3`, `emissivity` `0.985`, `kitd` `1`, `calc_Tsfc`, `semi_implicit_Tsfc`); `[ocean.ice_sw]` (`shortwave` `"ccsm3"`, `albedo_type` `"ccsm3"`, `albicev` `0.78`, `albicei` `0.36`, `albsnowv` `0.98`, `albsnowi` `0.70`, `ahmax` `0.3`, `snowpatch` follows `constants_set`, `sw_redist` `false`, `sw_frac` `0.9`, `sw_dtemp` `0.02`, `sw_vis_frac` `0.52`); `[ocean.ice_ridge]` (`kstrength` `1`, `krdg_partic` `1`, `krdg_redist` `1`, `mu_rdg` `3.0`, `Cf` `17.0`, `Pstar` `2.75e4`, `Cstar` `20.0`); `[ocean.ice_atm]` (uniform atmosphere used when `[ocean.atm_forcing] enable` is off: `uni_tas` `263.15`, `uni_uas` `0`, `uni_vas` `0`, `uni_psl` `101325`, `uni_huss` `1e-3`, `uni_rlds` `200`; `highfreq` `false`, `natmiter` `5`, `atmiter_conv` `0.0`, `iceruf` `5.0e-4`, `atmbndy` `"similarity"`, `formdrag` `false`, `calc_strair` `true`); `[ocean.ice_dyn]` (C-grid EVP keys: `ndte` `120`, `elasticDamp` `0.36`, `revised_evp` `false`, `arlx`/`brlx` `300` (revised only), `e_yieldcurve`/`e_plasticpot` `2`, `Ktens` `0`, `deltaminEVP` `1e-11`, `capping_method` `"max"`, `dyn_area_min` `1e-11`, `dyn_mass_min` `1e-10`, `rheo_area_min` `1e-3`, `free_drift_approx` `true`, `visc_method` `"avg_zeta"`, `cdn_ocn` `0.00536`, `vel_cap` `10`, `implicit_ocean_drag` `true`, `tilt_ssh` `"bt_mean"`; transport keys: `advection` `"remap"` (upstream default: incremental remapping, Dukowicz and Baumgardner 2000, Lipscomb and Hunke 2004; `"upwind"` is the first-order donor cell; both run in the engine's ice step), `transport_buffer_mib` `1024` (per-batch buffer budget of the remap), `transport_check` `false`) | Every default is the upstream CICE code default except `tfrz_option="linear_salt"` (upstream's `mushy` is out of scope and refused); OM3 values (`ncat=5`, `nilyr=4`, `kcatbound=0`, `ice_ref_salinity=5.0`, `ustar_min=5e-4`, `emissivity=0.95`, `update_ocn_f=true`, albedos `0.86/0.44/0.98/0.70`, `ahmax=0.1`, `sw_redist=true`, `highfreq=true`) belong in the OM3 example input. `ice_params_from_config` builds the scalar-only `ice_params_t`. `validate_config` refuses, with every reason reported by `--validate-only` (any rank count and the tripolar north fold are accepted): `advection = "upwind"` across a tripolar fold, wet/dry, a cavity, an open/tidal/sponge/clamped/Chapman edge, an `advection` other than `"remap"` or `"upwind"`, `transport_buffer_mib < 1`, `ndtd /= 1`, `nghost < 3`, `enable_thermodynamics`/`enable_components` off, `hfreeze <= 0`, `dynamics`/`transport` off, a wind-stress data file, the uniform and the prescribed atmosphere together, mushy thermodynamics (`ktherm /= 1`, `tfrz_option="mushy"`), `calc_Tsfc=false`, `semi_implicit_Tsfc`, `congel_freeze="one-step"` (mushy-only in Icepack), `saltflux_option="prognostic"`, `fbot_xfer_type="Cdn_ocn"`, `cpl_frazil /= "fresh_ice_correction"`, `kitd /= 1`, `nslyr /= 1`, `nilyr < 2`, `ncat < 2`, counts above `ICE_NILYR_MAX`/`ICE_NCAT_MAX` (8), `kcatbound` outside 0..3 or `kcatbound=2` with `ncat` not 5-7, `hlim` under `"cice"`, `ahmax <= 0`, `shortwave /= "ccsm3"` (delta-Eddington, SNICAR: not ported), `albedo_type /= "ccsm3"`, an albedo outside `[0, 1]`, `sw_frac` outside `(0, 1]`, `sw_dtemp < 0`, `sw_vis_frac` outside `[0, 1]`, `floediam <= 0`, `floeshape <= 0`, `kstrength`/`krdg_partic`/`krdg_redist` outside {0, 1}, `mu_rdg`/`Cf`/`Pstar`/`Cstar <= 0`, `natmiter < 0`, `atmiter_conv < 0`, `iceruf` outside `(0, 10 m)`, `atmbndy /= "similarity"`, `formdrag`, `calc_strair=false`, `ndte < 1`, `elasticDamp <= 0`, `arlx`/`brlx <= 0` under `revised_evp`, `e_yieldcurve`/`e_plasticpot <= 0`, `Ktens` outside `[0, 1)`, `deltaminEVP <= 0`, `capping_method` outside {`max`, `sum`}, `dyn_area_min`/`dyn_mass_min`/`rheo_area_min`/`cdn_ocn < 0`, `visc_method` outside {`avg_zeta`, `avg_strength`}, `vel_cap <= 0`. Seabed stress, other dynamics solvers (EAP, VP), melt ponds, delta-Eddington shortwave (the selector exists only to refuse it), FSD and tracer options of the CICE port are excluded and have no knob. | `test_cice_config` |
| Ice initial condition | **default** `"zero"` | `[ocean.ice_ic] conc_config` (`"zero"`, `"uniform"`, `"latitudes"`) | Analytic seeding of a live pack before step one. File-backed ICs are deferred. | `test_ocean_ice_init` |

**Full notes in the archive:** [sea-ice table (original cells) and notes (SIS2 divergences, deferred items)](CLOSURE_MATRIX_ARCHIVE.md#a22)

## 13. Ice-shelf cavity

Three pieces make up the ice-shelf cavity capability. All act on the ocean and
are default off. The top drag is in [section 9](#9-drag-and-surface-stress).

1. **Geometry and load** (`[ocean.cavity_dyn]`): a static ice draft, the
   barotropic datum that absorbs it, and the load on top of the water column.
2. **Basal melt** (`[ocean.cavity_melt]`): ice-ocean interface thermodynamics,
   delivered as a virtual salt flux by default.
3. **Top drag** (`[ocean.tdrag]`): momentum sink under the ice.

### Geometry and load

| Piece | Status | Knob (default) | What it does | Tests |
|---|---|---|---|---|
| Static ice draft `z_draft` | opt-in | `[ocean.cavity_dyn] enable` (`false`), `draft_config` (`"none"`; `"flat"`, `"linear"`; `"file"`, a NetCDF draft on the model grid (NetCDF builds only): `draft_file`, with `draft_var` and `draft_sign`), `draft_source` (`"draft"`; `"thickness"`; `"in_situ"` fails loud) | Time-constant draft laid over the bed. | `test_ocean_cavity_draft`, `test_ocean_cavity_draft_file` |
| Barotropic datum `bt_H_ref = b − z_draft` | with `enable` | none | `bt_eta` becomes the deviation from the loaded equilibrium. | `test_ocean_cavity_equivalence` |
| Grounding becomes land | with `enable` | `h_min_cavity` (`10` m), `grounded_max_frac` (`0.5`) | Columns thinner than `h_min_cavity` are land. | — |
| Isostatic load `p_ice_ref` | with `enable` | `trim_ic_for_p_surf` (`false`) | Flotation load `ρ_ref·g·z_draft`. | `test_ocean_cavity_load` |
| Load partition `ms%p_top` | with `enable` | `[ocean.pgf] p_top_in_bc`, `[ocean.psurf] in_eos` | `p_top = p_ice_ref + sf%p_surf`. | `test_ocean_cavity_load`, `test_ocean_cavity_equivalence` |
| `p_top_in_bc` for a varying draft | **required** (refused otherwise) | `[ocean.pgf] p_top_in_bc` | A uniform draft is exempt. | — |
| Rest residual under a sloping draft | measured, not a knob | none | Sigma-PGF truncation, cubic in the slope. | `test_ocean_cavity_load` |

**Envelope** (each fails loud at configure): `form = "fv_mom6"` with
`gfs_scale = 1`; `vcoord_type` in {`sigma`, `z_fixed`}; the split solver;
`bt_halo = 0`; and no wet/dry, porous barriers, sea ice or
`[ocean.tides] use_sal`. `[ocean.zinit] enable` composes.

**Full notes in the archive:** [geometry and load table (original cells, measurements) and envelope](CLOSURE_MATRIX_ARCHIVE.md#a23)

### Basal melt

Needs `[ocean.cavity_dyn]`, `[ocean.forcing] enable_components` and, under
`ts_convention="pot_prac"`, `[ocean.eos] tfreeze_set="isomip"`. Each is a
fail-loud configure requirement. Kernel: `src/parameterizations/vertical/rdb_ocean_cavity_melt.F90`.
Coupling: `rdb_ocean_cavity_flux.F90`, called from `engine_step_finalize`.

| Capability | Status | Knob (default) | What it does | Tests |
|---|---|---|---|---|
| Three-equation interface solve | opt-in | `[ocean.cavity_melt] enable` (`false`) | Liquidus, heat and salt balance at the ice base. | `test_ocean_cavity_melt` |
| Two-equation variant | with `enable` | none | The `γ_S → ∞` limit. Matches the sea-ice basal flux law. | `test_ocean_cavity_melt` |
| Exchange law `const_gamma` | **default** | `exchange_law = "const_gamma"`, `gamma_t` (`2.2e-2`) | `γ = Γ·u*`. | `test_ocean_cavity_melt` |
| Exchange laws `hj99`, `yung25` | available | `exchange_law` | Implicit laws solved by bisection. | `test_ocean_cavity_melt` |
| Exchange laws `jenkins91`, `rosevear22`, `vt19`, `mk18`, `burchard22`, `jenkins21` | **reserved** (refused) | `exchange_law` | Never a silent fallback. | `test_ocean_cavity_melt` |
| Ice conduction | **default** `"insulating"` | `ice_conduction` (`"insulating"` or the H&J99 advective-diffusive form) | The purely diffusive option is reserved. | `test_ocean_cavity_melt` |
| Friction velocity `u*` | with `enable` | `cdrag_top` (`2.5e-3`), `ustar_min` (`1.0e-4`) | `u* = max(√(C_d(u²+v²+u_tide²)), u*_min)`. | `test_ocean_cavity_melt` |
| Far-field sampling | **default** `10` m | `far_field_depth` | Mean over metres below the ice base, never "layer nz". | `test_ocean_cavity_flux` |
| Interface pressure `ms%p_top` | with `enable` | none | Third consumer of `p_top`. | `test_ocean_cavity_flux` |
| CT/SA tracers | follows `[ocean.eos] ts_convention = "cons_abs"` | none | Far field converted to θ/SP, same solver, interface state returned as CT/SA; `s_ice` is read as SA. The liquidus is always the linear ISOMIP+ set: the melt never reads `tfreeze_set`, `tfreeze_form` or `tfreeze_sat_frac`, which matter only to frazil and sea ice, when those run. Against TEOS-10 it is −3, +2, +28, +97 mK off at 0, 300, 1000, 2000 dbar (SP 34.5; positive = too warm, melt biased low). At depth, water above the true freezing point by less than the error refreezes instead of melting. | `test_ocean_cavity_flux`, `test_ocean_cavity_diags`, `test_ocean_cavity_freshwater` |
| Flux delivery | with `enable` | none | `heat_cavity` and `salt_cavity` fold into `Q_heat` and `Q_salt`. | `test_ocean_cavity_flux` |
| Virtual salt flux | **default** | `freshwater = "virtual"` | Dilution identity. Adds no volume. | `test_ocean_cavity_flux` |
| Real freshwater mass | opt-in | `freshwater = "mass"` | Adds `dh = m·dt/ρ₀` to the top layer. Refused with wet/dry and `dt_tracer_advect_ratio > 1`. | `test_ocean_cavity_freshwater` |
| Sea-level compensation | opt-in; needs `freshwater="mass"` | `volume_compensation` (`"none"`; `"uniform_open_ocean"`) | Removes the melt volume over uncovered cells. Refused at configure when the global open area is 0. | `test_ocean_cavity_freshwater` |
| Budgets | with `enable` | none | Rides the existing heat and salt surface budgets; mass adds `ms%mass_src`. | `test_ocean_cavity_flux`, `test_ocean_cavity_freshwater`, `test_ocean_cavity_grounded_budget` |
| Status accounting | with `enable` | none | Non-finite input or state is fatal; other failures are counted and get a zero-melt safe state. | `test_ocean_cavity_flux` |
| Cover mask on atmospheric forcing | follows `[ocean.cavity_dyn] enable` | none | Atmospheric terms are scaled by `1 − cover_frac`, for scalar, file (`[ocean.dataovr]`) and bulk forcing. The wind is masked again after every update. Runoff is not masked (`[ocean.forcing] runoff_under_shelf`). | `test_ocean_cavity_flux`, `test_ocean_cavity_file_forcing`, `test_cice_cavity` (bulk atmosphere), `test_ocean_api_p2` (`rdb_ocean_set_wind`) |
| Sea ice beside the shelf | `[ocean.ice] scheme = "cice"` or `"sis2"`; any rank count (`icecav_*` decomposition cases) | none | The sea-ice mask (`ice_cgrid%hm`; SIS2 `ice%ice_mask`) is wet and not covered; no frazil or melt potential under the shelf, where supercooled water is left to the melt solve. SIS2 needs `[ocean.forcing] enable_components` and is refused with `[ocean.bulk_flux]`. `[ocean.psurf] in_eos` stays refused with sea ice, so a nonlinear EOS does not see the ice load. | `test_cice_cavity`, `test_sis2_cavity`, `test_ocean_decomp_bitid_mpi` (`icecav_*`), `test_ocean_frazil` |
| Diagnostics (13 entries) | with `enable` | `[ocean.cavity_melt] enable` (11), `[ocean.cavity_dyn] enable` (2) | NaN outside the cover. Fail-loud without the prerequisite knob. | `test_ocean_cavity_diags` |

**Full notes in the archive:** [basal-melt table (original cells, formulas, design rationale) and notes](CLOSURE_MATRIX_ARCHIVE.md#a24)

## 14. Boundaries

This page has no boundary-condition table. Open, wall, tidal, clamped, Chapman,
sponge and periodic edges are chosen per edge in `[ocean.bc]`, with Orlanski
radiation and asymmetric nudging. The types live in `rdb_ocean_boundary_types` and
the kernels in `src/core/ocean/boundary/`. Interior land masking and dynamic
wet/dry (`[ocean.wetdry]`) are separate. Surface and bottom *tracer* fluxes are
in [section 11](#11-surface-forcing-initial-conditions-and-other-fluxes).

## 15. Diagnostics

Diagnostics have no feedback on the dynamics.

| Diagnostic | Status | Knob (default) | What it does | Test |
|---|---|---|---|---|
| First-baroclinic wave speed and Rossby radius | opt-in | `[ocean.wavespeed] enable` (`false`) | Per-column rigid-lid eigensolve, once per outer step. Feeds the resolution scaling of GM, Redi and MEKE. Opt-in `use_ebt` (`false`) also computes the equivalent-barotropic speed `cg1_ebt` and the surface-normalised pressure-mode structure `ebt_struct` (surface Neumann, bed Dirichlet; PLM-remapped from the merged stack); GM consumes it with `[ocean.gm] use_ebt_struct`, and `mono_n2` stays unimplemented (refused with `use_ebt`). | `test_ocean_wave_speed` |
| Cavity diagnostics (13) | opt-in | see [section 13](#13-ice-shelf-cavity) | Melt rate, driving terms, exchange velocities, geometry. | `test_ocean_cavity_diags` |

**Full notes in the archive:** [wave-speed diagnostic (original cells)](CLOSURE_MATRIX_ARCHIVE.md#a25)

## 16. Tunable parameters

The curated set of key dials per scheme. Defaults are the input defaults
(`0` or `false` means off or inert). The exhaustive per-field list (units, CF
metadata) is in the `config_t` docstrings (FORD) and [`REFERENCE.md`](REFERENCE.md).
Groups covered: porous barriers, implicit stress and drag folds, wave drag, PP81
and KPP constants, tracer Laplacian, EPBL, kappa-shear, the vmix assembly gate,
geothermal heat and surface restoring.

**Porous barriers** — `[ocean.porous]` (ocean only)

| Knob | Default | Meaning |
|---|---|---|
| `enable` | `false` | Master switch. Off ⇒ the open-area fields stay at their `(1,1,1)` placeholder and no porous kernel is launched (byte-identical). Fails loud with `[ocean.wetdry] enable`; composes with `[ocean.bt] bt_halo > 0`. |
| `source` | `"resolved"` | Along-face statistics source. `"resolved"` = wet-gated corner/midpoint samples of the RESOLVED bathymetry (a proxy). `"file"` = offline subgrid file — fails loud, deferred. |
| `eta_interp` | `"max"` | Interface height at the velocity point (MOM6 `PORBAR_ETA_INTERP`): `max` (the higher/shallower interface — the LEAST blocking, since `w` increases with height), `min` (the most blocking), `arithmetic`, `harmonic`. |
| `masking_depth` | `0.0` m | Faces whose mean along-face depth is SHALLOWER than this stay fully open (MOM6 `PORBAR_MASKING_DEPTH`, positive below the surface). |

**Implicit stress/drag fold** — `[ocean.vdiff]` (ocean path only; folds the
surface wind stress + bottom drag into the backward-Euler vertical-friction
tridiagonal as BCs instead of explicit pre-solve adds — thin-layer
(z*/ZSTAR_FULL pinch-out) CFL-robust). The folds (`implicit_stress`,
`implicit_drag`, `implicit_top_drag`) default off ⇒ bit-identical; `hvel_mom6` and
`bbl_glue` default ON (MOM6's face treatment).

| Knob | Default | Meaning |
|---|---|---|
| `implicit_stress` | `false` | Wind stress → vdiff surface (`k=nz`) RHS row (Neumann top-BC). Incompatible with `[ocean.vmix] direct_stress`. |
| `implicit_drag` | `false` | Bottom drag → vdiff bed-row diagonal (stress bottom-BC; the row is `k_bot_u/v`, `k=1` off `z_fixed`, and the rows below it are the identity). Mutually exclusive with `[ocean.bdrag] implicit`, and with HBBL (`hbbl>0` — the fold is one 2-D rate, a band needs a per-layer one) unless `bbl_glue` replaces it. |
| `hvel_mom6` | `true` | (DEFAULT ON since 2026-10.) MOM6 momentum face thickness `hvel` + arithmetic `h_shear` (`vertvisc_coef`); `false` = the historical arithmetic `h_u`. |
| `hvel_harmonic` | `false` | MOM6 `HARMONIC_VISC`: `false` = MOM6 default branch (arithmetic, harmonic near the bed for thin→thick flow, height above bed `max(zh, z_clear)` so face layers below the shallower bed of a step sit in the BBL); `true` = harmonic branch with the `hvel_upwind` blend. |
| `bbl_glue` | `true` | (DEFAULT ON since 2026-10; inert when no drag is configured.) MOM6 `BOTTOMDRAGLAW` — see the Bottom drag table. Requires `hvel_mom6`. |
| `hbbl_visc` | `10.0` m | botfn scale without the glue; the glue's HBBL when `[ocean.bdrag] hbbl = 0`. |
| `implicit_top_drag` | `false` | Ice-shelf top drag → vdiff surface (`k=nz`) diagonal, AND the wind-stress RHS on that row scaled by `(1 − cover)` so a covered face takes the drag and no wind. Requires `[ocean.tdrag] enable`; mutually exclusive with `[ocean.tdrag] implicit` and with `htbl>0`. Test: `test_ocean_top_drag`. |

**Barotropic linear wave drag** — `[ocean.bt]` (ocean path only; bulk
energy sink for the barotropic tide, Egbert & Ray 2001 / Jayne & St Laurent
2001). `wave_drag=false` (default) ⇒ bit-identical. `form="uniform"` needs
`wave_drag_r_uniform>0` (a warning fires if not). `form="roughness_proxy"` is
a documented PLACEHOLDER — resolved-bathymetry `⟨grad b⟩²` variance, not the
real subgrid `⟨h²⟩` (pending PR-14's file reader / PR-30). `form="file"` is
registered but fails loud at configure (not implemented — PR-14).

| Knob | Default | Meaning |
|---|---|---|
| `wave_drag` | `false` | Master switch. |
| `wave_drag_form` | `"uniform"` | `"uniform"` \| `"roughness_proxy"` \| `"file"` (fail-loud, unimplemented). |
| `wave_drag_scale` | `1.0` | Global tuning multiplier on `r_H`. |
| `wave_drag_r_uniform` | `0.0` | Piston velocity `r_H` (m/s) for `form="uniform"`. |
| `wave_drag_kappa` | `6.2832e-4` | Topographic wavenumber (1/m) for `form="roughness_proxy"` (matches `[ocean.tidal_mixing] kappa_itides`). |
| `wave_drag_n_bot` | `1.0e-3` | Reference bottom `N` (1/s) for `form="roughness_proxy"`. |
| `wave_drag_h2_max` | `2.5e4` | Ceiling on the `⟨h²⟩` proxy (m²) for `form="roughness_proxy"`. |

**PP81 + KPP constants** — `[ocean.vmix]` (routes to
`ocean_state%vmix`). `kv_bg`/`kt_bg`/`ks_bg` (the assembly floor,
`vmix_assemble`) are re-derived from `pp81_nu_bg`/`pp81_kappa_bg` at
configure time (`vmix_seed_backgrounds`) so the floor tracks a user-set
background rather than the type default.

| Knob | Default | Meaning |
|---|---|---|
| `interior_closure` | `"pp81"` | `"pp81"` or `"none"` (no shear-driven interior closure; `"large94"`/`"cvmix"` are reserved and fail loud). `"none"` needs `use_closure`. |
| `bkgnd_prandtl` | `-1` | Background Prandtl number; `> 0` makes the momentum floor `bkgnd_prandtl·kt_background + kv_bg` (`kv_bg` is `pp81_nu_bg`). Under `bkgnd_profile` the floor is `bkgnd_prandtl·kd_bg` and an unset value means 1. Only `-1` (exact) and `> 0` are legal; `(-1, 0]` is refused at configure (it used to mean a zero momentum floor under Bryan-Lewis). |
| `pp81_nu0` | `1e-2` | PP81 Richardson-dependent viscosity scale (m²/s). |
| `pp81_nu_bg` | `1e-4` | PP81 background viscosity (m²/s); also seeds `vmix%kv_bg`. |
| `pp81_kappa_bg` | `1e-5` | PP81 background diffusivity (m²/s); also seeds `vmix%kt_bg`/`ks_bg`. |
| `pp81_alpha` | `5.0` | Ri scaling in `ν = ν_bg + ν₀/(1+α·Ri)²` (paper value 5; implementations vary 4-10). |
| `shear2_floor` | `1e-10` | Floor on `\|∂u/∂z\|²+\|∂v/∂z\|²` in the PP81 Ri denominator (1/s²). |
| `kpp_ri_crit` | `0.3` | Critical bulk Richardson number for the KPP BL-depth sweep (LMD94 §3). |
| `kpp_cs_nonlocal` | `6.3` | Non-local (counter-gradient) transport coefficient `C_s` (LMD94 eq 20). |
| `kpp_c_vt2` | `1.8` | Unresolved-shear `V_t²` coefficient (LMD94 eq 23); `0` disables `V_t²`. |

**Along-coordinate tracer Laplacian (ocean path)** — `[ocean.hdiff]`
(`rdb_ocean_hdiff_tracer`). Diffusion along the model coordinate, NOT along
neutral surfaces (`[ocean.redi]` is the separate neutral/isopycnal path).
Default `kappa_h = 0.0` keeps the kernel's short-circuit intact ⇒
bit-identical. Configure-time guard aborts if
`kappa_h·dt_therm·(1/dx²+1/dy²) > 0.5` (Cartesian-metres check; skipped on
spherical/tripolar grids and when `dt_fixed` is adaptive).

| Knob | Default | Meaning |
|---|---|---|
| `kappa_h` | `0.0` | Horizontal tracer diffusivity (m²/s); `0` = no-op. |

**EPBL** — `[ocean.epbl]` (ocean path only; replaces the KPP overlay, PP81
interior + background continue underneath).  Full knob table + the MOM6 name
mapping: [`docs/generated_nml_knobs.md`](generated_nml_knobs.md); the
load-bearing dials:

| Knob | Default | Meaning |
|---|---|---|
| `enable` | `false` | Master switch (requires `use_closure` + thermodynamics; logs + disables `use_kpp`). |
| `mstar_scheme` | `"om4"` | Mechanical-TKE efficiency: `constant` / `om4` / `rh18`. |
| `mstar` | `1.2` | Constant-scheme mstar. |
| `nstar` | `0.2` | Convective-PE → TKE efficiency. |
| `tke_decay` | `2.5` | Ekman-depth / TKE-decay-scale ratio. |
| `mld_iteration` | `true` | Self-consistent MLD root-find (false position, `mld_tol = 1 m`). |
| `translay_scale` | `0.1` | Transition-layer mixing-length floor. |
| `prandtl` | `1.0` | `Kv = prandtl · Kd` into the momentum solve. |
| `combine` | `"add"` | Fold into the interior kv/kt additively (`"add"`), by `max` against the whole interior value (`"max"`), or `"max_shear"`: the shear closure (kappa-shear or shear adjustment) is merged first and ePBL adds only what exceeds it, `bg + max(ePBL, shear) + others`, kv likewise with `prandtl_turb` (1 for shear adjustment)/`prandtl` (ACCESS-OM3, `EPBL_IS_ADDITIVE = False`). `"max_shear"` equals `"add"` when both shear closures are off, is refused with `use_kpp`, and in the kappa-shear vertex form the cell-centred shear viscosity is zero so kv combines additively. Test `test_ocean_epbl_max_shear`. |
| `tke_diags` | `false` | Per-column TKE budget terms (close to round-off; asserted by `test_ocean_epbl`). |
| `use_lt` | `false` | Langmuir enhancement of mstar — LF17 wind-only statistical waves (one La per column from u* + MLD; no wave model). `lt_scheme = "rescale"\|"additive"`, Reichl & Li (2019) coefficients, `lt_lac1..5` stability modification. |

**kappa-shear** — `[ocean.kappa_shear]` (ocean path only; interior
closure, coexists with KPP/EPBL — its κ is ADDED to `kt` and
`prandtl_turb·κ` to `kv` every stage; the column solve runs at thermo
cadence).  Full knob table + the upstream-name mapping:
[`docs/generated_nml_knobs.md`](generated_nml_knobs.md); the
load-bearing dials:

| Knob | Default | Meaning |
|---|---|---|
| `enable` | `false` | Master switch (requires `use_closure` + thermodynamics; no exclusions). |
| `ri_crit` | `0.25` | Critical Richardson number for the shear source. |
| `shearmix_rate` | `0.089` | Source-rate coefficient (JHL08 calibration). |
| `kappa_0` | `1.0e-7` | Background κ floor / well-posedness smoothing (m²/s). |
| `tol_err` | `0.1` | Picard convergence tolerance (also scales the adaptive-dt bands). |
| `max_inner_it` / `max_substep_it` | `50` / `13` | Inner Picard / outer substep caps. |
| `prandtl_turb` | `1.0` | `Kv = prandtl_turb · Kd` on the momentum side of the merge. |
| `massless_merge` | `false` | D4: fold vanished (`< H_VANISHED`) layers onto the column's massive sub-grid before the solve (vs the blunt gather floor); identity columns bypass, so on-path is bit-identical on healthy envelopes. |
| `at_vertex` | `false` | MOM6 `VERTEX_SHEAR` (OM5-class production form): solve the columns at C-grid CORNERS from the native face velocities (no centre-average shear damping), then average corner Kd back to tracer points.  Kv is routed corner→face (`prandtl_turb·kd_corner` into `vdiff_apply_momentum`'s `kv_corner_source`, MOM6 `Kv_shear_Bu`) with the cell-centred kv merge suppressed; `tke_int` zeroed in vertex mode. |
| `vertex_geometric_mean` | `false` | Geometric (vs arithmetic) corner→centre Kd mean (MOM6 `VERTEX_SHEAR_GEOMETRIC_MEAN`). |
| `vertex_geomean_kdmin` | `0.0` | Floor (m²/s) on each corner Kd BEFORE the geometric mean (MOM6 `VERTEX_SHEAR_GEOMETRIC_MEAN_KDMIN`; inert unless geometric).  With 0 the geometric mean hard-zeros Kd at every shear-zone edge; OM5 configs use `1e-9`. |
| `longest_first` | `false` | Performance, bitwise: hand columns to the GPU workers in descending order of the previous call's cost, so the costliest start first. |
| `load_balance` | `false` | Performance, bitwise on any decomposition: every call runs the plan made from the previous call's per-column costs (heavy ranks ship whole rows of cell-centred columns to light ones over CUDA-aware MPI and get κ/TKE back). Cell-centred solve only: refused with `at_vertex` and with `load_balance_selftest_rows > 0`. Gates: `test_ocean_decomp_bitid_mpi` `closures_lb`, `test_config`. |
| `diag_counters` | `false` | Measurement only, bitwise: per-column run counters (inner Picard iterations, substeps, step-search trials, iteration-cap hits, min Ri at entry) in 2-D device arrays, an end-of-run summary on rank 0 and the opt-in `ks_*` diagnostics (`ks_calls`, `ks_active_calls`, `ks_iters_sum`, `ks_iters_max`, `ks_substeps_sum`, `ks_trials_sum`, `ks_cap_hits`, `ks_cap_substeps`, `ks_minri`, `ks_src_ifaces`, `ks_weak_ifaces`). Cell-centred solve only: refused with `at_vertex`, `load_balance`, `load_balance_selftest_rows > 0`. Gate: `test_ocean_kappa_shear` `kshear_counters`. |
| `dt_refine_trials` | `5` | Refinement trials of the adaptive time-step search after its halving pass (the reference scheme runs 5; `>= 0`).  With 0 the step is the halving result widened by the unresolved bracket (`dt_tst*(1+tol_err) + dt_tst/2`).  5 is bitwise the reference.  Gate: `test_ocean_kappa_shear` `kshear_dt_refine_trials`. |
| `active_window` / `active_window_margin` | `false` / `3` | Picard TKE/kappa sweeps over the ACTIVE PATCHES only (interfaces with a shear source or a live seed, each widened by `active_window_margin >= 1` and merged where they touch; at most 8 windows, each solved to convergence on its own with kappa = 0 / TKE floor just outside, growing by the margin while its end interface still carries kappa; two windows that grow into each other are merged and the union re-solved) instead of the whole live column.  Same equations, NOT bitwise the full sweep (kappa = 0 and the TKE floor outside the windows); also applies to the vertex solve.  Off is bitwise the reference.  Gates: `test_ocean_kappa_shear` `kshear_active_window`, `kshear_active_window_touching`. |
| `load_balance_log` / `load_balance_selftest_rows` | `false` / `0` | DEV: log the balance plan without moving anything / round-trip the first N rows of each rank through the packed-record path on the same rank (bitwise the plain kernel). |

**Cascade shear adjustment** — `[ocean.shear_adjust]` (ocean path only; an
interior closure in kappa-shear's place, coexists with KPP/EPBL: its diffusivity
is ADDED to `kt` and `kv` every stage, ahead of the ePBL merge under `[ocean.epbl]
combine = "max_shear"`; the column solve runs at thermo cadence).
There is no convergence loop: a column with no interface below `ri_m` costs one
sweep, any other the same fixed list of tridiagonal solves. The constants are
provisional.

| Knob | Default | Meaning |
|---|---|---|
| `enable` | `false` | Master switch (requires `use_closure` + thermodynamics). Refused with `[ocean.kappa_shear] enable`, `[ocean.psurf] in_eos`, and `z_fixed` under a cavity. |
| `ri_m` | `0.25` | Marginal Richardson number the mixing restores (> 0). |
| `c_r` | `0.089` | Growth-rate constant of the cap `c_r S l²`, `l` the thickness of the layer being mixed (> 0). Near bed and surface the eddy size `e = sqrt(c_r) l` is reduced to `1/(1/e + 1/(0.4 z_bed) + 1/(0.4 z_surf))`, with the distances to both. |
| `coarsest_factor` | `8` | Layers merged on the first grid, a power of two ≥ 1; a merged grid of fewer than 3 layers is skipped. `1` solves the full column twice. |
| `bulk_length` | `false` | `l` is also at least `ri_m dU²/dB`, `dU` and `dB` the velocity and buoyancy differences across the layer being mixed: its thickness once at `ri_m`, which one interface of a coarse grid does not show. Acts only where the cap binds (short steps). |
| `cap_start_shear` | `false` | `S` of the cap is also at least the shear at the start of the step. Without it `S` is that of the column mixed over the whole step with no forcing, which at a step near the forcing time falls far below the shear a forced layer keeps. The bound at `ri_m` does not change. Acts only where the cap binds. |
| `spread` | `false` | After the last grid, one more tridiagonal solve `ks - d/dz(lam² dks/dz) = kd` with `lam` the decay length `min(0.82 sqrt(Q)/N, distance to bed or surface)` of Jackson, Hallberg & Legg (2008). `Q` comes from their local energy balance with `kd`, carried away from the mixing interfaces with the decay `exp(-dz/lam)`. |
| `spread_energy` | `false` | After that solve, one tridiagonal solve of their energy equation `d/dz(ks dQ/dz) + ks (S² - N²) - (0.24 N + 0.14 S) Q = 0` with the spread `ks`, then `kd` is spread again with this `Q`. The local balance puts `Q` too high and spreads too far. Two more solves in an unstable column. Inert unless `spread`. |
| `c_q` | `1.0` | Factor on `Q` (≥ 0). Inert unless `spread`. |

**Vmix assembly gate** — `[ocean.vmix]` (ocean path only; the single
downstream floor/clip/smooth/guard stage `vmix_assemble`, run once per stage
after every closure has contributed into kv/kt and `vmix_split_kd_heat_salt`
has derived ks from kt).  All defaults are bit-identical to the pre-assembly
chain.

| Knob | Default | Meaning |
|---|---|---|
| `kv_max` | `huge` (off) | Ceiling on momentum viscosity kv (MOM6 `Kd_max` momentum). |
| `kd_max` | `huge` (off) | Ceiling on tracer diffusivity kt/ks (MOM6 `Kd_max`). |
| `kd_smooth_iterations` | `0` | 1-2-1 horizontal smoothing passes on kv/kt/ks (MOM6 `Kd_smooth`). |
| `vmix_guard` | `false` | Debug-gated negative/NaN diffusivity guard (error-stop, or status-returning testable path). |

**Geothermal bottom heat flux** — `[ocean.geothermal]` (ocean path only;
bed-side analogue of the surface heat flux, deposited into the lowest massive
layer)

| Knob | Default | Meaning |
|---|---|---|
| `enable` | `false` | Master switch (default off ⇒ bit-identical to no geothermal). |
| `q_geo` | `0.0` | Constant bottom heat flux (W/m², positive into the ocean; typical ~0.05–0.1). |

**Surface buoyancy restoring** — `[ocean.restore]` (ocean path only;
relaxes the surface top layer T/S toward scalar targets at rate
`λ = piston/h_top`; piston-velocity form, MOM6 `RESTOREBUOY`-inspired;
non-conservative — increment mirrored into the surface heat/salt budget)

| Knob | Default | Meaning |
|---|---|---|
| `enable_restore_temp` | `false` | Master switch for SST restoring (effective only when `piston_t /= 0`). |
| `enable_restore_salt` | `false` | Master switch for SSS restoring (effective only when `piston_s /= 0`). |
| `piston_t` | `0.0` | SST piston velocity (m/day, MOM6 `FLUXCONST_T`; converted to m/s at seed). |
| `piston_s` | `0.0` | SSS piston velocity (m/day, MOM6 `FLUXCONST_S`). |
| `restore_sst` | `0.0` | Scalar target SST (degC), in the model T convention (θ, or CT under `cons_abs`); never converted. |
| `restore_sss` | `0.0` | Scalar target SSS (PSU), in the model S convention (SP, or SA under `cons_abs`); never converted. |
| `sss_file` | `""` | File-based SSS target (OM3 `SALT_RESTORE_FILE`); blank keeps the scalar target. See the file-based restoring row of the forcing table. |
| `sss_var` | `"salt"` | Variable in `sss_file`. |
| `sss_time_cyclic` / `sss_cycle_period` | `true` / `31536000` s | Climatology wrap (reader `DATA_TIME_CYCLIC`) and its period. |
| `max_delta_sss` | `999` | Cap on `|S_target - S|` (g/kg); 999 = no clamp. |
| `sss_adjust_net_zero` / `sss_adjust_by_scaling` | `false` / `false` | Remove the global net salt flux; by scaling, else by subtracting the wet-area mean. |
| `sss_as_sflux` | `false` | Must be `true` with `sss_file` (salt-flux form is the only one). |
| `sss_convention` | `"model"` | `"practical"`: the file is SP, converted to SA under `cons_abs`. |

**Ocean** dials live in the per-concern `[ocean.<group>]` tables
(`vmix`, `hvisc`, `bdrag`, `pgf`, `coriolis`, …) — see the working envelope in
[`CAPABILITIES_AND_LIMITATIONS.md`](CAPABILITIES_AND_LIMITATIONS.md).

<!-- TODO: windowed tracer advect (dt_tracer_advect_ratio) — add a row to a
     tracer-advection cadence section when the tracer-advection matrix branch
     (docs/tracer-advection-matrix) merges; the scheme lives in
     continuity_t (rdb_continuity.F90) and is gated by [ocean.vmix]. -->

## 17. Keeping this current

1. **Per-capability PR step.** The `AGENTS.md` "Implementing changes" workflow
   gains a step: *input knob → kernel → unit test → **closure-matrix row** →
   pre-commit + fortitude → ctest → commit.* One row per scheme is cheap.
2. **Automated gate.** `tools/check_closure_matrix.py` parses the closure knobs
   from `src/core/rdb_config.F90` inputs and the ocean tables, asserts
   each appears somewhere in this file, and checks that every test named here
   exists in `tests/CMakeLists.txt`. Wired into pre-commit + CI so drift fails
   the build instead of rotting silently (this matrix was born because the prose
   in `CAPABILITIES_AND_LIMITATIONS.md` drifted — it still claims PP81 is the
   only coastal mixing scheme, three closures ago).

## Appendix A: change history

Dated reconciliation log, kept verbatim. Read it for the history of why a row
looks the way it does. It is not needed to use the tables.

- **2026-12-25** — `[ocean.epbl] combine = "max_shear"` is no longer refused
  with `[ocean.shear_adjust]`: the cascade is solved and merged ahead of the ePBL
  merge on this branch only, as kappa-shear is, and ePBL adds `max(kd_epbl -
  kd_shear, 0)` (kv: `max(Pr_epbl kd_epbl - kd_shear, 0)`). No new knob;
  `"add"`/`"max"` are unchanged (bit-identical).
- **2026-12-22** — `[ocean.ice_frazil] buoyancy` (default on, read only with
  `enable`): suspended crystals lighten the water. Pressure force, `rho_layer`,
  EPBL, KPP, kappa-shear, tidal and BBL mixing, the viscous BBL, isopycnal
  slopes, Redi, the density coordinates and density-space output read
  `density_salinity` instead of the S tracer. Without crystals it is the S
  tracer, bit-identical.
- **2026-12-22** — `[ocean.ice_frazil]` (8 knobs, default off): suspended
  frazil. Supercooled water keeps its temperature and grows crystals, one
  tracer registered last with its own optional restart tag; ice reaches the
  CICE-port bank only where crystals surface. Off = no tracer, no
  allocation, bit-identical.
- **2026-12-21** — `ts_convention = "cons_abs"` + `[ocean.cavity_melt] enable`
  is no longer refused. The far-field CT/SA is converted to θ/SP, the
  three-equation solver runs unchanged on its own linear ISOMIP+ liquidus
  (`cavity_liquidus_eos`), and `T_b`/`S_b` return as CT/SA. The melt never
  reads `tfreeze_set`, `tfreeze_form` or `tfreeze_sat_frac`; they matter only
  to frazil and sea ice, when those run. No new knob;
  `pot_prac` is bit-identical and still requires `tfreeze_set = "isomip"`.
- **2026-10-27** — `[ocean.epbl] combine = "max_shear"` (third value, no
  new knob): kappa-shear runs and merges BEFORE the ePBL merge on this branch
  only and ePBL adds `max(kd_epbl - kd_shear, 0)` (kv: `max(Pr_epbl kd_epbl -
  prandtl_turb kd_shear, 0)`), giving `bg + max(ePBL, kappa-shear)`. The
  `"add"`/`"max"` order is unchanged (bit-identical).
- **2026-10-27** — `[ocean.vmix] interior_closure` (`"pp81"` default |
  `"none"`) and `bkgnd_prandtl` (default `-1`, off). `"none"` runs no PP81
  kernel: the interior `kv`/`kt` are seeded each stage with the background
  (scalar, Henyey or Bryan-Lewis; additive with the contributors), with
  ePBL, kappa-shear, tides, convection and double diffusion adding on top
  (ACCESS-OM3 sets `USE_PP81 = False`). `bkgnd_prandtl > 0` ties the momentum
  floor to the tracer background in use. `bkgnd_prandtl` was previously a
  Bryan-Lewis-only knob defaulting to 1; the default is now the off sentinel
  and an unset value resolves to 1 under `bkgnd_profile`, so every existing
  configuration is bit-identical. KPP is not refused with `"none"`: its
  overlay only `max()`es into whatever is in `kv`/`kt`.
- **2026-10-27** — OM3 lateral-viscosity floors: `[ocean.hvisc]`
  `kh_sin_lat` / `kh_pwr_of_sine` (latitude Laplacian floor), `ah_vel_scale`
  (biharmonic velocity-scale floor) and `bound_coriolis_biharm` /
  `bound_coriolis_vel` (Coriolis bound on Smagorinsky_AH). All default off,
  bit-identical; the biharmonic knobs require `smag_ah`, `kh_sin_lat`
  requires a non-cartesian grid.
- **2026-10-27** — MEKE GM source from the bolus work: `[ocean.gm]
  gm_src_form` (`"local"` default, bit-identical | `"work"`; inverse of MOM6
  `MEKE_GM_SRC_ALT`, OM3 uses `"work"`). `gm_work_source` replaces `gm_src` by
  the PE-release rate of the final transports (sees FGNV, EBT structure and
  the limiters, which the local form does not). Test: `test_ocean_gm_work`.
- **2026-10-27** — GM PR-4: `[ocean.gm] use_fgnv`, `fgnv_filter_scale`,
  `fgnv_c_min`, `fgnv_strat_floor` (MOM6 `KHTH_USE_FGNV_STREAMFUNCTION`,
  `FGNV_FILTER_SCALE`, `FGNV_C_MIN`, `FGNV_STRAT_FLOOR`). Ferrari et al.
  (2010) streamfunction BVP per face column (symmetric tridiagonal, Thomas)
  on the (EBT-structured when `use_ebt_struct`) unlimited streamfunction,
  default off, bit-identical. Test: `test_ocean_gm_fgnv`.
- **2026-10-27** — GM PR-3: `[ocean.gm] use_ebt_struct` (default off,
  bit-identical) gives the thickness diffusivity the EBT vertical structure
  of the wave-speed slot; the "Deferred: EBT" item in the GM history is
  closed.  Refused without GM or without `use_ebt`.
- **2026-10-27** — File-based SSS restoring (OM3 `RESTORE_SALINITY`,
  `SALT_RESTORE_FILE`, `MAX_DELTA_SRESTORE`, `ADJUST_NET_SRESTORE_*`,
  `SRESTORE_AS_SFLUX`): `[ocean.restore] sss_file`, `sss_var`,
  `sss_time_cyclic`, `sss_cycle_period`, `max_delta_sss`,
  `sss_adjust_net_zero`, `sss_adjust_by_scaling`, `sss_as_sflux`,
  `sss_convention`. Salt-flux form with a per-cell clamp and a global
  zero-net adjustment (EFP sums); defaults off, bit-identical.
- **2026-10-27** — Redi diffusive-CFL control: `[ocean.redi]
  check_diffusive_cfl` and `max_diffusive_cfl` (OM3 `CHECK_DIFFUSIVE_CFL` /
  `MAX_TR_DIFFUSION_CFL`). Local face cap, global-max subcycle count,
  inter-pass tracer halo refresh. Defaults off, bit-identical. Configure now
  warns on `kappa_h > 0` with Redi on.
- **2026-10-26** — TEOS-10 PR 3: `[ocean.zinit] input_convention`
  (`pot_prac` default | `cons_abs`); file z-init, bulk flux and scalar
  restoring now run under `cons_abs` (their PR 2b refusals are lifted);
  derived diagnostics `temperature_pt` / `salinity_sp`. Defaults
  bit-identical. Still refused under `cons_abs`: sea ice (PR 4) and cavity
  melt.
- **2026-10-27** — OM3 frazil: `[ocean.ice] frazil_column`,
  `pressure_dependent_frazil`, `reclaim_frazil` (full-column, pressure-
  dependent frazil with reclaim; Boussinesq pressure, surface pressure zero)
  and `bound_salinity` / `min_salinity` (non-conservative salinity floor).
  All default off (`reclaim_frazil` defaults true but is inert without
  `frazil_column`), so existing runs are bit-identical. OM3 `HFREEZE` is the
  coupler's melt-potential depth, not a frazil depth: not implemented.
- **2026-10-25** — TEOS-10 PR 4: `cons_abs` + `[ocean.ice] enable` is no
  longer refused. The ice-ocean boundary converts once (IOC/SCOR/IAPSO 2010;
  McDougall & Barker 2011): the ice stays θ/SP, the ocean heat budget stays
  CT/SA. Frazil and basal-flux heat use `eos%c_p` instead of the fixed 3992
  (same default, bit-identical). Frazil is evaluated at p = 0 only (until the 2026-10-27 `frazil_column` entry). No new
  knobs; `pot_prac` is unchanged.
- **2026-10-25** — `ts_convention = "cons_abs"`, `tfreeze_form = "teos_poly"`,
  `tfreeze_sat_frac` and `c_p` added (§6). OM3's `MOM_parameter_doc.all`
  (`USE_CONTEMP_ABSSAL = True`, `EQN_OF_STATE = "ROQUET_RHO"`,
  `TFREEZE_FORM = "TEOS_POLY"`, `C_P = 3992`) fixed the defaults: sat
  fraction 0 and `c_p = 3992` under both conventions. All default to the previous behaviour
  (bit-identical). Not yet covered under `cons_abs`: initial-condition
  conversion, PT/SP diagnostics, sea ice and cavity melt (refused);
  initial conditions, PT/SP diagnostics, bulk flux and restoring landed in PR 3.
- **2026-10-13** — `eos = "roquet_rho"` added (§6). **Answer change for
  `roquet_spv` and `roquet_rho`:** their PT→CT conversion carried two
  misplaced polynomial terms; it now uses the GSW-verified
  `rdb_teos10_convert`. Over SP 0–42, θ −2 to 32 °C, p 0/1000/5000 dbar:
  max |ΔCT| = 2.3e-2 °C, max |Δρ| = 4.5e-3 kg/m³ (both variants). Pinned by
  `test_ocean_eos_roquet :: roquet_model_ct_pins_gsw`.
- **2026-10-13** — `eos = "roquet_rho"` through the FV-MOM6 in-situ density
  PGF: `roquet_rho` now has its own factored in-situ PCM + reconstruction
  kernels (`roquet_rho_pcm_dpa_intz`/`_face`, `roquet_rho_recon_dpa_intz`/
  `_face` in `rdb_ocean_pressure_force.F90`, mirroring the Wright and
  Roquet-SpV paths; Adcroft, Hallberg & Harrison 2008 analytic-FV form),
  wired into the 3-way dispatch of `compute_fv_mom6_insitu_pcm_impl` and
  `compute_fv_mom6_reconstruct_impl`. The configure-time refusal of
  `eos="roquet_rho"` + `[ocean.pgf] form="fv_mom6"` with the default
  `insitu_density=true` is **lifted** — the combination now validates and
  runs the in-situ path by default, matching `roquet_spv`. Knob surface is
  unchanged (no new input key), and `roquet_rho` was refused before this
  change, so no existing accepted run re-baselines. Gated by
  `test_ocean_pgf_roquet_rho`, `test_ocean_pgf_insitu ::
  thermobaric_face_matches_insitu_oracle_roquet_rho` /
  `rest_partial_steps_zero_pgf_roquet_rho`, `test_config ::
  roquet_rho_insitu_pgf_accepted`.

**Full notes in the archive:** [the full dated change log (2026-08-04 to 2026-10-06)](CLOSURE_MATRIX_ARCHIVE.md#a26)
