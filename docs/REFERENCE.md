# Roundabout — Physics & Numerics Reference

Canonical reference for the physics, numerical schemes, boundary
conditions, validation tests, and input configuration. **Codebase
structure, build system, GPU programming model, and kernel API live in
[`AGENTS.md`](../AGENTS.md) + [`docs/codebase/`](codebase/INDEX.md) —
this file is the science-and-config view.** Ocean dynamical-core
orientation: [`src/core/ocean/README.md`](../src/core/ocean/README.md);
contracts: [`docs/codebase/CONTRACTS.md`](codebase/CONTRACTS.md); plan:
[`docs/ROADMAP_OCEAN.md`](ROADMAP_OCEAN.md). Per-closure knob tables:
[`docs/CLOSURE_MATRIX.md`](CLOSURE_MATRIX.md) and the auto-generated
[`docs/generated_nml_knobs.md`](generated_nml_knobs.md).

> **Scope note.** The `sim_type='coastal'` regime — the A-grid HLL/HLLC
> path, the unstructured triangular (KNP central-upwind) backend, the
> semi-implicit (Casulli) free surface, the non-hydrostatic extension,
> and the C/Python FFI — was split out into a **separate repository**.
> This tree is ocean-only. Nothing below describes those paths.

*Last reconciled against the source: 2026-08-23 (coastal carve-out).*

## 1. Overview

Portable GPU-native ocean solver written in Fortran. One regime, one
backend:

- **`sim_type='ocean'`** — structured Arakawa C-grid hydrostatic
  dynamical core. Continuity-PPM layer transport, PV-conserving
  (Sadourny) Coriolis-advection, finite-volume pressure gradient,
  split-explicit RK2, Wright (1997) nonlinear EOS, ALE
  Lagrangian-then-remap vertical coordinate. Targets 1 km
  submesoscale-resolving regional-to-basin hydrostatic ocean.

`sim_type` is pinned: `"ocean"` is the default, the only value in the
config schema's enum, and `validate_config` aborts fail-loud on anything
else.

Horizontal grids are selected by `[ocean.grid] grid_config`:
`cartesian` (default), `spherical` lon-lat sector, `supergrid` (MOM6
mosaic reader), and `tripolar` (Murray 1996 bipolar Arctic cap closed by
a north fold, bit-identical on any rank count).

## 2. Governing Equations

Layered hydrostatic Boussinesq primitive equations in a generalised
vertical coordinate, vector-invariant form (per layer `k`, bottom-up):

```
∂h_k/∂t + ∇·(h_k u_k) = 0

∂u_k/∂t + (f + ζ_k) ẑ × u_k + ∇(KE_k) =
    -(1/ρ_0) ∇p_k + ∇·(ν_h ∇u_k) + ∂/∂z(ν_v ∂u_k/∂z) + F_k

∂(h_k θ_k)/∂t + ∇·(h_k u_k θ_k) =
    ∇·(κ_h h_k ∇θ_k) + ∂/∂z(κ_v ∂θ_k/∂z) + Q_θ

p_k = p_surf + g Σ_{m>k} ρ_m h_m + ½ g ρ_k h_k      (hydrostatic)
ρ_k = ρ(S_k, T_k, p)                                (equation of state)
```

- `h_k` layer thickness — the prognostic continuity variable
- `u_k` layer horizontal velocity, stored on C-grid faces
- `η` free-surface elevation (`Σ_k h_k = H + η`)
- `ζ_k` relative vorticity at cell corners, `KE_k` kinetic energy at
  cell centres
- `f` Coriolis parameter; `θ` any registered tracer (salinity,
  temperature, passive)
- `F_k` surface wind stress / bottom drag / lateral-closure forcing

Continuity is a **transport equation**, not a constraint: the layer
thickness is prognostic, so there is no Poisson solve and no FFT
projection anywhere in the dynamical core.

## 3. Numerical Schemes

### Spatial discretisation

- **Grid**: Arakawa C-grid finite volume — `η`, `h`, `S`, `T`, `ρ` at
  cell centres; `u` on x-faces, `v` on y-faces; `ζ` and PV at corners.
  SoA `(nx, ny, nz)` for coalesced GPU access.
- **Continuity**: continuity-PPM (piecewise-parabolic thickness
  reconstruction with a positive-definite limiter) drives the per-layer
  mass fluxes; tracers ride the same fluxes (`[ocean.continuity]`).
- **Coriolis + advection**: Sadourny PV-flux vector-invariant form
  (`[ocean.coriolis] form=`) — enstrophy-conserving (default,
  velocity form), energy transport form (`sadourny_energy`), or the
  Hollingsworth-Källén guard (`sadourny_hk`). The orthogonal
  `pv_adv_scheme=` selects the corner-vorticity→face interpolation:
  `centered` (default, bit-identical 2-point average) or
  `weno3`/`weno5`/`weno7` (upwind-biased WENO-Z, MOM6 WENOVI{3,5,7}TH).
  `weno5`/`weno7` need `nghost ≥ 4`/`5` — stencil radius + 1, the
  halo at which a decomposed run is bit-identical to one rank (fail-loud
  via `pv_adv_required_nghost`).
- **Pressure gradient**: finite-volume, `[ocean.pgf] form=` —
  Montgomery potential (`mont`, **default**), z-corrected FV
  (`fv_lite`), FV + Wright in-situ
  Picard re-evaluation (`fv_wright`), the MOM6 `PressureForce_FV_Bouss`
  port (`fv_mom6`), or the NK=2-only reduced-gravity `gprime`. Optional
  in-layer PLM/PPM T/S reconstruction (Boole quadrature).
- **Vertical**: ALE — advance Lagrangian, then conservatively remap onto
  the target coordinate (`[vcoord] remap_method`, PPM by default).

### Time integration

Split-explicit RK2. Each outer step:

1. **Slow tendencies** — Coriolis-advection, PGF, lateral viscosity,
   vertical mixing (backward-Euler tridiagonal), bottom drag, surface
   stress, tracer hdiff/vdiff, vertical advection.
2. **Barotropic fast loop** — `n_inner` forward-backward-Euler substeps
   on `(η, u_bt, v_bt)` plus the nonlinear `ζ + KE` terms.
   `[ocean.bt] auto_n_inner = true` derives `n_inner` from the
   gravity-wave CFL **once, at configure time** (`configure_ocean_bt_split`),
   writing the resolved value back into the config. The CFL is evaluated
   PER WET CELL — local depth with local cell size,
   `dt_bt = min_wet cfl_bt_safety/√(g·max(b,1)·(1/dx²+1/dy²))` (MOM6
   `set_dtbt`), reduced across ranks — never the deepest depth anywhere
   against the smallest cell anywhere (which on a tripolar grid is a land
   cell at a bipole). It is not re-derived
   per step: CFL truncation is a counter (`dyn%ntrunc_total`), not a
   controller.
3. **BT correction** — distributes the barotropic `Δu` back into the
   layers uniformly (MOM6 `u_accel_bt`); optionally biased by the vdiff
   viscous remnant γ (`correction_visc_rem`, weight `γ_k/⟨γ⟩_h`, depth
   mean preserved).  `correction_h_weighted` is RETIRED (refused at
   configure: energy-non-conserving, no MOM6 counterpart).
4. **Stage 2** — under `ssp_rk2` a second, identical stage runs and the
   two stage outputs are averaged (Heun). Under the default `pred_corr`
   there is a single prognostic update: the predictor advances a
   provisional velocity to `pc_be * dt`, and the corrector takes the full
   step with tendencies evaluated on the barotropic-window means.

`[ocean.bt] split_scheme` selects the outer scheme: `pred_corr`
(default — the MOM6 predictor-corrector, which lifts the internal-wave
`dt` ceiling) or `ssp_rk2` (experimental — widest envelope, but it grows
internal gravity waves out of a stratified rest state and damps
depth-mean waves by `cos(ω·dt)` per step, so tides and surge should not
be trusted under it; see
[Energy errors of `ssp_rk2`](CAPABILITIES_AND_LIMITATIONS.md#energy-errors-of-ssp_rk2)). The ALE remap and the thermodynamic kernels
are gated on the thermo cadence (`[ocean.vmix] dt_therm_ratio`, MOM6
`DT_THERM`); horizontal tracer advection has its own window
(`dt_tracer_advect_ratio`).

At `dt_therm_ratio = N > 1` the thermodynamic step applies its surface flux over `N*dt`, so the
fluxes that arrive every dynamic step from the prescribed atmosphere and the data-forcing files
(shortwave, longwave, latent, sensible and fusion heat, `heat_added`, `salt_flux`, precipitation,
evaporation, runoff, and the enthalpy of rain and snow) are summed per step and replaced by their
time mean when the net `Q_heat`, `Q_salt` and (under `freshwater = "mass"`) `fw_net` are assembled,
so the heat applied over the interval is `dt` times the sum of the per-step fluxes (the standard
coupled-model treatment). The shortwave that penetrates (`sw_net`, with
`sw_source = "q_sw"`) is formed from the same mean. Wind stress is per step, and so are the
sea-ice and ice-shelf components, which are already interval quantities. The samples are those of
the `N` dynamic steps that precede the assembly, and the assembly is spent by the NEXT thermo step: with `diabatic_first = true` that step leads the following interval, so the mean lags the interval it is spent over by a full `N*dt` (energy is conserved, the diurnal phase is shifted); with `diabatic_first = false` (the OM3 order) the lag is about one step and the first interval has `N-1` samples. The sums and the
count are restart state, so a checkpoint inside an interval resumes bit-identically. At
`dt_therm_ratio = 1` none of this runs.

Because the gravity-wave mode is sub-cycled rather than resolved by the
outer step, the outer `Δt` is bounded by advective/baroclinic CFL, not by
`dx/√(gH)` — O(minutes) in practice (`dt_fixed = 1200 s` in the
MOM6-reference double gyre). The driver requires `dt_fixed > 0`; there is
no adaptive-CFL helper on this path.

### Design rationale

Explicit time-stepping with a sub-cycled fast mode maps to GPU
parallelism without global solves, outside the per-column tridiagonals.
`do concurrent` is portable across GPU vendors with a CPU fallback and no
separate kernel implementations. Continuity as a transport equation keeps
the vertical coordinate free to be Lagrangian, which is what makes the
ALE remap a drop-in rather than a rewrite.

## 4. Boundary Conditions

Per-edge tags via `[ocean.bc]` (`west` / `east` / `south` / `north`),
parsed onto the `OBC_*` taxonomy in `rdb_ocean_boundary_types`:

| Type | Code | Description |
|------|------|-------------|
| `OBC_WALL` | 1 | Closed wall (hard zero). Default for every edge. |
| `OBC_OPEN` | 2 | Flather radiation — gravity-wave outflow, η clamped to a reference (`data_eta_*`) |
| `OBC_TIDAL` | 3 | Prescribed multi-constituent η, composed into `data_eta_*` |
| `OBC_NESTED` | 4 | Reserved (not implemented); behaves like OPEN to the kernels |
| `OBC_INFLOW` | 5 | Reserved — prescribed normal velocity + tracer |
| `OBC_DISCHARGE` | 6 | Reserved — prescribed volume flux |
| `OBC_CLAMPED` | 7 | Hard Dirichlet on η + u + v + per-tracer values, sourced from `data_*` |
| `OBC_SPONGE` | 8 | Relaxation band — the BC kernel falls through to WALL at the outer face; the sponge kernel relaxes the interior band toward `data_*` targets |
| `OBC_CHAPMAN` | 9 | Orlanski radiation on η with implicit phase-speed estimation; persistent `eta_old_<edge>` state |
| `OBC_PERIODIC` | 10 | Ghost-wrap periodic. Requires `nghost ≥ 3` (PPM + biharmonic stencil) and must be paired (west ⟺ east; south ⟺ north). Cannot combine with `OBC_SPONGE` on the same edge. |
| `OBC_TRIPOLAR_FOLD` | 11 | Tripolar north-fold seam (Murray 1996). NORTH edge only; requires periodic west/east. |

Open edges carry a per-layer zero-gradient baroclinic anomaly on top of
the barotropic Flather mean, plus per-edge tracer inflow values and
asymmetric nudging. Boundary tides pick up the nodal correction when
`[ocean.bc] obc_tidal_nodal` is set — it shares the `[ocean.tides]`
reference epoch with the interior body tide, so the two stay
phase-consistent.

The sponge has two implementations: the legacy `bc`-band relaxation
(default) and the real per-cell sponge (`[ocean.sponge] enable`, with
per-edge `*_width` / `*_strength` overrides) which relaxes momentum
toward `u_ref`/`v_ref` and every registered tracer toward `ref_tracer`,
mirroring S/T into the sponge budget accumulators.

Two reference states ship, selected by `[ocean.sponge] target_source`:

| `target_source` | Reference |
|---|---|
| `"ic"` (default) | Snapshot of the seeded initial condition, taken once, before any restart read. A "nudge toward a parent climatology" is then reachable through `[ocean.zinit]` with no new reader. |
| `"linear_z"` | ANALYTIC affine geopotential profile — `T(z) = lin_t_ref + lin_dt_dz·z`, `S(z) = lin_s_ref + lin_ds_dz·z`, **z positive UP**, the `[ocean.zinit] source="linear"` convention — **re-evaluated on the live layer geometry once per outer step**. Non-S/T tracers and `u_ref`/`v_ref` still come from the IC snapshot. |
| `"file"` | Recognised, aborts at `validate_config` (needs the static-2-D reader). |

`"linear_z"` is what makes a restoring profile that DIFFERS from the
initial condition expressible (ISOMIP+ Ocean1: cold start, warm far
field; Ocean2: the reverse). It is re-evaluated rather than frozen
because under sigma/ALE the layer centres move — with the free surface,
with the remap, and under an ice lid — so a target sampled once at t = 0
lives on the t = 0 layer positions and drifts away from the geopotential
profile that was asked for. Where the sponge IS the whole forcing, that
drift changes the experiment. The refresh walks the sponge cells only
(`Idamp = 0` is the mask, for the refresh as for the relaxation), and
measures depth from `z_draft` under a cavity.

`[ocean.sponge] ramp` selects the band shape from the tagged wall
(`d = 0`) inward: `"cosine"` (default, `0.5·(1+cos(π·d/band))`, the
legacy shape, bit-identical) or `"linear"`, `(band − d − 0.5)/band`.
The linear form is the cell-centre evaluation of ISOMIP+ Eq. (20),
`γ(x) = γ0·max(0, (x−x_r0)/(x_r1−x_r0))` (Asay-Davis et al. 2016) —
`γ0` is the existing `sponge_strength` (already 1/s, i.e. 1/τ) and the
x-range is the existing band width in cells, so no `tau_boundary` or
x-range knob is needed.

**Deferred**: per-layer Orlanski phase-speed radiation, file-backed
boundary-data backends (the polymorphic `update(t, bc)` call site is
wired in the driver; only the constant backend ships), and live nesting.

## 5. Layered Solver

The layered C-grid state (`multilayer_state_t`) carries `h_layer`,
`hu/hv_layer`, the tracer registry, `rho_layer`, and the budget
accumulators. `[nonhydrostatic] nz_layers` sets the layer count;
`use_multilayer` enables the coupled vertical stack.

### Vertical layer convention (load-bearing)

**Bottom-up (ROMS-style)**: `k=1` is the bed, `k=nz` is the surface
layer. Surface forcings land at `(:, :, nz)`; bed forcings at
`(:, :, 1)`. Any new kernel must follow this — PGF, `rho_ref`, per-layer
drag, vcoord output, surface tracer fluxes and vertical exchange all
assume it.

### Vertical coordinates

Dispatched via `vcoord_type` (input) → `parse_vcoord_type` →
`VCOORD_*` enum. Every family routes through the same ALE remap:

| Tag | Coord | Status | Notes |
|---|---|---|---|
| `sigma` | Pure sigma | Production | Terrain-following; layers rescaled by `dsig(k) * H`. Default. |
| `zsigma` | Smoothstep blend sigma→z | Production | Conservative remap. The blend depth/width are internal defaults on `ocean_vcoord_t`, not input knobs. |
| `zstar` | MOM6 z* | Production (new 2026-10) | MOM6 `REGRIDDING_COORDINATE_MODE = "Z*"` (`build_zstar_column`): the `z_fixed` nominal profile (`max_depth/nz`, or `z_fixed_profile = "list"`/`"tanh"`) dilated per column by `(H + η)/H`, over `z_fixed`'s partial bed cell and `zstar_h_min` bed fillers. Liveness is decided at `η = 0`, so the pattern is exactly static for `η` of either sign and the `η = 0` target is `z_fixed`'s bit for bit; `zfixed_closed_faces` applies unchanged. Refused under a cavity and with wet/dry. Until 2026-10 this tag ran the sigma branch; every input that selects it changed answers. Alias `zstar_lite`. |
| `sigma_shelf_zstar` | MOM6 SIGMA_SHELF_ZSTAR | Refused under a cavity | A second name for `zstar` (one `VCOORD_ZSTAR` code, one kernel): without an ice shelf the two are bit-identical, and a restart written under one reads under the other. With an ice draft `d` over a bed `D`, the nominal interface depths are first scaled by `(D − d)/D`: the profile fills the water column `H = D − d` between the ice base and the bed (`z_fixed` clips its levels at the ice base instead). Every layer keeps MOM6's minimum thickness `min(zstar_h_min, (H + η)/nz)` and the column sums to `H + η`; without water (`H + η <= 0`) every layer is `zstar_h_min` thick. At the bed, a layer whose nominal top is `Z_k` deep is a filler once `(D − Z_k)·H/D` is at most `H_VANISHED` (1.5e-4 m) plus the fillers below it, so thin water has more bed fillers than the ice-free column. At the ice base, once `H` is well above `nz·zstar_h_min` (centimetres of water), the top layer is `dz_1·H/D` thick or that minimum, and is thicker than `H_VANISHED` for `H > 1.5e-4·D/dz_1`. Near that depth it can cross `H_VANISHED` as `η` moves. MOM6 stretches the whole column with `η`; here only the water above the bed fillers stretches, a difference of at most `n_f·zstar_h_min·|η|/H` per layer (`n_f` bed fillers). In water so thin that MOM6's minimum-thickness sweep would lift the top interface above the ice base, the top stays put and the layers next to it take up the difference. The kernel, the initial-thickness seed and the closed-face target read the draft; `validate_config` still refuses the combination with `[ocean.cavity_dyn]` because no cavity run or closure has been validated on it. |
| `zstar_sigma` | Sigma + z*-lite hybrid | Production | Sigma shallow, a fractional rescale of the global reference table deep (NOT the `zstar` coordinate). Conserves by construction. |
| `zstar_full` | Full per-column z* | Production w/ caveat | Per-column `z_ref(0:nz)` from local bathymetry; surface layer anchored at `zstar_h_surf_target` regardless of H. Bed-side layers can vanish (`zstar_h_min`). Operators that divide by `h_layer` gate on `H_VANISHED = 1.5e-4 m`, and `zstar_h_min` is deliberately kept at or below that marker so the below-bed filler layers stay inert — `validate_config` warns on a larger value (see `rdb_vcoord :: vcoord_h_min_role`). **Caveat**: geometry with frequent wet/dry cycling still leaks salt across the cycle; prefer sigma there. **Slated for retirement** in favour of `zstar` once that is proven on the 1-degree Southern Ocean and the global case. |
| `eulerian_z` / `z` | Fixed z levels | Production | Static interface depths; the classic Eulerian z-coordinate. |
| `z_fixed` / `gprime` | Fixed interface stack | Production | Prescribed interface depths — the reduced-gravity setups. |
| `lagrangian` / `isopycnal` | No remap | Production | The layer *is* the coordinate; pair with `[ocean.isopycnal]` grounding controls. |
| `rho` | Isopycnal | Validation-grade | Places layer interfaces on prescribed potential-density surfaces `rho_target(0:nz)` (lightest→surface, densest→bed), referenced to `rho_ref_pressure` (Pa, default 2e7). PPM-reconstructs the column density profile (from T/S via the device EOS) and inverts (bracket sweep + fixed-8-iter Newton) for the depth where ρ equals each interior target; pre-compaction strips vanished source layers, MOM6 min-thickness inflation floors collapsed layers at `max(zstar_h_min, H_VANISHED)`. Conserves T·h / S·h to round-off. **Caveat**: weakly-stratified columns collapse — RHO alone is validation-grade; the `hycom` hybrid is the production follow-on. |
| `hycom` | Hybrid z*/isopycnal | Production isopycnal coord | The `rho` inversion + a z* nominal floor (Bleck 2002 / MOM6 HYCOM1): after the density-space inversion, a top-down sweep enforces `z(k) ≥ Σ dz_k·(H+η)/H`, clamped to the bed, where `dz_k` is the z* coordinate resolution IN METRES — the `z_fixed_profile` table (`max_depth/nz_layers` under `"uniform"`, `z_fixed_dz` / the tanh ramp otherwise), as MOM6 HYCOM1 takes its `coordinateResolution` from `ALE_COORDINATE_CONFIG`. So the near-surface band has a fixed depth range in every column (a shallow column's deeper interfaces clamp onto its bed) while the deep interior tracks isopycnals. Until 2026-10-02 the floor was `Σ dsig·(H+η)` with `dsig ≡ 1/nz` — a column fraction, i.e. a SIGMA floor that set 95 % of the 1° Southern Ocean's interfaces. Reuses `rho_target` (`rho_target_profile`)/`rho_ref_pressure`; adds a bottom-up density monotonize before the inversion. Conserves to round-off; the z* floor is a *surface-side minimum* (deep interior may still collapse — by design). `only_improves` + interface-depth caps deferred. |

`[vcoord] thickness_config` selects the **initial** layer-thickness
profile, which is distinct from the running coordinate — see the note
under `[vcoord]` in §7.

### Tracer registry

Two prognostic tracers are registered by default:

- **Salinity** `S` (PSU), conserved as `hS = h_layer × S`
- **Temperature** `T` (°C), conserved as `hT = h_layer × T`

`multilayer_state_t%register_passive_tracer(grid, name, units,
long_name, idx)` grows the registry at setup (6-arg; `idx = 0` on
refusal; `registry_locked` after `enter_data` closes the `mem:separate`
device-map foot-gun). Every passive-transport kernel — advection, ALE
remap, vertical exchange, vertical/horizontal diffusion, Redi, sponge,
halo/fold, OBC ghost + reservoirs, restart — already loops the registry,
so a newly registered tracer rides them for free; only a named EOS /
surface-flux coupling and a diag `fill_<name>` need hand-wiring. Budget
attribution is `tracer_t%budget_id` (`NONE`/`HEAT`/`SALT`), never an
index comparison.

Shipped packages: **ideal age** (`[ocean.tracers] enable_ideal_age`)
and **pseudo-salt** (`enable_pseudo_salt`, Shao 2016 verification tracer
— seeded to S, given S's surface salt flux and non-local mirror; the
deviation measures the passive-vs-active transport-path error). Both
default off ⇒ bit-identical. `[ocean.tracers] passive = "dye"` carries
tracers without a source by name alone. Recipe for one with physics:
[`docs/howto/add_passive_tracer.md`](howto/add_passive_tracer.md).

### Equation of state

`[ocean.eos]` selects the density kernel. The Wright (1997) nonlinear
rational fit is the production path; a Roquet et al. (2015) TEOS-10
polynomial and a linear form are available for validation. The linear
form is

```
ρ_k = ρ_0 + β_S × (S_k - S_ref) - α_T × (T_k - T_ref)
```

with `β_S` the haline contraction coefficient and `α_T` the thermal
expansion coefficient.

> **`α_T` and `β_S` are DIMENSIONAL — read this before writing any
> buoyancy expression.** This is the density-ANOMALY form, so
> `α_T = −∂ρ/∂T` in **kg m⁻³ per °C** and `β_S = +∂ρ/∂S` in **kg m⁻³ per
> PSU** (realistic seawater: `α_T ≈ 0.17–0.25`, `β_S ≈ 0.78`). They are
> **not** the fractional `(1/ρ)·∂ρ/∂T` coefficients (`≈ 2×10⁻⁴ K⁻¹`) that
> the KPP / mixed-layer literature also calls `α`. Every buoyancy,
> buoyancy flux, N², reduced gravity or thermal-wind expression built from
> them therefore carries an explicit `1/ρ₀`:
>
> | quantity | correct form |
> |---|---|
> | buoyancy | `b = −g·ρ′/ρ₀` |
> | Brunt–Väisälä | `N² = −(g/ρ₀)·∂ρ/∂z` |
> | reduced gravity | `g′ = (g/ρ₀)·Δρ` |
> | surface buoyancy flux | `B_0 = (g/ρ₀)·(α_T·F_T − β_S·F_S)` |
> | thermal wind | `∂U/∂z = −(g/(ρ₀·f))·∂ρ/∂y` |
>
> with the kinematic surface fluxes `F_T = Q_heat/(ρ₀·c_p)` [K m/s] and
> `F_S = Q_salt/ρ₀` [PSU m/s]. Dropping the `1/ρ₀` scales the result by
> ρ₀ ≈ 1035 — it is invisible only when `α_T` is *itself* given the
> fractional magnitude, which is exactly what the `1.7e-4` default below
> does. KPP's `B_0` shipped without the `1/ρ₀` until it was fixed; the
> regression gate is `tests/test_ocean_buoyancy_flux.F90`, which also
> pins KPP's `B_0` and EPBL's `b0` to the same number.


The whole reference state — all five of `α_T`, `β_S`, `T_ref`, `S_ref`,
`ρ_0` — is set from **`[ocean.ic]`**:

| Knob | Default | Units |
|---|---|---|
| `alpha_T` | `1.7e-4` | kg/m³ per °C |
| `beta_S` | `7.6e-4` | kg/m³ per PSU |
| `T_ref` | `10.0` | °C |
| `S_ref` | `35.0` | PSU |
| `rho_0` | `1035.0` | kg/m³ |

> **UNITS TRAP — `α_T`/`β_S` are DIMENSIONAL, not fractional.** The form
> above is the density-ANOMALY one, so the coefficients carry kg/m³ per
> unit T/S. Most protocols quote the FRACTIONAL coefficients of the
> equivalent `ρ = ρ_0·(1 − α·(T−T_ref) + β·(S−S_ref))`, with `α` in
> 1/°C and `β` in 1/PSU. **Convert by multiplying by `ρ_0`:**
> `alpha_T = ρ_0·α`, `beta_S = ρ_0·β`. For example ISOMIP+ (Asay-Davis
> et al. 2016: `α = 3.733e-5` 1/°C, `β = 7.843e-4` 1/PSU,
> `ρ_0 = 1027.51`) becomes
> `alpha_T = 3.8356948e-2`, `beta_S = 8.0587609e-1`. Feeding the
> fractional numbers straight in under-states the density response
> ~1000× — a plausible but far too weakly stratified run. Locked by
> `tests/test_ocean_linear_eos_knobs.F90`.

#### The α/β a boundary-layer closure uses (`[ocean.vmix] buoyancy_coeffs`)

The five knobs above are the LINEAR EOS's reference state. Under
`eos="wright"` or `"roquet_spv"` the density is not that expression, and
`alpha_T`/`beta_S` are not that EOS's coefficients — they are whatever
the input happens to say. Seawater's real thermal expansion is
strongly state-dependent: it collapses toward zero at the freezing point
and grows with pressure (thermobaricity). Measured from the shipped
Wright (1997) branch at `S = 34.5`:

| state | `α = −∂ρ/∂T` (kg/m³ per °C) |
|---|---|
| −1.9 °C, surface | `2.619e-2` |
| −1.9 °C, 500 dbar | `4.262e-2` |
| −1.9 °C, 1000 dbar | `5.871e-2` |
| 10 °C (`S = 35`), surface | `1.711e-1` |

So a 10 °C-calibrated constant over-states the melt-driven buoyancy flux
under an ice shelf by a factor of several, and the error is not even
depth-uniform.

`eos_buoyancy_coeffs(eos, T, S, p, alpha_T, beta_S)` returns the ACTIVE
EOS's pair — `α = −∂ρ/∂T`, `β = +∂ρ/∂S`, in the same DIMENSIONAL
convention as the knobs above — differentiated in closed form per variant
(`eos_density_derivs` is its signed twin, `∂ρ/∂T`, `∂ρ/∂S`). Both are
`pure elemental` and `!$acc routine seq`, so they work on a host array
sweep and inside a `do concurrent` kernel alike.

| `[ocean.vmix] buoyancy_coeffs` | Meaning |
|---|---|
| `"constant"` (**default**) | The scalar `[ocean.ic] alpha_T`/`beta_S`, whatever the active EOS. Exact under `eos="linear"`; historical behaviour ⇒ bit-identical. |
| `"eos"` | `eos_buoyancy_coeffs` from the active EOS, evaluated per column for the KPP `B_0` and per interface for the double-diffusion density ratio. |

Under `eos="linear"` the two settings are **byte-identical** — that
branch returns the handle members themselves rather than round-tripping
through `−ρ²·dSV/dX` — so the knob only bites under a nonlinear EOS.

Which pressure each consumer evaluates at:

- **KPP `B_0`** — the top of the column: `ms%p_top` under
  `[ocean.psurf] in_eos` (the ice/atmospheric load), else `eos%p_ref`
  (the pressure `ms%rho_layer` is already referenced to, so α stays
  consistent with the density field the rest of the closure differences).
  A surface flux has no depth of its own.
- **Double diffusion** — the true in-situ hydrostatic pressure at each
  interface, seeded from `ms%p_top` and accumulated `g·ρ₀·h` downward,
  the same stack EPBL builds. `p_ref` deliberately does not enter: an
  interior interface has a real depth, and adding a potential-density
  reference on top would double-count it.

These are the only two consumers the knob touches, because they were the
only two using the constants. EPBL, kappa-shear, tidal mixing, the
isopycnal slopes and Redi already went through `eos_specvol_derivs`;
PP81's N², the convective trigger, the wave speed and MLE difference
`ms%rho_layer` itself. The ice-shelf melt law's
`ocean_cavity_const_t%alpha_T`/`beta_S` are a separate, deliberately
independent pair — the ISOMIP+ calibration constants, and **fractional**
(1/°C, 1/PSU), not dimensional.

`validate_config` **warns** — it does not refuse — on cavity melt ×
nonlinear EOS × `"constant"`: ISOMIP+ prescribes the linear EOS, so the
shipped cavity cases are unaffected. Locked by
`tests/test_ocean_eos_buoyancy.F90`.

> **Known gap, not introduced by this knob.** KPP builds
> `B_0 = g·(α·q_T − β·q_S)` with a DIMENSIONAL α, i.e. without the
> `1/ρ₀` that converts a density sensitivity into a buoyancy one. EPBL's
> twin of the same quantity has it (`b0 = g·ρ₀·(dSV/dT·q_T + …)`, and
> `dSV/dT = α/ρ₀²`), so the two schemes disagree by a factor ρ₀ for the
> same physical flux. `buoyancy_coeffs` changes only WHERE α comes from,
> in the same units; correcting the normalisation moves every KPP answer
> and is a separate change.

> **The `[tracer]` spellings are RETIRED.** `[tracer] alpha_T`,
> `beta_S`, `T_ref` and `S_ref` only ever reached
> `tracer_t%eos_coeff`/`eos_ref`, which no ocean kernel reads — setting
> them was silent. Moving any of them off its historical default is now
> a **fail-loud `validate_config` error** naming the `[ocean.ic]`
> replacement. Delete the key; it never did anything.

The shipped defaults are deliberately small (they suppress baroclinic
feedback from PPM round-off in tests that don't care about realistic
density gradients); density-driven cases must set `alpha_T`/`beta_S`
explicitly. Setting `α_T = β_S = 0` decouples the tracers from the
dynamics entirely — though the adiabatic reduced-gravity setup used by
the MOM6-reference double gyre gets there instead via
`[ocean.thermo] enable_thermodynamics = false` plus the gprime PGF,
which never calls the EOS at all.

> **`[ocean.ic] rho_0` (default `1035.0` kg/m³) is the single ρ₀ of
> record.** It is the linear-EOS reference density AND the Boussinesq divisor
> the pressure gradient uses (`du/dt = −(1/ρ₀)∂p/∂x`), plus the FV-MOM6
> anomaly baseline — `configure_ocean_pgf` copies `eos%rho0` into both PGF
> reference densities, so a run cannot end up with the EOS on one ρ₀ and the
> PGF on another. The same scalar reaches EPBL, kappa-shear, tidal mixing,
> wave speed, the `η_ib` surface-pressure seam, GM / MEKE / Redi / MLE and the
> isopycnal slopes, and — via `configure_ocean_reference_density`, the
> fan-out step that closes this list — the **surface heat/salt flux**
> (`dt/(ρ₀·cp)` and `dt/ρ₀` on every surface tracer source, sea-ice coupling
> included), the **surface wind stress** (`τ/(ρ₀·h_top)`, plain and
> DIRECT_STRESS), **KPP-vmix** (N², `u* = √(|τ|/ρ₀)`, the kinematic fluxes
> behind `B_0`, the PP81 and convective-adjustment N²) and the **geothermal**
> bed source (`dt·Q_geo/(ρ₀·cp)`). The implicit vertical-friction solve takes
> it as an argument from the wind-stress slot; omitting it with the implicit
> stress fold active now fails loud instead of falling back to a literal.
> Default `rho_0 = 1035` ⇒ every one of those is bit-identical to the old
> hard-coded value; a run that sets `rho_0 /= 1035` is answer-changing by
> `1035/ρ₀` on each of them, which is the bug being fixed, not a regression.
>
> Note `[nonhydrostatic] rho_0` is a DIFFERENT, dead knob (nothing reads
> it). Still NOT unified, deliberately: the `RHO_WATER` constant behind the
> console mass/heat/salt diagnostics and the OBC `mass_out` accounting,
> `[ocean.ice] rho_ocean` (the EVP ice-ocean drag reference), and the
> `ICE_RHO_*` constants. Those are separate physical constants with their own
> call sites, not copies of ρ₀.

#### Freezing point (liquidus) — `[ocean.eos] tfreeze_set`

`eos_freezing_point(eos, S, p)` evaluates the LINEAR liquidus

```
T_f = λ1 × S + λ2 + λ3 × p          (S in PSU, p in Pa, T_f in °C)
```

for **every** EOS variant — MOM6 keeps `TFREEZE_FORM = "LINEAR"` as its
default under any density branch, so this is parity, not a shortcut. The
three coefficients live on the EOS handle and are chosen as a **named
set**:

| `tfreeze_set` | λ1 (°C/PSU) | λ2 (°C) | λ3 (°C/Pa) | `T_f(34.5, 0)` | Source |
|---|---|---|---|---|---|
| `"seaice"` (**default**) | `-0.054` | `0` | `-7.53e-8` | −1.863 °C | SIS2/MOM6 sea-ice `T_Freeze` |
| `"isomip"` | `-0.0573` | `0.0832` | `-7.53e-8` | −1.89365 °C | ISOMIP+ — Asay-Davis et al. (2016) *GMD* **9**, 2471–2497, Table 4 p. 2483; consumed in their eq. (25) p. 2485 |

**Why it is selectable.** At S = 34.5 the two sets are **~0.031 °C**
apart — a few percent of a typical Antarctic thermal driving, and enough
to flip the **sign** of an ice-shelf basal melt rate over a 0.03 °C band
of ocean temperature. A sea-ice run wants the SIS2 number its column
model was ported and tested against; an ISOMIP+ cavity run is required by
its protocol to use the other. The difference is exactly
`(λ1ⁱˢᵒ − λ1ˢᵉᵃ)·S + λ2ⁱˢᵒ = −0.0033·S + 0.0832`, independent of `p`
(both sets share λ3).

Named sets only, on purpose: λ1/λ2/λ3 are a fitted triple, so there is no
free-form coefficient knob to mix λ1 from one paper with λ2 from another.
A **nonlinear** liquidus (MOM6 `MILLERO_78`, a TEOS-10
`t_freezing(SA, p)` polynomial) is a different functional *form* and would
arrive as its own selector at the documented seam in `eos_freezing_point`,
not as another member of this list.

An unrecognised value is a **fail-loud `validate_config` error**, not a
silent fallback — a mistyped liquidus has no run-time symptom. Default
`"seaice"` ⇒ bit-identical; the shipped consumers (frazil, frazil uptake,
basal flux) all call at `p = 0`, where the coefficients-on-the-handle
expression reproduces the previous one bit for bit. Locked by
`tests/test_ocean_freezing_point.F90`.

### Physics closures

The full per-closure detail — knobs, formulae, MOM6 parity notes,
per-path test names, and which closure is active in which regime — lives in
[`docs/CLOSURE_MATRIX.md`](CLOSURE_MATRIX.md), drift-checked by
`tools/check_closure_matrix.py`. In brief:

- **Vertical mixing** — PP81 interior + KPP boundary overlay (default
  on), EPBL (`[ocean.epbl]`, mutually exclusive with KPP; `rivermix_depth` adds
  the PE of mixing runoff over that depth to its surface energy, Reichl & Hallberg 2018),
  kappa-shear (JHL08, `[ocean.kappa_shear]`), tidal mixing
  (`[ocean.tidal_mixing]`), convective adjustment (`[ocean.conv]`),
  double diffusion (`[ocean.ddiff]`), and two mutually exclusive
  background schemes (`[ocean.vmix] bkgnd_profile` Bryan-Lewis **xor**
  `bkgnd_henyey`). Every closure contributes into `kv`/`kt`, with
  `vmix_assemble` the single floors/ceilings/smoothing gate; `ks` is
  derived from `kt` by `vmix_split_kd_heat_salt` and equals it unless
  double diffusion is on.
- **Lateral closures** — Leith, Smagorinsky KH+AH, Leith-biharmonic,
  constant floors + per-cell CFL clamps, resolution-scaled viscosity,
  anisotropic + live velocity-scale (`[ocean.hvisc]`), MEKE
  backscatter (`[ocean.meke]`), GM (`[ocean.gm]`), Redi
  (`[ocean.redi]`), Fox-Kemper MLE (`[ocean.foxkemper]`), and the
  along-coordinate tracer Laplacian (`[ocean.hdiff] kappa_h`). The
  dispatcher is fail-loud; a biharmonic backstop with a NON-ZERO
  dissipation coefficient is mandatory under backscatter.
- **Bottom drag** (`[ocean.bdrag]`) — linear (Rayleigh) or quadratic
  (log-layer, default), each with an HBBL-distributed mode.
- **Implicit stress/drag fold** (`[ocean.vdiff]`) — folds wind stress
  and bottom drag into the backward-Euler vertical-friction solve,
  killing thin-layer CFL blow-up.
- **Surface forcing** — wind stress (2D `tau_x`/`tau_y`, with the MOM6
  `DIRECT_STRESS` distribution option), heat/salt flux and the
  MOM6-shaped component set (`[ocean.forcing] enable_components`), its
  virtual fresh-water salt flux (`freshwater = "virtual"`, `-S_surf*(P-E+runoff)`) or its real-mass form (`freshwater = "mass"`: `dh = (P-E+runoff)·dt/ρ₀` into / out of the first live layer, evaporation passed down the column at `fw_evap_cfl_limit`, Griffies et al. 2001; Campin et al. 2008; with the CICE-port sea ice the ice's water enters as `seaice_melt` and its weight loads `p_surf` via `[ocean.psurf] ice_load` (the cold start lowered by the displaced water, `ice_load_balance_ic`; the atmosphere's sea-level pressure joins only with `atm_load`), Adcroft et al. 2019),
  shortwave penetration (`[ocean.thermo] sw_pen_frac`), surface
  buoyancy restoring (`[ocean.restore]`), atmospheric pressure loading
  (`[ocean.psurf]`), geothermal bottom heat
  (`[ocean.geothermal]`), and time-varying NetCDF forcing
  (`[ocean.dataovr]`, off the shared `rdb_ocean_data_input` reader; wind stress, heat, salt, `evap`, `lprec`, and the runoff mass fluxes `lrunoff`/`frunoff`, kg m-2 s-1 on wet cells of the model grid, with `frunoff` also charging its latent heat `q_fus_rof = -L_f*frunoff`; `tools/om_runoff_to_model.f90` builds such a file from a lon-lat product: conservative remap, land values moved to the nearest wet coastal cell, total preserved; Tsujino et al. 2018).
- **Tides** — equilibrium body forcing + scalar SAL
  (`[ocean.tides]`), the boundary-tide nodal correction, and
  barotropic linear wave drag (`[ocean.bt] wave_drag`).
- **Porous barriers** (`[ocean.porous]`, Adcroft 2013) — subgrid
  sill/strait blocking that narrows the continuity and barotropic face
  widths.
- **Static ice-shelf cavity geometry + load** (`[ocean.cavity_dyn]`,
  default off ⇒ bit-identical) — a prescribed, time-constant ice draft
  `z_draft(i,j)` (m, positive down) absorbed into the barotropic DATUM,
  `bt_H_ref = b − z_draft`, so `bt_eta` is the deviation from the loaded
  equilibrium (zero at rest under the shelf) and every consumer of the
  water column `D = bt_H_ref + bt_eta` needs no cavity branch — Losch
  (2008) §2.1's convention. Analytic `flat` / `linear` drafts with a
  calving front; a column with less than `h_min_cavity` of water under
  the ice is LAND through the ordinary wet-mask seed, never a thin film.
  The isostatic load `p_ice_ref = (ρ_ref·g)·z_draft` is assembled into
  `multilayer_state_t%p_top = p_ice_ref + sf%p_surf` and consumed by the
  FV-MOM6 `pa(nz+1)` top boundary condition (`[ocean.pgf]
  p_top_in_bc`, REQUIRED for a draft that varies) and the in-situ EOS
  (`[ocean.psurf] in_eos` — ported consumers: the FV-Wright Picard
  column sweep and the EPBL column stack, the latter seeding both its
  in-situ EOS argument and its PE weight at `p_top`; the remaining
  in-situ builders are still refused fail-loud); it is never added to
  `sf%p_surf`, so the
  `eta_forcing` seam carries the load ANOMALY only and the datum carries
  the rest exactly once.  `fv_mom6` + sigma / z_fixed only; runs decomposed,
  bit-identical to one rank (refused on more than one rank: a nested, inflow or
  discharge `[ocean.bc]` edge).
- **Ice-shelf basal melt** (`[ocean.cavity_melt]`, default off ⇒
  bit-identical) — the Holland & Jenkins (1999) three-equation
  interface on every ice-covered column, once per thermo step,
  delivered as the two OWNED surface-flux components `heat_cavity`
  (= −`q_ocean`, so warm water COOLS) and `salt_cavity`
  (= −`m_mass·(S_far − s_ice)`). `freshwater` picks what that salt
  component MEANS: `"virtual"` (default, bit-identical) is the whole
  meltwater representation and adds no mass; `"mass"` adds the real
  Boussinesq volume `dh = m·dt/ρ₀` to the top layer, keeps
  `salt_cavity` in `Q_salt` purely as the KPP/EPBL `B_0` buoyancy
  forcing, and removes it again from salinity in the same stage.
  `volume_compensation="uniform_open_ocean"` removes the melt volume
  again over the uncovered wet cells for a closed domain. Far field
  sampled over
  `far_field_depth` METRES below the ice base, not "layer nz". The
  liquidus is evaluated at `ms%p_top`, the assembled
  `p_ice_ref + sf%p_surf` above — the melt kernel is that field's
  THIRD consumer, after the FV-MOM6 top BC and the in-situ EOS.
  Requires `[ocean.cavity_dyn]`, `tfreeze_set="isomip"` (`pot_prac`
  only) and the surface-flux component set. Under
  `ts_convention="cons_abs"` the solve runs in θ/SP on its own linear
  ISOMIP+ liquidus and returns `T_b`/`S_b` as CT/SA. It never reads
  `tfreeze_set`, `tfreeze_form` or `tfreeze_sat_frac`; those matter only
  to frazil and sea ice, when they run. That linear fit departs from
  TEOS-10 by −3, +2, +28 and +97 mK at 0, 300, 1000 and 2000 dbar (SP
  34.5; positive = too warm, so melt is biased low). At depth, water
  above the true freezing point by less than the error refreezes instead
  of melting. KPP/EPBL still do not see the shelf
  `u*` — they see `stress_mag`, which the cover mask below drives to
  exactly zero under a shelf; the ice-base MOMENTUM sink is the
  separate `[ocean.tdrag]`. See
  [`CAPABILITIES_AND_LIMITATIONS.md`](CAPABILITIES_AND_LIMITATIONS.md).
- **Ice-cover mask on the atmospheric forcing** (follows
  `[ocean.cavity_dyn] enable`; no knob of its own, cavity off ⇒
  byte-identical) — under `cover_frac = 1` there is no atmosphere, so
  wind stress, the surface heat/salt bands, the uniform scalar
  `q_heat`/`q_salt`, shortwave penetration and surface restoring are
  all multiplied by `1 − cover_frac`, while the cavity's own
  `heat_cavity`/`salt_cavity` are not. The wind pair is masked at its
  SOURCE, at configure and again after every file, bulk-formula or C API
  update (so the implicit vdiff stress fold, the
  top-drag path and the MLE front sampler — all of which read `tau`
  raw — are covered too) with `stress_mag` refreshed in the same call
  ⇒ KPP/EPBL `u*` is exactly zero under cover. The FACE rule is the
  same OR rule `[ocean.tdrag]` uses: a face is closed when EITHER
  abutting cell is covered, `1 − max(cover(i−1,j), cover(i,j))`, so the
  calving-front face takes the drag and no wind. The heat/salt bands
  are masked in `ocean_surface_flux_assemble` — not at apply time — so
  that the `Q_heat`/`Q_salt` the boundary-layer schemes read for `B_0`
  are the masked values. Cover is binary (no partial calving-front
  cells).
- **Runoff under an ice shelf** (`[ocean.forcing] runoff_under_shelf`,
  default `"conserve"`; no effect without a cavity) — `lrunoff` and
  `frunoff` on a covered cell are not masked: `salt_fw = −S·(lrunoff +
  frunoff)` there, with `S` the salinity of the first live layer under
  the ice. This is a virtual salt flux: the runoff adds no volume, also
  when the melt does (`[ocean.cavity_melt] freshwater = "mass"`). It
  enters at the temperature of its layer; no heat content of its own is
  read or booked. `"conserve"` also applies the cooling from melting the
  frozen part, `q_fus_rof = −L_f·frunoff`, so heat and salt close.
  `"mom6"` leaves that term out on covered cells: MOM6 passes the runoff
  through its ice shelf but scales the latent heat, which holds
  `−L_f·frunoff`, by the open fraction. The console heat budget closes
  in this mode too: the dropped heat is never booked. Ice-shelf basal
  melt that a runoff product already contains (Antarctic freshwater
  files often do) must be taken out of the file when
  `[ocean.cavity_melt]` is on, or it is counted twice; with it off,
  leave it in: the file is then its only source.
- **Ice-shelf top drag** (`[ocean.tdrag]`, default off ⇒
  bit-identical) — a quadratic (ISOMIP+ `C_d = 2.5e-3`) or linear
  (`form="linear"`, rate `r`) momentum sink at `k = nz` on ice-covered
  faces: the mirror of `[ocean.bdrag]` about the middle of the
  column. `htbl > 0` distributes the stress over the top boundary
  layer exactly as `hbbl` does at the bed. Two implicit forms, and
  they differ: `implicit = true` makes the drag KERNEL
  backward-Euler (`u/(1 + dt·λ)`), unconditionally stable on the thin
  top layers a sigma coordinate leaves near a grounding line and
  compatible with `htbl`; `[ocean.vdiff] implicit_top_drag` instead
  folds `dt·λ_top` into the vertical-friction tridiagonal's `k = nz`
  DIAGONAL (layer-`nz` only), where it also scales the wind-stress RHS
  by `1 − cover_face` — belt and braces now that the cover mask zeroes
  `tau` there anyway, and kept so the fold stays correct standalone.
  Mutually exclusive — both damp the top layer.
  A face is under ice if **either** abutting cell is
  (`cover_u = max(cover(i−1,j), cover(i,j))`), so the calving-front
  face feels the drag — the conservative choice, documented in
  `rdb_ocean_top_drag`, and the SAME rule the wind mask uses.
  Requires `[ocean.cavity_dyn] enable`. With
  `[ocean.cavity_melt]` on there is **one** ice-base drag
  coefficient: the melt `u*` takes `[ocean.tdrag] cd`, and a
  disagreeing `cdrag_top` is refused at configure. The tendency
  reaches the barotropic mode through `F_slow`, like the bottom
  drag's. The slot publishes `stress_top` (cell-centred `|τ_top|`,
  N/m²), which the RK2 stage drivers copy inline into
  `surface_stress%stress_shelf` in the SAME stage — the under-ice
  friction velocity KPP and EPBL now read, as
  `u_* = √((stress_mag + stress_shelf)/ρ₀)`. The two terms have
  disjoint support (the cover mask drives `stress_mag` to exactly
  zero under ice; `stress_top` is multiplied by `cover_frac`), so
  the sum is the total upper-boundary momentum flux, not a double
  count. With `[ocean.cavity_melt]` on but this group OFF,
  `stress_shelf` is filled instead from the melt slot's own `u_*`
  as `ρ₀·u_*²` (the same `C_d`), at thermo cadence — that fallback
  lags the boundary-layer schemes by one outer step.  Without a
  cavity `stress_shelf` is the zero array, so every existing
  configuration is bit-identical.
- **Interior land masking** (static free-slip walls via metric-zeroing)
  and **dynamic wet/dry** (`[ocean.wetdry]`; sigma only, either split scheme,
  optional `heat_full_depth` ramp on the surface heat of thin columns,
  positive-definite outflow limiter; decomposed on wall, periodic, Flather and
  tidal edges, see `docs/CAPABILITIES_AND_LIMITATIONS.md`).
- **Sea ice** (`[ocean.ice]`, default off) — SIS2 port: Winton column
  thermodynamics, multi-category ITD, category transport, C-grid EVP
  dynamics, snowfall, Archimedes snow-ice flooding. Runs on any rank count
  on wall/periodic edges or a tripolar north fold (the SIS2 EVP and the CICE
  C-grid EVP `dyn_scheme = "cice_c"`); the CICE-port
  scheme `scheme = "cice"` runs on any rank count on wall/periodic edges
  and under the fold.
- **Biogeochemistry (WOMBAT-lite)** (`[ocean.wombatlite]`, default off ⇒
  bit-identical) — the WOMBAT-lite ecosystem of Buchanan et al. (2025),
  adapted from the ACCESS-NRI GFDL-generic-tracers code with ACCESS-OM3 as the
  parity reference: 13 tracers (nitrate, phytoplankton C/Fe/chlorophyll,
  zooplankton C/Fe, detritus C/Fe, CaCO3, O2, DIC, alkalinity, dissolved iron),
  a three-band light model, mocsy carbonate chemistry, a pool-by-pool
  semi-implicit NPZD step once per thermo interval, particle sinking into a
  sediment with burial, air-sea CO2/O2 exchange, runoff loads, virtual fluxes,
  an atmospheric CO2 series and dust iron. The equations, parameters, the
  differences from OM3 and the limits are in the manual chapter
  [`rdb_docs/source/biogeochemistry.rst`](../rdb_docs/source/biogeochemistry.rst);
  the input group is under [`[ocean.wombatlite]`](#oceanwombatlite) below and the
  run recipe in [`docs/howto/run_wombatlite.md`](howto/run_wombatlite.md).

Most new-physics knobs default off ⇒ bit-identical; KPP and the ALE remap
are the on-by-default exceptions. Each path is guarded by an analytical
test.

### Windowed tracer advection + the face-reconstruction ladder

`[ocean.vmix] dt_tracer_advect_ratio > 1` decouples the horizontal
tracer drain from the per-step dynamics (MOM6 `DT_TRACER_ADVECT`); the
drain runs a CW-PPM flux-form advection over the accumulated mass flux.
Multi-rank (halo-exchanged drain fields, global pass count; the tripolar
north fold goes through the px-aware fold dispatch).  Works under both `split_scheme` values: the window accumulates
0.5 x transport per `ssp_rk2` stage, or 1.0 x the corrector transport under
`pred_corr` (whose predictor accumulates nothing).  A periodic checkpoint that
falls inside a window waits for the step that closes it, so restarts are
window-aligned and `restart_interval` never changes the answer (draining a
partial window early would); only the end-of-run write flushes an open
window.  Cadence:
windows close on outer steps `ratio, 2*ratio, ...` counted from the start (or
restart), every window exactly `ratio` steps; the pre-step thermo kernels
(`dt_therm_ratio`) lead each interval, and the ALE remap fires at the END of
the interval (steps `dt_therm_ratio, 2*dt_therm_ratio, ...`) right after the
drain that closes the last window.  Without windowed advection the remap stays
on the thermo step (unchanged).

`[ocean.vmix] diabatic_first` (default `true`, unchanged behaviour)
orders the interval at `dt_therm_ratio > 1`; `false` is ACCESS-OM3
(`DIABATIC_FIRST = False`): the thermo work and the ALE remap close the
interval (steps `N, 2N, ...`) while the GM coefficient chain keeps leading it.
Lateral tracer diffusion (hdiff + Redi, full tracer dt) runs at the interval end, after the drain. Per-item placement table: `docs/howto/tracer_advect_cadence.md`.

`[ocean.vmix] tracer_recon` selects the FACE-VALUE reconstruction used
by that drain — the mass-flux split, the per-layer conservation shell and
the downstream clamp are unchanged, only the upwind face value swaps:

Multi-rank: the rung ladder degrades only toward a PHYSICAL wall (a periodic
axis or an inter-rank seam reads the full stencil), so every decomposition
picks the same rung at the same face; `drain_ratio_weno5/7/9` in
`test_ocean_decomp_bitid_mpi` gate it bitwise.

| `tracer_recon` | scheme | nghost | full-period L1 order | notes |
|---|---|---|---|---|
| `ppm` (default) | Colella-Woodward 1984 parabola | 2 | 2 | bit-identical to the pre-existing path |
| `weno5` | Jiang-Shu 1996 + Borges 2008 Z-weights, 3 quadratics | 3 | 3 | the recommended rung |
| `weno7` | Balsara-Shu 2000, 4 cubics, Z-weights | 4 | 4 | best front L1 |
| `weno9` | Balsara-Shu 2000, 5 quartics (simplified 3-term β), Z-weights | 5 | ~6 | documented-expensive |
| `pqm` | — | — | — | **not implemented, fail-loud** |

All rungs use the **CFL-swept-average** form (the face value integrates
the upwind reconstruction over the swept region, Godunov-style) — this is
single-stage stable, unlike the classical point-value WENO which is
weakly unstable in this integrator and needs a multi-stage RK. Z-weights
(Borges et al. 2008) are used throughout: better than Jiang-Shu weights
at coarse resolution, never worse.

**Boundary order-reduction ladder.** As a face approaches a wall / open
boundary and the wide stencil no longer fits, the rung degrades per face
`weno9 → weno7 → weno5 → plm → donor` (a stencil may reach at most one
ghost row, since deeper ghosts are zero-gradient copies that carry no
information). Guaranteed in-bounds and conservative; tested in
`test_ocean_tracer_weno`.

**Per-scheme `nghost` is fail-loud at configure** (weno5→3, weno7→4,
weno9→5): if `[grid] nghost` is smaller, `validate_config` aborts
naming both numbers. The default `nghost = 3` already satisfies
`ppm`/`weno5`; only `weno7`/`weno9` need an explicit extra column.

**GPU cost (V100, sm_70, the single WENO9-inclusive kernel).** 180
registers, **no spills** (16 KB stack frame, 0 spill stores/loads) ⇒ ~17%
theoretical occupancy — register-bound but not spilling (contrast the
255-register kappa-shear kernel). Cost rises with the rung's stencil
width; `weno5` is the accuracy-per-cost sweet spot. Default `ppm`
compiles the same kernel but never dispatches into it (bit-identical).

**Known-behaviour note — PPM overshoot.** The default PPM path is NOT
strictly monotone at sharp fronts: at a square-wave corner it overshoots
by ~1.8e-2 (≈3% of the jump), because the Colella-Woodward eq. 1.10
limiter without van-Leer-limited edge interpolation does not bound face
values by neighbour means. This is pre-existing, intended behaviour — the
downstream conservative tracer clamp is the safety net. The WENO rungs
overshoot two orders less and rely on the same clamp; no new limiter was
added.

> A separate `[tracer] tracer_recon` key survives from the coastal
> era. Its `weno*` rungs are rejected fail-loud on `sim_type='ocean'`, so
> on this tree that key is effectively pinned to `ppm`. Use the
> `[ocean.vmix]` knob above.

## 6. Validation Test Suite

Tests use the `test-drive` framework. PASS/FAIL against analytical
solutions or regression baselines. The entry count moves with the build
(compiler, NetCDF) and with the opt-in multi-rank MPI legs, so read it
with `ctest -N -R rdb`, never from memory — the `ocean` / `core` subsets
with `ctest -N -L ocean` / `-L core`, the MPI legs (registered only
under `-DRDB_ENABLE_MPI_TESTS=ON`) with `ctest -N -L mpi`. Regime labels
are mandatory per row in `tests/CMakeLists.txt` and enforced by the
`test-regime-labels` pre-commit hook.

| Test | What it tests | Notes |
|---|---|---|
| `test_ocean_analytical` | Exact-solution gates | vdiff vs erfc, gravity-wave phase speed, geostrophic-adjustment balance. |
| `test_ocean_validation` | Integrated invariants | Cooling-column heat budget, Ekman sign, conservation under no forcing. |
| `test_ocean_conservation_salt_heat` | Closed salt/heat budgets | Also the canonical `mem:separate` GPU device-mapping template. |
| `test_ocean_land_mask` | Interior land block stays exactly at rest | The land-mask trap. |
| `test_ocean_remap` / `test_ocean_remap_e2e` | ALE remap conservation | Drift ≤ 1e-15 over 10 remaps. |
| `test_vcoord_zstar_full` | z*-full column construction + layer protection | Surface anchoring, vanishing-layer floor. |
| `test_ocean_baroclinic_longrun` | Multi-day stability of the split-RK2 core | Bounded CFL, no drift. |
| `test_ocean_wetdry` / `test_ocean_wetdry_driver` | Dynamic wet/dry | Thacker moving shoreline; tracer conservation through a dry→wet→dry cycle. |
| `test_ocean_restart` | Restart round-trip | Bit-exact, including the wet/dry hysteresis registry. |
| `test_ocean_kpp` / `test_ocean_epbl` / `test_ocean_kappa_shear` | Boundary-layer + interior closures | Per-closure analytic anchors. |
| `test_ocean_tripolar` / `test_ocean_fold` / `test_ocean_bipolar` | Curvilinear grids + north fold | Vector sign flips, seam antisymmetry. |
| `test_halo_ocean_mpi` / `test_ocean_dyn_mpi` | C-grid halo exchange across ranks | MPI integration (`tests/mpi/`). |

Plus the per-closure, per-kernel and per-knob unit suites — PGF variants,
hvisc variants, vmix assembly, EOS, diag manager, sea ice, tides,
budgets, config schema, decomposition.

Canonical benchmark configs live under
[`validation_examples/ocean/`](../validation_examples/ocean):
`seamount/`, `geostrophic_adjustment/`, `eady/`, `balanced_vortex/`, `eddy_test/`,
`double_gyre/`, `acc_channel/`, `neverworld2/`, `baroclinic_channel/`,
`island_at_rest/`, `flow_past_island/`, `double_drake/`, `sea_ice/`,
`tides/`, `sponge_demo/`, `ideal_age/`, `epbl_mld/`, `ice_shelf_cavity/`,
`isomip_plus/`, and others. Each
carries a README with expected behaviour, analytical scales (where
applicable), and diagnostic interpretation of failure modes.

## 7. Runtime Configuration

All runtime parameters come from one TOML input file. Each table is
optional — a missing table, or a missing key, falls back to its default.

### Input file format

A run is configured by one TOML file: `./rdb case.toml`. The file name must end in
`.toml`; any other name is refused (a Fortran-namelist file gets a message saying
that namelist input is no longer read). Every shipped input is under
`validation_examples/`.

**Tables.** Each parameter group is one table. A group whose name starts with
`ocean_` nests under `[ocean]`; every other group is a top-level table. The
group names, and their knobs and defaults, are listed in
[`docs/generated_nml_knobs.md`](generated_nml_knobs.md) under their table names.

| Group | Table |
|---|---|
| `ocean_bt` | `[ocean.bt]` |
| `ocean_ice_thermo` | `[ocean.ice_thermo]` |
| `grid`, `time`, `vcoord`, `output`, ... | `[grid]`, `[time]`, `[vcoord]`, `[output]`, ... |

```toml
[time]
t_end = 10.0              # in `time_unit`
time_unit = "day"

[ocean.bt]
split_scheme = "pred_corr"
auto_n_inner = true

[ocean.ic]
layer_rho_init = [1036.0, 1035.0]
```

**Values.**

- Key and table names are exact-case; a misspelling is refused and the nearest
  registered name is suggested.
- Reals accept a float or an integer (`nu_h = 10000`); `inf` and `nan` are
  accepted only for a key that has no range. Underscores (`1_000.5`) are allowed.
  An integer key takes an integer: `nx = 24.0` is refused.
- Booleans are `true` / `false`; strings and enum values are quoted (single or
  double); an enum value is matched case-insensitively and stored in its
  registered spelling.
- Real-array keys take an array (`[1036.0, 1035.0]`); a lone number fills element
  1 and leaves the others at their defaults.
- A table, or a key within it, may appear only once. Dotted keys and inline tables
  are accepted and mean what the `[table]` form means.

**Refused.** Unknown tables and keys, a value of the wrong type, a value outside
a key's range or allowed set, a string longer than its target, a control
character in a string, hexadecimal/octal/binary integers, dates and times, and
nested or empty arrays. `rdb --validate-only case.toml` runs every such check
and every `validate_config` rule without stepping the model.

**Errors** name the file and line (`case.toml:12: key 'bebt' in [ocean.bt] ...`)
and are reported together, not one per run. A TOML syntax error is reported as
such and stops further checking of that file. A missing or unreadable input file is an
error everywhere (the `rdb` driver, `read_config`, `bench_ocean`, `rdb_cfg_dump`):
the refusal names the path and the file is never replaced by defaults. An empty
file name is refused too. An empty TOML *document* is valid and means "all
defaults" (`read_config_from_toml_string("")`, the Python `Config()` path).

The model's input used to be Fortran namelists; that reader has been removed.

The tables below cover the **core** groups. The ~46 `[ocean.*]`
tables (one per physics concern — `coriolis`, `pgf`, `bt`,
`bdrag`, `hvisc`, `hdiff`, `vmix`, `vdiff`, `thermo`, `continuity`,
`topo`, `grid`, `ic`, `diag`, `bc`, `sponge`, `tides`, `epbl`,
`kappa_shear`, `meke`, `gm`, `redi`, `foxkemper`, `porous`, `wetdry`,
`ice`, …) are catalogued with defaults, units and descriptions in the
auto-generated
[`docs/generated_nml_knobs.md`](generated_nml_knobs.md), which is
regenerated from the live schema and is the authority for them.

### `[sim]`

| Parameter | Default | Description |
|---|---|---|
| `sim_type` | `"ocean"` | Simulation regime — `"ocean"` is the only value this build ships |

### `[grid]`

| Parameter | Default | Description |
|---|---|---|
| `nx`, `ny` | 200, 1 | Physical cells in x/y |
| `dx`, `dy` | 1.0, 1.0 | Cell size (m). **Derived** from `[ocean.grid]` when `axis_units = "degrees"` — do not pin them in that case. |
| `nghost` | 3 | Ghost cells per side (3 is the PPM-seam + wide-halo BT minimum) |

### `[time]`

| Parameter | Default | Description |
|---|---|---|
| `t_end` | 1.0 | Simulation end time (in `time_unit`) |
| `cfl` | 0.45 | CFL number for the adaptive timestep |
| `dt_max` | 1e10 | Maximum timestep (s) |
| `dt_fixed` | 0.0 | Fixed timestep. **Required `> 0`** — there is no adaptive-CFL helper on the ocean path. |
| `cfl_interval` | 1 | Recompute CFL every N steps |
| `time_unit` | `"s"` | Unit for the long-time fields: `s` / `min` / `hr` / `day` / `year` |

### `[physics]`

| Parameter | Default | Description |
|---|---|---|
| `manning_n` | 0.0 | Manning roughness coefficient |
| `wind_stress_x` | 0.0 | Wind stress x-component (Pa) |
| `wind_stress_y` | 0.0 | Wind stress y-component (Pa) |
| `coriolis_f` | 0.0 | Coriolis parameter f (1/s) |

### `[output]`

| Parameter | Default | Description |
|---|---|---|
| `output_to_file` | `false` | Enable file output |
| `output_dir` | `"./output"` | Output directory |
| `restart_interval` | 0.0 | Restart file interval (s; 0 = none) |
| `compress_output` | `false` | Enable deflate compression |
| `compress_level` | 1 | Deflate level (1–9) |
| `use_io_server` | `false` | One output file per run instead of one per rank: the last rank of every node leaves the solver and writes `<filename>.nc` and `restart.nc`. Start one rank more per node than `px*py` needs |
| `io_buffer_mb` | 1024 | With `use_io_server`: most host memory one compute rank keeps in output on its way to the server (MiB); the solver waits when it is full |
| `bathymetry_file` | `""` | NetCDF bathymetry file (empty = formula / flat) |
| `restart_file` | `""` | Warm start from restart file. The resumed run writes its diagnostics to new files, `<filename>_from_step<step>_rank_NNNNNN.nc` (no `_rank_NNNNNN` with `use_io_server`); mean, max and min windows restart empty |

Snapshot output itself is driven by the diagnostics manager
(`[ocean.diag]`: `enabled`, `filename`, `dt_out`, `default_cadence`
(`"dt_out"` or calendar `"monthly"`), the `diags` selection knob
(`name[:off][:<int>s/m/h/d or :monthly][:op]`), per-diag output vcoord remap, `output_precision`).
Per-rank files merge offline via `tools/merge_output.py`. With `use_io_server`
there is nothing to merge, and `restart.nc` resumes on any decomposition.

**One field, several outputs.** A field may appear more than once in `diags`,
with a different cadence, time operator or output grid, when each repeat has
its own output name, `:as=<name>`:

```toml
diags = "vmo:density:mean  vmo:z:mean:as=vmo_z  SST:1d  SST:30d:as=SST_month"
```

- The first entry of a field keeps the field name unless it has `as=`. Every
  later one needs `as=`. The output name is the name in the file (`vmo_z`,
  `time_vmo_z`, `z_vmo_z`), in the console, in the C API and in Python;
  units and long name stay the field's.
- Entries replace the default output of their field. `temperature:30d:as=t_m`
  writes only `t_m`; write `temperature temperature:30d:as=t_m` for both.
- `:off` drops a field altogether, so it is the field's only entry and takes no
  `as=`.
- An output name is a letter followed by letters, digits or underscores, at
  most 63 characters, and its case is kept. `x`, `y`, `time_...`, `z_...` and
  the names of other diagnostics are not allowed.
- Anything else is refused at setup, and by `rdb --validate-only`, with the entry
  and the fix.
- Each entry has its own fill, remap and buffers. A repeat costs what a second
  diagnostic does: for a mean, a fill at every step and an accumulator the size
  of the output.

**Sea-ice diagnostics, CICE names** (canonical set, default on when
`[ocean.ice] enable`; the thickness-tendency rates also need
`[ocean.thermo] enable_thermodynamics`): `aice` (area fraction), `hi`
(grid-mean ice thickness, m), `hs` (grid-mean snow thickness, m), `Tsfc`
(aggregate surface temperature, degC; open water at the seawater freezing
point), and the rates `congel`, `frazil`, `snoice`, `meltt`, `meltb`,
`meltl`, `dvidtt` in **cm day⁻¹** (CICE `mps_to_cmpdy`), time-averaged over
the output window. Under `scheme = "sis2"`, `meltl` is identically 0 (no
lateral melt scheme) and `dvidtt` is the thermodynamic volume tendency, not
`dvidtd`. Under `scheme = "cice"` the same names are the CICE-port step's
(per grid-cell area, CICE's units; `Tsfc` is the ice-area mean with the
freezing point only where there is no ice) and these are added: `melts`
(cm/day of snow), `dvidtd` (cm/day), `daidtt`, `daidtd` (%/day), `albsni`
(%, ice-area weighted snapshot: not a physical window-mean albedo), and the
cell-weighted fluxes `fswdn_ai`, `fswabs_ai`, `fswthru_ai`, `flwup_ai`,
`fsens_ai`, `flat_ai`, `fhocn_ai` (W m⁻², CICE signs), `fsalt_ai`
(kg m⁻² s⁻¹), `fresh_ai`, `evap_ai`, `evapi_ai`, `evaps_ai` (cm/day water
equivalent). Albedo: `1 - mean(fswabs_ai)/mean(fswdn_ai)`. `fresh_ai` includes
the rain that falls through the ice, which the hand-off removes from the
ocean's input under the prescribed atmosphere with `freshwater = "none"`.
`dvidtt = congel + frazil + snoice - meltt - meltb - meltl + evapi_ai*1000/rhoi`
to round-off. Definitions and signs in the docstring of
`rdb_ocean_diag_ice_cice`. The former default
`ice_conc`/`ice_thick` are opt-in aliases (name them in `diags`). Derived
`uvel`/`vvel` are the cell-centre drift velocities under the CICE names
(CICE's own `uvel`/`vvel` sit on the U/V points).

**Landfast-ice diagnostics** (`[ocean.ice_fast]`, `scheme = "cice"`; default
on when the part that computes them is). With `indicator`: `fast_ind` (0/1,
the cell met the speed rule on enough of the last days) and `fast_prod`
(cm day⁻¹, daily mean of congelation plus frazil growth where the daily-mean
concentration is below `polynya_aice_max`), both of the last complete day of
model time. With `enable`: `fast_taux`, `fast_tauy` (N m⁻², force per unit
cell area on the solid earth through the stopped cells, positive in the
direction the ice pushes; the reaction of the coast elsewhere is not in it; under
`berg_method = "force"` through the icebergs, and the next two are then absent),
`fast_hold` (0/1, stopped cells) and `fast_hi` (m, grid-mean ice thickness in
the stopped cells); with a map also `fast_map` (1, the landfast fraction read at
this time) and `fast_open` (1, open-water fraction in the stopped cells: where the
map says landfast and the model has little ice).

**Suspended frazil diagnostics** (canonical set, default on when
`[ocean.ice_frazil] enable`): `frazil_conc` (kg of crystals per kg of sea
water), `supercooling` (K, freezing point minus temperature at the pressure the
scheme uses, positive = supercooled), `frazil_inv` (kg m⁻², suspended ice of the
column) and `frazil_rise` (kg m⁻² s⁻¹, crystal mass surfacing into the ice model
over the last outer step). The CICE rate `frazil` is the ice that mass became.
With `buoyancy = true` (default) every density output is that of the water with
its crystals; `salinity` stays the tracer.

**Sea-surface temperature and salinity** (opt in through `diags`): `SST`
(degC) and `SSS` (psu) are 2-D: the temperature / salinity of the first live
layer at or below the column top (`rdb_vl_first_live` from `k_top`, the layer
surface fluxes land on), NaN on land and in a fully dry column. Under
`ts_convention = "cons_abs"` they are conservative temperature and absolute
salinity (`g kg-1`), with CF names to match, as for `temperature`/`salinity`. A daily surface field costs `1/nz` of the 3-D
`temperature`/`salinity` output, so long runs can write daily surface maps
with monthly 3-D means, e.g.
`diags = "SST  SSS  temperature:30d:mean  salinity:30d:mean"`.

**WOMBAT-lite diagnostics** (opt in through `diags`; the 13 tracers `no3 phy phyfe o2 zoo zoofe det detfe caco3 dic alk fe pchl`, mol kg-1, are registered by default, as `dt_out` means; naming one in `diags` sets its op, cadence or vertical coordinate, e.g. `no3:mean dic:z`, and `:off` drops it; naming one with the package off is refused at configure). The other 32 fields of OM3's WOMBAT-lite diag table are written under OM3's names and units, each only when named in `diags` and when the part of `[ocean.wombatlite]` that computes it is on; naming one whose part is off (or with the package off) is refused at configure. Units are OM3's in UDUNITS spelling. The files are this model's own, not MOM6's: one file per rank with dims `(x, y, z_<name>, time)`, layers bottom-up (the surface is the LAST `z_<name>` index, `k = nz`) and no `zl` / `e` coordinates, so reading them with an OM3 evaluation script needs a merge, a flip of the vertical axis and a rename first (no tool does that here); the catalogue is `src/bgc/rdb_wombatlite_diags.F90`, the single source of the names, units and long names. Rates are per kg of seawater and per second, carbon unless the name says otherwise, as positive magnitudes of the budget terms; the quantities the reference sums over its ecosystem sub-steps (`npp3d`, `zsp3d`, `fesources`, `fesinks`) are published as the MEAN RATE over the source call, `sum x 1/dt` as the reference computes them (`rdtts`), every other rate is the last sub-step's value as the reference sends it. `htotal`, `omega_*`, `radbio` and `zeuphot` are those of the start-of-call light and carbonate solve. A layer or column with no water reads NaN. The diagnostics are fills of what the model holds (`dic_stf`, sediments, speeds) or of a slab `wl%dg` the ecosystem kernel fills for the requested rates only; with none requested the ecosystem step runs a separately compiled plain kernel (the same source text without the rate bookkeeping, same registers as the build without diagnostics) and the state is bitwise unchanged; the slab is then not allocated, so the diagnostics cost nothing. The slab and the stored work fields are not restart state and start at zero, so with `dt_therm_ratio > 1` a `:mean` window that holds the first thermo interval after a cold start or a restart averages zeros for the steps before the first source call (the same holds for the older work-field diagnostics). OM3's table lists 45 WOMBAT-lite fields (13 + 32).

| name | units | dims | needs | meaning |
|---|---|---|---|---|
| `npp3d` | mol kg-1 s-1 | 3-D | `sources` | Net primary productivity (the carbon growth `phygrow`), mean rate over the source call |
| `zsp3d` | mol kg-1 s-1 | 3-D | `sources` | Zooplankton secondary productivity (assimilated grazing), mean rate over the call |
| `phy_mu` | s-1 | 3-D | `sources` | Realised phytoplankton growth rate |
| `pchl_mu` | mol kg-1 s-1 | 3-D | `sources` | Realised chlorophyll growth |
| `phygrow` | mol kg-1 s-1 | 3-D | `sources` | Phytoplankton carbon growth |
| `phymorl / phymorq` | mol kg-1 s-1 | 3-D | `sources` | Linear / quadratic phytoplankton mortality (positive losses) |
| `phy_lpar / phy_lnit / phy_lfer` | 1 | 3-D | `sources` | Light / nitrogen / iron limitation |
| `phy_dfeupt` | mol kg-1 s-1 | 3-D | `sources` | Dissolved-iron uptake by phytoplankton |
| `zooeps` | m6 mmol-2 s-1 | 3-D | `sources` | Community prey-capture coefficient |
| `zoograzphy / zoograzdet` | mol kg-1 s-1 | 3-D | `sources` | Grazing on phytoplankton / detritus |
| `detremi` | mol kg-1 s-1 | 3-D | `sources` | Detritus remineralisation |
| `pic2poc` | 1 | 3-D | `sources` | CaCO3 to organic carbon production ratio |
| `fesources / fesinks` | mol kg-1 s-1 | 3-D | `sources` | Dissolved-iron sources (remineralisation, mortality, excretion) / sinks (uptake, scavenging, coagulation), mean over the call; `d fe/dt = fesources - fesinks` |
| `htotal` | mol kg-1 | 3-D | `sources` | [H+] (total scale) of the start-of-call carbonate solve |
| `omega_cal / omega_ara` | 1 | 3-D | `sources` | Calcite / aragonite saturation state |
| `radbio` | W m-2 | 3-D | `sources` | Layer-mean PAR available for growth |
| `zeuphot` | m | 2-D | `sources` | Euphotic depth (1 % of surface PAR) |
| `det_vmove / caco3_vmove` | m s-1 | 3-D | `sinking` | Sinking speed, positive downward (detritus and detrital iron / CaCO3) |
| `det_sediment / detfe_sediment / caco3_sediment` | mol m-2 | 2-D | `sinking` | Sediment pools (C / Fe / C) |
| `pco2` | uatm | 2-D | `gas_exchange` | Surface aqueous pCO2 (start-of-call surface solve) |
| `dic_stf` | mol m-2 s-1 | 2-D | `gas_exchange` | Surface flux of `dic`, positive into the ocean, composed as OM3's `stf`: the air-sea CO2 flux plus the runoff load (`runoff_loads`) and the virtual flux (`virtual_flux`) when those are on |
| `o2_stf` | mol m-2 s-1 | 2-D | `gas_exchange` | Air-sea O2 flux, positive into the ocean |
| `dic_csurf` | mol kg-1 | 2-D | `gas_exchange` | Surface CO2* of the flux law, unscaled (OM3's `dic_csurf`, in the `dic` units) |

**Ice-shelf cavity diagnostics** (derived catalog, opt in through
`diags`): `melt` (kg m⁻² s⁻¹, **+ = melting**), `melt_m_per_yr` (the
ISOMIP+ reporting unit — `/ ρ_fw = 1000 kg m⁻³` × a 365-day year, i.e.
× 31 536 exactly; Asay-Davis et al. 2016 §3.3), `thermal_driving`
(`T_far − T_f(S_far, p_top)`), `haline_driving` (`S_far − S_b`),
`tbdry`, `sbdry`, `tfreeze_ib`, `exch_vel_t`, `exch_vel_s`,
`ustar_shelf` and `cavity_melt_status` — all eleven need
`[ocean.cavity_melt] enable`; temperatures and salinities are in the
model convention, CT/SA under `cons_abs` — plus `z_draft` and `water_column`
(= `bt_H_ref + bt_eta`), which need only `[ocean.cavity_dyn]
enable`. Outside the ice cover every one of them is the IEEE NaN
missing-value sentinel rather than zero, so a domain mean is a mean
over the CAVITY and the console line reports `missing=n/total`.
Requesting one whose prerequisite knob is off is a **fail-loud**
configure error.

**ACCESS-OM3-parity diagnostics** (derived catalog, opt in through
`diags`; C7 part 1 — roundabout's own names, a later converter maps
them to the MOM6/CMOR names noted below): `umo` / `vmo` (kg/s, 3-D,
MOM6 `umo`/`vmo`) are `rho_0 ·` the per-layer face flux continuity
ITSELF differences to advance `h_layer` (`mass_flux_x_layer` /
`mass_flux_y_layer`) — not a re-derived cell-centre reconstruction —
so they are registered `is_extensive=true` (a target layer/density
bin SUMS the source layers it spans, matching the physical meaning of
a flux) and remap through every output vcoord including
`DIAG_VGRID_DENSITY` (needed for overturning in density space). On
density classes a face takes the mean layer and class thicknesses of the
two cells beside it, as MOM6 does for its `rho2` output (`uhGM` / `vhGM`
too); the classes add up to the column's transport. Both
are a STAGE flux: whatever `mass_flux_{x,y}_layer` holds from the LAST
continuity call of the step (`rdb_continuity`, which overwrites the
array every call) — not a time-mean accumulated across the step's
sub-stages. The outermost domain face (`i = nx+1` / `j = ny+1`) has no
T-cell slot in the `(nx,ny,nz)` output buffer and is DROPPED, same as
every other face diagnostic (`u`/`v`, `KE`, `tauuo`/`tauvo`).
`umo` / `vmo` hold the resolved flow plus the mixed-layer eddy transport
of `[ocean.foxkemper]`, but NOT the Gent-McWilliams bolus transport,
which is applied after continuity. `uhGM` / `vhGM` (kg/s, 3-D, MOM6
`uhGM`/`vhGM`) hold that one, on the same faces and with the same
remaps; they need `[ocean.gm] enable = true` and are a configure error
without it. With GM on, the total overturning transport is
`vmo + vhGM` (and `umo + uhGM`). MOM6's own `umo`/`vmo` already contain
GM, so compare the SUM with MOM6 or ACCESS-OM3 output. `uhGM` / `vhGM`
are the transports that moved the layer thickness, after the caps and
the closed edges. GM acts once every step, also with `dt_therm_ratio`
or `dt_tracer_advect_ratio` above 1 (the ratios only hold the slopes and
the tracers back), so `:mean` is the mean over all steps. The column sum
is zero to round-off: GM moves no depth-integrated water.
`tauuo` / `tauvo` (N/m², 2-D, MOM6 `tauuo`/`tauvo`) are the stress the
momentum solve actually applied (`surface_stress%tau_x`/`tau_y`), face
values reported as-is. `Kd_interface` (m²/s, 3-D, MOM6 `difvho`) is
the single post-`vmix_assemble` diffusivity `vmix%kt` every interior +
boundary-layer closure contributes into and `vdiff_apply_tracers`
consumes for temperature — not one closure's own piece (cf.
`Kd_EPBL`/`Kd_KSHEAR`). All five report their native face/interface
value at the T-cell's WEST/SOUTH/bottom-interface index (the `u`/`KE`
face→T-cell convention), unaveraged.

**Readable names**: every MOM6 or CMOR short name of the derived catalog has a
descriptive one that `diags` accepts too, e.g. `net_surface_heat_flux` for
`hfds`. The output is written under the name asked for. List:
`rdb_docs/source/diagnostics.rst`, "Readable names".

**Surface heat and salt fluxes** (derived catalog, opt in through `diags`;
2-D, positive into the ocean, land is missing data). There are two groups,
and they differ in time.

*Applied*: what the step that just ended put into the water column, taken
from the accumulators behind the console's heat and salt budgets. Their time
integral over any window is the content the surface gave the column in that
window, with no offset.

| Name | Units | Meaning | Needs |
|---|---|---|---|
| `hfds` | W m-2 | Net heat flux: assembled flux, shortwave at every depth, SST restoring, sea ice, frazil, cavity melt and the enthalpy of fresh-water mass (relative to 0 °C). Not the geothermal flux, not a sponge | `[ocean.thermo] enable_thermodynamics` |
| `hfsifrazil` | W m-2 | The frazil part of `hfds` | `[ocean.ice] enable` |
| `heat_restore` | W m-2 | The SST restoring part of `hfds` | `[ocean.restore] enable_restore_temp`, `piston_t` |
| `salt_flux` | kg m-2 s-1 | Net salt flux. Under `freshwater = "virtual"` it includes the virtual salt flux; under `"mass"` it does not | `[ocean.thermo] enable_thermodynamics` |
| `salt_flux_added` | kg m-2 s-1 | The salinity restoring part of `salt_flux` (scalar or file target, after the net adjustment) | `[ocean.restore] enable_restore_salt`, `piston_s` |

*Assembled*: the components as they were summed into the flux, with the
ice-shelf cover applied. The sum is formed at the end of a thermo step and the
next thermo step spends it, so these lead `hfds` and `salt_flux` by one thermo
interval (`dt_therm_ratio` steps). Over a window the difference is one interval
at each end. All need `[ocean.forcing] enable_components`.

| Name | Units | Meaning |
|---|---|---|
| `rsntds` | W m-2 | Net shortwave: open water plus transmitted through sea ice |
| `rlntds` | W m-2 | Net longwave |
| `hflso` | W m-2 | Latent heat of evaporation plus the fusion of snow and frozen runoff, as MOM6 defines it |
| `hfsso` | W m-2 | Sensible heat |
| `hfsnthermds`, `hfibthermds` | W m-2 | The snow and the frozen-runoff fusion inside `hflso` |
| `heat_added` | W m-2 | `[ocean.thermo] q_heat` plus the data-override or C API heat flux. SST restoring is in `heat_restore`, not here |
| `seaice_melt_heat` | W m-2 | Sea-ice heat without shortwave and frazil (also needs `[ocean.ice] enable`) |
| `salt_flux_ice` | kg m-2 s-1 | Sea-ice salt as handed to the ocean (also needs `[ocean.ice] enable`). CMOR `sfdsi` only under `freshwater = "mass"`; otherwise it holds the virtual salt of the ice's melt water too, hence the other name |

`hfds` minus `hfsifrazil`, `heat_restore` and the components (a part of
`hflso` counted once) leaves the cavity's heat and the enthalpy of the
fresh-water mass. MOM6 writes ice plus restoring salt as `sfdsi`; compare that
with `salt_flux` under `freshwater = "mass"`. The salinity floor
`[ocean.ice] bound_salinity` adds salt that no budget books, so `salt_flux`
misses it, as the console does.

With `dt_therm_ratio = N > 1` one step takes the deposit of `N`, so the applied
fluxes (except `hfsifrazil`) are refused with any operator but `:mean` and
`:integral`. A request whose switch is off is a configure error.

### `[boundary]`

| Parameter | Default | Description |
|---|---|---|
| `bc_west / east / south / north` | `"wall"` | BC type per edge (see §4; `[ocean.bc]` carries the per-edge ocean detail) |
| `n_tidal_constituents` | 0 | Number of tidal constituents (0 = legacy single) |
| `tidal_amp(10)` | 0.0 | Constituent amplitudes (m) |
| `tidal_phase(10)` | 0.0 | Constituent phases (rad) |
| `tidal_omega(10)` | 0.0 | Constituent angular frequencies (rad/s) |
| `inflow_salinity` | -1.0 | Inflow salinity (PSU); <0 → zero-gradient |
| `inflow_temperature` | -999.0 | Inflow temperature (°C); <0 → zero-gradient |
| `sponge_width` | 0 | Sponge layer width (cells) |
| `sponge_strength` | 0.0 | Sponge relaxation rate (1/s) |

### `[nonhydrostatic]`

The group name is historical; on this tree it carries the layer-stack
size and the PP81 / KPP constants.

| Parameter | Default | Description |
|---|---|---|
| `nz_layers` | 2 | Number of vertical layers |
| `use_multilayer` | `false` | Enable the coupled vertical layer stack |
| `rho_0` | 1000.0 | Reference density (kg/m³). **Dead on the ocean path** — nothing reads `cfg%rho_0`. The live reference density is `[ocean.ic] rho_0` (default 1035), which feeds the EOS *and* both PGF reference densities. |
| `kpp_ri_crit` | 0.3 | Critical bulk Richardson number for the KPP boundary-layer depth |
| `kpp_cs_nonlocal` | 6.3 | KPP non-local (counter-gradient) transport coefficient |
| `kpp_c_vt2` | 1.8 | KPP `V_t²` unresolved-turbulence coefficient (0 = off) |
| `hdiff_kappa` | 0.0 | Horizontal tracer diffusion (m²/s). The ocean along-coordinate equivalent is `[ocean.hdiff] kappa_h`. |

### `[tracer]`

Tracer initial conditions, linear-EOS coefficients, clamp bounds and
background vertical diffusivities. Running without this block is fine —
all fields have sensible defaults.

| Parameter | Default | Description |
|---|---|---|
| `initial_salinity` | 35.0 | Initial salinity (PSU, uniform IC) |
| `S_ref` | 0.0 | **RETIRED** — setting it fails loud; use `[ocean.ic] S_ref`. |
| `beta_S` | 0.78 | **RETIRED** — setting it fails loud; use `[ocean.ic] beta_S`. |
| `S_min` | 0.0 | Lower clamp (PSU) |
| `S_max` | 40.0 | Upper clamp (PSU) |
| `kappa_S_bg` | 1.0e-5 | Background vertical S diffusivity (m²/s) |
| `S_init_surface`, `S_init_bottom` | 0.0 | Surface (k=nz) / bed (k=1) salinity for the linear-in-layer stratified IC. Both must be non-zero (one alone fails loud); both zero ⇒ uniform `initial_salinity`. Stable polarity is the INVERSE of temperature's — salty water belongs at the bed, so `S_init_bottom > S_init_surface`. |
| `initial_temperature` | 15.0 | Initial potential temperature (°C, uniform IC) |
| `T_ref` | 15.0 | **RETIRED** — setting it fails loud; use `[ocean.ic] T_ref`. |
| `alpha_T` | 0.17 | **RETIRED** — setting it fails loud; use `[ocean.ic] alpha_T`. |
| `T_min` | -2.0 | Lower clamp (°C); seawater freezing |
| `T_max` | 40.0 | Upper clamp (°C) |
| `kappa_T_bg` | 1.0e-5 | Background vertical T diffusivity (m²/s) |
| `T_init_surface`, `T_init_bottom` | 0.0 | Surface (k=nz) / bed (k=1) temperature for the linear-in-layer stratified IC; both zero ⇒ uniform `initial_temperature` |
| `tracer_recon` | `"ppm"` | Legacy face-reconstruction selector; `weno*` is rejected fail-loud on `sim_type='ocean'`. Use `[ocean.vmix] tracer_recon`. |

The density kernel itself is selected by `[ocean.eos]`.

### `[vcoord]`

| Parameter | Default | Description |
|---|---|---|
| `vcoord_type` | `"sigma"` | `sigma`, `zsigma`, `zstar`, `sigma_shelf_zstar`, `zstar_sigma`, `zstar_full`, `z_fixed`, `rho`, `hycom`, `z`, `eulerian_z`, `isopycnal`, `lagrangian`, `gprime` |
| `thickness_config` | `"sigma"` | **Initial** layer thickness (distinct from `vcoord_type`, which selects the *running* coordinate). `sigma` = even split of the local depth, `h_layer = b/nz` (default ⇒ bit-identical). `uniform_z` = MOM6 `THICKNESS_CONFIG="uniform"` port: uniform z interfaces over the global `ocean_max_depth`, clipped bottom-up to the local bathymetry, sub-floor layers collapsed to `max(angstrom_h, 2·H_VANISHED)`. Exactly conservative (`Σh = b`). See the note below. |
| `remap_method` | `"ppm"` | `pcm`, `plm`, `ppm`, `ppm_h4`, `pqm` (conservative remap reconstruction; `pqm` = piecewise-quartic, 4th–5th order, W&A 2008, falls back to PPM for nz<5) |
| `zstar_h_surf_target` | 0.0 | Surface-anchored layer thickness for `zstar_full` (m; 0 = auto) |
| `zstar_h_min` | 1.0e-4 | Vanishing-layer thickness for `zstar_full` / `z_fixed` (m). Anti-zero armour for BELOW-BED filler layers, **not** a positivity floor: it belongs ≤ `H_VANISHED` (1.5e-4) so those layers keep reading as vanished. `validate_config` **refuses** ≤ 0 and **warns** above `H_VANISHED` (above it the filler goes dynamically live in EOS/PGF/remap-drain/vdiff while the coordinate still treats it as throwaway; it warns rather than aborts only because the Python worked example currently sits in that band). The `rho`/`hycom` regrid reads the same knob under the opposite contract — its collapsed layers carry tracer mass, so it floors at `max(zstar_h_min, 2·H_VANISHED)`. For a genuinely *live* minimum thickness use `[ocean.isopycnal] angstrom_h`. |
| `zfixed_closed_faces` | `false` | **Partial-step z-level face closure**, `z_fixed`, `zstar` (MOM6 z\*) and `zstar_full` (the name is historical; Adcroft, Hill & Marshall 1997; Losch 2008 §2.1).  Treats a velocity face whose layer `k` is an inert `zstar_h_min` FILLER on EITHER side as a WALL for that layer — no normal velocity, no mass or tracer flux, free-slip — instead of leaving it open for the FV pressure gradient to integrate across a staircase step.  Builds a STATIC per-layer 0/1 face mask at configure from the coordinate's target at `η = 0` (under `zstar` they are `z_fixed`'s fillers, decided at `η = 0` and exactly static under the dilation; under `zstar_full` the fillers are every layer below a column's partial cell where the column is shallower than the `zstar_h_surf_target` fine zone; on both the knob then also seeds `h_layer` on that target) and composes it multiplicatively with the land metrics and the porous open-area fraction: `dy_eff = dy_cu·por·open`.  Default off ⇒ byte-identical.  **Fails loud** on any other coordinate, without a resolved `z_fixed_h_ref` (`z_fixed`, `zstar`) or with `zstar_h_surf_target <= 0` (`zstar_full`), and with `[ocean.wetdry] enable`, GM / Redi / Fox-Kemper MLE, `[ocean.hvisc] nu_4 > 0` or `stress_tensor`.  **Required over a stepped bed:** with `vcoord_type = "z_fixed"` and this knob `false`, configure fails loud wherever two wet columns' bed lies in different nominal layers (an open face would pair a live layer with a bed filler); flat / step-free beds stay accepted.  See `docs/CLOSURE_MATRIX.md` and `docs/CAPABILITIES_AND_LIMITATIONS.md`. |
| `z_fixed_profile` | `"uniform"` | The z* coordinate resolution, read by `z_fixed` and `zstar` (their levels) and by `hycom` (its z* nominal floor — `"uniform"` there is `max_depth/nz_layers` METRES per layer). Nominal layer-thickness profile of `z_fixed` and of `zstar` (MOM6 z\* dilates this same profile per column by `(H + η)/H`): `"uniform"` (`max_depth/nz_layers` everywhere — default, byte-identical), `"list"` (`z_fixed_dz`, surface first, exactly `nz_layers` entries; a column deeper than their sum puts the excess in the bed layer) or `"tanh"` (a hyperbolic-tangent ramp in layer index from exactly `z_fixed_dz_top` at the surface, centred at `z_fixed_tanh_center` with width `z_fixed_tanh_width` — both fractions of the index span — and scaled to sum to `[ocean.topo] max_depth`; 6500 m / 50 levels / 2 m / 0.5 / 0.25 gives ~250 m at the bed).  Read by the `z_fixed` target builder, hence the closed-face mask, `k_top`, the partial top cell under a draft (threshold `0.1×` the straddling layer's own nominal thickness), the bed partial cell and the on-target IC seed (cavity, or `[ocean.zinit]`; under `zstar`, `[ocean.zinit]` or `zfixed_closed_faces`).  **Fails loud** on any coordinate but `z_fixed` / `zstar` / `hycom`, on a list of the wrong length, and on a tanh with `nz_layers·z_fixed_dz_top >= max_depth`.  Under a cavity the `h_min_cavity >= 2·h_nominal` rule becomes a WARNING against the thickest nominal layer. |
| `z_fixed_dz` | unset | `z_fixed_profile = "list"`: nominal thicknesses (m), surface first (MOM6 `PARAM:` / `vgrid` order). |
| `z_fixed_dz_top` | 2.0 | `z_fixed_profile = "tanh"`: surface-layer thickness (m). |
| `z_fixed_tanh_center` | 0.5 | `z_fixed_profile = "tanh"`: transition centre, fraction of the layer-index span (0 = surface). |
| `z_fixed_tanh_width` | 0.25 | `z_fixed_profile = "tanh"`: transition width, fraction of the layer-index span. |
| `zstar_stretching` | `"log"` | `"log"` or `"uniform"` surface-concentration stretching |
| `zstar_n_surf` | 0 | Number of fine near-surface layers (`zstar_full`; 0 = auto) |
| `rho_ref_pressure` | 2.0e7 | Reference pressure (Pa) for the potential density that defines `rho` / `hycom` |
| `rho_target_light` | 1020.0 | Lightest (surface) target interface density (kg/m³) of the `rho`/`hycom` light→dense linspace (`rho_target_profile = "uniform"`) |
| `rho_target_dense` | 1030.0 | Densest (bed) target interface density (kg/m³) of the `rho`/`hycom` linspace |
| `rho_target_profile` | `"uniform"` | `rho`/`hycom` target densities: `"uniform"` (the light→dense linspace — default, byte-identical) or `"list"` (`rho_target_list`; MOM6 target densities from a list/file, e.g. OM4's `HYBRID:` sigma-2 list). A uniform list is a poor fit where most of the volume sits in a narrow density range. **Fails loud** on any other coordinate. |
| `rho_target_list` | unset | `rho_target_profile = "list"`: the `nz_layers+1` interface potential densities (kg/m³, at `rho_ref_pressure`), lightest (surface) first, strictly increasing. **Fails loud** on the wrong count, a non-increasing entry, or when set under `"uniform"`. |
| `regrid_time_scale` | 0.0 | ALE regrid time-filter timescale (s). `>0` relaxes the coordinate toward the regrid target by `dt/(τ+dt)` each thermo step (MOM6 `REGRID_TIME_SCALE`), damping grid-motion shock / σ-PGE; `0` = jump to target (default, bit-identical). |
| `remap_vel_conserve_ke` | `false` | If true, rescale the remapped baroclinic velocity anomaly to conserve column KE (capped 1.25×; barotropic mean preserved) — MOM6 `REMAP_VEL_CONSERVE_KE`. Default off ⇒ momentum-only remap (bit-identical). |

**When you need `thickness_config = "uniform_z"`.** Under a horizontally-uniform
density stack — the linear density-coordinate IC (`[ocean.ic] rho_lightest` /
`rho_range`, MOM6 `COORD_CONFIG="linear"`) with `enable_thermodynamics=false` —
the layer index *is* the density, so the layer interfaces *are* the isopycnals.
The default `"sigma"` seed then makes every isopycnal follow the bathymetry,
which stands the full `rho_range` contrast up across each shelf break at t=0.
On the MOM6 double-gyre spoon (`edge_depth=100`, `max_depth=2000`,
`rho_range=2`) that is a ~1.9 kg/m³ horizontal density jump — g′ ≈ 0.018 m/s²,
a ~1.3 m/s gravity current — over layers only `edge_depth/nz` thick. The rim
layers drain, the non-conservative `angstrom_h` floor starts injecting mass, and
the run grounds out. `"uniform_z"` seeds flat resting isopycnals instead, which
is the layered-model resting state MOM6 starts from. Pair it with
`vcoord_type="lagrangian"`. Mutually exclusive with `[ocean.wetdry] enable`
(fail-loud): that path pins its own emerged-column seed invariant.

### `[ocean.isopycnal]`

Grounding-stability controls for the Lagrangian (`vcoord_type="lagrangian"`)
vertical coordinate. All knobs default OFF ⇒ bit-identical.
Gates test `coord_type == VCOORD_LAGRANGIAN` specifically; other vcoords
(sigma, zstar, etc.) are unaffected.

| Parameter | Default | Description |
|---|---|---|
| `angstrom_h` | `0.0` | Minimum-thickness floor (m) on the Lagrangian continuity h-update — MOM6 GV%Angstrom_H analogue: `h_new = max(h - dt·div, angstrom_h)`. 0 = off (bit-identical). Recommended run value 1e-3..1e-2 m. **Non-conservative**: injects ≤ angstrom_h×cell-area per floored layer-cell; the mass `Error` diagnostic reflects the true divergence. The tracer update divides by the stored floored thickness, so tracer content is kept and c is diluted; an overdrawn cell (h_new ≤ `H_DIV_EPS`) keeps c, so the floor creates at most angstrom_h×c there. **Not yet supported** with `[ocean.vmix] dt_tracer_advect_ratio > 1` (the windowed drain does not carry the added thickness): `validate_config` refuses it unless `conservative_floor` is on (temporary limitation). |
| `reset_vanished_u` | `false` | Zero the face velocity of a layer vanished on **both** adjacent cells (h ≤ max(angstrom_h, H_VANISHED) on both sides). One-sided faces — a massive-to-thin grounding front — are unchanged so the re-wetting flux survives. |
| `cfl_ignore_vanished` | `false` | Exclude vanished layers (same both-sided criterion) from the console MaxCFL / CFL-panic / `apply_velocity_truncation`. A velocity spike in a vanished layer cannot falsely trigger an abort; the vanished face is zeroed (not CFL-clipped). |

### `[ocean.cavity_dyn]`

Static ice-shelf cavity geometry. Default off ⇒ bit-identical; the full
knob list with defaults is in [`docs/generated_nml_knobs.md`](generated_nml_knobs.md).

| Key | Meaning |
|---|---|
| `enable` | Master switch. Requires `sim_type='ocean'`, the split solver, `[ocean.pgf] form="fv_mom6"` with `gfs_scale = 1`, `vcoord_type` ∈ {sigma, z_fixed} (`zstar` — MOM6 z\* since 2026-10 — is refused, and so is its shelf form `sigma_shelf_zstar` until a cavity run is validated on it), runs on any rank count and beside sea ice (either scheme); mutually exclusive with wet/dry, porous barriers, `bt_halo > 0`, tidal SAL and the z-level T/S IC. Every one of those is a fail-loud configure error naming the knob and the reason. A nested, inflow or discharge `[ocean.bc]` edge, and `[ocean.dataovr] enable`, are refused on more than one rank. |
| `draft_config` | `none` (identity) / `flat` / `linear` / `file`. |
| `draft_file`, `draft_var`, `draft_sign` | `draft_config="file"` only. Static 2-D NetCDF on the model grid, read once through the PR-14 static reader. The variable must be rank 3 in FORTRAN storage order `(x, y, t)` — `(nTime, ny, nx)` as `ncdump` spells it, which IS the ISOMIP+ file's layout — with a time coordinate variable; record 1 is read. **No horizontal interpolation**: regrid offline first, as for `bathymetry_file`. `draft_sign` is explicit with no data-sniffing default: `"depth"`/`"positive_down"` (values are `z_draft ≥ 0`, the default) or `"elevation"`/`"positive_up"` (values are `z_d ≤ 0`, negated on load — **what ISOMIP+'s `iceDraft` needs**). The wrong convention gives a negative draft and is rejected by the existing non-negativity guard. Any rank count: each rank reads its own window. |
| `draft_source` | `draft` (the formula IS the ice-base depth) or `thickness` (an ice thickness, converted by flotation `ρ_ice·h/ρ₀`). `in_situ` is deferred. |
| `draft_depth`, `draft_slope` | Draft amplitude (m) and, for `linear`, `d(draft)/dx` (dimensionless). |
| `draft_x0/x1`, `draft_y0/y1` | Shelf box in METRES of GLOBAL physical position (`draft_x1` is the calving front; `draft_x0` also anchors the `linear` profile). Converted to grid units — degrees on a spherical grid — at the dispatch. `±1e30` (the default) means "no limit on that side", which is what a shelf that reaches a wall needs: a box stopping at `x = 0` would put a phantom calving front one cell outside the west wall. |
| `h_min_cavity` | Grounding cutoff (m): less water than this under the ice ⇒ the column is LAND. |
| `grounded_max_frac` | Fail loud if more than this fraction of the interior columns ground. |
| `rho_ice` | Ice density, consulted only by `draft_source="thickness"`. |
| `trim_ic_for_p_surf` | MOM6 `TRIM_IC_FOR_P_SURF` (default `false`). The `ρ₀·g·z_draft` load is lighter than the stratified water it displaces by `g∫(ρ−ρ₀)dz`, a depth-uniform bottom-pressure gradient the MOM6 barotropic split adjusts to. With the knob on, the load is kept and each loaded column's initial top moves to the depth `s` where `g∫_{−s}^0 ρ dz = p_ice_ref` (initial `η = z_draft − s`), with T/S evaluated at the trimmed layer centres, so the run starts at rest. Closed form: requires `[ocean.eos] eos="linear"` and `[ocean.zinit] enable, source="linear"`; fails loud otherwise. |

### `[ocean.cavity_melt]`

Ice-shelf basal-melt thermodynamics. Default off ⇒ bit-identical; the
full knob list with defaults is in
[`docs/generated_nml_knobs.md`](generated_nml_knobs.md).

| Key | Meaning |
|---|---|
| `enable` | Master switch. Requires `[ocean.cavity_dyn] enable`, `[ocean.eos] tfreeze_set="isomip"` (not under `ts_convention="cons_abs"`, where the melt always uses its own ISOMIP+ set) and `[ocean.forcing] enable_components`; composes with `[ocean.ice]`, for which the shelf is land (one interface thermodynamics per column). Wind stress, `[ocean.restore]` restoring, `sw_pen_frac > 0` and a non-zero `q_heat`/`q_salt` were refused until the ice-cover mask shipped and are now ACCEPTED and masked; `[ocean.psurf] enable` composes (the cavity assembles `p_top = p_ice_ref + sf%p_surf`). `[ocean.dataovr]` file forcing is accepted and masked too. Every refusal is a fail-loud configure error naming the knob and the follow-up. |
| `exchange_law` | `const_gamma` (default, `γ = Γ·u*`, ISOMIP+) / `hj99` (needs a non-zero Coriolis under the cover) / `yung25`. The six reserved names parse and are refused by name (`CAVITY_MELT_NOT_IMPLEMENTED`). |
| `gamma_t`, `gamma_s` | Dimensionless transfer coefficients. `gamma_s < 0` (default) resolves to the ISOMIP+ `gamma_t/35`; `gamma_s = 0` is refused (the three-equation form divides by it). `gamma_t = 2.2e-2` is the ISOMIP+ STARTING GUESS — re-derive it per vertical coordinate. |
| `cdrag_top`, `u_tide`, `ustar_min` | The melt friction velocity `u* = max(√(C_d(u²+v²+u_tide²)), u*_min)`. The tidal term belongs to the melt `u*` ONLY (ISOMIP+ p. 2486); `cdrag_top` drives no momentum drag in this release. |
| `ice_conduction`, `t_ice` | `insulating` (default, the ISOMIP+ prescription; `t_ice` unread) or `adv_diff` (H&J99 eq. 31, `q_ice = m·c_i·(T_b − T_ice)`, zero on freezing). `diffusive` is reserved and refused. |
| `s_ice` | Ice salinity (g/kg) in the model convention (SP, or SA under `cons_abs`), 0 by the protocol. Must stay strictly below the far-field salinity; a column violating it is counted and given zero melt. |
| `far_field_depth` | Thickness (m) the far-field `T`/`S`/`u` are averaged over below the ice base — **metres, never layers**. Hold it FIXED across any vertical-coordinate comparison, or the comparison measures the sampling depth. |
| `freshwater` | `"virtual"` (default ⇒ bit-identical) — the meltwater is the exact fixed-mass equivalent salt flux and adds no volume. `"mass"` — the meltwater is a REAL Boussinesq volume source on the top layer, `dh = m·dt/ρ₀` (ρ₀, not the freshwater density: the model's mass total is `ρ·volume` by construction), with `d(hS) = dh·s_ice` and `d(hT) = dh·T_b`, so salinity falls by dilution. The virtual flux is NOT also applied to the tracer but IS still assembled into `Q_salt`, because it is the dominant part of the surface buoyancy flux KPP/EPBL read for `B_0`; the mass kernel removes it again from salinity and from the pseudo-salt mirror in the same stage. Mass becomes a TRACKED budget source (`ms%mass_src`, the console's `src` on the `Mass` line). Refused with `[ocean.wetdry] enable` and with `dt_tracer_advect_ratio > 1`, each naming its follow-up. |
| `volume_compensation` | `"none"` (default) or `"uniform_open_ocean"`; requires `freshwater="mass"`. The domain-integrated melt volume is removed again each thermo step, uniformly per unit area over the wet cells the ice does NOT cover, each parcel carrying that cell's own `T` and `S` (so no concentration changes anywhere) and tracked as a sink in all three budgets. Without it a CLOSED domain fills — an ISOMIP+ Ocean0 box at metres per year. ISOMIP+ Sect. 3.1.3 leaves the restored Ocean0-2 uncompensated and allows compensation for the closed Ocean3/4, so the default matches the protocol. |

### `[ocean.wombatlite]`

WOMBAT-lite ocean biogeochemistry. Default off ⇒ bit-identical; the full
knob list with defaults and units is in
[`docs/generated_nml_knobs.md`](generated_nml_knobs.md), the model in
[`rdb_docs/source/biogeochemistry.rst`](../rdb_docs/source/biogeochemistry.rst)
and the recipe in [`docs/howto/run_wombatlite.md`](howto/run_wombatlite.md).
Each stage needs the one above it; every missing prerequisite is a fail-loud
configure error (`rdb --validate-only` reports them all).

| Key | Meaning |
|---|---|
| `enable` | Register the 13 tracers (`no3 phy phyfe o2 zoo zoofe det detfe caco3 dic alk fe pchl`, mol kg-1) as passive tracers. With nothing else on they are transported only. |
| `sources` | The light + carbonate + ecosystem step, once per thermo interval (`dt = therm_dt`; deferred path when `dt_therm_ratio > 1` and `diabatic_first = false`, else the `pred_corr` corrector stage). Requires `enable`, `[ocean.bt] split_scheme = "pred_corr"` on the split solver (`ssp_rk2` and the unsplit solver are refused), `[ocean.thermo] enable_thermodynamics`, `[ocean.forcing] enable_components` with `[ocean.thermo] sw_source = "q_sw"`, a boundary-layer depth (`[ocean.epbl] enable`, or `[ocean.vmix] use_kpp` with `use_closure`); refused with `[ocean.cavity_dyn] enable`. |
| `dt_npzd` | Ecosystem sub-step (s, default 900): `max(1, nint(dt/dt_npzd))` sub-steps per call; must be ≥ 1. |
| `do_caco3_dynamics`, `do_colloidal_shunt`, `do_nitrogen_fixation` | Process switches, default on (off: static PIC:POC and dissolution rate; no colloid pool; no implicit N fixation). |
| `carbonate_ts` | `as_is` (default, OM3 parity) hands the model T/S to the carbonate solve unconverted; `convert` turns CT/SA into potential T/practical S first (differs only under `ts_convention = "cons_abs"`). |
| `ic_source`, `ic_uniform_<tracer>` | `uniform` (default) writes the `ic_uniform_*` values; `salinity` / `temperature` copy that field (transport checks). With `sources` and `uniform`, `ic_uniform_dic` and `ic_uniform_alk` must be > 0 (default 0). There is no file IC yet. |
| `sinking` | Sinking detritus, detrital iron and CaCO3, coupled into the implicit vertical diffusion, with the sediment pools, their bottom fluxes and burial. Requires `sources`. `do_burial`, `do_benthic_denitrification` (default on), `bottom_thickness` (m) and `ic_uniform_{det,detfe,caco3}_sediment` (mol m-2) go with it. |
| `gas_exchange` | Air-sea CO2 (into `dic`) and O2 (into `o2`). Requires `sources` and the bulk forcing (`[ocean.bulk_flux] enable`: wind, ice, sea-level pressure); `xco2`, `xo2` in [0, 1], `pa_per_atm` > 0 (default 101325; 102500 for OM3 parity). `wind_const ≥ 0` is a test-only constant wind, refused with the bulk forcing or sea ice. |
| `co2_file`, `co2_var`, `co2_scale`, `co2_oor` | A 1-D CO2 series in place of `xco2`. Requires `gas_exchange`, `[time] start_date` and a NetCDF build; records outside 10–10 000 ppm after `co2_scale` are refused, and so is a run span outside the table unless `co2_oor = "hold"`. |
| `runoff_loads`, `runoff_{no3,det,dic,alk}` | Liquid runoff carries those four tracers at fixed concentrations. Requires `sources`, `[ocean.forcing] freshwater = "mass"` and an `[ocean.dataovr]` `lrunoff` file. |
| `virtual_flux`, `{sal,dic,alk,no3}_global`, `virtual_flux_scale` | Virtual `no3`, `dic`, `alk` fluxes proportional to the file SSS restoring's salt flux. Requires `sources`, `[ocean.restore]` `sss_file` with salt restoring and `piston_s > 0`, and `sal_global > 0`. The unit of OM3's salt flux (g or kg) is unverified; `virtual_flux_scale = 1` takes grams. |
| `dust_file`, `dust_var`, `dust_factor`, `dust_under_ice` | Dust iron into `fe` from a model-grid monthly climatology. Requires `sources` and a NetCDF build; `dust_under_ice = "open_water"` requires the bulk forcing. `dust_factor` is the NET multiplier (+1 = +SFe into the ocean). |

The 13 tracers are canonical diagnostics; the 32 other OM3 fields are opt-in
through `[ocean.diag] diags` (table under `[output]` above).

### `[initial_condition]`

| Parameter | Default | Description |
|---|---|---|
| `h0` | 1.0 | Background depth (m) |

Ocean initial conditions proper are set by `[ocean.ic]`,
`[ocean.zinit]` and `[ocean.topo]`.

### Isolated balanced vortex (`[ocean.ic] ic_config = "balanced_vortex"`)

A single warm- or cold-core eddy in geostrophic (or gradient-wind) balance on
a flat-bottom cartesian beta-plane, for beta-drift and vertical-tilt
experiments (`validation_examples/ocean/balanced_vortex/`). Needs a linear EOS,
`topo_config = "flat"`, `coriolis_scheme = "beta_plane"`, `|f0| >= 1e-6` and
`vortex_radius >= 3 dx` (all refused at configure time otherwise). With
layer-centre depth `d_k`, `G = exp(-r^2/R^2)` and `E_k = exp(-d_k^2/Hv^2)`:

- `T = T_surf - dT_dz d_k + dT G E_k`, `S` uniform, so `rho' = -alpha_T dT G E_k`.
- Hydrostatic potential `phi = p'/rho_0`: the surface term `g eta` plus the
  integral of `g rho'/rho_0` down to the layer centre (own layer counted
  half). **SSH choice:** `eta = -(1/rho_0) sum_k rho'_k dz`, i.e. the bottom
  pressure anomaly is exactly zero (no deep flow, surface-intensified vortex;
  a warm core bulges the surface up). This SSH choice gives the separable
  `phi_k = (g alpha_T dT/rho_0)(S_all - S_k) G(r)`.
- Face velocities: `phi` is averaged to the C-grid corners and differenced,
  `u = -phi_y/f`, `v = phi_x/f`, with the LOCAL `f = f0 + beta (y - y_ref)` at
  each face, so beta is consistent. Error against the analytic geostrophic
  speed is second order in `dx/R` (measured `0.99 (dx/R)^2` of the peak speed).
- `vortex_balance = "gradient"` multiplies the speed by
  `2/(1 + sqrt(1 + 4 G_r/(f^2 r)))`, the root of `v^2/r + f v = d(phi)/dr`
  that tends to geostrophy; it fails loud where `1 + 4 G_r/(f^2 r) < 0` (a
  too-intense anticyclone). `"none"` keeps the density and SSH but starts from
  rest (the unbalanced start of the geostrophic-adjustment problem).

| Parameter | Default | Description |
|---|---|---|
| `vortex_x0`, `vortex_y0` | -1 (domain centre) | Centre (m) |
| `vortex_radius` | 50 000 | Gaussian e-folding radius R (m) |
| `vortex_hv` | 800 | Vertical e-folding scale Hv from the surface (m) |
| `vortex_dT` | 1.0 | Peak surface anomaly (degC); `> 0` warm core / anticyclone |
| `vortex_T_surf`, `vortex_dT_dz` | 20, 2e-3 (cold cores need more, see below) | Background T at `z = 0` and `dT/dz` (z up) |
| `vortex_balance` | `"geostrophic"` | `"geostrophic"`, `"gradient"`, `"none"` |

**Static stability.** A cold core (`vortex_dT < 0`) warms with depth by up to
`sqrt(2) exp(-1/2) |dT|/Hv = 0.858 |dT|/Hv` K/m (at depth `Hv/sqrt(2)`), so
`vortex_dT_dz` must exceed that or `N^2 < 0` in the core (a convectively
unstable start). `validate_config` refuses it, quoting the minimum
`vortex_dT_dz`, and the seed re-checks the discrete layer profile. A warm core
only adds stratification. Keep the outer step below the first-internal-mode
CFL, `dt < ~dx/(N H/pi)` (the shipped `N = 2.5e-3`, 5 km examples use 600 s).

Beta drift (McWilliams & Flierl 1979): in the northern hemisphere cyclones
drift north-west and anticyclones south-west; the upper and lower parts of a
baroclinic vortex move at different speeds, which tilts it
(`analyze_vortex_tilt.py` measures the tilt and the surface-vorticity
signature).

### Formula bathymetry (`[ocean.topo] topo_config`)

| Value | Bed |
|---|---|
| `flat` | Uniform `max_depth` (default). |
| `spoon` | MOM6 spoon: `edge_depth` + sinusoid in x, exponential decay to the north wall over `slope_scale`. |
| `seamount` | Centred Gaussian bump from `max_depth` up to `edge_depth`, e-folding `slope_scale`. |
| `neverworld2` | Marques et al. (2022) single-basin continents + roughness (`nl_*` knobs). |
| `benchmark` | MOM6 `TOPO_CONFIG="benchmark"` (benchmark_ALE): `D = -2·max_depth·(y(1+0.6cos 4πx) + 0.75e^{-6y} + 0.05cos 10πx - 0.7)`, clipped at `max_depth`, land (0) where below the 2 m land threshold; `x`,`y` = normalised cell-centre index coordinates, so independent of grid spacing. |
| `island` / `double_drake` | Flat basin carved with land (mask showcases). |
| `isomip_plus` | MISMIP+/ISOMIP+ analytic bedrock — see below. |
| `file` | NetCDF, pre-projected onto the model grid (`bathymetry_file`). |

**`isomip_plus`** is Asay-Davis et al. (2016, *GMD* **9**, 2471–2497)
Eqs. (1)–(4) with their Table 1 coefficients: a sixth-order polynomial
`Bx(x)` along flow plus a two-sided logistic trough `By(y)` across it
(`d_c = 500 m` deep, `w_c = 24 km` half-width, `f_c = 4 km` walls), clipped
at `z_b,deep`. Two knobs map onto it, and nothing is hard-coded:

- `max_depth` **is** the deep clip `−z_b,deep` ⇒ the protocol value is
  `max_depth = 720.0`.
- `x_origin` (m, default `0`) is the absolute MISMIP+ `x` of the model's
  WEST edge. `Bx` is written in the MISMIP+ frame with `x = 0` at the ice
  divide, while the ISOMIP+ *ocean* box is `320 ≤ x ≤ 800 km` (their
  Table 3 `x0`), so an ISOMIP+ run sets `x_origin = 320000.0` on a
  480 km-wide domain. Default `0` ⇒ every other `topo_config` is
  unaffected and bit-identical.

`By` is centred on the model's own domain width (`ny·dy`), which for the
prescribed `0 ≤ y ≤ 80 km` box is the paper's `Ly`. A bed the formula
places above sea level comes back as `b = 0`, i.e. land through the
ordinary `LAND_DEPTH_THRESHOLD` path — never a negative depth. The
protocol's **minimum water column** (their §3.1.5, value left to the
modeller) is NOT applied here: Roundabout takes their "mark the column
land" option, via `[ocean.cavity_dyn] h_min_cavity` acting on
`b − z_draft`. Gate: `test_ocean_topo_isomip_plus` (hand-evaluated `Bx`,
`By`, assembled bed, the deep clip, ghost fill and the `x_origin` shift).

### `[mpi]`

| Parameter | Default | Description |
|---|---|---|
| `px`, `py` | 1, 1 | MPI process grid dimensions (0 = auto-factor) |

`[ocean.mpi] poison_ghosts` sentinel-NaNs the exchange-covered ghost
bands at each outer-step start, so consuming an unexchanged ghost becomes
a loud NaN instead of a plausible number.

### `[logging]`

| Parameter | Default | Description |
|---|---|---|
| `log_level` | `"info"` | `debug`, `verbose`, `info`, `performance`, `warning`, `error` |
| `status_interval` | 0.0 | Status print cadence (in `time_unit`; 0 = every 100 steps) |

Set `log_level = "verbose"` for detailed setup messages in addition to the
startup summary. Warnings remain visible at the default `info` level.

### Example

Abridged from the canonical MOM6-reference double gyre
(`validation_examples/ocean/double_gyre/double_gyre_mom6.toml`), which runs
stable past day 580 on a single V100:

```toml
[sim]
  sim_type = "ocean"

[grid]
  nx = 44
  ny = 40
  nghost = 3  # dx/dy are DERIVED from [ocean.grid] degrees

[ocean.grid]
  axis_units = "degrees"
  len_lon = 22.0
  len_lat = 20.0
  rad_earth = 6.378e6

[time]
  t_end = 10.0
  time_unit = "day"
  dt_fixed = 1200.0

[physics]
  coriolis_f = 9.4e-5

[nonhydrostatic]
  nz_layers = 2  # the gprime PGF below is NK=2-only

[ocean.topo]
  topo_config = "spoon"
  max_depth = 2000.0
  edge_depth = 100.0
  slope_scale = 400000.0
  wind_config = "2gyre"
  taux_magnitude = 0.1
  coriolis_beta = 1.76e-11

[ocean.coriolis]
  form = "sadourny_energy"

[ocean.pgf]
  form = "gprime"
  gprime_gfs = 0.98
  gprime_gint = 0.0098
  maxvel = 6.0

[ocean.bdrag]
  form = "linear"
  r = 2.5e-5
  hbbl = 10.0
  bg_vel = 0.1

[ocean.hvisc]
  nu_h = 10000.0
  smag_ah = true
  lateral_closure = "smagorinsky"
  c_smag = 0.15

[ocean.bt]
  auto_n_inner = true
  cfl_bt_safety = 0.65
  bebt = 0.2

[vcoord]
  vcoord_type = "zstar_full"
  zstar_h_surf_target = 1000.0
  zstar_h_min = 1.5e-4

[ocean.diag]
  enabled = true
  filename = "double_gyre"
  dt_out = 1.0  # one frame per day (time_unit = "day")

[logging]
  log_level = "info"
  status_interval = 1.0
```

## 8. Key Design Decisions

| Decision | Choice | Rationale |
|---|---|---|
| Language | Fortran | Numerical performance, scientific community familiarity |
| GPU strategy | `do concurrent` + OpenACC | Single source for GPU, multicore, serial; no vendor lock-in |
| Reductions | `do concurrent ... reduce(...)` | F2023; the checksum probe alone uses `!$acc parallel loop` (`transfer()`) |
| GPU data | `!$acc enter/exit data`, `!$acc update` | Portable across OpenACC-capable compilers; inert elsewhere. `!$omp target` is used for the same effect where AMD/Intel portability matters |
| Compilers | NVHPC, gfortran, ifx, Cray ftn | Mixed-hardware HPC portability |
| Spatial scheme | Continuity-PPM + PV-conserving Coriolis on an Arakawa C-grid | MOM6-style; eddy-resolving-ready |
| Continuity | Transport equation, thickness prognostic | No Poisson constraint, no FFT projection; frees the vertical coordinate for ALE |
| Time scheme | Split-explicit RK2 with a sub-cycled barotropic fast loop | Outer `Δt` set by advective CFL, not gravity waves; no global solves |
| Vertical coordinate | ALE (Lagrangian-then-remap) | One remap path serves every `VCOORD_*` family |
| Data layout | SoA, `(nx, ny, nz)` | Coalesced GPU memory access on the first index |
| MPI | Routed through `pic_mpi_lib` only | Lint-enforced (`tools/no_mpi_in_rdb.sh`); never `use mpi` / `use mpi_f08` directly |
| Comm backend | One implementation in `src/comm/` | No stub twin; pic-mpi picks MPI vs its serial backend (`PIC_ENABLE_MPI`). Call sites must not reach point-to-point at one rank — see the `!!` header of `src/comm/rdb_ocean_halo.F90` |
| I/O strategy | Per-rank files + offline merge (`tools/merge_output.py`), or a dedicated rank per node that gathers and writes one file (`[output] use_io_server`) | Neither makes the solver wait for a collective write |
| Build system | CMake | Multi-configuration support, industry standard |
| Configuration | TOML (toml-f), schema-validated | One strict schema validates every key, range and enum; the schema generates `docs/generated_nml_knobs.md` |
| Dependencies | `pic`, `pic-mpi`, `test-drive`, NetCDF-Fortran; optional LLNL Caliper (`RDB_ENABLE_CALIPER`, found or fetched) | Reuse tested types, MPI wrappers, testing; cross-rank profiles |
