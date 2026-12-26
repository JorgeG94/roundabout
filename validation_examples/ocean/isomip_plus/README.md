# ISOMIP+ — Ocean0, Ocean1, Ocean2

Configurations for the ocean-only experiments of

> Asay-Davis, X. S., Cornford, S. L., Durand, G., Galton-Fenzi, B. K.,
> Gladstone, R. M., Gudmundsson, G. H., Hattermann, T., Holland, D. M.,
> Holland, D., Holland, P. R., Martin, D. F., Mathiot, P., Pattyn, F. and
> Seroussi, H. (2016), **"Experimental design for three interrelated
> marine ice sheet and ocean model intercomparison projects: MISMIP v. 3
> (MISMIP+), ISOMIP v. 2 (ISOMIP+) and MISOMIP v. 1 (MISOMIP1)"**,
> *Geoscientific Model Development* **9**, 2471–2497,
> doi:[10.5194/gmd-9-2471-2016](https://doi.org/10.5194/gmd-9-2471-2016).

Every section, equation and table number below refers to that paper.

**These are configuration deliverables, not validated results.** They pass
`validate_config`, they run, and the parameter mapping is auditable
row-by-row. They have NOT been spun up, and nothing here has been tuned to
a melt rate — the shipped `gamma_t` is the protocol's *starting guess*
(Sect. 3.2.1), not a calibrated value. The blockers to a publishable
Ocean0 are listed at the bottom.

| File | Init | Far-field restoring | Draft | Duration |
|---|---|---|---|---|
| `ocean0.toml` | WARM | WARM | ISOMIP+ file | 1 yr |
| `ocean1.toml` | COLD | WARM | ISOMIP+ file | 20 yr |
| `ocean2.toml` | WARM | COLD | ISOMIP+ file (Ocean2 / retreated) | 20 yr |
| `ocean0_idealised_draft.toml` | WARM | WARM | **analytic** — runs today, no download | 1 yr |
| `ocean0_idealised_zfixed.toml` | WARM | WARM | **analytic**, `vcoord_type="z_fixed"` + `zfixed_closed_faces` — runs today, no download | 30 d (the z\_fixed measurement horizon; protocol default is 1 yr) |
| `ocean0_ice_free_zfixed.toml` | — | — | ISOMIP+ bed/trough only, no ice shelf — the cheapest closed-faces-vs-open check | 2 d |

**Under an ice-shelf cavity, `z_fixed` is the only z-like coordinate this
build accepts** (`sigma` is also legal; every other `VCOORD_*` family is
refused at configure over a rigid top) — see `docs/CLOSURE_MATRIX.md`'s
`Z-fixed (gprime)` row and the header of `src/core/ocean/state/rdb_ocean_cavity.F90`. The `*_zfixed`
files above are the z\_fixed twins of `ocean0_idealised_draft.toml`; see
"v0.1.0 release validation" at the bottom for measured numbers.

---

## Where to get the geometry

The bedrock is analytic and ships in the model
(`[ocean.topo] topo_config = "isomip_plus"`, their Eqs. 1–4 + Table 1).
**The ice draft is not.** Sect. 3.1.1:

> "Because the ice-draft topography is derived from ice-sheet model
> results, it cannot be described by an analytic function. Instead, both
> the topography used for Ocean0–2 and the snapshots used to produce the
> dynamic topography for Ocean3–4 come from MISMIP+ BISICLES results, and
> are available in NetCDF format for download (Cornford and Asay-Davis,
> 2016)."

That citation is the paper's own data reference for the MISMIP+/ISOMIP+
geometry; follow it from the article's reference list
(doi:[10.5194/gmd-9-2471-2016](https://doi.org/10.5194/gmd-9-2471-2016)),
which is the authoritative pointer. Ocean0 and Ocean1 use the **initial
steady state** of MISMIP+ Ice1; Ocean2 uses the state at the **end of
Ice1r** (Sect. 3.2.3) — two different files.

**You must regrid it.** The protocol ships the geometry on a uniform 1 km
grid and says participants "are expected to interpolate the ice-sheet
topography to the ocean grid as part of whatever processing is required to
make the data ocean-model friendly" (Sect. 3.1.1). Roundabout's reader does
**no** horizontal interpolation — same rule as `bathymetry_file` and
`[ocean.zinit] file`. Apply the calving criterion (`H_calve = 100 m`,
Sect. 3.1.2) during that processing, as the paper instructs, because the
shipped file deliberately has it *not* applied.

The regridded file must satisfy the reader's contract:

* variable `iceDraft`, **rank 3**, declared `(time, y, x)` in CDL / C /
  Python (equivalently `(x, y, t)` in Fortran storage order) — this is
  already the ISOMIP+ file's own layout;
* a `time` coordinate variable; **record 1** is read and never re-read;
* horizontal extents `240 × 40`, matching `[grid] nx/ny`;
* values are the **elevation** `z_d ≤ 0`, which is why the inputs say
  `draft_sign = "elevation"`. Roundabout's `z_draft` is a DEPTH, positive
  down, so the reader negates. Getting this backwards is a fail-loud error
  (the non-negativity guard), never a silent 1000 m mistake.

---

## The protocol parameter map

"exact" = the protocol number reaches the kernel unchanged.
"approximated" = a defensible mapping onto a different-but-equivalent
knob, stated. "NOT AVAILABLE" = this build cannot express it.

### Domain and discretisation

| Protocol | Value | Roundabout knob | Status |
|---|---|---|---|
| `x0` (Table 3) | 320 km | `[ocean.topo] x_origin = 320000.0` | exact |
| `Lx`, `Ly` (Table 3) | 480 km × 80 km | `[grid] nx=240, ny=40, dx=dy=2000` | exact |
| `Δx = Δy` (Table 4) | 2 km | `[grid] dx/dy` | exact |
| Vertical layers (Sect. 3.1.5) | 36, distribution free | `[nonhydrostatic] nz_layers = 36`, `[vcoord] vcoord_type="sigma"` | exact (sigma is a legal "distribution at the modeller's discretion") |
| Bedrock (Eqs. 1–4, Table 1) | `B0 −150`, `B2 −728.8`, `B4 343.91`, `B6 −50.57`, `x̄ 300 km`, `d_c 500 m`, `f_c 4 km`, `w_c 24 km`, `z_b,deep −720 m` | `[ocean.topo] topo_config="isomip_plus"`, `max_depth = 720.0` | exact (named constants in `rdb_ocean_state`, gated by `test_ocean_topo_isomip_plus`) |
| Ice draft | BISICLES NetCDF | `[ocean.cavity_dyn] draft_config="file"` | exact **once regridded** — see above. `ocean0_idealised_draft.toml` substitutes an approximation. |
| `x_calve` (Table 1 / Sect. 3.1.1) | 640 km | implicit in the file; `draft_x1 = 320000.0` (model x) in the idealised variant | exact / approximated |
| `H_calve` (Sect. 3.1.2) | 100 m (draft above ≈ −90 m) | applied during the offline regrid | **offline** — not a model knob |
| Minimum ocean column (Sect. 3.1.5) | value left to the modeller | `[ocean.cavity_dyn] h_min_cavity = 20.0` | exact-by-construction. The protocol offers two options — modify the topography, or "remove the column from the ocean (i.e. mark it as 'land')". Roundabout takes the second: `b − z_draft < h_min_cavity` ⇒ the column goes through the ordinary `seed_wet_mask_impl` land path (metric-zeroed walls, finite held land state). There is deliberately **no thin film** under grounded ice. |
| Latitude / Coriolis (Sect. 3.1.1) | f-plane at 75° S | `[physics] coriolis_f = -1.409e-4`, `[ocean.topo] coriolis_beta = 0.0` | exact (`−2Ω sin 75° = −1.4089e-4`) |

### Forcing and boundaries

| Protocol | Value | Roundabout knob | Status |
|---|---|---|---|
| Surface forcing (Sect. 3.1.3) | none | `wind_stress_x/y = 0`, no `[ocean.restore]`, no `q_heat`/`q_salt`, `sw_pen_frac = 0` | exact (and the melt path *refuses* a non-zero wind fail-loud, so this cannot drift) |
| Restoring region (Table 3) | `x_r0 = 790 km`, `x_r1 = 800 km` | `[ocean.bc]` `east = "sponge"`, `sponge_width = 5` (= 10 km / 2 km) | exact |
| `γ0` (Table 3) | 10 day⁻¹ (τ = 0.1 day) | `[ocean.bc] sponge_strength = 1.1574074e-4` 1/s | exact |
| `γ(x)` shape (Eq. 20) | linear from 0 at `x_r0` to `γ0` at `x_r1` | `[ocean.sponge] ramp = "linear"` | exact at cell centres — `(band − d − 0.5)/band` IS Eq. (20) evaluated at the cell centre when the band spans `[x_r0, x_r1]` |
| Restoring tendency (Eqs. 18–19) | `∂T/∂t = −γ(x)(T − T_res(z))`, S twin | `[ocean.sponge] enable, target_source="linear_z", relax_tracers=true, relax_uv=false` | exact — with one deliberate divergence: the discrete step is the EXACT exponential `φ ← φ·e^(−γΔt) + φ_ref(1−e^(−γΔt))` rather than a first-order Euler/backward-Euler step, which is the same ODE solved better |
| `T_res(z)`, `S_res(z)` (Eqs. 21–22) | linear from surface to `z_b,deep = −720 m` | `[ocean.sponge] lin_t_ref/lin_dt_dz/lin_s_ref/lin_ds_dz`, **re-evaluated on the live layer geometry every outer step** | exact. **Eq. (22) as printed has a typo** — `S_res(z) = S0 + (S_bot − T0)·z/z_b,deep` must be `(S_bot − S0)`. Signs: z is positive UP here, so WARM `dT/dz = −(1.0 − (−1.9))/720 = −4.0277778e-3` (WARM is thermally *unstable*, stabilised by salt) and `dS/dz = −(34.7 − 33.8)/720 = −1.25e-3`; COLD `dT/dz = 0`, `dS/dz = −(34.55 − 33.8)/720 = −1.0416667e-3`. |
| Lateral BCs (Sect. 3.1.4) | **no-slip** at all walls | `[ocean.bc] west/south/north = "wall"` | **NOT AVAILABLE** — Roundabout's static land mask is FREE-SLIP by construction (it zeroes the face metrics). The paper itself notes "free-slip or open boundary conditions may be more physically justifiable but no-slip boundary conditions are likely to be supported by the largest number of models", and asks that a different choice be noted. This is that note. |
| Melting/drag on vertical ice faces (Sect. 3.1.4) | none | none | exact (not implemented, which is what the protocol asks for) |
| Initial state (Sect. 3.1.4) | at rest, horizontally uniform T/S | `[ocean.zinit] source="linear"` (+ zero velocity seed) | exact. The zinit "linear" source evaluates `T(z)`/`S(z)` at each layer centre's TRUE GEOPOTENTIAL depth measured through the draft, so the isopycnals are flat in z under a tilted lid — `[tracer] T_init_surface` would lay the profile out along the tilted sigma coordinate and would NOT be a state of rest. |

### Physics

| Protocol | Value | Roundabout knob | Status |
|---|---|---|---|
| EOS (Eq. 23, Table 4) | `ρ = ρ_ref[1 − α_lin(T−T_ref) + β_lin(S−S_ref)]`, `ρ_ref 1027.51`, `T_ref −1`, `S_ref 34.2`, `α_lin 3.733e-5`, `β_lin 7.843e-4` | `[ocean.eos]` `eos = "linear"`; `[ocean.ic]` `rho_0 = 1027.51`, `T_ref = -1.0`, `S_ref = 34.2`, `alpha_T = 3.8356948e-2`, `beta_S = 8.0587609e-1` | exact. **Units trap:** Roundabout's `alpha_T`/`beta_S` are DIMENSIONAL (kg m⁻³ per unit) while the protocol's are FRACTIONAL (they multiply `ρ_ref` inside the bracket). `alpha_T = ρ_ref·α_lin`, `beta_S = ρ_ref·β_lin`. Feeding the fractional numbers in directly under-states the density response ~1000× and looks like a plausible weak run. |
| Liquidus (Eq. 25, Table 4) | `λ1 −0.0573`, `λ2 0.0832`, `λ3 −7.53e-8` | `[ocean.eos] tfreeze_set = "isomip"` | exact (named set; the default `"seaice"` SIS2 set is ~0.03 °C away, enough to flip the SIGN of melt over a 0.03 °C band) |
| Melt formulation (Sect. 3.1.8, Eqs. 24–27) | three-equation, constant `Γ_T`/`Γ_S` | `[ocean.cavity_melt] exchange_law="const_gamma"` | exact |
| `Γ_T` (Sect. 3.2.1) | starting guess 2.2e-2, **to be tuned** to ⟨m_w⟩ = 30 ± 2 m a⁻¹ | `gamma_t = 2.2e-2` | exact as the starting guess; **NOT tuned** (that is the Ocean0 calibration, Eq. 37, and needs a converged run) |
| `Γ_S = Γ_T/35` (Table 4) | derived | `gamma_s = -1.0` ⇒ derived | exact |
| `C_D,top`, `C_D,bot` (Table 4) | 2.5e-3 each | `[ocean.tdrag] cd`, `[ocean.bdrag] cd` (+ `[ocean.cavity_melt] cdrag_top`, which must agree — fail-loud) | exact |
| `u_tidal` (Table 4) | 0.01 m s⁻¹, melt `u*` only, never the drag | `[ocean.cavity_melt] u_tide = 1.0e-2` | exact (the kernel documents the same separation) |
| `κ_i` (Table 4) | 0 (perfectly insulating) | `ice_conduction = "insulating"` | exact |
| `c_w`, `L` (Table 4) | 3974, 3.34e5 | model constants | exact |
| `ρ_fw`, `ρ_sw` (Table 4) | 1000, 1028 | model constants / `rho_ice` | approximated — the load uses the Boussinesq-isostatic `ρ_0·g·z_draft`, which is what ISOMIP+ prescribes for models that take a draft rather than a pressure ("the pressure can be derived from the ice draft as `p_zd = −ρ_sw g z_d`", Sect. 3.1.1) |
| `ν_H` (Table 4) | 6.0 m² s⁻¹ harmonic | `[ocean.hvisc] nu_h = 6.0`, `nu_4 = 0.0`, no flow-aware closure | exact |
| `κ_H` (Table 4) | 1.0 m² s⁻¹ harmonic | `[ocean.hdiff] kappa_h = 1.0` | exact |
| `ν_stab`, `κ_stab` (Table 4) | 1e-3, 5e-5 m² s⁻¹, **constant** | `[ocean.vmix]` `use_closure = true`, `use_kpp = false`, `pp81_nu0 = 0.0`, `pp81_nu_bg = 1.0e-3`, `pp81_kappa_bg = 5.0e-5` | exact. PP81 with `nu0 = 0` degenerates to `kv ≡ nu_bg`, `kt ≡ ks ≡ kappa_bg` at every interface with no Richardson dependence left — i.e. exactly the protocol's constant-coefficient harmonic vertical mixing. KPP is off deliberately: a boundary-layer scheme is a different experiment (Sect. 3.1.6 allows it but asks that it be documented; this is the COM choice). |
| `ν_unstab`, `κ_unstab` (Table 4) | 0.1 m² s⁻¹ when stratification is unstable | `[ocean.conv]` `enable = true`, `kd_conv = 0.1`, `prandtl_conv = 1.0`, `n2_thresh = 0.0` | exact (`prandtl_conv = 1` ⇒ `Kv_conv = Kd_conv = 0.1`; the trigger is `N² < 0`) |
| Virtual vs volume melt flux (Eqs. 28–33) | either, documented | `[ocean.cavity_melt] freshwater = "virtual"` (default, what these files use) or `"mass"` | **BOTH AVAILABLE.** `"mass"` is the real volume flux: `dh = m·dt/ρ₀` on the top layer with `d(hS) = dh·s_ice`, `d(hT) = dh·T_b`. These inputs stay on `"virtual"` so the shipped configuration is unchanged; flip the one key for the volume form |
| Evaporative mass removal (Eqs. 34–36) | needed only for a VOLUME-flux model | `[ocean.cavity_melt] volume_compensation = "uniform_open_ocean"` | **AVAILABLE but NOT the protocol's choice for Ocean0-2.** Sect. 3.1.3 leaves the restored configurations uncompensated — their only seam is a restoring band that moves no volume — and allows compensation for the closed Ocean3/4. The knob is a uniform per-unit-area removal over the uncovered wet cells, each parcel carrying that cell's own `T`/`S`; it is NOT the protocol's evaporation field. Default `"none"` |

### Not prescribed by the protocol

| Choice | Value | Why |
|---|---|---|
| Outer time split | `pred_corr` (the default) | The protocol says nothing about the time split. `pred_corr` is the model default and has the better internal-wave behaviour. |
| `dt` | 300 s | Not prescribed ("time discretisation: e.g. ... explicit"). 300 s keeps MaxCFL ≈ 0.016 on the 1-day check with 36 sigma layers over a column that thins to ~25 m near the grounding line. |
| Barotropic substeps | `auto_n_inner = true` | Derived from the gravity-wave CFL at configure (28 substeps at 720 m). |
| PGF | `fv_mom6` + `p_top_in_bc` | Required by the cavity: the only form with an injectable top boundary condition, without which a varying draft is not represented. |
| `far_field_depth` | 10 m | Sect. 3.1.8 explicitly leaves the method to the modeller and asks it be documented: this samples a fixed 10 **metres** below the ice base, thickness-weighted with a partial last layer — never "layer nz", because that would make the melt rate a function of the vertical coordinate's cell thickness. |

---

## Running them

```bash
# needs no data:
./build/rdb validation_examples/ocean/isomip_plus/ocean0_idealised_draft.toml

# needs the regridded geometry next to the input (or an absolute
# draft_file path):
./build/rdb validation_examples/ocean/isomip_plus/ocean0.toml
```

`t_end` in each file is the **protocol** duration (1 yr for Ocean0, exactly
20 yr for Ocean1/Ocean2). For a smoke test, shorten it.

### The idealised draft

`ocean0_idealised_draft.toml` replaces the data file with a linear-in-x
draft anchored on the only two draft numbers the paper prints:

* the steady-state grounding line crosses the trough centreline at
  `x = 450 ± 10 km` (Sect. 2.1);
* the calving front is at `x = 640 km`, where ice thinner than
  `H_calve = 100 m` — "equivalent to an ice draft above ∼ −90 m"
  (Sect. 3.1.2) — has been removed.

A straight line through (450 km, 600 m) and (640 km, 90 m) gives
`d(draft)/dx = −2.6842e-3`, anchored at 975.79 m at `x = 310 km` of paper
x (10 km west of the model domain, so the ghost columns are iced rather
than stepping to open water at the wall). West of the grounding line the
formula is deeper than the bed, so those columns ground through
`h_min_cavity` and become land — which is what "grounded ice sheet" means
here. Measured at configure: the trough-centre grounding line lands at
`x = 449 km`, the draft at the calving front is exactly 90.0 m, and 3778
of 9600 interior columns (39.4 %) ground.

It is an **approximation of the shape, not of the ice sheet**: the real
draft varies in y, has a lateral shear margin, and is not linear in x. Use
it to exercise the configuration, never to produce an ISOMIP+ number.

### Measured 1-day checks (gfortran 15.1 Release, single rank, 2026-09-20)

`dt = 300 s`, 288 steps. `Salt`/`Temp` are the domain means from the
`[stats]` line.

| Case | En (day 1) | MaxCFL | Salt | Temp |
|---|---|---|---|---|
| `ocean0_idealised_draft` | 1.793E-06 | 0.0124 | 34.275 | −0.370 |
| `ocean0` (file draft) | 1.793E-06 | 0.0124 | 34.275 | −0.370 |
| `ocean1` (COLD → WARM) | 3.181E-06 | 0.0134 | 34.199 | −1.834 |
| `ocean2` (WARM → COLD) | 3.460E-06 | 0.0124 | 34.271 | −0.436 |

Ocean1 warms (−1.838 → −1.834 over the second half-day) and Ocean2 cools
(−0.431 → −0.436): the far field is pulling each toward a water mass it
did not start in, which is the property `target_source = "linear_z"`
exists for and which `target_source = "ic"` cannot express at all.

**Cross-toolchain.** The same three runs on the GPU build (nvfortran
26.5, `-stdpar=gpu`, `cc70`, one Tesla V100-DGXS) reproduce **every
printed digit** of the gfortran answers above — En, MaxCFL, Mass, Salt
and Temp, at day 0.5 and day 1, for `ocean0`, `ocean1` and
`ocean0_idealised_draft` alike — in 5.3–8.2 s instead of 149–181 s. That
covers the two new device-side code paths this configuration exercises:
the per-outer-step `linear_z` sponge-target refresh, and the cavity
draft read from NetCDF and sign-normalised on the host before the map.

`ocean0` and `ocean0_idealised_draft` agree to every printed digit because
the file used for that check was generated from the same analytic formula
— which is also an end-to-end confirmation that the NetCDF reader plus the
`draft_sign = "elevation"` negation reproduce the analytic setter exactly
on the interior.

---

## Blockers for a publishable Ocean0

Listed rather than worked around. The first is decisive on its own.

1. **CLOSED — the meltwater can now carry MASS.** `[ocean.cavity_melt]
   freshwater = "mass"` makes the meltwater a real Boussinesq volume
   source on the top layer (`dh = m·dt/ρ₀`, `d(hS) = dh·s_ice`,
   `d(hT) = dh·T_b`), with the virtual salt flux retained in `Q_salt`
   only as the `B_0` buoyancy forcing KPP/EPBL read and removed again
   from the tracer in the same stage.  Mass is a tracked budget source,
   so all three console residuals still sit at round-off at every step.
   **These inputs stay on the `"virtual"` default**, so they are
   unchanged; flip the one key for the volume form, and add
   `volume_compensation = "uniform_open_ocean"` if the sea-level rise of
   a closed box matters for the horizon you are running (ISOMIP+ itself
   leaves Ocean0-2 uncompensated).  What remains open is the TUNING
   (blocker 3): the mass form changes the answer, so `Γ_T` must be
   re-searched against it, not inherited from a virtual-salt run.
2. **Under-ice `u*` is not seen by the boundary-layer scheme.** The
   ice-shelf top drag publishes `stress_top`, but KPP/EPBL do not consume
   it. These inputs run with KPP off (the protocol prescribes constant
   vertical coefficients), so it is inert *here* — but a TYP-style
   configuration with a boundary-layer scheme would be missing the shear
   that drives sub-ice mixing.
3. **`Γ_T` is untuned.** Sect. 3.2.1 makes Ocean0 the calibration
   experiment: `Γ_T` must be searched until `⟨m_w⟩ = 30 ± 2 m a⁻¹` over
   `z_b < −300 m` and the final 6 months (Eq. 37). POP2x needed
   `Γ_T ≈ 0.11`, five times the starting guess shipped here. Nothing in
   this directory is tuned to a melt rate, deliberately.
4. **No-slip walls are NOT AVAILABLE** (Sect. 3.1.4). The static land mask
   is free-slip. The paper anticipates this and asks that it be noted.
5. **DECISIVE — the σ pressure-gradient truncation over the ISOMIP+ BED
   kills the run at day 3.2.** `ocean0_idealised_draft.toml` runs cleanly
   for one simulated day (all the stability suite used to exercise), and
   then aborts between day 3 and 4 on the melt driver's non-finite guard.
   **The melt solver is the detector, not the site.**

   The ISOMIP+ channel-wall term (their Eq. 4, `d_c = 500 m`,
   `f_c = 4 km`) has a maximum bed slope of `d_c/(4 f_c) = 62.5 m km⁻¹`,
   i.e. **122 m per 2 km cell**. At the trough sidewall a 23.1 m water
   column therefore sits beside a 145.5 m one across a single face —
   stiffness `rx0 = |ΔH|/(H_a+H_b) = 0.726`, **3.6× the classical
   Beckmann & Haidvogel (1993) σ bound of 0.2**, with 168 wet-wet faces
   over it. Under σ both columns get the same 36 layers, so their `K`-th
   interfaces are offset by up to `Δe = 122 m`, and the derived
   truncation `a_peak = N²Δe³/(6·dx·H̄)` (see
   `../ice_shelf_cavity/README.md`) reads **`1.48E-05 m s⁻²`** there —
   **3 958×** the sloping-lid case's `3.73E-09`, and `U = a/|f| = 10.5 cm
   s⁻¹` of spurious geostrophic flow. That spins the sidewall row up on a
   ~1-day e-folding, hits `[ocean.pgf] maxvel` at step 907, drives
   `bt_eta` to **−36.8 m in a ≤ 23 m column** at step 909, and produces a
   **negative `h_layer` (−0.710 m)** at step 910.

   It is **not** melt, the freshwater form, the explicit top/bottom drag,
   the sponge, the calving front, convective adjustment, `Γ_T`, the
   barotropic substep count or the outer split — each was substituted and
   each is inert (melt off merely moves the failure to day 3.6). It IS the
   stratified σ PGF error and nothing else: with **uniform density** the
   identical geometry holds `En = 8.5E-22` — machine zero — for 7 days,
   `nz = 12/18/36/72` all fail within 0.2 day of each other (the
   truncation is `nz`-independent, as derived), and a **flat lid** over the
   same bed still fails, so the dominant tilted boundary is the BED, not
   the ice base.

   **No protocol-compatible knob fixes it, and the palliatives are worse
   than the crash.** `h_min_cavity` 25/30/50 m → day 7.6/11.2/19.8;
   `nu_h` 20/60 → day 14.2/25.2. Only `nu_h = 600` (100× Table 4, so not
   ISOMIP+ any more) and `dt = 75 s` reach 30 days, and both do it by
   letting the spurious mode SATURATE — at `En = 1.4E-04` and `9.4E-04`
   respectively, i.e. 1.7 and 4.3 cm s⁻¹ rms against a real cavity
   circulation of a few cm s⁻¹. **These inputs are therefore left
   unchanged**: converting a loud crash into a quiet wrong answer is not
   a fix. The fix is Phase 6 (the sloping-coordinate PGF corrections).
   `ocean_stability_audit` now WARNS at configure with the computed `rx0`.
   Full write-up: `design/cavity_rest_growth_diagnosis.md`
   §"ISOMIP+ Ocean0 idealised: day-3 blow-up" in the prototypes repo.
6. **The sloping-lid resting-state growth mode.**
   See `../ice_shelf_cavity/README.md`: a resting stratified cavity under a
   sloping lid holds the derived PGF-truncation plateau for ~20 days and
   then leaves it on a ~3.2-day e-folding before saturating. The truncation,
   the same term as (5) and 4 000× weaker there, only starts it. The growth
   is controlled by how the vertical remap treats the top and bottom cells,
   and `[vcoord] remap_boundary_extrap = true` with `pred_corr` stops it in
   that case. The four sigma inputs here (`ocean0_idealised_draft.toml`,
   `ocean0.toml`, `ocean1.toml`, `ocean2.toml`) do not set the knob, and it
   is untested on them. It is not known to help with (5).
7. **No-slip walls (4), the untuned `Γ_T` (3) and the σ PGF truncation
   over the bed (5) are the remaining blockers, and (5) is decisive.** (6)
   has a remedy that still has to be tried here. The
   grounded-cavity budget defect that used to be listed here is FIXED —
   see the next section — and so is the virtual-meltwater blocker (1).

These inputs are registered in
`tests/regression/stability_manifest.py` as
`isomip_plus_ocean0_idealised` (the idealised-draft file only; the three
file-backed ones need a download and stay out). It is a `forced` case run
for 1 simulated day at tier 1 and 100 steps at tier 2, asserting finite,
`conserve:{Mass,Salt,Heat}` at `1e-11` and the CFL guards — deliberately
NOT a melt-rate or a rest-state gate, because neither is meaningful until
the tuning blocker (3) and the σ truncation over the bed (5) are closed. It is carried for the conservation assertion above
everything else: 39.4 % of its interior columns ground, the largest
grounded fraction anywhere in the corpus.

---

## Grounded columns and the budget (FIXED)

A column whose ice draft meets the bed (`b − z_draft < [ocean.cavity_dyn]
h_min_cavity`) is LAND, through the same `seed_wet_mask_impl` the
bathymetry uses. 3778 of this case's 9600 interior columns (39.4 %) are.

Until 2026-09-20 such a column was seeded wrong, and the console said so:

```
Mass : 1.277811397E+16  Error -5.005E-14
Salt : 4.379651448E+17  Error  6.088E-01  out 1.732E+06  src -4.348E+12
Heat :-4.723233226E+15  Error -7.994E-02  out 5.593E+06  src -1.062E+13
```

61 % of the initial salt content, appearing as a step change between step 0
and step 1 and then flat. **It was a real defect, not a baseline artefact.**
(Tracers were stored as content `hTr = h*c` at the time; they are concentrations now.)
A grounded column's water column `b − z_draft` is NEGATIVE — −314 m on
average here — so its seeded `h_layer` was negative, and the land tracer
hold `val = hTr/max(h_old, H_VANISHED); hTr = val*H_VANISHED` is an exact
algebraic identity for `h_old ≤ H_VANISHED`: it left a FULL-COLUMN `hTr`
beside a thickness floored to `1.5e-4 m`. The budget latch integrated that;
the first ALE regrid discarded it (a land layer sits AT the vanish marker,
so the remap's `h > H_FLOOR` gate is false and it writes `hTr = 0`).

That also explains the shape of the numbers: the offset scaled with the
grounded columns' summed DEPTH DEFICIT `Σ(z_draft − b)`, not their area,
which is why 39.4 % and 14 % grounded gave 6.09E-01 and 1.87E-02 rather
than anything proportional to the fraction.

A land T-cell now holds `h_layer = H_VANISHED` and `c = 0` — the state
every vanished-gated operator already holds it at — and a grounded column's
barotropic datum is `0` rather than a negative water column. The same run
today:

```
Mass : 1.277811397E+16  Error -5.255E-14
Salt : 4.379651448E+17  Error -5.242E-14  out 1.732E+06  src -4.348E+12
Heat :-4.723233226E+15  Error  6.544E-14  out 5.593E+06  src -1.062E+13
```

The day-1 totals are unchanged to every printed digit: no wet cell was ever
affected (verified bitwise — `tests/test_ocean_cavity_grounded_budget.F90`
runs the same 64 cells as grounded ice and as ordinary island land and
finds every wet column identical). What moved is the step-0 latch, which
was the thing that was wrong.

The contracts are in `ocean_state_seed_land_cells` (the land state) and the header
of `src/core/ocean/state/rdb_ocean_cavity.F90` (the cavity datum); the gate is
`tests/test_ocean_cavity_grounded_budget.F90`, which holds all three
relative residuals at `1e-12` for 20 steps of the full split solver, with
melt off and with melt on.

---

## v0.1.0 release validation (single GPU, z\_fixed, 2026-10-06)

> **Measured before the closed-face velocity remap was corrected.** The runs in this
> section set `zfixed_closed_faces = true`, and the old remap wore the currents down. None has been
> repeated yet.

Release-candidate check on `validate/isomip-plus` (based on
`fix/frhat-matrix-cites` @ `bee159376`), which carries three new
on-by-default closures relative to the numbers quoted earlier in this
file: `[ocean.vdiff] hvel_mom6` + `bbl_glue`, `[ocean.bt]
visc_rem_chain`, and `frhat_scheme = "hybrid"` gated to
`zfixed_closed_faces` (the compat-matrix fix that keeps HYBRID off every
non-filler coordinate). nvfortran 26.5, `-stdpar=gpu`, `cc70`, one Tesla
V100-DGXS (`CUDA_VISIBLE_DEVICES=2`), single rank. `ocean0.toml` /
`ocean1.toml` / `ocean2.toml` were **not** run: they `ERROR STOP 3` at
`--validate-only` on the missing `isomip_plus_geometry_2km.nc` /
`_ocean2_2km.nc` — the BISICLES regrid this README already says is a
manual, offline step (Sect. 3.1.1) — and neither the repo nor
`/home/jorge/nci/cdx/data/runs/` carries that file or a prior run of it.
Every `*_zfixed` input, which needs no download, passed
`--validate-only` and ran clean: no refusals, no `[nan-catch]`, no CFL
truncation.

### Ocean0, idealised draft, z\_fixed, melt ON (`ocean0_idealised_zfixed.toml`, 30 days, shipped input unmodified)

8640 steps in 207.4 s (6.91 s/simulated day; the input header's own prior
measurement was 6.2 s/day — the three new closures cost ~12 % here).

| day | En (m²/s²) | MaxCFL | melt mean / max / min (m yr⁻¹) | Mass Err | Salt Err | Heat Err |
|---|---|---|---|---|---|---|
| 1 | 2.628E-06 | 0.0019 | 3.90 / 8.58 / +1.01 | — | — | — |
| 5 | 9.072E-06 | 0.0240 | 5.77 / 37.81 / +0.84 | — | — | — |
| 10 | 8.692E-05 | 0.0479 | 6.64 / 41.40 / +0.69 | -1.93E-13 | 4.50E-13 | 4.94E-13 |
| 20 | 3.329E-04 | 0.0553 | 6.98 / 39.09 / +0.43 | -3.87E-13 | 9.00E-13 | 9.90E-13 |
| 30 | 4.121E-04 | 0.0570 | 7.11 / 37.94 / +0.38 | -5.80E-13 | 1.35E-12 | 1.49E-12 |

**Budgets are closed**: all three relative residuals grow smoothly from
round-off with no step jump, same signature the header already
documents. Domain-mean Temp cools −0.370 → −0.381 °C and Salt freshens
34.274 → 34.268 psu between day 1 and day 30 — the virtual melt
heat/salt flux is a net cooling, freshening forcing on the cavity, as
expected with no compensating surface source. 2584/10736 interior
columns sit under ice (the cavity footprint); melt is NaN outside it by
convention. Melt stays net positive everywhere after day 1 except brief,
small (≥ −0.43 m yr⁻¹) local refreezing patches from day ~13 on near the
grounding line, where the far-field sample runs coldest.

**The shipped input now starts balanced** (`trim_ic_for_p_surf = true`, 2026-11-18), so the
table above is the run WITHOUT that option. The reference-density ice load does not balance the
stratified column under the shelf, and the barotropic mode adjusts to the imbalance in the first
days (`En` 2.628E-06 at day 1). With the balanced start, same binary (beta 73eccdded, one V100):

| day | En (m²/s²) | MaxCFL | melt mean / max / min (m yr⁻¹) | Mass Err | Salt Err | Heat Err |
|---|---|---|---|---|---|---|
| 1 | 8.258E-08 | 0.0016 | 3.78 / 8.63 / +1.01 | -1.9E-14 | 2.0E-14 | -8.2E-14 |
| 5 | 8.109E-06 | 0.0245 | 5.74 / 39.16 / +0.84 | -9.6E-14 | 2.1E-14 | -4.1E-13 |
| 10 | 8.326E-05 | 0.0483 | 6.68 / 41.23 / +0.69 | -1.9E-13 | 1.5E-14 | -8.0E-13 |
| 20 | 3.417E-04 | 0.0590 | 7.06 / 39.62 / +0.43 | -3.9E-13 | -1.8E-15 | -1.5E-12 |
| 30 | 4.066E-04 | 0.0589 | 7.17 / 40.71 / +0.39 | -5.8E-13 | -2.1E-14 | -2.0E-12 |

The unbalanced control re-run alongside it gave `En` 4.040E-04 and a melt mean of 7.19 m yr⁻¹ at
day 30: the option removes the day-1 transient (32x in `En`) and changes the melt-driven state by
under 1 % from day 20.

**This does not match the numbers already printed in
`ocean0_idealised_zfixed.toml`'s own header** (`En` 2.304E-04 at day 30,
peaking the melt mean at 5.6-5.7 m yr⁻¹). That table is **stale**: it
predates several answer-changing fixes on this branch (the frhat-matrix
work and the compat-matrix cliff-geometry fix among them), not just the
three closures above, so the 1.8-34× / 10-25 % gap between it and the
numbers measured here is **not attributable to the new defaults** — it
is the age of the header, full stop.

The new-defaults effect, isolated by itself, is much smaller. An A/B
on the identical binary (same code as `bee159376`) with ONLY
`hvel_mom6`/`bbl_glue`/`visc_rem_chain`/`frhat_scheme` toggled —
everything else, including the age of the code, held fixed — measured
`En` 4.713E-04 (old: both groups `false`, `frhat_scheme="arithmetic"`)
vs 4.121E-04 (new, as shipped) at day 30, and mean melt 7.266 vs
7.111 m yr⁻¹: **the flip moves this case by −13 % in En and −2 % in
melt**, not by an order of magnitude. Logs:
`/home/jorge/nci/cdx/data/runs/v010_validation/isomip_ab/{old,new}/run.log`.
Budgets stay closed at the same round-off scale on both sides of the A/B
and against the header. The header's measured table should be refreshed
against the numbers above the next time that file is touched; see the
input header for a pointer to this section in the meantime, rather
than a second, divergent table.

**Against the protocol (Asay-Davis et al. 2016).** The design paper fixes
the melt-rate *target* (`⟨m_w⟩ = 30 ± 2 m yr⁻¹`, Sect. 3.2.1, Eq. 37) but
is an experimental-design paper, not an intercomparison-results paper —
it prints no target range for the barotropic or overturning
streamfunction, so there is nothing published to grade those against; a
spread would have to come from a later ISOMIP+ intercomparison paper,
not this one. On the melt rate: `gamma_t = 2.2e-2` here is explicitly the
protocol's **starting guess**, not a calibrated value (the README already
says so), and the day-30 mean of 7.1 m yr⁻¹ is correspondingly well below
30 ± 2. Scaling linearly with `Γ_T` (`St = √C_D·Γ_T`, so melt ∝ `Γ_T` to
first order) projects to `Γ_T ≈ 2.2e-2 × 30/7.1 ≈ 0.093`, close to the
POP2x calibration the README already cites (`Γ_T ≈ 0.11`, "five times the
starting guess") — consistent, not a precise prediction, since the
day-30 mean is still climbing and the geometry is the idealised linear
draft, not the file-backed one.

**Barotropic and overturning streamfunction (approximate).** Roundabout
has no native streamfunction diagnostic (`docs/REFERENCE.md`'s diag
catalog has no `psi`/`overturning` entry), so these are computed offline
in python3.10 (`numpy` + `netCDF4` only) from the `u`/`v` canonical
diagnostics the shipped input already writes daily (no input edit
needed) — `tmp_local_artifacts/isomip_streamfunctions.py` /
`isomip_summary.py` in this run. Depth integration uses the nominal
`z_fixed` layer thickness (`h_nominal = max_depth/nz = 20 m`) applied
uniformly to every layer; it does **not** account for the partial top/bed
cells or the `k_top`/`k_bot` live-layer masks, so these are
order-of-magnitude, not protocol-grade, numbers:

- **Barotropic** `ψ_B(x,y)` (depth-integrated transport, cumulative from
  the west wall): `max|ψ_B|` grows essentially monotonically over the
  30 days — 3.6E+03 m³/s (day 1) → 9.5E+04 (day 10) → 2.5E+05 (day 20) →
  4.0E+05 m³/s (day 30), i.e. **0.4 Sv** and still climbing at day 30, not
  equilibrated. Whether that is the melt-driven circulation or a slower
  barotropic adjustment/recirculation riding on top of it cannot be
  separated from this field alone.
- **Overturning** `ψ(x,z)` (channel-width-integrated transport,
  cumulative from the surface): grows to a **plateau** by day ~15 —
  3.1E+03 (day 1) → 6.7E+04 (day 10) → 1.3E+05 (day 20) → 1.2E+05 m³/s
  (day 30), i.e. **≈ 0.12-0.13 Sv**, flat to within 10 % from day 15 to
  day 30. This one reads as the quasi-steady melt-driven overturning cell
  the protocol's circulation figures (Sect. 4) are built to show.

Full daily series: `/home/jorge/nci/cdx/data/runs/v010_validation/isomip_plus/ocean0_idealised_zfixed/streamfunction_melt_summary.csv` (+ the 2-D fields in the sibling `.npz`); run log `run_melton_30d.log` in the same directory. The raw 453 MB daily 3-D diagnostic NetCDF was deleted after extracting these summaries to keep the run directory small.

### Ice-shelf cavity at rest, z\_fixed (`../ice_shelf_cavity/`)

| case | horizon | GPU En | outcome |
|---|---|---|---|
| `cavity_flat_lid_rest_zfixed.toml` | 30 d | `0.000E+00` at every daily sample | **bit-zero**, matching the gfortran gate — stays at rest |
| `cavity_sloping_lid_rest_zfixed.toml` | 30 d | day 10 `3.658E-05`, day 20 `8.099E-05`, day 30 `1.243E-04` | **does not stay at rest** — climbs to `|u|_rms ≈ 1.6 cm/s` by day 30, no NaN |

Both pass `--validate-only` and run clean (no refusals, no NaN, budgets
at `1e-15`-`1e-16` relative). The flat-lid result reproduces the
documented bit-zero claim on this toolchain. The sloping-lid result is
the file's **documented, known, un-fixed** defect — the z\_fixed
ice-base staircase truncation (Yung, Hallberg, Adcroft & Morrison 2026,
JAMES 18, e2025MS005645) that file's own header says needs that paper's
vanished-layer corrections, none of which are in this build; it is
deliberately **not** in `tests/regression/stability_manifest.py` for
that reason, and nothing here attempts to fix it (CAUTION note in the
task: don't patch physics here). The magnitude is in the same
neighbourhood as the file's gfortran re-measurement (`1.059E-04` at day
30, trimmed IC) — 1.03-1.7× higher depending on the day. Per the Ocean0
A/B above, a gap this size is consistent with the header simply being
older code rather than with the new defaults specifically; this file's
own A/B was not re-run, so that is not claimed as measured here, only as
the more likely reading given the Ocean0 case.

### `ocean0_ice_free_zfixed.toml` (bathymetry only, no ice shelf, 2 days — the cheapest closed-faces check)

GPU En stays flat and near round-off the whole 2 days: `7.4E-09` (day
0.25) → `7.0E-09` (day 1) → `8.4E-09` (day 2). The file's own header
(gfortran, predating the frhat/closed-faces fixes) measured a
monotonically **climbing** `8.1E-08 → 8.6E-07 → 2.7E-06` over the same
window with the knob on. On this release candidate the closed-face
z-level staircase case is not just bounded but effectively flat — two to
three orders of magnitude below the stale header numbers — which is the
direction the frhat-matrix fix (gating `frhat_scheme="hybrid"` to
`zfixed_closed_faces`) and `compute_gtot_faces` fix on this branch are
supposed to move it. Budgets closed at `~9e-14` relative. This gap is
attributed to those two named bug fixes specifically, not to the
`hvel_mom6`/`bbl_glue`/`visc_rem_chain` flip (this case does not exercise
the bottom-drag/viscous-remnant chain at all) — but this is one short
run, not a re-derivation of the file's own analysis.

### Bottom line for the release

No refusal, no NaN, no CFL truncation anywhere in this corpus under
`z_fixed` + the new defaults (`hvel_mom6`, `bbl_glue`, `visc_rem_chain`,
HYBRID frhat gated to closed faces). Isolated by A/B on Ocean0 (same
binary, only those knobs toggled), the new defaults themselves move this
case by −13 % in `En` and −2 % in mean melt at day 30 — a modest shift,
not the order-of-magnitude gap to the inputs' own stale header
tables, which predate this and other answer-changing fixes on this
branch. Budgets (mass/salt/heat) stay closed at round-off in every run,
melt included — the meltwater virtual flux is fully accounted for. The
two things this validation did **not** produce:
a tuned, protocol-comparable melt rate (`Γ_T` is deliberately the
starting guess, blocker 3 in "Blockers for a publishable Ocean0" above,
unchanged by this PR) and a file-backed Ocean0/1/2 run (blocker: the
BISICLES geometry file is not present and regridding it is an offline
step this task was told not to perform). Both are pre-existing, documented
limitations, not findings from this pass.
