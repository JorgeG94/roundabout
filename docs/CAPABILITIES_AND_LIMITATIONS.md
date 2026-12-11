# Roundabout — Capabilities and Limitations

A snapshot of what the solver can and cannot do today. Every "cannot" below is something the code does not do yet. It is not a promise that it never will. The roadmap (`ROADMAP_OCEAN.md`) lists the planned work, its scope tags and its validation criteria.

> **The code is the authority.** When this page and the source disagree, the source is right and this page is the bug.

*Last fully reconciled against the codebase: 2026-08-23 (coastal carve-out). The page was restructured on 2026-10-12. Only the statements listed in [section 17](#17-revision-notes) were re-checked against the source then. Everything else is as reconciled on 2026-08-23, plus the dated entries in the [archive](CAPABILITIES_ARCHIVE.md).*

**Scope note.** The `sim_type='coastal'` regime was split out into a separate repository. That regime was the A-grid HLL/HLLC path, the unstructured triangular (KNP central-upwind) backend, the semi-implicit (Casulli) free surface, the non-hydrostatic extension and the C/Python FFI. This tree is ocean-only. Nothing below describes those paths.

## Contents

- [1. What the model does today](#1-what-the-model-does-today)
- [2. Does the model fit my use case?](#2-does-the-model-fit-my-use-case)
- [3. Time stepping and the time-step limit](#3-time-stepping-and-the-time-step-limit)
- [4. Dynamical core](#4-dynamical-core)
- [5. Vertical coordinates](#5-vertical-coordinates)
- [6. Vertical mixing and eddy closures](#6-vertical-mixing-and-eddy-closures)
- [7. Horizontal grids and boundaries](#7-horizontal-grids-and-boundaries)
- [8. Surface forcing and tides](#8-surface-forcing-and-tides)
- [9. Sea ice](#9-sea-ice)
- [10. Ice-shelf cavities](#10-ice-shelf-cavities)
- [11. MPI and domain decomposition](#11-mpi-and-domain-decomposition)
- [12. GPU, compilers and performance](#12-gpu-compilers-and-performance)
- [13. Input, output, restart and initial conditions](#13-input-output-restart-and-initial-conditions)
- [14. Validation and conservation](#14-validation-and-conservation)
- [15. Open problems and the working envelope](#15-open-problems-and-the-working-envelope)
- [16. Data assimilation and machine learning](#16-data-assimilation-and-machine-learning)
- [17. Revision notes](#17-revision-notes)

## 1. What the model does today

- **One regime.** `sim_type='ocean'` is the only accepted value. It is a hydrostatic, Boussinesq ocean on a structured Arakawa C-grid.
- **Dynamics.** Layer thickness is a prognostic variable, moved by continuity-PPM transport. There is no Poisson solve. Momentum is vector-invariant, with a Sadourny PV-flux Coriolis term and a finite-volume pressure gradient.
- **Time stepping.** The step is split-explicit. The fast gravity-wave mode is sub-cycled, so the outer step is limited by advective and baroclinic CFL, not by `dx/√(gH)`. Typical steps are minutes (1200 s in the MOM6 double gyre).
- **Vertical coordinate.** ALE (advance Lagrangian, then remap conservatively). Ten families dispatch through one remap path.
- **Physics.** Wright and linear equations of state; PP81, KPP, EPBL, kappa-shear, tidal and convective vertical mixing; Leith, Smagorinsky, biharmonic, MEKE, GM, Redi and Fox-Kemper closures; bottom drag; a MOM6-style surface-flux set.
- **Grids and boundaries.** Cartesian, spherical, MOM6 supergrid and tripolar (with a north fold). Boundary types are wall, open (Flather), tidal, clamped, Chapman, sponge and periodic.
- **Optional components, all default off.** A port of the SIS2 sea-ice model, and an ice-shelf cavity with basal melt.
- **Parallelism.** One source for CPUs and NVIDIA GPUs (`do concurrent` plus OpenACC). MPI domain decomposition gives results that are bit-identical to the serial run, except the paths listed in [section 11](#not-refused-but-not-bit-identical-across-decompositions).
- **Maturity.** Tier-1 operational since 2026-05-24. The MOM6-reference double gyre runs stable to day 580 on one V100. The model is production-ready for regional hydrostatic configurations within the limits listed here.
- **Main deferrals.** Hollingsworth-Källén Coriolis correction, non-hydrostatic dynamics, the KPP bottom boundary layer, several closures on more than one MPI rank, and restarts across a change of rank count.

### How to read the tables

Each section starts with a table. The columns are feature, status, key knob and limits. Prose below the table covers the essential caveats. Longer notes, measurements, test names and history are in the [archive](CAPABILITIES_ARCHIVE.md). Each section ends with links to its archive entries.

| Status | Meaning |
|---|---|
| **Shipped** | Implemented and tested. Most new-physics knobs default to off, which keeps existing answers bit-identical. |
| **Experimental** | Implemented and tested, but with a known cost to the answer or a thin validation record. |
| **Refused** | The configure step stops the run with a message naming the knob. This is called "fail-loud". |
| **Not implemented** | The code does not do this today. |

### Words used on this page

| Term | Meaning |
|---|---|
| C-grid | Arakawa C staggering. `eta` and tracers sit at cell centres, `u` and `v` on cell faces, vorticity at corners. |
| ALE | Arbitrary Lagrangian-Eulerian. Layers move with the flow for a step, then are remapped onto a target grid. |
| PGF | Pressure-gradient force. |
| BT, barotropic | The depth-averaged, fast gravity-wave mode. It is sub-cycled inside each outer step. |
| Bit-identical | Equal in every bit of every owned value. "Byte-identical" means the same for output files. |
| Fail-loud | A configure-time check that refuses the run and says why, instead of running something unvalidated. |
| Filler, vanished layer | A layer thinner than `H_VANISHED` (1.5e-4 m). It exists only to keep the layer count fixed. Tracers keep their last concentration there; deposits into it are refused, and diffusion, KPP non-local and shortwave pass around it. |
| Closed faces | A static per-layer wall where a z-level layer is a filler on either side of a velocity face. |
| Cavity | An ice-shelf cavity: a static ice draft over the ocean. |
| rx0 | Slope stiffness of a terrain-following grid, `\|ΔH\|/(H_a+H_b)` across one face. |

More acronyms (CWC, PGF, PP81, ALE, EPBL, MEKE) and concept definitions (vanishing layer, conservative soft clamp, mode split) are in [`codebase/CONCEPTS.md`](codebase/CONCEPTS.md).

### Where to look next

| You want | Read |
|---|---|
| Which closure is enabled, and its knobs | [`CLOSURE_MATRIX.md`](CLOSURE_MATRIX.md) |
| Physics and input reference | [`REFERENCE.md`](REFERENCE.md) |
| The planned and deferred work | `ROADMAP_OCEAN.md` |
| An orientation to the ocean dyn-core | [`../src/core/ocean/README.md`](../src/core/ocean/README.md) |
| Where each cross-module contract lives | [`codebase/CONTRACTS.md`](codebase/CONTRACTS.md) |
| Concepts and acronyms | [`codebase/CONCEPTS.md`](codebase/CONCEPTS.md) |

## 2. Does the model fit my use case?

| I want to... | Fit? | Notes |
|---|---|---|
| Run a regional or basin hydrostatic ocean at eddy-resolving scale | Yes | Tasman 2 km (KPP, ALE, sponges) costs about 34 s per simulated day on one V100. |
| Run a global 1-degree ocean on a tripolar grid | Yes | `validation_examples/ocean/global_1deg/` runs on 1, 2 and 4 ranks with identical state. |
| Run on NVIDIA GPUs | Yes | NVHPC is the primary target. GPU tests run locally, because CI has no GPU runner (see [section 12](#12-gpu-compilers-and-performance)). |
| Run on AMD or Intel GPUs | Not supported | Not a supported or CI-tested target. GPU offload goes through NVHPC (`-stdpar=gpu` plus OpenACC), and there is no HIP or SYCL backend. The code is also built with Intel and AMD toolchains to find compiler bugs, but that is not a GPU port. |
| Study an ice-shelf cavity with basal melt | Partly | Runs on 1, 2 and 4 ranks with virtual or real-mass freshwater (bitwise identical to one rank on the analytic-draft box configuration). The ISOMIP+ files are configuration deliverables, not validated results. See [section 10](#10-ice-shelf-cavities). |
| Include sea ice | Partly | Default scheme: a dynamical core and column model, no ridging, melt ponds or lateral melt. `scheme = "cice"`: the CICE6/Icepack-derived physics (ridging, lateral melt, new ice), any rank count on walls, periodic edges and the tripolar north fold (remap advection), no melt ponds. See [section 9](#9-sea-ice). |
| Run an ice-coupled global climate model | No | The Hollingsworth-Källén Coriolis correction is not implemented. |
| Study coastal flooding, dam breaks, bores, estuaries | No | That work lives in the separate coastal repository. |
| Resolve non-hydrostatic or phase-resolving wave physics | No | The core is hydrostatic. There is no SWAN or WW3 coupling. |
| Use a semi-implicit (SCHISM or Casulli style) free surface | No | The gravity-wave mode is sub-cycled explicitly. There is no implicit `eta` solve. |
| Model biogeochemistry or sediment | No | No source terms and no FABM. Bathymetry is fixed. Passive tracers do work. |
| Assimilate data or plug in a machine-learning surrogate | No | Only relaxation (sponge, nudging) is available. |

### Standing physics gaps

| Gap | Status | What exists instead |
|---|---|---|
| GLS, k-ω and MY2.5 turbulence closures | Not implemented | PP81, KPP, EPBL, kappa-shear, tidal mixing, convective adjustment, double diffusion, two background schemes |
| Full TEOS-10 GSW equation of state | Not implemented | Wright (1997) and two Roquet et al. (2015) polynomials (`roquet_spv`, `roquet_rho`) |
| Sediment transport, biogeochemistry, vegetation drag | Not implemented | Surface and bottom flux set only |
| Online bulk aerodynamic fluxes | Ocean + sea ice wired end to end (OM3 C2c) | Large and Yeager (2004, 2009) in `rdb_ocean_bulk_flux` is wired to the `atm_state_t` JRA55-do provider for BOTH the ocean surface (`rdb_ocean_bulk_forcing`, `[ocean.bulk_flux] enable`, required together with `[ocean.atm_forcing] enable`) and the sea-ice surface (`ice_atm_forcing_from_atm`, OM3 C2c-3b, dispatched in place of the scalar `ice_atm_forcing_restoring` filler whenever atm forcing is on). Ocean side: wind rotated onto the grid axes, relative wind against the live surface current, full Monin-Obukhov iteration, `q_sens`/`q_lat`/`evap`/`q_sw`/`q_lw`/`lprec`/`fprec`/`p_surf_atm` written as PR-12 components (plus `q_fus = -L_f*fprec`, the latent heat of melting the snow that falls on OPEN water, `L_f = ICE_LAT_FUS` = 3.34e5 J/kg like the ice model; before this term snow was a liquid at the SST with no melt cost, about 3 W/m2 per 0.3 m/yr of water-equivalent snow; not charged when `[ocean.ice] snowfall /= 0`, where the ice already delivers the open-water snow share at the full melt enthalpy; the sensible enthalpy of the snow mass stays the model's precipitation-at-SST `heat_content_fprec` convention), stress averaged face-wise (under a tripolar fold the cell-centred pair is first folded as a vector, so the fold-line `tau_y` face is the two-sided average across the fold) and seam-refreshed. Multi-rank: bit-identical to one rank -- `test_ocean_atm_state_mpi` gates the provider's per-rank regrid/read and the bulk-forcing stress halo at 1 vs 2x2, `test_ocean_bulk_stress_fold_mpi` gates `bulk_forcing_apply`'s stress sequence (centre halo, vector fold, seam refresh) at 2x2, 4x1 and 1x4 against one rank, and `test_ocean_decomp_bitid_mpi` runs the engine path (seam refresh, sea ice, tripolar fold) in the `bulk_flux`, `bulk_flux_ice` and `bulk_flux_fold` cases. A configured sea-ice component scales the ocean side's own components by its open-water fraction (`part_size(:,:,0)`). Ice side: a SEB linearisation at `T_s = 0 degC` with LY09's CONSTANT over-ice transfer coefficients (`C_D = C_H = C_E = 1.63e-3` -- no stability iteration, unlike the ocean path) feeds `atm_sf0`/`atm_dsfdt`; `atm_sw_dn = rsds`, `atm_fprec = prsn`; no atm-ice stress term yet (D7 in `rdb_ice_state` -- `tau_a_x/y` stay a configure-time snapshot, not a live bulk drag law). COARE and Zeng are not implemented. Known limits carried from the atm-state provider: the coszen diurnal-SW model uses the fixed Spencer (1971) Fourier fit, not a full Berger (1978) orbital model (`orb_year` reserved, refused non-default); the ocean's longwave emissivity knob (`[ocean.bulk_flux] emissivity`, default 0.97) is reused for the ice side too -- LY09's over-ice formula does not carry a second, ice-specific value; a dark polar-night interval still runs the full coszen kernel (cheap, but not short-circuited; it returns exactly 0). |
| Complete sea-ice model | Partial | See [section 9](#9-sea-ice). |

**Full notes in the archive:** [physics gaps and non-goals, in the original wording](CAPABILITIES_ARCHIVE.md#a1)

## 3. Time stepping and the time-step limit

The ocean path is **not** bound by the gravity-wave CFL. The barotropic (gravity-wave) mode is sub-cycled in a fast forward-backward loop. The outer step is limited by advective and baroclinic CFL instead, so it is minutes long. The substep count comes from `[ocean.bt] auto_n_inner`, which derives it once at configure from the gravity-wave CFL of each wet cell.

| Feature | Status | Key knob | Limits |
|---|---|---|---|
| Predictor-corrector outer step (MOM6 style) | **Shipped, default since 2026-09-14** | `[ocean.bt] split_scheme = "pred_corr"` | Refused with `eulerian_z` and wet/dry. `dt_tracer_advect_ratio > 1` is supported, also multi-rank (the corrector accumulates the full step transport, weight 1.0). The restart writer flushes the window first, so a checkpoint is window-aligned. Slows the resting-state growth about 36 times but does not remove it. |
| Two-stage SSP-RK2 outer step | **Experimental** (fully supported and tested) | `split_scheme = "ssp_rk2"` | Makes energy out of a motionless stratified state. Needed for `eulerian_z`, wet/dry and windowed tracer advection. |
| Fixed outer step | Shipped | `[time] dt_fixed > 0` | Required. There is no adaptive-CFL helper on this path. |
| Barotropic sub-cycling | Shipped | `[ocean.bt] auto_n_inner`, `n_inner` | `n_inner` is set once at configure and is never re-derived. CFL truncation is counted, not controlled. |
| Backward-Euler vertical viscosity and diffusion | Shipped | `[ocean.vdiff] implicit_drag`, `implicit_stress` | Stable for any layer thickness. Bottom drag and wind stress can be folded into the same solve. |
| Viscous-remnant chain (MOM6 BBL glue plus barotropic damping) | Shipped, **on by default** | `[ocean.vdiff] hvel_mom6`, `bbl_glue`; `[ocean.bt] visc_rem_chain` | Refused with `substep_drag`. Composes with `bt_halo > 0` (the fast loop reads only the wide-exchanged `bt_rem` and force). Setting all three knobs to `false` restores the old path. |
| Per-layer retro-correction of the baroclinic pressure | Shipped, opt-in | `[ocean.bt] correction_bc_pgf` | Refused unless the PGF is `fv_mom6`. |
| Barotropic correction weights | Uniform increment only | – | The h-weighted fold (`correction_h_weighted`) and `correction_visc_rem` are retired and refused. `accel_visc_rem` is retired and refused. |
| Implicit (semi-implicit) free surface | Not implemented | – | By design. The fast mode is sub-cycled explicitly. |

### Which scheme to use

Use the default `pred_corr` unless your case needs `eulerian_z`, wet/dry or windowed tracer advection. Those three need `ssp_rk2`, and `validate_config` tells you so. Some shipped inputs pin `ssp_rk2` for that reason.

`ssp_rk2` is labelled experimental because of what it costs, not because the code is shaky. Its two-stage average amplifies an internal gravity wave by `√(1+(ω·dt)⁴/4)` every step. So it makes energy out of a motionless stratified ocean. On `resting_stratified_channel.toml` the energy `En` reaches 2.992E-05 m²/s² by day 25 under `ssp_rk2`. Under `pred_corr` the same file holds 1.739E-09, which is 17 000 times less. A forced, energetic, viscous run sits far above this noise floor and never notices it. A quiescent, weakly damped or long spin-up run does notice it, and there the manufactured energy is the signal.

`pred_corr` is not perfect either. It slows the resting-state growth from a 2.5-day e-folding to an 83-day e-folding. It does not remove it. So `resting_stratified_channel` stays a scoped XFAIL on the settle gate.

Both schemes wrap the same nonlinear barotropic fast loop. The stability suite runs an `ssp_rk2` twin of every case whose input does not pin a scheme, so neither branch can rot.

### Other time-step facts

- The default barotropic damping is `[ocean.bt] bebt = 0.1` (MOM6 parity). The continuity renormalisation uses the donor-flip-consistent flux (`[ocean.continuity] renorm_consistent_flux = true`). Together they close the stepped-terrain barotropic grid-scale mode (FINDING B in [section 5](#5-vertical-coordinates)).
- Coriolis is a closed-form rotation, so it adds no time-step limit.
- `[ocean.bt] dtbt` (OM3 `DTBT`) sets the barotropic substep as a fraction of the largest stable step `dt_max`, taken over wet cells from `1/dt_max² = ½(1+2·bebt)[(1/A_T)Σ g·D·dy/dx + Σ f²_corner]` (so the corner Coriolis term and `bebt` both enter the limit); `dtbt_reset_period = 0` re-derives `n_inner` every step from the live column depths. A positive `dtbt_reset_period` re-derives it on a time grid, so a restart in mid-period re-derives at its first step and is not bit-identical to the uninterrupted run (period `0` and `< 0` are). It replaces `auto_n_inner`/`cfl_bt_safety` and fails loud if combined with them. `dtbt_reset_period >= 0` changes `n_inner` mid-run: it is multi-rank (the domain minimum of `dt_max` is reduced across ranks, bit-identical to one rank) but is refused at engine setup with `bt_halo > 0`, whose wide-halo BT clone is not resized; the init-only form (`< 0`) is allowed there too.
- This is a sub-cycled fast mode, not a semi-implicit free surface. The gravity-wave term is not treated implicitly in the SCHISM or Casulli sense.

**Full notes in the archive:**

- [measurements and history of the two schemes](CAPABILITIES_ARCHIVE.md#a2)
- [the split algorithm, the barotropic correction and the viscous-remnant chain (PR-1 to PR-3)](CAPABILITIES_ARCHIVE.md#a3)

## 4. Dynamical core

| Feature | Status | Key knob | Limits |
|---|---|---|---|
| Layer-thickness transport (continuity-PPM) | Shipped | `[ocean.continuity]` | No Poisson or FFT constraint. |
| Pressure gradient: Montgomery | **Shipped, default** | `[ocean.pgf] form = "mont"` | Valid over slopes and every vertical coordinate. Equals `fv_lite` when two columns have equal layer thicknesses. |
| Pressure gradient: FV-lite, FV-Wright, FV-MOM6 | Shipped | `form = "fv_lite"`, `"fv_wright"`, `"fv_mom6"` | Over a slope with unequal thicknesses no form is exact. That residual is the open sigma-coordinate PGF error. |
| Pressure gradient: reduced gravity | Shipped, 2 layers only | `form = "gprime"` | Refused unless `nz_layers = 2`. |
| Equation of state | Shipped | `[ocean.eos] eos` | Wright (1997) for production, a linear EOS for validation, and two Roquet et al. (2015) polynomials: `roquet_spv` (specific volume) and `roquet_rho` (in-situ density, OM3's form; has its own factored FV-MOM6 in-situ density PGF kernels, same as `roquet_spv`). Both Roquet answers changed on 2026-10-13 (PT→CT fix: CT up to 2.3e-2 °C, ρ up to 4.5e-3 kg/m³). No TEOS-10 GSW. |
| TEOS-10 conversions | Library, wired through `ts_convention` | `[ocean.eos] ts_convention`, `tfreeze_form`, `tfreeze_sat_frac`, `c_p` | `rdb_teos10_convert`: SP↔SR, PT↔CT, the TEOS-10 polynomial liquidus (McDougall & Barker 2011), checked against the TEOS-10 check casts to ~1e-15. `ts_convention = "cons_abs"` makes the prognostic T/S Conservative Temperature and Absolute Salinity (IOC/SCOR/IAPSO 2010; Roquet et al. 2015 fits take them directly) with CF names `sea_water_conservative_temperature` / `sea_water_absolute_salinity`. `tfreeze_form = "teos_poly"` selects the TEOS-10 liquidus (CT of SA, p). **Also covers (PR 3):** a file z-init holding θ/SP (`[ocean.zinit] input_convention = "pot_prac"`, WOA) is converted on read, SA first (`sr_from_sp`, no δSA atlas) then `ct_from_pt(SA, θ)`; the bulk formulae and longwave emission take `θ = pt_from_ct(SA, CT)` of the top layer; scalar restoring targets are read in the model convention (OM3's salinity target is already SA); derived diagnostics `temperature_pt` (CMOR `thetao`) and `salinity_sp` (`so`), with `temperature`/`salinity` CMOR `bigthetao`/`absso` under `cons_abs`. **Still refused under `cons_abs`:** cavity melt. A CT/SA z-init file into a `pot_prac` model is refused (no CT→θ initial-condition path). Scalar/analytic ICs are read in the model convention, unconverted. The heat capacity is `c_p` (default 3992, ACCESS-OM3's value; TEOS-10 cp0 opt-in) under either convention; `tfreeze_sat_frac = 0` matches OM3. **Sea ice is supported under `cons_abs`**, converted once at the ice boundary: the ice stays θ/SP (enthalpy, `ice_t_freeze`, snow/ice temperatures), so `sst_seam`, `ssurf_seam`, `tfw_seam` and the frazil-uptake inputs are `pt_from_ct(SA, CT)`, `sp_from_sr(SA)` and the θ freezing point `pt_from_ct(SA, CT_f)`, while the ocean-side basal-flux available heat, the frazil onset and the frazil heat stay CT/SA with `c_p` from the knob. Frazil is surface-only (p = 0), not pressure-dependent. |
| Freezing point | Shipped | `[ocean.eos] tfreeze_set` | Linear liquidus with two named coefficient sets: `"seaice"` (default) and `"isomip"`. The TEOS-10 polynomial is `tfreeze_form = "teos_poly"` (needs `ts_convention = "cons_abs"`). |
| Coriolis | Shipped | `[ocean.coriolis] form`, `pv_adv_scheme` | `sadourny` (default), `sadourny_energy` and `sadourny_hk`. The full Hollingsworth-Källén refinement is deferred. `weno5` and `weno7` PV interpolation need `nghost` of 4 and 5. `bound_coriolis` (clamp to the `(f+ζ)·v` range) works with `sadourny_energy` and with `sadourny` plus centred PV interpolation; it is refused for `sadourny_hk` and WENO. |
| Barotropic wave drag | Shipped, opt-in | `[ocean.bt] wave_drag` | `form = "file"` is refused. `"roughness_proxy"` is a placeholder for a true subgrid roughness map; both forms are bit-identical on any rank count (`wave_drag_rough*` in `test_ocean_decomp_bitid_mpi`). |
| Bottom drag | Shipped | `[ocean.bdrag] form`, `hbbl` | `linear` or `quadratic` (default). Acts through the vertical viscosity by default. **No drag acts until a coefficient is set:** `cd`, `r` and `hbbl` all default to 0 (`form` defaults to `"quadratic"`, which with `cd = 0` is off). |
| Side-wall (channel) drag | Shipped, opt-in | `[ocean.bdrag] channel_drag` | The barotropic substep does not feel it during the fast loop. |
| Dynamic wetting and drying | Shipped, narrow envelope | `[ocean.wetdry] enable` | Sigma coordinate only, split solver (`ssp_rk2`) and `ppm_limit_pos` required. Runs on several ranks, bit-identical to one on wall, periodic, legacy-Flather open and tidal edges (see section 11); on more than one rank it is refused with `north = "tripolar_fold"`, with a clamped / chapman / sponge / nested / inflow / discharge edge, and with Orlanski radiation, `flather_form = "full"`, inflow/outflow nudging or tracer reservoirs on an open / tidal edge. Refused on any rank count with `bt_halo > 0`. |
| ALE remap | Shipped | `[vcoord] remap_method` | `ppm` (default), `ppm_h4`, `pqm`. Runs at the thermo cadence. The default PPM tracer remap runs k-parallel kernels over global scratch (`remap_kernel = "stream"`, agreeing with the `"reference"` stack kernel to a few ulp (FMA contraction)), so it has no `NZ_STACK_MAX` cap; neither have the reference tracer kernel, the target closure and the face-velocity remap, which keep their columns in the warp-blocked `vcoord%remap_ws` workspace. Neither have Redi, GM, the min-thickness borrow, the wave speed and the per-column diagnostic remaps (`rdb_ocean_redi`, `rdb_ocean_gm`, `rdb_ocean_min_thickness`, `rdb_ocean_wave_speed`, `rdb_ocean_diag_fills`, their own warp-blocked workspaces), the RHO / HYCOM density target (a lane of `vcoord%remap_ws`), the isopycnal slopes, the Fox-Kemper MLE, or the internal-tide and law-of-the-wall BBL mixing (`rdb_ocean_tidal_mixing`, `rdb_ocean_bbl_mixing`, their own warp-blocked workspaces) or the vdiff viscous BBL (`vdiff_set_viscous_bbl`, which reads its columns in place). Only the plain host-side column entry points (`remap_column`, `redi_interface_scalar`) still do. The tracer remap computes on the stored concentration (reconstruct and integrate `c`, bound the target by the source stencil range, an empty target takes the source-cell mean; a filler is read through its donor in every reconstruction stencil and carries its own excess as a uniform offset, so a stale filler never tilts a live layer's parabola); there is no pooling of vanished-layer content around the kernel. |
| Vertical advection | Shipped | – | Eulerian. `w` is diagnosed from continuity. |
| Along-coordinate tracer Laplacian | Shipped, opt-in | `[ocean.hdiff] kappa_h` | Diffuses along model surfaces, not neutral surfaces. `[ocean.redi]` is the neutral path, and replaces this operator in a single-operator setup (OM3 parity is `kappa_h = 0`; both on warns). Redi has opt-in diffusive-CFL control (`check_diffusive_cfl`, `max_diffusive_cfl`): a local face cap plus subcycling. |
| Passive tracers | Shipped | `[ocean.tracers] enable_ideal_age`, `enable_pseudo_salt` | No input-declared arbitrary dye, CFC or BGC package yet. |
| Configure-time stability audit | Shipped | – | Aborts or warns with named numbers. See the archive entry for this section. |
| Non-hydrostatic pressure | Not implemented | – | Hydrostatic only. |

### Notes on the choices

- **Pressure gradient.** Start with the default `mont`. Use `fv_mom6` with `reconstruct_for_pressure` over sloping topography. `correction_bc_pgf` and `p_top_in_bc` also need `fv_mom6`.
- **Bottom drag.** By default the drag acts on the layers through the vertical viscosity. This is the MOM6 BOTTOMDRAGLAW glue, and the barotropic fast loop feels the same friction. It sits on the first live layer above the bed (`k_bot`), which matters under `z_fixed`. Two limits remain. Under `zstar` and `zstar_full`, the bed-only mode (`hbbl = 0`) drags layer 1, which can be an inert filler, so set `hbbl > 0` there. And `implicit_drag` with `hbbl > 0` is refused.
- **Wet/dry.** The envelope is fail-loud. It is mutually exclusive with BT_cont, upstream-h, shortwave penetration, restoring and geothermal. One v1 gap remains: the surface-flux dry gate is binary, so a column held wet in the hysteresis band gets the full heat and salt flux over its thin top layer.
- **Tracer advection.** `[ocean.vmix] tracer_advection_scheme = "ppm_h3"` (OM3 `PPM:H3`) swaps the every-step horizontal edge scheme for Huynh 3rd-order edges with a swept-volume flux. With `dt_tracer_advect_ratio > 1` it also replaces the windowed-drain face reconstruction (per-pass volumes; `tracer_recon` must stay `ppm`). Our fluxes are already limited to the donor content in continuity, so there is no per-tracer sub-cycling; the sweep is always x then y (the reference alternates).
- **Remap.** PQM falls back to PPM silently when a column has fewer than 5 layers. Horizontal tracer advection is not yet on the coarser thermo cadence unless you use windowed tracer advection (`[ocean.vmix] dt_tracer_advect_ratio`; multi-rank, tripolar fold included). At `dt_therm_ratio > 1`, `[ocean.vmix] diabatic_first = false` runs the thermo work and the ALE remap at the END of each thermo interval (ACCESS-OM3 ordering); the default keeps them leading.

**Full notes in the archive:**

- [pressure force, equation of state and Coriolis](CAPABILITIES_ARCHIVE.md#a4)
- [barotropic wave drag](CAPABILITIES_ARCHIVE.md#a5)
- [bottom drag and side-wall drag](CAPABILITIES_ARCHIVE.md#a6)
- [dynamic wetting and drying](CAPABILITIES_ARCHIVE.md#a7)
- [vertical advection, ALE remap, tracer diffusion, stability audit and passive tracers](CAPABILITIES_ARCHIVE.md#a8)

## 5. Vertical coordinates

Ten families dispatch through one ALE remap path. The enum of record is `src/core/rdb_constants.F90`. Choose with `[vcoord] vcoord_type`.

| Family | Status | `vcoord_type` | What to know |
|---|---|---|---|
| Lagrangian (isopycnal) | Shipped | `lagrangian` | The target is the live thickness, so the remap is a no-op. |
| Eulerian z | Shipped | `eulerian_z` | A stretched sigma with `eta` ignored. It is not a geopotential coordinate despite the name. Needs `ssp_rk2`. |
| Sigma | Shipped, the reference family | `sigma` | Terrain-following. Has the open sigma-coordinate PGF error over steep slopes. Required for wet/dry. |
| Sigma-to-z blend | **Refused** | `zsigma` | Its deep branch reads depths in metres, but the only writer of that table is dimensionless. |
| z\* (MOM6 z\*) | Shipped (new in 2026-10) | `zstar` | Dilates the `z_fixed` profile with the free surface. Refused under a cavity. Its rest-state envelope is not yet re-pinned. |
| z\* full | Shipped, slated for retirement | `zstar_full` | Terrain-following coarse zone. The sigma PGF error stays on its open faces. |
| z\*-sigma | Shipped | `zstar_sigma` | With the default uniform table it is numerically the same as sigma. 21 shipped inputs select it. |
| Fixed z | Shipped | `z_fixed` | Stretched nominal profiles via `z_fixed_profile`. The only z-like family allowed under an ice-shelf cavity. |
| Density (isopycnal) | Shipped, validation-grade | `rho` | Weakly stratified columns collapse. |
| HYCOM hybrid | Shipped, the production hybrid | `hycom` | z\* floor is in metres. On stepped topography it hits the open-staircase PGF defect (scoped XFAIL). |

### Rules to know before choosing

- **`z_fixed` over a stepped bed needs closed faces.** `[vcoord] zfixed_closed_faces` defaults to `false`. With it off, `z_fixed` over a bed whose columns fall in different nominal layers is **refused** at configure. The open-staircase pressure gradient is not a slow drift. It blew the 1° Southern Ocean up to about 250 m/s by step 3. A flat or step-free bed is still accepted.
- **What closed faces do.** Where a layer is a filler on either side of a velocity face, the face becomes a free-slip wall for that layer. The mask is static. It is built once at configure from the `eta = 0` target. It is accepted on `z_fixed`, `zstar` and `zstar_full`, and it composes with porous barriers.
- **Closed faces are refused with** wet/dry, `[ocean.hvisc] stress_tensor` (and `kh_aniso`), `[ocean.bt] correction_bc_pgf`, and `pred_corr` with `[ocean.bc] mask_wall_velocity = false`.
- **Filler thickness.** `zstar_h_min` must stay at or below `H_VANISHED` on `zstar_full` and `z_fixed`. A larger value is refused.
- **`zsigma`** returns when its depth table is filled in metres.
- **Under an ice-shelf cavity** only `sigma` and `z_fixed` are accepted. See [section 10](#10-ice-shelf-cavities).

### Which family rests on which geometry

The rest-state matrix (`tests/regression/vcoord_matrix.py`) runs a motionless, stratified, f-plane ocean on eleven geometries. The table gives the largest slope stiffness `rx0` at which every viscous cell of the family passes every gate on both toolchains. Outside its envelope a family is not claimed to rest.

| Family | Viscous-leg envelope (v0.1.0) | Inviscid leg passes to | What caps it |
|---|---|---|---|
| `sigma` | rx0 up to 0.8 (top of the ladder) | 0.078 | Nothing measured. |
| `zstar` (MOM6 z\*, closed faces) | Not yet re-pinned | – | Re-measure with `vcoord_matrix_pin.py`. |
| `zstar_sigma`, `zstar_full` | rx0 up to 0.8 | 0.1 | Nothing measured. |
| `eulerian_z` (pins `ssp_rk2`) | rx0 up to 0.8 | Flat bed only | Nothing measured. |
| `lagrangian` | rx0 up to 0.8 | 0.8 | Nothing measured. |
| `z_fixed` (closed faces) | Flat bed only | Flat bed only | Salinity overshoot at the regrid where layers vanish. |
| `rho`, `hycom` | Flat bed only | Flat bed only | FINDING A (viscous leg) and the rest-state mode (inviscid leg). |

The inviscid leg grows a mode on the stiffness ladder. This is documented expected behaviour, because MOM6 grows the same mode.

**Full notes in the archive:**

- [the ten families and how each places its interfaces](CAPABILITIES_ARCHIVE.md#a9)
- [HYCOM's z* floor in metres](CAPABILITIES_ARCHIVE.md#a10)
- [each family under a displaced column top (ice lid)](CAPABILITIES_ARCHIVE.md#a11)
- [the rest-state matrix, the rx0 envelopes and FINDINGS A, B, C](CAPABILITIES_ARCHIVE.md#a12)
- [stretched z_fixed profiles, z_fixed under a shelf, and what it buys](CAPABILITIES_ARCHIVE.md#a13)
- [partial-step face closure (zfixed_closed_faces) on z_fixed, zstar_full and zstar](CAPABILITIES_ARCHIVE.md#a14)
- [the first-live-layer indices k_top and k_bot](CAPABILITIES_ARCHIVE.md#a15)

## 6. Vertical mixing and eddy closures

Every vertical closure adds into the interface diffusivities `kv` and `kt`. `ks` is derived from `kt` afterwards, and `vmix_assemble` applies the floors, ceilings and smoothing once. This table lists what each closure can and cannot do. The per-closure knob list and test names are in [`CLOSURE_MATRIX.md`](CLOSURE_MATRIX.md).

### Vertical mixing

| Closure | Status | Key knob | Limits |
|---|---|---|---|
| PP81 interior (Richardson number) | Shipped, default; can be turned off | `[ocean.vmix] interior_closure` (`"pp81"`, or `"none"`) | Uses one global reference pressure, so thermobaricity is neglected. With `"none"` (ACCESS-OM3 has no PP81) the interior mixing is the background plus ePBL, kappa-shear, tides, convection and double diffusion. |
| KPP boundary layer | **Shipped, on by default** | `[ocean.vmix] use_kpp` | Includes the `V_t²` term and the non-local transport. The bottom boundary layer is not implemented. The depth does not respond to a stabilising surface buoyancy flux. Excluded with EPBL. Refused with `z_fixed` under a cavity. |
| EPBL (Reichl and Hallberg 2018) | Shipped | `[ocean.epbl] enable` | Mutually exclusive with KPP (refused at configure). Includes Langmuir enhancement (`use_lt`) and a penetrating-shortwave TKE charge (`epbl_sw_ctke`, on by default). `combine` is `"add"` (default), `"max"`, or `"max_shear"` (OM3: kappa-shear merged first, ePBL adds only what exceeds it; identical to `"add"` with kappa-shear off). River mixing (`rivermix_depth`, MOM6 `DO_RIVERMIX`, default 0 = off): the energy to mix this step's `lrunoff + frunoff` fresh water over that depth joins the surface forcing energy; it sizes an energy only (the mixing is not capped at the depth) and reads the post-dilution surface salinity. Refused when negative / non-finite, with EPBL off, or with no runoff file registered. |
| Kappa-shear (JHL08) | Shipped | `[ocean.kappa_shear] enable` | Interior closure, additive with KPP and EPBL. No massless-layer merging yet. Optional vertex form (`at_vertex`). |
| Tidal mixing (St Laurent and Simmons) | Shipped | `[ocean.tidal_mixing] enable` | Bottom-intensified exponential profile, additive. Energy input can come from static 2-D `tideamp`/`h2` files (`tideamp_source`, `h2_source`) with opt-in OM3 refinements `n2_bot_rough_avg`, `energy_limiter = "reinject"` and `bed_share = "lump"`. `profile = "polzin"` selects the Polzin (2009) WKB-stretched algebraic profile (requires `e_compute`; fails loud otherwise; uses the mean-of-interface-jumps layer `N²`, also available alone as `n2_layer_form = "mean_interfaces"`). |
| Law-of-the-wall BBL mixing | Shipped | `[ocean.bbl_mixing] enable` | Tracer-only diffusivity from the bottom-drag KE loss, wall-law profile with rotation cap and an upward-decaying energy ledger, additive to `kt`. Needs the per-face BBL (`bbl_glue` plus a bottom drag with `hbbl > 0`) and thermodynamics. Face areas come from the metrics; channel (Rayleigh) drag power and the barotropic-tide BBL term are not fed in. |
| Convective adjustment | Shipped | `[ocean.conv] enable` | Writes `kv` and `kt` only, never `ks`, so salt does not convect. Two v1 limits against MOM6. |
| Background mixing | Shipped | `[ocean.vmix] bkgnd_profile` **xor** `bkgnd_henyey` | The two schemes are mutually exclusive. Both default off. |
| Double diffusion | Shipped | `[ocean.ddiff]` | Makes `ks` differ from `kt`. |
| First-baroclinic wave speed and Rossby radius | Shipped, **diagnostic** | `[ocean.wavespeed] enable` | Feeds resolution-aware GM, Redi and MEKE scaling. Not called by the unsplit path. `use_ebt` adds the equivalent-barotropic speed and vertical structure (consumed by GM with `[ocean.gm] use_ebt_struct`, which gives KhTh the EBT vertical shape; `mono_n2` unimplemented). |

### Lateral closures and eddies

| Closure | Status | Key knob | Limits |
|---|---|---|---|
| Leith, Smagorinsky KH and AH, Leith-biharmonic, constant biharmonic, constant `nu_h` | Shipped | `[ocean.hvisc]` | Flow-aware closures give almost no viscosity in a fluid at rest. A quiescent run needs a constant floor. |
| MEKE, GM, Redi, VarMix, isopycnal slopes | Shipped | `[ocean.meke]`, `[ocean.gm]`, `[ocean.redi]`, `[ocean.varmix]`, `[ocean.slopes]` | Not detailed on this page. See [`CLOSURE_MATRIX.md`](CLOSURE_MATRIX.md). GM FGNV streamfunction (`[ocean.gm] use_fgnv`, Ferrari et al. 2010): opt-in, needs the wave-speed slot; it composes with the EBT vertical structure (`use_ebt_struct`), whose shaped diffusivity enters the unlimited streamfunction; `gm_src` (MEKE source) is the local-form PE release by default; `[ocean.gm] gm_src_form = "work"` (OM3 `MEKE_GM_SRC_ALT = False`) uses the PE-release rate of the final bolus transports instead, so FGNV and the EBT structure reach MEKE. |
| Fox-Kemper mixed-layer eddies | Shipped, opt-in | `[ocean.foxkemper] enable` | Needs EPBL to supply the mixed-layer depth. Recomputed and applied every dynamics step, also when `dt_therm_ratio > 1`. Three refinements are deferred. |
| Along-coordinate tracer Laplacian | Shipped, opt-in | `[ocean.hdiff] kappa_h` | See [section 4](#4-dynamical-core). |

### Notes

- **Where each closure sits.** KPP is the default boundary layer. Turn it off (`use_kpp = false`) when you enable EPBL.
- **Convective adjustment** raises `kt` to at least `kd_conv` (default 1.0 m²/s) where `N² < n2_thresh`, strictly below the active boundary layer. That large value is safe only because the vertical solves are backward-Euler.
- **Quiescent runs need a constant viscosity floor** over slopes. See [section 15](#15-open-problems-and-the-working-envelope).
- **Alpha and beta in KPP.** KPP's `B_0` and the double-diffusion density ratio use the scalar `alpha_T` and `beta_S` by default. Set `[ocean.vmix] buoyancy_coeffs = "eos"` to take them from the active EOS. The two are identical under a linear EOS.
- **OM3 viscosity floors** (`[ocean.hvisc]`, all default off): `kh_sin_lat` / `kh_pwr_of_sine` is a latitude Laplacian floor evaluated at face-centre latitude (refused on cartesian grids); `ah_vel_scale` is a biharmonic velocity-scale floor and `bound_coriolis_biharm` / `bound_coriolis_vel` a Coriolis bound, both inside Smagorinsky_AH and refused without `smag_ah`. The Coriolis bound applies to the biharmonic only; there is no Laplacian counterpart yet. On the `stress_tensor` path `kh_bg_at_points` (refused without `stress_tensor`) evaluates the Laplacian floor `max(nu_h, kh_vel_scale·Δ, kh_sin_lat·|sin φ|^p)` at the T centres and Bu corners themselves instead of averaging face floors, and `max`-combines it into the seed. `bound_thin_layer` (also refused without `stress_tensor`) adds the thin-layer treatment of the stress form (`r`-scaled Kh bound, harmonic corner thickness, T-masked face thicknesses); without it a z* column with vanished layers blows up under any nonzero stress-form Kh. `biharm_stress` (refused without `stress_tensor`, with `no_slip`, with `lateral_closure='leith_biharm'`, and without a biharmonic coefficient) folds the biharmonic into the stress tensor so it is thickness-weighted and momentum-conserving: `Ah = max(max(nu_4, ah_vel_scale·Δ³), |S|(C_b·Δ⁴ + Δ⁶·f|S|/(5V²)))` at T and Bu, bounded jointly with the Laplacian (the Laplacian spends the stability budget first, then `Ah ≤ ρ·r·Ah_max` with `Ah_max` from the discrete stencil). It replaces the velocity-form `nu_4` / `smag_ah` add-on, which is skipped; `nu_4` is then the constant `AH` and `nu_4_bg` / `nu_4_max` are not consulted. Costs two extra 3-D scratch fields and about four extra stress-sized passes per slow step.
- **Leith-biharmonic and constant biharmonic** closures are implemented and dispatched, along with Smagorinsky KH and AH. An older note that they were enum-only (`LMIX_SMAGORINSKY`, `LMIX_LEITH_BIHARM`, `LMIX_BIHARMONIC`) is stale.
- **The `alpha_T` default.** The historical default `alpha_T = 1.7e-4` is numerically the fractional coefficient, so it hides a missing `1/ρ₀`. It is not a physical configuration for a run that cares about surface buoyancy forcing.

**Full notes in the archive:**

- [lateral closures](CAPABILITIES_ARCHIVE.md#a16)
- [vertical mixing (PP81, KPP, background)](CAPABILITIES_ARCHIVE.md#a17)
- [convective adjustment](CAPABILITIES_ARCHIVE.md#a18)
- [EPBL, including Langmuir enhancement and penetrating shortwave](CAPABILITIES_ARCHIVE.md#a19)
- [kappa-shear](CAPABILITIES_ARCHIVE.md#a20)
- [first-baroclinic wave speed and Rossby radius](CAPABILITIES_ARCHIVE.md#a21)
- [Fox-Kemper mixed-layer eddy restratification](CAPABILITIES_ARCHIVE.md#a22)
- [boundary-layer scheme behaviour under ice (KPP and EPBL)](CAPABILITIES_ARCHIVE.md#a23)

## 7. Horizontal grids and boundaries

### Grids

Choose with `[ocean.grid] grid_config`. All kernels read full 2-D metric arrays, so one code path serves every grid.

| Grid | Status | Key knob | Limits |
|---|---|---|---|
| Cartesian | Shipped, default | `"cartesian"` | The bit-identity reference. |
| Spherical lon-lat sector | Shipped | `"spherical"` | – |
| MOM6 supergrid (mosaic) | Shipped | `"supergrid"` | The reader is windowed per rank. The grid rotation `angle_dx` is read, but nothing uses it yet. Vector forcing files must be pre-rotated. |
| Tripolar (Murray 1996 cap plus lon-lat) | Shipped | `"tripolar"`, `north = "tripolar_fold"` | Needs periodic west and east. Decomposes bit-identically. Output in the cap shows model-frame velocities. The analytic tripolar grid cannot be written out and read back as a supergrid. |
| Interior land masking | Shipped | – | Static free-slip walls by zeroing metrics. |
| Porous barriers (Adcroft 2013) | Shipped, opt-in | `[ocean.porous]` | Refused with wet/dry. Composes with `bt_halo > 0`: the narrowed barotropic widths are re-copied into the wide clone and re-exchanged once per solve. |

### Boundary conditions

Choose per edge with `[ocean.bc]`.

| Type | Status | Key knob | Limits |
|---|---|---|---|
| Wall | Shipped, default | – | – |
| Open (Flather) | Shipped | `flather_form`, per-edge `*_ext_u/v` | Barotropic Flather plus a per-layer zero-gradient baroclinic anomaly. The `"full"` form supports an exterior velocity. |
| Tidal | Shipped | `obc_tidal_nodal` | Multi-constituent `eta`. |
| Clamped | Shipped | – | Dirichlet `eta`, `u`, `v` and per-tracer inflow values. |
| Chapman | Shipped | – | Bit-identical on every split: the edge-mean `eta` target, its persistent `eta_old` and the south-west-corner phase-speed scale are global quantities (one gathered line per edge, summed in global index order; `chapman_obc` decomposition case). Refused with an explicit `[ocean.bt] bt_halo > 0` (AUTO resolves to 0). GPU: the 1-rank target used to be read from stale host memory (`bt_eta` is device-only); it is now pulled from the device, so 1-rank GPU Chapman answers changed. |
| Sponge | Shipped | `sponge_relax_tracers`, `[ocean.sponge]` | A closed wall at the outer face plus an interior band of momentum decay and optional tracer relaxation. |
| Periodic | Shipped | – | Needs `nghost >= 3` and paired edges. The seam is bit-exact, on any split, also when the periodic axis meets an open or clamped edge on the other axis (a tidal edge takes the same code path but has no case of its own; cases `perx_open_south`, `perx_clamped_south`, `pery_open_west`, `perxy_fplane` of `test_ocean_decomp_bitid_mpi`). A periodic y axis needs a y-uniform grid -- `grid_config = "cartesian"` with `coriolis_beta = 0` -- and is refused on a beta plane or a lon-lat / supergrid sector: the duplicated seam row would carry two different values of f and of the metrics, and nothing reconciles them. |
| Radiation and nudging | Shipped, opt-in | `radiation_scheme = "orlanski"`, `nudge_tau_in/out`, `res_lscale_in/out` | Per-layer implicit-upwind Orlanski radiation on the normal velocity, with a running-mean phase speed and an `rx_max` clip. The default `radiation_scheme = "anomaly"` is the Flather mean plus a zero-gradient baroclinic anomaly. `rx` and `u_prev` are not restart state, so a restart starts the scheme cold. |
| Nested | Reserved | – | Behaves as open until the parent-data orchestrator exists. |
| Inflow, discharge | Reserved | – | Tags only. |
| File-backed or tidal-table boundary data | Not implemented | – | Only the constant backend ships. The time-varying reader exists but does not yet deliver boundary segments. |

Other boundary facts:

- The sponge target can be an analytic profile that is independent of the initial condition (`[ocean.sponge] target_source = "linear_z"`). The default `"ic"` snapshot is taken on the seed layers. That is only right where the seed already sits on the running coordinate.
- Boundary-corner relative vorticity is zeroed at every non-periodic edge.
- Bathymetry from any source is periodic-wrapped and north-folded before any field is derived from it.
- **Orlanski radiation ships, as an opt-in.** Per-layer implicit-upwind Orlanski radiation is `RAD_ORLANSKI` in `rdb_ocean_obc_baroclinic.F90`, chosen with `radiation_scheme = "orlanski"`. An older "deferred" entry in the archive is superseded (C15 in [section 17](#17-revision-notes)). What is still missing: a per-cell adaptive Orlanski for the barotropic `eta` (the Chapman edge uses one edge-mean value), restart state for `rx` and `u_prev`, and file-backed boundary data.

**Full notes in the archive:**

- [boundary-condition dispatch](CAPABILITIES_ARCHIVE.md#a24)
- [horizontal grids, the tripolar north fold, cap poles and the supergrid reader](CAPABILITIES_ARCHIVE.md#a25)
- [interior-sponge targets](CAPABILITIES_ARCHIVE.md#a26)

## 8. Surface forcing and tides

| Feature | Status | Key knob | Limits |
|---|---|---|---|
| Wind stress | Shipped | `[ocean.topo] wind_config`, `[ocean.vmix] direct_stress`, `hmix_stress` | Analytic profiles or a file. MOM6 `DIRECT_STRESS` spreads it over `hmix_stress` metres. |
| Surface heat and salt flux (scalar) | Shipped | `[ocean.thermo] q_heat`, `q_salt` | Stamped into the top layer (`k = nz`). |
| Surface-flux component set | Shipped, opt-in | `[ocean.forcing] enable_components` | Mass fluxes carry enthalpy and salt bookkeeping but do **not** change column mass. `salt_flux` stays virtual. |
| Surface fresh-water flux (virtual) | Shipped, opt-in | `[ocean.forcing] freshwater = "virtual"` | `-S_surf*(lprec + fprec + evap + lrunoff + frunoff)` as a virtual salt flux; fixed column mass; needs `enable_components`; `"mass"` (real Boussinesq flux) is the next row. Not in `F`: `vprec`, `seaice_melt`, the cavity. Under SIS2-derived ice the rain on the ice-covered share is not delivered (the ice takes snow only). Snowfall on open water freshens but its latent heat of melting is not charged. No global net-zero compensation: a regional/global mean `P-E` drifts the mean salinity (no runoff is wired). The file reader (`[ocean.dataovr] evap/lprec`) feeds `F` too. Bit-identical on 1, 2 and 4 ranks (`bulk_flux_fw`, `bulk_flux_ice_fw` of `test_ocean_decomp_bitid_mpi`). Refused with SIS2-derived ice at `ncat = 1` (lumped `aice0 = 1` would deposit the whole cell's P-E under full cover) and with `[ocean.ice] snowfall /= 0` (that path already dilutes and charges the open-water snow). No limiter in the deposit: a very thin first live layer under a large `F` can go negative in salinity (same exposure as the ice path; `[ocean.ice] bound_salinity` floors it). With `dt_therm_ratio > 1` `salt_fw` is built from the interval-mean P-E (see the "Surface flux at `dt_therm_ratio > 1`" row). |
| Shortwave penetration | Shipped | `[ocean.thermo] sw_pen_frac`, `sw_source`, `sw_transmission` | Two-band transmission shared by the deposit and both boundary-layer schemes. `sw_source = "q_sw"` needs `enable_components`. Inert at `sw_pen_frac = 0`. |
| Shortwave penetration, chlorophyll-dependent (Manizza et al. 2005) | Shipped, opt-in | `[ocean.thermo] sw_scheme = "manizza05"`, `sw_chl_file`, `sw_chl_var`, `sw_nbands`, `sw_blue_frac`, `sw_opacity_coef`, `sw_chl_power`, `sw_opacity_land` | Whole shortwave band-absorbed (0.42 visible split blue/red, 0.58 near-infrared) with per-column opacities from a monthly-cyclic chlorophyll climatology; one transmission shared by the deposit, KPP `B_0` and the EPBL ledger. Total shortwave only (no separate visible/near-infrared forcing). The climatology is a 365-day year (no leap years, no calendar) and model `t = 0` is 1 January. Multi-rank: the windowed chlorophyll read's seam ghosts are exchanged (MPI / periodic wrap / tripolar fold) before the opacities are derived, bit-identical to one rank. The gate (`manizza` case of `test_ocean_decomp_bitid_mpi`) is a walled 100 m, 8-layer basin: the periodic wrap and the tripolar fold are reached only through the shared centre-field exchange helper (also used by the SSS target), not by this case. The `PEN_SW_FLUX_ABSORB` floor (2.5e-11 degC m/s remainder dump) is not applied; the dropped heat is negligible. |
| Surface buoyancy restoring | Shipped, opt-in | `[ocean.restore]` | Scalar targets, and file-based SSS restoring (OM3 `RESTORE_SALINITY`): time-varying target on the model grid, salt-flux form `F = rho0 w dS`, per-cell clamp `max_delta_sss`, optional global net-zero by scaling or area-mean subtraction (EFP sums, decomposition independent); multi-rank is covered by the `sss_restore` case of `test_ocean_decomp_bitid_mpi`. Temperature file restoring is not implemented (OM3 has it off). |
| Time-varying NetCDF forcing | Shipped, opt-in | `[ocean.dataovr] enable` | Eight tags: `tau_x`, `tau_y`, `heat`, `salt`, `evap`, `lprec`, `lrunoff`, `frunoff`. Files must already be on the model grid. One time mode is shared by all tags. The runoff tags (kg m-2 s-1, wet cells only: a value on a land cell aborts, rank-uniformly) need `freshwater = "virtual"` or `"mass"`, are refused under `"none"`, and carry no atmosphere prerequisite; build the files with `tools/om_runoff_to_model.f90`. |
| Atmospheric pressure loading (inverse barometer) | Shipped, opt-in | `[ocean.psurf] enable` | The version 1 fill is a uniform scalar, which is inert. Needs `enable_components` and the split solver. Composes with `bt_halo > 0` (the wide fast loop gets `eta_forcing` copied in and exchanged once per solve). |
| `p_surf` in the in-situ EOS pressure | Shipped, opt-in | `[ocean.psurf] in_eos` | The ice-shelf seam. See [section 10](#10-ice-shelf-cavities). |
| Equilibrium tide and scalar SAL | Shipped | `[ocean.tides]` | Scalar SAL is refused under a cavity. |
| Boundary-tide nodal correction | Shipped | `[ocean.bc] obc_tidal_nodal` | – |
| Geothermal bottom heat | Shipped, opt-in | `[ocean.geothermal] enable`, `q_geo` | Constant flux, heat only. |
| Bulk aerodynamic fluxes (Large and Yeager) | Ocean side wired (OM3 C2c-3a) | `[ocean.bulk_flux] enable` | Driven by the prescribed atmospheric state (requires `[ocean.atm_forcing] enable`); multi-rank bit-identical (`bulk_flux*` cases of `test_ocean_decomp_bitid_mpi`); the sea-ice seam is C2c-3b. See the bulk-flux row above. **Seam ghosts of the assembled flux:** the bulk consumer, a `[ocean.dataovr]` heat/evap/lprec/salt reader under `enable_components` and the ice-shelf cavity bands (`heat_cavity`/`salt_cavity`) write their components on physical cells only, while KPP and EPBL read the assembled `Q_heat`/`Q_salt` (and `sw_net` under `sw_source = "q_sw"`) in the GHOST columns and the momentum viscosity averages that ghost `kv` into the first owned face. Whenever the component set is on, the engine therefore exchanges `Q_heat` and `Q_salt` after each thermo-step assembly and `sw_net` after each formation (MPI, periodic wrap, tripolar fold, scalar copy; two exchanges per thermo step plus one per outer step under `q_sw`), with no per-filler flag: where every ghost already equals its owner's value the exchange rewrites identical bits (measured: ghost change exactly 0 in the sea-ice and closure decomposition groups, in all 290 ctest tests other than the bulk/data-override/cavity cases, and 35/35 goldens unchanged), so a new filler cannot forget it. **Configurations whose answers change** (a bug fix, at the seam only): bulk forcing, data-override fluxes under components, and the ice-shelf cavity (ghost `Q_heat` error 3e-4 to 7e-4 relative before; `cavity_zfixed` 7e-6 and has no boundary-layer reader). Sea-ice-only, constant-flux and every other measured configuration are unchanged. With components off the data-override reader exchanges the `Q_heat`/`Q_salt` it writes, and the C-API setters `rdb_ocean_set_heat_flux`/`set_salt_flux` exchange theirs; `rdb_ocean_set_wind` now runs `ocean_seam_refresh_surface_stress` (ghost faces, and `stress_mag`, hence `u_*` for KPP/EPBL, which previously kept the configure-time wind). A warm restart repairs the ghosts at setup, so a checkpoint written before this fix resumes correctly. Gates: `bulk_flux_bl*` cases of `test_ocean_decomp_bitid_mpi` (KPP, EPBL, KPP + `q_sw`, tripolar fold with `px > 1`, `dt_therm_ratio = 2` with `diabatic_first = false`), `test_ocean_surface_flux_seam` (serial periodic: ghost flux and `sw_net` equal the wrapped interior and the run is invariant to a half-period roll, for KPP, EPBL, `q_sw` with KPP and EPBL + `epbl_sw_ctke`, bulk + data-override salt, components-off data-override heat, the cavity bands, and the API setters) and the `restart_engine_*bulk_boundary_layer`/`old_checkpoint` cases. **Still open (own issue):** `p_surf_atm` is filled on physical cells only (unread today, so no effect). |
| In-model lat-lon regridding weights | Shipped, library + provider | – | `rdb_regrid_latlon`: bilinear and first-order conservative, onto spherical, supergrid or tripolar grids; decomposition bit-identical. Wired into the prescribed atmospheric-state provider below (not yet into `[ocean.dataovr]`). No `patch` variant. |
| Prescribed atmospheric state (JRA55-do) | Shipped, opt-in | `[ocean.atm_forcing] enable` | Nine fields (`tas, huss, uas, vas, psl, rlds, rsds, prra, prsn`) time-blended off the shared multi-file reader and regridded onto the model T-grid every step. `rsds` defaults to `sw_interp = "coszen"`: the 3-hour interval mean of the bucket CONTAINING the model time (`sw_offset_s = +5400`, records are stamped at the bucket centre) is held (not blended) and reshaped by the exact step-mean / bucket-mean ratio of `max(0, cos Z)` (closed form; `Sum rsds*dt = rsds_rec*3h` per bucket when `dt` divides 3 h, `rsds <= rsds_rec*3h/dt`, exactly 0 at night. The window `rsds` is evaluated over need not divide the 3 h interval nor start on any grid of the UTC clock (the engine passes the dynamic step `[t, t + dt)` at every `dt_therm_ratio`; the N per-step values are averaged by the surface-flux interval accumulator, which is the mean over the thermo interval): a window across an interval edge is split there and each piece takes its own interval's record times its share of that interval's `max(0, cos Z)` integral, so the energy of every interval is still delivered exactly for any tiling of time by windows (the neighbouring record comes from two extra held registrations of the same files, so repeat-year wrap and per-rank windows work; nothing extra is checkpointed). A window LONGER than the interval is refused at configure (`--validate-only` reports it; with the interval accumulator the engine's window is the step, so the `dt * dt_therm_ratio <= interval` configure check is now conservative). The CICE-port sea ice, which steps every outer step, reads the per-step `rsds_step` (the same redistribution over `[t, t + dt)`), so the steps of one thermo interval deliver the ocean window's energy once; before this it received the window mean on the thermo step and the per-step value on the others, a total that did not equal the window energy at `dt_therm_ratio > 1` (answers of existing ice + coszen + ratio > 1 runs change; ratio 1 is bit-identical). Spencer 1971 Fourier fit for declination + equation of time; `orb_year` reserved for a future Berger 1978 orbital model, refused non-default). `sw_interp = "linear"` falls back to a plain blend, like every other field. Both consumers are shipped: the OCEAN bulk-flux consumer (OM3 C2c-3a, `rdb_ocean_bulk_forcing`, required together with `[ocean.bulk_flux] enable`) and the SEA-ICE seam (OM3 C2c-3b, `ice_atm_forcing_from_atm`, dispatched automatically in place of the scalar restoring filler whenever atm forcing is on and sea ice is enabled) -- refused with a cartesian grid (nothing to regrid onto) and with `[ocean.dataovr]` tau/heat/evap/lprec files set. |
| File-driven `p_surf` (reanalysis pressure) | Not implemented | – | `p_surf` is not one of the six tags. Adding it is a `register_tag` entry plus a destination slot. |
| Sea-ice mass loading into `p_surf` | Not implemented | – | The `eta_ib` seam is in place for it. |
| Surface flux at `dt_therm_ratio > 1` | Shipped, on whenever the ratio is > 1 | `[ocean.vmix] dt_therm_ratio` (no knob) | The thermo step spends its surface flux over `N*dt`, so `Q_heat`, `Q_salt` and (under `freshwater = "mass"`) `fw_net` are assembled from the TIME MEAN of the atmosphere / data-forcing components received during the interval (the standard coupled-model treatment), not from the one dynamic step before the assembly. Accumulated per step after the fillers (`ocean_surface_flux_accumulate`) and turned into means at the assembling `engine_step_finalize`: `q_sw`, `q_lw`, `q_lat`, `q_sens`, `q_fus`, `q_fus_rof`, `heat_added`, `evap`, `lprec`, `fprec`, `lrunoff`, `frunoff`, `salt_flux`, `heat_content_lprec`, `heat_content_fprec`; `fw_virtual_step`, the assembler and the seam refresh then run unchanged. Deliberately NOT averaged: wind stress (per step), the sea-ice components (`sw_ice`, `heat_ice`, `salt_ice`, `seaice_melt`, `heat_content_seaice_melt`, already thermo-window quantities of the ice step), the cavity bands, `vprec` and the other enthalpy terms (no filler writes them). `sw_net` is formed at the assembly from the mean `q_sw` plus `sw_ice`, so it is the shortwave inside `Q_heat` (the per-step formation is skipped). The coszen window handed to the atmosphere is the plain dynamic step; the sea ice reads `rsds_step` as before. The samples are those of the `N` dynamic steps that precede the assembly, and the assembly is spent by the NEXT thermo step. With `diabatic_first = true` (thermo steps `0, N, 2N, ...`) the assembly after steps `0..N-1` is spent at step `N` over the interval `[N dt, 2N dt)`: the mean lags the interval it is spent over by a full interval (`N*dt`), which conserves energy but shifts the diurnal phase. With `diabatic_first = false` (thermo steps `N-1, 2N-1, ...`, the OM3 order) the assembly after step `N-2` is spent at step `N-1`, so the lag is about one step; the first interval has `N-1` samples (steps `0..N-2`), every later one `N`. The wind stress is not averaged, so it is never lagged. The sums, their count and `sw_net` are restart state (`sf_accum`, `sf_accum_n`, `sf_sw_net`), registered only at ratio > 1, so a checkpoint mid-interval resumes bit-identically. At `dt_therm_ratio = 1` nothing is allocated or run (bit-identical). Diagnostics of the accumulated components (`evap`, `lprec`, `fprec` are the exposed ones) read the interval mean on the assembling step and the per-step value on every other step, so a time-MEAN diagnostic of them mixes the two at ratio > 1; the assembled `fw_net`, `Q_heat`, `Q_salt` diagnostics are the interval quantities. The river-mixing runoff `sf%runoff` (EPBL `rivermix_depth`) stays the per-step value while `fw_net` uses the mean. A resume at ratio > 1 from a checkpoint without `sf_sw_net` (written at ratio 1 or before this fix) forms `sw_net` once from the first resumed step's `q_sw + sw_ice`, so it is never zero against the restored non-zero `Q_heat`; it is then that single step's value until the next assembly (the per-step `q_sw` of the checkpoint is not restart state, so the shortwave inside the restored `Q_heat` cannot be rebuilt). Limits: a data-override file that writes `Q_heat`/`Q_salt` directly (`heat_to_component = false`, components off) is still sampled. | `test_ocean_surface_flux_interval_mean` (assembly of means, energy closure, empty sums, ratio-1 inert, engine wiring for both interval orders, restart registration), `test_ocean_decomp_bitid_mpi` (`cice_ice_bulk_cz*`) |
| Surface fresh-water MASS (open ocean) | Shipped, opt-in | `[ocean.forcing] freshwater = "mass"`, `fw_evap_cfl_limit = 0.8` | `lprec`, `fprec`, `evap`, `lrunoff`, `frunoff` (and the `seaice_melt` slot, which the CICE-port hand-off fills with the ice's `fresh` window mean; `vprec` has no filler) move REAL volume into / out of the first live layer, with the evaporation pass-down down the column; T is untouched (layer-temperature enthalpy, content booked into the heat budget), S / pseudo-salt / passive tracers / age keep their content and so dilute / concentrate. KPP/EPBL still see the virtual fresh-water buoyancy (`Q_salt`; the tracer deposit reads `Q_salt_tracer`). Runs in-stage (ssp_rk2, pred_corr) and on the deferred OM3 interval order (`dt_therm_ratio > 1`, `diabatic_first = false`, windowed tracer advection). Console mass budget closes (`mass_src` is EFP per owned cell, so rank-count independent); bit-identical on 1, 2 and 4 ranks incl. across the tripolar fold and a mid-window restart (`bulk_flux_fw_mass*`, `fw_mass_deferred`, `fw_mass_thin`, and the runoff cases `runoff_mass*`). Sea ice: only the CICE-port scheme with `update_ocn_f` + `[ocean.psurf] ice_load` (next row); refused with the SIS2-derived ice, the cavity, wet/dry, `eulerian_z`, `lagrangian`, the unsplit solver (`n_inner < 1` without `auto_n_inner`/`dtbt`: it has no remap and no `bt_eta` re-derive), and `dt_tracer_advect_ratio > 1` with the in-stage order. **Timing:** the fresh-water flux is ONE assembled snapshot (`fw_net`) spent over the whole thermo interval, built from the interval MEAN of the per-step fluxes at `dt_therm_ratio > 1` (row "Surface flux at `dt_therm_ratio > 1`"); in the in-stage orders (`ssp_rk2`, `pred_corr`) the stage spends the PREVIOUS assembly, so the first thermo interval after a cold start gets no fresh water and runoff lands one thermo step after it is read; the deferred order (`diabatic_first = false`) assembles and spends in the same block, with no lag (gate `fwm_absolute_time_factor`: total volume change equals `F*A*t` to round-off, 11 of 12 outer steps in-stage, 6 of 6 intervals deferred). **Limits:** evaporation never takes a layer below `2*H_VANISHED` (the request passes down), `fw_evap_cfl_limit = 1` is refused; a wet column whose every layer is at or below `H_VANISHED` silently drops its P and E (not counted); under the accepted deferred + windowed (`dt_tracer_advect_ratio > 1`) combination the mass step is a second writer of `h` between windows beside the remap, exact only when the drain carries no leftover transport into the next window. **River mixing** (OM3's `RIVERMIX_DEPTH`) is `[ocean.epbl] rivermix_depth`, EPBL only. **Not yet:** a multi-file (IAF) runoff list, rigid sea ice (`USE_RIGID_SEA_ICE`), a global-mean `P−E` balance knob (sea level drifts with the forcing imbalance; there is no mass-neutral option). A column whose whole live stack cannot supply the evaporation (at `fw_evap_cfl_limit`) aborts the run, rank-uniformly, instead of silently clamping. The latent heat of fusion of frozen runoff is its own component, `q_fus_rof = -L_f*frunoff`, written by the runoff reader. Meltwater under a shelf has its own mass form. |

### Notes

- **The dataovr tags.** `tau_x` and `tau_y` feed the C-grid face stress. The stress file must carry `nx_phys+1` x-face values and `ny_phys+1` y-face values. `heat` and `salt` go to `Q_heat` and `Q_salt` directly, or to the `heat_added` and `salt_flux` components when `enable_components` is on. The sea-ice coupler writes its own `heat_ice`, `salt_ice` and `sw_ice` components (summed by the assembler next to `heat_added`, `salt_flux` and `q_sw`), so a reader or the bulk consumer and the ice both arrive, once each. With `enable_components` OFF the reader writes `Q_heat`/`Q_salt` directly and would clobber the ice coupler's overwrite, so a heat or salt file with sea ice and components off is REFUSED at configure (`enable_components = true` resolves it). With `sw_source = "q_sw"` the penetration, the KPP shortwave coupling and the EPBL shortwave TKE term all read `sw_net = q_sw + sw_ice` (formed once per step), so open-water and under-ice shortwave both penetrate. `evap`, `lprec`, `lrunoff` and `frunoff` exist only in the component set. `lrunoff`/`frunoff` are mass fluxes into the ocean on WET cells (the offline tool moves land values to the nearest wet coastal cell and asserts the total); `frunoff` also writes its latent heat `q_fus_rof = -L_f*frunoff`. A runoff value on a land cell is fatal (checked at the first read and whenever a new record is read; the mass would vanish silently), the runoff tags are refused under `freshwater = "none"` (inert there) and together with an ice-shelf cavity (the assembler's open-fraction twin would drop covered-cell runoff).
- **No interpolation.** The reader does no horizontal interpolation, no vertical remap of a source z axis and no calendar. A per-tag time mode is the known follow-up.
- **Sea ice and wind.** Under `scheme = "sis2"` the sea-ice atmospheric stress snapshot is taken once at configure, so it does not follow a time-varying wind. Under `scheme = "cice"` with a prescribed atmosphere the ice and the ocean read the current wind every step.
- **Inverse barometer.** An atmospheric high depresses sea level about 1 cm per hPa. The term lands on the barotropic `eta_forcing` seam shared with the tide and SAL. Only the gradient of `p_surf` is physical, so a uniform load changes nothing. A genuine load needs `p_surf` wired up as a dataovr tag.
- **Tides.** Internal-tide drag on the barotropic mode ships separately, as `[ocean.bt] wave_drag` (see [section 4](#4-dynamical-core)).
- **A collapsed top layer follows the first live layer.** The surface flux deposits, shortwave, restoring, assembler SST, bulk-forcing u/v/SST and the sea-ice frazil, frazil-uptake and basal-flux kernels follow the first live layer (`rdb_vl_first_live`), so a top layer that collapses at run time (rho or Lagrangian coordinates, wet/dry, outcrops) does not swallow the flux. KPP (surface reference velocity/buoyancy, bulk-Ri depth origin, `lv1_sw` transmission, `eos` α/β, overlay depth), EPBL (cTKE seed, `B_0`, sweep start; interfaces above the first live layer carry no mixing) and the ideal-age surface reset (dead layers above are left untouched) do the same. Left on `k = nz`: the near-surface depth walks of `kv_ml_invz2` and the convective adjustment, where a dead layer shifts the depth by at most `H_VANISHED`, the sea-ice drag's ocean-current slices, the ice transport's surface-velocity sampler (`u_face_x_layer(:, :, nz)` when ice dynamics is off), and `mld_density`, which scans from the static `k_top` rather than the run-time first live layer.
- **Coszen: Spencer (1971), not Berger (1978).** The diurnal shortwave factor's declination and equation of time come from Spencer's fixed-coefficient Fourier fit (accurate to about 0.01 degrees in declination and a few seconds in time, no year dependence). It does not track the slow (multi-millennial) drift of eccentricity and obliquity a Berger (1978) orbital-parameter model would give for a specific `orb_year`; the knob is reserved for that upgrade and a non-default value is refused rather than silently ignored.

**Full notes in the archive:**

- [wind, heat, salt, tide and pressure-loading entries in the original wording](CAPABILITIES_ARCHIVE.md#a27)
- [the time-varying NetCDF reader and file-backed surface forcing](CAPABILITIES_ARCHIVE.md#a28)
- [surface stress, heat and salt flux, the flux component set and geothermal heat](CAPABILITIES_ARCHIVE.md#a29)
- [what is not shipped in forcing, and the tides deferral note](CAPABILITIES_ARCHIVE.md#a30)

## 9. Sea ice

Two sea-ice schemes sit behind `[ocean.ice] enable` (default off, so byte-identical), selected by `[ocean.ice] scheme`:

- **`scheme = "sis2"` (the default).** A port of SIS2 under `src/core/ice/`: a high-quality dynamical core and column model, **not** a complete sea-ice model. The physics that is there can be trusted. What is missing is most of the ice mass budget: no ridging, no melt ponds and no lateral melt. It is the default, bit-identical to every earlier release, and the only scheme that runs on more than one rank or under a tripolar fold.
- **`scheme = "cice"`.** The CICE6/Icepack-derived scheme: thermodynamics, thickness-distribution remap, ridging and lateral melt of the reference model. It runs end to end on any rank count on walls, periodic edges and the tripolar north fold, with a uniform or a prescribed atmosphere, and carries a named-term conservation ledger (any rank count: global numbers, bitwise the one-rank ones). It is not the default, and its limits are listed [below](#the-cice-derived-scheme-scheme--cice). The default flips only after the OM3 validation.

### The default scheme (`scheme = "sis2"`)

| Feature | Status | Key knob | Limits |
|---|---|---|---|
| Winton (2000) two-layer column thermodynamics with enthalpy | Shipped | `[ocean.ice] enable`, `nk_ice = 2` | Stefan melt verified to under 1 %. |
| Multi-category ice thickness distribution (ITD) restore | Shipped | `ncat > 1` | Whole-category shift, not a Lipscomb (2001) remap. SIS2 does not ship one either. |
| Category ice and snow transport | Shipped | `[ocean.ice] transport` | `compress_ice` is not a ridging scheme. |
| C-grid EVP rheology | Shipped | `[ocean.ice] dynamics` | Refused with any open, tidal, sponge, clamped or Chapman edge. Runs across a tripolar fold on any `px` (A6, #164; A7, #143; needs `nghost >= 2`). |
| Frazil bank and uptake | Shipped | `[ocean.ice] frazil_column`, `pressure_dependent_frazil`, `reclaim_frazil` | Default checks only the surface layer (the first live layer, `rdb_vl_first_live`) at p = 0. `frazil_column` sweeps the whole column bottom-up with a rising carry; `pressure_dependent_frazil` uses the hydrostatic layer-centre pressure (surface pressure ignored). OM3 `HFREEZE` is `[ocean.ice] hfreeze` (default -1 = off): the melt-potential provider `ice_melt_potential` fills `ice%frzmlt` (signed, W/m2) from the bank and the heat above freezing over `min(hfreeze, h_bl)`; nothing consumes it until the CICE coupling PRs. |
| Salinity floor | Shipped, opt-in | `[ocean.ice] bound_salinity`, `min_salinity` | Top layer only, non-conserving. |
| Ice-to-ocean coupling | Shipped | – | Default (`freshwater = "none"`/`"virtual"`): salt is closed (virtual), heat is closed incl. transmitted shortwave, no mass coupling, no loading. With `freshwater = "mass"` and `scheme = "cice"` (needs `update_ocn_f`, `[ocean.psurf] enable` and `ice_load`): REAL mass hand-off. **Sea ice (`scheme = "cice"` only) is accepted** when `[ocean.ice_thermo] update_ocn_f = true`, `[ocean.psurf] enable` and `ice_load = true`: the ice's water is `seaice_melt = fresh` (window mean, + melt), `salt_ice = 1000*fsalt` alone, the rain through the ice stays in `fresh` (open share via `lprec`, covered share via `fresh`: the whole precipitation once), and the ice and snow weight `g_bt*(rho_i*vice + rho_s*vsno)` rides the surface pressure through the `eta_forcing` seam (`sf%p_ice_load`, carried restart state `sf_p_ice_load`: its THERMODYNAMIC change is rebuilt on the outer step that DELIVERS the water, from the ice state that water came from (the in-stage orders deliver at step `kN` the hand-off of ice step `kN-1`, the deferred order at step `kN-1` the hand-off of ice step `kN-2`, and the load is rebuilt at the end of that same dynamics step), while the ice's DRIFT, which moves no water, reaches it on the step the transport moves the ice (`ocean_surface_flux_ice_drift_begin`/`_end` around the CICE-port transport), so the next ocean step and the next ice tilt read the same load). `p_surf` is the configure seed (`p_surf_const`) plus this weight and NOTHING else by default: the bulk forcing's sea-level pressure joins it only with `[ocean.psurf] atm_load` (seam ghosts exchanged every step, periodic wrap and tripolar fold included). The cold start is lowered by the water the ice's weight displaces (`ice_load_balance_ic`, default on; never on a warm restart), so **eta under the ice is depressed by `M_ice/rho_0`** (an inverse-barometer response: sea-level diagnostics under ice read that much low, about 0.9 m per metre of ice. The ice's own sea-surface tilt then uses the pressure-loaded surface. The first hand-off of the deferred order covers `dt_therm_ratio - 1` ice steps, not `N`: it is accepted and delivered as exactly what the ice booked. Named ledger terms: the ice's salt mass (the Boussinesq ocean takes `fsalt` as concentration with no volume) and `H_mass_conv = cp*T*dM`. `scheme = "sis2"` stays refused. Gates: `cice_coupled_water_closure*`, `cice_salt_closure_mass`, `cice_heat_closure_mass`, `rain_split_sums_to_total`, `ice_load_no_flow`, `ice_load_follows_drift`, `ice_load_restart_exact` (`test_cice_closure`); decomposition `cice_ice_fw_mass`, `cice_ice_fw_mass_fold`, `cice_ice_fw_mass_led`. Limits: holding the DRIFT to the next delivery (the design until 2026-12) is NOT a bounded lag: weak ice sloshing at twice the hold period meets a load half a cycle out of phase, and on the global 1-degree OM3 case the oscillation grew to an 8 m sea-surface hole and TRANSPORT_NEG_AREA by day 109-127; the transport's own mass change therefore reaches the load every step. The ocean's open-water atmosphere is the interval mean of the per-step fluxes, each already weighted by that step's open fraction (for `scheme = "cice"` the aggregates, hence `aice0`, are rebuilt in the ice step's dynamics and hand-off hooks on every outer step, so the weight follows the ice at the per-step cadence; for the SIS2-derived scheme they are rebuilt only in the thermo block, so `aice0` is a value held for the interval), while the through-ice share is the window mean the ice delivers, so the two shares sum to the whole precipitation exactly only while the open fraction is steady over the interval (always, to the extent the ice cover is steady; for the SIS2-derived scheme also whenever the cover is unchanged between thermo blocks); the ice's own sublimation / condensation changes its weight while the ocean's water does not follow (`fresh` contains `evap`), a real sea-level step the ocean answers at gravity-wave speed (about 4e-6 m/s over 12 h in the test basin, `ice_load_no_flow`); rigid sea ice is not modelled. |
| Momentum conserved at fractional cover | Shipped, opt-in | `[ocean.ice] a_face_stress` | The default legacy form leaks `(1-a)(tau_a-fxoc)` per face. |
| Snowfall source | Shipped | `[ocean.ice] snowfall` | A uniform scalar rate, not a forcing file. Default 0. |
| Snow-ice flooding | Shipped, approximate | `[ocean.ice] snow_ice` | The converted ice takes the snow's enthalpy and zero salinity, so it is too cold and too fresh. |
| Ice initial condition | Shipped, analytic only | `[ocean.ice_ic] conc_config` | `"zero"` (default), `"uniform"` or `"latitudes"`. No file reader. |
| Ridging | **Not implemented** | – | `compress_ice` thickens ice in its own category, as SIS2 does with `DO_RIDGING=false`. |
| Melt ponds | **Not implemented** | – | Summer melt is biased low and the melt-albedo feedback is absent. |
| Lateral melt, floe-size effects | **Not implemented** | – | Marginal-ice-zone retreat is biased. |
| MPI decomposition | Shipped | – | Bit-identical to one rank on every split, including under a tripolar north fold with `px > 1` (the `sea_ice_fold` cases of `test_ocean_decomp_bitid_mpi`). |
| Restart | Shipped | – | Bitwise through the production engine path, on one rank and decomposed. |

### Why the missing pieces matter

- **No ridging.** Under convergence the ice thickens uniformly instead of building a thick ridged tail. The ITD is wrong in a convergent regime, and the EVP ice strength is biased with it. This bites hardest in convergent, near-shore and Antarctic-shear regimes. Porting SIS2's ridging option means vendoring Icepack. It is not a small follow-up.
- **No melt ponds.** The CSIM4 melting-albedo ramp is a crude stand-in.
- **Partial coupling.** The ocean's own background shortwave is not weighted by ice cover, and the ocean shortwave is a single broadband. The ice feels the full wind-stress snapshot, not a concentration-weighted drag law, unless `a_face_stress` is on.
- **Ice under a tripolar fold on `px > 1` folds once per field group.** The six category-state fields fold as six separate exchanges per site (batching them into one is a later performance step), and EVP adds one stress group plus one velocity-pair group per subcycle on the north rank row, so that row waits on latency the others do not.

**Full notes in the archive:** [overview, line counts and the full limits list](CAPABILITIES_ARCHIVE.md#a31)


### The CICE-derived scheme (`scheme = "cice"`)

Physics follows Bitz and Lipscomb (1999) (vertical thermodynamics, new ice), Lipscomb (2001) (linear thickness-distribution remap), Lipscomb et al. (2007) and Rothrock (1975) (ridging, strength), Steele (1992) (lateral melt), Briegleb and Light (2007) (CCSM3 shortwave) and Hunke and Dukowicz (1997), Bouillon et al. (2013) (C-grid EVP). Every ice step runs EVERY outer step (ice dt = outer dt, `ndtd = 1`) through `ice_step_cice` and its production hooks (`rdb_ice_cice_hooks`).

| Feature | Status | Key knob | Limits |
|---|---|---|---|
| Vertical thermodynamics, BL99, `nilyr` layers (OM3: 4), one snow layer | Shipped | `[ocean.ice] scheme`, `nilyr`, `[ocean.ice_thermo]` | Mushy thermodynamics, `calc_Tsfc = false`, prognostic salinity, delta-Eddington and SNICAR shortwave, melt ponds: not ported, refused at configure. Heat closes to the solver's own tolerance (`ICE_FERRMAX = 1e-3` W m-2 per unit ice area), not to round-off. |
| Thickness distribution (`ncat` categories) | Shipped | `ncat`, `kcatbound`, `constants_set` | Linear (Lipscomb 2001) remap only; the delta-function scheme is not ported. |
| New ice (frazil), lateral melt, ridging | Shipped | `[ocean.ice_thermo] update_ocn_f`, `[ocean.ice_ridge]` | Frazil mass and salt reach the ocean only with `update_ocn_f = true` (the OM3 value; the default is the upstream `false`, and then the ice gains mass and salt the ocean never loses). Half of the ridged snow goes to the ocean (a booked, named term). |
| C-grid EVP with the category strength | Shipped | `[ocean.ice_dyn] ndte`, `revised_evp`, ... | `ndtd = 1` only. The ice-ocean drag is folded IMPLICITLY into the surface row of the ocean's vertical friction (`implicit_ocean_drag`, default on) and the tilt reads the time-mean barotropic surface height (`tilt_ssh = "bt_mean"`, default): together they remove the 2-dt sea-surface-height flip of the explicit one-step-lagged coupling (`test_cice_ice_ocean_flip`); ice + ocean momentum is then not exactly conserved within a step, the `sin(w)` turning-angle part stays explicit, and a restart file without the four drag face arrays resumes with one explicit step. The dynamics kernel itself folds its face velocities under a tripolar north fold (one launch per subcycle; ghost rows are exact images, the solution is symmetric to round-off) and masks zero-area faces and corners at the bipoles, and the remap transport pairs its fold-row fluxes, but `scheme = "cice"` as a whole still refuses the fold (the engine hooks, the stress halo and the adapters are not gated across it). |
| Horizontal transport | Shipped | `[ocean.ice_dyn] advection` (`"remap"` default, `"upwind"`), `transport_buffer_mib` (`1024`) | Incremental remapping (Dukowicz and Baumgardner 2000; Lipscomb and Hunke 2004) or first-order upwind; both run in the engine's ice step. Remap needs `nghost >= 3` and a workspace of 5.1 GB at 1440x1152 with 5 categories and 7 layers (reconstruction and flux buffers are batched per category index under `transport_buffer_mib`; at least one category index per batch whatever the budget). Step time there on one V100: 131.6 ms (upwind 21.5 ms). The remap update clips a new area in [-puny, 0) to zero and books what it created or dropped in a per-step record and a run total that is restart state (`ice_remap_*`); the workspace logs its batch size and warns when one category index alone exceeds the budget. The transport alone (`ice_step_transport`) is decomposition-ready and fold-ready: on several ranks and across the tripolar north fold it equals the serial run bitwise (`test_cice_remap_decomp_mpi`: periodic channel, land across seams, the fold with `px = 1` and `px > 1`, every px x py layout of 1, 2 and 4 ranks), with every stop decision (including the configuration verdict and the conservation-sum flags) taken on global counts and the fold-row fluxes (area and every tracer) paired so that what leaves one cell enters its mirror cell in the same bits. The category BATCH of the flux buffers must be the same on every rank (the fold pairing is a collective per batch): `ice_transport_seam_bind` takes the minimum over the ranks, so binding the seam is REQUIRED before a multi-rank call, and tiles of different width under one `transport_buffer_mib` are covered (`fold_*smallbuf` cases). The counts in the step result (`n_cfl`, `n_nonfinite`, `n_neg`) are decomposition-dependent diagnostics (seam cells are counted by both ranks); only zero / non-zero is serial-equal. The `upwind` advection passes the same decomposition cases but its fold row is NOT paired (each side takes the flux from its own donor), so only `remap` is claimed across the fold; the scheme as a whole runs on several ranks on walls and periodic edges and is still refused with a fold (see the MPI row). |
| Atmosphere | Shipped | `[ocean.ice_atm] uni_*` (uniform), or `[ocean.atm_forcing] enable` + `[ocean.bulk_flux] enable` (prescribed) | The two together are refused. Wind-stress files (`[ocean.dataovr]`) are refused. |
| Hand-off to the ocean | Shipped | none | Window means at the ocean thermo step, in the virtual-salt form (`Q_salt = 1000 fsalt - S_surf fresh`) into the shared `heat_ice`/`sw_ice`/`salt_ice` components (the slots the SIS2-derived coupler also writes; never both in one run). The ocean volume is unchanged: the water is NOT given to it. The under-ice shortwave enters `sw_net`, so it penetrates under `sw_source="q_sw"` with `sw_pen_frac > 0`; without penetration it lands at the surface layer. No sea-surface loading. |
| Conservation ledger | Shipped, opt-in | `[ocean.ice] ledger` | Named terms per stage for mass, salt and heat, restart-carried, console line; see [the ledger](#the-named-term-ledger-of-scheme--cice) below. Off: nothing runs, bit-identical. |
| Restart | Shipped | none | Bitwise on the same rank count (N + checkpoint + N == 2N), including the averager mid-window and the ledger (its accumulators are global values, the same on every rank). A SIS2 checkpoint is converted once (same `ncat` and layer count required); an ocean-only checkpoint cold-starts the ice from `[ocean.ice_ic]`. |
| MPI decomposition | **Shipped, including the tripolar fold** (stages A and B) | `[mpi] px`, `py` | The whole step (ocean import, atmosphere, thermodynamics + ITD, C-grid EVP with the category strength, remap or upwind transport, ridging, ocean hand-off, checkpoint/resume) is bitwise equal to one rank on every `px x py` split at 2 and 4 ranks, owned cells of every restart-registry field plus the console ice totals (EFP): walls and a re-entrant channel, an interior land block on the rank seams, a lon-lat grid, a seed with an ice-free tile, the upwind advection, and the prescribed non-uniform atmosphere through the bulk forcing; cases `cice_ice`, `_wall`, `_island`, `_sph`, `_lat`, `_upwind`, `_bulk` and the ledger-on `cice_ice_led`, `_island_led`, `_r1_led` of `test_ocean_decomp_bitid_mpi`, each under both split schemes, write/resume leg (ghosts included) on the 4x1, 2x2 and 2x1 layouts. Added to the step: the T-cell wind stress is exchanged before the face hand-off (2 centre exchanges per ice step), one reduction of every hook status and of the thermodynamics verdict (up to 11 one-integer collectives per step), and one summed vector per error reduction (5 per step, plus a min and a sum on the abnormal path), so every stop, fatal error word and first offender is decided on a reduced value and every rank stops together (fault injection: a NaN area on one rank and an import refusing on one rank give the same verdict everywhere). Each exchange the scheme adds itself (stress, category-state halo) is shown to be needed by a negative control (`ice_mr_test_skip`), the stress one also under a y-only split. The named-term ledger runs decomposed too (its sums are EFP values combined over the ranks in one collective per step; the `_led` cases). Still refused at configure: the `upwind` advection across the tripolar fold (its fold-row face flux is not paired). **Stage B, the tripolar fold:** cases `cice_ice_fold`, `cice_ice_fold_edge` and `cice_ice_bulk_fold` (the 30 x 24 tripolar cap with land on the fold line; the last under the prescribed, regridded atmosphere of the bulk forcing; every `px x py` split at 2 and 4 ranks, `px = 1` local fold and `px > 1` distributed fold, write/resume leg) equal one rank bitwise, with negative controls for the T-cell stress pair folded as a scalar, its fold skipped, the fold-row flux pairing off, and the category-state halo skipped. The one defect found: the T-cell wind-stress pair crossed the fold as a scalar copy; it is a true vector (`ocean_fold_wrap_centre_vector_pair`, both components negate). One-rank correctness, which a decomposition test cannot see, is `test_cice_tripole`: the folded run equals the lower half of the doubled domain (walls, twice the height) under a rotation-odd wind to 2e-11 after 60 steps (ice state, ice velocity, ocean layers, surface fluxes and stress), the doubled domain stays rotation-symmetric to 2e-11, and the ice ledger closes through the fold. **GPU build:** the folded runs of that test run on the device too. They had aborted at step 2 with a fatal `ICE_ERR_TRANSPORT_CONSERV`: the rotation-symmetric state makes the corner velocity at a bipole zero by symmetry, but on the device (FMA contraction) it is `+-1e-20`, the departure point then sits on the side line of the edge frame with a tiny ordinate of the opposite sign, the computed axis crossing of `DL-DR` landed one ulp past the corner and missed every pinned-crossing test, and the edge kept the unadjusted area (off by 2e-6 of a cell area). Fixed in the case table (the crossing is held between the two departure points it lies between; see `rdb_ice_remap_geom`), gated by `degenerate_corners_device_vs_host` in `test_cice_remap_geom`, which fails on the host without the fix. The fold-pairing group `(ng+1)*nbatch*(1+ntrace)` is reserved at engine setup (the transport seam is bound there; a workspace re-initialised for a new run also resets its seam), so no fold buffer grows mid-run. One-rank real-cap evidence: `test_cice_tripole` `real_cap_fold_row_consistent` (30 x 24 cap, land on the fold row, a non-symmetric geographic wind plus an ocean wind: fold-row slots antisymmetric for the vector quantities, symmetric for the scalars, residual 0 to 2e-16; the scalar-rule fault gives 2.0). `advection = "upwind"` across the fold is refused by `ice_config_check` and, for a caller that skips validation, by the transport (`TRANSPORT_CFG_FOLD`). Per ice step the fold adds one exchange group on a split fold row (the stress pair); everything else rode existing exchanges. Not covered by a case: a SIS2-to-CICE checkpoint conversion on several ranks, `kcatbound`/`ncat`/`nilyr` other than 5/4, a tile narrower than `nghost + 1`, GPU + MPI (the new exchanges are the ocean's device-resident ones, untested on a device), exchange timing. The per-rank restart scalars `ice_remap_*` (the remap clip record) are rank-local partial sums over the owned cells, each rank writing and reading its own (a restart resumes on the same decomposition only); reducing them is a follow-up. Transcendentals are not on the list of risks: every `exp`/`log`/`atan`/`sin`/`cos`/`pow` in the CICE kernels is the reproducible `rdb_safe_math` body (`tools/check_safe_math.py --all --strict` is 0 and `tools/check_no_vector_math.py` finds no `libmvec` reference in the ice objects). The C-grid EVP alone (`[ocean.ice] dyn_scheme = "cice_c"` under the `"sis2"` thermodynamics) runs on any rank count too, with the tripolar fold and `px > 1`: one bundled face-pair exchange per subcycle, everything else recomputed in the ghost rings, `nghost >= 3`; cases `sea_ice_cdyn*`. The assembled `Q_heat`/`Q_salt` (and `sw_net` under `sw_source = 'q_sw'`) that KPP and EPBL read in the ghost columns are refreshed for every path after the assembly (`ocean_seam_refresh_surface_flux` in `engine_step_finalize`; bulk forcing writes physical cells only), so the scheme needs no exchange of its own for them; `scheme = "cice"` + bulk forcing + an active boundary layer is gated by `cice_ice_bulk` and, with penetrating shortwave from `q_sw` (through-ice shortwave feeding `sw_net`), by `cice_ice_bulk_sw`, next to the general `bulk_flux_bl*` cases. |
| Wet/dry, ice-shelf cavity, open/tidal/sponge/clamped/Chapman edges | **Not supported** | – | Refused at configure (walls, periodic or the tripolar fold only). Also refused: `nghost < 3`, `ndtd /= 1`, `enable_thermodynamics`/`enable_components` off, `hfreeze <= 0`, `dynamics`/`transport` off. |
| Melt ponds, floe-size distribution, seabed stress, other rheologies | **Not implemented** | – | Not ported. |

**Known limits of the hand-off (named; the closure test reports their size as diagnostics).** Precipitation on the open fraction is enthalpy-only in the ocean today (no mass, no salt), so rain through the ice is removed from the virtual-salt dilution, snow on open water never freshens the ocean, while snow stored on ice does when it melts. The enthalpy of rain on the ice-covered fraction (`cp SST frain aice`) is not delivered (0.14 W m-2 equivalent in the closure test, below 1 W m-2 near freezing). Both go away with the real-mass coupling. The stress the ocean diagnoses after the ice step is the hand-off blend, not the top-of-step blend its dynamics consumed. The first outer step after a cold start hands the ocean the bare wind.

#### The named-term ledger of `scheme = "cice"`

`[ocean.ice] ledger = true` makes the step probe the conserved totals (ice and snow mass, salt `rhoi vice Sref 1e-3`, enthalpy) and the flux accumulators between its stages, so every change of a total is booked to a NAMED term: `therm1` (atmosphere exchange, ocean exchange, snowfall, sublimation), `remap` (rain pass-through), `newice`, `lateral`, `cleanup` (zaps), `dynamics`, `transport` and `ridging`. Sums are EFP reproducing sums (Hallberg and Adcroft 2014), independent of the summation order and so restart-safe (bitwise). [How to read it](howto/read_ice_ledger.md). **Several ranks.** Every probe keeps this rank's EFP value; ONE collective per ice step (`seam_sum_efp` over a vector of 67 values, bins and poison counters) then makes every total, flux term, source, residual, scale and the cumulative accumulators GLOBAL, bitwise the one-rank numbers on every `px x py` split (cases `cice_ice*_led` of `test_ocean_decomp_bitid_mpi`, also after the write/resume leg); a NaN summand on any rank reads NaN on every rank. The restart accumulators are global values, identical on every rank. **Named terms added.** The remap transport's clip record (cells clipped to zero area, the area created, the ice and snow volume and enthalpy dropped where the new area is 0) is booked as a source of the `transport` stage (per-cell planes, EFP-reduced); the ITD clean-up zaps (small areas, the round-off excess `aice > 1`, near-empty cells, out-of-range snow) are the ocean-ward flux of the `cleanup` stage (and of the post-transport clean-up in `transport`), reported as `cum_zap`; the thin-snow enthalpy reset is REPORTED as a diagnostic term (`snow_reset`, energy added before the thermodynamics' own check; part of the `therm1` heat residual, NOT subtracted from it). The step's solver bound `0.9 ICE_FERRMAX dt sum(A aice_init)` is a ledger value too. What `cum_zap` covers: the `cleanup` stage plus the post-transport clean-up in `transport`; the post-ridging clean-up's zaps are in the `ridging` stage's flux (with the ridged snow lost to the ocean) and not in `cum_zap`. **Not booked:** with `advection = "upwind"` there is no clip record, and the first-order scheme's own sub-`puny` loss (a new area in `(-puny, 0]` unpacked as 0 with its volume, at most `puny` times the thickness per cell) stays in the `transport` residual. Measured residuals (relative to the sum of the absolute terms of the line, `test_cice_closure`; the coupled heat line is tested against the solver tolerance as a bound, see below):

| Check | Result |
|---|---|
| Every stage, mass and salt | below `1e-11` (measured `3e-14` to `1e-12`) |
| Every stage, heat, except `therm1` | below `1e-11` (measured up to `5e-13`) |
| Heat in `therm1` | within `1.1 ICE_FERRMAX dt A aice` plus the thin-snow reset below (measured 0.37 to 0.81 of the bound in the column runs): the BL99 solver tolerance, never round-off |
| Hand-over = ocean's assembled fields (heat, shortwave, virtual salt), cell by cell | `5e-16` |
| Coupled closed basin, ocean + ice, salt | `4e-12` to `7e-12` |
| Coupled closed basin, ice mass change vs the atmosphere's exchange and the booked `fresh` | `2e-16` to `7e-16` (the ocean has no water budget under virtual salt: its receipt is the salt dilution above, read from its S/h arrays) |
| Coupled closed basin, ocean + ice, heat (against the delivered atmosphere, the open water rebuilt from the bulk-forcing outputs, the frazil clamp from the ocean's own accumulator; the solver tolerance is a BOUND) | residual `1e-9` to `9e-4` of the bound `1.1 ICE_FERRMAX dt sum(A aice)` without frazil; with a supercooled ocean the `therm1` residual reaches 1.2 of the bound until the thin-snow reset (below) is named: afterwards `4.6e-2` of it |
| Dynamics only (EVP, transport, ridging, thermodynamics skipped) | mass, salt, energy conserved to `6e-16`; EVP changes no total |

**The sign of the new-ice energy.** New ice is the pure latent enthalpy `-rhoi Lfresh` per volume (Bitz and Lipscomb 1999), so freezing a frazil bank of `E` joules LOWERS the stored ice energy by `E` (the ocean's clamp warmed the water back to freezing and kept the heat in its bank). The ledger's `newice` heat term is `-rhoi Lfresh dt sum(A frazil_vol)`, equal to minus the bank the ocean paid to `1e-15`; the earlier plan text with a plus sign was wrong.

**Named terms of the coupled budget** (reported or bounded, never folded into a tolerance): the BL99 solver residual (a bound, `1.1 ICE_FERRMAX dt sum(A aice)`); the **thin-snow enthalpy reset** (upstream behaviour kept verbatim): the vertical-profile initialisation sets snow thinner than `hs_min` to the melting enthalpy `-rhos Lfresh` before the thermodynamics' own energy check forms its initial energy, so that check cannot see the energy this creates (`1.78e12` J of the `1.85e12` J `therm1` residual in the supercooled-ocean run, computed independently by the test from the start-of-step state; 96 %); the rain enthalpy on the ice-covered fraction and the open-water precipitation (diagnostics, above); `H_mass_conv = cp T dM` (`-4.5e16` J, 0.8 % of dH, and `1.3e16` J in the prescribed runs), zero by configuration under virtual salt; and the ice hand-over of the last step, which is in transit. Reference of the ice enthalpy: fresh liquid water at 0 degC.


**CICE-named sea-ice diagnostics.** With `[ocean.ice] enable`, the default output carries `aice`, `hi`, `hs`, `Tsfc` and the thickness-tendency rates `congel`, `frazil`, `snoice`, `meltt`, `meltb`, `meltl`, `dvidtt` (cm/day, CICE `mps_to_cmpdy`), so ACCESS-OM3-style notebooks read the same names. The rates are the thermo-window masses divided by the window length, time-averaged over the output interval. `meltl` is a structural zero under `scheme = "sis2"` because that scheme has no lateral melt (`scheme = "cice"` fills it). Under `scheme = "cice"` the same names read the CICE-port step instead (the per-step `[m per step]` bookkeeping of the flux slot, folded by the diagnostic manager's own `mean` over the output window, so there is no second accumulator and nothing is restart state; the first window after a resume is partial, as for every `mean` diagnostic), with CICE's definitions, **per grid-cell area**, and the set grows by `melts` (snow melt, cm/day of snow), `dvidtd`, `daidtt`, `daidtd` (%/day), and the cell-weighted fluxes under CICE's `_ai` names: `fswdn_ai` (incoming shortwave on the ice), `fswabs_ai`, `fswthru_ai`, `flwup_ai`, `fsens_ai`, `flat_ai`, `fhocn_ai`, `fsalt_ai` (W m-2 / kg m-2 s-1, CICE signs) and `fresh_ai`, `evap_ai`, `evapi_ai`, `evaps_ai` (cm/day water equivalent; `evap_ai = evapi_ai + evaps_ai`). `Tsfc` is CICE's: the ICE-area mean of the category surface temperature, the freezing point only where there is no ice (the SIS2 `Tsfc` blends the open water in: a different, cell-mean quantity). The thermodynamic volume identity `dvidtt = congel + frazil + snoice - meltt - meltb - meltl + evapi_ai*1000/rhoi` closes to round-off (`test_cice_diags`); the net `evap_ai` does not bound the ice term (snow takes condensation while snow-free ice sublimes). `fresh_ai` contains the rain that falls through the ice (as CICE's does): with the prescribed atmosphere and `freshwater = "none"` the hand-off removes that rain from what the ocean receives, so there `fresh_ai` is NOT the ocean's fresh-water input. `albsni` is the ice-area weighted broadband albedo snapshot, which reads the same with the sun down, so its window mean is not a physical albedo: use `1 - mean(fswabs_ai)/mean(fswdn_ai)` (shortwave-weighted, formed after averaging). Not provided under `cice`: `albice`. Under `sis2` `dvidtd` and the new names do not exist (output unchanged). Definitions: module docstring of `rdb_ocean_diag_ice_cice`. `uvel`/`vvel` are cell-centre drift velocities, not CICE's U/V-point fields. The former default names `ice_conc`/`ice_thick` are opt-in aliases: name them in `diags` to get them back. Gates: `test_ocean_ice_driver_column` (window-mass closure to round-off), `test_ocean_ice_diags` (fills, aliases, gates), `test_cice_diags` (the `cice` set: names registered, every id reads its own source, none registered-but-zero, the volume budget against an independent state change, units and signs, `Tsfc`, observer-only, restart).

## 10. Ice-shelf cavities

An ice-shelf cavity is a **static, prescribed ice draft** over the ocean. The model treats the ice as a lid with a pressure load, a basal melt flux and an optional drag. Everything here is default off and byte-identical when off. It runs on more than one rank, bitwise identical to one rank, for the virtual- and real-mass-freshwater melt, the top drag and the analytic draft between wall or periodic edges; the combinations in [the refusal table](#refused-at-configure-on-more-than-one-rank) are refused on more than one rank. It runs only with the split solver.

**Status in one line.** The pieces ship and have analytical tests. The ISOMIP+ Ocean0/1/2 files in `validation_examples/ocean/isomip_plus/` are *configuration deliverables, not validated results*. They pass `validate_config` and run. Nothing is tuned to a melt rate. A quiescent sloping-lid cavity is not yet at rest.

| Feature | Status | Key knob | Limits |
|---|---|---|---|
| Static ice draft, analytic | Shipped | `[ocean.cavity_dyn] enable`, `draft_config = "flat"` or `"linear"` | A grounded column (less than `h_min_cavity` of water, default 10 m) becomes land. |
| Static ice draft from a file | Shipped | `draft_config = "file"`, `draft_sign` | Single rank. The file must already be on the model grid. Rank-3 `(x, y, t)` variable. |
| Barotropic datum with a draft | Shipped | – | `bt_eta` is the deviation from the loaded equilibrium. |
| Ice load in the PGF top boundary condition | Shipped | `[ocean.pgf] p_top_in_bc` | **Required** when the draft varies. FV-MOM6 only. |
| Surface pressure in the in-situ EOS | Shipped, opt-in | `[ocean.psurf] in_eos` | Ported for FV-Wright and EPBL only. Six other features are refused with it. |
| Basal melt (Holland and Jenkins 1999, three-equation) | Shipped | `[ocean.cavity_melt] enable` | Needs `tfreeze_set = "isomip"` and `enable_components`. Meltwater mass is virtual by default. |
| Meltwater mass | Shipped, opt-in | `freshwater = "mass"` | Refused with wet/dry and with `dt_tracer_advect_ratio > 1`. |
| Volume compensation | Shipped, opt-in | `volume_compensation = "uniform_open_ocean"` | Needs `freshwater = "mass"`. Refused at configure (also by `--validate-only`) when the global open (wet, uncovered) area is 0, since the sink would do nothing and the domain would gain mass. Default is `"none"`, the ISOMIP+ position. |
| Ice-shelf top drag | Shipped, opt-in | `[ocean.tdrag] enable` | Needs the cavity group. Shares one `C_d` with the melt. No diagnostic catalog entry yet. `cd` defaults to 0, so no drag acts until it is set (`form` defaults to `"quadratic"`). |
| Warm restart with a cavity | Shipped, serial | `restart_file` | Bit-identical to the straight run (`restart_engine_bit_exact_cavity_*`): virtual melt, `freshwater = "mass"` (with or without `volume_compensation`), top drag, and the melt-only under-ice `u_*` (KPP/EPBL read `stress_shelf` one outer step late: the finalize rebuilds it from the thermo-cadence `ustar` every outer step), at `dt_therm_ratio` 1 and 2, mid-window too. Carried fields: `sf_heat_cavity`/`sf_salt_cavity`, `cavity_melt`/`cavity_active`/`cavity_s_far`/`cavity_t_b`/`cavity_ustar`, `shelf_stress`. They are optional on read, so a checkpoint written before they were registered still loads, but its first resumed step then runs with zero values there (a `"mass"` run loses that step's volume source, a melt-only run mixes it with no under-ice `u_*`): it is not bitwise (`restart_engine_cavity_old_checkpoint_loads`: the load warns "Restart file lacks optional field" naming each missing field, the run is a warm restart, steps and stays finite). Two diagnostics are not restart state and restart from zero after a resume: the console mass-source accumulator `ms%mass_src` and the cavity's cumulative warning counters (`cav%n_*_total`); neither feeds the dynamics. Not covered by a round-trip case: EPBL melt-only, pseudo-salt with `"mass"`, the `hj99` melt closure, `diabatic_first = false`. Same rank count only. |
| Ice-cover mask on atmospheric forcing | Shipped | follows `[ocean.cavity_dyn] enable` | The cover is binary, so the calving front is a one-cell step. |
| KPP and EPBL under ice | Shipped | – | Both use `u_*² = (stress_mag + stress_shelf)/ρ₀`. KPP's depth ignores a stabilising `B_0`. |
| Sponge target independent of the initial condition | Shipped | `[ocean.sponge] target_source = "linear_z"` | Needed for ISOMIP+ Ocean1 and Ocean2. |
| ISOMIP+ analytic bedrock | Shipped | `[ocean.topo] topo_config = "isomip_plus"`, `x_origin` | – |
| Melt diagnostics | Shipped | `[ocean.diag] diags` | Values outside the cover are NaN, never zero. |
| Vertical coordinates | `sigma` and `z_fixed` only | `[vcoord] vcoord_type` | `zstar` is refused. Others are refused. `thickness_config` must not be `"uniform_z"`. |
| True isostatic load | **Not implemented** | `draft_source = "in_situ"` | Fails loud. |
| Fractional (area-blended) calving front | **Not implemented** | – | No producer for a fractional cover. |
| Multi-rank cavity | Shipped (virtual and real-mass freshwater) | – | The grounded-fraction check is taken on the global integer count, so every rank gives the same verdict. `freshwater = "mass"` (with and without `volume_compensation = "uniform_open_ocean"`) runs decomposed bitwise: the melt volume is an exact reproducing (EFP) sum over owned cells combined by one EFP collective per thermo step (plus one integer thin-tally reduction), the open area is the same exact sum taken once at configure, and the console mass source is booked on one tile so its cross-rank sum is the global value once (`cavity_mass`, `cavity_mass_comp`; the serial budget is compared too). One code path on every rank count, so a **1-rank `freshwater = "mass"` run changed by round-off** when this landed (the device floating-point reduction became the EFP sum). A checkpoint / warm restart in `"mass"` mode resumes bit-identically on the same decomposition (`cavity_mass`, `cavity_mass_comp` are in the gate's resume leg). `draft_config = "file"`, the tripolar fold, bulk forcing and open / tidal / clamped / Chapman / sponge edges are refused on more than one rank. **Allowed on more than one rank, not covered by a decomposition case:** a spherical grid, a periodic south/north edge pair, `draft_source = "thickness"`, and `[ocean.tdrag] htbl > 0` (the HTBL-distributed top drag; the gate case uses the `implicit_top_drag` fold, which excludes it). Nothing refuses these; a result on them is unverified against one rank. The gate does cover EPBL (KPP off), the `hj99` exchange law, `implicit_top_drag` and `dt_tracer_advect_ratio = 2` (`cavity_combo`). **Compatibility-matrix limit:** the matrix's `cavity` axis value enables neither the melt nor the top drag (dyn + draft only), so its PASS says nothing about the melt path; the melt path is covered by the `cavity_*` decomposition cases only. |

### Envelope: what the cavity refuses

Each of these is a fail-loud configure error.

- A PGF other than `fv_mom6`, or `gfs_scale` other than 1.
- A vertical coordinate other than `sigma` or `z_fixed`, or `thickness_config = "uniform_z"`.
- The unsplit driver (`n_inner = 0`) and `bt_halo > 0`. On more than one rank, also a file draft, the tripolar fold, bulk forcing and any edge other than wall or periodic (section 11).
- Wet/dry, porous barriers, sea ice and `[ocean.tides] use_sal`.
- `[ocean.dataovr]` file-driven forcing. The reader would restore the unmasked atmosphere under the shelf.
- A varying draft without `p_top_in_bc`.
- With `in_eos = true`: kappa-shear, tidal mixing, Redi, isopycnal slopes, `[ocean.pgf] reconstruct_for_pressure` and sea ice.

Under `z_fixed` plus a cavity, melt and top drag are accepted, and `kappa_h /= 0` is accepted only with `zfixed_closed_faces`. These are still refused: `use_kpp`, EPBL, ideal age, GM, Redi and slopes, `regrid_time_scale > 0`, kappa-shear, tidal mixing and `reconstruct_for_pressure`. A low `nu_h` (below 2 m²/s) only warns.

### Caveats to read before quoting a number

- **Meltwater is virtual by default.** It adds no volume and no direct buoyancy, only the salinity signature of dilution. For a cavity the meltwater buoyancy *is* the circulation. This is a first-order limit of the default, and configure warns on every virtual run. `freshwater = "mass"` removes it. In a closed box real mass raises sea level, so also set `volume_compensation`.
- **A checkpoint written before the cavity melt fields were restart state resumes, but not bit-identically.** The melt slot's `cavity_melt`, `cavity_active`, `cavity_s_far`, `cavity_t_b`, `cavity_ustar` and `shelf_stress` are optional restart fields: an older checkpoint without them loads (`restart_engine_cavity_old_checkpoint_loads`) and the first resumed step then runs with them at their cold-start values. A checkpoint written by this version resumes bit-identically (`restart_engine_bit_exact_cavity_*`), including at `dt_therm_ratio = 1`, where the melt heat and salt flux used to be dropped once on the first resumed step.
- **A resting loaded cavity is not exactly at rest.** Under sigma with a sloping draft, the leftover force is the sigma-coordinate PGF truncation. It grows as the cube of the draft slope. A grounding-line cell is decades worse. Measured at `max|u| = 7.08e-8 m/s` over 12 000 s on the small test case.
- **Resolved beds are far worse under sigma.** The ISOMIP+ channel wall gives `rx0 = 0.726`, which is 3.6 times the classical 0.2 bound. `ocean0_idealised_draft.toml` runs three days and then goes negative in thickness. No knob fixes this. Sloping-coordinate PGF corrections are a later phase. `ocean_stability_audit` warns at configure with the computed `rx0`.
- **`z_fixed` is the alternative, and it works with closed faces.** `ocean0_idealised_zfixed.toml` runs the full 30 days with melt and top drag on. The sigma twin blows up on day 15.9. Even so, `z_fixed` is not at rest on a sloping draft. See the archive entries for this section for the numbers, the energy plateau and the open budget question after day 15.
- **KPP does not shoal instantly under melt.** Its depth ignores a stabilising `B_0`. EPBL does respond.
- **Load approximation.** The load is `ρ₀·g·z_draft`, which leaves a depth-uniform `N²·z_draft·∇z_draft` residual in the raw PGF. The default split absorbs it as a small barotropic adjustment.

**Full notes in the archive:**

- [static draft geometry, the barotropic datum and grounding](CAPABILITIES_ARCHIVE.md#a32)
- [the ice load, the pressure seam and the FV-MOM6 top boundary condition](CAPABILITIES_ARCHIVE.md#a33)
- [basal melt, the ice-cover mask, freshwater mass and diagnostics](CAPABILITIES_ARCHIVE.md#a34)
- [ice-shelf top drag](CAPABILITIES_ARCHIVE.md#a35)
- [file-backed draft and the ISOMIP+ analytic bedrock](CAPABILITIES_ARCHIVE.md#a36)
- [z_fixed under a shelf, the version 0.1.0 envelope, the melt-off baseline and the sigma stiffness limit](CAPABILITIES_ARCHIVE.md#a37)
- [cavity features not yet shipped](CAPABILITIES_ARCHIVE.md#a38)

## 11. MPI and domain decomposition

**The contract: a decomposed run is the serial run, bit for bit.** Every owned value of every prognostic field matches the single-rank run on every supported decomposition. It is not a global integral that agrees to round-off. Any mismatch is a bug. The gate is `tests/mpi/test_ocean_decomp_bitid_mpi` (ctest at 1, 2 and 4 ranks).

| Feature | Status | Key knob | Limits |
|---|---|---|---|
| Rectangular domain decomposition | Shipped | `[mpi] px`, `py` | Left at `1 x 1` on several ranks, the engine picks the split. It is north-south under a tripolar fold. An explicit `px*py` that does not match the rank count is refused. |
| Bit-identity with the serial run | Shipped | – | Checked on every case in the gate's `CASES` list and every `px x py` split of 1, 2 and 4 ranks, under both split schemes. |
| Position-independent math library | Library shipped; **adopted at every transcendental call site in `src/`** (barotropic, tidal, surface forcing, sea-ice EVP/optics, sponge, closures, setup) | `rdb_safe_math` (`safe_exp`, `safe_log`, `safe_sin/cos/tan`, `safe_atan/atan2`, `safe_tanh/cosh/acosh`, `safe_pow`, `safe_cbrt`, `safe_erfc`) | Pure IEEE `+ - * /`, `sqrt` and tables: no libm, no compiler vector-math entry, so a value does not depend on its position in a vector body or on the tile it lives on (the intrinsics `exp`/`log`/`sin`/`cos`/`pow` can differ there, on nvfortran and gfortran alike). Bit-identical across gfortran, nvfortran and ifx CPU builds under the project's global contraction-OFF CPU flag (the library adds no per-file flag; a GPU build differs by 1-2 ulp and is tested for position independence, ulp bounds and special values instead). Every result with |r| below 2.2e-308 is exactly zero (the sign of a flushed zero is not guaranteed: ifx returns +0 where gfortran keeps the sign), on every compiler; subnormal arguments: `log` finite unless the compiler reads them as 0 (then `-Inf`), `cbrt` reads them as 0; `pow` with a NaN argument is NaN, unlike C99. `sin`/`cos`/`tan` are NaN beyond 1.6e6 rad; accuracy and ranges are in the module's docstrings; golden-bit gate `tests/test_safe_math.F90` (verified on gfortran 15 and nvfortran 26.5 CPU builds and an ifx 2022.1 standalone driver; flang-new, LFortran and an ifx CMake build are untested). Call sites converted so far: the per-face `bt_rem = av_rem**(1/n_inner)` (`rdb_barotropic_coupling`, module-local `rdb_sm_pow`, inside a kernel) and the per-cell `tides_build_struct` sin/cos (`rdb_ocean_tides`, host loop over the tile) are the two that this change makes position-independent. The tidal OBC elevation target (`rdb_barotropic_substep`), `tides_update_eta_eq`'s per-constituent amplitudes and `nodal_fu` (`rdb_ocean_tide_astro`) are host scalars: there the change is the library's valid range (their time-growing phase is reduced with `modulo(phase, 2 pi)` first, so the 1.6e6 rad limit is never reached) and one code path, not vector position.  The surface-forcing sites follow: the solar-zenith sin/cos (`rdb_atm_state`: Spencer declination and equation of time through the `safe_*` facade on the host, the per-cell hour-angle/zenith kernel through module-local `rdb_sm_sin/cos`; every phase there is bounded, so no `modulo` is needed), the grid-angle wind rotation (`rdb_ocean_bulk_forcing`), the bulk-flux saturation humidity and Businger-Dyer stability functions (`rdb_ocean_bulk_flux`: `rdb_sm_exp/log/atan`), the shortwave transmission profile shared by the deposition kernel and both boundary-layer schemes (`rdb_ocean_surface_flux`: `sw_transmission`, `sw_transmission_nb`, `sw_pe_cost_shape`) and the analytic wind-stress profiles (`rdb_ocean_surface_stress`, setup, facade) and the Manizza chlorophyll opacity power (`sw_opacity_manizza`, `rdb_sm_pow`).  Saturation humidity through the library `exp` (<= 1.2 ulp) differs from the intrinsic by about one ulp.  Sea ice and sponges (module-local includes, inside kernels): `rdb_ice_evp` (`rdb_sm_exp` for the ice-strength `exp(-c0(1-A))` and the projected-concentration `exp`), `rdb_ice_optics` (`rdb_sm_exp` Beer's-law decay and absorbed fraction, `rdb_sm_atan` thickness ramp), `rdb_ocean_sponge` (`rdb_sm_cos` cosine band ramp, `rdb_sm_exp` decay in the band and map kernels).  The closures follow: EPBL (`rdb_ocean_epbl`: energetics `exp`/`log`, the RH18 and Langmuir powers, the LF17 wave state, `erfc` and `(1-exp(-x))/x`, the penetrating-shortwave ledger; the two-band transmissions are carried layer to layer so each interface is evaluated once, and the two `erfc` values are formed once), KPP / interior / double diffusion / background (`rdb_ocean_vmix`: `cbrt` of the convective velocity, the Large et al. (1994) salt-finger and Kelley (1990) diffusive-convection powers, Bryan-Lewis `atan`, the Henyey latitude factor with `sin` and `acosh`; the Henyey normaliser is formed once per call and the latitude factor once per cell instead of twice), the Holland-Jenkins and Yung ice-shelf exchange laws (`rdb_ocean_cavity_melt`: `log`, `exp`, `pow`; the Prandtl and Schmidt `2/3` powers are formed once per column solve, not once per bisection iteration), the St Laurent tidal and bottom-boundary-layer decay (`rdb_ocean_tidal_mixing`, `rdb_ocean_bbl_mixing`), MEKE length-scale powers, the Bodner MLE timescale, the latitude Laplacian floor (host setup, facade) and the ideal-age growth `exp` (host scalar, facade). A `**` with exponent exactly `1/2` is `sqrt` and `-1/2` is `1/sqrt`; `1/3` and `2/3` use `cbrt` (`cbrt(x)**2`), so a negative base now gives its real root instead of NaN.  The setup-time sites follow, all through the host facade: the Coriolis parameter `2*Omega*sin(lat)`, the spherical metrics (`cos(lat)` widths, great-circle / L'Huilier area, supergrid angle), the Murray bipolar-cap map (`rdb_ocean_bipolar`: `tan`, `log`, `exp`, `sin`, `cos`, `atan`, `atan2`), the analytic bathymetry (spoon, seamount, Neverworld2 incl. its `**0.4` as `safe_pow`) and IC seeds (balanced vortex, baroclinic jet), the z-fixed tanh profile, the conservative lat-lon regrid weights, the porous open-width / cumulative-area powers, the Munk-width `cbrt` and beta `cos` in the stability audit, the ISOMIP logistic and the balanced-vortex stability bound. A static metric, Coriolis or bathymetry value therefore no longer depends on which tile computed it or on the compiler's vector math library; spherical and tripolar geometry moved at round-off (1-3 ulp) with this change, and `pi` in the analytic setters is `rdb_constants::PI` (bit-equal to the former `4*atan(1)`).  With every group converted, `tools/check_safe_math.py --all --strict` over `src/` and `app/` reports 0 bare sites. |
| Tripolar north fold | Shipped | `north = "tripolar_fold"` | East-west splits (`px > 1`) must be asked for explicitly. |
| Dynamic wetting and drying | Shipped | `[ocean.wetdry] enable` | Bit-identical on every split (cases `wetdry_shoal` on closed walls, `wetdry_periodic` with periodic west/east, `wetdry_file` with windowed file bathymetry, `wetdry_tidal_flat` with a TIDAL east edge and `wetdry_open_flat` with a TIDAL south plus a Flather OPEN east edge over file-bathymetry beaches and shoals whose wet/dry fronts cross the seams AND reach the open edges, including the corner where a seam meets the edge; `ssp_rk2` only; write/resume leg included for all five). At an OPEN / TIDAL face the limiter adds `min(theta(ng), theta(ng+1))` and `theta(ng)` reads the first ghost cell OUTSIDE the domain; measured, the outside corner ghosts of `eta`/`ubt`/`vbt` are images of the serial values on every split (the y pass of the two-pass exchange spans the outside columns, and the zero-gradient fill runs before it), and corrupting them after the exchange moves owned cells. Both open-edge cases are bitwise equal to one rank on the CPU builds (nvfortran and gfortran 15.1 at default flags, with the reproducible barotropic/tidal math and the global FMA-contraction-off default) and on the GPU build. The cases do NOT show the positive-definite limiter acting (`wd_theta < 1`) at an open face itself (edge columns are >= 0.6 m, and a per-step sample of the last substep never saw `theta < 1` within 3 cells of the edge); they exercise fronts at and beside the open edge, the outside-corner ghosts the limiter reads, and the seam/edge corner. An OPEN / TIDAL edge needs wet boundary columns of resting depth at least `10 x dry_depth` (`WETDRY_OPEN_EDGE_MIN_FACTOR`), else configure refuses on any rank count: the Flather velocity scales with `sqrt(g/D)` and runs away on a near-dry edge column. The contract: `nghost >= 3` (already required on several ranks) keeps the owned cells and the innermost ghost layer exact through the fast loop by induction, provided the hysteresis mask enters exact (the cold-start exchange of the seeded mask, or a restart carrying ghosts; the windowed file reader already hands the seed the owner's seam-ghost bathymetry); the mask, the bed-blocking gate and the time-mean transport are re-exchanged once per stage so the outer ghosts stay images for the full-array kernels that read them (velocity masking, the surface-flux gate, the legacy renorm). On ONE rank with a periodic axis these refreshes now write wrap images into the `wd_*` / `bt_uhbt/vhbt` ghosts, so ghost values in that run's restart files change; owned cells are unaffected (the no-refresh measurement already matched). Accepted but **not covered by a decomposition case**: sea ice, `dt_tracer_advect_ratio > 1`, `dt_therm_ratio > 1`, a spherical grid, periodic south/north edges (only the west/east wrap has a case). Refused on more than one rank: the tripolar fold, every edge that is not wall, periodic, open or tidal, and Orlanski radiation / full Flather / nudging / tracer reservoirs (`res_lscale_in/out`) on an open or tidal edge (see below); `bt_halo > 0` is refused on any rank count. The atm-driven bulk forcing is refused on more than one rank on its own account. |

| Per-rank file readers | Shipped | – | Supergrid, bathymetry, z-level T/S initial condition and `[ocean.dataovr]` forcing are windowed per rank. |
| Console totals | Shipped | `[ocean.diag] reproducing_sums` (default on) | The status block prints the same digits on any rank count. |
| Sea ice | Shipped | – | Bit-identical on every split, including under a tripolar north fold with `px > 1` (category state, flux diagnostics, EVP velocity and stresses and the blended stress all cross the distributed fold; covered by the `sea_ice_fold` decomposition cases, write/resume leg included). |
| Per-rank restart | Shipped | – | Resumes only on the same decomposition. |
| Restart on a different rank count | **Not implemented** | – | – |
| Parallel (collective) NetCDF | **Not implemented** | – | Output is per rank, merged offline by `tools/merge_output.py`. |
| CUDA-aware halo exchange | Shipped | `-DRDB_CUDA_AWARE_MPI=ON` | A multi-GPU run needs it, and `CUDA_VISIBLE_DEVICES` pinned per rank before `MPI_Init`. A GPU build always hands device buffers to MPI, so the driver refuses a multi-rank GPU build not declared CUDA-aware. |
| Barotropic march-in (wide halo) | **On by default (AUTO) on more than one rank** where proven, off elsewhere. **Bit-identical to the one-rank `bt_halo = 0` run** on every configuration TESTED (other accepted combinations -- sponge, Orlanski, nudged or reservoir edges -- were bitwise in the ad-hoc review runs of stage 1 but have no decomposition case): closed walls, periodic (also a periodic axis meeting an open or clamped edge on the other axis: `bthx_perx*`, `bthx_peryo`, `bthx_perxy`), Flather (legacy and `flather_form = "full"`) and tidal edges, interior land and land meeting an open edge, Cartesian, lon-lat and MOM6-supergrid metrics, porous barriers, z-level closed faces (`zfixed_closed_faces`), the tripolar north fold (Murray 1996 cap closed by the fold, periodic x, land walls reaching the fold line and a seamount in the cap: cases `bth_trip_*`, `bthx_tripsea_*`, and the fold together with a body tide, porous barriers and closed faces: `bthx_trip_{tides,porous,zfixed}_w4`; `px = 1` through the local fold kernels, `px > 1` through the owner-routed fold on a second plan built for `nghost + bt_halo` rows; 1x1, 2x1, 1x2, 4x1, 2x2, 1x4 where the tile fits), the equilibrium body tide, scalar SAL (`bthx_sal_*`) and a spatially varying surface-pressure load (`bthx_psurfv_*`, a smooth load written into `sf%p_surf` after setup; the `bthx_psurf_*` load is uniform and inert), all through the wide `eta_forcing`; the viscous-remnant chain with a live bottom drag (`bthx_chain_*`) and with it off (`bthx_nochain_*`), `substep_drag` (`bthx_subdrag_*`), barotropic wave drag (`bthx_drgwave_*`, roughness proxy), init-only `dtbt` (`bthx_dtbtinit_*`), `mask_wall_velocity = false` (`bthx_nomaskwall_w4`), `substep_zeta_ke = false` (`bthx_nozeta_w4`); and sea ice (the `sea_ice`, `sea_ice_transport`, `sea_ice_fold`, `sea_ice_fold_nodyn` and `bulk_flux_ice` cases pinned to `bt_halo` 2 / 4 / 8 by a `+w<W>` suffix in `CASES`, each with its write/resume leg, ghosts included, and the mixed-width resume legs `[0 -> wide]` / `[wide -> 0]`) (gfortran CPU at 1, 2 and 4 ranks; V100 (nvfortran, CUDA-aware MPI) at 1 and 2 ranks for the `bth` / `bthx_*` family INCLUDING the fold cases, plain, with the ghost-layer + ring poison and at the cadence limit, and the existing `tripolar` / `drain_ratio_fold` cases; the cycle-break and north-ring legs, `test_ocean_dyn_mpi` and four-rank GPU runs were not run on GPU; nvfortran CPU not measured) | `[ocean.bt] bt_halo > 0` | The wide clone's static fields (every metric the fast loop reads, and `f_corner`) are the model's OWN arrays -- land mask, wall-ghost zeros, file metrics, closed-face widths -- offset-copied at setup plus one host-side wide exchange, before the device copy (corner fields via two x-face exchanges of row-shifted copies); under porous barriers / closed faces the two barotropic widths are re-copied and re-exchanged once per solve; `eta_forcing` is copied in and exchanged once per solve; the model time reaches the fast loop. Across the tripolar fold the wide band is folded EVERY substep, at the two points the `bt_halo = 0` loop folds (after the eta update, after the u and v updates), in the order exchange -> periodic wrap -> fold: the fold-line `v` row is projected from its mirror each substep, so a band that only evolved locally between wide exchanges could not stay bitwise. Every row beyond the fold is therefore exact every substep and the fold edge consumes none of the in-loop reach (the cadence-limit leg holds on the trip cases at np 2 and 4, the cadence-break leg fails there as everywhere else). At `px > 1` the fold runs through the owner-routed exchange on the wide plan (every value from the tile that owns the mirror point): two fold groups per substep on the north rank row only, asserted per case by a fold-exchange counter, while the seams keep the packed cadence. Static fields beyond the fold: the outer `bt_halo` rows are clamped copies that are never read (NaN in them, `RDB_BT_RING_POISON=2` on every edge and `=122` on the north rows, leaves the owned cells bitwise); the first `nghost` rows beyond the fold are the model's own already-folded ghost rows and ARE read, exactly as at `bt_halo = 0` (`RDB_BT_RING_POISON=132`, the liveness control, poisons the static and dynamic fields of the innermost folded ghost row and breaks the run: it shows that the row is read, not which field). The fold also refuses to run silently skipped: the substep `error stop`s if the march-in meets a distributed fold without the wide plan. Cases `bth_*` / `bthx_*` of `test_ocean_decomp_bitid_mpi` (`bthx_{flather,island,coast,ffull,tidal,tides,psurf,super,porous,zfixed}`): `bt_halo` 2, 4, 8, both split schemes, `bebt` 0 and the default 0.1, default `visc_rem_chain`, 48 x 32, `n_inner = 40` (at least 4 in-loop wide exchanges per solve, asserted through the halo counters), every registry field including the carried viscous tendencies, each against the one-rank `bt_halo = 0` run (at one rank too: `bt_halo = W` against `bt_halo = 0`); a case whose every layout is skipped by the tile-fit rule (the rounded-down even `W`, plus one cell under the fold) FAILS; the fold cases also run a checkpoint / resume leg (`bthx_tripsea_w4`: written mid-run with `bt_halo = 4`, resumed, bitwise against the straight run, ghosts included, 2x1 at np 2, 4x1 and 2x2 at np 4). Poison legs: NaN in every wide ghost layer the march has invalidated (`RDB_BT_INHALO_POISON=2`) and NaN in the whole outer `bt_halo` ring of every wide array, which at a physical edge is never refilled (`RDB_BT_RING_POISON=2`), ctest legs `*_btwide_poison`, plus the one-rank identity and the poisoned-ring legs of `test_ocean_dyn_mpi`. The wide exchanges are PACKED: every array of the in-loop refresh (eta, ubt, vbt, and `ubt_prev`/`vbt_prev` when `bebt > 0`), of the per-solve entry set (eta, ubt, vbt, rem, force) and of the exit set (time means, end-of-loop snapshots, transports) travels in one message per neighbour per direction pass (`ocean_halo_packed_wide`); the in-loop cadence is `nghost + W - 2` substeps (`W` = `bt_halo` rounded down to even; reach one cell per substep, proven limit `nghost + W - 1`, one substep of margin; the `*_btwide_cycle_limit` ctest leg holds bitwise at the limit over every `bth_*` / `bthx_*` case and the `*_btwide_cycle_break` leg fails one substep past it); the static `H_ref` is exchanged once. Per BT solve: `2 + floor((n_inner-1)/(nghost+W-2))` packed exchanges (halo counter `pk=`), asserted per case together with the other traffic: one centre exchange for `H_ref` plus one per solve under a body tide / surface-pressure load (`eta_forcing`), and under porous barriers / closed faces one extra x-face and one y-face exchange per solve for the two re-computed BT widths (the packed set is full at three x / y arrays); no `bt_group` / `bt_u` exchanges. The default (`-1`, AUTO) resolves on more than one rank to the widest of 8 / 4 / 2 not above `n_inner - nghost + 2` (a cycle past the whole solve buys nothing) that fits the smallest tile (`nghost + W`, one more across the fold; AUTO shrinks, never refuses), and to 0 on one rank, when `n_inner < 4`, and for every configuration with no bitwise `bth*` case (`bt_halo_auto_exclusion`, the single list; one rank-0 log line names the reason and `--validate-only` prints the resolved value): any edge that is not wall / open / tidal / periodic / tripolar fold (clamped, sponge, nested, inflow, discharge), Orlanski radiation, open-edge nudging or tracer reservoirs, the map-driven sponge, the cavity (dyn or melt), wet/dry, Chapman edges, `use_cont_type`, `upstream_h_face`, `inhalo_march`, `dtbt_reset_period >= 0`. All excluded by choice (b), none proven; an explicit `bt_halo` is always honoured. Sea ice and wave drag are NOT on the list any more: both are proven bitwise. Gate: every case of `test_ocean_decomp_bitid_mpi` that leaves `bt_halo` unset runs AUTO on its decomposed legs against the one-rank (AUTO = 0) reference, reports the resolved width per layout, and asserts the excluded cases resolve to 0 and the plain wall / periodic / spherical / tripolar / island cases to a wide halo; the write/resume legs of `island_basin`, `tripolar` and the sea-ice cases run AUTO, and a restart written per-substep resumes wide and vice versa (owned cells against the reference). The per-substep decomposed path (`bt_halo = 0` on several ranks) keeps its own coverage: ctest legs `rdb_test_ocean_decomp_bitid_mpi_{2,4}rank_bt0` run the WHOLE case list with `RDB_BITID_BT_HALO=0` (pinned width on every decomposed leg, asserted through the halo counters: the grouped / mid-substep exchanges fire, the packed wide exchange never does). Measured on 2 V100: see `plans/multirank/BT_WIDE_MEASURE.md`, stage 7. An explicit `bt_halo > 0` is refused at configure with: Chapman edges, the ice-shelf cavity, wet/dry, `use_cont_type`, `upstream_h_face`, `inhalo_march`, and a tile narrower than `nghost + W` (one cell more across the tripolar fold: the north tile must be taller than the wide band and, with `px > 1`, every tile wider); refused at engine setup together with `[ocean.bt] dtbt` + `dtbt_reset_period >= 0` (the re-derived `n_inner` does not resize the wide-halo clone). |
| OM3-style barotropic step reset | Shipped | `[ocean.bt] dtbt`, `dtbt_reset_period >= 0` | Bit-identical on any split with `bt_halo = 0` (global min of `dt_max` over owned cells, h ghosts refreshed first); gate: `dtbt_reset*` cases of `test_ocean_decomp_bitid_mpi`. |
| Barotropic in-halo march | **EXPERIMENTAL**, opt-in. Verified on CPU (nvfortran, HPC-X MPI): every `test_ocean_decomp_bitid_mpi` case at 2 and 4 ranks bit-identical to the serial run, also with NaN ghost poisoning between exchanges (`RDB_BT_INHALO_POISON=2`); ctest legs `rdb_test_ocean_decomp_bitid_mpi_{2,4}rank_inhalo` run a subset. GPU: not yet verified | `[ocean.bt] inhalo_march` (default `false`; `inhalo_stride`, 0 = `nghost - 1`) | Inside the existing `nghost` halo the fast loop exchanges its ghost bands once per `nghost - 1` substeps instead of every substep, and drops the mid-substep u exchange; the force, `bt_rem`, the entry state and (with `bebt > 0`) the previous-substep velocities are exchanged once per solve or per cycle. Refused with `bt_halo > 0`, wet/dry, `use_cont_type`, `upstream_h_face`, tides, psurf and Chapman edges. Needs `nghost >= 3` for any saving. A stride above `nghost - 1` is refused at configure. The extra exchanges run only on a decomposed domain. |

### Refused at configure on more than one rank

Each check is fail-loud on every rank and names the knob. The check keys on the actual rank count in `engine_setup`, so an auto-factored process grid cannot slip past it.

| Feature | Why |
|---|---|
| `[ocean.cavity_dyn] draft_config = "file"` | the windowed draft read has no multi-rank bit-identity case; unproven on a decomposed domain |
| A cavity with `north = "tripolar_fold"`, with `[ocean.bulk_flux] enable`, or with any `[ocean.bc]` edge other than `wall` / `periodic` | no decomposition case; unproven on a decomposed domain (the bulk stress also carries no ice-cover mask) |
| `[ocean.wetdry] enable` together with `north = "tripolar_fold"` | unproven: the wet/dry masks and limiter fluxes (`wd_wet_dyn`, `wd_open_u/v`, `bt_uhbt/bt_vhbt`) are not folded, on any rank count; a one-rank tripolar wet/dry run has simply never been run |
| `[ocean.wetdry] enable` together with a west / east / south / north edge that is `clamped`, `chapman`, `sponge`, `nested`, `inflow` or `discharge`, or with `radiation_scheme = "orlanski"`, `flather_form = "full"`, `nudge_tau_in/out > 0` or `res_lscale_in/out > 0` on an open / tidal edge | unproven on a decomposed domain: only wall, periodic, legacy-Flather open and tidal edges have a decomposition case (`wetdry_tidal_flat`, `wetdry_open_flat`); the refusal names the edge or option |
| `scheme = "cice"` with `north = "tripolar_fold"` and `advection = "upwind"` | the upwind fold-row face flux is computed from each side's own donor, not paired; the refusal is in `ice_config_check` |
| tripolar fold with a north tile shorter than `nghost + 1` rows (`ny/py`), or tiles narrower than `nghost + 1` columns (`nx/px`, when `px > 1`) | the fold mirrors `nghost` rows below the fold line from the north tile itself; the width rule keeps every tile wider than its own ghost band |
| in-memory geometry injection (the API's staged bathymetry / supergrid arrays) | they describe the whole grid, not a tile (the file readers are windowed) |
| `nghost < 3` | the PPM stencil degrades to first order at a seam face (`ocean_halo_init`) |
| an explicit `[ocean.bt] bt_halo` wider than the smallest tile | the wide ghost ring must fit inside the tile |
| an explicit `[ocean.bt] bt_halo > 0` across the tripolar fold with a north tile no taller than `nghost + bt_halo` rows (`ny/py`), or, with `px > 1`, tiles no wider (`nx/px`) | the fold reads the whole `nghost + bt_halo`-row band from the rows below the fold line, so the north tile must be taller than the band (test `test_config`, `tidal_edge_bt_halo_refused`; `engine_setup` repeats it for an auto-factored grid) |

### Not refused, but not bit-identical across decompositions

These are the only such paths found. (The barotropic march-in, `[ocean.bt] bt_halo > 0`, used to be on this list: it is bit-identical on every configuration tested, see the capability table.)

- **Owned open-boundary tendencies read open-edge ghosts** that are refilled
  once per stage (thickness and tracers only; ghost velocities never), so
  bit-identity there relies on every kernel being position-independent --
  which is why CPU builds compile with FMA contraction off (see
  `cmake/compiler_flags.cmake`). The structural fix (refill at stage entry)
  would change 1-rank answers and is deferred.

### Global 1-degree scaling

`validation_examples/ocean/global_1deg/` (360 x 320 x 50, dt = 1800 s) runs on 1, 2 and 4 ranks with north-south splits. The final state is bit-identical on all three. Wall time per simulated day, stepping only:

| Ranks | V100s, one per rank (nvfortran 26.5, HPC-X, CUDA-aware) | CPU cores, one per rank (gfortran 15.1, OpenMPI 5.0.5, Xeon E5-2698 v4) |
|---|---|---|
| 1 | 12.9 s / simulated day | 910 s / simulated day |
| 2 | 8.1 s / day (1.6x) | 492 s / day (1.85x) |
| 4 | 5.8 s / day (2.2x) | 252 s / day (3.6x) |

At 1 degree a V100 is under-filled (5.8 M cells, 1.4 M per GPU on 4); the
GPU scaling is halo-latency bound, the CPU scaling near-linear.

**Full notes in the archive:** [the bit-identity gate, the configuration list and the toolchains](CAPABILITIES_ARCHIVE.md#a39)

## 12. GPU, compilers and performance

| Feature | Status | Key knob | Limits |
|---|---|---|---|
| One source for CPU and GPU (`do concurrent` plus OpenACC) | Shipped | `RDB_ENABLE_GPU` | Runs on NVHPC GPU and multicore, gfortran and ifx. An OpenMP-target build is also exercised. |
| NVHPC (GPU and multicore stdpar) | Shipped, primary target | – | Exercised in CI. |
| gfortran | Shipped | – | Exercised in CI for portability. |
| ifx | Buildable | – | Some OpenMP-target map-clause edge cases were seen in vendor tooling. They are not load-bearing for the canonical NVHPC build. |
| AMD and Intel GPUs | **Not implemented** | – | There is no HIP or SYCL backend. It would be a portability research project. |
| CUDA-aware MPI halo exchange | Shipped | `RDB_CUDA_AWARE_MPI` | See [section 11](#11-mpi-and-domain-decomposition). |
| Up-front memory report per slot | Shipped | `rdb_mem_report` | Reconciled against the measured device mapping, so a gated-off closure provably costs nothing. |
| Gated allocation for default-off closures | Shipped | – | EPBL, kappa-shear, tidal mixing, GM, Redi, MLE, VarMix, MEKE and isopycnal slopes. A plain run pays none of their multi-GB footprint. |
| Mixed-precision tracers (fp32 or bf16) | Not implemented | – | – |
| Dynamic load balancing for shifting wet fractions | Not implemented | – | – |
| Topology-aware (NVLink or NVSwitch) MPI tuning | Not implemented | – | – |
| Fault tolerance (ULFM, mid-run checkpoint-restart on rank failure) | Not implemented | – | – |
| GPU CI runner | Not implemented | – | GPU tests run locally today. |

### Headline numbers (single V100)

| Configuration | Wall time |
|---|---|
| Tasman 2 km (eddy-resolving, KPP, ALE, sponges) | about 34 s per simulated day |
| MOM6 double-gyre reference (44 x 40 x 2, dt = 1200 s) | about 16 s per 30 simulated days |

Multi-rank scaling of the global 1-degree case is in [section 11](#11-mpi-and-domain-decomposition).

## 13. Input, output, restart and initial conditions

| Feature | Status | Key knob | Limits |
|---|---|---|---|
| Per-rank NetCDF output (CF-1.8) | Shipped | `[ocean.diag]` | One file per rank. Merge offline with `tools/merge_output.py`. |
| Diagnostics registry with cadence dispatch | Shipped | `[ocean.diag] diags` | Per-diagnostic output vertical remap onto z, sigma, z* or density bins. Time operations: INSTANT, MEAN, MAX, MIN and INTEGRAL. |
| Deflate compression | Shipped, opt-in | – | 3 to 5 times smaller. |
| Single-precision diagnostic output | Shipped, opt-in | `[ocean.diag] output_precision = "single"` | Diagnostic stream only. Restarts and the console totals are always working precision. Regenerate any baseline that byte-compares diagnostic NetCDF. |
| Restart and warm start | Shipped, bit-exact | `cfg%restart_interval`, `cfg%restart_file` | Per rank. Resumes only on the same decomposition. Diagnostic MEAN, MAX and MIN windows reset on restart by design. |
| Analytic initial conditions | Shipped | `[ocean.ic]` | Uniform, linear `T(z)`, Eady front, geostrophic adjustment and per-layer `gprime` density. |
| Isolated balanced vortex | Shipped, opt-in, multi-rank | `[ocean.ic] ic_config = "balanced_vortex"`, `vortex_*` | Warm or cold core in geostrophic or gradient-wind balance (or at rest). Bit-identical across rank layouts on seams and a four-way corner (`balanced_vortex` and `balanced_vortex_t0` in `test_ocean_decomp_bitid_mpi`). Limits: cartesian grid, flat bed, linear EOS, `coriolis_scheme = "beta_plane"`; f must not cross zero on the grid; a cold core needs `vortex_dT_dz > 0.858 |dT|/Hv`; `R >= 3 dx`. |
| Staged initial state from the C API and Python | Shipped, opt-in, single-rank | `rdb_ocean_stage_h/u/v/tracer`, `Model.stage_h/u/v/tracer` | Set in the pending-create window, applied after the built-in seed and before the sponge reference snapshot, so the sponge target, pseudo-salt, land masks and `rho_layer` see the staged fields. Fails loud on `h <= 0`, a wet column more than 25% off the water column, an unknown tracer name or a decomposed run. Velocity balance is opt-in (`stage_balance`, see the balance row below); otherwise you stage the velocities you want. |
| Re-baselining a post-create state overwrite | Shipped, opt-in, single-rank, before the first step | `rdb_ocean_rebaseline`, `Model.rebaseline()` | After `set_h/u/v/tracer` on a finished model: seam ghosts, land / closed-face mask, pseudo-salt re-seed (unless the caller wrote pseudo-salt), `rho_layer`, sponge reference snapshot and the `eta` getter are re-derived. Setters never call it implicitly. Refused (`ERR_SETUP`) once the model has stepped. Not re-derived: tidal-mixing static fields (folded from `sum(h)` at setup) and the wet/dry hysteresis mask. |
| Balanced (geostrophic) velocity from the density field | Shipped, opt-in, before the first step (the routine is decomposition-safe, bit-identical to one rank, gated by `balance_rest[_t0]` / `balance_keep_t0` in `test_ocean_decomp_bitid_mpi`; there is NO multi-rank user entry point yet, the C API / Python handle is single-rank. Not covered by the cases: the prescribed-density (thermodynamics off) seam exchange, a direct call without `ocean_balance_apply`, land or island cells in the median set (the vortex basin is all wet) including ranks that hold no candidate cell, `keep_h` beyond the t0 compare (no stepping), and the spherical grid) | `rdb_ocean_balance`, `rdb_ocean_stage_balance`, `Model.balance()`, `Model.stage_balance()` | Runs the configured PGF form on the current `h`/`rho_layer`, adds the free-surface term the barotropic substep will apply, and sets `u`/`v` from the 4-face-average geostrophy `u = a_y/f`, `v = -a_x/f`; `ref_level` `bottom_rest` (default; zero bottom-pressure anomaly via a uniform column stretch about the per-layer median density) or `keep_h`. Includes the rebaseline tail; the staged form runs at finalize after the device mapping and overrides staged `u/v`. Cartesian/spherical only; refuses porous, wet/dry, ice-shelf cavity, tripolar fold, supergrid and `abs(f) < 1e-6 1/s`. On a decomposed run the per-layer median is an exact bisection over global counts. With `enable_thermodynamics = false` it refuses (`ERR_IC_SEED`) when T/S was staged or set, since they cannot change `rho_layer`; prescribed `layer_rho_init` densities alone are allowed. Gradient-wind mode is reserved and fails loud. Not an exact discrete steady state: an O((dx/R)^2) C-grid residual remains. |
| Geopotential `T(z)`, `S(z)` overlay | Shipped, opt-in | `[ocean.zinit] enable`, `source = "file"` or `"linear"` | The file must be on the model horizontal grid. Needs `RDB_ENABLE_NETCDF=ON`, even for `source = "linear"`, which opens no file. |
| On-the-fly horizontal regrid with land flood-fill | Not implemented | – | Deferred to a Python preprocessor. |
| Conservative vertical remap of the initial condition | Not implemented | – | Version 1 uses point linear interpolation at layer centres. |
| MPI I/O server hand-off for the diagnostics manager | Not implemented | `[output] use_io_server` | Accepted, but it warns and is ignored. The emit is serial per-rank NetCDF. |
| Parallel collective NetCDF | Not implemented | – | – |
| Gauge or station time series | Not implemented | – | – |
| Lagrangian drifters | Not implemented | – | – |
| In-situ visualisation | Not implemented | – | – |

### Notes

- **Restarts are bit-exact.** A resume reproduces the writer's next steps bitwise, ghosts included. This holds on the production engine path as well as for hand-built states. It includes sea ice, wet/dry hysteresis and the `pred_corr` predictor's reused viscous tendency. A 4-rank 1/4-degree Southern Ocean resumed from day 730 matches the straight run bit for bit at day 732.
- **A missing required field on read is fatal.** Some fields are optional, so an older checkpoint resumes with a documented degradation.
- **Diagnostics that cannot run.** Requesting a canonical diagnostic whose feature gate is closed (for example `age` with `enable_ideal_age = false`) logs a warning that names the diagnostic and the likely gate. `name:off` stays a silent no-op.
- **`land_fill_t` and `land_fill_s` are inert on interior land cells.** The land-state contract (`h_layer = H_VANISHED`, `c = 0`) overrides them.

**Full notes in the archive:**

- [restart round-trips, engine path, sea ice and the flux-component state](CAPABILITIES_ARCHIVE.md#a40)
- [the diagnostics manager](CAPABILITIES_ARCHIVE.md#a41)
- [restart and checkpoint registry](CAPABILITIES_ARCHIVE.md#a42)
- [initial conditions and the geopotential T/S overlay](CAPABILITIES_ARCHIVE.md#a43)

## 14. Validation and conservation

### What is validated

| Area | Status | Where | Limits |
|---|---|---|---|
| Analytical and exact-solution tests | Shipped | `tests/` | Vertical diffusion against erfc, gravity-wave phase speed, geostrophic adjustment, lake-at-rest over a seamount, island-at-rest, Thacker moving shoreline (wet/dry), Eady growth rate, Nansen free drift and Stefan melt (sea ice). |
| Test suite | Shipped | `ctest -L ocean`, `ctest -L core` | Count the entries with `ctest -N -R rdb`, and the `ocean` and `core` subsets with `ctest -N -L ocean` and `ctest -N -L core`. Regime labels are mandatory and enforced by a pre-commit hook. |
| Multi-rank consistency | Shipped | `tests/mpi/` | C-grid halo tests and the bit-identity gate (see [section 11](#11-mpi-and-domain-decomposition)). |
| CPU and GPU bit comparison | Shipped | gcc plus nvhpc CI matrix | – |
| Golden-output regression harness | Shipped | `tests/regression/` | – |
| Canonical benchmark configurations | Shipped | `validation_examples/ocean/` | Each has a README with expected behaviour and failure-mode notes. |
| Observational comparison for a real domain | **Not implemented** | – | – |
| Performance regression CI | **Not implemented** | – | – |

`validation_examples/test_cases/tasman_validation/` carries the regional real-bathymetry case.

### Conservation contract

The periodic `[stats]` console block prints a `Mass`, `Salt` and `Heat` line, each with an `Error`. For a conserved quantity Q:

```
Error = (Q_total - Q_ref) + out_Q - src_Q
```

`Q_ref` is latched at the first status report. `out_Q` is the cumulative net outflux through open boundaries. `src_Q` is the cumulative surface source. On a closed, unforced, conservative run all three terms are zero, and `Error` is the numerical leak. With open boundaries or surface forcing, the budget terms keep `Error` at round-off instead of flagging the intended physics.

- **The Error floor.** With `[ocean.diag] reproducing_sums = true`, which is the default since v0.1.0, the totals are summed in Extended Fixed Point. They are bit-identical on every rank count. The residual floor drops to about 1e-54 relative. The knob changes diagnostic text only, never the trajectory. With `false`, the floor is summation noise of about 1e-14 to 1e-15 relative.
- **Cost.** About +0.5 % on the global 1-degree grid on one V100.
- **Instrumented paths.** Mass, salt and heat all close to a residual for the split and unsplit ocean paths. This includes windowed tracer advection (since 2026-09-12) and Redi with an open edge (since 2026-10-02).
- **Known limitations.** None at present. The `horiz_adv_budget_valid` gate in `ocean_budget_is_active` stays for the next un-instrumented transport path.

**Full notes in the archive:**

- [the full conservation contract, the summation-order floor and instrumented paths](CAPABILITIES_ARCHIVE.md#a44)
- [validation tests and canonical benchmarks in the original wording](CAPABILITIES_ARCHIVE.md#a45)

## 15. Open problems and the working envelope

### The envelope proven production-stable

This input set is the regime that reaches day 580 on the MOM6-reference double gyre. Outside it (lower `nu_h`, another drag form, another PGF on real bathymetry), each case needs its own validation.

```toml
[ocean.hvisc]
nu_h = 10000.0
smag_ah = true
[ocean.bdrag]
form = "linear"
hbbl = 10.0
bg_vel = 0.1
r = 2.5e-5
[ocean.coriolis]
form = "sadourny"
[ocean.pgf]
form = "gprime"
maxvel = 6.0  # 2-layer reduced gravity + clamp (optional cfl_trunc = 0.5 adds an advective-CFL velocity truncation)
[ocean.bt]
auto_n_inner = true
[vcoord]
vcoord_type = "sigma"
[time]
dt_fixed = 1200.0
```

Ocean knobs live in per-concern tables named `[ocean.<group>]`, with the `ocean_` prefix dropped from each key.

### Open problems

| Problem | Where it bites | Workaround | Status |
|---|---|---|---|
| Nonlinear collapse of the Eady front | `validation_examples/ocean/eady/` past day about 65 | Keep to the shipped 60-day linear window. `dt = 300 s` survives to day 100 but with `En` above the front's available potential energy. | Open. |
| Resting-state growth | Quiescent stratified runs at low Laplacian viscosity | Use `pred_corr`, which slows it about 36 times. A constant `nu_h` (for example 100) hides it without changing the rate. | Attributed to the `ssp_rk2` outer split. `pred_corr` does not remove it. |
| Spurious 2Δy mode over a slope | Quiescent terrain-following runs on an f-plane, `ny >= 2` | Set `[vcoord] remap_boundary_extrap = true`. Failing that, use a constant `nu_h` of about 50 m²/s or `nu_4` of about 1e8 m⁴/s at 2 km. | Flow-aware closures (Smagorinsky, Leith) do not help, because they give no viscosity at rest. |
| Sloping-lid cavity not at rest | Sigma ice-shelf cavities | `z_fixed` with closed faces | Open. Needs the sloping-coordinate PGF corrections. See [section 10](#10-ice-shelf-cavities). |
| Open-staircase PGF defect | `z_fixed` without closed faces, `hycom` on stepped topography | For `z_fixed`: `zfixed_closed_faces = true`. None yet for `hycom`. | `z_fixed` is refused without the knob over a stepped bed. `hycom` is a scoped XFAIL. |
| KPP bottom boundary layer | KPP runs | – | Not implemented. The `V_t²` term and non-local transport ship. |
| Hollingsworth-Källén Coriolis correction | Production climate-scale runs | The PV form is production | Not implemented. It is a guard option only. |
| Non-hydrostatic pressure on the C-grid | – | – | Not implemented. |

### Why the slope mode matters

A sigma column at rest over a sloping bed, on an f-plane, with no constant lateral viscosity, grows a grid-scale 2Δy mode in `u`. It grows exponentially and does not saturate. The pressure-gradient truncation error is only the seed. The amplifier is the first-order boundary-cell closure of the remap: the top and bottom layers reconstruct as PCM, which injects a spurious diapycnal tracer flux there. The remap option `remap_boundary_extrap` removes the source. A constant viscosity damps it. The viscous requirement grows as `dy` shrinks, and it has not been measured as a function of resolution. A forced, energetic run sits decades above this floor and never notices it.

**Full notes in the archive:**

- [quiescent terrain-following runs over a slope (measurements and isolation)](CAPABILITIES_ARCHIVE.md#a46)
- [Eady-front collapse and resting-state growth](CAPABILITIES_ARCHIVE.md#a47)
- [Hollingsworth-Källén and non-hydrostatic items in the original wording](CAPABILITIES_ARCHIVE.md#a48)

## 16. Data assimilation and machine learning

| Feature | Status | Key knob | Limits |
|---|---|---|---|
| Relaxation toward a reference state | Shipped | `[ocean.sponge]`, per-edge asymmetric nudging | This is all the model offers for assimilation. It uses the input and restart surface. |
| In-model observation operators | Not implemented | – | – |
| Ensemble support | Not implemented | – | – |
| 4D-Var adjoint | Not implemented | – | – |
| In-process state-setter API | Not implemented | – | It left with the FFI carve-out. |
| Machine-learning surrogate hook | Not implemented | – | There is no in-process API surface for a surrogate to plug into, since the C/Python FFI was carved out with the coastal repository. That seam would have to be rebuilt first. |

### How this page relates to the roadmaps

The roadmap (`ROADMAP_OCEAN.md`) carries the full work checklist. It has project-scope tags (`[E]`, `[M]`, `[H]`, `[V]`) and a `Validate:` line for each planned item. This page summarises the *current* state. If the two disagree, the codebase is the authority and the roadmaps are the next-best source.

## 17. Revision notes

This page was restructured on 2026-10-12 so that people can read it. The [archive](CAPABILITIES_ARCHIVE.md) keeps the earlier wording. Two kinds of change were made to the facts. Statements that disagreed with the source were corrected, and pure duplicates were merged. Both are listed below for maintainers.

A review pass on the same day added rows C12 to C17 and the list of other changes. Rows C1 to C11 were already rewritten in place in the long-form text (now in the archive), so their earlier wording survives only in the "Earlier statement" column. Where earlier wording did survive in the archive (C5, C15, C17), it carries an inline *Superseded* marker.

**Full notes in the archive:**

- [Corrections made against the source on 2026-10-12](CAPABILITIES_ARCHIVE.md#a49)
- [Statements that look stale but were not changed](CAPABILITIES_ARCHIVE.md#a50)
- [Other changes made in the review pass (2026-10-12)](CAPABILITIES_ARCHIVE.md#a51)
- [Duplicates that were merged](CAPABILITIES_ARCHIVE.md#a52)
- [Where the old sections went](CAPABILITIES_ARCHIVE.md#a53)
