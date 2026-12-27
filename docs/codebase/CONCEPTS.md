# Concepts and Acronyms

Quick reference for the acronyms and short conceptual labels used
throughout the Roundabout codebase docs, source comments, and PR
discussion. Grouped by topic. If you find an acronym in the docs that
isn't here, please add it.

## Numerics — schemes and discretisation

| Acronym | Expansion | What it means in Roundabout |
|---------|-----------|--------------------------|
| **CWC** | Consistency With Continuity | The constraint that tracer-flux must agree with the same depth-integrated mass flux the barotropic continuity step used. Equivalently: `sum_k f_layer(k) = mass_flux_face`. Without CWC, uniform tracers don't stay uniform. |
| **PGF** | Pressure Gradient Force | The pressure-gradient term in the layered momentum equation. Selected by `[ocean.pgf] form=`: Montgomery, FV-lite, FV-Wright, gprime (2-layer) or FV-MOM6. (Older notes call the baroclinic part "BPG".) |
| **PCM / PLM / PPM** | Piecewise Constant / Linear / Parabolic Method | Increasing-order conservative remap reconstructions used by `rdb_remap_column`. PCM is donor-cell, PLM is minmod-limited, PPM is parabolic with monotonicity (Colella-Woodward 1984). |
| **CFL** | Courant-Friedrichs-Lewy | Stability number `u·dt/dx`. Sets the explicit timestep. |
| **SSP-RK** | Strong Stability Preserving Runge-Kutta | Time integrator. Preserves monotonicity properties of the spatial discretisation. Roundabout offers a two-stage SSP-RK2 outer step (`split_scheme = "ssp_rk2"`, experimental); the default is the predictor-corrector `pred_corr`. |
| **CG** | Conjugate Gradient | Iterative linear-system solver used for the non-hydrostatic Poisson pressure correction. |
| **PP81** | Pacanowski & Philander (1981) | Richardson-number-dependent vertical mixing scheme. `nu_t = nu_max / (1 + α·Ri)^p + nu_bg`, with p=2 for momentum and p=3 for tracers. |
| **EOS** | Equation Of State | Density formula. Roundabout uses the linear two-tracer EOS `rho = rho_0 + beta_S·(S - S_ref) - alpha_T·(T - T_ref)`. |
| **PGE** | Pressure Gradient Error | Spurious horizontal pressure gradient that arises in sigma coordinates over steep bathymetry, because constant-density surfaces don't align with sigma surfaces. Mitigated by the Jacobian BPG and by ZSTAR / ZSIGMA vertical coordinates. |

## Numerics — Roundabout-specific patterns

| Term | What it means |
|------|---------------|
| **Mode split** | Separating the depth-integrated barotropic step (cheap, fast wave speed) from the per-layer baroclinic distribution (slow). Each SSP-RK stage runs the barotropic update first, then distributes per-layer. |
| **Vanishing layer** | A layer with thickness ≤ `VANISHING_LAYER_TOL` (≈ `h_min`). Occurs in ZSTAR_FULL when the local depth `H < h_bed_ref`. Carries negligible mass; treated specially by the vanishing-layer-gated centred CWC advection (excluded from the per-layer flux split) and by per-layer kernels that gate on `VANISHING_LAYER_TOL` to avoid `1/h` blow-ups. |
| **Vanishing-layer-gated centred CWC** | The per-face per-layer mass-flux split used by the layered tracer advection. For each face, layers where either side is vanishing are excluded from the per-layer flux (`v_xL(k) = 0`); the residual is redistributed across active layers via a per-face symmetric `frac_face_active = h_face_active(k) / sum h_face_active`. Reduces to the original centred CWC for sigma / zsigma / zstar-lite. |
| **Conservative soft clamp** | Two-pass column-conservative tracer limiter in `ml_clamp_tracer`. Pass 1 clips violators to `[tr_min, tr_max]` and accumulates per-cell `excess_above` and `deficit_below`; pass 2 redistributes the net imbalance into spare capacity within the same column. Per-cell tracer total preserved exactly when the column-mean is in bounds. |
| **Outer-shim + flat-impl** | Pattern for kernels that need to read array-of-derived-types fields (e.g. `tracers(it)%c`) from inside a `do concurrent`. The outer shim dereferences once on the host and passes flat 3D arrays into the inner impl. NVHPC stdpar can't dereference array-of-derived-types indirection from device code; the shim works around that. |
| **`_impl` duplication** | NVHPC won't inline cross-module `acc routine seq` helpers across translation units. For hot kernels we *duplicate* the helper bodies as `*_impl` copies in the calling kernel module so the compiler sees the body in the same TU and can inline it. Trade-off: parallel implementation drift risk vs. measured 3-4× speedups on flux/extrapolate. |
| **ALE** | Arbitrary Lagrangian-Eulerian | A vertical-grid philosophy where layers can move with the flow during dynamics, with periodic remapping to a fixed target grid. MOM6 / NEMO use full ALE; Roundabout uses a "mode-split + remap" half-step that has some of the same benefits but rescales `dz_old` to fit `h_val`. The rescaling has known interactions with hard tracer clamps; Roundabout's conservative soft clamp absorbs them. |

## Computing — hardware and toolchain

| Acronym | Expansion | What it means |
|---------|-----------|---------------|
| **GPU / CPU** | Graphics / Central Processing Unit | Roundabout targets GPUs as primary (via `do concurrent` + OpenACC). CPU multicore is supported via `-stdpar=multicore`. |
| **CUDA** | Compute Unified Device Architecture | NVIDIA's GPU programming stack. Used implicitly via NVHPC's stdpar / OpenACC backends. |
| **OpenACC** | Open Accelerators | Directive-based GPU programming. Roundabout uses bare directives (`!$acc enter data`, `!$acc parallel loop`) for data movement and reductions; `do concurrent` covers the rest. Inert as comments to non-OpenACC compilers. |
| **MPI** | Message Passing Interface | Multi-rank distributed memory communication. Used for multi-GPU / multi-node halo exchange and I/O server. Roundabout supports both `mpi_f08` (modern) and `mpi` (legacy) backends. |
| **NVHPC** | NVIDIA HPC SDK | NVIDIA's Fortran compiler suite (`nvfortran`). Required for GPU offload; Roundabout also supports gfortran and ifx for CPU builds. |
| **DGX** | Deep-learning GPU System | NVIDIA's multi-GPU server hardware. Most Roundabout development happens on a 4-V100 DGX. |
| **SoA / AoS** | Structure of Arrays / Array of Structures | Memory layout. Roundabout uses SoA (one allocatable per field, e.g. `h(:,:)`, `hu(:,:)`) for coalesced GPU access. |
| **TU** | Translation Unit | A single source file as seen by the compiler. Cross-TU inlining is the issue that motivates the `_impl` duplication pattern. |
| **IPA** | Interprocedural Analysis | Whole-program analysis that *would* enable cross-TU inlining (`-Mipa=fast,inline` in NVHPC). Slow and brittle; we don't use it — `_impl` duplication is the deliberate alternative. |
| **FP** | Floating Point | IEEE 754 floating-point arithmetic. Working precision is `wp = real64` (double). |
| **ULP** | Units in the Last Place | The smallest representable difference between two FP numbers. Used to describe rounding-level differences ("ULP-level drift"). |

## Domain — physics, geography, reference codes

| Acronym | Expansion | What it means |
|---------|-----------|---------------|
| **NH** | Non-Hydrostatic | The full vertical-momentum equation including `dw/dt` (not just hydrostatic balance). Roundabout's NH extension uses a CG Poisson solver. Structured-only. |
| **PSU** | Practical Salinity Units | Salinity unit. Open-ocean is ~34-35 PSU; Roundabout uses `S_min = 0`, `S_max = 40` as default conservative bounds. |
| **SSH** | Sea Surface Height | The free-surface elevation `η` above a reference (z=0). `H = h_bed + η`. |
| **vcoord** | Vertical coordinate | Roundabout-specific shorthand. The choice of how to discretise the vertical (sigma, zsigma, zstar, zstar-sigma, zstar-full). |
| **MOM6** | Modular Ocean Model 6 (NOAA/GFDL) | A reference open-source ocean model. Roundabout borrows the full-z* design (`VCOORD_ZSTAR_FULL`) and the conservative tracer limiter pattern from MOM6. |
| **NEMO** | Nucleus for European Modelling of the Ocean | Another reference open-source ocean model. Similar tracer-limiter patterns. |
| **ROMS** | Regional Ocean Modeling System | Reference for the bottom-up `k=1=bed, k=nz=surface` indexing convention and the s-coordinate (Song & Haidvogel) stretching. |
| **SCHISM** | Semi-implicit Cross-scale Hydroscience Integrated System Model | Reference semi-implicit ocean model. Mentioned in capability discussions as the alternative regime to Roundabout's explicit time-stepping. |

## Biogeochemistry (WOMBAT-lite)

The model is in [`rdb_docs/source/biogeochemistry.rst`](../../rdb_docs/source/biogeochemistry.rst); the code in `src/bgc/`.

| Acronym / term | Expansion | What it means in Roundabout |
|---------|-----------|--------------------------|
| **BGC** | Biogeochemistry | Ocean chemistry and biology carried as tracers with source terms. In Roundabout that is the optional `[ocean.wombatlite]` package; with it off the tracer registry has no source terms. |
| **WOMBAT-lite** | World Ocean Model of Biogeochemistry And Trophic-dynamics, lite version | The BGC model (Buchanan et al. 2025, CSIRO), adapted from ACCESS-NRI's GFDL-generic-tracers code under CC BY 4.0 with ACCESS-OM3 as the parity reference. 13 tracers, all mol kg-1. |
| **NPZD** | Nutrient-Phytoplankton-Zooplankton-Detritus | The ecosystem structure: here nitrate, one phytoplankton and one zooplankton class (carbon and iron), detritus, plus chlorophyll, iron, O2, CaCO3, DIC and alkalinity. Stepped in `dt_npzd` sub-steps, pool by pool and semi-implicitly. |
| **PAR** | Photosynthetically Active Radiation | The visible light that drives growth: 0.42 of the net shortwave at the surface, attenuated in three bands by water, chlorophyll, detritus and CaCO3. `radbio` is the layer mean (W m-2). |
| **DIC** | Dissolved Inorganic Carbon | CO2* + HCO3- + CO3--, the tracer `dic`. Exchanges with the atmosphere through CO2. |
| **ALK** | Total alkalinity | The tracer `alk` (Dickson 1981 definition in the carbonate solve). With DIC it fixes the pH and the carbonate speciation. |
| **pCO2** | Partial pressure of CO2 | The surface ocean's CO2 pressure (µatm, the `pco2` diagnostic), from the carbonate solve; the air-sea CO2 flux is set by its difference from the atmosphere's. |
| **Ω (Omega)** | Saturation state of calcite / aragonite | `[Ca++][CO3--]/Ksp`. Below 1 the mineral dissolves; CaCO3 dissolution rates use `1 - Ω`. Diagnostics `omega_cal`, `omega_ara`. |
| **Carbonate solve** | — | The mocsy-derived per-cell solve (`rdb_wombatlite_carbonate`) of [H+], CO2*, CO3--, Ω and pCO2 from T, S, DIC, ALK and depth. A failure is NaN and stops every rank. |
| **dFe / ligands** | Dissolved iron and the organic ligands that bind it | The tracer `fe` (the limiting micronutrient in much of the ocean). Ligands keep iron in solution; the free iron is scavenged by particles, and colloidal iron above the solubility coagulates. |
| **Euphotic depth** | — | The depth to which enough light reaches for net growth: here the base of the deepest layer whose mid-point PAR exceeds 1 % of the surface value (`zeuphot`). |
| **Piston velocity** | Gas transfer velocity `kw` | The speed (m s-1) at which a gas crosses the air-sea interface: `F = kw (saturation - surface concentration)`. Wanninkhof (1992) wind-squared law, scaled by the open-water fraction. |
| **Remineralisation** | — | Bacterial breakdown of organic matter back to nutrients and DIC, consuming O2. In the water column (detritus) and in the sediment. |

## I/O — file formats and conventions

| Acronym | Expansion | What it means |
|---------|-----------|---------------|
| **NetCDF** | Network Common Data Form | Self-describing binary format used for all Roundabout I/O (output, restart, bathymetry, forcing, gauges). Built on HDF5. |
| **HDF5** | Hierarchical Data Format 5 | The underlying storage layer of NetCDF-4. Has a known thread-safety issue under multi-threaded NVHPC builds — tests that touch NetCDF/HDF5 run with `OMP_NUM_THREADS=1` (set via the CTest `ENVIRONMENT` property; see the gotcha in `GOTCHAS.md`). |
| **CF** | Climate and Forecast (metadata conventions) | Standard NetCDF metadata convention. Roundabout's gauge output is CF-1.8-compliant. |

## Documentation, build, and tooling

| Acronym | Expansion | What it means |
|---------|-----------|---------------|
| **FORD** | FORtran Documenter | Tool that auto-generates HTML API docs from `!!`-prefixed Fortran comments. Roundabout uses `!!` after declarations for FORD discoverability. |
| **PR** | Pull Request | GitHub change-review unit. Most Roundabout features ship in one or more PRs. |
| **WIP** | Work In Progress | A branch / commit that isn't ready to merge yet. |
| **TODO** | "to do" | Inline marker for known follow-up work. Larger TODOs are tracked in the roadmap (`docs/ROADMAP_OCEAN.md`). |
| **CMake** | Cross-platform Make | Roundabout's build system. See the CMake-options table in `AGENTS.md`. |
| **CI** | Continuous Integration | Automated build + test. Roundabout's GitHub Actions run pre-commit, the OpenMP lint, a gfortran + OpenMPI compile check, the Python interface's tests and the serial build and unit tests on every PR. The stability and compatibility-matrix workflows run on a PR labelled `full-ci`, on every push to `beta`, on a schedule, and by hand. The MPI workflow runs by hand, with `[run-mpi]` in the last pushed commit's message, or on a PR labelled `full-ci`. |
| **MWE / MRE** | Minimal Working / Reproducing Example | Smallest possible code that demonstrates an issue — e.g. a throwaway `do concurrent` compiler-codegen reproducer used to isolate an NVHPC/flang bug. |

## Project glossary

| Term | What it means |
|------|---------------|
| **Roundabout** | The solver. Named for Canberra — the one big Australian city with no ocean — and its roundabouts, which look a lot like eddies. |
| **rdb_** | Source-file prefix for all Roundabout Fortran modules. |
| **`wp`** | Working precision — currently `real64` (`double` in C). All physical state and arithmetic are in `wp`. |
| **`hgrid_t`** | Horizontal-grid metadata type (cell counts, ghost width, dx/dy). |
| **`state_t`** | Top-level solution state (composition of barotropic, multilayer, NH, forcing, BC, decomp sub-objects). |
| **Mode-split** | (See Numerics section above.) |
| **Outer-shim + flat-impl** | (See Numerics section above.) |
| **`_impl` duplication** | (See Numerics section above.) |

---

Cross-references:
- Codebase map + run lifecycle → [INDEX.md](INDEX.md)
- Per-module / per-kernel / solver call-chain detail → the source `!!` docstrings, rendered by FORD (the old `KERNELS.md` / `SOLVER.md` / `DATA_FLOW.md` were retired in favour of this)
- Dyn-core orientation → [`src/core/ocean/README.md`](../../src/core/ocean/README.md); seam contracts → [CONTRACTS.md](CONTRACTS.md)
- GPU patterns and gotchas → [`FORTRAN_STYLE.md`](../../FORTRAN_STYLE.md), [GOTCHAS.md](GOTCHAS.md)
- Capability matrix and known limitations → [CAPABILITIES_AND_LIMITATIONS.md](../CAPABILITIES_AND_LIMITATIONS.md)
