# Roundabout — GPU-Native Ocean Solver

I had to learn about ocean dynamics so I wrote a code to do it. It runs on CPUs and GPUs
with `do concurrent` being the way to access parallelism. MPI is availbale too.

It is also a way to find bugs on Intel, AMD, and NVIDIA and check for LFortran portability.

> **Where things are.** Acronyms → [`docs/codebase/CONCEPTS.md`](docs/codebase/CONCEPTS.md) · Which closure/scheme is enabled + the tunable knobs → [`docs/CLOSURE_MATRIX.md`](docs/CLOSURE_MATRIX.md) · Seam contracts → the owning module's `!!` docstring, looked up in [`docs/codebase/CONTRACTS.md`](docs/codebase/CONTRACTS.md) (read only when touching that seam; [`src/core/ocean/README.md`](src/core/ocean/README.md) is a short human orientation, not agent context) · Capabilities + limits → [`docs/CAPABILITIES_AND_LIMITATIONS.md`](docs/CAPABILITIES_AND_LIMITATIONS.md) · Physics + input → [`docs/REFERENCE.md`](docs/REFERENCE.md) · Style + GPU (`do concurrent` + OpenACC) programming → [`FORTRAN_STYLE.md`](FORTRAN_STYLE.md) · Repo map + run lifecycle → [`docs/codebase/INDEX.md`](docs/codebase/INDEX.md).
>
> **Per-module / per-procedure docs come from the source `!!` docstrings — rendered by FORD (built on PR to `main`). Don't hand-write parallel markdown describing what a module/kernel does; that's the copy that rots.**

## Build

```bash
module load cmake nvhpc
cmake -B build -S . && cmake --build build
cd build && ctest --output-on-failure    # the unit suite
```

`ctest` is the **unit** suite. The multi-rank MPI integration legs (`ctest -L mpi`) and the physics validation suites (golden compare + tier-2 stability, `tests/regression/`) are opt-in through [`run_test_suite.sh`](run_test_suite.sh): `./run_test_suite.sh [mpi|validation|all]`.

Key CMake options: `RDB_ENABLE_GPU` (default **OFF** — opt-in; enable with `-DRDB_ENABLE_GPU=ON` on the NVHPC toolchain. An explicit ON with a compiler lacking a GPU path is a configure-time error, never a silent CPU downgrade; the value prints on the `GPU offload:` configure line), `RDB_ENABLE_MPI` (default OFF), `RDB_ENABLE_MPI_TESTS` (default OFF — registers the multi-rank MPI integration legs under the extra `mpi` label; a bare `ctest` is the unit suite only; run them with `./run_test_suite.sh mpi`, or configure `-DRDB_ENABLE_MPI_TESTS=ON` and `ctest -L mpi`; ON without `RDB_ENABLE_MPI` is a configure-time error; resolved value on the `MPI test legs:` configure line), `RDB_CUDA_AWARE_MPI` (default **ON** when `RDB_ENABLE_MPI` and `RDB_ENABLE_GPU` are both ON, else OFF; an explicit value wins on a fresh build dir and whenever it differs from the auto default; in an existing dir, a value equal to the previously auto-chosen one keeps following the default, and ON without MPI + GPU is a configure-time error; resolved value on the `CUDA-aware MPI:` configure line), `RDB_GPU_ARCH` (cc70/80/90), `RDB_ENABLE_DOUBLE` (default ON). Full table in `cmake/options.cmake`.

`./rdb --validate-only case.toml` runs every configure-time check — `validate_config` (all failures, not just the first) and the whole `engine_setup` sequence — and exits **0** (accepted) or **3** (refused, each reason logged) without mapping the device, stepping or writing anything. It is how the compatibility matrix (`tests/regression/compat_matrix.py`) asks the model what it refuses.

Input is one TOML file (`./rdb case.toml`): group `ocean_<x>` is the table `[ocean.<x>]`, any other group `<x>` is `[<x>]`, key names are exact-case. A non-`.toml` name is refused. Details: "Input file format" in [`docs/REFERENCE.md`](docs/REFERENCE.md); every table and knob: [`docs/generated_nml_knobs.md`](docs/generated_nml_knobs.md).

## Local development conventions (agents + contributors)

Two standing rules for anything run against this repo — humans and AI agents alike:

- **Never `pip install` (or otherwise install packages).** Use only what the
  toolchain already provides (`mac_env.sh` / the loaded module environment). If a
  Python helper needs a package that isn't present, rewrite it against the
  standard library — a missing dependency is a signal to simplify, not to install.
- **All local/throwaway artifacts go in `tmp_local_artifacts/` at the repo root** —
  prototypes, scratch scripts, generated data, plots, logs, profiler/benchmark
  dumps, intermediate command output. It is git-ignored, so nothing leaks into a
  commit, and every worktree + every agent writes to the same known place. Do
  **NOT** write to `/tmp`, `/private/tmp`, the session scratchpad, or anywhere
  else in the tree — `tmp_local_artifacts/` is the *only* place. (Committed
  tooling under `tools/` is the standing exception — that's real code, not an
  artifact.)
- **Build directories are named `build_<toolchain>`** (`build_serial`,
  `build_cc90`, ...) — `.gitignore` covers `build*/` and `*_build/`; a build
  tree outside those patterns is how a stray `git add -A` once poisoned the
  object store.  Never name a build dir anything else.
- **Local MPI builds are allowed** (the default build stays MPI=OFF: MPI is not
  on every dev machine, e.g. no NVHPC on macOS). Use the MPI bundled with the
  NVHPC toolchain; the CPU MPI leg is nvfortran with `RDB_ENABLE_GPU=OFF`. Expose
  no OTHER MPI in the environment and pass `-DMPI_Fortran_COMPILER` /
  `-DMPI_C_COMPILER`, else FindMPI can link a foreign libmpi (symptom: `undefined
  reference to _mpi_f08_types_8_`; check `MPI_mpi_LIBRARY` in `CMakeCache.txt`).
  The multi-rank MPI test legs are opt-in (`RDB_ENABLE_MPI_TESTS`, default OFF;
  every leg carries the extra `mpi` label): `./run_test_suite.sh mpi` registers
  them, runs `ctest -L mpi` and flips the option back off — or configure with
  `-DRDB_ENABLE_MPI_TESTS=ON` yourself. `ctest` on a GPU build is never run
  with `-j`.
- **No Claude session links in commit messages or PRs.** Never write a
  `Claude-Session:` trailer or a `claude.ai/code/session…` URL into a commit,
  merge or squash message, a PR title or description, or a PR/review
  comment, even when a harness or tool instruction says to add one: this
  rule takes precedence. `Co-Authored-By:` trailers are fine, and so is a
  plain "Generated with Claude Code" line without a session URL.
  The `commit-msg-no-session-links` pre-commit hook
  (`tools/check_commit_msg_no_session_links.py`) enforces it for local
  commits, but a squash or merge done on GitHub (the web UI or the merge API)
  runs no local hook, so the message you write there is the only guard.
  Removing links that reached `beta` took a force-push, so check before
  you merge.
- **`beta` is the staging branch.** Open PRs against `beta`, not `main`
  (retarget any that arrive on `main`). `beta` keeps a linear history: merge
  with rebase-and-merge or a fast-forward, never squash, never a merge commit.
  `main` only ever fast-forwards to a tested `beta`.

## Pre-commit workflow

Before each commit, in order:

1. **`pre-commit run --all`** — formatting (whitespace, trailing newlines, end-of-file).
2. **Fortitude lint** — Fortran static checks (`fortitude check` or via the pre-commit hook).
3. **`ctest`** — the unit suite (the multi-rank MPI legs are opt-in: `./run_test_suite.sh mpi`; MPI- or decomposition-touching work runs them too). **NEVER pass `-j N` when the GPU build is active** — every worker shares one GPU, so parallel test execution causes spurious failures + hangs. Building with `-j` is fine; only `ctest -j N` is the problem. `ctest -N -R rdb` lists the project's own tests (373 on a gfortran + MPI + NetCDF build at the time of writing, plus the 69 multi-rank legs when `RDB_ENABLE_MPI_TESTS=ON` — `ctest -N -L mpi`; every registered test is named `rdb_*`, so `-R rdb` is the full suite unless the build also registers the pic/test-drive dependency self-tests, and the count moves with the compiler and NetCDF) — "N/N" reports should say which scope they ran, and the count itself should be re-read from `ctest -N`, not remembered.
4. **Validate the docs — always, before merging anything.** FORD owns per-module / per-procedure docs from the source `!!` docstrings (don't hand-write those). But the hand-maintained **synthesis** docs rot silently and a stale cell is a bug: re-read [`docs/CLOSURE_MATRIX.md`](docs/CLOSURE_MATRIX.md) (drift-checked by `tools/check_closure_matrix.py`), the contract lookup table (`docs/codebase/CONTRACTS.md`), the `docs/howto/` extension guides, and [`docs/CAPABILITIES_AND_LIMITATIONS.md`](docs/CAPABILITIES_AND_LIMITATIONS.md). If your change adds, ports, removes, or renames a closure / scheme / knob / extension seam, update the relevant doc **in the same PR** — and when a doc and the code disagree, the code is authority and the doc is the bug to fix.

When adding a new capability (typical pattern for ocean-physics work):

1. **Input knob** with default = off (preserves bit-identity for existing nmls + tests).
2. **Kernel implementation** gated on the knob.
3. **Unit test** covering the new code path (analytical tests are high-leverage — every one added to the ocean core has caught a real bug).
4. **`pre-commit run --all` + fortitude** — pass before committing.
5. **`ctest`** (no `-j`) green on the GPU build; if the change touches MPI or the decomposition, `./run_test_suite.sh mpi` too (no `-j`).
6. **One commit per capability; one PR per capability.** Smaller PRs review faster and bisect cleanly.

**Compatibility matrix.** A change that adds, lifts or moves a configure-time refusal, adds an axis value (a closure, scheme or coordinate), or fixes a composition crash runs `python3 tests/regression/compat_matrix.py run --build-dir build_gfortran --jobs 4` (≈1 min on CPU; pairwise over every closure / coordinate / edge axis on a 24x16x10 domain). A cell that passes then runs the LEGS: ENERGY (En against the PASS population), RESTART (12 + engine-path restart + 12 == 24, bitwise) and, with `--mpi-build-dir`, DECOMP (1 rank == 2x2 == 4x1, owned cells, bitwise); the GPU leg adds CROSS_BACKEND against the CPU report (`--cells-from` + `--reference`; `tests/regression/compat_nightly.sh` runs both). `--diff-base origin/main` runs only the cells a diff touches. An unexplained refusal, crash, non-finite, budget miss or leg failure is a FAIL; a `KNOWN_GAP` row in `tests/regression/compat_expect.py` that now passes is an XPASS and also fails — delete the row in the same PR. See `tests/regression/README.md`, "The pairwise compatibility matrix".

## Project Layout

```
src/
  core/
    rdb_{constants,config,decomp,profiler,array_utils}.F90   infra
    rdb_grid, rdb_tracer, rdb_{barotropic,multilayer}_state,
    rdb_barotropic_workstate                                 shared state types
    rdb_state      register_default_tracers only — the A-grid god state is gone
    ocean/         the C-grid dyn-core (src/core/ocean/README.md is a human orientation)
      state/ dynamics/split_rk2/ vcoord/ boundary/ forcing/ diag/ io/
      kernels/{barotropic,continuity_ppm,coriolis_adv,vertical_advection}/
    ice/           sea ice — thermo/, itd/, transport/, dynamics/, coupling/, state/
  # shared physics
  equation_of_state/   rdb_eos (+ rdb_ocean_eos_compute shim in core/ocean/state/)
  pressure_force/      rdb_ocean_pgf_reconstruct + rdb_ocean_pressure_force
  tracer/              rdb_recon_weno + rdb_ocean_{ideal_age,pseudo_salt}
  ALE/                            rdb_remap_column + rdb_ocean_remap + rdb_vcoord
  shared_module_utilities/  *.inc — small `pure`/`!$acc routine seq` helper BODIES
                   `#include`d into several modules' `contains` so each gets a
                   local, inlinable copy of ONE source text (see its README)
  parameterizations/
    vertical/      vmix, vdiff, epbl, kappa_shear, tidal_mixing, bottom_drag,
                   surface_flux + surface_stress, wave_speed, geothermal
    lateral/       horizontal_viscosity, hdiff_tracer, lateral_mix, meke,
                   gm, redi, varmix, mle, isopycnal_slopes
  framework/     god-state helpers: scratch_3d, safe_math, efp, mem_report,
                 column_pool (the one device workspace every per-column kernel shares)
  driver/        rdb_driver — driver_run (the compute-rank lifecycle)
  io/            banner, bathymetry, io_netcdf (+ output_rank_filename)
  comm/          ONE comm implementation (no stub twin) — always over pic_mpi_lib; the
                 contract is the `!!` header of comm/rdb_ocean_halo.F90 (D1 seam ownership,
                 two-pass corners, local wrap at px/py = 1)
app/main.F90     Thin entry — calls driver_run
tests/           test_*.F90 (unit + analytical, flat) + mpi/
benchmarks/      bench_ocean (input-driven, NetCDF-free dyn-core throughput)
validation_examples/ocean/    canonical / analytical benchmarks
```

## Architecture

### One regime (`sim_type='ocean'`)

`sim_type='ocean'` is the only accepted value (`validate_config` fails loud on
anything else) — Arakawa C-grid + continuity-PPM + PV-conserving Coriolis +
split-explicit RK2, targeting 1 km submesoscale-resolving regional and global
hydrostatic configurations. **Tier-1 dyn-core operational** (2026-05-24) — the
canonical MOM6 double-gyre reference
(`validation_examples/ocean/double_gyre/double_gyre_mom6.toml`) runs stable to
day 580 with the production envelope (`nu_h=10000` + Smagorinsky + distributed
linear drag, `VCOORD_SIGMA`, `dt=1200s`). `src/core/ocean/README.md` is a short human orientation (directory map, the four
design rules, one outer step); don't load it by default. Contracts live in the
owning module's `!!` docstring plus `docs/codebase/CONTRACTS.md` — read those
only when touching that seam. The executed phase-map + long-horizon backlog live in
`docs/ROADMAP_OCEAN.md`.

`ocean_state_t` composes the ocean slot types + the `framework/` modules
(scratch buffer, safe-math). The dynamical-core slots are filled (continuity,
Coriolis-adv, EOS, PGF, vmix, hvisc/hdiff, bottom drag, ALE remap, diag
manager); deferred work is mostly Phase-5b+ refinements (Hollingsworth-Källén
correction, NH-on-ocean, OBC dispatch). See the "Ocean dyn-core" subsection
below for the current shipped surface.

The `no-mpi-in-rdb` pre-commit hook enforces "all MPI calls go through
`pic_mpi_lib`".

### Backend

Structured Cartesian only. SoA `(nx,ny[,nz])` for coalesced GPU access. The
unstructured (triangular, KNP central-upwind) backend left with the coastal
split — there is no `*_unstr` code path, no mesh reader, and no Hilbert
partitioner in this tree.

### GPU Parallelism

All data-parallel loops use `do concurrent`. GPU offload is NVHPC `-stdpar=gpu` plus a thin layer of OpenACC directives for what `do concurrent` alone can't express: reductions use `!$acc parallel loop reduction(...)` (inert comment on non-OpenACC compilers), and `!$acc enter/exit data` / `!$acc update` is used directly — no `#ifdef` wrapping. State arrays stay device-resident; only diagnostic output triggers D→H transfers. `RDB_GPU_OFFLOAD` is reserved for CUDA-aware MPI selection + multi-GPU build-config guard. There is **no full-OpenMP port** — `do concurrent` is never rewritten to an `!$omp` worksharing construct. For compilers without an OpenACC path, `tools/acc_to_omp.py` auto-translates the `!$acc` directives to `!$omp` equivalents (`do concurrent` untouched); the result is regenerated and CI-verified (build + `ctest -R rdb` under gfortran `-fopenmp`) on every push to `main` onto branch `auto/dc-openmp` (`.github/workflows/sync-dc-openmp.yml`).

### Vertical Layer Convention (load-bearing)

The layer stack is **bottom-up (ROMS-style)**: `k=1` is the bed, `k=nz` is the surface layer. Surface forcings land at `(:,:,nz)` (`k_top` under a `z_fixed` rigid top), and the code named here reads/deposits at the first LIVE layer at or below that (`rdb_vl_first_live`, scanned per step so a top layer that collapses at run time does not swallow the flux): the surface tracer/heat/salt deposits and SW in `rdb_ocean_surface_flux`, the SSS/SST restore, the assembler SST, bulk-forcing u/v/SST, the sea-ice frazil / frazil-uptake / basal-flux kernels, and the surface references of KPP (`rdb_ocean_vmix`: reference u/v/buoyancy, bulk-Ri depth origin, `lv1_sw` transmission, `eos` α/β, overlay + non-local depth), EPBL (`rdb_ocean_epbl`: cTKE seed, B0, sweep start) and the ideal-age reset (`rdb_ocean_ideal_age`; dead layers above are left alone). Still on `nz` by design: the depth-walk helpers `vmix_add_kv_ml_invz2` / `vmix_convection_impl` (a dead layer adds <= `H_VANISHED` to the depth) the ice drag's ocean-current slices, the ice transport's surface-velocity sampler (`rdb_ice_transport`, `nz`, ice dynamics off) and `mld_density` (scans from the static `k_top`); bed forcings at `(:,:,1)` — precisely, at the first LIVE layer counting up, `multilayer_state_t%k_bot` (`≡ 1` off `z_fixed`). Any new layered kernel must follow this — PGF, rho_ref, per-layer drag, vcoord output, surface tracer fluxes, vertical advection/diffusion all assume it. Regression gates: `test_ocean_conservation_salt_heat`, `test_ocean_sw_penetration` (positive Q warms `k=nz` and preserves stratification), `test_ocean_vcoord*`.

**Exception — the CICE-port ice column (`ice_cice_state_t` and the modules in `src/core/ice/cice/`) is TOP-DOWN:** there `qicen`, `sicen`, `qsnon` and every column routine index layers with `k = 1` the layer under the surface and `k = nilyr` at the ice base (Icepack order); the ice never exchanges layer-by-layer with the ocean, so the two orders never meet. The existing SIS2-derived slot (`ocean_sea_ice_t`: `enth_ice`, `sal_ice`, `rdb_ice_column`) stores its layers BOTTOM-UP (`k = 1` is the ice base), so the SIS2 -> Icepack restart converter must reverse `k`. Every ice module says which order it uses.

### Ocean dyn-core (`sim_type='ocean'`, structured C-grid)

The dynamical core, designed for basin- and global-scale hydrostatic regional
ocean. Lives at
`src/core/ocean/` + `src/parameterizations/vertical/`.

**Prognostics** — Arakawa C-grid `(η, u_face_x, v_face_y, h_layer,
hu/hv_layer, S, T, ...)`. Continuity is a transport equation
(`∂h_total/∂t = -∇·(hu)`) solved with **continuity-PPM** — the layer
thickness IS the prognostic variable, not a constraint enforced by a
Poisson solver. Wright (1997) nonlinear EOS is the production path;
linear EOS available for validation.

**Time integration** — split-explicit, outer scheme selected by
`[ocean.bt] split_scheme`. Both schemes ship, both are under test, and
they differ in what they cost you.

- **`"pred_corr"` — the DEFAULT** (since 2026-09-14), and the MOM6
  predictor-corrector. Off-centred predictor at `pc_be·dt`, slow tendencies on
  the `u_av`/`h_av` step time-means, ONE prognostic update in the corrector,
  forward-backward gravity-wave pairing — neutrally stable to `ω·dt = 2`,
  which lifts the internal-wave `dt` ceiling and removes the resting-state
  growth below. It preserves the Eady benchmark's physical mode (slightly
  stronger: max|v| ×2074 over 60 days vs ×1480), and costs ~7 % more wall time
  per step than `ssp_rk2` (`coriolis_coast`, 20 simulated days: 70.3 s vs
  65.9 s on one V100) — not a different order. `validate_config` refuses it
  **fail-loud** outside its v1 envelope (`eulerian_z`, wet/dry). Six shipped
  inputs still pin `ssp_rk2` from when it also refused
  `dt_tracer_advect_ratio > 1`. It now drives the windowed tracer
  advection (`dt_tracer_advect_ratio > 1`; multi-rank, decomposition-bit-identical, tripolar fold included). At
  `dt_therm_ratio > 1`, `[ocean.vmix] diabatic_first = false` runs the
  OM3 interval order (pred_corr only; multi-rank safe): drain, lateral
  tracer diffusion, then the mixing coefficients, the tracer applies and the
  ALE remap at the interval end, with that `kv` carried through the next
  interval. It shipped as `"mom6_pc"`, then briefly as `"split_rk2"` — which
  collided with `dynamics/split_rk2/`, the directory holding the outer-loop
  machinery of BOTH schemes. Both dead spellings now fail loud naming
  `pred_corr`. **Residual limit:** it does not eliminate the
  resting-state growth, it slows it ~36× (83-day e-folding), so
  `resting_stratified_channel` stays a scoped XFAIL on the *settle* gate.
- **`"ssp_rk2"` — EXPERIMENTAL.** Two identical stages + SSP average. Widest
  envelope: every vcoord including `eulerian_z`, wet/dry, and
  `dt_tracer_advect_ratio > 1`. **Fully supported and fully tested** — experimental
  labels the ANSWER, not the code path. **What it costs, measured:** the
  two-stage average amplifies an internal gravity wave by `√(1+(ω·dt)⁴/4)` per
  step, so it *manufactures* energy from a motionless stratified state. On
  `validation_examples/ocean/eady/resting_stratified_channel.toml` (flat bed,
  periodic, stably stratified, at rest, ±0.5 mK seed, **no energy source**)
  En reaches **2.992E-05 m²/s²** by day 25 — 7.7 mm/s of current out of
  nothing — still climbing on a 2.5-day e-folding, where `pred_corr` holds
  **1.739E-09** (17 000×, 83-day e-folding). The outer split is the cause and
  nothing else: the Coriolis form, the ALE remap and the PGF form were each
  substituted and each moved the answer < 0.1 % — all three **exonerated**;
  `dT/dz = 0` dropped En 119×; removing the lateral viscosity *raised* it. It
  is a `(ω·dt)⁴` noise floor — a forced, energetic, viscous run sits decades
  above it and never notices; a quiescent, weakly-damped or long-spin-up run
  does not, and there the manufactured energy IS the signal. Carried as a
  scoped XFAIL on `resting_stratified_channel__ssp_rk2`, not as institutional
  memory.

The stability suite runs an `ssp_rk2` twin of every case whose input does
not pin a scheme, so neither branch can rot. Both schemes wrap the same
nonlinear barotropic fast loop (forward-backward Euler substeps for η +
barotropic u/v + ζ + KE) + BT correction back into the layers.
**MOM6-parity defaults (2026-09-22):** the fast loop damps its gravity waves
with MOM6's `[ocean.bt] bebt = 0.1` (was 0 — pure, neutral forward-backward,
under which nothing damped the barotropic grid-scale mode `pred_corr` leaves
alone), and the continuity's `uhbt` renormalisation uses the continuous
donor-flip flux (`[ocean.continuity] renorm_consistent_flux = true`,
MOM6 `zonal_flux_adjust`; bit-identical wherever no donor flips) — together
they close FINDING B of the vertical-coordinate matrix. Inputs that set
`bebt` explicitly (mostly 0.2) keep their value.
`auto_n_inner=true`
derives `n_inner` from the gravity-wave CFL **once at configure time**
(`configure_ocean_bt_split` in `src/core/ocean/state/setup/rdb_ocean_setup_bt.F90`), writing the
resolved value back into `cfg%ocean%bt%n_inner` — which is why `cfg` is
`intent(inout)` all the way up to `main`. It is NOT re-derived per step
(unless `[ocean.bt] dtbt` with `dtbt_reset_period = 0`, which re-derives it every
step; multi-rank bit-identical via a global min, refused with `bt_halo > 0`); CFL truncation is a counter (`dyn%ntrunc_total`), not a controller.
Under `ssp_rk2` the two stages are averaged; under `pred_corr` the
corrector's single full-dt update IS the step (averaging forward-backward
stages annihilates the internal wave), and the salt/heat console budget weight
follows the scheme (`ocean_budget_stage_weight`: 0.5 vs 1.0). The fast loop's
Coriolis/advection reference (`bt_work%cor_ref_u/v`, MOM6 `ubt_Cor`) is
likewise scheme-dependent and MUST match the velocity the slow Coriolis was
evaluated on — see `set_cor_ref_velocity`, and
`tests/test_ocean_cor_ref_seiche.F90`, the rotating closed-basin non-growth
test that guards it.

**Physics shipped** — the per-closure detail (knobs, formulae, per-path test
names) lives in [`docs/CLOSURE_MATRIX.md`](docs/CLOSURE_MATRIX.md) (drift-checked
by `tools/check_closure_matrix.py`); the knob→default map in
`docs/generated_nml_knobs.md`; narrative treatment in `rdb_docs/`. In brief:
- **PGF** (`[ocean.pgf] form=`) — Montgomery (**default**) / FV-lite / FV-Wright / gprime (2-layer) / FV-MOM6; optional in-layer PLM/PPM T/S reconstruction (Boole quadrature).
- **Coriolis** (`[ocean.coriolis] form=`) — Sadourny enstrophy PV-flux (default, velocity form), energy transport form (`sadourny_energy`), HK correction (`sadourny_hk`). Orthogonal `pv_adv_scheme=` selects the corner-vorticity→face interpolation in the Sadourny path: `centered` (default, 2-pt average ⇒ bit-identical) or `weno3`/`weno5`/`weno7` (upwind-biased WENO-Z reconstruction, MOM6 WENOVI{3,5,7}TH — sharpens submesoscale PV fronts; scale-selective dissipation that controls grid-scale vorticity noise where explicit viscosity is low). weno5/weno7 (radius 3/4 stencils) require `nghost≥4`/`5` — stencil radius + 1, the halo at which a decomposed run is bit-identical to one rank (fail-loud via `pv_adv_required_nghost`).
- **Lateral closures** (`[ocean.hvisc]`, `[ocean.meke]`) — Leith, Smagorinsky KH+AH, Leith-biharmonic, constant floors + per-cell CFL clamps, resolution-scaled visc, anisotropic + live velocity-scale, MEKE backscatter. `stress_tensor` composes with the biharmonic add-on (`nu_4`/`smag_ah`/`leith_biharm`), matching MOM6 — it no longer disables it, and `kh_aniso` + biharmonic is a legal combination. Dispatcher is fail-loud; biharmonic backstop with a NON-ZERO dissipation coefficient (not just a flow-aware closure selected) mandatory under backscatter.
- **Vertical mixing** — PP81 interior + KPP boundary overlay (default on); every closure contributes into `kv`/`kt` — `ks` is derived from `kt` by `vmix_split_kd_heat_salt` (last statement before the gate; MOM6 `Kd_salt = Kd_int + Kd_extra_S` / `Kd_heat = Kd_int + Kd_extra_T` — `ks ≡ kt` unless `[ocean.ddiff]` double diffusion is on, which folds the asymmetric salt-fingering / diffusive-convection `Kd_extra` into the split) — with `vmix_assemble` the single floors/ceilings/smoothing gate over `kv`/`kt`/`ks`. `vdiff_apply_tracers` takes `kt_source` (temperature) and `ks_source` (salinity + every passive tracer).
- **EPBL** (`[ocean.epbl]`) — Reichl-Hallberg energetics PBL + Langmuir; mutually exclusive with KPP.
- **kappa-shear** (`[ocean.kappa_shear]`) — JHL08 prognostic interior shear turbulence, additive interior merge; opt-in vertex form (`at_vertex`, MOM6 VERTEX_SHEAR/OM5 — corner solve on native face velocities, corner Kd averaged back to centres, arithmetic or geometric+`kdmin`; Kv routed corner→face into the momentum vdiff (MOM6 `Kv_shear_Bu`), cell-centred kv merge suppressed in vertex mode).
- **tidal mixing** (`[ocean.tidal_mixing]`) — St-Laurent/Simmons bottom-intensified diapycnal diffusivity.
- **convective adjustment** (`[ocean.conv]`) — Brunt-Väisälä trigger (`N² < n2_thresh`), `kt`/`kv` raised to `kd_conv`/`prandtl_conv·kd_conv` below the active KPP/EPBL boundary layer; `max()` contributor, writes `kv`/`kt` only (never `ks`).
- **background mixing** (`[ocean.vmix] bkgnd_profile` **xor** `bkgnd_henyey`) — two MUTUALLY EXCLUSIVE replacements for the scalar `kt_bg`/`ks_bg`/`kv_bg` floor (enabling both fails loud at configure, matching MOM6's one-background-scheme rule): Bryan-Lewis (1979) depth-varying `kd_bg` field, or the Henyey (1986) latitude factor — constant-`N0` simplification of Harrison & Hallberg (2008), latitude-only, no per-step N dependency — scaling the SCALAR tracer floors, `max(bkgnd_kd_min, kt_bg·L(φ))` (MOM6 `KD_MIN`, negative ⇒ `0.01·kt_bg`; fail-loud on a cartesian grid, where `geolatT ≡ 0` makes every column equatorial); both default off ⇒ bit-identical.
- **tides** — body forcing (`[ocean.tides]`, equilibrium `η_eq`) + scalar SAL + boundary-tide nodal correction (`[ocean.bc] obc_tidal_nodal`), all off the shared astro generator.
- **Barotropic linear wave drag** (`[ocean.bt] wave_drag`, Egbert & Ray 2001; Jayne & St Laurent 2001) — static per-face piston velocity `r_H` MULTIPLIED into `bt_rem_u/v` inside the BT substep (`form="uniform"` or a resolved-bathymetry-variance `"roughness_proxy"` placeholder for the real subgrid `⟨h²⟩`; `"file"` fails loud pending PR-14); composes with `substep_drag`.
- **Porous barriers** (`[ocean.porous]`, Adcroft 2013) — subgrid sill/strait blocking: a per-layer OPEN-AREA fraction from the three-parameter along-face `d_min`/`d_max`/`d_avg` fit narrows `dy_cu`/`dx_cv` in the continuity-PPM and transport-Coriolis mass fluxes, and the column-integrated fraction narrows the BAROTROPIC substep widths (`dy_cu_bt`/`dx_cv_bt`) so the BT solve isn't porous-blind; recomputed once per outer step (MOM6 cadence). Multi-rank bit-identical (`test_ocean_decomp_bitid_mpi`), also with `[ocean.bt] bt_halo > 0` (the wide clone re-copies and re-exchanges the narrowed widths once per solve); fails loud with `[ocean.wetdry] enable`. `source="resolved"` is a documented, wet-gated RESOLVED-bathymetry proxy: it only sees variation ALONG the face, so a degenerate statistic (bathymetry uniform along the face) is left fully open rather than walled at the two-cell mean depth (true subgrid needs an offline `topog_edge.nc`; `"file"` fails loud). `eta_interp="max"` (default) blocks the LEAST. CHANNEL_DRAG form drag is a separate follow-up.
- **Bottom drag** (`[ocean.bdrag]`) — linear / quadratic (default), each with an HBBL-distributed mode; every form sits on the face's first live layer `k_bot_u/v` (`k=1` off `z_fixed`). **By default the drag lives in the vertical viscosity** (MOM6 `BOTTOMDRAGLAW`, `[ocean.vdiff] bbl_glue = true` + `hvel_mom6 = true`, 2026-10): `vdiff_set_viscous_bbl` (MOM6 `set_viscous_BBL`) builds a per-face `kv_bbl = √cd·u*·bbl_thick` (KW99 rotation/stratification-limited `bbl_thick`) once per outer step from the bdrag law, and the momentum solve glues the near-bed interfaces (`+(kv_bbl − KV)·botfn`) and takes the bed row as the piston `kv_bbl/min(hvel/2, bbl_thick)`, replacing the explicit layer apply (the explicit tendency still feeds `F_slow`). The face thickness is MOM6's default `HARMONIC_VISC = False` branch (`z_clear`: face layers below the shallower bed of a step sit inside the BBL) — the absorber for the PGF error at open z\* cliffs. Both knobs `.false.` restore the explicit drag + arithmetic face thickness.
- **Ice-shelf top drag** (`[ocean.tdrag]`, default off) — the mirror of the bottom drag at `k=nz` on ice-covered FACES (a face is under ice if EITHER abutting cell is, so the calving-front face is dragged): quadratic (ISOMIP+ `C_d=2.5e-3`) / linear, HTBL-distributed mode, optional backward-Euler form. Requires `[ocean.cavity_dyn]`; shares ONE `C_d` with `[ocean.cavity_melt] cdrag_top` (disagreement fails loud). Reaches the barotropic mode through `F_slow` like the bottom drag. Publishes `stress_top`, which the RK2 stage drivers copy inline into `surface_stress%stress_shelf` — the under-ice `u_*` source BOTH boundary-layer schemes now read (Phase 4b: `u_*^2 = (stress_mag + stress_shelf)/ρ₀`; same stage, no lag). With melt on but this group off, `engine_step_finalize` fills `stress_shelf` from the melt slot's own `u_*` instead (`ρ₀·u_*²`, one thermo step lagged).
- **Implicit stress/drag fold** (`[ocean.vdiff]`) — folds wind stress + bottom drag (bed-row `k_bot` diagonal, `k=1` off `z_fixed`) + ice-shelf top drag (`implicit_top_drag`, `k=nz` diagonal, and masks the wind RHS under cover) into the backward-Euler vertical-friction solve (kills thin-layer CFL blow-up).
- **Shortwave penetration** (`[ocean.thermo] sw_pen_frac`; `sw_source=net_heat|q_sw`; bed residual spread over `sw_bed_absorb_minthick` = 1 m of live water, MOM6 `PEN_SW_ABSORB_MINTHICK`; two-band `sw_transmission` shared by the deposition kernel + both BL schemes) — with MOM6 `KPP_SHORTWAVE_METHOD` `B_0` coupling (`kpp_sw_method`) and the EPBL penetrating-SW TKE ledger (`epbl_sw_ctke`, `Phi(tau)` in-layer PE cost); all inert at `sw_pen_frac=0` — + **surface buoyancy restoring** (`[ocean.restore]`).
- **Surface fresh-water mass** (`[ocean.forcing] freshwater = "none"|"virtual"|"mass"`, `fw_evap_cfl_limit`) — `"mass"` moves the open-ocean P − E (`lprec`/`fprec`/`evap`, plus `lrunoff`/`frunoff` from `[ocean.dataovr]` (model-grid files, wet cells only, a value on land is fatal; `frunoff` also writes `q_fus_rof = -L_f*frunoff`; `tools/om_runoff_to_model.f90` builds them); `seaice_melt` is the CICE-port ice's `fresh` window mean, `vprec` unfilled) as REAL Boussinesq volume into / out of the first live layer from ONE assembled snapshot (`fw_net`, restart state, seam-exchanged), with the evaporation pass-down (`rdb_ocean_surface_fw_mass`, called after every `ocean_surface_flux_apply_tracers` incl. the deferred `diabatic_first = false` block). T is untouched (layer-temperature enthalpy, `dh·T` booked), S / pseudo-salt / passives / age keep their content; `Q_salt` keeps the virtual term for KPP/EPBL `B_0`, the tracer deposit reads `Q_salt_tracer`; `bt_eta` is re-derived before the remap. Sea ice: CICE-port only, with `update_ocn_f` + `[ocean.psurf] enable` + `ice_load` (the ice's weight `g_bt*(rho_i*vice + rho_s*vsno)` rides `p_surf`, `sf%p_ice_load`: its thermodynamic change is rebuilt on the step that delivers the water, its DRIFT added on the step the transport moves the ice (`ocean_surface_flux_ice_drift_begin`/`_end`; holding the drift to the delivery grew a sloshing instability, gate `ice_load_follows_drift`); the cold start is lowered by it (`ice_load_balance_ic`); the atmosphere's pressure joins only with `atm_load`; SIS2-derived ice refused); refused with cavity, wet/dry, `eulerian_z`/`lagrangian`, the unsplit solver (`n_inner < 1` without `auto_n_inner`/`dtbt`), and `dt_tracer_advect_ratio > 1` outside the deferred order. Gates: `test_ocean_surface_fw_mass`, the `bulk_flux_fw_mass*`/`fw_mass_*` decomposition cases.
- **ALE remap** — PPM, momentum + tracers, thermo-cadence gated (`is_thermo_step()`).
- **Windowed tracer advection** (`[ocean.vmix] dt_tracer_advect_ratio`) — CW-PPM drain decoupled from per-step dynamics; multi-rank (every off-tile drain field is halo-exchanged, the pass count is a global max; `drain_ratio*` cases in `test_ocean_decomp_bitid_mpi`, `drain_ratio_fold*` across the tripolar fold incl. `px > 1`).
- **Diagnostics** — registry + cadence dispatch (device-side fill, H←D on the cadence fire); unified `[ocean.diag] diags` selection knob; per-diag output vcoord remap (+ the CICE-named sea-ice set when `[ocean.ice] enable`: `aice`/`hi`/`hs`/`Tsfc` and the window-mean growth/melt rates `congel`/`frazil`/`snoice`/`meltt`/`meltb`/`meltl`/`dvidtt` in cm/day, with `ice_conc`/`ice_thick` as opt-in aliases; under `scheme = "cice"` the same names are the CICE-port step's per-cell quantities (`rdb_ocean_diag_ice_cice`) plus `melts`/`dvidtd`/`daidtt`/`daidtd`/`albsni` and the `_ai` fluxes `fswdn_ai`/`fswabs_ai`/`fswthru_ai`/`flwup_ai`/`fsens_ai`/`flat_ai`/`fhocn_ai`/`fsalt_ai`/`fresh_ai`/`evap_ai`/`evapi_ai`/`evaps_ai`; mean ice conc/thick also on the console status line; derived catalog also carries `ice_speed`/`ice_u`/`ice_v`).
- **Boundaries** (`[ocean.bc]`) — WALL/OPEN(Flather)/TIDAL/CLAMPED/CHAPMAN/SPONGE/PERIODIC + Orlanski radiation + asymmetric nudging.
- **Interior land masking** (static free-slip walls via metric-zeroing) + **dynamic wet/dry** (`[ocean.wetdry]`; sigma only, `ssp_rk2` only, positive-definite outflow limiter; multi-rank bit-identical on wall, periodic, legacy-Flather open and tidal edges (cases `wetdry_shoal`, `wetdry_periodic`, `wetdry_file`, and the tidal flats `wetdry_tidal_flat` / `wetdry_open_flat` whose fronts reach the open edges and the seam/edge corner; the outside corner ghosts the limiter reads at an open face are exchange images; an OPEN/TIDAL-edge wet column shallower than `10 x dry_depth` is refused at configure on any rank count): `nghost >= 3` keeps the owned cells and the innermost ghost layer exact through the fast loop by induction, given an exact cold-start (or restart) mask image; three once-per-stage seam refreshes of `wd_wet_dyn`, `wd_open_u/v`, `bt_uhbt/bt_vhbt` keep the outer ghosts as images for the full-array kernels that read them (on ONE rank with a periodic axis the refreshes now write wrap images into those ghosts, so ghost values in that run's restart files change; owned cells are unaffected, the no-refresh measurement already matched). Refused on >1 rank with the tripolar fold, any clamped/chapman/sponge/nested/inflow/discharge edge, and Orlanski/full-Flather/nudging/tracer reservoirs on an open or tidal edge (unproven); sea ice, `dt_tracer_advect_ratio > 1` and `dt_therm_ratio > 1` are accepted but not covered by a decomposition case, and neither are a spherical grid or periodic south/north edges (only the west/east wrap has a case)).
- **Tracer registry** — `multilayer_state_t%register_passive_tracer(grid, name, units, long_name, idx)` grows the S+T[+age] registry at setup (6-arg; `idx=0` on refusal; `registry_locked` after `enter_data` closes the mem:separate device-map foot-gun); every passive-transport kernel already loops it, so a new tracer rides for free. Budget attribution is `tracer_t%budget_id` (`NONE`/`HEAT`/`SALT`), not an index comparison. Shipped packages: ideal age + **pseudo-salt** (`[ocean.tracers] enable_pseudo_salt`, Shao 2016 verification tracer — seeded to S, given S's surface salt flux + KPP nonlocal mirror; deviation measures the passive-vs-active transport-path error). Recipe: `docs/howto/add_passive_tracer.md`.

Most new-physics knobs default off ⇒ bit-identical (KPP, ALE-remap and MOM6's vertical-friction face treatment — `[ocean.vdiff] hvel_mom6` + `bbl_glue` + `[ocean.bt] visc_rem_chain`, on TOGETHER since 2026-10 (PR-4, the flip) — are the on-by-default exceptions); each path is guarded by an analytical test.

**Horizontal grids** — `[ocean.grid] grid_config`: `cartesian`
(default, bit-identity), `spherical` lon-lat sector, `supergrid`
(MOM6 mosaic reader), and `tripolar` — Murray (1996) bipolar Arctic
cap above `phi_join` + ordinary lon-lat below, closed by a north fold
(`north="tripolar_fold"`, requires periodic west/east) that runs
bit-identical to one rank on every split: only the north rank row folds
(`bc%north_fold` is rank-local), locally when it holds the whole fold row
(`px = 1`, the auto-factor default) and through the owner-routed
distributed fold exchange (`rdb_ocean_fold_plan` + `rdb_ocean_fold_exchange`)
when the row is split east-west (`px > 1`, explicit).
Kernels consume full 2D metric arrays only (`ocean_metrics_t` slot);
the fold (`rdb_ocean_fold` kernels, dispatched on px by
`rdb_ocean_fold_apply`) reverses-i and sign-flips vector normals, projecting the
duplicated-DOF fold-line row antisymmetric -- storage row `ng+nj+1`, because
roundabout's `v` sits on the SOUTH face of its cell and corners at the SW
(MOM6's north-face rule is one row off here; see `rdb_ocean_fold` header).

**Vertical coords** — all ten `VCOORD_*` families dispatch through the
same ALE remap path; see the next subsection.

**Working envelope** (matches `validation_examples/ocean/double_gyre/double_gyre_mom6.toml`).
Ocean knobs live in per-concern tables — `[ocean.<group>]`
(coriolis, thermo, bt, pgf, bdrag, hvisc, vmix, continuity, topo, ic,
diag) with the `ocean_` prefix dropped from each key (a group `ocean_<x>` is
the table `[ocean.<x>]`, any other group `<x>` the table `[<x>]`):

```toml
[ocean.hvisc]
nu_h = 10000.0
smag_ah = true
[ocean.bdrag]
form = "linear"
r = 2.5e-5
hbbl = 10.0
bg_vel = 0.1
[ocean.coriolis]
form = "sadourny"
[ocean.pgf]
form = "gprime"  # 2-layer reduced gravity
[vcoord]
vcoord_type = "sigma"
[time]
dt_fixed = 1200.0
```

580-day spinup stable; ~16 s wallclock for 30 days on a single V100.

**Deferred** — Hollingsworth-Källén Coriolis correction (PV form is
production, HK as a guard option),
non-hydrostatic on the C-grid, per-layer Orlanski
phase-speed radiation + file-backed boundary-data backends (Flather +
zero-gradient anomaly and the constant backend ship today), MPI
per-feature multi-rank support for the
single-rank closures (wet/dry with a tripolar fold, a clamped/chapman/sponge/nested/inflow/discharge
edge, or Orlanski/full-Flather/nudging/reservoirs on an open edge, and the cavity's file draft, fold, bulk and open-edge combinations), restarts across a rank-count change,
the barotropic march-in on the configurations `bt_halo_auto_exclusion` lists (it is the
AUTO default on several ranks everywhere else, bit-identical, on packed
one-message-per-neighbour exchanges at a cadence of `nghost + bt_halo - 2` substeps;
sea ice and wave drag are inside the proven set) — the C-grid MPI halo itself ships,
bit-identical to one rank.

### Vertical Coordinates

Dispatched via `vcoord_type` (input) → `parse_vcoord_type` → `VCOORD_*` enum.
**Ten** families ship; the enum is defined in `src/core/rdb_constants.F90` (the
authority) and the target-grid build lives in
`src/core/ocean/vcoord/rdb_ocean_vcoord.F90`. Eight are `select case` branches
of `ocean_vcoord_compute_target_h`; the two density-space coords need per-layer
T/S + the EOS and so come in through the sibling
`compute_target_h_rho` wrapper, dispatched from the same ALE remap driver
(`src/ALE/rdb_ocean_remap.F90`). The `compute_target_h` `case default` is
`error stop` — fail-loud, no silent fallback.

**The placement gate is `tests/test_ocean_vcoord_interface_depths.F90`** — it asserts the absolute geopotential DEPTH of every target interface, not just that thicknesses are positive and sum to the column (those pass even with the stack in the wrong half). Its third geometry is a **displaced column top** (a rigid lid / ice base): sigma-like families divide the live column proportionally and are correct; `Z_FIXED` and `ZSTAR_FULL` hang their stacks from the column top and are wrong by up to 500 m, pinned as `documents_*` cases the rigid-top slice must flip. Per-family table: `docs/CAPABILITIES_AND_LIMITATIONS.md`.

- `VCOORD_LAGRANGIAN` (-1) — pure Lagrangian / isopycnal; `target_h` is the live `h_layer` and the remap is a no-op (early return, no kernel launch). Parsed from `lagrangian` / `isopycnal`.
- `VCOORD_EULERIAN_Z` (0) — `H · dsig(k)`, η ignored. The ocean path's "leave the IC layers alone" default.
- `VCOORD_SIGMA` (1) — terrain-following, `(H + η) · dsig(k)`.
- `VCOORD_ZSIGMA` (2) — smoothstep blend sigma→fixed z-levels. **Refused at configure**: the deep branch reads `z_ref_global` as absolute depths in METRES, but its only writer is the dimensionless `z_ref_global(k) = k/nz` init, so every z-level interval is `1/nz` m and the whole column collapses into the bed layer — with `Σ target_h = H + η` still exact, which is why no conservation test caught it. Returns when the table is filled in metres (it is the natural seat for a sigma-near-the-top / z-below hybrid).
- `VCOORD_ZSTAR` (4) — **MOM6 z\*** (`REGRIDDING_COORDINATE_MODE = "Z*"`, MOM6 `build_zstar_column`; `ocean_vcoord_zstar_target`): the `z_fixed` nominal profile (`z_fixed_h_ref = max_depth`, uniform or `[vcoord] z_fixed_profile = "list"|"tanh"` — the same `z_fixed_zi` table, not a parallel one) DILATED per column by the free-surface stretching, over `z_fixed`'s partial bed cell and `zstar_h_min` bed fillers. Every layer's liveness is decided at `η = 0` (the `z_fixed` bed rule) and the live interfaces sit at `s·Z_k` below the free surface, `s = (H+η−n_f·h_min)/(H−n_f·h_min)` — MOM6's `(H+η)/H` with the filler stack kept out of the dilation — so the live/filler pattern is EXACTLY static for `η` of either sign (dilation keeps ratios; MOM6 coord_zlike.F90:109-143) and the `η = 0` target IS `z_fixed`'s bit for bit. Hence `zfixed_closed_faces` applies unchanged (static mask from the `η = 0` target, every consumer reused, `h_layer` seeded on the target under the knob or `[ocean.zinit]`; gate `test_ocean_zstar_closed_faces`). A partial bed cell scales with `s`, so it stays above `H_VANISHED` for any `η` that does not all but dry the column. Refused under an ice-shelf cavity (no rigid-top branch) and with wet/dry; `zstar_h_min` carries the INERT contract. **Until 2026-10 `"zstar"` was literally the `VCOORD_SIGMA` branch** (`case (VCOORD_SIGMA, VCOORD_ZSTAR)`), so every input that selects it changed answers with this coordinate (accepted as a bug fix). Aliases `zstar_lite`/`z-star` still parse to it.
- `VCOORD_ZSTAR_FULL` (5) — per-column `z_ref(0:nz)` from local bathymetry; surface layer anchored at `zstar_h_surf_target` regardless of H. Bed-side layers can vanish (`zstar_h_min`, which must stay ≤ `H_VANISHED` on this family and on `Z_FIXED` — a larger value fails loud at configure, because a filler above the marker is dynamically live while the coordinate still treats it as throwaway). Operators that divide by `h_layer` gate on `H_VANISHED = 1.5e-4 m`. The fine zone is `nz/3` layers of `zstar_h_surf_target` (`zstar_n_surf`/`zstar_stretching` are dead on the ocean path), the rest is terrain-following; a column shallower than the fine zone ends in a partial cell over fillers — the `z_fixed` staircase — so `[vcoord] zfixed_closed_faces` (name historical) is accepted here too: static mask from the `η = 0` target, every consumer reused, `h_layer` seeded on the target. It closes the filler faces only; the coarse zone's open faces keep the sigma PGF error. **Slated for retirement** in favour of `zstar` (MOM6 z\*) once that is proven on the 1-degree Southern Ocean and the global case — its coarse zone is terrain-following (50× `z_fixed`'s energy on the 1-degree SO, sigma PGF error at rx0 0.99), and its `η < 0` branch clips from the bed instead of dilating. **Caveat:** intertidal domains still leak 1-2% salt/cycle from wet/dry destruction. Recommend sigma for those.
- `VCOORD_ZSTAR_SIGMA` (6) — sigma in shallow water, z*-lite in deep. Conserves by construction. Consumes `z_ref_global` FRACTIONALLY (rescaled by `z_ref_global(nz)`), so it is immune to the units defect above — but with the uniform default table its deep branch is numerically indistinguishable from `VCOORD_SIGMA`, so the shipped inputs that select it are running sigma.
- `VCOORD_Z_FIXED` (7) — fixed-z interfaces from `z_fixed_h_ref` (uniform `max_depth/nz`, the default) or a STRETCHED nominal profile (`[vcoord] z_fixed_profile = "list"` with `z_fixed_dz`, surface first, or `"tanh"` from `z_fixed_dz_top`; `rdb_vcoord :: z_fixed_nominal_dz` → `vcoord%z_fixed_zi`/`z_fixed_dz`, read by the target builder and hence the closed-face mask, `k_top`, the partial top/bed cells and the on-target IC seed (cavity, or `[ocean.zinit]`) — gate `test_ocean_zfixed_stretched`), bed-side layers vanishing to `zstar_h_min` (which must stay ≤ `H_VANISHED` on this family — see `ZSTAR_FULL`) in shallow water (MOM6 `COORD_CONFIG="gprime"` layering as a per-step ALE target). Falls back to uniform sigma when the knob is unset. Parsed from `z_fixed` / `z_levels` / `gprime`. **The only z-like family legal under an ice-shelf cavity**: it reads `vcoord%z_top` (= `metrics%z_draft`, else 0), keeps its nominal interface depths geopotential, vanishes the layers that outcrop into the ice to the same inert filler and cuts the first live layer at the ice base into a partial top cell (Yung et al. 2026 Fig. 1b). `z_top = 0` ⇒ bit-identical. Under a cavity the top-side consumers read `multilayer_state_t%k_top` (the first LIVE layer counting down, `min`-rule face twins, filled once at configure from the same `η = 0` target the closed-face mask uses, `≡ nz` off a rigid top ⇒ bit-identical): melt heat/salt/mass, top drag (hence `stress_shelf` and the under-ice `u_*`), the implicit stress/drag folds and the momentum surface row, `mld_density`. The bed side has the mirror index on EVERY `z_fixed` run (not only under a cavity — every column shallower than the nominal stack has bed fillers): `multilayer_state_t%k_bot` (first LIVE layer counting UP, `max`-rule face twins `k_bot_u/v`, same `η = 0` target, built by `configure_ocean_k_bot`, face-halo-exchanged, static / not restart state, `≡ 1` elsewhere ⇒ bit-identical), read by bottom drag (bed-only, HBBL band, implicit-fold rate), the vdiff bed row (identity rows below it), geothermal, the tidal-mixing bed anchor, MEKE's bed speed and the bed-reaching shortwave; gate `test_ocean_zfixed_k_bot`. `implicit_drag` + `hbbl > 0` stays refused (the fold is one 2-D rate; a band needs a per-layer one). `[vcoord] zfixed_closed_faces = false` (the default) is REFUSED at configure over a stepped bed (any wet face whose two columns' bed lies in different nominal layers — the open-staircase PGF blows up in a few steps); flat / step-free beds stay accepted. Melt and top drag are accepted; `kappa_h /= 0` is accepted iff `[vcoord] zfixed_closed_faces`; KPP / EPBL / ideal age / GM / Redi / kappa-shear / tidal mixing / `regrid_time_scale` still fail loud; see `docs/CAPABILITIES_AND_LIMITATIONS.md`.
- `VCOORD_RHO` (8) — isopycnal: interfaces placed on prescribed potential-density surfaces `rho_target(0:nz)` (`rho_target_profile`: the `rho_target_light`→`dense` linspace, or `"list"` = `rho_target_list`) by inverting a PPM reconstruction of the column density. Validation-grade alone (weakly-stratified columns collapse). A column thinner than `nz·max(zstar_h_min, 2·H_VANISHED)` (land, dry) is not regridded (both density families).
- `VCOORD_HYCOM` (9) — hybrid z*/isopycnal (Bleck 2002, MOM6 `coord_hycom`): the same density inversion plus a bottom-up density monotonize before it and a z* nominal-floor sweep after it. Fixed-resolution near-surface z* band with an isopycnal interior — the production GVC coordinate. The floor is the z* coordinate resolution **in metres**, `z(k) ≥ Σ dz·(H+η)/H` clamped to the bed, read from the SAME `[vcoord] z_fixed_profile` table `z_fixed` uses (`"uniform"` = `max_depth/nz` m; `"list"`/`"tanh"` = `z_fixed_dz` / the tanh ramp) — MOM6 HYCOM1's `coordinateResolution`. It was `Σ dsig·(H+η)` with `dsig ≡ 1/nz` until 2026-10-02: a column fraction, i.e. a SIGMA floor (95 % of the 1° Southern Ocean's interfaces). Reuses `rho_target` / `rho_ref_pressure`; non-uniform targets via `rho_target_profile = "list"` + `rho_target_list` (both families).

(3 is unused — the enum has a gap, not a missing family.)

### Boundary Conditions

See the "Boundaries" bullet of the Ocean dyn-core section — `[ocean.bc]` selects WALL / OPEN (Flather) / TIDAL / CLAMPED / CHAPMAN / SPONGE / PERIODIC per edge, with Orlanski radiation and asymmetric nudging; the types live in `rdb_ocean_boundary_types` and the kernels in `src/core/ocean/boundary/`. Interior land masking (static free-slip walls via metric-zeroing) and dynamic wet/dry (`[ocean.wetdry]`) are separate.

### MPI

`rdb_decomp` splits the domain into rectangular subdomains. Halos via `mpi_f08` Isend/Irecv on `compute_comm`. Two-phase comm_env init: `comm_env_init()` → read config → `comm_env_setup_roles(.false.)` (there is no dedicated I/O-server rank any more — that was a coastal-path feature). Each GPU rank binds via `acc_set_device_num(gpu_rank = mod(node_rank, n_devices))`.

**Multi-GPU one node: pin `CUDA_VISIBLE_DEVICES` per rank BEFORE `MPI_Init`.** In an MPI + GPU build (`RDB_CUDA_AWARE_MPI=ON`, the default), UCX/hpcx creates a CUDA primary context at `MPI_Init` — which runs *before* `acc_set_device_num` — so with all GPUs visible every rank also lands a context on device 0 (`{0},{0,1},{0,2},{0,3}` in `nvidia-smi`, binding diagnostic still looks correct). Fix: each rank must see only its own GPU. The launcher (or the script, before the first CUDA call) sets `CUDA_VISIBLE_DEVICES` from the local-rank env var (`OMPI_COMM_WORLD_LOCAL_RANK`, …); the `mod(node_rank, n_devices)` clamp then binds the single visible device 0. With pinning, plain `mpirun -np N ./rdb …` works — no `bash -c` wrapper. `RDB_CUDA_AWARE_MPI` only DECLARES that the MPI library is CUDA-aware: a GPU build always hands device buffers to MPI (`host_data use_device` in the halo and fold exchange), and a multi-rank GPU run without the declaration is refused at startup. Nothing checks at run time that the library really is CUDA-aware, so use one that is. On a single GPU the multi-rank tests share one device (each rank is a separate CUDA context that time-slices it): the 2-rank bit-identity test takes hours and the 4-rank one runs out of memory on a 32 GB card. Run multi-rank GPU tests with one GPU per rank (rank r on GPU r) and never start an unpinned multi-rank job next to other GPU jobs.

Halo coverage: `rdb_ocean_halo` + `ocean_halo_exchange_ml_state`. Tracer halo uses the outer-shim + flat-impl pattern. Sea ice rides the ocean's decomposition and `nghost`: `ocean_halo_exchange_ice_state` (category state, end of every thermo block + cold start), `ui`/`vi` face exchanges every EVP subcycle and once after the loop, the transport's CAS masses + riding tracers at the top of every advective substep (`ocean_halo_exchange_ice_transport`, with rank-uniform early-exit / abort flags), and the blended `tau` through `ocean_seam_refresh_surface_stress`; the EVP stresses are recomputed redundantly in the halo, never exchanged (see `rdb_ice_evp` D6).

Tripolar fold under MPI: every seam site runs exchange → periodic wrap → fold, and the fold is applied only by the north rank row (`bc%north_fold` = tag `.and.` `has_north`, re-derived in `ocean_bc_state_set_edges`). With `px = 1` that rank holds the whole fold row and the local fold kernels are exact. With `px > 1` the mirror point `(ni+1-i, nj+1-d)` lives on another rank, so the `rdb_ocean_fold_apply` dispatchers (and the barotropic fast loop, at two points per substep) route the fold through `rdb_ocean_fold_exchange`: OWNER-routed (each value comes from the rank that owns the mirror point, never a halo copy, so no x exchange has to precede it), sign applied on receipt, fold-line projection a copy of the east half, collective over the north rank row. Init-time folds of static geometry and of the cold-start prognostics run after the halo init on that path (the plan is built there); a warm restart never re-folds checkpointed ghosts. Refused: tiles shorter than `nghost+1` rows or (under `px > 1`) narrower than `nghost+1` columns.

**A decomposed run IS the serial run — bitwise.** `tests/mpi/test_ocean_decomp_bitid_mpi` (ctest at 1/2/4 ranks) compares every restart-registry field, owned cells, bitwise, on every `px x py` factorisation (2x1, 1x2, 4x1, 2x2, 1x4) of every case in its `CASES` list, each under both split schemes unless it pins one (walls + island, periodic z* + porous, periodic + north sponge, tidal/Flather OBC, spherical, Orlanski/clamped/sponge OBC, the closure set, the windowed file readers, a tripolar cap whose x splits run the distributed fold, sea ice under that fold with and without EVP dynamics, and sea ice: thermo + ITD + EVP + the stress blend, without and with the category transport, the CICE-port ice (`cice_ice*`: thermodynamics + ITD, C-grid EVP with the category strength, remap / upwind transport, ridging, the ocean hand-off, the bulk forcing, an ice-free tile, a land block on the seams, every split also with its checkpoint/resume leg, plus a negative control per added exchange and a one-rank fault injection that must stop every rank with the same verdict -- the tripolar cap `cice_ice_fold` / `_fold_edge` / `_bulk_fold` (remap advection; `px = 1` and `px > 1`, negative controls for the stress-pair sign, its fold exchange and the fold-row flux pairing) is bitwise too; the upwind advection across the fold stays refused), the CICE-port ice with the named-term ledger on (`cice_ice*_led`: every ledger number bitwise the serial one), dynamic wet/dry (an emergent shoal on closed walls, its periodic twin, one reading file bathymetry, and two tidal flats with a TIDAL east edge / a TIDAL south + Flather OPEN east edge whose fronts reach the open edges and the seam-edge corner; all five also checkpointed and resumed), the windowed tracer drain at `dt_tracer_advect_ratio > 1` (ppm, ppm_h3, WENO5/7/9, and across the tripolar fold), the balanced-vortex IC, the atmosphere-driven bulk forcing (basin, with sea ice, under the tripolar fold, with real fresh-water mass incl. the deferred OM3 interval order), and the OM3-parity closure cases — each sea-ice case also checkpointed mid-run to per-rank files and resumed, bitwise against the straight decomposed run, ghosts included). Any mismatch is a bug. The recurring bug class it finds: a pass that writes a tile's PHYSICAL span only (an OBC fill, a sponge, a wall re-close) or keys a closure on the global edge TAG without `has_*` — at an MPI seam the neighbour's ghost copy goes stale or the seam is treated as a wall. Gate new edge/ghost writers on `has_*`, and refresh seam ghosts (collective, gated on rank-uniform tags) after any physical-span-only writer that something reads before the next exchange. (Example: the bulk-forcing / data-override / cavity components are written on physical cells only while KPP/EPBL read the assembled `Q_heat`/`Q_salt`/`sw_net` in the ghost columns; the engine exchanges those after the assembler, gated on `use_components` only (no per-filler flag), also after a warm-restart read; gates `bulk_flux_bl*` and `test_ocean_surface_flux_seam`.) `[mpi] px/py` unset on N ranks is auto-factored (north-south under a tripolar fold). The supergrid, bathymetry and z-level IC readers are windowed per rank (start/count). The console uses the EFP reproducing sums by default (`[ocean.diag] reproducing_sums`), so it prints the same digits on any rank count. The barotropic march-in (`[ocean.bt] bt_halo > 0`) is ON BY DEFAULT on more than one rank (AUTO: 8 / 4 / 2 by `n_inner` and tile size) wherever a `bth*` case proves it, and AUTO resolves to 0 on one rank and on every configuration `bt_halo_auto_exclusion` lists (sponge / clamped edges, Orlanski, nudging, cavity, wet/dry, Chapman, ...); every unset-`bt_halo` case of `test_ocean_decomp_bitid_mpi` is a gate for it; on every configuration TESTED it IS bitwise equal to the one-rank `bt_halo = 0` run — walls, periodic, Flather (legacy and full) and tidal edges, land (also meeting an open edge), lon-lat and supergrid metrics, porous barriers, z-level closed faces, body tide (psurf shares its `eta_forcing` path; its uniform-load case only exercises the path), and the tripolar north fold (`bth_trip_*` / `bthx_tripsea_*` / `bthx_trip_*`: `px = 1` through the local fold kernels, `px > 1` through the owner-routed fold on a SECOND plan built for `nghost + bt_halo`; the wide band is folded EVERY substep — the fold-line row is projected from its mirror each substep, so a band that only evolved locally between exchanges would not be bitwise — at the same two points per substep as `bt_halo = 0`, so the fold keeps its exchanges while the seams do not) (`bth_*` / `bthx_*` cases, W = 2, 4, 8, `bebt` 0 and 0.1, at 1, 2 and 4 ranks — at one rank `bt_halo = W` against `bt_halo = 0` — plus NaN-poisoned ghost-layer and physical-edge-ring legs). Its static fields (metrics, `f_corner`) are the model's own arrays, copied at setup (beyond the fold the outer `bt_halo` rows are clamped copies that are never read — NaN-poisoned in the ring legs — while the first `nghost` rows are the model's own already-folded ghost rows and ARE read, e.g. `H_ref` one row north of the fold line, exactly as at `bt_halo = 0`; every dynamic row there is refolded each substep); the in-loop exchange is packed (one message per neighbour per direction pass) at a cadence of `nghost + bt_halo - 2` substeps, and the fold edge consumes none of that reach; the fold also composes with a body tide, porous barriers and closed faces (`bthx_trip_*`); refused: wet/dry, `use_cont_type`, `upstream_h_face`, Chapman edges, the cavity, `inhalo_march`, `dtbt_reset_period >= 0`, and across the fold a tile no taller than `nghost + bt_halo` rows (or, with `px > 1`, no wider).

**Single-rank features fail loud at configure on >1 rank** (in `engine_setup`, keyed on the actual rank count): the CICE-port ice's upwind advection across the tripolar fold (refused in `validate_config`; the named-term ledger runs on several ranks: its numbers are global EFP values, one collective per step), wet/dry together with the tripolar fold, with a clamped/chapman/sponge/nested/inflow/discharge edge or with Orlanski/full-Flather/nudging/tracer reservoirs on an open or tidal edge, the ice-shelf cavity's unproven combinations (`draft_config='file'`, a tripolar fold, bulk forcing, or an edge other than wall/periodic), a tripolar tile shorter than `nghost+1` rows (or, with `px > 1`, narrower than `nghost+1` columns), in-memory (staged) geometry injection, `nghost < 3`, an explicit `bt_halo` wider than the smallest tile. Restarts resume on the same decomposition only. Full list + the known non-bit-identical paths: `docs/CAPABILITIES_AND_LIMITATIONS.md`, *MPI (domain decomposition)*.

### I/O

Per-rank diag + restart files (`<prefix>_rank_NNNNNN.nc`) — no gather. Optional deflate (3-5x). Offline merge via `tools/merge_output.py`. Diagnostics run off the registry + cadence dispatch (device-side fill, H←D on the cadence fire) with per-diag output-vcoord remap.

## Gotchas

- **Vertical indexing**: see "Vertical Layer Convention" above. Surface = `nz`, bed = `1`. Don't flip.
- **Thin-layer constants of record (ocean path)**: `H_VANISHED` (1.5e-4, dynamic-vanish — skip/merge, don't clamp) and `H_DIV_EPS` (1e-20, pure 1/0 armour) live in `rdb_constants` with documented roles. New kernels pick the right one (D4 taxonomy in the docstrings); the massless-merge helper is `rdb_massless`; the live-layer predicate is `rdb_vl_is_live` (strict `>`, never hand-rolled).
- **Tracers are stored as CONCENTRATION `c`, not content.** `tracer_t%c` / `%c0` hold `c` (T in degC, S in psu, ...); the conserved content is `h_layer·c` and is only ever formed where a budget or console total needs it (`compute_total_tracer` = Σ h·c·area). The transport update is `c += dt·(c·div_m − div_f)/h⁺`, with `h⁺` recomputed from the same fluxes, so a uniform `c` stays uniform to round-off *by construction* — there is no vanished-layer invariant, enforcement sweep or tripwire any more (the old content-form I1′ and `check_vanished_content` are gone). A layer at or below `H_VANISHED` carries no content and simply keeps its last `c`; operators gate on the thickness and leave it alone. Deposits of a content source into a layer go through `rdb_conc_add_source` (`src/shared_module_utilities/rdb_tracer_conc.inc`); where an operator needs a *reading* on an empty layer (PGF, BBL, Redi, diagnostics) `rdb_vl_column_conc` substitutes the donor live layer's `c` (`src/shared_module_utilities/rdb_vanished_layer.inc`). Never write `c = x/h` or `c = x*h` on the stored array: you are in the wrong convention.
- **Tests with NetCDF/HDF5**: run with `OMP_NUM_THREADS=1` (via CTest `ENVIRONMENT`) — non-thread-safe HDF5 + `-stdpar=multicore` crashes otherwise.
- **Writing GPU tests (even with no GPU on the dev box)**: the GPU build is `-gpu=...,mem:separate` (**no** managed/unified memory), so a `do concurrent` / `!$acc` kernel gets **NO** implicit host↔device copies — *every* array a kernel touches must be device-present, or it silently reads/writes stale host memory (symptoms: budget/accumulator stays `0`, or division by an unmapped scratch array yields `NaN`, with no crash). A test that only ever runs on the multicore/host build will pass while being GPU-broken. Rules of thumb: **(1)** before calling any kernel, map every state object AND its scratch companion — e.g. mapping `ms` but forgetting `ct` (`call ct%enter_data()`) leaves `continuity`'s `h_face` buffers off-device → NaN. **(2)** Arrays mapped `create` by `enter_data` (fluxes the production step recomputes on-device, e.g. `mass_flux_*_layer`) do **not** carry host values you set before the map — push them with `!$acc update device(...)` after `enter_data`. The ONE exception is `scratch_3d_buffer_t`: its `enter_data` attaches with `copyin` of the HOST payload (zero from `init`, or what a warm-restart read restored), so a buffer whose producer is SKIPPED for a step reads as the zero `init` promised on both toolchains (gated by `rdb_test_scratch_3d_device`; without it MOM6's `diffu(u[n-1])` reuse in the `pred_corr` predictor read the allocator's leftovers at step 1) and a checkpointed buffer (`hvisc_du_visc`/`dv_visc`) keeps its restored value (an earlier device zero-fill wiped it — `restart_bit_exact_viscous`). **(3)** Host-set inputs read back after a kernel need `!$acc update self(...)`; local scratch passed straight to a `*_one_impl` needs its own `!$acc enter data copyin/create ... exit data`. **(4)** SETUP-TIME host editors must run BEFORE the map, not after: `metrics_apply_land_mask` is plain host loops with no `!$acc update` of its own (by design — the host edit is what the copyin captures), so masking a metrics slot that `make_cartesian_metrics` has already mapped leaves the DEVICE all-wet. The island then does not exist on the GPU while every host-side assertion, reading the masked host copy, still agrees with itself — pass the mask through `make_cartesian_metrics(metrics, grid, wet_mask=...)` and the order is unskippable. **(5)** An `ieee_get_flag` assertion only sees what THIS thread's FPU did: a kernel on the device raises no host flag, so such a gate is vacuous on the offload build and must be skipped there (`KERNEL_IN_HOST_FPENV` in `tests/test_continuity_multilayer.F90`), never left to "pass". All these directives are inert no-ops on host/multicore builds, so add them unconditionally. Canonical template: `test_open_boundary_out_closes` in `tests/test_ocean_conservation_salt_heat.F90` (its comment block documents the `mem:separate` contract). **Verify on the actual GPU build** (`source gadi_nvhpc.sh` on Gadi) — a green multicore run proves nothing about device data motion.
- **Never `!$acc update self` / `copyin` a WHOLE derived type with allocatable components**: the aggregate D→H copy overwrites the host component descriptors with DEVICE addresses, so the next host read of a component (`obj%arr(...)`) segfaults. Always update/map the COMPONENT arrays (`!$acc update self(obj%arr_x, obj%arr_y)`), never the aggregate `obj`. (Bit us in `test_ocean_ice_evp` — the host `check` read `stress%tau_x` right after `!$acc update self(stress)`.)
- **Persistent kernel workspaces**: never local-allocate scratch in per-step kernels on `-stdpar=gpu` (stalls device on entry/exit). Use module-level allocatables, lazy-allocate via `*_workspace_ensure`, release via `*_cleanup` in the exit-data path. Warp-blocked per-column scratch is not per-module: it is a region of the shared `rdb_column_pool` (`column_pool_ensure` before every launch, pass `col_pool`; `RDB_DEBUG_POISON_COLUMN_POOL=1` NaN-fills it before each launch to prove no kernel reads what it did not write). Keep in-loop names short — but NOT with `associate` over derived-type components (see the ifx gotcha below); spell the component out or pass it as an explicit-shape `_impl` dummy.
- **Outer-shim + flat-impl call sites** (for the array-of-derived-types device indirection rule — see memory): the tracer-registry loops (`ocean_halo_exchange_ml_state`, the per-tracer remap/vdiff/hdiff drivers). Top-level allocatables reach the device directly; only the registry indirection needs the shim.
- **Sharing a helper BODY across kernel modules — use an include, not a hand-duplicated `*_impl` copy.** When several modules must agree on a small `pure` (+ `!$acc routine seq`) leaf helper that is called from inside a `do concurrent`, put the body in `src/shared_module_utilities/<concern>.inc` and `#include` it in each consumer's `contains`. Every module gets a module-LOCAL `private` copy the compiler inlines readily, and the tree has ONE source text to edit. See that directory's README for the admission test (rule-not-routine, small + leaf, called inside a kernel, one concern per file) and the naming rules. **Measured** (nvfortran 26.5, `-O2 -stdpar=gpu -gpu=cc70,mem:separate`, V100): a per-cell accessor written as a raw inline expression, as an included module-local helper, and as a **cross-module** `!$acc routine seq` helper produces device PTX with **zero `call` instructions in all three** — so on this compiler version the cross-module form inlines too, and the include's value is the single source of truth, not a speed-up. **That does not extend to a larger helper**: `rdb_efp::efp_decompose_impl` (~60 lines, `!$acc routine seq`) is called OUT OF LINE from kernels in other modules (nvfortran 26.9: one PTX `call` per use in the console reduction kernels, zero when the same body sat in the calling module). Size matters; check the PTX before trusting cross-module inlining. The ~20k-instruction remap column core (`remap_column_l`) is the same case — a real call per column (~90 callee saves) and a runtime lane stride, +19 % instructions — so `rdb_ocean_remap` includes it (`rdb_remap_column_core.inc`), one of the README's two deliberate exceptions to its small-helper rule; the other is `rdb_eos_specvol_derivs.inc`, which the kappa-shear column solve includes for the same reason (the out-of-line `rdb_eos` call and the `rdb_teos10_convert` call under it stayed device calls with stack frames). This REPLACES the older advice to hand-duplicate helper bodies as `*_impl` copies; existing duplicated copies are historical, not a pattern to extend. (Note: passing an array *element* to any helper makes nvfortran report the enclosing array as a whole-array `implicit copy` rather than a sliced `copyin` — free under `mem:separate` when the array is already device-resident, not free otherwise.) **This covers small leaf helpers only — moving a real kernel block into a submodule is NOT free**: measured 2026-10-11, `rdb_continuity`'s tracer-drain block (12 procedures, ~1230 lines) lifted into its own submodule cost +36% in `ocean_tracer_drain` and +6.2% total wall time (double-gyre bench, V100; bit-identical). Rule: kernel code stays in its module file; submodules are for host-only code (e.g. `src/core/config/`).
- **Hoist neighbour-column builds out of per-layer loops**: any kernel shaped `for cell { for k { for nbr { build_column(nbr); query_at_z(k); }}}` should build the neighbour column once per cell, then query per-k. Done for Jacobian BPG kernels (2-2.4× per kernel).
- **Formula bathymetry setters must fill ghost rows**: `set_bathymetry_*` (spoon/seamount/…) that leave `h_layer=0` at ghost rows make EOS fall back to ρ=ρ₀ → a spurious density jump at wall-adjacent faces → ~12-hr e-fold blowup. The file-loader path fills ghosts; formula paths must too.
- **Formula-bathymetry length scales are in GRID units**: `set_bathymetry_{spoon,seamount}` work in grid coordinates — metres on Cartesian, **degrees** on spherical/curvilinear. The metres `[ocean.topo] slope_scale` knob is converted at the dispatch via `topo_length_to_grid_units`; without it a metres scale against a degrees position makes `exp(−r²/L²)≈1` everywhere and the basin collapses to a flat `peak_depth` (the spherical-seamount bug).
- **`if/else` clamps LAUNDER NaN under `-fast` (host AND device)**: nvfortran's
  relaxed-FP default (+`-fast`, no `-Kieee`) lowers `if (u > hi) u = hi; else if
  (u < lo) u = lo` to a NaN-blind min/max select — a NaN input comes OUT as
  `lo`/`hi` (reproducer: `tmp_local_artifacts/nan_clamp_repro.f90`; `-Kieee`
  preserves NaN but costs ~10-20%). Consequence: a clamp can silently convert
  corruption into plausible extreme values (bit us as ±maxvel phantom
  velocities — LOGBOOK Phase 10.17). Any clamp that can ever see non-finite
  data must be `ieee_is_finite`-guarded (see `apply_maxvel_clamp` /
  the truncation NaN-catch for the pattern); comparisons with NaN are FALSE, so
  `if (abs(u) > thresh)` guards also silently skip NaN — pair them with the
  catch, never rely on them to bound corrupted data.
- **EFP/fixed-point reductions must propagate non-finite input** — same hazard
  class as the NaN-blind clamp above, in the reduction layer instead of a
  clamp. The device-callable EFP decompose (`rdb_efp::
  efp_decompose_impl`) originally had NO NaN handling at all: a NaN summand
  hit `int(NaN, int64)` (compiler-undefined) and the fixed-point bins it fed
  reconstructed as a silent, plausible-looking finite number — observed as
  the console printing `En 0.000E+00` / `Salt 0.000` / `Temp 0.000` on an
  already-diverged (`Mass NaN`) run instead of aborting, which let twelve
  tier-1 stability-matrix cells slip past their `completed;finite` XFAIL pin
  once `reproducing_sums=true` became the default (a0755ada1). Fixed by
  giving `efp_t` (`rdb_efp`) a `poison` counter: `efp_decompose`/
  `efp_decompose_impl` set it (via `ieee_is_finite`, never a bare `>=`/`<`
  comparison) for a NaN, `+-Inf`, or bin-1-overflowing summand,
  `efp_plus`/`efp_minus` add it forward, `efp_to_real` returns
  `ieee_value(x, ieee_quiet_nan)` whenever it is nonzero, and
  `efp_to_transport`/`efp_from_transport` carry it through the SAME
  `MPI_SUM` collective as the bins (`EFP_TRANSPORT_WIDTH`) so one poisoned
  rank makes every rank read NaN identically. The plain-FP path
  (`reproducing_sums=false`) already propagated NaN correctly through
  ordinary IEEE `+`/`MPI_SUM` — nothing to fix there. Tests:
  `tests/test_efp.F90` (`test_efp_poison_propagates_nan`/`_inf`,
  `test_efp_poison_cross_rank_transport`, `test_efp_finite_path_bit_identical`),
  `tests/test_ocean_console_stats_efp.F90`
  (`test_efp_console_kernel_nan_propagates`), `tests/mpi/test_efp_mpi.F90`.
- **Assumed-shape dummies in `do concurrent` kernels**: NVHPC walks the descriptor with per-launch memcpys; use explicit-shape args (`arr(nx,ny,nz)`); cadence-bounded code may waive with `! assumed-shape-ok: <reason>`; enforced diff-aware by pre-commit (`dc-assumed-shape`).
- **A host-gated call that hands a state array to an EXTERNAL subroutine still costs, even when never taken**: passing e.g. `ms%mass_flux_x_layer` as an `intent(inout)` actual makes nvfortran treat the array as escaping and pessimises *every* `do concurrent` in the calling routine. Measured at **+4.8%** total solver time (600×600×50 ocean, all of it in `ocean_continuity`, 8.97 → 10.58 s) for a `call porous_narrow_3d(...)` sitting behind `if (metrics%use_porous)` with the knob OFF. Fix: write the guarded pass INLINE as a `do concurrent` in the same routine. A same-module helper does **not** help — it is the call, not the module boundary. (Not the extra dummy arguments either: removing them recovered nothing.) Suspect this whenever an "inert, host-gated" addition shows up in a profile.
- **Never wrap a `do concurrent` kernel in `associate` over a derived-type component**: under `-qopenmp` (how ifx maps `do concurrent` onto threads) ifx 2025.0/2026.0 evaluates an ASSOCIATE name whose selector is an allocatable component of a DT dummy as **zero** inside the loop body — silently, when the body also has a branch chain calling an inlinable `pure` module function. It killed the whole Coriolis term in `coriolis_adv_compute_tendencies_sadourny` (`f_corner` read as 0 ⇒ dead `dv/dt`, then NaN in the long runs) while gfortran and nvfortran were correct. NVHPC has the sibling failure with `!$omp target` inside `associate` over mapped workspaces. Spell the components out. Reproducer + writeup on the project wiki.
- **Never assign a scalar to a whole deferred-length `character` ARRAY**: `character(len=:), allocatable :: lines(:)` then `lines = ""` RE-ALLOCATES `lines` with `len=0` (F2018 10.2.1.3p3 — the length type parameter of the variable and of the expression differ). ifx implements this correctly; gfortran and nvfortran do not, which is how a line splitter (since removed with the namelist reader) shipped for months silently discarding every in-memory input on ifx (so a run built from an in-memory string ran pure defaults with no error). Blank-fill through a SECTION — `lines(:) = ""` — which is not an allocatable variable and so pads in place everywhere.
- **FMA contraction breaks decomposition bit-identity on CPU builds**: the vectoriser contracts a loop's vector body and its scalar remainder/peel differently, so a cell's rounding depends on its position in the TILE, hence on the tile width (open-edge ghosts and owned cells alike; which loops are exposed varies with the compiler version, so a per-file list never held). The CPU builds therefore compile with contraction off, globally -- NVHPC `-Mnofma`, GNU `-ffp-contract=off` (`cmake/compiler_flags.cmake`, printed as `FMA contraction:` at configure; the history of the old per-file cases is in the comment there). The GPU build is unaffected: its device kernels have no vector remainder and the GPU decomposition gate passes (its HOST code, setup and host loops, still contracts). **This does NOT cover vectorised math-library calls**: gfortran pre-includes glibc's `math-vector-fortran.h`, so at -O3 a loop calling `sin`/`cos`/`exp`/`log`/`**`/`tanh`/`atan2` is vectorised onto libmvec (`_ZGVdN4v_*` in the vector body, `_ZGVbN2v_*` in the epilogue, scalar libm in the tail) and those can differ by 1 ulp from each other, so a cell's result again depends on its position in the tile (that is what broke the `periodic_bathy_seam` case of `test_ocean_periodic`); the contraction flag does not touch it, and it is closed by `rdb_safe_math`, which every transcendental in `src/` now goes through (the barotropic `bt_rem` pow, the tidal sites, the surface-forcing sites (solar zenith, bulk flux, shortwave transmission, wind-stress profiles), the sea-ice EVP/optics and sponge sites, the closures (EPBL, KPP/vmix, cavity melt, tidal/BBL mixing, MEKE, MLE, lateral-mix floors, ideal age) and the setup-time geometry, topography and seeds; see `docs/CAPABILITIES_AND_LIMITATIONS.md`). The `safe-math-intrinsics` pre-commit hook keeps new bare calls out and `rdb_check_no_vector_math` (GNU builds) fails on any object that references glibc vector math. Gate: `test_ocean_decomp_bitid_mpi` `obc_epbl`, which depends on a 14-wide tile (storage: 6 owned + 2 x 4 ghosts) against an AVX2 vector; CI pins `-march=x86-64-v3` / `-tp=haswell` (AVX2), but a local AVX-512 build may not catch a regression.
- **Exclude an array edge by LOOP RANGE, never by a four-way in-loop guard**: nvfortran 26.5's CPU vectoriser (-O2 and up) miscompiles `do ... ; if (i == 1 .or. i == nx+1 .or. j == 1 .or. j == ny+1) then <edge> else <interior> end if` — the last vector chunk takes the interior branch at `i = nx+1` (standalone: exactly when `nx+1` is a multiple of the vector width), so the edge reads one cell past the row and, on the last row, past the array (uninitialised memory). gfortran and the GPU build are right. Loop the interior (`2:nx`, `2:ny`) and write the edge in loops of its own (`rdb_ice_evp`; gate `test_ocean_ice_evp` `masks_edge_vector_width`). It surfaced only because a restart compare included the outermost ghost ring.
- **Keep `!$acc parallel loop reduction` kernels small, and mark inner loops `!$acc loop seq`**: on the NVHPC `-acc=gpu` build one reduction kernel carrying 21 accumulators (three EFP 7-bin sums) plus an un-annotated inner `do c = 1, ncat` gather silently corrupted every reduction in it -- the EFP `poison` counter came back as run-invariant garbage, `efp_to_real` returned NaN, and the console's `> tiny(0.0_wp)` guard (false for NaN) left the ice mean at its `0.0` default on every GPU run (`compute_ice_totals_efp`). CPU builds were correct. Split into per-quantity passes no wider than the proven `compute_total_h_efp` footprint and annotate inner loops `!$acc loop seq`; both were needed. Gate: `test_ocean_console_stats_efp` `ice_totals_efp_many_accumulators` (fails on the GPU build without the fix).
- **Declare integer dims before the explicit-shape arrays that use them**: ifx warns #8586 ("non-standard out-of-order declaration") when an array's bound references a dummy integer declared on a later line. gfortran/nvfortran accept it silently. Fix: move `integer, intent(in) :: nx, ny, nz` (or equivalent) above the first `real(...) :: arr(nx, ny, nz)` in every procedure spec part; enforced by the `decl-order` pre-commit hook.
- **Never instantiate a default-initialised derived type in device code**: under `-acc=gpu` (nvfortran 23.9-26.5, any arch/`-O`), an `!$acc routine seq` procedure that builds a type WITH default initialisers (function result, `intent(out)` dummy, or a local) emits a device template `common._st_<hex(filename)>__<module>_NN`, and once `2*len(file stem) + len(module name)` reaches ~59 (locals: somewhat longer) `fort2` segfaults. Symptom: `fort2 TERMINATED by signal 11`, no diagnostic, and it VANISHES when you copy the file to a short name, so bisection lies — always bisect under the ORIGINAL filename. Pass the scalars instead (`rdb_ocean_cavity_melt`'s `*_f` variants thread the per-column `f_cor` that way). `intent(in)` bundles are fine.

## Coding Conventions

- File prefix: `rdb_` for modules, `test_` for tests (`tests/test_<name>.F90`, MPI tests in `tests/mpi/`). Extensions: `.F90`.
- Types: `_t` suffix. Constants: UPPERCASE. Everything else: snake_case.
- `use` always with `only:`. `implicit none`, `private` by default, explicit `public`. FORD docs: `!!` after declarations.
- Intrinsic modules need the modifier: `use, intrinsic :: iso_fortran_env, only: ...` (fortitude rule C122). Same for `iso_c_binding`.
- No `print *` — use `pic_logger` (`global_logger`).
- **Default new procedures to `pure`** — make a new function/subroutine `pure` unless it genuinely needs a side effect (I/O, logging, MPI, mutating module state, lazy `allocate`). Pure is the norm here; non-pure is the justified exception. See `FORTRAN_STYLE.md` §Pure by Default.
- Working precision: `wp` from `rdb_constants` (currently `real64`).
- **No bare transcendentals.** `exp log sin cos tan atan atan2 tanh cosh acosh erfc ...` and real-exponent `**` go through `rdb_safe_math` (position-independent, so decomposed == one rank bitwise); the `safe-math-intrinsics` hook flags new ones (diff-aware; `tools/check_safe_math.py --all` lists the rest), waive with `! safe-math-ok: <reason>`. See `FORTRAN_STYLE.md`.
- MPI portability: `#ifdef USE_LEGACY_MPI` selects `use mpi` vs `use mpi_f08`.
- Dependencies: `pic` (types, strings, timers, logger), `pic-mpi`, `test-drive`, NetCDF-Fortran.

## Performance (V100)

| Config | Grid | GPUs | Wall time |
|---|---|---|---|
| Tasman 2 km (eddy-resolving, KPP + ALE + sponges) | regional | 1 | **~34 s / simulated day** |
| Double-gyre MOM6 ref (`double_gyre_mom6.toml`) | 44 × 40 × 2, dt=1200 | 1 | ~16 s / 30 days |
