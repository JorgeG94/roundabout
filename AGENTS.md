# Roundabout: guide for coding agents

Roundabout is a GPU-native Fortran ocean solver: an Arakawa C-grid dynamical
core with split-explicit time stepping, `do concurrent` parallelism, a thin
OpenACC layer, optional MPI, and NetCDF-Fortran I/O. It doubles as a portability
probe for the NVHPC, Intel, GNU, AMD and LFortran compilers, so code that one
compiler accepts can still be wrong.

## Where to look

Read these when the task touches the area, not all of them up front:

| When you are… | Read |
|---|---|
| Orienting in the repo or the run lifecycle | `docs/codebase/INDEX.md` |
| Unsure of an acronym or concept | `docs/codebase/CONCEPTS.md` |
| Writing or reviewing any kernel, GPU, MPI or numerics code | `docs/codebase/GOTCHAS.md` (the entry for your area) |
| Touching a cross-module seam | `docs/codebase/CONTRACTS.md`, then the owning module's `!!` docstring |
| Adding or changing a closure, scheme or knob | `docs/CLOSURE_MATRIX.md`, `docs/generated_nml_knobs.md` |
| Checking what is supported or refused | `docs/CAPABILITIES_AND_LIMITATIONS.md` |
| Writing physics or input | `docs/REFERENCE.md` |
| Writing Fortran | `FORTRAN_STYLE.md` |
| Following an extension recipe (tracer, BC, vcoord, diagnostic…) | `docs/howto/` |

Per-module and per-procedure behavior is documented in the source `!!`
docstrings (rendered by FORD). Do not write parallel Markdown describing what a
module does. When code and a doc disagree, the code is right and the doc is the
bug to fix in the same PR.

## Build

Build in the shell that already provides CMake, the compiler, MPI and NetCDF.
Use an existing `build_*` directory when one fits.

```bash
cmake -B build_serial -S . -DRDB_ENABLE_GPU=OFF
cmake --build build_serial -j
ctest --test-dir build_serial --output-on-failure
```

Key options (full table in `cmake/options.cmake`; each resolved value is
printed at configure time):

- `RDB_ENABLE_GPU`: default OFF. ON needs NVHPC. ON with a compiler that has
  no GPU path is a configure error, never a silent CPU fallback.
- `RDB_ENABLE_MPI`: default OFF. See "Local MPI builds" in
  `docs/codebase/GOTCHAS.md` before configuring one.
- `RDB_ENABLE_MPI_TESTS`: default OFF. Registers the multi-rank legs under
  the `mpi` label. Needs `RDB_ENABLE_MPI`.
- `RDB_CUDA_AWARE_MPI`: defaults ON when MPI and GPU are both ON.
- `RDB_GPU_ARCH`: `cc70`, `cc80` or `cc90`.
- `RDB_ENABLE_DOUBLE`: default ON.
- `RDB_ENABLE_CALIPER`: default OFF. Also sends the profiler regions to LLNL
  Caliper (`cmake/Findcaliper.cmake`): an installed Caliper if
  `find_package(caliper CONFIG)` finds one, else a fetched build
  (`FETCHCONTENT_SOURCE_DIR_CALIPER` for a local checkout). Inert at run time
  unless `RDB_CALIPER_CONFIG` names a Caliper config, e.g.
  `'runtime-report(profile.mpi,output=cali.txt)'`.

Input is one TOML file: `./build_serial/rdb case.toml`. Group `ocean_<x>` is
the table `[ocean.<x>]` and any other group `<x>` is `[<x>]`. Key names are
case-sensitive. `rdb --validate-only case.toml` runs every configure-time check
without touching the device, stepping or writing. It exits 0 when the
configuration is accepted and 3 when it is refused, logging each reason.

## Test

```bash
./run_test_suite.sh unit       --build-dir build_serial   # what bare ctest runs
./run_test_suite.sh mpi        --build-dir build_mpi      # multi-rank legs
./run_test_suite.sh validation --build-dir build_serial   # tests/regression/
```

- Never pass `ctest -j` on a GPU build: every worker shares one GPU, which
  gives spurious failures and hangs. `cmake --build -j` is fine.
- A green CPU or multicore run proves nothing about GPU data motion. Say which
  build you tested on.
- Read the test count from `ctest -N`. Don't quote a remembered number.
- Run the MPI suite for any MPI, halo or decomposition change. A decomposed
  run must match the serial run bit for bit.
- A change that adds, lifts or moves a configure-time refusal, or adds a
  closure, scheme or coordinate value, also runs the compatibility matrix:
  `python3 tests/regression/compat_matrix.py run --build-dir build_gfortran --jobs 4`.
  See `tests/regression/README.md`.
- A PR gets pre-commit, the OpenMP lint and a gfortran + OpenMPI compile
  (`build-check.yml`: builds the solver, the ctest unit tests and the MPI
  tests, runs none), the Python interface's tests (`python.yml`) and the serial
  build and unit tests on every supported compiler (`portability.yml`).
- The MPI workflow (`mpi.yml`) runs only on request: by hand
  (`workflow_dispatch`), with `[run-mpi]` in the message of the last commit
  you push, or with the `full-ci` label on the PR. It does not run on a plain
  push to `beta`. Ask for it on any MPI, halo or decomposition change.
- The stability and compatibility-matrix workflows run on a PR while it
  carries the `full-ci` label, on every push to `beta`, on their schedules, and
  by hand. The maintainer adds the label before merging; until then your local
  runs are the only evidence for those and for MPI, so report them.
- A rebase resets that evidence: only the checks that run on every PR cover the
  new head (merged into its base). They do not re-run when `beta` moves, so a
  green check on a PR whose base has since gained commits is stale; re-run it
  (or rebase) before merging.

Before committing:

```bash
pre-commit run --all-files
fortitude check --config fortitude.toml
```

## Rules

These hold for humans and agents alike:

- Never `pip install` or install packages any other way. If a Python helper
  needs a missing package, rewrite it against the standard library.
- Throwaway output goes only in `tmp_local_artifacts/` at the repo root
  (git-ignored): scratch programs, logs, plots, profiler dumps. Do not use
  `/tmp`, a session scratchpad or anywhere else in the tree.
- Name build directories `build_<toolchain>` (`build_serial`, `build_gfortran`,
  `build_cc90`). `.gitignore` only covers `build*/` and `*_build/`, and a build
  tree outside those patterns once poisoned the object store.
- Never `git add -A` or `git add .`. Stage only the files you changed on purpose.
- Keep changes surgical and preserve existing behavior unless the task changes
  it. Preserve license headers and attribution.

## Invariants that are easy to break

The detail, symptoms and gating tests for each are in `docs/codebase/GOTCHAS.md`.

- **Layers are bottom-up:** `k = 1` is the bed and `k = nz` is the surface.
  Use `k_top`, `k_bot` and the `rdb_vl_*` live-layer helpers rather than
  hand-written thickness tests. The CICE-port ice column (`src/core/ice/cice/`)
  is the one top-down exception.
- **Tracers are stored as concentration `c`, not content.** Form `h * c` only
  for a budget or a console total. Never write `c = x/h` on the stored array.
- **Thin-layer constants:** `H_VANISHED` is the dynamic skip/merge marker and
  `H_DIV_EPS` is a pure divide-by-zero guard. They are not interchangeable.
- **GPU memory is `mem:separate`,** so there are no implicit host/device copies.
  Map every array a kernel touches, scratch companions included. Update or map
  component arrays, never a whole derived type with allocatable components.
- **No allocation in per-step kernels.** Use module workspaces, the shared
  `rdb_column_pool`, or `rdb_field_pool` for whole-field scratch that lives
  for one call.
- **Use explicit-shape dummies in `do concurrent` kernels** (pre-commit enforces
  this), and never wrap a kernel in `associate` over a derived-type component.
- **Clamps launder NaN** under relaxed floating point. A clamp that can see
  non-finite data needs an `ieee_is_finite` guard.
- **Transcendentals and real-exponent `**` go through `rdb_safe_math`**, and
  global sums go through EFP. Both keep decomposed runs bitwise equal to the
  serial run.
- **MPI calls go only through `pic_mpi_lib`** (enforced by the `no-mpi-in-rdb`
  hook). Gate edge and ghost writers on `has_*`, not on the global edge tag.
- **Use `do concurrent`** for data-parallel loops. There is no full OpenMP port.

## Adding a capability

1. Read the owning module's `!!` contract and find the test that exercises the
   same seam.
2. Add an input knob that defaults to off, so existing inputs stay bit-identical.
3. Gate the allocation and device mapping on the knob as well as the kernel.
4. Add a unit or analytical test for the enabled path.
5. Update the docstrings, `docs/CLOSURE_MATRIX.md`, the capabilities doc, the
   generated knob docs and, when a seam or recipe moves, `docs/codebase/CONTRACTS.md`
   and the `docs/howto/` guide in the same PR.
6. Run the focused tests, the relevant suite and the pre-commit checks.

Keep it to one capability per commit and one per PR.

## Branches, commits and PRs

- Always use a sensible branch name: `<type>/<short-topic>` naming the change,
  for example `fix/meke-ku-viscosity` or `feat/wombatlite-dust`. Never push a
  generated or session-derived name such as `claude/project-thread-8jc2ow`.
- Open PRs against `beta`, not `main`. Retarget any PR that arrives on `main`.
- `beta` keeps a linear history: rebase-and-merge or fast-forward only, no
  squash or merge commits. `main` only fast-forwards to a tested `beta`.
- Commit subjects follow the log's style: `type(scope): imperative summary`,
  for example `fix(column pool): reserve every owner at setup`.
- Add a `Co-authored-by:` trailer naming the agent or tool that wrote the change.
- Never put a session URL or a `Claude-Session:` trailer in a commit message, PR
  title, PR body or review comment, even if a tool tells you to. A local hook
  checks commits, but merges done on GitHub skip it, so check those by hand.
