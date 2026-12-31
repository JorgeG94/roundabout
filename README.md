# Roundabout

I had to learn about ocean dynamics so I wrote a code to do it. It runs on CPUs and GPUs
with `do concurrent` being the way to access parallelism. MPI is available too.

It is also a way to find bugs on Intel, AMD, and NVIDIA and check for LFortran portability.

The code is called Roundabout in honour of the city of Canberra, which is where I work. It is
an inland city and has no ocean. I thought it funny to write an ocean code from a non-ocean city,
and one can think that a roundabout is like an eddy.

## Features

- **C-grid dynamical core** — Arakawa C-grid, continuity-PPM, PV-conserving Sadourny Coriolis with optional WENO PV advection, split-explicit RK2 with a nonlinear barotropic fast loop.
- **Thermodynamics** — Wright (1997) nonlinear EOS (linear + Roquet available), salinity/temperature plus a growable passive-tracer registry (ideal age, pseudo-salt), shortwave penetration, surface buoyancy restoring.
- **Vertical mixing** — PP81 interior + KPP boundary overlay (default on), EPBL, kappa-shear, tidal mixing, convective adjustment, double diffusion, Bryan-Lewis / Henyey backgrounds — all assembled through one `vmix_assemble` floors/ceilings gate.
- **Lateral closures** — Leith, Smagorinsky KH+AH, Leith-biharmonic, anisotropic viscosity, MEKE backscatter, GM/Redi, Fox-Kemper MLE.
- **Vertical coordinates** — sigma, z-sigma hybrid, and the z-star family (z\*-lite, z\*/sigma hybrid, full per-column z\*) through a conservative ALE remap (PCM/PLM/PPM/PQM).
- **Horizontal grids** — Cartesian, spherical lon-lat, MOM6 supergrid mosaic, and tripolar (Murray 1996 bipolar Arctic cap with a north fold).
- **Boundaries** — wall, open (Flather), tidal, clamped, Chapman, sponge, periodic, Orlanski radiation; interior land masking + dynamic wet/dry.
- **Sea ice** — Winton column thermodynamics, multi-category ITD, category transport, C-grid EVP dynamics, frazil + brine coupling.
- **Ocean biogeochemistry** (opt-in) — WOMBAT-lite: a 13-tracer NPZD ecosystem with iron, chlorophyll, O2, CaCO3 and mocsy carbonate chemistry, particle sinking into a sediment, air-sea CO2/O2 exchange, runoff, dust and CO2-series inputs ([`rdb_docs/source/biogeochemistry.rst`](rdb_docs/source/biogeochemistry.rst)).
- **I/O** — NetCDF (CF-1.8) diagnostics, one file per rank or one per run (`[output] use_io_server`), with cadence dispatch and per-diag vcoord remap, restart.
- **MPI multi-GPU** — domain decomposition + halo exchange (incl. CUDA-aware GPU-direct).

See [`docs/CAPABILITIES_AND_LIMITATIONS.md`](docs/CAPABILITIES_AND_LIMITATIONS.md) for the full feature/limitation list, [`docs/CLOSURE_MATRIX.md`](docs/CLOSURE_MATRIX.md) for the enabled-closure ground truth + tunable knobs.

## Authorship

Most of Roundabout's code was written by Claude, Anthropic's AI model,
working through Claude Code. Claude was chosen simply because it is what the
author had and pays for. The baseline design is the author's: the
architecture, the API, the memory model and the parallelism model, all
designed by Jorge Luis Gálvez Vallejo.

Roundabout makes no claim to novel numerical methods. It is a GPU-native
general circulation model designed from scratch, and an LLM-driven,
human-supervised experiment in building one.

Basically:

> I (Jorge) acknowledge that the numerical methods here are not claimed to be
> novel. It is a GPU ocean model designed from scratch, with four aims:
>
> - to explore the role of agents in writing GPU code;
> - to show Fortran as a viable, modern language for GPU-accelerated,
>   portable scientific code;
> - to provide example codebases in modern Fortran for LFortran compiler
>   development;
> - to support the wider Fortran community.
>
> If a reference is missing, that is not malicious in any way, shape or form.
> It is human error, and it will be addressed when someone brings it up.
>
> Because of this, the licensing of this code is MIT.

The parts based on MOM6 and SIS2 are used and modified under the
Apache License 2.0, as set out in [`NOTICE`](NOTICE).

The sea-ice column physics and dynamics adapted from CICE/Icepack (CICE
Consortium) are used and modified under the BSD-3-Clause license, as set out
in [`NOTICE`](NOTICE) and
[`LICENSES/BSD-3-Clause-CICE.txt`](LICENSES/BSD-3-Clause-CICE.txt).

The ocean biogeochemistry adapted from WOMBAT-lite (Buchanan, Matear and
Chamberlain, CSIRO; ACCESS-NRI GFDL-generic-tracers) is used under CC BY 4.0,
and the carbonate chemistry ported from mocsy under the MIT License, as set out
in [`NOTICE`](NOTICE),
[`LICENSES/CC-BY-4.0-WOMBAT-lite.txt`](LICENSES/CC-BY-4.0-WOMBAT-lite.txt) and
[`LICENSES/MIT-mocsy.txt`](LICENSES/MIT-mocsy.txt).

## Acknowledgement: NOAA-GFDL, MOM6 and SIS2

**Most of the numerical methods in Roundabout were developed at NOAA's Geophysical
Fluid Dynamics Laboratory ([NOAA-GFDL](https://www.gfdl.noaa.gov/)).
Roundabout adapts them to GPUs.** The ocean dynamical core closely follows
[MOM6](https://github.com/NOAA-GFDL/MOM6): the split-explicit barotropic
solver, continuity-PPM, the finite-volume pressure gradient, ALE remapping,
and the vertical and lateral closures. The sea-ice component follows
[SIS2](https://github.com/NOAA-GFDL/SIS2): thermodynamics, the
ice-thickness distribution, category transport, the C-grid EVP rheology and
the ice-ocean coupling. Roundabout's own work is the GPU-native
design: an architecture built from scratch around `do concurrent` and
OpenACC, with those methods adapted to it, so the same source runs on GPUs
and CPUs. Full credit for the numerics goes to the MOM6 and SIS2 developers.

Roundabout is a hobby project, written for fun and as the author's
learning project. The author is part of
[MOM6-GPU](https://github.com/MOM6-GPU), the effort to port MOM6 to
GPUs. Roundabout runs in parallel to, and separately from, that work
and the GPU porting efforts at NOAA-GFDL and
[ACCESS-NRI](https://www.access-nri.org.au/), and it is not part of
them.

**MOM6 is Roundabout's physics oracle.** Wherever Roundabout implements an
algorithm MOM6 also has, MOM6's behaviour is the reference it is checked
against. Deliberate divergences are documented in
[`docs/CLOSURE_MATRIX.md`](docs/CLOSURE_MATRIX.md) and
[`docs/CAPABILITIES_AND_LIMITATIONS.md`](docs/CAPABILITIES_AND_LIMITATIONS.md).

**Licensing.** MOM6 and SIS2 are licensed under the Apache License 2.0. The
code adapted from them is used and modified under that licence: see
[`NOTICE`](NOTICE) and [`LICENSES/Apache-2.0.txt`](LICENSES/Apache-2.0.txt).
Code ported from CICE/Icepack (CICE Consortium) is used and modified under the
BSD-3-Clause license: see [`NOTICE`](NOTICE) and
[`LICENSES/BSD-3-Clause-CICE.txt`](LICENSES/BSD-3-Clause-CICE.txt).
Code adapted from WOMBAT-lite is used under CC BY 4.0 and code ported from
mocsy under the MIT License: see [`NOTICE`](NOTICE),
[`LICENSES/CC-BY-4.0-WOMBAT-lite.txt`](LICENSES/CC-BY-4.0-WOMBAT-lite.txt) and
[`LICENSES/MIT-mocsy.txt`](LICENSES/MIT-mocsy.txt).
Roundabout's own code is under the MIT License ([`LICENSE`](LICENSE)). The
physics comes from the published literature: the papers are listed in
[`rdb_docs/source/references.rst`](rdb_docs/source/references.rst), and the
module docstrings cite the paper behind each algorithm.

## Backend Strategy

Since this is a from scratch effort, all parallelism is done through `do concurrent` and
OpenACC is used for data mapping and movement. A script that translates all OpenACC to
OpenMP is included for portability to AMD and Intel GPUs. The only OpenACC directives in
addition to data movement are `async` constructs for the barotropic solver to minimize the
launch overhead, and `atomic` constructs in an algorithmic innovation to the kappa shear
parametrisation for better performance.

Because `atomics` are allowed inside `pure` constructs in OpenACC but not under OpenMP
this optimization is not yet enabled on AMD and Intel GPUs. Additionally, as of Dec. 2026
the `nowait` OpenMP construct that mirrors `async` has bugs and is not reliable for production
to reduce launch overhead in the barotropic solver.

No vendor-specific extensions — the same source compiles with NVHPC (GPU + multicore), gfortran, and ifx.

| Build mode | Compiler | Flags | `do concurrent` | Reductions |
|------------|----------|-------|-----------------|------------|
| **GPU** | nvfortran | `-stdpar=gpu -acc=gpu` | GPU | GPU (`reduce`) |
| **Multicore** | nvfortran | `-stdpar=multicore -acc=multicore` | threaded | threaded (`reduce`) |
| **Serial** | nvfortran | (none) | sequential | sequential |
| **CPU (gcc)** | gfortran | `-ftree-parallelize-loops=N` | threaded | sequential |

For a non-NVHPC compiler, check out the auto-generated branch instead of building `main` directly:

## Contributing setup

```bash
# Install the git hooks -- ONCE, after cloning. `git init`/`git clone` does not
# do this for you, and without it every commit skips the checks below.
# `default_install_hook_types` in .pre-commit-config.yaml makes this install
# BOTH the pre-commit and the commit-msg hook types; on an older pre-commit
# that ignores that key, add them by hand:
#   pre-commit install --hook-type pre-commit --hook-type commit-msg
pre-commit install
```
The hooks also add linter passes, they're good in general.

## Build

```bash
# GPU build (NVHPC, default)
module load cmake nvhpc
cmake -B build -S . && cmake --build build
cd build && ctest --output-on-failure    # the unit suite; see ./run_test_suite.sh

# NVHPC multicore CPU (threaded) (the nvhpc multicore implementation is a bit crap)
cmake -B build -S . -DRDB_ENABLE_GPU=OFF -DRDB_ENABLE_THREADS=ON

# NVHPC serial CPU (no threading)
cmake -B build -S . -DRDB_ENABLE_GPU=OFF -DRDB_ENABLE_THREADS=OFF

# MPI multi-GPU build (this is probably better than threads)
cmake -B build -S . -DRDB_ENABLE_MPI=ON && cmake --build build

# fpm, NVHPC GPU: tools/fpm_gpu_env.sh sets FPM_FC/FPM_FFLAGS to the CMake GPU
# Release flags; its only argument is the arch (cc70 by default).
source tools/fpm_gpu_env.sh cc80
fpm build --profile release && fpm test --profile release
```

### CMake Options

| Option | Default | Description |
|--------|---------|-------------|
| `RDB_ENABLE_GPU` | `OFF` | GPU offloading (`-stdpar=gpu -acc=gpu`); opt-in on the NVHPC toolchain. Explicit `ON` with a compiler that has no GPU path is a configure-time error (no silent CPU downgrade); the value prints on the `GPU offload:` configure line. Sets `RDB_GPU_OFFLOAD` preprocessor define (used only for the CUDA-aware MPI selection and the multi-GPU build-config FATAL guard) |
| `RDB_ENABLE_THREADS` | `OFF` | Multicore threading (`-stdpar=multicore -acc=multicore` for NVHPC; `-ftree-parallelize-loops=N` for GCC). Ignored when `RDB_ENABLE_GPU=ON` |
| `RDB_ENABLE_MPI` | `OFF` | Multi-rank: link an MPI library and build pic-mpi against it. `OFF` still uses pic-mpi — its serial backend — and builds single-rank |
| `RDB_ENABLE_MPI_TESTS` | `OFF` | Register the multi-rank MPI integration tests (extra ctest label `mpi`; run with `ctest -L mpi`). `OFF` keeps a bare `ctest` run to the unit suite — the MPI legs are bit-identity integration runs measured in minutes, not unit tests. `./run_test_suite.sh mpi` flips this ON, runs the legs and flips it back; `ON` without `RDB_ENABLE_MPI=ON` is a configure-time error |
| `RDB_CUDA_AWARE_MPI` | `ON` when `RDB_ENABLE_MPI` and `RDB_ENABLE_GPU` are both ON, else `OFF` | Declares the MPI library CUDA-aware (GPU builds always pass device buffers; multi-rank GPU runs are refused without it); an explicit value wins on a fresh build dir and whenever it differs from the auto default; in an existing dir, a value equal to the previously auto-chosen one keeps following the default, and `ON` without MPI + GPU is a configure-time error |
| `RDB_ENABLE_DOUBLE` | `ON` | Double precision (`real64`) |
| `RDB_GPU_ARCH` | `cc70` | GPU compute capability (e.g. `cc70`, `cc80`, `cc90`) |
| `RDB_ENABLE_NETCDF` | `ON` | Build the NetCDF-backed I/O subsystem (driver, diagnostics, restart, forcing, main executable). Disable for portability testing on platforms where NetCDF is inconvenient — kernels and benchmarks still build |
| `RDB_BUILD_SHARED` | `OFF` | Build `librdb_core` as a shared library instead of a static archive |
| `RDB_ENABLE_CALIPER` | `OFF` | Also forward every profiler region to [LLNL Caliper](https://github.com/LLNL/Caliper) (cross-rank aggregated profiles; CUPTI GPU activity on the NVHPC GPU build). Uses an installed Caliper when `find_package(caliper CONFIG)` finds one (`caliper_DIR` / `caliper_ROOT` / `CMAKE_PREFIX_PATH`), else fetches and builds it (`FETCHCONTENT_SOURCE_DIR_CALIPER=<checkout>` to build a local copy); the configure summary's `Caliper:` line says which. Inert at run time unless `RDB_CALIPER_CONFIG` names a Caliper config, e.g. `RDB_CALIPER_CONFIG='runtime-report(profile.mpi,output=cali.txt)'` |
| `RDB_EXTRA_FORTRAN_FLAGS` | *(empty)* | Extra Fortran flags, appended after every flag the project sets (so they win). Mainly for CPU targeting: **nvfortran targets the build host's CPU by default** — nothing here sets `-tp`, and neither `-fast` nor the build type changes it — so a binary built on a login node can die with SIGILL on a compute node. Pass e.g. `-DRDB_EXTRA_FORTRAN_FLAGS=-tp=haswell` (NVHPC) or `-march=x86-64-v3` (GNU/ifx/flang) to pin it |

### Dependencies

- **Required**: [pic](https://github.com/JorgeG94/pic/) (types, strings, timers, logger) — fetched automatically via CMake
- **Required**: [pic-mpi](https://github.com/JorgeG94/pic-mpi/) (MPI wrappers) — fetched automatically via CMake
- **Required**: [test-drive](https://github.com/JorgeG94/test-drive) (unit testing) — fetched automatically
- **Optional**: NetCDF-Fortran (bathymetry I/O, diagnostics, restart, forcing) — required for the main executable; skip with `-DRDB_ENABLE_NETCDF=OFF` for kernel-only portability builds
- **Optional**: MPI (multi-GPU, via `mpi_f08`)
- **Optional**: [Caliper](https://github.com/LLNL/Caliper) (profiling, `-DRDB_ENABLE_CALIPER=ON`) — an installed one if found, otherwise fetched and built automatically (`cmake/Findcaliper.cmake`). Building it needs a C++ compiler (`-DCMAKE_CXX_COMPILER`, e.g. the Cray `CC` wrapper). On a Cray PE whose `cc` wrapper FindMPI cannot introspect, the MPI C hints are derived from `CRAY_MPICH_DIR`

#### Getting NetCDF-Fortran

It is the only dependency coupled to your Fortran compiler — `.mod` files
aren't portable between compilers, so you need one netcdf-fortran per
compiler. Everything under it (netcdf-c, HDF5, zlib) is C, and **one C build
serves every compiler**: the full suite passes with an `nvfortran` solver on a
gfortran-built netcdf-c. So take a prebuilt netcdf-c from anywhere and build
only the wrapper:

```bash
sudo apt install libnetcdf-dev     # any netcdf-c: distro, module, conda, spack
module load nvhpc                  # whichever compiler you want
tools/build_netcdf_fortran.sh --fc nvfortran
```

It fetches a pinned, checksummed release, builds against the
netcdf-c it finds, smoke-tests it, and prints the `cmake` line to use.

If the machine has HDF5 but **no netcdf-c at all** (for example NERSC
Perlmutter with `cray-hdf5`), use `tools/build_netcdf.sh`. It builds netcdf-c
and netcdf-fortran into one prefix against your HDF5, in a few minutes, and
can fetch on a login node and build offline. See
[`docs/howto/deploy_without_netcdf.md`](docs/howto/deploy_without_netcdf.md).

Roundabout needs neither parallel NetCDF (every file has one writer) nor HDF5's Fortran bindings (`use netcdf` is the only import) —
which is most of what makes a NetCDF stack slow to build. `environments/spack.yaml`
builds just the C layer for machines with no usable system one.

An **MPI** build adds a second compiler-coupled dependency: pic-mpi
uses `mpi_f08`, so the MPI library's Fortran bindings must match too — distro
packages generally will not, being built against the distro gfortran. Use your
site's per-compiler MPI module, conda-forge's `openmpi` (a gfortran-15 build,
resolved in the same solve as the compiler), or NVHPC's bundled HPC-X, whose
modules are nvfortran-built.

## Python

`python/rdb` drives the model from Python: it builds the configuration, steps
the solver in the same process and reads and writes its fields. It needs the
shared library and no Python package. One process, one model, no MPI.

```bash
cmake -B build_shared -S . -DRDB_BUILD_SHARED=ON && cmake --build build_shared
export PYTHONPATH=$PWD/python
python3 -c "import rdb; print(rdb.available_diagnostics())"
```

The guide is [`rdb_docs/source/python_interface.rst`](rdb_docs/source/python_interface.rst).

## Project Layout

```
src/
  core/
    rdb_{grid,tracer,barotropic_state,multilayer_state}.F90   shared state types
    ocean/         the C-grid dyn-core — ocean state, solver and kernels (see its README)
    ice/           sea ice — thermo/, itd/, transport/, dynamics/, coupling/
  ALE/  tracer/  equation_of_state/  pressure_force/  parameterizations/  framework/   shared physics
  bgc/             WOMBAT-lite ocean biogeochemistry (opt-in, [ocean.wombatlite])
  driver/  io/  comm/    lifecycle, NetCDF I/O, MPI facade
  api/             the C interface (include/rdb_ocean.h), used by Python
app/main.F90       thin entry — calls driver_run
python/rdb/        the Python driver
tests/  benchmarks/  validation_examples/  docs/
```

## Validation Tests

Run the unit tests — the default `ctest` suite (the multi-rank MPI legs are opt-in):
```bash
cd build && ctest --output-on-failure
```

The other suites, one entry point:
```bash
./run_test_suite.sh mpi         # multi-rank MPI integration legs (ctest -L mpi)
./run_test_suite.sh validation  # golden compare + tier-2 stability (tests/regression/)
./run_test_suite.sh all
```

Cross-backend validation:
```bash
./validate.sh                    # all backends
./validate.sh gcc-serial nvhpc-gpu  # selected backends
```

## Documentation

- [`AGENTS.md`](AGENTS.md) — project instructions for coding agents
- [`docs/CAPABILITIES_AND_LIMITATIONS.md`](docs/CAPABILITIES_AND_LIMITATIONS.md) — what the solver can / can't do today
- [`docs/CLOSURE_MATRIX.md`](docs/CLOSURE_MATRIX.md) — which closure/scheme is enabled in which regime + the tunable knobs
- [`src/core/ocean/README.md`](src/core/ocean/README.md) — a short orientation to the dyn-core (directory map, design rules, one outer step); contracts are in [`docs/codebase/CONTRACTS.md`](docs/codebase/CONTRACTS.md)
- [`docs/REFERENCE.md`](docs/REFERENCE.md) — physics + numerics + input reference
- [`rdb_docs/source/references.rst`](rdb_docs/source/references.rst) — acknowledgement of NOAA-GFDL (MOM6, SIS2), licensing, and the papers the physics comes from
- [`FORTRAN_STYLE.md`](FORTRAN_STYLE.md) — coding style + the GPU (`do concurrent` + OpenACC) programming guide
- [`docs/codebase/INDEX.md`](docs/codebase/INDEX.md) — repo map + run lifecycle
- [`docs/ROADMAP_OCEAN.md`](docs/ROADMAP_OCEAN.md) — ocean dyn-core long-horizon roadmap
- **Per-module / per-procedure docs** — the source `!!` docstrings, rendered by FORD (built on PR to `main`)
