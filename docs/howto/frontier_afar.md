# Get started on Frontier with the AMD AFAR flang

How to build and run Roundabout on OLCF Frontier (AMD MI250X, `gfx90a`) with
AMD's AFAR preview drop of LLVM flang (`amdflang`), offloading `do concurrent`
to the GPU through OpenMP.

> **Status (2026-12-16).** Tested with AFAR 24.4.0
> (`therock-afar-24.4.0-multiarch-10.3.0-a71da8f`, ROCm/llvm-project
> `af5d6a97`) on `auto/dc-openmp` regenerated from `main` `381d339c`. The
> configure and the full build (`rdb` and all 387 tests) are verified. **Running
> on the GPU is not verified yet**: the first `rdb` run and `ctest` were still
> queued when this was written. Update this note when they report.

## In short

```bash
source tools/frontier_afar_env.sh                 # compiler + dependencies
git worktree add --detach ../roundabout-omp origin/auto/dc-openmp
cd ../roundabout-omp
cmake -B build_afar -S . -DRDB_ENABLE_GPU=ON -DRDB_GPU_ARCH=gfx90a
cmake --build build_afar --target rdb -j 32       # the solver alone
salloc -A <project> -p batch -N 1 -t 01:00:00     # GPUs are on compute nodes only
srun -n1 --gpus=1 build_afar/rdb case.toml
```

The rest of this page explains each line and what goes wrong.

## 1. The compiler

AFAR drops are tarballs, not Frontier modules. Unpack one anywhere on Lustre:

```bash
cd /lustre/orion/<project>/scratch/$USER
wget https://repo.radeon.com/rocm/misc/flang/therock-afar-24.4.0-multiarch-10.3.0-a71da8f.tar.bz2
tar -xf therock-afar-24.4.0-multiarch-10.3.0-a71da8f.tar.bz2
```

The drop is self-contained: it ships its own HSA/HIP runtime and
`libomptarget`. Everything here was tested **without** `module load rocm`;
the env script puts the drop's own runtime first on the library path.

## 2. Dependencies (netCDF)

Roundabout needs netcdf-fortran **built by the same `amdflang`**. Fortran
`.mod` files are compiler-version specific: `amdflang` rejects modules from any
other flang, including Cray's and another AFAR drop (`Cannot use module file for
module 'iso_c_binding'`). Rebuild the dependencies whenever you change drops.

Two ways to get them:

- **Tested:** a full MPICH + HDF5 + netCDF-C + netCDF-Fortran stack built with
  `amdclang`/`amdflang`. The script used is `frontier/build_mom_deps.sh` in the
  MOM6 Frontier port (branch `fix/frontier` of
  [JorgeG94/MOM6](https://github.com/JorgeG94/MOM6)). It also patches the
  libtool scripts that autotools generates, which do not know LLVM flang and
  otherwise pass bare `--whole-archive` / `-soname` to `amdflang`. Run it on a
  compute node; it defaults to `make -j128`.
- **Untested:** Frontier's `cray-hdf5` plus
  [`tools/build_netcdf.sh`](../../tools/build_netcdf.sh) (see
  [deploy_without_netcdf.md](deploy_without_netcdf.md)):

  ```bash
  module load cray-hdf5
  tools/build_netcdf.sh --fc amdflang --cc amdclang --prefix $HOME/opt/netcdf-afar -j 8
  ```

  It builds netcdf-fortran with CMake, so the libtool problem above does not
  arise. Report back here if you try it.

`-DRDB_ENABLE_NETCDF=OFF` skips netCDF altogether if you only need kernels and
benchmarks.

## 3. The environment

[`tools/frontier_afar_env.sh`](../../tools/frontier_afar_env.sh) sets `PATH`,
`LD_LIBRARY_PATH`, `PKG_CONFIG_PATH` and `CMAKE_PREFIX_PATH` for the drop and the
dependency prefix, and `FC=amdflang CC=amdclang CXX=amdclang++` for CMake:

```bash
export AFAR=/path/to/therock-afar-24.4.0-multiarch-10.3.0-a71da8f
export AFAR_DEPS=/path/to/the/amdflang-built/deps
source tools/frontier_afar_env.sh
```

Source it in every shell that configures, builds or runs, including inside
batch scripts.

## 4. The source: `auto/dc-openmp`

`main` carries `!$acc` directives, and `amdflang` has no OpenACC. Build the
OpenMP variant instead: the same source with the directives translated to
`!$omp target` by `tools/acc_to_omp.py`, and `do concurrent` left exactly as
written (README, *auto/dc-openmp*). CI regenerates it on every push to `main`.

```bash
git fetch origin auto/dc-openmp
git worktree add --detach ../roundabout-omp origin/auto/dc-openmp
```

A worktree keeps your `main` checkout untouched. To test local changes before
they reach `main`, run `bash tools/regen_dc_openmp.sh` in a clean checkout of
your branch instead (it rewrites the tree in place).

CI builds `auto/dc-openmp` with gfortran on the host only, so AMD GPU builds
can find problems CI does not. The first one found was a test that used
`openacc` under `RDB_GPU_OFFLOAD`, which `amdflang` also defines; it now uses
`RDB_HAS_OPENACC_RUNTIME` like the rest of the code.

## 5. Configure and build

```bash
cmake -B build_afar -S . -DRDB_ENABLE_GPU=ON -DRDB_GPU_ARCH=gfx90a
```

Check the summary for:

```
-- LLVM Flang OpenMP target offload (--offload-arch=gfx90a -fdo-concurrent-to-openmp=device)
-- GPU offload:    ON
-- NetCDF-Fortran found via pkg-config: <AFAR_DEPS>/lib/libnetcdff.so
```

`RDB_PARALLEL_BACKEND` is already `openmp` on `auto/dc-openmp`. With MPI, add
`-DRDB_ENABLE_MPI=ON`; the MPICH wrappers in the tested dependency stack are
pinned to the drop's compilers by the env script.

```bash
cmake --build build_afar --target rdb -j 32       # just the solver
cmake --build build_afar -j 64                    # everything, 387 tests
```

**Linking is the slow part.** On AMD every executable and shared library gets a
link-time pass over all its device code (`ld.lld` with `-plugin-opt`, ~2 GB of
memory each). The shared core library and `rdb` take several minutes each; most
tests then link quickly against the shared core
(`RDB_TESTS_LINK_SHARED=ON`, the default). With the slow links done, the rest of
the full build took under two minutes at `-j 64`. A login node has 128 cores and
~500 GB, so `-j 64` fits, but it is shared: be considerate, or build in a job.

## 6. Run on a compute node

Login nodes have **no GPU**. Run on a compute node, interactively or in a batch
job:

```bash
salloc -A <project> -p batch -N 1 -t 01:00:00
srun -n1 --gpus=1 build_afar/rdb --validate-only case.toml
srun -n1 --gpus=1 build_afar/rdb case.toml
```

```bash
#!/bin/bash
#SBATCH -A <project>
#SBATCH -p batch
#SBATCH -N 1
#SBATCH -t 00:30:00
source /path/to/roundabout/tools/frontier_afar_env.sh
srun -n1 --gpus=1 /path/to/build_afar/rdb case.toml
```

- Ask for the GPU in every job step with `srun --gpus=1`.
- From a login node you can add a step to a running allocation:
  `srun --jobid=<id> --overlap -n1 --gpus=1 ...`.
- `ctest` **never with `-j`**: every test shares the one GPU. Run the whole
  suite as `srun -n1 --gpus=1 ctest --test-dir build_afar --output-on-failure`.
- Each user may have only one job in the `debug` QOS at a time.
- Node-local `/tmp` is not visible from compute nodes. Keep anything a job reads
  or writes on Lustre.
- Lines like `omptarget error: Failed to load symbol _QM...` at start-up are
  harmless: unused `declare target` globals.

## 7. Seeing what the offload runtime does

Environment variables of the drop's `libomptarget`:

| Variable | Prints |
|---|---|
| `LIBOMPTARGET_KERNEL_TRACE=1` | one line per kernel launch: teams x threads, registers, LDS, scratch |
| `LIBOMPTARGET_INFO=1` | the data arguments of each kernel as it is entered |
| `LIBOMPTARGET_INFO=2` | each lookup that finds an existing mapping |
| `LIBOMPTARGET_INFO=32` | every copy to or from the device, with the variable name |
| `LIBOMPTARGET_INFO=-1` | everything above plus the mapping table at every launch (huge) |

On AFAR 24.4.0, `LIBOMPTARGET_KERNEL_TRACE=2` prints only one API-timing line,
not data handling; use `LIBOMPTARGET_INFO` for that. With `INFO` bit 32 set, a
large application deadlocked inside `target update` of a big structure (the
info printing takes a lock its caller already holds); if a run hangs only with
`LIBOMPTARGET_INFO` set, that is why.

Profiling: `rocprofv3` ships in the drop
(`rocprofv3 --kernel-trace --memory-copy-trace --stats -- build_afar/rdb case.toml`),
and `perf record -g` works on the host side. A GPU that is idle most of the
time while the host is busy in `libomptarget` means per-launch mapping
overhead, not slow kernels.

## 8. AFAR 24.4.0 problems to steer clear of

Found while porting MOM6 to Frontier with this drop. Each one has a minimal
reproducer in the MOM6 port (`frontier/bug_reports/` on the branch above). MOM6
needed workarounds for several before it would even compile; Roundabout's
`auto/dc-openmp` built with none, because its style avoids the patterns. Keep
it that way.

| Problem | Symptom | How to stay clear |
|---|---|---|
| A `do concurrent` inside an `!$omp target` region becomes a nested target and is **silently skipped** | wrong answers, no error | never put `do concurrent` inside a target region. All 45 translated `target teams distribute parallel do` kernels in `auto/dc-openmp` wrap plain `do` loops |
| `do concurrent ... reduce(+: array)` on the device | memory fault or garbage | `reduce` only scalars in `do concurrent` (Roundabout's 50 `reduce` clauses are counters, minima and maxima) |
| Implicit map of a derived type with many allocatable components | ~1.7 µs of host time per component per kernel launch; components not on the device copied in and out at every launch | explicit-shape dummies and component maps, never a whole derived type (`AGENTS.md`) |
| `omp private(x)` and `do concurrent local(x)` in one procedure | compiler error, or a crash in `genPrivatizers` | don't give one variable an OpenMP clause and a `do concurrent` locality in the same procedure |
| `-g` with nested `do concurrent` reductions of one variable | "conflicting debug info for argument" | build the file it hits without `-g` |
| Random compiler crashes or hangs (heap corruption in multi-threaded MLIR diagnostics) | `double free or corruption`, or a compile that never ends | `-DRDB_EXTRA_FORTRAN_FLAGS="-mmlir --mlir-disable-threading"` |
| `!$omp target teams loop reduction(+: array)` | "operand #0 does not dominate this use" | use `target teams distribute parallel do`, which is what `acc_to_omp.py` emits |

Two more that are not compiler bugs:

- Link Fortran offload code with `amdflang`, not `amdclang`: the C driver does
  not add the Fortran runtime for the device (`_FortranAPointerAssociateScalar`
  undefined).
- `-fdo-concurrent-to-openmp=device` and `-fdo-concurrent=device` are the same
  flag on this drop.
