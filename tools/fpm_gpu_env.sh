#!/usr/bin/env bash
# fpm_gpu_env.sh: environment for an fpm build of Roundabout on an NVIDIA GPU (NVHPC).
#
# SOURCE it, so the exports reach your shell; the only argument is the GPU arch:
#
#   source tools/fpm_gpu_env.sh cc80     # cc70 (default), cc80, cc90, ...
#   fpm build --profile release
#   fpm test --profile release
#
# The arch can also come from RDB_GPU_ARCH, the name the CMake build uses. It is
# deliberately not called CC: that is the C compiler's variable. Pass the arch
# explicitly when sourcing from inside a script or function: `source` with no
# arguments keeps the caller's positional parameters, so its $1 would be read.
#
# Always pass `--profile release`. Without a profile, fpm 0.13 and later treat the
# build as a debug request and append nvfortran's debug defaults (-Mbounds
# -Mchkptr -Mchkstk -traceback) after FPM_FFLAGS. With it, fpm adds only
# -Mbackslash -fPIC for nvfortran, on every fpm version.
#
# The flags mirror CMake's NVHPC GPU Release build (cmake/compiler_flags.cmake):
# -Mbackslash -O3 -fast, -stdpar=gpu -acc=gpu -gpu=<arch>,mem:separate (plus
# tripcount:host on nvfortran >= 26.5), and the RDB_GPU_OFFLOAD and
# RDB_HAS_OPENACC_RUNTIME defines. fpm.toml supplies free form (-Mfree) and the
# RDB_DOUBLE_PRECISION and RDB_ENABLE_TESTING macros, and fpm links with the
# compile flags, so the offload flags reach the link too. No -Mnofma: the GPU
# build keeps FMA contraction on. RDB_PARALLEL_BACKEND=openmp swaps -acc=gpu for
# -mp=gpu (the dc-openmp tree).
#
# NetCDF: fpm.toml's `netcdf = "*"` needs a netcdf-fortran built with nvfortran
# that pkg-config can find (.mod files are compiler-specific).
#
# Not mirrored: CMake's per-file -gpu=maxregcount:168 on
# rdb_ocean_kappa_shear.F90 (fpm has no per-file flags). That cap is a
# performance setting only (about 7 % on that kernel), with bitwise identical
# results. Like CMake, nothing here sets -tp: nvfortran targets the build
# host's CPU. Append e.g. -tp=haswell to FPM_FFLAGS if you build on a login node.

_rdb_fpm_gpu_env() {
  local arch="${1:-${RDB_GPU_ARCH:-cc70}}"
  local backend="${RDB_PARALLEL_BACKEND:-openacc}"
  local offload version major minor gpu_opts

  case "$arch" in
    cc[0-9][0-9] | cc[0-9][0-9][0-9]) ;;
    *)
      echo "fpm_gpu_env: GPU arch must be ccNN (e.g. cc70, cc80, cc90); got '$arch'" >&2
      return 1
      ;;
  esac
  case "$backend" in
    openacc) offload="-acc=gpu" ;;
    openmp) offload="-mp=gpu" ;;
    *)
      echo "fpm_gpu_env: RDB_PARALLEL_BACKEND must be openacc or openmp; got '$backend'" >&2
      return 1
      ;;
  esac
  if ! command -v nvfortran >/dev/null 2>&1; then
    echo "fpm_gpu_env: nvfortran is not on PATH (load the NVHPC module first)" >&2
    return 1
  fi

  gpu_opts="${arch},mem:separate"
  version=$(nvfortran --version 2>/dev/null |
    sed -n 's/^nvfortran \([0-9][0-9]*\)\.\([0-9][0-9]*\).*/\1 \2/p' | head -n 1)
  if [ -n "$version" ]; then
    major=${version% *}
    minor=${version#* }
    # NVHPC 26.5 reads loop trip counts from the device copy (NVIDIA TPR #38714):
    # CMake reverts to host trip counts from 26.5 on, and so does this.
    if [ "$major" -gt 26 ] || { [ "$major" -eq 26 ] && [ "$minor" -ge 5 ]; }; then
      gpu_opts="${gpu_opts},tripcount:host"
    fi
  else
    echo "fpm_gpu_env: could not read the nvfortran version; tripcount:host not added" >&2
  fi

  export RDB_GPU_ARCH="$arch"
  export FPM_FC=nvfortran
  export FPM_FFLAGS="-Mbackslash -O3 -fast -stdpar=gpu ${offload} -gpu=${gpu_opts} -DRDB_GPU_OFFLOAD -DRDB_HAS_OPENACC_RUNTIME"

  echo "fpm_gpu_env: NVHPC GPU build for ${arch} (${backend} backend${version:+, nvfortran ${major}.${minor}})"
  echo "  FPM_FC=${FPM_FC}"
  echo "  FPM_FFLAGS=${FPM_FFLAGS}"
  echo "  build with: fpm build --profile release && fpm test --profile release"
}

if [ -n "${BASH_VERSION:-}" ] && [ "${BASH_SOURCE[0]}" = "$0" ]; then
  echo "fpm_gpu_env: source this script so the exports reach your shell:" >&2
  echo "  source $0 ${1:-cc70}" >&2
  exit 1
fi
# Run, then drop the helper so nothing but the exports stays in the caller's shell.
if _rdb_fpm_gpu_env "$@"; then
  unset -f _rdb_fpm_gpu_env
else
  unset -f _rdb_fpm_gpu_env
  return 1
fi
