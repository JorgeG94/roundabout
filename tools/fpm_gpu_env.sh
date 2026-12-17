#!/usr/bin/env bash
# fpm_gpu_env.sh: environment for an fpm build of Roundabout on an NVIDIA GPU (NVHPC).
#
#   source tools/fpm_gpu_env.sh cc80     # cc70 (default), cc80, cc90, ...
#   fpm build --profile release
#   fpm test --profile release
#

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

export FPM_PROFILE=release
