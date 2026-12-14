#!/usr/bin/env bash
# -----------------------------------------------------------------------
# run_test_suite.sh — the repo's test suites, one entry point
#
#   unit        `ctest`, the default suite: the serial + 1-rank unit tests.
#               The multi-rank MPI legs are NOT part of it (bit-identity
#               integration runs measured in minutes, not unit tests), so
#               this runs `ctest -LE ^mpi$` whatever the registration state.
#   mpi         the multi-rank MPI integration legs: `ctest -L ^mpi$`. They
#               are registered only under -DRDB_ENABLE_MPI_TESTS=ON, so this
#               mode flips that option ON, builds, runs the suite, and
#               restores the previous value on ANY exit — a failed
#               reconfigure or build, an interrupt, a failed ctest — so a
#               bare `ctest` stays the fast unit suite.
#   validation  the physics suites in tests/regression/ on this build's
#               `rdb` binary: the golden compare (run-clean/NaN gate +
#               drift against the committed goldens), then the tier-2
#               stability checks.
#   all         unit, then mpi, then validation.
#
# Usage:
#   ./run_test_suite.sh <suite> [--build-dir DIR] [--list]
#   JOBS=8 ./run_test_suite.sh <suite>      # cmake --build parallelism
#
#   --build-dir  CMake build tree. Default: ./build if it is one, else the
#                single build*/ tree that is one; error if several (name one).
#   --list       print what the suite would run (ctest -N / the commands),
#                running nothing. `mpi --list` still flips the registration
#                option on and back off — that is what listing needs.
#   JOBS         parallel jobs for `cmake --build` ONLY (default: nproc).
#
# ctest itself is ALWAYS serial: on a GPU build every worker shares one
# device, and `ctest -j` there means spurious failures and hangs (AGENTS.md).
# Building in parallel is fine.
#
# Toolchain: run this in the shell you build in (compiler / MPI / NetCDF
# already on PATH). The mpi mode reconfigures the build dir in place; every
# other cache variable is untouched.
# -----------------------------------------------------------------------
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
JOBS="${JOBS:-$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)}"
suite=""
build_dir=""
list_only=0

usage() {
  # The header block: everything between the opening rule and
  # `set -euo pipefail` — robust to header edits, unlike a fixed line range.
  awk 'NR > 2 && /^set -euo/ {exit} NR > 2' "${BASH_SOURCE[0]}"
  exit "${1:-0}"
}

log() { printf "\033[1;34m==>\033[0m %s\n" "$*"; }

# -----------------------------------------------------------------------
# Arguments
# -----------------------------------------------------------------------
while [ $# -gt 0 ]; do
  case "$1" in
    unit|mpi|validation|all)
      if [ -n "$suite" ]; then
        echo "run_test_suite.sh: one suite per run (got both '$suite' and '$1')" >&2
        exit 2
      fi
      suite="$1" ;;
    --build-dir)
      [ $# -ge 2 ] \
        || { echo "run_test_suite.sh: --build-dir requires a value" >&2; exit 2; }
      build_dir="$2"; shift ;;
    --list) list_only=1 ;;
    -h|--help) usage 0 ;;
    *) echo "run_test_suite.sh: unknown argument: $1 (see --help)" >&2; exit 2 ;;
  esac
  shift
done
[ -n "$suite" ] || usage 1

# -----------------------------------------------------------------------
# Build dir: ./build, else the single build*/ tree that is a CMake dir
# -----------------------------------------------------------------------
is_build_dir() { [ -f "$1/CMakeCache.txt" ]; }

if [ -z "$build_dir" ]; then
  if is_build_dir "$SCRIPT_DIR/build"; then
    build_dir="$SCRIPT_DIR/build"
  else
    candidates=()
    for d in "$SCRIPT_DIR"/build*/; do
      [ -d "$d" ] && is_build_dir "$d" && candidates+=("$d")
    done
    if [ "${#candidates[@]}" -eq 1 ]; then
      build_dir="${candidates[0]}"
    elif [ "${#candidates[@]}" -eq 0 ]; then
      echo "run_test_suite.sh: no CMake build dir found -- configure one first" \
           "(AGENTS.md 'Build'), or pass --build-dir DIR" >&2
      exit 2
    else
      echo "run_test_suite.sh: several build dirs found; pass --build-dir DIR:" \
           "${candidates[*]}" >&2
      exit 2
    fi
  fi
fi
is_build_dir "$build_dir" \
  || { echo "run_test_suite.sh: not a CMake build dir: $build_dir" >&2; exit 2; }
build_dir="$(cd "$build_dir" && pwd)"

# -----------------------------------------------------------------------
# Build-dir facts (from the CMake cache)
# -----------------------------------------------------------------------
cache_bool() {
  # cache_bool <VAR> [default] -> cached BOOL value, or the default if absent
  local v
  v="$(grep -m1 "^$1:BOOL=" "$build_dir/CMakeCache.txt" | cut -d= -f2- || true)"
  echo "${v:-${2:-}}"
}

require_testing() {
  # Only the ctest suites (unit, mpi) need the test registration; validation
  # drives the rdb binary directly.
  [ "$(cache_bool RDB_ENABLE_TESTING ON)" = ON ] \
    || { echo "run_test_suite.sh: $build_dir has RDB_ENABLE_TESTING=OFF -- the" \
              "$1 suite needs the ctest test registration (reconfigure with" \
              "-DRDB_ENABLE_TESTING=ON)" >&2
         exit 2; }
}
mpi_build="$(cache_bool RDB_ENABLE_MPI OFF)"
gpu_build="$(cache_bool RDB_ENABLE_GPU OFF)"

build_all() {
  log "building ($build_dir, ${JOBS} jobs)"
  cmake --build "$build_dir" --parallel "$JOBS"
}

build_rdb() {
  log "building the rdb app ($build_dir, ${JOBS} jobs)"
  cmake --build "$build_dir" --target rdb --parallel "$JOBS"
}

# -----------------------------------------------------------------------
# Suites
# -----------------------------------------------------------------------
run_unit() {
  require_testing unit
  # ^mpi$ rather than bare `mpi`: -L/-LE take a regex tried against every
  # label, so the anchor keeps a hypothetical future label merely containing
  # 'mpi' (e.g. 'compilation') from leaking into or out of a suite. Today's
  # label vocabulary is exactly {ocean, core, python, mpi}.
  if [ "$list_only" = 0 ]; then
    build_all
    log "unit suite: ctest -LE ^mpi$ ($build_dir)"
    ctest --test-dir "$build_dir" -LE '^mpi$' --output-on-failure
  else
    log "unit suite (list): ctest -N -LE ^mpi$ ($build_dir)"
    ctest --test-dir "$build_dir" -N -LE '^mpi$'
  fi
}

reconfigure_mpi_tests() {
  # `cmake <existing build dir>` re-runs the configure on the source tree the
  # cache records, so a --build-dir configured from another checkout (a
  # worktree's build) works; `-S "$SCRIPT_DIR"` would refuse it ("does not
  # match the source ... used to generate cache").
  cmake "$build_dir" -DRDB_ENABLE_MPI_TESTS="$1" >/dev/null
}

restore_mpi_tests() {
  # Best-effort + loud, never fatal: the EXIT trap calls this while the
  # shell is dying, where a second failure must not mask the status the
  # build or ctest already reported.
  if [ "${mpi_tests_prev:-OFF}" = ON ]; then
    log "leaving RDB_ENABLE_MPI_TESTS=ON (it was already ON)"
    return 0
  fi
  log "restoring RDB_ENABLE_MPI_TESTS=OFF (a bare ctest stays the unit suite)"
  if ! reconfigure_mpi_tests OFF; then
    echo "run_test_suite.sh: WARNING: the restore reconfigure failed --" \
         "$build_dir may still have RDB_ENABLE_MPI_TESTS=ON; reconfigure it" \
         "with -DRDB_ENABLE_MPI_TESTS=OFF before the next bare ctest" >&2
  fi
}

run_mpi() {
  if [ "$mpi_build" != ON ]; then
    echo "run_test_suite.sh: the mpi suite needs an MPI build" \
         "(-DRDB_ENABLE_MPI=ON); $build_dir has RDB_ENABLE_MPI=OFF" >&2
    exit 2
  fi
  require_testing mpi
  mpi_tests_prev="$(cache_bool RDB_ENABLE_MPI_TESTS OFF)"
  # From here to the normal return the cache may be flipped, so the restore
  # must run on EVERY exit path: cmake applies -D to the cache before any
  # later configure error can abort, so even a failed reconfigure can strand
  # RDB_ENABLE_MPI_TESTS=ON — putting the TIMEOUT-14400 legs back into every
  # bare `ctest`, the exact block this option exists to keep out of it.
  # (Without the INT trap bash would also swallow a Ctrl-C that only reached
  # the script and keep running the suite.)
  trap restore_mpi_tests EXIT
  trap 'restore_mpi_tests; exit 130' INT
  if [ "$mpi_tests_prev" != ON ]; then
    log "registering the MPI legs: -DRDB_ENABLE_MPI_TESTS=ON (reconfigure)"
    reconfigure_mpi_tests ON
  fi
  if [ "$gpu_build" = ON ]; then
    log "GPU build: ctest stays serial; the multi-rank legs share the device"
  fi
  status=0
  if [ "$list_only" = 1 ]; then
    ctest --test-dir "$build_dir" -N -L '^mpi$' || status=$?
  else
    build_all || status=$?
    if [ "$status" -eq 0 ]; then
      log "mpi suite: ctest -L ^mpi$ ($build_dir)"
      ctest --test-dir "$build_dir" -L '^mpi$' --output-on-failure || status=$?
    fi
  fi
  restore_mpi_tests
  trap - EXIT INT
  return "$status"
}

run_validation() {
  if [ "$list_only" = 1 ]; then
    log "validation would run, from the repo root:"
    printf '  python3 tests/regression/compare.py --compare --backend cpu --build-dir %s\n' "$build_dir"
    printf '  python3 tests/regression/stability.py --tier 2 --build-dir %s\n' "$build_dir"
    return 0
  fi
  build_rdb
  if [ ! -x "$build_dir/rdb" ]; then
    echo "run_test_suite.sh: no $build_dir/rdb binary -- the validation suites" \
         "run the app (needs RDB_ENABLE_NETCDF=ON)" >&2
    exit 2
  fi
  if [ "$gpu_build" = ON ]; then
    log "GPU build: rdb offloads to the device; the suites still run one case at a time"
  fi
  log "validation: golden compare (tests/regression/compare.py)"
  (cd "$SCRIPT_DIR" && python3 tests/regression/compare.py --compare \
     --backend cpu --build-dir "$build_dir")
  log "validation: tier-2 stability (tests/regression/stability.py)"
  (cd "$SCRIPT_DIR" && python3 tests/regression/stability.py --tier 2 \
     --build-dir "$build_dir")
}

case "$suite" in
  unit) run_unit ;;
  mpi) run_mpi ;;
  validation) run_validation ;;
  all) run_unit; run_mpi; run_validation ;;
esac

log "done ($suite)"
