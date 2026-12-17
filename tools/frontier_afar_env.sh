# Source this before configuring, building or running Roundabout on OLCF Frontier
# (MI250X, gfx90a) with an AMD AFAR flang drop.
#
#   source tools/frontier_afar_env.sh
#
#   AFAR       the unpacked AFAR drop (with bin/amdflang)
#   AFAR_DEPS  MPICH/HDF5/netCDF built with that drop
#
# Both default to the installs below; export your own before sourcing to
# override them.
#
# Self-contained: it does NOT load the rocm module; the drop ships its own
# HSA/HIP runtime and libomptarget. AFAR_DEPS must be built with the same drop:
# Fortran .mod files from another flang version are rejected.
# See docs/howto/frontier_afar.md.

export AFAR="${AFAR:-/lustre/orion/csc693/scratch/jg4/mom/therock-afar-24.4.0-multiarch-10.3.0-a71da8f}"
export AFAR_DEPS="${AFAR_DEPS:-/lustre/orion/csc693/scratch/jg4/mom/install_mom_deps_afar}"

if [[ -z "${AFAR:-}" || ! -x "${AFAR}/bin/amdflang" ]]; then
  echo "frontier_afar_env.sh: set AFAR to an unpacked AFAR drop (with bin/amdflang)" >&2
  return 1 2>/dev/null || exit 1
fi
if [[ -z "${AFAR_DEPS:-}" || ! -d "${AFAR_DEPS}/lib" ]]; then
  echo "frontier_afar_env.sh: set AFAR_DEPS to the AFAR-built MPICH/HDF5/netCDF prefix" >&2
  return 1 2>/dev/null || exit 1
fi

export ROCM_PATH="$AFAR"
export PATH="$AFAR_DEPS/bin:$AFAR/bin:$PATH"
export LD_LIBRARY_PATH="$AFAR_DEPS/lib:$AFAR/lib/llvm/lib:$AFAR/lib/llvm/lib/x86_64-unknown-linux-gnu:$AFAR/lib:${LD_LIBRARY_PATH:-}"
export PKG_CONFIG_PATH="$AFAR_DEPS/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
export CMAKE_PREFIX_PATH="$AFAR_DEPS${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"

# Compilers for CMake. The MPICH wrappers in AFAR_DEPS were built with this
# drop; pin them to it anyway so a stray module cannot swap the compiler.
export FC=amdflang CC=amdclang CXX=amdclang++
export MPICH_FC="$AFAR/bin/amdflang" MPICH_CC="$AFAR/bin/amdclang" MPICH_CXX="$AFAR/bin/amdclang++"
