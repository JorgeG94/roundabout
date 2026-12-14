#
# caliper: LLNL Caliper, the optional profiling backend of RDB_ENABLE_CALIPER
# (src/core/rdb_profiler.F90 forwards every profiler region to it).
#
# Find-or-fetch, in that order:
#
# 1. An INSTALLED Caliper (its CMake config package), located the usual way:
#    caliper_DIR, caliper_ROOT, CMAKE_PREFIX_PATH. Skipped when
#    FETCHCONTENT_TRY_FIND_PACKAGE_MODE is NEVER, FetchContent's own switch for
#    "always build the dependency".
# 2. Otherwise Caliper is fetched (tag below) and built as a subproject. The
#    standard FETCHCONTENT_SOURCE_DIR_CALIPER override points it at a local
#    checkout instead (no network).
#
# Either way the consumer links the `caliper` target, whose include dirs carry
# the Fortran module directory (caliper_mod.mod): installed,
# <prefix>/include/caliper/fortran; fetched, ${caliper_BINARY_DIR}/fortran.
#
# The fetched build is configured for rdb and keeps its settings to itself:
# every Caliper option is a NORMAL variable set inside a function, which
# Caliper's option() calls honour (CMP0077) without writing a cache entry, so
# nothing -- BUILD_SHARED_LIBS above all, which Caliper's option() would
# otherwise cache ON -- leaks into rdb's own libraries or into a later
# dependency. The options rdb leaves alone are cached as CALIPER_<name>
# (CALIPER_OPTION_PREFIX), e.g. -DCALIPER_WITH_PAPI=ON. libcaliper is built
# SHARED: it is C++, and a shared library carries its own C++ runtime and CUPTI
# dependencies, so rdb's Fortran link line needs neither.
#
# Sets CALIPER_RDB_MODE ("found" | "fetched") and CALIPER_RDB_SUMMARY (the
# "Caliper:" line of the configure summary).

set(_rdb_caliper_url "https://github.com/LLNL/Caliper")
set(_rdb_caliper_rev "v2.16.0")

# Cray MPICH: FindMPI cannot introspect the `cc` compiler wrapper (it neither
# shows nor links like an MPI wrapper), so Caliper's find_package(MPI) fails for
# C ("missing: MPI_C_LIB_NAMES MPI_C_HEADER_DIR"). When the C binding is not
# found on its own, a user gave no hint, and the Cray PE defines CRAY_MPICH_DIR
# (already the per-compiler directory of the loaded PrgEnv), point FindMPI at
# that library and header by hand. Runs in the fetch function's scope; only the
# cached hints it writes outlive it, and the subproject's FindMPI reads them.
function(_rdb_caliper_cray_mpi_hints)
  if(NOT DEFINED ENV{CRAY_MPICH_DIR})
    return()
  endif()
  if(MPI_C_LIB_NAMES OR MPI_C_HEADER_DIR)
    return() # the user's hints, left alone
  endif()
  find_package(MPI QUIET COMPONENTS C)
  if(MPI_C_FOUND)
    return()
  endif()
  set(_dir "$ENV{CRAY_MPICH_DIR}")
  find_library(
    _rdb_cray_libmpi
    NAMES mpi mpich mpi_nvidia mpi_cray mpi_gnu mpi_intel
    PATHS "${_dir}/lib"
    NO_DEFAULT_PATH NO_CACHE)
  if(NOT _rdb_cray_libmpi OR NOT EXISTS "${_dir}/include/mpi.h")
    message(
      STATUS
        "Caliper: CRAY_MPICH_DIR=${_dir} has no libmpi / include/mpi.h; "
        "pass MPI_C_HEADER_DIR / MPI_C_LIB_NAMES / MPI_<name>_LIBRARY by hand")
    return()
  endif()
  # Name the library after the real file (libmpi.so -> libmpi_nvidia.so on the
  # NVIDIA PE): the name FindMPI itself gives it when it introspects the `ftn`
  # wrapper for rdb's Fortran binding, so the two runs agree on
  # MPI_<name>_LIBRARY.
  file(REAL_PATH "${_rdb_cray_libmpi}" _real)
  get_filename_component(_name "${_real}" NAME)
  string(REGEX REPLACE "^lib" "" _name "${_name}")
  string(REGEX REPLACE "\\.(so|a)(\\..*)?$" "" _name "${_name}")
  # Link the unversioned name when the PE ships one (libmpi_nvidia.so).
  if(EXISTS "${_dir}/lib/lib${_name}.so")
    set(_real "${_dir}/lib/lib${_name}.so")
  endif()
  set(MPI_C_HEADER_DIR
      "${_dir}/include"
      CACHE PATH "MPI C header directory (derived from CRAY_MPICH_DIR)" FORCE)
  set(MPI_C_LIB_NAMES
      "${_name}"
      CACHE STRING "MPI C library names (derived from CRAY_MPICH_DIR)" FORCE)
  set(MPI_${_name}_LIBRARY
      "${_real}"
      CACHE FILEPATH "MPI C library (derived from CRAY_MPICH_DIR)" FORCE)
  message(STATUS "Caliper: Cray MPICH C binding from CRAY_MPICH_DIR: ${_real}")
endfunction()

# A function, so the Caliper options below stay in its scope.
function(_rdb_fetch_caliper)
  # Caliper's own switches are generic (WITH_MPI, BUILD_TESTING, ...); with
  # CALIPER_OPTION_PREFIX they are read as CALIPER_<name>, so the ones left at
  # Caliper's default land in the cache under that prefix instead of as bare
  # WITH_* entries.
  set(CALIPER_OPTION_PREFIX ON)
  set(BUILD_SHARED_LIBS ON)
  set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)
  set(CALIPER_BUILD_TESTING OFF)
  set(CALIPER_BUILD_DOCS OFF)
  set(CALIPER_WITH_TOOLS OFF)
  set(CALIPER_WITH_PYTHON_BINDINGS OFF)
  set(CALIPER_WITH_FORTRAN ON)
  # rdb installs nothing of Caliper's but the library itself (if anything).
  set(CALIPER_INSTALL_CONFIG OFF)
  set(CALIPER_INSTALL_HEADERS OFF)

  if(RDB_ENABLE_MPI)
    set(CALIPER_WITH_MPI ON)
    _rdb_caliper_cray_mpi_hints()
  else()
    set(CALIPER_WITH_MPI OFF)
  endif()

  # CUPTI (CUDA activity per region) and NVTX forwarding only on the NVHPC GPU
  # build; Caliper finds them through find_package(CUDAToolkit).
  if(RDB_ENABLE_GPU AND CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    set(CALIPER_WITH_CUPTI ON)
    set(CALIPER_WITH_NVTX ON)
    # NVHPC ships the CUDA toolkit inside the SDK (<sdk>/cuda/<ver>), and its
    # `nvcc` is a driver in <sdk>/compilers/bin, so FindCUDAToolkit can land on
    # a layout without CUPTI (extras/CUPTI). Unless the user named a toolkit,
    # take the one the SDK modules export, else the newest one next to the
    # compiler.
    if(NOT DEFINED CUDAToolkit_ROOT AND NOT DEFINED ENV{CUDAToolkit_ROOT})
      set(_cuda "")
      foreach(_env NVHPC_CUDA_HOME CUDA_HOME)
        if(NOT _cuda
           AND DEFINED ENV{${_env}}
           AND EXISTS "$ENV{${_env}}/extras/CUPTI")
          set(_cuda "$ENV{${_env}}")
        endif()
      endforeach()
      if(NOT _cuda)
        find_program(_rdb_nvfortran nvfortran NO_CACHE)
        if(_rdb_nvfortran)
          file(REAL_PATH "${_rdb_nvfortran}" _nvf)
          get_filename_component(_sdk "${_nvf}" DIRECTORY) # compilers/bin
          get_filename_component(_sdk "${_sdk}" DIRECTORY) # compilers
          get_filename_component(_sdk "${_sdk}" DIRECTORY) # <sdk>
          file(
            GLOB _vers
            LIST_DIRECTORIES true
            "${_sdk}/cuda/*/extras/CUPTI")
          if(_vers)
            list(
              SORT _vers
              COMPARE NATURAL
              ORDER DESCENDING)
            list(GET _vers 0 _cuda)
            get_filename_component(_cuda "${_cuda}" DIRECTORY)
            get_filename_component(_cuda "${_cuda}" DIRECTORY)
          endif()
        endif()
      endif()
      if(_cuda)
        set(CUDAToolkit_ROOT "${_cuda}")
        message(STATUS "Caliper: CUDA toolkit for CUPTI: ${_cuda}")
      endif()
    endif()
  else()
    set(CALIPER_WITH_CUPTI OFF)
    set(CALIPER_WITH_NVTX OFF)
  endif()

  include("${CMAKE_CURRENT_LIST_DIR}/sample_utils.cmake")
  my_fetch_package("caliper" "${_rdb_caliper_url}" "${_rdb_caliper_rev}")
endfunction()

if(NOT FETCHCONTENT_TRY_FIND_PACKAGE_MODE STREQUAL "NEVER")
  find_package(caliper CONFIG QUIET)
endif()

if(caliper_FOUND AND TARGET caliper)
  set(CALIPER_RDB_MODE "found")
  set(CALIPER_RDB_SUMMARY "found at ${caliper_DIR}")
else()
  if(FETCHCONTENT_SOURCE_DIR_CALIPER)
    set(_rdb_caliper_from "${FETCHCONTENT_SOURCE_DIR_CALIPER}")
  else()
    set(_rdb_caliper_from "${_rdb_caliper_url}")
  endif()
  # Caliper is C++ (project(caliper C CXX)). Both languages are enabled HERE, in
  # the consumer's scope, not only inside the subproject: the `caliper` target
  # exports `cxx_std_11` as a PUBLIC compile feature, which CMake can only
  # resolve for rdb's own targets with CXX enabled at the top ("No known
  # features for CXX compiler"); C also serves the FindMPI probe above. Pass
  # CMAKE_CXX_COMPILER to pick the C++ compiler (e.g. the Cray `CC` wrapper).
  enable_language(C)
  enable_language(CXX)
  _rdb_fetch_caliper()
  set(CALIPER_RDB_MODE "fetched")
  set(CALIPER_RDB_SUMMARY
      "building ${_rdb_caliper_rev} from ${_rdb_caliper_from}")
  unset(_rdb_caliper_from)
  # find_package() contract
  set(caliper_FOUND TRUE)
endif()

if(NOT TARGET caliper)
  message(FATAL_ERROR "Caliper: no `caliper` target after find/fetch")
endif()

unset(_rdb_caliper_url)
unset(_rdb_caliper_rev)
