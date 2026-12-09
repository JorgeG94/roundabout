#!/bin/bash
# D8.1 oracle driver build: icepack_atm_boundary is public upstream, so no renamed copy is needed;
# only the driver is compiled and linked against the shared objects (obj/ minus oracle_main.o).
set -e
cd "$(dirname "$0")"
FC="${FC:-gfortran}"
FLAGS="-O0 -ffp-contract=off -fno-fast-math -g -fbacktrace -ffree-line-length-none -std=gnu -cpp"
mkdir -p obj_d7_3
$FC $FLAGS -I obj -J obj_d7_3 -c oracle_d7_3.F90 -o obj_d7_3/oracle_d7_3.o
$FC $FLAGS $(ls obj/*.o | grep -v oracle_main.o) obj_d7_3/*.o -o oracle_d7_3
echo built oracle_d7_3
