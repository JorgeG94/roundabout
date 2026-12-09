#!/bin/bash
# D6.2 oracle driver: renamed pristine copy of icepack_mechred with ridge_ice public + the driver; the shared objects are not rebuilt.
set -e
cd "$(dirname "$0")"
FC="${FC:-gfortran}"
FLAGS="-O0 -ffp-contract=off -fno-fast-math -g -fbacktrace -ffree-line-length-none -std=gnu -I obj"
mkdir -p obj_d62
$FC $FLAGS -cpp -J obj_d62 -I obj_d62 -c src/d62_mechred.F90 -o obj_d62/d62_mechred.o
$FC $FLAGS -cpp -J obj_d62 -I obj_d62 -c oracle_d6_2.F90 -o obj_d62/oracle_d6_2.o
$FC $FLAGS $(ls obj/*.o | grep -v oracle_main.o) obj_d62/d62_mechred.o obj_d62/oracle_d6_2.o -o oracle_d6_2
echo built oracle_d6_2
