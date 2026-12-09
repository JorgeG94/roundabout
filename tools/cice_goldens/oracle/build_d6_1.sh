#!/bin/bash
# D6.1 oracle driver: links the already-built Icepack objects (does not rebuild them)
set -e
cd "$(dirname "$0")"
FC="${FC:-gfortran}"
FLAGS="-O0 -ffp-contract=off -fno-fast-math -g -fbacktrace -ffree-line-length-none -std=gnu -I obj"
mkdir -p obj_d61
$FC $FLAGS -cpp -J obj_d61 -I obj_d61 -c src/d61_mechred.F90 -o obj_d61/d61_mechred.o
$FC $FLAGS -cpp -J obj_d61 -I obj_d61 -c oracle_d6_1.F90 -o obj_d61/oracle_d6_1.o
$FC $FLAGS $(ls obj/*.o | grep -v oracle_main.o) obj_d61/d61_mechred.o obj_d61/oracle_d6_1.o -o oracle_d6_1
echo built oracle_d6_1
