#!/bin/bash
# D5.3 oracle driver build: uses the shared icepack objects unchanged (icepack_step_therm2 is public in icepack_therm_itd).
set -e
cd "$(dirname "$0")"
FC="${FC:-gfortran}"
FLAGS="-O0 -ffp-contract=off -fno-fast-math -g -fbacktrace -ffree-line-length-none -std=gnu -cpp"
mkdir -p obj_d4_3
rm -f obj_d4_3/*
$FC $FLAGS -I obj -J obj_d4_3 -c oracle_d4_3.F90 -o obj_d4_3/oracle_d4_3.o
$FC $FLAGS $(ls obj/*.o | grep -v oracle_main.o) obj_d4_3/*.o -o oracle_d4_3
echo built oracle_d4_3
