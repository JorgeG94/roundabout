#!/bin/bash
# D3.3 oracle driver build: renamed copy of therm_vertical (module icepack_therm_vertical_d33) with
# thickness_changes and conservation_check_vthermo made public; compiled into obj_d33/, shared objects untouched.
set -e
cd "$(dirname "$0")"
FC="${FC:-gfortran}"
FLAGS="-O0 -ffp-contract=off -fno-fast-math -g -fbacktrace -ffree-line-length-none -std=gnu -cpp"
mkdir -p obj_d33
rm -f obj_d33/*
$FC $FLAGS -I obj -J obj_d33 -c src/d33_therm_vertical.F90 -o obj_d33/d33_therm_vertical.o
$FC $FLAGS -I obj -I obj_d33 -J obj_d33 -c oracle_d3_3.F90 -o obj_d33/oracle_d3_3.o
$FC $FLAGS $(ls obj/*.o | grep -v oracle_main.o) obj_d33/*.o -o oracle_d3_3
echo built oracle_d3_3
