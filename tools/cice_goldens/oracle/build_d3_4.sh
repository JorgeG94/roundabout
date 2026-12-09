#!/bin/bash
# D3.4 oracle driver build: icepack_step_therm1 is public upstream, so only the driver is compiled and linked
# against the shared objects (obj/); nothing shared is modified.
set -e
cd "$(dirname "$0")"
FC="${FC:-gfortran}"
FLAGS="-O0 -ffp-contract=off -fno-fast-math -g -fbacktrace -ffree-line-length-none -std=gnu -cpp"
mkdir -p obj_d34
rm -f obj_d34/*
$FC $FLAGS -I obj -J obj_d34 -c oracle_d3_4.F90 -o obj_d34/oracle_d3_4.o
$FC $FLAGS $(ls obj/*.o | grep -v oracle_main.o) obj_d34/*.o -o oracle_d3_4
echo built oracle_d3_4
