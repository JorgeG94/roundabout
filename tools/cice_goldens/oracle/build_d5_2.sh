#!/bin/bash
# D5.2 oracle driver build: renamed copy of therm_itd (module icepack_therm_itd_d52) with linear_itd made public;
# compiled into obj_d5_2/, shared objects untouched.
set -e
cd "$(dirname "$0")"
FC="${FC:-gfortran}"
FLAGS="-O0 -ffp-contract=off -fno-fast-math -g -fbacktrace -ffree-line-length-none -std=gnu -cpp"
mkdir -p obj_d5_2
rm -f obj_d5_2/*
$FC $FLAGS -I obj -J obj_d5_2 -c src/d52_itd.F90 -o obj_d5_2/d52_itd.o
$FC $FLAGS -I obj -J obj_d5_2 -c src/d52_therm_itd.F90 -o obj_d5_2/d52_therm_itd.o
$FC $FLAGS -I obj -I obj_d5_2 -J obj_d5_2 -c oracle_d5_2.F90 -o obj_d5_2/oracle_d5_2.o
$FC $FLAGS $(ls obj/*.o | grep -v oracle_main.o) obj_d5_2/*.o -o oracle_d5_2
echo built oracle_d5_2
