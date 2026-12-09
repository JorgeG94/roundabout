#!/bin/bash
# D5.3 oracle driver build: uses the shared icepack objects unchanged (cleanup_itd is public in icepack_itd).
set -e
cd "$(dirname "$0")"
FC="${FC:-gfortran}"
FLAGS="-O0 -ffp-contract=off -fno-fast-math -g -fbacktrace -ffree-line-length-none -std=gnu -cpp"
mkdir -p obj_d5_3
rm -f obj_d5_3/*
$FC $FLAGS -I obj -J obj_d5_3 -c oracle_d5_3.F90 -o obj_d5_3/oracle_d5_3.o
$FC $FLAGS $(ls obj/*.o | grep -v oracle_main.o) obj_d5_3/*.o -o oracle_d5_3
echo built oracle_d5_3
