#!/bin/bash
# one-off gfortran build of the Icepack column physics + oracle (see BUILD_NOTES.md)
set -e
cd "$(dirname "$0")"
FC="${FC:-gfortran}"
FLAGS="-O0 -ffp-contract=off -fno-fast-math -g -fbacktrace -ffree-line-length-none -std=gnu -J obj -I obj"
rm -f obj/*.o obj/*.mod
for f in $(cat compile_order.txt); do
  $FC $FLAGS -cpp -c $f -o obj/$(basename $f .F90).o
done
$FC $FLAGS -cpp -c oracle_main.F90 -o obj/oracle_main.o
$FC $FLAGS obj/*.o -o icepack_oracle
echo built icepack_oracle
