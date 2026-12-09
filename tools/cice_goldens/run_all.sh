#!/bin/bash
# Rebuild the Icepack oracle from upstream and regenerate the ten committed golden includes.
#
#   tools/cice_goldens/run_all.sh <icepack/columnphysics dir> <work dir> [<out dir for the .inc files>]
#
# The work dir is created and filled (oracle sources, objects, executables, out/<set>/*.txt tables); the includes
# land in <out dir> (default <work dir>/inc) under their committed names, so `diff -r` against tests/ shows whether
# the committed tables reproduce byte for byte.  Needs gfortran (override with FC=...), python3, no packages.
# The oracle is Icepack 9a1f3e4 (tools/cice_goldens/oracle/SOURCE_HASH.txt), built -O0 -ffp-contract=off.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
up="$(cd "$1" && pwd)"
mkdir -p "$2"
work="$(cd "$2" && pwd)"
inc="${3:-$work/inc}"
mkdir -p "$inc"
cp "$here"/oracle/* "$work"/
python3 "$work/make_src.py" "$up" "$work/src"
mkdir -p "$work/obj"
(cd "$work" && ./build.sh)
for d in d3_3 d3_4 d4_2 d4_3 d5_2 d5_3 d6_1 d6_2 d7_3; do
  (cd "$work" && ./build_$d.sh)
  for set in icepack cesm; do
    (cd "$work" && "./oracle_$d" "$set" "out/$set")
  done
done
# ridge_itd also tabulates ncat = 1 and 7 (icepack set only)
(cd "$work" && ./oracle_d6_1 icepack out/icepack_n1 1 && ./oracle_d6_1 icepack out/icepack_n7 7)
out="$work/out"
g="$here"
python3 -I "$g/gen_therm1.py"           "$out" "$inc/test_cice_therm1_golden.inc"
python3 -I "$g/gen_thickness_changes.py" "$out" "$inc/test_cice_thickness_changes_golden.inc"
python3 -I "$g/gen_new_ice.py"          "$out" "$inc/test_cice_new_ice_golden.inc"
python3 -I "$g/gen_therm2.py"           "$out" "$inc/test_cice_therm2_golden.inc"
python3 -I "$g/gen_itd_linear.py"       "$out" "$inc/test_cice_itd_linear_golden.inc"
python3 -I "$g/gen_itd_cleanup.py"      "$out" "$inc/test_cice_itd_cleanup_golden.inc"
python3 -I "$g/gen_ridge_itd.py"        "$out" "$inc/test_cice_ridge_itd_golden.inc"
python3 -I "$g/gen_ridge_ice.py"        "$out" "$inc/test_cice_ridge_ice_golden.inc"
python3 -I "$g/gen_radiation.py"        "$out" "$inc/test_cice_radiation_golden.inc"
python3 -I "$g/geom_transcript.py" emit > "$inc/test_cice_remap_geom_golden.inc"
echo "wrote $inc; compare:  diff -r $inc <repo>/tests  (only the *_golden.inc files matter)"
