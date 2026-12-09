# CICE6 port: golden-table generators

The `tests/test_cice_*_golden.inc` tables are reference numbers from the upstream Icepack column physics
(9a1f3e4, `oracle/SOURCE_HASH.txt`) compiled `-O0 -ffp-contract=off`, plus one stdlib Python transcript. This
directory regenerates all ten from scratch; nothing in it is needed to build or run the test suite.

```
tools/cice_goldens/run_all.sh <icepack/columnphysics dir> <work dir> [<inc out dir>]
diff -r <work dir>/inc tests      # only the *_golden.inc files matter
```

Needs gfortran (`FC=...` overrides), python3 and the standard library only. The run builds the oracle
(`oracle/make_src.py` copies the upstream tree and makes the renamed per-driver copies, whose only edits are a
module-name suffix and a longer `public` list), runs each driver for the `icepack` and `cesm` constant sets, then
converts the tables. **All ten includes reproduce the committed files byte for byte** (checked when this was
committed, gfortran 15.1).

| golden | oracle driver | converter |
|---|---|---|
| `test_cice_therm1_golden.inc` | `oracle_d3_4.F90` | `gen_therm1.py` |
| `test_cice_thickness_changes_golden.inc` | `oracle_d3_3.F90` | `gen_thickness_changes.py` |
| `test_cice_new_ice_golden.inc` | `oracle_d4_2.F90` | `gen_new_ice.py` |
| `test_cice_therm2_golden.inc` | `oracle_d4_3.F90` | `gen_therm2.py` |
| `test_cice_itd_linear_golden.inc` | `oracle_d5_2.F90` | `gen_itd_linear.py` |
| `test_cice_itd_cleanup_golden.inc` | `oracle_d5_3.F90` | `gen_itd_cleanup.py` |
| `test_cice_ridge_itd_golden.inc` | `oracle_d6_1.F90` (ncat 5, 1, 7) | `gen_ridge_itd.py` |
| `test_cice_ridge_ice_golden.inc` | `oracle_d6_2.F90` | `gen_ridge_ice.py` |
| `test_cice_radiation_golden.inc` | `oracle_d7_3.F90` | `gen_radiation.py` |
| `test_cice_remap_geom_golden.inc` | none (pure Python) | `geom_transcript.py emit` |

`oracle/oracle_main.F90` is the shared table driver (constant sets, the `compile_order.txt` build order).

Not covered here: the inline tables inside `test_cice_golden*.F90`, `test_cice_lateral_melt.F90`,
`test_cice_shortwave.F90`, `test_cice_itd_params.F90` and `test_cice_basal_heat.F90` come from the other oracle
drivers (`oracle_d2_2`, `d2_3`, `d3_1`, `d3_2`, `d4_1`, `d5_1`, `d8_1`), whose converters were interactive scratch
and were not kept; those drivers are not committed either. Add a driver + converter here before regenerating one.
