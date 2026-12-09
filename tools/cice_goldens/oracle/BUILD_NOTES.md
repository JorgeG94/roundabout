# Icepack oracle: build notes

Source: copy of `<CICE>/icepack/columnphysics/*.F90` (now produced by `make_src.py`) (Icepack 9a1f3e4, see SOURCE_HASH.txt) in `src/`.
Only edit made to the copy: `icepack_shortwave.F90` public list gets `compute_albedos, absorbed_solar`
(they are private upstream). The upstream tree is untouched. Nothing from roundabout is built or linked.

Compiler: GNU Fortran (GCC) 15.1.0, `gfortran`.
Flags: `-O0 -ffp-contract=off -fno-fast-math -g -fbacktrace -ffree-line-length-none -std=gnu -cpp -J obj -I obj`.
(No `-fdefault-real-8`: Icepack's `dbl_kind` is real64 already. No CESMCOUPLED/-D defines.)

Whole columnphysics builds (no subset needed). Compile order = `compile_order.txt` (topological sort from `topo.py`):
kinds, warnings, parameters, tracers, zbgc_shared, aerosol, age, algae, atmo, mushy_physics, brine, firstyear, flux, fsd,
therm_shared, itd, mechred, ocean, orbital, shortwave_data, shortwave, snow, isotope, zbgc, therm_itd, meltpond_lvl,
meltpond_sealvl, meltpond_topo, therm_bl99, therm_mushy, therm_vertical, wavefracspec, intfc, then `oracle_main.F90`.

## Run
    ./build.sh                                  # rebuilds obj/ and ./icepack_oracle (~1 min)
    ./icepack_oracle icepack out/icepack        # upstream code defaults (+ tfrz_option='linear_salt')
    ./icepack_oracle cesm    out/cesm           # CESMCOUPLED constants set
Output is bit-reproducible run to run (checked). Values are `es24.16e3` = 17 significant digits (round-trips a double).

## Constant sets
- `icepack`: `icepack_init_parameters(tfrz_option_in='linear_salt')`, everything else = Icepack defaults.
- `cesm`: the override block of `cicecore/drivers/nuopc/cmeps/ice_comp_nuopc.F90` under `#ifdef CESMCOUPLED`
  (rhoi 917, rhow 1026, cp_ice 2117.27, cp_ocn 3996, g 9.80616, Lsub=3.337e5+2.501e6, Lvap 2.501e6, sigma 5.67e-8,
  Tocnfrz -34*0.054, snowpatch 0.005, ice_ref_salinity 4, zvir from Rgas/mw, ...). The `SHR_CONST_*` numeric values
  are NOT in the CICE tree; they were read from an old CAM `shr_const_mod.F90` copy at
  an old CAM `shr_const_mod.F90` copy. Verify against the CESM/CMEPS
  version ACCESS-NRI builds with when that is available. `constants.txt` shows the resulting values per set.
  Differences visible: cp_ice, cp_ocn, Lfresh, Lsub, snowpatch, Tocnfrz (rhoi/rhos/Tffresh etc. agree).
  NOTE snowpatch 0.005 in CESM vs 0.02 upstream changes `asnow` and so the shortwave tables.

## Tables (out/<set>/, first line = `# constants_set=... <routine arguments>`)
- `constants.txt`: constants as Icepack holds them after init.
- `itd_bounds.txt`: `icepack_init_itd`, ncat=5, kcatbound -1..3 with kitd=1 (top bound 999.9); plus kcatbound=0 with kitd=0.
- `freezing.txt`: `icepack_sea_freezing_temperature` (linear_salt) and `icepack_liquidus_temperature` vs S.
- `salinity_profile.txt`: `icepack_init_salinity`, nilyr=4 (saltmax 3.2, min_salin 0.1; k=5 = base); `salinity_profile_fn.txt`: raw `icepack_salinity_profile(zn)`.
- `enthalpy_ice.txt`: forward BL99 qin(T,S) (formula of `icepack_init_enthalpy`, transcribed in the oracle, since Icepack has no standalone forward function) and the inverse `icepack_ice_temperature`.
- `enthalpy_snow.txt`: forward qsn(T) (same origin) and inverse `icepack_snow_temperature`.
- `shortwave_ccsm3.txt`: `compute_albedos` + `absorbed_solar`; grid of aicen {1,0.5} x hi x hs x Tsfc x 3 flux sets x 2 albedo
  parameter sets (om3 0.86/0.44/0.98/0.70/ahmax 0.1; upstream 0.78/0.36/0.98/0.70/0.3). Snow albedos for hs<=puny are undefined
  upstream (intent(out) never set); the oracle prints the -999 sentinel (not a reference value).

## Add a table
Write `subroutine table_xxx` in `oracle_main.F90` using `open_table(name, header)` and `f(x)` for formatting; call it in the
main body after `table_shortwave`; `./build.sh`; run both sets. A routine that is private upstream: add it to the `public`
list of the copy in `src/` (document it above). Column dimensions come from `icepack_init_tracer_sizes` in `init_constants`
(ncat=5, nilyr=4, nslyr=1); other parameters via `icepack_init_parameters(..._in=...)`.
- D5.1: `icepack_therm_itd.F90` copy public list gets `fit_line` (private upstream); tables itd_fit_line.txt, itd_aggregate.txt (table_itd_d51).
- D5.1: own driver oracle_d5_1.F90 + build_d5_1.sh -> out/<set>/itd_aggregate_chk.txt (adds input checksum).
- D2.2: oracle_d2_2.F90 + build_d2_2.sh (own driver). Upstream conductivity / get_matrix_elements_calc_Tsfc / tridiag_solver (private in bl99) and init_vertical_profile (private in therm_vertical) are made public in RENAMED COPIES src/d22_therm_bl99.F90 / src/d22_therm_vertical.F90 (module names *_d22, compiled into obj_d22/); the shared objects in obj/ were not touched. Tables out/<set>/d22_*.txt.
- D6.1: icepack_mechred.F90 copied to src/d61_mechred.F90 (module icepack_mechred_d61, compiled into obj_d61/) with ridge_itd and asum_ridging made public; shared objects untouched. oracle_d6_1.F90 + build_d6_1.sh -> out/<set>/d61_{params,inputs,ridge,strength}.txt
- D3.2: src/d32_therm_vertical.F90 = renamed copy (module icepack_therm_vertical_d32) with freeboard, update_state_vthermo public and d32_relayer added (verbatim copy of the relayering block of thickness_changes, snwgrain branch removed); oracle_d3_2.F90 + build_d3_2.sh -> out/<set>/d32_*.txt; shared objects untouched.
- D8.1: oracle_d8_1.F90 + build_d8_1.sh (own driver, calls public icepack_atm_boundary; no private copy needed) -> out/<set>/d8_atmo.txt (64 cases)
- D2.2 fix round: cond_cols/matrix tables now include nilyr=7 (oracle_d2_2.F90).
D2.3: oracle_d2_3.F90 + build_d2_3.sh in icepack_oracle; tables d23_temp_changes.txt / d23_noconv.txt
- D3.3: src/d33_therm_vertical.F90 = renamed copy (module icepack_therm_vertical_d33) of the PRISTINE icepack_therm_vertical with thickness_changes and conservation_check_vthermo public (no body edits); oracle_d3_3.F90 + build_d3_3.sh -> out/<set>/d33_*.txt; shared objects untouched.
- D3.1: src/d31_therm_vertical.F90 = renamed copy (module icepack_therm_vertical_d31) of the PRISTINE icepack_therm_vertical with frzmlt_bottom_lateral public (no body edits); oracle_d3_1.F90 + build_d3_1.sh -> out/<set>/d31_basal.txt; shared objects untouched.
- D5.2: src/d52_therm_itd.F90 = renamed copy (module icepack_therm_itd_d52) of the PRISTINE icepack_therm_itd with linear_itd public (no body edits); oracle_d5_2.F90 + build_d5_2.sh -> out/<set>/d52_linear_itd.txt, d52_bounds.txt; shared objects untouched.
- D4.2: src/d42_therm_itd.F90 = renamed copy (module icepack_therm_itd_d42) of the PRISTINE icepack_therm_itd with add_new_ice public (no body edits); oracle_d4_2.F90 + build_d4_2.sh -> out/<set>/d42_new_ice.txt; shared objects untouched.
- D5.2 fix round: src/d52_itd.F90 = renamed copy (module icepack_itd_d52) of the PRISTINE icepack_itd with rebin public; oracle_d5_2 also writes out/<set>/d52_rebin.txt (upstream rebin applied to the linear_itd output).
- D6.2: src/d62_mechred.F90 = renamed PRISTINE copy (module icepack_mechred_d62) with ridge_ice added to the public list (no body edits); oracle_d6_2.F90 + build_d6_2.sh -> out/<set>/d62_ridge.txt; shared objects untouched.
- D4.3: oracle_d4_3.F90 + build_d4_3.sh (own driver; icepack_step_therm2 is public in icepack_therm_itd, shared objects unchanged) -> out/<set>/d43_therm2.txt (44 cases per set)
