# Run the WOMBAT-lite biogeochemistry

A recipe for switching on `[ocean.wombatlite]` in an existing ocean input. The
model itself (equations, parameters, the differences from ACCESS-OM3, the
limits) is in the manual chapter
[`rdb_docs/source/biogeochemistry.rst`](../../rdb_docs/source/biogeochemistry.rst);
every knob and its default is in
[`docs/generated_nml_knobs.md`](../generated_nml_knobs.md) under
`[ocean.wombatlite]`; the per-module detail is in the `!!` docstrings of
`src/bgc/`. A complete global input is
`validation_examples/ocean/global_1deg/global_1deg_ice_om3_wombatlite.toml`
(section 10 of that directory's README).

Everything is off by default, and an input without `enable = true` stays
bit-identical.

## 1. Check the host physics first

The source step rides the thermo cadence and reads the boundary-layer depth and
the net shortwave, so before any BGC knob the input needs:

- `[ocean.bt] split_scheme = "pred_corr"` on the split solver (`n_inner >= 1`
  or derived). `ssp_rk2`, `rk3`, `ab3` and the unsplit solver are refused.
- `[ocean.thermo] enable_thermodynamics = true` and
  `sw_source = "q_sw"`, with `[ocean.forcing] enable_components = true`.
- A boundary-layer depth: `[ocean.epbl] enable = true`, or
  `[ocean.vmix] use_kpp = true` with `use_closure = true`.
- No ice-shelf cavity (`[ocean.cavity_dyn] enable` is refused).

The step runs once per thermo interval, `dt_fixed * [time] dt_therm_ratio`.
With `dt_therm_ratio > 1` and `[ocean.thermo] diabatic_first = false` (the OM3
order) it runs at the end of the interval; otherwise in the `pred_corr`
corrector stage of the thermo step.

## 2. Switch it on in stages

Add one stage at a time and run `rdb --validate-only case.toml` after each: it
runs every configure-time check without stepping, exits 0 when the input is
accepted and 3 when it is refused, and logs each reason.

| Stage | Adds | Needs |
|---|---|---|
| `enable = true` | The 13 tracers, transported and mixed, no sources | nothing |
| `sources = true` | Light, carbonate chemistry, the ecosystem, the dissolved-iron floor | `enable`, section 1, and a positive `ic_uniform_dic` and `ic_uniform_alk` with `ic_source = "uniform"` |
| `sinking = true` | Sinking detritus, detrital iron and CaCO3; the sediment and burial | `sources` |
| `gas_exchange = true` | Air-sea CO2 into `dic`, O2 into `o2` | `sources`, `[ocean.bulk_flux] enable` (wind, ice, sea-level pressure) |
| `runoff_loads = true` | `no3`, `det`, `dic`, `alk` in liquid runoff at `runoff_*` | `sources`, `[ocean.forcing] freshwater = "mass"`, an `[ocean.dataovr]` `lrunoff` file ([prepare_runoff_file.md](prepare_runoff_file.md)) |
| `virtual_flux = true` | Virtual `no3`, `dic`, `alk` fluxes from the salinity restoring | `sources`, `[ocean.restore] sss_file` with salt restoring and `piston_s > 0`, `sal_global > 0` |
| `dust_file = "..."` | Dust iron into `fe` | `sources`, a NetCDF build |
| `co2_file = "..."` | An atmospheric CO2 series in place of `xco2` | `gas_exchange`, `[time] start_date`, a NetCDF build |

With `gas_exchange` on, set `xco2` (mol mol-1, default 2.843e-4) to the
atmosphere of your period, and `pa_per_atm = 102500` if you want OM3's
pressure conversion rather than the standard atmosphere.

## 3. Initial condition

There is no file initial condition yet. The choices are:

- `ic_source = "uniform"` (the default): every layer gets `ic_uniform_<tracer>`
  (mol kg-1), and with `sinking` every wet column's sediment gets
  `ic_uniform_{det,detfe,caco3}_sediment` (mol m-2). All default to 0. Set
  `ic_uniform_dic` and `ic_uniform_alk` (refused otherwise: the carbonate solve
  needs them), and seed `phy`, `pchl`, `phyfe`, `zoo` and `zoofe` too: growth
  is proportional to the phytoplankton and grazing to the zooplankton, so a pool
  that starts at zero stays at zero. The global example's values are a workable
  start.
- `ic_source = "salinity"` or `"temperature"`: a copy of that field in every
  tracer. It is a transport check (with `sources` off the tracer stays bitwise
  equal to its source field), not a chemical state.

```toml
[ocean.wombatlite]
enable           = true
sources          = true
sinking          = true
gas_exchange     = true
xco2             = 3.15e-4
ic_source        = "uniform"
ic_uniform_no3   = 3.0e-5
ic_uniform_phy   = 3.0e-7
ic_uniform_phyfe = 3.0e-12
ic_uniform_pchl  = 3.0e-9
ic_uniform_zoo   = 2.0e-7
ic_uniform_zoofe = 2.0e-12
ic_uniform_o2    = 2.0e-4
ic_uniform_dic   = 2.25e-3
ic_uniform_alk   = 2.4e-3
ic_uniform_fe    = 5.0e-10
ic_uniform_det_sediment   = 0.5
ic_uniform_detfe_sediment = 1.0e-5
ic_uniform_caco3_sediment = 0.3
```

## 4. Input files

### `co2_file`

A NetCDF file holding one 1-D series:

- the variable `co2_var` (default `co2`), one dimension, the time dimension;
- its time coordinate: the variable named like that dimension, else a variable
  `time` on the same dimension; strictly increasing, with a CF `units`
  attribute `<seconds|minutes|hours|days> since <date>`;
- a `calendar` attribute that is absent (the CF default), `gregorian`,
  `standard` or `proleptic_gregorian`; any other is refused.

The values are multiplied by `co2_scale` (default 1e-6, for ppm; use 1 for a
file already in mol mol-1), and a record outside 10 to 10 000 ppm after that is
refused, which catches a wrong `co2_scale`. The records may be stamped anywhere
in the year: the series is interpolated linearly in absolute time, at the middle
of the forcing window each source call consumes. The run span `[0, t_end]`
seconds since `[time] start_date` must lie inside the table, unless
`co2_oor = "hold"`, which holds the end values. The file is read once, on the
host, at configure.

### `dust_file`

A 2-D field on the model grid, with no horizontal interpolation, read by the
same reader as the `[ocean.dataovr]` fields:

- the variable `dust_var` (default `SFe`): the soluble iron flux in
  mol Fe m-2 s-1, positive into the ocean, for example the monthly climatology
  of Hamilton et al. (2020) remapped to the model grid;
- one year of records with a CF time `units` attribute. Every stamp is mapped
  onto a 365-day year through the reference date (a Gregorian or a
  `noleap`/`365_day` calendar), so "days since 2001-07-01" or a leap-year file
  works. More than one year of records, or no units, is refused.

With `[time] start_date` the climatology is read calendar-year cyclic, month by
month (only February of a leap year is stretched); without it, as a plain
365-day cycle. Values on land are never read. `dust_factor` is the NET
multiplier (+1 deposits +SFe; OM3's table says -1.0, which cancels its
framework's own sign). `dust_under_ice = "open_water"` weights the deposit by
the open-water fraction and needs the bulk forcing; the default `"full"` is OM3's.

## 5. Diagnostics

The 13 tracers are canonical: they are written by default, and naming one in
`[ocean.diag] diags` sets its operation, cadence or grid (`no3:mean`,
`dic:z`) or drops it (`no3:off`). The 32 other OM3 fields (`npp3d`, `pco2`,
`dic_stf`, `zeuphot`, `det_sediment`, ...) are written only when named, and
naming one whose stage is off is refused at configure. The table of names,
units and stages is in [`docs/REFERENCE.md`](../REFERENCE.md) ("WOMBAT-lite
diagnostics") and in the manual's
[`diagnostics.rst`](../../rdb_docs/source/diagnostics.rst). Requesting none of
the process rates costs nothing. With `dt_therm_ratio > 1`, a `:mean` window
that holds the first thermo interval after a cold start or a restart averages
zeros for the steps before the first source call.

The output files are Roundabout's own (one per rank, layers bottom-up, no `zl`
or `e`), so an OM3 evaluation script needs a merge
([`tools/merge_output.py`](../../tools/merge_output.py)), a flip of the vertical
axis and a rename first.

## 6. Restarts

The 13 tracers are restart fields of the tracer registry, so a restart file
must come from a run with the same tracer set: the file's tracer count is
checked, and switching `enable` on or off across a restart is refused. With
`sinking` the three sediment pools are required restart entries; the burial and
iron-floor ledgers and the gas, runoff and dust window means are optional (a
file without them starts an empty window), and with them a checkpoint inside a
thermo interval resumes bit for bit
(`restart_engine_bit_exact_wombatlite_*`).

## 7. Several ranks

No WOMBAT-lite setting is refused on more than one rank, and a decomposed run
equals the one-rank run bit for bit (the `wl_*` cases of
`tests/mpi/test_ocean_decomp_bitid_mpi`, tripolar fold included).
`co2_file`, `dust_under_ice = "open_water"` and `carbonate_ts = "convert"` are
in no decomposition case. A failed carbonate solve, sediment solve or
non-finite gas or dust flux on any rank stops every rank in the same interval.
No GPU result for the full package is recorded; run the unit tests
(`ctest -R wombatlite`, no `-j`) on your GPU build before relying on it.

## 8. Before a long run

1. `rdb --validate-only case.toml` is accepted.
2. A few thermo intervals run finite; the console line does not include the BGC
   tracers (they are outside the budget ledger), so look at the diagnostics.
3. For a carbon budget, `dic_stf` already holds the air-sea flux plus the runoff
   load of `dic` and the virtual flux; the detritus load is not in it.
