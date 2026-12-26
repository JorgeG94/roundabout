# Preparing the reference fluxes of `[ocean.atm_slab]`

With `flux_reference = "file"` the slab atmosphere receives the surface fluxes *minus*
a reference flux, so only the difference from the reference pushes it off the file air.
The reference is what the same model does under the prescribed atmosphere, so it comes
from a paired run. What the option does is in the headers of
`src/core/ocean/forcing/rdb_atm_slab.F90` and `rdb_atm_slab_input.F90`; the knobs are in
[`../generated_nml_knobs.md`](../generated_nml_knobs.md).

## 1. The paired run

Take the input of the run you want and change only this:

```toml
[ocean.atm_slab]
enable = true
relax_time = 0.0          # the slab is held at the file air: the prescribed atmosphere

[ocean.diag]
diags = "aslab_shf:1d:mean aslab_evap:1d:mean"      # or :monthly:mean
```

`relax_time = 0` gives the ocean and the ice of a run without the slab bit for bit,
and the slab still reports the fluxes it received. Keep `:mean`: an instantaneous
value is not a reference. Both diagnostics are the full fluxes, positive upward, per
cell area over water and ice together, also in a run that has a reference.

The paired run must cover the run that will use the file, or at least one full year
for `"cyclic"`.

## 2. Diagnostics to a reference file

The model writes one file per rank, with ghost cells and a time axis that carries no
date. `tools/slab_reference_from_diag.f90` turns them into one dated file:

```bash
gfortran -O2 $(nf-config --fflags) -o slab_reference_from_diag \
    tools/slab_reference_from_diag.f90 $(nf-config --flibs)
ls output/ocean_diag*_rank_*.nc > files.txt        # every rank, every resumed segment
./slab_reference_from_diag files.txt INPUT/slab_ref.nc
./slab_reference_from_diag --selftest              # synthetic files, no data needed
```

The build of the unit tests compiles it too (`build_*/tests/slab_reference_from_diag`).
A run on one rank does not record its ghost width: add `--nghost N` with `[grid] nghost`.
The tool stops when a rank or a segment is missing or given twice, and on a value that is
not finite. It does not change a value or a stamp.

A mean is stamped at the centre of its interval, so the first stamp lies half an
interval after the start of the run, and the model does not extrapolate. The tool
therefore repeats the first mean at the start of the first interval and the last mean at
the end of the last. It works out that end from the stamps. When the paired run
did not start at model time 0, give `--begin S`; when the intervals are not contiguous,
give `--end S`.

## 3. The run with the reference

```toml
[ocean.atm_slab]
enable = true
height = 500.0            # a thin layer answers the surface fluxes; the default is 2000 m
relax_time = 21600.0
flux_reference = "file"
shf_ref_file = "INPUT/slab_ref.nc"
evap_ref_file = "INPUT/slab_ref.nc"
ref_time_mode = "linear"
```

| `ref_time_mode` | File | Time |
|---|---|---|
| `"linear"` | the paired run over the same dates | interpolated between the stamps, read at the middle of each step |
| `"cyclic"` | one year of means, made with `--ends no` | matched by calendar date on a 365-day year and repeated |
| `"static"` | one record | held for the whole run |

The model refuses a file that ends before the run (`"linear"`) and a single record
without `"static"`. A start before the first record, or a missing or non-finite value on
an ocean cell outside the ice shelves, stops the run. Values on land are not looked at.
`rdb --validate-only` opens the files.

## What to expect

The reference takes away the offset that the mean surface flux gives the slab. It does
not hold the slab at the file air in general, for two reasons:

* **The wind carries the full temperature and humidity.** In nature part of the mean
  surface flux is balanced by that transport. With the flux taken out and the transport
  left in, the slab settles near `T_r - relax_time * (u . grad(T_r) + dT_r/dt)`, where
  `T_r` is the file air. That offset is zero for file air that is uniform and steady, and
  its mean can have the opposite sign to the offset without a reference.
* **Interval means are smoothed.** Interpolating between means does not give the mean
  of each interval back exactly, and what varies faster than the interval (the daily cycle under
  daily means) stays in the slab's forcing.

An idealised case shows the size: a closed 20 x 10 degree basin, 50 m deep, no ice, ten
days, daily means, a 500 m layer, `relax_time = 21600`, one rank on a CPU. The numbers
are area means over the ten days, relative to the paired run or the file air. "Weather" is
a wave of 4 K and 2 g/kg, 20 degrees long, that moves east with a period of 5 days.

| File air | Reference | Humidity (g/kg) | Latent heat (W/m2) | SST on day 10 (K) |
|---|---|---|---|---|
| uniform, steady | none | +1.61 | -56 | +0.26 |
| uniform, steady | daily means | below 0.001 | below 0.01 | below 0.0001 |
| weather | none | +1.57 | -58 | +0.27 |
| weather | daily means | -0.07 | +2.9 | -0.02 |
| weather | every step | -0.06 | +3.6 | -0.02 |

The last row has no smoothing in time, so what is left there comes from the transport and
the relaxation lag.

On the global 1-degree OM3 case (JRA55-do 1991, CICE ice, 30 days from an ice-free start,
daily means, `relax_time = 21600`) the reference takes most of the offset away and leaves
one of the opposite sign. Ocean means against the paired run, days 21 to 30:

| Height | Reference | Air (K) | Humidity (g/kg) | Latent heat loss (W/m2) | SST on day 30 (K) |
|---|---|---|---|---|---|
| 500 m | none | +0.30 | +0.95 | -18.4 | +0.33 |
| 500 m | daily means | -0.19 | -0.14 | +2.8 | -0.06 |
| 2000 m | none | -0.10 | +0.15 | -2.8 | +0.04 |
| 2000 m | daily means | -0.24 | -0.17 | +3.9 | -0.07 |

The same case over a full year, with a year of daily means as the reference. Year means
against the paired run, and in the last three columns the means of days 336 to 365:

| Height | Reference | Air (K) | Humidity (g/kg) | Latent heat loss (W/m2) | SST, last 30 days (K) | Arctic ice volume | Antarctic ice volume |
|---|---|---|---|---|---|---|---|
| 500 m | daily means | -0.17 | -0.15 | +1.7 | -0.13 | +1.6 % | +6.9 % |
| 2000 m | none | -0.07 | +0.17 | -2.6 | +0.06 | -0.2 % | +5.4 % |

The surface temperature offset stays near +0.06 K at 2000 m without a reference from the
second quarter on; at 500 m with one it still falls by about 0.04 K in 100 days.

The global numbers are provisional: they come from the branch that added the reference and
are to be rerun on the code that merges.

What is left is largest near the coasts, where the wind brings in land air. Before a
long run, compare `aslab_dt`, `aslab_dq` and the surface temperature with the paired run.
