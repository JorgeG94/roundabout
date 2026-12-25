# Preparing the sea ice files of open edges

`[ocean.ice_obc] <edge> = "file"` reads the ice beyond an open edge from a NetCDF
file, one file per edge. The knobs are in
[`../generated_nml_knobs.md`](../generated_nml_knobs.md); what the edge does with the
ice, in the header of `src/core/ice/dynamics/rdb_ice_obc.F90`.

## The file

| Variable | Meaning |
|---|---|
| `aice(x, y, time)` | concentration, 0 to 1 |
| `hi` | ice volume per cell area [m] (concentration times thickness) |
| `hs` | snow volume per cell area [m] |
| `Tsfc` | surface temperature of the ice [degC] |
| `time` | with units `<unit> since <date>` |

The extents are `(1, ny, time)` for `west` and `east` and `(nx, 1, time)` for `south`
and `north`, in Fortran order, on the cells of the edge row of the whole grid. Every
wet cell needs a finite value. The names are those of CICE output and can be changed
(`var_conc`, `var_vice`, `var_vsno`, `var_tsfc`). With `var_vsno = ""` or
`var_tsfc = ""` the snow depth and the temperature are `<edge>_h_snow` and
`<edge>_t_ice`.

## Making it from a larger model or a reanalysis

```bash
nvfortran -O2 $(nf-config --fflags) -o ice_edge_to_model tools/ice_edge_to_model.f90 $(nf-config --flibs)
ls /data/iceh.2010-*-daily.nc > ice.txt          # one file per line, in time order
./ice_edge_to_model INPUT/ocean_hgrid.nc ice.txt INPUT/ice_east.nc --edge east
./ice_edge_to_model INPUT/ocean_hgrid.nc ice.txt INPUT/ice_north.nc --edge north
./ice_edge_to_model --selftest                   # synthetic source, no data needed
```

The defaults fit CICE history files (`aice`, `hi`, `hs`, `Tsfc`, `TLAT`, `TLON`).
For others give `--conc`, `--vice`, `--vsno`, `--tsfc`, `--lat-var`, `--lon-var`
(1-D or 2-D). `none` leaves the snow or the temperature out. Say what the units are,
because a wrong guess gives plausible ice:

* `--percent yes`: the concentration is in per cent;
* `--floe yes`: the ice and snow variables are thicknesses on the ice, not volumes
  per cell area (CMIP `sithick`, `sisnthick`);
* `--kelvin yes`: the temperature is in kelvins.

Every cell takes the four nearest sea cells of the source. The tool prints the
largest distance to one: a value far above the spacing of the source means that the
edge runs where the source has land. It also prints the largest thickness: a source
in centimetres or a wrong `--floe` shows there. All ice thicker than the last category
boundary goes into the last category.

## Time

With `[time] start_date` the model reads each record at its date, so a file may
start before the run and end after it. Without a `start_date`, or without a date in
the units, the axis counts from model time 0. The records must cover the run up to
`[time] t_end`, or use `time_mode = "cyclic"` with `cycle_period` [s]. Start the file at
least one record before the run. Look at the stamps of time means: a mean stamped at
the end of its interval reaches the model half an interval late. In a run with a
`start_date`, calendars other than the Gregorian one and reference dates that are not
`YYYY-MM-DD` or `YYYY-MM-DD hh:mm:ss` are refused. `time_mode = "static"` holds the first
record.

## The input

```toml
[ocean.bc]
east = "open"

[ocean.ice_obc]
east = "file"
east_file = "INPUT/ice_east.nc"
```

Four variables are registered per edge in the shared reader: raise
`[ocean.data] max_fields` (default 32) when a full set of forcing files does not fit.

The ice enters with the velocity of the ice inside the edge, or with the free drift
of thin ice where there is none inside. The velocity of the source is not used.
