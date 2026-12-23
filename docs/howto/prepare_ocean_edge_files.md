# Preparing the ocean files of open edges

`[ocean.obc_data] <edge>_file` reads the ocean of a larger model along an `open` or
`tidal` edge from a NetCDF file, one file per edge. The knobs are in
[`../generated_nml_knobs.md`](../generated_nml_knobs.md); what the edge does with the
water, in the header of `src/core/ocean/boundary/rdb_ocean_obc.F90`. The sea ice has
files of its own ([guide](prepare_ice_edge_files.md)).

## The file

| Variable | Meaning |
|---|---|
| `temp(x, y, depth, time)` | temperature [degC], of the kind the model carries (potential, or conservative with TEOS-10) |
| `salt(x, y, depth, time)` | salinity [g/kg] |
| `u` (west, east) or `v` (south, north) `(x, y, depth, time)` | velocity across the edge [m/s], positive along +x or +y of the model grid |
| `ssh(x, y, time)` | sea level [m], without the inverse barometer |
| `depth(depth)` | depth of the levels [m], positive down, increasing |
| `time` | with units `<unit> since <date>` |

In Fortran order, with one cell across the edge: `x` is 1 for `west` and `east`, `y` is
1 for `south` and `north`. The line is the edge row of the whole grid. Every level of
every wet cell needs a finite value, also below the bottom of the source. The names can
be changed (`var_*`). A variable whose name is set to `""` is not read, and the constants
of `[ocean.bc]` stay for it.

## Making it from a larger model or a reanalysis

```bash
nvfortran -O2 $(nf-config --fflags) -o ocean_edge_to_model tools/ocean_edge_to_model.f90 $(nf-config --flibs)
ls /data/glorys12_2010-*.nc > ocean.txt          # one file per line, in time order
./ocean_edge_to_model INPUT/ocean_hgrid.nc ocean.txt INPUT/ocean_east.nc --edge east
./ocean_edge_to_model INPUT/ocean_hgrid.nc ocean.txt INPUT/ocean_north.nc --edge north
./ocean_edge_to_model --selftest                 # synthetic source, no data needed
```

The defaults are the names of the GLORYS12 reanalysis (`thetao`, `so`, `uo`, `vo`,
`zos`, `latitude`, `longitude`, `depth`). For others give `--temp`, `--salt`, `--east`,
`--north`, `--ssh`, `--lat-var`, `--lon-var`, `--depth-var`; `none` leaves a variable out.
All variables must be in each file.

* The velocities must be eastward and northward, not along the axes of the source grid.
  If they are on points of their own, name their coordinates with `--lat-u`, `--lon-u`,
  `--lat-v`, `--lon-v`. The tool turns them to the normal of the edge.
* `--kelvin yes`: the temperature is in kelvins.

Nothing else is converted. GLORYS12 and most models give potential temperature and
practical salinity; with `[ocean.eos]` in conservative temperature and absolute salinity
convert the source first (the salinity differs by about 0.17 g/kg).

Every cell takes the eight nearest sea columns of the source, each continued below its
bottom with its deepest value. The tool prints the largest distance to one: a value far
above the spacing of the source means that the edge runs where the source has land.

## Sea level

The model rests at sea level 0; a global model does not. Around Antarctica its mean
sea level is one to two metres lower, and an edge at that level drains the basin. The
tool prints the mean along each line. Set `ssh_offset` to minus the mean over the domain,
the same number for all edges: the differences along and between the edges drive
the currents. With `[ocean.psurf] obc_inverse_barometer` the model adds the effect of the
air pressure and the weight of the ice itself, so the files must not hold it.

The transport through an edge is the depth-mean velocity of the file times the depth of
the MODEL. Where the two bathymetries differ the net transport through all edges
does not vanish. The sea level then rises or falls until the edges let the difference
out; look at the mean sea level of the first days.

## Time

As for the [sea ice files](prepare_ice_edge_files.md#time): dates with `[time] start_date`,
else from model time 0; the records must cover the run or `time_mode = "cyclic"`. Daily
means carry no tide. Take a `tidal` edge and give the constituents in `[ocean.bc]`, which
are added to the sea level of the file. Do not add them to a source that has tides.

## The input

```toml
[ocean.bc]
east = "open"
flather_form = "full"

[ocean.data]
max_fields = 24

[ocean.obc_data]
east_file = "INPUT/ocean_east.nc"
ssh_offset = 1.4
```

Four variables are registered per edge in the shared reader, whose `[ocean.data]
max_fields` is 16 by default. The sea ice files and a prescribed atmosphere take more.

With `radiation_scheme = "anomaly"` (default) the layers of the velocity are the file's
where its current enters the domain, and the model's where it leaves. With `"orlanski"` they
radiate and relax to the file over `nudge_tau_in` and `nudge_tau_out` seconds. The depth
mean comes from the Flather condition in both.

The velocity along the edge is not read, and nothing relaxes the interior to the larger
model inside the edge.
