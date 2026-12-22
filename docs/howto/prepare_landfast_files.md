# Preparing the input files of `[ocean.ice_fast]`

Landfast ice needs one of two files, both on the model grid with a finite value
on every cell (0 on land, never a fill value): the width of grounded icebergs per
unit area, or an observed landfast fraction. The knobs are in
[`../generated_nml_knobs.md`](../generated_nml_knobs.md); what the option does, in
the header of `src/core/ice/dynamics/rdb_ice_fast.F90`.

## Grounded icebergs: `berg_file`

```bash
python3 tools/ice_bergs_to_model.py Antarctic_Grounded_Iceberg_Dataset_Sentinel1.gpkg \
    INPUT/ocean_hgrid.nc INPUT/berg_lambda.nc --depth INPUT/ocean_topog.nc --target-cells 580
```

It reads a GeoPackage or a CSV file and needs the Python standard library only. The
default column names are those of Jiao et al. (2026, <https://doi.org/10.25959/54sx-pt47>;
February to April 2025). That list has areas and no widths, so the width of an iceberg is the
diameter of the circle of its area. The grid file must be classic NetCDF
(`nccopy -k 64-bit-offset in.nc out.nc` converts one).

An iceberg counts in the cell that holds its centre, also when it is wider than
the cell. The tool prints how many icebergs fall outside the domain or on model land, how many
cells `berg_block` stops, and, with `--target-cells N`, the `berg_block` that stops N.
Calibrate `berg_method = "mask"` that way on every grid: the number of stopped cells
is a choice, not a result. `berg_method = "force"` uses the same file and needs no
calibration per grid.

## Observed maps: `map_file`

```bash
nvfortran -O2 $(nf-config --fflags) -o ice_fastmap_to_model tools/ice_fastmap_to_model.f90 $(nf-config --flibs)
ls /data/fastice/*.nc > maps.txt                  # one file per line, in time order
ncdump -h "$(head -1 maps.txt)"                   # read the names and the class values here
./ice_fastmap_to_model INPUT/ocean_hgrid.nc maps.txt INPUT/fast_frac.nc \
    --var <class> --lat-var <lat> --lon-var <lon> --fast <v,v> --land <v,v> \
    --start-date 2005-01-01
./ice_fastmap_to_model --selftest                 # synthetic maps, no data needed
```

Any classified map with 2-D pixel coordinates works, such as the 1 km, 15-day
circum-Antarctic maps of Fraser et al. (2020, <https://doi.org/10.26179/5d267d1ceb60c>;
March 2000 to February 2018). The variable names and class values have no
default, because a wrong guess gives a plausible map.

`--start-date` is the `[time] start_date` of the run: the model reads the axis as
seconds of its own time and stops when the time leaves the axis, so the maps must
cover the run, or use `map_time_mode = "cyclic"` with `map_cycle_period` [s]. A time of
day in `start_date` counts: pass `--start-date "2005-01-01 12:00:00"` then.

When the files carry no usable time, give `--first-date` and `--step-days`. The step is
counted through all files, so it must be the mean spacing: 24 maps a year are 15.21875
days apart, and a step of 15 days would fall behind by five days a year.

It prints the mean landfast area per Antarctic sector as mapped, as a fraction on the
model grid, and after `--threshold`, each over the sea area of the cells that hold a
sea pixel. The first column needs `--area-var` (pixel areas in m²). Look at the last
column: the threshold drops narrow landfast ice that fills less than half a cell and
rounds wide ice up, and the ratio says by how much.

## Before a landfast run

* Give the ice tensile strength and a converging EVP; the example is
  `validation_examples/ocean/global_025deg_landfast/`. The default EVP settings
  jitter above the speed that counts as landfast (`../codebase/GOTCHAS.md`).
* Do a control run with `enable = false`, `indicator = true`.
