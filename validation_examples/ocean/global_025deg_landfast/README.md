# Global 1/4 degree with landfast ice

`global_025deg_landfast.toml` is the 1-degree ACCESS-OM3-like ocean and CICE-scheme sea
ice case (`../global_1deg/global_1deg_ice_om3.toml`) on the OM4_025 tripolar grid
(1440 x 1080) with landfast ice: grounded icebergs stop the ice in the cells they
block, and ice with tensile strength can hold between them.

**No run has been made with this input yet.** The groups it changes were checked on a
small tripolar grid (30 x 24, analytic, CPU); the 1/4-degree grid, its input files
and the GPU build were not.

It does not fit on one GPU: scaling the 10.4 GB of the 1-degree case gives about
140 GB. Build with `RDB_ENABLE_MPI=ON` and set `[mpi] px, py` (16 ranks would hold
about 9 GB each). The ice dynamics exchanges ghosts in each of its 480 subcycles.

## Inputs (`./INPUT/`)

| File | Where it comes from |
|---|---|
| `ocean_hgrid.nc`, `ocean_topog.nc` | MOM6 OM4_025, topography limits applied with `tools/om_topo_limit.f90` (`../southern_ocean_025/README.md`, Sec. 2) |
| `ic_woa05_jan.nc` | WOA05 on the OM4_025 grid, gaps filled with `tools/om_zclim_to_zinit.f90`, on all 1080 rows |
| `filelists/*.txt` | JRA55-do 1958, as in the 1-degree case |
| `runoff_liquid_om4_025.nc`, `runoff_frozen_om4_025.nc` | `tools/om_runoff_to_model.f90` (`docs/howto/prepare_runoff_file.md`) |
| `berg_lambda_om4_025.nc` | `tools/ice_bergs_to_model.py` (`docs/howto/prepare_landfast_files.md`) |
| `fast_frac_om4_025.nc` (map runs only) | `tools/ice_fastmap_to_model.f90` |

## The runs of the experiment

| Run | Change | Question |
|---|---|---|
| control | `[ocean.ice_fast] enable = false` | how much of the pack the indicator calls landfast without anchors |
| no tensile strength | control, with `Ktens = 0`, `e_yieldcurve = e_plasticpot = 2` | against the control: what the strength settings do without anchors |
| icebergs | as shipped | does landfast ice form between the icebergs |
| holding force | `berg_method = "force"` | the same without a mask to calibrate |
| observed | `map_file` given, with maps for the run's years or `map_time_mode = "cyclic"` (see the comment in the input) | what the ocean does under the observed cover |

Set `berg_block` first: `--target-cells 580` of the iceberg tool prints the value that
stops the number of cells Atwater et al. (2026, preprint) report at 1/4 degree.

The control has no `fast_taux`, `fast_tauy`, `fast_hold` or `fast_hi`, and the holding
force no `fast_hold` or `fast_hi`: a warning names them and the run goes on.

## What to look at

* `fast_ind` against the satellite maps, by sector and month: area, edge, and the
  bathymetry under it. The satellite maps are themselves 15-day composites.
* `fast_prod`: growth in the open-water areas beside the landfast ice.
* `fast_taux`, `fast_tauy`: zero away from stopped cells under the mask.
* The speed of ice that should stand still beside stopped cells. An EVP that is not
  converged leaves it above 5e-4 m/s, and then `fast_ind` is steadily too small, most of
  all in the far south where the cells are narrow. Repeat a month with `arlx = brlx`
  raised by half before reading anything into the area; raising `ndte` alone does not help.

## Known limits

* Sea ice starts from none on 1 January, so the first year is spin-up and holds one
  freezing season only.
* `e_plasticpot = 1.2` is an assumption; the preprint gives the yield curve only.
* The iceberg list is one season (February to April 2025).
* `berg_k = 1` of the holding force is an estimate: ice yielding against an iceberg
  of width `w` pushes on it with about `P w`.
