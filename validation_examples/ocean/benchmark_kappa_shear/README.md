# benchmark_kappa_shear: a steady, heavy load on the interior shear closure

A wind-driven equatorial basin in which `[ocean.kappa_shear]` is about half of the run. Use it to
time changes to the closure, and to compare its settings on cost and on the state they give. It needs
no input files, but does need a build with NetCDF (for `[ocean.zinit]`).

It is not an analytical test and has no golden. The stability suite checks that it runs and stays
bounded (`benchmark_kappa_shear`, `bench_benchmark_kappa_shear_big`).

## The case

Steady easterlies (-0.06 Pa) push a stratified upper ocean westward between two walls. The pressure
gradient this builds up drives an eastward undercurrent below, so the shear between the two is fed all
the time. Surface restoring puts back the heat that the mixing carries down, and sponges at the north
and south edges rebuild the stratification.

| | |
|---|---|
| Grid | 120 x 60 x 75; 1/3 degree, 40 degrees of longitude, 10S to 10N, flat bed at 1000 m |
| Layers | `zstar`; 5 m at the surface, 7 m at 113 m, 14 m at 319 m, 22 m at the bed |
| Step | 1800 s, `dt_therm_ratio = 2`: the closure runs every 3600 s |
| Mixing | kappa shear at tracer points, EPBL (`combine = "max"`), no PP81, no KPP |
| Off | GM, Redi, MEKE, mixed-layer restratification, tides, ice |
| Length | 20 days |

The larger size, `../bench_scaling/benchmark_kappa_shear_big.toml`, is the same input at 480 x 240
(115200 columns).

Why not `benchmark_ale`: over its first 5 days the load is lighter and still growing (25 inner iterations
per active column call, against 59 here over 20 days). It also uses the vertex form, which has no work
counters; the 25 comes from a copy of that input with `at_vertex = false`.

## Measured (2026-12-26, one GH200, nvfortran 26.9)

Days 10 to 20, a 10-day run subtracted from a 20-day one. Diagnostics and counters off.

| Grid | `max_inner_it` | Kernel, ms per call | Share of the time loop | Time loop, s |
|---|---|---|---|---|
| 120 x 60 | 50 (code default) | 35.2 | 58% | 14.6 |
| 120 x 60 | 25 (this input) | 25.1 | 50% | 12.1 |
| 120 x 60 | 5, with the two changes below | 8.7 | 26% | 8.2 |
| 120 x 60 | kappa shear off | - | - | 6.5 |
| 240 x 120 | 25 | 39.0 | 50% | 18.8 |
| 240 x 120 | 5, with the two changes below | 12.4 | 24% | 12.4 |
| 480 x 240 | 25 | 97.6 | 51% | 45.6 |
| 480 x 240 | 5, with the two changes below | 31.2 | 25% | 29.5 |

The two changes are `active_window = true` and `dt_refine_trials = 0`. The 120 x 60 rows with 25 and 5
iterations are medians of three runs, which agree within 1%; the others are single runs. Device memory
is 1.7 GB for the small grid and 9.1 GB for the large one.

These come from a build of the shear-adjustment branch, whose kappa shear source is that of `beta`. All
rows were repeated on `6dfebdf23`, one commit after `beta` `f2cc0f505`: the kernel times agree within
1% and the daily energy, CFL and budget lines are identical.

The load is steady: 53 to 64 inner iterations per column call on each day from 5 to 20.

## How to run

```bash
./rdb ../validation_examples/ocean/benchmark_kappa_shear/benchmark_kappa_shear.toml
```

- **Time a window, not the run.** The profiler covers the whole run, and the load climbs for about
  4 days. Run with `t_end = 10` and `t_end = 20` and subtract. The kernel is `ks_column_kernel`.
- **Check the load separately.** Set `[ocean.kappa_shear] diag_counters = true` and
  `[ocean.diag] enabled = true` with, for example, `diags = "Kd_KSHEAR MLD_EPBL ks_calls ks_iters_sum"`.
  The counters accumulate, so subtract successive days, and leave out the 3 ghost cells on each side.
- **Report the state with the cost.** After a few days each setting has its own ocean, so a time per call
  compares the closure and its state together.
- Another grid size: scale `nx`, `ny`, `dx`, `dy` and `sponge_width` together.

## What to expect

Basin means over days 11 to 20, leaving out the sponges and the row next to each:

| | 25 iterations | 5, with the two changes | Kappa shear off |
|---|---|---|---|
| Depth where T is 0.1 degC below the surface, m | 44 | 46 | 34 |
| Depth where T is 0.5 degC below the surface, m | 61 | 62 | 52 |

Without a shear closure the equatorial surface current reaches 1.3 m/s, against 0.65 m/s with one.

The undercurrent is still growing at day 20 (0.16 m/s). With `t_end = 60` it reaches 0.50 m/s at 190 m
(mean of days 40 to 60) with either kappa shear setting. Without a shear closure the eastward flow rises
to 28 m and still accelerates, 0.84 m/s by day 60. Compare closures on the state at that length, not at
20 days.

Take depths of the mixed layer from the temperature, as here. `MLD_EPBL` is the boundary-layer scheme's
own depth, and it can rank two closures the other way round.

## Before changing the input

`[ocean.sponge] target_source = "linear_z"` must keep the profile of `[ocean.zinit]`. With
`target_source = "ic"` and a `[tracer]` profile instead, the sponge pulls towards values from the wrong
depths, and the basin mean cools by 0.7 degC in one day.
