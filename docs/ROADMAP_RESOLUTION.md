# Roundabout — the resolution ladder (1/4° → 1/32°, full OM3 physics)

Started: **2026-12-14**. A plan, not a record: where this file and the code disagree, the code wins, and
measured numbers replace the estimates below as each rung is run.

## Goal and ground rules

Run a **global ocean–sea-ice simulation with full ACCESS-OM3 physics** at 1/4°, then push the horizontal
resolution down one octave at a time — **1/4° → 1/8° → 1/16° → 1/32°** — until we hit a natural barrier,
and document that barrier.

- **No physics compromises.** z\*, EPBL, Jackson kappa-shear, MEKE-GM, Redi (neutral diffusion), Bodner/Fox-Kemper
  MLE, the CICE-port sea ice with EVP, the OM3 bulk forcing, runoff and the OM3 bottom drag stay on at every
  rung. The eddy closures (GM, MEKE, Redi) take their diffusivities from VarMix's resolution function (OM3's
  `RESOLN_SCALED_KHTH/KHTR`), so they fade region by region as the grid resolves the deformation radius;
  nobody switches them off by hand, and nothing is switched off to save time.
- **Tracers: T, S and ideal age** until WOMBAT-lite is ported. No other passive tracers. WOMBAT-lite adds 13
  3-D tracers (the earlier 16-tracer benchmark stood in for exactly that load): roughly +0.4–0.5 KB/cell at
  125 levels, so every rung's memory column grows by about a third once it lands, unless workstream B gets
  there first.
- **125 vertical levels**, z\*.
- **Full FP64.** No single- or mixed-precision path.
- **A decomposed run is the serial run, bit for bit**, at every rung (CLAUDE.md contract). Each rung checks
  at least two splits.

## The ladder

Cell counts are global, 125 levels. Memory columns are the GPU footprint at three per-cell costs:

- **2.0 KB/cell**: measured today (0.25°, 75 levels, 16 tracers, field pool; `memory-footprint-0p25`).
- **~1.3 KB/cell**: an estimate for T/S/age only plus the field pool and the work in flight. Rung 0 measures it.
- **~0.6 KB/cell**: the target after fused flux kernels, about what Oceananigans' layout costs for comparable
  physics in FP64 (~70 arrays/cell).

"GPUs to fit" assumes 80 GB A100s with ~72 GB usable and is a floor: the run needs headroom and more GPUs
for speed.

| Rung | Grid (horizontal) | Cells | dt (s) | Work vs rung 0 | Memory @2.0 / 1.3 / 0.6 KB | A100-80s to fit @2.0 / 1.3 / 0.6 |
|---|---|---|---|---|---|---|
| 0 — 1/4° | 1440 × 1080 | 194 M | 900 | 1× | 0.39 / 0.25 / 0.12 TB | 6 / 4 / 2 |
| 1 — 1/8° | 2880 × 2160 | 778 M | 450 | 8× | 1.6 / 1.0 / 0.47 TB | 22 / 14 / 7 |
| 2 — 1/16° | 5760 × 4320 | 3.1 B | 225 | 64× | 6.2 / 4.0 / 1.9 TB | 87 / 56 / 26 |
| 3 — 1/32° | 11520 × 8640 | 12.4 B | ~110 | 512× | 25 / 16 / 7.5 TB | 346 / 225 / 104 |

With GPU count scaled in proportion to cells (perfect weak scaling) the SYPD halves at each rung, from the
time step alone. Real scaling is worse; rung 0 sets the baseline.

Reference points:

- **Today**, 0.25°, 75 levels, 16 tracers, full OM3 load: 7.5 SYPD on 16 A100s (`scaling-16gpu-profile`).
  8 → 16 GPUs is 1.43×. The loss is latency (EVP, barotropic fold) and residual kappa-shear imbalance, not
  general imbalance.
- **Oceananigans/ClimaOcean** (lean T/S + CATKE, no sea ice): ~1 SYPD at 1/12° on 4–8 GPUs and ~0.1 SYPD at
  1/32° on 32 A100s. Their layout is ~216 B/cell: one fused tendency kernel per field, no stored fluxes.

## Workstreams

Each workstream lists what it unblocks. Most rungs need several at once.

### A. Inputs and configuration (every rung)

- **Grid**: rung 0 uses the OM4_025 supergrid. From rung 1 on there is no ready-made OM grid: generate the
  tripolar grid (Murray cap) at the target resolution, either with our analytic `tripolar` grid or a
  generated supergrid file.
- **Bathymetry**: regrid GEBCO (15″ ≈ 1/240°, enough for 1/32°) onto each grid with the topography limiter
  (`om_topo_limit`); keep the closed-face z\* rules (`zfixed_closed_faces`, windowed tracers need them).
- **Initial conditions**: WOA (or the OM3 restart at 1/4°) remapped to the 125-level z\* grid
  (`om_zclim_to_zinit`). At 1/32° one 3-D field is ~100 GB in FP64: the readers are already windowed per
  rank; the conversion tools must stream.
- **Forcing**: JRA55-do, runoff (`om_runoff_to_model`), SSS restoring, all on the model grid or regridded on
  read.
- **125 levels at 1/4°** first: the 1° case already runs 125 levels; build the 0.25° vertical grid and IC.

### B. Device memory (unblocks rungs 1–3)

Target ≤ ~1.0 KB/cell before rung 1, ≤ ~0.6 KB/cell before rung 3.

1. Pool the remaining owned per-closure scratch on `rdb_field_pool` (EPBL, Coriolis, lateral mix, slopes,
   the drain's work arrays, PGF intermediates). Bitwise; mechanical.
2. Size the kappa-shear load-balancing import buffers to what a rank receives (~30 % of a tile).
3. Chunk the drain's packed tracer array like its fluxes.
4. Allocate diagnostics for the requested outputs only.
5. **Fused flux kernels**: compute fluxes, reconstructions and stresses inside the update kernel instead of
   storing them (the Oceananigans structure). Kernel by kernel, biggest first; bitwise where the operation
   order allows, otherwise answer-changing with a documented tolerance.

### C. Host memory (unblocks 4 ranks per node at rungs 1+)

- **Lazy fills** (`rdb_lazy_fill`, branch `perf/host-lazy-fill`, in progress): device-only arrays are mapped
  `create` and filled on the device, so their host twins are never touched. 24.6 → 17.6 GB per rank at
  0.25°/8 ranks so far, bitwise.
- Release host pages of setup-only arrays after the device copy (`madvise`), with care: any later host read
  of those arrays must go through `update self`.
- Watch the **setup peak** (file reads, metrics) separately from the steady state.

### D. Scaling and latency (unblocks useful SYPD at 32+ GPUs)

Measured costs at 16 A100s, 0.25° (per half day; `scaling-16gpu-profile`):

| Lever | Ceiling | Status |
|---|---|---|
| Kappa-shear: residual imbalance + balancing overhead | ~0.9 s (~6 %) | load balancing ships; finer plan, overlap next |
| Sea-ice EVP: wide ice halo (exchange/fold every k subcycles) | +5.6 % at k = 4, +7.8 % ceiling | needs fold-symmetric kernels to stay bitwise |
| Barotropic: fold on the exchange cadence | +3.4 % at k = 4, +5.0 % ceiling | same constraint |
| Small-kernel launch overhead (fusion, CUDA graphs) | ~1.5 s, not broken down | profile first |

- **2-D decomposition.** Strips (px × 1) win at 16 GPUs, but strips get too narrow past ~64 ranks at 1/8° and
  beyond. Tiles bring back the latitude imbalance (column cost follows latitude) and change who folds.
- **Bigger tiles help.** At 1/16° and 1/32° each GPU holds 30–100 M+ cells; latency is amortised far better
  than at 0.25° (7 M cells/GPU). Expect better per-GPU efficiency higher up the ladder, not worse.

### E. Infrastructure at scale (unblocks rungs 2–3)

- **64-bit global counts**: 12.4 B cells > 2³¹. Audit global cell counts, NetCDF dimension/offset
  arithmetic, EFP reductions, the merge tool and any `integer` product of global extents.
- **I/O**: per-rank files + offline merge do not survive 1/32° (~100 GB per 3-D FP64 field). Move to
  aggregated or parallel output (subset of writer ranks, or parallel NetCDF/HDF5), and cut diagnostic volume
  per rung.
- **Restarts**: same decomposition only today. At hundreds of ranks a restart is hundreds of files; consider
  restart across a rank-count change before rung 3.
- **Decomposition bit-identity** at large rank counts: keep a reduced-domain gate per rung.

### F. Physics per rung (no compromises, but check)

- **Resolution-aware closures**: verify GM, MEKE and Redi fade correctly (VarMix resolution function) between
  1/4° and 1/16°, including where they should NOT fade (high latitudes, shelves); no hand-switching.
- **Kappa-shear at 125 levels**: column cost grows with levels (iterations × layers). It is already the
  biggest single kernel; re-measure at rung 0 and keep its load balancing healthy.
- **EPBL, MLE**: confirm their time-step and resolution assumptions at dt = 110 s.
- **Sea ice**: EVP subcycles and the remap transport at 3 km; ice-ocean stress coupling at fine dt.
- **Stability**: each rung runs at least one model year stable before the next rung starts.

## Per-rung exit criteria

A rung is done when:

1. It runs **one simulated year** stable with the full physics set.
2. **Two decompositions agree bitwise** over at least one simulated day.
3. **Memory per cell and SYPD are measured** at two GPU counts, and the scaling table above is updated.
4. Basic **validation** against OM3 (rung 0) or the previous rung: SST/SSS bias, sea-ice extent, ACC and
   Drake Passage transport, mixed-layer depth.
5. The **barrier** that limits the next rung is named, with numbers.

## Rung 0 — immediate steps

1. Finish, verify and commit the host-memory work (`perf/host-lazy-fill`).
2. Build the 0.25° / 125-level vertical grid and initial condition.
3. Input file: the OM3-load benchmark minus the 13 load tracers, plus ideal age; 125 levels (Redi on).
4. Measure memory/cell and SYPD on 8 and 16 A100s; Caliper region profile.
5. One-year run; decomposition check on two splits; validation diagnostics.
6. Name the barrier for rung 1 (expected: device memory per cell and input generation at 1/8°).

## Open questions

- **Machine**: Perlmutter's 80 GB A100 pool is 256 nodes (1024 GPUs); the rest are 40 GB. Rung 3 needs
  100–350 80 GB GPUs depending on the per-cell cost. GH200 (96/144 GB + coherent CPU memory) changes the
  numbers. Which machine for rungs 2–3?
- **Levels at 1/32°**: 125 throughout, or revisit?
- **Validation targets** per rung beyond OM3 at 1/4°.
