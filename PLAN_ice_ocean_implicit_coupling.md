# Plan: the ice–ocean 2Δt fix (implicit drag + time-mean tilt SSH) as a mergeable change

Written 2026-12-09, on `beta` at 99542fbc; updated 2026-12-11. The work is to be done on a machine with MPI and GPUs:
the decomposition gates need several ranks, and the full GPU `ctest` needs one GPU per rank.

## 0. State of this branch (WIP, 2026-12-11)

This branch carries the fix as it was proven: **debug switches read from the environment**, one
rank only. **Not mergeable as is**; §3 turns it into config options with the MPI pieces.

- `RDB_DBG_ICE_IMPL=1`: implicit ice–ocean drag (`dbg_ice_impl_fill` in `rdb_ice_dyn_c.F90`, the
  fold in `diffuse_velocity_columns_impl`, `rdb_ocean_vdiff.F90`). Module arrays `dbg_ice_*`;
  the seam copy only handles the one-rank periodic wrap (`bc%periodic_x .and. .not. decomposed`).
  **On several ranks the ghost faces are never refreshed**, and λ / u_ref are not restart state
  (a warm start runs one explicit step).
- `RDB_DBG_TILT=btmean`: tilt reads the fast loop's time-mean η (`dbg_store_bt_shift` in
  `rdb_ocean_dyn.F90`, added in `dbg_tilt_mode`). `avg2` / `off` are experiment modes; delete them.
- Both off (env unset): the reproducer's SSH console output is identical to beta's (not checked field by field; the full `ctest` is part of §5).

Run a case with both on: `RDB_DBG_ICE_IMPL=1 RDB_DBG_TILT=btmean ./rdb case.toml`.

**First multi-GPU job:** run `test_ocean_decomp_bitid_mpi` `cice_ice*` cases with both switches
exported. They are expected to FAIL bitwise on the x splits (untested) until §3 step 3 (face halo for λ / u_ref) lands; that
failure is the regression gate to make pass.

### Results on the 0.25° Southern Ocean (CICE6, JRA55-do RYF 1991)

- Without the fix: died at day 222 (2Δt SSH flip, Sulzberger Bay shelf).
- With both switches: 624 days, no grid-scale SSH noise (0 cells > 0.5 m), stopped by hand.
- The remaining problem was a Weddell / Maud Rise open-ocean polynya (convection to the bed by
  year 2), not a numerical one: it came from missing freshwater. Adding JRA55-do river + calving runoff
  (`[ocean.dataovr]`, `rivermix_depth = 40`) and weak WOA13 SSS restoring (1/6 m/day, max Δ 0.5,
  net zero) removed it.
- **Six years (2190 days) with both switches + runoff + restoring, no instability** (one GH200,
  ~22 s per simulated day, salt 34.636 → 34.629 over years 3–6). Daily scan of the whole Weddell
  (60–75S, 60W–40E), EPBL MLD:

  | run | deepest MLD | days with a cell > 1 km | most cells > 1 km on one day |
  |---|---|---|---|
  | old setup, year 1 / year 2 (to day 625) | 3989 m / 5005 m (bed) | 152 / 178 | 5360 / 9456 |
  | fix + runoff + restoring, year 1 | 2846 m | 106 | 1054 |
  | year 2 | 3280 m | 73 | 21 |
  | year 3 | 1086 m | 8 | 1 |
  | year 4 | 1155 m | 7 | 1 |
  | year 5 | 944 m | 0 | 0 |
  | year 6 | 876 m | 0 | 0 |

- Not part of this fix, still open: the Weddell box surface drifts fresh (summer minimum
  33.91 → 33.40 psu over years 1–6, WOA13 minimum 33.82), still falling 0.05–0.08 psu/yr. Suspects:
  the `max_delta_sss = 0.5` cap, the runoff/calving spreading, ice export/melt. Needs a box budget.
- Year 6 was resumed from a day-2125 periodic restart after the process was killed. The resumed run
  matches En / salt / temperature but not bitwise (MaxCFL differs in the 3rd digit): λ / u_ref are
  not restart state yet (§3).

## 1. What is broken

Under `[ocean.ice] scheme = "cice"` with dynamics, the CICE C-grid EVP (`ice_dyn_c_step`) and the
ocean exchange momentum **explicitly, with a one-step lag**. The 0.25° Southern Ocean case died at day 222
(TRANSPORT_NEG_AREA, eastern Ross Sea shelf) from a 2Δt-in-time, grid-scale-in-space SSH flip
(±3 m every step under 4–5 m of piled ice on 10–40 m shelf cells).

Two feedbacks, and **both** have to be removed:

1. **Explicit ice–ocean drag on a thin top layer: the fast 2Δt flip.** The ice computes
   `strocn = vrel·(u_ocn − u_ice)`, `vrel = a·ρw·Cw·|Δu|` (`rdb_ice_evp_c.F90` finish), from
   the ocean velocity at the end of step n. The ocean applies `−strocn` to its top layer during step n+1
   as a fixed stress. Treated explicitly, the drag on the top layer is unstable once
   `c·dt/(ρ·h_top) = a·Cw·|Δu|·dt/h_top ≳ 2`, which happens at |Δu| ≳ 0.5 m/s with h_top = 1–2 m and dt = 900 s.
2. **The ice tilt reads the end-of-step η.** In free drift, the tilt force `−m·g·∇η` goes straight to the
   ocean as a top-layer stress. That is an explicit, one-step-lagged gravity-wave-like term at the full
   ocean dt, outside the barotropic fast loop. It produces a slower growth.

**Evidence** (reproducer and linear model in `tmp_local_artifacts/ice_flip/`; see §6):

| variant (3 N/m², 4 days) | rms 2Δt SSH |
|---|---|
| current code | grows to 2.9 m (1.9 m by 30 h at 1.5 N/m²) |
| implicit drag only | holds about a day, then 2.9 m |
| time-mean tilt only (avg2 or the BT mean) | bounded, noisy, 0.3–0.5 m |
| **implicit drag + BT time-mean tilt** | **0.000 m, steady 0.55 m set-up** |

On the real case, with the debug switches (`RDB_DBG_ICE_IMPL=1 RDB_DBG_TILT=btmean`), the SO025 run
went to day 624 (stopped by hand) with 0 cells of grid-scale |η − mean of 4 neighbours| > 0.5 m on any
day, and ≤ 0.036 m on the Sulzberger Bay shelf (the old run had 41 cells at ±3–6 m by day 221).
Cost: none measurable (21.9 s per simulated day either way).

## 2. The change

### 2a. Implicit ice–ocean drag in the ocean vertical friction

The ocean receives `τ = τ_now + ρ0·λ·(u_ref − u_new)`:
- `τ_now` is the existing blended hand-off (`ice_ocean_stress_flux_c`), unchanged;
- `λ = a·Cw·cosw·|u_ocn − u_ice|` (m/s), the EVP's linear drag coefficient at the final ice velocity;
- `u_ref` is the ocean surface velocity the ice used (`uocnE`/`vocnN`).

When the ocean doesn't move, this is exactly the current stress. In the surface row (`k = ktop`) of
`diffuse_velocity_columns_impl` (`rdb_ocean_vdiff.F90`):

```
lam   = λ_face / max(hf_k, STRESS_H_MIN)
b_k  += dt·lam
r_k  += dt·lam·u_ref_face
```

Rows are pre-normalised by h, so this is the same form as the ice-shelf `do_top` fold. Because the
viscous remnant solves the same operator (`visc_rem_chain`), the barotropic mode feels the
implicit drag through `visc_rem`. **Momentum note:** the ice took `strocn(u_ref)` while the ocean
takes `τ(u_new)`, so ice + ocean momentum is not conserved exactly within a step. The difference is
`ρ0·λ·(u_ref − u_new)`. Document this; MOM6/SIS2 has the same kind of lag-splitting.

### 2b. Time-mean SSH for the ice tilt

The tilt reads `ssh + (η̄_bt − η_bt,end)`. Here `η̄_bt` is the fast loop's time-mean η
(`bt_work%bt_eta` right after the solve) and `η_bt,end` is `bt_work%bt_eta_end`. This is MOM6's `eta_av`
at the ocean step. Under `pred_corr` the last solve of the step is the corrector, which spans the full dt.
**`bt_eta` is overwritten later in the step** (rebuilt from Σh, `rdb_barotropic_coupling.F90:146`),
so the shift must be **captured right after the fast loop**, as the debug patch does
(`rdb_ocean_dyn.F90` after `profiler_stop("ocean_barotropic_solver")`). It is produced and consumed
in the same outer step, so it is **not** restart state. Check that the `bt_halo > 0` path
(`bt_wide%copy_out` → `bt_eta`, `bt_eta_end`) lands in the same place: it does, because the capture
follows the if/else.

## 3. Implementation steps

Branch: `fix/ice-ocean-implicit-coupling` off `beta`. Start from the debug patch
`tmp_local_artifacts/ice_flip/debug_switches_final.patch` for the kernel lines, then replace
every `dbg_*` piece:

1. **Config** (`src/core/config/rdb_config_register_*.F90`, `rdb_config.F90`, `validate`):
   - `[ocean.ice_dyn] implicit_ocean_drag` (logical) and `tilt_ssh = "snapshot" | "bt_mean"`.
   - **Defaults:** recommended ON (`.true.` / `"bt_mean"`) for `scheme = "cice"` with dynamics. This
     is a crash fix in code that only just landed on beta; it is the user's decision (asked
     2026-12-09, not yet answered). If ON, every CICE dynamics test answer changes: regenerate the
     goldens and say so in the PR.
   - Refuse `implicit_ocean_drag` without the C-grid ice dynamics (no λ producer). Under the SIS2-state
     `dyn_scheme = "cice_c"` path the same EVP runs, so wire it there too or refuse it explicitly. Decide.
2. **State:** the face arrays `lam_u(nx+1,ny)`, `uref_u(nx+1,ny)`, `lam_v(nx,ny+1)`, `uref_v(nx,ny+1)` in
   `ice_dyn_c_state_t` (`rdb_ice_dyn_c_state.F90`): allocate, `enter_data`/`exit_data`, and add to the memory
   report. The shift `bt_tilt_shift(nx,ny)` goes in `bt_work` (or the ice slot), allocated only when
   `tilt_ssh = "bt_mean"`.
3. **Producer** (`ice_dyn_c_step`, after `ice_evp_c_finish`): one kernel over the owned cells, filling
   E(i,j) → u-face (i+1,j) and N(i,j) → v-face (i,j+1) (mapping as in `dbg_ice_impl_fill`). Then **refresh
   the ghost faces through `ice_halo_faces`** (exchange → periodic wrap → fold), the same face-pair
   semantics as the ice velocities. The debug patch only wrapped the one-rank periodic seam. For the fold
   (vector sign): `λ` is a scalar on faces (no sign flip), `u_ref` is a vector normal (flips). Check how
   `ice_halo_faces` treats a scalar-on-face; it may need a scalar variant.
4. **Restart:** λ and u_ref are computed at the end of step n and read by vdiff in step n+1, so register
   all four in `rdb_ocean_state_restart.F90` beside `ice_dync_strocnT_x` (optional=.true. for old files;
   decide whether a missing field on a warm start means zero, i.e. explicit for one step, or a refusal).
   Gate: the restart bit-exactness test (12 + restart + 12 == 24).
5. **Consumer** (`vdiff_apply_momentum` + `diffuse_velocity_columns_impl`): replace the module-level
   `dbg_ice_*` arrays with explicit-shape optional dummies (`ice_lam`, `ice_uref`) passed from
   `vmix_apply_in_stage` / `visc_rem_precompute` (`rdb_ocean_dyn.F90:1645`, `:1943`; six call sites at
   1829–1883 and two at 1996–2008). Follow the existing `lambda_top` pattern (explicit shape; read the long
   comment in `vdiff_apply_momentum` about absent optionals and gfortran). Mask by the face wet mask.
   - **Watch the CLAUDE.md gotcha:** "a host-gated call that hands a state array to an EXTERNAL
     subroutine still costs". Measure the off-path cost on the double-gyre bench.
6. **Tilt:** replace `dbg_tilt_mode` / `dbg_store_bt_shift` with a capture kernel in `rdb_ocean_dyn.F90`
   (gated on the knob) and an add in `ice_dyn_c_step` after `dync_ssh_impl` (after
   `dync_ssh_load_impl` under `ice_load`). Ghosts: the shift is a centre field, filled over the full
   array from `bt_eta`/`bt_eta_end`. Check that those ghosts are valid at capture time; the BT exit
   seam freshen suggests they are, on both `bt_halo` paths.
7. **Remove** `dbg_tilt_mode` (and the avg2 / off modes) and every `dbg_*` symbol.

## 4. Tests

- **Engine reproducer** (new `tests/test_cice_ice_ocean_flip.F90` or a case in `test_cice_dyn_c_engine.F90`):
  - **Setup** (`tmp_local_artifacts/ice_flip/wout_none.toml`): 24×16 closed basin, 20 m flat, nz=20,
    dx=6.5 km, dt=900, f=−1.4e-4, ice conc 0.7 × 5.5 m, free drift (`rheo_area_min = 1.1`),
    wind_stress_x = 3.0, `dyn_scheme = "cice_c"`, `ndte = 120`.
  - **Assert:** with both knobs ON, the rms of `(η^{n+1} − 2η^n + η^{n−1})/4` stays < 1e-2 m over 2 days.
  - **Negative control:** both OFF, the same quantity exceeds 0.1 m. It is ~0.27 m by ~33 h at 3 N/m²,
    so keep the run ≥ 1.5 days or use the 1.5 N/m² onset numbers.
  - Each knob alone must not pass (documents that both are needed).
  - **Runtime:** ~10 min at 4 days on a GH200; cut to the shortest window that separates ON from OFF.
- **Kernel unit test** for the surface-row fold: one column, no viscosity. The solve must equal the
  closed form `u_new = (u + dt·λ/h·u_ref)/(1 + dt·λ/h)` exactly.
- **Decomposition bit-identity** (`tests/mpi/test_ocean_decomp_bitid_mpi`): add the knobs to the
  `cice_ice*` cases (or a new `cice_ice_implicit` case) on every px×py split, **including the tripolar
  fold** (`cice_ice_fold*`, px = 1 and px > 1) and the checkpoint/resume leg. Add a negative control
  that skips the new face exchange.
- **Restart:** `restart_bit_exact`-style leg with the knobs ON.
- **Compatibility matrix:** run `tests/regression/compat_matrix.py` (CPU, `--mpi-build-dir`) since a
  knob is added (and defaults may change).

## 5. Before merging

`pre-commit run --all`, fortitude, full `ctest -R rdb` on the GPU build (**no `-j`**; one GPU per rank
for the MPI tests, `CUDA_VISIBLE_DEVICES` pinned per rank), and the docs:
- `docs/generated_nml_knobs.md`, regenerated;
- `docs/CAPABILITIES_AND_LIMITATIONS.md` (the ice section);
- `docs/codebase/CONTRACTS.md` if the vdiff seam changes;
- the `!!` docstrings: `rdb_ice_dyn_c` module note (the hand-off paragraph), `rdb_ice_step_cice`
  (stress contract), `vdiff_apply_momentum`;
- CLAUDE.md's ice/vdiff bullets if they mention the hand-off.

No `Claude-Session:` trailer or session URL in commits or the PR.

Delete this file (and the `dbg_*` code) before merging.

## 6. Artifacts (in `roundabout/tmp_local_artifacts/` on the GH200 box, not in the repo)

- `ice_flip/debug_switches_final.patch`: the working debug version (env `RDB_DBG_ICE_IMPL=1`,
  `RDB_DBG_TILT=btmean|avg2|off`).
- `ice_flip/linmodel.jl`: Julia eigenvalues of one coupled step (state η, U, u′, u_ice, τ). It shows the
  negative eigenvalue past −1 (the flip) for explicit drag at |Δu| ≳ 0.5 m/s, h_top ≤ 2 m, which
  implicit drag removes.
- `ice_flip/w_*.toml`, `wout_*.toml`: reproducer cases; `ssh_*.txt` series.
- `so025_10yr/`: the 624-day SO025 run with the debug switches (`so025_10yr.toml`, frozen binary
  `bin/rdb_dbg`, `check/gridscale*.txt`, `movie/`).
