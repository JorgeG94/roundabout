# Cross-cutting contracts of the ocean dyn-core

Read this only when you touch one of the seams below. The per-module contracts are written once, in the
`!!` docstring of the module that owns them; the table at the top says where. What follows the table are
the few rules that have no single owner. If this file and the code disagree, the code wins and this file
is the bug.

## Where each contract lives

| Contract | Owner (read this) |
|---|---|
| Vanished-layer predicate and donor read | header of `src/shared_module_utilities/rdb_vanished_layer.inc` |
| Vanished-layer consumer-substitution table | "One definition, many consumers" below |
| Thin-layer constants `H_VANISHED` / `H_DIV_EPS` | `src/core/rdb_constants.F90` |
| Batched windowed drain (`ppm_h3`): the tracer list (`tb_it`, every tracer with `do_horizontal_advection`) is FROZEN by `continuity_batch_setup` at configure time; a tracer registered after it is never drained | `continuity_batch_setup`, `src/core/ocean/kernels/continuity_ppm/rdb_continuity.F90` |
| Land state (`h = H_VANISHED`, `c = 0`) | `seed_land_tracer_hold_impl` and `ocean_state_seed_land_cells`, `src/core/ocean/state/ocean_state/rdb_ocean_state_seed.F90` |
| `stress_mag` vs `stress_shelf` (two upper-boundary stresses) | module header of `src/parameterizations/vertical/rdb_ocean_surface_stress.F90` |
| PGF reference densities `rho0` vs `rho_ref` | the two members in `src/pressure_force/rdb_ocean_pressure_force.F90` |
| One configured ρ₀ fanned out to forcing + KPP | `configure_ocean_reference_density`, `src/core/ocean/state/setup/rdb_ocean_setup_lateral.F90` |
| `eta_forcing` seam (tide + SAL + surface pressure) | module header of `src/core/ocean/forcing/rdb_ocean_p_surf.F90` |
| `p_top` seam (three pressures, rules for a joining builder) | comment on `p_top` in `src/core/rdb_multilayer_state.F90`; the third consumer (melt liquidus) in `configure_ocean_cavity_melt` |
| `F_slow` seam (which tendencies the fast loop sees) | `sum_slow_tendencies_into_F_slow`, `src/core/ocean/kernels/barotropic/rdb_barotropic_coupling.F90` |
| `bt_rem_u/v` multiplicative accumulator (one resetter) | `reset_bt_rem`, same file |
| Frozen-reference subtraction in the fast loop (PGF `η_PF`, Coriolis `cor_ref`) | `subtract_fast_cor_ref`, `set_cor_ref_velocity`, `set_fast_forcing_eta_pf`, same file |
| Cavity datum (`bt_H_ref = b − z_draft`, counted-once load) | module header of `src/core/ocean/state/rdb_ocean_cavity.F90`; assembly in `configure_ocean_cavity` |
| Sea-ice mask of the CICE port (`ice_cgrid%hm` = wet AND not under an ice shelf): what makes, moves or feeds that ice takes it, not `wet_T` / `wet_mask` (`dync_ssh_impl` and `dync_impl_drag_impl` still read `wet_T` and `wet_u`/`wet_v`, harmlessly: the tilt acts only on faces open to the ice, and the drag carries the ice's face concentration, 0 at the shelf) | module header of `src/core/ice/cice/rdb_ice_cgrid_metrics.F90` |
| Sea-ice mask of the SIS2-derived ice beside a cavity (`ice%ice_mask`, unallocated without one): its kernels take what `ice_select_mask` returns, and both masks come from `ice_open_mask_fill` | `ice_mask` in `src/core/ice/state/rdb_ice_state.F90` |
| Surface-flux component ownership (one writer per component) | module header of `src/parameterizations/vertical/rdb_ocean_surface_flux.F90` |
| Who writes the air temperature and humidity (`atm%tas`, `atm%huss`): `atm_state_update` fills them from the files, then `atm_slab_publish` replaces them (`[ocean.atm_slab]`), then every consumer reads; nobody else writes them. The slab takes the per-step fluxes in `engine_step_ice`, before `engine_step_finalize` turns them into interval means; it applies them to the air it published, before its advection (the wind check comes first, so a refused step changes nothing); the advection is collective and stops every rank together on a wind above `wind_max`. The humidity stays >= 0: vapour a downward flux asks for beyond what a cell holds is withheld and reported as `aslab_evap_clip`. With `flux_reference = "file"`, `atm_slab_input_apply` refills the reference slots at the top of every step, right after the publish (not restart state; the check of the wet cells is collective); the slab diagnostics `aslab_shf`, `aslab_evap` stay the full fluxes | module headers of `src/core/ocean/forcing/rdb_atm_slab.F90`, `rdb_atm_slab_input.F90` |
| No wind on an ice shelf: whoever writes an unmasked stress while the model runs gives `metrics%cover_frac` to the seam refresh, its last step (file, bulk, C API); the sea-ice stress blends mask their own sum | `ocean_seam_refresh_surface_stress`, `src/core/ocean/rdb_ocean_halo_state.F90` |
| Runoff under an ice shelf: `salt_fw` is masked by its writer (all but the runoff), the assembler adds it as it stands and masks the rest; give both the same `cover_frac` | `ocean_surface_flux_fw_virtual_step` and `ocean_surface_flux_assemble`, `src/parameterizations/vertical/rdb_ocean_surface_flux.F90` |
| Real freshwater mass from basal melt | module header of `src/parameterizations/vertical/rdb_ocean_cavity_flux.F90`; summary below |
| Real surface fresh-water mass (P − E, runoff slots) | module header of `src/parameterizations/vertical/rdb_ocean_surface_fw_mass.F90`; summary below |
| Strided-hybrid column loops, scratch buffers | module header of `src/framework/rdb_scratch_3d.F90` |
| Shared per-column kernel workspace (`col_pool` / `col_ipool`): `column_pool_reserve` at setup, `column_pool_ensure` before every launch, scratch only, poison-tested | module header of `src/framework/rdb_column_pool.F90` |
| Shared whole-field call scratch (`fld_pool` / `fld_ipool`): `field_pool_reserve` at setup, `field_pool_acquire` / `field_pool_release` around one call of ONE owner (no nesting), only arrays written and last read inside that call, poison-tested (`RDB_DEBUG_POISON_FIELD_POOL`) | module header of `src/framework/rdb_field_pool.F90` |
| Joining the checkpoint | `ocean_state_build_restart_registry`, `src/core/ocean/state/ocean_state/rdb_ocean_state_restart.F90` |
| Clock, console report and restart cadence of a C API handle: armed by `start_run_services`, advanced only in `rdb_ocean_step`, and the cadence itself is the driver's | `src/api/rdb_ocean_api.F90`; `src/driver/rdb_restart_schedule.F90` |
| Diagnostics are pull-only | module header of `src/core/ocean/diag/rdb_ocean_diag.F90` |
| Order-invariant global sums | `src/framework/rdb_efp.F90` |
| CICE-port ice step order, hook contracts, error enforcement between stage groups | module header of `src/core/ice/coupling/rdb_ice_step_cice.F90` |
| CICE-port transport on several ranks and across the tripolar fold (rank-uniform decisions and a rank-uniform category batch, paired fold-row fluxes for area and tracers (not for upwind), the category-state halo, the seam binding, the T-cell stress pair folded as a vector by `ocean_fold_wrap_centre_vector_pair`) | module headers of `src/core/ice/cice/rdb_ice_transport_seam.F90`, `rdb_ice_transport_seam_comm.F90`, `rdb_ice_transport_cice.F90`; the `row_shift` option of `src/comm/rdb_ocean_fold_exchange.F90` |
| CICE-port multi-rank step (which exchange feeds which stage, rank-uniform statuses and error words, the flux-ghost refresh, the test seam of the negative controls) | module headers of `src/core/ice/coupling/rdb_ice_cice_hooks.F90`, `rdb_ice_step_cice.F90` and `src/core/ice/cice/rdb_ice_errors.F90`, `rdb_ice_transport_seam_comm.F90` |
| CICE-port engine wiring (hook adapters bound to the engine state, run slots, start path, scheme select in `engine_step_ice`) | module headers of `src/core/ice/coupling/rdb_ice_cice_hooks.F90`, `rdb_ice_cice_run.F90` |
| CICE-port ocean-ice flux hand-off (import, window-mean averager + restart tags, `Q_*` adapters, virtual-salt form, shared `heat_ice`/`sw_ice`/`salt_ice` surface-flux components (one slot set for both ice schemes), stress blend + restart mirror, melt-potential cap) | module headers of `src/core/ice/coupling/rdb_ice_import_ocean.F90`, `rdb_ice_flux_avg.F90`, `rdb_ice_cice_adapters.F90` |
| Frazil bank writers (exactly one per outer step, before the ice step: the surface clamp, the column clamp, or suspended frazil), the crystal tracer (registered LAST, own optional restart tag, not in the file's `n_tracers`) and its heat identity | module headers of `src/core/ice/thermo/rdb_ice_frazil.F90` and `rdb_ice_frazil_suspended.F90`; selection in `engine_step_ice` |
| Salinity handed to the equation of state (`density_salinity`): any host shim that evaluates density or stratification takes it instead of `tracers(idx_salinity)%c`; salt users keep the tracer | module header of `src/core/ocean/state/rdb_ocean_density_salinity.F90` |
| CICE-port conservation ledger (stages as named terms, signs, EFP sums and the one cross-rank collective per step, restart scalars (global values), the transport clip record, the zaps, the thin-snow reset, the new-ice energy sign) | module headers of `src/core/ice/coupling/rdb_ice_ledger_terms.F90` (per-stage) (the single-rank whole-step mirror `tests/rdb_ice_ledger.F90` is test support, not a contract module); read [how to read it](../howto/read_ice_ledger.md) |
| Implicit ice-ocean drag (the `lam`/`u_ref` face arrays of `ice_dyn_c_t`, their seam refresh, the `ice_lam_*`/`ice_uref_*` arguments of `vdiff_apply_momentum` forwarded through `ocean_dyn_step[_split]`, the time-mean tilt shift `bt_tilt_shift`) | module headers of `src/core/ice/state/rdb_ice_dyn_c_state.F90`, `src/core/ice/dynamics/rdb_ice_dyn_c.F90` and the `vdiff_apply_momentum` docstring of `src/parameterizations/vertical/rdb_ocean_vdiff.F90` |
| Landfast ice (`ice_fast_t`: where the stop bits are set and who reads them, the closed transport corners `uvm_fast`, ghosts of the flag, the force on the solid earth and its sign, the once-per-step map; the daily indicator and its restart tags) | module headers of `src/core/ice/dynamics/rdb_ice_fast.F90`, `src/core/ice/coupling/rdb_ice_fast_input.F90`, `rdb_ice_fast_ind.F90` |
| Moving ice at open edges (the per-edge `ice_mode` of `ocean_bc_face_tag_t`, the ghosts the transport and the rheology read, the velocity at the edge face and beyond it, the free-drift inflow, the order of the x and y bands around the exchange) | module header of `src/core/ice/dynamics/rdb_ice_obc.F90`; the edge files (their layout, dates and place in the step) in `src/core/ice/coupling/rdb_ice_obc_input.F90` |
| Ocean of a larger model at open edges (the `data_*` arrays of `ocean_bc_state_t`: who fills them and when, on which layers, how the barotropic, baroclinic and tracer edge conditions read them) | module header of `src/core/ocean/boundary/rdb_ocean_obc.F90`; the edge files in `src/core/ocean/io/rdb_ocean_obc_input.F90` |
| WOMBAT-lite slot (`ocean_wombatlite_t`: the 13 registry handles `idx(WL_*)`, registered between `multilayer%init` and `ocean_bc_state_init`, seeded after the last S/T write and before `enter_data`; passive, `budget_id = NONE`. With `sources`: the parameter bundle `wl_params_t` (flat POD, OM3 defaults, passed by value to the kernels, never built in device code) and the light / carbonate work fields `zw radbio radmld htotal co3 co2s omega_c omega_a zeuphot par0 hbl`, allocated by `alloc` after the registry, mapped by `enter_data`, counted in `bytes()` (0 without `sources`), scratch recomputed each call, not restart state. `ocean_wombatlite_source` is called EXACTLY ONCE per thermo interval with `dt = therm_dt`: from `apply_deferred_thermo` after the ideal-age source, else from the `pred_corr` corrector stage next to it (`flux_active`); `ssp_rk2` and the unsplit solver are refused at configure. The source step and the sinking solve read no ghost cell (both are column-local; gate: the NaN-ghost and huge-ghost legs of `test_ocean_decomp_bitid_mpi`); the per-step input kernel `ocean_wombatlite_gas_inputs` reads the surface current at the cell's own `+1` faces, legitimately, after the step's velocity exchange, and a failed carbonate solve stops EVERY rank in the same interval: the solve and the owned-cell failure count are `ocean_wombatlite_carbonate_verdict`, whose max reduction gives every rank the same verdict before the one `error stop`. Inputs: `sf%sw_net` (q_sw component set), `epbl%mld` else `vmix%bl_depth`; dead layers (`h <= H_VANISHED`) are never read or written. With `sinking` (needs `sources`): the sinking tracers `det`, `detfe`, `caco3` are `do_vertical_diffusion = .false.` so `vdiff_apply_tracers` (untouched, the owner of the diffusion matrix and of every other tracer) skips them, and `ocean_wombatlite_sink` (called right after `vdiff_apply_tracers` with the same `dt`, in `apply_deferred_thermo` and in the `pred_corr` corrector stage next to the source, gated on `flux_active`) solves each with the SAME diffusion matrix (`vmix%ks`, else `K_v_tracer`; `vd%use_harmonic`; the face-thickness rule is the one text `src/shared_module_utilities/rdb_face_thick.inc`, included by both `rdb_ocean_vdiff` and `rdb_wombatlite_sink`) plus upwind sinking, owns the three restart-registered sediment pools, the burial ledgers and the sediment iron-floor ledger `fe_sed_floor` (an external iron source) and the speed `wsink` (set by the source step); the sediment remineralisation is deposited into the first live layer from the bed (`rdb_vl_first_live_up`; `k_bot` is not used) by the source step, before the diffusion solve. With `gas_exchange` (needs `sources`): 2-D fields `gx_u10sq gx_openw gx_patm` (the per-step inputs), `gx_acc_wo gx_acc_wop` (the running means of `openw u10sq` and `openw u10sq patm` over the steps of the thermo window, with the host counters `gx_t_acc`/`gx_n_acc`; the ONLY restart state of the exchange, registered optional) and `stf_dic stf_o2 kw_co2 kw_o2 gx_capped` (outputs: the flux, the APPLIED piston velocity after the thin-layer cap, the cap flag), allocated, mapped and counted in `bytes()` only then. The inputs are written by `ocean_wombatlite_gas_inputs` (called by `engine_step` right after `bulk_forcing_apply`, owned cells only, from `atm%uas/vas/psl`, `bulk%open_water` and the surface current; the constant-wind test mode `wind_const >= 0` leaves the allocation defaults) and folded every step into the means by `ocean_wombatlite_gas_accumulate`; the source call turns the means into the effective inputs (`wl_gasex_effective_impl`, which overwrites `gx_u10sq/openw/patm`), reads them, then zeroes the means and the counters (a window with no accumulated step uses the current inputs). The slot is the single writer of its fluxes; the source step evaluates them from the START-of-call surface state (right after the carbonate solve; the piston velocity limited to `h_eff/dt`, `h_eff = max(h_top, hbl)` within the live column, capped cells counted and logged) and deposits them with `rdb_conc_add_source` into the first live layer from the top (`ms%k_top`) at the end of the call; no ghost is read or written, so no seam exchange is added (the tracer halo exchange of the next step carries the deposit); a non-finite flux stops every rank. With `runoff_loads` / `virtual_flux` (need `sources`): 2-D fields `ld_no3 ld_det ld_dic ld_alk` (outputs of the last source call: runoff + virtual flux, mol m-2 s-1), `ld_acc_lr` (the running mean of `sf%lrunoff` over the thermo window, with the host counters `ld_t_acc`/`ld_n_acc`; restart state, registered optional, folded every step by `ocean_wombatlite_step_inputs` called by `engine_step` after `ocean_surface_flux_accumulate`, reset by the source call) and `vf_restore` (the RESTORE-FLUX EXPORT SEAM: the salinity-restoring salt flux in g salt m-2 s-1 after the net-zero adjustment, written by exactly one writer, `ocean_sss_restore_apply` through its optional `f_export` dummy and the twin kernel `sss_export_impl`, which runs just before the restoring's own deposit from the same state; `apply_sw_and_restore` passes `wl%vf_restore` only with `virtual_flux` (it is also allocated, and stays 0, with `runoff_loads` alone), from `apply_deferred_thermo` and `run_stage_split`; the restoring and the source share one call chain per thermo interval on both paths, so the source reads the flux of its own interval; scratch, not state), allocated, mapped and counted in `bytes()` only with a load switch; the loads are assembled and deposited (`rdb_wombatlite_inputs`) after the gas deposit, into the first live layer, owned cells only. With `dust_file` (needs `sources` and NetCDF): 2-D fields `dust_raw` (the reader's blend of the dust flux, scratch, rewritten every step; owned cells only, ghosts and land as the file left them), `dust_acc` (the running mean over the thermo window of `dust_factor x dust_raw`, 0 on land, times the open-water fraction with `dust_under_ice = "open_water"`; with the host counters `dust_t_acc`/`dust_n_acc` restart state registered optional) and `ld_fe` (the flux of the last source call, the budget term), allocated, mapped and counted in `bytes()` only then. `rdb_wombatlite_dust :: wombatlite_dust_configure` registers the file with the shared reader in `engine_setup` before `enter_data` (calendar-year cyclic mode when `[time] start_date` is set, else plain 365-day cyclic), `wombatlite_dust_apply` runs once per outer step in `engine_step` right after `ocean_data_input_update_all(t)` (the reader's freshness contract: `update_2d` with the same `t`) and `ocean_wombatlite_gas_inputs`, and the source call deposits the mean into `fe` of the first live layer after the loads (a non-finite mean on any rank stops every rank first). Only OWNED cells are read or written, so NO seam exchange is added (the next step's tracer halo exchange carries the deposit); a ghost value of `dust_raw`/`dust_acc` is never read. With requested diagnostics (`[ocean.diag] diags` names from `rdb_wombatlite_diags`; needs `sources`): the slab `dg(nx, ny, nz, ndg)` is allocated, mapped and counted in `bytes()` with the other work fields only when `ndg > 0` (not allocated, not mapped, when no process rate is requested; every reader checks `allocated` or runs only with `ndg > 0`), `dg_slot(1:18)` (host, latched from the config string BEFORE `ocean_state_t%init` by `resolve_wombatlite_diag_slots`, 0 = not requested) maps each process rate to its slice, and `ocean_wombatlite_source` hands the by-value bundle `wl_dgmap_t` to `wl_eco_diag_impl`, the single writer (one source text `rdb_wombatlite_eco_body.inc` compiled twice: with no rate requested the plain `wl_eco_impl` runs instead, without the rate bookkeeping), which stores `if (slot > 0)` per live cell (accumulated rates normalised to the call mean, the rest the last sub-step); with `gas_exchange` and `pco2` / `dic_csurf` requested the 2-D `pco2_s`, `csurf_s` are filled by `wl_gasex_surface_diag_impl` right after the flux. The fills (`fill_wombatlite_diag`, registered opt-in in `register_default_diags` only when requested and the part is on) are pull-only copies, NaN where there is no water; no `diag%send` in a kernel, no collective, no restart state. The `co2_file` series is two host arrays `co2_t`, `co2_v` read by `rdb_wombatlite_co2_file :: wombatlite_co2_configure` in `engine_setup`; `ocean_wombatlite_source` interpolates it at `t_step_end - dt/2` (`t_step_end` is stamped by `ocean_wombatlite_step_inputs`) into the scalar passed in place of `xco2`) | module headers of `src/bgc/rdb_wombatlite_types.F90`, `src/bgc/rdb_wombatlite.F90`, `src/bgc/rdb_wombatlite_light.F90`, `src/bgc/rdb_wombatlite_eco.F90`, `src/bgc/rdb_wombatlite_sink.F90`, `src/bgc/rdb_wombatlite_gasex.F90`, `src/bgc/rdb_wombatlite_inputs.F90`, `src/bgc/rdb_wombatlite_dust.F90` and `src/parameterizations/vertical/rdb_ocean_sss_restore.F90` |
| Who reads / writes what in each slot | the `!!` docstring of each slot type, composed in `src/core/ocean/state/rdb_ocean_state.F90` |

## Conventions that apply everywhere

**Indexing.**
- Layers are bottom-up (ROMS style): `k = 1` is the bed, `k = nz` is the surface layer.
- `u_face_x(i,j,k)` sits on the face between cells `(i,j)` and `(i+1,j)`; its array runs from `i = 1` (west
  outer wall) to `i = nx+1` (east outer wall). `v_face_y` is the same in `j`.

**`is_init`.** Every slot type carries `logical :: is_init = false`. `init` sets it only after every
allocation and device attachment succeeded; `destroy` clears it before releasing anything. Always test
`slot%is_init`, never `allocated(slot%some_array)`: `allocated` sees only the host pointer, so it is true
for arrays that exist on the host but are not on the device yet. It is also the right guard against
double-init and use-after-destroy.

**Memory gating of default-off closures.** EPBL, kappa-shear, tidal mixing, GM, Redi, MLE, VarMix, MEKE and
the isopycnal slopes allocate only when their `enable` flag is set.
- Latch `enable` in `init_from_config` before `init`, so `if (this%slot%enable) call this%slot%init(...)`
  can read it.
- Gate the matching `enter_data` / `exit_data` calls in the parent walk the same way; those bodies carry no
  internal `allocated` guard.
- Add every array to the slot's `bytes()` through `arr_bytes`, so a gated-off slot counts 0 and the upfront
  memory report (reconciled against the measured device map) stays quiet.
- A gate *inside* a live slot (a scheme-variant buffer such as the FV_MOM6 reconstruction stack, or
  `continuity_t%windowed_advection`) follows the same shape, with two extra obligations. Prove per buffer,
  at the call site, that it is unreachable when not allocated: under `mem:separate` an unallocated array in
  a `do concurrent` does not reliably fault, it can read stale host data and give a plausible wrong
  answer; use a structural proof (a dispatch that returns before the buffer is named, or a consumer that
  already `error stop`s on the wrong variant). And default the gate to allocate-everything: direct
  `slot%init(...)` calls in tests set the discriminator *after* `init`, so only `init_from_config` turns
  the saving on. Where the discriminator is re-derived later, compare it to the latched value and
  `error stop` on a mismatch.

**One ρ₀.** `[ocean.ic] rho_0` lands on `eos%rho0`, the Boussinesq reference density of record.
Every slot that carries its own `rho0` copy must be assigned from it in its `configure_ocean_*` (or in
`configure_ocean_reference_density` for surface flux, surface stress, vmix and geothermal). A copy with a
type default that nothing assigns compiles, runs and conserves, and silently scales a force by
`1035/ρ₀`. `ocean_vmix_t%rho0` is read on the device, so it is correct only because the configure pass
runs before `ocean_state_enter_data`; anything that writes it later owes an `!$acc update device`.
`RHO_WATER` (console statistics, OBC mass flux, ice), `[ocean.ice] rho_ocean`, the melt law's own
constants and the `ICE_RHO_*` constants are deliberately *not* copies of ρ₀.

**Thin layers.** `H_VANISHED` (1.5e-4 m) is a skip/merge marker, never a positivity floor. `H_DIV_EPS`
(1e-20) is pure 1/0 armour. The runtime `angstrom_h` floor (`[ocean.isopycnal]`, Lagrangian only) lifts
`h`, so it injects volume (non-conservative by a bounded amount per floored cell); the tracer update divides by the stored floored
thickness, so tracer content is kept and `c` is diluted (an overdrawn cell keeps `c`). Not yet supported with
`dt_tracer_advect_ratio > 1` (refused).

**Tracer storage and vanished layers.** Tracers are stored as concentration `c`; the content `h*c` is formed
only for budgets and console totals. A layer at or below `H_VANISHED` keeps its last `c`: deposits into it are
refused (budgets book only the accepted amount), horizontal-diffusion faces and KPP non-local interfaces next
to it are closed, shortwave passes through it to the deepest live layer, and remap bounds the new `c` by the
source cells that contributed. A reader that integrates its `c` over water it does not occupy goes through
`rdb_vl_column_conc`. Full list: "Vanished layers" in `src/core/ocean/README.md`.

**Land.** A land T-cell holds `h = H_VANISHED` exactly and `c = 0` exactly, at `t = 0` and at every
step. The seed hands the budget latch the state every later step will have; any other seeded land content
is discarded by the first regrid, un-budgeted, and shows up as a step in the console error between
step 0 and step 1. Land is isolated from wet cells bit-for-bit
(`test_ocean_cavity_grounded_budget`). A grounded ice-shelf column goes through the wet mask, never a thin
film.

**Boundary-layer friction velocity.** KPP and EPBL both read `u*² = (stress_mag + stress_shelf)/ρ₀` and
nothing else. A new upper-boundary stress joins by the same test the `p_top` seam uses: if it is derived
from `tau`, it belongs in `stress_mag` and its writer owes `ocean_surface_stress_refresh_mag`; if it is a
separate momentum flux across the ocean top, it gets its own always-allocated companion and an inline
per-step fill, never a fold into `stress_mag`.

**One definition, many consumers.** Never hand-roll a vanished-layer test; use
`rdb_vl_*` from `rdb_vanished_layer.inc`. A filler's stored `c` is only safe where it is multiplied by
the filler's own thickness. A reader that integrates it over live water reads the donor's `c` through
`rdb_vl_column_conc`: the FV-MOM6 cross-face Boole integral
(`test_ocean_pgf_insitu :: open_step_filler_faces_*`), the BBL stratification and Redi. The FV-lite /
FV-Wright `rho_face*dz_centre` correction has the same hazard and does not read the donor yet.

Substituting something other than the donor's `c` is legal when the consumer answers a different
question. These consumers must NOT go through `rdb_vl_column_conc`; add any new one here:

| Consumer | Substitution on a vanished layer | Why |
|---|---|---|
| `rdb_eos` (`eos_*_impl`) | reference T/S, `rho = rho0` | a filler must not perturb the PGF density column |
| `rdb_ocean_sponge` | nearest massive layer | the relaxation target must be a physical water mass |
| diagnostic fills, `rho_layer`, MLD | NaN, or never marks | a plot shows a gap; a filler's `rho0` is no pycnocline |
| `rdb_ocean_pseudo_salt` deviation | NaN | 0 is the perfect score, and a filler must not read as one |
| diagnostic output-vcoord remap | zero weight | a NaN would be smeared over the target cells |
| `rdb_ocean_cavity_flux` sampler | `cycle` | a filler carries no water to melt against |
| `rdb_ocean_kappa_shear` | massless merge | the solve needs a well-conditioned grid |
| `rdb_ocean_pressure_force` (`linear_dpa_face`) | the two-column average for the whole face | the exact form would multiply a filler's `rho0` by the live side's thickness |

**Kernels stay diagnostic-agnostic.** No `diag%send` in a kernel. New derived quantities go into the diag
registry as a fill.

**Global integrals.** A plain `reduction(+:)` plus allreduce drifts at round-off across decompositions.
Use the EFP seam (`rdb_efp`, `halo_allreduce_efp_list`) for any integral that must be rank-count
reproducible, and `efp_real_diff` for a difference against a latched reference.

## Surface flux: which paths change real column mass

The mass-flux components (`evap`, `lprec`, `fprec`, `vprec`, `lrunoff`, `frunoff`, `seaice_melt`) and
their `heat_content_*` companions are enthalpy and salt bookkeeping only. They do not change column mass.
The latent heat of fusion of a frozen flux is its own heat component, `q_fus` (`-L_f*fprec`, written by whoever writes `fprec`) or `q_fus_rof` (`-L_f*frunoff`, written by the runoff reader, `[ocean.dataovr] frunoff`), kept apart from `heat_content_fprec` so it stays charged whatever the mass treatment does.

| Path | Real column mass? |
|---|---|
| Ice-shelf basal melt, `[ocean.cavity_melt] freshwater = "mass"` | Yes. The only one. |
| Ice-shelf basal melt, `freshwater = "virtual"` (default) | No |
| Sea ice (`salt_ice`, `heat_ice`, `sw_ice` through the coupler), `freshwater = "none"`/`"virtual"` | No. Virtual. |
| Sea ice, CICE-port, `freshwater = "mass"` (`seaice_melt = fresh`, `salt_ice = 1000*fsalt`; weight on `p_surf` via `[ocean.psurf] ice_load`) | Yes (same step as the atmosphere's; named terms: the ice's salt mass, `H_mass_conv`) |
| The seven atmospheric/river mass-flux components, `[ocean.forcing] freshwater = "virtual"`: their net `F` is the virtual salt flux `salt_fw`, no mass | No |
| The same components, `freshwater = "mass"` (open-ocean `lprec`, `fprec`, `evap`, and `lrunoff`/`frunoff` from `[ocean.dataovr]`; `seaice_melt` is written by the CICE-port hand-off; `vprec` has no filler) | Yes (`ocean_surface_fw_mass_step`, module `rdb_ocean_surface_fw_mass`) |

**Surface fresh-water mass (`[ocean.forcing] freshwater = "mass"`).** Ownership and order, all in the
module header of `src/parameterizations/vertical/rdb_ocean_surface_fw_mass.F90`:
- The assembler (`ocean_surface_flux_assemble`) is the ONE writer of `sf%fw_net` (the net open-ocean flux
  snapshot, kg m-2 s-1, into the ocean) and `sf%Q_salt_tracer` (`Q_salt` without the virtual `salt_fw`).
  Both are carried between thermo steps (restart state `sf_fw_net`, `sf_Q_salt_tracer`) and seam-exchanged
  with `Q_heat`/`Q_salt` (`ocean_seam_refresh_surface_flux`). The mass step reads the snapshot, never the raw
  components (bulk forcing rewrites them every outer step, before the assembly of the same thermo step).
- `ocean_surface_fw_mass_step` runs immediately after EVERY `ocean_surface_flux_apply_tracers`: `run_stage`,
  `run_stage_split` and `apply_deferred_thermo` (the cavity's step is not there). It is the one writer of
  `h_layer` for this flux; it does not touch T, books `dh_k·T_k` into `ms%heat_budget_surface`, and keeps the
  content of every other tracer (`c ← c·h0/hn`). The applied (not requested) volume is booked into the EFP
  accumulator `ms%mass_src_efp` over owned cells; the console adds it to `ms%mass_src`.
- `Q_salt` (incl. the virtual `salt_fw`) stays what KPP/EPBL read for `B_0`; only the tracer deposit reads
  `Q_salt_tracer`.
- Sea ice (CICE-port): `ice_cice_to_surface_flux` is the one writer of `seaice_melt` (= window-mean `fresh`) and
  `salt_ice` (= `1000*fsalt`, no dilution) under mass; `seaice_melt` reaches the ocean ONLY through `fw_net` (and
  `salt_fw` for the buoyancy), never a second consumer. The engine hook keeps the rain-through term in `fresh`.
  `sf%p_ice_load` is written ONLY by `ocean_surface_flux_apply_ice_load` (full overwrite, owned cells, seam ghosts
  exchanged, called by `engine_ice_load_refresh` at the end of an `engine_step` that DELIVERED the water: `delivered` is
  latched BEFORE the dynamics advance the cadence counter, so the load is built from the ice state the delivered water
  came from -- in-stage: hand-off of ice step `kN-1`, delivered `kN`; deferred: hand-off of ice step `kN-2`, delivered
  `kN-1`). `sf%p_surf` is the ONE assembled total, a full overwrite over the whole array (ghosts included) by
  `ocean_surface_flux_assemble_p_surf`: `(p_surf_seed | p_surf_atm [atm_load]) + p_ice_load [ice_load]`, at the top of
  `engine_step` and again after every load refresh. Under `[ocean.psurf] obc_inverse_barometer` the assembly at the top of
  `engine_step` (not the later ones) is followed by `p_surf_open_edges`: land at the reference pressure, the ghosts beyond
  open edges as copies of the edge cell. Every part is seam-valid first (`p_surf_atm`, written by the bulk
  forcing on owned cells only, is exchanged under `atm_load`). `ice_load` alone never adds the atmosphere. Restart state
  `sf_p_ice_load`/`sf_p_ice_valid`. `ice_dyn_c_step` adds `p_surf/(rho0 g)` to the ssh its tilt reads (after the time-mean shift `bt_tilt_shift`, `[ocean.ice_dyn] tilt_ssh`).
  `ice_load_balance_ic` (cold start only, `engine_ice_load_start`) thins every layer of a column by the displaced water
  `p_ice_load/(rho0 g)`; the deferred order's first hand-off (`N-1` ice steps) is scaled by `t_acc/therm_dt`
  (`ice_cice_apply_window`, `t_first_window`) so the ocean spends what the ice booked.
- `ocean_dyn_step_split` re-derives `bt_eta = Σh − bt_H_ref` right before the ALE remap (which takes
  `h_ref = Σh − bt_eta`); without it the z*/z_fixed target is built on `H + dh`.

Under `"mass"` the melt is a Boussinesq volume source, `dh = m·dt/ρ₀`, added to `h_layer(:,:,nz)` by
`ocean_cavity_mass_step` in the stage, at thermo cadence, just after the surface-flux apply.
- Nothing is added to the barotropic forcing. `derive_bt_from_layers` rebuilds
  `bt_eta = Σh − bt_H_ref` at the top of every stage, so the volume appears in `bt_eta` one stage later.
  `bt_H_ref` stays static (it is the ice-base-to-bed datum, not a sea level).
- `ms%p_top` is prescribed and does not respond. In a closed domain the extra volume is a real sea-level
  rise, which is why `volume_compensation = "uniform_open_ocean"` exists.
- `t_far`, `s_far`, `t_b`, `s_b` and `s_ice` are in the model T/S convention (CT/SA under `cons_abs`), so
  this step needs no conversion. Only the solver call in `ocean_cavity_flux_step` sees θ/SP, on the
  liquidus from `cavity_liquidus_eos`. Never hand the solver the model `eos_t`: `S_b` reads its linear
  coefficients and `T_b` its `tfreeze_form`.
- Budgets: `multilayer_state_t%mass_src` is the tracked source, accumulated with the same per-stage weight
  as `mass_out`, so the console residual `(M − M₀) + mass_out − mass_src` stays at round-off while the
  total grows. Salt and heat ride the existing `salt_budget_surface` / `heat_budget_surface`.

## Adding a seam: the short checklist

1. Decide which existing seam your quantity belongs to (table above) before adding a new one. The test is
   usually "what is it derived from, and who rebuilds it".
2. Write the contract in the `!!` docstring of the owning module, not here and not in a README.
3. Add a test that fails when the contract is broken (an analytical or bit-identity test). The existing
   gates are named in each owner's docstring.
4. If your change touches a row of the table above, update that owner in the same PR.
