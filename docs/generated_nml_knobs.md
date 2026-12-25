### [sim]

Simulation-regime selector.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `sim_type` | `"ocean"` |  | Simulation regime (ocean is the only regime this build ships) |

### [grid]

Structured-grid geometry.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `nx` | `200` |  | Number of physical cells in x |
| `ny` | `1` |  | Number of physical cells in y |
| `dx` | `1.0` | m | Cell size in x |
| `dy` | `1.0` | m | Cell size in y |
| `nghost` | `3` |  | Ghost cells on each side |

### [time]

Time-integration controls.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `t_end` | `1.0` |  | Simulation end time (in time_unit) |
| `cfl` | `0.45` |  | CFL number for adaptive timestep |
| `dt_max` | `1.0e+10` | s | Maximum allowable timestep |
| `dt_fixed` | `0.0` | s | Fixed timestep (0 = adaptive CFL) |
| `cfl_interval` | `1` |  | Recompute CFL timestep every N steps |
| `time_unit` | `"s"` |  | Unit for the long-time fields: s/min/hr/day/year |
| `start_date` | `""` |  | Proleptic-Gregorian date t=0 corresponds to ('' = plain relative clock, bit-identical) |
| `calendar` | `"gregorian"` |  | Calendar backing start_date |

### [mpi]

MPI domain decomposition.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `px` | `1` |  | MPI processes in x |
| `py` | `1` |  | MPI processes in y |
| `x_widths` | `[-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0]` |  | Optional tile-column widths in cells, west to east: exactly px whole numbers >= 1 summing to nx, the first px entries (the rest stay -1; set px explicitly, it is not auto-factored); unset = even split. Narrow the strips whose columns cost the most (load balance). The narrowest width, not nx/px, then bounds nghost, the tripolar-fold width rule and bt_halo |

### [logging]

Logger verbosity + status cadence.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `log_level` | `"info"` |  | Log verbosity |
| `status_interval` | `0.0` |  | Status-print cadence (in time_unit; 0 = every 100 steps) |

### [vcoord]

Vertical-coordinate + ALE-remap controls.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `vcoord_type` | `"sigma"` |  | Vertical coordinate type |
| `thickness_config` | `"sigma"` |  | Initial layer-thickness profile (ocean path) |
| `remap_method` | `"ppm"` |  | Vertical remapping method |
| `zstar_h_surf_target` | `0.0` | m | z*-full: target surface-layer thickness (0 = auto) |
| `zstar_stretching` | `"log"` |  | z*-full: surface-concentration stretching |
| `zstar_h_min` | `1.0e-4` | m | z*-full: vanishing-layer floor |
| `zstar_n_surf` | `0` |  | z*-full: number of fine near-surface layers (0 = auto) |
| `rho_ref_pressure` | `2.0e+7` | Pa | rho-coord: reference pressure for potential density |
| `rho_target_light` | `1020.0` | kg/m^3 | rho-coord: lightest (surface) target density |
| `rho_target_dense` | `1030.0` | kg/m^3 | rho-coord: densest (bed) target density |
| `rho_target_profile` | `"uniform"` |  | rho/hycom target densities: uniform (rho_target_light..rho_target_dense linspace) or list (rho_target_list) |
| `rho_target_list` | `[-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0]` | kg/m^3 | rho_target_profile='list': interface densities, lightest first (exactly nz_layers+1 entries) |
| `regrid_time_scale` | `0.0` | s | ALE regrid grid time-filter timescale (0 = jump to target) |
| `remap_vel_conserve_ke` | `false` |  | ALE velocity remap: KE-conserving baroclinic-anomaly rescale |
| `remap_boundary_extrap` | `false` |  | ALE remap: linear-exact one-sided reconstruction in the k=1/k=nz boundary cells (MOM6 BOUNDARY_EXTRAPOLATION) |
| `remap_nonuniform_weights` | `false` |  | ALE remap: non-uniform-grid PLM slope + PPM edge weights (Colella-Woodward 1984 eqs 1.6-1.8) instead of the equal-thickness specialisations |
| `remap_kernel` | `"stream"` |  | ALE tracer-remap kernel: stream (k-parallel, no column stacks) or reference (stack oracle); same concentration-form semantics |
| `remap_check_preconditions` | `false` |  | ALE remap: fail loud when a column violates the overlap sweep's preconditions (non-negative thicknesses, matching column totals) |
| `zfixed_closed_faces` | `false` |  | z_fixed / zstar / zstar_full partial steps: close every face whose layer is an inert filler on either side (z-level wall, free-slip) |
| `z_fixed_profile` | `"uniform"` |  | z_fixed / zstar levels / hycom z* floor nominal layer-thickness profile: uniform (max_depth/nz), list (z_fixed_dz) or tanh stretching |
| `z_fixed_dz` | `[-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0]` | m | z_fixed_profile='list': nominal layer thicknesses, surface first (exactly nz_layers entries). tools/vgrid_to_dz.py converts a MOM6 ocean_vgrid.nc (or a plain interface-depth list) into a ready-to-paste block of this knob -- e.g. ACCESS-OM3's 75-level z* grid, used with vcoord_type='zstar' |
| `z_fixed_dz_top` | `2.0` | m | z_fixed_profile='tanh': surface-layer nominal thickness |
| `z_fixed_tanh_center` | `0.5` |  | z_fixed_profile='tanh': transition centre, fraction of the layer-index span (0 = surface, 1 = bed) |
| `z_fixed_tanh_width` | `0.25` |  | z_fixed_profile='tanh': transition width, fraction of the layer-index span |

### [physics]

Barotropic physics: bottom drag, wind stress, Coriolis.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `manning_n` | `0.0` |  | Manning roughness coefficient |
| `wind_stress_x` | `0.0` | Pa | Surface wind stress in x |
| `wind_stress_y` | `0.0` | Pa | Surface wind stress in y |
| `coriolis_f` | `0.0` | 1/s | Coriolis parameter f |

### [output]

File output, I/O server, forcing/restart/gauge files.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `output_to_file` | `false` |  | Enable file output (NetCDF snapshots) |
| `output_dir` | `"./output"` |  | Directory for output files |
| `restart_interval` | `0.0` | s | Time between restart writes (0 = none) |
| `compress_output` | `false` |  | Deflate-compress NetCDF output |
| `compress_level` | `1` |  | Deflate level (1=fast, 9=max) |
| `use_io_server` | `false` |  | Dedicate one MPI rank per node as I/O server |
| `bathymetry_file` | `""` |  | NetCDF bathymetry file (empty = flat) |
| `restart_file` | `""` |  | Restart file for warm start (empty = cold). Diagnostic mean/max/min windows restart empty: checkpoint on an output boundary to keep the first one whole |

### [boundary]

Boundary conditions, tidal forcing, inflow/discharge/sponge/nesting.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `bc_west` | `"wall"` |  | West boundary type |
| `bc_east` | `"wall"` |  | East boundary type |
| `bc_south` | `"wall"` |  | South boundary type |
| `bc_north` | `"wall"` |  | North boundary type |
| `n_tidal_constituents` | `0` |  | Active tidal constituents (0 = legacy single) |
| `tidal_amp` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | m | Constituent amplitudes |
| `tidal_phase` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | rad | Constituent phases |
| `tidal_omega` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | rad/s | Constituent angular frequencies |
| `inflow_salinity` | `-1.0` | PSU | Inflow salinity (<0 = zero-gradient) |
| `inflow_temperature` | `-999.0` | degC | Inflow temperature (<0 = zero-gradient) |
| `sponge_width` | `0` |  | Sponge layer width in cells |
| `sponge_strength` | `0.0` | 1/s | Sponge relaxation rate |

### [tracer]

Salinity + temperature IC/EOS/bounds, sediment transport.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `initial_salinity` | `35.0` | PSU | Initial salinity (uniform IC) |
| `S_ref` | `0.0` | PSU | EOS reference salinity |
| `beta_S` | `0.78` | kg/m^3/PSU | Haline contraction coefficient |
| `S_min` | `0.0` | PSU | Lower physical bound for salinity |
| `S_max` | `40.0` | PSU | Upper physical bound for salinity |
| `kappa_S_bg` | `1.0e-5` | m^2/s | Background vertical salinity diffusivity |
| `S_init_surface` | `0.0` | PSU | Initial surface salinity at k=nz (linear-in-layer stratified IC; needs S_init_bottom non-zero too) |
| `S_init_bottom` | `0.0` | PSU | Initial bed salinity at k=1 (linear-in-layer stratified IC; needs S_init_surface non-zero too) |
| `initial_temperature` | `15.0` | degC | Initial temperature (uniform IC) |
| `T_ref` | `15.0` | degC | EOS reference temperature |
| `alpha_T` | `0.17` | kg/m^3/degC | Thermal expansion coefficient |
| `T_min` | `-2.0` | degC | Lower physical bound for temperature |
| `T_max` | `40.0` | degC | Upper physical bound for temperature |
| `kappa_T_bg` | `1.0e-5` | m^2/s | Background vertical temperature diffusivity |
| `T_init_surface` | `0.0` | degC | Initial surface temperature (stratified IC) |
| `T_init_bottom` | `0.0` | degC | Initial bed temperature (stratified IC) |

### [initial_condition]

Coastal initial-condition selector + parameters.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `h0` | `1.0` | m | Background depth (gaussian_hump IC) |

### [nonhydrostatic]

Non-hydrostatic / multilayer: CG-Poisson, PP81/KPP/k-eps vmix, Smagorinsky, BPG, mode split.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `nz_layers` | `2` |  | Number of sigma layers |
| `use_multilayer` | `false` |  | Enable coupled hydrostatic vertical layers |
| `rho_0` | `1000.0` | kg/m^3 | Reference density for EOS |
| `kpp_ri_crit` | `0.3` |  | Critical bulk Richardson number for KPP BL-depth |
| `kpp_cs_nonlocal` | `6.3` |  | KPP non-local (counter-gradient) transport coefficient |
| `kpp_c_vt2` | `1.8` |  | KPP V_t^2 unresolved-turbulence coefficient (0 = off) |
| `hdiff_kappa` | `0.0` | m^2/s | Horizontal tracer diffusion coefficient (COASTAL path only; ocean's along-coordinate equivalent is [ocean.hdiff] kappa_h) |

### [ocean.kappa_shear]

JHL08 shear-driven interior turbulence (kappa-shear).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (requires use_closure + thermodynamics) |
| `ri_crit` | `0.25` | nondim | Critical Richardson number |
| `shearmix_rate` | `0.089` |  | Shear source-rate coefficient |
| `fri_curvature` | `-0.97` |  | Ri-function curvature in the shear source |
| `c_n` | `0.24` |  | TKE decay-rate coefficient vs stratification N |
| `c_s` | `0.14` |  | TKE decay-rate coefficient vs shear S |
| `lambda` | `0.82` |  | Buoyancy mixing-length-scale coefficient |
| `lz_rescale` | `1.0` |  | Boundary-distance length-scale rescale factor |
| `kappa_0` | `1.0e-7` | m^2/s | Background diffusivity (pre-step kappa) |
| `kappa_seed` | `1.0` | m^2/s | Iteration seed diffusivity |
| `kappa_trunc` | `1.0e-9` | m^2/s | Diffusivity truncated to 0 below this |
| `tke_bg` | `0.0` | m^2/s^2 | Background TKE (Q denominator floor) |
| `tol_err` | `0.1` |  | Picard convergence tolerance |
| `max_inner_it` | `50` |  | Inner Picard iteration cap |
| `max_substep_it` | `13` |  | Outer adaptive-substep iteration cap |
| `dt_refine_trials` | `5` |  | Refinement trials of the adaptive time-step search after its halving pass (5 = reference scheme) |
| `active_window` | `false` |  | Picard sweeps over the active patches (source or live seed, widened by active_window_margin) instead of the whole live column; not bitwise the full sweep |
| `active_window_margin` | `3` |  | Interfaces added on each side of an active patch (inert unless active_window) |
| `longest_first` | `false` |  | Schedule columns longest-first (previous call's cost) so expensive columns do not form the kernel tail; bitwise |
| `diag_counters` | `false` |  | Per-column iteration counters (Picard iterations, substeps, step-search trials, cap hits, min Ri) for the ks_* diagnostics and an end-of-run summary; measurement only, bitwise |
| `load_balance` | `false` |  | Cross-rank load balancing: heavy ranks ship whole rows of columns to light ones (plan from the previous call's costs); bitwise |
| `load_balance_log` | `false` |  | DEV: compute and log the cross-rank kappa-shear load-balance plan each call (nothing moves) |
| `load_balance_selftest_rows` | `0` |  | DEV: round-trip the first N owned rows per rank through the packed-record (load-balancing) path on the same rank; 0 = off |
| `src_max_chg` | `10.0` |  | Adaptive-dt source-change tolerance band |
| `prandtl_turb` | `1.0` |  | Kv = prandtl_turb * Kd into the momentum solve |
| `vel_underflow` | `0.0` | m/s | Velocity snap-to-zero magnitude |
| `massless_merge` | `false` |  | Merge vanished (<H_VANISHED) layers onto the massive sub-grid before the column solve (default off; identity columns bypass) |
| `massless_dz_mom6` | `false` |  | With massless_merge: merge layers thinner than MOM6's 0.1*sqrt(dt*kappa_0) (KAPPA_SHEAR_ELIM_MASSLESS), not only the vanished ones |
| `restrictive_tolerance_check` | `false` |  | Adaptive-substep halving accepts only inside the narrower tolerance band (MOM6 USE_RESTRICTIVE_TOLERANCE_CHECK) |
| `at_vertex` | `false` |  | Solve the JHL08 columns at C-grid corners (vorticity points) from the native face velocities: corner Kd averaged back to tracer points, corner Kv averaged onto the velocity faces (MOM6 VERTEX_SHEAR) |
| `vertex_geometric_mean` | `false` |  | Geometric (vs arithmetic) mean in the corner->centre Kd average (MOM6 VERTEX_SHEAR_GEOMETRIC_MEAN) |
| `vertex_geomean_kdmin` | `0.0` | m^2/s | Floor applied to each corner Kd before the geometric mean (inert unless vertex_geometric_mean; OM5 configs use 1e-9) |

### [ocean.slopes]

Isopycnal (neutral) slope diagnostics (Griffies 1998).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (diagnostic; default off ⇒ no-op) |
| `kd_smooth` | `1.0e-6` | m^2/s | Vert-fill smoothing diffusivity (× dt fills massless layers) |
| `min_dz_for_n2` | `1.0` | m | Minimum layer thickness floored in the N²/drdz denominator |

### [ocean.gm]

Gent-McWilliams thickness diffusion (eddy bolus transport).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (requires [ocean.slopes] enable; default off ⇒ no-op) |
| `khth` | `0.0` | m^2/s | Thickness diffusivity KhTh (constant-fill; production 1e2-1e3) |
| `khth_max_cfl` | `0.1` | nondim | Fraction of the diffusive CFL the face KH may use |
| `khth_slope_max` | `0.01` | nondim | Slope magnitude above which the safe-streamfunction blend takes over |
| `use_ebt_struct` | `false` |  | EBT vertical structure of KhTh (KHTH_USE_EBT_STRUCT; needs wavespeed use_ebt; default off) |
| `use_fgnv` | `false` |  | Solve the FGNV (2010) vertical BVP for the GM streamfunction (KHTH_USE_FGNV_STREAMFUNCTION; needs wavespeed) |
| `fgnv_filter_scale` | `1.0` | nondim | FGNV smoothing-term scale: c^2 = scale*c^2, psi_unlim amplified by (1+scale) (FGNV_FILTER_SCALE, > 0) |
| `fgnv_c_min` | `0.0` | m/s | FGNV_C_MIN, accepted for parity but not applied (>= 0) |
| `fgnv_strat_floor` | `1.0e-15` | nondim | FGNV N^2 floor as a fraction of Omega: N^2 >= (floor*Omega)^2 (FGNV_STRAT_FLOOR, > 0) |
| `gm_src_form` | `"local"` |  | MEKE's GM energy source: 'local' = rho0/4 KH S^2 N^2 h (default); 'work' = PE release by the final bolus transports (MEKE_GM_SRC_ALT=False) |

### [ocean.redi]

Redi continuous neutral (along-isopycnal) tracer diffusion.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (default off ⇒ no-op; augments hdiff_tracer) |
| `continuous` | `true` |  | Continuous variant (discontinuous deferred R4; false rejected) |
| `khtr` | `0.0` | m^2/s | Redi neutral diffusivity KhTr (production 1e2-1e3) |
| `tracer_batch` | `4` |  | Tracers per launch in the fast neutral-diffusion path (memory grows with it; bitwise for any value) |
| `check_diffusive_cfl` | `false` |  | Subcycle Redi so the explicit-diffusion CFL stays <= 1 per pass (default off) |
| `max_diffusive_cfl` | `-1.0` | nondim | Redi: cap face coefficients at this cell CFL (<=0 off; OM3 2.0) |

### [ocean.varmix]

Spatially-varying GM/Redi lateral-diffusivity coefficients.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (requires slopes + wavespeed; default off ⇒ GM uses const khth) |
| `use_visbeck` | `false` |  | Add the Visbeck/Eady khth_slope_cff·L²·SN baroclinicity term |
| `resoln_scaled_khth` | `false` |  | Scale the assembled KhTh by the resolution function |
| `resoln_scaled_khtr` | `false` |  | Scale the assembled KhTr by the resolution function |
| `gill_equatorial_ld` | `true` |  | Gill (1982) equatorial-Ld convention (factor 2 in beta_dx2) |
| `interpolate_res_fn` | `false` |  | Interpolate centre Res_fn to faces (else interpolate cg1, MOM6 default) |
| `kh_res_fn_power` | `2` |  | Resolution-function power p (integer >= 1; 2 is the production form) |
| `kh_res_scale_coef` | `1.0` | nondim | Resolution-function alpha ((alpha·cg1)^p denominator coef) |
| `khth` | `0.0` | m^2/s | Background thickness diffusivity KhTh |
| `khtr` | `0.0` | m^2/s | Background tracer diffusivity KhTr (future Redi) |
| `khth_slope_cff` | `0.0` | nondim | Visbeck coefficient for the KhTh chain |
| `khtr_slope_cff` | `0.0` | nondim | Visbeck coefficient for the KhTr chain |
| `khth_min` | `0.0` | m^2/s | Lower clamp on KhTh |
| `khth_max` | `0.0` | m^2/s | Upper clamp on KhTh (<= 0 ⇒ no cap) |
| `khtr_min` | `0.0` | m^2/s | Lower clamp on KhTr |
| `khtr_max` | `0.0` | m^2/s | Upper clamp on KhTr (<= 0 ⇒ no cap) |
| `visbeck_l_scale` | `0.0` | m | Visbeck length scale L (m); if < 0, abs(L)²·areaCu |
| `visbeck_max_slope` | `0.0` | nondim | S² limiter scale (<= 0 ⇒ no limit) |

### [ocean.meke]

Prognostic mesoscale eddy kinetic energy (GM<->eddy loop).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (requires [ocean.gm] enable; default off ⇒ no-op) |
| `gmcoeff` | `-1.0` | nondim | PE->MEKE conversion efficiency (< 0 ⇒ off) |
| `frcoeff` | `-1.0` | nondim | Frictional mean->eddy conversion (< 0 ⇒ off; >=0 sources hvisc KE dissipation) |
| `bgsrc` | `0.0` | m^2/s^3 | Background energy source |
| `damping` | `0.0` | 1/s | Linear MEKE dissipation rate |
| `kh` | `-1.0` | m^2/s | Background lateral diffusion of MEKE (< 0 ⇒ off) |
| `k4` | `-1.0` | m^4/s | Background biharmonic diffusion of MEKE (< 0 ⇒ off) |
| `khcoeff` | `1.0` | nondim | MEKE->Kh scaling (<= 0 ⇒ closure off) |
| `cd_scale` | `0.0` | nondim | Bottom/column eddy-velocity ratio |
| `cb` | `25.0` | nondim | Coefficient in gamma_bot (bottomFac2) |
| `ct` | `50.0` | nondim | Coefficient in gamma_bt (barotrFac2) |
| `min_gamma2` | `1.0e-4` | nondim | Floor on gamma_b^2/gamma_t^2 |
| `uscale` | `0.0` | m/s | Background eddy velocity scale for bottom drag |
| `dtscale` | `1.0` | nondim | Time-stepping acceleration factor |
| `khth_fac` | `0.0` | nondim | Geom-mean kh -> VarMix KhTh factor (0 ⇒ inert) |
| `khtr_fac` | `0.0` | nondim | Geom-mean kh -> VarMix KhTr factor (0 ⇒ inert) |
| `backscatter` | `false` |  | Enable MEKE -> momentum harmonic backscatter (negative viscosity); default off ⇒ bit-identical |
| `backscatter_visc_coeff_ku` | `0.0` | nondim | Backscatter efficiency: coeff*sqrt(2*E)*Lmix SUBTRACTED from the harmonic viscosity (= minus MOM6 MEKE_VISCOSITY_COEFF_KU; 0 ⇒ inert) |
| `ku_visc_coeff` | `0.0` | nondim | MOM6 MEKE_VISCOSITY_COEFF_KU, MOM6 sign: coeff*sqrt(2*E)*Lmix ADDED to the harmonic viscosity (0 ⇒ inert) |
| `khmeke_fac` | `0.0` | nondim | meke%kh -> MEKE self-diffusivity factor |
| `advection_factor` | `0.0` | nondim | Barotropic-transport advection scaling (0 ⇒ off) |
| `cdrag` | `0.0025` | nondim | Bottom drag coefficient for MEKE |
| `use_bbl_drag` | `false` |  | Add resolved u_bed^2 to the MEKE bottom-drag rate (default off ⇒ bit-identical) |
| `alpha_deform` | `0.0` | nondim | Weight on deformation length scale |
| `alpha_rhines` | `0.0` | nondim | Weight on Rhines length scale (v1 default 0 ⇒ inert) |
| `alpha_eady` | `0.0` | nondim | Weight on Eady length scale (needs VarMix SN) |
| `alpha_frict` | `0.0` | nondim | Weight on frictional-arrest length scale |
| `alpha_grid` | `0.0` | nondim | Weight on grid length scale |

### [ocean.tidal_mixing]

St-Laurent/Simmons internal-tide interior diapycnal mixing.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (requires use_closure + thermodynamics) |
| `gamma` | `0.3333` | nondim | Local-dissipation fraction q (GAMMA_ITIDES) |
| `mu` | `0.2` | nondim | Mixing efficiency Gamma_mix (MU_ITIDES) |
| `zeta` | `500.0` | m | Bottom decay scale (INT_TIDE_DECAY_SCALE) |
| `kd_max` | `0.01` | m^2/s | Per-layer physical Kd cap (<0 => no cap) |
| `prandtl_tidal` | `1.0` |  | Kv = prandtl_tidal * Kd |
| `min_zbot` | `0.0` | m | Mask off where column depth H < min_zbot |
| `e_uniform` | `0.0` | W m-2 | Uniform bottom internal-tide energy input E |
| `e_compute` | `false` |  | State-dependent E = min(TKE_coef*N_bot, e_max) (v1.1) |
| `kappa_itides` | `6.2832e-4` | m^-1 | Topographic wavenumber (v1.1 E recompute) |
| `kappa_h2` | `1.0` |  | KAPPA_H2_FACTOR (v1.1 E recompute) |
| `utide` | `0.0` | m/s | RMS barotropic tidal velocity (v1.1 E recompute) |
| `h2_rough` | `0.0` | m^2 | Sub-grid topographic roughness variance <h^2> |
| `frac_rough` | `0.1` |  | Roughness clamp <h^2> <= (frac_rough*H)^2 |
| `e_max` | `1000.0` | W m-2 | TKE_itide_max cap on E |
| `tideamp_source` | `"uniform"` |  | Tidal speed source: uniform (utide), or file (static 2-D field; needs e_compute) |
| `tideamp_file` | `""` |  | NetCDF file with the tidal-amplitude field |
| `tideamp_var` | `"tideamp"` |  | Variable name in tideamp_file (m/s) |
| `h2_source` | `"uniform"` |  | Roughness-variance source: uniform (h2_rough), or file (static 2-D field; needs e_compute) |
| `h2_file` | `""` |  | NetCDF file with the roughness-variance field |
| `h2_var` | `"h2"` |  | Variable name in h2_file (m^2) |
| `n2_bot_rough_avg` | `false` |  | Near-bed N^2 averaged over the roughness height and imposed in that span (OM3: true) |
| `energy_limiter` | `"clamp"` |  | kd_max handling: clamp (clip Kd, discard power), or reinject (cap layer TKE, pass excess up) (OM3: reinject) |
| `bed_share` | `"discard"` |  | Bed-layer power share: discard, or lump into the first interior layer (OM3: lump) |
| `n2_layer_form` | `"legacy"` |  | Layer N^2: legacy (interface value), or mean_interfaces (mean of the two bounding jumps; always under polzin) (OM3: mean_interfaces) |
| `profile` | `"stlaurent"` |  | Vertical structure: stlaurent (exponential), or polzin (WKB-stretched algebraic; needs e_compute) (OM3: polzin) |
| `nu_polzin` | `0.0697` |  | Polzin decay-scale constant NU_POLZIN |
| `nbotref_polzin` | `9.61e-4` | s^-1 | Polzin reference bottom N (NBOTREF_POLZIN) |
| `polzin_decay_scale_factor` | `1.0` |  | Multiplier on the Polzin decay scale |
| `polzin_scale_max_factor` | `1.0` |  | Polzin stretched scale capped at this multiple of the depth |
| `polzin_min_decay_scale` | `0.0` | m | Floor on the unstretched Polzin decay scale |

### [ocean.bbl_mixing]

Law-of-the-wall bottom-boundary-layer diapycnal mixing (tracer diffusivity).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (needs the per-face viscous BBL + thermodynamics) |
| `effic` | `0.2` | nondim | Fraction of the BBL mean-KE loss spent on mixing (BBL_EFFIC; OM3: 0.01) |
| `max_decay` | `200.0` | m | Upper bound on the upward power decay length (BBL_MIXING_MAX_DECAY) |
| `use_omega` | `true` |  | Floor N^2 at Omega^2 in the energy bound (LOTW_BBL_USE_OMEGA) |
| `von_karman` | `0.41` |  | Von Karman constant (VON_KARMAN_BBL) |
| `kd_max` | `0.1` | m^2/s | Cap on the BBL diffusivity and unstratified fill value (KD_MAX) |

### [ocean.conv]

Brunt-Vaisala-triggered convective adjustment (interior closure contributor).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (requires use_closure + thermodynamics) |
| `kd_conv` | `1.0` | m^2/s | Convective tracer diffusivity (KD_CONV) |
| `prandtl_conv` | `1.0` |  | Kv_conv = prandtl_conv * kd_conv |
| `n2_thresh` | `0.0` | s^-2 | Trigger threshold on N^2 (BV_SQR_CONV) |

### [ocean.porous]

Porous barriers: subgrid sill/strait blocking of the C-grid face widths.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (ocean multilayer path only; fails loud with wetdry enable; composes with bt_halo > 0) |
| `source` | `"resolved"` |  | Along-face bathymetry-statistics source ('resolved' is a wet-gated proxy; 'file' is deferred) |
| `eta_interp` | `"max"` |  | Interface height at the velocity point (PORBAR_ETA_INTERP); 'max' is the LEAST blocking, 'min' the most |
| `masking_depth` | `0.0` | m | Faces shallower than this stay fully open (PORBAR_MASKING_DEPTH, positive below the surface) |

### [ocean.ddiff]

Double diffusion: salt fingering + diffusive convection (folded into the heat/salt split).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (requires thermodynamics) |
| `strat_param_max` | `2.55` |  | R_rho salt-fingering cutoff (STRAT_PARAM_MAX) |
| `kappa_ddiff_s` | `1.0e-4` | m^2/s | Leading salt-fingering diffusivity K_f (KAPPA_DDIFF_S) |
| `ddiff_exp1` | `1.0` |  | Inner fingering exponent (DDIFF_EXP1) |
| `ddiff_exp2` | `3.0` |  | Outer fingering exponent (DDIFF_EXP2) |
| `param1` | `0.909` |  | MC76 convection exterior coeff (KAPPA_DDIFF_PARAM1) |
| `param2` | `4.6` |  | MC76 convection middle coeff (KAPPA_DDIFF_PARAM2) |
| `param3` | `-0.54` |  | MC76 convection interior coeff (KAPPA_DDIFF_PARAM3) |
| `mol_diff` | `1.5e-6` | m^2/s | Molecular diffusivity scaling convection (MOL_DIFF) |
| `use_k90` | `false` |  | Convection form: MC76 (default) vs Kelley-90 |

### [ocean.tides]

Equilibrium (astronomical) body-force tide (C1) + scalar SAL (C2).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (requires a non-cartesian grid) |
| `use_sal` | `false` |  | Apply scalar self-attraction & loading (C2) |
| `beta_sal` | `0.0` |  | Scalar SAL factor beta (~0.085-0.12) |
| `add_nodal` | `false` |  | Apply the 18.6-yr nodal f/u corrections |
| `constituents` | `"M2 S2 N2 K2 K1 O1 P1 Q1"` |  | Active constituent list (e.g. 'M2 S2 K1 O1') |
| `ref_date` | `"1900-01-01"` |  | Astronomical reference date YYYY-MM-DD |
| `nodal_ref_date` | `""` |  | Nodal reference date ('' => ref_date) |

### [ocean.psurf]

Atmospheric surface-pressure loading / inverse barometer (PR-17).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (split-solver only; requires [ocean.forcing] enable_components=true) |
| `in_eos` | `false` |  | Also feed the surface load to the equation of state as the top-of-column pressure p_top (requires enable=true; refused with the unported pressure builders) |
| `ice_load` | `false` |  | Sea-ice + snow mass loading: p_surf = p_surf_const + g*(rho_i*vice + rho_s*vsno) (CICE-port ice only; REQUIRED by freshwater='mass' with sea ice, refused without it; requires enable=true) |
| `obc_inverse_barometer` | `false` |  | Open edges: the exterior sea level of an 'open' or 'tidal' edge stands at the inverse barometer of the load at the edge (required by ice_load with an open edge and moving ice; requires enable=true and a load; refused with tides, wetdry, 'chapman' and 'nested' edges) |
| `obc_p_ref` | `101325.0` | Pa | Sea-level pressure at which an open edge under obc_inverse_barometer with atm_load stands at its prescribed level (the mean over the ocean) |
| `atm_load` | `false` |  | Add the bulk forcing's sea-level pressure (p_surf_atm = psl) to p_surf: the atmosphere's inverse barometer, seam ghosts exchanged every step (requires enable=true and [ocean.bulk_flux] enable). Off: p_surf stays the p_surf_const seed |
| `ice_load_balance_ic` | `true` |  | Cold start with ice_load: lower the initial sea surface under the ice by (rho_i*vice+rho_s*vsno)/rho_0 so the start is in balance with the load (never on a warm restart) |
| `p_surf_const` | `0.0` |  | Uniform atmospheric surface pressure (Pa) seeded into p_surf_atm (uniform => provably inert) |
| `ice_load_min_column` | `0.0` |  | [m] Grounded ice: the ice weight that would press a column's resting depth below this water thickness is carried by the seabed (the load in p_surf is capped at rho0*g*max(H_ref - value, 0)); 0 = no cap; requires ice_load when > 0 |
| `rigid_ice` | `false` |  | Rigid sea ice (MOM6 USE_RIGID_SEA_ICE + DYNAMIC_SURFACE_PRESSURE): under a load heavier than rigid_ice_mass a dynamic surface pressure c*(eta_pred - eta) damps the barotropic substeps; load mass = p_surf/g (requires enable=true; refused with wetdry and bt_halo > 0) |
| `rigid_ice_mass` | `1000.0` |  | [kg/m2] Load mass above which the ice is rigid (MOM6 SEA_ICE_RIGID_MASS; OM3 sets 100); >= 0 |
| `rigid_ice_kv` | `1.0e+9` |  | [m2/s] Ice viscosity of the rigidity (MOM6 KV_SEA_ICE); > 0 |
| `rigid_ice_density` | `900.0` |  | [kg/m3] Ice density of the rigidity (MOM6 DENSITY_SEA_ICE); > 0 |
| `rigid_ice_length` | `10000.0` |  | [m] Length at which the rigidity damps like a Laplacian (MOM6 ICE_LENGTH_DYN_PSURF); > 0 |
| `rigid_ice_const` | `0.9` |  | Fraction of the substep stability limit the coefficient may reach (MOM6 CONST_DYN_PSURF); in (0, 1] |

### [ocean.cavity_dyn]

Static ice-shelf cavity geometry: prescribed draft + barotropic datum bt_H_ref = b - z_draft.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (split solver, fv_mom6 PGF, sigma/z_fixed only; multi-rank with a few refused combinations) |
| `draft_config` | `"none"` |  | Draft source: analytic shape, or 'file' (static 2-D NetCDF on the model grid) |
| `draft_source` | `"draft"` |  | Whether the formula gives the ice-base DEPTH or an ice THICKNESS ('in_situ' isostasy is deferred) |
| `draft_depth` | `0.0` | m | Draft amplitude (ice thickness under draft_source='thickness') |
| `draft_slope` | `0.0` |  | d(draft)/dx for draft_config='linear' (dimensionless; converted to grid units) |
| `draft_x0` | `-1.0e+30` | m | Western edge of the shelf box, and the anchor of the 'linear' profile (+/-1e30 => no limit) |
| `draft_x1` | `1.0e+30` | m | Eastern edge of the shelf box = the calving front (+/-1e30 => no limit) |
| `draft_y0` | `-1.0e+30` | m | Southern edge of the shelf box (+/-1e30 => no limit) |
| `draft_y1` | `1.0e+30` | m | Northern edge of the shelf box (+/-1e30 => no limit) |
| `draft_file` | `""` |  | draft_config='file': NetCDF path (variable must be (x,y,t) Fortran order, on the model grid; record 1 read) |
| `draft_var` | `"iceDraft"` |  | draft_config='file': 2-D variable name (ISOMIP+ ships 'iceDraft') |
| `draft_sign` | `"depth"` |  | draft_config='file': sign convention of the file values (ISOMIP+ iceDraft is an ELEVATION) |
| `h_min_cavity` | `10.0` | m | Grounding cutoff: b - z_draft below this is LAND (never a thin film under grounded ice) |
| `grounded_max_frac` | `0.5` |  | Fail loud if more than this fraction of the interior columns ground |
| `rho_ice` | `918.0` | kg/m^3 | Ice density, consulted only by draft_source='thickness' |
| `trim_ic_for_p_surf` | `false` |  | Trim the initial column top so the displaced water's weight equals the ice load (MOM6 TRIM_IC_FOR_P_SURF; linear EOS + zinit source='linear' only) |

### [ocean.cavity_melt]

Ice-shelf basal-melt thermodynamics: the three-equation interface, its exchange law, and the far-field sampling depth.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (requires [ocean.cavity_dyn], tfreeze_set='isomip' unless ts_convention='cons_abs', and the surface-flux component set) |
| `exchange_law` | `"const_gamma"` |  | Turbulent exchange law; laws other than const_gamma/hj99/yung25 are RESERVED and refused at configure |
| `gamma_t` | `0.022` |  | Dimensionless heat-transfer coefficient Gamma_T (ISOMIP+ starting guess; tune per coordinate) |
| `gamma_s` | `-1.0` |  | Dimensionless salt-transfer coefficient Gamma_S (negative = unset = gamma_t/35) |
| `cdrag_top` | `0.0025` |  | Top drag coefficient for the MELT friction velocity (no momentum drag yet - that is Phase 4) |
| `u_tide` | `0.01` | m/s | RMS tidal velocity in the melt u* only, never the drag |
| `ustar_min` | `1.0e-4` | m/s | Friction-velocity floor (Yung et al. 2025 eq. 14) |
| `ice_conduction` | `"insulating"` |  | Ice-side conduction; 'diffusive' is RESERVED and refused (it changes the melt/freeze branch logic) |
| `t_ice` | `-25.0` | degC | Ice interior temperature; read by ice_conduction='adv_diff' only |
| `s_ice` | `0.0` | g/kg | Ice salinity, in the model convention (SA under ts_convention='cons_abs'); must stay strictly below the far-field salinity |
| `far_field_depth` | `10.0` | m | Thickness below the ice base the far-field T/S/u are averaged over (METRES, not layers) |
| `freshwater` | `"virtual"` |  | Meltwater delivery: 'virtual' (default, fixed column mass) or 'mass' (real Boussinesq volume on the top layer) |
| `volume_compensation` | `"none"` |  | Sea-level compensation for freshwater='mass': 'none' (default) or 'uniform_open_ocean' (remove the melt volume again over uncovered wet cells) |

### [ocean.epbl]

RH18 energetics-based planetary boundary layer.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (replaces the KPP overlay; requires use_closure) |
| `mstar_scheme` | `"om4"` |  | Surface TKE mstar scheme |
| `mstar` | `1.2` |  | Constant-scheme mstar |
| `mstar_cap` | `-1.0` |  | Cap for OM4/RH18 mstar; off when < 0 |
| `mstar_coef1` | `0.3` |  | OM4 stabilizing coefficient |
| `c_ek` | `0.085` |  | OM4 Ekman coefficient |
| `mstar_conv_adj` | `0.0` |  | Convective mstar reduction in [0,1] |
| `rh18_cn1` | `0.275` |  | RH18 mstar fit coefficient cn1 |
| `rh18_cn2` | `8.0` |  | RH18 mstar fit coefficient cn2 |
| `rh18_cn3` | `-5.0` |  | RH18 mstar fit coefficient cn3 |
| `rh18_cs1` | `0.2` |  | RH18 mstar fit coefficient cs1 |
| `rh18_cs2` | `0.4` |  | RH18 mstar fit coefficient cs2 |
| `nstar` | `0.2` |  | Convective PE -> TKE efficiency |
| `rivermix_depth` | `0.0` |  | River-mixing depth (m); 0 = off |
| `tke_decay` | `2.5` |  | Ekman-depth / TKE-decay-scale ratio |
| `wstar_ustar_coef` | `1.0` |  | Convective weight in the velocity scale |
| `vel_scale_scheme` | `"cube_root"` |  | Velocity-scale scheme |
| `vstar_scale_fac` | `1.0` |  | Overall vstar multiplier |
| `vstar_surf_fac` | `1.2` |  | RH18 mechanical surface vstar factor |
| `von_karman` | `0.41` |  | von Karman kappa in Kd = vstar*kappa*mixlen |
| `ekman_scale_coef` | `1.0` |  | Rotational mixing-length rolloff |
| `min_mix_len` | `0.0` | m | Mixing-length floor |
| `mixlen_exponent` | `2.0` |  | Shape-function exponent |
| `translay_scale` | `0.1` |  | Transition-layer shape floor (in [0,1) when iterating) |
| `mld_iteration` | `true` |  | Self-consistent MLD root-find |
| `mld_tol` | `1.0` | m | MLD convergence tolerance |
| `mld_max_its` | `20` |  | Max MLD iterations |
| `mld_bisection` | `false` |  | Bisection instead of false position |
| `mld_use_prev_guess` | `false` |  | Seed from the previous step's MLD |
| `omega` | `7.2921e-5` | 1/s | Earth rotation rate |
| `omega_frac` | `0.0` |  | Blend abs(f) with 2*Omega |
| `prandtl` | `1.0` |  | Kv = prandtl*Kd into the momentum solve |
| `combine` | `"add"` |  | Combine vs interior closure kv/kt: add, max, or max_shear (bg + max(epbl, kappa-shear)) |
| `tke_diags` | `false` |  | Compute per-column TKE budget diagnostics |
| `use_lt` | `false` |  | Langmuir-turbulence enhancement (LF17 wind-only) |
| `lt_scheme` | `"rescale"` |  | Langmuir enhancement scheme |
| `lt_enhance_coef` | `0.447` |  | Langmuir enhancement coefficient |
| `lt_enhance_exp` | `-1.33` |  | Langmuir-number exponent |
| `lt_max_enhance` | `5.0` |  | Cap on the multiplicative enhancement |
| `la_frac_hbl` | `0.04` |  | Stokes SL-average depth fraction |
| `lt_lac1` | `-0.87` |  | Stability-modified La coefficient 1 |
| `lt_lac2` | `0.0` |  | Stability-modified La coefficient 2 |
| `lt_lac3` | `0.0` |  | Stability-modified La coefficient 3 |
| `lt_lac4` | `0.95` |  | Stability-modified La coefficient 4 |
| `lt_lac5` | `0.95` |  | Stability-modified La coefficient 5 |

### [ocean.wavespeed]

First-baroclinic wave speed + Rossby deformation radius (diagnostic).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (diagnostic; default off) |
| `mono_n2` | `-1.0` |  | N2-monotonising depth; NOT IMPLEMENTED (refused together with use_ebt); < 0 = off |
| `use_ebt` | `false` |  | Also compute the equivalent-barotropic speed cg1_ebt + structure ebt_struct (consumed by GM with [ocean.gm] use_ebt_struct) |
| `n_wavespeed` | `1` |  | Recompute cadence (every N steps) |

### [ocean.foxkemper]

Fox-Kemper mixed-layer-eddy restratification (B5).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (off => bit-identity) |
| `ce` | `0.0625` |  | FK08 coefficient Ce (0.06-0.08) |
| `f_floor` | `1.0e-5` | 1/s | abs(f) regularisation floor |
| `mld_decay_time` | `0.0` | s | Running-mean MLD filter time-scale (0 = off, instantaneous MLD) |
| `tail_dh` | `0.0` |  | mu cubic-tail extension (0 = exact mu) |
| `use_mom_mixrate` | `false` |  | FK11 momentum-mixrate timescale (PRODUCTION-RECOMMENDED) vs bare Ce/abs(f) |
| `resolution_taper` | `false` |  | B2 res_fn hook (hard error if on without B2) |
| `use_bodner` | `false` |  | Bodner 2023 frontogenesis-arrest MLE (overrides ce/mixrate) |
| `cr` | `0.0` |  | Bodner 2023 efficiency coefficient Cr (0 = off) |
| `bodner_mstar` | `0.5` |  | Bodner mechanical (u*) weight in w'u' |
| `bodner_nstar` | `0.066` |  | Bodner convective (w*) weight in w'u' |
| `min_wstar2` | `1.0e-24` | m^2/s^2 | Floor on w'u' (1/0 armour) |

### [ocean.grid]

Horizontal-grid generator + geometry (ocean curvilinear stream).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `grid_config` | `"cartesian"` |  | Horizontal grid generator |
| `lon_west` | `0.0` | degrees_east | West edge of the domain (spherical) |
| `lat_south` | `0.0` | degrees_north | South edge of the domain (spherical) |
| `rad_earth` | `6378000.0` | m | Earth radius for the spherical metric |
| `supergrid_file` | `""` |  | Path to the MOM6 supergrid NetCDF (supergrid grid_config) |
| `coriolis_scheme` | `"beta_plane"` |  | Coriolis source for the metrics f-fill |
| `omega` | `7.2921e-5` | rad/s | Planetary rotation rate (planetary scheme) |
| `phi_join` | `65.0` | degrees_north | Join latitude for the tripolar bipolar cap |
| `lon_pole` | `100.0` | degrees_east | Longitude of the first tripolar cap pole (partner +180) |
| `axis_units` | `"meters"` |  | Units of the Cartesian domain extent (MOM6 AXIS_UNITS) |
| `len_lon` | `0.0` |  | Total x-extent of the Cartesian domain in axis_units (MOM6 LENLON; derives dx when > 0) |
| `len_lat` | `0.0` |  | Total y-extent of the Cartesian domain in axis_units (MOM6 LENLAT; derives dy when > 0) |

### [ocean.coriolis]

Coriolis-advection scheme selector.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `form` | `"sadourny"` |  | Coriolis-advection variant |
| `pv_adv_scheme` | `"centered"` |  | PV face interpolation (Sadourny path): centered (default) or weno3/weno5/weno7 (WENO-Z); weno5/weno7 need nghost>=4/5 |
| `use_state_fluxes` | `false` |  | mom6-corrector CorAdv consumes continuity's renormalised mass fluxes (MOM6 mass-consistent uh/vh) |
| `bound_coriolis` | `false` |  | clamp the Coriolis accel to the (f+zeta)*v velocity-form range (MOM6 BOUND_CORIOLIS; sadourny_energy, or sadourny with centred pv_adv_scheme) |
| `corner_h` | `"cell_mean"` |  | PV corner-thickness construction (energy scheme) |

### [ocean.thermo]

Thermodynamics master switch + scalar surface fluxes.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `sw_source` | `"net_heat"` |  | Shortwave irradiance source: net_heat (legacy) or q_sw |
| `kpp_sw_method` | `"mxl_sw"` |  | KPP shortwave-in-BL method: all_sw, mxl_sw, or lv1_sw |
| `epbl_sw_ctke` | `true` |  | Charge the EPBL TKE ledger for penetrating shortwave |
| `enable_thermodynamics` | `true` |  | Run EOS + tracer advection + vertical mixing |
| `q_heat` | `0.0` | W/m^2 | Net surface heat flux (positive down) |
| `q_salt` | `0.0` | g/m^2/s | Net surface salt flux (positive salinifies) |
| `sw_pen_frac` | `0.0` |  | Penetrating fraction of q_heat (0 = off, all at surface) |
| `sw_band_ratio` | `0.58` |  | Two-band shortwave band-1 weight R (Jerlov type I) |
| `sw_zeta1` | `0.35` | m | Shortwave band-1 e-folding depth |
| `sw_zeta2` | `23.0` | m | Shortwave band-2 e-folding depth |
| `sw_bed_absorb_minthick` | `1.0` | m | Minimum thickness over which shortwave reaching the bed is absorbed (MOM6 PEN_SW_ABSORB_MINTHICK; 0 = all in the deepest live layer) |
| `sw_scheme` | `"default"` |  | Penetrating-SW scheme: default (two-band), or manizza05 (chlorophyll-dependent N-band, Manizza et al. 2005) |
| `sw_nbands` | `3` |  | manizza05: number of bands (3..6); NIR split evenly over bands 3..n |
| `sw_blue_frac` | `0.5` |  | manizza05: blue share of the visible (0.42 of total) shortwave |
| `sw_chl_file` | `""` |  | manizza05: NetCDF chlorophyll climatology (mg/m^3), monthly cyclic |
| `sw_chl_var` | `"CHL"` |  | manizza05: variable name of the chlorophyll field |
| `sw_opacity_coef` | `[0.0232, 0.074, 0.225, 0.037, 2.86, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | 1/m | manizza05: (a_n, b_n) pairs, kappa_n = a_n + b_n*chl**p_n |
| `sw_chl_power` | `[0.674, 0.629, 0.0, 0.0, 0.0, 0.0]` |  | manizza05: chlorophyll exponents p_n |
| `sw_opacity_land` | `10.0` | 1/m | manizza05: opacity of land columns |

### [ocean.forcing]

Surface-flux component-set gate (PR-12): allocate the q_sw/evap/heat_content_*/... set and derive Q_heat/Q_salt from it every thermo step.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable_components` | `false` |  | Allocate the surface-flux component set and run the assembler (default off => byte-identical) |
| `freshwater` | `"none"` |  | Surface fresh-water mass fluxes (lprec/fprec/evap/lrunoff/frunoff): 'none' (default, enthalpy only), 'virtual' (virtual salt flux -S_surf*F, fixed column mass; needs enable_components) or 'mass' (real volume with the evaporation pass-down; open-ocean fluxes, needs enable_components) |
| `fw_evap_cfl_limit` | `0.8` |  | freshwater='mass': largest fraction of a live layer one evaporative withdrawal may take, range (0,1) (OM3/MOM6 EVAP_CFL_LIMIT); the unmet remainder is passed down the column |
| `runoff_under_shelf` | `"conserve"` |  | Runoff (lrunoff/frunoff) on a cell covered by an ice shelf: the water enters under the shelf in full, 'conserve' (default) with the cooling from melting frunoff, 'mom6' without it (as MOM6); no effect without [ocean.cavity_dyn] |

### [ocean.ice]

Sea-ice model (SIS2 port) master switch + category/layer counts.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch for the sea-ice slot (default off => byte-identical) |
| `ncat` | `5` |  | Number of ice thickness categories (cat 0 = open water) |
| `hlim` | `[-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0]` | m | ITD category lower thickness edges; unset => SIS2 default table |
| `nk_ice` | `2` |  | Vertical ice layers per category (2 = Winton two-layer) |
| `air_temp` | `0.0` | degC | Prescribed slab-atmosphere air temperature for the v1 restoring filler |
| `restore_lambda` | `0.0` | W/m^2/K | Surface-flux restoring coefficient dSF/dT (0 = passive column) |
| `sw_down` | `0.0` | W/m^2 | Downwelling shortwave into the ice top for the v1 filler |
| `snowfall` | `0.0` | kg/m^2/s | Uniform frozen-precipitation rate onto the ice top for the v1 filler |
| `snow_ice` | `false` |  | Enable Archimedes snow-ice flooding conversion (SIS2 SN2IC; default off => byte-identical) |
| `frazil_column` | `false` |  | Full-column frazil sweep with rising carry instead of the surface-only clamp (OM3 FRAZIL; default off => byte-identical) |
| `pressure_dependent_frazil` | `false` |  | Freezing point at layer-centre hydrostatic pressure (OM3 PRESSURE_DEPENDENT_FRAZIL; needs frazil_column) |
| `reclaim_frazil` | `true` |  | Spend the standing frazil bank on a warm surface layer (OM3 RECLAIM_FRAZIL; default true, used only with frazil_column) |
| `ledger` | `false` |  | scheme='cice': run the named-term ice conservation ledger every step and print its residual line at the console cadence (default off => bit-identical) |
| `hfreeze` | `-1.0` | m | Depth cap of the melt-potential (frzmlt) integral, capped by the boundary-layer depth where KPP/EPBL provide one; -1 = off (OM3 HFREEZE = 10) |
| `bound_salinity` | `false` |  | Floor top-layer salinity at min_salinity after the ice salt exchange (OM3 BOUND_SALINITY; non-conservative; default off) |
| `min_salinity` | `0.0` | g/kg | Salinity floor for bound_salinity (OM3 MIN_SALINITY) |
| `transport` | `false` |  | Enable horizontal category ice/snow transport (default off => byte-identical) |
| `adv_substeps` | `1` |  | Advective sub-iterations per transport call (SIS2 NSTEPS_ADV) |
| `roll_factor` | `1.0` |  | Thin-ice rolling floor factor (SIS2 SEA_ICE_ROLL_FACTOR); 0 disables rolling |
| `dynamics` | `false` |  | Enable C-grid EVP ice dynamics (default off => byte-identical) |
| `a_face_stress` | `false` |  | Weight EVP wind stress + ice-ocean drag by face ice concentration (closes the ice-ocean momentum exchange at fixed concentration; default off => byte-identical) |
| `p0` | `27500.0` | Pa | Ice-strength pressure constant (SIS2 ICE_STRENGTH_PSTAR); read by dyn_scheme=sis2_c only (dyn_scheme=cice_c reads Pstar of [ocean.ice_ridge]) |
| `c0` | `20.0` |  | Ice-strength exponent constant (SIS2 ICE_STRENGTH_CSTAR); read by dyn_scheme=sis2_c only (dyn_scheme=cice_c reads Cstar of [ocean.ice_ridge]) |
| `ec` | `2.0` |  | Yield-curve axis ratio (SIS2 ICE_YIELD_ELLIPTICITY); 0 = cavitating fluid |
| `cdw` | `0.00324` |  | Ice-ocean drag coefficient (SIS2 ICE_CDRAG_WATER) |
| `rho_ocean` | `1030.0` | kg/m^3 | Ice-drag reference density (SIS2 RHO_OCEAN) |
| `evp_sub_steps` | `432` |  | EVP subcycles per slow step (SIS2 NSTEPS_DYN) |
| `del_sh_min_scale` | `2.0` |  | Viscosity-floor scale (SIS2 ICE_DEL_SH_MIN_SCALE) |
| `tdamp` | `-0.2` |  | Elastic damping timescale rule (SIS2 ICE_TDAMP_ELASTIC): >0 seconds, ==0 auto (0.2*dt_slow), <0 fraction of dt_slow |
| `cfl_trunc` | `0.0` |  | Transport-CFL ceiling on the final ice velocity (SIS2 CFL_TRUNCATE, default 0.5 there); 0 disables |
| `cfl_trunc_dyn_its` | `false` |  | Also clip the ice velocity every EVP subcycle (SIS2 CFL_TRUNC_DYN_ITS) |
| `project_ci` | `false` |  | Project ice concentration forward within the EVP subcycle loop and recompute the ice strength (SIS2 PROJECT_ICE_CONCENTRATION) |
| `scheme` | `"sis2"` |  | Ice model: 'sis2' (default) or 'cice' (CICE6/Icepack port; see docs/CAPABILITIES_AND_LIMITATIONS.md) |
| `nilyr` | `7` |  | scheme='cice': ice layers per category (upstream 7; OM3 4) |
| `nslyr` | `1` |  | scheme='cice': snow layers per category (only 1 supported) |
| `kcatbound` | `1` |  | scheme='cice': category-bound formula 0..3 (upstream 1; OM3 0) |
| `constants_set` | `"icepack"` |  | scheme='cice': physical-constants table: 'icepack' (upstream) or 'cesm' (CESM-coupled override set) |
| `dt_ice` | `-1.0` | s | scheme='cice': ice time step; <= 0 is the outer ocean step, a positive value must equal [time] dt_fixed (refused otherwise) |

### [ocean.ice_thermo]

CICE-port ice thermodynamics and thickness-distribution knobs (scheme='cice'; upstream CICE defaults).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `ktherm` | `1` |  | Thermodynamics: 1 = Bitz-Lipscomb 1999 (2 = mushy is refused) |
| `conduct` | `"bubbly"` |  | Ice conductivity: bubbly (Pringle 2007) or MU71 |
| `tfrz_option` | `"linear_salt"` |  | Ice-side sea freezing point (default linear_salt is OM3's value, NOT upstream's mushy; mushy is refused) |
| `ice_ref_salinity` | `4.0` | ppt | Salt-flux reference salinity (OM3 5.0) |
| `saltflux_option` | `"constant"` |  | Salt flux: constant (prognostic is refused) |
| `congel_freeze` | `"two-step"` |  | Congelation freezing: two-step (one-step is mushy-only and refused) |
| `cpl_frazil` | `"fresh_ice_correction"` |  | Frazil coupling (only fresh_ice_correction is supported) |
| `update_ocn_f` | `false` |  | Frazil fresh water/salt fluxes to the ocean (OM3 true) |
| `hfrazilmin` | `0.05` | m | Minimum new-frazil thickness |
| `hi_min` | `0.01` | m | Minimum ice thickness for thermodynamics |
| `ustar_min` | `0.005` | m/s | Friction-velocity floor (OM3 5e-4) |
| `fbot_xfer_type` | `"constant"` |  | Basal heat-transfer coefficient: constant (Cdn_ocn is refused) |
| `floediam` | `300.0` | m | Floe diameter for lateral melt (Steele 1992); must be > 0 |
| `floeshape` | `0.66` |  | Floe shape factor for lateral melt (Steele 1992); must be > 0 |
| `ksno` | `0.3` | W/m/K | Snow thermal conductivity |
| `emissivity` | `0.985` |  | Surface emissivity (OM3 0.95) |
| `kitd` | `1` |  | ITD conversion: 1 = linear remap (0 = delta function is refused) |
| `calc_Tsfc` | `true` |  | Solve for the surface temperature (false is refused) |
| `semi_implicit_Tsfc` | `false` |  | Semi-implicit surface temperature coupling (true is refused) |

### [ocean.ice_sw]

CICE-port ice shortwave knobs of the CCSM3 scheme (Briegleb et al. 2004; scheme='cice'; upstream CICE defaults).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `shortwave` | `"ccsm3"` |  | Shortwave scheme: ccsm3 (Briegleb et al. 2004); the delta-Eddington options are refused (not ported) |
| `albedo_type` | `"ccsm3"` |  | Albedo parameterisation: ccsm3 (Briegleb et al. 2004); constant is refused (not ported) |
| `albicev` | `0.78` |  | Visible albedo of cold thick bare ice, in [0, 1] (OM3 0.86) |
| `albicei` | `0.36` |  | Near-infrared albedo of cold thick bare ice, in [0, 1] (OM3 0.44) |
| `albsnowv` | `0.98` |  | Visible albedo of cold snow, in [0, 1] |
| `albsnowi` | `0.7` |  | Near-infrared albedo of cold snow, in [0, 1] |
| `ahmax` | `0.3` | m | Thickness above which the ice albedo is constant (OM3 0.1); must be > 0 |
| `snowpatch` | `-1.0` | m | Snow-cover patchiness length; negative follows constants_set (0.02 icepack, 0.005 cesm) |
| `sw_redist` | `false` |  | Move shortwave absorbed in a near-melting layer to the surface (OM3 true) |
| `sw_frac` | `0.9` |  | Fraction of the internal shortwave sw_redist moves to the surface; must be in (0, 1] |
| `sw_dtemp` | `0.02` | K | sw_redist temperature offset from melting; must be >= 0 |
| `sw_vis_frac` | `0.52` |  | Visible fraction of the broadband downwelling shortwave in a forced run (near-IR is the complement); must be in [0, 1] |

### [ocean.ice_ridge]

CICE-port ridging and ice-strength knobs (scheme='cice'; upstream CICE defaults, which OM3 also uses).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `kstrength` | `1` |  | Ice strength: 1 = Rothrock (1975), 0 = Hibler (1979); other values are refused |
| `krdg_partic` | `1` |  | Ridge participation: 1 = Lipscomb et al. (2007), 0 = Thorndike et al. (1975); other values are refused |
| `krdg_redist` | `1` |  | Ridge redistribution: 1 = exponential (Lipscomb et al. 2007), 0 = Hibler (1980); other values are refused |
| `mu_rdg` | `3.0` | m^0.5 | E-folding scale of ridged ice for krdg_redist=1 (Lipscomb et al. 2007); must be > 0 |
| `Cf` | `17.0` |  | Ratio of ridging work to potential-energy change (Flato and Hibler 1995); must be > 0 |
| `Pstar` | `27500.0` | N/m | Hibler (1979) strength constant, kstrength=0; must be > 0.  Read by [ocean.ice_dyn] dyn_scheme=cice_c (the sis2_c core reads p0 of [ocean.ice]) |
| `Cstar` | `20.0` |  | Hibler (1979) concentration constant, kstrength=0; must be > 0.  Read by [ocean.ice_dyn] dyn_scheme=cice_c (the sis2_c core reads c0 of [ocean.ice]) |

### [ocean.ice_atm]

CICE-port atmosphere-ice boundary-layer knobs (scheme='cice'; upstream CICE defaults).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `highfreq` | `false` |  | Relative-wind (ice-velocity) stress with a 0.5 m/s floor (OM3 true) |
| `natmiter` | `5` |  | Monin-Obukhov iterations (Jordan et al. 1999); must be >= 0 |
| `atmiter_conv` | `0.0` |  | Relative change in ustar that stops the iteration; must be >= 0 |
| `iceruf` | `5.0e-4` | m | Ice surface roughness for the neutral drag; must be > 0 and below zref = 10 m (checked at configure); the forcing reference heights must also exceed it (checked at run time by the forcing input PR, not at configure) |
| `atmbndy` | `"similarity"` |  | Boundary-layer form: similarity (constant and mixed are refused) |
| `formdrag` | `false` |  | Form drag (true is refused) |
| `calc_strair` | `true` |  | Compute the wind stress in the ice model (false is refused) |
| `uni_tas` | `263.15` | K | Uniform-atmosphere air temperature, used when [ocean.atm_forcing] enable is off |
| `uni_uas` | `0.0` | m/s | Uniform-atmosphere eastward wind (earth-relative) |
| `uni_vas` | `0.0` | m/s | Uniform-atmosphere northward wind |
| `uni_psl` | `101325.0` | Pa | Uniform-atmosphere sea-level pressure; must be > 0 |
| `uni_huss` | `0.001` | kg/kg | Uniform-atmosphere specific humidity |
| `uni_rlds` | `200.0` | W/m2 | Uniform-atmosphere downward longwave |

### [ocean.ice_dyn]

CICE-port ice dynamics and transport knobs (upstream CICE code defaults; the EVP keys act under dyn_scheme='cice_c' (the C-grid EVP core on the SIS2-derived ice state); illegal EVP values are collected by the configure-time check, not rejected by the parser).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `dyn_scheme` | `"sis2_c"` |  | Ice dynamics core: sis2_c = the SIS2 C-grid EVP (default, unchanged), cice_c = the CICE6 C-grid EVP (Lemieux et al. 2024) coupled to the ocean through the sea-surface tilt and the ocean surface current; needs [ocean.ice] enable and dynamics, nghost >= 3; runs on any rank count, a tripolar north fold included (px > 1 too) |
| `ndte` | `120` |  | Elastic subcycles per dynamics step; must be >= 1 |
| `elasticDamp` | `0.36` |  | Damping parameter E of the classic EVP (Hunke 2001, arlx = 2 E ndte); must be > 0 |
| `revised_evp` | `false` |  | Revised EVP (Bouillon et al. 2013): arlx and brlx apply |
| `arlx` | `300.0` |  | Revised EVP stress relaxation parameter alpha; must be > 0 when revised_evp |
| `brlx` | `300.0` |  | Revised EVP momentum relaxation parameter beta; must be > 0 when revised_evp |
| `e_yieldcurve` | `2.0` |  | Aspect ratio of the elliptical yield curve; must be > 0 |
| `e_plasticpot` | `2.0` |  | Aspect ratio of the elliptical plastic potential; must be > 0 |
| `Ktens` | `0.0` |  | Tensile strength fraction, T = Ktens P (Konig Beatty and Holland 2010); must be in [0, 1) |
| `deltaminEVP` | `1.0e-11` | 1/s | Minimum Delta of the viscosities (Hunke 2001); must be > 0 |
| `capping_method` | `"max"` |  | Viscosity capping: max (Hibler 1979) or sum (Kreyscher et al. 2000); other values are refused |
| `dyn_area_min` | `1.0e-11` |  | Minimum concentration for the dynamics; must be >= 0 |
| `dyn_mass_min` | `1.0e-10` | kg/m^2 | Minimum mass for the dynamics; must be >= 0 |
| `rheo_area_min` | `0.001` |  | Concentration below which the internal stress is dropped (free_drift_approx); must be >= 0 |
| `free_drift_approx` | `true` |  | Drop the internal stress below rheo_area_min |
| `visc_method` | `"avg_zeta"` |  | Corner shear viscosity: avg_zeta (mean of the T viscosities) or avg_strength (rebuilt from the mean strength); other values are refused |
| `cdn_ocn` | `0.00536` |  | Ice-ocean drag coefficient (upstream dragio); must be >= 0 |
| `vel_cap` | `10.0` | m/s | Face speed above which the velocity guard raises ICE_ERR_DYN_VEL (never clamps); must be > 0 |
| `implicit_ocean_drag` | `true` |  | Fold the ice-ocean drag into the surface row of the ocean's implicit vertical friction (lambda from the EVP's last iterate) instead of an explicit one-step-lagged stress; inert without the C-grid ice dynamics |
| `tilt_ssh` | `"bt_mean"` |  | Sea-surface height the ice tilt reads: bt_mean = time mean of the step's final barotropic solve (default), snapshot = end-of-step height; inert without the C-grid ice dynamics |
| `advection` | `"remap"` |  | Horizontal transport: remap = incremental remapping (Lipscomb and Hunke 2004; upstream default), upwind = first-order upwind |
| `transport_check` | `false` |  | Run the transport checks (non-finite entry, negative area, CFL, conservation of area and tracers, monotonicity) |
| `transport_buffer_mib` | `1024` |  | advection='remap': memory budget [MiB] of the flux and reconstruction buffers of one category batch (bigger = fewer launches); at least one category index per batch whatever the budget; must be >= 1 |
| `ndtd` | `1` |  | Dynamics substeps per ice step; only 1 is supported (refused otherwise) |

### [ocean.ice_fast]

Landfast ice: ice stopped on chosen cells inside the C-grid EVP (scheme='cice' only).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch: stop the ice on the four faces of every flagged cell (the ice stays, the ocean stays open) |
| `berg_file` | `""` |  | Model-grid NetCDF file of the grounded-iceberg field (tools/ice_bergs_to_model.py) |
| `berg_var` | `"berg_lambda"` | 1/m | Variable of berg_file: summed iceberg width per unit cell area, (x, y, t), record 1 |
| `berg_block` | `0.25` |  | Blocked fraction of the cell width, berg_lambda*sqrt(area), above which a cell is flagged; must be in (0, 1] |
| `berg_method` | `"mask"` |  | Icebergs: mask = flagged cells stop the ice, force = every face resists with berg_k*P*berg_lambda |
| `berg_k` | `1.0` |  | berg_method='force': holding force per iceberg width in units of the ice strength P; must be > 0 |
| `berg_u0` | `5.0e-5` | m/s | berg_method='force': regularisation speed of the holding force; must be > 0 |
| `map_file` | `""` |  | Model-grid NetCDF file of observed landfast ice (tools/ice_fastmap_to_model.f90); when given the icebergs are off |
| `map_var` | `"fast_frac"` |  | Variable of map_file: landfast fraction 0 to 1, (x, y, t) |
| `map_time_mode` | `"linear"` |  | Time-axis mode of map_file, as [ocean.dataovr] time_mode; the axis counts from [time] start_date, the date in its units is not read |
| `map_cycle_period` | `0.0` | s | Period of map_time_mode='cyclic'; must be > 0 then |
| `map_threshold` | `0.5` |  | Landfast fraction at which the ice stops; must be in (0, 1] |
| `indicator` | `false` |  | On-line landfast indicator and polynya ice production on daily means; also runs with enable=false |
| `indicator_speed_max` | `5.0e-4` | m/s | Daily mean ice speed below which a day counts as landfast; must be > 0 |
| `indicator_aice_min` | `0.15` |  | Daily mean concentration above which a day counts; must be in [0, 1) |
| `indicator_days` | `9` | days | Days that must count out of indicator_window; must be in [1, indicator_window] |
| `indicator_window` | `11` | days | Length of the indicator window; must be in [1, 24] |
| `polynya_aice_max` | `0.7` |  | Daily mean concentration below which the day's ice production counts as polynya production; must be in (0, 1] |

### [ocean.ice_frazil]

Suspended frazil ice: crystals as a rising, growing and melting tracer, instead of the freezing-point clamp (needs [ocean.ice] scheme='cice').

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Carry frazil crystals as a tracer; sea ice forms where they surface |
| `radius` | `5.0e-4` | m | Crystal radius, one size per run (in [1e-5, 3.5e-3]) |
| `aspect_ratio` | `0.02` |  | Crystal thickness over diameter, in [1e-3, 1) |
| `nusselt` | `0.2` |  | Heat transfer to a crystal relative to molecular diffusion (0 to 1e3); 0.2 = slowed by salt rejected at the crystal |
| `growth_factor` | `-1.0` |  | Edge-growth geometry factor (up to 1e6); -1 = from aspect_ratio (Rees Jones and Wells 2015) |
| `rise_velocity` | `-1.0` | m/s | Crystal rise speed (0 to 1); -1 = from radius (Morse and Richard 2009) |
| `seed` | `1.0e-9` | kg/kg | Crystal mass fraction assumed present in supercooled water (0 < seed <= 1e-3) |
| `pressure_dependent` | `true` |  | Freezing point at the layer's pressure instead of the surface value |
| `buoyancy` | `true` |  | Suspended crystals lighten the water (pressure force, stratification, mixing); false = passive crystals |

### [ocean.ice_obc]

Moving sea ice at the open edges of the ocean, one mode per edge (scheme='cice' only).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `west` | `"unset"` |  | Sea ice at the west edge, needed when the ocean edge is open: closed = land for the ice, zero_gradient = the ice beyond is a copy of the edge cell, prescribed = it is the column of west_conc and the keys after it, file = it is read from west_file |
| `west_conc` | `0.0` |  | west='prescribed': ice concentration beyond the edge; in [0, 1]. It enters ice-free water with the ocean's wind stress ([ocean.bulk_flux] or [physics] wind_stress_x/y) |
| `west_h_ice` | `1.0` | m | west='prescribed': its thickness; must be > 0 |
| `west_h_snow` | `0.0` | m | west='prescribed': the snow on it; must be >= 0 |
| `west_t_ice` | `-10.0` | degC | west='prescribed': its surface temperature (linear to the freezing point below) |
| `west_file` | `""` |  | west='file': NetCDF file of the ice along the edge (tools/ice_edge_to_model.f90) |
| `east` | `"unset"` |  | Sea ice at the east edge, needed when the ocean edge is open: closed = land for the ice, zero_gradient = the ice beyond is a copy of the edge cell, prescribed = it is the column of east_conc and the keys after it, file = it is read from east_file |
| `east_conc` | `0.0` |  | east='prescribed': ice concentration beyond the edge; in [0, 1]. It enters ice-free water with the ocean's wind stress ([ocean.bulk_flux] or [physics] wind_stress_x/y) |
| `east_h_ice` | `1.0` | m | east='prescribed': its thickness; must be > 0 |
| `east_h_snow` | `0.0` | m | east='prescribed': the snow on it; must be >= 0 |
| `east_t_ice` | `-10.0` | degC | east='prescribed': its surface temperature (linear to the freezing point below) |
| `east_file` | `""` |  | east='file': NetCDF file of the ice along the edge (tools/ice_edge_to_model.f90) |
| `south` | `"unset"` |  | Sea ice at the south edge, needed when the ocean edge is open: closed = land for the ice, zero_gradient = the ice beyond is a copy of the edge cell, prescribed = it is the column of south_conc and the keys after it, file = it is read from south_file |
| `south_conc` | `0.0` |  | south='prescribed': ice concentration beyond the edge; in [0, 1]. It enters ice-free water with the ocean's wind stress ([ocean.bulk_flux] or [physics] wind_stress_x/y) |
| `south_h_ice` | `1.0` | m | south='prescribed': its thickness; must be > 0 |
| `south_h_snow` | `0.0` | m | south='prescribed': the snow on it; must be >= 0 |
| `south_t_ice` | `-10.0` | degC | south='prescribed': its surface temperature (linear to the freezing point below) |
| `south_file` | `""` |  | south='file': NetCDF file of the ice along the edge (tools/ice_edge_to_model.f90) |
| `north` | `"unset"` |  | Sea ice at the north edge, needed when the ocean edge is open: closed = land for the ice, zero_gradient = the ice beyond is a copy of the edge cell, prescribed = it is the column of north_conc and the keys after it, file = it is read from north_file |
| `north_conc` | `0.0` |  | north='prescribed': ice concentration beyond the edge; in [0, 1]. It enters ice-free water with the ocean's wind stress ([ocean.bulk_flux] or [physics] wind_stress_x/y) |
| `north_h_ice` | `1.0` | m | north='prescribed': its thickness; must be > 0 |
| `north_h_snow` | `0.0` | m | north='prescribed': the snow on it; must be >= 0 |
| `north_t_ice` | `-10.0` | degC | north='prescribed': its surface temperature (linear to the freezing point below) |
| `north_file` | `""` |  | north='file': NetCDF file of the ice along the edge (tools/ice_edge_to_model.f90) |
| `var_conc` | `"aice"` |  | Variable of the edge files: ice concentration, 0 to 1 |
| `var_vice` | `"hi"` |  | Variable of the edge files: ice volume per cell area, in m |
| `var_vsno` | `"hs"` |  | Variable of the edge files: snow volume per cell area, in m; empty = not in the files, <edge>_h_snow on the ice |
| `var_tsfc` | `"Tsfc"` |  | Variable of the edge files: surface temperature, in degC; empty = not in the files, <edge>_t_ice |
| `time_mode` | `"linear"` |  | Time-axis mode of the edge files; the records are read at their dates with [time] start_date and dated units, else the axis counts from model time 0 |
| `cycle_period` | `0.0` | s | Period of time_mode='cyclic'; must be > 0 then |

### [ocean.obc_data]

Temperature, salinity, velocity and sea level of a larger model at the 'open' and 'tidal' edges, read from files (each variable of an edge takes one of the [ocean.data] max_fields).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `west_file` | `""` |  | NetCDF file of the ocean along the west edge (tools/ocean_edge_to_model.f90); empty = the constants of [ocean.bc] |
| `east_file` | `""` |  | NetCDF file of the ocean along the east edge (tools/ocean_edge_to_model.f90); empty = the constants of [ocean.bc] |
| `south_file` | `""` |  | NetCDF file of the ocean along the south edge (tools/ocean_edge_to_model.f90); empty = the constants of [ocean.bc] |
| `north_file` | `""` |  | NetCDF file of the ocean along the north edge (tools/ocean_edge_to_model.f90); empty = the constants of [ocean.bc] |
| `var_temp` | `"temp"` |  | Variable of the edge files: temperature, in degC, of the kind the model carries; empty = not in the files, <edge>_inflow_T |
| `var_salt` | `"salt"` |  | Variable of the edge files: salinity, in g/kg; empty = not in the files, <edge>_inflow_S |
| `var_u` | `"u"` |  | Variable of the edge files: velocity across a west or east edge, in m/s, positive along +x of the model grid; empty = not in the files |
| `var_v` | `"v"` |  | Variable of the edge files: velocity across a south or north edge, in m/s, positive along +y of the model grid; empty = not in the files |
| `var_ssh` | `"ssh"` |  | Variable of the edge files: sea level, in m, without the inverse barometer; empty = not in the files |
| `var_depth` | `"depth"` |  | Variable of the edge files: depth of the levels, in m, positive down and increasing (a coordinate variable) |
| `ssh_offset` | `0.0` | m | Added to the sea level of the files; the resting sea level of the model is 0, that of a global model is not |
| `time_mode` | `"linear"` |  | Time-axis mode of the edge files; the records are read at their dates with [time] start_date and dated units, else the axis counts from model time 0 |
| `cycle_period` | `0.0` | s | Period of time_mode='cyclic'; must be > 0 then |

### [ocean.ice_ic]

Sea-ice analytic initial-condition path (PR 24).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `conc_config` | `"zero"` |  | Sea-ice initial concentration configuration |
| `conc` | `0.0` |  | Uniform-mode concentration ('uniform' only) |
| `h_ice` | `0.0` | m | Ice thickness where seeded (SIS2 ICE_INIT_MASS as a thickness) |
| `h_snow` | `0.0` | m | Snow thickness where seeded (SIS2 SNOW_INIT_MASS as a thickness) |
| `t_ice` | `-4.0` | degC | Ice/snow temperature fed through the exact enthalpy inversion (SIS2 ICE_TEMPERATURE_IC) |
| `s_ice` | `4.0` | PSU | Ice bulk salinity (SIS2 ICE_SALINITY_IC) |
| `arctic_edge` | `91.0` | degrees_north | 'latitudes' Arctic ice edge (SIS2 ARCTIC_ICE_EDGE_IC) |
| `antarctic_edge` | `-91.0` | degrees_north | 'latitudes' Antarctic ice edge (SIS2 ANTARCTIC_ICE_EDGE_IC) |

### [ocean.restore]

Surface buoyancy restoring (MOM6 RESTOREBUOY): piston-velocity relaxation of top-layer T / S toward targets.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable_restore_temp` | `false` |  | Master switch for SST restoring |
| `enable_restore_salt` | `false` |  | Master switch for SSS restoring |
| `piston_t` | `0.0` | m/day | SST piston velocity (MOM6 FLUXCONST_T) |
| `piston_s` | `0.0` | m/day | SSS piston velocity (MOM6 FLUXCONST_S) |
| `restore_sst` | `0.0` | degC | Scalar target SST, in the model T convention (theta or CT) |
| `restore_sss` | `0.0` | PSU | Scalar target SSS, in the model S convention (SP or SA) |
| `sss_file` | `""` |  | File-based SSS restoring (OM3 SALT_RESTORE_FILE): NetCDF field(x,y,time) on the model grid; blank = scalar target |
| `sss_var` | `"salt"` |  | Variable name in sss_file (OM3 SALT_RESTORE_VARIABLE) |
| `sss_time_cyclic` | `true` |  | sss_file is a climatology wrapped with sss_cycle_period |
| `sss_cycle_period` | `3.1536e+7` | s | Climatology period for sss_time_cyclic |
| `max_delta_sss` | `999.0` | g/kg | Cap on abs(S_target - S) (OM3 MAX_DELTA_SRESTORE); 999 = no clamp |
| `sss_adjust_net_zero` | `false` |  | Remove the global net restoring salt flux (OM3 ADJUST_NET_SRESTORE_TO_ZERO); needs sss_file |
| `sss_adjust_by_scaling` | `false` |  | Net removal by scaling the larger of the +/- area integrals (OM3 ADJUST_NET_SRESTORE_BY_SCALING); false = subtract the mean |
| `sss_as_sflux` | `false` |  | OM3 SRESTORE_AS_SFLUX; the only form here, so required true with sss_file |
| `sss_convention` | `"model"` |  | Convention of the file: model (as-is), or practical (SP, converted to SA under ts_convention=cons_abs) |

### [ocean.geothermal]

Geothermal bottom heat flux (bed-side analogue of the surface heat flux).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Apply a constant geothermal bottom heat flux to the bed layer |
| `q_geo` | `0.0` | W/m^2 | Constant bottom heat flux (positive into the ocean from below) |

### [ocean.sponge]

Map-driven sponge: per-cell Idamp + 3-D reference state (PR-23).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (default off; legacy band kernels run when off) |
| `damp_source` | `"band"` |  | How idamp_h/u/v are filled |
| `target_source` | `"ic"` |  | Reference-state source |
| `ramp` | `"cosine"` |  | Band ramp shape from the sponge wall inward ('linear' is ISOMIP+ Eq. 20) |
| `lin_t_ref` | `0.0` | degC | target_source='linear_z': T at the z = 0 datum |
| `lin_dt_dz` | `0.0` | degC/m | target_source='linear_z': dT/dz, z positive UP (stable => > 0) |
| `lin_s_ref` | `35.0` | PSU | target_source='linear_z': S at the z = 0 datum |
| `lin_ds_dz` | `0.0` | PSU/m | target_source='linear_z': dS/dz, z positive UP (stable => < 0) |
| `relax_uv` | `true` |  | Relax u/v toward u_ref/v_ref |
| `relax_tracers` | `true` |  | Relax every registered tracer toward its 3-D reference field |
| `relax_h` | `false` |  | Interior-interface thickness damping (NOT IMPLEMENTED in v1 — deferred to PR-23b, requires vcoord_type='lagrangian') |
| `west_width` | `-1` |  | Per-edge band-width override, cells (<0 => inherit [ocean.bc] sponge_width) |
| `east_width` | `-1` |  | as west_width |
| `south_width` | `-1` |  | as west_width |
| `north_width` | `-1` |  | as west_width |
| `west_strength` | `-1.0` | 1/s | Per-edge peak relaxation-rate override (<0 => inherit [ocean.bc] sponge_strength) |
| `east_strength` | `-1.0` | 1/s | as west_strength |
| `south_strength` | `-1.0` | 1/s | as west_strength |
| `north_strength` | `-1.0` | 1/s | as west_strength |

### [ocean.tracers]

Prognostic-tracer registry switches.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable_ideal_age` | `false` |  | Register a passive ideal-age tracer |
| `ideal_age_young_val` | `0.0` | s | Surface-band ideal-age Dirichlet value (0 = today's hard-coded reset) |
| `ideal_age_sfc_growth_rate` | `0.0` | 1/s | Exponential growth rate of the ideal-age surface value (0 = constant) |
| `enable_pseudo_salt` | `false` |  | Register the pseudo-salt verification tracer (diagnostic; seeded to S, given salinity's boundary fluxes) |
| `n_load_tracers` | `0` |  | BENCHMARK: register N passive tracers seeded from salinity (transport/mixing load; no surface flux, no output) |
| `passive` | `""` |  | Passive tracers to carry, comma-separated name[:units[:initial]], e.g. 'dye, cfc11: mol m-3: 0.5' (units default 1, initial concentration 0; at most 8). Each is also a diagnostic of its name |

### [ocean.wombatlite]

WOMBAT-lite biogeochemistry: 13 tracers, the light + ecosystem source step, the particle sinking with the sediment pools and burial, air-sea gas exchange, runoff loads, virtual fluxes, a CO2 series and dust iron (no other external inputs yet).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Register the 13 WOMBAT-lite tracers |
| `sources` | `false` |  | Apply the light + ecosystem source-minus-sink step once per thermo interval (sinking and the sediment come with `sinking`, air-sea gas exchange with `gas_exchange`). Needs enable, split_scheme = pred_corr on the split solver, enable_thermodynamics, the q_sw shortwave component and a boundary-layer depth (epbl enable, or use_kpp with use_closure); refused with an ice-shelf cavity (cavity_dyn enable) |
| `sinking` | `false` |  | Sink detritus, detrital iron and CaCO3 (speeds from surface phytoplankton, CaCO3 ballast and depth), coupled into the implicit vertical diffusion, with the sediment pools, their bottom fluxes and burial. Needs sources |
| `gas_exchange` | `false` |  | Air-sea CO2 (into dic) and O2 (into o2) exchange: Wanninkhof (1992) piston velocity, Wanninkhof (2014) Schmidt numbers, Garcia & Gordon (1992) O2 solubility, the carbonate solve of the surface layer for CO2. Needs sources and the bulk forcing (wind, ice, sea-level pressure) unless the test-only wind_const >= 0 |
| `xco2` | `2.843e-4` | mol mol-1 | Atmospheric CO2 mole fraction (constant; gas_exchange) |
| `xo2` | `0.21` | mol mol-1 | Atmospheric O2 mole fraction (constant; gas_exchange) |
| `pa_per_atm` | `101325.0` | Pa atm-1 | Pa per atmosphere for the sea-level pressure (gas_exchange): 101325 = standard atmosphere; 102500 reproduces the WOMBAT-lite reference / OM3 factor 9.7561e-6 |
| `wind_const` | `-1.0` | m s-1 | TEST ONLY: constant 10 m wind speed for gas_exchange without bulk forcing; negative = off (wind from the bulk forcing); refused with the bulk forcing or sea ice |
| `runoff_loads` | `false` |  | Liquid river runoff carries no3, det, dic and alk (conc * the interval-mean lrunoff). Needs sources, freshwater = mass and an [ocean.dataovr] lrunoff file |
| `runoff_no3` | `1.0e-5` | mol kg-1 | Nitrate of liquid runoff (runoff_loads) |
| `runoff_det` | `1.0e-6` | mol kg-1 | Detritus of liquid runoff (runoff_loads) |
| `runoff_dic` | `0.001` | mol kg-1 | DIC of liquid runoff (runoff_loads) |
| `runoff_alk` | `0.0012` | mol kg-1 | Alkalinity of liquid runoff (runoff_loads) |
| `virtual_flux` | `false` |  | Virtual no3, dic and alk fluxes proportional to the salinity-restoring salt flux (x_global / sal_global * F_restore, after the net-zero adjustment). Needs sources and [ocean.restore] sss_file |
| `sal_global` | `34.6` | g kg-1 | Global-mean salinity of the virtual flux (virtual_flux) |
| `dic_global` | `0.0019` | mol kg-1 | Global-mean dic of the virtual flux (virtual_flux) |
| `alk_global` | `0.002225` | mol kg-1 | Global-mean alk of the virtual flux (virtual_flux) |
| `no3_global` | `4.512e-6` | mol kg-1 | Global-mean no3 of the virtual flux (virtual_flux) |
| `virtual_flux_scale` | `1.0` |  | Factor on the virtual fluxes (virtual_flux). 1 takes the restoring flux in g m-2 s-1; the unit OM3 passes (g or kg, a factor 1000) is unverified |
| `co2_file` | `""` |  | NetCDF file of an atmospheric CO2 time series (gas_exchange); blank = the constant xco2. Needs [time] start_date; linear in absolute time, at the middle of the forcing window each source call consumes |
| `co2_var` | `"co2"` |  | Variable name of the CO2 series in co2_file |
| `co2_scale` | `1.0e-6` |  | Multiplier from the file values to mol mol-1 (1e-6 for ppm, 1 for mol mol-1); a scaled record outside [1e-5, 1e-2] mol mol-1 (10 to 10000 ppm) is refused |
| `co2_oor` | `"refuse"` |  | Run span outside the CO2 table: refuse = fail at configure, hold = use the end values |
| `dust_file` | `""` |  | NetCDF file of the dust iron flux on the model grid (mol Fe m-2 s-1, positive into the ocean; a monthly climatology on a 365-day year, Hamilton et al. 2020); blank = no dust. Needs sources and a NetCDF build; calendar-year cyclic with [time] start_date, else 365-day cyclic; the file axis is one year of records with CF time units, every stamp mapped onto the 365-day year through the reference date |
| `dust_var` | `"SFe"` |  | Variable name of the dust iron flux in dust_file |
| `dust_factor` | `1.0` |  | NET multiplier on the dust flux. +1: +SFe into the ocean. OM3's data table says -1.0, which cancels the reference framework's own -1.0, so the net is also +SFe |
| `dust_under_ice` | `"full"` |  | Dust under sea ice: full = unweighted by the ice (OM3 parity), open_water = times the open-water fraction of the gas exchange (needs the bulk forcing) |
| `do_burial` | `true` |  | Permanently bury part of what reaches the sediment (Dunne et al. 2007) |
| `do_benthic_denitrification` | `true` |  | Benthic denitrification in the sediment remineralisation (Bohlen et al. 2012) |
| `bottom_thickness` | `0.1` | m | Thickness of the bottom water the sediment sees (mean of the lowest metres) |
| `ic_uniform_det_sediment` | `0.0` | mol m-2 | Uniform initial sediment detritus carbon (ic_source = uniform) |
| `ic_uniform_detfe_sediment` | `0.0` | mol m-2 | Uniform initial sediment detrital iron (ic_source = uniform) |
| `ic_uniform_caco3_sediment` | `0.0` | mol m-2 | Uniform initial sediment CaCO3 (ic_source = uniform) |
| `carbonate_ts` | `"as_is"` |  | T/S seen by the carbonate chemistry: as_is = the model's T/S unconverted (OM3 parity); convert = CT -> potential T and SA -> practical S first (only differs under ts_convention = cons_abs) |
| `dt_npzd` | `900.0` | s | Ecosystem sub-step: a source call runs max(1, nint(dt/dt_npzd)) sub-steps |
| `do_caco3_dynamics` | `true` |  | Dynamic CaCO3 production and dissolution (off: static PIC:POC and rate) |
| `do_colloidal_shunt` | `true` |  | Iron colloid pool and its coagulation sink |
| `do_nitrogen_fixation` | `true` |  | Implicit nitrogen fixation |
| `ic_source` | `"uniform"` |  | Initial condition: a copy of salinity or temperature, or the ic_uniform_<tracer> values |
| `ic_uniform_no3` | `0.0` | mol kg-1 | Uniform initial nitrate (ic_source = uniform) |
| `ic_uniform_phy` | `0.0` | mol kg-1 | Uniform initial phytoplankton carbon (ic_source = uniform) |
| `ic_uniform_phyfe` | `0.0` | mol kg-1 | Uniform initial phytoplankton iron (ic_source = uniform) |
| `ic_uniform_o2` | `0.0` | mol kg-1 | Uniform initial dissolved oxygen (ic_source = uniform) |
| `ic_uniform_zoo` | `0.0` | mol kg-1 | Uniform initial zooplankton carbon (ic_source = uniform) |
| `ic_uniform_zoofe` | `0.0` | mol kg-1 | Uniform initial zooplankton iron (ic_source = uniform) |
| `ic_uniform_det` | `0.0` | mol kg-1 | Uniform initial detrital carbon (ic_source = uniform) |
| `ic_uniform_detfe` | `0.0` | mol kg-1 | Uniform initial detrital iron (ic_source = uniform) |
| `ic_uniform_caco3` | `0.0` | mol kg-1 | Uniform initial calcium carbonate (ic_source = uniform) |
| `ic_uniform_dic` | `0.0` | mol kg-1 | Uniform initial dissolved inorganic carbon (ic_source = uniform; must be > 0 with sources = true) |
| `ic_uniform_alk` | `0.0` | mol kg-1 | Uniform initial alkalinity (ic_source = uniform; must be > 0 with sources = true) |
| `ic_uniform_fe` | `0.0` | mol kg-1 | Uniform initial dissolved iron (ic_source = uniform) |
| `ic_uniform_pchl` | `0.0` | mol kg-1 | Uniform initial phytoplankton chlorophyll (ic_source = uniform) |

### [ocean.bt]

Split-explicit barotropic substep controls.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `n_inner` | `0` |  | Barotropic substeps per outer step (0 = unsplit) |
| `auto_n_inner` | `false` |  | Derive n_inner from the gravity-wave CFL at setup |
| `cfl_bt_safety` | `0.65` |  | Safety fraction on the BT CFL when auto_n_inner |
| `dtbt` | `-1.0e+30` |  | OM3-style BT step (MOM6 DTBT): <0 = fraction of max stable, 0 = -0.98, >0 = seconds; replaces auto_n_inner |
| `dtbt_reset_period` | `-1.0` |  | Seconds between dtbt recomputes: 0 = every step, >0 = period, <0 = init only |
| `bebt` | `0.1` |  | Forward-velocity-projection weight (MOM6 BEBT; default 0.1 = MOM6) |
| `use_cont_type` | `false` |  | Use the BT_cont flux-bounded closure (MOM6 USE_BT_CONT_TYPE) |
| `cont_corr_bounds` | `false` |  | Use BT_cont flux limits for the eta-correction bound |
| `upstream_h_face` | `false` |  | Use per-face upstream-PPM column-sum thickness in the BT chain |
| `correction_h_weighted` | `false` |  | RETIRED h-weighted BT-corrector fold (refused when set) |
| `visc_rem_chain` | `true` |  | PR-3 (D1): ONE switch for exactly MOM6's visc_rem/av_rem/bt_rem set -- equivalent to switching on the visc_rem producer plus forcing_visc_rem + renorm_visc_rem + bt_rem_from_visc_rem all at once (never a superset); the BT-correction fold stays UNIFORM (MOM6 accel_layer_u never weights it; correction_visc_rem, which used to, is retired). strong_drag/rescale_strong_drag stay separate keys (their own MOM6 params). Still requires [ocean.vdiff] implicit_drag or bbl_glue, else visc_rem is inert (=1, warned). |
| `correction_visc_rem` | `false` |  | RETIRED (refused when set) |
| `bt_rem_from_visc_rem` | `false` |  | bt_rem_u/v = mask*av_rem**(1/n_inner), av_rem the frhat-weighted depth mean of visc_rem (MOM6's barotropic solver); self-sufficient (the producer runs whenever this is on), mutually exclusive with substep_drag. An equivalent subset of visc_rem_chain, kept for granular testing -- prefer visc_rem_chain. |
| `strong_drag` | `false` |  | MOM6 BT_STRONG_DRAG: rational-approximation bt_rem form n_inner*av_rem/(1+(n_inner-1)*av_rem) instead of the plain power; requires bt_rem_from_visc_rem (or visc_rem_chain) |
| `rescale_strong_drag` | `false` |  | MOM6 RESCALE_STRONG_DRAG: rescale the BT-correction increment by min(bt_rem**n_inner/av_rem, 1.0); requires strong_drag |
| `split_scheme` | `"pred_corr"` |  | Outer split-explicit time scheme: pred_corr (DEFAULT; MOM6 predictor-corrector, slow tendencies on the u_av/h_av step time-means, forward-backward gravity-wave pairing; lifts the internal-wave dt ceiling) or ssp_rk2 (EXPERIMENTAL; two-stage SSP average, the only scheme wired through eulerian_z, but it spuriously grows internal gravity waves out of a stratified REST state, En 2.992E-05 vs 1.739E-09 at day 25 on resting_stratified_channel.toml; a (omega*dt)^4 noise floor, so forced viscous runs sit decades above it and quiescent or long spin-up runs do not) |
| `pc_be` | `0.6` |  | pred_corr predictor fraction BE (MOM6 BE, 0.6 reference) |
| `renorm_visc_rem` | `false` |  | gamma-weighted continuity transport-matching inversion (MOM6 u_cor = u + du*visc_rem); self-sufficient (the producer runs whenever this is on). An equivalent subset of visc_rem_chain, kept for granular testing -- prefer visc_rem_chain. |
| `forcing_visc_rem` | `false` |  | MOM6 wt_u parity: h*visc_rem-weight the BT forcing depth-mean so friction-damped (glued) layers do not force the fast loop; self-sufficient (the producer runs whenever this is on). An equivalent subset of visc_rem_chain, kept for granular testing -- prefer visc_rem_chain. |
| `frhat_scheme` | `"hybrid"` |  | Per-layer barotropic face-thickness closure for every depth mean that reads a face thickness (derive_bt_from_layers, face_depth_mean_u/v, face_depth_mean_rem_u/v's wt_u, apply_bt_correction's open/visc_rem folds, and av_rem via face_depth_mean_u/v): arithmetic (DEFAULT, bit-identical -- the plain two-abutting-cell mean) or hybrid (MOM6 btcalc HVEL_SCHEME=HYBRID -- arithmetic mean above the shallower column's bed, harmonic mean below it, suppressing a thin partial-bed layer's weight next to a thick abutting one) |
| `correction_bc_pgf` | `false` |  | Per-layer baroclinic-PGF retro-correction for the eta change (requires [ocean.pgf] form='fv_mom6') |
| `bc_pgf_forcing` | `true` |  | Force the BT substep with the depth mean of the full slow layer PGF, shedding only the free-surface term the PGF itself carries (MOM6 BT_force/eta_PF); false = legacy split that discarded the depth-mean baroclinic PGF (no JEBAR) |
| `substep_drag` | `false` |  | Apply a per-substep BT velocity damping factor |
| `substep_zeta_ke` | `true` |  | Integrate live zeta_bt + KE-gradient in the BT fast loop (false = MOM6 parity: planetary Coriolis only, zeta/KE frozen in the slow forcing) |
| `wave_drag` | `false` |  | Barotropic linear wave drag master switch (MOM6 BT_LINEAR_WAVE_DRAG) |
| `wave_drag_form` | `"uniform"` |  | Wave-drag r_H filler |
| `wave_drag_scale` | `1.0` |  | Global tuning multiplier on r_H (MOM6 BT_WAVE_DRAG_SCALE) |
| `wave_drag_r_uniform` | `0.0` | m/s | Piston velocity r_H for wave_drag_form='uniform' |
| `wave_drag_kappa` | `6.2832e-4` | 1/m | Topographic wavenumber for wave_drag_form='roughness_proxy' |
| `wave_drag_n_bot` | `0.001` | 1/s | Reference bottom N for wave_drag_form='roughness_proxy' |
| `wave_drag_h2_max` | `25000.0` | m^2 | Ceiling on <h^2> proxy for wave_drag_form='roughness_proxy' |
| `wave_drag_file` | `""` |  | Reserved for PR-14 (MOM6 BT_WAVE_DRAG_FILE); unused today |
| `wave_drag_var` | `"rH"` |  | Reserved for PR-14 (MOM6 BT_WAVE_DRAG_VAR); unused today |
| `bt_halo` | `-1` |  | Wide-halo BT march-in width (-1 = auto, the default: on more than one rank the widest of 8 / 4 / 2 that the tile and n_inner allow, 0 on one rank, on a tile too small, when n_inner is too small to gain, and for every configuration with no bitwise-proven wide-halo case: sponge / clamped / nested / inflow / discharge edges, Orlanski radiation, open-edge nudging or reservoirs, map-driven sponge, ice-shelf cavity (dyn or melt), wet/dry, Chapman edges, use_cont_type, upstream_h_face, inhalo_march, dtbt_reset_period >= 0; one rank-0 log line names the reason; 0 = explicit off). > 0: verified bitwise equal to the one-rank bt_halo = 0 run on walls, periodic, Flather (legacy and full) and tidal edges, land (incl. land meeting an open edge), lon-lat and supergrid metrics, porous barriers, z-level closed faces, body tides, scalar SAL, surface-pressure loading, wave and substep drag, the viscous-remnant chain, sea ice and the tripolar north fold (px = 1 and the owner-routed px > 1 fold); the wide exchanges are packed (one message per neighbour per direction pass, cadence nghost + W - 2 substeps, W = bt_halo rounded down to even). An explicit value is always honoured; it is refused with wet/dry, use_cont_type, upstream_h_face, Chapman edges, the ice-shelf cavity, inhalo_march, dtbt_reset_period >= 0 and a tile narrower than nghost + W (one cell more across the fold) |
| `inhalo_march` | `false` |  | EXPERIMENTAL: in-halo BT march -- exchange the fast-loop ghost bands once per (nghost-1) substeps inside the existing halo; N ranks bitwise == 1 rank; exclusive with bt_halo > 0, wet/dry, use_cont_type, upstream_h_face, tides, psurf |
| `inhalo_stride` | `0` |  | Substeps per ghost exchange under inhalo_march (0 = derive nghost-1; refused above nghost-1, which breaks the bitwise contract) |

### [ocean.debug]

Forensic probes for the ocean dyn-core (all heavy, all default off).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `budget` | `false` |  | Per-stage BT power-budget probe (BUDGET rows) |
| `ke_attr` | `false` |  | Per-segment layer-KE attribution meter (KE_ATTR rows) |
| `ke_attr_start_step` | `0` |  | First outer step the KE meter samples (0 = from start) |
| `ke_attr_end_step` | `0` |  | Last outer step the KE meter samples (0 = unbounded) |
| `chksum` | `false` |  | MOM6-style per-phase field checksums (CHKSUM rows) + HOTFACE argmax-face anatomy at the tendency seams |
| `chksum_start_step` | `0` |  | First outer step the chksum probe samples (0 = from start) |
| `chksum_end_step` | `0` |  | Last outer step the chksum probe samples (0 = unbounded) |
| `chksum_interior` | `false` |  | Reduce over physical cells only, making `bits` a valid 1-rank-vs-N-rank gate |

### [ocean.mpi]

Multi-rank MPI debug/tuning controls.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `poison_ghosts` | `false` |  | Sentinel-NaN the exchange-covered ghost bands at each outer-step start; unexchanged-ghost consumption becomes a loud NaN. Default off = bit-identical. |

### [ocean.wetdry]

Dynamic wetting/drying for the split-explicit barotropic substep.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Dynamic wet/dry: upwind BT face thickness + positive-definite outflow limiter + bed-blocking momentum gate |
| `dry_depth` | `0.05` | m | Total-depth dry threshold |
| `rewet_depth` | `0.1` | m | Hysteresis re-wet threshold (must exceed dry_depth) |
| `land_margin` | `5.0` | m | Static-land headroom above rest MSL (intertidal cutoff) |
| `heat_full_depth` | `0.0` | m | Below this total depth the surface heat flux ramps down linearly to zero, so thin water warms or cools no faster than a column of this depth (0 = off; must exceed dry_depth; refused with sea ice) |

### [ocean.pgf]

Pressure-gradient-force kernel selector + knobs.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `form` | `"mont"` |  | PGF kernel variant |
| `gprime_gfs` | `9.81` | m/s^2 | Free-surface gravity for the gprime PGF |
| `gprime_gint` | `0.0098` | m/s^2 | Internal-interface reduced gravity (gprime PGF) |
| `gfs_scale` | `1.0` |  | Free-surface gravity scaling (FV_MOM6, MOM6 GFS_scale) |
| `maxvel` | `0.0` | m/s | Velocity-truncation clamp (0 = disabled) |
| `cfl_trunc` | `0.0` |  | Advective-CFL velocity truncation threshold (0 = disabled) |
| `mass_weight` | `false` |  | FV_MOM6 shelf-break hWght mass-weighting at unequal-depth faces |
| `reconstruct_for_pressure` | `false` |  | FV_MOM6 in-layer PLM/PPM T/S reconstruction for the density integral |
| `recon_scheme` | `1` |  | In-layer reconstruction scheme: 1=PLM, 2=PPM |
| `insitu_density` | `true` |  | FV_MOM6 constant-by-layer density at its in-situ pressure (MOM6 PCM parity); false = legacy potential density at [ocean.eos] p_ref. Inert for the linear EOS |
| `linear_eos_exact_face` | `false` |  | FV_MOM6 with the linear EOS: exact along-face integral of the layer pressure increment (MOM6 parity); false = average of the two columns |
| `p_top_in_bc` | `false` |  | FV_MOM6: add the top-of-column load ms%p_top to the pressure-stack surface boundary condition pa(nz+1) = rho_ref*g*eta + p_top |

### [ocean.eos]

Equation-of-state variant selector, liquidus set + reference pressure.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `eos` | `"linear"` |  | Equation-of-state variant |
| `tfreeze_set` | `"seaice"` |  | Named liquidus coefficient set for eos_freezing_point (T_f = l1*S + l2 + l3*p): 'seaice' = SIS2/MOM6 (-0.054, 0, -7.53e-8), 'isomip' = ISOMIP+ (-0.0573, 0.0832, -7.53e-8) |
| `ts_convention` | `"pot_prac"` |  | Meaning of the T/S tracers: 'pot_prac' = potential temperature + practical salinity (default); 'cons_abs' = TEOS-10 Conservative Temperature + Absolute Salinity (roquet_rho/roquet_spv only) |
| `tfreeze_form` | `"linear"` |  | Liquidus form: 'linear' (tfreeze_set coefficients, default) or 'teos_poly' (TEOS-10 CT_freezing_poly(SA,p); needs ts_convention='cons_abs') |
| `tfreeze_sat_frac` | `0.0` |  | Air-saturation fraction of the TEOS-10 polynomial liquidus (0 = no dissolved air; ACCESS-OM3 parity) |
| `c_p` | `3992.0` | J kg-1 K-1 | Seawater heat capacity for ocean heat-flux <-> temperature conversion (MOM6 C_P); 3992 (OM3) by default under both ts_conventions, TEOS-10 cp0 = 3991.86795711963 |
| `p_ref` | `0.0` | Pa | Reference pressure for the potential density ms%rho_layer (horizontally uniform by design; 0 => surface density) |

### [ocean.bdrag]

Bottom-drag selector + coefficients.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `form` | `"quadratic"` |  | Bottom-drag variant |
| `cd` | `0.0` |  | Quadratic drag coefficient (0 disables) |
| `r` | `0.0` | 1/s | Linear Rayleigh coefficient (0 disables) |
| `hbbl` | `0.0` | m | BBL thickness for distributed drag (0 = bed-only) |
| `bg_vel` | `0.0` | m/s | Background velocity floor for distributed drag |
| `bbl_thick_min` | `0.0` | m | Minimum effective BBL thickness |
| `bed_factor` | `1.0` |  | Multiplier on the bed-layer drag tendency only |
| `channel_drag` | `false` |  | Enable per-layer lateral side-wall (channel) Rayleigh drag |
| `cdrag_side` | `0.0` |  | Side-wall drag coefficient (0 disables channel drag) |
| `implicit` | `false` |  | Backward-Euler implicit drag (stable for thin bottom layers) |

### [ocean.tdrag]

Ice-shelf top-drag selector + coefficients (mirror of [ocean.bdrag]).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Enable the ice-shelf top drag (requires [ocean.cavity_dyn] enable) |
| `form` | `"quadratic"` |  | Top-drag variant |
| `cd` | `0.0` |  | Quadratic top-drag coefficient (0 disables); must equal [ocean.cavity_melt] cdrag_top when melt is on |
| `r` | `0.0` | 1/s | Linear Rayleigh top-drag coefficient (0 disables) |
| `htbl` | `0.0` | m | Top-boundary-layer thickness for distributed drag (0 = layer-nz only) |
| `bg_vel` | `0.0` | m/s | Background velocity floor in the quadratic top-drag speed |
| `tbl_thick_min` | `0.0` | m | Minimum effective TBL thickness (0 = fall back to h_min) |
| `implicit` | `false` |  | Backward-Euler top drag inside the drag kernel (stable for thin top layers) |

### [ocean.hdiff]

Along-coordinate (not neutral) constant-coefficient tracer diffusion.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `kappa_h` | `0.0` | m^2/s | Horizontal tracer diffusivity, along the model coordinate (0 disables; ocean path only — coastal's equivalent knob is top-level hdiff_kappa) |

### [ocean.hvisc]

Lateral-viscosity closure + coefficients.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `lateral_closure` | `"none"` |  | Lateral-mixing closure tag |
| `c_smag` | `0.15` |  | Smagorinsky coefficient |
| `c_leith` | `1.0` |  | Leith coefficient |
| `kh_vel_scale` | `0.0` | m/s | Velocity scale for the resolution viscosity floor |
| `ah_bg` | `-1.0` | m^2/s | Background harmonic viscosity (<0 = derive) |
| `ah_max` | `10000.0` | m^2/s | Cap on per-face harmonic viscosity |
| `smag_ah` | `false` |  | Flow-aware biharmonic viscosity (MOM6 SMAGORINSKY_AH) |
| `smag_bi_const` | `0.06` |  | Biharmonic Smagorinsky constant (MOM6 SMAG_BI_CONST) |
| `c_leith_bi` | `0.0` |  | Biharmonic Leith constant (MOM6 LEITH_BI_CONST) |
| `nu_4_bg` | `0.0` | m^4/s | Background biharmonic viscosity floor |
| `nu_4_max` | `1.0e+12` | m^4/s | Cap on per-face biharmonic viscosity |
| `nu_h` | `0.0` | m^2/s | Constant horizontal eddy viscosity |
| `nu_4` | `0.0` | m^4/s | Constant biharmonic eddy viscosity (a floor under smag_ah / leith_biharm) |
| `no_slip` | `false` |  | Coastal lateral BC: false=free-slip (×wet_q), true=no-slip (×(2-wet_q)) |
| `stress_tensor` | `false` |  | MOM6 thickness-weighted stress-div operator + per-cell CFL + coast-mask |
| `bound_coef` | `0.8` |  | Per-cell viscosity-CFL safety coefficient (MOM6 HORVISC_BOUND_COEF) |
| `bound_kh` | `false` |  | Per-face harmonic viscosity CFL clamp on the velocity-Laplacian paths (MOM6 BOUND_KH) |
| `resoln_scaled_visc` | `false` |  | Scale dynamic LAPLACIAN viscosity (Leith/Smag_KH A_h, not biharmonic) by VarMix Res_fn (MOM6 RESOLN_SCALED_KH) |
| `kh_vel_scale_live` | `0.0` | m/s | Live velocity-scale viscosity Kh=U*dx*abs(u) (0=off; distinct from kh_vel_scale floor) |
| `kh_sin_lat` | `0.0` | m^2/s | Latitude Laplacian viscosity floor kh_sin_lat*abs(sin(lat))^kh_pwr_of_sine (0=off; MOM6 KH_SIN_LAT) |
| `kh_pwr_of_sine` | `4.0` |  | Exponent of abs(sin(lat)) in the kh_sin_lat floor (MOM6 KH_PWR_OF_SINE) |
| `bound_thin_layer` | `false` |  | stress_tensor: thin-layer ratio on Kh bound + harmonic corner thickness + T-masked h_u/h_v |
| `biharm_stress` | `false` |  | stress_tensor: biharmonic inside the stress tensor with the joint Laplacian+biharmonic bound |
| `kh_bg_at_points` | `false` |  | stress_tensor: Laplacian floor (vel-scale, sin-lat) built AT T and corner points |
| `ah_vel_scale` | `0.0` | m/s | Biharmonic velocity-scale floor Ah>=U*Delta^3 under smag_ah (0=off; MOM6 AH_VEL_SCALE) |
| `bound_coriolis_biharm` | `false` |  | Coriolis bound on the Smagorinsky biharmonic (needs smag_ah; MOM6 BOUND_CORIOLIS_BIHARM) |
| `bound_coriolis_vel` | `6.0` | m/s | Velocity scale of the bound_coriolis_biharm term (MOM6 BOUND_CORIOLIS_VEL) |
| `kh_aniso` | `0.0` | m^2/s | Anisotropic Laplacian viscosity magnitude (MOM6 KH_ANISO; stress_tensor path only) |
| `aniso_mode` | `0` |  | Anisotropy direction mode (0=grid-relative aniso_dir; MOM6 ANISOTROPIC_MODE) |
| `aniso_dir` | `[1.0, 0.0]` |  | Anisotropy direction (n1,n2) in grid i,j components (MOM6 ANISO_GRID_DIR) |

### [ocean.vmix]

Vertical-mixing module switches + knobs.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `use_closure` | `true` |  | Master switch for the interior closure (PP81 or interior_closure) and its contributors |
| `interior_closure` | `"pp81"` |  | Interior closure under use_closure: pp81 (default), or none (background + other schemes only) |
| `use_kpp` | `true` |  | KPP surface-boundary-layer overlay (needs use_closure) |
| `direct_stress` | `false` |  | Spread wind stress over hmix_stress (MOM6 DIRECT_STRESS) |
| `hmix_stress` | `20.0` | m | Surface-slab thickness for direct_stress |
| `kv_ml_invz2` | `0.0` | m^2/s | Near-surface 1/(z hmix)^2 viscosity (MOM6 KV_ML_INVZ2) |
| `hmix_fixed` | `20.0` | m | Mixed-layer thickness for the KV_ML_INVZ2 profile |
| `harmonic_visc` | `false` |  | Harmonic-mean face thickness in vdiff (MOM6 HARMONIC_VISC) |
| `dt_therm_ratio` | `1` |  | Thermo step runs at ratio*dt_dyn (MOM6 DT_THERM) |
| `diabatic_first` | `true` |  | Thermo step + ALE remap lead (T) or close (F, OM3) each dt_therm interval (MOM6 DIABATIC_FIRST) |
| `dt_tracer_advect_ratio` | `1` |  | Horizontal tracer advect runs at ratio*dt_dyn (MOM6 DT_TRACER_ADVECT) |
| `drain_tracer_batch` | `8` |  | Batched ppm_h3 window drain: tracers per flux/update launch (memory grows with it; bitwise for any value) |
| `tracer_advection_scheme` | `"ppm"` |  | Horizontal tracer-advection scheme (ocean, every-step and windowed drain): ppm, ppm_h3 |
| `tracer_recon` | `"ppm"` |  | Windowed tracer-advect drain face reconstruction (ocean): ppm, weno5, weno7, weno9 |
| `kv_max` | `1.7976931348623157e+308` | m^2/s | Assembly ceiling on kv; huge=off (MOM6 Kd_max momentum) |
| `kd_max` | `1.7976931348623157e+308` | m^2/s | Assembly ceiling on kt/ks; huge=off (MOM6 Kd_max) |
| `kd_smooth_iterations` | `0` |  | 1-2-1 smoothing passes on kv/kt (MOM6 Kd_smooth) |
| `vmix_guard` | `false` |  | Debug-gated negative/NaN diffusivity guard (assembly) |
| `bkgnd_profile` | `false` |  | Bryan-Lewis depth-varying background diffusivity |
| `bkgnd_kd_sfc` | `1.0e-5` | m^2/s | Bryan-Lewis surface-asymptote background Kd |
| `bkgnd_kd_deep` | `1.3e-4` | m^2/s | Bryan-Lewis deep-asymptote background Kd |
| `bkgnd_z0` | `2500.0` | m | Bryan-Lewis transition-centre depth |
| `bkgnd_delta` | `222.0` | m | Bryan-Lewis transition half-width |
| `bkgnd_prandtl` | `-1.0` |  | Background Prandtl number: kv floor = prandtl*Kd_bg + kv_bg; -1 (exact) off, 0 refused |
| `bkgnd_henyey` | `false` |  | Henyey IGW latitude factor on the scalar background (excludes bkgnd_profile; needs a non-cartesian grid) |
| `bkgnd_kd_min` | `-1.0` | m^2/s | Minimum background Kd under the Henyey scaling (negative = 0.01*kt_bg) |
| `bkgnd_henyey_n0_2omega` | `20.0` |  | Henyey N0/(2*Omega) reference stratification ratio |
| `bkgnd_henyey_max_lat` | `95.0` | degN | Latitude poleward of which the Henyey factor floors |
| `pp81_nu0` | `0.01` | m^2/s | PP81 Richardson-dependent viscosity scale |
| `pp81_nu_bg` | `1.0e-4` | m^2/s | PP81 background viscosity (also seeds vmix%kv_bg) |
| `pp81_kappa_bg` | `1.0e-5` | m^2/s | PP81 background diffusivity (also seeds vmix%kt_bg/ks_bg) |
| `pp81_alpha` | `5.0` |  | PP81 Richardson-number scaling coefficient (paper value 5) |
| `shear2_floor` | `1.0e-10` | 1/s^2 | Floor on abs(du/dz)^2+abs(dv/dz)^2 in the PP81 Ri denominator |
| `kpp_ri_crit` | `0.3` |  | Critical bulk Richardson number for KPP BL-depth |
| `kpp_cs_nonlocal` | `6.3` |  | KPP non-local (counter-gradient) transport coefficient C_s |
| `kpp_c_vt2` | `1.8` |  | KPP unresolved-turbulence V_t^2 coefficient (0 disables V_t^2) |
| `buoyancy_coeffs` | `"constant"` |  | Source of alpha/beta for KPP B_0 + double diffusion: constant (scalar [ocean.ic] pair), or eos (active EOS derivatives) |

### [ocean.vdiff]

Backward-Euler vertical-friction solver knobs.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `implicit_stress` | `false` |  | Fold wind stress into the vdiff surface (k=nz) RHS |
| `accel_visc_rem` | `false` |  | RETIRED (refused when set) |
| `implicit_drag` | `false` |  | Fold bottom drag into the vdiff bed (k=1) diagonal |
| `implicit_top_drag` | `false` |  | Fold the ice-shelf top drag into the vdiff surface (k=nz) diagonal, masking the wind RHS under cover |
| `hvel_mom6` | `true` |  | MOM6 HARMONIC_VISC parity: harmonic momentum face thickness with the near-bed upwind blend, and arithmetic h_shear. Suppresses grounded-sliver momentum as MOM6 does |
| `hvel_harmonic` | `false` |  | MOM6 HARMONIC_VISC for the hvel_mom6 face thickness: false = MOM6 default (arithmetic + z_clear near-bed harmonic blend), true = harmonic + near-bed upwind-arithmetic blend |
| `hbbl_visc` | `10.0` | m | Bottom-layer scale for the hvel_mom6 botfn blend without the BBL glue, and the glue's HBBL when ocean_bdrag hbbl = 0 (MOM6 HBBL) |
| `bbl_glue` | `true` |  | MOM6 BOTTOMDRAGLAW: per-face set_viscous_BBL kv_bbl/bbl_thick from the ocean_bdrag law (quadratic or linear); kv_bbl botfn glue at near-bed interfaces + piston bed row replace the bed drag apply. Requires hvel_mom6 |
| `bbl_piston` | `3.0e-4` | m/s | Historical constant BBL piston u* (hand-built slots only; a configured glue takes its drag from ocean_bdrag) |
| `hvel_upwind` | `true` |  | Near-bed upwind blend in the hvel_mom6 thickness build (false = pure harmonic; the u-sign blend flip-flops on roundoff at rest and collapses the BBL glue, PGF_BUG.md par.9.8) |

### [ocean.continuity]

Continuity-PPM positivity controls.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `h_min` | `1.0e-6` | m | PPM positivity-limiter thickness floor |
| `ppm_limit_pos` | `false` |  | Positivity-preserving PPM face limiter (MOM6 PPM_limit_pos) |
| `vol_cfl` | `false` |  | Swept-volume continuity-PPM face thickness (MOM6 vol_CFL) |
| `positive_definite` | `false` |  | Positive-definite split continuity (h>=h_lim, zero mass created; reconstruction floor + per-donor outflux limiter) |
| `renorm_consistent_flux` | `true` |  | uhbt renormalisation: continuous flux for a layer whose upwind donor flips under the correction (MOM6 zonal_flux_adjust); fixes the wrong-sign transport at thickness jumps |

### [ocean.isopycnal]

Lagrangian grounding-stability controls.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `angstrom_h` | `0.0` | m | Minimum-thickness floor on the Lagrangian continuity h-update (MOM6 Angstrom_H analogue) |
| `reset_vanished_u` | `false` |  | Zero face velocity when layer vanished on both adjacent cells |
| `cfl_ignore_vanished` | `false` |  | Exclude vanished layers from MaxCFL / panic / CFL truncation |
| `pgf_skip_nonoverlap` | `true` |  | Zero the face PGF where a grounded layer's z-extents do not overlap across the face AND the layer is at the floor (<= 2*max(angstrom_h, H_VANISHED)) on one side (VCOORD_LAGRANGIAN only, mont / fv_lite / fv_wright / fv_mom6; default ON — kills the spurious at-rest grounded-layer pressure gradient) |
| `conservative_floor` | `false` |  | Conservative min-thickness borrow (replaces the injecting angstrom_h floor) |
| `check_h_positive` | `false` |  | DEBUG: abort on the first negative h_layer, naming the stage + (i,j,k) |

### [ocean.topo]

Basin geometry + surface forcing + Coriolis tilt.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `topo_config` | `"flat"` |  | Bathymetry profile selector |
| `max_depth` | `2000.0` | m | Basin maximum depth |
| `edge_depth` | `100.0` | m | Spoon-bathymetry edge depth |
| `slope_scale` | `400000.0` | m | Spoon-bathymetry exponential decay scale |
| `nl_continent_amp` | `1.0` | nondim | Neverworld2 continent amplitude (1=full continents, 0=aquaplanet+channel) |
| `nl_roughness_amp` | `0.05` | nondim | Neverworld2 bathymetry roughness amplitude |
| `nl_min_depth` | `500.0` | m | Neverworld2 minimum-depth floor (MOM6 MINIMUM_DEPTH analogue) |
| `wind_config` | `"constant"` |  | Surface wind-stress dispatch |
| `taux_magnitude` | `0.1` | Pa | Peak zonal wind stress for wind_config=2gyre/neverworld2 |
| `coriolis_beta` | `0.0` | 1/(s m) | Meridional gradient of f (0 = f-plane) |
| `coriolis_y_ref` | `0.0` | m | Reference y where f = coriolis_f under beta-plane |
| `x_origin` | `0.0` | m | Absolute x of the domain west edge, for topo_config='isomip_plus' (ISOMIP+ ocean box starts at the MISMIP+ x = 320 km) |

### [ocean.ic]

Initial-condition overlay + EOS reference state.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `ic_config` | `""` |  | IC overlay tag |
| `alpha_T` | `1.7e-4` | kg/m^3/degC | Linear-EOS thermal-expansion coefficient (DIMENSIONAL: multiply a fractional 1/degC coefficient by rho_0) |
| `beta_S` | `7.6e-4` | kg/m^3/PSU | Linear-EOS haline contraction coefficient (DIMENSIONAL: multiply a fractional 1/PSU coefficient by rho_0) |
| `T_ref` | `10.0` | degC | Linear-EOS reference temperature |
| `S_ref` | `35.0` | PSU | Linear-EOS reference salinity |
| `rho_0` | `1035.0` | kg/m^3 | Reference density for the linear EOS / Boussinesq PGF |
| `layer_rho_init` | `[-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0]` | kg/m^3 | Per-layer initial density (k=1 bed -> k=nz surface; -1 = EOS init) |
| `rho_lightest` | `-1.0` | kg/m^3 | Linear density-range IC: surface (lightest) layer density; -1 = off |
| `rho_range` | `2.0` | kg/m^3 | Linear density-range IC: top-to-bottom density contrast (MOM6 DENSITY_RANGE) |
| `eady_dT_dy` | `-2.0e-5` | degC/m | Eady IC meridional T gradient |
| `eady_dT_dz` | `0.01` | degC/m | Eady IC vertical stratification |
| `eady_T_ref` | `10.0` | degC | Eady IC reference temperature at z=0,y=y_mid |
| `eady_pert_amp` | `0.001` | degC | Eady IC symmetry-breaking perturbation amplitude |
| `eady_pert_seed` | `12345` |  | RNG seed for the Eady IC perturbation |
| `perturb_temp_amp` | `0.0` | K | Cold-start temperature perturbation amplitude on wet live cells (global-index hash, decomposition independent; 0 = off) |
| `perturb_seed` | `0` |  | Seed of the perturb_temp_amp hash |
| `ga_eta_amp` | `1.0` | m | Geostrophic-adjustment IC: SSH-bump amplitude |
| `ga_length_scale` | `50000.0` | m | Geostrophic-adjustment IC: SSH-bump e-folding scale |
| `ga_x_center` | `-1.0` | m | Geostrophic-adjustment IC: bump x-centre (<0 = auto) |
| `ga_y_center` | `-1.0` | m | Geostrophic-adjustment IC: bump y-centre (<0 = auto) |
| `jet_half_width` | `40000.0` | m | Baroclinic-jet IC: tanh jet half-width L |
| `interface_amp` | `200.0` | m | Baroclinic-jet IC: interface displacement amplitude |
| `pert_amp_frac` | `0.2` |  | Baroclinic-jet IC: meander amplitude as a fraction of interface_amp |
| `pert_nx` | `3` |  | Baroclinic-jet IC: zonal perturbation wavenumber (integer) |
| `upper_layer_rest` | `500.0` | m | Baroclinic-jet IC: upper (surface) layer rest thickness H1 |
| `vortex_x0` | `-1.0` | m | Balanced-vortex IC: centre x (<0 = domain centre) |
| `vortex_y0` | `-1.0` | m | Balanced-vortex IC: centre y (<0 = domain centre) |
| `vortex_radius` | `50000.0` | m | Balanced-vortex IC: Gaussian e-folding radius R (>= 3 dx) |
| `vortex_hv` | `800.0` | m | Balanced-vortex IC: vertical e-folding scale Hv from the surface |
| `vortex_dT` | `1.0` | degC | Balanced-vortex IC: peak surface temperature anomaly (+ warm core) |
| `vortex_T_surf` | `20.0` | degC | Balanced-vortex IC: background temperature at z=0 |
| `vortex_dT_dz` | `0.002` | degC/m | Balanced-vortex IC: background dT/dz (z up; + = warmer toward surface) |
| `vortex_balance` | `"geostrophic"` |  | Balanced-vortex IC: balance level |

### [ocean.zinit]

Z-level T/S initial-condition overlay (A2).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (default off; requires RDB_ENABLE_NETCDF=ON) |
| `source` | `"file"` |  | Where the T(z)/S(z) profile comes from: a pre-regridded NetCDF, or the analytic affine lin_* profile (no file) |
| `input_convention` | `"pot_prac"` |  | source='file': what the T/S variables hold: 'pot_prac' = theta/SP (WOA; converted to CT/SA on read under ts_convention='cons_abs'), 'cons_abs' = CT/SA as is |
| `file` | `""` |  | Path to the model-grid T/S NetCDF |
| `t_var` | `""` |  | Temperature variable-name override (blank tries temp/T/temperature) |
| `s_var` | `""` |  | Salinity variable-name override (blank tries salt/S/salinity) |
| `z_var` | `""` |  | Source-axis variable-name override (blank tries z_src/z/depth/lev) |
| `land_fill_t` | `10.0` | degC | Fallback temperature for dry columns |
| `land_fill_s` | `35.0` | PSU | Fallback salinity for dry columns |
| `lin_t_ref` | `0.0` | degC | source='linear': temperature at the z = 0 datum |
| `lin_dt_dz` | `0.0` | degC/m | source='linear': dT/dz, z positive UP (stable > 0) |
| `lin_s_ref` | `35.0` | PSU | source='linear': salinity at the z = 0 datum |
| `lin_ds_dz` | `0.0` | PSU/m | source='linear': dS/dz, z positive UP (stable < 0) |

### [ocean.data]

Shared time-varying NetCDF input reader (PR-14): registry sizing only.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `max_fields` | `32` |  | Size of the reader's field registry |
| `verbose` | `false` |  | Log every bracket advance (field, records, weight, time) |

### [ocean.dataovr]

File-backed surface forcing (PR-15): wind stress, heat, freshwater.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (default off; requires RDB_ENABLE_NETCDF=ON) |
| `time_mode` | `"linear"` |  | Shared time-axis mode for every active tag |
| `cycle_period` | `0.0` | s | Climatology period (required > 0 when time_mode=cyclic) |
| `t_offset` | `0.0` | s | Added to the model time before the file-axis lookup |
| `oor_clamp` | `false` |  | Clamp an out-of-range query to the end record instead of aborting |
| `tau_x_file` | `""` |  | Path to the zonal wind stress NetCDF (blank ⇒ tag not file-driven) |
| `tau_x_var` | `""` |  | Variable name inside tau_x_file (required when it is set) |
| `tau_x_scale` | `1.0` | Pa | Multiplier applied to the zonal wind stress slab at read |
| `tau_x_add` | `0.0` | Pa | Offset added to the zonal wind stress slab after scale |
| `tau_y_file` | `""` |  | Path to the meridional wind stress NetCDF (blank ⇒ tag not file-driven) |
| `tau_y_var` | `""` |  | Variable name inside tau_y_file (required when it is set) |
| `tau_y_scale` | `1.0` | Pa | Multiplier applied to the meridional wind stress slab at read |
| `tau_y_add` | `0.0` | Pa | Offset added to the meridional wind stress slab after scale |
| `heat_file` | `""` |  | Path to the net surface heat flux (positive down) NetCDF (blank ⇒ tag not file-driven) |
| `heat_var` | `""` |  | Variable name inside heat_file (required when it is set) |
| `heat_scale` | `1.0` | W m-2 | Multiplier applied to the net surface heat flux (positive down) slab at read |
| `heat_add` | `0.0` | W m-2 | Offset added to the net surface heat flux (positive down) slab after scale |
| `evap_file` | `""` |  | Path to the evaporative mass flux (<= 0) NetCDF (blank ⇒ tag not file-driven) |
| `evap_var` | `""` |  | Variable name inside evap_file (required when it is set) |
| `evap_scale` | `1.0` | kg m-2 s-1 | Multiplier applied to the evaporative mass flux (<= 0) slab at read |
| `evap_add` | `0.0` | kg m-2 s-1 | Offset added to the evaporative mass flux (<= 0) slab after scale |
| `lprec_file` | `""` |  | Path to the liquid precipitation (>= 0) NetCDF (blank ⇒ tag not file-driven) |
| `lprec_var` | `""` |  | Variable name inside lprec_file (required when it is set) |
| `lprec_scale` | `1.0` | kg m-2 s-1 | Multiplier applied to the liquid precipitation (>= 0) slab at read |
| `lprec_add` | `0.0` | kg m-2 s-1 | Offset added to the liquid precipitation (>= 0) slab after scale |
| `salt_file` | `""` |  | Path to the surface salt flux (positive salinifies) NetCDF (blank ⇒ tag not file-driven) |
| `salt_var` | `""` |  | Variable name inside salt_file (required when it is set) |
| `salt_scale` | `1.0` | g m-2 s-1 | Multiplier applied to the surface salt flux (positive salinifies) slab at read |
| `salt_add` | `0.0` | g m-2 s-1 | Offset added to the surface salt flux (positive salinifies) slab after scale |
| `lrunoff_file` | `""` |  | Path to the liquid runoff mass flux (>= 0, on wet cells only) NetCDF (blank ⇒ tag not file-driven) |
| `lrunoff_var` | `""` |  | Variable name inside lrunoff_file (required when it is set) |
| `lrunoff_scale` | `1.0` | kg m-2 s-1 | Multiplier applied to the liquid runoff mass flux (>= 0, on wet cells only) slab at read |
| `lrunoff_add` | `0.0` | kg m-2 s-1 | Offset added to the liquid runoff mass flux (>= 0, on wet cells only) slab after scale |
| `frunoff_file` | `""` |  | Path to the frozen runoff / calving mass flux (>= 0, on wet cells only) NetCDF (blank ⇒ tag not file-driven) |
| `frunoff_var` | `""` |  | Variable name inside frunoff_file (required when it is set) |
| `frunoff_scale` | `1.0` | kg m-2 s-1 | Multiplier applied to the frozen runoff / calving mass flux (>= 0, on wet cells only) slab at read |
| `frunoff_add` | `0.0` | kg m-2 s-1 | Offset added to the frozen runoff / calving mass flux (>= 0, on wet cells only) slab after scale |

### [ocean.atm_forcing]

JRA55-do-style prescribed atmospheric state driving bulk-flux ocean/ice surface forcing (PR-C2c).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch |
| `source` | `"jra55do"` |  | Atmospheric-state provider |
| `filelist_tas` | `""` |  | tools/jra_filelist.py-style file list for tas (air temperature); blank = fail loud when enable=true |
| `filelist_huss` | `""` |  | File list for huss (specific humidity) |
| `filelist_uas` | `""` |  | File list for uas (eastward 10 m wind) |
| `filelist_vas` | `""` |  | File list for vas (northward 10 m wind) |
| `filelist_psl` | `""` |  | File list for psl (sea-level pressure) |
| `filelist_rlds` | `""` |  | File list for rlds (downwelling longwave) |
| `filelist_rsds` | `""` |  | File list for rsds (downwelling shortwave, interval mean) |
| `filelist_prra` | `""` |  | File list for prra (liquid precip rate) |
| `filelist_prsn` | `""` |  | File list for prsn (frozen precip rate) |
| `var_tas` | `"tas"` |  | Variable name inside the tas filelist |
| `var_huss` | `"huss"` |  | Variable name inside the huss filelist |
| `var_uas` | `"uas"` |  | Variable name inside the uas filelist |
| `var_vas` | `"vas"` |  | Variable name inside the vas filelist |
| `var_psl` | `"psl"` |  | Variable name inside the psl filelist |
| `var_rlds` | `"rlds"` |  | Variable name inside the rlds filelist |
| `var_rsds` | `"rsds"` |  | Variable name inside the rsds filelist |
| `var_prra` | `"prra"` |  | Variable name inside the prra filelist |
| `var_prsn` | `"prsn"` |  | Variable name inside the prsn filelist |
| `time_mode` | `"interannual"` |  | interannual (default) or repeat_year (RYF) |
| `ryf_start_date` | `"1990-05-01"` |  | RYF window start date (time_mode=repeat_year only) |
| `ryf_period_days` | `365.0` | days | RYF window length (time_mode=repeat_year only) |
| `states_regrid` | `"bilinear"` |  | Horizontal regrid for tas/huss/uas/vas/psl (only 'bilinear' is implemented) |
| `fluxes_regrid` | `"conservative"` |  | Horizontal regrid for rlds/rsds/prra/prsn |
| `sw_interp` | `"coszen"` |  | coszen (default, held interval + diurnal cosine-zenith factor) or linear (plain time-blend) |
| `sw_offset_s` | `5400.0` | s | Time offset applied to the rsds query time before the bracket search (sw_interp=coszen) |
| `orb_year` | `1990` |  | Orbital-parameter year (reserved: v1 coszen uses fixed Spencer (1971) coefficients, so a non-default value is refused) |
| `wind_relative` | `true` |  | Subtract the ocean surface current from the atmospheric wind before the bulk flux |
| `ocean_albedo` | `0.066` |  | Ocean surface shortwave albedo (Large & Yeager 2009) |
| `verbose` | `false` |  | Log every bracket advance of the 9 underlying readers |

### [ocean.atm_slab]

One well-mixed layer of air with prognostic temperature and humidity, replacing the file tas/huss in the bulk fluxes.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (needs [ocean.atm_forcing] and [ocean.bulk_flux]; no SIS2 ice) |
| `height` | `2000.0` | m | Constant height of the air layer |
| `relax_time` | `21600.0` | s | Relaxation time towards the file tas/huss; 0 holds the slab at the file values (the prescribed atmosphere) |
| `advection` | `true` |  | Carry the slab temperature and humidity with the file 10 m wind |
| `wind_max` | `60.0` | m/s | Largest wind speed the advection sub-steps are sized for; a stronger wind stops the run |
| `condensation` | `true` |  | Remove humidity above saturation and warm the slab by its latent heat (the water is not added to the precipitation) |
| `flux_reference` | `"none"` |  | none: the slab receives the whole surface flux; file: the flux minus the reference in shf_ref_file and evap_ref_file |
| `shf_ref_file` | `""` |  | Model-grid file of the reference sensible heat (W/m2, positive upward); required with flux_reference=file |
| `evap_ref_file` | `""` |  | Model-grid file of the reference vapour flux (kg/m2/s, positive upward); may be shf_ref_file |
| `shf_ref_var` | `"aslab_shf"` |  | Variable name inside shf_ref_file |
| `evap_ref_var` | `"aslab_evap"` |  | Variable name inside evap_ref_file |
| `ref_time_mode` | `"linear"` |  | linear: records at their dates; cyclic: one year of records repeated by calendar date; static: record 1 throughout |

### [ocean.bulk_flux]

Monin-Obukhov bulk-flux kernel (Large & Yeager 2004/2009).

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enable` | `false` |  | Master switch (required when [ocean.atm_forcing] enable is on) |
| `n_iter` | `5` |  | Monin-Obukhov iteration count |
| `z_wind` | `10.0` | m | Wind reference height |
| `z_ta` | `2.0` | m | Air temperature / specific humidity reference height |
| `emissivity` | `0.97` |  | Longwave emissivity of seawater |

### [ocean.diag]

Ocean diag-manager output controls.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `enabled` | `true` |  | Enable the per-step diag-manager hook |
| `filename` | `"ocean_diag"` |  | Output file basename (per-rank suffix appended; a warm restart also appends _from_step<step> and never overwrites an earlier file) |
| `dt_out` | `3600.0` |  | Diag-fire cadence (in time_unit) |
| `default_cadence` | `"dt_out"` |  | Cadence of the diags that name none: dt_out, or calendar months (needs [time] start_date) |
| `vgrid` | `"layer"` |  | Default output vertical grid for layer-shaped diags |
| `z_levels` | `[-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0]` | m | Output z-levels when vgrid=z_fixed (positive down) |
| `n_z_levels` | `0` |  | Number of z_levels entries used (0 = none) |
| `sigma_levels` | `[-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0]` |  | Output sigma fractions (0..1) for sigma output; empty = auto-uniform |
| `n_sigma_levels` | `0` |  | Number of sigma_levels entries used (0 = auto) |
| `zstar_levels` | `[-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0]` | m | Output z* reference depths for zstar output; empty = auto-uniform |
| `n_zstar_levels` | `0` |  | Number of zstar_levels entries used (0 = auto) |
| `rho_levels` | `[-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0]` | kg/m^3 | Output potential-density bin edges when vgrid=density; strictly increasing, light->dense |
| `n_rho_levels` | `0` |  | Number of rho_levels entries used (0 = none) |
| `mask_vanished_layers` | `false` |  | Mask below-bottom/pinched remap cells to missing_value (default off) |
| `reproducing_sums` | `true` |  | Order-invariant EFP console totals + budget terms: identical console on every rank count, exact drift residual (false = the pre-v0.1.0 FP sums) |
| `output_precision` | `"double"` |  | Element width of the diag NetCDF data vars; 'single' halves the bytes written (restarts/gauges/console totals stay double regardless) |
| `diag_remap_scheme` | `"ppm"` |  | Reconstruction for the conservative diagnostic vertical remap |
| `diags` | `""` |  | Unified diag list modifying the default set: name[:off][:cadence][:op][:coord][:as=output_name] (e.g. 'vorticity_z:1d  KE:off  vmo:density:mean  vmo:z:mean:as=vmo_z'); cadence <int>s/m/h/d or monthly; default empty = canonical set |

### [ocean.bc]

Open-boundary condition config: per-edge BC type, clamped/inflow Dirichlet values, sponge band, Orlanski radiation, full Flather, per-edge tidal constituents, tidal-OBC nodal correction, wall-velocity masking.

| Knob | Default | Units | Description |
|------|---------|-------|-------------|
| `west` | `"wall"` |  | West edge boundary type |
| `east` | `"wall"` |  | East edge boundary type |
| `south` | `"wall"` |  | South edge boundary type |
| `north` | `"wall"` |  | North edge boundary type ('tripolar_fold' is meaningful here only — Murray bipolar cap; requires grid_config='tripolar' + periodic west/east) |
| `west_clamped_eta` | `0.0` | m | Clamped SSH, west edge |
| `east_clamped_eta` | `0.0` | m | Clamped SSH, east edge |
| `south_clamped_eta` | `0.0` | m | Clamped SSH, south edge |
| `north_clamped_eta` | `0.0` | m | Clamped SSH, north edge |
| `west_clamped_u` | `0.0` | m/s | Clamped normal velocity, west edge |
| `east_clamped_u` | `0.0` | m/s | Clamped normal velocity, east edge |
| `south_clamped_v` | `0.0` | m/s | Clamped normal velocity, south edge |
| `north_clamped_v` | `0.0` | m/s | Clamped normal velocity, north edge |
| `west_inflow_S` | `35.0` | PSU | Inflow salinity, west edge |
| `west_inflow_T` | `10.0` | degC | Inflow temperature, west edge |
| `east_inflow_S` | `35.0` | PSU | Inflow salinity, east edge |
| `east_inflow_T` | `10.0` | degC | Inflow temperature, east edge |
| `south_inflow_S` | `35.0` | PSU | Inflow salinity, south edge |
| `south_inflow_T` | `10.0` | degC | Inflow temperature, south edge |
| `north_inflow_S` | `35.0` | PSU | Inflow salinity, north edge |
| `north_inflow_T` | `10.0` | degC | Inflow temperature, north edge |
| `sponge_width` | `0` |  | Sponge band width in cells (0 disables) |
| `sponge_strength` | `0.0` | 1/s | Peak sponge relaxation rate at the outer face of the band |
| `sponge_relax_tracers` | `false` |  | Extend the sponge relaxation to h_layer + tracers |
| `res_lscale_out` | `0.0` | m | Outflow reservoir length scale (0 = disabled) |
| `res_lscale_in` | `0.0` | m | Inflow reservoir length scale (0 = instantaneous inflow) |
| `radiation_scheme` | `"anomaly"` |  | 'anomaly' = v1 BT-mean + zero-gradient anomaly (default); 'orlanski' = per-layer implicit-upwind radiation (Orlanski 1976) |
| `orlanski_rx_max` | `10.0` | grid cells/step | Clamp on the Orlanski nondimensional phase speed |
| `orlanski_gamma` | `1.0` |  | Running-mean weight (0=full running mean, 1=instant) |
| `nudge_tau_in` | `0.0` | s | Inflow nudging timescale (0 = off) |
| `nudge_tau_out` | `0.0` | s | Outflow nudging timescale (0 = off) |
| `flather_form` | `"legacy"` |  | 'legacy' = v1 Flather (u_ext=0, no interior vel, default); 'full' = half-characteristic form (Flather 1976) |
| `west_ext_u` | `0.0` | m/s | Exterior barotropic u, west edge |
| `east_ext_u` | `0.0` | m/s | Exterior barotropic u, east edge |
| `south_ext_v` | `0.0` | m/s | Exterior barotropic v, south edge |
| `north_ext_v` | `0.0` | m/s | Exterior barotropic v, north edge |
| `west_n_tidal` | `0` |  | Active tidal constituents, west edge |
| `west_tidal_amp` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | m | Constituent amplitudes, west edge |
| `west_tidal_phase` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | rad | Constituent phases, west edge |
| `west_tidal_omega` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | rad/s | Constituent angular frequencies, west edge |
| `east_n_tidal` | `0` |  | Active tidal constituents, east edge |
| `east_tidal_amp` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | m | Constituent amplitudes, east edge |
| `east_tidal_phase` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | rad | Constituent phases, east edge |
| `east_tidal_omega` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | rad/s | Constituent angular frequencies, east edge |
| `south_n_tidal` | `0` |  | Active tidal constituents, south edge |
| `south_tidal_amp` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | m | Constituent amplitudes, south edge |
| `south_tidal_phase` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | rad | Constituent phases, south edge |
| `south_tidal_omega` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | rad/s | Constituent angular frequencies, south edge |
| `north_n_tidal` | `0` |  | Active tidal constituents, north edge |
| `north_tidal_amp` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | m | Constituent amplitudes, north edge |
| `north_tidal_phase` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | rad | Constituent phases, north edge |
| `north_tidal_omega` | `[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]` | rad/s | Constituent angular frequencies, north edge |
| `obc_tidal_nodal` | `false` |  | Apply the 18.6-yr nodal factor + equilibrium/nodal phase to the open-boundary tidal elevation forcing (shares the [ocean.tides] astro generator); when true *_tidal_phase becomes a Greenwich phase lag |
| `mask_wall_velocity` | `true` |  | Zero the T-cell wet-mask in the ghost cells beyond every solid WALL edge at setup, so wall-normal C-grid face velocities are masked rather than left as garbage (default ON; set false to reproduce a pre-fix legacy closed-basin baseline) |
