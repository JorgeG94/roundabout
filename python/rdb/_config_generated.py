"""Generated typed config layer -- DO NOT EDIT.

Emitted by `tools/gen_python_config.py` from the live `nml_schema_t`
(`src/core/rdb_config.F90` -> `build_rdb_schema`, walked via
`schema%render_json`, `src/core/rdb_nml_schema.F90`). One class per
config group; one descriptor attribute per knob, carrying the schema's
own doc/units/default/bounds/enum-set (see `python/rdb/_knob.py`).

ABSENCE IS THE DEFAULT, NOT THE FORTRAN VALUE: every knob starts unset,
and only explicitly-assigned knobs serialise via `to_toml()`
(`python/rdb/_config.py`). This is what gives bit-identity to existing
configs -- a config of all defaults serialises to nothing.

Regenerate with:

    ./build_shared/rdb_nml_json tmp_local_artifacts/schema.json
    python3 tools/gen_python_config.py tmp_local_artifacts/schema.json \
            python/rdb/_config_generated.py

`python/tests/test_config_drift.py` is the anti-drift gate: it runs this
pipeline into a temp file and diffs it against this checked-in file,
failing with the regeneration command above if they differ.
"""

from __future__ import annotations

from ._knob import Bool, Enum, Group, Int, Real, RealArray, Str

class Sim(Group):
    """`[sim]` -- Simulation-regime selector."""

    _group = 'sim'
    _table = 'sim'

    sim_type = Enum(
        'sim_type',
        doc='Simulation regime (ocean is the only regime this build ships)',
        units='',
        required=False,
        default='ocean',
        allowed=('ocean',),
    )


class Grid(Group):
    """`[grid]` -- Structured-grid geometry."""

    _group = 'grid'
    _table = 'grid'

    nx = Int(
        'nx',
        doc='Number of physical cells in x',
        units='',
        required=False,
        default=200,
        has_min=True,
        vmin=1,
    )

    ny = Int(
        'ny',
        doc='Number of physical cells in y',
        units='',
        required=False,
        default=1,
        has_min=True,
        vmin=1,
    )

    dx = Real('dx', doc='Cell size in x', units='m', required=False, default=1.0)

    dy = Real('dy', doc='Cell size in y', units='m', required=False, default=1.0)

    nghost = Int(
        'nghost',
        doc='Ghost cells on each side',
        units='',
        required=False,
        default=3,
        has_min=True,
        vmin=1,
    )


class Time(Group):
    """`[time]` -- Time-integration controls."""

    _group = 'time'
    _table = 'time'

    t_end = Real(
        't_end',
        doc='Simulation end time (in time_unit)',
        units='',
        required=False,
        default=1.0,
    )

    cfl = Real(
        'cfl',
        doc='CFL number for adaptive timestep',
        units='',
        required=False,
        default=0.45,
    )

    dt_max = Real(
        'dt_max',
        doc='Maximum allowable timestep',
        units='s',
        required=False,
        default=10000000000.0,
        dead_on_ocean_path="accepted and type/range-validated but read nowhere in src/ -- the ocean path's adaptive-timestep ceiling comes from the barotropic gravity-wave CFL (auto_n_inner), not this knob",
    )

    dt_fixed = Real(
        'dt_fixed',
        doc='Fixed timestep (0 = adaptive CFL)',
        units='s',
        required=False,
        default=0.0,
    )

    cfl_interval = Int(
        'cfl_interval',
        doc='Recompute CFL timestep every N steps',
        units='',
        required=False,
        default=1,
        has_min=True,
        vmin=1,
        dead_on_ocean_path='accepted and range-validated but read nowhere in src/ -- there is no adaptive-CFL recompute cadence on the ocean path to interval-gate',
    )

    time_unit = Str(
        'time_unit',
        doc='Unit for the long-time fields: s/min/hr/day/year',
        units='',
        required=False,
        default='s',
        max_len=8,
    )

    start_date = Str(
        'start_date',
        doc="Proleptic-Gregorian date t=0 corresponds to ('' = plain relative clock, bit-identical)",
        units='',
        required=False,
        default='',
        max_len=32,
    )

    calendar = Enum(
        'calendar',
        doc='Calendar backing start_date',
        units='',
        required=False,
        default='gregorian',
        allowed=('gregorian', 'standard', 'proleptic_gregorian'),
    )


class Mpi(Group):
    """`[mpi]` -- MPI domain decomposition."""

    _group = 'mpi'
    _table = 'mpi'

    px = Int(
        'px',
        doc='MPI processes in x',
        units='',
        required=False,
        default=1,
        has_min=True,
        vmin=1,
    )

    py = Int(
        'py',
        doc='MPI processes in y',
        units='',
        required=False,
        default=1,
        has_min=True,
        vmin=1,
    )

    x_widths = RealArray(
        'x_widths',
        doc='Optional tile-column widths in cells, west to east: exactly px whole numbers >= 1 summing to nx, the first px entries (the rest stay -1; set px explicitly, it is not auto-factored); unset = even split. Narrow the strips whose columns cost the most (load balance). The narrowest width, not nx/px, then bounds nghost, the tripolar-fold width rule and bt_halo',
        units='',
        required=False,
        default=(-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0),
        size=1024,
    )


class Logging(Group):
    """`[logging]` -- Logger verbosity + status cadence."""

    _group = 'logging'
    _table = 'logging'

    log_level = Enum(
        'log_level',
        doc='Log verbosity',
        units='',
        required=False,
        default='info',
        allowed=('debug', 'verbose', 'info', 'performance', 'warning', 'error'),
    )

    status_interval = Real(
        'status_interval',
        doc='Status-print cadence (in time_unit; 0 = every 100 steps)',
        units='',
        required=False,
        default=0.0,
    )


class Vcoord(Group):
    """`[vcoord]` -- Vertical-coordinate + ALE-remap controls."""

    _group = 'vcoord'
    _table = 'vcoord'

    vcoord_type = Enum(
        'vcoord_type',
        doc='Vertical coordinate type',
        units='',
        required=False,
        default='sigma',
        allowed=('sigma', 'zsigma', 'zstar', 'sigma_shelf_zstar', 'zstar_full', 'zstar_sigma', 'z', 'eulerian_z', 'isopycnal', 'lagrangian', 'gprime', 'z_fixed', 'rho', 'hycom'),
    )

    thickness_config = Enum(
        'thickness_config',
        doc='Initial layer-thickness profile (ocean path)',
        units='',
        required=False,
        default='sigma',
        allowed=('sigma', 'uniform_z'),
    )

    remap_method = Enum(
        'remap_method',
        doc='Vertical remapping method',
        units='',
        required=False,
        default='ppm',
        allowed=('pcm', 'plm', 'ppm', 'ppm_h4', 'pqm'),
    )

    zstar_h_surf_target = Real(
        'zstar_h_surf_target',
        doc='z*-full: target surface-layer thickness (0 = auto)',
        units='m',
        required=False,
        default=0.0,
    )

    zstar_stretching = Enum(
        'zstar_stretching',
        doc='z*-full: surface-concentration stretching',
        units='',
        required=False,
        default='log',
        allowed=('log', 'uniform'),
        dead_on_ocean_path='registered but never copied onto ocean_state%vcoord -- the ocean path always runs STRETCH_UNIFORM regardless of this setting (rdb_ocean_vcoord.F90:179).',
    )

    zstar_h_min = Real(
        'zstar_h_min',
        doc='z*-full: vanishing-layer floor',
        units='m',
        required=False,
        default=0.0001,
    )

    zstar_n_surf = Int(
        'zstar_n_surf',
        doc='z*-full: number of fine near-surface layers (0 = auto)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
        dead_on_ocean_path='registered but never copied onto ocean_state%vcoord -- the ocean path always runs n_surf=0 regardless of this setting (rdb_ocean_vcoord.F90:182).',
    )

    rho_ref_pressure = Real(
        'rho_ref_pressure',
        doc='rho-coord: reference pressure for potential density',
        units='Pa',
        required=False,
        default=20000000.0,
    )

    rho_target_light = Real(
        'rho_target_light',
        doc='rho-coord: lightest (surface) target density',
        units='kg/m^3',
        required=False,
        default=1020.0,
    )

    rho_target_dense = Real(
        'rho_target_dense',
        doc='rho-coord: densest (bed) target density',
        units='kg/m^3',
        required=False,
        default=1030.0,
    )

    rho_target_profile = Enum(
        'rho_target_profile',
        doc='rho/hycom target densities: uniform (rho_target_light..rho_target_dense linspace) or list (rho_target_list)',
        units='',
        required=False,
        default='uniform',
        allowed=('uniform', 'list'),
    )

    rho_target_list = RealArray(
        'rho_target_list',
        doc="rho_target_profile='list': interface densities, lightest first (exactly nz_layers+1 entries)",
        units='kg/m^3',
        required=False,
        default=(-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0),
        size=129,
    )

    regrid_time_scale = Real(
        'regrid_time_scale',
        doc='ALE regrid grid time-filter timescale (0 = jump to target)',
        units='s',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    remap_vel_conserve_ke = Bool(
        'remap_vel_conserve_ke',
        doc='ALE velocity remap: KE-conserving baroclinic-anomaly rescale',
        units='',
        required=False,
        default=False,
    )

    remap_boundary_extrap = Bool(
        'remap_boundary_extrap',
        doc='ALE remap: linear-exact one-sided reconstruction in the k=1/k=nz boundary cells (MOM6 BOUNDARY_EXTRAPOLATION)',
        units='',
        required=False,
        default=False,
    )

    remap_nonuniform_weights = Bool(
        'remap_nonuniform_weights',
        doc='ALE remap: non-uniform-grid PLM slope + PPM edge weights (Colella-Woodward 1984 eqs 1.6-1.8) instead of the equal-thickness specialisations',
        units='',
        required=False,
        default=False,
    )

    remap_kernel = Enum(
        'remap_kernel',
        doc='ALE tracer-remap kernel: stream (k-parallel, no column stacks) or reference (stack oracle); same concentration-form semantics',
        units='',
        required=False,
        default='stream',
        allowed=('stream', 'reference'),
    )

    remap_check_preconditions = Bool(
        'remap_check_preconditions',
        doc="ALE remap: fail loud when a column violates the overlap sweep's preconditions (non-negative thicknesses, matching column totals)",
        units='',
        required=False,
        default=False,
    )

    zfixed_closed_faces = Bool(
        'zfixed_closed_faces',
        doc='z_fixed / zstar / zstar_full partial steps: close every face whose layer is an inert filler on either side (z-level wall, free-slip)',
        units='',
        required=False,
        default=False,
    )

    z_fixed_profile = Enum(
        'z_fixed_profile',
        doc='z_fixed / zstar levels / hycom z* floor nominal layer-thickness profile: uniform (max_depth/nz), list (z_fixed_dz) or tanh stretching',
        units='',
        required=False,
        default='uniform',
        allowed=('uniform', 'list', 'tanh'),
    )

    z_fixed_dz = RealArray(
        'z_fixed_dz',
        doc="z_fixed_profile='list': nominal layer thicknesses, surface first (exactly nz_layers entries). tools/vgrid_to_dz.py converts a MOM6 ocean_vgrid.nc (or a plain interface-depth list) into a ready-to-paste block of this knob -- e.g. ACCESS-OM3's 75-level z* grid, used with vcoord_type='zstar'",
        units='m',
        required=False,
        default=(-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0),
        size=128,
    )

    z_fixed_dz_top = Real(
        'z_fixed_dz_top',
        doc="z_fixed_profile='tanh': surface-layer nominal thickness",
        units='m',
        required=False,
        default=2.0,
    )

    z_fixed_tanh_center = Real(
        'z_fixed_tanh_center',
        doc="z_fixed_profile='tanh': transition centre, fraction of the layer-index span (0 = surface, 1 = bed)",
        units='',
        required=False,
        default=0.5,
        has_min=True,
        vmin=0.0,
        has_max=True,
        vmax=1.0,
    )

    z_fixed_tanh_width = Real(
        'z_fixed_tanh_width',
        doc="z_fixed_profile='tanh': transition width, fraction of the layer-index span",
        units='',
        required=False,
        default=0.25,
    )


class Physics(Group):
    """`[physics]` -- Barotropic physics: bottom drag, wind stress, Coriolis."""

    _group = 'physics'
    _table = 'physics'

    manning_n = Real(
        'manning_n',
        doc='Manning roughness coefficient',
        units='',
        required=False,
        default=0.0,
        dead_on_ocean_path="coastal-legacy A-grid bottom-drag knob; the A-grid god state that read it is gone (see rdb_state.F90's module docstring). The ocean path's drag is [ocean.bdrag].",
    )

    wind_stress_x = Real(
        'wind_stress_x',
        doc='Surface wind stress in x',
        units='Pa',
        required=False,
        default=0.0,
    )

    wind_stress_y = Real(
        'wind_stress_y',
        doc='Surface wind stress in y',
        units='Pa',
        required=False,
        default=0.0,
    )

    coriolis_f = Real(
        'coriolis_f',
        doc='Coriolis parameter f',
        units='1/s',
        required=False,
        default=0.0,
    )


class Output(Group):
    """`[output]` -- File output, I/O server, forcing/restart/gauge files."""

    _group = 'output'
    _table = 'output'

    output_to_file = Bool(
        'output_to_file',
        doc='Enable file output (NetCDF snapshots)',
        units='',
        required=False,
        default=False,
        dead_on_ocean_path='accepted and validated but read nowhere in src/ -- NetCDF output is gated by RDB_ENABLE_NETCDF at build time and by the diag/restart registries at run time, not by this flag',
    )

    output_dir = Str(
        'output_dir',
        doc='Directory for output files',
        units='',
        required=False,
        default='./output',
        max_len=256,
    )

    restart_interval = Real(
        'restart_interval',
        doc='Time between restart writes (0 = none)',
        units='s',
        required=False,
        default=0.0,
    )

    compress_output = Bool(
        'compress_output',
        doc='Deflate-compress NetCDF output',
        units='',
        required=False,
        default=False,
    )

    compress_level = Int(
        'compress_level',
        doc='Deflate level (1=fast, 9=max)',
        units='',
        required=False,
        default=1,
        has_min=True,
        vmin=1,
        has_max=True,
        vmax=9,
    )

    use_io_server = Bool(
        'use_io_server',
        doc='Dedicate one MPI rank per node as I/O server',
        units='',
        required=False,
        default=False,
    )

    bathymetry_file = Str(
        'bathymetry_file',
        doc='NetCDF bathymetry file (empty = flat)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    restart_file = Str(
        'restart_file',
        doc='Restart file for warm start (empty = cold). Diagnostic mean/max/min windows restart empty: checkpoint on an output boundary to keep the first one whole',
        units='',
        required=False,
        default='',
        max_len=256,
    )


class Boundary(Group):
    """`[boundary]` -- Boundary conditions, tidal forcing, inflow/discharge/sponge/nesting."""

    _group = 'boundary'
    _table = 'boundary'

    bc_west = Enum(
        'bc_west',
        doc='West boundary type',
        units='',
        required=False,
        default='wall',
        allowed=('wall', 'open', 'tidal', 'nested', 'inflow', 'discharge', 'clamped', 'sponge', 'chapman'),
        dead_on_ocean_path="coastal-legacy: reaches only warn_unknown_bc and nothing else. The ocean path's edge selector is [ocean.bc] west/east/south/north.",
    )

    bc_east = Enum(
        'bc_east',
        doc='East boundary type',
        units='',
        required=False,
        default='wall',
        allowed=('wall', 'open', 'tidal', 'nested', 'inflow', 'discharge', 'clamped', 'sponge', 'chapman'),
        dead_on_ocean_path="coastal-legacy: reaches only warn_unknown_bc and nothing else. The ocean path's edge selector is [ocean.bc] west/east/south/north.",
    )

    bc_south = Enum(
        'bc_south',
        doc='South boundary type',
        units='',
        required=False,
        default='wall',
        allowed=('wall', 'open', 'tidal', 'nested', 'inflow', 'discharge', 'clamped', 'sponge', 'chapman'),
        dead_on_ocean_path="coastal-legacy: reaches only warn_unknown_bc and nothing else. The ocean path's edge selector is [ocean.bc] west/east/south/north.",
    )

    bc_north = Enum(
        'bc_north',
        doc='North boundary type',
        units='',
        required=False,
        default='wall',
        allowed=('wall', 'open', 'tidal', 'nested', 'inflow', 'discharge', 'clamped', 'sponge', 'chapman'),
        dead_on_ocean_path="coastal-legacy: reaches only warn_unknown_bc and nothing else. The ocean path's edge selector is [ocean.bc] west/east/south/north.",
    )

    n_tidal_constituents = Int(
        'n_tidal_constituents',
        doc='Active tidal constituents (0 = legacy single)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    tidal_amp = RealArray(
        'tidal_amp',
        doc='Constituent amplitudes',
        units='m',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=10,
    )

    tidal_phase = RealArray(
        'tidal_phase',
        doc='Constituent phases',
        units='rad',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=10,
    )

    tidal_omega = RealArray(
        'tidal_omega',
        doc='Constituent angular frequencies',
        units='rad/s',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=10,
    )

    inflow_salinity = Real(
        'inflow_salinity',
        doc='Inflow salinity (<0 = zero-gradient)',
        units='PSU',
        required=False,
        default=-1.0,
        dead_on_ocean_path='stored onto tracer_t%tr_inflow via register_default_tracers but tr_inflow is read nowhere on the ocean path',
    )

    inflow_temperature = Real(
        'inflow_temperature',
        doc='Inflow temperature (<0 = zero-gradient)',
        units='degC',
        required=False,
        default=-999.0,
        dead_on_ocean_path='stored onto tracer_t%tr_inflow via register_default_tracers but tr_inflow is read nowhere on the ocean path',
    )

    sponge_width = Int(
        'sponge_width',
        doc='Sponge layer width in cells',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    sponge_strength = Real(
        'sponge_strength',
        doc='Sponge relaxation rate',
        units='1/s',
        required=False,
        default=0.0,
    )


class Tracer(Group):
    """`[tracer]` -- Salinity + temperature IC/EOS/bounds, sediment transport."""

    _group = 'tracer'
    _table = 'tracer'

    initial_salinity = Real(
        'initial_salinity',
        doc='Initial salinity (uniform IC)',
        units='PSU',
        required=False,
        default=35.0,
    )

    S_ref = Real(
        'S_ref',
        doc='EOS reference salinity',
        units='PSU',
        required=False,
        default=0.0,
        dead_on_ocean_path='RETIRED -- stored onto tracer_t%eos_ref via register_default_tracers but eos_ref is read nowhere on the ocean path. The live ocean-path spelling is [ocean.ic] S_ref; setting THIS one to anything other than its default is a fail-loud configure error (validate_config).',
    )

    beta_S = Real(
        'beta_S',
        doc='Haline contraction coefficient',
        units='kg/m^3/PSU',
        required=False,
        default=0.78,
        dead_on_ocean_path='RETIRED -- stored onto tracer_t%eos_coeff via register_default_tracers but eos_coeff is read nowhere on the ocean path. The live ocean-path spelling is [ocean.ic] beta_S; setting THIS one to anything other than its default is a fail-loud configure error (validate_config).',
    )

    S_min = Real(
        'S_min',
        doc='Lower physical bound for salinity',
        units='PSU',
        required=False,
        default=0.0,
        dead_on_ocean_path='stored onto tracer_t%tr_min via register_default_tracers but tr_min is read nowhere on the ocean path',
    )

    S_max = Real(
        'S_max',
        doc='Upper physical bound for salinity',
        units='PSU',
        required=False,
        default=40.0,
        dead_on_ocean_path='stored onto tracer_t%tr_max via register_default_tracers but tr_max is read nowhere on the ocean path',
    )

    kappa_S_bg = Real(
        'kappa_S_bg',
        doc='Background vertical salinity diffusivity',
        units='m^2/s',
        required=False,
        default=1e-05,
        dead_on_ocean_path="stored onto tracer_t%kappa_bg via register_default_tracers but kappa_bg is read nowhere on the ocean path -- the ocean path's background salt diffusivity is [ocean.vmix] ks_bg",
    )

    S_init_surface = Real(
        'S_init_surface',
        doc='Initial surface salinity at k=nz (linear-in-layer stratified IC; needs S_init_bottom non-zero too)',
        units='PSU',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    S_init_bottom = Real(
        'S_init_bottom',
        doc='Initial bed salinity at k=1 (linear-in-layer stratified IC; needs S_init_surface non-zero too)',
        units='PSU',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    initial_temperature = Real(
        'initial_temperature',
        doc='Initial temperature (uniform IC)',
        units='degC',
        required=False,
        default=15.0,
    )

    T_ref = Real(
        'T_ref',
        doc='EOS reference temperature',
        units='degC',
        required=False,
        default=15.0,
        dead_on_ocean_path='RETIRED -- stored onto tracer_t%eos_ref via register_default_tracers but eos_ref is read nowhere on the ocean path. The live ocean-path spelling is [ocean.ic] T_ref; setting THIS one to anything other than its default is a fail-loud configure error (validate_config).',
    )

    alpha_T = Real(
        'alpha_T',
        doc='Thermal expansion coefficient',
        units='kg/m^3/degC',
        required=False,
        default=0.17,
        dead_on_ocean_path='RETIRED -- the coastal-legacy alpha_T (D2.5): stored onto tracer_t%eos_coeff via register_default_tracers but eos_coeff is read nowhere on the ocean path. The live ocean-path spelling is [ocean.ic] alpha_T; setting THIS one to anything other than its default is a fail-loud configure error (validate_config).',
    )

    T_min = Real(
        'T_min',
        doc='Lower physical bound for temperature',
        units='degC',
        required=False,
        default=-2.0,
        dead_on_ocean_path='stored onto tracer_t%tr_min via register_default_tracers but tr_min is read nowhere on the ocean path',
    )

    T_max = Real(
        'T_max',
        doc='Upper physical bound for temperature',
        units='degC',
        required=False,
        default=40.0,
        dead_on_ocean_path='stored onto tracer_t%tr_max via register_default_tracers but tr_max is read nowhere on the ocean path',
    )

    kappa_T_bg = Real(
        'kappa_T_bg',
        doc='Background vertical temperature diffusivity',
        units='m^2/s',
        required=False,
        default=1e-05,
        dead_on_ocean_path="stored onto tracer_t%kappa_bg via register_default_tracers but kappa_bg is read nowhere on the ocean path -- the ocean path's background heat diffusivity is [ocean.vmix] kt_bg",
    )

    T_init_surface = Real(
        'T_init_surface',
        doc='Initial surface temperature (stratified IC)',
        units='degC',
        required=False,
        default=0.0,
    )

    T_init_bottom = Real(
        'T_init_bottom',
        doc='Initial bed temperature (stratified IC)',
        units='degC',
        required=False,
        default=0.0,
    )


class InitialCondition(Group):
    """`[initial_condition]` -- Coastal initial-condition selector + parameters."""

    _group = 'initial_condition'
    _table = 'initial_condition'

    h0 = Real(
        'h0',
        doc='Background depth (gaussian_hump IC)',
        units='m',
        required=False,
        default=1.0,
    )


class Nonhydrostatic(Group):
    """`[nonhydrostatic]` -- Non-hydrostatic / multilayer: CG-Poisson, PP81/KPP/k-eps vmix, Smagorinsky, BPG, mode split."""

    _group = 'nonhydrostatic'
    _table = 'nonhydrostatic'

    nz_layers = Int(
        'nz_layers',
        doc='Number of sigma layers',
        units='',
        required=False,
        default=2,
        has_min=True,
        vmin=1,
    )

    use_multilayer = Bool(
        'use_multilayer',
        doc='Enable coupled hydrostatic vertical layers',
        units='',
        required=False,
        default=False,
    )

    rho_0 = Real(
        'rho_0',
        doc='Reference density for EOS',
        units='kg/m^3',
        required=False,
        default=1000.0,
    )

    kpp_ri_crit = Real(
        'kpp_ri_crit',
        doc='Critical bulk Richardson number for KPP BL-depth',
        units='',
        required=False,
        default=0.3,
    )

    kpp_cs_nonlocal = Real(
        'kpp_cs_nonlocal',
        doc='KPP non-local (counter-gradient) transport coefficient',
        units='',
        required=False,
        default=6.3,
    )

    kpp_c_vt2 = Real(
        'kpp_c_vt2',
        doc='KPP V_t^2 unresolved-turbulence coefficient (0 = off)',
        units='',
        required=False,
        default=1.8,
    )

    hdiff_kappa = Real(
        'hdiff_kappa',
        doc="Horizontal tracer diffusion coefficient (COASTAL path only; ocean's along-coordinate equivalent is [ocean.hdiff] kappa_h)",
        units='m^2/s',
        required=False,
        default=0.0,
        dead_on_ocean_path="coastal-legacy, per this key's own doc string: stored onto tracer_t%hdiff_kappa via register_default_tracers but hdiff_kappa is read nowhere on the ocean path. Use [ocean.hdiff] kappa_h.",
    )


class OceanKappaShear(Group):
    """`[ocean.kappa_shear]` -- JHL08 shear-driven interior turbulence (kappa-shear)."""

    _group = 'ocean_kappa_shear'
    _table = 'ocean.kappa_shear'

    enable = Bool(
        'enable',
        doc='Master switch (requires use_closure + thermodynamics)',
        units='',
        required=False,
        default=False,
    )

    ri_crit = Real(
        'ri_crit',
        doc='Critical Richardson number',
        units='nondim',
        required=False,
        default=0.25,
    )

    shearmix_rate = Real(
        'shearmix_rate',
        doc='Shear source-rate coefficient',
        units='',
        required=False,
        default=0.089,
    )

    fri_curvature = Real(
        'fri_curvature',
        doc='Ri-function curvature in the shear source',
        units='',
        required=False,
        default=-0.97,
    )

    c_n = Real(
        'c_n',
        doc='TKE decay-rate coefficient vs stratification N',
        units='',
        required=False,
        default=0.24,
    )

    c_s = Real(
        'c_s',
        doc='TKE decay-rate coefficient vs shear S',
        units='',
        required=False,
        default=0.14,
    )

    lambda_ = Real(
        'lambda',
        doc='Buoyancy mixing-length-scale coefficient',
        units='',
        required=False,
        default=0.82,
    )

    lz_rescale = Real(
        'lz_rescale',
        doc='Boundary-distance length-scale rescale factor',
        units='',
        required=False,
        default=1.0,
    )

    kappa_0 = Real(
        'kappa_0',
        doc='Background diffusivity (pre-step kappa)',
        units='m^2/s',
        required=False,
        default=1e-07,
    )

    kappa_seed = Real(
        'kappa_seed',
        doc='Iteration seed diffusivity',
        units='m^2/s',
        required=False,
        default=1.0,
    )

    kappa_trunc = Real(
        'kappa_trunc',
        doc='Diffusivity truncated to 0 below this',
        units='m^2/s',
        required=False,
        default=1e-09,
    )

    tke_bg = Real(
        'tke_bg',
        doc='Background TKE (Q denominator floor)',
        units='m^2/s^2',
        required=False,
        default=0.0,
    )

    tol_err = Real(
        'tol_err',
        doc='Picard convergence tolerance',
        units='',
        required=False,
        default=0.1,
    )

    max_inner_it = Int(
        'max_inner_it',
        doc='Inner Picard iteration cap',
        units='',
        required=False,
        default=50,
        has_min=True,
        vmin=1,
    )

    max_substep_it = Int(
        'max_substep_it',
        doc='Outer adaptive-substep iteration cap',
        units='',
        required=False,
        default=13,
        has_min=True,
        vmin=1,
    )

    dt_refine_trials = Int(
        'dt_refine_trials',
        doc='Refinement trials of the adaptive time-step search after its halving pass (5 = reference scheme)',
        units='',
        required=False,
        default=5,
        has_min=True,
        vmin=0,
    )

    active_window = Bool(
        'active_window',
        doc='Picard sweeps over the active patches (source or live seed, widened by active_window_margin) instead of the whole live column; not bitwise the full sweep',
        units='',
        required=False,
        default=False,
    )

    active_window_margin = Int(
        'active_window_margin',
        doc='Interfaces added on each side of an active patch (inert unless active_window)',
        units='',
        required=False,
        default=3,
        has_min=True,
        vmin=1,
    )

    longest_first = Bool(
        'longest_first',
        doc="Schedule columns longest-first (previous call's cost) so expensive columns do not form the kernel tail; bitwise",
        units='',
        required=False,
        default=False,
    )

    diag_counters = Bool(
        'diag_counters',
        doc='Per-column iteration counters (Picard iterations, substeps, step-search trials, cap hits, min Ri) for the ks_* diagnostics and an end-of-run summary; measurement only, bitwise',
        units='',
        required=False,
        default=False,
    )

    load_balance = Bool(
        'load_balance',
        doc="Cross-rank load balancing: heavy ranks ship whole rows of columns to light ones (plan from the previous call's costs); bitwise",
        units='',
        required=False,
        default=False,
    )

    load_balance_log = Bool(
        'load_balance_log',
        doc='DEV: compute and log the cross-rank kappa-shear load-balance plan each call (nothing moves)',
        units='',
        required=False,
        default=False,
    )

    load_balance_selftest_rows = Int(
        'load_balance_selftest_rows',
        doc='DEV: round-trip the first N owned rows per rank through the packed-record (load-balancing) path on the same rank; 0 = off',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    src_max_chg = Real(
        'src_max_chg',
        doc='Adaptive-dt source-change tolerance band',
        units='',
        required=False,
        default=10.0,
    )

    prandtl_turb = Real(
        'prandtl_turb',
        doc='Kv = prandtl_turb * Kd into the momentum solve',
        units='',
        required=False,
        default=1.0,
    )

    vel_underflow = Real(
        'vel_underflow',
        doc='Velocity snap-to-zero magnitude',
        units='m/s',
        required=False,
        default=0.0,
    )

    massless_merge = Bool(
        'massless_merge',
        doc='Merge vanished (<H_VANISHED) layers onto the massive sub-grid before the column solve (default off; identity columns bypass)',
        units='',
        required=False,
        default=False,
    )

    massless_dz_mom6 = Bool(
        'massless_dz_mom6',
        doc="With massless_merge: merge layers thinner than MOM6's 0.1*sqrt(dt*kappa_0) (KAPPA_SHEAR_ELIM_MASSLESS), not only the vanished ones",
        units='',
        required=False,
        default=False,
    )

    restrictive_tolerance_check = Bool(
        'restrictive_tolerance_check',
        doc='Adaptive-substep halving accepts only inside the narrower tolerance band (MOM6 USE_RESTRICTIVE_TOLERANCE_CHECK)',
        units='',
        required=False,
        default=False,
    )

    at_vertex = Bool(
        'at_vertex',
        doc='Solve the JHL08 columns at C-grid corners (vorticity points) from the native face velocities: corner Kd averaged back to tracer points, corner Kv averaged onto the velocity faces (MOM6 VERTEX_SHEAR)',
        units='',
        required=False,
        default=False,
    )

    vertex_geometric_mean = Bool(
        'vertex_geometric_mean',
        doc='Geometric (vs arithmetic) mean in the corner->centre Kd average (MOM6 VERTEX_SHEAR_GEOMETRIC_MEAN)',
        units='',
        required=False,
        default=False,
    )

    vertex_geomean_kdmin = Real(
        'vertex_geomean_kdmin',
        doc='Floor applied to each corner Kd before the geometric mean (inert unless vertex_geometric_mean; OM5 configs use 1e-9)',
        units='m^2/s',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )


class OceanSlopes(Group):
    """`[ocean.slopes]` -- Isopycnal (neutral) slope diagnostics (Griffies 1998)."""

    _group = 'ocean_slopes'
    _table = 'ocean.slopes'

    enable = Bool(
        'enable',
        doc='Master switch (diagnostic; default off ⇒ no-op)',
        units='',
        required=False,
        default=False,
    )

    kd_smooth = Real(
        'kd_smooth',
        doc='Vert-fill smoothing diffusivity (× dt fills massless layers)',
        units='m^2/s',
        required=False,
        default=1e-06,
    )

    min_dz_for_n2 = Real(
        'min_dz_for_n2',
        doc='Minimum layer thickness floored in the N²/drdz denominator',
        units='m',
        required=False,
        default=1.0,
    )


class OceanGm(Group):
    """`[ocean.gm]` -- Gent-McWilliams thickness diffusion (eddy bolus transport)."""

    _group = 'ocean_gm'
    _table = 'ocean.gm'

    enable = Bool(
        'enable',
        doc='Master switch (requires [ocean.slopes] enable; default off ⇒ no-op)',
        units='',
        required=False,
        default=False,
    )

    khth = Real(
        'khth',
        doc='Thickness diffusivity KhTh (constant-fill; production 1e2-1e3)',
        units='m^2/s',
        required=False,
        default=0.0,
    )

    khth_max_cfl = Real(
        'khth_max_cfl',
        doc='Fraction of the diffusive CFL the face KH may use',
        units='nondim',
        required=False,
        default=0.1,
    )

    khth_slope_max = Real(
        'khth_slope_max',
        doc='Slope magnitude above which the safe-streamfunction blend takes over',
        units='nondim',
        required=False,
        default=0.01,
    )

    use_ebt_struct = Bool(
        'use_ebt_struct',
        doc='EBT vertical structure of KhTh (KHTH_USE_EBT_STRUCT; needs wavespeed use_ebt; default off)',
        units='',
        required=False,
        default=False,
    )

    use_fgnv = Bool(
        'use_fgnv',
        doc='Solve the FGNV (2010) vertical BVP for the GM streamfunction (KHTH_USE_FGNV_STREAMFUNCTION; needs wavespeed)',
        units='',
        required=False,
        default=False,
    )

    fgnv_filter_scale = Real(
        'fgnv_filter_scale',
        doc='FGNV smoothing-term scale: c^2 = scale*c^2, psi_unlim amplified by (1+scale) (FGNV_FILTER_SCALE, > 0)',
        units='nondim',
        required=False,
        default=1.0,
    )

    fgnv_c_min = Real(
        'fgnv_c_min',
        doc='FGNV_C_MIN, accepted for parity but not applied (>= 0)',
        units='m/s',
        required=False,
        default=0.0,
    )

    fgnv_strat_floor = Real(
        'fgnv_strat_floor',
        doc='FGNV N^2 floor as a fraction of Omega: N^2 >= (floor*Omega)^2 (FGNV_STRAT_FLOOR, > 0)',
        units='nondim',
        required=False,
        default=1e-15,
    )

    gm_src_form = Enum(
        'gm_src_form',
        doc="MEKE's GM energy source: 'local' = rho0/4 KH S^2 N^2 h (default); 'work' = PE release by the final bolus transports (MEKE_GM_SRC_ALT=False)",
        units='',
        required=False,
        default='local',
        allowed=('local', 'work'),
    )


class OceanRedi(Group):
    """`[ocean.redi]` -- Redi continuous neutral (along-isopycnal) tracer diffusion."""

    _group = 'ocean_redi'
    _table = 'ocean.redi'

    enable = Bool(
        'enable',
        doc='Master switch (default off ⇒ no-op; augments hdiff_tracer)',
        units='',
        required=False,
        default=False,
    )

    continuous = Bool(
        'continuous',
        doc='Continuous variant (discontinuous deferred R4; false rejected)',
        units='',
        required=False,
        default=True,
    )

    khtr = Real(
        'khtr',
        doc='Redi neutral diffusivity KhTr (production 1e2-1e3)',
        units='m^2/s',
        required=False,
        default=0.0,
    )

    tracer_batch = Int(
        'tracer_batch',
        doc='Tracers per launch in the fast neutral-diffusion path (memory grows with it; bitwise for any value)',
        units='',
        required=False,
        default=4,
        has_min=True,
        vmin=1,
        has_max=True,
        vmax=64,
    )

    check_diffusive_cfl = Bool(
        'check_diffusive_cfl',
        doc='Subcycle Redi so the explicit-diffusion CFL stays <= 1 per pass (default off)',
        units='',
        required=False,
        default=False,
    )

    max_diffusive_cfl = Real(
        'max_diffusive_cfl',
        doc='Redi: cap face coefficients at this cell CFL (<=0 off; OM3 2.0)',
        units='nondim',
        required=False,
        default=-1.0,
    )


class OceanVarmix(Group):
    """`[ocean.varmix]` -- Spatially-varying GM/Redi lateral-diffusivity coefficients."""

    _group = 'ocean_varmix'
    _table = 'ocean.varmix'

    enable = Bool(
        'enable',
        doc='Master switch (requires slopes + wavespeed; default off ⇒ GM uses const khth)',
        units='',
        required=False,
        default=False,
    )

    use_visbeck = Bool(
        'use_visbeck',
        doc='Add the Visbeck/Eady khth_slope_cff·L²·SN baroclinicity term',
        units='',
        required=False,
        default=False,
    )

    resoln_scaled_khth = Bool(
        'resoln_scaled_khth',
        doc='Scale the assembled KhTh by the resolution function',
        units='',
        required=False,
        default=False,
    )

    resoln_scaled_khtr = Bool(
        'resoln_scaled_khtr',
        doc='Scale the assembled KhTr by the resolution function',
        units='',
        required=False,
        default=False,
    )

    gill_equatorial_ld = Bool(
        'gill_equatorial_ld',
        doc='Gill (1982) equatorial-Ld convention (factor 2 in beta_dx2)',
        units='',
        required=False,
        default=True,
    )

    interpolate_res_fn = Bool(
        'interpolate_res_fn',
        doc='Interpolate centre Res_fn to faces (else interpolate cg1, MOM6 default)',
        units='',
        required=False,
        default=False,
    )

    kh_res_fn_power = Int(
        'kh_res_fn_power',
        doc='Resolution-function power p (integer >= 1; 2 is the production form)',
        units='',
        required=False,
        default=2,
    )

    kh_res_scale_coef = Real(
        'kh_res_scale_coef',
        doc='Resolution-function alpha ((alpha·cg1)^p denominator coef)',
        units='nondim',
        required=False,
        default=1.0,
    )

    khth = Real(
        'khth',
        doc='Background thickness diffusivity KhTh',
        units='m^2/s',
        required=False,
        default=0.0,
    )

    khtr = Real(
        'khtr',
        doc='Background tracer diffusivity KhTr (future Redi)',
        units='m^2/s',
        required=False,
        default=0.0,
    )

    khth_slope_cff = Real(
        'khth_slope_cff',
        doc='Visbeck coefficient for the KhTh chain',
        units='nondim',
        required=False,
        default=0.0,
    )

    khtr_slope_cff = Real(
        'khtr_slope_cff',
        doc='Visbeck coefficient for the KhTr chain',
        units='nondim',
        required=False,
        default=0.0,
    )

    khth_min = Real(
        'khth_min',
        doc='Lower clamp on KhTh',
        units='m^2/s',
        required=False,
        default=0.0,
    )

    khth_max = Real(
        'khth_max',
        doc='Upper clamp on KhTh (<= 0 ⇒ no cap)',
        units='m^2/s',
        required=False,
        default=0.0,
    )

    khtr_min = Real(
        'khtr_min',
        doc='Lower clamp on KhTr',
        units='m^2/s',
        required=False,
        default=0.0,
    )

    khtr_max = Real(
        'khtr_max',
        doc='Upper clamp on KhTr (<= 0 ⇒ no cap)',
        units='m^2/s',
        required=False,
        default=0.0,
    )

    visbeck_l_scale = Real(
        'visbeck_l_scale',
        doc='Visbeck length scale L (m); if < 0, abs(L)²·areaCu',
        units='m',
        required=False,
        default=0.0,
    )

    visbeck_max_slope = Real(
        'visbeck_max_slope',
        doc='S² limiter scale (<= 0 ⇒ no limit)',
        units='nondim',
        required=False,
        default=0.0,
    )


class OceanMeke(Group):
    """`[ocean.meke]` -- Prognostic mesoscale eddy kinetic energy (GM<->eddy loop)."""

    _group = 'ocean_meke'
    _table = 'ocean.meke'

    enable = Bool(
        'enable',
        doc='Master switch (requires [ocean.gm] enable; default off ⇒ no-op)',
        units='',
        required=False,
        default=False,
    )

    gmcoeff = Real(
        'gmcoeff',
        doc='PE->MEKE conversion efficiency (< 0 ⇒ off)',
        units='nondim',
        required=False,
        default=-1.0,
    )

    frcoeff = Real(
        'frcoeff',
        doc='Frictional mean->eddy conversion (< 0 ⇒ off; >=0 sources hvisc KE dissipation)',
        units='nondim',
        required=False,
        default=-1.0,
    )

    bgsrc = Real(
        'bgsrc',
        doc='Background energy source',
        units='m^2/s^3',
        required=False,
        default=0.0,
    )

    damping = Real(
        'damping',
        doc='Linear MEKE dissipation rate',
        units='1/s',
        required=False,
        default=0.0,
    )

    kh = Real(
        'kh',
        doc='Background lateral diffusion of MEKE (< 0 ⇒ off)',
        units='m^2/s',
        required=False,
        default=-1.0,
    )

    k4 = Real(
        'k4',
        doc='Background biharmonic diffusion of MEKE (< 0 ⇒ off)',
        units='m^4/s',
        required=False,
        default=-1.0,
    )

    khcoeff = Real(
        'khcoeff',
        doc='MEKE->Kh scaling (<= 0 ⇒ closure off)',
        units='nondim',
        required=False,
        default=1.0,
    )

    cd_scale = Real(
        'cd_scale',
        doc='Bottom/column eddy-velocity ratio',
        units='nondim',
        required=False,
        default=0.0,
    )

    cb = Real(
        'cb',
        doc='Coefficient in gamma_bot (bottomFac2)',
        units='nondim',
        required=False,
        default=25.0,
    )

    ct = Real(
        'ct',
        doc='Coefficient in gamma_bt (barotrFac2)',
        units='nondim',
        required=False,
        default=50.0,
    )

    min_gamma2 = Real(
        'min_gamma2',
        doc='Floor on gamma_b^2/gamma_t^2',
        units='nondim',
        required=False,
        default=0.0001,
    )

    uscale = Real(
        'uscale',
        doc='Background eddy velocity scale for bottom drag',
        units='m/s',
        required=False,
        default=0.0,
    )

    dtscale = Real(
        'dtscale',
        doc='Time-stepping acceleration factor',
        units='nondim',
        required=False,
        default=1.0,
    )

    khth_fac = Real(
        'khth_fac',
        doc='Geom-mean kh -> VarMix KhTh factor (0 ⇒ inert)',
        units='nondim',
        required=False,
        default=0.0,
    )

    khtr_fac = Real(
        'khtr_fac',
        doc='Geom-mean kh -> VarMix KhTr factor (0 ⇒ inert)',
        units='nondim',
        required=False,
        default=0.0,
    )

    backscatter = Bool(
        'backscatter',
        doc='Enable MEKE -> momentum harmonic backscatter (negative viscosity); default off ⇒ bit-identical',
        units='',
        required=False,
        default=False,
    )

    backscatter_visc_coeff_ku = Real(
        'backscatter_visc_coeff_ku',
        doc='Backscatter efficiency: coeff*sqrt(2*E)*Lmix SUBTRACTED from the harmonic viscosity (= minus MOM6 MEKE_VISCOSITY_COEFF_KU; 0 ⇒ inert)',
        units='nondim',
        required=False,
        default=0.0,
    )

    ku_visc_coeff = Real(
        'ku_visc_coeff',
        doc='MOM6 MEKE_VISCOSITY_COEFF_KU, MOM6 sign: coeff*sqrt(2*E)*Lmix ADDED to the harmonic viscosity (0 ⇒ inert)',
        units='nondim',
        required=False,
        default=0.0,
    )

    khmeke_fac = Real(
        'khmeke_fac',
        doc='meke%kh -> MEKE self-diffusivity factor',
        units='nondim',
        required=False,
        default=0.0,
    )

    advection_factor = Real(
        'advection_factor',
        doc='Barotropic-transport advection scaling (0 ⇒ off)',
        units='nondim',
        required=False,
        default=0.0,
    )

    cdrag = Real(
        'cdrag',
        doc='Bottom drag coefficient for MEKE',
        units='nondim',
        required=False,
        default=0.0025,
    )

    use_bbl_drag = Bool(
        'use_bbl_drag',
        doc='Add resolved u_bed^2 to the MEKE bottom-drag rate (default off ⇒ bit-identical)',
        units='',
        required=False,
        default=False,
    )

    alpha_deform = Real(
        'alpha_deform',
        doc='Weight on deformation length scale',
        units='nondim',
        required=False,
        default=0.0,
    )

    alpha_rhines = Real(
        'alpha_rhines',
        doc='Weight on Rhines length scale (v1 default 0 ⇒ inert)',
        units='nondim',
        required=False,
        default=0.0,
    )

    alpha_eady = Real(
        'alpha_eady',
        doc='Weight on Eady length scale (needs VarMix SN)',
        units='nondim',
        required=False,
        default=0.0,
    )

    alpha_frict = Real(
        'alpha_frict',
        doc='Weight on frictional-arrest length scale',
        units='nondim',
        required=False,
        default=0.0,
    )

    alpha_grid = Real(
        'alpha_grid',
        doc='Weight on grid length scale',
        units='nondim',
        required=False,
        default=0.0,
    )


class OceanTidalMixing(Group):
    """`[ocean.tidal_mixing]` -- St-Laurent/Simmons internal-tide interior diapycnal mixing."""

    _group = 'ocean_tidal_mixing'
    _table = 'ocean.tidal_mixing'

    enable = Bool(
        'enable',
        doc='Master switch (requires use_closure + thermodynamics)',
        units='',
        required=False,
        default=False,
    )

    gamma = Real(
        'gamma',
        doc='Local-dissipation fraction q (GAMMA_ITIDES)',
        units='nondim',
        required=False,
        default=0.3333,
    )

    mu = Real(
        'mu',
        doc='Mixing efficiency Gamma_mix (MU_ITIDES)',
        units='nondim',
        required=False,
        default=0.2,
    )

    zeta = Real(
        'zeta',
        doc='Bottom decay scale (INT_TIDE_DECAY_SCALE)',
        units='m',
        required=False,
        default=500.0,
    )

    kd_max = Real(
        'kd_max',
        doc='Per-layer physical Kd cap (<0 => no cap)',
        units='m^2/s',
        required=False,
        default=0.01,
    )

    prandtl_tidal = Real(
        'prandtl_tidal',
        doc='Kv = prandtl_tidal * Kd',
        units='',
        required=False,
        default=1.0,
    )

    min_zbot = Real(
        'min_zbot',
        doc='Mask off where column depth H < min_zbot',
        units='m',
        required=False,
        default=0.0,
    )

    e_uniform = Real(
        'e_uniform',
        doc='Uniform bottom internal-tide energy input E',
        units='W m-2',
        required=False,
        default=0.0,
    )

    e_compute = Bool(
        'e_compute',
        doc='State-dependent E = min(TKE_coef*N_bot, e_max) (v1.1)',
        units='',
        required=False,
        default=False,
    )

    kappa_itides = Real(
        'kappa_itides',
        doc='Topographic wavenumber (v1.1 E recompute)',
        units='m^-1',
        required=False,
        default=0.00062832,
    )

    kappa_h2 = Real(
        'kappa_h2',
        doc='KAPPA_H2_FACTOR (v1.1 E recompute)',
        units='',
        required=False,
        default=1.0,
    )

    utide = Real(
        'utide',
        doc='RMS barotropic tidal velocity (v1.1 E recompute)',
        units='m/s',
        required=False,
        default=0.0,
    )

    h2_rough = Real(
        'h2_rough',
        doc='Sub-grid topographic roughness variance <h^2>',
        units='m^2',
        required=False,
        default=0.0,
    )

    frac_rough = Real(
        'frac_rough',
        doc='Roughness clamp <h^2> <= (frac_rough*H)^2',
        units='',
        required=False,
        default=0.1,
    )

    e_max = Real(
        'e_max',
        doc='TKE_itide_max cap on E',
        units='W m-2',
        required=False,
        default=1000.0,
    )

    tideamp_source = Enum(
        'tideamp_source',
        doc='Tidal speed source: uniform (utide), or file (static 2-D field; needs e_compute)',
        units='',
        required=False,
        default='uniform',
        allowed=('uniform', 'file'),
    )

    tideamp_file = Str(
        'tideamp_file',
        doc='NetCDF file with the tidal-amplitude field',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    tideamp_var = Str(
        'tideamp_var',
        doc='Variable name in tideamp_file (m/s)',
        units='',
        required=False,
        default='tideamp',
        max_len=64,
    )

    h2_source = Enum(
        'h2_source',
        doc='Roughness-variance source: uniform (h2_rough), or file (static 2-D field; needs e_compute)',
        units='',
        required=False,
        default='uniform',
        allowed=('uniform', 'file'),
    )

    h2_file = Str(
        'h2_file',
        doc='NetCDF file with the roughness-variance field',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    h2_var = Str(
        'h2_var',
        doc='Variable name in h2_file (m^2)',
        units='',
        required=False,
        default='h2',
        max_len=64,
    )

    n2_bot_rough_avg = Bool(
        'n2_bot_rough_avg',
        doc='Near-bed N^2 averaged over the roughness height and imposed in that span (OM3: true)',
        units='',
        required=False,
        default=False,
    )

    energy_limiter = Enum(
        'energy_limiter',
        doc='kd_max handling: clamp (clip Kd, discard power), or reinject (cap layer TKE, pass excess up) (OM3: reinject)',
        units='',
        required=False,
        default='clamp',
        allowed=('clamp', 'reinject'),
    )

    bed_share = Enum(
        'bed_share',
        doc='Bed-layer power share: discard, or lump into the first interior layer (OM3: lump)',
        units='',
        required=False,
        default='discard',
        allowed=('discard', 'lump'),
    )

    n2_layer_form = Enum(
        'n2_layer_form',
        doc='Layer N^2: legacy (interface value), or mean_interfaces (mean of the two bounding jumps; always under polzin) (OM3: mean_interfaces)',
        units='',
        required=False,
        default='legacy',
        allowed=('legacy', 'mean_interfaces'),
    )

    profile = Enum(
        'profile',
        doc='Vertical structure: stlaurent (exponential), or polzin (WKB-stretched algebraic; needs e_compute) (OM3: polzin)',
        units='',
        required=False,
        default='stlaurent',
        allowed=('stlaurent', 'polzin'),
    )

    nu_polzin = Real(
        'nu_polzin',
        doc='Polzin decay-scale constant NU_POLZIN',
        units='',
        required=False,
        default=0.0697,
    )

    nbotref_polzin = Real(
        'nbotref_polzin',
        doc='Polzin reference bottom N (NBOTREF_POLZIN)',
        units='s^-1',
        required=False,
        default=0.000961,
    )

    polzin_decay_scale_factor = Real(
        'polzin_decay_scale_factor',
        doc='Multiplier on the Polzin decay scale',
        units='',
        required=False,
        default=1.0,
    )

    polzin_scale_max_factor = Real(
        'polzin_scale_max_factor',
        doc='Polzin stretched scale capped at this multiple of the depth',
        units='',
        required=False,
        default=1.0,
    )

    polzin_min_decay_scale = Real(
        'polzin_min_decay_scale',
        doc='Floor on the unstretched Polzin decay scale',
        units='m',
        required=False,
        default=0.0,
    )


class OceanBblMixing(Group):
    """`[ocean.bbl_mixing]` -- Law-of-the-wall bottom-boundary-layer diapycnal mixing (tracer diffusivity)."""

    _group = 'ocean_bbl_mixing'
    _table = 'ocean.bbl_mixing'

    enable = Bool(
        'enable',
        doc='Master switch (needs the per-face viscous BBL + thermodynamics)',
        units='',
        required=False,
        default=False,
    )

    effic = Real(
        'effic',
        doc='Fraction of the BBL mean-KE loss spent on mixing (BBL_EFFIC; OM3: 0.01)',
        units='nondim',
        required=False,
        default=0.2,
    )

    max_decay = Real(
        'max_decay',
        doc='Upper bound on the upward power decay length (BBL_MIXING_MAX_DECAY)',
        units='m',
        required=False,
        default=200.0,
    )

    use_omega = Bool(
        'use_omega',
        doc='Floor N^2 at Omega^2 in the energy bound (LOTW_BBL_USE_OMEGA)',
        units='',
        required=False,
        default=True,
    )

    von_karman = Real(
        'von_karman',
        doc='Von Karman constant (VON_KARMAN_BBL)',
        units='',
        required=False,
        default=0.41,
    )

    kd_max = Real(
        'kd_max',
        doc='Cap on the BBL diffusivity and unstratified fill value (KD_MAX)',
        units='m^2/s',
        required=False,
        default=0.1,
    )


class OceanConv(Group):
    """`[ocean.conv]` -- Brunt-Vaisala-triggered convective adjustment (interior closure contributor)."""

    _group = 'ocean_conv'
    _table = 'ocean.conv'

    enable = Bool(
        'enable',
        doc='Master switch (requires use_closure + thermodynamics)',
        units='',
        required=False,
        default=False,
    )

    kd_conv = Real(
        'kd_conv',
        doc='Convective tracer diffusivity (KD_CONV)',
        units='m^2/s',
        required=False,
        default=1.0,
    )

    prandtl_conv = Real(
        'prandtl_conv',
        doc='Kv_conv = prandtl_conv * kd_conv',
        units='',
        required=False,
        default=1.0,
    )

    n2_thresh = Real(
        'n2_thresh',
        doc='Trigger threshold on N^2 (BV_SQR_CONV)',
        units='s^-2',
        required=False,
        default=0.0,
    )


class OceanPorous(Group):
    """`[ocean.porous]` -- Porous barriers: subgrid sill/strait blocking of the C-grid face widths."""

    _group = 'ocean_porous'
    _table = 'ocean.porous'

    enable = Bool(
        'enable',
        doc='Master switch (ocean multilayer path only; fails loud with wetdry enable; composes with bt_halo > 0)',
        units='',
        required=False,
        default=False,
    )

    source = Enum(
        'source',
        doc="Along-face bathymetry-statistics source ('resolved' is a wet-gated proxy; 'file' is deferred)",
        units='',
        required=False,
        default='resolved',
        allowed=('resolved', 'file'),
    )

    eta_interp = Enum(
        'eta_interp',
        doc="Interface height at the velocity point (PORBAR_ETA_INTERP); 'max' is the LEAST blocking, 'min' the most",
        units='',
        required=False,
        default='max',
        allowed=('max', 'min', 'arithmetic', 'harmonic'),
    )

    masking_depth = Real(
        'masking_depth',
        doc='Faces shallower than this stay fully open (PORBAR_MASKING_DEPTH, positive below the surface)',
        units='m',
        required=False,
        default=0.0,
    )


class OceanDdiff(Group):
    """`[ocean.ddiff]` -- Double diffusion: salt fingering + diffusive convection (folded into the heat/salt split)."""

    _group = 'ocean_ddiff'
    _table = 'ocean.ddiff'

    enable = Bool(
        'enable',
        doc='Master switch (requires thermodynamics)',
        units='',
        required=False,
        default=False,
    )

    strat_param_max = Real(
        'strat_param_max',
        doc='R_rho salt-fingering cutoff (STRAT_PARAM_MAX)',
        units='',
        required=False,
        default=2.55,
    )

    kappa_ddiff_s = Real(
        'kappa_ddiff_s',
        doc='Leading salt-fingering diffusivity K_f (KAPPA_DDIFF_S)',
        units='m^2/s',
        required=False,
        default=0.0001,
    )

    ddiff_exp1 = Real(
        'ddiff_exp1',
        doc='Inner fingering exponent (DDIFF_EXP1)',
        units='',
        required=False,
        default=1.0,
    )

    ddiff_exp2 = Real(
        'ddiff_exp2',
        doc='Outer fingering exponent (DDIFF_EXP2)',
        units='',
        required=False,
        default=3.0,
    )

    param1 = Real(
        'param1',
        doc='MC76 convection exterior coeff (KAPPA_DDIFF_PARAM1)',
        units='',
        required=False,
        default=0.909,
    )

    param2 = Real(
        'param2',
        doc='MC76 convection middle coeff (KAPPA_DDIFF_PARAM2)',
        units='',
        required=False,
        default=4.6,
    )

    param3 = Real(
        'param3',
        doc='MC76 convection interior coeff (KAPPA_DDIFF_PARAM3)',
        units='',
        required=False,
        default=-0.54,
    )

    mol_diff = Real(
        'mol_diff',
        doc='Molecular diffusivity scaling convection (MOL_DIFF)',
        units='m^2/s',
        required=False,
        default=1.5e-06,
    )

    use_k90 = Bool(
        'use_k90',
        doc='Convection form: MC76 (default) vs Kelley-90',
        units='',
        required=False,
        default=False,
    )


class OceanTides(Group):
    """`[ocean.tides]` -- Equilibrium (astronomical) body-force tide (C1) + scalar SAL (C2)."""

    _group = 'ocean_tides'
    _table = 'ocean.tides'

    enable = Bool(
        'enable',
        doc='Master switch (requires a non-cartesian grid)',
        units='',
        required=False,
        default=False,
    )

    use_sal = Bool(
        'use_sal',
        doc='Apply scalar self-attraction & loading (C2)',
        units='',
        required=False,
        default=False,
    )

    beta_sal = Real(
        'beta_sal',
        doc='Scalar SAL factor beta (~0.085-0.12)',
        units='',
        required=False,
        default=0.0,
    )

    add_nodal = Bool(
        'add_nodal',
        doc='Apply the 18.6-yr nodal f/u corrections',
        units='',
        required=False,
        default=False,
    )

    constituents = Str(
        'constituents',
        doc="Active constituent list (e.g. 'M2 S2 K1 O1')",
        units='',
        required=False,
        default='M2 S2 N2 K2 K1 O1 P1 Q1',
        max_len=64,
    )

    ref_date = Str(
        'ref_date',
        doc='Astronomical reference date YYYY-MM-DD',
        units='',
        required=False,
        default='1900-01-01',
        max_len=16,
    )

    nodal_ref_date = Str(
        'nodal_ref_date',
        doc="Nodal reference date ('' => ref_date)",
        units='',
        required=False,
        default='',
        max_len=16,
    )


class OceanPsurf(Group):
    """`[ocean.psurf]` -- Atmospheric surface-pressure loading / inverse barometer (PR-17)."""

    _group = 'ocean_psurf'
    _table = 'ocean.psurf'

    enable = Bool(
        'enable',
        doc='Master switch (split-solver only; requires [ocean.forcing] enable_components=true)',
        units='',
        required=False,
        default=False,
    )

    in_eos = Bool(
        'in_eos',
        doc='Also feed the surface load to the equation of state as the top-of-column pressure p_top (requires enable=true; refused with the unported pressure builders)',
        units='',
        required=False,
        default=False,
    )

    ice_load = Bool(
        'ice_load',
        doc="Sea-ice + snow mass loading: p_surf = p_surf_const + g*(rho_i*vice + rho_s*vsno) (CICE-port ice only; REQUIRED by freshwater='mass' with sea ice, refused without it; requires enable=true)",
        units='',
        required=False,
        default=False,
    )

    obc_inverse_barometer = Bool(
        'obc_inverse_barometer',
        doc="Open edges: the exterior sea level of an 'open' or 'tidal' edge stands at the inverse barometer of the load at the edge (required by ice_load with an open edge and moving ice; requires enable=true and a load; refused with tides, wetdry, 'chapman' and 'nested' edges)",
        units='',
        required=False,
        default=False,
    )

    obc_p_ref = Real(
        'obc_p_ref',
        doc='Sea-level pressure at which an open edge under obc_inverse_barometer with atm_load stands at its prescribed level (the mean over the ocean)',
        units='Pa',
        required=False,
        default=101325.0,
    )

    atm_load = Bool(
        'atm_load',
        doc="Add the bulk forcing's sea-level pressure (p_surf_atm = psl) to p_surf: the atmosphere's inverse barometer, seam ghosts exchanged every step (requires enable=true and [ocean.bulk_flux] enable). Off: p_surf stays the p_surf_const seed",
        units='',
        required=False,
        default=False,
    )

    ice_load_balance_ic = Bool(
        'ice_load_balance_ic',
        doc='Cold start with ice_load: lower the initial sea surface under the ice by (rho_i*vice+rho_s*vsno)/rho_0 so the start is in balance with the load (never on a warm restart)',
        units='',
        required=False,
        default=True,
    )

    p_surf_const = Real(
        'p_surf_const',
        doc='Uniform atmospheric surface pressure (Pa) seeded into p_surf_atm (uniform => provably inert)',
        units='',
        required=False,
        default=0.0,
    )

    ice_load_min_column = Real(
        'ice_load_min_column',
        doc="[m] Grounded ice: the ice weight that would press a column's resting depth below this water thickness is carried by the seabed (the load in p_surf is capped at rho0*g*max(H_ref - value, 0)); 0 = no cap; requires ice_load when > 0",
        units='',
        required=False,
        default=0.0,
    )

    rigid_ice = Bool(
        'rigid_ice',
        doc='Rigid sea ice (MOM6 USE_RIGID_SEA_ICE + DYNAMIC_SURFACE_PRESSURE): under a load heavier than rigid_ice_mass a dynamic surface pressure c*(eta_pred - eta) damps the barotropic substeps; load mass = p_surf/g (requires enable=true; refused with wetdry and bt_halo > 0)',
        units='',
        required=False,
        default=False,
    )

    rigid_ice_mass = Real(
        'rigid_ice_mass',
        doc='[kg/m2] Load mass above which the ice is rigid (MOM6 SEA_ICE_RIGID_MASS; OM3 sets 100); >= 0',
        units='',
        required=False,
        default=1000.0,
    )

    rigid_ice_kv = Real(
        'rigid_ice_kv',
        doc='[m2/s] Ice viscosity of the rigidity (MOM6 KV_SEA_ICE); > 0',
        units='',
        required=False,
        default=1000000000.0,
    )

    rigid_ice_density = Real(
        'rigid_ice_density',
        doc='[kg/m3] Ice density of the rigidity (MOM6 DENSITY_SEA_ICE); > 0',
        units='',
        required=False,
        default=900.0,
    )

    rigid_ice_length = Real(
        'rigid_ice_length',
        doc='[m] Length at which the rigidity damps like a Laplacian (MOM6 ICE_LENGTH_DYN_PSURF); > 0',
        units='',
        required=False,
        default=10000.0,
    )

    rigid_ice_const = Real(
        'rigid_ice_const',
        doc='Fraction of the substep stability limit the coefficient may reach (MOM6 CONST_DYN_PSURF); in (0, 1]',
        units='',
        required=False,
        default=0.9,
    )


class OceanCavityDyn(Group):
    """`[ocean.cavity_dyn]` -- Static ice-shelf cavity geometry: prescribed draft + barotropic datum bt_H_ref = b - z_draft."""

    _group = 'ocean_cavity_dyn'
    _table = 'ocean.cavity_dyn'

    enable = Bool(
        'enable',
        doc='Master switch (split solver, fv_mom6 PGF, sigma/z_fixed only; multi-rank with a few refused combinations)',
        units='',
        required=False,
        default=False,
    )

    draft_config = Enum(
        'draft_config',
        doc="Draft source: analytic shape, or 'file' (static 2-D NetCDF on the model grid)",
        units='',
        required=False,
        default='none',
        allowed=('none', 'flat', 'linear', 'file'),
    )

    draft_source = Enum(
        'draft_source',
        doc="Whether the formula gives the ice-base DEPTH or an ice THICKNESS ('in_situ' isostasy is deferred)",
        units='',
        required=False,
        default='draft',
        allowed=('draft', 'thickness', 'in_situ'),
    )

    draft_depth = Real(
        'draft_depth',
        doc="Draft amplitude (ice thickness under draft_source='thickness')",
        units='m',
        required=False,
        default=0.0,
    )

    draft_slope = Real(
        'draft_slope',
        doc="d(draft)/dx for draft_config='linear' (dimensionless; converted to grid units)",
        units='',
        required=False,
        default=0.0,
    )

    draft_x0 = Real(
        'draft_x0',
        doc="Western edge of the shelf box, and the anchor of the 'linear' profile (+/-1e30 => no limit)",
        units='m',
        required=False,
        default=-1e+30,
    )

    draft_x1 = Real(
        'draft_x1',
        doc='Eastern edge of the shelf box = the calving front (+/-1e30 => no limit)',
        units='m',
        required=False,
        default=1e+30,
    )

    draft_y0 = Real(
        'draft_y0',
        doc='Southern edge of the shelf box (+/-1e30 => no limit)',
        units='m',
        required=False,
        default=-1e+30,
    )

    draft_y1 = Real(
        'draft_y1',
        doc='Northern edge of the shelf box (+/-1e30 => no limit)',
        units='m',
        required=False,
        default=1e+30,
    )

    draft_file = Str(
        'draft_file',
        doc="draft_config='file': NetCDF path (variable must be (x,y,t) Fortran order, on the model grid; record 1 read)",
        units='',
        required=False,
        default='',
        max_len=256,
    )

    draft_var = Str(
        'draft_var',
        doc="draft_config='file': 2-D variable name (ISOMIP+ ships 'iceDraft')",
        units='',
        required=False,
        default='iceDraft',
        max_len=64,
    )

    draft_sign = Enum(
        'draft_sign',
        doc="draft_config='file': sign convention of the file values (ISOMIP+ iceDraft is an ELEVATION)",
        units='',
        required=False,
        default='depth',
        allowed=('depth', 'positive_down', 'elevation', 'positive_up'),
    )

    h_min_cavity = Real(
        'h_min_cavity',
        doc='Grounding cutoff: b - z_draft below this is LAND (never a thin film under grounded ice)',
        units='m',
        required=False,
        default=10.0,
    )

    grounded_max_frac = Real(
        'grounded_max_frac',
        doc='Fail loud if more than this fraction of the interior columns ground',
        units='',
        required=False,
        default=0.5,
    )

    rho_ice = Real(
        'rho_ice',
        doc="Ice density, consulted only by draft_source='thickness'",
        units='kg/m^3',
        required=False,
        default=918.0,
    )

    trim_ic_for_p_surf = Bool(
        'trim_ic_for_p_surf',
        doc="Trim the initial column top so the displaced water's weight equals the ice load (MOM6 TRIM_IC_FOR_P_SURF; linear EOS + zinit source='linear' only)",
        units='',
        required=False,
        default=False,
    )


class OceanCavityMelt(Group):
    """`[ocean.cavity_melt]` -- Ice-shelf basal-melt thermodynamics: the three-equation interface, its exchange law, and the far-field sampling depth."""

    _group = 'ocean_cavity_melt'
    _table = 'ocean.cavity_melt'

    enable = Bool(
        'enable',
        doc="Master switch (requires [ocean.cavity_dyn], tfreeze_set='isomip' unless ts_convention='cons_abs', and the surface-flux component set)",
        units='',
        required=False,
        default=False,
    )

    exchange_law = Enum(
        'exchange_law',
        doc='Turbulent exchange law; laws other than const_gamma/hj99/yung25 are RESERVED and refused at configure',
        units='',
        required=False,
        default='const_gamma',
        allowed=('const_gamma', 'hj99', 'yung25', 'jenkins91', 'rosevear22', 'vt19', 'mk18', 'burchard22', 'jenkins21'),
    )

    gamma_t = Real(
        'gamma_t',
        doc='Dimensionless heat-transfer coefficient Gamma_T (ISOMIP+ starting guess; tune per coordinate)',
        units='',
        required=False,
        default=0.022,
        has_min=True,
        vmin=0.0,
    )

    gamma_s = Real(
        'gamma_s',
        doc='Dimensionless salt-transfer coefficient Gamma_S (negative = unset = gamma_t/35)',
        units='',
        required=False,
        default=-1.0,
    )

    cdrag_top = Real(
        'cdrag_top',
        doc='Top drag coefficient for the MELT friction velocity (no momentum drag yet - that is Phase 4)',
        units='',
        required=False,
        default=0.0025,
        has_min=True,
        vmin=0.0,
    )

    u_tide = Real(
        'u_tide',
        doc='RMS tidal velocity in the melt u* only, never the drag',
        units='m/s',
        required=False,
        default=0.01,
        has_min=True,
        vmin=0.0,
    )

    ustar_min = Real(
        'ustar_min',
        doc='Friction-velocity floor (Yung et al. 2025 eq. 14)',
        units='m/s',
        required=False,
        default=0.0001,
        has_min=True,
        vmin=0.0,
    )

    ice_conduction = Enum(
        'ice_conduction',
        doc="Ice-side conduction; 'diffusive' is RESERVED and refused (it changes the melt/freeze branch logic)",
        units='',
        required=False,
        default='insulating',
        allowed=('insulating', 'adv_diff', 'diffusive'),
    )

    t_ice = Real(
        't_ice',
        doc="Ice interior temperature; read by ice_conduction='adv_diff' only",
        units='degC',
        required=False,
        default=-25.0,
    )

    s_ice = Real(
        's_ice',
        doc="Ice salinity, in the model convention (SA under ts_convention='cons_abs'); must stay strictly below the far-field salinity",
        units='g/kg',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    far_field_depth = Real(
        'far_field_depth',
        doc='Thickness below the ice base the far-field T/S/u are averaged over (METRES, not layers)',
        units='m',
        required=False,
        default=10.0,
        has_min=True,
        vmin=0.0,
    )

    freshwater = Enum(
        'freshwater',
        doc="Meltwater delivery: 'virtual' (default, fixed column mass) or 'mass' (real Boussinesq volume on the top layer)",
        units='',
        required=False,
        default='virtual',
        allowed=('virtual', 'mass'),
    )

    volume_compensation = Enum(
        'volume_compensation',
        doc="Sea-level compensation for freshwater='mass': 'none' (default) or 'uniform_open_ocean' (remove the melt volume again over uncovered wet cells)",
        units='',
        required=False,
        default='none',
        allowed=('none', 'uniform_open_ocean'),
    )


class OceanEpbl(Group):
    """`[ocean.epbl]` -- RH18 energetics-based planetary boundary layer."""

    _group = 'ocean_epbl'
    _table = 'ocean.epbl'

    enable = Bool(
        'enable',
        doc='Master switch (replaces the KPP overlay; requires use_closure)',
        units='',
        required=False,
        default=False,
    )

    mstar_scheme = Enum(
        'mstar_scheme',
        doc='Surface TKE mstar scheme',
        units='',
        required=False,
        default='om4',
        allowed=('constant', 'om4', 'rh18'),
    )

    mstar = Real('mstar', doc='Constant-scheme mstar', units='', required=False, default=1.2)

    mstar_cap = Real(
        'mstar_cap',
        doc='Cap for OM4/RH18 mstar; off when < 0',
        units='',
        required=False,
        default=-1.0,
    )

    mstar_coef1 = Real(
        'mstar_coef1',
        doc='OM4 stabilizing coefficient',
        units='',
        required=False,
        default=0.3,
    )

    c_ek = Real('c_ek', doc='OM4 Ekman coefficient', units='', required=False, default=0.085)

    mstar_conv_adj = Real(
        'mstar_conv_adj',
        doc='Convective mstar reduction in [0,1]',
        units='',
        required=False,
        default=0.0,
    )

    rh18_cn1 = Real(
        'rh18_cn1',
        doc='RH18 mstar fit coefficient cn1',
        units='',
        required=False,
        default=0.275,
    )

    rh18_cn2 = Real(
        'rh18_cn2',
        doc='RH18 mstar fit coefficient cn2',
        units='',
        required=False,
        default=8.0,
    )

    rh18_cn3 = Real(
        'rh18_cn3',
        doc='RH18 mstar fit coefficient cn3',
        units='',
        required=False,
        default=-5.0,
    )

    rh18_cs1 = Real(
        'rh18_cs1',
        doc='RH18 mstar fit coefficient cs1',
        units='',
        required=False,
        default=0.2,
    )

    rh18_cs2 = Real(
        'rh18_cs2',
        doc='RH18 mstar fit coefficient cs2',
        units='',
        required=False,
        default=0.4,
    )

    nstar = Real(
        'nstar',
        doc='Convective PE -> TKE efficiency',
        units='',
        required=False,
        default=0.2,
    )

    rivermix_depth = Real(
        'rivermix_depth',
        doc='River-mixing depth (m); 0 = off',
        units='',
        required=False,
        default=0.0,
    )

    tke_decay = Real(
        'tke_decay',
        doc='Ekman-depth / TKE-decay-scale ratio',
        units='',
        required=False,
        default=2.5,
    )

    wstar_ustar_coef = Real(
        'wstar_ustar_coef',
        doc='Convective weight in the velocity scale',
        units='',
        required=False,
        default=1.0,
    )

    vel_scale_scheme = Enum(
        'vel_scale_scheme',
        doc='Velocity-scale scheme',
        units='',
        required=False,
        default='cube_root',
        allowed=('cube_root', 'rh18'),
    )

    vstar_scale_fac = Real(
        'vstar_scale_fac',
        doc='Overall vstar multiplier',
        units='',
        required=False,
        default=1.0,
    )

    vstar_surf_fac = Real(
        'vstar_surf_fac',
        doc='RH18 mechanical surface vstar factor',
        units='',
        required=False,
        default=1.2,
    )

    von_karman = Real(
        'von_karman',
        doc='von Karman kappa in Kd = vstar*kappa*mixlen',
        units='',
        required=False,
        default=0.41,
    )

    ekman_scale_coef = Real(
        'ekman_scale_coef',
        doc='Rotational mixing-length rolloff',
        units='',
        required=False,
        default=1.0,
    )

    min_mix_len = Real(
        'min_mix_len',
        doc='Mixing-length floor',
        units='m',
        required=False,
        default=0.0,
    )

    mixlen_exponent = Real(
        'mixlen_exponent',
        doc='Shape-function exponent',
        units='',
        required=False,
        default=2.0,
    )

    translay_scale = Real(
        'translay_scale',
        doc='Transition-layer shape floor (in [0,1) when iterating)',
        units='',
        required=False,
        default=0.1,
    )

    mld_iteration = Bool(
        'mld_iteration',
        doc='Self-consistent MLD root-find',
        units='',
        required=False,
        default=True,
    )

    mld_tol = Real(
        'mld_tol',
        doc='MLD convergence tolerance',
        units='m',
        required=False,
        default=1.0,
    )

    mld_max_its = Int(
        'mld_max_its',
        doc='Max MLD iterations',
        units='',
        required=False,
        default=20,
        has_min=True,
        vmin=1,
    )

    mld_bisection = Bool(
        'mld_bisection',
        doc='Bisection instead of false position',
        units='',
        required=False,
        default=False,
    )

    mld_use_prev_guess = Bool(
        'mld_use_prev_guess',
        doc="Seed from the previous step's MLD",
        units='',
        required=False,
        default=False,
    )

    omega = Real(
        'omega',
        doc='Earth rotation rate',
        units='1/s',
        required=False,
        default=7.2921e-05,
    )

    omega_frac = Real(
        'omega_frac',
        doc='Blend abs(f) with 2*Omega',
        units='',
        required=False,
        default=0.0,
    )

    prandtl = Real(
        'prandtl',
        doc='Kv = prandtl*Kd into the momentum solve',
        units='',
        required=False,
        default=1.0,
    )

    combine = Enum(
        'combine',
        doc='Combine vs interior closure kv/kt: add, max, or max_shear (bg + max(epbl, kappa-shear))',
        units='',
        required=False,
        default='add',
        allowed=('add', 'max', 'max_shear'),
    )

    tke_diags = Bool(
        'tke_diags',
        doc='Compute per-column TKE budget diagnostics',
        units='',
        required=False,
        default=False,
    )

    use_lt = Bool(
        'use_lt',
        doc='Langmuir-turbulence enhancement (LF17 wind-only)',
        units='',
        required=False,
        default=False,
    )

    lt_scheme = Enum(
        'lt_scheme',
        doc='Langmuir enhancement scheme',
        units='',
        required=False,
        default='rescale',
        allowed=('rescale', 'additive'),
    )

    lt_enhance_coef = Real(
        'lt_enhance_coef',
        doc='Langmuir enhancement coefficient',
        units='',
        required=False,
        default=0.447,
    )

    lt_enhance_exp = Real(
        'lt_enhance_exp',
        doc='Langmuir-number exponent',
        units='',
        required=False,
        default=-1.33,
    )

    lt_max_enhance = Real(
        'lt_max_enhance',
        doc='Cap on the multiplicative enhancement',
        units='',
        required=False,
        default=5.0,
    )

    la_frac_hbl = Real(
        'la_frac_hbl',
        doc='Stokes SL-average depth fraction',
        units='',
        required=False,
        default=0.04,
    )

    lt_lac1 = Real(
        'lt_lac1',
        doc='Stability-modified La coefficient 1',
        units='',
        required=False,
        default=-0.87,
    )

    lt_lac2 = Real(
        'lt_lac2',
        doc='Stability-modified La coefficient 2',
        units='',
        required=False,
        default=0.0,
    )

    lt_lac3 = Real(
        'lt_lac3',
        doc='Stability-modified La coefficient 3',
        units='',
        required=False,
        default=0.0,
    )

    lt_lac4 = Real(
        'lt_lac4',
        doc='Stability-modified La coefficient 4',
        units='',
        required=False,
        default=0.95,
    )

    lt_lac5 = Real(
        'lt_lac5',
        doc='Stability-modified La coefficient 5',
        units='',
        required=False,
        default=0.95,
    )


class OceanWavespeed(Group):
    """`[ocean.wavespeed]` -- First-baroclinic wave speed + Rossby deformation radius (diagnostic)."""

    _group = 'ocean_wavespeed'
    _table = 'ocean.wavespeed'

    enable = Bool(
        'enable',
        doc='Master switch (diagnostic; default off)',
        units='',
        required=False,
        default=False,
    )

    mono_n2 = Real(
        'mono_n2',
        doc='N2-monotonising depth; NOT IMPLEMENTED (refused together with use_ebt); < 0 = off',
        units='',
        required=False,
        default=-1.0,
    )

    use_ebt = Bool(
        'use_ebt',
        doc='Also compute the equivalent-barotropic speed cg1_ebt + structure ebt_struct (consumed by GM with [ocean.gm] use_ebt_struct)',
        units='',
        required=False,
        default=False,
    )

    n_wavespeed = Int(
        'n_wavespeed',
        doc='Recompute cadence (every N steps)',
        units='',
        required=False,
        default=1,
        has_min=True,
        vmin=1,
    )


class OceanFoxkemper(Group):
    """`[ocean.foxkemper]` -- Fox-Kemper mixed-layer-eddy restratification (B5)."""

    _group = 'ocean_foxkemper'
    _table = 'ocean.foxkemper'

    enable = Bool(
        'enable',
        doc='Master switch (off => bit-identity)',
        units='',
        required=False,
        default=False,
    )

    ce = Real(
        'ce',
        doc='FK08 coefficient Ce (0.06-0.08)',
        units='',
        required=False,
        default=0.0625,
    )

    f_floor = Real(
        'f_floor',
        doc='abs(f) regularisation floor',
        units='1/s',
        required=False,
        default=1e-05,
    )

    mld_decay_time = Real(
        'mld_decay_time',
        doc='Running-mean MLD filter time-scale (0 = off, instantaneous MLD)',
        units='s',
        required=False,
        default=0.0,
    )

    tail_dh = Real(
        'tail_dh',
        doc='mu cubic-tail extension (0 = exact mu)',
        units='',
        required=False,
        default=0.0,
    )

    use_mom_mixrate = Bool(
        'use_mom_mixrate',
        doc='FK11 momentum-mixrate timescale (PRODUCTION-RECOMMENDED) vs bare Ce/abs(f)',
        units='',
        required=False,
        default=False,
    )

    resolution_taper = Bool(
        'resolution_taper',
        doc='B2 res_fn hook (hard error if on without B2)',
        units='',
        required=False,
        default=False,
    )

    use_bodner = Bool(
        'use_bodner',
        doc='Bodner 2023 frontogenesis-arrest MLE (overrides ce/mixrate)',
        units='',
        required=False,
        default=False,
    )

    cr = Real(
        'cr',
        doc='Bodner 2023 efficiency coefficient Cr (0 = off)',
        units='',
        required=False,
        default=0.0,
    )

    bodner_mstar = Real(
        'bodner_mstar',
        doc="Bodner mechanical (u*) weight in w'u'",
        units='',
        required=False,
        default=0.5,
    )

    bodner_nstar = Real(
        'bodner_nstar',
        doc="Bodner convective (w*) weight in w'u'",
        units='',
        required=False,
        default=0.066,
    )

    min_wstar2 = Real(
        'min_wstar2',
        doc="Floor on w'u' (1/0 armour)",
        units='m^2/s^2',
        required=False,
        default=1e-24,
    )


class OceanGrid(Group):
    """`[ocean.grid]` -- Horizontal-grid generator + geometry (ocean curvilinear stream)."""

    _group = 'ocean_grid'
    _table = 'ocean.grid'

    grid_config = Enum(
        'grid_config',
        doc='Horizontal grid generator',
        units='',
        required=False,
        default='cartesian',
        allowed=('cartesian', 'spherical', 'supergrid', 'tripolar'),
    )

    lon_west = Real(
        'lon_west',
        doc='West edge of the domain (spherical)',
        units='degrees_east',
        required=False,
        default=0.0,
    )

    lat_south = Real(
        'lat_south',
        doc='South edge of the domain (spherical)',
        units='degrees_north',
        required=False,
        default=0.0,
        has_min=True,
        vmin=-90.0,
        has_max=True,
        vmax=90.0,
    )

    rad_earth = Real(
        'rad_earth',
        doc='Earth radius for the spherical metric',
        units='m',
        required=False,
        default=6378000.0,
        has_min=True,
        vmin=0.0,
    )

    supergrid_file = Str(
        'supergrid_file',
        doc='Path to the MOM6 supergrid NetCDF (supergrid grid_config)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    coriolis_scheme = Enum(
        'coriolis_scheme',
        doc='Coriolis source for the metrics f-fill',
        units='',
        required=False,
        default='beta_plane',
        allowed=('beta_plane', 'planetary'),
    )

    omega = Real(
        'omega',
        doc='Planetary rotation rate (planetary scheme)',
        units='rad/s',
        required=False,
        default=7.2921e-05,
    )

    phi_join = Real(
        'phi_join',
        doc='Join latitude for the tripolar bipolar cap',
        units='degrees_north',
        required=False,
        default=65.0,
        has_min=True,
        vmin=-90.0,
        has_max=True,
        vmax=90.0,
    )

    lon_pole = Real(
        'lon_pole',
        doc='Longitude of the first tripolar cap pole (partner +180)',
        units='degrees_east',
        required=False,
        default=100.0,
    )

    axis_units = Enum(
        'axis_units',
        doc='Units of the Cartesian domain extent (MOM6 AXIS_UNITS)',
        units='',
        required=False,
        default='meters',
        allowed=('meters', 'degrees', 'km'),
    )

    len_lon = Real(
        'len_lon',
        doc='Total x-extent of the Cartesian domain in axis_units (MOM6 LENLON; derives dx when > 0)',
        units='',
        required=False,
        default=0.0,
    )

    len_lat = Real(
        'len_lat',
        doc='Total y-extent of the Cartesian domain in axis_units (MOM6 LENLAT; derives dy when > 0)',
        units='',
        required=False,
        default=0.0,
    )


class OceanCoriolis(Group):
    """`[ocean.coriolis]` -- Coriolis-advection scheme selector."""

    _group = 'ocean_coriolis'
    _table = 'ocean.coriolis'

    form = Enum(
        'form',
        doc='Coriolis-advection variant',
        units='',
        required=False,
        default='sadourny',
        allowed=('sadourny', 'sadourny_hk', 'sadourny_energy'),
    )

    pv_adv_scheme = Enum(
        'pv_adv_scheme',
        doc='PV face interpolation (Sadourny path): centered (default) or weno3/weno5/weno7 (WENO-Z); weno5/weno7 need nghost>=4/5',
        units='',
        required=False,
        default='centered',
        allowed=('centered', 'weno3', 'weno5', 'weno7'),
    )

    use_state_fluxes = Bool(
        'use_state_fluxes',
        doc="mom6-corrector CorAdv consumes continuity's renormalised mass fluxes (MOM6 mass-consistent uh/vh)",
        units='',
        required=False,
        default=False,
    )

    bound_coriolis = Bool(
        'bound_coriolis',
        doc='clamp the Coriolis accel to the (f+zeta)*v velocity-form range (MOM6 BOUND_CORIOLIS; sadourny_energy, or sadourny with centred pv_adv_scheme)',
        units='',
        required=False,
        default=False,
    )

    corner_h = Enum(
        'corner_h',
        doc='PV corner-thickness construction (energy scheme)',
        units='',
        required=False,
        default='cell_mean',
        allowed=('cell_mean', 'mom6_area'),
    )


class OceanThermo(Group):
    """`[ocean.thermo]` -- Thermodynamics master switch + scalar surface fluxes."""

    _group = 'ocean_thermo'
    _table = 'ocean.thermo'

    sw_source = Enum(
        'sw_source',
        doc='Shortwave irradiance source: net_heat (legacy) or q_sw',
        units='',
        required=False,
        default='net_heat',
        allowed=('net_heat', 'q_sw'),
    )

    kpp_sw_method = Enum(
        'kpp_sw_method',
        doc='KPP shortwave-in-BL method: all_sw, mxl_sw, or lv1_sw',
        units='',
        required=False,
        default='mxl_sw',
        allowed=('all_sw', 'mxl_sw', 'lv1_sw'),
    )

    epbl_sw_ctke = Bool(
        'epbl_sw_ctke',
        doc='Charge the EPBL TKE ledger for penetrating shortwave',
        units='',
        required=False,
        default=True,
    )

    enable_thermodynamics = Bool(
        'enable_thermodynamics',
        doc='Run EOS + tracer advection + vertical mixing',
        units='',
        required=False,
        default=True,
    )

    q_heat = Real(
        'q_heat',
        doc='Net surface heat flux (positive down)',
        units='W/m^2',
        required=False,
        default=0.0,
    )

    q_salt = Real(
        'q_salt',
        doc='Net surface salt flux (positive salinifies)',
        units='g/m^2/s',
        required=False,
        default=0.0,
    )

    sw_pen_frac = Real(
        'sw_pen_frac',
        doc='Penetrating fraction of q_heat (0 = off, all at surface)',
        units='',
        required=False,
        default=0.0,
    )

    sw_band_ratio = Real(
        'sw_band_ratio',
        doc='Two-band shortwave band-1 weight R (Jerlov type I)',
        units='',
        required=False,
        default=0.58,
    )

    sw_zeta1 = Real(
        'sw_zeta1',
        doc='Shortwave band-1 e-folding depth',
        units='m',
        required=False,
        default=0.35,
    )

    sw_zeta2 = Real(
        'sw_zeta2',
        doc='Shortwave band-2 e-folding depth',
        units='m',
        required=False,
        default=23.0,
    )

    sw_bed_absorb_minthick = Real(
        'sw_bed_absorb_minthick',
        doc='Minimum thickness over which shortwave reaching the bed is absorbed (MOM6 PEN_SW_ABSORB_MINTHICK; 0 = all in the deepest live layer)',
        units='m',
        required=False,
        default=1.0,
    )

    sw_scheme = Enum(
        'sw_scheme',
        doc='Penetrating-SW scheme: default (two-band), or manizza05 (chlorophyll-dependent N-band, Manizza et al. 2005)',
        units='',
        required=False,
        default='default',
        allowed=('default', 'manizza05'),
    )

    sw_nbands = Int(
        'sw_nbands',
        doc='manizza05: number of bands (3..6); NIR split evenly over bands 3..n',
        units='',
        required=False,
        default=3,
        has_min=True,
        vmin=3,
        has_max=True,
        vmax=6,
    )

    sw_blue_frac = Real(
        'sw_blue_frac',
        doc='manizza05: blue share of the visible (0.42 of total) shortwave',
        units='',
        required=False,
        default=0.5,
        has_min=True,
        vmin=0.0,
        has_max=True,
        vmax=1.0,
    )

    sw_chl_file = Str(
        'sw_chl_file',
        doc='manizza05: NetCDF chlorophyll climatology (mg/m^3), monthly cyclic',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    sw_chl_var = Str(
        'sw_chl_var',
        doc='manizza05: variable name of the chlorophyll field',
        units='',
        required=False,
        default='CHL',
        max_len=64,
    )

    sw_opacity_coef = RealArray(
        'sw_opacity_coef',
        doc='manizza05: (a_n, b_n) pairs, kappa_n = a_n + b_n*chl**p_n',
        units='1/m',
        required=False,
        default=(0.0232, 0.074, 0.225, 0.037, 2.86, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=12,
    )

    sw_chl_power = RealArray(
        'sw_chl_power',
        doc='manizza05: chlorophyll exponents p_n',
        units='',
        required=False,
        default=(0.674, 0.629, 0.0, 0.0, 0.0, 0.0),
        size=6,
    )

    sw_opacity_land = Real(
        'sw_opacity_land',
        doc='manizza05: opacity of land columns',
        units='1/m',
        required=False,
        default=10.0,
        has_min=True,
        vmin=0.0,
    )


class OceanForcing(Group):
    """`[ocean.forcing]` -- Surface-flux component-set gate (PR-12): allocate the q_sw/evap/heat_content_*/... set and derive Q_heat/Q_salt from it every thermo step."""

    _group = 'ocean_forcing'
    _table = 'ocean.forcing'

    enable_components = Bool(
        'enable_components',
        doc='Allocate the surface-flux component set and run the assembler (default off => byte-identical)',
        units='',
        required=False,
        default=False,
    )

    freshwater = Enum(
        'freshwater',
        doc="Surface fresh-water mass fluxes (lprec/fprec/evap/lrunoff/frunoff): 'none' (default, enthalpy only), 'virtual' (virtual salt flux -S_surf*F, fixed column mass; needs enable_components) or 'mass' (real volume with the evaporation pass-down; open-ocean fluxes, needs enable_components)",
        units='',
        required=False,
        default='none',
        allowed=('none', 'virtual', 'mass'),
    )

    fw_evap_cfl_limit = Real(
        'fw_evap_cfl_limit',
        doc="freshwater='mass': largest fraction of a live layer one evaporative withdrawal may take, range (0,1) (OM3/MOM6 EVAP_CFL_LIMIT); the unmet remainder is passed down the column",
        units='',
        required=False,
        default=0.8,
    )

    runoff_under_shelf = Enum(
        'runoff_under_shelf',
        doc="Runoff (lrunoff/frunoff) on a cell covered by an ice shelf: the water enters under the shelf in full, 'conserve' (default) with the cooling from melting frunoff, 'mom6' without it (as MOM6); no effect without [ocean.cavity_dyn]",
        units='',
        required=False,
        default='conserve',
        allowed=('conserve', 'mom6'),
    )


class OceanIce(Group):
    """`[ocean.ice]` -- Sea-ice model (SIS2 port) master switch + category/layer counts."""

    _group = 'ocean_ice'
    _table = 'ocean.ice'

    enable = Bool(
        'enable',
        doc='Master switch for the sea-ice slot (default off => byte-identical)',
        units='',
        required=False,
        default=False,
    )

    ncat = Int(
        'ncat',
        doc='Number of ice thickness categories (cat 0 = open water)',
        units='',
        required=False,
        default=5,
        has_min=True,
        vmin=1,
    )

    hlim = RealArray(
        'hlim',
        doc='ITD category lower thickness edges; unset => SIS2 default table',
        units='m',
        required=False,
        default=(-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0),
        size=16,
    )

    nk_ice = Int(
        'nk_ice',
        doc='Vertical ice layers per category (2 = Winton two-layer)',
        units='',
        required=False,
        default=2,
        has_min=True,
        vmin=1,
    )

    air_temp = Real(
        'air_temp',
        doc='Prescribed slab-atmosphere air temperature for the v1 restoring filler',
        units='degC',
        required=False,
        default=0.0,
    )

    restore_lambda = Real(
        'restore_lambda',
        doc='Surface-flux restoring coefficient dSF/dT (0 = passive column)',
        units='W/m^2/K',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    sw_down = Real(
        'sw_down',
        doc='Downwelling shortwave into the ice top for the v1 filler',
        units='W/m^2',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    snowfall = Real(
        'snowfall',
        doc='Uniform frozen-precipitation rate onto the ice top for the v1 filler',
        units='kg/m^2/s',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    snow_ice = Bool(
        'snow_ice',
        doc='Enable Archimedes snow-ice flooding conversion (SIS2 SN2IC; default off => byte-identical)',
        units='',
        required=False,
        default=False,
    )

    frazil_column = Bool(
        'frazil_column',
        doc='Full-column frazil sweep with rising carry instead of the surface-only clamp (OM3 FRAZIL; default off => byte-identical)',
        units='',
        required=False,
        default=False,
    )

    pressure_dependent_frazil = Bool(
        'pressure_dependent_frazil',
        doc='Freezing point at layer-centre hydrostatic pressure (OM3 PRESSURE_DEPENDENT_FRAZIL; needs frazil_column)',
        units='',
        required=False,
        default=False,
    )

    reclaim_frazil = Bool(
        'reclaim_frazil',
        doc='Spend the standing frazil bank on a warm surface layer (OM3 RECLAIM_FRAZIL; default true, used only with frazil_column)',
        units='',
        required=False,
        default=True,
    )

    ledger = Bool(
        'ledger',
        doc="scheme='cice': run the named-term ice conservation ledger every step and print its residual line at the console cadence (default off => bit-identical)",
        units='',
        required=False,
        default=False,
    )

    hfreeze = Real(
        'hfreeze',
        doc='Depth cap of the melt-potential (frzmlt) integral, capped by the boundary-layer depth where KPP/EPBL provide one; -1 = off (OM3 HFREEZE = 10)',
        units='m',
        required=False,
        default=-1.0,
    )

    bound_salinity = Bool(
        'bound_salinity',
        doc='Floor top-layer salinity at min_salinity after the ice salt exchange (OM3 BOUND_SALINITY; non-conservative; default off)',
        units='',
        required=False,
        default=False,
    )

    min_salinity = Real(
        'min_salinity',
        doc='Salinity floor for bound_salinity (OM3 MIN_SALINITY)',
        units='g/kg',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    transport = Bool(
        'transport',
        doc='Enable horizontal category ice/snow transport (default off => byte-identical)',
        units='',
        required=False,
        default=False,
    )

    adv_substeps = Int(
        'adv_substeps',
        doc='Advective sub-iterations per transport call (SIS2 NSTEPS_ADV)',
        units='',
        required=False,
        default=1,
        has_min=True,
        vmin=1,
    )

    roll_factor = Real(
        'roll_factor',
        doc='Thin-ice rolling floor factor (SIS2 SEA_ICE_ROLL_FACTOR); 0 disables rolling',
        units='',
        required=False,
        default=1.0,
        has_min=True,
        vmin=0.0,
    )

    dynamics = Bool(
        'dynamics',
        doc='Enable C-grid EVP ice dynamics (default off => byte-identical)',
        units='',
        required=False,
        default=False,
    )

    a_face_stress = Bool(
        'a_face_stress',
        doc='Weight EVP wind stress + ice-ocean drag by face ice concentration (closes the ice-ocean momentum exchange at fixed concentration; default off => byte-identical)',
        units='',
        required=False,
        default=False,
    )

    p0 = Real(
        'p0',
        doc='Ice-strength pressure constant (SIS2 ICE_STRENGTH_PSTAR); read by dyn_scheme=sis2_c only (dyn_scheme=cice_c reads Pstar of [ocean.ice_ridge])',
        units='Pa',
        required=False,
        default=27500.0,
        has_min=True,
        vmin=0.0,
    )

    c0 = Real(
        'c0',
        doc='Ice-strength exponent constant (SIS2 ICE_STRENGTH_CSTAR); read by dyn_scheme=sis2_c only (dyn_scheme=cice_c reads Cstar of [ocean.ice_ridge])',
        units='',
        required=False,
        default=20.0,
        has_min=True,
        vmin=0.0,
    )

    ec = Real(
        'ec',
        doc='Yield-curve axis ratio (SIS2 ICE_YIELD_ELLIPTICITY); 0 = cavitating fluid',
        units='',
        required=False,
        default=2.0,
        has_min=True,
        vmin=0.0,
    )

    cdw = Real(
        'cdw',
        doc='Ice-ocean drag coefficient (SIS2 ICE_CDRAG_WATER)',
        units='',
        required=False,
        default=0.00324,
        has_min=True,
        vmin=0.0,
    )

    rho_ocean = Real(
        'rho_ocean',
        doc='Ice-drag reference density (SIS2 RHO_OCEAN)',
        units='kg/m^3',
        required=False,
        default=1030.0,
        has_min=True,
        vmin=0.0,
    )

    evp_sub_steps = Int(
        'evp_sub_steps',
        doc='EVP subcycles per slow step (SIS2 NSTEPS_DYN)',
        units='',
        required=False,
        default=432,
        has_min=True,
        vmin=1,
    )

    del_sh_min_scale = Real(
        'del_sh_min_scale',
        doc='Viscosity-floor scale (SIS2 ICE_DEL_SH_MIN_SCALE)',
        units='',
        required=False,
        default=2.0,
        has_min=True,
        vmin=0.0,
    )

    tdamp = Real(
        'tdamp',
        doc='Elastic damping timescale rule (SIS2 ICE_TDAMP_ELASTIC): >0 seconds, ==0 auto (0.2*dt_slow), <0 fraction of dt_slow',
        units='',
        required=False,
        default=-0.2,
    )

    cfl_trunc = Real(
        'cfl_trunc',
        doc='Transport-CFL ceiling on the final ice velocity (SIS2 CFL_TRUNCATE, default 0.5 there); 0 disables',
        units='',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    cfl_trunc_dyn_its = Bool(
        'cfl_trunc_dyn_its',
        doc='Also clip the ice velocity every EVP subcycle (SIS2 CFL_TRUNC_DYN_ITS)',
        units='',
        required=False,
        default=False,
    )

    project_ci = Bool(
        'project_ci',
        doc='Project ice concentration forward within the EVP subcycle loop and recompute the ice strength (SIS2 PROJECT_ICE_CONCENTRATION)',
        units='',
        required=False,
        default=False,
    )

    scheme = Enum(
        'scheme',
        doc="Ice model: 'sis2' (default) or 'cice' (CICE6/Icepack port; see docs/CAPABILITIES_AND_LIMITATIONS.md)",
        units='',
        required=False,
        default='sis2',
        allowed=('sis2', 'cice'),
    )

    nilyr = Int(
        'nilyr',
        doc="scheme='cice': ice layers per category (upstream 7; OM3 4)",
        units='',
        required=False,
        default=7,
        has_min=True,
        vmin=1,
    )

    nslyr = Int(
        'nslyr',
        doc="scheme='cice': snow layers per category (only 1 supported)",
        units='',
        required=False,
        default=1,
        has_min=True,
        vmin=1,
    )

    kcatbound = Int(
        'kcatbound',
        doc="scheme='cice': category-bound formula 0..3 (upstream 1; OM3 0)",
        units='',
        required=False,
        default=1,
    )

    constants_set = Enum(
        'constants_set',
        doc="scheme='cice': physical-constants table: 'icepack' (upstream) or 'cesm' (CESM-coupled override set)",
        units='',
        required=False,
        default='icepack',
        allowed=('icepack', 'cesm'),
    )

    dt_ice = Real(
        'dt_ice',
        doc="scheme='cice': ice time step; <= 0 is the outer ocean step, a positive value must equal [time] dt_fixed (refused otherwise)",
        units='s',
        required=False,
        default=-1.0,
    )


class OceanIceThermo(Group):
    """`[ocean.ice_thermo]` -- CICE-port ice thermodynamics and thickness-distribution knobs (scheme='cice'; upstream CICE defaults)."""

    _group = 'ocean_ice_thermo'
    _table = 'ocean.ice_thermo'

    ktherm = Int(
        'ktherm',
        doc='Thermodynamics: 1 = Bitz-Lipscomb 1999 (2 = mushy is refused)',
        units='',
        required=False,
        default=1,
    )

    conduct = Enum(
        'conduct',
        doc='Ice conductivity: bubbly (Pringle 2007) or MU71',
        units='',
        required=False,
        default='bubbly',
        allowed=('bubbly', 'MU71'),
    )

    tfrz_option = Enum(
        'tfrz_option',
        doc="Ice-side sea freezing point (default linear_salt is OM3's value, NOT upstream's mushy; mushy is refused)",
        units='',
        required=False,
        default='linear_salt',
        allowed=('linear_salt', 'constant', 'minus1p8', 'mushy'),
    )

    ice_ref_salinity = Real(
        'ice_ref_salinity',
        doc='Salt-flux reference salinity (OM3 5.0)',
        units='ppt',
        required=False,
        default=4.0,
        has_min=True,
        vmin=0.0,
    )

    saltflux_option = Enum(
        'saltflux_option',
        doc='Salt flux: constant (prognostic is refused)',
        units='',
        required=False,
        default='constant',
        allowed=('constant', 'prognostic'),
    )

    congel_freeze = Enum(
        'congel_freeze',
        doc='Congelation freezing: two-step (one-step is mushy-only and refused)',
        units='',
        required=False,
        default='two-step',
        allowed=('two-step', 'one-step'),
    )

    cpl_frazil = Enum(
        'cpl_frazil',
        doc='Frazil coupling (only fresh_ice_correction is supported)',
        units='',
        required=False,
        default='fresh_ice_correction',
        allowed=('fresh_ice_correction', 'internal', 'external'),
    )

    update_ocn_f = Bool(
        'update_ocn_f',
        doc='Frazil fresh water/salt fluxes to the ocean (OM3 true)',
        units='',
        required=False,
        default=False,
    )

    hfrazilmin = Real(
        'hfrazilmin',
        doc='Minimum new-frazil thickness',
        units='m',
        required=False,
        default=0.05,
        has_min=True,
        vmin=0.0,
    )

    hi_min = Real(
        'hi_min',
        doc='Minimum ice thickness for thermodynamics',
        units='m',
        required=False,
        default=0.01,
        has_min=True,
        vmin=0.0,
    )

    ustar_min = Real(
        'ustar_min',
        doc='Friction-velocity floor (OM3 5e-4)',
        units='m/s',
        required=False,
        default=0.005,
        has_min=True,
        vmin=0.0,
    )

    fbot_xfer_type = Enum(
        'fbot_xfer_type',
        doc='Basal heat-transfer coefficient: constant (Cdn_ocn is refused)',
        units='',
        required=False,
        default='constant',
        allowed=('constant', 'Cdn_ocn'),
    )

    floediam = Real(
        'floediam',
        doc='Floe diameter for lateral melt (Steele 1992); must be > 0',
        units='m',
        required=False,
        default=300.0,
        has_min=True,
        vmin=0.0,
    )

    floeshape = Real(
        'floeshape',
        doc='Floe shape factor for lateral melt (Steele 1992); must be > 0',
        units='',
        required=False,
        default=0.66,
    )

    ksno = Real(
        'ksno',
        doc='Snow thermal conductivity',
        units='W/m/K',
        required=False,
        default=0.3,
        has_min=True,
        vmin=0.0,
    )

    emissivity = Real(
        'emissivity',
        doc='Surface emissivity (OM3 0.95)',
        units='',
        required=False,
        default=0.985,
        has_min=True,
        vmin=0.0,
        has_max=True,
        vmax=1.0,
    )

    kitd = Int(
        'kitd',
        doc='ITD conversion: 1 = linear remap (0 = delta function is refused)',
        units='',
        required=False,
        default=1,
    )

    calc_Tsfc = Bool(
        'calc_Tsfc',
        doc='Solve for the surface temperature (false is refused)',
        units='',
        required=False,
        default=True,
    )

    semi_implicit_Tsfc = Bool(
        'semi_implicit_Tsfc',
        doc='Semi-implicit surface temperature coupling (true is refused)',
        units='',
        required=False,
        default=False,
    )


class OceanIceSw(Group):
    """`[ocean.ice_sw]` -- CICE-port ice shortwave knobs of the CCSM3 scheme (Briegleb et al. 2004; scheme='cice'; upstream CICE defaults)."""

    _group = 'ocean_ice_sw'
    _table = 'ocean.ice_sw'

    shortwave = Enum(
        'shortwave',
        doc='Shortwave scheme: ccsm3 (Briegleb et al. 2004); the delta-Eddington options are refused (not ported)',
        units='',
        required=False,
        default='ccsm3',
        allowed=('ccsm3', 'dEdd', 'dEdd_snicar_ad'),
    )

    albedo_type = Enum(
        'albedo_type',
        doc='Albedo parameterisation: ccsm3 (Briegleb et al. 2004); constant is refused (not ported)',
        units='',
        required=False,
        default='ccsm3',
        allowed=('ccsm3', 'constant'),
    )

    albicev = Real(
        'albicev',
        doc='Visible albedo of cold thick bare ice, in [0, 1] (OM3 0.86)',
        units='',
        required=False,
        default=0.78,
    )

    albicei = Real(
        'albicei',
        doc='Near-infrared albedo of cold thick bare ice, in [0, 1] (OM3 0.44)',
        units='',
        required=False,
        default=0.36,
    )

    albsnowv = Real(
        'albsnowv',
        doc='Visible albedo of cold snow, in [0, 1]',
        units='',
        required=False,
        default=0.98,
    )

    albsnowi = Real(
        'albsnowi',
        doc='Near-infrared albedo of cold snow, in [0, 1]',
        units='',
        required=False,
        default=0.7,
    )

    ahmax = Real(
        'ahmax',
        doc='Thickness above which the ice albedo is constant (OM3 0.1); must be > 0',
        units='m',
        required=False,
        default=0.3,
    )

    snowpatch = Real(
        'snowpatch',
        doc='Snow-cover patchiness length; negative follows constants_set (0.02 icepack, 0.005 cesm)',
        units='m',
        required=False,
        default=-1.0,
    )

    sw_redist = Bool(
        'sw_redist',
        doc='Move shortwave absorbed in a near-melting layer to the surface (OM3 true)',
        units='',
        required=False,
        default=False,
    )

    sw_frac = Real(
        'sw_frac',
        doc='Fraction of the internal shortwave sw_redist moves to the surface; must be in (0, 1]',
        units='',
        required=False,
        default=0.9,
    )

    sw_dtemp = Real(
        'sw_dtemp',
        doc='sw_redist temperature offset from melting; must be >= 0',
        units='K',
        required=False,
        default=0.02,
    )

    sw_vis_frac = Real(
        'sw_vis_frac',
        doc='Visible fraction of the broadband downwelling shortwave in a forced run (near-IR is the complement); must be in [0, 1]',
        units='',
        required=False,
        default=0.52,
    )


class OceanIceRidge(Group):
    """`[ocean.ice_ridge]` -- CICE-port ridging and ice-strength knobs (scheme='cice'; upstream CICE defaults, which OM3 also uses)."""

    _group = 'ocean_ice_ridge'
    _table = 'ocean.ice_ridge'

    kstrength = Int(
        'kstrength',
        doc='Ice strength: 1 = Rothrock (1975), 0 = Hibler (1979); other values are refused',
        units='',
        required=False,
        default=1,
    )

    krdg_partic = Int(
        'krdg_partic',
        doc='Ridge participation: 1 = Lipscomb et al. (2007), 0 = Thorndike et al. (1975); other values are refused',
        units='',
        required=False,
        default=1,
    )

    krdg_redist = Int(
        'krdg_redist',
        doc='Ridge redistribution: 1 = exponential (Lipscomb et al. 2007), 0 = Hibler (1980); other values are refused',
        units='',
        required=False,
        default=1,
    )

    mu_rdg = Real(
        'mu_rdg',
        doc='E-folding scale of ridged ice for krdg_redist=1 (Lipscomb et al. 2007); must be > 0',
        units='m^0.5',
        required=False,
        default=3.0,
    )

    Cf = Real(
        'Cf',
        doc='Ratio of ridging work to potential-energy change (Flato and Hibler 1995); must be > 0',
        units='',
        required=False,
        default=17.0,
    )

    Pstar = Real(
        'Pstar',
        doc='Hibler (1979) strength constant, kstrength=0; must be > 0.  Read by [ocean.ice_dyn] dyn_scheme=cice_c (the sis2_c core reads p0 of [ocean.ice])',
        units='N/m',
        required=False,
        default=27500.0,
    )

    Cstar = Real(
        'Cstar',
        doc='Hibler (1979) concentration constant, kstrength=0; must be > 0.  Read by [ocean.ice_dyn] dyn_scheme=cice_c (the sis2_c core reads c0 of [ocean.ice])',
        units='',
        required=False,
        default=20.0,
    )


class OceanIceAtm(Group):
    """`[ocean.ice_atm]` -- CICE-port atmosphere-ice boundary-layer knobs (scheme='cice'; upstream CICE defaults)."""

    _group = 'ocean_ice_atm'
    _table = 'ocean.ice_atm'

    highfreq = Bool(
        'highfreq',
        doc='Relative-wind (ice-velocity) stress with a 0.5 m/s floor (OM3 true)',
        units='',
        required=False,
        default=False,
    )

    natmiter = Int(
        'natmiter',
        doc='Monin-Obukhov iterations (Jordan et al. 1999); must be >= 0',
        units='',
        required=False,
        default=5,
    )

    atmiter_conv = Real(
        'atmiter_conv',
        doc='Relative change in ustar that stops the iteration; must be >= 0',
        units='',
        required=False,
        default=0.0,
    )

    iceruf = Real(
        'iceruf',
        doc='Ice surface roughness for the neutral drag; must be > 0 and below zref = 10 m (checked at configure); the forcing reference heights must also exceed it (checked at run time by the forcing input PR, not at configure)',
        units='m',
        required=False,
        default=0.0005,
    )

    atmbndy = Enum(
        'atmbndy',
        doc='Boundary-layer form: similarity (constant and mixed are refused)',
        units='',
        required=False,
        default='similarity',
        allowed=('similarity', 'constant', 'mixed'),
    )

    formdrag = Bool(
        'formdrag',
        doc='Form drag (true is refused)',
        units='',
        required=False,
        default=False,
    )

    calc_strair = Bool(
        'calc_strair',
        doc='Compute the wind stress in the ice model (false is refused)',
        units='',
        required=False,
        default=True,
    )

    uni_tas = Real(
        'uni_tas',
        doc='Uniform-atmosphere air temperature, used when [ocean.atm_forcing] enable is off',
        units='K',
        required=False,
        default=263.15,
        has_min=True,
        vmin=1.0,
    )

    uni_uas = Real(
        'uni_uas',
        doc='Uniform-atmosphere eastward wind (earth-relative)',
        units='m/s',
        required=False,
        default=0.0,
    )

    uni_vas = Real(
        'uni_vas',
        doc='Uniform-atmosphere northward wind',
        units='m/s',
        required=False,
        default=0.0,
    )

    uni_psl = Real(
        'uni_psl',
        doc='Uniform-atmosphere sea-level pressure; must be > 0',
        units='Pa',
        required=False,
        default=101325.0,
        has_min=True,
        vmin=1.0,
    )

    uni_huss = Real(
        'uni_huss',
        doc='Uniform-atmosphere specific humidity',
        units='kg/kg',
        required=False,
        default=0.001,
        has_min=True,
        vmin=0.0,
    )

    uni_rlds = Real(
        'uni_rlds',
        doc='Uniform-atmosphere downward longwave',
        units='W/m2',
        required=False,
        default=200.0,
        has_min=True,
        vmin=0.0,
    )


class OceanIceDyn(Group):
    """`[ocean.ice_dyn]` -- CICE-port ice dynamics and transport knobs (upstream CICE code defaults; the EVP keys act under dyn_scheme='cice_c' (the C-grid EVP core on the SIS2-derived ice state); illegal EVP values are collected by the configure-time check, not rejected by the parser)."""

    _group = 'ocean_ice_dyn'
    _table = 'ocean.ice_dyn'

    dyn_scheme = Enum(
        'dyn_scheme',
        doc='Ice dynamics core: sis2_c = the SIS2 C-grid EVP (default, unchanged), cice_c = the CICE6 C-grid EVP (Lemieux et al. 2024) coupled to the ocean through the sea-surface tilt and the ocean surface current; needs [ocean.ice] enable and dynamics, nghost >= 3; runs on any rank count, a tripolar north fold included (px > 1 too)',
        units='',
        required=False,
        default='sis2_c',
        allowed=('sis2_c', 'cice_c'),
    )

    ndte = Int(
        'ndte',
        doc='Elastic subcycles per dynamics step; must be >= 1',
        units='',
        required=False,
        default=120,
    )

    elasticDamp = Real(
        'elasticDamp',
        doc='Damping parameter E of the classic EVP (Hunke 2001, arlx = 2 E ndte); must be > 0',
        units='',
        required=False,
        default=0.36,
    )

    revised_evp = Bool(
        'revised_evp',
        doc='Revised EVP (Bouillon et al. 2013): arlx and brlx apply',
        units='',
        required=False,
        default=False,
    )

    arlx = Real(
        'arlx',
        doc='Revised EVP stress relaxation parameter alpha; must be > 0 when revised_evp',
        units='',
        required=False,
        default=300.0,
    )

    brlx = Real(
        'brlx',
        doc='Revised EVP momentum relaxation parameter beta; must be > 0 when revised_evp',
        units='',
        required=False,
        default=300.0,
    )

    e_yieldcurve = Real(
        'e_yieldcurve',
        doc='Aspect ratio of the elliptical yield curve; must be > 0',
        units='',
        required=False,
        default=2.0,
    )

    e_plasticpot = Real(
        'e_plasticpot',
        doc='Aspect ratio of the elliptical plastic potential; must be > 0',
        units='',
        required=False,
        default=2.0,
    )

    Ktens = Real(
        'Ktens',
        doc='Tensile strength fraction, T = Ktens P (Konig Beatty and Holland 2010); must be in [0, 1)',
        units='',
        required=False,
        default=0.0,
    )

    deltaminEVP = Real(
        'deltaminEVP',
        doc='Minimum Delta of the viscosities (Hunke 2001); must be > 0',
        units='1/s',
        required=False,
        default=1e-11,
    )

    capping_method = Str(
        'capping_method',
        doc='Viscosity capping: max (Hibler 1979) or sum (Kreyscher et al. 2000); other values are refused',
        units='',
        required=False,
        default='max',
        max_len=8,
    )

    dyn_area_min = Real(
        'dyn_area_min',
        doc='Minimum concentration for the dynamics; must be >= 0',
        units='',
        required=False,
        default=1e-11,
    )

    dyn_mass_min = Real(
        'dyn_mass_min',
        doc='Minimum mass for the dynamics; must be >= 0',
        units='kg/m^2',
        required=False,
        default=1e-10,
    )

    rheo_area_min = Real(
        'rheo_area_min',
        doc='Concentration below which the internal stress is dropped (free_drift_approx); must be >= 0',
        units='',
        required=False,
        default=0.001,
    )

    free_drift_approx = Bool(
        'free_drift_approx',
        doc='Drop the internal stress below rheo_area_min',
        units='',
        required=False,
        default=True,
    )

    visc_method = Str(
        'visc_method',
        doc='Corner shear viscosity: avg_zeta (mean of the T viscosities) or avg_strength (rebuilt from the mean strength); other values are refused',
        units='',
        required=False,
        default='avg_zeta',
        max_len=16,
    )

    cdn_ocn = Real(
        'cdn_ocn',
        doc='Ice-ocean drag coefficient (upstream dragio); must be >= 0',
        units='',
        required=False,
        default=0.00536,
    )

    vel_cap = Real(
        'vel_cap',
        doc='Face speed above which the velocity guard raises ICE_ERR_DYN_VEL (never clamps); must be > 0',
        units='m/s',
        required=False,
        default=10.0,
    )

    implicit_ocean_drag = Bool(
        'implicit_ocean_drag',
        doc="Fold the ice-ocean drag into the surface row of the ocean's implicit vertical friction (lambda from the EVP's last iterate) instead of an explicit one-step-lagged stress; inert without the C-grid ice dynamics",
        units='',
        required=False,
        default=True,
    )

    tilt_ssh = Enum(
        'tilt_ssh',
        doc="Sea-surface height the ice tilt reads: bt_mean = time mean of the step's final barotropic solve (default), snapshot = end-of-step height; inert without the C-grid ice dynamics",
        units='',
        required=False,
        default='bt_mean',
        allowed=('snapshot', 'bt_mean'),
    )

    advection = Enum(
        'advection',
        doc='Horizontal transport: remap = incremental remapping (Lipscomb and Hunke 2004; upstream default), upwind = first-order upwind',
        units='',
        required=False,
        default='remap',
        allowed=('remap', 'upwind'),
    )

    transport_check = Bool(
        'transport_check',
        doc='Run the transport checks (non-finite entry, negative area, CFL, conservation of area and tracers, monotonicity)',
        units='',
        required=False,
        default=False,
    )

    transport_buffer_mib = Int(
        'transport_buffer_mib',
        doc="advection='remap': memory budget [MiB] of the flux and reconstruction buffers of one category batch (bigger = fewer launches); at least one category index per batch whatever the budget; must be >= 1",
        units='',
        required=False,
        default=1024,
    )

    ndtd = Int(
        'ndtd',
        doc='Dynamics substeps per ice step; only 1 is supported (refused otherwise)',
        units='',
        required=False,
        default=1,
    )


class OceanIceFast(Group):
    """`[ocean.ice_fast]` -- Landfast ice: ice stopped on chosen cells inside the C-grid EVP (scheme='cice' only)."""

    _group = 'ocean_ice_fast'
    _table = 'ocean.ice_fast'

    enable = Bool(
        'enable',
        doc='Master switch: stop the ice on the four faces of every flagged cell (the ice stays, the ocean stays open)',
        units='',
        required=False,
        default=False,
    )

    berg_file = Str(
        'berg_file',
        doc='Model-grid NetCDF file of the grounded-iceberg field (tools/ice_bergs_to_model.py)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    berg_var = Str(
        'berg_var',
        doc='Variable of berg_file: summed iceberg width per unit cell area, (x, y, t), record 1',
        units='1/m',
        required=False,
        default='berg_lambda',
        max_len=64,
    )

    berg_block = Real(
        'berg_block',
        doc='Blocked fraction of the cell width, berg_lambda*sqrt(area), above which a cell is flagged; must be in (0, 1]',
        units='',
        required=False,
        default=0.25,
    )

    berg_method = Enum(
        'berg_method',
        doc='Icebergs: mask = flagged cells stop the ice, force = every face resists with berg_k*P*berg_lambda',
        units='',
        required=False,
        default='mask',
        allowed=('mask', 'force'),
    )

    berg_k = Real(
        'berg_k',
        doc="berg_method='force': holding force per iceberg width in units of the ice strength P; must be > 0",
        units='',
        required=False,
        default=1.0,
    )

    berg_u0 = Real(
        'berg_u0',
        doc="berg_method='force': regularisation speed of the holding force; must be > 0",
        units='m/s',
        required=False,
        default=5e-05,
    )

    map_file = Str(
        'map_file',
        doc='Model-grid NetCDF file of observed landfast ice (tools/ice_fastmap_to_model.f90); when given the icebergs are off',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    map_var = Str(
        'map_var',
        doc='Variable of map_file: landfast fraction 0 to 1, (x, y, t)',
        units='',
        required=False,
        default='fast_frac',
        max_len=64,
    )

    map_time_mode = Enum(
        'map_time_mode',
        doc='Time-axis mode of map_file, as [ocean.dataovr] time_mode; the axis counts from [time] start_date, the date in its units is not read',
        units='',
        required=False,
        default='linear',
        allowed=('linear', 'cyclic', 'static'),
    )

    map_cycle_period = Real(
        'map_cycle_period',
        doc="Period of map_time_mode='cyclic'; must be > 0 then",
        units='s',
        required=False,
        default=0.0,
    )

    map_threshold = Real(
        'map_threshold',
        doc='Landfast fraction at which the ice stops; must be in (0, 1]',
        units='',
        required=False,
        default=0.5,
    )

    indicator = Bool(
        'indicator',
        doc='On-line landfast indicator and polynya ice production on daily means; also runs with enable=false',
        units='',
        required=False,
        default=False,
    )

    indicator_speed_max = Real(
        'indicator_speed_max',
        doc='Daily mean ice speed below which a day counts as landfast; must be > 0',
        units='m/s',
        required=False,
        default=0.0005,
    )

    indicator_aice_min = Real(
        'indicator_aice_min',
        doc='Daily mean concentration above which a day counts; must be in [0, 1)',
        units='',
        required=False,
        default=0.15,
    )

    indicator_days = Int(
        'indicator_days',
        doc='Days that must count out of indicator_window; must be in [1, indicator_window]',
        units='days',
        required=False,
        default=9,
    )

    indicator_window = Int(
        'indicator_window',
        doc='Length of the indicator window; must be in [1, 24]',
        units='days',
        required=False,
        default=11,
    )

    polynya_aice_max = Real(
        'polynya_aice_max',
        doc="Daily mean concentration below which the day's ice production counts as polynya production; must be in (0, 1]",
        units='',
        required=False,
        default=0.7,
    )


class OceanIceFrazil(Group):
    """`[ocean.ice_frazil]` -- Suspended frazil ice: crystals as a rising, growing and melting tracer, instead of the freezing-point clamp (needs [ocean.ice] scheme='cice')."""

    _group = 'ocean_ice_frazil'
    _table = 'ocean.ice_frazil'

    enable = Bool(
        'enable',
        doc='Carry frazil crystals as a tracer; sea ice forms where they surface',
        units='',
        required=False,
        default=False,
    )

    radius = Real(
        'radius',
        doc='Crystal radius, one size per run (in [1e-5, 3.5e-3])',
        units='m',
        required=False,
        default=0.0005,
    )

    aspect_ratio = Real(
        'aspect_ratio',
        doc='Crystal thickness over diameter, in [1e-3, 1)',
        units='',
        required=False,
        default=0.02,
    )

    nusselt = Real(
        'nusselt',
        doc='Heat transfer to a crystal relative to molecular diffusion (0 to 1e3); 0.2 = slowed by salt rejected at the crystal',
        units='',
        required=False,
        default=0.2,
    )

    growth_factor = Real(
        'growth_factor',
        doc='Edge-growth geometry factor (up to 1e6); -1 = from aspect_ratio (Rees Jones and Wells 2015)',
        units='',
        required=False,
        default=-1.0,
    )

    rise_velocity = Real(
        'rise_velocity',
        doc='Crystal rise speed (0 to 1); -1 = from radius (Morse and Richard 2009)',
        units='m/s',
        required=False,
        default=-1.0,
    )

    seed = Real(
        'seed',
        doc='Crystal mass fraction assumed present in supercooled water (0 < seed <= 1e-3)',
        units='kg/kg',
        required=False,
        default=1e-09,
    )

    pressure_dependent = Bool(
        'pressure_dependent',
        doc="Freezing point at the layer's pressure instead of the surface value",
        units='',
        required=False,
        default=True,
    )

    buoyancy = Bool(
        'buoyancy',
        doc='Suspended crystals lighten the water (pressure force, stratification, mixing); false = passive crystals',
        units='',
        required=False,
        default=True,
    )


class OceanIceObc(Group):
    """`[ocean.ice_obc]` -- Moving sea ice at the open edges of the ocean, one mode per edge (scheme='cice' only)."""

    _group = 'ocean_ice_obc'
    _table = 'ocean.ice_obc'

    west = Enum(
        'west',
        doc='Sea ice at the west edge, needed when the ocean edge is open: closed = land for the ice, zero_gradient = the ice beyond is a copy of the edge cell, prescribed = it is the column of west_conc and the keys after it, file = it is read from west_file',
        units='',
        required=False,
        default='unset',
        allowed=('unset', 'closed', 'zero_gradient', 'prescribed', 'file'),
    )

    west_conc = Real(
        'west_conc',
        doc="west='prescribed': ice concentration beyond the edge; in [0, 1]. It enters ice-free water with the ocean's wind stress ([ocean.bulk_flux] or [physics] wind_stress_x/y)",
        units='',
        required=False,
        default=0.0,
    )

    west_h_ice = Real(
        'west_h_ice',
        doc="west='prescribed': its thickness; must be > 0",
        units='m',
        required=False,
        default=1.0,
    )

    west_h_snow = Real(
        'west_h_snow',
        doc="west='prescribed': the snow on it; must be >= 0",
        units='m',
        required=False,
        default=0.0,
    )

    west_t_ice = Real(
        'west_t_ice',
        doc="west='prescribed': its surface temperature (linear to the freezing point below)",
        units='degC',
        required=False,
        default=-10.0,
    )

    west_file = Str(
        'west_file',
        doc="west='file': NetCDF file of the ice along the edge (tools/ice_edge_to_model.f90)",
        units='',
        required=False,
        default='',
        max_len=256,
    )

    east = Enum(
        'east',
        doc='Sea ice at the east edge, needed when the ocean edge is open: closed = land for the ice, zero_gradient = the ice beyond is a copy of the edge cell, prescribed = it is the column of east_conc and the keys after it, file = it is read from east_file',
        units='',
        required=False,
        default='unset',
        allowed=('unset', 'closed', 'zero_gradient', 'prescribed', 'file'),
    )

    east_conc = Real(
        'east_conc',
        doc="east='prescribed': ice concentration beyond the edge; in [0, 1]. It enters ice-free water with the ocean's wind stress ([ocean.bulk_flux] or [physics] wind_stress_x/y)",
        units='',
        required=False,
        default=0.0,
    )

    east_h_ice = Real(
        'east_h_ice',
        doc="east='prescribed': its thickness; must be > 0",
        units='m',
        required=False,
        default=1.0,
    )

    east_h_snow = Real(
        'east_h_snow',
        doc="east='prescribed': the snow on it; must be >= 0",
        units='m',
        required=False,
        default=0.0,
    )

    east_t_ice = Real(
        'east_t_ice',
        doc="east='prescribed': its surface temperature (linear to the freezing point below)",
        units='degC',
        required=False,
        default=-10.0,
    )

    east_file = Str(
        'east_file',
        doc="east='file': NetCDF file of the ice along the edge (tools/ice_edge_to_model.f90)",
        units='',
        required=False,
        default='',
        max_len=256,
    )

    south = Enum(
        'south',
        doc='Sea ice at the south edge, needed when the ocean edge is open: closed = land for the ice, zero_gradient = the ice beyond is a copy of the edge cell, prescribed = it is the column of south_conc and the keys after it, file = it is read from south_file',
        units='',
        required=False,
        default='unset',
        allowed=('unset', 'closed', 'zero_gradient', 'prescribed', 'file'),
    )

    south_conc = Real(
        'south_conc',
        doc="south='prescribed': ice concentration beyond the edge; in [0, 1]. It enters ice-free water with the ocean's wind stress ([ocean.bulk_flux] or [physics] wind_stress_x/y)",
        units='',
        required=False,
        default=0.0,
    )

    south_h_ice = Real(
        'south_h_ice',
        doc="south='prescribed': its thickness; must be > 0",
        units='m',
        required=False,
        default=1.0,
    )

    south_h_snow = Real(
        'south_h_snow',
        doc="south='prescribed': the snow on it; must be >= 0",
        units='m',
        required=False,
        default=0.0,
    )

    south_t_ice = Real(
        'south_t_ice',
        doc="south='prescribed': its surface temperature (linear to the freezing point below)",
        units='degC',
        required=False,
        default=-10.0,
    )

    south_file = Str(
        'south_file',
        doc="south='file': NetCDF file of the ice along the edge (tools/ice_edge_to_model.f90)",
        units='',
        required=False,
        default='',
        max_len=256,
    )

    north = Enum(
        'north',
        doc='Sea ice at the north edge, needed when the ocean edge is open: closed = land for the ice, zero_gradient = the ice beyond is a copy of the edge cell, prescribed = it is the column of north_conc and the keys after it, file = it is read from north_file',
        units='',
        required=False,
        default='unset',
        allowed=('unset', 'closed', 'zero_gradient', 'prescribed', 'file'),
    )

    north_conc = Real(
        'north_conc',
        doc="north='prescribed': ice concentration beyond the edge; in [0, 1]. It enters ice-free water with the ocean's wind stress ([ocean.bulk_flux] or [physics] wind_stress_x/y)",
        units='',
        required=False,
        default=0.0,
    )

    north_h_ice = Real(
        'north_h_ice',
        doc="north='prescribed': its thickness; must be > 0",
        units='m',
        required=False,
        default=1.0,
    )

    north_h_snow = Real(
        'north_h_snow',
        doc="north='prescribed': the snow on it; must be >= 0",
        units='m',
        required=False,
        default=0.0,
    )

    north_t_ice = Real(
        'north_t_ice',
        doc="north='prescribed': its surface temperature (linear to the freezing point below)",
        units='degC',
        required=False,
        default=-10.0,
    )

    north_file = Str(
        'north_file',
        doc="north='file': NetCDF file of the ice along the edge (tools/ice_edge_to_model.f90)",
        units='',
        required=False,
        default='',
        max_len=256,
    )

    var_conc = Str(
        'var_conc',
        doc='Variable of the edge files: ice concentration, 0 to 1',
        units='',
        required=False,
        default='aice',
        max_len=64,
    )

    var_vice = Str(
        'var_vice',
        doc='Variable of the edge files: ice volume per cell area, in m',
        units='',
        required=False,
        default='hi',
        max_len=64,
    )

    var_vsno = Str(
        'var_vsno',
        doc='Variable of the edge files: snow volume per cell area, in m; empty = not in the files, <edge>_h_snow on the ice',
        units='',
        required=False,
        default='hs',
        max_len=64,
    )

    var_tsfc = Str(
        'var_tsfc',
        doc='Variable of the edge files: surface temperature, in degC; empty = not in the files, <edge>_t_ice',
        units='',
        required=False,
        default='Tsfc',
        max_len=64,
    )

    time_mode = Enum(
        'time_mode',
        doc='Time-axis mode of the edge files; the records are read at their dates with [time] start_date and dated units, else the axis counts from model time 0',
        units='',
        required=False,
        default='linear',
        allowed=('linear', 'cyclic', 'static'),
    )

    cycle_period = Real(
        'cycle_period',
        doc="Period of time_mode='cyclic'; must be > 0 then",
        units='s',
        required=False,
        default=0.0,
    )


class OceanObcData(Group):
    """`[ocean.obc_data]` -- Temperature, salinity, velocity and sea level of a larger model at the 'open' and 'tidal' edges, read from files (each variable of an edge takes one of the [ocean.data] max_fields)."""

    _group = 'ocean_obc_data'
    _table = 'ocean.obc_data'

    west_file = Str(
        'west_file',
        doc='NetCDF file of the ocean along the west edge (tools/ocean_edge_to_model.f90); empty = the constants of [ocean.bc]',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    east_file = Str(
        'east_file',
        doc='NetCDF file of the ocean along the east edge (tools/ocean_edge_to_model.f90); empty = the constants of [ocean.bc]',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    south_file = Str(
        'south_file',
        doc='NetCDF file of the ocean along the south edge (tools/ocean_edge_to_model.f90); empty = the constants of [ocean.bc]',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    north_file = Str(
        'north_file',
        doc='NetCDF file of the ocean along the north edge (tools/ocean_edge_to_model.f90); empty = the constants of [ocean.bc]',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    var_temp = Str(
        'var_temp',
        doc='Variable of the edge files: temperature, in degC, of the kind the model carries; empty = not in the files, <edge>_inflow_T',
        units='',
        required=False,
        default='temp',
        max_len=64,
    )

    var_salt = Str(
        'var_salt',
        doc='Variable of the edge files: salinity, in g/kg; empty = not in the files, <edge>_inflow_S',
        units='',
        required=False,
        default='salt',
        max_len=64,
    )

    var_u = Str(
        'var_u',
        doc='Variable of the edge files: velocity across a west or east edge, in m/s, positive along +x of the model grid; empty = not in the files',
        units='',
        required=False,
        default='u',
        max_len=64,
    )

    var_v = Str(
        'var_v',
        doc='Variable of the edge files: velocity across a south or north edge, in m/s, positive along +y of the model grid; empty = not in the files',
        units='',
        required=False,
        default='v',
        max_len=64,
    )

    var_ssh = Str(
        'var_ssh',
        doc='Variable of the edge files: sea level, in m, without the inverse barometer; empty = not in the files',
        units='',
        required=False,
        default='ssh',
        max_len=64,
    )

    var_depth = Str(
        'var_depth',
        doc='Variable of the edge files: depth of the levels, in m, positive down and increasing (a coordinate variable)',
        units='',
        required=False,
        default='depth',
        max_len=64,
    )

    ssh_offset = Real(
        'ssh_offset',
        doc='Added to the sea level of the files; the resting sea level of the model is 0, that of a global model is not',
        units='m',
        required=False,
        default=0.0,
    )

    time_mode = Enum(
        'time_mode',
        doc='Time-axis mode of the edge files; the records are read at their dates with [time] start_date and dated units, else the axis counts from model time 0',
        units='',
        required=False,
        default='linear',
        allowed=('linear', 'cyclic', 'static'),
    )

    cycle_period = Real(
        'cycle_period',
        doc="Period of time_mode='cyclic'; must be > 0 then",
        units='s',
        required=False,
        default=0.0,
    )


class OceanIceIc(Group):
    """`[ocean.ice_ic]` -- Sea-ice analytic initial-condition path (PR 24)."""

    _group = 'ocean_ice_ic'
    _table = 'ocean.ice_ic'

    conc_config = Enum(
        'conc_config',
        doc='Sea-ice initial concentration configuration',
        units='',
        required=False,
        default='zero',
        allowed=('zero', 'uniform', 'latitudes'),
    )

    conc = Real(
        'conc',
        doc="Uniform-mode concentration ('uniform' only)",
        units='',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
        has_max=True,
        vmax=1.0,
    )

    h_ice = Real(
        'h_ice',
        doc='Ice thickness where seeded (SIS2 ICE_INIT_MASS as a thickness)',
        units='m',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    h_snow = Real(
        'h_snow',
        doc='Snow thickness where seeded (SIS2 SNOW_INIT_MASS as a thickness)',
        units='m',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    t_ice = Real(
        't_ice',
        doc='Ice/snow temperature fed through the exact enthalpy inversion (SIS2 ICE_TEMPERATURE_IC)',
        units='degC',
        required=False,
        default=-4.0,
    )

    s_ice = Real(
        's_ice',
        doc='Ice bulk salinity (SIS2 ICE_SALINITY_IC)',
        units='PSU',
        required=False,
        default=4.0,
        has_min=True,
        vmin=0.0,
    )

    arctic_edge = Real(
        'arctic_edge',
        doc="'latitudes' Arctic ice edge (SIS2 ARCTIC_ICE_EDGE_IC)",
        units='degrees_north',
        required=False,
        default=91.0,
        has_min=True,
        vmin=-91.0,
        has_max=True,
        vmax=91.0,
    )

    antarctic_edge = Real(
        'antarctic_edge',
        doc="'latitudes' Antarctic ice edge (SIS2 ANTARCTIC_ICE_EDGE_IC)",
        units='degrees_north',
        required=False,
        default=-91.0,
        has_min=True,
        vmin=-91.0,
        has_max=True,
        vmax=91.0,
    )


class OceanRestore(Group):
    """`[ocean.restore]` -- Surface buoyancy restoring (MOM6 RESTOREBUOY): piston-velocity relaxation of top-layer T / S toward targets."""

    _group = 'ocean_restore'
    _table = 'ocean.restore'

    enable_restore_temp = Bool(
        'enable_restore_temp',
        doc='Master switch for SST restoring',
        units='',
        required=False,
        default=False,
    )

    enable_restore_salt = Bool(
        'enable_restore_salt',
        doc='Master switch for SSS restoring',
        units='',
        required=False,
        default=False,
    )

    piston_t = Real(
        'piston_t',
        doc='SST piston velocity (MOM6 FLUXCONST_T)',
        units='m/day',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    piston_s = Real(
        'piston_s',
        doc='SSS piston velocity (MOM6 FLUXCONST_S)',
        units='m/day',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    restore_sst = Real(
        'restore_sst',
        doc='Scalar target SST, in the model T convention (theta or CT)',
        units='degC',
        required=False,
        default=0.0,
    )

    restore_sss = Real(
        'restore_sss',
        doc='Scalar target SSS, in the model S convention (SP or SA)',
        units='PSU',
        required=False,
        default=0.0,
    )

    sss_file = Str(
        'sss_file',
        doc='File-based SSS restoring (OM3 SALT_RESTORE_FILE): NetCDF field(x,y,time) on the model grid; blank = scalar target',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    sss_var = Str(
        'sss_var',
        doc='Variable name in sss_file (OM3 SALT_RESTORE_VARIABLE)',
        units='',
        required=False,
        default='salt',
        max_len=64,
    )

    sss_time_cyclic = Bool(
        'sss_time_cyclic',
        doc='sss_file is a climatology wrapped with sss_cycle_period',
        units='',
        required=False,
        default=True,
    )

    sss_cycle_period = Real(
        'sss_cycle_period',
        doc='Climatology period for sss_time_cyclic',
        units='s',
        required=False,
        default=31536000.0,
        has_min=True,
        vmin=0.0,
    )

    max_delta_sss = Real(
        'max_delta_sss',
        doc='Cap on abs(S_target - S) (OM3 MAX_DELTA_SRESTORE); 999 = no clamp',
        units='g/kg',
        required=False,
        default=999.0,
        has_min=True,
        vmin=0.0,
    )

    sss_adjust_net_zero = Bool(
        'sss_adjust_net_zero',
        doc='Remove the global net restoring salt flux (OM3 ADJUST_NET_SRESTORE_TO_ZERO); needs sss_file',
        units='',
        required=False,
        default=False,
    )

    sss_adjust_by_scaling = Bool(
        'sss_adjust_by_scaling',
        doc='Net removal by scaling the larger of the +/- area integrals (OM3 ADJUST_NET_SRESTORE_BY_SCALING); false = subtract the mean',
        units='',
        required=False,
        default=False,
    )

    sss_as_sflux = Bool(
        'sss_as_sflux',
        doc='OM3 SRESTORE_AS_SFLUX; the only form here, so required true with sss_file',
        units='',
        required=False,
        default=False,
    )

    sss_convention = Str(
        'sss_convention',
        doc='Convention of the file: model (as-is), or practical (SP, converted to SA under ts_convention=cons_abs)',
        units='',
        required=False,
        default='model',
        max_len=16,
    )


class OceanGeothermal(Group):
    """`[ocean.geothermal]` -- Geothermal bottom heat flux (bed-side analogue of the surface heat flux)."""

    _group = 'ocean_geothermal'
    _table = 'ocean.geothermal'

    enable = Bool(
        'enable',
        doc='Apply a constant geothermal bottom heat flux to the bed layer',
        units='',
        required=False,
        default=False,
    )

    q_geo = Real(
        'q_geo',
        doc='Constant bottom heat flux (positive into the ocean from below)',
        units='W/m^2',
        required=False,
        default=0.0,
    )


class OceanSponge(Group):
    """`[ocean.sponge]` -- Map-driven sponge: per-cell Idamp + 3-D reference state (PR-23)."""

    _group = 'ocean_sponge'
    _table = 'ocean.sponge'

    enable = Bool(
        'enable',
        doc='Master switch (default off; legacy band kernels run when off)',
        units='',
        required=False,
        default=False,
    )

    damp_source = Enum(
        'damp_source',
        doc='How idamp_h/u/v are filled',
        units='',
        required=False,
        default='band',
        allowed=('band', 'file'),
    )

    target_source = Enum(
        'target_source',
        doc='Reference-state source',
        units='',
        required=False,
        default='ic',
        allowed=('ic', 'linear_z', 'file'),
    )

    ramp = Enum(
        'ramp',
        doc="Band ramp shape from the sponge wall inward ('linear' is ISOMIP+ Eq. 20)",
        units='',
        required=False,
        default='cosine',
        allowed=('cosine', 'linear'),
    )

    lin_t_ref = Real(
        'lin_t_ref',
        doc="target_source='linear_z': T at the z = 0 datum",
        units='degC',
        required=False,
        default=0.0,
    )

    lin_dt_dz = Real(
        'lin_dt_dz',
        doc="target_source='linear_z': dT/dz, z positive UP (stable => > 0)",
        units='degC/m',
        required=False,
        default=0.0,
    )

    lin_s_ref = Real(
        'lin_s_ref',
        doc="target_source='linear_z': S at the z = 0 datum",
        units='PSU',
        required=False,
        default=35.0,
    )

    lin_ds_dz = Real(
        'lin_ds_dz',
        doc="target_source='linear_z': dS/dz, z positive UP (stable => < 0)",
        units='PSU/m',
        required=False,
        default=0.0,
    )

    relax_uv = Bool(
        'relax_uv',
        doc='Relax u/v toward u_ref/v_ref',
        units='',
        required=False,
        default=True,
    )

    relax_tracers = Bool(
        'relax_tracers',
        doc='Relax every registered tracer toward its 3-D reference field',
        units='',
        required=False,
        default=True,
    )

    relax_h = Bool(
        'relax_h',
        doc="Interior-interface thickness damping (NOT IMPLEMENTED in v1 — deferred to PR-23b, requires vcoord_type='lagrangian')",
        units='',
        required=False,
        default=False,
    )

    west_width = Int(
        'west_width',
        doc='Per-edge band-width override, cells (<0 => inherit [ocean.bc] sponge_width)',
        units='',
        required=False,
        default=-1,
    )

    east_width = Int('east_width', doc='as west_width', units='', required=False, default=-1)

    south_width = Int('south_width', doc='as west_width', units='', required=False, default=-1)

    north_width = Int('north_width', doc='as west_width', units='', required=False, default=-1)

    west_strength = Real(
        'west_strength',
        doc='Per-edge peak relaxation-rate override (<0 => inherit [ocean.bc] sponge_strength)',
        units='1/s',
        required=False,
        default=-1.0,
    )

    east_strength = Real(
        'east_strength',
        doc='as west_strength',
        units='1/s',
        required=False,
        default=-1.0,
    )

    south_strength = Real(
        'south_strength',
        doc='as west_strength',
        units='1/s',
        required=False,
        default=-1.0,
    )

    north_strength = Real(
        'north_strength',
        doc='as west_strength',
        units='1/s',
        required=False,
        default=-1.0,
    )


class OceanTracers(Group):
    """`[ocean.tracers]` -- Prognostic-tracer registry switches."""

    _group = 'ocean_tracers'
    _table = 'ocean.tracers'

    enable_ideal_age = Bool(
        'enable_ideal_age',
        doc='Register a passive ideal-age tracer',
        units='',
        required=False,
        default=False,
    )

    ideal_age_young_val = Real(
        'ideal_age_young_val',
        doc="Surface-band ideal-age Dirichlet value (0 = today's hard-coded reset)",
        units='s',
        required=False,
        default=0.0,
    )

    ideal_age_sfc_growth_rate = Real(
        'ideal_age_sfc_growth_rate',
        doc='Exponential growth rate of the ideal-age surface value (0 = constant)',
        units='1/s',
        required=False,
        default=0.0,
    )

    enable_pseudo_salt = Bool(
        'enable_pseudo_salt',
        doc="Register the pseudo-salt verification tracer (diagnostic; seeded to S, given salinity's boundary fluxes)",
        units='',
        required=False,
        default=False,
    )

    n_load_tracers = Int(
        'n_load_tracers',
        doc='BENCHMARK: register N passive tracers seeded from salinity (transport/mixing load; no surface flux, no output)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
        has_max=True,
        vmax=64,
    )

    passive = Str(
        'passive',
        doc="Passive tracers to carry, comma-separated name[:units[:initial]], e.g. 'dye, cfc11: mol m-3: 0.5' (units default 1, initial concentration 0; at most 8). Each is also a diagnostic of its name",
        units='',
        required=False,
        default='',
        max_len=512,
    )


class OceanWombatlite(Group):
    """`[ocean.wombatlite]` -- WOMBAT-lite biogeochemistry: 13 tracers, the light + ecosystem source step, the particle sinking with the sediment pools and burial, air-sea gas exchange, runoff loads, virtual fluxes, a CO2 series and dust iron (no other external inputs yet)."""

    _group = 'ocean_wombatlite'
    _table = 'ocean.wombatlite'

    enable = Bool(
        'enable',
        doc='Register the 13 WOMBAT-lite tracers',
        units='',
        required=False,
        default=False,
    )

    sources = Bool(
        'sources',
        doc='Apply the light + ecosystem source-minus-sink step once per thermo interval (sinking and the sediment come with `sinking`, air-sea gas exchange with `gas_exchange`). Needs enable, split_scheme = pred_corr on the split solver, enable_thermodynamics, the q_sw shortwave component and a boundary-layer depth (epbl enable, or use_kpp with use_closure); refused with an ice-shelf cavity (cavity_dyn enable)',
        units='',
        required=False,
        default=False,
    )

    sinking = Bool(
        'sinking',
        doc='Sink detritus, detrital iron and CaCO3 (speeds from surface phytoplankton, CaCO3 ballast and depth), coupled into the implicit vertical diffusion, with the sediment pools, their bottom fluxes and burial. Needs sources',
        units='',
        required=False,
        default=False,
    )

    gas_exchange = Bool(
        'gas_exchange',
        doc='Air-sea CO2 (into dic) and O2 (into o2) exchange: Wanninkhof (1992) piston velocity, Wanninkhof (2014) Schmidt numbers, Garcia & Gordon (1992) O2 solubility, the carbonate solve of the surface layer for CO2. Needs sources and the bulk forcing (wind, ice, sea-level pressure) unless the test-only wind_const >= 0',
        units='',
        required=False,
        default=False,
    )

    xco2 = Real(
        'xco2',
        doc='Atmospheric CO2 mole fraction (constant; gas_exchange)',
        units='mol mol-1',
        required=False,
        default=0.0002843,
        has_min=True,
        vmin=0.0,
        has_max=True,
        vmax=1.0,
    )

    xo2 = Real(
        'xo2',
        doc='Atmospheric O2 mole fraction (constant; gas_exchange)',
        units='mol mol-1',
        required=False,
        default=0.21,
        has_min=True,
        vmin=0.0,
        has_max=True,
        vmax=1.0,
    )

    pa_per_atm = Real(
        'pa_per_atm',
        doc='Pa per atmosphere for the sea-level pressure (gas_exchange): 101325 = standard atmosphere; 102500 reproduces the WOMBAT-lite reference / OM3 factor 9.7561e-6',
        units='Pa atm-1',
        required=False,
        default=101325.0,
        has_min=True,
        vmin=1e-30,
    )

    wind_const = Real(
        'wind_const',
        doc='TEST ONLY: constant 10 m wind speed for gas_exchange without bulk forcing; negative = off (wind from the bulk forcing); refused with the bulk forcing or sea ice',
        units='m s-1',
        required=False,
        default=-1.0,
    )

    runoff_loads = Bool(
        'runoff_loads',
        doc='Liquid river runoff carries no3, det, dic and alk (conc * the interval-mean lrunoff). Needs sources, freshwater = mass and an [ocean.dataovr] lrunoff file',
        units='',
        required=False,
        default=False,
    )

    runoff_no3 = Real(
        'runoff_no3',
        doc='Nitrate of liquid runoff (runoff_loads)',
        units='mol kg-1',
        required=False,
        default=1e-05,
        has_min=True,
        vmin=0.0,
    )

    runoff_det = Real(
        'runoff_det',
        doc='Detritus of liquid runoff (runoff_loads)',
        units='mol kg-1',
        required=False,
        default=1e-06,
        has_min=True,
        vmin=0.0,
    )

    runoff_dic = Real(
        'runoff_dic',
        doc='DIC of liquid runoff (runoff_loads)',
        units='mol kg-1',
        required=False,
        default=0.001,
        has_min=True,
        vmin=0.0,
    )

    runoff_alk = Real(
        'runoff_alk',
        doc='Alkalinity of liquid runoff (runoff_loads)',
        units='mol kg-1',
        required=False,
        default=0.0012,
        has_min=True,
        vmin=0.0,
    )

    virtual_flux = Bool(
        'virtual_flux',
        doc='Virtual no3, dic and alk fluxes proportional to the salinity-restoring salt flux (x_global / sal_global * F_restore, after the net-zero adjustment). Needs sources and [ocean.restore] sss_file',
        units='',
        required=False,
        default=False,
    )

    sal_global = Real(
        'sal_global',
        doc='Global-mean salinity of the virtual flux (virtual_flux)',
        units='g kg-1',
        required=False,
        default=34.6,
        has_min=True,
        vmin=0.001,
    )

    dic_global = Real(
        'dic_global',
        doc='Global-mean dic of the virtual flux (virtual_flux)',
        units='mol kg-1',
        required=False,
        default=0.0019,
        has_min=True,
        vmin=0.0,
    )

    alk_global = Real(
        'alk_global',
        doc='Global-mean alk of the virtual flux (virtual_flux)',
        units='mol kg-1',
        required=False,
        default=0.002225,
        has_min=True,
        vmin=0.0,
    )

    no3_global = Real(
        'no3_global',
        doc='Global-mean no3 of the virtual flux (virtual_flux)',
        units='mol kg-1',
        required=False,
        default=4.512e-06,
        has_min=True,
        vmin=0.0,
    )

    virtual_flux_scale = Real(
        'virtual_flux_scale',
        doc='Factor on the virtual fluxes (virtual_flux). 1 takes the restoring flux in g m-2 s-1; the unit OM3 passes (g or kg, a factor 1000) is unverified',
        units='',
        required=False,
        default=1.0,
        has_min=True,
        vmin=0.0,
    )

    co2_file = Str(
        'co2_file',
        doc='NetCDF file of an atmospheric CO2 time series (gas_exchange); blank = the constant xco2. Needs [time] start_date; linear in absolute time, at the middle of the forcing window each source call consumes',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    co2_var = Str(
        'co2_var',
        doc='Variable name of the CO2 series in co2_file',
        units='',
        required=False,
        default='co2',
        max_len=64,
    )

    co2_scale = Real(
        'co2_scale',
        doc='Multiplier from the file values to mol mol-1 (1e-6 for ppm, 1 for mol mol-1); a scaled record outside [1e-5, 1e-2] mol mol-1 (10 to 10000 ppm) is refused',
        units='',
        required=False,
        default=1e-06,
        has_min=True,
        vmin=0.0,
    )

    co2_oor = Enum(
        'co2_oor',
        doc='Run span outside the CO2 table: refuse = fail at configure, hold = use the end values',
        units='',
        required=False,
        default='refuse',
        allowed=('refuse', 'hold'),
    )

    dust_file = Str(
        'dust_file',
        doc='NetCDF file of the dust iron flux on the model grid (mol Fe m-2 s-1, positive into the ocean; a monthly climatology on a 365-day year, Hamilton et al. 2020); blank = no dust. Needs sources and a NetCDF build; calendar-year cyclic with [time] start_date, else 365-day cyclic; the file axis is one year of records with CF time units, every stamp mapped onto the 365-day year through the reference date',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    dust_var = Str(
        'dust_var',
        doc='Variable name of the dust iron flux in dust_file',
        units='',
        required=False,
        default='SFe',
        max_len=64,
    )

    dust_factor = Real(
        'dust_factor',
        doc="NET multiplier on the dust flux. +1: +SFe into the ocean. OM3's data table says -1.0, which cancels the reference framework's own -1.0, so the net is also +SFe",
        units='',
        required=False,
        default=1.0,
    )

    dust_under_ice = Enum(
        'dust_under_ice',
        doc='Dust under sea ice: full = unweighted by the ice (OM3 parity), open_water = times the open-water fraction of the gas exchange (needs the bulk forcing)',
        units='',
        required=False,
        default='full',
        allowed=('full', 'open_water'),
    )

    do_burial = Bool(
        'do_burial',
        doc='Permanently bury part of what reaches the sediment (Dunne et al. 2007)',
        units='',
        required=False,
        default=True,
    )

    do_benthic_denitrification = Bool(
        'do_benthic_denitrification',
        doc='Benthic denitrification in the sediment remineralisation (Bohlen et al. 2012)',
        units='',
        required=False,
        default=True,
    )

    bottom_thickness = Real(
        'bottom_thickness',
        doc='Thickness of the bottom water the sediment sees (mean of the lowest metres)',
        units='m',
        required=False,
        default=0.1,
        has_min=True,
        vmin=1e-06,
    )

    ic_uniform_det_sediment = Real(
        'ic_uniform_det_sediment',
        doc='Uniform initial sediment detritus carbon (ic_source = uniform)',
        units='mol m-2',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_detfe_sediment = Real(
        'ic_uniform_detfe_sediment',
        doc='Uniform initial sediment detrital iron (ic_source = uniform)',
        units='mol m-2',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_caco3_sediment = Real(
        'ic_uniform_caco3_sediment',
        doc='Uniform initial sediment CaCO3 (ic_source = uniform)',
        units='mol m-2',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    carbonate_ts = Enum(
        'carbonate_ts',
        doc="T/S seen by the carbonate chemistry: as_is = the model's T/S unconverted (OM3 parity); convert = CT -> potential T and SA -> practical S first (only differs under ts_convention = cons_abs)",
        units='',
        required=False,
        default='as_is',
        allowed=('as_is', 'convert'),
    )

    dt_npzd = Real(
        'dt_npzd',
        doc='Ecosystem sub-step: a source call runs max(1, nint(dt/dt_npzd)) sub-steps',
        units='s',
        required=False,
        default=900.0,
        has_min=True,
        vmin=1.0,
    )

    do_caco3_dynamics = Bool(
        'do_caco3_dynamics',
        doc='Dynamic CaCO3 production and dissolution (off: static PIC:POC and rate)',
        units='',
        required=False,
        default=True,
    )

    do_colloidal_shunt = Bool(
        'do_colloidal_shunt',
        doc='Iron colloid pool and its coagulation sink',
        units='',
        required=False,
        default=True,
    )

    do_nitrogen_fixation = Bool(
        'do_nitrogen_fixation',
        doc='Implicit nitrogen fixation',
        units='',
        required=False,
        default=True,
    )

    ic_source = Enum(
        'ic_source',
        doc='Initial condition: a copy of salinity or temperature, or the ic_uniform_<tracer> values',
        units='',
        required=False,
        default='uniform',
        allowed=('salinity', 'temperature', 'uniform'),
    )

    ic_uniform_no3 = Real(
        'ic_uniform_no3',
        doc='Uniform initial nitrate (ic_source = uniform)',
        units='mol kg-1',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_phy = Real(
        'ic_uniform_phy',
        doc='Uniform initial phytoplankton carbon (ic_source = uniform)',
        units='mol kg-1',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_phyfe = Real(
        'ic_uniform_phyfe',
        doc='Uniform initial phytoplankton iron (ic_source = uniform)',
        units='mol kg-1',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_o2 = Real(
        'ic_uniform_o2',
        doc='Uniform initial dissolved oxygen (ic_source = uniform)',
        units='mol kg-1',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_zoo = Real(
        'ic_uniform_zoo',
        doc='Uniform initial zooplankton carbon (ic_source = uniform)',
        units='mol kg-1',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_zoofe = Real(
        'ic_uniform_zoofe',
        doc='Uniform initial zooplankton iron (ic_source = uniform)',
        units='mol kg-1',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_det = Real(
        'ic_uniform_det',
        doc='Uniform initial detrital carbon (ic_source = uniform)',
        units='mol kg-1',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_detfe = Real(
        'ic_uniform_detfe',
        doc='Uniform initial detrital iron (ic_source = uniform)',
        units='mol kg-1',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_caco3 = Real(
        'ic_uniform_caco3',
        doc='Uniform initial calcium carbonate (ic_source = uniform)',
        units='mol kg-1',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_dic = Real(
        'ic_uniform_dic',
        doc='Uniform initial dissolved inorganic carbon (ic_source = uniform; must be > 0 with sources = true)',
        units='mol kg-1',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_alk = Real(
        'ic_uniform_alk',
        doc='Uniform initial alkalinity (ic_source = uniform; must be > 0 with sources = true)',
        units='mol kg-1',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_fe = Real(
        'ic_uniform_fe',
        doc='Uniform initial dissolved iron (ic_source = uniform)',
        units='mol kg-1',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    ic_uniform_pchl = Real(
        'ic_uniform_pchl',
        doc='Uniform initial phytoplankton chlorophyll (ic_source = uniform)',
        units='mol kg-1',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )


class OceanBt(Group):
    """`[ocean.bt]` -- Split-explicit barotropic substep controls."""

    _group = 'ocean_bt'
    _table = 'ocean.bt'

    n_inner = Int(
        'n_inner',
        doc='Barotropic substeps per outer step (0 = unsplit)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    auto_n_inner = Bool(
        'auto_n_inner',
        doc='Derive n_inner from the gravity-wave CFL at setup',
        units='',
        required=False,
        default=False,
    )

    cfl_bt_safety = Real(
        'cfl_bt_safety',
        doc='Safety fraction on the BT CFL when auto_n_inner',
        units='',
        required=False,
        default=0.65,
    )

    dtbt = Real(
        'dtbt',
        doc='OM3-style BT step (MOM6 DTBT): <0 = fraction of max stable, 0 = -0.98, >0 = seconds; replaces auto_n_inner',
        units='',
        required=False,
        default=-1e+30,
    )

    dtbt_reset_period = Real(
        'dtbt_reset_period',
        doc='Seconds between dtbt recomputes: 0 = every step, >0 = period, <0 = init only',
        units='',
        required=False,
        default=-1.0,
    )

    bebt = Real(
        'bebt',
        doc='Forward-velocity-projection weight (MOM6 BEBT; default 0.1 = MOM6)',
        units='',
        required=False,
        default=0.1,
    )

    use_cont_type = Bool(
        'use_cont_type',
        doc='Use the BT_cont flux-bounded closure (MOM6 USE_BT_CONT_TYPE)',
        units='',
        required=False,
        default=False,
    )

    cont_corr_bounds = Bool(
        'cont_corr_bounds',
        doc='Use BT_cont flux limits for the eta-correction bound',
        units='',
        required=False,
        default=False,
    )

    upstream_h_face = Bool(
        'upstream_h_face',
        doc='Use per-face upstream-PPM column-sum thickness in the BT chain',
        units='',
        required=False,
        default=False,
    )

    correction_h_weighted = Bool(
        'correction_h_weighted',
        doc='RETIRED h-weighted BT-corrector fold (refused when set)',
        units='',
        required=False,
        default=False,
        dead_on_ocean_path='RETIRED -- the h-weighted barotropic-correction fold was energy-non-conserving (a positive 0.5*D^2*H*(kappa-1) source plus shear feedback) and MOM6 has no such fold; setting it true is a fail-loud configure error (validate_config). Drag-aware damping is visc_rem_chain (it does not re-weight this fold -- correction_visc_rem, which used to, is itself retired).',
    )

    visc_rem_chain = Bool(
        'visc_rem_chain',
        doc="PR-3 (D1): ONE switch for exactly MOM6's visc_rem/av_rem/bt_rem set -- equivalent to switching on the visc_rem producer plus forcing_visc_rem + renorm_visc_rem + bt_rem_from_visc_rem all at once (never a superset); the BT-correction fold stays UNIFORM (MOM6 accel_layer_u never weights it; correction_visc_rem, which used to, is retired). strong_drag/rescale_strong_drag stay separate keys (their own MOM6 params). Still requires [ocean.vdiff] implicit_drag or bbl_glue, else visc_rem is inert (=1, warned).",
        units='',
        required=False,
        default=True,
    )

    correction_visc_rem = Bool(
        'correction_visc_rem',
        doc='RETIRED (refused when set)',
        units='',
        required=False,
        default=False,
        dead_on_ocean_path="RETIRED -- MOM6's accel_layer_u applies the BT-correction acceleration UNIFORMLY across every layer, then the SAME implicit friction the glue uses distributes it -- never twice. This fold re-weighted it a second time by visc_rem/<visc_rem>_h, an unbounded ratio that NaNs the 1-degree Southern Ocean z* open-step case under bbl_glue at step ~40. Setting it true is a fail-loud configure error (validate_config). Use visc_rem_chain instead.",
    )

    bt_rem_from_visc_rem = Bool(
        'bt_rem_from_visc_rem',
        doc="bt_rem_u/v = mask*av_rem**(1/n_inner), av_rem the frhat-weighted depth mean of visc_rem (MOM6's barotropic solver); self-sufficient (the producer runs whenever this is on), mutually exclusive with substep_drag. An equivalent subset of visc_rem_chain, kept for granular testing -- prefer visc_rem_chain.",
        units='',
        required=False,
        default=False,
    )

    strong_drag = Bool(
        'strong_drag',
        doc='MOM6 BT_STRONG_DRAG: rational-approximation bt_rem form n_inner*av_rem/(1+(n_inner-1)*av_rem) instead of the plain power; requires bt_rem_from_visc_rem (or visc_rem_chain)',
        units='',
        required=False,
        default=False,
    )

    rescale_strong_drag = Bool(
        'rescale_strong_drag',
        doc='MOM6 RESCALE_STRONG_DRAG: rescale the BT-correction increment by min(bt_rem**n_inner/av_rem, 1.0); requires strong_drag',
        units='',
        required=False,
        default=False,
    )

    split_scheme = Enum(
        'split_scheme',
        doc='Outer split-explicit time scheme: pred_corr (DEFAULT; MOM6 predictor-corrector, slow tendencies on the u_av/h_av step time-means, forward-backward gravity-wave pairing; lifts the internal-wave dt ceiling) or ssp_rk2 (EXPERIMENTAL; two-stage SSP average, the only scheme wired through eulerian_z, but it spuriously grows internal gravity waves out of a stratified REST state, En 2.992E-05 vs 1.739E-09 at day 25 on resting_stratified_channel.toml; a (omega*dt)^4 noise floor, so forced viscous runs sit decades above it and quiescent or long spin-up runs do not)',
        units='',
        required=False,
        default='pred_corr',
        allowed=('pred_corr', 'ssp_rk2'),
    )

    pc_be = Real(
        'pc_be',
        doc='pred_corr predictor fraction BE (MOM6 BE, 0.6 reference)',
        units='',
        required=False,
        default=0.6,
        has_min=True,
        vmin=0.0,
        has_max=True,
        vmax=1.0,
    )

    renorm_visc_rem = Bool(
        'renorm_visc_rem',
        doc='gamma-weighted continuity transport-matching inversion (MOM6 u_cor = u + du*visc_rem); self-sufficient (the producer runs whenever this is on). An equivalent subset of visc_rem_chain, kept for granular testing -- prefer visc_rem_chain.',
        units='',
        required=False,
        default=False,
    )

    forcing_visc_rem = Bool(
        'forcing_visc_rem',
        doc='MOM6 wt_u parity: h*visc_rem-weight the BT forcing depth-mean so friction-damped (glued) layers do not force the fast loop; self-sufficient (the producer runs whenever this is on). An equivalent subset of visc_rem_chain, kept for granular testing -- prefer visc_rem_chain.',
        units='',
        required=False,
        default=False,
    )

    frhat_scheme = Enum(
        'frhat_scheme',
        doc="Per-layer barotropic face-thickness closure for every depth mean that reads a face thickness (derive_bt_from_layers, face_depth_mean_u/v, face_depth_mean_rem_u/v's wt_u, apply_bt_correction's open/visc_rem folds, and av_rem via face_depth_mean_u/v): arithmetic (DEFAULT, bit-identical -- the plain two-abutting-cell mean) or hybrid (MOM6 btcalc HVEL_SCHEME=HYBRID -- arithmetic mean above the shallower column's bed, harmonic mean below it, suppressing a thin partial-bed layer's weight next to a thick abutting one)",
        units='',
        required=False,
        default='hybrid',
        allowed=('arithmetic', 'hybrid'),
    )

    correction_bc_pgf = Bool(
        'correction_bc_pgf',
        doc="Per-layer baroclinic-PGF retro-correction for the eta change (requires [ocean.pgf] form='fv_mom6')",
        units='',
        required=False,
        default=False,
    )

    bc_pgf_forcing = Bool(
        'bc_pgf_forcing',
        doc='Force the BT substep with the depth mean of the full slow layer PGF, shedding only the free-surface term the PGF itself carries (MOM6 BT_force/eta_PF); false = legacy split that discarded the depth-mean baroclinic PGF (no JEBAR)',
        units='',
        required=False,
        default=True,
    )

    substep_drag = Bool(
        'substep_drag',
        doc='Apply a per-substep BT velocity damping factor',
        units='',
        required=False,
        default=False,
    )

    substep_zeta_ke = Bool(
        'substep_zeta_ke',
        doc='Integrate live zeta_bt + KE-gradient in the BT fast loop (false = MOM6 parity: planetary Coriolis only, zeta/KE frozen in the slow forcing)',
        units='',
        required=False,
        default=True,
    )

    wave_drag = Bool(
        'wave_drag',
        doc='Barotropic linear wave drag master switch (MOM6 BT_LINEAR_WAVE_DRAG)',
        units='',
        required=False,
        default=False,
    )

    wave_drag_form = Enum(
        'wave_drag_form',
        doc='Wave-drag r_H filler',
        units='',
        required=False,
        default='uniform',
        allowed=('uniform', 'roughness_proxy', 'file'),
    )

    wave_drag_scale = Real(
        'wave_drag_scale',
        doc='Global tuning multiplier on r_H (MOM6 BT_WAVE_DRAG_SCALE)',
        units='',
        required=False,
        default=1.0,
    )

    wave_drag_r_uniform = Real(
        'wave_drag_r_uniform',
        doc="Piston velocity r_H for wave_drag_form='uniform'",
        units='m/s',
        required=False,
        default=0.0,
    )

    wave_drag_kappa = Real(
        'wave_drag_kappa',
        doc="Topographic wavenumber for wave_drag_form='roughness_proxy'",
        units='1/m',
        required=False,
        default=0.00062832,
    )

    wave_drag_n_bot = Real(
        'wave_drag_n_bot',
        doc="Reference bottom N for wave_drag_form='roughness_proxy'",
        units='1/s',
        required=False,
        default=0.001,
    )

    wave_drag_h2_max = Real(
        'wave_drag_h2_max',
        doc="Ceiling on <h^2> proxy for wave_drag_form='roughness_proxy'",
        units='m^2',
        required=False,
        default=25000.0,
    )

    wave_drag_file = Str(
        'wave_drag_file',
        doc='Reserved for PR-14 (MOM6 BT_WAVE_DRAG_FILE); unused today',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    wave_drag_var = Str(
        'wave_drag_var',
        doc='Reserved for PR-14 (MOM6 BT_WAVE_DRAG_VAR); unused today',
        units='',
        required=False,
        default='rH',
        max_len=64,
    )

    bt_halo = Int(
        'bt_halo',
        doc='Wide-halo BT march-in width (-1 = auto, the default: on more than one rank the widest of 8 / 4 / 2 that the tile and n_inner allow, 0 on one rank, on a tile too small, when n_inner is too small to gain, and for every configuration with no bitwise-proven wide-halo case: sponge / clamped / nested / inflow / discharge edges, Orlanski radiation, open-edge nudging or reservoirs, map-driven sponge, ice-shelf cavity (dyn or melt), wet/dry, Chapman edges, use_cont_type, upstream_h_face, inhalo_march, dtbt_reset_period >= 0; one rank-0 log line names the reason; 0 = explicit off). > 0: verified bitwise equal to the one-rank bt_halo = 0 run on walls, periodic, Flather (legacy and full) and tidal edges, land (incl. land meeting an open edge), lon-lat and supergrid metrics, porous barriers, z-level closed faces, body tides, scalar SAL, surface-pressure loading, wave and substep drag, the viscous-remnant chain, sea ice and the tripolar north fold (px = 1 and the owner-routed px > 1 fold); the wide exchanges are packed (one message per neighbour per direction pass, cadence nghost + W - 2 substeps, W = bt_halo rounded down to even). An explicit value is always honoured; it is refused with wet/dry, use_cont_type, upstream_h_face, Chapman edges, the ice-shelf cavity, inhalo_march, dtbt_reset_period >= 0 and a tile narrower than nghost + W (one cell more across the fold)',
        units='',
        required=False,
        default=-1,
        has_min=True,
        vmin=-1,
    )

    inhalo_march = Bool(
        'inhalo_march',
        doc='EXPERIMENTAL: in-halo BT march -- exchange the fast-loop ghost bands once per (nghost-1) substeps inside the existing halo; N ranks bitwise == 1 rank; exclusive with bt_halo > 0, wet/dry, use_cont_type, upstream_h_face, tides, psurf',
        units='',
        required=False,
        default=False,
    )

    inhalo_stride = Int(
        'inhalo_stride',
        doc='Substeps per ghost exchange under inhalo_march (0 = derive nghost-1; refused above nghost-1, which breaks the bitwise contract)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )


class OceanDebug(Group):
    """`[ocean.debug]` -- Forensic probes for the ocean dyn-core (all heavy, all default off)."""

    _group = 'ocean_debug'
    _table = 'ocean.debug'

    budget = Bool(
        'budget',
        doc='Per-stage BT power-budget probe (BUDGET rows)',
        units='',
        required=False,
        default=False,
    )

    ke_attr = Bool(
        'ke_attr',
        doc='Per-segment layer-KE attribution meter (KE_ATTR rows)',
        units='',
        required=False,
        default=False,
    )

    ke_attr_start_step = Int(
        'ke_attr_start_step',
        doc='First outer step the KE meter samples (0 = from start)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    ke_attr_end_step = Int(
        'ke_attr_end_step',
        doc='Last outer step the KE meter samples (0 = unbounded)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    chksum = Bool(
        'chksum',
        doc='MOM6-style per-phase field checksums (CHKSUM rows) + HOTFACE argmax-face anatomy at the tendency seams',
        units='',
        required=False,
        default=False,
    )

    chksum_start_step = Int(
        'chksum_start_step',
        doc='First outer step the chksum probe samples (0 = from start)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    chksum_end_step = Int(
        'chksum_end_step',
        doc='Last outer step the chksum probe samples (0 = unbounded)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    chksum_interior = Bool(
        'chksum_interior',
        doc='Reduce over physical cells only, making `bits` a valid 1-rank-vs-N-rank gate',
        units='',
        required=False,
        default=False,
    )


class OceanMpi(Group):
    """`[ocean.mpi]` -- Multi-rank MPI debug/tuning controls."""

    _group = 'ocean_mpi'
    _table = 'ocean.mpi'

    poison_ghosts = Bool(
        'poison_ghosts',
        doc='Sentinel-NaN the exchange-covered ghost bands at each outer-step start; unexchanged-ghost consumption becomes a loud NaN. Default off = bit-identical.',
        units='',
        required=False,
        default=False,
    )


class OceanWetdry(Group):
    """`[ocean.wetdry]` -- Dynamic wetting/drying for the split-explicit barotropic substep."""

    _group = 'ocean_wetdry'
    _table = 'ocean.wetdry'

    enable = Bool(
        'enable',
        doc='Dynamic wet/dry: upwind BT face thickness + positive-definite outflow limiter + bed-blocking momentum gate',
        units='',
        required=False,
        default=False,
    )

    dry_depth = Real(
        'dry_depth',
        doc='Total-depth dry threshold',
        units='m',
        required=False,
        default=0.05,
        has_min=True,
        vmin=0.0,
    )

    rewet_depth = Real(
        'rewet_depth',
        doc='Hysteresis re-wet threshold (must exceed dry_depth)',
        units='m',
        required=False,
        default=0.1,
        has_min=True,
        vmin=0.0,
    )

    land_margin = Real(
        'land_margin',
        doc='Static-land headroom above rest MSL (intertidal cutoff)',
        units='m',
        required=False,
        default=5.0,
        has_min=True,
        vmin=0.0,
    )

    heat_full_depth = Real(
        'heat_full_depth',
        doc='Below this total depth the surface heat flux ramps down linearly to zero, so thin water warms or cools no faster than a column of this depth (0 = off; must exceed dry_depth; refused with sea ice)',
        units='m',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )


class OceanPgf(Group):
    """`[ocean.pgf]` -- Pressure-gradient-force kernel selector + knobs."""

    _group = 'ocean_pgf'
    _table = 'ocean.pgf'

    form = Enum(
        'form',
        doc='PGF kernel variant',
        units='',
        required=False,
        default='mont',
        allowed=('mont', 'montgomery', 'fv_lite', 'fv_wright', 'gprime', 'fv_mom6'),
    )

    gprime_gfs = Real(
        'gprime_gfs',
        doc='Free-surface gravity for the gprime PGF',
        units='m/s^2',
        required=False,
        default=9.81,
    )

    gprime_gint = Real(
        'gprime_gint',
        doc='Internal-interface reduced gravity (gprime PGF)',
        units='m/s^2',
        required=False,
        default=0.0098,
    )

    gfs_scale = Real(
        'gfs_scale',
        doc='Free-surface gravity scaling (FV_MOM6, MOM6 GFS_scale)',
        units='',
        required=False,
        default=1.0,
    )

    maxvel = Real(
        'maxvel',
        doc='Velocity-truncation clamp (0 = disabled)',
        units='m/s',
        required=False,
        default=0.0,
    )

    cfl_trunc = Real(
        'cfl_trunc',
        doc='Advective-CFL velocity truncation threshold (0 = disabled)',
        units='',
        required=False,
        default=0.0,
    )

    mass_weight = Bool(
        'mass_weight',
        doc='FV_MOM6 shelf-break hWght mass-weighting at unequal-depth faces',
        units='',
        required=False,
        default=False,
    )

    reconstruct_for_pressure = Bool(
        'reconstruct_for_pressure',
        doc='FV_MOM6 in-layer PLM/PPM T/S reconstruction for the density integral',
        units='',
        required=False,
        default=False,
    )

    recon_scheme = Int(
        'recon_scheme',
        doc='In-layer reconstruction scheme: 1=PLM, 2=PPM',
        units='',
        required=False,
        default=1,
        has_min=True,
        vmin=1,
        has_max=True,
        vmax=2,
    )

    insitu_density = Bool(
        'insitu_density',
        doc='FV_MOM6 constant-by-layer density at its in-situ pressure (MOM6 PCM parity); false = legacy potential density at [ocean.eos] p_ref. Inert for the linear EOS',
        units='',
        required=False,
        default=True,
    )

    linear_eos_exact_face = Bool(
        'linear_eos_exact_face',
        doc='FV_MOM6 with the linear EOS: exact along-face integral of the layer pressure increment (MOM6 parity); false = average of the two columns',
        units='',
        required=False,
        default=False,
    )

    p_top_in_bc = Bool(
        'p_top_in_bc',
        doc='FV_MOM6: add the top-of-column load ms%p_top to the pressure-stack surface boundary condition pa(nz+1) = rho_ref*g*eta + p_top',
        units='',
        required=False,
        default=False,
    )


class OceanEos(Group):
    """`[ocean.eos]` -- Equation-of-state variant selector, liquidus set + reference pressure."""

    _group = 'ocean_eos'
    _table = 'ocean.eos'

    eos = Enum(
        'eos',
        doc='Equation-of-state variant',
        units='',
        required=False,
        default='linear',
        allowed=('linear', 'wright', 'roquet_spv', 'roquet_rho', 'teos10'),
    )

    tfreeze_set = Enum(
        'tfreeze_set',
        doc="Named liquidus coefficient set for eos_freezing_point (T_f = l1*S + l2 + l3*p): 'seaice' = SIS2/MOM6 (-0.054, 0, -7.53e-8), 'isomip' = ISOMIP+ (-0.0573, 0.0832, -7.53e-8)",
        units='',
        required=False,
        default='seaice',
        allowed=('seaice', 'isomip'),
    )

    ts_convention = Enum(
        'ts_convention',
        doc="Meaning of the T/S tracers: 'pot_prac' = potential temperature + practical salinity (default); 'cons_abs' = TEOS-10 Conservative Temperature + Absolute Salinity (roquet_rho/roquet_spv only)",
        units='',
        required=False,
        default='pot_prac',
        allowed=('pot_prac', 'cons_abs'),
    )

    tfreeze_form = Enum(
        'tfreeze_form',
        doc="Liquidus form: 'linear' (tfreeze_set coefficients, default) or 'teos_poly' (TEOS-10 CT_freezing_poly(SA,p); needs ts_convention='cons_abs')",
        units='',
        required=False,
        default='linear',
        allowed=('linear', 'teos_poly'),
    )

    tfreeze_sat_frac = Real(
        'tfreeze_sat_frac',
        doc='Air-saturation fraction of the TEOS-10 polynomial liquidus (0 = no dissolved air; ACCESS-OM3 parity)',
        units='',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
        has_max=True,
        vmax=1.0,
    )

    c_p = Real(
        'c_p',
        doc='Seawater heat capacity for ocean heat-flux <-> temperature conversion (MOM6 C_P); 3992 (OM3) by default under both ts_conventions, TEOS-10 cp0 = 3991.86795711963',
        units='J kg-1 K-1',
        required=False,
        default=3992.0,
        has_min=True,
        vmin=3000.0,
        has_max=True,
        vmax=4500.0,
    )

    p_ref = Real(
        'p_ref',
        doc='Reference pressure for the potential density ms%rho_layer (horizontally uniform by design; 0 => surface density)',
        units='Pa',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )


class OceanBdrag(Group):
    """`[ocean.bdrag]` -- Bottom-drag selector + coefficients."""

    _group = 'ocean_bdrag'
    _table = 'ocean.bdrag'

    form = Enum(
        'form',
        doc='Bottom-drag variant',
        units='',
        required=False,
        default='quadratic',
        allowed=('quadratic', 'linear'),
    )

    cd = Real(
        'cd',
        doc='Quadratic drag coefficient (0 disables)',
        units='',
        required=False,
        default=0.0,
    )

    r = Real(
        'r',
        doc='Linear Rayleigh coefficient (0 disables)',
        units='1/s',
        required=False,
        default=0.0,
    )

    hbbl = Real(
        'hbbl',
        doc='BBL thickness for distributed drag (0 = bed-only)',
        units='m',
        required=False,
        default=0.0,
    )

    bg_vel = Real(
        'bg_vel',
        doc='Background velocity floor for distributed drag',
        units='m/s',
        required=False,
        default=0.0,
    )

    bbl_thick_min = Real(
        'bbl_thick_min',
        doc='Minimum effective BBL thickness',
        units='m',
        required=False,
        default=0.0,
    )

    bed_factor = Real(
        'bed_factor',
        doc='Multiplier on the bed-layer drag tendency only',
        units='',
        required=False,
        default=1.0,
    )

    channel_drag = Bool(
        'channel_drag',
        doc='Enable per-layer lateral side-wall (channel) Rayleigh drag',
        units='',
        required=False,
        default=False,
    )

    cdrag_side = Real(
        'cdrag_side',
        doc='Side-wall drag coefficient (0 disables channel drag)',
        units='',
        required=False,
        default=0.0,
    )

    implicit = Bool(
        'implicit',
        doc='Backward-Euler implicit drag (stable for thin bottom layers)',
        units='',
        required=False,
        default=False,
    )


class OceanTdrag(Group):
    """`[ocean.tdrag]` -- Ice-shelf top-drag selector + coefficients (mirror of [ocean.bdrag])."""

    _group = 'ocean_tdrag'
    _table = 'ocean.tdrag'

    enable = Bool(
        'enable',
        doc='Enable the ice-shelf top drag (requires [ocean.cavity_dyn] enable)',
        units='',
        required=False,
        default=False,
    )

    form = Enum(
        'form',
        doc='Top-drag variant',
        units='',
        required=False,
        default='quadratic',
        allowed=('quadratic', 'linear'),
    )

    cd = Real(
        'cd',
        doc='Quadratic top-drag coefficient (0 disables); must equal [ocean.cavity_melt] cdrag_top when melt is on',
        units='',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    r = Real(
        'r',
        doc='Linear Rayleigh top-drag coefficient (0 disables)',
        units='1/s',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    htbl = Real(
        'htbl',
        doc='Top-boundary-layer thickness for distributed drag (0 = layer-nz only)',
        units='m',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    bg_vel = Real(
        'bg_vel',
        doc='Background velocity floor in the quadratic top-drag speed',
        units='m/s',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    tbl_thick_min = Real(
        'tbl_thick_min',
        doc='Minimum effective TBL thickness (0 = fall back to h_min)',
        units='m',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    implicit = Bool(
        'implicit',
        doc='Backward-Euler top drag inside the drag kernel (stable for thin top layers)',
        units='',
        required=False,
        default=False,
    )


class OceanHdiff(Group):
    """`[ocean.hdiff]` -- Along-coordinate (not neutral) constant-coefficient tracer diffusion."""

    _group = 'ocean_hdiff'
    _table = 'ocean.hdiff'

    kappa_h = Real(
        'kappa_h',
        doc="Horizontal tracer diffusivity, along the model coordinate (0 disables; ocean path only — coastal's equivalent knob is top-level hdiff_kappa)",
        units='m^2/s',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )


class OceanHvisc(Group):
    """`[ocean.hvisc]` -- Lateral-viscosity closure + coefficients."""

    _group = 'ocean_hvisc'
    _table = 'ocean.hvisc'

    lateral_closure = Enum(
        'lateral_closure',
        doc='Lateral-mixing closure tag',
        units='',
        required=False,
        default='none',
        allowed=('none', 'leith', 'smagorinsky', 'smag', 'biharmonic', 'leith_biharm'),
    )

    c_smag = Real(
        'c_smag',
        doc='Smagorinsky coefficient',
        units='',
        required=False,
        default=0.15,
    )

    c_leith = Real('c_leith', doc='Leith coefficient', units='', required=False, default=1.0)

    kh_vel_scale = Real(
        'kh_vel_scale',
        doc='Velocity scale for the resolution viscosity floor',
        units='m/s',
        required=False,
        default=0.0,
    )

    ah_bg = Real(
        'ah_bg',
        doc='Background harmonic viscosity (<0 = derive)',
        units='m^2/s',
        required=False,
        default=-1.0,
    )

    ah_max = Real(
        'ah_max',
        doc='Cap on per-face harmonic viscosity',
        units='m^2/s',
        required=False,
        default=10000.0,
    )

    smag_ah = Bool(
        'smag_ah',
        doc='Flow-aware biharmonic viscosity (MOM6 SMAGORINSKY_AH)',
        units='',
        required=False,
        default=False,
    )

    smag_bi_const = Real(
        'smag_bi_const',
        doc='Biharmonic Smagorinsky constant (MOM6 SMAG_BI_CONST)',
        units='',
        required=False,
        default=0.06,
    )

    c_leith_bi = Real(
        'c_leith_bi',
        doc='Biharmonic Leith constant (MOM6 LEITH_BI_CONST)',
        units='',
        required=False,
        default=0.0,
    )

    nu_4_bg = Real(
        'nu_4_bg',
        doc='Background biharmonic viscosity floor',
        units='m^4/s',
        required=False,
        default=0.0,
    )

    nu_4_max = Real(
        'nu_4_max',
        doc='Cap on per-face biharmonic viscosity',
        units='m^4/s',
        required=False,
        default=1000000000000.0,
    )

    nu_h = Real(
        'nu_h',
        doc='Constant horizontal eddy viscosity',
        units='m^2/s',
        required=False,
        default=0.0,
    )

    nu_4 = Real(
        'nu_4',
        doc='Constant biharmonic eddy viscosity (a floor under smag_ah / leith_biharm)',
        units='m^4/s',
        required=False,
        default=0.0,
    )

    no_slip = Bool(
        'no_slip',
        doc='Coastal lateral BC: false=free-slip (×wet_q), true=no-slip (×(2-wet_q))',
        units='',
        required=False,
        default=False,
    )

    stress_tensor = Bool(
        'stress_tensor',
        doc='MOM6 thickness-weighted stress-div operator + per-cell CFL + coast-mask',
        units='',
        required=False,
        default=False,
    )

    bound_coef = Real(
        'bound_coef',
        doc='Per-cell viscosity-CFL safety coefficient (MOM6 HORVISC_BOUND_COEF)',
        units='',
        required=False,
        default=0.8,
    )

    bound_kh = Bool(
        'bound_kh',
        doc='Per-face harmonic viscosity CFL clamp on the velocity-Laplacian paths (MOM6 BOUND_KH)',
        units='',
        required=False,
        default=False,
    )

    resoln_scaled_visc = Bool(
        'resoln_scaled_visc',
        doc='Scale dynamic LAPLACIAN viscosity (Leith/Smag_KH A_h, not biharmonic) by VarMix Res_fn (MOM6 RESOLN_SCALED_KH)',
        units='',
        required=False,
        default=False,
    )

    kh_vel_scale_live = Real(
        'kh_vel_scale_live',
        doc='Live velocity-scale viscosity Kh=U*dx*abs(u) (0=off; distinct from kh_vel_scale floor)',
        units='m/s',
        required=False,
        default=0.0,
    )

    kh_sin_lat = Real(
        'kh_sin_lat',
        doc='Latitude Laplacian viscosity floor kh_sin_lat*abs(sin(lat))^kh_pwr_of_sine (0=off; MOM6 KH_SIN_LAT)',
        units='m^2/s',
        required=False,
        default=0.0,
    )

    kh_pwr_of_sine = Real(
        'kh_pwr_of_sine',
        doc='Exponent of abs(sin(lat)) in the kh_sin_lat floor (MOM6 KH_PWR_OF_SINE)',
        units='',
        required=False,
        default=4.0,
    )

    bound_thin_layer = Bool(
        'bound_thin_layer',
        doc='stress_tensor: thin-layer ratio on Kh bound + harmonic corner thickness + T-masked h_u/h_v',
        units='',
        required=False,
        default=False,
    )

    biharm_stress = Bool(
        'biharm_stress',
        doc='stress_tensor: biharmonic inside the stress tensor with the joint Laplacian+biharmonic bound',
        units='',
        required=False,
        default=False,
    )

    kh_bg_at_points = Bool(
        'kh_bg_at_points',
        doc='stress_tensor: Laplacian floor (vel-scale, sin-lat) built AT T and corner points',
        units='',
        required=False,
        default=False,
    )

    ah_vel_scale = Real(
        'ah_vel_scale',
        doc='Biharmonic velocity-scale floor Ah>=U*Delta^3 under smag_ah (0=off; MOM6 AH_VEL_SCALE)',
        units='m/s',
        required=False,
        default=0.0,
    )

    bound_coriolis_biharm = Bool(
        'bound_coriolis_biharm',
        doc='Coriolis bound on the Smagorinsky biharmonic (needs smag_ah; MOM6 BOUND_CORIOLIS_BIHARM)',
        units='',
        required=False,
        default=False,
    )

    bound_coriolis_vel = Real(
        'bound_coriolis_vel',
        doc='Velocity scale of the bound_coriolis_biharm term (MOM6 BOUND_CORIOLIS_VEL)',
        units='m/s',
        required=False,
        default=6.0,
    )

    kh_aniso = Real(
        'kh_aniso',
        doc='Anisotropic Laplacian viscosity magnitude (MOM6 KH_ANISO; stress_tensor path only)',
        units='m^2/s',
        required=False,
        default=0.0,
    )

    aniso_mode = Int(
        'aniso_mode',
        doc='Anisotropy direction mode (0=grid-relative aniso_dir; MOM6 ANISOTROPIC_MODE)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    aniso_dir = RealArray(
        'aniso_dir',
        doc='Anisotropy direction (n1,n2) in grid i,j components (MOM6 ANISO_GRID_DIR)',
        units='',
        required=False,
        default=(1.0, 0.0),
        size=2,
    )


class OceanVmix(Group):
    """`[ocean.vmix]` -- Vertical-mixing module switches + knobs."""

    _group = 'ocean_vmix'
    _table = 'ocean.vmix'

    use_closure = Bool(
        'use_closure',
        doc='Master switch for the interior closure (PP81 or interior_closure) and its contributors',
        units='',
        required=False,
        default=True,
    )

    interior_closure = Enum(
        'interior_closure',
        doc='Interior closure under use_closure: pp81 (default), or none (background + other schemes only)',
        units='',
        required=False,
        default='pp81',
        allowed=('pp81', 'none'),
    )

    use_kpp = Bool(
        'use_kpp',
        doc='KPP surface-boundary-layer overlay (needs use_closure)',
        units='',
        required=False,
        default=True,
    )

    direct_stress = Bool(
        'direct_stress',
        doc='Spread wind stress over hmix_stress (MOM6 DIRECT_STRESS)',
        units='',
        required=False,
        default=False,
    )

    hmix_stress = Real(
        'hmix_stress',
        doc='Surface-slab thickness for direct_stress',
        units='m',
        required=False,
        default=20.0,
    )

    kv_ml_invz2 = Real(
        'kv_ml_invz2',
        doc='Near-surface 1/(z hmix)^2 viscosity (MOM6 KV_ML_INVZ2)',
        units='m^2/s',
        required=False,
        default=0.0,
    )

    hmix_fixed = Real(
        'hmix_fixed',
        doc='Mixed-layer thickness for the KV_ML_INVZ2 profile',
        units='m',
        required=False,
        default=20.0,
    )

    harmonic_visc = Bool(
        'harmonic_visc',
        doc='Harmonic-mean face thickness in vdiff (MOM6 HARMONIC_VISC)',
        units='',
        required=False,
        default=False,
    )

    dt_therm_ratio = Int(
        'dt_therm_ratio',
        doc='Thermo step runs at ratio*dt_dyn (MOM6 DT_THERM)',
        units='',
        required=False,
        default=1,
        has_min=True,
        vmin=1,
    )

    diabatic_first = Bool(
        'diabatic_first',
        doc='Thermo step + ALE remap lead (T) or close (F, OM3) each dt_therm interval (MOM6 DIABATIC_FIRST)',
        units='',
        required=False,
        default=True,
    )

    dt_tracer_advect_ratio = Int(
        'dt_tracer_advect_ratio',
        doc='Horizontal tracer advect runs at ratio*dt_dyn (MOM6 DT_TRACER_ADVECT)',
        units='',
        required=False,
        default=1,
        has_min=True,
        vmin=1,
    )

    drain_tracer_batch = Int(
        'drain_tracer_batch',
        doc='Batched ppm_h3 window drain: tracers per flux/update launch (memory grows with it; bitwise for any value)',
        units='',
        required=False,
        default=8,
        has_min=True,
        vmin=1,
        has_max=True,
        vmax=64,
    )

    tracer_advection_scheme = Enum(
        'tracer_advection_scheme',
        doc='Horizontal tracer-advection scheme (ocean, every-step and windowed drain): ppm, ppm_h3',
        units='',
        required=False,
        default='ppm',
        allowed=('ppm', 'ppm_h3'),
    )

    tracer_recon = Enum(
        'tracer_recon',
        doc='Windowed tracer-advect drain face reconstruction (ocean): ppm, weno5, weno7, weno9',
        units='',
        required=False,
        default='ppm',
        allowed=('ppm', 'weno5', 'weno7', 'weno9'),
    )

    kv_max = Real(
        'kv_max',
        doc='Assembly ceiling on kv; huge=off (MOM6 Kd_max momentum)',
        units='m^2/s',
        required=False,
        default=1.7976931348623157e+308,
    )

    kd_max = Real(
        'kd_max',
        doc='Assembly ceiling on kt/ks; huge=off (MOM6 Kd_max)',
        units='m^2/s',
        required=False,
        default=1.7976931348623157e+308,
    )

    kd_smooth_iterations = Int(
        'kd_smooth_iterations',
        doc='1-2-1 smoothing passes on kv/kt (MOM6 Kd_smooth)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    vmix_guard = Bool(
        'vmix_guard',
        doc='Debug-gated negative/NaN diffusivity guard (assembly)',
        units='',
        required=False,
        default=False,
    )

    bkgnd_profile = Bool(
        'bkgnd_profile',
        doc='Bryan-Lewis depth-varying background diffusivity',
        units='',
        required=False,
        default=False,
    )

    bkgnd_kd_sfc = Real(
        'bkgnd_kd_sfc',
        doc='Bryan-Lewis surface-asymptote background Kd',
        units='m^2/s',
        required=False,
        default=1e-05,
    )

    bkgnd_kd_deep = Real(
        'bkgnd_kd_deep',
        doc='Bryan-Lewis deep-asymptote background Kd',
        units='m^2/s',
        required=False,
        default=0.00013,
    )

    bkgnd_z0 = Real(
        'bkgnd_z0',
        doc='Bryan-Lewis transition-centre depth',
        units='m',
        required=False,
        default=2500.0,
    )

    bkgnd_delta = Real(
        'bkgnd_delta',
        doc='Bryan-Lewis transition half-width',
        units='m',
        required=False,
        default=222.0,
        has_min=True,
        vmin=1e-06,
    )

    bkgnd_prandtl = Real(
        'bkgnd_prandtl',
        doc='Background Prandtl number: kv floor = prandtl*Kd_bg + kv_bg; -1 (exact) off, 0 refused',
        units='',
        required=False,
        default=-1.0,
        has_min=True,
        vmin=-1.0,
    )

    bkgnd_henyey = Bool(
        'bkgnd_henyey',
        doc='Henyey IGW latitude factor on the scalar background (excludes bkgnd_profile; needs a non-cartesian grid)',
        units='',
        required=False,
        default=False,
    )

    bkgnd_kd_min = Real(
        'bkgnd_kd_min',
        doc='Minimum background Kd under the Henyey scaling (negative = 0.01*kt_bg)',
        units='m^2/s',
        required=False,
        default=-1.0,
    )

    bkgnd_henyey_n0_2omega = Real(
        'bkgnd_henyey_n0_2omega',
        doc='Henyey N0/(2*Omega) reference stratification ratio',
        units='',
        required=False,
        default=20.0,
        has_min=True,
        vmin=1.0,
    )

    bkgnd_henyey_max_lat = Real(
        'bkgnd_henyey_max_lat',
        doc='Latitude poleward of which the Henyey factor floors',
        units='degN',
        required=False,
        default=95.0,
        has_min=True,
        vmin=0.0,
    )

    pp81_nu0 = Real(
        'pp81_nu0',
        doc='PP81 Richardson-dependent viscosity scale',
        units='m^2/s',
        required=False,
        default=0.01,
        has_min=True,
        vmin=0.0,
    )

    pp81_nu_bg = Real(
        'pp81_nu_bg',
        doc='PP81 background viscosity (also seeds vmix%kv_bg)',
        units='m^2/s',
        required=False,
        default=0.0001,
        has_min=True,
        vmin=0.0,
    )

    pp81_kappa_bg = Real(
        'pp81_kappa_bg',
        doc='PP81 background diffusivity (also seeds vmix%kt_bg/ks_bg)',
        units='m^2/s',
        required=False,
        default=1e-05,
        has_min=True,
        vmin=0.0,
    )

    pp81_alpha = Real(
        'pp81_alpha',
        doc='PP81 Richardson-number scaling coefficient (paper value 5)',
        units='',
        required=False,
        default=5.0,
        has_min=True,
        vmin=1e-12,
    )

    shear2_floor = Real(
        'shear2_floor',
        doc='Floor on abs(du/dz)^2+abs(dv/dz)^2 in the PP81 Ri denominator',
        units='1/s^2',
        required=False,
        default=1e-10,
        has_min=True,
        vmin=1e-30,
    )

    kpp_ri_crit = Real(
        'kpp_ri_crit',
        doc='Critical bulk Richardson number for KPP BL-depth',
        units='',
        required=False,
        default=0.3,
        has_min=True,
        vmin=1e-12,
    )

    kpp_cs_nonlocal = Real(
        'kpp_cs_nonlocal',
        doc='KPP non-local (counter-gradient) transport coefficient C_s',
        units='',
        required=False,
        default=6.3,
        has_min=True,
        vmin=0.0,
    )

    kpp_c_vt2 = Real(
        'kpp_c_vt2',
        doc='KPP unresolved-turbulence V_t^2 coefficient (0 disables V_t^2)',
        units='',
        required=False,
        default=1.8,
        has_min=True,
        vmin=0.0,
    )

    buoyancy_coeffs = Enum(
        'buoyancy_coeffs',
        doc='Source of alpha/beta for KPP B_0 + double diffusion: constant (scalar [ocean.ic] pair), or eos (active EOS derivatives)',
        units='',
        required=False,
        default='constant',
        allowed=('constant', 'eos'),
    )


class OceanVdiff(Group):
    """`[ocean.vdiff]` -- Backward-Euler vertical-friction solver knobs."""

    _group = 'ocean_vdiff'
    _table = 'ocean.vdiff'

    implicit_stress = Bool(
        'implicit_stress',
        doc='Fold wind stress into the vdiff surface (k=nz) RHS',
        units='',
        required=False,
        default=False,
    )

    accel_visc_rem = Bool(
        'accel_visc_rem',
        doc='RETIRED (refused when set)',
        units='',
        required=False,
        default=False,
        dead_on_ocean_path="RETIRED -- PR-3's audit found no MOM6 state-update equivalent: btstep_layer_accel applies the depth-mean barotropic acceleration uniformly across every layer, no visc_rem weight. Setting it true is a fail-loud configure error (validate_config). The real MOM6 visc_rem*velocity mechanisms are [ocean.bt] renorm_visc_rem and rescale_strong_drag.",
    )

    implicit_drag = Bool(
        'implicit_drag',
        doc='Fold bottom drag into the vdiff bed (k=1) diagonal',
        units='',
        required=False,
        default=False,
    )

    implicit_top_drag = Bool(
        'implicit_top_drag',
        doc='Fold the ice-shelf top drag into the vdiff surface (k=nz) diagonal, masking the wind RHS under cover',
        units='',
        required=False,
        default=False,
    )

    hvel_mom6 = Bool(
        'hvel_mom6',
        doc='MOM6 HARMONIC_VISC parity: harmonic momentum face thickness with the near-bed upwind blend, and arithmetic h_shear. Suppresses grounded-sliver momentum as MOM6 does',
        units='',
        required=False,
        default=True,
    )

    hvel_harmonic = Bool(
        'hvel_harmonic',
        doc='MOM6 HARMONIC_VISC for the hvel_mom6 face thickness: false = MOM6 default (arithmetic + z_clear near-bed harmonic blend), true = harmonic + near-bed upwind-arithmetic blend',
        units='',
        required=False,
        default=False,
    )

    hbbl_visc = Real(
        'hbbl_visc',
        doc="Bottom-layer scale for the hvel_mom6 botfn blend without the BBL glue, and the glue's HBBL when ocean_bdrag hbbl = 0 (MOM6 HBBL)",
        units='m',
        required=False,
        default=10.0,
    )

    bbl_glue = Bool(
        'bbl_glue',
        doc='MOM6 BOTTOMDRAGLAW: per-face set_viscous_BBL kv_bbl/bbl_thick from the ocean_bdrag law (quadratic or linear); kv_bbl botfn glue at near-bed interfaces + piston bed row replace the bed drag apply. Requires hvel_mom6',
        units='',
        required=False,
        default=True,
    )

    bbl_piston = Real(
        'bbl_piston',
        doc='Historical constant BBL piston u* (hand-built slots only; a configured glue takes its drag from ocean_bdrag)',
        units='m/s',
        required=False,
        default=0.0003,
        has_min=True,
        vmin=0.0,
    )

    hvel_upwind = Bool(
        'hvel_upwind',
        doc='Near-bed upwind blend in the hvel_mom6 thickness build (false = pure harmonic; the u-sign blend flip-flops on roundoff at rest and collapses the BBL glue, PGF_BUG.md par.9.8)',
        units='',
        required=False,
        default=True,
    )


class OceanContinuity(Group):
    """`[ocean.continuity]` -- Continuity-PPM positivity controls."""

    _group = 'ocean_continuity'
    _table = 'ocean.continuity'

    h_min = Real(
        'h_min',
        doc='PPM positivity-limiter thickness floor',
        units='m',
        required=False,
        default=1e-06,
    )

    ppm_limit_pos = Bool(
        'ppm_limit_pos',
        doc='Positivity-preserving PPM face limiter (MOM6 PPM_limit_pos)',
        units='',
        required=False,
        default=False,
    )

    vol_cfl = Bool(
        'vol_cfl',
        doc='Swept-volume continuity-PPM face thickness (MOM6 vol_CFL)',
        units='',
        required=False,
        default=False,
    )

    positive_definite = Bool(
        'positive_definite',
        doc='Positive-definite split continuity (h>=h_lim, zero mass created; reconstruction floor + per-donor outflux limiter)',
        units='',
        required=False,
        default=False,
    )

    renorm_consistent_flux = Bool(
        'renorm_consistent_flux',
        doc='uhbt renormalisation: continuous flux for a layer whose upwind donor flips under the correction (MOM6 zonal_flux_adjust); fixes the wrong-sign transport at thickness jumps',
        units='',
        required=False,
        default=True,
    )


class OceanIsopycnal(Group):
    """`[ocean.isopycnal]` -- Lagrangian grounding-stability controls."""

    _group = 'ocean_isopycnal'
    _table = 'ocean.isopycnal'

    angstrom_h = Real(
        'angstrom_h',
        doc='Minimum-thickness floor on the Lagrangian continuity h-update (MOM6 Angstrom_H analogue)',
        units='m',
        required=False,
        default=0.0,
    )

    reset_vanished_u = Bool(
        'reset_vanished_u',
        doc='Zero face velocity when layer vanished on both adjacent cells',
        units='',
        required=False,
        default=False,
    )

    cfl_ignore_vanished = Bool(
        'cfl_ignore_vanished',
        doc='Exclude vanished layers from MaxCFL / panic / CFL truncation',
        units='',
        required=False,
        default=False,
    )

    pgf_skip_nonoverlap = Bool(
        'pgf_skip_nonoverlap',
        doc="Zero the face PGF where a grounded layer's z-extents do not overlap across the face AND the layer is at the floor (<= 2*max(angstrom_h, H_VANISHED)) on one side (VCOORD_LAGRANGIAN only, mont / fv_lite / fv_wright / fv_mom6; default ON — kills the spurious at-rest grounded-layer pressure gradient)",
        units='',
        required=False,
        default=True,
    )

    conservative_floor = Bool(
        'conservative_floor',
        doc='Conservative min-thickness borrow (replaces the injecting angstrom_h floor)',
        units='',
        required=False,
        default=False,
    )

    check_h_positive = Bool(
        'check_h_positive',
        doc='DEBUG: abort on the first negative h_layer, naming the stage + (i,j,k)',
        units='',
        required=False,
        default=False,
    )


class OceanTopo(Group):
    """`[ocean.topo]` -- Basin geometry + surface forcing + Coriolis tilt."""

    _group = 'ocean_topo'
    _table = 'ocean.topo'

    topo_config = Enum(
        'topo_config',
        doc='Bathymetry profile selector',
        units='',
        required=False,
        default='flat',
        allowed=('flat', 'spoon', 'seamount', 'neverworld2', 'benchmark', 'island', 'double_drake', 'isomip_plus', 'file'),
    )

    max_depth = Real(
        'max_depth',
        doc='Basin maximum depth',
        units='m',
        required=False,
        default=2000.0,
    )

    edge_depth = Real(
        'edge_depth',
        doc='Spoon-bathymetry edge depth',
        units='m',
        required=False,
        default=100.0,
    )

    slope_scale = Real(
        'slope_scale',
        doc='Spoon-bathymetry exponential decay scale',
        units='m',
        required=False,
        default=400000.0,
    )

    nl_continent_amp = Real(
        'nl_continent_amp',
        doc='Neverworld2 continent amplitude (1=full continents, 0=aquaplanet+channel)',
        units='nondim',
        required=False,
        default=1.0,
        has_min=True,
        vmin=0.0,
    )

    nl_roughness_amp = Real(
        'nl_roughness_amp',
        doc='Neverworld2 bathymetry roughness amplitude',
        units='nondim',
        required=False,
        default=0.05,
        has_min=True,
        vmin=0.0,
    )

    nl_min_depth = Real(
        'nl_min_depth',
        doc='Neverworld2 minimum-depth floor (MOM6 MINIMUM_DEPTH analogue)',
        units='m',
        required=False,
        default=500.0,
        has_min=True,
        vmin=0.0,
    )

    wind_config = Enum(
        'wind_config',
        doc='Surface wind-stress dispatch',
        units='',
        required=False,
        default='constant',
        allowed=('constant', '2gyre', 'neverworld2'),
    )

    taux_magnitude = Real(
        'taux_magnitude',
        doc='Peak zonal wind stress for wind_config=2gyre/neverworld2',
        units='Pa',
        required=False,
        default=0.1,
    )

    coriolis_beta = Real(
        'coriolis_beta',
        doc='Meridional gradient of f (0 = f-plane)',
        units='1/(s m)',
        required=False,
        default=0.0,
    )

    coriolis_y_ref = Real(
        'coriolis_y_ref',
        doc='Reference y where f = coriolis_f under beta-plane',
        units='m',
        required=False,
        default=0.0,
    )

    x_origin = Real(
        'x_origin',
        doc="Absolute x of the domain west edge, for topo_config='isomip_plus' (ISOMIP+ ocean box starts at the MISMIP+ x = 320 km)",
        units='m',
        required=False,
        default=0.0,
    )


class OceanIc(Group):
    """`[ocean.ic]` -- Initial-condition overlay + EOS reference state."""

    _group = 'ocean_ic'
    _table = 'ocean.ic'

    ic_config = Enum(
        'ic_config',
        doc='IC overlay tag',
        units='',
        required=False,
        default='',
        allowed=('', 'eady', 'geostrophic_adjustment', 'baroclinic_jet', 'balanced_vortex'),
    )

    alpha_T = Real(
        'alpha_T',
        doc='Linear-EOS thermal-expansion coefficient (DIMENSIONAL: multiply a fractional 1/degC coefficient by rho_0)',
        units='kg/m^3/degC',
        required=False,
        default=0.00017,
    )

    beta_S = Real(
        'beta_S',
        doc='Linear-EOS haline contraction coefficient (DIMENSIONAL: multiply a fractional 1/PSU coefficient by rho_0)',
        units='kg/m^3/PSU',
        required=False,
        default=0.00076,
        has_min=True,
        vmin=0.0,
    )

    T_ref = Real(
        'T_ref',
        doc='Linear-EOS reference temperature',
        units='degC',
        required=False,
        default=10.0,
        has_min=True,
        vmin=-273.15,
    )

    S_ref = Real(
        'S_ref',
        doc='Linear-EOS reference salinity',
        units='PSU',
        required=False,
        default=35.0,
        has_min=True,
        vmin=0.0,
    )

    rho_0 = Real(
        'rho_0',
        doc='Reference density for the linear EOS / Boussinesq PGF',
        units='kg/m^3',
        required=False,
        default=1035.0,
    )

    layer_rho_init = RealArray(
        'layer_rho_init',
        doc='Per-layer initial density (k=1 bed -> k=nz surface; -1 = EOS init)',
        units='kg/m^3',
        required=False,
        default=(-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0),
        size=64,
    )

    rho_lightest = Real(
        'rho_lightest',
        doc='Linear density-range IC: surface (lightest) layer density; -1 = off',
        units='kg/m^3',
        required=False,
        default=-1.0,
    )

    rho_range = Real(
        'rho_range',
        doc='Linear density-range IC: top-to-bottom density contrast (MOM6 DENSITY_RANGE)',
        units='kg/m^3',
        required=False,
        default=2.0,
    )

    eady_dT_dy = Real(
        'eady_dT_dy',
        doc='Eady IC meridional T gradient',
        units='degC/m',
        required=False,
        default=-2e-05,
    )

    eady_dT_dz = Real(
        'eady_dT_dz',
        doc='Eady IC vertical stratification',
        units='degC/m',
        required=False,
        default=0.01,
    )

    eady_T_ref = Real(
        'eady_T_ref',
        doc='Eady IC reference temperature at z=0,y=y_mid',
        units='degC',
        required=False,
        default=10.0,
    )

    eady_pert_amp = Real(
        'eady_pert_amp',
        doc='Eady IC symmetry-breaking perturbation amplitude',
        units='degC',
        required=False,
        default=0.001,
    )

    eady_pert_seed = Int(
        'eady_pert_seed',
        doc='RNG seed for the Eady IC perturbation',
        units='',
        required=False,
        default=12345,
    )

    perturb_temp_amp = Real(
        'perturb_temp_amp',
        doc='Cold-start temperature perturbation amplitude on wet live cells (global-index hash, decomposition independent; 0 = off)',
        units='K',
        required=False,
        default=0.0,
    )

    perturb_seed = Int(
        'perturb_seed',
        doc='Seed of the perturb_temp_amp hash',
        units='',
        required=False,
        default=0,
    )

    ga_eta_amp = Real(
        'ga_eta_amp',
        doc='Geostrophic-adjustment IC: SSH-bump amplitude',
        units='m',
        required=False,
        default=1.0,
    )

    ga_length_scale = Real(
        'ga_length_scale',
        doc='Geostrophic-adjustment IC: SSH-bump e-folding scale',
        units='m',
        required=False,
        default=50000.0,
    )

    ga_x_center = Real(
        'ga_x_center',
        doc='Geostrophic-adjustment IC: bump x-centre (<0 = auto)',
        units='m',
        required=False,
        default=-1.0,
    )

    ga_y_center = Real(
        'ga_y_center',
        doc='Geostrophic-adjustment IC: bump y-centre (<0 = auto)',
        units='m',
        required=False,
        default=-1.0,
    )

    jet_half_width = Real(
        'jet_half_width',
        doc='Baroclinic-jet IC: tanh jet half-width L',
        units='m',
        required=False,
        default=40000.0,
    )

    interface_amp = Real(
        'interface_amp',
        doc='Baroclinic-jet IC: interface displacement amplitude',
        units='m',
        required=False,
        default=200.0,
    )

    pert_amp_frac = Real(
        'pert_amp_frac',
        doc='Baroclinic-jet IC: meander amplitude as a fraction of interface_amp',
        units='',
        required=False,
        default=0.2,
    )

    pert_nx = Int(
        'pert_nx',
        doc='Baroclinic-jet IC: zonal perturbation wavenumber (integer)',
        units='',
        required=False,
        default=3,
    )

    upper_layer_rest = Real(
        'upper_layer_rest',
        doc='Baroclinic-jet IC: upper (surface) layer rest thickness H1',
        units='m',
        required=False,
        default=500.0,
    )

    vortex_x0 = Real(
        'vortex_x0',
        doc='Balanced-vortex IC: centre x (<0 = domain centre)',
        units='m',
        required=False,
        default=-1.0,
    )

    vortex_y0 = Real(
        'vortex_y0',
        doc='Balanced-vortex IC: centre y (<0 = domain centre)',
        units='m',
        required=False,
        default=-1.0,
    )

    vortex_radius = Real(
        'vortex_radius',
        doc='Balanced-vortex IC: Gaussian e-folding radius R (>= 3 dx)',
        units='m',
        required=False,
        default=50000.0,
    )

    vortex_hv = Real(
        'vortex_hv',
        doc='Balanced-vortex IC: vertical e-folding scale Hv from the surface',
        units='m',
        required=False,
        default=800.0,
    )

    vortex_dT = Real(
        'vortex_dT',
        doc='Balanced-vortex IC: peak surface temperature anomaly (+ warm core)',
        units='degC',
        required=False,
        default=1.0,
    )

    vortex_T_surf = Real(
        'vortex_T_surf',
        doc='Balanced-vortex IC: background temperature at z=0',
        units='degC',
        required=False,
        default=20.0,
    )

    vortex_dT_dz = Real(
        'vortex_dT_dz',
        doc='Balanced-vortex IC: background dT/dz (z up; + = warmer toward surface)',
        units='degC/m',
        required=False,
        default=0.002,
    )

    vortex_balance = Enum(
        'vortex_balance',
        doc='Balanced-vortex IC: balance level',
        units='',
        required=False,
        default='geostrophic',
        allowed=('geostrophic', 'gradient', 'none'),
    )


class OceanZinit(Group):
    """`[ocean.zinit]` -- Z-level T/S initial-condition overlay (A2)."""

    _group = 'ocean_zinit'
    _table = 'ocean.zinit'

    enable = Bool(
        'enable',
        doc='Master switch (default off; requires RDB_ENABLE_NETCDF=ON)',
        units='',
        required=False,
        default=False,
    )

    source = Enum(
        'source',
        doc='Where the T(z)/S(z) profile comes from: a pre-regridded NetCDF, or the analytic affine lin_* profile (no file)',
        units='',
        required=False,
        default='file',
        allowed=('file', 'linear'),
    )

    input_convention = Enum(
        'input_convention',
        doc="source='file': what the T/S variables hold: 'pot_prac' = theta/SP (WOA; converted to CT/SA on read under ts_convention='cons_abs'), 'cons_abs' = CT/SA as is",
        units='',
        required=False,
        default='pot_prac',
        allowed=('pot_prac', 'cons_abs'),
    )

    file = Str(
        'file',
        doc='Path to the model-grid T/S NetCDF',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    t_var = Str(
        't_var',
        doc='Temperature variable-name override (blank tries temp/T/temperature)',
        units='',
        required=False,
        default='',
        max_len=32,
    )

    s_var = Str(
        's_var',
        doc='Salinity variable-name override (blank tries salt/S/salinity)',
        units='',
        required=False,
        default='',
        max_len=32,
    )

    z_var = Str(
        'z_var',
        doc='Source-axis variable-name override (blank tries z_src/z/depth/lev)',
        units='',
        required=False,
        default='',
        max_len=32,
    )

    land_fill_t = Real(
        'land_fill_t',
        doc='Fallback temperature for dry columns',
        units='degC',
        required=False,
        default=10.0,
    )

    land_fill_s = Real(
        'land_fill_s',
        doc='Fallback salinity for dry columns',
        units='PSU',
        required=False,
        default=35.0,
    )

    lin_t_ref = Real(
        'lin_t_ref',
        doc="source='linear': temperature at the z = 0 datum",
        units='degC',
        required=False,
        default=0.0,
    )

    lin_dt_dz = Real(
        'lin_dt_dz',
        doc="source='linear': dT/dz, z positive UP (stable > 0)",
        units='degC/m',
        required=False,
        default=0.0,
    )

    lin_s_ref = Real(
        'lin_s_ref',
        doc="source='linear': salinity at the z = 0 datum",
        units='PSU',
        required=False,
        default=35.0,
    )

    lin_ds_dz = Real(
        'lin_ds_dz',
        doc="source='linear': dS/dz, z positive UP (stable < 0)",
        units='PSU/m',
        required=False,
        default=0.0,
    )


class OceanData(Group):
    """`[ocean.data]` -- Shared time-varying NetCDF input reader (PR-14): registry sizing only."""

    _group = 'ocean_data'
    _table = 'ocean.data'

    max_fields = Int(
        'max_fields',
        doc="Size of the reader's field registry",
        units='',
        required=False,
        default=32,
        has_min=True,
        vmin=1,
    )

    verbose = Bool(
        'verbose',
        doc='Log every bracket advance (field, records, weight, time)',
        units='',
        required=False,
        default=False,
    )


class OceanDataovr(Group):
    """`[ocean.dataovr]` -- File-backed surface forcing (PR-15): wind stress, heat, freshwater."""

    _group = 'ocean_dataovr'
    _table = 'ocean.dataovr'

    enable = Bool(
        'enable',
        doc='Master switch (default off; requires RDB_ENABLE_NETCDF=ON)',
        units='',
        required=False,
        default=False,
    )

    time_mode = Enum(
        'time_mode',
        doc='Shared time-axis mode for every active tag',
        units='',
        required=False,
        default='linear',
        allowed=('linear', 'cyclic', 'static'),
    )

    cycle_period = Real(
        'cycle_period',
        doc='Climatology period (required > 0 when time_mode=cyclic)',
        units='s',
        required=False,
        default=0.0,
        has_min=True,
        vmin=0.0,
    )

    t_offset = Real(
        't_offset',
        doc='Added to the model time before the file-axis lookup',
        units='s',
        required=False,
        default=0.0,
    )

    oor_clamp = Bool(
        'oor_clamp',
        doc='Clamp an out-of-range query to the end record instead of aborting',
        units='',
        required=False,
        default=False,
    )

    tau_x_file = Str(
        'tau_x_file',
        doc='Path to the zonal wind stress NetCDF (blank ⇒ tag not file-driven)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    tau_x_var = Str(
        'tau_x_var',
        doc='Variable name inside tau_x_file (required when it is set)',
        units='',
        required=False,
        default='',
        max_len=64,
    )

    tau_x_scale = Real(
        'tau_x_scale',
        doc='Multiplier applied to the zonal wind stress slab at read',
        units='Pa',
        required=False,
        default=1.0,
    )

    tau_x_add = Real(
        'tau_x_add',
        doc='Offset added to the zonal wind stress slab after scale',
        units='Pa',
        required=False,
        default=0.0,
    )

    tau_y_file = Str(
        'tau_y_file',
        doc='Path to the meridional wind stress NetCDF (blank ⇒ tag not file-driven)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    tau_y_var = Str(
        'tau_y_var',
        doc='Variable name inside tau_y_file (required when it is set)',
        units='',
        required=False,
        default='',
        max_len=64,
    )

    tau_y_scale = Real(
        'tau_y_scale',
        doc='Multiplier applied to the meridional wind stress slab at read',
        units='Pa',
        required=False,
        default=1.0,
    )

    tau_y_add = Real(
        'tau_y_add',
        doc='Offset added to the meridional wind stress slab after scale',
        units='Pa',
        required=False,
        default=0.0,
    )

    heat_file = Str(
        'heat_file',
        doc='Path to the net surface heat flux (positive down) NetCDF (blank ⇒ tag not file-driven)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    heat_var = Str(
        'heat_var',
        doc='Variable name inside heat_file (required when it is set)',
        units='',
        required=False,
        default='',
        max_len=64,
    )

    heat_scale = Real(
        'heat_scale',
        doc='Multiplier applied to the net surface heat flux (positive down) slab at read',
        units='W m-2',
        required=False,
        default=1.0,
    )

    heat_add = Real(
        'heat_add',
        doc='Offset added to the net surface heat flux (positive down) slab after scale',
        units='W m-2',
        required=False,
        default=0.0,
    )

    evap_file = Str(
        'evap_file',
        doc='Path to the evaporative mass flux (<= 0) NetCDF (blank ⇒ tag not file-driven)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    evap_var = Str(
        'evap_var',
        doc='Variable name inside evap_file (required when it is set)',
        units='',
        required=False,
        default='',
        max_len=64,
    )

    evap_scale = Real(
        'evap_scale',
        doc='Multiplier applied to the evaporative mass flux (<= 0) slab at read',
        units='kg m-2 s-1',
        required=False,
        default=1.0,
    )

    evap_add = Real(
        'evap_add',
        doc='Offset added to the evaporative mass flux (<= 0) slab after scale',
        units='kg m-2 s-1',
        required=False,
        default=0.0,
    )

    lprec_file = Str(
        'lprec_file',
        doc='Path to the liquid precipitation (>= 0) NetCDF (blank ⇒ tag not file-driven)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    lprec_var = Str(
        'lprec_var',
        doc='Variable name inside lprec_file (required when it is set)',
        units='',
        required=False,
        default='',
        max_len=64,
    )

    lprec_scale = Real(
        'lprec_scale',
        doc='Multiplier applied to the liquid precipitation (>= 0) slab at read',
        units='kg m-2 s-1',
        required=False,
        default=1.0,
    )

    lprec_add = Real(
        'lprec_add',
        doc='Offset added to the liquid precipitation (>= 0) slab after scale',
        units='kg m-2 s-1',
        required=False,
        default=0.0,
    )

    salt_file = Str(
        'salt_file',
        doc='Path to the surface salt flux (positive salinifies) NetCDF (blank ⇒ tag not file-driven)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    salt_var = Str(
        'salt_var',
        doc='Variable name inside salt_file (required when it is set)',
        units='',
        required=False,
        default='',
        max_len=64,
    )

    salt_scale = Real(
        'salt_scale',
        doc='Multiplier applied to the surface salt flux (positive salinifies) slab at read',
        units='g m-2 s-1',
        required=False,
        default=1.0,
    )

    salt_add = Real(
        'salt_add',
        doc='Offset added to the surface salt flux (positive salinifies) slab after scale',
        units='g m-2 s-1',
        required=False,
        default=0.0,
    )

    lrunoff_file = Str(
        'lrunoff_file',
        doc='Path to the liquid runoff mass flux (>= 0, on wet cells only) NetCDF (blank ⇒ tag not file-driven)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    lrunoff_var = Str(
        'lrunoff_var',
        doc='Variable name inside lrunoff_file (required when it is set)',
        units='',
        required=False,
        default='',
        max_len=64,
    )

    lrunoff_scale = Real(
        'lrunoff_scale',
        doc='Multiplier applied to the liquid runoff mass flux (>= 0, on wet cells only) slab at read',
        units='kg m-2 s-1',
        required=False,
        default=1.0,
    )

    lrunoff_add = Real(
        'lrunoff_add',
        doc='Offset added to the liquid runoff mass flux (>= 0, on wet cells only) slab after scale',
        units='kg m-2 s-1',
        required=False,
        default=0.0,
    )

    frunoff_file = Str(
        'frunoff_file',
        doc='Path to the frozen runoff / calving mass flux (>= 0, on wet cells only) NetCDF (blank ⇒ tag not file-driven)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    frunoff_var = Str(
        'frunoff_var',
        doc='Variable name inside frunoff_file (required when it is set)',
        units='',
        required=False,
        default='',
        max_len=64,
    )

    frunoff_scale = Real(
        'frunoff_scale',
        doc='Multiplier applied to the frozen runoff / calving mass flux (>= 0, on wet cells only) slab at read',
        units='kg m-2 s-1',
        required=False,
        default=1.0,
    )

    frunoff_add = Real(
        'frunoff_add',
        doc='Offset added to the frozen runoff / calving mass flux (>= 0, on wet cells only) slab after scale',
        units='kg m-2 s-1',
        required=False,
        default=0.0,
    )


class OceanAtmForcing(Group):
    """`[ocean.atm_forcing]` -- JRA55-do-style prescribed atmospheric state driving bulk-flux ocean/ice surface forcing (PR-C2c)."""

    _group = 'ocean_atm_forcing'
    _table = 'ocean.atm_forcing'

    enable = Bool('enable', doc='Master switch', units='', required=False, default=False)

    source = Enum(
        'source',
        doc='Atmospheric-state provider',
        units='',
        required=False,
        default='jra55do',
        allowed=('jra55do',),
    )

    filelist_tas = Str(
        'filelist_tas',
        doc='tools/jra_filelist.py-style file list for tas (air temperature); blank = fail loud when enable=true',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    filelist_huss = Str(
        'filelist_huss',
        doc='File list for huss (specific humidity)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    filelist_uas = Str(
        'filelist_uas',
        doc='File list for uas (eastward 10 m wind)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    filelist_vas = Str(
        'filelist_vas',
        doc='File list for vas (northward 10 m wind)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    filelist_psl = Str(
        'filelist_psl',
        doc='File list for psl (sea-level pressure)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    filelist_rlds = Str(
        'filelist_rlds',
        doc='File list for rlds (downwelling longwave)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    filelist_rsds = Str(
        'filelist_rsds',
        doc='File list for rsds (downwelling shortwave, interval mean)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    filelist_prra = Str(
        'filelist_prra',
        doc='File list for prra (liquid precip rate)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    filelist_prsn = Str(
        'filelist_prsn',
        doc='File list for prsn (frozen precip rate)',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    var_tas = Str(
        'var_tas',
        doc='Variable name inside the tas filelist',
        units='',
        required=False,
        default='tas',
        max_len=64,
    )

    var_huss = Str(
        'var_huss',
        doc='Variable name inside the huss filelist',
        units='',
        required=False,
        default='huss',
        max_len=64,
    )

    var_uas = Str(
        'var_uas',
        doc='Variable name inside the uas filelist',
        units='',
        required=False,
        default='uas',
        max_len=64,
    )

    var_vas = Str(
        'var_vas',
        doc='Variable name inside the vas filelist',
        units='',
        required=False,
        default='vas',
        max_len=64,
    )

    var_psl = Str(
        'var_psl',
        doc='Variable name inside the psl filelist',
        units='',
        required=False,
        default='psl',
        max_len=64,
    )

    var_rlds = Str(
        'var_rlds',
        doc='Variable name inside the rlds filelist',
        units='',
        required=False,
        default='rlds',
        max_len=64,
    )

    var_rsds = Str(
        'var_rsds',
        doc='Variable name inside the rsds filelist',
        units='',
        required=False,
        default='rsds',
        max_len=64,
    )

    var_prra = Str(
        'var_prra',
        doc='Variable name inside the prra filelist',
        units='',
        required=False,
        default='prra',
        max_len=64,
    )

    var_prsn = Str(
        'var_prsn',
        doc='Variable name inside the prsn filelist',
        units='',
        required=False,
        default='prsn',
        max_len=64,
    )

    time_mode = Enum(
        'time_mode',
        doc='interannual (default) or repeat_year (RYF)',
        units='',
        required=False,
        default='interannual',
        allowed=('interannual', 'repeat_year'),
    )

    ryf_start_date = Str(
        'ryf_start_date',
        doc='RYF window start date (time_mode=repeat_year only)',
        units='',
        required=False,
        default='1990-05-01',
        max_len=32,
    )

    ryf_period_days = Real(
        'ryf_period_days',
        doc='RYF window length (time_mode=repeat_year only)',
        units='days',
        required=False,
        default=365.0,
    )

    states_regrid = Enum(
        'states_regrid',
        doc="Horizontal regrid for tas/huss/uas/vas/psl (only 'bilinear' is implemented)",
        units='',
        required=False,
        default='bilinear',
        allowed=('bilinear',),
    )

    fluxes_regrid = Enum(
        'fluxes_regrid',
        doc='Horizontal regrid for rlds/rsds/prra/prsn',
        units='',
        required=False,
        default='conservative',
        allowed=('conservative', 'bilinear'),
    )

    sw_interp = Enum(
        'sw_interp',
        doc='coszen (default, held interval + diurnal cosine-zenith factor) or linear (plain time-blend)',
        units='',
        required=False,
        default='coszen',
        allowed=('coszen', 'linear'),
    )

    sw_offset_s = Real(
        'sw_offset_s',
        doc='Time offset applied to the rsds query time before the bracket search (sw_interp=coszen)',
        units='s',
        required=False,
        default=5400.0,
    )

    orb_year = Int(
        'orb_year',
        doc='Orbital-parameter year (reserved: v1 coszen uses fixed Spencer (1971) coefficients, so a non-default value is refused)',
        units='',
        required=False,
        default=1990,
    )

    wind_relative = Bool(
        'wind_relative',
        doc='Subtract the ocean surface current from the atmospheric wind before the bulk flux',
        units='',
        required=False,
        default=True,
    )

    ocean_albedo = Real(
        'ocean_albedo',
        doc='Ocean surface shortwave albedo (Large & Yeager 2009)',
        units='',
        required=False,
        default=0.066,
    )

    verbose = Bool(
        'verbose',
        doc='Log every bracket advance of the 9 underlying readers',
        units='',
        required=False,
        default=False,
    )


class OceanAtmSlab(Group):
    """`[ocean.atm_slab]` -- One well-mixed layer of air with prognostic temperature and humidity, replacing the file tas/huss in the bulk fluxes."""

    _group = 'ocean_atm_slab'
    _table = 'ocean.atm_slab'

    enable = Bool(
        'enable',
        doc='Master switch (needs [ocean.atm_forcing] and [ocean.bulk_flux]; no SIS2 ice)',
        units='',
        required=False,
        default=False,
    )

    height = Real(
        'height',
        doc='Constant height of the air layer',
        units='m',
        required=False,
        default=2000.0,
        has_min=True,
        vmin=1.0,
    )

    relax_time = Real(
        'relax_time',
        doc='Relaxation time towards the file tas/huss; 0 holds the slab at the file values (the prescribed atmosphere)',
        units='s',
        required=False,
        default=21600.0,
        has_min=True,
        vmin=0.0,
    )

    advection = Bool(
        'advection',
        doc='Carry the slab temperature and humidity with the file 10 m wind',
        units='',
        required=False,
        default=True,
    )

    wind_max = Real(
        'wind_max',
        doc='Largest wind speed the advection sub-steps are sized for; a stronger wind stops the run',
        units='m/s',
        required=False,
        default=60.0,
        has_min=True,
        vmin=1.0,
    )

    condensation = Bool(
        'condensation',
        doc='Remove humidity above saturation and warm the slab by its latent heat (the water is not added to the precipitation)',
        units='',
        required=False,
        default=True,
    )

    flux_reference = Enum(
        'flux_reference',
        doc='none: the slab receives the whole surface flux; file: the flux minus the reference in shf_ref_file and evap_ref_file',
        units='',
        required=False,
        default='none',
        allowed=('none', 'file'),
    )

    shf_ref_file = Str(
        'shf_ref_file',
        doc='Model-grid file of the reference sensible heat (W/m2, positive upward); required with flux_reference=file',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    evap_ref_file = Str(
        'evap_ref_file',
        doc='Model-grid file of the reference vapour flux (kg/m2/s, positive upward); may be shf_ref_file',
        units='',
        required=False,
        default='',
        max_len=256,
    )

    shf_ref_var = Str(
        'shf_ref_var',
        doc='Variable name inside shf_ref_file',
        units='',
        required=False,
        default='aslab_shf',
        max_len=64,
    )

    evap_ref_var = Str(
        'evap_ref_var',
        doc='Variable name inside evap_ref_file',
        units='',
        required=False,
        default='aslab_evap',
        max_len=64,
    )

    ref_time_mode = Enum(
        'ref_time_mode',
        doc='linear: records at their dates; cyclic: one year of records repeated by calendar date; static: record 1 throughout',
        units='',
        required=False,
        default='linear',
        allowed=('linear', 'cyclic', 'static'),
    )


class OceanBulkFlux(Group):
    """`[ocean.bulk_flux]` -- Monin-Obukhov bulk-flux kernel (Large & Yeager 2004/2009)."""

    _group = 'ocean_bulk_flux'
    _table = 'ocean.bulk_flux'

    enable = Bool(
        'enable',
        doc='Master switch (required when [ocean.atm_forcing] enable is on)',
        units='',
        required=False,
        default=False,
    )

    n_iter = Int(
        'n_iter',
        doc='Monin-Obukhov iteration count',
        units='',
        required=False,
        default=5,
        has_min=True,
        vmin=1,
    )

    z_wind = Real(
        'z_wind',
        doc='Wind reference height',
        units='m',
        required=False,
        default=10.0,
    )

    z_ta = Real(
        'z_ta',
        doc='Air temperature / specific humidity reference height',
        units='m',
        required=False,
        default=2.0,
    )

    emissivity = Real(
        'emissivity',
        doc='Longwave emissivity of seawater',
        units='',
        required=False,
        default=0.97,
    )


class OceanDiag(Group):
    """`[ocean.diag]` -- Ocean diag-manager output controls."""

    _group = 'ocean_diag'
    _table = 'ocean.diag'

    enabled = Bool(
        'enabled',
        doc='Enable the per-step diag-manager hook',
        units='',
        required=False,
        default=True,
    )

    filename = Str(
        'filename',
        doc='Output file basename (per-rank suffix appended; a warm restart also appends _from_step<step> and never overwrites an earlier file)',
        units='',
        required=False,
        default='ocean_diag',
        max_len=256,
    )

    dt_out = Real(
        'dt_out',
        doc='Diag-fire cadence (in time_unit)',
        units='',
        required=False,
        default=3600.0,
    )

    default_cadence = Enum(
        'default_cadence',
        doc='Cadence of the diags that name none: dt_out, or calendar months (needs [time] start_date)',
        units='',
        required=False,
        default='dt_out',
        allowed=('dt_out', 'monthly'),
    )

    vgrid = Enum(
        'vgrid',
        doc='Default output vertical grid for layer-shaped diags',
        units='',
        required=False,
        default='layer',
        allowed=('layer', 'z_fixed', 'sigma', 'zstar', 'density'),
    )

    z_levels = RealArray(
        'z_levels',
        doc='Output z-levels when vgrid=z_fixed (positive down)',
        units='m',
        required=False,
        default=(-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0),
        size=128,
    )

    n_z_levels = Int(
        'n_z_levels',
        doc='Number of z_levels entries used (0 = none)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    sigma_levels = RealArray(
        'sigma_levels',
        doc='Output sigma fractions (0..1) for sigma output; empty = auto-uniform',
        units='',
        required=False,
        default=(-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0),
        size=128,
    )

    n_sigma_levels = Int(
        'n_sigma_levels',
        doc='Number of sigma_levels entries used (0 = auto)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    zstar_levels = RealArray(
        'zstar_levels',
        doc='Output z* reference depths for zstar output; empty = auto-uniform',
        units='m',
        required=False,
        default=(-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0),
        size=128,
    )

    n_zstar_levels = Int(
        'n_zstar_levels',
        doc='Number of zstar_levels entries used (0 = auto)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    rho_levels = RealArray(
        'rho_levels',
        doc='Output potential-density bin edges when vgrid=density; strictly increasing, light->dense',
        units='kg/m^3',
        required=False,
        default=(-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0),
        size=128,
    )

    n_rho_levels = Int(
        'n_rho_levels',
        doc='Number of rho_levels entries used (0 = none)',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
    )

    mask_vanished_layers = Bool(
        'mask_vanished_layers',
        doc='Mask below-bottom/pinched remap cells to missing_value (default off)',
        units='',
        required=False,
        default=False,
    )

    reproducing_sums = Bool(
        'reproducing_sums',
        doc='Order-invariant EFP console totals + budget terms: identical console on every rank count, exact drift residual (false = the pre-v0.1.0 FP sums)',
        units='',
        required=False,
        default=True,
    )

    output_precision = Enum(
        'output_precision',
        doc="Element width of the diag NetCDF data vars; 'single' halves the bytes written (restarts/gauges/console totals stay double regardless)",
        units='',
        required=False,
        default='double',
        allowed=('double', 'single'),
    )

    diag_remap_scheme = Enum(
        'diag_remap_scheme',
        doc='Reconstruction for the conservative diagnostic vertical remap',
        units='',
        required=False,
        default='ppm',
        allowed=('pcm', 'plm', 'ppm', 'ppm_h4', 'pqm'),
    )

    diags = Str(
        'diags',
        doc="Unified diag list modifying the default set: name[:off][:cadence][:op][:coord][:as=output_name] (e.g. 'vorticity_z:1d  KE:off  vmo:density:mean  vmo:z:mean:as=vmo_z'); cadence <int>s/m/h/d or monthly; default empty = canonical set",
        units='',
        required=False,
        default='',
        max_len=512,
    )


class OceanBc(Group):
    """`[ocean.bc]` -- Open-boundary condition config: per-edge BC type, clamped/inflow Dirichlet values, sponge band, Orlanski radiation, full Flather, per-edge tidal constituents, tidal-OBC nodal correction, wall-velocity masking."""

    _group = 'ocean_bc'
    _table = 'ocean.bc'

    west = Enum(
        'west',
        doc='West edge boundary type',
        units='',
        required=False,
        default='wall',
        allowed=('wall', 'open', 'tidal', 'nested', 'inflow', 'discharge', 'clamped', 'sponge', 'chapman', 'periodic', 'tripolar_fold'),
    )

    east = Enum(
        'east',
        doc='East edge boundary type',
        units='',
        required=False,
        default='wall',
        allowed=('wall', 'open', 'tidal', 'nested', 'inflow', 'discharge', 'clamped', 'sponge', 'chapman', 'periodic', 'tripolar_fold'),
    )

    south = Enum(
        'south',
        doc='South edge boundary type',
        units='',
        required=False,
        default='wall',
        allowed=('wall', 'open', 'tidal', 'nested', 'inflow', 'discharge', 'clamped', 'sponge', 'chapman', 'periodic', 'tripolar_fold'),
    )

    north = Enum(
        'north',
        doc="North edge boundary type ('tripolar_fold' is meaningful here only — Murray bipolar cap; requires grid_config='tripolar' + periodic west/east)",
        units='',
        required=False,
        default='wall',
        allowed=('wall', 'open', 'tidal', 'nested', 'inflow', 'discharge', 'clamped', 'sponge', 'chapman', 'periodic', 'tripolar_fold'),
    )

    west_clamped_eta = Real(
        'west_clamped_eta',
        doc='Clamped SSH, west edge',
        units='m',
        required=False,
        default=0.0,
    )

    east_clamped_eta = Real(
        'east_clamped_eta',
        doc='Clamped SSH, east edge',
        units='m',
        required=False,
        default=0.0,
    )

    south_clamped_eta = Real(
        'south_clamped_eta',
        doc='Clamped SSH, south edge',
        units='m',
        required=False,
        default=0.0,
    )

    north_clamped_eta = Real(
        'north_clamped_eta',
        doc='Clamped SSH, north edge',
        units='m',
        required=False,
        default=0.0,
    )

    west_clamped_u = Real(
        'west_clamped_u',
        doc='Clamped normal velocity, west edge',
        units='m/s',
        required=False,
        default=0.0,
    )

    east_clamped_u = Real(
        'east_clamped_u',
        doc='Clamped normal velocity, east edge',
        units='m/s',
        required=False,
        default=0.0,
    )

    south_clamped_v = Real(
        'south_clamped_v',
        doc='Clamped normal velocity, south edge',
        units='m/s',
        required=False,
        default=0.0,
    )

    north_clamped_v = Real(
        'north_clamped_v',
        doc='Clamped normal velocity, north edge',
        units='m/s',
        required=False,
        default=0.0,
    )

    west_inflow_S = Real(
        'west_inflow_S',
        doc='Inflow salinity, west edge',
        units='PSU',
        required=False,
        default=35.0,
    )

    west_inflow_T = Real(
        'west_inflow_T',
        doc='Inflow temperature, west edge',
        units='degC',
        required=False,
        default=10.0,
    )

    east_inflow_S = Real(
        'east_inflow_S',
        doc='Inflow salinity, east edge',
        units='PSU',
        required=False,
        default=35.0,
    )

    east_inflow_T = Real(
        'east_inflow_T',
        doc='Inflow temperature, east edge',
        units='degC',
        required=False,
        default=10.0,
    )

    south_inflow_S = Real(
        'south_inflow_S',
        doc='Inflow salinity, south edge',
        units='PSU',
        required=False,
        default=35.0,
    )

    south_inflow_T = Real(
        'south_inflow_T',
        doc='Inflow temperature, south edge',
        units='degC',
        required=False,
        default=10.0,
    )

    north_inflow_S = Real(
        'north_inflow_S',
        doc='Inflow salinity, north edge',
        units='PSU',
        required=False,
        default=35.0,
    )

    north_inflow_T = Real(
        'north_inflow_T',
        doc='Inflow temperature, north edge',
        units='degC',
        required=False,
        default=10.0,
    )

    sponge_width = Int(
        'sponge_width',
        doc='Sponge band width in cells (0 disables)',
        units='',
        required=False,
        default=0,
    )

    sponge_strength = Real(
        'sponge_strength',
        doc='Peak sponge relaxation rate at the outer face of the band',
        units='1/s',
        required=False,
        default=0.0,
    )

    sponge_relax_tracers = Bool(
        'sponge_relax_tracers',
        doc='Extend the sponge relaxation to h_layer + tracers',
        units='',
        required=False,
        default=False,
    )

    res_lscale_out = Real(
        'res_lscale_out',
        doc='Outflow reservoir length scale (0 = disabled)',
        units='m',
        required=False,
        default=0.0,
    )

    res_lscale_in = Real(
        'res_lscale_in',
        doc='Inflow reservoir length scale (0 = instantaneous inflow)',
        units='m',
        required=False,
        default=0.0,
    )

    radiation_scheme = Enum(
        'radiation_scheme',
        doc="'anomaly' = v1 BT-mean + zero-gradient anomaly (default); 'orlanski' = per-layer implicit-upwind radiation (Orlanski 1976)",
        units='',
        required=False,
        default='anomaly',
        allowed=('anomaly', 'orlanski'),
    )

    orlanski_rx_max = Real(
        'orlanski_rx_max',
        doc='Clamp on the Orlanski nondimensional phase speed',
        units='grid cells/step',
        required=False,
        default=10.0,
    )

    orlanski_gamma = Real(
        'orlanski_gamma',
        doc='Running-mean weight (0=full running mean, 1=instant)',
        units='',
        required=False,
        default=1.0,
    )

    nudge_tau_in = Real(
        'nudge_tau_in',
        doc='Inflow nudging timescale (0 = off)',
        units='s',
        required=False,
        default=0.0,
    )

    nudge_tau_out = Real(
        'nudge_tau_out',
        doc='Outflow nudging timescale (0 = off)',
        units='s',
        required=False,
        default=0.0,
    )

    flather_form = Enum(
        'flather_form',
        doc="'legacy' = v1 Flather (u_ext=0, no interior vel, default); 'full' = half-characteristic form (Flather 1976)",
        units='',
        required=False,
        default='legacy',
        allowed=('legacy', 'full'),
    )

    west_ext_u = Real(
        'west_ext_u',
        doc='Exterior barotropic u, west edge',
        units='m/s',
        required=False,
        default=0.0,
    )

    east_ext_u = Real(
        'east_ext_u',
        doc='Exterior barotropic u, east edge',
        units='m/s',
        required=False,
        default=0.0,
    )

    south_ext_v = Real(
        'south_ext_v',
        doc='Exterior barotropic v, south edge',
        units='m/s',
        required=False,
        default=0.0,
    )

    north_ext_v = Real(
        'north_ext_v',
        doc='Exterior barotropic v, north edge',
        units='m/s',
        required=False,
        default=0.0,
    )

    west_n_tidal = Int(
        'west_n_tidal',
        doc='Active tidal constituents, west edge',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
        has_max=True,
        vmax=8,
    )

    west_tidal_amp = RealArray(
        'west_tidal_amp',
        doc='Constituent amplitudes, west edge',
        units='m',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=8,
    )

    west_tidal_phase = RealArray(
        'west_tidal_phase',
        doc='Constituent phases, west edge',
        units='rad',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=8,
    )

    west_tidal_omega = RealArray(
        'west_tidal_omega',
        doc='Constituent angular frequencies, west edge',
        units='rad/s',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=8,
    )

    east_n_tidal = Int(
        'east_n_tidal',
        doc='Active tidal constituents, east edge',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
        has_max=True,
        vmax=8,
    )

    east_tidal_amp = RealArray(
        'east_tidal_amp',
        doc='Constituent amplitudes, east edge',
        units='m',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=8,
    )

    east_tidal_phase = RealArray(
        'east_tidal_phase',
        doc='Constituent phases, east edge',
        units='rad',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=8,
    )

    east_tidal_omega = RealArray(
        'east_tidal_omega',
        doc='Constituent angular frequencies, east edge',
        units='rad/s',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=8,
    )

    south_n_tidal = Int(
        'south_n_tidal',
        doc='Active tidal constituents, south edge',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
        has_max=True,
        vmax=8,
    )

    south_tidal_amp = RealArray(
        'south_tidal_amp',
        doc='Constituent amplitudes, south edge',
        units='m',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=8,
    )

    south_tidal_phase = RealArray(
        'south_tidal_phase',
        doc='Constituent phases, south edge',
        units='rad',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=8,
    )

    south_tidal_omega = RealArray(
        'south_tidal_omega',
        doc='Constituent angular frequencies, south edge',
        units='rad/s',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=8,
    )

    north_n_tidal = Int(
        'north_n_tidal',
        doc='Active tidal constituents, north edge',
        units='',
        required=False,
        default=0,
        has_min=True,
        vmin=0,
        has_max=True,
        vmax=8,
    )

    north_tidal_amp = RealArray(
        'north_tidal_amp',
        doc='Constituent amplitudes, north edge',
        units='m',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=8,
    )

    north_tidal_phase = RealArray(
        'north_tidal_phase',
        doc='Constituent phases, north edge',
        units='rad',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=8,
    )

    north_tidal_omega = RealArray(
        'north_tidal_omega',
        doc='Constituent angular frequencies, north edge',
        units='rad/s',
        required=False,
        default=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        size=8,
    )

    obc_tidal_nodal = Bool(
        'obc_tidal_nodal',
        doc='Apply the 18.6-yr nodal factor + equilibrium/nodal phase to the open-boundary tidal elevation forcing (shares the [ocean.tides] astro generator); when true *_tidal_phase becomes a Greenwich phase lag',
        units='',
        required=False,
        default=False,
    )

    mask_wall_velocity = Bool(
        'mask_wall_velocity',
        doc='Zero the T-cell wet-mask in the ghost cells beyond every solid WALL edge at setup, so wall-normal C-grid face velocities are masked rather than left as garbage (default ON; set false to reproduce a pre-fix legacy closed-basin baseline)',
        units='',
        required=False,
        default=True,
    )


#: schema group name -> generated Group subclass, in the order build_rdb_schema
#: registers them. python/rdb/_config.py builds the full Config object from it.
GENERATED_GROUPS = {
    'sim': Sim,
    'grid': Grid,
    'time': Time,
    'mpi': Mpi,
    'logging': Logging,
    'vcoord': Vcoord,
    'physics': Physics,
    'output': Output,
    'boundary': Boundary,
    'tracer': Tracer,
    'initial_condition': InitialCondition,
    'nonhydrostatic': Nonhydrostatic,
    'ocean_kappa_shear': OceanKappaShear,
    'ocean_slopes': OceanSlopes,
    'ocean_gm': OceanGm,
    'ocean_redi': OceanRedi,
    'ocean_varmix': OceanVarmix,
    'ocean_meke': OceanMeke,
    'ocean_tidal_mixing': OceanTidalMixing,
    'ocean_bbl_mixing': OceanBblMixing,
    'ocean_conv': OceanConv,
    'ocean_porous': OceanPorous,
    'ocean_ddiff': OceanDdiff,
    'ocean_tides': OceanTides,
    'ocean_psurf': OceanPsurf,
    'ocean_cavity_dyn': OceanCavityDyn,
    'ocean_cavity_melt': OceanCavityMelt,
    'ocean_epbl': OceanEpbl,
    'ocean_wavespeed': OceanWavespeed,
    'ocean_foxkemper': OceanFoxkemper,
    'ocean_grid': OceanGrid,
    'ocean_coriolis': OceanCoriolis,
    'ocean_thermo': OceanThermo,
    'ocean_forcing': OceanForcing,
    'ocean_ice': OceanIce,
    'ocean_ice_thermo': OceanIceThermo,
    'ocean_ice_sw': OceanIceSw,
    'ocean_ice_ridge': OceanIceRidge,
    'ocean_ice_atm': OceanIceAtm,
    'ocean_ice_dyn': OceanIceDyn,
    'ocean_ice_fast': OceanIceFast,
    'ocean_ice_frazil': OceanIceFrazil,
    'ocean_ice_obc': OceanIceObc,
    'ocean_obc_data': OceanObcData,
    'ocean_ice_ic': OceanIceIc,
    'ocean_restore': OceanRestore,
    'ocean_geothermal': OceanGeothermal,
    'ocean_sponge': OceanSponge,
    'ocean_tracers': OceanTracers,
    'ocean_wombatlite': OceanWombatlite,
    'ocean_bt': OceanBt,
    'ocean_debug': OceanDebug,
    'ocean_mpi': OceanMpi,
    'ocean_wetdry': OceanWetdry,
    'ocean_pgf': OceanPgf,
    'ocean_eos': OceanEos,
    'ocean_bdrag': OceanBdrag,
    'ocean_tdrag': OceanTdrag,
    'ocean_hdiff': OceanHdiff,
    'ocean_hvisc': OceanHvisc,
    'ocean_vmix': OceanVmix,
    'ocean_vdiff': OceanVdiff,
    'ocean_continuity': OceanContinuity,
    'ocean_isopycnal': OceanIsopycnal,
    'ocean_topo': OceanTopo,
    'ocean_ic': OceanIc,
    'ocean_zinit': OceanZinit,
    'ocean_data': OceanData,
    'ocean_dataovr': OceanDataovr,
    'ocean_atm_forcing': OceanAtmForcing,
    'ocean_atm_slab': OceanAtmSlab,
    'ocean_bulk_flux': OceanBulkFlux,
    'ocean_diag': OceanDiag,
    'ocean_bc': OceanBc,
}

N_GROUPS = 74
N_KNOBS = 1072
