"""Sea-ice and ice-shelf arrays of a running model."""

import pytest

import rdb

BASE = """
[sim]
sim_type = "ocean"
[time]
t_end = 86400.0
dt_fixed = 600.0
start_date = "2000-01-01"
[nonhydrostatic]
nz_layers = 3
[ocean.diag]
enabled = false
[tracer]
initial_temperature = -1.0
initial_salinity = 34.0
[ocean.bt]
auto_n_inner = true
[grid]
nx = 12
ny = 10
nghost = 3
dx = 0.25
dy = 0.25
[ocean.grid]
grid_config = "spherical"
lon_west = 20.0
lat_south = 70.0
coriolis_scheme = "planetary"
[physics]
wind_stress_x = 0.1
[vcoord]
vcoord_type = "sigma"
[ocean.topo]
topo_config = "flat"
max_depth = 100.0
[ocean.forcing]
enable_components = true
"""

ICE = """
[ocean.ice]
enable = true
ncat = 5
transport = true
dynamics = true
{}
[ocean.ice_ic]
conc_config = "uniform"
h_ice = 1.0
conc = 0.6
h_snow = 0.1
t_ice = -8.0
"""

CICE = """scheme = "cice"
nilyr = 4
hfreeze = 10.0
[ocean.ice_thermo]
update_ocn_f = true
[ocean.ice_dyn]
advection = "upwind"
ndte = 40
[ocean.ice_atm]
uni_tas = 255.0
uni_rlds = 170.0
uni_uas = 10.0
"""


@pytest.mark.parametrize("extra", ["", CICE], ids=["sis2", "cice"])
def test_ice_fields_follow_the_run(extra):
    with rdb.Model(BASE + ICE.format(extra)) as m:
        assert m.ice_concentration.shape == (12, 10)
        assert m.ice_u.shape == (13, 10) and m.ice_v.shape == (12, 11)
        assert m.ice_concentration[5, 5] == pytest.approx(0.6)
        assert m.ice_volume[5, 5] == pytest.approx(0.6)
        assert m.snow_volume[5, 5] == pytest.approx(0.06)
        ice = m.ice_u
        before = m.ice_volume.copy()
        m.step(6)
        assert abs(ice[6, 5]) > 1e-4
        assert m.ice_volume.copy() != before
        lon, _ = m.ice_v.nodes()
        assert lon[0][0] == pytest.approx(20.125)
        with pytest.raises(rdb.RdbReadOnlyError):
            m.ice_u[...] = 0.0


def test_a_run_without_ice_says_so():
    with rdb.Model(BASE) as m:
        for name in ("ice_concentration", "ice_v"):
            with pytest.raises(rdb.RdbUnsupportedError, match="ocean.ice"):
                getattr(m, name)
        with pytest.raises(rdb.RdbUnsupportedError, match="cavity"):
            m.ice_shelf_draft


def test_ice_shelf_draft():
    from pathlib import Path
    case = (Path(__file__).parents[2] / "validation_examples/ocean"
            / "ice_shelf_cavity/cavity_flat_lid_rest.toml")
    model = rdb.Model.from_toml(case, defer=True)
    model.config.ocean_diag.enabled = False
    model.create()
    with model:
        draft = max(max(row) for row in model.ice_shelf_draft.copy())
        assert draft > 0.0
        top = [column[-1] for row in model.z for column in row]
        assert min(top) < -draft
