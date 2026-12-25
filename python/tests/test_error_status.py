"""Bad input that used to stop the interpreter, or fail without a reason,
raises with the reason."""

import math

import pytest

import rdb
from rdb.grids import Bathymetry, RectilinearGrid


def _with_diags(toml, spec, extra=""):
    return toml.replace(
        "[ocean.diag]\nenabled = false",
        f'[ocean.diag]\nenabled = true\ndt_out = 300.0\ndiags = "{spec}"'
    ) + extra


@pytest.mark.parametrize("spec, reason", [
    ("temprature", "did you mean 'temperature'"),
    ("mld_densty", "did you mean 'mld_density'"),
    ("SSH, zzzzzzzzzz", "no diagnostic of that name"),
    ("SSH:hourly", "unknown attribute 'hourly'"),
    ("melt", "cavity_melt"),
])
def test_bad_diagnostic_raises(ocean_toml, tmp_path, spec, reason):
    toml = _with_diags(ocean_toml, spec, f'output_dir = "{tmp_path}"\n')
    with pytest.raises(rdb.RdbSetupError, match=reason):
        rdb.Model(toml)
    # The refused model leaves nothing behind: the next one runs.
    with rdb.Model(ocean_toml) as m:
        m.step(1)
        assert math.isfinite(m.total_mass)


def test_every_bad_diagnostic_is_named(ocean_toml):
    with pytest.raises(rdb.RdbSetupError) as exc:
        rdb.Model(_with_diags(ocean_toml, "temprature vortcity_z"))
    trace = "\n".join(exc.value.trace)
    assert "'temperature'" in trace and "'vorticity_z'" in trace


def test_validation_failure_gives_every_reason(ocean_toml):
    bad = ocean_toml.replace('topo_config = "flat"', 'topo_config = "file"')
    bad = bad.replace("t_end = 86400.0", "t_end = -1.0")
    with pytest.raises(rdb.ConfigValidationError) as exc:
        rdb.Model(bad)
    text = str(exc.value)
    assert "t_end" in text and "bathymetry_file" in text
    assert "see errors above" not in text


def test_many_refusals_are_all_named(ocean_toml):
    """Five in one input, next to the ones that follow from them."""
    bad = ocean_toml.replace("t_end = 86400.0", "t_end = -1.0")
    bad = bad.replace('topo_config = "flat"', 'topo_config = "file"')
    bad += """
[ocean.gm]
enable = true
[ocean.meke]
enable = true
backscatter = true
[vcoord]
vcoord_type = "zsigma"
"""
    with pytest.raises(rdb.ConfigValidationError) as exc:
        rdb.Model(bad)
    text = str(exc.value)
    for reason in ("t_end", "bathymetry_file", "[ocean.gm] enable=true",
                   "backscatter", "zsigma"):
        assert reason in text, text


def test_missing_time_step_says_so(ocean_toml):
    with pytest.raises(rdb.RdbConfigError, match="dt_fixed"):
        rdb.Model(ocean_toml.replace("dt_fixed = 300.0", "dt_fixed = 0.0"))


def test_non_finite_bathymetry_raises(ocean_toml):
    depth = [[200.0] * 6 for _ in range(8)]
    depth[3][2] = math.nan
    with rdb.Model.pending(ocean_toml) as m:
        m.stage_bathymetry(depth, rdb.BATHY_DEPTH_POSITIVE_DOWN)
        with pytest.raises(rdb.RdbSetupError, match=r"1 cell\(s\) are NaN"):
            m.finalize()
    with pytest.raises(ValueError, match="NaN"):
        Bathymetry(depth, convention="depth_positive_down")
