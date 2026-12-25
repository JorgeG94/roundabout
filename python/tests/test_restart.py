"""Restarts from Python: a run cut in two matches the uninterrupted one bit
for bit, and the cadence, the default file and the refusals work."""

import pytest

import rdb
from rdb.diagnostics import Restart

FIELDS = ("h", "u", "v", "temperature", "salinity", "eta")


def _forced(toml, out_dir, output="", logging=""):
    return toml.replace(
        "output_to_file = false",
        f'output_dir = "{out_dir}"\n{output}'
    ) + ("[physics]\nwind_stress_x = 0.1\n" + logging)


def _state(model):
    return {name: getattr(model, name).copy() for name in FIELDS}


@pytest.fixture
def whole_run(ocean_toml, tmp_path):
    with rdb.Model(_forced(ocean_toml, tmp_path)) as m:
        m.step(12)
        return _state(m), m.time


def test_resumed_run_matches_bit_for_bit(ocean_toml, tmp_path, whole_run):
    path = tmp_path / "half.nc"
    with rdb.Model(_forced(ocean_toml, tmp_path)) as m:
        m.step(7)
        m.write_restart(path)
        m.step(1)                       # writing does not disturb the run
    text = _forced(ocean_toml, tmp_path, f'restart_file = "{path}"\n')
    with rdb.Model(text) as m:
        assert (m.time, m.step_count) == (7 * 300.0, 7)
        m.step(5)
        state, time = _state(m), m.time
    assert (state, time) == whole_run
    assert any(v != 0.0 for plane in state["u"] for row in plane for v in row)


def test_writing_does_not_change_the_run(ocean_toml, tmp_path, whole_run):
    with rdb.Model(_forced(ocean_toml, tmp_path)) as m:
        for _ in range(12):
            m.step(1)
            m.write_restart()
        assert (_state(m), m.time) == whole_run


def test_restart_interval_writes_and_resumes(ocean_toml, tmp_path, whole_run):
    out = tmp_path / "run"
    text = _forced(ocean_toml, out, "restart_interval = 1200.0\n")
    with rdb.Model(text) as m:
        m.step(3)
        assert not (out / "restart_rank_000000.nc").exists()
        m.step(6)
    text = _forced(ocean_toml, out, f'restart_file = "{out}"\n')
    with rdb.Model(text) as m:
        assert m.step_count == 8        # the write at 2400 s, not at step 9
        m.step(4)
        assert (_state(m), m.time) == whole_run


def test_python_forcing_given_again_resumes_bit_for_bit(ocean_toml,
                                                       tmp_path):
    text = ocean_toml.replace("output_to_file = false",
                              "output_to_file = false\n{}")

    def force(m):
        m.set_wind([[0.1] * 6 for _ in range(9)],
                   [[0.02] * 7 for _ in range(8)])
        m.Q_heat[:] = [[-150.0] * 6 for _ in range(8)]

    path = tmp_path / "r.nc"
    with rdb.Model(text.format("")) as m:
        force(m)
        m.step(5)
        m.write_restart(path)
        m.step(5)
        whole = _state(m)
    with rdb.Model(text.format(f'restart_file = "{path}"')) as m:
        force(m)
        m.step(5)
        assert _state(m) == whole


def test_missing_restart_file_raises(ocean_toml, tmp_path):
    text = _forced(ocean_toml, tmp_path,
                   f'restart_file = "{tmp_path}/none.nc"\n')
    with pytest.raises(rdb.RdbIOError):
        rdb.Model(text)
    (tmp_path / "text.nc").write_text("not a NetCDF file")
    with pytest.raises(rdb.RdbIOError, match="text.nc"):
        rdb.Model(text.replace("none.nc", "text.nc"))
    with rdb.Model(ocean_toml) as m:
        m.step(1)


def test_restart_of_another_grid_raises(ocean_toml, tmp_path):
    path = tmp_path / "r.nc"
    with rdb.Model(_forced(ocean_toml, tmp_path)) as m:
        m.write_restart(path)
    text = _forced(ocean_toml, tmp_path, f'restart_file = "{path}"\n')
    with pytest.raises(rdb.RdbRestartError):
        rdb.Model(text.replace("nx = 8", "nx = 10"))


def test_unwritable_path_raises_and_the_model_lives(ocean_toml, tmp_path):
    with rdb.Model(ocean_toml) as m:
        with pytest.raises(rdb.RdbIOError):
            m.write_restart(tmp_path / "no" / "such" / "dir.nc")
        m.step(1)


def test_staged_state_with_a_restart_is_refused(ocean_toml, tmp_path):
    path = tmp_path / "r.nc"
    with rdb.Model(_forced(ocean_toml, tmp_path)) as m:
        m.write_restart(path)
        warm = m.temperature.copy()
    text = _forced(ocean_toml, tmp_path, f'restart_file = "{path}"\n')
    with rdb.Model.pending(text) as m:
        m.stage_tracer("temperature", warm)
        with pytest.raises(rdb.RdbSetupError, match="restart_file"):
            m.finalize()


def test_open_tracer_interval_is_refused(ocean_toml, tmp_path):
    text = _forced(ocean_toml, tmp_path).replace(
        "[ocean.bt]", "[ocean.vmix]\ndt_therm_ratio = 4\ndt_tracer_advect_ratio = 4\n[ocean.bt]")
    with rdb.Model(text) as m:
        m.step(3)
        with pytest.raises(rdb.RdbSetupError, match="dt_tracer_advect_ratio"):
            m.write_restart(tmp_path / "r.nc")
        m.step(1)
        m.write_restart(tmp_path / "r.nc")


def test_status_interval_reports(ocean_toml, tmp_path, capfd):
    text = _forced(ocean_toml, tmp_path,
                   logging="[logging]\nstatus_interval = 600.0\n")
    with rdb.Model(text) as m:
        m.step(4)
        m._lib.rdb_flush_logs()
    loud = capfd.readouterr().out
    with rdb.Model(_forced(ocean_toml, tmp_path)) as m:
        m.step(4)
        m._lib.rdb_flush_logs()
    quiet = capfd.readouterr().out
    assert loud.count("Mass :") == 3, loud
    assert "Mass :" not in quiet


def test_restart_object():
    cfg = rdb.Config()
    Restart(every=600.0, file="r.nc").apply(cfg)
    assert cfg.output.restart_interval == 600.0
    assert cfg.output.restart_file == "r.nc"
    with pytest.raises(ValueError):
        Restart(every=0.0)
