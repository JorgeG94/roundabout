"""Reading, slicing and writing fields, with numpy and without it."""

import os
import pathlib
import subprocess
import sys

import pytest

import rdb
from rdb import _field, _knob

np = pytest.importorskip("numpy")

INDICES = [
    (0,), (slice(None), 2), (Ellipsis, 1), (slice(1, 5, 2), slice(None), -1),
    (3, Ellipsis), (slice(None, None, -1), 0), (2, slice(1, 4), slice(0, 2)),
    (slice(4, 2),),
]


@pytest.fixture(params=["numpy", "plain"])
def model(request, ocean_toml, monkeypatch):
    if request.param == "plain":
        monkeypatch.setitem(sys.modules, "numpy", None)
    with rdb.Model(ocean_toml) as m:
        m.temperature[...] = _ramp(m.temperature.shape)
        yield m


def _ramp(shape):
    return np.arange(np.prod(shape), dtype=float).reshape(shape)


@pytest.mark.parametrize("idx", INDICES)
def test_slices_read_as_numpy_does(model, idx):
    want = _ramp(model.temperature.shape)[idx]
    got = np.asarray(model.temperature[idx], dtype=float)
    assert np.array_equal(got.reshape(want.shape), want)
    if len(idx) == 1:
        got = np.asarray(model.temperature[idx[0]], dtype=float)
        assert np.array_equal(got.reshape(want.shape), want)


@pytest.mark.parametrize("idx", INDICES[:-1])
@pytest.mark.parametrize("scalar", [True, False])
def test_partial_writes(model, idx, scalar):
    want = _ramp(model.temperature.shape)
    value = 7.5 if scalar else -want[idx]
    want[idx] = value
    model.temperature[idx] = value
    assert np.array_equal(np.asarray(model.temperature), want)


def test_copy_and_single_cells(model):
    want = _ramp(model.temperature.shape)
    assert model.temperature.copy() == want.tolist()
    model.temperature[1, 2, 0] = np.float64(3.25)
    model.temperature[-1, -1, -1] = 4
    assert model.temperature[1, 2, 0] == 3.25
    assert model.temperature[7, 5, 2] == 4.0


def test_one_number_fills_a_field(model):
    model.temperature[...] = 11.0
    model.u[:, :, :] = np.float64(0.0)
    model.set_wind(0.1, 0.0)
    model.Q_heat[:, :] = -50
    assert np.all(np.asarray(model.temperature) == 11.0)
    assert np.all(np.asarray(model.Q_heat) == -50.0)
    assert np.asarray(model.tau_x).max() == pytest.approx(0.1)


def test_wrong_shape_raises(model):
    with pytest.raises(ValueError):
        model.temperature[...] = [[1.0, 2.0]]
    with pytest.raises((ValueError, TypeError)):
        model.temperature[0] = [1.0, 2.0, 3.0, 4.0]
    with pytest.raises(IndexError):
        model.temperature[0, 0, 0, 0]
    with pytest.raises(IndexError):
        model.temperature[99, :] = 1.0


def test_numpy_only_forms(ocean_toml, monkeypatch):
    with rdb.Model(ocean_toml) as m:
        m.temperature[...] = np.array([4.0, 10.0, 18.0])   # one per layer
        assert m.temperature[3, 3, :].tolist() == [4.0, 10.0, 18.0]
        mask = np.zeros(m.temperature.shape, dtype=bool)
        mask[2, 2] = True
        m.temperature[mask] = 1.0
        assert m.temperature[2, 2, :].tolist() == [1.0] * 3
        monkeypatch.setitem(sys.modules, "numpy", None)
        with pytest.raises(rdb.RdbUnsupportedError, match="numpy"):
            m.temperature[mask]


def test_ssh_is_the_layer_sum(model):
    model.step(3)
    want = np.asarray(model.h).sum(axis=2) - np.asarray(model.bathymetry)
    assert np.allclose(model.ssh, want, atol=1e-10)


def test_dir_lists_the_fields(model):
    assert {"h", "u", "tau_x", "temperature", "step"} <= set(dir(model))


def test_knobs_take_numpy_scalars_and_paths():
    cfg = rdb.Config()
    cfg.grid.nx = np.int64(12)
    cfg.time.dt_fixed = np.float32(30.0)
    cfg.output.output_to_file = np.bool_(False)
    cfg.output.output_dir = pathlib.Path("out")
    cfg.grid.dx = np.array(500.0)
    text = cfg.to_toml()
    for line in ("nx = 12", "dt_fixed = 30.0", "output_to_file = false",
                 'output_dir = "out"', "dx = 500.0"):
        assert line in text
    with pytest.raises(rdb.ConfigParseError):
        cfg.grid.nx = np.float64(12.5)
    assert _knob._plain(np.arange(2)).shape == (2,)


def test_the_package_works_without_numpy(ocean_toml):
    """The whole package in a Python that cannot import numpy, not only the
    indexing of the "plain" fixture above."""
    code = """
import sys
sys.modules["numpy"] = None
import rdb
with rdb.Model(sys.argv[1]) as m:
    m.temperature[1:3, 2, -1] = 9.5
    m.step(1)
    assert isinstance(m.temperature[:, 2, -1], list)
    assert abs(m.temperature[1, 2, -1] - 9.5) < 1.0
    assert len(m.ssh) == m.h.shape[0]
"""
    # The package may be importable here only through pytest's own path.
    env = dict(os.environ, PYTHONPATH=str(
        pathlib.Path(rdb.__file__).resolve().parents[1]))
    run = subprocess.run([sys.executable, "-c", code, ocean_toml], env=env,
                         capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
