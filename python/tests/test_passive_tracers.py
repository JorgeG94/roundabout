"""Tracers named by the user."""

import pytest

import rdb
from rdb._compose import compose
from rdb.barotropic import BarotropicSolver
from rdb.coriolis import FPlane
from rdb.diagnostics import Diagnostics, Duration, Restart
from rdb.forcing import (ConstantWind, StratifiedInitialCondition,
                         UniformInitialCondition)
from rdb.grids import FlatBottom, RectilinearGrid
from rdb.tracers import IdealAge, PassiveTracer

NX, NY, NZ = 12, 8, 4


def _recipe(**kwargs):
    recipe = dict(
        grid=RectilinearGrid(size=(NX, NY, NZ), extent=(120e3, 80e3)),
        bathymetry=FlatBottom(depth=200.0), timestep=600.0,
        coriolis=FPlane(1e-4), barotropic=BarotropicSolver(auto=True),
        initial_condition=UniformInitialCondition(),
        forcing=ConstantWind(0.2), diagnostics=Diagnostics(enabled=False),
        duration=Duration(1.0, "days"))
    recipe.update(kwargs)
    return recipe


def _blob(value=1.0):
    """A dye patch in the surface layer."""
    return [[[value if k == NZ - 1 and 3 <= i < 6 and 3 <= j < 6 else 0.0
              for k in range(NZ)] for j in range(NY)] for i in range(NX)]


def _amount(model, name):
    c, h = model.tracer(name).copy(), model.h.copy()
    return sum(c[i][j][k] * h[i][j][k] for i in range(NX)
               for j in range(NY) for k in range(NZ))


def test_numbers_and_arrays_start_the_tracers():
    with rdb.Model(**_recipe(tracers=[
            IdealAge(), PassiveTracer("dye", initial=_blob()),
            PassiveTracer("cfc11", "mol m-3", initial=2.5)])) as m:
        assert {"dye", "cfc11"} <= set(m.tracer_names)
        dye = m.tracer("dye")
        assert dye[4, 4, -1] == 1.0 and dye[0, 0, 0] == 0.0
        assert m.tracer("cfc11")[0, 0, 0] == 2.5
        before = _amount(m, "dye")
        m.step(40)
        assert dye[4, 4, -1] < 1.0
        assert _amount(m, "dye") == pytest.approx(before, rel=1e-12)
        # A uniform tracer stays uniform.
        assert m.tracer("cfc11")[5, 4, 2] == pytest.approx(2.5, rel=1e-12)


def test_a_tracer_moves_as_salinity_does():
    with rdb.Model(**_recipe(
            initial_condition=[UniformInitialCondition(),
                               StratifiedInitialCondition(S_surface=33.0,
                                                          S_bottom=35.0)],
            tracers=PassiveTracer("twin"))) as m:
        m.tracer("twin")[...] = m.salinity.copy()
        m.step(40)
        twin, salt = m.tracer("twin").copy(), m.salinity.copy()
        assert max(abs(twin[i][j][k] - salt[i][j][k]) for i in range(NX)
                   for j in range(NY) for k in range(NZ)) < 1e-11


def test_a_tracer_is_a_diagnostic(tmp_path):
    with rdb.Model(**_recipe(
            tracers=PassiveTracer("dye", "kg m-3", initial=3.0),
            diagnostics=Diagnostics(every=1.0 / 24, names="dye:instant SSH",
                                    output_dir=tmp_path))) as m:
        assert "dye" in m.diagnostics.selected
        m.step(6)
        assert m.diagnostic("dye")[2, 2, 1] == pytest.approx(3.0)


def test_a_tracer_is_in_the_restart(tmp_path):
    path = tmp_path / "r.nc"
    tracers = PassiveTracer("dye", initial=_blob())
    with rdb.Model(**_recipe(tracers=tracers)) as m:
        m.step(5)
        m.write_restart(path)
        m.step(5)
        expected = m.tracer("dye").copy()
    with rdb.Model(**_recipe(tracers=PassiveTracer("dye"),
                             restart=Restart(file=path))) as m:
        m.step(5)
        assert m.tracer("dye").copy() == expected


@pytest.mark.parametrize("tracers, reason", [
    ([PassiveTracer("2dye")], "start with a letter"),
    ([PassiveTracer("dye"), PassiveTracer("dye")], "named twice"),
    ([PassiveTracer("salinity")], "tracer of the model"),
    ([PassiveTracer("a_name_that_is_too_long")], "longer than 16"),
    ([PassiveTracer(f"d{n}") for n in range(9)], "more than 8"),
    ([PassiveTracer("dye", initial=float("nan"))], "starting concentration"),
])
def test_bad_tracers_are_refused(tracers, reason):
    with pytest.raises(rdb.ConfigValidationError, match=reason):
        rdb.Model(**_recipe(tracers=tracers)).create()


def test_the_name_of_a_diagnostic_is_refused(tmp_path):
    with pytest.raises(rdb.RdbSetupError, match="'SSH' is the name"):
        rdb.Model(**_recipe(tracers=PassiveTracer("SSH"),
                            diagnostics=Diagnostics(every=0.5, output_dir=(
                                tmp_path)))).create()


def test_text_in_a_config():
    cfg = compose(tracers=[PassiveTracer("dye", "kg m-3", 0.5),
                           PassiveTracer("cfc")]).config
    assert cfg.ocean_tracers.passive == "dye: kg m-3: 0.5, cfc: 1: 0.0"
    with pytest.raises(ValueError, match="may not hold"):
        PassiveTracer("a,b")
