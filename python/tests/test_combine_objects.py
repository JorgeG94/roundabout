"""Every keyword takes one object or a list, so modifiers reach the model."""

import pytest

import rdb
from rdb._compose import compose
from rdb.barotropic import (BarotropicSolver, Continuity, PorousBarriers,
                             WetDry)
from rdb.boundaries import Boundaries, Clamped, SpongeMap, Wall
from rdb.closures import KPP
from rdb.diagnostics import Diagnostics, Duration
from rdb.grids import FlatBottom, RectilinearGrid
from rdb.pressure import (FiniteVolumeLite, FiniteVolumeMOM6,
                          VelocityTruncation)
from rdb.vcoord import ALE, Sigma, ZStar


def _config(**kwargs):
    return compose(**kwargs).config


def test_ale_modifies_a_coordinate():
    cfg = _config(vcoord=[ZStar(), ALE(remap="ppm_h4",
                                       regrid_time_scale=3600.0)])
    assert cfg.vcoord.vcoord_type == "zstar"
    assert cfg.vcoord.remap_method == "ppm_h4"
    assert cfg.vcoord.regrid_time_scale == 3600.0
    # What was not asked for stays unwritten.
    assert "thickness_config" not in cfg.vcoord._explicit_names()
    with pytest.raises(rdb.ConfigConflictError, match="remap_method"):
        _config(vcoord=[ZStar(remap="plm"), ALE(remap="ppm")])


def test_a_coordinate_alone_leaves_the_defaults():
    cfg = _config(vcoord=Sigma())
    assert cfg.vcoord._explicit_names() == ["vcoord_type"]


def test_pressure_barotropic_and_boundaries_take_modifiers():
    cfg = _config(
        pressure=(FiniteVolumeMOM6(), VelocityTruncation(maxvel=6.0)),
        barotropic=[BarotropicSolver(auto=True), PorousBarriers()],
        boundaries=[SpongeMap(widths={"west": (3, 0.1)}),
                    Boundaries(west=Wall())])
    assert cfg.ocean_pgf.form == "fv_mom6"
    assert cfg.ocean_pgf.maxvel == 6.0
    assert cfg.ocean_bt.auto_n_inner is True
    assert cfg.ocean_porous.enable is True
    assert cfg.ocean_sponge.west_width == 3
    assert cfg.ocean_bc.west == "wall"


def test_two_choices_of_one_thing_conflict():
    with pytest.raises(rdb.ConfigConflictError):
        _config(pressure=[FiniteVolumeMOM6(), FiniteVolumeLite()])
    with pytest.raises(rdb.ConfigConflictError):
        _config(boundaries=[Boundaries(west=Wall()),
                            Boundaries(east=Clamped())])


def test_one_object_needs_no_list_and_a_class_is_refused():
    assert _config(closures=KPP()).ocean_vmix.use_kpp is True
    with pytest.raises(TypeError, match=r"KPP\(\)"):
        _config(closures=[KPP])
    with pytest.raises(TypeError, match="vcoord="):
        _config(vcoord="zstar")


def test_wet_dry_model_runs():
    model = rdb.Model(
        grid=RectilinearGrid(size=(8, 6, 3), extent=(16e3, 12e3)),
        bathymetry=FlatBottom(100.0), timestep=60.0, vcoord=[Sigma()],
        barotropic=[BarotropicSolver(auto=True), WetDry()],
        continuity=Continuity(ppm_limit_pos=True),
        closures=[KPP(enabled=False)],
        diagnostics=Diagnostics(enabled=False),
        duration=Duration(t_end=1.0, time_unit="day"))
    with model:
        model.step(3)
        assert model.config.ocean_wetdry.enable is True
        assert model.time == 180.0
