"""Mistakes that used to be accepted without effect now raise, and curated
objects built with no arguments keep the model's own numbers."""

import inspect

import pytest

import rdb
from rdb import (barotropic, boundaries, buoyancy, closures, coriolis,
                 forcing, pressure, vcoord)
from rdb._compose import _Writer, compose
from rdb._config import ALL_GROUPS
from rdb._knob import RdbDeadKnobWarning
from rdb.closures import (BryanLewisBackground, ConstantBackground,
                          ConstantViscosity, PacanowskiPhilander,
                          Smagorinsky)
from rdb.forcing import StratifiedInitialCondition
from rdb.tracers import TracerBounds


def test_misspelt_knob_raises_with_suggestion():
    cfg = rdb.Config()
    with pytest.raises(rdb.UnknownKnobError, match="did you mean 'nu_h'"):
        cfg.ocean_hvisc.nu_hh = 5.0
    with pytest.raises(AttributeError):
        cfg.ocean_hvisc.nothing_like_it = 5.0
    assert cfg.to_toml() == ""


def test_misspelt_group_raises_with_suggestion():
    cfg = rdb.Config()
    with pytest.raises(rdb.UnknownKnobError, match="did you mean 'ocean_hvisc'"):
        cfg.ocean_hvsic = 5.0


def test_group_cannot_be_replaced_by_a_value():
    cfg = rdb.Config()
    with pytest.raises(TypeError, match="set its knobs"):
        cfg.ocean_hvisc = 5.0
    fresh = type(cfg.ocean_hvisc)()
    fresh.nu_h = 7.0
    cfg.ocean_hvisc = fresh
    assert "nu_h = 7.0" in cfg.to_toml()


def test_replacing_a_field_raises(ocean_toml):
    with rdb.Model(ocean_toml) as m:
        before = m.h[0, 0, 0]
        with pytest.raises(rdb.RdbReadOnlyError, match=r"model\.h\[\.\.\.\]"):
            m.h = [[[1.0]]]
        with pytest.raises(rdb.RdbReadOnlyError, match="set_wind"):
            m.tau_x = 0.1
        with pytest.raises(rdb.RdbReadOnlyError, match="read-only"):
            m.rho = 1.0
        with pytest.raises(rdb.RdbReadOnlyError):
            m.temperature = 1.0
        assert m.h[0, 0, 0] == before


@pytest.mark.parametrize("idx", [
    (8, 0, 0), (0, 6, 0), (0, 0, 3), (-9, 0, 0), (10**9, 0, 0)])
def test_index_out_of_bounds_raises(ocean_toml, idx):
    with rdb.Model(ocean_toml) as m:
        with pytest.raises(IndexError, match="out of bounds"):
            m.temperature[idx]


def test_negative_index_counts_from_the_end(ocean_toml):
    with rdb.Model(ocean_toml) as m:
        m.temperature[7, 5, 2] = 3.5
        assert m.temperature[-1, -1, -1] == 3.5
        assert m.temperature[-8, -6, -3] == m.temperature[0, 0, 0]


def test_run_refuses_a_non_positive_every(ocean_toml):
    with rdb.Model(ocean_toml) as m:
        with pytest.raises(ValueError, match="positive"):
            m.run(steps=2, every=0, callback=lambda _m: None)
        with pytest.raises(ValueError, match="positive"):
            m.run(until=600.0, every=-1.0, callback=lambda _m: None)


def test_wrong_rdb_lib_is_an_error(monkeypatch, tmp_path):
    monkeypatch.setenv("RDB_LIB", str(tmp_path / "nowhere.so"))
    with pytest.raises(rdb.LibraryNotFoundError, match="RDB_LIB is set"):
        rdb.find_library()


def test_two_objects_disagreeing_on_a_knob_raise():
    with pytest.raises(rdb.ConfigConflictError,
                       match="ConstantViscosity.*Smagorinsky"):
        compose(closures=[ConstantViscosity(nu_h=500.0), Smagorinsky()])
    with pytest.raises(rdb.ConfigConflictError, match="pp81_nu_bg"):
        compose(closures=[PacanowskiPhilander(nu_bg=1e-3),
                          ConstantBackground()])


def test_objects_agreeing_on_a_knob_compose():
    cfg = compose(closures=[PacanowskiPhilander(),
                            ConstantBackground(kv=2e-4)]).config
    assert cfg.ocean_vmix.pp81_nu_bg == 2e-4


def test_stratified_salinity_reaches_the_model(ocean_toml):
    cfg = rdb.Config()
    StratifiedInitialCondition(S_surface=33.0, S_bottom=35.0).apply(cfg)
    text = ocean_toml.replace(
        "initial_salinity = 35.0",
        "initial_salinity = 35.0\nS_init_surface = 33.0\nS_init_bottom = 35.0")
    assert cfg.tracer.S_init_surface == 33.0
    with rdb.Model(text) as m:
        assert [m.salinity[0, 0, k] for k in range(3)] == [35.0, 34.0, 33.0]


@pytest.mark.parametrize("kw", [
    {"S_surface": 33.0}, {"T_surface": 0.0, "T_bottom": 2.0}])
def test_stratified_profile_the_model_would_drop_raises(kw):
    with pytest.raises(ValueError):
        StratifiedInitialCondition(**kw)


#: Knobs a curated object changes just by being used: its on switch, the
#: choice it stands for, and four numbers the object documents itself.
_CHOICES = {
    "enable", "use_kpp", "bkgnd_profile", "bkgnd_henyey", "harmonic_visc",
    "lateral_closure", "form", "channel_drag", "wind_config",
    "enable_components", "ic_config", "vcoord_type", "coriolis_scheme",
    "eos",
}
_DOCUMENTED = {
    ("DiffusivityLimits", "kv_max"), ("DiffusivityLimits", "kd_max"),
    ("MEKE", "gmcoeff"), ("MEKE", "frcoeff"),
    ("DensityRange", "rho_lightest"),
}


def _curated_classes():
    for mod in (barotropic, boundaries, buoyancy, closures, coriolis,
                forcing, pressure, vcoord):
        for name, cls in inspect.getmembers(mod, inspect.isclass):
            if cls.__module__ != mod.__name__ or not hasattr(cls, "apply"):
                continue
            needs_args = cls is boundaries.OceanEdgeFiles or any(
                p.default is p.empty and p.kind == p.POSITIONAL_OR_KEYWORD
                for p in inspect.signature(cls).parameters.values())
            if not needs_args:
                yield pytest.param(cls, id=name)


@pytest.mark.parametrize("cls", _curated_classes())
def test_default_arguments_keep_the_model_defaults(cls):
    cfg = rdb.Config()
    cls().apply(cfg)
    changed = []
    for attr, group in ALL_GROUPS.items():
        inst = getattr(cfg, attr)
        for name in inst._explicit_names():
            value, default = getattr(inst, name), getattr(group, name).default
            if (value != default and name not in _CHOICES
                    and (cls.__name__, name) not in _DOCUMENTED):
                changed.append(f"[{group._table}] {name} = {value!r}, "
                               f"model default {default!r}")
    assert not changed, "\n".join(changed)


def test_background_mixing_defaults():
    cfg = compose(closures=[PacanowskiPhilander(),
                            BryanLewisBackground()]).config
    text = cfg.to_toml()
    for knob in ("pp81_nu_bg", "pp81_kappa_bg", "bkgnd_prandtl"):
        assert knob not in text


def test_a_dead_knob_warning_names_the_line_of_the_user():
    with pytest.warns(RdbDeadKnobWarning) as caught:
        compose(tracers=[TracerBounds(salinity=(0.0, 40.0))])
    assert {w.filename for w in caught} == {__file__}


def test_two_objects_may_agree_on_a_nan():
    writer = _Writer(rdb.Config())
    for _ in range(2):
        scratch = rdb.Config()
        scratch.ocean_hvisc.nu_h = float("nan")
        writer.merge(scratch, "Closure")
