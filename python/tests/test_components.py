"""Sea ice, ice shelves, biogeochemistry and file forcing as objects."""

import pytest

import _netcdf3
import rdb
from rdb._compose import compose
from rdb.barotropic import BarotropicSolver
from rdb.biogeochemistry import WombatLite
from rdb.boundaries import (Boundaries, Flather, IceBoundaries, IceInflow,
                            OceanEdgeFiles)
from rdb.buoyancy import LinearEquationOfState, Wright1997
from rdb.cavity import BasalMelt, IceShelf, TopDrag
from rdb.coriolis import SphericalCoriolis
from rdb.diagnostics import Diagnostics, Duration
from rdb.forcing import (AtmosphericPressure, BuoyancyRestoring,
                         ConstantWind, FileForcing, JRA55do,
                         ShortwavePenetration, SurfaceFluxComponents, UniformInitialCondition)
from rdb.grids import FlatBottom, LatitudeLongitudeGrid, RectilinearGrid
from rdb.ice import InitialIce, LandfastIce, SeaIce, SuspendedFrazil
from rdb.pressure import FiniteVolumeMOM6
from rdb.vcoord import Sigma


def _polar(**kwargs):
    recipe = dict(
        grid=LatitudeLongitudeGrid(size=(12, 10, 3), longitude=(20.0, 23.0),
                                   latitude=(70.0, 72.5)),
        bathymetry=FlatBottom(depth=100.0), timestep=600.0, vcoord=Sigma(),
        coriolis=SphericalCoriolis(), barotropic=BarotropicSolver(auto=True),
        initial_condition=UniformInitialCondition(temperature=-1.0, salinity=34.0),
        diagnostics=Diagnostics(enabled=False),
        duration=Duration(1.0, "days", start_date="2000-01-01"))
    recipe.update(kwargs)
    return recipe


@pytest.mark.parametrize("ice", [
    SeaIce(transport=True, dynamics=True, ncat=5),
    SeaIce("cice", transport=True, dynamics=True, ncat=5, nilyr=4,
           hfreeze=10.0, thermo=dict(update_ocn_f=True),
           rheology=dict(advection="upwind", ndte=40),
           atmosphere=dict(uni_tas=255.0, uni_rlds=170.0, uni_uas=10.0)),
], ids=["sis2", "cice"])
def test_moving_sea_ice(ice):
    with rdb.Model(**_polar(
            sea_ice=[ice, InitialIce(1.0, concentration=0.6, snow=0.1,
                                     temperature=-8.0)],
            forcing=[SurfaceFluxComponents(), ConstantWind(0.1)])) as m:
        assert m.ice_volume[5, 5] == pytest.approx(0.6)
        assert m.snow_volume[5, 5] == pytest.approx(0.06)
        m.step(6)
        assert abs(m.ice_u[6, 5]) > 1e-4


def test_cice_needs_three_ghost_cells():
    ice = dict(sea_ice=SeaIce("cice", ncat=5, nilyr=4))
    assert compose(**_polar(**ice)).config.grid.nghost == 3
    grid = LatitudeLongitudeGrid(size=(12, 10, 3), longitude=(20.0, 23.0),
                                 latitude=(70.0, 72.5), halo=2)
    with pytest.raises(rdb.RdbUnsupportedError, match="cice=True"):
        compose(**_polar(grid=grid, **ice))


def test_a_refused_ice_configuration_says_why():
    with pytest.raises(rdb.ConfigValidationError, match="ncat >= 2"):
        rdb.Model(**_polar(sea_ice=SeaIce("cice", ncat=1),
                           forcing=SurfaceFluxComponents())).create()


def test_initial_ice_by_latitude():
    with rdb.Model(**_polar(
            sea_ice=[SeaIce(), InitialIce(2.0, north_of=71.2)],
            forcing=SurfaceFluxComponents())) as m:
        ice = m.ice_concentration
        assert ice[5, 0] == 0.0
        assert ice[5, 9] == pytest.approx(1.0)
    with pytest.raises(ValueError, match="concentration"):
        InitialIce(1.0, concentration=0.5, north_of=70.0)


def test_ice_companions_reach_their_groups(tmp_path):
    edge = tmp_path / "ice.nc"
    edge.touch()
    cfg = compose(
        sea_ice=[SeaIce(), LandfastIce(berg_file="bergs.nc"),
                 SuspendedFrazil()],
        boundaries=[Boundaries(west=Flather(), east=Flather()),
                    IceBoundaries(west=IceInflow(0.8, 1.5, snow=0.2),
                                  east="zero_gradient", south=edge)]).config
    assert cfg.ocean_ice_fast.berg_file == "bergs.nc"
    assert cfg.ocean_ice_frazil.enable is True
    assert cfg.ocean_ice_obc.west == "prescribed"
    assert cfg.ocean_ice_obc.west_conc == 0.8
    assert cfg.ocean_ice_obc.west_h_ice == 1.5
    assert cfg.ocean_ice_obc.east == "zero_gradient"
    assert cfg.ocean_ice_obc.south == "file"
    assert cfg.ocean_ice_obc.south_file == str(edge)


def test_ice_shelf_cavity():
    with rdb.Model(
            grid=RectilinearGrid(size=(16, 6, 8), extent=(32e3, 12e3)),
            bathymetry=FlatBottom(depth=720.0), timestep=300.0,
            vcoord=Sigma(), pressure=FiniteVolumeMOM6(p_top_in_bc=True),
            buoyancy=LinearEquationOfState(),
            barotropic=BarotropicSolver(auto=True),
            initial_condition=UniformInitialCondition(temperature=1.0, salinity=34.5),
            forcing=SurfaceFluxComponents(),
            ice_shelf=[IceShelf(depth=300.0, h_min_cavity=40.0),
                       BasalMelt(),
                       TopDrag(cd=2.5e-3)],
            diagnostics=Diagnostics(enabled=False)) as m:
        assert m.ice_shelf_draft[8, 3] == pytest.approx(300.0)
        before = m.temperature[8, 3, -1]
        m.step(12)
        # Water warmer than freezing melts the base and cools.
        assert m.temperature[8, 3, -1] < before


def test_sloping_ice_base():
    cfg = compose(ice_shelf=IceShelf(depth=300.0, slope=1e-3,
                                     draft_x0=0.0)).config
    assert cfg.ocean_cavity_dyn.draft_config == "linear"
    for bad in (dict(), dict(depth=1.0, file="x.nc"),
                dict(depth=1.0, slope=1e-3)):
        with pytest.raises(ValueError):
            IceShelf(**bad)
    with pytest.raises(rdb.RdbIOError):
        IceShelf(file="nowhere.nc")


def test_wombatlite():
    with rdb.Model(**_polar(
            buoyancy=Wright1997(),
            forcing=[SurfaceFluxComponents(),
                     ShortwavePenetration(source="q_sw")],
            biogeochemistry=WombatLite(initial=dict(
                no3=3e-5, phy=3e-7, phyfe=3e-12, o2=2e-4, zoo=2e-7,
                zoofe=2e-12, dic=2.25e-3, alk=2.4e-3, fe=5e-10,
                pchl=3e-9)))) as m:
        assert "no3" in m.tracer_names
        assert m.tracer("dic")[5, 5, 2] == pytest.approx(2.25e-3)
        phy = m.tracer("phy")[5, 5, 2]
        m.step(6)
        assert m.tracer("phy")[5, 5, 2] != phy


@pytest.mark.parametrize("make, hint", [
    (lambda: SeaIce(hfreze=1.0), "hfreeze"),
    (lambda: SeaIce(rheology=dict(ndt=1)), "ndte"),
    (lambda: BasalMelt(gama_t=1.0), "gamma_t"),
    (lambda: WombatLite(initial=dict(no33=1.0)), "ic_uniform_no3"),
    (lambda: SurfaceFluxComponents(freshwatr="mass"), "freshwater"),
])
def test_misspelt_options_raise(make, hint):
    with pytest.raises(TypeError, match=hint):
        make()


def _atmosphere(tmp_path):
    """Two days of a uniform, cold and windy atmosphere, one list per
    variable."""
    lon = [15.0 + 1.5 * i for i in range(10)]
    lat = [66.0 + 1.5 * j for j in range(8)]
    values = dict(tas=258.0, huss=1e-3, uas=8.0, vas=0.0, psl=1.0e5,
                  rlds=200.0, rsds=0.0, prra=0.0, prsn=0.0)
    lists = {}
    for name, value in values.items():
        rad = name in ("rlds", "rsds", "prra", "prsn")
        times = [(i + (0.5 if rad else 0.0)) * 0.125 for i in range(17)]
        nc = tmp_path / f"{name}.nc"
        _netcdf3.write(
            nc, dict(lon=10, lat=8, bnds=2, time=17),
            dict(lon=(("lon",), lon, {}), lat=(("lat",), lat, {}),
                 lon_bnds=(("lon", "bnds"),
                           [x + d for x in lon for d in (-0.75, 0.75)], {}),
                 lat_bnds=(("lat", "bnds"),
                           [y + d for y in lat for d in (-0.75, 0.75)], {}),
                 time=(("time",), times,
                       {"units": "days since 2000-01-01 00:00:00"}),
                 **{name: (("time", "lat", "lon"), [value] * (17 * 80),
                           {})}))
        lists[name] = tmp_path / f"{name}.txt"
        lists[name].write_text(f"{nc}\n")
    return lists


def test_jra_atmosphere_cools_and_drives_the_ocean(tmp_path):
    _atmosphere(tmp_path)
    with rdb.Model(**_polar(
            buoyancy=Wright1997(),
            initial_condition=UniformInitialCondition(temperature=2.0, salinity=34.0),
            forcing=[SurfaceFluxComponents(freshwater="mass"),
                     JRA55do(tmp_path),
                     AtmosphericPressure(atm_load=True)])) as m:
        m.step(12)
        assert m.temperature[5, 5, -1] < 2.0
        assert m.u[6, 5, -1] > 1e-3


_CICE = dict(transport=True, dynamics=True, ncat=5, nilyr=4, hfreeze=10.0,
             thermo=dict(update_ocn_f=True),
             rheology=dict(advection="upwind"))


def test_ice_enters_through_an_open_edge(tmp_path):
    """The sea ice example of the guide."""
    _atmosphere(tmp_path)
    with rdb.Model(**_polar(
            buoyancy=Wright1997(),
            sea_ice=[SeaIce("cice", **_CICE), InitialIce(1.0, 0.5)],
            forcing=[SurfaceFluxComponents(freshwater="mass"),
                     JRA55do(tmp_path),
                     AtmosphericPressure(ice_load=True,
                                         obc_inverse_barometer=True)],
            boundaries=[Boundaries(west=Flather(), east=Flather()),
                        IceBoundaries(west=IceInflow(0.9, 1.5),
                                      east="zero_gradient")])) as m:
        m.step(72)
        ice = m.ice_concentration
        # The wind blows eastward: more ice comes in than was there.
        assert ice[0, 5] > ice[5, 5] + 0.01


def test_frazil_forms_in_the_water(tmp_path):
    _atmosphere(tmp_path)
    with rdb.Model(**_polar(
            buoyancy=Wright1997(),
            initial_condition=UniformInitialCondition(-1.86, 34.0),
            sea_ice=[SeaIce("cice", **_CICE), SuspendedFrazil()],
            forcing=[SurfaceFluxComponents(freshwater="mass"),
                     JRA55do(tmp_path),
                     AtmosphericPressure(ice_load=True)])) as m:
        m.step(12)
        assert max(max(column) for row in m.tracer("frazil_conc").copy()
                   for column in row) > 0.0


def test_jra_atmosphere_refuses_missing_lists(tmp_path):
    lists = _atmosphere(tmp_path)
    del lists["psl"]
    with pytest.raises(rdb.RdbIOError, match="psl"):
        JRA55do(lists)
    with pytest.raises(ValueError, match="tair"):
        JRA55do(dict(lists, tair="x"))


def test_salinity_restored_to_a_map(tmp_path):
    nc = tmp_path / "sss.nc"
    _netcdf3.write(
        nc, dict(x=12, y=10, time=2),
        dict(time=(("time",), [0.0, 86400.0 * 30],
                   {"units": "seconds since 2000-01-01 00:00:00"}),
             salt=(("time", "y", "x"), [30.0] * 240, {})))
    with rdb.Model(**_polar(forcing=[
            SurfaceFluxComponents(freshwater="virtual"),
            BuoyancyRestoring(sss_file=nc, sss_var="salt",
                              piston_s=1e-4)])) as m:
        m.step(12)
        assert m.salinity[5, 5, -1] < 34.0
    with pytest.raises(ValueError, match="not"):
        BuoyancyRestoring(sss=34.0, sss_file=nc, piston_s=1e-4)


def test_ocean_edge_files_and_runoff(tmp_path):
    f = tmp_path / "data.nc"
    f.touch()
    cfg = compose(
        forcing=[SurfaceFluxComponents(freshwater="mass"),
                 FileForcing(lrunoff=(f, "friver"))],
        boundaries=[Boundaries(west=Flather()),
                    OceanEdgeFiles(west=f, var_ssh="")]).config
    assert cfg.ocean_dataovr.lrunoff_file == str(f)
    assert cfg.ocean_dataovr.lrunoff_var == "friver"
    assert cfg.ocean_obc_data.west_file == str(f)
    assert cfg.ocean_obc_data.var_ssh == ""
    with pytest.raises(rdb.RdbIOError):
        OceanEdgeFiles(west="nowhere.nc")
    with pytest.raises(ValueError):
        OceanEdgeFiles()


def _month(tmp_path, name, dims, variables):
    """A file with two records, a month apart."""
    path = tmp_path / name
    time = {"time": (("time",), [0.0, 30.0],
                     {"units": "days since 2000-01-01 00:00:00"})}
    _netcdf3.write(path, dict(dims, time=2), dict(time, **variables))
    return path


def test_a_river_freshens_its_mouth(tmp_path):
    flow = [0.0] * 120
    flow[5 * 12 + 4] = 0.05     # kg m-2 s-1, at i = 4, j = 5
    f = _month(tmp_path, "river.nc", dict(x=12, y=10),
               {"friver": (("time", "y", "x"), flow * 2, {})})
    with rdb.Model(**_polar(forcing=[
            SurfaceFluxComponents(freshwater="mass"),
            FileForcing(lrunoff=(f, "friver"))])) as m:
        m.step(6)
        salt = m.salinity
        assert salt[4, 5, -1] < 33.99
        assert salt[10, 1, -1] == pytest.approx(34.0, abs=1e-6)


def test_water_from_an_edge_file_comes_in(tmp_path):
    dims = dict(x=1, y=10, depth=2)
    layers = ("time", "depth", "y", "x")
    f = _month(tmp_path, "west.nc", dims, {
        "depth": (("depth",), [0.0, 200.0], {}),
        "temp": (layers, [3.0] * 40, {}), "salt": (layers, [35.0] * 40, {}),
        "u": (layers, [0.2] * 40, {})})
    with rdb.Model(**_polar(boundaries=[
            Boundaries(west=Flather(), east=Flather()),
            OceanEdgeFiles(west=f, var_ssh="")])) as m:
        m.step(24)
        # -1 degC and 34 mixed with 3 degC and 35: the same share of both.
        share = (m.temperature[0, 5, 1] + 1.0) / 4.0
        assert share > 0.1
        assert m.salinity[0, 5, 1] - 34.0 == pytest.approx(share, rel=1e-3)
        assert m.temperature[11, 5, 1] == pytest.approx(-1.0, abs=0.1)


def test_grounded_icebergs_hold_the_ice(tmp_path):
    _atmosphere(tmp_path)
    bergs = [0.0] * 120
    bergs[5 * 12 + 6] = 1.0     # 1/m: far above the threshold
    f = _month(tmp_path, "bergs.nc", dict(x=12, y=10),
               {"berg_lambda": (("time", "y", "x"), bergs * 2, {})})
    with rdb.Model(**_polar(
            buoyancy=Wright1997(),
            sea_ice=[SeaIce("cice", **_CICE), InitialIce(0.9, 0.5),
                     LandfastIce(berg_file=f)],
            forcing=[SurfaceFluxComponents(freshwater="mass"),
                     JRA55do(tmp_path),
                     AtmosphericPressure(ice_load=True)])) as m:
        m.step(6)
        assert m.ice_u[6, 5] == 0.0 and m.ice_u[7, 5] == 0.0
        assert abs(m.ice_u[3, 2]) > 1e-4
