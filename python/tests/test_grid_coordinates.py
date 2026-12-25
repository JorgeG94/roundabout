"""Coordinates, cell sizes and in-memory supergrids."""

import math

import pytest

import rdb
from rdb.barotropic import BarotropicSolver
from rdb.closures import KPP
from rdb.coriolis import SphericalCoriolis
from rdb.diagnostics import Diagnostics
from rdb.grids import (FlatBottom, LatitudeLongitudeGrid, RectilinearGrid,
                       SupergridGrid, Topology, TripolarGrid)

RADIUS = 6.378e6


def _model(grid, **kwargs):
    kwargs.setdefault("bathymetry", FlatBottom(1000.0))
    return rdb.Model(grid=grid, timestep=60.0,
                     barotropic=BarotropicSolver(auto=True),
                     closures=[KPP(enabled=False)],
                     diagnostics=Diagnostics(enabled=False), **kwargs)


def _supergrid(lon, lat):
    """x, y, dx, dy, area of a lon-lat supergrid with these grid lines."""
    rad = math.radians
    nx, ny = len(lon) - 1, len(lat) - 1
    x = [[lo] * (ny + 1) for lo in lon]
    y = [list(lat) for _ in lon]
    dx = [[RADIUS * math.cos(rad(la)) * rad(lon[i + 1] - lon[i])
           for la in lat] for i in range(nx)]
    dy = [[RADIUS * rad(lat[j + 1] - lat[j]) for j in range(ny)]
          for _ in lon]
    area = [[RADIUS**2 * rad(lon[i + 1] - lon[i])
             * (math.sin(rad(lat[j + 1])) - math.sin(rad(lat[j])))
             for j in range(ny)] for i in range(nx)]
    return dict(x=x, y=y, dx=dx, dy=dy, area=area)


def test_lon_lat_nodes_and_cell_sizes():
    grid = LatitudeLongitudeGrid(size=(10, 6, 2), longitude=(140.0, 160.0),
                                 latitude=(-50.0, -38.0))
    with _model(grid) as m:
        assert m.lon.shape == (10, 6) and m.lon_corner.shape == (11, 7)
        assert m.lon[0, 0] == pytest.approx(141.0)
        assert m.lat[3, 5] == pytest.approx(-39.0)
        assert m.lon_corner[10, 0] == pytest.approx(160.0)
        assert "degrees_east" in repr(m.lon)

        lon, lat = m.h.nodes()
        assert lon == m.lon.copy() and lat == m.lat.copy()
        lon, lat = m.u.nodes()
        assert (len(lon), len(lon[0])) == m.u.shape[:2]
        assert (lon[2][1], lat[2][1]) == pytest.approx((144.0, -47.0))
        lon, lat = m.v.nodes()
        assert (lon[2][1], lat[2][1]) == pytest.approx((145.0, -48.0))

        assert m.dy[0, 0] == pytest.approx(RADIUS * math.radians(2.0))
        assert m.dx[0, 0] == pytest.approx(
            RADIUS * math.radians(2.0) * math.cos(math.radians(-49.0)),
            rel=1e-3)
        assert m.area[4, 4] == pytest.approx(m.dx[4, 4] * m.dy[4, 4],
                                             rel=1e-3)
        assert m.dy_u.shape == (11, 6) and m.dy_u[0, 2] == 0.0
        assert m.dy_u[5, 2] > 0.0
        assert m.dx_v.shape == (10, 7)


def test_cartesian_nodes_are_metres():
    grid = RectilinearGrid(size=(8, 6, 2), x=(-4.0, 4.0), y=(0.0, 3.0),
                           axis_units="km")
    with _model(grid) as m:
        x, y = m.h.nodes()
        assert (x[0][0], y[0][0]) == pytest.approx((-3500.0, 250.0))
        x, y = m.u.nodes()
        assert (x[8][5], y[8][5]) == pytest.approx((4000.0, 2750.0))
        with pytest.raises(rdb.RdbUnsupportedError, match="nodes"):
            m.lon
        assert m.area[0, 0] == pytest.approx(1000.0 * 500.0)
        with pytest.raises(rdb.RdbReadOnlyError):
            m.area[...] = 1.0
        assert {"area", "lon", "z"} <= set(dir(m))


def test_z_is_the_layer_centre_height():
    grid = RectilinearGrid(size=(8, 6, 4), extent=(8e3, 6e3))
    with _model(grid) as m:
        assert m.z[2][2] == pytest.approx([-875.0, -625.0, -375.0, -125.0])


def test_tripolar_face_nodes_do_not_jump_across_the_date_line():
    with _model(TripolarGrid(size=(36, 24, 2))) as m:
        lon, _ = m.v.nodes()
        corner = m.lon_corner.copy()
        for i in range(36):
            for j in range(12):     # below the join the lines are straight
                step = (lon[i][j] - corner[i][j]) % 360.0
                assert step == pytest.approx(5.0)


def test_supergrid_from_arrays_matches_the_lon_lat_grid():
    nx, ny = 10, 6
    lon = [140.0 + i for i in range(2 * nx + 1)]
    lat = [-50.0 + j for j in range(2 * ny + 1)]
    with _model(SupergridGrid(size=(nx, ny, 2), **_supergrid(lon, lat)),
                coriolis=SphericalCoriolis()) as m:
        got = m.lon.copy(), m.lat.copy(), m.area.copy()
        m.step(2)
    with _model(LatitudeLongitudeGrid(size=(nx, ny, 2),
                                      longitude=(140.0, 160.0),
                                      latitude=(-50.0, -38.0))) as m:
        want = m.lon.copy(), m.lat.copy(), m.area.copy()
    for a, b in zip(got, want):
        for row_a, row_b in zip(a, b):
            assert row_a == pytest.approx(row_b, rel=1e-3)


def test_stretched_periodic_supergrid():
    nx, ny = 12, 8
    lon = [15.0 * i for i in range(2 * nx + 1)]
    lat = [-70.0]
    for j in range(2 * ny):
        lat.append(lat[-1] + 0.5 * 1.1**j)
    grid = SupergridGrid(size=(nx, ny, 2), **_supergrid(lon, lat),
                         topology=(Topology.PERIODIC, Topology.BOUNDED))
    with _model(grid, coriolis=SphericalCoriolis()) as m:
        assert m.dy[0, ny - 1] > 3.0 * m.dy[0, 0]
        assert m.config.ocean_bc.west == "periodic"
        m.set_wind(0.1, 0.0)
        m.step(5)
        assert m.u[0, 3, 1] != 0.0
        assert m.u[0, 3, 1] == pytest.approx(m.u[nx, 3, 1])


def test_tripolar_supergrid_from_arrays(tmp_path):
    """The fold row of a model built from arrays pairs up as it must: the
    flow through a north face is minus that through its mirror image."""
    nx, ny = 12, 8
    lon = [15.0 * i for i in range(2 * nx + 1)]
    lat = [60.0 + j for j in range(2 * ny + 1)]
    grid = SupergridGrid(size=(nx, ny, 2), **_supergrid(lon, lat),
                         topology=(Topology.PERIODIC, Topology.BOUNDED),
                         north_fold=True)
    with _model(grid, coriolis=SphericalCoriolis()) as m:
        assert m.config.ocean_bc.north == "tripolar_fold"
        m.set_wind([[0.1 * math.sin(i + j) for j in range(ny)]
                    for i in range(nx + 1)], 0.05)
        m.step(5)
        fold = [m.v[i, ny, 1] for i in range(nx)]
        assert max(map(abs, fold)) > 0.0
        assert fold == pytest.approx([-v for v in reversed(fold)], abs=1e-12)


def test_supergrid_arguments_are_checked():
    arrays = _supergrid([0.0, 1.0, 2.0], [0.0, 1.0, 2.0])
    with pytest.raises(ValueError, match="all five"):
        SupergridGrid(size=(1, 1, 1), x=arrays["x"])
    with pytest.raises(ValueError, match="all five"):
        SupergridGrid(size=(1, 1, 1), file="a.nc", **arrays)
    with pytest.raises(ValueError, match="north_fold"):
        SupergridGrid(size=(1, 1, 1), north_fold=True, **arrays)
