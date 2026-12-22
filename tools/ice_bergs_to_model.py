#!/usr/bin/env python3
"""Grounded iceberg list -> iceberg width per unit area on the model grid (standard library only).

Writes the static field ``berg_lambda(time, y, x)`` [1/m] that ``[ocean.ice_fast]
berg_file`` reads: for every model cell the summed width of the grounded icebergs
whose centre lies in it, over the cell's area.  Zero everywhere else, on land too.
The number does not depend on the grid: the width blocked in a cell of side ``dx``
is ``berg_lambda * dx`` as a fraction, which the model compares with ``berg_block``
(``berg_method = "mask"``) or turns into a holding force (``"force"``).

Iceberg list, either
  * a GeoPackage (``.gpkg``), such as Jiao et al. (2026), "Antarctic Grounded Iceberg
    Dataset Sentinel1", https://doi.org/10.25959/54sx-pt47 (a GeoPackage is an SQLite
    file; no GIS library is needed), or
  * a CSV file with a header.
The defaults of ``--lat-col --lon-col --area-col`` are the attribute names of Table 1
of that paper (``Latitude Longitude Area_Mean_km2``); its area is in km2.  A list with
measured widths gives ``--width-col`` [m] instead of the area.

Width of an iceberg of area A: the diameter of the circle of that area, ``2 sqrt(A/pi)``,
times ``--width-factor`` (default 1).  The mean width of an ellipse of the same area
and axis ratio 2 is 1.09 times that, so the circle is a lower bound that is close for
the compact icebergs that make up the list.

Every iceberg goes to the cell with the nearest centre; one farther than that cell's
own half-diagonal is outside the domain, and is counted and dropped.

``--target-cells N`` prints the ``berg_block`` that stops N cells, which is how a run is
calibrated against a published mask (Atwater et al. 2026 stop about 580 cells at 1/4
degree).  Give ``--depth`` too, else cells on model land are counted.

    python3 tools/ice_bergs_to_model.py BERGS HGRID OUT [options]

HGRID is the MOM6 supergrid of the run (``ocean_hgrid.nc``: x, y, area) in classic
NetCDF; convert a NetCDF-4 file first with ``nccopy -k 64-bit-offset``.
"""

import argparse
import csv
import math
import os
import sqlite3
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from om1deg_prepare_inputs import NC3, model_tpoints, write_nc3  # noqa: E402

R_EARTH = 6.378e6


def read_bergs(path, lat_col, lon_col, size_col, table=None):
    """[(lat, lon, size)] from a GeoPackage or a CSV file; `size` is `size_col`."""
    cols = (lat_col, lon_col, size_col)
    if path.lower().endswith((".gpkg", ".sqlite", ".db")):
        con = sqlite3.connect(f"file:{os.path.abspath(path)}?mode=ro", uri=True)
        try:
            tables = [r[0] for r in con.execute(
                "SELECT table_name FROM gpkg_contents WHERE data_type = 'features'")]
            if table is None:
                if len(tables) != 1:
                    raise SystemExit(f"{path}: give --table, one of {tables}")
                table = tables[0]
            elif table not in tables:
                raise SystemExit(f"{path}: no feature table {table!r}, only {tables}")
            quoted = '"' + table.replace('"', '""') + '"'
            have = [r[1] for r in con.execute(f"PRAGMA table_info({quoted})")]
            missing = [c for c in cols if c not in have]
            if missing:
                raise SystemExit(f"{path}: no column {missing} in {table!r}; it has {have}")
            sel = ", ".join('"' + c.replace('"', '""') + '"' for c in cols)
            rows = con.execute(f"SELECT {sel} FROM {quoted}").fetchall()
        finally:
            con.close()
    else:
        with open(path, newline="", encoding="utf-8-sig") as f:
            reader = csv.DictReader(f)
            missing = [c for c in cols if c not in (reader.fieldnames or [])]
            if missing:
                raise SystemExit(f"{path}: no column {missing}; it has {reader.fieldnames}")
            rows = [tuple(r[c] for c in cols) for r in reader]
    out = []
    for n, row in enumerate(rows, 1):
        try:
            lat, lon, size = (float(v) for v in row)
        except (TypeError, ValueError):
            raise SystemExit(f"{path}: record {n} is not numeric: {row}") from None
        if not (abs(lat) <= 90.0 and abs(lon) <= 360.0 and 0.0 < size < math.inf):
            raise SystemExit(f"{path}: record {n} is out of range (lat, lon, size): {row}")
        out.append((lat, lon, size))
    if not out:
        raise SystemExit(f"{path}: no iceberg")
    return out


def unit(lon, lat):
    lo, la = math.radians(lon), math.radians(lat)
    return (math.cos(la) * math.cos(lo), math.cos(la) * math.sin(lo), math.sin(la))


def cell_areas(hgrid, nx, ny):
    """T-cell areas [m2], flat j-major, the sums of four supergrid cells."""
    a = NC3(hgrid).read("area")
    w = 2 * nx
    return [a[2 * j * w + 2 * i] + a[2 * j * w + 2 * i + 1]
            + a[(2 * j + 1) * w + 2 * i] + a[(2 * j + 1) * w + 2 * i + 1]
            for j in range(ny) for i in range(nx)]


def half_diagonals(hgrid, nx, ny):
    """Largest centre-to-corner chord of every T cell on the unit sphere, flat j-major."""
    nc = NC3(hgrid)
    x, y = nc.read("x"), nc.read("y")
    w = 2 * nx + 1

    def node(jj, ii):
        return unit(x[jj * w + ii], y[jj * w + ii])

    def value(k):
        j, i = divmod(k, nx)
        c = node(2 * j + 1, 2 * i + 1)
        return max(math.dist(c, node(2 * j + dj, 2 * i + di)) for dj in (0, 2) for di in (0, 2))
    return value


class Nearest:
    """Nearest of a set of points on the unit sphere: a hash of cubic bins."""

    def __init__(self, points, size):
        self.size, self.points, self.bins = size, points, {}
        for k, p in enumerate(points):
            self.bins.setdefault(self._bin(p), []).append(k)

    def _bin(self, p):
        return tuple(math.floor(c / self.size) for c in p)

    def __call__(self, q):
        """(index, chord distance), or (None, inf) beyond one bin size."""
        bx, by, bz = self._bin(q)
        best, dist = None, math.inf
        for i in (-1, 0, 1):
            for j in (-1, 0, 1):
                for k in (-1, 0, 1):
                    for n in self.bins.get((bx + i, by + j, bz + k), ()):
                        d = math.dist(q, self.points[n])
                        if d < dist:
                            best, dist = n, d
        return best, dist


def lambda_field(bergs, hgrid):
    """(nx, ny, lam, area, ndropped): `bergs` = [(lat, lon, width m)], `lam` [1/m] flat j-major."""
    nx, ny, lon, lat = model_tpoints(hgrid)
    area = cell_areas(hgrid, nx, ny)
    points = [unit(lon[j][i], lat[j][i]) for j in range(ny) for i in range(nx)]
    half = half_diagonals(hgrid, nx, ny)
    find = Nearest(points, 1.5 * math.sqrt(max(area)) / R_EARTH)
    lam = [0.0] * (nx * ny)
    dropped = 0
    for blat, blon, width in bergs:
        k, dist = find(unit(blon, blat))
        if k is None or dist > 1.001 * half(k):
            dropped += 1
            continue
        lam[k] += width / area[k]
    return nx, ny, lam, area, dropped


def block_for(fractions, target):
    """The `berg_block` halfway between the target-th and the next largest blocked fraction."""
    f = sorted((v for v in fractions if v > 0.0), reverse=True)
    if target < 1 or target > len(f):
        return None
    return 0.5 * (f[target - 1] + (f[target] if target < len(f) else 0.0))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bergs")
    ap.add_argument("hgrid")
    ap.add_argument("out")
    ap.add_argument("--lat-col", default="Latitude")
    ap.add_argument("--lon-col", default="Longitude")
    ap.add_argument("--area-col", default="Area_Mean_km2", help="iceberg area [km2]")
    ap.add_argument("--width-col", help="iceberg width [m], used instead of the area")
    ap.add_argument("--width-factor", type=float, default=1.0)
    ap.add_argument("--table", help="feature table of a GeoPackage with several")
    ap.add_argument("--depth", help="model bathymetry (classic NetCDF): wet where depth > 0")
    ap.add_argument("--depth-var", default="depth")
    ap.add_argument("--berg-block", type=float, default=0.25)
    ap.add_argument("--target-cells", type=int)
    ap.add_argument("--var", default="berg_lambda")
    args = ap.parse_args(argv)
    if not args.width_factor > 0.0:
        ap.error("--width-factor must be > 0")

    raw = read_bergs(args.bergs, args.lat_col, args.lon_col,
                     args.width_col or args.area_col, args.table)
    if args.width_col:
        bergs = [(la, lo, args.width_factor * w) for la, lo, w in raw]
    else:
        bergs = [(la, lo, args.width_factor * 2.0 * math.sqrt(a * 1.0e6 / math.pi)) for la, lo, a in raw]
    nx, ny, lam, area, dropped = lambda_field(bergs, args.hgrid)

    wet = [True] * (nx * ny)
    if args.depth:
        nc = NC3(args.depth)
        if nc.shape(args.depth_var) != [ny, nx]:
            raise SystemExit(f"{args.depth}: shape {nc.shape(args.depth_var)}, the grid is {[ny, nx]}")
        wet = [d > 0.0 for d in nc.read(args.depth_var)]
    frac = [v * math.sqrt(a) if w else 0.0 for v, a, w in zip(lam, area, wet)]

    widths = [w for _, _, w in bergs]
    print(f"icebergs: {len(bergs)}, outside the domain: {dropped}; width mean "
          f"{sum(widths) / len(widths):.0f} m, max {max(widths):.0f} m")
    print(f"cells with an iceberg: {sum(v > 0.0 for v in lam)}, of them on model land: "
          f"{sum(v > 0.0 and not w for v, w in zip(lam, wet)) if args.depth else 'unknown (no --depth)'}")
    print(f"cells stopped at berg_block = {args.berg_block}: {sum(f > args.berg_block for f in frac)}")
    if args.target_cells is not None:
        block = block_for(frac, args.target_cells)
        if block is None:
            print(f"--target-cells {args.target_cells}: only {sum(f > 0.0 for f in frac)} cells hold icebergs")
        else:
            print(f"berg_block that stops {args.target_cells} cells: {block:.6g}")
            if block > 1.0:
                print("warning: the model takes berg_block in (0, 1] only; ask for more cells, or check the widths")
    write_nc3(args.out, [("time", 1), ("y", ny), ("x", nx)],
              [("time", ["time"], "d", {"units": "seconds"}, [0.0]),
               (args.var, ["time", "y", "x"], "d",
                {"units": "m-1", "long_name": "summed width of grounded icebergs per unit cell area",
                 "source": os.path.basename(args.bergs)}, lam)])
    print(f"wrote {args.out}: {args.var}({ny}, {nx})")


if __name__ == "__main__":
    main()
