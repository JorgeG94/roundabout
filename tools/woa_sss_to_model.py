#!/usr/bin/env python3
"""Monthly sea-surface salinity climatology -> model-grid SSS restoring target.

Offline preprocessing helper for the ``[ocean.restore] sss_file`` of the
OM3-type 1-degree inputs (``validation_examples/ocean/global_1deg/
om3_1deg_75L.toml`` / ``om3_1deg_125L.toml``).  Not part of the model.

Source: a monthly climatology on a regular longitude-latitude grid with 1-D
``lon``/``lat`` coordinates, e.g. World Ocean Atlas 2013
(``woa13_decav_s_monthly_fulldepth_01.nc``, variable ``s_an``, practical
salinity).  The shallowest level is used as the surface value.

Steps, per month:

1. read the surface level; missing values (land, ice shelves) become NaN;
2. fill the NaN cells by repeated averaging of the valid 4-neighbours
   (periodic in longitude) until none are left, so coastal model cells that
   fall between source land points read a nearby ocean value;
3. bilinear interpolation to the model T-cell centres, which are the odd
   nodes ``x[1::2, 1::2]``, ``y[1::2, 1::2]`` of the MOM6 supergrid
   (``ocean_hgrid.nc``), longitude periodic, latitude clamped to the source
   range (the tripolar cap is handled because the target points are given in
   geographic coordinates).

Output: NetCDF ``salt(time, y, x)`` in the source units (practical salinity
for WOA; set ``[ocean.restore] sss_convention = "practical"``), float32, with
the source time axis (days, monthly, cyclic).  The model reader ignores the
reference date and wraps the axis with ``sss_time_cyclic``.

Usage::

    python3 tools/woa_sss_to_model.py ocean_hgrid.nc \\
        woa13_decav_s_monthly_fulldepth_01.nc salt_sfc_restore.nc [--var s_an]

Needs numpy and netCDF4 only.
"""

import argparse
import sys

import numpy as np
import netCDF4 as nc

LON_NAMES = ("lon", "LON", "longitude", "x", "xt", "nx")
LAT_NAMES = ("lat", "LAT", "latitude", "y", "yt", "ny")


def _find(ds, names, what):
    for n in names:
        if n in ds.variables and ds.variables[n].ndim == 1:
            return n
    sys.exit(f"woa_sss_to_model: no 1-D {what} coordinate (tried {', '.join(names)})")


def fill_missing(a, max_iter=10000):
    """Fill NaNs by repeated 4-neighbour averaging (periodic in the last axis)."""
    a = a.copy()
    for _ in range(max_iter):
        miss = np.isnan(a)
        if not miss.any():
            return a
        valid = ~miss
        v = np.where(valid, a, 0.0)
        s = np.zeros_like(a)
        c = np.zeros_like(a)
        # east / west, periodic
        for sh in (1, -1):
            s += np.roll(v, sh, axis=1)
            c += np.roll(valid, sh, axis=1)
        # north / south, not periodic
        s[1:, :] += v[:-1, :]
        c[1:, :] += valid[:-1, :]
        s[:-1, :] += v[1:, :]
        c[:-1, :] += valid[1:, :]
        upd = miss & (c > 0)
        if not upd.any():
            sys.exit("woa_sss_to_model: source field has no valid points")
        a[upd] = s[upd] / c[upd]
    sys.exit("woa_sss_to_model: fill did not converge")


def bilinear(field, lon_s, lat_s, lon_t, lat_t):
    """Bilinear interpolation from a regular lon-lat grid (lon periodic)."""
    nlon = lon_s.size
    lon0 = lon_s[0]
    dlon = (lon_s[-1] - lon_s[0]) / (nlon - 1)
    # longitude: periodic index space
    xi = np.mod(lon_t - lon0, 360.0) / dlon
    i0 = np.floor(xi).astype(int)
    wx = xi - i0
    i0 = np.mod(i0, nlon)
    i1 = np.mod(i0 + 1, nlon)
    # latitude: monotone increasing assumed (checked by the caller), clamped
    yi = np.interp(lat_t, lat_s, np.arange(lat_s.size, dtype=float))
    j0 = np.clip(np.floor(yi).astype(int), 0, lat_s.size - 2)
    wy = np.clip(yi - j0, 0.0, 1.0)
    j1 = j0 + 1
    return ((1 - wx) * (1 - wy) * field[j0, i0] + wx * (1 - wy) * field[j0, i1]
            + (1 - wx) * wy * field[j1, i0] + wx * wy * field[j1, i1])


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("hgrid", help="MOM6 supergrid file (ocean_hgrid.nc)")
    p.add_argument("source", help="monthly lon-lat climatology (e.g. WOA13 salinity)")
    p.add_argument("out", help="output file")
    p.add_argument("--var", default="s_an", help="source variable (default s_an)")
    p.add_argument("--out-var", default="salt", help="output variable (default salt)")
    args = p.parse_args()

    with nc.Dataset(args.hgrid) as g:
        x = np.asarray(g.variables["x"][:], dtype=float)
        y = np.asarray(g.variables["y"][:], dtype=float)
    lon_t = x[1::2, 1::2]
    lat_t = y[1::2, 1::2]
    ny, nx = lon_t.shape

    src = nc.Dataset(args.source)
    if args.var not in src.variables:
        sys.exit(f"woa_sss_to_model: variable '{args.var}' not in {args.source}")
    var = src.variables[args.var]
    lon_s = np.asarray(src.variables[_find(src, LON_NAMES, "longitude")][:], dtype=float)
    lat_s = np.asarray(src.variables[_find(src, LAT_NAMES, "latitude")][:], dtype=float)
    flip = lat_s[0] > lat_s[-1]
    if flip:
        lat_s = lat_s[::-1]
    if not np.allclose(np.diff(lon_s), lon_s[1] - lon_s[0]):
        sys.exit("woa_sss_to_model: source longitude is not uniformly spaced")

    tdim = var.dimensions[0]
    nt = var.shape[0]
    if var.ndim not in (3, 4):
        sys.exit(f"woa_sss_to_model: '{args.var}' must be (time[, depth], lat, lon)")
    times = (np.asarray(src.variables[tdim][:], dtype=float)
             if tdim in src.variables else np.arange(nt, dtype=float))
    tunits = (getattr(src.variables[tdim], "units", "days since 0001-01-01 00:00:00")
              if tdim in src.variables else "days since 0001-01-01 00:00:00")
    units = getattr(var, "units", "1")

    out = np.empty((nt, ny, nx), dtype=np.float32)
    for t in range(nt):
        raw = var[t, 0] if var.ndim == 4 else var[t]
        f = np.ma.filled(np.ma.masked_invalid(np.ma.asarray(raw, dtype=float)), np.nan)
        if flip:
            f = f[::-1, :]
        f = fill_missing(f)
        out[t] = bilinear(f, lon_s, lat_s, lon_t, lat_t)
        print(f"month {t + 1:2d}: min {out[t].min():7.3f}  max {out[t].max():7.3f}  "
              f"mean {out[t].mean():7.3f}")
    src.close()

    with nc.Dataset(args.out, "w", format="NETCDF4_CLASSIC") as o:
        o.createDimension("time", None)
        o.createDimension("y", ny)
        o.createDimension("x", nx)
        tv = o.createVariable("time", "f8", ("time",))
        tv.units = tunits
        tv.calendar = "noleap"
        tv[:] = times
        v = o.createVariable(args.out_var, "f4", ("time", "y", "x"))
        v.units = units
        v.long_name = "sea surface salinity restoring target"
        v[:] = out
        o.source = (f"{args.source}:{args.var} shallowest level, NaN-filled by "
                    f"neighbour averaging, bilinear to {args.hgrid} T-cell centres "
                    "(tools/woa_sss_to_model.py)")


if __name__ == "__main__":
    main()
