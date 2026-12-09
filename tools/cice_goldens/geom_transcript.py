#!/usr/bin/env python3
"""Stdlib-only transcript of the incremental-remapping GEOMETRY (D10.3).

Departure points with the midpoint correction (Dukowicz and Baumgardner 2000)
and the departure-region triangle table with the edge flux adjustment
(Lipscomb and Hunke 2004), written straight from the published algorithm as
if-ladders over plain floats, independent of the Fortran module.  Run it to
print the numbers embedded in tests/test_cice_remap_geom.F90.

Conventions (match the module docstring): north-edge frame, CL=(-.5,0),
CR=(.5,0); labels TL TR BL BR TC BC; the east edge uses the frame turned by
90 degrees and the offsets of EAST_OFF.
"""
import math

PUNY = 1.0e-11
NORTH_OFF = {'TL': (-1, 1), 'TR': (1, 1), 'BL': (-1, 0), 'BR': (1, 0), 'TC': (0, 1), 'BC': (0, 0)}
EAST_OFF = {'TL': (1, 1), 'TR': (1, -1), 'BL': (0, 1), 'BR': (0, -1), 'TC': (1, 0), 'BC': (0, 0)}


def departure_point(uc, vc, dxu, dyu, dt, i, j):
    """dp (m) at corner (i,j); uc, vc, dxu, dyu are dicts keyed by (i,j)."""
    u, v = uc[i, j], vc[i, j]
    if u == 0.0 and v == 0.0:
        return 0.0, 0.0
    sx = -dt * u / dxu[i, j]
    sy = -dt * v / dyu[i, j]
    mpx, mpy = 0.5 * sx, 0.5 * sy
    if mpx >= 0 and mpy >= 0:
        i2, j2, mx, my = i + 1, j + 1, mpx - .5, mpy - .5
    elif mpx < 0 and mpy < 0:
        i2, j2, mx, my = i, j, mpx + .5, mpy + .5
    elif mpx >= 0 and mpy < 0:
        i2, j2, mx, my = i + 1, j, mpx - .5, mpy + .5
    else:
        i2, j2, mx, my = i, j + 1, mpx + .5, mpy - .5

    def bil(f):
        return (f[i2 - 1, j2 - 1] * (mx - .5) * (my - .5) - f[i2, j2 - 1] * (mx + .5) * (my - .5)
                + f[i2, j2] * (mx + .5) * (my + .5) - f[i2 - 1, j2] * (mx - .5) * (my + .5))
    return -dt * bil(uc), -dt * bil(vc)


def tri_area(t, f):
    (x1, y1), (x2, y2), (x3, y3) = t
    return 0.5 * ((x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1)) * f


def locate(efa, dl, dr, fc, f_tl, f_bl, f_tr, f_br, f_l, f_r, edgearea, edge='north'):
    """dl, dr: scaled displacements (dx, dy) in the edge frame.  Returns
    (list of (label, verts_in_edge_frame, area)), areasum."""
    xcl, ycl, xcr, ycr = -.5, 0.0, .5, 0.0
    xdl, ydl = xcl + dl[0], ycl + dl[1]
    xdr, ydr = xcr + dr[0], ycr + dr[1]
    xdm, ydm = .5 * (xdr + xdl), .5 * (ydr + ydl)
    xil = xcl
    yil = (xcl * (ydm - ydl) + xdm * ydl - xdl * ydm) / (xdm - xdl)
    xir = xcr
    yir = (xcr * (ydr - ydm) - xdm * ydr + xdr * ydm) / (xdr - xdm)
    md = (ydr - ydl) / (xdr - xdl)
    xic = xdl - ydl / md if abs(md) > PUNY else 0.0
    yic = 0.0
    xicl = xicr = xic
    yicl = yicr = yic
    T = {}   # group -> (label, verts, factor)

    def put(g, label, p1, p2, p3, f):
        T[g] = (label, (p1, p2, p3), f)
    CL, CR, IC = (xcl, ycl), (xcr, ycr), (xic, yic)
    DL, DR = (xdl, ydl), (xdr, ydr)
    IL, IR = (xil, yil), (xir, yir)
    if yil > 0 and xdl < xcl and ydl >= 0:
        put(1, 'TL', CL, IL, DL, -f_tl)
    elif yil < 0 and xdl < xcl and ydl < 0:
        put(1, 'BL', CL, DL, IL, f_bl)
    elif yil < 0 and xdl < xcl and ydl >= 0:
        put(1, 'TL', CL, DL, IC, f_l)
        put(3, 'BL', CL, IC, IL, f_bl)
    elif yil > 0 and xdl < xcl and ydl < 0:
        put(3, 'TL', CL, IL, IC, -f_tl)
        put(1, 'BL', CL, IC, DL, -f_l)
    if yir > 0 and xdr >= xcr and ydr >= 0:
        put(2, 'TR', CR, DR, IR, -f_tr)
    elif yir < 0 and xdr >= xcr and ydr < 0:
        put(2, 'BR', CR, IR, DR, f_br)
    elif yir < 0 and xdr >= xcr and ydr >= 0:
        put(2, 'TR', CR, IC, DR, f_r)
        put(3, 'BR', CR, IR, IC, f_br)
    elif yir > 0 and xdr >= xcr and ydr < 0:
        put(3, 'TR', CR, IC, IR, -f_tr)
        put(2, 'BR', CR, DR, IC, -f_r)
    if xdl < xcl:
        xdl, ydl = xil, yil
    if xdr > xcr:
        xdr, ydr = xir, yir
    if efa:
        a1, a2, a3 = (tri_area(T[g][1], T[g][2]) if g in T else 0.0 for g in (1, 2, 3))
        if ydl * ydr >= 0:
            ac = edgearea - a1 - a2 - a3
            w1 = 2 * ac / fc + (xdr - xcl) * ydl + (xcr - xdl) * ydr
            w2 = (xdr - xdl) ** 2 + (ydr - ydl) ** 2
            w1 /= w2
            xdm += (ydr - ydl) * w1
            ydm -= (xdr - xdl) * w1
            mdl = (ydm - ydl) / (xdm - xdl)
            mdr = (ydr - ydm) / (xdr - xdm)
            xicl = xdl - ydl / mdl if abs(mdl) > PUNY else 0.0
            xicr = xdr - ydr / mdr if abs(mdr) > PUNY else 0.0
            yicl = yicr = 0.0
        elif xic < 0 and xic > xcl:
            xicl, yicl = xic, yic
            xdm, ydm = .5 * (xdr + xicl), .5 * ydr
            a4 = .5 * (xcl - xic) * ydl * fc
            ac = edgearea - a1 - a2 - a3 - a4
            w1 = 2 * ac / fc + (xcr - xic) * ydr
            w2 = (xdr - xic) ** 2 + ydr ** 2
            w1 /= w2
            xdm += ydr * w1
            ydm -= (xdr - xic) * w1
            mdr = (ydr - ydm) / (xdr - xdm)
            xicr = xdr - ydr / mdr if abs(mdr) > PUNY else 0.0
            yicr = 0.0
        elif xic >= 0 and xic < xcr:
            xicr, yicr = xic, yic
            xdm, ydm = .5 * (xicr + xdl), .5 * ydl
            a4 = .5 * (xic - xcr) * ydr * fc
            ac = edgearea - a1 - a2 - a3 - a4
            w1 = 2 * ac / fc + (xic - xcl) * ydl
            w2 = (xic - xdl) ** 2 + ydl ** 2
            w1 /= w2
            xdm -= ydl * w1
            ydm -= (xic - xdl) * w1
            mdl = (ydm - ydl) / (xdm - xdl)
            xicl = xdl - ydl / mdl if abs(mdl) > PUNY else 0.0
            yicl = 0.0
    DL, DR, DM = (xdl, ydl), (xdr, ydr), (xdm, ydm)
    ICL, ICR = (xicl, yicl), (xicr, yicr)
    c = None
    if ydl >= 0 and ydr >= 0 and ydm >= 0:
        c = [('TC', CL, CR, DL, -fc), ('TC', CR, DR, DL, -fc), ('TC', DL, DR, DM, -fc)]
    elif ydl >= 0 and ydr >= 0 and ydm < 0:
        c = [('TC', CL, ICL, DL, -fc), ('TC', CR, DR, ICR, -fc), ('BC', ICR, ICL, DM, fc)]
    elif ydl <= 0 and ydr <= 0 and ydm <= 0:
        c = [('BC', CL, DL, CR, fc), ('BC', CR, DL, DR, fc), ('BC', DL, DM, DR, fc)]
    elif ydl <= 0 and ydr <= 0 and ydm > 0:
        c = [('BC', CL, DL, ICL, fc), ('BC', CR, ICR, DR, fc), ('TC', ICL, ICR, DM, -fc)]
    elif ydl > 0 and ydr < 0:
        if xic >= 0 and ydm >= 0:
            c = [('TC', CL, ICR, DL, -fc), ('BC', CR, ICR, DR, fc), ('TC', DL, ICR, DM, -fc)]
        elif xic >= 0:
            c = [('TC', CL, ICL, DL, -fc), ('BC', CR, ICR, DR, fc), ('BC', ICR, ICL, DM, fc)]
        elif ydm < 0:
            c = [('TC', CL, ICL, DL, -fc), ('BC', CR, ICL, DR, fc), ('BC', DR, ICL, DM, fc)]
        else:
            c = [('TC', CL, ICL, DL, -fc), ('BC', CR, ICR, DR, fc), ('TC', ICL, ICR, DM, -fc)]
    elif ydl < 0 and ydr > 0:
        if xic < 0 and ydm >= 0:
            c = [('BC', CL, DL, ICL, fc), ('TC', CR, DR, ICL, -fc), ('TC', ICL, DR, DM, -fc)]
        elif xic < 0:
            c = [('BC', CL, DL, ICL, fc), ('TC', CR, DR, ICR, -fc), ('BC', ICR, ICL, DM, fc)]
        elif ydm < 0:
            c = [('BC', CL, DL, ICR, fc), ('TC', CR, DR, ICR, -fc), ('BC', ICR, DL, DM, fc)]
        else:
            c = [('BC', CL, DL, ICL, fc), ('TC', CR, DR, ICR, -fc), ('TC', ICL, ICR, DM, -fc)]
    for k, (lab, p1, p2, p3, f) in enumerate(c):
        T[4 + k] = (lab, (p1, p2, p3), f)
    out = []
    asum = 0.0
    off = NORTH_OFF if edge == 'north' else EAST_OFF
    for g in sorted(T):
        lab, verts, f = T[g]
        a = tri_area(verts, f)
        if abs(a) < 1e-16 * fc:
            continue
        di, dj = off[lab]
        tv = []
        for (x, y) in verts:
            if edge == 'north':
                tv.append((x - di, y + .5 - dj))
            else:
                tv.append((y + .5 - di, -x - dj))
        out.append((g, lab, (di, dj), tv, a))
        asum += a
    return out, asum


EDGE_CASES = [
    ('A_tc_pure', 1, (0.02, 0.18), (-0.05, 0.22), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, 0.12e8, 'north'),
    ('B_bc_pure_noefa', 0, (0.03, -0.20), (0.05, -0.10), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, 0.0, 'north'),
    ('C_cross_axis_efa', 1, (-0.10, 0.25), (0.05, -0.15), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, 0.03e8, 'north'),
    ('D_side_corner_efa', 1, (-0.40, 0.30), (0.35, -0.45), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, 0.02e8, 'north'),
    ('E_east_efa', 1, (-0.15, 0.20), (-0.05, 0.12), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, 0.15e8, 'east'),
    ('F_channel_efa', 1, (0.0, 0.0), (0.0, 0.0), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, 0.2e8, 'north'),
    ('G_rare_dm_efa', 1, (0.0, 0.05), (0.0, 0.05), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, -0.2e8, 'north'),
]


def main():
    # departure points: a 4x4 patch of corner velocities, dxu=dyu varying
    uc, vc, dxu, dyu = {}, {}, {}, {}
    for i in range(1, 5):
        for j in range(1, 5):
            uc[i, j] = 0.30 + 0.05 * i - 0.02 * j + 0.01 * i * j
            vc[i, j] = -0.20 + 0.03 * i + 0.04 * j - 0.01 * i * j
            dxu[i, j] = 1.0e4 * (1.0 + 0.05 * i)
            dyu[i, j] = 1.0e4 * (1.0 + 0.04 * j)
    dt = 9000.0
    print("DEPARTURE (i,j) dpx dpy")
    for (i, j) in [(2, 2), (3, 2), (2, 3), (3, 3)]:
        dx, dy = departure_point(uc, vc, dxu, dyu, dt, i, j)
        print("  %d %d %.17e %.17e" % (i, j, dx, dy))
    # an all-negative patch (other quadrant)
    uc2 = {k: -v for k, v in uc.items()}
    vc2 = {k: -0.7 * v for k, v in vc.items()}
    dx, dy = departure_point(uc2, vc2, dxu, dyu, dt, 2, 2)
    print("  neg 2 2 %.17e %.17e" % (dx, dy))
    dx, dy = departure_point(uc2, {k: -v for k, v in vc2.items()}, dxu, dyu, dt, 3, 2)
    print("  mixed 3 2 %.17e %.17e" % (dx, dy))

    cases = EDGE_CASES
    _unused = [
        ('A_tc_pure', 1, (0.02, 0.18), (-0.05, 0.22), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, 0.12e8, 'north'),
        ('B_bc_pure_noefa', 0, (0.03, -0.20), (0.05, -0.10), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, 0.0, 'north'),
        ('C_cross_axis_efa', 1, (-0.10, 0.25), (0.05, -0.15), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, 0.03e8, 'north'),
        ('D_side_corner_efa', 1, (-0.40, 0.30), (0.35, -0.45), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, 0.02e8, 'north'),
        ('E_east_efa', 1, (-0.15, 0.20), (-0.05, 0.12), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, 0.15e8, 'east'),
        ('F_channel_efa', 1, (0.0, 0.0), (0.0, 0.0), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, 0.2e8, 'north'),
        ('G_rare_dm_efa', 1, (0.0, 0.05), (0.0, 0.05), 1.0e8, 1.1e8, 0.9e8, 1.2e8, 0.8e8, 1.05e8, 0.95e8, -0.2e8, 'north'),
    ]
    for (name, efa, dl, dr, fc, ftl, fbl, ftr, fbr, fl, fr, ea, edge) in cases:
        out, asum = locate(efa, dl, dr, fc, ftl, fbl, ftr, fbr, fl, fr, ea, edge)
        print("EDGE", name, "efa", efa, "edge", edge, "nused", len(out), "areasum %.17e" % asum)
        for (g, lab, off, tv, a) in out:
            print("  g=%d %s off=%d,%d area=%.17e" % (g, lab, off[0], off[1], a))
            print("     v " + " ".join("%.17e %.17e" % p for p in tv))


def _lines(vals, per=3):
    """Fortran continuation lines, `per` literals each (gfortran allows 255 lines/statement)."""
    items = ["%.17e_wp" % x for x in vals]
    rows = [", ".join(items[k:k + per]) for k in range(0, len(items), per)]
    return "   " + ", &\n   ".join(rows)


def emit():
    """Fortran parameter block (tests/test_cice_remap_geom_golden.inc)."""
    uc, vc, dxu, dyu = {}, {}, {}, {}
    for i in range(1, 5):
        for j in range(1, 5):
            uc[i, j] = 0.30 + 0.05 * i - 0.02 * j + 0.01 * i * j
            vc[i, j] = -0.20 + 0.03 * i + 0.04 * j - 0.01 * i * j
            dxu[i, j] = 1.0e4 * (1.0 + 0.05 * i)
            dyu[i, j] = 1.0e4 * (1.0 + 0.04 * j)
    dt = 9000.0
    uc2 = {k: -v for k, v in uc.items()}
    vc2 = {k: -0.7 * v for k, v in vc.items()}
    dps = []
    for (i, j) in [(2, 2), (3, 2), (2, 3), (3, 3)]:
        dps.append(departure_point(uc, vc, dxu, dyu, dt, i, j))
    dps.append(departure_point(uc2, vc2, dxu, dyu, dt, 2, 2))
    dps.append(departure_point(uc2, {k: -v for k, v in vc2.items()}, dxu, dyu, dt, 3, 2))
    out = []
    out.append("! Generated by tools/cice_goldens/geom_transcript.py (stdlib transcript of the departure points")
    out.append("! and the triangle table).  PY_DP(:, q) = (dpx, dpy) of query q (see test_python_transcript).")
    flat = [x for p in dps for x in p]
    out.append("real(wp), parameter :: PY_DP(2, 6) = reshape([ &")
    out.append(_lines(flat) + "], [2, 6])")
    cases = EDGE_CASES
    ne = len(cases)
    out.append("integer, parameter :: PY_NEDGE = %d" % ne)
    inp, nused, slots = [], [], []
    for (name, efa, dl, dr, fc, ftl, fbl, ftr, fbr, fl, fr, ea, edge) in cases:
        inp += [float(efa), 1.0 if edge == 'north' else 2.0, dl[0], dl[1], dr[0], dr[1], fc, ftl, fbl, ftr, fbr, fl, fr, ea]
        o, asum = locate(efa, dl, dr, fc, ftl, fbl, ftr, fbr, fl, fr, ea, edge)
        nused.append(len(o))
        byg = {g: (off, tv, a) for (g, lab, off, tv, a) in o}
        for g in range(1, 7):
            if g in byg:
                off, tv, a = byg[g]
                slots += [float(g), float(off[0]), float(off[1]), a] + [c for p in tv for c in p]
            else:
                slots += [0.0] * 10
    out.append("integer, parameter :: PY_NIN = 14, PY_NSV = 10, PY_NSLOTS = 6")
    out.append("real(wp), parameter :: PY_EDGE_IN(PY_NIN, PY_NEDGE) = reshape([ &")
    out.append(_lines(inp) + "], [PY_NIN, PY_NEDGE])")
    out.append("integer, parameter :: PY_NUSED(PY_NEDGE) = [" + ", ".join(str(n) for n in nused) + "]")
    out.append("real(wp), parameter :: PY_SLOT(PY_NSV, PY_NSLOTS, PY_NEDGE) = reshape([ &")
    out.append(_lines(slots) + "], [PY_NSV, PY_NSLOTS, PY_NEDGE])")
    print("\n".join(out).replace("\\n", "\n"))


if __name__ == '__main__':
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == 'emit':
        emit()
    else:
        main()
