"""Reference columns of tests/test_ocean_shear_adjust.F90 (cascade shear adjustment).

MAINTAINER TOOL, not part of the build or the tests.  Standard library only: the scheme is written
here a second time, from its description and not from the Fortran, in 50-digit decimal arithmetic.

    python3 tools/gen_shear_adjust_goldens.py inc > tests/test_ocean_shear_adjust_golden.inc
    python3 tools/gen_shear_adjust_goldens.py inline    # the arrays written inside the test module
    python3 tools/gen_shear_adjust_goldens.py report    # what the `mixed` column exercises

The scheme.  Layers bottom-up, interfaces 0 (bed) .. n (surface), kd = 0 at both.  On each grid of a
fixed list (groups of m layers merged from the bed) the start-of-step u, v, b are diffused over dt by
backward Euler with the kd of the grid before, and every interface gets the kd that takes it to Ri_m,
at most S e**2 with the eddy size e of Blackadar (1962), 1/e = 1/(sqrt(c_r) l) + 1/(0.4 d) summed over
both walls, l the thickness of the layer being mixed and d the distance to the wall (`adjust`).  `spread` is the optional spreading after Jackson, Hallberg & Legg
(2008), J. Phys. Oceanogr. 38, 1033-1053, `energy` its second pass.  Vanished layers are not part of the column.

Inputs are formed in double precision, as the test forms them, and are exact from there on.
"""
import math
import sys
from decimal import Decimal, getcontext

getcontext().prec = 50
D = Decimal
ZERO, HALF, ONE, TWO = D(0), D("0.5"), D(1), D(2)

GRAVITY, ALPHA, BETA = 9.80665, 2.0e-4, 7.6e-4  # the test's linear equation of state
RI_M, C_R = D(0.25), D(0.089)
KARMAN = D("0.4")
C_N, C_S, LAMBDA = D(0.24), D(0.14), D(0.82)
H_VANISHED = 1.5e-4


# ---------------------------------------------------------------- the scheme
def diffuse(h, k, dt, fields):
    """Backward-Euler no-flux diffusion of each field with interface diffusivity k."""
    n = len(h)
    a = [ZERO] + [TWO*dt*k[i]/(h[i-1] + h[i]) for i in range(1, n)] + [ZERO]
    c, piv = [], []
    for i in range(n):
        piv.append(ONE/(h[i] + a[i] + a[i+1] - (a[i]*c[i-1] if i else ZERO)))
        c.append(a[i+1]*piv[i])
    out = []
    for x in fields:
        y = []
        for i in range(n):
            y.append((h[i]*x[i] + (a[i]*y[i-1] if i else ZERO))*piv[i])
        for i in range(n-2, -1, -1):
            y[i] += c[i]*y[i+1]
        out.append(y)
    return out


class Grid:
    """Thicknesses, interface spacings and distances to the nearer boundary."""

    def __init__(self, h):
        self.h, self.n = h, len(h)
        self.dz = [ZERO] + [HALF*(a + b) for a, b in zip(h, h[1:])] + [ZERO]
        z = [ZERO]
        for x in h:
            z.append(z[-1] + x)
        self.dist = [min(x, z[-1] - x) for x in z]

    def gradients(self, u, v, b):
        s2, n2 = [ZERO], [ZERO]
        for i in range(1, self.n):
            s2.append(((u[i] - u[i-1])**2 + (v[i] - v[i-1])**2)/self.dz[i]**2)
            n2.append((b[i] - b[i-1])/self.dz[i])
        return s2 + [ZERO], n2 + [ZERO]


def runs(member):
    """(first, last) of every contiguous run of interfaces with member true."""
    out, i = [], 0
    while i < len(member):
        if member[i]:
            j = i
            while j + 1 < len(member) and member[j+1]:
                j += 1
            out.append((i, j))
            i = j
        i += 1
    return out


def adjust(g, s2, n2, k0, dt, bulk, s2_start=None):
    """New kd of a grid from the gradients of its projection with k0; S of the cap at least s2_start**0.5."""
    length = list(g.dz)
    member = [0 < i < g.n and (n2[i] < RI_M*s2[i] or k0[i] > 0) for i in range(g.n + 1)]
    for lo, hi in runs(member):
        r = range(lo, hi + 1)
        thick = sum(g.dz[i] for i in r)
        if bulk:
            du = sum(s2[i].sqrt()*g.dz[i] for i in r)
            db = sum(n2[i]*g.dz[i] for i in r)
            thick = max(thick, RI_M*du*du/db) if db > 0 else D("Infinity")
        for i in r:
            length[i] = max(length[i], thick)
    kd = [ZERO]*(g.n + 1)
    for i in range(1, g.n):
        if s2[i] <= 0:
            continue
        shear = (max(s2[i], s2_start[i]) if s2_start else s2[i]).sqrt()
        depth, z = sum(g.h), sum(g.h[:i])
        eddy = ONE/(ONE/(C_R.sqrt()*min(length[i], depth)) + ONE/(KARMAN*z) + ONE/(KARMAN*(depth - z)))
        cap = shear*eddy**2
        if n2[i] <= 0:
            kd[i] = cap
            continue
        kw = g.dz[i]/(dt*(ONE/g.h[i-1] + ONE/g.h[i]))
        kd[i] = max(ZERO, min(RI_M*s2[i]/n2[i]*(kw + k0[i]) - kw, cap))
    return kd


def spread(g, u, v, b, kd, energy=False):
    """ks - d/dz(lam**2 dks/dz) = kd with the decay length lam of the energy the mixing sends out;
    with `energy` once more, with lam of the energy equation solved for the first ks."""
    n = g.n
    s2, n2 = g.gradients(u, v, b)
    nf = [max(x, ZERO).sqrt() for x in n2]
    src = [ZERO]*(n + 1)
    for i in range(1, n):
        if kd[i] > 0 and s2[i] > 0:
            ri = max(n2[i], ZERO)/s2[i]
            src[i] = kd[i]*s2[i].sqrt()*max(ONE - ri, ZERO)/(C_N*ri.sqrt() + C_S)

    def decay_length(q, i):
        return min(LAMBDA*q.sqrt()/nf[i], g.dist[i]) if nf[i] > 0 else g.dist[i]

    def carry(order):
        q, out = ZERO, [ZERO]*(n + 1)
        for i in order:
            lam = decay_length(q, i)
            q = max(src[i], q*(-g.dz[i]/lam).exp() if lam > 0 else ZERO)
            out[i] = q
        return out

    up, down = carry(range(1, n)), carry(range(n-1, 0, -1))
    q = [max(x, y) for x, y in zip(up, down)]

    def harmonic(x, y):
        return 2*x*y/(x + y) if x > 0 and y > 0 else ZERO

    def interior_solve(coef, decay, source, mean=lambda x, y: HALF*(x + y)):
        """decay x - d/dz(coef dx/dz) = source at the interfaces 1..n-1, x = 0 at 0 and n, by
        elimination of the full rows. `mean` gives the value of coef in a layer."""
        a = [mean(coef[i], coef[i+1])/g.h[i] for i in range(n)]
        diag = [ZERO] + [g.dz[i]*decay[i] + a[i-1] + a[i] for i in range(1, n)]
        rhs = [ZERO] + [g.dz[i]*source[i] for i in range(1, n)]
        for i in range(2, n):
            if diag[i-1] > 0:
                w = a[i-1]/diag[i-1]
                diag[i] -= w*a[i-1]
                rhs[i] += w*rhs[i-1]
        x = [ZERO]*(n + 1)
        for i in range(n-1, 0, -1):
            x[i] = (rhs[i] + a[i]*x[i+1])/diag[i] if diag[i] > 0 else ZERO
        return x

    def spread_with(q):
        lam2 = [ZERO] + [decay_length(q[i], i)**2 for i in range(1, n)] + [ZERO]
        return interior_solve(lam2, [ONE]*n, kd, harmonic)

    ks = spread_with(q)
    if energy:
        # d/dz(ks dQ/dz) + ks (S2 - N2) - (c_N N + c_S S) Q = 0; a loss ks (N2 - S2) is taken as Q/q of itself
        work = [ZERO] + [ks[i]*(s2[i] - max(n2[i], ZERO)) for i in range(1, n)]
        decay = [ZERO] + [C_N*nf[i] + C_S*s2[i].sqrt() + max(-work[i], ZERO)/max(q[i], D("1e-30"))
                          for i in range(1, n)]
        ks = spread_with(interior_solve(ks, decay, [max(x, ZERO) for x in work]))
    return ks


def solve(column, dt, bulk=False, sprd=False, coarsest=8, trace=None, start=False, energy=False):
    """kd at the n + 1 interfaces of `column` = (h, u, v, T, S), lists of doubles from the bed."""
    h, u, v, t, s = ([D(x) for x in f] for f in column)
    dt = D(dt)
    b = [D(GRAVITY)*(D(ALPHA)*x - D(BETA)*y) for x, y in zip(t, s)]
    n = len(h)
    factors = []
    m = coarsest
    while m >= 1:
        factors.append(m)
        m //= 2
    kd = above = None
    for m in factors + [1]:
        edges = list(range(0, n, m)) + [n]
        nc = len(edges) - 1
        if m > 1 and nc < 3:
            continue
        groups = [range(lo, hi) for lo, hi in zip(edges, edges[1:])]
        hc = [sum(h[k] for k in g) for g in groups]
        uc, vc, bc = ([sum(h[k]*x[k] for k in g)/w for g, w in zip(groups, hc)] for x in (u, v, b))
        grid = Grid(hc)
        if kd is None:
            k0 = [ZERO]*(nc + 1)
        else:
            q = above//m
            k0 = [kd[i//q] if i % q == 0 else HALF*(kd[i//q] + kd[i//q + 1]) for i in range(nc)] + [ZERO]
        s2, n2 = grid.gradients(*diffuse(hc, k0, dt, (uc, vc, bc)))
        kd = adjust(grid, s2, n2, k0, dt, bulk, grid.gradients(uc, vc, bc)[0] if start else None)
        above = m
        if trace is not None:
            trace.append((m, grid, s2, n2, k0, kd))
    return spread(Grid(h), u, v, b, kd, energy) if sprd else kd


# ---------------------------------------------------------------- the columns of the test
def uniform_tanh():
    e = [math.tanh(((k - 0.5) - 50.3)/6.0) for k in range(1, 97)]
    return [1.0]*96, [0.2*x for x in e], [0.0]*96, [10.0 + 0.34*x for x in e], [35.0]*96


def overflow():
    z = [20.0*(k - 0.5) for k in range(1, 51)]
    e = [math.tanh((x - 110.0)/20.0) for x in z]
    return ([20.0]*50, [0.25*(1.0 - x) for x in e], [0.1*(1.0 - x) for x in e],
            [6.0 + 0.0005*max(0.0, x - 100.0) for x in z], [35.0 - 0.06*x for x in e])


def vanished(h_thin=1.0e-6):
    h, u, v, t = [], [], [], []
    z_bot = 0.0
    for k in range(1, 31):
        hk = h_thin if k % 7 in (3, 4) or k >= 28 else 10.0
        z = z_bot + 0.5*hk
        z_bot += hk
        h.append(hk)
        u.append(0.3*math.tanh((z - 90.0)/25.0))
        v.append(0.05*math.sin(z/40.0))
        t.append(8.0 + 0.01*z)
    return h, u, v, t, [35.0]*30


def live_only(column):
    """The column without its vanished layers, and for each full interface the one it reads."""
    keep = [k for k, h in enumerate(column[0]) if h > H_VANISHED]
    where = [sum(1 for k in keep if k < i) for i in range(len(column[0]) + 1)]
    return tuple([f[k] for k in keep] for f in column), where


STEP_H = {"fine": [1.0]*40, "coarse": [4.0]*10,
          "uneven": [0.5 + 0.25*(k % 7) + 0.125*k for k in range(1, 17)]}


def step(name):
    h = STEP_H[name]
    u, v, t, s = [], [], [], []
    z_bot = 0.0
    for hk in h:
        z = z_bot + 0.5*hk
        z_bot += hk
        e = math.tanh((z - 16.0)/1.5)
        u.append(0.2*e)
        v.append(0.05*e)
        t.append(10.0 + 0.4*e + 0.02*z)
        s.append(35.0 - 0.02*e)
    return h, u, v, t, s


def mixed():
    """50 layers: a shear layer, a patch of dense over light water with little shear, and a shear layer
    against the surface, apart from each other in a stable column."""
    h, u, v, t, s = [], [], [], [], []
    z_bot = 0.0
    for k in range(1, 51):
        hk = 1.0 + 0.25*(k % 3)
        z = z_bot + 0.5*hk
        z_bot += hk
        lower = math.tanh((z - 13.0)/2.0)
        upper = math.tanh((z - 57.5)/2.5)
        patch = math.exp(-((z - 34.0)/2.5)**2)
        h.append(hk)
        u.append(0.1*lower + 0.25*upper + 0.004*z)
        v.append(0.03*lower + 0.02*patch)
        t.append(10.0 + 0.15*lower + 0.3*upper + 0.05*z + 0.5*patch)
        s.append(35.0 - 0.01*lower)
    return h, u, v, t, s


def tall():
    """160 layers of 2 m, stable but for a shear layer and, below it, a patch of dense over light water,
    both far from bed and surface: the Fortran leaves most of the column out of its solve, this does not."""
    h, u, v, t, s = [], [], [], [], []
    for k in range(1, 161):
        z = 2.0*(k - 0.5)
        layer = math.tanh((z - 150.0)/4.0)
        patch = math.exp(-((z - 110.0)/3.0)**2)
        h.append(2.0)
        u.append(0.25*layer)
        v.append(0.05*patch)
        t.append(10.0 + 0.1*layer + 0.02*z + 0.4*patch)
        s.append(35.0)
    return h, u, v, t, s


# ---------------------------------------------------------------- output
def fortran(name, values, indent, per_line=3):
    rows = [values[i:i+per_line] for i in range(0, len(values), per_line)]
    body = [" "*(indent + 23) + ", ".join(f"{float(x):.17e}_wp" for x in r) for r in rows]
    return " "*indent + f"real(wp), parameter :: {name}({len(values)}) = [ &\n" + ", &\n".join(body) + "]"


def nonzero(kd):
    """1-based first interface with kd > 0 and the values up to the last one."""
    idx = [i for i, x in enumerate(kd) if x > 0]
    return idx[0] + 1, kd[idx[0]:idx[-1] + 1]


MIXED_DT = 600.0
MIXED_CASES = [("G_MIXED", {}), ("G_MIXED_BULK", {"bulk": True}), ("G_MIXED_SPREAD", {"sprd": True}),
               ("G_MIXED_BOTH", {"bulk": True, "sprd": True}), ("G_MIXED_FACTOR_2", {"coarsest": 2}),
               ("G_MIXED_FACTOR_32", {"coarsest": 32}), ("G_MIXED_START", {"start": True}),
               ("G_MIXED_ALL", {"bulk": True, "sprd": True, "start": True}),
               ("G_MIXED_ENERGY", {"sprd": True, "energy": True}),
               ("G_MIXED_ALL_ENERGY", {"bulk": True, "sprd": True, "start": True, "energy": True})]
TALL_CASES = [("G_TALL", {}), ("G_TALL_BULK", {"bulk": True}),
              ("G_TALL_ALL_ENERGY", {"bulk": True, "sprd": True, "start": True, "energy": True})]


def emit_inc():
    print("! test_ocean_shear_adjust_golden.inc -- GENERATED reference diffusivities (m^2/s) for\n"
          "! tests/test_ocean_shear_adjust.F90: interfaces 2..50 of `set_mixed_column` and\n"
          "! 2..160 of `set_tall_column`, dt 600 s.\n"
          "! Regenerate only for a deliberate change: tools/gen_shear_adjust_goldens.py inc.")
    for name, opts in MIXED_CASES:
        print(fortran(name, solve(mixed(), MIXED_DT, **opts)[1:50], 3))
    for name, opts in TALL_CASES:
        print(fortran(name, solve(tall(), MIXED_DT, **opts)[1:160], 3))


def emit_inline():
    def show(label, kd):
        first, values = nonzero(kd)
        print(f"! {label}: from interface {first}")
        print(fortran("GOLDEN", values, 6))
    show("tanh", solve(uniform_tanh(), 600.0))
    show("overflow", solve(overflow(), 3600.0))
    live, where = live_only(vanished())
    kd = solve(live, 1800.0)
    show("vanished", [kd[i] for i in where])
    for name in STEP_H:
        for dt in (10.0, 3600.0):
            for bulk, sprd in ((False, False), (True, False), (False, True), (True, True)):
                show(f"{name} dt={dt} bulk={bulk} spread={sprd}", solve(step(name), dt, bulk, sprd))


def report():
    col = mixed()
    trace = []
    solve(col, MIXED_DT, trace=trace)
    g = Grid([D(x) for x in col[0]])
    b = [D(GRAVITY)*(D(ALPHA)*D(x) - D(BETA)*D(y)) for x, y in zip(col[3], col[4])]
    s2, n2 = g.gradients([D(x) for x in col[1]], [D(x) for x in col[2]], b)
    kds = [solve(col, MIXED_DT, **o) for _, o in MIXED_CASES]
    print("  k  dist     Ri(start) " + " ".join(f"{n[7:] or 'off':>10}" for n, _ in MIXED_CASES))
    for i in range(1, 50):
        print(f"{i+1:3d} {float(g.dist[i]):6.2f} {float(n2[i]/s2[i]):10.3f} "
              + " ".join(f"{float(k[i]):10.3e}" for k in kds))
    for m, grid, ps2, pn2, k0, _ in trace:
        member = [0 < i < grid.n and (pn2[i] < RI_M*ps2[i] or k0[i] > 0) for i in range(grid.n + 1)]
        print("factor", m, "layers", grid.n, "runs (interfaces, sum of N2 dz):",
              [(lo + 1, hi + 1, f"{float(sum(pn2[i]*grid.dz[i] for i in range(lo, hi + 1))):.1e}")
               for lo, hi in runs(member)])


if __name__ == "__main__":
    modes = {"inc": emit_inc, "inline": emit_inline, "report": report}
    if len(sys.argv) != 2 or sys.argv[1] not in modes:
        sys.exit(__doc__)
    modes[sys.argv[1]]()
