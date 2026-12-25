"""P5/P6 -- the composer. Turns `Model(grid=..., closures=[...], ...)`'s
curated keyword arguments into ONE `Config` plus the small amount of
metadata `Model` needs to decide whether the P2.5 pending/finalize window
is required (an array bathymetry, or any periodic/fold edge).

This is the ONE place cross-object compose-time checks live (D2.7/D2.8):
KPP xor EPBL, Bryan-Lewis xor Henyey, Henyey needs a non-cartesian grid,
MEKE backscatter needs a non-zero biharmonic backstop,
`ImplicitVerticalFriction(bbl_glue=True)` needing
`harmonic_thickness=True` -- plus a few smaller ones (SphericalCoriolis /
EquilibriumTide / HenyeyBackground need a non-cartesian grid;
AtmosphericPressure needs SurfaceFluxComponents; BaroclinicJetIC needs
nz=2; a grid's flat-bottom `extent=(.., Lz)` conflicts with an explicit
`bathymetry=`). None of these re-implement `validate_config`'s cross-knob
rules (D5.5) -- every one of them is ALSO enforced independently by the
Fortran; this layer just names the problem one call earlier, with both
objects in view.
"""

from __future__ import annotations

import warnings

from . import closures as C
from . import coriolis as CO
from . import forcing as F
from . import grids as G
from ._config import ALL_GROUPS, Config
from ._errors import (ConfigConflictError, NoBoundaryLayerWarning,
                       RdbUnsupportedError)
from ._ffi import BATHY_DEPTH_POSITIVE_DOWN
from ._knob import MISSING
from .boundaries import Boundaries
from .tracers import PassiveTracer, _PassiveTracers


def _is_cartesian(grid):
    return isinstance(grid, G.RectilinearGrid)


class _Writer:
    """Applies the curated objects to one `Config`, remembering which object
    set each knob: two objects that give one knob different values raise
    `ConfigConflictError` instead of the last one winning."""

    def __init__(self, config):
        self.config = config
        self._owner = {}

    def apply(self, obj):
        scratch = Config()
        obj.apply(scratch)
        self.merge(scratch, type(obj).__name__)

    def merge(self, scratch, label):
        for attr in ALL_GROUPS:
            src = getattr(scratch, attr)
            for name in src._explicit_names():
                value = getattr(src, name)
                other, held = self._owner.get((attr, name), (None, value))
                # A NaN differs from itself; two of them agree.
                if held != value and (held == held or value == value):
                    raise ConfigConflictError(
                        f"{other}(...) sets [{src._table}] {name} to "
                        f"{held!r} and {label}(...) sets it to {value!r}. "
                        f"Remove one of them, or give both the same value.")
                self._owner[(attr, name)] = (label, value)
                getattr(self.config, attr)._adopt(name, value)


def _as_list(value, keyword):
    """The objects given to one keyword: none, one, or a list of them."""
    if value is None:
        return []
    objs = list(value) if isinstance(value, (list, tuple)) else [value]
    for obj in objs:
        if isinstance(obj, type) or not hasattr(obj, "apply"):
            raise TypeError(
                f"{keyword}= takes configuration objects, got {obj!r}"
                + (f"; did you mean {obj.__name__}()?"
                   if isinstance(obj, type) else ""))
    return objs


class Composed:
    """Result of :func:`compose`: the assembled `Config` plus what
    `Model._create_from_composed` needs to decide one-shot vs.
    pending/stage/finalize."""

    __slots__ = ("config", "needs_pending", "bathymetry_stage",
                 "periodic_x", "periodic_y", "origin", "metrics",
                 "tracer_stages")

    def __init__(self, config, needs_pending, bathymetry_stage,
                 periodic_x, periodic_y, origin=None, metrics=None,
                 tracer_stages=()):
        self.config = config
        self.needs_pending = needs_pending
        self.bathymetry_stage = bathymetry_stage
        self.periodic_x = periodic_x
        self.periodic_y = periodic_y
        #: (x, y) of a Cartesian grid's south-west corner, in metres.
        self.origin = origin
        #: Arguments of `Model.stage_metrics`, or None.
        self.metrics = metrics
        #: (name, array) pairs for `Model.stage_tracer`.
        self.tracer_stages = tracer_stages


def _compose_closures(closures, writer, grid):
    # KPP(enabled=False) is the curated OFF-switch (mirrors
    # Diagnostics(enabled=False)) -- it must NOT trip the KPP-xor-EPBL
    # check below, since "KPP(enabled=False)" alongside an EPBL() is a
    # legal (if redundant -- EPBL.apply() already turns use_kpp off
    # itself) way to compose them explicitly.
    kpp_objs = [c for c in closures if isinstance(c, C.KPP)]
    kpp = [c for c in kpp_objs if c.enabled]
    epbl = [c for c in closures if isinstance(c, C.EPBL)]
    if kpp and epbl:
        raise ConfigConflictError(
            "KPP and EPBL are mutually exclusive boundary-layer closures "
            "([ocean.vmix] use_kpp vs [ocean.epbl] enable) -- "
            "remove one of KPP(...) / EPBL(...) from closures=[...]")
    if kpp_objs and not kpp and not epbl:
        # KPP(enabled=False) given explicitly, and no EPBL(...) either --
        # NEITHER boundary-layer scheme is active. See
        # NoBoundaryLayerWarning's own docstring for why this warns
        # rather than raises (legitimate for a resting/no-wind
        # dyn-core-only test).
        warnings.warn(
            "closures=[...] has KPP(enabled=False) and no EPBL(...) -- "
            "no surface boundary-layer scheme is active at all (PP81 "
            "interior mixing + background floors + convective "
            "adjustment still run). Fine for a resting/no-wind "
            "dyn-core-only test; a wind-forced run wants EPBL(...) or "
            "KPP() (omit KPP(enabled=False) to keep the schema's own "
            "KPP-on-by-default).", NoBoundaryLayerWarning, stacklevel=3)

    bl = [c for c in closures if isinstance(c, C.BryanLewisBackground)]
    hy = [c for c in closures if isinstance(c, C.HenyeyBackground)]
    if bl and hy:
        raise ConfigConflictError(
            "BryanLewisBackground and HenyeyBackground are mutually "
            "exclusive background-diffusivity profiles (MOM6's "
            "one-background-scheme rule, [ocean.vmix] bkgnd_profile "
            "vs bkgnd_henyey) -- remove one from closures=[...]")
    if hy and grid is not None and _is_cartesian(grid):
        raise RdbUnsupportedError(
            "HenyeyBackground requires a non-cartesian grid: on a "
            "cartesian grid geolatT == 0 makes every column equatorial, "
            "and the Fortran fails loud. Use a LatitudeLongitudeGrid, "
            "TripolarGrid, or SupergridGrid instead.")

    meke = [c for c in closures if isinstance(c, C.MEKE)]
    if meke:
        gm = [c for c in closures if isinstance(c, C.GentMcWilliams)]
        if not gm:
            raise ConfigConflictError(
                "MEKE requires GentMcWilliams(...) in the same "
                "closures=[...] list (the Fortran requires "
                "[ocean.gm] enable=true)")
        if any(m.backscatter for m in meke):
            lateral = [c for c in closures if hasattr(c, "biharmonic_coeff")]
            coeff = max((c.biharmonic_coeff() for c in lateral), default=0.0)
            if coeff <= 0.0:
                raise ConfigConflictError(
                    "MEKE(backscatter=True) requires a biharmonic "
                    "backstop with a NON-ZERO dissipation coefficient in "
                    "the same closures=[...] list -- "
                    "Smagorinsky(biharmonic=True, C_biharmonic=...>0), "
                    "Leith(biharmonic=True, C_biharmonic=...>0), or "
                    "ConstantViscosity(nu_4=...>0). This is not invented "
                    "for you: picking a dissipation scale is guessing at "
                    "physics.")

    ivf = [c for c in closures if isinstance(c, C.ImplicitVerticalFriction)]
    for f in ivf:
        if not f.bbl_glue:
            continue
        if not f.harmonic_thickness:
            raise ConfigConflictError(
                "ImplicitVerticalFriction(bbl_glue=True) needs "
                "harmonic_thickness=True (-> hvel_mom6): the MOM6 BBL glue "
                "reads the height-above-bed stack only that face-thickness "
                "build accumulates")

    for c in closures:
        writer.apply(c)


def compose(*, grid=None, bathymetry=None, timestep=None, coriolis=None,
            momentum_advection=None, buoyancy=None, pressure=None,
            vcoord=None, closures=(), boundaries=None, forcing=(),
            tracers=(), initial_condition=None, barotropic=None,
            continuity=None, diagnostics=None, restart=None,
            duration=None, sea_ice=None, ice_shelf=None,
            biogeochemistry=None, config=None):
    cfg = config if config is not None else Config()
    writer = _Writer(cfg)

    periodic_x = periodic_y = False
    forced_edges = {}
    if grid is not None:
        writer.apply(grid)
        periodic_x = getattr(grid, "periodic_x", False)
        periodic_y = getattr(grid, "periodic_y", False)
        forced_edges = getattr(grid, "forced_edges", {}) or {}
        for edge, value in forced_edges.items():
            setattr(cfg.ocean_bc, edge, value)

    if timestep is not None:
        cfg.time.dt_fixed = float(timestep)

    for obj in _as_list(coriolis, "coriolis"):
        if (isinstance(obj, CO.SphericalCoriolis) and grid is not None
                and _is_cartesian(grid)):
            raise RdbUnsupportedError(
                "SphericalCoriolis requires a non-cartesian grid: f is "
                "filled from geolat, which a RectilinearGrid does not "
                "have. Use BetaPlane/FPlane on a cartesian grid instead.")
        writer.apply(obj)

    advection = _as_list(momentum_advection, "momentum_advection")
    for obj in (advection + _as_list(buoyancy, "buoyancy")
                + _as_list(pressure, "pressure")
                + _as_list(vcoord, "vcoord")):
        writer.apply(obj)

    _compose_closures(_as_list(closures, "closures"), writer, grid)

    edges = [b for b in _as_list(boundaries, "boundaries")
             if isinstance(b, Boundaries)]
    if len(edges) > 1:
        raise ConfigConflictError(
            "boundaries=[...] holds more than one Boundaries(...); give one, "
            "with a condition per edge")
    for obj in _as_list(boundaries, "boundaries"):
        if not isinstance(obj, Boundaries):
            writer.apply(obj)
    if edges:
        edges[0].apply(cfg, periodic_x=periodic_x, periodic_y=periodic_y,
                       forced_edges=forced_edges)
    else:
        # A grid's topology MUST reach [ocean.bc] even when the user
        # supplies no Boundaries() object.  Without this, a grid built with
        # topology=(PERIODIC, BOUNDED) derives nghost correctly, sets
        # .periodic_x -- and then silently leaves west/east at their "wall"
        # default, turning a re-entrant channel into a CLOSED BASIN that runs,
        # conserves mass, and is wrong.  TripolarGrid escaped this only
        # because it also sets .forced_edges.
        if periodic_x:
            cfg.ocean_bc.west = "periodic"
            cfg.ocean_bc.east = "periodic"
        if periodic_y:
            cfg.ocean_bc.south = "periodic"
            cfg.ocean_bc.north = "periodic"

    forcing = _as_list(forcing, "forcing")
    flux_components_enabled = any(
        isinstance(f, F.SurfaceFluxComponents) for f in forcing)
    has_atmp = any(isinstance(f, F.AtmosphericPressure) for f in forcing)
    if has_atmp and not flux_components_enabled:
        raise ConfigConflictError(
            "AtmosphericPressure requires SurfaceFluxComponents() in the "
            "same forcing=[...] list (the Fortran only reads p_surf_const "
            "when the component-assembly path is enabled)")
    for f in forcing:
        if (isinstance(f, F.EquilibriumTide) and grid is not None
                and _is_cartesian(grid)):
            raise RdbUnsupportedError(
                "EquilibriumTide requires a non-cartesian grid (the "
                "equilibrium-tide generator needs geolat/geolon)")
        writer.apply(f)

    for ic in _as_list(initial_condition, "initial_condition"):
        if (isinstance(ic, F.BaroclinicJetIC) and grid is not None
                and grid.nz != 2):
            raise ValueError(
                f"BaroclinicJetIC requires nz=2, got nz={grid.nz}")
        writer.apply(ic)

    tracers = _as_list(tracers, "tracers")
    passive = [t for t in tracers if isinstance(t, PassiveTracer)]
    tracer_stages = [(t.name, t.stage) for t in passive
                     if t.stage is not None]
    if passive:
        tracers = [t for t in tracers if not isinstance(t, PassiveTracer)]
        tracers.append(_PassiveTracers(passive))

    for keyword, value in (("tracers", tracers), ("barotropic", barotropic),
                           ("continuity", continuity),
                           ("diagnostics", diagnostics),
                           ("restart", restart), ("duration", duration),
                           ("sea_ice", sea_ice), ("ice_shelf", ice_shelf),
                           ("biogeochemistry", biogeochemistry)):
        for obj in _as_list(value, keyword):
            writer.apply(obj)

    bathymetry_stage = None
    if isinstance(bathymetry, G.Bathymetry):
        if grid is not None and (bathymetry.nx, bathymetry.ny) != (
                grid.nx, grid.ny):
            raise ValueError(
                f"bathymetry shape ({bathymetry.nx}x{bathymetry.ny}) does "
                f"not match grid size ({grid.nx}x{grid.ny})")
        bathymetry_stage = (bathymetry.depth, BATHY_DEPTH_POSITIVE_DOWN)
    elif bathymetry is not None:
        flat_z = getattr(grid, "flat_bottom_depth", None)
        if flat_z is not None:
            raise ConfigConflictError(
                "grid=...(extent=(Lx, Ly, Lz)) gave a flat-bottom "
                "reference depth AND an explicit bathymetry= was also "
                "given -- these are mutually exclusive (D2.1); drop one.")
        writer.apply(bathymetry)
    else:
        flat_z = getattr(grid, "flat_bottom_depth", None)
        if flat_z is not None:
            writer.apply(G.FlatBottom(flat_z))

    if grid is not None:
        pv_scheme = "centered"
        for obj in advection:
            pv_scheme = getattr(obj, "pv_adv_scheme", pv_scheme)
        recon = cfg.ocean_vmix.tracer_recon
        tracer_recon = "ppm" if recon is MISSING else recon
        kappa_vertex = any(
            isinstance(c, C.KappaShear) and c.at_vertex for c in closures)
        periodic_any = periodic_x or periodic_y
        tripolar_fold = getattr(grid, "tripolar_fold", False)
        cice = (cfg.ocean_ice.enable is True
                and cfg.ocean_ice.scheme == "cice")
        minimum = G.required_halo(
            periodic=periodic_any, pv_advection=pv_scheme,
            tracer_recon=tracer_recon, north_fold=tripolar_fold,
            decomposed=False, kappa_shear_at_vertex=kappa_vertex,
            cice=cice)
        requested = getattr(grid, "requested_halo", None)
        if requested is not None:
            if requested < minimum:
                raise RdbUnsupportedError(
                    f"halo={requested} is short for this grid + numerics "
                    f"(periodic={periodic_any}, pv_advection={pv_scheme!r}, "
                    f"tracer_recon={tracer_recon!r}, "
                    f"tripolar_fold={tripolar_fold}, "
                    f"kappa_shear_at_vertex={kappa_vertex}, cice={cice}); "
                    f"needs at "
                    f"least {minimum}. Roundabout cannot inflate-and-rebuild "
                    f"(D2.2) -- raise halo= or drop the binding option.")
            nghost = requested
        else:
            nghost = minimum
        cfg.grid.nghost = nghost

    metrics = getattr(grid, "metrics", None)
    needs_pending = bool(
        periodic_x or periodic_y or forced_edges
        or bathymetry_stage is not None or metrics is not None
        or tracer_stages)
    return Composed(cfg, needs_pending, bathymetry_stage, periodic_x,
                    periodic_y, origin=getattr(grid, "origin_m", None),
                    metrics=metrics, tracer_stages=tracer_stages)
