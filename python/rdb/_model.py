"""The Model: lifecycle, single-handle guard, field table.

Config is a raw TOML string OR a :class:`rdb._config.Config` (P4,
the generated typed layer -- ``model.config.ocean_epbl.mstar = 1.2``).
Both go through the SAME path: a ``Config`` is serialised by
``to_toml()`` into exactly the config text a hand-written string
would have been, then handed to ``rdb_ocean_create_from_string`` --
there is no second, mirrored entry point. Two-phase create (P2.5) is
exposed directly: ``Model(config_text_or_config)`` is the one-shot path
(``rdb_ocean_create_from_string``); ``Model.pending(config_text_or_config)``
returns a handle in the PENDING window so ``stage_bathymetry`` /
``stage_metrics`` / ``stage_topology`` can inject geometry before
``finalize()`` runs ``rdb_ocean_create_finalize``.
"""

from __future__ import annotations

import array
import ctypes
import weakref
from pathlib import Path

from . import _compose, _ffi
from ._config import Config
from ._errors import (AlreadyExistsError, NotInitialisedError,
                      RdbReadOnlyError, RdbUnsupportedError,
                      TracerNotFoundError, check)
from ._field import DiagnosticField, Field, Loc
from ._toml_load import (config_from_toml_text, merge_explicit,
                          resolve_relative_file_paths)

C, F = Loc.CENTER, Loc.FACE


def _resolve_config_text(config_text_or_config):
    """Accept a raw TOML string OR a `Config` (P4); return the exact
    text that crosses the ABI, and the `Config` object to remember as
    `model.config` (a fresh, empty one when a raw string was given -- see
    `Model.config`'s docstring for why)."""
    if isinstance(config_text_or_config, Config):
        return config_text_or_config.to_toml(), config_text_or_config
    if isinstance(config_text_or_config, str):
        return config_text_or_config, None
    raise TypeError(
        "Model(...) / Model.pending(...) accept a TOML string or a "
        f"rdb.Config, got {type(config_text_or_config).__name__}")

_live_model_ref = None  # module-global single-live-handle guard (mirrors
# the Fortran g_handle_live invariant, but checked client-side so the
# error can name the model still open -- info Fortran cannot have).


def _check_no_live_model():
    global _live_model_ref
    if _live_model_ref is not None:
        existing = _live_model_ref()
        if existing is not None:
            raise AlreadyExistsError(
                "a Roundabout ocean Model is already open in this process "
                "(multi-instance is not supported -- see CLAUDE.md / "
                "docs/ocean_python_api_plan.md S2.1); close() or destroy "
                "it before creating another"
            )
        _live_model_ref = None  # stale: prior model was GC'd without close()


def _claim_live_model(model):
    global _live_model_ref
    _live_model_ref = weakref.ref(model)


def _release_live_model(model):
    global _live_model_ref
    if _live_model_ref is not None and _live_model_ref() is model:
        _live_model_ref = None


# Field descriptor table: name -> (getter attr, ndim, location, units,
# long_name, setter attr or None). Shapes and staggering follow D3's
# table in 06_python_surface_design.md / sketch/03_field_semantics.py.
_FIELDS_3D = {
    "h": ("rdb_ocean_get_h_layer_ptr", (C, C, C), "m",
          "layer thickness", "rdb_ocean_set_h"),
    "u": ("rdb_ocean_get_u_face_x_layer_ptr", (F, C, C), "m/s",
          "west-face x-velocity", "rdb_ocean_set_u"),
    "v": ("rdb_ocean_get_v_face_y_layer_ptr", (C, F, C), "m/s",
          "south-face y-velocity", "rdb_ocean_set_v"),
    "hu": ("rdb_ocean_get_hu_ptr", (F, C, C), "m^2/s",
           "west-face x transport (h*u)", None),
    "hv": ("rdb_ocean_get_hv_ptr", (C, F, C), "m^2/s",
           "south-face y transport (h*v)", None),
    "w": ("rdb_ocean_get_w_interface_ptr", (C, C, F), "m/s",
          "vertical velocity at layer interfaces", None),
    "rho": ("rdb_ocean_get_rho_layer_ptr", (C, C, C), "kg/m^3",
            "in-situ density", None),
    "kv": ("rdb_ocean_get_kv_ptr", (C, C, F), "m^2/s",
           "vertical viscosity", None),
    "kt": ("rdb_ocean_get_kt_ptr", (C, C, F), "m^2/s",
           "vertical heat diffusivity", None),
    "ks": ("rdb_ocean_get_ks_ptr", (C, C, F), "m^2/s",
           "vertical salt (+ passive tracer) diffusivity", None),
}

_FIELDS_2D = {
    "bathymetry": ("rdb_ocean_get_b_ptr", (C, C), "m",
                   "bathymetry (positive down)", "rdb_ocean_set_bathymetry"),
    "eta": ("rdb_ocean_get_bt_eta_ptr", (C, C), "m",
            "sea-surface height (diagnostic, sum_k h - b)", None),
    "tau_x": ("rdb_ocean_get_tau_x_ptr", (F, C), "N/m^2",
              "east-face surface stress the ocean consumes", None),
    "tau_y": ("rdb_ocean_get_tau_y_ptr", (C, F), "N/m^2",
              "north-face surface stress the ocean consumes", None),
    "Q_heat": ("rdb_ocean_get_q_heat_ptr", (C, C), "W/m^2",
               "net surface heat flux, total", "rdb_ocean_set_heat_flux"),
    "Q_salt": ("rdb_ocean_get_q_salt_ptr", (C, C), "g/m^2/s",
               "net surface salt flux, total", "rdb_ocean_set_salt_flux"),
    "wet_mask": ("rdb_ocean_get_wet_t_ptr", (C, C), "",
                 "wet mask at T points (1=wet, 0=land)", None),
}


# Read by name through `rdb_ocean_get_field2d_ptr`:
# name -> (Fortran name, location, units, long_name).
_GEOGRAPHIC = {
    "lon": ("geolon", (C, C), "degrees_east", "longitude of cell centres"),
    "lat": ("geolat", (C, C), "degrees_north", "latitude of cell centres"),
    "lon_corner": ("geolon_corner", (F, F), "degrees_east",
                   "longitude of cell corners"),
    "lat_corner": ("geolat_corner", (F, F), "degrees_north",
                   "latitude of cell corners"),
}

_NAMED_2D = {
    **_GEOGRAPHIC,
    "dx": ("dx", (C, C), "m", "cell width in x"),
    "dy": ("dy", (C, C), "m", "cell width in y"),
    "area": ("area", (C, C), "m^2", "cell area"),
    "dy_u": ("dy_u", (F, C), "m",
             "open width of the u faces, for transports; 0 on land"),
    "dx_v": ("dx_v", (C, F), "m",
             "open width of the v faces, for transports; 0 on land"),
    "ice_concentration": ("ice_concentration", (C, C), "1",
                          "sea-ice area fraction"),
    "ice_volume": ("ice_volume", (C, C), "m",
                   "sea-ice volume per cell area (cell-mean thickness)"),
    "snow_volume": ("snow_volume", (C, C), "m",
                    "snow volume per cell area, on the sea ice"),
    "ice_u": ("ice_u", (F, C), "m/s", "sea-ice x-velocity"),
    "ice_v": ("ice_v", (C, F), "m/s", "sea-ice y-velocity"),
    "ice_shelf_draft": ("ice_shelf_draft", (C, C), "m",
                        "depth of the ice-shelf base, 0 in open water"),
}


#: Every name that reads as a solver array on a :class:`Model`.
_FIELD_NAMES = frozenset(_FIELDS_3D) | frozenset(_FIELDS_2D) | frozenset(
    _NAMED_2D) | {
    "temperature", "salinity", "ssh"}

#: Curated top-level keywords that mean "compose from P5 objects" --
#: naming them explicitly (rather than a generic **kwargs) keeps
#: Model.__init__'s signature self-documenting and lets a typo raise
#: TypeError immediately instead of silently doing nothing.
_CURATED_KWARGS = (
    "grid", "bathymetry", "timestep", "coriolis", "momentum_advection",
    "buoyancy", "pressure", "vcoord", "closures", "boundaries", "forcing",
    "tracers", "initial_condition", "barotropic", "continuity",
    "diagnostics", "restart", "duration", "sea_ice", "ice_shelf",
    "biogeochemistry",
)


class _DiagnosticsView:
    """``model.diagnostics`` (P7) — introspection over what CAN be
    requested vs what IS registered.

    ``.available`` is the same static catalog as the module-level
    :func:`rdb.available_diagnostics` (canonical + derived names;
    reachable without a live model at all). ``.selected`` is the live,
    actually-registered set on THIS instance — canonical names that
    were gated off (e.g. ``temperature`` with thermodynamics disabled)
    or never mentioned in ``[ocean.diag] diags`` do not appear here
    even though they are in ``.available``.
    """

    __slots__ = ("_model",)

    def __init__(self, model):
        self._model = model

    @property
    def available(self):
        return _ffi.available_diagnostics()

    @property
    def selected(self):
        m = self._model
        m._check_alive()
        count = ctypes.c_int()
        check(m._lib.rdb_ocean_get_diag_count(
            m._handle, ctypes.byref(count)), "rdb_ocean_get_diag_count")
        names = []
        buf = ctypes.create_string_buffer(64)
        for i in range(count.value):
            n = m._lib.rdb_ocean_list_diags(m._handle, i, buf, 64)
            names.append(buf.raw[:n].decode("utf-8"))
        return names

    def __repr__(self):
        return f"Diagnostics(available={len(self.available)} names, " \
               f"selected={self.selected!r})"


_BALANCE_MODES = {"geostrophic": 1, "gradient": 2}
_REF_LEVELS = {"keep_h": 1, "bottom_rest": 2}


def _balance_codes(mode, ref_level):
    """Map the string spellings to the C ABI codes (ValueError if unknown)."""
    try:
        return _BALANCE_MODES[mode], _REF_LEVELS[ref_level]
    except (KeyError, TypeError):
        raise ValueError(
            f"balance: mode must be one of {sorted(_BALANCE_MODES)} and "
            f"ref_level one of {sorted(_REF_LEVELS)}; got mode={mode!r}, "
            f"ref_level={ref_level!r}") from None


class Model:
    """A live ocean solver handle.

    Two construction paths:

    - ``Model(config_text)`` / ``Model(config=a_Config)`` -- the P3/P4
      one-shot path: creates immediately, matching the original contract.
      For pre-create geometry injection on THIS path use :meth:`pending`
      -> :meth:`stage_bathymetry` / :meth:`stage_metrics` /
      :meth:`stage_topology` -> :meth:`finalize` directly.
    - ``Model(grid=..., bathymetry=..., closures=[...], ...)`` -- P5/P6:
      curated physics objects compose onto a fresh `Config` (D2.0 rule 1).
      Creation is DEFERRED to :meth:`create` / the first ``with model:``
      so the escape hatch (``model.config.<group>.<knob> = ...``) can
      still edit the composed config -- see the worked example
      (`sketch/01_regional_run.py`): it mutates ``model.config`` and
      prints ``to_toml()`` between ``Model(...)`` and ``with
      model:``. Pass ``defer=True`` to require an EXPLICIT
      :meth:`create` call even inside ``with`` (mirrors
      `Model.from_toml`'s same knob).

    **P7 update:** a curated ``Diagnostics``/``Restart`` object now
    exists (``rdb.diagnostics``) -- pass ``diagnostics=Diagnostics(...)``
    (or ``diagnostics=Diagnostics(enabled=False)`` to turn output off
    entirely) as a curated keyword. With NO ``diagnostics=`` given at
    all, ``[ocean.diag]``/``[output]`` stay at the Fortran's OWN
    defaults, which write a relative-path NetCDF file
    (``./output/ocean_diag_rank_000000.nc``) -- a missing ``./output/``
    directory on a first run no longer ABORTS the interpreter (P7 F1:
    ``nc_create_file`` now threads an ``ierr`` and the directory is
    created if missing), but a genuinely unwritable/locked path still
    raises ``RdbIOError``. The escape hatch
    (``model.config.ocean_diag.enabled = False``) still works and is
    what ``Diagnostics(enabled=False).apply()`` does under the hood.

    **P8 update:** pass ``duration=Duration(t_end=..., time_unit=...)``
    (``rdb.diagnostics``) to reach ``[time] t_end``/``time_unit``
    -- previously escape-hatch only. ``t_end`` does not bound
    :meth:`run`'s own loop (``until=``/``steps=`` do that directly),
    but it DOES gate ``create()``: the Fortran cross-check refuses a
    ``Diagnostics(every=...)`` cadence that exceeds ``t_end`` once both
    are scaled through ``time_unit``, and ``t_end`` defaults to 1.0
    SECOND -- almost any real diagnostic cadence exceeds that, so
    diagnostics + no ``duration=`` was a first-run trap.
    """

    def __init__(self, config_text: str | Config | None = None, *,
                 grid=None, bathymetry=None, timestep=None, coriolis=None,
                 momentum_advection=None, buoyancy=None, pressure=None,
                 vcoord=None, closures=(), boundaries=None, forcing=(),
                 tracers=(), initial_condition=None, barotropic=None,
                 continuity=None, diagnostics=None, restart=None,
                 duration=None, sea_ice=None, ice_shelf=None,
                 biogeochemistry=None, config=None, defer=False, z=None):
        if z is not None:
            raise RdbUnsupportedError(
                "z= is not supported: Roundabout has no explicit vertical-"
                "grid input in any form (no interface list) -- only "
                "nz_layers + vcoord_type + scalar family parameters. Use "
                "nz= (on the grid's size=) and vcoord= instead. See D6.4.")
        self._bootstrap()

        _frame_locals = locals()
        curated_given = any(
            _frame_locals[k] not in (None, (), []) for k in _CURATED_KWARGS)
        if curated_given:
            if config_text is not None or config is not None:
                raise TypeError(
                    "Model(...) accepts EITHER a TOML string / "
                    "Config (the positional argument / config=) OR "
                    "curated keyword arguments (grid=, bathymetry=, "
                    "closures=, ...), not both -- build a Config with "
                    "the curated objects, or use the escape hatch "
                    "(model.config.<group>.<knob> = ...) after "
                    "construction, but not a mix of both entry points")
            composed = _compose.compose(
                grid=grid, bathymetry=bathymetry, timestep=timestep,
                coriolis=coriolis, momentum_advection=momentum_advection,
                buoyancy=buoyancy, pressure=pressure, vcoord=vcoord,
                closures=closures, boundaries=boundaries, forcing=forcing,
                tracers=tracers, initial_condition=initial_condition,
                barotropic=barotropic, continuity=continuity,
                diagnostics=diagnostics, restart=restart,
                duration=duration, sea_ice=sea_ice, ice_shelf=ice_shelf,
                biogeochemistry=biogeochemistry)
            self._adopt_composed(composed, defer=defer)
            return

        src = config if config is not None else config_text
        if src is not None:
            self._create_from_string(src)

    def _bootstrap(self):
        """Shared base state for every construction path (`__init__`,
        `pending`, `from_toml`)."""
        self._lib = _ffi.get_lib()
        self._wp_bytes = self._lib.wp_bytes
        self._wp_ctype = self._lib.wp_ctype
        self._wp_typestr = self._lib.wp_typestr
        self._handle = ctypes.c_void_p()
        self._epoch = 0
        self._closed = True
        self._pending = False
        self._uncreated = False
        self._auto_create_on_enter = True
        self._nx = self._ny = self._nz = self._nghost = None
        self._config = None
        self._composed = None

    def _adopt_composed(self, composed, *, defer):
        """Record a `_compose.Composed` result WITHOUT creating the
        handle yet (P5/P6: creation defers to :meth:`create` / the first
        ``with model:`` so the escape hatch can still edit
        `model.config`)."""
        self._config = composed.config
        self._composed = composed
        self._uncreated = True
        self._auto_create_on_enter = not defer

    def create(self):
        """Perform the deferred `create()` for a curated
        (``Model(grid=...)``) or ``defer=True`` construction. Idempotent
        error if this handle is not in the uncreated/deferred state
        (already created, or built from a raw config/Config, which
        creates eagerly in `__init__`)."""
        if not self._uncreated:
            raise NotInitialisedError(
                "create() called on a Model that is not in the deferred "
                "(uncreated) state -- either it is already created, or "
                "it was built from a raw TOML string / Config, which "
                "creates eagerly in __init__ and has no separate "
                "create() step")
        self._create_from_composed(self._composed)
        self._uncreated = False

    def _create_from_composed(self, composed):
        if composed.needs_pending:
            text = composed.config.to_toml()
            _check_no_live_model()
            buf = text.encode("utf-8")
            status = self._lib.rdb_ocean_create_pending(
                buf, len(buf), ctypes.byref(self._handle))
            check(status, "rdb_ocean_create_pending")
            self._closed = False
            self._pending = True
            _claim_live_model(self)
            try:
                if composed.metrics is not None:
                    self.stage_metrics(*composed.metrics)
                if composed.bathymetry_stage is not None:
                    depth, convention = composed.bathymetry_stage
                    self.stage_bathymetry(depth, convention)
                if composed.periodic_x or composed.periodic_y:
                    self.stage_topology(composed.periodic_x,
                                         composed.periodic_y)
                self.finalize()
            except Exception:
                self.close()
                raise
        else:
            self._create_from_string(composed.config)

    @classmethod
    def from_toml(cls, path, *, defer=False, **overrides):
        """Load a config FILE -- read in Python, with relative paths
        inside it resolved against ITS OWN directory before anything is
        sent (retires the recovered wrapper's ``os.chdir()``). Same C
        entry point, same validation as ``Model(text)``: the resulting
        ``.config`` is the SAME TYPED `Config` a hand-written script
        would build (not a second representation), so a user migrates
        one knob at a time: ``model.config.ocean_hvisc.nu_h = 5000.0``.

        ``**overrides`` are the SAME curated keyword arguments
        ``Model(...)`` accepts (``grid=``, ``closures=``, ...); composing
        them onto the file's config raises ``ConfigConflictError`` if the
        file and a curated object disagree on the same knob, rather than
        silently letting one win.
        """
        p = Path(path)
        text = p.read_text()
        file_cfg = config_from_toml_text(text)
        resolve_relative_file_paths(file_cfg, p.parent)

        if overrides:
            composed = _compose.compose(config=Config(), **overrides)
            merge_explicit(file_cfg, composed.config)
            needs_pending = composed.needs_pending
            bathymetry_stage = composed.bathymetry_stage
            periodic_x, periodic_y = composed.periodic_x, composed.periodic_y
        else:
            needs_pending = False
            bathymetry_stage = None
            periodic_x = periodic_y = False

        final = _compose.Composed(file_cfg, needs_pending, bathymetry_stage,
                                   periodic_x, periodic_y)
        self = cls.__new__(cls)
        self._bootstrap()
        self._adopt_composed(final, defer=defer)
        return self

    # ---- construction -------------------------------------------------
    def _create_from_string(self, config_text_or_config):
        text, config = _resolve_config_text(config_text_or_config)
        _check_no_live_model()
        buf = text.encode("utf-8")
        status = self._lib.rdb_ocean_create_from_string(
            buf, len(buf), ctypes.byref(self._handle))
        check(status, "rdb_ocean_create_from_string")
        self._closed = False
        self._pending = False
        self._config = config
        _claim_live_model(self)
        self._refresh_grid_info()

    @classmethod
    def pending(cls, config_text: str | Config) -> "Model":
        """Phase 1 of 2 (P2.5): build + validate a config and allocate a
        handle without running setup or mapping the device. Call
        :meth:`stage_bathymetry` / :meth:`stage_metrics` /
        :meth:`stage_topology` / :meth:`stage_h` / :meth:`stage_u` /
        :meth:`stage_v` / :meth:`stage_tracer` (any subset, any order),
        then :meth:`finalize`."""
        text, config = _resolve_config_text(config_text)
        self = cls.__new__(cls)
        self._bootstrap()
        self._config = config

        _check_no_live_model()
        buf = text.encode("utf-8")
        status = self._lib.rdb_ocean_create_pending(
            buf, len(buf), ctypes.byref(self._handle))
        check(status, "rdb_ocean_create_pending")
        self._closed = False
        self._pending = True
        _claim_live_model(self)
        return self

    def stage_bathymetry(self, depth, convention: int):
        """Stage an interior-sized bathymetry array on a pending handle.

        ``depth`` is a nested ``[nx][ny]`` list/tuple (or anything with
        ``__array_interface__``, e.g. a numpy array). ``convention`` is
        REQUIRED -- ``_ffi.BATHY_DEPTH_POSITIVE_DOWN`` (Roundabout's own, a
        4000 m-deep cell is +4000) or ``_ffi.BATHY_HEIGHT_POSITIVE_UP``
        (GEBCO/ETOPO/Oceananigans convention, the same cell is -4000).
        There is no default: D6.2 -- getting this wrong silently makes
        every cell read as land and produces a clean, crash-free,
        entirely wrong quiescent run.
        """
        self._require_pending()
        nx_p, ny_p = _shape_of(depth, ndim=2)
        arr = _ffi.as_double_buffer(depth, (nx_p, ny_p))
        status = self._lib.rdb_ocean_stage_bathymetry(
            self._handle, arr, nx_p, ny_p, int(convention))
        check(status, "rdb_ocean_stage_bathymetry")

    def stage_metrics(self, x, y, dx, dy, area, nxp, nyp, nx, ny):
        """Stage MOM6-style supergrid metric arrays on a pending handle.
        See ``rdb_ocean_stage_metrics`` in ``include/rdb_ocean.h``
        for the exact shapes."""
        self._require_pending()
        x_arr = _ffi.as_double_buffer(x, (nxp, nyp))
        y_arr = _ffi.as_double_buffer(y, (nxp, nyp))
        dx_arr = _ffi.as_double_buffer(dx, (nx, nyp))
        dy_arr = _ffi.as_double_buffer(dy, (nxp, ny))
        area_arr = _ffi.as_double_buffer(area, (nx, ny))
        status = self._lib.rdb_ocean_stage_metrics(
            self._handle, x_arr, y_arr, dx_arr, dy_arr, area_arr,
            nxp, nyp, nx, ny)
        check(status, "rdb_ocean_stage_metrics")

    def stage_topology(self, periodic_x: bool, periodic_y: bool):
        """Stage per-dimension periodicity on a pending handle."""
        self._require_pending()
        status = self._lib.rdb_ocean_stage_topology(
            self._handle, int(bool(periodic_x)), int(bool(periodic_y)))
        check(status, "rdb_ocean_stage_topology")

    def _stage_field3(self, fn_name, value):
        self._require_pending()
        shape = _shape_of(value, ndim=3)
        arr = _ffi.as_double_buffer(value, shape)
        status = getattr(self._lib, fn_name)(self._handle, arr, *shape)
        check(status, fn_name)

    def stage_h(self, h):
        """Stage the initial layer thickness on a pending handle.

        ``h`` has shape ``(nx, ny, nz)`` (metres), ``k = 0`` the BED (the
        model's bottom-up convention). Validated at :meth:`finalize`:
        finite and ``> 0`` on wet cells, each wet column within 25 % of the
        water column. Tracers you do not stage keep their concentration.
        Applied before the sponge snapshot, so every setup-time snapshot
        sees it. Single-rank only."""
        self._stage_field3("rdb_ocean_stage_h", h)

    def stage_u(self, u):
        """Stage the initial x-face velocity: shape ``(nx+1, ny, nz)`` (m/s),
        ``k = 0`` the bed. Faces that are closed/land after finalize are
        zeroed by the ordinary land mask. Single-rank only."""
        self._stage_field3("rdb_ocean_stage_u", u)

    def stage_v(self, v):
        """Stage the initial y-face velocity: shape ``(nx, ny+1, nz)`` (m/s),
        ``k = 0`` the bed. Single-rank only."""
        self._stage_field3("rdb_ocean_stage_v", v)

    def stage_tracer(self, name: str, conc):
        """Stage the initial CONCENTRATION of tracer ``name`` (its own
        units; ``"temperature"``, ``"salinity"``, ``"pseudo_salt"``, ...) on
        a pending handle: shape ``(nx, ny, nz)``, ``k = 0`` the bed. The
        concentration is stored as given, so staging order versus
        :meth:`stage_h` does not matter. An unknown name raises
        :class:`~rdb._errors.TracerNotFoundError` at finalize. Staging
        salinity re-seeds pseudo-salt from it unless pseudo-salt is staged
        itself."""
        self._require_pending()
        shape = _shape_of(conc, ndim=3)
        arr = _ffi.as_double_buffer(conc, shape)
        enc = str(name).encode("utf-8")
        status = self._lib.rdb_ocean_stage_tracer(
            self._handle, enc, len(enc), arr, *shape)
        check(status, "rdb_ocean_stage_tracer")

    def stage_balance(self, mode: str = "geostrophic",
                      ref_level: str = "bottom_rest"):
        """Request a balanced velocity on a pending handle.

        Runs inside :meth:`finalize`, after the staged ``h`` and tracers
        (so after ``stage_h`` / ``stage_tracer`` regardless of call order)
        and before the model is returned; it overrides any staged
        ``u``/``v`` and includes the rebaseline, so the sponge reference,
        land mask, pseudo-salt and ``eta`` describe the balanced state.
        Staging again keeps the last request.

        The balance is the model's own pressure-gradient kernel run on the
        current density field, then 4-face-average geostrophy
        (``u = a_y/f``, ``v = -a_x/f``). On a C-grid that leaves an
        O((dx/R)^2) residual: it is a balanced start that radiates little,
        not an exact discrete steady state. Supported on cartesian and
        spherical single-rank grids with ``|f| >= 1e-6 1/s`` and no porous
        barriers, wet/dry, ice-shelf cavities, tripolar fold or supergrid;
        anything else raises :class:`~rdb.RdbInitialConditionError` and
        leaves ``u``/``v`` untouched. ``mode="gradient"`` is reserved and
        raises the same error (not implemented).

        ``ref_level="bottom_rest"`` first re-levels the sea surface so the
        bottom pressure anomaly vanishes (a surface-intensified eddy with no
        deep flow; columns are stretched uniformly, concentrations kept);
        ``"keep_h"`` trusts the thickness you supplied.

        With ``enable_thermodynamics = false`` the density is the
        prescribed ``layer_rho_init`` and staged/set temperature or
        salinity cannot change it, so the balance of such a write would be
        silently zero: it raises :class:`~rdb.RdbInitialConditionError`
        instead. Thermodynamics off with no T/S writes is allowed.
        """
        self._require_pending()
        m, r = _balance_codes(mode, ref_level)
        check(self._lib.rdb_ocean_stage_balance(self._handle, m, r),
              "rdb_ocean_stage_balance")

    def finalize(self):
        """Phase 2 of 2: complete a handle started by :meth:`pending`."""
        self._require_pending()
        status = self._lib.rdb_ocean_create_finalize(
            ctypes.byref(self._handle))
        if status != _ffi.OK:
            # F9 contract: the whole handle was destroyed on failure.
            self._closed = True
            self._pending = False
            _release_live_model(self)
            self._epoch += 1
        check(status, "rdb_ocean_create_finalize")
        self._pending = False
        self._refresh_grid_info()

    def _require_pending(self):
        if self._closed:
            raise NotInitialisedError(
                "model has been closed; nothing to stage/finalize")
        if not self._pending:
            raise NotInitialisedError(
                "model is not in the pending (staging) window -- call "
                "Model.pending(...) first, or this handle was already "
                "finalized")

    # ---- lifecycle ------------------------------------------------------
    def close(self):
        """Idempotent. A second close() (or closing a never-created
        model) is a clean no-op -- safe for __del__ to call blind."""
        if self._closed:
            return
        status = self._lib.rdb_ocean_destroy(ctypes.byref(self._handle))
        self._closed = True
        self._pending = False
        _release_live_model(self)
        self._epoch += 1  # invalidate every outstanding Field
        check(status, "rdb_ocean_destroy")

    def __enter__(self):
        if self._uncreated and self._auto_create_on_enter:
            self.create()
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()
        return False

    def __del__(self):
        # Backstop, not policy (D6.1): __del__ timing is not a resource
        # policy and a GPU context should not be left to the collector,
        # but a leaked handle is worse than a best-effort cleanup here.
        try:
            self.close()
        except Exception:
            pass

    def destroy(self):
        """Alias for :meth:`close` (matches the C ABI's naming)."""
        self.close()

    def _check_alive(self):
        if self._uncreated:
            raise NotInitialisedError(
                "model has not been created yet -- this Model was built "
                "from curated keyword arguments (or defer=True), which "
                "defers create() to the first `with model:` or an "
                "explicit model.create() call so the escape hatch "
                "(model.config.<group>.<knob> = ...) can still edit the "
                "composed config beforehand")
        if self._closed:
            raise NotInitialisedError("model has been closed")

    # ---- grid / introspection --------------------------------------------
    def _refresh_grid_info(self):
        nx = ctypes.c_int()
        ny = ctypes.c_int()
        nz = ctypes.c_int()
        ng = ctypes.c_int()
        status = self._lib.rdb_ocean_get_grid_info(
            self._handle, ctypes.byref(nx), ctypes.byref(ny),
            ctypes.byref(nz), ctypes.byref(ng))
        check(status, "rdb_ocean_get_grid_info")
        self._nx, self._ny, self._nz, self._nghost = (
            nx.value, ny.value, nz.value, ng.value)

    @property
    def config(self) -> Config:
        """The P4 typed config (`rdb.Config`) this model was built
        from -- `model.config.ocean_epbl.mstar` etc. Post-create this is a
        RECORD, not a live handle: mutating it further does not reach a
        running solver (there is no reconfigure-in-place entry point).

        When the model was constructed from a raw TOML string (or
        `Model.from_toml` in a later phase) rather than a `Config`,
        this lazily returns a fresh, ALL-UNSET `Config` -- it does not
        parse the string back into typed knobs, so it will not reflect
        what was actually set. Read `model.grid_info` / the field
        accessors for the ground truth on a string-built model.
        """
        if self._config is None:
            self._config = Config()
        return self._config

    @property
    def nghost(self):
        return self._nghost

    @property
    def grid_info(self):
        """``{'nx', 'ny', 'nz', 'nghost'}`` -- physical (interior) shape
        plus ghost width."""
        self._check_alive()
        return {"nx": self._nx, "ny": self._ny, "nz": self._nz,
                "nghost": self._nghost}

    @property
    def time(self) -> float:
        self._check_alive()
        t = ctypes.c_double()
        check(self._lib.rdb_ocean_get_time(self._handle, ctypes.byref(t)),
              "rdb_ocean_get_time")
        return t.value

    def _step_count(self) -> int:
        self._check_alive()
        n = ctypes.c_int()
        check(self._lib.rdb_ocean_get_step_count(
            self._handle, ctypes.byref(n)), "rdb_ocean_get_step_count")
        return n.value

    @property
    def step_count(self) -> int:
        return self._step_count()

    @property
    def total_mass(self) -> float:
        self._check_alive()
        m = ctypes.c_double()
        check(self._lib.rdb_ocean_get_total_mass(
            self._handle, ctypes.byref(m)), "rdb_ocean_get_total_mass")
        return m.value

    @property
    def kinetic_energy(self) -> float:
        self._check_alive()
        ke = ctypes.c_double()
        check(self._lib.rdb_ocean_get_kinetic_energy(
            self._handle, ctypes.byref(ke)), "rdb_ocean_get_kinetic_energy")
        return ke.value

    # ---- stepping ---------------------------------------------------------
    def step(self, n: int = 1):
        """Advance ``n`` fixed-dt outer steps."""
        self._check_alive()
        check(self._lib.rdb_ocean_step(self._handle, int(n)),
              "rdb_ocean_step")

    def run(self, *, until=None, steps=None, callback=None, every=None):
        """Advance the model. Exactly one of ``until=`` (simulated
        seconds) or ``steps=`` (outer steps) must be given.
        ``callback(model)`` fires every ``every`` -- seconds of simulated
        time under ``until=``, outer steps under ``steps=``; omit
        ``every`` to fire on every outer step.

        NO ``sync()`` CALL ANYWHERE IN THIS LOOP: ``step()`` only
        invalidates the generation counter; every `Field` the callback
        (or the caller, after `run()` returns) touches re-syncs lazily
        on that access (D3.4). This method steps one outer step at a
        time -- simple and obviously correct rather than batched, which
        is the right tradeoff for a callback-driven loop; a
        ``callback=None`` run over a very large ``steps=``/``until=`` may
        prefer a direct :meth:`step` call for fewer ctypes round-trips.
        """
        self._check_alive()
        if (until is None) == (steps is None):
            raise ValueError("run(...) needs exactly one of until= or "
                              "steps=")
        if every is not None and not every > 0:
            raise ValueError(f"run(every=) must be positive, got {every!r}")
        if steps is not None:
            every_steps = 1 if every is None else max(1, int(every))
            for i in range(1, int(steps) + 1):
                self.step(1)
                if callback is not None and i % every_steps == 0:
                    callback(self)
            return
        next_fire = self.time + every if every is not None else None
        while self.time < until - 1e-9:
            self.step(1)
            if callback is None:
                continue
            if every is None:
                callback(self)
            elif self.time >= next_fire - 1e-9:
                callback(self)
                next_fire += every

    def write_diagnostics(self):
        """Fire the registered diagnostic set now, out of cadence.

        NOT REACHABLE on the current C ABI: ``rdb_ocean_step`` already
        drives the diag manager's cadence dispatch internally (device-
        side fill, H<-D on the cadence fire, per ``[ocean.diag]
        dt_out``), but ``include/rdb_ocean.h`` exposes no call to
        force an OUT-of-cadence write. This is a P2/P2.5 Fortran-ABI
        gap, not something P6 (pure Python, no Fortran changes) can add
        -- raises rather than silently doing nothing.
        """
        self._check_alive()
        raise RdbUnsupportedError(
            "write_diagnostics() has no reachable entry point: the diag "
            "manager's cadence dispatch already runs inside "
            "rdb_ocean_step (driven by [ocean.diag] dt_out), but "
            "include/rdb_ocean.h exposes no call to force an out-of-"
            "cadence write today. Set dt_out small enough that the "
            "cadence itself covers what you need, or extend the C ABI "
            "with a force-write entry point.")

    def write_restart(self, path=None):
        """Write a restart of the current state to `path`; with no `path`,
        to ``<output_dir>/restart_rank_000000.nc``, the file
        ``Restart(every=)`` writes.

        To resume, build the same model with ``restart=Restart(file=path)``
        (or ``[output] restart_file``): :attr:`time` and :attr:`step_count`
        continue, and the run matches the uninterrupted one bit for bit. The
        file holds the model state, not what a script gave it on the way:
        call :meth:`set_wind` and write ``Q_heat`` / ``Q_salt`` again.

        :meth:`close` writes nothing, so call this at the end of a run you
        mean to continue. With ``dt_tracer_advect_ratio > 1`` it raises
        :class:`~rdb.RdbSetupError` unless a whole number of tracer
        intervals has been stepped."""
        self._check_alive()
        enc = b"" if path is None else str(path).encode("utf-8")
        check(self._lib.rdb_ocean_write_restart(
            self._handle, enc, len(enc)), "rdb_ocean_write_restart")

    # ---- fields -------------------------------------------------------
    def _surface_flux_components(self):
        """True when `[ocean.forcing] enable_components` is on."""
        on = ctypes.c_int()
        check(self._lib.rdb_ocean_get_flux_components(
            self._handle, ctypes.byref(on)), "rdb_ocean_get_flux_components")
        return on.value == 1

    def _get_field(self, name, getter_name, ndim, location, units,
                    long_name, setter_name):
        self._check_alive()
        getter = getattr(self._lib, getter_name)
        ptr = ctypes.c_void_p()
        dims = [ctypes.c_int() for _ in range(ndim)]
        gen = ctypes.c_int()
        args = [self._handle, ctypes.byref(ptr)] + \
            [ctypes.byref(d) for d in dims] + [ctypes.byref(gen)]
        status = getter(*args)
        check(status, getter_name)
        full_shape = tuple(d.value for d in dims)
        setter = None
        if setter_name is not None:
            fn = getattr(self._lib, setter_name)

            # The C ABI takes the PHYSICAL cell counts (nx_p, ny_p, nz_p) and
            # reads an (nx_p+1, ...) u array / (.., ny_p+1, ..) v array; the
            # Field shape of a face field already includes the extra face.
            dx = 1 if name == "u" else 0
            dy = 1 if name == "v" else 0

            def setter(handle, arr, *shape, _fn=fn, _dx=dx, _dy=dy):
                return _fn(handle, arr, shape[0] - _dx, shape[1] - _dy,
                           *shape[2:])

        # `Q_heat`/`Q_salt` read as the TOTAL but are written as the external
        # flux alone. With the component set on the two differ (sea ice, bulk
        # fluxes, ice-shelf melt), so a read-modify-write would count the
        # model's own shares again.
        whole_only = None
        if name in ("Q_heat", "Q_salt"):
            def whole_only():
                if not self._surface_flux_components():
                    return ""
                return (
                    f"{name}: write the whole field ({name}[...] = x). It "
                    f"reads back as the total surface flux, but is written "
                    f"as the external flux alone, so a partial write would "
                    f"count the model's own shares twice.")

        return Field(self, name, ptr.value, full_shape, gen.value, location,
                     units=units, long_name=long_name, setter=setter,
                     whole_only=whole_only)

    def __getattr__(self, name):
        # Declarative field table -- __getattr__ only fires when the
        # attribute wasn't found normally, so this never shadows real
        # methods/properties above.
        if name in _FIELDS_3D:
            getter_name, loc, units, long_name, setter_name = _FIELDS_3D[name]
            return self._get_field(name, getter_name, 3, loc, units,
                                    long_name, setter_name)
        if name in _FIELDS_2D:
            getter_name, loc, units, long_name, setter_name = _FIELDS_2D[name]
            return self._get_field(name, getter_name, 2, loc, units,
                                    long_name, setter_name)
        if name in _NAMED_2D:
            return self._named_field(name)
        raise AttributeError(
            f"{type(self).__name__!r} object has no attribute {name!r}")

    def _named_field(self, name):
        self._check_alive()
        if name in _GEOGRAPHIC and self._is_cartesian():
            raise RdbUnsupportedError(
                f"model.{name}: a Cartesian grid has no longitude or "
                f"latitude; model.h.nodes() gives x and y in metres")
        fname, loc, units, long_name = _NAMED_2D[name]
        enc = fname.encode("utf-8")
        ptr = ctypes.c_void_p()
        nx, ny, gen = ctypes.c_int(), ctypes.c_int(), ctypes.c_int()
        try:
            check(self._lib.rdb_ocean_get_field2d_ptr(
                self._handle, enc, len(enc), ctypes.byref(ptr),
                ctypes.byref(nx), ctypes.byref(ny), ctypes.byref(gen)),
                "rdb_ocean_get_field2d_ptr")
        except TracerNotFoundError as exc:
            needs = ("an ice shelf ([ocean.cavity_dyn] enable)"
                     if name == "ice_shelf_draft"
                     else "sea ice ([ocean.ice] enable)")
            raise RdbUnsupportedError(
                f"model.{name}: this run has none; it needs {needs}"
            ) from exc
        return Field(self, name, ptr.value, (nx.value, ny.value), gen.value,
                     loc, units=units, long_name=long_name)

    def _is_cartesian(self):
        geographic = ctypes.c_int()
        check(self._lib.rdb_ocean_get_has_lonlat(
            self._handle, ctypes.byref(geographic)),
            "rdb_ocean_get_has_lonlat")
        return geographic.value == 0

    def _origin(self):
        """South-west corner of a Cartesian grid in metres: the ``x=``,
        ``y=`` start of a `RectilinearGrid`, else (0, 0)."""
        origin = self._composed.origin if self._composed else None
        return origin or (0.0, 0.0)

    @property
    def z(self):
        """Height of the layer centres (m, positive up, 0 at the resting
        surface), from the current `h` and `bathymetry`: an (nx, ny, nz)
        snapshot in nested lists, ``k = 0`` at the bed like every field."""
        h = self.h
        flat = h._flat()
        n = h.shape[0] * h.shape[1]
        below = [-b for b in self.bathymetry._flat()]
        out = array.array("d")
        for k in range(h.shape[2]):
            layer = flat[k * n:(k + 1) * n]
            out.extend([z + 0.5 * dz for z, dz in zip(below, layer)])
            below = [z + dz for z, dz in zip(below, layer)]
        return _ffi.nest_flat(out, h.shape)

    def __setattr__(self, name, value):
        # `model.h = x` would only hide the field behind a Python attribute.
        if name in _FIELD_NAMES:
            if name in self.writable_fields:
                hint = f"write into it with model.{name}[...] = value"
            elif name in ("tau_x", "tau_y"):
                hint = "it is read-only; use model.set_wind(tau_x, tau_y)"
            else:
                hint = "it is read-only"
            raise RdbReadOnlyError(
                f"model.{name} is a view of a solver array and cannot be "
                f"replaced: {hint}")
        object.__setattr__(self, name, value)

    @property
    def ssh(self):
        """Sea-surface height, DERIVED as sum_k h - b (same definition the
        diag manager uses). eta is the raw bt_work%bt_eta diagnostic;
        prefer this for "is the free surface where I expect".
        """
        h = self.h
        flat, n = h._flat(), h.shape[0] * h.shape[1]
        total = [0.0] * n
        for k in range(h.shape[2]):
            layer = flat[k * n:(k + 1) * n]
            total = [a + b for a, b in zip(total, layer)]
        out = [a - b for a, b in zip(total, self.bathymetry._flat())]
        return _ffi.nest_flat(out, h.shape[:2])

    def __dir__(self):
        return sorted(set(object.__dir__(self)) | _FIELD_NAMES)

    # Post-create writes to h/u/v/temperature/salinity/tracers leave the
    # setup-time snapshots (sponge reference, pseudo-salt, land-face mask)
    # describing the OLD state: call rebaseline() once before step(), or
    # use the staged path (stage_h/u/v/tracer on Model.pending).
    # Writing Q_heat (W/m^2) / Q_salt (g/m^2/s) gives the EXTERNAL flux, held
    # until the next write; reading them gives the total, with the sea ice's
    # and the model's other shares (see rdb_ocean_set_heat_flux in
    # include/rdb_ocean.h). At dt_therm_ratio > 1 without the component set
    # only the flux held at a thermodynamic step counts, for the whole
    # interval; for a flux that varies inside one turn enable_components on.
    # Q_heat and shortwave ([ocean.thermo] sw_pen_frac > 0): with sw_source
    # "net_heat" (default) include it in what you write, and sw_pen_frac of the
    # total net flux penetrates; with "q_sw" leave out the shortwave the model
    # has itself, the only part that penetrates: yours heats the surface layer.
    writable_fields = frozenset({
        "h", "u", "v", "bathymetry", "Q_heat", "Q_salt",
        "temperature", "salinity",
    })

    def set_wind(self, tau_x, tau_y):
        """Overwrite wind stress (N/m^2): an array on the u faces and one on
        the v faces, or one number each for a uniform wind. Both together --
        the ABI has no single-component wind setter, so `tau_x`/`tau_y` are read-only
        Fields and this is the writer. The wind holds until the next call.

        Pass the atmosphere's stress only. Under moving sea ice the ocean
        gets ``(1 - a) * wind + ice drag`` (``a``: ice concentration), and
        that blend is what the `tau_x`/`tau_y` Fields then read, not the
        arrays given here.

        SIS2-derived ice feels this wind too. Ice under ``scheme="cice"``
        does not: it keeps the wind of its own atmosphere
        (`[ocean.ice_atm]`), so this call never drives it, and in a cell
        fully covered by ice the wind given here reaches nothing (logged
        as a warning, once per model).

        No lasting effect with `[ocean.bulk_flux]` on: the next step
        overwrites it. A wind-stress file overwrites only the component it
        supplies; the other one holds, unless the sea ice moves. Faces
        touching an ice shelf get no wind."""
        self._check_alive()
        nx_p, ny_p = self._nx, self._ny
        taux_arr = _ffi.as_double_buffer(tau_x, (nx_p + 1, ny_p))
        tauy_arr = _ffi.as_double_buffer(tau_y, (nx_p, ny_p + 1))
        status = self._lib.rdb_ocean_set_wind(
            self._handle, taux_arr, tauy_arr, nx_p, ny_p)
        check(status, "rdb_ocean_set_wind")

    def rebaseline(self):
        """Re-derive the setup-time snapshots after post-create sets.

        After a batch of ``model.h[...] = ...``, ``model.u/v[...] = ...``
        and ``model.temperature/salinity/tracer(...)[...] = ...`` on a
        finished model, call this ONCE before :meth:`step`; or build the
        state through the staged path (:meth:`stage_h` ...) instead, which
        needs no rebaseline. The setters do not call it themselves (a loop
        of per-layer writes would re-snapshot ``nz`` times).

        It rebuilds the seam ghosts, applies the land / closed-face mask
        (zeroes ``u``/``v`` on closed faces), re-seeds pseudo-salt from
        salinity -- unless you wrote the pseudo-salt tracer yourself since
        the last call -- recomputes ``rho``, re-snapshots the sponge
        reference (``target_source = "ic"``) and refreshes ``eta``.

        Only legal before the first step: a stepped model raises
        :class:`~rdb.RdbSetupError`. Known limit: the tidal-mixing static
        fields and the wet/dry hysteresis mask are not re-derived.
        """
        self._check_alive()
        check(self._lib.rdb_ocean_rebaseline(self._handle),
              "rdb_ocean_rebaseline")

    def balance(self, mode: str = "geostrophic",
                ref_level: str = "bottom_rest"):
        """Set ``u``/``v`` in balance with the density the model carries.

        Call it after writing ``temperature`` / ``salinity`` (and ``h``) on
        a finished model and BEFORE the first :meth:`step` (a stepped model
        raises :class:`~rdb.RdbSetupError`). It includes a rebaseline, so
        no separate :meth:`rebaseline` is needed. The staged equivalent is
        :meth:`stage_balance`.

        The balance is the model's own pressure-gradient kernel run on the
        current density field, then 4-face-average geostrophy
        (``u = a_y/f``, ``v = -a_x/f``). On a C-grid that leaves an
        O((dx/R)^2) residual: it is a balanced start that radiates little,
        not an exact discrete steady state. Supported on cartesian and
        spherical single-rank grids with ``|f| >= 1e-6 1/s`` and no porous
        barriers, wet/dry, ice-shelf cavities, tripolar fold or supergrid;
        anything else raises :class:`~rdb.RdbInitialConditionError` and
        leaves ``u``/``v`` untouched. ``mode="gradient"`` is reserved and
        raises the same error (not implemented).

        ``ref_level="bottom_rest"`` first re-levels the sea surface so the
        bottom pressure anomaly vanishes (a surface-intensified eddy with no
        deep flow; columns are stretched uniformly, concentrations kept);
        ``"keep_h"`` trusts the thickness you supplied.

        With ``enable_thermodynamics = false`` the density is the
        prescribed ``layer_rho_init`` and staged/set temperature or
        salinity cannot change it, so the balance of such a write would be
        silently zero: it raises :class:`~rdb.RdbInitialConditionError`
        instead. Thermodynamics off with no T/S writes is allowed.
        """
        self._check_alive()
        m, r = _balance_codes(mode, ref_level)
        check(self._lib.rdb_ocean_balance(self._handle, m, r),
              "rdb_ocean_balance")

    # ---- tracers --------------------------------------------------------
    @property
    def tracer_names(self):
        self._check_alive()
        count = ctypes.c_int()
        check(self._lib.rdb_ocean_get_tracer_count(
            self._handle, ctypes.byref(count)), "rdb_ocean_get_tracer_count")
        names = []
        buf = ctypes.create_string_buffer(64)
        for i in range(count.value):
            n = self._lib.rdb_ocean_list_tracers(self._handle, i, buf, 64)
            names.append(buf.raw[:n].decode("utf-8"))
        return names

    def tracer(self, name: str) -> Field:
        """Concentration (its own units: degC/PSU/...) for the tracer
        `name`, by NAME -- never index. A zero-copy, writable view onto
        the stored concentration. A vanished (filler) layer holds the
        last water's finite value, NOT NaN: mask on ``model.h`` where a
        display needs it. Raises TracerNotFoundError if no such tracer
        is registered."""
        units = "degC" if name == "temperature" else (
            "PSU" if name == "salinity" else "")

        def setter(handle, arr, *shape, _name=name):
            enc = _name.encode("utf-8")
            return self._lib.rdb_ocean_set_tracer(
                handle, enc, len(enc), arr, *shape)

        return self._raw_tracer_field(
            name, units=units, long_name=f"tracer {name!r} concentration",
            setter=setter)

    def _raw_tracer_field(self, name: str, units: str = "",
                          long_name: str = "", setter=None) -> Field:
        self._check_alive()
        enc = name.encode("utf-8")
        ptr = ctypes.c_void_p()
        nx = ctypes.c_int()
        ny = ctypes.c_int()
        nz = ctypes.c_int()
        gen = ctypes.c_int()
        status = self._lib.rdb_ocean_get_tracer_ptr(
            self._handle, enc, len(enc), ctypes.byref(ptr),
            ctypes.byref(nx), ctypes.byref(ny), ctypes.byref(nz),
            ctypes.byref(gen))
        check(status, "rdb_ocean_get_tracer_ptr")
        return Field(self, name, ptr.value,
                     (nx.value, ny.value, nz.value), gen.value, (C, C, C),
                     units=units, long_name=long_name, setter=setter,
                     interior=True)

    # ---- diagnostics (P7) -----------------------------------------------
    @property
    def diagnostics(self) -> _DiagnosticsView:
        """``.available`` (static catalog) vs ``.selected`` (what THIS
        instance registered). See :func:`rdb.available_diagnostics`
        for the module-level, no-model-required equivalent of
        ``.available``."""
        return _DiagnosticsView(self)

    def diagnostic(self, name: str) -> DiagnosticField:
        """Read-only in-memory view onto the diag manager's own
        ``output_buffer`` for the REGISTERED diagnostic ``name`` — no
        NetCDF round-trip. This is most of the point of driving the
        model in-process: otherwise you write a file and read it back
        to get what memory already holds.

        Shape is ``(nx, ny, nz)`` (interior, per :class:`Field`'s usual
        convention) — ``nz`` is the layer count for a layered diagnostic
        at the default LAYER output grid, ``1`` for a 2D diagnostic
        (e.g. ``"SSH"``), or the remapped level count when the
        diagnostic's own ``output_vgrid`` is not LAYER. The generation
        is the diagnostic's own per-fire counter (see
        :class:`~rdb._field.DiagnosticField`) — reading before the
        diagnostic has ever fired returns its allocation-time value
        (0.0 for every canonical/derived diagnostic here, matching the
        device-mapped initial value).

        Raises :class:`~rdb._errors.TracerNotFoundError`
        (``OCEAN_STATUS_ERR_NOT_FOUND``) if ``name`` is not CURRENTLY
        registered on this instance — a name may be legal on
        ``diagnostics.available`` yet gated off or unselected; check
        ``diagnostics.selected`` to see what is actually live.
        """
        self._check_alive()
        enc = name.encode("utf-8")
        ptr = ctypes.c_void_p()
        nx = ctypes.c_int()
        ny = ctypes.c_int()
        nz = ctypes.c_int()
        gen = ctypes.c_int()
        status = self._lib.rdb_ocean_get_diagnostic_ptr(
            self._handle, enc, len(enc), ctypes.byref(ptr),
            ctypes.byref(nx), ctypes.byref(ny), ctypes.byref(nz),
            ctypes.byref(gen))
        check(status, "rdb_ocean_get_diagnostic_ptr")
        return DiagnosticField(self, name, ptr.value,
                               (nx.value, ny.value, nz.value), gen.value,
                               (C, C, C), long_name=f"diagnostic {name!r}")

    @property
    def temperature(self) -> Field:
        """Layer temperature (degC): the stored concentration."""
        return self.tracer("temperature")

    @property
    def salinity(self) -> Field:
        """Layer salinity (PSU): the stored concentration."""
        return self.tracer("salinity")

    def __repr__(self):
        if self._uncreated:
            state = "uncreated"
        else:
            state = "closed" if self._closed else (
                "pending" if self._pending else "live")
        grid = (f"{self._nx}x{self._ny}x{self._nz}"
                if self._nx is not None else "?")
        return f"Model({state}, grid={grid})"


def _shape_of(nested, ndim):
    shape = []
    v = nested
    for _ in range(ndim):
        shape.append(len(v))
        v = v[0]
    return tuple(shape)
