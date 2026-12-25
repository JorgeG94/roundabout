"""D3 — field/state access: interior-by-default, lazy-sync, read-only views.

Implements five decisions, under the stdlib-only constraint (numpy
is used where it is installed and never required):

  1. INTERIOR BY DEFAULT. ``model.h`` is ``(nx, ny, nz)``, never the
     ghost-inclusive full extent. Ghosts are reachable only through the
     explicitly named ``.with_halo``.
  2. CONCENTRATION. ``model.temperature`` is degC and IS the stored
     prognostic (the tracer store is the concentration c, not h*c): a
     zero-copy view, writable through the narrow setter. A vanished
     (filler) layer holds the last water's finite value, not NaN --
     mask on ``model.h`` where a display needs it.
  3. STAGGERING IS AN ATTRIBUTE. Every field carries ``.location``, shown
     in ``repr()``.
  4. LAZY SYNC BY GENERATION, SILENT RE-SYNC. A field remembers the outer
     step count at issue and re-checks ON ACCESS -- never at the step
     boundary, and never raises for staleness. It raises only for a
     CLOSED model (the one case a stale pointer would actually dangle).
  5. WRITES ARE CALLS, NOT VIEW MUTATIONS. Raw views are returned
     read-only; ``field[...] = x`` routes to the field's narrow Fortran
     setter. A partial write reads the field, changes the selected cells and
     sends the whole field back, so gather many small writes into one.
"""

from __future__ import annotations

import array
import enum
import operator

from . import _ffi
from ._errors import (RdbClosedError, RdbReadOnlyError,
                       RdbUnsupportedError, check)

# rdb_constants.F90 -- the dynamic-vanish threshold. NOT H_DIV_EPS
# (1e-20), which is pure 1/0 armour and would let a ~0 m layer produce an
# absurd "temperature".
H_VANISHED = 1.5e-4


class Loc(enum.Enum):
    CENTER = "Center"
    FACE = "Face"


class Field:
    """A live window onto one Roundabout state array.

    Holds a raw host pointer, the FULL (ghost-inclusive) Fortran extents,
    the outer step count the pointer's contents were last known good at
    ("generation"), a stagger location, and (optionally) a narrow setter.
    Never a numpy array; ``__array_interface__`` lets numpy consume it
    zero-copy.
    """

    __slots__ = ("_model", "_name", "_ptr", "_full_shape", "_gen",
                 "location", "units", "long_name", "_ghost", "_setter",
                 "_interior", "_epoch", "_whole_only")

    def __init__(self, model, name, ptr, full_shape, generation, location,
                 units="", long_name="", setter=None, interior=True,
                 whole_only=None):
        self._model = model
        self._name = name
        self._ptr = ptr
        self._full_shape = tuple(full_shape)
        self._gen = generation
        self._epoch = model._epoch
        self.location = location
        self.units = units
        self.long_name = long_name
        self._ghost = model.nghost
        self._setter = setter
        self._interior = interior
        # Callable or None: called on a partial write (read-modify-write) only,
        # it returns the reason to refuse it, or "" to allow it.
        self._whole_only = whole_only

    # ---- lifetime -----------------------------------------------------
    def _alive(self):
        if self._model._epoch != self._epoch:
            raise RdbClosedError(
                f"field {self._name!r} belongs to a model that has been "
                f"closed; re-create the model or take a .copy() before "
                f"leaving the `with` block")

    def _fresh(self):
        """Bring the host buffer up to date if the solver has moved on.
        Silent re-sync; never raises for staleness (D3.4) -- see module
        docstring point 4."""
        self._alive()
        # ALWAYS ask the library: `rdb_ocean_refresh_host` is gated on the
        # handle's own `host_is_current` flag (a no-op flag check when
        # nothing moved), which is the only authority on whether the HOST
        # copy is current.  Comparing the step count against this Field's
        # own `_gen` is not: a Field constructed AFTER a step is stamped
        # with the current step count by its getter, so the old
        # `gen_now != self._gen` test skipped the refresh and every such
        # Field read stale host memory on the GPU build (the initial
        # state, if nothing else had refreshed it) -- silently, on
        # `-gpu=mem:separate` only.
        check(self._model._lib.rdb_ocean_refresh_host(
            self._model._handle), "rdb_ocean_refresh_host")
        self._gen = self._model._step_count()

    # ---- shape ---------------------------------------------------------
    @property
    def shape(self):
        if not self._interior:
            return self._full_shape
        g = self._ghost
        out = []
        for i, n in enumerate(self._full_shape):
            out.append(n - 2 * g if i < 2 else n)
        return tuple(out)

    @property
    def ndim(self):
        return len(self._full_shape)

    def _elem_offset(self):
        """Element offset (not bytes) of this view's origin into the full
        buffer -- ghost*stride on the first two (horizontal) axes only;
        there is no vertical halo."""
        if not self._interior:
            return 0
        g = self._ghost
        strides = _elem_strides(self._full_shape)
        off = 0
        for i in range(min(2, len(strides))):
            off += g * strides[i]
        return off

    # ---- numpy handshake (works without numpy ever being imported) ----
    @property
    def __array_interface__(self):
        """Zero-copy, F-ordered, READ-ONLY.

        Read-only is deliberate (decision 5): a writable view would let
        ``arr[...] = x`` mutate the mapped HOST array with no device
        push, silently discarded on the next kernel launch under
        ``mem:separate``.
        """
        self._fresh()
        itemsize = self._model._wp_bytes
        typestr = self._model._wp_typestr
        strides = _ffi.f_strides(self._full_shape, itemsize)
        offset_bytes = self._elem_offset() * itemsize
        return {
            "shape": self.shape,
            "typestr": typestr,
            "data": (self._ptr + offset_bytes, True),
            "strides": strides,
            "version": 3,
        }

    @property
    def with_halo(self) -> "Field":
        """The same array including ghost cells. Named, not the default --
        a ghost-inclusive default is what forces the ``[2:-2, 2:-2]``
        idiom this API exists to retire."""
        return Field(self._model, self._name, self._ptr, self._full_shape,
                     self._gen, self.location, self.units, self.long_name,
                     setter=None, interior=False)

    # ---- reads ----------------------------------------------------------
    def _flat(self):
        """Interior (or with_halo) contents as a flat Fortran-ordered
        ``array.array('d')``. Pure stdlib; no numpy."""
        return _ffi._array_interface_doubles(self, self.shape)

    def _check_index(self, idx, shape):
        """Full integer index with negatives resolved. Raises IndexError
        outside `shape`: past it lie ghost cells, then foreign memory."""
        norm = []
        for axis, (i, n) in enumerate(zip(idx, shape)):
            j = operator.index(i)
            if not -n <= j < n:
                raise IndexError(
                    f"{self._name}: index {j} is out of bounds for axis "
                    f"{axis} with size {n}")
            norm.append(j if j >= 0 else j + n)
        return tuple(norm)

    def __getitem__(self, idx):
        shape = self.shape
        if not isinstance(idx, tuple) and _is_whole(idx):
            return _ffi.nest_flat(self._flat(), shape)
        if isinstance(idx, tuple) and len(idx) == len(shape) and all(
                hasattr(i, "__index__") and not hasattr(i, "__len__")
                for i in idx):
            norm = self._check_index(idx, shape)
            self._fresh()
            itemsize = self._model._wp_bytes
            ctype = self._model._wp_ctype
            full_strides = _elem_strides(self._full_shape)
            base = self._elem_offset()
            off = base + sum(i * s for i, s in zip(norm, full_strides))
            return _ffi.read_element(self._ptr + off * itemsize, ctype)
        # Slices: numpy's own indexing over the zero-copy view when numpy is
        # importable, else nested lists for integers and slices.
        np = _numpy()
        if np is not None:
            return np.asarray(self)[idx]
        axes, keep = self._basic_index(idx, shape)
        flat = self._flat()
        out = array.array("d", [flat[o] for o in _offsets(axes, shape)])
        return _ffi.nest_flat(out, keep)

    def _basic_index(self, idx, shape):
        """`idx` (integers, slices, one Ellipsis) as one range per axis, plus
        the shape of the result, where integer axes are dropped."""
        parts = list(idx) if isinstance(idx, tuple) else [idx]
        n_dots = sum(p is Ellipsis for p in parts)
        if n_dots > 1 or len(parts) - n_dots > len(shape):
            raise IndexError(
                f"{self._name}: too many indices for shape {shape}")
        fill = [slice(None)] * (len(shape) - len(parts) + n_dots)
        at = next((n for n, p in enumerate(parts) if p is Ellipsis),
                  len(parts))
        parts[at:at + 1] = fill
        axes, keep = [], []
        for axis, (p, n) in enumerate(zip(parts, shape)):
            if isinstance(p, slice):
                axes.append(range(*p.indices(n)))
                keep.append(len(axes[-1]))
            elif hasattr(p, "__index__") and not hasattr(p, "__len__"):
                j = operator.index(p)
                if not -n <= j < n:
                    raise IndexError(
                        f"{self._name}: index {j} is out of bounds for axis "
                        f"{axis} with size {n}")
                axes.append(range(j % n, j % n + 1))
            else:
                raise RdbUnsupportedError(
                    f"{self._name}: indexing with {type(p).__name__} needs "
                    f"numpy, which is not installed. Integers and slices "
                    f"work without it.")
        return axes, tuple(keep)

    def copy(self):
        """An owned snapshot that does NOT track the solver -- the
        documented way to keep data across steps."""
        return _ffi.nest_flat(self._flat(), self.shape)

    def nodes(self):
        """``(x, y)``: the horizontal position of every point of this field,
        two ``(nx, ny)`` nested lists of the field's own horizontal shape.

        Degrees east and north on a geographic grid; metres from the
        south-west corner (or from the ``x=``, ``y=`` origin of a
        ``RectilinearGrid``) on a Cartesian one. ``model.z`` has the heights
        of the layer centres."""
        self._alive()
        model = self._model
        face_x = self.location[0] is Loc.FACE
        face_y = self.location[1] is Loc.FACE
        if model._is_cartesian():
            return self._cartesian_nodes(face_x, face_y)
        if face_x == face_y:
            suffix = "_corner" if face_x else ""
            return (getattr(model, "lon" + suffix).copy(),
                    getattr(model, "lat" + suffix).copy())
        # A face centre lies midway between the two corners that end it.
        di, dj = (0, 1) if face_x else (1, 0)
        nx, ny = self.shape[:2]

        def mid(a, b, wrap):
            step = b - a
            if wrap:
                step = (step + 180.0) % 360.0 - 180.0
            return a + 0.5 * step

        np = _numpy()
        if np is not None:
            return tuple(
                mid(c[:nx, :ny], c[di:nx + di, dj:ny + dj], wrap).tolist()
                for c, wrap in ((np.asarray(model.lon_corner), True),
                                (np.asarray(model.lat_corner), False)))
        lon, lat = model.lon_corner.copy(), model.lat_corner.copy()
        return tuple(
            [[mid(c[i][j], c[i + di][j + dj], wrap) for j in range(ny)]
             for i in range(nx)] for c, wrap in ((lon, True), (lat, False)))

    def _cartesian_nodes(self, face_x, face_y):
        """Positions on a Cartesian grid, whose ``dx`` and ``dy`` are one
        number each."""
        model = self._model
        nx, ny = self.shape[:2]
        dx, dy = model.dx[0, 0], model.dy[0, 0]
        x0, y0 = model._origin()
        x = [x0 + (i + (0.0 if face_x else 0.5)) * dx for i in range(nx)]
        y = [y0 + (j + (0.0 if face_y else 0.5)) * dy for j in range(ny)]
        return [[xi] * ny for xi in x], [list(y) for _ in x]

    # ---- writes (decision 5) -------------------------------------------
    def __setitem__(self, idx, value):
        self._alive()
        if self._setter is None:
            raise RdbReadOnlyError(
                f"{self._name!r} is read-only. Writable fields: "
                f"{', '.join(sorted(self._model.writable_fields))}. "
                f"(ssh/eta are diagnostic -- sum_k h - b -- set `h` or "
                f"`bathymetry` instead.)")
        shape = self.shape
        if _is_whole(idx):
            arr = self._whole_value(value, shape)
        else:
            refusal = self._whole_only() if self._whole_only else ""
            if refusal:
                raise RdbUnsupportedError(refusal)
            flat = self._flat()
            np = _numpy()
            if np is not None:
                np.frombuffer(flat).reshape(shape, order="F")[idx] = value
            else:
                axes, keep = self._basic_index(idx, shape)
                src = _ffi.as_scalar(value)
                if src is None:
                    src = _ffi.flatten_nested(value, keep)
                    for o, x in zip(_offsets(axes, shape), src):
                        flat[o] = x
                else:
                    for o in _offsets(axes, shape):
                        flat[o] = src
            arr = _ffi.make_double_array(flat)
        status = self._setter(self._model._handle, arr, *shape)
        check(status, f"{self._name} setter")
        # The setter left the DEVICE canonical; poison the generation so
        # the next read refreshes rather than pulling eagerly now.
        self._gen = -1

    def __repr__(self):
        locs = ", ".join(loc.value for loc in self.location)
        scope = "interior" if self._interior else "with_halo"
        return (f"Field({self._name}, ({locs}), shape={self.shape}, "
                f"unit={self.units!r}, {scope}, generation={self._gen})")


    @staticmethod
    def _whole_value(value, shape):
        """The setter argument for a whole-field write. A single number fills
        the field; with numpy, so does any array that broadcasts to it."""
        np = _numpy()
        if (np is not None and _ffi.as_scalar(value) is None
                and np.shape(value) != tuple(shape)):
            value = np.broadcast_to(np.asarray(value, dtype=float), shape)
        return _ffi.as_double_buffer(value, shape)


def _numpy():
    """numpy, or None where it is not installed."""
    try:
        import numpy
    except ImportError:
        return None
    return numpy


def _is_whole(idx):
    """Whether `idx` selects the whole field in its own shape."""
    parts = idx if isinstance(idx, tuple) else (idx,)
    return all(p is Ellipsis or (isinstance(p, slice) and p == slice(None))
               for p in parts)


def _offsets(axes, shape):
    """Flat Fortran-order offsets of the cells `axes` (one range per axis)
    selects, first axis fastest."""
    strides = _ffi.f_strides(shape, 1)
    out = [0]
    for rng, st in zip(reversed(axes), reversed(strides)):
        out = [o + i * st for o in out for i in rng]
    return out


class DiagnosticField(Field):
    """A read-only view onto the diag manager's OWN ``output_buffer`` for
    one registered diagnostic (P7) — no NetCDF round-trip.

    Unlike :class:`Field`, the generation is the diagnostic's own
    per-fire counter, not the outer step count, and needs no separate
    refresh call: the Fortran side (`ocean_diag_step`) pulls
    ``output_buffer`` host-ward UNCONDITIONALLY at every cadence fire,
    synchronously inside ``rdb_ocean_step`` — so by the time
    :meth:`Model.step` returns, the data is already host-current for
    anything that fired. ``_fresh`` is overridden to skip the
    generation-vs-step-count comparison (meaningless here — a
    diagnostic on a multi-hour cadence should not look "stale" between
    fires) and the ``rdb_ocean_refresh_host`` call (which does not
    even touch ``output_buffer``).

    Read-only: there is no Fortran setter for a diagnostic output
    buffer (`register_default_diags`/derived fills own the write path),
    so ``field[...] = x`` raises :class:`~rdb._errors.RdbReadOnlyError`
    via the inherited ``__setitem__`` (``setter=None``).
    """

    def _fresh(self):
        self._alive()


def _elem_strides(shape):
    return _ffi.f_strides(shape, 1)
