"""Roundabout ocean C-grid dyn-core -- Python runtime driver (P3).

Stdlib only (no numpy; see ``_ffi.py``'s module docstring). A handle-based
driver over the ocean C ABI (``include/rdb_ocean.h``): build a config
(TOML text, for now), create a solver, step it, read and write state
arrays, destroy it.

    import rdb
    with rdb.Model(config_text) as model:
        model.step(10)
        print(model.time, model.total_mass)
        sst = model.temperature[:, :, -1]   # surface layer, degC
"""

from ._config import Config
from ._errors import (AlreadyExistsError, BadShapeError,
                       BathymetrySignError, ConfigConflictError,
                       ConfigParseError, ConfigValidationError,
                       InvalidHandleError, NoBoundaryLayerWarning,
                       NotInitialisedError, NotPendingError,
                       RdbClosedError, RdbConfigError, RdbError,
                       RdbHandleError, RdbIOError,
                       RdbInitialConditionError, RdbReadOnlyError,
                       RdbRestartError, RdbSetupError,
                       RdbUnsupportedError, RestartDecompMismatch,
                       RestartGridMismatch, RestartSchemaMismatch,
                       TracerNotFoundError, UnknownKnobError)
from ._ffi import (BATHY_DEPTH_POSITIVE_DOWN, BATHY_HEIGHT_POSITIVE_UP,
                    LibraryNotFoundError, available_diagnostics,
                    find_library, get_lib)
from ._field import DiagnosticField, Field, Loc
from ._knob import RdbDeadKnobWarning
from ._model import Model
from .diagnostics import Diagnostics, Duration, Restart

__all__ = [
    "Model", "Field", "DiagnosticField", "Loc",
    "Config", "RdbDeadKnobWarning",
    "Diagnostics", "Duration", "Restart", "available_diagnostics",
    "find_library", "get_lib", "LibraryNotFoundError",
    "BATHY_DEPTH_POSITIVE_DOWN", "BATHY_HEIGHT_POSITIVE_UP",
    "RdbError", "RdbConfigError", "ConfigParseError",
    "ConfigValidationError", "RdbSetupError",
    "RdbInitialConditionError", "RdbIOError", "RdbHandleError",
    "InvalidHandleError", "AlreadyExistsError", "NotInitialisedError",
    "TracerNotFoundError", "BadShapeError", "NotPendingError",
    "RdbRestartError", "RestartSchemaMismatch", "RestartDecompMismatch",
    "RestartGridMismatch", "RdbClosedError", "RdbReadOnlyError",
    "RdbUnsupportedError", "BathymetrySignError", "ConfigConflictError",
    "NoBoundaryLayerWarning", "UnknownKnobError",
]


def working_precision() -> int:
    """Bytes per working-precision float in the loaded build (4 or 8)."""
    return get_lib().wp_bytes
