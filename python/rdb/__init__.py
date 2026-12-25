"""Python driver of the Roundabout ocean model.

Builds a configuration, creates a solver in this process, steps it, and reads
and writes its arrays, through the C calls of ``include/rdb_ocean.h``. The
guide is ``rdb_docs/source/python_interface.rst``. Only the standard library
is needed; numpy is used where it is installed.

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
                    LibraryNotFoundError, LibraryVersionError,
                    available_diagnostics,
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
    "LibraryVersionError",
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


#: Version of the source, as in CMakeLists.txt.
__version__ = "0.1.0"


def working_precision() -> int:
    """Bytes per working-precision float in the loaded build (4 or 8)."""
    return get_lib().wp_bytes
