"""Ice-shelf cavities. ``Model(..., ice_shelf=[IceShelf(...), BasalMelt()])``."""

from __future__ import annotations

from pathlib import Path

from ._errors import RdbIOError
from ._options import check_options, write_options


class IceShelf:
    """The ice base over the ocean. -> `[ocean.cavity_dyn] enable=true`.

    ``IceShelf(depth=None, slope=None, file=None, **options)``

    - ``IceShelf(depth=300.0)``: a flat base at that depth (m);
    - ``IceShelf(depth=700.0, slope=-1e-3, draft_x0=0.0)``: a base at
      ``depth`` where ``x = draft_x0`` that deepens by ``slope`` (m per m)
      towards larger x;
    - ``IceShelf(file="geometry.nc", draft_var="iceDraft",
      draft_sign="elevation")``: a map on the model grid.

    ``draft_x0``, ``draft_x1``, ``draft_y0``, ``draft_y1`` box the shelf in,
    and any other knob of the group is an argument too. The model needs
    ``pressure=FiniteVolumeMOM6(p_top_in_bc=True)`` and a `Sigma` or fixed
    vertical coordinate under a shelf, and refuses anything else.
    """

    def __init__(self, depth=None, slope=None, file=None, **options):
        if (file is None) == (depth is None):
            raise ValueError("IceShelf takes depth= (with an optional "
                             "slope=) or file=")
        if slope is not None and "draft_x0" not in options:
            raise ValueError("IceShelf: slope= needs draft_x0=, the x where "
                             "the base is at depth=")
        if file is not None:
            if slope is not None:
                raise ValueError("IceShelf: slope= goes with depth=")
            if not Path(file).is_file():
                raise RdbIOError(f"IceShelf: file not found: {file}")
            given = dict(draft_config="file", draft_file=str(file))
        else:
            given = dict(draft_config="flat" if slope is None else "linear",
                         draft_depth=depth, draft_slope=slope)
        self.options = check_options("IceShelf", "ocean_cavity_dyn",
                                     dict(options, **given))

    def apply(self, config):
        config.ocean_cavity_dyn.enable = True
        write_options(config, "ocean_cavity_dyn", self.options)


class BasalMelt:
    """Melting at the ice base. -> `[ocean.cavity_melt] enable=true` and the
    ISOMIP+ freezing point (`[ocean.eos] tfreeze_set="isomip"`), which the
    model requires with it. The arguments are the knobs of the first group,
    for example ``BasalMelt(gamma_t=0.022)``. Needs an `IceShelf` and
    ``forcing=[SurfaceFluxComponents()]``."""

    def __init__(self, **options):
        self.options = check_options("BasalMelt", "ocean_cavity_melt",
                                     options)

    def apply(self, config):
        config.ocean_cavity_melt.enable = True
        config.ocean_eos.tfreeze_set = "isomip"
        write_options(config, "ocean_cavity_melt", self.options)


class TopDrag:
    """Drag of the ice base on the water. -> `[ocean.tdrag] enable=true`; the
    arguments are its knobs, for example ``TopDrag(cd=2.5e-3)``."""

    def __init__(self, **options):
        self.options = check_options("TopDrag", "ocean_tdrag", options)

    def apply(self, config):
        config.ocean_tdrag.enable = True
        write_options(config, "ocean_tdrag", self.options)
