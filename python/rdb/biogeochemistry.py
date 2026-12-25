"""Ocean biogeochemistry. ``Model(..., biogeochemistry=WombatLite())``."""

from __future__ import annotations

from ._options import check_options, write_options

_INITIAL = "ic_uniform_"


class WombatLite:
    """WOMBAT-lite. -> `[ocean.wombatlite] enable=true`.

    ``WombatLite(sources=True, sinking=True, gas_exchange=False,
    initial=None, **options)``

    - ``sources``: light, growth, grazing and remineralisation;
      ``sinking``: sinking detritus and CaCO3, and the sediment;
      ``gas_exchange``: air-sea CO2 and O2, which needs bulk forcing.
      ``WombatLite(sources=False, sinking=False)`` carries passive tracers.
    - ``initial``: uniform starting values by tracer name, in mol/kg, for
      example ``dict(no3=3e-5, dic=2.25e-3, alk=2.4e-3)``. With ``sources``
      the model needs ``dic`` and ``alk``.
    - ``**options``: any other knob of the group.

    ``sources`` needs the shortwave on its own:
    ``forcing=[SurfaceFluxComponents(), ShortwavePenetration(
    source="q_sw")]``. The tracers are then in ``model.tracer_names`` and
    ``model.tracer("no3")``.
    """

    def __init__(self, sources=True, sinking=True, gas_exchange=None, *,
                 initial=None, **options):
        for name, value in (initial or {}).items():
            options[_INITIAL + name] = value
        self.options = check_options("WombatLite", "ocean_wombatlite", dict(
            options, sources=sources, sinking=sinking,
            gas_exchange=gas_exchange))
        if initial:
            self.options.setdefault("ic_source", "uniform")

    def apply(self, config):
        config.ocean_wombatlite.enable = True
        write_options(config, "ocean_wombatlite", self.options)
