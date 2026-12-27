"""Sea ice. ``Model(..., sea_ice=SeaIce())`` or a list of these objects."""

from __future__ import annotations

from ._options import check_options, write_options


class SeaIce:
    """Switches sea ice on. -> `[ocean.ice] enable=true`.

    ``SeaIce(scheme="sis2", transport=None, dynamics=None, thermo=None,
    shortwave=None, ridging=None, rheology=None, atmosphere=None,
    **options)``

    - ``scheme``: ``"sis2"`` (SIS2-derived, the model default) or ``"cice"``
      (the CICE6/Icepack one).
    - ``transport``, ``dynamics``: both False by default in the model, so ice
      only grows and melts in place. Moving ice needs both.
    - ``**options``: any other knob of `[ocean.ice]`, for example
      ``ncat=5, hfreeze=10.0``.
    - ``thermo``, ``shortwave``, ``ridging``, ``rheology``, ``atmosphere``:
      dicts of knobs of `[ocean.ice_thermo]`, `[ocean.ice_sw]`,
      `[ocean.ice_ridge]`, `[ocean.ice_dyn]` and `[ocean.ice_atm]`, for
      example ``rheology=dict(ndte=240)``.

    Start with ice by adding an `InitialIce`; without one it forms from open
    water.
    """

    _GROUPS = {"thermo": "ocean_ice_thermo", "shortwave": "ocean_ice_sw",
               "ridging": "ocean_ice_ridge", "rheology": "ocean_ice_dyn",
               "atmosphere": "ocean_ice_atm"}

    def __init__(self, scheme=None, transport=None, dynamics=None, *,
                 thermo=None, shortwave=None, ridging=None, rheology=None,
                 atmosphere=None, **options):
        self.options = check_options("SeaIce", "ocean_ice", dict(
            options, scheme=scheme, transport=transport, dynamics=dynamics))
        given = {"thermo": thermo, "shortwave": shortwave,
                 "ridging": ridging, "rheology": rheology,
                 "atmosphere": atmosphere}
        self.parts = {
            group: check_options(f"SeaIce({arg}=)", group, given[arg] or {})
            for arg, group in self._GROUPS.items()}

    def apply(self, config):
        config.ocean_ice.enable = True
        write_options(config, "ocean_ice", self.options)
        for group, options in self.parts.items():
            write_options(config, group, options)


class InitialIce:
    """Ice at the start of the run. -> `[ocean.ice_ic]`.

    ``InitialIce(thickness, concentration=1.0, snow=None, temperature=None,
    salinity=None, north_of=None, south_of=None)``

    Without ``north_of``/``south_of`` the ice covers every wet cell. With
    them it covers the cells poleward of those latitudes (degrees), at full
    concentration. ``thickness`` and ``snow`` are in m, over the ice.
    """

    def __init__(self, thickness, concentration=None, snow=None,
                 temperature=None, salinity=None, north_of=None,
                 south_of=None):
        by_latitude = north_of is not None or south_of is not None
        if by_latitude and concentration is not None:
            raise ValueError("InitialIce: concentration= only applies "
                             "without north_of=/south_of=; ice given by "
                             "latitude covers its cells fully")
        if not by_latitude and concentration is None:
            concentration = 1.0
        self.options = dict(
            conc_config="latitudes" if by_latitude else "uniform",
            conc=concentration, h_ice=thickness, h_snow=snow,
            t_ice=temperature, s_ice=salinity, arctic_edge=north_of,
            antarctic_edge=south_of)

    def apply(self, config):
        write_options(config, "ocean_ice_ic", self.options)


class LandfastIce:
    """Ice held in place by grounded icebergs or an observed map.
    -> `[ocean.ice_fast] enable=true`; the arguments are its knobs, for
    example ``LandfastIce(berg_file="bergs.nc")``."""

    def __init__(self, **options):
        self.options = check_options("LandfastIce", "ocean_ice_fast", options)

    def apply(self, config):
        config.ocean_ice_fast.enable = True
        write_options(config, "ocean_ice_fast", self.options)


class SuspendedFrazil:
    """Frazil crystals carried by the water, which become sea ice where they
    surface. -> `[ocean.ice_frazil] enable=true`; the arguments are its knobs,
    for example ``SuspendedFrazil(radius=5e-4)``. Needs ``SeaIce("cice")``."""

    def __init__(self, **options):
        self.options = check_options("SuspendedFrazil", "ocean_ice_frazil",
                                     options)

    def apply(self, config):
        config.ocean_ice_frazil.enable = True
        write_options(config, "ocean_ice_frazil", self.options)
