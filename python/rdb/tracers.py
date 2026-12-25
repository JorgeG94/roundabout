"""P5 D2.12 -- tracers. `[ocean.tracers]` + the registry.

Ordering (D6.7): tracer registration must precede `enter_data`, which
closes `registry_locked` (`rdb_multilayer_state.F90:533`). So tracers are
a `Model()` constructor argument, never a post-create method.
"""

from __future__ import annotations

from ._ffi import as_scalar


class IdealAge:
    """``IdealAge(young_value=0.0, surface_growth_rate=0.0)``
    -> `[ocean.tracers] enable_ideal_age` + the two knobs."""

    def __init__(self, young_value=0.0, surface_growth_rate=0.0):
        self.young_value = young_value
        self.surface_growth_rate = surface_growth_rate

    def apply(self, config):
        config.ocean_tracers.enable_ideal_age = True
        config.ocean_tracers.ideal_age_young_val = float(self.young_value)
        config.ocean_tracers.ideal_age_sfc_growth_rate = float(
            self.surface_growth_rate)


class PseudoSalt:
    """``PseudoSalt()`` -> `enable_pseudo_salt`. Shao (2016) verification
    tracer: seeded to S, given S's surface salt flux and KPP nonlocal
    mirror; its deviation from S measures the passive-vs-active
    transport-path error."""

    def apply(self, config):
        config.ocean_tracers.enable_pseudo_salt = True


class TracerBounds:
    """``TracerBounds(salinity=(0.0, 40.0), temperature=(-2.0, 40.0))``
    -> `[tracer] S_min/S_max/T_min/T_max`.

    **No effect today.** The model stores these bounds and never applies
    them, so nothing is clamped; setting one gives `RdbDeadKnobWarning`."""

    def __init__(self, salinity=None, temperature=None):
        self.salinity, self.temperature = salinity, temperature

    def apply(self, config):
        if self.salinity is not None:
            config.tracer.S_min = float(self.salinity[0])
            config.tracer.S_max = float(self.salinity[1])
        if self.temperature is not None:
            config.tracer.T_min = float(self.temperature[0])
            config.tracer.T_max = float(self.temperature[1])


class PassiveTracer:
    """A tracer the flow carries without feeling it: a dye, a CFC.
    -> one entry of `[ocean.tracers] passive`.

    ``PassiveTracer(name, units="1", initial=0.0)``. ``initial`` is the
    starting concentration in ``units``: a number, or an array ``(nx, ny,
    nz)`` with ``k = 0`` at the bed. ``name`` has at most 16 letters, digits
    and ``_``, and is not the name of a diagnostic. A model takes up to 8.

    Read and write it with ``model.tracer(name)``, between steps too, which
    is how to give it a source. Its output is the diagnostic ``name``. Rain
    and water entering an open edge carry none of it.
    """

    def __init__(self, name, units="1", initial=0.0):
        self.name, self.units = str(name), str(units)
        for text in (self.name, self.units):
            if "," in text or ":" in text:
                raise ValueError(f"PassiveTracer: {text!r} may not hold "
                                 f"',' or ':'")
        value = as_scalar(initial)
        #: The array given for `initial`, else None.
        self.stage = initial if value is None else None
        self.initial = 0.0 if value is None else value

    def entry(self):
        """The text of this tracer in the knob."""
        return f"{self.name}: {self.units}: {self.initial!r}"

    def apply(self, config):
        _PassiveTracers([self]).apply(config)


class _PassiveTracers:
    """All the `PassiveTracer` of a model, which share one knob."""

    def __init__(self, tracers):
        self.tracers = tracers

    def apply(self, config):
        config.ocean_tracers.passive = ", ".join(
            t.entry() for t in self.tracers)
