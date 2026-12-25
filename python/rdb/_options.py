"""Keyword arguments that go straight to the knobs of one config group.

The curated objects name the arguments most runs need and take the rest of
their group by knob name (``SeaIce(hfreeze=10.0)``). The names come from the
generated config, so they are complete and a misspelling raises."""

from __future__ import annotations

from ._config import Config
from ._knob import suggest


def knob_names(group):
    """Every knob of `Config.<group>`."""
    cls = getattr(Config, group)
    return {n for n in vars(cls) if hasattr(getattr(cls, n), "kind")}


def check_options(owner, group, options):
    """`options` as a dict, or a TypeError for a name `group` lacks."""
    known = knob_names(group)
    for name in options:
        if name not in known:
            raise TypeError(
                f"{owner} got an unexpected argument {name!r}"
                f"{suggest(name, known)} (it takes the knobs of "
                f"[{getattr(Config, group)._table}])")
    return dict(options)


def write_options(config, group, options):
    """Set the options that are not None; the others stay unwritten, so the
    model default holds."""
    target = getattr(config, group)
    for name, value in options.items():
        if value is not None:
            setattr(target, name, value)
