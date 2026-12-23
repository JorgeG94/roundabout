#!/usr/bin/env python3
"""Write the suspended-frazil experiment set from one base input.

    python3 make_frazil_cases.py BASE.toml OUTDIR

Each case is BASE with a few keys set (existing keys are edited in place, missing keys
and tables are added), so the same script prepares the idealised box and a realistic
run. The base must use `[ocean.ice] scheme = "cice"`. Every case, `clamp` included, gets
`COMMON`, and its own output directory, so restart files do not overwrite each other.
Standard library only.
"""

import re
import sys
from pathlib import Path

ICE, THERMO, FRAZIL = "ocean.ice", "ocean.ice_thermo", "ocean.ice_frazil"

# set in every case: what `clamp` means, and what the crystals need
COMMON = [
    (ICE, "frazil_column", "false"),
    (THERMO, "update_ocn_f", "true"),
    (FRAZIL, "enable", "false"),
]

# name: [(table, key, TOML value), ...]
CASES = {
    # controls: what a scheme WITHOUT crystals already does when one choice changes
    "clamp": [],
    "column": [
        (ICE, "frazil_column", "true"),
        (ICE, "pressure_dependent_frazil", "true"),
    ],
    "hfrazil010": [(THERMO, "hfrazilmin", "0.1")],
    "hfrazil020": [(THERMO, "hfrazilmin", "0.2")],
    "hfrazil030": [(THERMO, "hfrazilmin", "0.3")],
    "passive": [("ocean.tracers", "n_load_tracers", "1")],
    # suspended crystals, one size per run
    "frazil_r05": [(FRAZIL, "enable", "true"), (FRAZIL, "radius", "5.0e-4")],
    "frazil_r02": [(FRAZIL, "enable", "true"), (FRAZIL, "radius", "2.0e-4")],
    # the same without the crystals' effect on density
    "frazil_r05_nobuoy": [
        (FRAZIL, "enable", "true"),
        (FRAZIL, "radius", "5.0e-4"),
        (FRAZIL, "buoyancy", "false"),
    ],
    "frazil_r02_nobuoy": [
        (FRAZIL, "enable", "true"),
        (FRAZIL, "radius", "2.0e-4"),
        (FRAZIL, "buoyancy", "false"),
    ],
}


def set_key(lines, table, key, value):
    """Set `key = value` in `[table]`, editing or adding as needed."""
    header = re.compile(r"\s*\[\s*" + re.escape(table) + r"\s*\]")
    start = next((n for n, line in enumerate(lines) if header.match(line)), None)
    if start is None:
        return [*lines, f"[{table}]", f"{key} = {value}"]
    end = next(
        (n for n in range(start + 1, len(lines)) if re.match(r"\s*\[", lines[n])), len(lines)
    )
    found = re.compile(r"\s*" + re.escape(key) + r"\s*=")
    out = [line for n, line in enumerate(lines) if not (start < n < end and found.match(line))]
    out.insert(start + 1, f"{key} = {value}")
    return out


def quoted(lines, table, key):
    """Value of a string key of `[table]`, or None."""
    here = None
    for line in lines:
        head = re.match(r"\s*\[\s*([\w.]+)\s*\]", line)
        if head:
            here = head.group(1)
        hit = re.match(r"\s*" + re.escape(key) + r"\s*=\s*([\"'])(.*?)\1", line)
        if hit and here == table:
            return hit.group(2)
    return None


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    base, outdir = Path(sys.argv[1]), Path(sys.argv[2])
    text = base.read_text().splitlines()
    if quoted(text, ICE, "scheme") != "cice":
        sys.exit(f'{base}: the base needs [ocean.ice] scheme = "cice"')
    output = Path(quoted(text, "ocean.diag", "filename") or base.stem)
    results = quoted(text, "output", "output_dir") or "./output"
    outdir.mkdir(parents=True, exist_ok=True)
    for name, edits in CASES.items():
        lines = [f"# {base.name}, case '{name}', written by make_frazil_cases.py", *text]
        for edit in [*COMMON, *edits]:
            lines = set_key(lines, *edit)
        lines = set_key(lines, "output", "output_dir", f'"{results}_{name}"')
        out = output.with_name(f"{output.stem}_{name}{output.suffix}")
        lines = set_key(lines, "ocean.diag", "filename", f'"{out}"')
        path = outdir / f"{base.stem}_{name}.toml"
        path.write_text("\n".join(lines) + "\n")
        print(path)


if __name__ == "__main__":
    main()
