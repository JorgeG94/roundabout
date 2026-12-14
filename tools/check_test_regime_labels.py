#!/usr/bin/env python3
"""Pre-commit guard: every rdb ctest entry must carry a regime LABEL.

Every test registered in tests/CMakeLists.txt must be attributable to a regime
suite (`ctest -L ocean` / `-L core`).  (The coastal regime was carved out into
its own repository; `coastal` is no longer a legal label — tests/CMakeLists.txt
is the authority and fails configure on it.)
Four things are enforced, all in tests/CMakeLists.txt:

  1. Every RDB_TESTS row has exactly 5 `|`-separated fields and the 5th
     (regime) is one of: ocean / core / ocean+core.
  2. Every test named in MPI_TESTS has a matching
     `set(MPI_TEST_REGIME_<name> <regime>)` with a valid single regime.
  3. Every literally-named `add_test(NAME rdb_...)` (the extra MPI
     rank-count legs) appears in some `set_tests_properties(... LABELS ...)`.
  4. Inside the gated MPI block (`if(RDB_ENABLE_MPI AND
     RDB_ENABLE_MPI_TESTS)` ... its matching `endif()`) every LABELS value
     carries the `mpi` label, and every literally-named leg registered
     there is labelled inside the block — `ctest -L mpi` must select the
     whole multi-rank suite and no leg of the block may leak into the
     default bare `ctest`.

The pic / test-drive dependency self-tests are registered by their own
(vendored) build systems and are deliberately NOT covered here — they are not
rdb tests.  CMake enforces 1-2 fail-loud at configure time as well; this
hook catches it before a configure is ever run.  Rule 4 is textual only:
CMake cannot see the final label of a generated name, so this hook is the
sole guard for the unit / MPI suite split.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TESTS_CMAKE = ROOT / "tests" / "CMakeLists.txt"

VALID_REGIMES = {"ocean", "core", "ocean+core"}


def gated_mpi_block(text: str) -> str | None:
    """The gated MPI block (`if(RDB_ENABLE_MPI AND RDB_ENABLE_MPI_TESTS)`
    through its matching `endif()`), or None if it cannot be located.

    Nested if/endif pairs are depth-counted over line-anchored `if(` /
    `endif(` tokens — comments and strings in tests/CMakeLists.txt never
    start a line with either, so plain line anchoring is safe here."""
    opener = re.search(
        r"^[ \t]*if\s*\(\s*RDB_ENABLE_MPI\s+AND\s+RDB_ENABLE_MPI_TESTS\s*\)",
        text,
        re.M,
    )
    if opener is None:
        return None
    depth = 0
    for tok in re.finditer(r"^[ \t]*(if|endif)[ \t]*\(", text[opener.start():], re.M):
        depth += 1 if tok.group(1) == "if" else -1
        if depth == 0:
            # tok positions are relative to the searched slice — make the
            # end absolute before slicing the original text.
            return text[opener.start():opener.start() + tok.end()]
    return None


def main() -> int:
    text = TESTS_CMAKE.read_text(encoding="utf-8", errors="replace")
    errors: list[str] = []

    # ------------------------------------------------------------------ 1.
    # RDB_TESTS rows: every quoted |-row must have 5 fields, valid regime.
    rows = [m for m in re.findall(r'"(test_[^"]*)"', text) if "|" in m]
    if not rows:
        errors.append("no RDB_TESTS rows found — parser broken or list renamed")
    for row in rows:
        fields = row.split("|")
        if len(fields) != 5:
            errors.append(
                f"RDB_TESTS row '{row}' has {len(fields)} fields; expected 5 "
                "(<test-name>|<module-name>|<collect-fn>|<suite-display>|<regime>)"
            )
        elif fields[4] not in VALID_REGIMES:
            errors.append(
                f"RDB_TESTS row '{fields[0]}': invalid regime '{fields[4]}' "
                f"(must be one of: {', '.join(sorted(VALID_REGIMES))})"
            )

    # ------------------------------------------------------------------ 2.
    # MPI_TESTS entries need a valid MPI_TEST_REGIME_<name>.
    mpi_block = re.search(r"set\(MPI_TESTS\s+([^)]*)\)", text)
    mpi_tests = mpi_block.group(1).split() if mpi_block else []
    regime_sets = dict(
        re.findall(r"set\(MPI_TEST_REGIME_(\w+)\s+(\S+)\)", text)
    )
    for t in mpi_tests:
        regime = regime_sets.get(t)
        if regime is None:
            errors.append(
                f"MPI test '{t}' has no set(MPI_TEST_REGIME_{t} <regime>)"
            )
        elif regime not in VALID_REGIMES - {"ocean+core"}:
            errors.append(
                f"MPI test '{t}': invalid regime '{regime}' "
                "(must be ocean or core)"
            )

    # ------------------------------------------------------------------ 3.
    # Literally-named add_test entries (extra MPI rank-count legs) must be
    # labelled via an explicit set_tests_properties(... LABELS ...).
    labelled: set[str] = set()
    for props in re.findall(r"set_tests_properties\(([^)]*)\)", text):
        if "LABELS" not in props:
            continue
        labelled.update(re.findall(r"\brdb_\w+", props))
    for name in re.findall(r"add_test\(\s*NAME\s+(rdb_\w+)", text):
        # names containing ${...} are handled by the loops above; the regex
        # only matches fully literal names.
        if name not in labelled:
            errors.append(
                f"ctest entry '{name}' is registered with add_test but never "
                "given a regime LABEL via set_tests_properties(... LABELS ...)"
            )

    # ------------------------------------------------------------------ 4.
    # Inside the gated MPI block every label must carry `mpi` and every
    # literal leg registered there must be labelled there: those legs are
    # the multi-rank bit-identity integration runs that must stay out of
    # the default bare `ctest` — the exact regression RDB_ENABLE_MPI_TESTS
    # exists to prevent. `ctest -L mpi` is the opt-in suite.
    gated = gated_mpi_block(text)
    gated_label_sites = 0
    gated_labelled: set[str] = set()
    if gated is None:
        errors.append(
            "cannot locate the gated MPI test block "
            "(if(RDB_ENABLE_MPI AND RDB_ENABLE_MPI_TESTS) ... endif) — "
            "parser broken or the block was renamed"
        )
    else:
        for props in re.findall(r"set_tests_properties\(([^)]*)\)", gated):
            if "LABELS" not in props:
                continue
            gated_label_sites += 1
            # NB: for generated names (`rdb_..._${np}rank`) this scan and
            # the add_test scan below extract the same truncated prefix
            # (`rdb_..._mpi_`), so generated legs cancel out and only truly
            # literal names are checked — the same trick as rule 3.
            gated_labelled.update(re.findall(r"\brdb_\w+", props))
            label = re.search(r'\bLABELS\s+"([^"]*)"', props)
            if label is None:
                errors.append(
                    "gated MPI set_tests_properties sets LABELS but no "
                    f"quoted value: '{props.strip().splitlines()[0].strip()}'"
                )
                continue
            if "mpi" not in label.group(1).split(";"):
                errors.append(
                    f'gated MPI leg label "{label.group(1)}" must carry the '
                    "'mpi' label (e.g. \"ocean;mpi\") so ctest -L mpi "
                    "selects every leg and a bare ctest stays the unit suite"
                )
        for name in re.findall(r"add_test\(\s*NAME\s+(rdb_\w+)", gated):
            if name not in gated_labelled:
                errors.append(
                    f"ctest entry '{name}' is registered inside the gated "
                    "MPI block but not labelled inside it — every leg of "
                    "the block must carry its LABELS there (e.g. LABELS "
                    "\"ocean;mpi\")"
                )
        if gated_label_sites == 0:
            errors.append(
                "the gated MPI block was found but contains no "
                "set_tests_properties LABELS site — parser broken?"
            )

    if errors:
        print("check_test_regime_labels: FAIL")
        for e in errors:
            print(f"  - {e}")
        print(
            "\nEvery rdb ctest entry must carry a regime label so the "
            "ocean / core suites stay separable (ctest -L <regime>). "
            "Inside the gated MPI block the label must also carry 'mpi' "
            "so ctest -L mpi stays the exact multi-rank suite."
        )
        return 1
    print(
        f"check_test_regime_labels: OK "
        f"({len(rows)} RDB_TESTS rows, {len(mpi_tests)} MPI tests, "
        f"{gated_label_sites} gated MPI label sites)"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
