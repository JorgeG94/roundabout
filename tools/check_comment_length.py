#!/usr/bin/env python3
"""Find Fortran comment blocks longer than FORTRAN_STYLE.md allows.

    python3 tools/check_comment_length.py [paths...]          # default: src app tests benchmarks
    python3 tools/check_comment_length.py --max-lines 7 src
    python3 tools/check_comment_length.py --sort length --per-file src/core/ice
    python3 tools/check_comment_length.py --baseline tools/comment_length_baseline.json  # pre-commit

A comment block is a run of consecutive full-line comments: `!` comments and
`!!` FORD docstrings alike, so a `!` header that runs straight into a `!!`
docstring is one block. Blank lines, code, preprocessor lines (`#...`) and
directives (`!$acc`, `!$omp`, `!$` conditional code, `!DIR$`, `!GCC$`, ...)
end a block. Trailing comments after code are not counted, and neither is a
license / provenance preamble (a run of plain `!` lines naming
`SPDX-License-Identifier` or `Copyright`): it must stay verbatim.

The limit is --max-lines (default 10), except for a module header -- a block
before the first `module` / `submodule` / `program` statement, or directly
after it -- which gets --header-lines (default 25).

With `--paragraphs`, a bare `!` or `!!` line also ends a block, so each
paragraph of a long docstring is measured on its own.

Prints `file:start-end: N lines` (`[header]` marked) for each block over its
limit and exits 1 when there is at least one. Build trees, .git and
tmp_local_artifacts are skipped.

With --baseline (the pre-commit hook), the over-limit blocks recorded per file
in the baseline are tolerated: a file fails only when it has more of them, or
more comment lines in them, than its entry (a file with no entry allows none).
The baseline is a ratchet: lower it after a cleanup with --write-baseline.
"""
from __future__ import annotations

import argparse
import json
import re
import signal
import sys
from collections import Counter
from pathlib import Path

EXTS = {'.f90', '.F90', '.f', '.F', '.inc'}
SKIP_DIRS = {'.git', 'tmp_local_artifacts'}
# Compiler directives and OpenMP/OpenACC conditional-compilation sentinels: code, not comments.
DIRECTIVE_RE = re.compile(r'^!(\$|dir\$|dec\$|gcc\$|nec\$|pgi\$|ibm\*|ocl\b)', re.IGNORECASE)
BARE_COMMENT_RE = re.compile(r'^!+\s*$')
LICENSE_RE = re.compile(r'SPDX-License-Identifier|\bCopyright\b')
UNIT_RE = re.compile(r'^(module(?!\s+(procedure|subroutine|function|pure|elemental|impure|recursive)\b)|submodule|program)\b', re.IGNORECASE)


def skipped(path: Path) -> bool:
    return any(p in SKIP_DIRS or p.startswith('build') or p.endswith('_build') for p in path.parts)


def sources(paths):
    for p in map(Path, paths):
        if p.is_file():
            yield p
            continue
        for f in sorted(p.rglob('*')):
            if f.suffix in EXTS and f.is_file() and not skipped(f.relative_to(p)):
                yield f


def is_comment(stripped: str) -> bool:
    return stripped.startswith('!') and not DIRECTIVE_RE.match(stripped)


def comment_blocks(lines: list[str], paragraphs: bool):
    """Yield (first_line, last_line) of each comment block, 1-based and inclusive."""
    start = None
    for n, line in enumerate(lines, 1):
        stripped = line.strip()
        if is_comment(stripped) and not (paragraphs and BARE_COMMENT_RE.match(stripped)):
            if start is None:
                start = n
            continue
        if start is not None:
            yield start, n - 1
            start = None
    if start is not None:
        yield start, len(lines)


def license_lines(lines: list[str], start: int, end: int) -> int:
    """Lines of the block that are a license / provenance preamble, which no limit counts.

    A preamble is a run of plain `!` lines (not `!!` docstrings) that names a
    licence or a copyright (`SPDX-License-Identifier`, `Copyright`).
    """
    exempt, run = 0, []
    for n in range(start, end + 2):
        stripped = lines[n - 1].strip() if n <= end else ''
        if n <= end and stripped.startswith('!') and not stripped.startswith('!!'):
            run.append(stripped)
            continue
        if any(LICENSE_RE.search(r) for r in run):
            exempt += len(run)
        run = []
    return exempt


def header_blocks(lines: list[str], blocks) -> set[tuple[int, int]]:
    """The blocks that form a module header: before the first program-unit statement, or directly after one."""
    unit_lines = [n for n, line in enumerate(lines, 1) if UNIT_RE.match(line.strip())]
    first_unit = unit_lines[0] if unit_lines else 0
    out = set()
    for start, end in blocks:
        if start < first_unit:
            out.add((start, end))
            continue
        prev = start - 1  # nearest non-blank line above the block
        while prev >= 1 and not lines[prev - 1].strip():
            prev -= 1
        if prev in unit_lines:
            out.add((start, end))
    return out


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('paths', nargs='*', default=['src', 'app', 'tests', 'benchmarks'])
    ap.add_argument('--max-lines', type=int, default=10,
                    help='longest allowed block, in lines (default 10)')
    ap.add_argument('--header-lines', type=int, default=25,
                    help='longest allowed module header block (default 25)')
    ap.add_argument('--paragraphs', action='store_true',
                    help='a bare `!` / `!!` line ends a block (measure docstring paragraphs)')
    ap.add_argument('--sort', choices=('file', 'length'), default='file',
                    help='order of the listing (default: file, then line)')
    ap.add_argument('--per-file', action='store_true',
                    help='after the listing, count the long blocks per file, most first')
    ap.add_argument('--baseline', type=Path,
                    help='JSON of tolerated over-limit blocks per file; fail only on growth')
    ap.add_argument('--write-baseline', type=Path,
                    help='record the current over-limit blocks per file to this JSON and exit 0')
    args = ap.parse_args(argv)

    hits = []  # (path, start, end, length, is_header)
    for f in sources(args.paths):
        lines = f.read_text(errors='replace').splitlines()
        blocks = list(comment_blocks(lines, args.paragraphs))
        headers = header_blocks(lines, blocks)
        for start, end in blocks:
            length = end - start + 1 - license_lines(lines, start, end)
            is_header = (start, end) in headers
            if length > (args.header_lines if is_header else args.max_lines):
                hits.append((f.as_posix(), start, end, length, is_header))

    per_file: dict[str, list[int]] = {}
    for h in hits:
        entry = per_file.setdefault(h[0], [0, 0])
        entry[0] += 1
        entry[1] += h[3]

    if args.write_baseline:
        data = {path: {'blocks': c, 'lines': n} for path, (c, n) in sorted(per_file.items())}
        args.write_baseline.write_text(json.dumps(data, indent=1) + '\n')
        print(f'check_comment_length: wrote {len(data)} file(s), {len(hits)} block(s) to {args.write_baseline}')
        return 0

    if args.baseline:
        base = json.loads(args.baseline.read_text())
        grew, shrank = [], []
        for path, (c, n) in sorted(per_file.items()):
            b = base.get(path, {'blocks': 0, 'lines': 0})
            if c > b['blocks'] or n > b['lines']:
                grew.append(f"{path}: {c} block(s), {n} lines over the limit (baseline {b['blocks']}, {b['lines']})")
        for f in sources(args.paths):
            path = f.as_posix()
            b = base.get(path)
            c, n = per_file.get(path, [0, 0])
            if b and (c < b['blocks'] or n < b['lines']):
                shrank.append(path)
        hits = [h for h in hits if any(g.startswith(h[0] + ':') for g in grew)]
        if args.sort == 'length':
            hits.sort(key=lambda h: (-h[3], h[0], h[1]))
        for path, start, end, length, is_header in hits:
            print(f'{path}:{start}-{end}: {length} lines' + (' [header]' if is_header else ''))
        for g in grew:
            print(g)
        if shrank:
            print(f'check_comment_length: {len(shrank)} file(s) now below the baseline; lower it with '
                  f'--write-baseline {args.baseline}')
        if grew:
            print(f'check_comment_length: {len(grew)} file(s) grew past the baseline: shorten the blocks listed '
                  f'({args.max_lines} lines, {args.header_lines} for a module header; FORTRAN_STYLE.md)')
            return 1
        print('check_comment_length: no file past its baseline')
        return 0

    if args.sort == 'length':
        hits.sort(key=lambda h: (-h[3], h[0], h[1]))
    for path, start, end, length, is_header in hits:
        print(f'{path}:{start}-{end}: {length} lines' + (' [header]' if is_header else ''))

    if args.per_file and hits:
        print()
        for path, count in Counter(h[0] for h in hits).most_common():
            print(f'{count:5d}  {path}')

    if hits:
        files = len({h[0] for h in hits})
        total = sum(h[3] for h in hits)
        n_head = sum(h[4] for h in hits)
        print(f'check_comment_length: {len(hits)} comment block(s) over the limit ({args.max_lines} lines, '
              f'{args.header_lines} for {n_head} module header(s)) in {files} file(s), '
              f'{total} comment lines in them')
        return 1
    print(f'check_comment_length: no comment block over {args.max_lines} lines '
          f'({args.header_lines} for module headers)')
    return 0


if __name__ == '__main__':
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)  # quiet exit when piped into `head`
    sys.exit(main(sys.argv[1:]))
