#!/usr/bin/env python3
"""Find Fortran comment blocks longer than a line budget (default 7).

    python3 tools/check_comment_length.py [paths...]          # default: src app tests benchmarks
    python3 tools/check_comment_length.py --max-lines 10 src
    python3 tools/check_comment_length.py --sort length --per-file src/core/ice

A comment block is a run of consecutive full-line comments: `!` comments and
`!!` FORD docstrings alike, so a `!` header that runs straight into a `!!`
docstring is one block. Blank lines, code, preprocessor lines (`#...`) and
directives (`!$acc`, `!$omp`, `!$` conditional code, `!DIR$`, `!GCC$`, ...)
end a block. Trailing comments after code are not counted.

With `--paragraphs`, a bare `!` or `!!` line also ends a block, so each
paragraph of a long docstring is measured on its own.

Prints `file:start-end: N lines` for each block over the budget and exits 1
when there is at least one. Build trees, .git and tmp_local_artifacts are
skipped.
"""
from __future__ import annotations

import argparse
import re
import signal
import sys
from collections import Counter
from pathlib import Path

EXTS = {'.f90', '.F90', '.f', '.F'}
SKIP_DIRS = {'.git', 'tmp_local_artifacts'}
# Compiler directives and OpenMP/OpenACC conditional-compilation sentinels: code, not comments.
DIRECTIVE_RE = re.compile(r'^!(\$|dir\$|dec\$|gcc\$|nec\$|pgi\$|ibm\*|ocl\b)', re.IGNORECASE)
BARE_COMMENT_RE = re.compile(r'^!+\s*$')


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


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('paths', nargs='*', default=['src', 'app', 'tests', 'benchmarks'])
    ap.add_argument('--max-lines', type=int, default=7,
                    help='longest allowed block, in lines (default 7)')
    ap.add_argument('--paragraphs', action='store_true',
                    help='a bare `!` / `!!` line ends a block (measure docstring paragraphs)')
    ap.add_argument('--sort', choices=('file', 'length'), default='file',
                    help='order of the listing (default: file, then line)')
    ap.add_argument('--per-file', action='store_true',
                    help='after the listing, count the long blocks per file, most first')
    args = ap.parse_args(argv)

    hits = []  # (path, start, end, length)
    for f in sources(args.paths):
        lines = f.read_text(errors='replace').splitlines()
        for start, end in comment_blocks(lines, args.paragraphs):
            length = end - start + 1
            if length > args.max_lines:
                hits.append((str(f), start, end, length))

    if args.sort == 'length':
        hits.sort(key=lambda h: (-h[3], h[0], h[1]))
    for path, start, end, length in hits:
        print(f'{path}:{start}-{end}: {length} lines')

    if args.per_file and hits:
        print()
        for path, count in Counter(h[0] for h in hits).most_common():
            print(f'{count:5d}  {path}')

    if hits:
        files = len({h[0] for h in hits})
        total = sum(h[3] for h in hits)
        print(f'check_comment_length: {len(hits)} comment block(s) over {args.max_lines} lines '
              f'in {files} file(s), {total} comment lines in them')
        return 1
    print(f'check_comment_length: no comment block over {args.max_lines} lines')
    return 0


if __name__ == '__main__':
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)  # quiet exit when piped into `head`
    sys.exit(main(sys.argv[1:]))
