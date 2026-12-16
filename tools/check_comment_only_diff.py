#!/usr/bin/env python3
"""Prove a change touches only comments: the Fortran code must be unchanged.

    python3 tools/check_comment_only_diff.py                 # working tree vs HEAD
    python3 tools/check_comment_only_diff.py --base beta     # working tree vs beta
    python3 tools/check_comment_only_diff.py --base beta --head HEAD
    python3 tools/check_comment_only_diff.py src/core/ice   # only these paths

For every Fortran file (.F90 .f90 .F .f .inc) that differs between the two
trees, both versions are reduced to their code: full-line comments and blank
lines are dropped, trailing comments are cut (string literals respected) and
trailing whitespace is stripped. Directives (`!$acc`, `!$omp`, `!$`, `!DIR$`,
...) and preprocessor lines are code and are kept. The file passes when the
two reductions are identical.

Exits 1 and prints the first differing code line of each failing file, or any
added, deleted or renamed Fortran file; exits 0 when only comments changed.
Non-Fortran files are listed but not checked.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

EXTS = {'.f90', '.F90', '.f', '.F', '.inc'}
DIRECTIVE_RE = re.compile(r'^!(\$|dir\$|dec\$|gcc\$|nec\$|pgi\$|ibm\*|ocl\b)', re.IGNORECASE)


def git(*args: str) -> str:
    return subprocess.run(['git', *args], check=True, capture_output=True, text=True).stdout


def strip_trailing_comment(line: str) -> str:
    quote = None
    for i, ch in enumerate(line):
        if quote:
            if ch == quote:
                quote = None
        elif ch in '\'"':
            quote = ch
        elif ch == '!':
            return line[:i]
    return line


def code_lines(text: str) -> list[tuple[int, str]]:
    out = []
    for n, line in enumerate(text.splitlines(), 1):
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith('!'):
            if DIRECTIVE_RE.match(stripped):
                out.append((n, line.rstrip()))
            continue
        if stripped.startswith('#'):
            out.append((n, line.rstrip()))
            continue
        code = strip_trailing_comment(line).rstrip()
        if code.strip():
            out.append((n, code))
    return out


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--base', default='HEAD', help='git ref of the original code (default HEAD)')
    ap.add_argument('--head', default=None, help='git ref of the edited code (default: working tree)')
    ap.add_argument('paths', nargs='*', help='limit the check to these files or directories')
    args = ap.parse_args(argv)

    diff_args = ['diff', '--name-status', '--no-renames', args.base] + ([args.head] if args.head else [])
    if args.paths:
        diff_args += ['--', *args.paths]
    changes = [line.split('\t', 1) for line in git(*diff_args).splitlines() if line]

    failures, checked, other = [], 0, []
    for status, path in changes:
        if Path(path).suffix not in EXTS:
            other.append(path)
            continue
        if status != 'M':
            failures.append(f'{path}: status {status} (a comment-only change modifies files, never adds or deletes)')
            continue
        old = git('show', f'{args.base}:{path}')
        new = git('show', f'{args.head}:{path}') if args.head else Path(path).read_text(errors='replace')
        a, b = code_lines(old), code_lines(new)
        checked += 1
        if [c for _, c in a] == [c for _, c in b]:
            continue
        for i, ((na, ca), (nb, cb)) in enumerate(zip(a, b)):
            if ca != cb:
                failures.append(f'{path}: code differs at old line {na} / new line {nb}\n'
                                f'    - {ca.strip()}\n    + {cb.strip()}')
                break
        else:
            failures.append(f'{path}: code differs in length ({len(a)} vs {len(b)} code lines; '
                            f'first extra at index {min(len(a), len(b))})')

    for f in failures:
        print(f)
    if other:
        print(f'not checked (not Fortran): {", ".join(other)}')
    if failures:
        print(f'check_comment_only_diff: {len(failures)} Fortran file(s) change code')
        return 1
    print(f'check_comment_only_diff: {checked} Fortran file(s) changed, comments only')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
