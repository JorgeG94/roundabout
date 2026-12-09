#!/usr/bin/env python3
"""Find test-drive "erased failure" sites in tests/**/*.F90.

test-drive's `check` and `test_failed` declare `error` as `allocatable, intent(out)`, so a
`call check(error, ...)` that follows an earlier one deallocates the earlier failure: only the
last check of an unguarded run can fail the test.  A site is an eraser (`call check` /
`call test_failed`, a helper whose own `error` is intent(out), or an intent(inout) helper whose
first check is unguarded) that follows a setter in the same procedure with no
`if (allocated(error))` guard, `return`, `exit` or `go to` between them.  Tracked through
if/else/select-case branches, `#if` branches, `;`-separated statements and the loop-carried form
(a loop body whose last check is not followed by a guard before the next iteration's first check).

Intents of helper procedures are read from every tests/**/*.F90 (not only the files passed), so a
helper defined in test_cice_util.F90 is known when one changed file is linted.

usage: check_test_check_erasure.py [--list] [--fix] files...
  --list  print every site;  --fix  insert `if (allocated(error)) return` before each eraser
  (a `return` skips cleanup after it: convert to `goto <label>` where the procedure cleans up).
Exit status 1 when any site remains.  Wired as the `test-check-erasure` pre-commit hook.
"""
import glob
import os
import re
import sys

SETTER_RE = re.compile(r'\bcall\s+(\w+)\s*\(\s*error\b', re.I)
PROC_RE = re.compile(r'^(?:(?:pure|impure|elemental|recursive|module)\s+)*(?:[\w()=*, :]*\s)?(subroutine|function)\s+(\w+)\s*\(?', re.I)
LEAVE_RE = re.compile(r'\b(return|exit|cycle|go\s*to|error\s+stop)\b', re.I)


def strip_comment(l):
    q = None
    for k, c in enumerate(l):
        if q:
            if c == q:
                q = None
        elif c in '\'"':
            q = c
        elif c == '!':
            return l[:k]
    return l


def split_semicolons(t):
    parts, cur, q = [], '', None
    for c in t:
        if q:
            cur += c
            if c == q:
                q = None
        elif c in '\'"':
            q = c
            cur += c
        elif c == ';':
            parts.append(cur)
            cur = ''
        else:
            cur += c
    parts.append(cur)
    return [p.strip() for p in parts if p.strip()]


def statements(lines):
    """yield (first_line_idx, text) logical statements, comments stripped, `;` split."""
    i, n = 0, len(lines)
    while i < n:
        raw = lines[i]
        s = raw.strip()
        if s.startswith('#'):
            yield i, s
            i += 1
            continue
        start = i
        txt = strip_comment(raw)
        while txt.rstrip().endswith('&') and i + 1 < n:
            txt = txt.rstrip()[:-1]
            i += 1
            nxt = strip_comment(lines[i]).strip()
            if nxt.startswith('&'):
                nxt = nxt[1:]
            txt += nxt
        for part in split_semicolons(txt):
            yield start, part
        i += 1


def collect_intents(files):
    per, glob_ = {}, {}
    for f in files:
        d = {}
        cur = None
        for _, t in statements(open(f).read().split('\n')):
            tl = t.lower()
            if tl.startswith('end ') or tl.startswith('end\t'):
                continue
            m = PROC_RE.match(tl)
            if m and not tl.startswith('call') and '::' not in tl:
                cur = m.group(2)
            m = re.match(r'type\(error_type\).*intent\((\w+)\)\s*::\s*error\b', tl)
            if m and cur:
                d[cur] = m.group(1)
        per[os.path.abspath(f)] = d
        for k, v in d.items():
            glob_.setdefault(k, v)
    return per, glob_


class Frame:
    def __init__(self, kind, entry):
        self.kind, self.entry, self.acc, self.has_else = kind, entry, False, False


def scan(f, per, glob_):
    lines = open(f).read().split('\n')
    own = per[os.path.abspath(f)]
    sites = {}
    cur = None
    pending = False
    entry_inout = False
    loops = []
    blocks = []
    pps = []

    def reset_proc():
        nonlocal pending, entry_inout
        pending = False
        entry_inout = False
        loops.clear()
        blocks.clear()
        pps.clear()

    for idx, t in statements(lines):
        tl = t.lower()
        tc = tl.replace(' ', '')
        if tl.startswith('#'):
            d = re.match(r'#\s*(\w+)', tl).group(1)
            if d in ('if', 'ifdef', 'ifndef'):
                pps.append(Frame('pp', pending))
            elif d in ('else', 'elif') and pps:
                pps[-1].acc |= pending
                pps[-1].has_else |= d == 'else'
                pending = pps[-1].entry
            elif d == 'endif' and pps:
                fr = pps.pop()
                pending = pending or fr.acc or (not fr.has_else and fr.entry)
            continue
        m = PROC_RE.match(tl)
        if m and not tl.startswith(('end', 'call')) and '::' not in tl and '=' not in tl.split('(')[0]:
            cur = m.group(2)
            reset_proc()
            entry_inout = own.get(cur) == 'inout'
            continue
        if tl.startswith(('end subroutine', 'end function', 'contains')):
            cur = None
            reset_proc()
            continue
        # ---- control flow ----
        guard = 'allocated(error)' in tc
        not_guard = '.not.allocated(error)' in tc
        if re.match(r'(\w+\s*:\s*)?do\b', tl) and not tl.startswith('do concurrent'):
            loops.append(dict(first=None, setter=False, top_guarded=False, flagged_first=False, exited=False))
            continue
        if re.match(r'end\s*do\b', tl):
            if loops:
                fr = loops.pop()
                if fr['first'] is not None and pending and not fr['top_guarded'] and not fr['flagged_first'] \
                        and not fr['exited']:
                    sites.setdefault(fr['first'][0], fr['first'][1])
            continue
        if re.match(r'(exit|go\s*to)\b', tl):
            if loops:
                if re.match(r'exit\s+\w+', tl) or re.match(r'go\s*to', tl):
                    for fr in loops:
                        fr['exited'] = True
                else:
                    loops[-1]['exited'] = True
            pending = False if not blocks and not loops else pending
            continue
        if re.match(r'if\s*\(.*\)\s*then$', tl) and not tl.startswith('else'):
            if guard and not not_guard:
                blocks.append(Frame('gleave', pending))
                pending = False
                for fr in loops:
                    if not fr['setter']:
                        fr['top_guarded'] = True
            elif guard:
                blocks.append(Frame('gnot', pending))
                pending = False
            else:
                blocks.append(Frame('if', pending))
            continue
        if re.match(r'select\s*case\b', tl):
            blocks.append(Frame('sel', pending))
            continue
        if re.match(r'(else\s*if\b|else\b|case\b)', tl) and blocks:
            fr = blocks[-1]
            fr.acc |= pending
            if re.match(r'else\b(?!\s*if)', tl) or re.match(r'case\s*default', tl):
                fr.has_else = True
            pending = fr.entry
            continue
        if re.match(r'end\s*(if|select)\b', tl):
            if blocks:
                fr = blocks.pop()
                if fr.kind == 'gleave':
                    pending = False
                elif fr.kind == 'gnot':
                    pending = pending or fr.entry
                else:
                    pending = pending or fr.acc or (not fr.has_else and fr.entry)
            continue
        # ---- single-line guards ----
        if guard and not not_guard and not re.search(r'\bcall\b', tl) and LEAVE_RE.search(tl):
            pending = False
            entry_inout = False
            for fr in loops:
                if not fr['setter']:
                    fr['top_guarded'] = True
            continue
        if re.fullmatch(r'(return|error\s+stop\b.*|go\s*to\s*\d+)', tl):
            pending = False
            continue
        names = SETTER_RE.findall(t)
        if not names:
            continue
        erases = False
        for nm in names:
            kind = own.get(nm, glob_.get(nm))
            if nm.lower() in ('check', 'test_failed') or kind == 'out':
                erases = True
        if not_guard:  # `if (.not. allocated(error)) call check(...)`
            erases = False
        if erases and (pending or entry_inout):
            sites.setdefault(idx, t)
            for fr in loops:
                if fr['first'] is None:
                    fr['flagged_first'] = True
        elif erases:
            for fr in loops:
                if fr['first'] is None:
                    fr['first'] = (idx, t)
        for fr in loops:
            fr['setter'] = True
        pending = True
        entry_inout = False
    return sorted(sites.items())


def main():
    a = sys.argv[1:]
    fix = '--fix' in a
    lst = '--list' in a
    files = [x for x in a if not x.startswith('--')]
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    universe = sorted(set(glob.glob(os.path.join(root, 'tests', '**', '*.F90'), recursive=True))
                      | {os.path.abspath(x) for x in files})
    per, glob_ = collect_intents(universe)
    total = 0
    for f in files:
        s = scan(f, per, glob_)
        total += len(s)
        if s:
            print(f'{f}: {len(s)}')
            if lst:
                for i, t in s:
                    print(f'   {i+1}: {t[:100]}')
        if fix and s:
            lines = open(f).read().split('\n')
            for i, _ in sorted(s, reverse=True):
                prev = next((lines[k] for k in range(i - 1, -1, -1) if lines[k].strip()), '')
                if re.match(r'\s*if \(allocated\(error\)\) (return|goto \d+)\s*$', prev):
                    continue
                ind = re.match(r'\s*', lines[i]).group(0)
                lines.insert(i, ind + 'if (allocated(error)) return')
            open(f, 'w').write('\n'.join(lines))
    print('TOTAL', total)
    return 1 if total else 0


sys.exit(main())
