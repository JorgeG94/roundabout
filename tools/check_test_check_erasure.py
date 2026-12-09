#!/usr/bin/env python3
"""Find test-drive "erased failure" sites in tests/*.F90.

test-drive's `check` and `test_failed` declare `error` as `allocatable, intent(out)`, so a
`call check(error, ...)` that follows an earlier one deallocates the earlier failure: only the
last check of an unguarded run can fail the test.  A site is an eraser (`call check` /
`call test_failed`, or a helper whose own `error` is intent(out), or an intent(inout) helper
whose first check is unguarded) that follows a setter in the same procedure with no
`if (allocated(error))` guard, `return` or `error stop` between them, plus the loop-carried
form (a loop body whose last check is not followed by a guard before the next iteration's
first check).

usage: check_test_check_erasure.py [--list] [--fix] files...
  --list  print every site;  --fix  insert `if (allocated(error)) return` before each eraser
  (review the result: a `return` skips any cleanup after it; procedures that clean up through
  a `goto` label need the guard to jump there instead).
Exit status 1 when any site remains.  Wired as the `test-check-erasure` pre-commit hook.
"""
import re, sys

SETTER_RE = re.compile(r'\bcall\s+(\w+)\s*\(\s*error\b', re.I)
PROC_RE = re.compile(r'^(?:(?:pure|impure|elemental|recursive|module)\s+)*(?:[\w()=*, :]*\s)?(subroutine|function)\s+(\w+)\s*\(?', re.I)

def statements(lines):
    """yield (first_line_idx, text) logical statements, comments stripped."""
    i = 0
    n = len(lines)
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
        if txt.strip():
            yield start, txt.strip()
        i += 1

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

def collect_intents(files):
    per = {}
    glob = {}
    for f in files:
        lines = open(f).read().split('\n')
        cur = None
        d = {}
        for _, t in statements(lines):
            tl = t.lower()
            if tl.startswith('end ') or tl.startswith('end\t'):
                continue
            m = PROC_RE.match(tl)
            if m and not tl.startswith('call') and '::' not in tl:
                cur = m.group(2)
            m = re.match(r'type\(error_type\).*intent\((\w+)\)\s*::\s*error\b', tl)
            if m and cur:
                d[cur] = m.group(1)
        per[f] = d
        for k, v in d.items():
            glob.setdefault(k, v)
    return per, glob

def scan(f, per, glob):
    lines = open(f).read().split('\n')
    own = per[f]
    sites = []  # (line_idx, text)
    cur = None
    pending = False
    entry_inout = False
    loops = []  # frames: dict(first=None, setter=False, top_guarded=False, flagged_first=False, exited=False)
    for idx, t in statements(lines):
        tl = t.lower()
        if tl.startswith('#'):
            if re.match(r'#\s*(else|elif|endif)', tl):
                pending = False
            continue
        m = PROC_RE.match(tl)
        if m and not tl.startswith(('end', 'call')) and '::' not in tl and '=' not in tl.split('(')[0]:
            cur = m.group(2)
            pending = False
            entry_inout = own.get(cur) == 'inout'
            continue
        if tl.startswith(('end subroutine', 'end function', 'contains')):
            cur = None
            pending = False
            entry_inout = False
            continue
        if re.match(r'(\w+\s*:\s*)?do\b', tl) and not tl.startswith('do concurrent'):
            loops.append(dict(first=None, setter=False, top_guarded=False, flagged_first=False, exited=False))
            continue
        if re.match(r'end\s*do\b', tl):
            if loops:
                fr = loops.pop()
                if fr['first'] is not None and pending and not fr['top_guarded'] and not fr['flagged_first'] and not fr['exited']:
                    sites.append(fr['first'])
            continue
        if re.match(r'exit\b', tl) and loops:
            loops[-1]['exited'] = True
            continue
        if re.match(r'(else|case)\b', tl):
            pending = False
            continue
        guard = 'allocated(error)' in tl.replace(' ', '')
        has_return = re.search(r'\breturn\b|\berror\s+stop\b', tl) is not None
        if guard and '.not.' not in tl.replace(' ', '') and not re.search(r'\bcall\b', tl):
            pending = False
            entry_inout = False
            for fr in loops:
                if not fr['setter']:
                    fr['top_guarded'] = True
            continue
        if guard and re.search(r'allocated\(error\)', tl.replace(' ', '')) and not re.search(r'\bcall\b', tl):
            pending = False  # if (.not. allocated(error)) then
            entry_inout = False
            continue
        if has_return and not re.search(r'\bcall\s+(check|test_failed)\b', tl) and not re.search(r'\bcall\b', tl.split('return')[0]):
            pending = False
            continue
        names = SETTER_RE.findall(t)
        if not names:
            continue
        erases = False
        for nm in names:
            nml = nm.lower()
            kind = own.get(nm, glob.get(nm))
            if nml in ('check', 'test_failed') or kind == 'out':
                erases = True
        if guard:  # `if (.not. allocated(error)) call check(...)`
            erases = False
        if erases and (pending or entry_inout):
            sites.append((idx, t))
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
        if has_return:
            pending = False
    return sites

def main():
    a = sys.argv[1:]
    fix = '--fix' in a
    lst = '--list' in a
    files = [x for x in a if not x.startswith('--')]
    per, glob = collect_intents(files)
    total = 0
    for f in files:
        s = scan(f, per, glob)
        total += len(s)
        if s:
            print(f'{f}: {len(s)}')
            if lst:
                for i, t in s:
                    print(f'   {i+1}: {t[:100]}')
        if fix and s:
            lines = open(f).read().split('\n')
            for i, _ in sorted(s, reverse=True):
                ind = re.match(r'\s*', lines[i]).group(0)
                lines.insert(i, ind + 'if (allocated(error)) return')
            open(f, 'w').write('\n'.join(lines))
    print('TOTAL', total)
    return 1 if total else 0


sys.exit(main())
