#!/usr/bin/env python3
"""Build the oracle's `src/` from an upstream Icepack columnphysics tree.

usage: make_src.py <icepack/columnphysics dir> <dest src dir>

Copies every upstream icepack_*.F90 unchanged except for the `public` lists of two files (routines private
upstream that the oracle drivers must call), then derives the renamed per-driver copies (module name gets a
suffix, `public` list gains the routines the driver calls).  No other edit is made to any body; the upstream
tree is untouched.  Upstream revision: see SOURCE_HASH.txt (Icepack 9a1f3e4).
"""
import os
import re
import shutil
import sys

up, dest = sys.argv[1], sys.argv[2]
os.makedirs(dest, exist_ok=True)
for f in sorted(os.listdir(up)):
    if f.startswith('icepack_') and f.endswith('.F90'):
        shutil.copy(os.path.join(up, f), os.path.join(dest, f))


def edit(path, old, new):
    s = open(path).read()
    assert s.count(old) == 1, (path, old)
    open(path, 'w').write(s.replace(old, new))


# shared objects: routines the shortwave / ITD drivers call but upstream keeps private
edit(dest + '/icepack_shortwave.F90', '      public :: icepack_prep_radiation, &',
     '      public :: compute_albedos, absorbed_solar, &\n                icepack_prep_radiation, &')
edit(dest + '/icepack_therm_itd.F90', '      public :: icepack_step_therm2\n',
     '      public :: icepack_step_therm2, fit_line\n')

# (output file, upstream file, module-name suffix, old public text, new public text)
VARIANTS = [
    ('d33_therm_vertical', 'icepack_therm_vertical', '_d33', 'public :: icepack_step_therm1',
     'public :: icepack_step_therm1, thickness_changes, conservation_check_vthermo'),
    ('d42_therm_itd', 'icepack_therm_itd', '_d42', 'public :: icepack_step_therm2, fit_line',
     'public :: icepack_step_therm2, fit_line, add_new_ice'),
    ('d52_therm_itd', 'icepack_therm_itd', '_d52', 'public :: icepack_step_therm2, fit_line',
     'public :: icepack_step_therm2, fit_line, linear_itd'),
    ('d52_itd', 'icepack_itd', '_d52', 'public :: aggregate_area, &', 'public :: rebin, aggregate_area, &'),
    ('d61_mechred', 'icepack_mechred', '_d61', 'public :: icepack_ice_strength, &',
     'public :: ridge_itd, asum_ridging, icepack_ice_strength, &'),
    ('d62_mechred', 'icepack_mechred', '_d62', 'public :: icepack_ice_strength, &',
     'public :: ridge_ice, icepack_ice_strength, &'),
]
for out, base, suf, old, new in VARIANTS:
    s = open('%s/%s.F90' % (dest, base)).read()
    mod = base
    s, n = re.subn(r'^([ \t]*)(end\s+)?module\s+%s[ \t]*$' % mod, lambda m: '%s%smodule %s%s' % (m.group(1), m.group(2) or '', mod, suf),
                   s, flags=re.M)
    assert n == 2, (out, n)
    assert s.count(old) == 1, (out, old)
    s = s.replace(old, new)
    open('%s/%s.F90' % (dest, out), 'w').write(s)
