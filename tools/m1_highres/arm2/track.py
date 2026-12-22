"""Purely imaginary, l=1-dominated (f1>.8), star-localised modes per file, sorted by omega (second spiral arm)."""
import sys, glob, re
import numpy as np
sys.path.insert(0, '/home/user/work/m1ot')
from classify_map import lcontent_a, inner_fraction
rows = []
for fn in glob.glob('/home/user/work/m1far/g_*_R*_b*_Ns200.npz'):
    if not re.search(r'g_(hr|a2_)', fn): continue
    w = float(np.load(fn)['omega']) if 'omega' in np.load(fn).files else np.nan
    L = lcontent_a(fn, extra=True); F = inner_fraction(fn); seen = set(); im = []
    for (c, g, f, rn, rp), fi in zip(L, F):
        if abs(c.real) < 1e-6 and abs(c.imag) > .02 and fi > .5 and g < 1e-3:
            k = round(abs(c.imag), 5)
            if k not in seen: seen.add(k); im.append((abs(c.imag), f[0], rn))
    im.sort(reverse=True)
    rows.append((w, fn.split('/')[-1][2:-10], ' '.join('%.5f(f1 %.2f rn%d)' % x for x in im)))
for r in sorted(rows, reverse=True): print('%.5f %-14s %s' % r)
