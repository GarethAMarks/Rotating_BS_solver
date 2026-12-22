"""Scan zk25_*.npz (R25 b6 maps): fundamental = largest pure-imaginary star mode near .1i; overtone = star-localised (fin>.5) l=1 modes with |chi|>.003."""
import sys, glob, re
import numpy as np
sys.path.insert(0, '/home/user/work/m1ot')
from classify_map import lcontent_a, inner_fraction
pat = sys.argv[1] if len(sys.argv) > 1 else 'zk25'
for fn in sorted(glob.glob('/home/user/work/m1ot/%s_00*_Ns*.npz' % pat)):
    L = lcontent_a(fn, extra=True); F = inner_fraction(fn)
    seen = set(); fund = []; ot = []
    for (c, g, f, rn, rp), fi in zip(L, F):
        c = complex(abs(c.real), abs(c.imag)) if abs(c.real) > 1e-7 else complex(0, abs(c.imag))
        key = (round(c.real, 7), round(c.imag, 7))
        if key in seen: continue
        seen.add(key)
        if c.imag > .06 and c.real < 1e-6 and g < 1e-3: fund.append((c.imag, g))
        elif abs(c) > .003 and fi > .5 and f[0] > .8 and g < 2e-3: ot.append(((c * c).real, c, g, fi, rn))
    print(re.search(r'_(\d+_Ns\d+)', fn)[1], 'fund', ' '.join('%.7fi(%.0e)' % x for x in sorted(fund, reverse=True)[:2]),
          '| ot', ' '.join('%+.4e[%.4f%+.4fi gv%.0e fin%.2f rn%d]' % (x[0], x[1].real, x[1].imag, x[2], x[3], x[4]) for x in sorted(ot, key=lambda x: abs(x[0]))[:3]))
