"""List the star-localised (inner fraction > FI) modes with the smallest |chi^2| in zmap_*.npz (overtone zero near M_min).
usage: zscan.py [FI]"""
import sys, glob, re
import numpy as np
sys.path.insert(0, '/home/user/work/m1ot')
from classify_map import lcontent_a, inner_fraction
FI = float(sys.argv[1]) if len(sys.argv) > 1 else 0.3
for fn in sorted(glob.glob('/home/user/work/m1ot/zmap_00*_Ns*.npz')):
    L = lcontent_a(fn, extra=True); F = inner_fraction(fn)
    rows = [((c * c).real, c, g, f[0], fi, rn) for (c, g, f, rn, rp), fi in zip(L, F) if fi > FI and g < 2e-3]
    rows.sort(key=lambda x: abs(x[0]))
    print(re.search(r'zmap_(\d+_Ns\d+)', fn)[1], ' | '.join('chi2 %+.3e (%.5f%+.5fi) gv %.0e f1 %.2f fin %.2f rn %d' % (x[0], x[1].real, x[1].imag, x[2], x[3], x[4], x[5]) for x in rows[:3]))
