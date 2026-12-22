"""List star-localised purely imaginary / real low modes in g_*.npz (grid probe past M_min)."""
import sys, glob, re
sys.path.insert(0, '/home/user/work/m1ot')
from classify_map import lcontent_a, inner_fraction
for fn in sorted(glob.glob(sys.argv[1] if len(sys.argv) > 1 else '/home/user/work/m1far/g_*.npz')):
    L = lcontent_a(fn, extra=True); F = inner_fraction(fn); seen = set(); out = []
    for (c, g, f, rn, rp), fi in zip(L, F):
        k = (round(abs(c.real), 6), round(abs(c.imag), 6))
        if k in seen or fi < .5 or g > 3e-3 or abs(c) < .005: continue
        seen.add(k); out.append((abs(c.real), abs(c.imag), g, f[0], fi, rn))
    out.sort(key=lambda x: -x[1] + x[0])
    print(fn.split('/')[-1][2:-4], ' '.join('%.5f%+.5fi(gv%.0e f1%.2f rn%d)' % (a, b, g, f1, rn) for a, b, g, f1, fi, rn in out[:6]))
