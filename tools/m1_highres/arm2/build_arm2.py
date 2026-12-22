"""Second spiral arm (past the omega turnaround at .9228 after M_min) of the mini m=1 family: the two growing k=0 modes.

Backgrounds: 400x61 fixed-omega re-solves of the 300x41 down-leg profiles (bgres/f<p>, p = 128..152) and an arclength
continuation at 400x61 started from profiles 139/140 (arm2/profiles/bs2d_<s>, s = 18..30, omega .8913 -> .8806).
Modes: undamped, ord 6, Nth 12, Ns 200, grids R20 b8 and R16 b9 (R25 b7 before omega .916; R16 b9 Ns240 and R12 b10 checks).
In each map the purely imaginary, star-localised (inner fraction > .5), l=1-dominated (f1 > .8), clean (gv < 1e-3)
modes are followed by continuity in phi_max (closest to the linear extrapolation of the previous two picks, within 15%),
separately for the upper (larger growth) and lower branch. value = the finest grid available (R12 b10 > R16 b9 Ns240 > R16 b9 >
R20 b8 > R25 b7), err = |chi^2 difference to the next grid|; past the avoided crossing (phi_max > .1423) the upper branch
is kept only where a grid finer than R20 b8 exists (R20 b8 runs 10% low there). Columns: src, omega, phi_max, M, chi2_hi, chi2_lo (chi^2 = -growth^2; hi = more unstable),
err_hi, err_lo, grids.
usage: build_arm2.py out.csv
"""
import sys, re, glob
import numpy as np
import pandas as pd
sys.path.insert(0, '/home/user/work/m1ot')
from classify_map import lcontent_a, inner_fraction

W = '/home/user/work/m1far'
bg = {}
for l in open('/home/user/work/m1hr/bgres/far.log'):
    p, w, w2, phi, M = l.split()
    bg['hr%05d' % int(p)] = (float(w), float(phi), float(M))
fam = np.loadtxt('/home/user/work/m1hr/arm2/families2d.dat')
for f in glob.glob('/home/user/work/m1hr/arm2/profiles/bs2d_*.dat'):
    s = int(re.search(r'bs2d_(\d+)', f)[1]); w = float(re.search(r'omega=([0-9.]+)', open(f).readline())[1])
    i = np.argmin(abs(fam[:, 1] - w)); bg['a2_%d' % s] = (w, fam[i, 2], fam[i, 4])


def growth(fn):
    L = lcontent_a(fn, extra=True); F = inner_fraction(fn); out = set()
    for (c, g, f, rn, rp), fi in zip(L, F):
        if abs(c.real) < 1e-6 and .02 < abs(c.imag) < .2 and fi > .5 and f[0] > .8 and g < 1e-3: out.add(round(abs(c.imag), 6))
    return sorted(out)


maps = {}
RANK = {'R12_b10_Ns200': 0, 'R16_b9_Ns240': 1, 'R16_b9_Ns200': 2, 'R20_b8_Ns200': 3, 'R25_b7_Ns200': 4}
for fn in glob.glob(W + '/g_*_Ns2[04]0.npz'):
    m = re.search(r'g_(hr\d{5}|a2_\d+)_(R\d+_b\d+_Ns\d+)', fn)
    if not m or m[2] not in RANK: continue
    if m and m[2].startswith('R25_b7') and not (m[1].startswith('hr') and int(m[1][2:]) < 136): continue   # R25 b7 fails from omega ~.913
    if m and m[1] in bg and not (m[1].startswith('hr') and int(m[1][2:]) > 152):   # fixed-omega re-solves past 152 inherit the noisy old family
        maps.setdefault(m[1], {})[m[2]] = growth(fn)
keys = sorted(maps, key=lambda k: bg[k][1])
rows = []; hist = {'hi': [(0.13817, .0918), (0.13841, .0900)], 'lo': [(0.13817, .0283), (0.13841, .0300)]}
for k in keys:
    rec = dict(src=k, omega=bg[k][0], phi_max=bg[k][1], M=bg[k][2]); phi = bg[k][1]; taken = {}
    for br in ('hi', 'lo'):
        (p1, y1), (p2, y2) = hist[br][-2:]
        pred = y2 + (y2 - y1) / (p2 - p1) * (phi - p2) if phi - p2 < 3 * (p2 - p1) else y2
        vals = {}
        for gname, cand in maps[k].items():
            cand = [x for x in cand if x not in taken.get(gname, ())]   # the upper branch's pick is not available to the lower one
            if cand:
                b = min(cand, key=lambda x: abs(x - pred))
                if abs(b - pred) < .15 * pred: vals[gname] = b
        if br == 'hi' and phi > 0.1423 and set(vals) <= {'R20_b8_Ns200'}:
            vals = {}   # past the crossing the upper (overtone-like) branch needs the finer grids: R20 b8 is 10% low by omega .885
        if vals:
            order = sorted(vals, key=RANK.get); v = vals[order[0]]   # finest grid available
            spread = abs(vals[order[0]] - vals[order[1]]) if len(order) > 1 else np.nan
            rec['chi2_' + br] = -v * v; rec['err_' + br] = 2 * v * spread if spread == spread else np.nan
            rec['grids_' + br] = ' '.join('%s:%.5f' % kv for kv in sorted(vals.items()))
            hist[br].append((phi, v))
            for g, x in vals.items(): taken.setdefault(g, set()).add(x)
    rows.append(rec)
df = pd.DataFrame(rows)
df.to_csv(sys.argv[1], index=False, float_format='%.8g')
pd.set_option('display.width', 250)
print(df[['src', 'omega', 'phi_max', 'M', 'chi2_hi', 'chi2_lo', 'grids_hi', 'grids_lo']].to_string())
