"""k0_m1_arm2.csv on 1000x41 backgrounds: the two unstable k=0 modes along the second spiral arm (phi_max >= .1384).

All rows (phi_max >= .1383) come from the maps <grid>_<star>.log (GRIDS below, purely growing l=1 modes
with all matter inside r<12). Each branch is followed by linear extrapolation along the arm. chi^2 = value on the
finest grid that was run, err = half the spread between grids (blank: one grid only). The sixth-order square-collocation grids (tags q1-q4, Nth 12) are not converged past phi_max .141: see the notes.
usage: build_arm2_fine.py LOGDIR BGDIR NEAR.csv OUT.csv
"""
import csv, glob, os, sys
import numpy as np
LOG, BG, NEAR, OUT = sys.argv[1:5]
GRIDS = {'k12': 'ord12_Ns220_R16_b7.9', 'k10': 'ord10_Ns170_R20_b8', 'o10b': 'ord10_Ns200_R12_b7.5'}   # finest first. Nth=14, truncated angular basis, equilibrated equations
rows, seed = [], []
for r in csv.DictReader(open(NEAR)):
    if float(r['phi_max']) > .1383:
        seed.append((float(r['phi_max']), float(r['chi0_2']), float(r['chi1_2'])))
def growing(tag, star):
    f = '%s/%s_%s.log' % (LOG, tag, star); L = []
    if os.path.exists(f):
        for l in open(f):
            w = l.split()
            if w and w[0] == 'chi' and abs(float(w[1])) < 1e-5 and float(w[2][:-1]) > .02 and float(w[4]) < 1e-6 and float(w[8]) > .9 and float(w[14]) > .9:
                g = float(w[2][:-1])
                if all(abs(g - x) > 2e-4 for x in L): L.append(g)
    return L
S = []
for d in glob.glob(BG + '/*u'):
    s = os.path.basename(d)[:-1]
    if not s[-1].isdigit(): continue
    x = [l.split() for l in open(d + '/families2d.dat') if not l.startswith('#')][-1]
    if float(x[2]) > .1383: S.append((float(x[2]), s, float(x[1]), float(x[3])))
seed.sort()     # start: the first star and one point extrapolated back from the first two
last = {c: [(2 * seed[0][0] - seed[1][0], 2 * np.sqrt(-seed[0][i]) - np.sqrt(-seed[1][i])), (seed[0][0] - 1e-5, np.sqrt(-seed[0][i]))] for c, i in ((4, 1), (7, 2))}
for ph, s, om, M in sorted(S):
    out = [('nr' + s).replace('nra', 'nra2_'), om, ph, M]
    for c in (4, 7):
        (a, ga), (b, gb) = last[c][-2:]; p = gb + (gb - ga) * (ph - b) / (b - a); v = {}
        for t in GRIDS:
            m = [g for g in growing(t, s) if abs(g - p) < .006]
            if m: v[t] = min(m, key=lambda g: abs(g - p))
        if c == 4 and ph > .14295 and 'k12' not in v and 'o10b' not in v: v = {}      # k10 alone is 4-12% low there
        if v:
            q = -np.array(list(v.values()))**2; last[c].append((ph, np.sqrt(-q[0])))
            if len(last[c]) == 3: del last[c][1]
            out += [q[0], (q.max() - q.min()) / 2 if len(q) > 1 else np.nan, ' '.join('%s:%.5f' % (GRIDS[t], x) for t, x in v.items())]
        else: out += [np.nan, np.nan, '']
    rows.append(out)
with open(OUT, 'w', newline='') as h:
    w = csv.writer(h); w.writerow('src,omega,phi_max,M,chi2_hi,err_hi,grids_hi,chi2_lo,err_lo,grids_lo'.split(','))
    for r in rows: w.writerow([('' if x != x else '%.10g' % x) if isinstance(x, float) else x for x in r])
    for r in rows: print(r[0], '%.5f %.6f %.5f' % tuple(r[1:4]), '%.5f %.5f' % (np.sqrt(-r[4]), np.sqrt(-r[7])), '%.1e %.1e' % (abs(r[5] / r[4]), abs(r[8] / r[7])))
