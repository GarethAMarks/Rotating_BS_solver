#!/usr/bin/env python3
"""Fastest growing k=2 (bar) mode of each solitonic star, sigma_0=0.05, with a distant outer boundary.

usage: collect_solitonic_1224_far.py LOGDIR OUT.csv     (run logs V<m>_<omega>.log: R=150, X...: R=230, h0.05_..., W5_...: R=180)
'change' is the relative change of Im chi against the R=30 value of solitonic_1223_k2.csv (closest mode); gauge modes (Re chi > 0) are left out."""
import csv, glob, os, re, sys
D, OUT = sys.argv[1:3]
H = os.path.dirname(os.path.abspath(__file__))
old = [r for r in csv.DictReader(open(os.path.join(H, 'solitonic_1223_k2.csv'))) if r['adopted'] == '1']
best = {}
for f in sorted(glob.glob(os.path.join(D, '*.log')), key=lambda f: ('hWVX'.index(os.path.basename(f)[0]), f)):
    n = os.path.basename(f)[:-4]
    t = open(f).read()
    h = re.search(r'Ns(\d+) Nth(\d+)', t)
    q = re.match(r'([VX])(\d)_([\d.]+)$', n)
    m, w, R = (q[2], q[3], {'V': 150, 'X': 230}[q[1]]) if q else ('2', n.split('_')[1], 180)
    z = [(float(a), float(b), g) for a, b, g in re.findall(r'chi (\S+) (\S+)i gv (\S+) res', t)]
    z = [x for x in z if x[0] < -.015 and x[1] > 0 and float(x[2]) < 2e-3]
    if m == '1' or not z:
        continue
    x = max(z, key=lambda x: x[1])
    o = [r for r in old if r['m'] == m and abs(float(r['omega']) - float(w)) < 1e-6]
    o = min(o, key=lambda r: abs(float(r['chi_re']) - x[0]), default=None)
    best[m, '%.2f' % float(w)] = dict(m=m, omega='%.2f' % float(w), R=R, Ns=h[1], Nth=h[2], chi_re='%+.6f' % x[0], chi_im='%+.6f' % x[1], gv=x[2],
                                     change='%+.2f' % (float(o['chi_im']) / x[1] - 1) if o else '', log=n + '.log')
rows = sorted(best.values(), key=lambda r: (r['m'], -float(r['omega'])))
with open(OUT, 'w', newline='') as f:
    c = csv.DictWriter(f, rows[0].keys()); c.writeheader(); c.writerows(rows)
