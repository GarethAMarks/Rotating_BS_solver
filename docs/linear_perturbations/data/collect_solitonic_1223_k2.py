#!/usr/bin/env python3
"""Collect the growing modes of the solitonic k = 2 scans (raw/solitonic_1223_k2/*.log) into solitonic_1223_k2.csv.

usage: collect_solitonic_1223_k2.py LOGDIR OUT.csv

Every growing mode of every scan is listed. 'adopted' = 1 marks the finest undamped angular grid of each star, and there
'branch' is bar (fastest growing with Re chi < -0.036), bar2 (Re chi > -0.036) or positive (Re chi > 0). 'spread' is the relative
change of Im chi of an adopted mode against the closest mode of the next coarser angular grid."""
import csv, glob, os, re, sys
D, OUT = sys.argv[1], sys.argv[2]
rows = []
for f in sorted(glob.glob(os.path.join(D, '[TABDR][1-6]_*.log'))):
    t = open(f).read()
    if '# shift' not in t:
        continue
    h = re.search(r'sm(\d)_w([\d.]+)/\S+ Ns(\d+) Nth(\d+) .*damp(\S+) ', t)
    mis = {(a, b): c for a, b, c in re.findall(r'# misfit (\S+) (\S+)i : (\S+)', t)}
    for a, b, gv, m in re.findall(r'chi (\S+) (\S+)i gv (\S+) res \S+ misfit (\S+) \*', t):
        rows.append(dict(m=h[1], omega=h[2], Ns=h[3], Nth=h[4], damping=h[5], chi_re=a, chi_im=b, gv=gv, gauge_misfit=mis.get((a, b), m),
                         adopted=0, branch='', spread='', log=os.path.basename(f)))
for star in {(r['m'], r['omega']) for r in rows}:
    und = [r for r in rows if (r['m'], r['omega']) == star and float(r['damping']) == 0 and float(r['gv']) < .02]
    grids = sorted({(int(r['Nth']), int(r['Ns'])) for r in und})
    fine = [r for r in und if (int(r['Nth']), int(r['Ns'])) == grids[-1]]
    lower = [g for g in grids if g[0] < grids[-1][0]]
    coarse = [r for r in und if lower and (int(r['Nth']), int(r['Ns'])) == lower[-1]]
    for name, pick in (('bar', lambda x: x < -.036), ('bar2', lambda x: -.036 <= x < 0), ('positive', lambda x: x >= 0)):
        c = [r for r in fine if pick(float(r['chi_re']))]
        if c:
            r = max(c, key=lambda q: float(q['chi_im']))
            r['adopted'], r['branch'] = 1, name
            z = complex(float(r['chi_re']), float(r['chi_im']))
            near = [q for q in coarse if abs(float(q['chi_re']) - z.real) < .015]
            if near:
                q = min(near, key=lambda q: abs(complex(float(q['chi_re']), float(q['chi_im'])) - z))
                r['spread'] = '%.2f' % abs(float(q['chi_im']) / z.imag - 1)
rows.sort(key=lambda r: (r['m'], -float(r['omega']), int(r['Nth']), float(r['chi_re'])))
with open(OUT, 'w', newline='') as f:
    w = csv.DictWriter(f, rows[0].keys())
    w.writeheader()
    w.writerows(rows)
print(len(rows), 'modes')
