#!/usr/bin/env python3
"""Growing modes found by the sector searches of tools/open_problems_1223/scan.py.
usage: collect_scans.py RAW_DIR OUT.csv
Keeps modes with Im chi > 3e-4. status: ok, gauge (misfit < 0.05: residual gauge mode or translation), unclean (gauge violation > 1e-2),
unresolved (more than six growing solutions in one search)."""
import csv, glob, os, re, sys
RAW, OUT = sys.argv[1:3]
FAM = {'quartic': ('scalar', 'quartic'), 'sm': ('scalar', 'solitonic'), 'mini': ('scalar', 'mini'), 'p': ('proca', ''), 'd': ('dirac', '')}
rows, searched = [], []
for f in sorted(glob.glob(os.path.join(RAW, 'scan_*.txt'))):
    if not re.match(r'scan_(qs\d|s[12]|d\d+|p\d)_k\d', os.path.basename(f)):
        continue
    L = open(f).read().split('\n')
    g = re.match(r'# bg/([a-z]+)(\d+)_w([\d.]+)\.dat k(\d) Ns(\d+) Nth(\d+) R(\d+)', L[0])
    if not g:
        continue
    fam, m, w, k, Ns, Nth, R = g.groups()
    mat, pot = FAM[fam]
    m = m + '/2' if mat == 'dirac' else m
    seen, n = [], 0
    for l in L[1:]:
        g = re.search(r'chi (\S+) (\S+)i gv (\S+) matter (\S+) res (\S+) gauge-misfit (\S+)', l)
        if not g:
            continue
        a, b, gv, mt, res, mis = (float(x) for x in g.groups())
        n += 1
        if b < 3e-4 or any(abs(a - x) + abs(b - y) < 1e-5 for x, y in seen):
            continue
        seen.append((a, b))
        st = 'gauge' if mis < .05 else 'unclean' if gv > 1e-2 else 'ok'
        rows.append(dict(matter=mat, potential=pot, m=m, k=k, omega='%g' % float(w), chi_re='%.6f' % a, chi_im='%.6f' % b, gauge_viol='%.1e' % gv,
                         gauge_misfit='%.3f' % mis, matter_share='%.2f' % mt, Ns=Ns, Nth=Nth, R=R, status=st, run=os.path.basename(f)[5:-4]))
    if len(seen) > 6:                       # a cloud of unresolved modes, not a spectrum
        for r in rows[-len(seen):]:
            r['status'] = 'unresolved'
    searched.append((mat, pot, m, k, w, n))
rows.sort(key=lambda r: (r['matter'], r['potential'], int(r['m'].split('/')[0]), int(r['k'])))
with open(OUT, 'w', newline='') as f:
    f.write('# Sector searches at single stars: every mode found with Im chi > 3e-4. Convention exp(i(k phi - chi t)), mu = 1, kappa = 8 pi.\n')
    f.write('# searched (modes resolved): ' + '; '.join('%s%s m%s k%s w%s (%d)' % s for s in searched) + '\n')
    W = csv.DictWriter(f, list(rows[0])); W.writeheader(); W.writerows(rows)
print(len(rows), 'growing modes from', len(searched), 'searches')
