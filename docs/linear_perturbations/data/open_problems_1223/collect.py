#!/usr/bin/env python3
"""Collect the branch traces of tools/open_problems_1223/follow.py into one table.
usage: collect.py RAW_DIR OUT.csv      (RAW_DIR holds the csv files written by follow.py)
Rows whose overlap or gauge violation marks a branch switch are kept but flagged 'rejected'."""
import csv, glob, os, re, sys
RAW, OUT = sys.argv[1:3]
H = 'omega,k,chi_re,chi_im,gauge_viol,overlap,flag,Ns,Nth,R,b,order,damp,gsrc,background'.split(',')
# file stem -> matter, potential, m, branch
RULES = [(r'mini(\d)x?_k\d$', 'scalar', 'mini', 'main'), (r'mini(\d)_k2b$', 'scalar', 'mini', 'second'), (r'm(3)fund$', 'scalar', 'mini', 'fundamental'),
         (r'q(\d)_k0$', 'scalar', 'quartic', 'fundamental'), (r's([45])_k2$', 'scalar', 'solitonic', 'bar'), (r'p([2])k0[uv]$', 'proca', '', 'fundamental'),
         (r'p(3)k0Au$|p([456])k0[B]$', 'proca', '', 'x'), (r'd(\d+)(?:up)?_k0$', 'dirac', '', 'fundamental'),
         (r'd(\d+)(?:up)?_?k2$', 'dirac', '', 'bar')]
FIX = {'p3k0Au': ('3', 'fundamental'), 'p3k0B': ('3', 'nodeless'), 'p4k0A': ('4', 'nodeless'), 'p4k0B': ('4', 'fundamental'),
       'p5k0A': ('5', 'fundamental'), 'p5k0B': ('5', 'nodeless'), 'p6k0A': ('6', 'fundamental'), 'p6k0c': ('6', 'nodeless')}
rows = []
for f in sorted(glob.glob(os.path.join(RAW, '*.csv'))):
    s = os.path.basename(f)[:-4]
    if s in FIX:
        mat, pot, (m, br) = 'proca', '', FIX[s]
    else:
        for pat, mat, pot, br in RULES:
            g = re.match(pat, s)
            if g:
                m = g.group(1)
                break
        else:
            continue
    if mat == 'dirac':
        m += '/2'
    for l in open(f):
        p = l.strip().split(',')
        if len(p) < 14 or not p[0][:1].isdigit():
            continue
        r = dict(zip(H, p))
        bad = float(r['gauge_viol']) > (.1 if s != 's5_k2' else .06) or float(r['overlap'] if r['overlap'] != 'nan' else 1) < .72 or (r['k'] == '0' and float(r['gauge_viol']) > (3e-2 if s == 'p6k0A' else 8e-3 if mat == 'proca' else 2e-3)) or (s, r['omega'][:4]) in {('p3k0Au', '0.45'), ('d3k2', '0.53'), ('s4_k2', '0.39'), ('s4_k2', '0.34'), ('s4_k2', '0.40'), ('s4_k2', '0.35')}
        a, b = float(r['chi_re']), float(r['chi_im'])
        if r['k'] == '0' and br == 'fundamental' and abs(a) < 1e-5:
            a, b = 0., abs(b)
        rows.append(dict(matter=mat, potential=pot, m=m, k=r['k'], branch=br, omega='%g' % round(float(r['omega']), 4), chi_re='%.6f' % a, chi_im='%.6f' % b,
                         gauge_viol=r['gauge_viol'], overlap=r['overlap'], Ns=r['Ns'], Nth=r['Nth'], R=r['R'], b=r['b'], order=r['order'],
                         damp=r['damp'], gsrc=r['gsrc'], status='rejected' if bad else 'ok', file=s))
seen = {}
for r in rows:                      # a resumed trace may repeat its first star
    seen[tuple(r[x] for x in ('matter', 'potential', 'm', 'k', 'branch', 'omega', 'Nth', 'status'))] = r
rows = sorted(seen.values(), key=lambda r: (r['matter'], r['potential'], r['m'], r['k'], r['branch'], -float(r['omega'])))
with open(OUT, 'w', newline='') as f:
    f.write('# Modes traced on 23 December 2026 for the open-problem list (tools/open_problems_1223). Convention exp(i(k phi - chi t)); Im chi > 0 grows.\n')
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print(len(rows), 'rows,', sum(r['status'] == 'rejected' for r in rows), 'rejected')
