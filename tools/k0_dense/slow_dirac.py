"""Table and figure of the energy search on Dirac stars (sweepP.py output).
usage: slow_dirac.py DIR OUT.csv OUT.pdf     DIR holds sweep_<A|B|C|F>_*.csv: A m=1/2 search, B second grid, C control on m=3/2, F shifts far from the real axis
Classes: gauge (gauge misfit < .03, or chi = 0), grid (matter only, gauge violation > .02: sawtooth modes of the grid),
box (no matter: gravitational or gauge waves in the empty box, strongly damped, energy sign meaningless), unbound (|Re chi| > mu - omega), else physical."""
import csv, glob, os, re, sys
import numpy as np
from matplotlib import rc
import matplotlib.pyplot as plt
rc('text', usetex=True); rc('font', size=14); rc('legend', fontsize=12); rc('text.latex', preamble=r'\usepackage{cmbright}')
rows = []
for f in sorted(glob.glob(sys.argv[1] + '/sweep_[ABCF]_*.csv')):
    run = re.search(r'sweep_(\w)_', f).group(1)
    for r in csv.DictReader(open(f)):
        x, w, gv, mt = (float(r[c]) for c in ('chi_re', 'omega', 'gauge_viol', 'matter'))
        gauge = abs(x) < 1e-5 or r['gauge_misfit'] != 'nan' and float(r['gauge_misfit']) < .03
        r.update(run=run, m='3/2' if run == 'C' else '1/2', cls='gauge' if gauge else 'grid' if mt > .995 and gv > .02 else 'box' if mt < 2e-3 else 'unbound' if abs(x) > 1 - w else 'physical')
        rows.append(r)
rows.sort(key=lambda r: (r['run'], -float(r['omega']), int(r['k']), r['parity'], float(r['chi_re'])))
cols = ['run', 'm', 'cls'] + [c for c in rows[0] if c not in ('run', 'm', 'cls')]
with open(sys.argv[2], 'w') as g:
    w = csv.DictWriter(g, cols, lineterminator='\n'); w.writeheader(); w.writerows(rows)
for run in 'ABCF':
    q = [r for r in rows if r['run'] == run and r['cls'] == 'physical']
    print(run, len(q), 'physical modes,', len({r['omega'] for r in q}), 'stars, E<0:', sum(r['E_sign'] == '-1' for r in q))
    for r in q:
        if r['E_sign'] == '-1':
            print('   k%s%s %s%s i flux %s %s gv %s g %s' % (r['k'], r['parity'], r['chi_re'], r['chi_im'], r['im_flux_r1'], r['im_flux_r2'], r['gauge_viol'], r['gauge_misfit']))
fig, ax = plt.subplots(1, 2, figsize=(12, 5), gridspec_kw={'width_ratios': [1.7, 1]})
C = {'e': 'o', 'o': '^'}
for a, sel, key in ((ax[0], 'A', 'omega'), (ax[1], 'C', None)):
    for r in rows:
        if r['run'] == sel and r['cls'] == 'physical' and int(r['k']) < 5:
            w = float(r['omega']); k = int(r['k'])
            neg = r['E_sign'] == '-1'
            dx = (k - 2.5) * .0032 - (.0008 if r['parity'] == 'e' else -.0008)
            a.plot(w + dx if key else k + (-.12 if r['parity'] == 'e' else .12), float(r['chi_re']) / (1 - w), C[r['parity']], ms=6 if neg else 4,
                   color='#c0392b' if neg else '#1f5fa8', mfc=None if neg else 'none', mew=.9, zorder=3 if neg else 2)
    a.axhline(0, color='k', lw=.8); a.grid(color='gainsboro', alpha=.7); a.set_ylim(-1.03, 1.03)
ax[0].axvline(.7942, color='k', ls=':', lw=1); ax[0].set_xlabel(r'$\omega/\mu$ (four columns per star: $k=1$ to $4$)'); ax[0].set_ylabel(r'$\mathrm{Re}\,\chi/(\mu-\omega)$')
ax[0].set_title(r'$m=\frac{1}{2}$'); w = [float(r['omega']) for r in rows if r['run'] == 'C']
ax[1].set_title(r'$m=\frac{3}{2}$, $\omega=%.3f$' % (w[0] if w else 0)); ax[1].set_xlabel(r'$k$'); ax[1].set_xticks([1, 2, 3])
h = [plt.Line2D([], [], color='#1f5fa8', marker='s', ls='', mfc='none', label='energy $>0$'), plt.Line2D([], [], color='#c0392b', marker='s', ls='', label='energy $<0$'),
     plt.Line2D([], [], color='k', marker='o', ls='', mfc='none', label='even in $z$'), plt.Line2D([], [], color='k', marker='^', ls='', mfc='none', label='odd in $z$')]
fig.tight_layout(rect=(0, .07, 1, 1)); fig.legend(handles=h, ncol=4, loc='lower center', frameon=False)
fig.savefig(sys.argv[3])
