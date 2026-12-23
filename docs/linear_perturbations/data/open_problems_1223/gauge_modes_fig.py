#!/usr/bin/env python3
"""Growing k=0 modes of the full linearised system (points) against the residual-gauge equation alone (lines).
usage: gauge_modes_fig.py gauge_k0.csv OUT.pdf"""
import sys, csv
from matplotlib import rc
import numpy as np
import matplotlib.pyplot as plt

rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
fs = 14
fsl = 14
params = {'font.size': fs, 'legend.fontsize': 11, 'axes.labelsize': fsl, 'xtick.labelsize': fs, 'ytick.labelsize': fs,
          'font.family': 'sans-serif', 'font.serif': ['Tahoma']}
plt.rcParams.update(params)

rows = list(csv.DictReader(l for l in open(sys.argv[1]) if l[0] != '#'))
fams = [('mini', 3, 'C0', 'o'), ('mini', 4, 'C1', 's'), ('mini', 5, 'C2', '^'), ('quartic', 4, 'C3', 'D'), ('quartic', 5, 'C4', 'v')]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
for p, m, c, mk in fams:
    r = sorted([x for x in rows if x['potential'] == p and x['m'] == str(m)], key=lambda x: float(x['omega']))
    w = np.array([float(x['omega']) for x in r])
    for a, q in zip(ax, ('re', 'im')):
        a.plot(w, [float(x['gauge_' + q]) for x in r], '-', color=c, lw=1.3)
        a.plot(w, [float(x['full_' + q]) for x in r], mk, color=c, ms=7, mfc='none', mew=1.4, label=r'%s $m=%d$' % (p, m))
for a in ax:
    a.set_xlabel(r'$\omega/\mu$')
ax[0].set_ylabel(r'$\mathrm{Re}\,\chi/\mu$')
ax[1].set_ylabel(r'$\mathrm{Im}\,\chi/\mu$')
ax[1].set_ylim(0, None)
ax[1].legend(frameon=False, loc='upper right')
fig.tight_layout()
fig.savefig(sys.argv[2])
