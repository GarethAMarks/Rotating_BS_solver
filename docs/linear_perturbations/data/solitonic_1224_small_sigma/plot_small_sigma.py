#!/usr/bin/env python3
"""m=2 solitonic growth rates in the limit sigma_0 -> 0 and with gravity.  usage: plot_small_sigma.py OUT.pdf  (reads the csv files next to it)"""
import csv, os, sys
import matplotlib
matplotlib.use('Agg')
from matplotlib import rc
import numpy as np
import matplotlib.pyplot as plt

rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
fs = 14
fsl = 14
params = {'font.size': fs, 'legend.fontsize': fsl, 'axes.labelsize': fsl, 'xtick.labelsize': fs, 'ytick.labelsize': fs,
          'font.family': 'sans-serif', 'font.serif': ['Tahoma']}
plt.rcParams.update(params)

H = os.path.dirname(os.path.abspath(__file__))
rd = lambda f: list(csv.DictReader(l for l in open(os.path.join(H, f)) if l[0] != '#'))
C = ['#2f5fd0', '#d9772b', '#2a9d6f', '#b5368c', '#7a5cc9', '#5b5b5b']
fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout='constrained')
F = np.array([[float(r[c]) for c in ('omega', 'k', 'chi_im')] for r in rd('flat_limit_growth.csv')])
for i, k in enumerate(sorted(set(F[:, 1]))):
    x = F[(F[:, 1] == k) & (F[:, 2] > 1e-5)]
    x = x[np.argsort(x[:, 0])]
    a.plot(x[:, 0], x[:, 2], '-o', ms=3, color=C[i % 6], label='$k=%d$' % k)
a.axvspan(.13, .2385, color='gainsboro', alpha=.6, lw=0)
a.text(.184, .115, 'no growing\nmode', ha='center', fontsize=12)
a.set_xlim(.13, .95); a.set_ylim(0, None)
a.set_title(r'$\sigma_0\to0$ (no gravity)', fontsize=fs)
a.legend(fontsize=12, frameon=False)
G = rd('k2_with_gravity.csv')
for i, s in enumerate(('0.05', '0.03', '0.02', '0.01')):
    x = np.array(sorted((float(r['omega']), max(float(r['chi_im']), 0)) for r in G if r['sigma0'] == s and (r['branch'] == 'bar' or s != '0.05')))
    b.semilogy(x[:, 0], np.where(x[:, 1] > 0, x[:, 1], np.nan), '-o', ms=5, color=C[i], label=r'$\sigma_0=%s$' % s)
x = F[(F[:, 1] == 2) & (F[:, 0] < .31) & (F[:, 2] > 1e-5)]
x = x[np.argsort(x[:, 0])]
b.semilogy(x[:, 0], x[:, 2], 'k--', lw=1.3, label=r'$\sigma_0\to0$')
b.set_xlim(.145, .31); b.set_ylim(8e-7, 4e-2)
b.set_title(r'$k=2$, with gravity', fontsize=fs)
b.legend(fontsize=12, frameon=False, loc='lower right')
for q in (a, b):
    q.set_xlabel(r'$\omega/\mu$'); q.set_ylabel(r'$\mathrm{Im}\,\chi/\mu$'); q.grid(color='gainsboro', alpha=.7); q.set_axisbelow(True)
fig.savefig(sys.argv[1])
