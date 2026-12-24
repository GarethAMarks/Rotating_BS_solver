#!/usr/bin/env python3
"""plot_ergo.py OUT.pdf : slow modes of m=2 solitonic stars across the ergoregion onset (slow_modes.csv next to this file)"""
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
rows = [r for r in csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'slow_modes.csv'))) if r['physical'] == '1']
C = ['#2f5fd0', '#d9772b', '#2a9d6f', '#b5368c']
fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout='constrained')
W = sorted({float(r['omega']) for r in rows})
for i, k in enumerate('234'):
    x = [(w, max(float(r['chi_im']) for r in rows if float(r['omega']) == w and r['k'] == k and r['type'] == 'matter' and r['energy_sign'] == '-1'))
         for w in W if any(float(r['omega']) == w and r['k'] == k and r['type'] == 'matter' and r['energy_sign'] == '-1' for r in rows)]
    a.semilogy(*zip(*x), '-o', color=C[i], label='matter, $k=%s$' % k)
    y = [max(float(r['chi_im']) for r in rows if float(r['omega']) == W[0] and r['k'] == k and r['type'] == 'grav' and r['energy_sign'] == '-1')]
    a.semilogy([W[0]], y, '*', ms=13, mfc='none', color=C[i], label='trapped grav., $k=%s$' % k)
a.axvspan(.124, .143, color='gainsboro', alpha=.6, lw=0)
a.text(.1253, 3e-4, 'ergoregion', fontsize=12)
a.set_xlim(.124, .205); a.set_ylim(1e-15, 3e-3)
a.set_xlabel(r'$\omega/\mu$'); a.set_ylabel(r'$\mathrm{Im}\,\chi/\mu$ (fastest slow mode)')
a.legend(fontsize=11, frameon=False, loc='lower right')
for i, w in enumerate((.141504, .133589, .128853)):
    x = np.array([(int(r['k']) + (i - 1) * .16, float(r['chi_re'])) for r in rows if abs(float(r['omega']) - w) < 1e-6 and r['type'] == 'grav'])
    b.plot(x[:, 0], x[:, 1], 'os^'[i], ms=6, color=C[i], label=r'$\omega=%.4f$' % w)
b.axhspan(-.032, 0, color='gainsboro', alpha=.6, lw=0); b.axhline(0, color='k', lw=.8)
b.text(5.05, -.0305, 'negative energy', fontsize=12, ha='left')
b.set_ylim(-.032, .036); b.set_xticks(range(2, 7)); b.set_xlabel('$k$'); b.set_ylabel(r'$\mathrm{Re}\,\chi/\mu$')
b.set_title('trapped gravitational modes', fontsize=fs); b.legend(fontsize=12, frameon=False, ncol=3, loc='upper center', columnspacing=.8, handletextpad=.2)
for q in (a, b):
    q.grid(color='gainsboro', alpha=.7); q.set_axisbelow(True)
fig.savefig(sys.argv[1])
