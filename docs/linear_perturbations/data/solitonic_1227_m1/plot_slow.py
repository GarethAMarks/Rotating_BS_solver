#!/usr/bin/env python3
"""plot_slow.py OUT.pdf : growth rates of sigma_0 = .05 solitonic stars at low omega (adopted.csv next to this file, bar-mode rates at larger omega from ../solitonic_1224_far.csv)"""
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
h = os.path.dirname(os.path.abspath(__file__))
R = list(csv.DictReader(open(h + '/adopted.csv')))
F = os.environ.get('FAR', h + '/../solitonic_1224_far.csv')
far = list(csv.DictReader(open(F)))
C = ['#2f5fd0', '#d9772b', '#2a9d6f', '#b5368c']
fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout='constrained')
s = lambda m, k, n=None: np.array(sorted((float(r['omega']), float(r['chi_im'])) for r in R if r['m'] == m and r['k'] == k and (n is None or n in r['note']))).T
a.semilogy(*s('1', '1'), '-o', color=C[0], label='$k=1$')
a.semilogy(*s('1', '2'), '-s', color=C[1], label='$k=2$')
a.semilogy([.499, .50, .516], [.0031, .0057, .0292], '--s', mfc='none', color=C[1], label='$k=2$, dynamical')
a.axvline(.303, color='k', ls=':', lw=1); a.text(.299, 2e-2, r'$\omega=0.303$', fontsize=12, ha='right')
a.set_ylim(3e-9, .1); a.set_xlim(.14, .53); a.set_title('$m=1$', fontsize=fs); a.legend(frameon=False, loc='lower right', bbox_to_anchor=(1, .02), fontsize=12)
f = lambda m, lo: np.array(sorted((float(r['omega']), float(r['chi_im'])) for r in far if r['m'] == m and lo <= float(r['omega']) <= .41)).T
x = f('2', .17); b.semilogy(*x, '-o', color=C[0], label='$m=2$')
for m, c, lo, mk in (('3', C[1], .22, 's'), ('4', C[2], .27, '^')):
    x = np.hstack([s(m, '2', 'bar'), f(m, lo)]); b.semilogy(*x, '-' + mk, color=c, label='$m=%s$' % m)
    b.semilogy(*s(m, '2', 'second'), '--' + mk, mfc='none', color=c)
o = [r for r in R if r['m'] in '34' and not ('bar' in r['note'] or 'second' in r['note'])]
for r in o: b.semilogy([float(r['omega'])], [float(r['chi_im'])], 's^'[int(r['m']) - 3], mfc='none', color=C[int(r['m']) - 2])
b.set_xlim(.11, .41); b.set_ylim(1e-5, .1); b.set_title('$k=2$', fontsize=fs); b.legend(frameon=False, loc='lower right')
for q in (a, b):
    q.set_xlabel(r'$\omega/\mu$'); q.set_ylabel(r'$\mathrm{Im}\,\chi/\mu$'); q.grid(color='gainsboro', alpha=.7); q.set_axisbelow(True)
fig.savefig(sys.argv[1])
