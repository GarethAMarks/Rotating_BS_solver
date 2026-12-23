#!/usr/bin/env python3
"""Growth rates of the k != 0 modes along the mini families.  usage: plot_mini_ksectors.py current_modes.csv OUT.pdf"""
import csv
import sys

import matplotlib
matplotlib.use('Agg')
from matplotlib import rc
import matplotlib.pyplot as plt

rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
fs = 14
fsl = 14
params = {'font.size': fs, 'legend.fontsize': fsl, 'axes.labelsize': fsl, 'xtick.labelsize': fs,
          'ytick.labelsize': fs, 'font.family': 'sans-serif', 'font.serif': ['Tahoma']}
plt.rcParams.update(params)

rows = [r for r in csv.DictReader(l for l in open(sys.argv[1]) if l[0] != '#')
        if r['matter'] == 'scalar' and r['potential'] == 'mini' and r['k'] != '0' and r['segment'] == '']
C = ['#2f5fd0', '#d9772b', '#2a9d6f', '#b5368c', '#7a5cc9', '#5b5b5b', '#a8262b']
fig, axs = plt.subplots(2, 3, figsize=(14, 8.2), sharex=True, sharey=True)
for ax, m in zip(axs.flat, '23456'):
    for k in range(1, int(m) + 2):
        for b in ('main', 'bar1', 'bar2'):
            d = sorted((float(r['omega']), float(r['chi_im'])) for r in rows if (r['m'], r['k'], r['branch']) == (m, str(k), b)
                       and float(r['chi_im']) > 5e-4)
            if d:
                ax.plot(*zip(*d), 'o' + ('--' if b == 'bar2' else '-'), color=C[k - 1], ms=3, lw=1.3)
    ax.set_title(r'mini, $m=%s$' % m, fontsize=fs)
    ax.grid(color='gainsboro', alpha=.7)
    ax.set_axisbelow(True)
    ax.set_ylim(0, .05)
axs[1, 2].axis('off')
axs[1, 2].legend([plt.Line2D([], [], color=c, marker='o', ms=4) for c in C], [r'$k=%d$' % k for k in range(1, 8)], loc='center', frameon=False, ncol=2)
for ax in (axs[1, 0], axs[1, 1], axs[0, 2]):
    ax.set_xlabel(r'$\omega/\mu$')
    ax.tick_params(labelbottom=True)
for ax in axs[:, 0]:
    ax.set_ylabel(r'$\mathrm{Im}\,\chi/\mu$')
fig.tight_layout()
fig.savefig(sys.argv[2])
