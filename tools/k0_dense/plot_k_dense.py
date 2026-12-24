"""Mini k != 0 branches: k=2 for m=2-6 (left) and all growing sectors of m=5 (right).   usage: plot_k_dense.py mini_k_branches.csv out.pdf"""
import csv
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import rc
import matplotlib.pyplot as plt

rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
fs = fsl = 14
plt.rcParams.update({'font.size': fs, 'legend.fontsize': 12, 'axes.labelsize': fsl, 'xtick.labelsize': fs, 'ytick.labelsize': fs,
                     'font.family': 'sans-serif', 'font.serif': ['Tahoma']})
B = {}
for r in csv.DictReader(open(sys.argv[1])):
    B.setdefault((int(r['m']), int(r['k']), r['branch']), []).append([float(r[x]) for x in ('omega', 'chi_re', 'chi_im')])
COL = {1: 'black', 2: '#1f5fa8', 3: '#c0392b', 4: '#2e8b57', 5: '#d9772b', 6: '#7b4fa3'}
fig, ax = plt.subplots(2, 2, figsize=(11, 8), sharex=True, gridspec_kw=dict(hspace=.06, wspace=.22))
for (m, k, b), v in sorted(B.items()):
    v = np.array(v)
    for col, use, c, lab in ((0, k == 2, m, '$m=%d$' % m), (1, m == 5, k, '$k=%d$' % k)):
        if not use:
            continue
        for row, y in ((0, np.abs(v[:, 1])), (1, 1e2 * v[:, 2])):
            ax[row, col].plot(v[:, 0], y, '--' if b == 'bar2' else '-', lw=1.4 if b == 'bar2' else 1, color=COL[c])
            if b != 'bar2':
                ax[row, col].plot(v[:, 0], y, 'o', ms=2.4, mew=0, color=COL[c], label=lab)
ax[0, 0].plot([], [], '--', lw=1, color='0.4', label='second branch')
ax[0, 0].set_title('bar modes, $k=2$', fontsize=fs)
ax[0, 1].set_title('$m=5$', fontsize=fs)
for a in ax.flat:
    a.grid(color='gainsboro', alpha=.7)
    a.set_ylim(bottom=0)
for c in (0, 1):
    ax[0, c].set_ylabel(r'$|\mathrm{Re}\,\chi|/\mu$')
    ax[1, c].set_ylabel(r'$10^2\,\mathrm{Im}\,\chi/\mu$')
    ax[1, c].set_xlabel(r'$\omega/\mu$')
    ax[0, c].legend(markerscale=2.5)
fig.savefig(sys.argv[2], bbox_inches='tight')
