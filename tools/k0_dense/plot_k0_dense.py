"""chi^2 of the k=0 fundamental along the mini families m=1..6.   usage: plot_k0_dense.py DATADIR M1_DAT out.pdf"""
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
plt.rcParams.update({'font.size': fs, 'legend.fontsize': fsl, 'axes.labelsize': fsl, 'xtick.labelsize': fs, 'ytick.labelsize': fs,
                     'font.family': 'sans-serif', 'font.serif': ['Tahoma']})
D, M1, out = sys.argv[1:4]
COL = ['black', '#1f5fa8', '#c0392b', '#2e8b57', '#d9772b', '#7b4fa3']
a = np.loadtxt(M1)
F = {1: (a[:, 0], a[:, 1], a[:, 2])}
for m in range(2, 7):
    d = np.loadtxt('%s/k0_mini_m%d_fundamental.dat' % (D, m))
    F[m] = (d[:, 0], d[:, 1], d[:, 4])
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True, gridspec_kw=dict(wspace=0.1))
for m, (w, p, c) in F.items():
    for A, x in zip(ax, (w, p)):
        A.plot(x, 1e4 * c, '-', lw=0.8, color=COL[m - 1], alpha=.6)
        A.plot(x, 1e4 * c, 'o', ms=2.6, mew=0, color=COL[m - 1], label='$m=%d$' % m)
for A in ax:
    A.axhline(0, color='0.4', lw=0.8)
    A.grid(color='gainsboro', alpha=.7)
    A.set_ylim(-5.2, 6.4)
ax[0].set_xlim(0.49, 1.0)
ax[1].set_xlim(0, 0.1)
ax[0].set_xlabel(r'$\omega/\mu$')
ax[1].set_xlabel(r'$|\varphi|_{\max}$')
ax[0].set_ylabel(r'$10^4\,(\chi^{(0)}_0)^2/\mu^2$')
h, l = ax[0].get_legend_handles_labels()
fig.legend(h, l, loc='upper center', ncol=6, markerscale=2.5, frameon=False, bbox_to_anchor=(.5, 1.0), handletextpad=.2, columnspacing=1.2)
fig.savefig(out, bbox_inches='tight')
