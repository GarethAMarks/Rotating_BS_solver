"""Slow k = 2 mode of the Proca m = 1 family.   usage: plot_1228.py proca_m1_slow_modes.csv out.pdf"""
import csv, sys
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
R = list(csv.DictReader(open(sys.argv[1])))


def get(branch, status):
    q = np.array([[float(r[c]) for c in ('omega', 'chi_re', 'rate')] for r in R if r['branch'] == branch and r['status'] == status])
    return q[np.argsort(q[:, 0])].T if len(q) else np.zeros((3, 0))


A, B, C = get('k2_spinflip', 'adopted'), get('k2_second', 'adopted'), get('k2_spinflip', 'check')
WT, MM = .5775, .54993                       # omega + |Re chi| = mu; maximum mass
red, blue = '#c0392b', '#1f5fa8'
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8), gridspec_kw=dict(wspace=.28))
ax[0].plot(A[0], A[1], color=red, lw=1.8, label=r'$k=2$')
ax[0].plot(B[0], B[1], '-', color=blue, lw=1.4, label=r'$k=2$, second')
ax[0].axhline(0, color='k', lw=.6)
ax[0].legend(frameon=False, loc='lower right')
ax[0].set_xlim(.535, 1)
ax[1].loglog(1 - A[0], A[2], color=red, lw=1.8)
ax[1].loglog(1 - C[0], C[2], 'o', color='k', ms=4.5, mfc='none', label='other grids')
x = np.array([.0069, .06])
ax[1].loglog(x, A[2][-1] * (x / (1 - A[0][-1]))**10.5 * 20, '--', color='0.45', lw=1.2, label=r'$\propto(\mu-\omega)^{10.5}$')
ax[1].legend(frameon=False, loc='lower right')
ax[1].set_xlim(5e-3, .5); ax[1].set_xlabel(r'$1-\omega/\mu$')
ax[2].semilogy(A[0], A[2], 'o-', color=red, lw=1.4, ms=3, label=r'$k=2$')
ax[2].semilogy(C[0], C[2], 'o', color='k', ms=7, mfc='none', label='larger box, finer grid')
g = B[2] > 0
ax[2].semilogy(B[0][g], B[2][g], 's-', color=blue, lw=1.2, ms=3, label=r'$k=2$, second')
ax[2].axvspan(.5, WT, color='0.92', zorder=0)
ax[2].set_xlim(.545, .66); ax[2].set_ylim(1e-7, 1e-2)
ax[2].legend(frameon=False, loc='lower left')
for i in (0, 2):
    ax[i].axvline(MM, color='0.5', lw=1, ls=':')
    ax[i].set_xlabel(r'$\omega/\mu$')
for a in ax:
    a.grid(color='gainsboro', alpha=.7)
ax[0].set_ylabel(r'$\mathrm{Re}\,\chi/\mu$')
ax[1].set_ylabel(r'$\mathrm{Im}\,\chi/\mu$'); ax[2].set_ylabel(r'$\mathrm{Im}\,\chi/\mu$')
fig.savefig(sys.argv[2], bbox_inches='tight')
