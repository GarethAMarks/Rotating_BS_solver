"""All traced modes of the Dirac m = 3/2-11/2 families, coloured by k.   usage: plot_k_dirac.py dirac_dense.csv out.pdf"""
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
C = ['0.45', '#1f5fa8', '#c0392b', '#d98e04', '#2a9d6f', '#b5368c', '#7a5cc9', '#17a2b8', '#5a3d1e']
fig, ax = plt.subplots(2, 5, figsize=(17, 7), sharex=True, sharey='row', gridspec_kw=dict(wspace=.06, hspace=.07))
for j, m in enumerate(('3/2', '5/2', '7/2', '9/2', '11/2')):
    for br in sorted({r['branch'] for r in R if r['m'] == m}):
        Q = np.array([[float(r[c]) for c in ('omega', 'chi_re', 'chi_im')] for r in R if r['m'] == m and r['branch'] == br]).T
        if j == 0 and br == 'k0':
            Q = Q[:, Q[2] < 1e-4]; G = np.array([[float(r[c]) for c in ('omega', 'chi_im')] for r in R if r['m'] == m and r['branch'] == br and float(r['chi_im']) > 1e-4]).T
            ax[1, 0].plot(*G, color=C[0], lw=1.5)          # radial instability past M_max
        k = int(br[1]); kw = dict(color=C[k], lw=1.5, ls='--' if br == 'k2b' else '-')
        ax[0, j].plot(Q[0], abs(Q[1]), **kw)
        if k:
            ax[1, j].plot(Q[0], np.clip(Q[2], 0, None), **kw)
    ax[0, j].set_title(r'$m=%s$' % m, fontsize=fs)
    ax[1, j].set_xlabel(r'$\omega/\mu$')
for a in ax.flat:
    a.grid(color='gainsboro', alpha=.7); a.set_ylim(bottom=0); a.set_xlim(.345, 1.005)
ax[0, 0].set_ylabel(r'$|\mathrm{Re}\,\chi|/\mu$'); ax[1, 0].set_ylabel(r'$\mathrm{Im}\,\chi/\mu$')
h = [plt.Line2D([], [], color=C[k], lw=1.8) for k in range(9)] + [plt.Line2D([], [], color=C[2], lw=1.8, ls='--')]
fig.legend(h, [r'$k=%d$' % k for k in range(9)] + [r'$k=2$, second'], ncol=10, loc='upper center', bbox_to_anchor=(.51, .035), frameon=False,
           columnspacing=1.1, handlelength=1.4)
fig.savefig(sys.argv[2], bbox_inches='tight')
