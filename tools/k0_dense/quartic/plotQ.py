"""Quartic families (lambda = 100, m = 1-6): all traced modes, coloured by k, up to the minimum frequency.
usage: plotQ.py quartic_dense.csv out.pdf k0_m1_dense.csv (the last one holds the m = 1, k = 0 mode)"""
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
C = ['0.45', '#1f5fa8', '#c0392b', '#d98e04', '#2a9d6f', '#b5368c', '#7a5cc9', '#17a2b8', '#111111']
fig, ax = plt.subplots(3, 6, figsize=(19, 9.2), sharex='col', sharey='row', gridspec_kw=dict(wspace=.07, hspace=.08))
for j, m in enumerate('123456'):
    for br in sorted({r['branch'] for r in R if r['m'] == m}):
        Q = np.array([[float(r[c]) for c in ('star', 'omega', 'chi_re', 'chi_im')] for r in R if r['m'] == m and r['branch'] == br])
        if m in '12':          # up to the minimum frequency
            Q = Q[:np.argmin(Q[:, 1]) + 1]
        _, w, x, y = Q.T
        k = int(br[1]); kw = dict(color=C[k], lw=1.5, ls='--' if br.endswith('b') else '-')
        if k:
            ax[0, j].plot(w, -x, **kw); ax[1, j].plot(w, np.clip(y, 0, None), **kw)
        else:
            ax[2, j].plot(w, 1e4 * (x**2 - y**2), color='0.25', lw=1.5)
    if m == '1' and len(sys.argv) > 3:
        q = np.array([[float(r['omega']), float(r['chi2'])] for r in csv.DictReader(open(sys.argv[3])) if r['potential'] == 'quartic'])
        q = q[:np.argmin(q[:, 0]) + 1]
        ax[2, j].plot(q[:, 0], 1e4 * q[:, 1], color='0.25', lw=1.5)
    ax[0, j].set_title(r'$m=%s$' % m, fontsize=fs)
    ax[2, j].axhline(0, color='0.6', lw=.8); ax[2, j].set_xlabel(r'$\omega/\mu$')
    ax[2, j].set_xlim({1: .68, 2: .56, 3: .46, 4: .41, 5: .38, 6: .36}[j + 1], 1.003)
for a in ax.flat:
    a.grid(color='gainsboro', alpha=.7)
for a in ax[:2].flat:
    a.set_ylim(bottom=0)
ax[0, 0].set_ylim(0, .6); ax[2, 0].set_ylim(-14, 8)
ax[0, 0].set_ylabel(r'$-\mathrm{Re}\,\chi/\mu$'); ax[1, 0].set_ylabel(r'$\mathrm{Im}\,\chi/\mu$'); ax[2, 0].set_ylabel(r'$10^4\,\chi^2/\mu^2$ ($k=0$)')
h = [plt.Line2D([], [], color=C[k], lw=1.8) for k in range(1, 9)] + [plt.Line2D([], [], color='0.3', lw=1.8, ls='--')]
fig.legend(h, [r'$k=%d$' % k for k in range(1, 9)] + ['second branch'], ncol=9, loc='upper center', bbox_to_anchor=(.51, .045), frameon=False)
fig.savefig(sys.argv[2], bbox_inches='tight')
