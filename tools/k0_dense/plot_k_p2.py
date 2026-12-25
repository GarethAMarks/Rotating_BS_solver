"""k = 0, 1, 2 modes along the Proca m=2 family.   usage: plot_k_p2.py proca_m2_dense.csv out.pdf"""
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
get = lambda k, *q: np.array([[float(r[c]) for c in q] for r in R if r['k'] == str(k)]).T
fig, ax = plt.subplots(1, 3, figsize=(14.5, 4.4), gridspec_kw=dict(wspace=.32))
for k, c, m in ((0, '#1f5fa8', 'o'), (1, '#c0392b', 's'), (2, '#d98e04', '^')):
    w, x, y = get(k, 'omega', 'chi_re', 'chi_im')
    kw = dict(ls='-', lw=.7, marker=m, ms=3, mew=0, color=c, label=r'$k=%d$' % k)
    ax[0].plot(w, abs(x), **kw)
    if k:
        ax[1].plot(w, y, **kw)
        ax[2].loglog(1 - w, y, **kw)
ax[0].set_ylabel(r'$|\mathrm{Re}\,\chi|/\mu$')
ax[1].set_ylabel(r'$\mathrm{Im}\,\chi/\mu$')
ax[2].set_ylabel(r'$\mathrm{Im}\,\chi/\mu$')
ax[2].set_xlabel(r'$1-\omega/\mu$')
x = np.array([.005, .1])
ax[2].plot(x, .115 * x, '--', color='0.4', lw=1, label=r'$\propto 1-\omega/\mu$')
for a in ax:
    a.grid(color='gainsboro', alpha=.7)
for a in ax[:2]:
    a.set_xlabel(r'$\omega/\mu$'); a.set_ylim(bottom=0)
ax[0].legend(markerscale=2); ax[2].legend(markerscale=2)
fig.savefig(sys.argv[2], bbox_inches='tight')
