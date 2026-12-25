"""chi^2 of the k=0 fundamental along the Proca m=1 and Dirac m=1/2 families.   usage: plot_k0_pd.py DATADIR out.pdf"""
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
D, out = sys.argv[1:3]
BLUE, RED = '#1f5fa8', '#c0392b'
fig, ax = plt.subplots(2, 3, figsize=(14, 7.2), gridspec_kw=dict(hspace=.06, wspace=.32, height_ratios=[1, 1.5]))
P, F = (np.loadtxt('%s/k0_%s_fundamental.dat' % (D, f)) for f in ('proca_m1', 'dirac_m1half'))
i0 = np.argmax(F[:, 2])
cols = [(P, 1e3, r'$10^3$', r'Proca, $m=1$'), (F, 1e2, r'$10^2$', r'Dirac, $m=1/2$'),
        (F[:i0 + 12], 1e3, r'$10^3$', r'Dirac, $m=1/2$, up to $M_{\max}$')]
for (d, sc, st, title), (a, b) in zip(cols, ax.T):
    for A, y in ((a, d[:, 2]), (b, sc * d[:, 4])):
        A.plot(d[:, 0], y, '-', lw=.7, color='0.6', zorder=1)
        for sel, c, l in ((d[:, 4] > 0, BLUE, 'oscillating'), (d[:, 4] < 0, RED, 'growing')):
            A.plot(d[sel, 0], y[sel], 'o', ms=3, mew=0, color=c, label=l, zorder=2)
        A.grid(color='gainsboro', alpha=.7)
        A.axvline(d[np.argmax(d[:, 2]), 0], color='0.4', lw=.8, ls=':')
    b.axhline(0, color='0.4', lw=.8)
    a.set_title(title, fontsize=14)
    a.set_ylabel(r'$M\mu$')
    b.set_ylabel(st + r'$\,(\chi^{(0)}_0)^2/\mu^2$')
    b.set_xlabel(r'$\omega/\mu$')
    a.tick_params(labelbottom=False)
    b.set_xlim(a.get_xlim())
ax[0, 0].legend(loc='lower left', markerscale=2, handletextpad=.1)
fig.savefig(out, bbox_inches='tight')
