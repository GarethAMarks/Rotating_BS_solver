"""chi^2 of the k=0 fundamental along the m=1 quartic and solitonic families.   usage: plot_k0_m1.py DATADIR out.pdf"""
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
Q, S = (np.loadtxt('%s/k0_%s_m1_fundamental.dat' % (D, p)) for p in ('quartic', 'solitonic'))


def gap(d, x):
    """break the line at the solitonic stars around M_max that are not tabulated"""
    x = np.array(x, float)
    i = [i for i in range(len(d) - 1) if d[i, 4] > 0 > d[i + 1, 4] and d[i, 0] < .2]
    return np.insert(x, [j + 1 for j in i], np.nan)


def draw(A, x, y, d, scale):
    A.plot(gap(d, x), gap(d, scale * y), '-', lw=.7, color='0.6', zorder=1)
    for sel, c, l in ((d[:, 4] > 0, BLUE, 'oscillating'), (d[:, 4] < 0, RED, 'growing')):
        A.plot(x[sel], scale * y[sel], 'o', ms=3, mew=0, color=c, label=l, zorder=2)
    A.grid(color='gainsboro', alpha=.7)


def extrema(d):
    """indices of the mass extrema along the family"""
    M = d[:, 2]
    return [i for i in range(1, len(M) - 1) if abs(d[i + 1, 0] - d[i - 1, 0]) < .02 and not (d[i, 0] < .16 and d[i, 4] * min(d[i - 1, 4], d[i + 1, 4], key=lambda c: c * d[i, 4]) < 0) and (M[i] - M[i - 1]) * (M[i + 1] - M[i]) < 0]


fig, ax = plt.subplots(2, 3, figsize=(14, 7.2), gridspec_kw=dict(hspace=.06, wspace=.32, height_ratios=[1, 1.5]))
cols = [(Q, slice(None), 1e4, r'$10^4$', r'quartic, $\hat\lambda=100$'), (S, slice(None), 1e2, r'$10^2$', r'solitonic, $\sigma_0=0.05$'),
        (S, S[:, 0] < .235, 1e3, r'$10^3$', r'solitonic, compact end')]
for (d, sel, sc, st, title), (a, b) in zip(cols, ax.T):
    e = extrema(d)
    d0, d = d, d[sel]
    draw(a, d[:, 0], d[:, 2], d, 1)
    draw(b, d[:, 0], d[:, 4], d, sc)
    b.axhline(0, color='0.4', lw=.8)
    for i in e:
        if d[:, 0].min() <= d0[i, 0] <= d[:, 0].max():
            a.plot(d0[i, 0], d0[i, 2], 'k+', ms=9, mew=1.2, zorder=3)
            b.axvline(d0[i, 0], color='0.4', lw=.8, ls=':')
    if d is not Q and d[:, 0].min() < .2:
        for A in (a, b):
            A.axvline(.1308, color='0.4', lw=.8, ls=':')     # M_max = 7.637
    a.set_title(title, fontsize=14)
    a.set_ylabel(r'$M\mu$')
    b.set_ylabel(st + r'$\,(\chi^{(0)}_0)^2/\mu^2$')
    b.set_xlabel(r'$\omega/\mu$')
    a.tick_params(labelbottom=False)
    b.set_xlim(a.get_xlim())
ax[0, 0].legend(loc='lower left', markerscale=2, handletextpad=.1)
# the diffuse end of the solitonic family, where the mass has two more extrema
ins = ax[1, 1].inset_axes([.41, .2, .3, .33])
s = S[S[:, 0] > .862]
draw(ins, s[:, 0], s[:, 4], s, 1e3)
ins.axhline(0, color='0.4', lw=.8)
ins.set_title(r'$10^3\,(\chi^{(0)}_0)^2/\mu^2$', fontsize=11)
ins.tick_params(labelsize=10)
fig.savefig(out, bbox_inches='tight')
