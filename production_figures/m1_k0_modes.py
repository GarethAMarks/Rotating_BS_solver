"""k = 0 oscillation frequencies chi^2/mu^2 of the mini m = 1 family against phi_max.

Top: the three lowest k = 0 branches along the whole computed family (Newtonian end ->
M_max -> M_min -> second spiral arm). Each colour is one continuous branch, traced by
continuity rather than by mode character; marker shape gives the number of theta nodes.
Bottom: zooms on the zero crossings of the lowest branch (at M_max) and of the second
branch (at M_min), with the error bars from the late-spiral resolution study.
Reads data/m1_k0/ (see README.md).
"""
import csv
import os
from matplotlib import rc
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
fs = 14
fsl = 14
params = {'font.size': fs,
          'legend.fontsize': fsl,
          'axes.labelsize': fsl,
          'xtick.labelsize': fs,
          'ytick.labelsize': fs,
          'font.family': 'sans-serif',
          'font.serif': ['Tahoma']
          }
plt.rcParams.update(params)

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, 'data', 'm1_k0')

# ---- background family: phi_max at M_max and M_min (parabola through the 5 nearest models)
bg = np.vstack([np.atleast_2d(np.genfromtxt(os.path.join(D, f'background_families2d_{s}.dat')))
                for s in ('up', 'down', 'dense')])
bg = bg[np.argsort(bg[:, 2])]
A_bg, M_bg = bg[:, 2], bg[:, 4]


def extremum(i):
    p = np.polyfit(A_bg[i - 2:i + 3], M_bg[i - 2:i + 3], 2)
    return -p[1] / (2 * p[0])


A_Mmax = extremum(np.argmax(M_bg))
A_Mmin = extremum(np.argmin(np.where((A_bg > 0.13) & (A_bg < 0.14), M_bg, np.inf)))

# ---- modes: col 3 lowest (fundamental), cols 4-5 the next two, col 6 theta nodes of col 4
d = np.genfromtxt(os.path.join(D, 'k0_m1_three_modes.dat'))
A, c3, c4, c5, nt = d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
# the zero-node overtone and the one-node mode exchange order at A_cross (where col 6 flips 1 -> 0);
# before it the overtone is the upper of the two, after it the lower.
both = np.isfinite(c4) & np.isfinite(c5)
A_cross = A[both & (nt == 0)].min()
lower, upper = np.full(len(A), np.nan), np.full(len(A), np.nan)
n_lo, n_up = np.full(len(A), -1), np.full(len(A), -1)
for i in range(len(A)):
    if both[i]:
        lower[i], upper[i] = c4[i], c5[i]
        n_lo[i], n_up[i] = nt[i], 1 - nt[i]
    elif np.isfinite(c4[i]):
        overtone_is_lower = A[i] >= A_cross
        goes_lower = (nt[i] == 0) == overtone_is_lower
        if goes_lower:
            lower[i], n_lo[i] = c4[i], nt[i]
        else:
            upper[i], n_up[i] = c4[i], nt[i]
branches = [(c3, np.zeros(len(A), int)), (lower, n_lo), (upper, n_up)]

cols = [plt.get_cmap('viridis')(x) for x in (0.0, 0.42, 0.78)]
MARK = {0: 'o', 1: '^'}
LAB = [r'$\chi_0^2$ (lowest branch)', r'$\chi_1^2$ (second branch)', r'$\chi_2^2$ (third branch)']


def draw(ax, sx, sy, xr=None, err=None):
    for k, ((y, nn), c) in enumerate(zip(branches, cols)):
        ok = np.isfinite(y)
        if xr is not None:
            ok &= (A > xr[0]) & (A < xr[1])
        # connect resolved points; break the line only across wide gaps in phi_max
        idx = np.nonzero(ok)[0]
        for run in np.split(idx, np.nonzero(np.diff(A[idx]) > 0.006)[0] + 1):
            if len(run) > 1:
                ax.plot(A[run] * sx, y[run] * sy, '-', color=c, lw=1.2, zorder=2)
        for n, mk in MARK.items():
            sel = ok & (nn == n)
            ax.plot(A[sel] * sx, y[sel] * sy, mk, color=c, ms=3.5 if xr is None else 5,
                    mec='none', zorder=3)
    if err is not None:
        e_A, e_y, e_s, c = err
        ax.errorbar(e_A * sx, e_y * sy, yerr=e_s * sy, fmt='none', ecolor=c, elinewidth=1,
                    capsize=0, zorder=1)
    ax.axhline(0, color='k', lw=0.8, zorder=1)
    ax.grid(color='gainsboro', alpha=0.7)


fig = plt.figure(figsize=(6.5, 7.2))
gs = fig.add_gridspec(2, 2, height_ratios=[1.7, 1.0], hspace=0.38, wspace=0.42)
ax = fig.add_subplot(gs[0, :])
draw(ax, 1e2, 1e2)
for Ax, lab in ((A_Mmax, r'$M_{\max}$'), (A_Mmin, r'$M_{\min}$')):
    ax.axvline(Ax * 1e2, color='k', ls=':', lw=1)
    ax.text(Ax * 1e2 - 0.15, 4.65, lab, ha='right', va='top', fontsize=12, color='0.3')
ax.set_xlabel(r'$\varphi_{\max}\ (10^{-2})$')
ax.set_ylabel(r'$\chi^2/\mu^2\ (10^{-2})$')
ax.set_xlim(0, 14.6)
ax.set_ylim(-1.7, 4.8)
h = [Line2D([], [], color=c, lw=1.2, label=l) for c, l in zip(cols, LAB)]
h += [Line2D([], [], color='0.35', ls='none', marker=MARK[n], ms=5,
             label=(r'no $\theta$ node' if n == 0 else r'one $\theta$ node')) for n in MARK]
fig.legend(handles=h + [Line2D([], [], ls='none', label=' ')], frameon=False, fontsize=12, loc='upper center', bbox_to_anchor=(0.5, 0.02),
           ncol=2, handlelength=1.6, columnspacing=2.0)

# zoom 1: lowest branch through M_max
z1 = fig.add_subplot(gs[1, 0])
xr = (0.0355, 0.0475)
draw(z1, 1e2, 1e4, xr)
z1.axvline(A_Mmax * 1e2, color='k', ls=':', lw=1)
z1.text(A_Mmax * 1e2 + 0.05, 3.2, r'$M_{\max}$', fontsize=12, color='0.3')
z1.set_xlim(xr[0] * 1e2, xr[1] * 1e2)
z1.set_ylim(-5, 4.5)
z1.set_xlabel(r'$\varphi_{\max}\ (10^{-2})$')
z1.set_ylabel(r'$\chi^2/\mu^2\ (10^{-4})$')

# zoom 2: second branch through M_min, with the resolution-study error bars
rows = list(csv.DictReader(open(os.path.join(D, 'k0_m1_late_spiral.csv'))))
fl = lambda k: np.array([float(r[k]) if r[k] not in ('', None) else np.nan for r in rows])
ls = {k: fl(k) for k in ('phi_max', 'chi1_2', 'chi1_2_err')}
okc = np.isfinite(ls['chi1_2'])
z2 = fig.add_subplot(gs[1, 1])
xr = (0.1343, 0.1377)
sel = okc & (ls['phi_max'] > xr[0]) & (ls['phi_max'] < xr[1])
draw(z2, 1e2, 1e4, xr, err=(ls['phi_max'][sel], ls['chi1_2'][sel], ls['chi1_2_err'][sel], cols[1]))
z2.axvline(A_Mmin * 1e2, color='k', ls=':', lw=1)
z2.text(A_Mmin * 1e2 + 0.005, 20, r'$M_{\min}$', fontsize=12, color='0.3')
z2.set_xlim(xr[0] * 1e2, xr[1] * 1e2)
z2.set_ylim(-6, 27)
z2.set_xticks([13.45, 13.55, 13.65, 13.75])
z2.set_xlabel(r'$\varphi_{\max}\ (10^{-2})$')

out = os.path.join(HERE, 'm1_k0_modes.pdf')
fig.savefig(out, bbox_inches='tight')
fig.savefig('/tmp/m1_k0_modes.png', dpi=120, bbox_inches='tight')
print('wrote', out, 'A_Mmax %.6f A_Mmin %.6f A_cross %.5f' % (A_Mmax, A_Mmin, A_cross))
