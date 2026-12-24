"""k = 0 oscillation frequencies chi^2/mu^2 of the mini m = 1 family against phi_max.

Top: the three lowest k = 0 branches along the whole computed family (Newtonian end ->
M_max -> just past M_min). Each colour is one continuous branch, traced by
continuity rather than by mode character; marker shape gives the number of theta nodes.
Middle: the stable branch, where the fundamental is positive.
Bottom: zooms on the zero crossings of the lowest branch (at M_max) and of the second
branch (at M_min).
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

# ---- modes: cols 3-5 the three branches (fundamental, second, third), each continuous along the
# family; cols 6-7 the theta nodes of cols 4 and 5. Rows past 0.1401 are lower resolution: dropped.
d = np.genfromtxt(os.path.join(D, 'k0_m1_three_modes.dat'))
d = d[d[:, 1] < 0.1401]
A, c3, lower, upper = d[:, 1], d[:, 2], d[:, 3].copy(), d[:, 4].copy()
n_lo, n_up = np.nan_to_num(d[:, 5], nan=-1).astype(int), np.nan_to_num(d[:, 6], nan=-1).astype(int)
# the two overtone branches swap theta-node character between omega = 0.8104 and 0.8051
swap = np.nonzero((n_lo[:-1] == 1) & (n_lo[1:] == 0) & (A[:-1] > 0.02))[0][0]
A_cross = 0.5 * (A[swap] + A[swap + 1])
# a row with a single no-node overtone before the swap belongs to the upper branch
for i in np.nonzero((A < A_cross) & (n_lo == 0) & ~np.isfinite(upper))[0]:
    upper[i], n_up[i], lower[i], n_lo[i] = lower[i], 0, np.nan, -1
branches = [(c3, np.zeros(len(A), int)), (lower, n_lo), (upper, n_up)]

cols = ['#1f5fa8', '#c0392b', '#2e8b57']   # fundamental, overtones
MARK = {0: 'o', 1: '^'}
LAB = [r'$\big(\chi^{(0)}_%d\big)^2$' % n for n in range(3)]   # superscript: k = 0 sector


def draw(ax, sx, sy, xr=None, only=None):
    for k, ((y, nn), c) in enumerate(zip(branches, cols)):
        if only is not None and k != only:
            continue
        ok = np.isfinite(y)
        if xr is not None:
            ok &= (A > xr[0]) & (A < xr[1])
        # connect resolved points; break the line only across wide gaps in phi_max
        idx = np.nonzero(ok)[0]
        for run in np.split(idx, np.nonzero(np.diff(A[idx]) > 0.007)[0] + 1):
            if len(run) > 1:
                ax.plot(A[run] * sx, y[run] * sy, '-', color=c, lw=1.2, zorder=2)
        for n, mk in MARK.items():
            sel = ok & (nn == n)
            ax.plot(A[sel] * sx, y[sel] * sy, mk, color=c, ms=3.5 if xr is None else 5,
                    mec='none', zorder=3)
    ax.axhline(0, color='k', lw=0.8, zorder=1)
    ax.grid(color='gainsboro', alpha=0.7)


fig = plt.figure(figsize=(6.5, 8.9))
gs = fig.add_gridspec(3, 2, height_ratios=[1.7, 0.85, 1.0], hspace=0.33, wspace=0.42)
ax = fig.add_subplot(gs[0, :])
draw(ax, 1e2, 1e2)
for Ax, lab in ((A_Mmax, r'$M_{\max}$'), (A_Mmin, r'$M_{\min}$')):
    ax.axvline(Ax * 1e2, color='k', ls=':', lw=1)
    ax.text(Ax * 1e2 - 0.15, 7.15, lab, ha='right', va='top', fontsize=12, color='0.3')
# where the overtone branches exchange node count
y_swap = np.interp(A_cross, A[np.isfinite(lower) & np.isfinite(upper)],
                   (0.5 * (lower + upper))[np.isfinite(lower) & np.isfinite(upper)])
ax.annotate('Overtones swap\n' + r'$\theta$ node', xy=(A_cross * 1e2, y_swap * 1e2 + 0.12), xytext=(1.75, 3.6),
            fontsize=12, ha='center', va='bottom',
            arrowprops=dict(arrowstyle='-|>', color='k', lw=1.1, shrinkA=2, shrinkB=2))
ax.set_xlabel(r'$|\varphi|_{\max}\ (10^{-2})$')
ax.set_ylabel(r'$\big(\chi^{(0)}\big)^2/\mu^2\ (10^{-2})$')
ax.set_xlim(0, 14)
ax.set_ylim(-1.7, 7.4)
h = [Line2D([], [], color=c, lw=1.2, label=l) for c, l in zip(cols, LAB)]
h += [Line2D([], [], color='0.35', ls='none', marker=MARK[n], ms=5,
             label=(r'no $\theta$ node' if n == 0 else r'one $\theta$ node')) for n in MARK]
blank = Line2D([], [], ls='none', label=' ')
fig.legend(handles=[h[0], h[3], h[1], h[4], h[2], blank], frameon=False, fontsize=12,
           loc='upper center', bbox_to_anchor=(0.5, 0.055), ncol=3, handlelength=1.6,
           columnspacing=2.0)

# stable branch: the fundamental is positive up to M_max (the overtones leave through the top)
sb = fig.add_subplot(gs[1, :])
draw(sb, 1e2, 1e4, (0.0, 0.0465))
sb.axvline(A_Mmax * 1e2, color='k', ls=':', lw=1)
sb.text(A_Mmax * 1e2 + 0.04, 7.6, r'$M_{\max}$', ha='left', va='top', fontsize=12, color='0.3')
sb.set_xlim(0, 4.6)
sb.set_ylim(-2, 8)
sb.set_yticks([-2, 0, 2, 4, 6, 8])
sb.set_xlabel(r'$|\varphi|_{\max}\ (10^{-2})$')
sb.set_ylabel(r'$\big(\chi^{(0)}\big)^2/\mu^2\ (10^{-4})$')

# zoom 1: lowest branch through M_max
z1 = fig.add_subplot(gs[2, 0])
xr = (0.0355, 0.0475)
draw(z1, 1e2, 1e4, xr, only=0)
z1.axvline(A_Mmax * 1e2, color='k', ls=':', lw=1)
z1.text(A_Mmax * 1e2 + 0.05, 3.2, r'$M_{\max}$', fontsize=12, color='0.3')
z1.set_xlim(xr[0] * 1e2, xr[1] * 1e2)
z1.set_ylim(-5, 4.5)
z1.set_xlabel(r'$|\varphi|_{\max}\ (10^{-2})$')
z1.set_ylabel(r'$\big(\chi^{(0)}\big)^2/\mu^2\ (10^{-4})$')

# zoom 2: second branch through M_min
z2 = fig.add_subplot(gs[2, 1])
xr = (0.1341, 0.1378)
draw(z2, 1e2, 1e4, xr, only=1)
z2.axvline(A_Mmin * 1e2, color='k', ls=':', lw=1)
z2.text(A_Mmin * 1e2 + 0.005, 20, r'$M_{\min}$', fontsize=12, color='0.3')
z2.set_xlim(xr[0] * 1e2, xr[1] * 1e2)
z2.set_ylim(-7, 31)
z2.set_xticks([13.45, 13.55, 13.65, 13.75])
z2.set_xlabel(r'$|\varphi|_{\max}\ (10^{-2})$')

out = os.path.join(HERE, 'mini_m1_k0_modes.pdf')
fig.savefig(out, bbox_inches='tight')
fig.savefig('/tmp/mini_m1_k0_modes.png', dpi=120, bbox_inches='tight')
print('wrote', out, 'A_Mmax %.6f A_Mmin %.6f A_cross %.5f' % (A_Mmax, A_Mmin, A_cross))

if __name__ == '__main__':   # branch check: resolved points far from the chord of their neighbours
    for k, (y, nn) in enumerate(branches):
        q = np.nonzero(np.isfinite(y))[0]
        for a, b, c in zip(q[:-2], q[1:-1], q[2:]):
            e = y[b] - np.interp(A[b], [A[a], A[c]], [y[a], y[c]])
            if abs(e) > 0.03 * abs(y[b]) and abs(e) > 1e-4:
                print('kink: branch', k, 'omega %.4f' % d[b, 0], 'chi2 %.5f' % y[b], 'dev %.1e' % e)
        print('branch', k, 'n', len(q), 'phi %.5f-%.5f' % (A[q[0]], A[q[-1]]), 'widest gap %.5f' % np.diff(A[q]).max(),
              'node counts', nn[q[0]], '->', nn[q[-1]], 'switches', int((np.diff(nn[q]) != 0).sum()))
