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
# The two overtone branches have an avoided crossing near omega = 0.81, where the no-node and
# one-node characters swap between them. Model 28 (omega = 0.8104) is mid-swap: the .dat keeps only
# the lower mode there; the upper one is in k0_m1_overtone_partner.csv. Counting nodes of the density
# perturbation at its peak radius gives 0 for both. The l = 3 share of the field amplitude (overtone/
# map_00028.npz) is 0.49 on the lower branch and 0.42 on the upper, and 0.41 / 0.50 at model 29, so
# the lower branch is still the one-node mode at 28 and the swap falls between 28 and 29.
W_SWAP = 0.8104
i28 = np.argmin(abs(d[:, 0] - W_SWAP))
A_cross = 0.5 * (A[i28] + A[i28 + 1])
if not np.isfinite(c5[i28]):
    with open(os.path.join(D, 'k0_m1_overtone_partner.csv')) as fh:
        c5[i28] = [float(r['chi_re'])**2 for r in csv.DictReader(fh) if r['profile'] == '28'][0]
    nt[i28] = 1
both = np.isfinite(c4) & np.isfinite(c5)
lower, upper = np.full(len(A), np.nan), np.full(len(A), np.nan)
n_lo, n_up = np.full(len(A), -1), np.full(len(A), -1)
for i in range(len(A)):
    if both[i]:
        lower[i], upper[i] = c4[i], c5[i]
        n_lo[i], n_up[i] = nt[i], 1 - nt[i]
    elif np.isfinite(c4[i]):   # a lone mode: place it by its node count and side of the crossing
        if (nt[i] == 0) == (A[i] >= A_cross):
            lower[i], n_lo[i] = c4[i], nt[i]
        else:
            upper[i], n_up[i] = c4[i], nt[i]
branches = [(c3, np.zeros(len(A), int)), (lower, n_lo), (upper, n_up)]

cols = ['#1f5fa8', '#c0392b', '#2e8b57']   # fundamental, overtones
MARK = {0: 'o', 1: '^'}
LAB = [r'$\big(\chi^{(0)}_%d\big)^2$' % n for n in range(3)]   # superscript: k = 0 sector


def draw(ax, sx, sy, xr=None, err=None):
    for k, ((y, nn), c) in enumerate(zip(branches, cols)):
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
    if err is not None:
        e_A, e_y, e_s, c = err
        ax.errorbar(e_A * sx, e_y * sy, yerr=e_s * sy, fmt='none', ecolor=c, elinewidth=1,
                    capsize=0, zorder=1)
    ax.axhline(0, color='k', lw=0.8, zorder=1)
    ax.grid(color='gainsboro', alpha=0.7)


fig = plt.figure(figsize=(6.5, 6.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1.7, 1.0], hspace=0.27, wspace=0.42)
ax = fig.add_subplot(gs[0, :])
draw(ax, 1e2, 1e2)
for Ax, lab in ((A_Mmax, r'$M_{\max}$'), (A_Mmin, r'$M_{\min}$')):
    ax.axvline(Ax * 1e2, color='k', ls=':', lw=1)
    ax.text(Ax * 1e2 - 0.15, 5.9, lab, ha='right', va='top', fontsize=12, color='0.3')
# where the overtone branches exchange node count
y_swap = np.interp(A_cross, A[np.isfinite(lower) & np.isfinite(upper)],
                   (0.5 * (lower + upper))[np.isfinite(lower) & np.isfinite(upper)])
ax.annotate('Overtones swap\n' + r'$\theta$ node', xy=(A_cross * 1e2, y_swap * 1e2 + 0.12), xytext=(1.75, 3.1),
            fontsize=12, ha='center', va='bottom',
            arrowprops=dict(arrowstyle='-|>', color='k', lw=1.1, shrinkA=2, shrinkB=2))
ax.set_xlabel(r'$|\varphi|_{\max}\ (10^{-2})$')
ax.set_ylabel(r'$\big(\chi^{(0)}\big)^2/\mu^2\ (10^{-2})$')
ax.set_xlim(0, 14)
ax.set_ylim(-1.7, 6.1)
h = [Line2D([], [], color=c, lw=1.2, label=l) for c, l in zip(cols, LAB)]
h += [Line2D([], [], color='0.35', ls='none', marker=MARK[n], ms=5,
             label=(r'no $\theta$ node' if n == 0 else r'one $\theta$ node')) for n in MARK]
blank = Line2D([], [], ls='none', label=' ')
fig.legend(handles=[h[0], h[3], h[1], h[4], h[2], blank], frameon=False, fontsize=12,
           loc='upper center', bbox_to_anchor=(0.5, 0.03), ncol=3, handlelength=1.6,
           columnspacing=2.0)

# zoom 1: lowest branch through M_max
z1 = fig.add_subplot(gs[1, 0])
xr = (0.0355, 0.0475)
draw(z1, 1e2, 1e4, xr)
z1.axvline(A_Mmax * 1e2, color='k', ls=':', lw=1)
z1.text(A_Mmax * 1e2 + 0.05, 3.2, r'$M_{\max}$', fontsize=12, color='0.3')
z1.set_xlim(xr[0] * 1e2, xr[1] * 1e2)
z1.set_ylim(-5, 4.5)
z1.set_xlabel(r'$|\varphi|_{\max}\ (10^{-2})$')
z1.set_ylabel(r'$\big(\chi^{(0)}\big)^2/\mu^2\ (10^{-4})$')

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
