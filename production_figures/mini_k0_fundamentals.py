"""Fundamental k = 0 oscillation frequency (chi_0^(0))^2/mu^2 of the mini families m = 1-6
against the maximum scalar amplitude |varphi|_max.

One marker per computed star. Dotted lines mark M_max, which only m = 1 and 2 have; the curves
cross zero there. The m = 1 curve runs on below the plotted range (to -1.34e-2).
Reads data/mini_k0_m1to6/ and the m = 1 background family in data/m1_k0/ (see README.md).
"""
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
D = os.path.join(HERE, 'data', 'mini_k0_m1to6')
D1 = os.path.join(HERE, 'data', 'm1_k0')


def amplitude_at_Mmax(A, M):
    """Vertex of the parabola through the five models around the largest mass."""
    i = np.argmax(M)
    p = np.polyfit(A[i - 2:i + 3], M[i - 2:i + 3], 2)
    return -p[1] / (2 * p[0])


curves, A_Mmax = {}, {}
# m = 1: columns omega, |varphi|_max, then the three lowest chi^2 (the first is the fundamental)
d = np.genfromtxt(os.path.join(D, 'k0_m1_three_modes.dat'))
d = d[np.isfinite(d[:, 2]) & (d[:, 1] < 0.1401)]
curves[1] = d[:, 1], d[:, 2]
bg = np.vstack([np.genfromtxt(os.path.join(D1, f'background_families2d_{s}.dat'))
                for s in ('up', 'down', 'dense')])
bg = bg[np.argsort(bg[:, 2])]
A_Mmax[1] = amplitude_at_Mmax(bg[:, 2], bg[:, 4])
# m = 2-6: columns omega, |varphi|_max, M, J, chi^2
for m in range(2, 7):
    d = np.genfromtxt(os.path.join(D, f'k0_mini_m{m}_fundamental.dat'))
    curves[m] = d[:, 1], d[:, 4]
    if m == 2:
        A_Mmax[2] = amplitude_at_Mmax(d[:, 1], d[:, 2])

for m, (A, y) in curves.items():
    s = np.nonzero((y[:-1] > 0) & (y[1:] <= 0))[0]
    zero = [round(float(A[i] + (A[i + 1] - A[i]) * y[i] / (y[i] - y[i + 1])), 5) for i in s]
    print(f'm={m}: {len(A)} stars, peak {y.max():.3e} at {A[y.argmax()]:.4f}, '
          f'zero {zero}, M_max {A_Mmax.get(m)}')

cols = plt.cm.viridis(np.linspace(0, 0.85, 6))   # same colours per m as the mass-frequency figures
sy = 1e4
fig, ax = plt.subplots(figsize=(6.5, 5.2))
ax.axhline(0, color='0.35', lw=0.9, zorder=1)
for m, (A, y) in curves.items():
    ax.plot(A, sy * y, '-o', color=cols[m - 1], lw=1.0, ms=2.8, mew=0, zorder=10 - m)
for m, x in A_Mmax.items():
    ax.axvline(x, color=cols[m - 1], ls=':', lw=1.5, zorder=1)
    left = m == 1
    ax.text(x + (-0.001 if left else 0.001), -3.5 if left else 6.05, r'$M_{\max}\ (m=%d)$' % m,
            color=cols[m - 1], ha='right' if left else 'left', va='center')
ax.set_xlim(0, 0.1)
ax.set_ylim(-4.7, 6.6)
ax.set_xlabel(r'$|\varphi|_{\max}$')
ax.set_ylabel(r'$\big(\chi^{(0)}_0\big)^2/\mu^2\ \ [10^{-4}]$')
ax.grid(color='gainsboro', alpha=0.7)
ax.set_axisbelow(True)
handles = [Line2D([], [], color=cols[m - 1], marker='o', ms=5, lw=1.5, label=f'$m={m}$') for m in curves]
handles = [handles[i] for i in (0, 3, 1, 4, 2, 5)]   # legend fills by column: read 1 2 3 / 4 5 6
fig.legend(handles=handles, loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(0.54, -0.01),
           columnspacing=2.0, handletextpad=0.5, labelspacing=0.3)
fig.subplots_adjust(left=0.13, right=0.97, top=0.98, bottom=0.235)
fig.savefig(os.path.join(HERE, 'mini_k0_fundamentals.pdf'))
fig.savefig('/tmp/mini_k0_fundamentals.png', dpi=130)
