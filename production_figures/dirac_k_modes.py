"""Mode frequencies of the rotating Dirac star families m = 1/2-11/2 against the maximum field amplitude.

Top: fundamental k = 0 modes, (chi_0^(0))^2/mu^2 (negative = growing). Only m = 1/2 and 3/2 have a mass
maximum (dotted lines, from the background masses); the modes cross zero there (inset). The m = 1/2
curve runs on beyond the plotted range, down to -.067 at amplitude ~ .33.
Middle: growth rate of the fastest-growing k = 2 mode of each family. Bottom: |Re chi| of the same modes.
m = 1/2 has no curve there: no growing k = 2 mode was found up to M_max.
m = 5/2-11/2 have two growing k = 2 modes: solid = the one with the larger peak rate; dashed (m = 5/2
only) = the other one, which is the faster of the two for amplitudes below ~ .027.
Every star in the table is drawn: the k = 2 curves end where the rate no longer agrees between two mode grids
(m = 3/2 at .121, while k = 0 continues to .132).
Amplitude: maximum of (sum of the squares of the four real spinor functions)^(1/2), the solver's phi_max column. Reads data/dirac_modes/ (see README.md).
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
D = os.path.join(HERE, 'data', 'dirac_modes')
FAM = ['1/2', '3/2', '5/2', '7/2', '9/2', '11/2']

with open(os.path.join(D, 'dirac_dense.csv')) as f:
    ROWS = list(csv.DictReader(f))


def table(m, branch):
    """columns: amplitude, Re chi, Im chi, omega, M; sorted by amplitude (monotonic along each family)"""
    a = np.array([[float(r[c]) for c in ('phi_max', 'chi_re', 'chi_im', 'omega', 'M')]
                  for r in ROWS if r['m'] == m and r['branch'] == branch])
    return a[np.argsort(a[:, 0])]


def amplitude_at_Mmax(A, M):
    """Vertex of the parabola through the five models around the largest mass."""
    i = np.argmax(M)
    p = np.polyfit(A[i - 2:i + 3] - A[i], M[i - 2:i + 3], 2)
    return A[i] - p[1] / (2 * p[0])


# ---- k = 0: amplitude, chi^2
d1 = np.genfromtxt(os.path.join(D, 'k0_dirac_m1half_fundamental.dat'))   # omega, amplitude, M, J, chi^2
k0, A_Mmax = {'1/2': d1[:, [1, 4]]}, {'1/2': amplitude_at_Mmax(d1[:, 1], d1[:, 2])}
for m in FAM[1:]:
    a = table(m, 'k0')
    # each star has either a real mode or, past M_max of m = 3/2, a purely growing one
    k0[m] = np.column_stack([a[:, 0], np.where(a[:, 1] > 0, a[:, 1]**2, -a[:, 2]**2)])
    if m == '3/2':
        A_Mmax[m] = amplitude_at_Mmax(a[:, 0], a[:, 4])
for m, A in A_Mmax.items():
    x, y = k0[m].T
    j = np.nonzero((y[:-1] > 0) & (y[1:] <= 0))[0][0]
    print(f'm={m}: M_max at {A:.5f}, chi^2 = 0 at {x[j] + (x[j + 1] - x[j]) * y[j] / (y[j] - y[j + 1]):.5f}')

# ---- k = 2
k2 = {m: table(m, 'k2' if m == '3/2' else 'k2a') for m in FAM[1:]}
second = table('5/2', 'k2b')
for m, a in k2.items():
    n = a[:, 2].argmax()
    print(f'm={m}: k0 {len(k0[m])}, k2 {len(a)} stars, omega {a[0, 3]:.3f}-{a[-1, 3]:.3f}, max rate {a[n, 2]:.4f} at omega {a[n, 3]:.3f}')

cols = dict(zip(FAM, plt.cm.viridis(np.linspace(0, 0.85, 6))))   # as for m = 1-6 in the other figures
kw = dict(lw=1.2, marker='o', ms=2.4, mew=0)
fig, axs = plt.subplots(3, 1, figsize=(6.5, 10.2), sharex=True, gridspec_kw=dict(height_ratios=[1, 1, 0.6]))
top, mid, rea = axs
ins = top.inset_axes([0.67, 0.50, 0.31, 0.46])
for m in FAM[::-1]:
    for ax in (top, ins):
        ax.plot(k0[m][:, 0], 1e3 * k0[m][:, 1], color=cols[m], **kw)
for m in FAM[:0:-1]:
    mid.plot(k2[m][:, 0], k2[m][:, 2], color=cols[m], **kw)
    rea.plot(k2[m][:, 0], np.abs(k2[m][:, 1]), color=cols[m], **kw)
mid.plot(second[:, 0], second[:, 2], color=cols['5/2'], lw=1.5, ls='--')
rea.plot(second[:, 0], np.abs(second[:, 1]), color=cols['5/2'], lw=1.5, ls='--')
for ax in (top, mid, rea, ins):
    ax.axhline(0, color='0.35', lw=0.9, zorder=1)
    ax.grid(color='gainsboro', alpha=0.7)
    ax.set_axisbelow(True)
    for m, A in A_Mmax.items():
        if m == '3/2' or ax in (top, ins):
            ax.axvline(A, color=cols[m], ls=':', lw=1.5, zorder=1)
top.set_xlim(0, 0.14)
top.set_ylim(-0.95, 1.6)
mid.set_ylim(-0.0015, 0.055)
rea.set_ylim(-0.02, 0.68)
top.set_ylabel(r'$\big(\chi^{(0)}_0\big)^2/\mu^2\ \ [10^{-3}]$')
mid.set_ylabel(r'$\mathrm{Im}\,\chi^{(2)}/\mu$')
rea.set_ylabel(r'$|\mathrm{Re}\,\chi^{(2)}|/\mu$')
rea.set_xlabel(r'$|\psi|_{\max}$')
ins.set_xlim(0.0635, 0.0855)
ins.set_xticks([0.07, 0.08])
ins.set_ylim(-0.16, 0.2)
ins.tick_params(labelsize=11)
mid.text(0.003, 0.0515, 'no growing mode\nfound for $m=1/2$', color=cols['1/2'], fontsize=12, va='top')
ins.text(A_Mmax['1/2'] + 0.0003, 0.165, r'$M_{\max}\ (\frac{1}{2})$', color=cols['1/2'], fontsize=11, va='center')
ins.text(A_Mmax['3/2'] - 0.0006, -0.12, r'$M_{\max}\ (\frac{3}{2})$', color=cols['3/2'], fontsize=11, va='center', ha='right')

h = [Line2D([], [], color=cols[m], marker='o', ms=5, lw=1.5, label=f'$m={m}$') for m in FAM]
h.append(Line2D([], [], color=cols['5/2'], lw=1.5, ls='--', label='second mode'))
h = [h[i] for i in (0, 4, 1, 5, 2, 6, 3)]
fig.legend(handles=h, loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(0.54, -0.004),
           columnspacing=0.9, handletextpad=0.4, labelspacing=0.3)
fig.subplots_adjust(left=0.15, right=0.975, top=0.99, bottom=0.122, hspace=0.07)
fig.savefig(os.path.join(HERE, 'dirac_k_modes.pdf'))
fig.savefig('/tmp/dirac_k_modes.png', dpi=110)
