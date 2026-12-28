"""Mode frequencies of the rotating Proca star families m = 1-6 against the maximum field amplitude.

Top: fundamental k = 0 modes, (chi_0^(0))^2/mu^2 (negative = growing). Only m = 1 has a mass maximum
(dotted line, from the background masses); the mode crosses zero there (inset).
Middle: growth rate of the fastest-growing k = 2 mode of each family. Bottom left: the same rates on
a logarithmic scale at small amplitude. Bottom right: |Re chi| of the same modes (Re chi < 0,
convention exp(i(k phi - chi t))).
m = 3-6 have two growing k = 2 modes: solid = the one with the larger peak rate; dashed (m = 3 only) =
the other one, which is the faster of the two for amplitudes below ~ .38.
m = 1: for omega > .71 the rate is the one from the gravitational-wave flux (the eigenvalue table has
only six decimals). The k = 2 curve stops at omega = .63: below that, resonances make the rate depend
on the outer boundary, so those stars are not drawn (they are in the data file).
Amplitude: maximum of (V^2 + H1^2 + H2^2 + H3^2)^(1/2), the solver's phi_max column.
`python3 proca_k_modes.py full` writes proca_k_modes_full_m1.pdf instead: the m = 1, k = 2 curve then uses the
rates of 2026-12-28 (radiating outer boundary), from omega = .993 to M_max; the peaks for .58 < omega < .63
are resonances and are converged to ~ 5%.
Reads data/proca_modes/ (see README.md).
"""
import csv
import os
import sys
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
D = os.path.join(HERE, 'data', 'proca_modes')
FULL = 'full' in sys.argv[1:]


def rows(name):
    with open(os.path.join(D, name)) as f:
        return list(csv.DictReader(line for line in f if not line.startswith('#')))


def table(rr):
    """columns: amplitude, Re chi, Im chi, omega; sorted by amplitude (monotonic along each family)"""
    a = np.array([[float(r[c]) for c in ('phi_max', 'chi_re', 'chi_im', 'omega')] for r in rr])
    return a[np.argsort(a[:, 0])]


# ---- k = 0: amplitude, chi^2
d1 = np.genfromtxt(os.path.join(D, 'k0_proca_m1_fundamental.dat'))   # omega, amplitude, M, J, chi^2
k0 = {1: d1[:, [1, 4]]}
r2, r36 = rows('proca_m2_dense.csv'), rows('proca_m3to6_dense.csv')
tab = {2: table([r for r in r2 if r['k'] == '0'])}
for m in range(3, 7):
    tab[m] = table([r for r in r36 if r['m'] == str(m) and r['k'] == '0'])
for m, a in tab.items():
    k0[m] = np.column_stack([a[:, 0], a[:, 1]**2])     # real modes; their |Im chi| < 4e-4 is unresolved
i = np.argmax(d1[:, 2])
p = np.polyfit(d1[i - 2:i + 3, 1], d1[i - 2:i + 3, 2], 2)
A_Mmax = -p[1] / (2 * p[0])
j = np.nonzero((k0[1][:-1, 1] > 0) & (k0[1][1:, 1] <= 0))[0][0]
(x0, y0), (x1, y1) = k0[1][j], k0[1][j + 1]
print(f'm=1: M_max at {A_Mmax:.5f}, chi^2 = 0 at {x0 + (x1 - x0) * y0 / (y0 - y1):.5f}')

# ---- k = 2
k2 = {2: table([r for r in r2 if r['k'] == '2'])}
for m in range(3, 7):
    k2[m] = table([r for r in r36 if r['m'] == str(m) and r['branch'] == 'k2a'])
second = table([r for r in r36 if r['m'] == '3' and r['branch'] == 'k2b'])
one, flux = [], {}
order = np.argsort(d1[:, 0])
for r in rows('proca_m1_slow_modes.csv'):
    w = float(r['omega'])
    amp = np.interp(w, d1[order, 0], d1[order, 1])
    if r['branch'] == 'k2_spinflip' and 0.63 < w < 0.71:
        one.append([amp, float(r['chi_re']), float(r['chi_im']), w])
    elif r['source'] == 'energy' and w > 0.71 and r['k'] == '2' and r['parity'] == 'e':
        R = float(r['R'])                       # keep the largest outer boundary at each star
        if w not in flux or R > flux[w][0]:
            flux[w] = R, [amp, float(r['chi_re']), float(r['im_flux_r2']), w]
k2[1] = np.array(sorted(one + [v[1] for v in flux.values()]))
if FULL:
    new = [r for r in rows('proca_m1_slow_modes_1228.csv') if r['branch'] == 'k2_spinflip' and r['status'] == 'adopted']
    k2[1] = np.array(sorted([np.interp(float(r['omega']), d1[order, 0], d1[order, 1]), float(r['chi_re']),
                             float(r['rate']), float(r['omega'])] for r in new))
for m in range(1, 7):
    a = k2[m]
    n = a[:, 2].argmax()
    print(f'm={m}: k0 {len(k0[m])}, k2 {len(a)} stars, omega {a[0, 3]:.3f}-{a[-1, 3]:.3f}, max rate {a[n, 2]:.4f} at omega {a[n, 3]:.3f}')

cols = plt.cm.viridis(np.linspace(0, 0.85, 6))   # same colours per m as in the other figures
kw = dict(lw=1.2, marker='o', ms=2.4, mew=0)
fig = plt.figure(figsize=(6.5, 10.4))
gs = fig.add_gridspec(2, 1, left=0.15, right=0.975, top=0.99, bottom=0.41, hspace=0.07)
top, mid = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
low = fig.add_gridspec(1, 2, left=0.15, right=0.975, top=0.335, bottom=0.135, wspace=0.42)
log, rea = fig.add_subplot(low[0]), fig.add_subplot(low[1])


def k2_curves(ax, col, log=False):
    for m in range(6, 0, -1):
        a = k2[m]
        x, y = a[:, 0], np.abs(a[:, col]) if col == 1 else a[:, col]
        if log:
            y = np.where(y > (0 if FULL else 1e-14), y, np.nan)
        c = cols[m - 1]
        ax.plot(x, y, color=c, **kw)
    y = np.abs(second[:, col])
    if log:
        y = np.where(y > 1e-14, y, np.nan)
    ax.plot(second[:, 0], y, color=cols[2], lw=1.5, ls='--')


for m in range(6, 0, -1):
    top.plot(k0[m][:, 0], 1e3 * k0[m][:, 1], color=cols[m - 1], **kw)
k2_curves(mid, 2)
k2_curves(log, 2, log=True)
k2_curves(rea, 1)
ins = top.inset_axes([0.56, 0.47, 0.41, 0.48])
ins.plot(k0[1][:, 0], 1e3 * k0[1][:, 1], color=cols[0], **kw)
for ax in (top, mid, log, rea, ins):
    if ax is not log:
        ax.axhline(0, color='0.35', lw=0.9, zorder=1)
    ax.axvline(A_Mmax, color=cols[0], ls=':', lw=1.5, zorder=1)
    ax.grid(color='gainsboro', alpha=0.7)
    ax.set_axisbelow(True)
for ax in (top, mid, rea):
    ax.set_xlim(0, 1.12)
top.tick_params(labelbottom=False)
top.set_ylim(-0.7, 3.7)
mid.set_ylim(-0.001, 0.0385)
rea.set_ylim(-0.015, 0.55 if FULL else 0.42)
top.set_ylabel(r'$\big(\chi^{(0)}_0\big)^2/\mu^2\ \ [10^{-3}]$')
for ax in (mid, log):
    ax.set_ylabel(r'$\mathrm{Im}\,\chi^{(2)}/\mu$')
rea.set_ylabel(r'$|\mathrm{Re}\,\chi^{(2)}|/\mu$')
for ax in (mid, log, rea):
    ax.set_xlabel(r'$|A|_{\max}$')
ins.text(A_Mmax + 0.0012, 0.62, r'$M_{\max}\ (m=1)$', color=cols[0], fontsize=12, va='center')
ins.set_xlim(0.205, 0.239)
ins.set_ylim(-0.6, 0.8)
ins.tick_params(labelsize=11)
log.set_yscale('log')
log.set_xlim(0, 0.42)
if FULL:
    log.set_ylim(1e-24, 1)
    log.set_yticks([1e-21, 1e-16, 1e-11, 1e-6, 1e-1])
else:
    log.set_ylim(3e-15, 0.3)
    log.set_yticks([1e-13, 1e-10, 1e-7, 1e-4, 1e-1])
log.minorticks_off()

h = [Line2D([], [], color=c, marker='o', ms=5, lw=1.5, label=f'$m={i + 1}$') for i, c in enumerate(cols)]
h.append(Line2D([], [], color=cols[2], lw=1.5, ls='--', label='second mode'))
h = [h[i] for i in (0, 4, 1, 5, 2, 6, 3)]
fig.legend(handles=h, loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(0.54, 0.0),
           columnspacing=1.2, handletextpad=0.5, labelspacing=0.3)
name = 'proca_k_modes_full_m1' if FULL else 'proca_k_modes'
fig.savefig(os.path.join(HERE, name + '.pdf'))
fig.savefig('/tmp/' + name + '.png', dpi=110)
