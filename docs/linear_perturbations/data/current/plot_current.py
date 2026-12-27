#!/usr/bin/env python3
"""Summary figures of the adopted frequencies.  usage: plot_current.py current_modes.csv OUTDIR"""
import csv
import os
import sys

import matplotlib
matplotlib.use('Agg')
from matplotlib import rc
import numpy as np
import matplotlib.pyplot as plt

rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
fs = 14
fsl = 14
params = {'font.size': fs, 'legend.fontsize': fsl, 'axes.labelsize': fsl, 'xtick.labelsize': fs,
          'ytick.labelsize': fs, 'font.family': 'sans-serif', 'font.serif': ['Tahoma']}
plt.rcParams.update(params)

rows = list(csv.DictReader(l for l in open(sys.argv[1]) if not l.startswith('#')))
C = ['#2f5fd0', '#d9772b', '#2a9d6f', '#b5368c', '#7a5cc9', '#5b5b5b']
FR = {'1/2': r'\frac{1}{2}', '3/2': r'\frac{3}{2}', '5/2': r'\frac{5}{2}', '7/2': r'\frac{7}{2}', '9/2': r'\frac{9}{2}',
      '11/2': r'\frac{11}{2}'}


def sel(matter, pot, m, k, branch, eq='1'):
    out = [(float(r['omega']), float(r['chi_re']), float(r['chi_im']), r['segment']) for r in rows
           if (r['matter'], r['potential'], r['m'], r['k'], r['branch'], r['eq_sector']) == (matter, pot, m, str(k), branch, eq)]
    # along the family: stable branch from large omega down, then the unstable segment
    if k == 0 and matter == 'scalar' and (pot == 'mini' or m == '1'):      # dense families: file order = family order
        return np.array([o[:3] for o in out])
    turn = matter == 'scalar' and pot == 'solitonic'
    out.sort(key=lambda o: (o[3] == 'u', o[0] if (o[3] == 'u' and turn) else -o[0]))
    return np.array([o[:3] for o in out])


def style(ax, title):
    ax.set_title(title, fontsize=fs)
    ax.grid(color='gainsboro', alpha=.7)
    ax.set_axisbelow(True)


INT = [str(i) for i in range(1, 7)]
HALF = ['1/2', '3/2', '5/2', '7/2', '9/2', '11/2']
DIP = [('dipolar scalar', '0', r'scalar $0$'), ('dipolar scalar', '1', r'scalar $1$'), ('dipolar proca', '0', r'Proca $0$'),
       ('dipolar proca', '1', r'Proca $1$'), ('dipolar dirac', '1/2', r'Dirac $\frac{1}{2}$'),
       ('dipolar dirac', '3/2', r'Dirac $\frac{3}{2}$')]
PAN = [('mini', 'scalar', 'mini', INT), (r'quartic, $\lambda=100$', 'scalar', 'quartic', INT),
       (r'solitonic, $\sigma_0=0.05$', 'scalar', 'solitonic', INT), ('Proca', 'proca', '', INT), ('Dirac', 'dirac', '', HALF)]


def lab(m):
    return r'$m=%s$' % FR.get(m, m)


def legends(fig):
    """One key per colour set below the panels: integer m (scalar, Proca), half-integer m (Dirac), dipolar families."""
    fig.tight_layout(rect=(0, .13, 1, 1))
    for y, head, labels in ((.085, 'scalar, Proca:', [lab(m) for m in INT]), (.045, 'Dirac:', [lab(m) for m in HALF]),
                            (.005, 'dipolar:', [d[2] for d in DIP])):
        h = [plt.Line2D([], [], color=c, marker='o', ms=4, lw=1.4) for c in C]
        fig.text(.16, y + .02, head, ha='right', va='center')
        fig.legend(h, labels, ncol=6, loc='center left', bbox_to_anchor=(.17, y + .02), frameon=False, fontsize=fs,
                   columnspacing=1.6)


# ------------------------------------------------------------------ figure 1: k = 0 fundamentals
fig, axs = plt.subplots(2, 3, figsize=(14, 8.2))
YL = [(-12, 7), (-12, 7), (-80, 730), (-3, 36), (-3.5, 16), (-6, 7)]
for ax, (t, mat, pot, ms), yl in zip(axs.flat, PAN, YL):
    for c, m in zip(C, ms):
        d = sel(mat, pot, m, 0, 'fundamental')
        if len(d):
            ax.plot(d[:, 0], 1e4 * (d[:, 1] ** 2 - d[:, 2] ** 2 * (np.abs(d[:, 1]) < 1e-6)), '-o', color=c, ms=3.5, lw=1.4,
                    label=lab(m))
    style(ax, t)
    ax.set_ylim(*yl)
ax = axs.flat[5]
for c, (mat, m, l) in zip(C, DIP):
    d = sel(mat, '', m, 0, 'fundamental')
    ax.plot(d[:, 0], 1e4 * np.where(np.abs(d[:, 1]) > 0, d[:, 1] ** 2, -d[:, 2] ** 2), '-o', color=c, ms=3.5, lw=1.4, label=l)
style(ax, 'dipolar')
ax.set_ylim(*YL[5])
for i, ax in enumerate(axs.flat):
    ax.axhline(0, color='k', lw=.8)
    ax.set_xlabel(r'$\omega/\mu$')
    if i % 3 == 0:
        ax.set_ylabel(r'$10^4\chi^2/\mu^2$')
legends(fig)
fig.savefig(os.path.join(sys.argv[2], 'current_k0.pdf'))

# ------------------------------------------------------------------ figure 2: growth rates
fig, axs = plt.subplots(2, 3, figsize=(14, 8.2))
for ax, (t, mat, pot, ms) in zip(axs.flat, PAN):
    for c, m in zip(C, ms):
        first = True
        for b in sorted({r['branch'] for r in rows if (r['matter'], r['potential'], r['m'], r['k']) == (mat, pot, m, '2')}):
            if b.startswith(('compact', 'gw_driven')) or b.endswith('_past_min') or b == 'single_unconverged':
                continue
            d = sel(mat, pot, m, 2, b)
            weak = 'tentative' in b or 'unconverged' in b
            if weak:
                ax.plot(d[:, 0], d[:, 2], 'o', color=c, ms=4.5, mfc='none')
            else:
                ax.plot(d[:, 0], d[:, 2], '-o', color=c, ms=3.5, lw=1.4, label=lab(m) if first else None)
                first = False
    style(ax, t + r', $k=2$')
ax = axs.flat[5]
for c, (mat, m, l) in zip(C, DIP):
    d = sel(mat, '', m, 0, 'lobe_exchange', '-1')
    ax.plot(d[:, 0], d[:, 2], '-o', color=c, ms=3.5, lw=1.4, label=l)
style(ax, 'dipolar, lobe exchange ($k=0$)')
for i, ax in enumerate(axs.flat):
    ax.set_ylim(bottom=0)
    ax.set_xlabel(r'$\omega/\mu$')
    if i % 3 == 0:
        ax.set_ylabel(r'$\mathrm{Im}\,\chi/\mu$')
legends(fig)
fig.savefig(os.path.join(sys.argv[2], 'current_growth.pdf'))
