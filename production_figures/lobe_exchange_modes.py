"""Unstable lobe-exchange modes (k = 0, odd equatorial parity) of dipolar stars vs omega.

Left: m = 0 (Dirac 1/2); right: m = 1 (Dirac 3/2). One colour per matter model, as in
mass_frequency_dipolar.py. Solid: growth rate Im chi; dashed: |Re chi|.
Lines are closed to chi = 0 at omega = 1 (chi is linear in 1 - omega there); dots are computed stars.
Reads only data/dipolar_modes/ (see README.md).
"""
import csv
import os
from matplotlib import rc
from matplotlib.lines import Line2D
import numpy as np
import matplotlib.pyplot as plt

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
SRC = os.path.join(HERE, 'data', 'dipolar_modes', 'dipolar_modes.csv')


def load(family):
    """omega, |Re chi|, Im chi along one family, sorted by omega."""
    pts = {}
    for r in csv.DictReader(open(SRC)):
        if r['family'] == family and r['branch'] == 'lobe_exchange' \
                and not r['note'].startswith('resolution check'):
            pts[float(r['omega'])] = (abs(float(r['chi_re'])), float(r['chi_im']))
    w = np.array(sorted(pts))
    return w, *np.array([pts[x] for x in w]).T


cmap = plt.get_cmap('viridis')
colors = {'BS': cmap(0.0), 'PS': cmap(0.42), 'DS': cmap(0.78)}
names = {'BS': 'Mini BSs', 'PS': 'PSs', 'DS': 'DSs'}
panels = [({'BS': 'm0', 'PS': 'pr0', 'DS': 'di1'}, r'$m=0\ (1/2)$'),
          ({'BS': 'm1', 'PS': 'pr1', 'DS': 'di3'}, r'$m=1\ (3/2)$')]

fig, axs = plt.subplots(1, 2, figsize=(10, 4.3), sharey=True)
for ax, (fams, title) in zip(axs, panels):
    for s, fam in fams.items():
        w, re, im = load(fam)
        for y, ls in ((im, '-'), (re, '--')):
            ax.plot(np.r_[w, 1], np.r_[y, 0], ls, color=colors[s], lw=1.6)  # chi ~ (1 - omega) -> 0
            ax.plot(w, y, 'o', color=colors[s], ms=4)
    ax.set_xlabel(r'$\omega/\mu$')
    ax.grid(color='gainsboro', alpha=0.7)
    ax.set_axisbelow(True)
    ax.set_ylim(0, 0.074)
    ax.text(0.96, 0.93, title, transform=ax.transAxes, ha='right', va='top',
            bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='0.6', lw=0.8))
axs[0].set_xlim(0.75, 1.005)
axs[1].set_xlim(0.69, 1.005)
axs[0].set_ylabel(r'$\chi^{(0)}/\mu$')

h = [Line2D([], [], color=colors[s], marker='o', ms=4, lw=1.6, label=names[s]) for s in colors]
h += [Line2D([], [], color='0.3', lw=1.6, ls='-', label=r'$\mathrm{Im}\,\chi^{(0)}/\mu$'),
      Line2D([], [], color='0.3', lw=1.6, ls='--', label=r'$|\mathrm{Re}\,\chi^{(0)}|/\mu$')]
fig.legend(handles=h, loc='lower center', ncol=5, frameon=False,
           bbox_to_anchor=(0.53, -0.01), columnspacing=1.6, handletextpad=0.5)
fig.tight_layout(rect=(0, 0.075, 1, 1), w_pad=1.0)
fig.savefig(os.path.join(HERE, 'lobe_exchange_modes.pdf'))
fig.savefig('/tmp/lobe_exchange_modes.png', dpi=110)
