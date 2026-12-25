"""Non-axisymmetric mode frequencies of the mini families against |varphi|_max.

Top row: k = 2 (bar) modes for m = 1-6. m = 2 and 3 have two growing branches:
solid = the one unstable along the whole family (m = 2: from omega ~ .98 down), dashed = the one that
is stable in diffuse stars, up to |varphi|_max ~ .007 (m = 2) and .012 (m = 3).
Bottom row: every k computed for m = 5.
The m = 1 and m = 2 curves run on beyond the plotted range.
Left: |Re chi|/mu (Re chi < 0 for every k != 0 mode here, in the convention exp(i(k phi - chi t));
k = 0 modes come in pairs +-chi). Right: growth rate Im chi/mu, > 0 grows, zero for k = 0.
One marker per computed star.
Reads data/mini_ksectors/ and data/mini_k0_m1to6/ (|varphi|_max(omega) and the k = 0 modes); see README.md.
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
D = os.path.join(HERE, 'data', 'mini_ksectors')
D0 = os.path.join(HERE, 'data', 'mini_k0_m1to6')


def rows(name):
    with open(os.path.join(D, name)) as f:
        return list(csv.DictReader(line for line in f if not line.startswith('#')))


k0 = np.genfromtxt(os.path.join(D0, 'k0_mini_m5_fundamental.dat'))   # omega, |varphi|_max, M, J, chi^2

SECOND = {(2, 'bar2'), (3, 'bar1')}   # k = 2 branches with Im chi = 0 in diffuse stars
pts = {}   # (m, k, branch) -> list of (amplitude, Re chi, Im chi)
for r in rows('mini_k_branches.csv'):
    m, k = int(r['m']), int(r['k'])
    branch = 2 if k == 2 and (m, r['branch']) in SECOND else 1
    pts.setdefault((m, k, branch), []).append((float(r['phi_max']), float(r['chi_re']), float(r['chi_im'])))
pts[1, 2, 1] = [(float(r['phi_max']), float(r['re_chi']), float(r['im_chi']))
                for r in rows('k_m1_fundamentals.csv') if r['k'] == '2' and r['flag'] == 'ok']
pts = {key: np.array(sorted(v)) for key, v in pts.items()}
for (m, k, b), a in sorted(pts.items()):
    if k == 2 or m == 5:
        g = np.diff(a[:, 0])
        print(f'm={m} k={k} branch {b}: {len(a):3d} stars, phi {a[0, 0]:.4f}-{a[-1, 0]:.4f}, largest gap {g.max():.4f}'
              f' at {a[g.argmax(), 0]:.4f}, Re {a[:, 1].min():.3f}, max Im {a[:, 2].max():.4f} at {a[a[:, 2].argmax(), 0]:.4f}')

fig, axs = plt.subplots(2, 2, figsize=(11, 9.0))
cm = plt.cm.viridis(np.linspace(0, 0.85, 6))   # one colour per m, as in the other figures
ck = plt.cm.plasma(np.linspace(0, 0.88, 7))    # one colour per k


def draw(row, a, c, second=False):
    for ax, y in zip(axs[row], (np.abs(a[:, 1]), a[:, 2])):
        if second:
            ax.plot(a[:, 0], y, color=c, lw=1.6, ls='--')
        else:
            ax.plot(a[:, 0], y, color=c, lw=1.2, ls='-', marker='o', ms=2.6, mew=0)


for m in range(1, 7):
    for b in (1, 2):
        if (m, 2, b) in pts:
            draw(0, pts[m, 2, b], cm[m - 1], second=(b == 2))
draw(1, np.column_stack([k0[:, 1], np.sqrt(k0[:, 4]), 0 * k0[:, 1]]), ck[0])
for k in range(1, 7):
    draw(1, pts[5, k, 1], ck[k])

axs[0, 0].set_ylabel(r'$|\mathrm{Re}\,\chi^{(2)}|/\mu$')
axs[0, 1].set_ylabel(r'$\mathrm{Im}\,\chi^{(2)}/\mu$')
axs[1, 0].set_ylabel(r'$|\mathrm{Re}\,\chi^{(k)}|/\mu$')
axs[1, 1].set_ylabel(r'$\mathrm{Im}\,\chi^{(k)}/\mu$')
axs[0, 0].set_ylim(-0.015, 0.42)
axs[1, 0].set_ylim(-0.012, 0.35)
axs[0, 1].set_ylim(-0.002, 0.06)
axs[1, 1].set_ylim(-0.002, 0.04)
for ax in axs[0]:
    ax.set_xlim(0, 0.08)
for ax in axs[1]:
    ax.set_xlim(0, 0.055)
for ax in axs.flat:
    ax.set_xlabel(r'$|\varphi|_{\max}$')
    ax.axhline(0, color='0.35', lw=0.9, zorder=1)
    ax.grid(color='gainsboro', alpha=0.7)
    ax.set_axisbelow(True)
box = dict(boxstyle='round,pad=0.3', fc='white', ec='0.6', lw=0.8)
axs[0, 0].text(0.04, 0.93, r'$k=2$', transform=axs[0, 0].transAxes, ha='left', va='top', bbox=box)
axs[1, 0].text(0.04, 0.93, r'$m=5$', transform=axs[1, 0].transAxes, ha='left', va='top', bbox=box)

fig.subplots_adjust(left=0.085, right=0.985, top=0.985, bottom=0.125, hspace=0.42, wspace=0.24)
h = [Line2D([], [], color=c, marker='o', ms=5, lw=1.5, label=f'$m={i + 1}$') for i, c in enumerate(cm)]
h.append(Line2D([], [], color='0.3', lw=1.6, ls='--', label='second branch'))
fig.legend(handles=h, loc='upper center', ncol=7, frameon=False, bbox_to_anchor=(0.53, axs[0, 0].get_position().y0 - 0.055),
           columnspacing=1.4, handletextpad=0.5)
h = [Line2D([], [], color=c, marker='o', ms=5, lw=1.5, label=f'$k={i}$') for i, c in enumerate(ck)]
fig.legend(handles=h, loc='lower center', ncol=7, frameon=False, bbox_to_anchor=(0.53, 0.0),
           columnspacing=1.6, handletextpad=0.5)
fig.savefig(os.path.join(HERE, 'mini_k_modes.pdf'))
fig.savefig('/tmp/mini_k_modes.png', dpi=110)
