"""Non-axisymmetric mode frequencies of the mini families against |varphi|_max.

Top row: k = 2 (bar) modes for m = 1-6; dashed with open markers = second, slower-growing (m = 3) or
only partly traced (m = 2) k = 2 branch. Bottom row: every k computed for m = 5.
The m = 1 curve runs on below the plotted range (Re chi to -1.35); its Im chi scatter past
|varphi|_max ~ .12 is numerical. Left: Re chi/mu; right: growth rate Im chi/mu. One marker per computed star; lines join them.
Convention exp(i(k phi - chi t)), Im chi > 0 grows. k = 0 modes come in pairs +-chi: the negative one
is drawn, and Im chi = 0 for it.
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


k0 = {m: np.genfromtxt(os.path.join(D0, f'k0_mini_m{m}_fundamental.dat')) for m in range(2, 7)}


def amplitude(m, w):
    """|varphi|_max at omega = w, on the leg between omega = 1 and the smallest omega (m = 2-6)."""
    d = k0[m][:np.argmin(k0[m][:, 0]) + 1][::-1]
    assert d[0, 0] <= w <= d[-1, 0]
    return np.interp(w, d[:, 0], d[:, 1])


pts = {}   # (m, k, branch) -> list of (amplitude, Re chi, Im chi)
for r in rows('current_modes_mini_knonzero.csv'):
    m, k, w = int(r['m']), int(r['k']), float(r['omega'])
    if m == 1:
        continue               # the dense m = 1 trace below supersedes these
    branch = 2 if r['branch'] == 'bar2' else 1
    if m == 3 and k == 2:      # the faster-growing branch is 'bar2' there, except the star at omega = .85
        branch = 1 if (branch == 2 or w > 0.84) else 2
    pts.setdefault((m, k, branch), []).append((amplitude(m, w), float(r['chi_re']), float(r['chi_im'])))
for r in rows('m3_bar_branches.csv'):
    pts[3, 2, 1 if r['branch'] == 'strong' else 2].append(
        (amplitude(3, float(r['omega'])), float(r['chi_re']), float(r['chi_im'])))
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
    ms = 2.2 if len(a) > 60 else 5
    for ax, y in zip(axs[row], (a[:, 1], a[:, 2])):
        ax.plot(a[:, 0], y, color=c, lw=1.3, ls='--' if second else '-', marker='o', ms=ms,
                mew=1.1 if second else 0, mfc='white' if second else c)


for m in range(1, 7):
    for b in (1, 2):
        if (m, 2, b) in pts:
            draw(0, pts[m, 2, b], cm[m - 1], second=(b == 2))
draw(1, np.column_stack([k0[5][:, 1], -np.sqrt(k0[5][:, 4]), 0 * k0[5][:, 1]]), ck[0])
for k in range(1, 7):
    draw(1, pts[5, k, 1], ck[k])

axs[0, 0].set_ylabel(r'$\mathrm{Re}\,\chi^{(2)}/\mu$')
axs[0, 1].set_ylabel(r'$\mathrm{Im}\,\chi^{(2)}/\mu$')
axs[1, 0].set_ylabel(r'$\mathrm{Re}\,\chi^{(k)}/\mu$')
axs[1, 1].set_ylabel(r'$\mathrm{Im}\,\chi^{(k)}/\mu$')
axs[0, 0].set_ylim(-0.4, 0.015)
axs[1, 0].set_ylim(-0.35, 0.015)
axs[0, 1].set_ylim(-0.002, 0.06)
axs[1, 1].set_ylim(-0.002, 0.04)
for ax in axs[0]:
    ax.set_xlim(0, 0.14)
for ax in axs[1]:
    ax.set_xlim(0, 0.055)
for ax in axs.flat:
    ax.set_xlabel(r'$|\varphi|_{\max}$')
    ax.axhline(0, color='0.35', lw=0.9, zorder=1)
    ax.grid(color='gainsboro', alpha=0.7)
    ax.set_axisbelow(True)
box = dict(boxstyle='round,pad=0.3', fc='white', ec='0.6', lw=0.8)
axs[0, 0].text(0.96, 0.93, r'$k=2$', transform=axs[0, 0].transAxes, ha='right', va='top', bbox=box)
axs[1, 0].text(0.04, 0.07, r'$m=5$', transform=axs[1, 0].transAxes, ha='left', va='bottom', bbox=box)

fig.subplots_adjust(left=0.085, right=0.985, top=0.985, bottom=0.125, hspace=0.42, wspace=0.24)
h = [Line2D([], [], color=c, marker='o', ms=5, lw=1.5, label=f'$m={i + 1}$') for i, c in enumerate(cm)]
h.append(Line2D([], [], color='0.3', marker='o', mfc='white', ms=5, lw=1.3, ls='--', label='second branch'))
fig.legend(handles=h, loc='upper center', ncol=7, frameon=False, bbox_to_anchor=(0.53, axs[0, 0].get_position().y0 - 0.055),
           columnspacing=1.4, handletextpad=0.5)
h = [Line2D([], [], color=c, marker='o', ms=5, lw=1.5, label=f'$k={i}$') for i, c in enumerate(ck)]
fig.legend(handles=h, loc='lower center', ncol=7, frameon=False, bbox_to_anchor=(0.53, 0.0),
           columnspacing=1.6, handletextpad=0.5)
fig.savefig(os.path.join(HERE, 'mini_k_modes.pdf'))
fig.savefig('/tmp/mini_k_modes.png', dpi=110)
