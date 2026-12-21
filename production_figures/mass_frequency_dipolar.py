"""Mass-frequency curves of dipolar (odd-parity) stars: scalar, Proca, Dirac.

Solid: m = 0 (Dirac: m = 1/2); dashed: m = 1 (Dirac: m = 3/2);
dotted: prolate (single-lobe) m = 0 Proca ground state for comparison.
One colour per matter model. Reads only data/dipolar/ (see README.md).
"""
import os
from matplotlib import rc
import numpy as np
from scipy.interpolate import splprep, splev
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
D = os.path.join(HERE, 'data', 'dipolar')


def load(stem):
    f = os.path.join(D, stem + '_families2d.dat')
    hdr = [l for l in open(f) if l.startswith('# kappa')]
    cols = hdr[-1][1:].split() if hdr else []
    return np.atleast_2d(np.genfromtxt(f)), cols


def family(stem):
    """Arclength-ordered (omega, M): upper leg reversed, then lower leg."""
    parts = []
    if os.path.exists(os.path.join(D, stem + '_merged_families2d.dat')):
        d, _ = load(stem + '_merged')
        parts.append(d)
    else:
        up, _ = load(stem + '_up')
        dn, _ = load(stem + '_dn')
        parts += [up[::-1][:-1], dn]  # drop duplicated seed row
    d = np.vstack(parts)
    w, M = d[:, 1], d[:, 4]
    if w.max() < 0.9999:  # close to the omega -> 1, M -> 0 limit
        w, M = np.r_[1.0, w], np.r_[0.0, M]
    if w[-1] > 0.99 and M[-1] < 0.1:  # backbending leg that returns to omega -> 1
        w, M = np.r_[w, 1.0], np.r_[M, 0.0]
    return w, M


def smooth(w, M, n=600):
    """Visual aid only: interpolating parametric cubic spline through the computed models,
    parametrised by chord length in (omega, M) (each axis scaled by its range)."""
    keep = np.r_[True, (np.diff(w) != 0) | (np.diff(M) != 0)]
    w, M = w[keep], M[keep]
    x, y = (w - w.min()) / np.ptp(w), (M - M.min()) / np.ptp(M)
    u = np.r_[0, np.cumsum(np.hypot(np.diff(x), np.diff(y)))]
    tck, _ = splprep([w, M], u=u / u[-1], s=0, k=3)
    return splev(np.linspace(0, 1, n), tck)


SMOOTH = {'dirac_m1'}  # families drawn through a spline (Gareth, 2026-12-21)

cmap = plt.get_cmap('viridis')
colors = {'scalar': cmap(0.0), 'proca': cmap(0.42), 'dirac': cmap(0.78)}
names = {'scalar': 'Scalar', 'proca': 'Proca', 'dirac': 'Dirac'}
fams = [('scalar', 'scalar_m0', '-', r'$m=0$'),
        ('scalar', 'scalar_m1', '--', r'$m=1$'),
        ('proca', 'proca_m0', '-', r'$m=0$'),
        ('proca', 'proca_m1', '--', r'$m=1$'),
        ('proca', 'proca_prolate', ':', r'$m=0$ prolate'),
        ('dirac', 'dirac_m1', '-', r'$m=1/2$'),
        ('dirac', 'dirac_m3', '--', r'$m=3/2$')]

fig, ax = plt.subplots(figsize=(6.5, 5.6))
for matter, stem, ls, mlab in fams:
    w, M = family(stem)
    if stem in SMOOTH:
        w, M = smooth(w, M)
    c = colors[matter]
    ax.plot(w, M, ls=ls, color=c, lw=1.8, label=names[matter] + ', ' + mlab)

ax.set_xlabel(r'$\omega/\mu$')
ax.set_ylabel(r'$M\mu$')
ax.set_xlim(0.64, 1.005)
ax.grid(color='gainsboro', alpha=0.7)
ax.set_ylim(0, 2.1)
h, l = ax.get_legend_handles_labels()
blank = plt.Line2D([], [], ls='none')
order = [0, 1, None, 2, 3, 4, 5, 6, None]  # one legend column per matter model
h = [blank if i is None else h[i] for i in order]
l = ['' if i is None else l[i] for i in order]
fig.legend(h, l, frameon=False, ncol=3, loc='lower center',
           fontsize=12, handlelength=2.6, columnspacing=1.4)
fig.tight_layout(rect=(0, 0.15, 1, 1))
out = os.path.join(HERE, 'mass_frequency_dipolar.pdf')
fig.savefig(out)
fig.savefig('/tmp/mass_frequency_dipolar.png', dpi=150)
print('wrote', out)
