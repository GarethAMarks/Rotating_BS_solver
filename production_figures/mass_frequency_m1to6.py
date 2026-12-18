"""Mass-frequency curves of rotating boson stars, m = 1..6, for three potentials.
Reads data/bundle (copies of the family bundle) and data/ and writes mass_frequency_m1to6.pdf next to this script."""
from pathlib import Path
from matplotlib import rc
import numpy as np
import matplotlib.pyplot as plt

rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
fs = 14
fsl = 14
params = {'font.size': fs, 'legend.fontsize': fsl, 'axes.labelsize': fsl,
          'xtick.labelsize': fs, 'ytick.labelsize': fs,
          'font.family': 'sans-serif', 'font.serif': ['Tahoma']}
plt.rcParams.update(params)

HERE = Path(__file__).resolve().parent
B = HERE / 'data' / 'bundle'   # copies of ../family_bundle/{mini,quartic_lambda100,solitonic_sigma0.05} m=1-6
# Solitonic m = 6 is not in the bundle: run 2026-12-18 at 600x71 from the ergoregion-scan profile at omega = 0.185
# up to omega -> 1 (not followed below omega = 0.185, so it ends before M_max).
UP = HERE / 'data'   # upper (omega -> 1) legs computed 2026-12-18 (see the .par files there)
EXTRA = {('solitonic_sigma0.05', 6): UP / 'solitonic_m6_full_families2d.dat'}
panels = [
    (r'Mini', 'mini', 'mini_m{}'),
    (r'Quartic, $\hat\lambda = 100$', 'quartic_lambda100', 'quartic_m{}'),
    (r'Solitonic, $\sigma_0 = 0.05$', 'solitonic_sigma0.05', 'solitonic_m{}'),
]
ms = range(1, 7)
cols = plt.cm.viridis(np.linspace(0.0, 0.85, len(ms)))
styles = ['-', '--', '-.', ':', (0, (5, 1, 1, 1)), (0, (3, 1, 1, 1, 1, 1))]

# light-ring onset (first equatorial light-ring pair) per family, from the ergoregion-onset scans
LR = {}
for line in open(HERE / 'data' / 'lightring_onset_table.dat'):
    if line.startswith('#'):
        continue
    pot, m, w_lr, M_lr = line.split()[:4]
    LR[(pot, int(m))] = (float(w_lr), float(M_lr))
LRKEY = {'mini': 'mini', 'quartic_lambda100': 'quartic', 'solitonic_sigma0.05': 'solitonic'}

fig, axes = plt.subplots(3, 1, figsize=(6.5, 12))
# inset on the solitonic panel: the first (omega -> 1) stable branch
ins = axes[2].inset_axes([0.5, 0.4, 0.47, 0.55])
for ax, (title, folder, stem) in zip(axes, panels):
    for k, m in enumerate(ms):
        f = B / folder / (stem.format(m) + '_families2d.dat')
        if (folder, m) in EXTRA:
            a = np.loadtxt(EXTRA[(folder, m)], ndmin=2)[::-1]
        elif f.exists():
            a = np.loadtxt(f)
            u = UP / (stem.format(m) + '_up_families2d.dat')
            if u.exists():
                up = np.loadtxt(u, ndmin=2)
                a = np.vstack([up[np.argsort(-up[:, 1])][:, :15], a[:, :15]])
        else:
            continue
        w, M = a[:, 1], a[:, 4]          # omega, asymptotic mass
        if w.max() > 0.99:                # close the family at the omega -> 1, M -> 0 limit
            if np.argmax(w) == 0:
                w, M = np.r_[1.0, w], np.r_[0.0, M]
            elif np.argmax(w) == len(w) - 1:
                w, M = np.r_[w, 1.0], np.r_[M, 0.0]
        ax.plot(w, M, color=cols[k], ls=styles[k], lw=1.8, label=rf'$m = {m}$')
        if (LRKEY[folder], m) in LR:
            w_lr, M_lr = LR[(LRKEY[folder], m)]
            ax.plot(w_lr, M_lr, 'o', ms=6, color=cols[k], mec='k', mew=0.6, zorder=5)
        if folder.startswith('solitonic'):
            ins.plot(w, M, color=cols[k], ls=styles[k], lw=1.5)
    ax.set_ylabel(r'$M\mu$')
    ax.set_title(title, loc='left')
    ax.set_xlim(right=1.0)
    ax.set_ylim(bottom=0)
    ax.margins(x=0.02)
    ax.grid(color='gainsboro', alpha=0.7)
    ax.set_axisbelow(True)
    if ax is axes[0]:
        ax.legend(frameon=False, loc='upper right', ncol=2)
ins.set_xlim(0.9, 1.0)
ins.set_ylim(0, 1.6)
ins.tick_params(labelsize=12)
ins.grid(color='gainsboro', alpha=0.7)
ins.set_axisbelow(True)
axes[2].indicate_inset_zoom(ins, edgecolor='0.5')
axes[-1].set_xlabel(r'$\omega/\mu$')
fig.tight_layout()
fig.savefig(HERE / 'mass_frequency_m1to6.pdf')
