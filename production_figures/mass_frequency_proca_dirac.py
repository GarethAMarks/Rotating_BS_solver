"""Mass-frequency curves of rotating Proca stars (m = 1-6) and Dirac stars (m = 1/2-11/2), in the style of
mass_frequency_m1to6.py. Writes mass_frequency_proca.pdf and mass_frequency_dirac.pdf next to this script.
Data in data/proca_dirac/: *_lower_* legs (from the 2026-11-29 high-m runs; Dirac m=1/2 spiral), and legs computed
2026-12-21 from the mode-thread backgrounds: *_up_* (toward omega -> 1), *_dn_* (past the maximum / to the
extremal corner), *_lr_* (light-ring bookkeeping only). Dirac files are labelled by 2m (dirac_m3 = m 3/2).
Light-ring onset: first model, counting from omega -> 1, with an equatorial light-ring pair (column 15)."""
from matplotlib import rc
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
fs = 14
fsl = 14
params = {'font.size': fs, 'legend.fontsize': fsl, 'axes.labelsize': fsl, 'xtick.labelsize': fs,
          'ytick.labelsize': fs, 'font.family': 'sans-serif', 'font.serif': ['Tahoma']}
plt.rcParams.update(params)

HERE = Path(__file__).resolve().parent; D = HERE / 'data' / 'proca_dirac'
cols = plt.cm.viridis(np.linspace(0, 0.85, 6))
lss = ['-', '--', '-.', ':', (0, (5, 1, 1, 1)), (0, (3, 1, 1, 1, 1, 1))]

def load(f):
    a = np.atleast_2d(np.genfromtxt(f, comments='#', invalid_raise=False))
    a = a[~np.isnan(a[:, :15]).any(axis=1)]
    lr = a[:, 15] if a.shape[1] > 15 and 'light_rings' in open(f).read(4000) else np.full(len(a), np.nan)
    return a[:, 1], a[:, 4], lr

def family(stem):
    """Assemble one family ordered from omega -> 1 downwards. Returns w, M and the light-ring onset (or None)."""
    legs_w, legs_M, legs_L = [], [], []
    up = sorted(D.glob(f'{stem}_up_families2d.dat'))
    low = [f for f in [D/f'{stem}_lower_families2d.dat', D/f'{stem}_dn_families2d.dat'] if f.exists()]
    wl = [load(f) for f in low]
    wmax_low = max(x[0].max() for x in wl) if wl else 0.0
    for f in up:
        w, M, L = load(f); o = np.argsort(-w); w, M, L = w[o], M[o], L[o]; k = w > wmax_low + 1e-9
        legs_w.append(w[k]); legs_M.append(M[k]); legs_L.append(L[k])
    for w, M, L in wl:
        legs_w.append(w); legs_M.append(M); legs_L.append(L)
    w = np.concatenate(legs_w); M = np.concatenate(legs_M); L = np.concatenate(legs_L)
    # light-ring onset: from every leg that records it (incl. lr-only legs), the first model with a light ring
    onset = None
    for f in sorted(D.glob(f'{stem}_*_families2d.dat')):
        ww, MM, LL = load(f)
        if np.all(np.isnan(LL)): continue
        o = np.argsort(-ww) if '_up_' in f.name else np.arange(len(ww))
        ww, MM, LL = ww[o], MM[o], LL[o]; hit = np.where(LL > 0)[0]
        if len(hit) and hit[0] > 0 and (onset is None or ww[hit[0]] > onset[0]): onset = (ww[hit[0]], MM[hit[0]])
    if w.max() > 0.99: w, M = np.r_[1.0, w], np.r_[0.0, M]     # close to the omega -> 1, M -> 0 limit
    return w, M, onset

def figure(stems, labels, out, ylim=None):
    fig, ax = plt.subplots(figsize=(6.5, 4.6))
    for k, (s, lab) in enumerate(zip(stems, labels)):
        w, M, on = family(s)
        ax.plot(w, M, color=cols[k], ls=lss[k], lw=1.8, label=lab)
        if on: ax.plot(*on, 'o', color=cols[k], ms=6, mec='k', mew=0.6, zorder=5)
    ax.set_xlabel(r'$\omega/\mu$'); ax.set_ylabel(r'$M\mu$')
    if ylim: ax.set_ylim(*ylim)
    ax.grid(color='gainsboro', alpha=0.7); ax.set_axisbelow(True)
    ax.legend(frameon=False, ncol=2, loc='upper right', fontsize=12)
    fig.savefig(HERE / out, bbox_inches='tight')
    fig.savefig(f'/tmp/{Path(out).stem}.png', dpi=110, bbox_inches='tight')

figure([f'proca_m{m}' for m in range(1, 7)], [rf'$m = {m}$' for m in range(1, 7)], 'mass_frequency_proca.pdf')
figure([f'dirac_m{n}' for n in (1, 3, 5, 7, 9, 11)], [rf'$m = {n}/2$' for n in (1, 3, 5, 7, 9, 11)], 'mass_frequency_dirac.pdf')
