"""C_max (C_K at the global mass maximum on the candidate-stable branch) against the self-interaction,
m = 1-6. Left: solitonic, x = -1/sigma0; right: quartic, x = lambda_hat (symlog, linear below 1 so that
lambda_hat = 0 sits on the shared edge). The shared edge (x = 0 on both halves) is the mini boson star.
Reads data/cmax_table.dat (made by cmax_extract.py) and writes cmax_vs_coupling.pdf next to this script."""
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

HERE = Path(__file__).resolve().parent
T = np.genfromtxt(HERE / 'data' / 'cmax_table.dat', dtype=None, encoding=None,
                  names=['pot', 'c', 'm', 'C', 'M', 'w', 'flag'])
cols = plt.cm.viridis(np.linspace(0, 0.85, 6))
lss = ['-', '--', '-.', ':', (0, (5, 1, 1, 1)), (0, (3, 1, 1, 1, 1, 1))]

fig, (axL, axR) = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True, gridspec_kw=dict(wspace=0))
for k, m in enumerate(range(1, 7)):
    sel = T[T['m'] == m]
    mini = sel[sel['pot'] == 'mini']
    sol = np.sort(sel[sel['pot'] == 'solitonic'], order='c')
    qua = np.sort(sel[sel['pot'] == 'quartic'], order='c')
    xL = np.concatenate([-1/sol['c'], [0.0]]); yL = np.concatenate([sol['C'], mini['C']]); fL = np.concatenate([sol['flag'], mini['flag']])
    xR = np.concatenate([[0.0], qua['c']]); yR = np.concatenate([mini['C'], qua['C']]); fR = np.concatenate([mini['flag'], qua['flag']])
    for ax, x, y, f in [(axL, xL, yL, fL), (axR, xR, yR, fR)]:
        o = np.argsort(x); x, y, f = x[o], y[o], f[o]
        ax.plot(x, y, color=cols[k], ls=lss[k], lw=1.8, label=rf'$m = {m}$' if ax is axL else None, zorder=2)
        for mk, ff, face in [('o', 0, cols[k]), ('o', 1, 'white'), ('^', 2, 'white')]:
            s = f == ff
            ax.scatter(x[s], y[s], marker=mk, s=36, facecolor=face, edgecolor=cols[k], linewidth=1.3, zorder=3)

axL.set_xlim(-21, 0); axL.set_xticks([-20, -15, -10, -5, 0])
axL.set_xlabel(r'$-1/\sigma_0$'); axL.set_ylabel(r'$C_\mathrm{max}$')
axR.set_xscale('symlog', linthresh=1, linscale=0.6)
axR.set_xlim(0, 160); axR.set_xticks([0, 1, 10, 100]); axR.set_xticklabels([r'$0$', r'$1$', r'$10$', r'$10^2$'])
axR.set_xlabel(r'$\hat\lambda$')
axL.set_title('Solitonic', fontsize=fs); axR.set_title('Quartic', fontsize=fs)
for ax in (axL, axR):
    ax.grid(color='gainsboro', alpha=0.7); ax.set_axisbelow(True)
axR.tick_params(axis='y', left=True, labelleft=False)
axL.axvline(0, color='0.3', lw=1.0, zorder=1)
axL.text(0, 1.015, 'mini', ha='center', va='bottom', fontsize=12, color='0.3', transform=axL.get_xaxis_transform())
# marker key (grey) + m legend
h = [axR.scatter([], [], marker='o', s=36, facecolor='0.4', edgecolor='0.4'),
     axR.scatter([], [], marker='o', s=36, facecolor='white', edgecolor='0.4', linewidth=1.3),
     axR.scatter([], [], marker='^', s=36, facecolor='white', edgecolor='0.4', linewidth=1.3)]
axR.legend(h, [r'at $M_\mathrm{max}$', r'extremal end', r'lower bound'], frameon=False, loc='lower right', fontsize=12, handletextpad=0.2)
axL.legend(frameon=False, ncol=2, loc='lower left', fontsize=12)
fig.savefig(HERE / 'cmax_vs_coupling.pdf', bbox_inches='tight')
fig.savefig('/tmp/cmax_check.png', dpi=110, bbox_inches='tight')
