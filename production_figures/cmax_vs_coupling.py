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
# single-column version: the figure is shrunk to one column, so labels are scaled up from the house sizes
plt.rcParams.update({'axes.labelsize': 20, 'xtick.labelsize': 17, 'ytick.labelsize': 17, 'legend.fontsize': 16, 'font.size': 17})

HERE = Path(__file__).resolve().parent
T = np.genfromtxt(HERE / 'data' / 'cmax_table.dat', dtype=None, encoding=None,
                  names=['pot', 'c', 'm', 'C', 'M', 'w', 'flag'])
cols = plt.cm.viridis(np.linspace(0, 0.85, 6))
lss = ['-', '--', '-.', ':', (0, (5, 1, 1, 1)), (0, (3, 1, 1, 1, 1, 1))]

fig, (axL, axR) = plt.subplots(1, 2, figsize=(6.5, 4.8), sharey=True, gridspec_kw=dict(wspace=0))
for k, m in enumerate(range(1, 7)):
    sel = T[T['m'] == m]
    mini = sel[sel['pot'] == 'mini']
    sol = np.sort(sel[sel['pot'] == 'solitonic'], order='c')
    qua = np.sort(sel[sel['pot'] == 'quartic'], order='c')
    xL = np.concatenate([-1/sol['c'], [0.0]]); yL = np.concatenate([sol['C'], mini['C']]); fL = np.concatenate([sol['flag'], mini['flag']])
    xR = np.concatenate([[0.0], qua['c']]); yR = np.concatenate([mini['C'], qua['C']]); fR = np.concatenate([mini['flag'], qua['flag']])
    for ax, x, y, f in [(axL, xL, yL, fL), (axR, xR, yR, fR)]:
        keep = f != 2                       # drop lower bounds (families that never reached their end)
        x, y, f = x[keep], y[keep], f[keep]
        o = np.argsort(x); x, y, f = x[o], y[o], f[o]
        ax.plot(x, y, color=cols[k], ls=lss[k], lw=1.8, label=rf'$m = {m}$' if ax is axL else None, zorder=2)
        ax.scatter(x, y, marker='o', s=36, color=cols[k], zorder=3)

axL.set_xlim(-21, 0); axL.set_xticks([-20, -10, 0])
axL.set_xlabel(r'$-1/\sigma_0$'); axL.set_ylabel(r'$C_\mathrm{max}$')
axR.set_xscale('symlog', linthresh=1, linscale=0.6)
axR.set_xlim(0, 160); axR.set_xticks([0, 1, 10, 100]); axR.set_xticklabels([r'$0$', r'$1$', r'$10$', r'$10^2$'])
axR.set_xlabel(r'$\hat\lambda$')
box = dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='0.5')
axL.text(0.3, 0.3, 'Solitonic', ha='center', va='center', transform=axL.transAxes, bbox=box)
axR.text(0.5, 0.6, 'Quartic', ha='center', va='center', transform=axR.transAxes, bbox=box)
# sigma0 itself on the top axis of the solitonic half
top = axL.secondary_xaxis('top', functions=(lambda x: x, lambda x: x))
sig_t = [0.05, 0.08, 0.12, 0.2, 0.4]
top.set_xticks([-1/s for s in sig_t]); top.set_xticklabels([rf'${s:g}$' for s in sig_t], fontsize=13)
top.set_xlabel(r'$\sigma_0$')
for ax in (axL, axR):
    ax.grid(color='gainsboro', alpha=0.7); ax.set_axisbelow(True)
axR.tick_params(axis='y', left=True, labelleft=False)
axL.axvline(0, color='0.3', lw=1.0, zorder=1)
axR.text(0.03, 0.09, 'mini', ha='left', va='bottom', fontsize=15, color='0.3', transform=axR.transAxes)
h, l = axL.get_legend_handles_labels()
fig.legend(h, l, frameon=False, ncol=3, loc='upper center', bbox_to_anchor=(0.5, -0.01), fontsize=16, handlelength=1.8, columnspacing=1.2, handletextpad=0.4)
fig.savefig(HERE / 'cmax_vs_coupling.pdf', bbox_inches='tight')
fig.savefig('/tmp/cmax_check.png', dpi=110, bbox_inches='tight')
