"""Growth rates of the two unstable k=0 modes of the mini m=1 family from M_min along the second spiral arm.

usage: python plot_m1_arm2.py k0_m1_late_spiral.csv k0_m1_arm2.csv out.pdf
(a) Im chi against phi_max for the fundamental and the overtone (error bars where grids differ by more than 1%), with the late-spiral values (fundamental and
overtone) up to omega .9204; dotted line: M_min. (b) the same against omega.
"""
import sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import rc
import matplotlib.pyplot as plt

rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
fs = 14
fsl = 14
params = {'font.size': fs, 'legend.fontsize': fsl, 'axes.labelsize': fsl, 'xtick.labelsize': fs, 'ytick.labelsize': fs,
          'font.family': 'sans-serif', 'font.serif': ['Tahoma']}
plt.rcParams.update(params)
C0, C1 = '#1f5fa8', '#c0392b'
PHI_MMIN = 0.13674


def main(late, arm, out):
    L = pd.read_csv(late); L = L[(L.profile >= 110) & (L.phi_max < .1383)].sort_values('phi_max'); A = pd.read_csv(arm).sort_values('phi_max'); H = A[A.chi2_hi.notna()]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.3), gridspec_kw=dict(wspace=0.28))
    for a, x in zip(ax, ('phi_max', 'omega')):
        sc = 1e2 if x == 'phi_max' else 1
        f0 = L[L.chi0_2 < 0]; f1 = L[L.chi1_2 < 0]
        g = lambda c2: np.sqrt(-c2)
        a.plot(np.r_[f0[x], H[x]] * sc, np.r_[g(f0.chi0_2), g(H.chi2_hi)], 'o-', ms=2.5, lw=0.8, color=C0,
               label=r'fundamental')
        E = H[H.err_hi / -H.chi2_hi > .02]; a.errorbar(E[x] * sc, g(E.chi2_hi), yerr=E.err_hi / 2 / g(E.chi2_hi), fmt='none', color=C0, lw=0.8, capsize=2)
        a.plot(np.r_[f1[x], A[x]] * sc, np.r_[g(f1.chi1_2), g(A.chi2_lo)], 's-', ms=2.5, lw=0.8, color=C1,
               label=r'first overtone (no $\theta$ node)')
        a.grid(color='gainsboro', alpha=0.7); a.set_ylabel(r'${\rm Im}\,\chi$'); a.set_ylim(0, None)
    ax[0].axvline(PHI_MMIN * 1e2, color='0.3', lw=0.7, ls=':'); ax[0].text(PHI_MMIN * 1e2 + 0.01, 0.005, r'$M_{\min}$', color='0.3', fontsize=12)
    ax[0].set_xlabel(r'$\varphi_{\max}\ (10^{-2})$'); ax[1].set_xlabel(r'$\omega$')
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc='upper center', bbox_to_anchor=(0.5, -0.02), ncol=2, frameon=False, fontsize=13)
    for a, l in zip(ax, 'ab'):
        a.text(-0.13, 1.02, r'\textbf{(%s)}' % l, transform=a.transAxes)
    fig.savefig(out, bbox_inches='tight')


if __name__ == '__main__':
    main(*sys.argv[1:4])
