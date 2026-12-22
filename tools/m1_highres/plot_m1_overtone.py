"""Overplot the k=0 fundamental and first overtone of the mini m=1 family.

usage: python plot_m1_overtone.py k0_m1_highres.csv k0_m1_overtone.csv k0_m1_quadrupole.csv out.pdf
(a) chi^2 against omega; (b) chi^2 against phi_max (monotonic along the family, so the spiral unwinds);
(c) the fundamental's zero crossing at M_max, with error bars. Stars of the dense omega march around M_max (leg 'dense') are merged
into the down leg by phi_max.
Green: the lowest one-theta-node (quadrupole-like) k=0 mode, which has an avoided crossing with the overtone near omega .81.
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

C0, C1, CP = '#1f5fa8', '#c0392b', '#2e8b57'
PHI_MMAX = 0.041378      # phi_max of M_max from a spline of M(phi_max) (notes sec:m1highres)


def sg(c2):
    return np.sign(c2) * np.sqrt(np.abs(c2))


def order(D):
    up = D[D.leg == 'up'].sort_values('profile', ascending=False)
    dn = D[D.leg != 'up'].sort_values('phi_max')
    return pd.concat([up, dn])


def main(fund, ot, quad, out):
    F = order(pd.read_csv(fund)); F = F[F.chi2.notna()]
    O = order(pd.read_csv(ot)); P = order(pd.read_csv(quad))
    phi_mmax = PHI_MMAX
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.4), gridspec_kw=dict(wspace=0.32))
    for a, x in zip(ax[:2], ('omega', 'phi_max')):
        sc = 1e2 if x == 'phi_max' else 1
        a.plot(F[x] * sc, F.chi2 * 1e2, 'o-', ms=2.5, lw=0.8, color=C0, label=r'fundamental $\chi_0^2$')
        a.plot(O[x] * sc, O.chi2 * 1e2, 's-', ms=2.5, lw=0.8, color=C1, label=r'first overtone $\chi_1^2$ (no $\theta$ node)')
        a.plot(P[x] * sc, P.chi2 * 1e2, '^-', ms=2.5, lw=0.8, color=CP, label=r'lowest one-$\theta$-node mode')
        a.axhline(0, color='k', lw=0.6)
        a.grid(color='gainsboro', alpha=0.7)
        a.set_ylabel(r'$\chi^2\ (10^{-2})$')
    if phi_mmax is not None:
        ax[1].axvline(phi_mmax * 1e2, color='0.3', lw=0.7, ls=':')
        ax[1].text(phi_mmax * 1e2 + 0.15, -1.2, r'$M_{\max}$', color='0.3', fontsize=12)
    dn = pd.read_csv(fund); dn = dn[(dn.leg == 'down') & (dn.profile > 100)]
    phi_mmin = dn.loc[dn.M.idxmin(), 'phi_max']
    ax[1].axvline(phi_mmin * 1e2, color='0.3', lw=0.7, ls=':')
    ax[1].text(phi_mmin * 1e2 - 0.15, -1.2, r'$M_{\min}$', color='0.3', fontsize=12, ha='right')
    z = F[(F.leg != 'up') & F.phi_max.between(0.034, 0.049)]
    ins = ax[2]
    ins.errorbar(z.phi_max * 1e2, z.chi2 * 1e4, yerr=z.chi2_err * 1e4, fmt='o-', ms=3, lw=0.8, color=C0, elinewidth=0.7)
    ins.axhline(0, color='k', lw=0.5); ins.axvline(phi_mmax * 1e2, color='0.3', lw=0.7, ls=':')
    ins.set_xlabel(r'$\varphi_{\max}\ (10^{-2})$'); ins.set_ylabel(r'$\chi_0^2\ (10^{-4})$')
    ins.grid(color='gainsboro', alpha=0.7); ins.text(phi_mmax * 1e2 + 0.04, 2.0, r'$M_{\max}$', color='0.3', fontsize=12)
    ax[0].set_xlabel(r'$\omega$'); ax[1].set_xlabel(r'$\varphi_{\max}\ (10^{-2})$')
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=3, frameon=False, fontsize=13)
    for a, l in zip(ax, 'abc'):
        a.text(-0.13, 1.02, r'\textbf{(%s)}' % l, transform=a.transAxes)
    fig.savefig(out, bbox_inches='tight')


if __name__ == '__main__':
    main(*sys.argv[1:5])
