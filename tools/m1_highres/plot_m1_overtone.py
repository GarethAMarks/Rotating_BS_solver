"""Overplot the k=0 fundamental and first overtone of the mini m=1 family.

usage: python plot_m1_overtone.py k0_m1_highres.csv k0_m1_overtone.csv k0_m1_overtone_partner.csv out.pdf
(a) signed chi = sgn(chi^2)|chi| against omega; (b) the same against phi_max (monotonic along the family, so the spiral unwinds).
The thin line is the partner branch at the avoided crossing near omega .81.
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

C0, C1, CP = '#1f5fa8', '#c0392b', '0.55'


def sg(c2):
    return np.sign(c2) * np.sqrt(np.abs(c2))


def order(D):
    up = D[D.leg == 'up'].sort_values('profile', ascending=False)
    dn = D[D.leg == 'down'].sort_values('profile')
    return pd.concat([up, dn])


def main(fund, ot, part, out):
    F = order(pd.read_csv(fund)); F = F[F.chi2.notna()]
    O = order(pd.read_csv(ot)); P = pd.read_csv(part).sort_values('profile')
    sp = F.loc[(F.leg == 'down') & (F.profile >= 30), 'M']
    phi_mmax = F.loc[sp.idxmax(), 'phi_max'] if len(sp) else None
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4), gridspec_kw=dict(wspace=0.28))
    for a, x in zip(ax, ('omega', 'phi_max')):
        sc = 1e2 if x == 'phi_max' else 1
        a.plot(F[x] * sc, sg(F.chi2), 'o-', ms=2.5, lw=0.8, color=C0, label=r'fundamental $\chi_0$')
        a.plot(O[x] * sc, sg(O.chi2), 's-', ms=2.5, lw=0.8, color=C1, label=r'first overtone $\chi_1$')
        a.plot(P[x] * sc, P.chi_re, '-', lw=1.0, color=CP, label='avoided-crossing partner')
        a.axhline(0, color='k', lw=0.6)
        a.grid(color='gainsboro', alpha=0.7)
        a.set_ylabel(r'$\mathrm{sgn}(\chi^2)\,|\chi|$')
    if phi_mmax is not None:
        ax[1].axvline(phi_mmax * 1e2, color='0.3', lw=0.7, ls=':')
        ax[1].text(phi_mmax * 1e2 + 0.15, -0.1, r'$M_{\max}$', color='0.3', fontsize=12)
    dn = pd.read_csv(fund); dn = dn[(dn.leg == 'down') & (dn.profile > 100)]
    phi_mmin = dn.loc[dn.M.idxmin(), 'phi_max']
    ax[1].axvline(phi_mmin * 1e2, color='0.3', lw=0.7, ls=':')
    ax[1].text(phi_mmin * 1e2 - 0.15, -0.1, r'$M_{\min}$', color='0.3', fontsize=12, ha='right')
    ax[0].set_xlabel(r'$\omega$'); ax[1].set_xlabel(r'$\varphi_{\max}\ (10^{-2})$')
    ax[0].legend(loc='upper right', frameon=False, fontsize=12)
    for a, l in zip(ax, 'ab'):
        a.text(-0.13, 1.02, r'\textbf{(%s)}' % l, transform=a.transAxes)
    fig.savefig(out, bbox_inches='tight')


if __name__ == '__main__':
    main(*sys.argv[1:5])
