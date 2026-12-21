"""Figure of the high-resolution k=0 study of the mini m=1 family.

usage: python plot_m1_k0.py k0_m1_highres.csv FAM_UP FAM_DOWN out.pdf
(a) M(omega) along the family with the stars that have a clean mode, (b) chi^2(omega), (c) chi^2(phi_max) near M_max.
"""
import sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

STAB, UNST = '#1f5fa8', '#c0392b'
OMEGA_C, PHI_MMAX = 0.77257, 4.1378      # chi^2 = 0 crossing; phi_max of M_max (units 1e-2)


def load_fam(fn, leg):
    with open(fn) as f:
        cols = [L for L in f if L.startswith('#')][1].lstrip('#').split()
    d = pd.read_csv(fn, sep=r'\s+', comment='#', names=cols); d['leg'] = leg
    return d


def main(csv, fu, fd, out):
    plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
    fam = pd.concat([load_fam(fu, 'up').sort_values('omega', ascending=False), load_fam(fd, 'down')])
    G = pd.read_csv(csv); G = G[G.chi2.notna()]
    s, u = G[G.chi2 > 0], G[G.chi2 < 0]
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(wspace=0.45))
    a = ax[0]
    a.plot(fam.omega, fam.mass_komar, color='0.6', lw=1, label='no clean mode')
    a.plot(s.omega, s.M, 'o', ms=2.2, color=STAB, label=r'$\chi^2>0$')
    a.plot(u.omega, u.M, 's', ms=2.2, color=UNST, label=r'$\chi^2<0$')
    a.axvline(OMEGA_C, color='0.3', lw=0.6, ls=':')
    a.set_xlabel(r'$\omega$'); a.set_ylabel(r'$M$'); a.set_title('Stars solved', loc='left')
    a.legend(fontsize=7, loc='lower left', handlelength=1)
    b = ax[1]
    b.plot(s.omega, s.chi2 * 1e3, 'o', ms=2.2, color=STAB); b.plot(u.omega, u.chi2 * 1e3, 's', ms=2.2, color=UNST)
    b.axhline(0, color='0.5', lw=0.6); b.axvline(OMEGA_C, color='0.3', lw=0.6, ls=':')
    b.set_xlabel(r'$\omega$'); b.set_ylabel(r'$\chi^2\ (10^{-3})$'); b.set_title(r'$k=0$ fundamental', loc='left')
    b.text(0.78, -11, r'$M_{\max}$', fontsize=8, color='0.3')
    c = ax[2]
    z = G[(G.leg == 'down') & (G.profile.between(28, 44))]
    c.errorbar(z.phi_max * 1e2, z.chi2 * 1e4, yerr=z.chi2_err * 1e4, fmt='none', ecolor='k', elinewidth=0.6)
    c.plot(z.phi_max[z.chi2 > 0] * 1e2, z.chi2[z.chi2 > 0] * 1e4, 'o', ms=3, color=STAB)
    c.plot(z.phi_max[z.chi2 < 0] * 1e2, z.chi2[z.chi2 < 0] * 1e4, 's', ms=3, color=UNST)
    c.axhline(0, color='0.5', lw=0.6); c.axvline(PHI_MMAX, color='0.3', lw=0.6, ls=':')
    c.text(4.16, 3.0, r'$M_{\max}$', fontsize=8, color='0.3')
    c.set_xlabel(r'$\varphi_{\max}\ (10^{-2})$'); c.set_ylabel(r'$\chi^2\ (10^{-4})$'); c.set_title(r'Near $M_{\max}$', loc='left')
    for A, l in zip(ax, 'abc'):
        A.text(-0.18, 1.02, l, transform=A.transAxes, fontweight='bold', fontsize=10)
    fig.savefig(out, bbox_inches='tight')


if __name__ == '__main__':
    main(*sys.argv[1:5])
