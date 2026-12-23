"""Fundamental k-sector modes (k=1..4) of the mini m=1 family against phi_max.
usage: python plot_ksectors.py k_m1_fundamentals.csv [k0_m1_highres.csv] out.pdf
(a) Re chi, (b) Im chi (k=1, 2 only: k=3, 4 stay real). Dotted lines: M_max and the omega minimum of the family.
Only rows with flag 'ok' are drawn."""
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
STY = {1: ('#1f5fa8', 'o'), 2: ('#c0392b', 's'), 3: ('#2e8b57', '^'), 4: ('#8e44ad', 'D')}
D = pd.read_csv(sys.argv[1]); out = sys.argv[-1]
D = D[D.flag == 'ok'] if 'flag' in D else D
fam = D[D.k == 2].sort_values('s')
phi_mmax = fam.loc[fam.M.idxmax(), 'phi_max']; phi_wmin = fam.loc[fam.omega.idxmin(), 'phi_max']
fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.5), gridspec_kw=dict(wspace=0.3))
for k in (1, 2, 3, 4):
    d = D[D.k == k].sort_values('s'); c, m = STY[k]
    ax[0].plot(d.phi_max, d.re_chi, m + '-', ms=2.5, lw=0.8, color=c, label=r'$k=%d$' % k)
    if k <= 2: ax[1].plot(d.phi_max, d.im_chi, m + '-', ms=2.5, lw=0.8, color=c, label=r'$k=%d$' % k)
for a in ax:
    a.set_xscale('log'); a.grid(color='gainsboro', alpha=0.7); a.set_xlabel(r'$\varphi_{\max}$')
    for x, lab in ((phi_mmax, r'$M_{\max}$'), (phi_wmin, r'$\omega_{\min}$')):
        a.axvline(x, color='0.3', lw=0.7, ls=':')
ax[0].set_ylabel(r'${\rm Re}\,\chi$'); ax[1].set_ylabel(r'${\rm Im}\,\chi$'); ax[1].set_ylim(0, None)
ax[1].text(phi_mmax * 1.05, 0.004, r'$M_{\max}$', color='0.3', fontsize=12); ax[1].text(phi_wmin * 1.05, 0.004, r'$\omega_{\min}$', color='0.3', fontsize=12)
ax[0].legend(frameon=False, loc='lower left')
ax[0].text(-0.15, 1.02, r'\textbf{(a)}', transform=ax[0].transAxes); ax[1].text(-0.15, 1.02, r'\textbf{(b)}', transform=ax[1].transAxes)
fig.savefig(out, bbox_inches='tight'); print('phi M_max %.5f omega_min %.5f' % (phi_mmax, phi_wmin))
