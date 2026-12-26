"""Growth rates of the gravitational-wave driven modes of the Proca m = 1 family.   usage: plot_slow.py slow.csv out.pdf"""
import csv, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import rc
import matplotlib.pyplot as plt

rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
fs = fsl = 14
plt.rcParams.update({'font.size': fs, 'legend.fontsize': fsl, 'axes.labelsize': fsl, 'xtick.labelsize': fs, 'ytick.labelsize': fs,
                     'font.family': 'sans-serif', 'font.serif': ['Tahoma']})
R = list(csv.DictReader(open(sys.argv[1])))
v = lambda r, c: float(r[c])
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), gridspec_kw=dict(wspace=.25))
for br, c, lab in (('k2_spinflip', '#c0392b', r'$k=2$'), ('k2_second', '#1f5fa8', r'$k=2$, second')):
    Q = np.array([[v(r, 'omega'), v(r, 'chi_re'), v(r, 'chi_im')] for r in R if r['branch'] == br and v(r, 'gauge_viol') < 2e-4]).T
    Q = Q[:, np.argsort(Q[0])]
    ax[0].plot(Q[0], Q[1], color=c, lw=1.7, label=lab)
    m = Q[2] > 2e-6                      # smaller eigenvalue rates are replaced by the flux rates below
    ax[1].semilogy(Q[0][m], Q[2][m], color=c, lw=1.7)
E = [r for r in R if r['source'] == 'energy' and r['E_sign'] == '-1' and v(r, 'gauge_misfit' if r['gauge_misfit'] not in ('', 'nan') else 'omega') > .3]
F = sorted((v(r, 'omega'), v(r, 'im_flux_r2')) for r in E if r['k'] == '2' and r['parity'] == 'e' and v(r, 'omega') > .69 and v(r, 'matter') > .5)
ax[1].plot(*zip(*F), 'o--', color='#c0392b', ms=5, lw=1.2, mfc='w', label=r'$k=2$, from the flux')
for k, p, c, mk in (('2', 'o', '#d98e04', 's'), ('3', 'e', '#2a9d6f', '^'), ('3', 'o', '#7a5cc9', 'v')):
    P = [(v(r, 'omega'), v(r, 'im_flux_r2')) for r in E if r['k'] == k and r['parity'] == p and v(r, 'im_flux_r2') > 1e-11]
    if P:
        ax[1].plot(*zip(*P), mk, color=c, ms=6, label=r'$k=%s$, %s' % (k, 'even' if p == 'e' else 'odd'))
ax[0].axhline(0, color='k', lw=.6)
for a in ax:
    a.axvline(.54993, color='0.5', lw=1, ls=':'); a.grid(color='gainsboro', alpha=.7); a.set_xlim(.5, 1); a.set_xlabel(r'$\omega/\mu$')
ax[0].text(.553, -.68, r'$M_{\max}$', color='0.35'); ax[0].set_ylim(-.72, .05)
ax[0].set_ylabel(r'$\mathrm{Re}\,\chi/\mu$'); ax[1].set_ylabel(r'$\mathrm{Im}\,\chi/\mu$'); ax[1].set_ylim(3e-15, 2e-2)
ax[0].legend(frameon=False, loc='lower right'); ax[1].legend(frameon=False, loc='lower left', fontsize=12)
fig.savefig(sys.argv[2], bbox_inches='tight')
