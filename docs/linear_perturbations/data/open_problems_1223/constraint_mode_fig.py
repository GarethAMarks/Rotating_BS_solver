#!/usr/bin/env python3
"""m=3 mini star omega=0.5032: +/- pair difference and Hamiltonian constraint for several kappa1.
usage: constraint_mode_fig.py RUNS_DIR OUT.pdf"""
import sys
from matplotlib import rc
import numpy as np
import matplotlib.pyplot as plt

rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
fs = 14
fsl = 14
params = {'font.size': fs, 'legend.fontsize': 11, 'axes.labelsize': fsl, 'xtick.labelsize': fs, 'ytick.labelsize': fs,
          'font.family': 'sans-serif', 'font.serif': ['Tahoma']}
plt.rcParams.update(params)

r = lambda x: np.loadtxt('%s/%s/rotating_bs_diagnostics.dat' % (sys.argv[1], x))
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
for k, a, b, c in (('0.05', 'Qp', 'Qn', 'C0'), ('0.05b', 'qp', 'qn', 'C2'), ('0.1', 'sp16', 'sn16', 'C3'), ('0.5', 'kpb', 'knb', 'C1')):
    p, n = r(a), r(b)
    N = min(len(p), len(n))
    t = p[:N, 0]
    ax[0].plot(t, (p[:N, 5] - n[:N, 5]) / (p[:N, 5] + n[:N, 5]) / 1e-4, color=c, label={'0.05': r'$\kappa_1=0.05$, $dx=1/32$', '0.05b': r'$\kappa_1=0.05$'}.get(k, r'$\kappa_1=%s$' % k))
    ax[1].semilogy(t[2:], p[2:N, 1], color=c)
t = np.array([110., 290.])
p = r('sp16')
ax[1].semilogy(t, 0.6 * p[150, 1] * np.exp(0.0188 * (t - 150)), 'k--', lw=1.2, label=r'$e^{0.0188\,t}$')
ax[0].set_yscale('symlog', linthresh=10)
ax[0].set_ylabel(r'$\Delta\min\chi_{\rm c}/(\epsilon\min\chi_{\rm c})$')
ax[1].set_ylabel(r'$\|\mathcal{H}\|_2$')
for a in ax:
    a.set_xlabel(r'$\mu t$')
    a.legend(frameon=False)
fig.tight_layout()
fig.savefig(sys.argv[2])
