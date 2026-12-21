"""Figure: oscillation modes of dipolar stars (scalar m=0,1; Proca m=0,1; Dirac m=1/2,3/2).
usage: dipolar_modes_fig.py dipolar_modes.csv out.pdf
(a) chi^2 of the fundamental k=0 mode (metric even under z -> -z) against omega, with the mass maximum of each
family marked; (b) growth rates Im chi of the growing modes: lobe exchange (k=0, metric odd), k=1, k=2."""
import sys, csv
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import rc
import matplotlib.pyplot as plt

rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
plt.rcParams.update({'font.size': 14, 'legend.fontsize': 12, 'axes.labelsize': 14, 'xtick.labelsize': 14,
                     'ytick.labelsize': 14, 'font.family': 'sans-serif'})

FAMS = [('m0', r'scalar $m=0$', '#1f77b4'), ('m1', r'scalar $m=1$', '#ff7f0e'),
        ('pr0', r'Proca $m=0$', '#2ca02c'), ('pr1', r'Proca $m=1$', '#d62728'),
        ('di1', r'Dirac $m=\frac12$', '#9467bd'), ('di3', r'Dirac $m=\frac32$', '#8c564b')]
# omega of the mass maximum of each family (parabola through the solver's 0.005-spaced models)
WMAX = {'m0': 0.8349, 'm1': 0.7925, 'pr0': 0.8333, 'pr1': 0.7594, 'di1': 0.8043, 'di3': 0.7655}

rows = list(csv.DictReader(open(sys.argv[1])))
data = defaultdict(list)
for r in rows:
    if r['note'].startswith('resolution check'):
        continue
    data[(r['family'], r['branch'])].append((float(r['omega']), complex(float(r['chi_re']), float(r['chi_im']))))

fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
for fam, lab, col in FAMS:
    pts = sorted(dict(data.get((fam, 'fundamental'), [])).items())
    if pts:
        w = np.array([p[0] for p in pts]); c = np.array([p[1] for p in pts])
        c2 = np.where(np.abs(c.imag) > np.abs(c.real), -c.imag ** 2, c.real ** 2)
        ax[0].plot(w, 1e4 * c2, 'o-', color=col, ms=3.5, lw=1.2, label=lab)
        ax[0].axvline(WMAX[fam], color=col, ls=':', lw=1)
    for br, ls, mk in (('lobe_exchange', '-', 'o'), ('k1', '--', 's'), ('k1_odd', '--', 'D'), ('k2', '-.', '^')):
        best = {}
        for w_, c_ in data.get((fam, br), []):
            if c_.imag > 1.5e-3 and (w_ not in best or c_.imag > best[w_].imag):
                best[w_] = c_
        pts = sorted(best.items())
        if len(pts) >= 2:
            w = np.array([p[0] for p in pts]); im = np.array([p[1].imag for p in pts])
            ax[1].plot(w, im, ls=ls, marker=mk, color=col, ms=3.5, lw=1.2)
ax[0].axhline(0, color='k', lw=0.6)
ax[0].set_xlabel(r'$\omega/\mu$'); ax[0].set_ylabel(r'$10^4\,(\chi^{(0)}_0/\mu)^2$')
ax[0].legend(frameon=False, ncol=2, loc='lower right')
ax[0].set_title(r'(a) fundamental $k=0$ mode', fontsize=14)
ax[0].set_ylim(-16, 8)
ax[1].set_xlabel(r'$\omega/\mu$'); ax[1].set_ylabel(r'$\mathrm{Im}\,\chi/\mu$')
from matplotlib.lines import Line2D
hs = [Line2D([], [], color='k', ls='-', marker='o', ms=3.5, label=r'lobe exchange ($k=0$, $z$-odd metric)'),
      Line2D([], [], color='k', ls='--', marker='s', ms=3.5, label=r'$k=1$'),
      Line2D([], [], color='k', ls='--', marker='D', ms=3.5, label=r'$k=1$, $z$-odd metric'),
      Line2D([], [], color='k', ls='-.', marker='^', ms=3.5, label=r'$k=2$')]
ax[1].legend(handles=hs, frameon=False, loc='upper right')
ax[1].set_title(r'(b) growing modes', fontsize=14)
ax[1].set_ylim(0, 0.062)
fig.tight_layout()
fig.savefig(sys.argv[2])
print('wrote', sys.argv[2])
