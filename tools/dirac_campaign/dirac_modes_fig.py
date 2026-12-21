"""Figure: rotating Dirac star modes. (a) k=0 fundamental chi^2 vs omega; (b) growth rate of the k=2 bar-type mode.
Reads dirac_modes.csv (same folder or argv[1]); writes dirac_modes.pdf. House style: usetex, cmbright, font 14."""
import sys, os, csv, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'text.usetex': True, 'font.family': 'sans-serif', 'font.size': 14, 'legend.fontsize': 12,
                     'text.latex.preamble': r'\usepackage{cmbright}\usepackage{amsmath}'})
fn = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'dirac_modes.csv')
rows = [r for r in csv.DictReader(l for l in open(fn) if not l.startswith('#'))]
ms = ['1/2', '3/2', '5/2', '7/2', '9/2', '11/2']
cols = plt.cm.viridis(np.linspace(0, 0.9, len(ms)))
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
for m, c in zip(ms, cols):
    lab = r'$m=%s$' % m.replace('/', r'/')
    k0 = sorted([(float(r['omega']), complex(float(r['chi_re']), float(r['chi_im']))) for r in rows if r['m'] == m and r['k'] == '0'])
    if k0:
        w = np.array([a for a, _ in k0]); x2 = np.array([(b * b).real for _, b in k0])
        ax[0].plot(w, 1e3 * x2, 'o-', color=c, ms=4, label=lab)
    k2 = sorted([(float(r['omega']), float(r['chi_im'])) for r in rows if r['m'] == m and r['k'] == '2'])
    if k2:
        ax[1].plot([a for a, _ in k2], [b for _, b in k2], 'o-', color=c, ms=4, label=lab)
ax[0].axhline(0, color='k', lw=0.6)
ax[0].set_xlabel(r'$\omega/\mu$'); ax[0].set_ylabel(r'$10^3\,(\chi^{(k=0)}_0/\mu)^2$')
ax[0].legend(frameon=False, ncol=2)
ax[1].set_xlabel(r'$\omega/\mu$'); ax[1].set_ylabel(r'$\mathrm{Im}\,\chi^{(k=2)}/\mu$')
ax[1].set_ylim(bottom=0); ax[1].legend(frameon=False)
ax[0].set_title(r'(a) quasi-radial ($k=0$)', fontsize=14); ax[1].set_title(r'(b) bar-type ($k=2$) growth', fontsize=14)
fig.tight_layout()
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(fn)), 'dirac_modes.pdf'))
