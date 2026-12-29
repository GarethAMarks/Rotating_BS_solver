"""Growth rates of the k != 0 branches of 29 December.   usage: plot_k_1229.py mini.csv(24 Dec) mini.csv(29 Dec) solitonic.csv OUTDIR"""
import csv
import sys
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
plt.rcParams.update({'font.size': fs, 'legend.fontsize': 12, 'axes.labelsize': fsl, 'xtick.labelsize': fs, 'ytick.labelsize': fs,
                     'font.family': 'sans-serif', 'font.serif': ['Tahoma']})
COL = {1: 'black', 2: '#1f5fa8', 3: '#c0392b', 4: '#2e8b57', 5: '#d9772b', 6: '#7b4fa3', 7: '#17a2b8', 8: '#8c564b', 9: '#999933', 10: '#e377c2', 11: '#7f7f7f'}


def read(*fns):
    B = {}
    for fn in fns:
        for r in csv.DictReader(open(fn)):
            B.setdefault((int(r['m']), int(r['k']), 'main' if r['branch'] == 'slow' else r['branch']), []).append([float(r[x]) for x in ('omega', 'chi_re', 'chi_im')])
    return {k: np.array(sorted(v)) for k, v in B.items()}


def draw(B, ms, shape, out, scale, title, size, xl):
    fig, axs = plt.subplots(*shape, figsize=size, sharex=True, sharey=True, gridspec_kw=dict(hspace=.06, wspace=.06))
    for a, m in zip(axs.flat, ms):
        for (mm, k, b), v in sorted(B.items()):
            if mm != m:
                continue
            sec = b == 'bar2'
            a.plot(v[:, 0], scale * v[:, 2], '--' if sec else '-', lw=1.2 if sec else .9, color=COL[k])
            if not sec:
                a.plot(v[:, 0], scale * v[:, 2], 'o', ms=2.4, mew=0, color=COL[k], label='$k=%d$' % k)
        a.text(.97 if scale == 100 else .03, .93, '$m=%d$' % m, transform=a.transAxes, va='top', ha='right' if scale == 100 else 'left')
        a.grid(color='gainsboro', alpha=.7)
        a.set_ylim(0, 1.07 * scale * max(v[:, 2].max() for v in B.values()))
        a.set_xlim(*xl)
    h = {}
    for a in axs.flat:
        for x, l in zip(*a.get_legend_handles_labels()):
            h.setdefault(l, x)
    if len(ms) < axs.size:
        axs.flat[-1].axis('off')
        axs.flat[-1].legend(h.values(), h.keys(), loc='center', markerscale=2.5, ncol=2, title=title)
        axs.flat[len(ms) - axs.shape[1]].xaxis.set_tick_params(labelbottom=True)
        for a in axs.flat[len(ms) - axs.shape[1]:len(ms)]:
            a.xaxis.set_tick_params(labelbottom=True)
            a.set_xlabel(r'$\omega/\mu$')
    else:
        fig.legend(h.values(), h.keys(), loc='upper center', markerscale=2.5, ncol=len(h), handlelength=1, bbox_to_anchor=(.5, .97), columnspacing=1, handletextpad=.3)
        for a in axs[-1]:
            a.set_xlabel(r'$\omega/\mu$')
    for a in axs[:, 0]:
        a.set_ylabel(r'$%s\mathrm{Im}\,\chi/\mu$' % (r'10^2\,' if scale == 100 else ''))
    fig.savefig(out, bbox_inches='tight')


draw(read(*sys.argv[1:3]), (2, 3, 4, 5, 6), (2, 3), sys.argv[4] + '/mini_ksectors.pdf', 100, 'mini stars', (13, 7.5), (.49, 1.))
draw(read(sys.argv[3]), (1, 2, 3, 4), (2, 2), sys.argv[4] + '/solitonic_ksectors.pdf', 1, '', (11, 8), (.28, 1.))
