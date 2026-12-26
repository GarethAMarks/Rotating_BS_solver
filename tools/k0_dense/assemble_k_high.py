"""Proca m=3-6: all traces of trace.py -> one table.   usage: assemble_k_high.py WORKDIR OUT.csv M [M ...]
Reads modes/pM_BRANCH_LETTER.csv (branch k0, k1, k2a, k2b, k3 ...; k2a is the branch with the larger |Re chi| at omega = 0.72) and the
families2d.dat of the background legs. Where two grids solved a star the one listed first in a/b/c, u/v/w order wins.
WORKDIR/drop.txt (optional): "RUN STAR" lines, or "RUN >STAR", to leave out."""
import csv, glob, os, re, sys
import numpy as np
W, OUT, MS = sys.argv[1], sys.argv[2], sys.argv[3:]
FAM, DROP = {}, [l.split() for l in open(W + '/drop.txt')] if os.path.exists(W + '/drop.txt') else []


def star(f):
    d = os.path.join(os.path.dirname(f), '..', 'families2d.dat')
    if d not in FAM:
        FAM[d] = [[float(x) for x in l.split()[:13]] for l in open(d) if l[0] != '#' and l.strip()]
    w = float(re.search(r' omega=([0-9.eE+-]+)', open(f).readline()).group(1))
    r = min(FAM[d], key=lambda r: abs(r[1] - w))
    assert abs(r[1] - w) < 1e-6, (f, w, r[1])
    return w, r[2], r[4], abs(r[6])


dropped = lambda run, n: any(d[0] == run and (int(d[1][1:]) < n if d[1][0] == '>' else int(d[1]) == n) for d in DROP)
rows = []
for m in MS:
    S = {}
    for L in 'yxuvwabcd':
        for fn in sorted(glob.glob('%s/modes/p%s_k*_%s.csv' % (W, m, L))):
            run = os.path.basename(fn)[:-4]; br = run.split('_')[1]
            for r in csv.DictReader(open(fn)):
                key = (br, r['background'])
                if key in S or dropped(run, int(r['background'][-9:-4])) or r['flag'] not in ('ok', 'start'):
                    continue
                w, p, M, J = star('%s/seg/%s' % (W, r['background']))
                S[key] = dict(m=m, k=br[1], branch=br, omega=w, phi_max=p, M=M, J=J, chi_re=float(r['chi_re']), chi_im=float(r['chi_im']),
                              gauge_viol=r['gauge_viol'], overlap=r['overlap'], run=run, Ns=r['Ns'], Nth=r['Nth'], R=r['R'], b=r['b'],
                              order_fd=r['order'], damp=r['damp'], profile=r['background'])
    R = sorted(S.values(), key=lambda r: (r['branch'], -r['omega']))
    # star 1 of both legs is the same star
    R = [r for i, r in enumerate(R) if i == 0 or r['branch'] != R[i - 1]['branch'] or abs(r['omega'] - R[i - 1]['omega']) > 1e-6]
    rows += R
    for br in sorted({r['branch'] for r in R}):
        Q = [r for r in R if r['branch'] == br]
        w, z = np.array([r['omega'] for r in Q]), np.array([r['chi_re'] + 1j * r['chi_im'] for r in Q])
        i, j = abs(z.real).argmax(), z.imag.argmax()
        g = w[z.imag > 1e-5]
        print('m%s %-3s %3d stars %.4f-%.4f  max|Re| %.4f at %.3f  max Im %.4f at %.3f  last %.5f%+.5fi  growth range %s  max gv %.1e  max gap %.3f' % (
            m, br, len(Q), w[0], w[-1], abs(z.real[i]), w[i], z.imag[j], w[j], z[-1].real, z[-1].imag, '%.4f-%.4f' % (g[0], g[-1]) if len(g) else '-',
            max(float(r['gauge_viol']) for r in Q), max([0, *-np.diff(w)])))
        for i in range(2, len(Q) - 2):             # smoothness: leave-one-out cubic
            I = [i - 2, i - 1, i + 1, i + 2]; x = w[I]
            if min(abs(np.subtract.outer(x, x))[np.triu_indices(4, 1)]) < 1e-5:
                continue
            v = sum(z[a] * np.prod([(w[i] - w[c]) / (w[a] - w[c]) for c in I if c != a]) for a in I)
            if abs(v - z[i]) > .004 * abs(z[i]) + 1e-5:
                print('   rough: omega %.5f %s %s chi %.6f%+.6fi interp %.6f%+.6fi' % (w[i], Q[i]['run'], Q[i]['profile'][-9:-4], z[i].real, z[i].imag, v.real, v.imag))
with open(OUT, 'w', newline='') as f:
    c = csv.DictWriter(f, list(rows[0]), lineterminator='\n'); c.writeheader()
    for r in rows:
        c.writerow({q: ('%.8g' % v if isinstance(v, float) else v) for q, v in r.items()})
