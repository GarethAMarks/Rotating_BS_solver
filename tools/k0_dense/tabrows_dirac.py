"""LaTeX table rows of the notes from the dense Dirac table, interpolated (local cubic) to round omega.   usage: tabrows_dirac.py dirac_dense.csv
Only the part of each family before omega_min is tabulated. chi^2 is interpolated for k = 0."""
import csv, sys
import numpy as np
R = list(csv.DictReader(open(sys.argv[1])))
G = [.99, .95, .9, .85, .8, .75, .7, .65, .6, .55, .52, .5, .45, .42, .4, .38, .37]
for m in ('3/2', '5/2', '7/2', '9/2', '11/2'):
    for br in sorted({r['branch'] for r in R if r['m'] == m}):
        P = sorted((r for r in R if r['m'] == m and r['branch'] == br), key=lambda r: float(r['s']))
        i = min(range(len(P)), key=lambda i: float(P[i]['omega']))
        Q = np.array(sorted((float(r['omega']), float(r['chi_re']), float(r['chi_im'])) for r in P[:i + 1]))
        c = []
        for w in G:
            if not Q[0, 0] - 1e-4 <= w <= Q[-1, 0] + 1e-3:
                continue
            I = np.argsort(abs(Q[:, 0] - w))[:4]; x = Q[I, 0]
            L = [np.prod([(w - x[b]) / (x[a] - x[b]) for b in range(4) if b != a]) for a in range(4)]
            if br == 'k0':
                q = np.dot(L, Q[I, 1] ** 2 - Q[I, 2] ** 2)
                c.append('%.2f:~%.5f' % (w, q ** .5) if q > 0 else '%.2f:~$%.5fi$' % (w, (-q) ** .5))
                continue
            z = np.dot(L, Q[I, 1]) + 1j * max(np.dot(L, Q[I, 2]), 0)
            c.append(r'%.2f:~$%.4f$' % (w, z.real) if z.imag < 5e-5 else r'%.2f:~\mbox{$%.4f%+.4fi$}' % (w, z.real, z.imag))
        t = r'$\tfrac{%s}2$' % m[:-2]
        print(t if br == 'k0' else '%s & %s' % (t, br[1]), '&', '; '.join(c) + r'\\[2pt]')
