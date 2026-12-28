"""LaTeX table rows of the notes and a summary of every branch, from the dense quartic table. usage: tabrowsQ.py quartic_dense.csv
Values are interpolated (local cubic in omega) to round omega, up to the minimum frequency."""
import csv, sys
import numpy as np
R = list(csv.DictReader(open(sys.argv[1])))
G = [.99, .95, .9, .85, .8, .75, .7, .65, .6, .55, .5, .45, .42]
for m in '123456':
    for br in sorted({r['branch'] for r in R if r['m'] == m}):
        q = np.array([[float(r[c]) for c in ('star', 'omega', 'chi_re', 'chi_im')] for r in R if r['m'] == m and r['branch'] == br])
        i = int(np.argmin(q[:, 1])); p = q[:i + 1][:, 1:]; Q = p[np.argsort(p[:, 0])]
        c = []
        for w in G:
            if not Q[0, 0] - 2e-3 <= w <= Q[-1, 0] + 1e-4:
                continue
            I = np.sort(np.argsort(abs(Q[:, 0] - w))[:4]); x = Q[I, 0]
            L = [np.prod([(w - x[b]) / (x[a] - x[b]) for b in range(4) if b != a]) for a in range(4)]
            if br == 'k0':
                z = np.dot(L, Q[I, 1]**2 - Q[I, 2]**2); c.append('%.2f:~%s' % (w, '%.5f' % z**.5 if z > 0 else '$%.5fi$' % (-z)**.5))
            else:
                a, b = np.dot(L, Q[I, 1]), np.dot(L, Q[I, 2])
                if min(Q[I, 2]) < 1e-3 * max(Q[I, 2]) or b < 0:
                    b = np.interp(w, x, Q[I, 2])
                c.append(r'%.2f:~$%.4f$' % (w, a) if b < 5e-5 else r'%.2f:~\mbox{$%.4f%+.4fi$}' % (w, a, b))
        print((m if br == 'k0' else '%s & %s' % (m, br[1:].replace('a', '').replace('b', r"$'$"))) + ' & ' + '; '.join(c) + r'\\[2pt]')
        g = q[q[:, 3] > 2e-4]; j = np.argmax(p[:, 2])
        print('%%   %s %s: stars %d, omega %.4f..%.4f; growing (>2e-4) at %s; peak to omega_min %.5f at %.4f; last %.4f %+.5f%+.5fi' % (m, br, len(q), q[0, 1], q[-1, 1], '%.4f..%.4f' % (g[0, 1], g[-1, 1]) if len(g) else '-', p[j, 2], p[j, 0], q[-1, 1], q[-1, 2], q[-1, 3]))
