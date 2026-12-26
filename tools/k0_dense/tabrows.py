"""LaTeX table rows of the notes from the dense table: values interpolated (local cubic) to round omega."""
import csv, sys
import numpy as np
R = list(csv.DictReader(open(sys.argv[1])))
G = [.99, .95, .9, .85, .8, .75, .7, .65, .6, .55, .5, .45, .42]
out = {}
for m in '3456':
    for br in sorted({r['branch'] for r in R if r['m'] == m}, key=lambda b: (b[1:],)):
        Q = np.array(sorted([(float(r['omega']), float(r['chi_re']), max(float(r['chi_im']), 0)) for r in R if r['m'] == m and r['branch'] == br]))
        c = []
        for w in G:
            if not Q[0, 0] - 1e-4 <= w <= Q[-1, 0] + 1e-4:
                continue
            I = np.argsort(abs(Q[:, 0] - w))[:4]; x = Q[I, 0]
            L = [np.prod([(w - x[b]) / (x[a] - x[b]) for b in range(4) if b != a]) for a in range(4)]
            z = np.dot(L, Q[I, 1]) + 1j * max(np.dot(L, Q[I, 2]), 0)
            if br == 'k0': c.append('%.2f:~%.5f' % (w, z.real))
            elif z.imag < 5e-5: c.append(r'%.2f:~$%.4f$' % (w, z.real))
            else: c.append(r'%.2f:~\mbox{$%.4f%+.4fi$}' % (w, z.real, z.imag))
        out[m, br] = '; '.join(c)
        print(m if br == 'k0' else '%s & %s' % (m, br[1]), '&', out[m, br] + r'\\[2pt]')
