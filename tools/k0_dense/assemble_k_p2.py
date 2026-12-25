"""Several k sectors along one family: followN.py output -> one table (used for Proca m=2, k=0, 1, 2).
usage: assemble_k_p2.py WORKDIR RUNS FAMILY OUT.csv   (WORKDIR: modes/<run>.csv, seg/<leg>/{profiles,families2d.dat})
RUNS, one line per run:  k leg run first last   in the order of the legs along the family; where two runs solved a star the later line wins.
A leg name with a trailing '-' runs against the family direction (towards omega = 1). Overlapping legs are merged by decreasing omega, which is
only valid without a turning point in omega. chi_re keeps its sign: exp(i(k phi - chi t)), Im chi > 0 grows."""
import csv, os, re, sys
import numpy as np
W, RUNS, FAMILY, OUT = sys.argv[1:5]
FAM = {}


def star(f):
    """omega, amplitude maximum, M, |J| of a profile from the matching row of its background run"""
    d = os.path.join(os.path.dirname(f), '..', 'families2d.dat')
    if d not in FAM:
        FAM[d] = [[float(x) for x in l.split()[:13]] for l in open(d) if l[0] != '#' and l.strip()]
    w, n = float(re.search(r' omega=([0-9.eE+-]+)', open(f).readline()).group(1)), int(f[-9:-4])
    r = min((abs(i + 1 - n), r) for i, r in enumerate(FAM[d]) if abs(r[1] - w) < 1e-6)[1]
    return w, r[2], r[4], abs(r[6])


S = {}
for l in open(RUNS):
    if not l.strip() or l[0] == '#':
        continue
    k, leg, run, a, b = l.split()
    leg = leg.rstrip('-')
    for r in csv.DictReader(open('%s/modes/%s.csv' % (W, run))):
        n = int(r['background'][-9:-4])
        if int(a) <= n <= int(b) and r['flag'] in ('ok', 'start'):
            w, p, M, J = star('%s/seg/%s' % (W, r['background']))
            S[k, leg, n] = dict(family=FAMILY, k=k, omega=w, phi_max=p, M=M, J=J, chi_re=float(r['chi_re']), chi_im=float(r['chi_im']),
                                gauge_viol=r['gauge_viol'], overlap=r['overlap'], run=run, Ns=r['Ns'], Nth=r['Nth'], R=r['R'], b=r['b'],
                                order_fd=r['order'], damp=r['damp'], profile=r['background'])
rows = sorted(S.values(), key=lambda r: (r['k'], -r['omega']))
with open(OUT, 'w', newline='') as f:
    c = csv.DictWriter(f, list(rows[0]), lineterminator='\n'); c.writeheader()
    for r in rows:
        c.writerow({q: ('%.8g' % v if isinstance(v, float) else v) for q, v in r.items()})
for k in sorted({r['k'] for r in rows}):
    R = [r for r in rows if r['k'] == k]
    w, z = np.array([r['omega'] for r in R]), np.array([r['chi_re'] + 1j * r['chi_im'] for r in R])
    print('k', k, len(R), 'stars, omega %.4f to %.4f' % (w[0], w[-1]), 'max gv %.1e' % max(float(r['gauge_viol']) for r in R))
    for n, y in ('|Re|', abs(z.real)), ('Im', z.imag):
        i = y.argmax(); print('  max %s %.5f at omega %.4f' % (n, y[i], w[i]))
    for i in np.where(np.diff(-w) > .012)[0]:
        print('  gap', w[i], w[i + 1])
    for i in range(2, len(R) - 2):             # smoothness: leave-one-out cubic
        x = w[[i - 2, i - 1, i + 1, i + 2]]
        if min(abs(np.subtract.outer(x, x))[np.triu_indices(4, 1)]) < 1e-5:
            continue
        v = sum(z[j] * np.prod([(w[i] - w[c]) / (w[j] - w[c]) for c in (i - 2, i - 1, i + 1, i + 2) if c != j]) for j in (i - 2, i - 1, i + 1, i + 2))
        if abs(v - z[i]) > .003 * abs(z[i]):
            print('  rough: omega %.5f %s chi %.6f%+.6fi interp %.6f%+.6fi' % (w[i], R[i]['run'], z[i].real, z[i].imag, v.real, v.imag))
