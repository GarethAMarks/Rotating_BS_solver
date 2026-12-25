"""k=0 fundamental of the rotating Proca and Dirac families: followN.py output -> one table per family.
usage: assemble_pd.py WORKDIR OUTDIR    (WORKDIR: modes/<run>.csv, seg/<leg>/{profiles,families2d.dat}, runs.txt)
runs.txt, one line per run:  family leg run first last      in the order of the legs along each family; where two runs solved a star the
later line wins. A leg name with a trailing '-' runs against the family direction (towards omega = 1).
Writes k0_<family>_fundamental.dat and k0_proca_dirac_dense.csv (with grid, gauge violation and overlap per star)."""
import csv, math, os, re, sys
W, O = sys.argv[1:3]
TITLE = lambda f: '%s stars, m=%s' % (f.split('_')[0].capitalize(), f.split('_m')[1].replace('half', '/2'))


def header(f):
    return float(re.search(r' omega=([0-9.eE+-]+)', open(f).readline()).group(1))


FAM = {}


def star(f):
    """omega, phi_max, M, |J| of a profile from the matching row (n-th accepted model) of its run"""
    d = os.path.join(os.path.dirname(f), '..', 'families2d.dat')
    if d not in FAM:
        FAM[d] = [[float(x) for x in l.split()[:13]] for l in open(d) if l[0] != '#' and l.strip()]
    w, n = header(f), int(f[-9:-4])
    R = [(abs(i + 1 - n), r) for i, r in enumerate(FAM[d]) if abs(r[1] - w) < 1e-6]
    if not R:
        sys.exit('no family row for ' + f)
    r = min(R)[1]
    return w, r[2], r[4], abs(r[6])


runs, fams = [l.split() for l in open(W + '/runs.txt') if l.strip() and l[0] != '#'], []
for r in runs:
    fams += [r[0]] if r[0] not in fams else []
allrows = []
for fam in fams:
    S, legs = {}, []
    for f, leg, run, a, b in runs:
        if f != fam:
            continue
        sgn = -1 if leg.endswith('-') else 1
        leg = leg.rstrip('-')
        legs += [leg] if leg not in legs else []
        if not os.path.exists('%s/modes/%s.csv' % (W, run)):
            print('no run', run)
            continue
        for r in csv.DictReader(open('%s/modes/%s.csv' % (W, run))):
            n = int(r['background'][-9:-4])
            if not int(a) <= n <= int(b):
                continue
            re_, im = abs(float(r['chi_re'])), float(r['chi_im'])
            w, p, M, J = star('%s/seg/%s' % (W, r['background']))
            real = re_ > abs(im)
            S[leg, n] = dict(family=fam, omega=w, phi_max=p, M=M, J=J, chi2=re_ ** 2 - im ** 2 if real else -im ** 2, chi_re=re_ if real else 0., chi_im=im,
                             gauge_viol=r['gauge_viol'], overlap=r['overlap'], run=run, Ns=r['Ns'], Nth=r['Nth'], R=r['R'], b=r['b'],
                             order_fd=r['order'], damp=r['damp'], profile=r['background'], key=(legs.index(leg), n * sgn))
    rows = sorted(S.values(), key=lambda r: r['key'])
    allrows += rows
    with open('%s/k0_%s_fundamental.dat' % (O, fam), 'w') as f:
        f.write('# rotating %s: k=0 (axisymmetric) fundamental mode; units of mu; perturbation ~ exp(-i chi t)\n'
                '# one row per star, ordered along the family (Newtonian end first)\n'
                '# columns: 1 omega  2 matter amplitude maximum  3 M  4 |J|  5 chi^2 (negative: growing mode with rate sqrt(-chi^2))\n' % TITLE(fam))
        for r in rows:
            f.write('%.8f %.8f %.8f %.8f %+.8e\n' % (r['omega'], r['phi_max'], r['M'], r['J'], r['chi2']))
    print(fam, len(rows), 'omega %.4f to %.4f' % (rows[0]['omega'], rows[-1]['omega']), 'max gauge violation', max(float(r['gauge_viol']) for r in rows),
          'min overlap', min(float(r['overlap']) for r in rows if r['overlap'] != 'nan'))
    s = [0.]
    for x, y in zip(rows, rows[1:]):          # arclength for the smoothness test
        s.append(s[-1] + math.hypot((y['omega'] - x['omega']) * 10, math.log(y['phi_max'] / x['phi_max'])))
    for i in range(2, len(rows) - 2):
        x = [s[i + j] for j in (-2, -1, 1, 2)]; y = [rows[i + j]['chi2'] for j in (-2, -1, 1, 2)]
        if min(abs(x[a] - x[c]) for a in range(4) for c in range(a)) < 1e-9:
            print('  double', rows[i]['omega'])
            continue
        v = sum(y[a] * math.prod((s[i] - x[c]) / (x[a] - x[c]) for c in range(4) if c != a) for a in range(4))
        if abs(v - rows[i]['chi2']) > .01 * max(abs(rows[i]['chi2']), 1e-5):
            print('  rough: omega %.5f %s chi2 %.4e interp %.4e' % (rows[i]['omega'], rows[i]['run'], rows[i]['chi2'], v))
    M = [r['M'] for r in rows]
    for i in range(1, len(rows) - 1):
        if (M[i] - M[i - 1]) * (M[i + 1] - M[i]) < 0:
            print('  mass extremum M %.6f near omega %.6f amplitude %.6f' % (M[i], rows[i]['omega'], rows[i]['phi_max']))
    for x, y in zip(rows, rows[1:]):
        if x['chi2'] * y['chi2'] < 0:
            t = x['chi2'] / (x['chi2'] - y['chi2'])
            print('  zero at omega %.6f amplitude %.6f' % tuple(x[q] + t * (y[q] - x[q]) for q in ('omega', 'phi_max')))
        if abs(y['omega'] - x['omega']) > .012:
            print('  gap %.4f %.4f' % (x['omega'], y['omega']))
with open(O + '/k0_proca_dirac_dense.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, [k for k in allrows[0] if k != 'key'], lineterminator='\n'); w.writeheader()
    for r in allrows:
        w.writerow({k: ('%.8g' % v if isinstance(v, float) else v) for k, v in r.items() if k != 'key'})
