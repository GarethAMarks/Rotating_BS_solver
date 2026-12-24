"""k=0 fundamental of the m=1 quartic (lambda=100) and solitonic (sigma_0=0.05) families: trackR.py/followL.py output -> one table per family.
usage: assemble_m1.py WORKDIR OUTDIR    (WORKDIR: modes/<run>.csv, seg/<leg>/{profiles,families2d.dat})
Writes k0_<pot>_m1_fundamental.dat (plain table) and k0_m1_dense.csv (with grid, gauge violation and flag per star)."""
import csv, math, os, re, sys
W, O = sys.argv[1:3]
# family order: (leg, direction along the family); runs are listed with increasing precedence and the profile numbers they cover
LEGS = {'quartic': [('q1_up', -1), ('q1_dn', 1), ('q1_sp', 1)],
        'solitonic': [('s1_up', -1), ('s1_fd', 1), ('s1_dn', 1)]}
RUNS = {'quartic': [('qA', 1, 60), ('qB', 60, 72), ('qB4', 73, 73), ('qB5', 74, 74), ('qC', 1, 133), ('qD', 154, 400), ('qZ', 134, 136), ('qY', 138, 153),
                    ('qE', 2, 148), ('qG', 151, 400)],
        'solitonic': [('sG', 88, 105), ('sH', 66, 87), ('sB', 1, 63), ('sK', 1, 11), ('sL', 12, 20), ('sC', 21, 95), ('sA', 22, 35), ('S1', 36, 60),
                      ('S2', 61, 102), ('S3', 103, 160), ('S4', 162, 230), ('S4c', 164, 172), ('S4d', 214, 230), ('S5', 231, 306), ('S5c', 231, 306), ('S8', 418, 434), ('S9', 440, 475), ('S9b', 480, 532)]}
# solitonic stars 307-417 (omega .1537 to .1298 at M_max and back to .139) are left out: constraint modes mix with the fundamental and the grids disagree


def header(f):
    return float(re.search(r' omega=([0-9.eE+-]+)', open(f).readline()).group(1))


def star(f):
    """phi_max of a profile, and M, J from the matching row of its run"""
    p = max(float(l.split()[8]) for l in open(f) if l[0] != '#' and len(l.split()) > 8)
    w = header(f)
    fam = os.path.join(os.path.dirname(f), '..', 'families2d.dat')
    R = [[float(x) for x in l.split()[:13]] for l in open(fam) if l[0] != '#' and l.strip()]
    r = min(R, key=lambda r: abs(r[1] - w) + abs(r[2] / p - 1))
    if abs(r[1] - w) > 1e-6 or abs(r[2] / p - 1) > 2e-3:
        sys.exit('no family row for ' + f)
    return w, p, r[4], r[6]


allrows = []
for pot in LEGS:
    S = {}
    for run, a, b in RUNS[pot]:
        fn = '%s/modes/%s.csv' % (W, run)
        if not os.path.exists(fn):
            print('no', fn)
            continue
        for r in csv.DictReader(open(fn)):
            leg, n = r['background'].split('/')[0], int(r['background'][-9:-4])
            if not a <= n <= b:
                continue
            re_, im = abs(float(r['chi_re'])), float(r['chi_im'])
            w, p, M, J = star('%s/seg/%s' % (W, r['background']))
            real = re_ > abs(im)
            i = [x[0] for x in LEGS[pot]].index(leg)
            S[leg, n] = dict(potential=pot, omega=w, phi_max=p, M=M, J=J, chi2=re_ ** 2 if real else -im ** 2, chi_re=re_ if real else 0.,
                             chi_im=im, gauge_viol=r['gauge_viol'], run=run, Ns=r['Ns'], Nth=r['Nth'], R=r['R'], b=r['b'], order_fd=r.get('order', '6'),
                             damp=r.get('damp', '0'), profile=r['background'], key=(i, n * LEGS[pot][i][1]))
    rows = sorted(S.values(), key=lambda r: r['key'])
    # the legs of a family overlap where they join: keep the stars in order of omega there
    out = []
    for r in rows:
        if out and r['key'][0] != out[-1]['key'][0]:
            while pot == 'solitonic' and out and out[-1]['omega'] <= r['omega'] and r['omega'] > .5:
                out.pop()
        out.append(r)
    rows = out
    allrows += rows
    with open('%s/k0_%s_m1_fundamental.dat' % (O, pot), 'w') as f:
        f.write('# %s rotating boson stars, m=1: k=0 (axisymmetric) fundamental mode; units of mu; perturbation ~ exp(-i chi t)\n'
                '# one row per star, ordered along the family (Newtonian end first)\n'
                '# columns: 1 omega  2 phi_max  3 M  4 J  5 chi^2 (negative: growing mode with rate sqrt(-chi^2); otherwise (Re chi)^2)  6 Im chi (damping rate, negative)\n'
                % {'quartic': 'quartic (lambda=100)', 'solitonic': 'solitonic (sigma_0=0.05)'}[pot])
        for r in rows:
            f.write('%.8f %.8f %.8f %.8f %+.8e %+.2e\n' % (r['omega'], r['phi_max'], r['M'], r['J'], r['chi2'], r['chi_im'] if r['chi_re'] else 0.))
    print(pot, len(rows), 'omega %.4f to %.4f' % (rows[0]['omega'], rows[-1]['omega']))
    s = [0.]
    for x, y in zip(rows, rows[1:]):          # arclength for the smoothness test
        s.append(s[-1] + math.hypot((y['omega'] - x['omega']) * 10, math.log(y['phi_max'] / x['phi_max'])))
    for i in range(2, len(rows) - 2):
        x = [s[i + j] for j in (-2, -1, 1, 2)]; y = [rows[i + j]['chi2'] for j in (-2, -1, 1, 2)]
        if min(abs(x[a] - x[c]) for a in range(4) for c in range(a)) < 1e-9:
            print('  double', rows[i]['omega'])
            continue
        v = sum(y[a] * math.prod((s[i] - x[c]) / (x[a] - x[c]) for c in range(4) if c != a) for a in range(4))
        if abs(v - rows[i]['chi2']) > .02 * max(abs(rows[i]['chi2']), 1e-5):
            print('  rough: omega %.5f %s chi2 %.4e interp %.4e' % (rows[i]['omega'], rows[i]['run'], rows[i]['chi2'], v))
    for x, y in zip(rows, rows[1:]):
        if x['chi2'] * y['chi2'] < 0:
            t = x['chi2'] / (x['chi2'] - y['chi2'])
            print('  zero at omega %.6f phi_max %.6f' % tuple(x[q] + t * (y[q] - x[q]) for q in ('omega', 'phi_max')))
        if abs(y['omega'] - x['omega']) > .012:
            print('  gap %.4f %.4f' % (x['omega'], y['omega']))
with open(O + '/k0_m1_dense.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, [k for k in allrows[0] if k != 'key'], lineterminator='\n'); w.writeheader()
    for r in allrows:
        w.writerow({k: ('%.8g' % v if isinstance(v, float) else v) for k, v in r.items() if k != 'key'})
