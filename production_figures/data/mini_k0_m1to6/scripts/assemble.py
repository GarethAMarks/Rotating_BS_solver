"""Collect the followL.py output into one table per family: k0_mini_m<m>_fundamental.dat and k0_mini_dense.csv.
usage: assemble.py WORKDIR OUTDIR   (WORKDIR has modes/*.csv and seg/*/{profiles,families2d.dat})"""
import csv, glob, os, re, sys
W, O = sys.argv[1:3]
hdr = lambda f: float(re.search(r' omega=([0-9.eE+-]+)', open(f).readline()).group(1))


def star(f):
    """phi_max of a profile, and M, J from the matching row of its run"""
    p = max(float(l.split()[8]) for l in open(f) if l[0] != '#' and len(l.split()) > 8)
    fam = os.path.join(os.path.dirname(f), '..', 'families2d.dat')
    R = [[float(x) for x in l.split()[:13]] for l in open(fam) if l[0] != '#' and l.strip()]
    w = hdr(f)
    r = min(R, key=lambda r: abs(r[1] - w) + abs(r[2] / p - 1))
    ok = abs(r[1] - w) < 1e-6 and abs(r[2] / p - 1) < 1e-3
    return p, (r[4] if ok else float('nan')), (r[6] if ok else float('nan'))


def zero_partner(fn, re_, im, w):
    """Next to a zero of chi^2 the mode mixes with the static mode of the family, which truncation error moves off chi = 0:
    x^2 (x^2 - chi^2) = const, so chi^2 is the sum of the squares of the two solutions. Returns the partner's square."""
    best = 0.
    for l in open(fn[:-4] + '_all.txt'):
        t = l.split()
        if 'chi' in t and 'gv' in t and abs(float(t[t.index('w') + 1]) - w) < 1e-6:
            a, b, gv = float(t[t.index('chi') + 1]), float(t[t.index('chi') + 2][:-1]), float(t[t.index('gv') + 1])
            q = a * a - b * b
            if gv < 1e-3 and min(abs(a), abs(b)) < 1e-5 and abs(q) < 0.99 * max(re_ ** 2, im ** 2) and q * (re_ ** 2 - im ** 2) < 0:
                best = min(best, q, key=lambda x: -abs(x))
    return best


# later entries win where two runs solved the same star
PHI_LAST = 0.0965    # m=2: beyond this the grids disagree
IMIN = 125           # m=2: number of the star at the minimum omega in leg c
ORDER = ['up3', 'end', 'up2', 'up1', 'dn', 'dn1', 'dn2', 'dn4', 'dn3', 'cA', 'z']
allrows = []
for m in range(2, 7):
    S = {}
    for tag in ORDER:
        fs = sorted(glob.glob(W + '/modes/m2z_*.csv')) if tag == 'z' and m == 2 else glob.glob(W + '/modes/m%d_%s.csv' % (m, tag))
        if tag == 'end':
            fs = glob.glob(W + '/modes/f%d.csv' % m)
        for fn in fs:
            for r in csv.DictReader(open(fn)):
                bg = W + '/seg/' + r['background']
                if not os.path.exists(bg):
                    sys.exit('missing ' + bg)
                re_, im = float(r['chi_re']), float(r['chi_im'])
                real = abs(re_) > abs(im)
                p, M, J = star(bg)
                if tag == 'cA' and p > PHI_LAST:   # beyond this the grids disagree
                    continue
                past = tag == 'cA' and int(r['background'][-9:-4]) > IMIN
                pair = zero_partner(fn, re_, im, float(r['omega'])) if m == 2 and 0.61 < float(r['omega']) < 0.64 else 0.
                S['%.6f%d' % (hdr(bg), past)] = dict(m=m, omega=hdr(bg), phi_max=p, M=M, J=J, real=int(real),
                                 chi2=(re_ ** 2 if real else -im ** 2) + pair, zero_pair=pair, im_part=im if real else 0., gauge_viol=r['gauge_viol'], run=tag,
                                 Ns=r['Ns'], Nth=r['Nth'], R=r['R'], b=r['b'], profile=r['background'], order=(-hdr(bg) if not past else 1 + hdr(bg)))
    rows = sorted(S.values(), key=lambda r: r['order'])
    allrows += rows
    with open('%s/k0_mini_m%d_fundamental.dat' % (O, m), 'w') as f:
        f.write('# mini rotating boson stars, m=%d: k=0 (axisymmetric) fundamental mode; units of mu; perturbation ~ exp(-i chi t)\n'
                '# one row per star, ordered along the family (Newtonian end first)\n'
                '# columns: 1 omega  2 phi_max  3 M  4 J  5 chi^2 (negative: growing mode with rate sqrt(-chi^2))\n' % m)
        for r in rows:
            f.write('%.8f %.8f %.8f %.8f %+.8e\n' % (r['omega'], r['phi_max'], r['M'], r['J'], r['chi2']))
    print(m, len(rows), 'omega %.4f to %.4f' % (rows[0]['omega'], rows[-1]['omega']), 'growing', sum(1 - r['real'] for r in rows),
          'nan M', sum(r['M'] != r['M'] for r in rows))
    for i in range(2, len(rows) - 2):
        if rows[i - 2]['order'] < 0 < rows[i + 2]['order']:
            continue              # smoothness: chi^2 against cubic interpolation of the 4 neighbours
        x = [rows[i + j]['order'] for j in (-2, -1, 1, 2)]; y = [rows[i + j]['chi2'] for j in (-2, -1, 1, 2)]; t = rows[i]['order']
        v = sum(y[a] * __import__('math').prod((t - x[c]) / (x[a] - x[c]) for c in range(4) if c != a) for a in range(4))
        if abs(v - rows[i]['chi2']) > 4e-3 * max(abs(rows[i]['chi2']), 2e-5):
            print('  rough: omega %.5f %s chi2 %.4e interp %.4e' % (rows[i]['omega'], rows[i]['run'], rows[i]['chi2'], v))
with open(O + '/k0_mini_dense.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, [k for k in allrows[0] if k != 'order']); w.writeheader()
    for r in allrows:
        w.writerow({k: ('%.8g' % v if isinstance(v, float) else v) for k, v in r.items() if k != 'order'})
