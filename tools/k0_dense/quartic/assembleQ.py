"""One table of the dense quartic modes (lambda = 100, m = 1-6): assembleQ.py MODES_DIR FAM_DIR OUT.csv [DROP.txt]
Files MODES_DIR/qM_BRANCH_<letter>.csv (followN.py). Where two grids solved the same star the later letter (stronger clustering) is kept.
DROP.txt: lines "M BRANCH FIRST LAST" (BRANCH * = all) = star numbers not adopted (mode lost or changed; '#' starts a comment)."""
import csv, glob, os, re, sys
src, fam, out = sys.argv[1:4]
drop = []
if len(sys.argv) > 4:
    for l in open(sys.argv[4]):
        p = l.split('#')[0].split()
        if p:
            drop.append((p[0], p[1], int(p[2]), int(p[3])))
T = {m: {int(r['n']): r['omega'] for r in csv.DictReader(open('%s/q%d/stars.csv' % (fam, m)))} for m in range(1, 7)}
B = {}
for f in sorted(glob.glob(src + '/q[1-6]_k*_[a-z].csv')):
    m, br, L = re.match(r'q(\d)_(k\w+?)_([a-z])\.csv', os.path.basename(f)).groups()
    for r in csv.DictReader(open(f)):
        n = int(float(r['omega']))
        if any(d[0] == m and d[1] in (br, '*') and d[2] <= n <= d[3] for d in drop):
            continue
        B.setdefault((m, br), {})[n] = r
H = 'm,k,branch,star,omega,chi_re,chi_im,chi2,gauge_viol,overlap,Ns,Nth,R,b,background'
with open(out, 'w') as g:
    g.write(H + '\n')
    for (m, br), S in sorted(B.items()):
        for n in sorted(S):
            r = S[n]; x, y = float(r['chi_re']), float(r['chi_im'])
            c2 = ''
            if r['k'] == '0':          # the solver returns either sign of a purely imaginary pair; the growing one is stored
                q = x * x - y * y; c2 = '%.6e' % q
                if q < 0:
                    r['chi_re'], r['chi_im'] = '0', '%.8g' % (-q)**.5
            g.write(','.join([m, r['k'], br, str(n), T[int(m)][n], r['chi_re'], r['chi_im'], c2, r['gauge_viol'], r['overlap'], r['Ns'], r['Nth'], r['R'], r['b'], 'q%s/bs2d_%05d.dat' % (m, n)]) + '\n')
print(sum(len(S) for S in B.values()), 'frequencies,', len(B), 'branches')
