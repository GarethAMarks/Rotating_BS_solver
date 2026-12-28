"""Number the stars of one family from omega = 1 towards the compact end: family.py M LEG[@STEP][:rev] ... links seg/<LEG>/profiles to fam/qM/profiles/bs2d_NNNNN.dat
and writes fam/qM/stars.csv (n, omega). Existing numbers never change if only the last leg grows. Stars closer than DWMIN (1e-5) in omega are skipped."""
import glob, os, re, sys
W = os.environ.get('WORK', '/home/user/w/')
wom = lambda f: float(re.search(r' omega=([0-9.eE+-]+)', open(f).readline()).group(1))
m = sys.argv[1]; D = W + 'fam/q%s/profiles/' % m; os.makedirs(D, exist_ok=True)
n, last, rows = 0, None, []
for leg in sys.argv[2:]:
    leg, _, rev = leg.partition(':')
    a, _, step = leg.partition('@')
    F = sorted(glob.glob(W + 'seg/' + a + '/profiles/bs2d_*.dat'))[::int(step or 1)]
    for f in (F[::-1] if rev else F):
        w = wom(f)
        if last is not None and abs(w - last) < 1e-5:
            continue
        g = D + 'bs2d_%05d.dat' % n
        if os.path.lexists(g):
            os.remove(g)
        os.symlink(f, g); rows.append('%d,%.6f' % (n, w)); n += 1; last = w
open(W + 'fam/q%s/stars.csv' % m, 'w').write('n,omega\n' + '\n'.join(rows) + '\n')
print('m', m, n, 'stars', rows[0], rows[-1], 'min omega', min(rows, key=lambda r: float(r.split(',')[1])))
