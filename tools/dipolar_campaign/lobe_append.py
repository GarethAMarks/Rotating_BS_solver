"""Write the lobe-exchange modes of 28 December. usage: append_weak.py WORKDIR MODES.csv LOW.csv
Weak-field stars (WORKDIR/u_<fam>.txt) replace earlier rows of the same star in MODES.csv; second grids (c_<fam>.txt) are
'resolution check' rows. The scalar stars towards omega_min (f_*.txt fine grid, t_*.txt coarse grid) go to LOW.csv."""
import csv, os, sys
W, dst, low = sys.argv[1:4]
FAM = {'m0': ('scalar', '0'), 'm1': ('scalar', '1'), 'pr0': ('proca', '0'), 'pr1': ('proca', '1'), 'di1': ('dirac', '1/2'), 'di3': ('dirac', '3/2')}
# run settings by family: (Ns, Nth, R, b) of the main runs, optional (first star, settings) of a wider box, and of the check
MAIN = {'m0': (120, 10, 250, 4), 'm1': (120, 10, 250, 4), 'pr0': (120, 10, 250, 4), 'pr1': (110, 10, 300, 4), 'di1': (110, 10, 250, 4), 'di3': (110, 10, 300, 4)}
WIDE = {'m1': (7, (120, 10, 400, 4.5)), 'pr0': (7, (110, 10, 400, 4.5)), 'di1': (7, (110, 10, 450, 4.5))}
CHECK = {'m0': (150, 10, 500, 4.5), 'm1': (150, 10, 500, 4.5)}
rd = lambda f: [l.split() for l in open(os.path.join(W, f)) if l[0].isdigit()] if os.path.exists(os.path.join(W, f)) else []
def rec(fam, r, g, note):
    a, b = float(r[2]), float(r[3])
    return [fam, *FAM[fam], 0, -1, 'lobe_exchange', float(r[1]), a, b if abs(b) > 2e-6 else 0.0, float(r[4]), g[0], g[1], note]
new = []
for fam in FAM:
    cure = 'Lorenz cure LC=1 LD=0.5; ' if fam[:2] == 'pr' else ''
    best = {int(r[0]): r for f in ('u_%sa.txt', 'u_%s.txt', 'u_%sb.txt') for r in rd(f % fam)}
    for n, r in sorted(best.items()):
        g = WIDE[fam][1] if fam in WIDE and n >= WIDE[fam][0] else MAIN[fam]
        new.append(rec(fam, r, g, cure + 'weak field, R%g b%g ORD6' % g[2:]))
    for r in {r[0]: r for r in rd('c_%s.txt' % fam) if abs(float(r[3])) > 2e-6}.values():
        g = CHECK.get(fam, (130, 8, 500, 4.8))
        q = best[int(r[0])]; d = abs(complex(float(r[2]), float(r[3])) - complex(float(q[2]), float(q[3])))
        print(fam, r[1], 'check - main', '%.1e' % d)
        new.append(rec(fam, r, g, 'resolution check, R%g b%g ORD6' % g[2:]))
rows = list(csv.reader(open(dst))); hdr, rows = rows[0], rows[1:]
key = lambda r: (r[0], str(r[3]), str(r[4]), str(r[5]), round(float(r[6]), 6), str(r[10]), str(r[11]))
K = {key(r) for r in new}; rows = [r for r in rows if key(r) not in K] + new
rows.sort(key=lambda r: (str(r[0]), int(r[3]), -int(r[4]), str(r[5]), float(r[6])))
with open(dst, 'w', newline='') as f:
    w = csv.writer(f, lineterminator='\n'); w.writerow(hdr); w.writerows(rows)
L = []
for fam in ('m0', 'm1'):
    fine = {int(r[0]): r for r in rd('f_%s.txt' % fam)}; nmin = {'m0': 22, 'm1': 20}[fam]
    for r in rd('t_%s.txt' % fam):
        n = int(r[0]); leg = 'past omega_min' if n > nmin else ('omega_min' if n == nmin else '')
        if n in fine: L.append([n] + rec(fam, fine[n], (160, 12), leg))
        L.append([n] + rec(fam, r, (120, 8), (leg + ' coarse grid R150 b4 ORD4').strip()))
L.append([22] + rec('m0', [22, .736516, 0, .145887, 1.1e-4], (160, 12), 'omega_min, second of the two purely growing modes'))
with open(low, 'w', newline='') as f:
    w = csv.writer(f, lineterminator='\n'); w.writerow(['star'] + hdr); w.writerows(sorted(L, key=lambda r: (r[1], r[0], -r[11])))
