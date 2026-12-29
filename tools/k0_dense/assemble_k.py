"""k != 0 branches of the mini families: kbranch.py output -> one table.   usage: assemble_k.py WORKDIR OUT.csv
Where two legs overlap the one with the finer grid for that star wins; the relative difference in the overlaps is printed."""
import csv, glob, json, os, sys
W, O = sys.argv[1:3]
S = {m: {s[2]: s for s in l} for m, l in json.load(open(W + '/ministars.json')).items()}
NAMES = [('m2k1', 2, 1, 'main'), ('m2k3', 2, 3, 'main'), ('m3k1', 3, 1, 'main'), ('m3k3', 3, 3, 'main'), ('m3k4', 3, 4, 'main'), ('m4k1', 4, 1, 'main'), ('m4k3', 4, 3, 'main'), ('m4k4', 4, 4, 'main'),
         ('m4k5', 4, 5, 'main'), ('m6k1', 6, 1, 'main'), ('m6k3', 6, 3, 'main'), ('m6k4', 6, 4, 'main'), ('m6k5', 6, 5, 'main'), ('m6k6', 6, 6, 'main'), ('m6k7', 6, 7, 'main'),
         ('m2k2', 2, 2, 'bar1'), ('m2k2b', 2, 2, 'bar2'), ('m3k2s', 3, 2, 'bar1'), ('m3k2f', 3, 2, 'bar2'), ('m4k2', 4, 2, 'bar1'), ('m5k1', 5, 1, 'main'),
         ('m5k2', 5, 2, 'bar1'), ('m5k3', 5, 3, 'main'), ('m5k4', 5, 4, 'main'), ('m5k5', 5, 5, 'main'), ('m5k6', 5, 6, 'main'), ('m6k2', 6, 2, 'bar1')]
PREF = {'g': 7, 'f': 6, 'f1': 6, 'f2': 6, 'h': 6, 'e': 5,   # f, g: m2end.py; h: the m = 3 onset on a second grid
         'a': 4, 'd': 3, 'b': 2, 'cu': 1, 'cd': 1, 'du': 3, 'dd': 3, 'c': 1}
rows = []
for name, m, k, br in NAMES:
    T, worst = {}, (0, 0)
    for fn in glob.glob('%s/modes/%s_*.csv' % (W, name)):
        leg = fn[:-4].rsplit('_', 1)[1]
        if leg not in PREF:
            continue
        for r in csv.DictReader(open(fn)):
            c = complex(float(r['chi_re']), float(r['chi_im']))
            s = S[str(m)][r['background']]
            if name == 'm6k6' and s[0] > .994:
                continue                                 # wrong solution (gauge violation 6e-4)
            if m == 2 and leg == 'e' and s[0] < .5595 and float(r['R']) > 60:
                continue                                 # centre not resolved there, replaced by legs f and g
            d = dict(m=m, k=k, branch=br, omega=s[0], phi_max=s[1], chi_re=c.real, chi_im=c.imag, gauge_viol=r['gauge_viol'], overlap=r['overlap'], Ns=r['Ns'], Nth=r['Nth'],
                     R=r['R'], b=r['b'], profile=r['background'], leg=leg)
            o = T.get(r['background'])
            if o:
                worst = max(worst, (abs(c - complex(o['chi_re'], o['chi_im'])) / abs(c), s[0]))
            if not o or PREF[leg] > PREF[o['leg']]:
                T[r['background']] = d
    t = sorted(T.values(), key=lambda r: r['phi_max'])
    if not t:
        continue
    gaps = [(round(a['omega'], 3), round(b['omega'], 3)) for a, b in zip(t, t[1:]) if a['omega'] - b['omega'] > .013]
    print('%-6s %3d stars omega %.4f to %.4f  legs differ by <= %.1e at %.3f  max Im %.5f at %.3f' % ((name, len(t), t[0]['omega'], t[-1]['omega']) + worst + max((r['chi_im'], r['omega']) for r in t)),
          'gaps', gaps)
    for i in range(2, len(t) - 2):                       # smoothness against the cubic through four neighbours
        x = [t[i + j]['phi_max'] for j in (-2, -1, 1, 2)]
        for q in ('chi_re', 'chi_im'):
            v = 0
            for a in range(4):
                p = t[i + (-2, -1, 1, 2)[a]][q]
                for c in range(4):
                    if c != a:
                        p *= (t[i]['phi_max'] - x[c]) / (x[a] - x[c])
                v += p
            if abs(v - t[i][q]) > .01 * abs(complex(t[i]['chi_re'], t[i]['chi_im'])):
                print('   rough', q, t[i]['omega'], t[i][q], '%.6f' % v, t[i]['leg'])
    rows += t
with open(O, 'w', newline='') as f:
    w = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
    w.writeheader()
    for r in rows:
        w.writerow({a: '%.8g' % b if isinstance(b, float) else b for a, b in r.items()})
