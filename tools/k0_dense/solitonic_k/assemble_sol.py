"""Solitonic k != 0 branches: st.py output -> one table.   usage: assemble_sol.py WORKDIR OUT.csv
Zones overlap in one star; the relative difference there is printed and the value of the finer (lower) zone is kept.
A row belongs to branch 'slow' once Im chi has fallen below 1e-3 at the low-omega end, 'main' before."""
import csv, glob, json, re, sys
W, O = sys.argv[1:3]
rows = []
for m in (1, 2, 3, 4):
    J = json.load(open('%s/sol/s%d.json' % (W, m)))
    for k in range(1, 12):
        T, worst = {}, (0, 0)
        L = []
        for fn in glob.glob('%s/modes/s%dk%d_*.csv' % (W, m, k)) + (glob.glob('%s/modes/x1k%d_*.csv' % (W, k)) if m == 1 else []):
            if '_part' in fn:
                continue
            z = int(re.search(r'(\d)\.csv', fn)[1])
            L += [(z + (10 if '/x' in fn else 0), fn, r) for r in csv.DictReader(open(fn))]
        for z, fn, r in sorted(L, key=lambda t: t[0]):
            c = complex(float(r['chi_re']), float(r['chi_im'])); w = float(r['omega'])
            if m == 1 and k == 2 and w < .53 and z < 10:
                continue                                 # near box: leaves the growing branch below omega = .49
            if z == 5 and k == 2 and (m == 4 or m == 3 and w < .49):
                continue                                 # LMAX 34-36 too low there (m = 4, k = 2: rate 50% off at omega = .45), replaced by zone 6 (LMAX 46)
            if m == 4 and k == 2 and .57 < w < .6999 and z < 6:
                continue                                 # LMAX 34 is up to 27% off in the rate around its minimum
            if c.imag < 1e-5 or .75 < w < .99 and c.imag < 1e-4:
                continue                                 # damped or unresolved
            o = T.get(r['background'])
            if o:
                worst = max(worst, (abs(c - complex(o['chi_re'], o['chi_im'])) / abs(c), w))
            T[r['background']] = dict(m=m, k=k, branch='slow' if w < .75 and c.imag < 1e-3 else 'main', omega=w, chi_re=c.real, chi_im=c.imag, gauge_viol=r['gauge_viol'], overlap=r['overlap'],
                                     Ns=r['Ns'], Nth=r['Nth'], R=r['R'], b=r['b'], zone=z, profile=r['background'])
        t = sorted(T.values(), key=lambda r: -r['omega'])
        if not t:
            continue
        gaps = [(round(a['omega'], 3), round(b['omega'], 3)) for a, b in zip(t, t[1:]) if a['omega'] - b['omega'] > .035]
        print('m%dk%d %3d stars omega %.4f to %.4f  zones differ by <= %.1e at %.3f  max Im %.5f at %.3f' % ((m, k, len(t), t[0]['omega'], t[-1]['omega']) + worst + max((r['chi_im'], r['omega']) for r in t)),
              'gv<=%.1e' % max(float(r['gauge_viol']) for r in t), 'gaps', gaps)
        for i in range(2, len(t) - 2):                   # smoothness against the cubic through four neighbours
            x = [t[i + j]['omega'] for j in (-2, -1, 1, 2)]
            for q in ('chi_re', 'chi_im'):
                v = 0
                for a in range(4):
                    p = t[i + (-2, -1, 1, 2)[a]][q]
                    for c in range(4):
                        if c != a:
                            p *= (t[i]['omega'] - x[c]) / (x[a] - x[c])
                    v += p
                if abs(v - t[i][q]) > .03 * abs(complex(t[i]['chi_re'], t[i]['chi_im'])):
                    print('   rough', q, t[i]['omega'], '%.6f' % t[i][q], '%.6f' % v)
        rows += t
with open(O, 'w', newline='') as f:
    w = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
    w.writeheader()
    for r in rows:
        w.writerow({a: '%.8g' % b if isinstance(b, float) else b for a, b in r.items()})
