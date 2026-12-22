"""Assemble the lowest one-theta-node (quadrupole-like) k=0 mode of the mini m=1 family, the partner of the first
overtone at the avoided crossing near omega .81.

usage: assemble_quad.py FUND_CSV OVERTONE_CSV OUT_CSV
(prediction: linear extrapolation in omega of the last two values when they are on neighbouring stars, otherwise
the last ratio to the overtone times the overtone at the next star)
Modes come from the ot_track.py lists (out/*.txt): before the crossing from the overtone runs (ang = 1 modes in the
window around the overtone), after it from the dedicated runs Q1/Q2 (ANG=1). Along the family order (up leg from the
Newtonian end, then down leg) the mode is followed by continuity: real, gv < 1e-3, one angular node, nearest to the
prediction (within 6%). Radial node counts are recorded, not required (the mode
has 1 radial node at the diffuse end and gains a second near omega .856). chi^2 Richardson (6th order) as for the
overtone; err = max(|chi2_hi - chi2_lo|/2, |Im chi2_hi|, 1e-5 chi2).
"""
import glob, re, csv, sys
OUT = '/home/user/work/m1ot/out'
pat = re.compile(r'chi ([+-][0-9.]+) ([+-][0-9.]+)i gv ([0-9.e+-]+) na (\d+) nb (\d+) ang (\d+) rpeak ([0-9.]+)')
SET = {'Q3': 'Nth12 R40 b6 gsrc .05 damp .5', 'Q1': 'Nth12 R100 b4 gsrc .05 damp .5', 'Q2': 'Nth12 R40 b6 gsrc .05 damp .5', 'S1': 'Nth10 R150-400 b4 no gsrc',
       'S1b': 'Nth10 R1000 b4 no gsrc', 'S1c': 'Nth10 R1000 b4 no gsrc', 'S2': 'Nth10 R150-400 b4 no gsrc',
       'S3': 'Nth10 R150 b4 no gsrc', 'S7': 'Nth12 R100 b4 gsrc .05 damp .5', 'S4': 'Nth12 R100 b4 gsrc .05 damp .5'}
PRI = ['Q3', 'Q2', 'Q1', 'S1c', 'S1b', 'S7', 'S4', 'S1', 'S2', 'S3']
files = {}
for fn in glob.glob(OUT + '/*_ot*.txt'):
    m = re.search(r'(up|down)_(\d+)_Ns(\d+)_ot(\w+)\.txt', fn)
    if m and m[4] in SET and 'DONE' in open(fn).read():
        files.setdefault((m[1], int(m[2])), {}).setdefault(m[4], {})[int(m[3])] = fn


def modes(fn):
    w = float(re.search(r'omega ([0-9.]+)', open(fn).readline())[1]); out = []
    for l in open(fn):
        q = pat.search(l)
        if q and int(q[6]) == 1 and float(q[3]) < 1e-3 and abs(float(q[2])) < 0.05 * float(q[1]):
            out.append((complex(float(q[1]), float(q[2])), float(q[3]), int(q[4]), int(q[5]), float(q[7])))
    return w, out


OT = {(r['leg'], int(r['profile'])): float(r['chi_re']) for r in csv.DictReader(open(sys.argv[2]))}
ratio = None; pos = []; ws = []
order = [('up', i) for i in range(35, 0, -1)] + [('down', i) for i in range(1, 104)]
vals = []; rows = []
for key in order:
    if key not in files: continue
    if key not in OT: continue
    n = order.index(key); wk = float(re.search(r'omega ([0-9.]+)', open(next(iter(next(iter(files[key].values())).values()))).readline())[1])
    if len(vals) >= 2 and n - pos[-1] <= 2 and pos[-1] - pos[-2] == 1 and abs(wk - ws[-1]) < 2.5 * abs(ws[-1] - ws[-2]):
        pred = vals[-1] + (vals[-1] - vals[-2]) * (wk - ws[-1]) / (ws[-1] - ws[-2])
    else:
        pred = None if not vals else ratio * OT[key]
    best = None
    for S in PRI:
        if S not in files[key] or len(files[key][S]) < 2: continue
        lo, hi = sorted(files[key][S])[-2:]
        w, mh = modes(files[key][S][hi]); _, ml = modes(files[key][S][lo])
        if not mh: continue
        c = min(mh, key=lambda x: abs(x[0].real - pred)) if vals else min(mh, key=lambda x: x[0].real)
        if vals and abs(c[0].real / pred - 1) > 0.06: continue
        cl = [x for x in ml if abs(x[0].real / c[0].real - 1) < 5e-3]
        if not cl: continue
        cl = min(cl, key=lambda x: abs(x[0].real - c[0].real))
        x2h, x2l = (c[0] ** 2).real, (cl[0] ** 2).real
        x2 = x2h + (x2h - x2l) / ((hi / lo) ** 6 - 1)
        best = dict(leg=key[0], profile=key[1], omega=w, chi2=x2, err=max(abs(x2h - x2l) / 2, abs((c[0] ** 2).imag), 1e-5 * x2),
                    chi_re=x2 ** 0.5, chi_im=c[0].imag, Nlo=lo, Nhi=hi, gv=c[1], na=c[2], nb=c[3], rpeak=c[4],
                    settings='Ns%d/%d ord6 ' % (lo, hi) + SET[S])
        break
    if best is None:
        print('no pick', key, '%.5f' % pred); continue
    vals.append(best['chi_re']); rows.append(best); ratio = best['chi_re'] / OT[key]; pos.append(n); ws.append(best['omega'])

if __name__ == '__main__':
    F = {(r['leg'], int(r['profile'])): r for r in csv.DictReader(open(sys.argv[1]))}
    keys = ['leg', 'profile', 'omega', 'phi_max', 'M']
    with open(sys.argv[3], 'w', newline='') as f:
        wr = csv.writer(f); wr.writerow(keys + ['chi2', 'chi2_err', 'chi_re', 'chi_im', 'Ns_lo', 'Ns_hi', 'gv', 'na', 'nb', 'rpeak', 'settings'])
        for r in rows:
            s = F[(r['leg'], r['profile'])]
            wr.writerow([s[k] for k in keys] + ['%.10g' % r['chi2'], '%.2g' % r['err'], '%.8f' % r['chi_re'], '%.2g' % (r['chi_im'] + 0.0),
                                                r['Nlo'], r['Nhi'], '%.2g' % r['gv'], r['na'], r['nb'], '%.2f' % r['rpeak'], r['settings']])
    print(len(rows), 'stars ->', sys.argv[3])
