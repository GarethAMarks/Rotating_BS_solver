"""Assemble the first k=0 overtone of the mini m=1 family from ot_track.py output files.

chi2_err floor 1e-5 relative (background resolution, see k0_m1_highres).
Per star the first segment (priority order SEGS) holding a valid pick is used. A valid pick at the higher
resolution: real (|Im| < 5% Re), gv < 1e-3, no angular node, two radial nodes in both amplitude and phase
parts (na = nb = 2), closest to the tracker's prediction; matched at the lower resolution within 0.5%.
chi^2 is Richardson-extrapolated (6th order); err = max(|chi2_hi - chi2_lo|/2, |Im chi2_hi|).
Near the avoided crossing at omega ~ .81 the partner branch (the other real mode of the pair) is also written.
"""
import glob, re, sys, csv, os
import numpy as np
OUT = '/home/user/work/m1ot/out'
SEGS = ['S1c', 'S1b', 'S7', 'S10', 'S4', 'S5', 'S8', 'X5', 'S6', 'S6b', 'S1', 'S2', 'S3']
SETTINGS = {'S1': 'Nth10 R150-400 b4 no gsrc', 'S1b': 'Nth10 R1000 b4 no gsrc', 'S1c': 'Nth10 R1000 b4 no gsrc',
            'S2': 'Nth10 R150-400 b4 no gsrc', 'S3': 'Nth10 R150 b4 no gsrc',
            'S4': 'Nth12 R100 b4 gsrc .05 damp .5', 'S5': 'Nth12 R100 b4 gsrc .05 damp .5',
            'S6': 'Nth12 R60 b5 gsrc .05 damp .5', 'S6b': 'Nth12 R60 b5 gsrc .05 damp .5', 'S8': 'Nth12 R40 b6 gsrc .05 damp .5', 'S10': 'Nth12 R100 b4 gsrc .05 damp .5', 'X5': 'Nth12 R40 b6 gsrc .05 damp .5', 'S7': 'Nth12 R100 b4 gsrc .05 damp .5'}
pat = re.compile(r'chi ([+-][0-9.]+) ([+-][0-9.]+)i gv ([0-9.e+-]+) na (\d+) nb (\d+) ang (\d+) rpeak ([0-9.]+)')


def read(fn):
    h = open(fn).readline(); rows = []
    for l in open(fn):
        m = pat.search(l)
        if m:
            c = complex(float(m[1]), float(m[2])); rows.append((c, float(m[3]), int(m[4]), int(m[5]), int(m[6]), float(m[7])))
    w = float(re.search(r'omega ([0-9.]+)', h)[1]); pred = float(re.search(r'pred ([0-9.]+)', h)[1])
    return w, pred, rows


def valid(r):
    c, gv, na, nb, ang, rp = r
    return abs(c.imag) < 0.05 * c.real and gv < 1e-3 and ang == 0 and na == 2 and nb == 2


stars = {}
for fn in glob.glob(OUT + '/*_ot*.txt'):
    m = re.search(r'(up|down|dense)_(\d+)_Ns(\d+)_ot(\w+)\.txt', fn)
    stars.setdefault((m[1], int(m[2])), {}).setdefault(m[4], {})[int(m[3])] = fn

res = []; overl = []
for (leg, idx), segs in sorted(stars.items()):
    found = []
    for S in SEGS:
        if S not in segs or len(segs[S]) < 2: continue
        Nlo, Nhi = sorted(segs[S])[:2] if len(segs[S]) == 2 else sorted(segs[S])[-2:]
        w, pred, rh = read(segs[S][Nhi]); _, _, rl = read(segs[S][Nlo])
        cand = [r for r in rh if valid(r)]
        if not cand: continue
        ph = min(cand, key=lambda r: abs(r[0].real - pred))
        lo = [r for r in rl if abs(r[0].imag) < .05 * r[0].real and abs(r[0].real / ph[0].real - 1) < 5e-3 and r[4] == 0]
        if not lo: continue
        pl = min(lo, key=lambda r: abs(r[0].real - ph[0].real))
        x2h, x2l = (ph[0] ** 2).real, (pl[0] ** 2).real
        x2 = x2h + (x2h - x2l) / ((Nhi / Nlo) ** 6 - 1)
        err = max(abs(x2h - x2l) / 2, abs((ph[0] ** 2).imag))
        found.append(dict(leg=leg, profile=idx, omega=w, chi2=x2, chi2_err=err, chi_re=np.sqrt(x2), chi_im_hi=ph[0].imag,
                          chi2_Nlo=x2l, chi2_Nhi=x2h, Ns_lo=Nlo, Ns_hi=Nhi, gv=ph[1], na=ph[2], nb=ph[3], rpeak=ph[5],
                          segment=S, settings='Ns%d/%d ord6 ' % (Nlo, Nhi) + SETTINGS[S]))
    if not found: print('NO PICK', leg, idx, list(segs)); continue
    res.append(found[0])
    for f in found[1:]:
        overl.append((leg, idx, found[0]['segment'], f['segment'], found[0]['chi_re'], f['chi_re']))

# partner branch near the avoided crossing (down 21-34)
partner = []
for r in res:
    if r['leg'] != 'down' or not 21 <= r['profile'] <= 34: continue
    S = r['segment']; fn = stars[('down', r['profile'])][S][r['Ns_hi']]
    _, _, rh = read(fn); x = r['chi_re']
    cand = [q for q in rh if abs(q[0].imag) < 1e-3 and q[1] < 1e-3 and 0.003 < abs(q[0].real - x) < 0.01]
    cand = [q for q in cand if (q[0].real < x) == (r['profile'] <= 27)]
    if cand:
        q = min(cand, key=lambda q: abs(q[0].real - x))
        partner.append(dict(profile=r['profile'], omega=r['omega'], chi_re=q[0].real, chi_im=q[0].imag, na=q[2], nb=q[3], ang=q[4], Ns=r['Ns_hi']))

if __name__ == '__main__':
    from collections import Counter
    for fn, L in (('ot_assembled.csv', res), ('ot_partner.csv', partner)):
        with open('/home/user/work/m1ot/' + fn, 'w', newline='') as f:
            wr = csv.DictWriter(f, fieldnames=list(L[0])); wr.writeheader(); wr.writerows(L)
    print(len(res), 'stars;', dict(Counter(r['segment'] for r in res)))
    print('overlaps (leg idx segA segB chiA chiB):')
    for o in overl: print('  ', o, '%.1e' % (o[5] / o[4] - 1))
    for p in partner: print('  ', p)


def write_final(fund_csv, out_csv, partner_csv):
    """Join star properties from the fundamental table and write the final overtone and partner tables."""
    F = {(r['leg'], int(r['profile'])): r for r in csv.DictReader(open(fund_csv))}
    keys = ['leg', 'profile', 'omega', 'phi_max', 'M', 'Q', 'J', 'C', 'light_rings', 'ergoregion']
    cols = keys + ['chi2', 'chi2_err', 'chi_re', 'chi_im', 'chi2_Nlo', 'chi2_Nhi', 'Ns_lo', 'Ns_hi', 'gv', 'na', 'nb', 'rpeak', 'settings']
    order = sorted(res, key=lambda r: ({'up': 0, 'down': 1, 'dense': 2}[r['leg']], -r['profile'] if r['leg'] == 'up' else r['profile']))
    with open(out_csv, 'w', newline='') as f:
        wr = csv.writer(f); wr.writerow(cols)
        for r in order:
            s = F[(r['leg'], r['profile'])]
            row = [s[k] for k in keys] + ['%.10g' % r['chi2'], '%.2g' % max(r['chi2_err'], 1e-5 * r['chi2']), '%.8f' % r['chi_re'], '%.2g' % (r['chi_im_hi'] + 0.0),
                   '%.10g' % r['chi2_Nlo'], '%.10g' % r['chi2_Nhi'], r['Ns_lo'], r['Ns_hi'], '%.2g' % r['gv'], r['na'], r['nb'], '%.2f' % r['rpeak'], r['settings']]
            wr.writerow(row)
    with open(partner_csv, 'w', newline='') as f:
        wr = csv.writer(f); wr.writerow(['profile', 'omega', 'phi_max', 'M', 'chi_re', 'chi_im', 'na', 'nb', 'ang', 'Ns'])
        for p in partner:
            s = F[('down', p['profile'])]
            wr.writerow([p['profile'], s['omega'], s['phi_max'], s['M'], '%.8f' % p['chi_re'], '%.2g' % p['chi_im'], p['na'], p['nb'], p['ang'], p['Ns']])


if __name__ == '__main__' and len(sys.argv) == 4:
    write_final(*sys.argv[1:4]); print('wrote', sys.argv[2], sys.argv[3])
