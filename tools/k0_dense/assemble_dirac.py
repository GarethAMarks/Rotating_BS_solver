"""Dirac m = 3/2-11/2: all traces of traceD.py / fillD.py -> one table.   usage: assemble_dirac.py WORKDIR OUT.csv D [D ...]   (D = 2m)
Reads modes/DD_BRANCH_LETTER.csv and families2d.dat of the legs seg/DD_up, seg/DD_dn and seg/D3_mx (star 1 of both is omega = 0.70). Rows are ordered along the
family by `s` (star number, negative on the diffuse leg), because omega turns for m = 3/2. Where several grids solved a star the later letter
(finer radial grid) wins on the compact leg and the earlier one on the diffuse leg. In the runs k2b is the k = 2 mode with the larger Re chi at
omega = 0.70; the table calls that one k2a, as for Proca. WORKDIR/dropD.txt (optional): "RUN STAR" or "RUN >STAR" lines to leave out."""
import csv, glob, os, re, sys
import numpy as np
W, OUT, MS = sys.argv[1], sys.argv[2], sys.argv[3:]
FAM, DROP = {}, [l.split() for l in open(W + '/dropD.txt') if l.strip()] if os.path.exists(W + '/dropD.txt') else []
SWAP = {'k2a': 'k2b', 'k2b': 'k2a'}


def star(f):
    d = os.path.join(os.path.dirname(f), '..', 'families2d.dat')
    if d not in FAM:
        FAM[d] = [[float(x) for x in l.split()[:13]] for l in open(d) if l[0] != '#' and l.strip()]
    h = open(f).readline(); w = float(re.search(r' omega=([0-9.eE+-]+)', h).group(1))
    n = int(f[-9:-4])
    r = min(FAM[d], key=lambda r: abs(r[1] - w) + 1e-9 * abs(FAM[d].index(r) + 1 - n))
    assert abs(r[1] - w) < 1e-6, (f, w, r[1])
    return w, r[2], r[4], abs(r[6])


def between(m, bg):
    """Fractional star number on the compact leg of a star of the extra leg seg/DD_mx, from phi_max (monotonic there)."""
    if m not in LEG:
        LEG[m] = sorted((star(f)[1], int(f[-9:-4])) for f in glob.glob('%s/seg/D%s_dn/profiles/bs2d_*.dat' % (W, m)))
    return round(float(np.interp(star('%s/seg/%s' % (W, bg))[1], *zip(*LEG[m]))), 3)


LEG = {}
dropped = lambda run, n: any(d[0] == run and (int(d[1][1:]) < n if d[1][0] == '>' else int(d[1]) == n) for d in DROP)
K0CUT = {'5': 77, '7': 63, '9': 49, '11': 43}          # last compact star where two k = 0 grids agree (5, 7) or the gauge violation stays below 7e-4 (9, 11)
rows = []


def cut(R, m):
    """End each compact leg where the branch is lost: overlap below 0.9 together with a gauge violation above 1e-3, or a violation above 3e-3
    (m = 3/2, whose deep stars were solved on finer grids: overlap below 0.9 with a violation above 2e-3).
    For m >= 5/2 also where the falling growth rate turns up again near the end: there it depends on the grid."""
    out = []
    for br in sorted({r['branch'] for r in R}):
        low = 9.
        for r in [r for r in R if r['branch'] == br]:
            g, o = float(r['gauge_viol']), float(r['overlap'] if r['overlap'] not in ('', 'nan') else 1)
            low = min(low, r['chi_im']) if r['s'] > 45 else 9.
            if r['s'] > 30 and (br != 'k0' and m != '3' and r['chi_im'] > 1.12 * low + 1e-4 or br == 'k0' and r['s'] > K0CUT.get(m, 999) or br != 'k0' and (g > 3e-3 or o < .9 and g > (2e-3 if m == '3' else 1e-3))):
                print('%s/2 %s cut at star %d, omega %.4f' % (m, br, r['s'], r['omega'])); break
            out.append(r)
    return out


for m in MS:
    S = {}
    for L in 'mneuvwzyxdcba':
        for fn in sorted(glob.glob('%s/modes/D%s_k*_%s.csv' % (W, m, L))):
            run = os.path.basename(fn)[:-4]; br = run.split('_')[1]
            for r in csv.DictReader(open(fn)):
                n = int(r['background'][-9:-4]); s = -n if '_up/' in r['background'] else n
                if s == -1:
                    s = 1          # the same star
                if '_mx/' in r['background']:
                    s = between(m, r['background'])          # extra stars between those of the compact leg
                if (br, s) in S or dropped(run, n) or r['flag'] not in ('ok', 'start'):
                    continue
                w, p, M, J = star('%s/seg/%s' % (W, r['background']))
                z = complex(float(r['chi_re']), float(r['chi_im']))
                if br == 'k0' and abs(z.real) < .2 * abs(z.imag):
                    z = 1j * abs(z.imag)          # chi^2 < 0: chi and -chi are both modes
                S[br, s] = dict(m='%s/2' % m, k=br[1], branch=SWAP.get(br, br), s=s, omega=w, phi_max=p, M=M, J=J, chi_re=z.real, chi_im=z.imag,
                                gauge_viol=r['gauge_viol'], overlap=r['overlap'], run=run, Ns=r['Ns'], Nth=r['Nth'], R=r['R'], b=r['b'],
                                order_fd=r['order'], damp=r['damp'], profile=r['background'])
    R = sorted(S.values(), key=lambda r: (r['branch'], r['s']))
    R = cut(R, m)
    rows += R
    for br in sorted({r['branch'] for r in R}):
        Q = [r for r in R if r['branch'] == br]
        w, z = np.array([r['omega'] for r in Q]), np.array([r['chi_re'] + 1j * r['chi_im'] for r in Q])
        x = np.array([r['s'] - (r['s'] > 0) for r in Q], float)
        j = z.imag.argmax(); g = [i for i in range(len(Q)) if z[i].imag > 2e-5]
        print('%s/2 %-3s %3d stars %.4f-%.4f  max|Re| %.4f  max Im %.4f at %.3f  last %.5f%+.5fi  growth range %s  max gv %.1e' % (
            m, br, len(Q), w[0], w[-1], abs(z.real).max(), z.imag[j], w[j], z[-1].real, z[-1].imag, '%.4f-%.4f' % (w[g[0]], w[g[-1]]) if g else '-',
            max(float(r['gauge_viol']) for r in Q)))
        for i in range(2, len(Q) - 2):             # smoothness: leave-one-out cubic in the star number
            I = [i - 2, i - 1, i + 1, i + 2]; y = z ** 2 if br == 'k0' else z
            v = sum(y[a] * np.prod([(x[i] - x[c]) / (x[a] - x[c]) for c in I if c != a]) for a in I)
            if abs(v - y[i]) > .006 * abs(y[i]) + 1e-5:
                print('   rough: s %d omega %.5f %s chi %.6f%+.6fi (interp %s)' % (Q[i]['s'], w[i], Q[i]['run'], z[i].real, z[i].imag, np.round(v ** .5 if br == 'k0' else v, 6)))
with open(OUT, 'w', newline='') as f:
    c = csv.DictWriter(f, list(rows[0]), lineterminator='\n'); c.writeheader()
    for r in rows:
        c.writerow({q: ('%.8g' % v if isinstance(v, float) else v) for q, v in r.items()})
