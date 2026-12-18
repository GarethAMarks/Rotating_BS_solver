"""Trace the fundamental k=0 (quasi-radial) mode chi along a family of rotating BS backgrounds.

usage: trace.py fam m pot lam sig dir1 dir2 ...   (dirs ordered from the stable end, omega decreasing)
env: NS NTH RMAX BSTR NEV OUTALL OUTF
Every eigenvalue found goes to OUTALL; the picked fundamental (smallest |chi| real or imaginary mode
with gauge violation < GVMAX, continued in chi^2 from the previous points) goes to OUTF. Resumable.
"""
import sys, os, re, numpy as np
sys.path.insert(0, '/home/user/rotating_bs_solver/tools')
from rot_modes import *

fam, m, pot, lam, sg = sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
dirs = sys.argv[6:]
Ns, Nth = int(os.environ.get('NS', '160')), int(os.environ.get('NTH', '24'))
R, b = float(os.environ.get('RMAX', '60' if pot == 'solitonic' else '150')), float(os.environ.get('BSTR', '2.5' if pot == 'solitonic' else '4'))
# Solitonic (thin-wall, compact) stars: 6th-order differences resolve the wall, and a gauge source plus
# constraint damping push the many near-real gauge / constraint-violating modes off the real axis
# (physical chi does not depend on GSRC; see notes, section on solitonic stars).
ORD = int(os.environ.get('ORD', '6' if pot == 'solitonic' else '4'))
GSRC = float(os.environ.get('GSRC', '0.05' if pot == 'solitonic' else '0'))
DAMP = float(os.environ.get('DAMP', '0.5' if pot == 'solitonic' else '0'))
NEV = int(os.environ.get('NEV', '10'))
GVMAX = float(os.environ.get('GVMAX', '2e-3'))
D = '/mnt/project-files/quasi_radial_modes/data/raw/'
OUTALL = os.environ.get('OUTALL', '/home/user/work/lin/out/%s_all.txt' % fam)
OUTF = os.environ.get('OUTF', '/home/user/work/lin/out/%s_fund.txt' % fam)

def omega_of(d):
    p = os.path.join(d, 'rotating_bs.par')
    for line in open(p):
        mm = re.match(r'\s*rot_omega_stop\s*=\s*([0-9.eE+-]+)', line)
        if mm: return float(mm.group(1))
    return float(re.search(r'_w([0-9.]+)', d).group(1))

# history from earlier runs (resume)
hist = []
if os.path.exists(OUTF):
    for line in open(OUTF):
        t = line.split()
        if line.startswith('#') or len(t) < 9 or t[0] != fam: continue
        if t[3] == 'NONE': hist.append((float(t[2]), None)); continue
        hist.append((float(t[2]), complex(float(t[3]), float(t[4]))))
done = {w for w, _ in hist}

def predict():
    pts = [(w, c) for w, c in hist if c is not None]
    if not pts: return None
    if len(pts) == 1: return pts[-1][1]
    (w1, c1), (w2, c2) = pts[-2], pts[-1]
    return (c1, c2, w1, w2)

def is_pure(s):
    return abs(s.imag) < 0.05 * abs(s.real) + 2e-5 or abs(s.real) < 0.05 * abs(s.imag) + 2e-5

fa = open(OUTALL, 'a'); ff = open(OUTF, 'a')
G = Grid(Ns=Ns, Nth=Nth, R=R, b=b, order=ORD)
for d in dirs:
    w = omega_of(d)
    if any(abs(w - x) < 1e-9 for x in done): continue
    path = os.path.join(d, 'bs2d.dat')
    if not os.path.exists(path):
        print('missing', path); continue
    P = Problem(path, G, potential=pot, lam=lam, sigma_sol=sg)
    P.build(reduced=True, phase_fix=True, damp=DAMP, gsrc=GSRC)
    A0, A1, A2 = P.matrices(); n = G.n
    fa.write('# %s m%d %s lam %g sig %g w %.6f Ns%d Nth%d R%g b%g ord%d gsrc%g damp%g bg KG residual %s\n' % (fam, m, pot, lam, sg, w, Ns, Nth, R, b, ORD, GSRC, DAMP, P.phase_residual))
    pr = predict()
    if pr is None:
        targets = [0.005, 0.02, 0.05, 0.1, 0.003j, 0.01j]
        pred = None
    else:
        if isinstance(pr, tuple):
            c1, c2, w1, w2 = pr
            x2 = c1 * c1 + (c2 * c2 - c1 * c1) * (w - w1) / (w2 - w1)
        else:
            x2 = pr * pr
        x2 = x2.real
        pred = np.sqrt(complex(x2)) if x2 >= 0 else 1j * np.sqrt(-x2)
        if abs(pred) < 1e-3: pred = 1e-3 * (1 if x2 >= 0 else 1j)
        targets = [pred]
    cands = []; seen = []
    def run(t):
        sig, vec = qep_eigs(A0, A1, A2, t, k=NEV, maxiter=3000)
        for s, v in zip(sig, vec.T):
            if any(abs(s - x) < 1e-8 for x in seen): continue
            seen.append(s)
            gv = gauge_violation(P, v, s, rmax=30)
            amp = np.linalg.norm(v[UA * n:(UB + 1) * n]) / np.linalg.norm(v)
            fa.write('%s m%d w %.6f target %s chi %+.6f %+.6fi gv %.1e dphi %.1e\n' % (fam, m, w, t, s.real, s.imag, gv, amp))
            if gv < GVMAX and is_pure(s) and abs(s) > 3e-4 and abs(s) < 0.95 * (1 - w) and (s.real >= -1e-6 or abs(s.real) < 0.05 * abs(s.imag) + 2e-5):
                cands.append((s, gv))
        fa.flush()
    for t in targets: run(t)
    def pick():
        if not cands: return None
        if pred is None: return min(cands, key=lambda c: abs(c[0]))
        # closest in chi^2 to the prediction, but must be within a factor
        best = min(cands, key=lambda c: abs(c[0] ** 2 - pred ** 2))
        if abs(best[0] ** 2 - pred ** 2) < 0.5 * abs(pred) ** 2 + 2e-5: return best
        return None
    ch = pick()
    if ch is None and pred is not None:
        for t in [0.005, 0.02, 0.05, 0.003j, 0.01j]: run(t)
        ch = pick() or (min(cands, key=lambda c: abs(c[0])) if cands else None)
        tag = 'jump'
    else:
        tag = 'cont' if pred is not None else 'first'
    if ch is None:
        ff.write('%s m%d %.6f NONE 0 0 0 0 none\n' % (fam, m, w)); hist.append((w, None))
    else:
        s, gv = ch
        ff.write('%s m%d %.6f %+.6f %+.6f chi2 %+.4e gv %.1e %s Ns%d Nth%d\n' % (fam, m, w, s.real, s.imag, (s * s).real, gv, tag, Ns, Nth))
        hist.append((w, s))
    ff.flush()
    print(fam, w, ch, flush=True)
    del P, A0, A1, A2
