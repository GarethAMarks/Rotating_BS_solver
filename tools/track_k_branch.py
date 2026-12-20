"""Track a growing non-axisymmetric mode in sector k (env KAZ, default 2) along a family. usage: bar.py fam m pot lam sig dir1 dir2 ... (omega decreasing)
First star: broad search, pick the clean mode (gauge violation < GVMAX) with the largest Im chi.
Later stars: target the linear extrapolation in omega; if nothing clean within tolerance, broad search again ('jump').
env: KAZ (2) NS NTH RMAX BSTR NEV DAMP TGTS"""
import sys, os, re, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rot_modes import *
fam, m, pot, lam, sg = sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
dirs = sys.argv[6:]
KAZ = int(os.environ.get('KAZ', '2'))
Ns, Nth = int(os.environ.get('NS', '160')), int(os.environ.get('NTH', '24'))
R, b = float(os.environ.get('RMAX', '150')), float(os.environ.get('BSTR', '4'))
NEV = int(os.environ.get('NEV', '12')); DAMP = float(os.environ.get('DAMP', '0'))
GVMAX = float(os.environ.get('GVMAX', '1e-3'))
_s = KAZ / 2.0  # default broad-search targets: real parts scale with k
TGTS = [complex(x) for x in os.environ['TGTS'].split(',')] if 'TGTS' in os.environ else [complex(r * _s, i) for r, i in [(-0.015, 0.008), (-0.04, 0.015), (-0.08, 0.02), (-0.12, 0.025), (-0.18, 0.03), (0.02, 0.01)]]
tag = '' if DAMP == 0 else '_d%g' % DAMP
OUTALL = os.environ.get('OUTDIR', '.') + '/%s_k%d%s_all.txt' % (fam, KAZ, tag)
OUTF = os.environ.get('OUTDIR', '.') + '/%s_k%d%s.txt' % (fam, KAZ, tag)
def omega_of(d):
    for line in open(os.path.join(d, 'rotating_bs.par')):
        mm = re.match(r'\s*rot_omega_stop\s*=\s*([0-9.eE+-]+)', line)
        if mm: return float(mm.group(1))
    return float(re.search(r'_w([0-9.]+)', d).group(1))
hist = []
if os.path.exists(OUTF):
    for line in open(OUTF):
        t = line.split()
        if len(t) > 4: hist.append((float(t[2]), None if t[3] == 'NONE' else complex(float(t[3]), float(t[4]))))
for sd in [x for x in os.environ.get('SEEDS_' + fam, '').split(';') if x] if not hist else []:
    a = sd.split(':'); hist.append((float(a[0]), complex(float(a[1]), float(a[2]))))  # seed points of a second branch (not written)
done = {w for w, _ in hist}
fa = open(OUTALL, 'a'); ff = open(OUTF, 'a')
G = Grid(Ns=Ns, Nth=Nth, R=R, b=b, order=4)
for d in dirs:
    w = omega_of(d)
    if any(abs(w - x) < 1e-9 for x in done) or not os.path.exists(os.path.join(d, 'bs2d.dat')): continue
    P = Problem(os.path.join(d, 'bs2d.dat'), G, kaz=KAZ, eq_sector=1, potential=pot, lam=lam, sigma_sol=sg)
    P.build(reduced=True, damp=DAMP)
    A0, A1, A2 = P.matrices(); n = G.n
    fa.write('# %s m%d %s w %.6f k %d damp %g Ns%d Nth%d R%g b%g\n' % (fam, m, pot, w, KAZ, DAMP, Ns, Nth, R, b))
    pts = [(x, c) for x, c in hist if c is not None]
    if not pts: pred = None
    elif len(pts) == 1: pred = pts[-1][1] * (1 + float(os.environ.get('GROW1', '12')) * (pts[-1][0] - w))  # one point: typical |chi| growth ~(1+12 dw)
    else:
        (w1, c1), (w2, c2) = pts[-2], pts[-1]; pred = c2 + (c2 - c1) * (w - w2) / (w2 - w1)
    cands = []
    def run(t):
        sig, vec = qep_eigs(A0, A1, A2, t, k=NEV, maxiter=int(os.environ.get('MAXIT', '400')))
        for s, v in zip(sig, vec.T):
            gv = gauge_violation(P, v, s, rmax=30)
            fa.write('%s m%d w %.6f target %s chi %+.6f %+.6fi gv %.1e\n' % (fam, m, w, t, s.real, s.imag, gv))
            if gv < GVMAX and abs(s) < 0.95 * (1 - w) + 0.3: cands.append(s)
        fa.flush()
    ch = None; how = 'first'
    if pred is not None:
        run(pred); how = 'cont'
        if not [c for c in cands if abs(c - pred) < 0.3 * abs(pred) + 3e-3 and c.imag > 2e-4]: run(pred * 1.3)
        near = [c for c in cands if abs(c - pred) < 0.3 * abs(pred) + 3e-3 and c.imag > 2e-4]
        ch = min(near, key=lambda c: abs(c - pred)) if near else None  # true continuation of a GROWING branch: nearest growing mode to the prediction (a branch that stabilises ends -> jump)
        if ch is not None and pts and abs(ch - pts[-1][1]) < 1e-4 * max(1.0, 100 * abs(w - pts[-1][0])): ch = None  # frozen in omega: box mode, search afresh
    if ch is None:
        for t in ([pred * 1.5, pred * 2.2] if pred is not None else []) + TGTS: run(t)
        grow = [c for c in cands if c.imag > 2e-4]
        if grow: ch = max(grow, key=lambda c: c.imag); how = 'jump' if pred is not None else 'first'
    if ch is None: ff.write('%s m%d %.6f NONE 0 k%d\n' % (fam, m, w, KAZ)); hist.append((w, None))
    else:
        dev = abs(ch - pred) / abs(pred) if pred is not None else 0.0
        ff.write('%s m%d %.6f %+.6f %+.6f k%d damp%g %s Ns%d Nth%d dev%.2f\n' % (fam, m, w, ch.real, ch.imag, KAZ, DAMP, how, Ns, Nth, dev)); hist.append((w, ch))
    ff.flush(); print(fam, w, ch, how, flush=True)
    del P, A0, A1, A2
