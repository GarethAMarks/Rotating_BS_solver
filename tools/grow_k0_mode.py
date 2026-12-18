"""Track the oscillatory growing k=0 mode (light-ring / ergoregion instability) along a family.

usage: grow.py fam m pot lam sig dir1 dir2 ...  (dirs ordered from the MOST compact star, omega increasing)
Constraint damping DAMP (default 0.2) removes constraint-violating growing modes. At the first star a broad
search (targets TGTS) picks the growing mode with the largest Im chi and small gauge violation; later stars
continue it (linear extrapolation in chi). Stops after the mode is damped (Im chi < -STOPIM) at 2 stars.
env: NS NTH RMAX BSTR NEV DAMP OUTALL OUTF
"""
import sys, os, re, numpy as np
sys.path.insert(0, '/home/user/rotating_bs_solver/tools')
from rot_modes import *

fam, m, pot, lam, sg = sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
dirs = sys.argv[6:]
Ns, Nth = int(os.environ.get('NS', '160')), int(os.environ.get('NTH', '32'))
R, b = float(os.environ.get('RMAX', '100' if pot == 'solitonic' else '150')), float(os.environ.get('BSTR', '3.6' if pot == 'solitonic' else '4'))
NEV = int(os.environ.get('NEV', '10'))
DAMP = float(os.environ.get('DAMP', '0.2'))
GVMAX = float(os.environ.get('GVMAX', '1e-3'))
STOPIM = float(os.environ.get('STOPIM', '3e-4'))
TGTS = [complex(x) for x in os.environ.get('TGTS', '0.03+0.01j,0.06+0.01j,0.09+0.01j,0.12+0.01j').split(',')]
D = '/mnt/project-files/quasi_radial_modes/data/raw/'
OUTALL = os.environ.get('OUTALL', '/home/user/work/lin/out/%s_grow_all.txt' % fam)
OUTF = os.environ.get('OUTF', '/home/user/work/lin/out/%s_grow.txt' % fam)

def omega_of(d):
    for line in open(os.path.join(d, 'rotating_bs.par')):
        mm = re.match(r'\s*rot_omega_stop\s*=\s*([0-9.eE+-]+)', line)
        if mm: return float(mm.group(1))
    return float(re.search(r'_w([0-9.]+)', d).group(1))

hist = []
if os.path.exists(OUTF):
    for line in open(OUTF):
        t = line.split()
        if line.startswith('#') or len(t) < 6 or t[0] != fam: continue
        hist.append((float(t[2]), None if t[3] == 'NONE' else complex(float(t[3]), float(t[4]))))
done = {w for w, _ in hist}
nstop = sum(1 for w, c in hist if c is not None and c.imag < -STOPIM)

fa = open(OUTALL, 'a'); ff = open(OUTF, 'a')
G = Grid(Ns=Ns, Nth=Nth, R=R, b=b, order=4)
for d in dirs:
    if nstop >= 2: break
    w = omega_of(d)
    if any(abs(w - x) < 1e-9 for x in done): continue
    if not os.path.exists(os.path.join(d, 'bs2d.dat')): print('missing', d); continue
    P = Problem(os.path.join(d, 'bs2d.dat'), G, potential=pot, lam=lam, sigma_sol=sg)
    P.build(reduced=True, phase_fix=True, damp=DAMP)
    A0, A1, A2 = P.matrices(); n = G.n
    fa.write('# %s m%d %s w %.6f damp %g Ns%d Nth%d R%g b%g bg KG residual %s\n' % (fam, m, pot, w, DAMP, Ns, Nth, R, b, P.phase_residual))
    pts = [(x, c) for x, c in hist if c is not None]
    if not pts:
        pred = None; targets = TGTS
    elif len(pts) == 1:
        pred = pts[-1][1]; targets = [pred]
    else:
        (w1, c1), (w2, c2) = pts[-2], pts[-1]
        pred = c2 + (c2 - c1) * (w - w2) / (w2 - w1); targets = [pred]
    cands = []
    def run(t):
        sig, vec = qep_eigs(A0, A1, A2, t, k=NEV, maxiter=3000)
        for s, v in zip(sig, vec.T):
            gv = gauge_violation(P, v, s, rmax=30)
            fa.write('%s m%d w %.6f damp %g target %s chi %+.6f %+.6fi gv %.1e\n' % (fam, m, w, DAMP, t, s.real, s.imag, gv))
            if gv < GVMAX and s.real > 5e-3: cands.append(s)
        fa.flush()
    for t in targets: run(t)
    if pred is None:
        grow = [c for c in cands if c.imag > STOPIM]
        ch = max(grow, key=lambda c: c.imag) if grow else None
    else:
        near = [c for c in cands if abs(c - pred) < 0.3 * abs(pred) + 2e-3]
        ch = min(near, key=lambda c: abs(c - pred)) if near else None
    if ch is None:
        ff.write('%s m%d %.6f NONE 0 damp %g\n' % (fam, m, w, DAMP)); hist.append((w, None))
        if pred is not None: break
    else:
        ff.write('%s m%d %.6f %+.6f %+.6f damp %g Ns%d Nth%d\n' % (fam, m, w, ch.real, ch.imag, DAMP, Ns, Nth))
        hist.append((w, ch))
        if ch.imag < -STOPIM: nstop += 1
    ff.flush(); print(fam, w, ch, flush=True)
    del P, A0, A1, A2
