"""Eigen-solve intermediate-omega stars at k=2 track jumps. usage: bridge.py fam m pot lam sig dir...
Targets per star from bridge_targets.txt lines 'fam w re im'. Writes out/br_<fam>_w<w>.txt (all modes with gauge violation)."""
import sys, os, re
sys.path.insert(0, '/home/user/rotating_bs_solver/tools')
from rot_modes import *
fam, m, pot, lam, sg = sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
Ns, Nth = int(os.environ.get('NS', '160')), int(os.environ.get('NTH', '24'))
G = Grid(Ns=Ns, Nth=Nth, R=150., b=4., order=4)
T = {}
for l in open('/home/user/work/lin/bridge_targets.txt'):
    t = l.split()
    if t[0] == fam: T.setdefault(round(float(t[1]), 6), []).append(complex(float(t[2]), float(t[3])))
for d in sys.argv[6:]:
    w = float(re.search(r'_w([0-9.]+)$', d.rstrip('/')).group(1))
    out = '/home/user/work/lin/out/br_%s_w%.3f.txt' % (fam, w)
    if os.path.exists(out) and 'DONE' in open(out).read(): continue
    P = Problem(os.path.join(d, 'bs2d.dat'), G, kaz=2, eq_sector=1, potential=pot, lam=lam, sigma_sol=sg)
    P.build(reduced=True, damp=float(os.environ.get('DAMP', '0'))); A0, A1, A2 = P.matrices()
    with open(out, 'w') as f:
        f.write('# %s m%d w %.4f Ns%d Nth%d\n' % (fam, m, w, Ns, Nth))
        for t in T[round(w, 6)]:
            sig, vec = qep_eigs(A0, A1, A2, t, k=12, maxiter=60)
            for s, v in zip(sig, vec.T):
                f.write('%s m%d w %.6f target %s chi %+.6f %+.6fi gv %.1e\n' % (fam, m, w, t, s.real, s.imag, gauge_violation(P, v, s, rmax=30)))
            f.flush()
        f.write('DONE\n')
    print(fam, w, 'done', flush=True)
    del P, A0, A1, A2
