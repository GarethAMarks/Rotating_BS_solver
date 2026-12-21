"""Broad search for growing modes in azimuthal sectors k (env KLIST, default 1,3,4) at given stars.
usage: kscan.py fam m pot lam sig dir...   writes out/ks_<fam>_k<k>_w<w>.txt (all modes, gauge violation, DONE marker)."""
import sys, os, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rot_modes import *
fam, m, pot, lam, sg = sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
Ns, Nth = int(os.environ.get('NS', '160')), int(os.environ.get('NTH', '24'))
KL = [int(x) for x in os.environ.get('KLIST', '1,3,4').split(',')]
G = Grid(Ns=Ns, Nth=Nth, R=150., b=4., order=4)
BASE = [-0.005+0.005j, -0.015+0.01j, -0.03+0.015j, -0.06+0.02j, -0.1+0.025j, -0.15+0.03j, 0.02+0.01j, 0.05+0.01j]
for d in sys.argv[6:]:
    w = float(re.search(r'_w([0-9.]+)$', d.rstrip('/')).group(1))
    for k in KL:
        out = os.path.join(os.environ.get('OUTDIR', '.'), 'ks_%s_k%d_w%.3f.txt') % (fam, k, w)
        if os.path.exists(out) and 'DONE' in open(out).read(): continue
        P = Problem(os.path.join(d, 'bs2d.dat'), G, kaz=k, eq_sector=1, potential=pot, lam=lam, sigma_sol=sg)
        P.build(reduced=True, damp=0.0); A0, A1, A2 = P.matrices()
        sc = k / 2.0
        with open(out, 'w') as f:
            f.write('# %s m%d w %.4f k %d Ns%d Nth%d\n' % (fam, m, w, k, Ns, Nth))
            for t in BASE:
                t = complex(t.real * sc, t.imag)
                sig, vec = qep_eigs(A0, A1, A2, t, k=16, maxiter=int(os.environ.get('MAXIT', '60')))
                for s, v in zip(sig, vec.T):
                    f.write('%s m%d k%d w %.6f target %s chi %+.6f %+.6fi gv %.1e\n' % (fam, m, k, w, t, s.real, s.imag, gauge_violation(P, v, s, rmax=30)))
                f.flush()
            f.write('DONE\n')
        print(fam, w, k, 'done', flush=True)
        del P, A0, A1, A2
