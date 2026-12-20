"""Re-solve one mode at another grid / damping / outer radius. usage: verify.py fam m pot lam sig dir ; env KAZ TGT NS NTH RMAX DAMP TAG"""
import sys, os, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rot_modes import *
fam, m, pot, lam, sg, d = sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
k = int(os.environ['KAZ']); t = complex(os.environ['TGT'])
Ns, Nth, R, dm = int(os.environ.get('NS', '160')), int(os.environ.get('NTH', '24')), float(os.environ.get('RMAX', '150')), float(os.environ.get('DAMP', '0'))
w = float(re.search(r'_w([0-9.]+)$', d.rstrip('/')).group(1))
G = Grid(Ns=Ns, Nth=Nth, R=R, b=4., order=4)
P = Problem(os.path.join(d, 'bs2d.dat'), G, kaz=k, eq_sector=1, potential=pot, lam=lam, sigma_sol=sg)
P.build(reduced=True, damp=dm); A0, A1, A2 = P.matrices()
sig, vec = qep_eigs(A0, A1, A2, t, k=8, maxiter=200)
with open(os.path.join(os.environ.get('OUTDIR', '.'), 'verify_%s.txt') % os.environ.get('TAG', 'x'), 'a') as f:
    for s, v in zip(sig, vec.T):
        f.write('%s m%d k%d w %.4f Ns%d Nth%d R%g damp%g target %s chi %+.6f %+.6fi gv %.1e\n' % (fam, m, k, w, Ns, Nth, R, dm, t, s.real, s.imag, gauge_violation(P, v, s, rmax=30)))
