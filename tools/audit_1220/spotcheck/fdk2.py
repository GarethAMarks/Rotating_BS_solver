import sys, os
sys.path.insert(0, '/home/user/rotating_bs_solver/tools')
from rot_modes import *
bg, t = sys.argv[1], complex(sys.argv[2])
G = Grid(Ns=160, Nth=24, R=150., b=4., order=4)
P = Problem(bg, G, kaz=2, eq_sector=1, potential='mini')
P.build(reduced=True, damp=0.0); A0, A1, A2 = P.matrices()
sig, vec = qep_eigs(A0, A1, A2, t, k=8, maxiter=60)
for s, v in sorted(zip(sig, vec.T), key=lambda x: abs(x[0]-t)):
    print('  chi %+.6f %+.6fi  gv %.1e' % (s.real, s.imag, gauge_violation(P, v, s, rmax=30)), flush=True)
