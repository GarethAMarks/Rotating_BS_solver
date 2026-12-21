"""Eigenvalues + structure of k=0 modes for one m=1 star: usage mode_struct.py profile out.npz
env NS NTH R B GSRC DAMP TGTS NEV. Saves chi, gv and the density perturbation drho = phi0 (dPhi + dPhi*) on the grid."""
import sys, os, re, time
import numpy as np
sys.path.insert(0, '/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid, Problem, qep_eigs, gauge_violation
E = os.environ.get
bg, out = sys.argv[1], sys.argv[2]
G = SpectralGrid(Ns=int(E('NS', '120')), Nth=int(E('NTH', '10')), R=float(E('R', '150')), b=float(E('B', '4')), order=6)
P = Problem(bg, G, kaz=0, eq_sector=1); P.build(reduced=True, phase_fix=True, damp=float(E('DAMP', '0')), gsrc=float(E('GSRC', '0')))
A0, A1, A2 = P.matrices(); n = G.n
chis, gvs, drhos, As, Bs = [], [], [], [], []
for t in [complex(x) for x in E('TGTS', '0.01').split(',')]:
    sig, vec = qep_eigs(A0, A1, A2, t, k=int(E('NEV', '8')))
    for s, v in zip(sig, vec.T):
        if any(abs(s - c) < 1e-9 for c in chis): continue
        U = P.to_physical(v)
        gv = gauge_violation(P, U, s, rmax=40)
        dr = P.bg['phi'] * (U[10 * n:11 * n] + U[11 * n:12 * n])
        chis.append(s); gvs.append(gv); drhos.append(dr)
        As.append(0.5 * (U[10 * n:11 * n] + U[11 * n:12 * n])); Bs.append(-0.5j * (U[10 * n:11 * n] - U[11 * n:12 * n]))
        print('chi %+.8f %+.8fi gv %.1e' % (s.real, s.imag, gv), flush=True)
np.savez(out, chi=np.array(chis), gv=np.array(gvs), drho=np.array(drhos), a=np.array(As), b=np.array(Bs), r=G.r, th=G.th, phi0=P.bg['phi'])
