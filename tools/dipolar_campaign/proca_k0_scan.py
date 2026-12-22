"""All near-real k=0, eq_sector=+1 modes of one dipolar Proca star, with the Lorenz cure, eigenvectors kept.

usage: proca_k0_scan.py bs2d.dat OUT.npz target1,target2,...
env (defaults = production settings): NS 120, NTH 12, RMAX 80, BSTR 3, ORD 4, GSRC .05, DAMP .5, LC 1, LD .5,
NEV 10, GVMAX 1e-3, IMMAX 1e-3 (|Im chi| kept, unless Re chi ~ 0).
PF 0 (phase fix; keep off for m=0, where it divides by background components with zeros).
Stores chi, gauge and Lorenz violation and the physical vectors in r < 40; proca_k0_follow.py joins stars by overlap."""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from rot_modes import SpectralGrid, qep_eigs, gauge_violation
from rot_modes_proca import ProcaProblem, lorenz_violation
E = lambda k, d: float(os.environ.get(k, d))
bg, out = sys.argv[1], sys.argv[2]
G = SpectralGrid(Ns=int(E('NS', 120)), Nth=int(E('NTH', 12)), R=E('RMAX', 80), b=E('BSTR', 3), order=int(E('ORD', 4)))
P = ProcaProblem(bg, G, kaz=0, eq_sector=1, lorenz_c=E('LC', 1), lorenz_damp=E('LD', .5))
P.build(reduced=True, phase_fix=E('PF', 0) == 1, damp=E('DAMP', .5), gsrc=E('GSRC', .05))
A = P.matrices()
chis, gvs, lvs, vecs = [], [], [], []
sel = np.tile(G.r < 40, P.nu)
for s0 in [complex(t) for t in sys.argv[3].split(',')]:
    t = time.time()
    sig, vec = qep_eigs(*A, s0, k=int(E('NEV', 10)), maxiter=150)
    for s, v in zip(sig, vec.T):
        U = P.to_physical(v)
        gv = gauge_violation(P, U, s, rmax=40)
        if gv > E('GVMAX', 1e-3) or s.real < -1e-6 or (abs(s.imag) > E('IMMAX', 1e-3) and abs(s.real) > 1e-3):
            continue
        if any(abs(s - c) < 2e-6 for c in chis):
            continue
        U = U[sel]
        chis.append(s); gvs.append(gv); lvs.append(lorenz_violation(P, U=P.to_physical(v), sigma=s, rmax=40, rmin=.5))
        vecs.append(U / np.linalg.norm(U))
    print('# target', s0, '%.0fs' % (time.time() - t), flush=True)
o = np.argsort(np.real(chis))
for i in o:
    print('%.4f  %+.6f %+.6fi  gv %.1e  lv %.1e' % (P.omega, chis[i].real, chis[i].imag, gvs[i], lvs[i]), flush=True)
np.savez(out, omega=P.omega, m=P.m, chi=np.array(chis)[o], gv=np.array(gvs)[o], lv=np.array(lvs)[o],
         vec=np.array(vecs)[o].astype(np.complex64), r=G.r[G.r < 40], th=G.th[G.r < 40])
