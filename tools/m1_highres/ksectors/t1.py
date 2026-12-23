import sys, os, time
sys.path.insert(0, '/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid, Problem, qep_eigs, gauge_violation
bg, Ns, Nth, R, b, t = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), complex(sys.argv[6])
t0 = time.time()
G = SpectralGrid(Ns=Ns, Nth=Nth, R=R, b=b, order=6)
P = Problem(bg, G, kaz=int(os.environ.get("KAZ","2")), eq_sector=1); P.build(reduced=True, damp=0, gsrc=0)
A0, A1, A2 = P.matrices(); t1 = time.time()
sig, vec = qep_eigs(A0, A1, A2, t, k=int(os.environ.get("NEV","6")), tol=float(os.environ.get("TOL","1e-10")))
for s, v in zip(sig, vec.T): print('chi %+.6f %+.6fi gv %.1e' % (s.real, s.imag, gauge_violation(P, P.to_physical(v), s, rmax=40)))
print('build %.0fs solve %.0fs n %d' % (t1 - t0, time.time() - t1, A0.shape[0]))
