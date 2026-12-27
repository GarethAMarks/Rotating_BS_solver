"""erg.py NAME bg.dat K PARITIES(+-) SHIFTS : slow modes with canonical energy sign, flux rate and where the energy sits.
env NS NTH RMAX RLIN NMET SIGMA NK RAD FITMIN (gauge misfit of the modes with Im chi above it) RFIT.  prints chi, Im chi, Im from flux, E sign, radii enclosing 10/50/90% of the energy, matter fraction, gv"""
import os, sys, time
T = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); sys.path[:0] = [T + '/open_problems_1223', T]
import numpy as np
import krylov, canonical_energy as ce
from follow import E, load
from gauge_content import fit
from rot_modes import SpectralGrid, gauge_violation
from spectral_trunc import assemble
from zpardiso import ZPardiso
class Ref:
    def __init__(s, M, **k): s.M, s.L = M, ZPardiso(M, **k)
    def solve(s, b):
        x = s.L.solve(b); e = np.linalg.norm(b - s.M @ x)
        for _ in range(8):
            if e < 1e-10 * np.linalg.norm(b): break
            y = x + s.L.solve(b - s.M @ x); f = np.linalg.norm(b - s.M @ y)
            if f > .5 * e: return y if f < e else x
            x, e = y, f
        return x
krylov.ZPardiso = Ref
name, bg, k = sys.argv[1], sys.argv[2], int(sys.argv[3]); rad = float(E('RAD', '75'))
G = SpectralGrid(Ns=int(E('NS')), Nth=int(E('NTH')), R=float(E('RMAX')), b=1., order=6)
for p in sys.argv[4]:
    os.environ['EQ'] = '1' if p == '+' else '-1'; t = time.time()
    P, _ = load(bg, G, k, matrices=False); P.build(reduced=True, phase_fix=False, damp=0., gsrc=0.); A, C = assemble(P, 0, int(E('NMET', '14'))); seen, grow = [], []
    for c in sys.argv[5].split(','):
        S = krylov.Shifted(*A, complex(c)); q = S.pairs(nk=int(E('NK', '70')), loose=True); del S
        d = sorted((abs(x[0] - complex(c)), x[2] < 1e-7) for x in q); i = next((i for i, x in enumerate(d) if not x[1]), len(d))
        print('# shift %s: %d modes converged, all within %.3f' % (c, sum(x[1] for x in d), d[min(i, len(d) - 1)][0] if d else 0), flush=True)
        for s, W, r in q:
            if r > 1e-7 or s.imag < -1.5e-3 or any(abs(s - x) < 1e-7 for x in seen): continue
            seen.append(s); U = P.to_physical(C @ W); gv = gauge_violation(P, U, s, rmax=40); mt = np.linalg.norm(U[10*G.n:]) / np.linalg.norm(U)
            if gv > .1: continue
            if s.imag > float(E('FITMIN', '1e9')): grow.append((s, U))
            es, fl, q3 = 0, float('nan'), [0, 0, 0]
            if abs(s.imag) < 5e-2:
                m = ce.Mode(P, U, s); rr, Ng, Fg, Nm, Fm = ce.profile(P, m.conj(), m); i = np.argmin(abs(rr - rad)); N = (Ng + Nm).real; es = -int(np.sign(s.real * N[i])); fl = -(Fg + Fm).real[i] / N[i] / 2
                q3 = [rr[np.argmax(N / N[i] > f)] for f in (.1, .5, .9)]; gr = Ng.real[i] / N[i]
            print('%s k%d%s %+.6f %+.2e flux %+.2e E%+d r10/50/90 %.1f %.1f %.1f grav %.2f matter %.2f gv %.0e res %.0e' % (name, k, p, s.real, s.imag, fl, es, *q3, gr if es else 0, mt, gv, r), flush=True)
    for s, U in grow:
        print('%s k%d%s %+.6f %+.2e misfit %.3f' % (name, k, p, s.real, s.imag, fit(P, U, s, float(E('RFIT', '30')))[0]), flush=True)
    print('# %s k%d%s %.0fs' % (name, k, p, time.time() - t), flush=True)
