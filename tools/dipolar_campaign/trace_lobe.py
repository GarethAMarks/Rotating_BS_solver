"""Follow the k = 0 lobe-exchange mode (eq_sector = -1) of a dipolar family along its arclength sequence, through omega_min.
usage: trace_lobe.py OUT.txt CHI0 bg1.dat bg2.dat ...   env NS NTH RMAX BSTR ORD GSRC DAMP LC LD (as eig_spec.py)
Extrapolates chi in the star number and takes the eigenvector with the largest overlap with the previous star (nearest value on the first one).
Output lines: star omega chi.re chi.im gauge_violation overlap."""
import os, re, sys, time
import numpy as np
T = os.environ.get('TOOLS') or os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path[:0] = [T, os.path.join(T, 'open_problems_1223')]
from rot_modes import SpectralGrid, Problem, gauge_violation
from krylov import Shifted
from rot_modes_proca import ProcaProblem
from rot_modes_dirac import DiracProblem
E = os.environ.get
out, chi, bgs = open(sys.argv[1], 'a'), complex(sys.argv[2]), sys.argv[3:]
G = SpectralGrid(Ns=int(E('NS', '120')), Nth=int(E('NTH', '8')), R=float(E('RMAX', '150')), b=float(E('BSTR', '4')), order=int(E('ORD', '4')))
wt = np.sqrt(G.r1 ** 2 * G.drds(G.s) * G.ds)[None, :, None] * np.sqrt(np.sin(G.th1))[None, None, :]
H, v0 = [], None
for bg in bgs:
    t, hdr, n = time.time(), open(bg).readline(), int(re.search(r'(\d+)\.dat$', bg).group(1))
    w = float(re.search(r' omega=([0-9.eE+-]+)', hdr).group(1))
    if 'matter=proca' in hdr:
        P = ProcaProblem(bg, G, kaz=0, eq_sector=-1, lorenz_c=float(E('LC', '0')), lorenz_damp=float(E('LD', '0')))
    else:
        P = (DiracProblem if 'matter=dirac' in hdr else Problem)(bg, G, kaz=0, eq_sector=-1)
    P.build(reduced=True, phase_fix=False, damp=float(E('DAMP', '0')), gsrc=float(E('GSRC', '0')))
    h = H[-3:]
    pred = chi if not h else sum(c * np.prod([(n - b[0]) / (a - b[0]) for b in h if b[0] != a]) for a, c in h)
    S = Shifted(*P.matrices(), pred + 3e-4j); q = [x for x in S.pairs(None, pred, nk=int(E('NK', '40')), loose=True)[:10] if x[2] < 1e-6]; del S
    L = []
    for s, x, _ in q:
        U = P.to_physical(x); u = (U.reshape(-1, G.Ns, G.Nth) * wt).ravel(); u /= np.linalg.norm(u)
        L.append((abs(np.vdot(v0, u)) if v0 is not None else np.exp(-abs(s - pred) / .001), s, u, gauge_violation(P, U, s, rmax=40)))
    o, s, v0, gv = max(L, key=lambda x: x[0]); H.append((n, s))
    line = '%d %.6f %+.6f %+.6f %.1e %.3f' % (n, w, s.real, s.imag, gv, o)
    print(line, '%.0fs' % (time.time() - t), flush=True); out.write(line + '\n'); out.flush()
    if E('LIST') == '1':
        for x in L: print('     %+.6f %+.6fi gv %.1e ov %.3f' % (x[1].real, x[1].imag, x[3], x[0]))
