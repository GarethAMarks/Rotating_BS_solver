"""k-sector eigenvalues along a Dirac family. usage: trace.py TAG KAZ "w1 w2 .." target0 [Ns Nth]
writes /home/user/work/dirac/out/TAG_kKAZ.txt (all eigenvalues with gv) ; env PF GSRC DAMP RMAX BSTR NEV"""
import sys, os, time, numpy as np
sys.path.insert(0, '/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid, qep_eigs, gauge_violation
from rot_modes_dirac import DiracProblem
E = os.environ.get
tag, kaz = sys.argv[1], int(sys.argv[2]); ws = sys.argv[3].split(); tgt = complex(sys.argv[4])
Ns = int(sys.argv[5]) if len(sys.argv) > 5 else 100; Nth = int(sys.argv[6]) if len(sys.argv) > 6 else 8
os.makedirs('/home/user/work/dirac/out', exist_ok=True)
fn = '/home/user/work/dirac/out/%s_k%d_%dx%d.txt' % (tag, kaz, Ns, Nth)
for w in ws:
    bg = '/home/user/work/dirac/bg/%s/w%s/bs2d.dat' % (tag, w)
    if not os.path.exists(bg):
        bg = '/home/user/work/dirac/runs/%s_w%s/bs2d.dat' % (tag, w)
    t = time.time()
    G = SpectralGrid(Ns=Ns, Nth=Nth, R=float(E('RMAX', '80')), b=float(E('BSTR', '3')))
    P = DiracProblem(bg, G, kaz=kaz)
    P.build(reduced=True, phase_fix=(kaz == 0 and E('PF', '1') == '1'), damp=float(E('DAMP', '0')), gsrc=float(E('GSRC', '0')))
    A0, A1, A2 = P.matrices()
    sig, vec = qep_eigs(A0, A1, A2, tgt, k=int(E('NEV', '8')))
    lines = []
    for s, v in zip(sig, vec.T):
        gv = gauge_violation(P, P.to_physical(v), s, rmax=40)
        lines.append('%s %d %s %d %d %+.7f %+.7f %.2e tgt=%s' % (tag, kaz, w, Ns, Nth, s.real, s.imag, gv, tgt))
    with open(fn, 'a') as fh:
        fh.write('\n'.join(lines) + '\n')
    phys = [(s, g) for s, g in zip(sig, [float(l.split()[7]) for l in lines]) if g < 1e-3 and abs(s) > 1e-4]
    best = min(phys, key=lambda x: abs(x[0] - tgt)) if phys else None
    print(w, '%.0fs' % (time.time() - t), 'best', best, flush=True)
    if best is not None and E('FOLLOW', '1') == '1':
        tgt = best[0]
