"""k=2 scan: several targets per background, all eigenvalues recorded. usage: scan_k2.py TAG "w.." Ns Nth"""
import sys, os, time, numpy as np
sys.path.insert(0, '/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid, qep_eigs, gauge_violation
from rot_modes_dirac import DiracProblem
E = os.environ.get
tag = sys.argv[1]; ws = sys.argv[2].split(); Ns, Nth = int(sys.argv[3]), int(sys.argv[4])
kaz = int(E('KAZ', '2'))
tg = [complex(x) for x in E('TGTS', '-0.12+0.01j,-0.06+0.01j,0+0.01j,0.04+0.015j,0.08+0.025j,0.12+0.03j,0.16+0.03j').split(',')]
fn = '/home/user/work/dirac/out/%s%s_k%d_%dx%d.txt' % (tag, E('OUTSUF', ''), kaz, Ns, Nth)
for w in ws:
    bg = '/home/user/work/dirac/bg/%s/w%s/bs2d.dat' % (tag, w)
    if not os.path.exists(bg): bg = '/home/user/work/dirac/runs/%s_w%s/bs2d.dat' % (tag, w)
    t = time.time()
    G = SpectralGrid(Ns=Ns, Nth=Nth, R=float(E('RMAX', '80')), b=float(E('BSTR', '3')))
    P = DiracProblem(bg, G, kaz=kaz)
    P.build(reduced=True, phase_fix=False, damp=float(E('DAMP', '0')), gsrc=float(E('GSRC', '0')))
    A0, A1, A2 = P.matrices()
    seen = []
    for t0 in tg:
        sig, vec = qep_eigs(A0, A1, A2, t0, k=int(E('NEV', '10')))
        lines = []
        for s, v in zip(sig, vec.T):
            if any(abs(s - q) < 1e-7 for q in seen): continue
            seen.append(s)
            gv = gauge_violation(P, P.to_physical(v), s, rmax=40)
            lines.append('%s %d %s %d %d %+.7f %+.7f %.2e tgt=%s' % (tag, kaz, w, Ns, Nth, s.real, s.imag, gv, t0))
        with open(fn, 'a') as fh: fh.write('\n'.join(lines) + '\n' if lines else '')
    print(w, '%.0fs' % (time.time() - t), flush=True)
