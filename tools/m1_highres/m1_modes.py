"""k=0 modes of the mini m=1 family, all models: usage m1_modes.py profile... ; env NSLIST (120,160) NTH (10) ORD (6)
Writes modes/<leg>_<idx>_Ns<Ns>.txt with every eigenvalue near the targets (resumable: skips files with DONE)."""
import sys, os, re, time
sys.path.insert(0, '/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid, Problem, qep_eigs, gauge_violation
E = os.environ.get
NTH = int(E('NTH', '10')); ORD = int(E('ORD', '6'))
TG = [complex(x) for x in E('TGTS', '0.012,0.03,0.01j,0.025j').split(',')]
for bg in sys.argv[1:]:
    leg = bg.split('/')[-3]; idx = re.search(r'bs2d_(\d+)', bg).group(1)
    w = float(re.search(r'omega=([0-9.eE+-]+)', open(bg).readline()).group(1))
    R = float(E('RMAX', '0')) or (150. if w <= 0.95 else 250. if w <= 0.98 else 400. if w <= 0.99 else 600.)
    for Ns in [int(x) for x in E('NSLIST', '120,160').split(',')]:
        tag = E('TAG', '')
        out = '/home/user/work/m1hr/modes/%s_%s_Ns%d%s.txt' % (leg, idx, Ns, tag)
        if os.path.exists(out) and 'DONE' in open(out).read(): continue
        t0 = time.time()
        G = SpectralGrid(Ns=Ns, Nth=NTH, R=R, b=float(E('BSTR', '4')), order=ORD)
        P = Problem(bg, G, kaz=0, eq_sector=1); P.build(reduced=True, phase_fix=True, damp=float(E('DAMP', '0')), gsrc=float(E('GSRC', '0')))
        A0, A1, A2 = P.matrices()
        with open(out, 'w') as f:
            f.write('# %s idx %s omega %.10f Ns %d Nth %d ord %d R %g b %s gsrc %s damp %s\n' % (leg, idx, w, Ns, NTH, ORD, R, E('BSTR', '4'), E('GSRC', '0'), E('DAMP', '0')))
            for t in TG:
                sig, vec = qep_eigs(A0, A1, A2, t, k=int(E('NEV', '6')))
                for s, v in zip(sig, vec.T):
                    f.write('target %s chi %+.8f %+.8fi gv %.2e\n' % (t, s.real, s.imag, gauge_violation(P, P.to_physical(v), s, rmax=40)))
                f.flush()
            f.write('DONE %.0fs\n' % (time.time() - t0))
        print(leg, idx, w, Ns, 'done', flush=True)
        del P, A0, A1, A2
