"""Track the first k=0 overtone of the mini m=1 family along a list of stars.

usage: ot_track.py SEG CHI0[,CHI1,...] profile1 profile2 ...
env per segment: TOL (acceptance, default .15), ANG (required number of angular nodes, default 0), NAREQ (1 = require na=nb=2), NSLIST (lo,hi), NTH, R (0 = by omega as in m1_modes.py), B, GSRC, DAMP, NEV.
For every star and resolution, all eigenvalues near the predicted overtone are written with structure descriptors
to out/<leg>_<idx>_Ns<N>_ot<SEG>.txt (resumable). The overtone is the mode with no angular node (density
perturbation at the radius of its peak), real, gauge violation < 1e-3, closest to the prediction (linear extrapolation of the last two picks).
"""
import sys, os, re, time
import numpy as np
sys.path.insert(0, '/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid, Problem, qep_eigs, gauge_violation
E = os.environ.get
SEG = sys.argv[1]; picks = [float(x) for x in sys.argv[2].split(',')]
NS = [int(x) for x in E('NSLIST', '120,160').split(',')]


def nodes(v, thr):
    v = v[np.abs(v) > thr * np.abs(v).max()]
    return int(np.sum(np.diff(np.sign(v)) != 0))


def describe(P, G, U):
    n = G.n; r, th = G.r, G.th; ths = np.unique(th)
    UA, UB = U[10 * n:11 * n], U[11 * n:12 * n]
    a = 0.5 * (UA + UB); b = -0.5j * (UA - UB); dr = P.bg['phi'] * (UA + UB)
    s = np.abs(th - ths[-1]) < 1e-9; o = np.argsort(r[s])
    out = []
    for v in (a, b):
        w = v[s][o]; w = (w * np.exp(-1j * np.angle(w[np.argmax(np.abs(w))]))).real
        out.append(nodes(w, 0.005))
    v = dr * np.exp(-1j * np.angle(dr[np.argmax(np.abs(dr))])); v = v.real
    rp = r[np.argmax(np.abs(v))]; rr = np.unique(r); r0 = rr[np.argmin(abs(rr - rp))]
    s2 = np.abs(r - r0) < 1e-12; o2 = np.argsort(th[s2])
    ang = nodes(v[s2][o2], 0.05)
    return out[0], out[1], ang, rp


for bg in sys.argv[3:]:
    leg = bg.split('/')[-3]; idx = re.search(r'bs2d_(\d+)', bg).group(1)
    w = float(re.search(r'omega=([0-9.eE+-]+)', open(bg).readline()).group(1))
    R = float(E('R', '0')) or (150. if w <= 0.95 else 250. if w <= 0.98 else 400. if w <= 0.99 else 600.)
    pred = picks[-1] if len(picks) < 3 else 2 * picks[-1] - picks[-2]
    pick_hi = None
    for Ns in NS:
        out = '/home/user/work/m1ot/out/%s_%s_Ns%d_ot%s.txt' % (leg, idx, Ns, SEG)
        if not (os.path.exists(out) and 'DONE' in open(out).read()):
            t0 = time.time()
            G = SpectralGrid(Ns=Ns, Nth=int(E('NTH', '10')), R=R, b=float(E('B', '4')), order=6)
            P = Problem(bg, G, kaz=0, eq_sector=1)
            P.build(reduced=True, phase_fix=True, damp=float(E('DAMP', '0')), gsrc=float(E('GSRC', '0')))
            A0, A1, A2 = P.matrices()
            seen = []
            with open(out, 'w') as f:
                f.write('# %s idx %s omega %.10f Ns %d Nth %s R %g b %s gsrc %s damp %s pred %.8f\n'
                        % (leg, idx, w, Ns, E('NTH', '10'), R, E('B', '4'), E('GSRC', '0'), E('DAMP', '0'), pred))
                for t in (pred, 0.85 * pred, 1.15 * pred)[:int(E('NT', '3'))]:
                    sig, vec = qep_eigs(A0, A1, A2, t, k=int(E('NEV', '6')))
                    for s, v in zip(sig, vec.T):
                        if s.real < 0 or any(abs(s - c) < 1e-9 for c in seen):
                            continue
                        seen.append(s)
                        U = P.to_physical(v)
                        gv = gauge_violation(P, U, s, rmax=40)
                        na, nb, ang, rp = describe(P, G, U)
                        f.write('chi %+.8f %+.8fi gv %.2e na %d nb %d ang %d rpeak %.1f\n' % (s.real, s.imag, gv, na, nb, ang, rp))
                    f.flush()
                f.write('DONE %.0fs\n' % (time.time() - t0))
            del P, A0, A1, A2
        # pick on this resolution
        cand = []
        for L in open(out):
            m = re.match(r'chi ([+-][\d.e+-]+) ([+-][\d.e+-]+)i gv ([\d.e+-]+) na (\d+) nb (\d+) ang (\d+)', L)
            if m:
                c = complex(float(m.group(1)), float(m.group(2)))
                if (float(m.group(3)) < 1e-3 and int(m.group(6)) == int(E('ANG', '0')) and abs(c.imag) < 0.05 * abs(c.real)
                        and (E('NAREQ', '0') == '0' or (int(m.group(4)) == 2 and int(m.group(5)) == 2))):
                    cand.append(c.real)
        if cand:
            pick_hi = min(cand, key=lambda c: abs(c - pred))
    if pick_hi is not None and abs(pick_hi - pred) < float(E('TOL', '0.15')) * pred:
        picks.append(pick_hi)
    print(leg, idx, w, 'pred %.6f pick %s' % (pred, pick_hi), flush=True)
