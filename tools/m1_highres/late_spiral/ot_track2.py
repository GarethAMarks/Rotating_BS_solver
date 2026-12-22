"""Track a k=0 mode of the mini m=1 family by its angular-harmonic content (for the crowded late spiral).

usage: ot_track2.py SEG CHI2_0[,CHI2_1,...] profile1 profile2 ...   (seeds are chi^2 values; chi^2 may go negative)
env: RIN (12), FIMIN (0.2): candidates need a fraction >= FIMIN of their weight inside r < RIN (excludes outer bound states);, FL (harmonic to follow: 0 -> l=1 content, i.e. no extra theta node; 1 -> l=3, one extra theta node), FMIN (0.5),
     TOL (relative window in chi around the prediction, 0.08), NSLIST (160,200), NTH, R, B, GSRC, DAMP, NEV, NTS.
For each star and resolution all modes near the prediction are stored with their harmonic fractions (classify_map.lcontent_a)
in out/<leg>_<idx>_Ns<N>_ot<SEG>.npz; the pick is the mode (real or purely imaginary, gv < 1e-3) with the largest
fraction FL among those within TOL of the prediction (linear extrapolation in chi^2 of the last two picks).
Targets: pred and pred*(1 +- TOL) on the real axis, or on the imaginary axis when the predicted chi^2 < 0
(both axes when |pred chi^2| is small).
"""
import sys, os, re, time
import numpy as np
sys.path.insert(0, '/home/user/rotating_bs_solver/tools'); sys.path.insert(0, '/home/user/work/m1ot')
from rot_modes import SpectralGrid, Problem, qep_eigs, gauge_violation
from classify_map import lcontent_a, inner_fraction
E = os.environ.get
SEG = sys.argv[1]; picks = [float(x) for x in sys.argv[2].split(',')]
FL = int(E('FL', '0')); FMIN = float(E('FMIN', '0.5')); TOL = float(E('TOL', '0.08'))
for bg in sys.argv[3:]:
    leg = bg.split('/')[-3]; idx = re.search(r'bs2d_(\d+)', bg).group(1)
    w = float(re.search(r'omega=([0-9.eE+-]+)', open(bg).readline()).group(1))
    p2 = picks[-1] if len(picks) < 2 else 2 * picks[-1] - picks[-2]
    pc = np.sqrt(abs(p2)); ax = [1] if p2 > 0 else [1j]
    if abs(p2) < (0.3 * pc) ** 2 + 2e-4: ax = [1, 1j]
    tg = [a * pc * f for a in ax for f in (1, 1 - TOL, 1 + TOL)] if pc > 0.01 else [a * x for a in ax for x in (0.005, 0.015)]
    best = None
    for Ns in [int(x) for x in E('NSLIST', '160,200').split(',')]:
        out = '/home/user/work/m1ot/out/%s_%s_Ns%d_ot%s.npz' % (leg, idx, Ns, SEG)
        if not os.path.exists(out):
            t0 = time.time()
            G = SpectralGrid(Ns=Ns, Nth=int(E('NTH', '12')), R=float(E('R', '40')), b=float(E('B', '6')), order=6)
            P = Problem(bg, G, kaz=0, eq_sector=1); P.build(reduced=True, phase_fix=True, damp=float(E('DAMP', '0')), gsrc=float(E('GSRC', '0')))
            A0, A1, A2 = P.matrices(); n = G.n
            chis, gvs, As = [], [], []
            for t in tg:
                sig, vec = qep_eigs(A0, A1, A2, t, k=int(E('NEV', '10')))
                for s, v in zip(sig, vec.T):
                    if s.real < -1e-9 or any(abs(s - c) < 1e-9 for c in chis): continue
                    U = P.to_physical(v)
                    chis.append(s); gvs.append(gauge_violation(P, U, s, rmax=40)); As.append(0.5 * (U[10 * n:11 * n] + U[11 * n:12 * n]))
            np.savez(out, chi=np.array(chis), gv=np.array(gvs), a=np.array(As), r=G.r, th=G.th, omega=w, pred_chi2=p2,
                     settings='Ns%d Nth%s R%s b%s gsrc %s damp %s' % (Ns, E('NTH', '12'), E('R', '40'), E('B', '6'), E('GSRC', '0'), E('DAMP', '0')))
            del P, A0, A1, A2
            print('  %s Ns%d %d modes %.0fs' % (idx, Ns, len(chis), time.time() - t0), flush=True)
        L = lcontent_a(out, extra=True); FI = inner_fraction(out, float(E('RIN', '12')))
        cand = []
        for (c, g, f, rn, rp), fi in zip(L, FI):
            if fi < float(E('FIMIN', '0.2')): continue     # outer bound states (peak at r ~ 15-35) carry little weight inside RIN
            pure = abs(c.imag) < 0.05 * abs(c.real) or abs(c.real) < 1e-6 * max(abs(c), 1e-9) + 1e-7
            c2 = (c * c).real
            if g < 1e-3 and pure and abs(np.sqrt(abs(c2)) - pc) < TOL * max(pc, 0.02) and (np.sign(c2) == np.sign(p2) or abs(p2) < 4e-4):
                cand.append((f[FL], c2, c, g, fi))
        cand = [x for x in cand if x[0] >= FMIN]
        best = None
        if cand:   # where the star's mode is shared between near-degenerate states (avoided crossing with an outer
                   # bound state), use the inner-weight average of chi^2 as the mode's value
            W = np.array([x[4] for x in cand]); X = np.array([x[1] for x in cand])
            top = max(cand, key=lambda x: x[4])
            best = (top[0], float((W * X).sum() / W.sum()) if len(cand) > 1 else top[1], top[2], top[3])
    if best is not None:
        picks.append(best[1])
    print(leg, idx, w, 'pred chi2 %.6e pick %s' % (p2, 'None' if best is None else 'chi2 %.8e chi %s f %.3f gv %.1e' % (best[1], best[2], best[0], best[3])), flush=True)
