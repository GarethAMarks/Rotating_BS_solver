"""Track one k-sector mode along an ordered list of mini m=1 backgrounds by continuation.
usage: track.py OUT seed_re seed_im bg1 bg2 ...   (bg order = order along the family, seed = chi at bg1 guess)
env: KAZ, NTH, NEV, TOL, GVMAX; grid per background from gridfor()."""
import sys, os, re, time, numpy as np
sys.path.insert(0, '/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid, Problem, qep_eigs, gauge_violation
E = os.environ.get
KAZ = int(E('KAZ', '2')); NTH = int(E('NTH', '12')); NEV = int(E('NEV', '2')); TOL = float(E('TOL', '1e-8'))
GVMAX = float(E('GVMAX', '1e-3'))
out = sys.argv[1]; seed = complex(float(sys.argv[2]), float(sys.argv[3])); bgs = sys.argv[4:]
def omega(bg): return float(re.search(r'omega=([0-9.eE+-]+)', open(bg).readline()).group(1))
def gridfor(bg, w):
    leg, idx = bg.split('/')[-3], int(re.search(r'bs2d_(\d+)', bg).group(1))
    if leg == 'up' or (leg == 'down' and idx <= 10): R = 150. if w <= 0.95 else 250. if w <= 0.98 else 400. if w <= 0.99 else 600.; return 120 if R > 150 else 80, R, 4.
    if leg == 'down' and idx > int(E('FINE2FROM', '999')): return 160, 20., 8.
    if leg == 'down' and idx > int(E('FINEFROM', '999')): return 160, 40., 6.
    if leg == 'down' and idx > 60: return 120, 60., 5.
    return 80, 100., 4.
hist = []
if os.path.exists(out):
    for l in open(out):
        if l.startswith('#'): continue
        t = l.split(); hist.append((t[0], float(t[1]), complex(float(t[2]), float(t[3]))))
done = {h[0] for h in hist}
prev = None
fo = open(out, 'a'); fa = open(out + '.all', 'a')
for bg in bgs:
    key = bg.split('/')[-3] + '_' + re.search(r'bs2d_(\d+)', bg).group(1)
    if key in done: continue
    w = omega(bg); Ns, R, b = gridfor(bg, w)
    ok = [h for h in hist if h[2] is not None]
    if len(ok) >= 2:
        (_, w1, c1), (_, w2, c2) = ok[-2], ok[-1]
        rho = (w - w2) / (w2 - w1) if abs(w2 - w1) > 1e-9 else -1
        pred = c2 + (c2 - c1) * rho if 0.2 < rho < 1.6 or rho >= 1.6 and abs(w2 - w1) > 2e-3 or not os.environ.get('XSTEP') else 2 * c2 - c1   # omega extrapolation, by step near turning points in omega   # XSTEP: extrapolate in step number (needed at turning points in omega)
        scale = abs(c2 - c1) * max(1, abs(rho) if rho > 0.2 else 1) + 2e-3
    elif ok: pred, scale = ok[-1][2], 5e-3
    else: pred, scale = seed, 5e-3
    t0 = time.time()
    G = SpectralGrid(Ns=Ns, Nth=NTH, R=R, b=b, order=6)
    P = Problem(bg, G, kaz=KAZ, eq_sector=1); P.build(reduced=True, damp=0, gsrc=0)
    A0, A1, A2 = P.matrices()
    fa.write('# %s w %.10f Ns %d Nth %d R %g b %g pred %s\n' % (key, w, Ns, NTH, R, b, pred))
    cands = []
    for t, nev in [(pred + 0.7j * max(abs(pred.imag), 0.1 * abs(pred)), 1), (pred, int(E('NEVP', '2')))]:   # above the mode first (keeps the damped cluster away), then at the prediction for near-degenerate partners
        sig, vec = qep_eigs(A0, A1, A2, t, k=nev, tol=TOL, maxiter=int(E('MAXIT', '300')))
        for s, v in zip(sig, vec.T):
            gv = gauge_violation(P, P.to_physical(v), s, rmax=40)
            ov = abs(np.vdot(prev[1], v)) / (np.linalg.norm(prev[1]) * np.linalg.norm(v)) if prev and prev[0] == (Ns, R, b) else np.nan
            fa.write('target %s chi %+.8f %+.8fi gv %.1e ov %.3f\n' % (t, s.real, s.imag, gv, ov)); cands.append((s, gv, ov, v))
        fa.flush()
        if any(c[1] < GVMAX and abs(c[0] - pred) < scale and c[2] > 0.99 for c in cands): break   # clear continuation: skip the slow partner search
    good = [c for c in cands if c[1] < GVMAX and abs(c[0] - pred) < 3 * scale]
    uniq = []
    for c in good:
        if all(abs(c[0] - u[0]) > 1e-7 for u in uniq): uniq.append(c)
    good = uniq
    if prev and prev[0] == (Ns, R, b): good = [c for c in good if c[2] > float(E('OVMIN', '0.5'))]   # same grid: must be the same eigenvector
    if good:
        if prev and prev[0] == (Ns, R, b) and len(good) > 1: best = max(good, key=lambda c: c[2])   # same grid: follow the eigenvector
        else: best = min(good, key=lambda c: abs(c[0] - pred))
        ch = best[0]; prev = ((Ns, R, b), best[3])
        flag = 'ok' if abs(ch - pred) < scale else 'far'
        fo.write('%s %.10f %+.8f %+.8f %s Ns%d Nth%d R%g b%g %.0fs ov %.3f n %d\n' % (key, w, ch.real, ch.imag, flag, Ns, NTH, R, b, time.time() - t0, best[2], len(good)))
        hist.append((key, w, ch)); globals()['nnone'] = 0
    else:
        fo.write('# %s %.10f NONE pred %s\n' % (key, w, pred)); nnone = globals().get('nnone', 0) + 1; globals()['nnone'] = nnone
        if nnone >= 3: print('lost the branch, stopping', flush=True); break
    fo.flush(); print(key, w, ch if good else None, flush=True)
    if not good: prev = None
    del P, A0, A1, A2
