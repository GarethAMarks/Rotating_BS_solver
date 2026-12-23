"""Search one star and sector for modes: scan.py NAME bg.dat K shift1,shift2,...   (env as follow.py, plus NK0, GVMAX, IMMIN)
Random-start Krylov sweeps at each shift; prints all converged modes once, growing ones (Im chi > IMMIN) marked '*'.
'gauge-misfit' is the relative distance of h_ab from the nearest pure-gauge field (gauge_content.py): <~ .05 means the mode is a gauge mode.
Writes OUTDIR/scan_NAME.txt. Ritz pairs that are close to converged and growing are polished with a second factorisation."""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from follow import load, E
from rot_modes import SpectralGrid, gauge_violation
from krylov import Shifted
from gauge_content import fit

name, bg, k = sys.argv[1], sys.argv[2], int(sys.argv[3])
shifts = [complex(x) for x in sys.argv[4].split(',')]
G = SpectralGrid(Ns=int(E('NS', '120')), Nth=int(E('NTH', '12')), R=float(E('RMAX', '60')), b=float(E('BSTR', '3')), order=int(E('ORD', '6')))
P, A = load(bg, G, k)
nk, immin, rtol = int(E('NK0', '70')), float(E('IMMIN', '1e-3')), float(E('RTOL', '5e-6'))
f = open('%s/scan_%s.txt' % (E('OUTDIR', '.'), name), 'a')
f.write('# %s k%d Ns%d Nth%d R%g b%g damp%s gsrc%s\n' % (bg, k, G.Ns, G.Nth, G.R, G.b, E('DAMP', '0'), E('GSRC', '0')))
found = []


def add(s, W, res):
    if any(abs(s - x[0]) < 2e-6 for x in found):
        return
    U = P.to_physical(W)
    n = G.n
    sc = np.linalg.norm(U[10 * n:]) / np.linalg.norm(U)
    gv = gauge_violation(P, U, s, rmax=30)
    found.append((s, gv))
    mis = fit(P, U, s, 30.0)[0] if s.imag > immin or E('ALL') == '1' else np.nan  # small: pure gauge
    line = '%s k%d chi %+.6f %+.6fi gv %.1e matter %.2f res %.0e gauge-misfit %.3f%s' % (name, k, s.real, s.imag, gv, sc, res, mis, ' *' if s.imag > immin else '')
    f.write(line + '\n'); f.flush()
    if s.imag > immin or E('ALL') == '1':
        print(line, flush=True)


for s0 in shifts:
    t = time.time()
    S = Shifted(*A, s0)
    todo = []
    for s, W, res in S.pairs(nk=nk, loose=True):
        if res < rtol:
            add(s, W, res)
        elif s.imag > immin and abs(s - s0) < 0.08 and res < 3e-2:
            todo.append((s, W))
    del S
    for s, W in todo[:3]:
        if any(abs(s - x[0]) < 3e-3 for x in found):
            continue
        S = Shifted(*A, s + 5e-4j)
        for s1, W1, res in S.pairs(W, s, nk=30, rtol=rtol):
            add(s1, W1, res)
        del S
    print('# %s k%d shift %s %.0fs, %d modes so far' % (name, k, s0, time.time() - t, len(found)), flush=True)
