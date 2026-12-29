"""Follow a mode with radiating matter: like followL.py, but the Dirichlet rows of the scalar at the outer ring are replaced by
W' + (1/r - i p) W = 0 with p = sqrt(E^2 - 1), E = omega + chi for dPhi^* and chi - omega for dPhi, on the outgoing sheet
(Re p > 0 for a frequency above mu, Im p > 0 below it). p is linearised in chi about the current estimate and iterated.
Below the threshold |chi| < 1 - omega this reproduces the Dirichlet result; above it the mode becomes a quasi-normal mode.
usage: trackR.py NAME CHI0 bg1.dat bg2.dat ...   env NS NTH LMAX RMAX BSTR NK NK0 OUTDIR DAMP as followL.py; ORDERX=1: extrapolate in
the star number (families that turn in omega); K: azimuthal number of the mode (default 0)"""
import os, sys, time
os.environ.setdefault('ORD', '6')
import numpy as np
import scipy.sparse as sps
import followL
from followL import follow
from follow import E, normed, omega_of
from krylov import Shifted
from rot_modes import SpectralGrid, fd_weights, gauge_violation
LM, KAZ = int(E('LMAX', '0')), int(E('K', '0'))


def branch(E0):
    """outgoing root of E^2 - 1"""
    p = np.sqrt(complex(E0 * E0 - 1))
    if abs(E0.real) > 1:                       # propagating: phase velocity outward for e^{-i E t}
        return p if p.real * E0.real > 0 else -p
    return p if p.imag > 0 else -p


def bc_rows(P, G, w, c):
    n, N = G.n, P.nu * G.n
    sd = 1.0 / G.drds(G.s[-1])
    ws = np.arange(G.Ns - 5, G.Ns)
    wt = fd_weights((ws + 0.5) * G.ds, (G.Ns - 0.5) * G.ds, 1) * sd
    I0, J0, V0, V1, I1 = [], [], [], [], []
    for B, En in ((10, c - w), (11, c + w)):
        p = branch(En)
        dp = En / p
        for j in range(G.Nth):
            row = B * n + G.ij(G.Ns - 1, j)
            for wi, x in zip(ws, wt):
                I0.append(row); J0.append(B * n + G.ij(wi, j)); V0.append(x)
            I0.append(row); J0.append(row); V0.append(1 / G.r1[-1] - 1j * (p - dp * c) - 1.0)   # -1: removes the Dirichlet entry
            I1.append(row); V1.append(-1j * dp)
    return sps.csr_matrix((V0, (I0, J0)), shape=(N, N)), sps.csr_matrix((V1, (I1, I1)), shape=(N, N))


def solve(P, G, A, w, c, W0, nk, C=None, vprev=None, nit=6):
    """iterate the boundary condition; returns chi, W (full space), residual, change of the last step"""
    cprev, chist = c, []
    W, res = W0, 1
    for it in range(nit):
        B0, B1 = bc_rows(P, G, w, cprev)
        M = (A[0] + B0, A[1] + B1, A[2])
        if LM:
            M, C = followL.project(P, M, LM)
        S = Shifted(*M, cprev + 2e-4j)
        w0 = None if W is None else (C.T @ W if C is not None else W)
        q = S.pairs(w0, cprev, nk=nk if W is not None else int(E('NK0', '60')), loose=True)
        del S
        L = []
        for s, x, r in q[:14]:
            if r > 1e-3:
                continue
            X = C @ x if C is not None else x
            ov = abs(np.vdot(vprev, normed(P, X))) if vprev is not None else np.exp(-abs(s - c) / 1e-2)
            L.append((ov - abs(s - c), s, X, r, ov))
        if not L:
            nk = int(nk * 1.5)
            continue
        _, s, W, res, ov = max(L, key=lambda t: t[0])
        d = abs(s - cprev)
        cprev = s
        if res < 1e-5 and (d < 2e-6 or (d < 2e-3 and max(abs(c - w), abs(c + w)) < .95)):     # far below threshold p hardly matters
            break
    return cprev, W, res, d, ov


def main():
    name, c0, bgs = sys.argv[1], complex(sys.argv[2]), sys.argv[3:]
    G = SpectralGrid(Ns=int(E('NS', '120')), Nth=int(E('NTH', '12')), R=float(E('RMAX', '60')), b=float(E('BSTR', '4')), order=int(E('ORD', '6')))
    fn = '%s/%s.csv' % (E('OUTDIR', '.'), name)
    f = open(fn, 'w')
    f.write('omega,k,chi_re,chi_im,gauge_viol,overlap,flag,Ns,Nth,R,b,order,damp,gsrc,background\n')
    H, W, v = [], None, None
    for i, bg in enumerate(bgs):
        t0 = time.time()
        w = omega_of(bg)
        x = i if E('ORDERX') else w
        P, A = followL._load(bg, G, KAZ)
        if len(H) < 2:
            pred = H[-1][1] if H else c0
        else:
            h = H[-3:]
            pred = sum(c * np.prod([(x - b[0]) / (a - b[0]) for b in h if b[0] != a]) for a, c in h)
            if abs(pred - H[-1][1]) > .02:
                pred = H[-1][1]
        c, W, res, d, ov = solve(P, G, A, w, pred, W, int(E('NK', '20')), vprev=v)
        gv = gauge_violation(P, P.to_physical(W), c, rmax=20)
        flag = 'start' if v is None else 'ok' if ov > .8 else 'weak'
        if d > 2e-3 or (v is not None and ov < .3):
            print(name, w, 'lost: chi %s step %.1e ov %.2f' % (c, d, ov), flush=True)
            break
        v = normed(P, W)
        H.append((x, c))
        f.write('%.6f,%d,%.7f,%.7f,%.1e,%.4f,%s,%d,%d,%g,%g,%s,%s,0,%s\n' % (w, KAZ, c.real, c.imag, gv, ov, flag, G.Ns, G.Nth, G.R, G.b, E('ORD', '6'), E('DAMP', '0'), '/'.join(bg.split('/')[-3:])))
        f.flush()
        print(name, '%.6f' % w, 'chi %+.6f %+.6fi thr %.4f gv %.1e ov %.3f step %.0e %s %.0fs' % (c.real, c.imag, 1 - w, gv, ov, d, flag, time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
