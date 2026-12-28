"""Follow a k != 0 mode of a Proca star with a radiating boundary for the vector field.

The perturbation dA carries the frequency E = chi - omega (azimuthal number m + k). For |E| > mu it is not bound, and even for |E| slightly below
mu it reaches far beyond the star; the Dirichlet condition of rot_modes.py then replaces the continuum by the modes of a box. Here
dA satisfies, at the last ring, the WKB form of the outgoing (|E| > mu) or decaying (|E| < mu) solution,
    W'/W = i p - 1/r - p'/(2p),   p^2 = g_rr (-g^tt E^2 - mu^2) - l(l+1)/r^2,   l = LOUT (default 2),
linearised in chi about the current estimate and iterated. The potential of the star's mass is contained in p.
dAbar (E = chi + omega) is deeply bound for Re chi < 0 and keeps the Dirichlet condition. BC=0: Dirichlet for both.

usage: trackP.py NAME K CHI0 bg1.dat bg2.dat ...      env NS NTH LMAX RMAX BSTR NK NK0 LC LD OUTDIR as followL.py; ORDERX=1: extrapolate in
the star number; FLUX=r1,r2: also the growth rate -F/(2N) from the canonical energy flux through these radii; FREE=1: every star from CHI0 alone; GROW=1: skip damped modes (the partner in a resonance).
Output columns: see H below."""
import gc, os, sys, time
os.environ.setdefault('ORD', '6')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE + '/..']
import numpy as np
import scipy.sparse as sps
import followL
from follow import E, normed, omega_of
from krylov import Shifted
from rot_modes import SpectralGrid, fd_weights, gauge_violation
LM, BC, LOUT = int(E('LMAX', '0')), E('BC', '1') == '1', float(E('LOUT', '2'))
H = 'star,omega,k,chi_re,chi_im,im_flux_r1,im_flux_r2,E_sign,gauge_viol,overlap,step,bc,Ns,Nth,R,b,LMAX,background'


def logder(P, G, En):
    """W'/W at the outer ring and its derivative with respect to E, one value per angle"""
    o = np.array([G.ij(G.Ns - 1, j) for j in range(G.Nth)])
    gtt, grr, R = -P.gi[0][0].v.real[o], 1 / P.gi[3][3].v.real[o], G.r1[-1]

    def f(e):
        far = e * e - 1
        loc = grr * (gtt * e * e - 1)
        p2 = loc - LOUT * (LOUT + 1) / R ** 2
        dp2 = -(loc - far) / R + 2 * LOUT * (LOUT + 1) / R ** 3
        p = np.sqrt(p2 + 0j)
        s = np.where(p2.real > 0, np.sign(p.real * e.real), np.sign(p.imag))
        p = p * np.where(s == 0, 1, s)
        return 1j * p - 1 / R - dp2 / (4 * p2)
    d = 1e-6
    return f(En), (f(En + d) - f(En - d)) / (2 * d)


def bc_rows(P, G, w, c):
    n, N = G.n, P.nu * G.n
    ws = np.arange(G.Ns - 5, G.Ns)
    wt = fd_weights((ws + 0.5) * G.ds, (G.Ns - 0.5) * G.ds, 1) / G.drds(G.s[-1])
    L, dL = logder(P, G, c - w)
    I0, J0, V0, I1, V1 = [], [], [], [], []
    for B in range(10, 14):
        for j in range(G.Nth):
            row = B * n + G.ij(G.Ns - 1, j)
            for wi, x in zip(ws, wt):
                I0.append(row); J0.append(B * n + G.ij(wi, j)); V0.append(x)
            I0.append(row); J0.append(row); V0.append(-L[j] + dL[j] * c - 1.0)      # -1 removes the Dirichlet entry
            I1.append(row); V1.append(-dL[j])
    return sps.csr_matrix((V0, (I0, J0)), shape=(N, N)), sps.csr_matrix((V1, (I1, I1)), shape=(N, N))


def solve(P, G, A, w, c, W0, nk, vprev=None, nit=8):
    cprev, W, res, d, ov, C = c, W0, 1, 1, 0, None
    for it in range(nit if BC else 1):
        M = A
        if BC:
            B0, B1 = bc_rows(P, G, w, cprev)
            M = (A[0] + B0, A[1] + B1, A[2])
        if LM:
            M, C = followL.project(P, M, LM)
        S = Shifted(*M, cprev + float(E('SHIFT', '1e-4')) * 1j)
        w0 = None if W is None else (C.T @ W if C is not None else W)
        q = S.pairs(w0, cprev, nk=nk if W is not None else int(E('NK0', '50')), loose=True)
        del S
        L = []
        for s, x, r in q[:14]:
            if r > 1e-4 or (E('GROW') and s.imag < 0):
                continue
            X = C @ x if C is not None else x
            ov = abs(np.vdot(vprev, normed(P, X))) if vprev is not None else np.exp(-abs(s - c) / 3e-3)
            L.append((ov - 5 * abs(s - c), s, X, r, ov))
        if not L:
            nk = int(nk * 1.5)
            continue
        _, s, W, res, ov = max(L, key=lambda t: t[0])
        d, cprev = abs(s - cprev), s
        if res < 1e-6 and d < 1e-7 + 1e-5 * abs(s.imag):
            break
    return cprev, W, d, ov


def main():
    name, k, c0, bgs = sys.argv[1], int(sys.argv[2]), complex(sys.argv[3]), sys.argv[4:]
    G = SpectralGrid(Ns=int(E('NS', '120')), Nth=int(E('NTH', '10')), R=float(E('RMAX', '60')), b=float(E('BSTR', '4.5')), order=int(E('ORD', '6')))
    fn = '%s/%s.csv' % (E('OUTDIR', '.'), name)
    done = set(l.split(',')[0] for l in open(fn)) if os.path.exists(fn) else set()
    f = open(fn, 'a')
    if not done:
        f.write(H + '\n')
    hist, W, v = [], None, None
    for bg in bgs:
        t0, w, star = time.time(), omega_of(bg), int(bg[-9:-4])
        gc.collect()
        P, A = followL._load(bg, G, k)
        x = star if E('ORDERX') else w
        h = hist[-3:]
        pred = c0 if not h or E('FREE') else sum(c * np.prod([(x - b[0]) / (a - b[0]) for b in h if b[0] != a]) for a, c in h)
        c, W, d, ov = solve(P, G, A, w, pred, W, int(E('NK', '20')), v)
        if v is not None and ov < .4:
            print(name, star, w, 'lost', c, ov, flush=True); break
        U = P.to_physical(W); gv = gauge_violation(P, U, c, rmax=30)
        v = normed(P, W); hist.append((x, c))
        fl, sg = [np.nan, np.nan], 0
        if E('FLUX'):
            from canonical_energy_proca import profile_proca
            r, N, F = profile_proca(P, U, c)
            I = [int(np.argmin(abs(r - float(y)))) for y in E('FLUX').split(',')]
            fl, sg = [-F[i] / N[i] / 2 for i in I], int(-np.sign(c.real * N[I[0]]))
        row = '%d,%.8f,%d,%.9f,%.4e,%.4e,%.4e,%d,%.1e,%.4f,%.0e,%s,%d,%d,%g,%g,%d,%s' % (star, w, k, c.real, c.imag, fl[0], fl[1], sg, gv, ov, d, 'wkb' if BC else 'dirichlet', G.Ns, G.Nth, G.R, G.b, LM, '/'.join(bg.split('/')[-3:]))
        f.write(row + '\n'); f.flush()
        print(row[:120], '%.0fs' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
