"""Is an eigenmode a coordinate transformation?  gauge_content.py bg.dat K mode.npz ...   (env as follow.py; Proca and Dirac: h_ab only)

Least-squares fit of the mode by h_ab = D_a xi_b + D_b xi_a, dPhi = xi^c d_c Phi0 + i lam Phi0 (time dependence e^{-i chi t}, azimuthal k), xi expanded
in the axis-regular basis of the mode grid. Prints the relative misfit |U - U_gauge|/|U| for r < RFIT (h and matter separately).
A pure-gauge mode gives a misfit at the discretisation level, a physical one a misfit of order one."""
import os, sys
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from follow import load, E
from rot_modes import SpectralGrid, HIDX, HCOMP, UA, UB, T, X, Y, Z


def fit(P, U, chi, rfit=40.0):
    G, n, k = P.G, P.G.n, P.kaz
    dg = sps.diags
    I = lambda s: 1j * s
    es = 1 if P.upe[HIDX[(T, T)]] == 1 else -1
    # xi_a = sum over spectral unknowns c: (t, +, -, z)
    num = {0: k, 1: k + 1, 2: k - 1, 3: k}
    par = {0: es, 1: es, 2: es, 3: -es}
    combo = {T: {0: 1.0}, Z: {3: 1.0}, X: {1: .5, 2: .5}, Y: {1: -.5j, 2: .5j}}
    zero = sps.csr_matrix((n, n), dtype=complex)

    def op(a, nx, nz, w=None):
        """row of 4 blocks: d_x^nx d_z^nz xi_a, multiplied by the vector w"""
        r = [zero] * 4
        for c, al in combo[a].items():
            M = al * G.Dspec(nx, nz, num[c], par[c])
            r[c] = (dg(w) @ M) if w is not None else M
        return r

    def plus(*rs):
        return [sum((r[c] for r in rs[1:]), rs[0][c]) for c in range(4)]

    def d(a, b):
        """partial_a xi_b"""
        if a == T:
            return op(b, 0, 0, np.full(n, -1j * chi))
        if a == X:
            return op(b, 1, 0)
        if a == Z:
            return op(b, 0, 1)
        out = op(b, 0, 0, 1j * k / G.x + 0 * G.x)
        if b == X:
            out = plus(out, op(Y, 0, 0, -1 / G.x + 0j))
        elif b == Y:
            out = plus(out, op(X, 0, 0, 1 / G.x + 0j))
        return out
    rows, rhs, wts = [], [], []
    cell = np.sqrt(G.r * G.drds(np.repeat(G.s, G.Nth))) * (G.r < rfit)
    for B, (a, b) in enumerate(HCOMP):
        r = plus(d(a, b), d(b, a), *[op(c, 0, 0, -2 * P.Gam[c][a][b].v) for c in range(4)])
        rows.append(r + [sps.csr_matrix((n, 1), dtype=complex)]); rhs.append(U[B * n:(B + 1) * n])
    scalar = P.nu == 12
    for B, sgn in ((UA, 1), (UB, -1)) if scalar else ():
        dph = [f.v if sgn == 1 else f.v.conj() for f in P.dphi]
        gi = P.gi
        r = plus(*[op(c, 0, 0, sum(gi[c][e].v * dph[e] for e in range(4))) for c in range(4)])
        ph = P.phi.v if sgn == 1 else P.phi.v.conj()
        rows.append(r + [sps.csr_matrix((1j * sgn * ph * (k == 0))[:, None])]); rhs.append(U[B * n:(B + 1) * n])
    M = sps.bmat(rows, format='csr'); y = np.concatenate(rhs); w = np.tile(cell, len(rows))
    # weight the matter rows so that h and matter count equally
    if not scalar:
        w = w[:10 * n]
    nh, nm = np.linalg.norm((w * y)[:10 * n]), np.linalg.norm((w * y)[10 * n:])
    w[10 * n:] *= nh / nm if scalar else 1
    Mw = dg(w) @ M; yw = w * y
    sc = 1 / np.sqrt(np.asarray(abs(Mw).power(2).sum(0)).ravel() + 1e-30)
    Mw = (Mw @ dg(sc)).tocsc()
    m = Mw.shape[1]
    # augmented system (better conditioned than the normal equations), Tikhonov 1e-10
    K = sps.bmat([[sps.identity(len(yw)), Mw], [Mw.conj().T, -1e-10 * sps.identity(m)]], format='csc')
    sol = spla.splu(K).solve(np.concatenate([yw, np.zeros(m)]))
    res = yw - Mw @ sol[len(yw):]
    return np.linalg.norm(res[:10 * n]) / np.linalg.norm(yw[:10 * n]), np.linalg.norm(res[10 * n:]) / np.linalg.norm(yw[10 * n:]) if scalar else np.nan


if __name__ == '__main__':
    k = int(sys.argv[2])
    G = SpectralGrid(Ns=int(E('NS', '120')), Nth=int(E('NTH', '12')), R=float(E('RMAX', '60')), b=float(E('BSTR', '3')), order=int(E('ORD', '6')))
    P, _ = load(sys.argv[1], G, k, matrices=False)
    for f in sys.argv[3:]:
        d = np.load(f); chi = complex(d['chi'])
        rh, rm = fit(P, d['U'], chi, float(E('RFIT', '30')))
        print('%s chi %.6f%+.6fi  misfit to pure gauge: h %.3f  matter %.3f' % (os.path.basename(f), chi.real, chi.imag, rh, rm), flush=True)
