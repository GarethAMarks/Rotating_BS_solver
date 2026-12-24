"""Triangular truncation and Galerkin projection for the spectral angular grid of rot_modes.py.

With N_theta functions for every azimuthal number n and collocation at N_theta angles, the basis P_l^|n| is ill conditioned for large |n|
(condition number 1e10 at |n| = 8, N_theta = 28): near the axis the equations have size sin^|n|(theta), and rounding or interpolation errors
of the background there are amplified. Scalar stars with m = 6 have |n| = m + k = 8 in the k = 2 sector and no usable mode without this cure.
Here each unknown keeps N_theta - |n|/2 - drop functions (the same l_max for all n), and each equation, combined to a definite
helicity, is projected on the same functions with the quadrature weights of the collocation angles instead of being imposed pointwise."""
import numpy as np
import scipy.sparse as sps
from rot_modes import HIDX, NS, SLOT_NT, T, X, Y, Z, fd_weights


def fejer(M):
    """Weights of int_0^pi f(theta) sin(theta) dtheta at theta_j = (j + 1/2) pi / M."""
    th = (np.arange(M) + 0.5) * np.pi / M
    k = np.arange(1, M // 2 + 1)
    return 2.0 / M * (1 - 2 * np.sum(np.cos(2 * np.outer(th, k)) / (4 * k ** 2 - 1), axis=1))


def helicity_rows(P):
    """Matrix (block level) taking the Cartesian components in the slots of the unknowns to the helicity components W of spectral_setup."""
    C = np.zeros((P.nu, P.nu), complex)
    for B in range(P.nu):
        for Bw, a, q in P.reg_terms(B):
            assert q == 0
            C[B, Bw] += a
    return np.linalg.inv(C)


def truncate(P, mats, drop=0, metric=0):
    """Returns the projected (A0, A1, A2) and the matrix R with W = R W'.  metric > 0: the ten metric unknowns keep at most that many
    functions; the metric answers to sources at a thin wall smoothly, and this cuts the memory of the factorisation several times."""
    G = P.G
    Ns, Nth, n = G.Ns, G.Nth, G.n
    assert G.ij(0, 1) == 1 and G.ij(1, 0) == Nth            # theta runs fastest
    w = 2 * fejer(2 * Nth)[:Nth]
    L, R = [], []
    inner = sps.diags((np.arange(Ns) < Ns - 1).astype(float))
    last = sps.diags((np.arange(Ns) == Ns - 1).astype(float))
    for B in range(P.nu):
        N = Nth - (abs(int(P.w_n[B])) + 1) // 2 - drop
        if metric and B < 10:
            N = min(N, metric)
        Yv = G.basis(P.w_n[B], P.w_pe[B])[1][0][:, :N]
        E = np.eye(Nth)[:, :N]
        R.append(sps.kron(sps.identity(Ns), sps.csr_matrix(E)))
        L.append((sps.kron(inner, sps.csr_matrix(Yv.T * w)), sps.kron(last, sps.csr_matrix(E.T))))
    H = sps.kron(sps.csr_matrix(helicity_rows(P)), sps.identity(n), format='csr')
    Li, Lo, R = sps.block_diag([l[0] for l in L]), sps.block_diag([l[1] for l in L]), sps.block_diag(R, format='csr')
    Lt = (Li @ H + Lo).tocsr()
    return [(Lt @ A @ R).tocsr() for A in mats], R.astype(complex)


def assemble(P, drop=0, metric=0):
    """Same matrices as truncate(P, P.matrices(), drop, metric), assembled and projected equation by equation: a fraction of the memory."""
    G = P.G
    Ns, Nth, nu = G.Ns, G.Nth, P.nu
    if P.reg_map is None:
        P.spectral_setup()
    w = 2 * fejer(2 * Nth)[:Nth]
    H = helicity_rows(P)
    inner = sps.diags((np.arange(Ns) < Ns - 1).astype(float))
    num, L, E = [], [], []
    for B in range(nu):
        N = Nth - (abs(int(P.w_n[B])) + 1) // 2 - drop
        num.append(min(N, metric) if metric and B < 10 else N)
        Yv = G.basis(P.w_n[B], P.w_pe[B])[1][0][:, :num[B]]
        L.append(sps.kron(inner, sps.csr_matrix(Yv.T * w), format='csr'))
        E.append(sps.kron(sps.identity(Ns), sps.csr_matrix(np.eye(Nth)[:, :num[B]]), format='csr'))
    bl = [[[None] * nu for _ in range(nu)] for _ in range(3)]
    Dm = {}
    for A, J in enumerate(P.row_jets()):
        Jt = J.total(G.x, nu)
        row = {}
        for B in range(nu):
            for s in range(NS):
                c = Jt[:, B, s]
                if not np.any(c):
                    continue
                nt = SLOT_NT[s]
                for Bw, al, q in P.reg_terms(B):
                    key = P.col_key(B, s, q, Bw) + (num[Bw],)
                    if key not in Dm:
                        Dm[key] = (P.col_matrix(B, s, q, Bw) @ E[Bw]).tocsr()
                    M = sps.diags(c * (-1j) ** nt * al) @ Dm[key]
                    row[nt, Bw] = row[nt, Bw] + M if (nt, Bw) in row else M
        for (nt, Bw), M in row.items():
            for C in range(nu):
                if abs(H[C, A]) > 1e-14:
                    X = H[C, A] * (L[C] @ M)
                    bl[nt][C][Bw] = X if bl[nt][C][Bw] is None else bl[nt][C][Bw] + X
        G._D.clear()
    del Dm
    # outer boundary, on the coefficients: outgoing waves for the metric, zero for the matter
    wi = np.arange(Ns - 5, Ns)
    wt = fd_weights((wi + 0.5) * G.ds, (Ns - 0.5) * G.ds, 1) / G.drds(G.s[-1])
    last = np.zeros(Ns)
    last[-1] = 1
    for B in range(nu):
        I = sps.identity(num[B])
        b0 = sps.lil_matrix((Ns, Ns))
        if B < 10:
            b0[Ns - 1, wi] = wt
            b0[Ns - 1, Ns - 1] += 1.0 / G.r1[-1]
            bl[1][B][B] = bl[1][B][B] + sps.kron(sps.diags(-1j * last), I) if bl[1][B][B] is not None else sps.kron(sps.diags(-1j * last), I)
        else:
            b0[Ns - 1, Ns - 1] = 1.0
        bl[0][B][B] = bl[0][B][B] + sps.kron(b0, I)
        for p in range(3):
            if bl[p][B][B] is None:
                bl[p][B][B] = sps.csr_matrix((Ns * num[B],) * 2)
    out = []
    for p in range(3):
        out.append(sps.bmat(bl[p], format='csr').astype(complex))
        bl[p] = None
    return out, sps.block_diag(E, format='csr').astype(complex)
