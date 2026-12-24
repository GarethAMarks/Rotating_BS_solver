"""follow.py with the truncated angular basis of quartic_quench/gr/sweepL.py (same arguments and environment).
LMAX = highest l kept (use NTH = LMAX/2+4); LMAX=0 is the plain square collocation. Needed for compact stars with large m,
where square collocation in theta converges slowly."""
import os, sys
import numpy as np
import scipy.sparse as sps
_t = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path[:0] = [_t + '/open_problems_1223', _t + '/quartic_quench/gr', _t]
import follow
import fastmat
fastmat.install()
LM = int(os.environ.get('LMAX', '0'))


def project(P, A, Lmax):
    G, n, Nt, nu = P.G, P.G.n, P.G.Nth, P.nu
    M = np.zeros((nu, nu), complex)
    for B in range(nu):
        for (Bw, al, q) in P.reg_map[B]:
            M[B, Bw] += al
    Mi = sps.kron(sps.csr_matrix(np.linalg.inv(M)), sps.identity(n), format='csr')
    Rb, Cb, I = [], [], sps.identity(G.Ns)
    for B in range(nu):
        ls, Y = G.basis(P.w_n[B], P.w_pe[B])
        c = int((ls <= Lmax).sum())
        Q = np.linalg.qr(Y[0][:, :c])[0]
        Rb.append(sps.kron(I, sps.csr_matrix(Q.T), format='csr'))
        Cb.append(sps.kron(I, sps.csr_matrix(np.eye(Nt)[:, :c]), format='csr'))
    L, C = sps.block_diag(Rb, format='csr') @ Mi, sps.block_diag(Cb, format='csr')
    oc = np.tile(np.arange(n) // Nt == G.Ns - 1, nu)          # outer-boundary rows act on the coefficients: select, do not project
    keep = np.asarray(C.T @ oc.astype(float)) > 0.5
    d = lambda x: sps.diags(x.astype(float))
    L = d(~keep) @ L @ d(~oc) + d(keep) @ C.T @ d(oc)
    return tuple((L @ a.tocsr() @ C).tocsr() for a in A), C


_load = follow.load


def load(bg, G, k, matrices=True):
    P, A = _load(bg, G, k, matrices)
    if A is None or not LM:
        return P, A
    A, C = project(P, A, LM)
    lift = P.to_physical
    P.to_physical = lambda W: lift(C @ W)
    return P, A


follow.load = load
if __name__ == '__main__':
    follow.main()
