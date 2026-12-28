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
        c = int((ls <= (Lmax[B] if np.ndim(Lmax) else Lmax)).sum())
        Q = np.linalg.qr(Y[0][:, :c])[0]
        Rb.append(sps.kron(I, sps.csr_matrix(Q.T), format='csr'))
        Cb.append(sps.kron(I, sps.csr_matrix(np.eye(Nt)[:, :c]), format='csr'))
    L, C = sps.block_diag(Rb, format='csr') @ Mi, sps.block_diag(Cb, format='csr')
    oc = np.tile(np.arange(n) // Nt == G.Ns - 1, nu)          # outer-boundary rows act on the coefficients: select, do not project
    keep = np.asarray(C.T @ oc.astype(float)) > 0.5
    d = lambda x: sps.diags(x.astype(float))
    L = d(~keep) @ L @ d(~oc) + d(keep) @ C.T @ d(oc)
    return tuple((L @ a.tocsr() @ C).tocsr() for a in A), C


def dirac_lmax(P, L):
    """The Dirac equation couples degree l of the two upper components to l +- 1 of the lower ones. If the highest degree kept belongs
    to the upper components, that harmonic has no partner and gives a dense ladder of false real modes (each sits on one sphere, at the
    local rest energy, and moves with the radial grid) all over |chi| < mu - omega, which hides the physical modes from a search.
    Return L or L + 1 so that the highest degree belongs to the lower components."""
    from rot_modes_dirac import UP0
    ls = P.G.basis(P.w_n[UP0], P.w_pe[UP0])[0]
    return L + 1 if (int(ls[0]) - L) % 2 == 0 else L


def dirac_lmax_split(P, L, flip):
    """Highest degree per unknown. As dirac_lmax, but with flip=True the conjugate spinor dPsi^* ends with its upper components instead. Its physical
    frequency is omega - Re chi; when that is negative (Re chi > omega, very compact stars) the harmonic without a partner that sits on a sphere
    sqrt(f) = |omega - Re chi| is the one of the lower components."""
    Lm = dirac_lmax(P, L); out = [Lm] * P.nu
    if flip:
        for B in range(14, 18):
            top = int(P.G.basis(P.w_n[14], P.w_pe[14])[0][0])
            Lu = Lm - (Lm - top) % 2                      # largest degree <= Lm of the upper components
            out[B] = Lu if B < 16 else Lu - 1
    return out


_load = follow.load


def load(bg, G, k, matrices=True):
    P, A = _load(bg, G, k, matrices)
    if A is None or not LM:
        return P, A
    A, C = project(P, A, dirac_lmax(P, LM) if P.nu == 18 and os.environ.get('LPAIR', '1') == '1' else LM)
    lift = P.to_physical
    P.to_physical = lambda W: lift(C @ W)
    return P, A


follow.load = load
if __name__ == '__main__':
    follow.main()
