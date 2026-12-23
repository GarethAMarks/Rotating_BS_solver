"""Linear stability of Newtonian rotating boson stars with a repulsive quartic term: the full Bogoliubov spectrum.

Gross-Pitaevskii-Poisson, i psi_t = -1/2 lap psi + V psi + g |psi|^2 psi, lap V = 4 pi |psi|^2, N = int |psi|^2 = 1.
This is the weak-field limit of a complex scalar with potential mu^2|phi|^2 + lam |phi|^4 at g = lam M^2/2 (G = mu = 1), with
frequencies chi_physical = M^2 chi. psi = e^{i(m phi - E t)} [ f + u e^{i(k phi - chi t)} + conj(v) e^{-i(k phi - conj(chi) t)} ].
Angular dependence: normalised associated Legendre functions; radial: r x field on one Gauss-Lobatto-Legendre DVR element, so all
operators are symmetric and the eigenproblem is sigma_3 H with H = H^T (exact Hamiltonian structure). The matrix is diagonalised
in full, so no growing mode can be missed within the resolution."""
import numpy as np, scipy.linalg as sl
from numpy.polynomial import legendre as Lg


def gll(n):
    """n+1 Gauss-Lobatto nodes, weights and differentiation matrix on [-1, 1]"""
    c = np.zeros(n + 1); c[n] = 1
    x = np.r_[-1, np.sort(np.real(Lg.legroots(Lg.legder(c)))), 1]
    for _ in range(3):  # polish
        d1, d2 = Lg.legval(x[1:-1], Lg.legder(c)), Lg.legval(x[1:-1], Lg.legder(c, 2)); x[1:-1] -= d1 / d2
    P = Lg.legval(x, c); w = 2 / (n * (n + 1) * P ** 2)
    X = x[:, None] - x[None]; np.fill_diagonal(X, 1)
    D = P[:, None] / P[None] / X; np.fill_diagonal(D, 0)
    D[0, 0] = -n * (n + 1) / 4; D[n, n] = n * (n + 1) / 4
    return x, w, D


def plm(ls, mu, x):
    """normalised associated Legendre functions, int_{-1}^{1} P^2 dx = 1; rows l in ls, columns x"""
    mu = abs(mu); lmax = max(ls); out = {}
    p = np.sqrt(.5) * np.ones_like(x)
    for i in range(1, mu + 1): p = p * np.sqrt((2 * i + 1) / (2 * i)) * np.sqrt(1 - x * x)
    out[mu] = p; pm = np.zeros_like(x)
    for l in range(mu + 1, lmax + 1):
        a = np.sqrt((4 * l * l - 1) / (l * l - mu * mu)); b = np.sqrt(((l - 1) ** 2 - mu * mu) / (4 * (l - 1) ** 2 - 1)) if l > 1 else 0
        pm, p = p, a * (x * p - b * pm); out[l] = p
    return np.array([out[l] for l in ls])


class Star:
    def __init__(s, m, Nr=60, Nl=12, R=60.):
        s.m, s.Nr, s.Nl, s.R = m, Nr, Nl, R
        x, w, D = gll(Nr)
        s.r = (R * (1 + x) / 2)[1:]; s.w = (w * R / 2)[1:]; D = D * 2 / R; W = w * R / 2
        K = (D.T * W) @ D; K = K[1:, 1:]
        s.K = K / np.sqrt(np.outer(s.w, s.w))              # -d^2/dr^2, basis normalised to unit integral; last node = r = R
        s.nr = Nr - 1                                     # fields vanish at R, potentials do not
        nq = 2 * Nl + m + 14; xq, wq = Lg.leggauss(2 * nq); s.xq, s.wq = xq[nq:], 2 * wq[nq:]  # half range, parity used
        s.cache = {}
        s.ang0 = s.ang(m, 0)

    def ang(s, mu, par):
        """l list and basis at the quadrature points; par 0/1 = even/odd about the equator"""
        key = (abs(mu), par)
        if key not in s.cache:
            ls = np.arange(abs(mu) + par, abs(mu) + par + 2 * s.Nl, 2)
            s.cache[key] = (ls, plm(ls, mu, s.xq))
        return s.cache[key]

    def kin(s, ls):
        n = s.nr
        return sl.block_diag(*[s.K[:n, :n] / 2 + np.diag(l * (l + 1) / 2 / s.r[:n] ** 2) for l in ls])

    def green(s, ls):
        """V_l coefficient (r V_l sqrt(w)) from rho: solution of -(rV)'' + l(l+1)/r^2 rV = -4 pi r rho, matched to r^{-l-1} at R"""
        out = []
        for l in ls:
            A = s.K + np.diag(l * (l + 1) / s.r ** 2); A[-1, -1] += l / s.R / s.w[-1]
            out.append(-4 * np.pi * np.linalg.inv(A))
        return out

    def mul(s, a1, F, a2):
        """matrix of multiplication by F(q, r) between two angular bases, same radial node"""
        n = F.shape[1]; M = np.einsum('aq,q,qr,bq->abr', a1, s.wq, F, a2)
        out = np.zeros((a1.shape[0] * n, a2.shape[0] * n)); i = np.arange(n)
        for a in range(a1.shape[0]):
            for b in range(a2.shape[0]): out[a * n + i, b * n + i] = M[a, b]
        return out

    def coup(s, a_field, a_pot, f):
        """C with (C V)= projection of f V onto a_field: rows field dofs, columns V dofs (V stored as r V sqrt(w)); includes node R (zero)"""
        n, nr = s.nr, s.Nr
        M = np.einsum('aq,q,qr,bq->abr', a_field, s.wq, f, a_pot)
        out = np.zeros((a_field.shape[0] * n, a_pot.shape[0] * nr)); i = np.arange(n)
        for a in range(a_field.shape[0]):
            for b in range(a_pot.shape[0]): out[a * n + i, b * nr + i] = M[a, b] * 1.0
        return out

    def grid(s, c, mu_basis):
        """field f(q, r) (true density amplitude: |f|^2 has int 2 pi r^2 dr dx = 1) from coefficients"""
        n = s.nr
        return (mu_basis.T @ c.reshape(-1, n)) / np.sqrt(s.w[:n]) / s.r[:n] / np.sqrt(2 * np.pi)

    # with u = sum c_{l i} P_l(x) delta_i(r)/(r sqrt(w_i) sqrt(2 pi)), <u|u> = |c|^2.  V = sum d_{l i} P_l /(r sqrt w): V stored likewise without 2 pi
    def background(s, g, c=None, E=None, tol=1e-12, verbose=False):
        ls, a = s.ang0; n = s.nr
        lv, av = s.ang(0, 0); G = s.green(lv); T = s.kin(ls); GG = sl.block_diag(*G); s.Gv0 = GG
        def pot(f):
            rho = f ** 2                                   # (q, r)
            d = np.zeros((len(lv), s.Nr)); d[:, :n] = (av * s.wq) @ rho * s.r[:n] * np.sqrt(s.w[:n])
            dv = np.array([G[j] @ d[j] for j in range(len(lv))])
            return (av.T @ dv)[:, :n] / s.r[:n] / np.sqrt(s.w[:n])
        if c is None:                                     # self-consistent iteration from a Gaussian torus
            sg = s.R / 8; F = np.zeros((len(ls), n)); F[0] = s.r[:n] ** (s.m + 1) * np.exp(-s.r[:n] ** 2 / 2 / sg ** 2) * np.sqrt(s.w[:n]); c = (F / np.linalg.norm(F)).ravel()
            V = None
            for it in range(200):
                f = s.grid(c, a); Vn = pot(f) + g * f ** 2; V = Vn if V is None else .5 * V + .5 * Vn
                e, v = sl.eigh(T + s.mul(a, V, a), subset_by_index=[0, 0]); cn = v[:, 0] * np.sign(v[:, 0] @ c)
                if np.linalg.norm(cn - c) < 1e-5: c = cn; break
                c = cn
            E = e[0]
        for it in range(40):                              # Newton in (c, E) at fixed norm
            f = s.grid(c, a); H = T + s.mul(a, pot(f) + g * f ** 2, a)
            res = np.r_[H @ c - E * c, (1 - c @ c) / 2]
            if verbose: print(it, np.linalg.norm(res), E)
            if np.linalg.norm(res) < tol: break
            C = s.coup(a, av, f)
            Jm = H - E * np.eye(len(c)) + s.mul(a, 2 * g * f ** 2, a) + 2 * C @ GG @ C.T
            d = np.linalg.solve(np.block([[Jm, -c[:, None]], [-c[None], np.zeros((1, 1))]]), -res)
            step = min(1, .5 / np.linalg.norm(d[:-1])); c = c + step * d[:-1]; E += step * d[-1]
        assert np.linalg.norm(res) < 1e-8, 'background did not converge: %g' % np.linalg.norm(res)
        s.g, s.c, s.E, s.f, s.V = g, c, E, s.grid(c, a), pot(s.grid(c, a)); s.T = T
        return c, E


    def bdg(s, k, par, vectors=False):
        """all chi of sector k, equatorial parity par (0 even); also the number of negative eigenvalues of the energy form H"""
        m, g, f, n = s.m, s.g, s.f, s.nr
        l1, a1 = s.ang(m + k, par); l2, a2 = s.ang(k - m, par); lv, av = s.ang(k, par)
        if k == 0 and par == 1: lv, av = s.ang(0, 1)
        U = s.V + 2 * g * f ** 2 - s.E
        A, B = s.kin(l1) + s.mul(a1, U, a1), s.kin(l2) + s.mul(a2, U, a2)
        C = s.mul(a1, g * f ** 2, a2)
        G = sl.block_diag(*s.green(lv)); c1, c2 = s.coup(a1, av, f), s.coup(a2, av, f)
        G1 = G @ c1.T; G2 = G @ c2.T
        A += c1 @ G1; B += c2 @ G2; C += c1 @ G2
        H = np.block([[A, C], [C.T, B]]); N1 = A.shape[0]
        S = H.copy(); S[N1:] *= -1
        neg = int((sl.eigvalsh(H) < -1e-9).sum())
        if vectors:
            w, v = sl.eig(S); en = np.real(np.einsum('ij,ij->j', v.conj(), H @ v)); nm = (abs(v[:N1]) ** 2).sum(0) - (abs(v[N1:]) ** 2).sum(0)
            return w, v, en, nm, neg
        return sl.eigvals(S, overwrite_a=True), neg
