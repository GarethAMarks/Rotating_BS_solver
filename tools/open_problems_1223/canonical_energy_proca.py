"""Canonical energy and flux of Proca-star modes: canonical_energy.py with the vector-field matter current.

L_matter = -(1/4) F_ab Fbar^ab - (1/2) mu^2 A_a Abar^a, so theta^a(delta) = -(1/2) (Fbar^ab dA_b + F^ab dAbar_b) sqrt(-g).
Same usage, output and conventions; the canonical energy is E = -Re(chi) N (star ~ e^{i(omega t + m phi)}, mode ~ e^{i(k phi - chi t)}),
and 2 Im(chi) N(r) = -F(r) at every r is an exact identity that checks both the mode and this file.
Import `profile_proca(P, U, chi)` -> r, N(r), F(r) for the mode paired with its conjugate."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import canonical_energy as ce
from rot_modes import SpectralGrid, HIDX, jet_apply
from rot_modes_proca import UA0, UB0
E = os.environ.get
ein = lambda s, *x: np.einsum(s, *x, optimize=True)


class ProcaMode:
    """h_ab, D_c h_ab, dA_a, dAbar_a and dF_ab, dFbar_ab (partial derivatives) at the nodes."""

    def __init__(self, P, U, chi):
        n = P.G.n
        self.h, self.dh = np.zeros((n, 4, 4), complex), np.zeros((n, 4, 4, 4), complex)
        hj = lambda idx: P.jet_unknown(HIDX[idx], P.upa[HIDX[idx]], P.upe[HIDX[idx]])
        for a in range(4):
            for b in range(4):
                self.h[:, a, b] = U[HIDX[a, b] * n:(HIDX[a, b] + 1) * n]
        for c in range(4):
            for a in range(4):
                for b in range(a, 4):
                    self.dh[:, c, a, b] = self.dh[:, c, b, a] = jet_apply(P, P.cov(hj, c, (a, b)), U, chi)

        def side(B0, q):
            J = [P.jet_unknown(B0 + a, P.upa[B0 + a], P.upe[B0 + a], q=q) for a in range(4)]
            d = np.zeros((n, 4, 4), complex)
            for c in range(4):
                for a in range(4):
                    d[:, c, a] = jet_apply(P, P.partial(lambda i: J[i[0]], c, (a,), q), U, chi)
            return np.stack([U[(B0 + a) * n:(B0 + a + 1) * n] for a in range(4)], 1), d - d.transpose(0, 2, 1)
        self.a, self.fa = side(UA0, 1)
        self.b, self.fb = side(UB0, -1)

    def conj(self):
        m = object.__new__(ProcaMode)
        m.h, m.dh = self.h.conj(), self.dh.conj()
        m.a, m.b, m.fa, m.fb = self.b.conj(), self.a.conj(), self.fb.conj(), self.fa.conj()
        return m


class _NoScalar:
    """Stand-in that lets canonical_energy.current be used for its gravitational part."""

    def __init__(self, m):
        n = len(m.h)
        self.h, self.dh, self.a, self.b = m.h, m.dh, np.zeros(n), np.zeros(n)
        self.da = self.db = np.zeros((n, 4))


class _Bg:
    def __init__(self, P):
        zero = type('Z', (), {'v': np.zeros(P.G.n, complex)})
        self.G, self.gi, self.kappa, self.dphi = P.G, P.gi, P.kappa, [zero] * 4


def current(P, m1, m2):
    gi = np.stack([np.stack([P.gi[a][b].v.real for b in range(4)], 1) for a in range(4)], 1)
    wg = ce_current(_Bg(P), _NoScalar(m1), _NoScalar(m2))[0]
    F = np.stack([np.stack([P.F[a][b].v for b in range(4)], 1) for a in range(4)], 1)
    up = lambda x: ein('nac,nbd,ncd->nab', gi, gi, x)
    Fu, Fcu = up(F), up(F.conj())

    def dup(p, F_, Fu_, dF):
        """delta_p (sqrt(-g) F^ab) / sqrt(-g)"""
        H = up(p.h); tr = ein('nab,nab->n', gi, p.h)
        return (0.5 * tr[:, None, None] * Fu_ - ein('nac,nbd,ncd->nab', H, gi, F_) - ein('nac,nbd,ncd->nab', gi, H, F_) + up(dF))

    def dtheta(p, q):
        return -0.5 * (ein('nab,nb->na', dup(p, F.conj(), Fcu, p.fb), q.a) + ein('nab,nb->na', dup(p, F, Fu, p.fa), q.b))
    return wg, dtheta(m1, m2) - dtheta(m2, m1)


ce_current = ce.current


def profile_proca(P, U, chi):
    m = ProcaMode(P, U, chi)
    ce.current = current
    try:
        r, Ng, Fg, Nm, Fm = ce.profile(P, m.conj(), m)
    finally:
        ce.current = ce_current
    return r, (Ng + Nm).real, (Fg + Fm).real


if __name__ == '__main__':
    from followL import load          # tools/k0_dense must be on the path; env as follow.py
    k = int(sys.argv[2])
    G = SpectralGrid(Ns=int(E('NS', '120')), Nth=int(E('NTH', '12')), R=float(E('RMAX', '60')), b=float(E('BSTR', '3')), order=int(E('ORD', '6')))
    P, _ = load(sys.argv[1], G, k, matrices=False)
    for f in sys.argv[3:]:
        d = np.load(f); chi = complex(d['chi'])
        r, N, F = profile_proca(P, d['U'], chi)
        print(f, 'chi %.8f%+.3ei' % (chi.real, chi.imag))
        for rr in [float(x) for x in E('RADII', '5,10,20,30,40,50').split(',')]:
            i = np.argmin(abs(r - rr))
            print('  r %6.1f  N %+.4e  E/|N| %+.2e  Im chi from flux %+.3e' % (r[i], N[i], -chi.real * np.sign(N[i]), -F[i] / N[i] / 2))
