"""Canonical energy and flux of Dirac-star modes: canonical_energy.py with the spinor matter current.

L_matter = (i/2) [Psibar g^a D_a Psi - (D_a Psibar) g^a Psi - 2 mu Psibar Psi], which gives the T_ab of rot_modes_dirac.py, so
  theta^a(delta) = sqrt(-g) { (i/2) [Psibar g^a dPsi - dPsibar g^a Psi] + (i/4) Lam_bc Psibar g^{abc} Psi },
with Lam_bc the antisymmetric part of e^-1 delta e. The perturbed tetrad is the symmetric one, e = e_0 (1 + h)^(-1/2), for which Lam starts
at second order; it adds -(i/8) (h1.h2)_bc Psibar g^{abc} Psi to the current w^a(1, 2).
Same usage, output and conventions as canonical_energy_proca.py: E = -Re(chi) N (mode ~ e^{i(k phi - chi t)}) and 2 Im(chi) N(r) = -F(r) at
every r is an exact identity that checks both the mode and this file.
Import `profile_dirac(P, U, chi)` -> r, N(r), F(r) for the mode paired with its conjugate."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import canonical_energy as ce
from canonical_energy_proca import _Bg, _NoScalar, ce_current
from rot_modes import SpectralGrid, HIDX, jet_apply
from rot_modes_dirac import UP0, UC0, GC
E = os.environ.get
ein = lambda s, *x: np.einsum(s, *x, optimize=True)


class DiracMode:
    """h_ab, D_c h_ab, dPsi and dPsi^* at the nodes."""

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
        self.p = np.stack([U[(UP0 + c) * n:(UP0 + c + 1) * n] for c in range(4)], 1)
        self.s = np.stack([U[(UC0 + c) * n:(UC0 + c + 1) * n] for c in range(4)], 1)

    def conj(self):
        m = object.__new__(DiracMode)
        m.h, m.dh, m.p, m.s = self.h.conj(), self.dh.conj(), self.s.conj(), self.p.conj()
        return m


def current(P, m1, m2):
    gi, g = P.gim, P.gup
    wg = ce_current(_Bg(P), _NoScalar(m1), _NoScalar(m2))[0]
    bar = lambda s: -ein('nc,cd->nd', s, GC[0])
    sand = lambda l, G, r: ein('nc,nacd,nd->na', l, G, r)

    def dtheta(p, q):
        """delta_p theta^a(delta_q) / sqrt(-g), spinor part"""
        tr = ein('nab,nab->n', gi, p.h)
        dg = 0.5 * tr[:, None, None, None] * g - 0.5 * ein('nac,ncb,nbij->naij', gi, p.h, g)
        qb = bar(q.s)
        return 0.5j * (sand(P.Psib, dg, q.p) - sand(qb, dg, P.Psi) + sand(bar(p.s), g, q.p) - sand(qb, g, p.p))
    # (h1.h2)_bc g^{abc}, with g^{abc} = {g^a, [g^b, g^c]} / 4
    A = ein('nbd,nde,nec->nbc', m1.h, gi, m2.h)
    S = ein('nbc,nbij,ncjk->nik', A - A.transpose(0, 2, 1), g, g) / 2
    ext = -0.125j * 0.5 * (ein('nc,nacd,nde,ne->na', P.Psib, g, S, P.Psi) + ein('nc,ncd,nade,ne->na', P.Psib, S, g, P.Psi))
    if E('NOEXT'):
        ext = 0 * ext
    return wg, dtheta(m1, m2) - dtheta(m2, m1) + ext


def profile_dirac(P, U, chi, parts=False):
    m = DiracMode(P, U, chi)
    ce.current = current
    try:
        r, Ng, Fg, Nm, Fm = ce.profile(P, m.conj(), m)
    finally:
        ce.current = ce_current
    return (r, Ng, Fg, Nm, Fm) if parts else (r, (Ng + Nm).real, (Fg + Fm).real)
