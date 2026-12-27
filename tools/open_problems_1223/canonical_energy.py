"""Canonical energy and radiated flux of a scalar-star eigenmode from the symplectic current.

usage: canonical_energy.py bg.dat K mode.npz [mode.npz ...]      (npz from follow.py with SAVEVEC=1; same NS NTH RMAX BSTR ORD env)

For L = R/(2 kappa) - |dPhi|^2 - U the symplectic current of two solutions of the linearised equations,
  w^a = (1/2kappa) P^{abcdef} (h2_bc D_d h1_ef - h1_bc D_d h2_ef) + d1 theta^a(d2) - d2 theta^a(d1)   (matter),
is conserved. With 1 = complex conjugate of the mode and 2 = the mode, e^{-i chi t}, define
  N(r) = i int_{<r} w^t dV ,  F(r) = i oint_r w^r dS ,   then   2 Im(chi) N(r) = -F(r)   at every r   (exact identity),
and the canonical energy conjugate to t at fixed U(1) phase rotation is E = -Re(chi) N. E < 0 with F > 0 means growth by radiation."""
import os, sys
import numpy as np
from scipy.interpolate import make_interp_spline
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rot_modes import SpectralGrid, HIDX, UA, UB, T, X, Y, Z, jet_apply, Jet
from follow import load
E = os.environ.get


class Mode:
    """h_ab, D_c h_ab, dPhi, dPhi^*, and their gradients at the nodes, for the mode or its conjugate."""

    def __init__(self, P, U, chi):
        n = P.G.n
        self.h = np.zeros((n, 4, 4), complex)
        self.dh = np.zeros((n, 4, 4, 4), complex)
        hj = lambda idx: P.jet_unknown(HIDX[idx], P.upa[HIDX[idx]], P.upe[HIDX[idx]])
        for a in range(4):
            for b in range(4):
                B = HIDX[(a, b)]
                self.h[:, a, b] = U[B * n:(B + 1) * n]
        for c in range(4):
            for a in range(4):
                for b in range(a, 4):
                    v = jet_apply(P, P.cov(hj, c, (a, b)), U, chi)
                    self.dh[:, c, a, b] = self.dh[:, c, b, a] = v
        self.a, self.b = U[UA * n:(UA + 1) * n], U[UB * n:(UB + 1) * n]
        ja = P.jet_unknown(UA, P.upa[UA], P.upe[UA], q=1)
        jb = P.jet_unknown(UB, P.upa[UB], P.upe[UB], q=-1)
        self.da = np.stack([jet_apply(P, P.partial(lambda i: ja, c, (), 1), U, chi) for c in range(4)], 1)
        self.db = np.stack([jet_apply(P, P.partial(lambda i: jb, c, (), -1), U, chi) for c in range(4)], 1)

    def conj(self):
        m = object.__new__(Mode)
        m.h, m.dh = self.h.conj(), self.dh.conj()
        m.a, m.b, m.da, m.db = self.b.conj(), self.a.conj(), self.db.conj(), self.da.conj()
        return m


def current(P, m1, m2):
    """w^a(1, 2), without sqrt(-g): gravity and matter parts."""
    n = P.G.n
    gi = np.stack([np.stack([P.gi[a][b].v.real for b in range(4)], 1) for a in range(4)], 1)
    ein = lambda s, *x: np.einsum(s, *x, optimize=True)
    up2 = lambda h: ein('nac,nbd,ncd->nab', gi, gi, h)

    def Pc(h2, d1):
        """P^{abcdef} h2_bc D_d h1_ef"""
        H = up2(h2); tr = ein('nab,nab->n', gi, h2)
        div = ein('ndf,ndef->ne', gi, d1)             # D^f h_ef
        gt = ein('nef,ndef->nd', gi, d1)              # D_d tr h
        t1 = ein('nae,nfb,ncd,nbc,ndef->na', gi, gi, gi, h2, d1)
        t2 = ein('nad,nef,ndef->na', gi, H, d1)
        t3 = ein('nad,nd->na', H, gt)
        t4 = tr[:, None] * ein('nae,ne->na', gi, div)
        t5 = tr[:, None] * ein('nad,nd->na', gi, gt)
        return t1 - 0.5 * t2 - 0.5 * t3 - 0.5 * t4 + 0.5 * t5
    wg = (Pc(m2.h, m1.dh) - Pc(m1.h, m2.dh)) / (2 * P.kappa)
    d0 = np.stack([F.v for F in P.dphi], 1)
    d0c = d0.conj()

    def dtheta(p, q):
        """delta_p theta^a(delta_q) / sqrt(-g)"""
        tr = ein('nab,nab->n', gi, p.h)
        H = up2(p.h)
        pc = 0.5 * tr[:, None] * ein('nab,nb->na', gi, d0c) - ein('nab,nb->na', H, d0c) + ein('nab,nb->na', gi, p.db)
        pp = 0.5 * tr[:, None] * ein('nab,nb->na', gi, d0) - ein('nab,nb->na', H, d0) + ein('nab,nb->na', gi, p.da)
        return -(pc * q.a[:, None] + pp * q.b[:, None])
    return wg, dtheta(m1, m2) - dtheta(m2, m1)


def profile(P, m1, m2):
    """Cumulative N(r) and F(r) (gravity, matter) at the radial nodes."""
    G = P.G
    g = np.stack([np.stack([P.g[a][b].v.real for b in range(4)], 1) for a in range(4)], 1)
    sg = np.sqrt(-np.linalg.det(g))
    ra = lambda f: f.reshape(G.Ns, G.Nth)
    # theta: Fejer weights for int f sin(theta) dtheta at the 2 Nth midpoint nodes on (0, pi), folded; r: spline antiderivative in s
    n2 = 2 * G.Nth
    th = (np.arange(G.Nth) + 0.5) * np.pi / n2
    fj = 2 / n2 * (1 - 2 * sum(np.cos(2 * j * th) / (4 * j * j - 1) for j in range(1, G.Nth + 1)))
    wth = np.tile(fj, G.Ns)
    out = []
    for w in current(P, m1, m2):
        wt = 1j * w[:, T] * sg
        wr = 1j * (w[:, X] * G.sin + w[:, Z] * G.cos) * sg
        # surface element 2 pi x r dtheta, both hemispheres
        area = 2 * np.pi * G.r ** 2 * wth * 2
        dN = ra(wt * area).sum(1) * G.drds(G.s)
        N = make_interp_spline(np.r_[0, G.s], np.r_[0, dN], k=5).antiderivative()(G.s)
        out += [N, ra(wr * area).sum(1)]
    return G.r1, out[0], out[1], out[2], out[3]


if __name__ == '__main__':
    k = int(sys.argv[2])
    G = SpectralGrid(Ns=int(E('NS', '120')), Nth=int(E('NTH', '12')), R=float(E('RMAX', '60')), b=float(E('BSTR', '3')), order=int(E('ORD', '6')))
    P, _ = load(sys.argv[1], G, k, matrices=False)
    for f in sys.argv[3:]:
        d = np.load(f); chi = complex(d['chi']); m = Mode(P, d['U'], chi)
        r, Ng, Fg, Nm, Fm = profile(P, m.conj(), m)
        N, F = (Ng + Nm).real, (Fg + Fm).real
        L2 = np.sum(np.abs(m.h) ** 2, (1, 2)) + np.abs(m.a) ** 2 + np.abs(m.b) ** 2
        print(f, 'chi %.6f%+.3ei' % (chi.real, chi.imag))
        for rr in [float(x) for x in E('RADII', '5,10,20,30,40,50').split(',')]:
            i = np.argmin(abs(r - rr))
            nrm = abs(Ng + Nm)[i]
            print('  r %5.1f  N %+.3e (grav %+.3e matter %+.3e)  F/N %+.3e  -2Im chi %+.3e' % (r[i], N[i], Ng[i].real, Nm[i].real, F[i] / N[i], -2 * chi.imag))
