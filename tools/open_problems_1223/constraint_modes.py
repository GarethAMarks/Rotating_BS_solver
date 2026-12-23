"""Constraint-violation modes of CCZ4 (covariantZ4 = 1, i.e. kappa1 -> kappa1/alpha; kappa2 = 0; any kappa3) on a stationary background.

usage: constraint_modes.py bg.dat K KAPPA1[,KAPPA1...] shift1,shift2,...     (env as gauge_modes.py, plus KAPPA3, default 1)
The divergence of the Z4 equations gives, with t_a = D_a t = -n_a/alpha,
    D^a D_a Z_b + R_b^c Z_c + D^a (t_a Q_b + t_b Q_a) = 0,    Q_b = kappa1 Z_b - (1 - kappa3) W_b,    W^i = Z^j d_j beta^i  (Cartesian).
W is the part of the Lie derivative of Z^i along the shift that the evolution equation of Gamma-hat^i drops for kappa3 != 1, which breaks
spatial covariance (div beta = 0 for these stars, so its 2/3 div beta part vanishes). For kappa1 = 0, kappa3 = 1 this is the residual-gauge
equation of gauge_modes.py, so a star with growing residual gauge modes also has growing constraint violation in a free evolution unless
the damping removes it."""
import sys, time
import numpy as np
from gauge_modes import GaugeProblem, load, E, SpectralGrid, Shifted
from rot_modes import Field, T, X, Y, Z, add, idx_parity


class ConstraintProblem(GaugeProblem):
    def __init__(self, P, kappa1, kappa3=1.0):
        super().__init__(P)
        if kappa1 == 0 and kappa3 == 1:
            return
        G, gi, one = self.G, self.gi, lambda v: Field(v, 1, 1)
        nz = [(a, c) for a in range(4) for c in range(4) if np.any(gi[a][c].v)]
        z = lambda i: self.jet_unknown(i[0], self.upa[i[0]], self.upe[i[0]])
        Q = {b: z((b,)).scale(kappa1) for b in range(4)}
        if kappa3 != 1:
            a2 = -1 / gi[T][T].v                                                           # alpha^2
            by = Field(gi[T][Y].v * a2, *idx_parity((T, Y)))                               # beta^y on the plane y = 0; beta^x = beta^z = 0
            db = {X: Field(G.deriv(by.v, 'x', by.pax, by.peq), -by.pax, by.peq),
                  Z: Field(G.deriv(by.v, 'z', by.pax, by.peq), by.pax, -by.peq),
                  Y: Field(-by.v / G.x, -by.pax, by.peq)}                                  # d_x beta^y, d_z beta^y, d_y beta^x
            gam = lambda i, j: Field(gi[i][j].v + (by.v ** 2 / a2 if i == j == Y else 0), *idx_parity((i, j)))
            up = {i: add(*[z((j,)).mulf(gam(i, j)) for j in (X, Y, Z) if np.any(gam(i, j).v)]) for i in (X, Y, Z)}
            W = {Y: up[X].mulf(db[X]) + up[Z].mulf(db[Z]), X: up[Y].mulf(db[Y])}
            for b in range(4):
                for i in (X, Y):
                    if np.any(self.g[b][i].v):
                        Q[b] = Q[b] + W[i].mulf(self.g[b][i]).scale(-(1.0 - kappa3))
        q = lambda i: Q[i[0]]
        dq = {(a, b): self.cov(q, a, (b,)) for a in range(4) for b in range(4)}
        boxt = -sum(gi[a][c].v * self.Gam[T][a][c].v for a, c in nz)
        divq = add(*[dq[(a, c)].mulf(gi[a][c]) for a, c in nz])
        for b in range(4):
            s = Q[b].mulf(one(boxt))                                                       # Q_b box t
            for c in range(4):
                if np.any(gi[T][c].v):
                    s = s + dq[(c, b)].mulf(gi[T][c])                                      # t^c D_c Q_b
            for a, c in nz:
                if np.any(self.Gam[T][a][b].v):
                    s = s + Q[c].mulf(gi[a][c]).mulf(self.Gam[T][a][b]).scale(-1.0)        # Q^a D_a t_b
            if b == T:
                s = s + divq                                                               # t_b D^a Q_a
            self.V[b] = self.V[b] + s


if __name__ == '__main__':
    t = time.time()
    G = SpectralGrid(Ns=int(E('NS', '120')), Nth=int(E('NTH', '12')), R=float(E('RMAX', '60')), b=float(E('BSTR', '3')), order=int(E('ORD', '6')))
    k3 = float(E('KAPPA3', '1'))
    P, _ = load(sys.argv[1], G, int(sys.argv[2]), matrices=False)
    for k1 in [float(x) for x in sys.argv[3].split(',')]:
        A = ConstraintProblem(P, k1, k3).matrices()
        out = []
        for s0 in [complex(x) for x in sys.argv[4].split(',')]:
            S = Shifted(*A, s0)
            for s, W, res in S.pairs(nk=int(E('NK0', '80')), loose=True):
                if res < 1e-6 and all(abs(s - x) > 1e-6 for x in out):
                    out.append(s)
            del S
        for s in sorted(out, key=lambda s: -s.imag):
            if s.imag > float(E('IMMIN', '-1')):
                print('constraint k%s kappa1 %g kappa3 %g chi %+.6f %+.6fi' % (sys.argv[2], k1, k3, s.real, s.imag), flush=True)
    print('# %.0fs' % (time.time() - t))
