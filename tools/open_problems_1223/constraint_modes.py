"""Constraint-violation modes of Z4/CCZ4 (covariant kappa1, i.e. kappa1 -> kappa1/alpha; kappa2 = 0) on a stationary background.

usage: constraint_modes.py bg.dat K KAPPA1 shift1,shift2,...     (env as gauge_modes.py)
The divergence of the Z4 equations gives  D^a D_a Z_b + R_b^c Z_c - D^a (u_a Z_b + u_b Z_a) = 0,  u_a = (kappa1/alpha) n_a = -kappa1 D_a t.
For kappa1 = 0 this is the residual-gauge equation of gauge_modes.py, so a star with growing residual gauge modes also has growing
constraint violation in a free evolution unless the damping removes it."""
import sys, time
import numpy as np
from gauge_modes import GaugeProblem, load, E, SpectralGrid, Shifted
from rot_modes import Field, T, add


class ConstraintProblem(GaugeProblem):
    def __init__(self, P, kappa1):
        super().__init__(P)
        if kappa1 == 0:
            return
        nz = [(a, c) for a in range(4) for c in range(4) if np.any(self.gi[a][c].v)]
        z = lambda i: self.jet_unknown(i[0], self.upa[i[0]], self.upe[i[0]])
        dz = {(a, b): self.cov(z, a, (b,)) for a in range(4) for b in range(4)}
        up = lambda j, a, c, s: j.mulf(self.gi[a][c]).scale(s)
        divu = kappa1 * sum(self.gi[a][c].v * self.Gam[T][a][c].v for a, c in nz)          # D^a u_a
        one = lambda v: Field(v, 1, 1)
        divz = add(*[up(dz[(a, c)], a, c, 1.0) for a, c in nz])
        for b in range(4):
            q = z((b,)).mulf(one(divu))                                                    # Z_b D^a u_a
            for c in range(4):
                if np.any(self.gi[T][c].v):
                    q = q + up(dz[(c, b)], T, c, -kappa1)                                  # u^c D_c Z_b
            for a, c in nz:
                if np.any(self.Gam[T][a][b].v):
                    q = q + up(z((c,)), a, c, kappa1).mulf(self.Gam[T][a][b])              # Z^a D_a u_b
            if b == T:
                q = q + divz.scale(-kappa1)                                                # u_b D^a Z_a
            self.V[b] = self.V[b] + q.scale(-1.0)


if __name__ == '__main__':
    t = time.time()
    G = SpectralGrid(Ns=int(E('NS', '120')), Nth=int(E('NTH', '12')), R=float(E('RMAX', '60')), b=float(E('BSTR', '3')), order=int(E('ORD', '6')))
    k1 = float(sys.argv[3])
    P, _ = load(sys.argv[1], G, int(sys.argv[2]), matrices=False)
    A = ConstraintProblem(P, k1).matrices()
    out = []
    for s0 in [complex(x) for x in sys.argv[4].split(',')]:
        S = Shifted(*A, s0)
        for s, W, res in S.pairs(nk=int(E('NK0', '80')), loose=True):
            if res < 1e-6 and all(abs(s - x) > 1e-6 for x in out):
                out.append(s)
        del S
    for s in sorted(out, key=lambda s: -s.imag):
        if s.imag > float(E('IMMIN', '-1')):
            print('constraint k%s kappa1 %g chi %+.6f %+.6fi' % (sys.argv[2], k1, s.real, s.imag))
    print('# %.0fs' % (time.time() - t))
