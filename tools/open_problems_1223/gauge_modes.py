"""Residual-gauge spectrum of the Hilbert gauge on a stellar background (any matter).

usage: gauge_modes.py bg.dat K shift1,shift2,...     (env as follow.py, plus NK0, IMMIN)
h_ab = D_a xi_b + D_b xi_a keeps V_b = D^a h_ab - D_b h/2 = 0 iff  D^a D_a xi_b + R_b^c xi_c = 0  (four coupled wave equations, solved here
on the same grid and with the same outgoing condition as the full problem). With the matching dPhi every solution also solves the full
perturbation equations, so its chi appears in their spectrum and is not physical, including growing ones: R_b^c acts as a potential."""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from follow import load, E
from rot_modes import SpectralGrid, Problem, idx_parity, T, X, Y, Z
from krylov import Shifted


class GaugeProblem(Problem):
    nu = 4

    def __init__(self, P):
        self.G, self.m, self.omega, self.kaz, self.Gam, self.gi, self.g = P.G, P.m, P.omega, P.kaz, P.Gam, P.gi, P.g
        s = P.upe[0]                      # equatorial parity of h_tt
        self.upa = np.array([idx_parity((a,))[0] * (-1) ** self.kaz for a in range(4)])
        self.upe = np.array([idx_parity((a,))[1] * s for a in range(4)])
        xi = lambda i: self.jet_unknown(i[0], self.upa[i[0]], self.upe[i[0]])
        c1, c2 = {}, {}

        def D(i):
            if i not in c1:
                c1[i] = self.cov(xi, i[0], (i[1],))
            return c1[i]

        def DD(d, c, a):
            if (d, c, a) not in c2:
                c2[(d, c, a)] = self.cov(D, d, (c, a))
            return c2[(d, c, a)]
        self.V = []
        for b in range(4):
            v = None
            for a in range(4):
                for c in range(4):
                    if not np.any(self.gi[a][c].v):
                        continue
                    # D^a (D_a xi_b + D_b xi_a) - D_b D^c xi_c
                    t = DD(a, c, b) + DD(a, b, c) - DD(b, a, c)
                    t = t.mulf(self.gi[a][c])
                    v = t if v is None else v + t
            self.V.append(v)

    def row_jets(self):
        return self.V

    def spectral_setup(self):
        k = self.kaz
        self.w_n = np.array([k, k + 1, k - 1, k])
        self.w_pe = self.upe.copy()
        self.reg_map = {T: ((T, 1.0, 0),), Z: ((Z, 1.0, 0),), X: ((X, .5, 0), (Y, .5, 0)), Y: ((X, -.5j, 0), (Y, .5j, 0))}


def gauge_spectrum(P, shifts, nk=60, rtol=1e-6):
    A = GaugeProblem(P).matrices()
    out = []
    for s0 in shifts:
        S = Shifted(*A, s0)
        for s, W, res in S.pairs(nk=nk, loose=True):
            if res < rtol and all(abs(s - x) > 1e-6 for x in out):
                out.append(s)
        del S
    return out


if __name__ == '__main__':
    t = time.time()
    G = SpectralGrid(Ns=int(E('NS', '120')), Nth=int(E('NTH', '12')), R=float(E('RMAX', '60')), b=float(E('BSTR', '3')), order=int(E('ORD', '6')))
    P, _ = load(sys.argv[1], G, int(sys.argv[2]), matrices=False)
    for s in sorted(gauge_spectrum(P, [complex(x) for x in sys.argv[3].split(',')], int(E('NK0', '80'))), key=lambda s: -s.imag):
        if s.imag > float(E('IMMIN', '-1')):
            print('gauge k%s chi %+.6f %+.6fi' % (sys.argv[2], s.real, s.imag))
    print('# %.0fs' % (time.time() - t))
