"""Gravitational-wave flux of an eigenmode from the transverse-traceless amplitudes at the outer nodes.

usage: gw_flux.py bg.dat K mode.npz ...       (env as follow.py; RADII)
h_+ = (h_thth - h_phph)/2, h_x = h_thph (orthonormal). A residual Hilbert-gauge wave h = k_(a xi_b) has no leading TT part, so r h_+,x at
large r is gauge invariant. Flux of the symplectic norm N of canonical_energy.py:  F_TT = (Re chi/kappa) 2 pi r^2 int (|h_+|^2 + |h_x|^2) dcos(th),
and Im chi_GW = -F_TT/(2 N) if N is the norm of the source region."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from follow import load, E
from rot_modes import SpectralGrid, HIDX, T, X, Y, Z


def tt(G, U):
    n = G.n
    h = lambda a, b: U[HIDX[(a, b)] * n:(HIDX[(a, b)] + 1) * n]
    s, c = G.sin, G.cos
    hthth = c * c * h(X, X) - 2 * s * c * h(X, Z) + s * s * h(Z, Z)
    return 0.5 * (hthth - h(Y, Y)), c * h(X, Y) - s * h(Y, Z)


def flux(G, U, chi, kappa=8 * np.pi):
    hp, hx = tt(G, U)
    n2 = 2 * G.Nth
    th = (np.arange(G.Nth) + 0.5) * np.pi / n2
    fj = 2 / n2 * (1 - 2 * sum(np.cos(2 * j * th) / (4 * j * j - 1) for j in range(1, G.Nth + 1)))
    e = (np.abs(hp) ** 2 + np.abs(hx) ** 2).reshape(G.Ns, G.Nth) @ (2 * fj)
    return chi.real / kappa * 2 * np.pi * G.r1 ** 2 * e


if __name__ == '__main__':
    G = SpectralGrid(Ns=int(E('NS', '120')), Nth=int(E('NTH', '12')), R=float(E('RMAX', '60')), b=float(E('BSTR', '3')), order=int(E('ORD', '6')))
    for f in sys.argv[3:]:
        d = np.load(f); chi = complex(d['chi']); F = flux(G, d['U'], chi)
        print(f, 'chi', chi)
        for rr in [float(x) for x in E('RADII', '10,20,40,80').split(',')]:
            i = np.argmin(abs(G.r1 - rr))
            print('  r %6.1f  F_TT %.3e   e^{2 Im chi r} F_TT %.3e' % (G.r1[i], F[i], F[i] * np.exp(2 * chi.imag * G.r1[i])))
