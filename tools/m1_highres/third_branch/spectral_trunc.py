"""Triangular truncation and Galerkin projection for the spectral angular grid of rot_modes.py.

With N_theta functions for every azimuthal number n and collocation at N_theta angles, the basis P_l^|n| is ill conditioned for large |n|
(condition number 1e10 at |n| = 8, N_theta = 28): near the axis the equations have size sin^|n|(theta), and rounding or interpolation errors
of the background there are amplified. Scalar stars with m = 6 have |n| = m + k = 8 in the k = 2 sector and no usable mode without this cure.
Here each unknown keeps N_theta - |n|/2 - drop functions (the same l_max for all n), and each equation, combined to a definite
helicity, is projected on the same functions with the quadrature weights of the collocation angles instead of being imposed pointwise."""
import numpy as np
import scipy.sparse as sps
from rot_modes import HIDX, T, X, Y, Z


def fejer(M):
    """Weights of int_0^pi f(theta) sin(theta) dtheta at theta_j = (j + 1/2) pi / M."""
    th = (np.arange(M) + 0.5) * np.pi / M
    k = np.arange(1, M // 2 + 1)
    return 2.0 / M * (1 - 2 * np.sum(np.cos(2 * np.outer(th, k)) / (4 * k ** 2 - 1), axis=1))


def helicity_rows(P):
    """Matrix (block level) taking the Cartesian components in the slots of the unknowns to the helicity components W of spectral_setup."""
    C = np.zeros((P.nu, P.nu), complex)
    for B in range(P.nu):
        for Bw, a, q in P.reg_terms(B):
            assert q == 0
            C[B, Bw] += a
    return np.linalg.inv(C)


def truncate(P, mats, drop=0):
    """Returns the projected (A0, A1, A2) and the matrix R with W = R W'."""
    G = P.G
    Ns, Nth, n = G.Ns, G.Nth, G.n
    assert G.ij(0, 1) == 1 and G.ij(1, 0) == Nth            # theta runs fastest
    w = 2 * fejer(2 * Nth)[:Nth]
    L, R = [], []
    inner = sps.diags((np.arange(Ns) < Ns - 1).astype(float))
    last = sps.diags((np.arange(Ns) == Ns - 1).astype(float))
    for B in range(P.nu):
        N = Nth - (abs(int(P.w_n[B])) + 1) // 2 - drop
        Yv = G.basis(P.w_n[B], P.w_pe[B])[1][0][:, :N]
        E = np.eye(Nth)[:, :N]
        R.append(sps.kron(sps.identity(Ns), sps.csr_matrix(E)))
        L.append((sps.kron(inner, sps.csr_matrix(Yv.T * w)), sps.kron(last, sps.csr_matrix(E.T))))
    H = sps.kron(sps.csr_matrix(helicity_rows(P)), sps.identity(n), format='csr')
    Li, Lo, R = sps.block_diag([l[0] for l in L]), sps.block_diag([l[1] for l in L]), sps.block_diag(R, format='csr')
    Lt = (Li @ H + Lo).tocsr()
    return [(Lt @ A @ R).tocsr() for A in mats], R.astype(complex)
