"""One-factorisation Krylov solver for the quadratic eigenproblem A0 + s A1 + s^2 A2.

ARPACK with a random start needs several hundred solves in the dense spectra of compact stars. Following a branch needs one
eigenpair, and the eigenvector of the neighbouring star is an excellent start vector: a single Arnoldi sweep of nk ~ 20-30
solves without restart converges it. With v0=None (random start, nk ~ 60-80) the same routine scans the neighbourhood of a shift.
Every returned pair has a relative residual |Q(s) W| / (|A0 W| + |s A1 W| + |s^2 A2 W|) below rtol."""
import os
import numpy as np
import scipy.linalg as sla
from zpardiso import ZPardiso


class Shifted:
    def __init__(self, A0, A1, A2, s0):
        self.A, self.s0, self.n = (A0.tocsr(), A1.tocsr(), A2.tocsr()), s0, A0.shape[0]
        # The factorisation pivots statically. With the default perturbation 1e-13 of tiny pivots the solve of a solitonic star at
        # N_theta = 24 has a relative residual > 1 and no mode converges; with 1e-8 two refinement steps give 1e-9.
        self.lu = ZPardiso((A0 + s0 * A1 + s0 ** 2 * A2).tocsr(), iterative_refinement=int(os.environ.get('IREF', '2')),
                           perturb=int(os.environ.get('PIV', '8')))

    def op(self, v):
        n, s0, (A0, A1, A2) = self.n, self.s0, self.A
        x1, x2 = v[:n], v[n:]
        y1 = self.lu.solve(-(A2 @ (x2 + s0 * x1)) - A1 @ x1)
        return np.concatenate([y1, x1 + s0 * y1])

    def pairs(self, v0=None, chi0=None, nk=30, rtol=1e-7, seed=0, loose=False):
        """Converged (chi, W, residual), nearest to the shift first. v0: approximate eigenvector W, chi0 its eigenvalue.
        loose: return unconverged Ritz pairs too (to choose the next shift)."""
        n = self.n
        if v0 is None:
            rng = np.random.default_rng(seed)
            # random but smooth-ish start: one application of the operator to noise
            v = self.op(rng.standard_normal(2 * n) + 1j * rng.standard_normal(2 * n))
        else:
            v = np.concatenate([v0, chi0 * v0])
            # a start vector that is already an eigenvector to round-off breaks the recursion down and returns noisy Ritz
            # vectors: mix in 1% of a filtered random vector
            rng = np.random.default_rng(seed)
            u = self.op(rng.standard_normal(2 * n) + 1j * rng.standard_normal(2 * n))
            v = v / np.linalg.norm(v) + 0.01 * u / np.linalg.norm(u)
        V = np.zeros((nk + 1, 2 * n), complex)
        H = np.zeros((nk + 1, nk), complex)
        V[0] = v / np.linalg.norm(v)
        m = nk
        for j in range(nk):
            w = self.op(V[j])
            for _ in range(2):
                c = V[:j + 1].conj() @ w
                w -= c @ V[:j + 1]
                H[:j + 1, j] += c
            H[j + 1, j] = np.linalg.norm(w)
            if abs(H[j + 1, j]) < 1e-14 * abs(H[:j + 1, :j + 1]).max():
                m = j + 1
                break
            V[j + 1] = w / H[j + 1, j]
        nu, Y = sla.eig(H[:m, :m])
        A0, A1, A2 = self.A
        out = []
        for i in np.argsort(-abs(nu)):
            est = abs(H[m, m - 1] * Y[m - 1, i]) / max(abs(nu[i]), 1e-300) if m == nk else 0.0
            if est > (0.3 if loose else 1e-3):
                continue
            s = self.s0 + 1.0 / nu[i]
            W = Y[:, i] @ V[:m, :n]
            a, b, c = A0 @ W, s * (A1 @ W), s * s * (A2 @ W)
            res = np.linalg.norm(a + b + c) / (np.linalg.norm(a) + np.linalg.norm(b) + np.linalg.norm(c))
            if loose or res < rtol:
                out.append((s, W, res))
        return out
