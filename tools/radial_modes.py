#!/usr/bin/env python3
"""Radial (l = 0) oscillation modes of spherical boson stars from linear perturbation theory.

Method
------
Spherical metric in polar-areal gauge, ds^2 = -alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega^2, and a complex
scalar with the solver's normalisation, L = -g^{ab} d_a Phi^* d_b Phi - U(|Phi|^2), kappa = 8 pi G, G = 1.
The time-dependent problem is written in fully constrained form:

    d_t psi = (alpha/a) P - i w psi
    d_t P   = r^-2 d_r(r^2 (alpha/a) d_r psi) - alpha a U'(|psi|^2) psi - i w P

in the frame co-rotating with the background phase (Phi = e^{i w t} psi, Pi = (a/alpha) d_t Phi = e^{i w t} P),
where at every instant a(r) comes from the Hamiltonian constraint (written for the mass function m(r),
a^2 = 1/(1 - 2m/r), dm/dr = 4 pi r^2 rho) and alpha(r) from the polar slicing condition, normalised to
alpha a = 1 at the outer boundary.  The stationary star is a fixed point of this system.  Its linearisation
d_t x = J x (x = Re/Im of psi and P on the grid) has eigenvalues lambda = -i sigma: stable stars have pairs
+-i sigma, the fundamental radial mode is the lowest sigma > 0, and at the mass maximum sigma^2 -> 0, after
which a real pair +-|lambda| (instability) appears.  There is always one zero mode, the U(1) phase.

Discretisation: staggered grid r_i = (i+1/2) h, conservative second-order differences, implicit midpoint
quadrature for m and alpha.  J is built by central differences of the right-hand side and diagonalised
densely.  Both the background and J use the same discrete operator, so the background is an exact discrete
fixed point.  Errors are O(h^2); `richardson()` combines two grids.

Usage:  python3 radial_modes.py  (runs a small mini-boson-star scan)
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import scipy.linalg as sla

PI4 = 4.0 * np.pi


class Potential:
    """U(x), x = |psi|^2, in the solver's conventions (potentials.cpp)."""

    def __init__(self, kind="mini", mu=1.0, lam=0.0, sigma=0.05):
        self.kind, self.mu2, self.lam, self.sigma2 = kind, mu * mu, lam, sigma * sigma

    def U(self, x):
        if self.kind == "repulsive":
            return self.mu2 * x + self.lam * x * x
        if self.kind == "solitonic":
            return self.mu2 * x * (1 - 2 * x / self.sigma2) ** 2
        return self.mu2 * x

    def dU(self, x):  # dU/dx
        if self.kind == "repulsive":
            return self.mu2 + 2 * self.lam * x
        if self.kind == "solitonic":
            b = 1 - 2 * x / self.sigma2
            return self.mu2 * (b * b - 4 * x * b / self.sigma2)
        return self.mu2 + 0 * x


class RadialProblem:
    def __init__(self, pot, R=60.0, N=600):
        self.pot, self.R, self.N = pot, R, N
        self.h = R / N
        self.r = (np.arange(N) + 0.5) * self.h          # cell centres
        self.rf = np.arange(N + 1) * self.h              # faces, rf[0] = 0
        self.vol = self.r ** 2 * self.h + self.h ** 3 / 12.0

    # ---- metric from matter (constraints) ----
    def metric(self, psi, P):
        h, r, rf = self.h, self.r, self.rf
        N = self.N
        psig = np.concatenate([psi, [0.0 * psi[0]]])      # Dirichlet ghost at R
        # d_r psi at centres (even symmetry at r=0: psi_{-1} = psi_0)
        psim = np.concatenate([[psi[0]], psi[:-1]])
        dpsi_c = (psig[1:] - psim) / (2 * h)
        x = np.abs(psi) ** 2
        K = np.abs(P) ** 2 + np.abs(dpsi_c) ** 2           # |P|^2 + |Psi|^2
        V = self.pot.U(x)
        A = PI4 * r ** 2 * (K + V)
        B = 2 * PI4 * r * K
        m = np.zeros(N + 1, dtype=float)
        for j in range(N):  # implicit midpoint for dm/dr = A - B m
            m[j + 1] = (m[j] * (1 - 0.5 * h * B[j]) + h * A[j]) / (1 + 0.5 * h * B[j])
        mc = 0.5 * (m[1:] + m[:-1])
        a2c = 1.0 / (1 - 2 * mc / r)
        # d ln(alpha)/dr = (a^2-1)/(2r) + 4 pi r (a^2 p_r), a^2 p_r = |P|^2 + |Psi|^2 - a^2 U
        dlna = (a2c - 1) / (2 * r) + PI4 * r * (K - a2c * V)
        lnal = np.concatenate([[0.0], np.cumsum(h * dlna)])
        a_f = 1.0 / np.sqrt(np.concatenate([[1.0], 1 - 2 * m[1:] / rf[1:]]))
        lnal -= lnal[-1] + np.log(a_f[-1])                 # alpha a = 1 at R
        al_f = np.exp(lnal)
        al_c = np.sqrt(al_f[1:] * al_f[:-1])
        a_c = np.sqrt(a2c)
        return a_c, al_c, a_f, al_f, m

    def rhs(self, psi, P, w):
        h = self.h
        a_c, al_c, a_f, al_f, m = self.metric(psi, P)
        psig = np.concatenate([psi, [0.0 * psi[0]]])
        flux = self.rf[1:] ** 2 * (al_f[1:] / a_f[1:]) * (psig[1:] - psig[:-1]) / h   # faces 1..N
        flux = np.concatenate([[0.0 * flux[0]], flux])
        lap = (flux[1:] - flux[:-1]) / self.vol
        x = np.abs(psi) ** 2
        dpsi = (al_c / a_c) * P - 1j * w * psi
        dP = lap - al_c * a_c * self.pot.dU(x) * psi - 1j * w * P
        return dpsi, dP

    # ---- packing: real state vector ----
    def pack(self, psi, P):
        return np.concatenate([psi.real, psi.imag, P.real, P.imag])

    def unpack(self, X):
        N = self.N
        return X[:N] + 1j * X[N:2 * N], X[2 * N:3 * N] + 1j * X[3 * N:]

    def F(self, X, w):
        psi, P = self.unpack(X)
        d1, d2 = self.rhs(psi, P, w)
        return self.pack(d1, d2)

    # ---- background ----
    def shoot(self, phic, w_lo=0.1, w_hi=1.0):
        """Ground state by shooting on the continuum ODEs (initial guess only)."""
        pot = self.pot

        def ode(r, y, w):
            m, lnal, p, dp = y
            al = np.exp(lnal)
            a2 = 1 / (1 - 2 * m / r)
            x = p * p
            U = pot.U(x)
            dm = PI4 * r * r * (w * w * x / al ** 2 + dp * dp / a2 + U)
            dlnal = (a2 - 1) / (2 * r) + PI4 * r * (a2 * w * w * x / al ** 2 + dp * dp - a2 * U)
            dlna = (1 - a2) / (2 * r) + PI4 * r * (a2 * w * w * x / al ** 2 + dp * dp + a2 * U)
            ddp = -(2 / r + dlnal - dlna) * dp + a2 * (pot.dU(x) - w * w / al ** 2) * p
            return [dm, dlnal, dp, ddp]

        def run(w):
            r0 = 1e-6
            y0 = [0, 0, phic, 0]
            ev = lambda r, y, w: y[2] * 0 + abs(y[2]) - 2 * phic  # blow up
            ev.terminal = True
            ev2 = lambda r, y, w: y[2]
            ev2.terminal = True
            s = solve_ivp(ode, [r0, self.R], y0, args=(w,), rtol=1e-10, atol=1e-13, events=[ev, ev2],
                          max_step=0.2)
            return s

        def sgn(w):  # >0: field stays positive and turns up (w too small...)
            s = run(w)
            if s.t_events[1].size:
                return -1.0  # crossed zero: too much binding -> lower w? (w too large)
            return 1.0

        # bisection in w (w here is relative to alpha(0) = 1); sign changes at the ground state
        ws = np.linspace(w_lo, w_hi * 3, 400)
        prev = sgn(ws[0])
        for wv in ws[1:]:
            cur = sgn(wv)
            if cur != prev:
                lo, hi = wv - (ws[1] - ws[0]), wv
                break
            prev = cur
        else:
            raise RuntimeError("no bracket")
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if sgn(mid) == sgn(lo):
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def background(self, phic, w0=None, psi0=None, tol=1e-12, maxit=40):
        """Discrete stationary star with psi(r_0) ~ phic (fixed centre value), real psi, imaginary P."""
        N = self.N
        if psi0 is None:
            wt = self.shoot(phic)
            # integrate the guess on the grid via solve_ivp interpolation
            psi0 = self._guess_profile(phic, wt)
            w0 = None
        psi = psi0.copy()
        # initial P and w from metric fixed point
        if w0 is None:
            P = np.zeros(N, complex)
            w = 0.8
            for _ in range(5):
                a_c, al_c, *_ = self.metric(psi + 0j, P)
                w = wt * al_c[0]
                P = 1j * w * (a_c / al_c) * psi
        else:
            w = w0
            a_c, al_c, *_ = self.metric(psi + 0j, 0j * psi)
            P = 1j * w * (a_c / al_c) * psi
        # unknowns: psi (N, real) , Q = Im P (N), w ; psi[0] fixed = phic
        y = np.concatenate([psi, P.imag, [w]])
        y[0] = phic

        def res(y):
            psi, Q, w = y[:N], y[N:2 * N], y[-1]
            d1, d2 = self.rhs(psi + 0j, 1j * Q, w)
            return np.concatenate([d1.imag, d2.real])  # Re d1 = 0, Im d2 = 0 identically

        idx = np.arange(1, 2 * N + 1)  # free unknowns (skip y[0])
        for it in range(maxit):
            r0 = res(y)
            err = np.max(np.abs(r0))
            if err < tol:
                break
            Jm = np.empty((2 * N, 2 * N))
            for k, j in enumerate(idx):
                e = 1e-7 * max(1.0, abs(y[j]))
                yp = y.copy(); yp[j] += e
                ym = y.copy(); ym[j] -= e
                Jm[:, k] = (res(yp) - res(ym)) / (2 * e)
            dy = np.linalg.solve(Jm, -r0)
            y[idx] += dy
        self.bg = dict(psi=y[:N] + 0j, P=1j * y[N:2 * N], w=y[-1], err=err, it=it)
        a_c, al_c, a_f, al_f, m = self.metric(self.bg["psi"], self.bg["P"])
        self.bg.update(M=m[-1], a=a_c, alpha=al_c)
        # Noether charge: Q = int sqrt(gamma) n_mu j^mu = 4 pi int r^2 2 Im(psi^* P) dr
        psi, P = self.bg["psi"], self.bg["P"]
        self.bg["Q"] = PI4 * np.sum(self.vol * 2 * np.imag(np.conj(psi) * P))
        return self.bg

    def _guess_profile(self, phic, wt):
        pot = self.pot

        def ode(r, y, w):
            m, lnal, p, dp = y
            al = np.exp(lnal)
            a2 = 1 / (1 - 2 * m / r)
            x = p * p
            U = pot.U(x)
            dm = PI4 * r * r * (w * w * x / al ** 2 + dp * dp / a2 + U)
            dlnal = (a2 - 1) / (2 * r) + PI4 * r * (a2 * w * w * x / al ** 2 + dp * dp - a2 * U)
            dlna = (1 - a2) / (2 * r) + PI4 * r * (a2 * w * w * x / al ** 2 + dp * dp + a2 * U)
            ddp = -(2 / r + dlnal - dlna) * dp + a2 * (pot.dU(x) - w * w / al ** 2) * p
            return [dm, dlnal, dp, ddp]

        s = solve_ivp(ode, [1e-6, self.R], [0, 0, phic, 0], args=(wt,), rtol=1e-10, atol=1e-13,
                      dense_output=True, max_step=0.2)
        p = s.sol(np.minimum(self.r, s.t[-1]))[2]
        # cut where the shooting solution starts to diverge: first minimum of |p|
        i = np.argmin(np.abs(p) + (self.r > s.t[-1]) * 1e9)
        k = np.where((np.diff(np.abs(p)) > 0))[0]
        if k.size:
            p[k[0]:] = p[k[0]] * np.exp(-np.sqrt(max(1e-4, 1 - wt ** 2)) * (self.r[k[0]:] - self.r[k[0]]))
        return p

    # ---- linearisation ----
    def jacobian(self, eps=1e-7):
        X0 = self.pack(self.bg["psi"], self.bg["P"])
        w = self.bg["w"]
        n = X0.size
        J = np.empty((n, n))
        for j in range(n):
            e = eps
            Xp = X0.copy(); Xp[j] += e
            Xm = X0.copy(); Xm[j] -= e
            J[:, j] = (self.F(Xp, w) - self.F(Xm, w)) / (2 * e)
        return J

    def modes(self, nmodes=4):
        J = self.jacobian()
        lam, vec = sla.eig(J)
        # sigma^2 = -lambda^2 ; stable: lambda = +-i sigma
        s2 = -(lam ** 2)
        order = np.argsort(np.abs(s2))
        s2 = s2[order]
        # drop the U(1) zero mode(s): the smallest |s2| (a Jordan pair -> two tiny eigenvalues)
        out = []
        for v in s2:
            if abs(v) < 1e-9:
                continue
            if out and abs(v - out[-1]) < 1e-9 * max(1, abs(v)):
                continue  # +-sigma pair
            out.append(v)
            if len(out) >= nmodes:
                break
        return np.array(out)


def scan(pot, phics, R=60.0, N=400):
    rows = []
    for pc in phics:
        pb = RadialProblem(pot, R=R, N=N)
        bg = pb.background(pc)
        s2 = pb.modes(3)
        rows.append((pc, bg["w"], bg["M"], bg["Q"], *s2.real[:3]))
        print("phic %.4f  w %.6f  M %.6f  Q %.6f  sigma^2 %s  (bg res %.1e)" % (
            pc, bg["w"], bg["M"], bg["Q"], np.array2string(s2.real[:3], precision=6), bg["err"]))
    return np.array(rows)


if __name__ == "__main__":
    scan(Potential("mini"), [0.02, 0.04, 0.06, 0.076, 0.09])
