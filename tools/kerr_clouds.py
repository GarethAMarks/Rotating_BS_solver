"""Existence line of Kerr black holes with synchronised scalar hair: the Kerr black holes that carry a
linear, stationary scalar cloud (Hod 2012; Herdeiro & Radu 2014), computed independently of the 2D
solver, to check where its hairy families end (phi -> 0).

Kerr (G = mu = 1, Boyer-Lindquist), field Phi = e^{-i w t + i m varphi} S(theta) R(r) with w = m Omega_H:
  angular: (1/sin)(sin S')' + [c^2 cos^2 - m^2/sin^2 + Lambda] S = 0,  c^2 = a^2 (w^2 - 1)
  radial:  (Delta R')' + [K^2/Delta - (r^2 + a^2 w^2 - 2 a m w + Lambda)] R = 0,  K = (r^2 + a^2) w - a m.
At synchronisation K(r+) = 0 and the regular solution starts R = 1 + R1 (r - r+) with
R1 = V(r+)/Delta'(r+). A cloud is a solution decaying like exp(-sqrt(1 - w^2) r).
For each w: shoot in chi = a/M (M from Omega_H(M, chi) = w/m) on the sign of R at large r.
(The solver's convention e^{i(w t + m varphi)} with Omega_H < 0 is the mirror image: same M, |J|.)

Usage: python3 tools/kerr_clouds.py [m] [l] w1 w2 ...   (default m = l = 1)
Prints: w  chi=a/M  M  J  rH_iso = sqrt(M^2 - a^2)/2 (the solver's isotropic horizon radius).
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def spheroidal_lambda(c2, m, l, nb=30):
    """Lambda of (1/s)(s S')' + [c2 cos^2 - m^2/s^2 + Lambda] S = 0 for the l-th mode (spectral, Legendre)."""
    ls = np.arange(m, m + nb)

    def cos2(lp, l_):
        # <P_lp^m | cos^2 | P_l^m> in the orthonormal basis
        if lp == l_:
            return (2 * l_ * (l_ + 1) - 2 * m * m - 1) / ((2 * l_ - 1) * (2 * l_ + 3))
        if lp == l_ + 2:
            return np.sqrt(((l_ + 1)**2 - m * m) * ((l_ + 2)**2 - m * m) / ((2 * l_ + 1) * (2 * l_ + 3)**2 * (2 * l_ + 5)))
        return 0.0
    A = np.zeros((nb, nb))
    for i, li in enumerate(ls):
        A[i, i] = li * (li + 1)
        for j, lj in enumerate(ls):
            A[i, j] -= c2 * (cos2(li, lj) if lj <= li else cos2(lj, li))
    ev = np.sort(np.linalg.eigvalsh(A))
    return ev[l - m]


def shoot(chi, w, m, l):
    """R at large r for the Kerr BH with a/M = chi and Omega_H = w/m (normalised, sign only matters)."""
    Om = w / m
    M = chi / (2 * Om * (1 + np.sqrt(1 - chi * chi)))
    a = chi * M
    rp = M + np.sqrt(M * M - a * a)
    rm = M - np.sqrt(M * M - a * a)
    Lam = spheroidal_lambda(a * a * (w * w - 1.0), m, l)
    q = np.sqrt(1 - w * w)

    def V(r):
        return r * r + a * a * w * w - 2 * a * m * w + Lam

    def rhs(r, y):
        R, P = y  # P = Delta R'
        D = (r - rp) * (r - rm)
        K = (r * r + a * a) * w - a * m
        return [P / D, -(K * K / D - V(r)) * R]
    x0 = 1e-6 * rp
    R1 = V(rp) / (rp - rm)
    r0 = rp + x0
    y0 = [1 + R1 * x0, (r0 - rp) * (r0 - rm) * R1]
    rmax = rp + 12.0 / q + 30 * M
    sol = solve_ivp(rhs, [r0, rmax], y0, rtol=1e-11, atol=1e-14, method='DOP853')
    return sol.y[0, -1], M, a


def cloud(w, m=1, l=1):
    chis = np.concatenate([np.linspace(0.02, 0.99, 100), 1 - np.logspace(-2.01, -9, 40)])
    vals = [shoot(c, w, m, l)[0] for c in chis]
    roots = []
    for k in range(len(chis) - 1):
        if np.sign(vals[k]) != np.sign(vals[k + 1]):
            c = brentq(lambda x: shoot(x, w, m, l)[0], chis[k], chis[k + 1], xtol=1e-13)
            roots.append(c)
    return roots


if __name__ == '__main__':
    args = sys.argv[1:]
    m = l = 1
    if len(args) >= 2 and '.' not in args[0] and '.' not in args[1]:
        m, l = int(args[0]), int(args[1])
        args = args[2:]
    ws = [float(a) for a in args] or [0.7, 0.8, 0.9, 0.95, 0.975]
    print(f"# m = {m}, l = {l}, n = 0 (first root: the nodeless cloud)")
    print("# w  chi=a/M  M  J  rH_iso")
    for w in ws:
        rts = cloud(w, m, l)
        if not rts:
            print(f"{w} none")
            continue
        c = rts[0]
        _, M, a = shoot(c, w, m, l)
        print(f"{w:.6f} {c:.10f} {M:.10f} {a * M:.10f} {np.sqrt(M * M - a * a) / 2:.10f}")
