#!/usr/bin/env python3
"""Linear perturbations of rotating boson stars: k = 0 (quasi-radial) sector, frequency domain.

Background: a solver model (bs2d.dat), metric
    ds^2 = -f dt^2 + (l/f)[ g (dr^2 + r^2 dth^2) + r^2 sin^2 th (dvarphi - W/r dt)^2 ],
    Phi_0 = phi(r,th) e^{i(w t + m varphi)},  L = -|dPhi|^2 - U(|Phi|^2),  R_ab = kappa S_ab,
    S_ab = d_a Phi^* d_b Phi + d_b Phi^* d_a Phi + g_ab U.

Perturbation (real fields): metric h_ab, scalar dPhi = e^{i(w t + m varphi)} (a + i b), all with the
background's symmetry (k = 0: h axisymmetric, a, b independent of varphi in this frame).  The metric
perturbation obeys the linearised Einstein equations in Hilbert (Lorenz) gauge,
    dR_ab - (nabla_a V_b + nabla_b V_a)/2 = kappa dS_ab,   V_b = nabla^a h_ab - (1/2) nabla_b h,
(Krueger & Kokkotas, PRD 102, 064026 (2020)), the scalar the exact linearised Klein-Gordon equation.
Solutions with V = 0 solve the full linearised Einstein equations; V is checked on each eigenvector.

Representation: Cartesian components (t, x, y, z) on the meridional plane y = 0 (z = rotation axis,
x = cylindrical radius), as in the 2DChombo twist cartoon.  Out-of-plane derivatives follow from
axisymmetry, L_xi T = 0 with xi = x d_y - y d_x: at y = 0, x d_y T = sum over index slots of the
rotation of that slot (x -> y with -1, y -> x with +1, for upper and lower indices alike) plus
i q m T for a quantity of U(1) charge q.  In-plane derivatives are finite differences on a polar grid
(r, th) staggered in both directions (no point on the axis or at the origin), with ghost values from
the parities of each component under rotation by pi about z (x, y -> -x, -y) and under z -> -z.

Linear expressions are "jets": complex coefficient arrays c[point, unknown, slot] over the slots
(1, d_t, d_x, d_z, d_tt, d_tx, d_tz, d_xx, d_xz, d_zz); d_t of a jet only shifts slots (plus i q w),
d_x and d_z also difference the coefficients.  With d_t -> -i sigma the system becomes
A(sigma) = A0 + sigma A1 + sigma^2 A2, solved by shift-invert Arnoldi near a target sigma.
"""
import os
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla
from scipy.interpolate import RectBivariateSpline

# ------------------------------------------------------------------ index conventions
T, X, Y, Z = 0, 1, 2, 3
AXP = np.array([1, -1, -1, 1])      # parity of a coordinate index under rotation by pi about z
EQP = np.array([1, 1, 1, -1])       # under z -> -z
HCOMP = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
HIDX = {}
for _k, (_a, _b) in enumerate(HCOMP):
    HIDX[(_a, _b)] = HIDX[(_b, _a)] = _k
NU = 12                                 # 10 h_ab + a + b
UA, UB = 10, 11
# derivative slots
S0, St, Sx, Sz, Stt, Stx, Stz, Sxx, Sxz, Szz = range(10)
NS = 10
SHIFT = {'t': {S0: St, St: Stt, Sx: Stx, Sz: Stz},
         'x': {S0: Sx, St: Stx, Sx: Sxx, Sz: Sxz},
         'z': {S0: Sz, St: Stz, Sx: Sxz, Sz: Szz}}
SLOT_NX = np.array([0, 0, 1, 0, 0, 1, 0, 2, 1, 0])
SLOT_NZ = np.array([0, 0, 0, 1, 0, 0, 1, 0, 1, 2])
SLOT_NT = np.array([0, 1, 0, 0, 2, 1, 1, 0, 0, 0])
SLOT_AX = (-1) ** SLOT_NX
SLOT_EQ = (-1) ** SLOT_NZ


def idx_parity(idx):
    pa = pe = 1
    for i in idx:
        pa *= AXP[i]
        pe *= EQP[i]
    return pa, pe


# ------------------------------------------------------------------ finite differences
def fd_weights(xs, x0, k):
    """Fornberg weights for the k-th derivative at x0 from nodes xs."""
    n = len(xs)
    c = np.zeros((n, k + 1))
    c1, c4 = 1.0, xs[0] - x0
    c[0, 0] = 1.0
    for i in range(1, n):
        mn = min(i, k)
        c2, c5, c4 = 1.0, c4, xs[i] - x0
        for j in range(i):
            c3 = xs[i] - xs[j]
            c2 *= c3
            if j == i - 1:
                for s in range(mn, 0, -1):
                    c[i, s] = c1 * (s * c[i - 1, s - 1] - c5 * c[i - 1, s]) / c2
                c[i, 0] = -c1 * c5 * c[i - 1, 0] / c2
            for s in range(mn, 0, -1):
                c[j, s] = (c4 * c[j, s] - s * c[j, s - 1]) / c3
            c[j, 0] = c4 * c[j, 0] / c3
        c1 = c2
    return c[:, k]


class Grid:
    """Staggered polar grid on the quarter plane th in (0, pi/2), r in (0, R]; r = R sinh(b s)/sinh(b)."""

    def __init__(self, Ns=120, Nth=16, R=200.0, b=5.0, order=4, compact2=False):
        """compact2: second derivatives of the unknowns from direct (compact) second-derivative stencils in
        r and theta instead of products of first-derivative matrices.  Products of centred first
        derivatives annihilate the grid-scale checkerboard (-1)^(i+j), which then survives only through
        the algebraic (1/x, d_t) terms of the operator and gives spurious modes (odd-even decoupling;
        seen for Proca perturbations with azimuthal number >= 2)."""
        self.Ns, self.Nth, self.R, self.b, self.order = Ns, Nth, R, b, order
        self.compact2 = compact2
        ds = 1.0 / Ns
        self.s = (np.arange(Ns) + 0.5) * ds
        self.ds = ds
        self.rofs = lambda s: R * np.sinh(b * s) / np.sinh(b)
        self.drds = lambda s: R * b * np.cosh(b * s) / np.sinh(b)
        self.d2rds = lambda s: R * b ** 2 * np.sinh(b * s) / np.sinh(b)
        rc = float(os.environ.get('RC', '0'))
        if rc > 0:
            # extra resolution around r = rc (env RC, width RW in s, strength RA < 1): dr/ds = a cosh(bs)
            # - beta [G(s-s0) + G(s+s0)], G Gaussian of width RW (map stays odd in s, so r-ghosts keep parity)
            from scipy.special import erf
            wv, A = float(os.environ.get('RW', '0.08')), float(os.environ.get('RA', '0.6'))
            ss = np.linspace(0, 1, 4001)

            def mk(s0):
                beta1 = A * np.min(np.cosh(b * ss) / (np.exp(-((ss - s0) / wv) ** 2) + np.exp(-((ss + s0) / wv) ** 2)))
                ru = lambda s: np.sinh(b * s) / b - beta1 * wv * np.sqrt(np.pi) / 2 * (erf((s - s0) / wv) + erf((s + s0) / wv))
                return beta1, ru, R / ru(1.0)
            lo, hi = 0.0, 1.0  # bisection for the s0 at which r(s0) = rc
            for _ in range(60):
                s0 = 0.5 * (lo + hi)
                beta1, ru, a = mk(s0)
                lo, hi = (s0, hi) if a * ru(s0) < rc else (lo, s0)
            G = lambda x: np.exp(-(x / wv) ** 2)
            self.rofs = lambda s: a * ru(s)
            self.drds = lambda s: a * (np.cosh(b * s) - beta1 * (G(s - s0) + G(s + s0)))
            self.d2rds = lambda s: a * (b * np.sinh(b * s) + beta1 * (2 * (s - s0) / wv ** 2 * G(s - s0) + 2 * (s + s0) / wv ** 2 * G(s + s0)))
        rl = float(os.environ.get('RLIN', '0'))
        if rl > 0:
            # nearly uniform spacing RLIN / Ns over the star, stretched outside it: r = RLIN (s + g s^(p+1) / (p+1)), p = RPOW even
            # (for large thin-walled stars that need a distant outer boundary)
            p = int(os.environ.get('RPOW', '10'))
            g = (R / rl - 1) * (p + 1)
            self.rofs = lambda s: rl * (s + g * s ** (p + 1) / (p + 1))
            self.drds = lambda s: rl * (1 + g * s ** p)
            self.d2rds = lambda s: rl * g * p * s ** (p - 1)
            if rc > 0:
                # compose with a map s -> t(s), t(1) = 1, that is odd in s and adds points around r = rc (same RW and RA)
                f0, f1, f2 = self.rofs, self.drds, self.d2rds
                lo, hi = 0.0, 1.0
                for _ in range(60):
                    s0 = 0.5 * (lo + hi)
                    tu = lambda s: s - A * wv * np.sqrt(np.pi) / 2 * (erf((s - s0) / wv) + erf((s + s0) / wv))
                    a = 1 / tu(1.0)
                    lo, hi = (s0, hi) if f0(a * tu(s0)) < rc else (lo, s0)
                G = lambda x: np.exp(-(x / wv) ** 2)
                t0, t1 = lambda s: a * tu(s), lambda s: a * (1 - A * (G(s - s0) + G(s + s0)))
                t2 = lambda s: a * A * 2 / wv ** 2 * ((s - s0) * G(s - s0) + (s + s0) * G(s + s0))
                self.rofs = lambda s: f0(t0(s))
                self.drds = lambda s: f1(t0(s)) * t1(s)
                self.d2rds = lambda s: f2(t0(s)) * t1(s) ** 2 + f1(t0(s)) * t2(s)
        mix = os.environ.get('RMIX')
        if mix:
            # RMIX=a,q: ds/dr ~ 1/sqrt(r^2 + a^2) + q, logarithmic from r ~ a outwards and of uniform spacing beyond r ~ 1/q: resolves a steep
            # centre and a radiated wave at the same time (the sinh map has an outer spacing of R b / Ns). b is not used.
            a, q = (float(x) for x in mix.split(','))
            C = np.arcsinh(R / a) + q * R
            srl = lambda r: (np.arcsinh(r / a) + q * r) / C
            sp = lambda r: (1 / np.sqrt(r * r + a * a) + q) / C

            def ru(s):
                s = np.asarray(s, float)
                x = np.clip(a * np.sinh(np.clip(abs(s) * C, 0, 50)), 0, 1.2 * R)
                lo, hi = np.zeros_like(x), np.full_like(x, 1.2 * R)
                for _ in range(80):                     # Newton steps kept inside a bisection bracket
                    e = srl(x) - abs(s)
                    lo, hi = np.where(e < 0, x, lo), np.where(e > 0, x, hi)
                    y = x - e / sp(x)
                    x = np.where((y > lo) & (y < hi), y, .5 * (lo + hi))
                return np.sign(s) * x
            self.rofs = ru
            self.drds = lambda s: 1 / sp(ru(s))
            self.d2rds = lambda s: (lambda r: r / (r * r + a * a) ** 1.5 / C / sp(r) ** 3)(ru(s))
        self.r1 = self.rofs(self.s)
        dth = 0.5 * np.pi / Nth
        self.th1 = (np.arange(Nth) + 0.5) * dth
        self.dth = dth
        self.r, self.th = np.meshgrid(self.r1, self.th1, indexing='ij')
        self.r, self.th = self.r.ravel(), self.th.ravel()
        self.n = Ns * Nth
        self.sin, self.cos = np.sin(self.th), np.cos(self.th)
        self.x, self.z = self.r * self.sin, self.r * self.cos
        self._D = {}

    def ij(self, i, j):
        return i * self.Nth + j

    def _Dr(self, k, pax, peq):
        """d^k/dr^k along r, ghost r<0 from parity pax*peq; one-sided at the outer edge."""
        Ns, Nth, h = self.Ns, self.Nth, self.ds
        w = self.order // 2  # half width
        rows, cols, vals = [], [], []
        pr = pax * peq
        # derivative in s, then chain rule
        for i in range(Ns):
            lo, hi = i - w - (k - 1), i + w + (k - 1)
            if hi > Ns - 1:
                hi = Ns - 1
                lo = hi - (2 * w + 2 * (k - 1))
            nodes = np.arange(lo, hi + 1)
            xs = (nodes + 0.5) * h
            wts = fd_weights(xs, (i + 0.5) * h, k)
            for nd, wt in zip(nodes, wts):
                if nd < 0:
                    src, sg = -nd - 1, pr
                else:
                    src, sg = nd, 1.0
                for j in range(Nth):
                    rows.append(self.ij(i, j))
                    cols.append(self.ij(src, j))
                    vals.append(sg * wt)
        return sps.csr_matrix((vals, (rows, cols)), shape=(self.n, self.n))

    def _Dth(self, k, pax, peq):
        Ns, Nth, h = self.Ns, self.Nth, self.dth
        w = self.order // 2 + (k - 1)
        rows, cols, vals = [], [], []
        for j in range(Nth):
            nodes = np.arange(j - w, j + w + 1)
            xs = (nodes + 0.5) * h
            wts = fd_weights(xs, (j + 0.5) * h, k)
            for nd, wt in zip(nodes, wts):
                if nd < 0:
                    src, sg = -nd - 1, pax
                elif nd > Nth - 1:
                    src, sg = 2 * Nth - 1 - nd, peq
                else:
                    src, sg = nd, 1.0
                for i in range(Ns):
                    rows.append(self.ij(i, j))
                    cols.append(self.ij(i, src))
                    vals.append(sg * wt)
        return sps.csr_matrix((vals, (rows, cols)), shape=(self.n, self.n))

    def D(self, which, pax, peq):
        """Sparse d/dx or d/dz (which = 'x' or 'z') for a field of parity (pax, peq)."""
        key = (which, pax, peq)
        if key not in self._D:
            sdr = sps.diags(1.0 / self.drds(np.repeat(self.s, self.Nth)))
            Dr = sdr @ self._Dr(1, pax, peq)
            Dth = self._Dth(1, pax, peq)
            ir = sps.diags(1.0 / self.r)
            if which == 'x':
                M = sps.diags(self.sin) @ Dr + sps.diags(self.cos) @ ir @ Dth
            else:
                M = sps.diags(self.cos) @ Dr - sps.diags(self.sin) @ ir @ Dth
            self._D[key] = M.tocsr()
        return self._D[key]

    def D2(self, which, pax, peq):
        """Sparse d_xx, d_xz or d_zz ('xx', 'xz', 'zz') for a field of parity (pax, peq), from direct
        second-derivative stencils: chain rule with x = r sin th, z = r cos th, r = r(s)."""
        key = ('2' + which, pax, peq)
        if key not in self._D:
            S = np.repeat(self.s, self.Nth)
            r1 = self.drds(S)
            r2 = self.d2rds(S)
            dg = sps.diags
            Ds1 = self._Dr(1, pax, peq)
            Ds2 = self._Dr(2, pax, peq)
            Dr = dg(1.0 / r1) @ Ds1
            Drr = dg(1.0 / r1 ** 2) @ Ds2 - dg(r2 / r1 ** 3) @ Ds1
            Dt = self._Dth(1, pax, peq)
            Dtt = self._Dth(2, pax, peq)
            # d_r d_th: theta derivative first keeps the r-ghost parity of d_th f, which is that of f
            # times -1 under th -> -th only; under (x, z) -> (-x, -z) d_th f has the parity of f
            Drt = Dr @ Dt
            sn, cs, r = self.sin, self.cos, self.r
            if which == 'xx':
                M = (dg(sn * sn) @ Drr + dg(2 * sn * cs / r) @ Drt + dg(cs * cs / r ** 2) @ Dtt
                     + dg(cs * cs / r) @ Dr - dg(2 * sn * cs / r ** 2) @ Dt)
            elif which == 'zz':
                M = (dg(cs * cs) @ Drr - dg(2 * sn * cs / r) @ Drt + dg(sn * sn / r ** 2) @ Dtt
                     + dg(sn * sn / r) @ Dr + dg(2 * sn * cs / r ** 2) @ Dt)
            else:
                M = (dg(sn * cs) @ Drr + dg((cs * cs - sn * sn) / r) @ Drt - dg(sn * cs / r ** 2) @ Dtt
                     - dg(sn * cs / r) @ Dr - dg((cs * cs - sn * sn) / r ** 2) @ Dt)
            self._D[key] = M.tocsr()
        return self._D[key]

    def deriv(self, F, which, pax, peq):
        return self.D(which, pax, peq) @ F


class SpectralGrid(Grid):
    """Grid whose angular direction is spectral, with an axis-regular basis for the unknowns.

    Each solved-for variable is a scalar function on the meridional plane with a definite azimuthal
    number n (Cartesian helicity components of h_ab and of vector fields: n = lam + helicity, see
    Problem.spectral_setup) and equatorial parity pe.  It is expanded as
        W(r, th) = sum_i c_i(r) Pbar_{l_i}^{|n|}(cos th),   l_i = |n| + (0 if pe = 1 else 1) + 2 i,
    i = 0 .. Nth - 1 (normalised associated Legendre functions), so W ~ x^|n| on the axis and the
    3D field is smooth there by construction.  The coefficient c_l(r) has parity (-1)^l under r -> -r
    (ghosts of the radial finite differences).  The equations are collocated at the same Nth staggered
    angles th_j = (j + 1/2) pi / (2 Nth) and Ns radii as Grid.  Background quantities given at the
    nodes are differentiated with finite differences in r and Fourier (parity-extended) in theta."""

    spectral = True

    def __init__(self, Ns=120, Nth=12, R=200.0, b=5.0, order=4, fine=3):
        Grid.__init__(self, Ns, Nth, R, b, order, compact2=False)
        self.fine = fine
        self._basis = {}

    def _Dth(self, k, pax, peq):
        """Fourier differentiation in theta of a field with axis/equator parities (pax, peq)."""
        Nth = self.Nth
        M = 4 * Nth
        E = np.zeros((M, Nth))
        for J in range(M):
            if J < Nth:
                E[J, J] = 1.0
            elif J < 2 * Nth:
                E[J, 2 * Nth - 1 - J] = peq
            elif J < 3 * Nth:
                E[J, J - 2 * Nth] = pax * peq
            else:
                E[J, 4 * Nth - 1 - J] = pax
        kap = np.fft.fftfreq(M, d=1.0 / M)
        mult = (1j * kap) ** k
        mult[M // 2] = 0.0
        F = np.fft.fft(np.eye(M), axis=0)
        Dk = np.real(np.fft.ifft(mult[:, None] * F, axis=0))
        Dt = (Dk @ E)[:Nth]          # integer wavenumbers: period 2 pi, spacing 2 pi / M
        return sps.kron(sps.identity(self.Ns), sps.csr_matrix(Dt), format='csr')

    def basis(self, n, pe):
        """Values and theta derivatives (Nth x Nth: node j, function i) of the angular basis."""
        key = (abs(n), pe)
        if key not in self._basis:
            from scipy.special import lpmv, gammaln
            na = abs(n)
            Nth, K = self.Nth, self.fine
            ls = na + (0 if pe == 1 else 1) + 2 * np.arange(Nth)
            M = 4 * Nth * K
            thf = (np.arange(M) + 0.5) * (2 * np.pi / M)
            sgn = np.sign(np.sin(thf)) ** na
            kap = np.fft.fftfreq(M, d=1.0 / M)
            sel = (np.arange(Nth) * K + (K - 1) // 2)
            Y = [np.zeros((Nth, Nth)) for _ in range(3)]
            for i, l in enumerate(ls):
                norm = np.exp(0.5 * (np.log((2 * l + 1) / 2.0) + gammaln(l - na + 1) - gammaln(l + na + 1)))
                v = norm * sgn * lpmv(na, l, np.cos(thf))
                Fv = np.fft.fft(v)
                for k in range(3):
                    mult = (1j * kap) ** k
                    mult[M // 2] = 0.0
                    Y[k][:, i] = np.real(np.fft.ifft(mult * Fv))[sel]
            assert np.allclose(thf[sel], self.th1)
            self._basis[key] = (ls, Y)
        return self._basis[key]

    def _Dr_coef(self, k, ls):
        """d^k/ds^k of the coefficients, ghost parity (-1)^l per coefficient."""
        ev = np.tile((ls % 2 == 0).astype(float), self.Ns)
        De = self._Dr(k, 1, 1)
        Do = self._Dr(k, 1, -1)
        return (De @ sps.diags(ev) + Do @ sps.diags(1.0 - ev)).tocsr()

    def Dspec(self, nx, nz, n, pe):
        """Matrix: coefficients of W (azimuthal number n, equatorial parity pe) -> d_x^nx d_z^nz W at the nodes."""
        key = ('spec', nx, nz, abs(n), pe)
        if key in self._D:
            return self._D[key]
        ls, Y = self.basis(n, pe)
        dg = sps.diags
        I = sps.identity(self.Ns, format='csr')
        K0, K1, K2 = (sps.kron(I, sps.csr_matrix(Yk), format='csr') for Yk in Y)
        S = np.repeat(self.s, self.Nth)
        r1 = self.drds(S)
        r2 = self.d2rds(S)
        sn, cs, r = self.sin, self.cos, self.r
        if nx + nz == 0:
            M = K0
        else:
            Ds1 = self._Dr_coef(1, ls)
            Dr = K0 @ (dg(1.0 / r1) @ Ds1)          # rows: nodes; r1 is the same in both layouts
            Dt = K1
            if nx + nz == 1:
                if nx == 1:
                    M = dg(sn) @ Dr + dg(cs / r) @ Dt
                else:
                    M = dg(cs) @ Dr - dg(sn / r) @ Dt
            else:
                Ds2 = self._Dr_coef(2, ls)
                Drr = K0 @ (dg(1.0 / r1 ** 2) @ Ds2 - dg(r2 / r1 ** 3) @ Ds1)
                Drt = K1 @ (dg(1.0 / r1) @ Ds1)
                Dtt = K2
                if nx == 2:
                    M = (dg(sn * sn) @ Drr + dg(2 * sn * cs / r) @ Drt + dg(cs * cs / r ** 2) @ Dtt
                         + dg(cs * cs / r) @ Dr - dg(2 * sn * cs / r ** 2) @ Dt)
                elif nz == 2:
                    M = (dg(cs * cs) @ Drr - dg(2 * sn * cs / r) @ Drt + dg(sn * sn / r ** 2) @ Dtt
                         + dg(sn * sn / r) @ Dr + dg(2 * sn * cs / r ** 2) @ Dt)
                else:
                    M = (dg(sn * cs) @ Drr + dg((cs * cs - sn * sn) / r) @ Drt - dg(sn * cs / r ** 2) @ Dtt
                         - dg(sn * cs / r) @ Dr - dg((cs * cs - sn * sn) / r ** 2) @ Dt)
        M = sps.csr_matrix(M)
        M.eliminate_zeros()
        self._D[key] = M
        return M

    def eval_matrix(self, n, pe):
        return self.Dspec(0, 0, n, pe)


# ------------------------------------------------------------------ background fields
class Field:
    """Background quantity on the grid with parity (pax, peq) and U(1) charge q (phase stripped)."""

    def __init__(self, val, pax, peq, q=0):
        self.v = np.asarray(val, dtype=complex)
        self.pax, self.peq, self.q = pax, peq, q




class Jet:
    """Linear expression: sum_{p,B,s} C[(p,B,s)] x^{-p} d^s U_B; value parity (pax, peq), charge q.

    Stored sparsely: C maps (Laurent power p, unknown B, derivative slot s) to a coefficient vector over
    the grid, and only nonzero terms are kept.  The 1/x factors from out-of-plane derivatives are kept as
    separate Laurent powers p so that differentiating a coefficient never finite-differences a function
    singular on the axis."""

    def __init__(self, n, pax, peq, q=0, C=None):
        self.n = n
        self.C = {} if C is None else C
        self.pax, self.peq, self.q = pax, peq, q

    def addto(self, key, vec):
        if key in self.C:
            self.C[key] = self.C[key] + vec
        else:
            self.C[key] = vec

    def __add__(self, o):
        if o is None:
            return self
        assert (self.pax, self.peq, self.q) == (o.pax, o.peq, o.q), ((self.pax, self.peq, self.q), (o.pax, o.peq, o.q))
        C = dict(self.C)
        for k, v in o.C.items():
            C[k] = C[k] + v if k in C else v
        return Jet(self.n, self.pax, self.peq, self.q, C)

    __radd__ = __add__

    def __sub__(self, o):
        if o is None:
            return self
        return self + o.scale(-1.0)

    def scale(self, a):
        return Jet(self.n, self.pax, self.peq, self.q, {k: v * a for k, v in self.C.items()})

    def mulf(self, F):
        """Multiply by a background Field (pointwise, regular)."""
        return Jet(self.n, self.pax * F.pax, self.peq * F.peq, self.q + F.q,
                   {k: v * F.v for k, v in self.C.items()})

    def total(self, x, nu=None):
        out = np.zeros((self.n, NU if nu is None else nu, NS), complex)
        for (p, B, s), v in self.C.items():
            out[:, B, s] += v / x ** p
        return out


def add(*js):
    out = None
    for j in js:
        if j is None:
            continue
        out = j if out is None else out + j
    return out


# unknown parities
def unknown_parities(m, kaz=0, scalar_parity=1):
    """Parities of the unknowns: h_ab (azimuthal number kaz), dPhi (m + kaz) and dPhi^* (kaz - m).
    dPhi has the equatorial parity of the background scalar (sector with h_ab even under z -> -z)."""
    pa = np.zeros(NU, int)
    pe = np.zeros(NU, int)
    for k, (a, b) in enumerate(HCOMP):
        pa[k], pe[k] = idx_parity((a, b))
        pa[k] *= (-1) ** kaz
    pa[UA] = pa[UB] = (-1) ** (m + kaz)
    pe[UA] = pe[UB] = 1 if scalar_parity is None else scalar_parity
    return pa, pe


class Problem:
    nu = NU                             # number of unknowns (subclasses with other matter override)

    def __init__(self, bs2d_path, grid, kappa=8 * np.pi, potential='mini', mu=1.0, lam=0.0, sigma_sol=0.05,
                 eq_sector=1, kaz=0, scalar_parity=None):
        """scalar_parity: equatorial parity of the background scalar (+1 even, -1 dipolar/odd); None reads
        it off the background (phi on the equator vanishes for odd stars).  eq_sector = +1 keeps the
        metric perturbation even under z -> -z (dPhi then has the parity of Phi0), -1 flips every unknown."""
        self.G = grid
        self.scalar_parity = scalar_parity
        self.kaz = kaz
        self.kappa = kappa
        self.pot = (potential, mu * mu, lam, sigma_sol * sigma_sol)
        self.read_background(bs2d_path)
        self.upa, self.upe = unknown_parities(self.m, kaz, self.scalar_parity)
        if eq_sector == -1:
            # equatorially odd perturbations: flip the eq parity of every unknown
            self.upe = -self.upe
        self.setup_background()

    # -------------------------------------------------------------- potential
    def U(self, x):
        k, mu2, lam, s2 = self.pot
        if k == 'repulsive':
            return mu2 * x + lam * x * x
        if k == 'solitonic':
            return mu2 * x * (1 - 2 * x / s2) ** 2
        return mu2 * x

    def dU(self, x):
        k, mu2, lam, s2 = self.pot
        if k == 'repulsive':
            return mu2 + 2 * lam * x
        if k == 'solitonic':
            b = 1 - 2 * x / s2
            return mu2 * (b * b - 4 * x * b / s2)
        return mu2 + 0 * x

    def ddU(self, x):
        k, mu2, lam, s2 = self.pot
        if k == 'repulsive':
            return 2 * lam + 0 * x
        if k == 'solitonic':
            b = 1 - 2 * x / s2
            return mu2 * (-4 * b / s2 - 4 * b / s2 + 8 * x / s2 ** 2)
        return 0 * x

    # -------------------------------------------------------------- background
    def read_background(self, path):
        hdr = open(path).readline() + open(path).read(4000)
        import re
        self.m = int(re.search(r' m=(\d+)', hdr).group(1))
        self.omega = float(re.search(r' omega=([0-9.eE+-]+)', hdr).group(1))
        a = np.loadtxt(path)
        ni, nj = int(a[:, 0].max()) + 1, int(a[:, 1].max()) + 1
        a = a[np.lexsort((a[:, 1], a[:, 0]))]
        r = a[:, 2].reshape(ni, nj)[:, 0]
        th = a[:, 3].reshape(ni, nj)[0, :]
        fld = {n: a[:, 4 + k].reshape(ni, nj) for k, n in enumerate(['f', 'l', 'g', 'W', 'phi'])}
        if self.scalar_parity is None and 'phi' in fld:
            ph = np.abs(fld['phi'])
            self.scalar_parity = -1 if ph[:, -1].max() < 1e-8 * max(ph.max(), 1e-300) else 1
        # parity extensions: theta -> -theta (axis), pi - theta (equator); r -> -r
        m = self.m
        # parity about the axis (th -> -th) and under r -> -r at fixed th (the point (-x, -z)):
        # f, l, g, W are even about the axis; W = r * (frame dragging) is odd in r; phi ~ (-1)^m both.
        par_th0 = {'f': 1, 'l': 1, 'g': 1, 'W': 1, 'phi': (-1) ** m}
        par_r = {'f': 1, 'l': 1, 'g': 1, 'W': -1, 'phi': (-1) ** m}
        sp = getattr(self, 'scalar_parity', 1) or 1
        par_eq = {'f': 1, 'l': 1, 'g': 1, 'W': 1, 'phi': sp}
        self.bg_raw = (r, th, fld)
        self.splines = {}
        if r[0] < 1e-12:
            r = r.copy(); r[0] = 0.0
        th = th.copy(); th[0] = 0.0; th[-1] = 0.5 * np.pi
        thx = np.concatenate([-th[:0:-1], th, np.pi - th[-2::-1]])
        rx = np.concatenate([-r[:0:-1], r]) if r[0] == 0 else np.concatenate([-r[::-1], r])
        for n, F in fld.items():
            pa, prr = par_th0[n], par_r[n]
            pq = par_eq.get(n, 1)
            Fth = np.concatenate([pa * F[:, :0:-1], F, pq * F[:, -2::-1]], axis=1)
            # the point (-r, th) is (-x, -z): F(-r, th) = prr * F(r, pi - th) = prr * pq * F(r, th)
            # (until 2026-12-19 the theta axis was reversed here, i.e. F(r, pi/2 - th) was used; that
            # only affected the spline within the first solver cell of the origin)
            if r[0] == 0:
                Fr = np.concatenate([prr * pq * Fth[:0:-1, :], Fth], axis=0)
            else:
                Fr = np.concatenate([prr * pq * Fth[::-1, :], Fth], axis=0)
            self.splines[n] = RectBivariateSpline(rx, thx, Fr, kx=5, ky=5)
        self.r_bg_max = r.max()

    def bgval(self, n, rr, tt, dr=0, dt=0):
        out = self.splines[n].ev(np.minimum(rr, self.r_bg_max), tt, dx=dr, dy=dt)
        far = rr > self.r_bg_max
        if np.any(far):
            # beyond the solver's last finite radius: asymptotic values
            asym = {'f': 1.0, 'l': 1.0, 'g': 1.0, 'W': 0.0, 'phi': 0.0}[n]
            out = np.where(far, asym if (dr == 0 and dt == 0) else 0.0, out)
        return out

    def setup_background(self):
        G = self.G
        rr, tt = G.r, G.th
        f, l, g, W = (self.bgval(n, rr, tt) for n in ['f', 'l', 'g', 'W'])
        self.bg = dict(f=f, l=l, g=g, W=W)
        s = G.sin
        n = G.n
        gm = [[None] * 4 for _ in range(4)]
        z0 = np.zeros(n)
        vals = {(T, T): -f + l * s ** 2 * W ** 2 / f, (T, Y): -(l / f) * s * W,
                (X, X): l * g / f, (Z, Z): l * g / f, (Y, Y): l / f}
        for a_ in range(4):
            for b_ in range(4):
                v = vals.get((a_, b_), vals.get((b_, a_), z0))
                gm[a_][b_] = Field(v, *idx_parity((a_, b_)))
        self.g = gm
        # inverse metric (pointwise)
        Gm = np.zeros((n, 4, 4))
        for a_ in range(4):
            for b_ in range(4):
                Gm[:, a_, b_] = gm[a_][b_].v.real
        Gi = np.linalg.inv(Gm)
        self.gi = [[Field(Gi[:, a_, b_], *idx_parity((a_, b_))) for b_ in range(4)] for a_ in range(4)]
        # derivatives of the metric: dg[c][a][b] = d_c g_ab
        dg = [[[None] * 4 for _ in range(4)] for _ in range(4)]
        for a_ in range(4):
            for b_ in range(4):
                F = gm[a_][b_]
                dg[T][a_][b_] = Field(z0, F.pax, F.peq)
                dg[X][a_][b_] = Field(G.deriv(F.v, 'x', F.pax, F.peq), -F.pax, F.peq)
                dg[Z][a_][b_] = Field(G.deriv(F.v, 'z', F.pax, F.peq), F.pax, -F.peq)
        for a_ in range(4):
            for b_ in range(4):
                v = self._lie_y_field(lambda i, j: gm[i][j].v, (a_, b_))
                dg[Y][a_][b_] = Field(v, *[p * q for p, q in zip(idx_parity((a_, b_)), (-1, 1))])
        # Christoffels Gam[l][a][b]
        Gam = [[[None] * 4 for _ in range(4)] for _ in range(4)]
        for l_ in range(4):
            for a_ in range(4):
                for b_ in range(4):
                    v = np.zeros(n, complex)
                    for k_ in range(4):
                        v += 0.5 * self.gi[l_][k_].v * (dg[a_][k_][b_].v + dg[b_][k_][a_].v - dg[k_][a_][b_].v)
                    Gam[l_][a_][b_] = Field(v, *idx_parity((l_, a_, b_)))
        self.Gam = Gam
        self.setup_matter()

    def setup_matter(self):
        G = self.G
        rr, tt = G.r, G.th
        ph = self.bgval('phi', rr, tt)
        # scalar field: Phi0 (charge +1), dPhi0_a, and second derivatives
        self.phi = Field(ph, (-1) ** self.m, self.scalar_parity, q=1)
        self.dphi = self._grad_charged(self.phi)
        self.ddphi = self._hess_charged(self.dphi)
        self.Uv = Field(self.U(ph ** 2), 1, 1)
        self.dUv = Field(self.dU(ph ** 2), 1, 1)
        self.ddUv = Field(self.ddU(ph ** 2), 1, 1)
        self.bg['phi'] = ph

    def _lie_y_field(self, get, idx, q=0):
        """d_y of a background tensor component at y = 0 via axisymmetry (charge q)."""
        G = self.G
        v = 1j * q * self.m * get(*idx)
        for k, i in enumerate(idx):
            if i == X:
                j = list(idx); j[k] = Y
                v = v - get(*j)
            elif i == Y:
                j = list(idx); j[k] = X
                v = v + get(*j)
        return v / G.x

    def _grad_charged(self, F):
        G = self.G
        out = [None] * 4
        out[T] = Field(1j * F.q * self.omega * F.v, F.pax, F.peq, F.q)
        out[X] = Field(G.deriv(F.v, 'x', F.pax, F.peq), -F.pax, F.peq, F.q)
        out[Z] = Field(G.deriv(F.v, 'z', F.pax, F.peq), F.pax, -F.peq, F.q)
        out[Y] = Field(1j * F.q * self.m * F.v / G.x, -F.pax, F.peq, F.q)
        return out

    def _hess_charged(self, dF):
        """nabla_a nabla_b Phi0 (covariant)."""
        G = self.G
        q = dF[0].q
        H = [[None] * 4 for _ in range(4)]
        get = lambda i: dF[i].v
        for a_ in range(4):
            for b_ in range(4):
                Fb = dF[b_]
                if a_ == T:
                    v = 1j * q * self.omega * Fb.v
                elif a_ == X:
                    v = G.deriv(Fb.v, 'x', Fb.pax, Fb.peq)
                elif a_ == Z:
                    v = G.deriv(Fb.v, 'z', Fb.pax, Fb.peq)
                else:
                    v = self._lie_y_field(lambda i: dF[i].v, (b_,), q=q)
                for l_ in range(4):
                    v = v - self.Gam[l_][a_][b_].v * dF[l_].v
                H[a_][b_] = Field(v, *[p * s for p, s in zip(idx_parity((a_, b_)), (dF[T].pax, dF[T].peq))], q)
        return H

    # -------------------------------------------------------------- jet calculus
    def jet_unknown(self, B, pax, peq, q=0, coef=1.0):
        return Jet(self.G.n, pax, peq, q, {(0, B, S0): np.full(self.G.n, coef, complex)})

    def d_jet(self, J, which):
        """Partial derivative of a scalar-component jet along t, x or z (y is handled by lie_y)."""
        n = self.G.n
        sh = SHIFT[which]
        for (p, B, s) in J.C:
            assert s < 4, "second derivative of a second-order jet"
        if which == 't':
            out = Jet(n, J.pax, J.peq, J.q)
            for (p, B, s), v in J.C.items():
                out.addto((p, B, sh[s]), v)
                out.addto((p, B, s), 1j * J.q * self.omega * v)
            return out
        out = Jet(n, *((-J.pax, J.peq) if which == 'x' else (J.pax, -J.peq)), J.q)
        for (p, B, s), col in J.C.items():
            if not np.any(col):
                continue
            pa = J.pax * self.upa[B] * SLOT_AX[s] * (-1) ** p
            pe = J.peq * self.upe[B] * SLOT_EQ[s]
            out.addto((p, B, s), self.G.deriv(col, which, pa, pe))
            if which == 'x' and p > 0:
                out.addto((p + 1, B, s), -p * col)
            out.addto((p, B, sh[s]), col)
        return out

    def lie_y(self, comps, idx, q):
        """d_y of component idx of a tensor whose components are given by comps(idx) -> Jet."""
        G = self.G
        base = comps(idx)
        # every jet is linear in the unknowns, which all carry e^{i kaz varphi}
        lam = q * self.m + self.kaz
        out = base.scale(1j * lam) if lam != 0 else None
        for k, i in enumerate(idx):
            if i == X:
                j = list(idx); j[k] = Y
                out = add(out, comps(tuple(j)).scale(-1.0))
            elif i == Y:
                j = list(idx); j[k] = X
                out = add(out, comps(tuple(j)))
        if out is None:
            out = Jet(G.n, base.pax, base.peq, base.q)
        # divide by x: raise the Laurent power; d_y flips the axis parity
        return Jet(G.n, -base.pax, base.peq, base.q, {(p + 1, B, s): v for (p, B, s), v in out.C.items()})

    def partial(self, comps, a, idx, q):
        if a == Y:
            return self.lie_y(comps, idx, q)
        return self.d_jet(comps(idx), {T: 't', X: 'x', Z: 'z'}[a])

    def cov(self, comps, a, idx, q=0, upper=()):
        """nabla_a of a tensor (all indices lower unless listed in upper)."""
        out = self.partial(comps, a, idx, q)
        for k, i in enumerate(idx):
            for l_ in range(4):
                j = list(idx); j[k] = l_
                if k in upper:
                    term = comps(tuple(j)).mulf(self.Gam[i][a][l_])
                    out = out + term
                else:
                    term = comps(tuple(j)).mulf(self.Gam[l_][a][i])
                    out = out - term
        return out

    # -------------------------------------------------------------- the operator
    def fix_phase_mode(self, floor=1e-6):
        """Make the U(1) phase rotation dPhi = i Phi0 (h = 0) an exact zero mode of the discrete operator.

        On it the linearised KG reduces to i (box Phi0 - U' Phi0), the background KG residual on this grid.
        It splits the zero mode and its Jordan partner into a spurious pair +-delta (delta ~ sqrt(residual)),
        which collides with the fundamental mode near the mass maximum.  Subtracting (residual / Phi0) dPhi
        (a shift of U' by O(truncation error)) removes it; below floor * max|phi| no correction is applied."""
        G = self.G
        n = G.n
        U0 = np.zeros(self.nu * n, complex)
        U0[UA * n:(UA + 1) * n] = 1j * self.phi.v
        U0[UB * n:(UB + 1) * n] = -1j * np.conj(self.phi.v)
        ph = self.phi.v
        big = np.abs(ph) > floor * np.abs(ph).max()
        for name, B, sgn in (('KG', UA, 1j), ('KGc', UB, -1j)):
            J = getattr(self, name)
            res = jet_apply(self, J, U0, 0.0)
            corr = np.zeros(n, complex)
            corr[big] = res[big] / (sgn * (ph[big] if B == UA else np.conj(ph[big])))
            self.phase_residual = getattr(self, 'phase_residual', {})
            self.phase_residual[name] = np.abs(res).max()
            Jc = self.jet_unknown(B, self.upa[B], self.upe[B], q=(1 if B == UA else -1)).mulf(Field(-corr, 1, 1))
            setattr(self, name, J + Jc)

    def build(self, reduced=True, damp=0.0, phase_fix=False, gsrc=0.0):
        G = self.G
        n = G.n
        gi = self.gi
        kap = self.kappa

        def h(idx):
            a_, b_ = idx
            B = HIDX[(a_, b_)]
            return self.jet_unknown(B, self.upa[B], self.upe[B])

        # nabla h (rank 3: c, a, b)
        cache_dh = {}

        def dh(idx):
            if idx not in cache_dh:
                c_, a_, b_ = idx
                cache_dh[idx] = self.cov(h, c_, (a_, b_))
            return cache_dh[idx]

        # trace h and its gradient
        trh = None
        for a_ in range(4):
            for b_ in range(4):
                if np.any(gi[a_][b_].v):
                    trh = add(trh, h((a_, b_)).mulf(gi[a_][b_]))
        self.trh = trh
        trh_c = lambda idx: trh
        dtrh = {a_: self.partial(trh_c, a_, (), 0) for a_ in range(4)}

        # V_b = g^{ac} nabla_c h_ab - (1/2) d_b trh
        V = {}
        for b_ in range(4):
            v = dtrh[b_].scale(-0.5)
            for a_ in range(4):
                for c_ in range(4):
                    if np.any(gi[a_][c_].v):
                        v = v + dh((c_, a_, b_)).mulf(gi[a_][c_])
            V[b_] = v
        # gauge source (optional): impose V_b = gsrc * h_{bt} instead of V_b = 0.  Physical modes do not
        # depend on gsrc; pure-gauge modes (and constraint-violating ones) do, which identifies them.
        # Vg is the gauge-condition violation; the exact KG equation below keeps the true V.
        Vtrue = V
        if gsrc != 0.0:
            V = {b_: V[b_] - h((b_, T) if (b_, T) in HIDX else (T, b_)).scale(gsrc) for b_ in range(4)}
        self.V = V

        # second covariant derivative of h: nabla_d nabla_c h_ab
        def ddh(d_, c_, a_, b_):
            return self.cov(lambda idx: dh(idx), d_, (c_, a_, b_))

        # Hessian of trh
        def ddtrh(a_, b_):
            return self.cov(lambda idx: dtrh[idx[0]], a_, (b_,))

        # dR_ab = 1/2 (nabla^c nabla_a h_bc + nabla^c nabla_b h_ac - box h_ab - nabla_a nabla_b trh)
        E = {}
        nz = [(a_, c_) for a_ in range(4) for c_ in range(4) if np.any(gi[a_][c_].v)]
        for (a_, b_) in HCOMP:
            box = None
            t1 = None
            t2 = None
            for (c_, d_) in nz:
                box = add(box, ddh(c_, d_, a_, b_).mulf(gi[c_][d_]))
                t1 = add(t1, ddh(d_, a_, b_, c_).mulf(gi[c_][d_]))
                t2 = add(t2, ddh(d_, b_, a_, c_).mulf(gi[c_][d_]))
            dR = add(t1, t2, box.scale(-1.0), ddtrh(a_, b_).scale(-1.0)).scale(0.5)
            if reduced:
                dV = add(self.cov(lambda idx: V[idx[0]], a_, (b_,)), self.cov(lambda idx: V[idx[0]], b_, (a_,)))
                dR = dR - dV.scale(0.5)
                if damp != 0.0:
                    # constraint damping (Gundlach et al. 2005): damp * (n_a V_b + n_b V_a - g_ab n^c V_c),
                    # n_a = -alpha delta_a^t; vanishes on solutions with V = 0
                    alpha = 1.0 / np.sqrt(-gi[T][T].v.real)
                    nV = None
                    for c_ in range(4):
                        if np.any(gi[c_][T].v):
                            nV = add(nV, V[c_].mulf(Field(-alpha * gi[c_][T].v, gi[c_][T].pax, gi[c_][T].peq)))
                    dmp = nV.mulf(Field(-self.g[a_][b_].v, self.g[a_][b_].pax, self.g[a_][b_].peq))
                    if a_ == T:
                        dmp = dmp + V[b_].mulf(Field(-alpha, 1, 1))
                    if b_ == T:
                        dmp = dmp + V[a_].mulf(Field(-alpha, 1, 1))
                    dR = dR + dmp.scale(damp)
            E[(a_, b_)] = dR
        self.E_R = dict(E)

        # matter.  Unknowns: UA = dPhi (charge +1, azimuthal number m + kaz), UB = dPhi^* (charge -1,
        # azimuthal number kaz - m), both proportional to e^{i (kaz varphi - sigma t)}.  For kaz = 0 and a
        # real perturbation, UA = (a + i b) and UB = (a - i b) in terms of dPhi = e^{i(w t + m varphi)}(a + i b).
        dphi_j = self.jet_unknown(UA, self.upa[UA], self.upe[UA], q=1)
        dphic_j = self.jet_unknown(UB, self.upa[UB], self.upe[UB], q=-1)
        grad_dphi = [self.partial(lambda idx: dphi_j, a_, (), 1) for a_ in range(4)]
        grad_dphic = [self.partial(lambda idx: dphic_j, a_, (), -1) for a_ in range(4)]
        dphi0 = self.dphi
        dphi0c = [Field(np.conj(F.v), F.pax, F.peq, -F.q) for F in dphi0]
        phi0 = self.phi
        phi0c = Field(np.conj(phi0.v), phi0.pax, phi0.peq, -phi0.q)
        # d|Phi|^2 = Phi0^* dPhi + Phi0 dPhi^*  (charge 0)
        dmod2 = dphi_j.mulf(phi0c) + dphic_j.mulf(phi0)
        for (a_, b_) in HCOMP:
            dS = add(grad_dphic[a_].mulf(dphi0[b_]), grad_dphic[b_].mulf(dphi0[a_]),
                     grad_dphi[b_].mulf(dphi0c[a_]), grad_dphi[a_].mulf(dphi0c[b_]))
            dS = dS + h((a_, b_)).mulf(self.Uv)
            dS = dS + dmod2.mulf(Field(self.g[a_][b_].v * self.dUv.v, self.g[a_][b_].pax, self.g[a_][b_].peq))
            E[(a_, b_)] = E[(a_, b_)] - dS.scale(kap)
        # Klein-Gordon: box dPhi - h^{ab} nabla_a nabla_b Phi0 - V^c d_c Phi0 - U' dPhi - U'' d|Phi|^2 Phi0,
        # and the same for dPhi^* with the conjugate background (charge -1).
        hup = {}
        for a_ in range(4):
            for b_ in range(4):
                if not np.any(self.ddphi[a_][b_].v):
                    continue
                acc = None
                for c_ in range(4):
                    if not np.any(gi[a_][c_].v):
                        continue
                    for d_ in range(4):
                        if not np.any(gi[b_][d_].v):
                            continue
                        acc = add(acc, h((c_, d_)).mulf(Field(gi[a_][c_].v * gi[b_][d_].v,
                                                               gi[a_][c_].pax * gi[b_][d_].pax,
                                                               gi[a_][c_].peq * gi[b_][d_].peq)))
                hup[(a_, b_)] = acc
        Vup = {}
        for c_ in range(4):
            acc = None
            for d_ in range(4):
                if np.any(gi[c_][d_].v):
                    acc = add(acc, Vtrue[d_].mulf(gi[c_][d_]))
            Vup[c_] = acc

        def kg(dj, grad, q, ph0, dph0, ddph0):
            box = None
            for (c_, d_) in nz:
                box = add(box, self.cov(lambda idx: grad[idx[0]], c_, (d_,), q=q).mulf(gi[c_][d_]))
            out = box
            for key, hj in hup.items():
                out = out - hj.mulf(ddph0[key[0]][key[1]])
            for c_ in range(4):
                out = out - Vup[c_].mulf(dph0[c_])
            out = out - dj.mulf(self.dUv)
            out = out - dmod2.mulf(Field(self.ddUv.v * ph0.v, ph0.pax, ph0.peq, ph0.q))
            return out

        ddphic = [[Field(np.conj(F.v), F.pax, F.peq, -F.q) for F in row] for row in self.ddphi]
        KG = kg(dphi_j, grad_dphi, 1, phi0, dphi0, self.ddphi)
        KGc = kg(dphic_j, grad_dphic, -1, phi0c, dphi0c, ddphic)
        self.KGc = KGc
        self.E = E
        self.KG = KG
        if phase_fix:
            self.fix_phase_mode()
        return E, KG

    # -------------------------------------------------------------- matrices
    def row_jets(self):
        """Equations in the order of the unknowns: 10 E_ab, then the matter equations."""
        return [self.E[c] for c in HCOMP] + [self.KG, self.KGc]

    reg_map = None

    def reg_terms(self, B):
        if self.reg_map is None:
            return ((B, 1.0, 0),)
        return self.reg_map[B]

    def to_physical(self, W):
        """Perturbation U (the unknowns of the jets) from the solved-for vector W (see reg_map)."""
        if self.reg_map is None:
            return W
        n = self.G.n
        U = np.zeros_like(W)
        if getattr(self.G, 'spectral', False):
            Wv = np.concatenate([self.G.eval_matrix(self.w_n[B], self.w_pe[B]) @ W[B * n:(B + 1) * n]
                                 for B in range(self.nu)])
            for B in range(self.nu):
                for (Bw, alpha, q) in self.reg_map[B]:
                    U[B * n:(B + 1) * n] += alpha * Wv[Bw * n:(Bw + 1) * n]
            return U
        for B in range(self.nu):
            for (Bw, alpha, q) in self.reg_map[B]:
                U[B * n:(B + 1) * n] += alpha * self.G.x ** q * W[Bw * n:(Bw + 1) * n]
        return U

    def col_key(self, B, s, q, Bw):
        if getattr(self.G, 'spectral', False):
            return ('spec', SLOT_NX[s], SLOT_NZ[s], abs(self.w_n[Bw]), self.w_pe[Bw])
        return (B, s, q)

    def col_matrix(self, B, s, q, Bw):
        """Spatial part of slot s of unknown B, as a matrix acting on the solved-for variable Bw."""
        if getattr(self.G, 'spectral', False):
            return self.G.Dspec(SLOT_NX[s], SLOT_NZ[s], self.w_n[Bw], self.w_pe[Bw])
        return self.deriv_matrix(B, s) if q == 0 else self.deriv_matrix_xq(B, s, q)

    # ---- axis-regular (spectral) representation
    def matter_groups(self):
        """Matter unknowns for spectral_setup: ('scalar', B, lam) or ('vector', B0, lam)."""
        return [('scalar', UA, self.m + self.kaz), ('scalar', UB, self.kaz - self.m)]

    def spectral_setup(self):
        """Solved-for variables W: Cartesian helicity components, each a scalar function with azimuthal
        number w_n and equatorial parity w_pe.  For a tensor with azimuthal number lam (L_xi T = i lam T),
        V_+- = V_x +- i V_y has number lam +- 1; for h_ab: h_tt, h_tz, h_zz, h_xx + h_yy (lam),
        h_t+-, h_z+- (lam +- 1), h_++ = h_xx - h_yy + 2i h_xy and h_-- (lam +- 2).  Slots: W_t+ in (t,x),
        W_t- in (t,y), W_z+ in (x,z), W_z- in (y,z), W_++ in (x,x), W_-- in (y,y), W_+- in (x,y)."""
        lam = self.kaz
        H = HIDX
        reg = {B: ((B, 1.0, 0),) for B in range(self.nu)}
        wn = np.zeros(self.nu, int)
        wpe = np.array(self.upe, int).copy()
        for c in ((T, T), (T, Z), (Z, Z)):
            wn[H[c]] = lam
        wn[H[(T, X)]], wn[H[(T, Y)]] = lam + 1, lam - 1
        wn[H[(X, Z)]], wn[H[(Y, Z)]] = lam + 1, lam - 1
        wn[H[(X, X)]], wn[H[(Y, Y)]], wn[H[(X, Y)]] = lam + 2, lam - 2, lam
        for a in (T, Z):
            p, mi = H[(a, X)], H[(a, Y)]
            reg[p] = ((p, 0.5, 0), (mi, 0.5, 0))
            reg[mi] = ((p, -0.5j, 0), (mi, 0.5j, 0))
        pp, mm, pm = H[(X, X)], H[(Y, Y)], H[(X, Y)]
        reg[pp] = ((pm, 0.5, 0), (pp, 0.25, 0), (mm, 0.25, 0))
        reg[mm] = ((pm, 0.5, 0), (pp, -0.25, 0), (mm, -0.25, 0))
        reg[pm] = ((pp, -0.25j, 0), (mm, 0.25j, 0))
        for kind, B0, lm in self.matter_groups():
            if kind == 'scalar':
                wn[B0] = lm
            else:
                for a in (T, Z):
                    wn[B0 + a] = lm
                wn[B0 + X], wn[B0 + Y] = lm + 1, lm - 1
                reg[B0 + X] = ((B0 + X, 0.5, 0), (B0 + Y, 0.5, 0))
                reg[B0 + Y] = ((B0 + X, -0.5j, 0), (B0 + Y, 0.5j, 0))
        self.reg_map, self.w_n, self.w_pe = reg, wn, wpe

    def deriv_matrix_xq(self, B, s, q):
        """Spatial part of slot s acting on x^q W (W with the parity of unknown B; q even), by Leibniz."""
        from math import comb, factorial
        nx = SLOT_NX[s]
        x = self.G.x
        M = None
        for j in range(0, min(nx, q) + 1):
            s2 = {(0, 0): S0, (1, 0): Sx, (0, 1): Sz, (2, 0): Sxx, (1, 1): Sxz, (0, 2): Szz}[(nx - j, SLOT_NZ[s])]
            T_ = sps.diags(comb(nx, j) * factorial(q) / factorial(q - j) * x ** (q - j)) @ self.deriv_matrix(B, s2)
            M = T_ if M is None else M + T_
        return M.tocsr()

    def deriv_matrix(self, B, s):
        """Sparse matrix for the spatial part of slot s acting on unknown B (t-derivatives separate)."""
        G = self.G
        pa, pe = self.upa[B], self.upe[B]
        I = sps.identity(G.n, format='csr')
        nx, nz = SLOT_NX[s], SLOT_NZ[s]
        if getattr(G, 'compact2', False) and nx + nz == 2:
            return G.D2({(2, 0): 'xx', (1, 1): 'xz', (0, 2): 'zz'}[(nx, nz)], pa, pe)
        M = I
        cur_pa, cur_pe = pa, pe
        for _ in range(nz):
            M = G.D('z', cur_pa, cur_pe) @ M
            cur_pe = -cur_pe
        for _ in range(nx):
            M = G.D('x', cur_pa, cur_pe) @ M
            cur_pa = -cur_pa
        return M

    def matrices(self, sommerfeld=True):
        """A0, A1, A2 with d_t -> -i sigma: A(sigma) = A0 + sigma A1 + sigma^2 A2 (rows: 10 E_ab, KG, conjugate KG)."""
        G = self.G
        n = G.n
        NU = self.nu
        if getattr(G, 'spectral', False) and self.reg_map is None:
            self.spectral_setup()
        rows_def = [(J, 'id') for J in self.row_jets()]
        assert len(rows_def) == NU
        blocks = [[[None] * NU for _ in range(len(rows_def))] for _ in range(3)]
        Dm = {}
        for A, (J, mode) in enumerate(rows_def):
            Jt = J.total(G.x, NU)
            for B in range(NU):
                for s in range(NS):
                    c = Jt[:, B, s]
                    if not np.any(c):
                        continue
                    if mode == 're':
                        c = c.real + 0j
                    elif mode == 'im':
                        c = c.imag + 0j
                    if not np.any(c):
                        continue
                    nt = SLOT_NT[s]
                    # (-i sigma)^nt
                    fac = (-1j) ** nt
                    # unknown B in terms of the solved-for variables W: U_B = sum alpha x^q W_Bw
                    # (identity unless the subclass sets self.reg_map, e.g. for axis regularity)
                    for (Bw, alpha, q) in self.reg_terms(B):
                        key = self.col_key(B, s, q, Bw)
                        if key not in Dm:
                            Dm[key] = self.col_matrix(B, s, q, Bw)
                        M = sps.diags(c * fac * alpha) @ Dm[key]
                        blocks[nt][A][Bw] = M if blocks[nt][A][Bw] is None else blocks[nt][A][Bw] + M
        mats = []
        for p in range(3):
            bl = [[(blocks[p][A][B] if blocks[p][A][B] is not None else None) for B in range(NU)] for A in range(NU)]
            for A in range(NU):
                if bl[A][A] is None:
                    bl[A][A] = sps.csr_matrix((n, n))
            mats.append(sps.bmat(bl, format='csr').astype(complex))
        A0, A1, A2 = mats
        # outer boundary: last radial ring
        G = self.G
        outer = np.array([G.ij(G.Ns - 1, j) for j in range(G.Nth)])
        A0 = A0.tolil(); A1 = A1.tolil(); A2 = A2.tolil()
        sdr = 1.0 / G.drds(G.s[-1])
        w = np.arange(G.Ns - 5, G.Ns)
        wts = fd_weights((w + 0.5) * G.ds, (G.Ns - 0.5) * G.ds, 1) * sdr
        R = G.r1[-1]
        for B in range(NU):
            for j in range(G.Nth):
                row = B * n + G.ij(G.Ns - 1, j)
                A0.rows[row] = []; A0.data[row] = []
                A1.rows[row] = []; A1.data[row] = []
                A2.rows[row] = []; A2.data[row] = []
                if B < 10 and sommerfeld:
                    # d_r h + h / r - i sigma h = 0  (outgoing e^{-i sigma (t - r)})
                    for wi, wt in zip(w, wts):
                        A0[row, B * n + G.ij(wi, j)] = wt
                    A0[row, row] = A0[row, row] + 1.0 / R
                    A1[row, row] = -1j
                else:
                    A0[row, row] = 1.0
        return A0.tocsr(), A1.tocsr(), A2.tocsr()


def qep_eigs(A0, A1, A2, sigma0, k=6, tol=1e-10, maxiter=None, solver=None):
    """Eigenvalues of A0 + s A1 + s^2 A2 near sigma0 (shift-invert on the companion form).

    solver: 'superlu' (scipy splu, COLAMD) or 'pardiso' (MKL PARDISO via zpardiso.py, needs the mkl
    package; several times faster). Default: env ROT_MODES_SOLVER, else pardiso if MKL loads."""
    import os
    n = A0.shape[0]
    Q = (A0 + sigma0 * A1 + sigma0 ** 2 * A2)
    solver = solver or os.environ.get('ROT_MODES_SOLVER')
    lu = None
    if solver in (None, 'pardiso'):
        try:
            from zpardiso import ZPardiso
            lu = ZPardiso(Q.tocsr())
        except (ImportError, OSError, IndexError) as e:
            if solver == 'pardiso':
                raise
    if lu is None:
        lu = spla.splu(Q.tocsc(), permc_spec='COLAMD')
    B1 = (A1 + sigma0 * A2).tocsr()
    # companion: K = [[A0, A1],[0, I]], M = [[0, -A2],[I, 0]];  (K - s0 M)^{-1} M
    def mv(v):
        x1, x2 = v[:n], v[n:]
        b1 = -(A2 @ x2)
        b2 = x1
        y1 = lu.solve(b1 - B1 @ b2)
        y2 = b2 + sigma0 * y1
        return np.concatenate([y1, y2])
    op = spla.LinearOperator((2 * n, 2 * n), matvec=mv, dtype=complex)
    try:
        nu, vec = spla.eigs(op, k=k, which='LM', tol=tol, maxiter=maxiter)
    except spla.ArpackNoConvergence as e:
        # return the converged part (may be empty)
        nu, vec = e.eigenvalues, e.eigenvectors
        if len(nu) == 0:
            return np.array([], complex), np.zeros((n, 0), complex)
    sig = sigma0 + 1.0 / nu
    order = np.argsort(np.abs(sig - sigma0))
    return sig[order], vec[:n, order]


def jet_apply(P, J, U, sigma, part='id'):
    """Evaluate a jet on a perturbation vector U (all unknowns stacked) at frequency sigma."""
    n = P.G.n
    out = np.zeros(n, complex)
    Jt = J.total(P.G.x, P.nu)
    for B in range(P.nu):
        uB = U[B * n:(B + 1) * n]
        for s in range(NS):
            c = Jt[:, B, s]
            if part == 're':
                c = c.real
            elif part == 'im':
                c = c.imag
            if not np.any(c):
                continue
            out += c * (-1j * sigma) ** SLOT_NT[s] * (P.deriv_matrix(B, s) @ uB)
    return out


def gauge_violation(P, U, sigma, rmax=None):
    """|V| / |nabla h| on the grid (r < rmax): V_b = nabla^a h_ab - d_b h / 2 must vanish for physical modes."""
    G = P.G
    sel = np.ones(G.n, bool) if rmax is None else G.r < rmax
    Vn = sum(np.linalg.norm(jet_apply(P, P.V[b], U, sigma)[sel]) ** 2 for b in range(4)) ** 0.5
    # scale: first derivatives of h
    hn = 0.0
    for B in range(10):
        uB = U[B * G.n:(B + 1) * G.n]
        for w in ('x', 'z'):
            hn += np.linalg.norm((G.D(w, P.upa[B], P.upe[B]) @ uB)[sel]) ** 2
        hn += abs(sigma) ** 2 * np.linalg.norm(uB[sel]) ** 2
        if P.kaz:
            hn += np.linalg.norm((P.kaz * uB / G.x)[sel]) ** 2
    return Vn / np.sqrt(hn)
