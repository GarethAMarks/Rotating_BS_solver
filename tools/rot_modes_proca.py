#!/usr/bin/env python3
"""Linear perturbations of rotating Proca stars (free complex vector field), frequency domain.

Extends tools/rot_modes.py (scalar boson stars) to the solver's Proca stars,
    A = e^{i(w t + m varphi)} (i V dt + H1/r dr + H2 dtheta + i H3 sin(theta) dvarphi),
    L = -F Fbar / 4 - mu^2 A Abar / 2,   R_ab = kappa S_ab,
    S_ab = T_ab - g_ab T / 2 = (1/2) g^{cd} (F_ac Fbar_bd + Fbar_ac F_bd) - (1/4) g_ab F.Fbar
           + (mu^2/2) (A_a Abar_b + Abar_a A_b).

Unknowns (18 per grid point): the ten Cartesian h_ab (Hilbert gauge, as in rot_modes.py), dA_a (U(1)
charge +1, azimuthal number m + kaz) and dAbar_a (charge -1, azimuthal number kaz - m), a = t, x, y, z,
all proportional to e^{i(kaz varphi - chi t)} in the frame co-rotating with the background phase.

Matter equations: the linearised Proca equation P_b = nabla^a F_ab - mu^2 A_b,
    dP_b = nabla^a dF_ab - h^{ac} nabla_c F_ab - V^d F_db - F^{ce} nabla_c h_eb - mu^2 dA_b
         [ + c_L nabla_b dZ ],   dF_ab = d_a dA_b - d_b dA_a,
with V^d = g^{ac} dGamma^d_ac the Hilbert-gauge vector (zero on physical solutions) and
dZ = d(nabla.A) = nabla^c dA_c - h^{ac} nabla_c A_a - V^d A_d the linearised Lorenz scalar.  For mu != 0
the divergence of P gives mu^2 nabla.A = 0, so c_L = 0 is the plain Proca equation; c_L != 0 makes the
operator a vector wave operator whose extra (Lorenz-violating) solutions depend on c_L (check dZ).

Background components (y = 0 plane, phase stripped):
    A_t = i V,  A_x = (sin th H1 + cos th H2) / r,  A_y = i H3 / r,  A_z = (cos th H1 - sin th H2) / r.
They are splined as smooth Cartesian components (axis parity (-1)^m AXP_a, equatorial parity EQP_a for
the solver's proca_parity = 1 stars).

Usage (example):
    from rot_modes_proca import *
    G = Grid(Ns=120, Nth=16, R=150, b=4)
    P = ProcaProblem('bs2d.dat', G); P.build(reduced=True, phase_fix=True)
    A0, A1, A2 = P.matrices(); chi, vec = qep_eigs(A0, A1, A2, 0.02)
"""
import re
import numpy as np
from scipy.interpolate import RectBivariateSpline

from rot_modes import (Grid, Field, Jet, Problem, add, idx_parity, jet_apply, gauge_violation, qep_eigs,
                       HCOMP, HIDX, AXP, EQP, T, X, Y, Z, S0)

NUP = 18
UA0, UB0 = 10, 14          # first dA and dAbar unknown


class ProcaProblem(Problem):
    nu = NUP

    def __init__(self, bs2d_path, grid, kappa=8 * np.pi, mu=1.0, eq_sector=1, kaz=0, lorenz_c=0.0, lorenz_damp=0.0, axis_reg=False,
                 proca_parity=None):
        """proca_parity: the solver's proca_parity (+1: A_t even under z -> -z; -1: odd, e.g. the m = 1
        spinning dipole and the m = 0 prolate star); None reads it off the background (V = 0 on the equator)."""
        self.mu2 = mu * mu
        self.proca_parity = proca_parity
        self.lorenz_c = lorenz_c
        self.lorenz_damp = lorenz_damp
        Problem.__init__(self, bs2d_path, grid, kappa=kappa, potential='mini', mu=mu, eq_sector=1, kaz=kaz)
        self.upa, self.upe = self.unknown_parities(self.m, kaz, self.proca_parity)
        if eq_sector == -1:
            self.upe = -self.upe
        if axis_reg:
            self.reg_map = self.helicity_reg_map(self.m, kaz)

    @staticmethod
    def helicity_reg_map(m, kaz):
        """Axis regularity for the vector perturbations.  For azimuthal number lam, A_t and A_z behave as
        x^|lam| and A_+- = A_x +- i A_y as x^|lam +- 1| near the axis; the parities of the Cartesian
        components only impose the parity of these powers.  Solve instead for smooth W with
            A_t = x^qt W_t, A_z = x^qt W_z, A_x = (x^q+ W_+ + x^q- W_-)/2, A_y = (x^q+ W_+ - x^q- W_-)/(2i),
        q = the power minus its parity (W_+ stored in the A_x slot, W_- in the A_y slot)."""
        reg = {B: ((B, 1.0, 0),) for B in range(NUP)}
        for B0, lam in ((UA0, m + kaz), (UB0, kaz - m)):
            qt = abs(lam) - abs(lam) % 2
            pxy = (abs(lam) + 1) % 2
            qp, qm = abs(lam + 1) - pxy, abs(lam - 1) - pxy
            reg[B0 + T] = ((B0 + T, 1.0, qt),)
            reg[B0 + Z] = ((B0 + Z, 1.0, qt),)
            reg[B0 + X] = ((B0 + X, 0.5, qp), (B0 + Y, 0.5, qm))
            reg[B0 + Y] = ((B0 + X, -0.5j, qp), (B0 + Y, 0.5j, qm))
        return reg

    def matter_groups(self):
        return [('vector', UA0, self.m + self.kaz), ('vector', UB0, self.kaz - self.m)]

    # unknown parities: h (azimuthal number kaz), dA_a (m + kaz), dAbar_a (kaz - m)
    @staticmethod
    def unknown_parities(m, kaz=0, proca_parity=1):
        pa = np.zeros(NUP, int)
        pe = np.zeros(NUP, int)
        for k, (a, b) in enumerate(HCOMP):
            pa[k], pe[k] = idx_parity((a, b))
            pa[k] *= (-1) ** kaz
        for a in range(4):
            for B0 in (UA0, UB0):
                pa[B0 + a] = AXP[a] * (-1) ** (m + kaz)
                pe[B0 + a] = EQP[a] * proca_parity
        return pa, pe

    # -------------------------------------------------------------- background
    def read_background(self, path):
        hdr = ''.join(open(path).readline() for _ in range(1)) + open(path).read(4000)
        self.m = int(re.search(r' m=(\d+)', hdr).group(1))
        self.omega = float(re.search(r' omega=([0-9.eE+-]+)', hdr).group(1))
        assert 'matter=proca' in hdr, 'not a Proca profile'
        a = np.loadtxt(path)
        ni, nj = int(a[:, 0].max()) + 1, int(a[:, 1].max()) + 1
        a = a[np.lexsort((a[:, 1], a[:, 0]))]
        r = a[:, 2].reshape(ni, nj)[:, 0]
        th = a[:, 3].reshape(ni, nj)[0, :]
        names = ['f', 'l', 'g', 'W', 'V', 'H1', 'H2', 'H3']
        raw = {n: a[:, 4 + k].reshape(ni, nj) for k, n in enumerate(names)}
        m = self.m
        dth = th[1] - th[0]
        N2 = nj - 1
        assert abs(N2 * dth - 0.5 * np.pi) < 1e-8, 'expected a uniform theta grid on [0, pi/2]'
        # drop r = 0 (Cartesian components H/r are undefined there; the r < 0 extension covers it)
        i0 = 1 if r[0] < 1e-10 else 0
        rp = r[i0:]
        sn = np.sin(th)[None, :]
        cs = np.cos(th)[None, :]
        cart = {n: raw[n][i0:] for n in ['f', 'l', 'g', 'W']}
        R_ = rp[:, None]
        H1, H2, H3, V = (raw[n][i0:] for n in ['H1', 'H2', 'H3', 'V'])
        # imaginary parts are carried as separate real fields: A_t = i V, A_y = i H3 / r
        cart['At'] = V                       # times i
        cart['Ax'] = (sn * H1 + cs * H2) / R_
        cart['Ay'] = H3 / R_                 # times i
        cart['Az'] = (cs * H1 - sn * H2) / R_
        if self.proca_parity is None:
            Vabs = np.abs(raw['V'])
            self.proca_parity = -1 if Vabs[:, -1].max() < 1e-8 * max(Vabs.max(), 1e-300) else 1
        sp = self.proca_parity
        # parities as smooth functions of (x, z): axis (x -> -x) and equator (z -> -z)
        pm = (-1) ** m
        par = {'f': (1, 1), 'l': (1, 1), 'g': (1, 1), 'W': (1, 1),
               'At': (pm * AXP[T], sp * EQP[T]), 'Ax': (pm * AXP[X], sp * EQP[X]),
               'Ay': (pm * AXP[Y], sp * EQP[Y]), 'Az': (pm * AXP[Z], sp * EQP[Z])}
        # value at polar angle k*dth for any integer k, from the quarter plane
        def ext(F, k):
            pa, pe = cur
            k = k % (4 * N2)
            if k <= N2:
                return F[:, k]
            if k <= 2 * N2:
                return pe * F[:, 2 * N2 - k]
            if k <= 3 * N2:
                return pa * pe * F[:, k - 2 * N2]
            return pa * F[:, 4 * N2 - k]
        ks = np.arange(-N2, 2 * N2 + 1)                  # theta in [-pi/2, pi]
        thx = ks * dth
        rx = np.concatenate([-rp[::-1], rp])
        self.splines = {}
        for n, F in cart.items():
            cur = par[n]
            Fth = np.stack([ext(F, k) for k in ks], axis=1)
            # the point (-r, th) is (r, th + pi); W = r * (frame dragging) carries an extra sign
            sgn = -1.0 if n == 'W' else 1.0
            Fneg = sgn * np.stack([ext(F, k + 2 * N2) for k in ks], axis=1)[::-1]
            self.splines[n] = RectBivariateSpline(rx, thx, np.concatenate([Fneg, Fth], axis=0), kx=5, ky=5)
        self.r_bg_max = rp.max()
        self.bg_raw = (r, th, raw)

    def bgval(self, n, rr, tt, dr=0, dt=0):
        out = self.splines[n].ev(np.minimum(rr, self.r_bg_max), tt, dx=dr, dy=dt)
        far = rr > self.r_bg_max
        if np.any(far):
            asym = {'f': 1.0, 'l': 1.0, 'g': 1.0}.get(n, 0.0)
            out = np.where(far, asym if (dr == 0 and dt == 0) else 0.0, out)
        return out

    # -------------------------------------------------------------- background tensor calculus
    def _partial_field(self, get, c, idx, q, par):
        """Partial derivative d_c of component idx of a background tensor (charge q, stationary)."""
        G = self.G
        v = get(*idx)
        pa, pe = par
        if c == T:
            return Field(1j * q * self.omega * v, pa, pe, q)
        if c == X:
            return Field(G.deriv(v, 'x', pa, pe), -pa, pe, q)
        if c == Z:
            return Field(G.deriv(v, 'z', pa, pe), pa, -pe, q)
        return Field(self._lie_y_field(get, idx, q=q), -pa, pe, q)

    def setup_matter(self):
        G = self.G
        rr, tt = G.r, G.th
        pm = (-1) ** self.m
        vals = {T: 1j * self.bgval('At', rr, tt), X: self.bgval('Ax', rr, tt) + 0j,
                Y: 1j * self.bgval('Ay', rr, tt), Z: self.bgval('Az', rr, tt) + 0j}
        self.bg.update({n: self.bgval(n, rr, tt) for n in ['At', 'Ax', 'Ay', 'Az']})
        self.A = [Field(vals[a], pm * AXP[a], self.proca_parity * EQP[a], q=1) for a in range(4)]
        self.Ac = [Field(np.conj(F.v), F.pax, F.peq, -1) for F in self.A]
        self.F, self.dF = self._field_strength(self.A, 1)
        self.Fc = [[Field(np.conj(Fl.v), Fl.pax, Fl.peq, -1) for Fl in row] for row in self.F]
        self.dFc = [[[Field(np.conj(Fl.v), Fl.pax, Fl.peq, -1) for Fl in row] for row in pl] for pl in self.dF]
        # nabla_c A_a (Lorenz diagnostic and dZ)
        self.dA = [[self._cov_vec(self.A, c, a, 1) for a in range(4)] for c in range(4)]
        self.dAc = [[Field(np.conj(F.v), F.pax, F.peq, -1) for F in row] for row in self.dA]
        lor = np.zeros(G.n, complex)
        for a in range(4):
            for c in range(4):
                lor += self.gi[a][c].v * self.dA[c][a].v
        self.lorenz_bg = lor
        # Proca residual of the background (nabla^a F_ab - mu^2 A_b)
        self.proca_res = []
        for b in range(4):
            v = -self.mu2 * self.A[b].v
            for a in range(4):
                for c in range(4):
                    v = v + self.gi[a][c].v * self.dF[c][a][b].v
            self.proca_res.append(v)

    def _cov_vec(self, A, c, a, q):
        pa, pe = A[a].pax, A[a].peq
        Fd = self._partial_field(lambda i: A[i].v, c, (a,), q, (pa, pe))
        v = Fd.v.copy()
        for d in range(4):
            v = v - self.Gam[d][c][a].v * A[d].v
        return Field(v, Fd.pax, Fd.peq, q)

    def _field_strength(self, A, q):
        """F_ab (partials of A) and nabla_c F_ab for a background vector of charge q."""
        dA = [[self._partial_field(lambda i: A[i].v, c, (a,), q, (A[a].pax, A[a].peq)) for a in range(4)]
              for c in range(4)]
        F = [[Field(dA[a][b].v - dA[b][a].v, dA[a][b].pax, dA[a][b].peq, q) for b in range(4)] for a in range(4)]
        dF = [[[None] * 4 for _ in range(4)] for _ in range(4)]
        for c in range(4):
            for a in range(4):
                for b in range(4):
                    Fd = self._partial_field(lambda i, j: F[i][j].v, c, (a, b), q, (F[a][b].pax, F[a][b].peq))
                    v = Fd.v.copy()
                    for d in range(4):
                        v = v - self.Gam[d][c][a].v * F[d][b].v - self.Gam[d][c][b].v * F[a][d].v
                    dF[c][a][b] = Field(v, Fd.pax, Fd.peq, q)
        return F, dF

    # -------------------------------------------------------------- the operator
    def build(self, reduced=True, damp=0.0, phase_fix=False, gsrc=0.0):
        """Einstein part as in Problem.build (Hilbert gauge, optional damping / gauge source); Proca matter."""
        G = self.G
        n = G.n
        gi = self.gi
        kap = self.kappa
        mu2 = self.mu2

        def h(idx):
            a_, b_ = idx
            B = HIDX[(a_, b_)]
            return self.jet_unknown(B, self.upa[B], self.upe[B])

        cache_dh = {}

        def dh(idx):
            if idx not in cache_dh:
                c_, a_, b_ = idx
                cache_dh[idx] = self.cov(h, c_, (a_, b_))
            return cache_dh[idx]

        trh = None
        for a_ in range(4):
            for b_ in range(4):
                if np.any(gi[a_][b_].v):
                    trh = add(trh, h((a_, b_)).mulf(gi[a_][b_]))
        self.trh = trh
        dtrh = {a_: self.partial(lambda idx: trh, a_, (), 0) for a_ in range(4)}
        V = {}
        for b_ in range(4):
            v = dtrh[b_].scale(-0.5)
            for a_ in range(4):
                for c_ in range(4):
                    if np.any(gi[a_][c_].v):
                        v = v + dh((c_, a_, b_)).mulf(gi[a_][c_])
            V[b_] = v
        Vtrue = V
        if gsrc != 0.0:
            V = {b_: V[b_] - h((b_, T) if (b_, T) in HIDX else (T, b_)).scale(gsrc) for b_ in range(4)}
        self.V = V
        self.Vtrue = Vtrue

        def ddh(d_, c_, a_, b_):
            return self.cov(lambda idx: dh(idx), d_, (c_, a_, b_))

        def ddtrh(a_, b_):
            return self.cov(lambda idx: dtrh[idx[0]], a_, (b_,))

        E = {}
        nz = [(a_, c_) for a_ in range(4) for c_ in range(4) if np.any(gi[a_][c_].v)]
        for (a_, b_) in HCOMP:
            box = t1 = t2 = None
            for (c_, d_) in nz:
                box = add(box, ddh(c_, d_, a_, b_).mulf(gi[c_][d_]))
                t1 = add(t1, ddh(d_, a_, b_, c_).mulf(gi[c_][d_]))
                t2 = add(t2, ddh(d_, b_, a_, c_).mulf(gi[c_][d_]))
            dR = add(t1, t2, box.scale(-1.0), ddtrh(a_, b_).scale(-1.0)).scale(0.5)
            if reduced:
                dV = add(self.cov(lambda idx: V[idx[0]], a_, (b_,)), self.cov(lambda idx: V[idx[0]], b_, (a_,)))
                dR = dR - dV.scale(0.5)
                if damp != 0.0:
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

        # ---------------- matter
        hup = {}
        for c_ in range(4):
            for d_ in range(4):
                acc = None
                for a_ in range(4):
                    if not np.any(gi[c_][a_].v):
                        continue
                    for b_ in range(4):
                        if not np.any(gi[d_][b_].v):
                            continue
                        acc = add(acc, h((a_, b_)).mulf(Field(gi[c_][a_].v * gi[d_][b_].v,
                                                               gi[c_][a_].pax * gi[d_][b_].pax,
                                                               gi[c_][a_].peq * gi[d_][b_].peq)))
                hup[(c_, d_)] = acc
        Vup = {}
        for c_ in range(4):
            acc = None
            for d_ in range(4):
                if np.any(gi[c_][d_].v):
                    acc = add(acc, Vtrue[d_].mulf(gi[c_][d_]))
            Vup[c_] = acc

        def raise2(Fm):
            """F^{ab} of a background rank-2 Field array."""
            out = [[None] * 4 for _ in range(4)]
            for a_ in range(4):
                for b_ in range(4):
                    v = np.zeros(n, complex)
                    for c_ in range(4):
                        for d_ in range(4):
                            v += gi[a_][c_].v * gi[b_][d_].v * Fm[c_][d_].v
                    out[a_][b_] = Field(v, Fm[a_][b_].pax, Fm[a_][b_].peq, Fm[a_][b_].q)
            return out

        Fu, Fcu = raise2(self.F), raise2(self.Fc)

        def matter_side(q):
            """Jets of the perturbed vector with charge q and its background."""
            B0 = UA0 if q == 1 else UB0
            dAj = [self.jet_unknown(B0 + a_, self.upa[B0 + a_], self.upe[B0 + a_], q=q) for a_ in range(4)]
            comps = lambda idx: dAj[idx[0]]
            pdA = {(c_, a_): self.partial(comps, c_, (a_,), q) for c_ in range(4) for a_ in range(4)}
            dFj = {(a_, b_): pdA[(a_, b_)] - pdA[(b_, a_)] for a_ in range(4) for b_ in range(4)}
            return dAj, dFj

        dAj, dFj = matter_side(1)
        dAcj, dFcj = matter_side(-1)
        A, Ac, Fb, Fcb = self.A, self.Ac, self.F, self.Fc

        def prod(F1, F2):
            return Field(F1.v * F2.v, F1.pax * F2.pax, F1.peq * F2.peq, F1.q + F2.q)

        # dS_ab
        FFc = np.zeros(n, complex)
        for a_ in range(4):
            for b_ in range(4):
                FFc += Fb[a_][b_].v * Fcu[a_][b_].v
        FFc = Field(FFc, 1, 1, 0)
        # K_ce = g^{df} F_cd Fbar_ef (symmetrised in c, e for the contraction with h^{ce})
        K = [[None] * 4 for _ in range(4)]
        for c_ in range(4):
            for e_ in range(4):
                v = np.zeros(n, complex)
                for d_ in range(4):
                    for f_ in range(4):
                        v += gi[d_][f_].v * (Fb[c_][d_].v * Fcb[e_][f_].v + Fb[e_][d_].v * Fcb[c_][f_].v) * 0.5
                K[c_][e_] = Field(v, *idx_parity((c_, e_)), 0)
        # d(F.Fbar) = -2 h^{ce} K_ce + dF_cd Fbar^{cd} + F^{cd} dFbar_cd
        dFF = None
        for c_ in range(4):
            for e_ in range(4):
                if hup[(c_, e_)] is not None and np.any(K[c_][e_].v):
                    dFF = add(dFF, hup[(c_, e_)].mulf(K[c_][e_]).scale(-2.0))
                if c_ != e_:
                    dFF = add(dFF, dFj[(c_, e_)].mulf(Fcu[c_][e_]), dFcj[(c_, e_)].mulf(Fu[c_][e_]))
        self.dFF = dFF
        for (a_, b_) in HCOMP:
            dS = None
            for c_ in range(4):
                for d_ in range(4):
                    if not np.any(gi[c_][d_].v):
                        continue
                    gcd = gi[c_][d_]
                    if c_ != a_ and d_ != b_:
                        dS = add(dS, dFj[(a_, c_)].mulf(prod(gcd, Fcb[b_][d_])), dFcj[(a_, c_)].mulf(prod(gcd, Fb[b_][d_])))
                    if c_ != b_ and d_ != a_:
                        # g^{cd} F_ac dFbar_bd + g^{cd} Fbar_ac dF_bd   (c, d swapped: g symmetric)
                        dS = add(dS, dFcj[(b_, c_)].mulf(prod(gcd, Fb[a_][d_])), dFj[(b_, c_)].mulf(prod(gcd, Fcb[a_][d_])))
            dS = dS.scale(0.5)
            for c_ in range(4):
                for d_ in range(4):
                    if hup[(c_, d_)] is None:
                        continue
                    Kab = (Fb[a_][c_].v * Fcb[b_][d_].v + Fcb[a_][c_].v * Fb[b_][d_].v)
                    if np.any(Kab):
                        dS = dS + hup[(c_, d_)].mulf(Field(-0.5 * Kab, *idx_parity((a_, b_, c_, d_)), 0))
            dS = dS + h((a_, b_)).mulf(Field(-0.25 * FFc.v, 1, 1, 0))
            gab = self.g[a_][b_]
            if np.any(gab.v):
                dS = dS + dFF.mulf(Field(-0.25 * gab.v, gab.pax, gab.peq, 0))
            dS = dS + add(dAj[a_].mulf(Ac[b_]), dAcj[b_].mulf(A[a_]), dAcj[a_].mulf(A[b_]),
                          dAj[b_].mulf(Ac[a_])).scale(0.5 * mu2)
            E[(a_, b_)] = E[(a_, b_)] - dS.scale(kap)
        self.E = E

        # Proca equations
        def proca(q, dAj_, dFj_, Ab, Fl, Fup, dFbg, dAbg):
            comps = lambda idx: dFj_[idx]
            rows = []
            dZ = None
            if True:
                # dZ = nabla^c dA_c - h^{ac} nabla_c A_a - V^d A_d
                cA = lambda idx: dAj_[idx[0]]
                for (a_, c_) in nz:
                    dZ = add(dZ, self.cov(cA, c_, (a_,), q=q).mulf(gi[a_][c_]))
                for a_ in range(4):
                    for c_ in range(4):
                        if hup[(a_, c_)] is not None and np.any(dAbg[c_][a_].v):
                            dZ = dZ - hup[(a_, c_)].mulf(dAbg[c_][a_])
                for d_ in range(4):
                    if np.any(Ab[d_].v):
                        dZ = dZ - Vup[d_].mulf(Ab[d_])
            for b_ in range(4):
                out = dAj_[b_].scale(-mu2)
                for (a_, c_) in nz:
                    out = out + self.cov(comps, c_, (a_, b_), q=q).mulf(gi[a_][c_])
                for a_ in range(4):
                    for c_ in range(4):
                        if hup[(a_, c_)] is not None and np.any(dFbg[c_][a_][b_].v):
                            out = out - hup[(a_, c_)].mulf(dFbg[c_][a_][b_])
                for d_ in range(4):
                    if np.any(Fl[d_][b_].v):
                        out = out - Vup[d_].mulf(Fl[d_][b_])
                for c_ in range(4):
                    for e_ in range(4):
                        if np.any(Fup[c_][e_].v):
                            out = out - dh((c_, e_, b_)).mulf(Fup[c_][e_])
                if self.lorenz_c != 0.0:
                    out = out + self.partial(lambda idx: dZ, b_, (), q).scale(self.lorenz_c)
                if self.lorenz_damp != 0.0 and b_ == T:
                    # - gamma n_b dZ, n_b = -alpha delta_b^t: Lorenz-violating solutions then obey a damped
                    # Klein-Gordon equation, c box Z - mu^2 Z - gamma nabla^b (n_b Z) = 0 (decay for gamma > 0)
                    alpha = 1.0 / np.sqrt(-gi[T][T].v.real)
                    out = out + dZ.mulf(Field(self.lorenz_damp * alpha, 1, 1))
                rows.append(out)
            return rows, dZ

        self.P, self.dZ = proca(1, dAj, dFj, A, Fb, Fu, self.dF, self.dA)
        self.Pc, self.dZc = proca(-1, dAcj, dFcj, Ac, Fcb, Fcu, self.dFc, self.dAc)
        if phase_fix:
            self.fix_phase_mode()
        return E, self.P

    def row_jets(self):
        return [self.E[c] for c in HCOMP] + list(self.P) + list(self.Pc)

    def fix_phase_mode(self, floor=1e-6):
        """Make dA = i A, dAbar = -i Abar (h = 0) an exact zero mode: on it dP_b = i (background residual).
        Each Proca row b gets - (residual_b / (i A_b)) dA_b where |A_b| > floor * max|A|."""
        G = self.G
        n = G.n
        U0 = np.zeros(self.nu * n, complex)
        for a_ in range(4):
            U0[(UA0 + a_) * n:(UA0 + a_ + 1) * n] = 1j * self.A[a_].v
            U0[(UB0 + a_) * n:(UB0 + a_ + 1) * n] = -1j * self.Ac[a_].v
        amax = max(np.abs(F.v).max() for F in self.A)
        self.phase_residual = {}
        for name, B0, sgn, bg in (('P', UA0, 1j, self.A), ('Pc', UB0, -1j, self.Ac)):
            rows = getattr(self, name)
            new = []
            for b_ in range(4):
                res = jet_apply(self, rows[b_], U0, 0.0)
                self.phase_residual['%s%d' % (name, b_)] = np.abs(res).max()
                big = np.abs(bg[b_].v) > floor * amax
                corr = np.zeros(n, complex)
                corr[big] = res[big] / (sgn * bg[b_].v[big])
                B = B0 + b_
                Jc = self.jet_unknown(B, self.upa[B], self.upe[B], q=(1 if B0 == UA0 else -1)).mulf(Field(-corr, 1, 1))
                new.append(rows[b_] + Jc)
            setattr(self, name, new)


def lorenz_violation(P, U, sigma, rmax=None, rmin=0.0):
    """|dZ| / |nabla dA| on the grid (rmin < r < rmax): the linearised Lorenz scalar vanishes for physical modes."""
    G = P.G
    sel = (G.r > rmin) if rmax is None else (G.r < rmax) & (G.r > rmin)
    zn = np.linalg.norm(jet_apply(P, P.dZ, U, sigma)[sel])
    an = 0.0
    for B in range(UA0, UA0 + 4):
        uB = U[B * G.n:(B + 1) * G.n]
        for w in ('x', 'z'):
            an += np.linalg.norm((G.D(w, P.upa[B], P.upe[B]) @ uB)[sel]) ** 2
        an += abs(sigma) ** 2 * np.linalg.norm(uB[sel]) ** 2
    return zn / np.sqrt(an + 1e-300)
