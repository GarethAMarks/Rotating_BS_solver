#!/usr/bin/env python3
"""Linear perturbations of rotating Dirac stars (one free spinor, mass mu), frequency domain.

Extends tools/rot_modes.py (scalar) and tools/rot_modes_proca.py (Proca) to the solver's Dirac stars
(tools/derive_dirac.py).  Background, in the solver's tetrad e^0 = sqrt f dt, e^1 = sqrt(lg/f) dr,
e^2 = sqrt(lg/f) r dth, e^3 = sqrt(l/f) r sin th (dvarphi - W/r dt) and the solver's gamma
representation ('chiral132'):
    Psi = e^{i(m varphi - w t)} (psi1, psi2, -i psi1^*, -i psi2^*),  m = m_azimuthal / 2,
    psi1 = P + i Q, psi2 = X + i Y,  P = (D1 + D2)/sqrt2, X = (D2 - D1)/sqrt2, Q = (D3 + D4)/sqrt2,
    Y = (D4 - D3)/sqrt2,
    (gamma^a e_a^mu D_mu - mu) Psi = 0,  G_ab = kappa T_ab,
    T_ab = -(i/4) sum_{(ab)} [Psibar gamma_a D_b Psi - (D_a Psibar) gamma_b Psi],  Psibar = -Psi^dagger gamma^0.

Cartesian frame.  The unknowns live on the meridional plane y = 0 with Cartesian tensor components, as
in rot_modes.py, so the spinor is re-expressed in the Cartesian-adapted tetrad
    e_t = f^{-1/2} (d_t + W sin th d_y),  e_x = sqrt(f/(lg)) d_x,  e_y = sqrt(f/l) d_y,  e_z = sqrt(f/(lg)) d_z
(at varphi = 0; it is the cylindrical orthonormal frame rotated by varphi, smooth on the axis) and the
Dirac representation gamma^t = i beta, gamma^k = i beta alpha_k, in which S_z = (i/4)[gamma^x, gamma^y]
and the reflection z -> -z (gamma^5 gamma^z) are diagonal.  Psi_cart = M(th) Psi_solver with
M (sin th gamma^1 + cos th gamma^2) M^-1 = gamma^x, M gamma^3 M^-1 = gamma^y, ... (a spin rotation by th
composed with the change of representation).  Each Cartesian component c is then a smooth function with
integer azimuthal number l_c = m + s_c (s_c = +-1/2 its S_z eigenvalue): d_varphi Psi_c = i l_c Psi_c,
because the frame rotates with varphi like the Cartesian basis.

Perturbation (18 unknowns): ten h_ab (Hilbert gauge, Einstein part of rot_modes.Problem), dPsi_c
(charge +1, azimuthal number l_c + kaz) and dPsi_c^* (charge -1, kaz - l_c), all ~ e^{i(kaz varphi - chi t)}
in the frame co-rotating with the background phase.  The tetrad perturbation is the symmetric one,
de_a^mu = -(1/2) h^mu_nu e_a^nu, so
    d omega_mu ab = (1/2) e_a^nu e_b^lam (nabla_lam h_nu mu - nabla_nu h_lam mu),
    d(Dirac) = gamma^mu D_mu dPsi - mu dPsi - (1/2) h_lam nu gamma^nu D^lam Psi
               + (1/8) nabla_lam h_nu mu (gamma^mu gamma^nu gamma^lam - gamma^mu gamma^lam gamma^nu) Psi,
which is exact (no Hilbert-gauge vector appears), and dS_ab = dT_ab - h_ab T/2 - g_ab dT/2 (dT = d(g^cd T_cd)).
The conjugate rows are the complex conjugates of the Dirac rows (h is real), in terms of dPsi^*.
"""
import re
import numpy as np
from scipy.interpolate import RectBivariateSpline

from rot_modes import (Grid, SpectralGrid, Field, Jet, Problem, add, idx_parity, jet_apply, gauge_violation,
                       qep_eigs, HCOMP, HIDX, AXP, EQP, T, X, Y, Z, S0)

NUD = 18
UP0, UC0 = 10, 14           # first dPsi and dPsi^* unknown

# ------------------------------------------------------------------ gamma matrices
_s1 = np.array([[0, 1], [1, 0]], complex)
_s2 = np.array([[0, -1j], [1j, 0]], complex)
_s3 = np.array([[1, 0], [0, -1]], complex)
_Z2, _E2 = np.zeros((2, 2), complex), np.eye(2, dtype=complex)
ETA = np.diag([-1.0, 1.0, 1.0, 1.0])


def _blk(a, b, c, d):
    return np.block([[a, b], [c, d]])


def solver_gammas():
    """chiral132 of derive_dirac.py; legs (t, r, th, varphi)."""
    g0 = 1j * _blk(_Z2, _E2, _E2, _Z2)
    return [g0] + [1j * _blk(_Z2, sk, -sk, _Z2) for sk in (_s1, _s3, _s2)]


def cart_gammas():
    """Dirac representation, mostly plus: gamma^t = i beta, gamma^k = i beta alpha_k; legs (t, x, y, z)."""
    beta = _blk(_E2, _Z2, _Z2, -_E2)
    al = [_blk(_Z2, sk, sk, _Z2) for sk in (_s1, _s2, _s3)]
    return [1j * beta] + [1j * beta @ a for a in al]


GC = cart_gammas()
GCL = [ETA[a, a] * GC[a] for a in range(4)]      # gamma_a (lower leg index)
SIGZ = np.real(np.diag(-1j * GC[X] @ GC[Y]))     # 2 S_z of the components (gamma^x gamma^y = i diag(1,-1,1,-1))


def frame_map(th):
    """M(th): Psi_cart = M Psi_solver (unitary, continuous in th, M(0) fixed by a phase convention)."""
    gs = solver_gammas()
    s, c = np.sin(th), np.cos(th)
    A = [gs[0], s * gs[1] + c * gs[2], gs[3], c * gs[1] - s * gs[2]]     # x, y, z legs in solver legs
    # M A_a = GC_a M  for a = t, x, y, z: linear in the 16 entries of M
    rows = []
    I4 = np.eye(4)
    for a in range(4):
        rows.append(np.kron(I4, A[a].T) - np.kron(GC[a], I4))
    K = np.vstack(rows)
    _, sv, vh = np.linalg.svd(K)
    assert sv[-1] < 1e-10 * sv[0] and sv[-2] > 1e-6 * sv[0], sv[-3:]
    M = vh[-1].conj().reshape(4, 4)
    M = M / np.sqrt(np.abs(np.linalg.det(M))) ** 0.5
    return M


def frame_maps(ths):
    """M(th) on a theta array, by continuation from th = 0 (phase continuous; M(0) has det 1)."""
    M = frame_map(0.0)
    M = M * np.exp(-1j * np.angle(np.linalg.det(M)) / 4)
    ths = np.asarray(ths, float)
    order = np.argsort(ths)
    out = np.zeros((len(ths), 4, 4), complex)
    cur = 0.0
    for k in order:
        tgt = ths[k]
        nst = max(1, int(np.ceil((tgt - cur) / 0.02)))
        for t_ in np.linspace(cur, tgt, nst + 1)[1:]:
            Mn = frame_map(t_)
            ov = np.trace(M.conj().T @ Mn)
            M = Mn * np.exp(-1j * np.angle(ov))
        cur = tgt
        out[k] = M
    return out


# ------------------------------------------------------------------ linear-expression helpers
def _d(J):
    """dict view of a Jet (or None)."""
    return {} if J is None else J.C


def dadd(*ds):
    out = {}
    for d in ds:
        for k, v in d.items():
            out[k] = out[k] + v if k in out else v
    return out


def dmul(d, a):
    """dict times a pointwise array (or scalar)."""
    if np.isscalar(a):
        if a == 0:
            return {}
        return {k: v * a for k, v in d.items()}
    if not np.any(a):
        return {}
    return {k: v * a for k, v in d.items()}


def sp_matvec(Mat, sj):
    """(n,4,4) or (4,4) matrix times a spinor of dicts."""
    out = []
    for c in range(4):
        acc = {}
        for d in range(4):
            coef = Mat[c, d] if Mat.ndim == 2 else Mat[:, c, d]
            if np.isscalar(coef) or coef.ndim == 0:
                if coef == 0:
                    continue
            elif not np.any(coef):
                continue
            acc = dadd(acc, dmul(sj[d], coef))
        out.append(acc)
    return out


class DiracProblem(Problem):
    nu = NUD

    def __init__(self, bs2d_path, grid, kappa=8 * np.pi, mu=1.0, eq_sector=1, kaz=0, spin_sign=-1):
        self.mu = mu
        self.spin_sign = spin_sign
        Problem.__init__(self, bs2d_path, grid, kappa=kappa, potential='mini', mu=mu, eq_sector=1, kaz=kaz)
        self.upa, self.upe = self.dirac_parities(kaz)
        if eq_sector == -1:
            self.upe = -self.upe

    def dirac_parities(self, kaz):
        pa = np.zeros(NUD, int)
        pe = np.zeros(NUD, int)
        for k, (a, b) in enumerate(HCOMP):
            pa[k], pe[k] = idx_parity((a, b))
            pa[k] *= (-1) ** kaz
        for c in range(4):
            for B0, sg in ((UP0, 1), (UC0, -1)):
                pa[B0 + c] = (-1) ** int(round(sg * self.lc[c] + kaz))
                pe[B0 + c] = self.pc[c]
        return pa, pe

    def matter_groups(self):
        out = []
        for c in range(4):
            out.append(('scalar', UP0 + c, int(round(self.lc[c] + self.kaz))))
            out.append(('scalar', UC0 + c, int(round(self.kaz - self.lc[c]))))
        return out

    # -------------------------------------------------------------- background
    def read_background(self, path):
        hdr = open(path).read(4000)
        self.m = int(re.search(r' m=(\d+)', hdr).group(1))          # m_azimuthal (odd)
        self.mD = 0.5 * self.m
        self.w = float(re.search(r' omega=([0-9.eE+-]+)', hdr).group(1))
        self.omega = -self.w            # framework convention: d_t of charge q -> i q omega
        assert 'matter=dirac' in hdr, 'not a Dirac profile'
        a = np.loadtxt(path)
        ni, nj = int(a[:, 0].max()) + 1, int(a[:, 1].max()) + 1
        a = a[np.lexsort((a[:, 1], a[:, 0]))]
        r = a[:, 2].reshape(ni, nj)[:, 0]
        th = a[:, 3].reshape(ni, nj)[0, :]
        names = ['f', 'l', 'g', 'W', 'D1', 'D2', 'D3', 'D4']
        raw = {n: a[:, 4 + k].reshape(ni, nj) for k, n in enumerate(names)}
        dth = th[1] - th[0]
        N2 = nj - 1
        assert abs(N2 * dth - 0.5 * np.pi) < 1e-8, 'expected a uniform theta grid on [0, pi/2]'
        i0 = 1 if r[0] < 1e-10 else 0
        rp = r[i0:]
        D = [raw['D%d' % k][i0:] for k in range(1, 5)]
        # equatorial symmetry of the solver: D1(pi - th) = eps D4(th), D2(pi - th) = eps D3(th)
        eqv = D[0][:, -1], D[3][:, -1]
        self.eps = 1 if np.abs(eqv[0] - eqv[1]).max() < np.abs(eqv[0] + eqv[1]).max() else -1

        def solver_spinor(Dl):
            rt2 = np.sqrt(2.0)
            P, Xf, Q, Yf = (Dl[0] + Dl[1]) / rt2, (Dl[1] - Dl[0]) / rt2, (Dl[2] + Dl[3]) / rt2, (Dl[3] - Dl[2]) / rt2
            p1, p2 = P + 1j * Q, Xf + 1j * Yf
            return np.stack([p1, p2, -1j * np.conj(p1), -1j * np.conj(p2)], axis=-1)   # (nr, nth, 4)

        Ms = frame_maps(th)                       # (nth, 4, 4)
        Psi_s = solver_spinor(D)
        Psi_c = np.einsum('jcd,ijd->ijc', Ms, Psi_s)
        # equatorial parity of each Cartesian component: odd ones vanish on th = pi/2
        scale = np.abs(Psi_c).max()
        eqv = np.abs(Psi_c[:, -1, :]).max(axis=0) / scale
        self.pc = np.where(eqv < 1e-8, -1, 1)
        self.eq_values = eqv
        # azimuthal numbers l_c = m/2 + sign * SIGZ_c / 2: the components that are nonzero on the axis have l = 0 (m = 1/2)
        cand = {}
        for sgn in (1, -1):
            lc = self.mD + sgn * 0.5 * SIGZ
            # near-axis behaviour: |Psi_c(th_1)| / |Psi_c(th_2)| ~ (th_1/th_2)^|l_c|: compare at small r band
            cand[sgn] = lc
        # spin_sign = -1 (l_c = m - SIGZ_c/2) is fixed by the representation; it was verified on m = 1/2
        # (the l = 0 components are the ones nonzero on the axis, background Dirac residual 1e-5).
        if self.spin_sign is None:
            # pick by the axis values: the components with l_c = 0 do not vanish on the axis
            ax = np.abs(Psi_c[:, 0, :]).max(axis=0) / scale
            best = None
            for sgn, lc in cand.items():
                bad = sum(ax[c] for c in range(4) if abs(lc[c]) > 0.25)
                if best is None or bad < best[0]:
                    best = (bad, sgn)
            self.spin_sign = best[1]
        self.lc = cand[self.spin_sign]
        self.axis_check = np.abs(Psi_c[:, 0, :]).max(axis=0) / scale
        self.Psi_quarter = (rp, th, Psi_c)
        cart = {n: raw[n][i0:] for n in ['f', 'l', 'g', 'W']}
        par = {'f': (1, 1), 'l': (1, 1), 'g': (1, 1), 'W': (1, 1)}
        for c in range(4):
            pa = (-1) ** int(round(self.lc[c]))
            cart['re%d' % c] = Psi_c[..., c].real
            cart['im%d' % c] = Psi_c[..., c].imag
            par['re%d' % c] = par['im%d' % c] = (pa, self.pc[c])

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
        ks = np.arange(-N2, 2 * N2 + 1)
        thx = ks * dth
        rx = np.concatenate([-rp[::-1], rp])
        self.splines = {}
        for n, F in cart.items():
            cur = par[n]
            Fth = np.stack([ext(F, k) for k in ks], axis=1)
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

    # -------------------------------------------------------------- background spinor calculus
    def setup_matter(self):
        G = self.G
        n = G.n
        rr, tt = G.r, G.th
        f, l, g, W = (self.bg[k] for k in ('f', 'l', 'g', 'W'))
        # frame vectors e_a^mu (rank-2 "tensor": both indices rotate with varphi)
        E = np.zeros((n, 4, 4))
        E[:, T, T] = 1 / np.sqrt(f)
        E[:, T, Y] = W * G.sin / np.sqrt(f)
        E[:, X, X] = np.sqrt(f / (l * g))
        E[:, Z, Z] = np.sqrt(f / (l * g))
        E[:, Y, Y] = np.sqrt(f / l)
        self.E = E
        # check: e_a^mu e_b^nu g_mu nu = eta_ab
        gm = np.zeros((n, 4, 4))
        for a_ in range(4):
            for b_ in range(4):
                gm[:, a_, b_] = self.g[a_][b_].v.real
        self.tetrad_err = np.abs(np.einsum('iam,ibn,imn->iab', E, E, gm) - ETA[None]).max()
        Ec = np.linalg.inv(E)                    # Ec[:, mu, a] = e^a_mu ... (E[a,mu] e^b_mu = delta)
        self.Ec = np.transpose(Ec, (0, 2, 1))    # Ec[:, a, mu] = e^a_mu
        # derivatives of e_b^nu: dE[c][:, b, nu]
        dE = [np.zeros((n, 4, 4), complex) for _ in range(4)]
        for b_ in range(4):
            for nu in range(4):
                if not np.any(E[:, b_, nu]):
                    continue
                pa, pe = idx_parity((b_, nu))
                dE[X][:, b_, nu] = G.deriv(E[:, b_, nu], 'x', pa, pe)
                dE[Z][:, b_, nu] = G.deriv(E[:, b_, nu], 'z', pa, pe)
        for b_ in range(4):
            for nu in range(4):
                dE[Y][:, b_, nu] = self._lie_y_field(lambda i, j: E[:, i, j], (b_, nu))
        Gam = np.zeros((4, n, 4, 4), complex)
        for l_ in range(4):
            for a_ in range(4):
                for b_ in range(4):
                    Gam[l_, :, a_, b_] = self.Gam[l_][a_][b_].v
        # omega_mu^a_b = e^a_nu (d_mu e_b^nu + Gam^nu_{mu lam} e_b^lam)
        om = np.zeros((4, n, 4, 4), complex)
        for mu_ in range(4):
            inner = dE[mu_] + np.einsum('inl,ibl->ibn', Gam[:, :, mu_, :].transpose(1, 0, 2), E)
            om[mu_] = np.einsum('ian,ibn->iab', self.Ec, inner)
        self.omega_sc = om
        GG = np.array([[GC[a] @ GC[b] for b in range(4)] for a in range(4)])
        self.Gsp = np.zeros((4, n, 4, 4), complex)     # Gamma_mu = (1/4) omega_mu ab gamma^a gamma^b
        for mu_ in range(4):
            oab = ETA[None, :, :].diagonal(axis1=1, axis2=2)[:, :, None] * om[mu_]
            self.Gsp[mu_] = 0.25 * np.einsum('iab,abcd->icd', oab, GG)
        # coordinate gammas gamma^mu = e_a^mu gamma^a, gamma_mu = g_mu nu gamma^nu
        self.gup = np.einsum('iam,acd->imcd', E.astype(complex), np.array(GC))
        self.glo = np.einsum('imn,incd->imcd', gm.astype(complex), self.gup)
        # background spinor and derivatives
        Psi = np.stack([self.bgval('re%d' % c, rr, tt) + 1j * self.bgval('im%d' % c, rr, tt) for c in range(4)], axis=-1)
        self.Psi = Psi
        self.cpa = np.array([(-1) ** int(round(self.lc[c])) for c in range(4)])
        dPsi = np.zeros((4, n, 4), complex)
        dPsi[T] = 1j * self.omega * Psi
        for c in range(4):
            dPsi[X][:, c] = G.deriv(Psi[:, c], 'x', self.cpa[c], self.pc[c])
            dPsi[Z][:, c] = G.deriv(Psi[:, c], 'z', self.cpa[c], self.pc[c])
            dPsi[Y][:, c] = 1j * self.lc[c] * Psi[:, c] / G.x
        self.dPsi = dPsi
        self.DPsi = dPsi + np.einsum('micd,id->mic', self.Gsp, Psi)
        self.dirac_res = np.einsum('imcd,mid->ic', self.gup, self.DPsi) - self.mu * Psi
        # adjoint
        g0 = GC[T]
        self.Psib = -np.einsum('ic,cd->id', Psi.conj(), g0)
        self.DPsib = np.stack([-np.einsum('ic,cd->id', dPsi[m_].conj(), g0) - np.einsum('ic,icd->id', self.Psib, self.Gsp[m_])
                               for m_ in range(4)])
        # background T_ab
        Tb = np.zeros((n, 4, 4), complex)
        for a_ in range(4):
            for b_ in range(4):
                v = 0
                for (x_, y_) in ((a_, b_), (b_, a_)):
                    v = v + np.einsum('ic,icd,id->i', self.Psib, self.glo[:, x_], self.DPsi[y_]) \
                          - np.einsum('ic,icd,id->i', self.DPsib[x_], self.glo[:, y_], Psi)
                Tb[:, a_, b_] = -0.25j * v
        self.Tb = Tb
        self.Tb_imag = np.abs(Tb.imag).max() / np.abs(Tb).max()
        gi = np.zeros((n, 4, 4))
        for a_ in range(4):
            for b_ in range(4):
                gi[:, a_, b_] = self.gi[a_][b_].v.real
        self.gim, self.gmm = gi, gm
        self.trT = np.einsum('iab,iab->i', gi, Tb)
        self.bg['Psi'] = Psi

    # -------------------------------------------------------------- perturbed spinor jets
    def spinor_unknowns(self, q):
        B0 = UP0 if q == 1 else UC0
        return [self.jet_unknown(B0 + c, self.upa[B0 + c], self.upe[B0 + c], q=q) for c in range(4)]

    def spinor_grad(self, sj, q):
        """d_mu of the perturbed spinor (list over mu of lists over c of dicts)."""
        out = [None] * 4
        out[T] = [_d(self.d_jet(J, 't')) for J in sj]
        out[X] = [_d(self.d_jet(J, 'x')) for J in sj]
        out[Z] = [_d(self.d_jet(J, 'z')) for J in sj]
        ys = []
        for c, J in enumerate(sj):
            lam = q * self.lc[c] + self.kaz
            ys.append({(p + 1, B, s): 1j * lam * v for (p, B, s), v in J.C.items()} if lam != 0 else {})
        out[Y] = ys
        return out

    # -------------------------------------------------------------- the operator
    def build(self, reduced=True, damp=0.0, phase_fix=False, gsrc=0.0):
        G = self.G
        n = G.n
        gi = self.gi
        kap = self.kappa
        # Einstein part (vacuum operator, Hilbert gauge, damping / gauge source): reuse Problem.build's
        # pieces by running it with zero matter: do it inline (copy of rot_modes.Problem.build, metric only)
        E_R, V, Vtrue, dh, h = self._einstein_part(reduced, damp, gsrc)
        self.V, self.Vtrue = V, Vtrue
        self.E_R = dict(E_R)

        hd = {(a_, b_): _d(h((a_, b_))) for a_ in range(4) for b_ in range(4)}
        dhd = {}

        def dhv(c_, a_, b_):
            key = (c_, a_, b_)
            if key not in dhd:
                dhd[key] = _d(dh(key))
            return dhd[key]

        def dirac_rows(q):
            cj = (lambda A: A) if q == 1 else np.conj
            sj = self.spinor_unknowns(q)
            dsj = self.spinor_grad(sj, q)
            gup = cj(self.gup)
            Gsp = cj(self.Gsp)
            Psi = cj(self.Psi)
            DPsi = cj(self.DPsi)
            rows = [dmul(_d(J), -self.mu) for J in sj]
            for mu_ in range(4):
                Dmu = [dadd(dsj[mu_][c], *[dmul(_d(sj[d]), Gsp[mu_][:, c, d]) for d in range(4)]) for c in range(4)]
                t = sp_matvec(gup[:, mu_], Dmu)
                rows = [dadd(rows[c], t[c]) for c in range(4)]
            # -(1/2) h_lam nu gamma^nu D^lam Psi
            DupPsi = np.einsum('ilm,mic->lic', self.gim, DPsi)
            for (l_, nu) in [(a_, b_) for a_ in range(4) for b_ in range(4)]:
                vec = -0.5 * np.einsum('icd,id->ic', gup[:, nu], DupPsi[l_])
                for c in range(4):
                    rows[c] = dadd(rows[c], dmul(hd[(l_, nu)], vec[:, c]))
            # (1/8) nabla_lam h_nu mu (g^mu g^nu g^lam - g^mu g^lam g^nu) Psi
            for mu_ in range(4):
                for nu in range(4):
                    for l_ in range(4):
                        if nu == l_:
                            continue
                        Mt = np.einsum('iab,ibc,icd->iad', gup[:, mu_], gup[:, nu], gup[:, l_]) - \
                             np.einsum('iab,ibc,icd->iad', gup[:, mu_], gup[:, l_], gup[:, nu])
                        vec = 0.125 * np.einsum('icd,id->ic', Mt, Psi)
                        if not np.any(vec):
                            continue
                        dd = dhv(l_, nu, mu_)
                        for c in range(4):
                            rows[c] = dadd(rows[c], dmul(dd, vec[:, c]))
            return rows, sj, dsj

        R1, sj1, dsj1 = dirac_rows(1)
        R2, sj2, dsj2 = dirac_rows(-1)

        # ---------------- dS_ab
        g0 = GC[T]
        # dPsibar_c = - sum_d dPsi^*_d g0[d, c]
        dPsib = [dadd(*[dmul(_d(sj2[d]), -g0[d, c]) for d in range(4) if g0[d, c] != 0]) for c in range(4)]
        ddPsib = [[dadd(*[dmul(dsj2[m_][d], -g0[d, c]) for d in range(4) if g0[d, c] != 0]) for c in range(4)]
                  for m_ in range(4)]
        # perturbed covariant derivatives: dD_mu Psi = d dPsi + Gamma dPsi + dGamma Psi ;
        # dGamma_mu = (1/8) sum nabla_b h_a mu (g^a g^b - g^b g^a)
        def dGam_apply(mu_, spinor_bg, left=False):
            """dGamma_mu applied to a background spinor (column) or from the right of a row spinor (left=True)."""
            out = [{} for _ in range(4)]
            for a_ in range(4):
                for b_ in range(4):
                    if a_ == b_:
                        continue
                    Mab = 0.125 * (np.einsum('icd,ide->ice', self.gup[:, a_], self.gup[:, b_]) -
                                   np.einsum('icd,ide->ice', self.gup[:, b_], self.gup[:, a_]))
                    vec = np.einsum('ic,icd->id', spinor_bg, Mab) if left else np.einsum('icd,id->ic', Mab, spinor_bg)
                    if not np.any(vec):
                        continue
                    dd = dhv(b_, a_, mu_)
                    for c in range(4):
                        out[c] = dadd(out[c], dmul(dd, vec[:, c]))
            return out

        dDPsi = []
        dDPsib = []
        for m_ in range(4):
            col = [dadd(dsj1[m_][c], *[dmul(_d(sj1[d]), self.Gsp[m_][:, c, d]) for d in range(4)]) for c in range(4)]
            dg = dGam_apply(m_, self.Psi)
            dDPsi.append([dadd(col[c], dg[c]) for c in range(4)])
            row = [dadd(ddPsib[m_][c], *[dmul(dPsib[d], -self.Gsp[m_][:, d, c]) for d in range(4)]) for c in range(4)]
            dgl = dGam_apply(m_, self.Psib, left=True)
            dDPsib.append([dadd(row[c], dmul(dgl[c], -1.0)) for c in range(4)])

        def bil_row_bg(rowj, Mat, colbg):      # (row jet) Mat (bg column)
            vec = np.einsum('icd,id->ic', Mat, colbg)
            return dadd(*[dmul(rowj[c], vec[:, c]) for c in range(4)])

        def bil_bg_col(rowbg, Mat, colj):      # (bg row) Mat (column jet)
            vec = np.einsum('ic,icd->id', rowbg, Mat)
            return dadd(*[dmul(colj[d], vec[:, d]) for d in range(4)])

        dT = {}
        for a_ in range(4):
            for b_ in range(a_, 4):
                acc = {}
                for (x_, y_) in ((a_, b_), (b_, a_)):
                    gx, gy = self.glo[:, x_], self.glo[:, y_]
                    acc = dadd(acc,
                               bil_row_bg(dPsib, gx, self.DPsi[y_]),
                               bil_bg_col(self.Psib, gx, dDPsi[y_]),
                               dmul(bil_row_bg(dDPsib[x_], gy, self.Psi), -1.0),
                               dmul(bil_bg_col(self.DPsib[x_], gy, sj1d := [_d(J) for J in sj1]), -1.0))
                    # metric variation of gamma_x, gamma_y: d gamma_mu = (1/2) h_mu al gamma^al
                    for al in range(4):
                        v1 = 0.5 * np.einsum('ic,icd,id->i', self.Psib, self.gup[:, al], self.DPsi[y_])
                        v2 = -0.5 * np.einsum('ic,icd,id->i', self.DPsib[x_], self.gup[:, al], self.Psi)
                        acc = dadd(acc, dmul(hd[(x_, al)], v1), dmul(hd[(y_, al)], v2))
                dT[(a_, b_)] = dmul(acc, -0.25j)
                dT[(b_, a_)] = dT[(a_, b_)]
        # dtrT = -h^{cd} T_cd + g^{cd} dT_cd ;  h^{cd} T_cd = h_ab g^ac g^bd T_cd
        TT = np.einsum('iac,ibd,icd->iab', self.gim, self.gim, self.Tb)
        dtr = {}
        for a_ in range(4):
            for b_ in range(4):
                dtr = dadd(dtr, dmul(hd[(a_, b_)], -TT[:, a_, b_]), dmul(dT[(a_, b_)], self.gim[:, a_, b_]))
        E = {}
        for (a_, b_) in HCOMP:
            dS = dadd(dT[(a_, b_)], dmul(hd[(a_, b_)], -0.5 * self.trT), dmul(dtr, -0.5 * self.gmm[:, a_, b_]))
            J = E_R[(a_, b_)]
            E[(a_, b_)] = Jet(n, J.pax, J.peq, J.q, dadd(J.C, dmul(dS, -kap)))
        self.E = E
        self.dT = dT
        self.Drows = [Jet(n, self.upa[UP0 + c], self.upe[UP0 + c], 1, R1[c]) for c in range(4)]
        self.Drowsc = [Jet(n, self.upa[UC0 + c], self.upe[UC0 + c], -1, R2[c]) for c in range(4)]
        if phase_fix:
            self.fix_phase_mode()
        return E, self.Drows

    def _einstein_part(self, reduced, damp, gsrc):
        """The metric operator of rot_modes.Problem.build (dR - (nabla V)_sym + damping), no matter."""
        G = self.G
        gi = self.gi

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
        return E, V, Vtrue, dh, h

    def row_jets(self):
        return [self.E[c] for c in HCOMP] + list(self.Drows) + list(self.Drowsc)

    def phase_vector(self):
        n = self.G.n
        U0 = np.zeros(self.nu * n, complex)
        for c in range(4):
            U0[(UP0 + c) * n:(UP0 + c + 1) * n] = 1j * self.Psi[:, c]
            U0[(UC0 + c) * n:(UC0 + c + 1) * n] = -1j * np.conj(self.Psi[:, c])
        return U0

    def fix_phase_mode(self, floor=1e-6):
        """Make dPsi = i Psi, dPsi^* = -i Psi^* (h = 0) an exact zero mode (k = 0 only): subtract the background
        Dirac residual, row by row, as a diagonal correction where |Psi_c| > floor max|Psi|."""
        n = self.G.n
        U0 = self.phase_vector()
        amax = np.abs(self.Psi).max()
        self.phase_residual = {}
        for name, B0, sgn, bg in (('Drows', UP0, 1j, self.Psi), ('Drowsc', UC0, -1j, np.conj(self.Psi))):
            rows = getattr(self, name)
            new = []
            for c in range(4):
                res = jet_apply(self, rows[c], U0, 0.0)
                self.phase_residual['%s%d' % (name, c)] = np.abs(res).max()
                big = np.abs(bg[:, c]) > floor * amax
                corr = np.zeros(n, complex)
                corr[big] = res[big] / (sgn * bg[big, c])
                B = B0 + c
                Jc = self.jet_unknown(B, self.upa[B], self.upe[B], q=(1 if B0 == UP0 else -1)).mulf(Field(-corr, 1, 1))
                new.append(Jet(n, rows[c].pax, rows[c].peq, rows[c].q, dadd(rows[c].C, Jc.C)))
            setattr(self, name, new)


def spinor_lie(P, zeta_fn):
    """Placeholder for the pure-gauge test (see tools/dirac_gauge_test.py)."""
    raise NotImplementedError
