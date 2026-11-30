"""Odd-parity ("dipolar") scalar boson stars: derive and check the parity, regularity and asymptotic
conditions the 2D solver imposes with scalar_parity = -1.

The field equations are those of tools/derive_rotating.py (metric functions f, l, g, W; scalar
Phi = phi(r, theta) exp(i (w t + m varphi)); G_mn = kappa T_mn and the Klein-Gordon equation).
Dipolar stars only change the symmetry class of phi under the equatorial reflection
theta -> pi - theta (Herdeiro et al. 2020, arXiv:2008.10608; Ildefonso et al. 2023, arXiv:2307.00044):

    phi(r, pi - theta) = -phi(r, theta),   f, l, g, W even.

Checks (all exact, sympy):
  1. The reflection with phi -> -phi maps the full Einstein-Klein-Gordon system into itself
     (E_mn -> +-E_mn, KG -> -KG) for every potential U(|phi|): the odd sector is consistent, and
     the half range theta in [0, pi/2] with phi = 0 on the equator is a closed problem. The volume
     densities of M, Q and J are even, so integrating over [0, pi/2] and doubling stays exact.
  2. Regularity at r = 0: phi = sum_k a_k(theta) r^k in the KG equation with a regular metric.
     The r^(k-2) order gives the associated Legendre equation with l = k; the lowest regular odd
     solution is l = m + 1, a_(m+1) ~ P_(m+1)^m(cos theta) ~ sin^m(theta) cos(theta). Hence
     phi(0) = 0 for every m (the even-parity m = 0 star has d_r phi(0) = 0 instead), d_theta phi = 0
     on the axis for m = 0 and phi = 0 there for m >= 1, and phi = 0 on the equator.
  3. Asymptotics: phi ~ C k_1(k r) cos(theta), k = sqrt(mu^2 - w^2) (modified spherical Bessel),
     solves the flat-space KG equation, so phi -> 0 at infinity as for the fundamental star.
  4. The analytic seed of the solver (rot_seed_amp A, rot_seed_width R):
        phi = A q^m u exp((m+1)/2 - (q^2 + u^2)/2) / m^(m/2),  q = rho/R, u = z/R,
     is odd, has the l = m + 1 behaviour at the origin and peaks at exactly A.

Proca (--proca, a few minutes): with A = e^{i(w t + m varphi)}(i V dt + H1/r dr + H2 dtheta
+ i H3 sin dvarphi) (tools/derive_matter.py), the reflection maps A_t, A_r, A_varphi into themselves
and flips A_theta. So V, H1, H3 have one parity s and H2 the other: s = +1 is the fundamental sector
(spherical stars), s = -1 the odd one (proca_parity = -1; its lowest state is the prolate,
axis-polarised star of Herdeiro et al. 2023, arXiv:2311.14800). The check: the 8 generated rows
map to +-themselves for s = -1 (and +1), the densities are even, and a wrong assignment fails.

Dirac (--dirac, seconds): m = k + 1/2. Substituting into the solver's flat-space rows (dirac_equations.inc) the pattern
with four radial functions D1..D4 = sin^k (G1 cos, G2 sin, H1 cos, H2 sin)(theta/2) separates them
exactly into radial ODEs times cos(theta/2) or sin(theta/2), for k = 0..3
(r G1' + G1 - (k+1) G2 + (mu G1 + w H1) r = 0, etc.). So near the axis D1, D3 ~ sin^k and D2, D4 ~ sin^(k+1)
(parities (-1)^k and (-1)^(k+1); all four vanish there for k >= 1), and at the origin G, H ~ r^k:
the spinor vanishes at r = 0 for m >= 3/2. Multiplying by cos(theta) gives the dipolar seed.

Usage: python3 tools/derive_dipolar.py [--proca | --dirac]   (about 1 minute without options)
"""
import os
import sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import derive_rotating as dr  # noqa: E402

r, th, w, m, kap = dr.r, dr.th, dr.w, dr.m, dr.kap
sym, names = dr.sym, dr.names
OK = []


def report(label, ok):
    OK.append(bool(ok))
    print(f"  {label}: {bool(ok)}")


# ---------------------------------------------------------------- 1. reflection symmetry
def reflection_map():
    """theta -> pi - theta: sin -> sin, cos -> -cos, d_theta -> -d_theta; phi -> -phi, metric even."""
    sub = {}
    for n in names:
        par = -1 if n == 'p' else 1
        sub[sym[n]] = par * sym[n]
        sub[sym[n + '_r']] = par * sym[n + '_r']
        sub[sym[n + '_rr']] = par * sym[n + '_rr']
        sub[sym[n + '_t']] = -par * sym[n + '_t']
        sub[sym[n + '_rt']] = -par * sym[n + '_rt']
        sub[sym[n + '_tt']] = par * sym[n + '_tt']
    sub[dr.dUs] = -dr.dUs          # U'(phi) is odd for any U(|phi|); U itself is even
    return sub


def reflect(e, sub):
    c = sp.Symbol('c_th')
    e = e.subs(sp.cos(th), c).xreplace(sub).subs(c, -sp.cos(th))
    return e


def check_reflection(E, KG):
    print("[1] equatorial reflection theta -> pi - theta with phi -> -phi")
    sub = reflection_map()
    comps = [(0, 0), (0, 3), (3, 3), (1, 1), (1, 2), (2, 2)]
    for (a, b), e in zip(comps, E):
        sgn = -1 if (a == 2) != (b == 2) else 1     # one theta index: the component flips sign
        report(f"E_{a}{b} -> {'+' if sgn > 0 else '-'}E_{a}{b}", sp.simplify(reflect(e, sub) - sgn * e) == 0)
    report("KG -> -KG", sp.simplify(reflect(KG, sub) + KG) == 0)
    for k in ('komar', 'charge', 'angmom'):
        report(f"{k} density even", sp.simplify(reflect(dr.DENS[k], sub) - dr.DENS[k]) == 0)
    # the C++ residuals are the Kleihaus combinations (verified in derive_rotating.py); check them too
    K = dr.kleihaus(corrected=True)
    for n in names:
        sgn = -1 if n == 'p' else 1
        report(f"solver {n}-equation -> {'+' if sgn > 0 else '-'}itself", sp.simplify(reflect(K[n], sub) - sgn * K[n]) == 0)


# ---------------------------------------------------------------- 2. regularity at the origin
def generic(e):
    """Generic theta (sin != 0): keep the last branch of the Piecewise that simplify() builds."""
    return e.replace(lambda x: isinstance(x, sp.Piecewise), lambda x: x.args[-1][0])


def legendre_op(a, mm):
    """Angular part of the flat Laplacian on a(theta) e^{i m varphi}."""
    return sp.diff(a, th, 2) + sp.cos(th) / sp.sin(th) * sp.diff(a, th) - mm**2 / sp.sin(th)**2 * a


def check_origin(KG):
    print("[2] regularity at r = 0 (Frobenius in r with a regular metric)")
    # Regular metric at the origin: f = f0 + O(r^2), l = l0 + O(r^2), g = 1 + O(r^2), W = O(r).
    f0, l0 = sp.symbols('f0 l0', positive=True)
    a = [sp.Function(f'a{k}')(th) for k in range(4)]
    phi = sum(a[k] * r**k for k in range(4))
    mm = sp.Symbol('mm', integer=True, nonnegative=True)
    metric = {sym['f']: f0, sym['l']: l0, sym['g']: 1, sym['W']: 0}
    zero = {}
    for n in ('f', 'l', 'g', 'W'):
        for d in ('_r', '_t', '_rr', '_tt', '_rt'):
            zero[sym[n + d]] = 0
    e = generic(KG)
    e = e.subs(m, mm).xreplace(zero).xreplace(metric).subs(dr.dUs, 2 * sp.Symbol('Upp') * sym['p'])
    e = e.subs({sym['p_rr']: sp.diff(phi, r, 2), sym['p_tt']: sp.diff(phi, th, 2), sym['p_r']: sp.diff(phi, r),
                sym['p_t']: sp.diff(phi, th), sym['p']: phi})
    e = sp.expand(e * r**2 * l0 / f0)  # the r^-2 operator, normalised
    lead = [sp.simplify(e.coeff(r, k)) for k in range(2)]
    # order r^0: Legendre with l = 0 on a0; order r^1: l(l+1) = 2 on a1 (r^-1 part of the Laplacian)
    report("O(r^0):  a0'' + cot a0' - m^2/sin^2 a0 = 0", generic(sp.simplify(lead[0] - legendre_op(a[0], mm))) == 0)
    report("O(r^1):  Legendre with l(l+1) = 2 on a1", generic(sp.simplify(lead[1] - (legendre_op(a[1], mm) + 2 * a[1]))) == 0)
    # l = 0 equation, m = 0: regular solution const (even), the other log tan(theta/2) is singular
    c1 = sp.Integer(1)
    c2 = sp.log(sp.tan(th / 2))
    report("l=0, m=0 solutions: 1 and log tan(theta/2)",
           sp.simplify(legendre_op(c1, 0)) == 0 and sp.simplify(sp.together(legendre_op(c2, 0).rewrite(sp.exp))) == 0)
    # odd parity removes the constant: a0 = 0 => phi(0) = 0. The lowest odd regular term:
    for mv in range(0, 6):
        P = sp.sin(th)**mv * sp.cos(th)
        ok = sp.simplify(legendre_op(P, mv) + (mv + 1) * (mv + 2) * P) == 0
        ok = ok and sp.simplify(P - P.subs(th, sp.pi - th) * -1) == 0
        x = sp.Symbol('x', positive=True)   # x = cos(theta) in (0, 1)
        lp = sp.simplify(sp.assoc_legendre(mv + 1, mv, x) / ((1 - x**2)**sp.Rational(mv, 2) * x))
        ok = ok and lp.free_symbols == set()
        report(f"m={mv}: sin^m cos = P_(m+1)^m (x {lp}), odd, l = m+1", ok)
    # flat harmonic check of the full term r^(m+1) sin^m cos e^{i m varphi} = rho^m z e^{i m varphi}
    for mv in range(0, 4):
        u = r**(mv + 1) * sp.sin(th)**mv * sp.cos(th)
        lap = sp.diff(r**2 * sp.diff(u, r), r) / r**2 + legendre_op(u, mv) / r**2
        report(f"m={mv}: rho^m z e^(i m varphi) harmonic", sp.simplify(lap) == 0)
    # boundary rows implied by phi ~ c r^(m+1) sin^m cos near r = 0 and by the reflection globally
    P0 = r * sp.cos(th)
    report("m=0: phi(0)=0, d_theta phi = 0 at theta = 0, phi = 0 at theta = pi/2",
           P0.subs(r, 0) == 0 and sp.diff(P0, th).subs(th, 0) == 0 and P0.subs(th, sp.pi / 2) == 0)
    report("m=0: d_r phi(0) = cos(theta) != 0 (no Neumann row at r = 0, unlike the even star)",
           sp.diff(P0, r).subs(r, 0) == sp.cos(th))


# ---------------------------------------------------------------- 3. asymptotics
def check_infinity():
    print("[3] decay at infinity (flat space)")
    k = sp.Symbol('k', positive=True)
    u = sp.exp(-k * r) * (1 + 1 / (k * r)) / r * sp.cos(th)      # k_1(k r) cos(theta), up to a constant
    lap = sp.diff(r**2 * sp.diff(u, r), r) / r**2 + legendre_op(u, 0) / r**2
    report("(Laplacian - k^2) [k_1(kr) cos theta] = 0", sp.simplify(lap - k**2 * u) == 0)
    report("k_1(kr) cos theta -> 0 and is odd", sp.limit(u.subs(th, 0), r, sp.oo) == 0
           and sp.simplify(u.subs(th, sp.pi - th) + u) == 0)


# ---------------------------------------------------------------- 4. the solver's seed
def check_seed():
    print("[4] analytic seed (rotating_solver.cpp seed_analytic, scalar_parity = -1)")
    A, R = sp.symbols('A R', positive=True)
    for mv in range(0, 5):
        q, u = r * sp.sin(th) / R, r * sp.cos(th) / R
        norm = sp.sqrt(max(mv, 1))**mv
        phi = A * q**mv * u * sp.exp(sp.Rational(mv + 1, 2) - (q**2 + u**2) / 2) / norm
        odd = sp.simplify(phi.subs(th, sp.pi - th) + phi) == 0
        # leading behaviour at r = 0: proportional to r^(m+1) sin^m cos
        lead = sp.simplify(sp.limit(phi / r**(mv + 1), r, 0) / (sp.sin(th)**mv * sp.cos(th)))
        # maximum: in (q, u) at q^2 = m, u^2 = 1
        Q, Uv = sp.symbols('Q U', nonnegative=True)
        h = Q**mv * Uv * sp.exp(sp.Rational(mv + 1, 2) - (Q**2 + Uv**2) / 2) / norm
        crit = [sp.diff(h, Uv).subs({Q: sp.sqrt(mv), Uv: 1})]
        if mv > 0:
            crit.append(sp.diff(h, Q).subs({Q: sp.sqrt(mv), Uv: 1}))
        peak = sp.simplify(A * h.subs({Q: sp.sqrt(mv), Uv: 1}))
        ok = odd and lead.free_symbols <= {A, R} and all(sp.simplify(cv) == 0 for cv in crit) and sp.simplify(peak - A) == 0
        report(f"m={mv}: odd, ~ r^(m+1) sin^m cos at r=0, peak value A", ok)


def check_proca():
    import derive_matter as dm
    print("[5] Proca: equatorial reflection with V, H1, H3 -> s (.), H2 -> -s (.)")
    Gm, Gt = dm.einstein()
    S0 = dm.Symbols(dr.names)
    coef, Gs = dm.metric_coefficients(Gt, S0)
    S, res, dens = dm.proca(coef, Gs, Gm, False)
    rows = ['f', 'l', 'g', 'W', 'V', 'H1', 'H2', 'H3']

    def rmap(par):
        sub = {}
        for n in rows:
            p_ = par.get(n, 1)
            for d, flip in (('', 1), ('_r', 1), ('_rr', 1), ('_t', -1), ('_rt', -1), ('_tt', 1)):
                sub[S.sym[n + d]] = p_ * flip * S.sym[n + d]
        return sub

    for sgn in (-1, 1):
        par = {'V': sgn, 'H1': sgn, 'H2': -sgn, 'H3': sgn}
        sub = rmap(par)
        for n in rows:
            want = par.get(n, 1)
            ok = dm.exact_zero(sp.expand(reflect(res[n], sub) - want * res[n]), S.sym)
            report(f"s={sgn:+d}: {n}-row -> {'+' if want > 0 else '-'}itself", ok)
        for k in ('komar', 'charge', 'angmom'):
            report(f"s={sgn:+d}: {k} density even", dm.exact_zero(sp.expand(reflect(dens[k], sub) - dens[k]), S.sym))
    # control: all four matter fields odd is not a symmetry
    sub = rmap({'V': -1, 'H1': -1, 'H2': -1, 'H3': -1})
    bad = dm.exact_zero(sp.expand(reflect(res['H2'], sub) + res['H2']), S.sym)
    report("control: H2 odd together with V, H1, H3 is not a symmetry", not bad)


def check_dirac():
    import re
    print("[6] Dirac, m = k + 1/2: separable flat pattern sin^k (G1 cos, G2 sin, H1 cos, H2 sin)(theta/2)")
    txt = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dirac_equations.inc')).read()
    rr, t = sp.symbols('r t', positive=True)
    mu_, om = sp.symbols('mu omega', positive=True)
    G1, G2, H1, H2 = (sp.Function(n)(rr) for n in ('G1', 'G2', 'H1', 'H2'))
    for kk in range(4):
        sk = sp.sin(t) ** kk
        c2, s2 = sp.cos(t / 2), sp.sin(t / 2)
        D = {'D1': G1 * sk * c2, 'D2': G2 * sk * s2, 'D3': H1 * sk * c2, 'D4': H2 * sk * s2}
        loc = {'r': rr, 'sin_t': sp.sin(t), 'cos_t': sp.cos(t), 'mu': mu_, 'omega': om,
               'm': sp.Rational(2 * kk + 1, 2), 'kappa': 0, 'fs': 1, 'ls': 1, 'gs': 1, 'Ws': 0,
               'pow': sp.Pow, 'sqrt': sp.sqrt, 'fabs': sp.Abs}
        for n in ['f', 'l', 'g', 'W']:
            for suf in ['_r', '_t', '_rr', '_tt', '_rt', 'a_r', 'a_t']:
                loc[n + suf] = 0
        for n, v in D.items():
            loc[n + 's'] = v
            loc[n + '_r'] = loc[n + 'a_r'] = sp.diff(v, rr)
            loc[n + '_t'] = loc[n + 'a_t'] = sp.diff(v, t)
        d = lambda F: rr * sp.diff(F, rr) + F  # noqa: E731
        q = kk + 1
        want = {'D1': c2 * (d(G1) - q * G2 + (mu_ * G1 + om * H1) * rr),
                'D2': s2 * (d(G2) - q * G1 - (mu_ * G2 + om * H2) * rr),
                'D3': c2 * (d(H1) - q * H2 - (mu_ * H1 + om * G1) * rr),
                'D4': s2 * (d(H2) - q * H1 + (mu_ * H2 + om * G2) * rr)}
        for row in ['D1', 'D2', 'D3', 'D4']:
            e = sp.nsimplify(sp.sympify(re.search(r'^res_%s = (.*);$' % row, txt, re.M).group(1), locals=loc))
            diff = sp.simplify(sp.expand_trig(sp.expand(e / sk - want[row])))
            report(f"m={2 * kk + 1}/2: {row}-row = angular factor x radial ODE", diff == 0)
    # origin: r G1' + G1 = (k+1) G2, r G2' + G2 = (k+1) G1 at leading order -> G1 = G2 ~ r^k
    # (the other solution, G1 = -G2 ~ r^(-k-2), is singular)
    p_, kq = sp.symbols('p k', nonnegative=True)
    sol = sp.solve([(p_ + 1) - (kq + 1)], p_)
    report("origin: regular exponent p = k (G1 = G2 ~ r^k)", sol == {p_: kq})


if __name__ == '__main__':
    if '--dirac' in sys.argv:
        check_dirac()
        print("[dipolar] ALL OK" if all(OK) else "[dipolar] FAILURES")
        sys.exit(0 if all(OK) else 1)
    if '--proca' in sys.argv:
        check_proca()
        print("[dipolar] ALL OK" if all(OK) else "[dipolar] FAILURES")
        sys.exit(0 if all(OK) else 1)
    print("[derive] building E_mn and KG (tools/derive_rotating.py) ...", flush=True)
    E, KG = dr.derive()
    check_reflection(E, KG)
    check_origin(KG)
    check_infinity()
    check_seed()
    print("[dipolar] ALL OK" if all(OK) else "[dipolar] FAILURES")
    sys.exit(0 if all(OK) else 1)
