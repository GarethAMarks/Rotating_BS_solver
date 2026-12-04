"""Kerr black holes with synchronised scalar hair in the solver's quasi-isotropic coordinates.

Metric (as tools/derive_rotating.py; Lewis-Papapetrou, quasi-isotropic):
    ds^2 = -f dt^2 + (l/f) [ g (dr^2 + r^2 dtheta^2) + r^2 sin^2(theta) (dvarphi - W/r dt)^2 ],
with an event horizon at the isotropic radius r = rH. Regular unknowns ("hatted" functions):
    f = P(r) F,  l = Q(r) L,  g,  W,  phi,
    P = ((r - rH)/(r + rH))^2,  Q = (1 - rH^2/r^2)^2.
Schwarzschild is F = L = g = 1, W = 0 (r_Schw = r (1 + rH/r)^2, M = 2 rH); Kerr has L = 1 exactly.
P and Q are invariant (Q up to (r/rH)^4, which l carries too) under the inversion r -> rH^2/r, the
isometry that exchanges the two sides of the Einstein-Rosen bridge, so F, L, g, phi and W/r are even in
rho = r - rH^2/r, which is the radial coordinate of the grid in black-hole mode (bh_rh > 0).

Checks (exact rational arithmetic unless stated):
  1. Horizon expansion (Frobenius): with F, L, g, phi, W/r power series in x = r - rH, the hatted
     equations are regular at the horizon iff
        omega + m Omega_H = 0      (synchronisation; Omega_H = W/r at rH, constant),
        d_r F = d_r L = d_r g = d_r phi = 0 and d_r(W/r) = 0 at rH.
     These are the horizon boundary rows (W = Omega_H rH Dirichlet, the rest Neumann).
  2. Kerr (Pythagorean M = 5, |a| = 4, 2 rH = 3) solves the hatted vacuum equations identically.
  3. Komar integrals over r = const spheres reproduce M and J of Kerr at every r; their horizon
     limits give J_H in hatted variables, and T_H, A_H follow from the near-horizon metric. Kerr:
     T_H = (r+ - r-)/(4 pi (r+^2 + a^2)), A_H = 4 pi (r+^2 + a^2), Omega_H = a/(r+^2 + a^2),
     Smarr M = 2 T_H S + 2 Omega_H J (S = A_H/4).
  4. rH -> 0 gives back the boson-star equations (P = Q = 1).
Step 5: C++ for the hatted residuals and their |term| scales -> bh_equations.inc.

Usage: python3 tools/derive_hairy_bh.py [--codegen bh_equations.inc]
"""
import os
import sys
import sympy as sp
import functools
print = functools.partial(print, flush=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import derive_rotating as dr  # noqa: E402

r, th = dr.r, dr.th
kap, w, m = dr.kap, dr.w, dr.m
S = dr.sym
rH = sp.Symbol('rH', positive=True)
P = ((r - rH) / (r + rH))**2
Q = (1 - rH**2 / r**2)**2

H = {}
for n in ['F', 'L']:
    H[n] = sp.Symbol(n + 's', real=True)
    for d in ['_r', '_rr', '_t', '_tt', '_rt']:
        H[n + d] = sp.Symbol(n + d, real=True)


PS = sp.symbols('P0 P1 P2 Q0 Q1 Q2', real=True)   # P, P', P'', Q, Q', Q'' (opaque while expanding)
PS_VAL = dict(zip(PS, [P, sp.diff(P, r), sp.diff(P, r, 2), Q, sp.diff(Q, r), sp.diff(Q, r, 2)]))


def hat_subs(opaque=False):
    """f, l and their derivatives in terms of the hatted F, L."""
    sub = {}
    for old, new, k in [('f', 'F', 0), ('l', 'L', 3)]:
        Pf, P1, P2 = PS[k:k + 3] if opaque else (PS_VAL[PS[k]], PS_VAL[PS[k + 1]], PS_VAL[PS[k + 2]])
        sub[S[old]] = Pf * H[new]
        sub[S[old + '_r']] = P1 * H[new] + Pf * H[new + '_r']
        sub[S[old + '_rr']] = P2 * H[new] + 2 * P1 * H[new + '_r'] + Pf * H[new + '_rr']
        sub[S[old + '_t']] = Pf * H[new + '_t']
        sub[S[old + '_tt']] = Pf * H[new + '_tt']
        sub[S[old + '_rt']] = P1 * H[new + '_t'] + Pf * H[new + '_rt']
    return sub


def tidy(e):
    """Expand with P, Q (and derivatives) opaque, group the terms by their field monomial, then
    insert P, Q and cancel each r-dependent coefficient into factored form (well conditioned at rH)."""
    groups = {}
    Dm, Dp = sp.symbols('Dm Dp', positive=True)  # r - rH, r + rH kept atomic while expanding
    rsyms = {r, rH, Dm, Dp} | set(PS)
    e = e.subs({r - rH: Dm, r + rH: Dp})
    for t in sp.Add.make_args(sp.expand(e, power_base=False, power_exp=False, log=False)):
        rpart, fpart = sp.S.One, sp.S.One
        for fac in sp.Mul.make_args(t):
            if fac.free_symbols <= rsyms:
                rpart *= fac
            else:
                fpart *= fac
        groups[fpart] = groups.get(fpart, 0) + rpart
    return sp.Add(*[sp.factor(sp.cancel(c.subs(PS_VAL).subs({Dm: r - rH, Dp: r + rH}))) * k
                    for k, c in groups.items()])


def hatted_equations():
    K = dr.kleihaus()
    sub = hat_subs(opaque=True)
    out = {}
    for X, div in [('f', PS[0]), ('l', PS[3]), ('g', 1), ('W', 1), ('p', 1)]:
        print(f"[hat] {X} equation ...", flush=True)
        out[X] = tidy(K[X].subs(sub, simultaneous=True) / div)
    return out


# ---------------------------------------------------------------- 1. horizon expansion
def frobenius(E):
    x = sp.Symbol('x', positive=True)
    Om = sp.Symbol('Omega_H', real=True)
    N = 4
    c = {}
    ser = {}
    for n in ['F', 'L', 'g', 'p', 'w']:     # w = W/r
        for k in range(N):
            for d in ['', 't', 'tt']:
                c[(n, k, d)] = sp.Symbol(f'{n}{k}{d}', real=True)
        ser[n] = {d: sum(c[(n, k, d)] * x**k for k in range(N)) for d in ['', 't', 'tt']}
    # Omega_H: w0 is the horizon angular velocity; rigidity (w0 constant on the horizon) is tested
    # separately, so keep w0t, w0tt symbolic.
    rr = rH + x
    sub = {r: rr}
    for n, key in [('F', 'F'), ('L', 'L')]:
        s = ser[n]
        sub[H[key]] = s['']
        sub[H[key + '_r']] = sp.diff(s[''], x)
        sub[H[key + '_rr']] = sp.diff(s[''], x, 2)
        sub[H[key + '_t']] = s['t']
        sub[H[key + '_tt']] = s['tt']
    for n, key in [('g', 'g'), ('p', 'p')]:
        s = ser[n]
        sub[S[key]] = s['']
        sub[S[key + '_r']] = sp.diff(s[''], x)
        sub[S[key + '_rr']] = sp.diff(s[''], x, 2)
        sub[S[key + '_t']] = s['t']
        sub[S[key + '_tt']] = s['tt']
    sw = ser['w']
    Wx = rr * sw['']
    sub[S['W']] = Wx
    sub[S['W_r']] = sp.diff(Wx, x)
    sub[S['W_rr']] = sp.diff(Wx, x, 2)
    sub[S['W_t']] = rr * sw['t']
    sub[S['W_tt']] = rr * sw['tt']
    U0, U1, dU0, dU1 = sp.symbols('U0 U1 dU0 dU1', real=True)
    sub[dr.Us] = U0 + U1 * x
    sub[dr.dUs] = dU0 + dU1 * x
    # random rational values for the bystanders keep the expansion fast; the conditions are linear
    # in the first-order coefficients, so the structure does not depend on them
    import random
    rnd = random.Random(7)
    q = lambda: sp.Rational(rnd.randint(2, 40), rnd.randint(2, 30))
    vals = {rH: sp.Rational(3, 2), kap: q(), m: 2, w: sp.Rational(4, 5), U0: q(), U1: q(), dU0: q(), dU1: q()}
    for key, sy in c.items():
        if key[1] == 0 or key[1] >= 2:
            vals[sy] = q() if key[0] != 'w' or key[1] > 0 else vals.get(sy, None)
    vals = {k: v for k, v in vals.items() if v is not None}
    # keep the first-order coefficients, the horizon angular velocity w0 and its theta derivatives free
    for n in ['F', 'L', 'g', 'p', 'w']:
        for d in ['', 't', 'tt']:
            vals.pop(c[(n, 1, d)], None)
    for d in ['', 't', 'tt']:
        vals.pop(c[('w', 0, d)], None)
    th_vals = {sp.sin(th): sp.Rational(3, 5), sp.cos(th): sp.Rational(4, 5)}
    ok = True
    sing = {}
    for X, e in E.items():
        # Laurent coefficients of x^-2 and x^-1, term by term (each term is a small rational function)
        cm2 = cm1 = 0
        for tm in sp.Add.make_args(e):
            tt = tm.subs(th_vals).subs(sub, simultaneous=True).subs(vals)
            lau = sp.series(tt, x, 0, 0).removeO()
            cm2 += lau.coeff(x, -2)
            cm1 += lau.coeff(x, -1)
            if lau.coeff(x, -3) != 0 or lau.coeff(x, -4) != 0:
                cm2 += sp.Symbol('HIGHER_POLE')
        cm2 = sp.factor(sp.expand(cm2))
        cm1 = sp.factor(sp.expand(cm1))
        sing[X] = (cm2, cm1)
        print(f"[horizon] {X}-equation: x^-2 coefficient: {cm2}")
        print(f"[horizon] {X}-equation: x^-1 coefficient: {cm1}")
    w0, w0t, w0tt = c[('w', 0, '')], c[('w', 0, 't')], c[('w', 0, 'tt')]
    # Impose the claimed horizon conditions and check every singular coefficient vanishes
    cond = {w0: -vals[w] / vals[m], w0t: 0, w0tt: 0}
    for n in ['F', 'L', 'g', 'p', 'w']:
        for d in ['', 't', 'tt']:
            cond[c[(n, 1, d)]] = 0
    for X, (cm2, cm1) in sing.items():
        z2 = sp.simplify(cm2.subs(cond)) == 0
        z1 = sp.simplify(cm1.subs(cond)) == 0
        ok &= z2 and z1
        print(f"[horizon] {X}: singular part vanishes under sync + Neumann rows: {z2 and z1}")
    # Necessity: the x^-1 coefficient of each equation is c_X * (first-order coefficient of X) + ...
    # (with rigid, synchronised w0). Report the linear system the x^-1 coefficients impose.
    rig = {w0: -vals[w] / vals[m], w0t: 0, w0tt: 0}
    unknowns = [c[(n, 1, '')] for n in ['F', 'L', 'g', 'p', 'w']]
    eqs = [sp.expand(sing[X][1].subs(rig)) for X in ['f', 'l', 'g', 'p', 'W']]
    # theta-derivative coefficients of order 1 are derivatives of the order-1 coefficients: set
    # them consistently to zero only when the coefficient vanishes for all theta; here keep them 0
    eqs0 = [e.subs({c[(n, 1, d)]: 0 for n in ['F', 'L', 'g', 'p', 'w'] for d in ['t', 'tt']}) for e in eqs]
    sol = sp.solve(eqs0, unknowns, dict=True)
    print(f"[horizon] x^-1 rows (rigid synchronised horizon) solved for the first-order coefficients: {sol}")
    ok &= sol == [{u: 0 for u in unknowns}]
    # Synchronisation necessity: x^-2 coefficient of the phi equation without the sync condition
    cm2p = sp.factor(sing['p'][0].subs({w0t: 0, w0tt: 0}))
    print(f"[horizon] phi-equation x^-2 coefficient for a rigid horizon: {cm2p}  (zero iff omega + m w0 = 0 or phi = 0)")
    return ok


# ---------------------------------------------------------------- 2. Kerr
def kerr_functions(M, a, rh):
    """Kerr in the quasi-isotropic coordinates: r_BL = r + M + rh^2/r, rh = sqrt(M^2 - a^2)/2.
    Returns F, L, g, W (W/r = +Omega_ZAMO; a < 0 rotates toward -varphi, as the solver's stars)."""
    rbl = r + M + rh**2 / r
    D = rbl**2 - 2 * M * rbl + a**2
    Sg = rbl**2 + a**2 * sp.cos(th)**2
    A = (rbl**2 + a**2)**2 - a**2 * D * sp.sin(th)**2
    f = D * Sg / A
    l = D / r**2
    g = Sg**2 / A
    W = 2 * M * a * rbl * r / A
    return {'F': f / P.subs(rH, rh), 'L': l / Q.subs(rH, rh), 'g': g, 'W': W, 'f': f, 'l': l}


def kerr_check(E):
    M, a, rh = sp.Integer(5), sp.Integer(-4), sp.Rational(3, 2)
    kf = kerr_functions(M, a, rh)
    print(f"[kerr] L = {sp.simplify(kf['L'])} (expected 1)")
    ok = sp.simplify(kf['L'] - 1) == 0
    sub = {rH: rh, w: sp.Rational(1, 3), kap: sp.Rational(7, 3), m: 1, dr.Us: 0, dr.dUs: 0}
    for k in ['p', 'p_r', 'p_rr', 'p_t', 'p_tt']:
        sub[S[k]] = 0
    exprs = {}
    for n, key, src in [('F', 'F', 'F'), ('L', 'L', 'L')]:
        e = kf[src]
        exprs[H[key]] = e
        exprs[H[key + '_r']] = sp.diff(e, r)
        exprs[H[key + '_rr']] = sp.diff(e, r, 2)
        exprs[H[key + '_t']] = sp.diff(e, th)
        exprs[H[key + '_tt']] = sp.diff(e, th, 2)
    for key in ['g', 'W']:
        e = kf[key]
        exprs[S[key]] = e
        exprs[S[key + '_r']] = sp.diff(e, r)
        exprs[S[key + '_rr']] = sp.diff(e, r, 2)
        exprs[S[key + '_t']] = sp.diff(e, th)
        exprs[S[key + '_tt']] = sp.diff(e, th, 2)
    for rv in [sp.Rational(7, 4), sp.Rational(5, 2), sp.Integer(9)]:
        pt = {r: rv}
        num = {k: v.subs(rH, rh).subs(pt).subs({sp.sin(th): sp.Rational(3, 5), sp.cos(th): sp.Rational(4, 5)})
               for k, v in exprs.items()}
        # derivatives were taken before fixing theta: evaluate sin/cos after differentiating
        for X, e in E.items():
            val = sp.nsimplify(sp.simplify(e.subs(sub).subs(num).subs(pt).subs(
                {sp.sin(th): sp.Rational(3, 5), sp.cos(th): sp.Rational(4, 5)})))
            good = val == 0
            ok &= good
            print(f"[kerr] r = {rv}: hatted {X}-equation residual = {val}  {'OK' if good else 'FAIL'}")
    return ok


# ---------------------------------------------------------------- 3. Komar integrals, horizon quantities
def komar():
    """Komar integrands on r = const for the LP metric (general f, l, g, W of r, theta), checked on Kerr.
    M(r) = int dtheta [ kM ],  J(r) = int dtheta [ kJ ]  (2 pi from varphi included)."""
    t, vp = sp.symbols('t varphi', real=True)
    X = [t, r, th, vp]
    fF, lF, gF, WF = [sp.Function(n)(r, th) for n in ['f', 'l', 'g', 'W']]
    s = sp.sin(th)
    gm = sp.zeros(4, 4)
    gm[0, 0] = -fF + lF * s**2 * WF**2 / fF
    gm[0, 3] = gm[3, 0] = -(lF / fF) * r * s**2 * WF
    gm[3, 3] = (lF / fF) * r**2 * s**2
    gm[1, 1] = (lF / fF) * gF
    gm[2, 2] = (lF / fF) * gF * r**2
    gi = sp.simplify(gm.inv())
    sqrtg = lF**sp.Rational(3, 2) * gF * r**2 * s / fF

    def dkill(b):  # nabla^mu xi^nu for the coordinate Killing vector d_b: F^{mu nu}
        # nabla_mu xi_nu = (1/2)(d_mu g_{nu b} - d_nu g_{mu b}) for a Killing coordinate vector
        Fl = sp.Matrix(4, 4, lambda i, j: (sp.diff(gm[j, b], X[i]) - sp.diff(gm[i, b], X[j])) / 2)
        return gi * Fl * gi.T
    Ft, Fp = dkill(0), dkill(3)
    # conventions fixed on Schwarzschild/Kerr below
    kM = 2 * sp.pi * sqrtg * Ft[1, 0] / (4 * sp.pi)
    kJ = 2 * sp.pi * sqrtg * Fp[1, 0] / (8 * sp.pi)
    Mx, ax, rh = sp.Integer(5), sp.Integer(-4), sp.Rational(3, 2)
    kf = kerr_functions(Mx, ax, rh)
    rep = {fF: kf['f'], lF: kf['l'], gF: kf['g'], WF: kf['W']}
    ok = True
    import mpmath
    for rv in [sp.Rational(9, 4), sp.Integer(6)]:
        vals = []
        for kk in (kM, kJ):
            e = kk.subs(rep).doit()
            e = e.subs(r, rv)
            fn = sp.lambdify(th, e, 'mpmath')
            vals.append(mpmath.quad(fn, [0, mpmath.pi]))
        print(f"[komar] Kerr M=5 a=-4 at r = {rv}: M(r) = {float(vals[0]):.12f}, J(r) = {float(vals[1]):.12f} "
              f"(expected 5, {-float(Mx * ax)} with J > 0 for W < 0)")
        ok &= abs(vals[0] - 5) < 1e-10 and abs(vals[1] - 20) < 1e-10
    return ok, (kM, kJ, fF, lF, gF, WF)


def horizon_quantities(kom):
    """Horizon limits in hatted variables: T_H, the area density, J_H (Komar)."""
    kM, kJ, fF, lF, gF, WF = kom
    x = sp.Symbol('x', positive=True)
    F0, F2, L0, L2, g0, g2, w0, w2 = sp.symbols('F0 F2 L0 L2 g0 g2 w0 w2', real=True)
    F0t, L0t, g0t = sp.symbols('F0t L0t g0t', real=True)
    # even in rho -> to the order needed: F = F0 + F2 x^2 (x = r - rH; odd terms enter at x^3)
    Fh, Lh, gh, wh = F0 + F2 * x**2, L0 + L2 * x**2, g0 + g2 * x**2, w0 + w2 * x**2
    rr = rH + x
    fr = (P * Fh.subs(x, r - rH)).subs(r, rr)
    lr = (Q * Lh.subs(x, r - rH)).subs(r, rr)
    # Komar J integrand: substitute general functions via their r-expansions (theta-dependence
    # through F0(theta) etc.: use functions of theta)
    Ft_, Lt_, gt_, wt_ = [sp.Function(n)(th) for n in ['F0', 'L0', 'g0', 'w2']]
    fexpr = P * Ft_
    lexpr = Q * Lt_
    gexpr = gt_
    Wexpr = r * (w0 + wt_ * ((r - rH**2 / r))**2)   # w2 multiplies rho^2
    e = kJ.subs({fF: fexpr, lF: lexpr, gF: gexpr, WF: Wexpr}).doit()
    e = sp.simplify(e)
    lim = sp.simplify(sp.limit(e, r, rH))
    print(f"[horizon] Komar J integrand at rH (W/r = Omega_H + w2(theta) rho^2): {lim}")
    # surface gravity: kappa^2 = -(1/2) nabla_a chi_b nabla^a chi^b on the horizon; for the
    # LP form: kappa = lim sqrt(g^rr) d_r sqrt(f)
    fe, le, ge = P * Ft_, Q * Lt_, gt_
    kap_sg = sp.simplify(sp.limit(sp.sqrt(fe / (le * ge)) * sp.diff(sp.sqrt(fe), r), r, rH))
    print(f"[horizon] surface gravity kappa_sg = {kap_sg};  T_H = kappa_sg / (2 pi)")
    area = sp.simplify(sp.limit(sp.sqrt((le * ge * r**2 / fe) * (le * r**2 * sp.sin(th)**2 / fe)), r, rH))
    print(f"[horizon] area density sqrt(g_thth g_phph) at rH = {area}")
    return lim, kap_sg, area


def kerr_horizon_check(lim_J, kap_sg, area):
    Mx, ax, rh = sp.Integer(5), sp.Integer(-4), sp.Rational(3, 2)
    kf = kerr_functions(Mx, ax, rh)
    F0f = sp.simplify(sp.limit(kf['F'], r, rh))
    g0f = sp.simplify(kf['g'].subs(r, rh))
    wr = sp.simplify(kf['W'] / r)
    w0 = sp.simplify(wr.subs(r, rh))
    rho = r - rh**2 / r
    w2f = sp.simplify(sp.limit((wr - w0) / rho**2, r, rh))
    rep = {sp.Function('F0')(th): F0f, sp.Function('L0')(th): 1, sp.Function('g0')(th): g0f,
           sp.Function('w2')(th): w2f, sp.Symbol('w0', real=True): w0, rH: rh}
    import mpmath
    k = sp.simplify(kap_sg.subs(rep))
    T = k / (2 * sp.pi)
    A = 2 * sp.pi * mpmath.quad(sp.lambdify(th, area.subs(rep), 'mpmath'), [0, mpmath.pi])
    JH = mpmath.quad(sp.lambdify(th, lim_J.subs(rep).doit(), 'mpmath'), [0, mpmath.pi])
    rp = Mx + sp.sqrt(Mx**2 - ax**2)
    rm = Mx - sp.sqrt(Mx**2 - ax**2)
    T_ex = (rp - rm) / (4 * sp.pi * (rp**2 + ax**2))
    A_ex = 4 * sp.pi * (rp**2 + ax**2)
    Om_ex = ax / (rp**2 + ax**2)
    print(f"[kerr-H] T_H: {sp.nsimplify(sp.simplify(T))} vs {sp.simplify(T_ex)};  theta-independent: {sp.simplify(sp.diff(k, th)) == 0}")
    print(f"[kerr-H] A_H: {float(A):.12f} vs {float(A_ex):.12f}")
    print(f"[kerr-H] Omega_H = W/r at rH: {w0} vs {sp.simplify(Om_ex)}")
    print(f"[kerr-H] J_H (Komar at the horizon): {float(JH):.12f} vs {float(-Mx * ax)}")
    smarr = 2 * float(T) * float(A) / 4 + 2 * float(-w0) * float(JH)
    print(f"[kerr-H] Smarr 2 T S + 2 Omega J = {smarr:.12f} vs M = {float(Mx)}")
    ok = (sp.simplify(T - T_ex) == 0 and abs(A - A_ex) < 1e-10 and sp.simplify(w0 - Om_ex) == 0
          and abs(JH - 20) < 1e-10 and abs(smarr - 5) < 1e-10)
    return ok


def bs_limit(E):
    """rH -> 0: the hatted equations are the boson-star equations with F = f, L = l."""
    K = dr.kleihaus()
    back = {H['F']: S['f'], H['L']: S['l']}
    for d in ['_r', '_rr', '_t', '_tt', '_rt']:
        back[H['F' + d]] = S['f' + d]
        back[H['L' + d]] = S['l' + d]
    ok = True
    for X in E:
        d = sp.simplify(E[X].subs(rH, 0).subs(back, simultaneous=True) - K[X])
        print(f"[bs-limit] rH = 0 {X}-equation equals the boson-star row: {d == 0}")
        ok &= d == 0
    return ok


Zs, Ys = sp.symbols('Zs Ys', real=True)


def regroup(e):
    """Write W through Z = r W_r - W = r^2 d_r(W/r) and, in the matter terms, Y = m W + omega r. Both
    vanish at a synchronised horizon (Z ~ x, Y ~ x^2), and the rows carry them only as Z^2/x^2, Y^2/x^2,
    Z/x, ...: the separate W terms of those combinations are O(1/x^2) each and would cancel in
    floating point near the horizon."""
    e = tidy(e.subs(S['W_r'], (Zs + S['W']) / r))
    out = 0
    for tm in sp.Add.make_args(e):
        if tm.has(S['p']) or tm.has(kap):
            tm = tm.subs(S['W'], (Ys - w * r) / m)
        out += tm
    return tidy(out)


def codegen(E, path):
    rep = {sp.sin(th): sp.Symbol('sin_t'), sp.cos(th): sp.Symbol('cos_t')}
    E0 = E
    E = {}
    for X in ['f', 'l', 'g', 'W', 'p']:
        E[X] = regroup(E0[X])
        back = sp.simplify(sp.expand(E[X].subs({Zs: r * S['W_r'] - S['W'], Ys: m * S['W'] + w * r}) - E0[X]))
        print(f"[codegen] {X}: regrouped row equals the hatted row: {back == 0}")
        assert back == 0
        assert not E[X].has(S['W_r'])
    # C names: Fs, F_r, ... and Ls, L_r, ... for the hatted functions; the rest as rotating_equations.inc
    with open(path, 'w') as out:
        out.write("// Generated by tools/derive_hairy_bh.py -- do not edit.\n")
        out.write("// Black-hole mode: rotating_equations.inc with f = P F, l = Q L, P = ((r - rH)/(r + rH))^2,\n")
        out.write("// Q = (1 - rH^2/r^2)^2; the f and l rows divided by P and Q. r-derivatives are physical (d/dr).\n")
        out.write("// Zs = r W_r - W, Ys = m W + omega r (both vanish at the synchronised horizon).\n")
        for X in ['f', 'l', 'g', 'W', 'p']:
            out.write(f"res_{X} = {sp.ccode(E[X].subs(rep))};\n")
        out.write("if (want_scale) {\n")
        for X in ['f', 'l', 'g', 'W', 'p']:
            # sum of |terms|, one term per field monomial (its r-coefficient kept factored); derivative
            # symbols -> the |stencil| sums (X_r -> Xa_r), dU -> dUa, as in derive_rotating.scale_expr
            ren = {S[k]: sp.Symbol(k.replace('_', 'a_', 1), real=True) for k in S if '_' in k}
            ren.update({H[k]: sp.Symbol(k.replace('_', 'a_', 1), real=True) for k in H if '_' in k})
            ren[dr.dUs] = sp.Symbol('dUa', real=True)
            sc = sum(sp.Abs(tm) for tm in sp.Add.make_args(E[X].subs(rep)))
            out.write(f"scale_{X} = {sp.ccode(sc.subs(ren))};\n")
        out.write("}\n")
    print(f"[codegen] wrote {path}")


if __name__ == '__main__':
    cache = os.environ.get('BH_EQ_CACHE')  # optional pickle of the hatted equations (development)
    if cache and os.path.exists(cache):
        import pickle
        E = pickle.load(open(cache, 'rb'))
    else:
        E = hatted_equations()
        if cache:
            import pickle
            pickle.dump(E, open(cache, 'wb'))
    ok = bs_limit(E)
    ok &= frobenius(E)
    ok &= kerr_check(E)
    kom_ok, kom = komar()
    ok &= kom_ok
    lim_J, kap_sg, area = horizon_quantities(kom)
    ok &= kerr_horizon_check(lim_J, kap_sg, area)
    print("[verify] ALL OK" if ok else "[verify] MISMATCH")
    if '--codegen' in sys.argv and ok:
        codegen(E, sys.argv[sys.argv.index('--codegen') + 1])
