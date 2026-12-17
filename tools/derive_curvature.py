"""Derive the Ricci scalar and the Kretschmann scalar of the rotating-star metric; generate C++.

Metric (Lewis-Papapetrou, quasi-isotropic; as tools/derive_rotating.py):
    ds^2 = -f dt^2 + (l/f) [ g (dr^2 + r^2 dtheta^2) + r^2 sin^2(theta) (dvarphi - W/r dt)^2 ]
with f, l, g, W functions of (r, theta).

Step 1: all-lower Riemann tensor R_abcd in terms of f, l, g, W and their first and second
        derivatives in r and theta (symbols f, f_r, f_t, f_rr, f_rt, f_tt, ...).
Step 2: Ricci scalar R = g^ac g^bd R_abcd and Kretschmann K = R_abcd R^abcd, contracted with the
        (block-diagonal) inverse metric over the independent components.
Step 3: checks: Schwarzschild in isotropic coordinates (R = 0, K = 48 M^2 / R_areal^6) and Kerr in
        the quasi-isotropic form used by the solver's black-hole mode (R = 0, K = the Boyer-Lindquist
        closed form), both at random points.
Step 4 (--codegen out.inc): C++ that sets the doubles curv_R and curv_K from
        r, sin_t, cos_t and cf, cf_r, cf_t, cf_rr, cf_rt, cf_tt (same for cl, cg, cW).
        Valid off the axis and away from r = 0 (the expressions hold 1/r and 1/sin(theta)); the
        solver fills those nodes by even extrapolation.

Usage: python3 tools/derive_curvature.py [--codegen curvature.inc]
"""
import itertools
import random
import sys

import sympy as sp

t, r, th, vp = sp.symbols('t r theta varphi', real=True)
X = [t, r, th, vp]
names = ['f', 'l', 'g', 'W']
F = {n: sp.Function(n)(r, th) for n in names}
f, l, g, W = (F[n] for n in names)
s, c = sp.sin(th), sp.cos(th)

gmat = sp.zeros(4, 4)
gmat[0, 0] = -f + l * s**2 * W**2 / f
gmat[0, 3] = gmat[3, 0] = -(l / f) * r * s**2 * W
gmat[3, 3] = (l / f) * r**2 * s**2
gmat[1, 1] = (l / f) * g
gmat[2, 2] = (l / f) * g * r**2
ginv = sp.simplify(gmat.inv())

# symbols for the fields and their derivatives
S = {}
for n in names:
    for suf in ['', '_r', '_t', '_rr', '_rt', '_tt']:
        S[n + suf] = sp.Symbol('c' + n + suf, real=True)
sin_t, cos_t = sp.symbols('sin_t cos_t', real=True)


def to_symbols(e):
    rep = {}
    for n in names:
        fn = F[n]
        rep[sp.Derivative(fn, r, r)] = S[n + '_rr']
        rep[sp.Derivative(fn, th, th)] = S[n + '_tt']
        rep[sp.Derivative(fn, r, th)] = S[n + '_rt']
        rep[sp.Derivative(fn, th, r)] = S[n + '_rt']
    e = e.subs(rep)
    rep = {}
    for n in names:
        rep[sp.Derivative(F[n], r)] = S[n + '_r']
        rep[sp.Derivative(F[n], th)] = S[n + '_t']
    e = e.subs(rep)
    e = e.subs({F[n]: S[n] for n in names})
    return e.subs({s: sin_t, c: cos_t})


def riemann_lower():
    """All-lower R_abcd for a < b, c < d, (a, b) <= (c, d) (the independent pairs)."""
    Gam = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for cc in range(b, 4):
                v = 0
                for d in range(4):
                    if ginv[a, d] == 0:
                        continue
                    v += ginv[a, d] * (sp.diff(gmat[d, b], X[cc]) + sp.diff(gmat[d, cc], X[b])
                                       - sp.diff(gmat[b, cc], X[d]))
                Gam[a][b][cc] = Gam[a][cc][b] = v / 2
    # R^a_bcd = d_c Gam^a_bd - d_d Gam^a_bc + Gam^a_ce Gam^e_bd - Gam^a_de Gam^e_bc
    def Rup(a, b, cc, d):
        v = sp.diff(Gam[a][b][d], X[cc]) - sp.diff(Gam[a][b][cc], X[d])
        for e in range(4):
            v += Gam[a][cc][e] * Gam[e][b][d] - Gam[a][d][e] * Gam[e][b][cc]
        return v
    pairs = [(a, b) for a in range(4) for b in range(a + 1, 4)]
    comps = {}
    for P, Q in itertools.combinations_with_replacement(pairs, 2):
        a, b = P
        cc, d = Q
        v = 0
        for e in range(4):
            if gmat[a, e] != 0:
                v += gmat[a, e] * Rup(e, b, cc, d)
        comps[(a, b, cc, d)] = to_symbols(v)
    return pairs, comps


def contract(pairs, comps, Rsym, Gi):
    """R and K from component symbols Rsym[(P, Q)] and inverse-metric symbols Gi[a][b]."""
    def comp(a, b, cc, d):
        sg = 1
        if a > b:
            a, b, sg = b, a, -sg
        if cc > d:
            cc, d, sg = d, cc, -sg
        if a == b or cc == d:
            return 0
        P, Q = (a, b), (cc, d)
        if pairs.index(P) > pairs.index(Q):
            P, Q = Q, P
        return sg * Rsym[(P, Q)]
    R = 0
    for a, b, cc, d in itertools.product(range(4), repeat=4):
        if Gi[a][cc] != 0 and Gi[b][d] != 0:
            R += Gi[a][cc] * Gi[b][d] * comp(a, b, cc, d)
    # raise all indices: Rup[a,b,c,d] = Gi Gi Gi Gi R
    K = 0
    nz = [[e for e in range(4) if Gi[a][e] != 0] for a in range(4)]
    for a, b, cc, d in itertools.product(range(4), repeat=4):
        low = comp(a, b, cc, d)
        if low == 0:
            continue
        up = 0
        for e in nz[a]:
            for f_ in nz[b]:
                for h in nz[cc]:
                    for k in nz[d]:
                        up += Gi[a][e] * Gi[b][f_] * Gi[cc][h] * Gi[d][k] * comp(e, f_, h, k)
        K += low * up
    return sp.expand(R), sp.expand(K)


def build():
    pairs, comps = riemann_lower()
    Rsym = {}
    for key in comps:
        P, Q = (key[0], key[1]), (key[2], key[3])
        Rsym[(P, Q)] = sp.Symbol('Rm_%d%d%d%d' % key, real=True)
    Gi = [[0] * 4 for _ in range(4)]
    for a in range(4):
        for b in range(4):
            if ginv[a, b] != 0:
                Gi[a][b] = sp.Symbol('gi_%d%d' % (min(a, b), max(a, b)), real=True)
    Rexpr, Kexpr = contract(pairs, comps, Rsym, Gi)
    gi_vals = {}
    for a in range(4):
        for b in range(a, 4):
            if ginv[a, b] != 0:
                gi_vals[sp.Symbol('gi_%d%d' % (a, b), real=True)] = to_symbols(ginv[a, b])
    comp_vals = {Rsym[((k[0], k[1]), (k[2], k[3]))]: v for k, v in comps.items()}
    return Rexpr, Kexpr, gi_vals, comp_vals


def evaluator(Rexpr, Kexpr, gi_vals, comp_vals):
    """Numerical R, K from field values and derivatives (dict of the S symbols, r, sin_t, cos_t)."""
    args = [S[k] for k in S] + [r, sin_t, cos_t]
    gfun = {k: sp.lambdify(args, v, 'math') for k, v in gi_vals.items()}
    cfun = {k: sp.lambdify(args, v, 'math') for k, v in comp_vals.items()}
    syms = list(gi_vals) + list(comp_vals)
    Rf = sp.lambdify(syms, Rexpr, 'math')
    Kf = sp.lambdify(syms, Kexpr, 'math')

    def ev(vals):
        a = [vals[S[k]] for k in S] + [vals['r'], vals['sin_t'], vals['cos_t']]
        v = [gfun[k](*a) for k in gi_vals] + [cfun[k](*a) for k in comp_vals]
        return Rf(*v), Kf(*v)
    return ev


def field_derivs(exprs, rv, tv):
    """exprs: dict name -> sympy expression in r, theta. Values of the S symbols at (rv, tv)."""
    out = {}
    pt = {r: rv, th: tv}
    for n in names:
        e = exprs[n]
        out[S[n]] = float(e.subs(pt))
        out[S[n + '_r']] = float(sp.diff(e, r).subs(pt))
        out[S[n + '_t']] = float(sp.diff(e, th).subs(pt))
        out[S[n + '_rr']] = float(sp.diff(e, r, 2).subs(pt))
        out[S[n + '_rt']] = float(sp.diff(e, r, th).subs(pt))
        out[S[n + '_tt']] = float(sp.diff(e, th, 2).subs(pt))
    out['r'] = rv
    out['sin_t'] = float(sp.sin(tv))
    out['cos_t'] = float(sp.cos(tv))
    return out


def checks(ev):
    random.seed(1)
    ok = True
    # Schwarzschild, isotropic: f = ((1 - M/2r)/(1 + M/2r))^2, l = f psi^4 (g_rr = psi^4), g = 1, W = 0
    M = sp.Rational(7, 5)
    psi = 1 + M / (2 * r)
    fS = ((1 - M / (2 * r)) / psi)**2
    ex = {'f': fS, 'l': fS * psi**4, 'g': sp.Integer(1), 'W': sp.Integer(0)}
    for _ in range(3):
        rv, tv = random.uniform(1.0, 5.0), random.uniform(0.2, 1.4)
        Rv, Kv = ev(field_derivs(ex, rv, tv))
        Ra = rv * (1 + float(M) / (2 * rv))**2
        Kex = 48 * float(M)**2 / Ra**6
        print('Schwarzschild r=%.3f th=%.3f: R = %.3e, K/K_exact - 1 = %.3e' % (rv, tv, Rv, Kv / Kex - 1))
        ok &= abs(Rv) < 1e-10 * Kex**0.5 and abs(Kv / Kex - 1) < 1e-10
    # Kerr in the solver's quasi-isotropic form (rotating_solver.cpp kerr_metric):
    # r_BL = r + M + rH^2/r, Delta = (r - rH^2/r)^2, Sigma = r_BL^2 + a^2 cos^2, A = (r_BL^2+a^2)^2 - a^2 Delta sin^2,
    # f = Delta Sigma / A, l = (1 - rH^2/r^2)^2 = Delta / r^2, g from g_rr = l g / f = Sigma / r^2
    Mv, av = sp.Rational(1), sp.Rational(-3, 5)
    rH = sp.sqrt(Mv**2 - av**2) / 2
    rbl = r + Mv + rH**2 / r
    D = (r - rH**2 / r)**2
    Sg = rbl**2 + av**2 * c**2
    A = (rbl**2 + av**2)**2 - av**2 * D * s**2
    fK = D * Sg / A
    lK = (1 - rH**2 / r**2)**2
    gK = Sg * fK / (lK * r**2)
    WK = 2 * Mv * av * rbl * r / A
    ex = {'f': fK, 'l': lK, 'g': gK, 'W': WK}
    # sanity: the line element matches Kerr (g_phiphi = A sin^2 / Sigma)
    gpp = (lK / fK) * r**2 * s**2
    pt = {r: sp.Rational(23, 10), th: sp.Rational(7, 10)}
    assert abs(float((gpp - A * s**2 / Sg).subs(pt))) < 1e-12
    for _ in range(4):
        rv, tv = random.uniform(0.6, 4.0), random.uniform(0.2, 1.5)
        Rv, Kv = ev(field_derivs(ex, rv, tv))
        rb = float(rbl.subs(r, rv))
        cs = float(sp.cos(tv))
        Sv = rb**2 + float(av)**2 * cs**2
        a2c2 = float(av)**2 * cs**2
        Kex = 48 * float(Mv)**2 * (rb**6 - 15 * rb**4 * a2c2 + 15 * rb**2 * a2c2**2 - a2c2**3) / Sv**6
        print('Kerr a/M=%.2f r=%.3f th=%.3f: R = %.3e, K/K_exact - 1 = %.3e' % (float(av), rv, tv, Rv, Kv / Kex - 1))
        ok &= abs(Rv) < 1e-9 * abs(Kex)**0.5 and abs(Kv / Kex - 1) < 1e-9
    return ok


def codegen(path, Rexpr, Kexpr, gi_vals, comp_vals):
    assigns = list(gi_vals.items()) + list(comp_vals.items())
    exprs = [v for _, v in assigns]
    repl, red = sp.cse(exprs, symbols=sp.numbered_symbols('cv'), optimizations='basic')
    repl2, red2 = sp.cse([Rexpr, Kexpr], symbols=sp.numbered_symbols('ck'), optimizations='basic')
    with open(path, 'w') as out:
        out.write('// Generated by tools/derive_curvature.py -- do not edit.\n')
        out.write('// In: r, sin_t, cos_t; cX, cX_r, cX_t, cX_rr, cX_rt, cX_tt for X = f, l, g, W.\n')
        out.write('// Out: curv_R (Ricci scalar), curv_K (Kretschmann scalar R_abcd R^abcd).\n')
        for sym, e in repl:
            out.write('const double %s = %s;\n' % (sym, sp.ccode(e)))
        for (sym, _), e in zip(assigns, red):
            out.write('const double %s = %s;\n' % (sym, sp.ccode(e)))
        for sym, e in repl2:
            out.write('const double %s = %s;\n' % (sym, sp.ccode(e)))
        out.write('curv_R = %s;\n' % sp.ccode(red2[0]))
        out.write('curv_K = %s;\n' % sp.ccode(red2[1]))
    print('wrote', path)


if __name__ == '__main__':
    Rexpr, Kexpr, gi_vals, comp_vals = build()
    print('independent Riemann components:', sum(1 for v in comp_vals.values() if v != 0), 'nonzero of', len(comp_vals))
    ok = checks(evaluator(Rexpr, Kexpr, gi_vals, comp_vals))
    print('checks', 'passed' if ok else 'FAILED')
    if not ok:
        sys.exit(1)
    if '--codegen' in sys.argv:
        codegen(sys.argv[sys.argv.index('--codegen') + 1], Rexpr, Kexpr, gi_vals, comp_vals)
