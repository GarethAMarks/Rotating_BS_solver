"""Classify modes stored by mode_struct.py (npz): chi, gv, radial nodes of amplitude a / phase b on the equator, angular nodes of drho."""
import sys, numpy as np
def nodes(v, thr):
    v = v[np.abs(v) > thr * np.abs(v).max()]
    return int(np.sum(np.diff(np.sign(v)) != 0))
def classify(fn, gvmax=1e-2):
    d = np.load(fn); r, th = d['r'], d['th']; ths = np.unique(th)
    s = np.abs(th - ths[-1]) < 1e-9; o = np.argsort(r[s]); rows = []
    for i in np.argsort(d['chi'].real):
        c, g = d['chi'][i], d['gv'][i]
        if g > gvmax or c.real < 0: continue
        nn = []
        for v in (d['a'][i], d['b'][i]):
            w = v[s][o]; w = (w * np.exp(-1j*np.angle(w[np.argmax(abs(w))]))).real; nn.append(nodes(w, .005))
        v = d['drho'][i]; v = (v*np.exp(-1j*np.angle(v[np.argmax(abs(v))]))).real
        rp = r[np.argmax(abs(v))]; rr = np.unique(r); r0 = rr[np.argmin(abs(rr-rp))]
        s2 = np.abs(r-r0) < 1e-12; o2 = np.argsort(th[s2])
        rows.append((c, g, nn[0], nn[1], nodes(v[s2][o2], .05), rp))
    return rows
if __name__ == '__main__':
    for fn in sys.argv[1:]:
        print(fn)
        for c, g, na, nb, ang, rp in classify(fn):
            print('   %.6f%+.6fi gv %.1e na %d nb %d ang %d rpk %.2f' % (c.real, c.imag, g, na, nb, ang, rp))


def lcontent(fn, lmax=6):
    """Fraction of the density perturbation in each even Legendre component: c_l(r) = int drho P_l(cos th) sin th dth
    over the half range (midpoint rule; equatorial symmetry), f_l = int |c_l|^2 (2l+1) r^2 dr, normalised to sum 1.
    Returns {chi: [f_0, f_2, ..., f_lmax]} for the stored modes."""
    from numpy.polynomial import legendre as L
    d = np.load(fn); r, th = d['r'], d['th']; rr = np.unique(r); ths = np.unique(th)
    dth = ths[1] - ths[0]; out = []
    for i in range(len(d['chi'])):
        v = d['drho'][i]; F = np.zeros((len(rr), len(ths)), complex)
        for a, x in enumerate(rr):
            s = np.abs(r - x) < 1e-12; o = np.argsort(th[s]); F[a] = v[s][o]
        fl = []
        for l in range(0, lmax + 1, 2):
            P = L.legval(np.cos(ths), [0] * l + [1])
            c = (F * (P * np.sin(ths) * dth)[None, :]).sum(1)
            fl.append(np.trapezoid(np.abs(c) ** 2 * (2 * l + 1) * rr ** 2, rr))
        fl = np.array(fl); out.append((d['chi'][i], d['gv'][i], fl / fl.sum()))
    return out


def lcontent_a(fn, lmax=7, field='a', extra=False):
    """Angular content of the scalar perturbation's amplitude part a (default) in the m=1 harmonics P_l^1(cos th),
    l = 1, 3, 5, ... (equatorially even). l=1 has the background's own angular shape (no extra theta node), l=3 one
    extra node. Least-squares fit per radius on the half range, f_l = int |c_l|^2 N_l r^2 dr, normalised to sum 1."""
    from scipy.special import lpmv
    from math import factorial
    d = np.load(fn); r, th = d['r'], d['th']; rr = np.unique(r); ths = np.unique(th)
    ls = list(range(1, lmax + 1, 2))
    B = np.array([lpmv(1, l, np.cos(ths)) for l in ls]).T
    N = np.array([2 * factorial(l + 1) / ((2 * l + 1) * factorial(l - 1)) for l in ls])
    out = []
    for i in range(len(d['chi'])):
        v = d[field][i]; F = np.zeros((len(rr), len(ths)), complex)
        for k, x in enumerate(rr):
            s = np.abs(r - x) < 1e-12; o = np.argsort(th[s]); F[k] = v[s][o]
        C = np.linalg.lstsq(B, F.T, rcond=None)[0]
        fl = np.array([np.trapezoid(np.abs(C[j]) ** 2 * N[j] * rr ** 2, rr) for j in range(len(ls))])
        c1 = C[0] * np.exp(-1j * np.angle(C[0][np.argmax(np.abs(C[0]))]))
        rn = nodes(c1.real, 0.005)                   # radial nodes of the l=1 component
        rp = rr[np.argmax(np.abs(c1) * rr)]          # radius of its (r-weighted) peak
        out.append((d['chi'][i], d['gv'][i], fl / fl.sum()) if not extra else (d['chi'][i], d['gv'][i], fl / fl.sum(), rn, rp))
    return out


def inner_fraction(fn, Rin=12.0, field='a'):
    """Fraction of int |a|^2 r^2 dr dth that lies inside r < Rin, per stored mode (separates modes of the star from the
    outer bound states that peak at r ~ 15-35 in an R=40 box)."""
    d = np.load(fn); r = d['r']; rr = np.unique(r); w = np.gradient(rr); out = []
    for i in range(len(d['chi'])):
        a = np.abs(d[field][i]) ** 2
        E = np.array([a[np.abs(r - x) < 1e-12].sum() for x in rr]) * rr ** 2 * w
        out.append(E[rr < Rin].sum() / E.sum())
    return np.array(out)
