"""Energy density rho = n^a n^b T_ab on a meridional (rho_cyl, z >= 0) grid for the nine
representative stars of the isosurface figure.

Reads data/isosurfaces/profiles/<key>.bs2d.dat (solver bs2d.dat profiles) and the generated
Proca/Dirac density expressions data/isosurfaces/{proca,dirac}_densities.inc; writes
data/isosurfaces/rho_grids.npz, which isosurfaces_3x3.py reads. Formulas follow the 3D
isosurface viewer (boson_star_viewer/postprocess.py), whose volume integral of rho was
checked against M for scalar, Proca and Dirac stars.
"""
import os
import re
import numpy as np
from scipy.interpolate import RectBivariateSpline

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, 'data', 'isosurfaces')
NG = 401  # grid points per axis

POT = {'mini': lambda x: x,
       'repulsive': lambda x: x + 100.0 * x * x,           # quartic, lambda_hat = 100
       'solitonic': lambda x: x * (1.0 - 2.0 * x / 0.05**2) ** 2}

# key: (matter, potential, azimuthal phase number for the colouring, odd parity)
STARS = {
    'mini_m1':        ('scalar', 'mini', 1, False),
    'quartic_m3':     ('scalar', 'repulsive', 3, False),
    'solitonic_m1':   ('scalar', 'solitonic', 1, False),
    'solitonic_m4':   ('scalar', 'solitonic', 4, False),
    'proca_m3':       ('proca', None, 3, False),
    'dirac_m11h':     ('dirac', None, None, False),
    'proca_m1':       ('proca', None, 1, False),
    'dirac_m1h':      ('dirac', None, None, False),
    'dipolar_mini_m0': ('scalar', 'mini', 0, True),
    'dipolar_mini_m1': ('scalar', 'mini', 1, True),
    'dipolar_proca_m2': ('proca', None, 2, True),
    'dipolar_dirac_m3h': ('dirac', None, None, True),
}


def read_snap(path):
    with open(path) as fh:
        h = fh.readline(); fh.readline()
        cols = fh.readline().lstrip('#').split()
    om = float(re.search(r'omega=([0-9.eE+-]+)', h).group(1))
    m = int(re.search(r' m=(\d+)', h).group(1))
    d = np.loadtxt(path)
    nr, nt = int(d[:, 0].max()) + 1, int(d[:, 1].max()) + 1
    F = {('th' if c == 'theta' else c): d[:, 2 + k].reshape(nr, nt) for k, c in enumerate(cols[2:])}
    return om, m, F


def rho_scalar(om, m, F, U):
    r, th = F['r'][:, 0], F['th'][0, :]
    f, l, g, W, p = F['f'], F['l'], F['g'], F['W'], F['phi']
    R = np.maximum(r, 1e-12)[:, None]
    s = np.maximum(np.sin(th), 1e-12)[None, :]
    pr = np.gradient(p, r, axis=0)
    pt = np.gradient(p, th, axis=1)
    A, B = l * g / f, l / f
    wq = om + m * W / R
    q = p / (R * s)
    q[:, 0] = q[:, 1]
    q[0, :] = q[1, :]
    return wq**2 * p**2 / f + (pr**2 + (pt / R) ** 2) / A + m * m * q**2 / B + U(p**2)


def rho_other(matter, om, m, F):
    expr = [l for l in open(os.path.join(D, matter + '_densities.inc')) if l.startswith('dens_rho =')][0]
    expr = compile(expr.split('=', 1)[1].strip().rstrip(';'), matter, 'eval')
    r, th = F['r'][:, 0], F['th'][0, :]
    names = ['f', 'l', 'g', 'W'] + (['V', 'H1', 'H2', 'H3'] if matter == 'proca' else ['D1', 'D2', 'D3', 'D4'])
    R = np.maximum(r, 1e-9)[:, None] * np.ones((1, len(th)))
    ns = dict(pow=np.power, sqrt=np.sqrt, omega=om, m=m, mu=1.0, r=R,
              sin_t=np.maximum(np.sin(th), 1e-9)[None, :] * np.ones((len(r), 1)),
              cos_t=np.cos(th)[None, :] * np.ones((len(r), 1)))
    for n in names:
        ns[n + 's'] = F[n]
        ns[n + '_r'] = np.gradient(F[n], r, axis=0)
        ns[n + '_t'] = np.gradient(F[n], th, axis=1)
    with np.errstate(all='ignore'):
        rho = np.nan_to_num(np.asarray(eval(expr, ns), dtype=float) * np.ones_like(R))
    rho[0, :] = rho[1, :]
    rho[:, 0] = rho[:, 1]
    return rho


def resample(F, val, ext):
    """Bicubic spline from (r, theta in [0, pi/2]) onto rho_cyl, z in [0, ext] (smooth thin walls)."""
    r, th = F['r'][:, 0], F['th'][0, :]
    sp = RectBivariateSpline(r, th, val, kx=3, ky=3)
    u = np.linspace(0, ext, NG)
    X, Z = np.meshgrid(u, u, indexing='xy')  # rows = z, cols = rho_cyl
    rr, tt = np.hypot(X, Z), np.arctan2(X, Z)
    v = sp.ev(np.clip(rr, 0, r[-1]), tt)
    v[rr > r[-1]] = 0
    return np.maximum(v, 0)


out = {}
for key, (matter, pot, mph, odd) in STARS.items():
    path = os.path.join(D, 'profiles', key + '.bs2d.dat')
    if not os.path.exists(path):
        print('missing', key)
        continue
    om, m, F = read_snap(path)
    if matter == 'scalar':
        rho = rho_scalar(om, m, F, POT[pot])
    else:
        rho = rho_other(matter, om, 0.5 * m if matter == 'dirac' else m, F)
    rho = np.maximum(rho, 0)
    r = F['r'][:, 0]
    ri = np.where((rho > 0.004 * rho.max()).any(axis=1))[0].max()
    ext = 1.15 * r[min(ri + 1, len(r) - 1)]
    G = resample(F, rho, ext)
    out[key] = G / G.max()
    out[key + '_meta'] = np.array([ext, om, m, -1 if mph is None else mph, int(odd)], dtype=float)
    print(f'{key}: omega={om:.4f} m_az={m} ext={ext:.2f}')
np.savez_compressed(os.path.join(D, 'rho_grids.npz'), **out)
