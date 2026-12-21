"""3x4 grid of energy-density isosurfaces (nested shells, quarter cut away), coloured by the
relative phase as in the 3D isosurface viewer: blue -> orange with Re e^{i m varphi}, times the
sign of the field for dipolar (odd-parity) stars; Dirac stars are not phase-coloured (an
m = 1/2 phase is not single-valued): the ground state is drawn in the base colour and the
dipolar Dirac star shows only the sign flip across the equator.

Reads data/isosurfaces/rho_grids.npz (made by iso_extract.py from the profiles in
data/isosurfaces/profiles/).
"""
import os
from matplotlib import rc
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb

rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
fs = 14
fsl = 14
params = {'font.size': fs,
          'legend.fontsize': fsl,
          'axes.labelsize': fsl,
          'xtick.labelsize': fs,
          'ytick.labelsize': fs,
          'font.family': 'sans-serif',
          'font.serif': ['Tahoma']
          }
plt.rcParams.update(params)

HERE = os.path.dirname(os.path.abspath(__file__))
G = np.load(os.path.join(HERE, 'data', 'isosurfaces', 'rho_grids.npz'))

LEVELS = np.array([0.03, 0.15, 0.45, 0.8])   # fractions of max rho, outermost first
CA, CB = np.array(to_rgb('#2f5fd0')), np.array(to_rgb('#d9772b'))  # viewer accent / warm
NPIX = 520                     # pixels per panel side
AZIM, ELEV = np.radians(-50.0), np.radians(24.0)
CAM = np.array([np.cos(ELEV) * np.cos(AZIM), np.cos(ELEV) * np.sin(AZIM), np.sin(ELEV)])
RIGHT = np.array([-np.sin(AZIM), np.cos(AZIM), 0.0])
UP = np.cross(CAM, RIGHT)
LIGHT = 0.75 * CAM + 0.45 * UP - 0.35 * RIGHT
LIGHT /= np.linalg.norm(LIGHT)
NSTEP = {'solitonic_m1': 2000, 'solitonic_m4': 2000}   # ray samples; the thin solitonic wall needs more
HALF = (LIGHT + CAM) / np.linalg.norm(LIGHT + CAM)


def sample(F, ext, x, y, z):
    """Bilinear rho(rho_cyl, |z|) from the meridional grid; 0 outside it."""
    n = F.shape[0] - 1
    a = np.sqrt(x * x + y * y) / ext * n
    b = np.abs(z) / ext * n
    out = (a >= n) | (b >= n)
    a = np.clip(a, 0, n - 1e-6); b = np.clip(b, 0, n - 1e-6)
    i, j = a.astype(int), b.astype(int)
    fa, fb = a - i, b - j
    v = (F[j, i] * (1 - fa) * (1 - fb) + F[j, i + 1] * fa * (1 - fb)
         + F[j + 1, i] * (1 - fa) * fb + F[j + 1, i + 1] * fa * fb)
    v[out] = 0.0
    return v


def render(key):
    """Ray-cast the nested isosurfaces (no caps on the cut, so inner shells show through)."""
    F = G[key]
    ext, om, m, mph, odd = G[key + '_meta']
    n = F.shape[0] - 1
    jz, js = np.nonzero(F > LEVELS[0])
    Rout = np.sqrt((js / n * ext) ** 2 + (jz / n * ext) ** 2).max()   # outer shell radius
    span = 1.04 * Rout
    u = np.linspace(-span, span, NPIX)
    U, V = np.meshgrid(u, u[::-1])
    D = 1.05 * Rout
    nst = NSTEP.get(key, 720)
    t = np.linspace(0, 2 * D, nst)
    img = np.ones((NPIX * NPIX, 4)); img[:, 3] = 0
    flatU, flatV = U.ravel(), V.ravel()
    chunk = 4000
    for c0 in range(0, NPIX * NPIX, chunk):
        cu, cv = flatU[c0:c0 + chunk], flatV[c0:c0 + chunk]
        O = CAM[None, :] * D + cu[:, None] * RIGHT[None, :] + cv[:, None] * UP[None, :]
        P = O[:, None, :] - t[None, :, None] * CAM[None, None, :]
        x, y, z = P[..., 0], P[..., 1], P[..., 2]
        r = sample(F, ext, x, y, z)
        lev = (r[..., None] > LEVELS[None, None, :]).sum(-1)
        kept = ~((x > 0) & (y < 0))                 # quarter varphi in (-pi/2, 0) cut away
        cross = (lev[:, 1:] != lev[:, :-1]) & kept[:, 1:] & kept[:, :-1]
        hit = cross.any(1)
        if not hit.any():
            continue
        k = np.argmax(cross, axis=1)[hit]
        rows = np.nonzero(hit)[0]
        l0, l1 = lev[rows, k], lev[rows, k + 1]
        li = np.maximum(l0, l1) - 1                   # index of the level crossed
        r0, r1 = r[rows, k], r[rows, k + 1]
        target = LEVELS[li]
        f = np.clip((target - r0) / (r1 - r0 + 1e-30), 0, 1)
        X = P[rows, k] + f[:, None] * (P[rows, k + 1] - P[rows, k])
        # normal from the gradient of rho
        h = ext / (F.shape[0] - 1)
        gx = sample(F, ext, X[:, 0] + h, X[:, 1], X[:, 2]) - sample(F, ext, X[:, 0] - h, X[:, 1], X[:, 2])
        gy = sample(F, ext, X[:, 0], X[:, 1] + h, X[:, 2]) - sample(F, ext, X[:, 0], X[:, 1] - h, X[:, 2])
        gz = sample(F, ext, X[:, 0], X[:, 1], X[:, 2] + h) - sample(F, ext, X[:, 0], X[:, 1], X[:, 2] - h)
        n = np.c_[gx, gy, gz]
        n /= np.linalg.norm(n, axis=1)[:, None] + 1e-30
        n *= np.where(n @ CAM < 0, -1.0, 1.0)[:, None]  # double-sided: face the camera
        diff = np.clip(n @ LIGHT, 0, 1)
        spec = np.clip(n @ HALF, 0, 1) ** 40
        phi = np.arctan2(X[:, 1], X[:, 0])
        if mph < 0:   # Dirac: no single-valued azimuthal phase
            ph = 0.5 + 0.5 * np.sign(X[:, 2]) if odd else np.zeros(len(X))
        else:
            ph = 0.5 + 0.5 * (np.sign(X[:, 2]) if odd else 1.0) * np.cos(mph * phi)
        base = CA[None, :] * (1 - ph[:, None]) + CB[None, :] * ph[:, None]
        shade = (0.62 + 0.38 * li / (len(LEVELS) - 1))[:, None]   # inner shells brighter
        rgb = base * shade * (0.30 + 0.75 * diff[:, None]) + 0.35 * spec[:, None]
        img[c0 + rows, :3] = np.clip(rgb, 0, 1)
        img[c0 + rows, 3] = 1
    return img.reshape(NPIX, NPIX, 4)


PANELS = [
    ('mini_m1', r'Mini, $m=1$'),
    ('quartic_m3', r'Quartic $\hat\lambda=100$, $m=3$'),
    ('solitonic_m1', r'Solitonic $\sigma_0=0.05$, $m=1$'),
    ('solitonic_m4', r'Solitonic $\sigma_0=0.05$, $m=4$'),
    ('proca_m1', r'Proca, $m=1$'),
    ('proca_m3', r'Proca, $m=3$'),
    ('dirac_m1h', r'Dirac, $m=1/2$'),
    ('dirac_m11h', r'Dirac, $m=11/2$'),
    ('dipolar_mini_m0', r'Dipolar scalar, $m=0$'),
    ('dipolar_mini_m1', r'Dipolar scalar, $m=1$'),
    ('dipolar_proca_m2', r'Dipolar Proca, $m=2$'),
    ('dipolar_dirac_m3h', r'Dipolar Dirac, $m=3/2$'),
]

fig, axes = plt.subplots(3, 4, figsize=(9.2, 7.6))
for ax, (key, label) in zip(axes.ravel(), PANELS):
    ax.set_axis_off()
    if key in G.files:
        ax.imshow(render(key), interpolation='lanczos')
        om = G[key + '_meta'][1]
        txt = ('%.2f' % om) if abs(om - round(om, 2)) < 5e-4 else ('%.3f' % om)
        label += '\n' + r'$\omega/\mu=%s$' % txt
    ax.set_title(label, fontsize=13, pad=2)
fig.subplots_adjust(left=0.0, right=1.0, bottom=0.0, top=0.95, wspace=0.0, hspace=0.18)
out = os.path.join(HERE, 'isosurfaces_3x4.pdf')
fig.savefig(out, dpi=300)
fig.savefig('/tmp/isosurfaces_3x4.png', dpi=110)
print('wrote', out)
