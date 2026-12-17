#!/usr/bin/env python3
"""Frequencies of the oscillation modes excited in a +/- pair of 2DChombo (twist cartoon) evolutions.

The pair starts from the same stationary star with phi scaled by 1+eps and 1-eps (phi_amplitude_factor).
Half the difference of a diagnostic between the two runs is the linear response (even orders cancel, so
the truncation drift of the unperturbed star, which is the same in both runs, drops out).

    python3 pair_modes.py RUN_PLUS RUN_MINUS [t0] [nmodes]

reads rotating_bs_diagnostics.dat of both runs and fits, for each of max|phi|, min_chi, min_lapse,
d(t) = c0 + c1 t + sum_k A_k exp(-g_k t) cos(s_k t + p_k)  on t >= t0 (default 50),
seeded with the peaks of a Hann-windowed periodogram.  Prints s_k (angular frequency in units of 1/mu),
g_k (damping rate, > 0 decays, < 0 grows) and the amplitudes.
"""
import sys
import numpy as np
from scipy.optimize import least_squares

COLS = {"max|phi|": 4, "min_chi": 5, "min_lapse": 6}


def load_pair(a, b):
    p = np.loadtxt(a + "/rotating_bs_diagnostics.dat")
    n = np.loadtxt(b + "/rotating_bs_diagnostics.dat")
    N = min(len(p), len(n))
    return p[:N], n[:N]


def periodogram_peaks(t, d, npk=3, smin=0.004):
    dt = np.median(np.diff(t))
    x = (d - np.polyval(np.polyfit(t, d, 1), t)) * np.hanning(len(d))
    nf = 16 * len(x)
    F = np.abs(np.fft.rfft(x, nf))
    s = 2 * np.pi * np.fft.rfftfreq(nf, dt)
    ok = s > smin
    F, s = F[ok], s[ok]
    pk = [i for i in range(1, len(F) - 1) if F[i] > F[i - 1] and F[i] >= F[i + 1]]
    pk = sorted(pk, key=lambda i: -F[i])[:npk]
    return [s[i] for i in pk], [F[i] for i in pk]


def fit_modes(t, d, nmodes=2, seeds=None):
    t = t - t[0]
    sc = np.max(np.abs(d - d.mean())) or 1.0
    y = d / sc
    if seeds is None:
        seeds, _ = periodogram_peaks(t, y, nmodes)
    seeds = list(seeds)[:nmodes]

    def model(q):
        out = q[0] + q[1] * t
        for k in range(len(seeds)):
            A, g, s, ph = q[2 + 4 * k:6 + 4 * k]
            out = out + A * np.exp(-g * t) * np.cos(s * t + ph)
        return out

    q0 = [y.mean(), 0.0]
    for s in seeds:
        q0 += [0.5, 0.0, s, 0.0]
    best = None
    for ph0 in (0.0, 1.5, 3.0, 4.5):
        qq = np.array(q0, float)
        qq[5::4] = ph0
        r = least_squares(lambda q: model(q) - y, qq)
        if best is None or r.cost < best.cost:
            best = r
    q = best.x
    modes = []
    for k in range(len(seeds)):
        A, g, s, ph = q[2 + 4 * k:6 + 4 * k]
        modes.append((abs(s), g, abs(A) * sc))
    modes.sort(key=lambda m: -m[2])
    rms = np.sqrt(np.mean(best.fun ** 2)) * sc
    return modes, rms


def analyse(a, b, t0=50.0, nmodes=2, quiet=False):
    p, n = load_pair(a, b)
    t = p[:, 0]
    sel = t >= t0
    res = {}
    for name, c in COLS.items():
        d = 0.5 * (p[:, c] - n[:, c])
        modes, rms = fit_modes(t[sel], d[sel], nmodes)
        res[name] = modes
        if not quiet:
            print("%-10s t=[%g,%g] " % (name, t[sel][0], t[sel][-1]) +
                  "  ".join("s=%.5f g=%+.1e A=%.2e" % m for m in modes) + "  rms=%.1e" % rms)
    return res


if __name__ == "__main__":
    a, b = sys.argv[1], sys.argv[2]
    t0 = float(sys.argv[3]) if len(sys.argv) > 3 else 50.0
    nm = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    analyse(a, b, t0, nm)
