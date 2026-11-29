"""Build a dipolar (odd-parity) init_file from an even bs2d.dat profile (spherical or spinning).

The scalar field is replaced by two copies of the even profile phi_s(rho, z), centred on the axis
at z = +-d with opposite signs,

    phi(rho, z) = phi_s(rho, z - d) - phi_s(rho, z + d),

which is odd under theta -> pi - theta and vanishes at r = 0 and on the equator. The metric
functions are kept from the spherical profile (for a flat Q-ball, f = l = g = 1 exactly). The
output keeps the grid and radial-map header of the input, so the solver reads it without
interpolation. Use it with scalar_parity = -1 and the same Nr, Ntheta, m and potential.

Usage: python3 tools/make_dipolar_seed.py spherical_bs2d.dat d out.dat [amplitude_factor]
"""
import sys
import numpy as np


def main():
    src, d, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    fac = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
    header, rows = [], []
    with open(src) as fh:
        for line in fh:
            if line.startswith('#'):
                header.append(line)
            elif line.strip():
                rows.append([float(v) for v in line.split()])
    a = np.array(rows)
    if a.shape[1] != 9:
        sys.exit("expected a scalar profile: i j r theta f l g W phi")
    ni, nj = int(a[:, 0].max()) + 1, int(a[:, 1].max()) + 1
    grid = np.zeros((ni, nj))
    grid[a[:, 0].astype(int), a[:, 1].astype(int)] = a[:, 8]
    rs = np.zeros(ni)
    rs[a[:, 0].astype(int)] = a[:, 2]
    ths = np.zeros(nj)
    ths[a[:, 1].astype(int)] = a[:, 3]

    def phi_s(rho, z):
        """Bilinear interpolation of the even profile in (r, theta); theta folded into [0, pi/2]."""
        rr = np.hypot(rho, z)
        tt = np.arctan2(rho, np.abs(z))
        i = np.clip(np.searchsorted(rs, rr) - 1, 0, ni - 2)
        j = np.clip(np.searchsorted(ths, tt) - 1, 0, nj - 2)
        u = np.clip((rr - rs[i]) / (rs[i + 1] - rs[i]), 0.0, 1.0)
        v = np.clip((tt - ths[j]) / (ths[j + 1] - ths[j]), 0.0, 1.0)
        val = ((1 - u) * (1 - v) * grid[i, j] + u * (1 - v) * grid[i + 1, j]
               + (1 - u) * v * grid[i, j + 1] + u * v * grid[i + 1, j + 1])
        return np.where(rr > rs[-1], 0.0, val)

    r, th = a[:, 2], a[:, 3]
    rho, z = r * np.sin(th), r * np.cos(th)
    a[:, 8] = fac * (phi_s(rho, z - d) - phi_s(rho, z + d))
    with open(out, 'w') as fh:
        for h in header:
            fh.write(h)
        for row in a:
            fh.write(f"{int(row[0])} {int(row[1])} " + " ".join(f"{v:.10e}" for v in row[2:]) + "\n")
    print(f"[seed] {out}: two lobes at z = +-{d}, max|phi| = {np.abs(a[:, 8]).max():.6g}")


if __name__ == '__main__':
    main()
