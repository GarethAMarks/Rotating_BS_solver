"""Build a dipolar (odd-parity) init_file from a spherical (m = 0, even) bs2d.dat profile.

The scalar field is replaced by two copies of the spherical profile phi_s, centred on the axis at
z = +-d with opposite signs,

    phi(r, theta) = phi_s(|x - d e_z|) - phi_s(|x + d e_z|),

which is odd under theta -> pi - theta and vanishes at r = 0 and on the equator. The metric
functions are kept from the spherical profile (for a flat Q-ball, f = l = g = 1 exactly). The
output keeps the grid and radial-map header of the input, so the solver reads it without
interpolation. Use it with scalar_parity = -1 and the same Nr, Ntheta and potential.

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
    axis = a[a[:, 1] == 0]
    rs, ps = axis[:, 2], axis[:, 8]
    order = np.argsort(rs)
    rs, ps = rs[order], ps[order]

    def phi_s(x):
        return np.interp(x, rs, ps, right=0.0)

    r, th = a[:, 2], a[:, 3]
    rho, z = r * np.sin(th), r * np.cos(th)
    a[:, 8] = fac * (phi_s(np.hypot(rho, z - d)) - phi_s(np.hypot(rho, z + d)))
    with open(out, 'w') as fh:
        for h in header:
            fh.write(h)
        for row in a:
            fh.write(f"{int(row[0])} {int(row[1])} " + " ".join(f"{v:.10e}" for v in row[2:]) + "\n")
    print(f"[seed] {out}: two lobes at z = +-{d}, max|phi| = {np.abs(a[:, 8]).max():.6g}")


if __name__ == '__main__':
    main()
