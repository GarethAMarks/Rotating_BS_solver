"""Build data/cmax_table.dat: C_max = max of C_K (first compactness definition, column 13) over the
candidate-stable branch, i.e. from omega -> 1 down to the global mass maximum.
Families: data/bundle (mini, quartic lambda=100, solitonic sigma0=0.05), data/solitonic_m6_full,
and data/cmax_families/<pot>_<coupling>_m<m>_families2d.dat (new runs, 2026-12-18).
flag 0: interior global M max; 1: no interior max, value at the near-extremal end (2 omega M/m -> 1);
2: global M max not reached by the data (C_max is a lower bound)."""
import numpy as np
from pathlib import Path
HERE = Path(__file__).resolve().parent; D = HERE / 'data'

def cmax(a, m, reached=True):
    w, M, C = a[:, 1], a[:, 4], a[:, 13]
    if w[0] < w[-1]: w, M, C = w[::-1], M[::-1], C[::-1]        # order from omega -> 1 downwards
    i = int(np.argmax(M)); x = 2*w*M/m - 1
    interior = i < len(M) - 1 and M[-1] < 0.995*M[i]
    flag = 0 if interior else (1 if (x.max() > 0.01 and abs(x[-1]) < 1e-2) else 2)
    if not reached: flag = 2
    if flag == 0 and 0 < i:
        # refine the maximum: parabola M(C) through the three points around the discrete maximum
        j = slice(i-1, i+2); pc = np.polyfit(C[j], M[j], 2)
        Cs = -pc[1]/(2*pc[0])
        if C[i-1] <= Cs <= C[i+1]:
            ws = np.interp(Cs, C[j], w[j])
            return max(Cs, C[:i].max()), np.polyval(pc, Cs), ws, flag
    return C[:i+1].max(), M[i], w[i], flag

rows = []
for m in range(1, 7):
    rows.append(('mini', 0.0, m) + cmax(np.loadtxt(D/f'bundle/mini/mini_m{m}_families2d.dat'), m))
    rows.append(('quartic', 100.0, m) + cmax(np.loadtxt(D/f'bundle/quartic_lambda100/quartic_m{m}_families2d.dat'), m))
    f = D/f'bundle/solitonic_sigma0.05/solitonic_m{m}_families2d.dat' if m < 6 else D/'solitonic_m6_full_families2d.dat'
    rows.append(('solitonic', 0.05, m) + cmax(np.loadtxt(f, usecols=range(15)), m))
for f in sorted((D/'cmax_families').glob('*_families2d.dat')):
    pot, c, mm = f.name.split('_')[:3]; m = int(mm[1:])
    rows.append((pot, float(c), m) + cmax(np.loadtxt(f, usecols=range(15)), m))
with open(D/'cmax_table.dat', 'w') as fh:
    fh.write('# potential coupling(lambda_hat or sigma0) m C_max M_at_max omega_at_max flag(0 interior max,1 extremal end,2 lower bound)\n')
    for r in sorted(rows, key=lambda r: (r[0], r[2], r[1])):
        fh.write(f'{r[0]} {r[1]:g} {r[2]} {r[3]:.6f} {r[4]:.6f} {r[5]:.6f} {r[6]}\n')
print(open(D/'cmax_table.dat').read())
