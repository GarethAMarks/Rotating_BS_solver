"""Join the modes of proca_k0_scan.py between neighbouring stars by eigenvector overlap.

usage: proca_k0_follow.py star1.npz star2.npz ...   (ordered in omega, same mode grid)
Prints one row per star, one column per branch, with the overlap |<u_i|u_j>| to the previous star in brackets."""
import sys, numpy as np
from scipy.optimize import linear_sum_assignment
branches = []                      # each: list of (omega, chi, gv, overlap), plus last vector
last = []
for f in sys.argv[1:]:
    d = np.load(f)
    V, c, gv, w = d['vec'], d['chi'], d['gv'], float(d['omega'])
    new = [None] * len(c)
    if last:
        O = np.abs(np.array([v for _, v in last]).conj() @ V.T)
        for i, j in zip(*linear_sum_assignment(-O)):
            if O[i, j] > 0.5:
                b = last[i][0]; branches[b].append((w, c[j], gv[j], O[i, j])); new[j] = b
    for j in range(len(c)):
        if new[j] is None:
            branches.append([(w, c[j], gv[j], np.nan)]); new[j] = len(branches) - 1
    keep = {b: v for b, v in last}
    keep.update({new[j]: V[j] for j in range(len(c))})   # a mode missed at one star can be picked up at the next
    last = list(keep.items())
for n, b in enumerate(branches):
    if len(b) > 1:
        print('branch', n, '\n   ' + '\n   '.join('%.4f %+.6f %+.6fi gv %.0e (%.3f)' % (w, x.real, x.imag, g, o) for w, x, g, o in b))
