#!/usr/bin/env python3
"""Modes nearest to given shifts for one background, with the truncated angular basis of spectral_trunc.py.

usage: NS=48 NTH=36 BSTR=1 RC=<r of max phi> RW=.12 RA=.6 scan_truncated.py NAME bs2d.dat K shift1,shift2,...

Environment: NS, NTH grid; RMAX (30), BSTR (3) radial map; RC, RW, RA extra radial points at the wall; DAMP (0) constraint damping;
DROP (0) further functions to drop; NK0 (70) Krylov vectors. Memory: 6 GB at 60x28, 8 GB at 48x36, 11 GB at 48x44.
Prints chi, gauge violation, eigenvalue residual (growing modes end in ' *') and the gauge misfit of the growing modes."""
import os
import sys
import time

H = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path[:0] = [os.path.join(H, 'open_problems_1223'), H]
import numpy as np
import krylov
from follow import E, load
from gauge_content import fit
from rot_modes import SpectralGrid, gauge_violation
from spectral_trunc import truncate
from zpardiso import ZPardiso


class Refined:
    """PARDISO factorisation with iterative refinement of every solve."""

    def __init__(self, M, **kw):
        self.M, self.L = M, ZPardiso(M, **kw)

    def solve(self, b):
        x = self.L.solve(b)
        r = b - self.M @ x
        e = np.linalg.norm(r)
        for _ in range(8):
            if e < 3e-10 * np.linalg.norm(b):
                break
            y = x + self.L.solve(r)
            r2 = b - self.M @ y
            e2 = np.linalg.norm(r2)
            if not e2 < .5 * e:
                return y if e2 < e else x
            x, r, e = y, r2, e2
        return x


krylov.ZPardiso = Refined
name, bg, k = sys.argv[1], sys.argv[2], int(sys.argv[3])
t = time.time()
G = SpectralGrid(Ns=int(E('NS')), Nth=int(E('NTH')), R=float(E('RMAX', '30')), b=float(E('BSTR', '3')), order=6)
P, A = load(bg, G, k)
n0 = A[0].shape[0]
A, R = truncate(P, A, int(E('DROP', '0')))
print('# %s Ns%d Nth%d b%s RC%s damp%s drop%s: n %d -> %d' % (bg, G.Ns, G.Nth, E('BSTR', '3'), E('RC', '0'), E('DAMP', '0'), E('DROP', '0'),
                                                            n0, A[0].shape[0]), flush=True)
seen = []
for c in sys.argv[4].split(','):
    S, grow = krylov.Shifted(*A, complex(c)), []
    print('# solve residual %.0e' % S.solve_residual)
    for s, W, r in S.pairs(nk=int(E('NK0', '70')), loose=True):
        if r < 1e-6 and all(abs(s - x) > 2e-6 for x in seen):
            seen.append(s)
            U = P.to_physical(R @ W)
            if s.imag > 1e-3:
                grow.append((s, U))
            print('%s chi %+.6f %+.6fi gv %.1e res %.0e misfit nan%s' % (name, s.real, s.imag, gauge_violation(P, U, s, rmax=30), r,
                                                                       ' *' if s.imag > 1e-3 else ''), flush=True)
    del S                                               # the gauge fit needs the memory of the factorisation
    for s, U in grow:
        print('# misfit %+.6f %+.6fi : %.3f' % (s.real, s.imag, fit(P, U, s, 30.0)[0]), flush=True)
    print('# shift %s %.0fs' % (c, time.time() - t), flush=True)
