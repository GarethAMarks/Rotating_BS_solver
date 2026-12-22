"""Whitespace-separated table of the three k=0 mode frequencies of the mini m=1 family, one row per background model.

columns: omega  A_max  chi2_a  chi2_b  chi2_c  ntheta_b
  chi2_a <= chi2_b <= chi2_c are the fundamental, the first overtone (no theta node) and the lowest one-theta-node mode,
  sorted per row; the fundamental is the smallest wherever it was computed, so column 3 is always the fundamental (nan where not
  computed) and the other two are sorted with a missing one (nan) last; ntheta_b = number of theta nodes of the middle mode (0 or 1; nan if missing).
Sources: k0_m1_highres.csv (fundamental), k0_m1_overtone.csv (no-node), k0_m1_quadrupole.csv (one-node) and the late-spiral
table written by build_late.py, which supplies the down-leg values from profile 87 on wherever the main tables have none.
Rows sorted by A_max (= phi_max, monotonic along the family).
Optional third argument: the second-arm table (build_arm2.py); its rows (past the omega turnaround at .9228, after M_min)
are appended with chi2_hi, chi2_lo as columns 3-4 (both modes unstable; they have an avoided crossing near omega .895
and exchange character, so there col 3 is the more unstable mode, not the fundamental by character), col 5 nan, flag 0.
usage: build_dat.py late.csv out.dat [arm2.csv]
"""
import sys
import numpy as np
import pandas as pd

D = '/mnt/project-files/quasi_radial_modes/data/m1_highres/'
fund = pd.read_csv(D + 'k0_m1_highres.csv'); ot = pd.read_csv(D + 'k0_m1_overtone.csv'); qd = pd.read_csv(D + 'k0_m1_quadrupole.csv')
late = pd.read_csv(sys.argv[1])
key = ['leg', 'profile']
t = fund[key + ['omega', 'phi_max', 'chi2']].rename(columns={'chi2': 'c0'})
t = t.merge(ot[key + ['chi2']].rename(columns={'chi2': 'c1'}), on=key, how='outer')
t = t.merge(qd[key + ['chi2']].rename(columns={'chi2': 'c2'}), on=key, how='outer')
t = t.merge(late[key + ['omega', 'phi_max', 'chi0_2', 'chi1_2']], on=key, how='outer', suffixes=('', '_l'))
t['omega'] = t.omega.fillna(t.omega_l); t['phi_max'] = t.phi_max.fillna(t.phi_max_l)
t['c0'] = t.c0.fillna(t.chi0_2); t['c1'] = t.c1.fillna(t.chi1_2)
t = t[t[['c0', 'c1', 'c2']].notna().any(axis=1)].sort_values('phi_max')
rows = []
for _, r in t.iterrows():
    assert not (r.c0 > np.nanmin([r.c1, r.c2, np.inf])), r   # the fundamental is the smallest wherever computed
    m = [(r.c0, 0)] + sorted([(r.c1, 0), (r.c2, 1)], key=lambda x: (np.isnan(x[0]), x[0]))
    flag = np.nan if np.isnan(m[1][0]) else m[1][1]
    rows.append([r.omega, r.phi_max, m[0][0], m[1][0], m[2][0], flag])
hdr = ('mini rotating boson star, m=1 family: k=0 (axisymmetric) oscillation frequencies chi^2 (units of mu^2; perturbation ~ exp(-i chi t))\n'
       'one row per background model, ordered along the family by A_max (Newtonian end -> M_max -> spiral past the first mass minimum)\n'
       'columns: 1 omega  2 A_max (max of the scalar amplitude)  3-5 chi^2 of the fundamental, the first overtone (no theta node) and the\n'
       'lowest one-theta-node mode, sorted from smallest to largest in each row (nan = not computed / not resolved)\n'
       '6 number of theta nodes of the mode in column 4 (0: col 4 = overtone, col 5 = one-node mode; 1: the reverse; nan if col 4 missing)\n'
       'col 3 is always the fundamental (it is the smallest wherever computed); a missing mode among cols 4-5 is put in col 5\n'
       'chi^2 < 0 means unstable (chi = i * growth rate)\n'
       + ('rows past A_max = 0.13744 (second spiral arm, after the omega turnaround at 0.9228): both modes unstable; they have an\n'
          'avoided crossing near omega 0.895 and exchange character, so there col 3 is simply the more unstable mode\n'
          if len(sys.argv) > 3 else '') +
       'omega  A_max  chi2_1  chi2_2  chi2_3  ntheta_2')
if len(sys.argv) > 3:
    A = pd.read_csv(sys.argv[3]); A = A[A.phi_max > t.phi_max.max()].sort_values('phi_max')
    for _, r in A.iterrows():
        if np.isfinite(r.chi2_hi) or np.isfinite(r.chi2_lo):
            rows.append([r.omega, r.phi_max, r.chi2_hi, r.chi2_lo, np.nan, 0 if np.isfinite(r.chi2_lo) else np.nan])
fmt = ['%.10f', '%.10e', '%.10e', '%.10e', '%.10e', '%.0f']
np.savetxt(sys.argv[2], np.array(rows, float), fmt=fmt, header=hdr)
a = np.array(rows, float)
print(len(a), 'rows; with 1/2/3 modes:', [(np.isfinite(a[:, 2:5]).sum(1) == k).sum() for k in (1, 2, 3)], 'flag=1 rows:', int(np.nansum(a[:, 5] == 1)))
