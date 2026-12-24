"""k0_m1_three_modes.dat with the third branch and the 1000x41 values near M_min merged in.

Columns 1-6 as before (omega, A_max, three chi^2 in ascending order, theta nodes of the middle one); new column 7 = theta
nodes of the mode in column 5. Precedence: fundamental from near_Mmin where present, else k0_m1_highres/late_spiral; second branch from
near_Mmin where present, else overtone/late_spiral; third branch from k0_m1_quadrupole up to profile 47, else third_branch.
usage: mkdat.py DIR_OF_NEW_CSVS OUT.dat
"""
import sys
import numpy as np, pandas as pd
D = '/mnt/project-files/quasi_radial_modes/data/m1_highres/'; N = sys.argv[1] + '/'
R = pd.read_csv
rows = {}   # (leg, profile) -> [omega, phi, c0, c1, c2, nodes1, nodes2]
def put(leg, p, om, ph, **k):
    r = rows.setdefault((leg, float(p)), dict(om=om, ph=ph, c0=np.nan, c1=np.nan, c2=np.nan, n1=0, n2=1))
    r.update({a: b for a, b in k.items() if np.isfinite(b)}); return r
late = R(D + 'k0_m1_late_spiral.csv')
for r in late.itertuples(): put(r.leg, r.profile, r.omega, r.phi_max, c0=r.chi0_2, c1=r.chi1_2)
for f, c in (('highres', 'c0'), ('overtone', 'c1'), ('quadrupole', 'c2')):
    for r in R(D + 'k0_m1_%s.csv' % f).itertuples(): put(r.leg, r.profile, r.omega, r.phi_max, **{c: r.chi2})
P = R(D + 'k0_m1_overtone_partner.csv').set_index('profile').loc[28]     # transitional star of the first avoided crossing
put('down', 28, P.omega, P.phi_max, c2=P.chi_re**2 - P.chi_im**2, n1=1, n2=0)
for r in R(N + 'k0_m1_third_branch.csv').itertuples():
    if r.background == '300x41': put('down', r.profile, r.omega, r.phi_max, c2=r.chi2, n2=r.theta_nodes)
for r in R(N + 'k0_m1_added_stars.csv').itertuples(): put('down', r.profile, r.omega, r.phi_max, c0=r.chi0_2, c1=r.chi1_2)
arm = R(D + 'k0_m1_arm2.csv')
for r in R(N + 'k0_m1_near_Mmin.csv').itertuples():
    q = put('down', r.profile, r.omega, r.phi_max, c1=r.chi1_2, c2=r.chi2_2, n2=r.chi2_theta_nodes, c0=r.chi0_2)
    q['om'], q['ph'] = r.omega, r.phi_max
out = []
for r in rows.values():
    if not np.isfinite([r['c0'], r['c1'], r['c2']]).any(): continue
    m = sorted([(r['c1'], r['n1']), (r['c2'], r['n2'])], key=lambda x: (np.isnan(x[0]), x[0]))
    out.append([r['om'], r['ph'], r['c0'], m[0][0], m[1][0]] + [n if np.isfinite(x) else np.nan for x, n in m])
last = max(o[1] for o in out)             # beyond A_max .14 the arm-2 table continues the two unstable modes
for r in arm[arm.phi_max > last + 5e-5].itertuples():
    if np.isfinite(r.chi2_hi) or np.isfinite(r.chi2_lo):
        out.append([r.omega, r.phi_max, r.chi2_hi, r.chi2_lo, np.nan, 0 if np.isfinite(r.chi2_lo) else np.nan, np.nan])
a = np.array(sorted(out, key=lambda x: x[1]), float)
h = '''mini rotating boson star, m=1 family: k=0 (axisymmetric) oscillation frequencies chi^2 (units of mu^2; perturbation ~ exp(-i chi t))
one row per background model, ordered along the family by A_max (Newtonian end -> M_max -> spiral past the first mass minimum)
columns: 1 omega  2 A_max (max of the scalar amplitude)  3-5 the three lowest followed chi^2, sorted from smallest to largest in each
row: fundamental, second branch, third branch (nan = not computed / not resolved)
6 number of theta nodes of the mode in column 4    7 number of theta nodes of the mode in column 5
the branches in columns 4 and 5 are continuous; they exchange character at the avoided crossing near omega 0.81 (A_max 0.033), and
the third branch loses its theta node at a second avoided crossing (A_max 0.072-0.082), with the second radial overtone
col 3 is always the fundamental (it is the smallest wherever computed); a missing mode among cols 4-5 is put in col 5
chi^2 < 0 means unstable (chi = i * growth rate)
A_max 0.1228-0.1400: cols 4-5 (from 0.1325 also col 3) on backgrounds with 1000 radial points
rows past A_max = 0.1383 (second spiral arm, after the omega turnaround at 0.9228): fundamental (col 3) and overtone (col 4) are both
unstable; they approach each other but do not cross or exchange; past A_max 0.143 col 3 is uncertain by up to 12% (nan: not resolved). Version of 24 December 2026: earlier versions had
wrong values past A_max 0.141 (an avoided crossing near omega 0.895 that was an artefact of too coarse mode grids)
omega  A_max  chi2_1  chi2_2  chi2_3  ntheta_2  ntheta_3'''
np.savetxt(sys.argv[2], a, fmt=['%.10f'] + ['%.10e'] * 4 + ['%.0f'] * 2, header=h)
f = np.isfinite(a); print(len(a), 'rows; 1/2/3 modes', [(f[:, 2:5].sum(1) == k).sum() for k in (1, 2, 3)], 'third branch to A_max', a[f[:, 4], 1].max())
for c in (2, 3, 4):
    b = a[f[:, c]]; assert (np.diff(b[:, 1]) > 0).all()
assert (a[f[:, 3], 2][np.isfinite(a[f[:, 3], 2])] <= a[f[:, 3], 3][np.isfinite(a[f[:, 3], 2])]).all()
