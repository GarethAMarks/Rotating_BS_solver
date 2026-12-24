"""k0_m1_late_spiral.csv with the 1000x41 values of k0_m1_near_Mmin.csv merged in (same columns). usage: mklate.py OLD.csv NEAR.csv OUT.csv"""
import sys
import pandas as pd
K = 'and ord10 Nth14 (truncated basis) Ns170 R20 b8, value from the latter'
o = pd.read_csv(sys.argv[1]); n = pd.read_csv(sys.argv[2]); o['profile'] = o.profile.astype(float)
o = o[~o.profile.isin(n.profile)]; rows = []
for r in n.itertuples():
    old = pd.read_csv(sys.argv[1]).query('profile == %g' % r.profile); p = r.profile; new0 = r.chi0_2 == r.chi0_2
    q = dict(leg='down', profile=p, omega=r.omega, phi_max=r.phi_max, M=r.M)
    if new0: q.update(chi0_2=r.chi0_2, chi0_2_err=r.chi0_2_err, chi0_settings='bg1000x41 ord6 ' + (K if p >= 128 else 'Nth12 Ns200 R20 b8 / Ns240 R25 b7.5' if p >= 120.5 else 'Nth10 Ns200 R25 b7 / Ns240 R30 b7'))
    elif len(old): q.update(old[['chi0_2', 'chi0_2_err', 'chi0_settings']].iloc[0])
    g = K if p >= 128 else 'Nth12 Ns200 R20 b8 / Ns240 R25 b7.5' if p >= 122 else 'Nth10 Ns200 R40 b7 / Ns240 R60 b7.5'
    q.update(chi1_2=r.chi1_2, chi1_2_err=r.chi1_2_err, chi1_settings='bg1000x41 ord6 ' + g, chi1_maps='third_branch_maps', chi1_note='mean of two mode grids, error = half their difference' if p < 128 else 'error = half the difference between the orders')
    rows.append(q)
o = pd.concat([o, pd.DataFrame(rows)[list(o.columns)]]).sort_values('phi_max'); o['profile'] = ['%g' % p for p in o.profile]
o.to_csv(sys.argv[3], index=False)
