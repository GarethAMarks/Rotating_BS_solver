"""Assemble the k-sector fundamentals of the mini m=1 family (output of track.py lanes).
usage: assemble_k.py WORKDIR FAMDIR OUT_CSV   (WORKDIR holds k<K>_bwd.txt / k<K>_fwd.txt, FAMDIR = dir with up/down/dense families2d.dat)
Rows flagged past_Mmin_grid_sensitive (second arm) and drop are kept for the record; plots leave them out.
Columns: k, leg, profile, s (position along the family, increasing from omega->1 through M_max and the spiral),
omega, phi_max, M (mass_asym), re_chi, im_chi, grid, overlap with the previous star's eigenvector."""
import sys, glob, re, numpy as np, pandas as pd
W, F, OUT = sys.argv[1:4]
cols = 'kappa omega phi_max mass_komar mass_asym'.split()
fam = {l: np.loadtxt(f'{F}/{l}/families2d.dat', usecols=range(5)) for l in ('up', 'down', 'dense')}
rows = []
for fn in sorted(glob.glob(f'{W}/k[0-9]_*.txt')):   # k<K>_bwd, k<K>_fwd, k<K>_fill
    k = int(re.search(r'/k(\d)_', fn).group(1))
    for L in open(fn):
        if L.startswith('#'): continue
        t = L.split(); leg, idx = t[0].split('_'); idx = int(idx); w = float(t[1])
        A = fam[leg]; j = np.argmin(abs(A[:, 1] - w)); assert abs(A[j, 1] - w) < 1e-8, (leg, idx, w)
        ov = float(re.search(r'ov (\S+)', L).group(1)) if ' ov ' in L else np.nan
        flag = 'ok'
        if leg == 'down' and idx > 127: flag = 'past_Mmin_grid_sensitive'   # second spiral arm: old 300x41 backgrounds, Im chi differs by ~10% between R20 b8 and R16 b9
        if k == 4 and leg == 'up' and idx == 35: flag = 'drop'           # box too small at omega .9977 for k=4 (value frozen)
        rows.append(dict(k=k, leg=leg, profile=idx, omega=w, phi_max=A[j, 2], M=A[j, 4], re_chi=float(t[2]), im_chi=float(t[3]),
                         grid=' '.join(t[5:9]), overlap=ov, flag=flag))
D = pd.DataFrame(rows).drop_duplicates(['k', 'leg', 'profile'], keep='last')
# position along the family: up leg runs from omega .956 to 1 (reverse it), then down 1..164 with the dense march (stable branch near M_max) by omega
def s(r):
    if r.leg == 'up': return -r.profile
    if r.leg == 'dense': return 31.5 + (0.78936649357 - r.omega) / (0.78936649357 - 0.7545) * 7
    return r.profile
D['s'] = D.apply(s, axis=1)
D = D.sort_values(['k', 's'])[['k', 'leg', 'profile', 's', 'omega', 'phi_max', 'M', 're_chi', 'im_chi', 'grid', 'overlap', 'flag']]
D.to_csv(OUT, index=False, float_format='%.10g'); print(D.groupby('k').size().to_dict())
