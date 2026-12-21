import glob, os, shutil, numpy as np
OUT = '/mnt/project-files/production_figures/data/proca_dirac'
name = {'p1_dn': 'proca_m1_lr2', 'p1_mid': 'proca_m1_lr', 'd1_dn': 'dirac_m1_lr'}
for d in sorted(glob.glob('/home/user/runs/pd/[pd]*_*/')):
    n = os.path.basename(d.rstrip('/'))
    if not os.path.exists(d+'DONE') and not os.environ.get('PARTIAL'): continue
    tag = name.get(n) or (('proca_m' if n[0] == 'p' else 'dirac_m') + n[1:].split('_')[0] + '_' + n.split('_')[1])
    parts = [f for f in sorted(glob.glob(d+'families2d_part*.dat')) + [d+'families2d.dat'] if os.path.exists(f) and os.path.getsize(f) > 300]
    if not parts: continue
    rows = [np.atleast_2d(np.genfromtxt(f, comments='#', invalid_raise=False)) for f in parts]
    hdr = '\n'.join(l.strip().lstrip('# ') for l in open(parts[-1]).readlines()[:2])
    np.savetxt(f'{OUT}/{tag}_families2d.dat', np.vstack([r for r in rows if r.size]), fmt='%.12e', header=hdr, comments='# ')
    shutil.copy(d+'run.par', f'{OUT}/{tag}.par')
shutil.copy('/home/user/runs/pd/driver_pd.py', OUT+'/run_scripts_driver_pd.py'); shutil.copy(__file__, OUT+'/run_scripts_collect_pd.py')
