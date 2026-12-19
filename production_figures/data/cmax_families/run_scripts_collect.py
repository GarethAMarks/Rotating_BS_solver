import glob, os, shutil, numpy as np
OUT = '/mnt/project-files/production_figures/data/cmax_families'; os.makedirs(OUT, exist_ok=True)
for d in sorted(glob.glob('/home/user/runs/cmax/[qs]_*')):
    if not os.path.exists(d+'/DONE') and not os.environ.get('PARTIAL'): continue
    n = os.path.basename(d); pot, c, m = n.split('_')
    pot = 'quartic' if pot == 'q' else 'solitonic'; c = c.replace('lam', '').replace('sig', '')
    parts = [f for f in sorted(glob.glob(d+'/families2d_part*.dat')) + [d+'/families2d.dat'] if os.path.exists(f)]
    rows = [np.loadtxt(f, ndmin=2, usecols=range(15)) for f in parts if os.path.exists(f) and os.path.getsize(f) > 300]
    hdr = '\n'.join(l.strip().lstrip('# ') for l in open(parts[-1]).readlines()[:2])
    np.savetxt(f'{OUT}/{pot}_{c}_{m}_families2d.dat', np.vstack(rows), fmt='%.12e', header=hdr, comments='# ')
    shutil.copy(d+'/run.par', f'{OUT}/{pot}_{c}_{m}.par')
for f in ['driver.py', 'chain.sh', 'chain2.sh', 'collect.py']: shutil.copy('/home/user/runs/cmax/'+f, OUT+'/run_scripts_'+f)
