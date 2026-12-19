import os, sys, time, subprocess, numpy as np, signal
BASE = '/home/user/runs/cmax'; BIN = '/home/user/rotating_bs_solver/rotating_bs_solver'
KAPPA = 25.132741228718345
common = dict(sequence_mode='rotating', continuation_mode='arclength', matter='scalar', radial_grid='adaptive',
  radial_scale=5, radial_scale_min_mass=0.03, kappa_target=KAPPA, first_law_tol=0.02, wall_resolution_tol=0.5,
  light_rings=0, ergoregion=0, delta_omega=0.01, arclength_max_steps=800)
jobs = []
qwidth = {1:6,2:10,3:12,4:18,5:22,6:26}
for lam in [1,3,10,30]:
    for m in range(1,7):
        Nt = max(31, 10*m+1) if m>=4 else 31
        sd = f'{BASE}/seeds/seed_m{m}_N400_T{Nt}'
        p = dict(common, potential='repulsive', lambda_rep=lam, m_azimuthal=m, Nr=400, Ntheta=Nt,
                 radial_log_fraction=0.6, radial_cluster_fraction=0, max_newton_iters=30, omega_target=0.95,
                 init_file=sd+'/bs2d.dat', init_file_prev=sd+'/bs2d_prev.dat', _seed=sd)
        jobs.append((f'q_lam{lam}_m{m}', p, 1+m))
swidth = {1:2,2:3,3:4,4:5,5:6.5,6:8}
for sig in [0.08,0.12,0.2,0.25,0.3,0.4]:
    for m in range(1,7):
        if sig in (0.25, 0.3) and m > 2: continue
        thin = sig <= 0.12 and m >= 3
        Nr = 600 if thin else 400; Nt = max(31, 10*m+1) if m>=4 else 31
        sd = f'{BASE}/seeds/seed_m{m}_N{Nr}_T{Nt}_sig{sig}'
        p = dict(common, potential='solitonic', sigma=sig, m_azimuthal=m, Nr=Nr, Ntheta=Nt,
                 radial_log_fraction=0.45 if thin else 0.6, radial_cluster_fraction=0.15 if thin else 0,
                 max_newton_iters=60 if thin else 30, omega_target=0.95,
                 init_file=sd+'/bs2d.dat', init_file_prev=sd+'/bs2d_prev.dat')
        p['_seed'] = sd
        jobs.append((f's_sig{sig}_m{m}', p, (3 if thin else 1)*(1+m)/sig**0.5))
jobs.sort(key=lambda j: j[2])

def load_all(d):
    import glob
    parts = sorted(glob.glob(os.path.join(d, 'families2d_part*.dat'))) + [os.path.join(d, 'families2d.dat')]
    out = []
    for f in parts:
        try: out.append(np.loadtxt(f, ndmin=2, usecols=range(15)))
        except Exception: pass
    return np.vstack(out) if out else np.zeros((0, 15))

def status(d, m):
    a = load_all(d)
    if len(a) < 3: return None
    w, M = a[:,1], a[:,4]; i = np.argmax(M); x = 2*w[-1]*M[-1]/m - 1
    par = open(os.path.join(d, 'run.par')).read()
    soli_thin = 'potential = solitonic' in par and float(par.split('sigma = ')[1].split()[0]) <= 0.125
    soli = 'potential = solitonic' in par
    if M[-1] < (0.85 if soli else 0.97)*M[i] and len(a)-i > 3 and (not soli_thin or w[i] < 0.6): return 'past_max'
    xs = 2*w*M/m - 1
    if len(a) > 15 and xs.max() > 0.01 and 0 <= x < 5e-3 and abs(a[-1,13]-a[-10,13]) < 1e-3: return 'near_extremal'
    if len(a) > 40 and abs(a[-1,13]-a[-30,13]) < 1e-3 and abs(M[-1]-M[-30]) < 2e-3*M[-1]: return 'stalled_end'
    return None

def launch(name, p):
    d = os.path.join(BASE, name); os.makedirs(d, exist_ok=True)
    if os.path.exists(os.path.join(d, 'DONE')): return None
    p = dict(p); sd = p.pop('_seed', None)
    import glob, shutil
    if os.path.exists(os.path.join(d, 'bs2d_prev.dat')) and os.path.exists(os.path.join(d, 'families2d.dat')):
        k = len(glob.glob(os.path.join(d, 'families2d_part*.dat')))
        os.rename(os.path.join(d, 'families2d.dat'), os.path.join(d, f'families2d_part{k}.dat'))
        shutil.copy(os.path.join(d, 'bs2d.dat'), os.path.join(d, 'resume_cur.dat'))
        shutil.copy(os.path.join(d, 'bs2d_prev.dat'), os.path.join(d, 'resume_prev.dat'))
        p['init_file'], p['init_file_prev'] = 'resume_cur.dat', 'resume_prev.dat'; sd = None
        print('resume', name, k, flush=True)
    if sd:
        if not os.path.exists(sd+'/bs2d_prev.dat'): print('noseed', name, flush=True); return None
        fw = np.loadtxt(sd+'/families2d.dat', ndmin=2)[:,1]
        if fw[-1] > fw[-2]:   # seed pair moving toward omega -> 1: swap so the job runs down in omega
            p['init_file'], p['init_file_prev'] = p['init_file_prev'], p['init_file']
    with open(os.path.join(d,'run.par'),'w') as fh:
        for k,v in p.items(): fh.write(f'{k} = {v}\n')
    env = dict(os.environ, OMP_NUM_THREADS='1')
    return subprocess.Popen([BIN, 'run.par'], cwd=d, stdout=open(os.path.join(d,'log'),'w'), stderr=subprocess.STDOUT, env=env, start_new_session=True)

queue = [j for j in jobs if not os.path.exists(os.path.join(BASE, j[0], 'DONE'))]
if len(sys.argv) > 1: queue = [j for j in queue if any(s in j[0] for s in sys.argv[1:])]
running = {}
NPAR = int(os.environ.get("NPAR", 4))
while queue or running:
    while queue and len(running) < NPAR:
        name, p, _ = queue.pop(0); pr = launch(name, p)
        if pr: running[name] = (pr, p, time.time()); print('start', name, flush=True)
    time.sleep(20)
    for name in list(running):
        pr, p, t0 = running[name]; d = os.path.join(BASE, name)
        st = status(d, p['m_azimuthal'])
        if st: os.killpg(pr.pid, signal.SIGTERM)
        rc = pr.poll()
        if st or rc is not None:
            if not st: st = status(d, p['m_azimuthal'])
            if st: pr.wait()
            open(os.path.join(d,'DONE'),'w').write(f'{st or "exit"} rc={rc} t={time.time()-t0:.0f}\n')
            print('done', name, st or f'exit {rc}', f'{time.time()-t0:.0f}s', flush=True); del running[name]
print('ALL DONE', flush=True)
