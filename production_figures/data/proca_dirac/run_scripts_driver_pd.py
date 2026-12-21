"""Proca m=1-6 and Dirac m=1/2-11/2 legs for the production mass-frequency figures (2026-12-21).
Each job restarts from a stored background profile (quasi_radial_modes/data/{proca,dirac}/backgrounds)
and follows the family by arclength: 'up' legs toward omega -> 1, 'dn' legs past the mass maximum / to the
extremal end. Resumable: a rerun restarts unfinished jobs from their last profile pair."""
import os, sys, time, glob, shutil, subprocess, signal, numpy as np
BASE = '/home/user/runs/pd'; BIN = '/home/user/rotating_bs_solver/rotating_bs_solver'
BG = '/mnt/project-files/quasi_radial_modes/data'
jobs = [('p1_dn', 'proca/backgrounds/p1_w0.60', +1), ('p1_up', 'proca/backgrounds/p1_w0.90', -1)]
jobs += [(f'p{m}_up', f'proca/backgrounds/p{m}_w0.72', -1) for m in range(2, 7)]
jobs += [('d1_up', 'dirac/backgrounds/d1_w0.90', -1), ('d3_up', 'dirac/backgrounds/d3_w0.82', -1),
         ('d3_dn', 'dirac/backgrounds/d3_w0.80', +1)]
for m2 in (5, 7, 9, 11):
    jobs += [(f'd{m2}_dn', f'dirac/backgrounds/d{m2}_w0.75', +1), (f'd{m2}_up', f'dirac/backgrounds/d{m2}_w0.75', -1)]
jobs += [('d1_dn', 'dirac/backgrounds/d1_w0.80', +1), ('p1_mid', 'proca/backgrounds/p1_w0.85', +1)]
order = [j for j in jobs if j[0].endswith('_dn')] + [j for j in jobs if j[0].endswith('_up')] + [j for j in jobs if j[0].endswith('_mid')]
CAP = float(os.environ.get('CAP', 3*3600))

def load_all(d):
    out = []
    for f in sorted(glob.glob(d+'/families2d_part*.dat')) + [d+'/families2d.dat']:
        try: out.append(np.loadtxt(f, ndmin=2, usecols=range(15)))
        except Exception: pass
    return np.vstack(out) if out else np.zeros((0, 15))

def status(d, name, m):
    a = load_all(d)
    if len(a) < 3: return None
    w, M, C = a[:,1], a[:,4], a[:,13]
    if name.endswith('_mid'): return 'reached_0.6' if w[-1] < 0.6 else None
    if name.endswith('_up'): return 'omega_to_1' if w[-1] > 0.99 else None
    i = np.argmax(M); x = 2*w*M/m - 1
    if M[-1] < 0.75*M[i] and len(a)-i > 3: return 'past_max'
    if len(a) > 15 and abs(abs(a[-1,10]) - 1) < 2e-3 and abs(C[-1]-C[-10]) < 2e-3: return 'extremal_corner'
    if len(a) > 15 and x.max() > 0.01 and 0 <= x[-1] < 5e-3 and abs(C[-1]-C[-10]) < 1e-3: return 'near_extremal'
    return None

def launch(name, bg, sgn):
    d = f'{BASE}/{name}'; os.makedirs(d, exist_ok=True)
    if os.path.exists(d+'/DONE'): return None, None
    par = [l for l in open(f'{BG}/{bg}/rotating_bs.par') if not l.split('=')[0].strip() in
           ('continuation_mode','rot_omega_stop','init_file','init_file_prev','delta_omega','omega_target','light_rings','ergoregion','arclength_max_steps')]
    m = int([l for l in par if l.startswith('m_azimuthal')][0].split('=')[1])
    wbg = float(bg.split('_w')[1])
    extra = dict(continuation_mode='arclength', delta_omega=0.01*sgn, arclength_max_steps=1500, light_rings=1, ergoregion=0)
    if os.path.exists(d+'/bs2d_prev.dat') and os.path.exists(d+'/families2d.dat'):
        k = len(glob.glob(d+'/families2d_part*.dat'))
        os.rename(d+'/families2d.dat', f'{d}/families2d_part{k}.dat')
        shutil.copy(d+'/bs2d.dat', d+'/resume_cur.dat'); shutil.copy(d+'/bs2d_prev.dat', d+'/resume_prev.dat')
        extra.update(init_file='resume_cur.dat', init_file_prev='resume_prev.dat', omega_target=wbg); print('resume', name, flush=True)
    else:
        shutil.copy(f'{BG}/{bg}/bs2d.dat', d+'/init.dat'); extra.update(init_file='init.dat', omega_target=wbg)
    with open(d+'/run.par', 'w') as fh:
        fh.writelines(par); fh.write(''.join(f'{k} = {v}\n' for k, v in extra.items()))
    env = dict(os.environ, OMP_NUM_THREADS='1')
    return subprocess.Popen([BIN, 'run.par'], cwd=d, stdout=open(d+'/log', 'a'), stderr=subprocess.STDOUT, env=env, start_new_session=True), m

queue = [j for j in order if not os.path.exists(f'{BASE}/{j[0]}/DONE')]
if len(sys.argv) > 1: queue = [j for j in queue if j[0] in sys.argv[1:]]
running = {}; NPAR = int(os.environ.get('NPAR', 4))
while queue or running:
    while queue and len(running) < NPAR:
        name, bg, sgn = queue.pop(0); pr, m = launch(name, bg, sgn)
        if pr: running[name] = (pr, m, time.time()); print('start', name, flush=True)
    time.sleep(20)
    for name in list(running):
        pr, m, t0 = running[name]; d = f'{BASE}/{name}'
        st = status(d, name, m)
        if not st and time.time() - t0 > CAP: st = 'time_cap'
        if st: os.killpg(pr.pid, signal.SIGTERM); pr.wait()
        rc = pr.poll()
        if st or rc is not None:
            open(d+'/DONE', 'w').write(f'{st or "exit"} rc={rc} t={time.time()-t0:.0f}\n')
            print('done', name, st or f'exit {rc}', f'{time.time()-t0:.0f}s', flush=True); del running[name]
print('ALL DONE', flush=True)
