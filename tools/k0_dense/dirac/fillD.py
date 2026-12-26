"""Every star between two star numbers on one leg: fillD.py RUN D LEG FIRST LAST K CHI0 NS R B (FIRST > LAST runs backwards)"""
import os, re, subprocess, sys, time
run, m, leg, a, b, k, c, Ns, R, B = sys.argv[1:11]; a, b, m = int(a), int(b), int(m); W = '/home/user/w/'
LM = int(os.environ.get('LM', 14 + (m - 1) + (2 if int(k) >= 4 else 0) + (2 if 'dn' in leg else 0)))
S = [W + 'seg/%s/profiles/bs2d_%05d.dat' % (leg, n) for n in range(a, b + (1 if b >= a else -1), int(os.environ.get('STEP', '1')) * (1 if b >= a else -1))]
env = dict(os.environ, NTH=str(LM // 2 + 4), LMAX=str(LM), NS=Ns, RMAX=R, BSTR=B, OUTDIR=W + 'modes', NK=os.environ.get('NK', '14'), NK0='40', PIV='8', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
f = W + 'modes/%s.csv' % run
for attempt in range(10):          # resume a run that was killed for lack of memory
    while int(re.search(r'MemAvailable:\s+(\d+)', open('/proc/meminfo').read()).group(1)) < 5.2e6:
        time.sleep(4)
    p = subprocess.run([W + 'v/bin/python', '/home/user/rotating_bs_solver/tools/k0_dense/followN.py', run, k, c] + S, stdout=open(W + 'modes/%s.log' % run, 'a'), stderr=subprocess.STDOUT, env=env, cwd=W)
    print(run, 'exit', p.returncode, flush=True)
    if p.returncode == 0:
        break
