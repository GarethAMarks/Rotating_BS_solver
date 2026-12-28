"""Take the first job of jobs.txt that nobody has taken; the file is read again each time, so jobs can be added."""
import os, subprocess, time
os.chdir('/home/user/w'); os.makedirs('jl', exist_ok=True)
idle = 0
while idle < 60:
    for l in open('jobs.txt').read().splitlines():
        p = l.split()
        if len(p) < 5 or l[0] == '#':
            continue
        n = 'jl/' + '_'.join(p[:2] + p[5:])
        if not os.path.exists('fam/q%s/stars.csv' % p[0]):
            continue
        try:
            os.close(os.open(n, os.O_CREAT | os.O_EXCL))
        except FileExistsError:
            continue
        t = time.time()
        subprocess.run(['v/bin/python', '/home/user/rotating_bs_solver/tools/k0_dense/quartic/traceQ.py'] + p, stdout=open('trace.log', 'a'), stderr=subprocess.STDOUT, env=dict(os.environ, STEP=os.environ.get('STEP', '2')))
        print(l, '%.0f min' % ((time.time() - t) / 60), flush=True); idle = 0
        break
    else:
        idle += 1; time.sleep(20)
