"""Sector survey of the quartic stars. scanq.py : runs every (m, omega, k) not yet done; three workers share the list through lock files."""
import glob, os, re, subprocess, sys, time
W = '/home/user/w/'
wom = lambda f: float(re.search(r' omega=([0-9.eE+-]+)', open(f).readline()).group(1))
if sys.argv[1:] == ['.90']:
    sys.exit()          # the traces cover the diffuse stars
jobs = []
for w in (.75, .60, .90, .50, .67):
    for m in (2, 3, 4, 5, 6, 1):
        F = sorted(glob.glob(W + 'old/quartic%d/profiles/*.dat' % m))
        f = min(F, key=lambda f: abs(wom(f) - w))
        if abs(wom(f) - w) < .011:
            jobs += [(m, w, k, f) for k in range(1, m + 4)]
if sys.argv[1:] == ['.50']:          # slow stars: the highest k first, nothing below m
    jobs = [j for j in jobs if j[2] >= j[0] + 2] + [j for j in jobs if j[0] <= j[2] < j[0] + 2]
sel = [float(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else None
for m, w, k, f in jobs:
    if sel and w not in sel:
        continue
    n = 's%d_w%.2f_k%d' % (m, w, k); lock = W + 'scan/' + n + '.lock'
    try:
        os.close(os.open(lock, os.O_CREAT | os.O_EXCL))
    except FileExistsError:
        continue
    while int(re.search(r'MemAvailable:\s+(\d+)', open('/proc/meminfo').read()).group(1)) < 4.5e6:
        time.sleep(3)
    L = max(18, m + k + (12 if w > .58 else 18)); s = (1 - w) / .3          # frequencies scale with 1 - omega
    sh = ','.join('%g%+gj' % (-x * s, .02 * min(s, 1)) for x in ((.04, .12, .21) if m < 4 else (.04, .11, .18)))
    R, Ns, b = (150, 100, 4) if w > .85 else (70, 90, 4) if w > .58 else (45, 115, 6.5)
    env = dict(os.environ, LMAX=str(L), NTH=str(L // 2 + 4), NS=str(Ns), RMAX=str(R), BSTR=str(b), NK0='60', IMMIN='3e-4' if w > .58 else '1e-3', OUTDIR=W + 'scan', PIV='8', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    t = time.time()
    p = subprocess.run([W + 'v/bin/python', '/home/user/rotating_bs_solver/tools/k0_dense/scanL.py', n, f, str(k), sh], env=env, capture_output=True, text=True, cwd=W)
    open(W + 'scan/' + n + '.log', 'w').write(p.stdout + p.stderr[-1500:])
    print(n, 'exit', p.returncode, '%.0fs' % (time.time() - t), flush=True)
    if p.returncode < 0:
        os.remove(lock)
