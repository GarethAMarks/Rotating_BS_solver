"""Trace one branch along a family, from omega=0.72 outward in both directions, switching grids with omega.
usage: trace.py M BRANCH K CHI0 STEP up|dn   (legs seg/pM_up, seg/pM_dn; star 1 of both is omega = 0.72). Runs modes/pM_BRANCH_<grid letter>. Resumable."""
import csv, glob, os, re, subprocess, sys, time
m, br, k, chi, step, way = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6]
W = '/home/user/w/'
LM = {3: 16, 4: 18, 5: 20, 6: 22}[m] + (2 if way == 'dn' else 0)
NT = LM // 2 + 4
# letter: (omega range, Ns, R, b)
UP = [('u', .70, .89, 80, 120, 3.5), ('v', .885, .942, 90, 250, 4), ('w', .937, .9935, 130 if m < 5 else 100, 700, 5)]
DN = [('a', .73, .60, 80, 60, 3.5), ('b', .605, .46, 100, 40, 4.5), ('c', .465, .30, 120, 40, 6.5) if m < 5 else ('c', .465, .30, 100, 40, 5.5)]
if m > 4:          # smaller radial grids (checked on star 73 of p5_dn: 65 against 90 points changes chi by 1e-5) to fit in memory; k = 0 needs more
    h = 1.3 if k == '0' else 1.
    UP = [('u', .70, .89, int(70 * h), 120, 3.5), ('v', .885, .942, int(80 * h), 250, 4), ('w', .937, .9935, 95, 700, 5)]
    DN = [('a', .73, .60, int(65 * h), 60, 3.5), ('b', .605, .46, int(68 * h), 40, 4), ('c', .465, .30, int(75 * h), 40, 5)]
    LM += 2 if int(k) >= 5 else (-2 if k == '0' else 0)
    NT = LM // 2 + 4
wom = lambda f: float(re.search(r' omega=([0-9.eE+-]+)', open(f).readline()).group(1))
prof = lambda: sorted(glob.glob(W + 'seg/p%d_%s/profiles/bs2d_*.dat' % (m, way)))
finished = lambda: any(l.startswith('p%d_%s ' % (m, way)) for l in open(W + 'bg.log'))
while not finished():
    time.sleep(5)
F = [(wom(f), f) for f in prof()]
# one row per omega step, never two stars closer than 1e-5
G = F[::step] + ([F[-1]] if (len(F) - 1) % step else [])
if way == 'up':          # chi changes fast relative to its size near omega = 1: keep every star there
    G = sorted(set(G) | {x for i, x in enumerate(F) if x[0] > .955 and (m < 6 or i % 2 == 0)})
prev = None
for L, x, y, Ns, R, b in (UP if way == 'up' else DN):
    S = [f for w, f in G if min(x, y) <= w <= max(x, y)]
    if not S or (m == 6 and L == 'w' and not os.environ.get('SOLO')):
        continue
    run = 'p%d_%s_%s' % (m, br, L)
    c = chi
    if prev:
        rows = {r['background'][-9:-4]: r for r in csv.DictReader(open(W + 'modes/%s.csv' % prev))}
        P = [f for w, f in G]; done = [f for f in P if f[-9:-4] in rows]
        if len(done) < 2:
            print(run, 'nothing to continue from'); break
        i0, i1 = P.index(done[-1]), P.index(S[-1])          # start from the last star of the previous grid
        if i1 <= i0:
            continue
        S = P[i0:i1 + 1]; r = rows[done[-1][-9:-4]]; c = '%s%+fj' % (r['chi_re'], float(r['chi_im']))
    env = dict(os.environ, LC='1', LD='.5', NTH=os.environ.get('NT', str(NT)), LMAX=os.environ.get('LM', str(LM)), NS=str(Ns), RMAX=str(R), BSTR=str(b), OUTDIR=W + 'modes',
               NK='14', NK0='40', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    last = S[-1][-9:-4]
    for attempt in range(14):          # the kernel may kill a run for lack of memory: resume it
        while int(re.search(r'MemAvailable:\s+(\d+)', open('/proc/meminfo').read()).group(1)) < 5.2e6:
            time.sleep(3 + attempt)
        if attempt == 0:
            env['PIV'] = '8'          # one pivot threshold; a retry uses the full list of krylov.py
        else:
            env.pop('PIV', None)
        subprocess.run([W + 'v/bin/python', '/home/user/rotating_bs_solver/tools/k0_dense/followN.py', run, k, c] + S,
                       stdout=open(W + 'modes/%s.log' % run, 'a'), stderr=subprocess.STDOUT, env=env, cwd=W)
        t = open(W + 'modes/%s.csv' % run).read() if os.path.exists(W + 'modes/%s.csv' % run) else ''
        if 'bs2d_%s.dat' % last in t or any(x in open(W + 'modes/%s.log' % run).read() for x in ('branch lost', 'no eigenvalue')):
            break
        print(run, 'resuming', attempt, flush=True)
    prev = run
