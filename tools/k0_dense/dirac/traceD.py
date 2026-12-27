"""Trace one Dirac branch along a family, from omega = 0.70 outward in both directions, switching grids with omega.
usage: traceD.py D BRANCH K CHI0 STEP up|dn   (D = 2m = 3,5,..,11; legs seg/DD_up, seg/DD_dn; star 1 of both is omega = 0.70). Runs modes/DD_BRANCH_<grid letter>. Resumable."""
import csv, glob, os, re, subprocess, sys, time
m, br, k, chi, step, way = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6]
W = '/home/user/w/'
l = (m - 1) // 2
LM = 14 + 2 * l + (2 if int(k) >= 4 else 0) + (2 if way == 'dn' else 0)
LMC = LM          # angular functions of the compact grid
h = 1.35 if k == '0' else 1.          # k = 0 needs more radial points
# letter: (omega range, Ns, R, b)
UP = [('u', .69, .89, int(70 * h), 120, 3.5), ('v', .885, .942, int(75 * h), 250, 4), ('w', .937, .9965, 95 if k != '0' else 115, 700, 5)]
DN = [('a', .72, .60, int(70 * h), 60, 3.5), ('b', .605, .50, int(75 * h), 40, 4.5), ('c', .505, .30, int(75 * h), 40, 5.5)]
if m == 3:          # its compact stars have a much steeper centre (b = 4.5 is off by 1% at omega = .52)
    DN = [('a', .72, .62, int(70 * h), 60, 3.5), ('b', .625, .545, int(85 * h), 40, 5.5), ('c', .55, .30, 100 if k != '0' else 120, 40, 6.5 if k != '0' else 7)]
if m >= 7 and k == '0':          # the compact end loses the fundamental (it falls to 0) with fewer functions or weaker clustering
    DN = [('a', .72, .60, 94, 60, 3.5), ('b', .605, .53, 101, 40, 4.5), ('c', .535, .30, 112, 30, 8)]
    LMC = LM
if m == 5:
    DN = [('a', .72, .60, int(70 * h), 60, 3.5), ('b', .605, .50, int(75 * h), 40, 4.5), ('c', .505, .30, int(85 * h), 40, 6)]
wom = lambda f: float(re.search(r' omega=([0-9.eE+-]+)', open(f).readline()).group(1))
prof = lambda: sorted(glob.glob(W + 'seg/D%d_%s/profiles/bs2d_*.dat' % (m, way)))
finished = lambda: any(l.startswith('D%d_%s ' % (m, way)) for l in open(W + 'bg.log'))
while not finished():
    time.sleep(5)
F = [(wom(f), f) for f in prof()]
# one row per omega step, never two stars closer than 1e-5
G = F[::step] + ([F[-1]] if (len(F) - 1) % step else [])
if way == 'up':          # chi changes fast relative to its size near omega = 1: keep every star there
    G = sorted(set(G) | {x for i, x in enumerate(F) if x[0] > .955 and i % (step - 1 or 1) == 0})
prev = None
for L, x, y, Ns, R, b in (UP if way == 'up' else DN):
    S = [f for w, f in G if min(x, y) <= w <= max(x, y)]
    if not S:
        continue
    run = 'D%d_%s_%s' % (m, br, L)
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
    env = dict(os.environ, NTH=os.environ.get('NT', str((LMC if L == 'c' else LM) // 2 + 4)), LMAX=os.environ.get('LM', str(LMC if L == 'c' else LM)), NS=str(Ns), RMAX=str(R), BSTR=str(b), OUTDIR=W + 'modes',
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
