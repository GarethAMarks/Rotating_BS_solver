"""Trace one branch of the quartic family (lambda = 100) in both directions from a known value, changing the grid with omega.
usage: traceQ.py M BRANCH K CHI0 OMEGA0 [up|dn|both] [WMIN] [WMAX]
Stars are fam/qM/profiles/bs2d_NNNNN.dat, numbered from omega = 1 inwards (family.py); output modes/qM_BRANCH_<grid letter>.csv (followN.py format, first column = star
number). Resumable; a run killed for lack of memory is resumed. env STEP: every STEP-th star, twice that for m = 1 whose stars are closer (default 1; above omega .955 at least every second star is kept); TAG, LMADD, NSF: second-grid runs."""
import csv, os, re, subprocess, sys, time
W = os.environ.get('WORK', '/home/user/w/')
HERE = os.path.dirname(os.path.abspath(__file__))
E = os.environ.get
m, br, k, chi, w0 = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), complex(sys.argv[4]), float(sys.argv[5])
way = sys.argv[6] if len(sys.argv) > 6 else 'both'
wmin = float(sys.argv[7]) if len(sys.argv) > 7 else 0.
wmax = float(sys.argv[8]) if len(sys.argv) > 8 else 2.
T = [(int(r['n']), float(r['omega'])) for r in csv.DictReader(open(W + 'fam/q%d/stars.csv' % m))]
imin = min(range(len(T)), key=lambda i: T[i][1])
st = int(E('STEP', '1')) * (2 if m == 1 else 1); add = int(E('LMADD', '0')); nsf = float(E('NSF', '1')); tag = E('TAG', '')
L0 = max(18, m + k + 12) + add
ce = {1: .74, 2: .63}.get(m, .58)          # below this the grid needs strong clustering at the centre
# letter: (omega range before the turning point, Ns, R, b, LMAX)
Z = [('a', .955, 1.01, 130, 700, 5, L0), ('b', .89, .962, 110, 250, 4, L0), ('c', max(.70, ce - .005), .895, 90, 110, 4, L0), ('d', ce - .005, .705, 100, 70, 4.5, L0 + 4), ('e', .48, ce, 120 if m < 4 else 110, 45, 6.5, L0 + 8), ('f', 0., .487, 105, 45, 6.8, L0 + 14)]
if k == 0:
    Z = [('a', .955, 1.01, 150, 900, 5, L0), ('b', .89, .962, 120, 250, 4, L0), ('c', max(.70, ce - .005), .895, 120, 120, 4, L0), ('d', ce - .005, .705, 120, 60, 4.5, L0 + 6), ('e', .48, ce, 130, 45, 7, L0 + 8), ('f', 0., .487, 125, 45, 7, L0 + 14)]


PAST = ('z', 0., 1., 130, 40, 7, L0 + 8)          # weaker clustering gives false growth past the minimum frequency


def zone(i):
    return PAST if i > imin + 2 else next((z for z in Z if z[1] <= T[i][1] < z[2] and z[1] < z[2] - .01), None)


sa = 2 if st > 1 else 1          # between omega = .955 and 1
def stride(w):          # the spectrum of the most compact stars is crowded: small steps there, except where the last stars of m > 3 are very close in omega
    if w > .955:
        return sa
    return min(st, 3) if w < .487 and w > T[imin][1] + .012 else st


keep = [i for i, (n, w) in enumerate(T) if wmin <= w <= wmax and (i % stride(w) == 0 or i in (0, len(T) - 1))]
i0 = min((i for i in keep if i <= imin), key=lambda i: abs(T[i][1] - w0))


def run(z, stars, c0):
    L, a, b, Ns, R, B, LM = z
    name = 'q%d_%s_%s%s' % (m, br, L, tag); fn = W + 'modes/%s.csv' % name; log = W + 'modes/%s.log' % name
    env = dict(os.environ, NS=str(int(Ns * nsf)), RMAX=str(R), BSTR=str(B), LMAX=str(LM), NTH=str(LM // 2 + 4), NK=E('NK', '14'), NK0='40', PIV='8', DISTW='5' if L in 'efz' else '1', OUTDIR=W + 'modes', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    pos = open(log).seek(0, 2) if os.path.exists(log) else 0
    for attempt in range(25):
        while int(re.search(r'MemAvailable:\s+(\d+)', open('/proc/meminfo').read()).group(1)) < (5.3e6 if L in 'efz' else 4.5e6):
            time.sleep(3 + 2 * attempt)
        p = subprocess.run([W + 'v/bin/python', HERE + '/../followN.py', name, str(k), str(c0).strip('()')] + [W + 'fam/q%d/profiles/bs2d_%05d.dat' % (m, T[i][0]) for i in stars],
                           stdout=open(log, 'a'), stderr=subprocess.STDOUT, env=env, cwd=W)
        if p.returncode == 0:
            break
        env.pop('PIV', None)
    t = open(log).read()[pos:]
    R_ = {int(r['background'][-9:-4]): complex(float(r['chi_re']), float(r['chi_im'])) for r in csv.DictReader(open(fn))} if os.path.exists(fn) else {}
    return R_, 'branch lost' in t or 'no eigenvalue' in t


for d in (['up', 'dn'] if way == 'both' else [way]):
    seq = [i for i in keep if (i <= i0 if d == 'up' else i >= i0)]
    if d == 'up':
        seq = seq[::-1]
    c, j = chi, 0
    fresh = -1
    while j < len(seq):
        z = zone(seq[max(j, fresh + 1)]); e = max(j, fresh + 1)
        while e + 1 < len(seq) and zone(seq[e + 1]) == z:
            e += 1
        if z is None:
            break
        res, lost = run(z, seq[j:e + 1], c)
        have = [q for q in range(j, e + 1) if T[seq[q]][0] in res]
        if lost or not have or have[-1] < e:
            print(m, br, d, 'stops in zone', z[0], 'at omega', T[seq[have[-1]]][1] if have else T[seq[j]][1], flush=True); break
        if e + 1 >= len(seq):
            break
        # the next grid solves the last two stars of this one again: a check of the grids, and a start for the extrapolation
        j = max(e - 1, 0) if len(have) > 1 else e; c = res[T[seq[j]][0]]; fresh = e
print(m, br, 'done', flush=True)
