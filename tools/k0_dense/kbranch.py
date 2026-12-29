"""Dense trace of one k != 0 branch along a mini family, on a grid chosen per frequency range; every leg starts from the value next to it.
usage: kbranch.py NAME m k OMEGA0 CHI0 [wmin wmax]     (run in the work directory with ministars.json: {m: [[omega, phi_max, profile], ...]})
output: modes/NAME_<leg>.csv, followL.py format"""
import csv, fcntl, json, os, subprocess, sys, time
name, m, k, w0, c0 = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), complex(sys.argv[5])
wmin, wmax = (float(x) for x in (sys.argv[6:8] or (0, .993)))
S = json.load(open('ministars.json'))[m]
iw = min(range(len(S)), key=lambda i: S[i][0])
S = S[:iw + 1]                                            # up to the minimum frequency
S = [s for i, s in enumerate(S) if (s[0] < .65 and i % 2 == 0) or i % 3 == 0 or i == iw or s[0] > .966]
# leg: omega range, direction, R, b, Ns, LMAX. LMAX = 30 for the compact legs (24 December) and 22-24 (29 December) agree to 0.05%; the lower one is twice as fast
up = max(0, int(m) + k - 8)
LEGS = [('c', .70, .905, 100, 3.5, 100, 22 + up), ('b', .89, .968, 220, 4, 120, 20 + up), ('a', .955, 1, 700, 5, 140, 18 + up), ('d', .595, .715, 70, 3.8, 110, 22 + up),
        ('e', 0, .61, 50, 4.8, 150, 22) if m == '2' else ('e', 0, .61, 70, 4.3, 115, 24 + up)]
known = [(w0, c0)]
busy = open('/tmp/kbranch_' + name, 'w')
try:
    fcntl.flock(busy, fcntl.LOCK_EX | fcntl.LOCK_NB)      # another worker has this branch
except OSError:
    sys.exit(0)


def slot(n=2):
    """at most n compact legs at a time (4-6 GB each)"""
    while True:
        for i in range(n):
            f = open('/tmp/kbranch_slot%d' % i, 'w')
            try:
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                return f
            except OSError:
                f.close()
        time.sleep(5)


def load(fn):
    if os.path.exists(fn):
        known.extend((float(r['omega']), complex(float(r['chi_re']), float(r['chi_im']))) for r in csv.DictReader(open(fn)))


def run(tag, stars, R, b, Ns, L):
    stars = [s for s in stars if wmin <= s[0] <= wmax]
    if not stars:
        return
    fn = 'modes/%s_%s.csv' % (name, tag)
    if os.path.exists(fn) and sum(1 for _ in open(fn)) >= len(stars):      # finished earlier
        return load(fn)
    load(fn)
    lock = slot() if tag == 'e' else None
    c = min(known, key=lambda x: abs(x[0] - stars[0][0]))
    if abs(c[0] - stars[0][0]) > .012:
        print(name, tag, 'no start value near', stars[0][0], flush=True)
        return
    e = dict(os.environ, OUTDIR='modes', NS=str(Ns), NTH=str(L // 2 + 4), LMAX=str(L), RMAX=str(R), BSTR=str(b), NK='16', NK0='40', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    # near omega = 1 the frequency scales as a power of 1 - omega: rescale the start value
    g = c[1] * ((1 - stars[0][0]) / (1 - c[0])) ** 1.2 if stars[0][0] > .85 else c[1]
    subprocess.call([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'followL.py'), name + '_' + tag, str(k), str(g).strip('()')]
                    + ['seg/' + s[2] for s in stars], env=e, stdout=open('modes/%s_%s.log' % (name, tag), 'a'), stderr=subprocess.STDOUT)
    load(fn)


for t, a, z, R, b, Ns, L in sorted(LEGS, key=lambda l: 0 if l[1] <= w0 <= l[2] else 1):
    T = [s for s in S if a <= s[0] <= z]
    if not T:
        continue
    if a <= w0 <= z and len(known) == 1:
        run(t + 'u', [s for s in reversed(T) if s[0] >= w0 - 1e-6], R, b, Ns, L)
        run(t + 'd', [s for s in T if s[0] <= w0 + .003], R, b, Ns, L)
    elif a > w0:
        run(t, T[::-1], R, b, Ns, L)
    else:
        run(t, T, R, b, Ns, L)
print(name, 'done', flush=True)
