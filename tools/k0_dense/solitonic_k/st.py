"""Trace a k != 0 mode of a solitonic family with radiating matter (trackR.py) through frequency zones, each on its own grid.
usage: st.py FAMILY.json NAME K CHI0 OMEGA0 up|dn [STEP]    FAMILY.json: {segment: [[omega, file], ...]} in family order"""
import csv, fcntl, json, os, subprocess, sys, time
fam, name, K, c, w0, way = sys.argv[1], sys.argv[2], int(sys.argv[3]), complex(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
st = int(sys.argv[7]) if len(sys.argv) > 7 else 3
J = json.load(open(fam)); LM = int(os.environ.get('LMADD', '0'))
S = {f: w for L in J.values() for w, f in L}
S = sorted(((w, f) for f, w in S.items() if not ('past' in f)), reverse=(way == 'dn'))
WMIN = float(os.environ.get('WMIN', '.45'))
S = [s for s in S if s[0] > WMIN and (s[0] >= w0 - 1e-6 if way == 'up' else s[0] <= w0 + 1e-6)]
# lower edge of the zone, R, b, Ns, LMAX, extra environment
Z = [(.9845, 600, 4, 100, 14, {}), (.957, 220, 3.5, 90, 14, {}), (.885, 100, 3, 90, 16, {}), (.72, 60, 3, 90, 18, {}), (.57, 60, 3, 100, 22, {}), (.0, 150, 1, 130, 34, {'RLIN': '30', 'RPOW': '4'})]
ZT = float(os.environ.get('ZT', '.57'))                # top of the distant-boundary zone
Z[4] = (ZT,) + Z[4][1:]; Z[3] = (max(Z[3][0], ZT),) + Z[3][1:]
zone = lambda w: next(i for i, z in enumerate(Z) if w >= z[0])
groups = []
m = int(fam[-6])
last = -9
for i, (w, f) in enumerate(S):
    if m == 1 and w > .9845 or m > 1 and .8 < w < .94 and i % 2 == 0 or i % st == 0:
        if not groups or zone(w) != groups[-1][0]:
            groups.append((zone(w), []))
        groups[-1][1].append(f)
for g, (z, F) in enumerate(groups):
    lo, R, b, Ns, L, ex = Z[z]
    fn = 'modes/%s_%s%d.csv' % (name, way, z)
    if g:
        F = [groups[g - 1][1][-1]] + F                # overlap star: checks the grids against each other
    L = max((14, 14, 16, 20, 28, 34)[z], m + K + (14, 14, 16, 20, 28, 30)[z]) + LM
    L = min(L, 34) if z == 4 else L                       # memory; costs 1-2% at large m + k
    #      # low LMAX gives wrong rates at compact stars although gv is small
    env = dict(os.environ, K=str(K), NS=str(Ns), NTH=str(L // 2 + 4), LMAX=str(L), RMAX=str(R), BSTR=str(b), NK='16', NK0='50', OUTDIR='modes', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', **ex)
    read = lambda f: list(csv.DictReader(open(f))) if os.path.exists(f) else []
    for attempt in range(12):                                   # at most two compact zones at a time (4-7 GB each); continued if killed for memory
        have = read(fn)
        if not all(any(r['background'].endswith(f[-24:]) for f in F) for r in have):
            have = []                                           # other set of stars: start again
        if len(have) >= len(F):
            break
        n = max(len(have) - 1, 0)
        c1 = complex(float(have[-1]['chi_re']), float(have[-1]['chi_im'])) if have else c
        tmp = fn[:-4] + '_part'
        lock = None
        while z >= 4 and lock is None:
            for q in ('/tmp/st_heavy', '/tmp/st_heavy2'):
                lock = open(q, 'w')
                try:
                    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    if int(next(l for l in open('/proc/meminfo') if 'MemAvail' in l).split()[1]) > (6.5e6 if q == '/tmp/st_heavy' else 9.5e6):
                        break
                except OSError:
                    pass
                lock.close(); lock = None
            if lock is None:
                time.sleep(4)
        p = subprocess.run([sys.executable, '/home/user/rotating_bs_solver/tools/k0_dense/trackR.py', tmp[6:], str(c1).strip('()')] + F[n:], env=env, stdout=open(fn[:-4] + '.log', 'a'), stderr=subprocess.STDOUT)
        if lock:
            lock.close()
        new = open(tmp + '.csv').read().split('\n', 1) if os.path.exists(tmp + '.csv') else ['', '']
        new += [''] * (2 - len(new))
        if have and len(new) > 1:
            new[1] = new[1].split('\n', 1)[-1] if new[1].count('\n') else ''      # first star repeated
        if have:
            open(fn, 'a').write(new[1])
        elif len(new) > 1 and new[1]:
            open(fn, 'w').write('\n'.join(new))
        if os.path.exists(tmp + '.csv'):
            os.remove(tmp + '.csv')
        if p.returncode != -9:
            break
        time.sleep(30)
    T = list(csv.DictReader(open(fn)))
    if len(T) < len(F):
        print(name, way, 'stops in zone', z, 'after', len(T), 'of', len(F), flush=True); break
    if all(float(r['chi_im']) < 1e-4 for r in T[-4:]) or float(T[-1]['chi_im']) < 1e-6:
        print(name, way, 'no growth left in zone', z, flush=True); break
    c = complex(float(T[-1]['chi_re']), float(T[-1]['chi_im']))
print(name, way, 'done', flush=True)
