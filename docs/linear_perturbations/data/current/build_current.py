#!/usr/bin/env python3
"""Merge the stored mode tables into current_modes.csv: one adopted value per star, sector and branch.

usage: build_current.py DATA_DIR OUT.csv      (DATA_DIR = quasi_radial_modes/data in the project files)

Nothing is recomputed. Where several stored values exist, the precedence is the one described in the notes
(sec:adopted): undamped sixth-order spectral runs, then damped sixth-order runs, then the older tables, and
older values that a later check showed to be wrong are left out. 'source' names the table of each row."""
import csv, sys, os
D, OUT = sys.argv[1], sys.argv[2]
rows = []
OPEN = 'open_problems_1223/open_problem_modes.csv'


def rd(p):
    with open(os.path.join(D, p)) as f:
        return list(csv.DictReader(l for l in f if not l.startswith('#')))


def put(matter, pot, m, k, eq, branch, w, re, im, src, seg='', note=''):
    rows.append(dict(matter=matter, potential=pot, m=m, k=k, eq_sector=eq, branch=branch, omega='%.6g' % float(w),
                     segment=seg, chi_re='%.6f' % float(re), chi_im='%.6f' % float(im), source=src, note=note))


def cplx(s):
    s = s.strip()
    return (0.0, float(s[:-1])) if s.endswith('i') else (float(s), 0.0)


FUND = 'fundamental'
# ---------------------------------------------------------------- scalar, k = 0
# mini m = 1: high-resolution arclength family (omega is not monotonic: segment u = past M_max)
s3 = [[float(x) for x in l.split()] for l in open(os.path.join(D, 'm1_highres/k0_m1_three_modes.dat')) if l[0] != '#']
for w, a, c1, c2, c3, n2, n3 in s3:
    seg = 'u' if a > 0.041378 else ''
    for c, b in ((c1, FUND), (c2 if n2 == 0 else c3 if n3 == 0 else float('nan'), 'overtone')):  # n2, n3 = theta nodes of columns 4, 5
        if c == c:
            put('scalar', 'mini', 1, 0, 1, b, w, max(c, 0) ** .5, max(-c, 0) ** .5, 'm1_highres/k0_m1_three_modes.dat',
                seg, 'A_max=%.6f' % a)
re_ = rd('retrace_1221/retrace_modes.csv')
new = [r for r in rd(OPEN) if r['status'] == 'ok']      # undamped sixth-order traces of 23 December
q6 = {(r['m'], '%.4f' % float(r['omega'])) for r in new if r['potential'] == 'quartic' and r['k'] == '0'}
# mini m = 2..6: dense families of 24 December, replacing the re-trace, the 23 December trace and the older tables
for r in rd('k0_dense_1224/k0_mini_dense.csv'):
    q = float(r['chi2'])
    put('scalar', 'mini', r['m'], 0, 1, FUND, r['omega'], max(q, 0) ** .5, max(-q, 0) ** .5, 'k0_dense_1224/k0_mini_dense.csv',
        'u' if q < 0 else '', 'phi_max=%.6f' % float(r['phi_max']))
# quartic and solitonic m = 1: dense families of 24 December, replacing the older tables below
for r in rd('k0_dense_1224/k0_m1_dense.csv'):
    q = float(r['chi2'])
    put('scalar', r['potential'], 1, 0, 1, FUND, r['omega'], max(q, 0) ** .5, max(-q, 0) ** .5 if q < 0 else r['chi_im'], 'k0_dense_1224/k0_m1_dense.csv',
        'u' if q < 0 else '', 'phi_max=%.6f' % float(r['phi_max']))
for r in rd('k0_branches.csv'):
    if r['kind'] == FUND and r['chi_re'] and r['family'][:4] in ('mini', 'quar'):
        m, w = int(r['m']), float(r['omega'])
        if r['family'][:4] == 'mini' or m == 1:
            continue                                    # superseded by the dense families
        if r['family'][:4] == 'quar' and (('%d' % m, '%.4f' % w) in q6 or (w < 0.76 and any(x[0] == '%d' % m for x in q6))):
            continue                                    # fourth order; replaced by the sixth-order trace below
        put('scalar', 'mini' if r['family'][:4] == 'mini' else 'quartic', m, 0, 1, FUND, w,
            abs(float(r['chi_re'])), abs(float(r['chi_im'])) if float(r['chi2']) < 0 else r['chi_im'], 'k0_branches.csv')
    # kind 'growing' (oscillatory k = 0) is left out: residual gauge modes, notes sec:osc
for r in new:
    if r['potential'] == 'quartic' and r['k'] == '0' and r['m'] != '1':
        put('scalar', 'quartic', r['m'], 0, 1, FUND, r['omega'], r['chi_re'], 0. if float(r['chi_re']) > 0 else r['chi_im'], OPEN)
# solitonic
for r in rd('solitonic_campaign_modes.csv'):
    m, k, w = int(r['m']), int(r['k']), float(r['omega'])
    n = r['confirmed'] or ''
    if r['kind'] == 'fundamental_v3':
        bad = 'indicative' in n or 'unresolved' in n
        put('scalar', 'solitonic', m, 0, 1, FUND + ('_indicative' if bad else ''), w, r['chi_re'], r['chi_im'],
            'solitonic_campaign_modes.csv', note=n)
    if r['kind'] == 'bar_v3' and 'NOT converged' not in n and m <= 2:                     # m >= 3: scans of 23 December below
        put('scalar', 'solitonic', m, 2, 1, 'bar' + ('_tentative' if 'tentative' in n else ''), w, r['chi_re'],
            r['chi_im'], 'solitonic_campaign_modes.csv', note=n)
    # kind k2_compact_v3 (compact m = 1, k = 2) is left out: boundary artefacts (weak) and gauge modes (strong), notes sec:solitonic
for r in rd('solitonic_1223_k2.csv'):                   # truncated angular basis; replaces every older k = 2 value for m >= 3
    if r['adopted'] == '1' and r['branch'] != 'positive' and (int(r['m']) > 2 or (r['m'], r['omega']) == ('2', '0.20')):
        moves = float(r['spread'] or (1 if float(r['omega']) < .5 and int(r['m']) > 3 else 0)) > .2
        put('scalar', 'solitonic', r['m'], 2, 1, r['branch'] + ('_tentative' if moves else ''), r['omega'], r['chi_re'], r['chi_im'],
            'solitonic_1223_k2.csv', note='Im chi changes by %s between angular grids' % (r['spread'] or 'more than 0.2') if moves else '')
far = [r for r in rd('solitonic_1224_far.csv') if (r['m'], r['omega']) != ('2', '0.16')]      # distant outer boundary: replaces the R = 30 rates
stars = {(r['m'], float(r['omega'])) for r in far}
rows = [q for q in rows if not (q['potential'] == 'solitonic' and str(q['k']) == '2' and ((str(q['m']), float(q['omega'])) in stars or q['branch'].startswith('bar2')))]
for r in far:
    put('scalar', 'solitonic', r['m'], 2, 1, 'bar', r['omega'], r['chi_re'], r['chi_im'], 'solitonic_1224_far.csv', note='R=%s' % r['R'])
low = [r for r in rd('solitonic_1227_m1/adopted.csv')]     # low omega, accepted by energy sign and flux; keeps the small rates in full
bar = {(r['m'], float(r['omega'])) for r in low if r['note'].startswith('bar')}
rows = [q for q in rows if not (q['potential'] == 'solitonic' and str(q['k']) == '2' and q['branch'].startswith('bar') and (str(q['m']), float(q['omega'])) in bar)]
for r in low:
    b = 'bar' if r['note'].startswith('bar') else 'slow_second' if r['note'].startswith('second') else 'slow' if r['m'] == '1' else 'untracked_b' if any(q['branch'] == 'untracked' and q['source'].startswith('solitonic_1227') and (str(q['m']), float(q['omega'])) == (r['m'], float(r['omega'])) for q in rows) else 'untracked'
    put('scalar', 'solitonic', r['m'], r['k'], 1, b, r['omega'], r['chi_re'], r['chi_im'], 'solitonic_1227_m1/adopted.csv', note='flux rate ' + r['im_from_flux'])
    rows[-1]['chi_im'] = r['chi_im']
for r in rd('solitonic_1223_k0_candidates.csv'):        # CSD3 ladder, m = 2 past the light ring
    if 'fundamental' in r['class'] and float(r['omega']) < .21:
        put('scalar', 'solitonic', r['m'], 0, 1, FUND, r['omega'], r['chi_re'], r['chi_im'], 'solitonic_1223_k0_candidates.csv')
for r in rd('solitonic_1223_k0_ladder.csv'):            # CSD3 ladder, m = 3, 4 past the light ring
    if r['chi_re']:
        put('scalar', 'solitonic', r['m'], 0, 1, FUND, r['omega'], r['chi_re'], r['chi_im'] or 0., 'solitonic_1223_k0_ladder.csv',
            note='+-%s; %s' % (r['unc'], r['status']))
ladder = {(str(q['m']), q['omega']) for q in rows if '1223_k0' in q['source']}
rows = [q for q in rows if not (q['branch'] == FUND + '_indicative' and (str(q['m']), q['omega']) in ladder)]
for r in rd('open_problems_1223/scan_modes.csv'):       # sector searches at single stars
    if r['status'] == 'ok':
        put(r['matter'], r['potential'], r['m'], r['k'], 1, 'scan%d' % (1 + sum(q['matter'] == r['matter'] and q['potential'] == r['potential']
            and str(q['m']) == r['m'] and str(q['k']) == r['k'] and q['branch'].startswith('scan') for q in rows)), r['omega'], r['chi_re'], r['chi_im'],
            'open_problems_1223/scan_modes.csv')
put('scalar', 'solitonic', 1, 0, 1, FUND, .2, .055397, -.000201, 'k0_branches.csv', note='damped')
put('scalar', 'solitonic', 1, 0, 1, FUND, .3016, .10390, -.00077, 'audit_1220/audit_modes.csv', note='converged ladder')
for r in rd('audit_1220/audit_modes.csv'):
    if r['family'] != 'solitonic' or not r['chi_re'] or r['m'] != '1':
        continue
    w = float(r['omega'])
    if r['k'] == '0' and (w < .18) and 'fundamental' in r['verdict'] + '' or 'unstable branch' in r['verdict']:
        put('scalar', 'solitonic', 1, 0, 1, FUND, w, r['chi_re'], r['chi_im'], 'audit_1220/audit_modes.csv',
            'u' if 'unstable branch' in r['verdict'] else '', 'damped')
    if r['k'] == '2' and float(r['chi_im']) > 1e-3:
        put('scalar', 'solitonic', 1, 2, 1, 'bar', w, r['chi_re'], r['chi_im'], 'audit_1220/audit_modes.csv')
# ---------------------------------------------------------------- scalar, k != 0
# dense branches of 24 December; they replace every older value of the same m and k
KD, KD29 = 'k_dense_1224/mini_k_branches.csv', 'k_dense_1229/mini_k_dense.csv'      # 24 December: k = 2 and m = 5; 29 December: the other sectors
dense = [dict(r, src=KD) for r in rd(KD)] + [dict(r, src=KD29) for r in rd(KD29)]
DENSE = {(r['m'], r['k']) for r in dense} | {('1', '1'), ('1', '2')}
KM1 = 'm1_highres/k_m1_fundamentals.csv'               # mini m = 1, k = 1-4 along the spiral (s = position in the family; M_max at s = 34.81, smallest omega at 68)
for r in rd(KM1):
    s = float(r['s'])
    if r['flag'] != 'drop':
        put('scalar', 'mini', 1, r['k'], 1, {'1': 'main', '2': 'bar1', '3': 'a', '4': 'a'}[r['k']] + ('_past_min' if s > 68 else ''), r['omega'], r['re_chi'], r['im_chi'], KM1,
            'u' if s > 34.81 else '', 'phi_max=%.6f' % float(r['phi_max']) + (' grid-sensitive' if 'sensitive' in r['flag'] else ''))
for r in dense:
    put('scalar', 'mini', r['m'], r['k'], 1, r['branch'], r['omega'], r['chi_re'], r['chi_im'], r['src'], note='phi_max=%.6f' % float(r['phi_max']))
for r in rd('k2_branches.csv'):
    if r['potential'] == 'mini' and (r['m'], '2') in DENSE:
        continue
    put('scalar', 'mini' if r['potential'] == 'mini' else 'quartic', r['m'], 2, 1, 'bar' + r['branch'], r['omega'],
        r['re_chi'], r['im_chi'], 'k2_branches.csv')
for r in rd('kscan_mini.csv'):
    if (r['m'], r['k']) in DENSE:
        continue
    put('scalar', 'mini', r['m'], r['k'], 1, 'main', r['omega'], r['re_chi'], r['im_chi'], 'kscan_mini.csv')
old = {(str(r['m']), str(r['k']), '%.4f' % float(r['omega'])) for r in rows if r['potential'] == 'mini' and str(r['k']) != '0'}
for r in new:
    if r['potential'] == 'mini' and r['k'] != '0' and (r['m'], r['k']) not in DENSE and (r['branch'] == 'second' or (r['m'], r['k'], '%.4f' % float(r['omega'])) not in old):
        b = 'bar2' if r['branch'] == 'second' else 'bar1' if r['k'] == '2' else 'main'
        put('scalar', 'mini', r['m'], r['k'], 1, b, r['omega'], r['chi_re'], r['chi_im'], OPEN)
# ---------------------------------------------------------------- Proca
A = 'audit_1220/audit_modes.csv'
E = 'notes sec:evening (R=30 b=3.5-4.5)'
for w, c in ((.90, '0.035279'), (.85, '0.047337'), (.80, '0.055143'), (.75, '0.058406'), (.70, '0.05624')):
    put('proca', '', 1, 0, 1, FUND, w, c, 0, 'proca/proca_modes.csv' if w != .70 else 'resolution/ (Richardson)')
for w, c, s in ((.65, '0.048521', ''), (.62, '0.040775', ''), (.60, '0.034051', ''), (.58, '0.025697', ''), (.57, '0.020573', ''),
                (.56, '0.014323', ''), (.555, '0.010205', ''), (.55018, '0.003660', ''), (.54334, '0.010498i', 'u'),
                (.53692, '0.013851i', 'u')):
    put('proca', '', 1, 0, 1, FUND, w, *cplx(c), E, s)
seen = set()
for r in rd('proca/proca_modes.csv'):
    m, w, st = int(r['m']), float(r['omega']), r['status']
    if r['k'] != '0' or m == 1 or r['chi_re'] == 'nan' or 'SPURIOUS' in st or 'NOT' in st or 'contaminated' in st:
        continue
    # notes sec:proca: for m >= 4 the older table followed the nodeless mode above the fundamental
    b = 'nodeless' if m >= 4 or 'second clean' in st else FUND
    put('proca', '', m, 0, 1, b, w, r['chi_re'], r['chi_im'], 'proca/proca_modes.csv',
        note='indicative' if 'indicative' in st else '')
for r in new:
    if r['matter'] == 'proca' and r['branch'] == FUND and (r['m'] in '456' or (r['m'] == '2' and float(r['omega']) < .52)):
        put('proca', '', r['m'], 0, 1, FUND, r['omega'], r['chi_re'], 0., OPEN)
for r in rd('proca/proca_ksector_branches.csv'):
    if (r['m'], r['k'], r['omega']) == ('2', '2', '0.50'):
        continue                                        # branch switch; see the audit value below
    ok = r['status'] == 'C'
    put('proca', '', r['m'], r['k'], 1, r['branch'] + ('' if ok else '_unconverged'), r['omega'], r['re_chi'], r['im_chi'],
        'proca/proca_ksector_branches.csv')
put('proca', '', 2, 2, 1, 'bar', .50, -.3076, .0337, A, note='damping .3: -0.3044+0.0375i')
# ---------------------------------------------------------------- Dirac
ret = {(r['m'], '%.4f' % float(r['omega'])): r['chi_new'] for r in re_ if r['family'] == 'dirac'}
aud = {(r['m'], '%.4f' % float(r['omega'])): r for r in rd(A)
       if r['family'] == 'dirac' and r['k'] == '0' and r['ord'] == '6' and r['Ns'] and r['chi_re']}
fund = {}
for r in rd('dirac/dirac_modes.csv'):
    key = (r['m'], '%.4f' % float(r['omega']))
    if r['k'] == '2':
        put('dirac', '', r['m'], 2, 1, 'bar', r['omega'], r['chi_re'], r['chi_im'], 'dirac/dirac_modes.csv')
    else:
        fund[key] = (float(r['chi_re']), 0.0 if abs(float(r['chi_re'])) > 1e-4 else float(r['chi_im']), 'dirac/dirac_modes.csv')
for key in list(fund):
    m, w = key[0], float(key[1])
    if (m == '1/2' and w < .815) or (m == '3/2' and w < .705):
        del fund[key]                                   # fourth order: 1-40% off near M_max; replaced below
    elif m in ('5/2', '7/2') and w > .59 and key in aud:
        fund[key] = (float(aud[key]['chi_re']), 0.0, A)
fund[('9/2', '0.6500')] = (.02055, 0.0, 'resolution/ (Richardson)')
for key, c in ret.items():
    fund[key] = cplx(c) + ('retrace_1221/retrace_modes.csv',)
for r in new:
    if r['matter'] == 'dirac' and r['k'] == '0':
        fund.setdefault((r['m'], '%.4f' % float(r['omega'])), (float(r['chi_re']), 0.0, OPEN))
have2 = {(r['m'], r['omega']) for r in rows if r['matter'] == 'dirac' and r['k'] == 2}
for r in new:
    if r['matter'] == 'dirac' and r['k'] == '2' and (r['m'], '%.6g' % float(r['omega'])) not in have2:
        put('dirac', '', r['m'], 2, 1, 'bar', r['omega'], r['chi_re'], r['chi_im'], OPEN)
MMAX = {'1/2': .7942, '3/2': .6180}
for (m, w), (a, b, s) in fund.items():
    put('dirac', '', m, 0, 1, FUND, w, a, b, s, 'u' if float(w) < MMAX.get(m, 0) else '')
# ---------------------------------------------------------------- dipolar
fix = {'%.4f' % float(r['omega'].split()[0]): r['chi_new'] for r in re_
       if r['family'] == 'dipolar_dirac' and r['m'] == '1/2' and 'lobe' not in r['omega']}
MM = dict(m0=.8349, m1=.7925, pr0=.8331, pr1=.7589, di1=.8040, di3=.7655)
for r in rd('dipolar/dipolar_modes.csv'):
    f, w, b = r['family'], float(r['omega']), r['branch']
    a, c = float(r['chi_re']), float(r['chi_im'])
    if b == FUND:
        if f == 'di1' and ('%.4f' % w in fix or w < .815):
            continue
        if f == 'm0' and w == .9 and r['Ns'] == '120' or f == 'm1' and w == .8 and r['Ns'] == '120':
            continue                                    # coarser duplicate
        if w < MM[f]:
            a = 0.0
        elif abs(c) < 1e-3:
            c = 0.0
    elif b == 'k1' and f == 'pr1':
        continue                                        # split translation mode
    put('dipolar ' + r['matter'], '', r['m'], r['k'], r['eq_sector'], b, w, a, c, 'dipolar/dipolar_modes.csv',
        'u' if w < MM[f] else '')
put('dipolar proca', '', 0, 0, -1, 'lobe_exchange', .90, .028827, .013212, 'notes sec:h_dipolar (Lorenz cure)')
for w, c in fix.items():
    put('dipolar dirac', '', '1/2', 0, 1, FUND, w, *cplx(c), 'retrace_1221/retrace_modes.csv', 'u' if float(w) < .8040 else '')

uniq, have = [], set()
for r in rows:                                          # the dipolar table repeats two rows
    t = tuple(str(v) for v in r.values())
    if t not in have:
        have.add(t)
        uniq.append(r)
rows = uniq
# solitonic m = 1, k = 0: the dense family replaces the damped runs, except next to M_max where it has a gap; those are indicative
rows = [q for q in rows if not (q['potential'] == 'solitonic' and str(q['m']) == '1' and str(q['k']) == '0' and 'k0_dense' not in q['source']
                                and (q['segment'] == 'u' or float(q['omega']) > .1536))]
for q in rows:
    if q['potential'] == 'solitonic' and str(q['m']) == '1' and str(q['k']) == '0' and 'k0_dense' not in q['source']:
        q['branch'] = FUND + '_indicative'
# solitonic m = 1-4, k != 0: dense branches of 29 December, replacing the older values of the same sector inside their range of omega
KS = 'k_dense_1229/solitonic_k_dense.csv'
sol = rd(KS)
lo = {}
for r in sol:
    lo[r['m'], r['k']] = min(float(r['omega']), lo.get((r['m'], r['k']), 9.))
rows = [q for q in rows if not (q['potential'] == 'solitonic' and str(q['k']) != '0' and float(q['omega']) >= lo.get((str(q['m']), str(q['k'])), 9.) and
                                (q['branch'].startswith('bar') or q['branch'] == 'scan1'))]
for r in sol:
    put('scalar', 'solitonic', r['m'], r['k'], 1, 'slow' if r['branch'] == 'slow' else 'bar' if r['k'] == '2' else 'main', r['omega'], r['chi_re'], r['chi_im'], KS)
# Proca m = 1 and Dirac m = 1/2, k = 0: dense families of 25 December, replacing the older values
KPD = 'k0_dense_1225_proca_dirac/k0_proca_dirac_dense.csv'
rows = [q for q in rows if not (str(q['k']) == '0' and (q['matter'], str(q['m'])) in (('proca', '1'), ('dirac', '1/2')))]
for r in rd(KPD):
    q, (mat, m) = float(r['chi2']), {'proca_m1': ('proca', 1), 'dirac_m1half': ('dirac', '1/2')}[r['family']]
    put(mat, '', m, 0, 1, FUND, r['omega'], max(q, 0) ** .5, max(-q, 0) ** .5, KPD, 'u' if q < 0 else '', 'phi_max=%.6f' % float(r['phi_max']))
# Proca m = 2, k = 0, 1, 2: dense families of 25 December, replacing the older values (the old star labelled 0.80 has omega = 0.8136)
KP2 = 'k_dense_1225_proca_m2/proca_m2_dense.csv'
rows = [q for q in rows if not (q['matter'] == 'proca' and str(q['m']) == '2' and str(q['k']) in '012')]
for r in rd(KP2):
    k = int(r['k'])
    put('proca', '', 2, k, 1, (FUND, 'a', 'bar')[k], r['omega'], r['chi_re'], r['chi_im'] if k else 0., KP2, '', 'phi_max=%.6f' % float(r['phi_max']))
# Proca m = 3-6: dense families of 26 December (k = 0 to m + 2), replacing every older value except the second ('nodeless') k = 0 mode
KP3 = 'k_dense_1226_proca_m3to6/proca_m3to6_dense.csv'
rows = [q for q in rows if not (q['matter'] == 'proca' and str(q['m']) in '3456' and q['branch'] != 'nodeless')]
for r in rd(KP3):
    k = int(r['k'])
    br = {'k0': FUND, 'k2a': 'bar1', 'k2b': 'bar2'}.get(r['branch'], 'a')
    put('proca', '', int(r['m']), k, 1, br, r['omega'], r['chi_re'], r['chi_im'] if k else 0., KP3, '', 'phi_max=%.6f' % float(r['phi_max']))
# quartic m = 1-6, lambda = 100: dense families of 27 December (k = 0 to m + 2), replacing every older value except the m = 1 fundamental
KQ = 'k_dense_1227_quartic/quartic_dense.csv'
rows = [q for q in rows if not (q['potential'] == 'quartic' and (str(q['m']) != '1' or str(q['k']) != '0'))]
wmin = {}
for r in rd(KQ):
    w, s = min(wmin.get(r['m'], (9., 0)), (float(r['omega']), int(r['star'])))
    wmin[r['m']] = (w, s)
for r in rd(KQ):
    k = int(r['k'])
    br = {'k0': FUND, 'k2a': 'bar1', 'k2b': 'bar2', 'k2': 'bar', 'k3a': 'a', 'k3b': 'b', 'k4b': 'b'}.get(r['branch'], 'a')
    past = r['m'] in '12' and int(r['star']) > wmin[r['m']][1]              # past omega_min
    c2 = float(r['chi2']) if k == 0 else 0.
    put('scalar', 'quartic', int(r['m']), k, 1, br + ('_past_min' if past else ''), r['omega'], max(c2, 0) ** .5 if k == 0 else r['chi_re'],
        max(-c2, 0) ** .5 if k == 0 else r['chi_im'], KQ, 'u' if past or c2 < 0 else '', 'star %s' % r['star'])
# Dirac m = 3/2-11/2: dense families of 26-27 December (k = 0 to l + 3), replacing every older value
KD3 = 'k_dense_1226_dirac/dirac_dense.csv'
rows = [q for q in rows if not (q['matter'] == 'dirac' and str(q['m']) != '1/2')]
for r in rd(KD3):
    k = int(r['k'])
    br = {'k0': FUND, 'k2a': 'bar1', 'k2b': 'bar2', 'k2': 'bar'}.get(r['branch'], 'a')
    past = r['m'] == '3/2' and float(r['s']) > 72             # past omega_min
    put('dirac', '', r['m'], k, 1, br + ('_past_min' if past else ''), r['omega'], r['chi_re'], r['chi_im'] if k or r['chi_re'] == '0' else 0., KD3, 'u' if past else '',
        'phi_max=%.6f' % float(r['phi_max']))
# Proca m = 1, k = 2: modes that grow by gravitational-wave emission (26 December). Rates below 1e-9 are unresolved here; see im_flux in the source table
KP1 = 'proca_m1_slow_modes_1228/proca_m1_slow_modes.csv'
for r in rd(KP1):
    if r['status'] == 'adopted':
        put('proca', '', 1, 2, 1, 'gw_driven' + ('2' if r['branch'] == 'k2_second' else ''), r['omega'], r['chi_re'], r['rate'], KP1)
        rows[-1].update(chi_re='%.5g' % float(r['chi_re']), chi_im='%.4g' % float(r['rate']))      # rates down to 1e-23
# past the mass maximum only the December 26 runs exist (reflecting outer boundary, rates are orders of magnitude)
KP0 = 'proca_m1_slow_modes_1226/proca_m1_slow_modes.csv'
seen = set()
for r in rd(KP0):
    if r['source'] == 'trace' and float(r['omega']) < .5465 and (r['branch'], r['omega'][:8]) not in seen:
        seen.add((r['branch'], r['omega'][:8]))
        put('proca', '', 1, 2, 1, 'gw_driven' + ('2' if r['branch'] == 'k2_second' else '') + '_unconverged', r['omega'], r['chi_re'], r['chi_im'], KP0)
# weak-field stars of 26 December (scalar m = 1-5, Dirac 1/2-11/2, Proca 2-6 at omega > 0.95): new solutions only, as their own branch
WF = 'weak_field_1226/weak_field_points.csv'
for r in rd(WF):
    l, k, w = int(r['l']), int(r['k']), float(r['omega'])
    if r['source'] == 'new' and (k > 0 or r['matter'] == 'dirac' and l):
        sg = -1 if r['matter'] == 'dirac' and k else 1      # that table uses the sign convention of the scalar stars
        put(r['matter'], 'mini' if r['matter'] == 'scalar' else '', {'scalar': l, 'proca': l + 1, 'dirac': '%d/2' % (2 * l + 1)}[r['matter']], k, 1,
            'weak_field' if k else FUND, w, sg * float(r['re']) * (1 - w), float(r['im']) * (1 - w) if k else 0., WF)
with open(OUT, 'w', newline='') as f:
    f.write('# Adopted oscillation frequencies, one per star, sector and branch. Built by build_current.py from the tables in '
            'this folder; nothing recomputed.\n# Convention exp(i(k phi - chi t)) relative to the background phase; Im chi > 0 grows. '
            'segment u: past the mass maximum. mu = 1, kappa = 8 pi.\n')
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
dup = {}
for r in rows:
    k = tuple(r[x] for x in ('matter', 'potential', 'm', 'k', 'eq_sector', 'branch', 'omega', 'segment'))
    k = tuple(map(str, k))
    dup.setdefault(k, []).append(r)
print(len(rows), 'rows; duplicates:', [(k, [x['chi_re'] + '+' + x['chi_im'] for x in v]) for k, v in dup.items() if len(v) > 1 and k[1] + k[2] != 'mini1'])
