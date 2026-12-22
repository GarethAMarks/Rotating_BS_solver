"""Late-spiral (omega >~ .71 on the down leg, toward and past M_min) values of the mini m=1 k=0 fundamental and first overtone.

Sources (all undamped, ord 6, Nth 12, b 6):
  fundamental: R25 maps zk25_<p>_Ns{160,200}.npz (finer centre) where present, else R40 runs m1hr/modes/down_<p>_Ns*_p6u.txt.
               6th-order Richardson in chi^2; err = |chi2_inf - chi2_200|; kept if err/|chi2| < 1e-2.
  overtone:    105 from the R40 gsrc lane S9 (Ns200); 107-119 odd from the l=1-content tracker V1 (R40, out/*_otV1.npz);
               near M_min (116-127) from the structure maps zmap_* (R40) and zk25_* (R25), picked in each map by continuity
               (closest to a reference curve) among star-localised (inner fraction > .5), l=1-dominated (f1 > .8), clean (gv < 2e-3) modes
               with |chi| > .005 (excludes the trivial near-zero mode, |chi| ~ .001-.003, which moves with R). value = R25 Ns200 if available, else R40 Ns200;
               err = spread between the two R25 maps when both exist, else over all maps. Kept if err < 0.5 |chi2| + 3e-5, and past M_min only where the fundamental also converges.
usage: build_late.py out.csv
"""
import sys, re, os, glob
import numpy as np
import pandas as pd
sys.path.insert(0, '/home/user/work/m1ot')
from classify_map import lcontent_a, inner_fraction

M1OT = '/home/user/work/m1ot'
MODES = '/home/user/work/m1hr/modes'
CSV = '/mnt/project-files/quasi_radial_modes/data/m1_highres/k0_m1_highres.csv'
RF = 1.0 / ((200 / 160) ** 6 - 1)


def fund_from_map(fn):
    L = lcontent_a(fn, extra=True); F = inner_fraction(fn)
    c = [x[0] for x, fi in zip(L, F) if abs(x[0].real) < 1e-6 and x[0].imag > .06 and x[1] < 1e-3 and fi > .5]
    return max(abs(z.imag) for z in c) if c else None


def fund_from_txt(fn):
    c = []
    for l in open(fn):
        r = re.search(r'chi ([+-][\d.]+) ([+-][\d.]+)i gv ([\d.e+-]+)', l)
        if r and abs(float(r[1])) < 1e-6 and float(r[2]) > .06 and float(r[3]) < 1e-3: c.append(float(r[2]))
    return max(c) if c else None


def ot_cands(fn, l1min=.8, fimin=.5, gvmax=2e-3):
    L = lcontent_a(fn, extra=True); F = inner_fraction(fn); out = []
    for (c, g, f, rn, rp), fi in zip(L, F):
        pure = abs(c.imag) < .05 * abs(c.real) or abs(c.real) < 1e-6
        if pure and fi > fimin and f[0] > l1min and g < gvmax and abs(c) > .005: out.append((c * c).real)
    return out


REF = {116: 1.75e-3, 117: 1.35e-3, 118: 1.0e-3, 119: 5.5e-4, 120: 3.0e-4, 121: 1.0e-4, 122: -1.0e-4, 123: -3.0e-4,
       124: -4.6e-4, 125: -6.5e-4, 126: -8e-4, 127: -9e-4}

bg = pd.read_csv(CSV); bg = bg[bg.leg == 'down'].set_index('profile')
rows = []
for p in range(87, 128):
    rec = dict(leg='down', profile=p, omega=bg.loc[p, 'omega'], phi_max=bg.loc[p, 'phi_max'], M=bg.loc[p, 'M'])
    # fundamental
    for kind, f160, f200 in (('R25 b6', '%s/zk25_%05d_Ns160.npz' % (M1OT, p), '%s/zk25_%05d_Ns200.npz' % (M1OT, p)),
                             ('R25 b6', '%s/down_%05d_Ns160_p6r25.txt' % (MODES, p), '%s/down_%05d_Ns200_p6r25.txt' % (MODES, p)),
                             ('R40 b6', '%s/down_%05d_Ns160_p6u.txt' % (MODES, p), '%s/down_%05d_Ns200_p6u.txt' % (MODES, p))):
        if not (os.path.exists(f160) and os.path.exists(f200)): continue
        get = fund_from_map if f160.endswith('npz') else fund_from_txt
        a, b = get(f160), get(f200)
        if a is None or b is None: continue
        lo, hi = -a * a, -b * b; inf = hi + (hi - lo) * RF; err = abs(inf - hi)
        if err < 1e-2 * abs(inf):
            rec.update(chi0_2=inf, chi0_2_err=err, chi0_settings='Ns160/200 Nth12 ord6 %s undamped' % kind)
            break
    # overtone
    if p == 105:
        rec.update(chi1_2=0.09742104 ** 2, chi1_2_err=1.3e-5, chi1_settings='Ns200 Nth12 ord6 R40 b6 gsrc .05 damp .5 (lane S9)')
    elif p in (107, 109, 111, 113, 115):
        v = {}
        for N in (160, 200):
            fn = '%s/out/down_%05d_Ns%d_otV1.npz' % (M1OT, p, N)
            L = lcontent_a(fn, extra=True); F = inner_fraction(fn)
            c = [((x[0] * x[0]).real, fi) for x, fi in zip(L, F) if fi > .2 and x[2][0] > .5 and x[1] < 1e-3 and x[0].real > 0
                 and abs(x[0].imag) < .05 * abs(x[0].real) and abs(x[0]) > .005]
            if c:   # inner-weight average (weight shared near crossings with outer states); spread kept as error
                m = sum(a * w for a, w in c) / sum(w for a, w in c); v[N] = m; v[-N] = max(abs(a - m) for a, w in c)
        if 200 in v:
            rec.update(chi1_2=v[200], chi1_2_err=abs(v[200] - v.get(160, v[200])) + v[-200] + 1e-6, chi1_settings='Ns200 Nth12 ord6 R40 b6 undamped (tracker V1)')
    if p in REF:
        picks = {}
        for tag, R in (('zk25', 'R25'), ('zr25', 'R25'), ('zmap', 'R40'), ('out/down', 'R40t')):
            for N in (160, 200):
                fn = '%s/%s_%05d_Ns%d%s.npz' % (M1OT, tag, p, N, '_otV1' if tag == 'out/down' else '')
                if not os.path.exists(fn): continue
                c = ot_cands(fn)
                if c:
                    best = min(c, key=lambda x: abs(np.sqrt(abs(x)) * np.sign(x) - np.sqrt(abs(REF[p])) * np.sign(REF[p])))
                    if abs(np.sqrt(abs(best)) * np.sign(best) - np.sqrt(abs(REF[p])) * np.sign(REF[p])) < .008: picks[(R, N)] = best
        val = picks.get(('R25', 200), picks.get(('R40', 200), picks.get(('R40t', 200))))
        if val is not None:
            r25 = [v for k, v in picks.items() if k[0] == 'R25']
            pool = r25 if len(r25) == 2 else list(picks.values())
            err = max(abs(x - val) for x in pool) if len(pool) > 1 else abs(val)
            src = 'R25' if ('R25', 200) in picks else 'R40'
            if err < .5 * abs(val) + 3e-5:
                rec.update(chi1_2=val, chi1_2_err=err, chi1_settings='Ns200 Nth12 ord6 %s b6 undamped (structure map; err = spread over %s)'
                           % (src, ','.join('%s/%d' % k for k in sorted(picks))))
        rec['chi1_maps'] = ' '.join('%s/%d:%.3e' % (k[0], k[1], v) for k, v in sorted(picks.items()))
    if 'chi0_2' not in rec and p > 120 and 'chi1_2' in rec:   # past M_min: keep the overtone only where the fundamental also converges
        rec['chi1_note'] = 'dropped (fundamental unconverged): %.4e +- %.1e' % (rec.pop('chi1_2'), rec.pop('chi1_2_err')); rec.pop('chi1_settings')
    rows.append(rec)
df = pd.DataFrame(rows)
df.to_csv(sys.argv[1], index=False, float_format='%.10g')
pd.set_option('display.width', 250)
print(df[['profile', 'omega', 'phi_max', 'M', 'chi0_2', 'chi0_2_err', 'chi1_2', 'chi1_2_err']].to_string())
