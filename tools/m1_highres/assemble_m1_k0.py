"""Assemble the high-resolution k=0 study of the mini m=1 family.

usage: python assemble_m1_k0.py MODES_DIR FAM_UP FAM_DOWN OUT_CSV [FAM_DENSE]
(FAM_DENSE: families2d.dat of the dense omega march around M_max, leg 'dense', profiles 901-924)

MODES_DIR holds the eigenvalue lists written by m1_modes.py (<leg>_<idx>_Ns<N><tag>.txt), FAM_UP/FAM_DOWN the
solver's families2d.dat of the two arclength legs. For every star the fundamental k=0 mode is taken from one of
six passes ('n' near-Newtonian R=1000 > 's6' late spiral R=40 b=6 without gauge source > 'g' spiral b=5 R=60 > 'u' compact without gauge source (used at the chi^2 zero, where
the gauge-source constraint modes crowd the fundamental) > 'd' compact gauge-source R=100 > 'main' R=150-600), as the smallest
|chi| mode with gauge violation < 1e-4 (1e-3 if none) that matches between the two radial resolutions.
chi^2 is Richardson-extrapolated for 6th-order stencils. The error combines half the resolution step, the spread
to the other passes and |Im chi^2|.
"""
import sys, os, re, glob
import numpy as np, pandas as pd

PASSES = {'main': ('', 120, 160), 'd': ('_d', 160, 200), 'n': ('_n', 120, 160), 'g': ('_g', 160, 200), 'u': ('_u', 160, 200), 's6': ('_p6u', 160, 200)}
SETTINGS = {'main': 'Ns120/160 Nth10 ord6 R150-600 b4 no gauge source',
            'd': 'Ns160/200 Nth12 ord6 R100 b4 gsrc.05 damp.5',
            'n': 'Ns120/160 Nth10 ord6 R1000 b4 no gauge source',
            'g': 'Ns160/200 Nth12 ord6 R60 b5 gsrc.05 damp.5',
            'u': 'Ns160/200 Nth12 ord6 R100 b4 no gauge source',
            's6': 'Ns160/200 Nth12 ord6 R40 b6 no gauge source'}


def parse(fn):
    hdr = None; modes = []; done = False
    for L in open(fn):
        if L.startswith('#'):
            t = L.split()
            hdr = dict(leg=t[1], idx=int(t[3]), omega=float(t[5]), Ns=int(t[7]))
        elif L.startswith('DONE'):
            done = True
        elif L.startswith('target'):
            m = re.search(r'chi ([+-][\d.e+-]+) ([+-][\d.e+-]+)i gv ([\d.e+-]+)', L)
            if m:
                modes.append((complex(float(m.group(1)), float(m.group(2))), float(m.group(3))))
    return hdr, modes, done


def cands(fn, GV=1e-4):
    h, ms, done = parse(fn)
    if h is None:
        return None, [], False
    w = h['omega']; out = []
    for c, gv in ms:
        if gv > GV or abs(c) < 2e-4:
            continue
        if c.real < -1e-7:
            c = -c.conjugate()                       # mirror partner
        if abs(c.real) > 1e-6 and abs(c.real) > 1 - w:
            continue                                 # continuum
        if abs(c.real) > 1e-6 and abs(c.imag) > 0.2 * abs(c.real):
            continue                                 # radiative / box modes
        if any(abs(c - o[0]) < 2e-4 * abs(c) for o in out):
            continue
        out.append((c, gv))
    return h, sorted(out, key=lambda x: abs(x[0] ** 2)), done


def matched(hf, lf, rtol=2e-3, GV=1e-4):
    h1, o1, d1 = cands(hf, GV); h2, o2, d2 = cands(lf, GV)
    out = []
    for c, g in o1:
        best = min(o2, key=lambda x: abs(x[0] - c), default=None)
        if best is not None and abs(best[0] - c) < max(rtol * abs(c), 5e-5):
            out.append((c, best[0], g))
    if not out and GV < 1e-3:
        return matched(hf, lf, rtol, 1e-3)
    return h1, sorted(out, key=lambda x: abs(x[0])), (d1 and d2)


def star(md, leg, idx):
    res = {}
    for p, (tag, lo, hi) in PASSES.items():
        hf = f'{md}/{leg}_{idx:05d}_Ns{hi}{tag}.txt'; lf = f'{md}/{leg}_{idx:05d}_Ns{lo}{tag}.txt'
        if not (os.path.exists(hf) and os.path.exists(lf)):
            continue
        h, m, done = matched(hf, lf)
        if not done or not m:
            continue
        chi_hi, chi_lo, gv = m[0]
        s_hi, s_lo = (chi_hi ** 2).real, (chi_lo ** 2).real
        res[p] = dict(omega=h['omega'], chi2_hi=s_hi, chi2_lo=s_lo,
                      chi2_R=s_hi + (s_hi - s_lo) / ((hi / lo) ** 6 - 1), gv=gv, imchi2=abs((chi_hi ** 2).imag))
    return res


def load_fam(fn, leg):
    with open(fn) as f:
        cols = [L for L in f if L.startswith('#')][1].lstrip('#').split()
    d = pd.read_csv(fn, sep=r'\s+', comment='#', names=cols)
    d['leg'] = leg
    return d


def build(md, fam):
    rows = []
    for leg in sorted(set(fam.leg), key=['up', 'down', 'dense'].index):
        idxs = sorted({int(re.search(r'_(\d{5})_', os.path.basename(f)).group(1)) for f in glob.glob(f'{md}/{leg}_*_Ns*.txt')})
        for i in idxs:
            files = sorted(glob.glob(f'{md}/{leg}_{i:05d}_Ns*.txt'))
            w = parse(files[0])[0]['omega']
            F = fam[fam.leg == leg]; fr = F.loc[(F.omega - w).abs().idxmin()]
            r = star(md, leg, i)
            src = 'n' if 'n' in r else 's6' if 's6' in r else 'g' if 'g' in r else 'u' if 'u' in r else 'd' if 'd' in r else 'main' if 'main' in r else None
            row = dict(leg=leg, profile=i, omega=w, phi_max=fr.phi_max, M=fr.mass_komar, Q=fr.charge, J=fr.angmom,
                       C=fr.C_K, light_rings=int(fr.light_rings), ergoregion=int(fr.ergo_gtt_max > 0))
            if src is None:
                row.update(settings='no clean mode')
            else:
                x = r[src]; c2 = x['chi2_R']
                alt = [r[p]['chi2_R'] for p in r if p != src]
                err = max(0.5 * abs(x['chi2_hi'] - x['chi2_lo']), max([abs(a - c2) for a in alt], default=0), x['imchi2'])
                row.update(chi2=c2, chi2_err=err, chi_re=np.sqrt(max(c2, 0)), chi_im=np.sqrt(max(-c2, 0)),
                           chi2_Nlo=x['chi2_lo'], chi2_Nhi=x['chi2_hi'], Ns_lo=PASSES[src][1], Ns_hi=PASSES[src][2],
                           gv=x['gv'], settings=SETTINGS[src],
                           other_settings_chi2=';'.join(f"{p}:{r[p]['chi2_R']:.6e}" for p in r if p != src))
            rows.append(row)
    D = pd.DataFrame(rows)
    D['o'] = np.where(D.leg == 'up', -D.profile, D.profile)
    D['l'] = D.leg.map({'up': 0, 'down': 1, 'dense': 2})
    return D.sort_values(['l', 'o']).drop(columns=['o', 'l']).reset_index(drop=True)


if __name__ == '__main__':
    md, fu, fd, out = sys.argv[1:5]
    fams = [load_fam(fu, 'up'), load_fam(fd, 'down')] + ([load_fam(sys.argv[5], 'dense')] if len(sys.argv) > 5 else [])
    fam = pd.concat(fams, ignore_index=True)
    D = build(md, fam)
    D.to_csv(out, index=False, float_format='%.10g')
    print(len(D), 'stars,', D.chi2.notna().sum(), 'with a clean fundamental mode ->', out)
