"""Collect tracked modes from out/*.txt into dirac_modes.csv: per (tag,k,w,grid) the gauge-clean eigenvalue
closest to a seed chain (seed given per family/k). Writes all candidates with gv<thr too."""
import glob, os, re, numpy as np, sys
rows = []
for fn in glob.glob('/home/user/work/dirac/out/*.txt'):
    for l in open(fn):
        v = l.split()
        if len(v) < 8: continue
        rows.append(dict(tag=v[0], k=int(v[1]), w=float(v[2]), Ns=int(v[3]), Nth=int(v[4]), chi=complex(float(v[5]), float(v[6])),
                         gv=float(v[7]), file=os.path.basename(fn)))
def track(tag, k, seeds, ws, grid=None, thr=1e-3, files=None, imin=None, jump=None):
    out = []
    pred = seeds
    for w in ws:
        c = [r for r in rows if r['tag'] == tag and r['k'] == k and abs(r['w'] - w) < 1e-9 and r['gv'] < thr
             and (grid is None or (r['Ns'], r['Nth']) == grid) and (files is None or r['file'] in files) and abs(r['chi']) > 1e-3
             and (imin is None or r['chi'].imag > imin)]
        if not c: out.append((w, None, None)); continue
        b = min(c, key=lambda r: abs(r['chi'] - pred))
        if jump is not None and abs(b['chi'] - pred) > jump: out.append((w, None, None)); continue
        out.append((w, b['chi'], b['gv'])); pred = b['chi']
    return out
if __name__ == '__main__':
    import json
    print(len(rows))

def build():
    import csv
    fam = {  # tag: (m label, k0 seed, k0 grid, k0 ws)
        'd1': ('1/2', 0.0330, (100, 8), [0.90, 0.88, 0.86, 0.84, 0.82, 0.81, 0.805, 0.80, 0.795, 0.79, 0.78]),
        'd3': ('3/2', 0.0119, (100, 8), [0.95, 0.90, 0.85, 0.80, 0.75, 0.70, 0.65, 0.64, 0.63, 0.62, 0.615, 0.61, 0.60]),
        'd5': ('5/2', 0.0272, (100, 8), [0.75, 0.70, 0.65, 0.60]),
        'd7': ('7/2', 0.0223, (100, 8), [0.75, 0.70, 0.65, 0.60]),
        'd9': ('9/2', 0.0187, (120, 12), [0.75, 0.70, 0.65, 0.60]),
        'd11': ('11/2', 0.0160, (120, 12), [0.75]),
    }
    bar = {'d3': (0.0368 + 0.0153j, [0.90, 0.89, 0.88, 0.87, 0.86, 0.85, 0.84, 0.83, 0.82, 0.81, 0.80, 0.75, 0.70, 0.65, 0.62, 0.60, 0.58, 0.55], (100, 8)),
           'd5': (0.0790 + 0.0200j, [0.75, 0.70, 0.65, 0.60, 0.55], (100, 8)),
           'd7': (0.0555 + 0.0113j, [0.75, 0.70, 0.65, 0.60, 0.55], (100, 8)),
           'd9': (0.0688 + 0.0192j, [0.75, 0.70, 0.65, 0.60, 0.55], (120, 12)),
           'd11': (0.0569 + 0.0175j, [0.75, 0.70, 0.65, 0.60, 0.55], (120, 12))}
    out = []
    for tag, (ml, seed, grid, ws) in fam.items():
        for w, c, g in track(tag, 0, seed, ws, grid=grid, thr=2e-3, jump=0.02):
            if c is not None:
                out.append((ml, 0, w, grid, c, g))
    for tag, (seed, ws, grid) in bar.items():
        for w, c, g in track(tag, 2, seed, ws, grid=grid, thr=1e-3, imin=1e-4, jump=0.07):
            if c is not None:
                out.append((fam[tag][0], 2, w, grid, c, g))
    # extra: d3 bar at .95
    for w, c, g in track('d3', 2, 0.0162 + 0.0073j, [0.95], grid=(100, 8), thr=1e-4):
        if c is not None: out.append(('3/2', 2, w, (100, 8), c, g))
    out.append(('1/2', 0, 0.90, (120, 8), 0.032944 + 0j, 2.6e-5))
    out.sort(key=lambda x: (x[0], x[1], -x[2]))
    with open('/home/user/work/dirac/dirac_modes.csv', 'w') as fh:
        fh.write('# Rotating Dirac stars (free spinor, mu=1, kappa=8pi, ground state dirac_parity=-1), tools/rot_modes_dirac.py. '
                 'Convention exp(i(k phi - chi t)) in the frame where the background spinor is exp(i(m phi - w t)); Im chi>0 unstable.\n'
                 '# k=0: fundamental quasi-radial mode (tracked); k=2: tracked growing bar-type mode. Backgrounds 300x41 (m>=7/2: 300x51, 11/2: 300x61). '
                 'Mode grid spectral Ns x Nth, R=80, b=3, gsrc=0, damp=0. gv = gauge violation.\n')
        fh.write('m,k,omega,Ns,Nth,chi_re,chi_im,gauge_viol\n')
        for ml, k, w, gr, c, g in out:
            fh.write('%s,%d,%.3f,%d,%d,%.6f,%.6f,%.1e\n' % (ml, k, w, gr[0], gr[1], c.real, c.imag, g))
    return out

if __name__ == '__main__' and 'build' in sys.argv:
    for r in build(): print(r)
