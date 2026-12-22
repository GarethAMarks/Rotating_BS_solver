"""Put the 22 December re-run of the dipolar Proca k=0, eq_sector=+1 modes into dipolar_modes.csv.

usage: proca_k0_merge.py OUTDIR dipolar_modes.csv NEW.csv
OUTDIR holds the .npz files of proca_k0_scan.py; NEW.csv receives the re-run rows alone. All older Proca k=0,
eq_sector=+1 rows are replaced. Branches: fundamental (chi^2 = 0 at M_max), second (next polar mode), axial (m = 0 only:
dA_y and the odd-in-phi metric part decouple). Only the fundamental is kept past M_max."""
import csv, sys
import numpy as np
O, DST, NEW = sys.argv[1:4]
DIFF = 'cure LC=1 LD=.5, gsrc .05 damp .5, R80 b3'
WIDE = 'cure LC=1 LD=.5, gsrc .05 damp .5, R120 b3'
UND = 'cure LC=1 LD=.5, undamped, R80 b3'
FIN = 'cure LC=1 LD=.5, undamped, ORD 6, R80 b3, fixed radial map'
SRC = {'pr0': [(w, f'chk_pr0_{w}_NTH8RMAX120NS140', 140, 8, WIDE) for w in ('0.95', '0.94', '0.93', '0.92')]
       + [('0.90', 'chk_pr0_0.90_NS160NTH12', 160, 12, DIFF)]
       + [(w, f'pr0_{w}_t8', 120, 8, DIFF) for w in ('0.91', '0.89', '0.88', '0.87')]
       + [(w, f'und_pr0_{w}', 120, 8, UND) for w in ('0.86', '0.85')]
       + [(w, f'fin_fm0_{w}', 160, 8, FIN) for w in ('0.84', '0.835', '0.83', '0.826')],
       'pr1': [(w, f'chk_pr1_{w}_NTH8RMAX120NS140', 140, 8, WIDE) for w in ('0.95', '0.94', '0.93', '0.92')]
       + [(w, f'chk_pr1_{w}_NS160NTH12', 160, 12, DIFF) for w in ('0.90', '0.87')]
       + [(w, f'pr1_{w}_t8', 120, 8, DIFF) for w in ('0.91', '0.89', '0.88', '0.86', '0.85', '0.84', '0.83')]
       + [(w, f'fin_fm1_{w}', 160, 8, FIN)
          for w in ('0.81', '0.79', '0.78', '0.77', '0.765', '0.755', '0.75', '0.74', '0.72', '0.70')]}
WMAX = {'pr0': .8331, 'pr1': .7589}
new = []
for fam, L in SRC.items():
    for w, f, ns, nth, note in L:
        d = np.load(f'{O}/{f}.npz')
        assert abs(float(d['omega']) - float(w)) < 1e-9, f
        V = np.abs(d['vec'].reshape(len(d['chi']), 18, -1)) ** 2
        p = V.sum(2)
        axial = p[:, [12, 16]].sum(1) / p[:, 10:].sum(1) > .99           # dA_y, dAbar_y only
        c, gv = d['chi'], d['gv']
        pick = {}
        if float(w) > WMAX[fam]:
            pol = [i for i in np.argsort(c.real) if c[i].real > .006 and abs(c[i].imag) < 1e-4 and not axial[i]]
            pick.update(zip(('fundamental', 'second'), pol))
        else:
            pick['fundamental'] = max((i for i in range(len(c)) if abs(c[i].real) < 1e-4), key=lambda i: c[i].imag)
        ax = [i for i in np.argsort(c.real) if axial[i] and .006 < c[i].real < .03]
        if fam == 'pr0' and ax:
            pick['axial'] = ax[0]
        for b, i in pick.items():
            re, im = c[i].real, c[i].imag
            if float(w) < WMAX[fam] and b == 'fundamental':
                re = 0.
            new.append([fam, 'proca', fam[2], 0, 1, b, float(w), '%.6f' % re, '%.6f' % im, '%.1e' % gv[i], ns, nth,
                        're-run 2026-12-22: ' + note])
new.sort(key=lambda r: (r[0], r[5] != 'fundamental', r[5], -r[6]))
rows = list(csv.reader(open(DST)))
head, old = rows[0], rows[1:]
keep = [r for r in old if not (r[1] == 'proca' and r[3] == '0' and r[4] == '1')]
print(len(old) - len(keep), 'old rows replaced by', len(new))
at = next(i for i, r in enumerate(keep) if r[0] == 'pr0')
for dst, body in ((NEW, new), (DST, keep[:at] + new + keep[at:])):
    with open(dst, 'w', newline='') as f:
        csv.writer(f).writerows([head] + body)
