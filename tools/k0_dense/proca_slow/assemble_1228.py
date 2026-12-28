"""Adopted table of the slow k = 2 modes of the Proca m = 1 family from the raw output of trackP.py.
usage: assemble_1228.py RAWDIR OLD.csv OUT.csv
rate: for the main branch the eigenvalue for omega < .80 and the flux rate (inner radius) above, where the eigenvalue is close to its rounding error (~1e-10);
the flux rate for the second mode (new rows), whose eigenvalue has an absolute error of a few 1e-5. Status re_only: rate too small to be measured.
OLD.csv (26 December) supplies the second mode where it was not redone: its frequency for omega > .665, before the rate becomes sizeable."""
import csv, sys
raw, old, out = sys.argv[1:4]
rows = []
for f, br, st in (('f91', 'k2_spinflip', 'adopted'), ('g61', 'k2_spinflip', 'adopted'), ('f61', 'k2_spinflip', 'check'), ('f121', 'k2_spinflip', 'check'), ('dA', 'k2_spinflip', ''),
                  ('dB', 'k2_spinflip', 'adopted'), ('tA', 'k2_spinflip', 'adopted'), ('tB', 'k2_spinflip', 'adopted'), ('tB2', 'k2_spinflip', 'adopted'),
                  ('tC', 'k2_spinflip', 'adopted'), ('f91b', 'k2_spinflip', 're_only'), ('s2', 'k2_spinflip', 'check'), ('dA2', 'k2_spinflip', 'check'),
                  ('m2', 'k2_second', 'adopted'), ('m2c', 'k2_second', 'check')):
    for r in csv.DictReader(open('%s/%s.csv' % (raw, f))):
        if r['omega'] == 'omega':          # two runs wrote to the same file
            continue
        w = float(r['omega'])
        if w > .996 and st != 're_only' or f == 'f121' and not .99 < w < .996:   # rate below the rounding error there
            continue
        # dA was run on backgrounds with 31 angular points: adopted for omega < .9, a check above (backgrounds with 61 or 91 points are used there)
        r.update(branch=br, status=st or ('adopted' if w < .9 else 'check'), run=f, rate='' if st == 're_only' else r['chi_im'] if w < .8 and br == 'k2_spinflip' else r['im_flux_r1'])
        rows.append(r)
seen = set()
for r in csv.DictReader(open(old)):
    if r['source'] == 'trace' and r['branch'] == 'k2_second' and float(r['omega']) > .665:
        r.update(status='adopted', run='1226', rate=r['chi_im'], star=int(r['background'][-9:-4]))
        rows.append(r)
q = []
for r in sorted(rows, key=lambda r: (r['branch'] != 'k2_spinflip', r['status'], -float(r['omega']))):
    key = (r['branch'], r['status'], r['omega'][:7], r['run'] if r['status'] == 'check' else '')
    if key not in seen:
        seen.add(key); q.append(r)
names = 'branch status omega chi_re rate chi_im im_flux_r1 im_flux_r2 E_sign gauge_viol overlap bc Ns Nth LMAX R b run star background'.split()
with open(out, 'w', newline='') as h:
    w = csv.DictWriter(h, names, restval='', extrasaction='ignore'); w.writeheader(); w.writerows(q)
A = sorted((float(r['omega']), r) for r in q if r['branch'] == 'k2_spinflip' and r['status'] == 'adopted')
print(len(q), 'rows,', len(A), 'stars on the main branch')
import bisect
for r in q:                                    # second grids against the adopted star of the same background
    if r['status'] == 'check':
        a = [x for w, x in A if abs(float(x['omega']) - float(r['omega'])) < 2e-7]
        if a:
            print(r['run'], '%s  Re %.6g %.6g  rate %.4g %.4g  ratio %.3f' % (r['omega'], float(a[0]['chi_re']), float(r['chi_re']), float(a[0]['rate']), float(r['rate']), float(r['rate']) / float(a[0]['rate'])))
