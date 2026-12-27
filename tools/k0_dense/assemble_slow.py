"""Merge the traces and the energy sweeps of the gravitational-wave driven modes of the Proca m = 1 family.
usage: assemble_slow.py WORKDIR OUT.csv     (run in the directory that holds modes/ and seg/)
Rows with source 'trace' have only the eigenvalue; rows with source 'energy' also have the sign of the canonical energy and the
growth rate that follows from the outgoing gravitational-wave flux, im_flux = -F/(2N), at two radii."""
import csv, glob, os, re, sys

W, out = sys.argv[1:3]
om = {}


def omega(path):
    path = os.path.join(W, path if path.startswith('seg/') else 'seg/' + path)
    if path not in om:
        om[path] = float(re.search(r' omega=([0-9.eE+-]+)', open(path).readline()).group(1))
    return om[path]


rows = []
for f, branch, keep in (('p1_sf_u', 'k2_spinflip', lambda s: True), ('p1_sf_d', 'k2_spinflip', lambda s: s <= 177),
                        ('p1_sf_g', 'k2_spinflip', lambda s: 177 < s < 219), ('p1_sf_f', 'k2_spinflip', lambda s: True), ('p1_sf_e', 'k2_spinflip', lambda s: s > 300),
                        ('p1_s2_v', 'k2_second', lambda s: True), ('p1_s2_w', 'k2_second', lambda s: s > 287)):
    for r in csv.DictReader(open('%s/modes/%s.csv' % (W, f))):
        s = int(float(r['omega']))
        if keep(s) and float(r['gauge_viol']) < 1e-3:
            rows.append(dict(source='trace', branch=branch, omega=omega(r['background']), k=2, parity='e', chi_re=float(r['chi_re']), chi_im=float(r['chi_im']),
                             gauge_viol=r['gauge_viol'], Ns=r['Ns'], Nth=r['Nth'], R=r['R'], b=r['b'], background=r['background']))
for f in sorted(glob.glob(W + '/modes/sweep_en_*.csv')) + [W + '/modes/sweep_lr_sf.csv', W + '/modes/sweep_xb.csv']:
    for r in csv.DictReader(open(f)):
        if r['E_sign'] != '-1' and 'xb' not in f:
            continue
        rows.append(dict(source='energy', branch='', omega=float(r['omega']), k=int(r['k']), parity=r['parity'], chi_re=float(r['chi_re']),
                         chi_im=float(r['chi_im']), gauge_viol=r['gauge_viol'], matter=r['matter'], gauge_misfit=r['gauge_misfit'], E_sign=r['E_sign'],
                         im_flux_r1=r['im_flux_r1'], im_flux_r2=r['im_flux_r2'], Ns=r['Ns'], Nth=r['Nth'], R=r['R'], b=r['b'],
                         background=r['background'].replace('seg/', '')))
rows.sort(key=lambda r: (r['source'] != 'trace', r['branch'], -r['omega'], r['k']))
names = 'source branch omega k parity chi_re chi_im im_flux_r1 im_flux_r2 E_sign matter gauge_misfit gauge_viol Ns Nth R b background'.split()
with open(out, 'w', newline='') as h:
    w = csv.DictWriter(h, names, restval=''); w.writeheader(); w.writerows(rows)
print(len(rows), 'rows')
