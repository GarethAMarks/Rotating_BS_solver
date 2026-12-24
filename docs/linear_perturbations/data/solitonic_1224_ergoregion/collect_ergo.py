#!/usr/bin/env python3
"""collect_ergo.py RAWDIR OUT.csv : slow modes (|Im chi|<3e-3) of m=2 solitonic stars, sigma_0=0.05, with canonical energy and radiated flux.
physical=1: the growth rate agrees with the flux to 60% (or both are below 1e-13) and the energy is not a cancellation of large terms.
Gauge pairs (zero energy) and k=1 modes whose rate is boundary-dominated get 0. type: grav if gravity holds more than 30% of the energy."""
import csv, glob, os, sys
ST = {'w20': (.2, -.1912), 'w16': (.16, -.0653), 'w15': (.15, -.0293), 'w1415': (.141504, .0049), 'w1336': (.133589, .0440), 'w1289': (.128853, .0791)}
out = []
for f in glob.glob(os.path.join(sys.argv[1], 'w*_k?.txt')):
    for l in open(f):
        q = l.split()
        if len(q) < 15 or l[0] == '#' or q[6] == 'E+0' or q[6] == 'E0': continue
        im, fl, g = float(q[3]), float(q[5]), float(q[12]); w, gt = ST[q[0]]
        out.append(dict(omega=w, max_gtt=gt, k=q[1][1], parity=q[1][2], chi_re=q[2], chi_im=q[3], im_from_flux=q[5], energy_sign=q[6][1:], r10=q[8], r50=q[9], r90=q[10],
                        grav_fraction=q[12], gv=q[16], physical=int(abs(g) < 5 and abs(im - fl) <= max(.6 * abs(im), 1e-13) and q[1][1] != '1'), type='grav' if g > .3 else 'matter'))
out.sort(key=lambda r: (-r['omega'], r['k'], r['parity'], float(r['chi_re'])))
with open(sys.argv[2], 'w', newline='') as f:
    c = csv.DictWriter(f, out[0]); c.writeheader(); c.writerows(out)
