"""Mode tables of solitonic_1227: collect.py RAWDIR OUT.csv. Reads the printout of slow_modes_energy.py; one row per mode with |Im chi| below .05 and the
verdict on each growing mode: 'physical' if the energy balance (flux) reproduces Im chi within a factor of 1.6 and the energy is negative, else 'gauge' (misfit below .2)
or 'fails energy balance' (outer boundary or resolution)."""
import sys, os, re, glob, csv
G = {}                                                    # run suffix -> grid (Ns, Nth, R)
G[''] = '90x16 R60'; G['b'] = '170x18 R400'; G['c'] = '190x16 R400'; G['d'] = '170x16 R200'; G['T'] = '150x16 R150'; G['R'] = '180x16 R60'; G['F'] = '160x16 R60'; G['P'] = 'm3 160x38, m4 145x44, R230'; G['Q'] = 'm3 125x60, m4 120x66, R230'; G['W'] = 'm3 130x24, m4 115x30, R60'; G['L'] = '150x26 R250'
G0 = '150x28 (m3) or 150x34 (m4), R230'
rows = []
for f in sorted(glob.glob(sys.argv[1] + '/m*_*.txt')):
    q = re.match(r'm(\d)_([0-9.]+?)([A-Za-z]?)_k(\d)([+-])\.txt', os.path.basename(f))
    if not q or q[3] not in G: continue
    m, w, s, k, p = q.groups(); mis, seen = {}, []
    L = [l.split() for l in open(f) if l.startswith('m')]
    for t in L:
        if t[4] == 'misfit': mis[t[2], t[3]] = float(t[5])
    for t in L:
        if t[4] != 'flux': continue
        im, fl = float(t[3]), float(t[5]); ms = mis.get((t[2], t[3]), ''); e = int(t[6][1:]); v = ''
        if im > 0:
            v = 'physical' if e < 0 and 1 / 1.6 < fl / im < 1.6 and (ms == '' or ms > .3) else 'gauge' if ms != '' and ms < .2 else 'fails energy balance'
        rows.append([m, w, k, p, t[2], t[3], t[5], e if e else '', ms, t[8], t[9], t[10], t[12], G0 if m != '1' and not s else G[s], v])
with open(sys.argv[2], 'w', newline='') as o:
    c = csv.writer(o, lineterminator='\n'); c.writerow('m omega k parity chi_re chi_im im_from_flux energy_sign gauge_misfit r10 r50 r90 grav_energy_fraction grid growing_mode_verdict'.split()); c.writerows(rows)
print(len(rows))
