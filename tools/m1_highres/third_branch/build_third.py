"""Tables of the k=0 modes of the mini m=1 family past the second avoided crossing.

Reads the mode maps written by smap.py (log/<grid>_<star>.log) and writes
  k0_m1_third_branch.csv    third (continuous) branch: the one-theta-node mode up to phi_max ~ .073, no theta node beyond
  k0_m1_near_Mmin.csv       all three modes on 1000x41 backgrounds, phi_max .123 to .140
  k0_m1_added_stars.csv     the two lower modes at six stars added at phi_max .058-.078
chi^2 is the mean of the two mode grids, err half their difference (from profile 128 on: see best()). Nothing is fitted or smoothed.
usage: build_third.py LOGDIR BGDIR OUTDIR
"""
import csv, glob, os, re, sys
import numpy as np

LOG, BG, OUT = sys.argv[1:4]
DATA = '/mnt/project-files/quasi_radial_modes/data/m1_highres/'
stars = {}
for r in csv.DictReader(open(DATA + 'k0_m1_highres.csv')):
    if r['leg'] == 'down': stars[float(r['profile'])] = (float(r['omega']), float(r['phi_max']), float(r['M']))
for r in csv.DictReader(open(DATA + 'k0_m1_late_spiral.csv')):
    if r['leg'] == 'down': stars.setdefault(float(r['profile']), (float(r['omega']), float(r['phi_max']), float(r['M'])))
fine = {}
for d in glob.glob(BG + '/1[0-9]*[0-9]u') + glob.glob(BG + '/9*u'):
    if float(os.path.basename(d)[:-1]) > 136.1: continue     # the rest of the second arm: build_arm2_fine.py
    x = [l.split() for l in open(d + '/families2d.dat') if not l.startswith('#')][-1]
    fine[float(os.path.basename(d)[:-1])] = (float(x[1]), float(x[2]), float(x[3]))

def modes(tag, p):
    """[(chi^2, chi, fin, theta nodes, share of l=1)] of the undamped modes of one map, duplicates from two shifts removed"""
    f = '%s/%s_%g.log' % (LOG, tag, p); L = []
    if not os.path.exists(f): return L
    for l in open(f):
        w = l.split()
        if not w or w[0] != 'chi': continue
        a, b, fin, nth = float(w[1]), float(w[2][:-1]), float(w[8]), int(w[10])
        if abs(a) < 1e-4 and b > 1e-3: x = -b * b
        elif a > 1e-3 and abs(b) < 1.2e-3: x = a * a - b * b
        else: continue
        if float(w[4]) < 1e-6 and all(abs(x - y[0]) > 1e-3 * abs(x) for y in L): L.append((x, complex(a, b), fin, nth, float(w[14])))
    return L

def pair(tags, p, guess, tol, fmin, fmax=2):
    """mode nearest to the guess on each grid, with a matter share inside r<12 between fmin and fmax"""
    v = []
    for t in tags:
        c = [m for m in modes(t, p) if fmin < m[2] < fmax and abs(m[0] - guess) < tol]
        if c: v.append(min(c, key=lambda m: abs(m[0] - guess)))
    return v

def summary(v):
    x = [m[0] for m in v]; return np.mean(x), (max(x) - min(x)) / 2 if len(x) > 1 else np.nan

# --- third branch, stored 300x41 backgrounds up to phi_max .123
green, chi = [], {48: .2020, 50: .2121}
G1 = [48] + list(range(50, 60)) + list(range(61, 76, 2))
for p in G1 + list(range(77, 93, 2)):
    tags, setting = (('ga', 'gb'), 'Ns120 R60 b5 / Ns160 R80 b5.5, Nth12') if p < 77 else (('gc', 'gd'), 'Ns160 R40 b6 / Ns200 R60 b7, Nth10')
    prev = sorted(chi)[-2:]
    g = chi.get(p) or chi[prev[1]] + (chi[prev[1]] - chi[prev[0]]) * (p - prev[1]) / (prev[1] - prev[0])
    v = pair(tags, p, g * g, .0045 if p < 77 else .003, .8)
    if not v: print('no value', p); continue
    x, e = summary(v); chi[p] = np.sqrt(x)
    green.append([p, *stars[p], x, e, v[0][1].real, v[0][1].imag, v[0][3], v[0][2], len(v), '300x41', setting])
# --- all three modes on the 1000x41 backgrounds
near, c1, c2 = [], None, chi[max(chi)] ** 2
U = sorted(fine)
hist = [(stars[p][1], chi[p] ** 2) for p in sorted(chi)][-2:]; hr = []; h0 = []
for p in U:
    if not glob.glob('%s/u1_%g.log' % (LOG, p)): continue
    ph = fine[p][1]; ex = lambda h: h[-1][1] + (h[-1][1] - h[-2][1]) * (ph - h[-1][0]) / (h[-1][0] - h[-2][0])
    v = pair(('n1', 'u2') if p >= 120.5 else ('u1', 'u2'), p, ex(hist), .0004 if p > 122 else .004, .3, .98)
    row = [p, *fine[p]]
    f = pair(('q1', 'q2', 'q3') if p >= 120.5 else ('v3', 'v4'), p, ex(h0) if len(h0) > 1 else -.0124, .0004 if h0 else .006, .9)
    def best(v):      # past the omega turnaround: tenth-order truncated-basis grid k10, half the difference from the sixth-order mean as error
        x, e = summary(v); k = pair(('k10',), p, x, .00006, .9) if p >= 128 else []
        return (k[0][0], abs(k[0][0] - x) / 2) if k else (x, e)
    if f: h0.append((ph, best(f)[0]))
    row += list(best(f)) if f else [np.nan, np.nan]
    w = pair(('q1', 'q2', 'q3') if p >= 122 else ('u1', 'u2'), p, ex(hr) if len(hr) > 1 else .0205 if p == U[0] else .017, .003 if len(hr) < 2 else .0012 if p < 122 else .00015, .9)
    row += list(best(w)) if w else [np.nan, np.nan]
    if w: hr.append((ph, row[-2]))
    if v:
        x, e = summary(v); hist.append((ph, x)); row += [x, e, v[0][3], v[0][2]]
        green.append([p, *fine[p], x, e, v[0][1].real, v[0][1].imag, v[0][3], v[0][2], len(v), '1000x41', 'Ns200 R40 b7 Nth12 / Ns240 R60 b7.5 Nth10' if p >= 120.5 else 'Ns200 R40 b7 / Ns240 R60 b7.5, Nth10'])
    else: row += [np.nan] * 4
    near.append(row + [len(f), len(w), len(v)])
# --- the two lower modes at the even profiles added between phi_max .058 and .078
fill = []
for p in range(48, 59, 2):
    f = pair(('r1', 'r2'), p, -.0042, .0025, .9); w = pair(('r1', 'r2'), p, .033, .005, .9)
    fill.append([p, *stars[p], *summary(f), *summary(w)])
fmt = lambda x: x if isinstance(x, str) else '%g' % x if float(x) == round(float(x), 1) else '%.10g' % x
def write(name, head, rows):
    with open(OUT + '/' + name, 'w', newline='') as h:
        w = csv.writer(h); w.writerow(head.split(',')); [w.writerow([fmt(x) for x in r]) for r in rows]
write('k0_m1_third_branch.csv', 'profile,omega,phi_max,M,chi2,chi2_err,chi_re,chi_im,theta_nodes,matter_share_r_lt_12,n_grids,background,settings', green)
write('k0_m1_near_Mmin.csv', 'profile,omega,phi_max,M,chi0_2,chi0_2_err,chi1_2,chi1_2_err,chi2_2,chi2_2_err,chi2_theta_nodes,chi2_matter_share_r_lt_12,n0,n1,n2', near)
write('k0_m1_added_stars.csv', 'profile,omega,phi_max,M,chi0_2,chi0_2_err,chi1_2,chi1_2_err', fill)
for r in fill: print(*r)
for r in green: print('%6g %.5f %.5f %.4e %.1e n%d %.2f %d' % (r[0], r[1], r[2], r[4], r[5], r[8], r[9], r[10]))
for r in near: print('%6g %.6f ' % (r[0], r[2]), ' '.join('%.4e' % x for x in r[4:10]), r[12:])
