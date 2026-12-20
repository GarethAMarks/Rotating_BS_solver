"""Collect the dipolar-star mode results into dipolar_modes.csv.

usage: collect.py OUTDIR CSV   (OUTDIR = the campaign's out/ folder with trace_*.txt and the curated list below)
Columns: family, matter, m, k, eq_sector, branch, omega, chi_re, chi_im, gauge_violation, Ns, Nth, note.
eq_sector +1: metric perturbation even under z -> -z (matter perturbation with the background's parity);
-1: metric odd. Convention e^{i(k phi - chi t)}; chi_{-k} = -conj(chi_k)."""
import sys, glob, os, csv
out, dst = sys.argv[1], sys.argv[2]
FAM = {'m0': ('scalar', '0'), 'm1': ('scalar', '1'), 'pr0': ('proca', '0'), 'pr1': ('proca', '1'),
       'di1': ('dirac', '1/2'), 'di3': ('dirac', '3/2')}
RES = {'scalar': (120, 8), 'proca': (120, 8), 'dirac': (100, 8)}
BR = {(0, 1): 'fundamental', (0, -1): 'lobe_exchange', (1, 1): 'k1', (1, -1): 'k1_odd', (2, 1): 'k2', (2, -1): 'k2_odd'}
# points dropped from traces (branch switches / contaminated), and replacements from dedicated runs
DROP = {('m1', 0, 1, 0.79), ('di1', 0, 1, 0.8), ('di1', 0, 1, 0.92), ('di1', 0, 1, 0.95), ('m1', 2, 1, 0.7), ('pr1', 1, -1, 0.7)}
EXTRA = [  # fam, k, eq, w, re, im, gv, Ns, Nth, note
    ('m1', 0, 1, 0.80, 0.008403, 0.0, 1.9e-5, 160, 12, 'resolution check'),
    ('m1', 0, 1, 0.795, 0.004901, 0.0, 3.4e-5, 160, 12, ''),
    ('m1', 0, 1, 0.79, 0.0, 0.005148, 3.5e-5, 160, 12, 'replaces 120x8 value (mixed with spurious near-zero pair)'),
    ('m1', 0, 1, 0.7925, 0.001503, 0.001589, 7.9e-5, 160, 12, 'collision with spurious near-zero pair at M_max'),
    ('m0', 0, 1, 0.90, 0.017725, -0.000001, 1.6e-5, 120, 8, 'start of trace'),
    ('m0', 0, 1, 0.90, 0.017728, -0.000001, 9.4e-6, 160, 12, 'resolution check'),
    ('m0', 0, -1, 0.90, 0.029368, 0.016482, 2.3e-5, 120, 8, 'start of trace'),
    ('m0', 0, -1, 0.90, 0.029368, 0.016482, 2.1e-6, 160, 12, 'resolution check; damp .2 + R100 identical'),
    ('m1', 0, 1, 0.90, 0.014301, 0.0, 3.0e-5, 120, 8, 'start of trace'),
    ('m1', 0, -1, 0.90, 0.020324, 0.007465, 1.1e-5, 120, 8, 'start of trace'),
    ('m1', 1, 1, 0.90, -0.037754, 0.007217, 1.0e-6, 120, 8, 'start of trace'),
    ('m1', 1, -1, 0.90, -0.041817, 0.005892, 4.4e-6, 120, 8, 'from k=-1 scan via chi_{-k} = -conj chi_k'),
    ('m1', 2, 1, 0.90, -0.030233, 0.009773, 1.1e-6, 120, 8, 'start of trace'),
    ('m1', 2, -1, 0.90, -0.029102, 0.008304, 5.9e-6, 120, 8, 'scan only'),
    ('pr0', 0, 1, 0.90, 0.0175, 0.0, 3.1e-5, 120, 8, 'phase_fix off (on: garbage spectrum)'),
    ('pr1', 0, 1, 0.90, 0.021443, 0.0, 9.3e-6, 120, 8, 'start of trace'),
    ('pr1', 1, 1, 0.90, 0.003285, 0.001049, 2.1e-5, 160, 12, 'split translation zero mode: moves with constraint damping (not physical)'),
    ('pr1', 1, 1, 0.90, -0.003278, 0.001067, 2.4e-5, 160, 12, 'split translation zero mode: moves with constraint damping (not physical)'),
    ('pr1', 1, -1, 0.90, -0.001848, 0.001604, 3.5e-6, 120, 8, 'physical: damping/gsrc invariant; diffuse end of k1_odd branch'),
    ('di1', 0, 1, 0.80, 0.0, 0.009122, 8.4e-5, 100, 8, ''),
    ('di1', 0, 1, 0.90, 0.018559, 0.0, 5.8e-5, 100, 8, 'start of trace'),
    ('di1', 0, 1, 0.92, 0.015743, 0.0, 9.5e-5, 100, 8, ''),
    ('di1', 0, 1, 0.95, 0.010463, 0.0, 2.3e-4, 100, 8, ''),
    ('di1', 0, -1, 0.90, 0.028805, 0.014118, 2.0e-5, 100, 8, 'start of trace'),
    ('di3', 0, 1, 0.90, 0.008225, 0.0, 9.5e-5, 100, 8, 'start of trace'),
    ('di3', 0, -1, 0.90, 0.019594, 0.006458, 2.3e-5, 100, 8, 'start of trace'),
    ('di3', 1, 1, 0.90, 0.036572, 0.006867, 3.8e-6, 100, 8, 'start of trace'),
    ('di3', 1, -1, 0.90, 0.040489, 0.005050, 7.0e-6, 100, 8, 'scan only'),
    ('di3', 2, 1, 0.90, 0.029115, 0.009804, 4.7e-6, 100, 8, 'start of trace'),
    ('di3', 2, -1, 0.90, 0.028274, 0.007669, 9.7e-6, 100, 8, 'scan only'),
]
extra_file = os.path.join(out, 'extra_points.txt')   # same columns as EXTRA, whitespace separated
if os.path.exists(extra_file):
    for ln in open(extra_file):
        if ln.strip() and not ln.startswith('#'):
            p = ln.split(None, 9)
            EXTRA.append((p[0], int(p[1]), int(p[2]), float(p[3]), float(p[4]), float(p[5]), float(p[6]),
                          int(p[7]), int(p[8]), p[9].strip() if len(p) > 9 else ''))
# traces run with a finer angular grid / the Lorenz cure (LC=1 LD=0.5)
TAGRES = {'pr0_k0_eqm': (120, 8), 'pr1_k0_eqm': (120, 12), 'pr1_k1_eqm': (120, 12)}
TAGNOTE = {'pr0_k0_eqm': 'Lorenz cure LC=1 LD=0.5', 'pr1_k0_eqm': 'Lorenz cure LC=1 LD=0.5',
           'pr1_k1_eqm': 'Lorenz cure LC=1 LD=0.5'}
SKIP_TAGS = {'di3_k0_eq1_0.014810', 'pr1_k0_eq1_a'}   # second candidate abandoned / duplicate of _b
rows = []
for f in sorted(glob.glob(os.path.join(out, 'trace_*.txt'))):
    if os.path.basename(f)[6:-4] in SKIP_TAGS:
        continue
    tag = os.path.basename(f)[6:-4].split('_')
    fam, k, eq = tag[0], int(tag[1][1:]), (1 if tag[2] == 'eq1' else -1)
    if fam.endswith('hr'):
        continue
    for ln in open(f):
        if ln.startswith('#') or not ln.strip():
            continue
        w, re_, im_, gv = ln.split()[:4]
        if (fam, k, eq, float(w)) in DROP:
            continue
        mat, m = FAM[fam]
        base = '_'.join(tag[:3])
        rows.append([fam, mat, m, k, eq, BR[(k, eq)], float(w), float(re_), float(im_), float(gv),
                     *TAGRES.get(base, RES[mat]), TAGNOTE.get(base, '')])
for (fam, k, eq, w, re_, im_, gv, ns, nth, note) in EXTRA:
    mat, m = FAM[fam]
    rows.append([fam, mat, m, k, eq, BR[(k, eq)], w, re_, im_, gv, ns, nth, note])
# de-duplicate (same family, sector, omega, resolution): keep the first (trace) entry
seen, uniq = set(), []
for r in rows:
    key = (r[0], r[3], r[4], r[6], r[10], r[11], round(r[7], 5), round(r[8], 5))
    if key not in seen:
        seen.add(key); uniq.append(r)
uniq.sort(key=lambda r: (r[0], r[3], -r[4], -r[6]))
with open(dst, 'w', newline='') as fh:
    wr = csv.writer(fh)
    wr.writerow(['family', 'matter', 'm', 'k', 'eq_sector', 'branch', 'omega', 'chi_re', 'chi_im',
                 'gauge_violation', 'Ns', 'Nth', 'note'])
    wr.writerows(uniq)
print(len(uniq), 'rows ->', dst)
