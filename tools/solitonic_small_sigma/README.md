# m=2 solitonic stars at small sigma_0

`qb.py` solves the limit sigma_0 -> 0 (flat space, phi = sigma_0 f): backgrounds by Newton iteration and modes by shift-invert Arnoldi.
`flat_rates.py`, `flat_scan.py OMEGAS KS` and `flat_energy_signs.py OMEGAS` read the pickled backgrounds `bg0..bg3.pkl`
(project files, `quasi_radial_modes/data/solitonic_1224_small_sigma/raw/`) from the working directory.

With gravity: `run1.sh NAME BG SIGMA K SHIFTS RMAX NS NTH NMET` is one run of `../solitonic_1223_k2/scan_truncated.py`; `queue.sh LIST` works off a list of such
lines, extra environment variables at the end of a line. Set `PY` to a Python with pypardiso. Output goes to `gr/`, which must exist.
`shift_overlap.py` (env BG S NS NTH RMAX SIGMA) measures the overlap of slow k=1 modes with a rigid shift of the star.

Settings that matter
- RMAX >= 150 with RLIN = 30-40 (60 for stars at omega <= 0.17, NS 200). RMAX 30-60 fakes growth rates of 1e-5 to 1e-2.
- NMET = 14 angular functions for the metric; 24-30 angular functions at sigma_0 = 0.05, 46-50 for the large stars at sigma_0 <= 0.03 and omega <= 0.17.
- Backgrounds with 121 angular points for those stars: 61 points create growing k=1 modes.
- FIT=1 tests every growing mode against a coordinate change (misfit 0.003-0.1 gauge, 0.5-0.7 physical).

`slow_modes_energy.py NAME bg.dat K +- SHIFTS` (env NS NTH NMET RMAX RLIN NK RAD SIGMA) lists the slow modes with canonical energy sign, the rate implied by the
radiated flux, and the radii that hold 10, 50 and 90% of the energy. RMAX=300, NS=130, NTH=24, RLIN=28 for sigma_0 = 0.05. `max_gtt.py bs2d.dat ...` checks for an ergoregion.
For sigma_0 = 0.02, omega <= 0.17 use RLIN=75 RPOW=14 NS=240 NTH=50 NMET=10 RMAX=200: the outer wall needs a spacing of 0.3, otherwise slow frequencies are off by up to 0.004.

Growing modes are accepted only if Im chi agrees with the rate from the flux and the energy is negative (notes, sec:solitonic_low). Each shift reports how far around it every
mode converged: at R=250 this is about 0.008, so search at RMAX=60 NS=90 RLIN=25 RPOW=2 with shifts every 0.06 (m=1) and measure at RMAX=200 (RPOW=2) and 400 (RPOW=4).
RPOW has to be even, and small enough to resolve the outgoing wave. m=3 at omega <= 0.20: NS=160 NTH=38 RLIN=34 RPOW=6 RMAX=230. m=4 at 0.16: background 500x121, NS=120 NTH=66
RLIN=24 RPOW=10. RC, RW, RA add radial points around r=RC and can be combined with RLIN.
