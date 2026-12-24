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
