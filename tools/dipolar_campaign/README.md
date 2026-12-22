Drivers for the dipolar-star mode campaign (Dec 2026): scalar m=0,1 (scalar_parity -1), Proca m=0 two-lobe
(proca_parity +1, proca_seed_dipole) and m=1 (proca_parity -1), Dirac m=1/2, 3/2 (dirac_parity +1, seed_cos).
Paths point at the cloud work folder /home/user/work/dip (bg_<fam>/w<omega>.dat, out/). Results:
project files quasi_radial_modes/data/dipolar/ (dipolar_modes.csv, raw/), figure figures/dipolar_modes.pdf,
write-up section "Dipolar stars" (sec:dipolar) of quasi_radial_modes.tex.

- chain2.sh NAME BASE.par "w1 w2 ..." [extra par lines]: omega-march chain of backgrounds from a family .par file.
- trace.py m k eq chi0 w0 w1,w2,...: follow one mode through the stars (env BG, NS, NTH, RMAX, BSTR, PF, GSRC,
  DAMP, SQ=1 extrapolate chi^2 (turning point), IMIN minimum Im chi to accept).
- scan2.sh NAME w k eq targets [env]: shift-invert scan via eig_spec.py (MAXIT caps ARPACK iterations).
- collect.py OUT CSV: builds dipolar_modes.csv (curated extra points and dropped branch switches inside).
- dipolar_modes_fig.py CSV PDF: the figure.
Pitfalls: Proca m=0 needs phase_fix off; far shift-invert targets without MAXIT can run > 30 min.

## Proca follow-up (20 December)
- `eig_spec.py` now takes `LC` and `LD` (Proca `lorenz_c`, `lorenz_damp`). Use `LC=1 LD=0.5` for m=0 Proca stars:
  without it, Lorenz-violating spurious modes (axis-localised in the lobes) hide the lobe-exchange mode.
- `diag_pr0.py`, `diag_fd.py`: eigenvector localisation (spectral / FD grid); `divtest.py`: divergence identity
  check of the Proca rows; `lc_inv.py`: compare spectra across `lorenz_c`; `lanes_cure.sh`: cured scans.
- Traces with the cure: `trace.py` with `BG=pr1 NTH=12 PF=0 LC=1 LD=0.5 GSRC=0.05 DAMP=0.5 RMAX=80 BSTR=3`.
- `sec_dipolar.tex`: the notes section.

## Proca fundamentals re-run (22 December)
- `proca_k0_scan.py`: all near-real k=0, eq_sector=+1 modes of one star with the Lorenz cure, eigenvectors stored;
  `proca_k0_follow.py`: joins stars by eigenvector overlap; `proca_k0_merge.py`: writes the rows of dipolar_modes.csv.
- At omega >= .9 the next modes lie within 6-20% of the fundamental, so following by nearest chi can switch branch.
- Near M_max use `DAMP=0 GSRC=0 ORD=6 NS=160 PF=0`: at fourth order the split phase mode mixes with the fundamental.
