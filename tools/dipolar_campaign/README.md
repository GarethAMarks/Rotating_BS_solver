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
