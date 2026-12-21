# Production figures

Each figure is one script that writes its PDF next to itself. Everything it reads is in `data/`, so
`python3 <script>.py` regenerates it (needs matplotlib, numpy and LaTeX with cmbright for usetex:
`apt-get install texlive-latex-base texlive-latex-extra texlive-fonts-extra dvipng cm-super`).

| Figure | Script | Data |
|---|---|---|
| M(omega), m = 1-6, mini / quartic lambda=100 / solitonic sigma0=0.05 | mass_frequency_m1to6.py | data/bundle/ (copy of the family bundle), data/*_up_families2d.dat (omega -> 1 legs), data/solitonic_m6_full_families2d.dat, data/lightring_onset_table.dat |
| C_max vs coupling (solitonic -1/sigma0, quartic lambda_hat), m = 1-6 | cmax_extract.py -> data/cmax_table.dat, then cmax_vs_coupling.py | data/bundle/, data/solitonic_m6_full_families2d.dat, data/cmax_families/ (new runs; run_scripts_* are the batch driver and seed scripts used) |
| M(omega) Proca m = 1-6 and Dirac m = 1/2-11/2 (two PDFs) | mass_frequency_proca_dirac.py | data/proca_dirac/ (lower legs from the 2026-11-29 runs; up/dn/lr legs run 2026-12-21 from the mode-thread backgrounds, run_scripts_* there) |
| M(omega) of dipolar (odd-parity) stars: scalar m = 0, 1; Proca m = 0 (two-lobe), 1; Dirac m = 1/2, 3/2 | mass_frequency_dipolar.py | data/dipolar/ (copies of boson_star_dipolar runs: scalar_m0 = dmini2 + miniup (no .par stored for miniup), scalar_m1 = family_bundle dipolar_mini_m1, proca_m0 = prdip, proca_m1 = prd1, proca_prolate = prd (prolate single-lobe m=0 ground state, dotted), dirac_m3 = dm32d; dirac_m1 rerun 2026-12-21 on the fixed compactified grid (radial_scale 8, 300x41) from the retrace_1221 cc300_w0.90 background, init_file path relative to /mnt/project-files; drawn through an interpolating parametric cubic spline as a visual aid, needs scipy) |

Each `*_families2d.dat` has a `.par` beside it with the solver parameters that made it.
Columns: kappa omega phi_max mass_komar mass_asym charge angmom angmom_asym residual_inf newton_iters J_over_M2 R99_K R99_Q C_K C_Q [...].
Copies are kept in /mnt/project-files/production_figures and on branch claude/project-thread-qz7cvj of the solver repository (production_figures/).
