# Production figures

Each figure is one script that writes its PDF next to itself. Everything it reads is in `data/`, so
`python3 <script>.py` regenerates it (needs matplotlib, numpy and LaTeX with cmbright for usetex:
`apt-get install texlive-latex-base texlive-latex-extra texlive-fonts-extra dvipng cm-super`).

| Figure | Script | Data |
|---|---|---|
| M(omega), m = 1-6, mini / quartic lambda=100 / solitonic sigma0=0.05 | mass_frequency_m1to6.py | data/bundle/ (copy of the family bundle), data/*_up_families2d.dat (omega -> 1 legs), data/solitonic_m6_full_families2d.dat, data/lightring_onset_table.dat |

Each `*_families2d.dat` has a `.par` beside it with the solver parameters that made it.
Columns: kappa omega phi_max mass_komar mass_asym charge angmom angmom_asym residual_inf newton_iters J_over_M2 R99_K R99_Q C_K C_Q [...].
Copies are kept in /mnt/project-files/production_figures and on branch claude/project-thread-qz7cvj of the solver repository (production_figures/).
