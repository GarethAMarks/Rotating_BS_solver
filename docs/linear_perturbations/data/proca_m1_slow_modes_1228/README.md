# Slow k = 2 mode of the Proca m = 1 family (28 December)

Range and accuracy of the mode found on 26 December (../proca_m1_slow_modes_1226) improved, as Gareth asked. Modes exp(i(k phi - chi t)), Im chi > 0 grows, units of mu.

- `proca_m1_slow_modes.csv`: use `rate` as Im chi. It is the eigenvalue for omega < .80 and the flux rate -F/(2N) above (and for the second mode).
  `status = adopted`: 125 stars, omega = .547 to .993, plus the second mode (`k2_second`). `check`: same stars on other grids, boxes or backgrounds. `re_only`: rate below the numerical error.
- Accuracy: 5.5% or better for .546 < omega < .65 (16 stars with a finer grid and R = 150 instead of 100), about 1% for .65 < omega < .985, 2% at .993.
- Dilute stars need backgrounds with 61-121 angular points (31 give twice the rate at omega = .993); those are in raw/dilute_backgrounds.tgz. omega = .997 cannot be measured.
- Compact stars: vector field dA (frequency chi - omega) radiates or decays at the outer boundary (WKB condition in trackP.py). It becomes unbound for omega + |Re chi| > 1, i.e. omega < .5775.
  The peaks for .583 < omega < .63 are resonances with its bound levels. The older rates below omega = .63 (Dirichlet, R = 60) are superseded.
- .583: a second growing mode (Im chi ~ 1e-4, not converged) lies at Re chi = -.4101.
- raw/raw_runs.tgz: output of every run. scripts/: trackP.py (solver), trk.py (runs it along the family), dilute.py, rebg.sh, assemble_1228.py, plot_1228.py; also in tools/k0_dense/proca_slow.
