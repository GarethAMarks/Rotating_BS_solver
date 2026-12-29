# Non-axisymmetric modes of mini and solitonic stars, dense traces of 29 December

Convention exp(i(k phi - chi t)), Im chi > 0 grows, mu = 1, kappa = 8 pi.

- `mini_k_dense.csv`: m = 2, 3, 4, 6, every growing sector 1 <= k <= m+1 except k = 2 (and m = 5), which are in `k_dense_1224/mini_k_branches.csv`.
  About 100 stars per branch, omega 0.993 to 0.50 (m = 2: to omega_min = 0.5123). Backgrounds: `k0_dense_1224/backgrounds`.
- `solitonic_k_dense.csv`: sigma_0 = 0.05, m = 1-4, k = 1 to 3, 6, 9, 11. `branch` = slow where the rate has dropped below 1e-3 (gravitational-wave driven part).
  `zone` is the grid used (R 600 to 60 for omega 0.998 to 0.57, then 150). m = 1 backgrounds are in `k0_dense_1224/backgrounds`, m = 2-4 in `backgrounds/` here
  (folder names: `dn` runs from omega = 0.80 towards 1, `up` towards small omega).
- `raw/modes.tgz`: output of every run, with logs, including those replaced (`old24`: LMAX 24-36, too low for compact stars) and the resolution tests (`lt`, `tt`).
- `raw/scan.tgz`: single-star searches that gave the start values and the highest growing k.
- `scripts/`: copies of `tools/k0_dense/solitonic_k` and `kbranch.py`.

Accuracy: mini 0.1-1% (m = 6 compact end 1-2%, m = 2 below omega = 0.52 about 2%). Solitonic about 1% above omega = 0.72 and 1-3% below; the resolution of the angular basis decides, see README in the tools folder.
Zone 6 is the finest basis (LMAX 46, needed for m = 4 at low omega and around the minimum of its bar-mode rate; LMAX 34 is up to 27% off in the rate there).
