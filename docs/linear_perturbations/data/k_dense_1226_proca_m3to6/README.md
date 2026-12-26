Proca m = 3-6 families, k = 0 to m+2 (26 December 2026): proca_m3to6_dense.csv has one row per star and branch; chi convention exp(i(k phi - chi t)), Im chi > 0 grows.
Branches k2a / k2b: the k = 2 modes with the larger / smaller |Re chi| at omega = 0.72 (bar1 / bar2 in current_modes.csv).
raw/raw_runs.tgz: every computed eigenvalue. p* = traces (letters u v w: omega > 0.72; a-d: below; x y: refinements), g* h* j* = grid and box checks, scan_* = searches with the gauge-misfit test.
drop.txt: stars left out of the table (jumps to other modes; k = 0 runs with too few angular functions or too weak clustering).
Accuracy at omega ~ 0.42: k != 0 growth rates 5%, k = 0 1% (m=3) to 5% (m=5); at omega >= 0.50 better than 1%. The small Im chi of k = 0 below omega ~ 0.45 is not resolved.
backgrounds/: all stars. scripts/: code (repo: tools/k0_dense).
