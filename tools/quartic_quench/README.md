# Which quartic stars are linearly stable (23 Dec 2026)

- `weak_field/`: Gross-Pitaevskii-Poisson solver with the full Bogoliubov spectrum. `gpp.py` (solver), `val.py` (checks), `scan.py m Nr Nl a:b:n tag [kmax]` (env `CUT`),
  `modes.py m lt M k,..` (modes with energy sign), `thr.py` (merge, thresholds), `fig.py`. Coupling `lt = lambda M^2 / 8 pi`.
- `gr/`: full GR. `bg.sh` / `chain*.sh` make stars; `survey.py` searches a sector; `ritz.py` one shift, unfiltered; `neg.py` canonical energy and flux;
  `audit.py` lists converged growing modes with no gauge-violation cut; `export.py` writes the csv. The `q*.sh` files are the queues as run and hold machine paths.
- `survey.py`, `ritz.py` and `neg.py` import from `tools/open_problems_1223/`.
- `gr/sweepL.py` (use this one for new work): all modes of a sector near one shift, with canonical-energy sign and flux. It projects the equations on a truncated
  Legendre basis, because square collocation is nearly singular when m + k exceeds about 10 (sawtooth eigenvectors, wrong energy signs, bad linear solves, spurious growth).
  `fastmat.py` halves the assembly memory. `jobp.sh STAR K GRID` holds the settings of each grid, `missing.py` lists planned sectors without data, `sched.py` runs them
  within a memory budget, `match.py` matches modes between grids, `pairs.py` lists resonances, `tabs.py` and `figs.py` make the table and figures. `scan5.sh`, `scan6.sh`:
  neighbouring couplings. The shell files and `match.py`, `missing.py`, `sched.py` are the ones used and expect to run in a work directory with `cp/` and the star folders.
- Heavy stars (m = 5, 6) need R = 220 or more for |Re chi| above about .04: grids W, V, U, T, Q of `jobp.sh`. `near.py` merges them and lists resonances and near misses, `dw.sh` repeats a window on a second large grid,
  `pairtab.py` compares the two, `cover.py` checks the frequency coverage for gaps, `inside.py` lists modes without a partner between grids. Run `near.py`, `match.py`, `inside.py`, `tabs.py`, `pairtab.py`, `figs.py` in that order.
- `weak_field/negcount.py`: number and range of negative-energy modes per sector.
- The poor convergence of even k = 1 in `survey.py` came from those linear solves, not from the translation pair as first thought.

Data: `docs/linear_perturbations/data/quartic_quench/`; raw files and stars in the project folder `quasi_radial_modes/data/quartic_quench/`.
