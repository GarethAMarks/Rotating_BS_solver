# Which quartic stars are linearly stable (23 Dec 2026)

- `weak_field/`: Gross-Pitaevskii-Poisson solver with the full Bogoliubov spectrum. `gpp.py` (solver), `val.py` (checks), `scan.py m Nr Nl a:b:n tag [kmax]` (env `CUT`),
  `modes.py m lt M k,..` (modes with energy sign), `thr.py` (merge, thresholds), `fig.py`. Coupling `lt = lambda M^2 / 8 pi`.
- `gr/`: full GR. `bg.sh` / `chain*.sh` make stars; `survey.py` searches a sector; `ritz.py` one shift, unfiltered; `neg.py` canonical energy and flux;
  `audit.py` lists converged growing modes with no gauge-violation cut; `export.py` writes the csv. The `q*.sh` files are the queues as run and hold machine paths.
- `survey.py`, `ritz.py` and `neg.py` import `follow.py`, `krylov.py`, `gauge_content.py` and `canonical_energy.py` from `tools/open_problems_1223/`
  (branch `claude/project-thread-5ak5rn` until it is merged).
- Even k = 1: the translation pair near chi = 0.001i spoils convergence of wide sweeps. Use `ritz.py` with the shift near the one negative-energy mode.

Data: `docs/linear_perturbations/data/quartic_quench/`; raw files and stars in the project folder `quasi_radial_modes/data/quartic_quench/`.
