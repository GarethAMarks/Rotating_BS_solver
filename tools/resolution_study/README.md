# Resolution study for the mode solver (19 Dec 2026)

Ladder of mode-grid resolutions (Ns, Ntheta, R, b) and background grids for 13 stars
(Dirac, Proca, mini, solitonic), used to derive the resolution rule of thumb in
`sec_resolution.tex` (section "Resolution requirements" of the running notes).

- `ladder.py jobs.txt N` runs `tools/eig_spec.py` once per job line (`tag bg k target Ns Nth R b [ENV=val]`), N in parallel.
  Paths in `jobs*.txt` point at the cloud work folder and project files; edit them to rerun.
- `analyse.py` picks the eigenvalue nearest the target (gauge violation < 0.05); `props.py`, `bgdiag.py` read star
  properties (R99, C, light rings; matter width and fall-off from bs2d.dat); `table.py` builds the error table
  (reference: Richardson of Ns 160/200) and `resolution_ladder.json`.
- `resolution_fig.py` draws `docs/linear_perturbations/figures/resolution_rule.pdf` from the json.
