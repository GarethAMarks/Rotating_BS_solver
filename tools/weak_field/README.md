# Shared weak-field spectrum of scalar, Dirac and Proca stars (26 December 2026)

Stars with the same l = m - s have the same chi/(1 - omega) as omega -> 1 (notes sec:weak_field).

- `sp.py l Nr Nl R`: full Newtonian spectrum (uses `quartic_quench/weak_field/gpp.py`), and the single-particle levels that give the modes of the other spin components.
- `mkd2.sh`: Dirac backgrounds towards omega = 1 (200x31 nodes are enough; 300x51 stalled at m = 9/2).
- `wsweep2.py TAG bg l k parity targets..`: modes of one diffuse star near the Newtonian frequencies, any matter; box R = 40/sqrt(1 - omega), 2.5 GB, 20-60 s. Dirac k = 0, m >= 5/2: `SQ=1 NTH=12` (the truncated basis mixes the fundamental with spurious modes). At most three at a time in 15 GB.
- `jobs.py`: writes the queues; `fit.py` (matching and extrapolation), `build.py` (tables), `plot.py` (figure), `extra.py` (growing modes without a Newtonian partner), `rad.py` (spherical scalar stars).

The scripts use the paths of the container they ran in. Data: `quasi_radial_modes/data/weak_field_1226/` in the project folder.
