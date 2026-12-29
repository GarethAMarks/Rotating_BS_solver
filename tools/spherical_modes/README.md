# Modes of spherical (m=0) solitonic boson stars

One multipole l at a time, frequency-domain, with exact outgoing conditions outside the star; no gauge or constraint modes for l>=2.
Results and method: `docs/linear_perturbations/quasi_radial_modes.tex`, section "Spherical thin-shell stars with light rings".
Data: `docs/linear_perturbations/data/spherical_thin_shell_1228/`.

`sigma_0`, `A0` are in the convention of arXiv:2504.17775; the solver's `sigma`, `phi_max` are smaller by sqrt(2).
Perturbations go as e^{-i chi t}: Im chi > 0 grows. For a spherical star chi depends on l only (all |k|<=l) and chi, -chi^* come together.

Needs numpy, scipy, pypardiso (and sympy for the derive scripts, usetex + cmbright for the plot). Run in one work directory with `PYTHONPATH` set to this folder and `mkdir out`.

| script | what it does |
|---|---|
| `background.py NAME sigma0 R_start lapse [tol]` | solve one star, write NAME.pkl; `background.py family ...` tabulates a branch |
| `find_modes.py NAME l1,l2 XMAX [scale]` | all weakly damped modes with 0 < Re chi < XMAX; compares with the winding-number count in a strip around the real axis |
| `fix.py`, `count_modes.py NAME l XMAX` | re-solve badly converged modes; robust count of growing modes (this is the count to trust, not `upper` of find_modes) |
| `imaginary_axis.py NAME l1,l2` | growing modes with Re chi ~ 0 |
| `scalar_radiating.py NAME l XA XB` | the same where scalar waves escape (omega+chi > 1); keep XA, XB off the thresholds 1 -+ omega; FAC=.25 for a finer contour |
| `axial.py NAME XMAX ls`, `light_ring_modes.py NAME ls` | axial modes; trapped modes at large l |
| `along_branch.py` | lowest modes along the sigma_0=.06 branch |
| `make_bs2d.py NAME Nr Nth L OUT` | write the star as a restart file for the 2D solver |
| `collect.py`, `plot.py` | csv tables and the figure |
| `polar_modes.py` | library: `Star(bg,l,scale,linear)`, `.refine`, `.rate`, `.logdet` |
| `derive_l2.py`, `derive_l0.py`, `derive_l1.py` | sympy derivation; their outputs `polar_rhs_l*.py` were merged into `polar_rhs.py`. Run derive_l2 first |

Pitfalls
- The phase of det A turns fast (about 16 R_half per unit chi). Coarse contours slip by 2 pi and report false growing modes (2 or 4 at l >= 20).
- Two close real modes between two scan points are missed: the strip count shows it, bisect det A on the real axis.
- Always look at the last Newton step (stored last in each mode): 1e-6 is not converged and can have the wrong sign of Im chi.
- For l>=50 the integration starts inside the centrifugal barrier.
