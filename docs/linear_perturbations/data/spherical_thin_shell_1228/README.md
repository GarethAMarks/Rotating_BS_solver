Modes of spherical (m=0) solitonic boson stars with light rings, 28 December 2026. Code: tools/spherical_modes in the solver repository (its README explains each script).
Notes: quasi_radial_modes.tex, section "Spherical thin-shell stars with light rings".

- spherical_stars.csv   the stars. sigma0 and A0 in the convention of arXiv:2504.17775 (sqrt(2) x the solver's sigma, phi_max). a = light rings, b = light rings just formed, n = none, u = past the mass maximum (control).
- spherical_modes.csv   every frequency, e^{-i chi t}, Im chi > 0 grows; chi depends on l only (all |k|<=l), and -chi^* is a mode too. Im chi = 0 below the scalar threshold for l = 0, 1.
- spherical_counts.csv  winding-number count of growing modes with Im chi > 2e-5, and the number of modes with |Im chi| < 2e-5 counted and found.
- along06.json          lowest modes along the sigma_0 = .06 branch (left panel of the figure).
- raw/                  star pickles and one json per run: NAME_lL (modes), cnt_ (growing count), im_ (imaginary axis), hi_ (S08A06, scalar-radiating range), tr_ (light-ring modes). `upper` in NAME_lL files is a coarse count and is wrong for some l >= 20; use cnt_.
- To redo tables and figure: put raw/*.pkl and along06.json in a work directory, raw/*.json in out/, then run collect.py and plot.py.
The star pickles (raw/*.pkl) are only in the project files; background.py regenerates them.
