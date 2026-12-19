Drivers used for the rotating Dirac star mode campaign (Dec 2026); paths point at the cloud work
folder /home/user/work/dirac (bg/<tag>/w<omega>/bs2d.dat, out/). Tags d1, d3, ... = m_azimuthal 1, 3, ...
(m = 1/2, 3/2, ...). Results and backgrounds: project files quasi_radial_modes/data/dirac/; write-up:
section "Dirac stars" of quasi_radial_modes.tex.

- bgchain.sh: omega-continuation chain of backgrounds; bumpchain.sh: seeds m+1 from m at omega=0.75.
- trace.py: eigenvalues near a target, following a mode along omega (env KAZ via argv, PF, GSRC, DAMP).
- scan_k2.py: k=2 multi-target scan (env TGTS). collect.py build: dirac_modes.csv. dirac_modes_fig.py: figure.
