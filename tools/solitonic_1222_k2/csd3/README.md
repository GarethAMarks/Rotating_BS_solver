# CSD3 test: k=0 fundamental of compact solitonic m=2 stars

Stars (bg/): sm2_w0.20 (T=0.035), sm2_w0.15 (T=0.016), sm2_w0.15_800x61 (same star, finer background, T=0.016),
sm2_Mmax (omega=0.12885, M=10.145, at the mass maximum; T=0.004, expect chi ~ 0).
Unpack: tar xzf backgrounds.tgz; ln -s ../../ tools  (eig_spec.py and rot_modes*.py live in tools/ of this repo). Run `BG=<star> T=<target> bash ladder.sh` on one Icelake node (needs numpy, scipy; MKL pardiso via zpardiso.py
if available, else SuperLU). Largest case 400x32 is ~4x the 160x20 case that used ~8 GB with SuperLU.
Question: does the lowest-gv eigenvalue near T converge (and gv fall) as N_s, N_th grow?
