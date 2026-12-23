# CSD3 run: k=0 fundamentals of compact solitonic (sigma0 = 0.05) m=3 and m=4 stars up to the mass maximum

Approved by Gareth 23 December 2026. Same environment as csd3_pkg (python with numpy, scipy and MKL PARDISO). MKL is required here.
Ten stars, one whole node each: sm3_w0.30, sm3_w0.25, sm3_w0.20, sm3_w0.143, sm3_Mmax (omega 0.117395),
sm4_w0.30, sm4_w0.25, sm4_w0.20, sm4_w0.148, sm4_Mmax (omega 0.104536).
Run `BG=<star> bash ladder.sh`. Submit sm3_w0.25 first and check that its first output ends in "target ... converged"; then the other nine.
Largest grids: 400x32 and 300x40 (m=3), 400x36 and 300x44 (m=4). The m=2 job peaked at 60 GB at 400x32; expect roughly 60-120 GB.
Each star runs 5 grids x (damping 0 and 0.05) plus the residual-gauge spectrum. Finished cases are skipped on resubmission.
Send back out/ as one archive in this folder.

In the repository the scripts sit in tools/solitonic_1223_k0/ and use ../open_problems_1223/ and ../zpardiso.py. The backgrounds (bg/) are not
included; they are in the project folder, quasi_radial_modes/csd3_pkg_m34/bg/. Results: docs/linear_perturbations/data/solitonic_1223_k0_ladder.csv.
