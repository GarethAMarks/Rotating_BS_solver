# Proca k-sector campaign (k=1..4, m=1..6), 2026-12-19

- `fsk.sh "m w k" ...` blind growing-mode search at a star (calls `../fsearch.py`; env RES, KAZ, RMAX, BSTR, MAXIT).
- `verify3.py jobs.txt out.txt` checks each candidate (lines `m w k target`): base (NS,NTH), NTH+4, damping 0.3, gauge source 0.1.
- `track.py m k chi0 w1 w2 ...` branch continuation along a family (env TAG, LO, HI = "Ns,Nth").
- `q.sh`, `big.sh` sequential job queue / pause of a search lane (memory: at most ~14 GB; a 100x16 solve needs ~7 GB).
- `collect.py` -> proca_ksector_branches.csv; `plot_ksectors.py` -> proca_ksector_growth.pdf.

Paths assume the work directory layout runs/p{m}_w{w}/bs2d.dat, out/track, out/fsk. Key lesson: angular N_theta
(12 vs 16; 16 vs 20 for m=6) controls convergence; background resolution and N_s do not.
