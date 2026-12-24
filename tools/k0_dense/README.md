# Dense k=0 fundamentals of the mini m=2..6 families (24 December)

- `mk.sh`, `mka.sh`: backgrounds, one per omega step or arclength step (`BS_PROFILE_EACH=1`).
- `followL.py`: `open_problems_1223/follow.py` with the truncated angular basis (`LMAX`, `NTH=LMAX/2+4`; `LMAX=0` is square collocation).
- `lane.py` follows one leg, `single.py` solves single stars near the zero of chi^2, `sched.py` runs a queue of lanes within the memory limit.
- `assemble.py` builds `k0_mini_m*_fundamental.dat` and `k0_mini_dense.csv` (grid of each star included); `plot_k0_dense.py` draws the figure.

Grids that worked (Ns, R, b, LMAX): omega > 0.98: 160, 900, 5, none; 0.90-0.98: 120, 250, 4, none; 0.75-0.90: 120, 120, 4, m+18;
0.62-0.75: 100, 60, 4, 28; below 0.62 (m >= 3): 110, 90, 4.5, 32-38; below 0.56: 150, 90, 5, 26-38. m=2 past M_max: 140, 20, 6, 26.
For compact stars check Ns, the central spacing, LMAX and R separately: R = 30 shifts m=6 by 0.5-1%, and R = 60 b = 4 makes the m=2 growth rate
run away below omega = 0.54. The shell scripts use the paths of the container they ran in.

m=1 quartic (lambda=100) and solitonic (sigma_0=0.05): `trackR.py` is `followL.py` with an outgoing or decaying condition on the scalar at the outer ring,
iterated in chi, needed where |chi| comes close to 1 - omega (solitonic, omega 0.72-0.80). `assemble_m1.py` lists which run supplied which stars, `plot_k0_m1.py` draws the figure.
Grids (Ns, R, b, LMAX): quartic 120, 60-250, 4, 0-16; past omega_min 150, 30, 6, 16 with ORD=8; past the mass minimum 160, 20, 8, 18 with ORD=10.
Solitonic: 120, 60-350, 4, 12-16 for omega > 0.7; below 0.6 use DAMP=.2, R 40, b 2.5-3, LMAX 28-34 and points clustered at the star surface (RC = radius of the surface, RW=.1, RA=.5);
unstable branch Ns 120-150, b 4-4.5. LMAX 34 with Ns 120 takes 6-7 GB. Between omega = 0.154 and the mass maximum (0.1308) no grid tried converges.

## Mini k != 0 branches (m=5 k=1, 3-6; k=2 for m=2-6, two branches for m=2 and 3)

- `kbranch.py` traces one branch from a start value, on five grids (leg c, b, a towards omega = 1, d, e towards the compact end); it resumes after an interruption.
- `m2end.py` redoes the m=2 branches below omega = 0.56, where the kbranch grid leaves the centre unresolved (growth rates off by up to a factor 2 below 0.515).
- `assemble_k.py` joins the legs into `mini_k_branches.csv`; `plot_k_dense.py` draws the figure.
- Branch names for m=2, 3: bar1 is the slower and bar2 the faster k=2 branch at omega near 0.6. Compact legs take 4-6 GB each: two at a time in 15 GB.
