# Dense k=0 fundamentals of the mini m=2..6 families (24 December)

- `mk.sh`, `mka.sh`: backgrounds, one per omega step or arclength step (`BS_PROFILE_EACH=1`).
- `followL.py`: `open_problems_1223/follow.py` with the truncated angular basis (`LMAX`, `NTH=LMAX/2+4`; `LMAX=0` is square collocation).
- `lane.py` follows one leg, `single.py` solves single stars near the zero of chi^2, `sched.py` runs a queue of lanes within the memory limit.
- `assemble.py` builds `k0_mini_m*_fundamental.dat` and `k0_mini_dense.csv` (grid of each star included); `plot_k0_dense.py` draws the figure.

Grids that worked (Ns, R, b, LMAX): omega > 0.98: 160, 900, 5, none; 0.90-0.98: 120, 250, 4, none; 0.75-0.90: 120, 120, 4, m+18;
0.62-0.75: 100, 60, 4, 28; below 0.62 (m >= 3): 110, 90, 4.5, 32-38; below 0.56: 150, 90, 5, 26-38. m=2 past M_max: 140, 20, 6, 26.
For compact stars check Ns, the central spacing, LMAX and R separately: R = 30 shifts m=6 by 0.5-1%, and R = 60 b = 4 makes the m=2 growth rate
run away below omega = 0.54. The shell scripts use the paths of the container they ran in.
