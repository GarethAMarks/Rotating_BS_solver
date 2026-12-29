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
- 29 December, the other sectors of m=2, 3, 4, 6: jobs in `kbranch_jobs_1229.txt`, LMAX 18-24 (+ m+k-8 where positive), table `k_dense_1229/mini_k_dense.csv`. LMAX 24 is
  too low for small k at m=6 below omega = 0.60 (rate 4% low for k=1 at 0.50): redone with 32-33 (legs `g`). `plot_k_1229.py` draws both figures.

## Solitonic k != 0 branches, m=1-4 (29 December): `solitonic_k/`

- `mks.sh`, `mks.jobs`: arclength backgrounds, sigma_0 = 0.05, both ways from omega = 0.80. `up`/`dn` in their folder names are the wrong way round (dn goes to omega = 1).
- `st.py`: traces one branch through frequency zones with `trackR.py` (outgoing scalar; now with the azimuthal number in `K`), continues after an interruption, at most two compact zones at a time.
  `jobs.txt` holds all start values, `one234.sh` and `w234.sh` run them, `z5.sh` continues below omega = 0.58 with the outer boundary at 150.
- `assemble_sol.py` joins the zones, `soltab.py` and `tab.py` write the LaTeX tables of the notes.
- `z6.sh M K WTOP WMIN`: the compact ends again with LMAX 46 (Ns 110, about 9 GB, one at a time). `fill.sh M K`: every star between omega = 0.64 and 0.76, across the sharp minimum of the bar-mode rate.
- LMAX decides the accuracy: 22 gives rates 20% off for m=3, k=2 at omega = 0.60 although the gauge violation is 1e-4. Needed: m+k+20 above 0.72, m+k+28 (or 34) below, 46 for m=4 below 0.58 and for m=3, k=2 below 0.49 (36 gives a rate 50% too high for m=4, k=2 at 0.45).
- Growing modes with |Re chi| of 0.4-0.5, matter fraction 1.00 and positions independent of k are box modes of the escaping continuum.

## Proca m=1 and Dirac m=1/2, k=0 (25 December)

- `mk_pd.sh`: arclength backgrounds with every star kept; `leg_pd.sh`: follows a mode over a leg with `followN.py` (`followL.py` extrapolating in the star number,
  so it passes omega turning points, and waiting for stars that are still being computed). The shell scripts use the paths of the container they ran in.
- `assemble_pd.py` joins the runs listed in `runs.txt` (kept with the data); `plot_k0_pd.py` draws the figure.
- Grids (Ns, R, b, N_theta), LMAX=0: omega > 0.97: 160, 600-900, 5, 8; 0.93-0.97: 120, 250, 4, 8; Proca 0.78-0.93: 120, 120, 4, 8 and 0.62-0.78: 120, 40, 4.5, 10; 0.56-0.62: 120, 30, 4.5, 10;
  around and past M_max: 140, 25, 7.25, 8. Dirac 0.83-0.93: 120, 100, 4, 8; to about star 80 past omega_min: 120, 40, 5, 8; spiral: 150, 25, 7, then 150, 20, 8.5. Proca: LC=1 LD=.5.
- Too weak a clustering (b=5 in the Dirac spiral, b=4.5 past the Proca M_max) makes the growth rate fall smoothly towards zero with overlap 1 and a small gauge violation: check b.
- Next to a zero of chi^2 start from both sides; the shift must not come within about 1e-3 of chi=0.
- Memory: 2.5-4.5 GB per mode run, 5 GB peak for a 400x31 Dirac background; three mode runs at a time in 15 GB.

## Proca m=2, k=0, 1, 2 (25 December)

- Backgrounds and traces as for Proca m=1 (`mk_pd.sh`, `leg_pd.sh`, the latter with k as last argument); `assemble_k_p2.py` joins the runs listed in `runs_p2.txt` (kept with the data), `plot_k_p2.py` draws the figure.
- Grids (Ns, R, b, N_theta), LC=1 LD=.5, undamped, ORD 6: omega > 0.94: 160, 700, 5, 8; 0.89-0.94: 120, 250, 4, 8; 0.80-0.89: 120, 120, 4, 10; 0.60-0.80: 120, 60, 4, 10; 0.434-0.60: 110, 40, 5, 10;
  below: 130, 40, 7, 10 (k=0 from 0.457). With b=5 the k=2 growth rate turns round below 0.42 and rises to 0.1, and k=0 drops too fast below 0.457; even b=7 loses k=0 below 0.417.
- Growing solutions with |Re chi| > 1 - omega and Im chi changing with R belong to the outer boundary.

## Proca m=3-6, k=0 to m+2 (26 December)

- `trace.py M BRANCH K CHI0 STEP up|dn` follows one branch from omega=0.72 outwards on three grids per side (table inside), `fill.py` any run of stars on one grid (also the grid checks),
  `scanL.py` searches a sector with the truncated basis and the gauge-misfit test, `assemble_k_high.py WORKDIR OUT.csv 3 4 5 6` joins the runs (`drop.txt` lists stars to leave out),
  `plot_k_high.py` draws the figure and `tabrows.py` writes the rows of the tables in the notes. Paths are those of the container they ran in.
- The truncated angular basis (LMAX 16-28, NTH=LMAX/2+4) is 5-10 times faster than square collocation at m >= 4 and more accurate: m=5 k=5 at omega 0.72, gauge violation 2e-4 in 26 s against 6e-3 in 117 s.
- k=0 needs more functions at the compact end: LMAX 20 loses the m=5 mode below omega 0.45 (it falls to 0.001; LMAX 26 gives 0.008). Compare gauge violations between grids.
- Search k up to at least m+2 at a compact star: k=m+1 and m+2 grow only below omega 0.5-0.7. A mode with Re chi close to another branch changes identity through avoided crossings; follow it with every star.
- Radial grids can be small for m >= 5 (65 points changes chi by 1e-5 against 90), which keeps a run at 3-4 GB.

## Dirac m=3/2 to 11/2, all k (26-27 December)

- `dirac/traceD.py L BRANCH K CHI0 STEP up|dn` (L = 2m) follows one branch from omega = 0.70 on three grids per side (table inside), `dirac/fillD.py` runs any stars on one grid,
  `scanL.py` searches a sector, `assemble_dirac.py WORKDIR OUT.csv 3 5 7 9 11` joins the runs, `plot_k_dirac.py` draws the figure and `tabrows_dirac.py` writes the table rows.
- Truncated angular basis with 14+2l to 18+2l functions (l = m-1/2), Ns 70-120, R from 700 (diffuse) to 25-40 (compact), undamped, ORD 6: 2-3 GB and 20-60 s per star, three or four runs at a time in 15 GB.
- m=3/2 past omega_min needs b = 7 to 8.5. k=0 of m >= 5/2 is lost at the compact end (it drops to zero at a grid-dependent star without a mass maximum); b = 10 with R = 20 is worse.
- Near omega = 1 plot chi/(1-omega): it is smooth, so a jump to another branch shows at once.
- k=2 of compact stars (28 December): the outer boundary must lie beyond about two wavelengths 2 pi/|Re chi| of the gravitational wave, otherwise reflection makes the growth rate ripple by
  several per cent along the family and turn up at the end. Use `dirac/fdO.sh NAME L K CHI0 NS R B LMAX FROM STEP TO`, which calls `dirac/traceO.py` (outgoing condition on the spinor, needed when
  |Re chi| > 1-omega), with EQUIL=1, ORD=8 and the radial map RMIX=a,q (ds/dr ~ 1/sqrt(r^2+a^2) + q): m=3/2 RMIX=.006,.07 NS=130 R=80 LMAX=18; 5/2 .03,.04 120 100 18; 7/2 .1,.03 110 100 24;
  9/2 .15,.03 110 100 26; 11/2 .2,.03 110 100 28 (10 GB: alone). The parameter a is about a tenth of the radius of the ring where the mode sits.
- k=0 of m=3/2 past omega_min: `followN.py` with EQUIL=1 ORD=10 NS=100 RMAX=25 BSTR=9 LMAX=20. Beyond star 80 (phi_max .122) the k=2 mode sinks into a crowd of modes of the redshifted core at Re chi = 2 W(0).

## Slow modes driven by gravitational waves (26 December)

- `sweepP.py` lists the modes near a set of shifts with energy sign and flux (Proca and Dirac), `assemble_slow.py` and `plot_slow.py` make the table and figure of Proca m=1.
- The canonical energy is in `../open_problems_1223/canonical_energy_proca.py`: with the phase exp(-i chi t), E = -Re(chi) N and 2 Im(chi) N = -F.
- Dirac: `../open_problems_1223/canonical_energy_dirac.py`; `slow_dirac.py` classifies the modes and draws the figure (27 December: none of negative energy for m=1/2).
- Dirac with a truncated angular basis: `followL.py` now makes the highest degree belong to the lower spinor components (LMAX or LMAX+1). Otherwise a ladder of false real modes
  fills |chi| < 1-omega and the search misses physical ones. `LPAIR=0` restores the old basis; growing modes traced with it change by less than 1e-6 (checked for m=3/2 k=1 and m=9/2 k=6).

- Proca m=1, 28 December: `trackP.py` follows a mode with a radiating (WKB) condition on the vector field and gives the flux rate with the eigenvalue; `trk.py` runs it along the family,
  `dilute.py` scales the grid to each dilute star, `rebg.sh` (parameters `rebg.par`) solves a background again on a finer grid, `assemble_1228.py` and `plot_1228.py` make the table and figure.
- Below omega = .63 the closed box is wrong by up to a factor of 2-20. Use `RMIX=a,q` (radial spacing ~ sqrt(r^2+a^2), plus a uniform part q) and `EQUIL=1`: `RMIX=.4,.1 NS=140 RMAX=100 LMAX=14 NTH=11`, check with
  `RMIX=.3,.06 NS=170 RMAX=150`. 4 GB per run; three at a time. `GROW=1` keeps the growing member of a resonance.
- Dilute stars: only the flux rate is meaningful (rounding error 1e-12 to 5e-10 in the eigenvalue), RMAX = 14/|Re chi|, `LMAX=8 NTH=8 NS=280`, and backgrounds with 61-121 angular points for omega > .97.

## Quartic m=1-6 (lambda=100), k=0 to m+2 (27 December)

- `quartic/mkq.sh`, `family.py`: arclength backgrounds with every star kept, numbered from omega=1 inwards. `quartic/scanq.py`: sector survey (truncated basis, gauge-misfit test).
  `quartic/traceQ.py M BRANCH K CHI0 OMEGA0 [up|dn|both] [WMIN] [WMAX]` follows a branch, changes the grid with omega and solves the last two stars of each grid again on the next one;
  `quartic/worker.py` works through a job list, `one.sh` solves a run of stars on one grid, `jump.py` prints a branch with its jumps and grid overlaps.
  `quartic/assembleQ.py`, `plotQ.py`, `tabrowsQ.py`: table (`drop.txt` with the data lists stars left out), figure, rows for the notes. Paths are those of the container.
- Grids are in `traceQ.py`. Compact stars (omega <~ .49) need LMAX = m+k+26: with LMAX 24 the m=4 k=2 growth rate at omega .48 is three times too small, while the radial clustering does not matter there.
  m=1 and m=2 near and past omega_min need b = 6.5-7; b = 4.5 gives false growth of .1.
- The spectra of compact stars are crowded: with steps of 6 stars the overlap tracking changes branch without a warning. Use at most 3 (2 below omega .487) and DISTW=5.
- Memory: 4-5 GB per run on the compact grids, three at a time in 15 GB. A fourth makes all of them die in turn.
