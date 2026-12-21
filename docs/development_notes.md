# Development notes (validation log)

The running log kept while the solver was developed: derivations, design decisions, every validation run and benchmark. Paths such as `runs/...` refer to run directories from the development working tree, which may not be included in the repository. The user-facing documentation is the top-level `README.md`.

---

# Rotating BS Solver (development log)

This repository now includes a **compile-ready residual solver prototype** for constructing boson-star solutions, starting with the spherical ($m=0$) baseline described in Appendix A of Siemonsen & East (2021) and Appendix B.1 of Kleihaus et al. (Ref. [62] in Siemonsen & East).

## Added scaffold components

- `main.cpp`: executable entrypoint
- `bs_params.h`: run configuration data model
- `params_io.h/.cpp`: parameter file reader (using `fill_parameter` from `mathutils`)
- `solver.h/.cpp`: spherical residual assembly + Newton-Krylov nonlinear solve (matrix-free Jacobian and restarted GMRES)
- `rotating_params.par`: parameter template for spherical + rotating roadmap
- `Makefile`: basic build and run targets

## Implemented equations and boundary conditions

The code currently:

1. Reads `rotating_params.par`
2. Builds a compactified radial grid using $\bar r \in [0,1]$
3. Initializes regular seed profiles for `{phi, metric_f, metric_l, omega_s, rho}`
4. Solves (iteratively) the **spherical** residual system:
	 - metric + scalar equations from Kleihaus et al. Appendix B.1, Eqs. (59)-(61)
	 - auxiliary equations from Appendix B.1, Eqs. (62)-(63)
	 - BCs from Eqs. (28)-(30) plus Appendix A auxiliary BCs (`omega` or `Q` continuation)

### Newton solver details

- Nonlinear method: damped Newton with Armijo backtracking line search
- Linear solve (`linear_solver`):
  - `banded` (default): finite-difference Jacobian assembled by coloring. Every residual at grid
    point $k$ depends only on fields at $k-2..k+2$, so perturbing every 5th point of one field
    at once recovers whole columns ($5\times n_{\rm fields}$ residual evaluations instead of
    $n_{\rm fields} N$). Fields are interleaved per grid point and solved with a banded LU.
    Couplings outside the band are added exactly as rank-1 (Woodbury) updates: the lapse-mode
    $\omega_s$ BC uses $f(0)$, and the arclength constraint row is dense (its derivative is
    exactly the tangent $t$).
    Central differences with step $\epsilon_{\rm mach}^{1/3}\max(|x_j|, 10^{-3}\,{\rm typ}_a)$,
    ${\rm typ}_a$ = max of field $a$. Forward differences (or an absolute step floor, which
    exceeds $f(0)\sim10^{-5}$ in compact stars) are not accurate enough for this
    ill-conditioned system and make Newton stall.
  - `direct`: dense FD Jacobian + dense LU. $O(N^3)$; kept as a cross-check (agrees with
    `banded` to ~10 digits).
  - `gmres`: matrix-free, unpreconditioned restarted GMRES.
- Convergence is tested componentwise: $|R_i| \le$ `rel_tol_residual` $\cdot s_i +$ `abs_tol_residual`
  for every row, where $s_i$ is the sum of absolute values of the terms entering $R_i$ (absolute
  FD stencils for derivatives). Round-off in $R_i$ is $\sim\epsilon_{\rm mach} s_i$, which grows
  like $1/h^2$ with resolution and like $1/f^2$ in the cores of compact stars, so a fixed
  absolute tolerance is unreachable there. A Newton stall (line-search failure, vanishing
  update) is accepted only if the same test holds with `stall_rel_tol`.
- A converged state with $\max|\phi| <$ `trivial_phi_tol` is rejected: $\phi=0$ with flat
  metric solves the system for every $\omega$.
- In `continuation_mode = omega`, the frequency field is treated as fixed and excluded from the Newton state vector.

### Continuation along a family (`continuation_mode = arclength`, default)

Pseudo-arclength continuation in the full discretized state $x$ (all fields, $\omega_s$ included).
From the model at `omega_target` one ordinary step of `delta_omega` gives a second point; then,
with $x_{\rm prev}, x_{\rm cur}$ the last two solutions,

$$
t = \frac{x_{\rm cur}-x_{\rm prev}}{|x_{\rm cur}-x_{\rm prev}|},\qquad
x_{\rm pred} = x_{\rm cur} + \Delta s\, t,\qquad
R(x)=0,\quad \langle t,\, x - x_{\rm pred}\rangle = 0 ,
$$

starting Newton from the extrapolated seed $x_{\rm pred}$. The constraint replaces the
$\omega_s$ boundary condition at infinity, so $\omega$ is an unknown. Each new model lies a
distance $\Delta s$ *ahead* of the last along $t$: turning points in $\omega$, $Q$ or $M$ need no
mode switching and the branch cannot be retraced (the old `omega` -> `charge` switching retraces
at the first $Q$ turning point it cannot pass, indefinitely). Steps whose secant turns by more than
`arclength_min_cos` are rejected; $\Delta s$ grows x1.5 when Newton needs <= 3 iterations,
shrinks x0.7 at >= 7 and halves on failure.

Continuation stops when the profile is no longer resolved, because the discrete branch then folds
back spuriously (the fold moves with `Nr`) and the continuation would follow it faithfully:
- `core_resolution_tol`: deep in the spiral the core shrinks onto $r=0$ in isotropic coordinates
  and $f$ varies across the first cell;
- `wall_resolution_tol`: thin-wall stars have a wall only a cell or two wide.
- `arclength_omega_max` (0: $m_B$): stop once $\omega$ rises to this value. Without it, an ascending leg
  creeps toward $\omega=1$ with $M\to0$ and the star growing without bound.
- `first_law_tol` (rotating solver only): consecutive models must satisfy $dM=\omega\,dQ$,
  measured as $|\Delta M-\bar\omega\Delta Q|/(|\Delta M|+\bar\omega|\Delta Q|+\bar Q|\Delta\omega|)$
  ($10^{-4}$ on resolved stretches). It catches spurious 2D branches that the profile indicators
  miss. For example, solitonic $\sigma=0.05$ at $400\times61$ shows fake "spirals" below $\omega\approx0.17$
  whose $\omega$ and $Q$ turning points coincide (local violation 5–95%). Grid noise, from a thin wall
  crossing cells, reaches a few percent, so the default is 0.05.
  On a violation the step is first halved up to `first_law_retries` (2) times; this can only
  postpone a stop, since on a sharply curving branch the midpoint rule's own error grows with the step.

Tested (vs independent shooting, see the 2026-10-29 notes): mini stars through
$\omega_{\min}$, $Q_{\min}$, $\omega_{\max}$, $Q_{\max}$ and the second $\omega_{\min}$ (`Nr = 1600`,
$M$ to ~1e-9); solitonic $\sigma=0.0424$ through $Q_{\max}\approx66$, $M_{\max}\approx10.3$ and four $\omega$
turning points (`Nr = 1600`, 40 s); KKLS through three $\omega$ turning points. At `Nr = 400` the
solitonic family stops at $\omega\approx0.23$ (wall resolution); use `Nr = 1600` for compact stars.

### Q-ball bootstrap + kappa continuation

- If `use_qball_bootstrap = 1`, the solver first attempts a flat-space (`kappa=0`) Q-ball shooting solve for Eq. (39), then maps that profile to the compactified grid.
- After that, it marches in `kappa` using `delta_kappa`, solving each stage with Newton-Krylov and using each converged stage as the next initial guess.
- Q-ball bootstrap is currently enabled only for potentials with attractive nonlinear terms: `kkls`, `solitonic`, `axionic`.
- For `mini` and `repulsive` there is no flat-space solution to continue from (at $\kappa=0$ the
  scalar equation is linear and only $\phi=0$ solves it), so the code skips the $\kappa$ ramp and
  solves directly at `kappa_target` from an analytic seed fitted to mini boson stars
  ($\phi(0)\approx(0.14+0.2\varepsilon^2)\varepsilon^2$, $1-f(0)\approx1.94\varepsilon^2$ with
  $\varepsilon^2 = 1-\omega^2/\mu^2$). This converges for $\omega/\mu \in [0.80, 0.98]$; start there and march in $\omega$.
- Whenever Q-ball shooting succeeds, the solver applies the exponential tail fit directly to the solved profile data (used for both seeding and output), then writes `qball.dat` with columns:
	- `r`, `phi`, `dphi`
	- `U` (potential density)
	- `grad_energy = (dphi)^2`
	- `time_energy = omega^2 phi^2`
	- `energy_density = grad_energy + time_energy + U`
	- `j_t = 2 omega phi^2` (Noether density for the flat-space shooting ansatz)
	- `shell_mass_density = 4 pi r^2 energy_density`
	- `shell_charge_density = 8 pi omega r^2 phi^2`
		- `phi_fit`, `dphi_fit` from the asymptotic model $A e^{-\beta r}/r$ (diagnostic fit columns)
	- Shooting now prefers the fundamental no-node branch by treating zero-crossing profiles as overshoots during bracketing/bisection.

### Potentials

`potentials.{h,cpp}` (shared): `mini`, `repulsive`, `solitonic`, `kkls`, `axionic` (Siemonsen & East
Eqs. 2-4) and `kleihaus`, $U=\lambda(\phi^6-a\phi^4+b\phi^2)$ (Kleihaus et al. Eq. 2; parameters
`kleihaus_lambda`, `kleihaus_a`, `kleihaus_b`, boson mass $\sqrt{\lambda b}$). `kappa_target = 0`
traces flat-space Q-ball families.

### Global quantities

- Mass: outside the star the metric is isotropic Schwarzschild, so
  $MG = 2r(1-\sqrt f)/(1+\sqrt f)$ evaluated at $r_{N-2}$ is exact (no $O(M/r)$ error); reported
  in units $G=\kappa/8\pi$ (so $G=1$ for $\kappa=8\pi$, and Kleihaus' tables at other $\kappa$ compare
  directly). At $\kappa=0$ the Komar mass is used.
- Komar mass $M_K = 4\pi\int(4\omega^2\phi^2/f-2U)\,l^{3/2}r^2/f\,dr$ (column `mass_komar`): agrees with
  the asymptotic $M$ to ~1e-8 (`Nr = 400`); equals the Q-ball energy in flat space.
- Charge: $Q = 8\pi r^2 \omega_s \partial_r\rho$ at $r_{N-2}$ (second-order accurate in $h$), and the
  volume integral $Q = 8\pi\omega\int l^{3/2}r^2\phi^2/f^2\,dr$ (column `charge_integral`, more accurate).
- Kleihaus et al. benchmarks reproduced: spherical cusps at $\kappa=0.4$ and $1$ ($Q$, $M$ to 5e-5 - 4e-4);
  flat Q-ball at $Q=410$: $\omega=0.59331$, $M=294.09$ (independent shooting: identical to 1e-5; the
  paper's 0.5927 / 293.8 differ by 1e-3, consistent with its stated precision).
- Validated against an independent areal-coordinate shooting code: for mini stars
  $M$ agrees to $\sim10^{-6}$ and $Q$ to $\sim10^{-5}$ at `Nr = 400` (e.g. $M_{\max}=0.63289$ at $\omega=0.85$).

### Notes on correction handling

- Siemonsen & East explicitly list corrections to the **axially symmetric** equations in Kleihaus et al. (their Appendix A, Eqs. (20)-(21)).
- The present implementation is intentionally the spherical baseline (B.1), which is the recommended seed stage before the full rotating 2D system.
- For `continuation_mode = omega`, `omega_s` is enforced as constant at the target value.
- For `continuation_mode = charge`, the asymptotic charge condition
	$$
	8\pi r^2\,\omega_s\,\partial_r\rho\big|_{\infty}=Q
	$$
	is enforced in the boundary residual.

## Rotating stars (`sequence_mode = rotating`)

`rotating_solver.{h,cpp}`: stationary axisymmetric stars with azimuthal number `m_azimuthal` on an
`Nr` x `Ntheta` grid, $\bar r\in[0,1]$ x $\theta\in[0,\pi/2]$ (equatorial symmetry).

- Metric $ds^2=-f\,dt^2+\frac{l}{f}[g(dr^2+r^2d\theta^2)+r^2\sin^2\theta(d\varphi-\frac{W}{r}dt)^2]$,
  $\Phi=\phi(r,\theta)e^{i(\omega t+m\varphi)}$. Unknowns $f,l,g,W,\phi$ per node plus the scalar $\omega$,
  closed by one constraint row: fixed $\omega$, fixed $Q$ (`charge_target`), or pseudo-arclength.
- Field equations: Kleihaus et al. B.2 + Siemonsen & East corrections, **generated** by
  `tools/derive_rotating.py` (sympy) into `rotating_equations.inc` / `rotating_densities.inc`. The
  script derives the Einstein-Klein-Gordon system from the metric and proves (exact rational
  arithmetic) that the generated equations follow from it; the uncorrected f-equation fails (negative
  control); the $m=0$ reduction equals the 1D equations. Re-run it after any change to the equations.
- Radial grid: uniform in $\xi\in[0,1]$ with an analytic map $\xi(r)$; radial derivatives via
  $\partial_r=\xi'\partial_\xi$, $\partial_r^2=\xi'^2\partial_\xi^2+\xi''\partial_\xi$, quadrature $dr=d\xi/\xi'$.
  The map is $\xi=\big(\frac{r}{L+r}+\sum_k\beta_kB_k(r)/B_k(\infty)\big)/(1+\sum_k\beta_k)$. Each
  cluster $B_k'$ is a top hat on $[r_a,r_b]$ with $\tanh$ edges of width $\delta$ and holds the fraction
  $\beta_k/(1+\sum\beta)$ of the points.
  - `radial_grid = compactified` (default): no clusters, $L$ = `radial_scale`. $L=1$ is the original
    $\bar r=r/(1+r)$, reproduced to $10^{-12}$.
  - `radial_grid = adaptive`: the map follows the solution. On every $\theta$ ray it finds the outer
    wall of $|\phi|$ and the inner rise (the first
    half-peak crossing). A **wall cluster** covers the outer walls of all rays, and a **core cluster**,
    symmetric about $r=0$, covers the inner rise. That rise becomes a spike in strongly relativistic
    cores, which reach $f(0)\sim10^{-4}$.
    - The outer wall is the steepest descent in $\ln r$ beyond the ray's peak, the maximum of
      $-r\,\partial_r|\phi|$, with thickness $2|\phi|/|\partial_r\phi|$ there. A half-peak criterion
      fails deep in the spiral: once the central spike exceeds twice the plateau, its own flank is
      taken for the wall and the map jumps.
  - `radial_cluster_fraction` (0.4) of the points go to the clusters. They are shared in proportion
    to how many thicknesses each spans, with at least 16 points each.
  - $L$ = `radial_scale_ratio` (0.5) × the outer edge of the wall cluster.
  - The map is refitted after the first solve, after every $\kappa$-ramp and $\omega$-march step, and
    after every arclength step. When it has drifted by more than `regrid_tol` (0.1, relative to the
    cluster width or $L$), the solver interpolates the states (6-point Lagrange in the old $\xi$) and
    re-converges them. In arclength mode both secant ends are re-converged, each with the arclength
    constraint through its interpolated state, which stays well posed at folds. If a re-solve fails,
    the old grid is kept.
  - The first-law residual on adaptive grids is $10^{-4}$–$10^{-3}$ on resolved stretches, so
    `first_law_tol = 0.01` is the useful setting there.
- **Ergoregion** (`ergoregion = 1`): the column `ergo_gtt_max` holds the largest
  $g_{tt}=-f+l\sin^2\theta\,W^2/f$ on the grid (after `light_rings`, before Proca's `lorenz`). A
  positive value means $\partial_t$ is spacelike somewhere, i.e. there is an ergoregion. For models
  that have one, the log gives the equatorial ergosurface crossings as circumferential radii
  $R=r\sqrt{l/f}$ in units of $M$; a torus crossing the equator has an inner and an outer radius.
- **Restart** (`init_file = path/bs2d.dat`): starts from a profile written by an earlier run, on any
  grid, with the same matter and $m$. The fields are interpolated onto the new grid with 4-point
  Lagrange in $r$ and $\theta$.
  - **Adaptive grids** reuse the radial map stored in the profile's header, so with the same `Nr` the
    nodes coincide. Without a stored map, the map is fitted to the profile in two passes. Refitting
    near a very compact core costs enough accuracy that Newton can fail.
  - **Continuation.** The profile's $\omega$ replaces `omega_target`. The arclength starts with a
    fixed-$\omega$ step **against** the sign of `delta_omega`, back where the family is single valued,
    and then continues forward. A forward step next to a fold can fail or leave the branch. Keep
    `delta_omega` small near folds; 0.0002 worked at the end of the Proca family.
  - With `write_bsdata_per_step = 1` (the default), `bs2d.dat` is rewritten after every accepted
    model, so a failed run leaves its last good model as a restart point.
  - Use a restart to carry the end of a family onto a finer grid without re-tracing it.
- **Light rings** (`light_rings = 1`): every model's equatorial light rings (circular photon orbits)
  are counted, and the count goes into an extra `light_rings` column of `families2d.dat`. The log
  lists each ring's circumferential radius $R=r\sqrt{l/f}$ in units of $M$, as co- or
  counter-rotating with the star.
  - **Method.** On the equator $g_{t\varphi}^2-g_{tt}g_{\varphi\varphi}=l r^2$, so the angular velocities
    of tangential photons are $H_\pm=W/r\pm f/(r\sqrt l)$. Light rings are their critical points
    (Cunha, Berti & Herdeiro 2017), found as sign changes of $\Delta H$ along the grid and refined by
    a parabola. The frame-dragging sign $W/r$ decides co- versus counter-rotating.
  - **Off the equator** (`light_rings_offeq = 1`). Reflection symmetry only makes $\partial_\theta H=0$ on
    the equator; it does not forbid critical points of $H_\pm$ elsewhere, which come in mirror pairs.
    Topology does not forbid them either: rings are born as extremum + saddle pairs (Cunha, Berti &
    Herdeiro 2017), anywhere. With the lapse $N=\sqrt f$, $R=r\sin\theta\sqrt{l/f}$ and $\Omega=W/r$,
    $H_\pm=\Omega\pm N/R$ everywhere, so a ring off the equator needs $\partial_\theta\Omega=\mp\partial_\theta(N/R)$.
    Hence a **sufficient condition** for all rings to be equatorial: on every arc $r=$ const,
    $|\partial_\theta\Omega|<-\partial_\theta(N/R)$ for $0<\theta<\pi/2$ ($H_+$ falls and $H_-$ rises towards the
    equator). It holds if (a) $\partial_\theta N\le0$ (potential deepest on the equator), (b)
    $\partial_\theta R>0$, and (c) $|\partial_\theta\Omega|<N\partial_\theta R/R^2$; flat space has margin 0.
    The column `lr_eq_margin` is $\max|\partial_\theta\Omega|/(-\partial_\theta(N/R))$ over the grid. Two-lobe
    (odd-parity) stars violate (a), and their first rings are off the equator.
    - The search: $\nabla H$ in index space, winding around each cell from the second $\theta$ row to the
      equator; a cell whose equatorial edge holds an equatorial ring is skipped. A ring within one
      $\Delta\theta$ of the equator can be missed; the (r, θ) type of each equatorial ring flags a pitchfork.
    - **Results** (2026-12-20; data in the project files, `offeq_light_rings/`). Worst `lr_eq_margin` along
      each family, with (a) and (b) holding at every node: Dirac ground state 0.04, Proca $m=1$ 0.07, mini
      $m=1,2,3$ 0.11, 0.28, 0.37 (the last two to the extremal end), solitonic $m=1$ 0.21 (third
      branch). So all their rings are equatorial. Kerr in these coordinates stays at or below 0.071 up to
      $a=0.9999$. Two-lobe stars differ by family:
      - dipolar mini $m=1$: the first rings are off the plane, at $\omega=0.694$ (stable at
        $\theta\approx58^\circ$, saddle at $85^\circ$). The saddles reach the equator by
        $\omega=0.686$, as in Huang, Liu & Zhang, arXiv:2410.20867;
      - static dipolar Q-stars: the first rings are off the plane at $\theta\approx78^\circ$
        ($\omega=0.1555$);
      - dipolar Proca $m=1$: equatorial first, margin 0.52 even though (a) fails;
      - dipolar Dirac $m=\frac12$: equatorial only;
      - dipolar Dirac $m=\frac32$: no rings.
    - Test: `tools/test_offeq_lightrings.cpp` (Majumdar–Papapetrou di-hole: off-plane rings match a
      brute-force root search; single extremal RN hole: margin 0).
  - **Tests** (`runs/maptest/lrtest.cpp`):
    - Schwarzschild in isotropic coordinates gives $R=3.000000\,M$.
    - The Lense–Thirring exterior gives $3M\mp(2/\sqrt3)a$ to $10^{-6}$, the first-order Kerr photon
      orbits, with the correct labels for both senses of rotation.
- Discretization: 1D $\xi$ stencils, 5-point $\theta$ stencils with parity ghosts (axis: $\phi$ parity
  $(-1)^m$; equator: even). Boundary rows (Kleihaus Eqs. 28-32): origin $\partial_rf=\partial_rl=0$,
  $g=1$, $W=0$, $\phi=0$; infinity $f=l=g=1$, $W=\phi=0$; axis $\partial_\theta f=\partial_\theta l=\partial_\theta W=0$, $g=1$, $\phi=0$.
- Newton: colored central-difference Jacobian (25 colors x 5 fields; checked against a dense
  Jacobian to 1e-13 relative with `BS_CHECK_JACOBIAN=1` on small grids), sparse LU (vendored Eigen,
  `third_party/eigen`), componentwise convergence test as in 1D.
- Route: analytic torus seed at $\kappa=0$ (`rot_seed_amp`, `rot_seed_width`) -> $\kappa$ ramp
  (`delta_kappa`) -> $\omega$ march (`delta_omega`, stops at `charge_target` crossing) or arclength
  (`continuation_mode = arclength`; negative `delta_omega` starts upward), with the 1D resolution guards.
- Output: `families2d.dat` (kappa omega phi_max mass_komar mass_asym charge angmom angmom_asym
  residual its), `bs2d.dat` (i j r theta f l g W phi). $M$, $Q$, $J$ by quadrature of the generated
  densities; `mass_asym`, `angmom_asym` from $f$, $W$ at the outer radii ($\kappa>0$).
- Sign convention: with $\omega,m>0$ the pattern rotates toward $-\varphi$, frames are dragged that
  way ($W<0$) and Kleihaus' $J=-\int T^t{}_\varphi\sqrt{-g}>0$, so $W\to-2JG/r^2$ (their Eq. 17 has $+$).
- Validation: $m=0$ equals the 1D solver (flat and gravitating; to 1e-10 in $\phi$, 4th-order
  $\theta$-quadrature convergence); Kleihaus Table 2 rotating Q-balls at $Q=410$: $m=1$
  $\omega=0.69339$, $M=363.52$ (paper 0.6931, 363.4), $m=2$ $\omega=0.7958$, $M=415.26$ (paper 0.7940, 414.7),
  converged in resolution (100x21 vs 200x41 differ by 1e-4) -- the paper's values carry ~1e-3 errors, as
  for its $n=0$ entry, which an independent shooting code confirms; $J=mQ$; $|J_{\rm asym}/J|=1$ to
  the fit accuracy; first law $dM=\omega\,dQ$ to ~1e-5 along families.
- Gravitating rotating stars: Kleihaus' first $n=1$ cusps at $\kappa=0.1,0.2,0.3$ reproduced:
  $(Q,M,\omega)=(910.95, 516.49, 0.3395)$, $(236.99, 179.17, 0.4327)$, $(110.92, 99.23, 0.5095)$ vs the
  paper's $(910.9, 516.5, 0.340)$, $(237.2, 179.3, 0.4325)$, $(111.0, 99.3, 0.510)$ (the table's blocks are
  printed in the order 0.2, 0.3, 0.1). Komar vs asymptotic $M$: <= 2e-4 (100x21), 5e-5 (200x41).
  The second cusps lie on very compact backbending branches beyond the resolution guards at 200x41.
- Mini $m=1$ ($\kappa=8\pi$, started directly from the seed since there is no Q-ball):
  $M_{\max}=1.31547$ at $\omega=0.77259$ at both 100x21 and 200x41; literature 1.315 (Yoshida & Eriguchi;
  Grandclement, Some & Gourgoulhon 2014).
- Siemonsen & East (2021) m=1 stars at $\kappa=8\pi$ (their Table I; masses from the commented column
  of their tex source; route: rotating Q-ball at $\omega=0.9$ -> $\kappa$ ramp -> $\omega$ march with
  `rot_omega_stop` = target; repulsive: direct start at $\kappa=8\pi$):

  | model | grid | $\mu M$ | $J/M^2$ | $C^K$ | $C^Q$ | S&E $\mu M$, $J/M^2$, $C^K$, $C^Q$ |
  |---|---|---|---|---|---|---|
  | KKLS $\kappa=0.1$, $\omega=0.382$ | 100x21, 200x41 | 1.8555 | 0.913 | 0.336 | 0.294 | 1.86, 0.91, 0.333, 0.290 |
  | solitonic $\sigma=0.05$, $\omega=0.303$ | 200x41 / 400x61 | 1.7095 / 1.7098 | 1.360 / 1.363 | 0.174 | 0.144 | 1.71, 1.36, 0.169, 0.140 |
  | axionic $f=0.005$, $\omega=0.303$ | 200x41 / 400x61 / 600x41 | 0.6718 / 0.6666 / 0.6669 | 3.548 / 3.595 / 3.594 | 0.063 | 0.051 | 0.66, 3.59, 0.061, 0.049 |
  | repulsive $\lambda=500$, $\omega=0.897$ | 200x41 / 400x81 | 1.6193 | 0.642 | 0.083 | 0.082 | 1.62, 0.64, 0.077, 0.078 |

  $M$ and $J/M^2$ agree to the published digits once resolved (the axionic star, with structure on the
  scale $f$, needs >= 400x61; 800x81 exceeds this machine's 7 GB in the sparse LU). Compactness uses the circular radius containing 99% of $M$ / $Q$, as
  described by S&E; it agrees to 1% for the most compact (KKLS) model and is 3-9% high elsewhere
  (also for their Table II: solitonic $\sigma=0.1$ at $\omega=0.8, 0.4$: 0.089, 0.306 vs 0.08, 0.28;
  axionic $f=0.01$ at $\omega=0.8, 0.3$: 0.034, 0.196 vs 0.03, 0.19). No single radius definition
  (circular, proper equatorial distance, areal, coordinate) reproduces all of their values, so their
  compactnesses were presumably measured differently (e.g. on their evolution grid); $M$, $J$ are the
  definition-independent checks.
- Full solitonic $\sigma=0.05$, $m=1$, $\kappa=8\pi$ family (`runs/solitonic_sigma005/`: `setup.sh`,
  `run.sh`, `plot.py`). Arclength from the $\omega=0.9$ model in both directions, timed with the solver's
  own clock:

  | grid | $\omega$ range | models | time (down + up) | peak RSS | stop (down / up) |
  |---|---|---|---|---|---|
  | 200x41 | 0.273 – 0.9966 | 58 | 91 + 53 = 144 s | 0.45 GB | first law / wall |
  | 400x61 | 0.138 – 0.9996 | 103 | 622 + 443 = 1065 s | 1.95 GB | first law / wall |

  Features:
  - a Newtonian local maximum $M=0.3371$ at $\omega=0.9857$;
  - a minimum $M=0.1708$ at $\omega=0.880$;
  - then $M$ rises monotonically to 7.30 ($C^K=0.374$) at $\omega=0.138$.

  The two grids agree to $\le10^{-5}$ in $M$ and $J/M^2$ for $0.5\le\omega\le0.98$, and to $10^{-3}$ at
  $\omega=0.35$. Below $\omega\approx0.3$ the 200x41 profiles show grid noise, and at $\omega\approx0.26$
  they jump to a spurious branch.

  At 400x61 the first-law residual stays below $10^{-3}$ down to $\omega=0.25$ and below $10^{-2}$ down to
  $\omega=0.21$. Below that it is noisy at the 1–4% level, so treat $\omega<0.2$ as qualitative. Without
  the first-law guard, the 400x61 run continued into fake turning points at $\omega\approx0.13$–0.14.
  There $\omega$ and $Q$ turned together, so they are discretization artifacts, not physical cusps.
- The same family on the **adaptive radial grid** (`runs/adaptive/`: `compare.py`,
  `plot_compare.py`; `first_law_tol = 0.01`, `arclength_omega_max = 0.9996` on the up legs).
  Run time is from the solver's clock:

  | grid | time (down + up) | peak RSS | resolved range | $M$ at $\omega=0.303$ |
  |---|---|---|---|---|
  | uniform 200x41 | 91 + 53 = 144 s | 0.45 GB | $\omega$ 0.30–0.996, first branch only | 1.70953 |
  | uniform 400x61 | 622 + 443 = 1065 s | 1.95 GB | $\omega$ 0.21–0.9996, first branch only | 1.70984 |
  | adaptive 150x41 | 347 + 71 = 418 s | 0.57 GB | 0.9997 → $\omega_{\min}$ → second branch to $\omega\approx0.17$ | – |
  | adaptive 200x61 | 852 + 244 = 1096 s | 2.08 GB | same | 1.71014 (300x61: 1.71018) |

  - **Turning point.** The adaptive grids resolve it with first-law residual $\sim10^{-4}$:
    $\omega_{\min}=0.1298$, then $M_{\max}=7.634\pm0.001$ and the maximum compactness
    $C^K_{\max}=0.4162$. The family then turns into the second (unstable) branch.
  - **Agreement between adaptive grids.** 150x41 and 200x61 agree to $\le3\times10^{-4}$ in $M$,
    $J/M^2$ and $C^K$ from $\omega=0.9$ through the turning point and along the second branch to
    $\omega\approx0.165$.
  - **Diffuse end.** They also agree to $10^{-6}$ for $0.9<\omega<0.99$ and to $5\times10^{-4}$ at
    $\omega=0.9997$. There uniform 200x41 is 2% off and uniform 400x61 13% off.
  - **Accuracy at $\omega=0.303$.** Against the 300x61 adaptive value, adaptive 100x21 is
    $4\times10^{-4}$ off (17 s; the same as uniform 200x41). Adaptive 200x61 is $2\times10^{-5}$ off,
    10x better than uniform 400x61.
  - **Not converged.** Near the second branch's $\omega_{\max}\approx0.198$ and on the third branch,
    the two grids differ by 1–4%. The core is then a $\phi$ spike at $r\sim0.03$ with $f(0)\sim10^{-4}$.
    The descending runs continue there until a stop condition fires (150x41: first law at
    $\omega=0.161$; 200x61: step size at $\omega=0.177$), so those last ~15–20 models are not
    reliable.
  - **Cost.** The 200x61 adaptive factorization needs more memory than uniform 400x61, because the
    clustering adds fill-in.
- **Deep family with `ilut`** (`runs/deep/`: `segments.py`, `plot_deep.py`): adaptive 300x61 (1347 s,
  0.78 GB) and 400x81 (3878 s, 1.13 GB), descending legs, after the log-radius wall detection and
  the first-law retries. Before those two changes both grids stopped at $\omega\approx0.175$, on a
  map jump.

  | quantity | 300x61 | 400x81 |
  |---|---|---|
  | $\omega_{\min}$ | 0.12983 | 0.12984 |
  | $M_{\max}$ ($Q$) | 7.6307 (35.81) | 7.6338 (35.83) |
  | $C^K_{\max}$ | 0.4162 | 0.4162 |
  | $\omega_{\max}$ of the second branch | 0.19825 | 0.19818 |
  | end of the third branch: $\omega$, $M$, $C^K$, $\max\phi$ | 0.1676, 5.049, 0.393, 0.068 | 0.1698, 4.945, 0.393, 0.072 |

  Agreement between the two grids (median / max relative difference):
  - first branch: $M$ $8\times10^{-6}$ / $7\times10^{-4}$;
  - second branch: $2\times10^{-5}$ / $5\times10^{-4}$;
  - third branch down to $\omega\approx0.170$: $M$, $J/M^2$ and $C^K$ $3\times10^{-4}$ / $4$–$8\times10^{-3}$. The
    central spike amplitude $\max\phi$ converges only to 1–6% there.

  Light rings (`runs/lightrings/`, adaptive 150x41 and 200x61, `light_rings = 1`; `transitions.py`
  lists the onsets and `lr_check.py` re-derives the rings from saved profiles with a different
  derivative):
  - **Counter-rotating pair.** It appears on the first branch at $\omega\approx0.187$, $C^K\approx0.29$
    (both grids agree to the step spacing), before $\omega_{\min}$ and $M_{\max}$. The outer ring is
    born near $R\approx3.9M$ and settles at $3.82M$; Kerr with the same $J/M^2\approx0.7$ has its
    counter-rotating photon orbit at $R=3.82M$. Its stable partner moves deep into the core
    ($R\approx0.2M$).
  - **Co-rotating pair.** It appears on the third branch at $\omega\approx0.185$, $C^K\approx0.38$, inside
    the star ($R\approx0.3M$). Its two rings are close together, so their positions are only good to
    5–7%.
  - **Consistency.** Counts never flicker along the families, and the counter-rotating radii agree with
    the independent check to $\le0.2\%$.

  Both runs end where the discretization's own first law fails by ~2%, and halving the step does
  not reduce it ($f(0)\approx10^{-4}$, a $\phi$ spike at $r\approx0.04$). Going further needs finer core
  resolution.

### Proca and Dirac stars (`matter = proca | dirac`)

Free massive vector and spinor fields on the same Lewis–Papapetrou metric, following Herdeiro,
Perapechka, Radu & Shnir 2019 (arXiv:1906.05386; source in `papers/1906.05386_src/`). Units
$\mu = 1$, $G = 1$ ($\kappa = 8\pi$). Both models start directly at $\kappa_{\rm target}$, since
free fields have no flat-space solitons. A good seed is needed, see `seed_file` below.

**Metric equations** (`tools/derive_matter.py`). The scalar equations (Kleihaus B.2 plus the S&E
fixes) are fixed combinations $\sum c^X_{ab}(G_{ab}-\kappa T_{ab})$:
- $c^f$: $gl r^2/f,\ 2gWlr/f,\ g(W^2 l+f^2/\sin^2)/f$ on $tt, t\varphi, \varphi\varphi$, and $fr^2,\ f$ on $rr, \theta\theta$;
- $c^l$: $2lr^2,\ 2l$;
- $c^g$: $2g^2/\sin^2,\ -2g$;
- $c^W$: $2gr/\sin^2,\ 2gW/\sin^2$.

They are solved for symbolically, depend on the metric only, and reproduce the scalar equations
exactly (regression in the script). Swapping $T_{ab}$ gives the metric equations for any matter,
with the same elliptic structure.

**Proca** ($A = e^{i(\omega t+m\varphi)}(iV dt + H_1/r\,dr + H_2 d\theta + iH_3\sin\theta\,d\varphi)$,
fields `V H1 H2 H3`):
- **Equations.** The Proca equation itself, $\nabla_aF^a{}_b=\mu^2A_b$; its divergence gives
  $\nabla\cdot A = 0$ identically. Adding $\nabla_b(\nabla\cdot A)$ would make the system an elliptic
  vector wave equation, but it then admits $A=\nabla\chi$ with $\chi$ a Klein–Gordon bound state of the
  self-gravitating background. The solver found exactly such a spurious "scalar star" before this was
  removed.
- **Structure.** The $H_1$ and $H_2$ rows are curl-curl like ($H_{1,\theta\theta}-rH_{2,r\theta}$,
  $r^2H_{2,rr}-rH_{1,r\theta}$), so mixed-derivative stencils are needed (5×5 Jacobian box).
- **Parities.** $V, H_1 \sim (-1)^m$ and $H_2, H_3\sim(-1)^{m+1}$ on the axis; $H_2$ odd on the equator.
- **Diagnostic.** The Lorenz condition is reported as the `lorenz` column, max $|\nabla\cdot A|$ over
  max $\sum|$terms$|$.
- **Validation.**
  - Static spherical stars ($m=0$): $M_{\max}=1.0575$ at $\omega=0.878$; Brito, Cardoso, Herdeiro &
    Radu 2016 give 1.058 at 0.875.
  - $m=1$: compared with the paper's Table 1 below.
- **Linear solver.** With $m=0$ the $H_1$ row is algebraic and its diagonal passes through zero, so
  ILUT fails and `linear_preconditioner = lu` is needed. For $m=1$, ILUT works.

**Dirac** ($\Psi=e^{i(m\varphi-\omega t)}(\psi_1,\psi_2,-i\psi_1^*,-i\psi_2^*)$, $\psi_1 = P+iQ$,
$\psi_2 = X+iY$, $m = $ `m_azimuthal`/2; `tools/derive_dirac.py`):
- **Representation.** The ansatz is consistent only in a suitable $\gamma$ representation. Writing it
  as the fixed set of $u\mapsto -iS\bar u$ ($S$ swaps the 2-spinors) requires
  $S\bar\gamma^aS^{-1} = -\gamma^a$ for the legs carrying the phase ($t,\varphi$) and $+\gamma^a$ for
  $r,\theta$. The chiral form with $\sigma_1,\sigma_3,\sigma_2$ on $e_1,e_2,e_3$ satisfies this. The
  script checks $E_{\rm lower}=-i\,\overline{E_{\rm upper}}$ to $10^{-16}$ at curved-metric points;
  the standard chiral and Dirac forms fail.
- **Covariance check.** The spin connection $\Gamma_\mu = \frac14\omega_{\mu ab}\gamma^a\gamma^b$ is
  verified to be flat in flat space.
- **Unknowns.** `D1 D2 D3 D4` $=(P\mp X)/\sqrt2,\ (Q\mp Y)/\sqrt2$, in which the pole conditions are
  parities: $D_2 = D_4 = 0$ on $\theta = 0$, $D_1, D_3$ even. The rows are Cauchy–Riemann pairs in
  $(\ln r,\theta)$.
- **Stress tensor.** $T_{ab}=-\frac i2[\bar\Psi\gamma_{(a}D_{b)}\Psi - D_{(a}\bar\Psi\gamma_{b)}\Psi]$ with
  $\bar\Psi = -\Psi^\dagger\gamma^0$, which gives positive $j^t$ and energy.
- **Three discretization points**, each found by a failed consistency check:
  1. **Checkerboard modes.** Centred differences of a first-order system leave the node-to-node
     sawtooth free. Each Cauchy–Riemann pair therefore uses forward $\partial_r$ with backward
     $\partial_\theta$ in one row and the reverse in the other, which behaves like a staggered grid.
     Fourth-difference dissipation (`dirac_dissipation`) was tried and is off by default.
  2. **Translation zero mode and reflection.** On the full $\theta\in[0,\pi]$ the star can slide
     along the axis, and Newton stalled on that zero mode. The solver therefore uses $[0,\pi/2]$ with
     the equatorial reflection $D_1(\pi-\theta)=sD_4(\theta)$, $D_2(\pi-\theta)=sD_3(\theta)$
     (`eq_partner_`; `dirac_parity` $= s = \pm1$). Because the mass terms carry the signs $+,-,-,+$
     in rows $D_1..D_4$, $D_1\leftrightarrow D_2$ is *not* a symmetry. A sympy check maps each full
     curved row onto its partner's row for the right pairing and none for the wrong one. A first
     version used $D_1\leftrightarrow D_2$; its runs, a spurious two-lobed configuration, are in
     `runs/dirac/obsolete_wrong_reflection/`.
     - $s=-1$: the ground state, an s-wave-like star with its density peaked at the centre and
       nearly spherical.
     - $s=+1$: a p-like state with opposite parity and a spherical-shell density.
  3. **Origin.** In flat space the half-angle pattern $D_1:D_2=D_3:D_4=\cos\frac\theta2:\sin\frac\theta2$
     has radial exponents $0$ and $-2$, so the regular spinor is *nonzero* at $r=0$. The
     $r$-weighted equations at $r=0$ lose $r\partial_r$ and fix only that ratio, not the amplitude;
     on the grid they pin $D=0$. The origin rows are therefore smoothness along rays: quadratic
     extrapolation from $i=1,2,3$. `dirac_origin_zero = 1` imposes the paper's $P=Q=X=Y=0$ instead.
- **Sign of $J$.** $J$ comes out negative ($J = -Q/2$), because the Dirac phase is the conjugate of
  the scalar/Proca convention.

**Results** (`runs/proca/m1`, `runs/dirac`, figure `runs/proca_dirac.png` from `runs/plot_proca_dirac.py`):

| | $M_{\max}$ (at $\omega$) | $J_{\max}$ | $\omega_{\min}$ | $M, J$ at $\omega_{\min}$ | $M=\mu Q$ at $\omega$ |
|---|---|---|---|---|---|
| Proca $m=1$, paper | 1.125 (0.562) | 1.259 | 0.469 | 1.086, 1.180 | – |
| Proca $m=1$, adaptive 200×41; end restarted on 250×41 | 1.1238 (0.546) | 1.2567 | ≤ 0.4661 (no turn yet) | at 0.469: 1.089, 1.186 | – |
| Dirac $m=\frac12$, paper ÷ 2 | 0.7545 (0.795) | 0.3945 | 0.680 | 0.599, 0.2845 | 0.6515 (0.692) |
| Dirac ground state ($s=-1$), 160×21 / 240×31 | 0.7539 / 0.7543 (0.80) | 0.3942 / 0.3944 | 0.6796 / 0.6795 | 0.586, 0.275 | 0.664 (0.696) |
| Dirac p-like ($s=+1$), 160×21 / 240×31 | 1.3075 (0.810) | 0.683 | 0.7000 | 1.008, 0.476 | 1.143 (0.712) |

- **Consistency.** On both families $J = mQ$ to $10^{-5}$ (Proca) and $|J| = Q/2$ to $10^{-4}$ (Dirac,
  first branches). For Dirac the Komar mass equals the ADM mass to $10^{-5}$, and the Proca Lorenz
  residual stays ≲ $10^{-4}$. A family stops when the first law $dM=\omega\,dQ$ is violated by more than
  `first_law_tol`.
- **Proca.** The family passes $\omega = 0.469$, where the paper stopped.
  - **200×41:** the first-law guard (3%) ends it at $\omega=0.4669$.
  - **250×41 restart** (`init_file`, `runs/proca/m1/hires_ext_250x41`, `hires_hop1`): restarted from
    the 200×41 model at $\omega=0.46898$, it continues to $\omega=0.4661$ ($M=1.0820$) and is still
    descending. The higher resolution lowers the first-law residual near the end from 1.4–1.9% to
    0.2–0.8%. $M$ agrees with 200×41 to $1$–$3\times10^{-4}$, and the Komar–asymptotic mass mismatch
    at fixed $\omega$ shrinks; it is $4\times10^{-3}$ at the ends of both grids.
  - **What stops it.** Arclength steps collapse ("step size underflow") once the core is ultra-compact:
    the first radial node is at $r\approx3\times10^{-4}$, and successive adaptive regrids perturb the
    secant. Restarting from the last model gains a few more models per hop.
  - **Memory.** 300×41 and 300×61 need more than 3 GB, mostly in the float-LU fallback, which is
    beyond this machine. 250×41 peaks at 2.1–3 GB.
- **Ergoregions** (`ergoregion = 1`; stars in the figure; onset interpolated where $\max g_{tt}$ turns
  positive):
  - **Proca $m=1$:** at $\omega=0.603$, $M=1.115$, before $M_{\max}$ and after the light rings
    (which appear at $\omega\approx0.71$). Near the end of the family $\max g_{tt}$ reaches 0.8, and
    the equatorial ergosurface extends from $0.02M$ to $2.4M$.
  - **Dirac ground state:** just past $\omega_{\min}$, at $\omega=0.683$, $M=0.560$, on the second
    branch. It first appears at $0.76M$–$1.56M$ on the equator.
  - **Dirac p-like state:** none on the traced part; $\max g_{tt}$ comes within $-0.008$ near
    $\omega=0.877$ and then recedes.
- **All three families** (`runs/onsets.png` from `runs/plot_onsets.py`): $M(\omega)$ for the solitonic
  scalar ($\sigma=0.05$, $m=1$; `runs/lightrings/a200x61_ergo`), Proca and Dirac (ground state)
  families, with the onsets of light rings (circles) and ergoregions (stars). The Proca curve now
  ends with the `runs/proca/m1/end_push` restarts (250x41 solid; 300x41 and 400x41 through
  $\omega_\mathrm{min}\approx0.4654$ dashed, past the 0.5% Komar/asymptotic-mass cut; inset):

  | family | light rings appear | ergoregion appears |
  |---|---|---|
  | scalar, solitonic | $\omega=0.188$, $M=4.62$ (before $M_{\max}$) | $\omega=0.134$, $M=6.93$ (second branch, past $\omega_{\min}=0.1298$) |
  | Proca $m=1$ | $\omega=0.713$, $M=1.050$ | $\omega=0.603$, $M=1.115$ (before $M_{\max}$) |
  | Dirac ground state | $\omega=0.703$, $M=0.680$ | $\omega=0.683$, $M=0.560$ (second branch, past $\omega_{\min}=0.680$) |

  In every family the light rings come first. Only for Proca does the ergoregion appear on the
  first branch.
- **Dirac ground state.** The paper's frequencies are reproduced exactly. Its $M$, $J$, $Q$ are all
  **twice** ours, i.e. a different effective $G$. Ours has the right weak-field limit: as
  $\omega\to\mu$ the ground state tends to the Schrödinger–Newton mass
  $M_{\rm SN}=\sqrt{(1-\omega)/0.16276}$ (ratio 0.998 at $1-\omega = 1.3\times10^{-3}$), as does the
  Proca $m=1$ family (ratio 1.0000 at $1-\omega=2\times10^{-5}$). A single spin-½ particle species in
  its s-state must have that limit. The paper's earlier spherical Dirac stars use two spinors, which
  would explain the factor 2. $M$ at $\omega_{\min}$ is interpolated through the turning point; the
  paper's value is 2% higher, consistent with reading off a nearby model.
- **Shapes.** The paper describes its Dirac stars as toroidal and imposes $P=Q=X=Y=0$ at $r=0$. Our
  ground state has a nonzero, almost spherical, centrally peaked density. With `dirac_origin_zero = 1`
  the solver converges to the same two stars at $\omega=0.9$ ($M$ equal to $2\times10^{-5}$), with a thin
  layer at the origin and no separate toroidal family. That is expected: the regular spinor is
  nonzero at $r=0$, so on the grid their condition acts only as a one-node defect. The two parities give two
  separate families with their own spirals; the paper reports only one.

**Seeds** (`seed_file`). A radial profile `r f l g W` plus either all matter columns, or one
amplitude column $\psi$ that is spread over the $m\ge1$ Proca pattern ($\psi(e_x+ie_y)$:
$H_1=r\psi\sin$, $H_2 = r\psi\cos$, $H_3=r\psi$, $V=-\psi'\sin/\omega$) or the Dirac s-wave pattern.
The working seeds are the 1D mini boson star at $\omega=0.9$ (1D solver, `bs.dat`), with
$\psi=\sqrt2\phi$ (Proca) or $\phi/\sqrt2$ (Dirac); see `runs/proca/`, `runs/dirac/`.
`tools/proca_spherical.py` is an independent shooting code for spherical Proca stars, and
`--seed` converts it to isotropic coordinates. It truncates the long $A_r$ tail, so its masses are a
few percent low; it is used only for seeds.

### Performance

Measured on this 16-core machine; every benchmark reproduces the original results (Q=410 Q-balls,
cusps, $M_{\max}$ to all printed digits; whole families within spline-interpolation error):

| test | original | now |
|---|---|---|
| m=1 Q-ball march to Q=410 (100x21) | 27 s | 4.0 s |
| single solve from seed (200x41) | 25 s | 3.9 s |
| kappa=0.3 n=1 family, 63 models (100x21) | 129 s | 15 s |
| mini m=1 family, 45 models (100x21) | 86 s | 11.7 s |
| mini m=1 family, 49 models (200x41) | 411 s | 57 s |
| kappa=0.1 n=1 family, 84 models (100x21) | 137 s | 15 s |

What does it (rotating solver):
- **Reuse of the factorization** (`jacobian_reuse`). Default `newton_linear = gmres_lu`: every
  Newton iteration assembles the fresh Jacobian and solves with GMRES preconditioned by the last
  sparse LU, refactoring only when GMRES needs > `gmres_lu_max_iters` (a family of ~50 models needs
  ~5 factorizations). `chord` uses the stale LU directly and refreshes it on slow convergence
  (similar speed at 100x21, slower at 200x41). Converged states are the same: only the path to
  R(x)=0 changes.
- **Stencil-local Jacobian**: each unknown is perturbed alone and only the ~10 nodes of its stencil
  are re-evaluated (parallel over grid rows; checked against a dense Jacobian with
  `BS_CHECK_JACOBIAN=1`); the |term| scales are skipped in these evaluations.
- **Quadratic predictor** through the last three solutions (`arclength_predictor`), ~20% fewer
  Newton iterations; the arclength constraint, hence each solution, is unchanged.
- `-O3`, OpenMP (residual on grids with >= 4000 nodes, Jacobian), `lu_pivot_threshold = 0.1`.
- Optional: `OMP_WAIT_POLICY=passive` (environment) gains another 4-10% by stopping idle OpenMP
  threads from spinning during the serial LU solves.

**Memory.** Diagnostics are switched on by environment variables:
- `BS_LU_STATS=1` prints the factorization kind, n, nnz(L+U) (exact LU kinds) and the process memory
  after each factorization.
- `BS_DUMP_JACOBIAN=file` writes the factored matrix; a `%03d` in the name keeps every one.
- `runs/memory/lubench.cpp` benchmarks factorizations and preconditioners on a dump.

The Jacobian itself is small: about 26 nonzeros per row, 10–25 MB. Almost all the memory is fill-in
of the sparse LU factors:
- 25x nnz(A) at 150x41 and 33x at 200x61, so it grows faster than the problem;
- up to 47x on the hard matrices near turning points, where threshold pivoting adds fill;
- the 150x41 factor is 190 MB normally and 560 MB at those spikes; the 200x61 factor is 500 MB at
  $\omega=0.303$ and makes up most of the 2 GB peak further along the family.

Measured alternatives (150x41 adaptive solitonic family; GMRES iterations to $10^{-10}$ on the
double-precision Jacobian):

| preconditioner | factor memory (normal / hardest) | GMRES its, fresh | its, reused on the next matrix |
|---|---|---|---|
| LU double, COLAMD (current) | 192 / 560 MB | 1 | 29–94 |
| LU float, COLAMD | 107 / 320 MB | 3–4 | 29–95 |
| ILUT fill 20, drop 1e-5 | 51 / 53 MB | 6–17 | 31–182 |
| ILUT fill 40, drop 1e-6 | 86 / 88 MB | 4–10 | 30–94 |
| LU double, AMD / grid nested dissection | 691 / 1245 MB | 1 | – |

- At 200x61 ($\omega=0.303$) the LU factor takes 501 MB, float LU 286 MB, and ILUT(20, 1e-5) 85 MB
  with 8 iterations.
- A reused factor, which is how `gmres_lu` normally works, needs about as many GMRES iterations with
  ILUT(40) as with the exact LU, so the exact factor's extra accuracy is mostly wasted.
- This led to the `linear_preconditioner` option below.

**`linear_preconditioner`** chooses the factorization behind `gmres_lu`:
- `ilut` (default): incomplete LU with `ilut_fill` (20) and `ilut_droptol` (1e-5).
- `lu`: exact double-precision LU, the solver's behaviour before this option. After a fresh
  factorization the Newton step is a direct solve.
- `lu_float`: the same LU in single precision.

For the two inexact kinds, the step after a fresh factorization is solved by GMRES, allowed up to
3x `gmres_lu_max_iters` iterations. A factorization that breaks down, or whose GMRES does not
converge, climbs a fallback ladder:
- `ilut`: ILUT, then ILUT with 2x, 4x and 8x the fill (droptol /10, /100, /1000), then float LU
  (`ilut_lu_fallback`); the 4x and 8x rungs get up to 4 restarted GMRES cycles, and the next
  factorization starts at the rung that worked last (back down after 5 successes);
- `lu_float`: float LU, then exact LU.

The run summary counts the fallbacks. Chord and plain Newton (`newton_linear = chord`,
`jacobian_reuse = 0`) apply the factor as the Newton step, so they always use `lu` and print a
warning if something else was set.

Benchmark (`runs/precond/`: `setup.sh`, `run.sh`, `analyze.py`): solver-clock time and peak
memory, each run capped at 2.5 GB without swap. The baseline is the solver as it was before this
option.

| case | baseline (`lu`) | `lu_float` | `ilut` (default) |
|---|---|---|---|
| repulsive, one solve from the seed, 200x41 | 3.4 s, 434 MB | 3.3 s, 259 MB | 1.8 s, 128 MB |
| KKLS $\omega$ march, 200x41 | 63 s, 400 MB | 91 s, 281 MB | 35 s, 233 MB |
| solitonic family (adaptive) 150x41 | 340 s, 705 MB | 605 s, 607 MB | 362 s, 227 MB |
| axionic $\omega$ march, 400x61 | 322 s, 1553 MB | 431 s, 1060 MB | 157 s, 744 MB |
| solitonic family (adaptive) 200x61 | 802 s, 2026 MB | 1048 s, 1185 MB | 786 s, 1220 MB (1 fallback) |
| solitonic $\omega$ march (adaptive) 400x81 | killed at 2.5 GB | 593 s, 1802 MB | 226 s, 997 MB |

- **Robustness.** Every run that fit in memory completed, and every result agrees with the
  baseline. Runs that took the same steps agree to $\le10^{-10}$. Runs whose step sizes differed sit
  on slightly different adaptive grids: their median deviation is $\le5\times10^{-6}$, with
  $\sim10^{-3}$ only at the fold and on the unconverged third branch.
- **The fallback works.** It fired once, on the hardest 200x61 matrix. That single float LU set the
  run's peak memory; the benchmark predates the intermediate stronger-ILUT rung, which now comes
  first. With `ilut_fill = 40, ilut_droptol = 1e-6` there was no fallback (516 MB) but
  the run took 1072 s. A forced test (`ilut_fill = 1`) with fallbacks on half the factorizations
  also completed with the right answer.
- **`ilut` speed.** It is fastest on large and smooth problems (axionic 2.1x, 400x81 >2.6x against
  `lu_float`). On the hard adaptive families it roughly ties with the baseline.
- **`lu_float` is not worth using on its own.** It halves the factor, but the inexact Newton steps
  cost 15–20% more Newton iterations and its stale factor degrades faster, so it is slower everywhere.
- **Remaining memory.** With `ilut` about half the peak is the factor. The rest is several
  simultaneous copies of the Jacobian (assembly buffers, the CSR for GMRES, Eigen's matrix inside
  the factorization, triplets) plus up to 75 Krylov vectors. Limiting glibc's malloc arenas
  (`MALLOC_ARENA_MAX=2`) takes another ~20% off small runs at a ~7% time cost.

Tried and not adopted: AMD ordering (5x more fill), geometric nested dissection (more fill with
Eigen's SparseLU than COLAMD), an adaptive refactor schedule (no gain). Where the time goes now
(200x41 family): ~80% in the LU triangular solves inside GMRES (~19 ms each), ~12% LU
factorizations. A faster sparse direct solver (SuiteSparse UMFPACK, MKL PARDISO) is the next lever.
For coarser grids at the same accuracy, see `radial_grid = adaptive`.

## Reaching the end of the Proca $m=1$ family (2026-11-02/03)

Goal: get further along the Proca family than the 250x41 restarts, which stopped at
$\omega=0.46613$, $C_K=0.4874$ (killed by the 3 GB memory cap). Each idea was benchmarked against
the best run so far (restart cases under a 3 GB cap without swap). Runs and restart pairs are in
`runs/proca/m1/end_push/`.

**What actually limited the family end was the linear solve, not only memory.** Dumped Jacobians
(`BS_DUMP_JACOBIAN`) near the fold, tested offline, gave these results:
- the default ILUT(20, 1e-5) is *unstable* there: $M^{-1}b$ comes out inf or NaN;
- GMRES's Givens estimate can still "converge" on such a factor while the iterate is garbage;
- every line search then failed: the step-size underflows near $\omega\approx0.4666$, and also the
  failed fixed-$\omega$ start step of a one-file restart.

| change (kept) | effect |
|---|---|
| true-residual check after GMRES (reject $> 100\times$ `gmres_lu_tol`) | 250x41 from $\omega=0.469$: $C_K$ 0.4813 → 0.4881 (stop on the first law, i.e. resolution), but 14 float-LU fallbacks, 2.75 GB |
| ILUT 4x rung (fill 80, droptol 1e-7) before the float LU | $C_K$ 0.4887; 1.96 GB, 2.4x faster, 1 float LU |
| restarted GMRES (4 cycles, continued from the true residual) on the strong rungs; `ilut_lu_fallback = 0` | 300x41 restart: $C_K$ 0.4938 at 1.31 GB (the float LU would need > 3 GB) |
| ladder starts at the rung that worked last | same results, 300x41 1858 → 1010 s |
| two-profile restart (`init_file_prev`, `bs2d_prev.dat`) | 400x41 starts at all (a fixed-$\omega$ solve has no solution there: the finer grid moves the fold) |
| ILUT 8x rung (fill 160, droptol 1e-8) | 400x41 regrids at $\omega_\mathrm{min}$ succeed; 1.88 GB |

**Result** (400x41): the family passes its frequency minimum, $\omega_\mathrm{min}\approx0.46543$
(0.46548 before the last regrid), at $C_K\approx0.498$, $J/M^2\approx1.0002$, $M\approx1.0773$.
It stops on the first-law guard (3%). The Komar and asymptotic masses differ by 1.1–1.4% there,
so these last models are resolution-limited. Going from 300 to 400 radial points barely improved
that mismatch, so the next lever is probably $N_\theta$, not $N_r$.

Tried and rejected:
- natural (grid) ordering for ILUT: twice the fill, still fails;
- row/column equilibration (max, Ruiz): no effect on the unstable factor;
- single-precision ILUT factors (`ilut_float`): stalls near strong-gravity family ends;
- exact block elimination of the border (dense $\omega$ column and arclength row) around an
  interior ILUT: 85 → 70 GMRES iterations, not pursued;
- an exact LU with grid nested dissection, already rejected in the memory study above.

## Rotating mini boson stars with $m\ge3$ near the extremal limit (2026-11-27)

Goal: follow the mini ($\kappa=8\pi$) families for $m=3,4,5$ far enough to see whether any model past
the first mass maximum has $J/M^2>1$. Runs in `runs/` (not committed); summary and plots in the
project report.

**Seeds.** The torus seed at $\omega=0.9$ collapses to the vacuum or stalls for $m\ge3$. Starting
nearer the Newtonian limit works: $\omega=0.95$, `rot_seed_amp = 0.01`, `rot_seed_width` 12–16
($m=3$) and 20 ($m=4,5$). The solved stars peak at $r\approx 6m+2$ with an angular half-width
$\approx0.39,0.31,0.24$ rad for $m=3,4,5$; the seed is about twice as wide in $\theta$, which is why
the basin narrows with $m$. Example: `examples/rotating_mini_m3.par`.

**What stopped the families.** Deep in the family the star shrinks in isotropic $r$ (core edge
$\sim0.01$, wall $\sim0.03$) while $M\approx3.6$: a throat forms outside it, $f$ falls to $10^{-5}$
at the centre and varies over decades out to $r\sim M$. The adaptive map's $L=0.5\,r_{\rm wall}$
followed the star down ($L\approx0.08$), leaving the exterior to the last few nodes. Every regrid then
moved $M$, $\omega$ and $J/M^2$ by more than a continuation step (jumps $1.6\times10^{-3}$ →
$2.4\times10^{-2}$ in $M$ at 200×41), the first-law guard stopped the run, and restarts at 200/300/400
points disagreed by $2\times10^{-2}$ in $J/M^2$. $N_\theta$ is irrelevant here (41 vs 81: $10^{-5}$);
$N_r$ is the only lever.

**Fix kept:** `radial_scale_min_mass`, a floor $L\ge c\,M$ (Komar). With fixed maps the solutions
converge at 3rd–5th order in $N_r$. The best floor is $c\approx0.03$: $0.1$–$0.5$ starve the region just
outside the star (the error then sits at $r\approx0.01$–$0.05$ and propagates outward as an offset
in $\ln f$), $0.015$ squeezes the far field again. Finite $N_r$ biases $J/M^2$ low with
$c=0.1$ and high with $c=0.03$, so the two bracket the converged value.

**Tried first:** a logarithmic band from the wall's outer edge to $\sim M$ next to the clusters, taking 15–20% of the points from the compactification. It was no better than the floor (see the next paragraph for the version that works).

**Logarithmic radial band (kept, `radial_log_fraction`).** The clusters are uniform in $r$ and must
follow the core as it shrinks geometrically (about 18% per regrid); every regrid moved $J/M^2$ by
$10^{-5}$–$10^{-4}$, growing as the core shrank. A band with node density $\propto 1/(r+c_1)$ from
$c_1$ = 0.1 × the core scale (snapped to powers of 4) out to $c_2=M$, holding 60% of the points with
the clusters off, gives every scale the same points per e-fold. Results for $m=3$:
- the end state of the old 600-point run ($\omega=0.4195$), restarted on the log grid at 600 points:
  $J/M^2=0.999971$, against the Richardson value $0.99997\pm2\times10^{-5}$ from the cluster grids
  at 400–1200 points;
- whole families from the seed: 400 and 600 points agree to $6\times10^{-6}$ in $J/M^2$ at the old
  stopping point, where the cluster grids at 400 points were off by $4\times10^{-4}$; 10 and 21 min
  (solver clock, 1 and 2 threads);
- a restart pushed on to $2\omega M/m-1=2.5\times10^{-4}$ ($\phi$ peaked at $r=0.0016$, ten times
  further in than before; $f(0)=6\times10^{-8}$). $M$ still rises (3.57917) and $J/M^2$ drifts down
  to 0.99996. The runs now stop on the first-law guard because the steps become physically tiny
  ($\Delta M\sim10^{-5}$ per step while the core shrinks), not because of regrid jumps.
The band has to start well inside the core and replace the clusters.

**Results** ($J/M^2$ with Komar $M$; Richardson extrapolation over fixed maps with $N_r$ = 400–1200):
- every family approaches the extremal-Kerr limit: $J/M^2\to1$ together with $2\omega M/m\to1$
  ($\omega/m\to\Omega_H=1/2M$). Along a family $d(J/M^2)=(m\,dQ/M^2)(1-2\omega Q/M)$, from $J=mQ$ and
  $dM=\omega\,dQ$, so $J/M^2$ is stationary only at $Q$ extrema (cusps) or where $2\omega Q=M$;
- $m=2$: $M_{\max}=2.2154$ at $\omega=0.6354$ ($J/M^2=0.9798$), $\omega_{\min}=0.5123$. On the unstable
  branch $J/M^2$ rises monotonically toward 1 from below: $0.999991\pm3\times10^{-6}$ at
  $\omega=0.52101$, $0.999997\pm5\times10^{-6}$ at the deepest model ($2\omega M/m-1=3.5\times10^{-4}$).
  The apparent maxima at fixed resolution ($0.99996$ at 400 points with $c=0.1$, $1.00005$ at 600 with
  $c=0.03$) are discretization error;
- $m=3$: $J/M^2$ decreases monotonically from 1.99 ($\omega=0.95$) and crosses 1 near $\omega\approx0.42$;
  $0.99997\pm2\times10^{-5}$ at $\omega=0.4195$. $M$ is still rising there (3.5790), with
  $2\omega M/m-1=8\times10^{-4}$: no mass maximum before the throat limit at the reachable resolution;
- $m=4,5$ (400 points): the same picture, $M$ rising monotonically to 5.245 ($\omega=0.382$) and
  6.947 ($\omega=0.361$). At fixed resolution with $c=0.03$, $J/M^2$ reads about $1+3\times10^{-4}$
  shortly before the end, but for $m=4$ the deepest model ($\omega=0.38186$,
  $2\omega M/m-1=1.4\times10^{-3}$) extrapolates to $J/M^2=0.99990\pm1\times10^{-5}$
  ($N_r$ = 400/600/800/1200: 0.999826, 0.999854, 0.999879, 0.999894);
- open: whether $m\ge3$ families have a mass maximum inside the throat regime ($2\omega M/m-1<10^{-3}$).
  $J/M^2<1$ with $Q$ still rising and $2\omega Q/M>1$ means $J/M^2$ is still decreasing, so reaching the
  limit $J/M^2=1$ requires $Q$ (and $M$) to turn. If they do, the unstable branch starts below 1 and,
  as for $m=2$, would approach 1 from below. Settling it needs the core-collapse regime resolved
  ($N_r\gtrsim1200$ along the family, or a map that tracks the core's geometric shrinking).

**Why the deep end stops on the first-law guard, and the corotation fix (`corotating_radius`).**
Past $2\omega M/m-1\sim10^{-3}$ the star sits at the bottom of a near-extremal throat: outside the
matter $(\omega r+mW)/f\approx4$ is constant out to $r\sim0.3$, $f(0)\sim10^{-7}$–$10^{-8}$, and
consecutive models differ by 5–15% in $l,g,\phi$ at the wall ($r\sim10^{-3}$) but by $10^{-6}$ in $f$
outside. Each arclength step moves the matter further down the throat while $M,Q,\omega$ converge
geometrically ($2\omega M/m-1$ falls about 10% per step), so the relative first-law measure divides a
fixed per-model error by a shrinking step. The error itself has a specific source: in the throat
$W=-(\omega/m)r\,(1-O(f))$ ($W+\omega r/m$ is $10^{-3}$ of $W$ at the wall) and the matter equations
see only $\omega r+mW$. The 5-point stencil differentiates the linear part with a relative error
$\sim(\text{points per e-fold})^{-4}\approx2\times10^{-6}$ on the log band, amplified by
$W/(W+\omega r/m)\sim1/f$ to $\sim10^{-3}$ in the corotating combination. With `corotating_radius = R`
the radial stencils act on $W+(\omega/m)q$, $q=r\,e^{-(r/R)^2}$, and $q$'s exact derivatives are added
back (exact in the continuum, so converged results do not depend on $R$; $R\approx0.1M$).

Results ($m=3$): the whole family from the seed at 400 points agrees with the old run to
$3\times10^{-6}$ in $J/M^2$ and now reaches $2\omega M/m-1=2.4\times10^{-4}$ (was $4.8\times10^{-4}$);
a 600-point restart reaches $1.5\times10^{-4}$ (was $2.5$–$3.4\times10^{-4}$), with first-law residuals
per step of $5\times10^{-8}M$ instead of $3\times10^{-7}M$ and $J/M^2=0.999968$ flat. The run then
ends on Newton line-search failures, not on the guard. $m=4$ at 400 points gains little
($6.1\to4.3\times10^{-4}$). Also tried: an absolute floor on the first-law test (the continuation
then runs on into noise and $J/M^2$ drifts by $10^{-4}$; removed), and relative finite-difference
steps for $f,l,g$ in the Jacobian (the $10^{-3}\,$typ floor was 20% of $f(0)$; kept, no measurable
effect).

**Benchmark.** Ontañón & Alcubierre (arXiv:2103.13993), $l=6$, $\omega=0.7$: Komar
$M=5.550074$, $J=37.1475$ (their boundary error is $\sim30\times$ the quoted resolution error).
Here, at 400 and 600 points: $M_K=5.550489$, $J_K=37.14957$, both resolutions agreeing to $10^{-6}$,
so the two agree to $7\times10^{-5}$ in $M$ and $6\times10^{-5}$ in $J$. Their $M_{\max}$ for $l=2$
(2.2159) matches 2.2154 here. Their tabulated $l\ge3$ "maximum masses" (3.5287 for $l=3$, at
$\omega_{\min}=0.4434$) sit where their uniform $\Delta\rho=0.04$ grid can no longer resolve the core
($r_{\rm core}\sim0.01$); here $M=3.5539$ at that $\omega$ and still rising.

**Mini families to $m=9$ (2026-11-28).** Seeds: the torus seed fails for $m\ge7$ at any width,
amplitude or $\omega$ tried; each $m$ instead starts from a converged $m-1$ profile with $r$
stretched by $(6m+2)/(6m-4)$ and $\phi\to\phi\sin\theta$ (`init_file`, $\omega\approx0.94$ or 0.74).
$\theta$ resolution, not $N_r$, limits high $m$: at $m=6$, $N_r$ 400 vs 600 agree to $10^{-5}$ but
$N_\theta$ 31→61 moves $J/M^2$ by $8\times10^{-4}$ near the end (61→91: $5\times10^{-5}$). With $N_\theta=31$,
$m=6$–8 read $J/M^2=1.001$–$1.015$ while $2\omega M/m$ passes 1, which is entirely discretization error.
Use $N_\theta\approx10m$ (61 for $m=5$–7, 81 for $m=8$, 101 for $m=9$). Ends (400 radial points,
`corotating_radius` $\approx0.18m$): $M$ rises monotonically in every family; $2\omega M/m-1$ at the
end is $7\times10^{-4}$ ($m=5$), $1.4\times10^{-3}$ (6), $2.1\times10^{-3}$ (7), $3\times10^{-3}$ (8),
$5\times10^{-3}$ (9), with $J/M^2=0.99989$, 0.99991, 0.99977, 0.99981, 0.99983. No mass maximum
(no unstable branch) is resolved for any $m\ge3$; $m=2$ is the highest $m$ with one.

## Dipolar (odd-parity) scalar stars (2026-11-28)

Parameter `scalar_parity = -1` (default `1`). Changes in `RotatingSolver::setup_matter`:
`eq_sign_[F_p] = -1` (odd ghost points beyond the equator, $\phi=0$ row on the equator, mirrored
sign in the Cartesian output) and no Neumann row for $\phi$ at $r=0$ (the odd field vanishes
there for every $m$). The axis rows are unchanged. The field equations, densities and quadratures
are unchanged.

`tools/derive_dipolar.py` (reuses `derive_rotating.py`, about one minute) checks exactly:

- under $\theta\to\pi-\theta$, $\phi\to-\phi$ (metric even, $U$ even and $U'$ odd in $\phi$):
  $E_{tt},E_{t\varphi},E_{\varphi\varphi},E_{rr},E_{\theta\theta}$ are invariant,
  $E_{r\theta}\to-E_{r\theta}$, $KG\to-KG$; the five solver rows map into themselves
  ($f,l,g,W$ even, $\phi$ odd); the Komar, charge and angular-momentum densities are even;
- Frobenius at $r=0$ with a regular metric: order $r^k$ of $\phi=\sum a_k(\theta)r^k$ gives the
  associated Legendre equation with $\ell=k$; $a_0$ is constant (or $\log\tan\theta/2$, singular)
  and even, so odd parity forces $a_0=0$; the lowest odd term is
  $r^{m+1}P_{m+1}^m(\cos\theta)\propto\rho^m z$ (harmonic) for $m=0..5$;
- far field: $k_1(kr)\cos\theta$, $k=\sqrt{\mu^2-\omega^2}$, solves the flat KG equation;
- the odd analytic seed is odd, $\propto r^{m+1}\sin^m\theta\cos\theta$ at the origin, and peaks
  at exactly `rot_seed_amp`.

Starting a family. There is no flat-space dipolar Q-ball: a $\kappa=0$ solve from two opposite
copies of a converged spherical Q-ball (`tools/make_dipolar_seed.py`, $\sigma=0.05$,
$\omega=0.7$, lobes at $z=\pm2.5,\pm3.5$) creeps the lobes outward along the axis on every Newton
step and never converges. So `scalar_parity = -1` skips the Q-ball stage and solves at
`kappa_target`. For the solitonic potential a direct solve fails as well, even from a converged
mini dipole at $\omega=0.945$ or 0.987 used as `init_file`. `sigma_start` fixes this: the first
model is solved at $\sigma=$ `sigma_start` (1: nearly mini) and $u=1/\sigma^2$ is ramped linearly
to `sigma` at fixed $\omega,\kappa$ (step $\Delta u=(u_1-u_0)/20$, $\times1.5$ after a success,
halved after a failure). At $\omega=0.95$ this lands on the middle branch of the $\sigma=0.05$
family ($M=0.1020$) in 12 steps; at $\omega=0.998$ on the Newtonian branch ($M=0.1540$).

Runs (4-core box, adaptive grid, `radial_cluster_fraction` 0.4 mini / 0.3 solitonic):

- mini, 300×31 and 400×61: $M_{\max}=1.03433/1.03438$ at $\omega=0.839$, $Q_{\max}=1.0715$,
  $\omega_{\min}=0.73652/0.73642$ ($M=0.79$); the second branch is followed to $\omega\approx0.85$
  ($\phi_{\max}=0.22$, $M=0.59$) before the first-law guard. The 2D $m=0$ even family on the same
  settings (300×11) gives $M_{\max}=0.63295$ at 0.855 and $\omega_{\min}=0.7684$.
- solitonic $\sigma=0.05$, 400×41 (`arclength_ds_max = 0.3`, `arclength_min_cos = 0.9`), from
  $\omega=0.998$ through the local maximum $M=0.2286$ ($\omega=0.9923$), the local minimum
  $M=0.0930$ (0.9083), the global maximum $M=6.4226$ ($\omega=0.1536$, $Q_{\max}=26.66$) and
  $\omega_{\min}=0.15210$ ($M=6.323$) and back up the
  relativistic branch past $\omega=0.20$. All 12 Table I solutions of Ildefonso et al. (2023) are
  on it (README, Validation). A 300×31 run with the default step limits turned back on itself at
  $\omega=0.944$ ($\phi$ retraced) instead of following the middle branch: use the tighter step
  limits. A 500×51 run agrees with 400×41 to $\le2\times10^{-4}$ in $M$ at $\omega$ = 0.99, 0.95,
  0.908, 0.7, 0.4, 0.25, 0.19, 0.17 (it stopped on the step limit at 0.1646; a two-profile restart
  from there jumped to another branch). The paper puts the global maximum at $\omega=0.1522$,
  $M=6.363$; we get $M=6.370$ at that $\omega$ but the maximum 0.9% higher at 0.1536, probably
  between their sampled solutions. The paper's $M=0.223$ at $\omega=0.99$ is 1.4% above ours
  (0.2198, grid-converged) and above its own $Q=0.221$, while in our data $M<Q$ there ($M>Q$ only
  from $\omega\approx0.987$ down the middle branch).
- Damour, Gervalle & Jain (2026) keep $G$ and set $\mu=\Phi_0=1$ in
  $U=\mu^2|\Phi|^2(1-|\Phi|^2/\Phi_0^2)^2$; with $G=1$ that is $\sigma^2=2\Phi_0^2=2\hat G$,
  $M=\hat G\hat M$, $Q=\hat G\hat Q$ (dipole charge $2\hat Q$). Families at $\sigma=0.1414$
  (300×31) and $0.04472$ (400×41) reproduce all five dipoles of their Table I:
  $(\omega,M)$ = (0.6237, 0.71444) vs (0.6232, 0.7147); (0.4988, 0.93771) vs (0.4990, 0.9378);
  (0.8479, 0.08148) vs (0.8476, 0.08148); (0.7409, 0.11291) vs (0.7407, 0.1129);
  (0.6843, 0.14130) vs (0.6840, 0.1413). At $\hat G=10^{-2}$ our charge peaks at
  $Q=1.257<1.6$, consistent with their "no dipole for $\hat Q=80$".

### Spinning dipolar stars (2026-11-29)

Mini, $m=1,2$, `scalar_parity = -1`, analytic seed $\rho^m z\,e^{-r^2/2R^2}$ at $\omega=0.95$, amplitude
0.02, $R=7$; adaptive grid, cluster fraction 0.4, `first_law_tol = 0.01`. Both converge directly at
$\kappa=8\pi$ (8-9 Newton iterations). 300×41 (~10 min, 2 threads) and 250×31 with light rings and
ergoregion (~5 min):

- $m=1$: $M_{\max}=1.8006/1.8017$ at $\omega=0.800/0.794$, $J/M^2=0.581$; $\omega_{\min}=0.6836/0.6834$;
  $M>Q$ from $\omega\approx0.69$; backbending to $\omega_{\max}\approx0.95$ ($M\approx0.72$-$0.76$,
  sampling), then a second turn at $\omega=0.845$ and a spiral; first-law guard at $\omega\approx0.89$.
  Two light rings from $\omega\approx0.69$. Ergoregion: max $g_{tt}$ crosses 0 at $\omega=0.720$
  ($M=1.107$, $Q=0.897$) with no equatorial ergosurface (two rings off the equator, as Kleihaus et
  al. 2008 describe for $1^-$ stars); the next model, $\omega=0.747$ ($Q=0.775$), already has an
  equatorial ergosurface ($R_{\rm circ}/M=0.98$-$1.66$).
- $m=2$: $M_{\max}=2.6192/2.6209$ at $\omega\approx0.75/0.74$, $J/M^2=0.809$;
  $\omega_{\min}=0.6259/0.6262$; light rings from $\omega\approx0.71$ (first branch), ergoregion from
  $\omega=0.635$. The backbending branch rises monotonically to $\omega=0.99$ ($M=1.07$, $Q=0.56$,
  $R_{99}=2.5$); the grids agree to 0.2% at $\omega=0.8$-0.98. The 300×41 run took one more step
  to $\omega=1.019$ (written to `families2d.dat`) before the $\omega<\mu$ guard stopped it; that row
  is not a bound state.
- Control: even $m=1$ on the same settings, $M_{\max}=1.3154$ at 0.771 (literature 1.315).

Attempts that did not converge: odd ($1^-$) Q-balls with the `kleihaus` potential at $\kappa=0$
from torus-type odd seeds ($\omega=0.8$-0.95, amplitude 0.5-1, width 3-5) and from two opposite
copies of a converged $1^+$ Q-ball ($\omega=0.9$, $Q=156$; `make_dipolar_seed.py` now takes spinning
profiles), and a direct $\kappa=0.1$ start. Kleihaus et al. (2008) also report numerical
difficulties for negative-parity Q-balls; their ergoregion charges ($Q\approx540$ onset,
$\approx447$ merger at $\kappa=0.1$) remain unchecked. So odd parity keeps skipping the Q-ball stage
for every $m$.

## Dipolar Proca and Dirac stars (2026-11-29)

**Code.** `proca_parity` (default 1): $-1$ sets `eq_sign_` $=-1$ for $V,H_1,H_3$ and $+1$ for $H_2$,
and drops the $m=0$ Neumann condition on $V$ at the origin. `tools/derive_dipolar.py --proca`
(~40 s) uses `derive_matter.py`'s Einstein–Proca system and checks, for $s=\pm1$, that each row
maps to $\pm$ itself under $\theta\to\pi-\theta$ and that the Komar, charge and angular-momentum
densities are even; the control (all four fields odd) fails, as it should. Seeds:
- odd, $m=0$: $\psi(r)\hat e_z$, i.e. $H_1=r\psi\cos\theta$, $H_2=-r\psi\sin\theta$, $V=-\psi'\cos\theta/\omega$
  (flat Lorenz condition);
- odd, $m\ge1$: the even $m$ pattern times $z/R$ (not run yet);
- `proca_seed_dipole = 1` (even, $m=0$): $\psi\cos\theta\,\hat e_z$ with $\psi=A(r/R)e^{(1-r^2/R^2)/2}$:
  $H_1=r\psi\cos^2\theta$, $H_2=-r\psi\sin\theta\cos\theta$,
  $V=-(\psi'\cos^2\theta+(\psi/r)\sin^2\theta)/\omega$.

`dirac_seed_cos = 1` multiplies the Dirac seed (analytic or `seed_file`) by $\cos\theta$. The
reflection $D_1(\pi-\theta)=sD_4$, $D_2(\pi-\theta)=sD_3$ with the ground pattern ($s=-1$) times an
odd factor lands in $s=+1$; that sector was already verified by `derive_dirac.py`.

**Which sector holds the two lobes.** In the Newtonian limit each field is a Schrödinger–Newton
orbital times a constant spin or polarisation, and the reflection acts on both. For Proca, the
axis-polarised s-wave $\psi(r)\hat e_z$ is odd (the vector flips) and the dipole $\psi\cos\theta\,\hat e_z$
is even. So `proca_parity = -1` at $m=0$ gives Herdeiro et al.'s (2023) prolate ground state, not a
dipole; checked from the profile (centrally peaked, $V^2+(H_1^2+H_2^2)/r^2$ nearly isotropic). The
Dirac dipole is the s-wave spinor times $\cos\theta$ and lands in $s=+1$, next to the p-like shell.

**Runs** (`runs/prd_*`, `prdip_*`, `dird_*`; data and plot script in the project files
`boson_star_dipolar/`):
- Proca odd, $m=0$: amplitude 0.02, $R=6$, $\omega=0.95$, 300×41, adaptive, `radial_scale = 6`,
  converges directly (8 Newton iterations). $M_{\max}=0.7919$ at $\omega=0.793$ (parabola through the
  grid points), $\omega_{\min}=0.6974$; Lorenz residual ≲ $1.5\times10^{-4}$, Komar = asymptotic mass to
  $10^{-5}$. The paper prints $\omega(M_{\max})=0.792$ and $\omega_{\min}=0.698$; its Table I masses
  agree within rounding. The family turns again at $\omega\approx0.850$ ($M=0.401$); after that the
  Komar/asymptotic mismatch grows to $3\times10^{-3}$ and the first-law guard stops it at $\omega=0.82$.
  The plot stops at the second turn.
- Proca dipole: amplitude 0.05, $R=6$ (0.02 at $R=6$ and 0.05 at $R=9$ fail; 0.02 at $R=9$ works).
  $M=0.79217$ at $\omega=0.95$ (200×31: 0.79201). $M_{\max}\approx1.153$ at $\omega\approx0.83$,
  $\omega_{\min}=0.824$. Profiles saved by rerunning with 15, 18, 24 steps: at $\omega=0.829$ (before
  the turn) and 0.844 (just after) the density still peaks on the axis ($r\approx2.3$); at 0.893 it
  peaks on the equator ($r\approx3.3$). The branch then climbs to $\omega\to1$ ($M\to0$, step-size
  underflow at $1-\omega=10^{-5}$) just above the first branch, a torus-like state.
- Dirac dipole: analytic seed, amplitude 0.04, $R=6$, $\omega=0.95$ (0.015 falls to vacuum; 0.08 and
  $R=9$ fail; the 1D-mini `seed_file` times $\cos\theta$ at $\omega=0.9$ fails). Density peaks on the
  axis at $r\approx12$ at $\omega=0.965$, the equator is nearly empty. 160×21 / 240×31: $M_{\max}=1.1523/1.1539$
  at 0.804/0.805, $\omega_{\min}=0.7250/0.7265$, first-law guard after a turn at $\omega\approx0.918$
  (240×31). $J=-Q/2$ to $10^{-4}$. The asymptotic-fit mass deviates from Komar by up to 5% between
  $\omega=0.73$ and 0.83 (240×31); the Komar mass satisfies $dM=\omega\,dQ$ there and the fit does not,
  so the fit is the problem (probably the adaptive outer grid). Not investigated further.
- Weak field: $M/M_{\rm scalar\ dipole}$ at equal $\omega$ = 1.036, 1.022, 1.014 (Proca, $\omega=0.95$,
  0.969, 0.983) and 1.025, 1.015, 1.008 (Dirac, 0.95, 0.97, 0.984), linear in $1-\omega$ toward 1.
- Literature: no single-spinor dipolar Dirac star found. Sun et al. (2024, $\kappa$-Dirac stars)
  use $2|\kappa|$ spinors; Huang et al. (2023, arXiv:2309.16497) study radially excited higher-$m$
  single-spinor stars.

Not done here: the torus branch's own shape in detail, and light rings of these static stars.

### Spinning dipolar Proca ($m=1$) and Dirac ($m=\frac32$) stars (2026-11-29)

Built on main after PR #3 (log-radial grid merged).

**Dirac, general $m=k+\frac12$.** `tools/derive_dipolar.py --dirac` substitutes
$D_{1..4}=\sin^k\theta\,(G_1\cos\frac\theta2, G_2\sin\frac\theta2, H_1\cos\frac\theta2, H_2\sin\frac\theta2)$ into the
solver's own flat rows (`dirac_equations.inc`). Each row becomes exactly an angular factor times a
radial ODE, e.g. $rG_1'+G_1-(k+1)G_2+(\mu G_1+\omega H_1)r=0$, for $k=0..3$. Consequences, now in
`setup_matter`:
- axis parities $(-1)^k$ for $D_1,D_3$ and $(-1)^{k+1}$ for $D_2,D_4$, all four zero on the axis
  for $k\ge1$;
- at the origin $G_1=G_2\sim r^k$ (the other root is $r^{-k-2}$), so for $k\ge1$ the spinor
  vanishes there (`dirac_origin_zero_` forced on);
- the equatorial reflection ($D_1\leftrightarrow D_4$, $D_2\leftrightarrow D_3$) maps the radial ODEs
  into each other for every $k$, so `dirac_parity` is unchanged;
- seed: the $m=\frac12$ pattern times $(r\sin\theta/R)^k$.

The old $m=\frac12$ seed ($G_1=G_2$, $H_1=H_2$) is not an exact flat solution (the rows need
$G_1\ne G_2$ away from $r=0$), only a seed. The $m=\frac12$ dipole model at $\omega=0.95$ is unchanged
($M=0.784489$).

**Runs** (`runs/prd1_*`, `dm32d_*`, `dm32g_*`, scalar references `rmini1_up`, `rm1even_up`; data in
the project files `boson_star_dipolar/data/`):
- Proca $m=1$, odd sector, $\omega=0.95$, 300×41: amplitude 0.05 with $R=6$, or 0.02 with $R=8$,
  converge (0.02 with $R=6$ falls to vacuum; 0.05 with $R=8$ fails). $M=0.80882$, $J=Q$, two lobes on
  the axis ($r\approx8.4$). $M_{\max}=1.356$ at 0.761, light rings from 0.693, ergoregion from 0.663,
  $\omega_{\min}=0.661$; second branch traced to 0.849 (stopped by hand after ~100 min).
- Dirac $m=\frac32$ dipole, $\omega=0.95$, 240×31, `dirac_parity = 1`, `dirac_seed_cos = 1`: amplitude
  0.02 with $R=8$ gives two rings at $\theta\approx45°$ ($M=1.2328$). Amplitude 0.08 with $R=5$
  converges to a different, broader state ($M=1.2700$, density nonzero on the equator), and the other
  combinations fail. $M_{\max}=1.995$ at 0.767, $\omega_{\min}=0.7516$; the backbending branch
  returns to $\omega\to1$ (72 models; the last rows past $\omega=0.9997$ lose $J=-\frac32Q$). Snapshots
  (rerun with 33 and 39 steps) at $\omega=0.80$ and 0.89 on that branch show the equatorial density
  at ~0.5 of the peak.
- Dirac $m=\frac32$ ground state (`dirac_parity = -1`, plain seed, amplitude 0.04, $R=6$): a torus;
  $M_{\max}=1.672$ at 0.620, $\omega_{\min}=0.5129$, light rings from 0.733 (first branch, before
  $M_{\max}$), ergoregion from 0.624. The first-law guard stops it after the spiral's first turn.
- Weak-field ratios at equal $\omega$ (see README): all tend to 1, linearly in $1-\omega$ to within
  the scatter of the scalar references (which have fewer points near $\omega=1$).

## Black holes with synchronised scalar hair (December 2026)

- Formulation and checks: README, *Black holes with synchronised scalar hair*;
  `tools/derive_hairy_bh.py` (horizon expansion, Kerr, Komar, horizon quantities, codegen).
- Grid coordinate $\rho=r-r_H^2/r$ makes the regular unknowns even at the horizon; the existing
  one-sided 2nd-order Neumann rows at $i=0$ are reused. The radial map (clusters, log band) acts on
  $\rho$; the log band's inner scale also takes $r_H$ into account.
- First version of $J_H$ fitted $W/r+\Omega_H=w_2\rho^2+w_4\rho^4$ from nodes 1, 2 and the horizon
  Komar density $128r_H^5L^{3/2}w_2\sin^3\theta/F^2$: exact on Kerr but 25% off on hairy solutions
  (near-horizon stencils), which showed up as a 1e-3 Smarr violation that did not converge with Nr.
  Komar at node $\approx N_r/10$ minus the inner matter $J$ converges ($J$ check 9e-5, 2e-5, 1e-5 at
  Nr 150, 300, 450).
- First law for black holes: midpoint $T\,\Delta S$ errs by 10% on steps that double a small $r_H$
  ($T\sim1/r_H$, $S\sim r_H^2$); the guard uses $(TS)_{\rm mid}\,\Delta\ln S$ (max 1%, median 1e-4).
- Before the horizon-size continuation was added, a plain march in $r_H$ at $\omega=0.9$ stalled at a
  fold ($r_H\approx0.0599$): below $\omega\approx0.9585$ the fixed-$\omega$ lines turn in $r_H$.
- Open: Proca hair (same horizon rows for the metric; the Proca horizon expansion is not derived);
  $m\ge2$ families; the near-extremal end of the $\omega<0.9585$ lines needs a throat-adapted grid.

## Next implementation milestones

1. Rotating:
   - S&E m=2 models and the other potentials' full families on the adaptive grid;
   - the deep spiral beyond the second branch, which needs a finer core, or a $\theta$ grid adapted
     near the axis;
   - speed: UMFPACK/PARDISO (LU is ~80% of the time).
2. `continuation_mode = lapse` is ill-posed as formulated (Dirichlet $f(0)$ replaces regularity
   $\partial_r f(0)=0$, and $\rho$ gets Neumann conditions at both ends) and does not converge.
3. The 1D solver still uses the uniform $\bar r$ grid. The `RadialMap` of the rotating solver could be
   reused there.
5. `omega`/`charge` modes are kept for single solves at fixed $\omega$ or $Q$; their family
   continuation (switching at turning points) retraces branches and is superseded by `arclength`.
4. Add regression tests against published spherical sequences.

## Quick try

```bash
make
make run
```

You can also specify another parameter file:

```bash
./rotating_bs_solver path/to/params.par
```
