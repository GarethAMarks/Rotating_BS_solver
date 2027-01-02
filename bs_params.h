#ifndef BS_PARAMS_H_
#define BS_PARAMS_H_

#include <string>

struct BSParams {
    // General run controls
    bool quiet = false;
    std::string sequence_mode = "spherical"; // spherical | rotating
    std::string continuation_mode = "arclength"; // arclength | omega | charge | lapse

    // Physical model
    std::string potential = "mini"; // mini | kkls | solitonic | axionic | repulsive
    std::string matter = "scalar";   // rotating solver: scalar | proca | dirac (free fields of mass mu)
    // Dirac: optional fourth-difference dissipation sigma in each first-order row (r-weighted rows:
    // -sigma (r xi'/h_xi) delta^4_xi D - sigma (1/h_theta) delta^4_theta D). Not needed with the biased
    // (staggering-like) derivative stencils the Dirac rows use; kept for experiments.
    double dirac_dissipation = 0.0;
    // Dirac origin rows: 0 = the field equations at r = 0 (regular spinor, nonzero there; s-wave-like,
    // spheroidal stars); 1 = P = Q = X = Y = 0 at r = 0 as imposed by Herdeiro et al. 2019 (toroidal stars).
    int dirac_origin_zero = 0;
    // Dirac equatorial reflection D1(pi - theta) = s D4(theta), D2(pi - theta) = s D3(theta): s = +1 or -1.
    int dirac_parity = -1;  // ground state
    // 1: multiply the Dirac seed pattern by cos(theta) (the dipolar, two-lobe seed; use with dirac_parity = +1).
    int dirac_seed_cos = 0;
    // Scalar equatorial parity phi(r, pi - theta) = s phi(r, theta): +1 even (fundamental and
    // rotating stars), -1 odd (dipolar stars: two lobes on the axis, phi = 0 on the equator and at r = 0).
    int scalar_parity = 1;
    // Proca equatorial parity: +1 (V, H1, H3 even, H2 odd: fundamental stars), -1 (dipolar: V, H1,
    // H3 odd, H2 even).
    int proca_parity = 1;
    // 1 (with proca_parity = 1, m = 0): seed the two-lobe (dipolar) star psi(r) cos(theta) e_z instead of
    // the spherical one. (proca_parity = -1, m = 0 gives the prolate ground state psi(r) e_z.)
    int proca_seed_dipole = 0;
    double mu = 1.0;
    double kappa = 0.0;      // gravitational coupling continuation parameter
    double sigma = 0.05;     // solitonic coupling
    // Rotating solver, stars started at kappa_target (no Q-ball stage, e.g. scalar_parity = -1):
    // > 0 solves the first model at this sigma and ramps it to sigma at fixed omega and kappa.
    double sigma_start = 0.0;
    double kkls_kappa = 0.1; // KKLS coupling
    double f_axion = 0.005;  // axionic coupling
    double lambda_rep = 0.0; // repulsive quartic coupling
    // Kleihaus et al. sextic potential U = lambda (phi^6 - a phi^4 + b phi^2), boson mass sqrt(lambda b)
    double kleihaus_lambda = 1.0;
    double kleihaus_a = 2.0;
    double kleihaus_b = 1.1;

    // Target parameters (one typically imposed at infinity)
    double omega_target = 0.95;
    double charge_target = 0.0;

    // Grid / numerics
    int Nr = 401;
    double rbar_min = 0.0;
    double rbar_max = 1.0;
    int fd_order = 5;
    int max_newton_iters = 50;
    double abs_tol_residual = 1e-10;
    double abs_tol_update = 1e-12;
    double linear_tol = 1e-8;
    double line_search_min = 1e-8; // allow smaller backtracks for stiff steps
    int max_line_search_steps = 40; // allow more backtracks when needed
    double armijo_c = 1e-3; // Armijo sufficient-decrease constant (was hard-coded)
    int gmres_restart = 30;
    int gmres_max_iters = 200;
    double jacobian_fd_eps = 1e-7;
    // Converged when |R_i| <= rel_tol_residual * scale_i + abs_tol_residual for
    // every row (scale_i = sum of |terms| in row i). A Newton stall (line search
    // failure, vanishing update) is accepted if the same holds with stall_rel_tol.
    double rel_tol_residual = 1e-12;
    double stall_rel_tol = 1e-9;
    // Converged states with max|phi| below this are rejected as the trivial vacuum.
    double trivial_phi_tol = 1e-8;

    // Predictor smoothing iterations applied before Newton on continuation steps
    int predictor_smooth_iters = 3;

    // Continuation controls
    double delta_kappa = 0.01;
    double delta_omega = 0.002;
    // Continuation by central lapse: delta_lapse is the initial step in
    // sqrt(f(0)) (the central lapse). lapse_target is the target value of
    // sqrt(metric_f[0]) used in the 'lapse' continuation mode.
    double delta_lapse = 1e-3;
    double lapse_target = 0.0;
    double delta_charge = 0.01;
    // Pseudo-arclength continuation (continuation_mode = arclength)
    int arclength_max_steps = 500;
    double arclength_ds_max = 0.0;    // 0: 10x the first step length
    double arclength_min_cos = 0.8;   // min cosine between consecutive secants
    double arclength_omega_min = 0.0; // stop once omega drops to this value
    double arclength_omega_max = 0.0; // stop once omega rises to this value (0: the boson mass)
    double core_resolution_tol = 0.1;  // stop once f(r_1)/f(0) - 1 exceeds this (core unresolved)
    double wall_resolution_tol = 0.2;  // stop once max_i |phi_{i+1} - phi_i| / max|phi| exceeds this
    double corotating_radius = 0.0;    // rotating: R > 0 differences W + (omega/m) r exp(-(r/R)^2) instead of W (removes
                                       // the truncation error of rigid corotation deep in a throat; ~0.1 M)
    int first_law_retries = 2;         // halve the step this many times before stopping on a violation
    double first_law_tol = 0.05;       // rotating: stop once consecutive models violate dM = omega dQ by more
                                       // than this (relative; 0 disables)
    // Black holes with synchronised scalar hair (rotating solver, scalar matter, m >= 1):
    // bh_rh > 0 puts an event horizon at the isotropic radius r = bh_rh (Herdeiro & Radu 2014). The
    // field rotates with the horizon, omega = m Omega_H; the unknowns are F = f / P, L = l / Q (P, Q:
    // Schwarzschild-like horizon factors) on a grid in rho = r - rH^2 / r. See tools/derive_hairy_bh.py.
    double bh_rh = 0.0;
    // > 0: after the first model, march the horizon radius at fixed omega from bh_rh to this value
    // (toward the Kerr limit when larger; it stops early when phi_max falls below bh_phi_min).
    double bh_rh_target = 0.0;
    double bh_rh_step = 0.0;       // first step of that march (0: (bh_rh_target - bh_rh) / 20)
    double bh_phi_min = 1e-4;
    // 1: seed the metric with the Kerr black hole of this rH and Omega_H = omega_target / m (the
    // scalar seed rot_seed_amp / rot_seed_width on top). Otherwise the metric starts flat (F = L = g = 1).
    int bh_seed_kerr = 0;
    // Black-hole families (continuation_mode = arclength): "omega" follows omega at fixed rH; "rh"
    // follows rH at fixed omega (through its turning points; first step bh_rh_step, sign = direction),
    // stopping at rH -> 0 (boson star), at bh_rh_target if > 0, or at phi_max < bh_phi_min (Kerr).
    std::string bh_continuation = "omega";      // stop a black-hole family once phi_max falls below this (Kerr limit)
    // Target kappa to continue to (default: 8*pi ~ natural units G=1)
    double kappa_target = 25.132741228718345; // 8*pi

    // If true, append per-step branch data to `initial_models.dat` during continuation
    bool write_bsdata_per_step = true;

    // Q-ball shooting bootstrap controls (kappa = 0)
    bool use_qball_bootstrap = true;
    double qball_rmax = 80.0;
    double qball_dr = 0.01;
    double qball_phi0_min = 1e-4;
    double qball_phi0_max = 2.0;
    int qball_scan_points = 80;
    double r_match_fac = 0.9;

    // Rotating (2D) solver, sequence_mode = rotating
    int Ntheta = 24;               // theta grid points on [0, pi/2]
    int m_azimuthal = 1;           // azimuthal number m (Kleihaus' n)
    double rot_seed_amp = 1.0;     // seed phi = amp * (rho/R)^m exp(m/2 (1 - rho^2/R^2) - z^2/(2 R^2))
    double rot_seed_width = 3.0;   // seed radius R (rho = r sin(theta), z = r cos(theta))
    // Optional radial seed profile (rotating solver): columns r f l g W <matter fields>, radius r
    // increasing (isotropic); interpolated onto every theta ray (beyond the last r: f = l = g = 1,
    // W = 0, matter 0). With a single matter column psi(r) and Proca m >= 1, the angular pattern of
    // the analytic seed is used with this psi. Overrides rot_seed_amp / rot_seed_width.
    std::string seed_file = "";
    // Restart (rotating solver): a bs2d.dat profile written by an earlier run (any grid, same matter
    // and m). Its fields are interpolated onto the new grid (adaptive grids are fitted to it first)
    // and its omega replaces omega_target. Overrides the seeds.
    std::string init_file = "";
    // With init_file: the model before it (bs2d_prev.dat of the same run). The restart then
    // re-converges both with the arclength constraint along their secant (well posed at folds)
    // instead of solving at fixed omega.
    std::string init_file_prev = "";
    // Single model (rotating solver): > 0 builds only the model with phi_max = this value (secant on
    // omega from omega_target, at kappa_target), writes bs2d.dat and stops; no continuation.
    double single_model_phi_max = 0.0;
    double rot_omega_stop = 0.3;   // omega march: stops exactly at this omega
    int rot_max_steps = 200;       // omega march: maximum number of steps
    // Radial grid (rotating solver): uniform in xi = map(r). "compactified": xi = r/(L+r) with
    // L = radial_scale. "adaptive": a fraction radial_cluster_fraction of the points clustered on
    // the outer wall of phi, L = radial_scale_ratio * (outer edge of the wall region); the map
    // follows the solution and the states are regridded when it drifts by more than regrid_tol.
    std::string radial_grid = "compactified";
    // Rotating solver: find equatorial light rings for every model and add their number as a
    // "light_rings" column to families2d.dat (radii in the log).
    bool light_rings = false;
    // Rotating solver: also search the whole meridional plane (r, theta) for light rings off the
    // equator (critical points of H_+- by the winding of grad H around each grid cell). Adds the column
    // light_rings_offeq (number of off-equatorial rings, both hemispheres) to families2d.dat; their
    // positions and the (r, theta) type of every equatorial ring go to the log.
    bool light_rings_offeq = false;
    // Rotating solver: ergoregion check (g_tt > 0) for every model: adds the column ergo_gtt_max
    // (max of g_tt over the grid; > 0 iff an ergoregion exists) to families2d.dat, equatorial
    // ergosurface radii in the log.
    bool ergoregion = false;
    // Arclength: stop the family this many accepted models after the first one with an ergoregion
    // (needs ergoregion = true; < 0 = never stop).
    int ergoregion_stop_after = -1;
    // Rotating solver: with the final model also write bs3d_cartesian.dat, the 3+1 data in Cartesian
    // components (x, y, z; z = rotation axis) on the solver's r nodes and theta in [0, pi]: lapse,
    // shift, gamma_ij, K_ij and, for scalar matter, Phi, Pi, rho, S_i. By default only the varphi = 0
    // half-plane (the header gives the rotation rule for other varphi); full_cartesian_grid = 1 writes
    // cartesian_nphi values of varphi. Conventions in the file header and docs/usage_guide.md.
    bool output_cartesian_values = false;
    // Rotating solver: curvature scalars of the 4-metric, the Ricci scalar R and the Kretschmann scalar
    // K = R_abcd R^abcd (tools/derive_curvature.py). Adds the columns R_scalar Kretschmann to bs2d.dat
    // (and bs2d_prev.dat) and to bs3d_cartesian.dat, and Ricci_max Ricci_min Kretschmann_max (extremes
    // on the grid; R takes both signs) to families2d.dat. Not in black-hole mode.
    bool curvature_scalars = false;
    // Rotating solver, scalar matter: add a massless real scalar field (RSF) to the final model and
    // re-solve the constraints with the matter held fixed (conformal thin-sandwich-like: physical
    // gamma = psi^4 gamma_BS, A^ij = psi^-10 (A_BS^ij + (L V)^ij), K = 0, V = v d_varphi; the
    // boson star's Phi and Pi and the RSF are fixed physical data). Time-symmetric RSF (Pi = 0):
    //   psi_RSF = rsf_amplitude (rho/rsf_r0)^(2 rsf_ring_power) [G(R - rsf_r0) + G(R + rsf_r0)],
    //   G(u) = exp(-u^2/rsf_width^2),  R = sqrt((z/rsf_sz)^2 + (rho/rsf_srho)^2)
    // (rho = cylindrical radius, z along the axis): a shell of radius rsf_r0 (the m = 0 member of
    // the ansatz of Choptuik et al. 2004, as in Marouda et al. 2025), pushed toward the equatorial
    // plane, i.e. a ring, by rsf_ring_power > 0 and/or rsf_sz < rsf_srho. Writes bs3d_cartesian.dat
    // with the solved data plus columns psi_rsf Pi_rsf (and the unperturbed star to
    // bs3d_cartesian_background.dat, psi and v to rsf_ring.dat). Switches on output_cartesian_values.
    bool rsf_ring = false;
    double rsf_amplitude = 0.0, rsf_r0 = 20.0, rsf_width = 2.0, rsf_sz = 1.0, rsf_srho = 1.0;
    int rsf_ring_power = 0;
    double rsf_tol = 1e-11;  // Newton tolerance on max |update| of psi and v
    // 1 (default): hold the star's matter fixed in the conformal sense (Pi = psi^-6 Pibar, York's
    // scaling): the charge Q and the momentum constraint are then unchanged (v = 0); 0: the
    // physical Phi and Pi are held fixed, Q changes by the ring's psi^6 - 1 at the star
    bool rsf_conformal_matter = true;
    // 1 (default): choose the conformal factor at infinity psi_inf (instead of 1) so that psi = 1 on average
    // over the star (weighted by its energy density), then rescale the coordinates by psi_inf^2 on
    // output so the data are asymptotically flat: the star keeps the physical geometry of the
    // isolated model (to the variation of psi across it), instead of sitting in a metric rescaled
    // by the ring's interior psi^4 (0: psi_inf = 1). The ring parameters refer to the output coordinates.
    bool rsf_match_interior = true;
    bool rsf_isolated_reference = true;  // also solve for the ring alone (flat background) to get its mass
    bool rsf_solve = true;   // 0: no constraint solve (psi = 1, v = 0: plain superposition, for comparison)
    bool full_cartesian_grid = false;
    int cartesian_nphi = 16;
    double radial_scale = 1.0;
    double radial_cluster_fraction = 0.4;
    double radial_scale_ratio = 0.5;
    // Adaptive: floor on L in units of the star's Komar mass, L >= radial_scale_min_mass * M (0: off).
    // Deep in a family the star shrinks in isotropic r while the metric still varies on r ~ M:
    // without a floor L follows the star down and the exterior is squeezed into the last few nodes.
    // 0.03 suited the near-extremal ends of the mini m = 2-4 families (0.1 and up starve the region
    // just outside the star; 0.015 squeezes the far field again).
    double radial_scale_min_mass = 0.0;
    // Adaptive: logarithmic band of radial nodes (density ~ 1/r), a fraction radial_log_fraction of
    // the points (0: off), from c1 = radial_log_inner x the core scale (rounded down to a power of
    // radial_log_quantum) out to c2 = radial_log_outer_mass x M. For very compact, shrinking cores.
    double radial_log_fraction = 0.0;
    double radial_log_inner = 0.1;
    double radial_log_quantum = 4.0;
    double radial_log_outer_mass = 1.0;
    double regrid_tol = 0.1;
    bool jacobian_reuse = true;    // chord Newton: reuse the factored Jacobian (see newton_solve)
    double chord_rate = 0.25;      // refresh the Jacobian when |R| drops by less than this factor
    // Linear solves with jacobian_reuse: "chord" (reuse the stale LU as the Jacobian) or
    // "gmres_lu" (fresh Jacobian each iteration, GMRES preconditioned by the stale LU).
    std::string newton_linear = "gmres_lu";
    int gmres_lu_max_iters = 25;   // refactor when GMRES needs more iterations than this
    // Factorization behind gmres_lu: "ilut" (incomplete LU, 2-3x less memory than lu; a
    // factorization that breaks down or does not precondition well enough is redone as a
    // stronger ILUT, then as a float LU), "lu" (exact, double) or "lu_float" (exact LU in single
    // precision; slower than both). Chord / plain Newton always use "lu".
    std::string linear_preconditioner = "ilut";
    double ilut_fill = 20.0;       // ilut: max entries per row of L and U, in units of the row's nonzeros in J
    double ilut_droptol = 1e-5;    // ilut: drop entries below this x the row norm
    // ilut: keep the factors in single precision (1: about half the memory and faster, but near the
    // end of strong-gravity families float round-off spoils the preconditioner and the continuation
    // stalls) or double (0)
    int ilut_float = 0;
    // ilut: last rung of the fallback ladder, a single-precision exact LU (1). It needs several
    // times the ILUT's memory (2-3 GB at 250x41); 0 skips it, so a matrix that no ILUT rung can
    // precondition fails the Newton step and the continuation halves its step instead.
    int ilut_lu_fallback = 1;
    double gmres_lu_tol = 1e-6;    // GMRES relative residual tolerance (inexact Newton; result unaffected)
    double lu_pivot_threshold = 0.1; // sparse LU partial pivoting threshold (< 1 prefers the diagonal: less fill)
    std::string arclength_predictor = "quadratic"; // Newton seed in 2D arclength: quadratic | linear

    // Output
    std::string output_prefix = "out/bs";
    // Linear solver choice: "banded" (colored FD Jacobian + banded LU),
    // "direct" (dense FD Jacobian + dense LU; slow, kept for cross-checks)
    // or "gmres" (matrix-free Newton-Krylov, unpreconditioned)
    std::string linear_solver = "banded";
};

#endif // BS_PARAMS_H_
