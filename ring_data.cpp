// Massless real scalar field (RSF) ring around a rotating boson star: constraint solve with the
// matter held fixed (rsf_ring = 1). See bs_params.h and docs/usage_guide.md.
//
// Conformal background: the star's slice, gammabar = A (dr^2 + r^2 dth^2) + B r^2 sin^2 dvarphi^2
// (A = l g / f, B = l / f), Abar_ij = K_ij of the star (K = 0: the stationary slice is maximal).
// Physical data: gamma = psi^4 gammabar, K^ij = psi^-10 (Abar^ij + (L V)^ij), K = 0, V = v d_varphi,
// so K_ij = psi^-2 (Abar + L V)_ij. The star's Phi, Pi (hence S_i) and the RSF psi_R, Pi_R = 0 are
// fixed physical data. With the star's own constraints (Rbar = Abar.Abar + 2 kappa rho_BS,
// Dbar_j Abar^ij = kappa S^i_BS) subtracted, the constraints are
//   Ham: Lap(psi) - Rbar psi / 8 + psi^-7 T.T / 8 + (kappa/4) psi^5 rho(psi) = 0,
//        rho(psi) = |Pi|^2 + U + psi^-4 (|dPhi|^2_bar + |d psi_R|^2_bar / 2),  T = Abar + L V,
//   Mom: Dbar_j (L V)^j_varphi = kappa (psi^6 - 1) S_varphi,
// with (L V)_{r varphi} = B r^2 s^2 v_r, (L V)_{th varphi} = B r^2 s^2 v_th, which reduce to
//   Lap(psi) = (1/A) [psi_rr + (2/r + B_r/(2B)) psi_r + (psi_thth + (cot + B_th/(2B)) psi_th)/r^2],
//   T.T = (2/(A B)) [(ka + B r s v_r)^2 + (kb + B s v_th)^2]  (K_ij = ka (n e + e n) + kb (th e + e th)),
//   (B/A) [v_rr + (4/r + 3B_r/(2B)) v_r + (v_thth + (3 cot + 3B_th/(2B)) v_th)/r^2]
//        = kappa (psi^6 - 1) S_varphi / (r s)^2,  S_varphi / (r s)^2 = -2 m (omega + m W/r) q^2 / sqrt(f).
// rsf_conformal_matter = 1 (default): the star's Pi is scaled as psi^-6 Pibar instead (|Pi|^2 -> psi^-12 |Pibar|^2,
// S_i -> psi^-6 Sbar_i), so the momentum source vanishes (v = 0) and Q is unchanged.
// psi = 1, v = 0 solves them exactly without the RSF (the star's truncation error drops out).
// rsf_match_interior = 1 (default): psi = psi_inf at infinity, iterated until the star's mean psi is 1;
// the output coordinates are then psi_inf^2 x the solve coordinates (write_cartesian).
// Boundary rows as for f: d_r = 0 at r = 0, d_theta = 0 on the axis, psi = psi_inf, v = 0 at infinity;
// the equator by mirror ghosts (psi, v even).
// Black holes (bh_rh > 0): the same equations in the isotropic radius r (r_ holds rho = r - rH^2/r, so
// d/dr = rho' d/drho, d^2/dr^2 = rho'^2 d^2/drho^2 + rho'' d/drho), the background from f = P F, l = Q L
// with the signed lapse sP sqrt(F), and d_rho psi = d_rho v = 0 on the horizon: psi and v are even under
// the inversion r -> rH^2/r, so the data stay symmetric across the bridge (with a mirror image of the
// ring on the second sheet, inside the horizon).
#include "rotating_solver.h"

#include <cmath>
#include <iomanip>
#include <iostream>

#include "linear_solvers.h"
#include "potentials.h"

void RotatingSolver::rsf_profile(double r, double th, double& v, double& v_r, double& v_t) const {
    // the profile is given in the output coordinates, x_out = ring_scale_ x (rsf_match_interior)
    auto prof = [&](double rr, double tt) {
        const double rho = ring_scale_ * rr * std::sin(tt), z = ring_scale_ * rr * std::cos(tt);
        const double R = std::sqrt(std::pow(z / p_.rsf_sz, 2) + std::pow(rho / p_.rsf_srho, 2));
        const double w = p_.rsf_width, r0 = p_.rsf_r0;
        const double G = std::exp(-std::pow((R - r0) / w, 2)) + std::exp(-std::pow((R + r0) / w, 2));
        return p_.rsf_amplitude * std::pow(rho / r0, 2 * p_.rsf_ring_power) * G;
    };
    v = prof(r, th);
    const double hr = 1e-5 * std::max(1.0, r), ht = 1e-5;
    v_r = (r > hr) ? (prof(r + hr, th) - prof(r - hr, th)) / (2.0 * hr) : 0.0;
    v_t = (prof(r, th + ht) - prof(r, th - ht)) / (2.0 * ht);
}

void RotatingSolver::ring_residual(const Vec& x, const Vec& y, Vec& R) const {
    (void)x;
    const double kappa = kappa_;
    R.assign(static_cast<size_t>(Nr_) * Nt_ * 2, 0.0);
    auto d1r0 = [&](int j, int a) {
        return (-3.0 * y[idx(0, j, a)] + 4.0 * y[idx(1, j, a)] - y[idx(2, j, a)]) / (2.0 * hr_);
    };
    auto d1t0 = [&](int i, int a) {
        double u[5];
        for (int k = 0; k < 5; ++k) u[k] = y[idx(i, k, a)];
        return (-25.0 * u[0] + 48.0 * u[1] - 36.0 * u[2] + 16.0 * u[3] - 3.0 * u[4]) / (12.0 * ht_);
    };
    for (int i = 0; i < Nr_; ++i) {
        for (int j = 0; j < Nt_; ++j) {
            const size_t k = (static_cast<size_t>(i) * Nt_ + j) * 2;
            const double ps = y[idx(i, j, F_f)], v = y[idx(i, j, F_l)];
            if (i == Nr_ - 1) { R[k] = ps - psi_inf_; R[k + 1] = v; continue; }
            if (i == 0) { R[k] = d1r0(j, F_f); R[k + 1] = d1r0(j, F_l); continue; }
            if (j == 0) { R[k] = d1t0(i, F_f); R[k + 1] = d1t0(i, F_l); continue; }
            const RingNode& b = ring_bg_[static_cast<size_t>(i) * Nt_ + j];
            double r, J1, J2;
            ring_coords(i, r, J1, J2);
            const double th = theta_[static_cast<size_t>(j)];
            const double s = std::sin(th), cot = std::cos(th) / s;
            double pr, prr, pt, ptt, vr, vrr, vt, vtt, a1, a2;
            deriv_r(y, i, j, F_f, pr, prr, a1, a2);
            deriv_t(y, i, j, F_f, pt, ptt, a1, a2);
            deriv_r(y, i, j, F_l, vr, vrr, a1, a2);
            deriv_t(y, i, j, F_l, vt, vtt, a1, a2);
            prr = J1 * J1 * prr + J2 * pr; pr *= J1;  // d/drho -> d/dr (black holes; J1 = 1, J2 = 0 otherwise)
            vrr = J1 * J1 * vrr + J2 * vr; vr *= J1;
            const double lap = (prr + (2.0 / r + 0.5 * b.Br / b.B) * pr + (ptt + (cot + 0.5 * b.Bt / b.B) * pt) / (r * r)) / b.A;
            const double KKbs = 2.0 / (b.A * b.B) * (b.ka * b.ka + b.kb * b.kb);
            const double Rbar = KKbs + 2.0 * kappa * (b.kin + b.grad + b.U);
            const double t1 = b.ka + b.B * r * s * vr, t2 = b.kb + b.B * s * vt;
            const double TT = 2.0 / (b.A * b.B) * (t1 * t1 + t2 * t2);
            const double p4 = ps * ps * ps * ps;
            const double kin = p_.rsf_conformal_matter ? b.kin / (p4 * p4 * p4) : b.kin;  // |Pi|^2, Pi ~ psi^-6
            const double rho = kin + b.U + (b.grad + 0.5 * b.gradR) / p4;
            R[k] = lap - 0.125 * Rbar * ps + 0.125 * TT / (p4 * p4 / ps) + 0.25 * kappa * p4 * ps * rho;
            const double vlap = (b.B / b.A) * (vrr + (4.0 / r + 1.5 * b.Br / b.B) * vr +
                                               (vtt + (3.0 * cot + 1.5 * b.Bt / b.B) * vt) / (r * r));
            R[k + 1] = vlap - (p_.rsf_conformal_matter ? 0.0 : kappa * (p4 * ps * ps - 1.0) * b.mom);
        }
    }
}

void RotatingSolver::ring_set_profile() {
    for (int i = 1; i + 1 < Nr_; ++i)
        for (int j = 1; j < Nt_; ++j) {
            RingNode& b = ring_bg_[static_cast<size_t>(i) * Nt_ + j];
            double r, J1, J2;
            ring_coords(i, r, J1, J2);
            double R0, R0r, R0t;
            rsf_profile(r, theta_[static_cast<size_t>(j)], R0, R0r, R0t);
            b.gradR = (R0r * R0r + R0t * R0t / (r * r)) / b.A;
        }
}

RotatingSolver::RingStats RotatingSolver::ring_stats(const Vec& x, const Vec& y) const {
    // Integrals over the slice of the star's matter alone (Q, J = Komar-type matter angular momentum,
    // E_star = int rho_star dV, the energy seen by the Eulerian observers) and of the RSF (E_rsf),
    // the energy-weighted mean and range of psi over the star (nodes with rho_star > 1e-3 max), and
    // dM = -2 lim r^2 d_r psi (the change of the ADM mass in the solve coordinates).
    RingStats st{0, 0, 0, 0, 0, 1e300, -1e300, 0};
    double wsum = 0.0, rho_max = 0.0;
    for (int i = 1; i + 1 < Nr_; ++i)
        for (int j = 1; j < Nt_; ++j) {
            const RingNode& b = ring_bg_[static_cast<size_t>(i) * Nt_ + j];
            rho_max = std::max(rho_max, b.kin + b.grad + b.U);
        }
    for (int i = 0; i + 1 < Nr_; ++i)
        for (int j = 0; j < Nt_; ++j) {
            const double ps = y[idx(i, j, F_f)], p4 = ps * ps * ps * ps, p6 = p4 * ps * ps;
            const double w = wq_[static_cast<size_t>(i) * Nt_ + j];
            double k, q, a;
            node_densities(x, i, j, k, q, a);
            const double mscale = p_.rsf_conformal_matter ? 1.0 : p6;  // sqrt(gamma) Pi ~ psi^6 Pi
            st.Q += w * q * mscale;
            st.J += w * a * mscale;
            if (i == 0 || j == 0) continue;  // r = 0, axis: zero volume
            const RingNode& b = ring_bg_[static_cast<size_t>(i) * Nt_ + j];
            double r, J1, J2;
            ring_coords(i, r, J1, J2);
            const double sn = std::sin(theta_[static_cast<size_t>(j)]);
            const double dV = w / J1 * b.A * std::sqrt(b.B) * r * r * sn * p6;  // sqrt(gamma) dr dth dvarphi
            const double kin = p_.rsf_conformal_matter ? b.kin / (p6 * p6) : b.kin;
            const double rs = kin + b.U + b.grad / p4;
            st.E_star += dV * rs;
            st.E_rsf += dV * 0.5 * b.gradR / p4;
            const double rb = b.kin + b.grad + b.U;
            if (rb > 1e-3 * rho_max) {
                const double wr = w / J1 * b.A * std::sqrt(b.B) * r * r * sn * rb;
                st.psi_star += wr * ps;
                wsum += wr;
                st.psi_min_star = std::min(st.psi_min_star, ps);
                st.psi_max_star = std::max(st.psi_max_star, ps);
            }
        }
    st.psi_star /= std::max(wsum, 1e-300);
    // dM from the outermost interior radius (psi - psi_inf ~ dM / 2r there)
    const int i = Nr_ - 3;
    double num = 0.0, den = 0.0;
    for (int j = 0; j < Nt_; ++j) {
        double pr, prr, a1, a2, r, J1, J2;
        deriv_r(y, i, j, F_f, pr, prr, a1, a2);
        ring_coords(i, r, J1, J2);
        num += wq_th_[static_cast<size_t>(j)] * (-2.0 * r * r * J1 * pr);
        den += wq_th_[static_cast<size_t>(j)];
    }
    st.dM = num / den;
    return st;
}

bool RotatingSolver::ring_newton(const Vec& x, Vec& y, bool quiet) const {
    // Newton on u = (psi, v) per node with a colored central-difference Jacobian (every row depends
    // on nodes within a 5 x 5 window, so nodes 5 apart in i and j can be perturbed together)
    const int n = 2 * Nr_ * Nt_;
    Vec R, Rp, Rm, du;
    for (int it = 0; it < 40; ++it) {
        ring_residual(x, y, R);
        double rmax = 0.0;
        for (double v : R) rmax = std::max(rmax, std::abs(v));
        std::vector<SparseEntry> ent;
        for (int ci = 0; ci < 5; ++ci)
            for (int cj = 0; cj < 5; ++cj)
                for (int c = 0; c < 2; ++c) {
                    const int a = (c == 0) ? F_f : F_l;
                    Vec yp = y, ym = y;
                    const double eps = 1e-6;
                    for (int i = ci; i < Nr_; i += 5)
                        for (int j = cj; j < Nt_; j += 5) { yp[idx(i, j, a)] += eps; ym[idx(i, j, a)] -= eps; }
                    ring_residual(x, yp, Rp);
                    ring_residual(x, ym, Rm);
                    for (int i = 0; i < Nr_; ++i)
                        for (int j = 0; j < Nt_; ++j) {
                            // the perturbed node of this color in the row's window
                            int i0 = i - 2 + ((ci - (i - 2)) % 5 + 5) % 5;
                            int j0 = (j == 0) ? cj : j - 2 + ((cj - (j - 2)) % 5 + 5) % 5;
                            if (i0 < 0 || i0 >= Nr_ || j0 < 0 || j0 >= Nt_) continue;
                            for (int rc = 0; rc < 2; ++rc) {
                                const size_t row = (static_cast<size_t>(i) * Nt_ + j) * 2 + rc;
                                const double d = (Rp[row] - Rm[row]) / (2.0 * eps);
                                if (d != 0.0)
                                    ent.push_back({static_cast<int>(row), (i0 * Nt_ + j0) * 2 + c, d});
                            }
                        }
                }
        SparseLUSolver lu;
        if (!lu.factor(n, ent, SparseLUSolver::Kind::LU)) {
            std::cout << "[error] RSF ring: LU factorization failed: " << lu.last_error() << "\n";
            return false;
        }
        Vec b(static_cast<size_t>(n));
        for (int k = 0; k < n; ++k) b[static_cast<size_t>(k)] = -R[static_cast<size_t>(k)];
        if (!lu.solve(b, du)) {
            std::cout << "[error] RSF ring: linear solve failed\n";
            return false;
        }
        double dmax = 0.0;
        for (int i = 0; i < Nr_; ++i)
            for (int j = 0; j < Nt_; ++j)
                for (int c = 0; c < 2; ++c) {
                    const double d = du[(static_cast<size_t>(i) * Nt_ + j) * 2 + c];
                    y[idx(i, j, c == 0 ? F_f : F_l)] += d;
                    dmax = std::max(dmax, std::abs(d));
                }
        if (!quiet)
            std::cout << "[info] RSF ring Newton " << it << ": max |residual| " << rmax << ", max |update| " << dmax << "\n";
        if (dmax < p_.rsf_tol) {
            ring_residual(x, y, R);
            rmax = 0.0;
            for (double v : R) rmax = std::max(rmax, std::abs(v));
            double pmin = 1e300, pmax = -1e300, vmax = 0.0;
            for (int i = 0; i < Nr_; ++i)
                for (int j = 0; j < Nt_; ++j) {
                    pmin = std::min(pmin, y[idx(i, j, F_f)]);
                    pmax = std::max(pmax, y[idx(i, j, F_f)]);
                    vmax = std::max(vmax, std::abs(y[idx(i, j, F_l)]));
                }
            if (!quiet)
                std::cout << "[info] RSF ring: converged, max |residual| " << rmax << "; conformal factor in [" << pmin
                          << ", " << pmax << "], max |v| " << vmax << "\n";
            return true;
        }
    }
    std::cout << "[error] RSF ring: Newton did not converge\n";
    return false;
}

bool RotatingSolver::solve_rsf_ring(const Vec& x) {
    if (matter_ != Matter::Scalar || theta_full_) {
        std::cout << "[error] rsf_ring needs scalar matter and theta in [0, pi/2].\n";
        return false;
    }
    const double omega = omega_of(x), m = mval_, rH = bh_ ? rH_of(x) : 0.0;
    if (bh_) rH_ = rH_of(x);  // ring_coords uses rH_ (rh families keep rH in x)
    psi_inf_ = 1.0;
    ring_scale_ = 1.0;
    // background at the nodes (interior formulas of write_cartesian; boundary nodes are not used)
    ring_bg_.assign(static_cast<size_t>(Nr_) * Nt_, RingNode{1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0});
    double max_rsf = 0.0;
    for (int i = 1; i + 1 < Nr_; ++i) {
        for (int j = 1; j < Nt_; ++j) {
            const double th = theta_[static_cast<size_t>(j)];
            const double s = std::sin(th);
            double r, J1, J2;
            ring_coords(i, r, J1, J2);
            // F, L: the stored metric functions (f, l without a black hole; with one f = P F, l = Q L)
            double F, Fr, Ft, L, Lr, Lt, g, W, Wr, Wt, p, pr, pt, d2, a1, a2;
            F = x[idx(i, j, F_f)]; L = x[idx(i, j, F_l)]; g = x[idx(i, j, F_g)]; W = x[idx(i, j, F_W)];
            p = x[idx(i, j, F_p)];
            deriv_r(x, i, j, F_f, Fr, d2, a1, a2); deriv_t(x, i, j, F_f, Ft, d2, a1, a2);
            deriv_r(x, i, j, F_l, Lr, d2, a1, a2); deriv_t(x, i, j, F_l, Lt, d2, a1, a2);
            deriv_r(x, i, j, F_W, Wr, d2, a1, a2); deriv_t(x, i, j, F_W, Wt, d2, a1, a2);
            deriv_r(x, i, j, F_p, pr, d2, a1, a2); deriv_t(x, i, j, F_p, pt, d2, a1, a2);
            Fr *= J1; Lr *= J1; Wr *= J1; pr *= J1;
            // P, Q, signed sqrt(P) and c = Q / P = (1 + rH/r)^4 with dc/dr
            const double sP = bh_ ? (r - rH) / (r + rH) : 1.0, P = sP * sP;
            const double Qf = bh_ ? std::pow(1.0 - rH * rH / (r * r), 2) : 1.0;
            const double c = bh_ ? std::pow(1.0 + rH / r, 4) : 1.0;
            const double cr = bh_ ? -4.0 * rH / (r * r) * std::pow(1.0 + rH / r, 3) : 0.0;
            const double f = P * F, l = Qf * L;
            RingNode b;
            b.B = c * L / F;
            b.A = b.B * g;
            b.Br = cr * L / F + c * (Lr * F - L * Fr) / (F * F);
            b.Bt = c * (Lt * F - L * Ft) / (F * F);
            const double sf = sP * std::sqrt(F), kc = -l * s / (2.0 * f * sf);
            b.ka = kc * (Wr - W / r);
            b.kb = kc * Wt / r;
            const double q = (m == 0.0) ? 0.0 : p / (r * s);
            const double wq = omega + m * W / r;
            b.kin = wq * wq * p * p / f;
            b.grad = (pr * pr + pt * pt / (r * r)) / b.A + m * m * q * q / b.B;
            b.U = potential_U(p_, std::abs(p));
            b.mom = -2.0 * m * wq * q * q / sf;
            double R0, R0r, R0t;
            rsf_profile(r, th, R0, R0r, R0t);
            b.gradR = 0.0;
            max_rsf = std::max(max_rsf, std::abs(R0));
            ring_bg_[static_cast<size_t>(i) * Nt_ + j] = b;
        }
    }
    std::cout << "[info] RSF ring: amplitude " << p_.rsf_amplitude << ", radius " << p_.rsf_r0 << ", width "
              << p_.rsf_width << ", s_z " << p_.rsf_sz << ", s_rho " << p_.rsf_srho << ", ring power "
              << p_.rsf_ring_power << "; max |psi_RSF| on the grid " << max_rsf << "\n";

    Vec y(x.size(), 0.0);
    for (int i = 0; i < Nr_; ++i)
        for (int j = 0; j < Nt_; ++j) y[idx(i, j, F_f)] = 1.0;
    const RingStats st0 = ring_stats(x, y);  // the isolated star (psi = 1)
    const double M0 = observables(x).mass_komar;
    if (!p_.rsf_solve) {
        std::cout << "[warn] RSF ring: rsf_solve = 0, constraints NOT solved (plain superposition)\n";
        ring_set_profile();
        ring_ = y;
        ring_active_ = true;
        return true;
    }

    // the ring alone on a flat background, for its own ADM mass
    double M_rsf_alone = 0.0;
    if (p_.rsf_isolated_reference) {
        const std::vector<RingNode> keep = ring_bg_;
        for (auto& b : ring_bg_) b = RingNode{1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        ring_set_profile();
        Vec y0 = y;
        if (!ring_newton(x, y0, true)) return false;
        M_rsf_alone = ring_stats(x, y0).dM;
        ring_bg_ = keep;
    }

    // the coupled solve; with rsf_match_interior, iterate psi_inf (and the output scale psi_inf^2,
    // which moves the ring in the solve coordinates) until the star's mean psi is 1
    RingStats st{};
    double pin_prev = 0.0, err_prev = 0.0;
    for (int outer = 0; outer < 40; ++outer) {
        ring_set_profile();
        if (!ring_newton(x, y, outer > 0)) return false;
        st = ring_stats(x, y);
        if (!p_.rsf_match_interior) break;
        const double err = st.psi_star - 1.0;
        std::cout << "[info] RSF ring: psi_inf " << std::setprecision(15) << psi_inf_ << ", mean psi on the star - 1 = "
                  << err << std::setprecision(6) << "\n";
        if (std::abs(err) < 1e-12) break;
        // secant in psi_inf (a plain step psi_inf -= err to start)
        double step = -err;
        if (outer > 0 && err != err_prev) step = -err * (psi_inf_ - pin_prev) / (err - err_prev);
        pin_prev = psi_inf_;
        err_prev = err;
        psi_inf_ += step;
        ring_scale_ = psi_inf_ * psi_inf_;
        if (outer == 39) { std::cout << "[error] RSF ring: interior matching did not converge\n"; return false; }
    }
    const double s2 = ring_scale_;
    const double M_tot = s2 * (M0 + st.dM / psi_inf_);  // ADM mass in the output coordinates
    std::cout << std::setprecision(10)
              << "[info] RSF ring, the star alone (isolated -> with the ring): Q " << st0.Q << " -> " << st.Q
              << " (" << st.Q / st0.Q - 1.0 << "), J " << st0.J << " -> " << st.J << " (" << st.J / st0.J - 1.0
              << "), E_star = int rho_star dV " << st0.E_star << " -> " << st.E_star << " (" << st.E_star / st0.E_star - 1.0
              << ")\n"
              << "[info]   psi on the star: energy-weighted mean " << st.psi_star << ", range [" << st.psi_min_star << ", "
              << st.psi_max_star << "]" << (p_.rsf_match_interior ? "" : " (psi_inf = 1)") << "; psi_inf " << psi_inf_
              << ", output coordinates = " << s2 << " x solve coordinates\n"
              << "[info]   ADM mass: star " << M0 << ", star + ring " << M_tot << ", ring alone " << M_rsf_alone
              << ", interaction M_tot - M_star - M_ring " << M_tot - M0 - M_rsf_alone << "; E_rsf = int rho_rsf dV " << st.E_rsf
              << "\n" << std::setprecision(6);
    ring_ = y;
    ring_active_ = true;
    return true;
}
