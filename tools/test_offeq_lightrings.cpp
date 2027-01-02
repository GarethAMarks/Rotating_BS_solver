// Test of find_offeq_light_rings on known metrics (build: make test_offeq_lightrings).
//  1. Schwarzschild, isotropic: one ring per H sign, on the equator (R = 3M), no off-equatorial ring.
//  2. Majumdar-Papapetrou di-hole, U = 1 + M/|x - d z| + M/|x + d z|, f = 1/U^2, l = 1, W = 0:
//     static, H = 1/(rho U^2); its circular photon orbits are found by brute force (2D Newton on
//     grad(rho U^2) from many starts) and compared with the grid search.
#include <cmath>
#include <cstdio>
#include <vector>
#include "rotating_solver.h"

static const double PI = 3.14159265358979323846;

int main() {
    const int Nr = 400, Nt = 121;
    std::vector<double> r, th;
    for (int i = 1; i < Nr - 1; ++i) { const double xi = double(i) / (Nr - 1); r.push_back(4.0 * xi / (1.0 - xi)); }
    for (int j = 0; j < Nt; ++j) th.push_back(0.5 * PI * j / (Nt - 1));
    int fails = 0;
    auto run = [&](const char* name, auto U, double M) {
        std::vector<double> f, l, W;
        for (double ri : r)
            for (double t : th) {
                const double u = U(ri * std::sin(t), ri * std::cos(t));
                f.push_back(1.0 / (u * u));
                l.push_back(1.0);
                W.push_back(0.0);
            }
        OffEqLightRings o = find_offeq_light_rings(r, th, f, l, W);
        std::printf("%s: %zu equatorial (both signs), %zu off-equatorial (theta < pi/2, both signs); eq_margin %.3g lapse_monotone %d R_monotone %d\n",
                    name, o.eq_R.size(), o.rings.size(), o.eq_margin, int(o.lapse_monotone), int(o.R_monotone));
        for (size_t q = 0; q < o.eq_R.size(); ++q)
            std::printf("   eq   H%c R/M=%.5f %s\n", o.eq_sign[q] > 0 ? '+' : '-', o.eq_R[q] / M, o.eq_charge[q] > 0 ? "extremum" : "saddle");
        for (auto& q : o.rings)
            std::printf("   off  H%c rho=%.5f z=%.5f %s\n", q.sign > 0 ? '+' : '-', q.r * std::sin(q.theta), q.r * std::cos(q.theta),
                        q.charge > 0 ? "extremum" : "saddle");
        return o;
    };
    {   // Schwarzschild isotropic: f = ((1 - M/2r)/(1 + M/2r))^2, l/f = (1 + M/2r)^4 -> not of the U form; use the
        // extremal RN = single MP hole instead: U = 1 + M/R, ring at isotropic R = M (areal 2M).
        auto o = run("single extremal RN hole", [](double rho, double z) { return 1.0 + 1.0 / std::hypot(rho, z); }, 1.0);
        if (o.rings.size() != 0 || o.eq_R.size() != 2 || !(o.eq_margin < 1.0)) ++fails;
    }
    for (double d : {0.3, 0.6, 1.0, 2.0}) {
        auto U = [d](double rho, double z) { return 1.0 + 1.0 / std::hypot(rho, z - d) + 1.0 / std::hypot(rho, z + d); };
        char name[64];
        std::snprintf(name, sizeof name, "MP di-hole d=%.1f", d);
        auto o = run(name, U, 2.0);
        // brute force: zeros of grad F, F = rho U^2, in rho > 0, z > 0.05 (off the equator)
        auto F = [&](double rho, double z) { const double u = U(rho, z); return rho * u * u; };
        std::vector<std::pair<double, double>> found;
        for (double r0 = 0.2; r0 < 4; r0 += 0.1)
            for (double z0 = 0.05; z0 < 4; z0 += 0.1) {
                double a = r0, b = z0, h = 1e-4;
                bool ok = false;
                for (int it = 0; it < 60; ++it) {
                    auto gx = [&](double p, double q) { return (F(p + h, q) - F(p - h, q)) / (2 * h); };
                    auto gz = [&](double p, double q) { return (F(p, q + h) - F(p, q - h)) / (2 * h); };
                    const double g1 = gx(a, b), g2 = gz(a, b);
                    if (std::hypot(g1, g2) < 1e-10) { ok = true; break; }
                    const double j11 = (gx(a + h, b) - gx(a - h, b)) / (2 * h), j12 = (gx(a, b + h) - gx(a, b - h)) / (2 * h);
                    const double j21 = (gz(a + h, b) - gz(a - h, b)) / (2 * h), j22 = (gz(a, b + h) - gz(a, b - h)) / (2 * h);
                    const double det = j11 * j22 - j12 * j21;
                    if (det == 0) break;
                    a -= (g1 * j22 - j12 * g2) / det;
                    b -= (j11 * g2 - j21 * g1) / det;
                    if (a <= 0.01 || b < 0.02 || a > 10 || b > 10) break;
                }
                if (!ok) continue;
                bool dup = false;
                for (auto& p : found) if (std::hypot(p.first - a, p.second - b) < 1e-4) dup = true;
                if (!dup) found.push_back({a, b});
            }
        std::printf("   brute force off-equatorial critical points: %zu", found.size());
        for (auto& p : found) std::printf("  (rho=%.5f, z=%.5f)", p.first, p.second);
        std::printf("\n");
        // static: H_+ and H_- have the same rings, so the grid search lists each twice
        if (o.rings.size() != 2 * found.size()) ++fails;
        if (!found.empty() && o.eq_margin < 1.0) ++fails;  // the certificate must not claim "equatorial only"
        for (auto& q : o.rings) {
            double best = 1e9;
            for (auto& p : found) best = std::min(best, std::hypot(q.r * std::sin(q.theta) - p.first, q.r * std::cos(q.theta) - p.second));
            if (best > 0.05) ++fails;
        }
    }
    std::printf(fails ? "FAIL (%d)\n" : "PASS\n", fails);
    return fails ? 1 : 0;
}
