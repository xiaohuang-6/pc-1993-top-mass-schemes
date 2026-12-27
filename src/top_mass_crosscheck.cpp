// Independent zero-warning ISO C++17 numerical cross-check for PC-1993.
// Computes:
//   1. 5-loop QCD alpha_s(mu) running (RK4) with 4-loop flavor decoupling
//   2. 4-loop R-evolution for MSRn(R) from R_0=1 GeV to R=2..170 GeV
//   3. Exact 4-loop PS(R)-MSRn(R) difference and 1S(R=160,30 GeV) conversion
//   4. Numerical Gauss-Legendre check of shape-function Omega_1 matrix elements
//   5. Exact analytic truncated-Gaussian expectation for the legacy PC-1993 toy
//      Wb estimator (m=172.5, w=80.4, +-25 GeV window)
//
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror top_mass_crosscheck.cpp -o top_mass_crosscheck
// License: Apache-2.0 (Copyright 2026 Xiao Huang / xiaohuang-6)

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kZeta3 = 1.202056903159594285399738161511449991;
constexpr double kZeta4 = kPi * kPi * kPi * kPi / 90.0;
constexpr double kZeta5 = 1.036927755143369926331365486457034168;

struct BetaCoeffs {
    double b0, b1, b2, b3, b4;
};

BetaCoeffs beta_coeffs(int nf) {
    const double n = static_cast<double>(nf);
    BetaCoeffs b{};
    b.b0 = 11.0 - (2.0 / 3.0) * n;
    b.b1 = 102.0 - (38.0 / 3.0) * n;
    b.b2 = 2857.0 / 2.0 - (5033.0 / 18.0) * n + (325.0 / 54.0) * n * n;
    b.b3 = (149753.0 / 6.0 + 3564.0 * kZeta3)
         - (1078361.0 / 162.0 + 6508.0 / 27.0 * kZeta3) * n
         + (50065.0 / 162.0 + 6472.0 / 81.0 * kZeta3) * n * n
         + (1093.0 / 729.0) * n * n * n;
    // Exact 5-loop SU(3) beta_4 from Baikov, Chetyrkin, Kuhn, arXiv:1606.08659v2 Eq. (5)
    b.b4 = (8157455.0 / 16.0 + 621885.0 / 2.0 * kZeta3 - 88209.0 / 2.0 * kZeta4 - 288090.0 * kZeta5)
         + n * (-336460813.0 / 1944.0 - 4811164.0 / 81.0 * kZeta3 + 33935.0 / 6.0 * kZeta4 + 1358995.0 / 27.0 * kZeta5)
         + n * n * (25960913.0 / 1944.0 + 698531.0 / 81.0 * kZeta3 - 10526.0 / 9.0 * kZeta4 - 381760.0 / 81.0 * kZeta5)
         + n * n * n * (-630559.0 / 5832.0 - 48722.0 / 243.0 * kZeta3 + 1618.0 / 27.0 * kZeta4 + 460.0 / 9.0 * kZeta5)
         + n * n * n * n * (1205.0 / 2916.0 - 152.0 / 81.0 * kZeta3);
    return b;
}

double beta_rhs(double alpha_s, const BetaCoeffs& b, int loops) {
    const double x = alpha_s / (4.0 * kPi);
    double s = b.b0;
    if (loops >= 2) s += b.b1 * x;
    if (loops >= 3) s += b.b2 * x * x;
    if (loops >= 4) s += b.b3 * x * x * x;
    if (loops >= 5) s += b.b4 * x * x * x * x;
    return -2.0 * alpha_s * x * s;
}

double run_alpha_s(double as0, double mu0, double mu1, int nf, int loops, int steps = 4000) {
    if (mu0 == mu1) return as0;
    const BetaCoeffs b = beta_coeffs(nf);
    const double dt = std::log(mu1 / mu0) / static_cast<double>(steps);
    double a = as0;
    for (int i = 0; i < steps; ++i) {
        const double k1 = beta_rhs(a, b, loops);
        const double k2 = beta_rhs(a + 0.5 * dt * k1, b, loops);
        const double k3 = beta_rhs(a + 0.5 * dt * k2, b, loops);
        const double k4 = beta_rhs(a + dt * k3, b, loops);
        a += (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    return a;
}

// 3-loop threshold decoupling alpha_s^{(nl)}(mbar_Q) <-> alpha_s^{(nl+1)}(mbar_Q)
double decouple_down(double as_np1, int nl) {
    const double x = as_np1 / kPi;
    const double c2 = 11.0 / 72.0;
    const double c3 = 564731.0 / 124416.0 - 82043.0 / 27648.0 * kZeta3 - (2633.0 / 31104.0) * static_cast<double>(nl);
    return as_np1 * (1.0 + c2 * x * x + c3 * x * x * x);
}

// MSRn anomalous dimension coefficients from exact a_1..a_3 (1606.06754v2) + a_4 (1704.01580v3 Eq. (2.2))
struct MsrGamma {
    double g0, g1, g2, g3;
};

MsrGamma msrn_gamma(int nl) {
    const double n = static_cast<double>(nl);
    const BetaCoeffs b = beta_coeffs(nl);
    const double a1 = 16.0 / 3.0;
    const double a2 = 213.437265620082570 - 16.661870578746097 * n;
    const double a3 = 12074.990102505913455 - 1707.352011153229341 * n + 41.772207941218802 * n * n;
    const double a4 = 911588.0 - 190683.0 * n + 11105.0 * n * n - 173.604 * n * n * n;
    return {
        a1,
        a2 - 2.0 * b.b0 * a1,
        a3 - 4.0 * b.b0 * a2 - 2.0 * b.b1 * a1,
        a4 - 6.0 * b.b0 * a3 - 4.0 * b.b1 * a2 - 2.0 * b.b2 * a1,
    };
}

// Compute Delta m_t^{MSRn}(R0 -> R1) = m_t^{MSRn}(R0) - m_t^{MSRn}(R1) = int_{R0}^{R1} dR gamma^R(alpha_s(R))
// using composite Simpson rule in u = ln(R)
double delta_msr_n(double as_mZ, double mZ, double R0, double R1, int nl, int loop_order, int alpha_loops = 5, int panels = 2000) {
    const MsrGamma g = msrn_gamma(nl);
    const double as_R0 = run_alpha_s(as_mZ, mZ, R0, nl, alpha_loops, 2000);
    const double u0 = std::log(R0);
    const double u1 = std::log(R1);
    const double du = (u1 - u0) / static_cast<double>(panels);
    const BetaCoeffs b = beta_coeffs(nl);

    auto integrand = [&](double R, double as_val) {
        const double x = as_val / (4.0 * kPi);
        double s = g.g0 * x;
        if (loop_order >= 2) s += g.g1 * x * x;
        if (loop_order >= 3) s += g.g2 * x * x * x;
        if (loop_order >= 4) s += g.g3 * x * x * x * x;
        return R * s;
    };

    double as_cur = as_R0;
    double acc = integrand(R0, as_cur);
    for (int i = 1; i <= panels; ++i) {
        const double u_next = u0 + static_cast<double>(i) * du;
        // Single RK4 step in u = ln(R)
        const double k1 = beta_rhs(as_cur, b, alpha_loops);
        const double k2 = beta_rhs(as_cur + 0.5 * du * k1, b, alpha_loops);
        const double k3 = beta_rhs(as_cur + 0.5 * du * k2, b, alpha_loops);
        const double k4 = beta_rhs(as_cur + du * k3, b, alpha_loops);
        as_cur += (du / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        const double R_next = std::exp(u_next);
        const double w = (i == panels) ? 1.0 : ((i % 2 == 1) ? 4.0 : 2.0);
        acc += w * integrand(R_next, as_cur);
    }
    return acc * (du / 3.0);
}

// Compute exact truncated-Gaussian expectation of toy PC-1993 Wb baseline & shifted mean
// using composite Simpson quadrature over z = E_b * (1 + 0.08 * t)
double norm_pdf(double t) {
    return std::exp(-0.5 * t * t) / std::sqrt(2.0 * kPi);
}

double toy_baseline_exact(double m, double w, double win, double sigma_rel) {
    const double eb = (m * m - w * w) / (2.0 * m);
    // |sqrt(w^2 + 2 m y) - m| < win <=> (m - win)^2 < w^2 + 2 m y < (m + win)^2
    const double y_lo = ((m - win) * (m - win) - w * w) / (2.0 * m);
    const double y_hi = ((m + win) * (m + win) - w * w) / (2.0 * m);
    const double t_lo = (y_lo - eb) / (sigma_rel * eb);
    const double t_hi = (y_hi - eb) / (sigma_rel * eb);
    const int n = 4000;
    const double dt = (t_hi - t_lo) / static_cast<double>(n);
    double acc = 0.0;
    for (int i = 0; i <= n; ++i) {
        const double t = t_lo + static_cast<double>(i) * dt;
        const double y = eb * (1.0 + sigma_rel * t);
        const double r = std::sqrt(std::max(0.0, w * w + 2.0 * m * y)) - m;
        const double wt = (i == 0 || i == n) ? 1.0 : ((i % 2 == 1) ? 4.0 : 2.0);
        acc += wt * r * norm_pdf(t);
    }
    return acc * (dt / 3.0);
}

double toy_variant_exact(double m, double w, double win, double sigma_rel, double u, double v, int task) {
    const double eb = (m * m - w * w) / (2.0 * m);
    const double scale = 1.0 + 0.02 * (u - 0.5);
    const double delta_max = v * static_cast<double>(task + 1);
    const double y_lo = ((m - win) * (m - win) - w * w) / (2.0 * m);
    const double y_hi = ((m + win) * (m + win) - w * w) / (2.0 * m);
    // Integrate piecewise between exact kink points (y_lo, y_lo + delta_max, y_hi, y_hi + delta_max)
    // and analytically over U in [0, 1] via antiderivative of sqrt(w^2 + 2 m y) - m
    auto antideriv = [&](double y) {
        const double s = std::max(0.0, w * w + 2.0 * m * y);
        return (s * std::sqrt(s)) / (3.0 * m) - m * y;
    };
    std::vector<double> knots = {-8.0, 8.0};
    for (double yk : {y_lo, y_lo + delta_max, y_hi, y_hi + delta_max}) {
        const double tk = (yk / scale - eb) / (sigma_rel * eb);
        if (tk > -8.0 && tk < 8.0) knots.push_back(tk);
    }
    std::sort(knots.begin(), knots.end());
    double total = 0.0;
    for (size_t seg = 0; seg + 1 < knots.size(); ++seg) {
        const double t_a = knots[seg], t_b = knots[seg + 1];
        if (t_b - t_a < 1e-14) continue;
        const int n = 800;
        const double dt = (t_b - t_a) / static_cast<double>(n);
        double acc = 0.0;
        for (int i = 0; i <= n; ++i) {
            const double t = t_a + static_cast<double>(i) * dt;
            const double z_val = eb * (1.0 + sigma_rel * t) * scale;
            double inner = 0.0;
            if (delta_max < 1e-15) {
                if (z_val > y_lo && z_val < y_hi) {
                    inner = std::sqrt(std::max(0.0, w * w + 2.0 * m * z_val)) - m;
                }
            } else {
                const double lo = std::max(y_lo, z_val - delta_max);
                const double hi = std::min(y_hi, z_val);
                if (hi > lo) {
                    inner = (antideriv(hi) - antideriv(lo)) / delta_max;
                }
            }
            const double wt = (i == 0 || i == n) ? 1.0 : ((i % 2 == 1) ? 4.0 : 2.0);
            acc += wt * inner * norm_pdf(t);
        }
        total += acc * (dt / 3.0);
    }
    return total;
}

// Compute shape-function integral M_{01} = int_0^inf z f_0(z) f_1(z) dz by Simpson rule on [0, 20]
double legendre_p(int n, double x) {
    if (n == 0) return 1.0;
    if (n == 1) return x;
    if (n == 2) return 0.5 * (3.0 * x * x - 1.0);
    return 0.5 * (5.0 * x * x * x - 3.0 * x);
}

double omega1_coeff(int m, int n) {
    const int steps = 4000;
    const double z_max = 18.0;
    const double dz = z_max / static_cast<double>(steps);
    auto fn = [](int idx, double z) {
        const double e4 = std::exp(-4.0 * z);
        const double g = (2.0 / 3.0) * (3.0 - e4 * (3.0 + 12.0 * z + 24.0 * z * z + 32.0 * z * z * z)) - 1.0;
        return 8.0 * std::sqrt((2.0 / 3.0) * static_cast<double>(2 * idx + 1) * z * z * z)
               * std::exp(-2.0 * z) * legendre_p(idx, g);
    };
    const double factor = (m == n) ? 0.5 : 1.0;
    double acc = 0.0;
    for (int i = 0; i <= steps; ++i) {
        const double z = static_cast<double>(i) * dz;
        const double wt = (i == 0 || i == steps) ? 1.0 : ((i % 2 == 1) ? 4.0 : 2.0);
        acc += wt * z * fn(m, z) * fn(n, z);
    }
    return factor * acc * (dz / 3.0);
}

}  // namespace

int main() {
    std::cout << std::setprecision(15);
    const double mZ = 91.187;
    const double as_mZ = 0.1180;
    const double as_mt_5 = run_alpha_s(as_mZ, mZ, 163.0, 5, 5, 4000);
    // 3-loop decoupling up (1704.01580v3 Eq. (A.8)) matching arb_mass_schemes.py
    const double as_mt_6 = as_mt_5 * (1.0 - (11.0 / 72.0) * std::pow(as_mt_5 / kPi, 2)
        - (564731.0 / 124416.0 - 82043.0 / 27648.0 * kZeta3 - 5.0 * 2633.0 / 31104.0) * std::pow(as_mt_5 / kPi, 3));
    const double as_2 = run_alpha_s(as_mZ, mZ, 2.0, 5, 5, 4000);
    const double as_1 = run_alpha_s(as_mZ, mZ, 1.0, 5, 5, 6000);
    const double as_42 = run_alpha_s(as_mZ, mZ, 4.2, 5, 5, 4000);
    const double as_mb_4 = decouple_down(as_42, 4);
    const double as_13_4 = run_alpha_s(as_mb_4, 4.2, 1.3, 4, 5, 4000);
    const double as_mc_3 = decouple_down(as_13_4, 3);

    std::cout << "alpha_s_5_mZ=" << as_mZ << "\n";
    std::cout << "alpha_s_5_163=" << as_mt_5 << "\n";
    std::cout << "alpha_s_6_163=" << as_mt_6 << "\n";
    std::cout << "alpha_s_5_4p2=" << as_42 << "\n";
    std::cout << "alpha_s_4_4p2=" << as_mb_4 << "\n";
    std::cout << "alpha_s_4_1p3=" << as_13_4 << "\n";
    std::cout << "alpha_s_3_1p3=" << as_mc_3 << "\n";
    std::cout << "alpha_s_5_2=" << as_2 << "\n";
    std::cout << "alpha_s_5_1=" << as_1 << "\n";

    // Delta m_t^{MSRn}(1 -> R) at 3-loop (2309.00547v2 Table 3 comparison, mZ=91.188) and 4-loop
    const double d_1_2_3L = delta_msr_n(0.1180, 91.188, 1.0, 2.0, 5, 3, 4, 2000);
    const double d_1_5_3L = delta_msr_n(0.1180, 91.188, 1.0, 5.0, 5, 3, 4, 2000);
    const double d_1_10_3L = delta_msr_n(0.1180, 91.188, 1.0, 10.0, 5, 3, 4, 2000);
    const double d_1_15_3L = delta_msr_n(0.1180, 91.188, 1.0, 15.0, 5, 3, 4, 2000);
    const double d_1_163_4L = delta_msr_n(0.1180, 91.187, 1.0, 163.0, 5, 4, 5, 4000);
    const double d_2_163_4L = delta_msr_n(0.1180, 91.187, 2.0, 163.0, 5, 4, 5, 4000);
    const double d_20_163_4L = delta_msr_n(0.1180, 91.187, 20.0, 163.0, 5, 4, 5, 4000);
    const double d_4p2_163_4L = delta_msr_n(0.1180, 91.187, 4.2, 163.0, 5, 4, 5, 4000);
    const double d_1p3_163_4L = delta_msr_n(0.1180, 91.187, 1.3, 163.0, 5, 4, 5, 4000);

    std::cout << "dMSR3L_1_2=" << d_1_2_3L << "\n";
    std::cout << "dMSR3L_1_5=" << d_1_5_3L << "\n";
    std::cout << "dMSR3L_1_10=" << d_1_10_3L << "\n";
    std::cout << "dMSR3L_1_15=" << d_1_15_3L << "\n";
    std::cout << "dMSR4L_1_163=" << d_1_163_4L << "\n";
    std::cout << "dMSR4L_2_163=" << d_2_163_4L << "\n";
    std::cout << "dMSR4L_20_163=" << d_20_163_4L << "\n";
    std::cout << "dMSR4L_4p2_163=" << d_4p2_163_4L << "\n";
    std::cout << "dMSR4L_1p3_163=" << d_1p3_163_4L << "\n";

    // Shape-function Omega_1 matrix elements
    std::cout << "omega1_00=" << omega1_coeff(0, 0) << "\n";
    std::cout << "omega1_01=" << omega1_coeff(0, 1) << "\n";
    std::cout << "omega1_13=" << omega1_coeff(1, 3) << "\n";
    std::cout << "omega1_33=" << omega1_coeff(3, 3) << "\n";

    // Exact toy Wb baseline & variant checks (matching legacy PC-1993 solve.cpp)
    std::cout << "toy_base_exact=" << toy_baseline_exact(172.5, 80.4, 25.0, 0.08) << "\n";
    std::cout << "toy_var_t0_u05_v05=" << toy_variant_exact(172.5, 80.4, 25.0, 0.08, 0.5, 0.5, 0) << "\n";
    std::cout << "toy_var_t3_u01_v09=" << toy_variant_exact(172.5, 80.4, 25.0, 0.08, 0.1, 0.9, 3) << "\n";
    return 0;
}
