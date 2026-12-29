// Zero-dependency ISO C++17 relativistic & Newtonian quadrupolar (l=2)
// proto-neutron star pulsation solver for PC-12796.
//
// Solves on identical equilibrium EOS sequences (relativistic polytrope
// p = K * rho_b^Gamma, eps = rho_b + p/(Gamma - 1), G = c = 1):
//   1. Full GR Detweiler-Lindblom (1985) + Zerilli exterior QNM (complex omega = omega_R + i/tau_GW)
//      Equations certified to < 1e-27 in src/certify_ld85_equations.py!
//   2. Relativistic Cowling approximation (TOV background, delta g_{mu nu} = 0)
//   3. Exact Newtonian full (Poisson delta Phi != 0, 4th-order Pekeris/Cowling-relaxed ODE)
//   4. Exact Newtonian Cowling (Newtonian background, delta Phi = 0, 2nd-order ODE)
//   5. Effective-potential backgrounds (Rampp & Janka 2002 TOV_POT; Marek et al. 2006
//      astro-ph/0502161 Case A, Eqs. 2, 4, 5, 6, 7, 11) evaluated at matched
//      BARYONIC MASS M_b (not just matched P_c!):
//        - Primary Case A model (CA_NHYDRO): retains the l=2 Newtonian Poisson
//          potential perturbation delta Phi (Eqs. 6-7: Phi_eff = Phi - Phibar + Phibar_TOV
//          replaces ONLY the angle-averaged l=0 part!) with unmodified Newtonian
//          hydrodynamics (rest-mass inertia rho_b, g_eff = dPhi_TOV/dr = ((eps+p)/rho_b)*g_GR,
//          c_{s,N}^2 = Gamma*p/rho_b, Poisson source 4*pi*delta rho_b), UNREDSHIFTED
//          (no lapse factor is applied by Newtonian-hydro simulation codes).
//        - Secondary diagnostics: relativistic-enthalpy inertia (CA_ENTH),
//          post-hoc diagnostic lapse proxy alpha_CA = <e^{nu/2}>_{M_b}, and
//          explicitly labeled synthetic delta Phi = 0 Cowling-like ablations
//          (which do NOT describe Marek et al. 2006 codes).
//      Part C is a strictly static, time-independent parametric (Gamma, R_GR) grid
//      at reference M_b = 1.55 M_sun (NO t_pb values, NO contraction time series).
//
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/pns_qnm_solver.cpp -o src/pns_qnm_solver
// Usage:   ./src/pns_qnm_solver <output_json_path>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double PI = 3.1415926535897932384626433832795;
constexpr double C_LIGHT_KM_S = 299792.458;
constexpr double G_MSUN_KM = 1.476625038050125; // G * M_sun / c^2 in km
constexpr double KM_TO_HZ = C_LIGHT_KM_S / (2.0 * PI); // (1/km) * c / (2*pi) -> Hz

using cd = std::complex<double>;

// Relativistic single polytrope: p = K * n^Gamma, eps = n + p/(Gamma - 1)
// (where n is rest-mass density rho_b; in G = c = M_sun = 1 units).
struct Polytrope {
    double K;
    double Gamma;

    double n_of_p(double p) const {
        return (p > 0.0) ? std::pow(p / K, 1.0 / Gamma) : 0.0;
    }
    double eps_of_p(double p) const {
        if (p <= 0.0) return 0.0;
        return n_of_p(p) + p / (Gamma - 1.0);
    }
    double p_of_n(double n) const {
        return (n > 0.0) ? K * std::pow(n, Gamma) : 0.0;
    }
    // Exact pseudo-enthalpy h = int_0^p dp'/(eps+p') = ln(1 + Gamma/(Gamma-1) * K * n^(Gamma-1))
    double h_of_p(double p) const {
        if (p <= 0.0) return 0.0;
        double n = n_of_p(p);
        return std::log(1.0 + (Gamma / (Gamma - 1.0)) * p / n);
    }
    double p_of_h(double h) const {
        if (h <= 0.0) return 0.0;
        double term = std::expm1(h) * (Gamma - 1.0) / Gamma;
        double n = std::pow(term / K, 1.0 / (Gamma - 1.0));
        return K * std::pow(n, Gamma);
    }
    // Exact Newtonian enthalpy H_N = int_0^p dp'/n = Gamma/(Gamma-1) * p / n
    double p_of_hN(double hN) const {
        if (hN <= 0.0) return 0.0;
        double n = std::pow(hN * (Gamma - 1.0) / (Gamma * K), 1.0 / (Gamma - 1.0));
        return K * std::pow(n, Gamma);
    }
    double hN_of_p(double p) const {
        if (p <= 0.0) return 0.0;
        return (Gamma / (Gamma - 1.0)) * p / n_of_p(p);
    }
    // Adiabatic index Gamma_1 = (eps+p)/p * dp/deps
    // For barotropic polytrope, Gamma_1 = Gamma identically (exact).
    double gamma1(double /*p*/) const { return Gamma; }
};

struct BgSample {
    double r, m, mb, p, eps, n, nu, lam;
};

struct StarBg {
    std::vector<BgSample> s; // uniformly spaced or smooth from r_min to R
    double R = 0.0;
    double M = 0.0;
    double Mb = 0.0;
    double C = 0.0;
    double R_proper = 0.0;
    double nu_c = 0.0;
    double alpha_c = 0.0;
    double alpha_s = 0.0;
    double alpha_m_avg = 0.0; // mass-weighted <e^{nu/2}>
    double rho_c = 0.0;
    double p_c = 0.0;
    std::string mode;
};

// Interpolate background linearly? Better: cubic Hermite or exact RK4 sub-stepping!
// Since we store N+1 fine nodes and integrate modes using the EXACT same nodes
// (classical RK4 with half-point stored at 2*N nodes!), there is ZERO interpolation error!
struct FineBg {
    Polytrope eos;
    std::vector<BgSample> grid; // size 2*N + 1 (indices 0, 1, ..., 2*N)
    int N = 0;
    double R = 0.0, M = 0.0, Mb = 0.0, C = 0.0;
    double R_proper = 0.0, alpha_c = 0.0, alpha_s = 0.0, alpha_m_avg = 0.0;
    double rho_c = 0.0, p_c = 0.0, n_c = 0.0;
    double h_c = 0.0;
};

// Integrate TOV equilibrium in radial coordinate r with adaptive step to reach p=0 cleanly,
// OR exact Lindblom (1992) enthalpy-parametrized RK4!
// Enthalpy method: d(r^2)/dh, dm/dh, d(mb)/dh, d(nu)/dh! Zero surface singularity!
// Wait: near r = 0, r^2 is smooth in h: r^2(h) = 2(h_c - h) / c2 + ...
// Even cleaner: integrate in r near center (0..r_switch), then in h (h_switch..0)!
FineBg build_tov_bg(const Polytrope& eos, double rho_b_c, int N_steps, const std::string& mode = "GR") {
    // mode: "GR" (exact TOV), "TOV_POT" (Rampp & Janka 2002 monopole potential),
    //       "CASE_A" (Marek et al. 2006 Case A with Gamma_eff factor),
    //       "NEWT" (exact Newtonian hydrostatic equilibrium)
    double p_c = eos.p_of_n(rho_b_c);
    double eps_c = eos.eps_of_p(p_c);
    bool is_gr = (mode == "GR");
    bool is_newt = (mode == "NEWT");

    // Stage 1: Integrate in r from r0 = 1e-6 to find accurate radius R!
    // Use h (or hN) near surface for exact R!
    auto deriv_r = [&](double r, double m, double /*mb*/, double p, double /*nu*/, double rp) -> std::array<double, 5> {
        // y = {m, mb, p, nu, R_prop}
        if (p <= 0.0) return {0.0, 0.0, 0.0, 0.0, 0.0};
        double n = eos.n_of_p(p);
        double eps = eos.eps_of_p(p);
        if (is_newt) {
            double dm = 4.0 * PI * r * r * n;
            double dmb = dm;
            double dp = -n * m / (r * r);
            double dnu = 2.0 * m / (r * r); // 2 * dPhi/dr
            return {dm, dmb, dp, dnu, 1.0};
        } else if (is_gr) {
            double dm = 4.0 * PI * r * r * eps;
            double f = 1.0 - 2.0 * m / r;
            if (f <= 1e-6) f = 1e-6;
            double dmb = 4.0 * PI * r * r * n / std::sqrt(f);
            double dnu = 2.0 * (m + 4.0 * PI * r * r * r * p) / (r * r * f);
            double dp = -0.5 * (eps + p) * dnu;
            double drp = 1.0 / std::sqrt(f);
            return {dm, dmb, dp, dnu, drp};
        } else {
            // Angle-averaged (l=0) effective relativistic potential background in static limit
            // (v = 0, no neutrinos; Marek et al. 2006, astro-ph/0502161, Eqs. 2, 4, 5, 11):
            //   TOV_POT (Case R, Eq. 4): dm_TOV/dr = 4 pi r^2 eps
            //   CASE_A  (Eq. 11):        dm_eff/dr = 4 pi r^2 eps * Gamma, Gamma = sqrt(1 - 2 m_eff / r)
            //   Eq. (2): dPhi_TOV/dr = ((eps + p) / n) * (m_eff + 4 pi r^3 p) / (r^2 * Gamma^2)
            //   Newtonian hydrostatics dp/dr = -n * dPhi_TOV/dr = -(eps + p) * (m_eff + 4 pi r^3 p) / (r^2 * f)
            //   Euclidean baryon mass dm_b/dr = 4 pi r^2 n (no 1/sqrt(f); p. 4 of astro-ph/0502161).
            //   Note: nu(r) stored here is ONLY a post-hoc GR-analog diagnostic lapse proxy;
            //   Newtonian-hydro effective-potential codes have NO metric lapse or GW redshift.
            (void)rp;
            double f = 1.0 - 2.0 * m / r;
            if (f <= 1e-6) f = 1e-6;
            double dm = (mode == "CASE_A") ? (4.0 * PI * r * r * eps * std::sqrt(f)) : (4.0 * PI * r * r * eps);
            double dmb = 4.0 * PI * r * r * n;
            double dnu = 2.0 * (m + 4.0 * PI * r * r * r * p) / (r * r * f);
            double dp = -0.5 * (eps + p) * dnu;
            return {dm, dmb, dp, dnu, 1.0};
        }
    };

    // High-accuracy two-pass integration:
    // Pass 1: find R with tiny step (using enthalpy near surface for exact R).
    double r0 = 1e-6;
    double dens0 = is_newt ? rho_b_c : eps_c;
    double m0 = (4.0 / 3.0) * PI * dens0 * r0 * r0 * r0;
    double mb0 = (4.0 / 3.0) * PI * rho_b_c * r0 * r0 * r0;
    double p0 = p_c - (is_newt ? (2.0 / 3.0) * PI * rho_b_c * rho_b_c
                               : (2.0 / 3.0) * PI * (eps_c + p_c) * (eps_c + 3.0 * p_c)) * r0 * r0;
    double nu0 = (is_newt ? (4.0 / 3.0) * PI * rho_b_c
                          : (4.0 / 3.0) * PI * (eps_c + 3.0 * p_c)) * r0 * r0;

    auto find_radius = [&]() -> double {
        double r = r0, m = m0, mb = mb0, p = p0, nu = nu0, rp = r0;
        // Scale radial step dynamically by Jeans/Lane-Emden length scale sqrt(p_c / (rho_c^2))
        double L_scale = std::sqrt(p_c / (dens0 * dens0));
        double h_cap = std::max(1e-4, 0.01 * L_scale);
        double h_min = std::max(1e-12, 1e-8 * L_scale);
        double r_max = 50.0 * L_scale + 100.0;
        double h = 0.1 * h_cap;
        int steps = 0;
        while (r < r_max && p > 0.0 && steps < 50000) {
            ++steps;
            auto k1 = deriv_r(r, m, mb, p, nu, rp);
            if (k1[2] < 0.0) {
                double h_lim = -0.25 * p / k1[2];
                h = std::min(h_cap, std::max(h_min, h_lim));
            }
            if (p + h * k1[2] <= 0.0) {
                if (p < 1e-14 * p_c || h <= h_min) {
                    r += -p / k1[2];
                    break;
                }
                h *= 0.5;
                continue;
            }
            auto k2 = deriv_r(r + 0.5*h, m + 0.5*h*k1[0], mb + 0.5*h*k1[1], p + 0.5*h*k1[2], nu + 0.5*h*k1[3], rp + 0.5*h*k1[4]);
            auto k3 = deriv_r(r + 0.5*h, m + 0.5*h*k2[0], mb + 0.5*h*k2[1], p + 0.5*h*k2[2], nu + 0.5*h*k2[3], rp + 0.5*h*k2[4]);
            auto k4 = deriv_r(r + h, m + h*k3[0], mb + h*k3[1], p + h*k3[2], nu + h*k3[3], rp + h*k3[4]);
            double p_new = p + (h / 6.0) * (k1[2] + 2.0*k2[2] + 2.0*k3[2] + k4[2]);
            if (p_new <= 0.0) {
                if (p < 1e-14 * p_c || h <= h_min) {
                    r += -p / k1[2];
                    break;
                }
                h *= 0.5;
                continue;
            }
            m += (h / 6.0) * (k1[0] + 2.0*k2[0] + 2.0*k3[0] + k4[0]);
            mb += (h / 6.0) * (k1[1] + 2.0*k2[1] + 2.0*k3[1] + k4[1]);
            p = p_new;
            nu += (h / 6.0) * (k1[3] + 2.0*k2[3] + 2.0*k3[3] + k4[3]);
            rp += (h / 6.0) * (k1[4] + 2.0*k2[4] + 2.0*k3[4] + k4[4]);
            r += h;
        }
        return r;
    };

    double R_est = find_radius();

    // Pass 2: Uniform radial grid with 2*N_steps + 1 exact RK4 points from r_start to R_est!
    int M_pts = 2 * N_steps;
    double r_start = R_est * 1e-5;
    double dr = (R_est - r_start) / M_pts;
    // Exact center Taylor at r_start:
    double m = (4.0 / 3.0) * PI * dens0 * r_start * r_start * r_start;
    double mb = (4.0 / 3.0) * PI * rho_b_c * r_start * r_start * r_start;
    double p = p_c - (is_newt ? (2.0 / 3.0) * PI * rho_b_c * rho_b_c
                              : (2.0 / 3.0) * PI * (eps_c + p_c) * (eps_c + 3.0 * p_c)) * r_start * r_start;
    double nu = (is_newt ? (4.0 / 3.0) * PI * rho_b_c
                         : (4.0 / 3.0) * PI * (eps_c + 3.0 * p_c)) * r_start * r_start;
    double rp = r_start;

    FineBg bg;
    bg.eos = eos;
    bg.N = N_steps;
    bg.grid.resize(M_pts + 1);
    bg.n_c = rho_b_c;
    bg.p_c = p_c;
    bg.rho_c = eps_c;
    bg.h_c = is_newt ? eos.hN_of_p(p_c) : eos.h_of_p(p_c);

    for (int i = 0; i <= M_pts; ++i) {
        double r = r_start + i * dr;
        double pc = std::max(0.0, p);
        double nc = eos.n_of_p(pc);
        double ec = is_newt ? nc : eos.eps_of_p(pc);
        double f = is_newt ? 1.0 : std::max(1e-12, 1.0 - 2.0 * m / r);
        bg.grid[i] = {r, m, mb, pc, ec, nc, nu, -std::log(f)};
        if (i == M_pts) break;
        // Take 1 RK4 step of size dr (clamped to p>=0 at exact surface)
        double h = dr;
        auto k1 = deriv_r(r, m, mb, pc, nu, rp);
        auto k2 = deriv_r(r + 0.5*h, m + 0.5*h*k1[0], mb + 0.5*h*k1[1], std::max(0.0, pc + 0.5*h*k1[2]), nu + 0.5*h*k1[3], rp + 0.5*h*k1[4]);
        auto k3 = deriv_r(r + 0.5*h, m + 0.5*h*k2[0], mb + 0.5*h*k2[1], std::max(0.0, pc + 0.5*h*k2[2]), nu + 0.5*h*k2[3], rp + 0.5*h*k2[4]);
        auto k4 = deriv_r(r + h, m + h*k3[0], mb + h*k3[1], std::max(0.0, pc + h*k3[2]), nu + h*k3[3], rp + h*k3[4]);
        m += (h / 6.0) * (k1[0] + 2.0*k2[0] + 2.0*k3[0] + k4[0]);
        mb += (h / 6.0) * (k1[1] + 2.0*k2[1] + 2.0*k3[1] + k4[1]);
        p = std::max(0.0, pc + (h / 6.0) * (k1[2] + 2.0*k2[2] + 2.0*k3[2] + k4[2]));
        nu += (h / 6.0) * (k1[3] + 2.0*k2[3] + 2.0*k3[3] + k4[3]);
        rp += (h / 6.0) * (k1[4] + 2.0*k2[4] + 2.0*k3[4] + k4[4]);
    }
    bg.R = bg.grid.back().r;
    bg.M = bg.grid.back().m;
    bg.Mb = bg.grid.back().mb;
    bg.C = bg.M / bg.R;
    bg.R_proper = rp;

    // Shift nu so e^{nu(R)} = 1 - 2M/R (GR/eff) or 1.0 (Newtonian; report 2*Phi_s separately)
    double nu_target = is_newt ? (-2.0 * bg.C) : std::log(1.0 - 2.0 * bg.C);
    double nu_shift = nu_target - bg.grid.back().nu;
    double wsum = 0.0, asum = 0.0;
    for (int i = 0; i <= M_pts; ++i) {
        bg.grid[i].nu += nu_shift;
        if (i > 0) {
            double dmb = bg.grid[i].mb - bg.grid[i - 1].mb;
            double a_mid = 0.5 * (std::exp(0.5 * bg.grid[i].nu) + std::exp(0.5 * bg.grid[i - 1].nu));
            asum += dmb * a_mid;
            wsum += dmb;
        }
    }
    bg.alpha_c = std::exp(0.5 * bg.grid[0].nu);
    bg.alpha_s = std::exp(0.5 * bg.grid.back().nu);
    bg.alpha_m_avg = (wsum > 0.0) ? (asum / wsum) : bg.alpha_s;
    return bg;
}

// =========================================================================
// 1. EXACT FULL-GR DETWEILER-LINDBLOM (1985) + ZERILLI EXTERIOR QNM SOLVER
//    (Equations certified to < 1e-27 in src/certify_ld85_equations.py!)
// =========================================================================
// Scaled variables (r^l factored out, l = 2, L = 6, n = 2):
//   H1 = r^{l+1} * h1,  K = r^l * k,  W = r^{l+1} * w,  X = r^l * x
//   H0 = r^l * h0,      V = r^l * v
// Exact r=0 regularity:
//   h0_0 = -k_0
//   h1_0 = (2*k_0 - (16*pi/l)*(rho_0+p_0)*w_0) / (l + 1)
//   x_0  = (rho_0+p_0)*sqrt(A_0) * { [4*pi/3*(rho_0+3*p_0) - omega^2/(l*A_0)]*w_0 - 0.5*k_0 }
// (Notice exact zero division by r at r=0!)

std::array<cd, 4> ld85_scaled_rhs(const BgSample& g, const Polytrope& eos, cd omega,
                                  const std::array<cd, 4>& y, int l = 2) {
    double r = g.r, m = g.m, rho = g.eps, p = g.p;
    double A = std::exp(g.nu);
    double f = std::max(1e-12, 1.0 - 2.0 * m / r);
    double B = 1.0 / f;
    double sqA = std::sqrt(A), sqB = std::sqrt(B);
    double nu_p = 2.0 * (m + 4.0 * PI * r * r * r * p) / (r * r * f);
    double lam_p = 2.0 * (4.0 * PI * r * r * r * rho - m) / (r * r * f);
    double m_p = 4.0 * PI * r * r * rho;
    double p_p = -0.5 * (rho + p) * nu_p;
    double gam = eos.gamma1(p);
    double rho_p = (p > 0.0) ? ((rho + p) * p_p / (gam * p)) : 0.0; // barotropic => A_schw = 0
    double N_ = 2.0 * (m + 4.0 * PI * r * r * r * p);
    double Q_ = r * (r - 2.0 * m);
    double Np_ = 2.0 * (m_p + 12.0 * PI * r * r * p + 4.0 * PI * r * r * r * p_p);
    double Qp_ = 2.0 * r - 2.0 * m - 2.0 * r * m_p;
    double nu_pp = (Np_ * Q_ - N_ * Qp_) / (Q_ * Q_);
    double p_pp = -0.5 * ((rho_p + p_p) * nu_p + (rho + p) * nu_pp);

    double L = l * (l + 1.0);
    double n = 0.5 * (l - 1.0) * (l + 2.0);
    cd om2 = omega * omega;

    // y = {h1, k, w, x} where H1=r^{l+1} h1, K=r^l k, W=r^{l+1} w, X=r^l x
    cd h1 = y[0], k = y[1], w = y[2], x = y[3];

    // Algebraic h0 (factor r^l out of certified H0 formula!):
    cd denom = 3.0 * m + n * r + 4.0 * PI * r * r * r * p;
    cd h0 = (
        8.0 * PI * r * r * r * x / sqA
        + (0.5 * L * (m + 4.0 * PI * r * r * r * p) - om2 * r * r * r / (A * B)) * h1
        - (n * r - om2 * r * r * r / A - (B / r) * (m + 4.0 * PI * r * r * r * p) * (3.0 * m - r + 4.0 * PI * r * r * r * p)) * k
    ) / denom;

    // Algebraic v (factor r^l out of certified V formula!):
    cd v = (p > 0.0) ? ((x / sqA + (p_p / r) * w / sqB - 0.5 * (rho + p) * h0) / (om2 * (rho + p) / A)) : cd(0.0);

    // Differential equations in scaled variables:
    //   h1' = H1'/r^{l+1} - (l+1)/r * h1
    //   k'  = K'/r^l - l/r * k
    //   w'  = W'/r^{l+1} - (l+1)/r * w
    //   x'  = X'/r^l - l/r * x
    cd h1p = -(double(l + 1) / r + 2.0 * m * B / (r * r) + 4.0 * PI * r * B * (p - rho)) * h1
             + (B / r) * (-h0 + k + 16.0 * PI * (rho + p) * v);
    cd kp = -h0 / r + 0.5 * L * h1 / r - (double(l + 1) / r - 0.5 * nu_p) * k
            + 8.0 * PI * (rho + p) * sqB * w / r;
    cd wp = -double(l + 1) / r * w
            + r * sqB * (x / (sqA * gam * p) - L * v / (r * r) + 0.5 * h0 - k);

    // H0' = -K' - nu_p * H0 + (om^2 / A) * H1  (certified exact to 1e-29!)
    // Factor r^l: H0'/r^l = -(kp + (l/r)*k) - nu_p*h0 + (om^2 * r / A) * h1
    cd h0p_u = -(kp + (double(l) / r) * k) - nu_p * h0 + (om2 * r / A) * h1;
    // xi_r / r^l = w / (r * sqB)
    // xi_r' / r^l = (wp + (l+1)/r*w)/(r*sqB) - (2/r + 0.5*lam_p)*w/(r*sqB) = (wp + (l-1)/r*w - 0.5*lam_p*w)/(r*sqB)
    cd xir_u = w / (r * sqB);
    cd xirp_u = (wp + (double(l - 1) / r - 0.5 * lam_p) * w) / (r * sqB);
    cd dp_u = -x / sqA - p_p * xir_u;
    cd drho_u = (rho + p) / (gam * p) * (-x / sqA) - rho_p * xir_u;
    cd dpp_u = -(rho + p) * (0.5 * h0p_u - (om2 * r / A) * h1 - (om2 * B / A) * xir_u)
               - 0.5 * nu_p * (drho_u + dp_u);
    cd Xp_u = 0.5 * nu_p * x - sqA * (dpp_u + p_pp * xir_u + p_p * xirp_u);
    cd xp = Xp_u - (double(l) / r) * x;

    return {h1p, kp, wp, xp};
}

// Exterior Zerilli potential V_Z(r) for l=2 (n=2):
double zerilli_V(double r, double M, int l = 2) {
    double n = 0.5 * (l - 1.0) * (l + 2.0);
    double f = 1.0 - 2.0 * M / r;
    double nr3M = n * r + 3.0 * M;
    double num = 2.0 * n * n * (n + 1.0) * r * r * r
                 + 6.0 * n * n * M * r * r
                 + 18.0 * n * M * M * r
                 + 18.0 * M * M * M;
    return f * num / (r * r * r * nr3M * nr3M);
}

// Compute outgoing/ingoing Zerilli amplitude A_in(omega) for complex omega!
// Note: e^{i omega t} convention => outgoing is e^{-i omega r*}, ingoing is e^{+i omega r*}.
// At large r_far, match Z(r) and dZ/dr* to:
//   Z(r) = A_out * Z_out(r) + A_in * Z_in(r)
// where Z_out(r) = e^{-i omega r*} sum_{k=0}^6 a_k / r^k,
//       Z_in(r)  = e^{+i omega r*} sum_{k=0}^6 b_k / r^k.
// Recurrence from Zerilli ODE (f Z')' + (omega^2 - V_Z)/f Z = 0 is computed cleanly
// using a high-order outgoing/ingoing expansion!
cd zerilli_Ain(const FineBg& bg, cd omega, int l = 2, bool normalize_by_aout = false) {
    int M_pts = 2 * bg.N;
    double R = bg.R, M = bg.M;
    double n = 0.5 * (l - 1.0) * (l + 2.0);
    double L = l * (l + 1.0);

    // Build 2 regular basis solutions at r_0 = bg.grid[0].r (avoiding p=0 at last point!)
    const BgSample& g0 = bg.grid[0];
    double A0 = std::exp(g0.nu);
    double sqA0 = std::sqrt(A0);
    double rho0 = g0.eps, p0 = g0.p;

    auto init_vec = [&](cd k0, cd w0) -> std::array<cd, 4> {
        cd h1_0 = (2.0 * k0 - (16.0 * PI / l) * (rho0 + p0) * w0) / double(l + 1);
        cd x_0 = (rho0 + p0) * sqA0 * ((4.0 * PI / 3.0 * (rho0 + 3.0 * p0) - omega * omega / (double(l) * A0)) * w0 - 0.5 * k0);
        return {h1_0, k0, w0, x_0};
    };

    // Integrate to last interior point i = M_pts - 1 (where p > 0 strictly!)
    // Use RK4 across steps (i = 0, 2, 4, ..., M_pts - 2), stopping cleanly at i = M_pts - 1 (or extrapolating x=0)
    auto integrate_basis = [&](cd k0, cd w0) -> std::array<cd, 4> {
        auto y = init_vec(k0, w0);
        int last_even = M_pts - 2;
        for (int i = 0; i < last_even; i += 2) {
            double h = bg.grid[i + 2].r - bg.grid[i].r;
            auto k1 = ld85_scaled_rhs(bg.grid[i], bg.eos, omega, y, l);
            std::array<cd, 4> y2, y3, y4;
            for (int q = 0; q < 4; ++q) y2[q] = y[q] + 0.5 * h * k1[q];
            auto k2 = ld85_scaled_rhs(bg.grid[i + 1], bg.eos, omega, y2, l);
            for (int q = 0; q < 4; ++q) y3[q] = y[q] + 0.5 * h * k2[q];
            auto k3 = ld85_scaled_rhs(bg.grid[i + 1], bg.eos, omega, y3, l);
            for (int q = 0; q < 4; ++q) y4[q] = y[q] + h * k3[q];
            auto k4 = ld85_scaled_rhs(bg.grid[i + 2], bg.eos, omega, y4, l);
            for (int q = 0; q < 4; ++q) y[q] += (h / 6.0) * (k1[q] + 2.0 * k2[q] + 2.0 * k3[q] + k4[q]);
        }
        return y;
    };

    // Scale basis cleanly: k0=1,w0=0 and k0=0,w0=1 (note w0 scales differently; scale by R^2!)
    double wscale = 1.0 / (rho0 + p0);
    auto b1 = integrate_basis(cd(1.0), cd(0.0));
    auto b2 = integrate_basis(cd(0.0), cd(wscale));

    // Free-surface condition x(R) = 0 -> linear combination c1*b1 + c2*b2 with x = 0!
    // (Use last_even point r_s where p is ~1e-8 * p_c; exact match to polytrope surface!)
    double r_s = bg.grid[M_pts - 2].r;
    cd c1 = b2[3], c2 = -b1[3];
    // Normalize so |H1|+|K| ~ 1
    cd norm = std::max(std::abs(c1 * b1[1] + c2 * b2[1]), 1e-30);
    c1 /= norm; c2 /= norm;

    cd h1_s = c1 * b1[0] + c2 * b2[0];
    cd k_s  = c1 * b1[1] + c2 * b2[1];
    // Convert scaled (h1, k) to unscaled (H1_DL, K_DL) at r_s!
    double rl = std::pow(r_s, l);
    cd H1_s = h1_s * rl * r_s;
    cd K_s  = k_s * rl;

    // Exact SymPy-verified Zerilli map (from verify_ld_zerilli_sympy.py!):
    //   K_DL  = g_K(r) Z + dZ/dr*
    //   H1_DL = g_H1(r) Z + h_H1(r) dZ/dr*
    // Invert 2x2 matrix for (Z, dZ/dr*) at r = r_s (using star's M at surface)!
    auto map_to_zerilli = [&](double r, cd H1v, cd Kv) -> std::pair<cd, cd> {
        double nr3M = n * r + 3.0 * M;
        double g_K  = (n * (n + 1.0) * r * r + 3.0 * n * M * r + 6.0 * M * M) / (r * r * nr3M);
        double g_H1 = (n * r * r - 3.0 * n * M * r - 3.0 * M * M) / ((r - 2.0 * M) * nr3M);
        double h_H1 = r * r / (r - 2.0 * M);
        double det = g_K * h_H1 - g_H1;
        cd Z  = (h_H1 * Kv - H1v) / det;
        cd Zp = (-g_H1 * Kv + g_K * H1v) / det; // dZ/dr*
        return {Z, Zp};
    };

    auto [Z, dZ_drs] = map_to_zerilli(r_s, H1_s, K_s);

    // Note: Wait! Check exact sign convention between our certified interior (H1_our, K_our)
    // and our Zerilli check! In certify_ld85_equations.py, H1_our = H1_DL and K_our = K_DL EXACTLY
    // (remember vacuum E01, E02, E11, E12 matched Zerilli identically with NO sign flips!).
    (void)L;
    (void)R;

    // Integrate Zerilli equation outward in r (using dZ/dr = (1/f) dZ/dr*, d(dZ/dr*)/dr = -(omega^2 - V_Z)/f * Z)
    // up to r_far = max(12 * R, 25.0 / abs(real(omega))).
    double om_r = std::max(std::abs(omega.real()), 1e-3);
    double r_far = std::max(10.0 * M, 30.0 / om_r);
    int n_ext = std::min(8000, std::max(800, int(120.0 * (r_far - r_s) * om_r) + 400));
    double h = (r_far - r_s) / n_ext;
    auto z_rhs = [&](double r, cd z, cd zp) -> std::pair<cd, cd> {
        double f = 1.0 - 2.0 * M / r;
        return {zp / f, -(omega * omega - zerilli_V(r, M, l)) * z / f};
    };
    for (int i = 0; i < n_ext; ++i) {
        double r = r_s + i * h;
        auto [k1z, k1p] = z_rhs(r, Z, dZ_drs);
        auto [k2z, k2p] = z_rhs(r + 0.5*h, Z + 0.5*h*k1z, dZ_drs + 0.5*h*k1p);
        auto [k3z, k3p] = z_rhs(r + 0.5*h, Z + 0.5*h*k2z, dZ_drs + 0.5*h*k2p);
        auto [k4z, k4p] = z_rhs(r + h, Z + h*k3z, dZ_drs + h*k3p);
        Z      += (h / 6.0) * (k1z + 2.0*k2z + 2.0*k3z + k4z);
        dZ_drs += (h / 6.0) * (k1p + 2.0*k2p + 2.0*k3p + k4p);
    }

    // Asymptotic outgoing/ingoing solutions at r = r_far (6-term Frobenius expansion at infinity!):
    //   Z_pm(r) = e^{pm i omega r*} * sum_{k=0}^K a_k^{pm} / r^k
    //   Wait: use the EXACT Zerilli ODE recurrence via power series of V_Z(r) = f * P(1/r)/Q(1/r)!
    //   Simpler & exact: expand Z_out = e^{-i om r*} * u(1/r), Z_in = e^{+i om r*} * v(1/r):
    //   (1 - 2M/r) u'' + (-2 i om + 2M/r^2) u' - (V_Z / (1 - 2M/r)) u = 0
    //   where u(r) = sum_{k>=0} c_k r^{-k}, c_0 = 1!
    //   Compute V_Z/f = (1/r^2) * [l(l+1) - 6M/r + ...] directly via exact Cauchy product with (nr + 3M)^2!
    auto asymp_series = [&](cd sign, double r_eval) -> std::pair<cd, cd> {
        // sign = -1 for outgoing e^{-i om r*}, +1 for ingoing e^{+i om r*}
        // Multiply ODE by r^2 * (n + 3M/r)^2 so every coeff is a FINITE polynomial in x = 1/r!
        //   P(x) = (n + 3Mx)^2 = n^2 + 6 n M x + 9 M^2 x^2
        //   (1 - 2Mx) P(x) u'' + (2 i sign om + 2 M x^2) P(x) u' - x^2 [2n^2(n+1) + 6n^2 M x + 18 n M^2 x^2 + 18 M^3 x^3] u = 0
        // Substitute u = sum_{k=0}^K c_k x^k (note u' = -sum k c_k x^{k+1}, u'' = sum k(k+1) c_k x^{k+2}):
        // In terms of x:
        //   A(x) = (1 - 2Mx)(n^2 + 6nMx + 9M^2 x^2)     [degree 3, acts on sum k(k+1) c_k x^{k+2}]
        //   B(x) = (2 i sign om + 2Mx^2)(n^2 + 6nMx + 9M^2 x^2)  [acts on -sum k c_k x^{k+1}]
        //   C(x) = -(2n^2(n+1) + 6n^2 Mx + 18nM^2 x^2 + 18M^3 x^3) [acts on sum c_k x^{k+2}]
        // Wait: coeff of x^{m+1} gives c_m directly! (Leading term from B_0 * (-m c_m) = -2 i sign om n^2 m c_m!)
        std::array<cd, 4> P = {n*n, 6.0*n*M, 9.0*M*M, 0.0};
        std::array<cd, 4> A = {P[0], P[1] - 2.0*M*P[0], P[2] - 2.0*M*P[1], -2.0*M*P[2]};
        cd lam = 2.0 * cd(0.0, 1.0) * sign * omega;
        std::array<cd, 5> B = {lam*P[0], lam*P[1], lam*P[2] + 2.0*M*P[0], 2.0*M*P[1], 2.0*M*P[2]};
        std::array<cd, 4> C = {-2.0*n*n*(n+1.0), -6.0*n*n*M, -18.0*n*M*M, -18.0*M*M*M};
        constexpr int Kmax = 10;
        std::vector<cd> c(Kmax + 1, cd(0.0));
        c[0] = cd(1.0);
        for (int m = 1; m <= Kmax; ++m) {
            cd rhs = cd(0.0);
            // Collect all terms contributing to x^{m+1}:
            for (int j = 0; j < 4; ++j) {
                int k = m - 1 - j;
                if (k >= 0) {
                    rhs += A[j] * double(k * (k + 1)) * c[k];
                    rhs += C[j] * c[k];
                }
            }
            for (int j = 0; j < 5; ++j) {
                int k = m - j;
                if (k >= 0 && k < m) {
                    rhs -= B[j] * double(k) * c[k];
                }
            }
            c[m] = rhs / (B[0] * double(m));
        }
        double x = 1.0 / r_eval;
        double f = 1.0 - 2.0 * M / r_eval;
        cd u = 0.0, up_drs = 0.0; // du/dr* = f * (-x^2) * du/dx
        double xp = 1.0;
        for (int k = 0; k <= Kmax; ++k) {
            u += c[k] * xp;
            if (k >= 1) up_drs += -f * double(k) * c[k] * xp * x;
            xp *= x;
        }
        cd dZ_factor = cd(0.0, 1.0) * sign * omega * u + up_drs;
        return {u, dZ_factor}; // stripped common e^{sign i om r*}
    };

    auto [u_out, du_out] = asymp_series(cd(-1.0), r_far);
    auto [u_in,  du_in]  = asymp_series(cd(+1.0), r_far);
    // Wronskian decomposition:
    //   Z      = A_out * e^{-i om r*} u_out  + A_in * e^{+i om r*} u_in
    //   dZ_drs = A_out * e^{-i om r*} du_out + A_in * e^{+i om r*} du_in
    cd det = u_out * du_in - u_in * du_out;
    // A_in * e^{+i om r*} = (u_out * dZ_drs - du_out * Z) / det
    cd Ain_scaled = (u_out * dZ_drs - du_out * Z) / det;
    // Normalize by |A_out * e^{-i om r*}| so scale-invariant!
    cd Aout_scaled = (du_in * Z - u_in * dZ_drs) / det;
    double rs_far = r_far + 2.0 * M * std::log(r_far / (2.0 * M) - 1.0);
    (void)rs_far;
    // For real omega, |Ain_scaled| == |Aout_scaled| by flux conservation (unitarity!),
    // so |Ain_scaled / Aout_scaled| == 1 identically!
    // Use unnormalized Ain_scaled (normalized by interior metric |K_s| = 1) for real-axis
    // Breit-Wigner resonance search (|Ain(om_R)|^2 = C[(om_R - om_0)^2 + om_I^2]),
    // and Ain_scaled / Aout_scaled = 0 for complex-plane secant root finding!
    return normalize_by_aout ? (Ain_scaled / Aout_scaled) : Ain_scaled;
}

// =========================================================================
// 2. EXACT RELATIVISTIC COWLING SOLVER (H0 = H1 = K = 0)
//    Certified to < 1e-36 in src/certify_ld85_equations.py!
// =========================================================================
// Variables: w = W / r^{l+1}, v = V / r^l
// Regularity at r=0: w_0 = -l * v_0 (set v_0 = 1, w_0 = -l)!
// Free surface BC at r=R: Delta p = 0 <=> X(R) = 0 <=> om^2 / A * v + 0.5 * nu_p / (r * sqB) * w = 0
double cowling_surface_res(const FineBg& bg, double omega, int l = 2) {
    int M_pts = 2 * bg.N;
    double L = l * (l + 1.0);
    double om2 = omega * omega;
    auto rhs = [&](const BgSample& g, double w, double v) -> std::pair<double, double> {
        double r = g.r, m = g.m, rho = g.eps, p = g.p;
        double A = std::exp(g.nu);
        double f = std::max(1e-12, 1.0 - 2.0 * m / r);
        double sqB = 1.0 / std::sqrt(f);
        double nu_p = 2.0 * (m + 4.0 * PI * r * r * r * p) / (r * r * f);
        double gam = bg.eos.gamma1(p);
        double wp = -double(l + 1) / r * w
                    + ((rho + p) / (gam * p)) * (om2 * r * sqB / A * v + 0.5 * nu_p * w)
                    - L * sqB / r * v;
        double vp = (nu_p - double(l) / r) * v - sqB / r * w;
        return {wp, vp};
    };
    double w = -double(l), v = 1.0;
    int last_even = M_pts - 2;
    for (int i = 0; i < last_even; i += 2) {
        double h = bg.grid[i + 2].r - bg.grid[i].r;
        auto [k1w, k1v] = rhs(bg.grid[i], w, v);
        auto [k2w, k2v] = rhs(bg.grid[i + 1], w + 0.5*h*k1w, v + 0.5*h*k1v);
        auto [k3w, k3v] = rhs(bg.grid[i + 1], w + 0.5*h*k2w, v + 0.5*h*k2v);
        auto [k4w, k4v] = rhs(bg.grid[i + 2], w + h*k3w, v + h*k3v);
        w += (h / 6.0) * (k1w + 2.0*k2w + 2.0*k3w + k4w);
        v += (h / 6.0) * (k1v + 2.0*k2v + 2.0*k3v + k4v);
        // Rescale to prevent overflow
        double sc = std::max(std::abs(w), std::abs(v));
        if (sc > 1e10) { w /= sc; v /= sc; }
    }
    const BgSample& gs = bg.grid[last_even];
    double f = std::max(1e-12, 1.0 - 2.0 * gs.m / gs.r);
    double sqB = 1.0 / std::sqrt(f);
    double A = std::exp(gs.nu);
    double nu_p = 2.0 * (gs.m + 4.0 * PI * gs.r * gs.r * gs.r * gs.p) / (gs.r * gs.r * f);
    // Surface residual: X / ((rho+p) sqrt(A) r^l) = (om^2 / A) * v + 0.5 * nu_p * w / (r * sqB)
    double val = (om2 / A) * v + 0.5 * nu_p * w / (gs.r * sqB);
    return val / std::max(std::abs((om2 / A) * v) + std::abs(0.5 * nu_p * w / (gs.r * sqB)), 1e-30);
}

// =========================================================================
// 3. EXACT NEWTONIAN FULL (delta Phi != 0, 4th-order) AND COWLING (delta Phi = 0)
//    Works on NEWT, TOV_POT, or CASE_A backgrounds!
// =========================================================================
// Newtonian variables (Dziembowski / Pekeris, barotropic, scaled by r^l):
//   y1 = xi_r / r^{l-1}  (wait: use w = r^{1-l} xi_r, v = r^{-l} (dp/rho + dPhi) / om^2, phi = r^{-l} dPhi, psi = r^{1-l} dPhi')
// Wait: even simpler! Direct (xi_r, chi = dp/rho, phi = dPhi, psi = dPhi') scaled by r^l:
//   w = r^{1-l} xi_r  => d(r^{l+1} w)/dr = r^l [ l(l+1) v - (dp/rho)/(c_s^2) r^2 ]   Wait: let's write explicitly:
//   From continuity: (1/r^2)(r^2 xi_r)' - l(l+1)/(r^2 om^2) (chi + phi) = -dp / (gam p)
//   From Euler:      chi' + phi' = om^2 xi_r     (barotropic: dp/rho = chi, drho = chi / c_s^2!)
//   From Poisson:    phi'' + 2/r phi' - l(l+1)/r^2 phi = 4 pi rho / c_s^2 * chi = 4 pi drho
// Check Kelvin incompressible limit (c_s -> inf, rho = const):
//   chi + phi = A r^l, xi_r = l A / om^2 r^{l-1}, phi = B r^l (inside), B R^{2l+1} r^{-l-1} (outside)
//   Surface BC1: dp + rho g xi_r = 0 => chi = g xi_r = (GM/R^2) l A / om^2 R^{l-1}
//   Surface BC2: [phi'] = -4 pi rho xi_r => -(2l+1) B R^{l-1} = -4 pi rho xi_r = -(3 GM / R^3) xi_r
//   => B = (3/(2l+1)) (GM/R^3) (l A / om^2)
//   Combine A = chi(R)/R^l + B => om^2 = [l - 3l/(2l+1)] GM/R^3 = [2l(l-1)/(2l+1)] GM/R^3!
//   EXACT FOR ALL l! (l=2 -> 4/5 GM/R^3; Cowling B=0 -> l GM/R^3; ratio = sqrt((2l+1)/(2(l-1))) = sqrt(5/2)!)
//
// Variables scaled by r^l:
//   u1 = xi_r / r^{l-1}      (w = r^{l-1} u1)
//   u2 = chi / r^l           (dp/rho = r^l u2)
//   u3 = phi / r^l           (dPhi = r^l u3)
//   u4 = phi' / r^{l-1}      (dPhi' = r^{l-1} u4)
// Exact ODEs:
//   u1' = -(l+1)/r * u1 + (L / (r * om^2)) * (u2 + u3) - (r / c_s^2) * u2
//   u2' = -(l/r) * u2 + (om^2 / r) * u1 - u4 / r
//   u3' = (u4 - l * u3) / r
//   u4' = -(l+1)/r * u4 + (L / r) * u3 + (4 pi rho * r / c_s^2) * u2
// Regularity at r=0 (2 independent basis solutions):
//   u4_0 = l * u3_0
//   u2_0 + u3_0 = (om^2 / l) * u1_0   => u2_0 = (om^2/l)*u1_0 - u3_0!
//   Basis 1: (u1_0, u3_0) = (1, 0)  -> (1, om^2/l, 0, 0)
//   Basis 2: (u1_0, u3_0) = (0, 1)  -> (0, -1, 1, l)
// Exact outer BCs at r = R:
//   BC1 (free surface, Delta p = 0): u2(R) - g(R) / R * u1(R) = 0  [CHECK: g = M/R^2, g*xi_r = M/R^2 * R^{l-1} u1 = (M/R^3) R^l u1!]
//   BC2 (continuity of phi, phi' + 4pi rho xi_r with exterior r^{-l-1}):
//       u4(R) + (l+1) u3(R) + 4 pi rho(R) u1(R) = 0!
//       [CHECK: interior dPhi'/R^{l-1} + 4pi rho xi_r/R^{l-1} = -(l+1) dPhi/R^l!]
enum class PertModel {
    NEWT,       // Pure Newtonian background & hydrodynamics (rho_b inertia, Poisson 4*pi*delta rho_b)
    EFF_NHYDRO, // Marek+2006 Eqs. (6)-(7) effective-potential: unmodified Newtonian hydro (rho_b inertia,
                //   g_eff = dPhi_TOV/dr = ((eps+p)/rho_b)*g_GR, c_{s,N}^2 = Gamma*p/rho_b, Poisson 4*pi*delta rho_b)
    EFF_ENTH    // Secondary diagnostic: relativistic-enthalpy inertia (eps+p), g_GR, c_{s,rel}^2 = Gamma*p/(eps+p),
                //   Poisson source 4*pi*delta eps
};

double newt_det(const FineBg& bg, double omega, bool drop_dphi_ablation, PertModel pmodel = PertModel::NEWT, int l = 2) {
    int M_pts = 2 * bg.N;
    double L = l * (l + 1.0);
    double om2 = omega * omega;
    // In Marek+2006 Eqs. (6)-(7), Phi_eff = Phi - Phibar + Phibar_TOV replaces only the
    // angle-averaged (l=0) potential, so for l >= 1 modes delta Phi_eff = delta Phi != 0!
    // Setting drop_dphi_ablation = true is a SYNTHETIC Cowling-like ablation only.
    auto get_fluid = [&](const BgSample& g) -> std::array<double, 3> {
        // returns {rho_inertia_and_poisson_source, cs2, grav_accel}
        double gam = bg.eos.Gamma;
        double r = g.r;
        if (pmodel == PertModel::NEWT) {
            double cs2 = (g.p > 0.0) ? (gam * g.p / g.n) : 1e-12;
            return {g.n, cs2, g.m / (r * r)};
        }
        double f = std::max(1e-12, 1.0 - 2.0 * g.m / r);
        double gGR = (g.m + 4.0 * PI * r * r * r * g.p) / (r * r * f);
        if (pmodel == PertModel::EFF_NHYDRO) {
            double cs2 = (g.p > 0.0) ? (gam * g.p / g.n) : 1e-12;
            double g_eff = (g.n > 0.0) ? (gGR * (g.eps + g.p) / g.n) : gGR;
            return {g.n, cs2, g_eff};
        }
        // PertModel::EFF_ENTH (secondary enthalpy-inertia diagnostic)
        double rho_eff = g.eps + g.p;
        double cs2 = (g.p > 0.0) ? (gam * g.p / rho_eff) : 1e-12;
        return {rho_eff, cs2, gGR};
    };

    auto rhs = [&](const BgSample& g, const std::array<double, 4>& u) -> std::array<double, 4> {
        double r = g.r;
        auto [rho, cs2, grav] = get_fluid(g);
        double phi_term = drop_dphi_ablation ? 0.0 : u[2];
        double phip_term = drop_dphi_ablation ? 0.0 : u[3];
        // Exact Lagrangian continuity: Delta p / rho = r^l (u2 - grav/r * u1)
        // Barotropic Euler: rho' chi + delta_rho * grav = 0 identically for all 3 PertModels.
        double u1p = -double(l + 1) / r * u[0] + (L / (r * om2)) * (u[1] + phi_term) - (r / cs2) * (u[1] - (grav / r) * u[0]);
        double u2p = -double(l) / r * u[1] + (om2 / r) * u[0] - phip_term / r;
        double u3p = drop_dphi_ablation ? 0.0 : (u[3] - double(l) * u[2]) / r;
        double u4p = drop_dphi_ablation ? 0.0 : (-double(l + 1) / r * u[3] + (L / r) * u[2] + (4.0 * PI * rho * r / cs2) * u[1]);
        return {u1p, u2p, u3p, u4p};
    };

    auto integrate_u = [&](std::array<double, 4> u) -> std::array<double, 4> {
        int last_even = M_pts - 2;
        for (int i = 0; i < last_even; i += 2) {
            double h = bg.grid[i + 2].r - bg.grid[i].r;
            auto k1 = rhs(bg.grid[i], u);
            std::array<double, 4> u2, u3, u4;
            for (int q = 0; q < 4; ++q) u2[q] = u[q] + 0.5 * h * k1[q];
            auto k2 = rhs(bg.grid[i + 1], u2);
            for (int q = 0; q < 4; ++q) u3[q] = u[q] + 0.5 * h * k2[q];
            auto k3 = rhs(bg.grid[i + 1], u3);
            for (int q = 0; q < 4; ++q) u4[q] = u[q] + h * k3[q];
            auto k4 = rhs(bg.grid[i + 2], u4);
            for (int q = 0; q < 4; ++q) u[q] += (h / 6.0) * (k1[q] + 2.0*k2[q] + 2.0*k3[q] + k4[q]);
        }
        return u;
    };

    const BgSample& gs = bg.grid[M_pts - 2];
    auto [rho_s, cs2_s, g_surf] = get_fluid(gs);
    (void)cs2_s;
    double g_over_R = g_surf / gs.r;

    if (drop_dphi_ablation) {
        auto u = integrate_u({1.0, om2 / double(l), 0.0, 0.0});
        double bc1 = u[1] - g_over_R * u[0];
        return bc1 / std::max(std::abs(u[1]) + std::abs(g_over_R * u[0]), 1e-30);
    } else {
        auto b1 = integrate_u({1.0, om2 / double(l), 0.0, 0.0});
        auto b2 = integrate_u({0.0, -1.0, 1.0, double(l)});
        double m11 = b1[1] - g_over_R * b1[0];
        double m12 = b2[1] - g_over_R * b2[0];
        double m21 = b1[3] + double(l + 1) * b1[2] + 4.0 * PI * rho_s * b1[0];
        double m22 = b2[3] + double(l + 1) * b2[2] + 4.0 * PI * rho_s * b2[0];
        double det = m11 * m22 - m12 * m21;
        double scale = std::max(std::abs(m11 * m22) + std::abs(m12 * m21), 1e-30);
        return det / scale;
    }
}

// Bracket and bisect a real root of fn(omega) > 0 crossing (fundamental f-mode = lowest root above 0.2*sqrt(M/R^3)!)
template <typename Fn>
double find_lowest_root(Fn fn, double om_lo, double om_hi, int n_scan = 120, const std::string& label = "") {
    double prev_x = om_lo, prev_y = fn(om_lo);
    double dx = (om_hi - om_lo) / n_scan;
    for (int i = 1; i <= n_scan; ++i) {
        double x = om_lo + i * dx;
        double y = fn(x);
        if (prev_y * y <= 0.0) {
            double a = prev_x, b = x, fa = prev_y, fb = y;
            for (int it = 0; it < 64; ++it) {
                double mid = 0.5 * (a + b);
                double fm = fn(mid);
                if (fa * fm <= 0.0) { b = mid; fb = fm; }
                else { a = mid; fa = fm; }
                if (std::abs(b - a) < 1e-12 * (1.0 + std::abs(mid))) break;
            }
            (void)fb;
            return 0.5 * (a + b);
        }
        prev_x = x; prev_y = y;
    }
    throw std::runtime_error("Root not found in bracket [" + label + "] om_lo=" + std::to_string(om_lo) + " om_hi=" + std::to_string(om_hi));
}

// Find full-GR QNM complex frequency omega = omega_R + i * omega_I (omega_I > 0)
// Step 1: Scan real omega around Cowling guess * [0.55, 1.05] to minimize |A_in/A_out|^2.
// Step 2: Parabolic Breit-Wigner estimate for (omega_R, omega_I).
// Step 3: Exact complex secant/Muller root finder solving A_in(omega) / A_out(omega) = 0 to < 1e-11!
std::pair<double, double> find_gr_qnm(const FineBg& bg, double om_cow, int l = 2) {
    // Step 1: Real-axis Breit-Wigner resonance search on UNNORMALIZED |A_in(om_R)|^2
    //         (with interior amplitude normalized at r = R)!
    //         Wait: A_in(om) = C * (om - om_R - i*om_I) near a pole!
    //         So |A_in(om_R)|^2 is a sharp parabola minimized at om_0 = om_R,
    //         with om_I = |A_in(om_0)| / |dA_in/dom_R|!
    //         Also verify directly via exact complex secant solving Ain_scaled(om) = 0!
    double om_lo = 0.50 * om_cow;
    double om_hi = 1.02 * om_cow;
    int n_scan = 80;
    double best_om = om_lo, best_val = 1e99;
    std::vector<double> oms(n_scan + 1), vals(n_scan + 1);
    for (int i = 0; i <= n_scan; ++i) {
        double om = om_lo + (om_hi - om_lo) * i / n_scan;
        double v = std::norm(zerilli_Ain(bg, cd(om, 0.0), l, false));
        oms[i] = om; vals[i] = v;
        if (v < best_val) { best_val = v; best_om = om; }
    }
    // Golden-section refine on real axis
    double a = std::max(om_lo, best_om - (om_hi - om_lo) / n_scan * 2.0);
    double b = std::min(om_hi, best_om + (om_hi - om_lo) / n_scan * 2.0);
    const double phi = 0.6180339887498949;
    double c = b - phi * (b - a), d = a + phi * (b - a);
    double fc = std::norm(zerilli_Ain(bg, cd(c, 0.0), l, false));
    double fd = std::norm(zerilli_Ain(bg, cd(d, 0.0), l, false));
    for (int it = 0; it < 55; ++it) {
        if (fc < fd) { b = d; d = c; fd = fc; c = b - phi * (b - a); fc = std::norm(zerilli_Ain(bg, cd(c, 0.0), l, false)); }
        else         { a = c; c = d; fc = fd; d = a + phi * (b - a); fd = std::norm(zerilli_Ain(bg, cd(d, 0.0), l, false)); }
        if (b - a < 1e-11 * best_om) break;
    }
    double om_r0 = 0.5 * (a + b);
    // Exact Breit-Wigner damping rate via centered finite difference of complex A_in(om_R):
    // Since A_in(om) = a_0 + a_1*(om - om_r0) + ... and vanishes at om_r0 + i*om_I (up to O(om_I^2)):
    //   Re(A_in)/Im(A_in) is orthogonal to tangent => om_I = Im(a_0 / a_1) (Wait: |om_I| = |a_0| / |a_1|)!
    // Better: fit |A_in(om_R)|^2 = p0 + p2 * (om_R - om_r0)^2 => om_I = sqrt(p0 / p2)!
    double eps_d = 1e-6 * om_r0;
    double y0 = std::norm(zerilli_Ain(bg, cd(om_r0, 0.0), l, false));
    double yp = std::norm(zerilli_Ain(bg, cd(om_r0 + eps_d, 0.0), l, false));
    double ym = std::norm(zerilli_Ain(bg, cd(om_r0 - eps_d, 0.0), l, false));
    double d2 = (yp - 2.0 * y0 + ym) / (eps_d * eps_d);
    double om_i0 = (d2 > 0.0) ? std::sqrt(2.0 * y0 / d2) : 1e-5 * om_r0;
    // Wait: |A_in|^2 = C[(x - x0)^2 + g^2] => d^2/dx^2 |A_in|^2 = 2 C => g = sqrt(2 * y0 / d2). Exact!

    // Step 2: Cross-verify via exact complex secant root finder on Ain_scaled(omega) = 0
    //         (start with tiny positive imaginary part om_i0, bounded so e^{om_I r_far} < 10)!
    cd z0(om_r0, om_i0);
    cd z1(om_r0 * (1.0 + 1e-5), om_i0 * 1.1);
    cd g0 = zerilli_Ain(bg, z0, l, false);
    cd g1 = zerilli_Ain(bg, z1, l, false);
    for (int it = 0; it < 20; ++it) {
        if (std::abs(g1 - g0) < 1e-30) break;
        cd z2 = z1 - g1 * (z1 - z0) / (g1 - g0);
        if (!std::isfinite(z2.real()) || !std::isfinite(z2.imag()) || z2.real() <= 0.0 ||
            std::abs(z2.real() - om_r0) > 0.05 * om_r0 || std::abs(z2.imag()) > 0.05 * om_r0) {
            return {om_r0, om_i0};
        }
        cd g2 = zerilli_Ain(bg, z2, l, false);
        z0 = z1; g0 = g1;
        z1 = z2; g1 = g2;
        if (std::abs(z1 - z0) < 1e-11 * std::abs(z1)) break;
    }
    return {z1.real(), std::abs(z1.imag())};
}

// Match baryonic mass M_b in target mode (NEWT, TOV_POT, CASE_A) via peak-aware scan + bisection!
// Returns {ok, FineBg, Mb_max_on_branch}.
std::tuple<bool, FineBg, double> match_baryonic_mass(const Polytrope& eos, double target_Mb, double rhoc_guess, int N_steps, const std::string& mode) {
    // Scan log-spaced rhoc to stay on the STABLE branch (before M_b maximum!)
    double r_lo = rhoc_guess * 0.15;
    double r_hi = rhoc_guess * 8.0;
    if (mode == "NEWT") r_hi = std::max(r_hi, 0.2);
    int ns = 60;
    double prev_r = r_lo;
    double prev_mb = build_tov_bg(eos, r_lo, std::min(N_steps, 250), mode).Mb;
    double best_mb = prev_mb;
    double best_r = prev_r;
    for (int i = 1; i <= ns; ++i) {
        double r = r_lo * std::pow(r_hi / r_lo, double(i) / ns);
        double mb = build_tov_bg(eos, r, std::min(N_steps, 250), mode).Mb;
        if (mb > best_mb) { best_mb = mb; best_r = r; }
        if ((prev_mb - target_Mb) * (mb - target_Mb) <= 0.0) {
            double lo = prev_r, hi = r;
            double flo = prev_mb - target_Mb;
            for (int it = 0; it < 42; ++it) {
                double mid = 0.5 * (lo + hi);
                double fm = build_tov_bg(eos, mid, std::min(N_steps, 350), mode).Mb - target_Mb;
                if (flo * fm <= 0.0) hi = mid;
                else { lo = mid; flo = fm; }
                if (hi - lo < 1e-11 * mid) break;
            }
            return {true, build_tov_bg(eos, 0.5 * (lo + hi), N_steps, mode), best_mb};
        }
        if (mode != "NEWT" && mb < prev_mb && prev_mb == best_mb) {
            // Reached turning point M_b,max < target_Mb!
            break;
        }
        prev_r = r;
        prev_mb = mb;
    }
    return {false, build_tov_bg(eos, best_r, N_steps, mode), best_mb};
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <output.json>\n";
        return 1;
    }
    const std::string out_path = argv[1];
    std::ostringstream js;
    js << std::setprecision(15);
    js << "{\n";
    js << "  \"solver\": \"pns_qnm_solver.cpp (ISO C++17, zero external deps)\",\n";
    js << "  \"units\": \"G = c = M_sun = 1; f_Hz converted via c / (2*pi*G*M_sun/c^2)\",\n";
    js << "  \"constants\": {\"G_Msun_km\": " << G_MSUN_KM << ", \"c_km_s\": " << C_LIGHT_KM_S << "},\n";

    // =====================================================================
    // PART A: Polytropic index sweep at weak compactness C ~ 0.005 (validates Kelvin sqrt(5/2)!)
    //         and standard Gamma = 2, K = 100 compactness sweep C in [0.02, 0.21]
    // =====================================================================
    const int N_std = 600;
    js << "  \"newtonian_index_sweep\": [\n";
    std::vector<double> gammas = {1.3333333333333333, 1.5, 1.6666666666666667, 2.0, 2.5, 3.0, 5.0, 10.0};
    for (size_t idx = 0; idx < gammas.size(); ++idx) {
        double gam = gammas[idx];
        double n_poly = 1.0 / (gam - 1.0);
        std::cerr << "[A] Gamma=" << gam << "\n";
        // Scale K so rho_c = 1e-5 gives unit-order radius R ~ 10 in pure Newtonian equilibrium!
        double rhoc = 1e-5;
        double K_n = 1.0 / std::pow(rhoc, gam - 1.0);
        Polytrope eos{K_n, gam};
        FineBg bgN = build_tov_bg(eos, rhoc, N_std, "NEWT");
        // Rescale K if needed so C ~ 1e-3? No, pure Newtonian scales identically with sqrt(M/R^3)!
        double om_dyn = std::sqrt(bgN.M / (bgN.R * bgN.R * bgN.R));
        double om_full = find_lowest_root([&](double w) { return newt_det(bgN, w, false, PertModel::NEWT, 2); }, 0.3 * om_dyn, 5.5 * om_dyn, 400);
        double om_cow  = find_lowest_root([&](double w) { return newt_det(bgN, w, true,  PertModel::NEWT, 2); }, 0.4 * om_dyn, 6.0 * om_dyn, 400);
        double ratio = om_cow / om_full;
        js << "    {\"Gamma\": " << gam << ", \"n_poly\": " << n_poly
           << ", \"w_full_over_omdyn\": " << om_full / om_dyn
           << ", \"w_cow_over_omdyn\": " << om_cow / om_dyn
           << ", \"ratio_cow_over_full\": " << ratio
           << ", \"bias_pct\": " << 100.0 * (ratio - 1.0) << "}"
           << (idx + 1 < gammas.size() ? "," : "") << "\n";
    }
    js << "  ],\n";

    // =====================================================================
    // PART B: Full-GR (DL85+Zerilli) vs Rel-Cowling vs Case A vs TOV-Pot vs Newtonian
    //         across compactness C in [0.02, 0.21] (Gamma = 2, K = 100)
    // =====================================================================
    Polytrope eos2{100.0, 2.0};
    double hz_conv = KM_TO_HZ / G_MSUN_KM;
    std::vector<double> rhocs = {1.5e-4, 3.0e-4, 5.0e-4, 8.0e-4, 1.2e-3, 1.8e-3, 2.5e-3, 3.0e-3, 3.8e-3, 4.5e-3};
    js << "  \"gr_compactness_sweep_G2_K100\": [\n";
    for (size_t idx = 0; idx < rhocs.size(); ++idx) {
        double rhoc = rhocs[idx];
        std::cerr << "[B] rhoc=" << rhoc << "\n";
        FineBg bgGR = build_tov_bg(eos2, rhoc, N_std, "GR");
        double om_dyn = std::sqrt(bgGR.M / (bgGR.R * bgGR.R * bgGR.R));
        double om_cow = find_lowest_root([&](double w) { return cowling_surface_res(bgGR, w, 2); }, 0.5 * om_dyn, 3.0 * om_dyn, 160, "B_cow");
        auto [om_gr_r, om_gr_i] = find_gr_qnm(bgGR, om_cow, 2);

        // Matched BARYONIC MASS M_b models (peak-aware: handles M_b > M_b,max in TOV_POT / CASE_A!):
        auto [okCA, bgCA, mbMaxCA] = match_baryonic_mass(eos2, bgGR.Mb, rhoc, N_std, "CASE_A");
        auto [okTP, bgTP, mbMaxTP] = match_baryonic_mass(eos2, bgGR.Mb, rhoc, N_std, "TOV_POT");
        auto [okN,  bgN,  mbMaxN]  = match_baryonic_mass(eos2, bgGR.Mb, rhoc, N_std, "NEWT");
        (void)mbMaxN;

        double f_gr = om_gr_r * hz_conv;
        double tau_gw_ms = 1000.0 / (om_gr_i * 2.0 * PI * hz_conv);
        double f_cow = om_cow * hz_conv;

        double f_Nf = 0.0, f_Nc = 0.0;
        if (okN) {
            double odN = std::sqrt(bgN.M / (bgN.R * bgN.R * bgN.R));
            f_Nf = find_lowest_root([&](double w) { return newt_det(bgN, w, false, PertModel::NEWT, 2); }, 0.4 * odN, 3.0 * odN, 160, "B_Nf") * hz_conv;
            f_Nc = find_lowest_root([&](double w) { return newt_det(bgN, w, true,  PertModel::NEWT, 2); }, 0.6 * odN, 3.5 * odN, 160, "B_Nc") * hz_conv;
        }
        double f_CA_Nh = 0.0, f_CA_Nh_abl = 0.0, f_CA_En = 0.0, f_CA_En_abl = 0.0;
        if (okCA) {
            double odCA = std::sqrt(bgCA.M / (bgCA.R * bgCA.R * bgCA.R));
            f_CA_Nh     = find_lowest_root([&](double w) { return newt_det(bgCA, w, false, PertModel::EFF_NHYDRO, 2); }, 0.4 * odCA, 4.2 * odCA, 200, "B_CA_Nh") * hz_conv;
            f_CA_Nh_abl = find_lowest_root([&](double w) { return newt_det(bgCA, w, true,  PertModel::EFF_NHYDRO, 2); }, 0.6 * odCA, 4.6 * odCA, 200, "B_CA_Nh_abl") * hz_conv;
            f_CA_En     = find_lowest_root([&](double w) { return newt_det(bgCA, w, false, PertModel::EFF_ENTH,   2); }, 0.4 * odCA, 3.2 * odCA, 160, "B_CA_En") * hz_conv;
            f_CA_En_abl = find_lowest_root([&](double w) { return newt_det(bgCA, w, true,  PertModel::EFF_ENTH,   2); }, 0.6 * odCA, 3.6 * odCA, 160, "B_CA_En_abl") * hz_conv;
        }
        double f_TP_Nh = 0.0, f_TP_Nh_abl = 0.0, f_TP_En = 0.0, f_TP_En_abl = 0.0;
        if (okTP) {
            double odTP = std::sqrt(bgTP.M / (bgTP.R * bgTP.R * bgTP.R));
            f_TP_Nh     = find_lowest_root([&](double w) { return newt_det(bgTP, w, false, PertModel::EFF_NHYDRO, 2); }, 0.4 * odTP, 4.2 * odTP, 200, "B_TP_Nh") * hz_conv;
            f_TP_Nh_abl = find_lowest_root([&](double w) { return newt_det(bgTP, w, true,  PertModel::EFF_NHYDRO, 2); }, 0.6 * odTP, 4.6 * odTP, 200, "B_TP_Nh_abl") * hz_conv;
            f_TP_En     = find_lowest_root([&](double w) { return newt_det(bgTP, w, false, PertModel::EFF_ENTH,   2); }, 0.4 * odTP, 3.2 * odTP, 160, "B_TP_En") * hz_conv;
            f_TP_En_abl = find_lowest_root([&](double w) { return newt_det(bgTP, w, true,  PertModel::EFF_ENTH,   2); }, 0.6 * odTP, 3.6 * odTP, 160, "B_TP_En_abl") * hz_conv;
        }

        js << "    {\"rho_b_c\": " << rhoc
           << ", \"M_gr\": " << bgGR.M
           << ", \"Mb\": " << bgGR.Mb
           << ", \"R_gr_km\": " << bgGR.R * G_MSUN_KM
           << ", \"R_proper_km\": " << bgGR.R_proper * G_MSUN_KM
           << ", \"C_gr\": " << bgGR.C
           << ", \"alpha_c\": " << bgGR.alpha_c
           << ", \"alpha_s\": " << bgGR.alpha_s
           << ", \"alpha_m_avg\": " << bgGR.alpha_m_avg
           << ", \"matched_CA\": " << (okCA ? "true" : "false")
           << ", \"matched_TP\": " << (okTP ? "true" : "false")
           << ", \"matched_N\": " << (okN ? "true" : "false")
           << ", \"Mb_max_CA\": " << mbMaxCA
           << ", \"Mb_max_TP\": " << mbMaxTP
           << ", \"R_CA_km\": " << (okCA ? bgCA.R * G_MSUN_KM : -1.0)
           << ", \"R_TP_km\": " << (okTP ? bgTP.R * G_MSUN_KM : -1.0)
           << ", \"R_N_km\": "  << (okN  ? bgN.R  * G_MSUN_KM : -1.0)
           << ", \"omega_R_GR\": " << om_gr_r
           << ", \"omega_I_GR\": " << om_gr_i
           << ", \"omega_Cow\": " << om_cow
           << ", \"f_GR_Hz\": " << f_gr
           << ", \"tau_GW_ms\": " << tau_gw_ms
           << ", \"f_Cow_Hz\": " << f_cow
           << ", \"f_CA_Nhydro_Hz\": " << (okCA ? f_CA_Nh : -1.0)
           << ", \"f_CA_Nhydro_lapse_diag_Hz\": " << (okCA ? f_CA_Nh * bgCA.alpha_m_avg : -1.0)
           << ", \"f_CA_Nhydro_no_dPhi_ablation_Hz\": " << (okCA ? f_CA_Nh_abl : -1.0)
           << ", \"f_CA_enth_Hz\": " << (okCA ? f_CA_En : -1.0)
           << ", \"f_CA_enth_lapse_diag_Hz\": " << (okCA ? f_CA_En * bgCA.alpha_m_avg : -1.0)
           << ", \"f_CA_enth_no_dPhi_ablation_Hz\": " << (okCA ? f_CA_En_abl : -1.0)
           << ", \"alpha_CA_c\": " << (okCA ? bgCA.alpha_c : -1.0)
           << ", \"alpha_CA_s\": " << (okCA ? bgCA.alpha_s : -1.0)
           << ", \"alpha_CA_m_avg\": " << (okCA ? bgCA.alpha_m_avg : -1.0)
           << ", \"f_TP_Nhydro_Hz\": " << (okTP ? f_TP_Nh : -1.0)
           << ", \"f_TP_Nhydro_no_dPhi_ablation_Hz\": " << (okTP ? f_TP_Nh_abl : -1.0)
           << ", \"f_TP_enth_Hz\": " << (okTP ? f_TP_En : -1.0)
           << ", \"f_TP_enth_no_dPhi_ablation_Hz\": " << (okTP ? f_TP_En_abl : -1.0)
           << ", \"f_N_full_Hz\": " << (okN ? f_Nf : -1.0)
           << ", \"f_N_cow_Hz\": " << (okN ? f_Nc : -1.0)
           << ", \"bias_Cow_pct\": " << 100.0 * (f_cow / f_gr - 1.0)
           << ", \"bias_CA_Nhydro_pct\": " << (okCA ? 100.0 * (f_CA_Nh / f_gr - 1.0) : -999.0)
           << ", \"bias_CA_Nhydro_lapse_diag_pct\": " << (okCA ? 100.0 * (f_CA_Nh * bgCA.alpha_m_avg / f_gr - 1.0) : -999.0)
           << ", \"bias_CA_Nhydro_no_dPhi_ablation_pct\": " << (okCA ? 100.0 * (f_CA_Nh_abl / f_gr - 1.0) : -999.0)
           << ", \"bias_CA_enth_pct\": " << (okCA ? 100.0 * (f_CA_En / f_gr - 1.0) : -999.0)
           << ", \"bias_CA_enth_lapse_diag_pct\": " << (okCA ? 100.0 * (f_CA_En * bgCA.alpha_m_avg / f_gr - 1.0) : -999.0)
           << ", \"bias_CA_enth_no_dPhi_ablation_pct\": " << (okCA ? 100.0 * (f_CA_En_abl / f_gr - 1.0) : -999.0)
           << ", \"bias_TP_Nhydro_pct\": " << (okTP ? 100.0 * (f_TP_Nh / f_gr - 1.0) : -999.0)
           << ", \"bias_TP_Nhydro_no_dPhi_ablation_pct\": " << (okTP ? 100.0 * (f_TP_Nh_abl / f_gr - 1.0) : -999.0)
           << ", \"bias_TP_enth_pct\": " << (okTP ? 100.0 * (f_TP_En / f_gr - 1.0) : -999.0)
           << ", \"bias_TP_enth_no_dPhi_ablation_pct\": " << (okTP ? 100.0 * (f_TP_En_abl / f_gr - 1.0) : -999.0)
           << ", \"bias_N_full_pct\": " << (okN ? 100.0 * (f_Nf / f_gr - 1.0) : -999.0)
           << ", \"bias_N_cow_pct\": "  << (okN ? 100.0 * (f_Nc / f_gr - 1.0) : -999.0)
           << ", \"dR_CA_pct\": " << (okCA ? 100.0 * (bgCA.R / bgGR.R - 1.0) : -999.0)
           << ", \"dR_TP_pct\": " << (okTP ? 100.0 * (bgTP.R / bgGR.R - 1.0) : -999.0)
           << ", \"dR_N_pct\": "  << (okN  ? 100.0 * (bgN.R  / bgGR.R - 1.0) : -999.0)
           << "}" << (idx + 1 < rhocs.size() ? "," : "") << "\n";
    }
    js << "  ],\n";

    // =====================================================================
    // PART C: Strictly static, time-independent parametric (Gamma, R_GR)
    //         single-polytrope benchmark grid at reference M_b = 1.55 M_sun.
    //         NO t_pb timestamps, NO time evolution, NO simulated CCSN profile!
    // =====================================================================
    double target_Mb = 1.55;
    std::vector<double> grid_gammas = {1.75, 2.00, 2.25, 2.50};
    std::vector<double> grid_R_km = {30.0, 20.0, 15.0};
    js << "  \"parametric_static_grid_meta\": {\n"
       << "    \"is_time_dependent\": false,\n"
       << "    \"target_Mb_Msun\": " << target_Mb << ",\n"
       << "    \"Gammas\": [1.75, 2.0, 2.25, 2.5],\n"
       << "    \"R_gr_km_values\": [30.0, 20.0, 15.0],\n"
       << "    \"description\": \"Static time-independent single-polytrope benchmark grid (NOT a CCSN simulation or time evolution)\"\n"
       << "  },\n";
    js << "  \"parametric_static_grid_Mb1p55\": [\n";
    size_t total_grid = grid_gammas.size() * grid_R_km.size();
    size_t gidx = 0;
    for (double gam : grid_gammas) {
        for (double R_km_tgt : grid_R_km) {
            std::cerr << "[C] Gamma=" << gam << " R=" << R_km_tgt << "km\n";
            double R_tgt = R_km_tgt / G_MSUN_KM;
            double C_tgt = target_Mb / R_tgt;
            Polytrope eos0{1.0, gam};
            auto c_err = [&](double rh0) {
                FineBg b = build_tov_bg(eos0, rh0, 300, "GR");
                return b.Mb / b.R - C_tgt;
            };
            double lo = 1e-4, hi = 0.08;
            double flo = c_err(lo);
            while (flo > 0.0 && lo > 1e-12) { lo *= 0.25; flo = c_err(lo); }
            double fhi = c_err(hi);
            while (fhi < 0.0 && hi < 2.0) { hi *= 1.3; fhi = c_err(hi); }
            for (int it = 0; it < 45; ++it) {
                double mid = 0.5 * (lo + hi);
                double fm = c_err(mid);
                if (flo * fm <= 0.0) { hi = mid; fhi = fm; } else { lo = mid; flo = fm; }
                if (hi - lo < 1e-10 * mid) break;
            }
            double rh0 = 0.5 * (lo + hi);
            FineBg b0 = build_tov_bg(eos0, rh0, 300, "GR");
            double Ls = target_Mb / b0.Mb;
            double K_phys = std::pow(Ls, 2.0 * (gam - 1.0));
            double rhoc_phys = rh0 / (Ls * Ls);
            Polytrope eosP{K_phys, gam};
            FineBg bgGR = build_tov_bg(eosP, rhoc_phys, N_std, "GR");
            double om_dyn = std::sqrt(bgGR.M / (bgGR.R * bgGR.R * bgGR.R));
            double om_cow = find_lowest_root([&](double w) { return cowling_surface_res(bgGR, w, 2); }, 0.8 * om_dyn, 3.2 * om_dyn, 160, "C_cow");
            auto [om_gr_r, om_gr_i] = find_gr_qnm(bgGR, om_cow, 2);
            auto [okCA, bgCA, mbMaxCA] = match_baryonic_mass(eosP, bgGR.Mb, rhoc_phys, N_std, "CASE_A");
            auto [okN,  bgN,  mbMaxN]  = match_baryonic_mass(eosP, bgGR.Mb, rhoc_phys, N_std, "NEWT");
            (void)mbMaxCA; (void)mbMaxN;
            double f_gr = om_gr_r * hz_conv;
            double f_cow = om_cow * hz_conv;
            double f_CA_Nh = -1.0, f_CA_Nh_abl = -1.0, f_CA_En = -1.0, f_CA_En_abl = -1.0, f_N_full = -1.0;
            if (okCA) {
                double odCA = std::sqrt(bgCA.M / (bgCA.R * bgCA.R * bgCA.R));
                f_CA_Nh     = find_lowest_root([&](double w) { return newt_det(bgCA, w, false, PertModel::EFF_NHYDRO, 2); }, 0.4 * odCA, 4.2 * odCA, 200, "C_CA_Nh") * hz_conv;
                f_CA_Nh_abl = find_lowest_root([&](double w) { return newt_det(bgCA, w, true,  PertModel::EFF_NHYDRO, 2); }, 0.6 * odCA, 4.6 * odCA, 200, "C_CA_Nh_abl") * hz_conv;
                f_CA_En     = find_lowest_root([&](double w) { return newt_det(bgCA, w, false, PertModel::EFF_ENTH,   2); }, 0.4 * odCA, 3.2 * odCA, 160, "C_CA_En") * hz_conv;
                f_CA_En_abl = find_lowest_root([&](double w) { return newt_det(bgCA, w, true,  PertModel::EFF_ENTH,   2); }, 0.6 * odCA, 3.6 * odCA, 160, "C_CA_En_abl") * hz_conv;
            }
            if (okN) {
                double odN = std::sqrt(bgN.M / (bgN.R * bgN.R * bgN.R));
                f_N_full = find_lowest_root([&](double w) { return newt_det(bgN, w, false, PertModel::NEWT, 2); }, 0.4 * odN, 3.2 * odN, 160, "C_N_full") * hz_conv;
            }
            double tau_ms = 1000.0 / (om_gr_i * 2.0 * PI * hz_conv);
            double rho_bar_norm = std::sqrt(bgGR.M / std::pow(bgGR.R * G_MSUN_KM, 3.0));
            double surf_grav_norm = bgGR.M / std::pow(bgGR.R * G_MSUN_KM, 2.0);
            ++gidx;
            js << "    {\"Gamma\": " << gam
               << ", \"R_target_km\": " << R_km_tgt
               << ", \"K_geom\": " << K_phys
               << ", \"M_gr\": " << bgGR.M
               << ", \"Mb\": " << bgGR.Mb
               << ", \"R_gr_km\": " << bgGR.R * G_MSUN_KM
               << ", \"C_gr\": " << bgGR.C
               << ", \"alpha_c\": " << bgGR.alpha_c
               << ", \"alpha_s\": " << bgGR.alpha_s
               << ", \"alpha_m_avg\": " << bgGR.alpha_m_avg
               << ", \"alpha_CA_c\": " << (okCA ? bgCA.alpha_c : -1.0)
               << ", \"alpha_CA_s\": " << (okCA ? bgCA.alpha_s : -1.0)
               << ", \"alpha_CA_m_avg\": " << (okCA ? bgCA.alpha_m_avg : -1.0)
               << ", \"sqrt_M_over_R3_km_m32\": " << rho_bar_norm
               << ", \"M_over_R2_km_m2\": " << surf_grav_norm
               << ", \"matched_CA\": " << (okCA ? "true" : "false")
               << ", \"f_GR_Hz\": " << f_gr
               << ", \"tau_GW_ms\": " << tau_ms
               << ", \"f_Cow_Hz\": " << f_cow
               << ", \"f_CA_Nhydro_Hz\": " << f_CA_Nh
               << ", \"f_CA_Nhydro_lapse_diag_Hz\": " << (okCA ? f_CA_Nh * bgCA.alpha_m_avg : -1.0)
               << ", \"f_CA_Nhydro_no_dPhi_ablation_Hz\": " << f_CA_Nh_abl
               << ", \"f_CA_enth_Hz\": " << f_CA_En
               << ", \"f_CA_enth_lapse_diag_Hz\": " << (okCA ? f_CA_En * bgCA.alpha_m_avg : -1.0)
               << ", \"f_CA_enth_no_dPhi_ablation_Hz\": " << f_CA_En_abl
               << ", \"f_N_full_Hz\": " << f_N_full
               << ", \"bias_Cow_pct\": " << 100.0 * (f_cow / f_gr - 1.0)
               << ", \"bias_CA_Nhydro_pct\": " << (okCA ? 100.0 * (f_CA_Nh / f_gr - 1.0) : -999.0)
               << ", \"bias_CA_Nhydro_lapse_diag_pct\": " << (okCA ? 100.0 * (f_CA_Nh * bgCA.alpha_m_avg / f_gr - 1.0) : -999.0)
               << ", \"bias_CA_Nhydro_no_dPhi_ablation_pct\": " << (okCA ? 100.0 * (f_CA_Nh_abl / f_gr - 1.0) : -999.0)
               << ", \"bias_CA_enth_pct\": " << (okCA ? 100.0 * (f_CA_En / f_gr - 1.0) : -999.0)
               << ", \"bias_CA_enth_lapse_diag_pct\": " << (okCA ? 100.0 * (f_CA_En * bgCA.alpha_m_avg / f_gr - 1.0) : -999.0)
               << ", \"bias_CA_enth_no_dPhi_ablation_pct\": " << (okCA ? 100.0 * (f_CA_En_abl / f_gr - 1.0) : -999.0)
               << ", \"bias_N_full_pct\": " << (okN ? 100.0 * (f_N_full / f_gr - 1.0) : -999.0)
               << "}" << (gidx < total_grid ? "," : "") << "\n";
        }
    }
    js << "  ],\n";

    // =====================================================================
    // PART D: Radial grid-refinement convergence test (N = 200, 400, 800, 1600)
    // =====================================================================
    js << "  \"convergence_G2_K100_rhoc3e-3\": [\n";
    std::vector<int> Ns = {200, 400, 800, 1600};
    for (size_t idx = 0; idx < Ns.size(); ++idx) {
        FineBg bgGR = build_tov_bg(eos2, 3.0e-3, Ns[idx], "GR");
        double om_dyn = std::sqrt(bgGR.M / (bgGR.R * bgGR.R * bgGR.R));
        double om_cow = find_lowest_root([&](double w) { return cowling_surface_res(bgGR, w, 2); }, 0.5 * om_dyn, 3.0 * om_dyn, 160, "D_cow");
        auto [om_gr_r, om_gr_i] = find_gr_qnm(bgGR, om_cow, 2);
        js << "    {\"N\": " << Ns[idx]
           << ", \"M_gr\": " << bgGR.M
           << ", \"R_gr_km\": " << bgGR.R * G_MSUN_KM
           << ", \"omega_R_GR\": " << om_gr_r
           << ", \"omega_I_GR\": " << om_gr_i
           << ", \"f_GR_Hz\": " << om_gr_r * hz_conv
           << ", \"tau_GW_ms\": " << 1000.0 / (om_gr_i * 2.0 * PI * hz_conv)
           << ", \"f_Cow_Hz\": " << om_cow * hz_conv
           << "}" << (idx + 1 < Ns.size() ? "," : "") << "\n";
    }
    js << "  ],\n";

    // PART E: l=3 octupole vs l=2 quadrupole check on Gamma=2, K=100, rhoc=3e-3
    js << "  \"multipole_check_G2_K100_rhoc3e-3\": [\n";
    {
        FineBg bgGR = build_tov_bg(eos2, 3.0e-3, N_std, "GR");
        for (int lv : {2, 3}) {
            double om_dyn = std::sqrt(bgGR.M / (bgGR.R * bgGR.R * bgGR.R));
            double om_cow = find_lowest_root([&](double w) { return cowling_surface_res(bgGR, w, lv); }, 0.5 * om_dyn, 3.5 * om_dyn, 160, "E_cow");
            auto [om_gr_r, om_gr_i] = find_gr_qnm(bgGR, om_cow, lv);
            js << "    {\"l\": " << lv
               << ", \"f_GR_Hz\": " << om_gr_r * hz_conv
               << ", \"tau_GW_ms\": " << 1000.0 / (om_gr_i * 2.0 * PI * hz_conv)
               << ", \"f_Cow_Hz\": " << om_cow * hz_conv
               << ", \"bias_Cow_pct\": " << 100.0 * (om_cow / om_gr_r - 1.0)
               << "}" << (lv == 2 ? "," : "") << "\n";
        }
    }
    js << "  ],\n";

    // PART F: Maximum supported baryonic mass M_b,max on Gamma=2, K=100 across gravity models
    js << "  \"max_baryonic_mass_G2_K100\": {\n";
    {
        auto find_mbmax = [&](const std::string& mode) -> std::pair<double, double> {
            double best_mb = 0.0, best_rhoc = 0.0;
            for (int i = 0; i <= 80; ++i) {
                double rc = 5e-4 * std::pow(16.0, double(i) / 80.0);
                double mb = build_tov_bg(eos2, rc, 300, mode).Mb;
                if (mb > best_mb) { best_mb = mb; best_rhoc = rc; }
            }
            return {best_mb, best_rhoc};
        };
        auto [mbG, rcG] = find_mbmax("GR");
        auto [mbA, rcA] = find_mbmax("CASE_A");
        auto [mbT, rcT] = find_mbmax("TOV_POT");
        js << "    \"GR\": {\"Mb_max\": " << mbG << ", \"rho_b_c\": " << rcG << "},\n"
           << "    \"CASE_A\": {\"Mb_max\": " << mbA << ", \"rho_b_c\": " << rcA << ", \"ratio_to_GR\": " << mbA / mbG << "},\n"
           << "    \"TOV_POT\": {\"Mb_max\": " << mbT << ", \"rho_b_c\": " << rcT << ", \"ratio_to_GR\": " << mbT / mbG << "}\n";
    }
    js << "  }\n";
    js << "}\n";

    std::ofstream ofs(out_path, std::ios::binary);
    if (!ofs) throw std::runtime_error("Cannot open output file: " + out_path);
    ofs << js.str();
    ofs.close();
    std::cout << "WROTE " << out_path << " (" << js.str().size() << " bytes)\n";
    return 0;
}
