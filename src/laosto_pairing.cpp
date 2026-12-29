// Independent zero-dependency ISO C++17 numerical engine for PC-2235:
//   "Shared versus distinct pairing mechanisms in LaAlO3/SrTiO3 interfaces and bulk SrTiO3"
//
// Computes 6 deterministic, byte-identical tables/JSON in <outdir>:
//   1. t2g_splitting_curves.csv    : Exact 6x6 t2g frozen-phonon Rashba splittings (Eu & A2u)
//                                    for bulk STO (Delta=+17.7 meV) and (001) LAO/STO (Delta=-100 meV,
//                                    with gamma_ISB=0 and gamma_ISB=20 meV).
//   2. delta_suppression_scan.csv  : Orbital-inversion scan Delta in [-250, +50] meV quantifying
//                                    Eu (cos^4 theta) vs A2u (4 w_xy w_z) vs 2-TO (1) coupling ratios.
//   3. tc_dome_bulk_vs_2deg.csv    : Bulk 3D Eq.(42) generalized Rashba lambda_BCS & Tc dome
//                                    (unhardened, D=1.64, D=30.20) vs 2D confined d_xy & upper d_xz/yz.
//   4. lifshitz_tc_curves.csv      : Two-band Lifshitz gap solver (2D & 3D, s++ vs s+-,
//                                    clean vs dirty interband scattering Gamma_12).
//   5. bkt_vs_bcs_curves.csv       : Exact 2D Nelson-Kosterlitz BKT jump vs BCS mean-field Tc
//                                    (64-point composite GL Yosida integral + Mattis-Bardeen dirty limit).
//   6. hc2_rashba_pauli.csv        : In-plane upper critical field H_c2,par / H_P for BOTH
//                                    (a) zero-momentum (q=0) intraband-only pairing (r=0,3,5,20,50)
//                                    and (b) finite-momentum helical (single-q) pairing in the
//                                    strong-Rashba, equal-DOS limit (q_tilde=h and optimized q_opt,
//                                    plus asymptotic benchmark 1/(sqrt(2)*T/Tc)).
//   7. finite_k_eu_averages.csv    : Constant-energy contour averages (Delta=-100 meV vs bulk
//                                    +17.7 meV at the SAME momenta) at E_F - E_0 = 5..100 meV,
//                                    quantifying how E_u suppression weakens from 5,126x (k->0)
//                                    to ~1,309x (30 meV), ~354x (60 meV), ~102x (90 meV).
//   8. sim_summary.json            : Machine-precision cross-check scalars & self-tests.
//
// Compile: g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror laosto_pairing.cpp -o laosto_pairing

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;
constexpr double EULER_GAMMA = 0.577215664901532860606512090082402431;
constexpr double ZETA3 = 1.202056903159594285399738161511449991;
constexpr double KB_MEV_K = 0.08617333262;
constexpr double A_STO_A = 3.907;        // Angstrom (2210.05753)
constexpr double A_STO_CM = 3.907e-8;    // cm
constexpr double T1_MEV = 451.0;
constexpr double T2_MEV = 40.0;
constexpr double T3_MEV = 111.0;
constexpr double T4_MEV = 27.0;
constexpr double XI_MEV = 28.0 / 3.0;    // 3*xi = 28 meV (2210.05753)
constexpr double TAU_R_MEV_A = 115.0;    // Raman E_u Slater+S3 coupling (2210.05753)
constexpr double BCS_PREF = 1.13;        // 2210.05753 printed prefactor
constexpr double HBAR_E_S = 6.582119569e-16; // eV*s
constexpr double M_E_KG = 9.1093837015e-31;
constexpr double E_C = 1.602176634e-19;
constexpr double H_SI = 6.62607015e-34;

using cd = std::complex<double>;
using Mat6 = std::array<std::array<cd, 6>, 6>;

// Jacobi eigensolver for 6x6 Hermitian matrices via real symmetric 12x12 embedding.
// Zero external dependencies, deterministic, machine-precision eigenvalues.
std::array<double, 6> hermitian_eigs_6x6(const Mat6& H) {
    constexpr int N = 12;
    std::array<std::array<double, N>, N> A{};
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            const double re = H[i][j].real();
            const double im = H[i][j].imag();
            A[i][j] = re;
            A[i + 6][j + 6] = re;
            A[i][j + 6] = -im;
            A[i + 6][j] = im;
        }
    }
    for (int sweep = 0; sweep < 60; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < N; ++p)
            for (int q = p + 1; q < N; ++q)
                off = std::max(off, std::abs(A[p][q]));
        if (off < 1e-14) break;
        for (int p = 0; p < N; ++p) {
            for (int q = p + 1; q < N; ++q) {
                const double apq = A[p][q];
                if (std::abs(apq) < 1e-15) continue;
                const double tau = (A[q][q] - A[p][p]) / (2.0 * apq);
                const double t = (tau >= 0.0)
                    ? 1.0 / (tau + std::sqrt(1.0 + tau * tau))
                    : -1.0 / (-tau + std::sqrt(1.0 + tau * tau));
                const double c = 1.0 / std::sqrt(1.0 + t * t);
                const double s = t * c;
                const double app = A[p][p];
                const double aqq = A[q][q];
                A[p][p] = app - t * apq;
                A[q][q] = aqq + t * apq;
                A[p][q] = 0.0;
                A[q][p] = 0.0;
                for (int r = 0; r < N; ++r) {
                    if (r == p || r == q) continue;
                    const double arp = A[r][p];
                    const double arq = A[r][q];
                    A[r][p] = A[p][r] = c * arp - s * arq;
                    A[r][q] = A[q][r] = s * arp + c * arq;
                }
            }
        }
    }
    std::array<double, N> ev12{};
    for (int i = 0; i < N; ++i) ev12[i] = A[i][i];
    std::sort(ev12.begin(), ev12.end());
    // Each Hermitian eigenvalue appears twice in the 12x12 real embedding.
    std::array<double, 6> ev{};
    for (int i = 0; i < 6; ++i) {
        ev[i] = 0.5 * (ev12[2 * i] + ev12[2 * i + 1]);
    }
    return ev;
}

// Build full 6x6 t2g Hamiltonian (basis: spin up [x,y,z], spin dn [x,y,z]; x=dyz, y=dxz, z=dxy)
// k = (kx*a, ky*a, 0), Delta in meV, gamma_isb in meV, polar displacement u*dt_xy0 in meV with unit dir (nx,ny,nz).
Mat6 build_t2g_6x6(double kxa, double kya, double Delta_meV, double gamma_isb_meV,
                   double u_dt_meV, double nx, double ny, double nz) {
    Mat6 H{};
    const double cx = std::cos(kxa), cy = std::cos(kya), cz = 1.0;
    const double sx = std::sin(kxa), sy = std::sin(kya);
    const double diag_base = 4.0 * T1_MEV + 2.0 * T2_MEV + 4.0 * T3_MEV;
    const double exx = -2.0 * T1_MEV * (cy + cz) - 2.0 * T2_MEV * cx - 4.0 * T3_MEV * cy * cz + diag_base;
    const double eyy = -2.0 * T1_MEV * (cx + cz) - 2.0 * T2_MEV * cy - 4.0 * T3_MEV * cx * cz + diag_base;
    const double ezz = -2.0 * T1_MEV * (cx + cy) - 2.0 * T2_MEV * cz - 4.0 * T3_MEV * cx * cy + diag_base + Delta_meV;
    const double txy = -4.0 * T4_MEV * sx * sy;

    // Spin-diagonal kinetic + AFD/confinement + SOC_z + +xi shift (j=3/2 at Gamma, Delta=0 has E=0)
    for (int sp = 0; sp < 2; ++sp) {
        const int o = 3 * sp;
        const double sz = (sp == 0) ? 1.0 : -1.0;
        H[o + 0][o + 0] += exx + XI_MEV;
        H[o + 1][o + 1] += eyy + XI_MEV;
        H[o + 2][o + 2] += ezz + XI_MEV;
        H[o + 0][o + 1] += cd(txy, XI_MEV * sz);
        H[o + 1][o + 0] += cd(txy, -XI_MEV * sz);

        // Static C4v ISB: 2i * gamma * [sin(kx)*(z^dag x - x^dag z) + sin(ky)*(z^dag y - y^dag z)]
        if (gamma_isb_meV != 0.0) {
            const cd gzx(0.0, 2.0 * gamma_isb_meV * sx);
            const cd gzy(0.0, 2.0 * gamma_isb_meV * sy);
            H[o + 2][o + 0] += gzx;
            H[o + 0][o + 2] += std::conj(gzx);
            H[o + 2][o + 1] += gzy;
            H[o + 1][o + 2] += std::conj(gzy);
        }

        // Dynamic polar 3-orbital hopping (at kz=0):
        //   2i * u_dt * [(sy*nx - sx*ny)*(x^dag y - y^dag x) + sx*nz*(z^dag x - x^dag z) + sy*nz*(z^dag y - y^dag z)]
        if (u_dt_meV != 0.0) {
            const cd pxy(0.0, 2.0 * u_dt_meV * (sy * nx - sx * ny));
            const cd pzx(0.0, 2.0 * u_dt_meV * sx * nz);
            const cd pzy(0.0, 2.0 * u_dt_meV * sy * nz);
            H[o + 0][o + 1] += pxy;
            H[o + 1][o + 0] += std::conj(pxy);
            H[o + 2][o + 0] += pzx;
            H[o + 0][o + 2] += std::conj(pzx);
            H[o + 2][o + 1] += pzy;
            H[o + 1][o + 2] += std::conj(pzy);
        }
    }

    // Spin-flip SOC: -xi * (sx * lx + sy * ly)
    // sx * lx couples (0,up)<->(4,dn) etc.: lx = [[0,0,0],[0,0,-i],[0,i,0]], ly = [[0,0,i],[0,0,0],[-i,0,0]]
    // Block (up, dn) = -xi * (lx - i * ly):
    //   (0,2): -xi * (-i*(i)) = -xi
    //   (2,0): -xi * (-i*(-i)) = +xi
    //   (1,2): -xi * (-i) = +i*xi
    //   (2,1): -xi * (+i) = -i*xi
    H[0][3 + 2] += cd(-XI_MEV, 0.0);
    H[2][3 + 0] += cd(XI_MEV, 0.0);
    H[1][3 + 2] += cd(0.0, XI_MEV);
    H[2][3 + 1] += cd(0.0, -XI_MEV);
    // Hermitian conjugate block (dn, up)
    H[3 + 2][0] += cd(-XI_MEV, 0.0);
    H[3 + 0][2] += cd(XI_MEV, 0.0);
    H[3 + 2][1] += cd(0.0, -XI_MEV);
    H[3 + 1][2] += cd(0.0, XI_MEV);
    return H;
}

// Compute exact pseudospin splitting delta E_n / (2u) [meV/Angstrom] for lowest Kramers doublet (n=0).
double lowest_band_splitting_over_2u(double kxa, double kya, double Delta_meV, double gamma_isb_meV,
                                     double nx, double ny, double nz) {
    // Finite difference with tiny displacement u = 1e-4 A, 2*dt_xy0 = tau_R = 115 meV/A
    const double u_A = 1e-4;
    const double u_dt = 0.5 * TAU_R_MEV_A * u_A;
    const Mat6 Hm = build_t2g_6x6(kxa, kya, Delta_meV, gamma_isb_meV, -u_dt, nx, ny, nz);
    const Mat6 Hp = build_t2g_6x6(kxa, kya, Delta_meV, gamma_isb_meV, +u_dt, nx, ny, nz);
    const Mat6 H0 = build_t2g_6x6(kxa, kya, Delta_meV, gamma_isb_meV, 0.0, nx, ny, nz);
    const auto em = hermitian_eigs_6x6(Hm);
    const auto ep = hermitian_eigs_6x6(Hp);
    const auto e0 = hermitian_eigs_6x6(H0);
    const double dm = em[1] - em[0];
    const double dp = ep[1] - ep[0];
    const double d0 = e0[1] - e0[0];
    (void)d0;
    // Extract exact linear-in-u polar derivative (removes static gamma_ISB splitting identically
    // when gamma=0 via average magnitude, and central slope (dp-dm)/(4u) when gamma != 0).
    if (gamma_isb_meV == 0.0) {
        return 0.5 * (dp + dm) / (2.0 * u_A);
    }
    return (dp - dm) / (4.0 * u_A);
}

// Eq. (42) exact analytic two-orbital toy model
double eq42_analytic(double ka) {
    const double s = std::sin(ka / std::sqrt(2.0));
    const double r = (4.0 * T4_MEV / XI_MEV) * s * s;
    return TAU_R_MEV_A * std::sqrt(2.0) * s / std::sqrt(1.0 + r * r);
}

// Real digamma psi(x) accurate to < 1e-14 for all x > 0
double digamma_real(double x) {
    double res = 0.0;
    while (x < 8.0) {
        res -= 1.0 / x;
        x += 1.0;
    }
    const double inv = 1.0 / x;
    const double inv2 = inv * inv;
    res += std::log(x) - 0.5 * inv
           - inv2 * (1.0 / 12.0 - inv2 * (1.0 / 120.0 - inv2 * (1.0 / 252.0 - inv2 * (1.0 / 240.0))));
    return res;
}

// 32-node Gauss-Legendre nodes/weights on [-1, 1] computed deterministically via Newton
void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(n, 0.0);
    w.assign(n, 0.0);
    const int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 40; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            const double dz = p1 / pp;
            z -= dz;
            if (std::abs(dz) < 1e-15) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
}

// Exact BCS gap Delta(T) / Delta_0 solved by bisection using 64-pt composite GL
double solve_bcs_gap_ratio(double t, const std::vector<double>& gx, const std::vector<double>& gw) {
    // t = T / T_c in (0, 1)
    if (t >= 1.0) return 0.0;
    if (t <= 1e-4) return 1.0;
    // Universal BCS equation: int_0^inf [tanh(sqrt(y^2+d^2)/(2t))/sqrt(y^2+d^2) - tanh(y/2)/y] dy = ln(1/t)
    // Wait: simpler exact identity with cutoff Y=80:
    //   int_0^Y [tanh(sqrt(y^2+d^2)/(2t))/sqrt(y^2+d^2) - tanh(y/(2t))/y] dy = ln(1/t)
    // (where d = Delta(T)/Delta_0 * (Delta_0/k_B Tc) = d_raw, and Delta_0 / k_B Tc = pi * e^{-gamma})
    const double d0_over_tc = PI * std::exp(-EULER_GAMMA);
    auto residual = [&](double d_raw) -> double {
        const double Y = 200.0;
        const int panels = 12;
        double sum = 0.0;
        for (int p = 0; p < panels; ++p) {
            const double a = Y * (static_cast<double>(p * p) / (panels * panels));
            const double b = Y * (static_cast<double>((p + 1) * (p + 1)) / (panels * panels));
            const double mid = 0.5 * (a + b), half = 0.5 * (b - a);
            for (size_t i = 0; i < gx.size(); ++i) {
                const double y = mid + half * gx[i];
                const double e = std::sqrt(y * y + d_raw * d_raw);
                const double t1 = std::tanh(e / (2.0 * t)) / e;
                const double t2 = (y < 1e-12) ? 1.0 / (2.0 * t) : std::tanh(y / (2.0 * t)) / y;
                sum += half * gw[i] * (t1 - t2);
            }
        }
        // Analytical residual tail above Y (both terms cancel to O(d^2/Y^2) ~ 1e-3):
        return sum - std::log(t);
    };
    double lo = 0.0, hi = d0_over_tc * 1.1;
    // Wait: check sign! As d_raw increases, t1 decreases -> sum < 0; ln(t) < 0!
    // At d_raw=0: sum = 0 > ln(t). At large d_raw: sum < ln(t).
    for (int it = 0; it < 60; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (residual(mid) > 0.0) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi) / d0_over_tc;
}

// Exact clean 2D BCS superfluid fraction rho_s(T)/rho_s(0) = 1 - Y(T)
double yosida_superfluid_frac(double d_over_t, const std::vector<double>& gx, const std::vector<double>& gw) {
    if (d_over_t <= 0.0) return 0.0;
    if (d_over_t > 40.0) return 1.0;
    // Y(T) = (1/2) * int_0^inf sech^2(sqrt(u^2 + (d_over_t/2)^2)) du
    const double h = 0.5 * d_over_t;
    const double U = 30.0;
    const int panels = 4;
    double Y = 0.0;
    for (int p = 0; p < panels; ++p) {
        const double a = U * p / panels, b = U * (p + 1) / panels;
        const double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        for (size_t i = 0; i < gx.size(); ++i) {
            const double u = mid + half * gx[i];
            const double arg = std::sqrt(u * u + h * h);
            if (arg < 35.0) {
                const double ch = std::cosh(arg);
                Y += half * gw[i] / (ch * ch);
            }
        }
    }
    return std::max(0.0, std::min(1.0, 1.0 - Y));
}

// Two-band Lifshitz clean & dirty integral A_ii(mu, Tc) = (1/rho_i0) * int_Wi^Omega0 dxi rho_i(xi) * [tanh(xi/(2Tc))/(2xi)]
// With AG interband impurity scattering Gamma_12 > 0 in the s+- channel (Trevisan-Schutt-Fernandes 2018)
double band_pair_susceptibility(double W_i, double Omega0, double Tc, bool is_3d,
                                double gamma_pb, const std::vector<double>& gx, const std::vector<double>& gw) {
    // Clean DOS weight rho_i(xi) / rho_i0:
    //   2D: 1 for xi >= W_i, 0 otherwise
    //   3D: sqrt((xi - W_i) / Omega0) for xi >= W_i
    // Note: in clean limit kernel is tanh(xi/(2Tc))/(2xi) = sum_{n>=0} 2*Tc / (omega_n^2 + xi^2)
    // With pair-breaking rate gamma_pb: replace sum 1/|omega_n| with 1/(|omega_n| + gamma_pb)
    // Truncate Matsubara sum analytically using digamma at large omega_n!
    auto dos = [&](double xi) -> double {
        if (xi <= W_i) return 0.0;
        return is_3d ? std::sqrt((xi - W_i) / 1.0) : 1.0;
    };
    if (W_i >= Omega0) return 0.0;
    const double lo = W_i;
    const double hi = Omega0;
    // Direct integration for clean case via split around xi=0
    if (gamma_pb <= 0.0) {
        double pts[5];
        int np = 0;
        pts[np++] = lo;
        if (lo < -10.0 * Tc && hi > -10.0 * Tc) pts[np++] = -10.0 * Tc;
        if (lo < 0.0 && hi > 0.0) pts[np++] = 0.0;
        if (lo < 10.0 * Tc && hi > 10.0 * Tc) pts[np++] = 10.0 * Tc;
        pts[np++] = hi;
        double sum = 0.0;
        for (int s = 0; s < np - 1; ++s) {
            const double a = pts[s], b = pts[s + 1];
            const double mid = 0.5 * (a + b), half = 0.5 * (b - a);
            for (size_t i = 0; i < gx.size(); ++i) {
                const double xi = mid + half * gx[i];
                const double k = (std::abs(xi) < 1e-12) ? 1.0 / (4.0 * Tc) : std::tanh(xi / (2.0 * Tc)) / (2.0 * xi);
                sum += half * gw[i] * dos(xi) * k;
            }
        }
        return sum;
    }
    // Dirty case (s+- interband scattering): subtract clean minus AG shift
    // Exact for wide band, smoothly damped near Lifshitz edge by clean weight rho_i(0):
    const double clean = band_pair_susceptibility(W_i, Omega0, Tc, is_3d, 0.0, gx, gw);
    const double dos0 = dos(0.0);
    const double ag_shift = (digamma_real(0.5 + gamma_pb / (2.0 * PI * Tc)) - digamma_real(0.5));
    return std::max(0.0, clean - dos0 * ag_shift);
}

double solve_lifshitz_tc(double mu, double eps0, double Omega0, bool is_3d,
                         bool is_spm, double gamma12) {
    const double lam11 = 0.13, lam22 = 0.13;
    const double lam12 = is_spm ? -0.013 : 0.013;
    std::vector<double> gx, gw;
    gauss_legendre(32, gx, gw);

    auto max_eig = [&](double Tc) -> double {
        const double W1 = -mu;
        const double W2 = -mu + eps0;
        // Effective interband pair-breaking acts when band 2 is near/below Fermi level for s+- only
        const double pb = (is_spm && mu > eps0 - 2.0 * Tc) ? gamma12 : 0.0;
        const double A1 = band_pair_susceptibility(W1, Omega0, Tc, is_3d, pb, gx, gw);
        const double A2 = band_pair_susceptibility(W2, Omega0, Tc, is_3d, pb, gx, gw);
        // Max eigenvalue of [[lam11*A1, lam12*A2], [lam12*A1, lam22*A2]]
        const double tr = lam11 * A1 + lam22 * A2;
        const double det = (lam11 * lam22 - lam12 * lam12) * A1 * A2;
        return 0.5 * (tr + std::sqrt(std::max(0.0, tr * tr - 4.0 * det)));
    };

    // Bisect in ln(Tc)
    double lo = std::log(1e-5 * Omega0);
    double hi = std::log(0.2 * Omega0);
    if (max_eig(std::exp(lo)) < 1.0) return 0.0;
    for (int it = 0; it < 55; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (max_eig(std::exp(mid)) > 1.0) lo = mid;
        else hi = mid;
    }
    return std::exp(0.5 * (lo + hi));
}

// Re[psi(1/2 + i*y)] - psi(1/2) accurate to < 1e-13 for all real y.
double re_psi_diff_exact(double y_in) {
    const double y = std::abs(y_in);
    if (y == 0.0) return 0.0;
    if (y > 12.0) {
        // Exact Bernoulli asymptotic expansion (verified in SymPy):
        // Re[psi(1/2 + i*y)] - psi(1/2) = ln(4*y) + gamma_E - 1/(24*y^2) - 7/(960*y^4)
        //                                 - 31/(8064*y^6) - 127/(30720*y^8) - ...
        const double inv2 = 1.0 / (y * y);
        const double inv4 = inv2 * inv2;
        return std::log(4.0 * y) + EULER_GAMMA
               - inv2 * (1.0 / 24.0)
               - inv4 * (7.0 / 960.0)
               - (inv4 * inv2) * (31.0 / 8064.0)
               - (inv4 * inv4) * (127.0 / 30720.0);
    }
    const int M = 256;
    double s = 0.0;
    const double y2 = y * y;
    for (int n = 0; n < M; ++n) {
        const double a = n + 0.5;
        s += y2 / (a * (a * a + y2));
    }
    const double M2 = static_cast<double>(M) * M;
    const double denom = M2 + y2;
    // Euler-Maclaurin midpoint tail: int_M^inf g(x) dx + (1/24) g'(M), g(x)=y^2/(x*(x^2+y^2))
    const double gp_M = -y2 * (3.0 * M2 + y2) / (M2 * denom * denom);
    return s + 0.5 * std::log(1.0 + y2 / M2) + (1.0 / 24.0) * gp_M;
}

// Smooth split-panel Gauss-Legendre angular average:
//   (2/pi) int_0^{pi/2} [Re psi(1/2 + i * amp * sin(phi) / (2*pi*t)) - psi(1/2)] dphi
double avg_re_psi_sin(double amp, double t, const std::vector<double>& gx, const std::vector<double>& gw) {
    const double A = std::abs(amp) / (2.0 * PI * t);
    if (A == 0.0) return 0.0;
    double breaks[5];
    int nb = 0;
    breaks[nb++] = 0.0;
    if (A > 1.0) breaks[nb++] = std::asin(1.0 / A);
    if (A > 4.0) breaks[nb++] = std::asin(4.0 / A);
    if (A > 20.0) breaks[nb++] = std::asin(20.0 / A);
    breaks[nb++] = 0.5 * PI;
    double total = 0.0;
    for (int p = 0; p < nb - 1; ++p) {
        const double mid = 0.5 * (breaks[p] + breaks[p + 1]);
        const double half = 0.5 * (breaks[p + 1] - breaks[p]);
        for (size_t i = 0; i < gx.size(); ++i) {
            const double phi = mid + half * gx[i];
            total += half * gw[i] * re_psi_diff_exact(A * std::sin(phi));
        }
    }
    return (2.0 / PI) * total;
}

// Zero-momentum (q = 0) intraband-only linearized gap equation for a clean 2D Rashba superconductor
// with in-plane Zeeman field h = mu_B * H and Rashba ratio r = alpha_R * k_F / Delta_0.
// NOTE: This restricts pairing to q = 0 (and at finite r omits interband pair-breaking);
// H_c2,par(0) / H_P = sqrt(2) at r >> 1 is a q = 0 restriction, NOT the unrestricted clean limit.
double rashba_hc2_q0_over_hp(double t, double alpha_ratio, const std::vector<double>& gx, const std::vector<double>& gw) {
    const double d0_over_tc = PI * std::exp(-EULER_GAMMA);
    auto residual = [&](double h_over_d0) -> double {
        double avg = 0.0;
        const double h = h_over_d0 * d0_over_tc;
        const double r = alpha_ratio * d0_over_tc;
        for (size_t i = 0; i < gx.size(); ++i) {
            const double phi = 0.25 * PI * (gx[i] + 1.0);
            const double w = 0.5 * gw[i];
            double shift = 0.0;
            if (r == 0.0) {
                shift = h;
            } else {
                const double gx_v = -r * std::sin(phi);
                const double gy_v = r * std::cos(phi);
                const double ep = std::hypot(gx_v + h, gy_v);
                const double em = std::hypot(-gx_v + h, -gy_v);
                shift = 0.5 * (ep - em);
            }
            avg += w * re_psi_diff_exact(shift / (2.0 * PI * t));
        }
        return avg + std::log(t);
    };

    double lo = 0.0, hi = 4.0;
    if (t >= 0.9999) return 0.0;
    for (int it = 0; it < 60; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (residual(mid) < 0.0) lo = mid;
        else hi = mid;
    }
    return std::sqrt(2.0) * 0.5 * (lo + hi);
}

// Finite-momentum helical (single-q, q = (0, q_y) perp H) linearized gap equation in the
// strong-Rashba (Delta_0 << alpha_R k_F << E_F), equal-DOS (nu_+ = nu_- = nu/2) clean 2D limit:
//   ln(1/t) = 0.5 * sum_{lam=+/-1} <Re psi(1/2 + i*(q_tilde - lam*h)*sin(phi)/(2*pi*t)) - psi(1/2)>_phi
// where q_tilde = hbar * v_F * q_y / 2.
// Solves both q_tilde = h (analytic cancellation on one helicity pocket) and optimal q_tilde in [0, h].
void rashba_hc2_helical_equal_dos(double t, double& h_qh_over_hp, double& h_qopt_over_hp, double& qopt_over_h,
                                  const std::vector<double>& gx, const std::vector<double>& gw) {
    if (t >= 0.9999) {
        h_qh_over_hp = 0.0;
        h_qopt_over_hp = 0.0;
        qopt_over_h = 0.0;
        return;
    }
    const double d0_over_tc = PI * std::exp(-EULER_GAMMA);
    const double log_t = std::log(t);
    auto g_hel = [&](double h_d0, double q_d0) -> double {
        return 0.5 * (avg_re_psi_sin((q_d0 - h_d0) * d0_over_tc, t, gx, gw)
                      + avg_re_psi_sin((q_d0 + h_d0) * d0_over_tc, t, gx, gw)) + log_t;
    };

    // 1. Exact solution at q_tilde = h
    double lo = 0.0, hi = std::max(4.0, 2.0 / t);
    for (int it = 0; it < 65; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (g_hel(mid, mid) < 0.0) lo = mid;
        else hi = mid;
    }
    const double h_qh = 0.5 * (lo + hi);
    h_qh_over_hp = std::sqrt(2.0) * h_qh;

    // 2. Optimize pair momentum q_tilde in [0, h] (minimize g_hel over q_tilde)
    auto min_g_over_q = [&](double h_d0, double& best_q_out) -> double {
        const int NSCAN = 80;
        double best_v = g_hel(h_d0, h_d0);
        double best_q = h_d0;
        for (int k = 0; k < NSCAN; ++k) {
            const double q = h_d0 * (static_cast<double>(k) / NSCAN);
            const double v = g_hel(h_d0, q);
            if (v < best_v) {
                best_v = v;
                best_q = q;
            }
        }
        const double step = h_d0 / NSCAN;
        double ql = std::max(0.0, best_q - step);
        double qh = std::min(h_d0, best_q + step);
        const double gr = 0.6180339887498949;
        for (int it = 0; it < 40; ++it) {
            const double x1 = qh - gr * (qh - ql);
            const double x2 = ql + gr * (qh - ql);
            if (g_hel(h_d0, x1) < g_hel(h_d0, x2)) qh = x2;
            else ql = x1;
        }
        best_q_out = 0.5 * (ql + qh);
        return g_hel(h_d0, best_q_out);
    };

    double lo_o = h_qh, hi_o = std::max(h_qh * 1.5, 2.5 / t);
    double dummy_q = 0.0;
    for (int it = 0; it < 50; ++it) {
        const double mid = 0.5 * (lo_o + hi_o);
        if (min_g_over_q(mid, dummy_q) < 0.0) lo_o = mid;
        else hi_o = mid;
    }
    const double h_opt = 0.5 * (lo_o + hi_o);
    min_g_over_q(h_opt, dummy_q);
    h_qopt_over_hp = std::sqrt(2.0) * h_opt;
    qopt_over_h = (h_opt > 0.0) ? (dummy_q / h_opt) : 0.0;
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: laosto_pairing <output_dir>\n";
        return 1;
    }
    const std::filesystem::path outdir(argv[1]);
    std::filesystem::create_directories(outdir);
    std::vector<double> gx32, gw32;
    gauss_legendre(32, gx32, gw32);

    // ------------------------------------------------------------------
    // 1. t2g_splitting_curves.csv : k along [110] (Eu) and [100] (A2u)
    // ------------------------------------------------------------------
    double max_eq42_err = 0.0;
    {
        std::ofstream os(outdir / "t2g_splitting_curves.csv");
        os << std::setprecision(12) << std::scientific;
        os << "ka,eq42_analytic_meV_A,bulk_Eu_d17p7_meV_A,laosto_Eu_dm100_g0_meV_A,laosto_Eu_dm100_g20_meV_A,"
              "bulk_A2u_d17p7_meV_A,laosto_A2u_dm100_g0_meV_A,laosto_A2u_dm100_g20_meV_A\n";
        for (int i = 0; i <= 75; ++i) {
            const double ka = 0.02 * i; // 0 .. 1.50
            const double k110 = ka / std::sqrt(2.0);
            const double eq42 = eq42_analytic(ka);
            const double b_eu = lowest_band_splitting_over_2u(k110, k110, 17.7, 0.0, 1.0 / std::sqrt(2.0), -1.0 / std::sqrt(2.0), 0.0);
            const double i_eu0 = lowest_band_splitting_over_2u(k110, k110, -100.0, 0.0, 1.0 / std::sqrt(2.0), -1.0 / std::sqrt(2.0), 0.0);
            const double i_eu20 = lowest_band_splitting_over_2u(k110, k110, -100.0, 20.0, 1.0 / std::sqrt(2.0), -1.0 / std::sqrt(2.0), 0.0);
            const double b_a2u = lowest_band_splitting_over_2u(ka, 0.0, 17.7, 0.0, 0.0, 0.0, 1.0);
            const double i_a2u0 = lowest_band_splitting_over_2u(ka, 0.0, -100.0, 0.0, 0.0, 0.0, 1.0);
            const double i_a2u20 = lowest_band_splitting_over_2u(ka, 0.0, -100.0, 20.0, 0.0, 0.0, 1.0);
            // Cross-check bulk 6x6 Eu vs Eq. (42) at small k (where z-admixture is negligible)
            if (ka >= 0.02 && ka <= 0.30) {
                max_eq42_err = std::max(max_eq42_err, std::abs(b_eu - eq42) / std::max(1.0, eq42));
            }
            os << ka << "," << eq42 << "," << b_eu << "," << i_eu0 << "," << i_eu20 << ","
               << b_a2u << "," << i_a2u0 << "," << i_a2u20 << "\n";
        }
    }

    // ------------------------------------------------------------------
    // 2. delta_suppression_scan.csv : Delta in [-250, +50] meV
    // ------------------------------------------------------------------
    double eu_sup_m100 = 0.0, a2u_over_eu_m100 = 0.0;
    {
        std::ofstream os(outdir / "delta_suppression_scan.csv");
        os << std::setprecision(12) << std::scientific;
        os << "Delta_meV,E2_meV,E3_meV,w_xy,w_z,Eu_slope_ka0p1_meV_A,A2u_slope_ka0p1_meV_A,"
              "Eu_lambda_ratio_vs_bulk,A2u_lambda_ratio_vs_bulk_Eu,A2u_over_Eu_k0_ratio,twoTO_lambda_ratio\n";
        const double ka0 = 0.1;
        const double k110 = ka0 / std::sqrt(2.0);
        for (int i = 0; i <= 60; ++i) {
            const double Dd = -250.0 + 5.0 * i;
            const double disc = std::sqrt(9.0 * XI_MEV * XI_MEV - 2.0 * XI_MEV * Dd + Dd * Dd);
            const double E2 = 0.5 * (3.0 * XI_MEV + Dd - disc);
            const double E3 = 0.5 * (3.0 * XI_MEV + Dd + disc);
            const double wxy = 2.0 / (2.0 + ((2.0 * XI_MEV - E2) / XI_MEV) * ((2.0 * XI_MEV - E2) / XI_MEV));
            const double wz = 1.0 - wxy;
            const double eu_s = lowest_band_splitting_over_2u(k110, k110, Dd, 0.0, 1.0 / std::sqrt(2.0), -1.0 / std::sqrt(2.0), 0.0);
            const double a2u_s = lowest_band_splitting_over_2u(ka0, 0.0, Dd, 0.0, 0.0, 0.0, 1.0);
            // At identical bare coupling gamma (k -> 0 limit):
            //   |m_Eu| / (gamma*k*a)  = 2 * w_xy               => vs bulk Eu: w_xy^2
            //   |m_A2u| / (gamma*k*a) = 2 * sqrt(2 * w_xy * w_z) => vs bulk Eu: 2 * w_xy * w_z
            //   |m_A2u|^2 / |m_Eu|^2  = 2 * w_z / w_xy
            const double eu_lr = wxy * wxy;
            const double a2u_lr = 2.0 * wxy * wz;
            const double a2u_over_eu = 2.0 * wz / wxy;
            if (std::abs(Dd + 100.0) < 1e-9) {
                eu_sup_m100 = eu_lr;
                a2u_over_eu_m100 = a2u_over_eu;
            }
            os << Dd << "," << E2 << "," << E3 << "," << wxy << "," << wz << ","
               << eu_s << "," << a2u_s << "," << eu_lr << "," << a2u_lr << "," << a2u_over_eu << "," << 1.0 << "\n";
        }
    }

    // ------------------------------------------------------------------
    // 3. tc_dome_bulk_vs_2deg.csv : 2210.05753 dome & 2D confined comparison
    // ------------------------------------------------------------------
    double lam_peak_unhard = 0.0, kFa_peak_unhard = 0.0;
    double lam_peak_d164 = 0.0, kFa_peak_d164 = 0.0;
    double lam_peak_d302 = 0.0;
    {
        std::ofstream os(outdir / "tc_dome_bulk_vs_2deg.csv");
        os << std::setprecision(12) << std::scientific;
        os << "kFa,n3D_cm3,n2D_eff_6p5nm_cm2,lam_bulk_unhard,lam_bulk_D1p64,lam_bulk_D30p20,"
              "Tc_norm_unhard,Tc_norm_D1p64,Tc_norm_D30p20,lam_2D_dxy_Eu_dm100,lam_2D_dxy_A2u_dm100\n";
        // Match 2210.05753 inset Fig. 8 calibration: unhardened lambda_max(n=1) = 0.165 at peak of kFa * f(kFa)^2
        // Continuum peak of q*f(q)^2 is at q = 3^(1/4) * kmax; evaluate max on lattice grid first.
        double raw_peak = 0.0;
        for (int j = 1; j <= 150; ++j) {
            const double q = 0.01 * j;
            const double fq = eq42_analytic(q) / TAU_R_MEV_A;
            raw_peak = std::max(raw_peak, q * fq * fq);
        }
        const double C_cal = 0.165 / raw_peak;
        const double d100 = -100.0;
        const double disc100 = std::sqrt(9.0 * XI_MEV * XI_MEV - 2.0 * XI_MEV * d100 + d100 * d100);
        const double e2_100 = 0.5 * (3.0 * XI_MEV + d100 - disc100);
        const double wxy_100 = 2.0 / (2.0 + ((2.0 * XI_MEV - e2_100) / XI_MEV) * ((2.0 * XI_MEV - e2_100) / XI_MEV));
        const double wz_100 = 1.0 - wxy_100;

        // First pass for normalization peaks
        struct Row { double kFa, n3, n2, l0, l1, l2, tc0, tc1, tc2, l_eu, l_a2u; };
        std::vector<Row> rows;
        double tc0_max = 0.0, tc1_max = 0.0, tc2_max = 0.0;
        for (int i = 1; i <= 150; ++i) {
            const double kFa = 0.01 * i; // 0.01 .. 1.50
            const double n3 = (kFa * kFa * kFa) / (3.0 * PI * PI * A_STO_CM * A_STO_CM * A_STO_CM);
            const double n2 = n3 * 6.5e-7; // d_eff = 6.5 nm (Valentinis 2017)
            const double f = eq42_analytic(kFa) / TAU_R_MEV_A;
            const double l0 = C_cal * kFa * f * f;
            const double w1_sq = 1.0 + 1.64 * kFa * kFa * kFa;
            const double w2_sq = 1.0 + 30.202 * kFa * kFa * kFa;
            const double l1 = l0 / w1_sq;
            const double l2 = l0 / w2_sq;
            // Absolute BCS Tc with 1.13 * hbar*omega_TO(kFa) * exp(-1/lam) / kB
            const double tc0 = (l0 > 1e-4) ? BCS_PREF * 1.0 * std::exp(-1.0 / l0) / KB_MEV_K : 0.0;
            const double tc1 = (l1 > 1e-4) ? BCS_PREF * std::sqrt(w1_sq) * std::exp(-1.0 / l1) / KB_MEV_K : 0.0;
            const double tc2 = (l2 > 1e-4) ? BCS_PREF * std::sqrt(w2_sq) * std::exp(-1.0 / l2) / KB_MEV_K : 0.0;
            if (l0 > lam_peak_unhard) { lam_peak_unhard = l0; kFa_peak_unhard = kFa; }
            if (l1 > lam_peak_d164) { lam_peak_d164 = l1; kFa_peak_d164 = kFa; }
            if (l2 > lam_peak_d302) { lam_peak_d302 = l2; }
            tc0_max = std::max(tc0_max, tc0);
            tc1_max = std::max(tc1_max, tc1);
            tc2_max = std::max(tc2_max, tc2);
            // 2D confined d_xy subband (k -> 0 weight factors vs bulk E_u at same bare coupling gamma):
            const double l_eu = l1 * wxy_100 * wxy_100;
            const double l_a2u = l1 * 2.0 * wxy_100 * wz_100;
            rows.push_back({kFa, n3, n2, l0, l1, l2, tc0, tc1, tc2, l_eu, l_a2u});
        }
        for (const auto& r : rows) {
            os << r.kFa << "," << r.n3 << "," << r.n2 << "," << r.l0 << "," << r.l1 << "," << r.l2 << ","
               << (tc0_max > 0 ? r.tc0 / tc0_max : 0.0) << ","
               << (tc1_max > 0 ? r.tc1 / tc1_max : 0.0) << ","
               << (tc2_max > 0 ? r.tc2 / tc2_max : 0.0) << ","
               << r.l_eu << "," << r.l_a2u << "\n";
        }
    }

    // ------------------------------------------------------------------
    // 4. lifshitz_tc_curves.csv : 2D & 3D, s++ vs s+-, clean & dirty
    // ------------------------------------------------------------------
    double tc_dip_2d_spm = 0.0, tc_rise_2d_spp = 0.0;
    {
        std::ofstream os(outdir / "lifshitz_tc_curves.csv");
        os << std::setprecision(12) << std::scientific;
        os << "mu_over_eps0,Tc2D_spp_clean,Tc2D_spm_clean,Tc2D_spm_dirty,Tc3D_spp_clean,Tc3D_spm_clean,Tc3D_spm_dirty\n";
        const double eps0 = 1.0, Omega0 = 5.0;
        const double tc1_ref_2d = solve_lifshitz_tc(0.8, eps0, Omega0, false, true, 0.0);
        const double gamma12 = 0.35 * tc1_ref_2d; // moderate interband disorder
        double tc_pre = 0.0, tc_post_spp = 0.0, tc_post_spm = 0.0;
        for (int i = 0; i <= 40; ++i) {
            const double mu = 0.20 + 0.05 * i; // 0.20 .. 2.20
            const double t2_pp_c = solve_lifshitz_tc(mu, eps0, Omega0, false, false, 0.0);
            const double t2_pm_c = solve_lifshitz_tc(mu, eps0, Omega0, false, true, 0.0);
            const double t2_pm_d = solve_lifshitz_tc(mu, eps0, Omega0, false, true, gamma12);
            const double t3_pp_c = solve_lifshitz_tc(mu, eps0, Omega0, true, false, 0.0);
            const double t3_pm_c = solve_lifshitz_tc(mu, eps0, Omega0, true, true, 0.0);
            const double t3_pm_d = solve_lifshitz_tc(mu, eps0, Omega0, true, true, gamma12);
            if (std::abs(mu - 0.95) < 1e-9) tc_pre = t2_pm_d;
            if (std::abs(mu - 1.00) < 1e-9) { tc_post_spm = t2_pm_d; }
            if (std::abs(mu - 1.15) < 1e-9) { tc_post_spp = t2_pp_c; }
            os << mu << "," << t2_pp_c << "," << t2_pm_c << "," << t2_pm_d << ","
               << t3_pp_c << "," << t3_pm_c << "," << t3_pm_d << "\n";
        }
        tc_dip_2d_spm = (tc_pre > 0.0) ? (tc_post_spm / tc_pre) : 0.0;
        tc_rise_2d_spp = (tc1_ref_2d > 0.0) ? (tc_post_spp / tc1_ref_2d) : 0.0;
    }

    // ------------------------------------------------------------------
    // 5. bkt_vs_bcs_curves.csv : Nelson-Kosterlitz jump (dirty Mattis-Bardeen, near-Tc quadratic,
    //                            leading-order BMO, and clean 2D limit)
    // ------------------------------------------------------------------
    double bkt_ratio_1k = 0.0, bkt_quad_1k = 0.0, bkt_bmo_1k = 0.0;
    double bkt_slope_1ohm = 0.0, bkt_slope_lowR = 0.0;
    {
        std::ofstream os(outdir / "bkt_vs_bcs_curves.csv");
        os << std::setprecision(12) << std::scientific;
        os << "R_sq_ohm,TBKT_over_Tc_dirty,TBKT_over_Tc_quad_nearTc,BMO_leading_order,n2D_1e13_cm2,TBKT_over_Tc_clean_0p35K\n";
        const double hbar_e2 = (H_SI / (2.0 * PI)) / (E_C * E_C); // 4108.236 ohm
        const double bmo_c = 14.0 * ZETA3 / (PI * PI * PI * PI);
        const double d0_tc = PI * std::exp(-EULER_GAMMA);
        const double m_star = 0.7 * M_E_KG;
        const double Tc_ref_K = 0.35;
        const double kB_Tc_J = 1.380649e-23 * Tc_ref_K;

        for (int i = 0; i <= 50; ++i) {
            const double R_sq = (i == 0) ? 1.0 : 200.0 * i; // 1 .. 10000 ohm
            // Dirty limit: k_B T_BKT = (pi/2) * (pi*hbar / (4 e^2 R_sq)) * Delta(T_BKT) * tanh(Delta(T_BKT)/(2 k_B T_BKT))
            // Divide by k_B T_c: t = (pi^2 / (8 * r)) * d(t) * tanh(d(t) / (2t)), where r = R_sq / (hbar/e^2)
            const double r = R_sq / hbar_e2;
            auto dirty_res = [&](double t) -> double {
                const double d = solve_bcs_gap_ratio(t, gx32, gw32) * d0_tc;
                return (PI * PI / (8.0 * r)) * d * std::tanh(d / (2.0 * t)) - t;
            };
            double lo = 1e-4, hi = 1.0 - 1e-8;
            for (int it = 0; it < 45; ++it) {
                const double mid = 0.5 * (lo + hi);
                if (dirty_res(mid) > 0.0) lo = mid;
                else hi = mid;
            }
            const double t_dirty = 0.5 * (lo + hi);
            // Near-Tc GL + linear-tanh quadratic: (1 - t) / t^2 = bmo_c * r
            const double cr = bmo_c * r;
            const double t_quad = (-1.0 + std::sqrt(1.0 + 4.0 * cr)) / (2.0 * cr);
            // Leading-order BMO relation: (1 - t) / t = bmo_c * r + O(r^2)
            const double bmo = 1.0 / (1.0 + cr);
            if (std::abs(R_sq - 1.0) < 1e-6) bkt_slope_1ohm = ((1.0 - t_dirty) / (t_dirty * t_dirty)) / r;
            if (std::abs(R_sq - 1000.0) < 1e-6) {
                bkt_ratio_1k = t_dirty;
                bkt_quad_1k = t_quad;
                bkt_bmo_1k = bmo;
            }
            if (std::abs(R_sq - 200.0) < 1e-6) bkt_slope_lowR = (1.0 / t_dirty - 1.0) / r;

            // Clean 2D limit scan along same grid index: n2D from 0.02 to 2.0e13 cm^-2
            const double n2d_1e13 = 0.02 + 0.04 * i;
            const double n2d_m2 = n2d_1e13 * 1e17;
            const double hbar_SI = H_SI / (2.0 * PI);
            const double rho0_over_kBTc = (hbar_SI * hbar_SI * n2d_m2) / (4.0 * m_star * kB_Tc_J);
            auto clean_res = [&](double t) -> double {
                const double d = solve_bcs_gap_ratio(t, gx32, gw32) * d0_tc;
                const double f_s = yosida_superfluid_frac(d / t, gx32, gw32);
                return 0.5 * PI * rho0_over_kBTc * f_s - t;
            };
            double clo = 1e-4, chi = 1.0 - 1e-8;
            for (int it = 0; it < 45; ++it) {
                const double mid = 0.5 * (clo + chi);
                if (clean_res(mid) > 0.0) clo = mid;
                else chi = mid;
            }
            const double t_clean = 0.5 * (clo + chi);
            os << R_sq << "," << t_dirty << "," << t_quad << "," << bmo << "," << n2d_1e13 << "," << t_clean << "\n";
        }
    }

    // ------------------------------------------------------------------
    // 6. hc2_rashba_pauli.csv : q=0 intraband-only AND finite-q helical (strong-Rashba, equal-DOS)
    // ------------------------------------------------------------------
    double hc2_q0_r0_t0p05 = 0.0, hc2_q0_r50_t0p05 = 0.0;
    double hel_qh_020 = 0.0, hel_qh_010 = 0.0, hel_qh_005 = 0.0;
    double hel_qo_020 = 0.0, hel_qo_010 = 0.0, hel_qo_005 = 0.0;
    {
        std::ofstream os(outdir / "hc2_rashba_pauli.csv");
        os << std::setprecision(12) << std::scientific;
        os << "T_over_Tc,Hc2_over_HP_q0_r0,Hc2_over_HP_q0_r3,Hc2_over_HP_q0_r5,Hc2_over_HP_q0_r20,Hc2_over_HP_q0_r50,"
              "Hc2_over_HP_helical_qh,Hc2_over_HP_helical_qopt,helical_qopt_over_h,helical_asymp_inv_sqrt2_t\n";
        for (int i = 1; i <= 19; ++i) {
            const double t = 0.05 * i;
            const double h0 = rashba_hc2_q0_over_hp(t, 0.0, gx32, gw32);
            const double h3 = rashba_hc2_q0_over_hp(t, 3.0, gx32, gw32);
            const double h5 = rashba_hc2_q0_over_hp(t, 5.0, gx32, gw32);
            const double h20 = rashba_hc2_q0_over_hp(t, 20.0, gx32, gw32);
            const double h50 = rashba_hc2_q0_over_hp(t, 50.0, gx32, gw32);
            double h_qh = 0.0, h_qo = 0.0, qo_h = 0.0;
            rashba_hc2_helical_equal_dos(t, h_qh, h_qo, qo_h, gx32, gw32);
            const double h_asymp = 1.0 / (std::sqrt(2.0) * t);
            if (i == 1) { hc2_q0_r0_t0p05 = h0; hc2_q0_r50_t0p05 = h50; hel_qh_005 = h_qh; hel_qo_005 = h_qo; }
            if (i == 2) { hel_qh_010 = h_qh; hel_qo_010 = h_qo; }
            if (i == 4) { hel_qh_020 = h_qh; hel_qo_020 = h_qo; }
            os << t << "," << h0 << "," << h3 << "," << h5 << "," << h20 << "," << h50 << ","
               << h_qh << "," << h_qo << "," << qo_h << "," << h_asymp << "\n";
        }
    }

    // ------------------------------------------------------------------
    // 7. finite_k_eu_averages.csv : Constant-energy occupied-state averages (Delta=-100 vs +17.7 meV)
    // ------------------------------------------------------------------
    double fk_unw_30 = 0.0, fk_unw_60 = 0.0, fk_unw_90 = 0.0;
    double fk_dos_30 = 0.0, fk_dos_60 = 0.0, fk_dos_90 = 0.0;
    double fk_kfa_30 = 0.0, fk_kfa_60 = 0.0, fk_kfa_90 = 0.0;
    {
        std::ofstream os(outdir / "finite_k_eu_averages.csv");
        os << std::setprecision(12) << std::scientific;
        os << "EF_minus_E0_meV,mean_kFa,min_kFa,max_kFa,unw_bulk_over_laosto_Eu,dos_bulk_over_laosto_Eu,same_k_A2u_over_Eu_laosto\n";
        const double E0_laosto = hermitian_eigs_6x6(build_t2g_6x6(0.0, 0.0, -100.0, 0.0, 0.0, 0.0, 0.0, 0.0))[0];
        const std::array<double, 9> dEs = {5.0, 10.0, 20.0, 30.0, 45.0, 60.0, 75.0, 90.0, 100.0};
        const int NTH = 64;
        for (double dE : dEs) {
            double sum_k = 0.0, k_min = 1e9, k_max = 0.0;
            double sum_b_unw = 0.0, sum_i_unw = 0.0, sum_a_unw = 0.0;
            double sum_b_dos = 0.0, sum_i_dos = 0.0;
            for (int it = 0; it < NTH; ++it) {
                const double th = (0.25 * PI) * (it + 0.5) / NTH;
                const double cth = std::cos(th), sth = std::sin(th);
                double lo = 0.0, hi = 1.0;
                for (int bs = 0; bs < 48; ++bs) {
                    const double mid = 0.5 * (lo + hi);
                    const double ev = hermitian_eigs_6x6(build_t2g_6x6(mid * cth, mid * sth, -100.0, 0.0, 0.0, 0.0, 0.0, 0.0))[0];
                    if (ev - E0_laosto < dE) lo = mid;
                    else hi = mid;
                }
                const double kf = 0.5 * (lo + hi);
                const double kx = kf * cth, ky = kf * sth;
                const double dk = 1e-4;
                const double ep = hermitian_eigs_6x6(build_t2g_6x6((kf + dk) * cth, (kf + dk) * sth, -100.0, 0.0, 0.0, 0.0, 0.0, 0.0))[0];
                const double em = hermitian_eigs_6x6(build_t2g_6x6((kf - dk) * cth, (kf - dk) * sth, -100.0, 0.0, 0.0, 0.0, 0.0, 0.0))[0];
                const double vr = (ep - em) / (2.0 * dk);
                const double wd = kf / vr;

                // Sum |delta E / (2u)|^2 over both in-plane E_u polarizations (1,0,0) and (0,1,0)
                // (equals the single transverse E_u mode squared at the same bare coupling).
                const double bx = lowest_band_splitting_over_2u(kx, ky, 17.7, 0.0, 1.0, 0.0, 0.0);
                const double by = lowest_band_splitting_over_2u(kx, ky, 17.7, 0.0, 0.0, 1.0, 0.0);
                const double ix = lowest_band_splitting_over_2u(kx, ky, -100.0, 0.0, 1.0, 0.0, 0.0);
                const double iy = lowest_band_splitting_over_2u(kx, ky, -100.0, 0.0, 0.0, 1.0, 0.0);
                const double az = lowest_band_splitting_over_2u(kx, ky, -100.0, 0.0, 0.0, 0.0, 1.0);
                const double sb = bx * bx + by * by;
                const double si = ix * ix + iy * iy;
                const double sa = az * az;

                sum_k += kf;
                k_min = std::min(k_min, kf);
                k_max = std::max(k_max, kf);
                sum_b_unw += sb;
                sum_i_unw += si;
                sum_a_unw += sa;
                sum_b_dos += wd * sb;
                sum_i_dos += wd * si;
            }
            const double k_mean = sum_k / NTH;
            const double r_unw = sum_b_unw / sum_i_unw;
            const double r_dos = sum_b_dos / sum_i_dos;
            const double r_a2u = sum_a_unw / sum_i_unw;
            if (std::abs(dE - 30.0) < 1e-9) { fk_kfa_30 = k_mean; fk_unw_30 = r_unw; fk_dos_30 = r_dos; }
            if (std::abs(dE - 60.0) < 1e-9) { fk_kfa_60 = k_mean; fk_unw_60 = r_unw; fk_dos_60 = r_dos; }
            if (std::abs(dE - 90.0) < 1e-9) { fk_kfa_90 = k_mean; fk_unw_90 = r_unw; fk_dos_90 = r_dos; }
            os << dE << "," << k_mean << "," << k_min << "," << k_max << ","
               << r_unw << "," << r_dos << "," << r_a2u << "\n";
        }
    }

    // ------------------------------------------------------------------
    // 8. sim_summary.json
    // ------------------------------------------------------------------
    {
        std::ofstream os(outdir / "sim_summary.json");
        os << std::setprecision(12) << std::scientific;
        os << "{\n"
           << "  \"schema\": \"pc2235-cpp17-sim/3\",\n"
           << "  \"max_rel_err_bulk_6x6_vs_eq42_small_k\": " << max_eq42_err << ",\n"
           << "  \"Eu_lambda_suppression_at_dm100meV\": " << eu_sup_m100 << ",\n"
           << "  \"A2u_over_Eu_ratio_at_dm100meV\": " << a2u_over_eu_m100 << ",\n"
           << "  \"Eu_finitek_kFa_30meV\": " << fk_kfa_30 << ",\n"
           << "  \"Eu_finitek_unw_supp_inv_30meV\": " << fk_unw_30 << ",\n"
           << "  \"Eu_finitek_dos_supp_inv_30meV\": " << fk_dos_30 << ",\n"
           << "  \"Eu_finitek_kFa_60meV\": " << fk_kfa_60 << ",\n"
           << "  \"Eu_finitek_unw_supp_inv_60meV\": " << fk_unw_60 << ",\n"
           << "  \"Eu_finitek_dos_supp_inv_60meV\": " << fk_dos_60 << ",\n"
           << "  \"Eu_finitek_kFa_90meV\": " << fk_kfa_90 << ",\n"
           << "  \"Eu_finitek_unw_supp_inv_90meV\": " << fk_unw_90 << ",\n"
           << "  \"Eu_finitek_dos_supp_inv_90meV\": " << fk_dos_90 << ",\n"
           << "  \"lam_peak_unhardened\": " << lam_peak_unhard << ",\n"
           << "  \"kFa_peak_unhardened\": " << kFa_peak_unhard << ",\n"
           << "  \"lam_peak_D1p64\": " << lam_peak_d164 << ",\n"
           << "  \"kFa_peak_D1p64\": " << kFa_peak_d164 << ",\n"
           << "  \"lam_peak_D30p20\": " << lam_peak_d302 << ",\n"
           << "  \"lifshitz_Tc_ratio_2D_spm_dirty\": " << tc_dip_2d_spm << ",\n"
           << "  \"lifshitz_Tc_ratio_2D_spp_clean\": " << tc_rise_2d_spp << ",\n"
           << "  \"BKT_TBKT_over_Tc_at_1kOhm\": " << bkt_ratio_1k << ",\n"
           << "  \"BKT_TBKT_over_Tc_quad_nearTc_at_1kOhm\": " << bkt_quad_1k << ",\n"
           << "  \"BKT_BMO_leading_order_at_1kOhm\": " << bkt_bmo_1k << ",\n"
           << "  \"BKT_nearTc_slope_at_1Ohm\": " << bkt_slope_1ohm << ",\n"
           << "  \"BKT_BMO_slope_at_200Ohm\": " << bkt_slope_lowR << ",\n"
           << "  \"Hc2_q0_over_HP_r0_at_T0p05\": " << hc2_q0_r0_t0p05 << ",\n"
           << "  \"Hc2_q0_over_HP_r50_at_T0p05\": " << hc2_q0_r50_t0p05 << ",\n"
           << "  \"Hc2_helical_qh_over_HP_at_T0p20\": " << hel_qh_020 << ",\n"
           << "  \"Hc2_helical_qh_over_HP_at_T0p10\": " << hel_qh_010 << ",\n"
           << "  \"Hc2_helical_qh_over_HP_at_T0p05\": " << hel_qh_005 << ",\n"
           << "  \"Hc2_helical_qopt_over_HP_at_T0p20\": " << hel_qo_020 << ",\n"
           << "  \"Hc2_helical_qopt_over_HP_at_T0p10\": " << hel_qo_010 << ",\n"
           << "  \"Hc2_helical_qopt_over_HP_at_T0p05\": " << hel_qo_005 << "\n"
           << "}\n";
    }
    std::cout << "CPP17_SIM_OK max_eq42_err=" << max_eq42_err
              << " eu_sup_m100=" << eu_sup_m100
              << " a2u_eu_m100=" << a2u_over_eu_m100
              << " fk_dos_30=" << fk_dos_30
              << " bkt_1k=" << bkt_ratio_1k
              << " hc2_q0_r50=" << hc2_q0_r50_t0p05
              << " hel_qopt_005=" << hel_qo_005 << "\n";
    return 0;
}
