// SPDX-License-Identifier: GPL-2.0-only
//
// LOCAL-PRIVATE-ORACLE-ONLY (sparta/rattle_opt/oracle/gen_oracle.cpp)
// Generates deterministic IEEE-754 f64 test vectors and unmodified upstream
// SPARTA reference outputs for:
//   1. VHS elastic binary collision scattering (alpha = 1.0, N = 65536 pairs)
//      mirroring src/collide_vss.cpp:407-461 &
//      src/KOKKOS/collide_vss_kokkos.cpp:4258-4313
//   2. VSS elastic binary collision scattering (alpha = 1.4, N = 65536 pairs)
//      mirroring the same upstream functions (anisotropic pow + rotation path,
//      including the collinear d <= 1.0e-6 fallback branch)
//   3. DSMC ballistic particle push with specular box reflection on [0, L]^3
//      (N = 65536 particles, L = 1.0, dt = 1.0e-3)
//      mirroring src/KOKKOS/update_kokkos.cpp:1201-1245, 1623-1627
//
// Also verifies momentum & kinetic energy conservation (< 1e-13), computes
// FNV-1a 64-bit hashes, and measures pinned CPU-0 baseline timings (25 rounds).

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace {

constexpr std::size_t kN = 65536;
constexpr int kWarmupRounds = 3;
constexpr int kTimedRounds = 25;

// Match src/math_const.h MathConst::MY_PI
constexpr double kMyPi = 3.14159265358979323846;

// Equal-mass elastic binary collision constants (m1 = m2 = 1.0)
constexpr double kMassI = 1.0;
constexpr double kMassJ = 1.0;
constexpr double kMR = (kMassI * kMassJ) / (kMassI + kMassJ);  // 0.5
constexpr double kDivisor = 1.0 / (kMassI + kMassJ);           // 0.5

// Scattering parameters (grounded in data/air.vss: O alpha=1.0, O2 alpha=1.4)
constexpr double kAlphaVHS = 1.0;
constexpr double kAlphaVSS = 1.4;

// Ballistic push parameters
constexpr double kBoxL = 1.0;
constexpr double kDt = 1.0e-3;

// Deterministic SplitMix64 PRNG (libstdc++-independent)
struct SplitMix64 {
    uint64_t state;
    explicit SplitMix64(uint64_t seed) : state(seed) {}
    uint64_t next_u64() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    // Strict open interval (0, 1) using 53-bit midpoint quantization
    double next_open_01() {
        const uint64_t mant = next_u64() >> 11;
        return (static_cast<double>(mant) + 0.5) * (1.0 / 9007199254740992.0);
    }
    double next_range(double lo, double hi) {
        return lo + (hi - lo) * next_open_01();
    }
};

// FNV-1a 64-bit hash over raw little-endian bytes
uint64_t fnv1a_update(uint64_t h, const void* data, std::size_t bytes) {
    const auto* p = static_cast<const uint8_t*>(data);
    for (std::size_t i = 0; i < bytes; ++i) {
        h ^= static_cast<uint64_t>(p[i]);
        h *= 0x100000001b3ULL;
    }
    return h;
}

uint64_t fnv1a_f64_vec(const std::vector<double>& v) {
    return fnv1a_update(0xcbf29ce484222325ULL, v.data(), v.size() * sizeof(double));
}

bool write_bin(const std::filesystem::path& path, const std::vector<double>& v) {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) {
        std::cerr << "ERROR: cannot open " << path << " for writing\n";
        return false;
    }
    out.write(reinterpret_cast<const char*>(v.data()),
              static_cast<std::streamsize>(v.size() * sizeof(double)));
    return static_cast<bool>(out);
}

// Prevent dead-code elimination without disturbing FP semantics
inline void do_not_optimize(double val) {
    asm volatile("" : : "x"(val) : "memory");
}

// Upstream SPARTA SCATTER_TwoBodyScattering (elastic, equal-mass m1=m2=1.0)
// Mirrors src/collide_vss.cpp:407-461 & src/KOKKOS/collide_vss_kokkos.cpp:4258-4313
void scatter_two_body(std::size_t n,
                      double alpha,
                      const double* v1x_in, const double* v1y_in, const double* v1z_in,
                      const double* v2x_in, const double* v2y_in, const double* v2z_in,
                      const double* rf1, const double* rf2,
                      double* v1x_out, double* v1y_out, double* v1z_out,
                      double* v2x_out, double* v2y_out, double* v2z_out) {
    const double alpha_r = 1.0 / alpha;
    const bool is_vhs = (std::fabs(alpha_r - 1.0) < 0.001);

    for (std::size_t i = 0; i < n; ++i) {
        const double vi0 = v1x_in[i];
        const double vi1 = v1y_in[i];
        const double vi2 = v1z_in[i];
        const double vj0 = v2x_in[i];
        const double vj1 = v2y_in[i];
        const double vj2 = v2z_in[i];

        const double vrc0 = vi0 - vj0;
        const double vrc1 = vi1 - vj1;
        const double vrc2 = vi2 - vj2;
        const double vr2 = vrc0 * vrc0 + vrc1 * vrc1 + vrc2 * vrc2;
        const double vr_pre = std::sqrt(vr2);
        const double etrans = 0.5 * kMR * vr2;

        const double ucmf = ((kMassI * vi0) + (kMassJ * vj0)) * kDivisor;
        const double vcmf = ((kMassI * vi1) + (kMassJ * vj1)) * kDivisor;
        const double wcmf = ((kMassI * vi2) + (kMassJ * vj2)) * kDivisor;

        const double eps = rf2[i] * (2.0 * kMyPi);
        double ua, vb, wc;

        if (is_vhs) {
            const double vr = std::sqrt(2.0 * etrans / kMR);
            const double cosX = 2.0 * rf1[i] - 1.0;
            const double sinX = std::sqrt(1.0 - cosX * cosX);
            ua = vr * cosX;
            vb = vr * sinX * std::cos(eps);
            wc = vr * sinX * std::sin(eps);
        } else {
            const double scale = std::sqrt((2.0 * etrans) / (kMR * vr2));
            const double cosX = 2.0 * std::pow(rf1[i], alpha_r) - 1.0;
            const double sinX = std::sqrt(1.0 - cosX * cosX);
            const double d = std::sqrt(vrc1 * vrc1 + vrc2 * vrc2);
            if (d > 1.0e-6) {
                ua = scale * (cosX * vrc0 + sinX * d * std::sin(eps));
                vb = scale * (cosX * vrc1 + sinX * (vr_pre * vrc2 * std::cos(eps) -
                                                    vrc0 * vrc1 * std::sin(eps)) / d);
                wc = scale * (cosX * vrc2 - sinX * (vr_pre * vrc1 * std::cos(eps) +
                                                    vrc0 * vrc2 * std::sin(eps)) / d);
            } else {
                ua = scale * (cosX * vrc0);
                vb = scale * (sinX * vrc0 * std::cos(eps));
                wc = scale * (sinX * vrc0 * std::sin(eps));
            }
        }

        v1x_out[i] = ucmf + (kMassJ * kDivisor) * ua;
        v1y_out[i] = vcmf + (kMassJ * kDivisor) * vb;
        v1z_out[i] = wcmf + (kMassJ * kDivisor) * wc;
        v2x_out[i] = ucmf - (kMassI * kDivisor) * ua;
        v2y_out[i] = vcmf - (kMassI * kDivisor) * vb;
        v2z_out[i] = wcmf - (kMassI * kDivisor) * wc;
    }
}

// Upstream SPARTA ballistic particle push with specular reflection on [0, L]^3
// Mirrors src/KOKKOS/update_kokkos.cpp:1201-1245 & 1623-1627
void ballistic_push_specular(std::size_t n,
                             double L, double dt,
                             const double* x_in, const double* y_in, const double* z_in,
                             const double* vx_in, const double* vy_in, const double* vz_in,
                             double* x_out, double* y_out, double* z_out,
                             double* vx_out, double* vy_out, double* vz_out) {
    constexpr double xlo = 0.0;
    constexpr double ylo = 0.0;
    constexpr double zlo = 0.0;
    const double xhi = L;
    const double yhi = L;
    const double zhi = L;

    for (std::size_t i = 0; i < n; ++i) {
        double xp = x_in[i] + dt * vx_in[i];
        double yp = y_in[i] + dt * vy_in[i];
        double zp = z_in[i] + dt * vz_in[i];
        double vx = vx_in[i];
        double vy = vy_in[i];
        double vz = vz_in[i];

        if (xp < xlo) {
            xp = xlo + (xlo - xp);
            vx = -vx;
        } else if (xp >= xhi) {
            xp = xhi - (xp - xhi);
            vx = -vx;
        }

        if (yp < ylo) {
            yp = ylo + (ylo - yp);
            vy = -vy;
        } else if (yp >= yhi) {
            yp = yhi - (yp - yhi);
            vy = -vy;
        }

        if (zp < zlo) {
            zp = zlo + (zlo - zp);
            vz = -vz;
        } else if (zp >= zhi) {
            zp = zhi - (zp - zhi);
            vz = -vz;
        }

        x_out[i] = xp;
        y_out[i] = yp;
        z_out[i] = zp;
        vx_out[i] = vx;
        vy_out[i] = vy;
        vz_out[i] = vz;
    }
}

struct ConservationStats {
    double max_rel_dp = 0.0;
    double max_abs_dp = 0.0;
    double max_rel_dE = 0.0;
    double total_rel_dp = 0.0;
    double total_rel_dE = 0.0;
    std::size_t collinear_count = 0;
};

ConservationStats check_scatter_conservation(
    const std::vector<double>& v1x_in, const std::vector<double>& v1y_in, const std::vector<double>& v1z_in,
    const std::vector<double>& v2x_in, const std::vector<double>& v2y_in, const std::vector<double>& v2z_in,
    const std::vector<double>& v1x_out, const std::vector<double>& v1y_out, const std::vector<double>& v1z_out,
    const std::vector<double>& v2x_out, const std::vector<double>& v2y_out, const std::vector<double>& v2z_out) {
    ConservationStats s;
    double sum_px_pre = 0.0, sum_py_pre = 0.0, sum_pz_pre = 0.0;
    double sum_px_post = 0.0, sum_py_post = 0.0, sum_pz_post = 0.0;
    double sum_p_mag = 0.0;
    double sum_E_pre = 0.0, sum_E_post = 0.0;

    for (std::size_t i = 0; i < kN; ++i) {
        const double vrc1 = v1y_in[i] - v2y_in[i];
        const double vrc2 = v1z_in[i] - v2z_in[i];
        if (std::sqrt(vrc1 * vrc1 + vrc2 * vrc2) <= 1.0e-6) {
            ++s.collinear_count;
        }

        const double px_pre = v1x_in[i] + v2x_in[i];
        const double py_pre = v1y_in[i] + v2y_in[i];
        const double pz_pre = v1z_in[i] + v2z_in[i];
        const double px_post = v1x_out[i] + v2x_out[i];
        const double py_post = v1y_out[i] + v2y_out[i];
        const double pz_post = v1z_out[i] + v2z_out[i];

        const double dpx = px_post - px_pre;
        const double dpy = py_post - py_pre;
        const double dpz = pz_post - pz_pre;
        const double dp_norm = std::sqrt(dpx * dpx + dpy * dpy + dpz * dpz);

        const double p1_mag = std::sqrt(v1x_in[i] * v1x_in[i] + v1y_in[i] * v1y_in[i] + v1z_in[i] * v1z_in[i]);
        const double p2_mag = std::sqrt(v2x_in[i] * v2x_in[i] + v2y_in[i] * v2y_in[i] + v2z_in[i] * v2z_in[i]);
        const double p_scale = p1_mag + p2_mag;

        s.max_abs_dp = std::max(s.max_abs_dp, dp_norm);
        s.max_rel_dp = std::max(s.max_rel_dp, dp_norm / p_scale);

        const double E_pre = 0.5 * (v1x_in[i] * v1x_in[i] + v1y_in[i] * v1y_in[i] + v1z_in[i] * v1z_in[i] +
                                    v2x_in[i] * v2x_in[i] + v2y_in[i] * v2y_in[i] + v2z_in[i] * v2z_in[i]);
        const double E_post = 0.5 * (v1x_out[i] * v1x_out[i] + v1y_out[i] * v1y_out[i] + v1z_out[i] * v1z_out[i] +
                                     v2x_out[i] * v2x_out[i] + v2y_out[i] * v2y_out[i] + v2z_out[i] * v2z_out[i]);
        const double rel_dE = std::fabs(E_post - E_pre) / E_pre;
        s.max_rel_dE = std::max(s.max_rel_dE, rel_dE);

        sum_px_pre += px_pre;
        sum_py_pre += py_pre;
        sum_pz_pre += pz_pre;
        sum_px_post += px_post;
        sum_py_post += py_post;
        sum_pz_post += pz_post;
        sum_p_mag += p_scale;
        sum_E_pre += E_pre;
        sum_E_post += E_post;
    }

    const double tot_dpx = sum_px_post - sum_px_pre;
    const double tot_dpy = sum_py_post - sum_py_pre;
    const double tot_dpz = sum_pz_post - sum_pz_pre;
    s.total_rel_dp = std::sqrt(tot_dpx * tot_dpx + tot_dpy * tot_dpy + tot_dpz * tot_dpz) / sum_p_mag;
    s.total_rel_dE = std::fabs(sum_E_post - sum_E_pre) / sum_E_pre;
    return s;
}

struct TimingStats {
    double min_us = 0.0;
    double median_us = 0.0;
    double mean_us = 0.0;
    double max_us = 0.0;
};

template <typename Fn>
TimingStats benchmark(Fn&& fn) {
    for (int r = 0; r < kWarmupRounds; ++r) {
        fn();
    }
    std::array<double, kTimedRounds> samples{};
    double sum = 0.0;
    for (int r = 0; r < kTimedRounds; ++r) {
        const auto t0 = std::chrono::steady_clock::now();
        fn();
        const auto t1 = std::chrono::steady_clock::now();
        const double us = std::chrono::duration<double, std::micro>(t1 - t0).count();
        samples[r] = us;
        sum += us;
    }
    std::sort(samples.begin(), samples.end());
    TimingStats ts;
    ts.min_us = samples.front();
    ts.median_us = samples[kTimedRounds / 2];
    ts.mean_us = sum / static_cast<double>(kTimedRounds);
    ts.max_us = samples.back();
    return ts;
}

void print_hash(const char* name, uint64_t h) {
    std::cout << "  FNV1a-64 " << std::left << std::setw(22) << name
              << ": 0x" << std::right << std::hex << std::setfill('0') << std::setw(16) << h
              << std::dec << std::setfill(' ') << "\n";
}

uint64_t combined_hash_6(const std::vector<double>& a, const std::vector<double>& b,
                         const std::vector<double>& c, const std::vector<double>& d,
                         const std::vector<double>& e, const std::vector<double>& f) {
    uint64_t h = 0xcbf29ce484222325ULL;
    h = fnv1a_update(h, a.data(), a.size() * sizeof(double));
    h = fnv1a_update(h, b.data(), b.size() * sizeof(double));
    h = fnv1a_update(h, c.data(), c.size() * sizeof(double));
    h = fnv1a_update(h, d.data(), d.size() * sizeof(double));
    h = fnv1a_update(h, e.data(), e.size() * sizeof(double));
    h = fnv1a_update(h, f.data(), f.size() * sizeof(double));
    return h;
}

}  // namespace

int main(int argc, char** argv) {
    const std::filesystem::path out_dir = (argc > 1) ? std::filesystem::path(argv[1])
                                                     : std::filesystem::path(".");
    std::filesystem::create_directories(out_dir);

    // ------------------------------------------------------------------
    // 1. Generate deterministic inputs
    // ------------------------------------------------------------------
    SplitMix64 rng_scat(0x5350415254415653ULL);  // "SPARTAVS"
    std::vector<double> v1x(kN), v1y(kN), v1z(kN);
    std::vector<double> v2x(kN), v2y(kN), v2z(kN);
    std::vector<double> rf1(kN), rf2(kN);

    for (std::size_t i = 0; i < kN; ++i) {
        v1x[i] = rng_scat.next_range(-1000.0, 1000.0);
        v1y[i] = rng_scat.next_range(-1000.0, 1000.0);
        v1z[i] = rng_scat.next_range(-1000.0, 1000.0);
        v2x[i] = rng_scat.next_range(-1000.0, 1000.0);
        v2y[i] = rng_scat.next_range(-1000.0, 1000.0);
        v2z[i] = rng_scat.next_range(-1000.0, 1000.0);
        rf1[i] = rng_scat.next_open_01();
        rf2[i] = rng_scat.next_open_01();

        // Exercise VSS collinear d <= 1.0e-6 fallback branch on 64 pairs
        if ((i % 1024) == 0) {
            v2y[i] = v1y[i];
            v2z[i] = v1z[i];
            if (std::fabs(v1x[i] - v2x[i]) < 1.0) {
                v2x[i] = v1x[i] + 250.0;
            }
        }
        // Guarantee non-zero relative velocity for every pair
        const double dvx = v1x[i] - v2x[i];
        const double dvy = v1y[i] - v2y[i];
        const double dvz = v1z[i] - v2z[i];
        if (dvx * dvx + dvy * dvy + dvz * dvz < 1.0e-2) {
            v2x[i] += 100.0;
        }
    }

    SplitMix64 rng_push(0x5350415254415055ULL);  // "SPARTAPU"
    std::vector<double> px(kN), py(kN), pz(kN);
    std::vector<double> pvx(kN), pvy(kN), pvz(kN);
    for (std::size_t i = 0; i < kN; ++i) {
        // Uniform in (0, L), velocities in (-500, 500) so dt*|v| < 0.5*L
        px[i] = rng_push.next_range(1.0e-6, kBoxL - 1.0e-6);
        py[i] = rng_push.next_range(1.0e-6, kBoxL - 1.0e-6);
        pz[i] = rng_push.next_range(1.0e-6, kBoxL - 1.0e-6);
        pvx[i] = rng_push.next_range(-500.0, 500.0);
        pvy[i] = rng_push.next_range(-500.0, 500.0);
        pvz[i] = rng_push.next_range(-500.0, 500.0);
    }

    // ------------------------------------------------------------------
    // 2. Allocate outputs and run reference kernels
    // ------------------------------------------------------------------
    std::vector<double> vhs_v1x(kN), vhs_v1y(kN), vhs_v1z(kN);
    std::vector<double> vhs_v2x(kN), vhs_v2y(kN), vhs_v2z(kN);
    scatter_two_body(kN, kAlphaVHS,
                     v1x.data(), v1y.data(), v1z.data(),
                     v2x.data(), v2y.data(), v2z.data(),
                     rf1.data(), rf2.data(),
                     vhs_v1x.data(), vhs_v1y.data(), vhs_v1z.data(),
                     vhs_v2x.data(), vhs_v2y.data(), vhs_v2z.data());

    std::vector<double> vss_v1x(kN), vss_v1y(kN), vss_v1z(kN);
    std::vector<double> vss_v2x(kN), vss_v2y(kN), vss_v2z(kN);
    scatter_two_body(kN, kAlphaVSS,
                     v1x.data(), v1y.data(), v1z.data(),
                     v2x.data(), v2y.data(), v2z.data(),
                     rf1.data(), rf2.data(),
                     vss_v1x.data(), vss_v1y.data(), vss_v1z.data(),
                     vss_v2x.data(), vss_v2y.data(), vss_v2z.data());

    std::vector<double> ref_px(kN), ref_py(kN), ref_pz(kN);
    std::vector<double> ref_pvx(kN), ref_pvy(kN), ref_pvz(kN);
    ballistic_push_specular(kN, kBoxL, kDt,
                            px.data(), py.data(), pz.data(),
                            pvx.data(), pvy.data(), pvz.data(),
                            ref_px.data(), ref_py.data(), ref_pz.data(),
                            ref_pvx.data(), ref_pvy.data(), ref_pvz.data());

    // ------------------------------------------------------------------
    // 3. Conservation & bounds checks
    // ------------------------------------------------------------------
    const auto vhs_cons = check_scatter_conservation(
        v1x, v1y, v1z, v2x, v2y, v2z,
        vhs_v1x, vhs_v1y, vhs_v1z, vhs_v2x, vhs_v2y, vhs_v2z);
    const auto vss_cons = check_scatter_conservation(
        v1x, v1y, v1z, v2x, v2y, v2z,
        vss_v1x, vss_v1y, vss_v1z, vss_v2x, vss_v2y, vss_v2z);

    std::size_t refl_xlo = 0, refl_xhi = 0, refl_ylo = 0, refl_yhi = 0, refl_zlo = 0, refl_zhi = 0;
    std::size_t oob_count = 0;
    double push_max_rel_dE = 0.0;
    for (std::size_t i = 0; i < kN; ++i) {
        if (ref_px[i] < 0.0 || ref_px[i] >= kBoxL ||
            ref_py[i] < 0.0 || ref_py[i] >= kBoxL ||
            ref_pz[i] < 0.0 || ref_pz[i] >= kBoxL) {
            ++oob_count;
        }
        if (px[i] + kDt * pvx[i] < 0.0) ++refl_xlo;
        else if (px[i] + kDt * pvx[i] >= kBoxL) ++refl_xhi;
        if (py[i] + kDt * pvy[i] < 0.0) ++refl_ylo;
        else if (py[i] + kDt * pvy[i] >= kBoxL) ++refl_yhi;
        if (pz[i] + kDt * pvz[i] < 0.0) ++refl_zlo;
        else if (pz[i] + kDt * pvz[i] >= kBoxL) ++refl_zhi;

        const double e_pre = 0.5 * (pvx[i] * pvx[i] + pvy[i] * pvy[i] + pvz[i] * pvz[i]);
        const double e_post = 0.5 * (ref_pvx[i] * ref_pvx[i] + ref_pvy[i] * ref_pvy[i] + ref_pvz[i] * ref_pvz[i]);
        push_max_rel_dE = std::max(push_max_rel_dE, std::fabs(e_post - e_pre) / e_pre);
    }

    constexpr double kTol = 1.0e-13;
    std::cout << std::scientific << std::setprecision(6);
    std::cout << "=== Conservation & Bounds Verification (N=" << kN << ", tol=" << kTol << ") ===\n";
    std::cout << "[VHS alpha=" << std::fixed << std::setprecision(1) << kAlphaVHS
              << std::scientific << std::setprecision(6) << "]\n"
              << "  max_pair_rel_dp  : " << vhs_cons.max_rel_dp << "\n"
              << "  max_pair_abs_dp  : " << vhs_cons.max_abs_dp << "\n"
              << "  max_pair_rel_dE  : " << vhs_cons.max_rel_dE << "\n"
              << "  total_rel_dp     : " << vhs_cons.total_rel_dp << "\n"
              << "  total_rel_dE     : " << vhs_cons.total_rel_dE << "\n"
              << "  collinear_pairs  : " << vhs_cons.collinear_count << "\n";
    std::cout << "[VSS alpha=" << std::fixed << std::setprecision(1) << kAlphaVSS
              << std::scientific << std::setprecision(6) << "]\n"
              << "  max_pair_rel_dp  : " << vss_cons.max_rel_dp << "\n"
              << "  max_pair_abs_dp  : " << vss_cons.max_abs_dp << "\n"
              << "  max_pair_rel_dE  : " << vss_cons.max_rel_dE << "\n"
              << "  total_rel_dp     : " << vss_cons.total_rel_dp << "\n"
              << "  total_rel_dE     : " << vss_cons.total_rel_dE << "\n"
              << "  collinear_pairs  : " << vss_cons.collinear_count << "\n";
    std::cout << "[Ballistic Push L=" << std::fixed << std::setprecision(1) << kBoxL
              << ", dt=" << std::scientific << std::setprecision(1) << kDt
              << std::setprecision(6) << "]\n"
              << "  oob_count        : " << oob_count << "\n"
              << "  max_rel_dE       : " << push_max_rel_dE << "\n"
              << "  reflections      : xlo=" << refl_xlo << " xhi=" << refl_xhi
              << " ylo=" << refl_ylo << " yhi=" << refl_yhi
              << " zlo=" << refl_zlo << " zhi=" << refl_zhi
              << " (total=" << (refl_xlo + refl_xhi + refl_ylo + refl_yhi + refl_zlo + refl_zhi) << ")\n";

    if (vhs_cons.max_rel_dp >= kTol || vhs_cons.max_rel_dE >= kTol ||
        vss_cons.max_rel_dp >= kTol || vss_cons.max_rel_dE >= kTol ||
        oob_count != 0 || push_max_rel_dE >= kTol) {
        std::cerr << "ERROR: conservation or bounds check FAILED!\n";
        return 1;
    }

    // ------------------------------------------------------------------
    // 4. Write binary oracle vectors
    // ------------------------------------------------------------------
    const bool ok =
        write_bin(out_dir / "in_v1x.bin", v1x) &&
        write_bin(out_dir / "in_v1y.bin", v1y) &&
        write_bin(out_dir / "in_v1z.bin", v1z) &&
        write_bin(out_dir / "in_v2x.bin", v2x) &&
        write_bin(out_dir / "in_v2y.bin", v2y) &&
        write_bin(out_dir / "in_v2z.bin", v2z) &&
        write_bin(out_dir / "in_rf1.bin", rf1) &&
        write_bin(out_dir / "in_rf2.bin", rf2) &&
        write_bin(out_dir / "ref_vhs_v1x.bin", vhs_v1x) &&
        write_bin(out_dir / "ref_vhs_v1y.bin", vhs_v1y) &&
        write_bin(out_dir / "ref_vhs_v1z.bin", vhs_v1z) &&
        write_bin(out_dir / "ref_vhs_v2x.bin", vhs_v2x) &&
        write_bin(out_dir / "ref_vhs_v2y.bin", vhs_v2y) &&
        write_bin(out_dir / "ref_vhs_v2z.bin", vhs_v2z) &&
        write_bin(out_dir / "ref_vss_v1x.bin", vss_v1x) &&
        write_bin(out_dir / "ref_vss_v1y.bin", vss_v1y) &&
        write_bin(out_dir / "ref_vss_v1z.bin", vss_v1z) &&
        write_bin(out_dir / "ref_vss_v2x.bin", vss_v2x) &&
        write_bin(out_dir / "ref_vss_v2y.bin", vss_v2y) &&
        write_bin(out_dir / "ref_vss_v2z.bin", vss_v2z) &&
        write_bin(out_dir / "in_push_x.bin", px) &&
        write_bin(out_dir / "in_push_y.bin", py) &&
        write_bin(out_dir / "in_push_z.bin", pz) &&
        write_bin(out_dir / "in_push_vx.bin", pvx) &&
        write_bin(out_dir / "in_push_vy.bin", pvy) &&
        write_bin(out_dir / "in_push_vz.bin", pvz) &&
        write_bin(out_dir / "ref_push_x.bin", ref_px) &&
        write_bin(out_dir / "ref_push_y.bin", ref_py) &&
        write_bin(out_dir / "ref_push_z.bin", ref_pz) &&
        write_bin(out_dir / "ref_push_vx.bin", ref_pvx) &&
        write_bin(out_dir / "ref_push_vy.bin", ref_pvy) &&
        write_bin(out_dir / "ref_push_vz.bin", ref_pvz);
    if (!ok) {
        return 1;
    }

    // ------------------------------------------------------------------
    // 5. FNV-1a 64-bit hashes
    // ------------------------------------------------------------------
    std::cout << "\n=== FNV-1a 64-bit Hashes ===\n";
    print_hash("vhs_scatter_combined", combined_hash_6(vhs_v1x, vhs_v1y, vhs_v1z, vhs_v2x, vhs_v2y, vhs_v2z));
    print_hash("ref_vhs_v1x", fnv1a_f64_vec(vhs_v1x));
    print_hash("ref_vhs_v1y", fnv1a_f64_vec(vhs_v1y));
    print_hash("ref_vhs_v1z", fnv1a_f64_vec(vhs_v1z));
    print_hash("ref_vhs_v2x", fnv1a_f64_vec(vhs_v2x));
    print_hash("ref_vhs_v2y", fnv1a_f64_vec(vhs_v2y));
    print_hash("ref_vhs_v2z", fnv1a_f64_vec(vhs_v2z));

    print_hash("vss_scatter_combined", combined_hash_6(vss_v1x, vss_v1y, vss_v1z, vss_v2x, vss_v2y, vss_v2z));
    print_hash("ref_vss_v1x", fnv1a_f64_vec(vss_v1x));
    print_hash("ref_vss_v1y", fnv1a_f64_vec(vss_v1y));
    print_hash("ref_vss_v1z", fnv1a_f64_vec(vss_v1z));
    print_hash("ref_vss_v2x", fnv1a_f64_vec(vss_v2x));
    print_hash("ref_vss_v2y", fnv1a_f64_vec(vss_v2y));
    print_hash("ref_vss_v2z", fnv1a_f64_vec(vss_v2z));

    print_hash("push_combined", combined_hash_6(ref_px, ref_py, ref_pz, ref_pvx, ref_pvy, ref_pvz));
    print_hash("ref_push_x", fnv1a_f64_vec(ref_px));
    print_hash("ref_push_y", fnv1a_f64_vec(ref_py));
    print_hash("ref_push_z", fnv1a_f64_vec(ref_pz));
    print_hash("ref_push_vx", fnv1a_f64_vec(ref_pvx));
    print_hash("ref_push_vy", fnv1a_f64_vec(ref_pvy));
    print_hash("ref_push_vz", fnv1a_f64_vec(ref_pvz));

    // ------------------------------------------------------------------
    // 6. Pinned CPU-0 shipped baseline timings (25 rounds, 3 warmup)
    // ------------------------------------------------------------------
    std::vector<double> t_a(kN), t_b(kN), t_c(kN), t_d(kN), t_e(kN), t_f(kN);

    const auto vhs_ts = benchmark([&]() {
        scatter_two_body(kN, kAlphaVHS,
                         v1x.data(), v1y.data(), v1z.data(),
                         v2x.data(), v2y.data(), v2z.data(),
                         rf1.data(), rf2.data(),
                         t_a.data(), t_b.data(), t_c.data(),
                         t_d.data(), t_e.data(), t_f.data());
        do_not_optimize(t_a[kN - 1] + t_f[0]);
    });
    if (combined_hash_6(t_a, t_b, t_c, t_d, t_e, t_f) !=
        combined_hash_6(vhs_v1x, vhs_v1y, vhs_v1z, vhs_v2x, vhs_v2y, vhs_v2z)) {
        std::cerr << "ERROR: VHS timed output mismatch!\n";
        return 1;
    }

    const auto vss_ts = benchmark([&]() {
        scatter_two_body(kN, kAlphaVSS,
                         v1x.data(), v1y.data(), v1z.data(),
                         v2x.data(), v2y.data(), v2z.data(),
                         rf1.data(), rf2.data(),
                         t_a.data(), t_b.data(), t_c.data(),
                         t_d.data(), t_e.data(), t_f.data());
        do_not_optimize(t_a[kN - 1] + t_f[0]);
    });
    if (combined_hash_6(t_a, t_b, t_c, t_d, t_e, t_f) !=
        combined_hash_6(vss_v1x, vss_v1y, vss_v1z, vss_v2x, vss_v2y, vss_v2z)) {
        std::cerr << "ERROR: VSS timed output mismatch!\n";
        return 1;
    }

    const auto push_ts = benchmark([&]() {
        ballistic_push_specular(kN, kBoxL, kDt,
                                px.data(), py.data(), pz.data(),
                                pvx.data(), pvy.data(), pvz.data(),
                                t_a.data(), t_b.data(), t_c.data(),
                                t_d.data(), t_e.data(), t_f.data());
        do_not_optimize(t_a[kN - 1] + t_f[0]);
    });
    if (combined_hash_6(t_a, t_b, t_c, t_d, t_e, t_f) !=
        combined_hash_6(ref_px, ref_py, ref_pz, ref_pvx, ref_pvy, ref_pvz)) {
        std::cerr << "ERROR: Push timed output mismatch!\n";
        return 1;
    }

    auto print_ts = [](const char* name, const TimingStats& ts) {
        const double ns_per_elem = (ts.median_us * 1000.0) / static_cast<double>(kN);
        std::cout << std::fixed << std::setprecision(2)
                  << "  " << std::left << std::setw(18) << name
                  << " median=" << std::right << std::setw(8) << ts.median_us << " us"
                  << "  min=" << std::setw(8) << ts.min_us << " us"
                  << "  mean=" << std::setw(8) << ts.mean_us << " us"
                  << "  max=" << std::setw(8) << ts.max_us << " us"
                  << "  (" << ns_per_elem << " ns/elem)\n";
    };

    std::cout << "\n=== Pinned CPU-0 Baseline Timings (warmup=" << kWarmupRounds
              << ", rounds=" << kTimedRounds << ", N=" << kN << ") ===\n";
    print_ts("vhs_scatter", vhs_ts);
    print_ts("vss_scatter", vss_ts);
    print_ts("ballistic_push", push_ts);

    return 0;
}
