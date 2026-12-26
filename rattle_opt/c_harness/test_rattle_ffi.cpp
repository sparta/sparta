// SPDX-License-Identifier: GPL-2.0-only
/*
 * LOCAL-PRIVATE-ORACLE-ONLY direct C++ FFI parity & pinned CPU-0 benchmark
 * harness for libsparta_rattle.so:
 *   1) sparta_rattle_vhs_scatter_f64_{base,opt}
 *   2) sparta_rattle_ballistic_push_f64_{base,opt}
 *
 * Effective license: GPL-2.0-only (local-private-oracle-only).
 * Do NOT push rattle-opt or distribute combined with Apache-2.0 @rattle.
 * Do NOT copy code, specs, constants, or test vectors into $RATTLE_DSP or Zokkos.
 */

#include "sparta_rattle.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <numeric>
#include <string>
#include <vector>

#if defined(__linux__)
#include <sched.h>
#endif

namespace {

constexpr double kBoxL = 1.0;
constexpr double kDt = 1.0e-3;
constexpr double kConservationTol = 1.0e-13;

template <typename T>
std::vector<T> load_bin(const std::string& path) {
  std::ifstream f(path, std::ios::binary | std::ios::ate);
  if (!f) {
    std::fprintf(stderr, "ERROR: failed to open %s\n", path.c_str());
    std::exit(1);
  }
  const std::streamoff raw_sz = f.tellg();
  if (raw_sz < 0 || (static_cast<std::size_t>(raw_sz) % sizeof(T)) != 0) {
    std::fprintf(stderr, "ERROR: invalid size in %s\n", path.c_str());
    std::exit(1);
  }
  const std::size_t sz = static_cast<std::size_t>(raw_sz);
  f.seekg(0);
  std::vector<T> v(sz / sizeof(T));
  if (sz > 0) {
    f.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(sz));
    if (!f) {
      std::fprintf(stderr, "ERROR: failed to read %s\n", path.c_str());
      std::exit(1);
    }
  }
  return v;
}

std::uint64_t fnv1a_update(std::uint64_t h, const void* data, std::size_t nbytes) {
  const auto* p = static_cast<const std::uint8_t*>(data);
  for (std::size_t i = 0; i < nbytes; ++i) {
    h ^= static_cast<std::uint64_t>(p[i]);
    h *= 0x100000001b3ULL;
  }
  return h;
}

std::uint64_t combined_hash_6(const std::vector<double>& a, const std::vector<double>& b,
                              const std::vector<double>& c, const std::vector<double>& d,
                              const std::vector<double>& e, const std::vector<double>& f) {
  std::uint64_t h = 0xcbf29ce484222325ULL;
  h = fnv1a_update(h, a.data(), a.size() * sizeof(double));
  h = fnv1a_update(h, b.data(), b.size() * sizeof(double));
  h = fnv1a_update(h, c.data(), c.size() * sizeof(double));
  h = fnv1a_update(h, d.data(), d.size() * sizeof(double));
  h = fnv1a_update(h, e.data(), e.size() * sizeof(double));
  h = fnv1a_update(h, f.data(), f.size() * sizeof(double));
  return h;
}

std::uint64_t ulp_diff_f64(double a, double b) {
  if (std::isnan(a) && std::isnan(b)) return 0;
  if (std::isnan(a) || std::isnan(b)) return UINT64_MAX;
  std::uint64_t ua = 0;
  std::uint64_t ub = 0;
  std::memcpy(&ua, &a, sizeof(ua));
  std::memcpy(&ub, &b, sizeof(ub));
  if (ua == ub) return 0;
  const std::uint64_t oa = (ua & (1ULL << 63)) ? (~ua) : (ua | (1ULL << 63));
  const std::uint64_t ob = (ub & (1ULL << 63)) ? (~ub) : (ub | (1ULL << 63));
  return (oa >= ob) ? (oa - ob) : (ob - oa);
}

struct DiffStats {
  std::uint64_t max_ulp = 0;
  double max_abs = 0.0;
  double max_rel = 0.0;
  std::size_t bit_mismatches = 0;
  std::size_t non_finite = 0;
};

DiffStats compare_f64_vec(const std::vector<double>& a,
                          const std::vector<double>& b) {
  DiffStats s;
  const std::size_t n = std::min(a.size(), b.size());
  if (a.size() != b.size()) {
    s.bit_mismatches = (a.size() > b.size()) ? (a.size() - b.size()) : (b.size() - a.size());
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isfinite(a[i]) || !std::isfinite(b[i])) {
      ++s.non_finite;
      ++s.bit_mismatches;
      s.max_ulp = UINT64_MAX;
      continue;
    }
    std::uint64_t ua = 0;
    std::uint64_t ub = 0;
    std::memcpy(&ua, &a[i], sizeof(ua));
    std::memcpy(&ub, &b[i], sizeof(ub));
    if (ua != ub) {
      ++s.bit_mismatches;
      s.max_ulp = std::max(s.max_ulp, ulp_diff_f64(a[i], b[i]));
      const double abs_d = std::fabs(a[i] - b[i]);
      const double denom = std::max(std::fabs(b[i]), 1.0);
      s.max_abs = std::max(s.max_abs, abs_d);
      s.max_rel = std::max(s.max_rel, abs_d / denom);
    }
  }
  return s;
}

DiffStats merge_stats(DiffStats a, const DiffStats& b) {
  a.max_ulp = std::max(a.max_ulp, b.max_ulp);
  a.max_abs = std::max(a.max_abs, b.max_abs);
  a.max_rel = std::max(a.max_rel, b.max_rel);
  a.bit_mismatches += b.bit_mismatches;
  a.non_finite += b.non_finite;
  return a;
}

DiffStats merge6(const DiffStats& a, const DiffStats& b, const DiffStats& c,
                 const DiffStats& d, const DiffStats& e, const DiffStats& f) {
  return merge_stats(merge_stats(merge_stats(a, b), c),
                     merge_stats(merge_stats(d, e), f));
}

struct ScatterConservation {
  double max_rel_dp = 0.0;
  double max_rel_dE = 0.0;
};

ScatterConservation check_scatter_conservation(
    const std::vector<double>& v1x_in, const std::vector<double>& v1y_in, const std::vector<double>& v1z_in,
    const std::vector<double>& v2x_in, const std::vector<double>& v2y_in, const std::vector<double>& v2z_in,
    const std::vector<double>& v1x_out, const std::vector<double>& v1y_out, const std::vector<double>& v1z_out,
    const std::vector<double>& v2x_out, const std::vector<double>& v2y_out, const std::vector<double>& v2z_out) {
  ScatterConservation c;
  const std::size_t n = v1x_in.size();
  for (std::size_t i = 0; i < n; ++i) {
    const double dpx = (v1x_out[i] + v2x_out[i]) - (v1x_in[i] + v2x_in[i]);
    const double dpy = (v1y_out[i] + v2y_out[i]) - (v1y_in[i] + v2y_in[i]);
    const double dpz = (v1z_out[i] + v2z_out[i]) - (v1z_in[i] + v2z_in[i]);
    const double dp_norm = std::sqrt(dpx * dpx + dpy * dpy + dpz * dpz);
    const double p1_mag = std::sqrt(v1x_in[i] * v1x_in[i] + v1y_in[i] * v1y_in[i] + v1z_in[i] * v1z_in[i]);
    const double p2_mag = std::sqrt(v2x_in[i] * v2x_in[i] + v2y_in[i] * v2y_in[i] + v2z_in[i] * v2z_in[i]);
    c.max_rel_dp = std::max(c.max_rel_dp, dp_norm / (p1_mag + p2_mag));

    const double e_pre = 0.5 * (v1x_in[i] * v1x_in[i] + v1y_in[i] * v1y_in[i] + v1z_in[i] * v1z_in[i] +
                                v2x_in[i] * v2x_in[i] + v2y_in[i] * v2y_in[i] + v2z_in[i] * v2z_in[i]);
    const double e_post = 0.5 * (v1x_out[i] * v1x_out[i] + v1y_out[i] * v1y_out[i] + v1z_out[i] * v1z_out[i] +
                                 v2x_out[i] * v2x_out[i] + v2y_out[i] * v2y_out[i] + v2z_out[i] * v2z_out[i]);
    c.max_rel_dE = std::max(c.max_rel_dE, std::fabs(e_post - e_pre) / e_pre);
  }
  return c;
}

void pin_cpu0() {
#if defined(__linux__)
  cpu_set_t set;
  CPU_ZERO(&set);
  CPU_SET(0, &set);
  if (sched_setaffinity(0, sizeof(set), &set) != 0) {
    std::fprintf(stderr, "WARN: sched_setaffinity(CPU 0) failed; run under taskset -c 0\n");
  }
#endif
}

inline void do_not_optimize_ptr(const void* p) {
  asm volatile("" : : "r"(p) : "memory");
}

inline void clobber_memory() {
  asm volatile("" : : : "memory");
}

struct TimingStats {
  double min_us = 0.0;
  double med_us = 0.0;
  double mean_us = 0.0;
  double max_us = 0.0;
};

template <typename KernelFn>
TimingStats benchmark_us(KernelFn&& fn, int warmup, int rounds) {
  for (int r = 0; r < warmup; ++r) {
    clobber_memory();
    fn();
  }
  std::vector<double> samples_ns;
  samples_ns.reserve(static_cast<std::size_t>(rounds));
  for (int r = 0; r < rounds; ++r) {
    clobber_memory();
    const auto t0 = std::chrono::steady_clock::now();
    fn();
    const auto t1 = std::chrono::steady_clock::now();
    samples_ns.push_back(
        std::chrono::duration<double, std::nano>(t1 - t0).count());
  }
  std::sort(samples_ns.begin(), samples_ns.end());
  const double sum = std::accumulate(samples_ns.begin(), samples_ns.end(), 0.0);
  const std::size_t n = samples_ns.size();
  const double med = (n % 2 == 1)
      ? samples_ns[n / 2]
      : 0.5 * (samples_ns[n / 2 - 1] + samples_ns[n / 2]);
  return TimingStats{
      samples_ns.front() / 1000.0,
      med / 1000.0,
      (sum / static_cast<double>(n)) / 1000.0,
      samples_ns.back() / 1000.0,
  };
}

void print_timing(const char* label, const TimingStats& ts, std::size_t n) {
  std::printf("BENCH  %-30s : min=%8.2f  med=%8.2f  mean=%8.2f  max=%8.2f us  (%6.2f ns/elem)\n",
              label, ts.min_us, ts.med_us, ts.mean_us, ts.max_us,
              (ts.med_us * 1000.0) / static_cast<double>(n));
}

void print_diff(const char* label, const DiffStats& s) {
  std::printf("DIFF   %-30s : bit_mm=%zu  non_finite=%zu  max_ulp=%llu  max_abs=%.3e  max_rel=%.3e\n",
              label, s.bit_mismatches, s.non_finite,
              static_cast<unsigned long long>(s.max_ulp), s.max_abs, s.max_rel);
}

}  // namespace

int main(int argc, char** argv) {
  std::string oracle_dir = "oracle";
  int warmup = 3;
  int rounds = 25;
  std::uint64_t max_allowed_ulp = 0;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--oracle-dir") == 0 && i + 1 < argc) {
      oracle_dir = argv[++i];
    } else if (std::strcmp(argv[i], "--warmup") == 0 && i + 1 < argc) {
      warmup = std::max(0, std::atoi(argv[++i]));
    } else if (std::strcmp(argv[i], "--rounds") == 0 && i + 1 < argc) {
      rounds = std::max(1, std::atoi(argv[++i]));
    } else if (std::strcmp(argv[i], "--max-ulp") == 0 && i + 1 < argc) {
      max_allowed_ulp = static_cast<std::uint64_t>(std::strtoull(argv[++i], nullptr, 10));
    } else {
      std::fprintf(stderr, "Usage: %s [--oracle-dir DIR] [--warmup W] [--rounds R] [--max-ulp U]\n", argv[0]);
      return 2;
    }
  }

  pin_cpu0();

  // --- Load VHS scatter oracle vectors ---
  const auto in_v1x = load_bin<double>(oracle_dir + "/in_v1x.bin");
  const auto in_v1y = load_bin<double>(oracle_dir + "/in_v1y.bin");
  const auto in_v1z = load_bin<double>(oracle_dir + "/in_v1z.bin");
  const auto in_v2x = load_bin<double>(oracle_dir + "/in_v2x.bin");
  const auto in_v2y = load_bin<double>(oracle_dir + "/in_v2y.bin");
  const auto in_v2z = load_bin<double>(oracle_dir + "/in_v2z.bin");
  const auto in_rf1 = load_bin<double>(oracle_dir + "/in_rf1.bin");
  const auto in_rf2 = load_bin<double>(oracle_dir + "/in_rf2.bin");
  const auto ref_vhs_v1x = load_bin<double>(oracle_dir + "/ref_vhs_v1x.bin");
  const auto ref_vhs_v1y = load_bin<double>(oracle_dir + "/ref_vhs_v1y.bin");
  const auto ref_vhs_v1z = load_bin<double>(oracle_dir + "/ref_vhs_v1z.bin");
  const auto ref_vhs_v2x = load_bin<double>(oracle_dir + "/ref_vhs_v2x.bin");
  const auto ref_vhs_v2y = load_bin<double>(oracle_dir + "/ref_vhs_v2y.bin");
  const auto ref_vhs_v2z = load_bin<double>(oracle_dir + "/ref_vhs_v2z.bin");
  const std::size_t n_vhs = in_v1x.size();
  if (n_vhs == 0 || in_v1y.size() != n_vhs || in_v1z.size() != n_vhs ||
      in_v2x.size() != n_vhs || in_v2y.size() != n_vhs || in_v2z.size() != n_vhs ||
      in_rf1.size() != n_vhs || in_rf2.size() != n_vhs ||
      ref_vhs_v1x.size() != n_vhs || ref_vhs_v1y.size() != n_vhs || ref_vhs_v1z.size() != n_vhs ||
      ref_vhs_v2x.size() != n_vhs || ref_vhs_v2y.size() != n_vhs || ref_vhs_v2z.size() != n_vhs) {
    std::fprintf(stderr, "ERROR: VHS scatter vector length mismatch\n");
    return 1;
  }

  // --- Load ballistic push oracle vectors ---
  const auto in_px = load_bin<double>(oracle_dir + "/in_push_x.bin");
  const auto in_py = load_bin<double>(oracle_dir + "/in_push_y.bin");
  const auto in_pz = load_bin<double>(oracle_dir + "/in_push_z.bin");
  const auto in_pvx = load_bin<double>(oracle_dir + "/in_push_vx.bin");
  const auto in_pvy = load_bin<double>(oracle_dir + "/in_push_vy.bin");
  const auto in_pvz = load_bin<double>(oracle_dir + "/in_push_vz.bin");
  const auto ref_px = load_bin<double>(oracle_dir + "/ref_push_x.bin");
  const auto ref_py = load_bin<double>(oracle_dir + "/ref_push_y.bin");
  const auto ref_pz = load_bin<double>(oracle_dir + "/ref_push_z.bin");
  const auto ref_pvx = load_bin<double>(oracle_dir + "/ref_push_vx.bin");
  const auto ref_pvy = load_bin<double>(oracle_dir + "/ref_push_vy.bin");
  const auto ref_pvz = load_bin<double>(oracle_dir + "/ref_push_vz.bin");
  const std::size_t n_push = in_px.size();
  if (n_push == 0 || in_py.size() != n_push || in_pz.size() != n_push ||
      in_pvx.size() != n_push || in_pvy.size() != n_push || in_pvz.size() != n_push ||
      ref_px.size() != n_push || ref_py.size() != n_push || ref_pz.size() != n_push ||
      ref_pvx.size() != n_push || ref_pvy.size() != n_push || ref_pvz.size() != n_push) {
    std::fprintf(stderr, "ERROR: ballistic push vector length mismatch\n");
    return 1;
  }

  int fails = 0;
  auto check = [&](const char* name, bool ok) {
    std::printf("PARITY %-30s : %s\n", name, ok ? "PASS" : "FAIL");
    if (!ok) ++fails;
  };

  // --- 1. VHS scatter parity & conservation ---
  std::vector<double> bv1x(n_vhs), bv1y(n_vhs), bv1z(n_vhs);
  std::vector<double> bv2x(n_vhs), bv2y(n_vhs), bv2z(n_vhs);
  std::vector<double> ov1x(n_vhs), ov1y(n_vhs), ov1z(n_vhs);
  std::vector<double> ov2x(n_vhs), ov2y(n_vhs), ov2z(n_vhs);

  sparta_rattle_vhs_scatter_f64_base(
      in_v1x.data(), n_vhs, in_v1y.data(), n_vhs, in_v1z.data(), n_vhs,
      in_v2x.data(), n_vhs, in_v2y.data(), n_vhs, in_v2z.data(), n_vhs,
      in_rf1.data(), n_vhs, in_rf2.data(), n_vhs,
      bv1x.data(), n_vhs, bv1y.data(), n_vhs, bv1z.data(), n_vhs,
      bv2x.data(), n_vhs, bv2y.data(), n_vhs, bv2z.data(), n_vhs);
  sparta_rattle_vhs_scatter_f64_opt(
      in_v1x.data(), n_vhs, in_v1y.data(), n_vhs, in_v1z.data(), n_vhs,
      in_v2x.data(), n_vhs, in_v2y.data(), n_vhs, in_v2z.data(), n_vhs,
      in_rf1.data(), n_vhs, in_rf2.data(), n_vhs,
      ov1x.data(), n_vhs, ov1y.data(), n_vhs, ov1z.data(), n_vhs,
      ov2x.data(), n_vhs, ov2y.data(), n_vhs, ov2z.data(), n_vhs);

  const DiffStats vhs_bo = merge6(
      compare_f64_vec(bv1x, ov1x), compare_f64_vec(bv1y, ov1y), compare_f64_vec(bv1z, ov1z),
      compare_f64_vec(bv2x, ov2x), compare_f64_vec(bv2y, ov2y), compare_f64_vec(bv2z, ov2z));
  const DiffStats vhs_br = merge6(
      compare_f64_vec(bv1x, ref_vhs_v1x), compare_f64_vec(bv1y, ref_vhs_v1y), compare_f64_vec(bv1z, ref_vhs_v1z),
      compare_f64_vec(bv2x, ref_vhs_v2x), compare_f64_vec(bv2y, ref_vhs_v2y), compare_f64_vec(bv2z, ref_vhs_v2z));
  const DiffStats vhs_or = merge6(
      compare_f64_vec(ov1x, ref_vhs_v1x), compare_f64_vec(ov1y, ref_vhs_v1y), compare_f64_vec(ov1z, ref_vhs_v1z),
      compare_f64_vec(ov2x, ref_vhs_v2x), compare_f64_vec(ov2y, ref_vhs_v2y), compare_f64_vec(ov2z, ref_vhs_v2z));

  print_diff("vhs_scatter base==opt", vhs_bo);
  print_diff("vhs_scatter base vs ref", vhs_br);
  print_diff("vhs_scatter opt vs ref", vhs_or);

  const auto vhs_cons = check_scatter_conservation(
      in_v1x, in_v1y, in_v1z, in_v2x, in_v2y, in_v2z,
      ov1x, ov1y, ov1z, ov2x, ov2y, ov2z);
  std::printf("CONS   vhs_scatter opt                : max_rel_dp=%.3e  max_rel_dE=%.3e (tol=%.1e)\n",
              vhs_cons.max_rel_dp, vhs_cons.max_rel_dE, kConservationTol);
  std::printf("HASH   vhs_scatter opt combined       : 0x%016llx\n",
              static_cast<unsigned long long>(combined_hash_6(ov1x, ov1y, ov1z, ov2x, ov2y, ov2z)));

  check("vhs_scatter base==opt (0 ULP)", vhs_bo.bit_mismatches == 0);
  check("vhs_scatter base vs ref", vhs_br.non_finite == 0 && vhs_br.max_ulp <= max_allowed_ulp);
  check("vhs_scatter opt vs ref", vhs_or.non_finite == 0 && vhs_or.max_ulp <= max_allowed_ulp);
  check("vhs_scatter conservation", vhs_cons.max_rel_dp < kConservationTol &&
                                    vhs_cons.max_rel_dE < kConservationTol);

  // --- 2. Ballistic push parity & bounds/energy checks ---
  std::vector<double> bpx(n_push), bpy(n_push), bpz(n_push);
  std::vector<double> bpvx(n_push), bpvy(n_push), bpvz(n_push);
  std::vector<double> opx(n_push), opy(n_push), opz(n_push);
  std::vector<double> opvx(n_push), opvy(n_push), opvz(n_push);

  sparta_rattle_ballistic_push_f64_base(
      in_px.data(), n_push, in_py.data(), n_push, in_pz.data(), n_push,
      in_pvx.data(), n_push, in_pvy.data(), n_push, in_pvz.data(), n_push,
      bpx.data(), n_push, bpy.data(), n_push, bpz.data(), n_push,
      bpvx.data(), n_push, bpvy.data(), n_push, bpvz.data(), n_push,
      kBoxL, kDt);
  sparta_rattle_ballistic_push_f64_opt(
      in_px.data(), n_push, in_py.data(), n_push, in_pz.data(), n_push,
      in_pvx.data(), n_push, in_pvy.data(), n_push, in_pvz.data(), n_push,
      opx.data(), n_push, opy.data(), n_push, opz.data(), n_push,
      opvx.data(), n_push, opvy.data(), n_push, opvz.data(), n_push,
      kBoxL, kDt);

  const DiffStats push_bo = merge6(
      compare_f64_vec(bpx, opx), compare_f64_vec(bpy, opy), compare_f64_vec(bpz, opz),
      compare_f64_vec(bpvx, opvx), compare_f64_vec(bpvy, opvy), compare_f64_vec(bpvz, opvz));
  const DiffStats push_br = merge6(
      compare_f64_vec(bpx, ref_px), compare_f64_vec(bpy, ref_py), compare_f64_vec(bpz, ref_pz),
      compare_f64_vec(bpvx, ref_pvx), compare_f64_vec(bpvy, ref_pvy), compare_f64_vec(bpvz, ref_pvz));
  const DiffStats push_or = merge6(
      compare_f64_vec(opx, ref_px), compare_f64_vec(opy, ref_py), compare_f64_vec(opz, ref_pz),
      compare_f64_vec(opvx, ref_pvx), compare_f64_vec(opvy, ref_pvy), compare_f64_vec(opvz, ref_pvz));

  print_diff("ballistic_push base==opt", push_bo);
  print_diff("ballistic_push base vs ref", push_br);
  print_diff("ballistic_push opt vs ref", push_or);

  std::size_t oob = 0;
  double push_max_rel_dE = 0.0;
  for (std::size_t i = 0; i < n_push; ++i) {
    if (opx[i] < 0.0 || opx[i] >= kBoxL ||
        opy[i] < 0.0 || opy[i] >= kBoxL ||
        opz[i] < 0.0 || opz[i] >= kBoxL) {
      ++oob;
    }
    const double e_pre = 0.5 * (in_pvx[i] * in_pvx[i] + in_pvy[i] * in_pvy[i] + in_pvz[i] * in_pvz[i]);
    const double e_post = 0.5 * (opvx[i] * opvx[i] + opvy[i] * opvy[i] + opvz[i] * opvz[i]);
    push_max_rel_dE = std::max(push_max_rel_dE, std::fabs(e_post - e_pre) / e_pre);
  }
  std::printf("BOUNDS ballistic_push opt             : oob=%zu  max_rel_dE=%.3e (tol=%.1e)\n",
              oob, push_max_rel_dE, kConservationTol);
  std::printf("HASH   ballistic_push opt combined    : 0x%016llx\n",
              static_cast<unsigned long long>(combined_hash_6(opx, opy, opz, opvx, opvy, opvz)));

  check("ballistic_push base==opt (0 ULP)", push_bo.bit_mismatches == 0);
  check("ballistic_push base vs ref", push_br.non_finite == 0 && push_br.max_ulp <= max_allowed_ulp);
  check("ballistic_push opt vs ref", push_or.non_finite == 0 && push_or.max_ulp <= max_allowed_ulp);
  check("ballistic_push bounds & energy", oob == 0 && push_max_rel_dE < kConservationTol);

  // --- 3. Pinned CPU-0 benchmarks ---
  std::printf("\n=== Pinned CPU-0 Benchmarks (warmup=%d, rounds=%d) ===\n", warmup, rounds);

  const auto vhs_base_ts = benchmark_us(
      [&]() {
        sparta_rattle_vhs_scatter_f64_base(
            in_v1x.data(), n_vhs, in_v1y.data(), n_vhs, in_v1z.data(), n_vhs,
            in_v2x.data(), n_vhs, in_v2y.data(), n_vhs, in_v2z.data(), n_vhs,
            in_rf1.data(), n_vhs, in_rf2.data(), n_vhs,
            bv1x.data(), n_vhs, bv1y.data(), n_vhs, bv1z.data(), n_vhs,
            bv2x.data(), n_vhs, bv2y.data(), n_vhs, bv2z.data(), n_vhs);
        do_not_optimize_ptr(bv1x.data());
        do_not_optimize_ptr(bv2z.data());
      },
      warmup, rounds);
  const auto vhs_opt_ts = benchmark_us(
      [&]() {
        sparta_rattle_vhs_scatter_f64_opt(
            in_v1x.data(), n_vhs, in_v1y.data(), n_vhs, in_v1z.data(), n_vhs,
            in_v2x.data(), n_vhs, in_v2y.data(), n_vhs, in_v2z.data(), n_vhs,
            in_rf1.data(), n_vhs, in_rf2.data(), n_vhs,
            ov1x.data(), n_vhs, ov1y.data(), n_vhs, ov1z.data(), n_vhs,
            ov2x.data(), n_vhs, ov2y.data(), n_vhs, ov2z.data(), n_vhs);
        do_not_optimize_ptr(ov1x.data());
        do_not_optimize_ptr(ov2z.data());
      },
      warmup, rounds);

  const auto push_base_ts = benchmark_us(
      [&]() {
        sparta_rattle_ballistic_push_f64_base(
            in_px.data(), n_push, in_py.data(), n_push, in_pz.data(), n_push,
            in_pvx.data(), n_push, in_pvy.data(), n_push, in_pvz.data(), n_push,
            bpx.data(), n_push, bpy.data(), n_push, bpz.data(), n_push,
            bpvx.data(), n_push, bpvy.data(), n_push, bpvz.data(), n_push,
            kBoxL, kDt);
        do_not_optimize_ptr(bpx.data());
        do_not_optimize_ptr(bpvz.data());
      },
      warmup, rounds);
  const auto push_opt_ts = benchmark_us(
      [&]() {
        sparta_rattle_ballistic_push_f64_opt(
            in_px.data(), n_push, in_py.data(), n_push, in_pz.data(), n_push,
            in_pvx.data(), n_push, in_pvy.data(), n_push, in_pvz.data(), n_push,
            opx.data(), n_push, opy.data(), n_push, opz.data(), n_push,
            opvx.data(), n_push, opvy.data(), n_push, opvz.data(), n_push,
            kBoxL, kDt);
        do_not_optimize_ptr(opx.data());
        do_not_optimize_ptr(opvz.data());
      },
      warmup, rounds);

  print_timing("vhs_scatter_f64_base", vhs_base_ts, n_vhs);
  print_timing("vhs_scatter_f64_opt", vhs_opt_ts, n_vhs);
  std::printf("SPEED  vhs_scatter_f64 base/opt       : %.3fx\n",
              vhs_opt_ts.med_us > 0.0 ? (vhs_base_ts.med_us / vhs_opt_ts.med_us) : 0.0);

  print_timing("ballistic_push_f64_base", push_base_ts, n_push);
  print_timing("ballistic_push_f64_opt", push_opt_ts, n_push);
  std::printf("SPEED  ballistic_push_f64 base/opt    : %.3fx\n",
              push_opt_ts.med_us > 0.0 ? (push_base_ts.med_us / push_opt_ts.med_us) : 0.0);

  std::printf("\nSUMMARY: %s (%d failures)\n", fails == 0 ? "PASS" : "FAIL", fails);
  return fails == 0 ? 0 : 1;
}
