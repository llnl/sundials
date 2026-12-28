// SPDX-License-Identifier: BSD-3-Clause
// Direct C++ FFI parity & pinned CPU-0 benchmark harness for libsundials_rattle.so

#include "sundials_rattle.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

#ifdef __linux__
#include <sched.h>
#endif

namespace {

void pin_cpu0() {
#ifdef __linux__
  cpu_set_t cpuset;
  CPU_ZERO(&cpuset);
  CPU_SET(0, &cpuset);
  if (sched_setaffinity(0, sizeof(cpuset), &cpuset) != 0) {
    std::fprintf(stderr, "WARNING: sched_setaffinity(CPU0) failed\n");
  }
#endif
}

template <typename T>
std::vector<T> load_bin(const std::string& path) {
  std::ifstream f(path, std::ios::binary | std::ios::ate);
  if (!f) {
    std::fprintf(stderr, "Failed to open %s\n", path.c_str());
    std::exit(1);
  }
  const std::streamoff pos = f.tellg();
  if (pos < 0) {
    std::fprintf(stderr, "Failed to stat %s\n", path.c_str());
    std::exit(1);
  }
  const size_t sz = static_cast<size_t>(pos);
  if (sz % sizeof(T) != 0) {
    std::fprintf(stderr, "File %s size %zu not a multiple of %zu\n",
                 path.c_str(), sz, sizeof(T));
    std::exit(1);
  }
  f.seekg(0);
  std::vector<T> v(sz / sizeof(T));
  if (sz > 0 && !f.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(sz))) {
    std::fprintf(stderr, "Failed to read %s\n", path.c_str());
    std::exit(1);
  }
  return v;
}

uint64_t f64_bits(double v) {
  uint64_t u = 0;
  std::memcpy(&u, &v, sizeof(u));
  return u;
}

double rel_err(double got, double expected) {
  const double diff = std::fabs(got - expected);
  const double denom = std::fabs(expected);
  if (denom == 0.0) return diff;
  return diff / denom;
}

struct FpStats {
  size_t bit_diffs;
  double max_abs;
};

FpStats compare_f64(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() != b.size()) {
    return {std::max(a.size(), b.size()), INFINITY};
  }
  size_t diffs = 0;
  double max_abs = 0.0;
  for (size_t i = 0; i < a.size(); ++i) {
    if (f64_bits(a[i]) != f64_bits(b[i])) ++diffs;
    const double d = std::fabs(a[i] - b[i]);
    if (d > max_abs || std::isnan(d)) max_abs = d;
  }
  return {diffs, max_abs};
}

template <typename Fn>
double bench_median_ns_per_elem(Fn&& fn, size_t n, int warmup, int rounds) {
  for (int w = 0; w < warmup; ++w) fn();
  std::vector<double> t;
  t.reserve(static_cast<size_t>(rounds));
  for (int r = 0; r < rounds; ++r) {
    const auto t0 = std::chrono::steady_clock::now();
    fn();
    const auto t1 = std::chrono::steady_clock::now();
    t.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count() / static_cast<double>(n));
  }
  std::sort(t.begin(), t.end());
  return t[t.size() / 2];
}

void require_size(const char* name, size_t got, size_t expected) {
  if (got != expected) {
    std::fprintf(stderr, "Size mismatch for %s: got %zu, expected %zu\n", name, got, expected);
    std::exit(1);
  }
}

}  // namespace

int main(int argc, char** argv) {
  std::string oracle_dir = "oracle";
  int rounds = 25;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--oracle-dir") == 0 && i + 1 < argc) {
      oracle_dir = argv[++i];
    } else if (std::strcmp(argv[i], "--rounds") == 0 && i + 1 < argc) {
      rounds = std::atoi(argv[++i]);
      if (rounds < 1) rounds = 1;
    }
  }

  pin_cpu0();

  // Load frozen oracle inputs and references matching oracle/gen_oracle.cpp
  const auto wrms_x = load_bin<double>(oracle_dir + "/in_wrms_x.bin");
  const auto wrms_w = load_bin<double>(oracle_dir + "/in_wrms_w.bin");
  const auto ref_wrms_vec = load_bin<double>(oracle_dir + "/ref_wrms_norm.bin");

  const auto mq_num = load_bin<double>(oracle_dir + "/in_mq_num.bin");
  const auto mq_denom = load_bin<double>(oracle_dir + "/in_mq_denom.bin");
  const auto ref_mq_vec = load_bin<double>(oracle_dir + "/ref_min_quotient.bin");

  const auto cm_c = load_bin<double>(oracle_dir + "/in_cm_c.bin");
  const auto cm_x = load_bin<double>(oracle_dir + "/in_cm_x.bin");
  const auto ref_cm_m = load_bin<double>(oracle_dir + "/ref_cm_m.bin");
  const auto ref_cm_ok_vec = load_bin<uint32_t>(oracle_dir + "/ref_cm_ok.bin");

  const size_t N = wrms_x.size();
  require_size("in_wrms_w.bin", wrms_w.size(), N);
  require_size("ref_wrms_norm.bin", ref_wrms_vec.size(), 1);
  require_size("in_mq_num.bin", mq_num.size(), N);
  require_size("in_mq_denom.bin", mq_denom.size(), N);
  require_size("ref_min_quotient.bin", ref_mq_vec.size(), 1);
  require_size("in_cm_c.bin", cm_c.size(), N);
  require_size("in_cm_x.bin", cm_x.size(), N);
  require_size("ref_cm_m.bin", ref_cm_m.size(), N);
  require_size("ref_cm_ok.bin", ref_cm_ok_vec.size(), 1);

  const double ref_wrms = ref_wrms_vec[0];
  const double ref_mq = ref_mq_vec[0];
  const uint32_t ref_cm_ok = ref_cm_ok_vec[0];

  int fails = 0;

  // 1. wrms_norm_f64 (base bit-exact vs upstream ((x*w)*x)*w; opt rel < 1e-13; n == 0 -> NaN)
  constexpr double kWrmsRelTol = 1e-13;
  const double b_wrms = sundials_rattle_wrms_norm_f64_base(wrms_x.data(), N, wrms_w.data(), N);
  const double o_wrms = sundials_rattle_wrms_norm_f64_opt(wrms_x.data(), N, wrms_w.data(), N);
  const double wrms_rel_b = rel_err(b_wrms, ref_wrms);
  const double wrms_rel_o = rel_err(o_wrms, ref_wrms);
  const double wrms_rel_bo = rel_err(o_wrms, b_wrms);
  const double assoc_x = 1.1;
  const double assoc_w = 1.1;
  const double assoc_ref = std::sqrt((assoc_x * assoc_w * assoc_x * assoc_w) / 1.0);
  const double assoc_b = sundials_rattle_wrms_norm_f64_base(&assoc_x, 1, &assoc_w, 1);
  const bool wrms_assoc_ok = (f64_bits(assoc_b) == f64_bits(assoc_ref));
  const double b_wrms_empty = sundials_rattle_wrms_norm_f64_base(nullptr, 0, nullptr, 0);
  const double o_wrms_empty = sundials_rattle_wrms_norm_f64_opt(nullptr, 0, nullptr, 0);
  const bool wrms_empty_ok = std::isnan(b_wrms_empty) && std::isnan(o_wrms_empty);
  const bool wrms_ok = std::isfinite(b_wrms) && std::isfinite(o_wrms) &&
                       f64_bits(b_wrms) == f64_bits(ref_wrms) &&
                       wrms_rel_b < kWrmsRelTol && wrms_rel_o < kWrmsRelTol &&
                       wrms_rel_bo < kWrmsRelTol && wrms_assoc_ok && wrms_empty_ok;
  std::printf("PARITY %-24s : %s (rel: base=%.3e opt=%.3e b_vs_o=%.3e; bit_eq_ref: base=%d opt=%d; assoc=%d empty_nan=%d)\n",
              "wrms_norm_f64", wrms_ok ? "PASS" : "FAIL",
              wrms_rel_b, wrms_rel_o, wrms_rel_bo,
              f64_bits(b_wrms) == f64_bits(ref_wrms) ? 1 : 0,
              f64_bits(o_wrms) == f64_bits(ref_wrms) ? 1 : 0,
              wrms_assoc_ok ? 1 : 0,
              wrms_empty_ok ? 1 : 0);
  if (!wrms_ok) ++fails;

  // 2. min_quotient_f64 (0 ULP exact + all-zero denom sentinel DBL_MAX + signed-zero coverage)
  constexpr uint64_t kDblMaxBits = 0x7fefffffffffffffull;
  const double b_mq = sundials_rattle_min_quotient_f64_base(mq_num.data(), N, mq_denom.data(), N);
  const double o_mq = sundials_rattle_min_quotient_f64_opt(mq_num.data(), N, mq_denom.data(), N);
  const bool mq_b_eq = (f64_bits(b_mq) == f64_bits(ref_mq));
  const bool mq_o_eq = (f64_bits(o_mq) == f64_bits(ref_mq));

  std::vector<double> zero_num(1024, 1.0), zero_denom(1024, 0.0);
  const double b_mq_zero =
      sundials_rattle_min_quotient_f64_base(zero_num.data(), zero_num.size(),
                                            zero_denom.data(), zero_denom.size());
  const double o_mq_zero =
      sundials_rattle_min_quotient_f64_opt(zero_num.data(), zero_num.size(),
                                           zero_denom.data(), zero_denom.size());
  const bool mq_zero_ok = (f64_bits(b_mq_zero) == kDblMaxBits && f64_bits(o_mq_zero) == kDblMaxBits);

  const double sz_num[8] = {1.0, 0.0, 2.0, 2.0, -0.0, 2.0, 2.0, 2.0};
  const double sz_den[8] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
  const double b_mq_sz = sundials_rattle_min_quotient_f64_base(sz_num, 8, sz_den, 8);
  const double o_mq_sz = sundials_rattle_min_quotient_f64_opt(sz_num, 8, sz_den, 8);
  const double nz_num[8] = {1.0, 2.0, 2.0, 2.0, -0.0, 2.0, 2.0, 2.0};
  const double b_mq_nz = sundials_rattle_min_quotient_f64_base(nz_num, 8, sz_den, 8);
  const double o_mq_nz = sundials_rattle_min_quotient_f64_opt(nz_num, 8, sz_den, 8);
  const bool mq_sz_ok = (f64_bits(b_mq_sz) == 0x0000000000000000ull && o_mq_sz == 0.0 &&
                         f64_bits(b_mq_nz) == 0x8000000000000000ull &&
                         f64_bits(o_mq_nz) == 0x8000000000000000ull);

  const bool mq_ok = mq_b_eq && mq_o_eq && mq_zero_ok && mq_sz_ok;
  std::printf("PARITY %-24s : %s (bits_eq_ref: base=%d opt=%d; all_zero_DBL_MAX: base=0x%016llx opt=0x%016llx %s; signed_zero=%d)\n",
              "min_quotient_f64", mq_ok ? "PASS" : "FAIL",
              mq_b_eq ? 1 : 0, mq_o_eq ? 1 : 0,
              static_cast<unsigned long long>(f64_bits(b_mq_zero)),
              static_cast<unsigned long long>(f64_bits(o_mq_zero)),
              mq_zero_ok ? "ok" : "MISMATCH",
              mq_sz_ok ? 1 : 0);
  if (!mq_ok) ++fails;

  // 3. constr_mask_f64 (0 bit diff on m[] + exact all_ok on mixed & all-pass vectors)
  std::vector<double> b_cm_m(N, 0.0), o_cm_m(N, 0.0);
  const uint32_t b_cm_ok =
      sundials_rattle_constr_mask_f64_base(cm_c.data(), N, cm_x.data(), N, b_cm_m.data(), N);
  const uint32_t o_cm_ok =
      sundials_rattle_constr_mask_f64_opt(cm_c.data(), N, cm_x.data(), N, o_cm_m.data(), N);
  const FpStats cm_b = compare_f64(b_cm_m, ref_cm_m);
  const FpStats cm_o = compare_f64(o_cm_m, ref_cm_m);
  const FpStats cm_bo = compare_f64(b_cm_m, o_cm_m);
  const bool cm_mixed_ok = (cm_b.bit_diffs == 0 && cm_o.bit_diffs == 0 && cm_bo.bit_diffs == 0 &&
                            b_cm_ok == ref_cm_ok && o_cm_ok == ref_cm_ok);

  // All-passing vector covering every legal (c, x) sign combination including c=+-1, x=0
  const std::vector<double> pass_c = {-2.0, -1.0, -1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0};
  const std::vector<double> pass_x = {-3.0, 0.0, -2.5, -1.0, 0.0, 1.0, 0.0, 4.0, 0.5};
  constexpr size_t kPassReps = 128;
  std::vector<double> ap_c, ap_x;
  ap_c.reserve(pass_c.size() * kPassReps);
  ap_x.reserve(pass_x.size() * kPassReps);
  for (size_t r = 0; r < kPassReps; ++r) {
    ap_c.insert(ap_c.end(), pass_c.begin(), pass_c.end());
    ap_x.insert(ap_x.end(), pass_x.begin(), pass_x.end());
  }
  const size_t NAP = ap_c.size();
  std::vector<double> ap_ref_m(NAP, 0.0), ap_b_m(NAP, 1.0), ap_o_m(NAP, 1.0);
  const uint32_t ap_b_ok =
      sundials_rattle_constr_mask_f64_base(ap_c.data(), NAP, ap_x.data(), NAP, ap_b_m.data(), NAP);
  const uint32_t ap_o_ok =
      sundials_rattle_constr_mask_f64_opt(ap_c.data(), NAP, ap_x.data(), NAP, ap_o_m.data(), NAP);
  const FpStats ap_b = compare_f64(ap_b_m, ap_ref_m);
  const FpStats ap_o = compare_f64(ap_o_m, ap_ref_m);
  const bool cm_allpass_ok = (ap_b_ok == 1u && ap_o_ok == 1u &&
                              ap_b.bit_diffs == 0 && ap_o.bit_diffs == 0);

  const bool cm_ok = cm_mixed_ok && cm_allpass_ok;
  std::printf("PARITY %-24s : %s (m bit_diffs: base=%zu opt=%zu b_vs_o=%zu; "
              "ok: base=%u opt=%u ref=%u; all_pass: base=%u(diff=%zu) opt=%u(diff=%zu))\n",
              "constr_mask_f64", cm_ok ? "PASS" : "FAIL",
              cm_b.bit_diffs, cm_o.bit_diffs, cm_bo.bit_diffs,
              b_cm_ok, o_cm_ok, ref_cm_ok,
              ap_b_ok, ap_b.bit_diffs, ap_o_ok, ap_o.bit_diffs);
  if (!cm_ok) ++fails;

  if (fails != 0) {
    std::fprintf(stderr, "FAILED %d parity checks!\n", fails);
    return 1;
  }

  std::printf("\n=== SUNDIALS Rattle FFI Pinned Benchmarks (libsundials_rattle.so, CPU0, rounds=%d) ===\n", rounds);
  auto report = [](const char* name, size_t n, double ns_b, double ns_o) {
    std::printf("BENCH  %-24s : N=%zu  base=%7.4f  opt=%7.4f ns/elem  (base/opt=%5.2fx)\n",
                name, n, ns_b, ns_o, ns_b / ns_o);
  };

  volatile double sink_d = 0.0;
  volatile uint32_t sink_u = 0u;

  report("wrms_norm_f64", N,
         bench_median_ns_per_elem([&]() {
           sink_d = sundials_rattle_wrms_norm_f64_base(wrms_x.data(), N, wrms_w.data(), N);
         }, N, 5, rounds),
         bench_median_ns_per_elem([&]() {
           sink_d = sundials_rattle_wrms_norm_f64_opt(wrms_x.data(), N, wrms_w.data(), N);
         }, N, 5, rounds));

  report("min_quotient_f64", N,
         bench_median_ns_per_elem([&]() {
           sink_d = sundials_rattle_min_quotient_f64_base(mq_num.data(), N, mq_denom.data(), N);
         }, N, 5, rounds),
         bench_median_ns_per_elem([&]() {
           sink_d = sundials_rattle_min_quotient_f64_opt(mq_num.data(), N, mq_denom.data(), N);
         }, N, 5, rounds));

  report("constr_mask_f64", N,
         bench_median_ns_per_elem([&]() {
           sink_u = sundials_rattle_constr_mask_f64_base(cm_c.data(), N, cm_x.data(), N,
                                                         b_cm_m.data(), N);
         }, N, 5, rounds),
         bench_median_ns_per_elem([&]() {
           sink_u = sundials_rattle_constr_mask_f64_opt(cm_c.data(), N, cm_x.data(), N,
                                                        o_cm_m.data(), N);
         }, N, 5, rounds));

  (void)sink_d;
  (void)sink_u;

  std::printf("ALL SUNDIALS RATTLE FFI PARITY CHECKS PASSED\n");
  return 0;
}
