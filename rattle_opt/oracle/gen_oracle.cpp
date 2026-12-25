// SPDX-License-Identifier: BSD-3-Clause
// Upstream SUNDIALS v7.9.0 (312fc0f) oracle generator matching
// include/nvector/nvector_kokkos.hpp:
//   1. N_VWSqrSumLocal_Kokkos + N_VWrmsNorm_Kokkos (lines 107-125, 463-468)
//   2. N_VMinQuotient_Kokkos (lines 392-422)
//   3. N_VConstrMask_Kokkos (lines 214-239)
//
// Compile & run (pinned CPU 0):
//   g++ -O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off \
//       oracle/gen_oracle.cpp -o oracle/gen_oracle
//   (cd oracle && taskset -c 0 ./gen_oracle)
//   rm -f oracle/gen_oracle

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

namespace {

// Upstream exact formula: include/nvector/nvector_kokkos.hpp lines 107-125, 463-468
__attribute__((noinline))
double sundials_wrms_norm_f64(const double* x, const double* w, size_t n) {
  double sum = 0.0;
  for (size_t i = 0; i < n; ++i) {
    sum += (x[i] * w[i] * x[i] * w[i]);
  }
  return (n > 0) ? std::sqrt(sum / static_cast<double>(n)) : 0.0;
}

// Upstream exact formula: include/nvector/nvector_kokkos.hpp lines 392-422
__attribute__((noinline))
double sundials_min_quotient_f64(const double* num, const double* denom, size_t n) {
  double val = std::numeric_limits<double>::max();
  for (size_t i = 0; i < n; ++i) {
    if (denom[i] != 0.0) {
      if ((num[i] / denom[i]) < val) val = num[i] / denom[i];
    }
  }
  return val;
}

// Upstream exact formula: include/nvector/nvector_kokkos.hpp lines 214-239
__attribute__((noinline))
uint32_t sundials_constr_mask_f64(const double* c, const double* x, double* m, size_t n) {
  double sum = 0.0;
  for (size_t i = 0; i < n; ++i) {
    bool test = (std::abs(c[i]) > 1.5 && c[i] * x[i] <= 0.0) ||
                (std::abs(c[i]) > 0.5 && c[i] * x[i] < 0.0);
    m[i] = test ? 1.0 : 0.0;
    sum += m[i];
  }
  return (sum < 0.5) ? 1u : 0u;
}

uint64_t fnv1a(const void* data, size_t bytes) {
  const auto* p = static_cast<const uint8_t*>(data);
  uint64_t h = 14695981039346656037ull;
  for (size_t i = 0; i < bytes; ++i) {
    h ^= p[i];
    h *= 1099511628211ull;
  }
  return h;
}

template <typename T>
void dump_bin(const std::string& path, const std::vector<T>& v) {
  std::ofstream f(path, std::ios::binary);
  if (!f) {
    std::fprintf(stderr, "Failed to open %s for writing\n", path.c_str());
    std::exit(1);
  }
  f.write(reinterpret_cast<const char*>(v.data()), static_cast<std::streamsize>(v.size() * sizeof(T)));
}

template <typename T>
void dump_scalar(const std::string& path, const T& val) {
  std::ofstream f(path, std::ios::binary);
  if (!f) {
    std::fprintf(stderr, "Failed to open %s for writing\n", path.c_str());
    std::exit(1);
  }
  f.write(reinterpret_cast<const char*>(&val), sizeof(T));
}

template <typename Fn>
double bench_median_ns(Fn&& fn, size_t n, int rounds = 25) {
  for (int w = 0; w < 5; ++w) fn();
  std::vector<double> t(static_cast<size_t>(rounds));
  for (int r = 0; r < rounds; ++r) {
    const auto t0 = std::chrono::steady_clock::now();
    fn();
    const auto t1 = std::chrono::steady_clock::now();
    t[static_cast<size_t>(r)] =
        std::chrono::duration<double, std::nano>(t1 - t0).count() / static_cast<double>(n);
  }
  std::sort(t.begin(), t.end());
  return t[t.size() / 2];
}

uint64_t f64_bits(double v) {
  uint64_t u = 0;
  std::memcpy(&u, &v, sizeof(u));
  return u;
}

}  // namespace

int main() {
  constexpr size_t N = 65536;

  std::vector<double> wrms_x(N), wrms_w(N);
  std::vector<double> mq_num(N), mq_denom(N);
  std::vector<double> cm_c(N), cm_x(N), cm_m(N, 0.0);

  uint64_t s = 0x51a7d1a15790c0deull;
  auto next_u64 = [&]() {
    s ^= s << 13;
    s ^= s >> 7;
    s ^= s << 17;
    return s;
  };
  auto rf = [&]() {
    // Uniform in [0, 1)
    return static_cast<double>(next_u64() & 0x001fffffffffffffull) * (1.0 / 9007199254740992.0);
  };

  // 1. wrms_norm_f64 inputs: mixed-sign errors + strictly positive weights w[i] > 0.
  for (size_t i = 0; i < N; ++i) {
    wrms_x[i] = (rf() - 0.5) * 6.0 + std::sin(static_cast<double>(i) * 0.017) * 1.25;
    wrms_w[i] = 0.05 + 3.5 * rf();
  }

  // 2. min_quotient_f64 inputs: ~10% exact 0.0 in denom, mixed-sign quotients, unique clear min.
  size_t mq_zeros = 0;
  for (size_t i = 0; i < N; ++i) {
    if ((next_u64() % 10u) == 0u) {
      mq_num[i] = (rf() - 0.5) * 100.0;
      mq_denom[i] = 0.0;
      ++mq_zeros;
    } else {
      const double sign = (next_u64() & 1u) ? 1.0 : -1.0;
      mq_denom[i] = sign * (0.25 + 4.0 * rf());
      // Quotients stay well above -100.0 so the injected minimum is unique and unambiguous.
      mq_num[i] = (rf() - 0.35) * 10.0;
    }
  }
  constexpr size_t kMinIdx = 41923;
  mq_num[kMinIdx] = -37.25;
  mq_denom[kMinIdx] = 0.25;  // unique minimum quotient = -149.0

  // 3. constr_mask_f64 inputs: cover all 5 codes {-2, -1, 0, 1, 2} with -, 0.0, + x[i].
  constexpr double kCodes[5] = {-2.0, -1.0, 0.0, 1.0, 2.0};
  for (size_t i = 0; i < N; ++i) {
    cm_c[i] = kCodes[i % 5];
    const uint64_t r = next_u64();
    const uint64_t bucket = (i / 5) % 3;
    if (bucket == 0 && (r % 5u) != 0u) {
      cm_x[i] = 0.0;  // stress boundary cases c=+-2, x=0 (fail) and c=+-1, x=0 (pass)
    } else if ((r & 1u) == 0u) {
      cm_x[i] = 0.125 + 5.0 * rf();
    } else {
      cm_x[i] = -(0.125 + 5.0 * rf());
    }
  }

  // Reference evaluation
  const double ref_wrms = sundials_wrms_norm_f64(wrms_x.data(), wrms_w.data(), N);
  const double ref_mq = sundials_min_quotient_f64(mq_num.data(), mq_denom.data(), N);
  const uint32_t ref_cm_ok = sundials_constr_mask_f64(cm_c.data(), cm_x.data(), cm_m.data(), N);

  size_t cm_violations = 0;
  for (double v : cm_m) {
    if (v != 0.0) ++cm_violations;
  }

  // Sanity check that the injected minimum was indeed selected
  if (ref_mq != -149.0) {
    std::fprintf(stderr, "ERROR: expected unique min quotient -149.0, got %.17g\n", ref_mq);
    return 1;
  }

  // Pinned CPU-0 25-round benchmarks (volatile sinks prevent DCE of pure scalar returns)
  volatile double sink_wrms = 0.0;
  volatile double sink_mq = 0.0;
  volatile uint32_t sink_cm = 0u;

  const double ns_wrms = bench_median_ns([&]() {
    sink_wrms = sundials_wrms_norm_f64(wrms_x.data(), wrms_w.data(), N);
  }, N, 25);
  const double ns_mq = bench_median_ns([&]() {
    sink_mq = sundials_min_quotient_f64(mq_num.data(), mq_denom.data(), N);
  }, N, 25);
  const double ns_cm = bench_median_ns([&]() {
    sink_cm = sundials_constr_mask_f64(cm_c.data(), cm_x.data(), cm_m.data(), N);
  }, N, 25);

  if (f64_bits(sink_wrms) != f64_bits(ref_wrms) ||
      f64_bits(sink_mq) != f64_bits(ref_mq) ||
      sink_cm != ref_cm_ok) {
    std::fprintf(stderr, "ERROR: benchmark sink mismatch!\n");
    return 1;
  }

  // Dump frozen oracle binaries
  dump_bin("in_wrms_x.bin", wrms_x);
  dump_bin("in_wrms_w.bin", wrms_w);
  dump_scalar("ref_wrms_norm.bin", ref_wrms);

  dump_bin("in_mq_num.bin", mq_num);
  dump_bin("in_mq_denom.bin", mq_denom);
  dump_scalar("ref_min_quotient.bin", ref_mq);

  dump_bin("in_cm_c.bin", cm_c);
  dump_bin("in_cm_x.bin", cm_x);
  dump_bin("ref_cm_m.bin", cm_m);
  dump_scalar("ref_cm_ok.bin", ref_cm_ok);

  std::printf("SUNDIALS v7.9.0 (312fc0f) oracle (CPU0, N=%zu, 25 rounds):\n", N);
  std::printf("  wrms_norm_f64   : %.4f ns/elem  val=%.17g (0x%016llx)  fnv_ref=%016llx\n",
              ns_wrms, ref_wrms,
              static_cast<unsigned long long>(f64_bits(ref_wrms)),
              static_cast<unsigned long long>(fnv1a(&ref_wrms, sizeof(ref_wrms))));
  std::printf("  min_quotient_f64: %.4f ns/elem  val=%.17g (0x%016llx)  zeros=%zu (%.2f%%)  fnv_ref=%016llx\n",
              ns_mq, ref_mq,
              static_cast<unsigned long long>(f64_bits(ref_mq)),
              mq_zeros, 100.0 * static_cast<double>(mq_zeros) / static_cast<double>(N),
              static_cast<unsigned long long>(fnv1a(&ref_mq, sizeof(ref_mq))));
  std::printf("  constr_mask_f64 : %.4f ns/elem  all_ok=%u  violations=%zu  fnv_m=%016llx  fnv_ok=%016llx\n",
              ns_cm, ref_cm_ok, cm_violations,
              static_cast<unsigned long long>(fnv1a(cm_m.data(), cm_m.size() * sizeof(double))),
              static_cast<unsigned long long>(fnv1a(&ref_cm_ok, sizeof(ref_cm_ok))));
  std::printf("  input hashes    : wrms_x=%016llx wrms_w=%016llx mq_num=%016llx mq_denom=%016llx cm_c=%016llx cm_x=%016llx\n",
              static_cast<unsigned long long>(fnv1a(wrms_x.data(), wrms_x.size() * sizeof(double))),
              static_cast<unsigned long long>(fnv1a(wrms_w.data(), wrms_w.size() * sizeof(double))),
              static_cast<unsigned long long>(fnv1a(mq_num.data(), mq_num.size() * sizeof(double))),
              static_cast<unsigned long long>(fnv1a(mq_denom.data(), mq_denom.size() * sizeof(double))),
              static_cast<unsigned long long>(fnv1a(cm_c.data(), cm_c.size() * sizeof(double))),
              static_cast<unsigned long long>(fnv1a(cm_x.data(), cm_x.size() * sizeof(double))));
  return 0;
}
