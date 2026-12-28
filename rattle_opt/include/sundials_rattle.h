// SPDX-License-Identifier: BSD-3-Clause
// C ABI header for libsundials_rattle.so (0-axiom proved x86-64 Linux Rattle kernels)
//
// CPU ISA requirements:
//   - `*_base` entry points require baseline x86-64 Linux (SSE2).
//   - `*_opt`  entry points emit AVX2 (`%ymm`) instructions, and
//     `sundials_rattle_wrms_norm_f64_opt` additionally requires FMA.
//     Invoking an `*_opt` symbol on a CPU lacking AVX2 (or FMA for WRMS)
//     will terminate with `SIGILL`; callers must check CPU support (e.g. via
//     CPUID / `__builtin_cpu_supports`) before calling `*_opt`, or fall back
//     to `*_base`.
//
// C ABI note:
//   Under Rattle's documented C FFI specification (`compiler/backend/abi/ffi/README.md`),
//   each slice parameter `&[f64]` / `&mut [f64]` in an `extern "C" fn` lowers to two
//   separate C parameters `(pointer, length)` (NULL permitted when length == 0).

#ifndef SUNDIALS_RATTLE_H
#define SUNDIALS_RATTLE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// ============================================================================
// 1. Weighted RMS Norm (N_VWSqrSumLocal_Kokkos + N_VWrmsNorm_Kokkos)
// Precondition: x_len == w_len, non-NULL when len > 0.
// Returns sqrt(sum_{i} (x[i] * w[i] * x[i] * w[i]) / n), yielding IEEE NaN
// when n == 0 (matching upstream `N_VWrmsNorm_Kokkos`).
// Contract:
//   - `base` (baseline x86-64): bit-exact match to upstream left-associative
//     `((x[i] * w[i]) * x[i]) * w[i]` sequential sum + `sqrt(sum / n)`.
//   - `opt`  (REQUIRES AVX2 + FMA): Regime C 4x unrolled AVX2+FMA
//     `(x[i] * w[i])^2` accumulation (rel < 1e-13 vs sequential oracle).
// ============================================================================
double sundials_rattle_wrms_norm_f64_base(const double* x, size_t x_len,
                                          const double* w, size_t w_len);
double sundials_rattle_wrms_norm_f64_opt(const double* x, size_t x_len,
                                         const double* w, size_t w_len);

// ============================================================================
// 2. Minimum Quotient (N_VMinQuotient_Kokkos)
// Precondition: num_len == denom_len, non-NULL when len > 0.
// Returns min_{denom[i] != 0.0} (num[i] / denom[i]), or DBL_MAX
// (0x7fefffffffffffff) if n == 0 or every denom[i] == 0.0.
// Contract:
//   - `base` (baseline x86-64): bit-exact sequential `<` scan (preserves first-
//     index tie winner, including `+0.0` vs `-0.0`).
//   - `opt`  (REQUIRES AVX2): exact 0-ULP numeric minimum (bit-exact for all
//     non-zero minima and uniform-sign zero minima; when both `+0.0` and `-0.0`
//     attain the global minimum across SIMD lanes, the sign bit of zero depends
//     on reduction order, matching parallel `Kokkos::Min`).
// ============================================================================
double sundials_rattle_min_quotient_f64_base(const double* num, size_t num_len,
                                             const double* denom, size_t denom_len);
double sundials_rattle_min_quotient_f64_opt(const double* num, size_t num_len,
                                            const double* denom, size_t denom_len);

// ============================================================================
// 3. Constraint Mask (N_VConstrMask_Kokkos)
// Precondition: c_len == x_len == m_len, non-aliasing, non-NULL when len > 0.
// Writes m[i] = 1.0 if constraint c[i] is violated by x[i], else 0.0:
//   (|c[i]| > 1.5 && c[i] * x[i] <= 0.0) || (|c[i]| > 0.5 && c[i] * x[i] < 0.0)
// Returns 1 if ALL constraints hold (0 violations), else 0.
// Contract:
//   - `base` (baseline x86-64) & `opt` (REQUIRES AVX2): 0 bit diff on m[] and
//     exact uint32_t all_ok return value (proved lane-for-lane equivalent).
// ============================================================================
uint32_t sundials_rattle_constr_mask_f64_base(const double* c, size_t c_len,
                                              const double* x, size_t x_len,
                                              double* m, size_t m_len);
uint32_t sundials_rattle_constr_mask_f64_opt(const double* c, size_t c_len,
                                             const double* x, size_t x_len,
                                             double* m, size_t m_len);

#ifdef __cplusplus
}
#endif

#endif  // SUNDIALS_RATTLE_H
