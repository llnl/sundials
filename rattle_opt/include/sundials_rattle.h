// SPDX-License-Identifier: BSD-3-Clause
// C ABI header for libsundials_rattle.so (0-axiom proved x86-64 Linux Rattle kernels)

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
// Returns sqrt(sum_{i} (x[i] * w[i])^2 / n), or 0.0 when n == 0.
// Contract: base matches sequential (x[i]*w[i])*(x[i]*w[i]) + sqrt(sum / n);
//           opt uses 4x unrolled AVX2/AVX-512 FMA accumulation (rel < 1e-13).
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
// Contract: bit-exact 0 ULP vs upstream sequential reference.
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
// Contract: 0 bit diff on m[] and exact uint32_t all_ok return value.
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
