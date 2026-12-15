/* -----------------------------------------------------------------
 * SUNDIALS Copyright Start
 * Copyright (c) 2026, Lawrence Livermore National Security,
 * University of Maryland Baltimore County, and the SUNDIALS contributors.
 * All rights reserved.
 *
 * See the top-level LICENSE and NOTICE files for details.
 *
 * SPDX-License-Identifier: BSD-3-Clause
 * SUNDIALS Copyright End
 * -----------------------------------------------------------------*/

#ifndef SUNDIALS_PRECISION_REFERENCE_HPP
#define SUNDIALS_PRECISION_REFERENCE_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

#include <sundials/sundials_precision.h>

namespace sundials::precision_test {

class DoubleDouble;
inline bool within(DoubleDouble actual, DoubleDouble reference,
                   DoubleDouble bound);

// Host reference for stored values and scalars representable in binary64.
// Requires round-to-nearest, gradual underflow, and no fast-math reassociation.
// A shared exponent protects intermediate range, not precision: long sums
// are not exact, and sufficiently separated terms or tiny aligned residuals
// can be lost before cancellation. Do not narrow extended/quad inputs here.
class DoubleDouble
{
  static_assert(std::numeric_limits<double>::is_iec559 &&
                  std::numeric_limits<double>::digits == 53 &&
                  std::numeric_limits<double>::max_exponent == 1024,
                "This reference requires IEEE binary64 double");

  using Exponent = std::int64_t;
  double hi_     = 0.0;
  double lo_     = 0.0;
  Exponent exp_  = 0;

  static DoubleDouble two_sum(double a, double b)
  {
    const double sum = a + b;
    const double v   = sum - a;
    return {sum, (a - (sum - v)) + (b - v), 0};
  }

  static DoubleDouble two_product(double a, double b)
  {
    const double product = a * b;
    return {product, std::fma(a, b, -product), 0};
  }

  DoubleDouble(double hi, double lo, Exponent exp) : hi_(hi), lo_(lo), exp_(exp)
  {}

  static DoubleDouble normalize(double hi, double lo, Exponent exp)
  {
    auto sum = two_sum(hi, lo);
    if (sum.hi_ == 0.0) { return {}; }
    int shift;
    sum.hi_  = std::frexp(sum.hi_, &shift);
    sum.lo_  = std::scalbn(sum.lo_, -shift);
    sum.exp_ = exp + shift;
    return sum;
  }

public:
  DoubleDouble() = default;

  DoubleDouble(double value) : hi_(value)
  {
    if (finite() && !zero())
    {
      int shift;
      hi_  = std::frexp(value, &shift);
      exp_ = shift;
    }
  }

  static DoubleDouble power_of_two(std::int64_t exponent)
  {
    return {0.5, 0.0, exponent + 1};
  }

  bool finite() const { return std::isfinite(hi_); }

  bool zero() const { return hi_ == 0.0; }

  bool negative() const { return hi_ < 0.0; }

  std::int64_t frexp_exponent() const
  {
    // A rounded high part on a binade boundary may hide a negative tail.
    return exp_ - (std::abs(hi_) == 0.5 && (hi_ < 0.0 ? lo_ > 0.0 : lo_ < 0.0));
  }

  friend DoubleDouble operator-(DoubleDouble a)
  {
    return {-a.hi_, -a.lo_, a.exp_};
  }

  friend DoubleDouble operator+(DoubleDouble a, DoubleDouble b)
  {
    if (!a.finite() || !b.finite() || (a.zero() && b.zero()))
    {
      return a.hi_ + b.hi_;
    }
    if (a.zero()) { return b; }
    if (b.zero()) { return a; }
    if (a.exp_ < b.exp_) { std::swap(a, b); }
    const auto shift = b.exp_ - a.exp_;
    if (shift < -1074) { return a; }

    const auto high = two_sum(a.hi_, std::scalbn(b.hi_, static_cast<int>(shift)));
    const auto low = two_sum(a.lo_, std::scalbn(b.lo_, static_cast<int>(shift)));
    const auto mid = two_sum(high.lo_, low.hi_);
    const auto sum = two_sum(high.hi_, mid.hi_);
    return normalize(sum.hi_, sum.lo_ + (mid.lo_ + low.lo_), a.exp_);
  }

  friend DoubleDouble operator-(DoubleDouble a, DoubleDouble b)
  {
    return a + -b;
  }

  friend DoubleDouble operator*(DoubleDouble a, DoubleDouble b)
  {
    if (!a.finite() || !b.finite() || a.zero() || b.zero())
    {
      return a.hi_ * b.hi_;
    }
    const auto product = two_product(a.hi_, b.hi_);
    const double cross = a.hi_ * b.lo_ + a.lo_ * b.hi_;
    return normalize(product.hi_, product.lo_ + cross + a.lo_ * b.lo_,
                     a.exp_ + b.exp_);
  }

  friend DoubleDouble abs(DoubleDouble a) { return a.negative() ? -a : a; }

  friend DoubleDouble sqrt(DoubleDouble a)
  {
    if (!a.finite() || a.zero() || a.negative()) { return std::sqrt(a.hi_); }
    const int odd = a.exp_ % 2 != 0;
    const DoubleDouble mantissa{a.hi_, a.lo_, odd};
    const double root = std::sqrt(std::scalbn(a.hi_, odd));
    // One Newton correction using the double-double residual.
    const auto residual     = mantissa - DoubleDouble{root} * root;
    const double correction = residual.zero()
                                ? 0.0
                                : std::scalbn(residual.hi_,
                                              static_cast<int>(residual.exp_)) /
                                    (2.0 * root);
    return normalize(root, correction, (a.exp_ - odd) / 2);
  }

  // NaNs never match. Infinities must have the same sign; zero signs are
  // ignored. A negative or nonfinite bound is never an acceptance criterion.
  friend bool within(DoubleDouble actual, DoubleDouble reference,
                     DoubleDouble bound)
  {
    if (!bound.finite() || bound.negative()) { return false; }
    if (!actual.finite() || !reference.finite())
    {
      return actual.hi_ == reference.hi_;
    }
    return !(bound - abs(actual - reference)).negative();
  }
};

struct Complex
{
  DoubleDouble real;
  DoubleDouble imag;
};

inline Complex operator+(Complex a, Complex b)
{
  return {a.real + b.real, a.imag + b.imag};
}

inline Complex operator-(Complex a, Complex b)
{
  return {a.real - b.real, a.imag - b.imag};
}

inline Complex operator*(Complex a, Complex b)
{
  // The finite component formula does not emulate complex infinity recovery.
  return {a.real * b.real - a.imag * b.imag, a.real * b.imag + a.imag * b.real};
}

inline Complex conj(Complex a) { return {a.real, -a.imag}; }

inline DoubleDouble norm_squared(Complex a)
{
  return a.real * a.real + a.imag * a.imag;
}

inline DoubleDouble abs(Complex a) { return sqrt(norm_squared(a)); }

inline bool within(Complex actual, Complex reference, DoubleDouble bound)
{
  if (!bound.finite() || bound.negative()) { return false; }
  if (!actual.real.finite() || !actual.imag.finite() ||
      !reference.real.finite() || !reference.imag.finite())
  {
    // No normwise error is defined here. Check both components exactly.
    return within(actual.real, reference.real, 0.0) &&
           within(actual.imag, reference.imag, 0.0);
  }
  return within(norm_squared(actual - reference), 0.0, bound * bound);
}

inline bool binary_format(const SUNPrecisionDescriptor& format)
{
  return (format.domain == SUN_PRECISION_DOMAIN_REAL ||
          format.domain == SUN_PRECISION_DOMAIN_COMPLEX) &&
         format.mantissa_digits > 0 && format.min_exponent < format.max_exponent;
}

inline DoubleDouble invalid_bound()
{
  return std::numeric_limits<double>::quiet_NaN();
}

inline DoubleDouble unit_roundoff(const SUNPrecisionDescriptor& format)
{
  // Descriptor metadata only; reference arithmetic does not use long double.
  if (!binary_format(format) ||
      !(format.unit_roundoff > 0 && format.unit_roundoff < 1))
  {
    return invalid_bound();
  }
  const double u = static_cast<double>(format.unit_roundoff);
  return u > 0.0 ? DoubleDouble{u} : invalid_bound();
}

inline DoubleDouble normal_floor(const SUNPrecisionDescriptor& format)
{
  if (!binary_format(format)) { return invalid_bound(); }
  return DoubleDouble::power_of_two(std::int64_t{format.min_exponent} - 1);
}

// Spacing in the binade of |reference|, extended using the subnormal
// spacing at zero and the last finite binade above the output range.
inline DoubleDouble ulp(DoubleDouble reference,
                        const SUNPrecisionDescriptor& format)
{
  if (!reference.finite() || !binary_format(format)) { return invalid_bound(); }
  const auto exponent = reference.zero()
                          ? format.min_exponent
                          : std::clamp(reference.frexp_exponent(),
                                       std::int64_t{format.min_exponent},
                                       std::int64_t{format.max_exponent});
  return DoubleDouble::power_of_two(exponent - format.mantissa_digits);
}

// S is the sum of term magnitudes. Pass the non-FMA rounding count m,
// including scalar conversions. The extra half allowance is for div/inv.
inline DoubleDouble elementwise_bound(DoubleDouble reference, DoubleDouble scale,
                                      const SUNPrecisionDescriptor& output,
                                      const SUNPrecisionDescriptor& compute,
                                      std::size_t roundings,
                                      bool div_or_inv = false)
{
  if (!scale.finite() || scale.negative()) { return invalid_bound(); }
  const auto u             = unit_roundoff(compute);
  const auto compute_error = DoubleDouble{static_cast<double>(roundings)} * u *
                             scale;
  auto bound = ulp(reference, output) + compute_error + normal_floor(output);
  if (div_or_inv && compute.id == SUN_PRECISION_HALF)
  {
    bound = bound + 2.0 * u * abs(reference);
  }
  return bound;
}

inline DoubleDouble complex_roundings(std::size_t adds, std::size_t multiplies,
                                      std::size_t divides,
                                      std::size_t scalar_conversions = 1)
{
  return DoubleDouble{static_cast<double>(adds)} +
         sqrt(DoubleDouble{5.0}) * static_cast<double>(multiplies) +
         4.0 * DoubleDouble{static_cast<double>(divides)} +
         static_cast<double>(scalar_conversions);
}

inline DoubleDouble elementwise_bound(Complex reference, DoubleDouble scale,
                                      const SUNPrecisionDescriptor& output,
                                      const SUNPrecisionDescriptor& compute,
                                      DoubleDouble roundings)
{
  if (!scale.finite() || scale.negative() || !roundings.finite() ||
      roundings.negative())
  {
    return invalid_bound();
  }
  return sqrt(DoubleDouble{2.0}) *
           (ulp(abs(reference), output) + normal_floor(output)) +
         roundings * unit_roundoff(compute) * scale;
}

// Apply per component for complex conversions. These bounds are numerical,
// not rounding oracles. Check expected NaNs and overflow classification
// separately; signed infinities can be checked with an explicit zero bound.
inline DoubleDouble conversion_bound(DoubleDouble reference,
                                     const SUNPrecisionDescriptor& output)
{
  return 0.5 * ulp(reference, output) + normal_floor(output);
}

enum class Reduction
{
  real,
  complex_dot,
  complex_norm
};

// T is the sum of term magnitudes (the result magnitude for norms).
// n_eff is n for a sequential loop, or ceil(log2(n)) plus the number of
// partial sums combined for a tree/atomic reduction.
inline DoubleDouble reduction_bound(DoubleDouble reference, DoubleDouble scale,
                                    const SUNPrecisionDescriptor& accumulator,
                                    std::size_t n_eff,
                                    Reduction kind   = Reduction::real,
                                    bool square_root = false)
{
  if (!reference.finite() || !scale.finite() || scale.negative())
  {
    return invalid_bound();
  }
  const auto u = unit_roundoff(accumulator);
  const auto k = kind == Reduction::complex_dot ? sqrt(DoubleDouble{5.0})
                                                : DoubleDouble{1.0};
  auto bound = 2.0 * (DoubleDouble{static_cast<double>(n_eff)} + 2.0) * k * u *
               scale;
  // One modulus rounding per term contributes u * sum |term| in total.
  if (kind == Reduction::complex_norm) { bound = bound + u * scale; }
  if (square_root) { bound = bound + u * abs(reference); }
  return bound;
}

inline DoubleDouble reduction_bound(Complex reference, DoubleDouble scale,
                                    const SUNPrecisionDescriptor& accumulator,
                                    std::size_t n_eff)
{
  return reduction_bound(abs(reference), scale, accumulator, n_eff,
                         Reduction::complex_dot);
}

inline DoubleDouble complex_max_norm_bound(DoubleDouble reference,
                                           const SUNPrecisionDescriptor& accumulator)
{
  if (!reference.finite()) { return invalid_bound(); }
  return 2.0 * unit_roundoff(accumulator) * abs(reference);
}

} // namespace sundials::precision_test

#endif
