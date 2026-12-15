/* -----------------------------------------------------------------------------
 * SUNDIALS Copyright Start
 * Copyright (c) 2025-2026, Lawrence Livermore National Security,
 * University of Maryland Baltimore County, and the SUNDIALS contributors.
 * Copyright (c) 2013-2025, Lawrence Livermore National Security
 * and Southern Methodist University.
 * Copyright (c) 2002-2013, Lawrence Livermore National Security.
 * All rights reserved.
 *
 * See the top-level LICENSE and NOTICE files for details.
 *
 * SPDX-License-Identifier: BSD-3-Clause
 * SUNDIALS Copyright End
 * ---------------------------------------------------------------------------*/

#ifndef SUNDIALS_SUNDIALS_LOW_PRECISION_HPP
#define SUNDIALS_SUNDIALS_LOW_PRECISION_HPP

#include <cmath>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace sundials::precision {

// Host storage uses explicit encodings, independent of any native narrow type.
struct binary16
{
  std::uint16_t bits;
};

struct bfloat16
{
  std::uint16_t bits;
};

namespace detail {

template<class T>
using EnableLowPrecisionSource =
  std::enable_if_t<std::is_same_v<T, float> || std::is_same_v<T, double> ||
                     std::is_same_v<T, long double>,
                   int>;

template<int FractionBits, int Bias, class T>
inline std::uint16_t narrow_bits(T value) noexcept
{
  static_assert(std::numeric_limits<T>::is_iec559 &&
                  std::numeric_limits<T>::radix == 2,
                "Narrow conversions require an IEC 60559 binary source");
  constexpr int min_exponent = 1 - Bias;
  constexpr unsigned inf     = (2u * Bias + 1u) << FractionBits;
  const unsigned sign        = std::signbit(value) ? 0x8000u : 0u;

  if (std::isnan(value))
  {
    return static_cast<std::uint16_t>(sign | inf | (1u << (FractionBits - 1)));
  }
  if (std::isinf(value)) { return static_cast<std::uint16_t>(sign | inf); }
  if (value == T{0}) { return static_cast<std::uint16_t>(sign); }

  int exponent;
  const T fraction = std::frexp(std::fabs(value), &exponent);
  if (exponent > Bias + 1) { return static_cast<std::uint16_t>(sign | inf); }
  if (exponent < min_exponent - FractionBits)
  {
    return static_cast<std::uint16_t>(sign);
  }

  // Scale exactly into units of the target's last place, then round to even.
  const bool normal = exponent > min_exponent;
  const int shift   = normal ? 1 : exponent - min_exponent;
  const T scaled    = std::ldexp(fraction, FractionBits + shift);
  auto rounded      = static_cast<unsigned>(scaled);
  const T remainder = scaled - static_cast<T>(rounded);
  if (remainder > T{0.5} || (remainder == T{0.5} && (rounded & 1u)))
  {
    ++rounded;
  }

  // The rounded normal significand includes the leading bit. Addition also
  // carries into the exponent on rounding, including overflow to infinity.
  const unsigned base = normal ? exponent - min_exponent - 1 : 0;
  return static_cast<std::uint16_t>(sign | ((base << FractionBits) + rounded));
}

template<int FractionBits, int Bias>
inline float widen_bits(std::uint16_t bits) noexcept
{
  static_assert(std::numeric_limits<float>::is_iec559 &&
                  std::numeric_limits<float>::radix == 2 &&
                  std::numeric_limits<float>::digits == 24 &&
                  std::numeric_limits<float>::min_exponent == -125 &&
                  std::numeric_limits<float>::max_exponent == 128,
                "Widening conversions require binary32 float");
  constexpr unsigned hidden_bit = 1u << FractionBits;
  const unsigned fraction       = bits & (hidden_bit - 1u);
  const int exponent            = (bits & 0x7fffu) >> FractionBits;

  float value;
  if (exponent == 2 * Bias + 1)
  {
    value = fraction ? std::numeric_limits<float>::quiet_NaN()
                     : std::numeric_limits<float>::infinity();
  }
  else if (exponent == 0)
  {
    value = std::ldexp(static_cast<float>(fraction), 1 - Bias - FractionBits);
  }
  else
  {
    value = std::ldexp(static_cast<float>(hidden_bit + fraction),
                       exponent - Bias - FractionBits);
  }
  return std::copysign(value, (bits & 0x8000u) ? -1.0f : 1.0f);
}

} // namespace detail

// Host-only conversions support IEC 60559 binary float (binary32), double,
// and long double, with gradual underflow. Narrowing rounds directly to nearest,
// ties to even, regardless of the active rounding direction. Widening is exact
// for finite values. In both directions NaNs keep their sign but lose their
// payload: narrowing sets only the quiet bit, and widening uses float quiet_NaN.
template<class T, detail::EnableLowPrecisionSource<T> = 0>
inline binary16 to_binary16(T value) noexcept
{
  return {detail::narrow_bits<10, 15>(value)};
}

template<class T, detail::EnableLowPrecisionSource<T> = 0>
inline bfloat16 to_bfloat16(T value) noexcept
{
  return {detail::narrow_bits<7, 127>(value)};
}

inline float from_binary16(binary16 value) noexcept
{
  return detail::widen_bits<10, 15>(value.bits);
}

inline float from_bfloat16(bfloat16 value) noexcept
{
  return detail::widen_bits<7, 127>(value.bits);
}

} // namespace sundials::precision

#endif // SUNDIALS_SUNDIALS_LOW_PRECISION_HPP
