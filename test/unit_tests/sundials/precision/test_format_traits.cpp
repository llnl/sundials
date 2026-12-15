/* -----------------------------------------------------------------
 * SUNDIALS Copyright Start
 * Copyright (c) 2025-2026, Lawrence Livermore National Security,
 * University of Maryland Baltimore County, and the SUNDIALS contributors.
 * All rights reserved.
 *
 * See the top-level LICENSE and NOTICE files for details.
 *
 * SPDX-License-Identifier: BSD-3-Clause
 * SUNDIALS Copyright End
 * -----------------------------------------------------------------*/

#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>

#include <sundials/precision/sundials_low_precision.hpp>
#include <sundials/sundials_errors.h>
#include <sundials/sundials_precision.hpp>

namespace sp = sundials::precision;

constexpr SUNPrecision custom_format = SUN_PRECISION_USER_MIN;

template<>
struct sp::format_traits<custom_format> : sp::format_traits<SUN_PRECISION_SINGLE>
{
  static constexpr SUNPrecision id             = custom_format;
  static constexpr SUNPrecision scalar_minimum = SUN_PRECISION_EXTENDED;
};

static_assert(sp::join(SUN_PRECISION_NONE, SUN_PRECISION_DOUBLE) ==
              SUN_PRECISION_DOUBLE);
static_assert(sp::join(SUN_PRECISION_HALF, SUN_PRECISION_HALF) ==
              SUN_PRECISION_HALF);
static_assert(sp::join(SUN_PRECISION_HALF, SUN_PRECISION_BFLOAT16) ==
              SUN_PRECISION_SINGLE);
static_assert(sp::join(SUN_PRECISION_BFLOAT16, SUN_PRECISION_HALF) ==
              SUN_PRECISION_SINGLE);
static_assert(sp::join(SUN_PRECISION_SINGLE, SUN_PRECISION_DOUBLE) ==
              SUN_PRECISION_DOUBLE);
static_assert(sp::join(SUN_PRECISION_COMPLEX_SINGLE, SUN_PRECISION_DOUBLE) ==
              SUN_PRECISION_COMPLEX_DOUBLE);
static_assert(sp::join(SUN_PRECISION_COMPLEX_HALF, SUN_PRECISION_BFLOAT16) ==
              SUN_PRECISION_COMPLEX_SINGLE);
static_assert(sp::join(SUN_PRECISION_EXTENDED, SUN_PRECISION_COMPLEX_HALF) ==
              SUN_PRECISION_COMPLEX_EXTENDED);
static_assert(sp::join(SUN_PRECISION_QUAD, SUN_PRECISION_SINGLE) ==
              SUN_PRECISION_COMPOSITE);
static_assert(sp::join(SUN_PRECISION_COMPOSITE, SUN_PRECISION_NONE) ==
              SUN_PRECISION_COMPOSITE);

static_assert(sp::compute_for<sp::op_kind::scalar_free, SUN_PRECISION_HALF> ==
              SUNDIALS_HOST_COMPUTE_PRECISION_HALF);
static_assert(sp::compute_for<sp::op_kind::scalar_carrying, SUN_PRECISION_HALF> ==
              SUN_PRECISION_SINGLE);
static_assert(sp::compute_for<sp::op_kind::scalar_free, SUN_PRECISION_HALF,
                              SUN_PRECISION_BFLOAT16> == SUN_PRECISION_SINGLE);
static_assert(sp::compute_for<sp::op_kind::scalar_free,
                              SUN_PRECISION_COMPLEX_HALF, SUN_PRECISION_DOUBLE> ==
              SUN_PRECISION_COMPLEX_DOUBLE);
static_assert(
  sp::compute_for<sp::op_kind::scalar_free, custom_format, SUN_PRECISION_DOUBLE> ==
  SUN_PRECISION_DOUBLE);
static_assert(sp::compute_for<sp::op_kind::scalar_carrying, custom_format,
                              SUN_PRECISION_DOUBLE> == SUN_PRECISION_EXTENDED);
static_assert(sp::compute_for<sp::op_kind::scalar_carrying, SUN_PRECISION_DOUBLE,
                              SUN_PRECISION_COMPLEX_HALF, custom_format> ==
              SUN_PRECISION_COMPLEX_EXTENDED);

#define CHECK(...)                                                           \
  do {                                                                       \
    if (!(__VA_ARGS__))                                                      \
    {                                                                        \
      std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #__VA_ARGS__); \
      std::abort();                                                          \
    }                                                                        \
  }                                                                          \
  while (false)

template<SUNPrecision Id>
void check_descriptor(SUNContext ctx, SUNPrecision resolved = Id)
{
  using traits     = sp::format_traits<Id>;
  const auto* desc = SUNPrecision_GetDescriptor(ctx, Id);
  CHECK(desc);
  CHECK(traits::id == Id && traits::id == desc->id);
  CHECK(traits::domain == desc->domain);
  CHECK(traits::component == desc->component);
  CHECK(traits::bytes == desc->bytes_per_element);
  CHECK(traits::alignment == desc->alignment);
  CHECK(traits::mantissa_digits == desc->mantissa_digits);
  CHECK(traits::min_exponent == desc->min_exponent);
  CHECK(traits::max_exponent == desc->max_exponent);
  CHECK(traits::unit_roundoff == desc->unit_roundoff);
  CHECK(traits::native_compute == desc->native_compute);
  CHECK(traits::fallback_compute == desc->fallback_compute);
  CHECK(traits::scalar_minimum == desc->scalar_minimum);
  CHECK(traits::resolved_compute == resolved);
  CHECK(sizeof(typename traits::storage_type) == traits::bytes);
  CHECK(alignof(typename traits::storage_type) == traits::alignment);
}

template<int FractionBits, int Bias, class Storage, class Widen, class Narrow>
void check_encodings(Widen widen, Narrow narrow)
{
  constexpr unsigned fraction_mask = (1u << FractionBits) - 1;
  constexpr int exponent_max       = 2 * Bias + 1;
  constexpr unsigned quiet_nan     = (exponent_max << FractionBits) |
                                 (1u << (FractionBits - 1));

  for (unsigned bits = 0; bits <= 0xffffu; ++bits)
  {
    const unsigned sign = bits & 0x8000u;
    const int exponent  = static_cast<int>((bits & 0x7fffu) >> FractionBits);
    const unsigned fraction = bits & fraction_mask;
    const float value       = widen(Storage{static_cast<std::uint16_t>(bits)});
    const bool nan          = exponent == exponent_max && fraction != 0;
    bool valid              = std::signbit(value) == (sign != 0);
    if (exponent == exponent_max)
    {
      valid = valid && (nan ? std::isnan(value) : std::isinf(value));
    }
    else
    {
      const double significand = (exponent == 0 ? 0.0 : 1.0) +
                                 std::ldexp(static_cast<double>(fraction),
                                            -FractionBits);
      const double magnitude =
        std::ldexp(significand, (exponent == 0 ? 1 : exponent) - Bias);
      valid = valid && std::fabs(static_cast<double>(value)) == magnitude;
    }
    const unsigned encoded = narrow(value).bits;
    if (!valid || encoded != (nan ? sign | quiet_nan : bits))
    {
      std::fprintf(stderr,
                   "%d fraction bits: encoding 0x%04x widened to %a"
                   " and narrowed to 0x%04x\n",
                   FractionBits, bits, static_cast<double>(value), encoded);
      std::abort();
    }
  }
}

template<class T, class Narrow>
void check_tie(T midpoint, unsigned lower, unsigned upper, Narrow narrow)
{
  const T below = std::nextafter(midpoint, T{0});
  const T above = std::nextafter(midpoint, std::numeric_limits<T>::infinity());
  const unsigned even = (lower & 1u) ? upper : lower;
  CHECK(narrow(below).bits == lower);
  CHECK(narrow(midpoint).bits == even);
  CHECK(narrow(above).bits == upper);
  CHECK(narrow(-below).bits == (0x8000u | lower));
  CHECK(narrow(-midpoint).bits == (0x8000u | even));
  CHECK(narrow(-above).bits == (0x8000u | upper));
}

template<class T>
void check_rounding()
{
  const auto half = [](auto value) { return sp::to_binary16(value); };
  const auto bf16 = [](auto value) { return sp::to_bfloat16(value); };
  check_tie(T{0x1.002p0}, 0x3c00u, 0x3c01u, half);
  check_tie(T{0x1.006p0}, 0x3c01u, 0x3c02u, half);
  check_tie(T{0x1p-25}, 0x0000u, 0x0001u, half);
  check_tie(T{0x1.ffcp-15}, 0x03ffu, 0x0400u, half);
  check_tie(T{65520}, 0x7bffu, 0x7c00u, half);
  check_tie(T{0x1.01p0}, 0x3f80u, 0x3f81u, bf16);
  check_tie(T{0x1.03p0}, 0x3f81u, 0x3f82u, bf16);
  check_tie(T{0x1p-134}, 0x0000u, 0x0001u, bf16);
  check_tie(T{0x1.fep-127}, 0x007fu, 0x0080u, bf16);
  check_tie(T{0x1.ffp127}, 0x7f7fu, 0x7f80u, bf16);
}

void check_double_rounding()
{
  const double half = std::nextafter(0x1.002p0, 2.0);
  CHECK(sp::to_binary16(half).bits == 0x3c01u);
  CHECK(sp::to_binary16(static_cast<float>(half)).bits == 0x3c00u);

  const double bf16 = std::nextafter(0x1.03p0, 1.0);
  CHECK(sp::to_bfloat16(bf16).bits == 0x3f81u);
  CHECK(sp::to_bfloat16(static_cast<float>(bf16)).bits == 0x3f82u);
}

void check_complex_components()
{
  using traits             = sp::format_traits<SUN_PRECISION_COMPLEX_HALF>;
  using compute            = std::complex<double>;
  std::uint16_t storage[2] = {0x8000u, 0x0001u};
  const auto loaded        = traits::load<compute>(storage);
  CHECK(loaded.real() == 0.0 && std::signbit(loaded.real()));
  CHECK(loaded.imag() == 0x1p-24);

  traits::store<compute>(storage, {std::nextafter(0x1.002p0, 2.0), -65520.0});
  CHECK(storage[0] == 0x3c01u && storage[1] == 0xfc00u);
  const auto rounded = traits::load<compute>(storage);
  CHECK(rounded.real() == 0x1.004p0);
  CHECK(std::isinf(rounded.imag()) && std::signbit(rounded.imag()));
}

int main()
{
  SUNContext ctx = nullptr;
  CHECK(SUNContext_Create(SUN_COMM_NULL, &ctx) == SUN_SUCCESS);
  check_descriptor<SUN_PRECISION_HALF>(ctx, SUNDIALS_HOST_COMPUTE_PRECISION_HALF);
  check_descriptor<SUN_PRECISION_BFLOAT16>(ctx,
                                           SUNDIALS_HOST_COMPUTE_PRECISION_BFLOAT16);
  check_descriptor<SUN_PRECISION_SINGLE>(ctx);
  check_descriptor<SUN_PRECISION_DOUBLE>(ctx);
  check_descriptor<SUN_PRECISION_EXTENDED>(ctx);
  check_descriptor<SUN_PRECISION_COMPLEX_HALF>(ctx,
                                               SUNDIALS_HOST_COMPUTE_PRECISION_COMPLEX_HALF);
  check_descriptor<SUN_PRECISION_COMPLEX_SINGLE>(ctx);
  check_descriptor<SUN_PRECISION_COMPLEX_DOUBLE>(ctx);
  check_descriptor<SUN_PRECISION_COMPLEX_EXTENDED>(ctx);
  CHECK(SUNContext_Free(&ctx) == SUN_SUCCESS);

  const auto half = [](float x) { return sp::to_binary16(x); };
  const auto bf16 = [](float x) { return sp::to_bfloat16(x); };
  check_encodings<10, 15, sp::binary16>(sp::from_binary16, half);
  check_encodings<7, 127, sp::bfloat16>(sp::from_bfloat16, bf16);
  check_rounding<float>();
  check_rounding<double>();
  check_rounding<long double>();
  check_double_rounding();
  check_complex_components();
}
