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

#ifndef SUNDIALS_SUNDIALS_PRECISION_HPP
#define SUNDIALS_SUNDIALS_PRECISION_HPP

#include <complex>
#include <cstddef>
#include <cstring>
#include <limits>
#include <type_traits>

#include <sundials/precision/sundials_low_precision.hpp>
#include <sundials/sundials_config.h>
#include <sundials/sundials_precision.h>

namespace sundials::precision {

// Specialize for custom storage IDs. QUAD is reserved in the C registry but
// is not modeled by the host traits or compute lattice.
// Built-in load/store promote real to complex with zero imaginary part;
// the reverse requires an explicit projection by the caller.
template<SUNPrecision Id>
struct format_traits;

namespace detail {

template<class T>
struct is_complex : std::false_type
{};

template<class T>
struct is_complex<std::complex<T>> : std::true_type
{};

template<class T>
struct native_encoding
{
  using type = T;
};

#if defined(SUNDIALS_HOST_HAVE_NATIVE_HALF)
template<>
struct native_encoding<_Float16>
{
  using type = binary16;
};
#endif

#if defined(SUNDIALS_HOST_HAVE_NATIVE_BFLOAT16)
template<>
struct native_encoding<__bf16>
{
  using type = bfloat16;
};
#endif

template<class To, class From>
To component_cast(From value)
{
  using ToEncoding   = typename native_encoding<To>::type;
  using FromEncoding = typename native_encoding<From>::type;
  if constexpr (std::is_same_v<To, From>) { return value; }
  // Use the storage encodings for native narrow types too, so that a wide
  // source never passes through float on the way to a narrow destination.
  else if constexpr (!std::is_same_v<From, FromEncoding>)
  {
    static_assert(sizeof(FromEncoding) == sizeof(From));
    FromEncoding bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return component_cast<To>(bits);
  }
  else if constexpr (!std::is_same_v<To, ToEncoding>)
  {
    static_assert(sizeof(ToEncoding) == sizeof(To));
    const auto bits = component_cast<ToEncoding>(value);
    To result;
    std::memcpy(&result, &bits, sizeof(result));
    return result;
  }
  else if constexpr (std::is_same_v<From, binary16>)
  {
    return component_cast<To>(from_binary16(value));
  }
  else if constexpr (std::is_same_v<From, bfloat16>)
  {
    return component_cast<To>(from_bfloat16(value));
  }
  else if constexpr (std::is_same_v<To, binary16>)
  {
    return to_binary16(value);
  }
  else if constexpr (std::is_same_v<To, bfloat16>)
  {
    return to_bfloat16(value);
  }
  else { return static_cast<To>(value); }
}

template<SUNPrecision Id, class Storage, SUNPrecision Resolved = Id,
         SUNPrecision Fallback = SUN_PRECISION_NONE, SUNPrecision Minimum = Id>
struct real_format
{
  using storage_type                         = Storage;
  static constexpr SUNPrecision id           = Id;
  static constexpr SUNPrecisionDomain domain = SUN_PRECISION_DOMAIN_REAL;
  static constexpr SUNPrecision component    = SUN_PRECISION_NONE;
  static constexpr std::size_t bytes         = sizeof(Storage);
  static constexpr std::size_t alignment     = alignof(Storage);
  static constexpr int mantissa_digits = std::numeric_limits<Storage>::digits;
  static constexpr int min_exponent = std::numeric_limits<Storage>::min_exponent;
  static constexpr int max_exponent = std::numeric_limits<Storage>::max_exponent;
  static constexpr long double unit_roundoff =
    std::numeric_limits<Storage>::epsilon() / 2.L;
  static constexpr SUNPrecision native_compute   = Id;
  static constexpr SUNPrecision fallback_compute = Fallback;
  static constexpr SUNPrecision resolved_compute = Resolved;
  static constexpr SUNPrecision scalar_minimum   = Minimum;

  template<class Compute>
  static Compute load(const void* src)
  {
    Storage value;
    std::memcpy(&value, src, bytes);
    if constexpr (is_complex<Compute>::value)
    {
      return Compute{component_cast<typename Compute::value_type>(value), {}};
    }
    else { return component_cast<Compute>(value); }
  }

  template<class Compute>
  static void store(void* dst, const Compute& value)
  {
    if constexpr (is_complex<Compute>::value)
    {
      static_assert(!is_complex<Compute>::value,
                    "Complex-to-real store requires explicit projection");
    }
    else
    {
      const auto encoded = component_cast<Storage>(value);
      std::memcpy(dst, &encoded, bytes);
    }
  }
};

struct complex_binary16
{
  binary16 real;
  binary16 imag;
};

template<SUNPrecision Id, SUNPrecision Component, class Storage,
         SUNPrecision Native = Id, SUNPrecision Fallback = SUN_PRECISION_NONE,
         SUNPrecision Resolved = Id, SUNPrecision Minimum = Id>
struct complex_format
{
  using storage_type = Storage;
  using part         = format_traits<Component>;
  static_assert(std::is_trivially_copyable_v<Storage> &&
                sizeof(Storage) == 2 * part::bytes &&
                alignof(Storage) == part::alignment);

  static constexpr SUNPrecision id               = Id;
  static constexpr SUNPrecisionDomain domain     = SUN_PRECISION_DOMAIN_COMPLEX;
  static constexpr SUNPrecision component        = Component;
  static constexpr std::size_t bytes             = sizeof(Storage);
  static constexpr std::size_t alignment         = alignof(Storage);
  static constexpr int mantissa_digits           = part::mantissa_digits;
  static constexpr int min_exponent              = part::min_exponent;
  static constexpr int max_exponent              = part::max_exponent;
  static constexpr long double unit_roundoff     = part::unit_roundoff;
  static constexpr SUNPrecision native_compute   = Native;
  static constexpr SUNPrecision fallback_compute = Fallback;
  static constexpr SUNPrecision resolved_compute = Resolved;
  static constexpr SUNPrecision scalar_minimum   = Minimum;

  template<class Compute>
  static Compute load(const void* src)
  {
    if constexpr (is_complex<Compute>::value)
    {
      using T = typename Compute::value_type;
      // Both storage layouts are interleaved, even if src is unaligned.
      return Compute{part::template load<T>(src),
                     part::template load<T>(
                       static_cast<const unsigned char*>(src) + part::bytes)};
    }
    else
    {
      static_assert(is_complex<Compute>::value,
                    "Complex-to-real load requires explicit projection");
    }
  }

  template<class Compute>
  static void store(void* dst, const Compute& value)
  {
    auto* imag = static_cast<unsigned char*>(dst) + part::bytes;
    if constexpr (is_complex<Compute>::value)
    {
      const auto re = value.real();
      const auto im = value.imag();
      part::store(dst, re);
      part::store(imag, im);
    }
    else
    {
      part::store(dst, value);
      part::store(imag, Compute{});
    }
  }
};

} // namespace detail

template<>
struct format_traits<SUN_PRECISION_HALF>
  : detail::real_format<SUN_PRECISION_HALF, binary16, SUNDIALS_HOST_COMPUTE_PRECISION_HALF,
                        SUN_PRECISION_SINGLE, SUN_PRECISION_SINGLE>
{
  static constexpr int mantissa_digits       = 11;
  static constexpr int min_exponent          = -13;
  static constexpr int max_exponent          = 16;
  static constexpr long double unit_roundoff = 0x1p-11L;
};

template<>
struct format_traits<SUN_PRECISION_BFLOAT16>
  : detail::real_format<SUN_PRECISION_BFLOAT16, bfloat16,
                        SUNDIALS_HOST_COMPUTE_PRECISION_BFLOAT16,
                        SUN_PRECISION_SINGLE, SUN_PRECISION_SINGLE>
{
  static constexpr int mantissa_digits       = 8;
  static constexpr int min_exponent          = -125;
  static constexpr int max_exponent          = 128;
  static constexpr long double unit_roundoff = 0x1p-8L;
};

template<>
struct format_traits<SUN_PRECISION_SINGLE>
  : detail::real_format<SUN_PRECISION_SINGLE, float>
{};

template<>
struct format_traits<SUN_PRECISION_DOUBLE>
  : detail::real_format<SUN_PRECISION_DOUBLE, double>
{};

template<>
struct format_traits<SUN_PRECISION_EXTENDED>
  : detail::real_format<SUN_PRECISION_EXTENDED, long double>
{};

template<>
struct format_traits<SUN_PRECISION_COMPLEX_HALF>
  : detail::complex_format<
      SUN_PRECISION_COMPLEX_HALF, SUN_PRECISION_HALF, detail::complex_binary16,
      SUN_PRECISION_NONE, SUN_PRECISION_COMPLEX_SINGLE,
      SUNDIALS_HOST_COMPUTE_PRECISION_COMPLEX_HALF, SUN_PRECISION_COMPLEX_SINGLE>
{};

template<>
struct format_traits<SUN_PRECISION_COMPLEX_SINGLE>
  : detail::complex_format<SUN_PRECISION_COMPLEX_SINGLE, SUN_PRECISION_SINGLE,
                           std::complex<float>>
{};

template<>
struct format_traits<SUN_PRECISION_COMPLEX_DOUBLE>
  : detail::complex_format<SUN_PRECISION_COMPLEX_DOUBLE, SUN_PRECISION_DOUBLE,
                           std::complex<double>>
{};

template<>
struct format_traits<SUN_PRECISION_COMPLEX_EXTENDED>
  : detail::complex_format<SUN_PRECISION_COMPLEX_EXTENDED,
                           SUN_PRECISION_EXTENDED, std::complex<long double>>
{};

namespace detail {

constexpr SUNPrecision compute_component(SUNPrecision id)
{
  switch (id)
  {
  case SUN_PRECISION_NONE:
  case SUN_PRECISION_HALF:
  case SUN_PRECISION_BFLOAT16:
  case SUN_PRECISION_SINGLE:
  case SUN_PRECISION_DOUBLE:
  case SUN_PRECISION_EXTENDED: return id;
  case SUN_PRECISION_COMPLEX_HALF: return SUN_PRECISION_HALF;
  case SUN_PRECISION_COMPLEX_SINGLE: return SUN_PRECISION_SINGLE;
  case SUN_PRECISION_COMPLEX_DOUBLE: return SUN_PRECISION_DOUBLE;
  case SUN_PRECISION_COMPLEX_EXTENDED: return SUN_PRECISION_EXTENDED;
  default: return SUN_PRECISION_COMPOSITE;
  }
}

} // namespace detail

// Join compute IDs, not storage IDs. NONE is the identity for valid IDs;
// COMPOSITE is a sticky invalid result for unknown or unmodeled inputs.
constexpr SUNPrecision join(SUNPrecision a, SUNPrecision b)
{
  const auto x = detail::compute_component(a);
  const auto y = detail::compute_component(b);
  if (x == SUN_PRECISION_COMPOSITE || y == SUN_PRECISION_COMPOSITE)
  {
    return SUN_PRECISION_COMPOSITE;
  }

  // Real IDs otherwise follow the component order, with NONE at the bottom.
  const auto lo = x < y ? x : y;
  const auto hi = x < y ? y : x;
  // Half has more fraction bits, but bfloat16 has a wider exponent range.
  // Single can represent the values of both.
  const auto component = (lo == SUN_PRECISION_HALF && hi == SUN_PRECISION_BFLOAT16)
                           ? SUN_PRECISION_SINGLE
                           : hi;
  if (a == x && b == y) { return component; }
  switch (component)
  {
  case SUN_PRECISION_HALF: return SUN_PRECISION_COMPLEX_HALF;
  case SUN_PRECISION_BFLOAT16: // No complex bfloat16 ID.
  case SUN_PRECISION_SINGLE: return SUN_PRECISION_COMPLEX_SINGLE;
  case SUN_PRECISION_DOUBLE: return SUN_PRECISION_COMPLEX_DOUBLE;
  case SUN_PRECISION_EXTENDED: return SUN_PRECISION_COMPLEX_EXTENDED;
  default: return SUN_PRECISION_COMPOSITE;
  }
}

enum class op_kind
{
  scalar_free,
  scalar_carrying
};

namespace detail {

template<op_kind Op, SUNPrecision Id>
constexpr SUNPrecision operand_compute()
{
  constexpr auto resolved = format_traits<Id>::resolved_compute;
  static_assert(resolved != SUN_PRECISION_NONE &&
                  join(resolved, SUN_PRECISION_NONE) != SUN_PRECISION_COMPOSITE,
                "resolved_compute must be a modeled compute ID");
  if constexpr (Op == op_kind::scalar_carrying)
  {
    constexpr auto minimum = format_traits<Id>::scalar_minimum;
    static_assert(minimum != SUN_PRECISION_NONE &&
                    join(minimum, SUN_PRECISION_NONE) != SUN_PRECISION_COMPOSITE,
                  "scalar_minimum must be a modeled compute ID");
    return join(resolved, minimum);
  }
  return resolved;
}

template<SUNPrecision Id, class = void>
struct host_compute_type;

template<SUNPrecision Id>
struct host_compute_type<
  Id, std::enable_if_t<
        Id == SUN_PRECISION_SINGLE || Id == SUN_PRECISION_DOUBLE ||
        Id == SUN_PRECISION_EXTENDED || Id == SUN_PRECISION_COMPLEX_SINGLE ||
        Id == SUN_PRECISION_COMPLEX_DOUBLE || Id == SUN_PRECISION_COMPLEX_EXTENDED>>
{
  using type = typename format_traits<Id>::storage_type;
};

#if defined(SUNDIALS_HOST_HAVE_NATIVE_HALF)
template<>
struct host_compute_type<SUN_PRECISION_HALF>
{
  using type = _Float16;
};
#endif

#if defined(SUNDIALS_HOST_HAVE_NATIVE_BFLOAT16)
template<>
struct host_compute_type<SUN_PRECISION_BFLOAT16>
{
  using type = __bf16;
};
#endif

} // namespace detail

// Include the output format among IDs. The empty fold yields NONE.
template<op_kind Op, SUNPrecision... IDs>
inline constexpr SUNPrecision compute_for = []
{
  SUNPrecision result = SUN_PRECISION_NONE;
  ((result = join(result, detail::operand_compute<Op, IDs>())), ...);
  return result;
}();

// A host arithmetic type for a resolved compute ID. There is no type for
// COMPLEX_HALF (storage only) or for unprobed native narrow arithmetic.
template<SUNPrecision Id>
using compute_type = typename detail::host_compute_type<Id>::type;

} // namespace sundials::precision

#endif // SUNDIALS_SUNDIALS_PRECISION_HPP
