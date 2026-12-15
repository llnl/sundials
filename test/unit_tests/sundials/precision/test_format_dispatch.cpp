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

#include <algorithm>
#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <type_traits>

#include <sundials/precision/sundials_format_dispatch.hpp>

namespace sp = sundials::precision;

using formats =
  sp::format_list<SUN_PRECISION_HALF, SUN_PRECISION_COMPLEX_HALF, SUN_PRECISION_DOUBLE>;
using singleton = sp::format_list<SUN_PRECISION_DOUBLE>;

#define CHECK(...)                                                           \
  do {                                                                       \
    if (!(__VA_ARGS__))                                                      \
    {                                                                        \
      std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #__VA_ARGS__); \
      std::abort();                                                          \
    }                                                                        \
  }                                                                          \
  while (false)

void check_dispatch()
{
  int calls             = 0;
  SUNPrecision selected = SUN_PRECISION_NONE;
  auto visit            = [&](auto id) -> SUNErrCode
  {
    using tag_type = decltype(id);
    static_assert(
      std::is_same_v<tag_type, std::integral_constant<SUNPrecision, tag_type::value>>);
    ++calls;
    selected = tag_type::value;
    return selected == SUN_PRECISION_DOUBLE ? SUN_ERR_ARG_OUTOFRANGE
                                            : SUN_SUCCESS;
  };

  for (SUNPrecision tag :
       {SUN_PRECISION_HALF, SUN_PRECISION_COMPLEX_HALF, SUN_PRECISION_DOUBLE})
  {
    calls               = 0;
    selected            = SUN_PRECISION_NONE;
    const auto expected = tag == SUN_PRECISION_DOUBLE ? SUN_ERR_ARG_OUTOFRANGE
                                                      : SUN_SUCCESS;
    CHECK(sp::dispatch<formats>(tag, visit) == expected);
    CHECK(calls == 1 && selected == tag);
    CHECK(sp::dispatch_known<formats>(tag, visit) == expected);
    CHECK(calls == 2 && selected == tag);
  }

  CHECK(sp::dispatch_known<singleton>(SUN_PRECISION_DOUBLE, visit) ==
        SUN_ERR_ARG_OUTOFRANGE);
  CHECK(calls == 3 && selected == SUN_PRECISION_DOUBLE);
  for (SUNPrecision tag : {SUN_PRECISION_SINGLE, SUN_PRECISION_USER_MIN})
  {
    CHECK(sp::dispatch<formats>(tag, visit) == SUN_ERR_ARG_INCOMPATIBLE);
    CHECK(calls == 3 && selected == SUN_PRECISION_DOUBLE);
  }
}

constexpr std::size_t chunk_size = 4;
constexpr std::size_t length     = chunk_size + 1;
constexpr std::array<double, length> values{1.0, -2.0, 0.5, -4.0, 8.0};

template<class Compute>
constexpr auto load = sp::load_chunk<chunk_size, Compute, formats>;

template<class Compute>
constexpr auto store = sp::store_chunk<chunk_size, Compute, formats>;

template<SUNPrecision Id, class Compute, class Storage>
void check_chunks(const std::array<Compute, length>& input,
                  const std::array<Storage, length>& encoded)
{
  constexpr std::size_t width = sizeof(Storage);
  constexpr Compute sentinel  = Compute{-99};
  using buffer                = std::array<unsigned char, length * width + 2>;
  alignas(sp::format_traits<Id>::alignment) buffer source{};
  // The leading guard byte puts the storage deliberately off alignment.
  std::memcpy(source.data() + 1, encoded.data(), length * width);

  for (std::size_t count :
       {std::size_t{0}, std::size_t{1}, chunk_size - 1, chunk_size, length})
  {
    alignas(sp::format_traits<Id>::alignment) buffer stored;
    stored.fill(0xa5);
    buffer expected = stored;
    std::memcpy(expected.data() + 1, encoded.data(), count * width);
    std::array<Compute, length + 2> loaded;
    loaded.fill(sentinel);

    const std::size_t first = std::min(count, chunk_size);
    CHECK(load<Compute>(Id, source.data() + 1, loaded.data() + 1, first) ==
          SUN_SUCCESS);
    CHECK(store<Compute>(Id, input.data(), stored.data() + 1, first) ==
          SUN_SUCCESS);
    if (count > first)
    {
      CHECK(load<Compute>(Id, source.data() + 1 + first * width,
                          loaded.data() + 1 + first,
                          count - first) == SUN_SUCCESS);
      CHECK(store<Compute>(Id, input.data() + first,
                           stored.data() + 1 + first * width,
                           count - first) == SUN_SUCCESS);
    }

    CHECK(stored == expected);
    CHECK(loaded.front() == sentinel && loaded.back() == sentinel);
    for (std::size_t i = 0; i < length; ++i)
    {
      CHECK(loaded[i + 1] == (i < count ? input[i] : sentinel));
    }
  }
}

void check_rejected_chunks()
{
  constexpr std::array<double, length> unchanged{};
  auto loaded = unchanged;
  auto stored = unchanged;
  for (SUNPrecision tag : {SUN_PRECISION_SINGLE, SUN_PRECISION_USER_MIN})
  {
    CHECK(load<double>(tag, values.data(), loaded.data(), 1) ==
          SUN_ERR_ARG_INCOMPATIBLE);
    CHECK(store<double>(tag, values.data(), stored.data(), 1) ==
          SUN_ERR_ARG_INCOMPATIBLE);
    CHECK(loaded == unchanged && stored == unchanged);
  }
  const std::uint16_t complex_half[2] = {0x3c00, 0xc000};
  const std::complex<double> complex_value{1, -2};
  CHECK(load<double>(SUN_PRECISION_COMPLEX_HALF, complex_half, loaded.data(),
                     1) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(store<std::complex<double>>(SUN_PRECISION_DOUBLE, &complex_value,
                                    stored.data(), 1) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(loaded == unchanged && stored == unchanged);

  CHECK(load<double>(SUN_PRECISION_DOUBLE, values.data(), loaded.data(),
                     length) == SUN_ERR_ARG_OUTOFRANGE);
  CHECK(store<double>(SUN_PRECISION_DOUBLE, values.data(), stored.data(),
                      length) == SUN_ERR_ARG_OUTOFRANGE);
  CHECK(loaded == unchanged && stored == unchanged);

  CHECK(load<double>(SUN_PRECISION_DOUBLE, nullptr, nullptr, 0) == SUN_SUCCESS);
  CHECK(store<double>(SUN_PRECISION_DOUBLE, nullptr, nullptr, 0) == SUN_SUCCESS);
  CHECK(load<double>(SUN_PRECISION_SINGLE, nullptr, nullptr, 0) ==
        SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(store<double>(SUN_PRECISION_SINGLE, nullptr, nullptr, 0) ==
        SUN_ERR_ARG_INCOMPATIBLE);
}

void check_real_promotion()
{
  const std::uint16_t half = 0xc000;
  std::complex<double> value;
  CHECK(load<std::complex<double>>(SUN_PRECISION_HALF, &half, &value, 1) ==
        SUN_SUCCESS);
  CHECK(value == std::complex<double>(-2, 0));

  std::uint16_t encoded[2] = {0, 0xffff};
  CHECK(store<double>(SUN_PRECISION_COMPLEX_HALF, values.data(), encoded, 1) ==
        SUN_SUCCESS);
  CHECK(encoded[0] == 0x3c00 && encoded[1] == 0);
}

int main()
{
  check_dispatch();
  constexpr std::array<std::uint16_t, length> half_bits{0x3c00, 0xc000, 0x3800,
                                                        0xc400, 0x4800};
  check_chunks<SUN_PRECISION_HALF>(values, half_bits);
  check_chunks<SUN_PRECISION_DOUBLE>(values, values);
  using raw_complex = std::uint16_t[2];
  constexpr std::array<std::complex<double>, length> complex_values{
    {{1, -2}, {2, 1}, {-2, 0.5}, {0.5, 2}, {-1, -0.5}}};
  constexpr std::array<raw_complex, length> complex_bits{{{0x3c00, 0xc000},
                                                          {0x4000, 0x3c00},
                                                          {0xc000, 0x3800},
                                                          {0x3800, 0x4000},
                                                          {0xbc00, 0xb800}}};
  check_chunks<SUN_PRECISION_COMPLEX_HALF>(complex_values, complex_bits);
  check_rejected_chunks();
  check_real_promotion();
}
