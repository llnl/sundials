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

#ifndef SUNDIALS_FORMAT_DISPATCH_HPP
#define SUNDIALS_FORMAT_DISPATCH_HPP

#include <cstddef>
#include <type_traits>
#include <utility>

#include <sundials/sundials_errors.h>
#include <sundials/sundials_precision.hpp>

namespace sundials::precision {

template<SUNPrecision... Ids>
struct format_list
{};

namespace detail {

template<SUNPrecision Id>
using format_id = std::integral_constant<SUNPrecision, Id>;

template<class List>
struct format_dispatch;

template<SUNPrecision... Ids>
struct format_dispatch<format_list<Ids...>>
{
  template<class F>
  static SUNErrCode checked(SUNPrecision tag, F&& f)
  {
    SUNErrCode status = SUN_ERR_ARG_INCOMPATIBLE;
    (void)((tag == Ids && (status = std::forward<F>(f)(format_id<Ids>{}), true)) ||
           ...);
    return status;
  }

  template<class F>
  static SUNErrCode known(SUNPrecision tag, F&& f)
  {
    if constexpr (sizeof...(Ids) == 1)
    {
      return (std::forward<F>(f)(format_id<Ids>{}), ...);
    }
    else { return checked(tag, std::forward<F>(f)); }
  }
};

template<class T>
inline constexpr SUNPrecisionDomain chunk_domain =
  is_complex<std::remove_cv_t<T>>::value ? SUN_PRECISION_DOMAIN_COMPLEX
                                         : SUN_PRECISION_DOMAIN_REAL;

} // namespace detail

// Call f once for the matching ID and return its SUNErrCode. A tag not in List
// returns SUN_ERR_ARG_INCOMPATIBLE without calling f.
template<class List, class F>
SUNErrCode dispatch(SUNPrecision tag, F&& f)
{
  return detail::format_dispatch<List>::checked(tag, std::forward<F>(f));
}

// Precondition: tag is already known to be in List. For a singleton List,
// tag is ignored and f is called directly with the sole ID, without a check.
template<class List, class F>
SUNErrCode dispatch_known(SUNPrecision tag, F&& f)
{
  return detail::format_dispatch<List>::known(tag, std::forward<F>(f));
}

// Host-only chunk transfers. The storage buffer may be unaligned; traits
// handle its byte representation. Real values may be promoted to complex;
// complex-to-real projection must be explicit. Transfer exactly count
// elements; count > N returns
// SUN_ERR_ARG_OUTOFRANGE. A zero count still validates the tag and domain
// but does not access either buffer, so both pointers may be null.
template<std::size_t N, class Compute, class List>
SUNErrCode load_chunk(SUNPrecision tag, const void* source,
                      Compute* destination, std::size_t count)
{
  if (count > N) { return SUN_ERR_ARG_OUTOFRANGE; }

  const auto load = [&](auto id) -> SUNErrCode
  {
    using traits = format_traits<decltype(id)::value>;
    if constexpr (traits::domain == SUN_PRECISION_DOMAIN_REAL ||
                  detail::chunk_domain<Compute> == SUN_PRECISION_DOMAIN_COMPLEX)
    {
      const auto* bytes = static_cast<const std::byte*>(source);
      for (std::size_t i = 0; i < count; ++i)
      {
        destination[i] = traits::template load<Compute>(bytes + i * traits::bytes);
      }
      return SUN_SUCCESS;
    }
    else { return SUN_ERR_ARG_INCOMPATIBLE; }
  };
  return dispatch<List>(tag, load);
}

template<std::size_t N, class Compute, class List>
SUNErrCode store_chunk(SUNPrecision tag, const Compute* source,
                       void* destination, std::size_t count)
{
  if (count > N) { return SUN_ERR_ARG_OUTOFRANGE; }

  const auto store = [&](auto id) -> SUNErrCode
  {
    using traits = format_traits<decltype(id)::value>;
    if constexpr (detail::chunk_domain<Compute> == SUN_PRECISION_DOMAIN_REAL ||
                  traits::domain == SUN_PRECISION_DOMAIN_COMPLEX)
    {
      auto* bytes = static_cast<std::byte*>(destination);
      for (std::size_t i = 0; i < count; ++i)
      {
        traits::template store<Compute>(bytes + i * traits::bytes, source[i]);
      }
      return SUN_SUCCESS;
    }
    else { return SUN_ERR_ARG_INCOMPATIBLE; }
  };
  return dispatch<List>(tag, store);
}

} // namespace sundials::precision

#endif
