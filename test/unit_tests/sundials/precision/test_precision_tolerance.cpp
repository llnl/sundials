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

#include <iostream>

#include "sundials_precision_reference.hpp"

using namespace sundials::precision_test;

int main()
{
  int failures     = 0;
  const auto check = [&](bool pass, const char* name)
  {
    if (!pass)
    {
      ++failures;
      std::cerr << "FAIL: " << name << '\n';
    }
  };

  // Only the numerical metadata is needed; no registry or library link.
  const auto format = [](SUNPrecision id, SUNPrecisionDomain domain, int digits,
                         int min_exp, int max_exp, long double u)
  {
    SUNPrecisionDescriptor desc{};
    desc.id              = id;
    desc.domain          = domain;
    desc.mantissa_digits = digits;
    desc.min_exponent    = min_exp;
    desc.max_exponent    = max_exp;
    desc.unit_roundoff   = u;
    return desc;
  };
  const auto half = format(SUN_PRECISION_HALF, SUN_PRECISION_DOMAIN_REAL, 11,
                           -13, 16, 0x1p-11L);
  const auto complex_half = format(SUN_PRECISION_COMPLEX_HALF,
                                   SUN_PRECISION_DOMAIN_COMPLEX, 11, -13, 16,
                                   0x1p-11L);
  const auto single   = format(SUN_PRECISION_SINGLE, SUN_PRECISION_DOMAIN_REAL,
                               24, -125, 128, 0x1p-24L);
  const auto binary64 = format(SUN_PRECISION_DOUBLE, SUN_PRECISION_DOMAIN_REAL,
                               53, -1021, 1024, 0x1p-53L);

  const DoubleDouble one  = 1.0;
  const DoubleDouble max  = std::numeric_limits<double>::max();
  const DoubleDouble tiny = std::numeric_limits<double>::denorm_min();
  const DoubleDouble inf  = std::numeric_limits<double>::infinity();
  const DoubleDouble nan  = std::numeric_limits<double>::quiet_NaN();
  check(within(((one + 0x1p-54) + 0x1p-55) - one, 0x1.8p-54, 0.0),
        "TwoSum retains a series of low terms");
  check(within(DoubleDouble{1.0 + 0x1p-27} * (1.0 - 0x1p-27) - one, -0x1p-54, 0.0),
        "TwoProduct retains the FMA residual");
  check(within(max * 2.0 - max, max, 0.0),
        "intermediate product above DBL_MAX");
  check(within(tiny * 0.5 + tiny * 0.5, tiny, 0.0),
        "intermediate products below DBL_TRUE_MIN");
  check(within((max + 1.0) - max, one, 0.0),
        "cancellation across exponent range");
  check(within(Complex{max, max} * Complex{2.0, -2.0} + Complex{-4.0 * max, tiny},
               Complex{0.0, tiny}, 0.0),
        "complex component products cancel without overflow");
  check(within(abs(Complex{3.0 * tiny, 4.0 * tiny}), 5.0 * tiny, 0.0),
        "complex modulus avoids underflow");

  constexpr double half_ulp   = 0x1p-10;
  constexpr double half_floor = 0x1p-14;
  const double next_half      = 1.0 + half_ulp;
  const double two_half_ulps  = 1.0 + 2.0 * half_ulp;
  check(within(ulp(one - 0x1p-55, half), 0x1p-11, 0.0) &&
          within(ulp(one, half), half_ulp, 0.0) &&
          within(ulp(0.0, half), 0x1p-24, 0.0) &&
          within(ulp(65504.0, half), 32.0, 0.0) &&
          within(ulp(65536.0, half), 32.0, 0.0),
        "descriptor ULP at binade boundary, zero, and the top binade");
  check(within(0.5 * ulp(tiny, binary64) + 0.5 * ulp(tiny, binary64), tiny, 0.0),
        "half of a binary64 subnormal ULP stays nonzero");
  const auto real_bound = elementwise_bound(one, 1.0, half, single, 3);
  check(within(real_bound, half_ulp + half_floor + 3.0 * 0x1p-24, 0.0) &&
          within(next_half, one, real_bound) &&
          !within(two_half_ulps, one, real_bound),
        "real elementwise accepts 1 ULP, rejects 2 ULPs");
  check(!within(two_half_ulps, one, elementwise_bound(one, 0.0, half, half, 0)) &&
          within(two_half_ulps, one,
                 elementwise_bound(one, 0.0, half, half, 0, true)),
        "half division adds 2u times the reference magnitude");
  check(within(0.0, half_floor - 0x1p-24,
               elementwise_bound(half_floor - 0x1p-24, 0.0, half, single, 0)),
        "FTZ floor covers loss of a subnormal result");

  const Complex z{one, 0.0};
  const auto complex_bound = elementwise_bound(z, 0.0, complex_half, single, 0.0);
  check(within(Complex{next_half, half_ulp}, z, complex_bound) &&
          !within(Complex{two_half_ulps, 0.0}, z, complex_bound),
        "complex elementwise uses sqrt(2) store allowance and normwise error");
  check(within(elementwise_bound(Complex{0.75, 0.75}, 0.0, complex_half, single,
                                 0.0),
               complex_bound, 0.0),
        "complex ULP follows the modulus binade, not the component binades");
  const auto weights = complex_roundings(2, 1, 1);
  check(within(weights, 7.0 + std::sqrt(5.0), 0x1p-49) &&
          within(elementwise_bound(z, 1.0, complex_half, single, weights) -
                   complex_bound,
                 weights * 0x1p-24, 0x1p-100),
        "complex compute adds weighted rounding and scalar conversion");

  const auto midpoint  = one + 0.5 * half_ulp;
  const auto edge      = midpoint + half_floor;
  const auto past_edge = edge + 0x1p-60;
  check(within(one, midpoint, conversion_bound(midpoint, half)) &&
          within(next_half, midpoint, conversion_bound(midpoint, half)) &&
          !within(two_half_ulps, midpoint, conversion_bound(midpoint, half)),
        "conversion allows midpoint neighbors but not the next stored value");
  check(within(one, edge, conversion_bound(edge, half)) &&
          !within(one, past_edge, conversion_bound(past_edge, half)),
        "conversion boundary is inclusive and resolves the reference low part");

  const auto reduced = reduction_bound(one, 1.0, single, 1);
  check(within(reduced, 6.0 * 0x1p-24, 0.0) &&
          within(one + 3.0 * 0x1p-23, one, reduced) &&
          !within(one + 4.0 * 0x1p-23, one, reduced),
        "real reduction uses 2(n_eff + 2)uT");
  check(within(0x1p-22, 0.0, reduction_bound(0.0, 2.0, single, 1)) &&
          !within(0x1p-22, 0.0, reduction_bound(0.0, 0.0, single, 1)),
        "reduction scale accounts for cancellation");
  auto emulated          = single;
  emulated.id            = SUN_PRECISION_USER_MIN;
  emulated.unit_roundoff = 0x1p-23L;
  check(within(reduction_bound(one, 1.0, emulated, 1), 2.0 * reduced, 0.0),
        "emulated compute uses its declared unit roundoff");
  check(within(reduction_bound(z, 1.0, single, 1),
               6.0 * std::sqrt(5.0) * 0x1p-24, 0x1p-72) &&
          within(reduction_bound(one, 1.0, single, 1, Reduction::complex_norm,
                                 true),
                 8.0 * 0x1p-24, 0.0) &&
          within(complex_max_norm_bound(one, single), 2.0 * 0x1p-24, 0.0),
        "complex dot, modulus, and square root allowances");

  check(within(max, -max, 2.0 * max) && !within(max, -max, max) &&
          !within(inf, 2.0 * max, 2.0 * max) &&
          !within(Complex{max, max}, Complex{}, max) &&
          within(Complex{max, max}, Complex{}, 2.0 * max),
        "finite errors and bounds beyond binary64 range stay finite");
  check(within(-0.0, 0.0, 0.0) && within(inf, inf, 0.0) &&
          !within(inf, -inf, 0.0) && !within(nan, nan, 0.0) &&
          !within(one, one, inf) && !within(one, one, -1.0) &&
          !within(Complex{inf, one}, Complex{inf, 0.0}, 2.0) &&
          !within(one, one, elementwise_bound(one, -1.0, half, single, 0)) &&
          !within(one, one, conversion_bound(one, SUNPrecisionDescriptor{})),
        "special values and invalid bounds cannot pass accidentally");

  return failures != 0;
}
