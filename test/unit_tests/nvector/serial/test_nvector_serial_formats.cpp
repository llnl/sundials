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
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <string_view>
#include <type_traits>

#include <nvector/nvector_serial.h>
#include <sundials/sundials_nvector.hpp>
#include <sundials/sundials_nvector_senswrapper.h>

#include "../../sundials/precision/sundials_precision_reference.hpp"

#define CHECK(condition)                                                   \
  do {                                                                     \
    if (!(condition))                                                      \
    {                                                                      \
      std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); \
      return false;                                                        \
    }                                                                      \
  }                                                                        \
  while (0)

using Vector = std::unique_ptr<N_Vector_, decltype(&N_VDestroy)>;

template<class T, std::size_t N>
Vector borrow(SUNContext ctx, SUNPrecision precision, T (&data)[N])
{
  return Vector(N_VMakeWithPrecision_Serial(N, precision, data, ctx), N_VDestroy);
}

bool near(sunrealtype actual, long double expected)
{
  return std::abs(actual - expected) <=
         4 * std::numeric_limits<sunrealtype>::epsilon() * std::abs(expected);
}

bool test_mixed_batch(SUNContext ctx, sunbooleantype enabled)
{
  float a[]    = {2, -4}, b[2]{}, c[2]{};
  double d[]   = {8, 2}, e[2]{}, f[2]{};
  auto narrow  = borrow(ctx, SUN_PRECISION_SINGLE, a);
  auto wide    = borrow(ctx, SUN_PRECISION_DOUBLE, d);
  auto z1      = borrow(ctx, SUN_PRECISION_SINGLE, b);
  auto z2      = borrow(ctx, SUN_PRECISION_DOUBLE, e);
  auto z3      = borrow(ctx, SUN_PRECISION_SINGLE, c);
  auto z4      = borrow(ctx, SUN_PRECISION_DOUBLE, f);
  const auto x = narrow.get(), y = wide.get();
  for (auto v : {x, y, z1.get(), z2.get(), z3.get(), z4.get()})
  {
    CHECK(v && N_VEnableFusedOps_Serial(v, enabled) == SUN_SUCCESS);
  }

  // The first pair is homogeneous; the second mixes widths.
  N_Vector X[] = {y, y}, Y[] = {y, x}, Z[] = {z2.get(), z1.get()};
  sunscalartype coeff[] = {2, -1}, dots[2]{};
  sunrealtype norms[2]{};
  CHECK(N_VLinearCombination(2, coeff, Y, Z[1]) == SUN_SUCCESS);
  CHECK(b[0] == 14 && b[1] == 8);
  CHECK(N_VScaleAddMulti(2, coeff, y, Y, Z) == SUN_SUCCESS);
  CHECK(e[0] == 24 && e[1] == 6 && b[0] == -6 && b[1] == -6);
  CHECK(N_VDotProdMulti(2, y, Y, dots) == SUN_SUCCESS);
  CHECK(dots[0] == sunscalartype(68) && dots[1] == sunscalartype(8));
  dots[0] = dots[1] = 0;
  CHECK(N_VDotProdMultiLocal(2, y, Y, dots) == SUN_SUCCESS);
  CHECK(dots[0] == sunscalartype(68) && dots[1] == sunscalartype(8));

  CHECK(N_VLinearSumVectorArray(2, 2, X, -1, Y, Z) == SUN_SUCCESS);
  CHECK(e[0] == 8 && e[1] == 2 && b[0] == 14 && b[1] == 8);
  CHECK(N_VScaleVectorArray(2, coeff, X, Z) == SUN_SUCCESS);
  CHECK(e[0] == 16 && e[1] == 4 && b[0] == -8 && b[1] == -2);
  CHECK(N_VConstVectorArray(2, 3, Z) == SUN_SUCCESS);
  CHECK(e[0] == 3 && e[1] == 3 && b[0] == 3 && b[1] == 3);
  CHECK(N_VWrmsNormVectorArray(2, X, Y, norms) == SUN_SUCCESS);
  CHECK(near(norms[0], std::sqrt(2056.0L)) && near(norms[1], std::sqrt(160.0L)));
  CHECK(N_VWrmsNormMaskVectorArray(2, X, Y, x, norms) == SUN_SUCCESS);
  CHECK(near(norms[0], std::sqrt(2048.0L)) && near(norms[1], std::sqrt(128.0L)));

  N_Vector second[] = {x, y}, outputs[] = {z4.get(), z3.get()};
  N_Vector* inputs2d[]  = {Y, second};
  N_Vector* outputs2d[] = {Z, outputs};
  CHECK(N_VScaleAddMultiVectorArray(2, 2, coeff, X, inputs2d, outputs2d) ==
        SUN_SUCCESS);
  CHECK(e[0] == 24 && e[1] == 6 && b[0] == 18 && b[1] == 0);
  CHECK(f[0] == -6 && f[1] == -6 && c[0] == 0 && c[1] == 0);
  CHECK(N_VLinearCombinationVectorArray(2, 2, coeff, inputs2d, Z) == SUN_SUCCESS);
  CHECK(e[0] == 14 && e[1] == 8 && b[0] == -4 && b[1] == -10);

  // In-place combination with the first operand as the output.
  N_Vector alias[] = {x, y};
  CHECK(N_VLinearCombination(2, coeff, alias, x) == SUN_SUCCESS);
  CHECK(a[0] == -4 && a[1] == -10 && d[0] == 8 && d[1] == 2);
  CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);
  return true;
}

bool test_mixed_widths(SUNContext ctx)
{
  namespace ref = sundials::precision_test;
  float a[]     = {2, -4}, out[2]{};
  double b[]    = {8, 2};
  auto narrow   = borrow(ctx, SUN_PRECISION_SINGLE, a);
  if (!narrow)
  {
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
    return true;
  }
  auto wide = borrow(ctx, SUN_PRECISION_DOUBLE, b);
  if (!wide)
  {
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
    return true;
  }
  auto dest = borrow(ctx, SUN_PRECISION_SINGLE, out);
  CHECK(dest);
  const auto x = narrow.get(), y = wide.get(), z = dest.get();
  const auto matches = [&](float first, float second)
  { return out[0] == first && out[1] == second; };

  N_VLinearSum(2, x, 1, y, z);
  CHECK(matches(12, -6));
  N_VProd(x, y, z);
  CHECK(matches(16, -8));
  N_VDiv(x, y, z);
  CHECK(matches(0.25f, -2));
  N_VScale(-2, y, z);
  CHECK(matches(-16, -4));
  N_VAbs(y, z);
  CHECK(matches(8, 2));
  N_VInv(y, z);
  CHECK(matches(0.125f, 0.5f));
  N_VAddConst(y, 1, z);
  CHECK(matches(9, 3));
  N_VCompare(3, y, z);
  CHECK(matches(1, 0));
  CHECK(N_VInvTest(y, z) && matches(0.125f, 0.5f));
  CHECK(N_VInvTestLocal(y, z) && matches(0.125f, 0.5f));
  b[0] = 2;
  CHECK(!N_VConstrMask(y, x, z) && matches(0, 1));
  CHECK(!N_VConstrMaskLocal(y, x, z) && matches(0, 1));
  b[0] = 8;
  CHECK(N_VMinQuotient(x, y) == -2 && N_VMinQuotientLocal(x, y) == -2);
  CHECK(N_VMaxNorm(y) == 8 && N_VMaxNormLocal(y) == 8);
  CHECK(N_VL1Norm(x) == 6 && N_VL1NormLocal(x) == 6);
  CHECK(N_VMin(x) == -4 && N_VMinLocal(x) == -4);
  CHECK(near(N_VWrmsNorm(x, y), std::sqrt(160.0L)));
  CHECK(near(N_VWrmsNormMask(x, y, x), std::sqrt(128.0L)));
  CHECK(near(N_VWL2Norm(x, y), std::sqrt(320.0L)));
  CHECK(N_VWSqrSumLocal(x, y) == 320 && N_VWSqrSumMaskLocal(x, y, x) == 256);
  sunrealtype dot = 0;
  CHECK(N_VDotProdReal(x, y, &dot) == SUN_SUCCESS && dot == 8);
  dot = 0;
  CHECK(N_VDotProdLocalReal(x, y, &dot) == SUN_SUCCESS && dot == 8);
  sunscalartype scalar{};
  CHECK(N_VDotProd(x, y, &scalar) == SUN_SUCCESS && scalar == sunscalartype(8));
  scalar = 0;
  CHECK(N_VDotProdLocal(x, y, &scalar) == SUN_SUCCESS &&
        scalar == sunscalartype(8));

  const auto& single = *SUNPrecision_GetDescriptor(ctx, SUN_PRECISION_SINGLE);
  const auto& dbl    = *SUNPrecision_GetDescriptor(ctx, SUN_PRECISION_DOUBLE);
  // The residual survives wider compute even though the destination is single.
  a[0] = -1;
  b[0] = 1 + 0x1p-30;
  N_VLinearSum(1, x, 1, y, z);
  CHECK(ref::within(out[0], 0x1p-30,
                    ref::elementwise_bound(0x1p-30, 2 + 0x1p-30, single, dbl, 3)));

  // Just above the single rounding midpoint: loading in single too early
  // (before adding the residual) or storing a truncated result is observable.
  a[0] = 0x1p-30f;
  b[0] = 1 + 0x1p-24;
  N_VLinearSum(1, x, 1, y, z);
  const double expected = 1 + 0x1p-24 + 0x1p-30;
  CHECK(ref::within(out[0], expected, ref::conversion_bound(expected, single)));
  CHECK(out[0] == std::nextafter(1.0f, 2.0f));

  // Fusing the three terms avoids rounding the partial sum to the output width.
  CHECK(N_VEnableFusedOps_Serial(z, SUNTRUE) == SUN_SUCCESS);
  N_Vector terms[]      = {y, x, y};
  sunscalartype coeff[] = {1, 1, -1};
  CHECK(N_VLinearCombination(3, coeff, terms, z) == SUN_SUCCESS);
  const auto bound = ref::elementwise_bound(0x1p-30, 2 * expected, single, dbl,
                                            5);
  CHECK(ref::within(out[0], 0x1p-30, bound));
  CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);
  return test_mixed_batch(ctx, SUNTRUE) && test_mixed_batch(ctx, SUNFALSE);
}

bool test_scalar_carrying_width(SUNContext ctx)
{
  if constexpr (std::numeric_limits<sunrealtype>::digits <=
                std::numeric_limits<float>::digits)
  {
    return true;
  }

  // Rounding the coefficient to single before multiplying differs from
  // evaluating the product in working precision. Scalar-carrying operations
  // use the operands' scalar minima rather than the working real type.
  constexpr float input             = 0x1.ef7c8ep-1f;
  constexpr sunrealtype coefficient = 0x1.6c5f211p+0;
  float data[] = {input}, out[] = {0};
  auto x = borrow(ctx, SUN_PRECISION_SINGLE, data);
  if (!x)
  {
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
    return true;
  }
  auto z = borrow(ctx, SUN_PRECISION_SINGLE, out);
  CHECK(z);
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  const sunscalartype c{coefficient, 0};
#else
  const sunscalartype c = coefficient;
#endif
  N_VScale(c, x.get(), z.get());

  volatile float narrowed = static_cast<float>(coefficient);
  const float expected    = narrowed * input;
  const float wide = static_cast<float>(static_cast<double>(coefficient) * input);
  CHECK(expected != wide);
  CHECK(out[0] == expected);
  CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);
  return true;
}

bool test_working_reduction(SUNContext ctx)
{
  if constexpr (std::numeric_limits<sunrealtype>::digits <=
                std::numeric_limits<float>::digits)
  {
    return true;
  }
  float terms[] = {0x1p24f, 1, -0x1p24f}, ones[] = {1, 1, 1};
  auto x = borrow(ctx, SUN_PRECISION_SINGLE, terms);
  if (!x)
  {
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
    return true;
  }
  auto y = borrow(ctx, SUN_PRECISION_SINGLE, ones);
  CHECK(y);
  namespace ref    = sundials::precision_test;
  const auto& work = *SUNPrecision_GetDescriptor(ctx, SUN_PRECISION_WORKING);
  const auto bound = ref::reduction_bound(1.0, 0x1p25 + 1, work, 3);
  sunrealtype dot  = 0;
  CHECK(N_VDotProdReal(x.get(), y.get(), &dot) == SUN_SUCCESS);
  CHECK(ref::within(static_cast<double>(dot), 1.0, bound));

  // Complex reductions accumulate real and imaginary components in the
  // working complex type, not in the single-precision storage type.
  suncomplexfloat cterms[] = {{0x1p24f, 0x1p24f}, {1, 1}, {-0x1p24f, -0x1p24f}};
  suncomplexfloat cones[]  = {{1, 0}, {1, 0}, {1, 0}};
  auto cx                  = borrow(ctx, SUN_PRECISION_COMPLEX_SINGLE, cterms);
  if (!cx)
  {
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
    return true;
  }
  auto cy = borrow(ctx, SUN_PRECISION_COMPLEX_SINGLE, cones);
  CHECK(cy);

  suncomplextype cdot{};
  CHECK(N_VDotProdComplex(cx.get(), cy.get(), &cdot) == SUN_SUCCESS);
  CHECK(cdot == suncomplextype(1, -1));
  cdot = {};
  CHECK(N_VDotProdLocalComplex(cx.get(), cy.get(), &cdot) == SUN_SUCCESS);
  CHECK(cdot == suncomplextype(1, -1));

  // Multi-dot conjugates the entries of Y rather than x.
  N_Vector Y[] = {cy.get(), cy.get()};
  suncomplextype mdots[2]{};
  CHECK(N_VDotProdMultiComplex(2, cx.get(), Y, mdots) == SUN_SUCCESS);
  CHECK(mdots[0] == suncomplextype(1, 1) && mdots[1] == suncomplextype(1, 1));
  mdots[0] = mdots[1] = {};
  CHECK(N_VDotProdMultiLocalComplex(2, cx.get(), Y, mdots) == SUN_SUCCESS);
  CHECK(mdots[0] == suncomplextype(1, 1) && mdots[1] == suncomplextype(1, 1));
  return true;
}

bool test_complex_scale_projection(SUNContext ctx)
{
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  float data[] = {2, -4}, out[] = {0, 0};
  auto x = borrow(ctx, SUN_PRECISION_SINGLE, data);
  if (!x)
  {
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
    return true;
  }
  auto z = borrow(ctx, SUN_PRECISION_SINGLE, out);
  CHECK(z);

  // The regular scalar API carries sunscalartype. Real storage applies the
  // real component rather than rejecting the coefficient.
  N_VScale(sunscalartype{2, 1}, x.get(), z.get());
  CHECK(out[0] == 4 && out[1] == -8);
  CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);
#else
  (void)ctx;
#endif
  return true;
}

SUNComplexCoefficient complex_coefficient(sunrealtype real, sunrealtype imag)
{
#if defined(_MSC_VER)
  return SUNComplexCoefficient{{real, imag}};
#else
  SUNComplexCoefficient c;
  __real__ c = real;
  __imag__ c = imag;
  return c;
#endif
}

bool test_complex_ops(SUNContext ctx, N_Vector x, N_Vector y, N_Vector r,
                      N_Vector z)
{
  using C = suncomplexfloat;
  std::array<C, 2> out1{}, out2{}, out3{};
  const auto make_output = [&](auto& out)
  {
    return Vector(N_VMakeWithPrecision_Serial(2, SUN_PRECISION_COMPLEX_SINGLE,
                                              out.data(), ctx),
                  N_VDestroy);
  };
  auto z1 = make_output(out1), z2 = make_output(out2), z3 = make_output(out3);
  CHECK(z1 && z2 && z3);
  const auto out      = sundials::GetArrayPointer<C>(z);
  const auto real_out = sundials::GetArrayPointer<float>(r);
  const auto matches  = [&](C first, C second)
  { return out[0] == first && out[1] == second; };
  const auto i = complex_coefficient(0, 1), two = complex_coefficient(2, 0);

  CHECK(N_VConstComplex(i, z) == SUN_SUCCESS && matches({0, 1}, {0, 1}));
  CHECK(N_VAddConstComplex(x, i, z) == SUN_SUCCESS && matches({2, 1}, {-4, 1}));
  CHECK(N_VScaleComplex(i, y, z) == SUN_SUCCESS && matches({-4, 3}, {2, 1}));
  CHECK(N_VLinearSumComplex(i, x, two, y, z) == SUN_SUCCESS &&
        matches({6, 10}, {2, -8}));

  N_Vector X[] = {x, y}, Y[] = {y, x}, Z[] = {z, z1.get()};
  suncomplextype a[] = {{0, 1}, {2, 0}};
  CHECK(N_VLinearCombinationComplex(2, a, X, z) == SUN_SUCCESS &&
        matches({6, 10}, {2, -8}));
  CHECK(N_VScaleAddMultiComplex(2, a, x, X, Z) == SUN_SUCCESS);
  CHECK(matches({2, 2}, {-4, -4}) && out1[0] == C(7, 4) && out1[1] == C(-7, -2));
  CHECK(N_VConstVectorArrayComplex(2, i, Z) == SUN_SUCCESS);
  CHECK(matches({0, 1}, {0, 1}) && out1[0] == C(0, 1) && out1[1] == C(0, 1));
  CHECK(N_VScaleVectorArrayComplex(2, a, X, Z) == SUN_SUCCESS);
  CHECK(matches({0, 2}, {0, -4}) && out1[0] == C(6, 8) && out1[1] == C(2, -4));
  CHECK(N_VLinearSumVectorArrayComplex(2, i, X, two, Y, Z) == SUN_SUCCESS);
  CHECK(matches({6, 10}, {2, -8}) && out1[0] == C(0, 3) && out1[1] == C(-6, 1));

  // Nested arrays are indexed [sum][vector], not [vector][sum].
  N_Vector next[]     = {z2.get(), z3.get()};
  N_Vector* inputs[]  = {Y, X};
  N_Vector* outputs[] = {Z, next};
  CHECK(N_VScaleAddMultiVectorArrayComplex(2, 2, a, X, inputs, outputs) ==
        SUN_SUCCESS);
  CHECK(matches({3, 6}, {1, -6}) && out1[0] == C(-2, 3) && out1[1] == C(-2, 1));
  CHECK(out2[0] == C(6) && out2[1] == C(-12) && out3[0] == C(9, 12) &&
        out3[1] == C(3, -6));
  std::swap(inputs[0], inputs[1]);
  CHECK(N_VLinearCombinationVectorArrayComplex(2, 2, a, inputs, Z) == SUN_SUCCESS);
  CHECK(matches({6, 10}, {2, -8}) && out1[0] == C(0, 3) && out1[1] == C(-6, 1));
  CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);

  // No output may change when only the last nested destination is incompatible.
  next[1]     = r;
  real_out[0] = 17;
  real_out[1] = 19;
  CHECK(N_VScaleAddMultiVectorArrayComplex(2, 2, a, X, inputs, outputs) ==
        SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(matches({6, 10}, {2, -8}) && out1[0] == C(0, 3) && out1[1] == C(-6, 1));
  CHECK(out2[0] == C(6) && out2[1] == C(-12));
  CHECK(real_out[0] == 17 && real_out[1] == 19);
  (void)SUNContext_GetLastError(ctx);
  CHECK(N_VScaleComplex(complex_coefficient(2, 1), x, r) == SUN_SUCCESS);
  CHECK(real_out[0] == 4 && real_out[1] == -8);

  // Single dots conjugate x; multi-dots conjugate the entries of X instead.
  for (auto dot : {N_VDotProdComplex, N_VDotProdLocalComplex})
  {
    suncomplextype result{};
    CHECK(dot(x, y, &result) == SUN_SUCCESS && result == suncomplextype(2, 16));
    CHECK(dot(y, x, &result) == SUN_SUCCESS && result == suncomplextype(2, -16));
  }
  for (auto dot : {N_VDotProdMultiComplex, N_VDotProdMultiLocalComplex})
  {
    suncomplextype result[2]{};
    CHECK(dot(2, x, X, result) == SUN_SUCCESS);
    CHECK(result[0] == suncomplextype(20) && result[1] == suncomplextype(2, -16));
  }
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  // Dispatch the mixed dot through the legacy working-real constructor, too.
  sunscalartype working_data[] = {2, -4};
  Vector working(N_VMake_Serial(2, working_data, ctx), N_VDestroy);
  CHECK(working);
  suncomplextype mixed{};
  CHECK(N_VDotProdComplex(y, working.get(), &mixed) == SUN_SUCCESS &&
        mixed == suncomplextype(2, -16));
  for (auto dot : {N_VDotProd, N_VDotProdLocal})
  {
    sunscalartype result = 17;
    CHECK(dot(x, y, &result) == SUN_ERR_ARG_INCOMPATIBLE && result == 17);
    (void)SUNContext_GetLastError(ctx);
  }
  for (auto dot : {N_VDotProdMulti, N_VDotProdMultiLocal})
  {
    sunscalartype result[] = {17, 19};
    CHECK(dot(2, x, X, result) == SUN_ERR_ARG_INCOMPATIBLE);
    CHECK(result[0] == 17 && result[1] == 19);
    (void)SUNContext_GetLastError(ctx);
  }
#endif
  CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);
  return true;
}

bool test_mixed_domains(SUNContext ctx)
{
  float a[] = {2, -4}, b[] = {17, 19};
  suncomplexfloat c[] = {{3, 4}, {1, -2}}, d[2]{};
  auto real           = borrow(ctx, SUN_PRECISION_SINGLE, a);
  if (!real)
  {
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
    return true;
  }
  auto complex = borrow(ctx, SUN_PRECISION_COMPLEX_SINGLE, c);
  if (!complex)
  {
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
    return true;
  }
  auto real_dest    = borrow(ctx, SUN_PRECISION_SINGLE, b);
  auto complex_dest = borrow(ctx, SUN_PRECISION_COMPLEX_SINGLE, d);
  CHECK(real_dest && complex_dest);
  const auto x = real.get(), y = complex.get();
  const auto r = real_dest.get(), z = complex_dest.get();
  N_VLinearSum(2, x, 1, y, z);
  CHECK(d[0] == suncomplexfloat(7, 4) && d[1] == suncomplexfloat(-7, -2));
  N_VLinearSum(2, x, 1, y, r);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(b[0] == 17 && b[1] == 19);
  N_VProd(x, y, r);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
  N_VScale(1, y, r);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(b[0] == 17 && b[1] == 19);
  N_VAbs(y, r);
  CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);
  CHECK(b[0] == 5 && b[1] == std::sqrt(5.0f));
  sunrealtype dot = 0;
  CHECK(N_VDotProdReal(x, y, &dot) == SUN_SUCCESS && dot == 2);

  sunscalartype coeff[] = {2, 1};
  N_Vector operands[] = {x, y}, outputs[] = {r, z};
  for (auto enabled : {SUNFALSE, SUNTRUE})
  {
    CHECK(N_VEnableFusedOps_Serial(x, enabled) == SUN_SUCCESS);
    CHECK(N_VScaleAddMulti(2, coeff, x, operands, outputs) == SUN_SUCCESS);
    CHECK(b[0] == 6 && b[1] == -12);
    CHECK(d[0] == suncomplexfloat(5, 4) && d[1] == suncomplexfloat(-3, -2));
  }

  b[0] = 17;
  b[1] = 19;
  N_VConst(9, z);
  // The first result is valid; the later destination cannot hold complex data.
  std::swap(outputs[0], outputs[1]);
  CHECK(N_VScaleAddMulti(2, coeff, x, operands, outputs) ==
        SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(d[0] == suncomplexfloat(9) && d[1] == suncomplexfloat(9));
  CHECK(b[0] == 17 && b[1] == 19);
  (void)SUNContext_GetLastError(ctx);

#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
  sunscalartype scalar{};
  CHECK(N_VDotProd(x, y, &scalar) == SUN_SUCCESS &&
        scalar == sunscalartype(2, 16));
  scalar = 0;
  CHECK(N_VDotProdLocal(y, x, &scalar) == SUN_SUCCESS &&
        scalar == sunscalartype(2, -16));
  for (auto enabled : {SUNTRUE, SUNFALSE})
  {
    CHECK(N_VEnableFusedOps_Serial(x, enabled) == SUN_SUCCESS);
    sunscalartype dots[2]{};
    CHECK(N_VDotProdMulti(2, x, operands, dots) == SUN_SUCCESS);
    CHECK(dots[0] == sunscalartype(20) && dots[1] == sunscalartype(2, -16));
    dots[0] = dots[1] = 0;
    CHECK(N_VDotProdMultiLocal(2, x, operands, dots) == SUN_SUCCESS);
    CHECK(dots[0] == sunscalartype(20) && dots[1] == sunscalartype(2, -16));
  }
#endif
  CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);
  return test_complex_ops(ctx, x, y, r, z);
}

template<class T>
bool test_format(SUNContext ctx, SUNPrecision precision, const char* name,
                 bool required, const std::array<T, 2>& input)
{
  std::printf("Serial format: %s\n", name);
  Vector allocated(N_VNewWithPrecision_Serial(2, precision, ctx), N_VDestroy);
  if (!allocated)
  {
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
    CHECK(!required);
    auto data = input;
    CHECK(!N_VMakeWithPrecision_Serial(2, precision, data.data(), ctx));
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
    std::printf("Skipping unsupported format: %s\n", name);
    return true;
  }

  auto data = input;
  std::array<T, 2> replacement{};
  Vector borrowed(N_VMakeWithPrecision_Serial(2, precision, data.data(), ctx),
                  N_VDestroy);
  CHECK(borrowed && !N_VGetOwnData_Serial(borrowed.get()));
  Vector empty(N_VCloneEmpty(borrowed.get()), N_VDestroy);
  Vector clone(N_VClone(borrowed.get()), N_VDestroy);
  Vector tagged(N_VCloneWithPrecision(borrowed.get(), precision), N_VDestroy);
  CHECK(empty && clone && tagged);
  for (N_Vector v :
       {allocated.get(), borrowed.get(), empty.get(), clone.get(), tagged.get()})
  {
    CHECK(N_VGetLength(v) == 2 && N_VGetPrecision(v) == precision);
    CHECK(sundials::GetArrayPointer<T>(v) == N_VGetArrayPointerRaw(v));
  }
  CHECK(!N_VGetOwnData_Serial(empty.get()) && !N_VGetArrayPointerRaw(empty.get()));
  for (N_Vector v : {allocated.get(), clone.get(), tagged.get()})
  {
    CHECK(N_VGetOwnData_Serial(v));
    CHECK(N_VGetArrayPointerRaw(v) && N_VGetArrayPointerRaw(v) != data.data());
  }
  CHECK(N_VGetArrayPointerRaw(borrowed.get()) == data.data());
  CHECK(N_VSetArrayPointerRaw(replacement.data(), empty.get()) == SUN_SUCCESS);
  CHECK(N_VGetArrayPointerRaw(empty.get()) == replacement.data());
  CHECK(!N_VGetOwnData_Serial(empty.get()));
  CHECK(N_VReplaceArrayPointerRaw_Serial(data.data(), borrowed.get()) ==
        SUN_SUCCESS);
  CHECK(N_VGetArrayPointerRaw(borrowed.get()) == data.data());
  CHECK(!N_VGetOwnData_Serial(borrowed.get()));
  if (precision != SUN_PRECISION_WORKING)
  {
    CHECK(!N_VGetArrayPointer(borrowed.get()));
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
    CHECK(N_VSetArrayPointerRaw(N_VGetArrayPointerRaw(tagged.get()),
                                tagged.get()) == SUN_SUCCESS);
    CHECK(N_VGetOwnData_Serial(tagged.get()));
    CHECK(N_VSetArrayPointerRaw(replacement.data(), tagged.get()) == SUN_SUCCESS);
    CHECK(N_VGetArrayPointerRaw(tagged.get()) == replacement.data());
    CHECK(!N_VGetOwnData_Serial(tagged.get()));
  }

  CHECK(N_VConvert(borrowed.get(), clone.get()) == SUN_SUCCESS);
  auto values = sundials::GetArrayPointer<T>(clone.get());
  CHECK(std::equal(input.begin(), input.end(), values));
  if constexpr (std::is_arithmetic_v<T> == std::is_arithmetic_v<sunscalartype>)
  {
    if (precision != SUN_PRECISION_WORKING)
    {
      Vector working(N_VCloneWithPrecision(clone.get(), SUN_PRECISION_WORKING),
                     N_VDestroy);
      CHECK(working && N_VGetPrecision(working.get()) == SUN_PRECISION_WORKING);
      CHECK(N_VConvert(clone.get(), working.get()) == SUN_SUCCESS);
      const auto work_values = N_VGetArrayPointer(working.get());
      CHECK(work_values);
      CHECK(work_values[0] == static_cast<sunscalartype>(input[0]) &&
            work_values[1] == static_cast<sunscalartype>(input[1]));
      std::fill_n(values, input.size(), T{});
      CHECK(N_VConvert(working.get(), clone.get()) == SUN_SUCCESS);
      CHECK(std::equal(input.begin(), input.end(), values));
      N_VLinearSum(2, working.get(), -1, borrowed.get(), clone.get());
      CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);
      CHECK(std::equal(input.begin(), input.end(), values));
    }
  }
  sunindextype bytes = 0;
  std::array<T, 2> packed{};
  CHECK(N_VBufSize(clone.get(), &bytes) == SUN_SUCCESS);
  CHECK(bytes == static_cast<sunindextype>(sizeof(T) * packed.size()));
  CHECK(N_VBufPack(clone.get(), packed.data()) == SUN_SUCCESS && packed == input);
  CHECK(N_VBufUnpack(empty.get(), packed.data()) == SUN_SUCCESS);
  CHECK(replacement == input);

  N_VLinearSum(2, borrowed.get(), -1, empty.get(), allocated.get());
  CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);
  values = sundials::GetArrayPointer<T>(allocated.get());
  CHECK(std::equal(input.begin(), input.end(), values));
  if constexpr (std::is_arithmetic_v<T>)
  {
    sunscalartype dot = 0;
    CHECK(N_VDotProd(borrowed.get(), allocated.get(), &dot) == SUN_SUCCESS);
    CHECK(dot == sunscalartype(13) && N_VMaxNorm(allocated.get()) == 3);
  }
  else
  {
    sunrealtype dot = 0;
    CHECK(N_VDotProdReal(borrowed.get(), allocated.get(), &dot) == SUN_SUCCESS);
    CHECK(dot == 29 && N_VMaxNorm(allocated.get()) == 5);
  }

  CHECK(data == input);
  return true;
}

bool test_lifecycle(SUNContext ctx)
{
  Vector zero(N_VNew_Serial(0, ctx), N_VDestroy);
  CHECK(zero && N_VGetOwnData_Serial(zero.get()));
  const auto length      = [](N_Vector) -> sunindextype { return 0; };
  zero->ops->nvgetlength = length;
  Vector copy(N_VClone(zero.get()), N_VDestroy);
  Vector empty(N_VCloneEmpty(zero.get()), N_VDestroy);
  CHECK(copy && empty);
  for (N_Vector v : {copy.get(), empty.get()})
  {
    CHECK(v->ops->nvgetlength == zero->ops->nvgetlength);
    CHECK(!N_VGetOwnData_Serial(v) && N_VGetArrayPointerRaw(v) == nullptr);
    sunindextype bytes = -1;
    CHECK(N_VBufSize(v, &bytes) == SUN_SUCCESS && bytes == 0);
  }

  CHECK(!N_VNew_Serial(-1, ctx));
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_OUTOFRANGE);
  return true;
}

// A composite without complex-coefficient slots goes through the generic real
// projection, which must honour nvhascomplexdata (S4).
bool test_composite_complex_data(SUNContext ctx)
{
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  float a[] = {2, -4};
  double b[] = {1, 3};
  suncomplexfloat c[] = {{3, 4}, {1, -2}};
  auto single  = borrow(ctx, SUN_PRECISION_SINGLE, a);
  auto dbl     = borrow(ctx, SUN_PRECISION_DOUBLE, b);
  auto complex = borrow(ctx, SUN_PRECISION_COMPLEX_SINGLE, c);
  if (!single || !dbl || !complex)
  {
    // Not every format is built in this configuration.
    (void)SUNContext_GetLastError(ctx);
    return true;
  }

  // Real children of mixed formats: the projection is accepted.
  Vector real_wrapper(N_VNewEmpty_SensWrapper(2, ctx), N_VDestroy);
  CHECK(real_wrapper);
  CHECK(N_VSetSubvector_SensWrapper(real_wrapper.get(), 0, single.get()) ==
        SUN_SUCCESS);
  CHECK(N_VSetSubvector_SensWrapper(real_wrapper.get(), 1, dbl.get()) ==
        SUN_SUCCESS);
  CHECK(N_VScaleComplex(complex_coefficient(2, 0), real_wrapper.get(),
                        real_wrapper.get()) == SUN_SUCCESS);
  CHECK(a[0] == 4 && a[1] == -8 && b[0] == 2 && b[1] == 6);

  // A complex child must not lose its imaginary part through the projection.
  Vector complex_wrapper(N_VNewEmpty_SensWrapper(2, ctx), N_VDestroy);
  CHECK(complex_wrapper);
  CHECK(N_VSetSubvector_SensWrapper(complex_wrapper.get(), 0, single.get()) ==
        SUN_SUCCESS);
  CHECK(N_VSetSubvector_SensWrapper(complex_wrapper.get(), 1, complex.get()) ==
        SUN_SUCCESS);
  const auto w = complex_wrapper.get();
  CHECK(N_VLinearSumComplex(complex_coefficient(1, 2), w,
                            complex_coefficient(1, 0), w,
                            w) != SUN_SUCCESS);
  CHECK(a[0] == 4 && a[1] == -8);
  CHECK(c[0] == suncomplexfloat(3, 4) && c[1] == suncomplexfloat(1, -2));
  (void)SUNContext_GetLastError(ctx);
#else
  (void)ctx;
#endif
  return true;
}

SUNPrecision unregistered_precision(N_Vector)
{
  return static_cast<SUNPrecision>(SUN_PRECISION_USER_MIN + 7);
}

// Clone v at the given format. Returns an empty Vector, with the error
// cleared, when this build does not support the format.
Vector clone_at(SUNContext ctx, N_Vector v, SUNPrecision precision)
{
  Vector clone(N_VCloneWithPrecision(v, precision), N_VDestroy);
  if (!clone) { (void)SUNContext_GetLastError(ctx); }
  return clone;
}

// The dot capability queries follow the storage format, not the build's
// scalar type, and they agree with the dispatch for same-format operands.
bool test_dot_queries(SUNContext ctx)
{
  Vector working(N_VNew_Serial(2, ctx), N_VDestroy);
  CHECK(working);
  const N_Vector_Ops ops = working->ops;
  const auto scalar      = ops->nvdotprod;
  const auto scalar_loc  = ops->nvdotprodlocal;
  const auto real        = ops->nvdotprodreal;
  const auto real_loc    = ops->nvdotprodlocalreal;

  // Keep only the requested slots of y; slots are per vector.
  const auto set_slots = [&](N_Vector y, bool sg, bool rg, bool sl, bool rl)
  {
    y->ops->nvdotprod          = sg ? scalar : nullptr;
    y->ops->nvdotprodreal      = rg ? real : nullptr;
    y->ops->nvdotprodlocal     = sl ? scalar_loc : nullptr;
    y->ops->nvdotprodlocalreal = rl ? real_loc : nullptr;
  };

  // A real non-working format: a real slot alone is enough. The global and
  // local slots are toggled independently. The format must differ from the
  // working one (a same-format dot never needs the real fallback), and it is
  // skipped when this build does not provide it (e.g., DOUBLE in a SINGLE
  // build).
  const SUNPrecision other = SUN_PRECISION_WORKING == SUN_PRECISION_SINGLE
                               ? SUN_PRECISION_DOUBLE
                               : SUN_PRECISION_SINGLE;
  const char* other_name = other == SUN_PRECISION_SINGLE ? "SINGLE" : "DOUBLE";
  Vector x               = clone_at(ctx, working.get(), other);
  Vector y               = clone_at(ctx, working.get(), other);
  if (!x || !y) { std::printf("Skipping dot queries for %s\n", other_name); }
  else
  {
    N_VConst(2, x.get());
    N_VConst(3, y.get());
    for (int mask = 0; mask < 16; mask++)
    {
      const bool sg = mask & 1, rg = mask & 2, sl = mask & 4, rl = mask & 8;
      set_slots(y.get(), sg, rg, sl, rl);
      const bool global = sg || rg, local = sl || rl;
      CHECK(N_VSupportsDotProd(y.get()) == (global ? SUNTRUE : SUNFALSE));
      CHECK(N_VSupportsDotProdLocal(y.get()) == (local ? SUNTRUE : SUNFALSE));
      sunscalartype dot  = -1;
      const SUNErrCode g = N_VDotProd(x.get(), y.get(), &dot);
      CHECK((g == SUN_SUCCESS) == global);
      CHECK(!global || dot == sunscalartype(12));
      dot                = -1;
      const SUNErrCode l = N_VDotProdLocal(x.get(), y.get(), &dot);
      CHECK((l == SUN_SUCCESS) == local);
      CHECK(!local || dot == sunscalartype(12));
      (void)SUNContext_GetLastError(ctx);
    }

    // Different formats: the query on y is true, but the real fallback needs
    // both operands in the same real format.
    set_slots(y.get(), false, true, false, true);
    CHECK(N_VSupportsDotProd(y.get()) && N_VSupportsDotProdLocal(y.get()));
    sunscalartype dot = -1;
    CHECK(N_VDotProd(working.get(), y.get(), &dot) == SUN_ERR_NOT_IMPLEMENTED);
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_NOT_IMPLEMENTED);
    CHECK(N_VDotProdLocal(working.get(), y.get(), &dot) ==
          SUN_ERR_NOT_IMPLEMENTED);
    CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_NOT_IMPLEMENTED);
    CHECK(dot == sunscalartype(-1));
  }

  // A complex format with only the real slots: the query is false.
  Vector c = clone_at(ctx, working.get(), SUN_PRECISION_COMPLEX_SINGLE);
  if (!c) { std::printf("Skipping dot queries for COMPLEX_SINGLE\n"); }
  else
  {
    set_slots(c.get(), false, true, false, true);
    CHECK(!N_VSupportsDotProd(c.get()) && !N_VSupportsDotProdLocal(c.get()));
  }

  // A precision the context does not register, with only the real slots:
  // the query is false and the dispatch refuses it.
  Vector u(N_VClone(working.get()), N_VDestroy);
  CHECK(u);
  const auto getprecision = u->ops->nvgetprecision;
  u->ops->nvgetprecision  = unregistered_precision;
  set_slots(u.get(), false, true, false, true);
  const bool unregistered_ok = !N_VSupportsDotProd(u.get()) &&
                               !N_VSupportsDotProdLocal(u.get());
  sunscalartype dot      = -1;
  const SUNErrCode err   = N_VDotProd(u.get(), u.get(), &dot);
  u->ops->nvgetprecision = getprecision;
  CHECK(unregistered_ok);
  CHECK(err == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_NOT_IMPLEMENTED);
  return true;
}

int main(int argc, char* argv[])
{
  SUNContext ctx = nullptr;
  if (SUNContext_Create(SUN_COMM_NULL, &ctx) != SUN_SUCCESS)
  {
    return EXIT_FAILURE;
  }
  if (SUNContext_ClearErrHandlers(ctx) != SUN_SUCCESS)
  {
    SUNContext_Free(&ctx);
    return EXIT_FAILURE;
  }
  const auto required = [&](const char* name, SUNPrecision precision)
  {
    return precision == SUN_PRECISION_WORKING ||
           std::find(argv + 1, argv + argc, std::string_view{name}) !=
             argv + argc;
  };

  const bool passed =
    test_lifecycle(ctx) &&
    test_format(ctx, SUN_PRECISION_SINGLE, "SINGLE",
                required("SINGLE", SUN_PRECISION_SINGLE),
                std::array{3.0f, -2.0f}) &&
    test_format(ctx, SUN_PRECISION_DOUBLE, "DOUBLE",
                required("DOUBLE", SUN_PRECISION_DOUBLE), std::array{3.0, -2.0}) &&
    test_format(ctx, SUN_PRECISION_COMPLEX_SINGLE, "COMPLEX_SINGLE",
                required("COMPLEX_SINGLE", SUN_PRECISION_COMPLEX_SINGLE),
                std::array{suncomplexfloat{3, 4}, suncomplexfloat{-2, 0}}) &&
    test_format(ctx, SUN_PRECISION_COMPLEX_DOUBLE, "COMPLEX_DOUBLE",
                required("COMPLEX_DOUBLE", SUN_PRECISION_COMPLEX_DOUBLE),
                std::array{suncomplexdouble{3, 4}, suncomplexdouble{-2, 0}}) &&
    test_mixed_widths(ctx) && test_scalar_carrying_width(ctx) &&
    test_working_reduction(ctx) && test_complex_scale_projection(ctx) &&
    test_mixed_domains(ctx) && test_composite_complex_data(ctx) &&
    test_dot_queries(ctx);
  return SUNContext_Free(&ctx) == SUN_SUCCESS && passed ? EXIT_SUCCESS
                                                        : EXIT_FAILURE;
}
