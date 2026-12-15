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
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string_view>
#include <type_traits>

#include <nvector/nvector_serial.h>
#include <sundials/sundials_nvector.hpp>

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

template<class T>
bool test_mixed(SUNContext ctx, N_Vector tagged, const std::array<T, 2>& data)
{
  if (N_VGetPrecision(tagged) == SUN_PRECISION_WORKING) { return true; }

  sunscalartype work_data[] = {1, 2};
  Vector working(N_VMake_Serial(2, work_data, ctx), N_VDestroy);
  CHECK(working);
  const auto before = data;

  N_VLinearSum(2, working.get(), 1, tagged, tagged);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(data == before);

  // The second operand is incompatible; neither reduction result may change.
  N_Vector operands[]  = {working.get(), tagged};
  sunscalartype dots[] = {17, 19};
  CHECK(N_VDotProdMultiLocal(2, working.get(), operands, dots) ==
        SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(dots[0] == sunscalartype(17) && dots[1] == sunscalartype(19));
  (void)SUNContext_GetLastError(ctx);
  return true;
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

  CHECK(test_mixed(ctx, borrowed.get(), data));
  CHECK(data == input);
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
                std::array{suncomplexdouble{3, 4}, suncomplexdouble{-2, 0}});
  return SUNContext_Free(&ctx) == SUN_SUCCESS && passed ? EXIT_SUCCESS
                                                        : EXIT_FAILURE;
}
