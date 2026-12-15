/* -----------------------------------------------------------------
 * SUNDIALS Copyright Start
 * Copyright (c) 2025-2026, Lawrence Livermore National Security,
 * University of Maryland Baltimore County, and the SUNDIALS contributors.
 * See the top-level LICENSE and NOTICE files for details.
 * SPDX-License-Identifier: BSD-3-Clause
 * SUNDIALS Copyright End
 * -----------------------------------------------------------------*/

#ifndef SUNDIALS_NVECTOR_SERIAL_FORMATS_HPP
#define SUNDIALS_NVECTOR_SERIAL_FORMATS_HPP

#include <sundials/precision/sundials_format_dispatch.hpp>

namespace sundials::serial {

namespace sp = sundials::precision;

using Formats = sp::format_list<
#if defined(SUNDIALS_SERIAL_HAVE_PRECISION_SINGLE) && \
  !(defined(SUNDIALS_SINGLE_PRECISION) && defined(SUNDIALS_SCALAR_TYPE_REAL))
  SUN_PRECISION_SINGLE,
#endif
#if defined(SUNDIALS_SERIAL_HAVE_PRECISION_DOUBLE) && \
  !(defined(SUNDIALS_DOUBLE_PRECISION) && defined(SUNDIALS_SCALAR_TYPE_REAL))
  SUN_PRECISION_DOUBLE,
#endif
#if defined(SUNDIALS_SERIAL_HAVE_PRECISION_COMPLEX_SINGLE) && \
  !(defined(SUNDIALS_SINGLE_PRECISION) && defined(SUNDIALS_SCALAR_TYPE_COMPLEX))
  SUN_PRECISION_COMPLEX_SINGLE,
#endif
#if defined(SUNDIALS_SERIAL_HAVE_PRECISION_COMPLEX_DOUBLE) && \
  !(defined(SUNDIALS_DOUBLE_PRECISION) && defined(SUNDIALS_SCALAR_TYPE_COMPLEX))
  SUN_PRECISION_COMPLEX_DOUBLE,
#endif
  SUN_PRECISION_WORKING>;

inline bool IsSerial(N_Vector v)
{
  return v && v->content && v->ops && v->ops->nvgetvectorid &&
         v->ops->nvgetvectorid(v) == SUNDIALS_NVEC_SERIAL;
}

inline SUNPrecision Precision(N_Vector v) { return NV_CONTENT_S(v)->precision; }

inline SUNErrCode Reject(N_Vector v, const char* operation, const char* message)
{
  SUNHandleErrWithMsg(__LINE__, operation, __FILE__, message,
                      SUN_ERR_ARG_INCOMPATIBLE, v ? v->sunctx : nullptr);
  return SUN_ERR_ARG_INCOMPATIBLE;
}

// Validate every operand before entering a typed kernel. The C signatures
// put the array sizes before the arrays (columns first, then rows).
struct Operands
{
  N_Vector first = nullptr;
  int columns    = 0;
  int rows       = 0;

  bool Check(N_Vector v)
  {
    if (!IsSerial(v)) { return false; }
    if (!first) { first = v; }
    auto* c = NV_CONTENT_S(v);
    auto* f = NV_CONTENT_S(first);
    return c->precision == f->precision && c->length == f->length &&
           (c->length == 0 || c->data);
  }

  bool Check(int count)
  {
    if (!columns) { columns = count; }
    else { rows = count; }
    return count > 0;
  }

  bool Check(N_Vector* vectors)
  {
    if (!vectors) { return false; }
    for (int i = 0; i < columns; ++i)
    {
      if (!Check(vectors[i])) { return false; }
    }
    return true;
  }

  bool Check(N_Vector** vectors)
  {
    if (!vectors) { return false; }
    for (int i = 0; i < rows; ++i)
    {
      if (!Check(vectors[i])) { return false; }
    }
    return true;
  }

  // Coefficients and result arguments are not vector operands.
  template<class T>
  bool Check(T)
  {
    return true;
  }

  template<class... Args>
  bool CheckAll(Args... args)
  {
    return (Check(args) && ...);
  }
};

template<SUNPrecision Id>
struct Storage
{
  using Traits = sp::format_traits<Id>;
  using Value  = typename Traits::storage_type;
  static constexpr bool complex = Traits::domain == SUN_PRECISION_DOMAIN_COMPLEX;

  static auto Address(N_Vector v, sunindextype i)
  {
    return static_cast<std::byte*>(NV_CONTENT_S(v)->data) + i * Traits::bytes;
  }

  static Value Load(N_Vector v, sunindextype i)
  {
    return Traits::template load<Value>(Address(v, i));
  }

  static void Store(N_Vector v, sunindextype i, Value x)
  {
    Traits::store(Address(v, i), x);
  }
};

// In contrast to the working fast path, the alternate kernels access
// storage via traits (including the interleaved C/C++ complex representation).
template<SUNPrecision Id>
struct SameFormatKernels : Storage<Id>
{
  using Base = Storage<Id>;
  using T    = typename Base::Value;
  using Base::complex;
  using Base::Load;
  using Base::Store;

  static sunindextype Length(N_Vector v) { return NV_CONTENT_S(v)->length; }

  static T Coefficient(SerialScalar x)
  {
    if constexpr (complex)
    {
      using Part = typename T::value_type;
      return T{static_cast<Part>(SUN_REAL(x)), static_cast<Part>(SUN_IMAG(x))};
    }
    else { return static_cast<T>(SUN_REAL(x)); }
  }

  static SUNErrCode CheckCoefficients(N_Vector v, const char* op,
                                      const SerialScalar* a, int n)
  {
    if (!a) { return SUN_ERR_ARG_CORRUPT; }
    if constexpr (!complex)
    {
      for (int i = 0; i < n; ++i)
      {
        if (SUN_IMAG(a[i]) != 0)
        {
          return Reject(v, op, "Real Serial storage requires real coefficients");
        }
      }
    }
    return SUN_SUCCESS;
  }

  static void LinearSum(T a, N_Vector x, T b, N_Vector y, N_Vector z)
  {
    for (sunindextype i = 0; i < Length(z); ++i)
    {
      Store(z, i, a * Load(x, i) + b * Load(y, i));
    }
  }

  static void nvLinearSum_Serial(SerialScalar a, N_Vector x, SerialScalar b,
                                 N_Vector y, N_Vector z)
  {
    const SerialScalar coeffs[] = {a, b};
    if (CheckCoefficients(z, __func__, coeffs, 2) != SUN_SUCCESS) { return; }
    LinearSum(Coefficient(a), x, Coefficient(b), y, z);
  }

  static void nvConst_Serial(SerialScalar a, N_Vector z)
  {
    if (CheckCoefficients(z, __func__, &a, 1) != SUN_SUCCESS) { return; }
    const T c = Coefficient(a);
    for (sunindextype i = 0; i < Length(z); ++i) { Store(z, i, c); }
  }

  static void nvProd_Serial(N_Vector x, N_Vector y, N_Vector z)
  {
    for (sunindextype i = 0; i < Length(z); ++i)
    {
      Store(z, i, Load(x, i) * Load(y, i));
    }
  }

  static void nvDiv_Serial(N_Vector x, N_Vector y, N_Vector z)
  {
    for (sunindextype i = 0; i < Length(z); ++i)
    {
      Store(z, i, Load(x, i) / Load(y, i));
    }
  }

  static void nvScale_Serial(SerialScalar a, N_Vector x, N_Vector z)
  {
    if (CheckCoefficients(z, __func__, &a, 1) != SUN_SUCCESS) { return; }
    const T c = Coefficient(a);
    for (sunindextype i = 0; i < Length(z); ++i)
    {
      const T value = Load(x, i);
      Store(z, i, c == T{1} ? value : c * value);
    }
  }

  static void nvAbs_Serial(N_Vector x, N_Vector z)
  {
    for (sunindextype i = 0; i < Length(z); ++i)
    {
      Store(z, i, T{std::abs(Load(x, i))});
    }
  }

  static void nvInv_Serial(N_Vector x, N_Vector z)
  {
    for (sunindextype i = 0; i < Length(z); ++i)
    {
      Store(z, i, T{1} / Load(x, i));
    }
  }

  static void nvAddConst_Serial(N_Vector x, SerialScalar a, N_Vector z)
  {
    if (CheckCoefficients(z, __func__, &a, 1) != SUN_SUCCESS) { return; }
    const T c = Coefficient(a);
    for (sunindextype i = 0; i < Length(z); ++i)
    {
      Store(z, i, Load(x, i) + c);
    }
  }

  static T Dot(N_Vector x, N_Vector y)
  {
    T sum{};
    for (sunindextype i = 0; i < Length(x); ++i)
    {
      if constexpr (complex) { sum += std::conj(Load(x, i)) * Load(y, i); }
      else { sum += Load(x, i) * Load(y, i); }
    }
    return sum;
  }

  static sunrealtype nvDotProdReal_Serial(N_Vector x, N_Vector y)
  {
    return std::real(Dot(x, y));
  }

  static SUNErrCode nvDotProd_Serial(N_Vector x, N_Vector y, SerialScalar* result)
  {
    if (!result) { return SUN_ERR_ARG_CORRUPT; }
#if defined(SUNDIALS_SCALAR_TYPE_COMPLEX)
    const T dot       = Dot(x, y);
    __real__(*result) = std::real(dot);
    __imag__(*result) = std::imag(dot);
#else
    if constexpr (complex)
    {
      return Reject(x, __func__,
                    "Complex dot product requires a complex scalar result ABI");
    }
    else { *result = Dot(x, y); }
#endif
    return SUN_SUCCESS;
  }

  static sunrealtype nvMaxNorm_Serial(N_Vector x)
  {
    sunrealtype max = 0;
    for (sunindextype i = 0; i < Length(x); ++i)
    {
      const auto abs = std::abs(Load(x, i));
      if (abs > max) { max = abs; }
    }
    return max;
  }

  static sunrealtype nvWSqrSumMaskLocal_Serial(N_Vector x, N_Vector w, N_Vector id)
  {
    sunrealtype sum = 0;
    for (sunindextype i = 0; i < Length(x); ++i)
    {
      if (id && !(std::real(Load(id, i)) > 0)) { continue; }
      const auto abs = std::abs(Load(x, i) * Load(w, i));
      sum += abs * abs;
    }
    return sum;
  }

  static sunrealtype nvWSqrSumLocal_Serial(N_Vector x, N_Vector w)
  {
    return nvWSqrSumMaskLocal_Serial(x, w, nullptr);
  }

  static sunrealtype nvWrmsNormMask_Serial(N_Vector x, N_Vector w, N_Vector id)
  {
    if (Length(x) == 0) { return 0; }
    return std::sqrt(nvWSqrSumMaskLocal_Serial(x, w, id) / Length(x));
  }

  static sunrealtype nvWrmsNorm_Serial(N_Vector x, N_Vector w)
  {
    return nvWrmsNormMask_Serial(x, w, nullptr);
  }

  static sunrealtype nvMin_Serial(N_Vector x)
  {
    if (Length(x) == 0) { return SUN_BIG_REAL; }
    auto min = std::real(Load(x, 0));
    for (sunindextype i = 1; i < Length(x); ++i)
    {
      const auto value = std::real(Load(x, i));
      if (value < min) { min = value; }
    }
    return min;
  }

  static sunrealtype nvWL2Norm_Serial(N_Vector x, N_Vector w)
  {
    return std::sqrt(nvWSqrSumLocal_Serial(x, w));
  }

  static sunrealtype nvL1Norm_Serial(N_Vector x)
  {
    sunrealtype sum = 0;
    for (sunindextype i = 0; i < Length(x); ++i)
    {
      sum += std::abs(Load(x, i));
    }
    return sum;
  }

  static void nvCompare_Serial(sunrealtype c, N_Vector x, N_Vector z)
  {
    for (sunindextype i = 0; i < Length(z); ++i)
    {
      Store(z, i, std::abs(Load(x, i)) >= c ? T{1} : T{});
    }
  }

  static sunbooleantype nvInvTest_Serial(N_Vector x, N_Vector z)
  {
    sunbooleantype ok = SUNTRUE;
    for (sunindextype i = 0; i < Length(z); ++i)
    {
      const T value = Load(x, i);
      if (value == T{}) { ok = SUNFALSE; }
      else { Store(z, i, T{1} / value); }
    }
    return ok;
  }

  static sunbooleantype nvConstrMask_Serial(N_Vector c, N_Vector x, N_Vector m)
  {
    sunbooleantype ok = SUNTRUE;
    for (sunindextype i = 0; i < Length(m); ++i)
    {
      const auto constraint = std::real(Load(c, i));
      const auto abs        = std::abs(constraint);
      const auto product = abs > 0.5 ? std::real(Load(x, i)) * constraint : 0;
      const bool failed  = (abs > 1.5 && product <= 0) ||
                          (abs > 0.5 && product < 0);
      Store(m, i, failed ? T{1} : T{});
      if (failed) { ok = SUNFALSE; }
    }
    return ok;
  }

  static sunrealtype nvMinQuotient_Serial(N_Vector num, N_Vector denom)
  {
    sunrealtype min = SUN_BIG_REAL;
    bool found      = false;
    for (sunindextype i = 0; i < Length(num); ++i)
    {
      const T d = Load(denom, i);
      if (d == T{}) { continue; }
      const auto q = std::real(Load(num, i) / d);
      min          = found ? SUNMIN(min, q) : q;
      found        = true;
    }
    return min;
  }

  static void LinearCombination(int n, const SerialScalar* c, N_Vector* x,
                                N_Vector** array, int column, N_Vector z)
  {
    for (sunindextype i = 0; i < Length(z); ++i)
    {
      T sum = Coefficient(c[0]) * Load(x ? x[0] : array[0][column], i);
      for (int j = 1; j < n; ++j)
      {
        sum += Coefficient(c[j]) * Load(x ? x[j] : array[j][column], i);
      }
      Store(z, i, sum);
    }
  }

  static SUNErrCode nvLinearCombination_Serial(int n, SerialScalar* c,
                                               N_Vector* x, N_Vector z)
  {
    const auto err = CheckCoefficients(z, __func__, c, n);
    if (err == SUN_SUCCESS) { LinearCombination(n, c, x, nullptr, 0, z); }
    return err;
  }

  static SUNErrCode nvScaleAddMulti_Serial(int n, SerialScalar* a, N_Vector x,
                                           N_Vector* y, N_Vector* z)
  {
    const auto err = CheckCoefficients(x, __func__, a, n);
    if (err != SUN_SUCCESS) { return err; }
    for (int j = 0; j < n; ++j)
    {
      LinearSum(Coefficient(a[j]), x, T{1}, y[j], z[j]);
    }
    return SUN_SUCCESS;
  }

  static SUNErrCode nvDotProdMulti_Serial(int n, N_Vector x, N_Vector* y,
                                          SerialScalar* result)
  {
    if (!result) { return SUN_ERR_ARG_CORRUPT; }
    for (int j = 0; j < n; ++j)
    {
      const auto err = nvDotProd_Serial(y[j], x, result + j);
      if (err != SUN_SUCCESS) { return err; }
    }
    return SUN_SUCCESS;
  }

  static SUNErrCode nvLinearSumVectorArray_Serial(int n, SerialScalar a,
                                                  N_Vector* x, SerialScalar b,
                                                  N_Vector* y, N_Vector* z)
  {
    const SerialScalar coeffs[] = {a, b};
    const auto err              = CheckCoefficients(z[0], __func__, coeffs, 2);
    if (err != SUN_SUCCESS) { return err; }
    const T ca = Coefficient(a), cb = Coefficient(b);
    for (int j = 0; j < n; ++j) { LinearSum(ca, x[j], cb, y[j], z[j]); }
    return SUN_SUCCESS;
  }

  static SUNErrCode nvScaleVectorArray_Serial(int n, SerialScalar* a,
                                              N_Vector* x, N_Vector* z)
  {
    const auto err = CheckCoefficients(z[0], __func__, a, n);
    if (err != SUN_SUCCESS) { return err; }
    for (int j = 0; j < n; ++j) { nvScale_Serial(a[j], x[j], z[j]); }
    return SUN_SUCCESS;
  }

  static SUNErrCode nvConstVectorArray_Serial(int n, SerialScalar a, N_Vector* z)
  {
    const auto err = CheckCoefficients(z[0], __func__, &a, 1);
    if (err != SUN_SUCCESS) { return err; }
    for (int j = 0; j < n; ++j) { nvConst_Serial(a, z[j]); }
    return SUN_SUCCESS;
  }

  static SUNErrCode nvWrmsNormMaskVectorArray_Serial(int n, N_Vector* x,
                                                     N_Vector* w, N_Vector id,
                                                     sunrealtype* result)
  {
    if (!result) { return SUN_ERR_ARG_CORRUPT; }
    for (int j = 0; j < n; ++j)
    {
      result[j] = nvWrmsNormMask_Serial(x[j], w[j], id);
    }
    return SUN_SUCCESS;
  }

  static SUNErrCode nvWrmsNormVectorArray_Serial(int n, N_Vector* x, N_Vector* w,
                                                 sunrealtype* result)
  {
    return nvWrmsNormMaskVectorArray_Serial(n, x, w, nullptr, result);
  }

  static SUNErrCode nvScaleAddMultiVectorArray_Serial(int n, int m,
                                                      SerialScalar* a,
                                                      N_Vector* x, N_Vector** y,
                                                      N_Vector** z)
  {
    const auto err = CheckCoefficients(x[0], __func__, a, m);
    if (err != SUN_SUCCESS) { return err; }
    for (int k = 0; k < m; ++k)
    {
      const T c = Coefficient(a[k]);
      for (int j = 0; j < n; ++j)
      {
        LinearSum(c, x[j], T{1}, y[k][j], z[k][j]);
      }
    }
    return SUN_SUCCESS;
  }

  static SUNErrCode nvLinearCombinationVectorArray_Serial(int n, int m,
                                                          SerialScalar* c,
                                                          N_Vector** x,
                                                          N_Vector* z)
  {
    const auto err = CheckCoefficients(z[0], __func__, c, m);
    if (err != SUN_SUCCESS) { return err; }
    for (int j = 0; j < n; ++j)
    {
      LinearCombination(m, c, nullptr, x, j, z[j]);
    }
    return SUN_SUCCESS;
  }
};

} // namespace sundials::serial

#endif
