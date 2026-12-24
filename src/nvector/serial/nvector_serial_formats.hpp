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

#include <algorithm>
#include <array>
#include <cassert>
#include <tuple>

#include <sundials/precision/sundials_format_dispatch.hpp>
#include <sundials/sundials_logger.h>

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

inline constexpr bool MultiFormat =
  !std::is_same_v<Formats, sp::format_list<SUN_PRECISION_WORKING>>;

SUNDIALS_NO_EXPORT SUNErrCode Convert(N_Vector source, N_Vector dest);

inline bool IsSerial(N_Vector v)
{
  return v && v->content && v->ops && v->ops->nvgetvectorid &&
         v->ops->nvgetvectorid(v) == SUNDIALS_NVEC_SERIAL;
}

inline SUNPrecision Precision(N_Vector v) { return NV_CONTENT_S(v)->precision; }

inline bool IsComplex(N_Vector v)
{
  const auto id = Precision(v);
  return id >= SUN_PRECISION_COMPLEX_HALF && id <= SUN_PRECISION_COMPLEX_EXTENDED;
}

#if defined(SUNDIALS_SINGLE_PRECISION)
inline constexpr SUNPrecision WorkingReal = SUN_PRECISION_SINGLE;
#elif defined(SUNDIALS_DOUBLE_PRECISION)
inline constexpr SUNPrecision WorkingReal = SUN_PRECISION_DOUBLE;
#else
inline constexpr SUNPrecision WorkingReal = SUN_PRECISION_EXTENDED;
#endif

inline constexpr SUNPrecision WorkingComplex =
  sp::join(WorkingReal, SUN_PRECISION_COMPLEX_SINGLE);

enum class Reduction
{
  None,
  Real,
  Complex
};

template<class T>
inline constexpr bool is_complex_scalar_v =
  std::is_same_v<std::remove_cv_t<T>, suncomplextype> ||
  std::is_same_v<std::remove_cv_t<T>, SUNComplexCoefficient>;

// The reduction kind of an op that accumulates into its scalar type S (the
// SCALAR attribute of the kernel rows in nvector_serial_impl.h).
template<class S>
inline constexpr Reduction ScalarReduction = is_complex_scalar_v<S>
                                               ? Reduction::Complex
                                               : Reduction::Real;

// An array size (nvec or nsum). The dispatcher wraps the count arguments that
// a kernel row declares, so that no other int is taken for a count.
struct Count
{
  int value;
};

// The carrier and both language views of complex pointer data have the
// interleaved component representation. Use the traits' byte access at the ABI.
using ComplexABI =
  sp::format_traits<sp::join(WorkingReal, SUN_PRECISION_COMPLEX_SINGLE)>;

template<class C>
inline suncomplextype CoefficientParts(const C& value)
{
  static_assert(sizeof(value) == ComplexABI::bytes);
  return ComplexABI::load<suncomplextype>(&value);
}

inline void WarnProjection(bool projected, N_Vector v, const char* op)
{
#if defined(SUNDIALS_ENABLE_ERROR_CHECKS)
  SUNLogger logger = nullptr;
  if (projected && SUNContext_GetLogger(v->sunctx, &logger) == SUN_SUCCESS &&
      logger)
  {
    (void)SUNLogger_QueueMsg(logger, SUN_LOGLEVEL_WARNING, op,
                             "complex-coefficient-projection",
                             "Ignoring nonzero imaginary coefficient parts");
  }
#else
  (void)projected;
  (void)v;
  (void)op;
#endif
}

inline SUNErrCode Reject(N_Vector v, const char* operation, const char* message,
                         SUNErrCode code = SUN_ERR_ARG_INCOMPATIBLE)
{
  SUNHandleErrWithMsg(__LINE__, operation, __FILE__, message, code,
                      v ? v->sunctx : nullptr);
  return code;
}

// Validate every operand before entering a typed kernel. The C signatures
// put the array sizes before the arrays (columns first, then rows).
struct Operands
{
  N_Vector first              = nullptr;
  int columns                 = 0;
  int rows                    = 0;
  SUNPrecision uniform        = SUN_PRECISION_NONE;
  SUNPrecision compute        = SUN_PRECISION_NONE;
  SUNPrecision scalar_compute = SUN_PRECISION_NONE;
  Reduction reduction         = Reduction::None;
  bool carries_scalar         = false;
  bool scalar_pointers_valid  = true;
  bool vector_pointers_valid  = true;

  bool Check(N_Vector v)
  {
    if (!v) { return vector_pointers_valid = false; }
    if (!first) { first = v; }
    if (!IsSerial(v)) { return false; }
    const auto* c = NV_CONTENT_S(v);
    if (c->length < 0 || c->length != NV_CONTENT_S(first)->length ||
        (c->length && !c->data))
    {
      return false;
    }
    if (uniform != SUN_PRECISION_COMPOSITE && uniform == c->precision)
    {
      return uniform != SUN_PRECISION_NONE;
    }
    uniform = uniform == SUN_PRECISION_NONE ? c->precision
                                            : SUN_PRECISION_COMPOSITE;
    const auto add = [&](auto id)
    {
      constexpr auto free = sp::compute_for<sp::op_kind::scalar_free, id.value>;
      constexpr auto scalar =
        sp::compute_for<sp::op_kind::scalar_carrying, id.value>;
      compute        = sp::join(compute, free);
      scalar_compute = sp::join(scalar_compute, scalar);
      return SUN_SUCCESS;
    };
    return sp::dispatch<Formats>(c->precision, add) == SUN_SUCCESS;
  }

  bool Check(Count count)
  {
    if (!columns) { columns = count.value; }
    else { rows = count.value; }
    return count.value > 0;
  }

  bool Check(N_Vector* vectors)
  {
    if (!vectors) { return vector_pointers_valid = false; }
    for (int i = 0; i < columns; ++i)
    {
      if (!Check(vectors[i])) { return false; }
    }
    return true;
  }

  bool Check(N_Vector** vectors)
  {
    if (!vectors) { return vector_pointers_valid = false; }
    for (int i = 0; i < rows; ++i)
    {
      if (!Check(vectors[i])) { return false; }
    }
    return true;
  }

  template<class T>
  bool Check(T arg)
  {
    // Counts are wrapped in Count; an integer here would be misclassified as
    // a scalar coefficient (e.g. sunbooleantype or an int32 sunindextype).
    static_assert(!std::is_integral_v<T>,
                  "Pass Serial counts as Count; other ints are not operands");
    carries_scalar = true;
    if constexpr (std::is_pointer_v<T>) { scalar_pointers_valid &= arg != nullptr; }
    return true;
  }

  template<class... Args>
  bool CheckAll(Args... args)
  {
    return (Check(args) && ...) && scalar_pointers_valid;
  }

  SUNPrecision Compute() const
  {
    // Reductions accumulate in working precision: real quantities in the
    // working real type and complex dot products in the working scalar type.
    // Scalar-carrying ops instead use the operand scalar minima, which keep
    // half coefficients and arithmetic in at least single precision.
    switch (reduction)
    {
    case Reduction::Real: return sp::join(compute, WorkingReal);
    case Reduction::Complex: return sp::join(compute, WorkingComplex);
    default: return carries_scalar ? scalar_compute : compute;
    }
  }
};

template<SUNPrecision Id, class Compute = typename sp::format_traits<Id>::storage_type>
struct Storage
{
  using Traits = sp::format_traits<Id>;
  using Value  = Compute;
  static constexpr bool complex = Traits::domain == SUN_PRECISION_DOMAIN_COMPLEX;
  static constexpr bool mixed = false;

  static auto Address(N_Vector v, sunindextype i)
  {
    return static_cast<std::byte*>(NV_CONTENT_S(v)->data) + i * Traits::bytes;
  }

  static Value Load(N_Vector v, sunindextype i)
  {
    return Traits::template load<Value>(Address(v, i));
  }

  template<class T>
  static void Store(N_Vector v, sunindextype i, T x)
  {
    Traits::store(Address(v, i), x);
  }
};

inline constexpr sunindextype Tile = 64;

template<SUNPrecision Id>
struct MixedStorage
{
  using Value                   = sp::compute_type<Id>;
  static constexpr bool complex = Storage<Id>::complex;
  static constexpr bool mixed   = true;

  static void Read(N_Vector v, sunindextype offset, Value* values, sunindextype n)
  {
    const auto read = [&](auto tag)
    {
      using S = Storage<tag.value>;
      if constexpr (complex || !S::complex)
      {
        const auto* data = S::Address(v, offset);
        for (sunindextype i = 0; i < n; ++i)
        {
          values[i] =
            S::Traits::template load<Value>(data + i * S::Traits::bytes);
        }
        return SUN_SUCCESS;
      }
      else { return SUN_ERR_ARG_INCOMPATIBLE; }
    };
    [[maybe_unused]] const auto err = sp::dispatch_known<Formats>(Precision(v), read);
    assert(err == SUN_SUCCESS);
  }

  template<class T>
  static void Write(N_Vector v, sunindextype offset, const T* values,
                    sunindextype n)
  {
    const auto write = [&](auto tag)
    {
      using S = Storage<tag.value>;
      if constexpr (S::complex || !sp::detail::is_complex<T>::value)
      {
        auto* data = S::Address(v, offset);
        for (sunindextype i = 0; i < n; ++i)
        {
          S::Traits::store(data + i * S::Traits::bytes, values[i]);
        }
        return SUN_SUCCESS;
      }
      else { return SUN_ERR_ARG_INCOMPATIBLE; }
    };
    [[maybe_unused]] const auto err = sp::dispatch_known<Formats>(Precision(v), write);
    assert(err == SUN_SUCCESS);
  }

  static Value Load(N_Vector v, sunindextype i)
  {
    Value value{};
    Read(v, i, &value, 1);
    return value;
  }

  template<class T>
  static void Store(N_Vector v, sunindextype i, T value)
  {
    Write(v, i, &value, 1);
  }
};

template<class R, Reduction Red = Reduction::None, class F>
R RunFormat(const Operands& operands, F&& op);

enum class ElementwiseResult
{
  Automatic, // Complex vector inputs require complex destination storage.
  RealValued // The formula returns a real value; either destination is valid.
};

// In contrast to the working fast path, the alternate kernels access
// storage via traits (including the interleaved C/C++ complex representation).
template<class Base>
struct SameFormatKernels : Base
{
  using T    = typename Base::Value;
  using Part = decltype(std::real(T{}));
  // Arithmetic follows the compute type, which may be complex for a real
  // reduction's complex result even when the storage is real.
  static constexpr bool complex = sp::detail::is_complex<T>::value;
  using Base::Load;
  using Base::Store;

  static sunindextype Length(N_Vector v) { return NV_CONTENT_S(v)->length; }

  template<class C>
  static T Coefficient(const C& x)
  {
    if constexpr (std::is_same_v<C, SUNComplexCoefficient> ||
                  std::is_same_v<C, suncomplextype>)
    {
      const auto parts = CoefficientParts(x);
      if constexpr (complex)
      {
        return T{static_cast<Part>(parts.real()),
                 static_cast<Part>(parts.imag())};
      }
      else { return static_cast<T>(parts.real()); }
    }
    else { return static_cast<T>(x); }
  }

  template<class C>
  static SUNErrCode CheckCoefficients(N_Vector v, const char* op, const C* a,
                                      int n, bool& projected)
  {
    if (!a) { return SUN_ERR_ARG_CORRUPT; }
    (void)op;
    if constexpr (std::is_same_v<C, SUNComplexCoefficient> ||
                  std::is_same_v<C, suncomplextype>)
    {
      if (IsComplex(v)) { return SUN_SUCCESS; }
      for (int i = 0; i < n; ++i)
      {
        if (CoefficientParts(a[i]).imag() != 0)
        {
          // All-real operations apply only the real coefficient component.
          projected = true;
          break;
        }
      }
    }
    return SUN_SUCCESS;
  }

  template<class... V>
  static bool CanWrite(N_Vector z, const char* op, V... inputs)
  {
    if constexpr (Base::mixed)
    {
      if (!IsComplex(z) && (IsComplex(inputs) || ...))
      {
        Reject(z, op, "Complex Serial inputs require a complex destination");
        return false;
      }
    }
    return true;
  }

  template<class R, Reduction Red = Reduction::None, class F, class... Args>
  static R ForResult(F op, Args... args)
  {
    if constexpr (Base::mixed)
    {
      Operands operands;
      operands.reduction = Red;
      operands.CheckAll(args...);
      return RunFormat<R, Red>(operands, op);
    }
    else { return op(SameFormatKernels{}); }
  }

  template<class F, class... V, size_t... I>
  static void Visit(sunindextype length, F op, std::index_sequence<I...>,
                    V... inputs)
  {
    if constexpr (Base::mixed)
    {
      for (sunindextype offset = 0; offset < length;)
      {
        const auto n = std::min(Tile, length - offset);
        std::array<std::array<T, Tile>, sizeof...(V)> in;
        (Base::Read(inputs, offset, in[I].data(), n), ...);
        for (sunindextype i = 0; i < n; ++i) { op(in[I][i]...); }
        offset += n;
      }
    }
    else
    {
      for (sunindextype i = 0; i < length; ++i) { op(Load(inputs, i)...); }
    }
  }

  template<class F, class... V>
  static void Visit(sunindextype length, F op, V... inputs)
  {
    Visit(length, op, std::index_sequence_for<V...>{}, inputs...);
  }

  template<class F, class... V, size_t... I>
  static void Map(N_Vector z, F op, std::index_sequence<I...>, V... inputs)
  {
    if constexpr (Base::mixed)
    {
      using Result = std::invoke_result_t<F, decltype(Load(inputs, 0))...>;
      for (sunindextype offset = 0; offset < Length(z);)
      {
        const auto n = std::min(Tile, Length(z) - offset);
        std::array<std::array<T, Tile>, sizeof...(V)> in;
        std::array<Result, Tile> out;
        (Base::Read(inputs, offset, in[I].data(), n), ...);
        for (sunindextype i = 0; i < n; ++i) { out[i] = op(in[I][i]...); }
        Base::Write(z, offset, out.data(), n);
        offset += n;
      }
    }
    else
    {
      for (sunindextype i = 0; i < Length(z); ++i)
      {
        Store(z, i, op(Load(inputs, i)...));
      }
    }
  }

  template<class F, class... V>
  static void Map(N_Vector z, F op, V... inputs)
  {
    Map(z, op, std::index_sequence_for<V...>{}, inputs...);
  }

  // The dispatcher has already selected the compute type and checked shapes.
  // Pass converted coefficients first, then the input values for one element.
  template<ElementwiseResult Result = ElementwiseResult::Automatic, class C,
           size_t N, class F, class... V>
  static SUNErrCode Elementwise(N_Vector z, const char* name,
                                const std::array<C, N>& coefficients, F op,
                                V... inputs)
  {
    if constexpr (Result == ElementwiseResult::Automatic)
    {
      if (!CanWrite(z, name, inputs...)) { return SUN_ERR_ARG_INCOMPATIBLE; }
    }

    std::array<T, N> converted;
    if constexpr (N != 0)
    {
      bool projected = false;
      const auto err = CheckCoefficients(z, name, coefficients.data(), N,
                                         projected);
      if (err != SUN_SUCCESS) { return err; }
      WarnProjection(projected, z, name);
      for (size_t i = 0; i < N; ++i)
      {
        converted[i] = Coefficient(coefficients[i]);
      }
    }

    const auto pointwise =
      std::apply([=](auto... c)
                 { return [=](auto... values) { return op(c..., values...); }; },
                 converted);
    if constexpr (Result == ElementwiseResult::RealValued)
    {
      using Value = decltype(pointwise(Load(inputs, 0)...));
      static_assert(!sp::detail::is_complex<Value>::value,
                    "A real-valued operation must return a real result");
    }
    Map(z, pointwise, inputs...);
    return SUN_SUCCESS;
  }

  template<ElementwiseResult Result = ElementwiseResult::Automatic, class F, class... V>
  static SUNErrCode Elementwise(N_Vector z, const char* name, F op, V... inputs)
  {
    return Elementwise<Result>(z, name, std::array<T, 0>{}, op, inputs...);
  }

  static T LinearSumValue(T a, T b, T x, T y) { return a * x + b * y; }

  static void LinearSum(T a, N_Vector x, T b, N_Vector y, N_Vector z)
  {
    Map(
      z, [=](T u, T v) { return LinearSumValue(a, b, u, v); }, x, y);
  }

  template<class C>
  static SUNErrCode nvLinearSum_Serial(C a, N_Vector x, C b, N_Vector y,
                                       N_Vector z)
  {
    return Elementwise(z, __func__, std::array{a, b}, LinearSumValue, x, y);
  }

  static void Const(T c, N_Vector z)
  {
    Map(z, [=] { return c; });
  }

  template<class C>
  static SUNErrCode nvConst_Serial(C a, N_Vector z)
  {
    return Elementwise(z, __func__, std::array{a}, [](T c) { return c; });
  }

  static void nvProd_Serial(N_Vector x, N_Vector y, N_Vector z)
  {
    Elementwise(
      z, __func__, [](T u, T v) { return u * v; }, x, y);
  }

  static void nvDiv_Serial(N_Vector x, N_Vector y, N_Vector z)
  {
    Elementwise(
      z, __func__, [](T u, T v) { return u / v; }, x, y);
  }

  static T ScaleValue(T c, T x) { return c == T{1} ? x : c * x; }

  static void Scale(T c, N_Vector x, N_Vector z)
  {
    Map(
      z, [=](T value) { return ScaleValue(c, value); }, x);
  }

  template<class C>
  static SUNErrCode nvScale_Serial(C a, N_Vector x, N_Vector z)
  {
    return Elementwise(z, __func__, std::array{a}, ScaleValue, x);
  }

  static void nvAbs_Serial(N_Vector x, N_Vector z)
  {
    Elementwise<ElementwiseResult::RealValued>(
      z, __func__, [](T value) { return std::abs(value); }, x);
  }

  static void nvInv_Serial(N_Vector x, N_Vector z)
  {
    Elementwise(
      z, __func__, [](T value) { return T{1} / value; }, x);
  }

  template<class C>
  static SUNErrCode nvAddConst_Serial(N_Vector x, C a, N_Vector z)
  {
    return Elementwise(
      z, __func__, std::array{a}, [](T c, T value) { return value + c; }, x);
  }

  static T Dot(N_Vector x, N_Vector y)
  {
    T sum{};
    Visit(Length(x), [&](T u, T v)
    {
      if constexpr (complex) { sum += std::conj(u) * v; }
      else { sum += u * v; }
    }, x, y);
    return sum;
  }

  static sunrealtype nvDotProdReal_Serial(N_Vector x, N_Vector y)
  {
    // Explicit real projection of the Hermitian dot product.
    return std::real(Dot(x, y));
  }

  template<class R>
  static SUNErrCode nvDotProd_Serial(N_Vector x, N_Vector y, R* result)
  {
    if (!result) { return SUN_ERR_ARG_CORRUPT; }
    if constexpr (std::is_same_v<R, suncomplextype> ||
                  std::is_same_v<R, SUNComplexCoefficient>)
    {
      static_assert(sizeof(R) == ComplexABI::bytes);
      ComplexABI::store(result, Dot(x, y));
    }
    else if constexpr (complex)
    {
      return Reject(x, __func__,
                    "Complex dot product requires a complex scalar result ABI");
    }
    else { *result = Dot(x, y); }
    return SUN_SUCCESS;
  }

  static sunrealtype nvMaxNorm_Serial(N_Vector x)
  {
    Part max = 0;
    Visit(Length(x), [&](T value)
    {
      const auto abs = std::abs(value);
      if (abs > max) { max = abs; }
    }, x);
    return max;
  }

  static Part WSqrSum(N_Vector x, N_Vector w, N_Vector id)
  {
    Part sum = 0;
    const auto add = [&](T u, T v)
    {
      const auto abs = std::abs(u * v);
      sum += abs * abs;
    };
    // A mask is active when its real component is positive.
    if (id)
    {
      Visit(Length(x), [&](T u, T v, T mask)
      {
        if (std::real(mask) > 0) { add(u, v); }
      }, x, w, id);
    }
    else { Visit(Length(x), add, x, w); }
    return sum;
  }

  static sunrealtype nvWSqrSumMaskLocal_Serial(N_Vector x, N_Vector w, N_Vector id)
  {
    return WSqrSum(x, w, id);
  }

  static sunrealtype nvWSqrSumLocal_Serial(N_Vector x, N_Vector w)
  {
    return nvWSqrSumMaskLocal_Serial(x, w, nullptr);
  }

  static sunrealtype nvWrmsNormMask_Serial(N_Vector x, N_Vector w, N_Vector id)
  {
    if (Length(x) == 0) { return 0; }
    return std::sqrt(WSqrSum(x, w, id) / Length(x));
  }

  static sunrealtype nvWrmsNorm_Serial(N_Vector x, N_Vector w)
  {
    return nvWrmsNormMask_Serial(x, w, nullptr);
  }

  static sunrealtype nvMin_Serial(N_Vector x)
  {
    // Ordering reductions use the real component, not the magnitude.
    if (Length(x) == 0) { return SUN_BIG_REAL; }
    const auto first = std::real(Load(x, 0));
    auto min = first;
    Visit(Length(x), [&](T value)
    {
      if (std::real(value) < min) { min = std::real(value); }
    }, x);
    return min;
  }

  static sunrealtype nvWL2Norm_Serial(N_Vector x, N_Vector w)
  {
    return std::sqrt(WSqrSum(x, w, nullptr));
  }

  static sunrealtype nvL1Norm_Serial(N_Vector x)
  {
    Part sum = 0;
    Visit(Length(x), [&](T value) { sum += std::abs(value); }, x);
    return sum;
  }

  static void nvCompare_Serial(sunrealtype c, N_Vector x, N_Vector z)
  {
    Map(z, [=](T value) { return std::abs(value) >= c ? Part{1} : Part{}; }, x);
  }

  static sunbooleantype nvInvTest_Serial(N_Vector x, N_Vector z)
  {
    // Unlike a predicate mask, the output contains reciprocals.
    if (!CanWrite(z, __func__, x)) { return SUNFALSE; }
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
    Map(m, [&](T code, T value)
    {
      // Constraints test the real components and emit a real mask.
      const auto constraint = std::real(code);
      const auto abs        = std::abs(constraint);
      const auto product = abs > 0.5 ? std::real(value) * constraint : 0;
      const bool failed  = (abs > 1.5 && product <= 0) ||
                          (abs > 0.5 && product < 0);
      if (failed) { ok = SUNFALSE; }
      return failed ? Part{1} : Part{};
    }, c, x);
    return ok;
  }

  static sunrealtype nvMinQuotient_Serial(N_Vector num, N_Vector denom)
  {
    Part min{};
    bool found = false;
    // Skip zero denominators and order the real part of each quotient.
    Visit(Length(num), [&](T n, T d)
    {
      if (d == T{}) { return; }
      const auto q = std::real(n / d);
      min          = found ? SUNMIN(min, q) : q;
      found        = true;
    }, num, denom);
    return found ? static_cast<sunrealtype>(min) : SUN_BIG_REAL;
  }

  template<class C>
  static void LinearCombination(int n, const C* c, N_Vector* x,
                                N_Vector** array, int column, N_Vector z)
  {
    const auto term = [&](int j) { return x ? x[j] : array[j][column]; };
    if constexpr (Base::mixed)
    {
      for (sunindextype offset = 0; offset < Length(z);)
      {
        const auto count = std::min(Tile, Length(z) - offset);
        T values[Tile], sum[Tile];
        Base::Read(term(0), offset, values, count);
        const T first = Coefficient(c[0]);
        for (sunindextype i = 0; i < count; ++i) { sum[i] = first * values[i]; }
        for (int j = 1; j < n; ++j)
        {
          Base::Read(term(j), offset, values, count);
          const T coeff = Coefficient(c[j]);
          for (sunindextype i = 0; i < count; ++i) { sum[i] += coeff * values[i]; }
        }
        Base::Write(z, offset, sum, count);
        offset += count;
      }
    }
    else
    {
      for (sunindextype i = 0; i < Length(z); ++i)
      {
        T sum = Coefficient(c[0]) * Load(term(0), i);
        for (int j = 1; j < n; ++j) { sum += Coefficient(c[j]) * Load(term(j), i); }
        Store(z, i, sum);
      }
    }
  }

  template<class C>
  static SUNErrCode nvLinearCombination_Serial(int n, const C* c, N_Vector* x,
                                                N_Vector z)
  {
    for (int j = 0; j < n; ++j)
    {
      if (!CanWrite(z, __func__, x[j])) { return SUN_ERR_ARG_INCOMPATIBLE; }
    }
    bool projected = false;
    const auto err = CheckCoefficients(z, __func__, c, n, projected);
    if (err != SUN_SUCCESS) { return err; }
    WarnProjection(projected, z, __func__);
    LinearCombination(n, c, x, nullptr, 0, z);
    return SUN_SUCCESS;
  }

  template<class C>
  static SUNErrCode nvScaleAddMulti_Serial(int n, const C* a, N_Vector x,
                                            N_Vector* y, N_Vector* z)
  {
    bool projected = false;
    for (int j = 0; j < n; ++j)
    {
      if (!CanWrite(z[j], __func__, x, y[j])) { return SUN_ERR_ARG_INCOMPATIBLE; }
      const auto err = CheckCoefficients(z[j], __func__, a + j, 1, projected);
      if (err != SUN_SUCCESS) { return err; }
    }
    // Warn through the context of the vector being written; only read when
    // projected, which implies n > 0.
    WarnProjection(projected, z[0], __func__);
    for (int j = 0; j < n; ++j)
    {
      ForResult<void>([&](auto k)
      {
        k.LinearSum(k.Coefficient(a[j]), x, typename decltype(k)::T{1}, y[j], z[j]);
      }, a[j], x, y[j], z[j]);
    }
    return SUN_SUCCESS;
  }

  template<class R>
  static SUNErrCode nvDotProdMulti_Serial(int n, N_Vector x, N_Vector* y,
                                          R* result)
  {
    if (!result) { return SUN_ERR_ARG_CORRUPT; }
    if constexpr (std::is_same_v<R, sunrealtype>)
    {
      for (int j = 0; j < n; ++j)
      {
        if (IsComplex(x) || IsComplex(y[j]))
        {
          return Reject(x, __func__,
                        "Complex dot product requires a complex scalar result ABI");
        }
      }
    }
    constexpr auto reduction =
      std::is_same_v<R, sunrealtype> ? Reduction::Real : Reduction::Complex;
    for (int j = 0; j < n; ++j)
    {
      // Multi-dot conjugates Y, as does the generic multi-dot fallback.
      const auto err =
        ForResult<SUNErrCode,
                  reduction>([&](auto k)
                             { return k.nvDotProd_Serial(y[j], x, result + j); },
                             y[j], x, result);
      if (err != SUN_SUCCESS) { return err; }
    }
    return SUN_SUCCESS;
  }

  template<class C>
  static SUNErrCode nvLinearSumVectorArray_Serial(int n, C a, N_Vector* x, C b,
                                                   N_Vector* y, N_Vector* z)
  {
    const C coeffs[] = {a, b};
    bool projected   = false;
    for (int j = 0; j < n; ++j)
    {
      if (!CanWrite(z[j], __func__, x[j], y[j])) { return SUN_ERR_ARG_INCOMPATIBLE; }
      const auto err = CheckCoefficients(z[j], __func__, coeffs, 2, projected);
      if (err != SUN_SUCCESS) { return err; }
    }
    WarnProjection(projected, z[0], __func__);
    for (int j = 0; j < n; ++j)
    {
      ForResult<void>([&](auto k)
      {
        k.LinearSum(k.Coefficient(a), x[j], k.Coefficient(b), y[j], z[j]);
      }, a, x[j], b, y[j], z[j]);
    }
    return SUN_SUCCESS;
  }

  template<class C>
  static SUNErrCode nvScaleVectorArray_Serial(int n, const C* a,
                                              N_Vector* x, N_Vector* z)
  {
    bool projected = false;
    for (int j = 0; j < n; ++j)
    {
      if (!CanWrite(z[j], __func__, x[j])) { return SUN_ERR_ARG_INCOMPATIBLE; }
      const auto err = CheckCoefficients(z[j], __func__, a + j, 1, projected);
      if (err != SUN_SUCCESS) { return err; }
    }
    WarnProjection(projected, z[0], __func__);
    for (int j = 0; j < n; ++j)
    {
      ForResult<void>([&](auto k) { k.Scale(k.Coefficient(a[j]), x[j], z[j]); },
                      a[j], x[j], z[j]);
    }
    return SUN_SUCCESS;
  }

  template<class C>
  static SUNErrCode nvConstVectorArray_Serial(int n, C a, N_Vector* z)
  {
    bool projected = false;
    for (int j = 0; j < n; ++j)
    {
      const auto err = CheckCoefficients(z[j], __func__, &a, 1, projected);
      if (err != SUN_SUCCESS) { return err; }
    }
    WarnProjection(projected, z[0], __func__);
    for (int j = 0; j < n; ++j)
    {
      ForResult<void>([&](auto k) { k.Const(k.Coefficient(a), z[j]); }, a, z[j]);
    }
    return SUN_SUCCESS;
  }

  static SUNErrCode nvWrmsNormMaskVectorArray_Serial(int n, N_Vector* x,
                                                     N_Vector* w, N_Vector id,
                                                     sunrealtype* result)
  {
    if (!result) { return SUN_ERR_ARG_CORRUPT; }
    for (int j = 0; j < n; ++j)
    {
      const auto norm = [&](auto k) { return k.nvWrmsNormMask_Serial(x[j], w[j], id); };
      result[j] =
        id ? ForResult<sunrealtype, Reduction::Real>(norm, x[j], w[j], id, result)
           : ForResult<sunrealtype, Reduction::Real>(norm, x[j], w[j], result);
    }
    return SUN_SUCCESS;
  }

  static SUNErrCode nvWrmsNormVectorArray_Serial(int n, N_Vector* x, N_Vector* w,
                                                 sunrealtype* result)
  {
    return nvWrmsNormMaskVectorArray_Serial(n, x, w, nullptr, result);
  }

  template<class C>
  static SUNErrCode nvScaleAddMultiVectorArray_Serial(int n, int m, const C* a,
                                                      N_Vector* x, N_Vector** y,
                                                      N_Vector** z)
  {
    bool projected = false;
    for (int k = 0; k < m; ++k)
    {
      for (int j = 0; j < n; ++j)
      {
        if (!CanWrite(z[k][j], __func__, x[j], y[k][j]))
        {
          return SUN_ERR_ARG_INCOMPATIBLE;
        }
        const auto err = CheckCoefficients(z[k][j], __func__, a + k, 1,
                                           projected);
        if (err != SUN_SUCCESS) { return err; }
      }
    }
    WarnProjection(projected, z[0][0], __func__);
    for (int k = 0; k < m; ++k)
    {
      for (int j = 0; j < n; ++j)
      {
        ForResult<void>([&](auto kernels)
        {
          kernels.LinearSum(kernels.Coefficient(a[k]), x[j],
                            typename decltype(kernels)::T{1}, y[k][j], z[k][j]);
        }, a[k], x[j], y[k][j], z[k][j]);
      }
    }
    return SUN_SUCCESS;
  }

  template<class C>
  static SUNErrCode nvLinearCombinationVectorArray_Serial(int n, int m, const C* c,
                                                          N_Vector** x,
                                                          N_Vector* z)
  {
    bool projected = false;
    for (int j = 0; j < n; ++j)
    {
      for (int k = 0; k < m; ++k)
      {
        if (!CanWrite(z[j], __func__, x[k][j])) { return SUN_ERR_ARG_INCOMPATIBLE; }
      }
      const auto err = CheckCoefficients(z[j], __func__, c, m, projected);
      if (err != SUN_SUCCESS) { return err; }
    }
    WarnProjection(projected, z[0], __func__);
    for (int j = 0; j < n; ++j)
    {
      if constexpr (Base::mixed)
      {
        Operands operands;
        operands.CheckAll(c, z[j]);
        for (int k = 0; k < m; ++k) { operands.Check(x[k][j]); }
        RunFormat<void>(operands, [&](auto kernels)
        {
          kernels.LinearCombination(m, c, nullptr, x, j, z[j]);
        });
      }
      else { LinearCombination(m, c, nullptr, x, j, z[j]); }
    }
    return SUN_SUCCESS;
  }
};

// An array call is preflighted as a whole, then each output's arithmetic
// joins only the formats contributing to it (including its destination).
using ComputeFormats = sp::format_list<
  SUN_PRECISION_SINGLE, SUN_PRECISION_DOUBLE, SUN_PRECISION_COMPLEX_SINGLE,
  SUN_PRECISION_COMPLEX_DOUBLE
#if defined(SUNDIALS_EXTENDED_PRECISION)
  , SUN_PRECISION_EXTENDED, SUN_PRECISION_COMPLEX_EXTENDED
#endif
  >;

template<class R, Reduction Red, class F>
R RunFormat(const Operands& operands, F&& op)
{
  std::conditional_t<std::is_void_v<R>, bool, R> result{};
  const auto invoke = [&](auto kernel)
  {
    if constexpr (std::is_void_v<R>) { op(kernel); }
    else { result = op(kernel); }
  };
  if (operands.uniform != SUN_PRECISION_COMPOSITE)
  {
    sp::dispatch_known<Formats>(operands.uniform, [&](auto id)
    {
      constexpr auto free = sp::compute_for<sp::op_kind::scalar_free, id.value>;
      constexpr auto scalar =
        sp::compute_for<sp::op_kind::scalar_carrying, id.value>;
      if constexpr (Red == Reduction::Real)
      {
        constexpr auto reduction = sp::join(free, WorkingReal);
        invoke(
          SameFormatKernels<Storage<id.value, sp::compute_type<reduction>>>{});
      }
      else if constexpr (Red == Reduction::Complex)
      {
        constexpr auto reduction = sp::join(free, WorkingComplex);
        invoke(
          SameFormatKernels<Storage<id.value, sp::compute_type<reduction>>>{});
      }
      else if constexpr (free != scalar)
      {
        if (operands.carries_scalar)
        {
          invoke(SameFormatKernels<Storage<id.value, sp::compute_type<scalar>>>{});
        }
        else
        {
          invoke(SameFormatKernels<Storage<id.value, sp::compute_type<free>>>{});
        }
      }
      else
      {
        invoke(SameFormatKernels<Storage<id.value, sp::compute_type<free>>>{});
      }
      return SUN_SUCCESS;
    });
  }
  else
  {
    sp::dispatch_known<ComputeFormats>(operands.Compute(), [&](auto id)
    {
      invoke(SameFormatKernels<MixedStorage<id.value>>{});
      return SUN_SUCCESS;
    });
  }
  if constexpr (!std::is_void_v<R>) { return result; }
}

} // namespace sundials::serial

#endif
