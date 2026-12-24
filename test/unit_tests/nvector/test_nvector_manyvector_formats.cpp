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

#include <array>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <type_traits>
#include <vector>

#ifdef TEST_MPIMANYVECTOR
#include <nvector/nvector_mpimanyvector.h>
#include <nvector/nvector_mpiplusx.h>
#else
#include <nvector/nvector_manyvector.h>
#endif
#include <nvector/nvector_serial.h>
#include <sundials/sundials_nvector.hpp>
#include <sunlinsol/sunlinsol_spgmr.h>

#define CHECK(condition)                                                   \
  do {                                                                     \
    if (!(condition))                                                      \
    {                                                                      \
      std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); \
      return false;                                                        \
    }                                                                      \
  }                                                                        \
  while (0)

namespace {

using Vector  = std::unique_ptr<N_Vector_, decltype(&N_VDestroy)>;
using Complex = suncomplextype;

#ifdef TEST_MPIMANYVECTOR
constexpr auto subvector    = N_VGetSubvector_MPIManyVector;
constexpr auto enable_fused = N_VEnableFusedOps_MPIManyVector;
#else
constexpr auto subvector    = N_VGetSubvector_ManyVector;
constexpr auto enable_fused = N_VEnableFusedOps_ManyVector;
#endif

template<size_t N>
Vector make_many(N_Vector (&children)[N], SUNContext ctx)
{
#ifdef TEST_MPIMANYVECTOR
  return {N_VMake_MPIManyVector(MPI_COMM_WORLD, N, children, ctx), N_VDestroy};
#else
  return {N_VNew_ManyVector(N, children, ctx), N_VDestroy};
#endif
}

SUNComplexCoefficient coefficient(Complex value)
{
#if defined(_MSC_VER)
  return SUNComplexCoefficient{{value.real(), value.imag()}};
#else
  SUNComplexCoefficient c;
  __real__ c = value.real();
  __imag__ c = value.imag();
  return c;
#endif
}

#ifdef TEST_MIXED_REAL_FORMATS
using Layout  = std::array<SUNPrecision, 3>;
using Lengths = std::array<sunindextype, 3>;

#ifdef TEST_MPIMANYVECTOR
constexpr auto clone_layout = N_VCloneWithPrecisions_MPIManyVector;
#else
constexpr auto clone_layout = N_VCloneWithPrecisions_ManyVector;
#endif

double value(int rank, int child, sunindextype i)
{
  return 16 * rank + 4 * child + i + 0.5;
}

bool check_children(N_Vector v, const Layout& layout, const Lengths& lengths,
                    int rank, double factor = 1)
{
  for (int child = 0; child < 3; ++child)
  {
    N_Vector sub = subvector(v, child);
    CHECK(sub);
#ifdef TEST_MPIMANYVECTOR
    if (child == 1)
    {
      CHECK(N_VGetVectorID(sub) == SUNDIALS_NVEC_MPIPLUSX);
      CHECK(N_VGetLength(sub) == 9 && N_VGetLocalLength(sub) == lengths[child]);
      CHECK(N_VGetPrecision(sub) == layout[child]);
      sub = N_VGetLocalVector_MPIPlusX(sub);
    }
#endif
    CHECK(sub && N_VGetPrecision(sub) == layout[child]);
    CHECK(N_VGetLength(sub) == lengths[child]);
    const void* data = N_VGetArrayPointerRaw(sub);
    CHECK(data);
    for (sunindextype i = 0; i < lengths[child]; ++i)
    {
      const double actual = layout[child] == SUN_PRECISION_SINGLE
                              ? static_cast<const float*>(data)[i]
                              : static_cast<const double*>(data)[i];
      CHECK(actual == factor * value(rank, child, i));
    }
  }
  return true;
}

bool check_buffers(N_Vector source, N_Vector clone, const Lengths& lengths,
                   int rank)
{
  std::vector<unsigned char> expected;
  const auto append = [&](const auto& element)
  {
    const auto* bytes = reinterpret_cast<const unsigned char*>(&element);
    expected.insert(expected.end(), bytes, bytes + sizeof(element));
  };
  // Three floats leave the first double at an unaligned packed offset.
  for (int child = 0; child < 3; ++child)
  {
    for (sunindextype i = 0; i < lengths[child]; ++i)
    {
      if (child == 1) { append(value(rank, child, i)); }
      else { append(static_cast<float>(value(rank, child, i))); }
    }
  }

  sunindextype size = 0;
  CHECK(N_VBufSize(source, &size) == SUN_SUCCESS);
  CHECK(size == static_cast<sunindextype>(expected.size()));
  std::vector<unsigned char> packed(expected.size() + 2, 0xa5);
  CHECK(N_VBufPack(source, packed.data()) == SUN_SUCCESS);
  CHECK(std::memcmp(packed.data(), expected.data(), expected.size()) == 0);
  CHECK(packed[expected.size()] == 0xa5 && packed.back() == 0xa5);

  N_VConst(-1, clone);
  CHECK(N_VBufUnpack(clone, expected.data()) == SUN_SUCCESS);
  return true;
}

bool test_formats(SUNContext ctx, int rank)
{
  const Lengths lengths{3, 4 + rank, 2};
  constexpr Layout mixed{SUN_PRECISION_SINGLE, SUN_PRECISION_DOUBLE,
                         SUN_PRECISION_SINGLE};
  constexpr Layout swapped{SUN_PRECISION_DOUBLE, SUN_PRECISION_SINGLE,
                           SUN_PRECISION_DOUBLE};
  constexpr Layout all_double{SUN_PRECISION_DOUBLE, SUN_PRECISION_DOUBLE,
                              SUN_PRECISION_DOUBLE};
  float first[3], last[2];
  double middle[5];
  for (sunindextype i = 0; i < lengths[0]; ++i)
  {
    first[i] = value(rank, 0, i);
  }
  for (sunindextype i = 0; i < lengths[1]; ++i)
  {
    middle[i] = value(rank, 1, i);
  }
  for (sunindextype i = 0; i < lengths[2]; ++i) { last[i] = value(rank, 2, i); }

  Vector a(N_VMakeWithPrecision_Serial(lengths[0], mixed[0], first, ctx),
           N_VDestroy);
  Vector b(N_VMakeWithPrecision_Serial(lengths[1], mixed[1], middle, ctx),
           N_VDestroy);
  Vector c(N_VMakeWithPrecision_Serial(lengths[2], mixed[2], last, ctx),
           N_VDestroy);
  CHECK(a && b && c);
  N_Vector children[]{a.get(), b.get(), c.get()};
#ifdef TEST_MPIMANYVECTOR
  Vector plusx(N_VMake_MPIPlusX(MPI_COMM_WORLD, b.get(), ctx), N_VDestroy);
  CHECK(plusx);
  children[1]                          = plusx.get();
  constexpr sunindextype global_length = 19;
#else
  constexpr sunindextype global_length = 9;
#endif
  auto source = make_many(children, ctx);
  CHECK(source);
  const auto x = source.get();
  CHECK(N_VGetLength(x) == global_length && N_VGetLocalLength(x) == 9 + rank);
  CHECK(N_VGetPrecision(x) == SUN_PRECISION_COMPOSITE);
  CHECK(check_children(x, mixed, lengths, rank));
  for (int i = 0; i < 3; ++i) { CHECK(subvector(x, i) == children[i]); }

  Vector same(N_VClone(x), N_VDestroy);
  Vector uniform(N_VCloneWithPrecision(x, SUN_PRECISION_DOUBLE), N_VDestroy);
  Vector changed(clone_layout(x, swapped.data()), N_VDestroy);
  CHECK(same && uniform && changed);
  CHECK(N_VGetPrecision(same.get()) == SUN_PRECISION_COMPOSITE);
  CHECK(N_VGetPrecision(uniform.get()) == SUN_PRECISION_DOUBLE);
  CHECK(N_VGetPrecision(changed.get()) == SUN_PRECISION_COMPOSITE);
  for (const auto v : {same.get(), uniform.get(), changed.get()})
  {
    CHECK(N_VGetVectorID(v) == N_VGetVectorID(x));
    CHECK(N_VGetLength(v) == global_length && N_VGetLocalLength(v) == 9 + rank);
    for (int i = 0; i < 3; ++i) { CHECK(subvector(v, i) != children[i]); }
  }

  constexpr Layout invalid{SUN_PRECISION_SINGLE, SUN_PRECISION_NONE,
                           SUN_PRECISION_DOUBLE};
  Vector rejected(clone_layout(x, invalid.data()), N_VDestroy);
  CHECK(!rejected);
  (void)SUNContext_GetLastError(ctx);

  // Same total length on every rank, but different child boundaries on rank 0.
  N_Vector reordered[]{subvector(same.get(), rank == 0 ? 2 : 0),
                       subvector(same.get(), 1),
                       subvector(same.get(), rank == 0 ? 0 : 2)};
  auto candidate = make_many(reordered, ctx);
  CHECK(candidate && N_VGetLength(candidate.get()) == global_length);
  CHECK(N_VGetLocalLength(candidate.get()) == 9 + rank);

  // Only rank zero enters these local calls. An accidental collective hangs
  // against rank one's barrier and is reported by the CTest timeout.
  if (rank == 0)
  {
    CHECK(N_VGetPrecision(x) == SUN_PRECISION_COMPOSITE);
    CHECK(check_buffers(x, same.get(), lengths, rank));
    CHECK(check_children(same.get(), mixed, lengths, rank));
    CHECK(N_VConvert(x, uniform.get()) == SUN_SUCCESS);
    CHECK(check_children(uniform.get(), all_double, lengths, rank));
    CHECK(N_VConvert(x, changed.get()) == SUN_SUCCESS);
    CHECK(check_children(changed.get(), swapped, lengths, rank));
  }
#ifdef TEST_MPIMANYVECTOR
  CHECK(MPI_Barrier(MPI_COMM_WORLD) == MPI_SUCCESS);
#endif
  CHECK(N_VConvert(x, candidate.get()) ==
        (rank == 0 ? SUN_ERR_ARG_INCOMPATIBLE : SUN_SUCCESS));
  (void)SUNContext_GetLastError(ctx);
  candidate.reset();

  CHECK(N_VConvert(x, uniform.get()) == SUN_SUCCESS);
  CHECK(N_VConvert(x, changed.get()) == SUN_SUCCESS);
  N_VConst(-7, same.get());
  N_VLinearSum(2, uniform.get(), -1, changed.get(), same.get());
  CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);
  CHECK(check_children(x, mixed, lengths, rank));
  CHECK(check_children(same.get(), mixed, lengths, rank));

  // The parent borrows its children; the clones own distinct children and
  // remain usable after all source handles have been destroyed.
  source.reset();
  CHECK(N_VGetArrayPointerRaw(a.get()) == first);
  CHECK(N_VGetArrayPointerRaw(b.get()) == middle);
  CHECK(N_VGetArrayPointerRaw(c.get()) == last);
#ifdef TEST_MPIMANYVECTOR
  CHECK(N_VGetLocalVector_MPIPlusX(plusx.get()) == b.get());
  plusx.reset();
#endif
  a.reset();
  b.reset();
  c.reset();
  // Explicit coefficients project independently for both real child widths.
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  // Exercise a legacy real child without an explicit complex scale slot.
  subvector(changed.get(), 0)->ops->nvscalecomplex = nullptr;
#endif
  CHECK(N_VScaleComplex(coefficient({2, 3}), same.get(), changed.get()) ==
        SUN_SUCCESS);
  CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);
  CHECK(check_children(same.get(), mixed, lengths, rank));
  CHECK(check_children(uniform.get(), all_double, lengths, rank));
  CHECK(check_children(changed.get(), swapped, lengths, rank, 2));

  const auto dot_for_rank = [](int r)
  {
    double sum = 0;
    const Lengths lens{3, 4 + r, 2};
    for (int child = 0; child < 3; ++child)
    {
      for (sunindextype i = 0; i < lens[child]; ++i)
      {
        const double elem = value(r, child, i);
        sum += 2 * elem * elem;
      }
    }
    return sum;
  };
  sunrealtype dot = 0;
  if (rank == 0)
  {
    CHECK(N_VDotProdLocalReal(same.get(), changed.get(), &dot) == SUN_SUCCESS);
    CHECK(dot == dot_for_rank(rank));
  }
#ifdef TEST_MPIMANYVECTOR
  CHECK(MPI_Barrier(MPI_COMM_WORLD) == MPI_SUCCESS);
  CHECK(N_VDotProdLocalReal(same.get(), changed.get(), &dot) == SUN_SUCCESS);
  CHECK(dot == dot_for_rank(rank));
  const double global_dot = dot_for_rank(0) + dot_for_rank(1);
#else
  const double global_dot = dot_for_rank(0);
#endif
  CHECK(N_VDotProdReal(same.get(), changed.get(), &dot) == SUN_SUCCESS);
  CHECK(dot == global_dot);
  Complex complex_dot{17, 19};
  CHECK(N_VDotProdComplex(same.get(), changed.get(), &complex_dot) == SUN_SUCCESS);
  CHECK(complex_dot == Complex(global_dot));
  return true;
}
#endif

template<class T>
bool test_complex_slots(SUNContext ctx, int rank, SUNPrecision precision)
{
  constexpr bool real_storage = std::is_arithmetic_v<T>;
  const auto store            = [](Complex value)
  {
    if constexpr (real_storage) { return static_cast<T>(value.real()); }
    else { return static_cast<T>(value); }
  };
  const auto entry = [](int r, int input, int i) -> Complex
  {
    const sunrealtype re = input == 0 ? r + i + 1 : 2 * r - i + 3;
    const sunrealtype im = input == 0 ? i + 2 * r + 1 : 3 + r - 2 * i;
    return {re, real_storage ? sunrealtype{0} : im};
  };
  const auto make_nested = [&](T* data)
  {
    struct
    {
      Vector first, middle, last;
      Vector nested{nullptr, N_VDestroy}, parent{nullptr, N_VDestroy};
    } fixture{{N_VMakeWithPrecision_Serial(1, precision, data, ctx), N_VDestroy},
              {N_VMakeWithPrecision_Serial(2, precision, data + 1, ctx),
               N_VDestroy},
              {N_VMakeWithPrecision_Serial(1, precision, data + 3, ctx),
               N_VDestroy}};
    if (!fixture.first || !fixture.middle || !fixture.last) { return fixture; }
#ifdef TEST_MPIMANYVECTOR
    fixture.nested.reset(
      N_VMake_MPIPlusX(MPI_COMM_WORLD, fixture.middle.get(), ctx));
#else
    N_Vector leaves[]{fixture.middle.get()};
    fixture.nested = make_many(leaves, ctx);
#endif
    if (fixture.nested)
    {
      N_Vector children[]{fixture.first.get(), fixture.nested.get(),
                          fixture.last.get()};
      fixture.parent = make_many(children, ctx);
    }
    return fixture;
  };
  T xv[4], yv[4];
  for (int i = 0; i < 4; ++i)
  {
    xv[i] = store(entry(rank, 0, i));
    yv[i] = store(entry(rank, 1, i));
  }
  const auto input_x = make_nested(xv), input_y = make_nested(yv);
  const auto& x = input_x.parent;
  const auto& y = input_y.parent;
  CHECK(x && y);
  Vector z(N_VClone(x.get()), N_VDestroy), w(N_VClone(x.get()), N_VDestroy);
  CHECK(z && w);
  const auto matches = [&](N_Vector v, const auto& expected)
  {
    int i = 0;
    for (int child = 0; child < 3; ++child)
    {
      N_Vector leaf = subvector(v, child);
      if (child == 1) { leaf = subvector(leaf, 0); }
      const auto* data = static_cast<const T*>(N_VGetArrayPointerRaw(leaf));
      CHECK(data);
      for (int j = 0; j < (child == 1 ? 2 : 1); ++j, ++i)
      {
        CHECK(data[j] == store(expected(Complex(xv[i]), Complex(yv[i]))));
      }
    }
    return true;
  };

  const Complex a{2, 1}, b{-1, 3}, c{3, -2};
  const auto coeff_a = Complex(store(a)), coeff_b = Complex(store(b));
  const auto coeff_c    = Complex(store(c));
  const auto linear_sum = [&](Complex u, Complex v)
  { return coeff_a * u + coeff_b * v; };
  const auto combination = [&](Complex u, Complex v)
  { return (coeff_a + coeff_c) * u + coeff_b * v; };
  N_Vector X[]{x.get(), y.get()}, Y[]{y.get(), x.get()}, Z[]{z.get(), w.get()};
  Complex coeffs[]{a, b, c};
  const auto check_scale = [&]()
  {
    CHECK(N_VScaleComplex(coefficient(a), x.get(), z.get()) == SUN_SUCCESS);
    return matches(z.get(), [&](Complex u, Complex) { return coeff_a * u; });
  };
  if (rank == 0) { CHECK(check_scale()); }
#ifdef TEST_MPIMANYVECTOR
  CHECK(MPI_Barrier(MPI_COMM_WORLD) == MPI_SUCCESS);
  if (rank != 0) { CHECK(check_scale()); }
#endif
  CHECK(N_VConstComplex(coefficient(a), z.get()) == SUN_SUCCESS);
  CHECK(matches(z.get(), [&](Complex, Complex) { return coeff_a; }));
  CHECK(N_VAddConstComplex(x.get(), coefficient(b), z.get()) == SUN_SUCCESS);
  CHECK(matches(z.get(), [&](Complex u, Complex) { return u + coeff_b; }));
  CHECK(N_VLinearSumComplex(coefficient(a), x.get(), coefficient(b), y.get(),
                            z.get()) == SUN_SUCCESS);
  CHECK(matches(z.get(), linear_sum));

  for (const auto enabled : {SUNFALSE, SUNTRUE})
  {
    for (const auto v : {x.get(), z.get()})
    {
      CHECK(enable_fused(v, enabled) == SUN_SUCCESS);
    }
    CHECK(N_VLinearCombinationComplex(2, coeffs, X, z.get()) == SUN_SUCCESS);
    CHECK(matches(z.get(), linear_sum));
    CHECK(N_VScaleAddMultiComplex(2, coeffs, x.get(), Y, Z) == SUN_SUCCESS);
    CHECK(matches(z.get(), [&](Complex u, Complex v) { return coeff_a * u + v; }));
    CHECK(matches(w.get(), [&](Complex u, Complex) { return coeff_b * u + u; }));

    // The outer array is indexed by sum and has a different extent from Z.
    N_Vector* inputs[]{X, Y, X};
    CHECK(N_VLinearCombinationVectorArrayComplex(2, 3, coeffs, inputs, Z) ==
          SUN_SUCCESS);
    CHECK(matches(z.get(), combination));
    CHECK(matches(w.get(),
                  [&](Complex u, Complex v) { return combination(v, u); }));
  }

  const auto multi_reference = [&](int r)
  {
    std::array<Complex, 3> sums{};
    for (int i = 0; i < 4; ++i)
    {
      const auto u = entry(r, 0, i), v = entry(r, 1, i);
      sums[0] += std::conj(v) * u;
      sums[1] += std::conj(u) * u;
      sums[2] += std::conj(combination(u, v)) * u;
    }
    return sums;
  };
  // Multi-dot conjugates the array operands, unlike single-dot.
  N_Vector operands[]{y.get(), x.get(), z.get()};
  const auto local = multi_reference(rank);
  auto global      = local;
#ifdef TEST_MPIMANYVECTOR
  const auto remote = multi_reference(1 - rank);
  for (size_t i = 0; i < global.size(); ++i) { global[i] += remote[i]; }
#endif
  const Complex sentinel{17, 19};
  const auto check_dots = [&](auto single, auto multi, const auto& expected)
  {
    Complex result = sentinel;
    CHECK(single(x.get(), y.get(), &result) == SUN_SUCCESS);
    CHECK(result == std::conj(expected[0]));
    CHECK(single(y.get(), x.get(), &result) == SUN_SUCCESS);
    CHECK(result == expected[0]);
    std::array<Complex, 4> dots{sentinel, sentinel, sentinel, sentinel};
    const auto untouched = dots;
    CHECK(multi(0, x.get(), nullptr, dots.data()) == SUN_SUCCESS);
    CHECK(multi(-1, x.get(), operands, dots.data()) == SUN_ERR_ARG_OUTOFRANGE);
    CHECK(dots == untouched);
    CHECK(multi(1, x.get(), operands, dots.data()) == SUN_SUCCESS);
    CHECK(dots[0] == expected[0] && dots[1] == sentinel);
    CHECK(multi(3, x.get(), operands, dots.data()) == SUN_SUCCESS);
    CHECK(dots[0] == expected[0] && dots[1] == expected[1] &&
          dots[2] == expected[2] && dots[3] == sentinel);
    return true;
  };
  // Rank one waits while rank zero checks that both local paths are noncollective.
  if (rank == 0)
  {
    CHECK(check_dots(N_VDotProdLocalComplex, N_VDotProdMultiLocalComplex, local));
  }
#ifdef TEST_MPIMANYVECTOR
  CHECK(MPI_Barrier(MPI_COMM_WORLD) == MPI_SUCCESS);
  std::array<Complex, 3> reduced{sentinel, sentinel, sentinel};
  CHECK(N_VDotProdMultiLocalComplex(3, x.get(), operands, reduced.data()) ==
        SUN_SUCCESS);
  CHECK(reduced == local);
  CHECK(N_VDotProdMultiAllReduceComplex(3, x.get(), reduced.data()) ==
        SUN_SUCCESS);
  CHECK(reduced == global);
  std::array<Complex, 3> direct{sentinel, sentinel, sentinel};
  CHECK(N_VDotProdMultiComplex(3, x.get(), operands, direct.data()) ==
        SUN_SUCCESS);
  CHECK(direct == reduced);
#endif
  CHECK(check_dots(N_VDotProdComplex, N_VDotProdMultiComplex, global));

#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  if constexpr (!real_storage)
  {
    const auto check_rejected =
      [&](auto single, auto multi, N_Vector u, N_Vector v, N_Vector* inputs)
    {
      sunscalartype scalar = 17, dots[]{17, 19};
      CHECK(single(u, v, &scalar) == SUN_ERR_ARG_INCOMPATIBLE && scalar == 17);
      CHECK(multi(2, u, inputs, dots) == SUN_ERR_ARG_INCOMPATIBLE);
      CHECK(dots[0] == 17 && dots[1] == 19);
      (void)SUNContext_GetLastError(ctx);
      return true;
    };
    if (rank == 0)
    {
      CHECK(check_rejected(N_VDotProdLocal, N_VDotProdMultiLocal, x.get(),
                           y.get(), X));
    }
#ifdef TEST_MPIMANYVECTOR
    CHECK(MPI_Barrier(MPI_COMM_WORLD) == MPI_SUCCESS);
#endif
    CHECK(check_rejected(N_VDotProd, N_VDotProdMulti, x.get(), y.get(), X));
#ifdef TEST_MPIMANYVECTOR
    // Only rank zero has a complex leaf in the second array operand. Even
    // rank one's valid local result must not be published by the global calls.
    sunscalartype real_value = rank + 2;
    Vector real_leaf(N_VMake_Serial(1, &real_value, ctx), N_VDestroy);
    CHECK(real_leaf);
    N_Vector reals[]{real_leaf.get()};
    N_Vector asymmetric[]{rank == 0 ? subvector(y.get(), 0) : real_leaf.get()};
    auto real = make_many(reals, ctx), mixed = make_many(asymmetric, ctx);
    CHECK(real && mixed);
    N_Vector inputs[]{real.get(), mixed.get()};
    if (rank == 0)
    {
      CHECK(check_rejected(N_VDotProdLocal, N_VDotProdMultiLocal, real.get(),
                           mixed.get(), inputs));
    }
    else
    {
      sunscalartype dots[2]{};
      CHECK(N_VDotProdMultiLocal(2, real.get(), inputs, dots) == SUN_SUCCESS);
      CHECK(dots[0] == 9 && dots[1] == 9);
    }
    CHECK(check_rejected(N_VDotProd, N_VDotProdMulti, real.get(), mixed.get(),
                         inputs));
#endif
  }
#endif
  CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);
  return true;
}

// A distributed leaf such as a PETSc, hypre or Trilinos vector has a
// communicator but no nvgetlocallength. The real-coefficient fused ops must
// still accept it (their output preflight checks only leaf writability).
bool test_leaf_without_local_length(SUNContext ctx)
{
  std::vector<Vector> leaves, vectors;
  const auto make = [&](sunscalartype value) -> N_Vector
  {
    Vector a(N_VNew_Serial(2, ctx), N_VDestroy);
    Vector b(N_VNew_Serial(3, ctx), N_VDestroy);
    if (!a || !b) { return nullptr; }
    N_VConst(value, a.get());
    N_VConst(value, b.get());
    N_Vector children[] = {a.get(), b.get()};
    Vector v            = make_many(children, ctx);
    if (!v || enable_fused(v.get(), SUNTRUE) != SUN_SUCCESS) { return nullptr; }
    b->ops->nvgetlocallength  = nullptr;
    b->ops->nvgetcommunicator = [](N_Vector) -> SUNComm
    {
#if SUNDIALS_MPI_ENABLED
      return MPI_COMM_WORLD;
#else
      return 1;
#endif
    };
    leaves.push_back(std::move(a));
    leaves.push_back(std::move(b));
    vectors.push_back(std::move(v));
    return vectors.back().get();
  };
  const auto has_value = [](N_Vector v, sunscalartype expected)
  {
    for (sunindextype i = 0; i < 2; ++i)
    {
      N_Vector sub = subvector(v, i);
      if (!sub) { return false; }
      sunscalartype* data = N_VGetArrayPointer(sub);
      if (!data) { return false; }
      for (sunindextype k = 0; k < (i == 0 ? 2 : 3); ++k)
      {
        if (data[k] != expected) { return false; }
      }
    }
    return true;
  };

  N_Vector x = make(1), y = make(2), z = make(0), w = make(0);
  CHECK(x && y && z && w);
  N_Vector X[] = {x, y}, Y[] = {y, x}, Yy[] = {y, y}, Z[] = {z, w};

  sunscalartype c[] = {2, 3};
  CHECK(N_VLinearCombination(2, c, X, z) == SUN_SUCCESS);
  CHECK(has_value(z, 8));

  sunscalartype a[] = {1, 2};
  CHECK(N_VScaleAddMulti(2, a, x, Yy, Z) == SUN_SUCCESS);
  CHECK(has_value(z, 3) && has_value(w, 4));

  CHECK(N_VLinearSumVectorArray(2, 2, X, 1, Y, Z) == SUN_SUCCESS);
  CHECK(has_value(z, 4) && has_value(w, 5));

  sunscalartype s[] = {3, 4};
  CHECK(N_VScaleVectorArray(2, s, X, Z) == SUN_SUCCESS);
  CHECK(has_value(z, 3) && has_value(w, 8));

  CHECK(SUNContext_GetLastError(ctx) == SUN_SUCCESS);
  return true;
}

#ifdef TEST_MPIMANYVECTOR
bool test_missing_local_dot(SUNContext ctx)
{
  Vector child(N_VNew_Serial(1, ctx), N_VDestroy);
  CHECK(child);
  N_Vector children[] = {child.get()};
  auto v = make_many(children, ctx);
  CHECK(v);
  child->ops->nvgetcommunicator = [](N_Vector) { return MPI_COMM_WORLD; };
  child->ops->nvdotprodlocal    = nullptr;
  child->ops->nvdotprod = [](N_Vector, N_Vector, sunscalartype*) -> SUNErrCode
  { return SUN_ERR_OP_FAIL; };

  sunscalartype dot = -9;
  CHECK(N_VDotProdLocal(v.get(), v.get(), &dot) == SUN_ERR_NOT_IMPLEMENTED);
  CHECK(dot == sunscalartype{-9});
  return true;
}
#endif

#if defined(SUNDIALS_SCALAR_TYPE_REAL) && defined(TEST_COMPLEX_SINGLE)
bool test_solver_domain(SUNContext ctx, int rank)
{
  Vector real(N_VNew_Serial(1, ctx), N_VDestroy);
  Vector complex(N_VNewWithPrecision_Serial(1, SUN_PRECISION_COMPLEX_SINGLE, ctx),
                 N_VDestroy);
  CHECK(real && complex);
  using Solver = std::unique_ptr<SUNLinearSolver_, decltype(&SUNLinSolFree)>;

  N_Vector children[] = {real.get(), complex.get()};
  auto mixed = make_many(children, ctx);
  CHECK(mixed);
  // The cached answer: a plain clone keeps it, a real-format clone drops it.
  const auto has_complex = [](N_Vector v)
  { return v->ops->nvhascomplexdata(v) == SUNTRUE; };
  CHECK(has_complex(mixed.get()));
  Vector copy(N_VClone(mixed.get()), N_VDestroy);
  Vector reals(N_VCloneWithPrecision(mixed.get(), SUN_PRECISION_WORKING),
               N_VDestroy);
  CHECK(copy && reals && has_complex(copy.get()) && !has_complex(reals.get()));
  Solver rejected(SUNLinSol_SPGMR(mixed.get(), SUN_PREC_NONE, 2, ctx),
                  SUNLinSolFree);
  CHECK(!rejected);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);

#ifdef TEST_MPIMANYVECTOR
  N_Vector local[] = {rank == 0 ? real.get() : complex.get()};
  auto asymmetric = make_many(local, ctx);
  CHECK(asymmetric);
  // Agreed at construction: every rank sees the complex child, and plain
  // clones keep the agreed answer instead of recomputing it locally.
  CHECK(has_complex(asymmetric.get()));
  Vector acopy(N_VClone(asymmetric.get()), N_VDestroy);
  Vector aempty(N_VCloneEmpty(asymmetric.get()), N_VDestroy);
  CHECK(acopy && aempty && has_complex(acopy.get()) &&
        has_complex(aempty.get()));
  rejected.reset(SUNLinSol_SPGMR(asymmetric.get(), SUN_PREC_NONE, 2, ctx));
  CHECK(!rejected);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);

  local[0] = real.get();
  auto uniform = make_many(local, ctx);
  CHECK(uniform);
  Solver supported(SUNLinSol_SPGMR(uniform.get(), SUN_PREC_NONE, 2, ctx),
                   SUNLinSolFree);
  CHECK(supported);
  // Per-subvector precisions may differ by rank; the clone agrees the answer.
  const SUNPrecision layout[] = {rank == 0 ? SUN_PRECISION_COMPLEX_SINGLE
                                           : SUN_PRECISION_WORKING};
  Vector lopsided(N_VCloneWithPrecisions_MPIManyVector(uniform.get(), layout),
                  N_VDestroy);
  CHECK(lopsided && has_complex(lopsided.get()));
#else
  (void)rank;
#endif
  return true;
}

bool test_incompatible_destination(SUNContext ctx)
{
  Vector real(N_VNew_Serial(1, ctx), N_VDestroy);
  Vector complex(N_VNewWithPrecision_Serial(1, SUN_PRECISION_COMPLEX_SINGLE, ctx),
                 N_VDestroy);
  Vector first(N_VNew_Serial(1, ctx), N_VDestroy);
  Vector second(N_VNew_Serial(1, ctx), N_VDestroy);
  CHECK(real && complex && first && second);
  N_VConst(7, real.get());
  N_VConst(-9, first.get());
  N_VConst(-9, second.get());
  N_Vector inputs[] = {real.get(), complex.get()};
  N_Vector outputs[] = {first.get(), second.get()};
  auto source = make_many(inputs, ctx);
  auto dest   = make_many(outputs, ctx);
  CHECK(source && dest);
  CHECK(enable_fused(dest.get(), SUNTRUE) == SUN_SUCCESS);
  sunscalartype scale[] = {2};
  N_Vector vectors[]    = {source.get()};
  CHECK(N_VLinearCombination(1, scale, vectors, dest.get()) ==
        SUN_ERR_ARG_INCOMPATIBLE);
  // The fused-op preflight reports its failure through the context.
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(N_VGetArrayPointer(first.get())[0] == -9);
  CHECK(N_VGetArrayPointer(second.get())[0] == -9);
  CHECK(N_VConvert(source.get(), dest.get()) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(N_VGetArrayPointer(first.get())[0] == -9);
  CHECK(N_VGetArrayPointer(second.get())[0] == -9);
  (void)SUNContext_GetLastError(ctx);

  // Multi-output ops: only the last output cannot hold its result. The first
  // output must stay unchanged, so the check must precede every write.
  Vector real2(N_VNew_Serial(1, ctx), N_VDestroy);
  Vector third(N_VNew_Serial(1, ctx), N_VDestroy);
  Vector fourth(N_VNew_Serial(1, ctx), N_VDestroy);
  CHECK(real2 && third && fourth);
  N_VConst(5, real2.get());
  N_Vector real_inputs[] = {real.get(), real2.get()};
  N_Vector outputs2[]    = {third.get(), fourth.get()};
  auto real_source       = make_many(real_inputs, ctx);
  auto dest2             = make_many(outputs2, ctx);
  CHECK(real_source && dest2);
  for (N_Vector v : {source.get(), real_source.get(), dest.get(), dest2.get()})
  {
    CHECK(enable_fused(v, SUNTRUE) == SUN_SUCCESS);
  }
  const auto reset = [&]()
  {
    for (N_Vector v : {first.get(), second.get(), third.get(), fourth.get()})
    {
      N_VConst(-9, v);
    }
  };
  const auto unchanged = [&]()
  {
    for (N_Vector v : {first.get(), second.get(), third.get(), fourth.get()})
    {
      if (N_VGetArrayPointer(v)[0] != -9) { return false; }
    }
    return true;
  };
  sunscalartype coeffs[] = {2, 3};
  N_Vector X[]           = {real_source.get(), real_source.get()};
  N_Vector Y[]           = {real_source.get(), source.get()};
  N_Vector Z[]           = {dest.get(), dest2.get()};

  reset();
  CHECK(N_VScaleAddMulti(2, coeffs, real_source.get(), Y, Z) ==
        SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(SUNContext_GetLastError(ctx) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(unchanged());
  CHECK(N_VLinearSumVectorArray(2, 1, X, 1, Y, Z) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(unchanged());
  CHECK(N_VScaleVectorArray(2, coeffs, Y, Z) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(unchanged());

  suncomplextype ccoeffs[] = {2, 3};
  CHECK(N_VScaleAddMultiComplex(2, ccoeffs, real_source.get(), Y, Z) ==
        SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(unchanged());
  CHECK(N_VScaleVectorArrayComplex(2, ccoeffs, Y, Z) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(unchanged());
  CHECK(N_VLinearSumVectorArrayComplex(2, coefficient(1), X, coefficient(1), Y,
                                       Z) == SUN_ERR_ARG_INCOMPATIBLE);
  CHECK(unchanged());
  (void)SUNContext_GetLastError(ctx);
  return true;
}
#endif

} // namespace

int main(int argc, char** argv)
{
  int rank     = 0;
  SUNComm comm = SUN_COMM_NULL;
#ifdef TEST_MPIMANYVECTOR
  if (MPI_Init(&argc, &argv) != MPI_SUCCESS) { return EXIT_FAILURE; }
  comm = MPI_COMM_WORLD;
  int size;
  MPI_Comm_size(comm, &size);
  MPI_Comm_rank(comm, &rank);
  if (size != 2)
  {
    if (rank == 0)
    {
      std::fprintf(stderr, "This test requires two MPI ranks\n");
    }
    MPI_Finalize();
    return EXIT_FAILURE;
  }
#else
  (void)argc;
  (void)argv;
#endif
  SUNContext ctx = nullptr;
  bool passed    = SUNContext_Create(comm, &ctx) == SUN_SUCCESS &&
                 SUNContext_ClearErrHandlers(ctx) == SUN_SUCCESS &&
                 test_complex_slots<sunscalartype>(ctx, rank,
                                                   SUN_PRECISION_WORKING);
  passed = passed && test_leaf_without_local_length(ctx);
#ifdef TEST_MPIMANYVECTOR
  passed = passed && test_missing_local_dot(ctx);
#endif
#ifdef TEST_MIXED_REAL_FORMATS
  passed = passed && test_formats(ctx, rank);
#endif
#ifdef TEST_COMPLEX_SINGLE
  passed = passed &&
           test_complex_slots<suncomplexfloat>(ctx, rank,
                                                SUN_PRECISION_COMPLEX_SINGLE);
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  passed = passed && test_solver_domain(ctx, rank) &&
           test_incompatible_destination(ctx);
#endif
#endif
#ifdef TEST_COMPLEX_DOUBLE
  passed = passed &&
           test_complex_slots<suncomplexdouble>(ctx, rank,
                                                SUN_PRECISION_COMPLEX_DOUBLE);
#endif
  if (ctx) { SUNContext_Free(&ctx); }
#ifdef TEST_MPIMANYVECTOR
  if (!passed) { MPI_Abort(comm, EXIT_FAILURE); }
  MPI_Finalize();
#endif
  return passed ? EXIT_SUCCESS : EXIT_FAILURE;
}
