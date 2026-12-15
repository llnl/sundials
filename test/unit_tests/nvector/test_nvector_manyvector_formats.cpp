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
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>

#ifdef TEST_MPIMANYVECTOR
#include <nvector/nvector_mpimanyvector.h>
#include <nvector/nvector_mpiplusx.h>
#else
#include <nvector/nvector_manyvector.h>
#endif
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

namespace {

using Vector  = std::unique_ptr<N_Vector_, decltype(&N_VDestroy)>;
using Layout  = std::array<SUNPrecision, 3>;
using Lengths = std::array<sunindextype, 3>;

#ifdef TEST_MPIMANYVECTOR
constexpr auto subvector    = N_VGetSubvector_MPIManyVector;
constexpr auto clone_layout = N_VCloneWithPrecisions_MPIManyVector;
#else
constexpr auto subvector    = N_VGetSubvector_ManyVector;
constexpr auto clone_layout = N_VCloneWithPrecisions_ManyVector;
#endif

Vector make_many(N_Vector* children, SUNContext ctx)
{
#ifdef TEST_MPIMANYVECTOR
  return {N_VMake_MPIManyVector(MPI_COMM_WORLD, 3, children, ctx), N_VDestroy};
#else
  return {N_VNew_ManyVector(3, children, ctx), N_VDestroy};
#endif
}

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
  N_VScale(2, same.get(), changed.get());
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
  return true;
}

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
  SUNContext ctx    = nullptr;
  const bool passed = SUNContext_Create(comm, &ctx) == SUN_SUCCESS &&
                      SUNContext_ClearErrHandlers(ctx) == SUN_SUCCESS &&
                      test_formats(ctx, rank);
  if (ctx) { SUNContext_Free(&ctx); }
#ifdef TEST_MPIMANYVECTOR
  if (!passed) { MPI_Abort(comm, EXIT_FAILURE); }
  MPI_Finalize();
#endif
  return passed ? EXIT_SUCCESS : EXIT_FAILURE;
}
