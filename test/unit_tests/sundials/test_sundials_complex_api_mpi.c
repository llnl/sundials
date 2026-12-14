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
 * ----------------------------------------------------------------- */

#include <stdio.h>
#include <stdlib.h>

#include <mpi.h>
#include <nvector/nvector_parallel.h>

#define CHECK(condition)                                              \
  do {                                                                \
    if (!(condition))                                                 \
    {                                                                 \
      fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); \
      MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);                        \
      return EXIT_FAILURE;                                            \
    }                                                                 \
  }                                                                   \
  while (0)

int main(int argc, char** argv)
{
  if (MPI_Init(&argc, &argv) != MPI_SUCCESS) { return EXIT_FAILURE; }
  int rank, size;
  CHECK(MPI_Comm_rank(MPI_COMM_WORLD, &rank) == MPI_SUCCESS);
  CHECK(MPI_Comm_size(MPI_COMM_WORLD, &size) == MPI_SUCCESS && size == 2);

  SUNContext ctx;
  CHECK(SUNContext_Create(MPI_COMM_WORLD, &ctx) == SUN_SUCCESS);
  N_Vector x = N_VNew_Parallel(MPI_COMM_WORLD, 1, size, ctx);
  CHECK(x);

  /* A REAL backend must reduce both buffer components, not project them. */
  suncomplextype values[] = {rank + SUN_CCONST(2.0, -3.0) + rank * SUN_I,
                             2 * rank + SUN_CCONST(-4.0, 5.0) - 3 * rank * SUN_I};
  const suncomplextype expected[] = {SUN_CCONST(5.0, -5.0),
                                     SUN_CCONST(-6.0, 7.0)};
  CHECK(N_VDotProdMultiAllReduceComplex(2, x, values) == SUN_SUCCESS);
  CHECK(values[0] == expected[0] && values[1] == expected[1]);

  N_VDestroy(x);
  CHECK(SUNContext_Free(&ctx) == SUN_SUCCESS);
  return MPI_Finalize() == MPI_SUCCESS ? EXIT_SUCCESS : EXIT_FAILURE;
}
