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

enum ManyVectorDotPhase
{
  MV_DOT_LOCAL,
  MV_DOT_GLOBAL,
  MV_DOT_PREPARE,
  MV_DOT_DEFERRED
};

#if defined(MANYVECTOR_BUILD_WITH_MPI) || defined(SUNDIALS_SCALAR_TYPE_REAL)
static SUNPrecision ManyVectorRealFormat(N_Vector v)
{
  SUNPrecision precision = N_VGetPrecision(v);
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  if (precision == SUN_PRECISION_WORKING) { return precision; }
#endif
  const SUNPrecisionDescriptor* desc = SUNPrecision_GetDescriptor(v->sunctx,
                                                                  precision);
  if (!desc || desc->domain != SUN_PRECISION_DOMAIN_REAL)
  {
    return SUN_PRECISION_NONE;
  }
  return precision;
}
#endif

#ifdef MANYVECTOR_BUILD_WITH_MPI
static SUNErrCode ManyVectorGlobalDotSupport(N_Vector x, N_Vector y,
                                             sunbooleantype use_complex)
{
  if (use_complex && y->ops->nvdotprodcomplex) { return SUN_SUCCESS; }
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
  if (use_complex && (ManyVectorRealFormat(x) == SUN_PRECISION_NONE ||
                      ManyVectorRealFormat(y) == SUN_PRECISION_NONE))
  {
    return SUN_ERR_NOT_IMPLEMENTED;
  }
#endif
  /* The core query decides the path for y (scalar slot, or real slot with a
     real format); the real path also needs x to have y's real format. */
  if (!N_VSupportsDotProd(y)) { return SUN_ERR_NOT_IMPLEMENTED; }
  if (y->ops->nvdotprod || ManyVectorRealFormat(x) == ManyVectorRealFormat(y))
  {
    return SUN_SUCCESS;
  }
  return SUN_ERR_NOT_IMPLEMENTED;
}
#endif

static SUNErrCode ManyVectorDot(N_Vector x, N_Vector y, void* values, int j,
                                sunbooleantype use_complex,
                                enum ManyVectorDotPhase phase, int* deferred)
{
  suncomplextype complex_sum = ZERO;
  sunscalartype scalar_sum   = ZERO;
  SUNErrCode error           = SUN_SUCCESS;
  for (sunindextype i = 0; i < MANYVECTOR_NUM_SUBVECS(x); i++)
  {
    N_Vector subx = MANYVECTOR_SUBVEC(x, i);
    N_Vector suby = MANYVECTOR_SUBVEC(y, i);
    /* The query matches N_VDotProdLocal's dispatch, so a child with only an
       exact real local dot in a real format stays on the local path. */
    sunbooleantype local = N_VSupportsDotProdLocal(suby) ||
                           (use_complex && suby->ops->nvdotprodlocalcomplex);
#if defined(SUNDIALS_SCALAR_TYPE_REAL)
    if (use_complex && !suby->ops->nvdotprodlocalcomplex && local)
    {
      local = ManyVectorRealFormat(subx) != SUN_PRECISION_NONE &&
              ManyVectorRealFormat(suby) != SUN_PRECISION_NONE;
    }
#endif
    SUNComm comm = SUN_COMM_NULL;
    if (!local || phase == MV_DOT_DEFERRED) { comm = N_VGetCommunicator(suby); }
#ifdef MANYVECTOR_BUILD_WITH_MPI
    /* A nested MPI ManyVector can itself need a collective fallback. */
    if ((phase == MV_DOT_PREPARE || phase == MV_DOT_DEFERRED) &&
        suby->ops->nvdotprod == MVAPPEND(nvDotProd))
    {
      comm = N_VGetCommunicator(suby);
      if (comm != MPI_COMM_NULL) { local = SUNFALSE; }
    }
    if (phase == MV_DOT_DEFERRED && comm != MPI_COMM_NULL)
    {
      /* On the fallback pass the entire child communicator chooses the
         same path, even when only some members lack a local slot. */
      int child_deferred = !local;
      SUNErrCode status  = ManyVectorGlobalDotSupport(subx, suby, use_complex);
      status = ManyVectorAgreeDotError(comm, status, &child_deferred);
      if (status == SUN_ERR_MPI_FAIL || (child_deferred && status != SUN_SUCCESS))
      {
        if (error == SUN_SUCCESS) { error = status; }
        continue;
      }
      local = !child_deferred;
    }
#endif
    if (!local && comm != SUN_COMM_NULL)
    {
      if (phase == MV_DOT_LOCAL) { return SUN_ERR_NOT_IMPLEMENTED; }
      if (phase == MV_DOT_PREPARE)
      {
        *deferred = 1;
        continue;
      }
    }

    int rank = 0;
#ifdef MANYVECTOR_BUILD_WITH_MPI
    int status = MPI_SUCCESS;
    if (!local && comm != MPI_COMM_NULL)
    {
      status = MPI_Comm_rank(comm, &rank);
    }
#endif
    SUNErrCode err;
    if (use_complex)
    {
      suncomplextype contribution;
      err = local ? N_VDotProdLocalComplex(subx, suby, &contribution)
                  : N_VDotProdComplex(subx, suby, &contribution);
      if (err == SUN_SUCCESS && rank == 0) { complex_sum += contribution; }
    }
    else
    {
      sunscalartype contribution;
      err = local ? N_VDotProdLocal(subx, suby, &contribution)
                  : N_VDotProd(subx, suby, &contribution);
      if (err == SUN_SUCCESS && rank == 0) { scalar_sum += contribution; }
    }
#ifdef MANYVECTOR_BUILD_WITH_MPI
    if (status != MPI_SUCCESS) { err = SUN_ERR_MPI_FAIL; }
#endif
    if (err != SUN_SUCCESS)
    {
      if (phase != MV_DOT_DEFERRED) { return err; }
      /* Even after an error, participate in later child collectives. */
      if (error == SUN_SUCCESS) { error = err; }
    }
  }
  if (use_complex) { ((suncomplextype*)values)[j] = complex_sum; }
  else { ((sunscalartype*)values)[j] = scalar_sum; }
  return error;
}

static SUNErrCode ManyVectorDots(int nvec, N_Vector x, N_Vector* Y,
                                 void* result, sunbooleantype use_complex,
                                 sunbooleantype local, sunbooleantype multi)
{
  size_t element = use_complex ? sizeof(suncomplextype) : sizeof(sunscalartype);
  if (nvec < 0 || (uintmax_t)nvec > SIZE_MAX / element)
  {
    return SUN_ERR_ARG_OUTOFRANGE;
  }
  if (!nvec) { return SUN_SUCCESS; }

  size_t size = (size_t)nvec * element;
  suncomplextype complex_value;
  sunscalartype scalar_value;
  void* values = use_complex ? (void*)&complex_value : (void*)&scalar_value;
  if (nvec > 1) { values = malloc(size); }
  SUNErrCode err = values ? SUN_SUCCESS : SUN_ERR_MALLOC_FAIL;
  if (err == SUN_SUCCESS && use_complex)
  {
    err = MVComplexCheckArray(x, nvec, Y);
  }
  enum ManyVectorDotPhase phase = local ? MV_DOT_LOCAL : MV_DOT_GLOBAL;
  int deferred                  = 0;
  /* A multi-dot conjugates each Y[j], so the scalar dot gets Y[j] first. */
  const sunbooleantype reverse = multi;
#ifdef MANYVECTOR_BUILD_WITH_MPI
  MPI_Comm comm = local ? MPI_COMM_NULL : MANYVECTOR_COMM(x);
  if (comm != MPI_COMM_NULL) { phase = MV_DOT_PREPARE; }
#endif

  for (int j = 0; err == SUN_SUCCESS && j < nvec; j++)
  {
    err = ManyVectorDot(reverse ? Y[j] : x, reverse ? x : Y[j], values, j,
                        use_complex, phase, &deferred);
  }

#ifdef MANYVECTOR_BUILD_WITH_MPI
  if (comm != MPI_COMM_NULL)
  {
    /* Agree on errors and whether any rank needs the fallback pass before
       allowing a child or parent data collective. */
    err = ManyVectorAgreeDotError(comm, err, &deferred);
    if (err == SUN_SUCCESS && deferred)
    {
      for (int j = 0; j < nvec; j++)
      {
        SUNErrCode child = ManyVectorDot(reverse ? Y[j] : x, reverse ? x : Y[j],
                                         values, j, use_complex,
                                         MV_DOT_DEFERRED, &deferred);
        if (err == SUN_SUCCESS) { err = child; }
      }
      err = ManyVectorAgreeError(comm, err);
    }
    if (err == SUN_SUCCESS &&
        MPI_Allreduce(values, result, nvec,
                      use_complex ? MPI_SUNCOMPLEXTYPE : MPI_SUNSCALARTYPE,
                      MPI_SUM, comm) != MPI_SUCCESS)
    {
      err = SUN_ERR_MPI_FAIL;
    }
  }
  else
#endif
  {
    if (err == SUN_SUCCESS) { memcpy(result, values, size); }
  }

  if (nvec > 1) { free(values); }
  return err;
}

static SUNErrCode MVAPPEND(nvDotProdComplex)(N_Vector x, N_Vector y,
                                             suncomplextype* result)
{
  return ManyVectorDots(1, x, &y, result, SUNTRUE, SUNFALSE, SUNFALSE);
}

static SUNErrCode MVAPPEND(nvDotProdLocalComplex)(N_Vector x, N_Vector y,
                                                  suncomplextype* result)
{
  return ManyVectorDots(1, x, &y, result, SUNTRUE, SUNTRUE, SUNFALSE);
}

static SUNErrCode MVAPPEND(nvDotProdMultiComplex)(int nvec, N_Vector x,
                                                  N_Vector* Y,
                                                  suncomplextype* result)
{
  return ManyVectorDots(nvec, x, Y, result, SUNTRUE, SUNFALSE, SUNTRUE);
}

static SUNErrCode MVAPPEND(nvDotProdMultiLocalComplex)(int nvec, N_Vector x,
                                                       N_Vector* Y,
                                                       suncomplextype* result)
{
  return ManyVectorDots(nvec, x, Y, result, SUNTRUE, SUNTRUE, SUNTRUE);
}

#ifdef MANYVECTOR_BUILD_WITH_MPI
static SUNErrCode ManyVectorDotAllReduce(int nvec, N_Vector x, void* sum,
                                         size_t element, MPI_Datatype datatype)
{
  MPI_Comm comm = MANYVECTOR_COMM(x);
  if (comm == MPI_COMM_NULL) { return SUN_ERR_ARG_CORRUPT; }
  if (nvec < 0 || (uintmax_t)nvec > SIZE_MAX / element)
  {
    return SUN_ERR_ARG_OUTOFRANGE;
  }
  if (!nvec) { return SUN_SUCCESS; }

  int inter;
  if (MPI_Comm_test_inter(comm, &inter) != MPI_SUCCESS)
  {
    return SUN_ERR_MPI_FAIL;
  }
  if (!inter)
  {
    int status = MPI_Allreduce(MPI_IN_PLACE, sum, nvec, datatype, MPI_SUM, comm);
    return status == MPI_SUCCESS ? SUN_SUCCESS : SUN_ERR_MPI_FAIL;
  }

  /* MPI_IN_PLACE is only valid on intracommunicators. */
  size_t size    = (size_t)nvec * element;
  void* result   = malloc(size);
  SUNErrCode err = ManyVectorAgreeError(comm, result ? SUN_SUCCESS
                                                     : SUN_ERR_MALLOC_FAIL);
  if (err == SUN_SUCCESS)
  {
    if (MPI_Allreduce(sum, result, nvec, datatype, MPI_SUM, comm) != MPI_SUCCESS)
    {
      err = SUN_ERR_MPI_FAIL;
    }
    else { memcpy(sum, result, size); }
  }
  free(result);
  return err;
}

static SUNErrCode MVAPPEND(nvDotProdMultiAllReduceComplex)(int nvec, N_Vector x,
                                                           suncomplextype* sum)
{
  return ManyVectorDotAllReduce(nvec, x, sum, sizeof(*sum), MPI_SUNCOMPLEXTYPE);
}
#endif

static void MVAPPEND(SetComplexDotOps)(N_Vector v)
{
  v->ops->nvdotprodcomplex           = MVAPPEND(nvDotProdComplex);
  v->ops->nvdotprodlocalcomplex      = MVAPPEND(nvDotProdLocalComplex);
  v->ops->nvdotprodmulticomplex      = MVAPPEND(nvDotProdMultiComplex);
  v->ops->nvdotprodmultilocalcomplex = MVAPPEND(nvDotProdMultiLocalComplex);
#ifdef MANYVECTOR_BUILD_WITH_MPI
  v->ops->nvdotprodmultiallreducecomplex =
    MVAPPEND(nvDotProdMultiAllReduceComplex);
#endif
}
