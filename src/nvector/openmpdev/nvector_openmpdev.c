/* -----------------------------------------------------------------
 * Programmer(s): David J. Gardner and Shelby Lockhart @ LLNL
 * -----------------------------------------------------------------
 * Acknowledgements: This NVECTOR module is based on the NVECTOR
 *                   Serial module by Scott D. Cohen, Alan C.
 *                   Hindmarsh, Radu Serban, and Aaron Collier
 *                   @ LLNL
 * -----------------------------------------------------------------
 * SUNDIALS Copyright Start
 * Copyright (c) 2025-2026, Lawrence Livermore National Security,
 * University of Maryland Baltimore County, and the SUNDIALS contributors.
 * Copyright (c) 2013-2025, Lawrence Livermore National Security
 * and Southern Methodist University.
 * Copyright (c) 2002-2013, Lawrence Livermore National Security.
 * All rights reserved.
 *
 * See the top-level LICENSE and NOTICE files for details.
 *
 * SPDX-License-Identifier: BSD-3-Clause
 * SUNDIALS Copyright End
 * -----------------------------------------------------------------
 * This is the implementation file for an OpenMP DEV implementation
 * of the NVECTOR module.
 * -----------------------------------------------------------------*/

#include <nvector/nvector_openmpdev_deprecated.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <sundials/sundials_math.h>

#define ZERO   SUN_RCONST(0.0)
#define HALF   SUN_RCONST(0.5)
#define ONE    SUN_RCONST(1.0)
#define ONEPT5 SUN_RCONST(1.5)

/* Functions attached to the N_Vector */
static void nvAbs_OpenMPDEV(N_Vector x, N_Vector z);
static void nvAddConst_OpenMPDEV(N_Vector x, sunrealtype b, N_Vector z);
static N_Vector nvCloneEmpty_OpenMPDEV(N_Vector w);
static N_Vector nvClone_OpenMPDEV(N_Vector w);
static void nvCompare_OpenMPDEV(sunrealtype c, N_Vector x, N_Vector z);
static SUNErrCode nvConstVectorArray_OpenMPDEV(int nvecs, sunrealtype c,
                                               N_Vector* Z);
static void nvConst_OpenMPDEV(sunrealtype c, N_Vector z);
static sunbooleantype nvConstrMask_OpenMPDEV(N_Vector c, N_Vector x, N_Vector m);
static void nvDestroy_OpenMPDEV(N_Vector v);
static void nvDiv_OpenMPDEV(N_Vector x, N_Vector y, N_Vector z);
static SUNErrCode nvDotProdMulti_OpenMPDEV(int nvec, N_Vector x, N_Vector* Y,
                                           sunrealtype* dotprods);
static sunrealtype nvDotProdReal_OpenMPDEV(N_Vector x, N_Vector y);
static sunrealtype* nvGetDeviceArrayPointer_OpenMPDEV(N_Vector v);
static sunrealtype* nvGetHostArrayPointer_OpenMPDEV(N_Vector v);
static sunindextype nvGetLength_OpenMPDEV(N_Vector v);
static N_Vector_ID nvGetVectorID_OpenMPDEV(N_Vector v);
static sunbooleantype nvInvTest_OpenMPDEV(N_Vector x, N_Vector z);
static void nvInv_OpenMPDEV(N_Vector x, N_Vector z);
static sunrealtype nvL1Norm_OpenMPDEV(N_Vector x);
static SUNErrCode nvLinearCombinationVectorArray_OpenMPDEV(int nvec, int nsum,
                                                           sunrealtype* c,
                                                           N_Vector** X,
                                                           N_Vector* Z);
static SUNErrCode nvLinearCombination_OpenMPDEV(int nvec, sunrealtype* c,
                                                N_Vector* V, N_Vector z);
static SUNErrCode nvLinearSumVectorArray_OpenMPDEV(int nvec, sunrealtype a,
                                                   N_Vector* X, sunrealtype b,
                                                   N_Vector* Y, N_Vector* Z);
static void nvLinearSum_OpenMPDEV(sunrealtype a, N_Vector x, sunrealtype b,
                                  N_Vector y, N_Vector z);
static sunrealtype nvMaxNorm_OpenMPDEV(N_Vector x);
static sunrealtype nvMinQuotient_OpenMPDEV(N_Vector num, N_Vector denom);
static sunrealtype nvMin_OpenMPDEV(N_Vector x);
static void nvPrintFile_OpenMPDEV(N_Vector v, FILE* outfile);
static void nvPrint_OpenMPDEV(N_Vector v);
static void nvProd_OpenMPDEV(N_Vector x, N_Vector y, N_Vector z);
static SUNErrCode nvScaleAddMultiVectorArray_OpenMPDEV(int nvec, int nsum,
                                                       sunrealtype* a,
                                                       N_Vector* X, N_Vector** Y,
                                                       N_Vector** Z);
static SUNErrCode nvScaleAddMulti_OpenMPDEV(int nvec, sunrealtype* a, N_Vector x,
                                            N_Vector* Y, N_Vector* Z);
static SUNErrCode nvScaleVectorArray_OpenMPDEV(int nvec, sunrealtype* c,
                                               N_Vector* X, N_Vector* Z);
static void nvScale_OpenMPDEV(sunrealtype c, N_Vector x, N_Vector z);
static sunrealtype nvWL2Norm_OpenMPDEV(N_Vector x, N_Vector w);
static sunrealtype nvWSqrSumLocal_OpenMPDEV(N_Vector x, N_Vector w);
static sunrealtype nvWSqrSumMaskLocal_OpenMPDEV(N_Vector x, N_Vector w,
                                                N_Vector id);
static SUNErrCode nvWrmsNormMaskVectorArray_OpenMPDEV(int nvecs, N_Vector* X,
                                                      N_Vector* W, N_Vector id,
                                                      sunrealtype* nrm);
static sunrealtype nvWrmsNormMask_OpenMPDEV(N_Vector x, N_Vector w, N_Vector id);
static SUNErrCode nvWrmsNormVectorArray_OpenMPDEV(int nvecs, N_Vector* X,
                                                  N_Vector* W, sunrealtype* nrm);
static sunrealtype nvWrmsNorm_OpenMPDEV(N_Vector x, N_Vector w);

/* Private functions for special cases of vector operations */
static void VCopy_OpenMPDEV(N_Vector x, N_Vector z);             /* z=x       */
static void VSum_OpenMPDEV(N_Vector x, N_Vector y, N_Vector z);  /* z=x+y     */
static void VDiff_OpenMPDEV(N_Vector x, N_Vector y, N_Vector z); /* z=x-y     */
static void VNeg_OpenMPDEV(N_Vector x, N_Vector z);              /* z=-x      */
static void VScaleSum_OpenMPDEV(sunrealtype c, N_Vector x, N_Vector y,
                                N_Vector z); /* z=c(x+y)  */
static void VScaleDiff_OpenMPDEV(sunrealtype c, N_Vector x, N_Vector y,
                                 N_Vector z); /* z=c(x-y)  */
static void VLin1_OpenMPDEV(sunrealtype a, N_Vector x, N_Vector y,
                            N_Vector z); /* z=ax+y    */
static void VLin2_OpenMPDEV(sunrealtype a, N_Vector x, N_Vector y,
                            N_Vector z); /* z=ax-y    */
static void Vaxpy_OpenMPDEV(sunrealtype a, N_Vector x, N_Vector y); /* y <- ax+y */
static void VScaleBy_OpenMPDEV(sunrealtype a, N_Vector x); /* x <- ax   */

/* Private functions for special cases of vector array operations */
static int VSumVectorArray_OpenMPDEV(int nvec, N_Vector* X, N_Vector* Y,
                                     N_Vector* Z); /* Z=X+Y     */
static int VDiffVectorArray_OpenMPDEV(int nvec, N_Vector* X, N_Vector* Y,
                                      N_Vector* Z); /* Z=X-Y     */
static int VScaleSumVectorArray_OpenMPDEV(int nvec, sunrealtype c, N_Vector* X,
                                          N_Vector* Y, N_Vector* Z); /* Z=c(X+Y)  */
static int VScaleDiffVectorArray_OpenMPDEV(int nvec, sunrealtype c, N_Vector* X,
                                           N_Vector* Y,
                                           N_Vector* Z); /* Z=c(X-Y)  */
static int VLin1VectorArray_OpenMPDEV(int nvec, sunrealtype a, N_Vector* X,
                                      N_Vector* Y, N_Vector* Z); /* Z=aX+Y    */
static int VLin2VectorArray_OpenMPDEV(int nvec, sunrealtype a, N_Vector* X,
                                      N_Vector* Y, N_Vector* Z); /* Z=aX-Y    */
static int VaxpyVectorArray_OpenMPDEV(int nvec, sunrealtype a, N_Vector* X,
                                      N_Vector* Y); /* Y <- aX+Y */

/*
 * -----------------------------------------------------------------
 * exported functions
 * -----------------------------------------------------------------
 */

/* ----------------------------------------------------------------
 * Returns vector type ID. Used to identify vector implementation
 * from abstract N_Vector interface.
 */
N_Vector_ID nvGetVectorID_OpenMPDEV(N_Vector v)
{
  return SUNDIALS_NVEC_OPENMPDEV;
}

/* ----------------------------------------------------------------------------
 * Function to create a new empty vector
 */

N_Vector N_VNewEmpty_OpenMPDEV(sunindextype length, SUNContext sunctx)
{
  N_Vector v;
  N_VectorContent_OpenMPDEV content;

  /* Create an empty vector object */
  v = NULL;
  v = N_VNewEmpty(sunctx);
  if (v == NULL) { return (NULL); }

  /* Attach operations */

  /* constructors, destructors, and utility operations */
  v->ops->nvgetvectorid           = nvGetVectorID_OpenMPDEV;
  v->ops->nvclone                 = nvClone_OpenMPDEV;
  v->ops->nvcloneempty            = nvCloneEmpty_OpenMPDEV;
  v->ops->nvdestroy               = nvDestroy_OpenMPDEV;
  v->ops->nvgetlength             = nvGetLength_OpenMPDEV;
  v->ops->nvgetarraypointer       = nvGetHostArrayPointer_OpenMPDEV;
  v->ops->nvgetdevicearraypointer = nvGetDeviceArrayPointer_OpenMPDEV;
  v->ops->nvprint                 = nvPrint_OpenMPDEV;
  v->ops->nvprintfile             = nvPrintFile_OpenMPDEV;

  /* standard vector operations */
  v->ops->nvlinearsum    = nvLinearSum_OpenMPDEV;
  v->ops->nvconst        = nvConst_OpenMPDEV;
  v->ops->nvprod         = nvProd_OpenMPDEV;
  v->ops->nvdiv          = nvDiv_OpenMPDEV;
  v->ops->nvscale        = nvScale_OpenMPDEV;
  v->ops->nvabs          = nvAbs_OpenMPDEV;
  v->ops->nvinv          = nvInv_OpenMPDEV;
  v->ops->nvaddconst     = nvAddConst_OpenMPDEV;
  v->ops->nvdotprodreal      = nvDotProdReal_OpenMPDEV;
  v->ops->nvmaxnorm      = nvMaxNorm_OpenMPDEV;
  v->ops->nvwrmsnormmask = nvWrmsNormMask_OpenMPDEV;
  v->ops->nvwrmsnorm     = nvWrmsNorm_OpenMPDEV;
  v->ops->nvmin          = nvMin_OpenMPDEV;
  v->ops->nvwl2norm      = nvWL2Norm_OpenMPDEV;
  v->ops->nvl1norm       = nvL1Norm_OpenMPDEV;
  v->ops->nvcompare      = nvCompare_OpenMPDEV;
  v->ops->nvinvtest      = nvInvTest_OpenMPDEV;
  v->ops->nvconstrmask   = nvConstrMask_OpenMPDEV;
  v->ops->nvminquotient  = nvMinQuotient_OpenMPDEV;

  /* fused and vector array operations are disabled (NULL) by default */

  /* local reduction operations */
  v->ops->nvdotprodlocalreal     = nvDotProdReal_OpenMPDEV;
  v->ops->nvmaxnormlocal     = nvMaxNorm_OpenMPDEV;
  v->ops->nvminlocal         = nvMin_OpenMPDEV;
  v->ops->nvl1normlocal      = nvL1Norm_OpenMPDEV;
  v->ops->nvinvtestlocal     = nvInvTest_OpenMPDEV;
  v->ops->nvconstrmasklocal  = nvConstrMask_OpenMPDEV;
  v->ops->nvminquotientlocal = nvMinQuotient_OpenMPDEV;
  v->ops->nvwsqrsumlocal     = nvWSqrSumLocal_OpenMPDEV;
  v->ops->nvwsqrsummasklocal = nvWSqrSumMaskLocal_OpenMPDEV;

  /* single buffer reduction operations */
  v->ops->nvdotprodmultilocal = nvDotProdMulti_OpenMPDEV;

  /* Create content */
  content = NULL;
  content = (N_VectorContent_OpenMPDEV)malloc(sizeof *content);
  if (content == NULL)
  {
    N_VDestroy(v);
    return (NULL);
  }

  /* Attach content */
  v->content = content;

  /* Initialize content */
  content->length    = length;
  content->own_data  = SUNFALSE;
  content->host_data = NULL;
  content->dev_data  = NULL;

  return (v);
}

/* ----------------------------------------------------------------------------
 * Function to create a new vector
 */

N_Vector N_VNew_OpenMPDEV(sunindextype length)
{
  N_Vector v;
  sunrealtype* data;
  sunrealtype* dev_data;
  int dev;

  v = NULL;
  v = N_VNewEmpty_OpenMPDEV(length);
  if (v == NULL) { return (NULL); }

  /* Create data */
  if (length > 0)
  {
    /* Update ownership */
    NV_OWN_DATA_OMPDEV(v) = SUNTRUE;

    /* Allocate memory on host */
    data = NULL;
    data = (sunrealtype*)malloc(length * sizeof(sunrealtype));
    if (data == NULL)
    {
      N_VDestroy(v);
      return (NULL);
    }
    NV_DATA_HOST_OMPDEV(v) = data;

    /* Allocate memory on device */
    dev      = omp_get_default_device();
    dev_data = omp_target_alloc(length * sizeof(sunrealtype), dev);
    if (dev_data == NULL)
    {
      N_VDestroy(v);
      return (NULL);
    }
    NV_DATA_DEV_OMPDEV(v) = dev_data;
  }

  return (v);
}

/* ----------------------------------------------------------------------------
 * Function to create a vector with user data component
 */

N_Vector N_VMake_OpenMPDEV(sunindextype length, sunrealtype* h_vdata,
                           sunrealtype* d_vdata)
{
  N_Vector v;
  int dev, host;

  if (h_vdata == NULL || d_vdata == NULL) { return (NULL); }

  v = NULL;
  v = N_VNewEmpty_OpenMPDEV(length);
  if (v == NULL) { return (NULL); }

  if (length > 0)
  {
    /* Get device and host identifiers */
    dev  = omp_get_default_device();
    host = omp_get_initial_device();

    /* Attach data */
    NV_OWN_DATA_OMPDEV(v)  = SUNFALSE;
    NV_DATA_HOST_OMPDEV(v) = h_vdata;
    NV_DATA_DEV_OMPDEV(v)  = d_vdata;
  }

  return (v);
}

/* ----------------------------------------------------------------------------
 * Function to return number of vector elements
 */
sunindextype nvGetLength_OpenMPDEV(N_Vector v) { return NV_LENGTH_OMPDEV(v); }

/* ----------------------------------------------------------------------------
 * Function to return a pointer to the data array on the host.
 */
sunrealtype* nvGetHostArrayPointer_OpenMPDEV(N_Vector v)
{
  return ((sunrealtype*)NV_DATA_HOST_OMPDEV(v));
}

/* ----------------------------------------------------------------------------
 * Function to return a pointer to the data array on the device.
 */
sunrealtype* nvGetDeviceArrayPointer_OpenMPDEV(N_Vector v)
{
  return ((sunrealtype*)NV_DATA_DEV_OMPDEV(v));
}

/* ----------------------------------------------------------------------------
 * Function to print a vector to stdout
 */

void nvPrint_OpenMPDEV(N_Vector x) { nvPrintFile_OpenMPDEV(x, stdout); }

/* ----------------------------------------------------------------------------
 * Function to print a vector to outfile
 */

void nvPrintFile_OpenMPDEV(N_Vector x, FILE* outfile)
{
  sunindextype i, N;
  sunrealtype* xd;

  xd = NULL;

  N  = NV_LENGTH_OMPDEV(x);
  xd = NV_DATA_HOST_OMPDEV(x);

  for (i = 0; i < N; i++) { fprintf(outfile, SUN_FORMAT_E "\n", xd[i]); }

  return;
}

/* ----------------------------------------------------------------------------
 * Function to copy host array into device array
 */

void N_VCopyToDevice_OpenMPDEV(N_Vector x)
{
  int dev, host;
  sunindextype length;
  sunrealtype* host_ptr;
  sunrealtype* dev_ptr;

  /* Get array information */
  length   = NV_LENGTH_OMPDEV(x);
  host_ptr = NV_DATA_HOST_OMPDEV(x);
  dev_ptr  = NV_DATA_DEV_OMPDEV(x);

  /* Get device and host identifiers */
  dev  = omp_get_default_device();
  host = omp_get_initial_device();

  /* Copy array from host to device */
  omp_target_memcpy(dev_ptr, host_ptr, sizeof(sunrealtype) * length, 0, 0, dev,
                    host);

  return;
}

/* ----------------------------------------------------------------------------
 * Function to copy device array into host array
 */

void N_VCopyFromDevice_OpenMPDEV(N_Vector x)
{
  int dev, host;
  sunindextype length;
  sunrealtype* host_ptr;
  sunrealtype* dev_ptr;

  /* Get array information */
  length   = NV_LENGTH_OMPDEV(x);
  host_ptr = NV_DATA_HOST_OMPDEV(x);
  dev_ptr  = NV_DATA_DEV_OMPDEV(x);

  /* Get device and host identifiers */
  dev  = omp_get_default_device();
  host = omp_get_initial_device();

  /* Copy array from device to host */
  omp_target_memcpy(host_ptr, dev_ptr, sizeof(sunrealtype) * length, 0, 0, host,
                    dev);

  return;
}

/*
 * -----------------------------------------------------------------
 * implementation of vector operations
 * -----------------------------------------------------------------
 */

/* ----------------------------------------------------------------------------
 * Create new vector from existing vector without attaching data
 */

N_Vector nvCloneEmpty_OpenMPDEV(N_Vector w)
{
  N_Vector v;
  N_VectorContent_OpenMPDEV content;

  if (w == NULL) { return (NULL); }

  /* Create vector */
  v = NULL;
  v = N_VNewEmpty(w->sunctx);
  if (v == NULL) { return (NULL); }

  /* Attach operations */
  if (N_VCopyOps(w, v))
  {
    N_VDestroy(v);
    return (NULL);
  }

  /* Create content */
  content = NULL;
  content = (N_VectorContent_OpenMPDEV)malloc(sizeof *content);
  if (content == NULL)
  {
    N_VDestroy(v);
    return (NULL);
  }

  /* Attach content */
  v->content = content;

  /* Initialize content */
  content->length    = NV_LENGTH_OMPDEV(w);
  content->own_data  = SUNFALSE;
  content->host_data = NULL;
  content->dev_data  = NULL;

  return (v);
}

/* ----------------------------------------------------------------------------
 * Create new vector from existing vector and attach data
 */

N_Vector nvClone_OpenMPDEV(N_Vector w)
{
  N_Vector v;
  sunrealtype* data;
  sunrealtype* dev_data;
  sunindextype length;
  int dev;

  v = NULL;
  v = nvCloneEmpty_OpenMPDEV(w);
  if (v == NULL) { return (NULL); }

  length = NV_LENGTH_OMPDEV(w);

  /* Create data */
  if (length > 0)
  {
    /* Update ownership flag */
    NV_OWN_DATA_OMPDEV(v) = SUNTRUE;

    /* Allocate memory on host */
    data = NULL;
    data = (sunrealtype*)malloc(length * sizeof(sunrealtype));
    if (data == NULL)
    {
      N_VDestroy(v);
      return (NULL);
    }

    NV_DATA_HOST_OMPDEV(v) = data;

    /* Allocate memory on device */
    dev      = omp_get_default_device();
    dev_data = omp_target_alloc(length * sizeof(sunrealtype), dev);
    if (dev_data == NULL)
    {
      N_VDestroy(v);
      return (NULL);
    }

    /* Attach data */
    NV_DATA_DEV_OMPDEV(v) = dev_data;
  }

  return (v);
}

/* ----------------------------------------------------------------------------
 * Destroy vector and free vector memory
 */

void nvDestroy_OpenMPDEV(N_Vector v)
{
  int dev;

  if (v == NULL) { return; }

  /* free content */
  if (v->content != NULL)
  {
    /* free data arrays if they are owned by the vector */
    if (NV_OWN_DATA_OMPDEV(v))
    {
      if (NV_DATA_HOST_OMPDEV(v) != NULL)
      {
        free(NV_DATA_HOST_OMPDEV(v));
        NV_DATA_HOST_OMPDEV(v) = NULL;
      }

      if (NV_DATA_DEV_OMPDEV(v) != NULL)
      {
        dev = omp_get_default_device();
        omp_target_free(NV_DATA_DEV_OMPDEV(v), dev);
        NV_DATA_DEV_OMPDEV(v) = NULL;
      }
    }
    free(v->content);
    v->content = NULL;
  }

  /* free ops and vector */
  if (v->ops != NULL)
  {
    free(v->ops);
    v->ops = NULL;
  }
  free(v);
  v = NULL;

  return;
}

/* ----------------------------------------------------------------------------
 * Get storage requirement for N_Vector
 */

/* ----------------------------------------------------------------------------
 * Compute linear combination z[i] = a*x[i]+b*y[i]
 */

void nvLinearSum_OpenMPDEV(sunrealtype a, N_Vector x, sunrealtype b, N_Vector y,
                           N_Vector z)
{
  sunindextype i, N;
  sunrealtype c, *xd_dev, *yd_dev, *zd_dev;
  N_Vector v1, v2;
  sunbooleantype test;
  int dev;

  xd_dev = yd_dev = zd_dev = NULL;

  if ((b == ONE) && (z == y))
  { /* BLAS usage: axpy y <- ax+y */
    Vaxpy_OpenMPDEV(a, x, y);
    return;
  }

  if ((a == ONE) && (z == x))
  { /* BLAS usage: axpy x <- by+x */
    Vaxpy_OpenMPDEV(b, y, x);
    return;
  }

  /* Case: a == b == 1.0 */

  if ((a == ONE) && (b == ONE))
  {
    VSum_OpenMPDEV(x, y, z);
    return;
  }

  /* Cases: (1) a == 1.0, b = -1.0, (2) a == -1.0, b == 1.0 */

  if ((test = ((a == ONE) && (b == -ONE))) || ((a == -ONE) && (b == ONE)))
  {
    v1 = test ? y : x;
    v2 = test ? x : y;
    VDiff_OpenMPDEV(v2, v1, z);
    return;
  }

  /* Cases: (1) a == 1.0, b == other or 0.0, (2) a == other or 0.0, b == 1.0 */
  /* if a or b is 0.0, then user should have called N_VScale */

  if ((test = (a == ONE)) || (b == ONE))
  {
    c  = test ? b : a;
    v1 = test ? y : x;
    v2 = test ? x : y;
    VLin1_OpenMPDEV(c, v1, v2, z);
    return;
  }

  /* Cases: (1) a == -1.0, b != 1.0, (2) a != 1.0, b == -1.0 */

  if ((test = (a == -ONE)) || (b == -ONE))
  {
    c  = test ? b : a;
    v1 = test ? y : x;
    v2 = test ? x : y;
    VLin2_OpenMPDEV(c, v1, v2, z);
    return;
  }

  /* Case: a == b */
  /* catches case both a and b are 0.0 - user should have called N_VConst */

  if (a == b)
  {
    VScaleSum_OpenMPDEV(a, x, y, z);
    return;
  }

  /* Case: a == -b */

  if (a == -b)
  {
    VScaleDiff_OpenMPDEV(a, x, y, z);
    return;
  }

  /* Do all cases not handled above:
     (1) a == other, b == 0.0 - user should have called N_VScale
     (2) a == 0.0, b == other - user should have called N_VScale
     (3) a,b == other, a !=b, a != -b */

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  yd_dev = NV_DATA_DEV_OMPDEV(y);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = (a * xd_dev[i]) + (b * yd_dev[i]); }

  return;
}

/* ----------------------------------------------------------------------------
 * Assigns constant value to all vector elements, z[i] = c
 */

void nvConst_OpenMPDEV(sunrealtype c, N_Vector z)
{
  sunindextype i, N;
  sunrealtype* zd_dev;
  int dev;

  zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(z);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = c; }
  return;
}

/* ----------------------------------------------------------------------------
 * Compute componentwise product z[i] = x[i]*y[i]
 */

void nvProd_OpenMPDEV(N_Vector x, N_Vector y, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *yd_dev, *zd_dev;
  int dev;

  xd_dev = yd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  yd_dev = NV_DATA_DEV_OMPDEV(y);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = xd_dev[i] * yd_dev[i]; }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute componentwise division z[i] = x[i]/y[i]
 */

void nvDiv_OpenMPDEV(N_Vector x, N_Vector y, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *yd_dev, *zd_dev;
  int dev;

  xd_dev = yd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  yd_dev = NV_DATA_DEV_OMPDEV(y);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = xd_dev[i] / yd_dev[i]; }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute scaler multiplication z[i] = c*x[i]
 */

void nvScale_OpenMPDEV(sunrealtype c, N_Vector x, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *zd_dev;
  int dev;

  xd_dev = zd_dev = NULL;

  if (z == x)
  { /* BLAS usage: scale x <- cx */
    VScaleBy_OpenMPDEV(c, x);
    return;
  }

  if (c == ONE) { VCopy_OpenMPDEV(x, z); }
  else if (c == -ONE) { VNeg_OpenMPDEV(x, z); }
  else
  {
    N      = NV_LENGTH_OMPDEV(x);
    xd_dev = NV_DATA_DEV_OMPDEV(x);
    zd_dev = NV_DATA_DEV_OMPDEV(z);

    /* get default device identifier */
    dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
    for (i = 0; i < N; i++) { zd_dev[i] = c * xd_dev[i]; }
  }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute absolute value of vector components z[i] = SUNRabs(x[i])
 */

void nvAbs_OpenMPDEV(N_Vector x, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *zd_dev;
  int dev;

  xd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = SUNRabs(xd_dev[i]); }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute componentwise inverse z[i] = 1 / x[i]
 */

void nvInv_OpenMPDEV(N_Vector x, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *zd_dev;
  int dev;

  xd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = ONE / xd_dev[i]; }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute componentwise addition of a scaler to a vector z[i] = x[i] + b
 */

void nvAddConst_OpenMPDEV(N_Vector x, sunrealtype b, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *zd_dev;
  int dev;

  xd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = xd_dev[i] + b; }

  return;
}

/* ----------------------------------------------------------------------------
 * Computes the dot product of two vectors, a = sum(x[i]*y[i])
 */

sunrealtype nvDotProdReal_OpenMPDEV(N_Vector x, N_Vector y)
{
  sunindextype i, N;
  sunrealtype sum, *xd_dev, *yd_dev;
  int dev;

  xd_dev = yd_dev = NULL;

  sum = ZERO;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  yd_dev = NV_DATA_DEV_OMPDEV(y);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target map(tofrom : sum) is_device_ptr(xd_dev, yd_dev) device(dev)
#pragma omp teams distribute parallel for reduction(+ : sum) schedule(static, 1)
  for (i = 0; i < N; i++) { sum += xd_dev[i] * yd_dev[i]; }

  return (sum);
}

/* ----------------------------------------------------------------------------
 * Computes max norm of a vector
 */

sunrealtype nvMaxNorm_OpenMPDEV(N_Vector x)
{
  sunindextype i, N;
  sunrealtype max, *xd_dev;
  int dev;

  max    = ZERO;
  xd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target map(tofrom : max) is_device_ptr(xd_dev) device(dev)
#pragma omp teams distribute parallel for reduction(max : max) \
  schedule(static, 1)
  for (i = 0; i < N; i++) { max = SUNMAX(SUNRabs(xd_dev[i]), max); }

  return (max);
}

/* ----------------------------------------------------------------------------
 * Computes weighted root mean square norm of a vector
 */

sunrealtype nvWrmsNorm_OpenMPDEV(N_Vector x, N_Vector w)
{
  return (SUNRsqrt(nvWSqrSumLocal_OpenMPDEV(x, w) / (NV_LENGTH_OMPDEV(x))));
}

/* ----------------------------------------------------------------------------
 * Computes weighted root mean square norm of a masked vector
 */

sunrealtype nvWrmsNormMask_OpenMPDEV(N_Vector x, N_Vector w, N_Vector id)
{
  return (
    SUNRsqrt(nvWSqrSumMaskLocal_OpenMPDEV(x, w, id) / (NV_LENGTH_OMPDEV(x))));
}

/* ----------------------------------------------------------------------------
 * Computes weighted square sum of a vector
 */

sunrealtype nvWSqrSumLocal_OpenMPDEV(N_Vector x, N_Vector w)
{
  sunindextype i, N;
  sunrealtype sum, *xd_dev, *wd_dev;
  int dev;

  sum    = ZERO;
  xd_dev = wd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  wd_dev = NV_DATA_DEV_OMPDEV(w);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target map(tofrom : sum) is_device_ptr(xd_dev, wd_dev) device(dev)
#pragma omp teams distribute parallel for reduction(+ : sum) schedule(static, 1)
  for (i = 0; i < N; i++) { sum += SUNSQR(xd_dev[i] * wd_dev[i]); }

  return (sum);
}

/* ----------------------------------------------------------------------------
 * Computes weighted square sum of a masked vector
 */

sunrealtype nvWSqrSumMaskLocal_OpenMPDEV(N_Vector x, N_Vector w, N_Vector id)
{
  sunindextype i, N;
  sunrealtype sum, *xd_dev, *wd_dev, *idd_dev;
  int dev;

  sum    = ZERO;
  xd_dev = wd_dev = idd_dev = NULL;

  N       = NV_LENGTH_OMPDEV(x);
  xd_dev  = NV_DATA_DEV_OMPDEV(x);
  wd_dev  = NV_DATA_DEV_OMPDEV(w);
  idd_dev = NV_DATA_DEV_OMPDEV(id);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target map(tofrom : sum) is_device_ptr(xd_dev, wd_dev, idd_dev) \
  device(dev)
#pragma omp teams distribute parallel for reduction(+ : sum) schedule(static, 1)
  for (i = 0; i < N; i++)
  {
    if (idd_dev[i] > ZERO) { sum += SUNSQR(xd_dev[i] * wd_dev[i]); }
  }

  return (sum);
}

/* ----------------------------------------------------------------------------
 * Finds the minimum component of a vector
 */

sunrealtype nvMin_OpenMPDEV(N_Vector x)
{
  sunindextype i, N;
  sunrealtype min, *xd_dev;
  int dev;

  xd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target map(from : min) is_device_ptr(xd_dev) device(dev)
#pragma omp teams num_teams(1)
  {
    min = xd_dev[0];
#pragma omp distribute parallel for reduction(min : min) schedule(static, 1)
    for (i = 1; i < N; i++) { min = SUNMIN(xd_dev[i], min); }
  }

  return (min);
}

/* ----------------------------------------------------------------------------
 * Computes weighted L2 norm of a vector
 */

sunrealtype nvWL2Norm_OpenMPDEV(N_Vector x, N_Vector w)
{
  sunindextype i, N;
  sunrealtype sum, *xd_dev, *wd_dev;
  int dev;

  sum    = ZERO;
  xd_dev = wd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  wd_dev = NV_DATA_DEV_OMPDEV(w);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target map(tofrom : sum) is_device_ptr(xd_dev, wd_dev) device(dev)
#pragma omp teams distribute parallel for reduction(+ : sum) schedule(static, 1)
  for (i = 0; i < N; i++) { sum += SUNSQR(xd_dev[i] * wd_dev[i]); }

  return (SUNRsqrt(sum));
}

/* ----------------------------------------------------------------------------
 * Computes L1 norm of a vector
 */

sunrealtype nvL1Norm_OpenMPDEV(N_Vector x)
{
  sunindextype i, N;
  sunrealtype sum, *xd_dev;
  int dev;

  sum    = ZERO;
  xd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target map(tofrom : sum) is_device_ptr(xd_dev) device(dev)
#pragma omp teams distribute parallel for reduction(+ : sum) schedule(static, 1)
  for (i = 0; i < N; i++) { sum += SUNRabs(xd_dev[i]); }

  return (sum);
}

/* ----------------------------------------------------------------------------
 * Compare vector component values to a scaler
 */

void nvCompare_OpenMPDEV(sunrealtype c, N_Vector x, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *zd_dev;
  int dev;

  xd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++)
  {
    zd_dev[i] = (SUNRabs(xd_dev[i]) >= c) ? ONE : ZERO;
  }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute componentwise inverse z[i] = ONE/x[i] and checks if x[i] == ZERO
 */

sunbooleantype nvInvTest_OpenMPDEV(N_Vector x, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *zd_dev, val;
  int dev;

  xd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

  val = ZERO;

#pragma omp target map(tofrom : val) is_device_ptr(xd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for reduction(max : val) \
  schedule(static, 1)
  for (i = 0; i < N; i++)
  {
    if (xd_dev[i] == ZERO) { val = ONE; }
    else { zd_dev[i] = ONE / xd_dev[i]; }
  }

  if (val > ZERO) { return (SUNFALSE); }
  else { return (SUNTRUE); }
}

/* ----------------------------------------------------------------------------
 * Compute constraint mask of a vector
 */

sunbooleantype nvConstrMask_OpenMPDEV(N_Vector c, N_Vector x, N_Vector m)
{
  sunindextype i, N;
  sunrealtype temp;
  sunrealtype *cd_dev, *xd_dev, *md_dev;
  int dev;

  cd_dev = xd_dev = md_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  cd_dev = NV_DATA_DEV_OMPDEV(c);
  md_dev = NV_DATA_DEV_OMPDEV(m);

  /* get default device identifier */
  dev = omp_get_default_device();

  temp = ONE;

#pragma omp target map(tofrom : temp) is_device_ptr(xd_dev, cd_dev, md_dev) \
  device(dev)
#pragma omp teams distribute parallel for reduction(min : temp) \
  schedule(static, 1)
  for (i = 0; i < N; i++)
  {
    md_dev[i] = ZERO;
    if (cd_dev[i] == ZERO) { continue; }
    if (cd_dev[i] > ONEPT5 || cd_dev[i] < -ONEPT5)
    {
      if (xd_dev[i] * cd_dev[i] <= ZERO)
      {
        temp      = ZERO;
        md_dev[i] = ONE;
      }
      continue;
    }
    if (cd_dev[i] > HALF || cd_dev[i] < -HALF)
    {
      if (xd_dev[i] * cd_dev[i] < ZERO)
      {
        temp      = ZERO;
        md_dev[i] = ONE;
      }
    }
  }

  if (temp == ONE) { return (SUNTRUE); }
  else { return (SUNFALSE); }
}

/* ----------------------------------------------------------------------------
 * Compute minimum componentwise quotient
 */

sunrealtype nvMinQuotient_OpenMPDEV(N_Vector num, N_Vector denom)
{
  sunindextype i, N;
  sunrealtype *nd_dev, *dd_dev, min;
  int dev;

  nd_dev = dd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(num);
  nd_dev = NV_DATA_DEV_OMPDEV(num);
  dd_dev = NV_DATA_DEV_OMPDEV(denom);

  /* get default device identifier */
  dev = omp_get_default_device();

  min = SUN_BIG_REAL;

#pragma omp target map(tofrom : min) is_device_ptr(nd_dev, dd_dev) device(dev)
#pragma omp teams distribute parallel for reduction(min : min) \
  schedule(static, 1)
  for (i = 0; i < N; i++)
  {
    if (dd_dev[i] != ZERO) { min = SUNMIN(nd_dev[i] / dd_dev[i], min); }
  }

  return (min);
}

/*
 * -----------------------------------------------------------------
 * fused vector operations
 * -----------------------------------------------------------------
 */

SUNErrCode nvLinearCombination_OpenMPDEV(int nvec, sunrealtype* c, N_Vector* X,
                                         N_Vector z)
{
  int i, dev;
  sunrealtype to_add; /* temporary variable to hold sum being added in atomic operation */
  sunindextype j, N;
  sunrealtype* zd_dev       = NULL;
  sunrealtype* xd_dev       = NULL;
  sunrealtype** xd_dev_ptrs = NULL;

  /* invalid number of vectors */
  if (nvec < 1) { return SUN_ERR_GENERIC; }

  /* should have called N_VScale */
  if (nvec == 1)
  {
    nvScale_OpenMPDEV(c[0], X[0], z);
    return SUN_SUCCESS;
  }

  /* should have called N_VLinearSum */
  if (nvec == 2)
  {
    nvLinearSum_OpenMPDEV(c[0], X[0], c[1], X[1], z);
    return SUN_SUCCESS;
  }

  /* get vector length and data array */
  N      = NV_LENGTH_OMPDEV(z);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* Allocate and store X dev pointers to copy to device */
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { xd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(X[i]); }

  /*
   * X[0] += c[i]*X[i], i = 1,...,nvec-1
   */
  if ((X[0] == z) && (c[0] == ONE))
  {
#pragma omp target map(to : N, nvec, c[ : nvec], xd_dev_ptrs[ : nvec]) \
  is_device_ptr(xd_dev, zd_dev) device(dev)
#pragma omp teams distribute
    {
      for (i = 1; i < nvec; i++)
      {
        xd_dev = xd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
        for (j = 0; j < N; j++)
        {
          to_add = c[i] * xd_dev[j];
#pragma omp atomic
          zd_dev[j] += to_add;
        }
      }
    }
    free(xd_dev_ptrs);
    return SUN_SUCCESS;
  }

  /*
   * X[0] = c[0] * X[0] + sum{ c[i] * X[i] }, i = 1,...,nvec-1
   */
  if (X[0] == z)
  {
#pragma omp target map(to : N, nvec, c[ : nvec], xd_dev_ptrs[ : nvec]) \
  is_device_ptr(xd_dev, zd_dev)
    {
#pragma omp teams distribute parallel for schedule(static, 1)
      for (j = 0; j < N; j++) { zd_dev[j] *= c[0]; }
    }

#pragma omp target map(to : N, nvec, c[ : nvec], xd_dev_ptrs[ : nvec]) \
  is_device_ptr(xd_dev, zd_dev)
#pragma omp teams distribute
    {
      for (i = 1; i < nvec; i++)
      {
        xd_dev = xd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
        for (j = 0; j < N; j++)
        {
          to_add = c[i] * xd_dev[j];
#pragma omp atomic
          zd_dev[j] += to_add;
        }
      }
    }
    free(xd_dev_ptrs);
    return SUN_SUCCESS;
  }

  /*
   * z = sum{ c[i] * X[i] }, i = 0,...,nvec-1
   */
  xd_dev = NV_DATA_DEV_OMPDEV(X[0]);
#pragma omp target map(to : N, c[ : nvec]) is_device_ptr(xd_dev, zd_dev) \
  device(dev)
  {
#pragma omp teams distribute parallel for schedule(static, 1)
    for (j = 0; j < N; j++) { zd_dev[j] = c[0] * xd_dev[j]; }
  }

#pragma omp target map(to : N, nvec, c[ : nvec], xd_dev_ptrs[ : nvec]) \
  is_device_ptr(xd_dev, zd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 1; i < nvec; i++)
    {
      xd_dev = xd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
      for (j = 0; j < N; j++)
      {
        to_add = c[i] * xd_dev[j];
#pragma omp atomic
        zd_dev[j] += to_add;
      }
    }
  }
  free(xd_dev_ptrs);
  return SUN_SUCCESS;
}

SUNErrCode nvScaleAddMulti_OpenMPDEV(int nvec, sunrealtype* a, N_Vector x,
                                     N_Vector* Y, N_Vector* Z)
{
  int i, dev;
  sunindextype j, N;
  sunrealtype* xd_dev       = NULL;
  sunrealtype* yd_dev       = NULL;
  sunrealtype* zd_dev       = NULL;
  sunrealtype** yd_dev_ptrs = NULL;
  sunrealtype** zd_dev_ptrs = NULL;

  /* invalid number of vectors */
  if (nvec < 1) { return SUN_ERR_GENERIC; }

  /* should have called N_VLinearSum */
  if (nvec == 1)
  {
    nvLinearSum_OpenMPDEV(a[0], x, ONE, Y[0], Z[0]);
    return SUN_SUCCESS;
  }

  /* get vector length and data array */
  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* Allocate and store dev pointers to copy to device */
  yd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { yd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Y[i]); }

  /*
   * Y[i][j] += a[i] * x[j]
   */
  if (Y == Z)
  {
#pragma omp target map(to : N, nvec, a[ : nvec], yd_dev_ptrs[ : nvec]) \
  is_device_ptr(xd_dev, yd_dev) device(dev)
#pragma omp teams distribute
    {
      for (i = 0; i < nvec; i++)
      {
        yd_dev = yd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
        for (j = 0; j < N; j++) { yd_dev[j] += a[i] * xd_dev[j]; }
      }
    }
    free(yd_dev_ptrs);
    return SUN_SUCCESS;
  }

  /* Allocate and store dev pointers to copy to device */
  zd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { zd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Z[i]); }

  /*
   * Z[i][j] = Y[i][j] + a[i] * x[j]
   */
#pragma omp target map(to : N, nvec, a[ : nvec], yd_dev_ptrs[ : nvec], \
                         zd_dev_ptrs[ : nvec])                         \
  is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      yd_dev = yd_dev_ptrs[i];
      zd_dev = zd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
      for (j = 0; j < N; j++) { zd_dev[j] = a[i] * xd_dev[j] + yd_dev[j]; }
    }
  }
  free(yd_dev_ptrs);
  free(zd_dev_ptrs);
  return SUN_SUCCESS;
}

SUNErrCode nvDotProdMulti_OpenMPDEV(int nvec, N_Vector x, N_Vector* Y,
                                    sunrealtype* dotprods)
{
  int i, dev;
  sunindextype j, N;
  sunrealtype sum;
  sunrealtype* xd_dev       = NULL;
  sunrealtype* yd_dev       = NULL;
  sunrealtype** yd_dev_ptrs = NULL;

  /* invalid number of vectors */
  if (nvec < 1) { return SUN_ERR_GENERIC; }

  /* should have called N_VDotProdReal */
  if (nvec == 1)
  {
    dotprods[0] = nvDotProdReal_OpenMPDEV(x, Y[0]);
    return SUN_SUCCESS;
  }

  /* get vector length and data array */
  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* initialize dot products */
  for (i = 0; i < nvec; i++) { dotprods[i] = ZERO; }

  /* Allocate and store dev pointers to copy to device */
  yd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { yd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Y[i]); }

  /* compute multiple dot products */
#pragma omp target map(to : N, nvec, yd_dev_ptrs[ : nvec]) \
  map(tofrom : dotprods[ : nvec]) is_device_ptr(xd_dev, yd_dev) device(dev)
#pragma omp teams distribute
  for (i = 0; i < nvec; i++)
  {
    yd_dev = yd_dev_ptrs[i];
    sum    = ZERO;
#pragma omp parallel for reduction(+ : sum) schedule(static, 1)
    for (j = 0; j < N; j++) { sum += xd_dev[j] * yd_dev[j]; }
    dotprods[i] += sum;
  }

  free(yd_dev_ptrs);
  return SUN_SUCCESS;
}

/*
 * -----------------------------------------------------------------
 * vector array operations
 * -----------------------------------------------------------------
 */

SUNErrCode nvLinearSumVectorArray_OpenMPDEV(int nvec, sunrealtype a,
                                            N_Vector* X, sunrealtype b,
                                            N_Vector* Y, N_Vector* Z)
{
  int i, dev;
  sunindextype j, N;
  N_Vector* V1;
  N_Vector* V2;
  sunbooleantype test;
  sunrealtype c;
  sunrealtype* xd_dev       = NULL;
  sunrealtype* yd_dev       = NULL;
  sunrealtype* zd_dev       = NULL;
  sunrealtype** xd_dev_ptrs = NULL;
  sunrealtype** yd_dev_ptrs = NULL;
  sunrealtype** zd_dev_ptrs = NULL;

  /* invalid number of vectors */
  if (nvec < 1) { return SUN_ERR_GENERIC; }

  /* should have called N_VLinearSum */
  if (nvec == 1)
  {
    nvLinearSum_OpenMPDEV(a, X[0], b, Y[0], Z[0]);
    return SUN_SUCCESS;
  }

  /* BLAS usage: axpy y <- ax+y */
  if ((b == ONE) && (Z == Y))
  {
    return (VaxpyVectorArray_OpenMPDEV(nvec, a, X, Y));
  }

  /* BLAS usage: axpy x <- by+x */
  if ((a == ONE) && (Z == X))
  {
    return (VaxpyVectorArray_OpenMPDEV(nvec, b, Y, X));
  }

  /* Case: a == b == 1.0 */
  if ((a == ONE) && (b == ONE))
  {
    return (VSumVectorArray_OpenMPDEV(nvec, X, Y, Z));
  }

  /* Cases:                    */
  /*   (1) a == 1.0, b = -1.0, */
  /*   (2) a == -1.0, b == 1.0 */
  if ((test = ((a == ONE) && (b == -ONE))) || ((a == -ONE) && (b == ONE)))
  {
    V1 = test ? Y : X;
    V2 = test ? X : Y;
    return (VDiffVectorArray_OpenMPDEV(nvec, V2, V1, Z));
  }

  /* Cases:                                                  */
  /*   (1) a == 1.0, b == other or 0.0,                      */
  /*   (2) a == other or 0.0, b == 1.0                       */
  /* if a or b is 0.0, then user should have called N_VScale */
  if ((test = (a == ONE)) || (b == ONE))
  {
    c  = test ? b : a;
    V1 = test ? Y : X;
    V2 = test ? X : Y;
    return (VLin1VectorArray_OpenMPDEV(nvec, c, V1, V2, Z));
  }

  /* Cases:                     */
  /*   (1) a == -1.0, b != 1.0, */
  /*   (2) a != 1.0, b == -1.0  */
  if ((test = (a == -ONE)) || (b == -ONE))
  {
    c  = test ? b : a;
    V1 = test ? Y : X;
    V2 = test ? X : Y;
    return (VLin2VectorArray_OpenMPDEV(nvec, c, V1, V2, Z));
  }

  /* Case: a == b                                                         */
  /* catches case both a and b are 0.0 - user should have called N_VConst */
  if (a == b) { return (VScaleSumVectorArray_OpenMPDEV(nvec, a, X, Y, Z)); }

  /* Case: a == -b */
  if (a == -b) { return (VScaleDiffVectorArray_OpenMPDEV(nvec, a, X, Y, Z)); }

  /* Do all cases not handled above:                               */
  /*   (1) a == other, b == 0.0 - user should have called N_VScale */
  /*   (2) a == 0.0, b == other - user should have called N_VScale */
  /*   (3) a,b == other, a !=b, a != -b                            */

  /* get vector length */
  N = NV_LENGTH_OMPDEV(Z[0]);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* Allocate and store dev pointers to copy to device */
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  yd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  zd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { xd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(X[i]); }
  for (i = 0; i < nvec; i++) { yd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Y[i]); }
  for (i = 0; i < nvec; i++) { zd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Z[i]); }

  /* compute linear sum for each vector pair in vector arrays */
#pragma omp target map(to : N, nvec, a, b, xd_dev_ptrs[ : nvec],     \
                         yd_dev_ptrs[ : nvec], zd_dev_ptrs[ : nvec]) \
  is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      xd_dev = xd_dev_ptrs[i];
      yd_dev = yd_dev_ptrs[i];
      zd_dev = zd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
      for (j = 0; j < N; j++) { zd_dev[j] = a * xd_dev[j] + b * yd_dev[j]; }
    }
  }

  free(xd_dev_ptrs);
  free(yd_dev_ptrs);
  free(zd_dev_ptrs);
  return SUN_SUCCESS;
}

SUNErrCode nvScaleVectorArray_OpenMPDEV(int nvec, sunrealtype* c, N_Vector* X,
                                        N_Vector* Z)
{
  int i, dev;
  sunindextype j, N;
  sunrealtype* xd_dev       = NULL;
  sunrealtype* zd_dev       = NULL;
  sunrealtype** xd_dev_ptrs = NULL;
  sunrealtype** zd_dev_ptrs = NULL;

  /* invalid number of vectors */
  if (nvec < 1) { return SUN_ERR_GENERIC; }

  /* should have called N_VScale */
  if (nvec == 1)
  {
    nvScale_OpenMPDEV(c[0], X[0], Z[0]);
    return SUN_SUCCESS;
  }

  /* get vector length */
  N = NV_LENGTH_OMPDEV(Z[0]);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* Allocate and store dev pointers to copy to device */
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { xd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(X[i]); }

  /*
   * X[i] *= c[i]
   */
  if (X == Z)
  {
#pragma omp target map(to : N, nvec, c[ : nvec], xd_dev_ptrs[ : nvec]) \
  is_device_ptr(xd_dev) device(dev)
#pragma omp teams distribute
    {
      for (i = 0; i < nvec; i++)
      {
        xd_dev = xd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
        for (j = 0; j < N; j++) { xd_dev[j] *= c[i]; }
      }
    }
    free(xd_dev_ptrs);
    return SUN_SUCCESS;
  }

  /* Allocate and store dev pointers to copy to device */
  zd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { zd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Z[i]); }

  /*
   * Z[i] = c[i] * X[i]
   */
#pragma omp target map(to : N, nvec, c[ : nvec], xd_dev_ptrs[ : nvec],       \
                         zd_dev_ptrs[ : nvec]) is_device_ptr(xd_dev, zd_dev) \
  device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      xd_dev = xd_dev_ptrs[i];
      zd_dev = zd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
      for (j = 0; j < N; j++) { zd_dev[j] = c[i] * xd_dev[j]; }
    }
  }
  free(xd_dev_ptrs);
  free(zd_dev_ptrs);
  return SUN_SUCCESS;
}

SUNErrCode nvConstVectorArray_OpenMPDEV(int nvec, sunrealtype c, N_Vector* Z)
{
  int i, dev;
  sunindextype j, N;
  sunrealtype* zd_dev       = NULL;
  sunrealtype** zd_dev_ptrs = NULL;

  /* invalid number of vectors */
  if (nvec < 1) { return SUN_ERR_GENERIC; }

  /* should have called N_VConst */
  if (nvec == 1)
  {
    nvConst_OpenMPDEV(c, Z[0]);
    return SUN_SUCCESS;
  }

  /* get vector length */
  N = NV_LENGTH_OMPDEV(Z[0]);

  /* get device */
  dev = omp_get_default_device();

  /* Allocate and store dev pointers to copy to device */
  zd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { zd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Z[i]); }

  /* set each vector in the vector array to a constant */
#pragma omp target map(to : N, nvec, zd_dev_ptrs[ : nvec]) \
  is_device_ptr(zd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      zd_dev = zd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
      for (j = 0; j < N; j++) { zd_dev[j] = c; }
    }
  }

  free(zd_dev_ptrs);
  return SUN_SUCCESS;
}

SUNErrCode nvWrmsNormVectorArray_OpenMPDEV(int nvec, N_Vector* X, N_Vector* W,
                                           sunrealtype* nrm)
{
  int i, dev;
  sunindextype j, N;
  sunrealtype sum;
  sunrealtype* wd_dev       = NULL;
  sunrealtype* xd_dev       = NULL;
  sunrealtype** wd_dev_ptrs = NULL;
  sunrealtype** xd_dev_ptrs = NULL;

  /* invalid number of vectors */
  if (nvec < 1) { return SUN_ERR_GENERIC; }

  /* should have called N_VWrmsNorm */
  if (nvec == 1)
  {
    nrm[0] = nvWrmsNorm_OpenMPDEV(X[0], W[0]);
    return SUN_SUCCESS;
  }

  /* get vector length */
  N = NV_LENGTH_OMPDEV(X[0]);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* initialize norms */
  for (i = 0; i < nvec; i++) { nrm[i] = ZERO; }

  /* Allocate and store dev pointers to copy to device */
  wd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { wd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(W[i]); }
  for (i = 0; i < nvec; i++) { xd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(X[i]); }

  /* compute the WRMS norm for each vector in the vector array */
#pragma omp target map(to : N, nvec, xd_dev_ptrs[ : nvec], wd_dev_ptrs[ : nvec]) \
  map(tofrom : nrm[ : nvec]) is_device_ptr(xd_dev, wd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      xd_dev = xd_dev_ptrs[i];
      wd_dev = wd_dev_ptrs[i];
      sum    = ZERO;
#pragma omp parallel for reduction(+ : sum) schedule(static, 1)
      {
        for (j = 0; j < N; j++) { sum += SUNSQR(xd_dev[j] * wd_dev[j]); }
      }
      nrm[i] = SUNRsqrt(sum / N);
    }
  }

  free(wd_dev_ptrs);
  free(xd_dev_ptrs);
  return SUN_SUCCESS;
}

SUNErrCode nvWrmsNormMaskVectorArray_OpenMPDEV(int nvec, N_Vector* X, N_Vector* W,
                                               N_Vector id, sunrealtype* nrm)
{
  int i, dev;
  sunindextype j, N;
  sunrealtype sum;
  sunrealtype* wd_dev       = NULL;
  sunrealtype* xd_dev       = NULL;
  sunrealtype* idd_dev      = NULL;
  sunrealtype** wd_dev_ptrs = NULL;
  sunrealtype** xd_dev_ptrs = NULL;

  /* invalid number of vectors */
  if (nvec < 1) { return SUN_ERR_GENERIC; }

  /* should have called N_VWrmsNorm */
  if (nvec == 1)
  {
    nrm[0] = nvWrmsNormMask_OpenMPDEV(X[0], W[0], id);
    return SUN_SUCCESS;
  }

  /* get vector length and mask data array */
  N       = NV_LENGTH_OMPDEV(X[0]);
  idd_dev = NV_DATA_DEV_OMPDEV(id);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* initialize norms */
  for (i = 0; i < nvec; i++) { nrm[i] = ZERO; }

  /* Allocate and store dev pointers to copy to device */
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  wd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { xd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(X[i]); }
  for (i = 0; i < nvec; i++) { wd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(W[i]); }

  /* compute the WRMS norm for each vector in the vector array */
#pragma omp target map(to : N, nvec, xd_dev_ptrs[ : nvec], wd_dev_ptrs[ : nvec]) \
  map(tofrom : nrm[ : nvec]) is_device_ptr(idd_dev, xd_dev, wd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      xd_dev = xd_dev_ptrs[i];
      wd_dev = wd_dev_ptrs[i];
      sum    = ZERO;
#pragma omp parallel for reduction(+ : sum) schedule(static, 1)
      {
        for (j = 0; j < N; j++)
        {
          if (idd_dev[j] > ZERO) { sum += SUNSQR(xd_dev[j] * wd_dev[j]); }
        }
      }
      nrm[i] = SUNRsqrt(sum / N);
    }
  }

  free(xd_dev_ptrs);
  free(wd_dev_ptrs);
  return SUN_SUCCESS;
}

SUNErrCode nvScaleAddMultiVectorArray_OpenMPDEV(int nvec, int nsum,
                                                sunrealtype* a, N_Vector* X,
                                                N_Vector** Y, N_Vector** Z)
{
  int i, j, dev;
  sunindextype k, N;
  sunrealtype* xd_dev       = NULL;
  sunrealtype* yd_dev       = NULL;
  sunrealtype* zd_dev       = NULL;
  sunrealtype** xd_dev_ptrs = NULL;
  sunrealtype** yd_dev_ptrs = NULL;
  sunrealtype** zd_dev_ptrs = NULL;

  int retval;
  N_Vector* YY;
  N_Vector* ZZ;

  /* invalid number of vectors */
  if (nvec < 1) { return SUN_ERR_GENERIC; }
  if (nsum < 1) { return SUN_ERR_GENERIC; }

  /* ---------------------------
   * Special cases for nvec == 1
   * --------------------------- */

  if (nvec == 1)
  {
    /* should have called N_VLinearSum */
    if (nsum == 1)
    {
      nvLinearSum_OpenMPDEV(a[0], X[0], ONE, Y[0][0], Z[0][0]);
      return SUN_SUCCESS;
    }

    /* should have called N_VScaleAddMulti */
    YY = (N_Vector*)malloc(nsum * sizeof(N_Vector));
    ZZ = (N_Vector*)malloc(nsum * sizeof(N_Vector));

    for (j = 0; j < nsum; j++)
    {
      YY[j] = Y[j][0];
      ZZ[j] = Z[j][0];
    }

    retval = nvScaleAddMulti_OpenMPDEV(nsum, a, X[0], YY, ZZ);

    free(YY);
    free(ZZ);
    return (retval);
  }

  /* --------------------------
   * Special cases for nvec > 1
   * -------------------------- */

  /* should have called N_VLinearSumVectorArray */
  if (nsum == 1)
  {
    retval = nvLinearSumVectorArray_OpenMPDEV(nvec, a[0], X, ONE, Y[0], Z[0]);
    return (retval);
  }

  /* ----------------------------
   * Compute multiple linear sums
   * ---------------------------- */

  /* get vector length */
  N = NV_LENGTH_OMPDEV(X[0]);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* Allocate and store dev pointers to copy to device */
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  yd_dev_ptrs = (sunrealtype**)malloc(nvec * nsum * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { xd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(X[i]); }
  for (i = 0; i < nvec; i++)
  {
    for (j = 0; j < nsum; j++)
    {
      yd_dev_ptrs[i * nsum + j] = NV_DATA_DEV_OMPDEV(Y[j][i]);
    }
  }

  /*
   * Y[i][j] += a[i] * x[j]
   */
  if (Y == Z)
  {
#pragma omp target map(to : N, nvec, nsum, a[ : nsum], xd_dev_ptrs[ : nvec], \
                         yd_dev_ptrs[ : nvec * nsum])                        \
  is_device_ptr(xd_dev, yd_dev) device(dev)
#pragma omp teams distribute
    {
      for (i = 0; i < nvec; i++)
      {
        xd_dev = xd_dev_ptrs[i];
        for (j = 0; j < nsum; j++)
        {
          yd_dev = yd_dev_ptrs[i * nsum + j];
#pragma omp parallel for schedule(static, 1)
          for (k = 0; k < N; k++) { yd_dev[k] += a[j] * xd_dev[k]; }
        }
      }
    }
    free(xd_dev_ptrs);
    free(yd_dev_ptrs);
    return SUN_SUCCESS;
  }

  /* Allocate and store dev pointers to copy to device */
  zd_dev_ptrs = (sunrealtype**)malloc(nvec * nsum * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++)
  {
    for (j = 0; j < nsum; j++)
    {
      zd_dev_ptrs[i * nsum + j] = NV_DATA_DEV_OMPDEV(Z[j][i]);
    }
  }

  /*
   * Z[i][j] = Y[i][j] + a[i] * x[j]
   */
#pragma omp target map(to : N, nvec, nsum, a[ : nsum], xd_dev_ptrs[ : nvec], \
                         yd_dev_ptrs[ : nvec * nsum],                        \
                         zd_dev_ptrs[ : nvec * nsum])                        \
  is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      xd_dev = xd_dev_ptrs[i];
      for (j = 0; j < nsum; j++)
      {
        yd_dev = yd_dev_ptrs[i * nsum + j];
        zd_dev = zd_dev_ptrs[i * nsum + j];
#pragma omp parallel for schedule(static, 1)
        for (k = 0; k < N; k++) { zd_dev[k] = a[j] * xd_dev[k] + yd_dev[k]; }
      }
    }
  }

  free(xd_dev_ptrs);
  free(yd_dev_ptrs);
  free(zd_dev_ptrs);
  return SUN_SUCCESS;
}

SUNErrCode nvLinearCombinationVectorArray_OpenMPDEV(int nvec, int nsum,
                                                    sunrealtype* c,
                                                    N_Vector** X, N_Vector* Z)
{
  int i;          /* vector arrays index in summation [0,nsum) */
  int j;          /* vector index in vector array     [0,nvec) */
  sunindextype k; /* element index in vector          [0,N)    */
  sunindextype N;
  sunrealtype* zd_dev       = NULL;
  sunrealtype* xd_dev       = NULL;
  sunrealtype** zd_dev_ptrs = NULL;
  sunrealtype** xd_dev_ptrs = NULL;
  int dev;

  sunrealtype* ctmp;
  N_Vector* Y;

  /* invalid number of vectors */
  if (nvec < 1) { return SUN_ERR_GENERIC; }
  if (nsum < 1) { return SUN_ERR_GENERIC; }

  /* ---------------------------
   * Special cases for nvec == 1
   * --------------------------- */

  if (nvec == 1)
  {
    /* should have called N_VScale */
    if (nsum == 1)
    {
      nvScale_OpenMPDEV(c[0], X[0][0], Z[0]);
      return SUN_SUCCESS;
    }

    /* should have called N_VLinearSum */
    if (nsum == 2)
    {
      nvLinearSum_OpenMPDEV(c[0], X[0][0], c[1], X[1][0], Z[0]);
      return SUN_SUCCESS;
    }

    /* should have called N_VLinearCombination */
    Y = (N_Vector*)malloc(nsum * sizeof(N_Vector));

    for (i = 0; i < nsum; i++) { Y[i] = X[i][0]; }

    nvLinearCombination_OpenMPDEV(nsum, c, Y, Z[0]);

    free(Y);
    return SUN_SUCCESS;
  }

  /* --------------------------
   * Special cases for nvec > 1
   * -------------------------- */

  /* should have called N_VScaleVectorArray */
  if (nsum == 1)
  {
    ctmp = (sunrealtype*)malloc(nvec * sizeof(sunrealtype));

    for (j = 0; j < nvec; j++) { ctmp[j] = c[0]; }

    nvScaleVectorArray_OpenMPDEV(nvec, ctmp, X[0], Z);

    free(ctmp);
    return SUN_SUCCESS;
  }

  /* should have called N_VLinearSumVectorArray */
  if (nsum == 2)
  {
    nvLinearSumVectorArray_OpenMPDEV(nvec, c[0], X[0], c[1], X[1], Z);
    return SUN_SUCCESS;
  }

  /* --------------------------
   * Compute linear combination
   * -------------------------- */

  /* get vector length */
  N = NV_LENGTH_OMPDEV(Z[0]);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* Allocate and store dev pointers to copy to device */
  zd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * nsum * sizeof(sunrealtype*));
  for (j = 0; j < nvec; j++) { zd_dev_ptrs[j] = NV_DATA_DEV_OMPDEV(Z[j]); }
  for (j = 0; j < nvec; j++)
  {
    for (i = 0; i < nsum; i++)
    {
      xd_dev_ptrs[j * nsum + i] = NV_DATA_DEV_OMPDEV(X[i][j]);
    }
  }

  /*
   * X[0][j] += c[i]*X[i][j], i = 1,...,nvec-1
   */
  if ((X[0] == Z) && (c[0] == ONE))
  {
#pragma omp target map(to : N, nvec, c[ : nsum], xd_dev_ptrs[ : nvec * nsum], \
                         zd_dev_ptrs[ : nvec]) is_device_ptr(xd_dev, zd_dev)  \
  device(dev)
#pragma omp teams distribute
    {
      for (j = 0; j < nvec; j++)
      {
        zd_dev = zd_dev_ptrs[j];
        for (i = 1; i < nsum; i++)
        {
          xd_dev = xd_dev_ptrs[j * nsum + i];
#pragma omp parallel for schedule(static, 1)
          for (k = 0; k < N; k++) { zd_dev[k] += c[i] * xd_dev[k]; }
        }
      }
    }
    free(xd_dev_ptrs);
    free(zd_dev_ptrs);
    return SUN_SUCCESS;
  }

  /*
   * X[0][j] = c[0] * X[0][j] + sum{ c[i] * X[i][j] }, i = 1,...,nvec-1
   */
  if (X[0] == Z)
  {
#pragma omp target map(to : N, nvec, c[ : nsum], xd_dev_ptrs[ : nvec * nsum], \
                         zd_dev_ptrs[ : nvec]) is_device_ptr(zd_dev) device(dev)
#pragma omp teams distribute
    {
      for (j = 0; j < nvec; j++)
      {
        zd_dev = zd_dev_ptrs[j];
#pragma omp parallel for schedule(static, 1)
        for (k = 0; k < N; k++) { zd_dev[k] *= c[0]; }

        for (i = 1; i < nsum; i++)
        {
          xd_dev = xd_dev_ptrs[j * nsum + i];
#pragma omp parallel for schedule(static, 1)
          for (k = 0; k < N; k++) { zd_dev[k] += c[i] * xd_dev[k]; }
        }
      }
    }
    free(xd_dev_ptrs);
    free(zd_dev_ptrs);
    return SUN_SUCCESS;
  }

  /*
   * Z[j] = sum{ c[i] * X[i][j] }, i = 0,...,nvec-1
   */
#pragma omp target map(to : N, nvec, c[ : nsum], xd_dev_ptrs[ : nvec * nsum], \
                         zd_dev_ptrs[ : nvec]) is_device_ptr(zd_dev) device(dev)
#pragma omp teams distribute
  {
    for (j = 0; j < nvec; j++)
    {
      /* scale first vector in the sum into the output vector */
      xd_dev = xd_dev_ptrs[j * nsum];
      zd_dev = zd_dev_ptrs[j];
#pragma omp parallel for schedule(static, 1)
      for (k = 0; k < N; k++) { zd_dev[k] = c[0] * xd_dev[k]; }

      /* scale and sum remaining vectors into the output vector */
      for (i = 1; i < nsum; i++)
      {
        xd_dev = xd_dev_ptrs[j * nsum + i];
#pragma omp parallel for schedule(static, 1)
        for (k = 0; k < N; k++) { zd_dev[k] += c[i] * xd_dev[k]; }
      }
    }
  }
  free(xd_dev_ptrs);
  free(zd_dev_ptrs);
  return SUN_SUCCESS;
}

/*
 * -----------------------------------------------------------------
 * private functions
 * -----------------------------------------------------------------
 */

/* ----------------------------------------------------------------------------
 * Copy vector components into a second vector
 */

static void VCopy_OpenMPDEV(N_Vector x, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *zd_dev;
  int dev;

  xd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = xd_dev[i]; }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute vector sum
 */

static void VSum_OpenMPDEV(N_Vector x, N_Vector y, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *yd_dev, *zd_dev;
  int dev;

  xd_dev = yd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  yd_dev = NV_DATA_DEV_OMPDEV(y);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = xd_dev[i] + yd_dev[i]; }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute vector difference
 */

static void VDiff_OpenMPDEV(N_Vector x, N_Vector y, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *yd_dev, *zd_dev;
  int dev;

  xd_dev = yd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  yd_dev = NV_DATA_DEV_OMPDEV(y);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = xd_dev[i] - yd_dev[i]; }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute the negative of a vector
 */

static void VNeg_OpenMPDEV(N_Vector x, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *zd_dev;
  int dev;

  xd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = -xd_dev[i]; }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute scaled vector sum
 */

static void VScaleSum_OpenMPDEV(sunrealtype c, N_Vector x, N_Vector y, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *yd_dev, *zd_dev;
  int dev;

  xd_dev = yd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  yd_dev = NV_DATA_DEV_OMPDEV(y);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = c * (xd_dev[i] + yd_dev[i]); }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute scaled vector difference
 */

static void VScaleDiff_OpenMPDEV(sunrealtype c, N_Vector x, N_Vector y, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *yd_dev, *zd_dev;
  int dev;

  xd_dev = yd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  yd_dev = NV_DATA_DEV_OMPDEV(y);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = c * (xd_dev[i] - yd_dev[i]); }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute vector sum z[i] = a*x[i]+y[i]
 */

static void VLin1_OpenMPDEV(sunrealtype a, N_Vector x, N_Vector y, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *yd_dev, *zd_dev;
  int dev;

  xd_dev = yd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  yd_dev = NV_DATA_DEV_OMPDEV(y);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = (a * xd_dev[i]) + yd_dev[i]; }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute vector difference z[i] = a*x[i]-y[i]
 */

static void VLin2_OpenMPDEV(sunrealtype a, N_Vector x, N_Vector y, N_Vector z)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *yd_dev, *zd_dev;
  int dev;

  xd_dev = yd_dev = zd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  yd_dev = NV_DATA_DEV_OMPDEV(y);
  zd_dev = NV_DATA_DEV_OMPDEV(z);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { zd_dev[i] = (a * xd_dev[i]) - yd_dev[i]; }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute special cases of linear sum
 */

static void Vaxpy_OpenMPDEV(sunrealtype a, N_Vector x, N_Vector y)
{
  sunindextype i, N;
  sunrealtype *xd_dev, *yd_dev;
  int dev;

  xd_dev = yd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);
  yd_dev = NV_DATA_DEV_OMPDEV(y);

  /* get default device identifier */
  dev = omp_get_default_device();

  if (a == ONE)
  {
#pragma omp target is_device_ptr(xd_dev, yd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
    for (i = 0; i < N; i++) { yd_dev[i] += xd_dev[i]; }
    return;
  }

  if (a == -ONE)
  {
#pragma omp target is_device_ptr(xd_dev, yd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
    for (i = 0; i < N; i++) { yd_dev[i] -= xd_dev[i]; }
    return;
  }

#pragma omp target is_device_ptr(xd_dev, yd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { yd_dev[i] += a * xd_dev[i]; }

  return;
}

/* ----------------------------------------------------------------------------
 * Compute scaled vector x[i] = a*x[i]
 */

static void VScaleBy_OpenMPDEV(sunrealtype a, N_Vector x)
{
  sunindextype i, N;
  sunrealtype* xd_dev;
  int dev;

  xd_dev = NULL;

  N      = NV_LENGTH_OMPDEV(x);
  xd_dev = NV_DATA_DEV_OMPDEV(x);

  /* get default device identifier */
  dev = omp_get_default_device();

#pragma omp target is_device_ptr(xd_dev) device(dev)
#pragma omp teams distribute parallel for schedule(static, 1)
  for (i = 0; i < N; i++) { xd_dev[i] *= a; }

  return;
}

/*
 * -----------------------------------------------------------------
 * private functions for special cases of vector array operations
 * -----------------------------------------------------------------
 */

static int VSumVectorArray_OpenMPDEV(int nvec, N_Vector* X, N_Vector* Y,
                                     N_Vector* Z)
{
  int i, dev;
  sunindextype j, N;
  sunrealtype* xd_dev       = NULL;
  sunrealtype* yd_dev       = NULL;
  sunrealtype* zd_dev       = NULL;
  sunrealtype** xd_dev_ptrs = NULL;
  sunrealtype** yd_dev_ptrs = NULL;
  sunrealtype** zd_dev_ptrs = NULL;

  N = NV_LENGTH_OMPDEV(X[0]);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* Allocate and store dev pointers to copy to device */
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  yd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  zd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { xd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(X[i]); }
  for (i = 0; i < nvec; i++) { yd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Y[i]); }
  for (i = 0; i < nvec; i++) { zd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Z[i]); }

#pragma omp target map(to : N, xd_dev_ptrs[ : nvec], yd_dev_ptrs[ : nvec], \
                         zd_dev_ptrs[ : nvec])                             \
  is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      xd_dev = xd_dev_ptrs[i];
      yd_dev = yd_dev_ptrs[i];
      zd_dev = zd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
      for (j = 0; j < N; j++) { zd_dev[j] = xd_dev[j] + yd_dev[j]; }
    }
  }

  free(xd_dev_ptrs);
  free(yd_dev_ptrs);
  free(zd_dev_ptrs);
  return SUN_SUCCESS;
}

static int VDiffVectorArray_OpenMPDEV(int nvec, N_Vector* X, N_Vector* Y,
                                      N_Vector* Z)
{
  int i, dev;
  sunindextype j, N;
  sunrealtype* xd_dev       = NULL;
  sunrealtype* yd_dev       = NULL;
  sunrealtype* zd_dev       = NULL;
  sunrealtype** xd_dev_ptrs = NULL;
  sunrealtype** yd_dev_ptrs = NULL;
  sunrealtype** zd_dev_ptrs = NULL;

  N = NV_LENGTH_OMPDEV(X[0]);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* Allocate and store dev pointers to copy to device */
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  yd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  zd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { xd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(X[i]); }
  for (i = 0; i < nvec; i++) { yd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Y[i]); }
  for (i = 0; i < nvec; i++) { zd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Z[i]); }

#pragma omp target map(to : N, xd_dev_ptrs[ : nvec], yd_dev_ptrs[ : nvec], \
                         zd_dev_ptrs[ : nvec])                             \
  is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      xd_dev = xd_dev_ptrs[i];
      yd_dev = yd_dev_ptrs[i];
      zd_dev = zd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
      for (j = 0; j < N; j++) { zd_dev[j] = xd_dev[j] - yd_dev[j]; }
    }
  }

  free(xd_dev_ptrs);
  free(yd_dev_ptrs);
  free(zd_dev_ptrs);
  return SUN_SUCCESS;
}

static int VScaleSumVectorArray_OpenMPDEV(int nvec, sunrealtype c, N_Vector* X,
                                          N_Vector* Y, N_Vector* Z)
{
  int i, dev;
  sunindextype j, N;
  sunrealtype* xd_dev       = NULL;
  sunrealtype* yd_dev       = NULL;
  sunrealtype* zd_dev       = NULL;
  sunrealtype** xd_dev_ptrs = NULL;
  sunrealtype** yd_dev_ptrs = NULL;
  sunrealtype** zd_dev_ptrs = NULL;

  N = NV_LENGTH_OMPDEV(X[0]);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* Allocate and store dev pointers to copy to device */
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  yd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  zd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { xd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(X[i]); }
  for (i = 0; i < nvec; i++) { yd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Y[i]); }
  for (i = 0; i < nvec; i++) { zd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Z[i]); }

#pragma omp target map(to : N, xd_dev_ptrs[ : nvec], yd_dev_ptrs[ : nvec], \
                         zd_dev_ptrs[ : nvec])                             \
  is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      xd_dev = xd_dev_ptrs[i];
      yd_dev = yd_dev_ptrs[i];
      zd_dev = zd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
      for (j = 0; j < N; j++) { zd_dev[j] = c * (xd_dev[j] + yd_dev[j]); }
    }
  }

  free(xd_dev_ptrs);
  free(yd_dev_ptrs);
  free(zd_dev_ptrs);
  return SUN_SUCCESS;
}

static int VScaleDiffVectorArray_OpenMPDEV(int nvec, sunrealtype c, N_Vector* X,
                                           N_Vector* Y, N_Vector* Z)
{
  int i, dev;
  sunindextype j, N;
  sunrealtype* xd_dev       = NULL;
  sunrealtype* yd_dev       = NULL;
  sunrealtype* zd_dev       = NULL;
  sunrealtype** xd_dev_ptrs = NULL;
  sunrealtype** yd_dev_ptrs = NULL;
  sunrealtype** zd_dev_ptrs = NULL;

  N = NV_LENGTH_OMPDEV(X[0]);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* Allocate and store dev pointer to copy to device */
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  yd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  zd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { xd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(X[i]); }
  for (i = 0; i < nvec; i++) { yd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Y[i]); }
  for (i = 0; i < nvec; i++) { zd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Z[i]); }

#pragma omp target map(to : N, xd_dev_ptrs[ : nvec], yd_dev_ptrs[ : nvec], \
                         zd_dev_ptrs[ : nvec])                             \
  is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      xd_dev = xd_dev_ptrs[i];
      yd_dev = yd_dev_ptrs[i];
      zd_dev = zd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
      for (j = 0; j < N; j++) { zd_dev[j] = c * (xd_dev[j] - yd_dev[j]); }
    }
  }

  free(xd_dev_ptrs);
  free(yd_dev_ptrs);
  free(zd_dev_ptrs);
  return SUN_SUCCESS;
}

static int VLin1VectorArray_OpenMPDEV(int nvec, sunrealtype a, N_Vector* X,
                                      N_Vector* Y, N_Vector* Z)
{
  int i, dev;
  sunindextype j, N;
  sunrealtype* xd_dev       = NULL;
  sunrealtype* yd_dev       = NULL;
  sunrealtype* zd_dev       = NULL;
  sunrealtype** xd_dev_ptrs = NULL;
  sunrealtype** yd_dev_ptrs = NULL;
  sunrealtype** zd_dev_ptrs = NULL;

  N = NV_LENGTH_OMPDEV(X[0]);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* Allocate and store dev pointers to copy to device */
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  yd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  zd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { xd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(X[i]); }
  for (i = 0; i < nvec; i++) { yd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Y[i]); }
  for (i = 0; i < nvec; i++) { zd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Z[i]); }

#pragma omp target map(to : N, xd_dev_ptrs[ : nvec], yd_dev_ptrs[ : nvec], \
                         zd_dev_ptrs[ : nvec])                             \
  is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      xd_dev = xd_dev_ptrs[i];
      yd_dev = yd_dev_ptrs[i];
      zd_dev = zd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
      for (j = 0; j < N; j++) { zd_dev[j] = (a * xd_dev[j]) + yd_dev[j]; }
    }
  }

  free(xd_dev_ptrs);
  free(yd_dev_ptrs);
  free(zd_dev_ptrs);
  return SUN_SUCCESS;
}

static int VLin2VectorArray_OpenMPDEV(int nvec, sunrealtype a, N_Vector* X,
                                      N_Vector* Y, N_Vector* Z)
{
  int i, dev;
  sunindextype j, N;
  sunrealtype* xd_dev       = NULL;
  sunrealtype* yd_dev       = NULL;
  sunrealtype* zd_dev       = NULL;
  sunrealtype** xd_dev_ptrs = NULL;
  sunrealtype** yd_dev_ptrs = NULL;
  sunrealtype** zd_dev_ptrs = NULL;

  N = NV_LENGTH_OMPDEV(X[0]);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* Allocate and store dev pointers to copy to device */
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  yd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  zd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { xd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(X[i]); }
  for (i = 0; i < nvec; i++) { yd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Y[i]); }
  for (i = 0; i < nvec; i++) { zd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Z[i]); }

#pragma omp target map(to : N, xd_dev_ptrs[ : nvec], yd_dev_ptrs[ : nvec], \
                         zd_dev_ptrs[ : nvec])                             \
  is_device_ptr(xd_dev, yd_dev, zd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      xd_dev = xd_dev_ptrs[i];
      yd_dev = yd_dev_ptrs[i];
      zd_dev = zd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
      for (j = 0; j < N; j++) { zd_dev[j] = (a * xd_dev[j]) - yd_dev[j]; }
    }
  }

  free(xd_dev_ptrs);
  free(yd_dev_ptrs);
  free(zd_dev_ptrs);
  return SUN_SUCCESS;
}

static int VaxpyVectorArray_OpenMPDEV(int nvec, sunrealtype a, N_Vector* X,
                                      N_Vector* Y)
{
  int i, dev;
  sunindextype j, N;
  sunrealtype* xd_dev       = NULL;
  sunrealtype* yd_dev       = NULL;
  sunrealtype** xd_dev_ptrs = NULL;
  sunrealtype** yd_dev_ptrs = NULL;

  N = NV_LENGTH_OMPDEV(X[0]);

  /* get default device identifier */
  dev = omp_get_default_device();

  /* Allocate and store dev pointers to copy to device */
  xd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  yd_dev_ptrs = (sunrealtype**)malloc(nvec * sizeof(sunrealtype*));
  for (i = 0; i < nvec; i++) { xd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(X[i]); }
  for (i = 0; i < nvec; i++) { yd_dev_ptrs[i] = NV_DATA_DEV_OMPDEV(Y[i]); }

  if (a == ONE)
  {
#pragma omp target map(to : N, xd_dev_ptrs[ : nvec], yd_dev_ptrs[ : nvec]) \
  is_device_ptr(xd_dev, yd_dev) device(dev)
#pragma omp teams distribute
    {
      for (i = 0; i < nvec; i++)
      {
        xd_dev = xd_dev_ptrs[i];
        yd_dev = yd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
        for (j = 0; j < N; j++) { yd_dev[j] += xd_dev[j]; }
      }
    }
    free(xd_dev_ptrs);
    free(yd_dev_ptrs);
    return SUN_SUCCESS;
  }

  if (a == -ONE)
  {
#pragma omp target map(to : N, xd_dev_ptrs[ : nvec], yd_dev_ptrs[ : nvec]) \
  is_device_ptr(xd_dev, yd_dev) device(dev)
#pragma omp teams distribute
    {
      for (i = 0; i < nvec; i++)
      {
        xd_dev = xd_dev_ptrs[i];
        yd_dev = yd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
        for (j = 0; j < N; j++) { yd_dev[j] -= xd_dev[j]; }
      }
    }
    free(xd_dev_ptrs);
    free(yd_dev_ptrs);
    return SUN_SUCCESS;
  }

#pragma omp target map(to : N, xd_dev_ptrs[ : nvec], yd_dev_ptrs[ : nvec]) \
  is_device_ptr(xd_dev, yd_dev) device(dev)
#pragma omp teams distribute
  {
    for (i = 0; i < nvec; i++)
    {
      xd_dev = xd_dev_ptrs[i];
      yd_dev = yd_dev_ptrs[i];
#pragma omp parallel for schedule(static, 1)
      for (j = 0; j < N; j++) { yd_dev[j] += a * xd_dev[j]; }
    }
  }
  free(xd_dev_ptrs);
  free(yd_dev_ptrs);
  return SUN_SUCCESS;
}

/*
 * -----------------------------------------------------------------
 * Enable / Disable fused and vector array operations
 * -----------------------------------------------------------------
 */

SUNErrCode N_VEnableFusedOps_OpenMPDEV(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  if (tf)
  {
    /* enable all fused vector operations */
    v->ops->nvlinearcombination = nvLinearCombination_OpenMPDEV;
    v->ops->nvscaleaddmulti     = nvScaleAddMulti_OpenMPDEV;
    v->ops->nvdotprodmulti      = nvDotProdMulti_OpenMPDEV;
    /* enable all vector array operations */
    v->ops->nvlinearsumvectorarray     = nvLinearSumVectorArray_OpenMPDEV;
    v->ops->nvscalevectorarray         = nvScaleVectorArray_OpenMPDEV;
    v->ops->nvconstvectorarray         = nvConstVectorArray_OpenMPDEV;
    v->ops->nvwrmsnormvectorarray      = nvWrmsNormVectorArray_OpenMPDEV;
    v->ops->nvwrmsnormmaskvectorarray  = nvWrmsNormMaskVectorArray_OpenMPDEV;
    v->ops->nvscaleaddmultivectorarray = nvScaleAddMultiVectorArray_OpenMPDEV;
    v->ops->nvlinearcombinationvectorarray =
      nvLinearCombinationVectorArray_OpenMPDEV;
    /* enable single buffer reduction operations */
    v->ops->nvdotprodmultilocal = nvDotProdMulti_OpenMPDEV;
  }
  else
  {
    /* disable all fused vector operations */
    v->ops->nvlinearcombination = NULL;
    v->ops->nvscaleaddmulti     = NULL;
    v->ops->nvdotprodmulti      = NULL;
    /* disable all vector array operations */
    v->ops->nvlinearsumvectorarray         = NULL;
    v->ops->nvscalevectorarray             = NULL;
    v->ops->nvconstvectorarray             = NULL;
    v->ops->nvwrmsnormvectorarray          = NULL;
    v->ops->nvwrmsnormmaskvectorarray      = NULL;
    v->ops->nvscaleaddmultivectorarray     = NULL;
    v->ops->nvlinearcombinationvectorarray = NULL;
    /* disable single buffer reduction operations */
    v->ops->nvdotprodmultilocal = NULL;
  }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableLinearCombination_OpenMPDEV(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf) { v->ops->nvlinearcombination = nvLinearCombination_OpenMPDEV; }
  else { v->ops->nvlinearcombination = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableScaleAddMulti_OpenMPDEV(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf) { v->ops->nvscaleaddmulti = nvScaleAddMulti_OpenMPDEV; }
  else { v->ops->nvscaleaddmulti = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableDotProdMulti_OpenMPDEV(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf)
  {
    v->ops->nvdotprodmulti      = nvDotProdMulti_OpenMPDEV;
    v->ops->nvdotprodmultilocal = nvDotProdMulti_OpenMPDEV;
  }
  else
  {
    v->ops->nvdotprodmulti      = NULL;
    v->ops->nvdotprodmultilocal = NULL;
  }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableLinearSumVectorArray_OpenMPDEV(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf) { v->ops->nvlinearsumvectorarray = nvLinearSumVectorArray_OpenMPDEV; }
  else { v->ops->nvlinearsumvectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableScaleVectorArray_OpenMPDEV(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf) { v->ops->nvscalevectorarray = nvScaleVectorArray_OpenMPDEV; }
  else { v->ops->nvscalevectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableConstVectorArray_OpenMPDEV(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf) { v->ops->nvconstvectorarray = nvConstVectorArray_OpenMPDEV; }
  else { v->ops->nvconstvectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableWrmsNormVectorArray_OpenMPDEV(N_Vector v, sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf) { v->ops->nvwrmsnormvectorarray = nvWrmsNormVectorArray_OpenMPDEV; }
  else { v->ops->nvwrmsnormvectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableWrmsNormMaskVectorArray_OpenMPDEV(N_Vector v,
                                                      sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf)
  {
    v->ops->nvwrmsnormmaskvectorarray = nvWrmsNormMaskVectorArray_OpenMPDEV;
  }
  else { v->ops->nvwrmsnormmaskvectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableScaleAddMultiVectorArray_OpenMPDEV(N_Vector v,
                                                       sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf)
  {
    v->ops->nvscaleaddmultivectorarray = nvScaleAddMultiVectorArray_OpenMPDEV;
  }
  else { v->ops->nvscaleaddmultivectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

SUNErrCode N_VEnableLinearCombinationVectorArray_OpenMPDEV(N_Vector v,
                                                           sunbooleantype tf)
{
  /* check that vector is non-NULL */
  if (v == NULL) { return SUN_ERR_GENERIC; }

  /* check that ops structure is non-NULL */
  if (v->ops == NULL) { return SUN_ERR_GENERIC; }

  /* enable/disable operation */
  if (tf)
  {
    v->ops->nvlinearcombinationvectorarray =
      nvLinearCombinationVectorArray_OpenMPDEV;
  }
  else { v->ops->nvlinearcombinationvectorarray = NULL; }

  /* return success */
  return SUN_SUCCESS;
}

/* Deprecated concrete operation wrappers */

void N_VAbs_OpenMPDEV(N_Vector x, N_Vector z) { nvAbs_OpenMPDEV(x, z); }

void N_VAddConst_OpenMPDEV(N_Vector x, sunrealtype b, N_Vector z)
{
  nvAddConst_OpenMPDEV(x, b, z);
}

N_Vector N_VCloneEmpty_OpenMPDEV(N_Vector w)
{
  return nvCloneEmpty_OpenMPDEV(w);
}

N_Vector N_VClone_OpenMPDEV(N_Vector w) { return nvClone_OpenMPDEV(w); }

void N_VCompare_OpenMPDEV(sunrealtype c, N_Vector x, N_Vector z)
{
  nvCompare_OpenMPDEV(c, x, z);
}

SUNErrCode N_VConstVectorArray_OpenMPDEV(int nvecs, sunrealtype c, N_Vector* Z)
{
  return nvConstVectorArray_OpenMPDEV(nvecs, c, Z);
}

void N_VConst_OpenMPDEV(sunrealtype c, N_Vector z) { nvConst_OpenMPDEV(c, z); }

sunbooleantype N_VConstrMask_OpenMPDEV(N_Vector c, N_Vector x, N_Vector m)
{
  return nvConstrMask_OpenMPDEV(c, x, m);
}

void N_VDestroy_OpenMPDEV(N_Vector v) { nvDestroy_OpenMPDEV(v); }

void N_VDiv_OpenMPDEV(N_Vector x, N_Vector y, N_Vector z)
{
  nvDiv_OpenMPDEV(x, y, z);
}

SUNErrCode N_VDotProdMulti_OpenMPDEV(int nvec, N_Vector x, N_Vector* Y,
                                     sunrealtype* dotprods)
{
  return nvDotProdMulti_OpenMPDEV(nvec, x, Y, dotprods);
}

sunrealtype N_VDotProdReal_OpenMPDEV(N_Vector x, N_Vector y)
{
  return nvDotProdReal_OpenMPDEV(x, y);
}

sunrealtype* N_VGetDeviceArrayPointer_OpenMPDEV(N_Vector v)
{
  return nvGetDeviceArrayPointer_OpenMPDEV(v);
}

sunrealtype* N_VGetHostArrayPointer_OpenMPDEV(N_Vector v)
{
  return nvGetHostArrayPointer_OpenMPDEV(v);
}

sunindextype N_VGetLength_OpenMPDEV(N_Vector v)
{
  return nvGetLength_OpenMPDEV(v);
}

N_Vector_ID N_VGetVectorID_OpenMPDEV(N_Vector v)
{
  return nvGetVectorID_OpenMPDEV(v);
}

sunbooleantype N_VInvTest_OpenMPDEV(N_Vector x, N_Vector z)
{
  return nvInvTest_OpenMPDEV(x, z);
}

void N_VInv_OpenMPDEV(N_Vector x, N_Vector z) { nvInv_OpenMPDEV(x, z); }

sunrealtype N_VL1Norm_OpenMPDEV(N_Vector x) { return nvL1Norm_OpenMPDEV(x); }

SUNErrCode N_VLinearCombinationVectorArray_OpenMPDEV(int nvec, int nsum,
                                                     sunrealtype* c,
                                                     N_Vector** X, N_Vector* Z)
{
  return nvLinearCombinationVectorArray_OpenMPDEV(nvec, nsum, c, X, Z);
}

SUNErrCode N_VLinearCombination_OpenMPDEV(int nvec, sunrealtype* c, N_Vector* V,
                                          N_Vector z)
{
  return nvLinearCombination_OpenMPDEV(nvec, c, V, z);
}

SUNErrCode N_VLinearSumVectorArray_OpenMPDEV(int nvec, sunrealtype a,
                                             N_Vector* X, sunrealtype b,
                                             N_Vector* Y, N_Vector* Z)
{
  return nvLinearSumVectorArray_OpenMPDEV(nvec, a, X, b, Y, Z);
}

void N_VLinearSum_OpenMPDEV(sunrealtype a, N_Vector x, sunrealtype b,
                            N_Vector y, N_Vector z)
{
  nvLinearSum_OpenMPDEV(a, x, b, y, z);
}

sunrealtype N_VMaxNorm_OpenMPDEV(N_Vector x) { return nvMaxNorm_OpenMPDEV(x); }

sunrealtype N_VMinQuotient_OpenMPDEV(N_Vector num, N_Vector denom)
{
  return nvMinQuotient_OpenMPDEV(num, denom);
}

sunrealtype N_VMin_OpenMPDEV(N_Vector x) { return nvMin_OpenMPDEV(x); }

void N_VPrintFile_OpenMPDEV(N_Vector v, FILE* outfile)
{
  nvPrintFile_OpenMPDEV(v, outfile);
}

void N_VPrint_OpenMPDEV(N_Vector v) { nvPrint_OpenMPDEV(v); }

void N_VProd_OpenMPDEV(N_Vector x, N_Vector y, N_Vector z)
{
  nvProd_OpenMPDEV(x, y, z);
}

SUNErrCode N_VScaleAddMultiVectorArray_OpenMPDEV(int nvec, int nsum,
                                                 sunrealtype* a, N_Vector* X,
                                                 N_Vector** Y, N_Vector** Z)
{
  return nvScaleAddMultiVectorArray_OpenMPDEV(nvec, nsum, a, X, Y, Z);
}

SUNErrCode N_VScaleAddMulti_OpenMPDEV(int nvec, sunrealtype* a, N_Vector x,
                                      N_Vector* Y, N_Vector* Z)
{
  return nvScaleAddMulti_OpenMPDEV(nvec, a, x, Y, Z);
}

SUNErrCode N_VScaleVectorArray_OpenMPDEV(int nvec, sunrealtype* c, N_Vector* X,
                                         N_Vector* Z)
{
  return nvScaleVectorArray_OpenMPDEV(nvec, c, X, Z);
}

void N_VScale_OpenMPDEV(sunrealtype c, N_Vector x, N_Vector z)
{
  nvScale_OpenMPDEV(c, x, z);
}

sunrealtype N_VWL2Norm_OpenMPDEV(N_Vector x, N_Vector w)
{
  return nvWL2Norm_OpenMPDEV(x, w);
}

sunrealtype N_VWSqrSumLocal_OpenMPDEV(N_Vector x, N_Vector w)
{
  return nvWSqrSumLocal_OpenMPDEV(x, w);
}

sunrealtype N_VWSqrSumMaskLocal_OpenMPDEV(N_Vector x, N_Vector w, N_Vector id)
{
  return nvWSqrSumMaskLocal_OpenMPDEV(x, w, id);
}

SUNErrCode N_VWrmsNormMaskVectorArray_OpenMPDEV(int nvecs, N_Vector* X,
                                                N_Vector* W, N_Vector id,
                                                sunrealtype* nrm)
{
  return nvWrmsNormMaskVectorArray_OpenMPDEV(nvecs, X, W, id, nrm);
}

sunrealtype N_VWrmsNormMask_OpenMPDEV(N_Vector x, N_Vector w, N_Vector id)
{
  return nvWrmsNormMask_OpenMPDEV(x, w, id);
}

SUNErrCode N_VWrmsNormVectorArray_OpenMPDEV(int nvecs, N_Vector* X, N_Vector* W,
                                            sunrealtype* nrm)
{
  return nvWrmsNormVectorArray_OpenMPDEV(nvecs, X, W, nrm);
}

sunrealtype N_VWrmsNorm_OpenMPDEV(N_Vector x, N_Vector w)
{
  return nvWrmsNorm_OpenMPDEV(x, w);
}
