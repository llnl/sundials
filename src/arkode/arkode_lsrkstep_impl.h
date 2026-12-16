/*---------------------------------------------------------------
 * Programmer(s): Mustafa Aggul @ UMBC
 *---------------------------------------------------------------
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
 *---------------------------------------------------------------
 * Implementation header file for ARKODE's LSRK time stepper
 * module.
 *--------------------------------------------------------------*/

#ifndef SUNDIALS_ARKODE_LSRKSTEP_IMPL_H
#define SUNDIALS_ARKODE_LSRKSTEP_IMPL_H

#include <arkode/arkode_lsrkstep.h>
#include <sundials/sundials_domeigestimator.h>

#include "arkode_impl.h"

#ifdef __cplusplus /* wrapper to enable C++ usage */
extern "C" {
#endif

#define STAGE_MAX_LIMIT_DEFAULT          200
#define DOM_EIG_SAFETY_DEFAULT           SUN_RCONST(1.01)
#define RKC_DAMPING_DEFAULT              SUN_RCONST(2.0) / SUN_RCONST(13.0)
#define DOM_EIG_FREQ_DEFAULT             25
#define DOM_EIG_NUM_WARMUPS_DEFAULT      0
#define DOM_EIG_NUM_INIT_WARMUPS_DEFAULT -1 /* use DEE's default value */

/*===============================================================
  LSRK time step module private math function macros
  ===============================================================
 * SUNRlog calls the appropriate version of log
 *
 * SUNRsinh calls the appropriate version of sinh
 *
 * SUNRcosh calls the appropriate version of cosh
 * -----------------------------------------------------------------
 */

/*
 * -----------------------------------------------------------------
 * Function : SUNRlog
 * -----------------------------------------------------------------
 * Usage : sunrealtype log_x;
 *         log_x = SUNRlog(x);
 * -----------------------------------------------------------------
 * SUNRlog(x) returns log(x) (base-e logarithmic function).
 * -----------------------------------------------------------------
 */

#ifndef SUNRlog
#if defined(SUNDIALS_DOUBLE_PRECISION)
#define SUNRlog(x) (log((x)))
#elif defined(SUNDIALS_SINGLE_PRECISION)
#define SUNRlog(x) (logf((x)))
#elif defined(SUNDIALS_EXTENDED_PRECISION)
#define SUNRlog(x) (logl((x)))
#else
#error \
  "SUNDIALS precision not defined, report to github.com/LLNL/sundials/issues"
#endif
#endif

/*
 * -----------------------------------------------------------------
 * Function : SUNRsinh
 * -----------------------------------------------------------------
 * Usage : sunrealtype sinh_x;
 *         sinh_x = SUNRsinh(x);
 * -----------------------------------------------------------------
 * SUNRsinh(x) returns sinh(x) (the hyperbolic sine of x).
 * -----------------------------------------------------------------
 */

#ifndef SUNRsinh
#if defined(SUNDIALS_DOUBLE_PRECISION)
#define SUNRsinh(x) (sinh((x)))
#elif defined(SUNDIALS_SINGLE_PRECISION)
#define SUNRsinh(x) (sinhf((x)))
#elif defined(SUNDIALS_EXTENDED_PRECISION)
#define SUNRsinh(x) (sinhl((x)))
#else
#error \
  "SUNDIALS precision not defined, report to github.com/LLNL/sundials/issues"
#endif
#endif

/*
 * -----------------------------------------------------------------
 * Function : SUNRcosh
 * -----------------------------------------------------------------
 * Usage : sunrealtype cosh_x;
 *         cosh_x = SUNRcosh(x);
 * -----------------------------------------------------------------
 * SUNRcosh(x) returns cosh(x) (the hyperbolic cosine of x).
 * -----------------------------------------------------------------
 */

#ifndef SUNRcosh
#if defined(SUNDIALS_DOUBLE_PRECISION)
#define SUNRcosh(x) (cosh((x)))
#elif defined(SUNDIALS_SINGLE_PRECISION)
#define SUNRcosh(x) (coshf((x)))
#elif defined(SUNDIALS_EXTENDED_PRECISION)
#define SUNRcosh(x) (coshl((x)))
#else
#error \
  "SUNDIALS precision not defined, report to github.com/LLNL/sundials/issues"
#endif
#endif

/*
 * -----------------------------------------------------------------
 * Function : SUNRacosh
 * -----------------------------------------------------------------
 * Usage : sunrealtype acosh_x;
 *         acosh_x = SUNRacosh(x);
 * -----------------------------------------------------------------
 * SUNRacosh(x) returns acosh(x) (the hyperbolic arcosine of x).
 * -----------------------------------------------------------------
 */
#ifndef SUNRacosh
#if defined(SUNDIALS_DOUBLE_PRECISION)
#define SUNRacosh(x) (acosh((x)))
#elif defined(SUNDIALS_SINGLE_PRECISION)
#define SUNRacosh(x) (acoshf((x)))
#elif defined(SUNDIALS_EXTENDED_PRECISION)
#define SUNRacosh(x) (acoshl((x)))
#else
#error \
  "SUNDIALS precision not defined, report to github.com/LLNL/sundials/issues"
#endif
#endif

/*===============================================================
  LSRK time step module data structure
  ===============================================================*/

/*---------------------------------------------------------------
  Types : ARKodeROCKTable

  Coefficient tables for one ROCK method (ROCK2 or ROCK4), defined
  in arkode_lsrkstep_rock{2,4}.def.
  ---------------------------------------------------------------*/
typedef struct
{
  int order;                    /* order = number of finishing stages    */
  int num_degrees;              /* number of tabulated degrees           */
  int fin_stride;               /* finishing coefficients per degree     */
  const int* degrees;           /* tabulated degrees (stages), ascending */
  const sunrealtype* ls;        /* real stability interval lengths       */
  const sunrealtype* ellipse_b; /* stability ellipse half-heights        */
  const int* rec_offset;        /* offset of each degree in recf         */
  const sunrealtype* recf;      /* recurrence coefficients               */
  const sunrealtype* fin;       /* finishing coefficients, row-major     */
} ARKodeROCKTable;

/*---------------------------------------------------------------
  Types : struct ARKodeLSRKStepMemRec, ARKodeLSRKStepMem
  ---------------------------------------------------------------
  The type ARKodeLSRKStepMem is type pointer to struct
  ARKodeLSRKStepMemRec.  This structure contains fields to
  perform an explicit Runge-Kutta time step.
  ---------------------------------------------------------------*/
typedef struct ARKodeLSRKStepMemRec
{
  /* LSRK problem specification */
  ARKRhsFn fe;
  ARKDomEigFn dom_eig_fn;

  int q; /* method order    */
  int p; /* embedding order */

  int istage;     /* current stage            */
  int req_stages; /* number of stages in step */

  ARKODE_LSRKMethodType LSRKmethod;

  /* Counters and stats*/
  long int nfe;   /* num fe calls       */
  long int nfeDQ; /* num fe calls for difference quotient approximation */
  long int dom_eig_num_evals; /* num of dom_eig computations   */
  int stage_max;              /* num of max stages used      */
  int stage_max_limit;        /* max allowed num of stages     */
  long int dom_eig_nst; /* num of step at which the last domainant eigenvalue was computed  */
  long int step_nst;      /* The number of successful steps. */
  long int num_dee_iters; /* number of iterations in the DEE estimates */
  sunbooleantype suppress_max_stage_limit_error; /* suppress max stage errors */

  /* Spectral info */
  sunrealtype lambdaR;         /* Real part of the dominated eigenvalue*/
  sunrealtype lambdaI;         /* Imaginary part of the dominated eigenvalue*/
  sunrealtype spectral_radius; /* spectral radius*/
  sunrealtype spectral_radius_max; /* max spectral radius*/
  sunrealtype spectral_radius_min; /* min spectral radius*/
  sunrealtype dom_eig_safety; /* some safety factor for the user provided dom_eig*/
  sunrealtype rkc_damping;    /* damping parameter for RKC methods*/
  long int dom_eig_freq; /* indicates dom_eig update after dom_eig_freq successful steps*/
  int num_init_warmups; /* number of warm-ups in the first DEE estimates */
  int num_warmups;      /* number of warm-ups in succeeding DEE estimates */

  SUNDomEigEstimator DEE; /* DomEig estimator*/

  /* Flags */
  sunbooleantype dom_eig_update; /* flag indicating new dom_eig is needed */
  sunbooleantype const_Jac;      /* flag indicating Jacobian is constant */
  sunbooleantype dom_eig_is_current; /* SUNTRUE if dom_eig has been evaluated at tn */
  sunbooleantype use_ellipse; /* flag indicating whether to use ellipse or exact stability region for stability checks */
  sunbooleantype is_SSP;      /* flag indicating SSP method*/
  sunbooleantype is_FSAL; /* SUNTRUE if the step leaves f(t_{n+1},y_{n+1}) in fn */
  sunbooleantype init_warmup; /* flag indicating initial warm-up*/

  /* ROCK method tables (static data in arkode_lsrkstep_rock{2,4}.def, not
     owned); NULL for non-ROCK methods */
  const ARKodeROCKTable* rock;

  /* Reusable fused vector operation arrays */
  sunrealtype* cvals;
  N_Vector* Xvecs;
  int nfusedopvecs; /* length of cvals and Xvecs arrays */

  /* Data for using LSRKStep with external polynomial forcing */
  ARKRhsFn fe_wrap;     /* wrapper fcn for feion          */
  void* user_data_wrap; /* new user_data pointer for fe   */
  sunrealtype tshift;   /* time normalization shift       */
  sunrealtype tscale;   /* time normalization scaling     */
  N_Vector* forcing;    /* array of forcing vectors       */
  int nforcing;         /* number of forcing vectors      */

}* ARKodeLSRKStepMem;

/*===============================================================
  LSRK time step module private function prototypes
  ===============================================================*/

/* Interface routines supplied to ARKODE */
void* lsrkStep_Create_Commons(ARKRhsFn rhs, sunrealtype t0, N_Vector y0,
                              SUNContext sunctx);
int lsrkStep_ReInit_Commons(void* arkode_mem, ARKRhsFn rhs, sunrealtype t0,
                            N_Vector y0);
int lsrkStep_Init(ARKodeMem ark_mem, int init_type);
int lsrkStep_FullRHS(ARKodeMem ark_mem, sunrealtype t, N_Vector y, N_Vector f,
                     int mode);
int lsrkStep_TakeStepRKC(ARKodeMem ark_mem, sunrealtype* dsmPtr, int* nflagPtr);
int lsrkStep_TakeStepRKL(ARKodeMem ark_mem, sunrealtype* dsmPtr, int* nflagPtr);
int lsrkStep_TakeStepSSPs2(ARKodeMem ark_mem, sunrealtype* dsmPtr, int* nflagPtr);
int lsrkStep_TakeStepSSPs3(ARKodeMem ark_mem, sunrealtype* dsmPtr, int* nflagPtr);
int lsrkStep_TakeStepSSP43(ARKodeMem ark_mem, sunrealtype* dsmPtr, int* nflagPtr);
int lsrkStep_TakeStepSSP104(ARKodeMem ark_mem, sunrealtype* dsmPtr,
                            int* nflagPtr);
int lsrkStep_TakeStepROCK2(ARKodeMem ark_mem, sunrealtype* dsmPtr, int* nflagPtr);
int lsrkStep_TakeStepROCK4(ARKodeMem ark_mem, sunrealtype* dsmPtr, int* nflagPtr);
int lsrkStep_SetOptions(ARKodeMem ark_mem, int* argidx, char* argv[],
                        size_t offset, sunbooleantype* arg_used);
int lsrkStep_SetDefaults(ARKodeMem ark_mem);
int lsrkStep_SetUserData(ARKodeMem ark_mem, void* user_data);
int lsrkStep_PrintAllStats(ARKodeMem ark_mem, FILE* outfile, SUNOutputFormat fmt);
int lsrkStep_WriteParameters(ARKodeMem ark_mem, FILE* fp);
void lsrkStep_Free(ARKodeMem ark_mem);
void lsrkStep_PrintMem(ARKodeMem ark_mem, FILE* outfile);
int lsrkStep_GetNumRhsEvals(ARKodeMem ark_mem, int partition_index,
                            long int* rhs_evals);
int lsrkStep_GetEstLocalErrors(ARKodeMem ark_mem, N_Vector ele);
int lsrkStep_SetInnerForcing(ARKodeMem ark_mem, sunrealtype tshift,
                             sunrealtype tscale, N_Vector* f, int nvecs);
int lsrkStep_GetStageIndex(ARKodeMem ark_mem, int* stage, int* max_stages);

/* Internal utility routines */
int lsrkStep_AccessARKODEStepMem(void* arkode_mem, const char* fname,
                                 ARKodeMem* ark_mem, ARKodeLSRKStepMem* step_mem);
int lsrkStep_AccessStepMem(ARKodeMem ark_mem, const char* fname,
                           ARKodeLSRKStepMem* step_mem);
int lsrkStep_f_forcing(sunrealtype t, N_Vector y, N_Vector f, void* user_data);
void lsrkStep_DomEigUpdateLogic(ARKodeMem ark_mem, ARKodeLSRKStepMem step_mem,
                                sunrealtype dsm, N_Vector fnew);
int lsrkStep_ComputeNewDomEig(ARKodeMem ark_mem, ARKodeLSRKStepMem step_mem);
int lsrkStep_RKC_CheckStabilityNorm(ARKodeLSRKStepMem step_mem, int num_stages,
                                    sunrealtype h, sunrealtype* stability_norm);
int lsrkStep_RKL_CheckStabilityNorm(ARKodeLSRKStepMem step_mem, int num_stages,
                                    sunrealtype h, sunrealtype* stability_norm);
int lsrkStep_cheb_T_complex(int s, sunrealtype zR, sunrealtype zI,
                            sunrealtype* TsR, sunrealtype* TsI);
int lsrkStep_legendre_P_complex(int s, sunrealtype zR, sunrealtype zI,
                                sunrealtype* PsR, sunrealtype* PsI);
int lsrkStep_DQJtimes(void* arkode_mem, N_Vector v, N_Vector Jv);
const ARKodeROCKTable* lsrkStep_ROCKTable(ARKODE_LSRKMethodType method);
int lsrkStep_ROCKMaxDegreeIndex(ARKodeMem ark_mem, ARKodeLSRKStepMem step_mem,
                                int* max_idx);
int lsrkStep_ROCK_CheckStabilityNorm(ARKodeLSRKStepMem step_mem, int deg_idx,
                                     sunrealtype h, sunrealtype* stability_norm);

/*===============================================================
  Reusable LSRKStep Error Messages
  ===============================================================*/

/* Initialization and I/O error messages */
#define MSG_LSRKSTEP_NO_MEM "Time step module memory is NULL."

#ifdef __cplusplus
}
#endif

#endif
