// ---------------------------------------------------------------
// Programmer: Cody J. Balos @ LLNL
// ---------------------------------------------------------------
// SUNDIALS Copyright Start
// Copyright (c) 2025-2026, Lawrence Livermore National Security,
// University of Maryland Baltimore County, and the SUNDIALS contributors.
// Copyright (c) 2013-2025, Lawrence Livermore National Security
// and Southern Methodist University.
// Copyright (c) 2002-2013, Lawrence Livermore National Security.
// All rights reserved.
//
// See the top-level LICENSE and NOTICE files for details.
//
// SPDX-License-Identifier: BSD-3-Clause
// SUNDIALS Copyright End
// ---------------------------------------------------------------
// Swig interface file
// ---------------------------------------------------------------

%{
#include "sundials/sundials_matrix.h"
%}

// Keep the ops layout, but defer the storage precision API in Fortran.
%ignore SUNMatGetPrecision;
%ignore SUNMatCloneWithPrecision;
%ignore SUNMatConvert;
%ignore SUNMatGetDataRaw;

// Keep the ops layout, but defer the complex coefficient API in Fortran.
%ignore SUNMatScaleAddComplex;
%ignore SUNMatScaleAddIComplex;

// Process and wrap functions in the following files
%include "sundials/sundials_matrix.h"

