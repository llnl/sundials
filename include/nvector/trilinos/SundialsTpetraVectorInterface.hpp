/* -----------------------------------------------------------------
 * Programmer(s): Slaven Peles @ LLNL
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
 * -----------------------------------------------------------------*/

#ifndef SUNDIALS_SUNDIALSTPETRAVECTORINTERFACE_HPP
#define SUNDIALS_SUNDIALSTPETRAVECTORINTERFACE_HPP

#include <Tpetra_Vector.hpp>
#include <nvector/nvector_trilinos.h>

namespace sundials {
namespace trilinos {
namespace nvector_tpetra {

struct TpetraVectorInterface : public N_VectorContent_Trilinos_
{
  // Typedef of Tpetra vector class to be used with SUNDIALS
  typedef Tpetra::Vector<sunrealtype, int, sunindextype> vector_type;

  TpetraVectorInterface(Teuchos::RCP<vector_type> rcpvec) { rcpvec_ = rcpvec; }

  ~TpetraVectorInterface() = default;

  Teuchos::RCP<vector_type> rcpvec_;
};

} // namespace nvector_tpetra
} // namespace trilinos
} // namespace sundials

inline Teuchos::RCP<sundials::trilinos::nvector_tpetra::TpetraVectorInterface::vector_type> N_VGetVector_Trilinos(
  N_Vector v)
{
  if (v == nullptr || v->content == nullptr) { return Teuchos::null; }
  sundials::trilinos::nvector_tpetra::TpetraVectorInterface* iface =
    reinterpret_cast<sundials::trilinos::nvector_tpetra::TpetraVectorInterface*>(
      v->content);

  return iface->rcpvec_;
}

/*
 * -----------------------------------------------------------------
 * Function : N_VMake_Trilinos
 * -----------------------------------------------------------------
 * This function attaches N_Vector functions to a Tpetra vector.
 * -----------------------------------------------------------------
 */

SUNDIALS_EXPORT N_Vector N_VMake_Trilinos(
  Teuchos::RCP<sundials::trilinos::nvector_tpetra::TpetraVectorInterface::vector_type> v,
  SUNContext sunctx);

#endif // SUNDIALS_SUNDIALSTPETRAVECTORINTERFACE_HPP
