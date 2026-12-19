/* -----------------------------------------------------------------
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

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <new>

#include <nvector/nvector_serial_deprecated.h>
#include <sundials/priv/sundials_context_impl.h>
#include <sundials/priv/sundials_errors_impl.h>

#include "nvector_serial_impl.h"

#include "nvector_serial_formats.hpp"

namespace serial = sundials::serial;
namespace sp     = sundials::precision;

namespace {

static_assert(sizeof(SerialScalar) ==
              sp::format_traits<SUN_PRECISION_WORKING>::bytes);

bool isWorking(SUNPrecision precision)
{
  if constexpr (serial::MultiFormat)
  {
    return precision == SUN_PRECISION_WORKING;
  }
  return true;
}

SUNErrCode storageSize(sunindextype length, SUNPrecision precision,
                       sunindextype& size)
{
  size_t bytes = sizeof(SerialScalar);
  if (precision != SUN_PRECISION_WORKING)
  {
    if constexpr (!serial::MultiFormat) { return SUN_ERR_ARG_INCOMPATIBLE; }
    else
    {
      const auto err =
        sp::dispatch<serial::Formats>(precision,
                                      [&](auto id)
                                      {
                                        bytes = sp::format_traits<id.value>::bytes;
                                        return SUN_SUCCESS;
                                      });
      if (err != SUN_SUCCESS) { return err; }
    }
  }

  constexpr auto limit =
    std::min<std::uintmax_t>(std::numeric_limits<sunindextype>::max(),
                             std::numeric_limits<size_t>::max());
  if (length < 0 || static_cast<std::uintmax_t>(length) > limit / bytes)
  {
    return SUN_ERR_ARG_OUTOFRANGE;
  }
  size = length * static_cast<sunindextype>(bytes);
  return SUN_SUCCESS;
}

SUNErrCode requireWorking(N_Vector v)
{
  if (isWorking(serial::Precision(v))) { return SUN_SUCCESS; }
  return serial::Reject(v, __func__,
                        "Legacy array access requires working precision");
}

void replaceData(N_VectorContent_Serial content, void* data)
{
  if (data == content->data) { return; }
  if (content->own_data) { std::free(content->data); }
  content->data     = data;
  content->own_data = SUNFALSE;
}

N_Vector_ID getVectorID(N_Vector) { return SUNDIALS_NVEC_SERIAL; }

sunindextype getLength(N_Vector v) { return NV_CONTENT_S(v)->length; }

void destroy(N_Vector v)
{
  if (!v) { return; }
  if (auto* content = NV_CONTENT_S(v))
  {
    if (content->own_data) { std::free(content->data); }
    delete content;
    v->content = nullptr;
  }
  N_VFreeEmpty(v);
}

SUNErrCode bufSize(N_Vector v, sunindextype* size)
{
  return storageSize(getLength(v), serial::Precision(v), *size);
}

template<bool Pack>
SUNErrCode bufferCopy(N_Vector v, void* buf)
{
  auto* content = NV_CONTENT_S(v);
  if constexpr (serial::MultiFormat)
  {
    if (!isWorking(content->precision))
    {
      sunindextype size;
      const auto err = bufSize(v, &size);
      if (err != SUN_SUCCESS || size == 0) { return err; }
      if (!buf || !content->data) { return SUN_ERR_ARG_CORRUPT; }
      const auto bytes = static_cast<size_t>(size);
      if constexpr (Pack) { std::memmove(buf, content->data, bytes); }
      else { std::memmove(content->data, buf, bytes); }
      return SUN_SUCCESS;
    }
  }

  SUNFunctionBegin(v->sunctx);
  SUNAssert(buf, SUN_ERR_ARG_CORRUPT);
  auto* data   = static_cast<SerialScalar*>(content->data);
  auto* buffer = static_cast<SerialScalar*>(buf);
  for (sunindextype i = 0; i < content->length; ++i)
  {
    if constexpr (Pack) { buffer[i] = data[i]; }
    else { data[i] = buffer[i]; }
  }
  return SUN_SUCCESS;
}

void printFile(N_Vector v, FILE* outfile)
{
  const auto* content = NV_CONTENT_S(v);
  const auto print    = [&](auto id)
  {
    using Storage = serial::Storage<id.value>;
    for (sunindextype i = 0; i < content->length; ++i)
    {
      const auto value = Storage::Load(v, i);
      if constexpr (id.value == SUN_PRECISION_WORKING)
      {
        if constexpr (Storage::complex)
        {
          fprintf(outfile, SUN_FORMAT_E " + i" SUN_FORMAT_E "\n",
                  std::real(value), std::imag(value));
        }
        else { fprintf(outfile, SUN_FORMAT_E "\n", std::real(value)); }
      }
      else
      {
        using Part           = decltype(std::real(value));
        constexpr int digits = std::numeric_limits<Part>::max_digits10 - 1;
        fprintf(outfile, "% .*Le", digits,
                static_cast<long double>(std::real(value)));
        if constexpr (Storage::complex)
        {
          fprintf(outfile, " + i% .*Le", digits,
                  static_cast<long double>(std::imag(value)));
        }
        fputc('\n', outfile);
      }
    }
    return SUN_SUCCESS;
  };

  if constexpr (serial::MultiFormat)
  {
    if (!isWorking(content->precision))
    {
      if (content->length > 0 && !content->data)
      {
        serial::Reject(v, __func__, "Cannot print a Serial vector without data");
        return;
      }
      sp::dispatch<serial::Formats>(content->precision, print);
      return;
    }
  }
  print(std::integral_constant<SUNPrecision, SUN_PRECISION_WORKING>{});
}

void print(N_Vector v)
{
  SUNFunctionBegin(v->sunctx);
  printFile(v, stdout);
  SUNCheckLastErrVoid();
}

enum class StorageMode
{
  Empty,
  Owned
};

void installOps(N_Vector v);

N_Vector create(sunindextype length, SUNPrecision precision, SUNContext ctx,
                StorageMode mode, N_Vector source = nullptr)
{
  sunindextype size;
  auto err = storageSize(length, precision, size);
  if (err != SUN_SUCCESS)
  {
    const char* msg = !serial::MultiFormat && err == SUN_ERR_ARG_INCOMPATIBLE
                        ? "Serial vectors require working precision storage"
                        : nullptr;
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, msg, err, ctx);
    return nullptr;
  }

  auto v = N_VNewEmpty(ctx);
  if (!v) { return nullptr; }
  if (source)
  {
    if (N_VCopyOps(source, v) != SUN_SUCCESS)
    {
      N_VFreeEmpty(v);
      return nullptr;
    }
  }
  else { installOps(v); }

  // An empty working clone historically does not own data, unlike a new vector.
  const bool own = mode == StorageMode::Owned &&
                   (size > 0 || !source || !isWorking(precision));
  auto* content = new (std::nothrow)
    N_VectorContent_Serial_{length, own ? SUNTRUE : SUNFALSE, nullptr, precision};
  v->content = content;
  if (content && own && size > 0)
  {
    content->data = std::malloc(static_cast<size_t>(size));
  }
  if (!content || (own && size > 0 && !content->data))
  {
    destroy(v);
    SUNHandleErrWithMsg(__LINE__, __func__, __FILE__, nullptr,
                        SUN_ERR_MALLOC_FAIL, ctx);
    return nullptr;
  }
  return v;
}

N_Vector cloneWithPrecision(N_Vector w, SUNPrecision precision)
{
  return create(getLength(w), precision, w->sunctx, StorageMode::Owned, w);
}

N_Vector clone(N_Vector w)
{
  return cloneWithPrecision(w, serial::Precision(w));
}

N_Vector cloneEmpty(N_Vector w)
{
  return create(getLength(w), serial::Precision(w), w->sunctx,
                StorageMode::Empty, w);
}

void installOps(N_Vector v)
{
  serialInstallOps(v);
  v->ops->nvgetvectorid    = getVectorID;
  v->ops->nvclone          = clone;
  v->ops->nvcloneempty     = cloneEmpty;
  v->ops->nvdestroy        = destroy;
  v->ops->nvgetlength      = getLength;
  v->ops->nvgetlocallength = getLength;
  v->ops->nvbufsize        = bufSize;
  v->ops->nvbufpack        = bufferCopy<true>;
  v->ops->nvbufunpack      = bufferCopy<false>;
  v->ops->nvprint          = print;
  v->ops->nvprintfile      = printFile;

  if constexpr (serial::MultiFormat)
  {
    v->ops->nvgetprecision       = serial::Precision;
    v->ops->nvclonewithprecision = cloneWithPrecision;
    v->ops->nvconvert            = serial::Convert;
    v->ops->nvgetarraypointerraw = [](N_Vector x)
    { return NV_CONTENT_S(x)->data; };
    v->ops->nvsetarraypointerraw = [](void* data, N_Vector x) -> SUNErrCode
    {
      auto* content = NV_CONTENT_S(x);
      if (isWorking(content->precision)) { serialSetWorking(data, x); }
      else if (content->length > 0) { replaceData(content, data); }
      return SUN_SUCCESS;
    };
  }
}

} // namespace

N_Vector N_VNewEmpty_Serial(sunindextype length, SUNContext sunctx)
{
  return create(length, SUN_PRECISION_WORKING, sunctx, StorageMode::Empty);
}

N_Vector N_VNew_Serial(sunindextype length, SUNContext sunctx)
{
  return N_VNewWithPrecision_Serial(length, SUN_PRECISION_WORKING, sunctx);
}

N_Vector N_VNewWithPrecision_Serial(sunindextype length, SUNPrecision precision,
                                    SUNContext sunctx)
{
  return create(length, precision, sunctx, StorageMode::Owned);
}

N_Vector N_VMakeWithPrecision_Serial(sunindextype length, SUNPrecision precision,
                                     void* data, SUNContext sunctx)
{
  auto v = create(length, precision, sunctx, StorageMode::Empty);
  if (v && length > 0) { NV_CONTENT_S(v)->data = data; }
  return v;
}

sunbooleantype N_VGetOwnData_Serial(N_Vector v)
{
  return NV_CONTENT_S(v)->own_data;
}

void* serialGetWorking(N_Vector v)
{
  return requireWorking(v) == SUN_SUCCESS ? NV_CONTENT_S(v)->data : nullptr;
}

void serialSetWorking(void* data, N_Vector v)
{
  if (requireWorking(v) == SUN_SUCCESS && getLength(v) > 0)
  {
    NV_CONTENT_S(v)->data = data;
  }
}

SUNErrCode serialReplaceWorking(void* data, N_Vector v)
{
  SUNErrCode err = SUN_SUCCESS;
  if (!v || !v->ops || !v->ops->nvgetvectorid || !v->content)
  {
    err = SUN_ERR_ARG_CORRUPT;
  }
  else if (N_VGetVectorID(v) != SUNDIALS_NVEC_SERIAL)
  {
    err = SUN_ERR_ARG_WRONGTYPE;
  }
  else if (requireWorking(v) != SUN_SUCCESS)
  {
    return SUN_ERR_ARG_INCOMPATIBLE;
  }
  else if (!data && getLength(v) > 0) { err = SUN_ERR_ARG_CORRUPT; }
  if (err != SUN_SUCCESS) { return serial::Reject(v, __func__, nullptr, err); }

  replaceData(NV_CONTENT_S(v), data);
  return SUN_SUCCESS;
}

SUNErrCode serialReplaceRaw(void* data, N_Vector v)
{
  SUNErrCode err = SUN_SUCCESS;
  if (!v || !v->ops || !v->ops->nvgetvectorid || !v->content)
  {
    err = SUN_ERR_ARG_CORRUPT;
  }
  else if (N_VGetVectorID(v) != SUNDIALS_NVEC_SERIAL)
  {
    err = SUN_ERR_ARG_WRONGTYPE;
  }
  else if (!data && getLength(v) > 0) { err = SUN_ERR_ARG_CORRUPT; }
  if (err != SUN_SUCCESS) { return serial::Reject(v, __func__, nullptr, err); }

  replaceData(NV_CONTENT_S(v), data);
  return SUN_SUCCESS;
}

/* Deprecated concrete lifecycle and utility exports. */

SUNErrCode N_VBufPack_Serial(N_Vector v, void* buf)
{
  return bufferCopy<true>(v, buf);
}

SUNErrCode N_VBufSize_Serial(N_Vector v, sunindextype* size)
{
  return bufSize(v, size);
}

SUNErrCode N_VBufUnpack_Serial(N_Vector v, void* buf)
{
  return bufferCopy<false>(v, buf);
}

N_Vector N_VCloneEmpty_Serial(N_Vector v) { return cloneEmpty(v); }

N_Vector N_VClone_Serial(N_Vector v) { return clone(v); }

void N_VDestroy_Serial(N_Vector v) { destroy(v); }

sunindextype N_VGetLength_Serial(N_Vector v) { return getLength(v); }

N_Vector_ID N_VGetVectorID_Serial(N_Vector v) { return getVectorID(v); }

void N_VPrintFile_Serial(N_Vector v, FILE* outfile) { printFile(v, outfile); }

void N_VPrint_Serial(N_Vector v) { print(v); }
