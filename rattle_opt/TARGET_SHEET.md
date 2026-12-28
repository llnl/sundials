# SUNDIALS Rattlecage Target Sheet (`rattle_opt/TARGET_SHEET.md`)

## 1. Repository & Upstream Policy
- **Upstream URL:** `https://github.com/LLNL/sundials` (shallow clone `312fc0f`, tag `v7.9.0`)
- **Root License:** `BSD-3-Clause` (`sundials/LICENSE`, LLNS / UMBC / SMU / SUNDIALS contributors; `sundials/NOTICE` records DOE Contract `DE-AC52-07NA27344`)
- **Per-File License Audit:**
  - `include/nvector/nvector_kokkos.hpp`: `SPDX-License-Identifier: BSD-3-Clause` (lines 1–18, Daniel McGreer & Cody Balos @ LLNL; references top-level `LICENSE` and `NOTICE`)
- **Verdict:** **PASS** — permissive `BSD-3-Clause` throughout root license and target header; safe for clean-room Rattle reimplementation under `BSD-3-Clause`.

## 2. Target Kernels, Upstream Line Map & Numerical Contract
All three kernels operate on `sunrealtype` = `double` (`f64`), workload `N = 65536`.

| Kernel | Upstream Symbol & Lines (`include/nvector/nvector_kokkos.hpp`) | Regime | Contract | Workload |
|---|---|---|---|---|
| `wrms_norm_f64` | `N_VWSqrSumLocal_Kokkos` (lines 107–125) + `N_VWrmsNorm_Kokkos` (lines 463–468) | **Regime C** (FP reassociation) | Shipped formula computes left-associative `sum += ((x[i] * w[i]) * x[i]) * w[i]` (3 muls), then `sqrt(sum / n)` (IEEE NaN when `n == 0`). `base` (baseline x86-64) preserves this exact sequential arithmetic bit-for-bit; `opt` (**requires AVX2 + FMA**) uses 4× unrolled AVX2+FMA (`t = x[i]*w[i]; acc = fma(t, t, acc)`). Parity gate: `rel < 1e-13` vs sequential oracle. | `N = 65536` |
| `min_quotient_f64` | `N_VMinQuotient_Kokkos` (lines 392–422) | **Regime B** | `base` (baseline x86-64) matches sequential `<` scan bit-for-bit; `opt` (**requires AVX2**) achieves exact `0 ULP` numeric minimum vs sequential oracle (bit-exact for non-zero and uniform-sign zero minima; on mixed `+0.0`/`-0.0` global minimum ties across SIMD lanes, the sign bit of zero depends on reduction order, matching parallel `Kokkos::Min`). Skips `denom[i] == 0.0`; returns `DBL_MAX` (`0x7fefffffffffffff`) when `n == 0` or every `denom[i] == 0.0`. | `N = 65536` (~10.10% exact `0.0` in `denom`) |
| `constr_mask_f64` | `N_VConstrMask_Kokkos` (lines 214–239) | **Regime B** | `base` (baseline x86-64) & `opt` (**requires AVX2**): exact `0 bit diff` on `m[]` (`1.0` on violation, `0.0` otherwise) and exact `uint32_t` `all_ok` (`1` if 0 violations, `0` if any violated). Covers all 5 constraint codes `c[i] ∈ {-2.0, -1.0, 0.0, 1.0, 2.0}` and `x[i] < 0, == 0, > 0` (including boundary cases `c=±2, x=0` failing and `c=±1, x=0` passing). | `N = 65536` |

## 3. Shipped C++ Baseline (Oracle Generator, Pinned CPU 0)
- **Compiler & Flags:** `g++ (GCC) 16.2.1 20260810`, `-O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off`
- **Host:** Linux x86-64, AMD Ryzen 9 7900X3D 12-Core Processor (24 logical CPUs)
- **Protocol:** `taskset -c 0`, 5 warmups + 25 timed rounds, median `ns/elem`, `volatile` sinks to prevent DCE.

| Kernel | Median (`ns/elem`) | Reference Output | Output FNV-1a (64-bit) | Input FNV-1a (64-bit) |
|---|---|---|---|---|
| `wrms_norm_f64` | `0.5849` | `3.9923162322216612` (`0x400ff0437e2574b0`) | `ref=b07d5bb9207a81d2` | `x=56b6633996004f0a`, `w=848994039a530246` |
| `min_quotient_f64` | `0.8748` | `-149` (`0xc062a00000000000`), `6616` zeros (`10.10%`) | `ref=140124353a331417` | `num=be24a8ed8637633e`, `denom=0fe53ba58621e26d` |
| `constr_mask_f64` | `0.6098` | `all_ok=0`, `26284` violations | `m=b33a8c830a9de6a5`, `ok=4d25767f9dce13f5` | `c=8b5dccebb6319e25`, `x=915e5f2071ae365c` |

## 4. C ABI Surface (`include/sundials_rattle.h`, `src/lib.rt`)
- Under Rattle's documented C FFI ABI (`compiler/backend/abi/ffi/README.md`), slice parameters `&[f64]` / `&mut [f64]` lower as two C parameters `(pointer, length)`.
- `*_base` requires baseline x86-64 (SSE2); `*_opt` requires AVX2 (and FMA for `wrms_norm_f64_opt`).
- `double sundials_rattle_wrms_norm_f64_{base,opt}(const double* x, size_t x_len, const double* w, size_t w_len);`
- `double sundials_rattle_min_quotient_f64_{base,opt}(const double* num, size_t num_len, const double* denom, size_t denom_len);`
- `uint32_t sundials_rattle_constr_mask_f64_{base,opt}(const double* c, size_t c_len, const double* x, size_t x_len, double* m, size_t m_len);`

## 5. Execution Matrix & Stack Budget
- **Native:** x86-64 Linux (AMD Ryzen 9 7900X3D, GCC 16.2.1)
- **Role of Rattle:** 0-axiom `#![total]` proved x86-64 AVX2/AVX-512 kernels built into `libsundials_rattle.so` (`rattle_join`, `o3 = True, whole_program = True`).
- **Stack Budget:** `<= 256 B` static frame per kernel.
- **Next Step:** Implement `//sundials_kernels:sundials_kernels`, build `libsundials_rattle.so`, link & run `c_harness/test_rattle_ffi.cpp` against `oracle/`.
