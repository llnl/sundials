<!-- SPDX-License-Identifier: BSD-3-Clause -->
# SUNDIALS Rattlecage Flow Ledger (`rattle_opt/FLOW_LEDGER.md`)

## 1. License & Upstream Policy Audit
- **Target Repository:** `LLNL/sundials` (`v7.9.0`, commit `312fc0f`, branch `rattle-opt`)
- **Upstream Root & Target Header License:** `BSD-3-Clause` (`LICENSE`, `include/nvector/nvector_kokkos.hpp`)
- **Verdict:** **PASS** — clean-room Rattle implementation & proofs licensed `BSD-3-Clause` throughout `rattle_opt/`.
- **Isolation:** Zero modifications outside `rattle_opt/`; `oracle/*.bin` and `oracle/SHA256SUMS.txt` untouched and SHA-256 verified.

## 2. Shared `@rattle_dsp_proofs//dsp_core` Reuse
- **Rattle primitives imported directly from `dsp_core`:** `add64`, `div64`, `mul64`, `sub64` (tests), `fir_mac_fma64`, `fir_mac_fma_f64x4`, `load_f64x4`, `store_f64x4`, `sqrt64_total`.
- **AnTT specs & lemmas imported directly from `Rattle.dsp_core.specs`:**
  - `Lanes.{lane_f64, clane_f64, zero64}`
  - `Dot.{dot_seq_q, dot_lane4_q, fir_mac_fma64, wrms_sq_q, wrms_sq_lane4_q}`
  - `Lemmas.Canon.{canon, canon_cond}`
  - `Lemmas.DotAlgebra.{dot_4way_eq_seq_q, wrms_sq_nonneg_q, wrms_sq_scale_q, wrms_4way_eq_seq_q}`
  - `Lemmas.SimdLanes64.{elem_lane_f64, simd_abs64, simd_cmp64, simd_div64, simd_le64, simd_lt64, simd_mul64, simd_op64, simd_select64}`
  - `Lemmas.{ErrorFloats, ErrorLinear, Estimate, Near}`
- **`dup_scan.py --min 2 --extra ...`:** **0 `DUPLICATE OF dsp_core`**.

## 3. Formal Proof Inventory (`//sundials_kernels:sundials_kernels`)
- **Crate posture:** `#![total]`, `proved = True`, **0 axioms**, **0 `unsafe`** in `sundials_kernels/src/lib.rt`, `usize_to_f64_total` via total `u64x1::cast::<f64>()` (0 traps).

### 3.1 Regime B — Exact IEEE-754 Binary64 Functional Proofs
| Symbol / Theorem | Contract / Property |
|---|---|
| `wrms_norm_f64_base` | `canonicalize result ≡ wrms_norm_base_f64 x w n` (exact upstream `((x[i]*w[i])*x[i])*w[i]` sum, `sqrt(sum / of_int n)`, IEEE NaN if `n == 0`) |
| `wrms_norm_f64_opt` | `canonicalize result ≡ wrms_norm_opt_f64 x w n` (4× unrolled `f64x4` AVX2+FMA + 4-wide + scalar FMA tail + `sqrt64_total`, IEEE NaN if `n == 0`) |
| `min_quotient_f64_base` | `canonicalize result ≡ canonicalize (min_quot_seq_f64 num denom n)` (skips `denom[i] == 0.0`, single div per element, preserves first-index tie including `±0.0`) |
| `min_quotient_f64_opt` | `canonicalize result ≡ canonicalize (min_quot_opt_f64 num denom n)` (2× unrolled branchless `f64x4` safe-div + 4-wide + horizontal min + tail; exact 0-ULP numeric min, signed-zero tie sign bit reduction-order dependent) |
| `min_quot_base_all_zero_eq_dbl_max` | If `∀ k < n, denom[k] == 0.0` (including `n == 0`), `min_quot_seq_f64` evaluates to exact `sd_dbl_max` (`0x7fefffffffffffff`) |
| `min_quot_opt_all_zero_eq_dbl_max` | If `∀ k < n, denom[k] == 0.0` (including `n == 0`), `min_quot_opt_f64` evaluates to exact `sd_dbl_max` (`0x7fefffffffffffff`) |
| `constr_mask_f64_base` & `constr_mask_f64_opt` | **Exact lane-for-lane `opt ≡ base`:** identical postconditions `length m.new ≡ n`, `∀ k < n, lane_f64 m.new k ≡ constr_mask_elem_f64 c[k] x[k]`, and `result ≡ constr_all_ok_u32 c x n` |

### 3.2 Exact `ℚ` Mathematical & Algebraic Theorems (0 axioms)
| Theorem | Statement |
|---|---|
| `wrms_sq_nonneg_q` | `𝟘 ≤ℚ wrms_sq_q x w n` (non-negativity of weighted sum of squares) |
| `wrms_sq_scale_q` | `wrms_sq_q (λ k. α * x k) w n ≡ α² * wrms_sq_q x w n` (quadratic homogeneity) |
| `wrms_4way_eq_seq_q` | 4-way striped `wrms_sq_lane4_q` sum equals sequential `wrms_sq_q x w (b * 4)` (reusing `dsp_core.dot_4way_eq_seq_q`) |
| `min_quotient_le_elem_q` | `∀ k < n, den k ≢ 𝟘 → min_quot_q num den init n ≤ℚ num k * inv (den k)` |
| `min_quotient_scale_pos_q` | `𝟘 <ℚ k → min_quot_q (λ i. k * num i) den (k * init) n ≡ k * min_quot_q num den init n` |
| `constr_mask_sound_q` | Exact soundness across all 5 SUNDIALS codes `c ∈ {0, +1, -1, +2, -2}`: `c = 0` never fails; `c = ±1` strict (`x = 0` passes); `c = ±2` non-strict (`x = 0` fails) |

### 3.3 Regime C `ℝ` Forward Rounding-Error Bounds (`Near`/`Estimate`, 0 axioms)
| Theorem | Bound |
|---|---|
| `wrms_mac_fma64_near` | `Near (s_acc + (s_x * s_w)²) (ulp binary64 * (s_acc + 4 * (s_x * s_w)²)) (fma(x*w, x*w, acc)) (acc + (x*w)²)` |
| `constr_prod_near` | `Near (s_c * s_x) (ulp binary64 * (s_c * s_x)) (mul binary64 c x) (real c * real x)` |
| `min_quotient_div_near` | `Near s_q (ulp binary64 * s_q) (div binary64 num den) z` (for positive `den` and exact quotient `z`) |

## 4. Planted-Bug Verification (RED → GREEN)
| Check | Planted Mutation | AnTT Verdict | Revert Verdict |
|---|---|---|---|
| **Bug 1** | `constr_mask_step_f64x4` in `sundials_kernels/src/lib.rt`: flip `prod.simd_le(vzero)` → `prod.simd_lt(vzero)` | **RED (Exit 1)** — `constr_mask_step_f64x4` proof rejected (`simd_le` mismatch) | **GREEN (Exit 0)** |
| **Bug 2** | `wrms_mac_fma64_near` in `sundials_kernels/proofs/Lib.antt`: tighten bound `whole 4` → `whole 2` | **RED (Exit 1)** — `ErrorLinear.linear` rejected (`NotByTheseFacts`) | **GREEN (Exit 0)** |

## 5. Binary Audit (`build/libsundials_rattle.so`)
- **Exported C ABI `T` symbols (`nm -D`):** all 6 `sundials_rattle_{wrms_norm,min_quotient,constr_mask}_f64_{base,opt}` present.
- **Disassembly audit (`objdump -d`):**
  - **0 `ud2`** in all 6 exported wrappers AND all 6 internal `sundials_kernels::*` bodies.
  - **0 B stack frame** (`sub $..., %rsp` absent — leaf register-only loops; well within `<= 256 B` stack budget).
  - AVX2 vector codegen confirmed in all 3 `*_opt` kernels:
    - `sundials_kernels::wrms_norm_f64_opt`: `46` `%ymm` operands, `15` `vfmadd` instructions, `0` `ud2`.
    - `sundials_kernels::min_quotient_f64_opt`: `77` `%ymm` operands, `6` `vdivpd` instructions, `0` `ud2`.
    - `sundials_kernels::constr_mask_f64_opt`: `88` `%ymm` operands, `0` `ud2`.

## 6. Pinned CPU-0 Parity & Benchmarks (`N = 65536`, 25-round quiet single-process median)
- **Host:** Linux x86-64, AMD Ryzen 9 7900X3D, `taskset -c 0`, GCC 16.2.1 (`-O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off`).
- **Live C++ Downstream Verification:** SUNDIALS v7.9.0 `test_nvector_kokkos` CTest passed **1/1 OpenMP** (`0.36 s`) and **1/1 Serial** (`0.04 s`) against upgraded Kokkos `opt/avx512-simd-math` (`204a01c29`, Kokkos `5.3.99`, `ZEN4`).

| Kernel | Shipped GCC 16 (`ns/elem`) | Rattle `base` (`ns/elem`) | Rattle `opt` (`ns/elem`) | Zokkos AVX-512 (`ns/elem`) | Best vs GCC 16 | Parity vs Frozen Oracle |
|---|---:|---:|---:|---:|---:|---|
| `wrms_norm_f64` | `0.5849` | `0.5950` | **`0.1405`** (**4.16×** vs GCC 16, **4.23×** vs base) | **`0.1219`** | **`4.80×`** | PASS (`base` bit-exact `0.0`, `opt` `rel = 5.12e-15`, Zokkos `5.23e-15`) |
| `min_quotient_f64` | `0.8748` | `0.8656` | **`0.2870`** (**3.05×** vs GCC 16, **3.02×** vs base) | **`0.2292`** | **`3.82×`** | PASS (**0 ULP bit-exact 3-way** + all-zero `DBL_MAX = 0x7fefffffffffffff`) |
| `constr_mask_f64` | `0.6098` | `0.9315` | **`0.3354`** (**1.82×** vs GCC 16, **2.78×** vs base) | **`0.2400`** | **`2.54×`** | PASS (**0 bit diff 3-way** on `m[]` + exact `u32` `all_ok` on mixed & all-pass) |

## 7. Full Gate Script
- `RATTLE_DSP=/path/to/rattle bash scripts/check.sh` verifies all 8 gates (auto-generating missing `oracle/*.bin` from `oracle/gen_oracle.cpp` and checking SHA-256 digests, 0 axioms / 0 `unsafe`, `dup_scan.py`, `bazel test`, `bazel build`, `nm -D`, `objdump -d` 0 `ud2` + `%ymm`, C++ FFI parity harness) and exits `0`.
